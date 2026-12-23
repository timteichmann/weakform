//! Fluids and solids that act on each other.

use weakform_fem::{Element, Field, Problem, Region, SolveOptions, TransientOptions};
use weakform_geometry::Sketch;
use weakform_mesh::{MeshOptions, mesh_sketch, rectangle_mesh};
use weakform_physics::*;
use weakform_symbolic::Expr;

struct Coupled {
    problem: Problem,
    velocity: Field,
    mesh: MovingMesh,
    displacement: Field,
}

/// A fluid in the first domain and a solid in the second one.
fn couple(
    mesh: weakform_mesh::Mesh,
    interface: &str,
    [density, viscosity]: [f64; 2],
    [youngs_modulus, poisson_ratio]: [f64; 2],
) -> Coupled {
    let mut problem = Problem::new(mesh);
    let domains = ["fluid", "solid"].map(|name| problem.mesh().domain(name).unwrap());
    let [fluid, solid] = domains.map(Region::Domain);
    let quadratic = Element::Quadratic;
    let velocity = problem.add_field("velocity", 2, quadratic);
    let pressure = problem.add_field("pressure", 1, Element::Linear);
    let movement = problem.add_field("mesh_displacement", 2, quadratic);
    for field in [velocity, pressure, movement] {
        problem.restrict(field, &domains[..1]);
    }
    let displacement = problem.add_field("displacement", 2, quadratic);
    problem.restrict(displacement, &domains[1..]);

    let moving = MovingMesh::new(&mut problem, movement);
    let viscosity = Expr::constant(viscosity);
    let density = Expr::constant(density);
    moving.add_smoothing(&mut problem, fluid);
    let first = problem.term_count();
    add_incompressible_flow(
        &mut problem,
        fluid,
        velocity,
        pressure,
        &density,
        &viscosity,
    );
    add_momentum_storage(&mut problem, fluid, velocity, &density);
    let side = Region::Side(problem.mesh().boundary(interface).unwrap(), domains[0]);
    let flow = (velocity, pressure, &viscosity);
    add_flow_contact(&mut problem, side, flow, displacement);
    let mut shapes = MovingDomains::default();
    shapes.add_space(domains[0], moving.clone());
    shapes.convert_terms(&mut problem, first);
    moving.follow(&mut problem, side, displacement);
    let deformation = Deformation::new(&mut problem, displacement);
    let stress =
        deformation.neo_hookean_stress(&youngs_modulus.into(), &poisson_ratio.into(), &1.0.into());
    add_elasticity(&mut problem, solid, displacement, &stress);
    Coupled {
        problem,
        velocity,
        mesh: moving,
        displacement,
    }
}

/// An elastic beam behind a cylinder in a channel (case FSI1 of Turek and Hron).
#[test]
fn beam_behind_cylinder_matches_benchmark() {
    let (length, height, radius) = (2.5, 0.41, 0.05);
    let mut sketch = Sketch::default();
    let channel = sketch.polygon(
        &[[0.0, 0.0], [length, 0.0], [length, height], [0.0, height]],
        &["wall", "outlet", "wall", "inlet"],
    );
    let root = 0.2 + f64::sqrt(radius * radius - 1e-4);
    let points = [[root, 0.19], [0.6, 0.19], [0.6, 0.21], [root, 0.21]];
    let [a, b, c, d] = points.map(|[x, y]| sketch.point(x, y));
    let beam = [[a, b], [b, c], [c, d]].map(|[p, q]| sketch.line("beam", p, q));
    let clamp = sketch.arc("clamp", [0.2, 0.2], a, d);
    let cylinder = sketch.arc("cylinder", [0.2, 0.2], d, a);
    for edge in [cylinder, clamp].into_iter().chain(beam) {
        sketch.refine(edge, 0.006);
    }
    sketch.domain("fluid", &[&channel, &[cylinder, beam[0], beam[1], beam[2]]]);
    sketch.domain("solid", &[&[beam[0], beam[1], beam[2], clamp]]);
    let options = MeshOptions {
        growth: 0.15,
        ..MeshOptions::with_size(0.05)
    };
    let mesh = mesh_sketch(&sketch, &options).unwrap();
    let Coupled {
        mut problem,
        velocity,
        mesh,
        displacement,
    } = couple(mesh, "beam", [1000.0, 1.0], [1.4e6, 0.4]);
    let y = Expr::coordinate(1);
    let profile = 1.5 * 0.2 * 4.0 / (height * height) * &y * (height - &y);
    let side = |problem: &Problem, name: &str| problem.mesh().boundary(name).unwrap();
    for name in ["wall", "outlet", "inlet", "cylinder"] {
        let id = side(&problem, name);
        for i in 0..2 {
            problem.constrain(mesh.displacement, i, id, 0.0);
            if name != "outlet" {
                let is_flowing = name == "inlet" && i == 0;
                let value = if is_flowing {
                    profile.clone()
                } else {
                    0.0.into()
                };
                problem.constrain(velocity, i, id, value);
            }
        }
    }
    let clamp = side(&problem, "clamp");
    for i in 0..2 {
        problem.constrain(displacement, i, clamp, 0.0);
    }
    let mut state = problem.zero_state();
    let start = std::time::Instant::now();
    let report = problem.solve(&mut state, &SolveOptions::default()).unwrap();
    let tip = [0, 1].map(|i| {
        let value = problem.evaluate(&state, &displacement.value(i), [0.6 - 1e-9, 0.2, 0.0]);
        value.unwrap().unwrap()
    });
    let cylinder = side(&problem, "cylinder");
    // The whole force on the cylinder and the beam.
    let force = [0, 1].map(|i| {
        let on_cylinder = problem.reaction(&state, velocity, i, cylinder).unwrap();
        let on_beam = problem.reaction(&state, displacement, i, clamp).unwrap();
        -(on_cylinder + on_beam)
    });
    println!(
        "tip {tip:?}, force {force:?}, {} unknowns, {} iterations, {:.2?}",
        problem.dof_count(),
        report.newton_iterations,
        start.elapsed()
    );
    assert!((tip[0] / 2.27e-5 - 1.0).abs() < 1e-2);
    assert!((tip[1] / 8.209e-4 - 1.0).abs() < 1e-2);
    assert!((force[0] / 14.295 - 1.0).abs() < 2e-3);
    assert!((force[1] / 0.7638 - 1.0).abs() < 1e-2);
}

/// A piston pushes a column of fluid out of a tube, so that less and less moves.
#[test]
fn piston_accelerates_as_it_empties_a_tube() {
    let (fluid_length, solid_length) = (1.0, 0.25);
    let (density, solid_density, pressure) = (2.0, 4.0, 3.0);
    let total = fluid_length + solid_length;
    let mesh = rectangle_mesh([0.0; 2], [total, 0.25], [20, 4]);
    let domains: Vec<usize> = (0..mesh.cell_count())
        .map(|cell| {
            usize::from(
                mesh.cell_points(cell)[..3]
                    .iter()
                    .any(|p| p[0] > 1.0 + 1e-9),
            )
        })
        .collect();
    let names = ["fluid", "solid"].map(String::from).to_vec();
    let mesh = mesh.with_domains(names, &domains).with_interfaces();
    let Coupled {
        mut problem,
        velocity,
        mesh,
        displacement,
    } = couple(mesh, "fluid/solid", [density, 0.01], [1e6, 0.0]);
    let id = |problem: &Problem, name: &str| problem.mesh().boundary(name).unwrap();
    let solid = problem.mesh().domain("solid").unwrap();
    let fluid = problem.mesh().domain("fluid").unwrap();
    let speed = problem.add_field("solid_velocity", 2, Element::Quadratic);
    problem.restrict(speed, &[solid]);
    let region = Region::Domain(solid);
    add_inertia(
        &mut problem,
        region,
        displacement,
        speed,
        &solid_density.into(),
    );
    // The tube is open at the left and its walls let everything slide.
    let outlet = id(&problem, "x_min");
    for i in 0..2 {
        problem.constrain(mesh.displacement, i, outlet, 0.0);
    }
    for name in ["y_min", "y_max"] {
        let wall = id(&problem, name);
        for field in [mesh.displacement, velocity, displacement] {
            problem.constrain(field, 1, wall, 0.0);
        }
    }
    let end = Region::Boundary(id(&problem, "x_max"));
    add_force(
        &mut problem,
        end,
        displacement,
        &[(-pressure).into(), 0.0.into()],
    );
    // Adaptive steps would follow every vibration of the piston itself.
    let options = TransientOptions::fixed(0.7, 0.7 / 200.0);
    let mut state = problem.zero_state();
    let report = problem
        .solve_transient(&mut state, &options, |_| ())
        .unwrap();
    let evaluate = |expression: &Expr, x: f64| {
        problem
            .evaluate(&state, expression, [x, 0.1, 0.0])
            .unwrap()
            .unwrap()
    };
    let moved = -evaluate(&displacement.value(0), 1.1);

    // The accelerated mass decreases with the distance.
    let steps = 100_000;
    let step = 0.7 / f64::from(steps);
    let (mut position, mut rate) = (0.0, 0.0);
    for _ in 0..steps {
        let mass = solid_density * solid_length + density * (fluid_length - position);
        rate += step * pressure / mass;
        position += step * rate;
    }
    println!("moved {moved} instead of {position}, {report:?}");
    assert!((moved / position - 1.0).abs() < 2e-3);
    assert!((-evaluate(&velocity.value(0), 0.5) / rate - 1.0).abs() < 2e-3);
    // The mesh of the fluid shrinks evenly.
    let left = Region::Domain(fluid);
    let volume = problem
        .integrate(&state, left, &mesh.deformation.volume, 2)
        .unwrap();
    assert!((volume / (0.25 * (1.0 - moved)) - 1.0).abs() < 1e-5);
}
