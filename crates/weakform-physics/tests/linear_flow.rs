//! Flow with linear elements and by balances of control volumes, both compared with exact
//! solutions and published benchmarks.

use std::f64::consts::PI;

use weakform_fem::{DomainId, Element, Field, Problem, Region, SolveOptions, State};
use weakform_geometry::Sketch;
use weakform_mesh::{BoundaryLayers, MeshOptions, mesh_sketch, rectangle_mesh};
use weakform_physics::*;
use weakform_symbolic::{Expr, sum};

const DOMAIN: DomainId = DomainId(0);
const REGION: Region = Region::Domain(DOMAIN);

#[derive(Clone, Copy, Debug)]
enum Method {
    Elements,
    Volumes,
}

enum Flow {
    Elements(LinearFlow),
    Volumes(VolumeFlow),
}

impl Method {
    const ALL: [Method; 2] = [Method::Elements, Method::Volumes];

    fn add_flow(
        self,
        problem: &mut Problem,
        (u, p): (Field, Field),
        density: f64,
        viscosity: f64,
    ) -> Flow {
        let (density, viscosity) = (density.into(), viscosity.into());
        match self {
            Method::Elements => {
                let flow =
                    LinearFlow::add(problem, (REGION, &[]), u, p, &density, &viscosity, false);
                Flow::Elements(flow)
            }
            Method::Volumes => {
                let flow =
                    VolumeFlow::add(problem, (DOMAIN, &[]), u, p, &density, &viscosity, false);
                Flow::Volumes(flow)
            }
        }
    }
}

impl Flow {
    fn add_force(&self, problem: &mut Problem, force: &[Expr]) {
        match self {
            Flow::Elements(flow) => flow.add_force(problem, REGION, force),
            Flow::Volumes(flow) => flow.add_force(problem, REGION, force),
        }
    }

    /// Adds the transport of a field that conducts like heat with a diffusivity of one.
    fn add_transport(&self, problem: &mut Problem, velocity: Field, field: Field) {
        let one = Expr::constant(1.0);
        let along = [velocity.value(0), velocity.value(1)];
        match self {
            Flow::Elements(_) => {
                add_advection(problem, REGION, &along, field, &one);
                let excess = material_rate(problem, velocity, field, 0);
                let factors = (&one, &one);
                add_streamline_stabilization(
                    problem,
                    REGION,
                    (&along, &[]),
                    field,
                    factors,
                    &excess,
                    false,
                );
            }
            Flow::Volumes(flow) => {
                flow.add_transport(problem, (field, 0), &one, &one, &1e-3.into());
            }
        }
    }
}

fn add_fields(problem: &mut Problem) -> (Field, Field) {
    let dimension = problem.dimension();
    (
        problem.add_field("velocity", dimension, Element::Linear),
        problem.add_field("pressure", 1, Element::Linear),
    )
}

fn prescribe(problem: &mut Problem, field: Field, name: &str, values: &[Expr]) {
    let side = problem.mesh().boundary(name).unwrap();
    for (i, value) in values.iter().enumerate() {
        problem.constrain(field, i, side, value.clone());
    }
}

fn difference(problem: &Problem, state: &State, field: Field, exact: &[Expr]) -> f64 {
    let squares = sum((0..field.components()).map(|i| (field.value(i) - &exact[i]).pow(2.0)));
    problem
        .integrate(state, Region::Volume, &squares, 6)
        .unwrap()
        .sqrt()
}

const SIDES: [&str; 4] = ["x_min", "x_max", "y_min", "y_max"];

/// Errors of velocity and pressure behind a grid at a Reynolds number of 40.
///
/// The cells are `aspect` times longer than high.
fn kovasznay_errors(method: Method, n: usize, aspect: usize) -> [f64; 2] {
    let reynolds = 40.0;
    let decay = reynolds / 2.0 - f64::sqrt(reynolds * reynolds / 4.0 + 4.0 * PI * PI);
    let mesh = rectangle_mesh([-0.5, 0.0], [0.5, 1.0], [n, n * aspect]);
    let mut problem = Problem::new(mesh);
    let (u, p) = add_fields(&mut problem);
    method.add_flow(&mut problem, (u, p), 1.0, 1.0 / reynolds);
    let [x, y] = [0, 1].map(Expr::coordinate);
    let growth = (decay * &x).exp();
    let exact = [
        1.0 - &growth * (2.0 * PI * &y).cos(),
        decay / (2.0 * PI) * &growth * (2.0 * PI * &y).sin(),
    ];
    let pressure = -0.5 * (2.0 * decay * &x).exp();
    for name in SIDES {
        prescribe(&mut problem, u, name, &exact);
    }
    problem.constrain_point(p, 0, [-0.5, 0.0, 0.0], pressure.clone());
    let mut state = problem.zero_state();
    problem.solve(&mut state, &SolveOptions::default()).unwrap();
    // The pressure at a single point is less accurate than elsewhere.
    let offset = problem.integrate(&state, Region::Volume, &(p.value(0) - &pressure), 6);
    [
        difference(&problem, &state, u, &exact),
        difference(&problem, &state, p, &[pressure + offset.unwrap()]),
    ]
}

/// The exact solution of Kovasznay.
#[test]
fn flow_behind_grid_converges() {
    for method in Method::ALL {
        for aspect in [1, 8] {
            let [coarse, fine] = [16, 32].map(|n| kovasznay_errors(method, n, aspect));
            let rates = [0, 1].map(|i| (coarse[i] / fine[i]).log2());
            println!("{method:?}: rates {rates:?}, errors {fine:?}");
            assert!(rates[0] > 1.8 && rates[1] > 1.3, "{rates:?}");
        }
    }
}

#[test]
fn fluid_at_rest_stays_at_rest() {
    for method in Method::ALL {
        let mut problem = Problem::new(rectangle_mesh([0.0; 2], [1.0; 2], [5, 5]));
        let (u, p) = add_fields(&mut problem);
        let flow = method.add_flow(&mut problem, (u, p), 2.0, 0.1);
        flow.add_force(&mut problem, &[0.0.into(), (-20.0).into()]);
        for name in SIDES {
            prescribe(&mut problem, u, name, &[0.0.into(), 0.0.into()]);
        }
        problem.constrain_point(p, 0, [0.0, 1.0, 0.0], 0.0);
        let mut state = problem.zero_state();
        problem.solve(&mut state, &SolveOptions::default()).unwrap();
        let weight = 20.0 * (1.0 - Expr::coordinate(1));
        let errors = [
            difference(&problem, &state, u, &[0.0.into(), 0.0.into()]),
            difference(&problem, &state, p, &[weight]),
        ];
        assert!(errors.iter().all(|&error| error < 1e-9), "{errors:?}");
    }
}

/// Flow around a turning cylinder, whose wall has cells 10000 times longer than high.
#[test]
fn flat_cells_on_a_curved_wall_do_not_disturb_a_vortex() {
    let (outer, size) = (1.5, 0.1);
    let mut sketch = Sketch::default();
    let sides = [("outer", outer), ("inner", 1.0)];
    let [around, inner] = sides.map(|(name, radius)| sketch.circle(name, [0.0; 2], radius));
    sketch.domain("fluid", &[&[around], &[inner]]);
    let options = MeshOptions {
        max_angle: size,
        ..MeshOptions::with_size(size)
    };
    let mesh = mesh_sketch(&sketch, &options).unwrap();
    let layers = BoundaryLayers {
        boundaries: vec![mesh.boundary("inner").unwrap()],
        domains: Vec::new(),
        heights: (0..10).map(|i| 1e-5 * 1.3_f64.powi(i)).collect(),
    };
    let mesh = mesh.with_layers(&layers).unwrap();
    let [x, y] = [0, 1].map(Expr::coordinate);
    let square = x.pow(2.0) + y.pow(2.0);
    let exact = [-&y / &square, &x / &square];
    for method in Method::ALL {
        let mut problem = Problem::new(mesh.clone());
        let (u, p) = add_fields(&mut problem);
        method.add_flow(&mut problem, (u, p), 1.0, 1e-2);
        for (name, _) in sides {
            prescribe(&mut problem, u, name, &exact);
        }
        problem.constrain_point(p, 0, [1.0, 0.0, 0.0], 0.0);
        let mut state = problem.zero_state();
        problem.solve(&mut state, &SolveOptions::default()).unwrap();
        let [high, low] = sides.map(|(name, _)| {
            let side = Region::Boundary(problem.mesh().boundary(name).unwrap());
            let integral = |value: Expr| problem.integrate(&state, side, &value, 2).unwrap();
            integral(p.value(0)) / integral(1.0.into())
        });
        let rise = (high - low) / (0.5 * (1.0 - 1.0 / (outer * outer)));
        println!("{method:?}: pressure rise {rise:.4}");
        // The square of the size compared to the radius.
        assert!((rise - 1.0).abs() < size * size, "{rise}");
    }
}

/// Heat is carried from a hot wall to a cold one by a flow that no wall lets through.
#[test]
fn volumes_conserve_what_they_carry() {
    let mut sketch = Sketch::default();
    let corners = [[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]];
    let sides = sketch.polygon(&corners, &["floor", "cold", "lid", "hot"]);
    sketch.domain("fluid", &[&sides]);
    let mesh = mesh_sketch(&sketch, &MeshOptions::with_size(0.1)).unwrap();
    let mut problem = Problem::new(mesh);
    let (u, p) = add_fields(&mut problem);
    let heat = problem.add_field("temperature", 1, Element::Linear);
    let [density, viscosity, conductivity] = [1.0, 1e-3, 2e-3].map(Expr::constant);
    let place = (DOMAIN, &[][..]);
    let flow = VolumeFlow::add(&mut problem, place, u, p, &density, &viscosity, false);
    let [x, y] = [0, 1].map(Expr::coordinate);
    // Forces belong to the balance of mass as well.
    flow.add_force(&mut problem, REGION, &[y, 0.1 * heat.value(0)]);
    let lid = 16.0 * (&x * (1.0 - &x)).pow(2.0);
    let zero = Expr::constant(0.0);
    for name in ["cold", "hot", "floor"] {
        prescribe(&mut problem, u, name, &[zero.clone(), zero.clone()]);
    }
    prescribe(&mut problem, u, "lid", &[lid, zero.clone()]);
    problem.constrain_point(p, 0, [0.0; 3], 0.0);
    flow.carry(&mut problem, heat, (&density, &conductivity), &1e-4.into());
    add_heat_conduction(&mut problem, REGION, heat, &conductivity);
    prescribe(&mut problem, heat, "cold", &[zero]);
    prescribe(&mut problem, heat, "hot", &[Expr::constant(1.0)]);
    let mut state = problem.zero_state();
    let options = SolveOptions {
        tolerance: 1e-10,
        ..SolveOptions::default()
    };
    problem
        .solve_gradually(&mut state, &options, &mut |_, _| ())
        .unwrap();
    let [hot, cold] = ["hot", "cold"].map(|name| {
        let wall = problem.mesh().boundary(name).unwrap();
        problem.reaction(&state, heat, 0, wall).unwrap()
    });
    println!("heat of the walls {hot} {cold}");
    assert!((hot + cold).abs() < 1e-7 * hot.abs(), "{hot} {cold}");
}

/// Laminar flow around a cylinder in a channel, a benchmark by Schäfer and Turek, with the precise
/// values in ref. Cach2025.
#[test]
fn drag_and_lift_of_cylinder_match_benchmark() {
    let (length, height, radius) = (2.2, 0.41, 0.05);
    let mut sketch = Sketch::default();
    let channel = sketch.polygon(
        &[[0.0, 0.0], [length, 0.0], [length, height], [0.0, height]],
        &["wall", "outlet", "wall", "inlet"],
    );
    let cylinder = sketch.circle("cylinder", [0.2, 0.2], radius);
    sketch.refine(cylinder, 0.0015);
    sketch.domain("fluid", &[&channel, &[cylinder]]);
    let options = MeshOptions {
        growth: 0.05,
        ..MeshOptions::with_size(0.02)
    };
    let mesh = mesh_sketch(&sketch, &options).unwrap();
    for method in Method::ALL {
        let mut problem = Problem::new(mesh.clone());
        let (u, p) = add_fields(&mut problem);
        method.add_flow(&mut problem, (u, p), 1.0, 1e-3);
        let y = Expr::coordinate(1);
        let profile = 4.0 * 0.3 * &y * (height - &y) / (height * height);
        let zero = Expr::constant(0.0);
        prescribe(&mut problem, u, "inlet", &[profile, zero.clone()]);
        prescribe(&mut problem, u, "wall", &[zero.clone(), zero.clone()]);
        prescribe(&mut problem, u, "cylinder", &[zero.clone(), zero]);
        let mut state = problem.zero_state();
        let report = problem.solve(&mut state, &SolveOptions::default()).unwrap();
        // The mean velocity is 0.2. The cylinder acts on the fluid with the opposite force.
        let scale = 2.0 / (0.2_f64.powi(2) * 2.0 * radius);
        let side = problem.mesh().boundary("cylinder").unwrap();
        let [drag, lift] = [0, 1].map(|i| -scale * problem.reaction(&state, u, i, side).unwrap());
        println!(
            "{method:?}: drag {drag:.4} lift {lift:.5}, {} unknowns, {} iterations",
            problem.dof_count(),
            report.newton_iterations,
        );
        assert!((drag / 5.57953523384 - 1.0).abs() < 1e-2, "{drag}");
        assert!((lift / 0.010618948146 - 1.0).abs() < 0.05, "{lift}");
    }
}

/// Natural convection in a cavity heated from the side, values of ref. Gjesdal2003.
#[test]
fn natural_convection_matches_benchmark() {
    let prandtl = 0.71;
    for method in Method::ALL {
        for (rayleigh, nusselt) in [(1e4, 2.245), (1e5, 4.522)] {
            let mut problem = Problem::new(rectangle_mesh([0.0; 2], [1.0; 2], [56, 56]));
            let (u, p) = add_fields(&mut problem);
            let t = problem.add_field("temperature", 1, Element::Linear);
            let flow = method.add_flow(&mut problem, (u, p), 1.0, prandtl);
            add_heat_conduction(&mut problem, REGION, t, &1.0.into());
            flow.add_transport(&mut problem, u, t);
            let buoyancy = rayleigh * prandtl * t.value(0);
            flow.add_force(&mut problem, &[0.0.into(), buoyancy]);
            for name in SIDES {
                prescribe(&mut problem, u, name, &[0.0.into(), 0.0.into()]);
            }
            prescribe(&mut problem, t, "x_min", &[1.0.into()]);
            prescribe(&mut problem, t, "x_max", &[0.0.into()]);
            problem.constrain_point(p, 0, [0.0; 3], 0.0);
            let mut state = problem.zero_state();
            let report = problem.solve(&mut state, &SolveOptions::default()).unwrap();
            let hot = problem.mesh().boundary("x_min").unwrap();
            let heat = problem.reaction(&state, t, 0, hot).unwrap();
            println!(
                "{method:?}: Ra {rayleigh:e}: Nu {heat:.4}, {} iterations",
                report.newton_iterations
            );
            assert!((heat / nusselt - 1.0).abs() < 1e-2, "{heat} {nusselt}");
        }
    }
}
