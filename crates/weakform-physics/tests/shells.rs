//! Shells in space, compared to exact solutions and to solids.

use std::f64::consts::{PI, SQRT_2};

use weakform_fem::{Element, Field, Problem, Region, SolveOptions, State};
use weakform_mesh::box_mesh;
use weakform_physics::*;
use weakform_symbolic::Expr;

const YOUNGS_MODULUS: f64 = 1000.0;

/// A surface given by two parameters from 0 to 1.
fn sheet(divisions: [usize; 2], place: impl Fn(f64, f64) -> [f64; 3]) -> Problem {
    let mesh = box_mesh([1.0; 3], [divisions[0], divisions[1], 1]);
    let top = mesh.boundary("z_max").unwrap();
    let mesh = mesh.surface(&[top]).mapped(|[x, y, _]| place(x, y));
    Problem::new(mesh)
}

fn side(problem: &Problem, name: &str) -> Region {
    let name = format!("z_max/{name}");
    Region::Boundary(problem.mesh().boundary(&name).unwrap())
}

fn stiffness(poisson_ratio: f64, thickness: f64) -> ShellStiffness {
    ShellStiffness {
        youngs_modulus: YOUNGS_MODULUS.into(),
        poisson_ratio: poisson_ratio.into(),
        thickness: thickness.into(),
        shear_factor: (5.0 / 6.0).into(),
        free_strain: 0.0.into(),
        free_curvature: 0.0.into(),
    }
}

fn add_shell(problem: &mut Problem, poisson_ratio: f64, thickness: f64) -> Shell {
    let shell = Shell {
        displacement: problem.add_field("displacement", 3, Element::Quadratic),
        rotation: problem.add_field("rotation", 3, Element::Quadratic),
        shear: problem.add_field("shear", 2, Element::Constant),
        stretch: problem.add_field("stretch", 3, Element::Constant),
    };
    let stiffness = stiffness(poisson_ratio, thickness);
    shell.add(problem, Region::Volume, &stiffness);
    shell
}

/// Keeps an edge in a plane of symmetry with a normal along an axis.
fn mirror(problem: &mut Problem, shell: &Shell, name: &str, axis: usize) {
    let Region::Boundary(edge) = side(problem, name) else {
        unreachable!()
    };
    problem.constrain(shell.displacement, axis, edge, 0.0);
    for other in (0..3).filter(|&other| other != axis) {
        problem.constrain(shell.rotation, other, edge, 0.0);
    }
}

fn solve(problem: &Problem) -> State {
    let mut state = problem.zero_state();
    problem.solve(&mut state, &SolveOptions::default()).unwrap();
    state
}

fn movement(problem: &Problem, state: &State, field: Field, at: [f64; 3]) -> [f64; 3] {
    [0, 1, 2].map(|i| {
        problem
            .evaluate(state, &field.value(i), at)
            .unwrap()
            .unwrap()
    })
}

#[test]
fn a_ring_bends_however_thin_it_is() {
    // A quarter of a ring under a pressure that varies with twice the angle. It keeps its
    // length: the deflection is p r^4/(9 D).
    for thickness in [1e-2_f64, 1e-4] {
        let angle = |y: f64| (0.5 * PI * y).sin_cos();
        let mut problem = sheet([2, 10], |x, y| [0.3 * x, angle(y).0, angle(y).1]);
        let shell = add_shell(&mut problem, 0.0, thickness);
        for (name, axis) in [("x_min", 0), ("y_min", 1), ("y_max", 2)] {
            mirror(&mut problem, &shell, name, axis);
        }
        let [y, z] = [1, 2].map(Expr::coordinate);
        let load = thickness.powi(3) * (&z * &z - &y * &y);
        let force = [0.0.into(), &load * &y, &load * &z];
        add_force(&mut problem, Region::Volume, shell.displacement, &force);
        let state = solve(&problem);
        let top = movement(&problem, &state, shell.displacement, [0.0, 0.0, 1.0])[2];
        let exact = 12.0 / 9.0 / YOUNGS_MODULUS;
        println!("thickness {thickness}: {top} instead of {exact}");
        assert!((top / exact - 1.0).abs() < 0.02);
    }
}

#[test]
fn a_folded_sheet_is_a_beam() {
    // An angle profile that is clamped at one end and pulled along its axis of symmetry.
    let (length, width, thickness): (f64, f64, f64) = (2.0, 0.2, 0.01);
    let mut problem = sheet([16, 8], |x, y| {
        let along = width * (2.0 * y - 1.0);
        [length * x, (-along).max(0.0), along.max(0.0)]
    });
    let shell = add_shell(&mut problem, 0.0, thickness);
    let Region::Boundary(end) = side(&problem, "x_min") else {
        unreachable!()
    };
    for i in 0..3 {
        problem.constrain(shell.displacement, i, end, 0.0);
        problem.constrain(shell.rotation, i, end, 0.0);
    }
    let total = 1e-3;
    let part = total / (2.0 * width) / SQRT_2;
    let tip = side(&problem, "x_max");
    let force = [0.0, part, part].map(Expr::from);
    add_force(&mut problem, tip, shell.displacement, &force);
    let state = solve(&problem);
    let corner = [length, 0.0, 0.0];
    let [_, y, z] = movement(&problem, &state, shell.displacement, corner);
    let moved = (y + z) / SQRT_2;
    let second_moment = 2.0 * thickness * width.powi(3) / 24.0;
    let exact = total * length.powi(3) / (3.0 * YOUNGS_MODULUS * second_moment);
    println!("{moved} instead of {exact}");
    assert!((moved / exact - 1.0).abs() < 0.02);
}

#[test]
fn a_cap_agrees_with_a_solid() {
    // A sphere with holes at both poles, pinched at the equator: it bends in two directions.
    let (thickness, poisson_ratio) = (0.05, 0.3);
    let place = |radius: f64, x: f64, y: f64| {
        let (around, up) = (0.5 * PI * x, 0.4 * PI * y);
        let r = radius * up.cos();
        [r * around.cos(), r * around.sin(), radius * up.sin()]
    };
    let load = |factor: f64| {
        let [x, y] = [0, 1].map(Expr::coordinate);
        let size = factor * (&x * &x - &y * &y);
        [&size * &x, &size * &y, 0.0.into()]
    };
    let middle = |x: f64| place(1.0, x, 0.0);

    let mut problem = sheet([14, 14], |x, y| place(1.0, x, y));
    let shell = add_shell(&mut problem, poisson_ratio, thickness);
    for (name, axis) in [("x_min", 1), ("x_max", 0), ("y_min", 2)] {
        mirror(&mut problem, &shell, name, axis);
    }
    let edge = side(&problem, "y_min");
    add_force(&mut problem, edge, shell.displacement, &load(1.0));
    let state = solve(&problem);
    let thin = movement(&problem, &state, shell.displacement, middle(0.0))[0];

    let mesh = box_mesh([1.0; 3], [20, 20, 1])
        .mapped(|[x, y, z]| place(1.0 + thickness * (z - 0.5), x, y));
    let mut problem = Problem::new(mesh);
    let u = problem.add_field("displacement", 3, Element::Quadratic);
    let law = Elasticity::new(YOUNGS_MODULUS, poisson_ratio);
    let stress = law.stress(&problem, u);
    add_elasticity(&mut problem, Region::Volume, u, &stress);
    for (name, axis) in [("x_min", 1), ("x_max", 0), ("y_min", 2)] {
        let boundary = problem.mesh().boundary(name).unwrap();
        problem.constrain(u, axis, boundary, 0.0);
    }
    let edge = Region::Boundary(problem.mesh().boundary("y_min").unwrap());
    add_force(&mut problem, edge, u, &load(1.0 / thickness));
    let state = solve(&problem);
    let thick = movement(&problem, &state, u, middle(0.0))[0];
    println!("shell {thin}, solid {thick}");
    assert!((thin / thick - 1.0).abs() < 0.02);
}

#[test]
fn a_skin_of_a_solid_is_the_same_shell() {
    // The same dome alone and as the skin of a solid that is almost too soft to matter.
    let divisions = [6, 6];
    let place = |x: f64, y: f64, z: f64| {
        let [x, y] = [x, y].map(|s| 2.0 * s - 1.0);
        [x, y, 0.5 - 0.2 * (x * x + y * y) - 0.3 * (1.0 - z)]
    };
    let load = [0.02, 0.0, -0.05].map(Expr::from);
    let rim = ["x_min", "x_max", "y_min", "y_max"];
    let thickness = 0.02;

    let mut problem = sheet(divisions, |x, y| place(x, y, 1.0));
    let shell = add_shell(&mut problem, 0.3, thickness);
    for name in rim {
        let Region::Boundary(edge) = side(&problem, name) else {
            unreachable!()
        };
        for i in 0..3 {
            problem.constrain(shell.displacement, i, edge, 0.0);
        }
    }
    add_force(&mut problem, Region::Volume, shell.displacement, &load);
    let state = solve(&problem);
    let at = place(0.4, 0.5, 1.0);
    let alone = movement(&problem, &state, shell.displacement, at);

    let mesh = box_mesh([1.0; 3], [divisions[0], divisions[1], 1]);
    let mut problem = Problem::new(mesh.mapped(|[x, y, z]| place(x, y, z)));
    let top = problem.mesh().boundary("z_max").unwrap();
    let shell = Shell {
        displacement: problem.add_field("displacement", 3, Element::Quadratic),
        rotation: problem.add_field("rotation", 3, Element::Quadratic),
        shear: problem.add_field("shear", 2, Element::Facet),
        stretch: problem.add_field("stretch", 3, Element::Facet),
    };
    for field in [shell.rotation, shell.shear, shell.stretch] {
        problem.restrict_to_boundaries(field, &[top]);
    }
    let stress = Elasticity::new(1e-6, 0.0).stress(&problem, shell.displacement);
    add_elasticity(&mut problem, Region::Volume, shell.displacement, &stress);
    shell.add(
        &mut problem,
        Region::Boundary(top),
        &stiffness(0.3, thickness),
    );
    for name in rim {
        let edge = problem.mesh().boundary(name).unwrap();
        for i in 0..3 {
            problem.constrain(shell.displacement, i, edge, 0.0);
        }
    }
    add_force(
        &mut problem,
        Region::Boundary(top),
        shell.displacement,
        &load,
    );
    let state = solve(&problem);
    let skin = movement(&problem, &state, shell.displacement, at);
    println!("alone {alone:?}, as a skin {skin:?}");
    for (alone, skin) in alone.into_iter().zip(skin) {
        assert!((alone - skin).abs() < 1e-3 * alone.abs());
    }
}
