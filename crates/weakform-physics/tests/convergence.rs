//! Convergence rates with manufactured solutions in all dimensions and in time.

use std::f64::consts::PI;

use weakform_fem::{
    Coordinates, Element, Field, Problem, Region, SolveOptions, State, TransientOptions, time,
};
use weakform_mesh::{Mesh, box_mesh, interval_mesh, rectangle_mesh};
use weakform_physics::*;
use weakform_symbolic::{Expr, Part, Symbol, sum};

/// Moves inner vertices so that no symmetry of the mesh can hide errors.
fn distort(mut mesh: Mesh, size: f64) -> Mesh {
    let dimension = mesh.dimension();
    mesh.move_interior_vertices(|index, mut point| {
        for (axis, x) in point.iter_mut().enumerate().take(dimension) {
            *x += 0.12 * size * ((index * 3 + axis) as f64 * 12.9898).sin();
        }
        point
    });
    mesh
}

#[derive(Clone, Copy, Debug)]
enum Setting {
    Line,
    Plane,
    Axisymmetric,
    Space,
}

fn create(setting: Setting, n: usize) -> Problem {
    let size = 1.0 / n as f64;
    match setting {
        Setting::Line => Problem::new(distort(interval_mesh(0.0, 1.0, n), size)),
        Setting::Plane => Problem::new(distort(rectangle_mesh([0.0; 2], [1.0; 2], [n, n]), size)),
        // The axis is part of the domain, where 1/r must not cause trouble.
        Setting::Axisymmetric => {
            Problem::axisymmetric(distort(rectangle_mesh([0.0; 2], [1.0; 2], [n, n]), size))
        }
        Setting::Space => Problem::new(distort(box_mesh([1.0; 3], [n; 3]), size)),
    }
}

/// Replaces fields by functions of the coordinates.
fn insert(expr: &Expr, exact: &dyn Fn(usize, usize) -> Expr) -> Expr {
    expr.substitute(&|symbol| {
        let Symbol::Field(slot) = symbol else {
            return None;
        };
        let function = exact(slot.field.0, slot.component);
        Some(match slot.part {
            Part::Value => function,
            Part::Derivative(axis) => function.derivative(Symbol::Coordinate(axis)),
            Part::Rate => function.derivative(Symbol::Time),
            Part::DerivativeRate(axis) => function
                .derivative(Symbol::Coordinate(axis))
                .derivative(Symbol::Time),
            Part::Ahead | Part::AheadRate => unreachable!("only between control volumes"),
        })
    })
}

/// Divergence of a flux of coordinates, written out independently of the library.
fn exact_divergence(problem: &Problem, flux: &[Expr]) -> Expr {
    let plain = sum((0..problem.dimension()).map(|i| flux[i].derivative(Symbol::Coordinate(i))));
    match problem.coordinates() {
        Coordinates::Cartesian => plain,
        Coordinates::Axisymmetric => plain + &flux[0] / Expr::coordinate(0),
    }
}

/// Root mean square errors of the values and gradients of a field.
fn errors(
    problem: &Problem,
    state: &State,
    field: Field,
    exact: &dyn Fn(usize, usize) -> Expr,
) -> [f64; 2] {
    let measure = |exprs: Vec<Expr>| {
        let squares = exprs.iter().map(|e| (e - insert(e, exact)).pow(2.0));
        problem
            .integrate(state, Region::Volume, &sum(squares), 8)
            .unwrap()
            .sqrt()
    };
    let components = 0..field.components();
    let derivatives = components
        .clone()
        .flat_map(|i| (0..problem.dimension()).map(move |j| field.derivative(i, j)));
    [
        measure(components.map(|i| field.value(i)).collect()),
        measure(derivatives.collect()),
    ]
}

/// Thermal stress in which everything is coupled: the conductivity, the
/// stiffness and the free strain depend on the temperature, and deformation
/// generates heat.
fn coupled_errors(setting: Setting, n: usize, element: Element) -> [f64; 4] {
    let mut problem = create(setting, n);
    problem.set_coefficient_degree(2);
    let dimension = problem.dimension();
    let t = problem.add_field("temperature", 1, element);
    let u = problem.add_field("displacement", dimension, element);
    let x: Vec<Expr> = (0..dimension).map(Expr::coordinate).collect();
    let at = |i: usize| x.get(i).cloned().unwrap_or(Expr::constant(0.3));
    let axisymmetric = problem.coordinates() == Coordinates::Axisymmetric;
    let exact = |field: usize, component: usize| {
        let (x, y, z) = (at(0), at(1), at(2));
        if axisymmetric {
            // Smooth functions of the position in space are even or odd in r.
            return match (field, component) {
                (0, _) => 1.0 + 0.5 * x.pow(2.0).cos() * (1.3 * &y).sin(),
                (_, 0) => &x * (1.2 * &y).cos() + 0.3 * x.pow(3.0),
                _ => (1.0 + x.pow(2.0)).ln() * (1.0 + &y),
            };
        }
        match (field, component) {
            (0, _) => 1.0 + (1.3 * &x).sin() * (&y + 0.5 * &z).cos(),
            (_, 0) => (&x + &y).sin() * (1.0 + &z),
            (_, 1) => &x * (1.5 * &y).cos() + &z * &z,
            _ => (0.7 * &x - &z).sin() * (1.0 + &y),
        }
    };
    let conductivity = 1.0 + 0.4 * t.value(0).pow(2.0);
    let stress = Elasticity::new(2.0 - 0.3 * t.value(0), 0.3)
        .with_free_strain(thermal_strain(&0.5.into(), &t.value(0), &1.0.into()))
        .with_out_of_plane(OutOfPlane::Stress)
        .stress(&problem, u);
    let coupling = 0.3 * u.derivative(0, 0) * t.value(0);
    add_heat_conduction(&mut problem, Region::Volume, t, &conductivity);
    add_heat_source(&mut problem, Region::Volume, t, &coupling);
    add_elasticity(&mut problem, Region::Volume, u, &stress);

    // Sources that make the chosen functions the solution.
    let heat_flux: Vec<Expr> = (0..dimension)
        .map(|i| insert(&(&conductivity * t.derivative(0, i)), &exact))
        .collect();
    let exact_stress = stress.clone().map(|row| row.map(|s| insert(&s, &exact)));
    let source = -exact_divergence(&problem, &heat_flux) - insert(&coupling, &exact);
    add_heat_source(&mut problem, Region::Volume, t, &source);
    let force: Vec<Expr> = (0..dimension)
        .map(|i| {
            let divergence = exact_divergence(&problem, &exact_stress[i]);
            match (axisymmetric, i) {
                (true, 0) => &exact_stress[2][2] / Expr::coordinate(0) - divergence,
                _ => -divergence,
            }
        })
        .collect();
    add_force(&mut problem, Region::Volume, u, &force);

    // Prescribed fluxes on one side, prescribed values on the others.
    for name in problem.mesh().boundary_names().to_vec() {
        let side = problem.mesh().boundary(&name).unwrap();
        if name == "x_max" {
            let through = |flux: &[Expr]| sum((0..dimension).map(|i| &flux[i] * Expr::normal(i)));
            let traction: Vec<Expr> = (0..dimension).map(|i| through(&exact_stress[i])).collect();
            add_heat_source(
                &mut problem,
                Region::Boundary(side),
                t,
                &through(&heat_flux),
            );
            add_force(&mut problem, Region::Boundary(side), u, &traction);
        } else if axisymmetric && name == "x_min" {
            problem.constrain(u, 0, side, 0.0);
        } else {
            problem.constrain(t, 0, side, exact(0, 0));
            for i in 0..dimension {
                problem.constrain(u, i, side, exact(1, i));
            }
        }
    }
    let mut state = problem.zero_state();
    // Fast convergence shows that the Jacobian is exact.
    let options = SolveOptions {
        reuse: false,
        ..SolveOptions::default()
    };
    let report = problem.solve(&mut state, &options).unwrap();
    assert!(report.newton_iterations <= 7, "{report:?}");
    let [a, b] = errors(&problem, &state, t, &exact);
    let [c, d] = errors(&problem, &state, u, &exact);
    [a, b, c, d]
}

fn assert_rates(setting: Setting, element: Element, [coarse, fine]: [usize; 2], order: f64) {
    let [a, b] = [coarse, fine].map(|n| coupled_errors(setting, n, element));
    let ratio = (fine as f64 / coarse as f64).ln();
    let rates: [f64; 4] = std::array::from_fn(|i| (a[i] / b[i]).ln() / ratio);
    println!("{setting:?} {element:?}: {a:.2?} -> {b:.6?}, rates {rates:.2?}");
    for (rate, expected) in rates.iter().zip([order + 1.0, order, order + 1.0, order]) {
        assert!(
            *rate > expected - 0.35,
            "{setting:?} {element:?}: {rates:.2?}"
        );
    }
}

#[test]
fn line_converges() {
    assert_rates(Setting::Line, Element::Linear, [20, 40], 1.0);
    assert_rates(Setting::Line, Element::Quadratic, [10, 20], 2.0);
}

#[test]
fn plane_converges() {
    assert_rates(Setting::Plane, Element::Linear, [12, 24], 1.0);
    assert_rates(Setting::Plane, Element::Quadratic, [8, 16], 2.0);
}

#[test]
fn axisymmetric_converges() {
    assert_rates(Setting::Axisymmetric, Element::Linear, [12, 24], 1.0);
    assert_rates(Setting::Axisymmetric, Element::Quadratic, [8, 16], 2.0);
}

#[test]
fn space_converges_with_linear_elements() {
    assert_rates(Setting::Space, Element::Linear, [5, 10], 1.0);
}

#[test]
fn space_converges_with_quadratic_elements() {
    assert_rates(Setting::Space, Element::Quadratic, [3, 6], 2.0);
}

/// Error at the end of a nonlinear transient heat problem with a moving profile.
fn transient_error(options: &TransientOptions) -> (f64, usize) {
    let mut problem = Problem::new(interval_mesh(0.0, 1.0, 30));
    problem.set_coefficient_degree(3);
    let t = problem.add_field("temperature", 1, Element::Quadratic);
    let exact = 2.0 + (PI * Expr::coordinate(0)).sin() * (3.0 * time()).cos();
    let conductivity = 0.1 * t.value(0);
    add_heat_conduction(&mut problem, Region::Volume, t, &conductivity);
    add_heat_storage(&mut problem, Region::Volume, t, &1.0.into());
    let flux = insert(&(conductivity * t.derivative(0, 0)), &|_, _| exact.clone());
    let source = exact.derivative(Symbol::Time) - flux.derivative(Symbol::Coordinate(0));
    add_heat_source(&mut problem, Region::Volume, t, &source);
    for name in ["x_min", "x_max"] {
        let side = problem.mesh().boundary(name).unwrap();
        problem.constrain(t, 0, side, exact.clone());
    }
    let mut state = problem.zero_state();
    let initial = exact.substitute(&|s| (s == Symbol::Time).then(|| 0.0.into()));
    problem.interpolate(&mut state, t, 0, &initial).unwrap();
    let report = problem
        .solve_transient(&mut state, options, |_| {})
        .unwrap();
    assert!((state.time - options.end).abs() < 1e-12);
    (
        errors(&problem, &state, t, &|_, _| exact.clone())[0],
        report.steps,
    )
}

#[test]
fn time_steps_converge_with_second_order() {
    let [coarse, fine] =
        [0.04, 0.02].map(|step| transient_error(&TransientOptions::fixed(1.0, step)).0);
    let rate = (coarse / fine).log2();
    println!("{coarse:e} {fine:e} rate {rate}");
    assert!((rate - 2.0).abs() < 0.25, "{rate}");
}

#[test]
fn adaptive_steps_control_the_error() {
    for tolerance in [1e-3, 1e-5] {
        let options = TransientOptions {
            tolerance: Some(tolerance),
            ..TransientOptions::until(1.0)
        };
        let (error, steps) = transient_error(&options);
        println!("tolerance {tolerance:e}: error {error:e} in {steps} steps");
        // The tolerance limits the error of each step relative to values of about 2.
        assert!(error < 3.0 * tolerance * steps as f64 && steps < 400);
    }
}

/// Heats a bar and returns the change of its temperature at the start, and the number of steps.
fn heated(cells: usize, initial: f64, end: f64, source: impl Fn(Expr) -> Expr) -> (f64, usize) {
    let mut problem = Problem::new(interval_mesh(0.0, cells as f64, cells));
    let t = problem.add_field("temperature", 1, Element::Linear);
    add_heat_storage(&mut problem, Region::Volume, t, &1.0.into());
    add_heat_source(
        &mut problem,
        Region::Volume,
        t,
        &source(t.value(0) - initial),
    );
    let mut state = problem.zero_state();
    problem
        .interpolate(&mut state, t, 0, &initial.into())
        .unwrap();
    let options = TransientOptions::until(end);
    let report = problem.solve_transient(&mut state, &options, |_| ());
    let value = problem.evaluate(&state, &t.value(0), [0.0; 3]).unwrap();
    (value.unwrap() - initial, report.unwrap().steps)
}

#[test]
fn short_events_are_not_missed() {
    let pulse = |_| {
        let edge = |start: f64| ((time() - start) / 1e-3).logistic();
        10.0 * (edge(50.0) - edge(50.1))
    };
    let (change, steps) = heated(1, 0.0, 100.0, pulse);
    assert!((change - 1.0).abs() < 0.02 && steps > 20, "{change}");
    // Without an end of the step at the peaks, all steps could meet the same phase.
    let (change, _) = heated(1, 0.0, 10.0, |_| 1.0 + (200.0 * time()).sin().pow(2.0));
    assert!((change - 15.0).abs() < 0.05, "{change}");
}

#[test]
fn a_sudden_change_starts_a_new_solution() {
    // It is shorter than any step.
    let (change, _) = heated(1, 0.0, 1.0, |_| ((time() - 0.3) / 1e-15).logistic());
    assert!((change - 0.7).abs() < 0.01, "{change}");
}

#[test]
fn accuracy_in_time_does_not_depend_on_what_does_not_change() {
    // Only the first cells are heated, and the zero of a temperature has no meaning.
    let source = |change: Expr| {
        let place = ((0.5 - Expr::coordinate(0)) / 0.1).logistic();
        ((3.0 * time()).sin() - change) * place
    };
    let expected = heated(10, 0.0, 5.0, source);
    for (cells, initial) in [(1000, 0.0), (10, 300.0), (1000, 300.0)] {
        let (change, steps) = heated(cells, initial, 5.0, source);
        assert!((change - expected.0).abs() < 5e-3, "{change} {expected:?}");
        assert!(steps.abs_diff(expected.1) < 20, "{steps} {expected:?}");
    }
}

#[test]
fn steps_without_a_solution_are_divided() {
    // Growth by T^2 leads from 1 to 1/(1 - t). The equation of a single step has no
    // solution if it is longer than 0.25.
    let mut problem = Problem::new(interval_mesh(0.0, 1.0, 2));
    let t = problem.add_field("temperature", 1, Element::Quadratic);
    add_heat_storage(&mut problem, Region::Volume, t, &1.0.into());
    add_heat_source(&mut problem, Region::Volume, t, &t.value(0).pow(2.0));
    let mut state = problem.zero_state();
    problem.interpolate(&mut state, t, 0, &1.0.into()).unwrap();
    let mut steps = Vec::new();
    let options = TransientOptions::fixed(0.6, 0.3);
    let report = problem
        .solve_transient(&mut state, &options, |state| {
            let value = problem.integrate(state, Region::Volume, &t.value(0), 2);
            steps.push((state.time, value.unwrap()));
        })
        .unwrap();
    // Only the ends of the given steps are results.
    assert_eq!((report.steps, steps.len()), (2, 2));
    assert!((steps[0].0 - 0.3).abs() < 1e-12 && (steps[1].0 - 0.6).abs() < 1e-12);
    assert!(report.rejected_steps > 0);
    // Two parts of 0.15, one of first and one of second order: u = c + a u^2.
    let implicit = |c: f64, a: f64| (1.0 - (1.0 - 4.0 * a * c).sqrt()) / (2.0 * a);
    let half = implicit(1.0, 0.15);
    let expected = implicit((4.0 * half - 1.0) / 3.0, 0.1);
    assert!((steps[0].1 / expected - 1.0).abs() < 1e-4, "{steps:?}");
}

#[test]
fn the_step_after_a_divided_one_refers_to_the_whole_step() {
    // As above, but the growth ends after the first step.
    let mut problem = Problem::new(interval_mesh(0.0, 1.0, 2));
    let t = problem.add_field("temperature", 1, Element::Quadratic);
    let rest = 0.3 + 1e-6 - time();
    let is_growing = rest.max(&0.0.into()) / rest.abs();
    add_heat_storage(&mut problem, Region::Volume, t, &1.0.into());
    let supply = is_growing * t.value(0).pow(2.0);
    add_heat_source(&mut problem, Region::Volume, t, &supply);
    let mut state = problem.zero_state();
    problem.interpolate(&mut state, t, 0, &1.0.into()).unwrap();
    let mut values = vec![1.0];
    let options = TransientOptions::fixed(0.6, 0.3);
    let report = problem
        .solve_transient(&mut state, &options, |state| {
            let value = problem.integrate(state, Region::Volume, &t.value(0), 2);
            values.push(value.unwrap());
        })
        .unwrap();
    assert!(report.rejected_steps > 0);
    // The rate is 3 u - 4 u1 + u0 = 0 for steps of the same length.
    let expected = (4.0 * values[1] - values[0]) / 3.0;
    assert!((values[2] / expected - 1.0).abs() < 1e-6, "{values:?}");
}

#[test]
fn bar_vibrates_with_its_natural_frequency() {
    // A bar fixed at one end oscillates in its first mode, period 4 L / c.
    let (e, density) = (4.0_f64, 1.0);
    let period = 4.0 / (e / density).sqrt();
    let mut problem = Problem::new(interval_mesh(0.0, 1.0, 10));
    let u = problem.add_field("displacement", 1, Element::Quadratic);
    let v = problem.add_field("velocity", 1, Element::Quadratic);
    let stress = Elasticity::new(e, 0.3)
        .with_out_of_plane(OutOfPlane::Stress)
        .stress(&problem, u);
    add_elasticity(&mut problem, Region::Volume, u, &stress);
    add_inertia(&mut problem, Region::Volume, u, v, &density.into());
    let left = problem.mesh().boundary("x_min").unwrap();
    problem.constrain(u, 0, left, 0.0);
    let mode = (PI / 2.0 * Expr::coordinate(0)).sin();
    let mut state = problem.zero_state();
    problem.interpolate(&mut state, u, 0, &mode).unwrap();
    let options = TransientOptions::fixed(period, period / 400.0);
    problem
        .solve_transient(&mut state, &options, |_| {})
        .unwrap();
    // After one period the bar is back in its initial shape.
    let difference = (u.value(0) - mode).pow(2.0);
    let error = problem
        .integrate(&state, Region::Volume, &difference, 6)
        .unwrap()
        .sqrt();
    assert!(error < 1e-3, "{error}");
}

/// The start of a field without a rate has no meaning and must not mislead the search.
#[test]
fn fields_without_a_rate_may_start_anywhere() {
    let mut problem = Problem::new(interval_mesh(0.0, 1.0, 4));
    let slow = problem.add_field("slow", 1, Element::Linear);
    let quick = problem.add_field("quick", 1, Element::Linear);
    let region = Region::Volume;
    problem.add_term(region, slow.value_slot(0), slow.rate(0) - 1.0);
    // From twice the solution, Newton's method moves away from it.
    let excess = quick.value(0) - 1.0 - 0.01 * slow.value(0);
    let bent = &excess / (1.0 + 3.0 * excess.max(&0.0.into()).pow(2.0));
    problem.add_term(region, quick.value_slot(0), bent);
    let options = TransientOptions::fixed(1.0, 0.1);
    let mut state = problem.zero_state();
    problem
        .solve_transient(&mut state, &options, |_| ())
        .unwrap();
    let value = problem.evaluate(&state, &quick.value(0), [0.5, 0.0, 0.0]);
    assert!((value.unwrap().unwrap() - 1.01).abs() < 1e-9);
}
