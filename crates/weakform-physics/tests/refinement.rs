//! Error estimates and adaptive refinement.

use weakform_fem::{Element, Field, Measure, Problem, Region, SolveOptions, State};
use weakform_mesh::{Mesh, Refinement, box_mesh, rectangle_mesh};
use weakform_symbolic::{Expr, Symbol, sum};

/// Solves Laplace's equation for prescribed values at the whole boundary.
fn solve(
    mesh: Mesh,
    element: Element,
    exact: &Expr,
    start: Option<State>,
) -> (Problem, Field, State) {
    let mut problem = Problem::new(mesh);
    let field = problem.add_field("u", 1, element);
    for axis in 0..problem.dimension() {
        let slot = field.derivative_slot(0, axis);
        problem.add_term(Region::Volume, slot, field.derivative(0, axis));
    }
    for name in problem.mesh().boundary_names().to_vec() {
        let boundary = problem.mesh().boundary(&name).unwrap();
        problem.constrain(field, 0, boundary, exact.clone());
    }
    let mut state = start.unwrap_or_else(|| problem.zero_state());
    problem.solve(&mut state, &SolveOptions::default()).unwrap();
    (problem, field, state)
}

fn gradient_error(problem: &Problem, field: Field, state: &State, exact: &Expr) -> f64 {
    let difference = |axis| {
        let exact = exact.derivative(Symbol::Coordinate(axis));
        (field.derivative(0, axis) - exact).pow(2.0)
    };
    let square = sum((0..problem.dimension()).map(difference));
    let region = Region::Volume;
    problem.integrate(state, region, &square, 8).unwrap().sqrt()
}

/// The cells with the largest errors, which have most of the error together.
fn worst(squares: &[f64]) -> Vec<usize> {
    let mut order: Vec<usize> = (0..squares.len()).collect();
    order.sort_by(|&a, &b| squares[b].total_cmp(&squares[a]));
    let half = squares.iter().sum::<f64>() / 2.0;
    let mut sum = 0.0;
    let is_needed = |&cell: &usize| {
        let is_needed = sum < half;
        sum += squares[cell];
        is_needed
    };
    order.into_iter().take_while(is_needed).collect()
}

/// Potential around the end of a plate, whose gradient is infinite there.
fn singular() -> Expr {
    let (x, y) = (Expr::coordinate(0), Expr::coordinate(1));
    let radius = (x.pow(2.0) + y.pow(2.0)).sqrt();
    ((radius + x) / 2.0).sqrt()
}

#[test]
fn adaptive_refinement_restores_the_order() {
    let exact = singular();
    for (element, steps, rate) in [(Element::Linear, 12, 0.5), (Element::Quadratic, 18, 1.0)] {
        let mesh = rectangle_mesh([-1.0, 0.0], [1.0, 1.0], [8, 4]);
        let (mut problem, field, mut state) = solve(mesh, element, &exact, None);
        let mut errors = Vec::new();
        for _ in 0..steps {
            let error = gradient_error(&problem, field, &state, &exact);
            let estimate = problem
                .estimate_error(&state, field, Measure::Derivatives)
                .unwrap();
            let estimated = estimate.squares.iter().sum::<f64>().sqrt();
            assert!(
                (0.5..1.1).contains(&(estimated / error)),
                "{estimated} {error}"
            );
            errors.push((problem.dof_count() as f64, error));
            let refinement = problem.mesh().refined(&worst(&estimate.squares));
            (problem, _, state) = solve(refinement.mesh, element, &exact, None);
        }
        let (first, last) = (errors[steps / 2], errors[steps - 1]);
        let actual = (first.1 / last.1).ln() / (last.0 / first.0).ln();
        assert!(actual > 0.9 * rate, "{actual} {rate}");
    }
}

#[test]
fn solutions_are_transferred_exactly() {
    let (x, y, z) = (
        Expr::coordinate(0),
        Expr::coordinate(1),
        Expr::coordinate(2),
    );
    let linear = &x - 2.0 * &y + 3.0 * &z;
    let quadratic = &x * &y - z.pow(2.0) + &x;
    let create = |mesh: Mesh| {
        let mut problem = Problem::new(mesh);
        let fields = [
            (problem.add_field("a", 2, Element::Linear), &linear),
            (problem.add_field("b", 1, Element::Quadratic), &quadratic),
            (
                problem.add_field("c", 2, Element::DiscontinuousLinear),
                &linear,
            ),
        ];
        let constant = problem.add_field("d", 1, Element::Constant);
        let mut state = problem.zero_state();
        for (field, value) in fields {
            for component in 0..field.components() {
                let value = value * (component as f64 + 1.0);
                problem
                    .interpolate(&mut state, field, component, &value)
                    .unwrap();
            }
        }
        problem
            .interpolate(&mut state, constant, 0, &2.0.into())
            .unwrap();
        let fields = [fields[0].0, fields[1].0, fields[2].0, constant];
        (problem, fields, state)
    };
    let (coarse, _, state) = create(box_mesh([1.0, 2.0, 1.0], [2, 2, 1]));
    let refinement = coarse.mesh().refined(&[3, 17]);
    let (problem, fields, expected) = create(refinement.mesh.clone());
    let actual = problem.transfer(&coarse, &state, &refinement);
    let difference = |state: &State, field: Field| {
        let square = sum((0..field.components()).map(|c| field.value(c).pow(2.0)));
        problem
            .integrate(state, Region::Volume, &square, 4)
            .unwrap()
    };
    for field in fields {
        let [a, b] = [&expected, &actual].map(|state| difference(state, field));
        assert!((a - b).abs() < 1e-12 * a, "{a} {b}");
    }
    for position in [[0.1, 0.2, 0.3], [0.9, 1.9, 0.5]] {
        let value = fields[1].value(0);
        let [a, b] = [&expected, &actual]
            .map(|state| problem.evaluate(state, &value, position).unwrap().unwrap());
        assert!((a - b).abs() < 1e-12, "{a} {b}");
    }
}

#[test]
fn solutions_move_between_refinements_of_the_same_mesh() {
    let base = box_mesh([1.0, 2.0, 1.0], [2, 2, 1]);
    let [x, y, z] = [0, 1, 2].map(Expr::coordinate);
    let linear = &x - 2.0 * &y + 3.0 * &z;
    let quadratic = &x * &y - z.pow(2.0) + &x;
    let create = |mesh: Mesh| {
        let mut problem = Problem::new(mesh);
        let elements = [
            (Element::Quadratic, &quadratic),
            (Element::DiscontinuousLinear, &linear),
            (Element::Constant, &quadratic),
        ];
        let fields = elements.map(|(element, value)| {
            (
                problem.add_field(&format!("{element:?}"), 1, element),
                value,
            )
        });
        let mut state = problem.zero_state();
        for (field, value) in fields {
            problem.interpolate(&mut state, field, 0, value).unwrap();
        }
        (problem, fields, state)
    };
    // One is finer at one end and the other one at the other end.
    let [old, new] = [[0, 1], [20, 23]].map(|cells| {
        (0..4).fold(Refinement::none(&base), |parts, _| {
            let is_chosen = |&cell: &usize| cells.contains(&parts.parents[cell]);
            let cells: Vec<usize> = (0..parts.parents.len()).filter(is_chosen).collect();
            parts.refined(&cells)
        })
    });
    let (source, _, state) = create(old.mesh.clone());
    let (problem, fields, _) = create(new.mesh.clone());
    let states = [state.clone(), state];
    let results = problem.transfer_between(&source, &states, &new, &old);
    assert_eq!(results.len(), 2);
    let [total, expected] = [(&problem, &results[1]), (&source, &states[1])].map(|(p, state)| {
        // The integral of the field with constant values.
        let integrand = fields[2].0.value(0);
        p.integrate(state, Region::Volume, &integrand, 1).unwrap()
    });
    assert!((total / expected - 1.0).abs() < 1e-12, "{total} {expected}");
    for (field, value) in &fields[..2] {
        let error = (field.value(0) - *value).pow(2.0);
        let error = problem.integrate(&results[1], Region::Volume, &error, 4);
        assert!(error.unwrap() < 1e-24);
    }
}

#[test]
fn jumps_show_shocks_and_material_edges_count_not() {
    let mesh = rectangle_mesh([0.0; 2], [2.0, 1.0], [10, 5]);
    let domains: Vec<usize> = (0..mesh.cell_count())
        .map(|cell| {
            usize::from(
                mesh.cell_points(cell)
                    .iter()
                    .any(|point| point[0] > 1.0 + 1e-9),
            )
        })
        .collect();
    let mesh = mesh.with_domains(vec!["a".to_owned(), "b".to_owned()], &domains);
    let mut problem = Problem::new(mesh);
    let kinked = problem.add_field("kinked", 1, Element::Linear);
    let shock = problem.add_field("shock", 1, Element::Constant);
    let still = problem.add_field("still", 1, Element::Quadratic);
    let mut state = problem.zero_state();
    let kink = |_: usize, [x, ..]: [f64; 3]| (x - 1.0).max(0.0);
    problem.set_values(&mut state, kinked, 0, kink);
    let step = |_: usize, [x, ..]: [f64; 3]| if x < 0.4 { 1.0 } else { 0.0 };
    problem.set_values(&mut state, shock, 0, step);
    problem
        .interpolate(&mut state, still, 0, &0.3.into())
        .unwrap();
    let squares = |field| {
        problem
            .estimate_error(&state, field, Measure::Derivatives)
            .unwrap()
            .squares
    };
    assert!(squares(kinked).iter().all(|&square| square < 1e-20));
    assert!(squares(still).iter().all(|&square| square == 0.0));
    for (cell, square) in squares(shock).into_iter().enumerate() {
        let points = problem.mesh().cell_points(cell);
        let count = points[..3]
            .iter()
            .filter(|p| (p[0] - 0.4).abs() < 1e-9)
            .count();
        assert_eq!(square > 0.0, count == 2, "{points:?}");
    }
}
