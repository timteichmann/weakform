//! Differential operators that adapt to the dimension and coordinates of a problem.

use weakform_fem::{Coordinates, Field, Problem, Region};
use weakform_symbolic::{Expr, sum};

/// Components of a second-order tensor.
///
/// Indices 0, 1 and 2 stand for x, y and z, or for the radial, axial and
/// circumferential direction in axisymmetric problems.
pub type Tensor = [[Expr; 3]; 3];

/// The gradient of a vector field; row `i` holds the derivatives of component `i`.
///
/// Components and derivatives in directions without extent are zero, except
/// that radial motion stretches the circumference in axisymmetric problems.
pub fn gradient(problem: &Problem, field: Field) -> Tensor {
    let dimension = problem.dimension();
    assert_eq!(field.components(), dimension, "the field is not a vector");
    std::array::from_fn(|i| {
        std::array::from_fn(|j| {
            if i < dimension && j < dimension {
                field.derivative(i, j)
            } else if i == 2 && j == 2 && problem.coordinates() == Coordinates::Axisymmetric {
                field.value(0) / Expr::coordinate(0)
            } else {
                Expr::constant(0.0)
            }
        })
    })
}

/// The strain of a displacement field, for small deformations.
pub fn small_strain(problem: &Problem, displacement: Field) -> Tensor {
    let gradient = gradient(problem, displacement);
    std::array::from_fn(|i| std::array::from_fn(|j| 0.5 * (&gradient[i][j] + &gradient[j][i])))
}

/// The sum of the diagonal of a tensor.
pub fn trace(tensor: &Tensor) -> Expr {
    sum((0..3).map(|i| tensor[i][i].clone()))
}

/// The divergence of a vector field.
pub fn divergence(problem: &Problem, field: Field) -> Expr {
    trace(&gradient(problem, field))
}

/// Adds the integral of `flux` times the gradient of the test function of a component.
pub fn add_flux(
    problem: &mut Problem,
    region: Region,
    field: Field,
    component: usize,
    flux: &[Expr],
) {
    for (axis, value) in flux.iter().enumerate().take(problem.dimension()) {
        problem.add_term(
            region,
            field.derivative_slot(component, axis),
            value.clone(),
        );
    }
}

/// Adds what a change of a scalar field stores, `capacity` per unit of the field.
pub fn add_storage(problem: &mut Problem, region: Region, field: Field, capacity: &Expr) {
    problem.add_term(region, field.value_slot(0), capacity * field.rate(0));
}

/// Adds a supply per unit volume, or through a unit area of a boundary.
pub fn add_source(problem: &mut Problem, region: Region, field: Field, supply: &Expr) {
    problem.add_term(region, field.value_slot(0), -supply);
}

/// Adds the integral of a tensor contracted with the gradient of a vector test function.
///
/// This is the weak form of minus the divergence of the tensor.
pub fn add_tensor_flux(problem: &mut Problem, region: Region, field: Field, tensor: &Tensor) {
    for (component, row) in tensor.iter().enumerate().take(problem.dimension()) {
        add_flux(problem, region, field, component, row);
    }
    if problem.coordinates() == Coordinates::Axisymmetric {
        let hoop = &tensor[2][2] / Expr::coordinate(0);
        problem.add_term(region, field.value_slot(0), hoop);
    }
}
