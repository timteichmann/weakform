//! Equations that follow from the energy of a material.
//!
//! The free energy per volume depends on strains, the magnetic flux density, the electric field
//! and the temperature. Its derivatives are the stress, the magnetic field, the electric
//! displacement and the entropy, so that each effect comes with its counterpart. As it depends on
//! the electric field and not on the displacement, energies of electric fields count negative.

use weakform_fem::{Coordinates, Field, Problem};
use weakform_symbolic::{Expr, Slot, Symbol, sum};

use crate::electric::electric_field;
use crate::magnetic::flux_density;
use crate::operators::{Tensor, trace};

/// The free energy of a material per volume.
#[derive(Clone, Debug)]
pub struct FreeEnergy {
    /// It may contain [`missing_strain`].
    pub value: Expr,
    /// The strains in directions that the model leaves out, or zero.
    pub missing: [Expr; 3],
}

/// Stands for the strain along an axis that the model leaves out.
///
/// There are no more than three coordinates, so these are never used otherwise.
pub fn missing_strain(axis: usize) -> Expr {
    Expr::symbol(Symbol::Coordinate(2000 + axis))
}

/// All symbols in an expression, each of them once.
pub fn symbols(expr: &Expr) -> Vec<Symbol> {
    let found = std::cell::RefCell::new(Vec::new());
    expr.substitute(&|symbol| {
        found.borrow_mut().push(symbol);
        None
    });
    let mut found = found.into_inner();
    found.sort_unstable();
    found.dedup();
    found
}

/// The time derivative of an expression that contains fields and their gradients.
pub fn total_rate(value: &Expr) -> Expr {
    sum(symbols(value).into_iter().filter_map(|symbol| {
        let Symbol::Field(slot) = symbol else {
            return None;
        };
        let part = slot.part.to_rate()?;
        let rate = Expr::symbol(Symbol::Field(Slot { part, ..slot }));
        Some(value.derivative(symbol) * rate)
    }))
}

impl FreeEnergy {
    /// Puts the strains into directions that the model leaves out.
    fn complete(&self, value: &Expr) -> Expr {
        value.substitute(&|symbol| {
            let mut axes = 0..3;
            let axis = axes.find(|&axis| symbol == Symbol::Coordinate(2000 + axis))?;
            Some(self.missing[axis].clone())
        })
    }

    pub fn density(&self) -> Expr {
        self.complete(&self.value)
    }

    /// The derivative by the value or a derivative of a field.
    pub fn by(&self, slot: Slot) -> Expr {
        self.complete(&self.value.derivative(Symbol::Field(slot)))
    }

    pub fn stress(&self, problem: &Problem, displacement: Field) -> Tensor {
        let dimension = problem.dimension();
        std::array::from_fn(|i| {
            std::array::from_fn(|j| {
                if i < dimension && j < dimension {
                    self.by(displacement.derivative_slot(i, j))
                } else if i != j {
                    0.0.into()
                } else if problem.coordinates() == Coordinates::Axisymmetric {
                    // The strain around the axis is the displacement divided by the radius.
                    Expr::coordinate(0) * self.by(displacement.value_slot(0))
                } else {
                    self.complete(&self.value.derivative(Symbol::Coordinate(2000 + i)))
                }
            })
        })
    }

    /// The magnetic field, with the components of [`flux_density`].
    pub fn magnetic_field(&self, problem: &Problem, potential: Field) -> Vec<Expr> {
        let by = |component, axis| self.by(potential.derivative_slot(component, axis));
        if potential.components() == 3 {
            return [(1, 2), (2, 0), (0, 1)].map(|(i, j)| by(j, i)).to_vec();
        }
        match (problem.dimension(), problem.coordinates()) {
            (1, _) => vec![-by(0, 0)],
            (_, Coordinates::Cartesian) => vec![by(0, 1), -by(0, 0)],
            (_, Coordinates::Axisymmetric) => vec![-by(0, 1), by(0, 0)],
        }
    }

    /// The stress with which the field acts on the material as a whole.
    ///
    /// It follows from the change of the energy with a deformation that carries the flux
    /// along, also if the material saturates. The part of the energy without a field acts
    /// through the strains alone. The components are those of [`flux_density`]. The potential
    /// of an electric field, if there is one, belongs to [`FreeEnergy::electric_stress`].
    pub fn field_stress(
        &self,
        problem: &Problem,
        potential: Field,
        electric: Option<Field>,
    ) -> Tensor {
        let field = self.magnetic_field(problem, potential);
        let flux = flux_density(problem, potential);
        // All strains stay the same, also those that follow from the field.
        let value = match electric {
            Some(electric) => without(&self.value, electric),
            None => self.value.clone(),
        };
        let product = sum(field.iter().zip(&flux).map(|(h, b)| h * b));
        let pressure = product - self.complete(&(&value - without(&value, potential)));
        // In one dimension, the field is perpendicular to the axis.
        let first = usize::from(problem.dimension() == 1);
        let component = |vector: &[Expr], i: usize| {
            let own = i.checked_sub(first).and_then(|i| vector.get(i));
            own.cloned().unwrap_or(0.0.into())
        };
        std::array::from_fn(|i| {
            std::array::from_fn(|j| {
                let product = component(&field, i) * component(&flux, j);
                if i == j { product - &pressure } else { product }
            })
        })
    }

    /// The electric displacement along the axes of the model.
    pub fn displacement(&self, problem: &Problem, potential: Field) -> Vec<Expr> {
        // The field is minus the gradient of the potential.
        let axes = 0..problem.dimension();
        axes.map(|axis| self.by(potential.derivative_slot(0, axis)))
            .collect()
    }

    /// The same as [`FreeEnergy::field_stress`] for an electric field, whose potential the
    /// deformation carries along.
    pub fn electric_stress(&self, problem: &Problem, potential: Field) -> Tensor {
        let field = electric_field(problem, potential);
        let displacement = self.displacement(problem, potential);
        let energy = self.complete(&(&self.value - without(&self.value, potential)));
        let component = |vector: &[Expr], i: usize| vector.get(i).cloned().unwrap_or(0.0.into());
        std::array::from_fn(|i| {
            std::array::from_fn(|j| {
                let product = component(&field, i) * component(&displacement, j);
                if i == j { product + &energy } else { product }
            })
        })
    }

    /// The entropy, without that of the heat capacity unless the energy contains it.
    pub fn entropy(&self, temperature: Field) -> Expr {
        -self.by(temperature.value_slot(0))
    }
}

/// The value if a field is zero everywhere.
fn without(value: &Expr, field: Field) -> Expr {
    value.substitute(&|symbol| match symbol {
        Symbol::Field(slot) if slot.field == field.id() => Some(0.0.into()),
        _ => None,
    })
}

/// The energy of isotropic linear elasticity.
///
/// `free` is the strain without stress.
pub fn elastic_energy(
    (youngs_modulus, poisson_ratio): (&Expr, &Expr),
    strain: &Tensor,
    free: &Expr,
) -> Expr {
    let (e, nu) = (youngs_modulus, poisson_ratio);
    let shear = e / (2.0 * (1.0 + nu));
    let lame = e * nu / ((1.0 + nu) * (1.0 - 2.0 * nu));
    let elastic: Tensor = std::array::from_fn(|i| {
        std::array::from_fn(|j| match i == j {
            true => &strain[i][j] - free,
            false => strain[i][j].clone(),
        })
    });
    let squares = sum(elastic.iter().flatten().map(|value| value.pow(2.0)));
    0.5 * lame * trace(&elastic).pow(2.0) + shear * squares
}

/// The energy of a magnetic field for a permeability that does not depend on it.
///
/// `remanence` is the flux density without a field.
pub fn magnetic_energy(permeability: &Expr, flux: &[Expr], remanence: Option<&[Expr]>) -> Expr {
    let squares = flux.iter().enumerate().map(|(i, value)| match remanence {
        Some(remanence) => (value - &remanence[i]).pow(2.0),
        None => value.pow(2.0),
    });
    0.5 * sum(squares) / permeability
}

#[cfg(test)]
mod tests {
    use weakform_fem::Element;
    use weakform_mesh::rectangle_mesh;
    use weakform_symbolic::Graph;

    use super::*;

    /// The value of an expression if two potentials have these slopes.
    fn evaluate(expr: &Expr, potentials: [Field; 2], slopes: [[f64; 2]; 2]) -> f64 {
        let value = expr.substitute(&|symbol| {
            let mut places = (0..4).map(|index| (index / 2, index % 2));
            let (which, axis) = places.find(|&(which, axis)| {
                symbol == Symbol::Field(potentials[which].derivative_slot(0, axis))
            })?;
            Some(slopes[which][axis].into())
        });
        let mut graph = Graph::default();
        let root = graph.insert(&value);
        let mut result = [0.0];
        let program = graph.compile(&[root]);
        program.evaluate(&[], &mut Vec::new(), &mut result);
        result[0]
    }

    #[test]
    fn forces_of_fields_follow_from_a_deformation_that_carries_them() {
        let mut problem = Problem::new(rectangle_mesh([0.0, 0.0], [1.0, 1.0], [1, 1]));
        let [magnetic, electric] =
            ["a", "v"].map(|name| problem.add_field(name, 1, Element::Linear));
        // It saturates, both fields depend on each other, and part of it exists without them.
        let b = flux_density(&problem, magnetic);
        let e = electric_field(&problem, electric);
        let square = b[0].pow(2.0) + b[1].pow(2.0);
        let mixed = &e[0] * &b[1] * &square - 0.3 * &e[1];
        let energy = FreeEnergy {
            value: 3.0 + 2.0 * &square - 1.5 * (1.0 + &square).ln() - e[0].pow(2.0) + mixed,
            missing: std::array::from_fn(|_| 0.0.into()),
        };
        let (flux, field) = ([0.7, -0.4], [0.5, 0.9]);
        let slopes = |[x, y]: [f64; 2], e: [f64; 2]| [[-y, x], e.map(|value| -value)];
        let potentials = [magnetic, electric];
        let of_flux = energy.field_stress(&problem, magnetic, Some(electric));
        let of_charges = energy.electric_stress(&problem, electric);
        let density = energy.density();
        let without = evaluate(&density, potentials, [[0.0; 2]; 2]);
        // The energy of the same matter after a stretch or shear. The flux through surfaces of
        // the matter and the voltage along lines in it stay the same.
        let energy_after = |i: usize, j: usize, change: f64| {
            let volume = if i == j { 1.0 + change } else { 1.0 };
            let (mut moved, mut turned) = (flux, field);
            moved[i] += change * flux[j];
            turned[j] -= change * field[i] / volume;
            let moved = moved.map(|value| value / volume);
            volume * (evaluate(&density, potentials, slopes(moved, turned)) - without)
        };
        for i in 0..2 {
            for j in 0..2 {
                let small = 1e-5;
                let change = energy_after(i, j, small) - energy_after(i, j, -small);
                let expected = change / (2.0 * small);
                let stress = &of_flux[i][j] + &of_charges[i][j];
                let value = evaluate(&stress, potentials, slopes(flux, field));
                assert!(
                    (value - expected).abs() < 1e-8,
                    "{i}{j}: {value}, {expected}"
                );
            }
        }
    }
}
