use weakform_fem::{Field, Problem, Region};
use weakform_symbolic::{Expr, sum};

use crate::operators::{Tensor, gradient};

/// A deformation of any size, relative to the initial shape.
#[derive(Clone, Debug)]
pub struct Deformation {
    /// Derivatives of the current position by the initial one.
    pub gradient: Tensor,
    /// Determinant of the gradient: the change of volume.
    pub volume: Expr,
    /// The gradient's inverse transposed times the change of volume, which turns
    /// initial surface vectors into current ones.
    pub cofactor: Tensor,
}

impl Deformation {
    /// The deformation described by a displacement field.
    ///
    /// Without a third dimension the body is kept from stretching in it.
    pub fn new(problem: &Problem, displacement: Field) -> Self {
        let mut gradient = gradient(problem, displacement);
        for (i, row) in gradient.iter_mut().enumerate() {
            row[i] = &row[i] + 1.0;
        }
        let f = &gradient;
        let cofactor: Tensor = std::array::from_fn(|i| {
            std::array::from_fn(|j| {
                let (a, b) = ((i + 1) % 3, (i + 2) % 3);
                let (c, d) = ((j + 1) % 3, (j + 2) % 3);
                &f[a][c] * &f[b][d] - &f[a][d] * &f[b][c]
            })
        });
        let volume = sum((0..3).map(|j| &f[0][j] * &cofactor[0][j]));
        Deformation {
            gradient,
            volume,
            cofactor,
        }
    }

    /// Stress in a rubber-like (neo-Hookean) material, per initial area.
    ///
    /// For small deformations it agrees with linear elasticity. `free_stretch` is
    /// the stretch without stress, for example due to a change of temperature.
    /// The result is meant for [`add_elasticity`](crate::add_elasticity).
    pub fn neo_hookean_stress(
        &self,
        youngs_modulus: &Expr,
        poisson_ratio: &Expr,
        free_stretch: &Expr,
    ) -> Tensor {
        let (e, nu) = (youngs_modulus, poisson_ratio);
        let shear = e / (2.0 * (1.0 + nu));
        let lame = e * nu / ((1.0 + nu) * (1.0 - 2.0 * nu));
        // Only the part of the deformation beyond the free stretch causes stress.
        let volume = &self.volume / free_stretch.pow(3.0);
        let pressure = (&lame * volume.ln() - &shear) / &self.volume;
        std::array::from_fn(|i| {
            std::array::from_fn(|j| {
                let deviation = &shear * &self.gradient[i][j] / free_stretch.pow(2.0);
                // Energy is counted per initial volume.
                free_stretch.pow(3.0) * (deviation + &pressure * &self.cofactor[i][j])
            })
        })
    }

    /// Converts stress per initial area to the actual one.
    pub fn true_stress(&self, stress: &Tensor) -> Tensor {
        std::array::from_fn(|i| {
            std::array::from_fn(|j| {
                sum((0..3).map(|k| &stress[i][k] * &self.gradient[j][k])) / &self.volume
            })
        })
    }

    /// Adds a pressure that stays perpendicular to a boundary as it moves.
    pub fn add_pressure(
        &self,
        problem: &mut Problem,
        region: Region,
        displacement: Field,
        pressure: &Expr,
    ) {
        let dimension = problem.dimension();
        for (i, row) in self.cofactor.iter().enumerate().take(dimension) {
            let factors = row.iter().enumerate().take(dimension);
            let area = sum(factors.map(|(j, factor)| factor * Expr::normal(j)));
            problem.add_term(region, displacement.value_slot(i), pressure * area);
        }
    }
}
