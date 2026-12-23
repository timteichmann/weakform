use weakform_fem::{Field, Problem, Region};
use weakform_symbolic::{Expr, sum};

/// Components of the Cauchy stress tensor.
pub type Stress = [[Expr; 3]; 3];

/// Isotropic linear elasticity at small strains.
#[derive(Clone, Debug)]
pub struct Elasticity {
    pub youngs_modulus: Expr,
    pub poisson_ratio: Expr,
    /// Isotropic strain that causes no stress, such as [`thermal_strain`].
    pub free_strain: Expr,
}

/// The free strain of a material heated from `reference` to `temperature`.
pub fn thermal_strain(expansion: &Expr, temperature: &Expr, reference: &Expr) -> Expr {
    expansion * (temperature - reference)
}

impl Elasticity {
    pub fn stress(&self, displacement: Field) -> Stress {
        assert_eq!(displacement.components(), 3);
        let (e, nu) = (&self.youngs_modulus, &self.poisson_ratio);
        let shear = e / (2.0 * (1.0 + nu));
        let lame = e * nu / ((1.0 + nu) * (1.0 - 2.0 * nu));
        let bulk = e / (3.0 * (1.0 - 2.0 * nu));
        let divergence = sum((0..3).map(|i| displacement.derivative(i, i)));
        let pressure_part = lame * divergence - 3.0 * bulk * &self.free_strain;
        std::array::from_fn(|i| {
            std::array::from_fn(|j| {
                let deviation =
                    &shear * (displacement.derivative(i, j) + displacement.derivative(j, i));
                if i == j {
                    deviation + &pressure_part
                } else {
                    deviation
                }
            })
        })
    }
}

/// Adds the balance of internal forces for the given stress.
pub fn add_elasticity(problem: &mut Problem, displacement: Field, stress: &Stress) {
    for (i, row) in stress.iter().enumerate() {
        for (j, component) in row.iter().enumerate() {
            problem.add_term(
                Region::Volume,
                displacement.derivative_slot(i, j),
                component.clone(),
            );
        }
    }
}

/// Adds a force per unit volume.
pub fn add_body_force(problem: &mut Problem, displacement: Field, force: &[Expr; 3]) {
    add_traction(problem, displacement, Region::Volume, force);
}

/// Adds a force per unit area of `region`.
pub fn add_traction(
    problem: &mut Problem,
    displacement: Field,
    region: Region,
    traction: &[Expr; 3],
) {
    for (i, component) in traction.iter().enumerate() {
        problem.add_term(region, displacement.value_slot(i), -component);
    }
}

/// The von Mises equivalent stress.
pub fn von_mises(stress: &Stress) -> Expr {
    let normal =
        sum([(0, 1), (1, 2), (2, 0)].map(|(i, j)| (&stress[i][i] - &stress[j][j]).pow(2.0)));
    let shear = sum([(0, 1), (1, 2), (2, 0)].map(|(i, j)| stress[i][j].pow(2.0)));
    (0.5 * normal + 3.0 * shear).sqrt()
}
