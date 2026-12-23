//! Materials whose properties depend on the direction.

use weakform_fem::{Coordinates, Field, Problem};
use weakform_symbolic::{Expr, sum};

use crate::elasticity::{LinearLaw, OutOfPlane};
use crate::operators::{Tensor, gradient};

/// Linear elasticity with different properties along three perpendicular axes.
///
/// These are `x`, `y` and `z`, or `r`, `z` and the circumference with axial
/// symmetry, unless they are turned.
#[derive(Clone, Debug)]
pub struct Orthotropic {
    /// Young's moduli along the axes.
    pub youngs_moduli: [Expr; 3],
    /// Contraction along the second axis if the first one is stretched, along the
    /// third one if the first is, and along the third one if the second is.
    pub poisson_ratios: [Expr; 3],
    /// Shear moduli in the planes of the same pairs of axes.
    pub shear_moduli: [Expr; 3],
    /// Strain that causes no stress, along the axes of the model.
    pub free_strain: Tensor,
    /// Angle in radians by which the first two axes of the material are turned.
    pub angle: Option<Expr>,
    /// Ignored in three-dimensional and axisymmetric problems.
    pub out_of_plane: OutOfPlane,
}

/// A tensor in axes that are turned by an angle in the plane of the first two.
pub fn turned(tensor: &Tensor, angle: &Expr) -> Tensor {
    let (sin, cos) = (angle.sin(), angle.cos());
    let zero = || Expr::constant(0.0);
    let rotation = [
        [cos.clone(), sin.clone(), zero()],
        [-sin, cos, zero()],
        [zero(), zero(), Expr::constant(1.0)],
    ];
    let product = |i: usize, j: usize| {
        let pairs = (0..3).flat_map(|k| (0..3).map(move |l| (k, l)));
        sum(pairs.map(|(k, l)| &rotation[i][k] * &tensor[k][l] * &rotation[j][l]))
    };
    std::array::from_fn(|i| std::array::from_fn(|j| product(i, j)))
}

/// A tensor with values only on its diagonal.
pub fn diagonal(values: [Expr; 3]) -> Tensor {
    std::array::from_fn(|i| {
        std::array::from_fn(|j| {
            if i == j {
                values[i].clone()
            } else {
                Expr::constant(0.0)
            }
        })
    })
}

impl Orthotropic {
    /// The strain along the axes of the model that a pressure from inside causes without
    /// any other stress.
    pub fn swelling(&self, pressure: &Expr) -> Tensor {
        let compliance = self.compliance();
        let strain = diagonal(std::array::from_fn(|i| {
            pressure * sum(compliance[i].iter().cloned())
        }));
        match &self.angle {
            Some(angle) => turned(&strain, &-angle),
            None => strain,
        }
    }

    /// The stress tensor caused by a displacement field.
    pub fn stress(&self, problem: &Problem, displacement: Field) -> Tensor {
        let gradient = gradient(problem, displacement);
        let strain = std::array::from_fn(|i| {
            std::array::from_fn(|j| 0.5 * (&gradient[i][j] + &gradient[j][i]))
        });
        self.stress_for(problem, &strain)
    }

    /// The strains along the axes for stresses along them.
    fn compliance(&self) -> Tensor {
        let e = &self.youngs_moduli;
        let mut compliance = diagonal(std::array::from_fn(|i| 1.0 / &e[i]));
        for ((i, j), ratio) in [(0, 1), (0, 2), (1, 2)]
            .into_iter()
            .zip(&self.poisson_ratios)
        {
            compliance[i][j] = -(ratio / &e[i]);
            compliance[j][i] = compliance[i][j].clone();
        }
        compliance
    }

    /// Stresses along the axes for strains along them. Only the first `present`
    /// axes have stresses; the strains along the others follow from this.
    fn stiffness(&self, present: usize) -> Tensor {
        let e = &self.youngs_moduli;
        let compliance = self.compliance();
        let s = &compliance;
        let mut inverse = diagonal([0.0, 0.0, 0.0].map(Expr::constant));
        match present {
            1 => inverse[0][0] = e[0].clone(),
            2 => {
                let determinant = &s[0][0] * &s[1][1] - &s[0][1] * &s[1][0];
                inverse[0][0] = &s[1][1] / &determinant;
                inverse[1][1] = &s[0][0] / &determinant;
                inverse[0][1] = -(&s[0][1] / &determinant);
                inverse[1][0] = inverse[0][1].clone();
            }
            _ => {
                let minor = |i: usize, j: usize| {
                    let (a, b) = ((i + 1) % 3, (i + 2) % 3);
                    let (c, d) = ((j + 1) % 3, (j + 2) % 3);
                    &s[a][c] * &s[b][d] - &s[a][d] * &s[b][c]
                };
                let determinant = sum((0..3).map(|j| &s[0][j] * minor(0, j)));
                for (i, row) in inverse.iter_mut().enumerate() {
                    for (j, value) in row.iter_mut().enumerate() {
                        *value = minor(j, i) / &determinant;
                    }
                }
            }
        }
        inverse
    }
}

impl LinearLaw for Orthotropic {
    /// The stress for a strain along the axes of the model.
    ///
    /// With the strain of Green, it is the stress of Piola and Kirchhoff.
    fn stress_for(&self, problem: &Problem, strain: &Tensor) -> Tensor {
        let strain: Tensor = std::array::from_fn(|i| {
            std::array::from_fn(|j| &strain[i][j] - &self.free_strain[i][j])
        });
        let strain = match &self.angle {
            Some(angle) => turned(&strain, angle),
            None => strain,
        };
        let present = if self.is_free_out_of_plane(problem) {
            problem.dimension()
        } else {
            3
        };

        let stiffness = self.stiffness(present);
        let pairs = [(0, 1), (0, 2), (1, 2)];
        let mut stress = diagonal(std::array::from_fn(|i| {
            sum((0..3).map(|j| &stiffness[i][j] * &strain[j][j]))
        }));
        for ((i, j), modulus) in pairs.into_iter().zip(&self.shear_moduli) {
            if j < present {
                stress[i][j] = 2.0 * modulus * &strain[i][j];
                stress[j][i] = stress[i][j].clone();
            }
        }
        match &self.angle {
            Some(angle) => turned(&stress, &-angle),
            None => stress,
        }
    }

    fn strain_for(&self, stress: &Tensor) -> Tensor {
        let stress = match &self.angle {
            Some(angle) => &turned(stress, angle),
            None => stress,
        };
        let compliance = self.compliance();
        let mut strain = diagonal(std::array::from_fn(|i| {
            sum((0..3).map(|j| &compliance[i][j] * &stress[j][j]))
        }));
        for ((i, j), modulus) in [(0, 1), (0, 2), (1, 2)].into_iter().zip(&self.shear_moduli) {
            strain[i][j] = &stress[i][j] / (2.0 * modulus);
            strain[j][i] = strain[i][j].clone();
        }
        match &self.angle {
            Some(angle) => turned(&strain, &-angle),
            None => strain,
        }
    }

    fn shear_modulus(&self) -> Expr {
        sum(self.shear_moduli.iter().cloned()) / 3.0
    }

    fn is_free_out_of_plane(&self, problem: &Problem) -> bool {
        self.out_of_plane == OutOfPlane::Stress && problem.coordinates() == Coordinates::Cartesian
    }
}

/// A material that an electric field deforms, and in which stress separates charges.
///
/// Its properties are the same in all directions perpendicular to the
/// polarization.
#[derive(Clone, Debug)]
pub struct Piezoelectric {
    /// Strain per electric field, in m/V: across the polarization, along it, and
    /// the change of the angle due to a field across it.
    pub coefficients: [Expr; 3],
    /// Direction of the polarization, a unit vector.
    pub polarization: [Expr; 3],
}

impl Piezoelectric {
    /// The strain that an electric field causes without stress.
    pub fn free_strain(&self, field: &[Expr; 3]) -> Tensor {
        let [across, along, shear] = &self.coefficients;
        let p = &self.polarization;
        let parallel = sum((0..3).map(|i| &p[i] * &field[i]));
        let normal: [Expr; 3] = std::array::from_fn(|i| &field[i] - &p[i] * &parallel);
        std::array::from_fn(|i| {
            std::array::from_fn(|j| {
                let product = &p[i] * &p[j];
                let unit = f64::from(u8::from(i == j));
                let direct = (across * (unit - &product) + along * &product) * &parallel;
                direct + 0.5 * shear * (&p[i] * &normal[j] + &normal[i] * &p[j])
            })
        })
    }

    /// The electric displacement that a stress causes without a field.
    pub fn displacement(&self, stress: &Tensor) -> [Expr; 3] {
        let [across, along, shear] = &self.coefficients;
        let p = &self.polarization;
        let traction: [Expr; 3] =
            std::array::from_fn(|i| sum((0..3).map(|j| &stress[i][j] * &p[j])));
        let parallel = sum((0..3).map(|i| &p[i] * &traction[i]));
        let total = sum((0..3).map(|i| stress[i][i].clone()));
        let direct = across * (total - &parallel) + along * &parallel;
        std::array::from_fn(|i| &p[i] * &direct + shear * (&traction[i] - &p[i] * &parallel))
    }
}
