use weakform_fem::{Element, Field, Problem, Region};
use weakform_symbolic::{Expr, Part, Symbol, sum};

use crate::motion::rate_of;
use crate::operators::{Tensor, add_tensor_flux, gradient};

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
    /// How much the directions without extent stretch, if there is no stress in them.
    pub thickening: Option<Field>,
}

/// Points and weights to integrate from 0 to 1.
const POINTS: [(f64, f64); 6] = [
    (0.033_765_242_898_423_975, 0.085_662_246_189_585_25),
    (0.169_395_306_766_867_7, 0.180_380_786_524_069_3),
    (0.380_690_406_958_401_5, 0.233_956_967_286_345_63),
    (0.619_309_593_041_598_5, 0.233_956_967_286_345_63),
    (0.830_604_693_233_132_4, 0.180_380_786_524_069_3),
    (0.966_234_757_101_576, 0.085_662_246_189_585_25),
];

fn cofactor(f: &Tensor) -> Tensor {
    std::array::from_fn(|i| {
        std::array::from_fn(|j| {
            let (a, b) = ((i + 1) % 3, (i + 2) % 3);
            let (c, d) = ((j + 1) % 3, (j + 2) % 3);
            &f[a][c] * &f[b][d] - &f[a][d] * &f[b][c]
        })
    })
}

/// A symmetric tensor from what is above its diagonal.
fn symmetric(value: impl Fn(usize, usize) -> Expr) -> Tensor {
    let upper = [0, 1, 2].map(|i| [0, 1, 2].map(|j| (j >= i).then(|| value(i, j))));
    std::array::from_fn(|i| {
        std::array::from_fn(|j| upper[i.min(j)][i.max(j)].clone().expect("is above"))
    })
}

impl Deformation {
    /// The deformation described by a displacement field.
    ///
    /// Without a third dimension the body is kept from stretching in it.
    pub fn new(problem: &mut Problem, displacement: Field) -> Self {
        Self::with_thickening(problem, displacement, None)
    }

    /// The deformation of a thin sheet or bar, which has no stress in the directions
    /// that the model leaves out.
    ///
    /// Adds a field for how much it stretches in them. [`Deformation::add_stress`]
    /// contains its equation.
    pub fn of_sheet(problem: &mut Problem, displacement: Field) -> Self {
        let count = 3 - problem.dimension();
        let element = match problem.element(displacement) {
            Element::Quadratic => Element::DiscontinuousLinear,
            _ => Element::Constant,
        };
        let thickening = problem.add_field("thickening", count, element);
        problem.set_reference(thickening, 1.0);
        Self::with_thickening(problem, displacement, Some(thickening))
    }

    fn with_thickening(
        problem: &mut Problem,
        displacement: Field,
        thickening: Option<Field>,
    ) -> Self {
        // Derivatives are added to one.
        problem.set_reference(displacement, problem.mean_cell_length());
        let mut gradient = gradient(problem, displacement);
        for (i, row) in gradient.iter_mut().enumerate() {
            row[i] = &row[i] + 1.0;
        }
        if let Some(thickening) = thickening {
            for component in 0..thickening.components() {
                let axis = problem.dimension() + component;
                gradient[axis][axis] = 1.0 + thickening.value(component);
            }
        }
        let cofactor = cofactor(&gradient);
        let volume = sum((0..3).map(|j| &gradient[0][j] * &cofactor[0][j]));
        // Equations could also hold where something is turned inside out. The root has no
        // value there, so that this never is a solution.
        let volume = volume.sqrt().pow(2.0);
        Deformation {
            gradient,
            volume,
            cofactor,
            thickening,
        }
    }

    /// Adds the forces of a stress per initial area.
    ///
    /// Sheets stretch so that there is none in the directions that the model leaves out.
    pub fn add_stress(
        &self,
        problem: &mut Problem,
        region: Region,
        displacement: Field,
        stress: &Tensor,
    ) {
        add_tensor_flux(problem, region, displacement, stress);
        if let Some(thickening) = self.thickening {
            for component in 0..thickening.components() {
                let axis = problem.dimension() + component;
                let term = stress[axis][axis].clone();
                problem.add_term(region, thickening.value_slot(component), term);
            }
        }
    }

    /// The current surface vector for an initial area of one.
    pub fn surface_vector(&self, dimension: usize) -> Vec<Expr> {
        let along = |row: &[Expr; 3]| sum((0..dimension).map(|k| &row[k] * Expr::normal(k)));
        self.cofactor.iter().take(dimension).map(along).collect()
    }

    /// The change in time of a formula of this deformation.
    fn rate_of(&self, value: &Expr, problem: &Problem, displacement: Field) -> Expr {
        let fields = [Some(displacement), self.thickening];
        let rates = fields.into_iter().flatten();
        sum(rates.map(|field| rate_of(value, field, problem.dimension())))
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

    /// Stress in rubber that hardly changes its volume, per initial area.
    ///
    /// `energy` gives the energy per initial volume as a sum of its coefficients times
    /// powers of `I1 - 3` and `I2 - 3`, where `I1` and `I2` are the invariants of the
    /// stretch without the change of volume. `tension` is the mean stress that keeps the
    /// volume, see [`add_volume_constraint`](Self::add_volume_constraint).
    pub fn rubber_stress(
        &self,
        energy: &[(Expr, [i32; 2])],
        tension: &Expr,
        free_stretch: &Expr,
    ) -> Tensor {
        // Only the part of the deformation beyond the free stretch causes stress.
        let f = self.gradient.each_ref();
        let f: Tensor = f.map(|row| row.each_ref().map(|value| value / free_stretch));
        let cofactor = self.cofactor.each_ref();
        let area = free_stretch.pow(2.0);
        let cofactor: Tensor = cofactor.map(|row| row.each_ref().map(|value| value / &area));
        let volume = &self.volume / free_stretch.pow(3.0);
        let square = |tensor: &Tensor| sum(tensor.iter().flatten().map(|value| value.pow(2.0)));
        let first = square(&f);
        let second = square(&cofactor);
        let scale = volume.pow(-2.0 / 3.0);
        let (own_first, own_second) = (&scale * &first, scale.pow(2.0) * &second);
        let invariants = [&own_first - 3.0, &own_second - 3.0];
        // Derivatives of the energy by both invariants.
        let slopes: [Expr; 2] = std::array::from_fn(|k| {
            sum(energy
                .iter()
                .filter(|(_, powers)| powers[k] > 0)
                .map(|(coefficient, powers)| {
                    let mut term = coefficient * f64::from(powers[k]);
                    for (i, invariant) in invariants.iter().enumerate() {
                        let power = powers[i] - i32::from(i == k);
                        if power > 0 {
                            term = term * invariant.pow(f64::from(power));
                        }
                    }
                    term
                }))
        });
        // The mean part is left to the tension.
        let mean = (&slopes[0] * &own_first * (-2.0 / 3.0)
            + &slopes[1] * &own_second * (-4.0 / 3.0))
            / &volume;
        std::array::from_fn(|i| {
            std::array::from_fn(|j| {
                // The product of the gradient, its transpose and itself.
                let triple = sum((0..3).flat_map(|k| {
                    let f = &f;
                    (0..3).map(move |l| &f[i][k] * &f[l][k] * &f[l][j])
                }));
                let from_first = 2.0 * &slopes[0] * &scale * &f[i][j];
                let from_second = 2.0 * &slopes[1] * scale.pow(2.0) * (&first * &f[i][j] - triple);
                let spherical = (&mean + tension) * &cofactor[i][j];
                &area * (from_first + from_second + spherical)
            })
        })
    }

    /// Adds the equation for the tension that keeps the volume of rubber.
    ///
    /// `tension` is a scalar field of a lower degree than the displacement, and
    /// `compliance` the inverse of the bulk modulus, which may be zero.
    pub fn add_volume_constraint(
        &self,
        problem: &mut Problem,
        region: Region,
        tension: Field,
        compliance: &Expr,
        free_stretch: &Expr,
    ) {
        let change = &self.volume / free_stretch.pow(3.0) - 1.0;
        let term = free_stretch.pow(3.0) * (change - compliance * tension.value(0));
        problem.add_term(region, tension.value_slot(0), term);
    }

    /// Converts stress per initial area to the actual one.
    pub fn true_stress(&self, stress: &Tensor) -> Tensor {
        std::array::from_fn(|i| {
            std::array::from_fn(|j| {
                sum((0..3).map(|k| &stress[i][k] * &self.gradient[j][k])) / &self.volume
            })
        })
    }

    /// The stress per initial area of a pressure that acts from all sides.
    pub fn pressure_stress(&self, pressure: &Expr) -> Tensor {
        self.cofactor
            .each_ref()
            .map(|row| row.each_ref().map(|cofactor| -pressure * cofactor))
    }

    /// The stress per initial area for a stress along the material, which does not turn
    /// with it (that of Piola and Kirchhoff).
    pub fn nominal_stress(&self, stress: &Tensor) -> Tensor {
        std::array::from_fn(|i| {
            std::array::from_fn(|j| sum((0..3).map(|k| &self.gradient[i][k] * &stress[k][j])))
        })
    }

    /// The opposite of [`nominal_stress`](Self::nominal_stress).
    pub fn material_stress(&self, nominal: &Tensor) -> Tensor {
        std::array::from_fn(|i| {
            std::array::from_fn(|j| {
                sum((0..3).map(|k| &self.cofactor[k][i] * &nominal[k][j])) / &self.volume
            })
        })
    }

    /// A flux per current area along the axes of the model from one per initial area that
    /// turns with the material.
    pub fn current_flux(&self, flux: &[Expr; 3]) -> [Expr; 3] {
        std::array::from_fn(|i| sum((0..3).map(|j| &self.gradient[i][j] * &flux[j])) / &self.volume)
    }

    /// Replaces the derivatives of a scalar field by the initial position with those by the
    /// current one, as formulas of the latter.
    pub fn by_current_position(&self, value: &Expr, field: Field, dimension: usize) -> Expr {
        value.substitute(&|symbol| match symbol {
            Symbol::Field(slot) if slot.field == field.id() => match slot.part {
                Part::Derivative(axis) => Some(sum(
                    (0..dimension).map(|i| &self.gradient[i][axis] * field.derivative(0, i))
                )),
                _ => None,
            },
            _ => None,
        })
    }

    /// The strain of Green, which vanishes if the material only turns.
    pub fn strain(&self) -> Tensor {
        let f = &self.gradient;
        std::array::from_fn(|i| {
            std::array::from_fn(|j| {
                let product = sum((0..3).map(|k| &f[k][i] * &f[k][j]));
                0.5 * (product - f64::from(u8::from(i == j)))
            })
        })
    }

    /// The logarithmic strain, which vanishes if the material only turns.
    ///
    /// Successive strains add up, and its trace is the logarithm of the change of volume.
    /// Laws for small strains hold up to large ones with it. The logarithm is an integral
    /// that is replaced by a sum. Stresses change by 0.003 % because of this if
    /// lengths double, and by 0.3 % if they triple.
    pub fn logarithmic_strain(&self) -> Tensor {
        let strain = self.strain();
        let parts = POINTS.map(|(point, weight)| (weight, softened(&strain, point)));
        symmetric(|i, j| {
            sum(parts.iter().map(|(weight, softened)| {
                *weight * sum((0..3).map(|k| &strain[i][k] * &softened[k][j]))
            }))
        })
    }

    /// The stress per initial area that does the same work as `stress` does with
    /// the [`logarithmic_strain`](Self::logarithmic_strain).
    pub fn logarithmic_stress(&self, stress: &Tensor) -> Tensor {
        let strain = self.strain();
        let parts = POINTS.map(|(point, weight)| {
            let softened = softened(&strain, point);
            let half: Tensor = std::array::from_fn(|i| {
                std::array::from_fn(|j| sum((0..3).map(|k| &softened[i][k] * &stress[k][j])))
            });
            symmetric(|i, j| weight * sum((0..3).map(|k| &half[i][k] * &softened[k][j])))
        });
        let along = symmetric(|i, j| sum(parts.iter().map(|part| part[i][j].clone())));
        self.nominal_stress(&along)
    }

    /// The viscous resistance per initial area, where `stress` is the elastic one.
    ///
    /// Only stretching causes it, but no turning.
    pub fn viscous_stress(
        &self,
        problem: &Problem,
        displacement: Field,
        stress: &Tensor,
        time: &Expr,
    ) -> Tensor {
        let along = self.material_stress(stress);
        let rates =
            along.map(|row| row.map(|value| time * self.rate_of(&value, problem, displacement)));
        self.nominal_stress(&rates)
    }

    /// The change of volume per time and initial volume.
    pub fn volume_rate(&self, problem: &Problem, displacement: Field) -> Expr {
        self.rate_of(&self.volume, problem, displacement)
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

/// The inverse of the unit tensor plus twice a symmetric one times a factor.
fn softened(strain: &Tensor, factor: f64) -> Tensor {
    let sum_of: Tensor = std::array::from_fn(|i| {
        std::array::from_fn(|j| 2.0 * factor * &strain[i][j] + f64::from(u8::from(i == j)))
    });
    let cofactor = cofactor(&sum_of);
    let determinant = sum((0..3).map(|j| &sum_of[0][j] * &cofactor[0][j]));
    symmetric(|i, j| &cofactor[i][j] / &determinant)
}
