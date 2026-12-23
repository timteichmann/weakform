use weakform_fem::{Coordinates, Field, Problem, Region};
use weakform_symbolic::{Expr, sum};

use crate::motion::{Motion, rate_of};
use crate::operators::{Tensor, add_tensor_flux, gradient};

/// What happens in directions that a one- or two-dimensional model leaves out.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum OutOfPlane {
    /// No strain, as in the middle of a long body.
    Strain,
    /// No stress, as in thin plates and bars.
    Stress,
}

/// Isotropic linear elasticity at small strains.
#[derive(Clone, Debug)]
pub struct Elasticity {
    pub youngs_modulus: Expr,
    pub poisson_ratio: Expr,
    /// Isotropic strain that causes no stress, such as [`thermal_strain`].
    pub free_strain: Expr,
    /// A part of the strain that does not follow from the displacement, such as
    /// [`Plate::stretch`](crate::Plate::stretch).
    pub added_strain: Option<Tensor>,
    /// Ignored in three-dimensional and axisymmetric problems.
    pub out_of_plane: OutOfPlane,
}

/// A linear relation between strain and stress.
pub trait LinearLaw {
    /// The stress for a strain. In directions without stress, the strain is ignored.
    fn stress_for(&self, problem: &Problem, strain: &Tensor) -> Tensor;

    /// The strain that a stress causes, without that which causes no stress.
    fn strain_for(&self, stress: &Tensor) -> Tensor;

    /// A typical shear modulus.
    fn shear_modulus(&self) -> Expr;

    /// Whether there is no stress in the directions that the model leaves out.
    fn is_free_out_of_plane(&self, problem: &Problem) -> bool;
}

impl LinearLaw for Elasticity {
    fn stress_for(&self, problem: &Problem, strain: &Tensor) -> Tensor {
        self.stress_of(problem, strain.clone())
    }

    fn strain_for(&self, stress: &Tensor) -> Tensor {
        let (e, nu) = (&self.youngs_modulus, &self.poisson_ratio);
        let common = nu / e * sum((0..3).map(|i| stress[i][i].clone()));
        std::array::from_fn(|i| {
            std::array::from_fn(|j| {
                let own = (1.0 + nu) / e * &stress[i][j];
                if i == j { own - &common } else { own }
            })
        })
    }

    fn shear_modulus(&self) -> Expr {
        &self.youngs_modulus / (2.0 * (1.0 + &self.poisson_ratio))
    }

    fn is_free_out_of_plane(&self, problem: &Problem) -> bool {
        self.out_of_plane == OutOfPlane::Stress && problem.coordinates() == Coordinates::Cartesian
    }
}

/// The free strain of a material heated from `reference` to `temperature`.
pub fn thermal_strain(expansion: &Expr, temperature: &Expr, reference: &Expr) -> Expr {
    expansion * (temperature - reference)
}

impl Elasticity {
    /// A material without free strain.
    pub fn new(youngs_modulus: impl Into<Expr>, poisson_ratio: impl Into<Expr>) -> Self {
        Elasticity {
            youngs_modulus: youngs_modulus.into(),
            poisson_ratio: poisson_ratio.into(),
            free_strain: Expr::constant(0.0),
            added_strain: None,
            out_of_plane: OutOfPlane::Strain,
        }
    }

    pub fn with_free_strain(mut self, free_strain: Expr) -> Self {
        self.free_strain = free_strain;
        self
    }

    pub fn with_added_strain(mut self, added_strain: Option<Tensor>) -> Self {
        self.added_strain = added_strain;
        self
    }

    pub fn with_out_of_plane(mut self, out_of_plane: OutOfPlane) -> Self {
        self.out_of_plane = out_of_plane;
        self
    }

    /// The stress tensor caused by a displacement field.
    pub fn stress(&self, problem: &Problem, displacement: Field) -> Tensor {
        let gradient = gradient(problem, displacement);
        let strain = std::array::from_fn(|i| {
            std::array::from_fn(|j| {
                let strain = 0.5 * (&gradient[i][j] + &gradient[j][i]);
                match &self.added_strain {
                    Some(added) => strain + &added[i][j],
                    None => strain,
                }
            })
        });
        self.stress_of(problem, strain)
    }

    /// The stress tensor for a strain tensor.
    ///
    /// In directions without stress, the strain is ignored.
    pub fn stress_of(&self, problem: &Problem, mut strain: Tensor) -> Tensor {
        let (e, nu) = (&self.youngs_modulus, &self.poisson_ratio);
        let shear = self.shear_modulus();
        let lame = e * nu / ((1.0 + nu) * (1.0 - 2.0 * nu));
        // Stress that would suppress the free strain in all directions.
        let suppressing = e / (1.0 - 2.0 * nu) * &self.free_strain;
        let dimension = problem.dimension();
        let missing = if self.is_free_out_of_plane(problem) {
            3 - dimension
        } else {
            0
        };
        if missing > 0 {
            // The strain for which the stress in the missing directions vanishes.
            let inner = sum((0..dimension).map(|i| strain[i][i].clone()));
            let free = (&suppressing - &lame * inner) / (missing as f64 * &lame + 2.0 * &shear);
            for (i, row) in strain.iter_mut().enumerate().skip(dimension) {
                row[i] = free.clone();
            }
        }
        let volumetric = &lame * sum((0..3).map(|i| strain[i][i].clone())) - suppressing;
        std::array::from_fn(|i| {
            std::array::from_fn(|j| {
                let deviation = 2.0 * &shear * &strain[i][j];
                if i == j {
                    deviation + &volumetric
                } else {
                    deviation
                }
            })
        })
    }
}

/// Adds the balance of internal forces for the given stress.
pub fn add_elasticity(problem: &mut Problem, region: Region, displacement: Field, stress: &Tensor) {
    add_tensor_flux(problem, region, displacement, stress);
}

/// Adds a force per unit volume, or per unit area of a boundary.
pub fn add_force(problem: &mut Problem, region: Region, displacement: Field, force: &[Expr]) {
    assert_eq!(force.len(), displacement.components());
    for (i, component) in force.iter().enumerate() {
        problem.add_term(region, displacement.value_slot(i), -component);
    }
}

/// Adds a viscous resistance: a stress proportional to the rate of `stress`, and a
/// force per volume or area proportional to the velocity.
///
/// The factors are a time and a force per velocity. For oscillations with an angular
/// frequency, the time is the fraction of the energy lost in a radian divided by it.
pub fn add_damping(
    problem: &mut Problem,
    region: Region,
    displacement: Field,
    stress: &Tensor,
    time: &Expr,
    drag: &Expr,
) {
    let dimension = problem.dimension();
    let rates = std::array::from_fn(|i| {
        std::array::from_fn(|j| time * rate_of(&stress[i][j], displacement, dimension))
    });
    add_viscous_stress(problem, region, displacement, &rates, drag);
}

/// Adds a viscous stress, and a force per volume proportional to the velocity.
pub fn add_viscous_stress(
    problem: &mut Problem,
    region: Region,
    displacement: Field,
    rates: &Tensor,
    drag: &Expr,
) {
    add_tensor_flux(problem, region, displacement, rates);
    for i in 0..displacement.components() {
        problem.add_term(
            region,
            displacement.value_slot(i),
            drag * displacement.rate(i),
        );
    }
}

/// Adds springs and dampers on a boundary, for each component and per area.
pub fn add_springs(
    problem: &mut Problem,
    region: Region,
    displacement: Field,
    stiffness: &[Expr],
    drag: &[Expr],
) {
    for (i, stiffness) in stiffness.iter().enumerate() {
        let force = stiffness * displacement.value(i);
        problem.add_term(region, displacement.value_slot(i), force);
    }
    for (i, drag) in drag.iter().enumerate() {
        problem.add_term(
            region,
            displacement.value_slot(i),
            drag * displacement.rate(i),
        );
    }
}

/// Adds inertia, which turns the balance of forces into an equation of motion.
///
/// `velocity` must be a further vector field with the same element. It becomes
/// the time derivative of the displacement.
pub fn add_inertia(
    problem: &mut Problem,
    region: Region,
    displacement: Field,
    velocity: Field,
    density: &Expr,
) {
    Motion::Transient(velocity).add_inertia(problem, region, displacement, density);
}

/// Adds the mass of a body for the computation of its natural frequencies.
///
/// The eigenvalues are the squares of the angular frequencies. The term has no
/// effect on stationary solutions and is not suited for changes in time, which
/// need [`add_inertia`].
pub fn add_mass(problem: &mut Problem, region: Region, displacement: Field, density: &Expr) {
    Motion::Modes.add_inertia(problem, region, displacement, density);
}

/// The von Mises equivalent stress.
pub fn von_mises(stress: &Tensor) -> Expr {
    von_mises_squared(stress).sqrt()
}

/// The square of the equivalent stress, which is smooth everywhere.
pub(crate) fn von_mises_squared(stress: &Tensor) -> Expr {
    let normal =
        sum([(0, 1), (1, 2), (2, 0)].map(|(i, j)| (&stress[i][i] - &stress[j][j]).pow(2.0)));
    let shear = sum([(0, 1), (1, 2), (2, 0)].map(|(i, j)| stress[i][j].pow(2.0)));
    0.5 * normal + 3.0 * shear
}
