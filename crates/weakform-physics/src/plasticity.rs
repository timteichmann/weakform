//! Metals that keep part of their deformation.

use weakform_fem::{Element, Field, Problem, Region, time_step};
use weakform_symbolic::{Expr, sum};

use crate::elasticity::{LinearLaw, von_mises_squared};
use crate::operators::{Tensor, trace};

/// Positions of the independent components of a symmetric tensor without trace.
const COMPONENTS: [&[[usize; 2]]; 3] = [
    &[[0, 0], [1, 1]],
    &[[0, 0], [1, 1], [0, 1]],
    &[[0, 0], [1, 1], [0, 1], [1, 2], [2, 0]],
];

/// A tensor without trace from its independent components.
fn traceless(problem: &Problem, component: impl Fn(usize) -> Expr) -> Tensor {
    let positions = COMPONENTS[problem.dimension() - 1];
    let find = |i: usize, j: usize| {
        let position = positions
            .iter()
            .position(|&[a, b]| [a, b] == [i, j] || [b, a] == [i, j]);
        position.map(&component)
    };
    std::array::from_fn(|i| {
        std::array::from_fn(|j| match find(i, j) {
            Some(value) => value,
            None if i != j => Expr::constant(0.0),
            // The remaining diagonal entry keeps the volume.
            None => -(component(0) + component(1)),
        })
    })
}

/// Adds a field for the independent components of a tensor without trace, with the same
/// element as the gradient of the displacement.
fn add_strain(problem: &mut Problem, displacement: Field, name: &str) -> Field {
    let count = COMPONENTS[problem.dimension() - 1].len();
    problem.add_field(name, count, strain_element(problem, displacement))
}

fn strain_element(problem: &Problem, displacement: Field) -> Element {
    match problem.element(displacement) {
        Element::Quadratic => Element::DiscontinuousLinear,
        _ => Element::Constant,
    }
}

/// The deviator of a stress for each independent component.
fn deviators(problem: &Problem, stress: &Tensor) -> Vec<Expr> {
    let mean = trace(stress) / 3.0;
    let positions = COMPONENTS[problem.dimension() - 1].iter();
    let value = |&[i, j]: &[usize; 2]| {
        if i == j {
            &stress[i][j] - &mean
        } else {
            stress[i][j].clone()
        }
    };
    positions.map(value).collect()
}

/// The stress for a strain, of which part is not elastic.
///
/// The parts that are not elastic must not have a trace.
pub fn stress_without(
    problem: &Problem,
    material: &dyn LinearLaw,
    strain: &Tensor,
    inelastic: &[Tensor],
) -> Tensor {
    let dimension = problem.dimension();
    let elastic = std::array::from_fn(|i| {
        std::array::from_fn(|j| {
            let total = strain[i][j].clone();
            // Directions without stress adapt to any such strain.
            let is_free = material.is_free_out_of_plane(problem) && i.max(j) >= dimension;
            if is_free {
                total
            } else {
                total - sum(inelastic.iter().map(|strain| strain[i][j].clone()))
            }
        })
    });
    material.stress_for(problem, &elastic)
}

/// Plastic deformation and creep, which depend on the equivalent stress of von Mises.
///
/// The conditions of plastic flow are a single equation that is not smooth.
///
/// For strains of any size, use the logarithmic strain, see
/// [`Deformation::logarithmic_strain`](crate::Deformation::logarithmic_strain).
///
/// The fields must take part in a problem that changes in time, because what
/// happens depends on the order of the loads. For creep it also matters how long they last.
#[derive(Clone, Copy, Debug)]
pub struct Plasticity {
    /// Independent components of the strain that remains.
    pub strain: Field,
    /// The sum of all such strain that ever occurred, whatever its direction.
    pub accumulated: Field,
}

impl Plasticity {
    /// Adds the fields. Plastic flow starts and ends suddenly, while creep does not.
    pub fn add_fields(problem: &mut Problem, displacement: Field, is_sudden: bool) -> Self {
        let strain = add_strain(problem, displacement, "plastic_strain");
        let element = strain_element(problem, displacement);
        let accumulated = problem.add_field("accumulated_plastic_strain", 1, element);
        // Before there is any, only rounding errors of strains remain. Metals yield at
        // strains of about this size.
        problem.set_reference(strain, 1e-3);
        problem.set_reference(accumulated, 1e-3);
        if is_sudden {
            problem.expect_sudden_changes(strain);
            problem.expect_sudden_changes(accumulated);
        }
        Plasticity {
            strain,
            accumulated,
        }
    }

    /// The strain that remains, for [`stress_without`].
    pub fn strain_tensor(&self, problem: &Problem) -> Tensor {
        traceless(problem, |component| self.strain.value(component))
    }

    /// The equivalent stress, which has a derivative and a direction without any stress.
    pub fn equivalent_stress(shear_modulus: &Expr, stress: &Tensor) -> Expr {
        let small = 1e-12 * shear_modulus;
        (von_mises_squared(stress) + small.pow(2.0)).sqrt()
    }

    /// Adds the flow of the material where the stress reaches the yield stress, and creep.
    ///
    /// The yield stress may depend on the accumulated strain, which makes the material
    /// harder. The rate of creep is that of the accumulated strain. `stress` must be
    /// that of [`stress_without`] or [`rubber_deviator`](crate::rubber_deviator).
    pub fn add_flow_rule(
        &self,
        problem: &mut Problem,
        region: Region,
        shear_modulus: &Expr,
        stress: &Tensor,
        yield_stress: Option<&Expr>,
        creep_rate: Option<&Expr>,
    ) {
        let equivalent = Self::equivalent_stress(shear_modulus, stress);
        // Changes in a step rather than rates, since the speed does not matter for
        // plastic flow.
        let change = time_step() * self.accumulated.rate(0);
        // As a factor, it makes the equations similar in size to the balance of forces.
        let shear = shear_modulus;
        let creep = creep_rate.map(|rate| time_step() * rate);
        let sudden = match &creep {
            Some(creep) => &change - creep,
            None => change.clone(),
        };
        let condition = match yield_stress {
            // Either the stress is below the limit and nothing happens, or it is at the
            // limit. This holds exactly, whatever the positive factor of the excess.
            Some(yield_stress) => {
                let excess = (&equivalent - yield_stress) / (3.0 * shear);
                &sudden - (&sudden + excess).max(&Expr::constant(0.0))
            }
            None => sudden,
        };
        problem.add_term(region, self.accumulated.value_slot(0), shear * condition);
        let deviators = deviators(problem, stress);
        for (component, deviator) in deviators.into_iter().enumerate() {
            let direction = 1.5 * deviator / &equivalent;
            let flow = time_step() * self.strain.rate(component) - &change * direction;
            problem.add_term(region, self.strain.value_slot(component), shear * flow);
        }
    }

    /// Work per volume and time that this deformation takes.
    ///
    /// Most of it turns into heat.
    pub fn power(&self, equivalent_stress: &Expr) -> Expr {
        equivalent_stress * self.accumulated.rate(0)
    }
}

/// A part of the stiffness that fades with time, as in plastics and rubber: one of the terms
/// of a generalized Maxwell model or Prony series.
#[derive(Clone, Copy, Debug)]
pub struct Relaxation {
    /// Independent components of the strain that this part has adapted to.
    pub strain: Field,
}

impl Relaxation {
    pub fn add_field(problem: &mut Problem, displacement: Field, name: &str) -> Self {
        Relaxation {
            strain: add_strain(problem, displacement, name),
        }
    }

    /// The part of the strain that causes no stress anymore, for [`stress_without`].
    ///
    /// `fraction` is what relaxes of the shear modulus.
    pub fn strain_tensor(&self, problem: &Problem, fraction: &Expr) -> Tensor {
        traceless(problem, |component| fraction * self.strain.value(component))
    }

    /// The strain that this part has adapted to.
    pub fn whole_strain(&self, problem: &Problem) -> Tensor {
        self.strain_tensor(problem, &Expr::constant(1.0))
    }

    /// Adds the equation by which a strain is reached after some `time`.
    ///
    /// `target` is the strain that causes stress if it comes suddenly. Its mean part
    /// does not matter.
    pub fn add_equation(
        &self,
        problem: &mut Problem,
        region: Region,
        shear_modulus: &Expr,
        target: &Tensor,
        time: &Expr,
    ) {
        for (component, target) in deviators(problem, target).into_iter().enumerate() {
            let missing = target - self.strain.value(component);
            let term = shear_modulus * (time * self.strain.rate(component) - missing);
            problem.add_term(region, self.strain.value_slot(component), term);
        }
    }
}
