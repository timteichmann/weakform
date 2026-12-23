//! Metals that keep part of their deformation.

use weakform_fem::{Element, Field, Problem, Region, time_step};
use weakform_symbolic::Expr;

use crate::elasticity::{Elasticity, OutOfPlane, von_mises_squared};
use crate::operators::{Tensor, gradient, trace};

/// Positions of the independent components of a symmetric tensor without trace.
const COMPONENTS: [&[[usize; 2]]; 3] = [
    &[[0, 0]],
    &[[0, 0], [1, 1], [0, 1]],
    &[[0, 0], [1, 1], [0, 1], [1, 2], [2, 0]],
];

/// Plastic deformation at small strains, with the yield condition of von Mises.
///
/// The fields must take part in a problem that changes in time, because what
/// happens depends on the order of the loads. How fast it happens does not matter.
#[derive(Clone, Copy, Debug)]
pub struct Plasticity {
    /// Independent components of the plastic strain.
    pub strain: Field,
    /// The sum of all plastic strain that ever occurred, whatever its direction.
    pub accumulated: Field,
}

impl Plasticity {
    pub fn add_fields(problem: &mut Problem, displacement: Field) -> Self {
        let count = COMPONENTS[problem.dimension() - 1].len();
        // The same as the gradient of the displacement.
        let element = match problem.element(displacement) {
            Element::Quadratic => Element::DiscontinuousLinear,
            _ => Element::Constant,
        };
        let strain = problem.add_field("plastic_strain", count, element);
        let accumulated = problem.add_field("accumulated_plastic_strain", 1, element);
        problem.expect_sudden_changes(strain);
        problem.expect_sudden_changes(accumulated);
        Plasticity {
            strain,
            accumulated,
        }
    }

    /// The plastic strain tensor.
    fn strain_tensor(&self, problem: &Problem) -> Tensor {
        self.expand(problem, |component| self.strain.value(component))
    }

    /// A tensor without trace from its independent components.
    fn expand(&self, problem: &Problem, component: impl Fn(usize) -> Expr) -> Tensor {
        let dimension = problem.dimension();
        let positions = COMPONENTS[dimension - 1];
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
                // The remaining diagonal entries share what keeps the volume.
                None if dimension == 1 => -0.5 * component(0),
                None => -(component(0) + component(1)),
            })
        })
    }

    /// The stress for a displacement, of which part is plastic.
    pub fn stress(&self, problem: &Problem, material: &Elasticity, displacement: Field) -> Tensor {
        let gradient = gradient(problem, displacement);
        let plastic = self.strain_tensor(problem);
        let dimension = problem.dimension();
        let elastic = std::array::from_fn(|i| {
            std::array::from_fn(|j| {
                let total = 0.5 * (&gradient[i][j] + &gradient[j][i]);
                // Directions without stress adapt to any plastic strain.
                let is_free = material.out_of_plane == OutOfPlane::Stress && i.max(j) >= dimension;
                if is_free {
                    total
                } else {
                    total - &plastic[i][j]
                }
            })
        });
        material.stress_of(problem, elastic)
    }

    /// Adds the flow of the material where the stress reaches the yield stress.
    ///
    /// The yield stress may depend on the accumulated plastic strain, which makes
    /// the material harder. `stress` must be that of [`Plasticity::stress`].
    pub fn add_flow_rule(
        &self,
        problem: &mut Problem,
        region: Region,
        material: &Elasticity,
        stress: &Tensor,
        yield_stress: &Expr,
    ) {
        // The addition gives it a derivative and a direction without any stress.
        let equivalent = (von_mises_squared(stress) + (1e-9 * yield_stress).pow(2.0)).sqrt();
        // Changes in a step rather than rates, since the speed does not matter.
        let change = time_step() * self.accumulated.rate(0);
        // As a factor, it makes the equations similar in size to the balance of forces.
        let shear = material.shear_modulus();
        // Either the stress is below the limit and nothing happens, or it is at the
        // limit. This holds exactly, whatever the positive factor of the excess.
        let excess = (&equivalent - yield_stress) / (3.0 * &shear);
        let condition = &change - (&change + excess).max(&Expr::constant(0.0));
        problem.add_term(region, self.accumulated.value_slot(0), &shear * condition);
        let mean = trace(stress) / 3.0;
        let positions = COMPONENTS[problem.dimension() - 1];
        for (component, &[i, j]) in positions.iter().enumerate() {
            let deviator = if i == j {
                &stress[i][j] - &mean
            } else {
                stress[i][j].clone()
            };
            let direction = 1.5 * deviator / &equivalent;
            let flow = time_step() * self.strain.rate(component) - &change * direction;
            problem.add_term(region, self.strain.value_slot(component), &shear * flow);
        }
    }

    /// Work per volume and time that the plastic deformation takes.
    ///
    /// Most of it turns into heat.
    pub fn power(&self, yield_stress: &Expr) -> Expr {
        // The material only flows at the yield stress.
        yield_stress * self.accumulated.rate(0)
    }
}
