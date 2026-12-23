//! Thin layers on boundaries, whose thickness is not part of the mesh.

use weakform_fem::{Coordinates, Field, Problem, Region};
use weakform_symbolic::{Expr, sum};

use crate::elasticity::OutOfPlane;
use crate::large_strain::Deformation;
use crate::moving::MovingDomains;
use crate::operators::{Tensor, add_flux, add_tensor_flux, gradient};

/// The part of a vector along the boundary.
pub fn tangential(vector: &[Expr]) -> Vec<Expr> {
    let across = sum(vector.iter().enumerate().map(|(i, v)| v * Expr::normal(i)));
    let parts = vector.iter().enumerate();
    parts.map(|(i, v)| v - &across * Expr::normal(i)).collect()
}

/// Adds conduction along a boundary by a layer with the given conductivity times
/// thickness, which is the initial one where the shape changes.
pub fn add_film_conduction(
    problem: &mut Problem,
    region: Region,
    shapes: &MovingDomains,
    field: Field,
    conductance: &Expr,
) {
    let slopes: Vec<Expr> = (0..problem.dimension())
        .map(|axis| field.derivative(0, axis))
        .collect();
    let slopes = shapes.layer_flux(problem, region, &tangential(&slopes));
    let flux: Vec<Expr> = slopes.iter().map(|slope| conductance * slope).collect();
    add_flux(problem, region, field, 0, &flux);
}

/// An elastic layer that follows the surface of a solid without bending stiffness.
#[derive(Clone, Debug)]
pub struct Film {
    pub youngs_modulus: Expr,
    pub poisson_ratio: Expr,
    /// Isotropic strain that causes no stress.
    pub free_strain: Expr,
    /// Stress in all directions of the film without any deformation.
    pub prestress: Expr,
    pub out_of_plane: OutOfPlane,
}

impl Film {
    /// The directions in which the film carries loads.
    fn projection(&self, problem: &Problem) -> Tensor {
        let dimension = problem.dimension();
        let is_strip = self.is_strip(problem);
        let normal = |i: usize| {
            if i < dimension {
                Expr::normal(i)
            } else {
                Expr::constant(0.0)
            }
        };
        std::array::from_fn(|i| {
            std::array::from_fn(|j| {
                let is_free = is_strip && i >= dimension;
                let own = f64::from(u8::from(i == j && !is_free));
                own - normal(i) * normal(j)
            })
        })
    }

    /// Whether the film is a line that can become thinner in the direction out of the plane.
    fn is_strip(&self, problem: &Problem) -> bool {
        let is_planar = problem.coordinates() == Coordinates::Cartesian && problem.dimension() < 3;
        is_planar && self.out_of_plane == OutOfPlane::Stress
    }

    /// The stress in the film for the strain of the solid.
    fn stress(&self, problem: &Problem, strain: &Tensor) -> Tensor {
        let along = self.projection(problem);
        let strain: Tensor = std::array::from_fn(|i| {
            std::array::from_fn(|j| {
                sum((0..3).flat_map(|k| {
                    let along = &along;
                    (0..3).map(move |l| &along[i][k] * &strain[k][l] * &along[l][j])
                }))
            })
        });
        let (e, nu) = (&self.youngs_modulus, &self.poisson_ratio);
        let (stiffness, isotropic) = if self.is_strip(problem) {
            (e.clone(), -e * &self.free_strain)
        } else {
            let total = sum((0..3).map(|i| strain[i][i].clone()));
            let common = e * nu / (1.0 - nu * nu) * total - e / (1.0 - nu) * &self.free_strain;
            (e / (1.0 + nu), common)
        };
        let isotropic = isotropic + &self.prestress;
        std::array::from_fn(|i| {
            std::array::from_fn(|j| &stiffness * &strain[i][j] + &isotropic * &along[i][j])
        })
    }

    /// Adds the forces of a film with a thickness and returns its stress.
    pub fn add(
        &self,
        problem: &mut Problem,
        region: Region,
        displacement: Field,
        thickness: &Expr,
    ) -> Tensor {
        let gradient = gradient(problem, displacement);
        let strain = std::array::from_fn(|i| {
            std::array::from_fn(|j| 0.5 * (&gradient[i][j] + &gradient[j][i]))
        });
        let stress = self.stress(problem, &strain);
        let tension = std::array::from_fn(|i| std::array::from_fn(|j| thickness * &stress[i][j]));
        add_tensor_flux(problem, region, displacement, &tension);
        stress
    }

    /// Like [`Film::add`] for displacements and turns of any size.
    ///
    /// `thickness` is the initial one. The film becomes thinner when it is stretched, so
    /// that it keeps its volume. Its stiffness relates the stretch of the initial surface
    /// (Green's strain) to the stress along it.
    pub fn add_large(
        &self,
        problem: &mut Problem,
        region: Region,
        displacement: Field,
        deformation: &Deformation,
        thickness: &Expr,
    ) -> Tensor {
        let stress = self.stress(problem, &deformation.strain());
        let nominal = deformation.nominal_stress(&stress);
        let tension = std::array::from_fn(|i| std::array::from_fn(|j| thickness * &nominal[i][j]));
        add_tensor_flux(problem, region, displacement, &tension);
        std::array::from_fn(|i| {
            std::array::from_fn(|j| {
                sum((0..3).map(|k| &nominal[i][k] * &deformation.gradient[j][k]))
            })
        })
    }
}
