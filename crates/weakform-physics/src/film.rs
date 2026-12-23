//! Thin layers on boundaries, whose thickness is not part of the mesh.

use weakform_fem::{Coordinates, Field, Problem, Region};
use weakform_symbolic::{Expr, sum};

use crate::elasticity::OutOfPlane;
use crate::operators::{Tensor, add_flux, add_tensor_flux, gradient};

/// The part of a vector along the boundary.
pub fn tangential(vector: &[Expr]) -> Vec<Expr> {
    let across = sum(vector.iter().enumerate().map(|(i, v)| v * Expr::normal(i)));
    let parts = vector.iter().enumerate();
    parts.map(|(i, v)| v - &across * Expr::normal(i)).collect()
}

/// Adds conduction along a boundary by a layer with the given conductivity times
/// thickness.
pub fn add_film_conduction(
    problem: &mut Problem,
    region: Region,
    field: Field,
    conductance: &Expr,
) {
    let slopes: Vec<Expr> = (0..problem.dimension())
        .map(|axis| field.derivative(0, axis))
        .collect();
    let flux: Vec<Expr> = tangential(&slopes)
        .iter()
        .map(|g| conductance * g)
        .collect();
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
    /// The stress in the film for small displacements of the surface.
    pub fn stress(&self, problem: &Problem, displacement: Field) -> Tensor {
        let dimension = problem.dimension();
        let gradient = gradient(problem, displacement);
        let is_planar = problem.coordinates() == Coordinates::Cartesian && dimension < 3;
        let is_strip = is_planar && self.out_of_plane == OutOfPlane::Stress;
        let normal = |i: usize| {
            if i < dimension {
                Expr::normal(i)
            } else {
                Expr::constant(0.0)
            }
        };
        // The projection to the directions in which the film carries loads.
        let along: Tensor = std::array::from_fn(|i| {
            std::array::from_fn(|j| {
                let is_free = is_strip && i >= dimension;
                let own = f64::from(u8::from(i == j && !is_free));
                own - normal(i) * normal(j)
            })
        });
        let strain: Tensor = std::array::from_fn(|i| {
            std::array::from_fn(|j| {
                sum((0..3).flat_map(|k| {
                    let (along, gradient) = (&along, &gradient);
                    (0..3).map(move |l| {
                        let strain = 0.5 * (&gradient[k][l] + &gradient[l][k]);
                        &along[i][k] * strain * &along[l][j]
                    })
                }))
            })
        });
        let (e, nu) = (&self.youngs_modulus, &self.poisson_ratio);
        let (stiffness, isotropic) = if is_strip {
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
        let stress = self.stress(problem, displacement);
        let tension = std::array::from_fn(|i| std::array::from_fn(|j| thickness * &stress[i][j]));
        add_tensor_flux(problem, region, displacement, &tension);
        stress
    }
}
