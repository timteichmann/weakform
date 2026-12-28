//! Bending of plates and beams, which are given by their middle plane or line.

use weakform_fem::{Field, Problem, Region, cell_size};
use weakform_symbolic::{Expr, sum};

use crate::film::tangential;
use crate::motion::Motion;
use crate::operators::{Tensor, add_flux};

/// The part of the shear that is resolved directly, compared to the bending stiffness
/// of a cell. The rest follows from a separate field, so that thin plates do not become
/// too stiff.
const DIRECT_SHEAR: f64 = 1.0;

/// How much stiffer the supports of an edge are than a cell of the plate. Own value.
const EDGE_STIFFNESS: f64 = 1e4;

/// The unknowns of a plate or beam in Mindlin's and Timoshenko's theory.
///
/// The first two have quadratic elements, and the shear is constant in each cell.
#[derive(Clone, Copy, Debug)]
pub struct Plate {
    /// Movement across the plate.
    pub deflection: Field,
    /// Slopes of what used to be perpendicular to the plate, along each axis. Without
    /// shear these are the derivatives of the deflection.
    pub rotation: Field,
    /// A part of the shear force.
    pub shear: Field,
}

/// How a plate resists deformation.
#[derive(Clone, Debug)]
pub struct PlateStiffness {
    /// Moment per curvature: `E t³ / (12 (1 - ν²))` for plates and `E I` for beams.
    pub bending: Expr,
    /// Couples the curvatures of a plate. Beams do not need it.
    pub poisson_ratio: Expr,
    /// Shear force per angle.
    pub shear: Expr,
    /// Curvature without any moment, as from a difference of temperature.
    pub free_curvature: Expr,
}

/// Moments and shear forces.
#[derive(Clone, Debug)]
pub struct PlateForces {
    /// Rows of the moments, positive where the plate curves upwards.
    pub moments: Vec<Vec<Expr>>,
    pub shear: Vec<Expr>,
}

impl Plate {
    /// Adds the balance of forces and moments and returns them.
    pub fn add(
        &self,
        problem: &mut Problem,
        region: Region,
        stiffness: &PlateStiffness,
    ) -> PlateForces {
        let axes = 0..problem.dimension();
        let nu = &stiffness.poisson_ratio;
        let slope = |i: usize, j: usize| self.rotation.derivative(i, j);
        let total = sum(axes.clone().map(|i| slope(i, i)));
        let free = (1.0 + nu) * &stiffness.free_curvature;
        let moments: Vec<Vec<Expr>> = axes
            .clone()
            .map(|i| {
                let row = axes.clone().map(|j| {
                    let bend = (1.0 - nu) * 0.5 * (slope(i, j) + slope(j, i));
                    let common = if i == j {
                        nu * &total - &free
                    } else {
                        Expr::constant(0.0)
                    };
                    &stiffness.bending * (bend + common)
                });
                row.collect()
            })
            .collect();
        for (i, row) in moments.iter().enumerate() {
            add_flux(problem, region, self.rotation, i, row);
        }

        // The stiffness is divided into two parts in series with the bending of a cell.
        let ratio = &stiffness.shear * cell_size().pow(2.0) / (DIRECT_SHEAR * &stiffness.bending);
        let direct = &stiffness.shear / (1.0 + &ratio);
        let compliance = (1.0 + &ratio) / (&stiffness.shear * &ratio);
        let mut shear = Vec::new();
        for i in axes {
            let angle = self.deflection.derivative(0, i) - self.rotation.value(i);
            let force = &direct * &angle + self.shear.value(i);
            problem.add_term(region, self.deflection.derivative_slot(0, i), force.clone());
            problem.add_term(region, self.rotation.value_slot(i), -&force);
            let gap = angle - &compliance * self.shear.value(i);
            problem.add_term(region, self.shear.value_slot(i), gap);
            shear.push(force);
        }
        PlateForces { moments, shear }
    }

    /// How much a deflection that is not small stretches the plate in its plane.
    ///
    /// If this is part of the strain of a solid that shares the plane, the tension from
    /// the stress of the solid, see [`Plate::add_tension`], balances it.
    pub fn stretch(&self, problem: &Problem) -> Tensor {
        let dimension = problem.dimension();
        std::array::from_fn(|i| {
            std::array::from_fn(|j| {
                if i.max(j) < dimension {
                    let slope = |axis| self.deflection.derivative(0, axis);
                    0.5 * slope(i) * slope(j)
                } else {
                    0.0.into()
                }
            })
        })
    }

    /// Keeps an edge of a plate from tilting along itself, as straight supports do.
    pub fn add_straight_edge(&self, problem: &mut Problem, region: Region, bending: &Expr) {
        let axes = 0..problem.dimension();
        let values: Vec<Expr> = axes.map(|i| self.rotation.value(i)).collect();
        let resistance = EDGE_STIFFNESS * bending / cell_size();
        for (i, tilt) in tangential(&values).iter().enumerate() {
            problem.add_term(region, self.rotation.value_slot(i), &resistance * tilt);
        }
    }

    /// Adds inertia for the mass and the moment of inertia, both per area or length.
    pub fn add_inertia(
        &self,
        problem: &mut Problem,
        region: Region,
        [across, turning]: [Motion; 2],
        mass: &Expr,
        turning_inertia: &Expr,
    ) {
        across.add_inertia(problem, region, self.deflection, mass);
        turning.add_inertia(problem, region, self.rotation, turning_inertia);
    }

    /// Adds tension in the plane, which pulls the plate straight: forces per length, or
    /// a force for beams.
    pub fn add_tension(&self, problem: &mut Problem, region: Region, tension: &[Vec<Expr>]) {
        let axes = 0..problem.dimension();
        for i in axes.clone() {
            let slopes = axes.clone().map(|j| self.deflection.derivative(0, j));
            let force = sum(slopes.enumerate().map(|(j, slope)| &tension[i][j] * slope));
            problem.add_term(region, self.deflection.derivative_slot(0, i), force);
        }
    }

    /// Adds the effect of tension on the loads at which the plate buckles, see
    /// [`add_buckling`](crate::add_buckling).
    pub fn add_buckling(&self, problem: &mut Problem, region: Region, tension: &[Vec<Expr>]) {
        let axes = 0..problem.dimension();
        for i in axes.clone() {
            let slopes = axes.clone().map(|j| self.deflection.derivative_rate(0, j));
            let force = sum(slopes.enumerate().map(|(j, slope)| &tension[i][j] * slope));
            problem.add_term(region, self.deflection.derivative_slot(0, i), -force);
        }
    }
}
