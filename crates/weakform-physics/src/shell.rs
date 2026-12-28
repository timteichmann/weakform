//! Thin parts of any shape in space, which are given by their middle surface.

use weakform_fem::{Field, Problem, Region, cell_axis, cell_bend, surface_size};
use weakform_symbolic::{Expr, Slot, Symbol, sum};

use crate::motion::Motion;

/// The part of the shear that is resolved directly, compared to the bending stiffness of a
/// cell.
const DIRECT_SHEAR: f64 = 10.0;

/// How much of the stretching stiffness acts indirectly, for cells that rise by the thickness
/// above a chord, up to a factor. It grows with the square of the rise.
const CURVED_STRETCH: f64 = 4.0;

/// The least indirect part of it, for cells of flat shells.
const LEAST_STRETCH: f64 = 1e-3;

type Vector = [Expr; 3];

/// Components of a symmetric matrix in the surface: along both axes and between them.
type Plane = [Expr; 3];

/// The unknowns of a shell in the theory of Reissner and Mindlin.
///
/// The first two have three components and quadratic elements. The rotation is the same on
/// both sides of an edge where the surface is folded, so that the angle remains.
///
/// In a mesh of a surface, the last two use [`Element::Constant`](weakform_fem::Element). On
/// boundaries of a volume they use `Element::Facet`, and all fields that only belong to the
/// shell are limited to these by `Problem::restrict_to_boundaries`.
#[derive(Clone, Copy, Debug)]
pub struct Shell {
    pub displacement: Field,
    /// The rotation as a vector along its axis.
    pub rotation: Field,
    /// Parts of the shear force, with two components and constant in each cell.
    pub shear: Field,
    /// Parts of the forces in the surface, with three components and constant in each cell.
    pub stretch: Field,
}

/// How a shell resists deformation.
#[derive(Clone, Debug)]
pub struct ShellStiffness {
    pub youngs_modulus: Expr,
    pub poisson_ratio: Expr,
    pub thickness: Expr,
    /// Shear compared to that of a stress that is the same over the thickness.
    pub shear_factor: Expr,
    /// Strain without any stress, in all directions of the surface.
    pub free_strain: Expr,
    /// Curvature without any stress, positive where the side of the normal is longer.
    pub free_curvature: Expr,
}

/// Forces and moments per length in space.
#[derive(Clone, Debug)]
pub struct ShellForces {
    pub forces: [[Expr; 3]; 3],
    pub moments: [[Expr; 3]; 3],
    pub shear: [Expr; 3],
}

fn dot(a: &Vector, b: &Vector) -> Expr {
    sum(a.iter().zip(b).map(|(a, b)| a * b))
}

fn cross(a: &Vector, b: &Vector) -> Vector {
    std::array::from_fn(|i| {
        let [j, k] = [(i + 1) % 3, (i + 2) % 3];
        &a[j] * &b[k] - &a[k] * &b[j]
    })
}

/// The change of a field with three components along a direction.
fn change(field: Field, along: &Vector) -> Vector {
    std::array::from_fn(|i| sum((0..3).map(|j| field.derivative(i, j) * &along[j])))
}

/// Stresses for a unit of Young's modulus.
fn response([x, y, xy]: &Plane, nu: &Expr) -> Plane {
    let factor = 1.0 / (1.0 - nu * nu);
    [
        &factor * (x + nu * y),
        &factor * (y + nu * x),
        xy / (1.0 + nu),
    ]
}

/// The product of stresses and strains.
fn work(stress: &Plane, strain: &Plane) -> Expr {
    &stress[0] * &strain[0] + &stress[1] * &strain[1] + 2.0 * &stress[2] * &strain[2]
}

/// The strain without one that is the same in all directions.
fn elastic([x, y, xy]: &Plane, free: &Expr) -> Plane {
    [x - free, y - free, xy.clone()]
}

/// How a surface deforms, seen along two perpendicular directions in it.
struct Deformation {
    strain: Plane,
    bending: Plane,
    /// The angles by which lines across the shell are not perpendicular any more.
    shearing: [Expr; 2],
    /// The rotation around the normal compared to that of the surface.
    twist: Expr,
}

impl Shell {
    fn deformation(&self, normal: &Vector, axes: &[Vector; 2]) -> Deformation {
        let moved = axes.each_ref().map(|axis| change(self.displacement, axis));
        let turned = axes.each_ref().map(|axis| change(self.rotation, axis));
        let rotation = std::array::from_fn(|i| self.rotation.value(i));
        // A rotation moves the points above the surface along these directions.
        let [first, second] = axes;
        let strain = |i: usize, j: usize| dot(&axes[i], &moved[j]);
        let bend = [dot(second, &turned[0]), -dot(first, &turned[1])];
        let twisted = 0.5 * (dot(second, &turned[1]) - dot(first, &turned[0]));
        Deformation {
            strain: [
                strain(0, 0),
                strain(1, 1),
                0.5 * (strain(0, 1) + strain(1, 0)),
            ],
            bending: [bend[0].clone(), bend[1].clone(), twisted],
            shearing: [
                dot(normal, &moved[0]) + dot(second, &rotation),
                dot(normal, &moved[1]) - dot(first, &rotation),
            ],
            twist: dot(normal, &rotation) - 0.5 * (strain(1, 0) - strain(0, 1)),
        }
    }

    /// Adds the balance of forces and moments and returns them.
    pub fn add(
        &self,
        problem: &mut Problem,
        region: Region,
        stiffness: &ShellStiffness,
    ) -> ShellForces {
        let ShellStiffness {
            youngs_modulus: e,
            poisson_ratio: nu,
            thickness: t,
            ..
        } = stiffness;
        let normal: Vector = std::array::from_fn(Expr::normal);
        // The axes of the cell, and perpendicular ones of which the first is the same.
        let own: [Vector; 2] =
            std::array::from_fn(|index| std::array::from_fn(|axis| cell_axis(index, axis)));
        let length = dot(&own[0], &own[0]).sqrt();
        let first = own[0].each_ref().map(|x| x / &length);
        let axes = [first.clone(), cross(&normal, &first)];
        let deformation = self.deformation(&normal, &axes);

        let energy = |strain: &Plane| 0.5 * work(&response(strain, nu), strain);
        let shear_modulus = e / (2.0 * (1.0 + nu));
        let flexural = e * t.pow(3.0) / 12.0;
        let curvature = elastic(&deformation.bending, &stiffness.free_curvature);
        let strain = elastic(&deformation.strain, &stiffness.free_strain);
        let mut total = &flexural * energy(&curvature);

        // The fields describe forces across the sides of the flat cell. In a curved one they
        // follow its shape, as it could not bend freely otherwise.
        let slant = dot(&axes[0], &own[1]);
        let width = dot(&axes[1], &own[1]);
        let area = &length * &width;

        // The stiffness against shear and stretching is divided into two parts. The second
        // ones follow from separate fields with few values, so that thin shells can bend
        // without shear and curved ones without being stretched.
        let shear_stiffness = &stiffness.shear_factor * &shear_modulus * t;
        let ratio = &shear_stiffness * surface_size().pow(2.0) / (DIRECT_SHEAR * &flexural);
        let direct = &shear_stiffness / (1.0 + &ratio);
        let compliance = (1.0 + &ratio) / (&shear_stiffness * &ratio);
        let [along, across] = [0, 1].map(|i| self.shear.value(i));
        let parts = [
            (&length * along + &slant * &across) / &area,
            &width * across / &area,
        ];
        let mut shear = Vec::new();
        for (own, angle) in parts.iter().zip(&deformation.shearing) {
            total = total + &direct * 0.5 * angle.pow(2.0) + own * angle
                - 0.5 * &compliance * own.pow(2.0);
            shear.push(&direct * angle + own);
        }

        let stretching = e * t;
        let height = surface_size().pow(2.0) * cell_bend() / t;
        let ratio = LEAST_STRETCH + CURVED_STRETCH * height.pow(2.0);
        let share = &stretching / (1.0 + &ratio);
        let compliance = (1.0 + &ratio) / (&stretching * &ratio);
        let [x, y, xy] = [0, 1, 2].map(|i| self.stretch.value(i));
        let forces: Plane = [
            (length.pow(2.0) * x + 2.0 * &length * &slant * &xy + slant.pow(2.0) * &y) / &area,
            width.pow(2.0) * &y / &area,
            &width * (&length * xy + &slant * y) / &area,
        ];
        let resisted =
            (1.0 + nu) * work(&forces, &forces) - nu * (&forces[0] + &forces[1]).pow(2.0);
        total =
            total + &share * energy(&strain) + work(&forces, &strain) - 0.5 * compliance * resisted;
        total = total + 0.5 * shear_modulus * t * deformation.twist.pow(2.0);

        for slot in self.slots() {
            let change = total.derivative(Symbol::Field(slot));
            problem.add_term(region, slot, change);
        }
        let in_space = |[x, y, xy]: &Plane| {
            let [a, b] = &axes;
            std::array::from_fn(|i| {
                std::array::from_fn(|j| {
                    x * &a[i] * &a[j] + y * &b[i] * &b[j] + xy * (&a[i] * &b[j] + &b[i] * &a[j])
                })
            })
        };
        let direct = response(&strain, nu);
        let forces = std::array::from_fn(|i| &share * &direct[i] + &forces[i]);
        let moments = response(&curvature, nu).map(|moment| &flexural * moment);
        ShellForces {
            forces: in_space(&forces),
            moments: in_space(&moments),
            shear: std::array::from_fn(|i| &shear[0] * &axes[0][i] + &shear[1] * &axes[1][i]),
        }
    }

    /// Everything on which the energy depends.
    fn slots(&self) -> Vec<Slot> {
        let mut slots: Vec<Slot> = (0..2).map(|i| self.shear.value_slot(i)).collect();
        for i in 0..3 {
            slots.push(self.rotation.value_slot(i));
            slots.push(self.stretch.value_slot(i));
            for j in 0..3 {
                slots.push(self.displacement.derivative_slot(i, j));
                slots.push(self.rotation.derivative_slot(i, j));
            }
        }
        slots
    }

    /// Adds the effect of forces in the surface on the loads at which the shell buckles, see
    /// [`add_buckling`](crate::add_buckling).
    pub fn add_buckling(&self, problem: &mut Problem, region: Region, forces: &crate::Tensor) {
        for i in 0..3 {
            for (j, row) in forces.iter().enumerate() {
                let slopes = row.iter().enumerate();
                let force = sum(slopes.map(|(k, n)| n * self.displacement.derivative_rate(i, k)));
                problem.add_term(region, self.displacement.derivative_slot(i, j), -force);
            }
        }
    }

    /// Adds inertia for the mass and the moment of inertia, both per area.
    pub fn add_inertia(
        &self,
        problem: &mut Problem,
        region: Region,
        [moving, turning]: [Motion; 2],
        mass: &Expr,
        turning_inertia: &Expr,
    ) {
        moving.add_inertia(problem, region, self.displacement, mass);
        turning.add_inertia(problem, region, self.rotation, turning_inertia);
    }
}
