//! What cells have in common with those of another mesh, or of others that lie at the same place.

use weakform_geometry::hash::HashSet;
use weakform_geometry::vector::{Point, add, cross, dot, scale};

use crate::Locator;

/// Parts smaller than this compared to a cell are left out.
const NEGLIGIBLE: f64 = 1e-14;

/// The corners of a simplex, of which only the first ones are used in fewer dimensions, in
/// the barycentric coordinates of a cell.
pub type Simplex = [[f64; 4]; 4];

/// The cells that have something in common with a cell, with their common parts divided into
/// simplices.
///
/// Curved sides count as straight. Only cells for which `is_allowed` is true are found.
pub fn common_parts(
    locator: &Locator<'_>,
    cell: usize,
    targets: &Locator<'_>,
    is_allowed: impl Fn(usize) -> bool,
) -> Vec<(usize, Vec<Simplex>)> {
    let (mesh, other) = (locator.mesh(), targets.mesh());
    let dimension = mesh.dimension();
    let points = mesh.cell_points(cell);
    let center = points[..=dimension].iter().copied().fold([0.0; 3], add);
    let center = scale(center, 1.0 / (dimension + 1) as f64);
    let Some((start, _)) = targets.find(center, 0, &is_allowed) else {
        return Vec::new();
    };
    let (mut parts, mut open, mut seen) = (Vec::new(), vec![start], HashSet::default());
    let mut open_parts = Vec::new();
    seen.insert(start);
    // The common parts are connected, because the cell is convex.
    while let Some(target) = open.pop() {
        let mut simplex = Simplex::default();
        for (place, point) in simplex.iter_mut().zip(other.cell_points(target)) {
            *place = locator.coordinates(cell, point);
        }
        let used = &simplex[..=dimension];
        // Most cells that do not touch lie on the other side of a single facet.
        if (0..=dimension).any(|axis| used.iter().all(|place| place[axis] <= 0.0)) {
            continue;
        }
        let mut inside = vec![std::array::from_fn(|i| {
            used.get(i).copied().unwrap_or_default()
        })];
        for axis in 0..=dimension {
            cut(&mut inside, &mut open_parts, dimension, |place| place[axis]);
        }
        let size: f64 = inside.iter().map(|part| share(part, dimension)).sum();
        if size <= NEGLIGIBLE {
            continue;
        }
        parts.push((target, inside));
        let neighbors = (0..=dimension).filter_map(|facet| other.neighbor(target, facet));
        let neighbors = neighbors.filter(|&neighbor| is_allowed(neighbor));
        open.extend(neighbors.filter(|&neighbor| seen.insert(neighbor)));
    }
    parts
}

/// The size of a simplex compared to the one in whose coordinates it is given.
pub fn share(simplex: &Simplex, dimension: usize) -> f64 {
    let row = |i: usize| -> Point {
        std::array::from_fn(|axis| match i <= dimension && axis < dimension {
            true => simplex[i][axis + 1] - simplex[0][axis + 1],
            // Unused axes do not contribute.
            false => f64::from(axis + 1 == i),
        })
    };
    dot(row(1), cross(row(2), row(3))).abs()
}

/// Leaves the parts of simplices in which a linear function is positive, divided into
/// simplices. `open` only provides memory.
pub fn cut(
    simplices: &mut Vec<Simplex>,
    open: &mut Vec<(Simplex, [f64; 4])>,
    dimension: usize,
    function: impl Fn(&[f64; 4]) -> f64,
) {
    let values = |simplex: &Simplex| simplex.each_ref().map(&function);
    open.extend(
        simplices
            .drain(..)
            .map(|simplex| (simplex, values(&simplex))),
    );
    while let Some((simplex, values)) = open.pop() {
        let used = &values[..=dimension];
        let above = used.iter().position(|&value| value > 0.0);
        let below = used.iter().position(|&value| value < 0.0);
        match (above, below) {
            (Some(_), None) => simplices.push(simplex),
            (None, _) => {}
            (Some(above), Some(below)) => {
                // A point on the edge between both divides the simplex in two.
                let part = values[above] / (values[above] - values[below]);
                let (from, to) = (simplex[above], simplex[below]);
                let middle = std::array::from_fn(|i| from[i] + part * (to[i] - from[i]));
                for replaced in [above, below] {
                    let (mut simplex, mut values) = (simplex, values);
                    simplex[replaced] = middle;
                    values[replaced] = 0.0;
                    open.push((simplex, values));
                }
            }
        }
    }
}
