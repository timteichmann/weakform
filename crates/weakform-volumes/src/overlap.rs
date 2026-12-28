//! Exchange between volumes and the cells of another mesh.

use weakform_geometry::hash::{HashMap, HashSet};
use weakform_geometry::vector::{Point, add, cross, dot, scale};
use weakform_kernels::map;
use weakform_mesh::{DomainId, Locator, Mesh};

use crate::Polyhedra;
use crate::polyhedra::cell_size;

/// Parts smaller than this compared to a cell are left out.
const NEGLIGIBLE: f64 = 1e-14;

/// The corners of a simplex, of which only the first ones are used in fewer dimensions, in
/// the barycentric coordinates of another one.
type Simplex = [[f64; 4]; 4];

/// The sizes of what volumes have in common with the cells of another mesh.
///
/// Intersections are exact, so that nothing is lost or created by an exchange.
#[derive(Clone, Debug)]
pub struct Overlap {
    /// Volume, cell of the other mesh, and size of the common part.
    parts: Vec<(usize, usize, f64)>,
    volume_count: usize,
    /// How much of each cell the volumes cover.
    covered: Vec<f64>,
}

impl Overlap {
    /// Compares volumes around the vertices of a mesh in some domains with the cells in some
    /// domains of another one.
    ///
    /// # Panics
    /// If the volumes do not surround the vertices of `mesh`, or the meshes have different
    /// dimensions.
    pub fn new(
        volumes: &Polyhedra,
        (mesh, domains): (&Mesh, &[DomainId]),
        (other, other_domains): (&Mesh, &[DomainId]),
    ) -> Self {
        assert_eq!(mesh.dimension(), other.dimension());
        let locator = Locator::new(mesh);
        let targets = Locator::new(other);
        let cells = (0..mesh.cell_count()).filter(|&c| domains.contains(&mesh.cell_domain(c)));
        let cells: Vec<usize> = cells.collect();
        let found = map(cells.len(), |index| {
            common_parts(&locator, cells[index], &targets)
        });
        let mut sums: HashMap<(usize, usize), f64> = HashMap::default();
        for (&cell, parts) in cells.iter().zip(&found) {
            for &(corner, target, size) in parts {
                if !other_domains.contains(&other.cell_domain(target)) {
                    continue;
                }
                let vertex = mesh.cell_vertices(cell)[corner];
                let volume = volumes.around(vertex).expect("volumes around vertices");
                *sums.entry((volume, target)).or_insert(0.0) += size;
            }
        }
        let mut parts: Vec<(usize, usize, f64)> = sums
            .into_iter()
            .map(|((volume, cell), size)| (volume, cell, size))
            .collect();
        parts.sort_unstable_by_key(|&(volume, cell, _)| (volume, cell));
        let mut covered = vec![0.0; other.cell_count()];
        for &(_, cell, size) in &parts {
            covered[cell] += size;
        }
        Overlap {
            parts,
            volume_count: volumes.count(),
            covered,
        }
    }

    /// How much of each cell of the other mesh the volumes cover.
    pub fn covered(&self) -> &[f64] {
        &self.covered
    }

    /// Hands amounts, such as a power, from the cells of the other mesh to the volumes.
    ///
    /// The total stays the same, also where a cell reaches beyond the volumes, as at curved
    /// walls. Only what is in cells without any volume is lost.
    pub fn to_volumes(&self, amounts: &[f64]) -> Vec<f64> {
        let mut result = vec![0.0; self.volume_count];
        for &(volume, cell, size) in &self.parts {
            result[volume] += amounts[cell] * size / self.covered[cell];
        }
        result
    }

    /// The means of a quantity of the volumes in the cells of the other mesh, or `None` where
    /// there are no volumes.
    pub fn to_cells(&self, values: &[f64]) -> Vec<Option<f64>> {
        let mut sums = vec![0.0; self.covered.len()];
        for &(volume, cell, size) in &self.parts {
            sums[cell] += size * values[volume];
        }
        let sums = sums.into_iter().zip(&self.covered);
        sums.map(|(sum, &size)| (size > 0.0).then(|| sum / size))
            .collect()
    }
}

/// The parts of the regions around the corners of a cell that lie in the cells of another
/// mesh: the corner, the other cell and the size.
fn common_parts(
    locator: &Locator<'_>,
    cell: usize,
    targets: &Locator<'_>,
) -> Vec<(usize, usize, f64)> {
    let (mesh, other) = (locator.mesh(), targets.mesh());
    let dimension = mesh.dimension();
    let size = cell_size(mesh, cell);
    let points = mesh.cell_points(cell);
    let center = points[..=dimension].iter().copied().fold([0.0; 3], add);
    let center = scale(center, 1.0 / (dimension + 1) as f64);
    let Some((start, _)) = targets.find(center, 0, |_| true) else {
        return Vec::new();
    };
    let (mut parts, mut open, mut seen) = (Vec::new(), vec![start], HashSet::default());
    let (mut inside, mut own, mut open_parts) = (Vec::new(), Vec::new(), Vec::new());
    seen.insert(start);
    // The common parts are connected, because the cell is convex.
    while let Some(target) = open.pop() {
        let mut simplex = Simplex::default();
        for (place, point) in simplex.iter_mut().zip(other.cell_points(target)) {
            *place = locator.coordinates(cell, point);
        }
        let simplex = &simplex[..=dimension];
        // Most cells that do not touch lie on the other side of a single facet.
        if (0..=dimension).any(|axis| simplex.iter().all(|place| place[axis] <= 0.0)) {
            continue;
        }
        inside.clear();
        inside.push(std::array::from_fn(|i| {
            simplex.get(i).copied().unwrap_or_default()
        }));
        for axis in 0..=dimension {
            cut(&mut inside, &mut open_parts, dimension, |place| place[axis]);
        }
        if inside
            .iter()
            .map(|part| share(part, dimension))
            .sum::<f64>()
            <= NEGLIGIBLE
        {
            continue;
        }
        for corner in 0..=dimension {
            own.clone_from(&inside);
            for rival in (0..=dimension).filter(|&rival| rival != corner) {
                let lead = |place: &[f64; 4]| place[corner] - place[rival];
                cut(&mut own, &mut open_parts, dimension, lead);
            }
            let share: f64 = own.iter().map(|part| share(part, dimension)).sum();
            if share > 0.0 {
                parts.push((corner, target, share * size));
            }
        }
        let neighbors = (0..=dimension).filter_map(|facet| other.neighbor(target, facet));
        open.extend(neighbors.filter(|&neighbor| seen.insert(neighbor)));
    }
    parts
}

/// The size of a simplex compared to the one in whose coordinates it is given.
fn share(simplex: &Simplex, dimension: usize) -> f64 {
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
fn cut(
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

#[cfg(test)]
mod tests {
    use super::*;
    use weakform_mesh::{box_mesh, interval_mesh, rectangle_mesh};

    #[test]
    fn nothing_is_lost_between_meshes() {
        let twist = |[x, y, z]: Point| {
            let bell = x * (1.0 - x) * y * (1.0 - y);
            [x + 0.8 * bell, y - 0.6 * bell, z]
        };
        let pairs = [
            (interval_mesh(0.0, 1.0, 7), interval_mesh(0.0, 1.0, 4)),
            (
                rectangle_mesh([0.0; 2], [1.0; 2], [9, 7]).with_positions(twist),
                rectangle_mesh([0.0; 2], [1.0; 2], [4, 5]),
            ),
            (
                box_mesh([1.0; 3], [4, 5, 3]).with_positions(twist),
                box_mesh([1.0; 3], [3, 2, 5]),
            ),
        ];
        for (mesh, other) in &pairs {
            let domains = [DomainId(0)];
            let volumes = Polyhedra::around_vertices(mesh, &domains);
            let overlap = Overlap::new(&volumes, (mesh, &domains), (other, &domains));
            // Both meshes fill the same space, so each cell and each volume is covered.
            let sizes = (0..other.cell_count()).map(|cell| cell_size(other, cell));
            let sizes: Vec<f64> = sizes.collect();
            for (covered, size) in overlap.covered().iter().zip(&sizes) {
                assert!((covered / size - 1.0).abs() < 1e-10);
            }
            for (received, size) in overlap.to_volumes(&sizes).iter().zip(volumes.sizes()) {
                assert!((received / size - 1.0).abs() < 1e-10);
            }
            for value in overlap.to_cells(&vec![3.0; volumes.count()]) {
                assert!((value.unwrap() - 3.0).abs() < 1e-10);
            }
        }
    }
}
