//! Exchange between volumes and the cells of another mesh.

use weakform_geometry::hash::HashMap;
use weakform_kernels::map;
use weakform_mesh::common::{common_parts, cut, share};
use weakform_mesh::{DomainId, Locator, Mesh};

use crate::Polyhedra;
use crate::polyhedra::cell_size;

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
            parts_of_corners(&locator, cells[index], &targets)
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
fn parts_of_corners(
    locator: &Locator<'_>,
    cell: usize,
    targets: &Locator<'_>,
) -> Vec<(usize, usize, f64)> {
    let dimension = locator.mesh().dimension();
    let size = cell_size(locator.mesh(), cell);
    let (mut parts, mut own, mut open) = (Vec::new(), Vec::new(), Vec::new());
    for (target, inside) in common_parts(locator, cell, targets, |_| true) {
        for corner in 0..=dimension {
            own.clone_from(&inside);
            for rival in (0..=dimension).filter(|&rival| rival != corner) {
                let lead = |place: &[f64; 4]| place[corner] - place[rival];
                cut(&mut own, &mut open, dimension, lead);
            }
            let share: f64 = own.iter().map(|part| share(part, dimension)).sum();
            if share > 0.0 {
                parts.push((corner, target, share * size));
            }
        }
    }
    parts
}

#[cfg(test)]
mod tests {
    use super::*;
    use weakform_mesh::{Point, box_mesh, interval_mesh, rectangle_mesh};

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
