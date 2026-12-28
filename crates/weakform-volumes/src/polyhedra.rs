//! Meshes of polyhedra.

use weakform_geometry::hash::HashMap;
use weakform_geometry::vector::{Point, add, scale, sub};
use weakform_mesh::{BoundaryId, DomainId, EDGE_VERTICES, Mesh, facet_vertices};

/// What separates a volume from another one or from the outside.
#[derive(Clone, Copy, Debug)]
pub struct Face {
    pub volume: usize,
    /// The volume on the other side, or the boundary.
    pub beyond: Result<usize, BoundaryId>,
    pub center: Point,
    /// The normal times the area, pointing out of `volume`. Faces between two volumes may
    /// consist of several flat parts, of which this is the sum.
    pub area: Point,
}

/// Volumes that fill some domains of a mesh.
#[derive(Clone, Debug)]
pub struct Polyhedra {
    dimension: usize,
    centers: Vec<Point>,
    sizes: Vec<f64>,
    faces: Vec<Face>,
    /// Faces of each volume, and whether it is the one on the other side.
    adjacent: Vec<(u32, bool)>,
    starts: Vec<usize>,
    /// The volume around each vertex, if they surround vertices.
    around: Vec<Option<u32>>,
}

impl Polyhedra {
    /// Volumes around the vertices of a mesh, which are its median dual.
    ///
    /// A point belongs to the vertex with the largest barycentric coordinate. There are
    /// about five times fewer volumes than tetrahedra, with about 14 neighbors each. Curved
    /// sides of cells are taken as straight.
    ///
    /// Centers are the vertices, and those of faces the middles between them. Faces have
    /// kinks, but fluxes at these places give the exact balance of each volume if they are
    /// linear in space. The places at boundaries are chosen for this as well.
    ///
    /// # Panics
    /// If a facet at the edge of the domains belongs to no boundary, see
    /// [`Mesh::with_interfaces`].
    pub fn around_vertices(mesh: &Mesh, domains: &[DomainId]) -> Self {
        let dimension = mesh.dimension();
        let count = dimension as f64;
        let mut around = vec![None; mesh.vertices().len()];
        let (mut centers, mut sizes) = (Vec::<Point>::new(), Vec::<f64>::new());
        let mut faces: Vec<Face> = Vec::new();
        let mut face_of_edge = vec![usize::MAX; mesh.edges().len()];
        let boundaries = boundary_of_facets(mesh);
        for cell in cells_of(mesh, domains) {
            let vertices = mesh.cell_vertices(cell);
            let points = mesh.cell_points(cell);
            let size = cell_size(mesh, cell);
            let areas: [Point; 4] = std::array::from_fn(|facet| match facet <= dimension {
                true => facet_area(mesh, cell, facet),
                false => [0.0; 3],
            });
            for &vertex in vertices {
                let volume = *around[vertex].get_or_insert_with(|| {
                    centers.push(mesh.vertices()[vertex]);
                    sizes.push(0.0);
                    sizes.len() as u32 - 1
                });
                sizes[volume as usize] += size / (count + 1.0);
            }
            for (local, &edge) in mesh.cell_edges(cell).iter().enumerate() {
                let [first, second] = EDGE_VERTICES[local];
                let [a, b] = [first, second].map(|i| around[vertices[i]].unwrap() as usize);
                let area = sub(areas[first], areas[second]);
                let area = scale(area, 1.0 / (count * (count + 1.0)));
                if face_of_edge[edge] == usize::MAX {
                    face_of_edge[edge] = faces.len();
                    faces.push(Face {
                        volume: a,
                        beyond: Ok(b),
                        center: scale(add(points[first], points[second]), 0.5),
                        area: [0.0; 3],
                    });
                }
                let face = &mut faces[face_of_edge[edge]];
                let sign = if face.volume == a { 1.0 } else { -1.0 };
                face.area = add(face.area, scale(area, sign));
            }
        }
        for (cell, facet) in edge_of_domains(mesh, domains) {
            let boundary = boundary_at(mesh, &boundaries, cell, facet);
            let points = mesh.cell_points(cell);
            let corners = facet_vertices(dimension, facet);
            let sum = corners.iter().map(|&i| points[i]).fold([0.0; 3], add);
            let area = scale(facet_area(mesh, cell, facet), 1.0 / count);
            let other = 0.5 / (count + 1.0);
            let own = 1.0 - (count - 1.0) * other;
            for &corner in corners {
                let point = points[corner];
                faces.push(Face {
                    volume: around[mesh.cell_vertices(cell)[corner]].unwrap() as usize,
                    beyond: Err(boundary),
                    center: add(scale(point, own), scale(sub(sum, point), other)),
                    area,
                });
            }
        }
        Self::new(dimension, centers, sizes, faces, around)
    }

    /// The cells of a mesh themselves. Curved sides are taken as straight.
    ///
    /// # Panics
    /// As for [`Polyhedra::around_vertices`].
    pub fn of_cells(mesh: &Mesh, domains: &[DomainId]) -> Self {
        let dimension = mesh.dimension();
        let boundaries = boundary_of_facets(mesh);
        let mut volume_of = vec![usize::MAX; mesh.cell_count()];
        for (volume, cell) in cells_of(mesh, domains).enumerate() {
            volume_of[cell] = volume;
        }
        let mean = |points: &mut dyn Iterator<Item = Point>, count: usize| {
            scale(points.fold([0.0; 3], add), 1.0 / count as f64)
        };
        let (mut centers, mut sizes, mut faces) = (Vec::new(), Vec::new(), Vec::new());
        for cell in cells_of(mesh, domains) {
            let points = mesh.cell_points(cell);
            let mut corners = points[..=dimension].iter().copied();
            centers.push(mean(&mut corners, dimension + 1));
            sizes.push(cell_size(mesh, cell));
            for facet in 0..=dimension {
                let other = mesh.neighbor(cell, facet).map(|other| volume_of[other]);
                let beyond = match other.filter(|&other| other != usize::MAX) {
                    Some(other) if other < volume_of[cell] => continue,
                    Some(other) => Ok(other),
                    None => Err(boundary_at(mesh, &boundaries, cell, facet)),
                };
                let corners = facet_vertices(dimension, facet);
                faces.push(Face {
                    volume: volume_of[cell],
                    beyond,
                    center: mean(&mut corners.iter().map(|&i| points[i]), dimension),
                    area: facet_area(mesh, cell, facet),
                });
            }
        }
        Self::new(dimension, centers, sizes, faces, Vec::new())
    }

    fn new(
        dimension: usize,
        centers: Vec<Point>,
        sizes: Vec<f64>,
        faces: Vec<Face>,
        around: Vec<Option<u32>>,
    ) -> Self {
        let mut starts = vec![0; sizes.len() + 1];
        let sides = |face: &Face| [Some(face.volume), face.beyond.ok()];
        for volume in faces.iter().flat_map(sides).flatten() {
            starts[volume + 1] += 1;
        }
        for i in 1..starts.len() {
            starts[i] += starts[i - 1];
        }
        let mut next = starts.clone();
        let mut adjacent = vec![(0, false); starts[sizes.len()]];
        for (index, face) in faces.iter().enumerate() {
            for (side, volume) in sides(face).into_iter().enumerate() {
                if let Some(volume) = volume {
                    adjacent[next[volume]] = (index as u32, side == 1);
                    next[volume] += 1;
                }
            }
        }
        Polyhedra {
            dimension,
            centers,
            sizes,
            faces,
            adjacent,
            starts,
            around,
        }
    }

    pub fn dimension(&self) -> usize {
        self.dimension
    }

    pub fn count(&self) -> usize {
        self.sizes.len()
    }

    pub fn centers(&self) -> &[Point] {
        &self.centers
    }

    /// The volume, area or length of each.
    pub fn sizes(&self) -> &[f64] {
        &self.sizes
    }

    pub fn faces(&self) -> &[Face] {
        &self.faces
    }

    /// The faces of a volume, and whether it is the one beyond.
    pub fn faces_of(&self, volume: usize) -> &[(u32, bool)] {
        &self.adjacent[self.starts[volume]..self.starts[volume + 1]]
    }

    /// Where the faces of a volume start among those of all.
    pub(crate) fn start(&self, volume: usize) -> usize {
        self.starts[volume]
    }

    /// The volume around a vertex of the mesh.
    pub fn around(&self, vertex: usize) -> Option<usize> {
        self.around.get(vertex)?.map(|volume| volume as usize)
    }
}

fn cells_of(mesh: &Mesh, domains: &[DomainId]) -> impl Iterator<Item = usize> {
    (0..mesh.cell_count()).filter(|&cell| domains.contains(&mesh.cell_domain(cell)))
}

/// The facets at which some domains end.
fn edge_of_domains(mesh: &Mesh, domains: &[DomainId]) -> impl Iterator<Item = (usize, usize)> {
    cells_of(mesh, domains).flat_map(move |cell| {
        let is_edge = move |&facet: &usize| {
            let other = mesh.neighbor(cell, facet);
            other.is_none_or(|other| !domains.contains(&mesh.cell_domain(other)))
        };
        let facets = (0..=mesh.dimension()).filter(is_edge);
        facets.map(move |facet| (cell, facet))
    })
}

fn boundary_of_facets(mesh: &Mesh) -> HashMap<(usize, usize), BoundaryId> {
    let facets = mesh.boundary_facets().iter();
    facets
        .flat_map(|facet| mesh.facet_sides(facet).map(|side| (side, facet.boundary)))
        .collect()
}

fn boundary_at(
    mesh: &Mesh,
    boundaries: &HashMap<(usize, usize), BoundaryId>,
    cell: usize,
    facet: usize,
) -> BoundaryId {
    *boundaries.get(&(cell, facet)).unwrap_or_else(|| {
        let domain = &mesh.domain_names()[mesh.cell_domain(cell).0];
        panic!("the edge of \"{domain}\" belongs to no boundary")
    })
}

fn facet_area(mesh: &Mesh, cell: usize, facet: usize) -> Point {
    let (normal, area) = mesh.facet_normal(cell, facet);
    scale(normal, area)
}

pub(crate) fn cell_size(mesh: &Mesh, cell: usize) -> f64 {
    // Unused axes have the length one.
    let factorial = [1.0, 1.0, 2.0, 6.0][mesh.dimension()];
    weakform_mesh::signed_volume(mesh.cell_points(cell)) * 6.0 / factorial
}

#[cfg(test)]
mod tests {
    use super::*;
    use weakform_geometry::vector::{dot, norm};
    use weakform_mesh::{box_mesh, interval_mesh, rectangle_mesh};

    /// Closed surfaces whose moments give the volume, whatever the shapes are.
    fn check(volumes: &Polyhedra, total: f64) {
        let sum: f64 = volumes.sizes().iter().sum();
        assert!((sum / total - 1.0).abs() < 1e-12);
        let mut moment = 0.0;
        for volume in 0..volumes.count() {
            let mut closed = [0.0; 3];
            for &(face, is_beyond) in volumes.faces_of(volume) {
                let sign = if is_beyond { -1.0 } else { 1.0 };
                closed = add(closed, scale(volumes.faces()[face as usize].area, sign));
            }
            assert!(norm(closed) < 1e-12, "{closed:?}");
        }
        for face in volumes.faces() {
            match face.beyond {
                // Normals lead from one volume to the other.
                Ok(other) => {
                    let way = sub(volumes.centers()[other], volumes.centers()[face.volume]);
                    assert!(dot(way, face.area) > 0.0);
                }
                Err(_) => moment += dot(face.center, face.area),
            }
        }
        assert!((moment / volumes.dimension() as f64 / total - 1.0).abs() < 1e-12);
    }

    /// The balance of each volume for a flux that is linear in space.
    fn check_linear_flux(volumes: &Polyhedra) {
        let flux = |[x, y, z]: Point| [2.0 * x + y - z, x - 3.0 * y, 5.0 * z + 4.0 * y - x];
        let divergence = [2.0, -1.0, 4.0][volumes.dimension() - 1];
        let mut sums = vec![0.0; volumes.count()];
        for face in volumes.faces() {
            let through = dot(flux(face.center), face.area);
            sums[face.volume] += through;
            if let Ok(other) = face.beyond {
                sums[other] -= through;
            }
        }
        for (sum, size) in sums.iter().zip(volumes.sizes()) {
            assert!((sum / size - divergence).abs() < 1e-10);
        }
    }

    #[test]
    fn volumes_are_closed() {
        let bend = |[x, y, z]: Point| [x + 0.1 * y * y, y + 0.1 * z * x, z + 0.1 * x];
        let meshes = [
            interval_mesh(0.0, 2.0, 5),
            rectangle_mesh([0.0; 2], [2.0, 1.0], [6, 4])
                .with_positions(|[x, y, _]| [x + 0.1 * y * y, y + 0.1 * x, 0.0]),
            box_mesh([2.0, 1.0, 1.0], [5, 4, 3]).with_positions(bend),
        ];
        for mesh in &meshes {
            let total = (0..mesh.cell_count())
                .map(|cell| cell_size(mesh, cell))
                .sum();
            let both = [Polyhedra::around_vertices, Polyhedra::of_cells];
            for volumes in both.map(|create| create(mesh, &[DomainId(0)])) {
                check(&volumes, total);
                check_linear_flux(&volumes);
            }
        }
    }
}
