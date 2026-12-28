//! Simplex meshes in one, two and three dimensions and their generation.

use weakform_geometry::hash::HashMap;
use weakform_geometry::vector::{add, cross, dot, norm, scale, sub};

mod automatic;
pub mod common;
mod contour;
mod curved;
mod delaunay2;
mod delaunay3;
mod distance;
mod divide;
mod extract;
mod generate;
mod layers;
mod locate;
mod metric;
mod optimize;
mod predicates;
mod recover;
mod refine;
mod remesh;
mod repeat;
mod size;
mod sketch;
mod surface;
mod sweep;
mod volume;
mod wrap;

pub use automatic::{DomainSizing, Gap, Meshes, Reason, Shape, SizeNote, Sizing};
pub use distance::NearestFacet;
pub use divide::{Divided, Indivisible, Polyhedral, divide_polygons};
pub use generate::{box_mesh, interval_mesh, rectangle_mesh};
pub use layers::BoundaryLayers;
pub use locate::{CellTree, Locator};
pub use metric::{Metric, edge_length, metric_of_cell};
pub use optimize::quality;
pub use refine::Refinement;
pub use remesh::count_cells;
use repeat::Repetition;
pub use repeat::{Link, match_points, unite};
pub use size::SizeSource;
pub use sketch::{mesh_sketch, mesh_sketch_with};
pub use sweep::{Layer, extrude, revolve};
pub use volume::{
    MOST_CELLS, MeshError, MeshOptions, Wishes, mesh_periodic_solid, mesh_solid, mesh_solid_with,
};
pub use weakform_geometry::vector::Point;
pub use wrap::{LooseSurface, LooseTriangle};

/// Vertices of each face of a tetrahedron, face `i` being opposite vertex `i`.
/// They are ordered counterclockwise when seen from outside.
pub const FACE_VERTICES: [[usize; 3]; 4] = [[1, 2, 3], [0, 3, 2], [0, 1, 3], [0, 2, 1]];

/// End points of each edge of a tetrahedron. The first three belong to the
/// triangle and the first one to the segment formed by the first vertices.
pub const EDGE_VERTICES: [[usize; 2]; 6] = [[0, 1], [1, 2], [2, 0], [0, 3], [1, 3], [2, 3]];

/// Vertices of a facet of a cell, facet `i` being opposite vertex `i`.
///
/// Facets are the parts of a cell with one dimension less: faces of
/// tetrahedra, sides of triangles, end points of segments.
pub fn facet_vertices(dimension: usize, facet: usize) -> &'static [usize] {
    const SIDES: [[usize; 2]; 3] = [[1, 2], [2, 0], [0, 1]];
    const ENDS: [[usize; 1]; 2] = [[1], [0]];
    match dimension {
        1 => &ENDS[facet],
        2 => &SIDES[facet],
        _ => &FACE_VERTICES[facet],
    }
}

/// Identifies a named part of the boundary of a mesh or of an interface inside it.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct BoundaryId(pub usize);

/// Identifies a named part of the interior of a mesh, such as one material.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct DomainId(pub usize);

/// A facet of a cell that belongs to a boundary or interface.
#[derive(Clone, Copy, Debug)]
pub struct BoundaryFacet {
    pub cell: usize,
    /// Index of the facet within the cell, see [`facet_vertices`].
    pub facet: usize,
    pub boundary: BoundaryId,
}

const NONE: usize = usize::MAX;

/// A conforming mesh of positively oriented segments, triangles or tetrahedra.
///
/// Meshes of round parts have cells with curved sides, see [`Mesh::cell_bends`].
/// Unused coordinates of points are zero. Triangles may also form a surface in space.
#[derive(Clone, Debug)]
pub struct Mesh {
    dimension: usize,
    /// Number of coordinates, which is larger than the dimension for surfaces in space.
    axes: usize,
    vertices: Vec<Point>,
    /// Only the first `dimension + 1` entries of each cell are used.
    cells: Vec<[usize; 4]>,
    edges: Vec<[usize; 2]>,
    /// Distance of the middle of each edge from its chord, or empty if all are straight.
    bends: Vec<Point>,
    cell_edges: Vec<[usize; 6]>,
    /// Vertices of all triangles, which are the cells in two dimensions.
    triangles: Vec<[usize; 3]>,
    cell_triangles: Vec<[usize; 4]>,
    neighbors: Vec<[usize; 4]>,
    domains: Vec<DomainId>,
    domain_names: Vec<String>,
    boundary_facets: Vec<BoundaryFacet>,
    boundary_names: Vec<String>,
    repetition: Repetition,
    has_layers: bool,
}

impl Mesh {
    /// Builds a mesh from its cells, which have one vertex more than dimensions.
    ///
    /// `classify` assigns facets, given by their sorted vertex indices, to an
    /// entry of `boundary_names`. It must do so for all outer facets; inner
    /// ones may be assigned to form interfaces.
    ///
    /// # Panics
    /// If a cell is degenerate or inverted, more than two cells share a facet,
    /// or an outer facet is not assigned.
    pub fn new<const N: usize>(
        vertices: Vec<Point>,
        cells: Vec<[usize; N]>,
        boundary_names: Vec<String>,
        classify: impl Fn(&[usize]) -> Option<usize>,
    ) -> Self {
        let axes = N - 1;
        Mesh::in_space(axes, vertices, cells, boundary_names, classify)
    }

    /// Like [`Mesh::new`] for cells in a space with more dimensions.
    ///
    /// Any number of triangles may meet at an edge there. They only count as neighbors if
    /// there are two of them. Where more of them meet in a boundary, it has one facet.
    fn in_space<const N: usize>(
        axes: usize,
        vertices: Vec<Point>,
        cells: Vec<[usize; N]>,
        boundary_names: Vec<String>,
        classify: impl Fn(&[usize]) -> Option<usize>,
    ) -> Self {
        let dimension = N - 1;
        assert!((1..=3).contains(&dimension));
        assert!(axes == dimension || axes == 3 && dimension == 2);
        let facet_key = |cell: &[usize; 4], facet: usize| {
            let mut key = [NONE; 3];
            for (k, &v) in key.iter_mut().zip(facet_vertices(dimension, facet)) {
                *k = cell[v];
            }
            key.sort_unstable();
            key
        };
        let cells: Vec<[usize; 4]> = cells
            .into_iter()
            .map(|cell| std::array::from_fn(|i| cell.get(i).copied().unwrap_or(NONE)))
            .collect();
        let mut uses: HashMap<[usize; 3], usize> = HashMap::default();
        if axes > dimension {
            for cell in &cells {
                for facet in 0..=dimension {
                    *uses.entry(facet_key(cell, facet)).or_default() += 1;
                }
            }
        }
        let mut mesh = Mesh {
            dimension,
            axes,
            vertices,
            neighbors: vec![[NONE; 4]; cells.len()],
            domains: vec![DomainId(0); cells.len()],
            domain_names: vec!["domain_1".to_owned()],
            edges: Vec::new(),
            bends: Vec::new(),
            cell_edges: Vec::with_capacity(cells.len()),
            triangles: Vec::new(),
            cell_triangles: vec![[NONE; 4]; cells.len()],
            boundary_facets: Vec::new(),
            boundary_names,
            repetition: Repetition::default(),
            has_layers: false,
            cells,
        };
        mesh.check_orientation();
        let mut edge_ids = HashMap::default();
        let mut open_facets: HashMap<[usize; 3], (usize, usize)> = HashMap::default();
        for index in 0..mesh.cells.len() {
            let cell = mesh.cells[index];
            let mut edges = [NONE; 6];
            for (id, [a, b]) in edges
                .iter_mut()
                .zip(EDGE_VERTICES)
                .take(edge_count(dimension))
            {
                let edge = [cell[a].min(cell[b]), cell[a].max(cell[b])];
                *id = *edge_ids.entry(edge).or_insert_with(|| {
                    mesh.edges.push(edge);
                    mesh.edges.len() - 1
                });
            }
            mesh.cell_edges.push(edges);
            for facet in 0..=dimension {
                let key = facet_key(&cell, facet);
                let is_junction = uses.get(&key).is_some_and(|&count| count > 2);
                if is_junction && open_facets.contains_key(&key) {
                    continue;
                }
                let boundary = classify(&key[..dimension]);
                match open_facets.remove(&key) {
                    None => {
                        open_facets.insert(key, (index, facet));
                        if dimension == 3 {
                            mesh.cell_triangles[index][facet] = mesh.triangles.len();
                            mesh.triangles.push(key);
                        }
                        // An interface belongs to the first of its cells.
                        if let Some(boundary) = boundary {
                            mesh.boundary_facets.push(BoundaryFacet {
                                cell: index,
                                facet,
                                boundary: BoundaryId(boundary),
                            });
                        }
                    }
                    Some((other, other_facet)) => {
                        assert!(
                            mesh.neighbors[other][other_facet] == NONE,
                            "facet {key:?} is shared by more than two cells"
                        );
                        mesh.neighbors[index][facet] = other;
                        mesh.cell_triangles[index][facet] = mesh.cell_triangles[other][other_facet];
                        mesh.neighbors[other][other_facet] = index;
                    }
                }
            }
        }
        for key in open_facets.keys() {
            assert!(
                classify(&key[..dimension]).is_some(),
                "outer facet {key:?} belongs to no boundary"
            );
        }
        if dimension == 2 {
            let cells = mesh.cells.iter().map(|&[a, b, c, _]| [a, b, c]);
            mesh.triangles = cells.collect();
            for (index, triangles) in mesh.cell_triangles.iter_mut().enumerate() {
                triangles[0] = index;
            }
        }
        let count = mesh.boundary_names.len();
        assert!(mesh.boundary_facets.iter().all(|f| f.boundary.0 < count));
        mesh
    }

    /// Divides the mesh into named domains, given by an index for each cell.
    pub fn with_domains(mut self, names: Vec<String>, domains: &[usize]) -> Self {
        assert_eq!(domains.len(), self.cells.len());
        assert!(domains.iter().all(|&domain| domain < names.len()));
        self.domains = domains.iter().map(|&domain| DomainId(domain)).collect();
        self.domain_names = names;
        self
    }

    /// Adds a boundary for every pair of touching domains, named like `a/b`.
    ///
    /// Names follow the order of the domains. Facets that already belong to a
    /// boundary keep it.
    pub fn with_interfaces(mut self) -> Self {
        let mut taken = vec![[false; 4]; self.cells.len()];
        for facet in &self.boundary_facets {
            for (cell, side) in self.facet_sides(facet) {
                taken[cell][side] = true;
            }
        }
        for cell in 0..self.cells.len() {
            for (facet, &taken) in taken[cell].iter().enumerate().take(self.dimension + 1) {
                let Some(neighbor) = self.neighbor(cell, facet) else {
                    continue;
                };
                let (first, second) = (self.domains[cell].0, self.domains[neighbor].0);
                // Every facet is found from both sides and added from the first domain.
                if taken || first >= second {
                    continue;
                }
                let [a, b] = [first, second].map(|domain| &self.domain_names[domain]);
                let name = format!("{a}/{b}");
                let boundary = self.boundary(&name).unwrap_or_else(|| {
                    self.boundary_names.push(name);
                    BoundaryId(self.boundary_names.len() - 1)
                });
                self.boundary_facets.push(BoundaryFacet {
                    cell,
                    facet,
                    boundary,
                });
            }
        }
        self
    }

    /// Adds domains of another mesh, which may lie at the same place as others.
    ///
    /// `rename` gives the new names of domains and boundaries, or nothing for domains to leave
    /// out. Boundaries for which it gives nothing keep their name. Nothing connects both
    /// meshes.
    ///
    /// # Panics
    /// If the number of dimensions differs, or the mesh repeats itself.
    pub fn with_overlay(mut self, other: &Mesh, rename: &dyn Fn(&str) -> Option<String>) -> Self {
        assert_eq!((self.dimension, self.axes), (other.dimension, other.axes));
        assert!(self.repetition_is_empty() && other.repetition_is_empty());
        let domains = other.domain_names.iter().map(|name| {
            let name = rename(name)?;
            Some(self.domain(&name).unwrap_or_else(|| {
                self.domain_names.push(name);
                DomainId(self.domain_names.len() - 1)
            }))
        });
        let domains: Vec<Option<DomainId>> = domains.collect();
        if !(self.bends.is_empty() && other.bends.is_empty()) {
            self.bends.resize(self.edges.len(), [0.0; 3]);
        }
        let mut numbers = vec![NONE; other.cells.len()];
        let mut vertices = vec![NONE; other.vertices.len()];
        let mut edges = vec![NONE; other.edges.len()];
        let mut triangles = vec![NONE; other.triangles.len()];
        for cell in 0..other.cells.len() {
            let Some(domain) = domains[other.domains[cell].0] else {
                continue;
            };
            numbers[cell] = self.cells.len();
            let mut corners = other.cells[cell];
            for corner in corners.iter_mut().filter(|corner| **corner != NONE) {
                let number = &mut vertices[*corner];
                if *number == NONE {
                    *number = self.vertices.len();
                    self.vertices.push(other.vertices[*corner]);
                }
                *corner = *number;
            }
            let mut own_edges = other.cell_edges[cell];
            for edge in own_edges.iter_mut().filter(|edge| **edge != NONE) {
                let number = &mut edges[*edge];
                if *number == NONE {
                    *number = self.edges.len();
                    let mut ends = other.edges[*edge].map(|vertex| vertices[vertex]);
                    ends.sort_unstable();
                    self.edges.push(ends);
                    if !self.bends.is_empty() {
                        let bend = other.bends.get(*edge).copied();
                        self.bends.push(bend.unwrap_or_default());
                    }
                }
                *edge = *number;
            }
            let mut own_triangles = other.cell_triangles[cell];
            for triangle in own_triangles.iter_mut().filter(|index| **index != NONE) {
                let number = &mut triangles[*triangle];
                if *number == NONE {
                    *number = self.triangles.len();
                    let mut corners = other.triangles[*triangle].map(|vertex| vertices[vertex]);
                    if self.dimension == 3 {
                        corners.sort_unstable();
                    }
                    self.triangles.push(corners);
                }
                *triangle = *number;
            }
            self.cells.push(corners);
            self.cell_edges.push(own_edges);
            self.cell_triangles.push(own_triangles);
            self.domains.push(domain);
        }
        for cell in (0..other.cells.len()).filter(|&cell| numbers[cell] != NONE) {
            let neighbors = other.neighbors[cell].map(|next| match next {
                NONE => NONE,
                next => numbers[next],
            });
            self.neighbors.push(neighbors);
        }
        for facet in &other.boundary_facets {
            let mut sides = other.facet_sides(facet);
            let Some((cell, side)) = sides.find(|&(cell, _)| numbers[cell] != NONE) else {
                continue;
            };
            let name = &other.boundary_names[facet.boundary.0];
            let name = rename(name).unwrap_or_else(|| name.clone());
            let boundary = self.boundary(&name).unwrap_or_else(|| {
                self.boundary_names.push(name);
                BoundaryId(self.boundary_names.len() - 1)
            });
            self.boundary_facets.push(BoundaryFacet {
                cell: numbers[cell],
                facet: side,
                boundary,
            });
        }
        self.has_layers |= other.has_layers;
        self
    }

    /// Moves the facets of some boundaries that touch some domains to a new boundary, which
    /// replaces those of which nothing remains.
    ///
    /// Returns how many were moved. If there are none, nothing changes.
    pub fn split_boundary(
        &mut self,
        name: &str,
        boundaries: &[BoundaryId],
        domains: &[DomainId],
    ) -> usize {
        let moves: Vec<bool> = self
            .boundary_facets
            .iter()
            .filter(|facet| boundaries.contains(&facet.boundary))
            .map(|facet| {
                let mut sides = self.facet_sides(facet);
                sides.any(|(cell, _)| domains.contains(&self.cell_domain(cell)))
            })
            .collect();
        let count = moves.iter().filter(|&&moves| moves).count();
        if count == 0 {
            return 0;
        }
        let new = BoundaryId(self.boundary_names.len());
        self.boundary_names.push(name.to_owned());
        let facets = self.boundary_facets.iter_mut();
        let facets = facets.filter(|facet| boundaries.contains(&facet.boundary));
        for (facet, _) in facets.zip(&moves).filter(|(_, moves)| **moves) {
            facet.boundary = new;
        }
        let mut is_kept: Vec<bool> = (0..=new.0)
            .map(|index| !boundaries.contains(&BoundaryId(index)))
            .collect();
        for facet in &self.boundary_facets {
            is_kept[facet.boundary.0] = true;
        }
        let kept = is_kept.iter().scan(0, |next, &is_kept| {
            let number = *next;
            *next += usize::from(is_kept);
            Some(BoundaryId(number))
        });
        let numbers: Vec<BoundaryId> = kept.collect();
        for facet in &mut self.boundary_facets {
            facet.boundary = numbers[facet.boundary.0];
        }
        let mut is_kept = is_kept.into_iter();
        self.boundary_names.retain(|_| is_kept.next() == Some(true));
        count
    }

    /// The boundaries with nothing but one of the given domains next to them, in part or
    /// everywhere.
    pub fn outer_boundaries(&self, domains: &[DomainId]) -> Vec<BoundaryId> {
        let mut is_found = vec![false; self.boundary_names.len()];
        for facet in &self.boundary_facets {
            let mut sides = self.facet_sides(facet);
            let is_next = sides.next().map(|(cell, _)| self.cell_domain(cell));
            let is_next = is_next.is_some_and(|domain| domains.contains(&domain));
            is_found[facet.boundary.0] |= is_next && sides.next().is_none();
        }
        let indices = is_found.iter().enumerate();
        let found = indices.filter(|(_, is_found)| **is_found);
        found.map(|(index, _)| BoundaryId(index)).collect()
    }

    /// Makes one boundary of all those with the same name.
    fn with_united_boundaries(mut self) -> Self {
        let mut names: Vec<String> = Vec::new();
        let mut numbers = HashMap::default();
        let targets: Vec<BoundaryId> = std::mem::take(&mut self.boundary_names)
            .into_iter()
            .map(|name| {
                let next = names.len();
                *numbers.entry(name.clone()).or_insert_with(|| {
                    names.push(name);
                    BoundaryId(next)
                })
            })
            .collect();
        for facet in &mut self.boundary_facets {
            facet.boundary = targets[facet.boundary.0];
        }
        self.boundary_names = names;
        self
    }

    /// The cells that share a facet, each with its own number of the facet.
    pub fn facet_sides(&self, facet: &BoundaryFacet) -> impl Iterator<Item = (usize, usize)> {
        let first = (facet.cell, facet.facet);
        let other = self.neighbor(facet.cell, facet.facet).and_then(|cell| {
            let back = |&side: &usize| self.neighbor(cell, side) == Some(facet.cell);
            Some((cell, (0..=self.dimension).find(back)?))
        });
        std::iter::once(first).chain(other)
    }

    fn check_orientation(&self) {
        for cell in 0..self.cells.len() {
            let measure = self.cell_measure(cell);
            assert!(measure > 0.0, "cell {cell} has size {measure}");
        }
    }

    pub fn dimension(&self) -> usize {
        self.dimension
    }

    /// The number of coordinates that positions have.
    pub fn axes(&self) -> usize {
        self.axes
    }

    /// Whether the cells are triangles that form a surface in space.
    pub fn is_surface(&self) -> bool {
        self.axes > self.dimension
    }

    pub fn vertices(&self) -> &[Point] {
        &self.vertices
    }

    pub fn cell_count(&self) -> usize {
        self.cells.len()
    }

    pub fn cell_vertices(&self, cell: usize) -> &[usize] {
        &self.cells[cell][..=self.dimension]
    }

    pub fn edges(&self) -> &[[usize; 2]] {
        &self.edges
    }

    /// Edge indices of a cell, ordered like [`EDGE_VERTICES`].
    pub fn cell_edges(&self, cell: usize) -> &[usize] {
        &self.cell_edges[cell][..edge_count(self.dimension)]
    }

    /// Number of different triangles, which are the cells in two dimensions.
    pub fn triangle_count(&self) -> usize {
        self.triangles.len()
    }

    pub fn triangle_vertices(&self, triangle: usize) -> [usize; 3] {
        self.triangles[triangle]
    }

    /// Triangle indices of a cell: its facets in three dimensions, or itself.
    pub fn cell_triangles(&self, cell: usize) -> &[usize] {
        let count = [0, 0, 1, 4][self.dimension];
        &self.cell_triangles[cell][..count]
    }

    /// The cell on the other side of a facet, or `None` at the outer boundary.
    pub fn neighbor(&self, cell: usize, facet: usize) -> Option<usize> {
        Some(self.neighbors[cell][facet]).filter(|&neighbor| neighbor != NONE)
    }

    pub fn boundary_facets(&self) -> &[BoundaryFacet] {
        &self.boundary_facets
    }

    pub fn boundary_names(&self) -> &[String] {
        &self.boundary_names
    }

    pub fn boundary(&self, name: &str) -> Option<BoundaryId> {
        self.boundary_names
            .iter()
            .position(|other| other == name)
            .map(BoundaryId)
    }

    pub fn domain_names(&self) -> &[String] {
        &self.domain_names
    }

    pub fn domain(&self, name: &str) -> Option<DomainId> {
        self.domain_names
            .iter()
            .position(|other| other == name)
            .map(DomainId)
    }

    pub fn cell_domain(&self, cell: usize) -> DomainId {
        self.domains[cell]
    }

    /// The corners of a cell, completed to a tetrahedron by unit vectors along
    /// the unused axes, or by the normal of a surface. Its orientation is that of the cell.
    pub fn cell_points(&self, cell: usize) -> [Point; 4] {
        let cell = self.cells[cell];
        if self.is_surface() {
            let [a, b, c] = [0, 1, 2].map(|i| self.vertices[cell[i]]);
            let normal = cross(sub(b, a), sub(c, a));
            return [a, b, c, add(a, scale(normal, 1.0 / norm(normal)))];
        }
        std::array::from_fn(|i| {
            if i <= self.dimension {
                self.vertices[cell[i]]
            } else {
                let mut axis = [0.0; 3];
                axis[i - 1] = 1.0;
                add(self.vertices[cell[0]], axis)
            }
        })
    }

    /// Outward unit normal of a facet and its area or length, which is 1 for points.
    ///
    /// Both are those of the flat facet between the corners if it is curved.
    pub fn facet_normal(&self, cell: usize, facet: usize) -> (Point, f64) {
        let points = self.cell_points(cell);
        let vertices = facet_vertices(self.dimension, facet);
        let (vector, factor) = match self.dimension {
            1 => ([if facet == 0 { 1.0 } else { -1.0 }, 0.0, 0.0], 1.0),
            2 if self.is_surface() => {
                let along = sub(points[vertices[1]], points[vertices[0]]);
                (cross(along, sub(points[3], points[0])), 1.0)
            }
            2 => {
                let [x, y, _] = sub(points[vertices[1]], points[vertices[0]]);
                ([y, -x, 0.0], 1.0)
            }
            _ => {
                let [a, b, c] = [0, 1, 2].map(|i| points[vertices[i]]);
                (cross(sub(b, a), sub(c, a)), 0.5)
            }
        };
        let length = norm(vector);
        (scale(vector, 1.0 / length), factor * length)
    }

    /// The largest curvature of a surface in space at a cell, from its bends and from the
    /// angles to the cells next to it.
    ///
    /// Folds with an angle of more than 35 degrees do not count, and other meshes have none.
    pub fn cell_bend(&self, cell: usize) -> f64 {
        if !self.is_surface() {
            return 0.0;
        }
        let vertices = self.cell_vertices(cell);
        let own = self.cell_bends(cell).map_or(0.0, |bends| {
            let edges = EDGE_VERTICES.iter().zip(bends).take(3);
            let curvatures = edges.map(|(ends, bend)| {
                let [a, b] = ends.map(|end| self.vertices[vertices[end]]);
                8.0 * norm(bend) / dot(sub(b, a), sub(b, a))
            });
            curvatures.fold(0.0, f64::max)
        });
        let neighbors = (0..=self.dimension).map(|facet| self.neighbor(cell, facet));
        let largest = neighbors
            .clone()
            .flatten()
            .map(|other| self.angle_bend(other));
        // At a free side, the only neighbors may lie in the same plane.
        let has_free_side = neighbors.clone().any(|other| other.is_none());
        let beside = largest.filter(|_| has_free_side).fold(0.0, f64::max);
        own.max(self.angle_bend(cell)).max(beside)
    }

    /// The largest curvature between a cell and those next to it.
    fn angle_bend(&self, cell: usize) -> f64 {
        const FOLD: f64 = 0.61;
        let shape = |cell: usize| {
            let [a, b, c, end] = self.cell_points(cell);
            (scale(add(add(a, b), c), 1.0 / 3.0), sub(end, a))
        };
        let (center, normal) = shape(cell);
        let others = (0..=self.dimension).filter_map(|facet| self.neighbor(cell, facet));
        let bends = others.map(|other| {
            let (other_center, other_normal) = shape(other);
            // The sides of neighbors may be opposite ones.
            let angle = norm(cross(normal, other_normal)).min(1.0).asin();
            if angle < FOLD {
                angle / norm(sub(other_center, center))
            } else {
                0.0
            }
        });
        bends.fold(0.0, f64::max)
    }

    /// This mesh, with the domains for which something is true taken from another one that has
    /// the same names. Nothing may connect them with the others.
    ///
    /// # Panics
    /// If the names or dimensions differ, or a mesh repeats itself.
    pub fn with_domains_of(&self, other: &Mesh, is_replaced: &dyn Fn(DomainId) -> bool) -> Self {
        assert_eq!(self.domain_names, other.domain_names);
        let empty = Mesh {
            vertices: Vec::new(),
            cells: Vec::new(),
            edges: Vec::new(),
            bends: Vec::new(),
            cell_edges: Vec::new(),
            triangles: Vec::new(),
            cell_triangles: Vec::new(),
            neighbors: Vec::new(),
            domains: Vec::new(),
            boundary_facets: Vec::new(),
            ..self.clone()
        };
        let from = |is_wanted: bool| {
            let domains = (0..self.domain_names.len()).map(DomainId);
            let wanted = domains.filter(move |&domain| is_replaced(domain) == is_wanted);
            let names: Vec<&String> = wanted.map(|domain| &self.domain_names[domain.0]).collect();
            move |name: &str| {
                let is_there = names.iter().any(|other| *other == name);
                is_there.then(|| name.to_owned())
            }
        };
        empty
            .with_overlay(self, &from(false))
            .with_overlay(other, &from(true))
    }

    /// Whether the mesh, or that it is a refinement of, got thin layers of cells at walls.
    pub fn has_layers(&self) -> bool {
        self.has_layers
    }

    /// Total area or length of a boundary.
    pub fn boundary_measure(&self, boundary: BoundaryId) -> f64 {
        self.boundary_facets
            .iter()
            .filter(|facet| facet.boundary == boundary)
            .map(|facet| self.facet_measure(facet.cell, facet.facet))
            .sum()
    }

    /// The same cells with every vertex at another position.
    ///
    /// # Panics
    /// If a cell is curved or the movement inverts one.
    pub fn with_positions(mut self, position: impl Fn(Point) -> Point) -> Self {
        assert!(!self.is_curved(), "curved cells do not keep their shape");
        for vertex in &mut self.vertices {
            *vertex = position(*vertex);
        }
        self.check_orientation();
        self
    }

    /// Moves vertices to where a coordinate is zero if they are as close as a tolerance, which
    /// is meant for errors from rounding.
    pub fn flatten(&mut self, axis: usize, tolerance: f64) {
        for vertex in &mut self.vertices {
            if vertex[axis].abs() <= tolerance {
                vertex[axis] = 0.0;
            }
        }
    }

    /// Moves every vertex that is not on a boundary or interface.
    ///
    /// # Panics
    /// If the movement inverts a cell.
    pub fn move_interior_vertices(&mut self, movement: impl Fn(usize, Point) -> Point) {
        let mut fixed = vec![false; self.vertices.len()];
        for facet in &self.boundary_facets {
            for &v in facet_vertices(self.dimension, facet.facet) {
                fixed[self.cells[facet.cell][v]] = true;
            }
        }
        for (index, vertex) in self.vertices.iter_mut().enumerate() {
            if !fixed[index] {
                *vertex = movement(index, *vertex);
            }
        }
        self.check_orientation();
    }
}

fn edge_count(dimension: usize) -> usize {
    dimension * (dimension + 1) / 2
}

pub fn signed_volume([a, b, c, d]: [Point; 4]) -> f64 {
    dot(sub(b, a), cross(sub(c, a), sub(d, a))) / 6.0
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn box_has_expected_volume_and_topology() {
        let mesh = box_mesh([2.0, 3.0, 0.5], [3, 4, 2]);
        let volume: f64 = (0..mesh.cell_count()).map(|c| mesh.cell_measure(c)).sum();
        assert!((volume - 3.0).abs() < 1e-12);
        assert_eq!(mesh.cell_count(), 6 * 24);
        // Two triangles per block side on the surface.
        assert_eq!(mesh.boundary_facets().len(), 2 * 2 * (12 + 6 + 8));
        // Euler characteristic of a ball: V - E + F - C = 1.
        let faces = (4 * mesh.cell_count() + mesh.boundary_facets().len()) / 2;
        let euler = (mesh.vertices().len() + faces) as i64
            - (mesh.edges().len() + mesh.cell_count()) as i64;
        assert_eq!(euler, 1);
    }

    #[test]
    fn meshes_can_lie_at_the_same_place() {
        let halves = |mesh: Mesh| {
            let sum = |cell| mesh.cell_points(cell).iter().map(|p| p[0]).sum::<f64>();
            let half = |cell| usize::from(sum(cell) > 2.0);
            let domains: Vec<usize> = (0..mesh.cell_count()).map(half).collect();
            mesh.with_domains(vec!["a".into(), "b".into()], &domains)
                .with_interfaces()
        };
        let coarse = halves(box_mesh([1.0; 3], [2, 1, 1]));
        let fine = halves(box_mesh([1.0; 3], [4, 3, 2]));
        let old = coarse.cell_count();
        let mesh = coarse.with_overlay(&fine, &|name| (name != "a").then(|| format!("{name}'")));
        assert_eq!(mesh.cell_count(), old + fine.cell_count() / 2);
        assert_eq!(mesh.domain_names(), ["a", "b", "b'"]);
        let volume = (old..mesh.cell_count()).map(|cell| mesh.cell_measure(cell));
        assert!((volume.sum::<f64>() - 0.5).abs() < 1e-12);
        // Nothing connects both meshes, and the new part has a closed surface.
        for cell in 0..mesh.cell_count() {
            for facet in 0..4 {
                let is_here = |f: &BoundaryFacet| (f.cell, f.facet) == (cell, facet);
                match mesh.neighbor(cell, facet) {
                    Some(other) => assert_eq!(cell < old, other < old),
                    None => assert!(mesh.boundary_facets().iter().any(is_here)),
                }
            }
        }
        for name in ["a/b", "a/b'"] {
            let interface = mesh.boundary(name).unwrap();
            let facets = mesh.boundary_facets().iter();
            let areas = facets
                .filter(|f| f.boundary == interface)
                .map(|f| mesh.facet_measure(f.cell, f.facet));
            assert!((areas.sum::<f64>() - 1.0).abs() < 1e-12);
        }
    }

    #[test]
    #[should_panic(expected = "curved")]
    fn curved_cells_cannot_change_their_positions() {
        let mut mesh = rectangle_mesh([0.0; 2], [1.0; 2], [1, 1]);
        mesh.bend_edges(&HashMap::from_iter([(mesh.edges()[0], [0.5, -0.1, 0.0])]));
        assert!(mesh.is_curved());
        let _ = mesh.with_positions(|[x, y, z]| [3.0 * x, y, z]);
    }

    #[test]
    fn boundary_faces_are_on_their_side() {
        let mesh = box_mesh([1.0, 1.0, 1.0], [2, 2, 2]);
        let x_max = mesh.boundary("x_max").unwrap();
        let faces: Vec<_> = mesh
            .boundary_facets()
            .iter()
            .filter(|face| face.boundary == x_max)
            .collect();
        assert_eq!(faces.len(), 8);
        for face in faces {
            for v in FACE_VERTICES[face.facet] {
                assert_eq!(mesh.cell_points(face.cell)[v][0], 1.0);
            }
        }
        assert!(mesh.boundary("nowhere").is_none());
    }
}
