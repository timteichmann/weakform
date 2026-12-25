//! Division of cells into smaller ones.

use weakform_geometry::hash::HashMap;
use weakform_geometry::vector::{add, cross, dot, norm, scale, sub};

use crate::{
    BoundaryFacet, EDGE_VERTICES, Mesh, NONE, Point, edge_count, facet_vertices, signed_volume,
};

/// The straight form of a new cell must have at least this part of the volume that
/// it would have without curved sides.
const LOWEST_VOLUME: f64 = 0.2;

/// A mesh with cells that are parts of the cells of another one.
#[derive(Clone, Debug)]
pub struct Refinement {
    pub mesh: Mesh,
    /// The original cell that contains each new cell.
    pub parents: Vec<usize>,
    /// The corners of each new cell in reference coordinates of the original one.
    pub corners: Vec<[Point; 4]>,
}

impl Refinement {
    /// A mesh whose cells are not divided.
    pub fn none(mesh: &Mesh) -> Self {
        Refinement {
            mesh: mesh.clone(),
            parents: (0..mesh.cells.len()).collect(),
            corners: vec![WHOLE; mesh.cells.len()],
        }
    }

    /// Divides cells of the refined mesh. The result refers to the original mesh.
    pub fn refined(&self, cells: &[usize]) -> Self {
        self.refined_with_origins(cells).0
    }

    /// Like [`Refinement::refined`], with the cell of this mesh that contains each new one.
    pub fn refined_with_origins(&self, cells: &[usize]) -> (Self, Vec<usize>) {
        let mut next = self.mesh.refined(cells);
        let origins = next.parents.clone();
        for (parent, corners) in next.parents.iter_mut().zip(&mut next.corners) {
            for corner in corners {
                *corner = self.place(*parent, *corner);
            }
            *parent = self.parents[*parent];
        }
        (next, origins)
    }

    /// Reference coordinates in the original cell of a point given by those in a new one.
    pub fn place(&self, cell: usize, point: Point) -> Point {
        let [origin, ends @ ..] = &self.corners[cell];
        ends.iter()
            .take(self.mesh.dimension)
            .zip(point)
            .fold(*origin, |sum, (&end, along)| {
                add(sum, scale(sub(end, *origin), along))
            })
    }

    /// Reference coordinates in a new cell of a point given by those in the original
    /// one, which may lie outside of the new cell.
    pub fn place_within(&self, cell: usize, point: Point) -> Point {
        let corners = self.mesh.complete_corners(self.corners[cell]);
        let [a, b, c] = [1, 2, 3].map(|i| sub(corners[i], corners[0]));
        let offset = sub(point, corners[0]);
        let volume = dot(a, cross(b, c));
        let place = [
            dot(offset, cross(b, c)),
            dot(a, cross(offset, c)),
            dot(a, cross(b, offset)),
        ];
        scale(place, 1.0 / volume)
    }

    /// The part of the original cell that a new one fills.
    pub fn share(&self, cell: usize) -> f64 {
        let corners = self.mesh.complete_corners(self.corners[cell]);
        let whole = self.mesh.complete_corners(WHOLE);
        (signed_volume(corners) / signed_volume(whole)).abs()
    }

    /// The new cells in each of the original cells.
    pub fn children(&self, count: usize) -> Vec<Vec<usize>> {
        let mut children = vec![Vec::new(); count];
        for (cell, &parent) in self.parents.iter().enumerate() {
            children[parent].push(cell);
        }
        children
    }
}

/// The reference coordinates of the corners of a cell.
const WHOLE: [Point; 4] = [[0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];

/// An edge that gets a new vertex in its middle.
#[derive(Clone, Copy)]
struct Division {
    /// Longer edges have larger ranks.
    rank: usize,
    vertex: usize,
}

/// A part of an original cell.
#[derive(Clone, Copy)]
struct Part {
    vertices: [usize; 4],
    corners: [Point; 4],
}

impl Mesh {
    /// Divides cells into parts of about half the size.
    ///
    /// Neighbors are divided as well where it is needed for a conforming mesh of good
    /// quality. Cells are always halved at their longest edges, so that repeated refinement does
    /// not produce ever sharper angles. This is proven for triangles and only observed for
    /// tetrahedra. Curved surfaces keep exactly their shape.
    pub fn refined(&self, cells: &[usize]) -> Refinement {
        let classes = self.edge_classes();
        let ranks = self.edge_ranks(&classes);
        // For each class of edges.
        let mut is_divided = vec![false; self.edges.len()];
        for &cell in cells {
            for &edge in self.cell_edges(cell) {
                is_divided[classes[edge]] = true;
            }
        }
        self.complete_divisions(&ranks, &classes, &mut is_divided);

        let mut vertices = self.vertices.clone();
        let mut divisions = HashMap::default();
        for edge in (0..self.edges.len()).filter(|&edge| is_divided[classes[edge]]) {
            let rank = ranks[edge];
            let vertex = vertices.len();
            divisions.insert(self.edges[edge], Division { rank, vertex });
            vertices.push(self.edge_middle(edge));
        }
        let (mut parts, mut parents) = (Vec::new(), Vec::new());
        for cell in 0..self.cells.len() {
            let whole = Part {
                vertices: self.cells[cell],
                corners: WHOLE,
            };
            divide(whole, self.dimension, &divisions, &mut parts);
            parents.resize(parts.len(), cell);
        }
        self.unbend_squeezed(&mut vertices, &classes, &divisions, &parts, &parents);
        self.assemble(vertices, &parts, parents)
    }

    /// The position of each edge in the order of their lengths. It is the same for all
    /// parts of a mesh that repeats itself.
    fn edge_ranks(&self, classes: &[usize]) -> Vec<usize> {
        let length = |edge: usize| {
            let [a, b] = self.edges[edge].map(|vertex| self.vertices[vertex]);
            norm(sub(a, b))
        };
        // Edges of the same class are parallel, so no cell has two of them.
        let mut order: Vec<(f64, usize, usize)> = (0..self.edges.len())
            .map(|edge| (length(classes[edge]), classes[edge], edge))
            .collect();
        order.sort_unstable_by(|a, b| {
            let lengths = a.0.total_cmp(&b.0);
            lengths.then((a.1, a.2).cmp(&(b.1, b.2)))
        });
        let mut ranks = vec![0; order.len()];
        for (rank, (.., edge)) in order.into_iter().enumerate() {
            ranks[edge] = rank;
        }
        ranks
    }

    /// Divides the longest edge of all cells and triangles with divided edges.
    fn complete_divisions(&self, ranks: &[usize], classes: &[usize], is_divided: &mut [bool]) {
        // The edges of cells and their faces, by their numbers in a tetrahedron.
        let groups: &[&[usize]] = match self.dimension {
            1 => return,
            2 => &[&[0, 1, 2]],
            _ => &[
                &[0, 1, 2, 3, 4, 5],
                &[1, 4, 5],
                &[2, 3, 5],
                &[0, 3, 4],
                &[0, 1, 2],
            ],
        };
        let mut is_complete = false;
        while !is_complete {
            is_complete = true;
            for cell in 0..self.cells.len() {
                let edges = self.cell_edges(cell);
                for group in groups {
                    let members = || group.iter().map(|&edge| edges[edge]);
                    if members().any(|edge| is_divided[classes[edge]]) {
                        let longest = members().max_by_key(|&edge| ranks[edge]);
                        let longest = classes[longest.expect("every group has edges")];
                        is_complete &= is_divided[longest];
                        is_divided[longest] = true;
                    }
                }
            }
        }
    }

    /// Moves new vertices from curved to straight edges where new cells would have
    /// almost no volume, which is rare.
    fn unbend_squeezed(
        &self,
        vertices: &mut [Point],
        classes: &[usize],
        divisions: &HashMap<[usize; 2], Division>,
        parts: &[Part],
        parents: &[usize],
    ) {
        if !self.is_curved() {
            return;
        }
        let mut members: HashMap<usize, Vec<usize>> = HashMap::default();
        for (edge, &class) in classes.iter().enumerate() {
            if divisions.contains_key(&self.edges[edge]) {
                members.entry(class).or_default().push(edge);
            }
        }
        loop {
            let mut is_changed = false;
            for (part, &parent) in parts.iter().zip(parents) {
                let volume = |points: [Point; 4]| signed_volume(points);
                let whole = self.cell_points(parent);
                let mut points = part.vertices.map(|v| vertex(vertices, v));
                for unused in self.dimension + 1..4 {
                    points[unused] = add(points[0], sub(whole[unused], whole[0]));
                }
                let reference = self.complete_corners(part.corners);
                let expected = 6.0 * volume(reference) * volume(whole);
                if volume(points) >= LOWEST_VOLUME * expected {
                    continue;
                }
                let own = self.cell_edges(parent).iter();
                for &edge in own
                    .filter_map(|&edge| members.get(&classes[edge]))
                    .flatten()
                {
                    let ends = self.edges[edge];
                    if let Some(division) = divisions.get(&ends) {
                        let [a, b] = ends.map(|vertex| self.vertices[vertex]);
                        let middle = scale(add(a, b), 0.5);
                        is_changed |= vertices[division.vertex] != middle;
                        vertices[division.vertex] = middle;
                    }
                }
            }
            if !is_changed {
                break;
            }
        }
    }

    /// Adds corners at a distance of one to those in reference coordinates to form tetrahedra.
    fn complete_corners(&self, mut corners: [Point; 4]) -> [Point; 4] {
        for axis in self.dimension..3 {
            corners[axis + 1] = corners[0];
            corners[axis + 1][axis] += 1.0;
        }
        corners
    }

    /// Builds the new mesh with the domains, boundaries and curves of this one.
    fn assemble(&self, vertices: Vec<Point>, parts: &[Part], parents: Vec<usize>) -> Refinement {
        let cells = || parts.iter().map(|part| part.vertices);
        // All facets are assigned later.
        let names = self.boundary_names.clone();
        let classify = |_: &[usize]| Some(0);
        let mut mesh = match self.dimension {
            1 => {
                let cells = cells().map(|[a, b, ..]| [a, b]).collect();
                Mesh::new(vertices, cells, names, classify)
            }
            2 => {
                let cells = cells().map(|[a, b, c, _]| [a, b, c]).collect();
                Mesh::in_space(self.axes, vertices, cells, names, classify)
            }
            _ => Mesh::new(vertices, cells().collect(), names, classify),
        };
        mesh.domain_names.clone_from(&self.domain_names);
        mesh.domains = parents.iter().map(|&parent| self.domains[parent]).collect();

        let mut children = vec![0..0; self.cells.len()];
        for (child, &parent) in parents.iter().enumerate() {
            let range = &mut children[parent];
            if range.start == range.end {
                *range = child..child;
            }
            range.end = child + 1;
        }
        mesh.boundary_facets.clear();
        for original in &self.boundary_facets {
            for child in children[original.cell].clone() {
                let corners = &parts[child].corners;
                for facet in 0..=self.dimension {
                    let is_inside = facet_vertices(self.dimension, facet).iter().all(|&corner| {
                        barycentric(self.dimension, corners[corner])[original.facet] == 0.0
                    });
                    if is_inside {
                        mesh.boundary_facets.push(BoundaryFacet {
                            cell: child,
                            facet,
                            boundary: original.boundary,
                        });
                    }
                }
            }
        }
        if self.is_curved() {
            mesh.bends = self.inherited_bends(&mesh, parts, &parents);
        }
        mesh.connect_like(self);
        mesh.has_layers = self.has_layers;
        let corners = parts.iter().map(|part| part.corners).collect();
        Refinement {
            mesh,
            parents,
            corners,
        }
    }

    /// The bends of the edges of new cells that follow the shape of the original ones.
    fn inherited_bends(&self, mesh: &Mesh, parts: &[Part], parents: &[usize]) -> Vec<Point> {
        let mut bends = vec![[0.0; 3]; mesh.edges.len()];
        for (child, (part, &parent)) in parts.iter().zip(parents).enumerate() {
            let Some(shape) = self.cell_bends(parent) else {
                continue;
            };
            let original = EDGE_VERTICES
                .into_iter()
                .zip(shape)
                .take(edge_count(self.dimension));
            for (&edge, [a, b]) in mesh.cell_edges(child).iter().zip(EDGE_VERTICES) {
                // The shape is quadratic, so second differences along the edge suffice.
                let [p, q] = [a, b].map(|corner| barycentric(self.dimension, part.corners[corner]));
                let along: [f64; 4] = std::array::from_fn(|i| q[i] - p[i]);
                bends[edge] = original.clone().fold([0.0; 3], |sum, ([i, j], bend)| {
                    add(sum, scale(bend, -along[i] * along[j]))
                });
            }
        }
        bends
    }
}

/// The position of a vertex, or zero for the unused ones of a cell.
fn vertex(vertices: &[Point], index: usize) -> Point {
    if index == NONE {
        [0.0; 3]
    } else {
        vertices[index]
    }
}

/// The barycentric coordinates of a point in reference coordinates. Those of the
/// corners used here are multiples of 1/8, so they are exact.
fn barycentric(dimension: usize, point: Point) -> [f64; 4] {
    let rest = 1.0 - point[..dimension].iter().sum::<f64>();
    [rest, point[0], point[1], point[2]]
}

/// Halves a cell at its longest divided edge until none is left.
///
/// The parts of a face depend only on the order of its own edges, so they are the
/// same for both cells at a face.
fn divide(
    part: Part,
    dimension: usize,
    divisions: &HashMap<[usize; 2], Division>,
    parts: &mut Vec<Part>,
) {
    let longest = EDGE_VERTICES
        .into_iter()
        .take(edge_count(dimension))
        .filter_map(|[a, b]| {
            let (first, second) = (part.vertices[a], part.vertices[b]);
            let ends = [first.min(second), first.max(second)];
            Some((*divisions.get(&ends)?, [a, b]))
        })
        .max_by_key(|(division, _)| division.rank);
    let Some((division, ends)) = longest else {
        parts.push(part);
        return;
    };
    let middle = scale(add(part.corners[ends[0]], part.corners[ends[1]]), 0.5);
    for end in ends {
        let mut half = part;
        half.vertices[end] = division.vertex;
        half.corners[end] = middle;
        divide(half, dimension, divisions, parts);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{box_mesh, interval_mesh, quality, rectangle_mesh};

    fn total(mesh: &Mesh) -> f64 {
        let cells = 0..mesh.cell_count();
        cells.map(|cell| mesh.cell_measure(cell)).sum()
    }

    fn check(original: &Mesh, refined: &Mesh) {
        assert!((total(refined) / total(original) - 1.0).abs() < 1e-12);
        for (id, name) in original.boundary_names().iter().enumerate() {
            let id = crate::BoundaryId(id);
            let [old, new] = [original, refined].map(|mesh| mesh.boundary_measure(id));
            assert!((new / old - 1.0).abs() < 1e-12, "{name}: {new} {old}");
        }
        // Without gaps, all facets without a neighbor are on a boundary.
        let dimension = refined.dimension();
        let count = (0..refined.cell_count())
            .flat_map(|cell| (0..=dimension).map(move |facet| (cell, facet)))
            .filter(|&(cell, facet)| refined.neighbor(cell, facet).is_none())
            .count();
        let is_outer = |f: &&BoundaryFacet| refined.neighbor(f.cell, f.facet).is_none();
        assert_eq!(
            count,
            refined.boundary_facets().iter().filter(is_outer).count()
        );
    }

    /// Refines the cell at the origin again and again.
    fn towards_corner(mut mesh: Mesh, steps: usize) -> Mesh {
        for _ in 0..steps {
            let is_first = |&cell: &usize| {
                let vertices = mesh.cell_vertices(cell).iter();
                let mut points = vertices.map(|&vertex| mesh.vertices()[vertex]);
                points.any(|point| point == [0.0; 3])
            };
            let cells: Vec<usize> = (0..mesh.cell_count()).filter(is_first).collect();
            let refined = mesh.refined(&cells).mesh;
            check(&mesh, &refined);
            mesh = refined;
        }
        mesh
    }

    #[test]
    fn refinement_is_local_and_keeps_the_quality() {
        let line = towards_corner(interval_mesh(0.0, 1.0, 4), 10);
        assert_eq!(line.cell_count(), 14);

        let planar = towards_corner(rectangle_mesh([0.0; 2], [1.0; 2], [4, 4]), 12);
        assert!(
            planar.cell_count() < 32 + 12 * 30,
            "{}",
            planar.cell_count()
        );

        let mesh = box_mesh([1.0, 0.9, 0.8], [2, 2, 2]);
        let lowest = |mesh: &Mesh| {
            let cells = 0..mesh.cell_count();
            let qualities = cells.map(|cell| quality(mesh.cell_points(cell)));
            qualities.fold(f64::INFINITY, f64::min)
        };
        let before = lowest(&mesh);
        let mesh = towards_corner(mesh, 8);
        assert!(lowest(&mesh) > 0.3 * before, "{} {before}", lowest(&mesh));
        assert!(mesh.cell_count() < 20_000, "{}", mesh.cell_count());
    }

    #[test]
    fn surfaces_in_space_are_refined() {
        let solid = box_mesh([1.0, 0.9, 0.8], [2, 1, 2]);
        let sides = ["x_max", "y_min"].map(|name| solid.boundary(name).unwrap());
        let surface = solid.surface(&sides);
        let refined = surface.refined(&[0, 5]).mesh;
        assert!(refined.is_surface() && refined.cell_count() > surface.cell_count());
        check(&surface, &refined);
    }

    #[test]
    fn periodic_meshes_stay_periodic() {
        let mut mesh = box_mesh([1.0, 0.9, 0.8], [2, 1, 2]);
        let pairs = ["x", "y", "z"]
            .map(|axis| ["min", "max"].map(|end| mesh.boundary(&format!("{axis}_{end}")).unwrap()));
        mesh.connect(&pairs);
        let mesh = towards_corner(mesh, 6);
        assert!(pairs.iter().all(|&pair| mesh.is_connected(pair)));
        for (edge, &class) in mesh.edge_classes().iter().enumerate() {
            // Copies are parallel and have the same direction.
            let [own, other] = [edge, class].map(|edge| {
                let [a, b] = mesh.edges()[edge].map(|vertex| mesh.vertices()[vertex]);
                sub(b, a)
            });
            assert!(norm(sub(own, other)) < 1e-12);
        }
    }

    #[test]
    fn repeated_refinements_refer_to_the_original_mesh() {
        let mesh = box_mesh([1.0, 2.0, 3.0], [1, 1, 1]);
        let mut refinement = Refinement::none(&mesh);
        for _ in 0..4 {
            refinement = refinement.refined(&[0, 5]);
        }
        let children = refinement.children(mesh.cell_count());
        for (parent, cells) in children.iter().enumerate() {
            let sum: f64 = cells.iter().map(|&cell| refinement.share(cell)).sum();
            assert!((sum - 1.0).abs() < 1e-12);
            let original = Refinement::none(&mesh);
            for &cell in cells {
                let center = [0.25; 3];
                let place = refinement.place(cell, center);
                let back = refinement.place_within(cell, place);
                assert!(norm(sub(back, center)) < 1e-12);
                // Both meshes have this point at the same position.
                let [new, old] = [
                    refinement.mesh.cell_points(cell),
                    original.mesh.cell_points(parent),
                ];
                let position = |points: [Point; 4], place: Point| {
                    (0..3).fold(points[0], |sum, i| {
                        add(sum, scale(sub(points[i + 1], points[0]), place[i]))
                    })
                };
                let difference = sub(position(new, center), position(old, place));
                assert!(norm(difference) < 1e-12);
            }
        }
    }

    #[test]
    fn parts_know_their_place() {
        let mesh = box_mesh([1.0, 2.0, 3.0], [1, 1, 1]);
        let refinement = mesh.refined(&[2]);
        for (cell, &parent) in refinement.parents.iter().enumerate() {
            let [origin, ends @ ..] = mesh.cell_points(parent);
            let points = refinement.mesh.cell_points(cell);
            for (corner, point) in refinement.corners[cell].iter().zip(points) {
                let expected = ends.iter().zip(corner).fold(origin, |sum, (&end, &x)| {
                    add(sum, scale(sub(end, origin), x))
                });
                assert!(norm(sub(expected, point)) < 1e-12);
            }
        }
    }
}
