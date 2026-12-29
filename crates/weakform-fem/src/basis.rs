use crate::samples::{Samples, sample_count, shares};
use weakform_mesh::{EDGE_VERTICES, FACE_VERTICES, Mesh, Point, facet_vertices};
use weakform_symbolic::Part;

/// Shape functions used to represent a field.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Element {
    /// Continuous and linear in each cell; one value per vertex.
    Linear,
    /// Continuous and quadratic in each cell; one value per vertex and edge.
    Quadratic,
    /// One value per cell.
    Constant,
    /// A single value for the whole mesh.
    Uniform,
    /// One value on each side of each cell, and none inside. For fields that only exist on
    /// boundaries, see [`crate::Problem::restrict_to_boundaries`].
    Facet,
    /// Linear in each cell without continuity between cells.
    DiscontinuousLinear,
    /// Values at the points where the terms with the field are integrated. For what a material
    /// remembers: a law holds at each point on its own, so that the values stay in its range.
    /// Anywhere else, they are weighted means of those closest to the corners.
    Samples,
    /// The same with only one point near each corner, as usual for plastic strains. A problem
    /// has either these or [`Element::Samples`].
    CornerSamples,
    /// Vector field with continuous tangential components, as needed for
    /// electric and magnetic fields; one value per edge.
    Edge,
    /// Like [`Element::Edge`], but complete up to linear functions; two values per
    /// edge and per triangle. The error of the field and of its curl falls with
    /// the square of the cell size. The functions are hierarchical.
    QuadraticEdge,
    /// The next order: complete up to quadratic functions, with three values per edge, six per
    /// triangle and three per tetrahedron. The first functions are those of
    /// [`Element::QuadraticEdge`]. For waves, whose phase it keeps over long distances.
    CubicEdge,
}

/// Largest number of basis functions of the continuous elements in a cell.
pub(crate) const MAX_NODES: usize = 10;
/// Largest number of basis functions of any element in a cell.
pub(crate) const MAX_FUNCTIONS: usize = 45;

/// Basis functions at one point: values in row 0, derivatives in rows 1 to 3.
pub(crate) type Table = [[f64; MAX_NODES]; 4];

/// How many values of a field each entity of the mesh carries.
///
/// Those of a cell and of the mesh have the same order: all vertices, then all edges as often as
/// they carry values, then the triangles and the cells with all their values in a row.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
struct Layout {
    vertices: usize,
    edges: usize,
    triangles: usize,
    cells: usize,
    /// The mesh as a whole.
    mesh: usize,
}

impl Element {
    fn layout(self, dimension: usize) -> Layout {
        let none = Layout::default();
        match self {
            Element::Linear => Layout {
                vertices: 1,
                ..none
            },
            Element::Quadratic => Layout {
                vertices: 1,
                edges: 1,
                ..none
            },
            Element::Constant => Layout { cells: 1, ..none },
            Element::Uniform => Layout { mesh: 1, ..none },
            Element::Facet | Element::DiscontinuousLinear | Element::CornerSamples => Layout {
                cells: dimension + 1,
                ..none
            },
            Element::Samples => Layout {
                cells: sample_count(dimension),
                ..none
            },
            Element::Edge => Layout { edges: 1, ..none },
            Element::QuadraticEdge => Layout {
                edges: 2,
                triangles: 2,
                ..none
            },
            Element::CubicEdge => Layout {
                edges: 3,
                triangles: 6,
                cells: if dimension == 3 { 3 } else { 0 },
                ..none
            },
        }
    }

    /// The number of values on each edge and on each triangle of an element for vectors.
    pub(crate) fn edge_values(self) -> [usize; 2] {
        let layout = self.layout(3);
        [layout.edges, layout.triangles]
    }

    /// The node of a value on a triangle of the mesh.
    pub(crate) fn triangle_node(self, mesh: &Mesh, triangle: usize, index: usize) -> usize {
        let layout = self.layout(mesh.dimension());
        let before = layout.vertices * mesh.vertices().len() + layout.edges * mesh.edges().len();
        before + layout.triangles * triangle + index
    }

    /// Nodes on edges whose functions are gradients, each with that of the first function of the
    /// same edge or triangle, which is none.
    pub(crate) fn gradients(self, mesh: &Mesh) -> Vec<[usize; 2]> {
        let edges = mesh.edges().len();
        match self {
            Element::QuadraticEdge | Element::CubicEdge => {
                let [count, _] = self.edge_values();
                let on_edges = (1..count).flat_map(|k| (0..edges).map(move |e| [k * edges + e, e]));
                let triangles = match self {
                    Element::CubicEdge => mesh.triangle_count(),
                    _ => 0,
                };
                let node = |triangle, index| self.triangle_node(mesh, triangle, index);
                let on_triangles = (0..triangles).map(|t| [node(t, 2), node(t, 0)]);
                on_edges.chain(on_triangles).collect()
            }
            _ => Vec::new(),
        }
    }

    /// Whether values are attached to points of the mesh shared between cells.
    pub(crate) fn is_nodal(self) -> bool {
        matches!(self, Element::Linear | Element::Quadratic)
    }

    /// Whether all values belong to the inside of single cells.
    pub(crate) fn is_cellwise(self) -> bool {
        matches!(self, Element::Constant | Element::DiscontinuousLinear) || self.is_sampled()
    }

    /// Whether values belong to the points of integration.
    pub(crate) fn is_sampled(self) -> bool {
        matches!(self, Element::Samples | Element::CornerSamples)
    }

    /// Whether there is a single value for the whole mesh.
    pub(crate) fn is_uniform(self) -> bool {
        self == Element::Uniform
    }

    /// Whether the element represents vectors, whose values belong to edges.
    pub fn is_edge(self) -> bool {
        matches!(
            self,
            Element::Edge | Element::QuadraticEdge | Element::CubicEdge
        )
    }

    pub(crate) fn degree(self) -> usize {
        match self {
            Element::Constant | Element::Uniform | Element::Facet => 0,
            Element::Quadratic | Element::QuadraticEdge => 2,
            Element::CubicEdge => 3,
            _ => 1,
        }
    }

    /// Number of nodes in one cell.
    pub(crate) fn local_count(self, dimension: usize) -> usize {
        let layout = self.layout(dimension);
        layout.vertices * (dimension + 1)
            + layout.edges * edge_count(dimension)
            + layout.triangles * face_count(dimension)
            + layout.cells
            + layout.mesh
    }

    /// Number of nodes in the mesh.
    pub(crate) fn node_count(self, mesh: &Mesh) -> usize {
        let layout = self.layout(mesh.dimension());
        let mut count = layout.vertices * mesh.vertices().len()
            + layout.cells * mesh.cell_count()
            + layout.mesh;
        if layout.edges > 0 {
            count += layout.edges * mesh.edges().len();
        }
        if layout.triangles > 0 {
            count += layout.triangles * mesh.triangle_count();
        }
        count
    }

    /// Index of a node of a cell in the mesh.
    pub(crate) fn node(self, mesh: &Mesh, cell: usize, local: usize) -> usize {
        let dimension = mesh.dimension();
        let layout = self.layout(dimension);
        let (mut local, mut first) = (local, 0);
        if layout.vertices > 0 {
            if local <= dimension {
                return mesh.cell_vertices(cell)[local];
            }
            local -= dimension + 1;
            first += mesh.vertices().len();
        }
        if layout.edges > 0 {
            let edges = edge_count(dimension);
            if local < layout.edges * edges {
                let edge = mesh.cell_edges(cell)[local % edges];
                return first + local / edges * mesh.edges().len() + edge;
            }
            local -= layout.edges * edges;
            first += layout.edges * mesh.edges().len();
        }
        if layout.triangles > 0 {
            let count = layout.triangles;
            if local < count * face_count(dimension) {
                let triangle = mesh.cell_triangles(cell)[local / count];
                return first + count * triangle + local % count;
            }
            local -= count * face_count(dimension);
            first += count * mesh.triangle_count();
        }
        // The only value for the whole mesh comes last.
        first + layout.cells * cell + local
    }

    /// Tells apart nodes that can have the same position.
    pub(crate) fn node_kind(self, mesh: &Mesh, node: usize) -> usize {
        let layout = self.layout(mesh.dimension());
        let Some(rest) = node.checked_sub(layout.vertices * mesh.vertices().len()) else {
            return 0;
        };
        if layout.edges == 0 {
            return 0;
        }
        let edges = mesh.edges().len();
        match rest.checked_sub(layout.edges * edges) {
            None => rest / edges,
            Some(rest) if rest < layout.triangles * mesh.triangle_count() => {
                layout.edges + rest % layout.triangles
            }
            Some(rest) => {
                let rest = rest - layout.triangles * mesh.triangle_count();
                layout.edges + layout.triangles + rest % layout.cells
            }
        }
    }

    /// Nodes of a cell on one of its facets: the corners, then the edges between
    /// them in the order of [`EDGE_VERTICES`].
    pub(crate) fn facet_nodes(self, dimension: usize, facet: usize) -> Vec<usize> {
        if self == Element::Facet {
            return vec![facet];
        }
        let layout = self.layout(dimension);
        let corners = facet_vertices(dimension, facet);
        let mut nodes = Vec::new();
        let mut first = 0;
        if layout.vertices > 0 {
            nodes.extend(corners);
            first += dimension + 1;
        }
        let sides = EDGE_VERTICES.iter().take(edge_count(dimension - 1));
        let edges = sides.map(|side| {
            let ends = side.map(|corner| corners[corner]);
            let joins = |edge: &[usize; 2]| ends.iter().all(|end| edge.contains(end));
            let edge = EDGE_VERTICES.iter().position(joins);
            edge.expect("two corners are joined by an edge")
        });
        let edges: Vec<usize> = edges.collect();
        for _ in 0..layout.edges {
            nodes.extend(edges.iter().map(|edge| first + edge));
            first += edge_count(dimension);
        }
        if dimension == 3 {
            nodes.extend((0..layout.triangles).map(|k| first + layout.triangles * facet + k));
        }
        nodes
    }

    /// Position that represents a node.
    pub(crate) fn node_position(self, mesh: &Mesh, node: usize) -> Point {
        let average = |vertices: &[usize]| -> Point {
            std::array::from_fn(|i| {
                let sum: f64 = vertices.iter().map(|&v| mesh.vertices()[v][i]).sum();
                sum / vertices.len() as f64
            })
        };
        let corners = mesh.dimension() + 1;
        if self.is_sampled() {
            let points = Samples::of(self, mesh.dimension()).points();
            let vertices = mesh.cell_vertices(node / points.len());
            let shares = shares(mesh.dimension(), points[node % points.len()]);
            return std::array::from_fn(|i| {
                let parts = vertices.iter().zip(shares);
                parts.map(|(&v, share)| share * mesh.vertices()[v][i]).sum()
            });
        }
        match self {
            // No place is better than any other.
            Element::Uniform => return mesh.vertices()[0],
            Element::DiscontinuousLinear => {
                return mesh.vertices()[mesh.cell_vertices(node / corners)[node % corners]];
            }
            Element::Facet => {
                let vertices = mesh.cell_vertices(node / corners);
                let own = facet_vertices(mesh.dimension(), node % corners);
                let own: Vec<usize> = own.iter().map(|&corner| vertices[corner]).collect();
                return average(&own);
            }
            _ => {}
        }
        let layout = self.layout(mesh.dimension());
        let mut rest = node;
        if layout.vertices > 0 {
            match rest.checked_sub(mesh.vertices().len()) {
                None => return mesh.vertices()[rest],
                Some(others) => rest = others,
            }
        }
        if layout.edges > 0 {
            let edges = mesh.edges().len();
            match rest.checked_sub(layout.edges * edges) {
                None => return mesh.edge_middle(rest % edges),
                Some(others) => rest = others,
            }
        }
        if layout.triangles > 0 {
            match rest.checked_sub(layout.triangles * mesh.triangle_count()) {
                None => return average(&mesh.triangle_vertices(rest / layout.triangles)),
                Some(others) => rest = others,
            }
        }
        average(mesh.cell_vertices(rest / layout.cells))
    }
}

/// Values of the linear and quadratic basis at one point of a cell.
#[derive(Clone)]
pub(crate) struct Tables {
    pub linear: Table,
    pub quadratic: Table,
    /// The facet of the cell on which the point lies, if that matters.
    pub facet: Option<usize>,
    /// The value of [`Element::Samples`] that belongs to this point.
    pub sample: Option<usize>,
}

impl Tables {
    /// Evaluates the basis at a point of the reference simplex.
    ///
    /// Nodes are the vertices followed by the edges as in [`EDGE_VERTICES`].
    pub fn reference(dimension: usize, position: Point) -> Self {
        // Barycentric coordinates and their gradients.
        let mut linear: Table = [[0.0; MAX_NODES]; 4];
        linear[0][0] = 1.0 - position[..dimension].iter().sum::<f64>();
        for d in 0..dimension {
            linear[0][d + 1] = position[d];
            linear[d + 1][0] = -1.0;
            linear[d + 1][d + 1] = 1.0;
        }
        let vertices = dimension + 1;
        let mut quadratic: Table = [[0.0; MAX_NODES]; 4];
        let l = linear[0];
        for v in 0..vertices {
            quadratic[0][v] = l[v] * (2.0 * l[v] - 1.0);
            for row in 1..4 {
                quadratic[row][v] = (4.0 * l[v] - 1.0) * linear[row][v];
            }
        }
        let edges = dimension * (dimension + 1) / 2;
        for (e, [a, b]) in EDGE_VERTICES.into_iter().take(edges).enumerate() {
            quadratic[0][vertices + e] = 4.0 * l[a] * l[b];
            for row in 1..4 {
                quadratic[row][vertices + e] =
                    4.0 * (l[a] * linear[row][b] + l[b] * linear[row][a]);
            }
        }
        Tables {
            linear,
            quadratic,
            facet: None,
            sample: None,
        }
    }

    /// The functions of elements with values at points: one at its own, and those of the corners
    /// elsewhere.
    pub fn samples(&self, element: Element, dimension: usize) -> [f64; MAX_FUNCTIONS] {
        let mut values = [0.0; MAX_FUNCTIONS];
        if let Some(sample) = self.sample {
            values[sample] = 1.0;
            return values;
        }
        let nearest = Samples::of(element, dimension).nearest.iter();
        for (&sample, share) in nearest.zip(self.linear[0]) {
            values[sample] = share;
        }
        values
    }

    /// The functions that are one on a facet of the cell and zero on the others.
    pub fn on_facet(&self, is_value: bool) -> [f64; MAX_FUNCTIONS] {
        let mut values = [0.0; MAX_FUNCTIONS];
        if let Some(facet) = self.facet.filter(|_| is_value) {
            values[facet] = 1.0;
        }
        values
    }

    /// Values of `part` of one component of all basis functions of an element.
    ///
    /// `vertices` are the mesh vertices of the cell, which orient its edges.
    pub fn functions(
        &self,
        element: Element,
        component: usize,
        part: Part,
        vertices: &[usize],
    ) -> [f64; MAX_FUNCTIONS] {
        let row = match part {
            Part::Value | Part::Rate => 0,
            Part::Derivative(axis) | Part::DerivativeRate(axis) => axis + 1,
            Part::Ahead | Part::AheadRate => unreachable!("only between control volumes"),
        };
        match element {
            Element::Samples | Element::CornerSamples => match row {
                0 => self.samples(element, vertices.len() - 1),
                _ => [0.0; MAX_FUNCTIONS],
            },
            Element::Linear | Element::DiscontinuousLinear => extended(&self.linear[row]),
            Element::Quadratic => extended(&self.quadratic[row]),
            Element::Constant | Element::Uniform => {
                let mut values = [0.0; MAX_FUNCTIONS];
                values[0] = if row == 0 { 1.0 } else { 0.0 };
                values
            }
            Element::Facet => self.on_facet(row == 0),
            Element::Edge | Element::QuadraticEdge | Element::CubicEdge => {
                let mut values = [0.0; MAX_FUNCTIONS];
                let dimension = vertices.len() - 1;
                let edges = dimension * (dimension + 1) / 2;
                let (l, along) = (&self.linear[row], &self.linear[component + 1]);
                for (e, [a, b]) in EDGE_VERTICES.into_iter().take(edges).enumerate() {
                    // Both cells at an edge must agree on its direction.
                    let sign = if vertices[a] < vertices[b] { 1.0 } else { -1.0 };
                    values[e] = sign * (l[a] * along[b] - l[b] * along[a]);
                }
                if element == Element::Edge {
                    return values;
                }
                for (e, [a, b]) in EDGE_VERTICES.into_iter().take(edges).enumerate() {
                    // The gradient of the product of both barycentric coordinates.
                    values[edges + e] = l[a] * along[b] + l[b] * along[a];
                }
                // Products of a barycentric coordinate and the edge function between
                // the other two corners. The third product depends on these.
                let position = &self.linear[0];
                for face in 0..face_count(dimension) {
                    let mut corners = match dimension {
                        2 => [0, 1, 2],
                        _ => FACE_VERTICES[face],
                    };
                    corners.sort_unstable_by_key(|&corner| vertices[corner]);
                    for k in 0..2 {
                        let [a, b, c] = [0, 1, 2].map(|i| corners[(i + k) % 3]);
                        let edge = |l: &[f64; MAX_NODES]| l[b] * along[c] - l[c] * along[b];
                        let [edge_values, face_values] = element.edge_values();
                        values[edge_values * edges + face_values * face + k] = match row {
                            0 => l[a] * edge(l),
                            _ => l[a] * edge(position) + position[a] * edge(l),
                        };
                    }
                }
                if element == Element::CubicEdge {
                    self.add_cubic(&mut values, along, row, vertices);
                }
                values
            }
        }
    }

    /// The functions that [`Element::CubicEdge`] has beyond those of the order below, which are
    /// in place already.
    fn add_cubic(
        &self,
        values: &mut [f64; MAX_FUNCTIONS],
        along: &[f64; MAX_NODES],
        row: usize,
        vertices: &[usize],
    ) {
        let dimension = vertices.len() - 1;
        let edges = edge_count(dimension);
        let (l, change) = (&self.linear[0], &self.linear[row]);
        // The value of a product, or its derivative.
        let product = |[a, da]: [f64; 2], [b, db]: [f64; 2]| match row {
            0 => [a * b, 0.0],
            _ => [a * b, da * b + a * db],
        };
        let result = |[value, derivative]: [f64; 2]| if row == 0 { value } else { derivative };
        let coordinate = |corner: usize| [l[corner], change[corner]];
        let difference = |a: usize, b: usize| [l[a] - l[b], change[a] - change[b]];
        // The function of the edge between two corners.
        let edge = |a: usize, b: usize| [l, change].map(|l| l[a] * along[b] - l[b] * along[a]);
        for (e, mut ends) in EDGE_VERTICES.into_iter().take(edges).enumerate() {
            ends.sort_unstable_by_key(|&corner| vertices[corner]);
            let [a, b] = ends;
            // The gradient of the product of both coordinates and their difference.
            let twice = |x: usize| [2.0 * l[x], 2.0 * change[x]];
            let first = product(twice(a), coordinate(b));
            let square = |x: usize| product(coordinate(x), coordinate(x));
            let slope_a = result(first) - result(square(b));
            let slope_b = result(square(a)) - result(first);
            values[2 * edges + e] = slope_a * along[a] + slope_b * along[b];
        }
        let faces: &[[usize; 3]] = match dimension {
            2 => &[[0, 1, 2]],
            _ => &FACE_VERTICES,
        };
        for (face, &corners) in faces.iter().enumerate() {
            let mut corners = corners;
            corners.sort_unstable_by_key(|&corner| vertices[corner]);
            let turned = |k: usize| [0, 1, 2].map(|i| corners[(i + k) % 3]);
            let first = 3 * edges + 6 * face + 2;
            // The gradient of the product of all three coordinates.
            values[first] = (0..3)
                .map(|k| {
                    let [a, b, c] = turned(k);
                    result(product(coordinate(b), coordinate(c))) * along[a]
                })
                .sum();
            // Three functions like the first would add up to this gradient.
            for k in 0..2 {
                let [a, b, c] = turned(k);
                let factor = product(coordinate(a), difference(b, c));
                values[first + 1 + k] = result(product(factor, edge(b, c)));
            }
            let [a, b, c] = corners;
            let ([to_b, by_b], [to_c, by_c]) = (difference(a, b), difference(a, c));
            let factor = product(coordinate(a), [to_b + to_c, by_b + by_c]);
            values[first + 3] = result(product(factor, edge(b, c)));
        }
        if dimension == 3 {
            // Without tangential components on all faces. Those of three edges with a common
            // corner would add up to zero.
            for k in 0..3 {
                let [a, b, c, d] = [[0, 1, 2, 3], [2, 3, 0, 1], [0, 2, 1, 3]][k];
                let factor = product(coordinate(a), coordinate(b));
                values[3 * edges + 24 + k] = result(product(factor, edge(c, d)));
            }
        }
    }
}

fn extended(values: &[f64; MAX_NODES]) -> [f64; MAX_FUNCTIONS] {
    let mut result = [0.0; MAX_FUNCTIONS];
    result[..MAX_NODES].copy_from_slice(values);
    result
}

/// Number of edges of a cell.
fn edge_count(dimension: usize) -> usize {
    dimension * (dimension + 1) / 2
}

/// Number of triangles of a cell with two or three dimensions.
fn face_count(dimension: usize) -> usize {
    if dimension == 3 { 4 } else { 1 }
}

/// Reference coordinates of the vertices followed by the edge midpoints.
pub(crate) fn reference_nodes(dimension: usize) -> Vec<Point> {
    let mut nodes: Vec<Point> = vec![[0.0; 3]];
    for d in 0..dimension {
        let mut corner = [0.0; 3];
        corner[d] = 1.0;
        nodes.push(corner);
    }
    for [a, b] in EDGE_VERTICES
        .into_iter()
        .take(dimension * (dimension + 1) / 2)
    {
        nodes.push(std::array::from_fn(|i| (nodes[a][i] + nodes[b][i]) / 2.0));
    }
    nodes
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn basis_is_nodal() {
        for dimension in 1..=3 {
            for element in [Element::Linear, Element::Quadratic] {
                let count = element.local_count(dimension);
                let vertices: Vec<usize> = (0..=dimension).collect();
                for (n, node) in reference_nodes(dimension)
                    .into_iter()
                    .take(count)
                    .enumerate()
                {
                    let tables = Tables::reference(dimension, node);
                    let values = tables.functions(element, 0, Part::Value, &vertices);
                    for (i, value) in values[..count].iter().enumerate() {
                        let expected = if i == n { 1.0 } else { 0.0 };
                        assert!((value - expected).abs() < 1e-14);
                    }
                }
            }
        }
    }

    #[test]
    fn edge_functions_represent_polynomials() {
        // A least-squares fit must be exact, and the functions independent.
        let cases = [(Element::QuadraticEdge, 1), (Element::CubicEdge, 2)];
        for (dimension, (element, degree)) in [2, 3].into_iter().flat_map(|d| cases.map(|c| (d, c)))
        {
            let count = element.local_count(dimension);
            let vertices = [7, 2, 9, 4];
            let vertices = &vertices[..=dimension];
            let points = crate::quadrature::simplex(dimension, 6);
            let powers = (0..27).map(|k| [k % 3, k / 3 % 3, k / 9]);
            let powers = powers.filter(|p| {
                p.iter().sum::<i32>() <= degree && p[dimension..].iter().all(|&power| power == 0)
            });
            let targets: Vec<_> = powers
                .flat_map(|p| (0..dimension).map(move |c| (c, p)))
                .collect();
            let exact = |(own, powers): (usize, [i32; 3]), component: usize, x: Point| -> f64 {
                match own == component {
                    true => (0..3).map(|axis| x[axis].powi(powers[axis])).product(),
                    false => 0.0,
                }
            };
            // The matrix, followed by a right side for each field.
            let mut normal = vec![vec![0.0; count + targets.len()]; count];
            for (position, weight) in &points {
                let tables = Tables::reference(dimension, *position);
                for component in 0..dimension {
                    let values = tables.functions(element, component, Part::Value, vertices);
                    for i in 0..count {
                        for j in 0..count {
                            normal[i][j] += weight * values[i] * values[j];
                        }
                        for (k, &target) in targets.iter().enumerate() {
                            let value = exact(target, component, *position);
                            normal[i][count + k] += weight * values[i] * value;
                        }
                    }
                }
            }
            let sizes: Vec<f64> = (0..count).map(|k| normal[k][k]).collect();
            for k in 0..count {
                let pivot = normal[k][k];
                let share = pivot / sizes[k];
                assert!(share > 1e-3, "{element:?}: {share} of function {k} is new");
                let own = normal[k].clone();
                for (_, row) in normal.iter_mut().enumerate().filter(|(i, _)| *i != k) {
                    let factor = row[k] / pivot;
                    row.iter_mut().zip(&own).for_each(|(a, b)| *a -= factor * b);
                }
            }
            for (k, &target) in targets.iter().enumerate() {
                for (position, _) in &points {
                    let tables = Tables::reference(dimension, *position);
                    for component in 0..dimension {
                        let values = tables.functions(element, component, Part::Value, vertices);
                        let parts =
                            (0..count).map(|i| values[i] * normal[i][count + k] / normal[i][i]);
                        let error = parts.sum::<f64>() - exact(target, component, *position);
                        assert!(error.abs() < 1e-9, "{element:?}: {error}");
                    }
                }
            }
        }
    }

    #[test]
    fn cubic_edge_functions_fit_together() {
        let element = Element::CubicEdge;
        // Derivatives agree with differences.
        let vertices = [7, 2, 9, 4];
        for dimension in [2, 3] {
            let vertices = &vertices[..=dimension];
            let place = [0.2, 0.3, 0.1];
            for axis in 0..dimension {
                let at = |step: f64, part: Part, component: usize| {
                    let mut place = place;
                    place[axis] += step;
                    Tables::reference(dimension, place)
                        .functions(element, component, part, vertices)
                };
                for component in 0..dimension {
                    let step = 1e-5;
                    let [a, b] = [step, -step].map(|step| at(step, Part::Value, component));
                    let exact = at(0.0, Part::Derivative(axis), component);
                    for i in 0..element.local_count(dimension) {
                        let difference = (a[i] - b[i]) / (2.0 * step);
                        assert!((difference - exact[i]).abs() < 1e-8, "{i}");
                    }
                }
            }
        }
        // Only the functions of a face have tangential parts there.
        for facet in 0..4 {
            let corners = facet_vertices(3, facet).to_vec();
            let points = reference_nodes(3);
            let shares = [0.5, 0.2, 0.3];
            let place: Point = std::array::from_fn(|axis| {
                (0..3).map(|k| shares[k] * points[corners[k]][axis]).sum()
            });
            let own = element.facet_nodes(3, facet);
            let tables = Tables::reference(3, place);
            let values = [0, 1, 2].map(|c| tables.functions(element, c, Part::Value, &vertices));
            for side in 1..3 {
                for i in (0..45).filter(|i| !own.contains(i)) {
                    let along = (0..3)
                        .map(|c| values[c][i] * (points[corners[side]][c] - points[corners[0]][c]));
                    assert!(along.sum::<f64>().abs() < 1e-14, "{facet}: {i}");
                }
            }
        }
    }

    #[test]
    fn edge_functions_have_unit_circulation() {
        // On edge k only function k has a tangential component, with integral 1.
        let vertices = [0, 1, 2, 3];
        let corners = reference_nodes(3);
        for (k, [a, b]) in EDGE_VERTICES.into_iter().enumerate() {
            let (a, b) = (a.min(b), a.max(b));
            let tables = Tables::reference(3, corners[4 + k]);
            let mut circulation = [0.0; MAX_FUNCTIONS];
            for component in 0..3 {
                let along = corners[b][component] - corners[a][component];
                let values = tables.functions(Element::Edge, component, Part::Value, &vertices);
                for (sum, value) in circulation.iter_mut().zip(values) {
                    *sum += value * along;
                }
            }
            for (i, value) in circulation[..6].iter().enumerate() {
                let expected = if i == k { 1.0 } else { 0.0 };
                assert!((value - expected).abs() < 1e-14, "{k}: {circulation:?}");
            }
        }
    }
}
