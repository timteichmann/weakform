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
}

/// Largest number of basis functions of the continuous elements in a cell.
pub(crate) const MAX_NODES: usize = 10;
/// Largest number of basis functions of any element in a cell.
pub(crate) const MAX_FUNCTIONS: usize = 20;

/// Basis functions at one point: values in row 0, derivatives in rows 1 to 3.
pub(crate) type Table = [[f64; MAX_NODES]; 4];

/// The mesh entities that carry the values of a field.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Carrier {
    Vertices,
    VerticesAndEdges,
    Cells,
    /// The mesh as a whole.
    Mesh,
    CellVertices,
    CellPoints,
    CellFacets,
    Edges,
    EdgesAndFaces,
}

impl Element {
    fn carrier(self) -> Carrier {
        match self {
            Element::Linear => Carrier::Vertices,
            Element::Quadratic => Carrier::VerticesAndEdges,
            Element::Constant => Carrier::Cells,
            Element::Uniform => Carrier::Mesh,
            Element::Facet => Carrier::CellFacets,
            Element::DiscontinuousLinear | Element::CornerSamples => Carrier::CellVertices,
            Element::Samples => Carrier::CellPoints,
            Element::Edge => Carrier::Edges,
            Element::QuadraticEdge => Carrier::EdgesAndFaces,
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
    pub(crate) fn is_edge(self) -> bool {
        matches!(self, Element::Edge | Element::QuadraticEdge)
    }

    pub(crate) fn degree(self) -> usize {
        match self {
            Element::Constant | Element::Uniform | Element::Facet => 0,
            Element::Quadratic | Element::QuadraticEdge => 2,
            _ => 1,
        }
    }

    /// Number of nodes in one cell.
    pub(crate) fn local_count(self, dimension: usize) -> usize {
        let (vertices, edges) = (dimension + 1, dimension * (dimension + 1) / 2);
        match self.carrier() {
            Carrier::Vertices | Carrier::CellVertices | Carrier::CellFacets => vertices,
            Carrier::VerticesAndEdges => vertices + edges,
            Carrier::Cells | Carrier::Mesh => 1,
            Carrier::CellPoints => sample_count(dimension),
            Carrier::Edges => edges,
            Carrier::EdgesAndFaces => 2 * (edges + face_count(dimension)),
        }
    }

    /// Number of nodes in the mesh.
    pub(crate) fn node_count(self, mesh: &Mesh) -> usize {
        match self.carrier() {
            Carrier::Vertices => mesh.vertices().len(),
            Carrier::VerticesAndEdges => mesh.vertices().len() + mesh.edges().len(),
            Carrier::Cells => mesh.cell_count(),
            Carrier::CellPoints => mesh.cell_count() * sample_count(mesh.dimension()),
            Carrier::Mesh => 1,
            Carrier::CellVertices | Carrier::CellFacets => {
                mesh.cell_count() * (mesh.dimension() + 1)
            }
            Carrier::Edges => mesh.edges().len(),
            Carrier::EdgesAndFaces => 2 * (mesh.edges().len() + mesh.triangle_count()),
        }
    }

    /// Index of a node of a cell in the mesh.
    pub(crate) fn node(self, mesh: &Mesh, cell: usize, local: usize) -> usize {
        let vertices = mesh.dimension() + 1;
        match self.carrier() {
            Carrier::VerticesAndEdges if local >= vertices => {
                mesh.vertices().len() + mesh.cell_edges(cell)[local - vertices]
            }
            Carrier::Vertices | Carrier::VerticesAndEdges => mesh.cell_vertices(cell)[local],
            Carrier::Cells => cell,
            Carrier::Mesh => 0,
            Carrier::CellVertices | Carrier::CellFacets => cell * vertices + local,
            Carrier::CellPoints => cell * sample_count(mesh.dimension()) + local,
            Carrier::Edges => mesh.cell_edges(cell)[local],
            // First all edges, then all edges again, then pairs for the triangles.
            Carrier::EdgesAndFaces => {
                let edges = mesh.cell_edges(cell);
                match local.checked_sub(2 * edges.len()) {
                    Some(rest) => {
                        let triangle = mesh.cell_triangles(cell)[rest / 2];
                        2 * (mesh.edges().len() + triangle) + rest % 2
                    }
                    None if local < edges.len() => edges[local],
                    None => mesh.edges().len() + edges[local - edges.len()],
                }
            }
        }
    }

    /// Tells apart nodes that can have the same position.
    pub(crate) fn node_kind(self, mesh: &Mesh, node: usize) -> usize {
        match self.carrier() {
            Carrier::EdgesAndFaces => {
                let edges = mesh.edges().len();
                match node.checked_sub(2 * edges) {
                    Some(rest) => 2 + rest % 2,
                    None => node / edges,
                }
            }
            _ => 0,
        }
    }

    /// Nodes of a cell on one of its facets: the corners, then the edges between
    /// them in the order of [`EDGE_VERTICES`].
    pub(crate) fn facet_nodes(self, dimension: usize, facet: usize) -> Vec<usize> {
        let corners = facet_vertices(dimension, facet);
        let sides = EDGE_VERTICES.iter().take(dimension * (dimension - 1) / 2);
        let edges = sides.map(|side| {
            let ends = side.map(|corner| corners[corner]);
            let joins = |edge: &[usize; 2]| ends.iter().all(|end| edge.contains(end));
            let edge = EDGE_VERTICES.iter().position(joins);
            edge.expect("two corners are joined by an edge")
        });
        match self.carrier() {
            Carrier::Vertices => corners.to_vec(),
            Carrier::VerticesAndEdges => corners
                .iter()
                .copied()
                .chain(edges.map(|e| e + dimension + 1))
                .collect(),
            Carrier::Edges => edges.collect(),
            Carrier::EdgesAndFaces => {
                let count = dimension * (dimension + 1) / 2;
                let mut nodes: Vec<usize> = edges.collect();
                nodes.extend(nodes.clone().iter().map(|edge| edge + count));
                if dimension == 3 {
                    nodes.extend([0, 1].map(|k| 2 * (count + facet) + k));
                }
                nodes
            }
            Carrier::CellFacets => vec![facet],
            Carrier::Cells | Carrier::Mesh | Carrier::CellVertices | Carrier::CellPoints => {
                Vec::new()
            }
        }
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
        match self.carrier() {
            Carrier::CellPoints => unreachable!("see above"),
            Carrier::Vertices => mesh.vertices()[node],
            Carrier::VerticesAndEdges => match node.checked_sub(mesh.vertices().len()) {
                None => mesh.vertices()[node],
                Some(edge) => mesh.edge_middle(edge),
            },
            Carrier::Cells => average(mesh.cell_vertices(node)),
            // No place is better than any other.
            Carrier::Mesh => mesh.vertices()[0],
            Carrier::CellVertices => {
                mesh.vertices()[mesh.cell_vertices(node / corners)[node % corners]]
            }
            Carrier::CellFacets => {
                let vertices = mesh.cell_vertices(node / corners);
                let own = facet_vertices(mesh.dimension(), node % corners);
                let own: Vec<usize> = own.iter().map(|&corner| vertices[corner]).collect();
                average(&own)
            }
            Carrier::Edges => mesh.edge_middle(node),
            Carrier::EdgesAndFaces => {
                let edges = mesh.edges().len();
                match node.checked_sub(2 * edges) {
                    None => mesh.edge_middle(node % edges),
                    Some(rest) => average(&mesh.triangle_vertices(rest / 2)),
                }
            }
        }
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
            Element::Edge | Element::QuadraticEdge => {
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
                        values[2 * (edges + face) + k] = match row {
                            0 => l[a] * edge(l),
                            _ => l[a] * edge(position) + position[a] * edge(l),
                        };
                    }
                }
                values
            }
        }
    }
}

fn extended(values: &[f64; MAX_NODES]) -> [f64; MAX_FUNCTIONS] {
    let mut result = [0.0; MAX_FUNCTIONS];
    result[..MAX_NODES].copy_from_slice(values);
    result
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
    fn edge_functions_of_second_order_represent_linear_fields() {
        // A least-squares fit must be exact, and the functions independent.
        for dimension in [2, 3] {
            let count = Element::QuadraticEdge.local_count(dimension);
            let vertices = [7, 2, 9, 4];
            let vertices = &vertices[..=dimension];
            let points = crate::quadrature::simplex(dimension, 4);
            for target in 0..dimension * (dimension + 1) {
                let field = |component: usize, position: Point| -> f64 {
                    if target / (dimension + 1) != component {
                        return 0.0;
                    }
                    match target % (dimension + 1) {
                        0 => 1.0,
                        axis => position[axis - 1],
                    }
                };
                let mut normal = vec![vec![0.0; count + 1]; count];
                for (position, weight) in &points {
                    let tables = Tables::reference(dimension, *position);
                    for component in 0..dimension {
                        let element = Element::QuadraticEdge;
                        let values = tables.functions(element, component, Part::Value, vertices);
                        for i in 0..count {
                            for j in 0..count {
                                normal[i][j] += weight * values[i] * values[j];
                            }
                            normal[i][count] += weight * values[i] * field(component, *position);
                        }
                    }
                }
                for k in 0..count {
                    let pivot = normal[k][k];
                    assert!(pivot > 1e-8, "function {k} depends on others");
                    for i in (0..count).filter(|&i| i != k) {
                        let factor = normal[i][k] / pivot;
                        for j in k..=count {
                            normal[i][j] -= factor * normal[k][j];
                        }
                    }
                }
                let factors: Vec<f64> = (0..count)
                    .map(|k| normal[k][count] / normal[k][k])
                    .collect();
                for (position, _) in &points {
                    let tables = Tables::reference(dimension, *position);
                    for component in 0..dimension {
                        let element = Element::QuadraticEdge;
                        let values = tables.functions(element, component, Part::Value, vertices);
                        let sum: f64 = values.iter().zip(&factors).map(|(a, b)| a * b).sum();
                        assert!((sum - field(component, *position)).abs() < 1e-10);
                    }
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
