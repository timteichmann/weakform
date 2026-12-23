use weakform_mesh::{EDGE_VERTICES, Mesh, Point, facet_vertices};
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
    /// Linear in each cell without continuity between cells.
    DiscontinuousLinear,
    /// Vector field with continuous tangential components, as needed for
    /// electric and magnetic fields; one value per edge.
    Edge,
}

pub(crate) const MAX_NODES: usize = 10;

/// Basis functions at one point: values in row 0, derivatives in rows 1 to 3.
pub(crate) type Table = [[f64; MAX_NODES]; 4];

/// The mesh entities that carry the values of a field.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Carrier {
    Vertices,
    VerticesAndEdges,
    Cells,
    CellVertices,
    Edges,
}

impl Element {
    fn carrier(self) -> Carrier {
        match self {
            Element::Linear => Carrier::Vertices,
            Element::Quadratic => Carrier::VerticesAndEdges,
            Element::Constant => Carrier::Cells,
            Element::DiscontinuousLinear => Carrier::CellVertices,
            Element::Edge => Carrier::Edges,
        }
    }

    /// Whether values are attached to points of the mesh shared between cells.
    pub(crate) fn is_nodal(self) -> bool {
        matches!(self, Element::Linear | Element::Quadratic)
    }

    pub(crate) fn degree(self) -> usize {
        match self {
            Element::Constant => 0,
            Element::Quadratic => 2,
            _ => 1,
        }
    }

    /// Number of nodes in one cell.
    pub(crate) fn local_count(self, dimension: usize) -> usize {
        let (vertices, edges) = (dimension + 1, dimension * (dimension + 1) / 2);
        match self.carrier() {
            Carrier::Vertices | Carrier::CellVertices => vertices,
            Carrier::VerticesAndEdges => vertices + edges,
            Carrier::Cells => 1,
            Carrier::Edges => edges,
        }
    }

    /// Number of nodes in the mesh.
    pub(crate) fn node_count(self, mesh: &Mesh) -> usize {
        match self.carrier() {
            Carrier::Vertices => mesh.vertices().len(),
            Carrier::VerticesAndEdges => mesh.vertices().len() + mesh.edges().len(),
            Carrier::Cells => mesh.cell_count(),
            Carrier::CellVertices => mesh.cell_count() * (mesh.dimension() + 1),
            Carrier::Edges => mesh.edges().len(),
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
            Carrier::CellVertices => cell * vertices + local,
            Carrier::Edges => mesh.cell_edges(cell)[local],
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
            Carrier::Cells | Carrier::CellVertices => Vec::new(),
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
        match self.carrier() {
            Carrier::Vertices => mesh.vertices()[node],
            Carrier::VerticesAndEdges => match node.checked_sub(mesh.vertices().len()) {
                None => mesh.vertices()[node],
                Some(edge) => mesh.edge_middle(edge),
            },
            Carrier::Cells => average(mesh.cell_vertices(node)),
            Carrier::CellVertices => {
                mesh.vertices()[mesh.cell_vertices(node / corners)[node % corners]]
            }
            Carrier::Edges => mesh.edge_middle(node),
        }
    }
}

/// Values of the linear and quadratic basis at one point of a cell.
#[derive(Clone)]
pub(crate) struct Tables {
    pub linear: Table,
    pub quadratic: Table,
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
        Tables { linear, quadratic }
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
    ) -> [f64; MAX_NODES] {
        let row = match part {
            Part::Value | Part::Rate => 0,
            Part::Derivative(axis) | Part::DerivativeRate(axis) => axis + 1,
        };
        match element {
            Element::Linear | Element::DiscontinuousLinear => self.linear[row],
            Element::Quadratic => self.quadratic[row],
            Element::Constant => {
                let mut values = [0.0; MAX_NODES];
                values[0] = if row == 0 { 1.0 } else { 0.0 };
                values
            }
            Element::Edge => {
                let mut values = [0.0; MAX_NODES];
                let dimension = vertices.len() - 1;
                let edges = dimension * (dimension + 1) / 2;
                let (l, along) = (&self.linear[row], &self.linear[component + 1]);
                for (e, [a, b]) in EDGE_VERTICES.into_iter().take(edges).enumerate() {
                    // Both cells at an edge must agree on its direction.
                    let sign = if vertices[a] < vertices[b] { 1.0 } else { -1.0 };
                    values[e] = sign * (l[a] * along[b] - l[b] * along[a]);
                }
                values
            }
        }
    }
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
    fn edge_functions_have_unit_circulation() {
        // On edge k only function k has a tangential component, with integral 1.
        let vertices = [0, 1, 2, 3];
        let corners = reference_nodes(3);
        for (k, [a, b]) in EDGE_VERTICES.into_iter().enumerate() {
            let (a, b) = (a.min(b), a.max(b));
            let tables = Tables::reference(3, corners[4 + k]);
            let mut circulation = [0.0; MAX_NODES];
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
