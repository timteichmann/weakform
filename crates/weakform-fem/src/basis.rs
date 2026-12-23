use weakform_mesh::{EDGE_VERTICES, Point};

/// Polynomial order of the Lagrange basis of a field.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Order {
    /// One node per vertex.
    Linear,
    /// One node per vertex and edge.
    Quadratic,
}

pub(crate) const MAX_NODES: usize = 10;

/// Basis functions at one point: values in row 0, derivatives in rows 1 to 3.
pub(crate) type Table = [[f64; MAX_NODES]; 4];

impl Order {
    pub(crate) fn node_count(self) -> usize {
        match self {
            Order::Linear => 4,
            Order::Quadratic => 10,
        }
    }

    pub(crate) fn degree(self) -> usize {
        match self {
            Order::Linear => 1,
            Order::Quadratic => 2,
        }
    }

    /// Evaluates the basis at a point of the reference tetrahedron.
    /// Nodes are the vertices followed by the edges as in [`EDGE_VERTICES`].
    pub(crate) fn tabulate(self, [x, y, z]: Point) -> Table {
        // Barycentric coordinates and their gradients.
        let l = [1.0 - x - y - z, x, y, z];
        let dl = [
            [-1.0, -1.0, -1.0],
            [1.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.0, 0.0, 1.0],
        ];
        let mut table = [[0.0; MAX_NODES]; 4];
        for v in 0..4 {
            match self {
                Order::Linear => {
                    table[0][v] = l[v];
                    for d in 0..3 {
                        table[d + 1][v] = dl[v][d];
                    }
                }
                Order::Quadratic => {
                    table[0][v] = l[v] * (2.0 * l[v] - 1.0);
                    for d in 0..3 {
                        table[d + 1][v] = (4.0 * l[v] - 1.0) * dl[v][d];
                    }
                }
            }
        }
        if self == Order::Quadratic {
            for (e, [a, b]) in EDGE_VERTICES.into_iter().enumerate() {
                table[0][4 + e] = 4.0 * l[a] * l[b];
                for d in 0..3 {
                    table[d + 1][4 + e] = 4.0 * (l[a] * dl[b][d] + l[b] * dl[a][d]);
                }
            }
        }
        table
    }
}

/// Reference coordinates of the vertices followed by the edge midpoints.
pub(crate) fn reference_nodes() -> [Point; MAX_NODES] {
    let vertices = [
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
        [0.0, 0.0, 1.0],
    ];
    let mut nodes = [[0.0; 3]; MAX_NODES];
    nodes[..4].copy_from_slice(&vertices);
    for (e, [a, b]) in EDGE_VERTICES.into_iter().enumerate() {
        nodes[4 + e] = [0, 1, 2].map(|d| (vertices[a][d] + vertices[b][d]) / 2.0);
    }
    nodes
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn basis_is_nodal() {
        for order in [Order::Linear, Order::Quadratic] {
            let count = order.node_count();
            for (n, node) in reference_nodes().into_iter().take(count).enumerate() {
                let table = order.tabulate(node);
                for (i, value) in table[0][..count].iter().enumerate() {
                    let expected = if i == n { 1.0 } else { 0.0 };
                    assert!((value - expected).abs() < 1e-14);
                }
            }
        }
    }
}
