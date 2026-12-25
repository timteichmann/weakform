//! Fill-reducing elimination orders.

use weakform_kernels::{map, thread_count};

use crate::CsrMatrix;
use crate::separator::{SEPARATOR, WeightedGraph};

/// Neighbors of each unknown in the symmetrized pattern, without itself.
pub(crate) struct Graph {
    starts: Vec<usize>,
    neighbors: Vec<u32>,
}

impl Graph {
    pub fn new(matrix: &CsrMatrix) -> Self {
        let size = matrix.size();
        // Entries without an opposite one, which are rare.
        let rows = size.div_ceil(4 * thread_count()).max(1);
        let single = map(size.div_ceil(rows), |index| {
            let mut single: Vec<(u32, u32)> = Vec::new();
            for row in index * rows..((index + 1) * rows).min(size) {
                let columns = matrix.row(row).0.iter();
                let is_single = |column: &&u32| {
                    let other = matrix.row(**column as usize).0;
                    other.binary_search(&(row as u32)).is_err()
                };
                single.extend(columns.filter(is_single).map(|&c| (c, row as u32)));
            }
            single
        });
        let mut extra: Vec<Vec<u32>> = vec![Vec::new(); size];
        for (column, row) in single.into_iter().flatten() {
            extra[column as usize].push(row);
        }
        let mut starts = vec![0];
        let mut neighbors = Vec::with_capacity(matrix.entry_count());
        for (row, extra) in extra.iter().enumerate() {
            let own = matrix.row(row).0.iter().filter(|&&c| c as usize != row);
            neighbors.extend(own.chain(extra));
            starts.push(neighbors.len());
        }
        Graph { starts, neighbors }
    }

    pub fn size(&self) -> usize {
        self.starts.len() - 1
    }

    pub fn neighbors(&self, vertex: usize) -> &[u32] {
        &self.neighbors[self.starts[vertex]..self.starts[vertex + 1]]
    }

    /// The graph of some vertices, which have the numbers given by `places`. Others with
    /// a number must not be neighbors of them.
    fn extract(&self, vertices: &[usize], places: &[u32]) -> Graph {
        let mut starts = Vec::with_capacity(vertices.len() + 1);
        starts.push(0);
        let mut neighbors = Vec::new();
        for &vertex in vertices {
            let places = self.neighbors(vertex).iter().map(|&n| places[n as usize]);
            neighbors.extend(places.filter(|&place| place != u32::MAX));
            starts.push(neighbors.len());
        }
        Graph { starts, neighbors }
    }

    /// Merges unknowns with the same neighbors, such as the components at a mesh node.
    ///
    /// Returns the smaller graph and the members of each of its vertices.
    fn compress(&self) -> (Graph, Vec<Vec<usize>>) {
        let size = self.size();
        // Indistinguishable unknowns have equal closed neighborhoods.
        let hash = |vertex: usize| {
            let mix = |x: u64| {
                let x = (x ^ (x >> 31)).wrapping_mul(0x9E37_79B9_7F4A_7C15);
                x ^ (x >> 29)
            };
            self.neighbors(vertex)
                .iter()
                .fold(mix(vertex as u64 + 1), |sum, &n| {
                    sum.wrapping_add(mix(u64::from(n) + 1))
                })
        };
        let hashes: Vec<u64> = (0..size).map(hash).collect();
        let mut group = vec![usize::MAX; size];
        let mut members: Vec<Vec<usize>> = Vec::new();
        let mut marks = vec![usize::MAX; size];
        for vertex in 0..size {
            if group[vertex] != usize::MAX {
                continue;
            }
            let index = members.len();
            group[vertex] = index;
            members.push(vec![vertex]);
            marks[vertex] = vertex;
            for &n in self.neighbors(vertex) {
                marks[n as usize] = vertex;
            }
            for &other in self.neighbors(vertex) {
                let other = other as usize;
                if group[other] == usize::MAX
                    && hashes[other] == hashes[vertex]
                    && self.neighbors(other).len() == self.neighbors(vertex).len()
                    && self
                        .neighbors(other)
                        .iter()
                        .all(|&n| marks[n as usize] == vertex)
                {
                    group[other] = index;
                    members[index].push(other);
                }
            }
        }
        let mut starts = vec![0];
        let mut neighbors = Vec::new();
        let mut seen = vec![usize::MAX; members.len()];
        for (index, list) in members.iter().enumerate() {
            seen[index] = index;
            for &n in self.neighbors(list[0]) {
                let other = group[n as usize];
                if std::mem::replace(&mut seen[other], index) != index {
                    neighbors.push(other as u32);
                }
            }
            starts.push(neighbors.len());
        }
        (Graph { starts, neighbors }, members)
    }
}

/// Parts with at most this many vertices are not divided further. Their neighbors fit into
/// the bits of a number.
const LEAF_SIZE: usize = 128;

/// Parts above this size are divided further by several threads at once.
const PARALLEL_SIZE: usize = 500;

/// Orders unknowns by nested dissection.
///
/// Separators are eliminated after the parts that they separate. Unknowns for
/// which `last` is set come after the others of the same part.
pub(crate) fn nested_dissection(graph: &Graph, last: &[bool]) -> Vec<usize> {
    let (compressed, members) = graph.compress();
    let labels = Labels {
        is_late: members
            .iter()
            .map(|members| members.iter().any(|&m| last[m]))
            .collect(),
        weights: members.iter().map(|members| members.len() as u32).collect(),
    };
    let vertices = (0..compressed.size() as u32).collect();
    order_part(&compressed, vertices, &labels)
        .into_iter()
        .flat_map(|v| members[v as usize].iter().copied())
        .collect()
}

/// Properties of the vertices of the whole graph.
struct Labels {
    is_late: Vec<bool>,
    /// Number of unknowns.
    weights: Vec<u32>,
}

/// Orders a part of a graph. `vertices` are the original numbers of its vertices.
fn order_part(graph: &Graph, vertices: Vec<u32>, labels: &Labels) -> Vec<u32> {
    if vertices.len() <= LEAF_SIZE {
        return order_leaf(graph, &vertices, labels);
    }
    let mut dissection = Dissection {
        graph,
        level: vec![u32::MAX; vertices.len()],
    };
    let weights = vertices.iter().map(|&v| labels.weights[v as usize]);
    let (separator, parts) = dissection.split(weights.collect());
    let original = |part: &[usize]| part.iter().map(|&v| vertices[v]).collect::<Vec<u32>>();
    let mut places = dissection.level;
    places.fill(u32::MAX);
    for part in &parts {
        for (place, &vertex) in part.iter().enumerate() {
            places[vertex] = place as u32;
        }
    }
    let order = |index: usize| {
        let part = &parts[index];
        order_part(&graph.extract(part, &places), original(part), labels)
    };
    let mut orders = if vertices.len() > PARALLEL_SIZE {
        map(parts.len(), order)
    } else {
        (0..parts.len()).map(order).collect()
    };
    let is_late = |v: &u32| labels.is_late[*v as usize];
    let (late, early): (Vec<u32>, Vec<u32>) = original(&separator).into_iter().partition(is_late);
    orders.push(early);
    orders.push(late);
    orders.concat()
}

/// Orders a small graph such that vertices with few neighbors are eliminated first.
fn order_leaf(graph: &Graph, vertices: &[u32], labels: &Labels) -> Vec<u32> {
    let size = vertices.len();
    // One bit for each neighbor.
    let mut neighbors: Vec<u128> = (0..size)
        .map(|v| graph.neighbors(v).iter().fold(0, |bits, &n| bits | 1 << n))
        .collect();
    let cost = |v: usize, mut bits: u128| {
        let mut weight = 0;
        while bits != 0 {
            weight += labels.weights[vertices[bits.trailing_zeros() as usize] as usize];
            bits &= bits - 1;
        }
        (labels.is_late[vertices[v] as usize], weight)
    };
    let mut costs: Vec<(bool, u32)> = (0..size).map(|v| cost(v, neighbors[v])).collect();
    let mut remaining: Vec<usize> = (0..size).collect();
    let mut order = Vec::with_capacity(size);
    while !remaining.is_empty() {
        let next = (0..remaining.len()).min_by_key(|&place| costs[remaining[place]]);
        let vertex = remaining.remove(next.expect("some are left"));
        order.push(vertices[vertex]);
        let own = std::mem::take(&mut neighbors[vertex]);
        let mut others = own;
        while others != 0 {
            let other = others.trailing_zeros() as usize;
            others &= others - 1;
            neighbors[other] = (neighbors[other] | own) & !(1 << vertex) & !(1 << other);
            costs[other] = cost(other, neighbors[other]);
        }
    }
    order
}

struct Dissection<'a> {
    graph: &'a Graph,
    /// Distance of each vertex from the start of the last search.
    level: Vec<u32>,
}

impl Dissection<'_> {
    /// Visits the component of `start` breadth first and records distances.
    fn search(&mut self, start: usize) -> Vec<usize> {
        self.level[start] = 0;
        let mut order = vec![start];
        let mut next = 0;
        while next < order.len() {
            let vertex = order[next];
            next += 1;
            for &n in self.graph.neighbors(vertex) {
                let n = n as usize;
                if self.level[n] == u32::MAX {
                    self.level[n] = self.level[vertex] + 1;
                    order.push(n);
                }
            }
        }
        order
    }

    /// Finds a separator and the independent parts that remain without it.
    fn split(&mut self, weights: Vec<u32>) -> (Vec<usize>, Vec<Vec<usize>>) {
        let size = self.graph.size();
        let order = self.search(0);
        if order.len() < size {
            // The part is not connected, so no separator is needed.
            let mut parts = vec![order];
            for v in 0..size {
                if self.level[v] == u32::MAX {
                    parts.push(self.search(v));
                }
            }
            // Tiny parts are kept together to limit the number of parts.
            let (small, mut large): (Vec<_>, Vec<_>) =
                parts.into_iter().partition(|part| part.len() <= LEAF_SIZE);
            let mut group = Vec::new();
            for part in small {
                // Groups within the leaf size are never divided again.
                if group.len() + part.len() > LEAF_SIZE {
                    large.push(std::mem::take(&mut group));
                }
                group.extend(part);
            }
            if !group.is_empty() {
                large.push(group);
            }
            return (Vec::new(), large);
        }
        let graph = WeightedGraph {
            starts: self.graph.starts.clone(),
            neighbors: self.graph.neighbors.iter().map(|&n| (n, 1)).collect(),
            weights,
        };
        let sides = graph.separate();
        let pick = |side: u8| (0..size).filter(|&v| sides[v] == side).collect::<Vec<_>>();
        let (low, high) = (pick(0), pick(1));
        if low.is_empty() || high.is_empty() {
            // Almost everything is connected to everything else.
            return (order, Vec::new());
        }
        (pick(SEPARATOR), vec![low, high])
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn small_disconnected_pieces_terminate() {
        // Pairs and larger blocks whose sizes add up to slightly more than a leaf.
        for sizes in [vec![20, 40], vec![2; 25], vec![39, 3], vec![1; 41]] {
            let size: usize = sizes.iter().sum();
            let mut starts = vec![0];
            let mut columns: Vec<u32> = Vec::new();
            let mut first = 0;
            for block in sizes {
                for i in first..first + block {
                    // Paths rather than cliques, which would be compressed.
                    let range = i.max(first + 1) - 1..=(i + 1).min(first + block - 1);
                    columns.extend(range.map(|j| j as u32));
                    starts.push(columns.len());
                }
                first += block;
            }
            let graph = Graph::new(&CsrMatrix::from_pattern(starts, columns));
            let mut order = nested_dissection(&graph, &vec![false; size]);
            order.sort_unstable();
            assert!(order.into_iter().eq(0..size));
        }
    }

    #[test]
    fn order_is_a_permutation_even_if_disconnected() {
        // A path of 300 unknowns, 50 isolated ones, and a dense block of 60.
        let size = 410;
        let mut starts = vec![0];
        let mut columns: Vec<u32> = Vec::new();
        for i in 0..size {
            match i {
                0..300 => columns.extend((i.max(1) - 1..=(i + 1).min(299)).map(|j| j as u32)),
                300..350 => columns.push(i as u32),
                _ => columns.extend(350..410),
            }
            starts.push(columns.len());
        }
        let graph = Graph::new(&CsrMatrix::from_pattern(starts, columns));
        let mut order = nested_dissection(&graph, &vec![false; size]);
        order.sort_unstable();
        assert!(order.into_iter().eq(0..size));
    }
}
