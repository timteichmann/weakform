//! Fill-reducing elimination orders.

use weakform_kernels::map;

use crate::CsrMatrix;

/// Neighbors of each unknown in the symmetrized pattern, without itself.
pub(crate) struct Graph {
    starts: Vec<usize>,
    neighbors: Vec<u32>,
}

impl Graph {
    pub fn new(matrix: &CsrMatrix) -> Self {
        let size = matrix.size();
        let mut extra: Vec<Vec<u32>> = vec![Vec::new(); size];
        for row in 0..size {
            for &column in matrix.row(row).0 {
                let other = matrix.row(column as usize).0;
                if other.binary_search(&(row as u32)).is_err() {
                    extra[column as usize].push(row as u32);
                }
            }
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

/// Parts with at most this many vertices are not divided further.
const LEAF_SIZE: usize = 40;

/// Parts above this size are divided further by several threads at once.
const PARALLEL_SIZE: usize = 2000;

/// Orders unknowns by nested dissection with separators from levels of equal distance.
///
/// Separators are eliminated after the parts that they separate. Unknowns for
/// which `last` is set come after the others of the same part.
pub(crate) fn nested_dissection(graph: &Graph, last: &[bool]) -> Vec<usize> {
    let (compressed, members) = graph.compress();
    let is_late: Vec<bool> = members
        .iter()
        .map(|members| members.iter().any(|&m| last[m]))
        .collect();
    let vertices = (0..compressed.size() as u32).collect();
    order_part(&compressed, vertices, &is_late)
        .into_iter()
        .flat_map(|v| members[v as usize].iter().copied())
        .collect()
}

/// Orders a part of a graph. `vertices` are the original numbers of its vertices.
fn order_part(graph: &Graph, vertices: Vec<u32>, is_late: &[bool]) -> Vec<u32> {
    let late_last = |part: Vec<u32>| {
        let (late, mut early): (Vec<u32>, Vec<u32>) =
            part.into_iter().partition(|&v| is_late[v as usize]);
        early.extend(late);
        early
    };
    if vertices.len() <= LEAF_SIZE {
        return late_last(vertices);
    }
    let mut dissection = Dissection {
        graph,
        level: vec![u32::MAX; vertices.len()],
    };
    let (separator, parts) = dissection.split();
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
        if part.len() <= LEAF_SIZE {
            return late_last(original(part));
        }
        order_part(&graph.extract(part, &places), original(part), is_late)
    };
    let mut orders = if vertices.len() > PARALLEL_SIZE {
        map(parts.len(), order)
    } else {
        (0..parts.len()).map(order).collect()
    };
    orders.push(late_last(original(&separator)));
    orders.concat()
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

    fn reset(&mut self, vertices: &[usize]) {
        vertices.iter().for_each(|&v| self.level[v] = u32::MAX);
    }

    /// Finds a separator and the independent parts that remain without it.
    fn split(&mut self) -> (Vec<usize>, Vec<Vec<usize>>) {
        let size = self.graph.size();
        let mut order = self.search(0);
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
        // Starting from an end of the graph gives many thin levels.
        for _ in 0..3 {
            let far = order[order.len() - 1];
            let depth = self.level[far];
            self.reset(&order);
            order = self.search(far);
            if self.level[order[order.len() - 1]] <= depth {
                break;
            }
        }
        let depth = self.level[order[order.len() - 1]] as usize;
        if depth < 2 {
            // Almost everything is connected to everything else.
            return (order, Vec::new());
        }
        let mut counts = vec![0usize; depth + 1];
        for &v in &order {
            counts[self.level[v] as usize] += 1;
        }
        // The thinnest level that leaves a fair share on both sides, or else the
        // most balanced one. Cutting off small pieces would take many steps.
        let mut before = 0;
        let mut best = (true, f64::INFINITY, depth / 2);
        for (level, &count) in counts.iter().enumerate() {
            let after = order.len() - before - count;
            if level > 0 && level < depth {
                let share = before.min(after) as f64 / order.len() as f64;
                let unfair = share < 0.2;
                let cost = if unfair {
                    -share
                } else {
                    count as f64 * (1.5 - share)
                };
                if (unfair, cost) < (best.0, best.1) {
                    best = (unfair, cost, level);
                }
            }
            before += count;
        }
        let middle = best.2 as u32;
        let (mut separator, mut low, mut high) = (Vec::new(), Vec::new(), Vec::new());
        for &v in &order {
            match self.level[v].cmp(&middle) {
                std::cmp::Ordering::Less => low.push(v),
                std::cmp::Ordering::Greater => high.push(v),
                std::cmp::Ordering::Equal => {
                    // Vertices without a neighbor beyond need not be in the separator.
                    let mut others = self.graph.neighbors(v).iter();
                    if others.any(|&n| self.level[n as usize] > middle) {
                        separator.push(v);
                    } else {
                        low.push(v);
                    }
                }
            }
        }
        (separator, vec![low, high])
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
