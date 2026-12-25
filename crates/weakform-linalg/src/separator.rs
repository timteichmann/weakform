//! Small sets of vertices that divide a graph into two parts of similar size.
//!
//! The graph is made coarser step by step by merging neighbors. A separator of the
//! coarsest graph is easy to find, and is improved on the way back to the original one.
//! Improvements move single vertices out of the separator, also if it grows at first.

use std::cmp::Reverse;
use std::collections::BinaryHeap;

/// Graphs are not made coarser below this number of vertices.
const COARSEST: usize = 100;
/// Steps have to reduce the number of vertices at least to this fraction.
const LEAST_REDUCTION: f64 = 0.95;
/// Number of places from which a separator of the coarsest graph is looked for.
const STARTS: usize = 4;
/// Largest fraction of the weight in one of the parts.
const LARGEST_PART: f64 = 0.6;
/// Most rounds of improvements for each graph.
const ROUNDS: usize = 3;
/// Number of moves without success after which a round ends.
const PATIENCE: usize = 30;

/// The separator itself, after the two parts 0 and 1.
pub(crate) const SEPARATOR: u8 = 2;

/// A graph whose vertices and edges stand for several others.
pub(crate) struct WeightedGraph {
    pub starts: Vec<usize>,
    /// Neighbors with the weight of the edge.
    pub neighbors: Vec<(u32, u32)>,
    pub weights: Vec<u32>,
}

impl WeightedGraph {
    fn size(&self) -> usize {
        self.weights.len()
    }

    fn neighbors(&self, vertex: usize) -> &[(u32, u32)] {
        &self.neighbors[self.starts[vertex]..self.starts[vertex + 1]]
    }

    fn total(&self) -> u64 {
        self.weights.iter().map(|&weight| u64::from(weight)).sum()
    }

    /// Finds a separator. The result has the part of each vertex.
    pub fn separate(&self) -> Vec<u8> {
        let total = self.total();
        let limit = (LARGEST_PART * total as f64) as u64;
        let mut coarser: Vec<(WeightedGraph, Vec<u32>)> = Vec::new();
        loop {
            let finest = coarser.last().map_or(self, |(graph, _)| graph);
            if finest.size() <= COARSEST {
                break;
            }
            let largest = (total as f64 * 1.5 / COARSEST as f64) as u32;
            let next = finest.coarsen(largest.max(1));
            if next.0.size() as f64 > LEAST_REDUCTION * finest.size() as f64 {
                break;
            }
            coarser.push(next);
        }
        let coarsest = coarser.last().map_or(self, |(graph, _)| graph);
        let mut parts = coarsest.first_separator(limit);
        while let Some((_, groups)) = coarser.pop() {
            let graph = coarser.last().map_or(self, |(graph, _)| graph);
            parts = groups.iter().map(|&group| parts[group as usize]).collect();
            graph.improve(&mut parts, limit);
        }
        parts
    }

    /// Merges pairs of vertices with strong edges. Also returns the new number of each vertex.
    fn coarsen(&self, largest: u32) -> (WeightedGraph, Vec<u32>) {
        const NONE: u32 = u32::MAX;
        let size = self.size();
        let mut groups = vec![NONE; size];
        let mut members: Vec<[u32; 2]> = Vec::new();
        // Starting with vertices of few neighbors leaves fewer of them alone.
        let mut order: Vec<u32> = (0..size as u32).collect();
        let mut random = Random::default();
        for index in (1..size).rev() {
            order.swap(index, random.below(index + 1));
        }
        order.sort_by_key(|&vertex| self.neighbors(vertex as usize).len().min(8));
        for vertex in order {
            let own = vertex as usize;
            if groups[own] != NONE {
                continue;
            }
            let room = largest.saturating_sub(self.weights[own]);
            let free = self.neighbors(own).iter().filter(|(other, _)| {
                groups[*other as usize] == NONE && self.weights[*other as usize] <= room
            });
            // Light partners keep the weights similar.
            let best =
                free.max_by_key(|(other, edge)| (*edge, Reverse(self.weights[*other as usize])));
            let partner = best.map_or(vertex, |&(other, _)| other);
            groups[own] = members.len() as u32;
            groups[partner as usize] = members.len() as u32;
            members.push([vertex, partner]);
        }
        let mut starts = vec![0];
        let mut neighbors: Vec<(u32, u32)> = Vec::with_capacity(self.neighbors.len() / 2);
        let mut weights = Vec::with_capacity(members.len());
        let mut places = vec![usize::MAX; members.len()];
        for (index, &[first, second]) in members.iter().enumerate() {
            let start = neighbors.len();
            let mut weight = self.weights[first as usize];
            let mut collect = |vertex: u32| {
                for &(other, edge) in self.neighbors(vertex as usize) {
                    let other = groups[other as usize];
                    if other as usize == index {
                        continue;
                    }
                    let place = &mut places[other as usize];
                    if *place != usize::MAX && *place >= start {
                        neighbors[*place].1 += edge;
                    } else {
                        *place = neighbors.len();
                        neighbors.push((other, edge));
                    }
                }
            };
            collect(first);
            if second != first {
                collect(second);
                weight += self.weights[second as usize];
            }
            weights.push(weight);
            starts.push(neighbors.len());
        }
        let graph = WeightedGraph {
            starts,
            neighbors,
            weights,
        };
        (graph, groups)
    }

    /// Lets parts grow from several vertices and returns the best separator.
    fn first_separator(&self, limit: u64) -> Vec<u8> {
        let size = self.size();
        let half = self.total() / 2;
        let mut random = Random::default();
        let mut best: Option<(Quality, Vec<u8>)> = None;
        for _ in 0..STARTS.min(size) {
            let mut parts = vec![1u8; size];
            let mut queue = vec![random.below(size)];
            let mut grown = 0;
            let mut next = 0;
            let mut is_queued = vec![false; size];
            is_queued[queue[0]] = true;
            while grown < half && next < queue.len() {
                let vertex = queue[next];
                next += 1;
                parts[vertex] = 0;
                grown += u64::from(self.weights[vertex]);
                for &(other, _) in self.neighbors(vertex) {
                    if !std::mem::replace(&mut is_queued[other as usize], true) {
                        queue.push(other as usize);
                    }
                }
            }
            // The neighbors of the grown part separate it from the others.
            for &vertex in &queue[next..] {
                parts[vertex] = SEPARATOR;
            }
            let quality = self.improve(&mut parts, limit);
            if best.as_ref().is_none_or(|(least, _)| quality < *least) {
                best = Some((quality, parts));
            }
        }
        best.map_or_else(Vec::new, |(_, parts)| parts)
    }

    /// Makes a separator smaller by moving vertices from it to the parts, which moves their
    /// neighbors from the other part to the separator.
    fn improve(&self, parts: &mut [u8], limit: u64) -> Quality {
        let mut sizes = [0u64; 3];
        for (&part, &weight) in parts.iter().zip(&self.weights) {
            sizes[usize::from(part)] += u64::from(weight);
        }
        let mut best = Quality::new(&sizes, limit);
        // Weight of the neighbors in each part, for the vertices of the separator.
        let mut beside = vec![[0i64; 2]; self.size()];
        let mut is_locked = vec![false; self.size()];
        for _ in 0..ROUNDS {
            let before = best;
            let mut heaps = [BinaryHeap::new(), BinaryHeap::new()];
            let count = |vertex: usize, parts: &[u8]| {
                let mut sums = [0i64; 2];
                for &(other, _) in self.neighbors(vertex) {
                    if let Some(sum) = sums.get_mut(usize::from(parts[other as usize])) {
                        *sum += i64::from(self.weights[other as usize]);
                    }
                }
                sums
            };
            let gain = |vertex: usize, to: usize, beside: &[[i64; 2]]| {
                i64::from(self.weights[vertex]) - beside[vertex][1 - to]
            };
            let separator = (0..self.size()).filter(|&vertex| parts[vertex] == SEPARATOR);
            for vertex in separator {
                beside[vertex] = count(vertex, parts);
                for (to, heap) in heaps.iter_mut().enumerate() {
                    heap.push((gain(vertex, to, &beside), vertex as u32));
                }
            }
            // Vertices with the part that they came from.
            let mut changes: Vec<(u32, u8)> = Vec::new();
            let mut best_count = 0;
            let mut locked: Vec<u32> = Vec::new();
            let mut idle = 0;
            while idle < PATIENCE {
                // Entries of the heaps that are not true any more are dropped.
                for (to, heap) in heaps.iter_mut().enumerate() {
                    while let Some(&(value, vertex)) = heap.peek() {
                        let vertex = vertex as usize;
                        let is_true = parts[vertex] == SEPARATOR
                            && !is_locked[vertex]
                            && value == gain(vertex, to, &beside);
                        if is_true {
                            break;
                        }
                        heap.pop();
                    }
                }
                let fits = |to: usize| {
                    let &(value, vertex) = heaps[to].peek()?;
                    let size = sizes[to] + u64::from(self.weights[vertex as usize]);
                    let is_lighter = sizes[to] < sizes[1 - to];
                    (size <= limit || is_lighter).then_some((value, is_lighter))
                };
                let to = match [fits(0), fits(1)] {
                    [None, None] => break,
                    [Some(_), None] => 0,
                    [None, Some(_)] => 1,
                    [Some(first), Some(second)] => usize::from(second > first),
                };
                let (_, vertex) = heaps[to].pop().expect("it has been looked at");
                let own = vertex as usize;
                let weight = self.weights[own];
                parts[own] = to as u8;
                is_locked[own] = true;
                locked.push(vertex);
                changes.push((vertex, SEPARATOR));
                sizes[2] -= u64::from(weight);
                sizes[to] += u64::from(weight);
                for &(other, _) in self.neighbors(own) {
                    let other = other as usize;
                    if parts[other] == SEPARATOR {
                        beside[other][to] += i64::from(weight);
                        heaps[1 - to].push((gain(other, 1 - to, &beside), other as u32));
                    } else if usize::from(parts[other]) == 1 - to {
                        let moved = self.weights[other];
                        parts[other] = SEPARATOR;
                        changes.push((other as u32, (1 - to) as u8));
                        sizes[1 - to] -= u64::from(moved);
                        sizes[2] += u64::from(moved);
                        beside[other] = count(other, parts);
                        for (to, heap) in heaps.iter_mut().enumerate() {
                            heap.push((gain(other, to, &beside), other as u32));
                        }
                        for &(next, _) in self.neighbors(other) {
                            let next = next as usize;
                            if parts[next] == SEPARATOR && next != other {
                                beside[next][1 - to] -= i64::from(moved);
                                heaps[to].push((gain(next, to, &beside), next as u32));
                            }
                        }
                    }
                }
                let quality = Quality::new(&sizes, limit);
                if quality < best {
                    best = quality;
                    best_count = changes.len();
                    idle = 0;
                } else {
                    idle += 1;
                }
            }
            for &(vertex, part) in changes[best_count..].iter().rev() {
                let weight = u64::from(self.weights[vertex as usize]);
                sizes[usize::from(parts[vertex as usize])] -= weight;
                sizes[usize::from(part)] += weight;
                parts[vertex as usize] = part;
            }
            for vertex in locked {
                is_locked[vertex as usize] = false;
            }
            if best >= before {
                break;
            }
        }
        best
    }
}

/// How bad a separator is: how far the larger part is above its limit, the weight of the
/// separator, and the difference between the parts.
#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
struct Quality(u64, u64, u64);

impl Quality {
    fn new(sizes: &[u64; 3], limit: u64) -> Self {
        let largest = sizes[0].max(sizes[1]);
        let excess = largest.saturating_sub(limit);
        Quality(excess, sizes[2], sizes[0].abs_diff(sizes[1]))
    }
}

/// Numbers without a pattern, which are the same each time.
struct Random(u64);

impl Default for Random {
    fn default() -> Self {
        Random(0x9E37_79B9_7F4A_7C15)
    }
}

impl Random {
    fn below(&mut self, limit: usize) -> usize {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        (self.0 % limit as u64) as usize
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_grid_is_divided_along_its_short_side() {
        let (width, height) = (90_usize, 20_usize);
        let mut starts = vec![0];
        let mut neighbors = Vec::new();
        for i in 0..width * height {
            let (row, column) = (i / width, i % width);
            let mut push = |exists: bool, other: usize| {
                if exists {
                    neighbors.push((other as u32, 1));
                }
            };
            push(row > 0, i.wrapping_sub(width));
            push(column > 0, i.wrapping_sub(1));
            push(column + 1 < width, i + 1);
            push(row + 1 < height, i + width);
            starts.push(neighbors.len());
        }
        let graph = WeightedGraph {
            starts,
            neighbors,
            weights: vec![1; width * height],
        };
        let parts = graph.separate();
        let count = |part: u8| parts.iter().filter(|&&other| other == part).count();
        assert!(count(SEPARATOR) <= height, "{}", count(SEPARATOR));
        assert!(count(0).max(count(1)) <= width * height * 6 / 10);
        for (vertex, &part) in parts.iter().enumerate() {
            for &(other, _) in graph.neighbors(vertex) {
                let other = parts[other as usize];
                assert!(part == other || part == SEPARATOR || other == SEPARATOR);
            }
        }
    }
}
