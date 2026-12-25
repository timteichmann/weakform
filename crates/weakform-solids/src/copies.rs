//! Boundaries of a solid that are moved copies of others.

use weakform_geometry::hash::{HashMap, HashSet};
use weakform_geometry::vector::{Point, add, distance, norm, scale, sub};
use weakform_geometry::{Frame, Solid};

use crate::curves::closest;
use crate::join::Joiner;
use crate::prepare::{Part, Prepared};

/// A part of the boundary that is a moved copy of another one.
pub struct PartCopy {
    pub original: usize,
    pub copy: usize,
    /// What takes the original to the place of the copy.
    pub shift: Point,
    /// The edges of the copy for those of the original.
    pub edges: HashMap<usize, usize>,
}

/// Two groups of parts of which the second one is a moved copy of the first one.
struct Pair {
    parts: [Vec<usize>; 2],
    shift: Point,
}

/// An edge that is a moved copy of another one, maybe in the opposite direction.
struct Relation {
    edges: [usize; 2],
    is_opposite: bool,
    shift: Point,
}

/// Finds the parts of pairs of boundaries with given names that belong to each other, and
/// makes the edges around them exact copies with the same direction.
///
/// Returns the copies and pairs of edges that are copies of each other. Boundaries that do
/// not match are left out.
pub fn find_copies(
    prepared: Prepared,
    solid: &Solid,
    names: &[[String; 2]],
) -> (Prepared, Vec<PartCopy>, Vec<[usize; 2]>) {
    let mut used: HashSet<usize> = HashSet::default();
    let mut pairs = Vec::new();
    for names in names {
        let parts = names.each_ref().map(|name| {
            let parts = prepared.parts.iter().enumerate();
            let is_named =
                |part: &Part| matches!(part.faces[..], [face] if solid.faces[face].name == *name);
            let parts = parts.filter(|(_, part)| is_named(part));
            parts.map(|(index, _)| index).collect::<Vec<_>>()
        });
        let is_new = !parts.iter().flatten().any(|part| used.contains(part));
        if !is_new || parts[0].is_empty() || parts[0].len() != parts[1].len() {
            continue;
        }
        used.extend(parts.iter().flatten());
        let shift = shift_between(&prepared, &parts);
        pairs.push(Pair { parts, shift });
    }
    if pairs.is_empty() {
        return (prepared, Vec::new(), Vec::new());
    }
    let tolerance = 1e-6 * solid.diagonal();
    let mut prepared = divide_edges(prepared, &pairs, tolerance);
    let (mut copies, mut relations) = (Vec::new(), Vec::new());
    for pair in &pairs {
        if let Some((new, between)) = match_parts(&prepared, pair, tolerance) {
            copies.extend(new);
            relations.extend(between);
        }
    }
    let twins = align(&mut prepared, &relations);
    (prepared, copies, twins)
}

/// The edges around some parts, in order.
fn edges_of(prepared: &Prepared, parts: &[usize]) -> Vec<usize> {
    let loops = parts.iter().flat_map(|&part| &prepared.parts[part].loops);
    let mut edges: Vec<usize> = loops.flatten().map(|edge| edge.edge).collect();
    edges.sort_unstable();
    edges.dedup();
    edges
}

/// The distance by which the second group of parts is moved from the first one.
fn shift_between(prepared: &Prepared, parts: &[Vec<usize>; 2]) -> Point {
    const STEPS: u32 = 128;
    // The center of the edges does not depend on how they are divided.
    let [center, other] = parts.each_ref().map(|parts| {
        let (mut sum, mut total) = ([0.0; 3], 0.0);
        for edge in edges_of(prepared, parts) {
            for i in 0..=STEPS {
                let t = f64::from(i) / f64::from(STEPS);
                let [point, slope, _] = prepared.edges[edge].curve.evaluate(t);
                // The rule of Simpson.
                let is_end = i == 0 || i == STEPS;
                let factor = if is_end {
                    1.0
                } else {
                    f64::from(2 + 2 * (i % 2))
                };
                let weight = factor * norm(slope);
                sum = add(sum, scale(point, weight));
                total += weight;
            }
        }
        scale(sum, 1.0 / total)
    });
    sub(other, center)
}

/// Divides edges where those of the other part have their ends.
fn divide_edges(prepared: Prepared, pairs: &[Pair], tolerance: f64) -> Prepared {
    // An end may have to be passed on to other pairs.
    const MOST_ROUNDS: usize = 10;
    let mut prepared = prepared;
    for _ in 0..MOST_ROUNDS {
        let mut splits: Vec<Vec<(f64, Point)>> = vec![Vec::new(); prepared.edges.len()];
        for Pair { parts, shift } in pairs {
            let sides = parts.each_ref().map(|parts| edges_of(&prepared, parts));
            for (from, sign) in [(0, 1.0), (1, -1.0)] {
                let ends = sides[from].iter().flat_map(|&e| prepared.edges[e].vertices);
                for end in ends.collect::<HashSet<_>>() {
                    let point = add(prepared.vertices[end], scale(*shift, sign));
                    let is_near = |other: Point| distance(other, point) <= 10.0 * tolerance;
                    for &edge in &sides[1 - from] {
                        let known = prepared.edges[edge].vertices.map(|v| prepared.vertices[v]);
                        if known.into_iter().any(is_near)
                            || splits[edge].iter().any(|&(_, other)| is_near(other))
                        {
                            continue;
                        }
                        let (t, gap) = closest(&prepared.edges[edge].curve, point);
                        if gap <= tolerance {
                            splits[edge].push((t, point));
                        }
                    }
                }
            }
        }
        if splits.iter().all(Vec::is_empty) {
            break;
        }
        let mut joiner = Joiner::unconnected(prepared, tolerance);
        let mut place = |(t, point)| (t, joiner.vertex_at(point));
        let splits = splits.into_iter();
        let splits = splits.map(|edge| edge.into_iter().map(&mut place).collect());
        let splits = splits.collect();
        joiner.split_edges(splits);
        prepared = Prepared {
            vertices: joiner.vertices,
            edges: joiner.edges,
            origins: joiner.origins,
            parts: joiner.parts,
        };
    }
    prepared
}

fn match_parts(
    prepared: &Prepared,
    pair: &Pair,
    tolerance: f64,
) -> Option<(Vec<PartCopy>, Vec<Relation>)> {
    let shift = pair.shift;
    let [own, others] = pair.parts.each_ref().map(|parts| edges_of(prepared, parts));
    if own.len() != others.len() {
        return None;
    }
    let mut partners: HashMap<usize, usize> = HashMap::default();
    let mut open = others;
    let mut relations = Vec::new();
    for edge in own {
        let matches = |&other: &usize| compare(prepared, [edge, other], shift, tolerance);
        let (index, is_opposite) =
            (0..open.len()).find_map(|index| Some((index, matches(&open[index])?)))?;
        let other = open.swap_remove(index);
        partners.insert(edge, other);
        relations.push(Relation {
            edges: [edge, other],
            is_opposite,
            shift,
        });
    }
    let copies = pair.parts[0].iter().map(|&original| {
        let own = edges_of(prepared, &[original]);
        let edges: HashMap<usize, usize> = own.iter().map(|edge| (*edge, partners[edge])).collect();
        let mut expected: Vec<usize> = edges.values().copied().collect();
        expected.sort_unstable();
        let mut others = pair.parts[1].iter().copied();
        let copy = others.find(|&other| edges_of(prepared, &[other]) == expected)?;
        Some(PartCopy {
            original,
            copy,
            shift,
            edges,
        })
    });
    Some((copies.collect::<Option<_>>()?, relations))
}

/// Whether the second edge is a moved copy of the first one, in the opposite direction.
fn compare(prepared: &Prepared, edges: [usize; 2], shift: Point, tolerance: f64) -> Option<bool> {
    let [own, other] = edges.map(|edge| &prepared.edges[edge].curve);
    // Ends have been found with less precision.
    let is_near = |a: Point, b: Point| distance(a, b) <= 20.0 * tolerance;
    let [start, end] = [0.0, 1.0].map(|t| add(own.point(t), shift));
    let [first, last] = [0.0, 1.0].map(|t| other.point(t));
    let is_same = is_near(start, first) && is_near(end, last);
    if !is_same && !(is_near(start, last) && is_near(end, first)) {
        return None;
    }
    let mut inner = (1..8).map(|i| add(own.point(f64::from(i) / 8.0), shift));
    if !inner.all(|point| closest(other, point).1 <= 10.0 * tolerance) {
        return None;
    }
    if is_near(start, end) {
        // The ends of closed curves do not tell their direction.
        let quarter = add(own.point(0.25), shift);
        return Some(closest(other, quarter).0 > 0.5);
    }
    Some(!is_same)
}

/// Replaces edges by moved copies of the first one of those that are connected.
///
/// Returns pairs of the first one and each other one.
fn align(prepared: &mut Prepared, relations: &[Relation]) -> Vec<[usize; 2]> {
    let mut near: HashMap<usize, Vec<(usize, bool, Point)>> = HashMap::default();
    for relation in relations {
        let [a, b] = relation.edges;
        let back = scale(relation.shift, -1.0);
        near.entry(a)
            .or_default()
            .push((b, relation.is_opposite, relation.shift));
        near.entry(b)
            .or_default()
            .push((a, relation.is_opposite, back));
    }
    let mut twins = Vec::new();
    let mut known = HashSet::default();
    let mut turned = HashSet::default();
    for first in 0..prepared.edges.len() {
        if !near.contains_key(&first) || !known.insert(first) {
            continue;
        }
        let mut open = vec![(first, false, [0.0; 3])];
        while let Some((edge, is_turned, offset)) = open.pop() {
            for &(other, is_opposite, shift) in &near[&edge] {
                if !known.insert(other) {
                    continue;
                }
                let is_turned = is_turned != is_opposite;
                let offset = add(offset, shift);
                let place = Frame {
                    origin: offset,
                    ..Frame::identity()
                };
                let curve = prepared.edges[first].curve.placed(&place);
                let edge = &mut prepared.edges[other];
                if is_turned {
                    edge.vertices.reverse();
                    turned.insert(other);
                }
                prepared.vertices[edge.vertices[0]] = curve.point(0.0);
                prepared.vertices[edge.vertices[1]] = curve.point(1.0);
                edge.curve = curve;
                twins.push([first, other]);
                open.push((other, is_turned, offset));
            }
        }
    }
    let uses = prepared.parts.iter_mut().flat_map(|part| &mut part.loops);
    for edge in uses.flatten() {
        edge.reversed ^= turned.contains(&edge.edge);
    }
    twins
}
