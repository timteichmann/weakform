//! Magnetic fields outside of bodies in space, whose vector potential is known on edges.
//!
//! Only the flux through the surface passes from the inside to the outside. The field there is
//! that of a sheet of current on the surface, of which the density is that along it: a
//! gradient of a potential, and one more unknown for each way around a hole. The flux and the
//! potential are coupled as for a flux that is given.

use std::collections::BTreeMap;
use std::f64::consts::PI;

use weakform_kernels::map;
use weakform_linalg::symmetric_elimination;
use weakform_mesh::Point;

use super::pairs::{Ball, Rules, Sum};
use super::panel::{FLUXES, Panel, Place, Shares, TRACES, cross, dot};
use super::{Factors, Mirror, Surface, extent, scale};

/// A function of the potential along the surface that has a flux through it.
#[derive(Clone, Copy, Debug)]
struct Own {
    unknown: usize,
    /// The flux through the panel for each function of it.
    flux: [f64; FLUXES],
    /// The function is that of an edge of the panel, times a sign and maybe a share.
    edge: usize,
    sign: f64,
    share: Option<usize>,
}

/// How the unknowns on edges and those of the current are related to the panels of a surface.
pub(super) struct Sheet {
    own: Vec<Vec<Own>>,
    unknown_count: usize,
    /// Numbers of the edges of each panel, with their directions.
    edges: Vec<[(usize, f64); 3]>,
    /// The parts of the current that are no gradients, by edges.
    loops: Vec<Vec<f64>>,
    /// The unknown for each function of the trace, if it is not zero.
    potentials: Vec<Option<usize>>,
    potential_count: usize,
    /// Ends of the edges as numbers of corners, in ascending order.
    ends: Vec<[usize; 2]>,
    /// The first unknowns belong to these edges.
    edge_unknowns: Vec<usize>,
    /// Corners in planes through which no flux passes.
    is_bound: Vec<bool>,
}

/// Numbers of the unknowns of a panel: those of the edges, and then those of the triangle for
/// quadratic elements.
pub(super) type Unknowns = Vec<usize>;

fn root(parents: &mut [usize], mut node: usize) -> usize {
    while parents[node] != node {
        parents[node] = parents[parents[node]];
        node = parents[node];
    }
    node
}

impl Sheet {
    /// For panels with their unknowns. Edges at which the surface ends lie in mirrors.
    pub fn new(
        panels: &[Panel],
        unknowns: &[Unknowns],
        mirrors: &[Mirror],
    ) -> Result<Self, String> {
        let mut corners: Vec<usize> = panels.iter().flat_map(|p| p.corners.clone()).collect();
        corners.sort_unstable();
        corners.dedup();
        let number = |corner: usize| corners.binary_search(&corner).expect("it is listed");
        let mut numbers: BTreeMap<[usize; 2], usize> = BTreeMap::new();
        let mut positions = vec![[0.0; 3]; corners.len()];
        for panel in panels {
            for i in 0..3 {
                let mut ends = [i, (i + 1) % 3].map(|i| number(panel.corners[i]));
                positions[ends[0]] = panel.nodes[i];
                ends.sort_unstable();
                numbers.insert(ends, 0);
            }
        }
        for (index, value) in numbers.values_mut().enumerate() {
            *value = index;
        }
        let ends: Vec<[usize; 2]> = numbers.keys().copied().collect();
        let mut edge_unknowns = vec![0; ends.len()];
        let mut edges = Vec::with_capacity(panels.len());
        let mut own = Vec::with_capacity(panels.len());
        for (panel, unknowns) in panels.iter().zip(unknowns) {
            let sides = [0, 1, 2].map(|i| {
                let ways = [i, (i + 1) % 3].map(|i| number(panel.corners[i]));
                let mut sorted = ways;
                sorted.sort_unstable();
                let sign = if ways == sorted { 1.0 } else { -1.0 };
                (numbers[&sorted], sign)
            });
            for (&(edge, _), &unknown) in sides.iter().zip(unknowns) {
                edge_unknowns[edge] = unknown;
            }
            edges.push(sides);
            own.push(functions(panel, unknowns, &sides));
        }
        let tolerance = 1e-9 * extent(panels);
        let within = |mirror: &Mirror, corner: usize| {
            (positions[corner][mirror.axis] - mirror.position).abs() <= tolerance
        };
        let lies = |corner: usize, is_opposite: bool| {
            let mut mirrors = mirrors.iter().filter(|m| m.is_opposite == is_opposite);
            mirrors.any(|mirror| within(mirror, corner))
        };
        let mut counts = vec![0; ends.len()];
        for (edge, _) in edges.iter().flatten() {
            counts[*edge] += 1;
        }
        if counts.iter().any(|count| *count > 2) {
            return Err("Bodies touch at an edge".to_owned());
        }
        // Where the surface ends, the current either flows through a mirror or along it.
        let is_rim_of = |edge: usize, is_opposite: bool| {
            let shares = |mirror: &&Mirror| {
                mirror.is_opposite == is_opposite
                    && ends[edge].iter().all(|&corner| within(mirror, corner))
            };
            counts[edge] == 1 && mirrors.iter().any(|mirror| shares(&mirror))
        };
        let rims = [false, true].map(|is_opposite| -> Vec<bool> {
            let edges = 0..ends.len();
            edges.map(|edge| is_rim_of(edge, is_opposite)).collect()
        });
        let is_zero: Vec<bool> = (0..corners.len())
            .map(|corner| lies(corner, true))
            .collect();
        let is_bound = (0..corners.len()).map(|corner| lies(corner, false));
        let (loops, pinned) = find_loops(&edges, &ends, [&rims[0], &rims[1]], &is_zero);
        let trace_count = panels.iter().flat_map(|panel| &panel.unknowns).max();
        let mut potentials = vec![Some(0); trace_count.map_or(0, |last| last + 1)];
        for panel in panels {
            for (index, &unknown) in panel.unknowns.iter().enumerate() {
                let point = panel.node(index);
                let mut mirrors = mirrors.iter().filter(|mirror| mirror.is_opposite);
                let is_fixed = match panel.corners.get(index) {
                    Some(&corner) => pinned[number(corner)],
                    None => false,
                };
                if is_fixed || mirrors.any(|m| (point[m.axis] - m.position).abs() <= tolerance) {
                    potentials[unknown] = None;
                }
            }
        }
        let mut potential_count = 0;
        for potential in potentials.iter_mut().flatten() {
            *potential = potential_count;
            potential_count += 1;
        }
        Ok(Sheet {
            unknown_count: unknowns.iter().flatten().max().map_or(0, |last| last + 1),
            own,
            edges,
            loops,
            potentials,
            potential_count,
            edge_unknowns,
            is_bound: is_bound.collect(),
            ends,
        })
    }

    /// The part of each loop at the edges of a panel, in the direction of the panel.
    fn shares(&self, panel: usize, part: usize) -> [f64; 3] {
        self.edges[panel].map(|(edge, sign)| sign * self.loops[part][edge])
    }

    /// Removes the part of a flux linkage by which it would depend on the gradient of a
    /// function, which has no flux density. Only errors of the integrals cause it.
    fn balance(&self, linkage: &mut [f64]) {
        let count = self.is_bound.len();
        // Differences of the values at corners, and their transposed sum
        let rises = |values: &[f64]| -> Vec<f64> {
            let ends = self.ends.iter();
            ends.map(|&[a, b]| values[b] - values[a]).collect()
        };
        let gather = |rises: &[f64]| -> Vec<f64> {
            let mut sums = vec![0.0; count];
            for (&[a, b], rise) in self.ends.iter().zip(rises) {
                sums[a] -= rise;
                sums[b] += rise;
            }
            for (sum, _) in sums.iter_mut().zip(&self.is_bound).filter(|(_, b)| **b) {
                *sum = 0.0;
            }
            sums
        };
        let known: Vec<f64> = self.edge_unknowns.iter().map(|&u| linkage[u]).collect();
        // Conjugate gradients
        let product = |a: &[f64], b: &[f64]| a.iter().zip(b).map(|(a, b)| a * b).sum::<f64>();
        let mut rest = gather(&known);
        let mut values = vec![0.0; count];
        let mut way = rest.clone();
        let mut size = product(&rest, &rest);
        let least = 1e-30 * product(&known, &known);
        for _ in 0..10 * count {
            if size <= least {
                break;
            }
            let image = gather(&rises(&way));
            let step = size / product(&way, &image);
            for i in 0..count {
                values[i] += step * way[i];
                rest[i] -= step * image[i];
            }
            let next = product(&rest, &rest);
            for (way, rest) in way.iter_mut().zip(&rest) {
                *way = rest + next / size * *way;
            }
            size = next;
        }
        for (&unknown, rise) in self.edge_unknowns.iter().zip(rises(&values)) {
            linkage[unknown] -= rise;
        }
    }

    /// The current at a point of a panel for the potentials and the loops: the normal times
    /// the gradient.
    fn current(&self, (index, panel): (usize, &Panel), place: &Place, values: &[f64]) -> Point {
        let mut sum = [0.0; 3];
        let mut add = |factor: f64, part: Point| {
            for (sum, x) in sum.iter_mut().zip(part) {
                *sum += factor * x;
            }
        };
        for (&unknown, curl) in panel.unknowns.iter().zip(&place.curls) {
            if let Some(potential) = self.potentials[unknown] {
                add(values[potential], *curl);
            }
        }
        if !self.loops.is_empty() {
            let turned = panel.turned_edges(place.shares);
            for (part, value) in values[self.potential_count..].iter().enumerate() {
                for (share, edge) in self.shares(index, part).iter().zip(&turned) {
                    add(value * share * panel.side * panel.sign, *edge);
                }
            }
        }
        sum
    }

    /// The field along the outside of a panel at its corners, or in its middle if it is
    /// constant there, as flux density in empty space.
    pub fn along(&self, index: usize, panel: &Panel, values: &[f64]) -> Vec<Point> {
        let places: Vec<Shares> = match panel.flux_count() {
            1 => vec![[1.0 / 3.0; 3]],
            _ => vec![[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
        };
        let places = places.into_iter().map(|shares| panel.place(shares, 1.0));
        let field = |place: Place| {
            let current = self.current((index, panel), &place, values);
            cross(place.normal, current)
        };
        places.map(field).collect()
    }
}

/// The functions of a panel that have a flux.
fn functions(panel: &Panel, unknowns: &[usize], sides: &[(usize, f64); 3]) -> Vec<Own> {
    let on_edges = sides.iter().zip(unknowns).enumerate();
    let on_edges = on_edges.map(|(edge, (&(_, sign), &unknown))| Own {
        unknown,
        flux: [2.0 * sign * panel.side; FLUXES],
        edge,
        sign,
        share: None,
    });
    let mut order = [0, 1, 2];
    order.sort_unstable_by_key(|&i| panel.corners[i]);
    let on_panel = unknowns.iter().skip(3).enumerate().map(|(k, &unknown)| {
        // A share times the function of the opposite edge
        let [a, b, c] = [0, 1, 2].map(|i| order[(i + k) % 3]);
        let is_cyclic = (b + 1) % 3 == c;
        let sign = if is_cyclic { 1.0 } else { -1.0 };
        let mut flux = [-sign * panel.side; FLUXES];
        flux[a] = 2.0 * sign * panel.side;
        Own {
            unknown,
            flux,
            edge: if is_cyclic { b } else { c },
            sign,
            share: Some(a),
        }
    });
    on_edges.chain(on_panel).collect()
}

/// Values on edges whose sum around each panel is zero, but which are not differences of
/// values at corners: one for each way around a hole. Values between corners that are zero
/// vanish. Also gives the corners whose value is chosen as zero, one for each part of the
/// surface.
fn find_loops(
    edges: &[[(usize, f64); 3]],
    ends: &[[usize; 2]],
    [is_open, is_closed]: [&[bool]; 2],
    is_zero: &[bool],
) -> (Vec<Vec<f64>>, Vec<bool>) {
    // A tree that reaches all corners, on which the values can be chosen as zero
    let mut parents: Vec<usize> = (0..is_zero.len()).collect();
    let zero = is_zero.iter().position(|is_zero| *is_zero);
    if let Some(zero) = zero {
        for (corner, _) in is_zero.iter().enumerate().filter(|(_, is_zero)| **is_zero) {
            parents[corner] = zero;
        }
    }
    let mut is_known = is_closed.to_vec();
    for (edge, ends) in ends.iter().enumerate() {
        let [a, b] = ends.map(|corner| root(&mut parents, corner));
        if a != b {
            // Zeros stay the root of their part.
            let (from, to) = if zero == Some(a) { (b, a) } else { (a, b) };
            parents[from] = to;
            is_known[edge] = true;
        }
    }
    let mut pinned = is_zero.to_vec();
    for corner in 0..parents.len() {
        let root = root(&mut parents, corner);
        pinned[root] = true;
    }
    // The other edges join the panels, and the outside where the surface is open, to a
    // tree. Those that are left are free, and the others follow from them.
    let outside = edges.len();
    let mut neighbors: Vec<Vec<usize>> = vec![Vec::new(); ends.len()];
    for (panel, sides) in edges.iter().enumerate() {
        for (edge, _) in sides {
            neighbors[*edge].push(panel);
        }
    }
    let mut parts: Vec<usize> = (0..=outside).collect();
    let mut joined: Vec<Vec<usize>> = vec![Vec::new(); outside];
    let mut free = Vec::new();
    for edge in 0..ends.len() {
        if is_known[edge] {
            continue;
        }
        let mut sides = neighbors[edge].clone();
        if is_open[edge] {
            sides.push(outside);
        }
        let &[first, second] = sides.as_slice() else {
            free.push(edge);
            continue;
        };
        let [a, b] = [first, second].map(|side| root(&mut parts, side));
        if a == b {
            free.push(edge);
            continue;
        }
        parts[a] = b;
        for side in sides.into_iter().filter(|side| *side != outside) {
            joined[side].push(edge);
        }
    }
    let loops = free.iter().map(|&start| {
        let mut values = vec![0.0; ends.len()];
        values[start] = 1.0;
        let mut open: Vec<usize> = joined.iter().map(Vec::len).collect();
        let mut is_done = vec![false; ends.len()];
        let mut ready: Vec<usize> = (0..outside).filter(|&panel| open[panel] == 1).collect();
        while let Some(panel) = ready.pop() {
            let Some(&edge) = joined[panel].iter().find(|edge| !is_done[**edge]) else {
                continue;
            };
            let mut sum = 0.0;
            let mut own = 1.0;
            for &(other, sign) in &edges[panel] {
                if other == edge {
                    own = sign;
                } else {
                    sum += sign * values[other];
                }
            }
            values[edge] = -own * sum;
            is_done[edge] = true;
            for &side in &neighbors[edge] {
                open[side] = open[side].saturating_sub(1);
                if side != panel && open[side] == 1 {
                    ready.push(side);
                }
            }
        }
        values
    });
    (loops.collect(), pinned)
}

impl Panel {
    /// The function of each edge, turned by a right angle around the normal: its direction
    /// follows the corners, and its integral along the edge is one.
    fn turned_edges(&self, shares: Shares) -> [Point; 3] {
        const SLOPES: [[f64; 2]; 3] = [[-1.0, -1.0], [1.0, 0.0], [0.0, 1.0]];
        let [first, second] = self.tangents(shares);
        let normal = cross(first, second);
        let size = dot(normal, normal).sqrt();
        [0, 1, 2].map(|i| {
            let j = (i + 1) % 3;
            let along = [0, 1].map(|k| shares[i] * SLOPES[j][k] - shares[j] * SLOPES[i][k]);
            std::array::from_fn(|axis| (along[0] * second[axis] - along[1] * first[axis]) / size)
        })
    }
}

/// Integrals over a panel and one with the current of a loop.
struct Linkage<'a> {
    panels: [&'a Panel; 2],
    own: &'a [Own],
    /// The parts of the loops at the edges of the second panel.
    shares: &'a [[f64; 3]],
    /// For each loop: the flux linkage of the functions with a flux, and the energies with the
    /// functions of the trace and with those of the edges.
    fluxes: Vec<[f64; 5]>,
    traces: Vec<[f64; TRACES]>,
    edges: Vec<[f64; 3]>,
}

/// The potential of a function on a panel, along the surface.
fn potential(own: &Own, place: &Place, turned: &[Point; 3], normal: Point) -> Point {
    let factor = own.sign * own.share.map_or(1.0, |share| place.shares[share]);
    cross(turned[own.edge], normal).map(|x| factor * x)
}

impl Sum for Linkage<'_> {
    fn add(&mut self, x: &Place, y: &Place) {
        let way: Point = std::array::from_fn(|i| x.point[i] - y.point[i]);
        let square = dot(way, way);
        let single = x.weight * y.weight / (4.0 * PI * square.sqrt());
        let [first, second] =
            [(0, x), (1, y)].map(|(i, place)| self.panels[i].turned_edges(place.shares));
        // The normal as it follows from the order of the corners
        let normal = x.normal.map(|value| self.panels[0].side * value);
        let factors = self.panels.map(|panel| panel.sign * panel.side);
        for (part, shares) in self.shares.iter().enumerate() {
            let current: Point = std::array::from_fn(|axis| {
                let sum: f64 = (0..3).map(|i| shares[i] * second[i][axis]).sum();
                factors[1] * sum
            });
            // The normal times the curl of the potential of the current
            let field = cross(way, current).map(|value| -single / square * value);
            let along = cross(x.normal, field);
            for (sum, own) in self.fluxes[part].iter_mut().zip(self.own) {
                *sum += dot(along, potential(own, x, &first, normal));
            }
            for (sum, curl) in self.traces[part].iter_mut().zip(&x.curls) {
                *sum += single * dot(*curl, current);
            }
            for (sum, edge) in self.edges[part].iter_mut().zip(&first) {
                *sum += factors[0] * single * dot(*edge, current);
            }
        }
    }
}

impl Surface {
    /// What the outside adds for each unknown on edges, and the potentials and loops of the
    /// current for a value of one of each.
    pub(super) fn sheet_operator(&self, sheet: &Sheet) -> Option<Factors> {
        let fluxes = self.panels[0].flux_count();
        let (matrix, size) = self.matrix(false, -0.5);
        let first = self.panels.len() * fluxes;
        let (potentials, loops) = (sheet.potential_count, sheet.loops.len());
        let eliminated = potentials + loops;
        let total = eliminated + sheet.unknown_count;
        let mut all = vec![0.0; total * total];
        // Of the scalar functions, with the opposite sign
        for (row, target) in sheet.potentials.iter().enumerate() {
            let Some(target) = target else {
                continue;
            };
            let line = &matrix[(first + row) * size + first..][..self.unknown_count];
            for (value, column) in line.iter().zip(&sheet.potentials) {
                if let Some(column) = column {
                    all[target * total + column] = -value;
                }
            }
        }
        for (row, functions) in sheet.own.iter().enumerate() {
            let lines = &matrix[row * fluxes * size..][..fluxes * size];
            for own in functions {
                let mut sums = vec![0.0; size];
                for (line, factor) in lines.chunks_exact(size).zip(own.flux) {
                    for (sum, value) in sums.iter_mut().zip(line) {
                        *sum -= factor * value;
                    }
                }
                let target = eliminated + own.unknown;
                for (value, column) in sums[first..].iter().zip(&sheet.potentials) {
                    if let Some(column) = column {
                        all[target * total + column] += value;
                        all[column * total + target] += value;
                    }
                }
                for (values, others) in sums[..first].chunks_exact(fluxes).zip(&sheet.own) {
                    for other in others {
                        let value: f64 = values.iter().zip(other.flux).map(|(a, b)| a * b).sum();
                        all[target * total + eliminated + other.unknown] += value;
                    }
                }
            }
        }
        drop(matrix);
        for (part, values) in self.linkages(sheet).into_iter().enumerate() {
            let row = potentials + part;
            for (column, value) in values.into_iter().enumerate() {
                all[row * total + column] = value;
                all[column * total + row] = value;
            }
        }
        let scale = scale(&mut all, total, eliminated, eliminated);
        let [mut rest, mut solution] = symmetric_elimination(all, total, eliminated)?;
        let count = sheet.unknown_count;
        for (line, own) in solution.chunks_exact_mut(count).zip(&scale) {
            for (value, other) in line.iter_mut().zip(&scale[eliminated..]) {
                *value *= own / other;
            }
        }
        for row in 0..count {
            for column in row..count {
                let value = -rest[row * count + column];
                let value = value / (scale[eliminated + row] * scale[eliminated + column]);
                rest[row * count + column] = value;
                rest[column * count + row] = value;
            }
        }
        Some(Factors {
            leaving: [rest, Vec::new()],
            slopes: [solution, Vec::new()],
            constant: Vec::new(),
        })
    }

    /// The products of each loop with the potentials, the loops and the unknowns on edges.
    fn linkages(&self, sheet: &Sheet) -> Vec<Vec<f64>> {
        let (potentials, count) = (sheet.potential_count, sheet.loops.len());
        if count == 0 {
            return Vec::new();
        }
        let rules = Rules::new(false);
        let sources: Vec<&Panel> = self.panels.iter().chain(&self.images).collect();
        let places = map(sources.len(), |i| rules.places(sources[i]));
        let balls: Vec<Ball> = sources.iter().map(|panel| Ball::new(panel)).collect();
        let shares = (0..self.panels.len()).map(|panel| -> Vec<[f64; 3]> {
            (0..count).map(|part| sheet.shares(panel, part)).collect()
        });
        let shares: Vec<Vec<[f64; 3]>> = shares.collect();
        let has_current = |panel: usize| shares[panel].iter().flatten().any(|x| *x != 0.0);
        let start = potentials + count;
        let total = start + sheet.unknown_count;
        let parts = map(self.panels.len(), |row| {
            let panel = &self.panels[row];
            let mut own_sums = (
                vec![[0.0; 5]; count],
                vec![[0.0; TRACES]; count],
                vec![[0.0; 3]; count],
            );
            for (column, source) in sources.iter().enumerate() {
                let base = column % self.panels.len();
                if !has_current(base) {
                    continue;
                }
                let (fluxes, traces, edges) = own_sums;
                let mut linkage = Linkage {
                    panels: [panel, source],
                    own: &sheet.own[row],
                    shares: &shares[base],
                    fluxes,
                    traces,
                    edges,
                };
                rules.integrate(
                    [(panel, &places[row]), (source, &places[column])],
                    [&balls[row], &balls[column]],
                    &mut linkage,
                );
                own_sums = (linkage.fluxes, linkage.traces, linkage.edges);
            }
            if has_current(row) {
                // Half of the jump at the surface itself
                for place in rules.own(panel) {
                    let turned = panel.turned_edges(place.shares);
                    let normal = place.normal.map(|value| panel.side * value);
                    for (sums, shares) in own_sums.0.iter_mut().zip(&shares[row]) {
                        let current: Point = std::array::from_fn(|axis| {
                            let sum: f64 = (0..3).map(|i| shares[i] * turned[i][axis]).sum();
                            panel.side * sum
                        });
                        for (sum, own) in sums.iter_mut().zip(&sheet.own[row]) {
                            let along = potential(own, &place, &turned, normal);
                            *sum += 0.5 * place.weight * dot(along, current);
                        }
                    }
                }
            }
            own_sums
        });
        let mut all = vec![vec![0.0; total]; count];
        for (row, (fluxes, traces, edges)) in parts.iter().enumerate() {
            for (part, values) in all.iter_mut().enumerate() {
                for (own, value) in sheet.own[row].iter().zip(&fluxes[part]) {
                    values[start + own.unknown] -= value;
                }
                for (&unknown, value) in self.panels[row].unknowns.iter().zip(&traces[part]) {
                    if let Some(potential) = sheet.potentials[unknown] {
                        values[potential] += value;
                    }
                }
                for (other, shares) in shares[row].iter().enumerate() {
                    let product = shares.iter().zip(&edges[part]).map(|(a, b)| a * b);
                    values[potentials + other] += product.sum::<f64>();
                }
            }
        }
        for a in 0..count {
            sheet.balance(&mut all[a][start..]);
            for b in 0..a {
                let mean = (all[a][potentials + b] + all[b][potentials + a]) / 2.0;
                all[a][potentials + b] = mean;
                all[b][potentials + a] = mean;
            }
        }
        all
    }

    /// The flux density at a place outside, for values of the unknowns on edges and for the
    /// potentials and loops of the current. Gives `None` inside and at the surface.
    pub(super) fn flux_density(
        &self,
        sheet: &Sheet,
        [values, currents]: [&[f64]; 2],
        point: Point,
    ) -> Option<Point> {
        let rules = Rules::new(false);
        let mut sum = [0.0; 3];
        let mut angle = 0.0;
        for panels in std::iter::once(&self.panels[..]).chain(self.images.chunks(self.panels.len()))
        {
            for (index, panel) in panels.iter().enumerate() {
                let places = rules.around(panel, point)?;
                let mut flux = [0.0; FLUXES];
                for own in &sheet.own[index] {
                    for (sum, value) in flux.iter_mut().zip(own.flux) {
                        *sum += values[own.unknown] * value;
                    }
                }
                for place in places {
                    let way: Point = std::array::from_fn(|i| point[i] - place.point[i]);
                    let square = dot(way, way);
                    let factor = place.weight / (4.0 * PI * square * square.sqrt());
                    angle += factor * dot(way, place.normal);
                    let through: f64 = flux.iter().zip(place.fluxes).map(|(a, b)| a * b).sum();
                    let current = sheet.current((index, panel), &place, currents);
                    let turned = cross(way, current);
                    for (axis, sum) in sum.iter_mut().enumerate() {
                        *sum += factor * (through * way[axis] + turned[axis]);
                    }
                }
            }
        }
        (angle.abs() < 0.5).then_some(sum)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    use crate::exterior::tests::{outside, round};
    use crate::exterior::{Exterior, Horizon};
    use crate::{Element, Field, Problem, Region, SolveOptions, State};
    use weakform_mesh::box_mesh;
    use weakform_symbolic::Expr;

    /// Adds the curl of a potential, less that of a sheet of current around the third axis with
    /// a strength, and minus a density of current. Permeabilities are one.
    fn add_field(
        problem: &mut Problem,
        element: Element,
        [magnet, current]: [[Expr; 3]; 2],
    ) -> Field {
        let field = problem.add_field("a", 3, element);
        let nodal = match element {
            Element::Edge => Element::Linear,
            _ => Element::Quadratic,
        };
        let gauge = problem.add_field("gauge", 1, nodal);
        for k in 0..3 {
            let (i, j) = ((k + 1) % 3, (k + 2) % 3);
            let curl = field.derivative(j, i) - field.derivative(i, j);
            let strength = curl - &magnet[k];
            let region = Region::Volume;
            problem.add_term(region, field.derivative_slot(j, i), strength.clone());
            problem.add_term(region, field.derivative_slot(i, j), -strength);
            let value = 1e-8 * field.value(k) + gauge.derivative(0, k) - &current[k];
            problem.add_term(region, field.value_slot(k), value);
            problem.add_term(region, gauge.derivative_slot(0, k), field.value(k));
        }
        field
    }

    fn flux_density(problem: &Problem, field: Field, state: &State, point: Point) -> Point {
        [0, 1, 2].map(|k| {
            let (i, j) = ((k + 1) % 3, (k + 2) % 3);
            let curl = field.derivative(j, i) - field.derivative(i, j);
            let inside = problem
                .evaluate_at(state, std::slice::from_ref(&curl), &[point])
                .unwrap();
            match &inside[0] {
                Some(values) => values[0],
                None => {
                    let value = problem.evaluate_outside(state, &curl, point);
                    value.unwrap().expect("the point is outside")
                }
            }
        })
    }

    fn continued(field: Field, facets: Vec<(usize, usize)>, mirrors: Vec<Mirror>) -> Exterior {
        Exterior {
            field,
            facets,
            mirrors,
            horizon: Horizon::Open,
            coefficient: 1.0,
            distant: 0.0,
            is_vector: true,
            slope: None,
            waves: None,
        }
    }

    fn zero() -> [Expr; 3] {
        [0.0; 3].map(Expr::constant)
    }

    #[test]
    fn magnets_have_a_field_in_space() {
        // Two thirds of the magnetization inside, and a dipole outside
        for (element, count, tolerance) in
            [(Element::Edge, 6, 3e-2), (Element::QuadraticEdge, 6, 5e-3)]
        {
            let mut problem = Problem::new(round(&box_mesh([2.0; 3], [count; 3]), [1.0; 3]));
            let magnet = [0.0, 0.0, 1.0].map(Expr::constant);
            let field = add_field(&mut problem, element, [magnet, zero()]);
            let facets = outside(&problem);
            problem
                .add_exterior(continued(field, facets, Vec::new()))
                .unwrap();
            let mut state = problem.zero_state();
            problem.solve(&mut state, &SolveOptions::default()).unwrap();
            let curl = field.derivative(1, 0) - field.derivative(0, 1);
            let sum = problem.integrate(&state, Region::Volume, &curl, 4).unwrap();
            let inside = sum / (4.0 / 3.0 * PI);
            println!("{inside}");
            assert!((inside * 1.5 - 1.0).abs() < tolerance);
            let way = [1.0, 2.0, 2.0];
            let found = flux_density(&problem, field, &state, way.map(|x| 1.0 + x));
            // `(3 (m n) n - m) / (4 pi r^3)`, with a moment of the volume
            let size = 1.0 / 3.0 / 27.0;
            let exact = [2.0 / 3.0, 4.0 / 3.0, 1.0 / 3.0].map(|x| x * size);
            println!("{found:?} instead of {exact:?}");
            for (a, b) in found.iter().zip(exact) {
                assert!((a - b).abs() < tolerance * size * 2.0);
            }
        }
    }

    /// A quarter of the upper half of a ring with a rectangular section, in which a current of
    /// a density of one flows around the third axis. Gives the field on the axis.
    fn ring(element: Element, counts: [usize; 3], is_half: bool) -> f64 {
        let (inner, width, height) = (1.0, 0.5, 0.6);
        let base = if is_half { 0.0 } else { -height };
        let mesh = box_mesh([1.0; 3], counts).mapped(|[x, y, z]| {
            let (radius, angle) = (inner + width * x, PI / 2.0 * y);
            let level = base + (height - base) * z;
            [radius * angle.cos(), radius * angle.sin(), level]
        });
        let mut problem = Problem::new(mesh);
        let [x, y] = [0, 1].map(Expr::coordinate);
        let radius = (x.pow(2.0) + y.pow(2.0)).sqrt();
        let current = [-&y / &radius, &x / &radius, 0.0.into()];
        let field = add_field(&mut problem, element, [zero(), current]);
        let gauge = problem.fields()[1];
        for name in ["y_min", "y_max"] {
            let boundary = problem.mesh().boundary(name).unwrap();
            problem.constrain_tangential(field, boundary, &zero());
            problem.constrain(gauge, 0, boundary, 0.0);
        }
        let names = ["y_min", "y_max", if is_half { "z_min" } else { "" }];
        let cut = names.map(|name| problem.mesh().boundary(name));
        let facets = problem.mesh().boundary_facets().iter();
        let facets = facets.filter(|facet| !cut.contains(&Some(facet.boundary)));
        let facets = facets.map(|facet| (facet.cell, facet.facet)).collect();
        let mirror = |axis: usize, is_opposite: bool| Mirror {
            axis,
            position: 0.0,
            is_opposite,
        };
        let mut mirrors = vec![mirror(0, false), mirror(1, false)];
        if is_half {
            mirrors.push(mirror(2, true));
        }
        problem
            .add_exterior(continued(field, facets, mirrors))
            .unwrap();
        let mut state = problem.zero_state();
        problem.solve(&mut state, &SolveOptions::default()).unwrap();
        let found = flux_density(&problem, field, &state, [0.0, 0.0, 0.3]);
        println!("{element:?} {counts:?} {is_half}: {found:?}");
        found[2]
    }

    #[test]
    fn currents_flow_around_a_hole() {
        // The sum of thin rings
        let mut exact = 0.0;
        let count = 200;
        for i in 0..count {
            for j in 0..count {
                let radius = 1.0 + 0.5 * (i as f64 + 0.5) / count as f64;
                let level = -0.6 + 1.2 * (j as f64 + 0.5) / count as f64 - 0.3;
                let square = radius * radius;
                exact += 0.5 * square / (square + level * level).powf(1.5);
            }
        }
        exact *= 0.5 * 1.2 / f64::from(count * count);
        for (element, counts, is_half, tolerance) in [
            (Element::Edge, [2, 8, 3], true, 2e-2),
            (Element::QuadraticEdge, [1, 4, 2], true, 1e-2),
            (Element::QuadraticEdge, [1, 4, 4], false, 1e-2),
        ] {
            let found = ring(element, counts, is_half);
            println!("{} ", found / exact);
            assert!((found / exact - 1.0).abs() < tolerance);
        }
    }
}
