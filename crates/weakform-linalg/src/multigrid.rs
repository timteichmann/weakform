//! Algebraic multigrid for systems with several unknowns per node.

use std::collections::BinaryHeap;
use std::sync::Mutex;

use weakform_kernels::{map, run, vectorized};

use crate::block_ilu::invert;
use crate::blocks::{BlockMatrix, add_product, for_each_part};
use crate::{CsrMatrix, Preconditioner, SparseLu, ZeroPivot};

/// Unknowns that belong together, such as all those at a point of the mesh.
///
/// Coupled equations are solved together on all grids, which only depend on the matrix.
/// This makes no difference between kinds of discretizations.
pub struct Nodes {
    /// Unknowns per node.
    pub size: usize,
    /// The unknowns of each node, or `u32::MAX` where it has fewer.
    pub unknowns: Vec<u32>,
    /// Number of shapes that errors have where they are smooth.
    pub mode_count: usize,
    /// The values of all these shapes for each entry of `unknowns`.
    pub modes: Vec<f64>,
}

#[derive(Clone, Copy, Debug)]
pub struct MultigridOptions {
    /// Neighbors with couplings below this fraction of the strongest one are not combined.
    pub weakness: f64,
}

impl Default for MultigridOptions {
    fn default() -> Self {
        MultigridOptions { weakness: 0.4 }
    }
}

/// Coarse grids of up to this many unknowns are solved directly.
const COARSEST: usize = 1500;
/// More than this on the coarsest grid means that the unknowns cannot be combined. Factors
/// could need all memory then.
const LARGEST_COARSEST: usize = 20_000;
/// Nodes that are factorized at a time, without their couplings to others.
const NODES_PER_PART: usize = 3000;
const MAX_LEVELS: usize = 20;
/// Fractions that are added to the diagonal of the factors, one after the other until
/// they are stable.
const EXCESSES: [f64; 2] = [0.1, 0.4];
const LARGEST_EXCESS: f64 = 1.5;
/// Another grid that is not at least this much smaller has no use.
const LEAST_REDUCTION: f64 = 0.8;

struct Level {
    matrix: BlockMatrix<f32>,
    smoother: Smoother,
    /// Interpolates from the next coarser grid.
    prolongation: BlockMatrix<f32>,
    restriction: BlockMatrix<f32>,
}

/// A preconditioner that removes errors of all lengths, each on a grid that suits it.
///
/// Coarse grids are groups of nodes with the given smooth shapes, but without smoothing the
/// interpolation. Cycles that are accelerated on each level make up for that.
pub struct Multigrid {
    /// The unknown at each place of the finest grid, or `u32::MAX`.
    unknowns: Vec<u32>,
    size: usize,
    /// Factors between the unknowns here and those of the original system, one for each
    /// unknown of a node.
    balance: Vec<f64>,
    weights: Vec<f64>,
    levels: Vec<Level>,
    coarsest: SparseLu,
    /// Entries of all grids compared to those of the finest one.
    complexity: f64,
}

impl Multigrid {
    /// Every unknown of the matrix must be part of one node.
    pub fn new(
        matrix: &CsrMatrix,
        nodes: &Nodes,
        options: &MultigridOptions,
    ) -> Result<Self, ZeroPivot> {
        let (mut current, unknowns) = collect(matrix, nodes);
        let size = nodes.size;
        let count = nodes.mode_count;
        let mut place_of = vec![0; matrix.size()];
        for (place, &unknown) in nodes.unknowns.iter().enumerate() {
            if unknown != u32::MAX {
                place_of[unknown as usize] = place;
            }
        }
        let mut modes = vec![0.0; unknowns.len() * count];
        for (target, &unknown) in modes.chunks_exact_mut(count).zip(&unknowns) {
            if unknown != u32::MAX {
                let place = place_of[unknown as usize];
                target.copy_from_slice(&nodes.modes[place * count..][..count]);
            }
        }
        let balance = balance(&mut current);
        let mut weights = vec![1.0; matrix.size()];
        let factors = balance.iter().cycle();
        let places = modes.chunks_exact_mut(count).zip(&unknowns).zip(factors);
        for ((modes, &unknown), factor) in places {
            modes.iter_mut().for_each(|value| *value /= factor);
            if unknown != u32::MAX {
                weights[unknown as usize] = factor.recip();
            }
        }
        let finest = current.values.len() as f64;
        let mut entries = finest;
        let mut levels = Vec::new();
        while current.height() * current.shape[0] > COARSEST && levels.len() < MAX_LEVELS {
            let aggregates = aggregate(&current, options.weakness);
            let reduction = aggregates.count as f64 / current.height() as f64;
            if reduction > LEAST_REDUCTION {
                break;
            }
            let (prolongation, coarse_modes) =
                interpolate(&aggregates, &modes, current.shape[0], count);
            let restriction = prolongation.transposed();
            let mut coarse = restriction.product(&current.product(&prolongation));
            fill_empty(&mut coarse);
            let parts = divide(&coarse, &aggregates);
            let matrix = current.compact();
            levels.push(Level {
                smoother: Smoother::stable(&current, &matrix, &parts)?,
                matrix,
                prolongation: prolongation.compact(),
                restriction: restriction.compact(),
            });
            current = coarse;
            entries += current.values.len() as f64;
            modes = coarse_modes;
        }
        if current.height() * current.shape[0] > LARGEST_COARSEST {
            return Err(ZeroPivot { row: 0 });
        }
        Ok(Multigrid {
            unknowns,
            size,
            balance,
            weights,
            levels,
            coarsest: SparseLu::for_iterations(&expand(&current)),
            complexity: entries / finest,
        })
    }

    /// Number of entries of all grids compared to those of the finest one.
    pub fn complexity(&self) -> f64 {
        self.complexity
    }

    pub fn level_count(&self) -> usize {
        self.levels.len() + 1
    }

    /// An approximate solution of the equations of a level.
    fn cycle(&self, level: usize, b: &[f32]) -> Vec<f32> {
        let Some(grid) = self.levels.get(level) else {
            let mut x: Vec<f64> = b.iter().map(|&b| f64::from(b)).collect();
            self.coarsest.apply(&mut x);
            return x.into_iter().map(|x| x as f32).collect();
        };
        let mut x = grid.smoother.solve(b);
        let mut residual = vec![0.0; b.len()];
        grid.matrix.residual(&x, Some(b), &mut residual);
        let mut coarse = vec![0.0; grid.restriction.height() * grid.restriction.shape[0]];
        grid.restriction.residual(&residual, None, &mut coarse);
        let is_last = level + 1 == self.levels.len();
        let correction = match is_last {
            true => self.cycle(level + 1, &coarse),
            false => self.accelerated(level + 1, coarse),
        };
        let mut fine = vec![0.0; b.len()];
        grid.prolongation.residual(&correction, None, &mut fine);
        add(&mut x, 1.0, &fine);
        grid.matrix.residual(&x, Some(b), &mut residual);
        add(&mut x, 1.0, &grid.smoother.solve(&residual));
        x
    }

    /// Two cycles, combined such that the least residual remains.
    ///
    /// Without a smooth interpolation, coarse grids are too stiff, which this corrects.
    fn accelerated(&self, level: usize, b: Vec<f32>) -> Vec<f32> {
        let matrix = &self.levels[level].matrix;
        let mut x = self.cycle(level, &b);
        let mut image = vec![0.0; b.len()];
        matrix.residual(&x, None, &mut image);
        let square = product(&image, &image);
        if !(square > 0.0 && square.is_finite()) {
            return x;
        }
        let first = product(&image, &b) / square;
        let mut rest = b;
        let before = product(&rest, &rest);
        add(&mut rest, -first as f32, &image);
        let after = product(&rest, &rest);
        if after <= 0.04 * before {
            scale(&mut x, first as f32);
            return x;
        }
        let y = self.cycle(level, &rest);
        let mut other = vec![0.0; rest.len()];
        matrix.residual(&y, None, &mut other);
        let mixed = product(&image, &other);
        let remaining = product(&other, &other) - mixed * mixed / square;
        if !(remaining > 0.0 && remaining.is_finite()) {
            scale(&mut x, first as f32);
            return x;
        }
        // The residual has no part along the first image any more.
        let second = product(&other, &rest) / remaining;
        scale(&mut x, (first - second * mixed / square) as f32);
        add(&mut x, second as f32, &y);
        x
    }
}

impl Preconditioner for Multigrid {
    fn apply(&self, x: &mut [f64]) {
        let factors = || self.unknowns.iter().zip(self.balance.iter().cycle());
        x.iter_mut().zip(&self.weights).for_each(|(x, w)| *x *= w);
        // Single precision has a limited range.
        let largest = x.iter().fold(0.0_f64, |a, b| a.max(b.abs()));
        if largest == 0.0 || !largest.is_finite() {
            return;
        }
        let gather = |&unknown: &u32| match unknown {
            u32::MAX => 0.0,
            unknown => (x[unknown as usize] / largest) as f32,
        };
        let b: Vec<f32> = self.unknowns.iter().map(gather).collect();
        debug_assert_eq!(b.len() % self.size, 0);
        let solution = self.cycle(0, &b);
        for ((&unknown, factor), value) in factors().zip(solution) {
            if unknown != u32::MAX {
                x[unknown as usize] = f64::from(value) * largest * factor;
            }
        }
    }

    fn is_variable(&self) -> bool {
        true
    }

    fn weights(&self) -> Option<&[f64]> {
        Some(&self.weights)
    }
}

const VALUES_PER_TASK: usize = 1 << 14;

fn add(target: &mut [f32], factor: f32, values: &[f32]) {
    for_each_part(target, VALUES_PER_TASK, |first, part| {
        vectorized(|| {
            for (t, v) in part.iter_mut().zip(&values[first..]) {
                *t += factor * v;
            }
        });
    });
}

fn scale(target: &mut [f32], factor: f32) {
    for value in target {
        *value *= factor;
    }
}

fn product(a: &[f32], b: &[f32]) -> f64 {
    let tasks = a.len().div_ceil(VALUES_PER_TASK);
    let sums = map(tasks, |task| {
        let range = task * VALUES_PER_TASK..((task + 1) * VALUES_PER_TASK).min(a.len());
        let (a, b) = (&a[range.clone()], &b[range]);
        vectorized(|| {
            const LANES: usize = 8;
            let mut sums = [0.0_f64; LANES];
            let (a_chunks, a_rest) = a.as_chunks::<LANES>();
            let (b_chunks, b_rest) = b.as_chunks::<LANES>();
            for (a, b) in a_chunks.iter().zip(b_chunks) {
                for i in 0..LANES {
                    sums[i] += f64::from(a[i]) * f64::from(b[i]);
                }
            }
            let rest = a_rest.iter().zip(b_rest);
            let rest: f64 = rest.map(|(&a, &b)| f64::from(a) * f64::from(b)).sum();
            sums.iter().sum::<f64>() + rest
        })
    });
    sums.iter().sum()
}

/// Collects the blocks of a matrix with its nodes in an order that keeps neighbors
/// together, and returns the unknown at each place.
fn collect(matrix: &CsrMatrix, nodes: &Nodes) -> (BlockMatrix<f64>, Vec<u32>) {
    let size = nodes.size;
    let count = nodes.unknowns.len() / size;
    // Unknowns that no node has are left out.
    let mut location = vec![(u32::MAX, 0u32); matrix.size()];
    for (place, &unknown) in nodes.unknowns.iter().enumerate() {
        if unknown != u32::MAX {
            location[unknown as usize] = ((place / size) as u32, (place % size) as u32);
        }
    }
    let neighbors = |node: usize, target: &mut Vec<u32>| {
        target.clear();
        target.push(node as u32);
        for &unknown in &nodes.unknowns[node * size..][..size] {
            if unknown != u32::MAX {
                let (columns, values) = matrix.row(unknown as usize);
                let used = columns.iter().zip(values).filter(|(_, v)| **v != 0.0);
                let nodes = used.map(|(&column, _)| location[column as usize].0);
                target.extend(nodes.filter(|&node| node != u32::MAX));
            }
        }
        target.sort_unstable();
        target.dedup();
    };
    let lists: Vec<Vec<u32>> = map(count, |node| {
        let mut list = Vec::new();
        neighbors(node, &mut list);
        list.shrink_to_fit();
        list
    });
    let order = breadth_first(&lists);
    let mut number = vec![0u32; count];
    for (new, &old) in order.iter().enumerate() {
        number[old as usize] = new as u32;
    }
    let mut starts = Vec::with_capacity(count + 1);
    starts.push(0);
    let mut columns = Vec::with_capacity(lists.iter().map(Vec::len).sum());
    for &old in &order {
        let first = columns.len();
        columns.extend(lists[old as usize].iter().map(|&n| number[n as usize]));
        columns[first..].sort_unstable();
        starts.push(columns.len());
    }
    drop(lists);
    let blocks: Vec<Vec<f64>> = map(count, |new| {
        let own = &columns[starts[new]..starts[new + 1]];
        let mut values = vec![0.0; own.len() * size * size];
        let old = order[new] as usize;
        for (i, &unknown) in nodes.unknowns[old * size..][..size].iter().enumerate() {
            if unknown == u32::MAX {
                let place = own.binary_search(&(new as u32));
                let place = place.expect("nodes are their own neighbors");
                values[place * size * size + i * size + i] = 1.0;
                continue;
            }
            let (entries, sources) = matrix.row(unknown as usize);
            for (&column, &value) in entries.iter().zip(sources) {
                let (node, j) = location[column as usize];
                if value != 0.0 && node != u32::MAX {
                    let place = own.binary_search(&number[node as usize]);
                    let place = place.expect("collected above");
                    values[place * size * size + j as usize * size + i] = value;
                }
            }
        }
        values
    });
    let unknowns = order
        .iter()
        .flat_map(|&old| &nodes.unknowns[old as usize * size..][..size])
        .copied()
        .collect();
    let blocks = BlockMatrix {
        shape: [size; 2],
        width: count,
        starts,
        columns,
        values: blocks.concat(),
    };
    (blocks, unknowns)
}

/// Orders nodes by their distance from the end of the graph.
fn breadth_first(neighbors: &[Vec<u32>]) -> Vec<u32> {
    let count = neighbors.len();
    let mut order: Vec<u32> = Vec::with_capacity(count);
    let mut seen = vec![0u8; count];
    let mut search = |start: usize, mark: u8, order: &mut Vec<u32>| {
        let mut next = order.len();
        seen[start] = mark;
        order.push(start as u32);
        while next < order.len() {
            let node = order[next] as usize;
            next += 1;
            for &other in &neighbors[node] {
                if seen[other as usize] < mark {
                    seen[other as usize] = mark;
                    order.push(other);
                }
            }
        }
    };
    let mut is_done = vec![false; count];
    for start in 0..count {
        if is_done[start] {
            continue;
        }
        let mut trial = Vec::new();
        search(start, 1, &mut trial);
        let far = trial[trial.len() - 1] as usize;
        let first = order.len();
        search(far, 2, &mut order);
        order[first..]
            .iter()
            .for_each(|&n| is_done[n as usize] = true);
    }
    order
}

/// Groups of nodes that become nodes of the next coarser grid.
struct Aggregates {
    count: usize,
    /// The group of each node, or `u32::MAX` if it needs none.
    group: Vec<u32>,
}

/// Scales the unknowns of all nodes in the same way so that couplings in both directions
/// have similar sizes, and returns the factors.
///
/// Otherwise, tiny errors of one kind of unknown can hide those of all others.
fn balance(matrix: &mut BlockMatrix<f64>) -> Vec<f64> {
    /// One-sided couplings beyond this ratio say nothing about the size of the unknowns.
    const LARGEST_RATIO: f64 = 1e24;
    const STEPS: usize = 6;
    let size = matrix.shape[0];
    let mut squares = vec![0.0; size * size];
    for block in matrix.values.chunks_exact(size * size) {
        let pairs = squares.iter_mut().zip(block);
        pairs.for_each(|(square, value)| *square += value * value);
    }
    // The squares of the factors.
    let mut factors = vec![1.0_f64; size];
    for _ in 0..STEPS {
        for i in 0..size {
            let others = (0..size).filter(|&j| j != i);
            let from: f64 = others
                .clone()
                .map(|j| squares[j * size + i] * factors[j])
                .sum();
            let to: f64 = others.map(|j| squares[i * size + j] / factors[j]).sum();
            let ratio = from / to;
            if ratio > LARGEST_RATIO.recip() && ratio < LARGEST_RATIO {
                factors[i] = ratio.sqrt();
            }
        }
    }
    let factors: Vec<f64> = factors.iter().map(|factor| factor.sqrt()).collect();
    for block in matrix.values.chunks_exact_mut(size * size) {
        for (index, value) in block.iter_mut().enumerate() {
            *value *= factors[index / size] / factors[index % size];
        }
    }
    factors
}

/// How strongly each entry couples its nodes, compared to the diagonal.
///
/// Only couplings between unknowns of the same kind count, since the units of the others
/// have nothing in common.
fn strengths(matrix: &BlockMatrix<f64>) -> Vec<f32> {
    let size = matrix.shape[0];
    let rows = map(matrix.height(), |row| {
        let diagonal = matrix.diagonal(row);
        let own: Vec<f64> = (0..size)
            .map(|i| diagonal.map_or(0.0, |entry| matrix.block(entry)[i * size + i].abs()))
            .collect();
        let entries = matrix.row(row).map(|entry| {
            if diagonal == Some(entry) {
                return 0.0;
            }
            let block = matrix.block(entry);
            let relative = (0..size).filter(|&i| own[i] > 0.0 && block[i * size + i] != 0.0);
            let relative = relative.map(|i| (block[i * size + i] / own[i]).abs());
            // Nodes are only combined if this suits all of their unknowns.
            relative.reduce(f64::min).unwrap_or(0.0) as f32
        });
        entries.collect::<Vec<f32>>()
    });
    rows.concat()
}

fn aggregate(matrix: &BlockMatrix<f64>, weakness: f64) -> Aggregates {
    const NONE: u32 = u32::MAX;
    let count = matrix.height();
    let strengths = strengths(matrix);
    let strong = |row: usize| {
        let range = matrix.row(row);
        let own = &strengths[range.clone()];
        let limit = weakness as f32 * own.iter().fold(0.0, |a: f32, &b| a.max(b));
        let columns = matrix.columns[range].iter().zip(own);
        columns
            .filter(move |(_, s)| **s > limit)
            .map(|(&column, &s)| (column as usize, s))
    };
    let mut group = vec![NONE; count];
    let mut groups = 0;
    // Groups around nodes whose neighbors are all free.
    for row in 0..count {
        if group[row] != NONE {
            continue;
        }
        let mut neighbors = strong(row).peekable();
        // Nodes without any neighbors are solved on the finest grid.
        if neighbors.peek().is_none() || neighbors.any(|(n, _)| group[n] != NONE) {
            continue;
        }
        group[row] = groups;
        for (n, _) in strong(row) {
            group[n] = groups;
        }
        groups += 1;
    }
    // Other nodes join the group to which they are coupled most strongly.
    let first = group.clone();
    for row in 0..count {
        if first[row] == NONE {
            let joined = strong(row).filter(|&(n, _)| first[n] != NONE);
            if let Some((n, _)) = joined.max_by(|a, b| a.1.total_cmp(&b.1)) {
                group[row] = first[n];
            }
        }
    }
    // What is left forms groups of its own.
    for row in 0..count {
        if group[row] != NONE || strong(row).next().is_none() {
            continue;
        }
        group[row] = groups;
        for (n, _) in strong(row) {
            if group[n] == NONE {
                group[n] = groups;
            }
        }
        groups += 1;
    }
    Aggregates {
        count: groups as usize,
        group,
    }
}

/// An interpolation that reproduces the modes on each aggregate, and the modes in terms of
/// the coarse unknowns.
fn interpolate(
    aggregates: &Aggregates,
    modes: &[f64],
    size: usize,
    count: usize,
) -> (BlockMatrix<f64>, Vec<f64>) {
    let mut members: Vec<Vec<u32>> = vec![Vec::new(); aggregates.count];
    for (node, &group) in aggregates.group.iter().enumerate() {
        if group != u32::MAX {
            members[group as usize].push(node as u32);
        }
    }
    let bases = map(aggregates.count, |group| {
        let members = &members[group];
        let rows = members.len() * size;
        // Column by column.
        let mut basis = vec![0.0; rows * count];
        for (m, &node) in members.iter().enumerate() {
            let source = &modes[node as usize * size * count..][..size * count];
            for i in 0..size {
                for j in 0..count {
                    basis[j * rows + m * size + i] = source[i * count + j];
                }
            }
        }
        let triangular = orthonormalize(&mut basis, rows, count);
        (basis, triangular)
    });
    let mut starts = vec![0];
    let mut columns = Vec::new();
    let mut place = vec![0u32; aggregates.group.len()];
    for members in &members {
        for (m, &node) in members.iter().enumerate() {
            place[node as usize] = m as u32;
        }
    }
    let mut values = Vec::new();
    for (node, &group) in aggregates.group.iter().enumerate() {
        if group != u32::MAX {
            columns.push(group);
            let basis = &bases[group as usize].0;
            let rows = members[group as usize].len() * size;
            for j in 0..count {
                let first = j * rows + place[node] as usize * size;
                values.extend_from_slice(&basis[first..first + size]);
            }
        }
        starts.push(columns.len());
    }
    let prolongation = BlockMatrix {
        shape: [size, count],
        width: aggregates.count,
        starts,
        columns,
        values,
    };
    let coarse = bases.into_iter().flat_map(|(_, triangular)| triangular);
    (prolongation, coarse.collect())
}

/// Makes the columns of a matrix orthonormal and returns the triangular factor row by row.
/// Columns that depend on earlier ones become zero.
fn orthonormalize(basis: &mut [f64], rows: usize, count: usize) -> Vec<f64> {
    let mut triangular = vec![0.0; count * count];
    for j in 0..count {
        let (known, rest) = basis.split_at_mut(j * rows);
        let column = &mut rest[..rows];
        let before = column.iter().map(|x| x * x).sum::<f64>().sqrt();
        for _ in 0..2 {
            for (i, other) in known.chunks_exact(rows).enumerate() {
                let part: f64 = other.iter().zip(&*column).map(|(a, b)| a * b).sum();
                triangular[i * count + j] += part;
                let pairs = column.iter_mut().zip(other);
                pairs.for_each(|(x, o)| *x -= part * o);
            }
        }
        let length = column.iter().map(|x| x * x).sum::<f64>().sqrt();
        if length > 1e-8 * before && length > 0.0 {
            triangular[j * count + j] = length;
            column.iter_mut().for_each(|x| *x /= length);
        } else {
            column.fill(0.0);
        }
    }
    triangular
}

/// Gives coarse unknowns without a mode an equation of their own.
fn fill_empty(matrix: &mut BlockMatrix<f64>) {
    let size = matrix.shape[0];
    for row in 0..matrix.height() {
        let Some(diagonal) = matrix.diagonal(row) else {
            continue;
        };
        for i in 0..size {
            let entries = matrix.row(row);
            let is_empty = entries
                .clone()
                .all(|entry| (0..size).all(|j| matrix.block(entry)[j * size + i] == 0.0));
            if is_empty {
                matrix.values[diagonal * size * size + i * size + i] = 1.0;
            }
        }
    }
}

/// A matrix without its zeros.
fn expand(matrix: &BlockMatrix<f64>) -> CsrMatrix {
    let size = matrix.shape[0];
    let mut starts = vec![0];
    let (mut columns, mut values) = (Vec::new(), Vec::new());
    for row in 0..matrix.height() {
        for i in 0..size {
            for entry in matrix.row(row) {
                for j in 0..size {
                    let value = matrix.block(entry)[j * size + i];
                    let column = matrix.columns[entry] as usize;
                    if value != 0.0 || column == row {
                        columns.push((column * size + j) as u32);
                        values.push(value);
                    }
                }
            }
            starts.push(columns.len());
        }
    }
    let mut result = CsrMatrix::from_pattern(starts, columns);
    result.values_mut().copy_from_slice(&values);
    result
}

/// Divides the nodes of a grid into compact parts that cut as few strong couplings as
/// possible. The next coarser grid tells how strong they are over longer distances.
fn divide(coarse: &BlockMatrix<f64>, aggregates: &Aggregates) -> Vec<Vec<u32>> {
    /// A group that may join the current part, ordered by its couplings to it.
    #[derive(PartialEq)]
    struct Candidate(f32, u32);
    impl Eq for Candidate {}
    impl Ord for Candidate {
        fn cmp(&self, other: &Self) -> std::cmp::Ordering {
            self.0.total_cmp(&other.0).then(other.1.cmp(&self.1))
        }
    }
    impl PartialOrd for Candidate {
        fn partial_cmp(&self, other: &Self) -> Option<std::cmp::Ordering> {
            Some(self.cmp(other))
        }
    }
    const NONE: u32 = u32::MAX;
    let strengths = strengths(coarse);
    let mut members: Vec<Vec<u32>> = vec![Vec::new(); aggregates.count];
    let mut single = Vec::new();
    for (node, &group) in aggregates.group.iter().enumerate() {
        match group {
            NONE => single.push(node as u32),
            group => members[group as usize].push(node as u32),
        }
    }
    let mut is_taken = vec![false; aggregates.count];
    let mut coupling = vec![0.0f32; aggregates.count];
    let mut parts: Vec<Vec<u32>> = Vec::new();
    let mut heap = BinaryHeap::new();
    let mut part: Vec<u32> = Vec::new();
    let mut seed = 0;
    loop {
        // What remains at the edge of a part is a good place for the next one to start.
        let next = std::iter::from_fn(|| heap.pop()).find(|c: &Candidate| !is_taken[c.1 as usize]);
        let group = match next {
            Some(Candidate(_, group)) => group as usize,
            None => {
                while seed < is_taken.len() && is_taken[seed] {
                    seed += 1;
                }
                if seed == is_taken.len() {
                    break;
                }
                seed
            }
        };
        if part.len() >= NODES_PER_PART {
            parts.push(std::mem::take(&mut part));
            for Candidate(_, group) in heap.drain() {
                coupling[group as usize] = 0.0;
            }
            coupling[group] = 0.0;
        }
        is_taken[group] = true;
        part.extend(&members[group]);
        for entry in coarse.row(group) {
            let other = coarse.columns[entry] as usize;
            if !is_taken[other] {
                coupling[other] += strengths[entry];
                heap.push(Candidate(coupling[other], other as u32));
            }
        }
    }
    part.extend(single);
    if !part.is_empty() {
        parts.push(part);
    }
    parts
}

/// Incomplete factors of parts of a matrix, which remove errors that change quickly.
struct Smoother {
    size: usize,
    parts: Vec<Part>,
    /// The position of each node when the parts are put one after the other.
    places: Vec<u32>,
}

struct Part {
    nodes: Vec<u32>,
    /// The factors, with the inverses of the diagonal blocks.
    factors: BlockMatrix<f32>,
    diagonal: Vec<usize>,
}

impl Smoother {
    /// Strengthens the diagonal until the smoother does not amplify any errors.
    ///
    /// Otherwise, couplings that the factors leave out can do so on very flat cells.
    fn stable(
        matrix: &BlockMatrix<f64>,
        compact: &BlockMatrix<f32>,
        parts: &[Vec<u32>],
    ) -> Result<Self, ZeroPivot> {
        for excess in EXCESSES {
            let smoother = Smoother::new(matrix, parts, excess)?;
            if smoother.growth(compact) < 1.0 {
                return Ok(smoother);
            }
        }
        Smoother::new(matrix, parts, LARGEST_EXCESS)
    }

    /// How much errors grow in a step after several ones.
    fn growth(&self, matrix: &BlockMatrix<f32>) -> f64 {
        const STEPS: usize = 5;
        let count = matrix.height() * self.size;
        // Numbers without any pattern.
        let mut x: Vec<f32> = (0..count).map(|i| (i as f32 * 0.37).sin()).collect();
        let mut sizes = [0.0; STEPS];
        for size in &mut sizes {
            let mut image = vec![0.0; count];
            matrix.residual(&x, None, &mut image);
            add(&mut x, -1.0, &self.solve(&image));
            *size = product(&x, &x).sqrt();
        }
        sizes[STEPS - 1] / sizes[STEPS - 2]
    }

    fn new(matrix: &BlockMatrix<f64>, parts: &[Vec<u32>], excess: f64) -> Result<Self, ZeroPivot> {
        let parts = map(parts.len(), |index| {
            Part::new(matrix, &parts[index], excess)
        });
        let parts: Vec<Part> = parts.into_iter().collect::<Result<_, _>>()?;
        let mut places = vec![0; matrix.height()];
        for (place, &node) in parts.iter().flat_map(|part| &part.nodes).enumerate() {
            places[node as usize] = place as u32;
        }
        Ok(Smoother {
            size: matrix.shape[0],
            parts,
            places,
        })
    }

    fn solve(&self, b: &[f32]) -> Vec<f32> {
        let size = self.size;
        let mut solution = vec![0.0; b.len()];
        let mut rest = solution.as_mut_slice();
        let mut pieces = Vec::with_capacity(self.parts.len());
        for part in &self.parts {
            let (piece, others) = rest.split_at_mut(part.nodes.len() * size);
            pieces.push(Mutex::new(piece));
            rest = others;
        }
        run(self.parts.len(), &|index| {
            let mut piece = pieces[index].lock().expect("each part is used once");
            let part = &self.parts[index];
            for (target, &node) in piece.chunks_exact_mut(size).zip(&part.nodes) {
                target.copy_from_slice(&b[node as usize * size..][..size]);
            }
            part.solve(&mut piece);
        });
        drop(pieces);
        let mut x = vec![0.0; b.len()];
        for_each_part(&mut x, 4096 * size, |first, part| {
            let places = &self.places[first / size..];
            for (target, &place) in part.chunks_exact_mut(size).zip(places) {
                target.copy_from_slice(&solution[place as usize * size..][..size]);
            }
        });
        x
    }
}

impl Part {
    fn new(matrix: &BlockMatrix<f64>, members: &[u32], excess: f64) -> Result<Self, ZeroPivot> {
        let size = matrix.shape[0];
        let square = size * size;
        let mut sorted = members.to_vec();
        sorted.sort_unstable();
        // Neighbors first, so that few couplings are missing in the factors.
        let neighbors: Vec<Vec<u32>> = sorted
            .iter()
            .map(|&node| {
                let columns = matrix.columns[matrix.row(node as usize)].iter();
                let places = columns.filter_map(|column| sorted.binary_search(column).ok());
                places.map(|place| place as u32).collect()
            })
            .collect();
        let order = breadth_first(&neighbors);
        let mut position = vec![0u32; order.len()];
        for (new, &old) in order.iter().enumerate() {
            position[old as usize] = new as u32;
        }
        let mut factors = BlockMatrix {
            shape: matrix.shape,
            width: order.len(),
            starts: vec![0],
            columns: Vec::new(),
            values: Vec::<f64>::new(),
        };
        let mut diagonal = Vec::with_capacity(order.len());
        let mut row_entries: Vec<(u32, usize)> = Vec::new();
        for (row, &old) in order.iter().enumerate() {
            let node = sorted[old as usize] as usize;
            row_entries.clear();
            let columns = matrix.row(node).filter_map(|entry| {
                let place = sorted.binary_search(&matrix.columns[entry]).ok()?;
                Some((position[place], entry))
            });
            row_entries.extend(columns);
            row_entries.sort_unstable();
            for &(column, entry) in &row_entries {
                if column as usize == row {
                    diagonal.push(factors.columns.len());
                }
                factors.columns.push(column);
                factors.values.extend_from_slice(matrix.block(entry));
                if column as usize == row {
                    let block = factors.values.len() - square;
                    let diagonal = factors.values[block..].iter_mut().step_by(size + 1);
                    diagonal.for_each(|value| *value *= 1.0 + excess);
                }
            }
            factors.starts.push(factors.columns.len());
            if diagonal.len() <= row {
                return Err(ZeroPivot { row: node });
            }
        }
        let nodes: Vec<u32> = order.iter().map(|&old| sorted[old as usize]).collect();
        let mut places = vec![usize::MAX; nodes.len()];
        let mut factor = vec![0.0; square];
        for row in 0..nodes.len() {
            let range = factors.row(row);
            for entry in range.clone() {
                places[factors.columns[entry] as usize] = entry;
            }
            for entry in range.start..diagonal[row] {
                let pivot = factors.columns[entry] as usize;
                factor.fill(0.0);
                let inverse = factors.block(diagonal[pivot]);
                add_product(factors.block(entry), inverse, [size; 3], &mut factor);
                factors.values[entry * square..][..square].copy_from_slice(&factor);
                factor.iter_mut().for_each(|value| *value = -*value);
                // The rows of pivots come before this one.
                let (known, own) = factors.values.split_at_mut(range.start * square);
                for other in diagonal[pivot] + 1..factors.starts[pivot + 1] {
                    let place = places[factors.columns[other] as usize];
                    if place != usize::MAX {
                        let source = &known[other * square..][..square];
                        let target = &mut own[(place - range.start) * square..][..square];
                        add_product(&factor, source, [size; 3], target);
                    }
                }
            }
            let block = &mut factors.values[diagonal[row] * square..][..square];
            let node = nodes[row] as usize;
            invert(block, size).map_err(|_| ZeroPivot { row: node })?;
            for entry in range {
                places[factors.columns[entry] as usize] = usize::MAX;
            }
        }
        Ok(Part {
            nodes,
            factors: BlockMatrix {
                values: factors.values.iter().map(|&value| value as f32).collect(),
                shape: factors.shape,
                width: factors.width,
                starts: factors.starts,
                columns: factors.columns,
            },
            diagonal,
        })
    }

    fn solve(&self, x: &mut [f32]) {
        let size = self.factors.shape[0];
        let factors = &self.factors;
        let mut target = vec![0.0; size];
        vectorized(|| {
            for (row, &diagonal) in self.diagonal.iter().enumerate() {
                let (known, rest) = x.split_at_mut(row * size);
                factors.add_entries(
                    factors.starts[row]..diagonal,
                    known,
                    &mut rest[..size],
                    -1.0,
                );
            }
            for (row, &diagonal) in self.diagonal.iter().enumerate().rev() {
                target.copy_from_slice(&x[row * size..][..size]);
                factors.add_entries(diagonal + 1..factors.starts[row + 1], x, &mut target, -1.0);
                x[row * size..][..size].copy_from_slice(&target);
                target.fill(0.0);
                factors.add_entries(diagonal..diagonal + 1, x, &mut target, 1.0);
                x[row * size..][..size].copy_from_slice(&target);
            }
        });
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{GmresOptions, gmres};

    /// Diffusion and flow on a grid of cubes, with several coupled unknowns per node.
    fn grid(n: usize, size: usize, axes: [f64; 3], flow: f64) -> (CsrMatrix, Nodes) {
        let mut starts = vec![0];
        let (mut columns, mut values) = (Vec::new(), Vec::new());
        for node in 0..n * n * n {
            let place = [node % n, node / n % n, node / (n * n)];
            for i in 0..size {
                let mut row: Vec<(usize, f64)> = Vec::new();
                let mut diagonal = 0.0;
                for (axis, step) in [1, n, n * n].into_iter().enumerate() {
                    let swirl = [1.0, 0.7, -0.4][axis] * flow;
                    for (is_inside, other, wind) in [
                        (place[axis] > 0, node.wrapping_sub(step), swirl.max(0.0)),
                        (place[axis] + 1 < n, node + step, (-swirl).max(0.0)),
                    ] {
                        diagonal += axes[axis] + wind;
                        if is_inside {
                            row.push((other * size + i, -axes[axis] - wind));
                        }
                    }
                }
                for j in 0..size {
                    let coupling = if i == j {
                        diagonal
                    } else {
                        0.1 * (i as f64 - j as f64)
                    };
                    row.push((node * size + j, coupling));
                }
                row.sort_unstable_by_key(|entry| entry.0);
                columns.extend(row.iter().map(|entry| entry.0 as u32));
                values.extend(row.iter().map(|entry| entry.1));
                starts.push(columns.len());
            }
        }
        let mut matrix = CsrMatrix::from_pattern(starts, columns);
        matrix.values_mut().copy_from_slice(&values);
        let total = n * n * n * size;
        let mut modes = vec![0.0; total * size];
        (0..total).for_each(|i| modes[i * size + i % size] = 1.0);
        let nodes = Nodes {
            size,
            unknowns: (0..total as u32).collect(),
            mode_count: size,
            modes,
        };
        (matrix, nodes)
    }

    fn iterations(problem: &(CsrMatrix, Nodes)) -> usize {
        let (matrix, nodes) = problem;
        let options = MultigridOptions::default();
        let start = std::time::Instant::now();
        let grids = Multigrid::new(matrix, nodes, &options).unwrap();
        let setup = start.elapsed();
        let exact: Vec<f64> = (0..matrix.size())
            .map(|i| (i as f64 * 0.37).sin())
            .collect();
        let mut b = vec![0.0; exact.len()];
        matrix.multiply(&exact, &mut b);
        let mut x = vec![0.0; exact.len()];
        let options = GmresOptions {
            tolerance: 1e-9,
            max_iterations: 200,
            restart: 40,
        };
        let start = std::time::Instant::now();
        let outcome = gmres(matrix, &grids, &b, &mut x, &options);
        println!(
            "{} unknowns, {} grids, complexity {:.2}, setup {setup:.2?}, {} iterations {:.2?}",
            matrix.size(),
            grids.level_count(),
            grids.complexity(),
            outcome.iterations,
            start.elapsed()
        );
        assert!(outcome.converged);
        outcome.iterations
    }

    #[test]
    fn iterations_hardly_depend_on_the_size() {
        for (axes, flow) in [
            ([1.0; 3], 0.0),
            // Flat cells couple much more strongly across.
            ([1.0, 1.0, 1000.0], 0.0),
            ([1.0; 3], 10.0),
        ] {
            let counts = [12, 40].map(|n| iterations(&grid(n, 2, axes, flow)));
            assert!(counts[1] <= counts[0] + 10 && counts[1] < 30, "{counts:?}");
        }
    }

    #[test]
    fn units_of_the_unknowns_do_not_matter() {
        let same = grid(16, 2, [1.0, 1.0, 100.0], 3.0);
        let (mut matrix, nodes) = grid(16, 2, [1.0, 1.0, 100.0], 3.0);
        let unit = |index: usize| [1.0, 1e5][index % 2];
        for row in 0..matrix.size() {
            let (columns, values) = matrix.row_mut(row);
            for (&column, value) in columns.iter().zip(values) {
                *value *= unit(row) / unit(column as usize);
            }
        }
        let counts = [same, (matrix, nodes)].map(|problem| iterations(&problem));
        assert!(counts[1] <= counts[0] + 3, "{counts:?}");
    }

    #[test]
    #[ignore = "benchmark"]
    fn benchmark() {
        for (n, size) in [(100, 1), (60, 5)] {
            iterations(&grid(n, size, [1.0; 3], 0.0));
            iterations(&grid(n, size, [1.0, 1.0, 1000.0], 3.0));
        }
    }
}
