//! Sparse direct solver.

use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::{Arc, Condvar, Mutex};
use std::thread;

use crate::dense::{Pivoting, factorize, thread_count};
use crate::ordering::{Graph, nested_dissection};
use crate::{CsrMatrix, Preconditioner};

/// LU factorization of a sparse matrix by the multifrontal method.
///
/// Unknowns without a usable pivot are eliminated later than planned. Pivots
/// that are still too small in the end are replaced and counted; use the
/// factorization as a preconditioner to correct for that and for rounding errors.
pub struct SparseLu {
    analysis: Analysis,
    fronts: Vec<Front>,
    replaced_pivots: usize,
}

/// The factorized part of a dense matrix that eliminates a few unknowns at once.
#[derive(Default)]
struct Front {
    pivots: usize,
    /// Positions of the rows that may contain pivots, before any exchange.
    sources: Vec<u32>,
    /// Positions of all columns, starting with those of the pivots.
    columns: Vec<u32>,
    /// Rows of the pivots over all columns, containing `U` and part of `L`.
    upper: Vec<f64>,
    /// Remaining rows over the pivot columns.
    lower: Vec<f64>,
    exchanges: Vec<usize>,
}

/// First position, number of pivots, and later positions of a front.
type FrontStructure = (usize, usize, Vec<u32>);

/// How a matrix is best factorized, which only depends on where it has entries.
///
/// This takes a considerable part of the time, so it pays off to use it again for
/// similar matrices.
#[derive(Clone)]
pub struct Analysis(Arc<Symbolic>);

/// Structure of the elimination, independent of the values.
struct Symbolic {
    /// A number that differs between matrices with different entries.
    fingerprint: u64,
    /// Original index of each position of the elimination order.
    order: Vec<usize>,
    fronts: Vec<FrontStructure>,
    /// The front that uses the result of each front.
    parents: Vec<Option<usize>>,
}

const NONE: usize = usize::MAX;

/// Fronts are merged if that stores at most this fraction of additional zeros.
const MERGE_FRACTION: f64 = 0.15;
/// Fronts with fewer pivots than this are merged more eagerly.
const SMALL_FRONT: usize = 16;

/// Unknowns without a usable diagonal entry, such as a pressure.
fn weak_diagonal(matrix: &CsrMatrix) -> Vec<bool> {
    let size = matrix.size();
    let largest = (0..size)
        .map(|row| matrix.get(row, row).abs())
        .fold(0.0, f64::max);
    (0..size)
        .map(|row| matrix.get(row, row).abs() <= 1e-12 * largest)
        .collect()
}

/// Combines the positions of all entries and the unknowns with a weak diagonal.
fn fingerprint(matrix: &CsrMatrix, weak: &[bool]) -> u64 {
    // The hash function of Fowler, Noll and Vo, for numbers instead of bytes.
    const PRIME: u64 = 0x0100_0000_01b3;
    let mut hash: u64 = 0xcbf2_9ce4_8422_2325;
    let mut include = |number: u64| hash = (hash ^ number).wrapping_mul(PRIME).rotate_left(23);
    for (row, &weak) in weak.iter().enumerate() {
        include(u64::from(weak) << 40 | matrix.row_range(row).len() as u64);
    }
    for &column in matrix.columns() {
        include(u64::from(column));
    }
    hash
}

impl Analysis {
    /// Analyzes a matrix, or returns `known` if it fits.
    pub fn new(matrix: &CsrMatrix, known: Option<&Analysis>) -> Self {
        let weak = weak_diagonal(matrix);
        let fingerprint = fingerprint(matrix, &weak);
        match known.filter(|known| known.0.fingerprint == fingerprint) {
            Some(known) => known.clone(),
            None => Analysis(Arc::new(Symbolic::new(matrix, &weak, fingerprint))),
        }
    }
}

impl Symbolic {
    fn new(matrix: &CsrMatrix, weak: &[bool], fingerprint: u64) -> Self {
        let size = matrix.size();
        let graph = Graph::new(matrix);
        let order = nested_dissection(&graph, weak);
        let (order, parents) = postorder(&graph, order);
        let mut positions = vec![0u32; size];
        for (position, &vertex) in order.iter().enumerate() {
            positions[vertex] = position as u32;
        }

        // Structure of each column below the diagonal, merged into fronts.
        let mut fronts: Vec<FrontStructure> = Vec::new();
        let mut children: Vec<Vec<usize>> = vec![Vec::new(); size];
        // The fronts are built in postorder, so the last front of a subtree is on top.
        // Each one comes with the number of unnecessary zeros it stores.
        let mut stack: Vec<(FrontStructure, usize)> = Vec::new();
        let mut marks = vec![NONE; size];
        for (position, &parent) in parents.iter().enumerate() {
            if parent != NONE {
                children[parent].push(position);
            }
        }
        for position in 0..size {
            let mut structure: Vec<u32> = Vec::new();
            marks[position] = position;
            let mut add = |other: u32, structure: &mut Vec<u32>| {
                if other as usize > position
                    && std::mem::replace(&mut marks[other as usize], position) != position
                {
                    structure.push(other);
                }
            };
            for &n in graph.neighbors(order[position]) {
                add(positions[n as usize], &mut structure);
            }
            let child_count = children[position].len();
            for (front, _) in &stack[stack.len() - child_count..] {
                for &other in &front.2 {
                    add(other, &mut structure);
                }
            }
            structure.sort_unstable();
            let mut first = position;
            let mut pivots = 1;
            let mut zeros = 0;
            // Merge with children that end directly before this front.
            for _ in 0..child_count {
                let (child, child_zeros) = stack.pop().expect("every child has a front");
                let (child_first, child_pivots, child_rest) = child;
                let is_adjacent = child_first + child_pivots == first;
                // Adding up the zeros keeps many small losses from accumulating.
                let missing = pivots + structure.len() - child_rest.len();
                let merged_zeros = zeros + child_zeros + child_pivots * missing;
                let merged_pivots = child_pivots + pivots;
                let stored = merged_pivots * (merged_pivots + structure.len());
                let small = merged_pivots < SMALL_FRONT;
                let limit = if small { 0.5 } else { MERGE_FRACTION };
                if is_adjacent && merged_zeros as f64 <= limit * stored as f64 {
                    zeros = merged_zeros;
                    first = child_first;
                    pivots += child_pivots;
                } else {
                    fronts.push((child_first, child_pivots, child_rest));
                }
            }
            stack.push(((first, pivots, structure), zeros));
        }
        fronts.extend(stack.into_iter().map(|(front, _)| front));
        fronts.sort_unstable_by_key(|front| front.0);

        let mut front_of = vec![0; size];
        for (index, &(first, pivots, _)) in fronts.iter().enumerate() {
            front_of[first..first + pivots].fill(index);
        }
        let parents = fronts
            .iter()
            .map(|(_, _, rest)| rest.first().map(|&next| front_of[next as usize]))
            .collect();
        Symbolic {
            fingerprint,
            order,
            fronts,
            parents,
        }
    }
}

/// Computes the elimination tree and reorders it so that subtrees are contiguous.
///
/// Returns the new order and the parent of each position, or `NONE`.
fn postorder(graph: &Graph, order: Vec<usize>) -> (Vec<usize>, Vec<usize>) {
    let size = order.len();
    let mut positions = vec![0; size];
    for (position, &vertex) in order.iter().enumerate() {
        positions[vertex] = position;
    }
    let mut parents = vec![NONE; size];
    // Shortcuts to the current roots of the subtrees.
    let mut ancestors = vec![NONE; size];
    for (position, &vertex) in order.iter().enumerate() {
        for &n in graph.neighbors(vertex) {
            let mut current = positions[n as usize];
            while current < position {
                let next = std::mem::replace(&mut ancestors[current], position);
                if next == NONE {
                    parents[current] = position;
                    break;
                }
                current = next;
            }
        }
    }
    let mut children: Vec<Vec<usize>> = vec![Vec::new(); size];
    let mut roots = Vec::new();
    for (position, &parent) in parents.iter().enumerate() {
        match parent {
            NONE => roots.push(position),
            _ => children[parent].push(position),
        }
    }
    let mut sequence = Vec::with_capacity(size);
    let mut stack: Vec<usize> = roots;
    // Visiting parents before children gives the reversed postorder.
    while let Some(position) = stack.pop() {
        sequence.push(position);
        stack.extend(&children[position]);
    }
    sequence.reverse();
    let mut renumbered = vec![0; size];
    for (new, &old) in sequence.iter().enumerate() {
        renumbered[old] = new;
    }
    let new_order = sequence.iter().map(|&old| order[old]).collect();
    let new_parents = sequence
        .iter()
        .map(|&old| match parents[old] {
            NONE => NONE,
            parent => renumbered[parent],
        })
        .collect();
    (new_order, new_parents)
}

/// Rows and values that a front passes on to its parent.
struct Contribution {
    positions: Vec<u32>,
    /// The number of positions, at the start, that should have been eliminated.
    delayed: usize,
    values: Vec<f64>,
}

struct Workspace {
    /// Row of each position in the current front.
    local: Vec<usize>,
}

impl SparseLu {
    pub fn new(matrix: &CsrMatrix) -> Self {
        Self::with_threads(matrix, thread_count())
    }

    /// Factorizes a matrix that has been analyzed.
    pub fn with_analysis(matrix: &CsrMatrix, analysis: &Analysis) -> Self {
        Self::factorize(matrix, analysis, thread_count())
    }

    /// Factorizes the matrix with a limited number of threads.
    pub fn with_threads(matrix: &CsrMatrix, threads: usize) -> Self {
        Self::factorize(matrix, &Analysis::new(matrix, None), threads)
    }

    fn factorize(matrix: &CsrMatrix, analysis: &Analysis, threads: usize) -> Self {
        let symbolic = &*analysis.0;
        let size = matrix.size();
        let mut positions = vec![0u32; size];
        for (position, &vertex) in symbolic.order.iter().enumerate() {
            positions[vertex] = position as u32;
        }
        let largest = matrix.values().iter().fold(0.0, |a: f64, b| a.max(b.abs()));
        let smallest = f64::EPSILON.sqrt() * largest.max(f64::MIN_POSITIVE);
        let transposed = transpose_structure(matrix);

        let count = symbolic.fronts.len();
        let mut children = vec![Vec::new(); count];
        for (index, parent) in symbolic.parents.iter().enumerate() {
            if let Some(parent) = parent {
                children[*parent].push(index);
            }
        }
        let pending: Vec<AtomicUsize> =
            children.iter().map(|c| AtomicUsize::new(c.len())).collect();
        let contributions: Vec<Mutex<Option<Contribution>>> =
            (0..count).map(|_| Mutex::new(None)).collect();
        let results: Vec<Mutex<Front>> = (0..count).map(|_| Mutex::new(Front::default())).collect();
        let replaced = AtomicUsize::new(0);
        let ready: Vec<usize> = (0..count)
            .rev()
            .filter(|&i| children[i].is_empty())
            .collect();
        let queue = Mutex::new((ready, count));
        let changed = Condvar::new();

        let process = |index: usize, workspace: &mut Workspace, threads: usize| {
            let (first, pivots, rest) = &symbolic.fronts[index];
            let (first, pivots) = (*first, *pivots);
            let received: Vec<Contribution> = children[index]
                .iter()
                .map(|&child| {
                    contributions[child]
                        .lock()
                        .expect("no thread panics while holding the lock")
                        .take()
                        .expect("children are finished first")
                })
                .collect();
            let mut columns: Vec<u32> = (first..first + pivots).map(|p| p as u32).collect();
            for contribution in &received {
                columns.extend(&contribution.positions[..contribution.delayed]);
            }
            let candidates = columns.len();
            columns.extend(rest);
            let width = columns.len();
            let mut front = vec![0.0; width * width];
            let local = &mut workspace.local;
            for (i, &position) in columns.iter().enumerate() {
                local[position as usize] = i;
            }
            for i in 0..pivots {
                let vertex = symbolic.order[first + i];
                let (columns, values) = matrix.row(vertex);
                for (&column, &value) in columns.iter().zip(values) {
                    let position = positions[column as usize] as usize;
                    if position >= first {
                        front[i * width + local[position]] += value;
                    }
                }
                // Entries in the same column but in rows that are eliminated later.
                for &(row, entry) in transposed.column(vertex) {
                    let position = positions[row as usize] as usize;
                    if position >= first + pivots {
                        front[local[position] * width + i] += matrix.values()[entry];
                    }
                }
            }
            for contribution in received {
                let n = contribution.positions.len();
                for (row, values) in contribution
                    .positions
                    .iter()
                    .zip(contribution.values.chunks(n))
                {
                    let row = &mut front[local[*row as usize] * width..][..width];
                    for (&column, value) in contribution.positions.iter().zip(values) {
                        row[local[column as usize]] += value;
                    }
                }
            }
            let sources = columns[..candidates].to_vec();
            let pivoting = Pivoting {
                smallest,
                can_delay: !rest.is_empty(),
                threads,
            };
            let result = factorize(&mut front, width, &mut columns[..candidates], &pivoting);
            replaced.fetch_add(result.replaced, Ordering::Relaxed);
            let pivots = result.eliminated;
            let remaining = width - pivots;
            let mut lower = Vec::with_capacity(remaining * pivots);
            let mut values = Vec::with_capacity(remaining * remaining);
            for row in front[pivots * width..].chunks_exact(width) {
                lower.extend_from_slice(&row[..pivots]);
                values.extend_from_slice(&row[pivots..]);
            }
            front.truncate(pivots * width);
            front.shrink_to_fit();
            if !rest.is_empty() {
                let contribution = Contribution {
                    positions: columns[pivots..].to_vec(),
                    delayed: candidates - pivots,
                    values,
                };
                *contributions[index]
                    .lock()
                    .expect("no thread panics while holding the lock") = Some(contribution);
            }
            *results[index]
                .lock()
                .expect("no thread panics while holding the lock") = Front {
                pivots,
                sources,
                columns,
                upper: front,
                lower,
                exchanges: result.exchanges,
            };
        };

        // Independent subtrees run in parallel; when few are left, the threads
        // are used within the large fronts instead.
        let worker = || {
            let mut workspace = Workspace {
                local: vec![0; size],
            };
            loop {
                let (index, available) = {
                    let mut state = queue.lock().expect("no thread panics with the lock");
                    loop {
                        if state.1 == 0 {
                            return;
                        }
                        if let Some(index) = state.0.pop() {
                            break (index, state.0.len() + 1);
                        }
                        state = changed.wait(state).expect("no thread panics with the lock");
                    }
                };
                process(index, &mut workspace, (threads / available).max(1));
                let mut state = queue.lock().expect("no thread panics with the lock");
                state.1 -= 1;
                if let Some(parent) = symbolic.parents[index]
                    && pending[parent].fetch_sub(1, Ordering::AcqRel) == 1
                {
                    state.0.push(parent);
                }
                changed.notify_all();
            }
        };
        if size < 2000 || threads == 1 {
            worker();
        } else {
            thread::scope(|scope| {
                for _ in 0..threads {
                    scope.spawn(worker);
                }
            });
        }
        SparseLu {
            fronts: results
                .into_iter()
                .map(|front| front.into_inner().expect("all threads have finished"))
                .collect(),
            replaced_pivots: replaced.into_inner(),
            analysis: analysis.clone(),
        }
    }

    /// Number of pivots that were too small and had to be replaced.
    ///
    /// Many of them indicate a singular matrix.
    pub fn replaced_pivots(&self) -> usize {
        self.replaced_pivots
    }

    /// Number of stored values.
    pub fn entry_count(&self) -> usize {
        self.fronts
            .iter()
            .map(|front| front.upper.len() + front.lower.len())
            .sum()
    }
}

impl Preconditioner for SparseLu {
    fn apply(&self, x: &mut [f64]) {
        let mut y: Vec<f64> = self.analysis.0.order.iter().map(|&i| x[i]).collect();
        let mut work: Vec<f64> = Vec::new();
        for front in &self.fronts {
            let n = front.pivots;
            let width = front.columns.len();
            work.clear();
            work.extend(front.sources.iter().map(|&p| y[p as usize]));
            for (k, &other) in front.exchanges.iter().enumerate() {
                work.swap(k, other);
            }
            for i in 1..n {
                let row = &front.upper[i * width..][..i];
                work[i] -= crate::dot(row, &work[..i]);
            }
            for (value, &position) in work.iter().zip(&front.columns) {
                y[position as usize] = *value;
            }
            if n > 0 {
                let rows = front.lower.chunks_exact(n);
                for (row, &position) in rows.zip(&front.columns[n..]) {
                    y[position as usize] -= crate::dot(row, &work[..n]);
                }
            }
        }
        for front in self.fronts.iter().rev() {
            let (n, width) = (front.pivots, front.columns.len());
            work.clear();
            work.extend(front.columns.iter().map(|&p| y[p as usize]));
            for i in (0..n).rev() {
                let row = &front.upper[i * width..][..width];
                let sum = work[i] - crate::dot(&row[i + 1..], &work[i + 1..]);
                work[i] = sum / row[i];
            }
            for (value, &position) in work[..n].iter().zip(&front.columns) {
                y[position as usize] = *value;
            }
        }
        for (value, &i) in y.iter().zip(&self.analysis.0.order) {
            x[i] = *value;
        }
    }
}

/// Row index and entry index of the entries of each column.
struct Columns {
    starts: Vec<usize>,
    entries: Vec<(u32, usize)>,
}

impl Columns {
    fn column(&self, column: usize) -> &[(u32, usize)] {
        &self.entries[self.starts[column]..self.starts[column + 1]]
    }
}

fn transpose_structure(matrix: &CsrMatrix) -> Columns {
    let size = matrix.size();
    let mut starts = vec![0; size + 1];
    for &column in matrix.columns() {
        starts[column as usize + 1] += 1;
    }
    for i in 0..size {
        starts[i + 1] += starts[i];
    }
    let mut next = starts.clone();
    let mut entries = vec![(0, 0); matrix.entry_count()];
    for row in 0..size {
        for entry in matrix.row_range(row) {
            let column = matrix.columns()[entry] as usize;
            entries[next[column]] = (row as u32, entry);
            next[column] += 1;
        }
    }
    Columns { starts, entries }
}

#[cfg(test)]
pub(crate) mod tests {
    use super::*;
    use crate::norm;

    /// Builds a matrix from entries given in any order.
    pub(crate) fn matrix(size: usize, mut entries: Vec<(usize, usize, f64)>) -> CsrMatrix {
        entries.sort_unstable_by_key(|&(row, column, _)| (row, column));
        let mut starts = vec![0; size + 1];
        for &(row, _, _) in &entries {
            starts[row + 1] += 1;
        }
        for i in 0..size {
            starts[i + 1] += starts[i];
        }
        let columns = entries.iter().map(|e| e.1 as u32).collect();
        let mut matrix = CsrMatrix::from_pattern(starts, columns);
        for (row, column, value) in entries {
            matrix.add(row, column, value);
        }
        matrix
    }

    fn relative_error(matrix: &CsrMatrix) -> f64 {
        let size = matrix.size();
        let exact: Vec<f64> = (0..size).map(|i| 1.0 + (i as f64 * 0.7).sin()).collect();
        let mut x = vec![0.0; size];
        matrix.multiply(&exact, &mut x);
        SparseLu::new(matrix).apply(&mut x);
        let error: Vec<f64> = x.iter().zip(&exact).map(|(a, b)| a - b).collect();
        norm(&error) / norm(&exact)
    }

    #[test]
    fn solves_nonsymmetric_grids() {
        for n in [1, 2, 7, 70] {
            let mut entries = Vec::new();
            for i in 0..n * n {
                entries.push((i, i, 4.5));
                if i % n > 0 {
                    entries.push((i, i - 1, -1.6));
                    entries.push((i - 1, i, -0.4));
                }
                if i >= n {
                    entries.push((i, i - n, -1.0));
                    // The pattern itself is unsymmetric as well.
                    if i % 3 != 0 {
                        entries.push((i - n, i, -1.0));
                    }
                }
            }
            let error = relative_error(&matrix(n * n, entries));
            assert!(error < 1e-11, "size {n}: {error:e}");
        }
    }

    /// Darcy flow on a grid: fluxes through edges with one constraint per cell.
    ///
    /// The fluxes come first, those through vertical edges before the others.
    pub(crate) fn darcy(n: usize) -> CsrMatrix {
        let (horizontal, vertical) = ((n + 1) * n, n * (n + 1));
        let flux = horizontal + vertical;
        let mut entries: Vec<_> = (0..flux).map(|i| (i, i, 1.0 + (i % 7) as f64)).collect();
        for cell in 0..n * n {
            let (row, column) = (cell / n, cell % n);
            let left = row * (n + 1) + column;
            let lower = horizontal + cell;
            for (edge, sign) in [
                (left, -1.0),
                (left + 1, 1.0),
                (lower, -1.0),
                (lower + n, 1.0),
            ] {
                entries.push((flux + cell, edge, sign));
                entries.push((edge, flux + cell, sign));
            }
            entries.push((flux + cell, flux + cell, 0.0));
        }
        matrix(flux + n * n, entries)
    }

    #[test]
    fn solves_saddle_point_systems() {
        let error = relative_error(&darcy(30));
        assert!(error < 1e-10, "{error:e}");
    }

    #[test]
    fn unknowns_without_pivot_are_delayed() {
        // An antisymmetric matrix has no pivots on its diagonal.
        let n = 200;
        let mut entries = Vec::new();
        for i in 0..n {
            entries.push((i, i, 0.0));
            for step in [1, 7, 20] {
                if i + step < n {
                    let value = 1.0 + ((i * step) as f64).sin();
                    entries.push((i, i + step, value));
                    entries.push((i + step, i, -value));
                }
            }
        }
        let matrix = matrix(n, entries);
        assert_eq!(SparseLu::new(&matrix).replaced_pivots(), 0);
        let error = relative_error(&matrix);
        assert!(error < 1e-10, "{error:e}");
    }

    #[test]
    fn singular_matrix_has_replaced_pivots() {
        // A path without a fixed end.
        let n = 100;
        let mut entries = Vec::new();
        for i in 0..n {
            entries.push((i, i, if i == 0 || i == n - 1 { 1.0 } else { 2.0 }));
            if i > 0 {
                entries.push((i, i - 1, -1.0));
                entries.push((i - 1, i, -1.0));
            }
        }
        assert_eq!(SparseLu::new(&matrix(n, entries)).replaced_pivots(), 1);
    }

    /// Prints timings; run with `--ignored --nocapture`.
    #[test]
    #[ignore = "benchmark"]
    fn benchmark_three_dimensional_grid() {
        for n in [20, 30, 45] {
            let mut entries = Vec::new();
            for i in 0..n * n * n {
                entries.push((i, i, 6.1));
                for (stride, position) in [(1, i % n), (n, i / n % n), (n * n, i / (n * n))] {
                    if position > 0 {
                        entries.push((i, i - stride, -1.0));
                        entries.push((i - stride, i, -1.0));
                    }
                }
            }
            let matrix = matrix(n * n * n, entries);
            let start = std::time::Instant::now();
            let symbolic = Analysis::new(&matrix, None).0;
            let analysis = start.elapsed();
            let largest = symbolic.fronts.iter().map(|f| f.1 + f.2.len()).max();
            let start = std::time::Instant::now();
            let lu = SparseLu::new(&matrix);
            println!(
                "{n}^3: analysis {analysis:?}, all {:?}, {} entries, largest front {largest:?}",
                start.elapsed(),
                lu.entry_count()
            );
        }
    }
}
