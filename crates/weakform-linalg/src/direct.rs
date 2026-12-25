//! Sparse direct solver.

use std::ops::Range;
use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering};
use std::sync::{Arc, Mutex};

use weakform_kernels::{add_scaled, dot, for_each_chunk, help_while, map, run, thread_count};

use crate::dense::{BLOCK, Pivoting, factorize, factorize_symmetric};
use crate::ordering::{Graph, nested_dissection};
use crate::{CsrMatrix, Preconditioner};

/// LU factorization of a sparse matrix by the multifrontal method.
///
/// Unknowns without a usable pivot are eliminated later than planned. Pivots
/// that are still too small in the end are counted, and their unknowns become zero; use the
/// factorization as a preconditioner to correct for that and for rounding errors.
///
/// Matrices that are symmetric, apart from the signs of rows, are factorized as `L D Lᵀ` with
/// half of the memory and work, unless that needs unsuitable pivots.
pub struct SparseLu {
    analysis: Analysis,
    /// Fronts of each subtree, with positions that are numbers within the subtree.
    subtrees: Vec<Subtree>,
    /// The other fronts, which are close to the root.
    top: Vec<Front>,
    /// Numbers of the fronts in `top` that do not depend on each other, from those next to
    /// the subtrees up to the root.
    levels: Vec<Vec<usize>>,
    replaced_pivots: usize,
    scales: Scales,
}

/// Factors for the rows and columns of a matrix that bring the largest entry of each
/// close to one.
///
/// Otherwise pivots seem to be small only because a coupling elsewhere is strong. This alternates
/// between rows and columns.
struct Scales {
    rows: Vec<f64>,
    columns: Vec<f64>,
}

impl Scales {
    fn new(matrix: &CsrMatrix, transposed: &Columns) -> Self {
        const ROUNDS: usize = 3;
        let size = matrix.size();
        let mut scales = Scales {
            rows: vec![1.0; size],
            columns: vec![1.0; size],
        };
        let is_parallel = matrix.entry_count() > PARALLEL_SCALES;
        let tasks = if is_parallel { 4 * thread_count() } else { 1 };
        let length = size.div_ceil(tasks).max(1);
        for _ in 0..ROUNDS {
            let Scales { rows, columns } = &mut scales;
            for_each_chunk(rows, length, |index, part| {
                for (offset, scale) in part.iter_mut().enumerate() {
                    let (others, values) = matrix.row(index * length + offset);
                    let entries = others.iter().zip(values);
                    let sizes = entries.map(|(&j, value)| value.abs() * columns[j as usize]);
                    *scale = rounded_inverse(sizes.fold(0.0, f64::max));
                }
            });
            for_each_chunk(columns, length, |index, part| {
                for (offset, scale) in part.iter_mut().enumerate() {
                    let entries = transposed.column(index * length + offset).iter();
                    let sizes = entries.map(|&(i, entry)| {
                        matrix.values()[entry as usize].abs() * rows[i as usize]
                    });
                    *scale = rounded_inverse(sizes.fold(0.0, f64::max));
                }
            });
        }
        scales
    }
}

impl Scales {
    /// The same factors for rows and columns, but the rows get these signs.
    fn symmetric(matrix: &CsrMatrix, signs: &[f64]) -> Self {
        const ROUNDS: usize = 3;
        let size = matrix.size();
        let mut columns = vec![1.0; size];
        for _ in 0..ROUNDS {
            let sizes = largest_in_rows(matrix, &columns);
            for (scale, size) in columns.iter_mut().zip(sizes) {
                *scale *= rounded_inverse(size.sqrt());
            }
        }
        let rows = columns.iter().zip(signs).map(|(scale, sign)| scale * sign);
        Scales {
            rows: rows.collect(),
            columns,
        }
    }
}

/// The largest magnitude in each row of a matrix, which is scaled on both sides.
fn largest_in_rows(matrix: &CsrMatrix, scales: &[f64]) -> Vec<f64> {
    let largest = |row: usize, columns: &[u32], values: &[f64]| {
        let entries = columns.iter().zip(values);
        let sizes = entries.map(|(&column, value)| value.abs() * scales[column as usize]);
        scales[row] * sizes.fold(0.0, f64::max)
    };
    matrix.map_rows(largest)
}

/// Differences between opposite entries that are only rounding errors, compared to the
/// largest entries of their rows.
const ROUNDED_ASYMMETRY: f64 = 1e-11;

/// The signs of rows with which a matrix is symmetric, if there are any. `known` are signs
/// that may be right already.
fn find_signs(
    matrix: &CsrMatrix,
    transposed: &Columns,
    known: Option<&Arc<Vec<f64>>>,
) -> Option<Arc<Vec<f64>>> {
    let size = matrix.size();
    let sizes: Vec<f64> = largest_in_rows(matrix, &vec![1.0; size]);
    // Calls `check` with opposite entries until it returns false.
    let compare = |row: usize, check: &mut dyn FnMut(usize, f64, f64) -> bool| {
        let (columns, values) = matrix.row(row);
        let mut others = transposed.column(row).iter().peekable();
        let is_same = columns.iter().zip(values).all(|(&column, &value)| {
            // Entries without an opposite one.
            while let Some((_, entry)) = others.next_if(|other| other.0 < column) {
                if matrix.values()[*entry as usize] != 0.0 {
                    return false;
                }
            }
            let other = others.next_if(|other| other.0 == column);
            let other = other.map_or(0.0, |&(_, entry)| matrix.values()[entry as usize]);
            check(column as usize, value, other)
        });
        is_same && others.all(|&(_, entry)| matrix.values()[entry as usize] == 0.0)
    };
    let limit = |row: usize, column: usize| ROUNDED_ASYMMETRY * (sizes[row] * sizes[column]).sqrt();
    let holds = |is_same: &(dyn Fn(usize, usize, f64, f64) -> bool + Sync)| {
        let part = size.div_ceil(8 * thread_count()).max(1);
        let is_failed = AtomicBool::new(false);
        let parts = map(size.div_ceil(part), |index| {
            let mut rows = index * part..((index + 1) * part).min(size);
            let holds = rows.all(|row| {
                !is_failed.load(Ordering::Relaxed)
                    && compare(row, &mut |column, a, b| is_same(row, column, a, b))
            });
            is_failed.fetch_or(!holds, Ordering::Relaxed);
        });
        drop(parts);
        !is_failed.into_inner()
    };
    let suits = |signs: &[f64]| {
        holds(&|row, column, a, b| (signs[row] * a - signs[column] * b).abs() <= limit(row, column))
    };
    let first = known.cloned().unwrap_or_else(|| Arc::new(vec![1.0; size]));
    if suits(&first) {
        return Some(first);
    }
    if !holds(&|row, column, a, b| (a.abs() - b.abs()).abs() <= limit(row, column)) {
        return None;
    }
    // The sign of one row determines those of all rows that are connected to it.
    let mut signs = vec![0.0; size];
    let mut waiting = Vec::new();
    for start in 0..size {
        if signs[start] != 0.0 {
            continue;
        }
        signs[start] = 1.0;
        waiting.push(start);
        while let Some(row) = waiting.pop() {
            let sign: f64 = signs[row];
            compare(row, &mut |column, a, b| {
                if signs[column] == 0.0 && a.abs().min(b.abs()) > limit(row, column) {
                    signs[column] = sign * (a * b).signum();
                    waiting.push(column);
                }
                true
            });
        }
    }
    suits(&signs).then(|| Arc::new(signs))
}

/// The power of two that is closest to the inverse of a number, which does not cause
/// rounding errors.
fn rounded_inverse(value: f64) -> f64 {
    const MANTISSA_BITS: u32 = f64::MANTISSA_DIGITS - 1;
    const ZERO_EXPONENT: i64 = 1023;
    const LARGEST: i64 = 1000;
    if !(value > 0.0 && value.is_finite()) {
        return 1.0;
    }
    // The exponent of a number is the logarithm rounded down.
    let exponent = |value: f64| (value.to_bits() >> MANTISSA_BITS) as i64 - ZERO_EXPONENT;
    let nearest = exponent(value * std::f64::consts::SQRT_2).clamp(-LARGEST, LARGEST);
    f64::from_bits(((ZERO_EXPONENT - nearest) as u64) << MANTISSA_BITS)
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
    /// If set, `upper` contains `D Lᵀ` and there is no `lower`, as in
    /// [`factorize_symmetric`].
    is_symmetric: bool,
}

/// Factors of a part of the unknowns that is independent of others like it.
struct Subtree {
    fronts: Vec<Front>,
    /// Positions of the unknowns that are eliminated here or are delayed.
    positions: Range<usize>,
    /// Positions outside that are coupled to them. They are numbered after the others.
    outer: Vec<u32>,
}

/// First position, number of pivots, and later positions of a front.
type FrontStructure = (usize, usize, Vec<u32>);

/// How a matrix is best factorized, which only depends on where it has entries.
///
/// This takes a considerable part of the time, so it pays off to use it again for
/// similar matrices.
#[derive(Clone)]
pub struct Analysis {
    symbolic: Arc<Symbolic>,
    /// The signs of rows that make the matrix symmetric.
    signs: Option<Arc<Vec<f64>>>,
}

/// Structure of the elimination, independent of the values.
struct Symbolic {
    /// A number that differs between matrices with different entries.
    fingerprint: u64,
    /// Unknowns that are eliminated late, see [`weak_diagonal`].
    weak: Vec<bool>,
    /// Number of values in the factors when this order was found.
    first_count: usize,
    /// Original index of each position of the elimination order.
    order: Vec<usize>,
    fronts: Vec<FrontStructure>,
    /// The front that uses the result of each front.
    parents: Vec<Option<usize>>,
    /// The fronts whose results each front uses.
    children: Vec<Vec<usize>>,
    /// Position of each unknown in the order of elimination.
    positions: Vec<u32>,
    transposed: Columns,
    /// Consecutive fronts that are independent of the other subtrees, with sizes that
    /// suit the number of threads.
    subtrees: Vec<Range<usize>>,
    /// Set if a factorization for symmetric matrices has failed.
    needs_exchanges: AtomicBool,
}

const NONE: usize = usize::MAX;

/// Fronts are merged if that stores at most this fraction of additional zeros.
const MERGE_FRACTION: f64 = 0.15;
/// Subtrees with this part of the work of one thread are not divided further.
const SUBTREE_FRACTION: f64 = 0.15;
/// Smaller matrices are factorized by a single thread.
const PARALLEL_SIZE: usize = 1000;
/// Matrices with fewer entries are scaled by a single thread.
const PARALLEL_SCALES: usize = 50_000;
/// Fronts with more columns than this are assembled by several threads.
const PARALLEL_WIDTH: usize = 400;
/// Solutions with fronts with more entries than this use several threads.
const PARALLEL_ENTRIES: usize = 20_000;
/// Fronts with fewer pivots than this are merged more eagerly.
const SMALL_FRONT: usize = 16;

/// Unknowns without a usable diagonal entry, such as a pressure.
fn weak_diagonal(matrix: &CsrMatrix) -> Vec<bool> {
    let diagonal = matrix.diagonal();
    let sizes = || diagonal.iter().map(|value| value.abs());
    let largest = sizes().fold(0.0, f64::max);
    sizes().map(|size| size <= 1e-12 * largest).collect()
}

/// Combines the positions of all entries and the unknowns with a weak diagonal.
fn fingerprint(matrix: &CsrMatrix, weak: &[bool]) -> u64 {
    let mut fingerprint = matrix.fingerprint();
    for weak in weak.chunks(u64::BITS as usize) {
        let bits = weak
            .iter()
            .fold(0, |bits, &weak| bits << 1 | u64::from(weak));
        fingerprint.include(bits);
    }
    fingerprint.0
}

impl Analysis {
    /// Analyzes a matrix, or returns `known` if it fits.
    ///
    /// Otherwise, its order of elimination may still suit a matrix with a few other entries.
    pub fn new(matrix: &CsrMatrix, known: Option<&Analysis>) -> Self {
        /// Additional values in the factors that are worth less than a new order.
        const MORE_VALUES: f64 = 1.1;
        let weak = weak_diagonal(matrix);
        let fingerprint = fingerprint(matrix, &weak);
        let signs = known.and_then(|known| known.signs.as_ref());
        let with_signs = |symbolic: Arc<Symbolic>| {
            let may_be = !symbolic.needs_exchanges.load(Ordering::Relaxed);
            let signs = may_be.then(|| find_signs(matrix, &symbolic.transposed, signs));
            Analysis {
                symbolic,
                signs: signs.flatten(),
            }
        };
        let known = known.map(|known| &known.symbolic);
        if let Some(known) = known.filter(|known| known.fingerprint == fingerprint) {
            return with_signs(known.clone());
        }
        let graph = Graph::new(matrix);
        if let Some(known) = known.filter(|known| known.weak == weak) {
            let mut symbolic = Symbolic::new(matrix, &graph, known.order.clone());
            if symbolic.value_count() as f64 <= MORE_VALUES * known.first_count as f64 {
                symbolic.fingerprint = fingerprint;
                symbolic.first_count = known.first_count;
                symbolic.weak = weak;
                let needs_exchanges = known.needs_exchanges.load(Ordering::Relaxed);
                symbolic.needs_exchanges = needs_exchanges.into();
                return with_signs(Arc::new(symbolic));
            }
        }
        let mut symbolic = Symbolic::new(matrix, &graph, nested_dissection(&graph, &weak));
        symbolic.fingerprint = fingerprint;
        symbolic.first_count = symbolic.value_count();
        symbolic.weak = weak;
        with_signs(Arc::new(symbolic))
    }

    /// Number of values that the factors will have at least.
    pub fn value_count(&self) -> usize {
        match self.signs {
            Some(_) => self.symbolic.symmetric_value_count(),
            None => self.symbolic.value_count(),
        }
    }

    /// Memory for the factors in bytes, with what is needed on the way to them.
    pub fn memory(&self) -> f64 {
        memory(self.value_count())
    }

    /// Whether there is enough memory for the factors, as far as this is known.
    pub fn has_room(&self) -> bool {
        crate::available_memory().is_none_or(|available| self.memory() < available)
    }
}

fn memory(value_count: usize) -> f64 {
    /// Parts that wait for others, compared to the factors.
    const WAITING: f64 = 0.3;
    (1.0 + WAITING) * 8.0 * value_count as f64
}

impl Symbolic {
    /// The structure for a given order.
    fn new(matrix: &CsrMatrix, graph: &Graph, order: Vec<usize>) -> Self {
        let size = matrix.size();
        let (order, parents) = postorder(graph, order);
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
        // What marks the structure on top of the stack.
        let mut stamp = NONE;
        for (position, &parent) in parents.iter().enumerate() {
            if parent != NONE {
                children[parent].push(position);
            }
        }
        for position in 0..size {
            // Most columns continue the one before without entries at other places.
            let child_count = children[position].len();
            let later = graph.neighbors(order[position]).iter();
            let later = later.map(|&n| positions[n as usize] as usize);
            let is_same = child_count == 1
                && parents[position - 1] == position
                && later.filter(|&n| n > position).all(|n| marks[n] == stamp);
            if is_same {
                let ((_, pivots, structure), _) = stack.last_mut().expect("the child is there");
                structure.pop();
                *pivots += 1;
                continue;
            }
            let mut structure: Vec<u32> = Vec::new();
            stamp = position;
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
            for (front, _) in &stack[stack.len() - child_count..] {
                for &other in &front.2 {
                    add(other, &mut structure);
                }
            }
            // The next position comes last.
            structure.sort_unstable_by(|a, b| b.cmp(a));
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
        fronts.iter_mut().for_each(|front| front.2.reverse());
        fronts.sort_unstable_by_key(|front| front.0);

        let mut front_of = vec![0; size];
        for (index, &(first, pivots, _)) in fronts.iter().enumerate() {
            front_of[first..first + pivots].fill(index);
        }
        let parents: Vec<Option<usize>> = fronts
            .iter()
            .map(|(_, _, rest)| rest.first().map(|&next| front_of[next as usize]))
            .collect();
        let subtrees = divide(&fronts, &parents, size);
        let mut children = vec![Vec::new(); fronts.len()];
        for (index, parent) in parents.iter().enumerate() {
            if let Some(parent) = parent {
                children[*parent].push(index);
            }
        }
        Symbolic {
            fingerprint: 0,
            weak: Vec::new(),
            first_count: 0,
            order,
            fronts,
            parents,
            children,
            positions,
            transposed: transpose_structure(matrix),
            subtrees,
            needs_exchanges: false.into(),
        }
    }
}

impl Symbolic {
    fn value_count(&self) -> usize {
        let fronts = self.fronts.iter();
        fronts
            .map(|(_, pivots, rest)| pivots * (pivots + 2 * rest.len()))
            .sum()
    }

    fn symmetric_value_count(&self) -> usize {
        let fronts = self.fronts.iter();
        fronts
            .map(|(_, pivots, rest)| pivots * (pivots + rest.len()))
            .sum()
    }

    /// Numbers of the fronts outside of the subtrees, sorted by their distance to these.
    fn levels(&self) -> Vec<Vec<usize>> {
        let mut heights = vec![0; self.fronts.len()];
        let mut is_inside = vec![false; self.fronts.len()];
        for range in &self.subtrees {
            is_inside[range.clone()].fill(true);
        }
        let mut levels: Vec<Vec<usize>> = Vec::new();
        let top = (0..self.fronts.len()).filter(|&index| !is_inside[index]);
        for (number, index) in top.enumerate() {
            let children = self.children[index].iter();
            let own = children.map(|&child| heights[child]).max().unwrap_or(0);
            heights[index] = own + 1;
            if levels.len() == own {
                levels.push(Vec::new());
            }
            levels[own].push(number);
        }
        levels
    }
}

/// Finds subtrees that each take a small part of the work.
fn divide(fronts: &[FrontStructure], parents: &[Option<usize>], size: usize) -> Vec<Range<usize>> {
    if size < PARALLEL_SIZE {
        return std::iter::once(0..fronts.len()).collect();
    }
    let mut work: Vec<f64> = fronts
        .iter()
        .map(|(_, pivots, rest)| {
            let width = (pivots + rest.len()) as f64;
            // Small fronts take some time in any case.
            *pivots as f64 * width * width + 100.0 * width
        })
        .collect();
    // Children come before their parents.
    let mut firsts: Vec<usize> = (0..fronts.len()).collect();
    for index in 0..fronts.len() {
        if let Some(parent) = parents[index] {
            work[parent] += work[index];
            firsts[parent] = firsts[parent].min(firsts[index]);
        }
    }
    let roots = (0..fronts.len()).filter(|&i| parents[i].is_none());
    let total: f64 = roots.map(|i| work[i]).sum();
    let limit = SUBTREE_FRACTION * total / thread_count() as f64;
    let is_small = |index: usize| work[index] <= limit;
    (0..fronts.len())
        .filter(|&i| is_small(i) && parents[i].is_none_or(|parent| !is_small(parent)))
        .map(|i| firsts[i]..i + 1)
        .collect()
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
    /// All rows, or the part of each row from the diagonal on if the matrix is symmetric.
    values: Vec<f64>,
}

/// Buffers that are reused between fronts.
struct Workspace {
    /// Row of each position in the current front.
    local: Vec<u32>,
    front: Vec<f64>,
}

/// A matrix with everything that is needed to factorize it.
struct Factorization<'a> {
    matrix: &'a CsrMatrix,
    symbolic: &'a Symbolic,
    scales: Scales,
    /// Pivots have to be at least this large.
    smallest: f64,
    contributions: Vec<Mutex<Option<Contribution>>>,
    replaced: AtomicUsize,
    /// If the matrix is symmetric, the number of replaced pivots after which it is given up.
    symmetric: Option<usize>,
    /// See [`crate::dense::WeakPivots`].
    weak: AtomicUsize,
}

impl Factorization<'_> {
    /// Whether the matrix is given up, so that the results do not matter any more.
    fn has_failed(&self) -> bool {
        (self.symmetric).is_some_and(|limit| self.replaced.load(Ordering::Relaxed) > limit)
    }

    /// Eliminates the unknowns of one front.
    fn process(&self, index: usize, workspace: &mut Workspace, parallel: bool) -> Front {
        if self.has_failed() {
            return Front::default();
        }
        let symbolic = self.symbolic;
        let (first, pivots, rest) = &symbolic.fronts[index];
        let (first, pivots) = (*first, *pivots);
        let received: Vec<Contribution> = symbolic.children[index]
            .iter()
            .map(|&child| {
                self.contributions[child]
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
        let parallel = parallel && width > PARALLEL_WIDTH;
        // Large buffers would be a burden if every thread kept one.
        let mut large = Vec::new();
        let front = if width > PARALLEL_WIDTH {
            large.resize(width * width, 0.0);
            &mut large
        } else {
            workspace.front.clear();
            workspace.front.resize(width * width, 0.0);
            &mut workspace.front
        };
        let local = &mut workspace.local;
        for (i, &position) in columns.iter().enumerate() {
            local[position as usize] = i as u32;
        }
        for i in 0..pivots {
            let vertex = symbolic.order[first + i];
            let (columns, values) = self.matrix.row(vertex);
            let scale = self.scales.rows[vertex];
            for (&column, &value) in columns.iter().zip(values) {
                let position = symbolic.positions[column as usize] as usize;
                if position >= first {
                    front[i * width + local[position] as usize] +=
                        value * scale * self.scales.columns[column as usize];
                }
            }
            if self.symmetric.is_some() {
                continue;
            }
            // Entries in the same column but in rows that are eliminated later.
            let scale = self.scales.columns[vertex];
            for &(row, entry) in symbolic.transposed.column(vertex) {
                let position = symbolic.positions[row as usize] as usize;
                if position >= first + pivots {
                    front[local[position] as usize * width + i] += self.matrix.values()
                        [entry as usize]
                        * scale
                        * self.scales.rows[row as usize];
                }
            }
        }
        if self.symmetric.is_some() {
            add_symmetric_contributions(front, width, &received, local, parallel);
            drop(received);
            return self.eliminate_symmetric(index, front, columns, parallel);
        }
        add_contributions(front, width, &received, local, parallel);
        drop(received);
        let sources = columns[..candidates].to_vec();
        let pivoting = Pivoting {
            smallest: self.smallest,
            can_delay: !rest.is_empty(),
            parallel,
        };
        let result = factorize(front, width, &mut columns[..candidates], &pivoting);
        self.replaced.fetch_add(result.replaced, Ordering::Relaxed);
        let pivots = result.eliminated;
        let remaining = width - pivots;
        let (upper, below) = front.split_at(pivots * width);
        let upper = upper.to_vec();
        let mut lower = Vec::with_capacity(remaining * pivots);
        for row in below.chunks_exact(width) {
            lower.extend_from_slice(&row[..pivots]);
        }
        if !rest.is_empty() {
            let mut values = vec![0.0; remaining * remaining];
            let copy = |first: usize, rows: &mut [f64]| {
                let sources = below[first * width..].chunks_exact(width);
                for (row, source) in rows.chunks_exact_mut(remaining).zip(sources) {
                    row.copy_from_slice(&source[pivots..]);
                }
            };
            if parallel {
                let rows = remaining.div_ceil(2 * thread_count());
                for_each_chunk(&mut values, rows * remaining, |i, part| {
                    copy(i * rows, part)
                });
            } else {
                copy(0, &mut values);
            }
            let contribution = Contribution {
                positions: columns[pivots..].to_vec(),
                delayed: candidates - pivots,
                values,
            };
            *self.contributions[index]
                .lock()
                .expect("no thread panics while holding the lock") = Some(contribution);
        }
        Front {
            pivots,
            sources,
            columns,
            upper,
            lower,
            exchanges: result.exchanges,
            is_symmetric: false,
        }
    }

    /// The same for a symmetric matrix, whose front has been filled.
    fn eliminate_symmetric(
        &self,
        index: usize,
        front: &mut [f64],
        columns: Vec<u32>,
        parallel: bool,
    ) -> Front {
        let (_, pivots, rest) = &self.symbolic.fronts[index];
        let (pivots, width) = (*pivots, columns.len());
        let found = factorize_symmetric(front, width, pivots, self.smallest, parallel);
        self.replaced.fetch_add(found.replaced, Ordering::Relaxed);
        self.weak.fetch_add(found.weak, Ordering::Relaxed);
        if !rest.is_empty() {
            let count = rest.len();
            let mut values = Vec::with_capacity(count * (count + 1) / 2);
            for (i, row) in front[pivots * width..].chunks_exact(width).enumerate() {
                values.extend_from_slice(&row[pivots + i..]);
            }
            let contribution = Contribution {
                positions: rest.clone(),
                delayed: 0,
                values,
            };
            *self.contributions[index]
                .lock()
                .expect("no thread panics while holding the lock") = Some(contribution);
        }
        Front {
            pivots,
            sources: columns[..pivots].to_vec(),
            columns,
            upper: front[..pivots * width].to_vec(),
            lower: Vec::new(),
            exchanges: Vec::new(),
            is_symmetric: true,
        }
    }

    fn process_subtree(&self, range: Range<usize>, workspace: &mut Workspace) -> Subtree {
        let mut fronts: Vec<Front> = range
            .clone()
            .map(|index| self.process(index, workspace, false))
            .collect();
        if self.has_failed() {
            return Subtree {
                fronts: Vec::new(),
                positions: 0..0,
                outer: Vec::new(),
            };
        }
        let structures = &self.symbolic.fronts;
        let (last, pivots, _) = &structures[range.end - 1];
        let positions = structures[range.start].0..last + pivots;
        // The unknowns outside are those of the last front, except for delayed ones.
        let last = fronts.last().expect("subtrees are not empty");
        let is_outer = |p: &u32| *p as usize >= positions.end;
        let outer: Vec<u32> = last.columns.iter().copied().filter(is_outer).collect();
        for position in fronts
            .iter_mut()
            .flat_map(|front| front.columns.iter_mut().chain(&mut front.sources))
        {
            *position = if is_outer(position) {
                let index = outer.binary_search(position);
                let index = index.expect("the last front contains all outer unknowns");
                (positions.len() + index) as u32
            } else {
                *position - positions.start as u32
            };
        }
        Subtree {
            fronts,
            positions,
            outer,
        }
    }
}

/// Adds what the children of a front have left over.
fn add_contributions(
    front: &mut [f64],
    width: usize,
    received: &[Contribution],
    local: &[u32],
    parallel: bool,
) {
    let places: Vec<Vec<u32>> = received
        .iter()
        .map(|c| c.positions.iter().map(|&p| local[p as usize]).collect())
        .collect();
    let add = |first: usize, rows: &mut [f64]| {
        let range = first..first + rows.len() / width;
        for (contribution, places) in received.iter().zip(&places) {
            let sources = contribution.values.chunks(places.len());
            for (&row, values) in places.iter().zip(sources) {
                if !range.contains(&(row as usize)) {
                    continue;
                }
                let row = &mut rows[(row as usize - first) * width..][..width];
                for (&column, value) in places.iter().zip(values) {
                    row[column as usize] += value;
                }
            }
        }
    };
    if parallel {
        let rows = width.div_ceil(2 * thread_count());
        for_each_chunk(front, rows * width, |index, part| add(index * rows, part));
    } else {
        add(0, front);
    }
}

/// The same for a symmetric matrix, of which only the part above the diagonal is stored.
fn add_symmetric_contributions(
    front: &mut [f64],
    width: usize,
    received: &[Contribution],
    local: &[u32],
    parallel: bool,
) {
    let places: Vec<Vec<u32>> = received
        .iter()
        .map(|c| c.positions.iter().map(|&p| local[p as usize]).collect())
        .collect();
    let add = |first: usize, rows: &mut [f64]| {
        let end = first + rows.len() / width;
        for (contribution, places) in received.iter().zip(&places) {
            // The places increase, since both fronts are sorted.
            let count = places.len();
            let start = places.partition_point(|&place| (place as usize) < first);
            for i in start..count {
                let row = places[i] as usize;
                if row >= end {
                    break;
                }
                let row = &mut rows[(row - first) * width..][..width];
                let before = i * (2 * count + 1 - i) / 2;
                let values = &contribution.values[before..][..count - i];
                for (&column, value) in places[i..].iter().zip(values) {
                    row[column as usize] += value;
                }
            }
        }
    };
    if parallel {
        let rows = width.div_ceil(4 * thread_count());
        for_each_chunk(front, rows * width, |index, part| add(index * rows, part));
    } else {
        add(0, front);
    }
}

impl SparseLu {
    pub fn new(matrix: &CsrMatrix) -> Self {
        Self::with_analysis(matrix, &Analysis::new(matrix, None))
    }

    /// Factorizes a matrix that has been analyzed.
    pub fn with_analysis(matrix: &CsrMatrix, analysis: &Analysis) -> Self {
        let symbolic = &*analysis.symbolic;
        if let Some(signs) = &analysis.signs
            && !symbolic.needs_exchanges.load(Ordering::Relaxed)
        {
            /// This part of the unknowns may have a replaced pivot.
            const REPLACED_FRACTION: f64 = 1e-3;
            let scales = || Scales::symmetric(matrix, signs);
            let limit = 10 + (REPLACED_FRACTION * matrix.size() as f64) as usize;
            let (factors, weak) = Self::with_scales(matrix, analysis, scales(), Some(limit));
            let is_whole = factors.replaced_pivots <= limit;
            if is_whole && (weak == 0 || factors.is_accurate(matrix)) {
                return factors;
            }
            // Without enough memory for exchanges, inaccurate factors are better than none.
            let needed = memory(symbolic.value_count()) - 8.0 * factors.entry_count() as f64;
            if crate::available_memory().is_some_and(|available| needed > available) {
                return if is_whole {
                    factors
                } else {
                    drop(factors);
                    Self::with_scales(matrix, analysis, scales(), Some(usize::MAX)).0
                };
            }
            symbolic.needs_exchanges.store(true, Ordering::Relaxed);
        }
        let scales = Scales::new(matrix, &symbolic.transposed);
        Self::with_scales(matrix, analysis, scales, None).0
    }

    /// Factorizes a scaled matrix, and also returns the number of pivots without exchanges
    /// that may cause errors. `symmetric` is as in [`Factorization`].
    fn with_scales(
        matrix: &CsrMatrix,
        analysis: &Analysis,
        scales: Scales,
        symmetric: Option<usize>,
    ) -> (Self, usize) {
        let symbolic = &*analysis.symbolic;
        let count = symbolic.fronts.len();
        let factorization = Factorization {
            matrix,
            symbolic,
            scales,
            smallest: f64::EPSILON.sqrt(),
            contributions: (0..count).map(|_| Mutex::new(None)).collect(),
            replaced: AtomicUsize::new(0),
            symmetric,
            weak: AtomicUsize::new(0),
        };
        let (subtrees, top) = factorization.process_all();
        let factors = SparseLu {
            levels: symbolic.levels(),
            subtrees,
            top,
            replaced_pivots: factorization.replaced.into_inner(),
            scales: factorization.scales,
            analysis: analysis.clone(),
        };
        (factors, factorization.weak.into_inner())
    }

    /// Whether the factors solve a system well enough for a few corrections to do the rest.
    fn is_accurate(&self, matrix: &CsrMatrix) -> bool {
        const TOLERANCE: f64 = 1e-6;
        let size = matrix.size();
        // Both sides belong to the matrix with a balanced scaling.
        let Scales { rows, columns } = &self.scales;
        let irregular = |i: usize| (i as f64 * 0.618_033_988_749_895).fract() - 0.5;
        let given = (0..size).map(|i| irregular(i) * columns[i]);
        let mut given_image = vec![0.0; size];
        matrix.multiply(&given.collect::<Vec<f64>>(), &mut given_image);
        let mut solution = given_image.clone();
        self.apply(&mut solution);
        let mut image = vec![0.0; size];
        matrix.multiply(&solution, &mut image);
        let scaled = |values: &mut dyn Iterator<Item = f64>| {
            let squares = values
                .zip(rows)
                .map(|(value, scale)| (value * scale).powi(2));
            squares.sum::<f64>().sqrt()
        };
        let error = scaled(&mut image.iter().zip(&given_image).map(|(a, b)| a - b));
        error <= TOLERANCE * scaled(&mut given_image.iter().copied())
    }

    /// Number of pivots that were too small and had to be replaced.
    ///
    /// Many of them indicate a singular matrix.
    pub fn replaced_pivots(&self) -> usize {
        self.replaced_pivots
    }

    /// Number of stored values.
    pub fn entry_count(&self) -> usize {
        let fronts = self.subtrees.iter().flat_map(|subtree| &subtree.fronts);
        fronts.chain(&self.top).map(Front::entry_count).sum()
    }
}

impl Factorization<'_> {
    /// Eliminates all fronts, several at a time if they do not depend on each other.
    fn process_all(&self) -> (Vec<Subtree>, Vec<Front>) {
        let symbolic = self.symbolic;
        if symbolic.fronts.is_empty() {
            return (Vec::new(), Vec::new());
        }
        let workspace = || Workspace {
            local: vec![0; self.matrix.size()],
            front: Vec::new(),
        };
        if let [all] = &symbolic.subtrees[..]
            && *all == (0..symbolic.fronts.len())
        {
            let subtree = self.process_subtree(all.clone(), &mut workspace());
            return (vec![subtree], Vec::new());
        }
        let mut subtree_of = vec![NONE; symbolic.fronts.len()];
        for (number, range) in symbolic.subtrees.iter().enumerate() {
            subtree_of[range.clone()].fill(number);
        }
        let top: Vec<usize> = (0..subtree_of.len())
            .filter(|&index| subtree_of[index] == NONE)
            .collect();
        let is_last = |index: usize| match subtree_of[index] {
            NONE => true,
            number => symbolic.subtrees[number].end == index + 1,
        };
        // Results that each front near the root waits for.
        let pending: Vec<AtomicUsize> = symbolic
            .children
            .iter()
            .map(|children| AtomicUsize::new(children.len()))
            .collect();
        let subtrees: Vec<Mutex<Option<Subtree>>> =
            symbolic.subtrees.iter().map(|_| Mutex::new(None)).collect();
        let fronts: Vec<Mutex<Option<Front>>> = top.iter().map(|_| Mutex::new(None)).collect();
        // Fronts that can be processed, or the last ones of subtrees.
        let ready = (0..subtree_of.len()).rev().filter(|&index| {
            is_last(index) && (subtree_of[index] != NONE || symbolic.children[index].is_empty())
        });
        let ready = Mutex::new(ready.collect::<Vec<usize>>());
        let waiting = AtomicUsize::new(ready.lock().expect("just created").len());
        let remaining = AtomicUsize::new(top.len() + subtrees.len());
        let worker = |_: usize| {
            let mut workspace = workspace();
            loop {
                let next = ready.lock().expect("no thread panics with the lock").pop();
                let Some(index) = next else {
                    if remaining.load(Ordering::Acquire) == 0 {
                        return;
                    }
                    help_while(|| {
                        waiting.load(Ordering::Acquire) == 0
                            && remaining.load(Ordering::Acquire) > 0
                    });
                    continue;
                };
                waiting.fetch_sub(1, Ordering::AcqRel);
                let store = "no thread panics with the lock";
                match subtree_of[index] {
                    NONE => {
                        let front = self.process(index, &mut workspace, true);
                        let place = top.binary_search(&index).expect("it is one of them");
                        *fronts[place].lock().expect(store) = Some(front);
                    }
                    number => {
                        let range = symbolic.subtrees[number].clone();
                        let subtree = self.process_subtree(range, &mut workspace);
                        *subtrees[number].lock().expect(store) = Some(subtree);
                    }
                }
                if let Some(parent) = symbolic.parents[index]
                    && pending[parent].fetch_sub(1, Ordering::AcqRel) == 1
                {
                    waiting.fetch_add(1, Ordering::AcqRel);
                    ready.lock().expect(store).push(parent);
                }
                remaining.fetch_sub(1, Ordering::AcqRel);
            }
        };
        run(thread_count(), &worker);
        (finished(subtrees), finished(fronts))
    }
}

fn finished<T>(results: Vec<Mutex<Option<T>>>) -> Vec<T> {
    results
        .into_iter()
        .map(|result| {
            let result = result.into_inner().expect("all threads have finished");
            result.expect("everything has been processed")
        })
        .collect()
}

/// Rows of a matrix that is multiplied with a vector.
struct Rows<'a> {
    values: &'a [f64],
    stride: usize,
    /// The first of the columns that belong to the vector.
    first: usize,
}

impl Rows<'_> {
    /// Subtracts the product with `x` from the `target`.
    fn subtract_product(&self, x: &[f64], target: &mut [f64], parallel: bool) {
        let subtract = |first: usize, target: &mut [f64]| {
            let rows = self.values[first * self.stride..].chunks(self.stride);
            for (t, row) in target.iter_mut().zip(rows) {
                *t -= dot(&row[self.first..][..x.len()], x);
            }
        };
        if x.is_empty() {
            return;
        }
        if parallel && x.len() * target.len() > PARALLEL_ENTRIES {
            let rows = target.len().div_ceil(2 * thread_count());
            for_each_chunk(target, rows, |index, part| subtract(index * rows, part));
        } else {
            subtract(0, target);
        }
    }
}

/// Number of pivots that are solved for at a time.
const SOLUTION_BLOCK: usize = 64;

impl Front {
    /// Solves for the pivots with `L`. The result has the values of all rows that may
    /// contain pivots, followed by the updates of all rows that are not eliminated here.
    fn solve_lower(&self, y: &[f64], work: &mut Vec<f64>, parallel: bool) {
        let (n, width) = (self.pivots, self.columns.len());
        work.clear();
        work.extend(self.sources.iter().map(|&p| y[p as usize]));
        if self.is_symmetric {
            self.solve_symmetric_lower(work, parallel);
            return;
        }
        for (k, &other) in self.exchanges.iter().enumerate() {
            work.swap(k, other);
        }
        for start in (0..n).step_by(SOLUTION_BLOCK) {
            let end = (start + SOLUTION_BLOCK).min(n);
            let (known, rest) = work.split_at_mut(start);
            let rows = Rows {
                values: &self.upper[start * width..],
                stride: width,
                first: 0,
            };
            rows.subtract_product(known, &mut rest[..end - start], parallel);
            for i in start + 1..end {
                let row = &self.upper[i * width + start..][..i - start];
                work[i] -= dot(row, &work[start..i]);
            }
        }
        if n == 0 || n == width {
            return;
        }
        let candidates = self.sources.len();
        work.resize(candidates + width - n, 0.0);
        let (known, updates) = work.split_at_mut(candidates);
        let rows = Rows {
            values: &self.lower,
            stride: n,
            first: 0,
        };
        rows.subtract_product(&known[..n], updates, parallel);
    }

    /// The columns of `L` are rows of `D Lᵀ`, apart from the pivots.
    fn solve_symmetric_lower(&self, work: &mut Vec<f64>, parallel: bool) {
        let (n, width) = (self.pivots, self.columns.len());
        work.resize(width, 0.0);
        for start in (0..n).step_by(BLOCK) {
            let end = (start + BLOCK).min(n);
            for i in start + 1..end {
                let row = &self.upper[i * width + start..][..i - start];
                work[i] -= dot(row, &work[start..i]);
            }
            let (known, updates) = work.split_at_mut(end);
            let rows = self.upper[start * width..end * width].chunks_exact(width);
            let factors = known[start..].iter().zip(rows).enumerate();
            let factors = factors.map(|(k, (value, row))| (value / row[start + k], &row[end..]));
            let factors: Vec<(f64, &[f64])> = factors.collect();
            let subtract = |first: usize, target: &mut [f64]| {
                for (factor, row) in &factors {
                    add_scaled(target, -factor, &row[first..][..target.len()]);
                }
            };
            if parallel && (end - start) * updates.len() > PARALLEL_ENTRIES {
                let part = updates.len().div_ceil(2 * thread_count());
                for_each_chunk(updates, part, |index, target| {
                    subtract(index * part, target)
                });
            } else {
                subtract(0, updates);
            }
        }
    }

    /// Stores what [`Self::solve_lower`] has found.
    fn store_lower(&self, y: &mut [f64], work: &[f64]) {
        let (known, updates) = work.split_at(self.sources.len());
        for (value, &position) in known.iter().zip(&self.columns) {
            y[position as usize] = *value;
        }
        for (update, &position) in updates.iter().zip(&self.columns[self.pivots..]) {
            y[position as usize] += update;
        }
    }

    /// Solves for the pivots with `U`, when all values that they depend on are known. They
    /// are at the start of the result.
    fn solve_upper(&self, y: &[f64], work: &mut Vec<f64>, parallel: bool) {
        let (n, width) = (self.pivots, self.columns.len());
        work.clear();
        work.extend(self.columns.iter().map(|&p| y[p as usize]));
        let mut end = n;
        while end > 0 {
            let start = (end - 1) / SOLUTION_BLOCK * SOLUTION_BLOCK;
            let (unknown, known) = work.split_at_mut(end);
            let rows = Rows {
                values: &self.upper[start * width..end * width],
                stride: width,
                first: end,
            };
            rows.subtract_product(known, &mut unknown[start..], parallel);
            for i in (start..end).rev() {
                let row = &self.upper[i * width..][..end];
                let sum = work[i] - dot(&row[i + 1..], &work[i + 1..end]);
                work[i] = sum / row[i];
            }
            end = start;
        }
    }

    /// Stores what [`Self::solve_upper`] has found.
    fn store_upper(&self, y: &mut [f64], work: &[f64]) {
        for (value, &position) in work[..self.pivots].iter().zip(&self.columns) {
            y[position as usize] = *value;
        }
    }

    fn entry_count(&self) -> usize {
        self.upper.len() + self.lower.len()
    }
}

impl SparseLu {
    /// Solves for the fronts of a level, which do not depend on each other.
    fn solve_level(
        &self,
        level: &[usize],
        y: &mut [f64],
        solve: impl Fn(&Front, &[f64], &mut Vec<f64>, bool) + Sync,
        store: impl Fn(&Front, &mut [f64], &[f64]),
    ) {
        let entries = level.iter().map(|&index| self.top[index].entry_count());
        if level.len() > 1 && entries.sum::<usize>() > PARALLEL_ENTRIES {
            let values = &*y;
            let results = map(level.len(), |number| {
                let mut work = Vec::new();
                solve(&self.top[level[number]], values, &mut work, true);
                work
            });
            for (&index, work) in level.iter().zip(&results) {
                store(&self.top[index], y, work);
            }
        } else {
            let mut work = Vec::new();
            for &index in level {
                solve(&self.top[index], y, &mut work, true);
                store(&self.top[index], y, &work);
            }
        }
    }
}

impl Preconditioner for SparseLu {
    fn apply(&self, x: &mut [f64]) {
        let order = &self.analysis.symbolic.order;
        let Scales { rows, columns } = &self.scales;
        let mut y: Vec<f64> = order.iter().map(|&i| x[i] * rows[i]).collect();
        let mut solutions = map(self.subtrees.len(), |index| {
            let subtree = &self.subtrees[index];
            let mut values = y[subtree.positions.clone()].to_vec();
            values.resize(values.len() + subtree.outer.len(), 0.0);
            let mut work = Vec::new();
            for front in &subtree.fronts {
                front.solve_lower(&values, &mut work, false);
                front.store_lower(&mut values, &work);
            }
            Mutex::new(values)
        });
        for (subtree, values) in self.subtrees.iter().zip(&mut solutions) {
            let values = values.get_mut().expect("all threads have finished");
            let (own, updates) = values.split_at(subtree.positions.len());
            y[subtree.positions.clone()].copy_from_slice(own);
            for (update, &position) in updates.iter().zip(&subtree.outer) {
                y[position as usize] += update;
            }
        }
        for level in &self.levels {
            self.solve_level(level, &mut y, Front::solve_lower, Front::store_lower);
        }
        for level in self.levels.iter().rev() {
            self.solve_level(level, &mut y, Front::solve_upper, Front::store_upper);
        }
        run(self.subtrees.len(), &|index| {
            let subtree = &self.subtrees[index];
            let mut values = solutions[index]
                .lock()
                .expect("no thread panics while holding the lock");
            let (own, outer) = values.split_at_mut(subtree.positions.len());
            own.copy_from_slice(&y[subtree.positions.clone()]);
            for (value, &position) in outer.iter_mut().zip(&subtree.outer) {
                *value = y[position as usize];
            }
            let mut work = Vec::new();
            for front in subtree.fronts.iter().rev() {
                front.solve_upper(&values, &mut work, false);
                front.store_upper(&mut values, &work);
            }
        });
        for (subtree, values) in self.subtrees.iter().zip(solutions) {
            let values = values.into_inner().expect("all threads have finished");
            let positions = subtree.positions.clone();
            y[positions.clone()].copy_from_slice(&values[..positions.len()]);
        }
        for (value, &i) in y.iter().zip(order) {
            x[i] = *value * columns[i];
        }
    }
}

/// Row index and entry index of the entries of each column.
struct Columns {
    starts: Vec<usize>,
    entries: Vec<(u32, u32)>,
}

impl Columns {
    fn column(&self, column: usize) -> &[(u32, u32)] {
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
            entries[next[column]] = (row as u32, entry as u32);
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
    fn strong_couplings_do_not_hide_pivots() {
        // Heat that is carried by a flow depends on its velocity, but not the reverse.
        let n = 400;
        let mut entries = Vec::new();
        for i in 0..n {
            for first in [0, n] {
                entries.push((first + i, first + i, 2.1));
                if i > 0 {
                    entries.push((first + i, first + i - 1, -1.0));
                    entries.push((first + i - 1, first + i, -1.0));
                }
            }
            entries.push((n + i, i, 1e12));
        }
        let matrix = matrix(2 * n, entries);
        let factors = SparseLu::new(&matrix);
        assert_eq!(factors.replaced_pivots(), 0);
        // Any errors of the first half are multiplied by the coupling.
        let exact: Vec<f64> = (0..2 * n)
            .map(|i| if i < n { 1e-12 } else { 1.0 } * (1.0 + (i as f64 * 0.7).sin()))
            .collect();
        let mut x = vec![0.0; 2 * n];
        matrix.multiply(&exact, &mut x);
        factors.apply(&mut x);
        for half in [0..n, n..2 * n] {
            let errors = half.clone().map(|i| x[i] - exact[i]);
            let error = norm(&errors.collect::<Vec<f64>>());
            assert!(error <= 1e-8 * norm(&exact[half]), "{error}");
        }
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

    #[test]
    fn symmetric_matrices_need_half_of_the_memory() {
        // Oscillations of a grid with losses: real and imaginary parts take turns, and only
        // other signs of every second row make the matrix symmetric.
        let n = 40;
        let mut entries = Vec::new();
        for i in 0..n * n {
            let mut add = |i: usize, j: usize, real: f64, imaginary: f64| {
                entries.push((2 * i, 2 * j, real));
                entries.push((2 * i, 2 * j + 1, -imaginary));
                entries.push((2 * i + 1, 2 * j, imaginary));
                entries.push((2 * i + 1, 2 * j + 1, real));
            };
            // The values on the diagonal are positive and negative.
            add(i, i, if i % 5 == 0 { -3.0 } else { 4.2 }, 0.7);
            for (step, is_inside) in [(1, i % n > 0), (n, i >= n)] {
                if is_inside {
                    add(i, i - step, -1.0, 0.1);
                    add(i - step, i, -1.0, 0.1);
                }
            }
        }
        let symmetric = matrix(2 * n * n, entries.clone());
        let factors = SparseLu::new(&symmetric);
        assert!(factors.top[0].is_symmetric);
        assert_eq!(factors.replaced_pivots(), 0);
        let error = relative_error(&symmetric);
        assert!(error < 1e-11, "{error:e}");
        // A small difference between two opposite entries is no rounding error.
        let mut others = entries.iter_mut();
        let other = others.find(|entry| entry.0 == 2 * n * n - 2 && entry.1 < entry.0);
        other.expect("there is an entry").2 += 1e-6;
        let other = SparseLu::new(&matrix(2 * n * n, entries));
        assert!(!other.top[0].is_symmetric);
        assert!((factors.entry_count() as f64) < 0.7 * other.entry_count() as f64);
    }

    #[test]
    fn symmetric_matrices_without_suitable_pivots_are_solved() {
        // Nothing is on the diagonal of a chain with strong and weak couplings.
        let n = 600;
        let mut entries: Vec<_> = (0..n).map(|i| (i, i, 0.0)).collect();
        for i in 1..n {
            let value = if i % 2 == 1 { 1.0 } else { 0.3 };
            entries.push((i, i - 1, value));
            entries.push((i - 1, i, value));
        }
        let matrix = matrix(n, entries);
        let analysis = Analysis::new(&matrix, None);
        assert!(analysis.signs.is_some());
        let factors = SparseLu::with_analysis(&matrix, &analysis);
        assert_eq!(factors.replaced_pivots(), 0);
        // It is not tried again.
        assert!(Analysis::new(&matrix, Some(&analysis)).signs.is_none());
        let error = relative_error(&matrix);
        assert!(error < 1e-10, "{error:e}");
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
        let matrix = matrix(n, entries);
        let factors = SparseLu::new(&matrix);
        assert_eq!(factors.replaced_pivots(), 1);
        // Forces that cancel have solutions, of which one is found without large values
        // from the rounding errors.
        let b: Vec<f64> = (0..n).map(|i| (i as f64 - 49.5) * 0.1 / 3.0).collect();
        let mut x = b.clone();
        factors.apply(&mut x);
        let mut image = vec![0.0; n];
        matrix.multiply(&x, &mut image);
        assert!(image.iter().zip(&b).all(|(a, b)| (a - b).abs() < 1e-10));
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
            let known = Analysis::new(&matrix, None);
            let analysis = start.elapsed();
            let symbolic = &known.symbolic;
            let largest = symbolic.fronts.iter().map(|f| f.1 + f.2.len()).max();
            let operations = |(_, pivots, rest): &FrontStructure| {
                let (p, w) = (*pivots as f64, (pivots + rest.len()) as f64);
                2.0 * p * (w * w - w * p + p * p / 3.0) / 1e9
            };
            let operations: f64 = symbolic.fronts.iter().map(operations).sum();
            let start = std::time::Instant::now();
            let lu = SparseLu::with_analysis(&matrix, &known);
            let time = start.elapsed();
            let mut x = vec![1.0; matrix.size()];
            let start = std::time::Instant::now();
            for _ in 0..10 {
                lu.apply(&mut x);
            }
            println!(
                "{n}^3: analysis {analysis:?}, factorization {time:?} with {operations:.1} \
                 GFlop, solution {:?}, {} entries, largest front {largest:?}, {} subtrees, {} others",
                start.elapsed() / 10,
                lu.entry_count(),
                lu.subtrees.len(),
                lu.top.len()
            );
        }
    }

    #[test]
    fn solves_systems_with_extreme_units() {
        for unit in [1e-315, 1e300] {
            let entries = [(0, 0, 2.0), (0, 1, 1.0), (1, 0, 1.0), (1, 1, 2.0)];
            let entries = entries.map(|(row, column, value)| (row, column, value * unit));
            let mut x = vec![4.0 * unit, 5.0 * unit];
            SparseLu::new(&matrix(2, entries.to_vec())).apply(&mut x);
            assert!(
                (x[0] - 1.0).abs() < 1e-6 && (x[1] - 2.0).abs() < 1e-6,
                "{x:?}"
            );
        }
    }
}
