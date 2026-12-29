//! Factorization of dense matrices stored by rows.

use weakform_kernels::{
    Left, Real, Right, add_scaled, for_each_chunk, map, subtract_product,
    subtract_symmetric_product, thread_count,
};

/// Number of pivots eliminated before the rest of the matrix is updated.
pub(crate) const BLOCK: usize = 96;
/// Number of pivots eliminated before the rest of a block is updated.
const PANEL: usize = 16;
/// Updates with fewer multiplications than this run on the calling thread.
const PARALLEL_WORK: usize = 200_000;

/// Pivots of a symmetric matrix that may cause errors.
#[derive(Default)]
pub(crate) struct WeakPivots {
    pub replaced: usize,
    /// How often a pivot is much smaller than other values in its row.
    pub weak: usize,
}

/// How a front eliminates its unknowns.
pub(crate) struct Pivoting {
    /// Pivots have to be at least this large.
    pub smallest: f64,
    /// Whether unknowns without a usable pivot can be left to a later front.
    pub can_delay: bool,
    /// Whether other threads may help.
    pub parallel: bool,
}

/// Result of a partial factorization.
pub(crate) struct Elimination {
    /// Number of eliminated unknowns. The others come directly after them.
    pub eliminated: usize,
    /// The row exchanged with each eliminated row, in this order.
    pub exchanges: Vec<usize>,
    /// Number of pivots that were too small and had to be replaced.
    pub replaced: usize,
}

/// A pivot is accepted if it is not much smaller than the rest of its column,
/// which keeps rounding errors from growing. Others are delayed.
const PIVOT_RATIO: f64 = 1e-3;
/// Limits for each kind of numbers, in matrices whose largest entries are close to one.
pub(crate) trait Precision: Real {
    /// Rounding errors of pivots in large matrices.
    const ROUNDING: f64;
    /// Values next to a pivot that is a rounding error, below which its equation says
    /// nothing.
    const NEGLIGIBLE: f64;
}

impl Precision for f64 {
    const ROUNDING: f64 = 1e-11;
    const NEGLIGIBLE: f64 = 1e-8;
}

impl Precision for f32 {
    const ROUNDING: f64 = 1e-5;
    const NEGLIGIBLE: f64 = 1e-4;
}

/// Replaces pivots that are not larger than that, similar to static pivoting, but such that their
/// unknowns become zero.
const DROPPED: f64 = 1e30;
/// Passing on more unknowns than this costs too much; the matrix is singular anyway.
const MAX_DELAYED: usize = 500;

/// What remains of a square matrix, stored by rows, after the elimination of its first
/// unknowns: `D - C A⁻¹ B` for the blocks `A`, `B`, `C` and `D`.
///
/// The diagonal of `A` should be close to one.
pub fn schur_complement(mut matrix: Vec<f64>, size: usize, eliminated: usize) -> Vec<f64> {
    let mut labels: Vec<u32> = (0..eliminated as u32).collect();
    let pivoting = Pivoting {
        smallest: f64::ROUNDING,
        can_delay: false,
        parallel: true,
    };
    factorize(&mut matrix, size, &mut labels, &pivoting);
    let rows = matrix.chunks_exact(size).skip(eliminated);
    rows.flat_map(|row| &row[eliminated..]).copied().collect()
}

/// The same for a symmetric matrix, of which only the diagonal and what is above it are given,
/// and in the result as well. The pivots must not vanish, in whatever order. Gives `None` if
/// some do.
pub fn symmetric_schur_complement(
    mut matrix: Vec<f64>,
    size: usize,
    eliminated: usize,
) -> Option<Vec<f64>> {
    let weak = factorize_symmetric(&mut matrix, size, eliminated, f64::ROUNDING, true);
    if weak.replaced > 0 {
        return None;
    }
    Some(remainder(matrix, size, eliminated))
}

/// The same, together with the solution for the first unknowns: `A⁻¹ B`, row by row.
pub fn symmetric_elimination(
    mut matrix: Vec<f64>,
    size: usize,
    eliminated: usize,
) -> Option<[Vec<f64>; 2]> {
    /// Columns that a thread solves for at a time.
    const COLUMNS: usize = 32;
    let weak = factorize_symmetric(&mut matrix, size, eliminated, f64::ROUNDING, true);
    if weak.replaced > 0 {
        return None;
    }
    let rest = size - eliminated;
    // The rows of the pivots contain their factors times the diagonal.
    let parts = map(rest.div_ceil(COLUMNS), |part| {
        let first = eliminated + part * COLUMNS;
        let last = (first + COLUMNS).min(size);
        let count = last - first;
        let mut solution = vec![0.0; eliminated * count];
        for row in (0..eliminated).rev() {
            let line = &matrix[row * size..][..size];
            let (above, below) = solution.split_at_mut((row + 1) * count);
            let own = &mut above[row * count..];
            own.copy_from_slice(&line[first..last]);
            for (factor, known) in line[row + 1..eliminated]
                .iter()
                .zip(below.chunks_exact(count))
            {
                add_scaled(own, -factor, known);
            }
            let inverse = 1.0 / line[row];
            own.iter_mut().for_each(|value| *value *= inverse);
        }
        solution
    });
    let mut solution = vec![0.0; eliminated * rest];
    for (part, values) in parts.iter().enumerate() {
        let first = part * COLUMNS;
        let count = COLUMNS.min(rest - first);
        for (row, values) in values.chunks_exact(count).enumerate() {
            solution[row * rest + first..][..count].copy_from_slice(values);
        }
    }
    Some([remainder(matrix, size, eliminated), solution])
}

/// The part of a matrix behind the first rows and columns.
fn remainder(mut matrix: Vec<f64>, size: usize, eliminated: usize) -> Vec<f64> {
    let rest = size - eliminated;
    // In place, since the matrix may take most of the memory
    for row in 0..rest {
        let start = (row + eliminated) * size + eliminated;
        matrix.copy_within(start..start + rest, row * rest);
    }
    matrix.truncate(rest * rest);
    matrix.shrink_to_fit();
    matrix
}

/// Partially factorizes a square matrix in place, eliminating the first unknowns.
///
/// Rows and columns are exchanged only among those of the `labels`, which follow
/// the columns. The unit diagonal of `L` is not stored.
pub(crate) fn factorize<T: Precision>(
    matrix: &mut [T],
    size: usize,
    labels: &mut [u32],
    pivoting: &Pivoting,
) -> Elimination {
    let candidates = labels.len();
    let mut result = Elimination {
        eliminated: 0,
        exchanges: Vec::with_capacity(candidates),
        replaced: 0,
    };
    let mut must_replace = false;
    // Number of columns tried in vain since the last pivot.
    let mut failed = 0;
    let mut start = 0;
    let mut panel = Vec::new();
    while start < candidates {
        if failed >= candidates - start {
            if pivoting.can_delay && candidates - start <= MAX_DELAYED {
                break;
            }
            must_replace = true;
        }
        let end = (start + BLOCK).min(candidates);
        let mut done = start;
        // Columns of the block without a usable pivot are moved behind this one.
        let mut usable = end;
        // Eliminate within the columns of the block.
        while done < usable {
            let panel_end = (done + PANEL).min(usable);
            let first = done;
            load_columns(matrix, size, first..panel_end, &mut panel);
            done += factorize_panel(
                &mut panel,
                size - first,
                candidates - first,
                (pivoting, must_replace),
                &mut result,
                |column, other| {
                    exchange_columns(
                        &mut matrix[..first * size],
                        size,
                        first + column,
                        first + other,
                    );
                    labels.swap(first + column, first + other);
                },
            );
            for (row, &other) in result.exchanges[first..done].iter().enumerate() {
                let other = other + first;
                exchange_rows(matrix, size, first + row, other);
            }
            for exchange in &mut result.exchanges[first..done] {
                *exchange += first;
            }
            store_columns(matrix, size, first..panel_end, &panel);
            update(matrix, size, first..done, panel_end..end, pivoting.parallel);
            for (column, other) in (done..panel_end).zip((panel_end..usable).rev()) {
                exchange_columns(matrix, size, column, other);
                labels.swap(column, other);
            }
            usable -= panel_end - done;
        }
        if done == start {
            // Try other columns first.
            let tried = (start + PANEL).min(end);
            failed += tried - start;
            for (i, column) in (start..tried).enumerate() {
                let other = candidates - 1 - i;
                if other <= column {
                    break;
                }
                exchange_columns(matrix, size, column, other);
                labels.swap(column, other);
            }
            continue;
        }
        failed = 0;
        update(matrix, size, start..done, end..size, pivoting.parallel);
        // The others may get a pivot when more unknowns have been eliminated.
        for (column, other) in (done..end).zip((end..candidates).rev()) {
            exchange_columns(matrix, size, column, other);
            labels.swap(column, other);
        }
        start = done;
    }
    result.eliminated = start;
    result
}

/// Partially factorizes a symmetric matrix in place, of which only the diagonal and the part
/// above it are given. The first unknowns are eliminated one after another.
///
/// The rows of the pivots contain `D Lᵀ` in `L D Lᵀ` then, where `D` is the diagonal. Next to
/// the diagonal, each block of [`BLOCK`] pivots also has its part of `L` below the diagonal.
///
/// Pivots that are smaller than `smallest` are replaced, similar to static pivoting. If the whole
/// row of one consists of rounding errors, its unknown becomes zero.
pub(crate) fn factorize_symmetric<T: Precision>(
    matrix: &mut [T],
    size: usize,
    pivots: usize,
    smallest: f64,
    parallel: bool,
) -> WeakPivots {
    let smallest = T::from_f64(smallest);
    let [rounding, negligible] = [T::ROUNDING, T::NEGLIGIBLE].map(T::from_f64);
    let mut result = WeakPivots::default();
    let mut dropped = Vec::new();
    let mut lower: Vec<T> = Vec::new();
    for start in (0..pivots).step_by(BLOCK) {
        let end = (start + BLOCK).min(pivots);
        let count = end - start;
        for row in start..end {
            for column in start..row {
                matrix[row * size + column] = matrix[column * size + row];
            }
        }
        dropped.clear();
        for k in start..end {
            let (above, below) = matrix.split_at_mut((k + 1) * size);
            let own = &mut above[k * size..][start..end];
            let place = k - start;
            let largest = largest_magnitude(&own[place + 1..]);
            let pivot = own[place];
            result.weak += usize::from(!(pivot.abs() >= T::from_f64(PIVOT_RATIO) * largest));
            if !(pivot.abs() >= smallest) {
                if pivot.abs() <= rounding && largest <= negligible {
                    dropped.push(place);
                }
                own[place] = smallest.copysign(pivot);
                result.replaced += 1;
            }
            let inverse = T::ONE / own[place];
            let rest = &own[place + 1..];
            for row in below.chunks_exact_mut(size).take(end - k - 1) {
                let row = &mut row[start..end];
                let factor = row[place] * inverse;
                row[place] = factor;
                if factor != T::ZERO {
                    add_scaled(&mut row[place + 1..], -factor, rest);
                }
            }
        }
        let rows = size - end;
        if rows == 0 {
            drop_pivots(&mut matrix[start * size..], size, start, &dropped);
            break;
        }
        let parallel = parallel && rows * rows * count > PARALLEL_WORK;
        let (first, rest) = (start * size, end * size);
        let right = Right::solved(
            &matrix[first + start..rest],
            &matrix[first + end..rest],
            size,
            rows,
            parallel,
        );
        let copy = |row: usize, target: &mut [T]| right.copy_row(row, &mut target[end..]);
        let targets = matrix[first..rest].chunks_exact_mut(size);
        targets
            .enumerate()
            .for_each(|(row, target)| copy(row, target));
        dropped.retain(|&k| {
            let row = &matrix[first + k * size..][end..size];
            largest_magnitude(row) <= negligible
        });
        drop_pivots(&mut matrix[first..rest], size, start, &dropped);
        // The rows of `L` below these pivots.
        let upper = &matrix[first..rest];
        let inverses: Vec<T> = (0..count)
            .map(|k| T::ONE / upper[k * size + start + k])
            .collect();
        lower.clear();
        lower.resize(rows * count, T::ZERO);
        let transpose = |first: usize, rows: &mut [T]| {
            for (k, (row, inverse)) in upper.chunks_exact(size).zip(&inverses).enumerate() {
                let places = rows[k..].iter_mut().step_by(count);
                for (place, value) in places.zip(&row[end + first..]) {
                    *place = *value * *inverse;
                }
            }
        };
        let part = if parallel {
            rows.div_ceil(3 * thread_count())
        } else {
            rows
        };
        for_each_chunk(&mut lower, part * count, |index, rows| {
            transpose(index * part, rows);
        });
        let is_weak = !(largest_magnitude(&lower) <= T::from_f64(1.0 / PIVOT_RATIO));
        result.weak += usize::from(is_weak);
        let left = Left::new(&lower, count, count, parallel);
        let target = &mut matrix[rest + end..];
        if parallel {
            // Rows further down take less time, so there are more parts.
            let part = rows.div_ceil(6 * thread_count());
            let part = part.next_multiple_of(left.granularity());
            for_each_chunk(target, part * size, |index, target| {
                subtract_symmetric_product(target, size, &left, &right, index * part);
            });
        } else {
            subtract_symmetric_product(target, size, &left, &right, 0);
        }
    }
    result
}

/// Lets the unknowns of some pivots become zero. `rows` are those of a block with the pivots
/// from `start` on.
fn drop_pivots<T: Precision>(rows: &mut [T], size: usize, start: usize, dropped: &[usize]) {
    for &k in dropped {
        rows[k * size + start + k] = T::from_f64(DROPPED);
        for row in rows.chunks_exact_mut(size).skip(k + 1).take(BLOCK) {
            row[start + k] = T::ZERO;
        }
    }
}

fn exchange_rows<T: Precision>(matrix: &mut [T], size: usize, row: usize, other: usize) {
    if row != other {
        let (top, bottom) = matrix.split_at_mut(other * size);
        top[row * size..][..size].swap_with_slice(&mut bottom[..size]);
    }
}

type Columns = std::ops::Range<usize>;

/// Copies columns, beginning with the row that has the number of the first one, into a
/// matrix that is stored column by column.
fn load_columns<T: Precision>(matrix: &[T], size: usize, columns: Columns, panel: &mut Vec<T>) {
    let rows = size - columns.start;
    panel.clear();
    panel.resize(rows * columns.len(), T::ZERO);
    for (i, row) in matrix[columns.start * size..]
        .chunks_exact(size)
        .enumerate()
    {
        for (column, value) in panel.chunks_exact_mut(rows).zip(&row[columns.clone()]) {
            column[i] = *value;
        }
    }
}

fn store_columns<T: Precision>(matrix: &mut [T], size: usize, columns: Columns, panel: &[T]) {
    let rows = size - columns.start;
    let first = columns.start * size;
    for (i, row) in matrix[first..].chunks_exact_mut(size).enumerate() {
        for (column, value) in panel.chunks_exact(rows).zip(&mut row[columns.clone()]) {
            *value = column[i];
        }
    }
}

/// Factorizes a matrix that is stored column by column until no column has a usable
/// pivot, and returns the number of pivots.
///
/// The first `candidates` rows may contain pivots. `exchange` is called for every
/// exchange of columns.
fn factorize_panel<T: Precision>(
    panel: &mut [T],
    rows: usize,
    candidates: usize,
    (pivoting, must_replace): (&Pivoting, bool),
    result: &mut Elimination,
    mut exchange: impl FnMut(usize, usize),
) -> usize {
    let width = panel.len() / rows;
    let &Pivoting {
        smallest,
        can_delay,
        ..
    } = pivoting;
    let smallest = T::from_f64(smallest);
    for k in 0..width {
        let found = (k..width).find_map(|index| {
            let column = &panel[index * rows..][..rows];
            let largest = largest_magnitude(&column[k..candidates]);
            let row = (k..candidates).find(|&row| column[row].abs() == largest);
            let is_usable = must_replace
                || largest >= smallest
                    && (!can_delay
                        || largest
                            >= T::from_f64(PIVOT_RATIO) * largest_magnitude(&column[candidates..]));
            is_usable.then_some((row.unwrap_or(k), index))
        });
        let Some((pivot_row, index)) = found else {
            return k;
        };
        if index != k {
            let (left, right) = panel.split_at_mut(index * rows);
            left[k * rows..][..rows].swap_with_slice(&mut right[..rows]);
            exchange(k, index);
        }
        result.exchanges.push(pivot_row);
        if pivot_row != k {
            for column in panel.chunks_exact_mut(rows) {
                column.swap(k, pivot_row);
            }
        }
        let (left, right) = panel.split_at_mut((k + 1) * rows);
        let (head, factors) = left[k * rows..].split_at_mut(k + 1);
        let pivot = &mut head[k];
        let is_usable = pivot.abs() >= smallest;
        if !is_usable {
            // Below the rounding errors, the equation depends on the others and its unknown
            // can have any value. It becomes zero, as a small pivot would amplify the errors.
            *pivot = if pivot.abs() > T::from_f64(T::ROUNDING) {
                smallest.copysign(*pivot)
            } else {
                T::from_f64(DROPPED)
            };
            result.replaced += 1;
        }
        let inverse = T::ONE / *pivot;
        for factor in factors.iter_mut() {
            *factor *= inverse;
        }
        for column in right.chunks_exact_mut(rows) {
            let (head, rest) = column.split_at_mut(k + 1);
            if head[k] != T::ZERO {
                add_scaled(rest, -head[k], factors);
            }
        }
    }
    width
}

/// The largest magnitude, ignoring values that are not numbers.
fn largest_magnitude<T: Precision>(values: &[T]) -> T {
    let (chunks, rest) = values.as_chunks::<8>();
    let mut largest = [T::ZERO; 8];
    for chunk in chunks {
        for (l, value) in largest.iter_mut().zip(chunk) {
            let value = value.abs();
            *l = if value > *l { value } else { *l };
        }
    }
    let rest = rest.iter().map(|x| x.abs());
    let larger = |a, b| if b > a { b } else { a };
    largest.into_iter().chain(rest).fold(T::ZERO, larger)
}

/// Applies the pivots of some rows to other columns of these rows and all below.
fn update<T: Precision>(
    matrix: &mut [T],
    size: usize,
    pivots: Columns,
    columns: Columns,
    parallel: bool,
) {
    if pivots.is_empty() || columns.is_empty() {
        return;
    }
    let (inner, rows) = (pivots.len(), size - pivots.end);
    let rest = pivots.end * size;
    let parallel = parallel && rows * columns.len() * inner > PARALLEL_WORK;
    let (first, count) = (pivots.start * size, columns.len());
    // Rows of U.
    let upper = &matrix[first..rest];
    let right = Right::solved(
        &upper[pivots.start..],
        &upper[columns.start..],
        size,
        count,
        parallel,
    );
    let copy = |row: usize, target: &mut [T]| {
        right.copy_row(row, &mut target[columns.clone()]);
    };
    if parallel {
        for_each_chunk(&mut matrix[first..rest], size, copy);
    } else {
        let rows = matrix[first..rest].chunks_exact_mut(size);
        rows.enumerate().for_each(|(row, target)| copy(row, target));
    }
    if rows == 0 {
        return;
    }
    let left = Left::new(&matrix[rest + pivots.start..], size, inner, parallel);
    let target = &mut matrix[rest + columns.start..];
    if parallel {
        // More parts than threads, as some threads may be busy with something else.
        let part = rows.div_ceil(3 * thread_count());
        let part = part.next_multiple_of(left.granularity());
        for_each_chunk(target, part * size, |index, target| {
            subtract_product(target, size, &left, &right, index * part);
        });
    } else {
        subtract_product(target, size, &left, &right, 0);
    }
}

fn exchange_columns<T: Precision>(matrix: &mut [T], size: usize, a: usize, b: usize) {
    for row in matrix.chunks_exact_mut(size) {
        row.swap(a, b);
    }
}
