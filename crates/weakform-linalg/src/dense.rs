//! Kernels for dense matrices stored by rows.

use std::num::NonZero;
use std::thread;

/// Number of pivots eliminated before the rest of the matrix is updated.
const BLOCK: usize = 48;
/// Updates with fewer multiplications than this run on the calling thread.
const PARALLEL_WORK: usize = 4_000_000;

/// Number of threads used for parallel work.
pub fn thread_count() -> usize {
    thread::available_parallelism().map_or(1, NonZero::get)
}

/// Subtracts `L U` from `target`, where each row of `target` starts with its row of `L`.
///
/// `rows` has rows of length `stride` with `width` entries of `L` at `left` and
/// the target at `right`. `upper` holds `width` rows of `U` with length `count`.
fn update_rows(
    rows: &mut [f64],
    stride: usize,
    left: usize,
    right: usize,
    upper: &[f64],
    (width, count): (usize, usize),
) {
    for row in rows.chunks_mut(stride) {
        let (head, tail) = row.split_at_mut(right);
        let factors = &head[left..left + width];
        let target = &mut tail[..count];
        let mut k = 0;
        while k + 4 <= width {
            let f: [f64; 4] = std::array::from_fn(|i| factors[k + i]);
            if f != [0.0; 4] {
                let u: [&[f64]; 4] =
                    std::array::from_fn(|i| &upper[(k + i) * count..(k + i + 1) * count]);
                for (j, t) in target.iter_mut().enumerate() {
                    *t -= f[0] * u[0][j] + f[1] * u[1][j] + f[2] * u[2][j] + f[3] * u[3][j];
                }
            }
            k += 4;
        }
        for k in k..width {
            let factor = factors[k];
            if factor != 0.0 {
                for (t, u) in target.iter_mut().zip(&upper[k * count..(k + 1) * count]) {
                    *t -= factor * u;
                }
            }
        }
    }
}

/// How a front eliminates its unknowns.
pub(crate) struct Pivoting {
    /// Pivots have to be at least this large.
    pub smallest: f64,
    /// Whether unknowns without a usable pivot can be left to a later front.
    pub can_delay: bool,
    pub threads: usize,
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
/// which keeps rounding errors from growing.
const PIVOT_RATIO: f64 = 1e-3;
/// Passing on more unknowns than this costs too much; the matrix is singular anyway.
const MAX_DELAYED: usize = 500;

/// Partially factorizes a square matrix in place, eliminating the first unknowns.
///
/// Rows and columns are exchanged only among those of the `labels`, which follow
/// the columns. The unit diagonal of `L` is not stored.
pub(crate) fn factorize(
    matrix: &mut [f64],
    size: usize,
    labels: &mut [u32],
    pivoting: &Pivoting,
) -> Elimination {
    let candidates = labels.len();
    let &Pivoting {
        smallest,
        can_delay,
        threads,
    } = pivoting;
    let mut result = Elimination {
        eliminated: 0,
        exchanges: Vec::with_capacity(candidates),
        replaced: 0,
    };
    let mut upper = Vec::new();
    let mut must_replace = false;
    // Number of columns tried in vain since the last pivot.
    let mut failed = 0;
    let mut start = 0;
    while start < candidates {
        if failed >= candidates - start {
            if can_delay && candidates - start <= MAX_DELAYED {
                break;
            }
            must_replace = true;
        }
        let end = (start + BLOCK).min(candidates);
        // Factorize the columns of the block over all rows.
        let mut k = start;
        while k < end {
            let found = (k..end).find_map(|column| {
                let magnitude = |row: usize| matrix[row * size + column].abs();
                let row = (k..candidates)
                    .max_by(|&a, &b| magnitude(a).total_cmp(&magnitude(b)))
                    .unwrap_or(k);
                let pivot = magnitude(row);
                let is_usable = must_replace
                    || pivot >= smallest
                        && (!can_delay
                            || (candidates..size).all(|i| pivot >= PIVOT_RATIO * magnitude(i)));
                is_usable.then_some((row, column))
            });
            let Some((pivot_row, column)) = found else {
                break;
            };
            if column != k {
                exchange_columns(matrix, size, k, column);
                labels.swap(k, column);
            }
            result.exchanges.push(pivot_row);
            let (top, bottom) = matrix.split_at_mut((k + 1) * size);
            let pivot = &mut top[k * size..];
            if pivot_row != k {
                let other = (pivot_row - k - 1) * size;
                pivot.swap_with_slice(&mut bottom[other..other + size]);
            }
            if pivot[k].abs() < smallest || pivot[k].is_nan() {
                pivot[k] = if pivot[k] < 0.0 { -smallest } else { smallest };
                result.replaced += 1;
            }
            let inverse = 1.0 / pivot[k];
            for row in bottom.chunks_exact_mut(size) {
                if row[k] != 0.0 {
                    let factor = row[k] * inverse;
                    row[k] = factor;
                    for (r, p) in row[k + 1..end].iter_mut().zip(&pivot[k + 1..end]) {
                        *r -= factor * p;
                    }
                }
            }
            k += 1;
        }
        let done = k;
        if done == start {
            // Try other columns first.
            failed += end - start;
            for (i, column) in (start..end).enumerate() {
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
        // Rows of U to the right of the block.
        for k in start..done {
            for i in k + 1..done {
                let (top, bottom) = matrix.split_at_mut(i * size);
                let factor = bottom[k];
                if factor != 0.0 {
                    let source = &top[k * size + end..(k + 1) * size];
                    for (t, s) in bottom[end..size].iter_mut().zip(source) {
                        *t -= factor * s;
                    }
                }
            }
        }
        let count = size - end;
        if count > 0 {
            upper.clear();
            for k in start..done {
                upper.extend_from_slice(&matrix[k * size + end..(k + 1) * size]);
            }
            let shape = (done - start, count);
            let rest = &mut matrix[done * size..];
            if threads > 1 && count * count * (done - start) > PARALLEL_WORK {
                let rows = (size - done).div_ceil(threads);
                thread::scope(|scope| {
                    for chunk in rest.chunks_mut(rows * size) {
                        let upper = &upper;
                        scope.spawn(move || update_rows(chunk, size, start, end, upper, shape));
                    }
                });
            } else {
                update_rows(rest, size, start, end, &upper, shape);
            }
        }
        start = done;
    }
    result.eliminated = start;
    result
}

fn exchange_columns(matrix: &mut [f64], size: usize, a: usize, b: usize) {
    for row in matrix.chunks_exact_mut(size) {
        row.swap(a, b);
    }
}
