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

/// Partially factorizes a square matrix in place, eliminating the first `pivots` unknowns.
///
/// Rows are exchanged only among the first `pivots` ones; `exchanges[k]` is the
/// row exchanged with row `k`. Pivots smaller than `smallest` are replaced by
/// it, and their number is returned. The unit diagonal of `L` is not stored.
pub(crate) fn factorize(
    matrix: &mut [f64],
    size: usize,
    pivots: usize,
    smallest: f64,
    exchanges: &mut Vec<usize>,
    threads: usize,
) -> usize {
    let mut replaced = 0;
    let mut upper = Vec::new();
    let mut start = 0;
    while start < pivots {
        let end = (start + BLOCK).min(pivots);
        // Factorize the columns of the block over all rows.
        for k in start..end {
            let pivot_row = (k..pivots)
                .max_by(|&a, &b| {
                    let magnitude = |row: usize| matrix[row * size + k].abs();
                    magnitude(a).total_cmp(&magnitude(b))
                })
                .unwrap_or(k);
            exchanges.push(pivot_row);
            let (top, bottom) = matrix.split_at_mut((k + 1) * size);
            let pivot = &mut top[k * size..];
            if pivot_row != k {
                let other = (pivot_row - k - 1) * size;
                pivot.swap_with_slice(&mut bottom[other..other + size]);
            }
            if pivot[k].abs() < smallest || pivot[k].is_nan() {
                pivot[k] = if pivot[k] < 0.0 { -smallest } else { smallest };
                replaced += 1;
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
        }
        // Rows of U to the right of the block.
        for k in start..end {
            for i in k + 1..end {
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
            for k in start..end {
                upper.extend_from_slice(&matrix[k * size + end..(k + 1) * size]);
            }
            let shape = (end - start, count);
            let rest = &mut matrix[end * size..];
            if threads > 1 && count * count * (end - start) > PARALLEL_WORK {
                let rows = count.div_ceil(threads);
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
        start = end;
    }
    replaced
}
