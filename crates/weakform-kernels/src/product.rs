//! Products of dense matrices.
//!
//! Both factors are copied into an order in which the innermost loop reads them without
//! gaps. That loop keeps a small tile of the result in registers.

use crate::level::{Level, level};

/// Size of the tiles: rows and columns.
fn tile(level: Level) -> (usize, usize) {
    match level {
        Level::Portable => (4, 4),
        #[cfg(target_arch = "x86_64")]
        Level::Avx2 => (6, 8),
        #[cfg(target_arch = "x86_64")]
        Level::Avx512 => (8, 24),
    }
}

/// Number of values of the left factor that are used repeatedly, which should fit
/// into the cache of each core.
const CACHED: usize = 32 * 1024;

/// A left factor, prepared for products.
pub struct Left {
    level: Level,
    rows: usize,
    inner: usize,
    /// Panels with the rows of a tile, stored column by column.
    values: Vec<f64>,
}

/// A right factor, prepared for products.
pub struct Right {
    level: Level,
    inner: usize,
    columns: usize,
    /// Panels with the columns of a tile, stored row by row.
    values: Vec<f64>,
}

impl Left {
    /// `values` has rows at a distance of `stride`, which start with `inner` values.
    pub fn new(values: &[f64], stride: usize, inner: usize) -> Self {
        Self::with_level(level(), values, stride, inner)
    }

    fn with_level(level: Level, values: &[f64], stride: usize, inner: usize) -> Self {
        assert!(inner <= stride);
        let height = tile(level).0;
        let rows = (values.len() + stride - inner) / stride;
        let mut packed = vec![0.0; rows.div_ceil(height) * height * inner];
        if inner > 0 {
            let panels = packed.chunks_exact_mut(height * inner);
            for (panel, rows) in panels.zip(values.chunks(height * stride)) {
                for (i, row) in rows.chunks(stride).enumerate() {
                    let places = panel[i..].iter_mut().step_by(height);
                    for (place, value) in places.zip(&row[..inner]) {
                        *place = *value;
                    }
                }
            }
        }
        Left {
            level,
            rows,
            inner,
            values: packed,
        }
    }

    pub fn rows(&self) -> usize {
        self.rows
    }

    /// Products can be divided between threads at multiples of this number of rows.
    pub fn granularity(&self) -> usize {
        tile(self.level).0
    }
}

impl Right {
    /// `values` has rows at a distance of `stride`, which start with `columns` values.
    pub fn new(values: &[f64], stride: usize, columns: usize) -> Self {
        Self::with_level(level(), values, stride, columns)
    }

    fn with_level(level: Level, values: &[f64], stride: usize, columns: usize) -> Self {
        assert!(columns <= stride);
        let width = tile(level).1;
        let inner = (values.len() + stride - columns) / stride;
        let mut packed = vec![0.0; columns.div_ceil(width) * width * inner];
        if inner > 0 {
            for (k, row) in values.chunks(stride).enumerate() {
                let panels = packed.chunks_exact_mut(width * inner);
                for (panel, row) in panels.zip(row[..columns].chunks(width)) {
                    panel[k * width..][..row.len()].copy_from_slice(row);
                }
            }
        }
        Right {
            level,
            inner,
            columns,
            values: packed,
        }
    }
}

/// Subtracts some rows of a product, beginning with `first`, from `target`.
///
/// The rows of the target have a distance of `stride` and begin with the columns of
/// the product. `first` must be a multiple of [`Left::granularity`].
pub fn subtract_product(
    target: &mut [f64],
    stride: usize,
    left: &Left,
    right: &Right,
    first: usize,
) {
    let (inner, columns) = (left.inner, right.columns);
    let (height, width) = tile(left.level);
    if columns == 0 || inner == 0 || target.is_empty() {
        return;
    }
    assert_eq!(left.level, right.level);
    assert_eq!(inner, right.inner);
    assert_eq!(first % height, 0);
    assert!(columns <= stride);
    let rows = (target.len() + stride - columns) / stride;
    assert!(first + rows <= left.rows);
    let block = (CACHED / inner / height).max(1) * height;
    let mut tile_values = [0.0; 8 * 24];
    for block_start in (0..rows).step_by(block) {
        let block_end = (block_start + block).min(rows);
        for (panel, b) in right.values.chunks_exact(width * inner).enumerate() {
            let column = panel * width;
            let count = width.min(columns - column);
            for row in (block_start..block_end).step_by(height) {
                let a = &left.values[(first + row) * inner..][..height * inner];
                let is_whole = count == width && row + height <= rows;
                if is_whole {
                    let place = &mut target[row * stride + column..];
                    subtract_tile(left.level, a, b, place, stride);
                } else {
                    // Tiles at the edges go through a complete one.
                    tile_values.fill(0.0);
                    subtract_tile(left.level, a, b, &mut tile_values, width);
                    for (i, values) in tile_values.chunks(width).enumerate() {
                        if row + i >= rows || i >= height {
                            break;
                        }
                        let place = &mut target[(row + i) * stride + column..][..count];
                        for (t, value) in place.iter_mut().zip(values) {
                            *t += value;
                        }
                    }
                }
            }
        }
    }
}

/// Subtracts the product of two panels from a tile of the target.
fn subtract_tile(level: Level, a: &[f64], b: &[f64], target: &mut [f64], stride: usize) {
    let (height, width) = tile(level);
    let inner = a.len() / height;
    assert_eq!(b.len(), inner * width);
    assert!(target.len() >= (height - 1) * stride + width);
    match level {
        Level::Portable => tile_portable(a, b, target, stride),
        #[cfg(target_arch = "x86_64")]
        // SAFETY: The level is only chosen if the processor has these instructions,
        // and the lengths have been checked above.
        Level::Avx2 => unsafe {
            x86::tile_avx2(inner, a.as_ptr(), b.as_ptr(), target.as_mut_ptr(), stride);
        },
        #[cfg(target_arch = "x86_64")]
        // SAFETY: As above.
        Level::Avx512 => unsafe {
            x86::tile_avx512(inner, a.as_ptr(), b.as_ptr(), target.as_mut_ptr(), stride);
        },
    }
}

fn tile_portable(a: &[f64], b: &[f64], target: &mut [f64], stride: usize) {
    let mut sums = [[0.0; 4]; 4];
    for (a, b) in a.as_chunks::<4>().0.iter().zip(b.as_chunks::<4>().0) {
        for (sums, a) in sums.iter_mut().zip(a) {
            for (sum, b) in sums.iter_mut().zip(b) {
                *sum += a * b;
            }
        }
    }
    for (sums, target) in sums.iter().zip(target.chunks_mut(stride)) {
        for (t, sum) in target.iter_mut().zip(sums) {
            *t -= sum;
        }
    }
}

#[cfg(target_arch = "x86_64")]
mod x86 {
    use std::arch::x86_64::{
        _mm256_broadcast_sd, _mm256_fnmadd_pd, _mm256_loadu_pd, _mm256_storeu_pd, _mm512_fnmadd_pd,
        _mm512_loadu_pd, _mm512_set1_pd, _mm512_storeu_pd,
    };

    /// Subtracts the product of panels with 6 rows and 8 columns.
    ///
    /// # Safety
    /// `a` must be valid for `6 * inner` values, `b` for `8 * inner`, and `target` for
    /// 6 rows of 8 values at a distance of `stride`.
    #[target_feature(enable = "avx2,fma")]
    pub(super) unsafe fn tile_avx2(
        inner: usize,
        a: *const f64,
        b: *const f64,
        target: *mut f64,
        stride: usize,
    ) {
        // SAFETY: All accesses are inside of the ranges promised by the caller.
        unsafe {
            let place = |i: usize, j: usize| target.add(i * stride + 4 * j);
            let mut t: [[_; 2]; 6] =
                std::array::from_fn(|i| std::array::from_fn(|j| _mm256_loadu_pd(place(i, j))));
            for k in 0..inner {
                let row = b.add(8 * k);
                let (b0, b1) = (_mm256_loadu_pd(row), _mm256_loadu_pd(row.add(4)));
                for (i, t) in t.iter_mut().enumerate() {
                    let factor = _mm256_broadcast_sd(&*a.add(6 * k + i));
                    t[0] = _mm256_fnmadd_pd(factor, b0, t[0]);
                    t[1] = _mm256_fnmadd_pd(factor, b1, t[1]);
                }
            }
            for (i, t) in t.iter().enumerate() {
                for (j, t) in t.iter().enumerate() {
                    _mm256_storeu_pd(place(i, j), *t);
                }
            }
        }
    }

    /// Subtracts the product of panels with 8 rows and 24 columns.
    ///
    /// # Safety
    /// As for [`tile_avx2`] with these numbers.
    #[target_feature(enable = "avx512f")]
    pub(super) unsafe fn tile_avx512(
        inner: usize,
        a: *const f64,
        b: *const f64,
        target: *mut f64,
        stride: usize,
    ) {
        // SAFETY: All accesses are inside of the ranges promised by the caller.
        unsafe {
            let place = |i: usize, j: usize| target.add(i * stride + 8 * j);
            let mut t: [[_; 3]; 8] =
                std::array::from_fn(|i| std::array::from_fn(|j| _mm512_loadu_pd(place(i, j))));
            for k in 0..inner {
                let row = b.add(24 * k);
                let b: [_; 3] = std::array::from_fn(|j| _mm512_loadu_pd(row.add(8 * j)));
                for (i, t) in t.iter_mut().enumerate() {
                    let factor = _mm512_set1_pd(*a.add(8 * k + i));
                    t[0] = _mm512_fnmadd_pd(factor, b[0], t[0]);
                    t[1] = _mm512_fnmadd_pd(factor, b[1], t[1]);
                    t[2] = _mm512_fnmadd_pd(factor, b[2], t[2]);
                }
            }
            for (i, t) in t.iter().enumerate() {
                for (j, t) in t.iter().enumerate() {
                    _mm512_storeu_pd(place(i, j), *t);
                }
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::level::supported;

    #[test]
    fn products_match_the_definition() {
        let value = |i: usize| ((i * 7919) % 1009) as f64 / 100.0 - 5.0;
        for level in supported() {
            for (rows, inner, columns) in [(1, 1, 1), (8, 5, 24), (37, 13, 53), (300, 130, 31)] {
                // The factors and the target are parts of larger matrices.
                let (left_stride, right_stride, stride) = (inner + 2, columns + 1, columns + 3);
                let a: Vec<f64> = (0..rows * left_stride).map(value).collect();
                let b: Vec<f64> = (0..inner * right_stride).map(|i| value(i + 50)).collect();
                let left = Left::with_level(level, &a, left_stride, inner);
                let right = Right::with_level(level, &b, right_stride, columns);
                assert_eq!(left.rows(), rows);
                let mut target = vec![1.0; rows * stride];
                let half = rows / 2 / left.granularity() * left.granularity();
                let (upper, lower) = target.split_at_mut(half * stride);
                subtract_product(upper, stride, &left, &right, 0);
                subtract_product(lower, stride, &left, &right, half);
                for row in 0..rows {
                    for column in 0..stride {
                        let entry = |k| a[row * left_stride + k] * b[k * right_stride + column];
                        let expected = if column < columns {
                            1.0 - (0..inner).map(entry).sum::<f64>()
                        } else {
                            1.0
                        };
                        let found = target[row * stride + column];
                        assert!((found - expected).abs() < 1e-10, "{level:?} {row} {column}");
                    }
                }
            }
        }
    }
}
