//! Products of dense matrices.
//!
//! Both factors are copied into an order in which the innermost loop reads them without
//! gaps. That loop keeps a small tile of the result in registers.

use crate::level::{Level, level};
use crate::pool::{for_each_chunk, thread_count};
use crate::real::Real;
use crate::vector::vectorized;

/// The innermost loops for one kind of numbers.
pub trait Tiles: Sized {
    /// Size of the tiles: rows and columns.
    fn tile(level: Level) -> (usize, usize);

    /// Subtracts the product of two panels from a tile of the target.
    fn subtract_tile(level: Level, a: &[Self], b: &[Self], target: &mut [Self], stride: usize);
}

/// Values in the largest tile.
const LARGEST_TILE: usize = 8 * 48;

/// Bytes of the left factor that are used repeatedly, which should fit into the cache of each
/// core.
const CACHED: usize = 256 * 1024;

/// A left factor, prepared for products.
pub struct Left<T> {
    level: Level,
    rows: usize,
    inner: usize,
    /// Panels with the rows of a tile, stored column by column.
    values: Vec<T>,
}

/// A right factor, prepared for products.
pub struct Right<T> {
    level: Level,
    inner: usize,
    columns: usize,
    /// Panels with the columns of a tile, stored row by row.
    values: Vec<T>,
}

impl<T: Real> Left<T> {
    /// `values` has rows at a distance of `stride`, which start with `inner` values.
    ///
    /// If `parallel` is set, several threads copy them.
    pub fn new(values: &[T], stride: usize, inner: usize, parallel: bool) -> Self {
        Self::with_level(level(), values, (stride, inner), parallel)
    }

    fn with_level(
        level: Level,
        values: &[T],
        (stride, inner): (usize, usize),
        parallel: bool,
    ) -> Self {
        assert!(inner <= stride);
        let height = T::tile(level).0;
        let rows = (values.len() + stride - inner) / stride;
        let mut packed = vec![T::ZERO; rows.div_ceil(height) * height * inner];
        if inner > 0 {
            for_each_panel(&mut packed, height * inner, parallel, |index, panel| {
                let rows = values[index * height * stride..].chunks(stride);
                for (i, row) in rows.take(height).enumerate() {
                    let places = panel[i..].iter_mut().step_by(height);
                    for (place, value) in places.zip(&row[..inner]) {
                        *place = *value;
                    }
                }
            });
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
        T::tile(self.level).0
    }
}

impl<T: Real> Right<T> {
    /// `values` has rows at a distance of `stride`, which start with `columns` values.
    pub fn new(values: &[T], stride: usize, columns: usize, parallel: bool) -> Self {
        Self::with_level(level(), None, values, (stride, columns), parallel)
    }

    /// The same for values that are multiplied by the inverse of `lower` first.
    ///
    /// This square matrix also has
    /// rows at a distance of `stride`, whose diagonal and upper part are not used, as if
    /// the diagonal was one. If `parallel` is set, several threads do this.
    pub fn solved(
        lower: &[T],
        values: &[T],
        stride: usize,
        columns: usize,
        parallel: bool,
    ) -> Self {
        Self::with_level(level(), Some(lower), values, (stride, columns), parallel)
    }

    fn with_level(
        level: Level,
        lower: Option<&[T]>,
        values: &[T],
        (stride, columns): (usize, usize),
        parallel: bool,
    ) -> Self {
        assert!(columns <= stride);
        let width = T::tile(level).1;
        let inner = (values.len() + stride - columns) / stride;
        let mut packed = vec![T::ZERO; columns.div_ceil(width) * width * inner];
        if inner > 0 {
            for_each_panel(&mut packed, width * inner, parallel, |index, panel| {
                let first = index * width;
                let count = width.min(columns - first);
                for (row, target) in values.chunks(stride).zip(panel.chunks_exact_mut(width)) {
                    target[..count].copy_from_slice(&row[first..first + count]);
                }
                if let Some(lower) = lower {
                    solve_lower(lower, stride, panel, width);
                }
            });
        }
        Right {
            level,
            inner,
            columns,
            values: packed,
        }
    }
}

impl<T: Real> Right<T> {
    /// Copies a row of the prepared factor.
    pub fn copy_row(&self, row: usize, target: &mut [T]) {
        let width = T::tile(self.level).1;
        let panels = self.values.chunks_exact(width * self.inner);
        for (panel, target) in panels.zip(target[..self.columns].chunks_mut(width)) {
            target.copy_from_slice(&panel[row * width..][..target.len()]);
        }
    }
}

fn for_each_panel<T: Real>(
    values: &mut [T],
    size: usize,
    parallel: bool,
    work: impl Fn(usize, &mut [T]) + Sync,
) {
    let panels = values.len() / size;
    // Several panels per task.
    let group = if parallel {
        panels.div_ceil(2 * thread_count())
    } else {
        panels
    };
    // Factors can be empty.
    let group = group.max(1);
    for_each_chunk(values, group * size, |index, part| {
        for (offset, panel) in part.chunks_exact_mut(size).enumerate() {
            work(index * group + offset, panel);
        }
    });
}

/// Multiplies a matrix with rows of length `width` by the inverse of a triangular one.
fn solve_lower<T: Real>(lower: &[T], stride: usize, values: &mut [T], width: usize) {
    vectorized(|| {
        for (i, factors) in lower.chunks(stride).enumerate() {
            let (known, rest) = values.split_at_mut(i * width);
            let target = &mut rest[..width];
            for (factor, row) in factors[..i].iter().zip(known.chunks_exact(width)) {
                for (t, value) in target.iter_mut().zip(row) {
                    *t -= *factor * *value;
                }
            }
        }
    });
}

/// Subtracts some rows of a product, beginning with `first`, from `target`.
///
/// The rows of the target have a distance of `stride` and begin with the columns of
/// the product. `first` must be a multiple of [`Left::granularity`].
pub fn subtract_product<T: Real>(
    target: &mut [T],
    stride: usize,
    left: &Left<T>,
    right: &Right<T>,
    first: usize,
) {
    subtract(target, stride, (left, right), first, false);
}

/// The same for a square product of which only the diagonal and the part above it matter.
/// Some of the values below are changed as well.
pub fn subtract_symmetric_product<T: Real>(
    target: &mut [T],
    stride: usize,
    left: &Left<T>,
    right: &Right<T>,
    first: usize,
) {
    subtract(target, stride, (left, right), first, true);
}

fn subtract<T: Real>(
    target: &mut [T],
    stride: usize,
    (left, right): (&Left<T>, &Right<T>),
    first: usize,
    is_upper: bool,
) {
    let (inner, columns) = (left.inner, right.columns);
    let (height, width) = T::tile(left.level);
    if columns == 0 || inner == 0 || target.is_empty() {
        return;
    }
    assert_eq!(left.level, right.level);
    assert_eq!(inner, right.inner);
    assert_eq!(first % height, 0);
    assert!(columns <= stride);
    let rows = (target.len() + stride - columns) / stride;
    assert!(first + rows <= left.rows);
    let block = (CACHED / size_of::<T>() / inner / height).max(1) * height;
    let mut tile_values = [T::ZERO; LARGEST_TILE];
    for block_start in (0..rows).step_by(block) {
        let block_end = (block_start + block).min(rows);
        for (panel, b) in right.values.chunks_exact(width * inner).enumerate() {
            let column = panel * width;
            let count = width.min(columns - column);
            for row in (block_start..block_end).step_by(height) {
                if is_upper && first + row >= column + count {
                    // The tiles further down are below the diagonal as well.
                    break;
                }
                let a = &left.values[(first + row) * inner..][..height * inner];
                let is_whole = count == width && row + height <= rows;
                if is_whole {
                    let place = &mut target[row * stride + column..];
                    T::subtract_tile(left.level, a, b, place, stride);
                } else {
                    // Tiles at the edges go through a complete one.
                    tile_values.fill(T::ZERO);
                    T::subtract_tile(left.level, a, b, &mut tile_values, width);
                    for (i, values) in tile_values.chunks(width).enumerate() {
                        if row + i >= rows || i >= height {
                            break;
                        }
                        let place = &mut target[(row + i) * stride + column..][..count];
                        for (t, value) in place.iter_mut().zip(values) {
                            *t += *value;
                        }
                    }
                }
            }
        }
    }
}

/// Implements the loops with the sizes of the tiles for each level.
macro_rules! implement_tiles {
    ($kind:ident, $module:ident, $avx2:expr, $avx512:expr) => {
        impl Tiles for $kind {
            fn tile(level: Level) -> (usize, usize) {
                match level {
                    Level::Portable => (4, 4),
                    #[cfg(target_arch = "x86_64")]
                    Level::Avx2 => $avx2,
                    #[cfg(target_arch = "x86_64")]
                    Level::Avx512 => $avx512,
                }
            }

            fn subtract_tile(
                level: Level,
                a: &[Self],
                b: &[Self],
                target: &mut [Self],
                stride: usize,
            ) {
                let (height, width) = Self::tile(level);
                let inner = a.len() / height;
                assert_eq!(b.len(), inner * width);
                assert!(target.len() >= (height - 1) * stride + width);
                match level {
                    Level::Portable => tile_portable(a, b, target, stride),
                    #[cfg(target_arch = "x86_64")]
                    // SAFETY: The level is only chosen if the processor has these instructions,
                    // and the lengths have been checked above.
                    Level::Avx2 => unsafe {
                        let target = target.as_mut_ptr();
                        $module::tile_avx2(inner, a.as_ptr(), b.as_ptr(), target, stride);
                    },
                    #[cfg(target_arch = "x86_64")]
                    // SAFETY: As above.
                    Level::Avx512 => unsafe {
                        let target = target.as_mut_ptr();
                        $module::tile_avx512(inner, a.as_ptr(), b.as_ptr(), target, stride);
                    },
                }
            }
        }
    };
}

implement_tiles!(f64, double, (6, 8), (8, 24));
implement_tiles!(f32, single, (6, 16), (8, 48));

fn tile_portable<T: Real>(a: &[T], b: &[T], target: &mut [T], stride: usize) {
    let mut sums = [[T::ZERO; 4]; 4];
    for (a, b) in a.as_chunks::<4>().0.iter().zip(b.as_chunks::<4>().0) {
        for (sums, a) in sums.iter_mut().zip(a) {
            for (sum, b) in sums.iter_mut().zip(b) {
                *sum += *a * *b;
            }
        }
    }
    for (sums, target) in sums.iter().zip(target.chunks_mut(stride)) {
        for (t, sum) in target.iter_mut().zip(sums) {
            *t -= *sum;
        }
    }
}

/// Defines the loops for x86. `$few` and `$many` are the numbers in a vector.
#[cfg(target_arch = "x86_64")]
macro_rules! define_x86_tiles {
    (
        $module:ident, $kind:ident,
        $few:literal: $load256:ident, $set256:ident, $subtract256:ident, $store256:ident,
        $many:literal: $load512:ident, $set512:ident, $subtract512:ident, $store512:ident
    ) => {
        mod $module {
            use std::arch::x86_64::{
                $load256, $load512, $set256, $set512, $store256, $store512, $subtract256,
                $subtract512,
            };

            /// Subtracts the product of panels with 6 rows and the columns of 2 vectors.
            ///
            /// # Safety
            /// `a` must be valid for 6 values and `b` for 2 vectors, both `inner` times, and
            /// `target` for 6 rows of 2 vectors at a distance of `stride`.
            #[target_feature(enable = "avx2,fma")]
            pub(super) unsafe fn tile_avx2(
                inner: usize,
                a: *const $kind,
                b: *const $kind,
                target: *mut $kind,
                stride: usize,
            ) {
                // SAFETY: All accesses are inside of the ranges promised by the caller.
                unsafe {
                    let place = |i: usize, j: usize| target.add(i * stride + $few * j);
                    let mut t: [[_; 2]; 6] =
                        std::array::from_fn(|i| std::array::from_fn(|j| $load256(place(i, j))));
                    for k in 0..inner {
                        let row = b.add(2 * $few * k);
                        let (b0, b1) = ($load256(row), $load256(row.add($few)));
                        for (i, t) in t.iter_mut().enumerate() {
                            let factor = $set256(*a.add(6 * k + i));
                            t[0] = $subtract256(factor, b0, t[0]);
                            t[1] = $subtract256(factor, b1, t[1]);
                        }
                    }
                    for (i, t) in t.iter().enumerate() {
                        for (j, t) in t.iter().enumerate() {
                            $store256(place(i, j), *t);
                        }
                    }
                }
            }

            /// Subtracts the product of panels with 8 rows and the columns of 3 vectors.
            ///
            /// # Safety
            /// As for [`tile_avx2`] with these numbers.
            #[target_feature(enable = "avx512f")]
            pub(super) unsafe fn tile_avx512(
                inner: usize,
                a: *const $kind,
                b: *const $kind,
                target: *mut $kind,
                stride: usize,
            ) {
                // SAFETY: All accesses are inside of the ranges promised by the caller.
                unsafe {
                    let place = |i: usize, j: usize| target.add(i * stride + $many * j);
                    let mut t: [[_; 3]; 8] =
                        std::array::from_fn(|i| std::array::from_fn(|j| $load512(place(i, j))));
                    for k in 0..inner {
                        let row = b.add(3 * $many * k);
                        let b: [_; 3] = std::array::from_fn(|j| $load512(row.add($many * j)));
                        for (i, t) in t.iter_mut().enumerate() {
                            let factor = $set512(*a.add(8 * k + i));
                            t[0] = $subtract512(factor, b[0], t[0]);
                            t[1] = $subtract512(factor, b[1], t[1]);
                            t[2] = $subtract512(factor, b[2], t[2]);
                        }
                    }
                    for (i, t) in t.iter().enumerate() {
                        for (j, t) in t.iter().enumerate() {
                            $store512(place(i, j), *t);
                        }
                    }
                }
            }
        }
    };
}

#[cfg(target_arch = "x86_64")]
define_x86_tiles!(
    double, f64,
    4: _mm256_loadu_pd, _mm256_set1_pd, _mm256_fnmadd_pd, _mm256_storeu_pd,
    8: _mm512_loadu_pd, _mm512_set1_pd, _mm512_fnmadd_pd, _mm512_storeu_pd
);
#[cfg(target_arch = "x86_64")]
define_x86_tiles!(
    single, f32,
    8: _mm256_loadu_ps, _mm256_set1_ps, _mm256_fnmadd_ps, _mm256_storeu_ps,
    16: _mm512_loadu_ps, _mm512_set1_ps, _mm512_fnmadd_ps, _mm512_storeu_ps
);

#[cfg(test)]
mod tests {
    use super::*;
    use crate::level::supported;

    #[test]
    fn products_match_the_definition() {
        compare_products::<f64>();
        compare_products::<f32>();
    }

    fn compare_products<T: Real>() {
        // Rounding errors of sums with terms of up to 25.
        let tolerance = 1e6 * T::EPSILON;
        let value = |i: usize| T::from_f64(((i * 7919) % 1009) as f64 / 100.0 - 5.0);
        for level in supported() {
            let sizes = [(1, 1, 1), (8, 5, 48), (37, 13, 53), (300, 130, 31)];
            for (rows, inner, columns) in [&sizes[..], &[(0, 3, 4), (4, 3, 0)]].concat() {
                // The factors and the target are parts of larger matrices.
                let (left_stride, right_stride, stride) = (inner + 2, columns + 1, columns + 3);
                let a: Vec<T> = (0..rows * left_stride).map(value).collect();
                let b: Vec<T> = (0..inner * right_stride).map(|i| value(i + 50)).collect();
                let left = Left::with_level(level, &a, (left_stride, inner), rows > 100);
                let right = Right::with_level(level, None, &b, (right_stride, columns), rows > 100);
                assert_eq!(left.rows(), rows);
                let mut target = vec![T::ONE; rows * stride];
                let half = rows / 2 / left.granularity() * left.granularity();
                let (upper, lower) = target.split_at_mut(half * stride);
                subtract_product(upper, stride, &left, &right, 0);
                subtract_product(lower, stride, &left, &right, half);
                for row in 0..rows {
                    for column in 0..stride {
                        let entry = |k: usize| {
                            let factor = a[row * left_stride + k].to_f64();
                            factor * b[k * right_stride + column].to_f64()
                        };
                        let expected = if column < columns {
                            1.0 - (0..inner).map(entry).sum::<f64>()
                        } else {
                            1.0
                        };
                        let error = target[row * stride + column].to_f64() - expected;
                        assert!(error.abs() < tolerance, "{level:?} {row} {column}");
                    }
                }
            }
        }
    }

    #[test]
    fn triangular_systems_are_solved() {
        let (inner, columns, stride) = (9, 30, 41);
        let value = |i: usize| ((i * 7919) % 1009) as f64 / 1000.0;
        // The first columns are the triangular matrix, the others the right-hand side.
        let matrix: Vec<f64> = (0..inner * stride).map(value).collect();
        for level in supported() {
            let values = &matrix[inner..];
            let right = Right::with_level(level, Some(&matrix), values, (stride, columns), true);
            let mut solution = vec![0.0; inner * columns];
            for (i, row) in solution.chunks_mut(columns).enumerate() {
                right.copy_row(i, row);
            }
            for i in 0..inner {
                for j in 0..columns {
                    let known = (0..i).map(|k| matrix[i * stride + k] * solution[k * columns + j]);
                    let sum = known.sum::<f64>() + solution[i * columns + j];
                    assert!((sum - matrix[i * stride + inner + j]).abs() < 1e-12);
                }
            }
        }
    }
}
