//! Sparse matrices of small dense blocks of equal size.

use std::ops::Range;
use std::sync::Mutex;

use weakform_kernels::{map, run, vectorized};

/// A sparse matrix whose entries are dense blocks, stored column by column.
#[derive(Clone, Debug)]
pub(crate) struct BlockMatrix<T> {
    /// Rows and columns of each block.
    pub shape: [usize; 2],
    /// Number of block columns.
    pub width: usize,
    /// Range of the entries of each block row.
    pub starts: Vec<usize>,
    /// Block columns, sorted within each row.
    pub columns: Vec<u32>,
    pub values: Vec<T>,
}

/// Block rows that are handled as a unit by one thread.
pub(crate) const ROWS_PER_TASK: usize = 512;

impl<T: Copy> BlockMatrix<T> {
    pub fn height(&self) -> usize {
        self.starts.len() - 1
    }

    pub fn row(&self, row: usize) -> Range<usize> {
        self.starts[row]..self.starts[row + 1]
    }

    pub fn block(&self, entry: usize) -> &[T] {
        let size = self.shape[0] * self.shape[1];
        &self.values[entry * size..][..size]
    }

    /// The position of the diagonal block of a row.
    pub fn diagonal(&self, row: usize) -> Option<usize> {
        let range = self.row(row);
        let place = self.columns[range.clone()].binary_search(&(row as u32));
        place.ok().map(|place| range.start + place)
    }
}

impl BlockMatrix<f64> {
    pub fn compact(&self) -> BlockMatrix<f32> {
        let tasks = self.values.len().div_ceil(1 << 16);
        let parts = map(tasks, |task| {
            let values = self.values.chunks(1 << 16).nth(task).unwrap_or(&[]);
            values.iter().map(|&value| value as f32).collect::<Vec<_>>()
        });
        BlockMatrix {
            shape: self.shape,
            width: self.width,
            starts: self.starts.clone(),
            columns: self.columns.clone(),
            values: parts.concat(),
        }
    }

    pub fn transposed(&self) -> Self {
        let mut starts = vec![0; self.width + 1];
        for &column in &self.columns {
            starts[column as usize + 1] += 1;
        }
        for i in 0..self.width {
            starts[i + 1] += starts[i];
        }
        let mut next = starts.clone();
        let mut columns = vec![0; self.columns.len()];
        let mut values = vec![0.0; self.values.len()];
        let [h, w] = self.shape;
        for row in 0..self.height() {
            for entry in self.row(row) {
                let place = &mut next[self.columns[entry] as usize];
                columns[*place] = row as u32;
                let target = &mut values[*place * h * w..][..h * w];
                let source = self.block(entry);
                for j in 0..w {
                    for i in 0..h {
                        target[i * w + j] = source[j * h + i];
                    }
                }
                *place += 1;
            }
        }
        BlockMatrix {
            shape: [w, h],
            width: self.height(),
            starts,
            columns,
            values,
        }
    }

    /// The product with another matrix.
    pub fn product(&self, other: &Self) -> Self {
        assert_eq!(self.shape[1], other.shape[0]);
        let [h, inner] = self.shape;
        let w = other.shape[1];
        let size = h * w;
        type Rows = (Vec<usize>, Vec<u32>, Vec<f64>);
        let tasks = self.height().div_ceil(ROWS_PER_TASK);
        let parts: Vec<Rows> = map(tasks, |task| {
            let first = task * ROWS_PER_TASK;
            let end = (first + ROWS_PER_TASK).min(self.height());
            let (mut counts, mut columns, mut values) = (Vec::new(), Vec::new(), Vec::new());
            // The place of each column in the current row.
            let mut places = vec![u32::MAX; other.width];
            let mut own: Vec<u32> = Vec::new();
            let mut work: Vec<f64> = Vec::new();
            for row in first..end {
                own.clear();
                work.clear();
                for entry in self.row(row) {
                    let a = self.block(entry);
                    for source in other.row(self.columns[entry] as usize) {
                        let column = other.columns[source];
                        let place = &mut places[column as usize];
                        if *place == u32::MAX {
                            *place = own.len() as u32;
                            own.push(column);
                            work.resize(work.len() + size, 0.0);
                        }
                        let target = &mut work[*place as usize * size..][..size];
                        add_product(a, other.block(source), [h, inner, w], target);
                    }
                }
                let mut order: Vec<u32> = (0..own.len() as u32).collect();
                order.sort_unstable_by_key(|&i| own[i as usize]);
                for i in order {
                    columns.push(own[i as usize]);
                    values.extend_from_slice(&work[i as usize * size..][..size]);
                }
                counts.push(own.len());
                own.iter().for_each(|&c| places[c as usize] = u32::MAX);
            }
            (counts, columns, values)
        });
        let mut starts = Vec::with_capacity(self.height() + 1);
        starts.push(0);
        let mut total = 0;
        for count in parts.iter().flat_map(|part| &part.0) {
            total += count;
            starts.push(total);
        }
        let mut columns = Vec::with_capacity(total);
        let mut values = Vec::with_capacity(total * size);
        for (_, own_columns, own_values) in parts {
            columns.extend(own_columns);
            values.extend(own_values);
        }
        BlockMatrix {
            shape: [h, w],
            width: other.width,
            starts,
            columns,
            values,
        }
    }
}

/// Adds the product of two blocks to a third one. All are stored column by column.
#[inline]
pub(crate) fn add_product(a: &[f64], b: &[f64], [h, inner, w]: [usize; 3], target: &mut [f64]) {
    debug_assert!(b.len() == inner * w && target.len() == h * w);
    for (target, factors) in target.chunks_exact_mut(h).zip(b.chunks_exact(inner)) {
        for (&factor, column) in factors.iter().zip(a.chunks_exact(h)) {
            if factor != 0.0 {
                for (t, a) in target.iter_mut().zip(column) {
                    *t += factor * a;
                }
            }
        }
    }
}

/// Adds `sign` times the product of a block and a vector.
#[inline(always)]
fn add_block<const H: usize, const W: usize>(block: &[f32], x: &[f32], y: &mut [f32; H], s: f32) {
    let (columns, _) = block.as_chunks::<H>();
    let (Some(columns), Some(x)) = (columns.first_chunk::<W>(), x.first_chunk::<W>()) else {
        return;
    };
    for (column, x) in columns.iter().zip(x) {
        let factor = s * x;
        for i in 0..H {
            y[i] += factor * column[i];
        }
    }
}

impl BlockMatrix<f32> {
    /// Adds `sign` times the product of some entries of a row with `x` to `y`.
    #[inline(always)]
    pub fn add_entries(&self, entries: Range<usize>, x: &[f32], y: &mut [f32], sign: f32) {
        match self.shape {
            [1, 1] => self.add_fixed::<1, 1>(entries, x, y, sign),
            [2, 2] => self.add_fixed::<2, 2>(entries, x, y, sign),
            [3, 3] => self.add_fixed::<3, 3>(entries, x, y, sign),
            [4, 4] => self.add_fixed::<4, 4>(entries, x, y, sign),
            [5, 5] => self.add_fixed::<5, 5>(entries, x, y, sign),
            [6, 6] => self.add_fixed::<6, 6>(entries, x, y, sign),
            [7, 7] => self.add_fixed::<7, 7>(entries, x, y, sign),
            [8, 8] => self.add_fixed::<8, 8>(entries, x, y, sign),
            [h, w] => {
                for entry in entries {
                    let x = &x[self.columns[entry] as usize * w..][..w];
                    for (column, x) in self.block(entry).chunks_exact(h).zip(x) {
                        for (y, a) in y.iter_mut().zip(column) {
                            *y += sign * x * a;
                        }
                    }
                }
            }
        }
    }

    #[inline(always)]
    fn add_fixed<const H: usize, const W: usize>(
        &self,
        entries: Range<usize>,
        x: &[f32],
        y: &mut [f32],
        sign: f32,
    ) {
        let Some(target) = y.first_chunk_mut::<H>() else {
            return;
        };
        let mut sum = *target;
        let columns = &self.columns[entries.clone()];
        let blocks = self.values[entries.start * H * W..entries.end * H * W].chunks_exact(H * W);
        for (&column, block) in columns.iter().zip(blocks) {
            add_block::<H, W>(block, &x[column as usize * W..], &mut sum, sign);
        }
        *target = sum;
    }

    /// Replaces `y` by `b - A x`, or by `A x` without `b`.
    pub fn residual(&self, x: &[f32], b: Option<&[f32]>, y: &mut [f32]) {
        let h = self.shape[0];
        for_each_part(y, ROWS_PER_TASK * h, |first, part| {
            let first = first / h;
            vectorized(|| {
                for (i, y) in part.chunks_exact_mut(h).enumerate() {
                    let row = first + i;
                    let sign = match b {
                        Some(b) => {
                            y.copy_from_slice(&b[row * h..][..h]);
                            -1.0
                        }
                        None => {
                            y.fill(0.0);
                            1.0
                        }
                    };
                    self.add_entries(self.row(row), x, y, sign);
                }
            });
        });
    }
}

/// Calls `work` for consecutive parts of a slice with the index of their first value.
pub(crate) fn for_each_part(
    values: &mut [f32],
    size: usize,
    work: impl Fn(usize, &mut [f32]) + Sync,
) {
    if values.len() <= size {
        work(0, values);
        return;
    }
    let parts: Vec<_> = values.chunks_mut(size).map(Mutex::new).collect();
    run(parts.len(), &|index| {
        let mut part = parts[index].lock().expect("each part is used once");
        work(index * size, &mut part);
    });
}
