use std::ops::Range;

use crate::dense::thread_count;

/// A square sparse matrix in compressed row format with a fixed pattern.
///
/// Column indices are sorted within each row.
#[derive(Clone, Debug)]
pub struct CsrMatrix {
    row_starts: Vec<usize>,
    columns: Vec<u32>,
    values: Vec<f64>,
}

/// Products with matrices with fewer entries than this use a single thread.
const PARALLEL_ENTRIES: usize = 500_000;

/// Mutable access to consecutive rows of a matrix.
pub struct RowBlock<'a> {
    rows: Range<usize>,
    row_starts: &'a [usize],
    columns: &'a [u32],
    values: &'a mut [f64],
}

impl RowBlock<'_> {
    pub fn rows(&self) -> Range<usize> {
        self.rows.clone()
    }

    /// Adds values to entries of a row, which must all be part of the pattern.
    pub fn add(&mut self, row: usize, columns: &[usize], values: &[f64]) {
        let start = self.row_starts[row];
        let row_columns = &self.columns[start..self.row_starts[row + 1]];
        let offset = start - self.row_starts[self.rows.start];
        for (&column, value) in columns.iter().zip(values) {
            if *value != 0.0 {
                let position = row_columns
                    .binary_search(&(column as u32))
                    .expect("entry is not part of the sparsity pattern");
                self.values[offset + position] += value;
            }
        }
    }
}

impl CsrMatrix {
    /// Creates a zero matrix from the sorted, distinct column indices of each row.
    pub fn from_pattern(row_starts: Vec<usize>, columns: Vec<u32>) -> Self {
        assert_eq!(row_starts.first(), Some(&0));
        assert_eq!(row_starts.last(), Some(&columns.len()));
        let size = row_starts.len() - 1;
        for row in row_starts.windows(2) {
            let row = &columns[row[0]..row[1]];
            assert!(row.windows(2).all(|pair| pair[0] < pair[1]));
            assert!(row.last().is_none_or(|&last| (last as usize) < size));
        }
        let values = vec![0.0; columns.len()];
        CsrMatrix {
            row_starts,
            columns,
            values,
        }
    }

    pub fn size(&self) -> usize {
        self.row_starts.len() - 1
    }

    pub fn entry_count(&self) -> usize {
        self.columns.len()
    }

    pub(crate) fn row_range(&self, row: usize) -> std::ops::Range<usize> {
        self.row_starts[row]..self.row_starts[row + 1]
    }

    pub(crate) fn columns(&self) -> &[u32] {
        &self.columns
    }

    pub(crate) fn values_mut(&mut self) -> &mut [f64] {
        &mut self.values
    }

    pub(crate) fn values(&self) -> &[f64] {
        &self.values
    }

    /// The column indices and values stored in `row`.
    pub fn row(&self, row: usize) -> (&[u32], &[f64]) {
        let range = self.row_range(row);
        (&self.columns[range.clone()], &self.values[range])
    }

    /// The column indices and mutable values stored in `row`.
    pub fn row_mut(&mut self, row: usize) -> (&[u32], &mut [f64]) {
        let range = self.row_range(row);
        (&self.columns[range.clone()], &mut self.values[range])
    }

    pub fn get(&self, row: usize, column: usize) -> f64 {
        let (columns, values) = self.row(row);
        columns
            .binary_search(&(column as u32))
            .map_or(0.0, |position| values[position])
    }

    /// Adds to an entry, which must be part of the pattern.
    pub fn add(&mut self, row: usize, column: usize, value: f64) {
        let (columns, values) = self.row_mut(row);
        let position = columns
            .binary_search(&(column as u32))
            .expect("entry is not part of the sparsity pattern");
        values[position] += value;
    }

    pub fn set_zero(&mut self) {
        self.values.fill(0.0);
    }

    pub fn multiply(&self, x: &[f64], result: &mut [f64]) {
        assert_eq!(x.len(), self.size());
        assert_eq!(result.len(), self.size());
        let compute = |first: usize, result: &mut [f64]| {
            for (offset, result) in result.iter_mut().enumerate() {
                let (columns, values) = self.row(first + offset);
                *result = columns
                    .iter()
                    .zip(values)
                    .map(|(&column, value)| value * x[column as usize])
                    .sum();
            }
        };
        let threads = thread_count();
        if threads == 1 || self.entry_count() < PARALLEL_ENTRIES {
            compute(0, result);
            return;
        }
        let rows = self.size().div_ceil(threads);
        std::thread::scope(|scope| {
            for (index, chunk) in result.chunks_mut(rows).enumerate() {
                let compute = &compute;
                scope.spawn(move || compute(index * rows, chunk));
            }
        });
    }

    /// Splits the matrix into blocks of rows that can be modified independently.
    pub fn row_blocks(&mut self, count: usize) -> Vec<RowBlock<'_>> {
        let size = self.size();
        let rows = size.div_ceil(count.max(1)).max(1);
        let mut rest = self.values.as_mut_slice();
        let mut blocks = Vec::new();
        for first in (0..size).step_by(rows) {
            let end = (first + rows).min(size);
            let length = self.row_starts[end] - self.row_starts[first];
            let (values, others) = rest.split_at_mut(length);
            rest = others;
            blocks.push(RowBlock {
                rows: first..end,
                row_starts: &self.row_starts,
                columns: &self.columns,
                values,
            });
        }
        blocks
    }

    /// Replaces the matrix `A` by `D A D` with the diagonal matrix `D`.
    pub fn scale_symmetrically(&mut self, diagonal: &[f64]) {
        assert_eq!(diagonal.len(), self.size());
        for row in 0..self.size() {
            let (columns, values) = self.row_mut(row);
            for (&column, value) in columns.iter().zip(values) {
                *value *= diagonal[row] * diagonal[column as usize];
            }
        }
    }
}
