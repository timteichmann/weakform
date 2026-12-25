use std::ops::Range;
use std::sync::Arc;

use weakform_kernels::{for_each_chunk, gather_dot, map, thread_count};

/// A square sparse matrix in compressed row format with a fixed pattern.
///
/// Column indices are sorted within each row.
#[derive(Clone, Debug)]
pub struct CsrMatrix {
    pattern: Arc<Pattern>,
    values: Vec<f64>,
}

/// The places of the entries of a matrix.
#[derive(Debug)]
struct Pattern {
    row_starts: Vec<usize>,
    columns: Vec<u32>,
    /// Where the diagonal entry of each row is, or `NOWHERE`.
    diagonal: Vec<usize>,
    /// A number that differs between patterns.
    fingerprint: u64,
}

const NOWHERE: usize = usize::MAX;

/// Products with matrices with fewer entries than this use a single thread.
const PARALLEL_ENTRIES: usize = 50_000;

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

    /// The column indices and mutable values stored in `row`.
    pub fn row_mut(&mut self, row: usize) -> (&[u32], &mut [f64]) {
        let range = self.row_starts[row]..self.row_starts[row + 1];
        let first = self.row_starts[self.rows.start];
        let values = &mut self.values[range.start - first..range.end - first];
        (&self.columns[range], values)
    }
}

/// Combines numbers to one that depends on all of them, by the hash function of Fowler, Noll
/// and Vo for numbers instead of bytes.
pub(crate) struct Fingerprint(pub u64);

impl Default for Fingerprint {
    fn default() -> Self {
        Fingerprint(0xcbf2_9ce4_8422_2325)
    }
}

impl Fingerprint {
    pub fn include(&mut self, number: u64) {
        const PRIME: u64 = 0x0100_0000_01b3;
        self.0 = (self.0 ^ number).wrapping_mul(PRIME).rotate_left(23);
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
        let mut fingerprint = Fingerprint::default();
        let diagonal = (0..size)
            .map(|row| {
                let range = row_starts[row]..row_starts[row + 1];
                let columns = &columns[range.clone()];
                fingerprint.include(range.end as u64);
                columns
                    .iter()
                    .for_each(|&c| fingerprint.include(u64::from(c)));
                let place = columns.binary_search(&(row as u32));
                place.map_or(NOWHERE, |place| range.start + place)
            })
            .collect();
        let pattern = Pattern {
            row_starts,
            columns,
            diagonal,
            fingerprint: fingerprint.0,
        };
        CsrMatrix {
            pattern: Arc::new(pattern),
            values,
        }
    }

    /// A number that differs between matrices with entries at different places.
    pub(crate) fn fingerprint(&self) -> Fingerprint {
        Fingerprint(self.pattern.fingerprint)
    }

    /// Changes all rows by `work`, which gets the number, columns and values of each.
    pub fn for_each_row_mut(&mut self, work: impl Fn(usize, &[u32], &mut [f64]) + Sync) {
        let count = match self.entry_count() {
            PARALLEL_ENTRIES.. => 4 * thread_count(),
            _ => 1,
        };
        for_each_chunk(&mut self.row_blocks(count), 1, |_, block| {
            for row in block[0].rows() {
                let (columns, values) = block[0].row_mut(row);
                work(row, columns, values);
            }
        });
    }

    /// The results of `compute` for the columns and values of each row.
    pub fn map_rows<T: Send>(&self, compute: impl Fn(usize, &[u32], &[f64]) -> T + Sync) -> Vec<T> {
        let count = match self.entry_count() {
            PARALLEL_ENTRIES.. => 4 * thread_count(),
            _ => 1,
        };
        let rows = self.size().div_ceil(count).max(1);
        let parts = map(self.size().div_ceil(rows), |part| {
            let end = ((part + 1) * rows).min(self.size());
            let rows = part * rows..end;
            let results = rows.map(|row| {
                let (columns, values) = self.row(row);
                compute(row, columns, values)
            });
            results.collect::<Vec<T>>()
        });
        parts.into_iter().flatten().collect()
    }

    /// The entries on the diagonal, which are zero if there are none.
    pub fn diagonal(&self) -> Vec<f64> {
        let places = self.pattern.diagonal.iter();
        let values = places.map(|&place| self.values.get(place).copied().unwrap_or(0.0));
        values.collect()
    }

    pub fn size(&self) -> usize {
        self.pattern.row_starts.len() - 1
    }

    pub fn entry_count(&self) -> usize {
        self.pattern.columns.len()
    }

    pub(crate) fn row_range(&self, row: usize) -> std::ops::Range<usize> {
        self.pattern.row_starts[row]..self.pattern.row_starts[row + 1]
    }

    pub(crate) fn columns(&self) -> &[u32] {
        &self.pattern.columns
    }

    pub fn values(&self) -> &[f64] {
        &self.values
    }

    pub fn values_mut(&mut self) -> &mut [f64] {
        &mut self.values
    }

    /// The column indices and values stored in `row`.
    pub fn row(&self, row: usize) -> (&[u32], &[f64]) {
        let range = self.row_range(row);
        (&self.pattern.columns[range.clone()], &self.values[range])
    }

    /// The column indices and mutable values stored in `row`.
    pub fn row_mut(&mut self, row: usize) -> (&[u32], &mut [f64]) {
        let range = self.row_range(row);
        (
            &self.pattern.columns[range.clone()],
            &mut self.values[range],
        )
    }

    pub fn get(&self, row: usize, column: usize) -> f64 {
        if row == column {
            let place = self.pattern.diagonal[row];
            return self.values.get(place).copied().unwrap_or(0.0);
        }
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

    /// The matrix with further entries, given by the column and value for each row. Those
    /// at the same place add up.
    pub fn with_entries(&self, mut entries: Vec<Vec<(u32, f64)>>) -> CsrMatrix {
        assert_eq!(entries.len(), self.size());
        for (row, entries) in entries.iter_mut().enumerate() {
            let (columns, values) = self.row(row);
            entries.extend(columns.iter().copied().zip(values.iter().copied()));
            entries.sort_unstable_by_key(|entry| entry.0);
            entries.dedup_by(|next, first| {
                let is_same = next.0 == first.0;
                if is_same {
                    first.1 += next.1;
                }
                is_same
            });
        }
        let mut row_starts = vec![0];
        for entries in &entries {
            row_starts.push(row_starts[row_starts.len() - 1] + entries.len());
        }
        let columns = entries.iter().flatten().map(|entry| entry.0).collect();
        let mut result = CsrMatrix::from_pattern(row_starts, columns);
        for (value, entry) in result.values.iter_mut().zip(entries.iter().flatten()) {
            *value = entry.1;
        }
        result
    }

    /// The matrix with rows and columns exchanged.
    pub fn transposed(&self) -> CsrMatrix {
        let size = self.size();
        let mut row_starts = vec![0; size + 1];
        for &column in &self.pattern.columns {
            row_starts[column as usize + 1] += 1;
        }
        for row in 0..size {
            row_starts[row + 1] += row_starts[row];
        }
        let mut next = row_starts.clone();
        let mut columns = vec![0; self.pattern.columns.len()];
        let mut values = vec![0.0; self.pattern.columns.len()];
        for row in 0..size {
            let (own, entries) = self.row(row);
            for (&column, &value) in own.iter().zip(entries) {
                let place = &mut next[column as usize];
                columns[*place] = row as u32;
                values[*place] = value;
                *place += 1;
            }
        }
        let mut result = CsrMatrix::from_pattern(row_starts, columns);
        result.values_mut().copy_from_slice(&values);
        result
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
                *result = gather_dot(values, columns, x);
            }
        };
        if self.entry_count() < PARALLEL_ENTRIES {
            compute(0, result);
            return;
        }
        let rows = self.size().div_ceil(4 * thread_count());
        for_each_chunk(result, rows, |index, part| compute(index * rows, part));
    }

    /// Splits the matrix into blocks of rows that can be modified independently.
    pub fn row_blocks(&mut self, count: usize) -> Vec<RowBlock<'_>> {
        let size = self.size();
        let rows = size.div_ceil(count.max(1)).max(1);
        let mut rest = self.values.as_mut_slice();
        let mut blocks = Vec::new();
        for first in (0..size).step_by(rows) {
            let end = (first + rows).min(size);
            let length = self.pattern.row_starts[end] - self.pattern.row_starts[first];
            let (values, others) = rest.split_at_mut(length);
            rest = others;
            blocks.push(RowBlock {
                rows: first..end,
                row_starts: &self.pattern.row_starts,
                columns: &self.pattern.columns,
                values,
            });
        }
        blocks
    }

    /// Whether opposite entries of some rows and columns differ by at most `tolerance`.
    ///
    /// This suits matrices that are scaled to a diagonal of one.
    pub fn is_symmetric(&self, range: Range<usize>, tolerance: f64) -> bool {
        let is_same = |row: usize| {
            let (columns, values) = self.row(row);
            let own = columns.iter().map(|&column| column as usize).zip(values);
            own.filter(|(column, _)| range.contains(column))
                .all(|(column, value)| (value - self.get(column, row)).abs() <= tolerance)
        };
        // The first rows often tell already.
        let rows = range.len().div_ceil(8 * thread_count()).max(1);
        let first = range.clone().take(rows);
        if !first.clone().all(is_same) {
            return false;
        }
        let parts = map(range.len().div_ceil(rows), |part| {
            let rows = range.clone().skip(part * rows).take(rows);
            part == 0 || rows.into_iter().all(is_same)
        });
        parts.into_iter().all(|is_same| is_same)
    }

    /// Replaces the matrix `A` by `D A D` with the diagonal matrix `D`.
    pub fn scale_symmetrically(&mut self, diagonal: &[f64]) {
        assert_eq!(diagonal.len(), self.size());
        self.for_each_row_mut(|row, columns, values| {
            for (&column, value) in columns.iter().zip(values) {
                *value *= diagonal[row] * diagonal[column as usize];
            }
        });
    }
}
