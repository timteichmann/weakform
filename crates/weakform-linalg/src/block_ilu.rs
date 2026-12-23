use std::collections::HashMap;

use weakform_kernels::{map, vectorized};

use crate::{CsrMatrix, Preconditioner, ZeroPivot};

/// Incomplete LU factorization with dense blocks, without fill-in between them.
///
/// This suits discontinuous elements, where all unknowns of a cell depend strongly on
/// each other and those of neighbors only through a few facets. Factors are stored in
/// single precision, which is enough for an approximation.
pub struct BlockIlu0 {
    parts: Vec<Part>,
}

/// Blocks that are factorized without those of other parts.
struct Part {
    /// Original index of each unknown.
    unknowns: Vec<u32>,
    /// First unknown of each block, and the end of the last one.
    starts: Vec<usize>,
    /// Range of the entries of each block row.
    rows: Vec<usize>,
    entries: Vec<Entry>,
    /// Position of the diagonal entry of each block row, which stores the inverse.
    diagonal: Vec<usize>,
    values: Vec<f32>,
}

/// A dense block.
struct Entry {
    column: usize,
    /// Position of its first value.
    start: usize,
}

impl BlockIlu0 {
    /// Every unknown must be in exactly one block. Each part is a list of blocks, and
    /// different parts are processed at the same time.
    pub fn new(matrix: &CsrMatrix, parts: &[Vec<Vec<usize>>]) -> Result<Self, ZeroPivot> {
        let count: usize = parts.iter().flatten().map(Vec::len).sum();
        assert_eq!(count, matrix.size(), "the blocks must cover all unknowns");
        let parts = map(parts.len(), |index| Part::new(matrix, &parts[index]));
        let parts = parts.into_iter().collect::<Result<_, _>>()?;
        Ok(BlockIlu0 { parts })
    }
}

impl Part {
    fn new(matrix: &CsrMatrix, blocks: &[Vec<usize>]) -> Result<Self, ZeroPivot> {
        let mut unknowns = Vec::new();
        let mut starts = vec![0];
        // Block and position within it of each unknown.
        let mut locations: HashMap<u32, (usize, usize)> = HashMap::new();
        for (index, block) in blocks.iter().enumerate() {
            for (place, &unknown) in block.iter().enumerate() {
                locations.insert(unknown as u32, (index, place));
                unknowns.push(unknown as u32);
            }
            starts.push(unknowns.len());
        }
        let mut rows = vec![0];
        let mut entries: Vec<Entry> = Vec::new();
        let mut diagonal = Vec::with_capacity(blocks.len());
        let mut values: Vec<f64> = Vec::new();
        for (index, block) in blocks.iter().enumerate() {
            let first = entries.len();
            let mut others: Vec<usize> = block
                .iter()
                .flat_map(|&unknown| {
                    let (columns, values) = matrix.row(unknown);
                    let used = columns.iter().zip(values).filter(|(_, v)| **v != 0.0);
                    used.filter_map(|(column, _)| Some(locations.get(column)?.0))
                })
                .chain([index])
                .collect();
            others.sort_unstable();
            others.dedup();
            for other in others {
                if other == index {
                    diagonal.push(entries.len());
                }
                entries.push(Entry {
                    column: other,
                    start: values.len(),
                });
                values.resize(values.len() + block.len() * blocks[other].len(), 0.0);
            }
            for (i, &unknown) in block.iter().enumerate() {
                let (columns, sources) = matrix.row(unknown);
                for (column, &value) in columns.iter().zip(sources) {
                    let Some(&(other, j)) = locations.get(column).filter(|_| value != 0.0) else {
                        continue;
                    };
                    let entry = entries[first..]
                        .iter()
                        .find(|entry| entry.column == other)
                        .expect("collected above");
                    values[entry.start + i * blocks[other].len() + j] = value;
                }
            }
            rows.push(entries.len());
        }
        let sizes: Vec<usize> = blocks.iter().map(Vec::len).collect();
        factorize(&rows, &entries, &diagonal, &sizes, &mut values).map_err(|(block, row)| {
            ZeroPivot {
                row: blocks[block][row],
            }
        })?;
        Ok(Part {
            unknowns,
            starts,
            rows,
            entries,
            diagonal,
            values: values.iter().map(|&value| value as f32).collect(),
        })
    }

    fn solve(&self, source: &[f64]) -> Vec<f32> {
        let mut x: Vec<f32> = self
            .unknowns
            .iter()
            .map(|&i| source[i as usize] as f32)
            .collect();
        let mut work = Vec::new();
        vectorized(|| {
            let blocks = self.rows.len() - 1;
            for block in 0..blocks {
                let (known, rest) = x.split_at_mut(self.starts[block]);
                for entry in &self.entries[self.rows[block]..self.diagonal[block]] {
                    self.subtract_product(entry, known, rest, block);
                }
            }
            for block in (0..blocks).rev() {
                let (first, end) = (self.starts[block], self.starts[block + 1]);
                let (head, known) = x.split_at_mut(end);
                let target = &mut head[first..];
                for entry in &self.entries[self.diagonal[block] + 1..self.rows[block + 1]] {
                    let columns =
                        self.starts[entry.column] - end..self.starts[entry.column + 1] - end;
                    let size = columns.len();
                    let values = &self.values[entry.start..][..size * target.len()];
                    multiply(values, &known[columns], target, -1.0);
                }
                work.clear();
                work.extend_from_slice(target);
                target.fill(0.0);
                let size = target.len();
                let inverse = &self.values[self.entries[self.diagonal[block]].start..];
                multiply(&inverse[..size * size], &work, target, 1.0);
            }
        });
        x
    }

    #[inline(always)]
    fn subtract_product(&self, entry: &Entry, known: &[f32], rest: &mut [f32], block: usize) {
        let rows = self.starts[block + 1] - self.starts[block];
        let columns = self.starts[entry.column]..self.starts[entry.column + 1];
        let values = &self.values[entry.start..][..rows * columns.len()];
        multiply(values, &known[columns], &mut rest[..rows], -1.0);
    }
}

/// Adds a multiple of the product of a dense matrix and a vector.
#[inline(always)]
fn multiply(values: &[f32], x: &[f32], target: &mut [f32], factor: f32) {
    const LANES: usize = 8;
    if x.is_empty() {
        return;
    }
    let (x_chunks, x_rest) = x.as_chunks::<LANES>();
    for (row, target) in values.chunks_exact(x.len()).zip(target) {
        let (chunks, rest) = row.as_chunks::<LANES>();
        let mut sums = [0.0f32; LANES];
        for (a, b) in chunks.iter().zip(x_chunks) {
            for i in 0..LANES {
                sums[i] += a[i] * b[i];
            }
        }
        let rest: f32 = rest.iter().zip(x_rest).map(|(a, b)| a * b).sum();
        *target += factor * (sums.iter().sum::<f32>() + rest);
    }
}

/// Factorizes in place. The error is a block and a row in it without a pivot.
fn factorize(
    rows: &[usize],
    entries: &[Entry],
    diagonal: &[usize],
    sizes: &[usize],
    values: &mut [f64],
) -> Result<(), (usize, usize)> {
    let mut product = Vec::new();
    for block in 0..sizes.len() {
        let size = sizes[block];
        for index in rows[block]..diagonal[block] {
            let entry = &entries[index];
            let pivot = entry.column;
            let width = sizes[pivot];
            // The factor of L is the entry times the inverse of the pivot block.
            product.clear();
            product.resize(size * width, 0.0);
            let inverse = entries[diagonal[pivot]].start;
            vectorized(|| {
                let own = &values[entry.start..][..size * width];
                add_product(
                    own,
                    &values[inverse..][..width * width],
                    width,
                    &mut product,
                    1.0,
                );
            });
            values[entry.start..][..size * width].copy_from_slice(&product);
            for other in &entries[diagonal[pivot] + 1..rows[pivot + 1]] {
                let own = &entries[rows[block]..rows[block + 1]];
                let Ok(target) = own.binary_search_by_key(&other.column, |entry| entry.column)
                else {
                    continue;
                };
                let width = sizes[other.column];
                // Rows of the pivot come before this one.
                let (known, rest) = values.split_at_mut(own[0].start);
                let source = &known[other.start..][..sizes[pivot] * width];
                let target = &mut rest[own[target].start - own[0].start..][..size * width];
                vectorized(|| add_product(&product, source, width, target, -1.0));
            }
        }
        let start = entries[diagonal[block]].start;
        let target = &mut values[start..][..size * size];
        vectorized(|| invert(target, size)).map_err(|row| (block, row))?;
    }
    Ok(())
}

/// Adds a multiple of the product of two dense matrices, the second one with rows of
/// length `width`, to `target`.
#[inline(always)]
fn add_product(a: &[f64], b: &[f64], width: usize, target: &mut [f64], factor: f64) {
    if width == 0 || b.is_empty() {
        return;
    }
    let inner = b.len() / width;
    for (row, target) in a.chunks_exact(inner).zip(target.chunks_exact_mut(width)) {
        for (value, source) in row.iter().zip(b.chunks_exact(width)) {
            let value = factor * value;
            if value != 0.0 {
                for (t, s) in target.iter_mut().zip(source) {
                    *t += value * s;
                }
            }
        }
    }
}

/// Inverts a dense matrix in place, or returns a column without a pivot.
#[inline(always)]
pub(crate) fn invert(matrix: &mut [f64], size: usize) -> Result<(), usize> {
    let mut exchanges = Vec::with_capacity(size);
    let mut pivot_row = vec![0.0; size];
    for k in 0..size {
        let magnitude = |row: usize| matrix[row * size + k].abs();
        let row = (k..size).max_by(|&a, &b| magnitude(a).total_cmp(&magnitude(b)));
        let row = row.unwrap_or(k);
        let pivot = matrix[row * size + k];
        if pivot == 0.0 || !pivot.is_finite() {
            return Err(k);
        }
        exchanges.push(row);
        for column in 0..size {
            matrix.swap(k * size + column, row * size + column);
        }
        let inverse = 1.0 / pivot;
        matrix[k * size + k] = 1.0;
        for value in &mut matrix[k * size..][..size] {
            *value *= inverse;
        }
        pivot_row.copy_from_slice(&matrix[k * size..][..size]);
        for (i, row) in matrix.chunks_exact_mut(size).enumerate() {
            if i == k {
                continue;
            }
            let factor = std::mem::replace(&mut row[k], 0.0);
            for (value, pivot) in row.iter_mut().zip(&pivot_row) {
                *value -= factor * pivot;
            }
        }
    }
    for (k, &row) in exchanges.iter().enumerate().rev() {
        for line in matrix.chunks_exact_mut(size) {
            line.swap(k, row);
        }
    }
    Ok(())
}

impl Preconditioner for BlockIlu0 {
    fn apply(&self, x: &mut [f64]) {
        let source: &[f64] = x;
        let solutions = map(self.parts.len(), |index| self.parts[index].solve(source));
        for (part, solution) in self.parts.iter().zip(solutions) {
            for (&unknown, value) in part.unknowns.iter().zip(solution) {
                x[unknown as usize] = f64::from(value);
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::direct::tests::matrix;
    use crate::{GmresOptions, gmres};

    #[test]
    fn chains_of_blocks_are_solved_exactly() {
        // A chain has no fill-in, so only the precision of the factors matters.
        let (blocks, size) = (40, 3);
        let mut entries = Vec::new();
        for block in 0..blocks {
            for i in 0..size {
                for j in 0..size {
                    let value = |b: usize| ((b * 31 + i * 7 + j * 3) as f64).sin();
                    // The diagonal of the matrix is small, so the blocks need pivots.
                    let strong = if (i + 1) % size == j { 6.0 } else { 0.0 };
                    entries.push((block * size + i, block * size + j, value(block) + strong));
                    if block > 0 {
                        entries.push((block * size + i, (block - 1) * size + j, value(block + 1)));
                        entries.push(((block - 1) * size + i, block * size + j, value(block + 2)));
                    }
                }
            }
        }
        let matrix = matrix(blocks * size, entries);
        let b: Vec<f64> = (0..blocks * size).map(|i| (i as f64).cos()).collect();
        let cells: Vec<Vec<usize>> = (0..blocks)
            .map(|block| (block * size..(block + 1) * size).collect())
            .collect();
        let iterations = [1, 4].map(|parts| {
            let parts: Vec<_> = cells.chunks(blocks / parts).map(<[_]>::to_vec).collect();
            let factors = BlockIlu0::new(&matrix, &parts).unwrap();
            let mut x = vec![0.0; b.len()];
            let outcome = gmres(&matrix, &factors, &b, &mut x, &GmresOptions::default());
            assert!(outcome.converged);
            outcome.iterations
        });
        assert!(iterations[0] <= 3 && iterations[1] < 25, "{iterations:?}");
    }
}
