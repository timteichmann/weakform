use crate::{CsrMatrix, Preconditioner};

/// The factorization met a zero or non-finite pivot in the given row.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct ZeroPivot {
    pub row: usize,
}

impl std::fmt::Display for ZeroPivot {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "zero or non-finite pivot in row {}", self.row)
    }
}

impl std::error::Error for ZeroPivot {}

/// Incomplete LU factorization without fill-in, used as a preconditioner.
///
/// The unknowns are reordered internally to keep neighbors close together,
/// which makes the factorization considerably more accurate.
pub struct Ilu0 {
    /// Original index of each row of the factors.
    order: Vec<usize>,
    factors: CsrMatrix,
    diagonal: Vec<usize>,
}

impl Ilu0 {
    pub fn new(matrix: &CsrMatrix) -> Result<Self, ZeroPivot> {
        let size = matrix.size();
        let order = reverse_cuthill_mckee(matrix);
        let mut factors = permute(matrix, &order);
        let mut diagonal = Vec::with_capacity(size);
        // Position of each column in the current row, or usize::MAX.
        let mut positions = vec![usize::MAX; size];
        for row in 0..size {
            let range = factors.row_range(row);
            for position in range.clone() {
                positions[factors.columns()[position] as usize] = position;
            }
            for position in range.clone() {
                let pivot_row = factors.columns()[position] as usize;
                if pivot_row >= row {
                    break;
                }
                let pivot_position: usize = diagonal[pivot_row];
                let factor = factors.values()[position] / factors.values()[pivot_position];
                factors.values_mut()[position] = factor;
                for other in pivot_position + 1..factors.row_range(pivot_row).end {
                    let target = positions[factors.columns()[other] as usize];
                    if target != usize::MAX {
                        let update = factor * factors.values()[other];
                        factors.values_mut()[target] -= update;
                    }
                }
            }
            let pivot = positions[row];
            if pivot == usize::MAX
                || factors.values()[pivot] == 0.0
                || !factors.values()[pivot].is_finite()
            {
                return Err(ZeroPivot { row: order[row] });
            }
            diagonal.push(pivot);
            for position in range {
                positions[factors.columns()[position] as usize] = usize::MAX;
            }
        }
        Ok(Ilu0 {
            order,
            factors,
            diagonal,
        })
    }
}

impl Preconditioner for Ilu0 {
    fn apply(&self, x: &mut [f64]) {
        let original = x;
        let mut x: Vec<f64> = self.order.iter().map(|&i| original[i]).collect();
        let columns = self.factors.columns();
        let values = self.factors.values();
        for row in 0..x.len() {
            let start = self.factors.row_range(row).start;
            let mut sum = x[row];
            for position in start..self.diagonal[row] {
                sum -= values[position] * x[columns[position] as usize];
            }
            x[row] = sum;
        }
        for row in (0..x.len()).rev() {
            let end = self.factors.row_range(row).end;
            let mut sum = x[row];
            for position in self.diagonal[row] + 1..end {
                sum -= values[position] * x[columns[position] as usize];
            }
            x[row] = sum / values[self.diagonal[row]];
        }
        for (value, &i) in x.iter().zip(&self.order) {
            original[i] = *value;
        }
    }
}

/// Orders unknowns breadth first so that connected ones get similar positions.
fn reverse_cuthill_mckee(matrix: &CsrMatrix) -> Vec<usize> {
    let size = matrix.size();
    // The pattern may be unsymmetric, but neighbors in either direction count.
    let mut neighbors: Vec<Vec<u32>> = (0..size).map(|row| matrix.row(row).0.to_vec()).collect();
    for row in 0..size {
        for &column in matrix.row(row).0 {
            if matrix
                .row(column as usize)
                .0
                .binary_search(&(row as u32))
                .is_err()
            {
                neighbors[column as usize].push(row as u32);
            }
        }
    }
    let mut by_degree: Vec<usize> = (0..size).collect();
    by_degree.sort_by_key(|&i| neighbors[i].len());
    let mut visited = vec![false; size];
    let mut order = Vec::with_capacity(size);
    for start in by_degree {
        if visited[start] {
            continue;
        }
        visited[start] = true;
        let mut next = order.len();
        order.push(start);
        while next < order.len() {
            let first_new = order.len();
            for &neighbor in &neighbors[order[next]] {
                if !std::mem::replace(&mut visited[neighbor as usize], true) {
                    order.push(neighbor as usize);
                }
            }
            order[first_new..].sort_by_key(|&i| neighbors[i].len());
            next += 1;
        }
    }
    order.reverse();
    order
}

/// Moves row and column `order[i]` to position `i`.
fn permute(matrix: &CsrMatrix, order: &[usize]) -> CsrMatrix {
    let mut positions = vec![0u32; order.len()];
    for (position, &i) in order.iter().enumerate() {
        positions[i] = position as u32;
    }
    let mut row_starts = vec![0];
    let mut columns = Vec::with_capacity(matrix.entry_count());
    let mut values = Vec::with_capacity(matrix.entry_count());
    let mut entries: Vec<(u32, f64)> = Vec::new();
    for &row in order {
        let (row_columns, row_values) = matrix.row(row);
        entries.clear();
        entries.extend(
            row_columns
                .iter()
                .zip(row_values)
                .map(|(&column, &value)| (positions[column as usize], value)),
        );
        entries.sort_unstable_by_key(|entry| entry.0);
        columns.extend(entries.iter().map(|entry| entry.0));
        values.extend(entries.iter().map(|entry| entry.1));
        row_starts.push(columns.len());
    }
    let mut result = CsrMatrix::from_pattern(row_starts, columns);
    result.values_mut().copy_from_slice(&values);
    result
}
