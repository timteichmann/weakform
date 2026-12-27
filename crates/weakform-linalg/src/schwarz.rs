use std::sync::Mutex;

use weakform_kernels::map;

use crate::{CsrMatrix, Ilu0, Preconditioner, SparseLu, ZeroPivot};

/// Approximates the inverse of a matrix by solutions on parts, which may overlap: the
/// restricted additive Schwarz method.
///
/// Many small factorizations need much less time and memory than a single large
/// one, and they are independent of each other.
pub struct Schwarz {
    parts: Vec<Part>,
}

struct Part {
    /// All unknowns of the part. The first `owned` ones belong to no other part.
    unknowns: Vec<u32>,
    owned: usize,
    factors: Box<dyn Preconditioner>,
}

impl Schwarz {
    /// Solves exactly on each part. In contrast to incomplete factorizations, this
    /// also works for systems with zeros on the diagonal.
    ///
    /// Every unknown must be in exactly one of the parts, which are then extended
    /// by `overlap` layers of unknowns that are coupled to them.
    pub fn new(matrix: &CsrMatrix, parts: &[Vec<usize>], overlap: usize) -> Self {
        let factorize =
            |part: &CsrMatrix, _: &[u32], _: &[u32]| -> Result<Box<dyn Preconditioner>, _> {
                Ok::<_, ZeroPivot>(Box::new(SparseLu::for_iterations(part)))
            };
        Self::with_factors(matrix, parts, overlap, factorize)
            .unwrap_or_else(|_| unreachable!("direct factorizations do not fail"))
    }

    /// Uses incomplete factorizations of the parts, like [`Schwarz::new`].
    pub fn incomplete(
        matrix: &CsrMatrix,
        parts: &[Vec<usize>],
        overlap: usize,
    ) -> Result<Self, ZeroPivot> {
        let diagonal: Vec<f64> = map(matrix.size(), |row| matrix.get(row, row));
        Self::with_factors(matrix, parts, overlap, |part, unknowns, local| {
            let is_last = |row: usize| diagonal[unknowns[row] as usize] <= 0.0;
            if !(0..unknowns.len()).any(is_last) {
                return Ok(Box::new(Ilu0::new(part)?));
            }
            let part = connect(matrix, &diagonal, part, unknowns, local);
            Ok(Box::new(Ilu0::with_last(&part, is_last)?))
        })
    }

    fn with_factors(
        matrix: &CsrMatrix,
        parts: &[Vec<usize>],
        overlap: usize,
        factorize: impl Fn(&CsrMatrix, &[u32], &[u32]) -> Result<Box<dyn Preconditioner>, ZeroPivot>
        + Sync,
    ) -> Result<Self, ZeroPivot> {
        let count: usize = parts.iter().map(Vec::len).sum();
        assert_eq!(count, matrix.size(), "the parts must cover all unknowns");
        // Buffers are reused, because they are large compared to the parts.
        let buffers: Mutex<Vec<Vec<u32>>> = Mutex::new(Vec::new());
        let parts = map(parts.len(), |index| {
            let known = buffers
                .lock()
                .expect("no thread panics with the lock")
                .pop();
            let mut local = known.unwrap_or_else(|| vec![0; matrix.size()]);
            // Numbers in the part, starting from 1.
            let mut unknowns: Vec<u32> = parts[index].iter().map(|&i| i as u32).collect();
            let owned = unknowns.len();
            for (number, &unknown) in unknowns.iter().enumerate() {
                assert!(local[unknown as usize] == 0, "the parts must not overlap");
                local[unknown as usize] = number as u32 + 1;
            }
            let mut start = 0;
            for _ in 0..overlap {
                let end = unknowns.len();
                for position in start..end {
                    let (columns, values) = matrix.row(unknowns[position] as usize);
                    for (&column, &value) in columns.iter().zip(values) {
                        if value != 0.0 && local[column as usize] == 0 {
                            unknowns.push(column);
                            local[column as usize] = unknowns.len() as u32;
                        }
                    }
                }
                start = end;
            }
            let factors = factorize(&extract(matrix, &unknowns, &local), &unknowns, &local);
            for &unknown in &unknowns {
                local[unknown as usize] = 0;
            }
            buffers
                .lock()
                .expect("no thread panics with the lock")
                .push(local);
            Ok(Part {
                unknowns,
                owned,
                factors: factors?,
            })
        });
        let parts = parts.into_iter().collect::<Result<_, _>>()?;
        Ok(Schwarz { parts })
    }
}

/// Connects the unknowns of a part that have no positive diagonal entry, such as a
/// pressure that keeps a volume, if others react to both of them.
///
/// The new entries are zero for those inside the part, which are eliminated later. The
/// reactions of the others are only known here. Without them, a pressure at the border
/// of the part would have a pivot that is too small.
fn connect(
    matrix: &CsrMatrix,
    diagonal: &[f64],
    part: &CsrMatrix,
    unknowns: &[u32],
    local: &[u32],
) -> CsrMatrix {
    let mut starts = Vec::with_capacity(unknowns.len() + 1);
    starts.push(0);
    let (mut columns, mut values) = (Vec::new(), Vec::new());
    let mut sums = vec![0.0; unknowns.len()];
    let mut is_used = vec![false; unknowns.len()];
    let mut used: Vec<u32> = Vec::new();
    for (row, &unknown) in unknowns.iter().enumerate() {
        let (own_columns, own_values) = part.row(row);
        if diagonal[unknown as usize] > 0.0 {
            columns.extend_from_slice(own_columns);
            values.extend_from_slice(own_values);
            starts.push(columns.len());
            continue;
        }
        let mut add = |column: u32, value: f64| {
            let column = column as usize;
            if !std::mem::replace(&mut is_used[column], true) {
                used.push(column as u32);
            }
            sums[column] += value;
        };
        for (&column, &value) in own_columns.iter().zip(own_values) {
            add(column, value);
        }
        let (others, factors) = matrix.row(unknown as usize);
        for (&other, &factor) in others.iter().zip(factors) {
            let pivot = diagonal[other as usize];
            if pivot <= 0.0 || factor == 0.0 {
                continue;
            }
            let is_outside = local[other as usize] == 0;
            let (targets, reactions) = matrix.row(other as usize);
            for (&target, reaction) in targets.iter().zip(reactions) {
                if diagonal[target as usize] <= 0.0 && local[target as usize] > 0 {
                    let value = -factor * reaction / pivot;
                    let value = if is_outside { value } else { 0.0 };
                    add(local[target as usize] - 1, value);
                }
            }
        }
        used.sort_unstable();
        for &column in &used {
            columns.push(column);
            values.push(std::mem::take(&mut sums[column as usize]));
            is_used[column as usize] = false;
        }
        used.clear();
        starts.push(columns.len());
    }
    let mut result = CsrMatrix::from_pattern(starts, columns);
    result.values_mut().copy_from_slice(&values);
    result
}

/// The rows and columns of some unknowns. `local` contains their numbers plus 1.
pub(crate) fn extract(matrix: &CsrMatrix, unknowns: &[u32], local: &[u32]) -> CsrMatrix {
    let mut starts = Vec::with_capacity(unknowns.len() + 1);
    starts.push(0);
    let mut entries: Vec<(u32, f64)> = Vec::new();
    let (mut columns, mut values) = (Vec::new(), Vec::new());
    for &unknown in unknowns {
        let row = matrix.row(unknown as usize);
        entries.clear();
        entries.extend(row.0.iter().zip(row.1).filter_map(|(&column, &value)| {
            let number = local[column as usize].checked_sub(1)?;
            Some((number, value))
        }));
        entries.sort_unstable_by_key(|(column, _)| *column);
        columns.extend(entries.iter().map(|(column, _)| *column));
        values.extend(entries.iter().map(|(_, value)| *value));
        starts.push(columns.len());
    }
    let mut result = CsrMatrix::from_pattern(starts, columns);
    result.values_mut().copy_from_slice(&values);
    result
}

impl Preconditioner for Schwarz {
    fn apply(&self, x: &mut [f64]) {
        let source: &[f64] = x;
        let solutions = map(self.parts.len(), |index| {
            let part = &self.parts[index];
            let mut values: Vec<f64> = part.unknowns.iter().map(|&i| source[i as usize]).collect();
            part.factors.apply(&mut values);
            values.truncate(part.owned);
            values
        });
        // Only the values of the owner count, which converges faster than a sum.
        for (part, solution) in self.parts.iter().zip(solutions) {
            for (&unknown, value) in part.unknowns.iter().zip(solution) {
                x[unknown as usize] = value;
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::direct::tests::darcy;
    use crate::{GmresOptions, gmres};

    #[test]
    fn a_single_part_is_exact_and_many_converge() {
        let n = 24;
        let matrix = darcy(n);
        let size = matrix.size();
        let b: Vec<f64> = (0..size).map(|i| (i as f64 * 0.3).sin()).collect();
        // Position of each flux and pressure on the grid, from below to above.
        let height = |i: usize| match i {
            i if i < (n + 1) * n => i / (n + 1),
            i if i < 2 * n * (n + 1) => ((i - (n + 1) * n) / n).min(n - 1),
            i => (i - 2 * n * (n + 1)) / n,
        };
        let iterations = [1, 4].map(|count| {
            let mut parts = vec![Vec::new(); count];
            for i in 0..size {
                parts[height(i) * count / n].push(i);
            }
            let schwarz = Schwarz::new(&matrix, &parts, 1);
            let mut x = vec![0.0; size];
            let outcome = gmres(&matrix, &schwarz, &b, &mut x, &GmresOptions::default());
            assert!(outcome.converged, "{count} parts: {outcome:?}");
            outcome.iterations
        });
        assert!(iterations[0] <= 2, "{iterations:?}");
        assert!(iterations[1] <= 80, "{iterations:?}");
    }
}
