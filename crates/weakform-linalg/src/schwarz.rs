use std::sync::Mutex;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::thread;

use crate::{CsrMatrix, Ilu0, Preconditioner, SparseLu, ZeroPivot, thread_count};

/// Approximates the inverse of a matrix by solutions on parts, which may overlap.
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
    factors: Box<dyn Preconditioner + Send + Sync>,
}

impl Schwarz {
    /// Solves exactly on each part. In contrast to incomplete factorizations, this
    /// also works for systems with zeros on the diagonal.
    ///
    /// Every unknown must be in exactly one of the parts, which are then extended
    /// by `overlap` layers of unknowns that are coupled to them.
    pub fn new(matrix: &CsrMatrix, parts: &[Vec<usize>], overlap: usize) -> Self {
        let factorize = |part: &CsrMatrix| -> Result<Box<dyn Preconditioner + Send + Sync>, _> {
            Ok::<_, ZeroPivot>(Box::new(SparseLu::with_threads(part, 1)))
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
        Self::with_factors(matrix, parts, overlap, |part| {
            Ok(Box::new(Ilu0::new(part)?))
        })
    }

    fn with_factors(
        matrix: &CsrMatrix,
        parts: &[Vec<usize>],
        overlap: usize,
        factorize: impl Fn(&CsrMatrix) -> Result<Box<dyn Preconditioner + Send + Sync>, ZeroPivot>
        + Sync,
    ) -> Result<Self, ZeroPivot> {
        let count: usize = parts.iter().map(Vec::len).sum();
        assert_eq!(count, matrix.size(), "the parts must cover all unknowns");
        let parts = in_parallel(
            parts.len(),
            || vec![0u32; matrix.size()],
            |local, index| {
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
                let factors = factorize(&extract(matrix, &unknowns, local));
                for &unknown in &unknowns {
                    local[unknown as usize] = 0;
                }
                Ok(Part {
                    unknowns,
                    owned,
                    factors: factors?,
                })
            },
        );
        let parts = parts.into_iter().collect::<Result<_, _>>()?;
        Ok(Schwarz { parts })
    }
}

/// The rows and columns of some unknowns. `local` contains their numbers plus 1.
fn extract(matrix: &CsrMatrix, unknowns: &[u32], local: &[u32]) -> CsrMatrix {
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

/// Computes `count` results with all threads. Every thread has its own workspace.
pub(crate) fn in_parallel<T: Send, W>(
    count: usize,
    workspace: impl Fn() -> W + Sync,
    compute: impl Fn(&mut W, usize) -> T + Sync,
) -> Vec<T> {
    let next = AtomicUsize::new(0);
    let results: Vec<Mutex<Option<T>>> = (0..count).map(|_| Mutex::new(None)).collect();
    let work = || {
        let mut workspace = workspace();
        loop {
            let index = next.fetch_add(1, Ordering::Relaxed);
            let Some(result) = results.get(index) else {
                return;
            };
            let value = compute(&mut workspace, index);
            *result.lock().expect("no thread panics with the lock") = Some(value);
        }
    };
    thread::scope(|scope| {
        for _ in 1..thread_count().min(count) {
            scope.spawn(work);
        }
        work();
    });
    results
        .into_iter()
        .map(|result| {
            let value = result.into_inner().expect("all threads have finished");
            value.expect("every index is processed")
        })
        .collect()
}

impl Preconditioner for Schwarz {
    fn apply(&self, x: &mut [f64]) {
        let source: &[f64] = x;
        let solutions = in_parallel(
            self.parts.len(),
            || (),
            |(), index| {
                let part = &self.parts[index];
                let mut values: Vec<f64> =
                    part.unknowns.iter().map(|&i| source[i as usize]).collect();
                part.factors.apply(&mut values);
                values.truncate(part.owned);
                values
            },
        );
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
