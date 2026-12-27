use std::collections::HashMap;
use std::sync::Arc;

use weakform_kernels::{add_scaled, map, thread_count};

use crate::{CsrMatrix, Preconditioner, SparseLu, dot, norm};

/// A group of unknowns and the smooth error shapes to be removed on it.
pub struct Aggregate {
    pub dofs: Vec<usize>,
    /// Each mode has one value per entry of `dofs`.
    pub modes: Vec<Vec<f64>>,
}

/// Combines a preconditioner with an exact solution on a coarse space.
///
/// Most preconditioners remove local errors quickly but hardly affect
/// smooth ones that span the whole domain. Those are nearly combinations of the
/// modes of the aggregates, for which the system is solved directly. Both are combined as in the
/// method A-DEF1.
pub struct TwoLevel {
    matrix: Arc<CsrMatrix>,
    smoother: Box<dyn Preconditioner>,
    aggregates: Vec<Aggregate>,
    /// Index of the first mode of each aggregate.
    offsets: Vec<usize>,
    coarse: SparseLu,
}

impl TwoLevel {
    /// Every unknown may be part of at most one aggregate.
    pub fn new(
        matrix: Arc<CsrMatrix>,
        smoother: Box<dyn Preconditioner>,
        mut aggregates: Vec<Aggregate>,
    ) -> Self {
        let mut offsets = Vec::with_capacity(aggregates.len());
        let mut size = 0;
        // Aggregate and position within it of each unknown.
        let mut locations = vec![None; matrix.size()];
        for (index, aggregate) in aggregates.iter_mut().enumerate() {
            orthonormalize(&mut aggregate.modes);
            offsets.push(size);
            size += aggregate.modes.len();
            for (position, &dof) in aggregate.dofs.iter().enumerate() {
                let previous = locations[dof].replace((index, position));
                assert!(previous.is_none(), "unknown {dof} is in two aggregates");
            }
        }
        let coarse = coarse_matrix(&matrix, &aggregates, &offsets, &locations);
        TwoLevel {
            matrix,
            smoother,
            aggregates,
            offsets,
            coarse: SparseLu::for_iterations(&coarse),
        }
    }
}

impl Preconditioner for TwoLevel {
    fn apply(&self, x: &mut [f64]) {
        let source: &[f64] = x;
        // Aggregates are small, so each task handles several of them.
        let count = self.aggregates.len();
        let tasks = (4 * thread_count()).min(count).max(1);
        let size = count.div_ceil(tasks).max(1);
        let range = |task: usize| task * size..((task + 1) * size).min(count);
        let projections = map(count.div_ceil(size), |task| {
            let mut coarse = Vec::new();
            for aggregate in &self.aggregates[range(task)] {
                coarse.extend(aggregate.modes.iter().map(|mode| {
                    let entries = aggregate.dofs.iter().zip(mode);
                    entries.map(|(&d, m)| source[d] * m).sum::<f64>()
                }));
            }
            coarse
        });
        let mut coarse = projections.concat();
        self.coarse.apply(&mut coarse);
        let corrections = map(count.div_ceil(size), |task| {
            let mut corrections = Vec::new();
            for index in range(task) {
                let aggregate = &self.aggregates[index];
                let start = corrections.len();
                corrections.resize(start + aggregate.dofs.len(), 0.0);
                let modes = aggregate.modes.iter().zip(&coarse[self.offsets[index]..]);
                for (mode, coefficient) in modes {
                    add_scaled(&mut corrections[start..], *coefficient, mode);
                }
            }
            corrections
        });
        let mut correction = vec![0.0; x.len()];
        for (task, corrections) in corrections.iter().enumerate() {
            let dofs = self.aggregates[range(task)].iter().flat_map(|a| &a.dofs);
            for (&dof, value) in dofs.zip(corrections) {
                correction[dof] = *value;
            }
        }
        let mut product = vec![0.0; x.len()];
        self.matrix.multiply(&correction, &mut product);
        add_scaled(x, -1.0, &product);
        self.smoother.apply(x);
        add_scaled(x, 1.0, &correction);
    }

    fn is_variable(&self) -> bool {
        self.smoother.is_variable()
    }
}

/// Makes the vectors orthonormal and drops those that depend on earlier ones.
fn orthonormalize(vectors: &mut Vec<Vec<f64>>) {
    let mut result: Vec<Vec<f64>> = Vec::with_capacity(vectors.len());
    for mut vector in vectors.drain(..) {
        let original = norm(&vector);
        // The second pass removes the rounding errors of the first.
        for _ in 0..2 {
            for other in &result {
                let projection = dot(&vector, other);
                for (v, o) in vector.iter_mut().zip(other) {
                    *v -= projection * o;
                }
            }
        }
        let length = norm(&vector);
        if length > 1e-8 * original {
            vector.iter_mut().for_each(|v| *v /= length);
            result.push(vector);
        }
    }
    *vectors = result;
}

/// The matrix between the modes of all aggregates.
fn coarse_matrix(
    matrix: &CsrMatrix,
    aggregates: &[Aggregate],
    offsets: &[usize],
    locations: &[Option<(usize, usize)>],
) -> CsrMatrix {
    // For each aggregate, the others it is connected to, with dense blocks.
    type Blocks = Vec<(usize, Vec<f64>)>;
    let blocks: Vec<Blocks> = map(aggregates.len(), |index| {
        let mut places: HashMap<usize, usize> = HashMap::new();
        let aggregate = &aggregates[index];
        let height = aggregate.modes.len();
        let mut blocks: Blocks = Vec::new();
        for (i, &row) in aggregate.dofs.iter().enumerate() {
            let (columns, values) = matrix.row(row);
            for (&column, value) in columns.iter().zip(values) {
                let Some((other, j)) = locations[column as usize] else {
                    continue;
                };
                let modes = &aggregates[other].modes;
                let place = *places.entry(other).or_insert_with(|| {
                    blocks.push((other, vec![0.0; height * modes.len()]));
                    blocks.len() - 1
                });
                let block = &mut blocks[place].1;
                if *value == 0.0 || modes.is_empty() {
                    continue;
                }
                for (row_mode, entries) in aggregate
                    .modes
                    .iter()
                    .zip(block.chunks_exact_mut(modes.len()))
                {
                    let factor = row_mode[i] * value;
                    for (entry, mode) in entries.iter_mut().zip(modes) {
                        *entry += factor * mode[j];
                    }
                }
            }
        }
        blocks.sort_unstable_by_key(|(other, _)| *other);
        blocks
    });
    let mut starts = vec![0];
    let (mut columns, mut values) = (Vec::new(), Vec::new());
    for (aggregate, blocks) in aggregates.iter().zip(&blocks) {
        for mode in 0..aggregate.modes.len() {
            for (other, block) in blocks {
                let width = aggregates[*other].modes.len();
                columns.extend((0..width).map(|i| (offsets[*other] + i) as u32));
                values.extend_from_slice(&block[mode * width..][..width]);
            }
            starts.push(columns.len());
        }
    }
    let mut result = CsrMatrix::from_pattern(starts, columns);
    result.values_mut().copy_from_slice(&values);
    result
}
