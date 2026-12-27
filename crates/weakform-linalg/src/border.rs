//! Elimination of a few unknowns that depend on many others.

use std::sync::Arc;

use weakform_kernels::add_scaled;

use crate::schwarz::extract;
use crate::{CsrMatrix, GmresOptions, Preconditioner, SparseLu, dot, gmres};

/// Combines a preconditioner for most unknowns with an elimination of a few others, such as
/// the current of a coil that drives a field everywhere.
///
/// The equations of the few with the reaction of all others form a small matrix, the Schur
/// complement.
pub struct Border {
    inner: Box<dyn Preconditioner>,
    /// The unknowns of the preconditioner and the few others.
    most: Vec<u32>,
    few: Vec<u32>,
    /// How most unknowns react to each of the few, or nothing if they do not.
    reactions: Vec<Option<Vec<f64>>>,
    /// The equations of the few for all others.
    rows: Vec<Vec<(u32, f64)>>,
    complement: SparseLu,
}

/// Accuracy of the reactions. The iterations for the whole matrix take care of the rest.
const REACTION: GmresOptions = GmresOptions {
    tolerance: 1e-2,
    max_iterations: 30,
    restart: 30,
};

impl Border {
    /// The preconditioner is that of the matrix for `most` of the unknowns, which are sorted.
    pub fn new(
        matrix: &CsrMatrix,
        most: Vec<u32>,
        solve: impl FnOnce(Arc<CsrMatrix>) -> Option<Box<dyn Preconditioner>>,
    ) -> Option<Self> {
        let mut local = vec![0; matrix.size()];
        for (index, &unknown) in most.iter().enumerate() {
            local[unknown as usize] = index as u32 + 1;
        }
        let few = (0..matrix.size()).filter(|&unknown| local[unknown] == 0);
        let few: Vec<u32> = few.map(|unknown| unknown as u32).collect();
        let part = Arc::new(extract(matrix, &most, &local));
        let inner = solve(part.clone())?;

        let mut places = vec![None; matrix.size()];
        for (index, &unknown) in few.iter().enumerate() {
            places[unknown as usize] = Some(index);
        }
        let mut columns: Vec<Option<Vec<f64>>> = vec![None; few.len()];
        for (index, &unknown) in most.iter().enumerate() {
            let (numbers, values) = matrix.row(unknown as usize);
            for (&column, &value) in numbers.iter().zip(values) {
                if let Some(place) = places[column as usize].filter(|_| value != 0.0) {
                    columns[place].get_or_insert_with(|| vec![0.0; most.len()])[index] = value;
                }
            }
        }
        let react = |column: Vec<f64>| {
            let mut reaction = vec![0.0; column.len()];
            gmres(&*part, inner.as_ref(), &column, &mut reaction, &REACTION);
            reaction
        };
        let reactions: Vec<Option<Vec<f64>>> = columns
            .into_iter()
            .map(|column| column.map(react))
            .collect();

        let count = few.len();
        let mut complement = CsrMatrix::from_pattern(
            (0..=count).map(|row| row * count).collect(),
            (0..count).flat_map(|_| 0..count as u32).collect(),
        );
        let mut rows = Vec::new();
        for (index, &unknown) in few.iter().enumerate() {
            let mut rest = Vec::new();
            let (numbers, values) = matrix.row(unknown as usize);
            for (&column, &value) in numbers.iter().zip(values) {
                match places[column as usize] {
                    Some(place) => complement.add(index, place, value),
                    None if value != 0.0 => rest.push((local[column as usize] - 1, value)),
                    None => {}
                }
            }
            for (place, reaction) in reactions.iter().enumerate() {
                if let Some(reaction) = reaction {
                    complement.add(index, place, -product(&rest, reaction));
                }
            }
            rows.push(rest);
        }
        Some(Border {
            inner,
            most,
            few,
            reactions,
            rows,
            complement: SparseLu::new(&complement),
        })
    }
}

fn product(row: &[(u32, f64)], x: &[f64]) -> f64 {
    row.iter()
        .map(|&(column, value)| value * x[column as usize])
        .sum()
}

impl Preconditioner for Border {
    fn apply(&self, x: &mut [f64]) {
        let mut most: Vec<f64> = self.most.iter().map(|&i| x[i as usize]).collect();
        if dot(&most, &most) > 0.0 {
            self.inner.apply(&mut most);
        }
        let few = self.few.iter().zip(&self.rows);
        let mut few: Vec<f64> = few
            .map(|(&i, row)| x[i as usize] - product(row, &most))
            .collect();
        self.complement.apply(&mut few);
        for (reaction, &value) in self.reactions.iter().zip(&few) {
            if let Some(reaction) = reaction {
                add_scaled(&mut most, -value, reaction);
            }
        }
        let unknowns = self.most.iter().zip(most).chain(self.few.iter().zip(few));
        for (&unknown, value) in unknowns {
            x[unknown as usize] = value;
        }
    }

    fn is_variable(&self) -> bool {
        self.inner.is_variable()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn single_unknowns_are_eliminated() {
        // A chain of springs pulled by two unknowns that depend on all of its places, one of
        // them without a diagonal entry.
        let count = 40;
        let size = count + 2;
        let starts = (0..=size).map(|row| row * size).collect();
        let columns = (0..size).flat_map(|_| 0..size as u32).collect();
        let mut matrix = CsrMatrix::from_pattern(starts, columns);
        for i in 0..count {
            matrix.add(i, i, 2.1);
            if i + 1 < count {
                matrix.add(i, i + 1, -1.0);
                matrix.add(i + 1, i, -1.0);
            }
            matrix.add(i, count, 3.0);
            matrix.add(count, i, -5.0);
            matrix.add(i, count + 1, i as f64);
            matrix.add(count + 1, i, 1.0);
        }
        matrix.add(count, count, 1.0);
        let most = (0..count as u32).collect();
        let solver = Border::new(&matrix, most, |part| Some(Box::new(SparseLu::new(&part))));
        let load: Vec<f64> = (0..size).map(|i| (i as f64).sin()).collect();
        let mut x = load.clone();
        solver.unwrap().apply(&mut x);
        let mut product = vec![0.0; size];
        matrix.multiply(&x, &mut product);
        let mut errors = product.iter().zip(&load).map(|(a, b)| (a - b).abs());
        assert!(errors.all(|error| error < 1e-9));
    }
}
