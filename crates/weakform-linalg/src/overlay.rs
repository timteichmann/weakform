use std::sync::Arc;

use crate::schwarz::extract;
use crate::{CsrMatrix, Preconditioner, SparseLu};

/// Solves the equations of a few unknowns exactly, and those of others with another
/// preconditioner.
///
/// This suits thin parts on the surface of a volume: they may be much stiffer than what is
/// around them, but their equations take little effort. Unknowns can belong to both groups.
/// This is a symmetric multiplicative Schwarz method.
pub struct Overlay {
    matrix: Arc<CsrMatrix>,
    exact: (Vec<u32>, SparseLu),
    others: (Vec<u32>, Box<dyn Preconditioner>),
}

impl Overlay {
    /// Both groups are sorted and together contain all unknowns.
    pub fn new(
        matrix: Arc<CsrMatrix>,
        exact: Vec<u32>,
        others: Vec<u32>,
        solve_others: impl FnOnce(CsrMatrix) -> Box<dyn Preconditioner>,
    ) -> Self {
        let part = |unknowns: &[u32]| {
            let mut local = vec![0; matrix.size()];
            for (index, &unknown) in unknowns.iter().enumerate() {
                local[unknown as usize] = index as u32 + 1;
            }
            extract(&matrix, unknowns, &local)
        };
        let solver = SparseLu::new(&part(&exact));
        let other_solver = solve_others(part(&others));
        Overlay {
            matrix,
            exact: (exact, solver),
            others: (others, other_solver),
        }
    }
}

impl Preconditioner for Overlay {
    fn apply(&self, x: &mut [f64]) {
        let source = x.to_vec();
        x.fill(0.0);
        let mut product = vec![0.0; source.len()];
        let mut correct = |unknowns: &[u32], solver: &dyn Preconditioner, is_first: bool| {
            if !is_first {
                self.matrix.multiply(x, &mut product);
            }
            let places = unknowns.iter().map(|&unknown| unknown as usize);
            let rest = places.clone().map(|i| source[i] - product[i]);
            let mut rest: Vec<f64> = rest.collect();
            solver.apply(&mut rest);
            for (i, change) in places.zip(rest) {
                x[i] += change;
            }
        };
        let (exact, others) = (&self.exact, &self.others);
        correct(&exact.0, &exact.1, true);
        correct(&others.0, others.1.as_ref(), false);
        correct(&exact.0, &exact.1, false);
    }

    fn is_variable(&self) -> bool {
        self.others.1.is_variable()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{GmresOptions, gmres};

    #[test]
    fn a_stiff_part_does_not_disturb_the_others() {
        // A chain of springs of which the first ones are very stiff.
        let count = 60;
        let pattern: Vec<Vec<u32>> = (0..count as u32)
            .map(|i| (i.saturating_sub(1)..(i + 2).min(count as u32)).collect())
            .collect();
        let mut starts = vec![0];
        for row in &pattern {
            starts.push(starts.last().unwrap() + row.len());
        }
        let mut matrix = CsrMatrix::from_pattern(starts, pattern.concat());
        for i in 0..count {
            let stiffness = if i < 20 { 1e4 } else { 1.0 };
            matrix.add(i, i, stiffness);
            if i + 1 < count {
                matrix.add(i, i + 1, -stiffness);
                matrix.add(i + 1, i, -stiffness);
                matrix.add(i + 1, i + 1, stiffness);
            }
        }
        let matrix = Arc::new(matrix);
        let solver = Overlay::new(
            matrix.clone(),
            (0..21).collect(),
            (15..count as u32).collect(),
            |others| Box::new(SparseLu::new(&others)),
        );
        let load = vec![1.0; count];
        let mut x = vec![0.0; count];
        // The displacements are large compared to the forces between the stiff ones.
        let options = GmresOptions {
            tolerance: 1e-8,
            ..GmresOptions::default()
        };
        let outcome = gmres(&*matrix, &solver, &load, &mut x, &options);
        assert!(outcome.converged && outcome.iterations < 10);
    }
}
