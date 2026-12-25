use std::sync::Arc;

use crate::schwarz::extract;
use crate::{CsrMatrix, Preconditioner};

/// Solves the equations of two groups of unknowns in turn, each with a preconditioner of
/// its own.
///
/// This suits thin parts on the surface of a volume: they may be much stiffer than what is
/// around them, but their equations take little effort. It also suits fields of different
/// kinds. Unknowns can belong to both groups. This is a multiplicative Schwarz method.
pub struct Overlay {
    matrix: Arc<CsrMatrix>,
    first: Group,
    second: Group,
    /// Whether the first group is solved again after the second one.
    is_symmetric: bool,
}

/// Some unknowns and what solves their equations.
type Group = (Vec<u32>, Box<dyn Preconditioner>);

impl Overlay {
    /// Both groups are sorted and together contain all unknowns. The first one is solved
    /// before and after the second one.
    pub fn new(
        matrix: Arc<CsrMatrix>,
        (first, solve_first): (Vec<u32>, impl FnOnce(CsrMatrix) -> Box<dyn Preconditioner>),
        (second, solve_second): (Vec<u32>, impl FnOnce(CsrMatrix) -> Box<dyn Preconditioner>),
    ) -> Self {
        let part = |unknowns: &[u32]| {
            let mut local = vec![0; matrix.size()];
            for (index, &unknown) in unknowns.iter().enumerate() {
                local[unknown as usize] = index as u32 + 1;
            }
            extract(&matrix, unknowns, &local)
        };
        let first_solver = solve_first(part(&first));
        let second_solver = solve_second(part(&second));
        Overlay {
            matrix,
            first: (first, first_solver),
            second: (second, second_solver),
            is_symmetric: true,
        }
    }

    /// Solves each group only once, which is enough if the first one hardly depends on the
    /// second one.
    pub fn once(self) -> Self {
        Overlay {
            is_symmetric: false,
            ..self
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
        let (first, second) = (&self.first, &self.second);
        correct(&first.0, first.1.as_ref(), true);
        correct(&second.0, second.1.as_ref(), false);
        if self.is_symmetric {
            correct(&first.0, first.1.as_ref(), false);
        }
    }

    fn is_variable(&self) -> bool {
        self.first.1.is_variable() || self.second.1.is_variable()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{GmresOptions, SparseLu, gmres};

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
        let solve = |part: CsrMatrix| -> Box<dyn Preconditioner> { Box::new(SparseLu::new(&part)) };
        let solver = Overlay::new(
            matrix.clone(),
            ((0..21).collect(), solve),
            ((15..count as u32).collect(), solve),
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

    #[test]
    fn a_group_that_depends_on_no_other_is_solved_once() {
        // The last ones react to the first ones, but not the reverse.
        let count = 40;
        let columns: Vec<u32> = (0..count).flat_map(|_| 0..count as u32).collect();
        let starts = (0..=count).map(|row| row * count).collect();
        let mut matrix = CsrMatrix::from_pattern(starts, columns);
        for i in 0..count {
            matrix.add(i, i, 4.0);
            for j in (0..i).step_by(3) {
                matrix.add(i, j, 1.0 / (1 + i + j) as f64);
            }
        }
        let solve = |part: CsrMatrix| -> Box<dyn Preconditioner> { Box::new(SparseLu::new(&part)) };
        let matrix = Arc::new(matrix);
        let groups = [(0..15).collect(), (15..count as u32).collect()];
        let [first, second] = groups.map(|group: Vec<u32>| (group, solve));
        let solver = Overlay::new(matrix.clone(), first, second).once();
        let load = vec![1.0; count];
        let mut x = load.clone();
        solver.apply(&mut x);
        let mut product = vec![0.0; count];
        matrix.multiply(&x, &mut product);
        let mut errors = product.iter().zip(&load).map(|(a, b)| (a - b).abs());
        assert!(errors.all(|error| error < 1e-12));
    }
}
