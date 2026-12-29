//! Elimination of many small groups of unknowns that depend on each other only within a group.

use std::sync::Arc;

use weakform_kernels::{for_each_chunk, map};

use crate::{CsrMatrix, Preconditioner};

/// A diagonal entry that grows by more than this shows that the eliminated unknowns hold the
/// others, like a pressure that keeps a volume. Solvers cope better with both together then.
const LARGEST_GROWTH: f64 = 10.0;
/// Pivots that are smaller than this, compared to the largest entry of the group, are zero.
const SMALLEST_PIVOT: f64 = 1e-12;

/// Which unknowns are eliminated, and where the entries of the remaining matrix are.
///
/// The equations of the others with the reaction of all groups are the Schur complement, which
/// is also called static condensation if the groups are the inner unknowns of elements.
pub struct Condensation {
    /// The remaining unknowns, sorted.
    kept: Vec<u32>,
    groups: Vec<Group>,
    /// For each remaining row, the groups with unknowns in it.
    groups_of_rows: Vec<Vec<u32>>,
    /// The remaining matrix without values.
    pattern: CsrMatrix,
    /// Identifies the pattern of the whole matrix.
    fingerprint: u64,
}

struct Group {
    eliminated: Vec<u32>,
    /// Numbers of the remaining unknowns that the group depends on, sorted.
    others: Vec<u32>,
}

/// How a group reacts, or nothing if nothing depends on it.
struct Reaction {
    /// The inverse of the matrix of the group, by rows.
    inverse: Vec<f64>,
    /// What each unknown of the group gains from each other one, by rows.
    response: Vec<f64>,
}

/// What is needed to get back from the remaining unknowns to all of them.
pub struct Condensed {
    plan: Arc<Condensation>,
    reactions: Vec<Reaction>,
    /// For each remaining row, the unknowns of groups in it with their factors.
    rows: Vec<Vec<(u32, f64)>>,
}

impl Condensation {
    /// Every unknown may be part of one group at most. Only the pattern of the matrix matters.
    /// `None` if there are entries between different groups.
    pub fn new(matrix: &CsrMatrix, groups: Vec<Vec<u32>>) -> Option<Self> {
        const KEPT: u32 = u32::MAX;
        let mut group_of = vec![KEPT; matrix.size()];
        for (index, group) in groups.iter().enumerate() {
            for &unknown in group {
                group_of[unknown as usize] = index as u32;
            }
        }
        let is_kept = |&unknown: &u32| group_of[unknown as usize] == KEPT;
        let kept: Vec<u32> = (0..matrix.size() as u32).filter(is_kept).collect();
        let mut numbers = vec![0; matrix.size()];
        for (number, &unknown) in kept.iter().enumerate() {
            numbers[unknown as usize] = number as u32;
        }
        let groups = map(groups.len(), |index| {
            let mut others = Vec::new();
            for &unknown in &groups[index] {
                for &column in matrix.row(unknown as usize).0 {
                    match group_of[column as usize] {
                        KEPT => others.push(numbers[column as usize]),
                        other if other as usize != index => return None,
                        _ => {}
                    }
                }
            }
            others.sort_unstable();
            others.dedup();
            Some(Group {
                eliminated: groups[index].clone(),
                others,
            })
        });
        let groups: Vec<Group> = groups.into_iter().collect::<Option<_>>()?;
        let rows = map(kept.len(), |row| {
            let columns = matrix.row(kept[row] as usize).0;
            let own = columns.iter().map(|&column| group_of[column as usize]);
            let mut own: Vec<u32> = own.filter(|&group| group != KEPT).collect();
            own.sort_unstable();
            own.dedup();
            let direct = columns.iter().filter(|column| is_kept(column));
            let mut entries: Vec<u32> = direct.map(|&column| numbers[column as usize]).collect();
            for &group in &own {
                entries.extend(&groups[group as usize].others);
            }
            entries.sort_unstable();
            entries.dedup();
            (own, entries)
        });
        let mut starts = vec![0];
        let mut columns = Vec::new();
        let mut groups_of_rows = Vec::with_capacity(rows.len());
        for (own, entries) in rows {
            columns.extend(entries);
            starts.push(columns.len());
            groups_of_rows.push(own);
        }
        Some(Condensation {
            kept,
            groups,
            groups_of_rows,
            pattern: CsrMatrix::from_pattern(starts, columns),
            fingerprint: matrix.fingerprint().0,
        })
    }

    /// Whether this belongs to the pattern of a matrix.
    pub fn fits(&self, matrix: &CsrMatrix) -> bool {
        self.fingerprint == matrix.fingerprint().0
    }

    /// The matrix for the remaining unknowns.
    ///
    /// `None` if the equations of a group do not determine its unknowns, or if the group makes
    /// others much stiffer.
    pub fn apply(self: &Arc<Self>, matrix: &CsrMatrix) -> Option<(CsrMatrix, Condensed)> {
        assert!(self.fits(matrix), "the pattern has changed");
        let reactions = map(self.groups.len(), |index| self.reaction(matrix, index));
        let reactions: Vec<Reaction> = reactions.into_iter().collect::<Option<_>>()?;
        // Where an unknown is in its group.
        let mut places = vec![(u32::MAX, 0); matrix.size()];
        for (index, group) in self.groups.iter().enumerate() {
            for (place, &unknown) in group.eliminated.iter().enumerate() {
                places[unknown as usize] = (index as u32, place);
            }
        }
        let mut result = self.pattern.clone();
        result.for_each_row_mut(|row, columns, values| {
            let (own_columns, own_values) = matrix.row(self.kept[row] as usize);
            let own = own_columns.iter().zip(own_values);
            // Both lists are sorted, and the numbers of the remaining unknowns keep their order.
            let direct = own.filter(|(column, _)| places[**column as usize].0 == u32::MAX);
            let mut target = 0;
            for (&column, &value) in direct {
                while self.kept[columns[target] as usize] != column {
                    target += 1;
                }
                values[target] = value;
            }
            let mut sums: Vec<f64> = Vec::new();
            for &group in &self.groups_of_rows[row] {
                let others = &self.groups[group as usize].others;
                let response = &reactions[group as usize].response;
                sums.clear();
                sums.resize(others.len(), 0.0);
                for (&column, &factor) in own_columns.iter().zip(own_values) {
                    let (index, place) = places[column as usize];
                    if index == group && factor != 0.0 && !response.is_empty() {
                        let response = &response[place * others.len()..][..others.len()];
                        for (sum, value) in sums.iter_mut().zip(response) {
                            *sum += factor * value;
                        }
                    }
                }
                let mut target = 0;
                for (&other, &sum) in others.iter().zip(&sums) {
                    while columns[target] != other {
                        target += 1;
                    }
                    values[target] -= sum;
                }
            }
        });
        let grows = result.map_rows(|row, _, _| {
            let old = matrix.get(self.kept[row] as usize, self.kept[row] as usize);
            // This is also true for what is not a number.
            !(result.get(row, row).abs() <= LARGEST_GROWTH * old.abs().max(f64::MIN_POSITIVE))
                && result.get(row, row) != old
        });
        if grows.contains(&true) {
            return None;
        }
        let rows = map(self.kept.len(), |row| {
            let (columns, values) = matrix.row(self.kept[row] as usize);
            let entries = columns.iter().zip(values);
            let own = entries.filter(|(column, value)| {
                places[**column as usize].0 != u32::MAX && **value != 0.0
            });
            own.map(|(&column, &value)| (column, value)).collect()
        });
        let condensed = Condensed {
            plan: self.clone(),
            reactions,
            rows,
        };
        Some((result, condensed))
    }

    fn reaction(&self, matrix: &CsrMatrix, index: usize) -> Option<Reaction> {
        let Group { eliminated, others } = &self.groups[index];
        let (count, width) = (eliminated.len(), others.len());
        let mut own = vec![0.0; count * count];
        let mut coupling = vec![0.0; count * width];
        for (row, &unknown) in eliminated.iter().enumerate() {
            let (columns, values) = matrix.row(unknown as usize);
            for (&column, &value) in columns.iter().zip(values) {
                if let Some(place) = eliminated.iter().position(|&other| other == column) {
                    own[row * count + place] = value;
                } else if value != 0.0 {
                    let number = self.kept.binary_search(&column).ok()? as u32;
                    let place = others.binary_search(&number).ok()?;
                    coupling[row * width + place] = value;
                }
            }
        }
        let inverse = invert(own, count)?;
        let mut response = Vec::new();
        if coupling.iter().any(|&value| value != 0.0) {
            response.resize(count * width, 0.0);
            for (row, response) in response.chunks_exact_mut(width).enumerate() {
                for (factor, coupling) in inverse[row * count..][..count]
                    .iter()
                    .zip(coupling.chunks_exact(width))
                    .filter(|(factor, _)| **factor != 0.0)
                {
                    for (sum, value) in response.iter_mut().zip(coupling) {
                        *sum += factor * value;
                    }
                }
            }
        }
        Some(Reaction { inverse, response })
    }
}

/// The inverse of a small matrix stored by rows, by elimination with exchanges of rows.
pub fn invert(mut matrix: Vec<f64>, size: usize) -> Option<Vec<f64>> {
    let largest = matrix.iter().fold(0.0, |a: f64, b| a.max(b.abs()));
    let mut inverse = vec![0.0; size * size];
    (0..size).for_each(|i| inverse[i * size + i] = 1.0);
    for step in 0..size {
        let size_of = |row: &usize| matrix[row * size + step].abs();
        let pivot = (step..size).max_by(|a, b| size_of(a).total_cmp(&size_of(b)))?;
        // This also refuses what is not a number.
        if !(size_of(&pivot) > SMALLEST_PIVOT * largest && size_of(&pivot).is_finite()) {
            return None;
        }
        if pivot != step {
            for values in [&mut matrix, &mut inverse] {
                (0..size).for_each(|i| values.swap(step * size + i, pivot * size + i));
            }
        }
        let factor = matrix[step * size + step].recip();
        for values in [&mut matrix, &mut inverse] {
            let own = values[step * size..][..size].iter_mut();
            own.for_each(|value| *value *= factor);
        }
        let [own, other] = [&matrix, &inverse].map(|values| values[step * size..][..size].to_vec());
        for row in (0..size).filter(|&row| row != step) {
            let factor = matrix[row * size + step];
            if factor != 0.0 {
                for (values, source) in [(&mut matrix, &own), (&mut inverse, &other)] {
                    let target = values[row * size..][..size].iter_mut();
                    target.zip(source).for_each(|(x, y)| *x -= factor * y);
                }
            }
        }
    }
    Some(inverse)
}

impl Condensed {
    /// The remaining unknowns, sorted.
    pub fn kept(&self) -> &[u32] {
        &self.plan.kept
    }

    /// Solves for all unknowns with a solver for the remaining ones.
    pub fn solve(&self, x: &mut [f64], solve: impl FnOnce(&mut [f64])) {
        /// Groups that a thread takes at a time.
        const PART: usize = 64;
        let plan = &*self.plan;
        let parts = plan.groups.len().div_ceil(PART);
        let groups = |part: usize| part * PART..((part + 1) * PART).min(plan.groups.len());
        let own = map(parts, |part| {
            let mut values = Vec::new();
            for index in groups(part) {
                let eliminated = &plan.groups[index].eliminated;
                let source = eliminated.iter().map(|&unknown| x[unknown as usize]);
                let source: Vec<f64> = source.collect();
                let rows = self.reactions[index].inverse.chunks_exact(source.len());
                values.extend(rows.map(|row| product(row, &source)));
            }
            values
        });
        let own = own.into_iter().flatten();
        let unknowns = plan.groups.iter().flat_map(|group| &group.eliminated);
        for (&unknown, value) in unknowns.zip(own) {
            x[unknown as usize] = value;
        }
        let mut rest = vec![0.0; plan.kept.len()];
        for_each_chunk(&mut rest, 16 * PART, |part, rest| {
            let start = part * 16 * PART;
            let rows = plan.kept[start..].iter().zip(&self.rows[start..]);
            for (rest, (&unknown, row)) in rest.iter_mut().zip(rows) {
                let known = row
                    .iter()
                    .map(|&(column, value)| value * x[column as usize]);
                *rest = x[unknown as usize] - known.sum::<f64>();
            }
        });
        solve(&mut rest);
        let changes = map(parts, |part| {
            let mut values = Vec::new();
            for index in groups(part) {
                let Group { eliminated, others } = &plan.groups[index];
                let response = &self.reactions[index].response;
                if response.is_empty() {
                    values.resize(values.len() + eliminated.len(), 0.0);
                    continue;
                }
                let source: Vec<f64> = others.iter().map(|&i| rest[i as usize]).collect();
                let rows = response.chunks_exact(others.len());
                values.extend(rows.map(|row| product(row, &source)));
            }
            values
        });
        let unknowns = plan.groups.iter().flat_map(|group| &group.eliminated);
        for (&unknown, change) in unknowns.zip(changes.into_iter().flatten()) {
            x[unknown as usize] -= change;
        }
        for (&unknown, value) in plan.kept.iter().zip(rest) {
            x[unknown as usize] = value;
        }
    }

    /// A preconditioner for all unknowns from one for the remaining ones.
    pub fn with(self, inner: Box<dyn Preconditioner>) -> Box<dyn Preconditioner> {
        Box::new(Whole {
            condensed: self,
            inner,
        })
    }
}

fn product(row: &[f64], x: &[f64]) -> f64 {
    row.iter().zip(x).map(|(a, b)| a * b).sum()
}

struct Whole {
    condensed: Condensed,
    inner: Box<dyn Preconditioner>,
}

impl Preconditioner for Whole {
    fn apply(&self, x: &mut [f64]) {
        self.condensed.solve(x, |rest| self.inner.apply(rest));
    }

    fn is_variable(&self) -> bool {
        self.inner.is_variable()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::SparseLu;

    /// A chain of nodes with two unknowns in each link between them, which nothing else sees.
    fn chain(links: usize, own: f64) -> (CsrMatrix, Vec<Vec<u32>>) {
        let nodes = links + 1;
        let size = nodes + 2 * links;
        let mut rows = vec![Vec::new(); size];
        for (node, row) in rows.iter_mut().enumerate().take(nodes) {
            row.push((node as u32, 4.0));
        }
        let mut groups = Vec::new();
        for link in 0..links {
            let group = [nodes + 2 * link, nodes + 2 * link + 1];
            for (place, &unknown) in group.iter().enumerate() {
                rows[unknown].push((unknown as u32, own));
                rows[unknown].push((group[1 - place] as u32, 0.5));
                for end in [link, link + 1] {
                    rows[unknown].push((end as u32, 0.3 + 0.1 * (place + end - link) as f64));
                    rows[end].push((unknown as u32, 0.2 - 0.3 * place as f64));
                }
            }
            groups.push(group.map(|unknown| unknown as u32).to_vec());
        }
        let empty = CsrMatrix::from_pattern(vec![0; size + 1], Vec::new());
        (empty.with_entries(rows), groups)
    }

    #[test]
    fn groups_are_eliminated_exactly() {
        let (matrix, groups) = chain(200, 2.0);
        let plan = Arc::new(Condensation::new(&matrix, groups).unwrap());
        let (rest, condensed) = plan.apply(&matrix).unwrap();
        assert_eq!(rest.size(), 201);
        let expected: Vec<f64> = (0..matrix.size()).map(|i| (i as f64).sin()).collect();
        let mut x = vec![0.0; matrix.size()];
        matrix.multiply(&expected, &mut x);
        condensed.with(Box::new(SparseLu::new(&rest))).apply(&mut x);
        for (x, expected) in x.iter().zip(&expected) {
            assert!((x - expected).abs() < 1e-12);
        }
    }

    #[test]
    fn groups_stay_where_they_cannot_be_eliminated() {
        // Both equations of a group are the same.
        let (matrix, groups) = chain(3, 0.5);
        let plan = Arc::new(Condensation::new(&matrix, groups).unwrap());
        assert!(plan.apply(&matrix).is_none());
        // The groups depend on each other.
        let (matrix, _) = chain(3, 2.0);
        let split = (4..10).map(|unknown| vec![unknown]).collect();
        assert!(Condensation::new(&matrix, split).is_none());
    }
}
