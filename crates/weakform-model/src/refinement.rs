//! Meshes that are refined where a first solution is not accurate.

use weakform_fem::{Adaptation, Error, ErrorEstimate, Goal, Problem, State};
use weakform_mesh::Mesh;

use crate::ModelError;
use crate::document::{Entry, Section};
use crate::formula::split_list;
use crate::setup::{MainField, Setup, unknown};

/// How the mesh is refined.
#[derive(Clone)]
pub(crate) struct Refinement {
    /// Number of times.
    pub steps: usize,
    /// The part of the squared error that the refined cells have together.
    fraction: f64,
    /// Whether that part is given, so that cells have to be divided.
    divides: bool,
    /// No refinement takes place beyond this number of cells.
    pub limit: usize,
    /// The relative error that is accurate enough.
    pub tolerance: f64,
    fields: Vec<MainField>,
    is_transient: bool,
    /// A result with the relative error it may have.
    pub goal: Option<(String, f64)>,
}

/// How well a result that the mesh is refined for is known.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum GoalStatus {
    /// The estimated error is small enough.
    Reached,
    /// The number of cells or refinements is not sufficient.
    Limited,
    /// The value keeps changing by the same amount or more, such as a stress at a sharp corner.
    Singular,
}

/// The values of a result on meshes that become finer.
#[derive(Default)]
pub(crate) struct Convergence {
    values: Vec<f64>,
    /// Sums of the expected contributions of all cells to the error.
    indicators: Vec<f64>,
}

impl Convergence {
    pub fn add(&mut self, value: f64, indicator: f64) {
        self.values.push(value);
        self.indicators.push(indicator);
    }

    /// The estimated error of the last value relative to it, from the third mesh on.
    ///
    /// One small change may be a coincidence, so that the change before counts as well.
    pub fn error(&self) -> Option<f64> {
        let count = self.values.len();
        if count < 3 {
            return None;
        }
        let change = |i: usize| (self.values[i] - self.values[i - 1]).abs();
        let ratio = |i: usize| {
            let ratio = self.indicators[i - 1] / self.indicators[i];
            // Neither standstill nor miracles are credible.
            if ratio.is_finite() {
                ratio.clamp(1.1, 8.0)
            } else {
                1.1
            }
        };
        let last = ratio(count - 1);
        let change = change(count - 1).max(change(count - 2) / last);
        Some(change / (last - 1.0) / self.values[count - 1].abs().max(f64::MIN_POSITIVE))
    }

    /// Whether the value keeps growing in the same direction without slowing down.
    pub fn is_singular(&self) -> bool {
        let changes: Vec<f64> = self.values.windows(2).map(|w| w[1] - w[0]).collect();
        let Some([a, b, c, d]) = changes.last_chunk::<4>() else {
            return false;
        };
        let size = self.values.last().map_or(0.0, |value| value.abs());
        [(a, b), (b, c), (c, d)]
            .iter()
            .all(|(first, second)| *first * *second > 0.0 && second.abs() > 0.7 * first.abs())
            && d.abs() > 1e-3 * size
    }
}

/// The errors of a solution, relative to its size.
pub(crate) struct Errors {
    /// Squares in each cell.
    pub squares: Vec<f64>,
    /// Squares of errors relative to those of the fields in each cell, which tell where the
    /// mesh does not resolve them.
    roughness: Vec<f64>,
    /// How much a goal depends on the equations.
    influence: Option<State>,
}

impl Errors {
    pub fn total(&self) -> f64 {
        self.squares.iter().sum::<f64>().sqrt()
    }
}

/// Refinements for a goal unless their number is given.
const GOAL_STEPS: usize = 12;

/// How many times as many cells a new mesh has at most, without and with a known accuracy.
const USUAL_GROWTH: f64 = 1.5;
const MOST_GROWTH: f64 = 4.0;
/// The error on a new mesh relative to that on the one before.
const USUAL_REDUCTION: f64 = 0.4;
const LEAST_REDUCTION: f64 = 0.7;
const MOST_REDUCTION: f64 = 0.2;
/// How much more accurate a new mesh is made than expected to be necessary.
const MARGIN: f64 = 1.2;

/// For a goal, at least one of this number of cells is refined.
const LEAST_PART: usize = 8;

/// Reads the name of a result and its accuracy, such as `drag, 1 %`.
fn read_goal(entry: &Entry) -> Result<(String, f64), ModelError> {
    let message = "Result and relative error required, e.g. \"drag, 1 %\"";
    let [name, error] = split_list(&entry.value)[..] else {
        return Err(entry.error(message));
    };
    let (number, unit) = match error.strip_suffix('%') {
        Some(number) => (number, 0.01),
        None => (error, 1.0),
    };
    let error = number.trim().parse::<f64>().ok().map(|x| x * unit);
    let error = error.filter(|error| *error > 0.0 && *error < 1.0);
    Ok((name.to_owned(), error.ok_or_else(|| entry.error(message))?))
}

pub(crate) fn read_refinement(
    setup: &mut Setup<'_>,
    section: &Section,
    is_transient: bool,
) -> Result<Refinement, ModelError> {
    let names = &setup.given;
    let goal = section.get("goal").map(read_goal).transpose()?;
    if goal.is_some() && is_transient {
        let entry = section.require("goal")?;
        return Err(entry.error("Not supported in studies with \"end\""));
    }
    let steps = match section.get("steps") {
        Some(entry) => entry.count(names)?,
        None if goal.is_some() => GOAL_STEPS,
        None => section.require("steps")?.count(names)?,
    };
    let mut refinement = Refinement {
        steps,
        goal,
        divides: section.get("fraction").is_some(),
        // The error of a result is a sum of contributions, not of their squares.
        fraction: if section.get("goal").is_some() {
            0.7
        } else {
            0.5
        },
        limit: if is_transient { 50_000 } else { 200_000 },
        tolerance: 0.0,
        fields: Vec::new(),
        is_transient,
    };
    if is_transient {
        // Without it, the mesh would be as fine as possible at all times.
        section.require("tolerance")?;
    }
    if let Some(entry) = section.get("fraction") {
        if is_transient {
            return Err(entry.error("Without effect in studies with \"end\""));
        }
        refinement.fraction = entry.positive(names)?;
        if refinement.fraction > 1.0 {
            return Err(entry.error("Maximum value: 1"));
        }
    }
    if let Some(entry) = section.get("cells") {
        refinement.limit = entry.count(names)?;
    }
    if let Some(entry) = section.get("tolerance") {
        if refinement.goal.is_some() {
            return Err(entry.error("Not compatible with \"goal\""));
        }
        refinement.tolerance = entry.positive(names)?;
    }
    let mut known: Vec<String> = Vec::new();
    for field in &setup.main_fields {
        if !known.contains(&field.physics) {
            known.push(field.physics.clone());
        }
    }
    let selected = match section.get("physics") {
        None => known,
        Some(entry) => split_list(&entry.value)
            .into_iter()
            .map(|name| {
                let name = name.to_owned();
                if known.contains(&name) {
                    Ok(name)
                } else {
                    Err(entry.error(unknown("physics", &name, &known)))
                }
            })
            .collect::<Result<_, _>>()?,
    };
    let fields = std::mem::take(&mut setup.main_fields).into_iter();
    refinement.fields = fields
        .filter(|field| selected.contains(&field.physics))
        .collect();
    Ok(refinement)
}

/// Squares of errors relative to those of the field in each cell.
fn roughness_of(error: &ErrorEstimate) -> Vec<f64> {
    /// Where a field is much smaller than elsewhere, errors relative to it do not count.
    const SMALL: f64 = 0.01;
    let least = SMALL * error.sizes.iter().sum::<f64>() / error.sizes.len() as f64;
    let pairs = error.squares.iter().zip(&error.sizes);
    pairs
        .map(|(square, size)| square / (size + least))
        .collect()
}

/// Divides sums by the sums of their weights.
fn weigh(sums: &mut [f64], weights: &[f64]) {
    for (sum, weight) in sums.iter_mut().zip(weights).filter(|(_, w)| **w > 0.0) {
        *sum /= weight;
    }
}

impl Refinement {
    /// Estimates the errors of solutions that count equally. Each one is given by
    /// states whose errors count together.
    pub fn estimate(&self, problem: &Problem, solutions: &[Vec<State>]) -> Result<Errors, Error> {
        self.estimate_with(problem, solutions, &mut Vec::new())
    }

    /// Like [`Refinement::estimate`], but relative to the largest size of each field so
    /// far, which `largest` holds.
    pub fn estimate_with(
        &self,
        problem: &Problem,
        solutions: &[Vec<State>],
        largest: &mut Vec<f64>,
    ) -> Result<Errors, Error> {
        largest.resize(self.fields.len(), 0.0);
        let mut squares = vec![0.0; problem.mesh().cell_count()];
        let mut roughness = squares.clone();
        for states in solutions {
            for (field, largest) in self.fields.iter().zip(&mut *largest) {
                let mut parts = Vec::new();
                for state in states {
                    for &part in &field.parts {
                        parts.push(problem.estimate_error(state, part, field.measure)?);
                    }
                }
                let scale: f64 = parts.iter().map(|part| part.scale).sum();
                let scale = if self.is_transient {
                    *largest = scale.max(*largest);
                    *largest
                } else {
                    scale
                };
                if scale == 0.0 {
                    continue;
                }
                for part in &parts {
                    let own = part.squares.iter().zip(roughness_of(part));
                    for ((sum, rough), (square, own)) in
                        squares.iter_mut().zip(&mut roughness).zip(own)
                    {
                        *sum += square / scale;
                        *rough += square / scale * own;
                    }
                }
            }
        }
        weigh(&mut roughness, &squares);
        Ok(Errors {
            squares,
            roughness,
            influence: None,
        })
    }

    /// Expected contributions of all cells to the error of a goal.
    ///
    /// Errors of the solution matter where the goal depends on them. The product of both
    /// errors counts, as for the energy in linear equations.
    pub fn estimate_goal(
        &self,
        problem: &Problem,
        state: &State,
        goal: &Goal,
    ) -> Result<Option<Errors>, Error> {
        let Some(influence) = problem.influence(state, goal)? else {
            return Ok(None);
        };
        let mut squares = vec![0.0; problem.mesh().cell_count()];
        let mut roughness = squares.clone();
        for field in &self.fields {
            for &part in &field.parts {
                let own = problem.estimate_error(state, part, field.measure)?;
                let dual = problem.estimate_error(&influence.state, part, field.measure)?;
                let scale = (own.scale * dual.scale).sqrt();
                if scale == 0.0 {
                    continue;
                }
                let size = influence.sizes[part.id().0] / scale;
                let [first, second] = [&own, &dual].map(roughness_of);
                for cell in 0..squares.len() {
                    let error = size * (own.squares[cell] * dual.squares[cell]).sqrt();
                    squares[cell] += error;
                    roughness[cell] += error * first[cell].max(second[cell]);
                }
            }
        }
        let is_useful = squares.iter().sum::<f64>() > 0.0;
        weigh(&mut roughness, &squares);
        Ok(is_useful.then_some(Errors {
            squares,
            roughness,
            influence: Some(influence.state),
        }))
    }

    /// A new mesh with cells of suitable sizes and shapes, or `None` if the present one is
    /// good enough or too large. `excess` is the error relative to the wanted one, if known.
    pub fn adapted(
        &self,
        problem: &Problem,
        solutions: &[Vec<State>],
        errors: &Errors,
        excess: Option<f64>,
    ) -> Result<Option<Mesh>, Error> {
        let count = errors.squares.len();
        let excess = match self.goal {
            Some(_) => excess,
            None if self.tolerance > 0.0 => Some(errors.total() / self.tolerance),
            None => None,
        };
        if count >= self.limit || excess.is_some_and(|excess| excess <= 1.0) {
            return Ok(None);
        }
        let mut adaptation = Adaptation::new(problem);
        for state in solutions.iter().flatten().chain(&errors.influence) {
            for part in self.fields.iter().flat_map(|field| &field.parts) {
                adaptation.add(problem, state, *part)?;
            }
        }
        // The error of a result is a sum of contributions, not of their squares.
        let power = if self.goal.is_some() { 1 } else { 2 };
        let reduction = excess.map_or(USUAL_REDUCTION, |excess| {
            (MARGIN * excess)
                .recip()
                .clamp(MOST_REDUCTION, LEAST_REDUCTION)
        });
        let growth = if excess.is_some() {
            MOST_GROWTH
        } else {
            USUAL_GROWTH
        };
        let limit = (growth * count as f64).min(self.limit as f64);
        let (squares, roughness) = (&errors.squares, &errors.roughness);
        let reduction = reduction.powi(power);
        let metrics = adaptation.metrics(problem, squares, roughness, reduction, limit);
        Ok(Some(problem.mesh().remeshed(&metrics)))
    }

    /// Whether new meshes are made instead of dividing cells.
    pub fn makes_meshes(&self, mesh: &Mesh) -> bool {
        // Layers of cells would lose their order.
        !self.divides && mesh.can_be_remeshed() && !mesh.has_layers()
    }

    /// The cells to refine, or `None` if the mesh is good enough or too large.
    pub fn cells(&self, errors: &Errors) -> Option<Vec<usize>> {
        let squares = &errors.squares;
        // A goal has its own measure.
        let is_accurate = self.goal.is_none() && errors.total() <= self.tolerance;
        if is_accurate || squares.len() >= self.limit {
            return None;
        }
        let mut order: Vec<usize> = (0..squares.len()).collect();
        order.sort_by(|&a, &b| squares[b].total_cmp(&squares[a]));
        let wanted = self.fraction * squares.iter().sum::<f64>();
        // A result that hardly changes tells nothing if the mesh is almost the same.
        let mut least = match self.goal {
            Some(_) => squares.len().div_ceil(LEAST_PART),
            None => 0,
        };
        let mut sum = 0.0;
        let count = order.iter().take_while(|&&cell| {
            let is_needed = sum < wanted || least > 0;
            least = least.saturating_sub(1);
            sum += squares[cell];
            is_needed
        });
        let count = count.count();
        order.truncate(count);
        Some(order)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn convergence(values: &[f64]) -> Convergence {
        let mut convergence = Convergence::default();
        for (step, &value) in values.iter().enumerate() {
            convergence.add(value, 0.5f64.powi(step as i32));
        }
        convergence
    }

    #[test]
    fn errors_follow_from_the_last_changes() {
        // The limit is 1, and the error becomes half as large each time.
        let error = convergence(&[1.4, 1.2, 1.1]).error().unwrap();
        assert!((error - 0.1 / 1.1).abs() < 1e-12, "{error}");
        // No change by chance does not mean that there is no error.
        assert!(convergence(&[1.4, 1.2, 1.2]).error().unwrap() > 0.05);
        assert!(convergence(&[1.4, 1.2]).error().is_none());
    }

    #[test]
    fn values_without_a_limit_are_found() {
        assert!(convergence(&[1.0, 1.4, 2.0, 2.8, 4.0]).is_singular());
        assert!(!convergence(&[1.0, 1.5, 1.75, 1.875, 1.94]).is_singular());
    }
}
