//! Meshes that are refined where a first solution is not accurate.

use std::sync::Arc;

use weakform_fem::{
    Adaptation, Coordinates, Element, Error, ErrorEstimate, Goal, Problem, Region, State,
};
use weakform_mesh::{DomainId, Mesh};
use weakform_symbolic::Expr;

use crate::ModelError;
use crate::document::{Entry, Section};
use crate::formula::split_list;
use crate::gas_mesh::GasMesh;
use crate::results::{Quantity, regions};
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
    /// The mesh that keeps its cells, if a gas has one of its own.
    kept: Option<Side>,
    is_transient: bool,
    /// What the mesh is made for, with the relative error it may have.
    pub goal: Option<(Arc<Target>, f64)>,
}

/// One of two meshes at the same place.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Side {
    Shared,
    Gas,
}

/// What a mesh can be made for.
pub(crate) enum Target {
    /// A result by its name.
    Result(String),
    /// A number that is no result otherwise.
    Quantity(Quantity),
    /// A formula everywhere in some domains.
    Field(Vec<Region>, Expr),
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
    /// These are missing for fields.
    values: Vec<f64>,
    /// The changes since the mesh before, relative to the size.
    changes: Vec<f64>,
    /// Sums of the expected contributions of all cells to the error.
    indicators: Vec<f64>,
}

impl Convergence {
    pub fn add(&mut self, value: f64, indicator: f64) {
        let last = self.values.last().copied().unwrap_or(0.0);
        self.values.push(value);
        let change = (value - last).abs() / value.abs().max(f64::MIN_POSITIVE);
        self.add_change(change, indicator);
    }

    /// Adds the relative change of something that is no number. The first one is ignored.
    pub fn add_change(&mut self, change: f64, indicator: f64) {
        self.changes.push(change);
        self.indicators.push(indicator);
    }

    /// The estimated relative error on the last mesh, from the third one on.
    ///
    /// One small change may be a coincidence, so that the change before counts as well.
    pub fn error(&self) -> Option<f64> {
        let count = self.changes.len();
        if count < 3 {
            return None;
        }
        let ratio = self.indicators[count - 2] / self.indicators[count - 1];
        // Neither standstill nor miracles are credible.
        let ratio = if ratio.is_finite() {
            ratio.clamp(1.1, 8.0)
        } else {
            1.1
        };
        let change = self.changes[count - 1].max(self.changes[count - 2] / ratio);
        Some(change / (ratio - 1.0))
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

    /// Whether they are contributions to the error of a goal.
    pub fn is_weighted(&self) -> bool {
        self.influence.is_some()
    }
}

/// Refinements unless their number is given, with and without a known accuracy.
const MOST_STEPS: usize = 12;
const USUAL_STEPS: usize = 3;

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

/// What has to be accurate if nothing else is said.
const USUAL_ACCURACY: f64 = 0.01;

/// Reads a relative error such as `1 %` or `0.01`.
fn read_accuracy(text: &str) -> Option<f64> {
    let (number, unit) = match text.strip_suffix('%') {
        Some(number) => (number, 0.01),
        None => (text, 1.0),
    };
    let error = number.trim().parse::<f64>().ok()? * unit;
    (error > 0.0 && error < 1.0).then_some(error)
}

/// Reads what the mesh is refined for, and its accuracy.
///
/// `results` are the names of results, to which natural frequencies are added by `modes`.
pub(crate) fn read_goal(
    setup: &Setup<'_>,
    section: &Section,
    results: &[&str],
    has_modes: bool,
) -> Result<Option<(Target, f64)>, ModelError> {
    let Some(entry) = section.get("goal") else {
        if let Some(accuracy) = section.get("accuracy") {
            return Err(accuracy.error("\"goal\" required"));
        }
        return Ok(None);
    };
    let mut text = entry.value.trim();
    let accuracy = match section.get("accuracy") {
        Some(accuracy) => read_accuracy(accuracy.value.trim())
            .ok_or_else(|| accuracy.error("Relative error required, e.g. \"1 %\""))?,
        // Both can be in one line.
        None => match text.rsplit_once(',') {
            Some((start, end)) if read_accuracy(end.trim()).is_some() => {
                text = start.trim();
                read_accuracy(end.trim()).unwrap_or(USUAL_ACCURACY)
            }
            _ => USUAL_ACCURACY,
        },
    };
    let is_mode = has_modes && crate::is_mode_value(text);
    if is_mode || results.contains(&text) {
        return Ok(Some((Target::Result(text.to_owned()), accuracy)));
    }
    let part = Entry::new(entry.line, entry.key.clone(), text.to_owned());
    if text.contains(':') {
        let quantity = Quantity::read(setup, &part)?;
        return Ok(Some((Target::Quantity(quantity), accuracy)));
    }
    let expr = part.formula(&setup.names)?;
    if has_modes {
        let message = "Whole field not supported for modes; \"frequency_1\", \"load_factor_1\" or an operation such as \"max: ...\" required";
        return Err(entry.error(message));
    }
    let problem = &setup.problem;
    let is_edge = |element| matches!(element, Element::Edge | Element::QuadraticEdge);
    if problem
        .fields()
        .into_iter()
        .any(|field| is_edge(problem.element(field)))
    {
        let message = "Whole field not supported with 3D magnetic fields or waves; operation such as \"max: ...\" required";
        return Err(entry.error(message));
    }
    let regions = regions(setup, &part, &expr, &[], &[])?;
    Ok(Some((Target::Field(regions, expr), accuracy)))
}

pub(crate) fn read_refinement(
    setup: &mut Setup<'_>,
    section: &Section,
    goal: Option<(Target, f64)>,
    is_transient: bool,
) -> Result<Refinement, ModelError> {
    let goal = goal.map(|(target, accuracy)| (Arc::new(target), accuracy));
    let names = &setup.given;
    if let Some(entry) = section.get("goal").filter(|_| is_transient) {
        return Err(entry.error("Not supported in studies with \"end\""));
    }
    let steps = match section.get("steps") {
        Some(entry) => entry.count(names)?,
        None if goal.is_some() || section.get("tolerance").is_some() => MOST_STEPS,
        None => USUAL_STEPS,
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
        kept: None,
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
    refinement.kept = read_kept(setup, section, &refinement.fields)?;
    Ok(refinement)
}

/// Whether a field belongs to the cells of the mesh of the gas.
fn is_in_gas(setup: &Setup<'_>, field: &MainField) -> bool {
    let mut domains = setup.all_domains().into_iter();
    let mut parts = field.parts.iter();
    let part = parts.next().expect("each field has one");
    !domains.any(|domain| setup.problem.is_active(part.id(), domain))
}

/// The mesh that is not refined: the one that is not selected, or on which no error is known.
fn read_kept(
    setup: &Setup<'_>,
    section: &Section,
    fields: &[MainField],
) -> Result<Option<Side>, ModelError> {
    let has_own_mesh = setup.gas_mesh.exists();
    let is_known = |side: Side| {
        let mut fields = fields.iter();
        fields.any(|field| is_in_gas(setup, field) == (side == Side::Gas))
    };
    let sides = [Side::Shared, Side::Gas];
    let selected = match section.get("meshes") {
        None => None,
        Some(entry) if !has_own_mesh => return Err(entry.error("[mesh.gas] required")),
        Some(entry) => {
            let side = match entry.value.as_str() {
                "all" => None,
                "shared" => Some(Side::Shared),
                "gas" => Some(Side::Gas),
                _ => {
                    let message = "Valid values: \"all\", \"shared\", \"gas\"";
                    return Err(entry.error(message));
                }
            };
            let mut wanted = sides.into_iter();
            if wanted.any(|other| side.is_none_or(|side| side == other) && !is_known(other)) {
                return Err(entry.error("No selected physics on this mesh"));
            }
            side
        }
    };
    let is_kept = |side: &Side| match selected {
        Some(selected) => *side != selected,
        None => !is_known(*side),
    };
    Ok(sides.into_iter().find(is_kept).filter(|_| has_own_mesh))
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
        self.forget_kept(problem.mesh(), &mut squares);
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
        goals: &[(f64, Goal)],
    ) -> Result<Option<Errors>, Error> {
        let Some(influence) = problem.influence(state, goals)? else {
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
        self.forget_kept(problem.mesh(), &mut squares);
        let is_useful = squares.iter().sum::<f64>() > 0.0;
        weigh(&mut roughness, &squares);
        Ok(is_useful.then_some(Errors {
            squares,
            roughness,
            influence: Some(influence.state),
        }))
    }

    /// Which domains keep their cells.
    fn is_kept(&self, mesh: &Mesh) -> impl Fn(DomainId) -> bool + use<> {
        let (meshes, kept) = (GasMesh::find(mesh), self.kept);
        move |domain| {
            let side = match meshes.original(domain) == domain {
                true => Side::Shared,
                false => Side::Gas,
            };
            kept == Some(side)
        }
    }

    /// No refinement can reduce the errors on a mesh that keeps its cells.
    fn forget_kept(&self, mesh: &Mesh, squares: &mut [f64]) {
        let is_kept = self.is_kept(mesh);
        for (cell, square) in squares.iter_mut().enumerate() {
            if is_kept(mesh.cell_domain(cell)) {
                *square = 0.0;
            }
        }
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
        // Nothing changes anywhere, for instance without any load.
        if !errors.squares.iter().sum::<f64>().is_normal() {
            return Ok(None);
        }
        let mut adaptation = Adaptation::new(problem);
        for state in solutions.iter().flatten().chain(&errors.influence) {
            for part in self.fields.iter().flat_map(|field| &field.parts) {
                adaptation.add(problem, state, *part)?;
            }
        }
        // The error of a result is a sum of contributions, not of their squares.
        let is_sum = self.has_result() || errors.influence.is_some();
        let power = if is_sum { 1 } else { 2 };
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
        let mesh = problem.mesh();
        let is_kept = self.is_kept(mesh);
        let kept = (0..count).filter(|&cell| is_kept(mesh.cell_domain(cell)));
        let kept = kept.count() as f64;
        let limit = (kept + growth * (count as f64 - kept)).min(self.limit as f64);
        let (squares, roughness) = (&errors.squares, &errors.roughness);
        let reduction = reduction.powi(power);
        let errors = (&squares[..], &roughness[..]);
        let metrics = adaptation.metrics(problem, errors, &is_kept, reduction, limit);
        let new = mesh.remeshed(&metrics);
        Ok(Some(match self.kept {
            Some(_) => mesh.with_domains_of(&new, &|domain| !is_kept(domain)),
            None => new,
        }))
    }

    /// Whether the goal is a single number.
    pub fn has_result(&self) -> bool {
        let goal = self.goal.as_ref();
        goal.is_some_and(|(target, _)| !matches!(**target, Target::Field(..)))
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
        // Those of a mesh that keeps its cells have no errors.
        order.retain(|&cell| squares[cell] > 0.0);
        Some(order)
    }
}

/// A number that is accurate if a formula is: the square of its deviation from the mean.
pub(crate) fn field_goal(
    problem: &Problem,
    (regions, expr): (&[Region], &Expr),
    state: &State,
) -> Result<Goal, Error> {
    const DEGREE: usize = 2;
    let mut sums = [0.0; 2];
    for &region in regions {
        sums[0] += problem.integrate(state, region, expr, DEGREE)?;
        sums[1] += problem.integrate(state, region, &1.0.into(), DEGREE)?;
    }
    let square = (expr - sums[0] / sums[1]).pow(2.0);
    let parts = regions.iter().map(|&region| (region, square.clone()));
    Ok(Goal::Integrals(parts.collect()))
}

/// How much a formula differs between two states, relative to how much it varies itself.
pub(crate) fn field_change(
    problem: &Problem,
    (regions, expr): (&[Region], &Expr),
    states: &[State],
    others: &[State],
) -> Result<f64, Error> {
    let mesh = problem.mesh();
    let is_axisymmetric = problem.coordinates() == Coordinates::Axisymmetric;
    let mut change = 0.0;
    // The sums of weights, of values and of their squares.
    let mut sums = [0.0; 3];
    for (state, other) in states.iter().zip(others) {
        for &region in regions {
            let new = problem.nodal_average(state, region, expr)?;
            let old = problem.nodal_average(other, region, expr)?;
            for cell in 0..mesh.cell_count() {
                if region != Region::Domain(mesh.cell_domain(cell)) {
                    continue;
                }
                let corners = mesh.cell_vertices(cell);
                let edges = mesh.cell_edges(cell).iter();
                let middles = edges.map(|edge| mesh.vertices().len() + edge);
                let nodes: Vec<usize> = corners.iter().copied().chain(middles).collect();
                let mut weight = mesh.cell_measure(cell) / nodes.len() as f64;
                if is_axisymmetric {
                    let radii = corners.iter().map(|&v| mesh.vertices()[v][0]);
                    weight *= radii.sum::<f64>() / corners.len() as f64;
                }
                for node in nodes {
                    let (new, old) = (new[node], old[node]);
                    if new.is_finite() && old.is_finite() {
                        change += weight * (new - old).powi(2);
                        sums[0] += weight;
                        sums[1] += weight * new;
                        sums[2] += weight * new * new;
                    }
                }
            }
        }
    }
    let [total, sum, square] = sums;
    let variation = square - sum * sum / total;
    // A constant field has no variation apart from rounding errors.
    let size = variation.max(1e-12 * square).max(f64::MIN_POSITIVE);
    Ok((change / size).sqrt())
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
