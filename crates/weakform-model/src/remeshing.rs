//! Meshes that follow a solution in time.
//!
//! Every mesh is a refinement of the original one. A new one takes the place of a
//! mesh that is too coarse for the solution, or much finer than necessary.

use weakform_fem::{Decision, Problem, State, TransientOptions};
use weakform_kernels::map;
use weakform_mesh::{Mesh, Refinement as Parts};

use crate::refinement::{Errors, Refinement};
use crate::stop::Watch;
use crate::streams::begin_streams;
use crate::{ModelError, Progress, Recorder, Report, Simulation, Solution, failed};

/// New meshes have this part of the accepted error, so they last for some time.
const RESERVE: f64 = 0.5;
/// How often a step is repeated on better meshes at most.
const LARGEST_REPETITIONS: usize = 4;
/// Steps on a mesh after which a coarser one is considered. The first time is soon,
/// because meshes for sudden changes are often too fine.
const FIRST_STEPS_TO_COARSER: usize = 2;
const STEPS_TO_COARSER: usize = 8;
/// A coarser mesh is worth the change with this part of the cells.
const FEWER_CELLS: f64 = 0.7;
/// Another mesh is worth a repetition if it is expected to reduce the error to this part.
const BETTER: f64 = 0.7;
/// Cells around those with large errors that become fine as well, so that moving
/// details do not leave the fine part at once.
const LAYERS: usize = 2;

/// Squared errors in a cell are expected to change with its size to these powers, for
/// each dimension of space. This is careful in both directions: smaller cells may
/// help less than for smooth solutions, and larger ones may be worse.
const FINER: f64 = 2.0;
const COARSER: f64 = 4.0;

/// A mesh for a solution whose errors are known on another one.
struct Plan {
    parts: Parts,
    /// The expected error.
    error: f64,
}

fn is_much_smaller(new: &Parts, old: &Parts) -> bool {
    (new.mesh.cell_count() as f64) < FEWER_CELLS * old.mesh.cell_count() as f64
}

/// The expected squared error of a cell if its volume changes by a factor.
fn scaled(square: f64, factor: f64, dimension: usize) -> f64 {
    let power = if factor < 1.0 { FINER } else { COARSER };
    square * factor.powf(1.0 + power / dimension as f64)
}

/// The largest volume of cells for which their squared errors are not above a limit.
fn wanted_volumes(mesh: &Mesh, errors: &Errors, limit: f64) -> Vec<f64> {
    let dimension = mesh.dimension();
    let mut volumes: Vec<f64> = (0..mesh.cell_count())
        .map(|cell| {
            let ratio = limit / errors.squares[cell].max(f64::MIN_POSITIVE);
            let power = if ratio < 1.0 { FINER } else { COARSER };
            mesh.cell_measure(cell) * ratio.powf(1.0 / (1.0 + power / dimension as f64))
        })
        .collect();
    for _ in 0..LAYERS {
        let mut smallest = vec![f64::INFINITY; mesh.vertices().len()];
        for (cell, &volume) in volumes.iter().enumerate() {
            for &vertex in mesh.cell_vertices(cell) {
                smallest[vertex] = smallest[vertex].min(volume);
            }
        }
        for (cell, volume) in volumes.iter_mut().enumerate() {
            let around = mesh.cell_vertices(cell).iter();
            *volume = around
                .map(|&vertex| smallest[vertex])
                .fold(*volume, f64::min);
        }
    }
    volumes
}

/// The cells of `old` that share volume with a cell of `new`, out of `candidates`.
fn overlapping(new: &Parts, cell: usize, old: &Parts, candidates: &[usize]) -> Vec<usize> {
    let dimension = new.mesh.dimension();
    let center = std::array::from_fn(|axis| {
        if axis < dimension {
            1.0 / (dimension as f64 + 1.0)
        } else {
            0.0
        }
    });
    let is_inside = |parts: &Parts, cell: usize, point| {
        let place = parts.place_within(cell, point);
        let rest = 1.0 - place[..dimension].iter().sum::<f64>();
        place[..dimension].iter().all(|&x| x > -1e-9) && rest > -1e-9
    };
    let own = new.place(cell, center);
    candidates
        .iter()
        .copied()
        .filter(|&other| {
            // Cells are halved again and again, so one contains the other.
            is_inside(old, other, own) || is_inside(new, cell, old.place(other, center))
        })
        .collect()
}

impl Refinement {
    /// A refinement of `base` for a solution with these errors on `old`, which is also
    /// a refinement of `base`.
    fn plan(&self, base: &Mesh, old: &Parts, errors: &Errors) -> Plan {
        const LARGEST_ATTEMPTS: usize = 12;
        let goal = (RESERVE * self.tolerance).powi(2);
        let mut limit = 4.0 * goal / old.mesh.cell_count() as f64;
        let mut best: Option<Plan> = None;
        for _ in 0..LARGEST_ATTEMPTS {
            let plan = self.plan_with(base, old, errors, limit);
            if plan.parts.mesh.cell_count() > self.limit {
                break;
            }
            let is_enough = plan.error.powi(2) <= goal;
            // A lower limit does not help if no cell may be divided further.
            let is_same = best.as_ref().is_some_and(|best| {
                best.parts.mesh.cell_count() == plan.parts.mesh.cell_count()
                    && best.error == plan.error
            });
            best = Some(plan);
            if is_enough || is_same {
                break;
            }
            limit /= 2.0;
        }
        best.unwrap_or_else(|| {
            // Even the first one has too many cells, so larger errors are accepted.
            loop {
                limit *= 4.0;
                let plan = self.plan_with(base, old, errors, limit);
                let count = plan.parts.mesh.cell_count();
                if count <= self.limit || count == base.cell_count() {
                    break plan;
                }
            }
        })
    }

    /// Divides the cells of `base` until the squared error in each is below a limit.
    fn plan_with(&self, base: &Mesh, old: &Parts, errors: &Errors, limit: f64) -> Plan {
        /// Divided cells have at most half the volume, so most are smaller than wanted.
        const ACCEPTED: f64 = 1.4;
        let dimension = base.dimension();
        let volumes = wanted_volumes(&old.mesh, errors, limit);
        let children = old.children(base.cell_count());
        let mut parts = Parts::none(base);
        let mut below = map(base.cell_count(), |cell| {
            overlapping(&parts, cell, old, &children[cell])
        });
        for _ in 0..self.steps {
            let cells: Vec<usize> = (0..parts.mesh.cell_count())
                .filter(|&cell| {
                    let volume = parts.mesh.cell_measure(cell);
                    let mut others = below[cell].iter();
                    others.any(|&other| volume > ACCEPTED * volumes[other])
                })
                .collect();
            if cells.is_empty() || parts.mesh.cell_count() > self.limit {
                break;
            }
            let (next, origins) = parts.refined_with_origins(&cells);
            let mut counts = vec![0; below.len()];
            for &origin in &origins {
                counts[origin] += 1;
            }
            below = map(origins.len(), |cell| {
                let candidates = &below[origins[cell]];
                if counts[origins[cell]] == 1 {
                    // This cell has not been divided.
                    return candidates.clone();
                }
                overlapping(&next, cell, old, candidates)
            });
            parts = next;
        }
        let mut error = 0.0;
        for (cell, others) in below.iter().enumerate() {
            let volume = parts.share(cell);
            for &other in others {
                let factor = volume / old.share(other);
                // Several new cells in one old cell share its error, and the other way around.
                error += scaled(errors.squares[other], factor, dimension) / factor.max(1.0);
            }
        }
        Plan {
            parts,
            error: error.sqrt(),
        }
    }
}

impl Simulation {
    fn with_parts(&self, parts: &Parts) -> Result<Self, ModelError> {
        let mut next = Simulation::create(self.source.clone(), Some(parts.mesh.clone()))?;
        next.take_file_names(self);
        Ok(next)
    }

    fn errors(
        &self,
        refinement: &Refinement,
        state: &State,
        largest: &mut Vec<f64>,
    ) -> Result<Errors, ModelError> {
        refinement
            .estimate_with(&self.problem, &[vec![state.clone()]], largest)
            .map_err(failed)
    }

    /// Takes over solutions from another refinement of the same mesh.
    fn transfer(&self, other: &Problem, states: &[State], new: &Parts, old: &Parts) -> Vec<State> {
        let mut states = self.problem.transfer_between(other, states, new, old);
        for turbulence in &self.turbulence {
            for state in &mut states {
                turbulence.set_distances(&self.problem, state);
            }
        }
        states
    }

    /// Solves a model in time on meshes that change with the solution.
    pub(crate) fn run_with_changing_mesh(
        &mut self,
        refinement: &Refinement,
        options: &TransientOptions,
        progress: &mut dyn FnMut(Progress),
    ) -> Result<(Vec<Solution>, Report), ModelError> {
        let base = self.problem.mesh().clone();
        let mut parts = Parts::none(&base);
        let mut state = self.initial_state()?;
        // The largest size of each field.
        let mut largest = Vec::new();
        for _ in 0..refinement.steps {
            let errors = self.errors(refinement, &state, &mut largest)?;
            let plan = refinement.plan(&base, &parts, &errors);
            let is_better =
                errors.total() > refinement.tolerance && plan.error <= BETTER * errors.total();
            let has_fewer = is_much_smaller(&plan.parts, &parts)
                && plan.error <= refinement.tolerance.max(errors.total());
            if !is_better && !has_fewer {
                break;
            }
            *self = self.with_parts(&plan.parts)?;
            parts = plan.parts;
            state = self.initial_state()?;
        }

        begin_streams(&self.problem, &self.streams, &mut state)?;
        let mut recorder = Recorder::new(self);
        recorder.record(self, &state)?;
        let mut watch = Watch::new(self, &state)?;
        let mut evolution = self.problem.evolution(state, options);
        let mut repetitions = 0;
        let mut steps_on_mesh = 0;
        // The error before the last refinement, until its effect is known.
        let mut error_before = None;
        // Larger than the wanted error after a refinement that has not helped.
        let mut accepted = refinement.tolerance;
        let mut meshes = 1;
        while !evolution.has_ended(options) && !watch.has_stopped {
            let mut outcome: Result<Option<Plan>, ModelError> = Ok(None);
            let mut decide = |state: &State| -> Result<Decision, ModelError> {
                let errors = self.errors(refinement, state, &mut largest)?;
                let count = parts.mesh.cell_count();
                // Finer cells cannot replace what earlier solutions on coarse ones have
                // missed. They even show it more clearly, so that the error seems to grow.
                if let Some(before) = error_before.take()
                    && errors.total() > BETTER * before
                {
                    accepted = accepted.max(errors.total() / BETTER);
                } else if errors.total() <= refinement.tolerance {
                    accepted = refinement.tolerance;
                }
                if errors.total() > accepted && repetitions < LARGEST_REPETITIONS {
                    let plan = refinement.plan(&base, &parts, &errors);
                    if plan.error <= BETTER * errors.total() {
                        repetitions += 1;
                        error_before = Some(errors.total());
                        outcome = Ok(Some(plan));
                        return Ok(Decision::Reject);
                    }
                }
                let decision = watch.decide(self, state)?;
                if matches!(decision, Decision::Shorten(_)) {
                    return Ok(decision);
                }
                repetitions = 0;
                steps_on_mesh += 1;
                progress(Progress::Time {
                    time: state.time,
                    state,
                    mesh: Some(self.problem.mesh()),
                });
                recorder.record(self, state)?;
                if decision == Decision::Pause {
                    return Ok(decision);
                }
                let is_time = steps_on_mesh == FIRST_STEPS_TO_COARSER
                    || steps_on_mesh % STEPS_TO_COARSER == 0;
                if is_time && count > base.cell_count() {
                    let plan = refinement.plan(&base, &parts, &errors);
                    let is_smaller = is_much_smaller(&plan.parts, &parts);
                    let is_accurate = plan.error <= refinement.tolerance.max(errors.total());
                    if is_smaller && is_accurate {
                        outcome = Ok(Some(plan));
                        return Ok(Decision::Pause);
                    }
                }
                Ok(Decision::Continue)
            };
            let mut problem = None;
            self.problem
                .continue_transient(&mut evolution, options, |state| {
                    decide(state).unwrap_or_else(|error| {
                        problem = Some(error);
                        Decision::Pause
                    })
                })
                .map_err(|error| self.failed_at(error, evolution.state()))?;
            if let Some(error) = problem {
                return Err(error);
            }
            let Some(plan) = outcome? else {
                continue;
            };
            let mut next = self.with_parts(&plan.parts)?;
            if evolution.report.steps == 0 {
                // The initial values are known better than their values on the old mesh.
                let state = next.initial_state()?;
                evolution.replace(|_| vec![state]);
            } else {
                let mut outcome = Ok(());
                evolution.replace(|states| {
                    let mut states = next.transfer(&self.problem, states, &plan.parts, &parts);
                    // The balance of what streams leave behind is exact on the new mesh.
                    outcome = states
                        .iter_mut()
                        .try_for_each(|state| begin_streams(&next.problem, &next.streams, state));
                    states
                });
                outcome?;
                next.problem
                    .settle(&mut evolution, options)
                    .map_err(failed)?;
            }
            next.continue_results(self);
            let mut former = std::mem::replace(self, next);
            former.problem.forget_matrix();
            progress(Progress::Replaced(Box::new(former)));
            parts = plan.parts;
            steps_on_mesh = 0;
            meshes += 1;
        }
        let state = evolution.state().clone();
        recorder.finish(self, &state)?;
        self.write_plots("", &state)?;
        let report = Report {
            steps: evolution.report.steps,
            newton_iterations: evolution.report.newton_iterations,
            meshes,
            goal: None,
            fluctuation: None,
            cycles: None,
        };
        Ok((vec![Solution::new(state)], report))
    }
}
