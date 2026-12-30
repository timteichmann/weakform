//! Simulation models described by text files.
//!
//! A [`Simulation`] is created from the text of a model file. The format is
//! described in `docs/model-files.md`.

mod bolt;
mod coil;
mod contact;
mod core_loss;
mod couplings;
mod dissipation;
mod document;
mod electrolyte;
mod energy;
mod equation;
mod exterior;
mod far_field;
mod fatigue;
mod film;
mod formula;
mod functions;
mod gas;
mod gas_mesh;
mod gas_method;
mod geometry;
mod global;
mod graph;
mod inelastic;
mod inner;
mod inner_equation;
mod materials;
mod medium;
mod mixture;
mod moving_mesh;
mod needs;
mod optimization;
mod overlaps;
mod particles;
mod periodic;
mod phases;
mod physics;
mod plate;
mod plot;
mod porous;
mod port;
mod pulses;
mod radiation;
mod rays;
mod refinement;
mod release;
mod remeshing;
mod remote;
mod results;
mod rotation;
mod semiconductor;
mod setup;
mod shape;
mod shapes;
mod shell;
mod sizing;
mod species;
mod state;
mod stop;
mod streamlines;
mod streams;
mod suggestions;
mod time_scale;
mod waves;

use std::collections::{BTreeSet, HashMap};
use std::f64::consts::{FRAC_PI_2, TAU};
use std::path::{Path, PathBuf};
use std::sync::atomic::AtomicBool;
use std::sync::{Arc, Mutex, MutexGuard, PoisonError};

use weakform_fem::{
    Coordinates, CycleOptions, Decision, DomainId, EigenOptions, Error, Field, LinearSolver,
    Oscillation, Output, Problem, Region, SolveOptions, SolveReport, State, TransientOptions,
    write_vtu,
};

pub use couplings::Coupling;
use document::{Document, Section};
pub use document::{ModelError, split_comment, unquoted};
use formula::Names;
use gas_mesh::GasMesh;
pub use gas_mesh::known_names;
pub use geometry::{ImportedDrawing, Outline, read_drawing, read_outlines};
pub use graph::History;
use graph::{Graph, read_graphs};
pub use materials::MATERIAL_LIBRARY;
use materials::complete_materials;
use needs::inactive_couplings;
pub use needs::{InactiveCoupling, Need};
pub use optimization::{BestParameters, Optimization, read_optimization};
use overlaps::check_overlaps;
use physics::{Initial, StudyKind, TurbulenceStart, add_physics};
pub use plot::{
    Cut, Cutaway, DENSITIES, Display, NO_BOUNDARY, draw_mesh, mesh_scene, shared_mesh_scene,
};
use plot::{Plot, Quantities, read_plots};
pub use refinement::GoalStatus;
use refinement::{Convergence, Errors, Refinement, Target, read_goal, read_refinement};
pub use results::OscillatingResult;
use results::{Known, Quantity, read_results};
pub use setup::parameter_values;
use setup::{Check, ContactCheck, Setup, axis_names, check_name, read_parameters};
use stop::{Stop, Watch, read_stop};
use streams::{Stream, begin_streams, solve_with_streams};
use suggestions::FlowChoice;
pub use suggestions::Suggestion;
use weakform_mesh::Mesh;
pub use weakform_mesh::Meshes;
use weakform_render::{Curves, Picture};
use weakform_symbolic::Expr;

/// A model that is ready to be solved.
pub struct Simulation {
    problem: Problem,
    initial: Vec<Initial>,
    /// Initial values in single domains.
    starts: Vec<(Field, DomainId, Expr)>,
    solver: SolveOptions,
    kind: Kind,
    /// Whether a study in time begins with the stationary state for its start.
    starts_at_rest: bool,
    checks: Vec<Check>,
    /// When a study in time ends early.
    stop: Option<Stop>,
    flow_choice: Option<FlowChoice>,
    contacts: Vec<ContactCheck>,
    turbulence: Vec<TurbulenceStart>,
    /// How the mesh moves if a section says so.
    mesh_displacement: Option<Field>,
    /// Fields that follow from all others at the start of a study in time.
    following: Vec<Field>,
    /// Where the mesh moves, and how much larger its cells are than initially.
    mesh_volume: Option<(Vec<DomainId>, Expr)>,
    /// Whether a stationary solution can be approached step by step.
    can_approach: bool,
    has_path: bool,
    streams: Vec<Arc<Stream>>,
    outputs: Vec<Output>,
    results: Vec<Quantity>,
    plots: Vec<Plot>,
    quantities: Quantities,
    graphs: Vec<Graph>,
    /// Whether plots and graphs become files.
    writes_images: bool,
    output_file: Option<String>,
    output_interval: Option<f64>,
    table_file: Option<String>,
    refinement: Option<Refinement>,
    mesh_notes: Vec<String>,
    method_notes: Vec<String>,
    couplings: Vec<Coupling>,
    needs: Vec<Need>,
    /// How well the goal of the refinement is known after a solution.
    goal: Option<GoalReport>,
    /// See [`Report::fluctuation`].
    fluctuation: Option<f64>,
    source: Source,
    time_steps: Option<TimeSteps>,
}

/// The time steps that several solutions with slightly different parameters share.
///
/// Each of them only divides these steps further where it needs to. Its results then change
/// smoothly with the parameters, while other numbers of steps would let them jump.
#[derive(Clone, Default)]
pub struct TimeSteps(Arc<Mutex<Vec<f64>>>);

impl TimeSteps {
    fn lock(&self) -> MutexGuard<'_, Vec<f64>> {
        self.0.lock().unwrap_or_else(PoisonError::into_inner)
    }
}

/// What a simulation is made of, to create it again with another mesh.
#[derive(Clone)]
struct Source {
    text: String,
    directory: PathBuf,
    overrides: Vec<(String, f64)>,
    /// Tells the solver to stop.
    signal: Option<&'static AtomicBool>,
    meshes: Meshes,
}

/// What a simulation reports while it runs.
pub enum Progress<'a> {
    /// A time step ended.
    Time {
        time: f64,
        state: &'a State,
        /// The present mesh if it changes.
        mesh: Option<&'a Mesh>,
    },
    /// The mesh changed. The states since the last change belong to this simulation.
    Replaced(Box<Simulation>),
    /// A step towards a stationary solution ended.
    Step {
        number: usize,
        /// Largest relative change of a field.
        change: f64,
    },
    /// The model was solved on a mesh that may become finer now.
    Refinement {
        mesh: &'a Mesh,
        cells: usize,
        unknowns: usize,
        /// The estimated relative error of the goal, or of gradients without one. It is not
        /// known for a goal on the first meshes.
        error: Option<f64>,
        /// The value of the goal if it is a number.
        goal: Option<f64>,
    },
}

/// What is computed.
enum Kind {
    Stationary,
    Transient(TransientOptions),
    /// The same with cycles, of which most are skipped.
    Cycles(CycleOptions),
    /// Natural frequencies around the stationary state, by the squares of
    /// angular frequencies, for the given displacement.
    Modes(EigenOptions),
    /// Factors for the loads at which a structure buckles.
    Buckling(EigenOptions),
    /// Oscillations with an angular frequency.
    Harmonic(f64),
    /// The same around the stationary state.
    Around(f64),
}

impl Kind {
    fn study(&self) -> StudyKind {
        match *self {
            Kind::Stationary => StudyKind::Stationary,
            Kind::Transient(_) | Kind::Cycles(_) => StudyKind::Transient,
            Kind::Modes(_) => StudyKind::Modes,
            Kind::Buckling(_) => StudyKind::Buckling,
            Kind::Harmonic(frequency) | Kind::Around(frequency) => StudyKind::Harmonic(frequency),
        }
    }
}

/// A solution of a model.
pub struct Solution {
    /// The natural frequency in Hz if the solution is a mode of vibration. It is
    /// negative if the stationary state is unstable.
    pub frequency: Option<f64>,
    /// The factor for all loads at which the structure buckles in this shape.
    pub load_factor: Option<f64>,
    /// For oscillations, the state at a phase of zero.
    pub state: State,
    /// Oscillations with a given frequency.
    pub oscillation: Option<Oscillation>,
}

impl Solution {
    fn new(state: State) -> Self {
        Solution {
            frequency: None,
            load_factor: None,
            state,
            oscillation: None,
        }
    }

    /// The state at a phase of an oscillation, including the vibration of a mode.
    pub fn at_phase(&self, phase: f64) -> State {
        match &self.oscillation {
            Some(oscillation) => oscillation.at_phase(phase),
            None if self.is_mode() => self.state.scaled(phase.cos()),
            None => self.state.clone(),
        }
    }

    /// The state that the solution of a similar model can start from.
    pub fn start(&self) -> Option<&State> {
        match &self.oscillation {
            _ if self.is_mode() => None,
            Some(oscillation) => oscillation.base(),
            None => Some(&self.state),
        }
    }

    /// Whether it consists of oscillations.
    pub fn is_oscillating(&self) -> bool {
        self.oscillation.is_some() || self.is_mode()
    }

    /// Whether it is a shape of any size, and not a state of the model.
    pub fn is_mode(&self) -> bool {
        self.frequency.is_some() || self.load_factor.is_some()
    }

    /// The name and the value of what belongs to the shape of the mode with a number, such
    /// as `frequency_1`.
    pub fn mode_value(&self, number: usize) -> Option<(String, f64)> {
        let frequency = self
            .frequency
            .map(|value| (format!("frequency_{number}"), value));
        let factor = self.load_factor;
        frequency.or(factor.map(|value| (format!("load_factor_{number}"), value)))
    }

    /// States that represent the solution completely.
    fn states(&self) -> Vec<State> {
        match &self.oscillation {
            Some(oscillation) => [0.0, -FRAC_PI_2].map(|p| oscillation.at_phase(p)).to_vec(),
            None => vec![self.state.clone()],
        }
    }
}

fn failed(error: Error) -> ModelError {
    ModelError::general(error.to_string())
}

/// What happened during the solution.
#[derive(Clone, Copy, Debug, Default)]
pub struct Report {
    /// Time steps, or 0 for a stationary model.
    pub steps: usize,
    pub newton_iterations: usize,
    /// How many meshes a study in time used, or 0 if the mesh does not change.
    pub meshes: usize,
    /// How well the goal of a refinement is known.
    pub goal: Option<GoalReport>,
    /// How much a flow without a stationary state fluctuates around the solution, which is
    /// the mean. This compares to its size.
    pub fluctuation: Option<f64>,
    /// How many cycles were computed, and how many the solution has.
    pub cycles: Option<[usize; 2]>,
}

/// The accuracy of a result for which the mesh was refined.
#[derive(Clone, Copy, Debug)]
pub struct GoalReport {
    pub status: GoalStatus,
    /// The estimated relative error, if there were enough meshes.
    pub error: Option<f64>,
}

impl Simulation {
    /// Reads a model. Files it refers to are relative to `directory`.
    ///
    /// `overrides` replaces the values of parameters.
    pub fn new(
        text: &str,
        directory: &Path,
        overrides: &[(String, f64)],
    ) -> Result<Self, ModelError> {
        Self::with_meshes(text, directory, overrides, &Meshes::default())
    }

    /// Like [`Simulation::new`], but uses the mesh of the model before if it would be the same.
    pub fn with_meshes(
        text: &str,
        directory: &Path,
        overrides: &[(String, f64)],
        meshes: &Meshes,
    ) -> Result<Self, ModelError> {
        let source = Source {
            text: text.to_owned(),
            directory: directory.to_owned(),
            overrides: overrides.to_owned(),
            signal: None,
            meshes: meshes.clone(),
        };
        Simulation::create(source, None)
    }

    fn create(source: Source, refined: Option<Mesh>) -> Result<Self, ModelError> {
        let is_refined = refined.is_some();
        let mut document = Document::parse(&source.text)?;
        complete_materials(&mut document)?;
        let mut setup = Setup::new(
            &document,
            &source.overrides,
            (&source.directory, &source.meshes),
            refined,
        )?;
        if let Some(section) = document.section("mesh")
            && let Some(entry) = section.get("coefficient_degree")
        {
            setup
                .problem
                .set_coefficient_degree(entry.count(&setup.given)?);
        }
        let study = document.section("study");
        let (solver, mut kind) = read_study(study, &setup.given)?;
        let starts_at_rest = match study.and_then(|study| study.get("start")) {
            Some(entry) if !matches!(kind, Kind::Transient(_) | Kind::Cycles(_)) => {
                return Err(entry.error("\"end\" or \"period\" required"));
            }
            Some(entry) => match entry.value.as_str() {
                "initial" => false,
                "stationary" => true,
                _ => return Err(entry.error("Valid values: \"initial\", \"stationary\"")),
            },
            None => false,
        };
        if let Kind::Harmonic(frequency) = kind
            && setup.has_operating_point
        {
            kind = Kind::Around(frequency);
        }
        let initial = add_physics(&mut setup, kind.study())?;
        check_overlaps(&setup)?;
        if let Kind::Modes(options) | Kind::Buckling(options) = &mut kind {
            // Everything else, such as temperatures, stays as it is.
            options.fields = std::mem::take(&mut setup.vibrating);
        }
        if let Some(section) = document.section("fields") {
            for entry in section.all() {
                check_name(entry)?;
                let value = entry.formula(&setup.names)?;
                if setup
                    .names
                    .insert(entry.key.clone(), value.clone())
                    .is_some()
                {
                    return Err(entry.error("Duplicate name"));
                }
                setup.output(&entry.key, vec![value]);
            }
        }
        let results = read_results(&setup)?;
        let mut plots = read_plots(&setup)?;
        if matches!(kind, Kind::Modes(_) | Kind::Buckling(_)) {
            plots.iter_mut().for_each(Plot::without_amplitude);
        }
        let is_transient = matches!(kind, Kind::Transient(_) | Kind::Cycles(_));
        if matches!(kind, Kind::Cycles(_)) {
            check_cycles(&setup, &document)?;
        }
        let names: Vec<&str> = results.iter().map(|result| result.name.as_str()).collect();
        let graphs = read_graphs(&setup, &names, is_transient)?;
        let is_swept = document.section("sweep").is_some();
        let refinement = match document.section("refinement") {
            None => None,
            Some(section) => {
                let problem = &setup.problem;
                let mut fields = problem.fields().into_iter();
                if is_transient && fields.any(|field| problem.element(field).is_edge()) {
                    let message = "[refinement] not supported for 3D magnetic fields in time-dependent studies";
                    return Err(ModelError::new(section.line, message));
                }
                let has_modes = matches!(kind, Kind::Modes(_) | Kind::Buckling(_));
                let goal = read_goal(&setup, section, &names, has_modes)?;
                let refinement = read_refinement(&mut setup, section, goal, is_transient)?;
                Some(refinement)
            }
        };
        let needs = setup.needs();
        let mut simulation = Simulation {
            needs,
            initial,
            starts: std::mem::take(&mut setup.starts),
            solver,
            kind,
            starts_at_rest,
            checks: std::mem::take(&mut setup.checks),
            stop: read_stop(document.section("study"), &setup.given, &results)?,
            flow_choice: FlowChoice::read(&document, std::mem::take(&mut setup.substances)),
            contacts: std::mem::take(&mut setup.contacts),
            turbulence: std::mem::take(&mut setup.turbulence),
            mesh_displacement: setup.mesh_displacement,
            following: std::mem::take(&mut setup.following),
            mesh_volume: setup.mesh_volume.take(),
            can_approach: setup.can_approach,
            has_path: setup.has_path,
            streams: std::mem::take(&mut setup.streams),
            results,
            plots,
            quantities: Quantities::new(&setup),
            graphs,
            writes_images: true,
            output_file: None,
            output_interval: None,
            table_file: None,
            outputs: std::mem::take(&mut setup.outputs),
            problem: setup.problem,
            refinement,
            mesh_notes: setup.mesh_notes,
            method_notes: setup.method_notes,
            couplings: setup.couplings,
            goal: None,
            fluctuation: None,
            source,
            time_steps: None,
        };
        if let Some(signal) = simulation.source.signal {
            simulation.stop_with(signal);
        }
        if let Some(section) = document.section("output") {
            simulation.read_output(section, &setup.given, is_swept)?;
        }
        // The caller varies the parameters, see `read_sweep` and `read_optimization`.
        let varying = ["sweep", "optimization"].map(|name| document.section(name));
        let below = document.subsections("optimization");
        for section in varying.into_iter().flatten().chain(below) {
            section.all().for_each(drop);
        }
        // The entries for the mesh are not needed again.
        if !is_refined {
            document.check_unused()?;
        }
        Ok(simulation)
    }

    fn read_output(
        &mut self,
        section: &Section,
        names: &Names,
        is_swept: bool,
    ) -> Result<(), ModelError> {
        if let Some(entry) = section.get("file") {
            if !entry.value.ends_with(".vtu") {
                return Err(entry.error("File extension .vtu required"));
            }
            self.output_file = Some(entry.value.clone());
        }
        if let Some(entry) = section.get("interval") {
            if !self.is_transient() || self.output_file.is_none() {
                return Err(entry.error("Study with \"end\" and output \"file\" required"));
            }
            self.output_interval = Some(entry.positive(names)?);
        }
        if let Some(entry) = section.get("table") {
            if !self.is_transient() && !is_swept {
                return Err(entry.error("Study with \"end\" or [sweep] required"));
            }
            if entry.value.is_empty() {
                return Err(entry.error("File name missing"));
            }
            self.table_file = Some(entry.value.clone());
        }
        Ok(())
    }

    /// The same model with other results, plots or graphs, for the states of this one.
    ///
    /// It does not write files.
    pub fn with_text(&self, text: &str) -> Result<Self, ModelError> {
        let source = Source {
            text: text.to_owned(),
            ..self.source.clone()
        };
        let mut other = Simulation::create(source, Some(self.problem.mesh().clone()))?;
        other.write_no_files();
        if other.problem.dof_count() != self.problem.dof_count() {
            return Err(ModelError::general("Solution outdated"));
        }
        Ok(other)
    }

    /// Continues results that depend on all times before, from an earlier mesh.
    pub fn continue_results(&mut self, before: &Simulation) {
        for (new, old) in self.results.iter_mut().zip(&before.results) {
            new.remember(old);
        }
    }

    /// Names of the coordinates.
    pub fn axes(&self) -> &'static [&'static str] {
        axis_names(self.problem().coordinates() == Coordinates::Axisymmetric)
    }

    /// The equations of the model.
    pub fn problem(&self) -> &Problem {
        &self.problem
    }

    /// Reasons for the sizes of cells that were chosen automatically.
    pub fn mesh_notes(&self) -> &[String] {
        &self.mesh_notes
    }

    /// The kinds of equations that were chosen automatically, with reasons.
    pub fn method_notes(&self) -> &[String] {
        &self.method_notes
    }

    /// Which physics depend on each other.
    pub fn couplings(&self) -> &[Coupling] {
        &self.couplings
    }

    /// Which properties of materials the physics need or could use.
    pub fn needs(&self) -> &[Need] {
        &self.needs
    }

    /// Physics at the same place that a missing property keeps apart.
    pub fn inactive_couplings(&self) -> Vec<InactiveCoupling> {
        inactive_couplings(&self.needs, &self.couplings)
    }

    /// Evaluates the results of an oscillating solution.
    pub fn oscillating_results(
        &self,
        oscillation: &Oscillation,
    ) -> Result<Vec<(String, OscillatingResult)>, ModelError> {
        let results = self.results.iter();
        results
            .map(|result| {
                let value = result.evaluate_oscillation(&self.problem, oscillation)?;
                Ok((result.name.clone(), value))
            })
            .collect()
    }

    /// Reasons why a solution may be inaccurate.
    pub fn warnings(&self, state: &State) -> Result<Vec<String>, ModelError> {
        let mut warnings = Vec::new();
        match self.goal.map(|goal| goal.status) {
            Some(GoalStatus::Singular) => warnings.push(
                "Goal without limit for finer meshes; singular value, e.g. stress at a sharp corner"
                    .to_owned(),
            ),
            Some(GoalStatus::Limited) => warnings.push(
                "Accuracy of goal not reached; larger \"cells\" or \"steps\" in [refinement] required"
                    .to_owned(),
            ),
            Some(GoalStatus::Reached) | None => {}
        }
        if let Some(fluctuation) = self.fluctuation {
            warnings.push(format!(
                "No steady state: solution fluctuates by up to {:.0} %, mean values shown; \"end\" in [study] required for changes in time",
                100.0 * fluctuation
            ));
        }
        for field in self.problem.fields() {
            if self.problem.field_name(field) == "flow_velocity"
                && let blockages = self.problem.blockages(field)
                && let Some(place) = blockages.first()
            {
                let place = place[..self.problem.dimension()].iter();
                let place: Vec<String> = place.map(|value| format!("{value:.3e}")).collect();
                warnings.push(format!(
                    "Flow blocked at {} of the mesh, e.g. ({}); more cells across gap required",
                    match blockages.len() {
                        1 => "1 place".to_owned(),
                        count => format!("{count} places"),
                    },
                    place.join(", ")
                ));
            }
        }
        for check in &self.checks {
            if self.exceeds(check, state)? {
                warnings.push(check.message.clone());
            }
        }
        for contact in &self.contacts {
            if self.is_contact_coarse(state, contact)? {
                warnings.push(format!(
                    "Contact zone of [{}] covers few cells, pressure inaccurate; finer mesh there or \"goal\" in [refinement] required",
                    contact.name
                ));
            }
        }
        Ok(warnings)
    }

    fn exceeds(&self, check: &Check, state: &State) -> Result<bool, ModelError> {
        let values = self
            .problem
            .nodal_average(state, check.region, &check.value);
        let values = values.map_err(failed)?;
        Ok(values.into_iter().fold(0.0, f64::max) > check.limit)
    }

    /// Whether the pressure acts on a small part of a contact with few cells.
    fn is_contact_coarse(&self, state: &State, contact: &ContactCheck) -> Result<bool, ModelError> {
        /// The pressure where bodies touch, relative to the largest one.
        const LOADED: f64 = 0.05;
        /// Four cells next to each other have this many vertices and midpoints.
        const LEAST: usize = 9;
        let mut pressures = Vec::new();
        for (region, pressure) in &contact.pressure {
            let values = self.problem.nodal_average(state, *region, pressure);
            let values = values.map_err(|error| ModelError::general(error.to_string()))?;
            pressures.extend(values.into_iter().filter(|value| value.is_finite()));
        }
        let largest = pressures.iter().copied().fold(0.0, f64::max);
        let loaded = pressures.iter().filter(|p| **p > LOADED * largest).count();
        let least = match self.problem.dimension() {
            1 => return Ok(false),
            2 => LEAST,
            _ => LEAST * LEAST / 2,
        };
        // Where bodies touch everywhere, the zone does not depend on the mesh.
        Ok(largest > 0.0 && loaded < least && 2 * loaded < pressures.len())
    }

    fn is_transient(&self) -> bool {
        matches!(self.kind, Kind::Transient(_))
    }

    /// Uses the time steps of similar solutions, unless the mesh changes in time.
    pub fn share_time_steps(&mut self, steps: &TimeSteps) {
        self.time_steps = Some(steps.clone());
    }

    /// Solves the model without writing any files.
    pub fn write_no_files(&mut self) {
        self.output_file = None;
        self.output_interval = None;
        self.table_file = None;
        self.writes_images = false;
    }

    /// Adds a text to the names of all files that are written, before the ending.
    ///
    /// Files that are meant for all solutions of a sweep keep their names.
    pub fn add_to_file_names(&mut self, text: &str) {
        let is_transient = self.is_transient();
        let table = self.table_file.as_mut().filter(|_| is_transient);
        let files = self.output_file.as_mut().into_iter().chain(table);
        let plots = self.plots.iter_mut().map(|plot| &mut plot.file);
        let graphs = self.graphs.iter_mut();
        let graphs = graphs.filter(|graph| is_transient || !graph.is_history());
        let graphs = graphs.map(|graph| &mut graph.file);
        for name in files.chain(plots).chain(graphs) {
            let position = name.rfind('.').unwrap_or(name.len());
            name.insert_str(position, text);
        }
    }

    /// Solves the model and writes the files it asks for to the working directory.
    ///
    /// `start` is a state of a similar model that is close to the solution, for
    /// models that do not depend on time. Where the model asks for it, the mesh is
    /// refined, so [`Simulation::problem`] changes. `progress` is called after every
    /// step and before every refinement.
    pub fn run(
        &mut self,
        start: Option<&State>,
        mut progress: impl FnMut(Progress),
    ) -> Result<(Vec<Solution>, Report), ModelError> {
        if let Kind::Transient(options) = &self.kind {
            let options = *options;
            if let Some(refinement) = self.refinement.clone() {
                return self.run_with_changing_mesh(&refinement, &options, &mut progress);
            }
            return self.run_transient(&options, |state| {
                progress(Progress::Time {
                    time: state.time,
                    state,
                    mesh: None,
                });
            });
        }
        if let Kind::Cycles(options) = &self.kind {
            return self.run_cycles(options, |state| {
                progress(Progress::Time {
                    time: state.time,
                    state,
                    mesh: None,
                });
            });
        }
        let mut start = start.cloned();
        let mut steps = 0;
        let mut newton_iterations = 0;
        let mut convergence = Convergence::default();
        let mut goal_report = None;
        // The solution on the mesh before, on the present one.
        let mut before: Vec<State> = Vec::new();
        let solutions = loop {
            let mut show = |number, change| progress(Progress::Step { number, change });
            let (solutions, report) = self.solve(start.as_ref(), &mut show)?;
            newton_iterations += report.newton_iterations;
            self.fluctuation = report.fluctuation;
            let Some(refinement) = &self.refinement else {
                break solutions;
            };
            let states: Vec<Vec<State>> = solutions.iter().map(Solution::states).collect();
            let mut errors = refinement
                .estimate(&self.problem, &states)
                .map_err(failed)?;
            let mut error = Some(errors.total());
            let mut goal = None;
            let mut is_done = false;
            let mut excess = None;
            if let Some((target, accuracy)) = &refinement.goal {
                if let Some(weighted) = self.weigh_errors(refinement, target, &solutions)? {
                    errors = weighted;
                }
                if let Target::Field(regions, expr) = &**target {
                    let field = (regions.as_slice(), expr);
                    // Phases of an oscillation count together.
                    let states = states.first().map_or(&[][..], Vec::as_slice);
                    let change = refinement::field_change(&self.problem, field, states, &before);
                    // Without weights, squares belong to the errors of gradients.
                    let indicator = match errors.is_weighted() {
                        true => errors.squares.iter().sum(),
                        false => errors.total(),
                    };
                    convergence.add_change(change.map_err(failed)?, indicator);
                } else {
                    let value = self.value_of(target, &solutions)?;
                    goal = Some(value);
                    convergence.add(value, errors.squares.iter().sum());
                }
                error = convergence.error();
                let status = if error.is_some_and(|error| error <= *accuracy) {
                    GoalStatus::Reached
                } else if convergence.is_singular() {
                    GoalStatus::Singular
                } else {
                    GoalStatus::Limited
                };
                excess = error.map(|error| error / accuracy);
                is_done = status != GoalStatus::Limited;
                goal_report = Some(GoalReport { status, error });
            }
            progress(Progress::Refinement {
                mesh: self.problem.mesh(),
                cells: self.problem.mesh().cell_count(),
                unknowns: self.problem.dof_count(),
                error,
                goal,
            });
            steps += 1;
            if is_done || steps > refinement.steps {
                break solutions;
            }
            let (mesh, parts) = if refinement.makes_meshes(self.problem.mesh()) {
                let mesh = refinement.adapted(&self.problem, &states, &errors, excess);
                (mesh.map_err(failed)?, None)
            } else {
                let cells = refinement.cells(&errors);
                let parts = cells.map(|cells| self.problem.mesh().refined(&cells));
                (parts.as_ref().map(|parts| parts.mesh.clone()), parts)
            };
            let Some(mesh) = mesh else {
                break solutions;
            };
            let mut next = Simulation::create(self.source.clone(), Some(mesh))?;
            next.take_file_names(self);
            let transfer = |state: &State| match &parts {
                Some(parts) => next.problem.transfer(&self.problem, state, parts),
                None => next.problem.transfer_from(&self.problem, state),
            };
            let is_field = refinement.goal.is_some() && !refinement.has_result();
            let is_start = matches!(self.kind, Kind::Stationary) && solutions.len() == 1;
            before.clear();
            if is_field || is_start {
                before.extend(states[0].iter().map(transfer));
            }
            start = before.first().filter(|_| is_start).cloned();
            next.mesh_notes = std::mem::take(&mut self.mesh_notes);
            *self = next;
        };
        self.goal = goal_report;
        self.write_solutions(&solutions)?;
        let report = Report {
            steps: 0,
            meshes: 0,
            newton_iterations,
            goal: goal_report,
            fluctuation: self.fluctuation,
            cycles: None,
        };
        Ok((solutions, report))
    }

    /// Expected contributions of the cells to the error of a result, if they are available.
    fn weigh_errors(
        &self,
        refinement: &Refinement,
        target: &Target,
        solutions: &[Solution],
    ) -> Result<Option<Errors>, ModelError> {
        let (Kind::Stationary, [solution]) = (&self.kind, solutions) else {
            return Ok(None);
        };
        let goal = match target {
            Target::Result(name) => {
                let result = self.results.iter().find(|result| result.name == *name);
                result.map(|result| result.goals(&self.problem, &solution.state))
            }
            Target::Quantity(quantity) => Some(quantity.goals(&self.problem, &solution.state)),
            Target::Field(regions, expr) => {
                let goal = refinement::field_goal(&self.problem, (regions, expr), &solution.state);
                Some(goal.map(|goal| Some(vec![(1.0, goal)])).map_err(failed))
            }
        };
        let Some(goals) = goal.transpose()?.flatten() else {
            return Ok(None);
        };
        refinement
            .estimate_goal(&self.problem, &solution.state, &goals)
            .map_err(failed)
    }

    /// The value of a goal that is a number.
    fn value_of(&self, target: &Target, solutions: &[Solution]) -> Result<f64, ModelError> {
        let value = match (target, solutions) {
            (Target::Result(name), _) => {
                let results = plain_results(self, solutions)?;
                let value = results.into_iter().find(|(other, _)| other == name);
                value.map(|(_, value)| value)
            }
            (Target::Quantity(quantity), [first, ..]) => Some(match &first.oscillation {
                Some(oscillation) => quantity
                    .evaluate_oscillation(&self.problem, oscillation)?
                    .plain(oscillation),
                None => quantity.evaluate(&self.problem, &first.state)?,
            }),
            _ => None,
        };
        value.ok_or_else(|| ModelError::general("Goal not available"))
    }

    /// Writes the same files as another simulation of the same model.
    fn take_file_names(&mut self, other: &Simulation) {
        self.writes_images = other.writes_images;
        self.output_file.clone_from(&other.output_file);
        self.output_interval = other.output_interval;
        self.table_file.clone_from(&other.table_file);
        self.plots.truncate(other.plots.len());
        for (new, old) in self.plots.iter_mut().zip(&other.plots) {
            new.file.clone_from(&old.file);
        }
        self.graphs.truncate(other.graphs.len());
        for (new, old) in self.graphs.iter_mut().zip(&other.graphs) {
            new.file.clone_from(&old.file);
        }
    }

    /// Writes the table and the graphs of the results of a sweep.
    ///
    /// This may be any of its simulations. Studies in time have such files of their own.
    pub fn write_sweep(&self, parameter: &str, history: &History) -> Result<(), ModelError> {
        if self.is_transient() {
            return Ok(());
        }
        self.write_history(parameter, history)
    }

    fn write_history(&self, axis: &str, history: &History) -> Result<(), ModelError> {
        if let Some(path) = &self.table_file {
            let table = history.table(axis);
            write_file(path, |writer| writer.write_all(table.as_bytes()))?;
        }
        for graph in self.graphs.iter().filter(|_| self.writes_images) {
            if let Some(curves) = graph.history(history, axis) {
                let image = curves.draw();
                write_file(&graph.file, |writer| {
                    weakform_render::write_png(writer, &image)
                })?;
            }
        }
        Ok(())
    }

    /// The state that the solution starts from without anything better.
    fn initial_state(&self) -> Result<State, ModelError> {
        let mut state = self.problem.zero_state();
        for (field, component, value) in &self.initial {
            self.problem
                .interpolate(&mut state, *field, *component, value)
                .map_err(failed)?;
        }
        for (field, domain, value) in &self.starts {
            self.problem
                .interpolate_in(*domain, &mut state, *field, 0, value)
                .map_err(failed)?;
        }
        for turbulence in &self.turbulence {
            turbulence.set_distances(&self.problem, &mut state);
            turbulence
                .initialize(&self.problem, &mut state)
                .map_err(failed)?;
        }
        Ok(state)
    }

    /// Moves the mesh to its prescribed boundaries, before the first step.
    ///
    /// All other equations change suddenly along with the mesh, so that such a step would
    /// not get shorter by shortening the time that it takes.
    fn move_mesh(&self, problem: &Problem, state: &mut State) {
        if let Some(field) = self.mesh_displacement {
            let mut moved = state.clone();
            // Where the shape depends on the solution, it is still unknown.
            let only = problem.restricted_to(field);
            if only.solve(&mut moved, &self.solver).is_ok() {
                *state = moved;
            }
        }
    }

    /// Why no solution was found after a state.
    fn failed_at(&self, error: Error, state: &State) -> ModelError {
        /// Cells with a smaller share of their initial volume are probably the reason.
        const SQUEEZED: f64 = 0.1;
        let Some((domains, volume)) = &self.mesh_volume else {
            return failed(error);
        };
        if !error.is_failed_search() && !matches!(error, Error::StepTooSmall { .. }) {
            return failed(error);
        }
        let mesh = self.problem.mesh();
        let mut smallest: Option<(f64, usize, DomainId)> = None;
        for &domain in domains {
            let region = Region::Domain(domain);
            let Ok(values) = self.problem.nodal_average(state, region, volume) else {
                continue;
            };
            let vertices: BTreeSet<usize> = (0..mesh.cell_count())
                .filter(|&cell| mesh.cell_domain(cell) == domain)
                .flat_map(|cell| mesh.cell_vertices(cell).iter().copied())
                .collect();
            for vertex in vertices {
                // Without a value, cells are turned over.
                let share = if values[vertex].is_nan() {
                    0.0
                } else {
                    values[vertex]
                };
                if share < smallest.map_or(SQUEEZED, |(least, ..)| least) {
                    smallest = Some((share, vertex, domain));
                }
            }
        }
        let Some((share, vertex, domain)) = smallest else {
            return failed(error);
        };
        let point = mesh.vertices()[vertex];
        let place: Vec<String> = point[..mesh.axes()]
            .iter()
            .map(|x| format!("{x:.3e}"))
            .collect();
        ModelError::general(format!(
            "Moving mesh in \"{}\" squeezed to {:.0} % at ({}); limit the movement or leave a larger gap",
            mesh.domain_names()[domain.0],
            100.0 * share,
            place.join(", ")
        ))
    }

    /// Solves a model that does not depend on time.
    fn solve(
        &self,
        start: Option<&State>,
        progress: &mut dyn FnMut(usize, f64),
    ) -> Result<(Vec<Solution>, Report), ModelError> {
        if let Kind::Harmonic(frequency) = self.kind {
            let oscillation = self.problem.solve_harmonic(frequency).map_err(failed)?;
            let solution = Solution {
                state: oscillation.at_phase(0.0),
                frequency: None,
                load_factor: None,
                oscillation: Some(oscillation),
            };
            return Ok((vec![solution], Report::default()));
        }
        // The equations of the state that has to be found first.
        let at_rest = match self.kind {
            Kind::Around(_) => Some(self.problem.operating_point().map_err(failed)?),
            _ => None,
        };
        let problem = at_rest.as_ref().unwrap_or(&self.problem);
        let start = start.filter(|start| self.problem.fits(start));
        let is_new = start.is_none();
        let mut state = match start {
            None => {
                let mut state = self.initial_state()?;
                self.move_mesh(problem, &mut state);
                state
            }
            Some(start) => {
                let mut state = start.clone();
                for turbulence in &self.turbulence {
                    turbulence.set_distances(&self.problem, &mut state);
                }
                state
            }
        };
        let report = self.solve_at_rest(problem, &mut state, is_new, progress)?;
        if let Kind::Around(frequency) = self.kind {
            let oscillation = self.problem.solve_harmonic_around(&state, frequency);
            let oscillation = oscillation.map_err(failed)?;
            let solution = Solution {
                state: oscillation.at_phase(0.0),
                frequency: None,
                load_factor: None,
                oscillation: Some(oscillation),
            };
            return Ok((vec![solution], report));
        }
        if let Kind::Buckling(options) = &self.kind {
            let modes = self.problem.solve_eigen(&state, options).map_err(failed)?;
            if modes.is_empty() {
                let message = "No load factor > 0; the loads cause no compression";
                return Err(ModelError::general(message));
            }
            let solutions = modes.into_iter().map(|mode| Solution {
                load_factor: Some(mode.eigenvalue),
                ..Solution::new(mode.state)
            });
            return Ok((solutions.collect(), report));
        }
        let Kind::Modes(options) = &self.kind else {
            return Ok((vec![Solution::new(state)], report));
        };
        let modes = self.problem.solve_eigen(&state, options).map_err(failed)?;
        let frequency = |square: f64| square.signum() * square.abs().sqrt() / TAU;
        let solutions = modes.into_iter().map(|mode| Solution {
            frequency: Some(frequency(mode.eigenvalue)),
            ..Solution::new(mode.state)
        });
        Ok((solutions.collect(), report))
    }

    /// Finds the stationary state together with streams of particles and light.
    fn solve_at_rest(
        &self,
        problem: &Problem,
        state: &mut State,
        is_new: bool,
        progress: &mut dyn FnMut(usize, f64),
    ) -> Result<Report, ModelError> {
        if self.streams.is_empty() {
            return self.solve_stages(problem, state, is_new, progress);
        }
        let mut report = Report::default();
        solve_with_streams(problem, &self.streams, state, |state, is_first| {
            let is_new = is_new && is_first;
            let own = self.solve_stages(problem, state, is_new, progress)?;
            report.newton_iterations += own.newton_iterations;
            report.fluctuation = own.fluctuation;
            Ok(())
        })?;
        Ok(report)
    }

    /// Finds the stationary state of the equations. `is_new` is whether the state consists of initial values.
    fn solve_stages(
        &self,
        problem: &Problem,
        state: &mut State,
        is_new: bool,
        progress: &mut dyn FnMut(usize, f64),
    ) -> Result<Report, ModelError> {
        if problem.term_count() == 0 {
            // Everything vanishes at rest, such as sound.
            return Ok(Report::default());
        }
        let mut newton_iterations = 0;
        let mut fluctuation: Option<f64> = None;
        let stages = problem.stages();
        let all = stages.is_empty().then_some(problem);
        for stage in stages.iter().chain(all) {
            let report = self.solve_stage(stage, state, is_new, progress);
            let report = report.map_err(|error| self.failed_at(error, state))?;
            newton_iterations += report.newton_iterations;
            let own = report
                .fluctuation
                .map(|own| own.max(fluctuation.unwrap_or(0.0)));
            fluctuation = own.or(fluctuation);
        }
        Ok(Report {
            steps: 0,
            meshes: 0,
            newton_iterations,
            goal: None,
            fluctuation,
            cycles: None,
        })
    }

    /// Solves equations that depend on each other. `is_new` is whether the state consists of
    /// initial values.
    fn solve_stage(
        &self,
        stage: &Problem,
        state: &mut State,
        is_new: bool,
        progress: &mut dyn FnMut(usize, f64),
    ) -> Result<SolveReport, Error> {
        // Turbulence is always far from its initial values.
        let has_turbulence = self.turbulence.iter().any(|start| {
            let mut unknowns = start.turbulence.unknowns();
            unknowns.any(|field| stage.is_solved(field))
        });
        if is_new && has_turbulence && self.can_approach {
            return stage.solve_gradually(state, &self.solver, progress);
        }
        if is_new && self.has_path {
            return stage.solve_along_path(state, &self.solver, progress);
        }
        let options = SolveOptions {
            patience: (self.can_approach || self.has_path).then_some(3),
            ..self.solver
        };
        let first = state.clone();
        match stage.solve(state, &options) {
            Err(error) if self.has_path && error.is_failed_search() => {
                *state = self.initial_state().map_err(|_| error)?;
                stage.solve_along_path(state, &self.solver, progress)
            }
            Err(error)
                if self.can_approach
                    && (error.is_failed_search() || matches!(error, Error::Memory { .. })) =>
            {
                *state = first;
                stage.solve_gradually(state, &self.solver, progress)
            }
            report => report,
        }
    }

    /// The state at the start of a study in time.
    fn first_state(&self) -> Result<State, ModelError> {
        let mut state = self.initial_state()?;
        if self.starts_at_rest {
            self.move_mesh(&self.problem, &mut state);
            self.solve_at_rest(&self.problem, &mut state, true, &mut |_, _| ())?;
        } else {
            begin_streams(&self.problem, &self.streams, &mut state)?;
        }
        for &field in &self.following {
            let only = self.problem.restricted_to(field);
            only.solve(&mut state, &self.solver).map_err(failed)?;
        }
        Ok(state)
    }

    fn run_cycles(
        &self,
        options: &CycleOptions,
        mut progress: impl FnMut(&State),
    ) -> Result<(Vec<Solution>, Report), ModelError> {
        let mut state = self.first_state()?;
        let mut recorder = Recorder::new(self);
        let mut problem_with_files = None;
        let outcome = self.problem.solve_cycles(&mut state, options, |state| {
            progress(state);
            if problem_with_files.is_none() {
                problem_with_files = recorder.record(self, state).err();
            }
        });
        if let Some(error) = problem_with_files {
            return Err(error);
        }
        let report = outcome.map_err(|error| match (&error, options.end) {
            (Error::Singular | Error::NotConverged { .. }, None) => ModelError::general(format!(
                "No cycle found that repeats itself ({error}); \"end\" follows the changes in time"
            )),
            _ => self.failed_at(error, &state),
        })?;
        recorder.finish(self, &state)?;
        self.write_plots("", &state)?;
        let report = Report {
            steps: report.steps,
            newton_iterations: report.newton_iterations,
            cycles: Some([report.computed, report.cycles]),
            ..Report::default()
        };
        Ok((vec![Solution::new(state)], report))
    }

    fn run_transient(
        &self,
        options: &TransientOptions,
        mut progress: impl FnMut(&State),
    ) -> Result<(Vec<Solution>, Report), ModelError> {
        let state = self.first_state()?;
        let mut recorder = Recorder::new(self);
        recorder.record(self, &state)?;
        let mut problem_with_files = None;
        let mut watch = Watch::new(self, &state)?;
        let mut evolution = self.problem.evolution(state, options);
        if let Some(steps) = &self.time_steps {
            evolution.follow(steps.lock().clone());
        }
        self.problem
            .continue_transient(&mut evolution, options, |state| {
                let decision = watch.decide(self, state).unwrap_or_else(|error| {
                    problem_with_files.get_or_insert(error);
                    Decision::Pause
                });
                if matches!(decision, Decision::Shorten(_)) {
                    return decision;
                }
                progress(state);
                if problem_with_files.is_none() {
                    problem_with_files = recorder.record(self, state).err();
                }
                decision
            })
            .map_err(|error| self.failed_at(error, evolution.state()))?;
        if let Some(steps) = &self.time_steps {
            *steps.lock() = evolution.times().to_vec();
        }
        let (state, report) = (evolution.state().clone(), evolution.report);
        if let Some(error) = problem_with_files {
            return Err(error);
        }
        recorder.finish(self, &state)?;
        self.write_plots("", &state)?;
        let report = Report {
            steps: report.steps,
            meshes: 0,
            newton_iterations: report.newton_iterations,
            goal: None,
            fluctuation: None,
            cycles: None,
        };
        Ok((vec![Solution::new(state)], report))
    }

    /// Writes the files for solutions that do not depend on time.
    fn write_solutions(&self, solutions: &[Solution]) -> Result<(), ModelError> {
        for (index, solution) in solutions.iter().enumerate() {
            let suffix = if solution.is_mode() {
                format!("_{}", index + 1)
            } else {
                String::new()
            };
            if let Some(path) = &self.output_file {
                let stem = path.strip_suffix(".vtu").unwrap_or(path);
                if let Some(oscillation) = &solution.oscillation {
                    if let Some(base) = oscillation.base() {
                        self.write_fields(&format!("{stem}_operating_point.vtu"), base)?;
                    }
                    for (part, phase) in [("real", 0.0), ("imaginary", -FRAC_PI_2)] {
                        let state = oscillation.at_phase(phase);
                        self.write_fields(&format!("{stem}_{part}.vtu"), &state)?;
                    }
                } else {
                    self.write_fields(&format!("{stem}{suffix}.vtu"), &solution.state)?;
                }
            }
            self.write_plots(&suffix, &solution.state)?;
        }
        Ok(())
    }

    /// The quantities in the section `[results]`, by name.
    pub fn results(&self, state: &State) -> Result<Vec<(String, f64)>, ModelError> {
        let mut known = Known::default();
        self.results
            .iter()
            .map(|quantity| {
                let value = quantity.evaluate_with(&self.problem, state, &mut known)?;
                Ok((quantity.name.clone(), value))
            })
            .collect()
    }

    /// Plots and graphs along lines that the model asks for.
    pub fn pictures(&self, state: &State) -> Result<Vec<Picture>, ModelError> {
        let plots = self.plots.iter().map(|plot| {
            let picture = plot.picture(&self.problem, state);
            picture.map_err(|error| ModelError::general(format!("{}: {error}", plot.file)))
        });
        let lines = self.graphs.iter().filter_map(|graph| {
            let curves = graph.line(&self.problem, state).map_err(failed);
            curves.map(|curves| curves.map(Picture::Curves)).transpose()
        });
        plots.chain(lines).collect()
    }

    /// Graphs of results over time or over a parameter that the model asks for.
    pub fn history_pictures(&self, history: &History, axis: &str) -> Vec<Curves> {
        let graphs = self.graphs.iter();
        graphs
            .filter_map(|graph| graph.history(history, axis))
            .collect()
    }

    /// Names of quantities that [`Simulation::picture_of`] can show, the most important
    /// one first.
    pub fn quantities(&self) -> Vec<String> {
        self.quantities.names()
    }

    /// Whether solids move, which pictures can exaggerate.
    pub fn can_deform(&self) -> bool {
        self.quantities.can_deform(&self.problem)
    }

    /// Whether everything moves with the solids, so that the deformed shape is of interest
    /// for all quantities.
    pub fn moves_everywhere(&self) -> bool {
        self.quantities.moves_everywhere(&self.problem)
    }

    /// The boundaries of the quantities that are only known there.
    pub fn quantity_places(&self) -> HashMap<String, Vec<String>> {
        let names = self.problem.mesh().boundary_names();
        let places = self.quantities.places();
        let places = places.map(|(name, boundaries)| {
            let boundaries = boundaries.iter().map(|b| names[b.0].clone());
            (name.clone(), boundaries.collect())
        });
        places.collect()
    }

    /// Shows a quantity where it exists, on the deformed shape if requested.
    pub fn picture_of(&self, display: Display<'_>, state: &State) -> Result<Picture, ModelError> {
        self.picture_at(display, state, state)
    }

    /// The same for one of several states that belong together, such as the moments of an
    /// oscillation. What is chosen automatically suits the typical one.
    pub fn picture_at(
        &self,
        display: Display<'_>,
        typical: &State,
        state: &State,
    ) -> Result<Picture, ModelError> {
        let name = display.name;
        let mut plot = self
            .quantities
            .plot(display, &self.problem, typical)
            .map_err(failed)?
            .ok_or_else(|| ModelError::general(format!("Unknown quantity \"{name}\"")))?;
        if matches!(self.kind, Kind::Modes(_) | Kind::Buckling(_)) {
            plot.without_amplitude();
        }
        plot.fix_factor(&self.problem, typical).map_err(failed)?;
        plot.picture(&self.problem, state).map_err(failed)
    }

    /// Lets another thread end the solution early, which then fails.
    pub fn stop_with(&mut self, signal: &'static AtomicBool) {
        self.source.signal = Some(signal);
        self.solver.signal = Some(signal);
        if let Kind::Transient(options) = &mut self.kind {
            options.nonlinear.signal = Some(signal);
        }
    }

    /// Draws all plots. `suffix` becomes part of the names of the files.
    fn write_plots(&self, suffix: &str, state: &State) -> Result<(), ModelError> {
        if !self.writes_images {
            return Ok(());
        }
        for plot in &self.plots {
            let picture = plot.picture(&self.problem, state);
            let image = picture
                .map_err(|error| ModelError::general(format!("{}: {error}", plot.file)))?
                .draw();
            let stem = plot.file.strip_suffix(".png").unwrap_or(&plot.file);
            write_file(&format!("{stem}{suffix}.png"), |writer| {
                weakform_render::write_png(writer, &image)
            })?;
        }
        self.write_lines(suffix, state)
    }

    /// Draws the graphs along lines.
    fn write_lines(&self, suffix: &str, state: &State) -> Result<(), ModelError> {
        for graph in &self.graphs {
            let curves = graph.line(&self.problem, state).map_err(failed)?;
            if let Some(curves) = curves {
                let image = curves.draw();
                let stem = graph.file.strip_suffix(".png").unwrap_or(&graph.file);
                write_file(&format!("{stem}{suffix}.png"), |writer| {
                    weakform_render::write_png(writer, &image)
                })?;
            }
        }
        Ok(())
    }

    fn write_fields(&self, path: &str, state: &State) -> Result<(), ModelError> {
        let write = |path: &str, domains: Option<&[DomainId]>| {
            write_file(path, |writer| {
                write_vtu(writer, (&self.problem, domains), state, &self.outputs)
            })
        };
        let mesh = self.problem.mesh();
        let Some([others, gas]) = GasMesh::find(mesh).separated(mesh) else {
            return write(path, None);
        };
        write(&gas_file(path), Some(&gas))?;
        write(path, Some(&others))
    }
}

/// The file for the gas next to that for everything else, if it has a mesh of its own.
fn gas_file(path: &str) -> String {
    format!("{}_gas.vtu", path.strip_suffix(".vtu").unwrap_or(path))
}

fn write_file(
    path: &str,
    write: impl FnOnce(&mut dyn std::io::Write) -> std::io::Result<()>,
) -> Result<(), ModelError> {
    std::fs::File::create(path)
        .and_then(|file| {
            let mut writer = std::io::BufWriter::new(file);
            write(&mut writer)?;
            std::io::Write::flush(&mut writer)
        })
        .map_err(|error| ModelError::general(format!("{path}: {error}")))
}

/// Writes files while a transient model is solved.
struct Recorder {
    /// Times and names of the field files so far.
    files: Vec<(f64, String)>,
    history: History,
    /// Whether anything needs the results at all times.
    has_history: bool,
}

impl Recorder {
    fn new(simulation: &Simulation) -> Self {
        let mut graphs = simulation.graphs.iter();
        let results = &simulation.results;
        results.iter().for_each(Quantity::restart);
        Recorder {
            files: Vec::new(),
            history: History::default(),
            has_history: simulation.table_file.is_some()
                || results.iter().any(Quantity::has_memory)
                || simulation.writes_images && graphs.any(Graph::is_history),
        }
    }

    fn record(&mut self, simulation: &Simulation, state: &State) -> Result<(), ModelError> {
        if self.has_history {
            self.history.add(state.time, &simulation.results(state)?);
        }
        if let (Some(file), Some(interval)) = (&simulation.output_file, simulation.output_interval)
        {
            // Steps do not end exactly at multiples of the interval.
            let count = |time: f64| (time / interval + 1e-9).floor();
            let is_due = self
                .files
                .last()
                .is_none_or(|(last, _)| count(state.time) > count(*last));
            if is_due {
                self.write(simulation, file, state)?;
            }
        }
        Ok(())
    }

    fn write(
        &mut self,
        simulation: &Simulation,
        file: &str,
        state: &State,
    ) -> Result<(), ModelError> {
        let stem = file.strip_suffix(".vtu").unwrap_or(file);
        let name = format!("{stem}_{:04}.vtu", self.files.len());
        simulation.write_fields(&name, state)?;
        self.files.push((state.time, name));
        Ok(())
    }

    fn finish(mut self, simulation: &Simulation, state: &State) -> Result<(), ModelError> {
        simulation.write_history("time", &self.history)?;
        let Some(file) = &simulation.output_file else {
            return Ok(());
        };
        if simulation.output_interval.is_none() {
            return simulation.write_fields(file, state);
        }
        if self.files.last().is_none_or(|(time, _)| *time < state.time) {
            self.write(simulation, file, state)?;
        }
        let has_gas = GasMesh::find(simulation.problem.mesh()).exists();
        // A collection lists all files with their times.
        let collection = format!("{}.pvd", file.strip_suffix(".vtu").unwrap_or(file));
        write_file(&collection, |writer| {
            writeln!(writer, r#"<?xml version="1.0"?>"#)?;
            writeln!(writer, r#"<VTKFile type="Collection" version="0.1">"#)?;
            writeln!(writer, "<Collection>")?;
            for (time, name) in &self.files {
                // The collection is in the same directory as the files.
                let name = Path::new(name).file_name().unwrap_or_default();
                let name = name.to_string_lossy();
                let gas = has_gas.then(|| gas_file(&name));
                for (part, name) in std::iter::once(name.into_owned()).chain(gas).enumerate() {
                    writeln!(
                        writer,
                        r#"<DataSet timestep="{time:e}" part="{part}" file="{name}"/>"#
                    )?;
                }
            }
            writeln!(writer, "</Collection>\n</VTKFile>")
        })
    }
}

/// Reads a study of cycles with a period.
fn read_cycles(
    section: &Section,
    names: &Names,
    period: f64,
    nonlinear: SolveOptions,
) -> Result<CycleOptions, ModelError> {
    const STEPS: usize = 40;
    const LEAST_STEPS: usize = 4;
    for key in ["step", "first_step", "stop"] {
        if let Some(entry) = section.get(key) {
            return Err(entry.error("Not compatible with \"period\""));
        }
    }
    let end = section.get("end").map(|entry| entry.positive(names));
    let end = end.transpose()?;
    let steps = match section.get("steps_per_period") {
        Some(entry) => {
            let steps = entry.count(names)?;
            if steps < LEAST_STEPS {
                return Err(entry.error("Value ≥ 4 required"));
            }
            steps
        }
        None => STEPS,
    };
    let positive = |key: &str, default: f64| match section.get(key) {
        Some(entry) => entry.positive(names),
        None => Ok(default),
    };
    let largest_step = match end {
        Some(end) => positive("largest_step", 0.1 * end)?,
        None => f64::INFINITY,
    };
    Ok(CycleOptions {
        period,
        end,
        steps,
        tolerance: positive("tolerance", 1e-3)?,
        largest_step,
        nonlinear,
    })
}

/// Refuses what does not repeat with a cycle, or what the search for one cannot repeat.
fn check_cycles(setup: &Setup<'_>, document: &Document) -> Result<(), ModelError> {
    let failed = |line: usize, what: &str| {
        let message = format!("{what} not compatible with \"period\" in [study]");
        Err(ModelError::new(line, message))
    };
    if let Some(section) = document.section("refinement") {
        return failed(section.line, "[refinement]");
    }
    if let Some(entry) = document
        .section("solid")
        .and_then(|solid| solid.peek("plasticity"))
    {
        // Many states of stress repeat themselves, so that slow steps are rarely found.
        return failed(entry.line, "Plasticity");
    }
    if !setup.streams.is_empty() {
        let line = document.section("study").map_or(0, |study| study.line);
        return failed(line, "Particles and light rays");
    }
    Ok(())
}

fn read_study(
    section: Option<&Section>,
    names: &Names,
) -> Result<(SolveOptions, Kind), ModelError> {
    let mut solver = SolveOptions::default();
    let Some(section) = section else {
        return Ok((solver, Kind::Stationary));
    };
    if let Some(entry) = section.get("iterations") {
        solver.max_iterations = entry.count(names)?;
    }
    if let Some(entry) = section.get("linear_solver") {
        solver.linear_solver = match entry.value.as_str() {
            "automatic" => LinearSolver::Automatic,
            "direct" => LinearSolver::Direct,
            "iterative" => LinearSolver::Iterative,
            _ => return Err(entry.error("Valid values: \"automatic\", \"direct\", \"iterative\"")),
        };
    }
    if let Some(entry) = section.get("frequency") {
        let frequency = entry.positive(names)? * std::f64::consts::TAU;
        return Ok((solver, Kind::Harmonic(frequency)));
    }
    if let Some(entry) = section.get("buckling") {
        let options = EigenOptions {
            is_indefinite: true,
            ..EigenOptions::smallest(entry.count(names)?)
        };
        return Ok((solver, Kind::Buckling(options)));
    }
    if let Some(entry) = section.get("modes") {
        let mut options = EigenOptions::smallest(entry.count(names)?);
        if let Some(entry) = section.get("near_frequency") {
            options.near = (entry.positive(names)? * std::f64::consts::TAU).powi(2);
        }
        return Ok((solver, Kind::Modes(options)));
    }
    if let Some(entry) = section.get("period") {
        let period = entry.positive(names)?;
        let options = read_cycles(section, names, period, solver)?;
        return Ok((solver, Kind::Cycles(options)));
    }
    let Some(end) = section.get("end") else {
        return Ok((solver, Kind::Stationary));
    };
    let end = end.positive(names)?;
    let mut options = match section.get("step") {
        Some(entry) => {
            if let Some(tolerance) = section.get("tolerance") {
                return Err(tolerance.error("Without effect for fixed \"step\""));
            }
            let step = entry.positive(names)?;
            // Beyond that, time would hardly advance because of rounding.
            if step < 1e-12 * end {
                return Err(entry.error("Step too small for \"end\""));
            }
            TransientOptions::fixed(end, step)
        }
        None => {
            let mut options = TransientOptions::until(end);
            if let Some(entry) = section.get("tolerance") {
                options.tolerance = Some(entry.positive(names)?);
            }
            if let Some(entry) = section.get("first_step") {
                options.first_step = entry.positive(names)?;
            }
            if let Some(entry) = section.get("largest_step") {
                options.largest_step = entry.positive(names)?;
            }
            options
        }
    };
    options.nonlinear = solver;
    Ok((solver, Kind::Transient(options)))
}

/// The mesh of a model, with the names of its boundaries and domains.
///
/// Notes explain sizes that were chosen automatically.
pub fn read_mesh(text: &str, directory: &Path) -> Result<(Mesh, Vec<String>), ModelError> {
    let mut document = Document::parse(text)?;
    complete_materials(&mut document)?;
    let setup = Setup::new(&document, &[], (directory, &Meshes::default()), None)?;
    Ok((setup.problem.mesh().clone(), setup.mesh_notes))
}

/// The names that formulas of a model can use, for a mesh that is known already.
pub fn read_quantities(
    text: &str,
    directory: &Path,
    mesh: &Mesh,
) -> Result<Vec<String>, ModelError> {
    let source = Source {
        text: text.to_owned(),
        directory: directory.to_owned(),
        overrides: Vec::new(),
        signal: None,
        meshes: Meshes::default(),
    };
    Simulation::create(source, Some(mesh.clone())).map(|simulation| simulation.quantities())
}

/// Which properties of materials a model needs as far as this is known in spite of mistakes,
/// for a mesh that is known already.
pub fn read_needs(text: &str, directory: &Path, mesh: &Mesh) -> Result<Vec<Need>, ModelError> {
    let mut document = Document::parse(text)?;
    complete_materials(&mut document)?;
    let mesh = Some(mesh.clone());
    let mut setup = Setup::new(&document, &[], (directory, &Meshes::default()), mesh)?;
    let (_, kind) = read_study(document.section("study"), &setup.given)?;
    // The needs up to a mistake are better than none.
    let _ = add_physics(&mut setup, kind.study());
    Ok(setup.needs())
}

/// Whether a name belongs to a mode, see [`Solution::mode_value`].
fn is_mode_value(name: &str) -> bool {
    name.starts_with("frequency_") || name.starts_with("load_factor_")
}

/// The results as plain numbers, which an optimization needs.
///
/// Natural frequencies are called `frequency_1` and so on, load factors `load_factor_1`, and the other results are
/// those of the first mode. What oscillates counts with its mean value or, if that
/// vanishes, its amplitude.
pub fn plain_results(
    simulation: &Simulation,
    solutions: &[Solution],
) -> Result<Vec<(String, f64)>, ModelError> {
    let Some(last) = solutions.last() else {
        return Err(ModelError::general("No solution available"));
    };
    if let Some(oscillation) = &last.oscillation {
        let results = simulation.oscillating_results(oscillation)?;
        return Ok(results
            .into_iter()
            .map(|(name, result)| (name, result.plain(oscillation)))
            .collect());
    }
    let is_mode = last.is_mode();
    let shown = if is_mode { &solutions[0] } else { last };
    let mut results = simulation.results(&shown.state)?;
    for (index, solution) in solutions.iter().enumerate() {
        results.extend(solution.mode_value(index + 1));
    }
    Ok(results)
}

/// The parameter that a model varies, with its values.
///
/// The model is meant to be solved for one value after another, each time
/// starting from the previous solution. The values can use the parameters as they
/// are without the sweep, also the varied one.
pub fn read_sweep(
    text: &str,
    overrides: &[(String, f64)],
) -> Result<Option<(String, Vec<f64>)>, ModelError> {
    let document = Document::parse(text)?;
    let Some(section) = document.section("sweep") else {
        return Ok(None);
    };
    let mut entries = section.all();
    let entry = match (entries.next(), entries.next()) {
        (Some(entry), None) => entry,
        _ => {
            let message = "[sweep]: exactly one parameter required";
            return Err(ModelError::new(section.line, message));
        }
    };
    let count = formula::split_list(&entry.value).len();
    let given = read_parameters(&document, overrides)?;
    let values = entry.numbers(&given, count)?;
    Ok(Some((entry.key.clone(), values)))
}
