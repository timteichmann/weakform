//! Simulation models described by text files.
//!
//! A [`Simulation`] is created from the text of a model file. The format is
//! described in `docs/model-files.md`.

mod contact;
mod document;
mod equation;
mod formula;
mod geometry;
mod materials;
mod physics;
mod plot;
mod porous;
mod results;
mod setup;
mod species;

use std::f64::consts::FRAC_PI_2;
use std::path::Path;

use weakform_fem::{
    DomainId, EigenOptions, Error, Field, LinearSolver, Oscillation, Output, Problem, Region,
    SolveOptions, State, TransientOptions, write_vtu,
};

use weakform_symbolic::Expr;

pub use document::ModelError;
use document::{Document, Section};
use formula::Names;
pub use materials::MATERIAL_LIBRARY;
use materials::complete_materials;
use physics::{Initial, StudyKind, TurbulenceStart, add_physics};
pub use plot::draw_mesh;
use plot::{Plot, read_plots};
pub use results::OscillatingResult;
use results::{Quantity, read_results};
use setup::{Setup, check_name};

/// A model that is ready to be solved.
pub struct Simulation {
    problem: Problem,
    initial: Vec<Initial>,
    solver: SolveOptions,
    kind: Kind,
    transport_ratios: Vec<(String, DomainId, Expr)>,
    turbulence: Option<TurbulenceStart>,
    /// Whether a stationary solution can be approached step by step.
    can_approach: bool,
    outputs: Vec<Output>,
    results: Vec<Quantity>,
    plots: Vec<Plot>,
    output_file: Option<String>,
    output_interval: Option<f64>,
    table_file: Option<String>,
}

/// What is computed.
enum Kind {
    Stationary,
    Transient(TransientOptions),
    /// Natural frequencies around the stationary state, by the squares of
    /// angular frequencies, for the given displacement.
    Modes(EigenOptions),
    /// Oscillations with an angular frequency.
    Harmonic(f64),
}

/// Transport through a cell compared to diffusion above which a solution with
/// sharp changes may oscillate visibly.
const LARGEST_TRANSPORT_RATIO: f64 = 50.0;

/// A solution of a model.
pub struct Solution {
    /// The natural frequency in Hz if the solution is a mode of vibration. It is
    /// negative if the stationary state is unstable.
    pub frequency: Option<f64>,
    /// For oscillations, the state at a phase of zero.
    pub state: State,
    /// Oscillations with a given frequency.
    pub oscillation: Option<Oscillation>,
}

impl Solution {
    fn new(state: State) -> Self {
        Solution {
            frequency: None,
            state,
            oscillation: None,
        }
    }
}

/// What happened during the solution.
#[derive(Clone, Copy, Debug, Default)]
pub struct Report {
    /// Time steps, or 0 for a stationary model.
    pub steps: usize,
    pub newton_iterations: usize,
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
        let mut document = Document::parse(text)?;
        complete_materials(&mut document)?;
        let mut setup = Setup::new(&document, overrides, directory)?;
        if let Some(section) = document.section("mesh")
            && let Some(entry) = section.get("coefficient_degree")
        {
            setup
                .problem
                .set_coefficient_degree(entry.count(&setup.given)?);
        }
        let study = document.section("study");
        let (solver, mut kind) = read_study(study, &setup.given)?;
        let study = match kind {
            Kind::Stationary => StudyKind::Stationary,
            Kind::Transient(_) => StudyKind::Transient,
            Kind::Modes(_) => StudyKind::Modes,
            Kind::Harmonic(frequency) => StudyKind::Harmonic(frequency),
        };
        let initial = add_physics(&mut setup, study)?;
        if let Kind::Modes(options) = &mut kind {
            // Everything else, such as temperatures, stays as it is.
            let unknowns = setup.unknowns.iter();
            let vibrating = unknowns.filter(|(name, ..)| matches!(&name[..], "ux" | "ur" | "p"));
            let fields: Vec<Field> = vibrating.map(|&(_, field, _)| field).collect();
            options.fields = fields;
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
                    return Err(entry.error("the name is already in use"));
                }
                setup.output(&entry.key, vec![value]);
            }
        }
        let results = read_results(&setup)?;
        let plots = read_plots(&setup)?;
        let mut simulation = Simulation {
            initial,
            solver,
            kind,
            transport_ratios: std::mem::take(&mut setup.transport_ratios),
            turbulence: setup.turbulence.take(),
            can_approach: setup.can_approach,
            results,
            plots,
            output_file: None,
            output_interval: None,
            table_file: None,
            outputs: std::mem::take(&mut setup.outputs),
            problem: setup.problem,
        };
        if let Some(section) = document.section("output") {
            simulation.read_output(section, &setup.given)?;
        }
        // The caller varies the parameters, see `read_sweep`.
        if let Some(section) = document.section("sweep") {
            section.all().for_each(drop);
        }
        document.check_unused()?;
        Ok(simulation)
    }

    fn read_output(&mut self, section: &Section, names: &Names) -> Result<(), ModelError> {
        if let Some(entry) = section.get("file") {
            if !entry.value.ends_with(".vtu") {
                return Err(entry.error("the name must end with .vtu"));
            }
            self.output_file = Some(entry.value.clone());
        }
        if let Some(entry) = section.get("interval") {
            if !self.is_transient() || self.output_file.is_none() {
                return Err(entry.error("needs a study with an \"end\" and an output \"file\""));
            }
            self.output_interval = Some(entry.positive(names)?);
        }
        if let Some(entry) = section.get("table") {
            if !self.is_transient() {
                return Err(entry.error("needs a study with an \"end\""));
            }
            if entry.value.is_empty() {
                return Err(entry.error("a file name is missing"));
            }
            self.table_file = Some(entry.value.clone());
        }
        Ok(())
    }

    /// The equations of the model.
    pub fn problem(&self) -> &Problem {
        &self.problem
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
        for (section, domain, ratio) in &self.transport_ratios {
            let values = self
                .problem
                .nodal_average(state, Region::Domain(*domain), ratio)
                .map_err(|error| ModelError::general(error.to_string()))?;
            let largest = values.into_iter().fold(0.0, f64::max);
            if largest > LARGEST_TRANSPORT_RATIO {
                let name = &self.problem.mesh().domain_names()[domain.0];
                warnings.push(format!(
                    "the mesh in \"{name}\" is coarse for this flow; if the results \
                     oscillate, use a smaller size or the entry \"stabilized\" in [{section}]"
                ));
            }
        }
        Ok(warnings)
    }

    fn is_transient(&self) -> bool {
        matches!(self.kind, Kind::Transient(_))
    }

    /// Adds a text to the names of all files that are written, before the ending.
    pub fn add_to_file_names(&mut self, text: &str) {
        let files = [&mut self.output_file, &mut self.table_file];
        let plots = self.plots.iter_mut().map(|plot| &mut plot.file);
        for name in files.into_iter().flatten().chain(plots) {
            let position = name.rfind('.').unwrap_or(name.len());
            name.insert_str(position, text);
        }
    }

    /// Solves the model and writes the files it asks for to the working directory.
    ///
    /// `start` is a state of a similar model that is close to the solution, for
    /// models that do not depend on time. `progress` is called with the time after
    /// every time step.
    pub fn run(
        &self,
        start: Option<&State>,
        mut progress: impl FnMut(f64),
    ) -> Result<(Vec<Solution>, Report), ModelError> {
        let failed = |error: &dyn std::error::Error| ModelError::general(error.to_string());
        let mut state = self.problem.zero_state();
        for (field, component, value) in &self.initial {
            self.problem
                .interpolate(&mut state, *field, *component, value)
                .map_err(|e| failed(&e))?;
        }
        if let Some(turbulence) = &self.turbulence {
            turbulence.set_distances(&self.problem, &mut state);
            turbulence
                .initialize(&self.problem, &mut state)
                .map_err(|e| failed(&e))?;
        }
        if let Kind::Harmonic(frequency) = self.kind {
            let oscillation = self.problem.solve_harmonic(frequency);
            let oscillation = oscillation.map_err(|e| failed(&e))?;
            if let Some(path) = &self.output_file {
                let stem = path.strip_suffix(".vtu").unwrap_or(path);
                for (part, phase) in [("real", 0.0), ("imaginary", -FRAC_PI_2)] {
                    let state = oscillation.at_phase(phase);
                    self.write_fields(&format!("{stem}_{part}.vtu"), &state)?;
                }
            }
            self.write_plots("", &oscillation.at_phase(0.0))?;
            let solution = Solution {
                oscillation: Some(oscillation.clone()),
                ..Solution::new(oscillation.at_phase(0.0))
            };
            return Ok((vec![solution], Report::default()));
        }
        let Kind::Transient(options) = &self.kind else {
            if let Some(start) = start.filter(|start| self.problem.fits(start)) {
                state = start.clone();
                if let Some(turbulence) = &self.turbulence {
                    turbulence.set_distances(&self.problem, &mut state);
                }
            }
            let first = state.clone();
            let report = match self.problem.solve(&mut state, &self.solver) {
                Err(Error::NotConverged { .. } | Error::Singular) if self.can_approach => {
                    state = first;
                    self.problem.solve_gradually(&mut state, &self.solver)
                }
                report => report,
            }
            .map_err(|e| failed(&e))?;
            let report = Report {
                steps: 0,
                newton_iterations: report.newton_iterations,
            };
            if let Kind::Modes(options) = &self.kind {
                return Ok((self.find_modes(&state, options)?, report));
            }
            if let Some(path) = &self.output_file {
                self.write_fields(path, &state)?;
            }
            self.write_plots("", &state)?;
            return Ok((vec![Solution::new(state)], report));
        };

        let mut recorder = Recorder::new(self);
        recorder.record(&state)?;
        let mut problem_with_files = None;
        let report = self
            .problem
            .solve_transient(&mut state, options, |state| {
                progress(state.time);
                if problem_with_files.is_none() {
                    problem_with_files = recorder.record(state).err();
                }
            })
            .map_err(|e| failed(&e))?;
        if let Some(error) = problem_with_files {
            return Err(error);
        }
        recorder.finish(&state)?;
        self.write_plots("", &state)?;
        let report = Report {
            steps: report.steps,
            newton_iterations: report.newton_iterations,
        };
        Ok((vec![Solution::new(state)], report))
    }

    fn find_modes(
        &self,
        state: &State,
        options: &EigenOptions,
    ) -> Result<Vec<Solution>, ModelError> {
        let modes = self
            .problem
            .solve_eigen(state, options)
            .map_err(|error| ModelError::general(error.to_string()))?;
        if let Some(path) = &self.output_file {
            let stem = path.strip_suffix(".vtu").unwrap_or(path);
            for (index, mode) in modes.iter().enumerate() {
                self.write_fields(&format!("{stem}_{}.vtu", index + 1), &mode.state)?;
            }
        }
        for (index, mode) in modes.iter().enumerate() {
            self.write_plots(&format!("_{}", index + 1), &mode.state)?;
        }
        let frequency = |square: f64| square.signum() * square.abs().sqrt() / std::f64::consts::TAU;
        Ok(modes
            .into_iter()
            .map(|mode| Solution {
                frequency: Some(frequency(mode.eigenvalue)),
                ..Solution::new(mode.state)
            })
            .collect())
    }

    /// The quantities in the section `[results]`, by name.
    pub fn results(&self, state: &State) -> Result<Vec<(String, f64)>, ModelError> {
        self.results
            .iter()
            .map(|quantity| {
                let value = quantity.evaluate(&self.problem, state)?;
                Ok((quantity.name.clone(), value))
            })
            .collect()
    }

    /// Draws all plots. `suffix` becomes part of the names of the files.
    fn write_plots(&self, suffix: &str, state: &State) -> Result<(), ModelError> {
        for plot in &self.plots {
            let image = plot
                .draw(&self.problem, state)
                .map_err(|error| ModelError::general(format!("{}: {error}", plot.file)))?;
            let stem = plot.file.strip_suffix(".png").unwrap_or(&plot.file);
            write_file(&format!("{stem}{suffix}.png"), |writer| {
                weakform_render::write_png(writer, &image)
            })?;
        }
        Ok(())
    }

    fn write_fields(&self, path: &str, state: &State) -> Result<(), ModelError> {
        write_file(path, |writer| {
            write_vtu(writer, &self.problem, state, &self.outputs)
        })
    }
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
struct Recorder<'a> {
    simulation: &'a Simulation,
    /// Times and names of the field files so far.
    files: Vec<(f64, String)>,
    table: String,
}

impl<'a> Recorder<'a> {
    fn new(simulation: &'a Simulation) -> Self {
        let mut table = "time".to_owned();
        for quantity in &simulation.results {
            table.push(',');
            table.push_str(&quantity.name);
        }
        table.push('\n');
        Recorder {
            simulation,
            files: Vec::new(),
            table,
        }
    }

    fn record(&mut self, state: &State) -> Result<(), ModelError> {
        let simulation = self.simulation;
        if simulation.table_file.is_some() {
            self.table.push_str(&format!("{:e}", state.time));
            for (_, value) in simulation.results(state)? {
                self.table.push_str(&format!(",{value:e}"));
            }
            self.table.push('\n');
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
                self.write(file, state)?;
            }
        }
        Ok(())
    }

    fn write(&mut self, file: &str, state: &State) -> Result<(), ModelError> {
        let stem = file.strip_suffix(".vtu").unwrap_or(file);
        let name = format!("{stem}_{:04}.vtu", self.files.len());
        self.simulation.write_fields(&name, state)?;
        self.files.push((state.time, name));
        Ok(())
    }

    fn finish(mut self, state: &State) -> Result<(), ModelError> {
        if let Some(path) = &self.simulation.table_file {
            write_file(path, |writer| writer.write_all(self.table.as_bytes()))?;
        }
        let Some(file) = &self.simulation.output_file else {
            return Ok(());
        };
        if self.simulation.output_interval.is_none() {
            return self.simulation.write_fields(file, state);
        }
        if self.files.last().is_none_or(|(time, _)| *time < state.time) {
            self.write(file, state)?;
        }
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
                writeln!(writer, r#"<DataSet timestep="{time:e}" file="{name}"/>"#)?;
            }
            writeln!(writer, "</Collection>\n</VTKFile>")
        })
    }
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
            _ => return Err(entry.error("must be \"automatic\", \"direct\" or \"iterative\"")),
        };
    }
    if let Some(entry) = section.get("frequency") {
        let frequency = entry.positive(names)? * std::f64::consts::TAU;
        return Ok((solver, Kind::Harmonic(frequency)));
    }
    if let Some(entry) = section.get("modes") {
        let mut options = EigenOptions::smallest(entry.count(names)?);
        if let Some(entry) = section.get("near_frequency") {
            options.near = (entry.positive(names)? * std::f64::consts::TAU).powi(2);
        }
        return Ok((solver, Kind::Modes(options)));
    }
    let Some(end) = section.get("end") else {
        return Ok((solver, Kind::Stationary));
    };
    let end = end.positive(names)?;
    let mut options = match section.get("step") {
        Some(entry) => {
            if let Some(tolerance) = section.get("tolerance") {
                return Err(tolerance.error("has no effect with a fixed \"step\""));
            }
            TransientOptions::fixed(end, entry.positive(names)?)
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

/// The parameter that a model varies, with its values.
///
/// The model is meant to be solved for one value after another, each time
/// starting from the previous solution.
pub fn read_sweep(text: &str) -> Result<Option<(String, Vec<f64>)>, ModelError> {
    let document = Document::parse(text)?;
    let Some(section) = document.section("sweep") else {
        return Ok(None);
    };
    let mut entries = section.all();
    let entry = match (entries.next(), entries.next()) {
        (Some(entry), None) => entry,
        _ => {
            let message = "[sweep] needs exactly one entry with a parameter";
            return Err(ModelError::new(section.line, message));
        }
    };
    let count = formula::split_list(&entry.value).len();
    let values = entry.numbers(&Names::new(), count)?;
    Ok(Some((entry.key.clone(), values)))
}
