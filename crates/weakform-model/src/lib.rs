//! Simulation models described by text files.
//!
//! A [`Simulation`] is created from the text of a model file. The format is
//! described in `docs/model-files.md`.

mod document;
mod formula;
mod geometry;
mod physics;
mod results;
mod setup;

use std::path::Path;

use weakform_fem::{
    LinearSolver, Output, Problem, SolveOptions, State, TransientOptions, write_vtu,
};

pub use document::ModelError;
use document::{Document, Section};
use formula::Names;
use physics::{Initial, add_physics};
use results::{Quantity, read_results};
use setup::{Setup, check_name};

/// A model that is ready to be solved.
pub struct Simulation {
    problem: Problem,
    initial: Vec<Initial>,
    solver: SolveOptions,
    /// Options of the time integration, or `None` for a stationary model.
    transient: Option<TransientOptions>,
    outputs: Vec<Output>,
    results: Vec<Quantity>,
    output_file: Option<String>,
    output_interval: Option<f64>,
    table_file: Option<String>,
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
        let document = Document::parse(text)?;
        let mut setup = Setup::new(&document, overrides, directory)?;
        if let Some(section) = document.section("mesh")
            && let Some(entry) = section.get("coefficient_degree")
        {
            setup
                .problem
                .set_coefficient_degree(entry.count(&setup.given)?);
        }
        let study = document.section("study");
        let (solver, transient) = read_study(study, &setup.given)?;
        let initial = add_physics(&mut setup, transient.is_some())?;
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
        let mut simulation = Simulation {
            initial,
            solver,
            transient,
            results,
            output_file: None,
            output_interval: None,
            table_file: None,
            outputs: std::mem::take(&mut setup.outputs),
            problem: setup.problem,
        };
        if let Some(section) = document.section("output") {
            simulation.read_output(section, &setup.given)?;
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
            if self.transient.is_none() || self.output_file.is_none() {
                return Err(entry.error("needs a study with an \"end\" and an output \"file\""));
            }
            self.output_interval = Some(entry.positive(names)?);
        }
        if let Some(entry) = section.get("table") {
            if self.transient.is_none() {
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

    /// Solves the model and writes the files it asks for to the working directory.
    ///
    /// `progress` is called with the time after every time step.
    pub fn run(&self, mut progress: impl FnMut(f64)) -> Result<(State, Report), ModelError> {
        let failed = |error: &dyn std::error::Error| ModelError::general(error.to_string());
        let mut state = self.problem.zero_state();
        for (field, component, value) in &self.initial {
            self.problem
                .interpolate(&mut state, *field, *component, value)
                .map_err(|e| failed(&e))?;
        }
        let Some(options) = &self.transient else {
            let report = self
                .problem
                .solve(&mut state, &self.solver)
                .map_err(|e| failed(&e))?;
            if let Some(path) = &self.output_file {
                self.write_fields(path, &state)?;
            }
            let report = Report {
                steps: 0,
                newton_iterations: report.newton_iterations,
            };
            return Ok((state, report));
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
        let report = Report {
            steps: report.steps,
            newton_iterations: report.newton_iterations,
        };
        Ok((state, report))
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
) -> Result<(SolveOptions, Option<TransientOptions>), ModelError> {
    let mut solver = SolveOptions::default();
    let Some(section) = section else {
        return Ok((solver, None));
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
    let Some(end) = section.get("end") else {
        return Ok((solver, None));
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
    Ok((solver, Some(options)))
}
