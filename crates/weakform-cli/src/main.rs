//! Command line interface.

use std::error::Error;
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::Path;
use std::process::ExitCode;
use std::time::Instant;

use weakform_dxf::{Selection, read_dxf};
use weakform_fem::{State, write_mesh_vtu};
use weakform_geometry::Solid;
use weakform_linalg::phase_times;
use weakform_mesh::{
    BoundaryId, LooseSurface, Mesh, MeshOptions, mesh_sketch, mesh_solid, quality,
};
use weakform_model::{
    History, MATERIAL_LIBRARY, Meshes, Optimization, OscillatingResult, Progress, Simulation,
    Solution, TimeSteps, draw_mesh, known_names, plain_results, read_mesh, read_optimization,
    read_sweep,
};
use weakform_msh::read_msh;
use weakform_render::write_png;
use weakform_step::{read_step_faces, read_step_with_repairs};
use weakform_stl::{read_stl, read_stl_triangles};

const HELP: &str = "\
Usage: weakform <COMMAND> [OPTIONS]

All quantities are in SI units.

weakform open [FILE]

Opens a window in which a model can be edited and solved. A STEP, STL, DXF or MSH file
begins a new model.

weakform run FILE [OPTIONS]

Solves the model described in a file, see docs/model-files.md.

  --set NAME=VALUE        Changes a parameter of the model; can be repeated
  --timings               Shows how long the parts of the calculation took

weakform mesh FILE [OPTIONS]

Meshes the solid in a STEP or STL file, a DXF drawing, or the geometry of a model
file (.model), or reads a mesh (.msh), and lists the faces or curves.

  --mesh-size VALUE       Length of mesh edges, except for model files [default:
                          based on the size of the solid]
  --unit VALUE            Unit of length of an STL file or a mesh [default: 0.001],
                          or of a drawing [default: from the file]
  --layers NAME,...       Layers of a drawing to use [default: all]
  --wrap VALUE            Wraps a damaged STEP or STL file; closes gaps up to twice
                          the value and loses smaller details [default: off]
  --output PATH           Mesh file in VTK format (.vtu), or an image with the names
                          of the faces (.png) [default: none]
  --view AROUND,ABOVE     Direction of the image: angles in degrees around the z axis
                          and above the horizon [default: -35,25]

weakform materials

Lists the materials that a model can refer to with their properties.

  -h, --help              Show this help
";

/// Meshes the solid in a STEP or STL file, by default with about 20 elements along its
/// diagonal. The unit is that of STL files and drawings.
fn mesh_file(
    path: &str,
    size: Option<f64>,
    unit: Option<f64>,
    layers: &[String],
    wrap: Option<f64>,
) -> Result<(Solid, Mesh), Box<dyn Error>> {
    let in_file = |error: &dyn Error| format!("{path}: {error}");
    let text = std::fs::read(path).map_err(|e| in_file(&e))?;
    let lowercase = path.to_ascii_lowercase();
    if lowercase.ends_with(".msh") {
        let mesh = read_msh(&text, unit.unwrap_or(1e-3)).map_err(|e| in_file(&e))?;
        return Ok((Solid::default(), mesh));
    }
    if lowercase.ends_with(".dxf") {
        let selection = Selection {
            unit,
            layers: layers.to_vec(),
            ..Selection::default()
        };
        let sketch = read_dxf(&text, &selection).map_err(|e| in_file(&e))?;
        let size = size.unwrap_or_else(|| sketch.geometry().diagonal() / 30.0);
        let mesh = mesh_sketch(&sketch, &MeshOptions::with_size(size)).map_err(|e| in_file(&e))?;
        return Ok((Solid::default(), mesh));
    }
    // Files with solids may have any name if they begin as the format requires.
    let is_known = [".step", ".stp", ".stl"]
        .iter()
        .any(|end| lowercase.ends_with(end));
    if !is_known && !text.trim_ascii_start().starts_with(b"ISO-10303-21") {
        let message = "unknown file type; valid: .model, .step, .stp, .stl, .dxf, .msh";
        return Err(format!("{path}: {message}").into());
    }
    if let Some(width) = wrap {
        let surface = if lowercase.ends_with(".stl") {
            let unit = unit.unwrap_or(1e-3);
            let triangles = read_stl_triangles(&text, unit).map_err(|e| in_file(&e))?;
            LooseSurface::from_triangles(&triangles)
        } else {
            let solid = read_step_faces(&text).map_err(|e| in_file(&e))?;
            LooseSurface::new(&solid, &MeshOptions::with_size(3.0 * width))
        };
        let size = size.unwrap_or_else(|| surface.diagonal() / 20.0);
        let mesh = surface.wrapped(width, &MeshOptions::with_size(size));
        let mesh = mesh.map_err(|e| in_file(&e))?;
        print_notes(&surface.notes(&mesh, width));
        return Ok((Solid::default(), mesh));
    }
    let solid = if lowercase.ends_with(".stl") {
        read_stl(&text, unit.unwrap_or(1e-3)).map_err(|e| in_file(&e))?
    } else {
        let (solid, repairs) = read_step_with_repairs(&text).map_err(|e| in_file(&e))?;
        print_notes(&repairs.notes());
        solid
    };
    let size = size.unwrap_or_else(|| solid.diagonal() / 20.0);
    let mesh = mesh_solid(&solid, &MeshOptions::with_size(size)).map_err(|e| in_file(&e))?;
    Ok((solid, mesh))
}

/// Prints why cells have their sizes.
fn print_notes(notes: &[String]) {
    for note in notes {
        println!("  {note}");
    }
}

fn capitalized(text: &str) -> String {
    let mut characters = text.chars();
    let first = characters.next().map(|c| c.to_ascii_uppercase());
    first.into_iter().chain(characters).collect()
}

#[derive(Default)]
struct MeshCommand {
    file: String,
    size: Option<f64>,
    unit: Option<f64>,
    layers: Vec<String>,
    wrap: Option<f64>,
    output: Option<String>,
    view: Option<[f64; 2]>,
}

impl MeshCommand {
    fn parse(mut arguments: impl Iterator<Item = String>) -> Result<Self, String> {
        let mut options = MeshCommand::default();
        while let Some(name) = arguments.next() {
            if !name.starts_with('-') && options.file.is_empty() {
                options.file = name;
                continue;
            }
            let mut value = || {
                arguments
                    .next()
                    .ok_or_else(|| format!("{name}: missing value"))
            };
            match name.as_str() {
                "--mesh-size" => options.size = Some(parse_number(&name, &value()?)?),
                "--unit" => options.unit = Some(parse_number(&name, &value()?)?),
                "--wrap" => options.wrap = Some(parse_number(&name, &value()?)?),
                "--layers" => {
                    options.layers = value()?.split(',').map(str::to_owned).collect();
                }
                "--output" => options.output = Some(value()?),
                "--view" => {
                    let value = value()?;
                    let (around, above) = value
                        .split_once(',')
                        .ok_or_else(|| format!("{name}: AROUND,ABOVE expected"))?;
                    let angles = [parse_number(&name, around)?, parse_number(&name, above)?];
                    options.view = Some(angles);
                }
                _ => return Err(format!("unknown option \"{name}\"")),
            }
        }
        if options.file.is_empty() {
            return Err("FILE required".to_owned());
        }
        Ok(options)
    }

    fn run(&self) -> Result<(), Box<dyn Error>> {
        let start = Instant::now();
        let (faces, mesh, notes) = if self.file.ends_with(".model") {
            if self.size.is_some() {
                return Err("--mesh-size: not available for model files".into());
            }
            let in_file = |error: &dyn Error| format!("{}: {error}", self.file);
            let text = std::fs::read_to_string(&self.file).map_err(|e| in_file(&e))?;
            let directory = Path::new(&self.file).parent().unwrap_or(Path::new(""));
            let (mesh, notes) = read_mesh(&text, directory).map_err(|e| in_file(&e))?;
            (Vec::new(), mesh, notes)
        } else {
            let (solid, mesh) =
                mesh_file(&self.file, self.size, self.unit, &self.layers, self.wrap)?;
            (solid.faces, mesh, Vec::new())
        };
        let dimension = mesh.dimension();
        let cells = ["", "segments", "triangles", "tetrahedra"][dimension];
        let measures = ["", "length in m", "area in m^2", "volume in m^3"];
        let worst = (0..mesh.cell_count())
            .map(|cell| quality(mesh.cell_points(cell)))
            .fold(f64::INFINITY, f64::min);
        println!(
            "Meshed in {:.2} s: {} {cells}, {} vertices{}",
            start.elapsed().as_secs_f64(),
            mesh.cell_count(),
            mesh.vertices().len(),
            if dimension == 3 {
                format!(", lowest quality {worst:.2}")
            } else {
                String::new()
            }
        );
        print_notes(&notes);
        // A mesh of its own for the gas is at the same place as others.
        let known = known_names(mesh.domain_names());
        let domains = mesh.domain_names();
        if known.len() > 1 {
            let mut volumes = vec![0.0; domains.len()];
            for cell in 0..mesh.cell_count() {
                volumes[mesh.cell_domain(cell).0] += mesh.cell_measure(cell);
            }
            println!("{:<36}{}", "Domain", capitalized(measures[dimension]));
            let all = domains.iter().zip(volumes);
            for (name, volume) in all.filter(|(name, _)| known.contains(name)) {
                println!("{name:<36}{volume:.4e}");
            }
        }
        let kinds = if faces.is_empty() { "" } else { "Shape" };
        let measure = capitalized(measures[dimension - 1]);
        println!("{:<24}{kinds:<12}{measure}", "Boundary");
        let known = known_names(mesh.boundary_names());
        let names = mesh.boundary_names().iter().enumerate();
        for (index, name) in names.filter(|(_, name)| known.contains(name)) {
            let area = mesh.boundary_measure(BoundaryId(index));
            let mut parts = faces.iter().filter(|face| face.name == *name);
            let kind = match (parts.next(), parts.count()) {
                (Some(face), 0) => face.surface.kind(),
                (Some(_), _) => "several",
                (None, _) if faces.is_empty() => "",
                (None, _) => "contact",
            };
            // Faces that touch another body everywhere have no area left.
            if area > 0.0 {
                println!("{name:<24}{kind:<12}{area:.4e}");
            }
        }
        if let Some(path) = &self.output {
            if path.ends_with(".png") && mesh.axes() < 3 {
                return Err(
                    "--output: images only for 3D meshes; [plot] with \"mesh\" required".into(),
                );
            }
            let in_file = |error| format!("{path}: {error}");
            let mut writer = BufWriter::new(File::create(path).map_err(in_file)?);
            if path.ends_with(".png") {
                let image = draw_mesh(&mesh, &self.file, self.view.unwrap_or([-35.0, 25.0]));
                write_png(&mut writer, &image).map_err(in_file)?;
            } else {
                write_mesh_vtu(&mut writer, &mesh).map_err(in_file)?;
            }
            writer.flush().map_err(in_file)?;
            println!("Wrote {path}");
        }
        Ok(())
    }
}

struct RunCommand {
    file: String,
    overrides: Vec<(String, f64)>,
    timings: bool,
    /// Those of the solution before.
    meshes: Meshes,
    /// Those of an optimization.
    time_steps: Option<TimeSteps>,
}

impl RunCommand {
    fn parse(mut arguments: impl Iterator<Item = String>) -> Result<Self, String> {
        let mut file = None;
        let mut overrides = Vec::new();
        let mut timings = false;
        while let Some(name) = arguments.next() {
            if name == "--set" {
                let value = arguments
                    .next()
                    .ok_or_else(|| format!("{name}: missing value"))?;
                let (parameter, value) = value
                    .split_once('=')
                    .ok_or_else(|| format!("{name}: NAME=VALUE expected"))?;
                overrides.push((parameter.to_owned(), parse_number(parameter, value)?));
            } else if name == "--timings" {
                timings = true;
            } else if !name.starts_with('-') && file.is_none() {
                file = Some(name);
            } else {
                return Err(format!("unknown option \"{name}\""));
            }
        }
        Ok(RunCommand {
            file: file.ok_or("model FILE required")?,
            overrides,
            timings,
            meshes: Meshes::default(),
            time_steps: None,
        })
    }

    fn run(&self) -> Result<(), Box<dyn Error>> {
        let in_file = |error: &dyn Error| format!("{}: {error}", self.file);
        let text = std::fs::read_to_string(&self.file).map_err(|e| in_file(&e))?;
        let directory = Path::new(&self.file).parent().unwrap_or(Path::new(""));
        let optimization = read_optimization(&text, &self.overrides).map_err(|e| in_file(&e))?;
        if let Some(optimization) = optimization {
            let time_steps = TimeSteps::default();
            let best = self.optimize(&text, directory, &optimization, &time_steps)?;
            let overrides = [&self.overrides[..], &best].concat();
            let file = self.file.clone();
            RunCommand {
                file,
                overrides,
                timings: self.timings,
                meshes: self.meshes.clone(),
                time_steps: Some(time_steps),
            }
            .solve(&text, directory, &[], None)?;
            return Ok(());
        }
        let sweep = read_sweep(&text, &self.overrides).map_err(|e| in_file(&e))?;
        let Some((parameter, values)) = sweep else {
            self.solve(&text, directory, &[], None)?;
            return Ok(());
        };
        let mut previous: Option<State> = None;
        let mut history = History::default();
        let mut last = None;
        for value in values {
            println!("\n{parameter} = {value}");
            let varied = [(parameter.clone(), value)];
            let (simulation, solutions) =
                self.solve(&text, directory, &varied, previous.as_ref())?;
            let results = plain_results(&simulation, &solutions).map_err(|e| in_file(&e))?;
            history.add(value, &results);
            previous = solutions
                .last()
                .and_then(|solution| solution.start().cloned());
            last = Some(simulation);
        }
        if let Some(simulation) = last {
            simulation
                .write_sweep(&parameter, &history)
                .map_err(|e| in_file(&e))?;
        }
        Ok(())
    }

    /// Finds the best parameters and prints them.
    fn optimize(
        &self,
        text: &str,
        directory: &Path,
        optimization: &Optimization,
        time_steps: &TimeSteps,
    ) -> Result<Vec<(String, f64)>, Box<dyn Error>> {
        let list = |values: &[(String, f64)]| {
            let texts = values
                .iter()
                .map(|(name, value)| format!("{name} = {value:.6e}"));
            texts.collect::<Vec<_>>().join(", ")
        };
        let mut count = 0;
        let best = optimization.run(|varied| -> Result<_, Box<dyn Error>> {
            count += 1;
            print!("{count}: {}", list(varied));
            std::io::stdout().flush()?;
            let overrides = [&self.overrides, varied].concat();
            let results = Simulation::with_meshes(text, directory, &overrides, &self.meshes)
                .and_then(|mut simulation| {
                    simulation.write_no_files();
                    simulation.share_time_steps(time_steps);
                    let (solutions, _) = simulation.run(None, |_| ())?;
                    plain_results(&simulation, &solutions)
                });
            match &results {
                Ok(results) => println!(" -> {}", list(results)),
                Err(error) => println!(" -> {error}"),
            }
            Ok(results?)
        });
        let best = best.map_err(|error| format!("{}: {error}", self.file))?;
        println!("\nBest parameters after {} solutions:", best.evaluations);
        for (index, (name, value)) in best.parameters.iter().enumerate() {
            match &best.deviations {
                Some(deviations) => println!("{name} = {value:.6e} +- {:.1e}", deviations[index]),
                None => println!("{name} = {value:.6e}"),
            }
        }
        if !best.has_converged {
            println!("Warning: optimization not converged; increase \"solutions\"");
        }
        if !best.meets_limits {
            println!("Warning: no feasible parameters found");
        }
        println!();
        Ok(best.parameters)
    }

    /// Solves the model once and prints its results.
    fn solve(
        &self,
        text: &str,
        directory: &Path,
        varied: &[(String, f64)],
        previous: Option<&State>,
    ) -> Result<(Simulation, Vec<Solution>), Box<dyn Error>> {
        let start = Instant::now();
        let in_file = |error: &dyn Error| format!("{}: {error}", self.file);
        let overrides = [&self.overrides, varied].concat();
        let mut simulation = Simulation::with_meshes(text, directory, &overrides, &self.meshes)
            .map_err(|e| in_file(&e))?;
        if let Some(steps) = &self.time_steps {
            simulation.share_time_steps(steps);
        }
        for (name, value) in varied {
            simulation.add_to_file_names(&format!("_{name}={value}"));
        }
        let problem = simulation.problem();
        println!(
            "Mesh: {} cells, {} unknowns",
            problem.mesh().cell_count(),
            problem.dof_count()
        );
        print_notes(simulation.mesh_notes());
        for note in simulation.method_notes() {
            println!("{note}");
        }
        for coupling in simulation.inactive_couplings() {
            let [first, second] = &coupling.sections;
            let effect = coupling.effect.to_lowercase();
            println!(
                "[{first}] -> [{second}]: no {effect}, \"{}\" missing in {}",
                coupling.property,
                coupling.domains.join(", ")
            );
        }
        let mut last_message = Instant::now();
        let (solutions, report) = simulation
            .run(previous, |progress| match progress {
                Progress::Time { time, .. } => {
                    if last_message.elapsed().as_secs() >= 5 {
                        println!("Time {time:.4e}");
                        last_message = Instant::now();
                    }
                }
                Progress::Replaced(_) => {}
                Progress::Step { number, change } => {
                    if last_message.elapsed().as_secs() >= 5 {
                        println!("Step {number}: change {:.2} %", 100.0 * change);
                        last_message = Instant::now();
                    }
                }
                Progress::Refinement {
                    cells,
                    unknowns,
                    error,
                    goal,
                    ..
                } => {
                    let goal = goal.map_or(String::new(), |value| format!(" goal {value:.6e},"));
                    let error = match error {
                        Some(error) => format!("{:.2} %", 100.0 * error),
                        None => "-".to_owned(),
                    };
                    println!("{cells} cells, {unknowns} unknowns:{goal} estimated error {error}");
                }
            })
            .map_err(|e| in_file(&e))?;
        let steps = match report.steps {
            0 => String::new(),
            steps if report.meshes > 0 => {
                format!("{steps} time steps on {} meshes and ", report.meshes)
            }
            steps => format!("{steps} time steps and "),
        };
        if let Some([computed, all]) = report.cycles.filter(|cycles| cycles[1] > 1) {
            println!("Cycles: {computed} computed instead of {all}");
        }
        println!(
            "Solved in {:.2} s: {steps}{} updates of the Jacobian",
            start.elapsed().as_secs_f64(),
            report.newton_iterations
        );
        if self.timings {
            for (phase, time, count) in phase_times() {
                println!("  {phase:?}: {:.2} s ({count} times)", time.as_secs_f64());
            }
        }
        for (index, solution) in solutions.iter().enumerate() {
            if let Some(frequency) = solution.frequency {
                println!("mode {}: {frequency:.6e} Hz", index + 1);
            }
            if let Some(factor) = solution.load_factor {
                println!("mode {}: load factor {factor:.6e}", index + 1);
            }
            let warnings = simulation.warnings(&solution.state);
            for warning in warnings.map_err(|e| in_file(&e))? {
                println!("Warning: {warning}");
            }
            let suggestions = simulation.suggestions(Some(&solution.state));
            for suggestion in suggestions.map_err(|e| in_file(&e))? {
                let weakform_model::Suggestion {
                    section,
                    key,
                    value,
                    reason,
                } = suggestion;
                println!("Suggestion: \"{key} = {value}\" in [{section}], {reason}");
            }
            if let Some(oscillation) = &solution.oscillation {
                let results = simulation.oscillating_results(oscillation);
                for (name, value) in results.map_err(|e| in_file(&e))? {
                    println!("{name} = {}", describe(value));
                }
                continue;
            }
            let results = simulation.results(&solution.state);
            for (name, value) in results.map_err(|e| in_file(&e))? {
                println!("{name} = {value:.6e}");
            }
        }
        Ok((simulation, solutions))
    }
}

/// Describes an oscillating result, leaving out what vanishes.
fn describe(result: OscillatingResult) -> String {
    let (mean, amplitude, phase) = match result {
        OscillatingResult::Extreme(value) => return format!("{value:.6e} at some time"),
        OscillatingResult::Formula(value) => return format!("{value:.6e}"),
        OscillatingResult::Wave {
            mean,
            amplitude,
            phase,
        } => (mean, amplitude, phase),
    };
    let wave = format!(
        "amplitude {amplitude:.6e}, phase {:.2} degrees",
        phase.to_degrees()
    );
    let mean_text = format!("mean {mean:.6e}");
    if mean.abs() <= 1e-9 * amplitude {
        wave
    } else if amplitude <= 1e-9 * mean.abs() {
        mean_text
    } else {
        format!("{mean_text}, {wave}")
    }
}

fn parse_number(name: &str, text: &str) -> Result<f64, String> {
    match text.parse::<f64>() {
        Ok(value) if value.is_finite() => Ok(value),
        _ => Err(format!("{name}: invalid number \"{text}\"")),
    }
}

/// Ends the program quietly if nothing reads its output anymore, as in `| head`.
fn exit_with_reader() {
    let report = std::panic::take_hook();
    std::panic::set_hook(Box::new(move |info| {
        if info.to_string().contains("failed printing to stdout") {
            std::process::exit(0);
        }
        report(info);
    }));
}

fn main() -> ExitCode {
    exit_with_reader();
    let arguments: Vec<String> = std::env::args().skip(1).collect();
    if arguments.is_empty() || arguments.iter().any(|a| a == "-h" || a == "--help") {
        print!("{HELP}");
        return ExitCode::SUCCESS;
    }
    let result: Result<(), Box<dyn Error>> = match arguments[0].as_str() {
        "open" => match &arguments[1..] {
            [] => weakform_window::run(None).map_err(Into::into),
            [file] => weakform_window::run(Some(Path::new(file))).map_err(Into::into),
            _ => Err("open: only one FILE allowed".into()),
        },
        "mesh" => MeshCommand::parse(arguments.into_iter().skip(1))
            .map_err(Into::into)
            .and_then(|command| command.run()),
        "materials" => {
            print!("{MATERIAL_LIBRARY}");
            Ok(())
        }
        "run" => RunCommand::parse(arguments.into_iter().skip(1))
            .map_err(Into::into)
            .and_then(|command| command.run()),
        other => Err(format!("unknown command \"{other}\", see --help").into()),
    };
    match result {
        Ok(()) => ExitCode::SUCCESS,
        Err(error) => {
            eprintln!("error: {error}");
            ExitCode::FAILURE
        }
    }
}
