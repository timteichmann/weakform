//! Work in the background: checking models while they are edited, and solving them.

use std::collections::HashMap;
use std::f64::consts::TAU;
use std::panic::{AssertUnwindSafe, catch_unwind};
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::mpsc::{Receiver, Sender, channel};
use std::sync::{Arc, Mutex, PoisonError};
use std::time::{Duration, Instant};

use weakform_fem::State;
use weakform_mesh::Mesh;
use weakform_model::{
    Coupling, Cutaway, Display, History, ImportedDrawing, InactiveCoupling, Meshes, ModelError,
    Need, OscillatingResult, Progress, Simulation, Solution, Suggestion, TimeSteps, known_names,
    mesh_scene, plain_results, read_drawing, read_mesh, read_needs, read_optimization,
    read_quantities, read_sweep, shared_mesh_scene,
};
use weakform_render::{Curves, Face, Picture, Scene};

use crate::outline;
use crate::steady::{Columns, pad};

/// Text of a model and the directory to which its files are relative.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Source {
    pub text: String,
    pub directory: PathBuf,
}

/// What the mesh of a model looks like.
pub struct MeshView {
    pub scene: Scene,
    pub boundaries: Vec<String>,
    pub domains: Vec<String>,
    pub cells: usize,
    /// Reasons for element sizes that were chosen automatically.
    pub notes: Vec<String>,
    /// Kinds of equations that were chosen automatically.
    pub methods: Vec<String>,
    /// Which physics depend on each other.
    pub couplings: Vec<Coupling>,
    /// Physics that do not depend on each other only because a property is missing.
    pub inactive: Vec<InactiveCoupling>,
    /// The properties of materials that the physics need.
    pub needs: Vec<Need>,
    /// Whether no mistake hides further ones.
    pub has_all_needs: bool,
    /// The other one of two pictures, if a gas has a mesh of its own.
    hidden: Option<Scene>,
    /// Whether the picture shows the mesh that all other physics share.
    pub is_shared: bool,
    pub suggestions: Vec<Suggestion>,
    /// The estimated relative error of a solution on it.
    pub error: Option<f64>,
    /// Number of coordinates.
    pub dimension: usize,
    /// The domains next to each boundary.
    sides: Vec<Vec<usize>>,
    /// The lowest and the highest corner of a box around it.
    pub limits: [[f64; 3]; 2],
    /// Names that formulas can use, if the model has no mistakes.
    pub quantities: Vec<String>,
    /// Whether it consists of cells with a volume.
    pub is_solid: bool,
    /// Whether it is in a plane next to an axis, whatever the text says meanwhile.
    pub can_revolve: bool,
    /// What is cut away in the pictures.
    pub cutaway: Cutaway,
    /// For other pictures.
    mesh: Arc<Mesh>,
    axes: &'static [&'static str],
}

/// Pictures of a mesh: the usual one, and that of the mesh that all other physics share if a gas
/// has one of its own.
struct Scenes {
    scene: Scene,
    shared: Option<Scene>,
}

impl Scenes {
    fn new(mesh: &Mesh, axes: &[&str], cutaway: Cutaway) -> Self {
        Scenes {
            scene: mesh_scene(mesh, "", axes, cutaway.clone()),
            shared: shared_mesh_scene(mesh, axes, cutaway),
        }
    }
}

/// Another picture of a mesh.
pub struct Redrawn {
    mesh: Arc<Mesh>,
    cutaway: Cutaway,
    /// Nothing if this was impossible.
    scenes: Option<Scenes>,
}

/// Something that is wrong with a model.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Problem {
    /// The line in the file, starting from 0.
    pub line: Option<usize>,
    pub message: String,
}

impl From<ModelError> for Problem {
    fn from(error: ModelError) -> Self {
        Problem {
            line: error.line.and_then(|line| line.checked_sub(1)),
            message: error.message,
        }
    }
}

/// One of several solutions, such as a mode or a time.
#[derive(Clone, Debug)]
pub struct Outcome {
    pub name: String,
    /// Results with their values as text.
    pub results: Vec<(String, String)>,
    pub warnings: Vec<String>,
    pub suggestions: Vec<Suggestion>,
    /// The pictures that the model asks for.
    pub pictures: Vec<Picture>,
    /// Whether it is one of several moments of an oscillation.
    pub is_oscillating: bool,
}

/// Everything that is known after solving a model.
#[derive(Clone, Debug)]
pub struct Solved {
    pub outcomes: Vec<Outcome>,
    /// The room for the names of all outcomes, and for the values of each result.
    pub name_columns: Columns,
    pub value_columns: Vec<Columns>,
    /// Curves over time or over a parameter.
    pub histories: Vec<Curves>,
    /// Quantities that can be shown.
    pub quantities: Vec<String>,
    /// The boundaries of the quantities that are only known there.
    pub places: HashMap<String, Vec<String>>,
    /// Whether the outcomes have different meshes.
    pub has_meshes: bool,
    pub can_deform: bool,
    /// Whether nothing stays in its place while solids move.
    pub moves_everywhere: bool,
    pub seconds: f64,
}

/// Which quantity of which solution to show.
#[derive(Clone, Debug, PartialEq)]
pub struct Wish {
    pub outcome: usize,
    pub quantity: String,
    pub is_deformed: bool,
    /// The factor of the displacement, unless a suitable one is chosen.
    pub deformation: Option<f64>,
    pub cutaway: Cutaway,
    /// The vectors for arrows and for streamlines.
    pub arrows: Option<String>,
    pub streamlines: Option<String>,
    /// The particles whose tracks are shown.
    pub tracks: Option<String>,
    pub density: Option<f64>,
    /// The moment of an oscillation, as the number of one of [`PHASES`].
    pub phase: Option<usize>,
}

/// Moments of a cycle for which there are pictures.
pub const PHASES: usize = 24;

pub enum Message {
    /// The mesh of a model if it has one, and what is wrong with the model.
    Checked {
        source: Source,
        view: Option<Box<MeshView>>,
        /// The content of a drawing file.
        drawing: Option<ImportedDrawing>,
        problem: Option<Problem>,
        unknowns: usize,
    },
    /// What happens to a solution, with the number of its task.
    Progress(u64, String),
    /// Another mesh that a solution uses.
    Refined(u64, Box<MeshView>),
    Solved(u64, Box<Solved>),
    Failed(u64, Problem),
    /// Other results of the last solution, if they can be evaluated.
    Evaluated(Source, Option<Box<Solved>>),
    Shown(Wish, Result<Box<Picture>, Problem>),
    Redrawn(Box<Redrawn>),
}

enum Task {
    Solve {
        number: u64,
        source: Source,
        signal: &'static AtomicBool,
    },
    Show(Wish),
    /// Shows the mesh of an outcome of a solution with a number.
    Mesh(u64, usize),
    /// Evaluates other results of the last solution.
    Evaluate(Source),
}

/// A mesh of which another picture is needed.
type Order = (Arc<Mesh>, &'static [&'static str], Cutaway);

/// Three threads that work on models.
pub struct Worker {
    checks: Sender<Source>,
    tasks: Sender<Task>,
    orders: Sender<Order>,
    /// What is cut away in the pictures of new meshes.
    cutaway: Arc<Mutex<Cutaway>>,
    pub messages: Receiver<Message>,
    /// Number of solutions so far, and what stops the last one.
    count: u64,
    signal: Option<&'static AtomicBool>,
}

impl Worker {
    /// `wake` is called when there is a message.
    pub fn new(wake: impl Fn() + Send + Sync + Clone + 'static) -> Self {
        let (sender, messages) = channel();
        let (checks, sources) = channel::<Source>();
        let (tasks, orders) = channel::<Task>();
        // Checking and solving a model need the same mesh.
        let meshes = Meshes::default();
        let known = meshes.clone();
        let cutaway = Arc::new(Mutex::new(Cutaway::default()));
        let present = {
            let cutaway = cutaway.clone();
            move || {
                let cutaway = cutaway.lock().unwrap_or_else(PoisonError::into_inner);
                cutaway.clone()
            }
        };
        let send = move |sender: &Sender<Message>, message: Message| {
            // Without a receiver, the program is about to end.
            let _ = sender.send(message);
            wake();
        };
        let (drawings, wanted) = channel::<Order>();
        let drawer = (sender.clone(), send.clone());
        std::thread::spawn(move || {
            while let Ok((mesh, axes, cutaway)) = wanted.recv() {
                let scenes = guarded(|| Scenes::new(&mesh, axes, cutaway.clone())).ok();
                let redrawn = Redrawn {
                    mesh,
                    cutaway,
                    scenes,
                };
                drawer.1(&drawer.0, Message::Redrawn(Box::new(redrawn)));
            }
        });
        let checker = (sender.clone(), send.clone());
        let checked_cutaway = present.clone();
        std::thread::spawn(move || {
            while let Ok(mut source) = sources.recv() {
                // Only the latest text matters.
                while let Ok(newer) = sources.try_recv() {
                    source = newer;
                }
                let result = guarded(|| check(source.clone(), &known, &checked_cutaway));
                let message = result.unwrap_or_else(|problem| Message::Checked {
                    source,
                    view: None,
                    drawing: None,
                    problem: Some(problem),
                    unknowns: 0,
                });
                checker.1(&checker.0, message);
            }
        });
        std::thread::spawn(move || {
            let mut state = None;
            while let Ok(task) = orders.recv() {
                let report = |message: Message| send(&sender, message);
                match task {
                    Task::Solve {
                        number,
                        source,
                        signal,
                    } => {
                        state = None;
                        match guarded(|| {
                            solve(&source, signal, (&meshes, &present), &|news| {
                                report(match news {
                                    News::Text(text) => Message::Progress(number, text),
                                    News::Mesh(view) => Message::Refined(number, view),
                                });
                            })
                        })
                        .flatten()
                        {
                            Ok((solved, kept)) => {
                                state = Some(kept);
                                report(Message::Solved(number, Box::new(solved)));
                            }
                            Err(problem) => report(Message::Failed(number, problem)),
                        }
                    }
                    Task::Show(wish) => {
                        let Some(kept) = &state else { continue };

                        let picture = guarded(|| kept.show(&wish).map_err(Problem::from));
                        let picture = picture.flatten().map(Box::new);
                        report(Message::Shown(wish, picture));
                    }
                    Task::Mesh(number, outcome) => {
                        let Some(kept) = &state else { continue };
                        let view = guarded(|| Box::new(kept.mesh_of(outcome, present())));
                        if let Ok(view) = view {
                            report(Message::Refined(number, view));
                        }
                    }
                    Task::Evaluate(source) => {
                        let Some(kept) = &mut state else { continue };
                        let solved = guarded(|| kept.change_results(&source.text).ok());
                        let solved = solved.ok().flatten().map(Box::new);
                        report(Message::Evaluated(source, solved));
                    }
                }
            }
        });
        Worker {
            checks,
            tasks,
            orders: drawings,
            cutaway,
            messages,
            count: 0,
            signal: None,
        }
    }

    pub fn check(&self, source: Source) {
        // The threads live as long as the worker.
        let _ = self.checks.send(source);
    }

    /// Decides what is cut away in the pictures of meshes from now on.
    pub fn set_cutaway(&self, cutaway: &Cutaway) {
        let mut known = self.cutaway.lock().unwrap_or_else(PoisonError::into_inner);
        if *known != *cutaway {
            known.clone_from(cutaway);
        }
    }

    /// Asks for another picture of a mesh with what is cut away now.
    pub fn cut(&self, view: &MeshView) {
        let cutaway = self.cutaway.lock().unwrap_or_else(PoisonError::into_inner);
        let cutaway = cutaway.clone();
        let _ = self.orders.send((view.mesh.clone(), view.axes, cutaway));
    }

    /// Starts to solve a model, after stopping what is still being solved. Returns the
    /// number that messages about it have.
    pub fn solve(&mut self, source: Source) -> u64 {
        self.stop();
        // One byte for each solution is not worth being freed.
        let signal: &'static AtomicBool = Box::leak(Box::new(AtomicBool::new(false)));
        self.signal = Some(signal);
        self.count += 1;
        let _ = self.tasks.send(Task::Solve {
            number: self.count,
            source,
            signal,
        });
        self.count
    }

    pub fn show(&self, wish: Wish) {
        let _ = self.tasks.send(Task::Show(wish));
    }

    /// Asks for the mesh of an outcome of the last solution.
    pub fn show_mesh(&self, outcome: usize) {
        let _ = self.tasks.send(Task::Mesh(self.count, outcome));
    }

    /// Evaluates the last solution for another text with the same physics.
    pub fn evaluate(&self, source: Source) {
        let _ = self.tasks.send(Task::Evaluate(source));
    }

    /// Ends the solution at the next opportunity.
    pub fn stop(&self) {
        if let Some(signal) = self.signal {
            signal.store(true, Ordering::Relaxed);
        }
    }
}

/// Turns a mistake in the program into a message, so that the text is not lost.
fn guarded<T>(work: impl FnOnce() -> T) -> Result<T, Problem> {
    // Everything that the work changes is thrown away if it fails.
    catch_unwind(AssertUnwindSafe(work)).map_err(|cause| {
        let text = cause.downcast_ref::<String>().map(String::as_str);
        let text = text.or_else(|| cause.downcast_ref::<&str>().copied());
        Problem {
            line: None,
            message: format!("internal error: {}", text.unwrap_or("unknown")),
        }
    })
}

fn limits(mesh: &Mesh) -> [[f64; 3]; 2] {
    let pick = |best: fn(f64, f64) -> f64, start: f64| {
        [0, 1, 2].map(|axis| {
            let positions = mesh.vertices().iter().map(|vertex| vertex[axis]);
            positions.fold(start, best)
        })
    };
    [
        pick(f64::min, f64::INFINITY),
        pick(f64::max, f64::NEG_INFINITY),
    ]
}

impl MeshView {
    fn new(mesh: Mesh, axes: &'static [&'static str], cutaway: Cutaway) -> Self {
        let Scenes { scene, shared } = Scenes::new(&mesh, axes, cutaway.clone());
        MeshView {
            scene,
            boundaries: known_names(mesh.boundary_names()),
            domains: known_names(mesh.domain_names()),
            cells: mesh.cell_count(),
            notes: Vec::new(),
            methods: Vec::new(),
            couplings: Vec::new(),
            inactive: Vec::new(),
            needs: Vec::new(),
            has_all_needs: false,
            hidden: shared,
            is_shared: false,
            suggestions: Vec::new(),
            error: None,
            dimension: mesh.axes(),
            sides: sides(&mesh),
            limits: limits(&mesh),
            quantities: Vec::new(),
            is_solid: mesh.dimension() == 3,
            can_revolve: mesh.dimension() == 2 && mesh.axes() == 2 && axes[0] == "r",
            cutaway,
            mesh: Arc::new(mesh),
            axes,
        }
    }
}

impl MeshView {
    /// Whether a gas has a mesh of its own.
    pub fn has_gas_mesh(&self) -> bool {
        self.hidden.is_some()
    }

    /// Takes other pictures. Returns whether they are of this mesh.
    pub fn redraw(&mut self, redrawn: Redrawn) -> bool {
        if !Arc::ptr_eq(&self.mesh, &redrawn.mesh) {
            return false;
        }
        self.cutaway = redrawn.cutaway;
        if let Some(Scenes { scene, shared }) = redrawn.scenes {
            (self.scene, self.hidden) = match (shared, self.is_shared) {
                (Some(shared), true) => (shared, Some(scene)),
                (shared, _) => (scene, shared),
            };
        }
        true
    }

    /// Shows the mesh that other physics share or that of the gas. Returns whether this is new.
    pub fn show_shared(&mut self, is_shared: bool) -> bool {
        let is_new = self.is_shared != is_shared;
        if let Some(hidden) = self.hidden.as_mut().filter(|_| is_new) {
            std::mem::swap(hidden, &mut self.scene);
            self.is_shared = is_shared;
            return true;
        }
        false
    }

    /// The names of the domains next to a boundary.
    pub fn domains_at(&self, boundary: &str) -> Vec<String> {
        let index = self.boundaries.iter().position(|name| name == boundary);
        let sides = index.and_then(|index| self.sides.get(index));
        let sides = sides.into_iter().flatten();
        let names = sides.filter_map(|&domain| self.domains.get(domain));
        names.filter(|name| !name.is_empty()).cloned().collect()
    }

    /// Whether the mesh has a boundary, and next to a domain if one is given.
    pub fn has_boundary(&self, index: usize, domain: Option<&str>) -> bool {
        let sides = self.sides.get(index).map_or(&[][..], Vec::as_slice);
        sides.iter().any(|&side| {
            let name = self.domains.get(side).map(String::as_str);
            domain.is_none() || name == domain
        })
    }
}

fn sides(mesh: &Mesh) -> Vec<Vec<usize>> {
    let mut sides = vec![Vec::new(); mesh.boundary_names().len()];
    for facet in mesh.boundary_facets() {
        let known: &mut Vec<usize> = &mut sides[facet.boundary.0];
        for (cell, _) in mesh.facet_sides(facet) {
            let domain = mesh.cell_domain(cell).0;
            if !known.contains(&domain) {
                known.push(domain);
            }
        }
    }
    sides
}

/// Sections that are evaluated after a solution.
const RESULTS: [&str; 5] = ["results", "fields", "plot", "graph", "output"];

/// The names that formulas could use without what is wrong with a model.
fn quantities_in_spite_of(
    error: &ModelError,
    text: &str,
    directory: &Path,
    mesh: &Mesh,
) -> Vec<String> {
    /// How many entries are left out before giving up.
    const MOST_MISTAKES: usize = 3;
    let mut lines: Vec<String> = text.lines().map(str::to_owned).collect();
    // Nothing depends on these, which are often still being written.
    for part in outline::read(&lines) {
        let root = part.path[0].as_str();
        if RESULTS.contains(&root) || matches!(root, "refinement" | "optimization") {
            lines[part.line..part.end].fill(String::new());
        }
    }
    let mut mistake = error.line;
    for _ in 0..MOST_MISTAKES {
        // A mistake in the first line of a section concerns all of it.
        if let Some(line) = mistake.and_then(|line| line.checked_sub(1)) {
            let part = outline::read(&lines).into_iter().find(|p| p.line == line);
            let end = part.map_or(line + 1, |part| part.end);
            if let Some(lines) = lines.get_mut(line..end) {
                lines.fill(String::new());
            }
        }
        match read_quantities(&lines.join("\n"), directory, mesh) {
            Ok(quantities) => return quantities,
            Err(error) if error.line.is_none() => break,
            Err(error) => mistake = error.line,
        }
    }
    Vec::new()
}

/// Whether a text says that the first coordinate is the distance from an axis.
fn is_axisymmetric(text: &str) -> bool {
    let lines: Vec<String> = text.lines().map(str::to_owned).collect();
    let parts = outline::read(&lines).into_iter();
    let mut items = parts
        .filter(|part| part.name() == "geometry")
        .flat_map(|part| part.items);
    items.any(|item| item.key == "axisymmetric")
}

fn check(source: Source, meshes: &Meshes, cutaway: &dyn Fn() -> Cutaway) -> Message {
    let Source { text, directory } = &source;
    let simulation = Simulation::with_meshes(text, directory, &[], meshes);
    let mut axes: &'static [&'static str] = &["x", "y", "z"];
    let mut quantities = Vec::new();
    let mut notes = Vec::new();
    let mut methods = Vec::new();
    let mut couplings = Vec::new();
    let mut inactive = Vec::new();
    let mut needs = Vec::new();
    let mut suggestions = Vec::new();
    let (mesh, problem, unknowns) = match simulation {
        Ok(simulation) => {
            let problem = simulation.problem();
            axes = simulation.axes();
            quantities = simulation.quantities();
            notes = simulation.mesh_notes().to_vec();
            methods = simulation.method_notes().to_vec();
            couplings = simulation.couplings().to_vec();
            inactive = simulation.inactive_couplings();
            needs = simulation.needs().to_vec();
            suggestions = simulation.suggestions(None).unwrap_or_default();
            (Some(problem.mesh().clone()), None, problem.dof_count())
        }
        // The mesh may be fine in spite of errors elsewhere.
        Err(error) => {
            let mesh = read_mesh(text, directory).ok().map(|(mesh, _)| mesh);
            if let Some(mesh) = &mesh {
                quantities = quantities_in_spite_of(&error, text, directory, mesh);
                needs = read_needs(text, directory, mesh).unwrap_or_default();
                if is_axisymmetric(text) {
                    axes = &["r", "z"];
                }
            }
            (mesh, Some(error.into()), 0)
        }
    };
    let view = mesh.map(|mesh| {
        Box::new(MeshView {
            notes,
            methods,
            couplings,
            inactive,
            needs,
            has_all_needs: problem.is_none(),
            suggestions,
            quantities,
            ..MeshView::new(mesh, axes, cutaway())
        })
    });
    let drawing = read_drawing(text, directory);
    Message::Checked {
        source,
        view,
        drawing,
        problem,
        unknowns,
    }
}

/// A solved model for one value of a parameter.
struct Case {
    simulation: Simulation,
    value: Option<f64>,
    /// States before the end of a study in time, with the numbers of their meshes.
    steps: Vec<(State, usize)>,
    /// The model on earlier meshes, as far as there are states. All others belong to
    /// `simulation`.
    former: Vec<Option<Simulation>>,
    solutions: Vec<Solution>,
}

impl Case {
    /// The model with the mesh of a number.
    fn on(&self, mesh: usize) -> &Simulation {
        let former = self.former.get(mesh).and_then(Option::as_ref);
        former.unwrap_or(&self.simulation)
    }

    /// The model with the mesh of an outcome.
    fn at(&self, index: usize) -> &Simulation {
        let step = self.steps.get(index);
        step.map_or(&self.simulation, |(_, mesh)| self.on(*mesh))
    }

    /// The same model on all meshes, with the results that another text asks for.
    fn with_text(&self, text: &str) -> Result<(Simulation, Vec<Option<Simulation>>), ModelError> {
        let mut former: Vec<Option<Simulation>> = Vec::new();
        let renew = |old: &Simulation, former: &[Option<Simulation>]| {
            let mut new = old.with_text(text)?;
            if let Some(before) = former.iter().flatten().next_back() {
                new.continue_results(before);
            }
            Ok::<_, ModelError>(new)
        };
        for old in &self.former {
            let new = old.as_ref().map(|old| renew(old, &former)).transpose()?;
            former.push(new);
        }
        Ok((renew(&self.simulation, &former)?, former))
    }
}

/// Solved models, for what is requested later.
struct Kept {
    /// The parameter that varies between the cases.
    parameter: Option<String>,
    cases: Vec<Case>,
    /// Parameters from an optimization.
    fixed: Values,
    seconds: f64,
    /// The numbers of the case and of the state in it for each outcome. States of steps
    /// come first.
    states: Vec<(usize, usize)>,
}

impl Kept {
    fn show(&self, wish: &Wish) -> Result<Picture, ModelError> {
        let (case, index) = self.states[wish.outcome];
        let case = &self.cases[case];
        let (state, moment) = match index.checked_sub(case.steps.len()) {
            None => (&case.steps[index].0, None),
            Some(index) => {
                let solution = &case.solutions[index];
                let part = |phase: usize| TAU * phase as f64 / PHASES as f64;
                let moment = wish.phase.map(|phase| solution.at_phase(part(phase)));
                (&solution.state, moment)
            }
        };
        let simulation = case.at(index);
        let display = Display {
            name: &wish.quantity,
            is_deformed: wish.is_deformed,
            deformation: wish.deformation,
            cutaway: wish.cutaway.clone(),
            arrows: wish.arrows.as_deref(),
            streamlines: wish.streamlines.as_deref(),
            tracks: wish.tracks.as_deref(),
            density: wish.density,
        };
        simulation.picture_at(display, state, moment.as_ref().unwrap_or(state))
    }

    fn mesh_of(&self, outcome: usize, cutaway: Cutaway) -> MeshView {
        let (case, index) = self.states[outcome];
        let simulation = self.cases[case].at(index);
        let mesh = simulation.problem().mesh().clone();
        MeshView::new(mesh, simulation.axes(), cutaway)
    }

    /// Evaluates the results that another text asks for.
    fn change_results(&mut self, text: &str) -> Result<Solved, ModelError> {
        let new = self.cases.iter().map(|case| case.with_text(text));
        let mut simulations = new.collect::<Result<Vec<_>, _>>()?;
        let mut exchange = |cases: &mut Vec<Case>| {
            for (case, simulation) in cases.iter_mut().zip(&mut simulations) {
                std::mem::swap(&mut case.simulation, &mut simulation.0);
                std::mem::swap(&mut case.former, &mut simulation.1);
            }
        };
        exchange(&mut self.cases);
        let solved = self.evaluate();
        if solved.is_err() {
            exchange(&mut self.cases);
        }
        solved
    }

    fn evaluate(&mut self) -> Result<Solved, ModelError> {
        let mut history = History::default();
        let mut outcomes = Vec::new();
        let mut states = Vec::new();
        for (index, case) in self.cases.iter().enumerate() {
            let Case {
                simulation,
                value,
                steps,
                solutions,
                ..
            } = case;
            match *value {
                Some(value) => history.add(value, &plain_results(simulation, solutions)?),
                None if steps.is_empty() => {}
                None => {
                    for (state, mesh) in steps {
                        history.add(state.time, &case.on(*mesh).results(state)?);
                    }
                    for Solution { state, .. } in solutions {
                        history.add(state.time, &simulation.results(state)?);
                    }
                }
            }
            let mut mode = 0;
            let count = steps.len();
            let steps = steps.iter().map(|(state, _)| (state, None, None, false));
            let ends = solutions.iter().map(|solution| {
                let oscillation = solution.oscillation.as_ref();
                let is_oscillating = solution.is_oscillating();
                (
                    &solution.state,
                    oscillation,
                    match (solution.frequency, solution.load_factor) {
                        (Some(value), _) => Some(format!("{} Hz", number(value))),
                        (_, Some(value)) => Some(format!("Load factor {}", number(value))),
                        _ => None,
                    },
                    is_oscillating,
                )
            });
            for (position, (state, oscillation, kind, is_oscillating)) in
                steps.chain(ends).enumerate()
            {
                let simulation = case.at(position);
                let mut results: Vec<(String, String)> = match oscillation {
                    Some(oscillation) => {
                        let results = simulation.oscillating_results(oscillation)?;
                        let texts = results.into_iter();
                        texts.map(|(name, value)| (name, describe(value))).collect()
                    }
                    None => {
                        let texts = simulation.results(state)?.into_iter();
                        texts.map(|(name, value)| (name, number(value))).collect()
                    }
                };
                for (name, value) in &self.fixed {
                    results.push((format!("{name} (optimized)"), number(*value)));
                }
                let mut names = Vec::new();
                if let (Some(value), Some(name)) = (value, &self.parameter) {
                    names.push(format!("{name} = {}", number(*value)));
                }
                if let Some(kind) = kind {
                    mode += 1;
                    names.push(format!("Mode {mode}: {kind}"));
                } else if count > 0 {
                    names.push(format!("t = {} s", number(state.time)));
                }
                outcomes.push(Outcome {
                    name: names.join(", "),
                    results,
                    warnings: simulation.warnings(state)?,
                    suggestions: simulation.suggestions(Some(state))?,
                    pictures: simulation.pictures(state)?,
                    is_oscillating,
                });
                states.push((index, position));
            }
        }
        self.states = states;
        let simulation = &self.cases[0].simulation;
        let axis = self.parameter.as_deref().unwrap_or("time");
        Ok(Solved {
            histories: simulation.history_pictures(&history, axis),
            quantities: simulation.quantities(),
            places: simulation.quantity_places(),
            has_meshes: self.cases.iter().any(|case| !case.former.is_empty()),
            can_deform: simulation.can_deform(),
            moves_everywhere: simulation.moves_everywhere(),
            seconds: self.seconds,
            outcomes,
            name_columns: Columns::default(),
            value_columns: Vec::new(),
        })
    }
}

impl Solved {
    /// Lets one outcome follow another without moving anything.
    pub fn align(&mut self) {
        pad(self.outcomes.iter_mut().map(|outcome| &mut outcome.name));
        let names = self.outcomes.iter().map(|outcome| outcome.name.as_str());
        self.name_columns = Columns::of(names, Face::Normal);
        let counts = self.outcomes.iter().map(|outcome| outcome.results.len());
        let count = counts.max().unwrap_or(0);
        self.value_columns.clear();
        for index in 0..count {
            let outcomes = self.outcomes.iter_mut();
            pad(outcomes.filter_map(|outcome| Some(&mut outcome.results.get_mut(index)?.1)));
            let outcomes = self.outcomes.iter();
            let values =
                outcomes.filter_map(|outcome| Some(outcome.results.get(index)?.1.as_str()));
            self.value_columns.push(Columns::of(values, Face::Strong));
        }
    }
}

/// The most states of a study in time that are kept.
const MOST_STATES: usize = 60;

/// States at different times, of which every second one is dropped if there are too many.
#[derive(Default)]
struct Film {
    /// The states with the numbers of their meshes.
    states: Vec<(State, usize)>,
    /// The model on earlier meshes, unless no state is left there.
    former: Vec<Option<Simulation>>,
    /// One of how many steps is kept.
    interval: usize,
    count: usize,
}

impl Film {
    fn add(&mut self, state: &State) {
        self.interval = self.interval.max(1);
        if self.count.is_multiple_of(self.interval) {
            if self.states.len() == MOST_STATES {
                let mut index = 0;
                self.states.retain(|_| {
                    index += 1;
                    index % 2 == 1
                });
                self.interval *= 2;
                for (mesh, former) in self.former.iter_mut().enumerate() {
                    former.take_if(|_| self.states.iter().all(|(_, own)| *own != mesh));
                }
            }
            if self.count.is_multiple_of(self.interval) {
                self.states.push((state.clone(), self.former.len()));
            }
        }
        self.count += 1;
    }

    /// The states that follow have another mesh.
    fn change_mesh(&mut self, former: Simulation) {
        let mesh = self.former.len();
        let is_used = self.states.iter().any(|(_, own)| *own == mesh);
        self.former.push(is_used.then_some(former));
    }
}

fn describe(result: OscillatingResult) -> String {
    match result {
        OscillatingResult::Extreme(value) | OscillatingResult::Formula(value) => number(value),
        OscillatingResult::Wave {
            mean,
            amplitude,
            phase,
        } => {
            let wave = format!("{} ∠ {:.1}°", number(amplitude), phase.to_degrees());
            if mean.abs() <= 1e-9 * amplitude {
                wave
            } else if amplitude <= 1e-9 * mean.abs() {
                number(mean)
            } else {
                format!("{} ± {wave}", number(mean))
            }
        }
    }
}

/// A number with six digits, also if the last ones are zeros.
fn six_digits(value: f64) -> String {
    let size = value.abs();
    if size == 0.0 || (1e-3..1e6).contains(&size) {
        let power = if size == 0.0 {
            0.0
        } else {
            size.log10().floor()
        };
        let digits = (5.0 - power).max(0.0) as usize;
        format!("{:.digits$}", value + 0.0)
    } else {
        format!("{value:.5e}")
    }
}

/// A number that is replaced all the time, with the same length above and below one.
fn live_number(value: f64) -> String {
    match value.abs() {
        size if (1e-3..1.0).contains(&size) => format!("{value:.5}"),
        size if size > 0.0 && size < 1e-3 => format!("{value:.3e}"),
        _ => six_digits(value),
    }
}

/// A number with at most six digits.
pub fn number(value: f64) -> String {
    let text = six_digits(value);
    match text.contains('.') && !text.contains('e') {
        true => text.trim_end_matches('0').trim_end_matches('.').to_owned(),
        false => text,
    }
}

type Values = Vec<(String, f64)>;

/// An estimated error behind the number of elements.
pub fn error_text(error: f64) -> String {
    format!(", estimated error {} %", percent(error))
}

/// A part of one with two digits.
fn percent(part: f64) -> String {
    let size = 100.0 * part;
    if size == 0.0 {
        return "0".to_owned();
    }
    let digits = (1.0 - size.abs().log10().floor()).max(0.0) as usize;
    format!("{size:.digits$}")
}

fn describe_values(values: &[(String, f64)], number: fn(f64) -> String) -> String {
    let texts = values
        .iter()
        .map(|(name, value)| format!("{name} = {}", number(*value)));
    texts.collect::<Vec<_>>().join(", ")
}

/// What happens while a model is solved.
enum News {
    Text(String),
    Mesh(Box<MeshView>),
}

fn solve(
    source: &Source,
    signal: &'static AtomicBool,
    (meshes, cutaway): (&Meshes, &dyn Fn() -> Cutaway),
    report: &impl Fn(News),
) -> Result<(Solved, Kept), Problem> {
    /// How often meshes are shown that change in time.
    const PAUSE: Duration = Duration::from_millis(500);
    let start = Instant::now();
    let write = |text: String| report(News::Text(text));
    let Source { text, directory } = source;
    let mut fixed = Values::new();
    let mut time_steps = None;
    if let Some(optimization) = read_optimization(text, &[])? {
        let time_steps = time_steps.insert(TimeSteps::default());
        let mut count = 0;
        let best = optimization.run(|varied| -> Result<_, ModelError> {
            count += 1;
            let values = describe_values(varied, live_number);
            write(format!("Evaluation {count}: {values}"));
            let mut simulation = prepare(text, directory, varied, (signal, meshes))?;
            simulation.share_time_steps(time_steps);
            let (solutions, _) = simulation.run(None, |_| ())?;
            plain_results(&simulation, &solutions)
        })?;
        fixed = best.parameters;
    }
    let sweep = read_sweep(text, &fixed)?;
    let values: Vec<Option<f64>> = match &sweep {
        Some((_, values)) => values.iter().map(|value| Some(*value)).collect(),
        None => vec![None],
    };
    let mut kept = Kept {
        parameter: sweep.map(|(name, _)| name),
        cases: Vec::new(),
        fixed,
        seconds: 0.0,
        states: Vec::new(),
    };
    let mut has_changed = false;
    // Modes are not states that another solution could start from.
    let mut previous = None;
    for value in values {
        let mut overrides = kept.fixed.clone();
        if let (Some(value), Some(name)) = (value, &kept.parameter) {
            overrides.push((name.clone(), value));
        }
        let mut simulation = prepare(text, directory, &overrides, (signal, meshes))?;
        // The results should be those that the optimization has found.
        if let Some(steps) = time_steps.as_ref().filter(|_| value.is_none()) {
            simulation.share_time_steps(steps);
        }
        let unknowns = simulation.problem().dof_count();
        write(match overrides.is_empty() {
            true => format!("Solving: {unknowns} DOF"),
            false => format!("Solving: {}", describe_values(&overrides, number)),
        });
        let mut film = Film::default();
        let mut last_report = Instant::now();
        let mut last_mesh = Instant::now();
        let axes = simulation.axes();
        // The mesh of the model itself is known.
        let count = |mesh: &Mesh| [mesh.cell_count(), mesh.vertices().len()];
        let mut shown = match has_changed {
            false => count(simulation.problem().mesh()),
            true => [0; 2],
        };
        let mut show = |mesh: &Mesh, error: Option<f64>| {
            if count(mesh) != std::mem::replace(&mut shown, count(mesh)) || error.is_some() {
                let view = MeshView::new(mesh.clone(), axes, cutaway());
                report(News::Mesh(Box::new(MeshView { error, ..view })));
                has_changed = true;
            }
        };
        let (solutions, _) = simulation.run(previous.as_ref(), |progress| match progress {
            Progress::Time { time, state, mesh } => {
                // Of a sweep, only the end of each solution is shown.
                if value.is_none() {
                    film.add(state);
                }
                if let Some(mesh) = mesh.filter(|_| last_mesh.elapsed() > PAUSE) {
                    show(mesh, None);
                    last_mesh = Instant::now();
                }
                if last_report.elapsed().as_millis() > 200 {
                    write(format!("t = {} s", live_number(time)));
                    last_report = Instant::now();
                }
            }
            Progress::Replaced(former) => film.change_mesh(*former),
            Progress::Step { number, change } => {
                if last_report.elapsed().as_millis() > 200 {
                    write(format!("Step {number}: change {:.2} %", 100.0 * change));
                    last_report = Instant::now();
                }
            }
            Progress::Refinement {
                mesh, cells, error, ..
            } => {
                show(mesh, error);
                let error = error.map_or(String::new(), error_text);
                write(format!("Refinement: {cells} elements{error}"));
            }
        })?;
        show(simulation.problem().mesh(), None);
        previous = solutions
            .last()
            .and_then(|solution| solution.start().cloned());
        // The last state of a film is the solution as well.
        let is_new = |state: &State| solutions.iter().all(|s| s.state.time != state.time);
        let mut steps = film.states;
        steps.retain(|(state, _)| is_new(state));
        kept.cases.push(Case {
            simulation,
            value,
            steps,
            former: film.former,
            solutions,
        });
    }
    if kept.cases.is_empty() {
        return Err(Problem {
            line: None,
            message: "[sweep] without values".to_owned(),
        });
    }
    kept.seconds = start.elapsed().as_secs_f64();
    Ok((kept.evaluate()?, kept))
}

/// Whether two texts only differ in what is evaluated after the solution.
pub fn has_same_solution(first: &str, second: &str) -> bool {
    let [first, second] = [first, second].map(|text| {
        let lines: Vec<String> = text.lines().map(str::to_owned).collect();
        let mut parts = outline::read(&lines);
        // An optimization depends on results.
        let is_optimized = parts.iter().any(|part| part.path[0] == "optimization");
        parts.retain(|part| is_optimized || !RESULTS.contains(&part.path[0].as_str()));
        let parts = parts.into_iter().map(|part| {
            let items = part.items.into_iter().map(|item| (item.key, item.value));
            (part.path, items.collect::<Vec<_>>())
        });
        parts.collect::<Vec<_>>()
    });
    first == second
}

fn prepare(
    text: &str,
    directory: &Path,
    overrides: &[(String, f64)],
    (signal, meshes): (&'static AtomicBool, &Meshes),
) -> Result<Simulation, ModelError> {
    let mut simulation = Simulation::with_meshes(text, directory, overrides, meshes)?;
    simulation.write_no_files();
    simulation.stop_with(signal);
    Ok(simulation)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn numbers_are_short() {
        let texts = [0.0, 2.0, -12.5, 293.15, 1234567.0, 1e-5].map(number);
        assert_eq!(
            texts,
            ["0", "2", "-12.5", "293.15", "1.23457e6", "1.00000e-5"]
        );
    }
}
