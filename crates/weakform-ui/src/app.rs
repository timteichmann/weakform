//! The application: what it knows, and how its window is arranged.

use std::collections::{HashMap, HashSet};
use std::path::{Path, PathBuf};
use std::time::{Duration, Instant};

use weakform_model::ImportedDrawing;
use weakform_render::{Face, Image, Look, MARK, Picture, View};

use crate::catalog::{self, MATERIALS, PHYSICS};
use crate::change::Draft;
use crate::controls::{CORNER, Entry, Memory, Pointer, Style, Ui, choice_widths, id, width};
use crate::display::{Display, Gallery, Limits};
use crate::editor::Editor;
use crate::export::Content;
use crate::forms::Hint;
use crate::icons::Icon;
use crate::input::{Command, Decoration, Event, Input, Key};
use crate::list::Row;
use crate::messages::{with_labels, with_listed_labels};
use crate::outline::with_value;
use crate::outline::{self, Part, styles};
use crate::paint::{Paint, Rect};
use crate::places::Places;
use crate::popup::{Popup, Purpose};
use crate::quantities::{describe, unit_of_result};
use crate::references::{Picked, References, Target};
use crate::settings;
use crate::sketcher::Sketcher;
use crate::start::Start;
use crate::steady;
use crate::theme::{DARK, LIGHT, Theme, faded};
use crate::tutorial::{Progress, QUANTITY};
use crate::view::{Camera, Exhibit, Pins, Viewer};
use crate::worker::{
    MeshView, Message, PHASES, Problem, Solved, Source, Wish, Worker, error_text, has_same_solution,
};

/// What a new model starts with.
const TEMPLATE: &str = "\
[geometry]
rectangle = 0, 0, 1, 1
";

/// Radius of the corners of the parts of the window.
const PANEL_CORNER: f64 = 10.0;

/// How long the text has to remain the same before it is checked.
const PAUSE: Duration = Duration::from_millis(300);

/// What the picture in the middle shows.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Tab {
    /// Points and curves that can be edited.
    Sketch,
    /// The curves of a drawing file.
    Drawing,
    Mesh,
    /// Any quantity, chosen by the user.
    Quantity,
    /// A picture that the model asks for.
    Plot(usize),
    /// Curves over time or a parameter.
    History(usize),
    /// The text of the model file.
    Text,
}

impl Tab {
    /// Whether it needs a solution.
    pub(crate) fn is_result(self) -> bool {
        matches!(self, Tab::Quantity | Tab::Plot(_) | Tab::History(_))
    }
}

/// What the panel on the left is about.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Page {
    /// What the device looks like.
    Geometry,
    /// What it is made of and what happens in it.
    Physics,
    Mesh,
    /// How it is solved.
    Study,
    /// What is made of the solution.
    Results,
    /// Names that all others can use. It is not one of the steps.
    Definitions,
}

impl Page {
    /// Those that follow each other.
    pub(crate) const ALL: [Page; 5] = [
        Page::Geometry,
        Page::Physics,
        Page::Mesh,
        Page::Study,
        Page::Results,
    ];
    pub(crate) const NAMES: [&str; 5] = ["Geometry", "Physics", "Mesh", "Study", "Results"];

    /// Whether places can be picked there. Others are about all of the model.
    pub(crate) fn has_places(self) -> bool {
        !matches!(self, Page::Study | Page::Definitions)
    }

    /// Whether it describes the model, and not what is done with it.
    pub(crate) fn is_setup(self) -> bool {
        matches!(self, Page::Geometry | Page::Physics | Page::Mesh)
    }

    pub(crate) fn index(self) -> usize {
        self as usize
    }
}

/// What to do after a question about changes that are not saved.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Next {
    New,
    Open,
    /// Write to a file that exists.
    Replace(PathBuf),
    /// The same with what is visible.
    Export(Content, PathBuf),
    Quit,
    Load(PathBuf),
}

/// How good the news are.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Mood {
    Usual,
    Busy,
    Good,
    /// Something is still missing.
    Open,
    Bad,
}

/// What the solver says about a model without physics.
pub(crate) const NO_PHYSICS: &str = "No physics defined";
/// What it says about an empty sketch.
pub(crate) const NO_DOMAIN: &str = "No domain in sketch";

#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) enum Activity {
    Idle,
    Solving(String),
    Failed(Problem),
}

type Edit = Box<dyn FnOnce(&mut Draft)>;

/// The model with all that belongs to it.
pub(crate) struct Model {
    pub editor: Editor,
    pub path: Option<PathBuf>,
    /// The text in the file.
    saved: String,
    directory: PathBuf,
    pub worker: Worker,
    /// The text that was sent to be checked, and when the text changed since then.
    pub checked: String,
    changed: Option<Instant>,
    pub mesh: Option<Box<MeshView>>,
    /// The mesh of the present solution if it is another one.
    pub(crate) refined: Option<Box<MeshView>>,
    /// The outcome whose mesh was asked for last.
    meshed: usize,
    /// Names that formulas could use when the model had no mistakes.
    pub known: Vec<String>,
    pub problem: Option<Problem>,
    /// Since when the text is being checked and meshed.
    pub check_start: Option<Instant>,
    unknowns: usize,
    pub(crate) activity: Activity,
    /// The number of the current solution, or 0.
    task: u64,
    is_stopping: bool,
    /// The room for what is happening.
    busy: steady::Progress,
    started: Instant,
    pub solved: Option<Box<Solved>>,
    /// The text of the model that was solved.
    solved_text: String,
    solving_text: String,
    pub outcome: usize,
    pub quantity: String,
    pub display: Display,
    pub shown: Option<(Wish, Picture)>,
    pub wished: Option<Wish>,
    pub gallery: Gallery,
    /// Why a quantity cannot be shown.
    pub complaint: Option<String>,
    /// Since when the present solution is visible, while all of them follow each other.
    pub playing: Option<Instant>,
    /// The moment of an oscillation that is shown, or nothing for the solution itself.
    pub phase: Option<usize>,
    pub tab: Tab,
    /// Grows with each picture.
    pub number: u64,
    pub viewer: Viewer,
    pub mesh_camera: Camera,
    plot_camera: Camera,
    pub pins: Pins,
    /// Domains or boundaries that were clicked.
    pub picked: Vec<Picked>,
    /// What stands out while the pointer is on something that is about it.
    pub preview: Option<References>,
    /// Sections in the panel of picked places that are open or not, unlike usually.
    pub unfolded: HashMap<String, bool>,
    pub places: Places,
    /// Sections that refer to what is selected in the picture.
    pub referring: Vec<String>,
    /// The derived values among what refers to it.
    pub referring_values: Vec<String>,
    pub popup: Option<Popup>,
    page: Page,
    /// The sections that were selected on the pages when they were left.
    left_sections: [Option<String>; 6],
    /// Sections of which those below are not listed.
    pub folded: HashSet<String>,
    /// The line of the text that has to become visible.
    pub wanted_line: Option<usize>,
    /// The section whose settings are visible.
    pub selected_section: Option<String>,
    /// The selected section if another tab than its own was chosen since. A new picture of it
    /// must not take the place of what the user looks at.
    pub(crate) left_section: Option<String>,
    /// The setting that is explained.
    pub hint: Option<Hint>,
    /// Changes that wait until everything is drawn.
    edits: Vec<Edit>,
    /// The section and entry whose field is edited next.
    pub wanted: Option<(String, String)>,
    /// Height of all settings in the panel.
    pub form_height: f64,
    pub display_height: f64,
    pub list_height: f64,
    pub sketcher: Sketcher,
    /// The content of the drawing file.
    pub drawing: Option<ImportedDrawing>,
    pub drawing_camera: Option<([f64; 2], f64)>,
    left_width: f64,
    right_width: f64,
    bottom_height: f64,
    pub theme: &'static Theme,
    /// Whether choices such as the theme are kept for the next time.
    has_settings: bool,
    /// How the mesh is drawn.
    mesh_look: Look,
    /// Whether another picture of the mesh is on its way.
    pub(crate) is_cutting: bool,
    pub(crate) note: Option<(String, bool)>,
    has_quit: bool,
    decoration: Decoration,
    command: Option<Command>,
    pub start: Start,
    pub start_filter: String,
    /// The present step of a tutorial.
    pub progress: Option<Progress>,
}

/// The program without a window.
pub struct App {
    paint: Paint,
    input: Input,
    memory: Memory,
    model: Model,
}

impl App {
    /// `wake` is called from other threads when a new frame is needed.
    pub fn new(wake: impl Fn() + Send + Sync + Clone + 'static) -> Self {
        let model = Model {
            editor: Editor::new(TEMPLATE),
            path: None,
            saved: Editor::new(TEMPLATE).text(),
            directory: std::env::current_dir().unwrap_or_default(),
            worker: Worker::new(wake),
            checked: String::new(),
            changed: None,
            mesh: None,
            refined: None,
            meshed: 0,
            known: Vec::new(),
            problem: None,
            check_start: None,
            unknowns: 0,
            activity: Activity::Idle,
            task: 0,
            is_stopping: false,
            busy: steady::Progress::default(),
            started: Instant::now(),
            solved: None,
            solved_text: String::new(),
            solving_text: String::new(),
            outcome: 0,
            quantity: String::new(),
            display: Display::default(),
            shown: None,
            wished: None,
            gallery: Gallery::default(),
            playing: None,
            phase: None,
            complaint: None,
            tab: Tab::Mesh,
            number: 0,
            viewer: Viewer::default(),
            mesh_camera: Camera::default(),
            plot_camera: Camera::default(),
            pins: Pins::default(),
            picked: Vec::new(),
            preview: None,
            unfolded: HashMap::new(),
            places: Places::default(),
            referring: Vec::new(),
            referring_values: Vec::new(),
            popup: None,
            page: Page::Geometry,
            left_sections: Default::default(),
            folded: HashSet::new(),
            wanted_line: None,
            selected_section: None,
            left_section: None,
            hint: None,
            edits: Vec::new(),
            wanted: None,
            form_height: 0.0,
            display_height: 0.0,
            list_height: 0.0,
            sketcher: Sketcher::default(),
            drawing: None,
            drawing_camera: None,
            left_width: 330.0,
            right_width: 360.0,
            bottom_height: 150.0,
            theme: &LIGHT,
            has_settings: false,
            is_cutting: false,
            mesh_look: Look {
                has_mesh: true,
                ..Look::default()
            },
            note: None,
            has_quit: false,
            decoration: Decoration::default(),
            command: None,
            start: Start::default(),
            start_filter: String::new(),
            progress: None,
        };
        let mut app = App {
            paint: Paint::new(),
            input: Input::default(),
            memory: Memory::default(),
            model,
        };
        app.model.check();
        app
    }

    /// Uses what the user has chosen before, and keeps later choices.
    pub fn use_settings(&mut self) {
        self.model.has_settings = true;
        self.model.theme = if settings::is_dark() { &DARK } else { &LIGHT };
    }

    /// Shows what a session can begin with.
    pub fn welcome(&mut self) {
        self.model.start.open();
    }

    /// Opens a file, as when it is given on the command line.
    pub fn open(&mut self, path: &Path) {
        self.model.load(path);
    }

    /// Handles what happened since the last frame and draws the next one. `size` is in
    /// pixels, and `scale` is their number per unit of the positions in events.
    pub fn frame(
        &mut self,
        events: impl IntoIterator<Item = Event>,
        size: [usize; 2],
        scale: f64,
    ) -> &Image {
        for event in events {
            if let Event::Dropped(path) = event {
                self.model.ask(Next::Load(path));
                continue;
            }
            // A click has to be seen where it happened, so each one gets its own frame.
            let is_click = matches!(event, Event::Pressed(_) | Event::Released(_));
            self.input.add(event);
            if is_click {
                self.draw(size, scale, true);
            }
        }
        // Controls may change what those before them show, so only the second time counts.
        self.draw(size, scale, true);
        self.draw(size, scale, false);
        self.paint.image()
    }

    fn draw(&mut self, size: [usize; 2], scale: f64, is_silent: bool) {
        let ground = self.model.theme.ground;
        self.paint.begin(size, scale, ground, is_silent);
        self.memory.pointer = Pointer::Arrow;
        let mut ui = Ui {
            paint: &mut self.paint,
            input: &mut self.input,
            memory: &mut self.memory,
            theme: self.model.theme,
            is_enabled: self.model.popup.is_none(),
        };
        self.model.receive();
        self.model.arrange(&mut ui);
        ui.show_suggestions();
        self.model.show_popup(&mut ui);
        self.model.mark_control(&mut ui);
        self.model.apply();
        ui.show_hint();
        ui.finish();
        self.model.watch();
    }

    /// The model as it would be saved.
    pub fn text(&self) -> String {
        self.model.editor.text()
    }

    /// All visible texts and the names of all signs, with a place on each of them. This is
    /// what a program needs that uses the interface instead of a person.
    pub fn texts(&self) -> &[(String, [f64; 2])] {
        &self.paint.texts
    }

    /// Whether a frame is needed soon although nothing happened.
    pub fn is_waiting(&self) -> bool {
        self.model.changed.is_some()
            || self.model.viewer.is_waiting()
            || self.model.playing.is_some()
    }

    /// Whether something runs in the background.
    pub fn is_busy(&self) -> bool {
        let model = &self.model;
        matches!(model.activity, Activity::Solving(_))
            || model.wished.is_some()
            || model.check_start.is_some()
    }

    pub fn pointer(&self) -> Pointer {
        self.memory.pointer
    }

    /// Text that was copied since the last call.
    pub fn take_copied(&mut self) -> Option<String> {
        self.memory.clipboard.copied.take()
    }

    /// Whether the content of the clipboard is wanted, as [`Event::Pasted`].
    pub fn wants_clipboard(&mut self) -> bool {
        std::mem::take(&mut self.memory.clipboard.is_requested)
    }

    pub fn title(&self) -> String {
        let mark = if self.model.is_changed() { "*" } else { "" };
        format!("{mark}{} – Weakform", self.model.name())
    }

    /// Tells what the window lacks.
    pub fn set_decoration(&mut self, decoration: Decoration) {
        self.model.decoration = decoration;
    }

    /// What the window has to do since the last call.
    pub fn take_command(&mut self) -> Option<Command> {
        self.model.command.take()
    }

    /// Asks to end the program, which may lead to a question about changes.
    pub fn quit(&mut self) {
        self.model.ask(Next::Quit);
    }

    pub fn has_quit(&self) -> bool {
        self.model.has_quit
    }
}

impl Model {
    fn is_changed(&self) -> bool {
        self.editor.text() != self.saved
    }

    /// Whether the model is in a file as it is.
    pub fn is_saved(&self) -> bool {
        self.path.is_some() && !self.is_changed()
    }

    /// Whether the solution belongs to the model as it is.
    pub fn has_current_solution(&self) -> bool {
        self.solved.is_some() && has_same_solution(&self.solved_text, &self.editor.text())
    }

    pub fn name(&self) -> String {
        let name = self.path.as_ref().and_then(|path| path.file_name());
        name.map_or("Untitled".to_owned(), |name| {
            name.to_string_lossy().into_owned()
        })
    }

    fn source(&self) -> Source {
        Source {
            text: self.editor.text(),
            directory: self.directory.clone(),
        }
    }

    fn check(&mut self) {
        let source = self.source();
        self.checked.clone_from(&source.text);
        self.changed = None;
        self.check_start = Some(Instant::now());
        self.worker.check(source);
    }

    /// Checks the text when it has changed.
    fn watch(&mut self) {
        if self.editor.text() == self.checked {
            self.changed = None;
            return;
        }
        let since = *self.changed.get_or_insert_with(Instant::now);
        if since.elapsed() > PAUSE {
            self.check();
        }
    }

    /// Starts over with another text.
    pub fn reset(&mut self, text: &str) {
        self.worker.stop();
        self.start.is_open = false;
        self.progress = None;
        self.editor = Editor::new(text);
        self.saved = self.editor.text();
        self.mesh = None;
        self.refined = None;
        self.known.clear();
        self.problem = None;
        self.solved = None;
        self.solving_text.clear();
        self.shown = None;
        self.wished = None;
        self.gallery.clear();
        self.display = Display::default();
        self.playing = None;
        self.phase = None;
        self.pins = Pins::default();
        self.activity = Activity::Idle;
        self.task = 0;
        self.tab = Tab::Mesh;
        self.outcome = 0;
        self.quantity.clear();
        self.unfolded.clear();
        self.picked.clear();
        self.selected_section = None;
        self.page = Page::Geometry;
        self.left_sections = Default::default();
        self.folded.clear();
        self.edits.clear();
        self.wanted = None;
        self.sketcher = Sketcher::default();
        self.drawing = None;
        self.drawing_camera = None;
        self.mesh_camera = Camera::default();
        self.plot_camera = Camera::default();
        self.note = None;
        self.check();
    }

    /// Starts a new model with the geometry of a file.
    fn import(&mut self, path: &Path, key: &str) {
        let path = std::path::absolute(path).unwrap_or(path.to_owned());
        self.directory = path.parent().map(Path::to_owned).unwrap_or_default();
        self.path = None;
        let name = path.file_name().unwrap_or_default().to_string_lossy();
        let has_unit = matches!(key, "step" | "dxf" | "foam");
        let unit = if has_unit { "" } else { "unit = 0.001\n" };
        let entry = with_value(key, &name);
        self.reset(&format!("[geometry]\n{entry}\n{unit}"));
        // It would be a pity to lose it, and it has no file of its own.
        self.saved.clear();
        self.selected_section = Some("geometry".to_owned());
        if !has_unit {
            let text = "Unit not specified in file: mm assumed";
            self.note = Some((text.to_owned(), true));
        }
    }

    /// Opens a model, or a new one for a file with a geometry.
    pub fn load(&mut self, path: &Path) {
        if let Some(key) = catalog::geometry_key(path).filter(|_| path.is_file()) {
            self.import(path, key);
            return;
        }
        match std::fs::read_to_string(path) {
            Ok(text) => {
                let path = std::path::absolute(path).unwrap_or(path.to_owned());
                self.directory = path.parent().map(Path::to_owned).unwrap_or_default();
                self.remember(&path);
                self.path = Some(path);
                self.reset(&text);
            }
            Err(error) => {
                let text = format!("Open failed: {}: {error}", path.display());
                self.note = Some((text, false));
            }
        }
    }

    /// Writes the model to its file and returns whether that worked.
    pub fn save(&mut self, path: Option<PathBuf>) -> bool {
        let Some(path) = path.or_else(|| self.path.clone()) else {
            self.popup = Some(Popup::save(
                &self.directory,
                Purpose::Save,
                "untitled.model",
            ));
            return false;
        };
        let text = self.editor.text();
        match std::fs::write(&path, &text) {
            Ok(()) => {
                self.note = Some((format!("Saved: {}", path.display()), true));
                self.directory = path.parent().map(Path::to_owned).unwrap_or_default();
                self.remember(&path);
                self.path = Some(path);
                self.saved = text;
                self.check();
                true
            }
            Err(error) => {
                let text = format!("Save failed: {}: {error}", path.display());
                self.note = Some((text, false));
                false
            }
        }
    }

    /// Offers a file on the next start page.
    fn remember(&self, path: &Path) {
        if self.has_settings {
            settings::remember_file(path);
        }
    }

    /// Does something that loses the current text, after a question if it is needed.
    pub fn ask(&mut self, next: Next) {
        if self.is_changed() {
            self.popup = Some(Popup::question(next));
        } else {
            self.proceed(next);
        }
    }

    pub fn proceed(&mut self, next: Next) {
        self.popup = None;
        match next {
            Next::New => {
                self.path = None;
                self.reset(TEMPLATE);
                self.start.open();
            }
            Next::Open => self.popup = Some(Popup::files(&self.directory, Purpose::Open, "")),
            Next::Replace(path) => {
                self.save(Some(path));
            }
            Next::Export(content, path) => self.export(content, &path),
            Next::Quit => self.has_quit = true,
            Next::Load(path) => self.load(&path),
        }
    }

    /// Changes the model when everything is drawn.
    pub fn edit(&mut self, change: impl FnOnce(&mut Draft) + 'static) {
        self.edits.push(Box::new(change));
    }

    /// Makes the changes that waited, which are undone together.
    fn apply(&mut self) {
        if self.edits.is_empty() {
            return;
        }
        let mut draft = self.draft();
        for change in std::mem::take(&mut self.edits) {
            change(&mut draft);
        }
        self.accept_draft(draft);
        let parts = self.parts();
        let is_there = |name: &mut String| parts.iter().all(|part| part.name() != *name);
        self.selected_section.take_if(is_there);
    }

    pub fn solve(&mut self) {
        if matches!(self.activity, Activity::Solving(_)) {
            return;
        }
        let source = self.source();
        self.solving_text.clone_from(&source.text);
        self.activity = Activity::Solving("Initializing".to_owned());
        self.started = Instant::now();
        self.note = None;
        // The old solution can no longer be asked for pictures.
        self.wished = None;
        self.playing = None;
        self.phase = None;
        self.is_stopping = false;
        if self.refined.take().is_some() {
            self.number += 1;
        }
        self.task = self.worker.solve(source);
    }

    /// Takes the messages of the threads.
    fn receive(&mut self) {
        while let Ok(message) = self.worker.messages.try_recv() {
            match message {
                Message::Checked {
                    source,
                    view,
                    drawing,
                    problem,
                    unknowns,
                } => {
                    // Another text is being checked by now.
                    if source.text != self.checked || source.directory != self.directory {
                        continue;
                    }
                    self.check_start = None;
                    self.problem = problem;
                    self.unknowns = unknowns;
                    // New plots and derived values do not need another solution.
                    if self.problem.is_none()
                        && self.solved.is_some()
                        && self.activity == Activity::Idle
                        && self.solved_text != source.text
                        && has_same_solution(&self.solved_text, &source.text)
                    {
                        self.worker.evaluate(source);
                    }
                    let curves = |drawing: &Option<ImportedDrawing>| {
                        drawing.as_ref().map(|drawing| drawing.curves.clone())
                    };
                    let is_new = curves(&drawing) != curves(&self.drawing);
                    self.drawing = drawing;
                    if is_new {
                        self.drawing_camera = None;
                    }
                    if is_new && view.is_none() && self.has_tab(Tab::Drawing) {
                        self.tab = Tab::Drawing;
                    }
                    if let Some(view) = &view
                        && (!view.quantities.is_empty() || self.lacks_physics())
                    {
                        self.known.clone_from(&view.quantities);
                    }
                    if let Some(mut view) = view {
                        if let Some(old) = &self.mesh {
                            view.show_shared(old.is_shared);
                            // With a mistake, nobody knows better ones.
                            if self.problem.is_some() {
                                view.couplings.clone_from(&old.couplings);
                                view.inactive.clone_from(&old.inactive);
                            }
                        }
                        self.mesh = Some(view);
                        self.number += 1;
                    }
                    if !has_same_solution(&self.solving_text, &self.checked) {
                        self.refined = None;
                    }
                }
                Message::Progress(number, text) => {
                    if number == self.task && !self.is_stopping {
                        self.activity = Activity::Solving(text);
                    }
                }
                Message::Refined(number, view) => {
                    let text = self.editor.text();
                    if number == self.task && has_same_solution(&self.solving_text, &text) {
                        let mut view = view;
                        if let Some(old) = self.refined.as_ref().or(self.mesh.as_ref()) {
                            view.show_shared(old.is_shared);
                        }
                        self.refined = Some(view);
                        self.number += 1;
                    }
                }
                Message::Failed(number, problem) => {
                    let was_stopped = problem.message.ends_with("Stopped");
                    if number != self.task {
                        continue;
                    }
                    self.activity = Activity::Idle;
                    self.solved = None;
                    self.shown = None;
                    if was_stopped {
                        self.note = Some(("Stopped".to_owned(), true));
                    } else {
                        self.activity = Activity::Failed(problem);
                    }
                }
                Message::Solved(number, solved) => {
                    if number != self.task {
                        continue;
                    }
                    self.activity = Activity::Idle;
                    self.accept(solved);
                    self.picked.clear();
                    if self.tab != Tab::Text && self.page != Page::Results {
                        self.show_page(Page::Results);
                        self.selected_section = self.section_of(self.tab);
                    }
                }
                Message::Evaluated(source, solved) => {
                    let is_current =
                        source.text == self.editor.text() && self.activity == Activity::Idle;
                    if let Some(solved) = solved.filter(|_| is_current && self.solved.is_some()) {
                        let (outcome, tab) = (self.outcome, self.tab);
                        let shown = self.shown.take();
                        self.solving_text = source.text;
                        self.accept(solved);
                        self.outcome = outcome;
                        // The old picture remains until there is a new one.
                        self.shown = shown.map(|(wish, picture)| {
                            let outcome = usize::MAX;
                            (Wish { outcome, ..wish }, picture)
                        });
                        let chosen = self.selected_section.as_deref();
                        let chosen =
                            chosen.filter(|&name| self.left_section.as_deref() != Some(name));
                        let chosen = chosen.and_then(|name| self.tab_of(name));
                        let wanted = chosen.unwrap_or(tab);
                        if self.has_tab(wanted) {
                            self.tab = wanted;
                        }
                    }
                }
                Message::Redrawn(redrawn) => {
                    self.is_cutting = false;
                    let mesh = self.refined.as_mut().or(self.mesh.as_mut());
                    if mesh.is_some_and(|mesh| mesh.redraw(*redrawn)) {
                        self.number += 1;
                    }
                }
                Message::Shown(wish, picture) => {
                    if self.wished.as_ref() != Some(&wish) {
                        continue;
                    }
                    self.wished = None;
                    let picture = picture.map(|picture| *picture);
                    self.take_picture(wish, picture.map_err(|problem| problem.message));
                }
            }
        }
    }

    /// Replaces the name of a quantity in the title of a picture by its meaning.
    pub fn name_picture(&self, picture: &mut Picture) {
        let title = match picture {
            Picture::Scene(scene) => &mut scene.title,
            Picture::Curves(curves) => &mut curves.title,
        };
        if let Some((label, unit)) = describe(title, &self.species()) {
            *title = format!("{label} [{unit}]");
        }
    }

    /// Adds units to numbers that are plain quantities.
    fn add_units(&self, solved: &mut Solved) {
        let lines: Vec<String> = self.solving_text.lines().map(str::to_owned).collect();
        let parts = outline::read(&lines);
        let species = self.species();
        let results = parts.iter().filter(|part| part.name() == "results");
        let dimension = if self.is_axisymmetric() {
            3
        } else {
            self.dimension()
        };
        for item in results.flat_map(|part| &part.items) {
            let Some(unit) = unit_of_result(&item.value, dimension, &species) else {
                continue;
            };
            for outcome in &mut solved.outcomes {
                for (name, value) in &mut outcome.results {
                    if *name == item.key {
                        *value += &format!(" {unit}");
                    }
                }
            }
        }
    }

    fn accept(&mut self, mut solved: Box<Solved>) {
        self.add_units(&mut solved);
        for outcome in &mut solved.outcomes {
            for picture in &mut outcome.pictures {
                self.name_picture(picture);
            }
        }
        solved.align();
        let last = solved.outcomes.len() - 1;
        self.outcome = match solved.outcomes[last].name.starts_with("t = ") {
            true => last,
            false => 0,
        };
        self.meshed = last;
        self.solved_text.clone_from(&self.solving_text);
        if !solved.quantities.contains(&self.quantity) {
            self.quantity = solved.quantities.first().cloned().unwrap_or_default();
            self.display.is_deformed = solved.can_deform && solved.moves_everywhere;
        }
        self.display.is_deformed &= solved.can_deform;
        self.number += 1;
        self.shown = None;
        self.gallery.clear();
        self.complaint = None;
        let has_plots = !solved.outcomes[self.outcome].pictures.is_empty();
        let has_histories = !solved.histories.is_empty();
        self.solved = Some(solved);
        if matches!(self.tab, Tab::Mesh | Tab::Sketch | Tab::Drawing) || !self.has_tab(self.tab) {
            self.tab = if has_plots {
                Tab::Plot(0)
            } else if has_histories {
                Tab::History(0)
            } else {
                Tab::Quantity
            };
        }
    }

    /// Where the plot or graph of a section is shown.
    pub(crate) fn tab_of(&self, section: &str) -> Option<Tab> {
        let parts = self.parts();
        let part = parts.iter().find(|part| part.name() == section)?;
        let is_plot = |part: &&Part| part.path[0] == "plot";
        let is_history = |part: &&Part| {
            part.path[0] == "graph" && part.items.iter().any(|item| item.key == "results")
        };
        let is_line = |part: &&Part| part.path[0] == "graph" && !is_history(part);
        let before = || parts.iter().take_while(|other| other.line < part.line);
        match () {
            () if is_plot(&part) => Some(Tab::Plot(before().filter(is_plot).count())),
            () if is_history(&part) => Some(Tab::History(before().filter(is_history).count())),
            () if is_line(&part) => {
                let plots = parts.iter().filter(is_plot).count();
                Some(Tab::Plot(plots + before().filter(is_line).count()))
            }
            () => None,
        }
    }

    pub fn has_tab(&self, tab: Tab) -> bool {
        let solved = self.solved.as_deref();
        match tab {
            Tab::Mesh | Tab::Text => true,
            Tab::Sketch => self.has_sketch(),
            Tab::Drawing => self.drawing.is_some(),
            Tab::Quantity => solved.is_some_and(|solved| !solved.quantities.is_empty()),
            Tab::Plot(index) => {
                solved.is_some_and(|solved| index < solved.outcomes[self.outcome].pictures.len())
            }
            Tab::History(index) => solved.is_some_and(|solved| index < solved.histories.len()),
        }
    }

    fn has_sketch(&self) -> bool {
        self.parts().iter().any(|part| part.name() == "sketch")
    }

    fn arrange(&mut self, ui: &mut Ui) {
        const GAP: f64 = 8.0;
        // What was pressed keeps standing out until it is selected.
        if !ui.input.is_holding() {
            self.preview = None;
        }
        if let Some(target) = ui.memory.pointed.take() {
            self.point_at(ui, self.places_of_target(target));
        }
        let is_free = self.popup.is_none();
        // What is being typed counts for commands as well.
        let is_command = |event: &Event| match event {
            Event::Key(Key::Function(5), _) => true,
            Event::Key(Key::Letter('s'), modifiers) => modifiers.control,
            _ => false,
        };
        if is_free && ui.input.typed.iter().any(is_command) {
            ui.memory.focus = None;
        }
        let mut area = ui.paint.area();
        let bar = area.take_top(50.0);
        self.top_bar(ui, bar);
        area = area.inset(GAP);
        area.top -= GAP;
        if self.start.is_open {
            self.start_page(ui, area);
            if is_free {
                self.shortcuts(ui);
            }
            return;
        }
        let smallest = 380.0;
        // Without room for three columns, settings are below the sections.
        let is_narrow = area.width() < 900.0;
        let mut right = None;
        let right_width = if is_narrow { 0.0 } else { self.right_width };
        let most = (area.width() - right_width - smallest).max(200.0);
        let mut left = area.take_left(self.left_width.clamp(200.0, most));
        let has_choice = self.shown_section().is_some() || !self.picked.is_empty();
        if is_narrow && has_choice {
            let panel = left.take_bottom(0.55 * left.height());
            left.take_bottom(GAP);
            self.right_panel(ui, panel);
        }
        let divider = area.take_left(GAP);
        if !is_narrow {
            let most = (area.width() - smallest).max(200.0);
            let panel = area.take_right(self.right_width.clamp(200.0, most));
            right = Some((panel, area.take_right(GAP)));
        }
        let bottom_room = (0.6 * area.height()).min(area.height() - 250.0).max(60.0);
        let bottom = area.take_bottom(self.bottom_height.clamp(60.0, bottom_room));
        let floor = area.take_bottom(GAP);
        self.left_panel(ui, left);
        if let Some((panel, _)) = right {
            self.right_panel(ui, panel);
        }
        self.bottom_panel(ui, bottom);
        let picture = self.tutorial_card(ui, area);
        self.middle(ui, picture);
        self.left_width += ui.divider(id("left"), divider, true);
        self.bottom_height -= ui.divider(id("bottom"), floor, false);
        if let Some((_, divider)) = right {
            self.right_width -= ui.divider(id("right"), divider, true);
        }
        if is_free {
            self.shortcuts(ui);
        }
    }

    fn shortcuts(&mut self, ui: &mut Ui) {
        self.apply();
        let is_shifted = ui.input.modifiers.shift;
        if ui.input.take_key(Key::Letter('o'), true) {
            self.ask(Next::Open);
        }
        if ui.input.take_key(Key::Letter('n'), true) {
            self.ask(Next::New);
        }
        // On the start page there is nothing to save, undo or solve.
        if self.start.is_open {
            return;
        }
        if ui.input.take_key(Key::Letter('s'), true) {
            if is_shifted {
                let name = self.name();
                self.popup = Some(Popup::save(&self.directory, Purpose::Save, &name));
            } else {
                self.save(None);
            }
        }
        if ui.input.take_key(Key::Letter('z'), true) {
            let _ = match is_shifted {
                true => self.editor.redo(),
                false => self.editor.undo(),
            };
        }
        if ui.input.take_key(Key::Letter('y'), true) {
            self.editor.redo();
        }
        if ui.input.take_key(Key::Function(5), false) {
            self.solve_or_explain();
        }
    }

    fn top_bar(&mut self, ui: &mut Ui, bar: Rect) {
        let theme = ui.theme;
        let mut row = Rect {
            left: bar.left + 14.0,
            right: bar.right - 10.0,
            top: bar.top + 9.0,
            bottom: bar.bottom - 9.0,
        };
        // Everything between the buttons moves the window. They come later and get the
        // clicks above them.
        if self.decoration.is_needed {
            self.drag_window(ui, bar);
            let mut button = |ui: &mut Ui, icon: Icon, hint: &str| {
                let place = row.take_right(34.0).inset(1.0);
                ui.tool_button(id(("window", hint)), place, icon, hint, true)
            };
            let (icon, hint) = match self.decoration.is_maximized {
                true => (Icon::Restore, "Restore"),
                false => (Icon::Maximize, "Maximize"),
            };
            if button(ui, Icon::Cross, "Close") {
                self.ask(Next::Quit);
            }
            if button(ui, icon, hint) {
                self.command = Some(Command::Maximize);
            }
            if button(ui, Icon::Minimize, "Minimize") {
                self.command = Some(Command::Minimize);
            }
            row.take_right(10.0);
        }
        let logo = row.take_left(28.0);
        let logo = Rect::new(logo.left, logo.middle()[1] - 14.0, 28.0, 28.0);
        ui.paint.fill_round(logo, 8.0, theme.accent);
        ui.paint.logo(logo);
        row.take_left(10.0);
        if bar.width() > 800.0 {
            let name = row.take_left(78.0);
            ui.title("Weakform", name, theme.ink);
        }
        let mut tool = |ui: &mut Ui, icon: Icon, hint: &str, is_possible: bool| {
            let place = row.take_left(34.0).inset(1.0);
            ui.tool_button(id(("top", hint)), place, icon, hint, is_possible)
        };
        if tool(ui, Icon::New, "New (Ctrl+N)", true) {
            self.ask(Next::New);
        }
        if tool(ui, Icon::Open, "Open (Ctrl+O)", true) {
            self.ask(Next::Open);
        }
        let has_model = !self.start.is_open;
        if tool(
            ui,
            Icon::Save,
            "Save (Ctrl+S), Save As (Ctrl+Shift+S)",
            has_model,
        ) {
            self.save(None);
        }
        if tool(
            ui,
            Icon::Undo,
            "Undo (Ctrl+Z)",
            has_model && self.editor.can_undo(),
        ) {
            self.editor.undo();
        }
        if tool(
            ui,
            Icon::Redo,
            "Redo (Ctrl+Y)",
            has_model && self.editor.can_redo(),
        ) {
            self.editor.redo();
        }
        let place = row.take_right(34.0).inset(1.0);
        let (icon, hint) = match std::ptr::eq(self.theme, &raw const DARK) {
            true => (Icon::Sun, "Light Theme"),
            false => (Icon::Moon, "Dark Theme"),
        };
        if ui.tool_button(id("theme"), place, icon, hint, true) {
            let is_dark = icon == Icon::Moon;
            self.theme = if is_dark { &DARK } else { &LIGHT };
            if self.has_settings {
                settings::remember_theme(is_dark);
            }
        }
        if !has_model {
            return;
        }
        row.take_right(6.0);
        let place = row.take_right(96.0);
        if let Activity::Solving(_) = self.activity {
            if ui.sign_button(id("stop"), place, Some(Icon::Stop), "Stop", Style::Normal) {
                self.worker.stop();
                self.is_stopping = true;
                self.activity = Activity::Solving("Stopping".to_owned());
            }
        } else if ui.sign_button(
            id("solve"),
            place,
            Some(Icon::Play),
            "Solve",
            Style::Primary,
        ) {
            self.solve_or_explain();
        }
        row.take_right(10.0);
        self.show_status(ui, &mut row);
        row.take_left(16.0);
        if row.width() > 60.0 {
            ui.title(&self.name(), row, theme.ink);
            let used = weakform_render::text_width(&self.name(), 9.5, Face::Strong) + 10.0;
            row.take_left(used);
            if self.is_changed() && row.width() > 40.0 {
                ui.short_label("Modified", row, theme.faint);
            }
        }
    }

    /// Lets the pointer move the window at its upper edge.
    fn drag_window(&mut self, ui: &mut Ui, bar: Rect) {
        const FAR: f64 = 4.0;
        let response = ui.touch(id("window"), bar);
        let is_over = ui.is_over(bar);
        self.command = if is_over && ui.input.is_double {
            Some(Command::Maximize)
        } else if is_over && ui.input.pressed[2] {
            Some(Command::Menu)
        } else if response.is_held && ui.input.travelled > FAR {
            ui.memory.active = None;
            Some(Command::Move)
        } else {
            self.command
        };
    }

    /// Tells what happens, on a colored ground if it matters.
    fn show_status(&mut self, ui: &mut Ui, row: &mut Rect) {
        let theme = ui.theme;
        let (text, mood) = self.status();
        let (color, ground, icon) = match mood {
            Mood::Usual => (theme.soft, None, None),
            Mood::Busy => (theme.accent, Some(theme.selected), Some(Icon::Clock)),
            Mood::Good => (theme.good, Some(theme.good_surface), Some(Icon::Check)),
            Mood::Open => {
                let color = theme.kinds[1];
                (color, Some(faded(color, theme.panel)), None)
            }
            Mood::Bad => (theme.error, Some(theme.error_surface), Some(Icon::Warning)),
        };
        let sign = if icon.is_some() { 20.0 } else { 0.0 };
        if mood != Mood::Busy {
            self.busy = steady::Progress::default();
        }
        let steady = (mood == Mood::Busy).then(|| self.busy.follow(&text));
        let room = steady.map_or_else(|| width(&text), |(_, width)| width);
        let needed = room + 24.0 + sign;
        let place = row.take_right(needed.min(0.6 * row.width()));
        let mut place = Rect {
            top: place.middle()[1] - 13.0,
            bottom: place.middle()[1] + 13.0,
            ..place
        };
        if let Some(ground) = ground {
            ui.paint.fill_round(place, 13.0, ground);
        }
        place.take_left(11.0);
        place.right -= 9.0;
        if let Some(icon) = icon {
            let sign = place.take_left(sign);
            let [x, y] = sign.middle();
            ui.paint.icon(icon, [x - 3.0, y], 15.0, color);
        }
        match steady {
            Some((columns, _)) => ui.steady_label(&text, columns, place, (color, Face::Normal)),
            None => ui.short_label(&text, place, color),
        }
    }

    fn status(&self) -> (String, Mood) {
        if let Activity::Solving(text) = &self.activity {
            let seconds = self.started.elapsed().as_secs();
            return (format!("{text} ({seconds} s)"), Mood::Busy);
        }
        if let Some((note, is_good)) = &self.note {
            return (note.clone(), if *is_good { Mood::Good } else { Mood::Bad });
        }
        let elapsed = self.check_start.map(|start| start.elapsed().as_secs_f64());
        if let Some(elapsed) = elapsed.filter(|elapsed| *elapsed > 0.4) {
            return (format!("Meshing ({elapsed:.0} s)"), Mood::Busy);
        }
        if self.lacks_physics() {
            return (NO_PHYSICS.to_owned(), Mood::Usual);
        }
        if self
            .problem
            .as_ref()
            .is_some_and(|p| p.message == NO_DOMAIN)
        {
            return (NO_DOMAIN.to_owned(), Mood::Usual);
        }
        if let Some(problem) = self.trouble().filter(|_| self.problem.is_some()) {
            if self.is_incomplete(problem) {
                return ("Input required".to_owned(), Mood::Open);
            }
            return ("1 error".to_owned(), Mood::Bad);
        }
        if let Some(solved) = &self.solved {
            if self.solved_text == self.editor.text() {
                let text = match solved.seconds {
                    short if short < 0.1 => format!("Solution time: {:.0} ms", 1000.0 * short),
                    seconds => format!("Solution time: {seconds:.1} s"),
                };
                return (text, Mood::Good);
            }
            return ("Solution outdated".to_owned(), Mood::Usual);
        }
        let mut text = match &self.mesh {
            Some(mesh) => format!("{} elements", mesh.cells),
            None => "No mesh".to_owned(),
        };
        if self.unknowns > 0 {
            text += &format!(", {} DOF", self.unknowns);
        }
        (text, Mood::Usual)
    }

    /// Whether the text that was checked last is no valid model.
    pub fn has_mistakes(&self) -> bool {
        self.problem.is_some()
    }

    /// What is wrong, with the current text first.
    pub fn trouble(&self) -> Option<&Problem> {
        // A model without physics or shape is not wrong, but only begun.
        let problem = self.problem.as_ref();
        let problem = problem.filter(|problem| !Model::is_begun(&problem.message));
        match &self.activity {
            _ if problem.is_some() => problem,
            Activity::Failed(problem) => Some(problem),
            _ => None,
        }
    }

    /// Names for a choice of one of several views, below which is a line.
    fn tabs(ui: &mut Ui, area: Rect, names: &[String], selected: usize) -> Option<usize> {
        const MARGIN: f64 = 12.0;
        let theme = ui.theme;
        let mut row = area;
        row.take_left(4.0);
        let mut result = None;
        let needed = |name: &String| width(name) + 2.0 * MARGIN;
        // Without enough room, only the longest names are shortened.
        let mut widths: Vec<f64> = names.iter().map(needed).collect();
        widths.sort_by(f64::total_cmp);
        let mut room = row.width();
        let mut most = f64::INFINITY;
        for (index, width) in widths.iter().enumerate() {
            let share = room / (widths.len() - index) as f64;
            if *width > share {
                most = share;
                break;
            }
            room -= width;
        }
        for (index, name) in names.iter().enumerate() {
            let tab = row.take_left(needed(name).min(most));
            let response = ui.touch(id(("tab", area.left as i64, index)), tab);
            if response.is_clicked {
                result = Some(index);
            }
            let color = match (index == selected, response.is_hovered) {
                (true, _) => theme.ink,
                (false, true) => theme.ink,
                _ => theme.soft,
            };
            if index == selected {
                let line = Rect::new(tab.left + 8.0, tab.bottom - 2.5, tab.width() - 16.0, 2.5);
                ui.paint.fill_round(line, 1.25, theme.accent);
            }
            let text = Rect {
                left: tab.left + MARGIN,
                right: tab.right - (MARGIN - 1.0),
                ..tab
            };
            ui.short_label(name, text, color);
        }
        result
    }

    /// The ground of a part of the window.
    pub(crate) fn panel(ui: &mut Ui, area: Rect) {
        ui.paint.panels.push(area);
        ui.paint
            .frame(area, PANEL_CORNER, ui.theme.edge, ui.theme.panel);
    }

    fn left_panel(&mut self, ui: &mut Ui, area: Rect) {
        Self::panel(ui, area);
        let mut area = area.inset(1.0);
        self.definitions_row(ui, area.take_top(38.0));
        let head = area.take_top(46.0).inset(8.0);
        let names = Page::ALL.map(|page| {
            let count = self.referring_count(page);
            (Page::NAMES[page.index()], count)
        });
        if let Some(index) = ui.choices(id("mode"), head, &names, self.page.index()) {
            let page = Page::ALL[index];
            if page != self.page && names[index].1 > 0 {
                self.pick_chosen();
            }
            self.show_page(page);
        }
        self.mark_page(ui, head);
        area.bottom -= 6.0;
        if let Some(problem) = self.trouble().cloned() {
            self.show_problem(ui, &mut area, problem);
        }
        self.section_list(ui, area);
    }

    fn text_view(&mut self, ui: &mut Ui, mut area: Rect) {
        let mark = self.trouble().and_then(|problem| problem.line);
        let theme = ui.theme;
        area.bottom -= 6.0;
        let colors = |line: &str| styles(line, theme);
        if let Some(line) = self.wanted_line.take() {
            let top = line as f64 * 18.0;
            ui.show(id("text"), area, [top - 60.0, top + 80.0]);
        }
        ui.text_area(id("text"), area, &mut self.editor, colors, mark);
    }

    pub fn page(&self) -> Page {
        self.page
    }

    /// Each page keeps its own selection. The picture shows what the page is about.
    pub fn show_page(&mut self, page: Page) {
        if page == self.page {
            return;
        }
        self.left_sections[self.page.index()] = self.selected_section.take();
        self.page = page;
        let parts = self.parts();
        let is_there = |name: &String| {
            parts.iter().any(|part| part.name() == *name) || self.coupling(name).is_some()
        };
        let left = self.left_sections[page.index()].clone();
        self.selected_section = left.filter(is_there);
        self.left_sections[page.index()] = None;
        // What was picked has settings and results. A study is about all of the model.
        if page.has_places() && !self.picked.is_empty() {
            self.selected_section = None;
        }
        match page {
            _ if page.is_setup() && self.tab.is_result() => self.tab = Tab::Mesh,
            // Places are picked there.
            Page::Physics | Page::Mesh if matches!(self.tab, Tab::Sketch | Tab::Drawing) => {
                self.tab = Tab::Mesh;
            }
            Page::Results if !self.tab.is_result() && self.tab != Tab::Text => {
                let own = self.selected_section.as_deref();
                let own = own.and_then(|name| self.tab_of(name));
                let tab = own.unwrap_or(Tab::Quantity);
                if self.has_tab(tab) {
                    self.tab = tab;
                }
            }
            _ => {}
        }
    }

    /// Shows the settings of a section.
    pub fn select(&mut self, section: String) {
        let parts = self.parts();
        if let Some(part) = parts.iter().find(|part| part.name() == section) {
            self.show_page(self.page_of(part));
        } else if self.coupling(&section).is_some() {
            self.show_page(Page::Physics);
        }
        self.show_mesh_of(&section);
        // Those of an optimization are below each other.
        self.left_section = None;
        self.selected_section = Some(match section.starts_with("optimization.") {
            true => section.split('.').next().unwrap_or("").to_owned(),
            _ => section,
        });
        self.picked.clear();
    }

    /// Puts a dot at the name of the page on which something is wrong.
    fn mark_page(&self, ui: &mut Ui, head: Rect) {
        let mistake = self
            .trouble()
            .filter(|problem| !self.is_incomplete(problem));
        let Some(line) = mistake.and_then(|problem| problem.line) else {
            return;
        };
        let parts = self.parts();
        let part = parts.iter().find(|p| (p.line..p.end).contains(&line));
        let Some(page) = part.map(|part| self.page_of(part)) else {
            return;
        };
        if page == Page::Definitions {
            return;
        }
        let names = Page::NAMES.map(|name| (name, 0));
        let widths = choice_widths(&names, head.width() - 6.0);
        let right = head.left + 3.0 + widths[..=page.index()].iter().sum::<f64>();
        let dot = Rect::new(right - 11.0, head.top + 6.0, 6.0, 6.0);
        ui.paint.fill_round(dot, 3.0, ui.theme.error);
    }

    /// Whether the model is not wrong, but only begun.
    fn lacks_physics(&self) -> bool {
        let is_physics = |part: &Part| catalog::is_physics(&part.path);
        let is_missing = |problem: &Problem| problem.message == NO_PHYSICS;
        self.problem.as_ref().is_some_and(is_missing)
            && self.mesh.is_some()
            && !self.parts().iter().any(is_physics)
    }

    /// Shows what is wrong. A click leads to the line.
    fn show_problem(&mut self, ui: &mut Ui, area: &mut Rect, problem: Problem) {
        const SIGN: f64 = 26.0;
        let theme = ui.theme;
        let (color, ground) = match self.is_incomplete(&problem) {
            true => (theme.kinds[1], faded(theme.kinds[1], theme.panel)),
            false => (theme.error, theme.error_surface),
        };
        let icon = Icon::Warning;
        let text = match problem.line {
            _ if self.tab != Tab::Text => self.labelled_problem(&problem),
            Some(line) => format!("Line {}: {}", line + 1, problem.message),
            None => problem.message.clone(),
        };
        let room = area.width() - 16.0 - 20.0 - SIGN;
        let lines = crate::controls::wrapped(&text, room).len();
        let place = area.take_bottom(17.0 * lines.min(8) as f64 + 30.0);
        let place = place.inset(5.0);
        ui.paint.fill_round(place, CORNER + 2.0, ground);
        let mut inner = place.inset(10.0);
        let sign = inner.take_left(SIGN);
        let at = [sign.left + 8.0, sign.top + 8.0];
        ui.paint.icon(icon, at, 17.0, color);
        ui.paragraph(&text, inner, color);
        if ui.touch(id("problem"), place).is_clicked && problem.line.is_some() {
            self.go_to_problem(&problem);
        }
    }

    /// What is wrong, with the names on the forms in place of those in the file.
    fn labelled_problem(&self, problem: &Problem) -> String {
        let parts = self.parts();
        let part = problem
            .line
            .and_then(|line| parts.iter().find(|p| (p.line..p.end).contains(&line)));
        let title = |part: &Part| match self.topic_of(part) {
            Some(topic) if topic.has_name() => {
                format!("{}, {}", topic.title, part.path[part.path.len() - 1])
            }
            Some(topic) => topic.title.to_owned(),
            None => part.name(),
        };
        let mut text = problem.message.clone();
        let mut place = String::new();
        let mut own = None;
        if let Some(part) = part {
            place = format!("{}: ", title(part));
            let section = format!("[{}]", part.name());
            if let Some(rest) = text.strip_prefix(&section) {
                text = rest.trim_start_matches(':').trim_start().to_owned();
            }
            let topic = self.topic_of(part);
            let is_ineffective = text.starts_with("without effect; available: ");
            if is_ineffective && part.items.is_empty() {
                text = "condition missing".to_owned();
            }
            for setting in topic.map_or(&[][..], |topic| &topic.settings) {
                if let Some(rest) = text.strip_prefix(&format!("{}: ", setting.key)) {
                    text = format!("{}: {rest}", setting.label);
                }
            }
            own = topic;
            if let Some(topic) = topic.filter(|_| is_ineffective) {
                text = with_listed_labels(&text, topic);
            }
        }
        text = with_labels(&text, own);
        // Forms have a field for each of them.
        text = text.replace("comma-separated values", "values");
        for part in &parts {
            text = text.replace(&format!("[{}]", part.name()), &title(part));
        }
        for topic in catalog::topics() {
            text = text.replace(&format!("[{}]", topic.path.join(".")), topic.title);
        }
        place + &text
    }

    pub fn parts(&self) -> Vec<Part> {
        outline::read(self.editor.lines())
    }

    /// A section that applies with its defaults without being in the file.
    pub fn implied(&self, name: &str) -> Option<Part> {
        let has_own_mesh = || {
            let parts = self.parts();
            let geometry = parts.iter().find(|part| part.name() == "geometry");
            geometry.is_some_and(|part| {
                part.items
                    .iter()
                    .any(|item| ["msh", "foam"].contains(&item.key.as_str()))
            })
        };
        let is_known = matches!(name, "study" | "parameters") || name == "mesh" && !has_own_mesh();
        is_known.then(|| Part::implied(name))
    }

    /// The section whose settings are visible. Pages about a single thing always show one.
    pub fn shown_section(&self) -> Option<&str> {
        let selected = self.selected_section.as_deref();
        selected.or(match self.page {
            Page::Study => Some("study"),
            Page::Definitions => Some("parameters"),
            Page::Mesh if self.picked.is_empty() => Some("mesh"),
            _ => None,
        })
    }

    /// The ground of a row that can be selected. Returns whether it was clicked.
    pub(crate) fn plain_row(ui: &mut Ui, control: u64, place: Rect, is_selected: bool) -> bool {
        let ground = Rect {
            top: place.top + 1.0,
            bottom: place.bottom - 1.0,
            ..place
        };
        let response = ui.touch(control, place);
        if is_selected {
            ui.paint.fill_round(ground, CORNER, ui.theme.selected);
        } else if response.is_hovered {
            ui.paint.fill_round(ground, CORNER, ui.theme.hover);
        }
        response.is_clicked
    }

    /// The first row of a list, for all of it. Returns whether it was clicked.
    pub(crate) fn root_row(
        ui: &mut Ui,
        place: Rect,
        icon: Icon,
        kind: usize,
        title: &str,
        is_selected: bool,
    ) -> bool {
        let is_clicked = Self::plain_row(ui, id(("root", title)), place, is_selected);
        let mut row = place;
        row.take_left(8.0);
        let at = [row.left + 10.0, row.middle()[1]];
        ui.paint.icon(icon, at, 17.0, ui.theme.kinds[kind]);
        row.take_left(26.0);
        ui.short_label(title, row, ui.theme.ink);
        is_clicked
    }

    /// The settings of the selected section, or something about the whole model.
    fn right_panel(&mut self, ui: &mut Ui, area: Rect) {
        Self::panel(ui, area);
        let area = area.inset(1.0);
        let parts = self.parts();
        let selected = self.shown_section().and_then(|name| {
            let known = parts.iter().find(|part| part.name() == name).cloned();
            known.or_else(|| self.implied(name))
        });
        let picked = self.picked();
        let chosen = self.selected_section.as_ref();
        let coupling = chosen.and_then(|name| self.coupling(name)).cloned();
        match selected {
            _ if !picked.is_empty() && self.page.has_places() => {
                self.picked_panel(ui, area, &parts, &picked)
            }
            _ if let Some(coupling) = coupling => self.coupling_panel(ui, area, &coupling),
            Some(part) => self.section_panel(ui, area, &part),
            None if self.page == Page::Results => match self.has_tab(Tab::Quantity) {
                true => self.display_panel(ui, area),
                false => centered(ui, area, "No solution"),
            },
            None => self.overview(ui, area),
        }
    }

    /// A title with a sign. Returns its row, in which there is room for buttons.
    pub fn heading(ui: &mut Ui, area: &mut Rect, (icon, kind): (Icon, usize), title: &str) -> Rect {
        let mut row = area.take_top(52.0).inset(12.0);
        row.right += 4.0;
        let color = ui.theme.kinds[kind];
        let sign = row.take_left(28.0);
        ui.paint
            .fill_round(sign, 7.0, crate::theme::faded(color, ui.theme.panel));
        ui.paint.icon(icon, sign.middle(), 18.0, color);
        row.take_left(10.0);
        let text = Rect {
            right: row.right - 34.0,
            ..row
        };
        ui.title(title, text, ui.theme.ink);
        row
    }

    /// What the conditions of a physics are listed under.
    pub(crate) fn physics_title(&self, path: &[String]) -> String {
        let title = catalog::topic(path, None).map_or("", |topic| topic.title);
        match path.get(1) {
            Some(name) => format!("{title} {name}"),
            None => title.to_owned(),
        }
    }

    /// Numbers about the model, as long as no section is selected.
    fn overview(&mut self, ui: &mut Ui, mut area: Rect) {
        let theme = ui.theme;
        Self::heading(ui, &mut area, (Icon::Cube, 0), "Overview");
        area.left += 12.0;
        area.right -= 12.0;
        let parts = self.parts();
        for (group, title) in [
            (MATERIALS, "Materials"),
            (PHYSICS, "Physics"),
            ("", "Conditions"),
        ] {
            let is_condition = |part: &Part| self.place_of(part).is_some();
            let members = parts.iter().filter(|part| match group {
                "" => is_condition(part),
                _ => self.group_of(part) == group && !is_condition(part),
            });
            let text = match group {
                MATERIALS => {
                    let names = members.filter_map(|part| part.path.get(1).cloned());
                    names.collect::<Vec<_>>().join(", ")
                }
                PHYSICS => {
                    let titles = members.filter_map(|part| Some(self.topic_of(part)?.title));
                    let mut titles: Vec<&str> = titles.collect();
                    titles.dedup();
                    titles.join(", ")
                }
                _ => members.count().to_string(),
            };
            let mut row = area.take_top(26.0);
            ui.short_label(title, row, theme.soft);
            row.take_left(width("Conditions") + 16.0);
            let left = (row.right - width(&text)).max(row.left);
            let place = Rect {
                left,
                right: row.right + 6.0,
                ..row
            };
            ui.short_label(&text, place, theme.ink);
        }
        let Some(mesh) = self.visible_mesh() else {
            return;
        };
        let names = |names: &[String]| -> Vec<String> {
            let names = names.iter().filter(|name| !name.is_empty());
            names.cloned().collect()
        };
        // Those of a refined mesh are not known here.
        let unknowns = if self.refined.is_none() {
            self.unknowns
        } else {
            0
        };
        for (name, number) in [
            ("Space dimension", mesh.dimension),
            ("Elements", mesh.cells),
            ("Degrees of freedom", unknowns),
        ] {
            if number == 0 {
                continue;
            }
            let row = area.take_top(26.0);
            ui.short_label(name, row, theme.soft);
            let text = number.to_string();
            ui.label(&text, row.right - width(&text), row.middle()[1], theme.ink);
        }
        for (title, names) in [
            ("Domains", names(&mesh.domains)),
            ("Boundaries", names(&mesh.boundaries)),
            ("Element sizes", names(&mesh.notes)),
            ("Methods", names(&mesh.methods)),
        ] {
            if names.is_empty() {
                continue;
            }
            area.take_top(10.0);
            let row = area.take_top(26.0);
            ui.title(&format!("{title} ({})", names.len()), row, theme.ink);
            let used = ui.paragraph(&names.join(", "), area, theme.soft);
            area.take_top(used);
        }
    }

    /// Where files of the model are.
    pub fn directory(&self) -> &Path {
        &self.directory
    }

    /// The mesh in the picture.
    pub fn visible_mesh(&self) -> Option<&MeshView> {
        self.refined.as_deref().or(self.mesh.as_deref())
    }

    fn middle(&mut self, ui: &mut Ui, mut area: Rect) {
        let mut names = vec!["Mesh".to_owned()];
        let mut tabs = vec![Tab::Mesh];
        if self.has_sketch() {
            names.insert(0, "Sketch".to_owned());
            tabs.insert(0, Tab::Sketch);
        }
        if self.has_tab(Tab::Drawing) {
            names.insert(0, "Drawing".to_owned());
            tabs.insert(0, Tab::Drawing);
        }
        if let Some(solved) = &self.solved {
            for (index, picture) in solved.outcomes[self.outcome].pictures.iter().enumerate() {
                let title = match picture {
                    Picture::Scene(scene) => &scene.title,
                    Picture::Curves(curves) => &curves.title,
                };
                names.push(match title.is_empty() {
                    true => format!("Plot {}", index + 1),
                    false => title.clone(),
                });
                tabs.push(Tab::Plot(index));
            }
            for (index, curves) in solved.histories.iter().enumerate() {
                names.push(curves.title.clone());
                tabs.push(Tab::History(index));
            }
            if !solved.quantities.is_empty() {
                names.push("Solution".to_owned());
                tabs.push(Tab::Quantity);
            }
        }
        names.push("Model File".to_owned());
        tabs.push(Tab::Text);
        if !self.has_tab(self.tab) {
            self.tab = Tab::Mesh;
        }
        let selected = tabs.iter().position(|tab| *tab == self.tab).unwrap_or(0);
        Self::panel(ui, area);
        area = area.inset(1.0);
        let mut strip = area.take_top(40.0);
        let line = area.take_top(1.0);
        ui.paint.fill(line, ui.theme.edge);
        strip.right -= 6.0;
        // Choosing places for a field goes on.
        let focus = ui.memory.focus;
        if self.tab == Tab::Sketch {
            self.sketch_tools(ui, &mut strip);
        } else if self.tab == Tab::Drawing {
            self.drawing_tools(ui, &mut strip);
        } else if self.tab != Tab::Text {
            self.view_tools(ui, &mut strip);
        }
        if let Some(index) = Self::tabs(ui, strip, &names, selected) {
            let old = std::mem::replace(&mut self.tab, tabs[index]);
            self.left_section.clone_from(&self.selected_section);
            if old == self.tab {
                self.picked.clear();
            }
            // Different plots may show different cuts, so they start with their own view.
            if matches!(self.tab, Tab::Plot(_)) && old != self.tab {
                self.plot_camera = Camera::default();
            }
            if old != self.tab {
                self.pins = Pins::default();
            }
            if self.page == Page::Results && self.tab.is_result() && self.picked.is_empty() {
                self.selected_section = self.section_of(self.tab);
                self.left_section = None;
            }
        }
        ui.keep_choosing(focus);
        self.advance();
        let has_choice = |solved: &Solved| match self.tab {
            Tab::Plot(_) => solved.outcomes.len() > 1,
            Tab::Mesh => solved.has_meshes && self.refined.is_some(),
            Tab::Quantity => true,
            _ => false,
        };
        if self.solved.as_deref().is_some_and(has_choice) {
            let row = area.take_top(36.0);
            self.selectors(ui, row);
        }
        if self.tab == Tab::Sketch {
            self.sketch_view(ui, area);
            return;
        }
        if self.tab == Tab::Drawing {
            self.drawing_view(ui, area);
            return;
        }
        if self.tab == Tab::Text {
            self.text_view(ui, area);
            return;
        }
        if self.tab == Tab::Mesh {
            self.mesh_choice(ui, &mut area);
        }
        if matches!(self.tab, Tab::Mesh | Tab::Quantity) {
            self.cutaway_row(ui, &mut area);
        }
        if let Some(mesh) = self.refined.as_ref().filter(|_| self.tab == Tab::Mesh) {
            let mut row = area.take_top(30.0);
            row.take_left(14.0);
            let error = mesh.error.map_or(String::new(), error_text);
            let text = format!("Refined mesh: {} elements{error}", mesh.cells);
            ui.short_label(&text, row, ui.theme.soft);
        }
        self.request_mesh();
        self.request_cutaway();
        self.request();
        let look = match self.tab {
            Tab::Mesh => Some(self.mesh_look),
            Tab::Quantity => Some(self.look()),
            _ => None,
        };
        let reach = self.reach();
        let mut marked = References::default();
        let has_places = self.has_places();
        self.places.seen.take_if(|_| !has_places);
        if has_places {
            marked = self.standing_out(ui);
            let preview = self.preview.clone();
            let width = area.width();
            // The marks of a choice are about what is chosen.
            let listed = preview.as_ref().filter(|_| ui.wanted_place().is_none());
            self.place_list(ui, &mut area, listed.unwrap_or(&marked));
            marked = preview.unwrap_or(marked);
            let has_legend = area.width() == width;
            if let Some(mesh) = self.refined.as_mut().or(self.mesh.as_mut()) {
                mesh.scene.has_legend = has_legend;
            }
            if let Some(Picked { place, name }) = &self.places.pointed {
                let pointed = self.named(Some(*place), std::slice::from_ref(name));
                // Others remain visible while the pointer rests on what was just chosen.
                if !marked.contains(&pointed) {
                    marked = pointed;
                }
            }
        }
        let outcome = self.outcome;
        let mut number = self.number;
        if self.tab == Tab::Mesh && self.visible_mesh().is_some_and(|mesh| mesh.is_shared) {
            number = id((number, "shared"));
        }
        let mut from_mesh;
        let (picture, number, camera) = match self.tab {
            Tab::Sketch | Tab::Drawing | Tab::Text | Tab::Mesh => {
                let Some(mesh) = self.refined.as_mut().or(self.mesh.as_mut()) else {
                    let text = match self.problem {
                        Some(_) => "No mesh",
                        None => "Meshing",
                    };
                    centered(ui, area, text);
                    return;
                };
                // The scene moves out of the mesh for a moment, without being copied.
                let empty = weakform_render::Scene::default();
                from_mesh = Picture::Scene(std::mem::replace(&mut mesh.scene, empty));
                (&mut from_mesh, number, &mut self.mesh_camera)
            }
            Tab::Quantity => {
                let Some((_, picture)) = &mut self.shown else {
                    let text = self.complaint.as_deref().unwrap_or("");
                    centered(ui, area, text);
                    return;
                };
                (picture, number, &mut self.mesh_camera)
            }
            Tab::Plot(index) => {
                let Some(solved) = &mut self.solved else {
                    return;
                };
                let picture = &mut solved.outcomes[outcome].pictures[index];
                let number = id((number, "plot", index, outcome));
                (picture, number, &mut self.plot_camera)
            }
            Tab::History(index) => {
                let Some(solved) = &mut self.solved else {
                    return;
                };
                from_mesh = Picture::Curves(solved.histories[index].clone());
                let number = id((number, "history", index));
                (&mut from_mesh, number, &mut self.plot_camera)
            }
        };
        let mesh = self.refined.as_deref().or(self.mesh.as_deref());
        if let (Some(mesh), Picture::Scene(scene)) = (mesh, &*picture) {
            marked = marked.within(mesh, scene);
        }
        let exhibit = Exhibit {
            number,
            picture: &mut *picture,
            camera,
            look,
            reach,
            has_places,
            marked,
            wanted: ui.wanted_place().flatten(),
            pins: &mut self.pins,
        };
        let (found, is_clicked) = self.viewer.show(ui, area, exhibit);
        let mesh = self.refined.as_mut().or(self.mesh.as_mut());
        if let (Tab::Mesh, Some(mesh), Picture::Scene(scene)) = (self.tab, mesh, picture) {
            mesh.scene = std::mem::take(scene);
        }
        self.places.seen.clone_from(&found);
        if is_clicked {
            self.pick(ui, found);
        }
    }

    /// Whether the picture shows domains and boundaries.
    fn has_places(&self) -> bool {
        let is_scene = |picture: &Picture| matches!(picture, Picture::Scene(_));
        self.tab == Tab::Mesh || self.visible_picture().is_some_and(is_scene)
    }

    /// The picture of a solution in the present tab.
    pub(crate) fn visible_picture(&self) -> Option<&Picture> {
        match self.tab {
            Tab::Quantity => self.shown.as_ref().map(|(_, picture)| picture),
            Tab::Plot(index) => {
                let outcome = &self.solved.as_ref()?.outcomes[self.outcome];
                outcome.pictures.get(index)
            }
            _ => None,
        }
    }

    /// Buttons for the direction from which a picture is seen.
    fn view_tools(&mut self, ui: &mut Ui, strip: &mut Rect) {
        let picture = match self.tab {
            Tab::Mesh => self.visible_mesh().map(|mesh| mesh.scene.view),
            _ => self.visible_picture().and_then(view_of),
        };
        let has_picture = match self.tab {
            Tab::Quantity => self.shown.is_some(),
            _ => true,
        };
        let corner = [strip.right - 30.0, strip.bottom];
        let mut tool = |ui: &mut Ui, icon: Icon, hint: &str| {
            let place = strip.take_right(32.0);
            let place = Rect {
                top: place.top + 5.0,
                bottom: place.bottom - 5.0,
                left: place.left + 2.0,
                ..place
            };
            ui.tool_button(id(("view", hint)), place, icon, hint, true)
        };
        if has_picture && tool(ui, Icon::Export, "Export") {
            self.offer_export(corner);
        }
        let Some(view) = picture else {
            strip.take_right(8.0);
            return;
        };
        if tool(ui, Icon::List, "Toggle List") {
            self.places.is_hidden = !self.places.is_hidden;
        }
        if tool(ui, Icon::Mesh, "Toggle Mesh") {
            self.toggle_look("mesh", |look| &mut look.has_mesh);
        }
        if tool(ui, Icon::Grid, "Toggle Grid") {
            self.toggle_look("grid", |look| &mut look.has_grid);
        }
        if matches!(self.tab, Tab::Mesh | Tab::Quantity) {
            if self.can_revolve() && tool(ui, Icon::Revolve, "3D Revolution") {
                self.toggle_revolution();
            }
            if self.body().is_some() && tool(ui, Icon::Clip, "Clip Plane") {
                self.toggle_cut(view);
            }
        }
        if !self.pins.is_empty() && tool(ui, Icon::Cross, "Remove Markers") {
            self.pins = Pins::default();
        }
        let camera = match self.tab {
            Tab::Plot(_) => &mut self.plot_camera,
            _ => &mut self.mesh_camera,
        };
        if view != View::Plane {
            for (icon, hint, around, above) in [
                (Icon::Top, "Top View", 0.0, 90.0),
                (Icon::Side, "Side View", 90.0, 0.0),
                (Icon::Front, "Front View", 0.0, 0.0),
            ] {
                if tool(ui, icon, hint) {
                    *camera = Camera {
                        view: Some(View::Angles { around, above }),
                        placement: None,
                    };
                }
            }
        }
        if tool(ui, Icon::Fit, "Zoom to Fit") {
            *camera = Camera::default();
        }
        strip.take_right(8.0);
    }

    /// Turns a part of the picture on or off, in the plot itself if the model has one.
    fn toggle_look(&mut self, key: &'static str, part: impl Fn(&mut Look) -> &mut bool) {
        let look = match self.tab {
            Tab::Quantity => &mut self.display.look,
            Tab::Plot(_) => {
                if let Some(section) = self.section_of(self.tab) {
                    self.edit(move |draft| {
                        let is_on = draft.value(&section, key).is_some();
                        draft.set(&section, key, (!is_on).then_some(""));
                    });
                }
                return;
            }
            _ => &mut self.mesh_look,
        };
        let part = part(look);
        *part = !*part;
    }

    /// The section that describes what a tab shows.
    pub(crate) fn section_of(&self, tab: Tab) -> Option<String> {
        let parts = self.parts();
        let mut names = parts.iter().map(Part::name);
        names.find(|name| self.tab_of(name) == Some(tab))
    }

    pub fn is_solving(&self) -> bool {
        matches!(self.activity, Activity::Solving(_))
    }

    /// Shows the next solution when it is time for it.
    fn advance(&mut self) {
        const PAUSE: Duration = Duration::from_millis(100);
        let Some(since) = self.playing else { return };
        let (count, is_oscillating) = self.sequence();
        if count < 2 || self.complaint.is_some() {
            self.playing = None;
            self.phase = None;
            self.phase = None;
        } else if self.is_outdated() {
            // The next picture is not there yet.
        } else if is_oscillating {
            if since.elapsed() >= PAUSE / 2 {
                self.phase = Some(self.phase.map_or(0, |phase| (phase + 1) % count));
                self.playing = Some(Instant::now());
            }
        } else if since.elapsed() >= PAUSE {
            self.phase = None;
            self.choose_outcome((self.outcome + 1) % count);
            self.playing = Some(Instant::now());
        }
    }

    /// How many pictures can follow each other in the present tab, and whether they are
    /// the moments of an oscillation.
    fn sequence(&self) -> (usize, bool) {
        let Some(solved) = &self.solved else {
            return (0, false);
        };
        let is_oscillating = solved.outcomes[self.outcome].is_oscillating;
        match self.tab {
            Tab::Quantity if is_oscillating => (PHASES, true),
            Tab::Quantity | Tab::Plot(_) => (solved.outcomes.len(), false),
            Tab::Mesh if solved.has_meshes && self.refined.is_some() => {
                (solved.outcomes.len(), false)
            }
            _ => (0, false),
        }
    }

    fn selectors(&mut self, ui: &mut Ui, row: Rect) {
        let Some(solved) = &self.solved else { return };
        let mut row = row.inset(5.0);
        row.take_left(6.0);
        let count = solved.outcomes.len();
        let is_quantity = self.tab == Tab::Quantity;
        let has_shape = is_quantity && solved.can_deform;
        // Lists become narrower before anything is in the way of something else.
        let parts = [(is_quantity, 240.0), (count > 1, 200.0)];
        let lists: f64 = parts
            .iter()
            .map(|(is, width)| f64::from(u8::from(*is)) * width)
            .sum();
        let others = if has_shape { 106.0 } else { 0.0 } + if count > 1 { 130.0 } else { 0.0 };
        let shrinking = ((row.width() - others) / lists).clamp(0.4, 1.0);
        let mut drop = |ui: &mut Ui, name: &str, text: &str, width: f64| {
            let place = row.take_left(shrinking * width);
            if name == "quantity" {
                ui.paint.note_text(QUANTITY, place.middle());
            }
            row.take_left(10.0);
            let entry = Entry {
                value: text,
                columns: (name == "outcome").then_some(&solved.name_columns),
                ..Entry::default()
            };
            ui.drop_down(id(name), place, entry)
        };
        if is_quantity && let Some(at) = drop(ui, "quantity", &self.quantity, 230.0) {
            let rows = self.described(&solved.quantities);
            self.popup = Some(Popup::menu(rows, at, |model, name| {
                model.choose_quantity(name.to_owned());
            }));
        }
        if count > 1 {
            let name = &solved.outcomes[self.outcome].name;
            if let Some(at) = drop(ui, "outcome", name, 190.0) {
                let outcomes = solved.outcomes.iter().enumerate();
                let rows = outcomes
                    .map(|(index, outcome)| Row::titled(&index.to_string(), &outcome.name, ""));
                self.popup = Some(Popup::menu(rows.collect(), at, |model, index| {
                    model.choose_outcome(index.parse().unwrap_or(0));
                }));
            }
        }
        if has_shape {
            let place = row.take_left(96.0);
            row.take_left(10.0);
            let is_deformed = self.display.is_deformed;
            if ui.check_box(id("deformed"), place, "Deformed", is_deformed) {
                self.display.is_deformed = !is_deformed;
                self.complaint = None;
            }
        }
        let can_play = self.sequence().0 > 1;
        if can_play && row.width() > 30.0 {
            let button = row.take_left(28.0);
            let (icon, hint) = match self.playing {
                Some(_) => (Icon::Stop, "Stop Animation"),
                None => (Icon::Play, "Play Animation"),
            };
            if ui.tool_button(id("play"), button, icon, hint, true) {
                self.playing = match self.playing {
                    Some(_) => None,
                    None => Some(Instant::now()),
                };
                self.phase = None;
            }
        }
        if count > 1 && row.width() > 40.0 {
            // A slider over all solutions.
            let part = self.outcome as f64 / (count - 1) as f64;
            if let Some(part) = ui.slider(id("slider"), row, part) {
                self.playing = None;
                self.phase = None;
                self.phase = None;
                self.choose_outcome((part * (count - 1) as f64).round() as usize);
            }
        }
    }

    /// Asks for the mesh of the outcome if another one is shown.
    fn request_mesh(&mut self) {
        let has_meshes = self.solved.as_ref().is_some_and(|s| s.has_meshes);
        let is_possible = has_meshes && self.refined.is_some() && !self.is_solving();
        if self.tab == Tab::Mesh && is_possible && self.meshed != self.outcome {
            self.meshed = self.outcome;
            self.worker.show_mesh(self.outcome);
        }
    }

    pub fn choose_outcome(&mut self, index: usize) {
        self.outcome = index;
        self.complaint = None;
    }

    pub fn choose_quantity(&mut self, name: String) {
        if self.quantity != name && self.display.limits == Limits::Manual {
            // Those of another quantity make no sense.
            self.display.limits = Limits::Automatic;
        }
        self.quantity = name;
        self.complaint = None;
    }

    fn bottom_panel(&mut self, ui: &mut Ui, area: Rect) {
        const LINE: f64 = 22.0;
        let theme = ui.theme;
        Self::panel(ui, area);
        let mut area = area.inset(1.0);
        let mut head = area.take_top(34.0);
        head.take_left(13.0);
        ui.title("Output", head, theme.ink);
        area.bottom -= 4.0;
        let Some(solved) = &self.solved else {
            let text = "No results";
            let place = Rect::new(area.left + 13.0, area.top, area.width() - 26.0, LINE);
            ui.short_label(text, place, theme.faint);
            return;
        };
        let outcome = &solved.outcomes[self.outcome];
        head.take_left(width("Output") + 14.0);
        let look = (theme.faint, Face::Normal);
        ui.steady_label(&outcome.name, &solved.name_columns, head, look);
        let inner = Rect {
            left: area.left + 13.0,
            right: area.right - 14.0,
            ..area
        };
        let mut lines = Vec::new();
        for warning in &outcome.warnings {
            let wrapped = crate::controls::wrapped(warning, inner.width());
            lines.extend(wrapped.into_iter().map(|line| (line, ui.theme.error)));
        }
        for suggestion in &outcome.suggestions {
            let path = [suggestion.section.to_owned()];
            let setting =
                crate::catalog::topic(&path, None).and_then(|topic| topic.setting(suggestion.key));
            let label = setting.map_or(suggestion.key, |setting| setting.label);
            let value = crate::forms::readable(suggestion.value);
            let text = format!("Suggestion: {label}: {value}; {}", suggestion.reason);
            let wrapped = crate::controls::wrapped(&text, inner.width());
            lines.extend(wrapped.into_iter().map(|line| (line, ui.theme.accent)));
        }
        let names = outcome.results.iter().map(|(name, _)| width(name));
        let name_width = names
            .fold(80.0, f64::max)
            .min(260.0)
            .min(0.6 * inner.width())
            + 20.0;
        let values = solved.value_columns.iter();
        let values = values.map(|columns| columns.width(Face::Strong));
        let column = name_width + values.fold(80.0, f64::max) + 40.0;
        let columns = ((inner.width() / column) as usize).max(1);
        let rows = outcome.results.len().div_ceil(columns);
        let height = (lines.len() + rows) as f64 * LINE + 12.0;
        let clip = ui.paint.set_clip(area);
        let offset = ui.scroll(id("results"), area, height);
        let mut top = area.top - offset;
        for (line, color) in lines {
            ui.label(&line, inner.left, top + LINE / 2.0, color);
            top += LINE;
        }
        let picked = match self.picked().is_empty() {
            true => References::default(),
            false => self.marked(),
        };
        let mut pointed = None;
        for (index, (name, value)) in outcome.results.iter().enumerate() {
            let left = inner.left + (index / rows) as f64 * column;
            let row = Rect::new(left, top + (index % rows) as f64 * LINE, name_width, LINE);
            let label = Rect {
                right: row.right - 12.0,
                ..row
            };
            let places = self.places_of_target(Target::Value(name.clone()));
            if places.meets(&picked) {
                let bar = Rect::new(row.left - 7.0, row.top + 3.0, 3.0, LINE - 6.0);
                ui.paint.fill_round(bar, 1.5, MARK);
            }
            ui.short_label(name, label, theme.soft);
            let place = Rect {
                left: row.right,
                right: row.right + column,
                ..row
            };
            let columns = &solved.value_columns[index];
            ui.steady_label(value, columns, place, (theme.ink, Face::Strong));
            let all = Rect {
                right: left + column - 40.0,
                ..row
            };
            if ui.is_over(all) {
                pointed = Some(places);
            }
        }
        if outcome.results.is_empty() && outcome.warnings.is_empty() {
            let text = "No derived values";
            ui.label(text, inner.left, top + LINE / 2.0, ui.theme.faint);
        }
        ui.paint.set_clip(clip);
        if let Some(places) = pointed {
            self.point_at(ui, places);
        }
    }
}

fn view_of(picture: &Picture) -> Option<View> {
    match picture {
        Picture::Scene(scene) => Some(scene.view),
        Picture::Curves(_) => None,
    }
}

/// Whether a section always has its row, also if the file does not mention it.
pub(crate) fn is_permanent(section: &str) -> bool {
    matches!(section, "geometry" | "mesh" | "study" | "parameters")
}

fn centered(ui: &mut Ui, area: Rect, text: &str) {
    let [x, y] = area.middle();
    let width = width(text);
    ui.label(text, x - width / 2.0, y, ui.theme.faint);
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::catalog::Place;
    use crate::change::split_list;
    use crate::input::{Button, Modifiers};

    fn wait(app: &mut App, is_done: impl Fn(&App) -> bool) {
        let start = Instant::now();
        while !is_done(app) {
            assert!(start.elapsed().as_secs() < 10, "{:?}", app.texts());
            app.frame([], SIZE, 1.0);
            std::thread::sleep(Duration::from_millis(5));
        }
    }

    /// Uses the program by what is visible.
    struct User {
        app: App,
    }

    const SIZE: [usize; 2] = [1400, 1000];

    impl User {
        fn new() -> Self {
            let mut app = App::new(|| ());
            app.frame([], SIZE, 1.0);
            User { app }
        }

        fn send(&mut self, events: impl IntoIterator<Item = Event>) {
            self.app.frame(events, SIZE, 1.0);
            self.app.frame([], SIZE, 1.0);
        }

        fn click_at(&mut self, place: [f64; 2]) {
            self.send([Event::Moved(place)]);
            self.send([Event::Pressed(Button::Left)]);
            self.send([Event::Released(Button::Left)]);
        }

        /// Clicks on the last text that is visible with some words. Those of lists come last.
        fn click(&mut self, text: &str) {
            let texts = self.app.texts();
            let found = texts.iter().rev().find(|(other, _)| other == text);
            let Some((_, place)) = found else {
                let texts: Vec<&str> = texts.iter().map(|(text, _)| text.as_str()).collect();
                panic!("no {text} in {texts:?}");
            };
            self.click_at(*place);
        }

        /// Pages come before everything else with the same name.
        fn show(&mut self, page: &str) {
            let mut texts = self.app.texts().iter();
            let found = texts.find(|(text, _)| text == page);
            let place = found.unwrap_or_else(|| panic!("no page {page}")).1;
            self.click_at(place);
        }

        fn key(&mut self, key: Key) {
            self.send([Event::Key(key, Modifiers::default())]);
        }

        fn write(&mut self, text: &str) {
            self.send([Event::Text(text.to_owned())]);
            self.key(Key::Enter);
        }

        /// Fills the field that has a label on its left.
        fn fill(&mut self, label: &str, text: &str) {
            let texts = self.app.texts();
            let found = texts.iter().rev().find(|(other, _)| other == label);
            let (_, [_, y]) = found.unwrap_or_else(|| panic!("no {label}"));
            let place = [SIZE[0] as f64 - 100.0, *y];
            self.click_at(place);
            self.write(text);
        }

        fn text(&self) -> String {
            self.app.model.editor.text()
        }
    }

    #[test]
    fn a_simulation_is_set_up_and_solved_without_its_text() {
        let mut user = User::new();
        // A sketch with a rectangle and a hole
        user.click("Rectangle");
        user.click("Rectangle");
        user.click("Sketch");
        assert!(user.text().contains("[sketch]"));
        let middle = |user: &User, [x, y]: [f64; 2]| {
            let texts = user.app.texts();
            let (_, [left, _]) = texts.iter().find(|(text, _)| text == "Sketch").unwrap();
            let [width, height] = SIZE.map(|size| size as f64);
            [(*left + width - 340.0) / 2.0 + x, (height - 60.0) / 2.0 + y]
        };
        user.click("Sketch");
        for (tool, places) in [
            ("Rectangle", [[-200.0, -100.0], [200.0, 100.0]]),
            ("Circle", [[0.0, 0.0], [40.0, 0.0]]),
        ] {
            user.click(tool);
            for place in places {
                let place = middle(&user, place);
                user.click_at(place);
            }
        }
        user.click("Add or Remove Domain");
        let place = middle(&user, [5.0, 5.0]);
        user.click_at(place);
        let text = user.text();
        assert!(
            text.contains("domain1 = domain line1, line4, line3, line2; circle1"),
            "{text}"
        );
        assert!(!text.contains("domain2"), "{text}");
        wait(&mut user.app, |app| app.model.lacks_physics());

        // Material, physics and conditions
        user.show("Physics");
        user.click("Add: materials");
        user.click("Material");
        user.write("steel");
        user.click("Add: physics");
        user.write("Heat Transfer");
        wait(&mut user.app, |app| {
            let mesh = app.model.mesh.as_ref();
            mesh.is_some_and(|mesh| mesh.boundaries.iter().any(|name| name == "circle1"))
        });
        user.app.frame([], SIZE, 1.0);
        for (name, temperature) in [("circle1", "400"), ("line1", "300")] {
            // Away from the button, of which the hint would be found
            user.send([Event::Moved([1.0, 1.0])]);
            user.click("Add Condition: Heat Transfer");
            user.write("Temperature");
            user.write(name);
            user.write(temperature);
        }
        // Another boundary for the same condition
        user.click_at([SIZE[0] as f64 - 100.0, {
            let texts = user.app.texts();
            texts
                .iter()
                .rev()
                .find(|(text, at)| text == "Boundaries" && at[0] > 1000.0)
                .unwrap()
                .1[1]
        }]);
        user.click("line3");
        user.key(Key::Escape);
        let text = user.text();
        assert!(
            text.contains("[heat.circle1]\ntemperature = 400\n"),
            "{text}"
        );
        let group = "[heat.group1]\ntemperature = 300\nboundaries = line1, line3\n";
        assert!(text.contains(group), "{text}");

        user.click("Results");
        user.click("Add: results");
        user.click("Derived Values");
        user.write("hottest");
        user.key(Key::Function(5));
        wait(&mut user.app, |app| app.model.shown.is_some());
        let solved = user.app.model.solved.as_ref().unwrap();
        let hottest = ("hottest".to_owned(), "400 K".to_owned());
        assert_eq!(solved.outcomes[0].results, [hottest]);

        // More results of the same solution
        user.app.frame([], SIZE, 1.0);
        user.click("Derived Value");
        user.write("coldest");
        user.click("Maximum");
        user.click("Minimum");
        wait(&mut user.app, |app| {
            let solved = app.model.solved.as_ref().unwrap();
            let results = &solved.outcomes[0].results;
            results
                .iter()
                .any(|(name, value)| name == "coldest" && value == "300 K")
        });
        assert!(user.app.title().starts_with('*'));
    }

    #[test]
    fn tutorials_lead_to_solutions() {
        for title in ["Cantilever Beam", "Heated Plate with Hole"] {
            let mut user = User::new();
            user.app.welcome();
            user.app.frame([], SIZE, 1.0);
            user.click(title);
            let count = |app: &App| {
                let texts = app.texts();
                let count = texts.iter().find_map(|(text, _)| {
                    let (step, count) = text.split_once(" / ")?;
                    Some((step.parse::<usize>().ok()?, count.parse::<usize>().ok()?))
                });
                count.unwrap()
            };
            let last = count(&user.app).1;
            // All but the last step, which writes a file
            for step in 1..last {
                assert_eq!(count(&user.app).0, step, "{title}");
                let is_done = !has_text(&user, "Apply");
                // All of the control that comes next is marked.
                let (model, paint) = (&user.app.model, &user.app.paint);
                let place = model.place_of_next(model.progress.unwrap(), paint);
                assert_eq!(place.is_none(), is_done, "{title}: {step}");
                if let Some(place) = place {
                    let is_same =
                        |area: &Rect| area.common(&place) == *area && area.contains(place.middle());
                    let is_label = paint.labels.iter().any(|(_, at)| place.contains(*at));
                    assert!(
                        paint.controls.iter().any(is_same) || is_label,
                        "{title}: {step}"
                    );
                }
                user.click(if is_done { "Next" } else { "Apply" });
                wait(&mut user.app, |app| {
                    app.model.check_start.is_none() && app.model.editor.text() == app.model.checked
                });
                assert!(
                    user.app.model.known_problem().is_none()
                        || user.app.model.lacks_physics()
                        || step < 5
                );
                wait(&mut user.app, |app| count(app).0 == step + 1);
                user.app.frame([], SIZE, 1.0);
            }
            assert!(user.app.model.has_current_solution() || title.starts_with("Heated"));
            user.click("Finish");
            assert!(user.app.model.progress.is_none());
            if title.starts_with("Cantilever") {
                let solved = user.app.model.solved.as_ref().unwrap();
                // Beam theory with shear: 0.4 mm for 1 MPa
                let (name, value) = &solved.outcomes[1].results[0];
                let value: f64 = value.split(' ').next().unwrap().parse().unwrap();
                assert_eq!(name, "deflection");
                assert!((value / -4.0e-4 - 1.0).abs() < 0.03, "{value}");
            }
        }
    }

    #[test]
    fn missing_input_is_no_mistake() {
        let mut user = User::new();
        user.app.welcome();
        user.app.frame([], SIZE, 1.0);
        user.click("2D Rectangle");
        let settle = |user: &mut User| {
            wait(&mut user.app, |app| {
                app.model.check_start.is_none() && app.model.editor.text() == app.model.checked
            });
            user.app.frame([], SIZE, 1.0);
        };
        settle(&mut user);
        // Without physics, there is nothing to choose from.
        user.key(Key::Function(5));
        assert_eq!(user.app.model.activity, Activity::Idle);
        user.show("Physics");
        assert!(!has_text(&user, "Add Condition: Heat Transfer"));
        user.click("Add: materials");
        user.click("Material");
        user.write("steel");
        user.click("Add: physics");
        user.write("Heat Transfer");
        settle(&mut user);
        assert_eq!(user.app.model.problem, None);
        user.click("Add Condition: Heat Transfer");
        user.write("Temperature");
        user.write("x_min");
        settle(&mut user);
        assert!(has_text(&user, "Input required"), "{}", user.text());
        assert!(!has_text(&user, "1 error"));
        user.show("Geometry");
        user.key(Key::Function(5));
        let selected = user.app.model.selected_section.as_deref();
        assert_eq!(selected, Some("heat.x_min"));
        user.fill("Temperature", "300 +");
        settle(&mut user);
        assert!(has_text(&user, "1 error"));
        user.fill("Temperature", "300");
        settle(&mut user);
        assert!(user.app.model.known_problem().is_none());
    }

    #[test]
    fn study_and_results_have_their_own_pages() {
        let mut user = plate();
        user.app.model.edit(|draft| {
            draft.set("sweep", "hot", Some("400, 500"));
            draft.set("results", "peak", Some("max: T"));
            draft.set("plot.field", "color", Some("T"));
        });
        user.app.frame([], SIZE, 1.0);
        // Every page only has what belongs to it.
        assert!(has_text(&user, "Base Shape") && !has_text(&user, "Parameters"));
        assert!(!has_text(&user, "Mesh Settings") && !has_text(&user, "Couplings"));
        user.show("Mesh");
        assert!(has_text(&user, "Mesh Settings") && !has_text(&user, "Parameters"));
        assert!(!has_text(&user, "Base Shape") && !has_text(&user, "Heat Transfer"));
        // Names for all pages are above them.
        user.show("Definitions");
        assert!(has_text(&user, "Parameters") && has_text(&user, "hot"));
        assert!(!has_text(&user, "Mesh Settings"));
        user.show("Physics");
        user.show("Heat Transfer");
        for title in ["Materials", "Couplings", "Heat Transfer"] {
            assert!(has_text(&user, title), "{title}");
        }
        for title in ["Parametric Sweep", "Derived Values", "Field Plot"] {
            assert!(!has_text(&user, title), "{title}");
        }
        user.click("Study");
        assert!(has_text(&user, "Parametric Sweep") && has_text(&user, "Stationary"));
        assert!(!has_text(&user, "Materials") && !has_text(&user, "Derived Values"));
        // The analysis is always there, and variations are added and removed.
        user.click("Stationary");
        user.click("Eigenfrequency");
        assert!(user.text().contains("[study]\nmodes = "));
        user.click("Eigenfrequency");
        user.click("Stationary");
        assert!(!user.text().contains("modes"));
        user.click("Add: study");
        user.click("Optimization");
        assert!(user.text().contains("[optimization]\n"));
        for title in ["Design Variables", "Constraints", "Target Values"] {
            assert!(has_text(&user, title), "{title}");
        }
        user.click("Delete");
        assert!(!user.text().contains("[optimization]"));
        assert!(has_text(&user, "Parametric Sweep"));
        user.click("Results");
        assert!(has_text(&user, "Derived Values") && has_text(&user, "Field Plot"));
        assert!(!has_text(&user, "Materials") && !has_text(&user, "Parametric Sweep"));
        // Each page remembers what was selected, and a mistake leads to the right one.
        user.show("Physics");
        assert_eq!(user.app.model.selected_section.as_deref(), Some("heat"));
        user.app
            .model
            .edit(|draft| draft.set("study", "end", Some("5*")));
        user.app.frame([], SIZE, 1.0);
        wait(&mut user.app, |app| app.model.known_problem().is_some());
        user.key(Key::Function(5));
        assert_eq!(user.app.model.page(), Page::Study);
        user.app.model.edit(|draft| draft.remove_section("study"));
        user.app.frame([], SIZE, 1.0);
        wait(&mut user.app, |app| {
            app.model.check_start.is_none() && !app.model.has_mistakes()
        });
        user.key(Key::Function(5));
        wait(&mut user.app, |app| app.model.has_current_solution());
        assert_eq!(user.app.model.page(), Page::Results);
    }

    #[test]
    fn a_geometry_begins_a_new_model() {
        let mut app = App::new(|| ());
        let data = Path::new(env!("CARGO_MANIFEST_DIR")).join("../weakform-step/tests/data");
        app.open(&data.join("bracket.step"));
        assert_eq!(app.model.editor.text(), "[geometry]\nstep = bracket.step\n");
        assert!(app.model.path.is_none() && app.model.is_changed());
        wait(&mut app, |app| app.model.mesh.is_some());
        assert!(app.model.lacks_physics());
    }

    #[test]
    fn settings_are_changed_and_removed_in_forms() {
        let mut user = User::new();
        user.show("Mesh");
        user.click("Mesh Settings");
        assert!(!user.text().contains("[mesh]"));
        user.fill("Element size", "0.1");
        user.fill("Divisions", "5, 5");
        assert!(
            user.text()
                .ends_with("[mesh]\nsize = 0.1\ndivisions = 5, 5\n")
        );
        for (value, rest) in [("0.1", "[mesh]\ndivisions = 5, 5\n"), ("5, 5", "[mesh]\n")] {
            let texts = user.app.texts();
            let place = texts.iter().rev().find(|(text, _)| text == value);
            let [x, y] = place.unwrap().1;
            user.click_at([x + 5.0, y]);
            user.key(Key::Delete);
            user.key(Key::Tab);
            assert!(user.text().ends_with(rest), "{}", user.text());
        }
        // Its row is always there.
        assert!(!has_text(&user, "Delete"));
        while user.app.model.editor.undo() {}
        assert_eq!(user.text(), TEMPLATE);
    }

    /// A plate with a hot corner.
    fn plate() -> User {
        let mut user = User::new();
        let text = [
            "[geometry]",
            "rectangle = 0, 0, 1, 1",
            "",
            "[parameters]",
            "hot = 400",
            "",
            "[mesh]",
            "accuracy = coarse",
            "",
            "[material.solid]",
            "conductivity = 1",
            "",
            "[heat]",
            "",
            "[heat.x_min]",
            "temperature = hot",
            "",
            "[heat.y_min]",
            "temperature = 300",
        ];
        let lines = text.map(str::to_owned).to_vec();
        user.app.model.editor.set_lines(lines);
        wait(&mut user.app, |app| !app.model.known.is_empty());
        user.app.frame([], SIZE, 1.0);
        user
    }

    fn has_text(user: &User, part: &str) -> bool {
        user.app.texts().iter().any(|(text, _)| text.contains(part))
    }

    /// Solves a model and shows a quantity of it.
    fn solve(user: &mut User) {
        user.key(Key::Function(5));
        wait(&mut user.app, |app| app.model.shown.is_some());
        user.app.frame([], SIZE, 1.0);
    }

    #[test]
    fn meshes_and_solutions_are_revolved_and_cut_alike() {
        let mut user = plate();
        assert!(!has_text(&user, "3D Revolution") && !has_text(&user, "Clip Plane"));
        let text = user
            .text()
            .replace("[geometry]", "[geometry]\naxisymmetric");
        let lines = text.lines().map(str::to_owned).collect();
        user.app.model.editor.set_lines(lines);
        wait(&mut user.app, |app| app.model.can_revolve());
        wait(&mut user.app, |app| app.model.check_start.is_none());
        user.app.frame([], SIZE, 1.0);
        let highest = |scene: &weakform_render::Scene, axis: usize| scene.bounds()[axis][1];
        let is_drawn = |app: &App| {
            let mesh = app.model.visible_mesh();
            mesh.is_some_and(|mesh| mesh.cutaway == app.model.display.cutaway)
        };

        user.click("3D Revolution");
        wait(&mut user.app, is_drawn);
        user.click("Clip Plane");
        wait(&mut user.app, is_drawn);
        let scene = &user.app.model.visible_mesh().unwrap().scene;
        assert_eq!(scene.axes, ["x", "y", "z"]);
        // The viewer sees the plane at y = 0 from the front.
        assert!((highest(scene, 0) - 1.0).abs() < 1e-9 && scene.bounds()[1][0].abs() < 1e-9);

        // A new mesh and the solution are cut in the same way.
        user.app
            .model
            .edit(|draft| draft.set("mesh", "accuracy", Some("normal")));
        wait(&mut user.app, |app| {
            app.model.checked == app.model.editor.text()
        });
        wait(&mut user.app, |app| app.model.check_start.is_none());
        assert!(is_drawn(&user.app));
        solve(&mut user);
        let Some(Picture::Scene(scene)) = user.app.model.visible_picture() else {
            panic!("no scene");
        };
        assert!(scene.view != View::Plane && scene.bounds()[1][0].abs() < 1e-9);
        user.click("Add as Field Plot");
        let text = user.text();
        assert!(text.contains("\nrevolve = 270\ncut = y, 0\n"), "{text}");

        // Back in the plane, nothing is left of it. The new plot, which is not there yet, does
        // not take the place of the mesh later on.
        user.click("Mesh");
        wait(&mut user.app, |app| app.model.has_tab(Tab::Plot(0)));
        assert_eq!(user.app.model.tab, Tab::Mesh);
        user.click("3D Revolution");
        wait(&mut user.app, is_drawn);
        let mesh = user.app.model.visible_mesh().unwrap();
        assert_eq!((mesh.scene.view, mesh.cutaway.cut), (View::Plane, None));
    }

    #[test]
    fn the_solution_is_shown_as_it_is_asked_for() {
        let mut user = plate();
        solve(&mut user);
        // Colors, limits and lines
        user.fill("Color bands", "8");
        user.fill("Color bands", "1000");
        assert_eq!(user.app.model.look().coloring.bands, Some(8));
        user.click("Contour lines");
        user.click("Toggle Grid");
        let texts = user.app.texts();
        let list = texts
            .iter()
            .rev()
            .find(|(text, _)| text == "Range")
            .unwrap();
        let place = [SIZE[0] as f64 - 60.0, list.1[1]];
        user.click_at(place);
        user.click("Manual");
        let look = user.app.model.look();
        let near = |a: Option<f64>, b: f64| (a.unwrap() - b).abs() < 1e-3;
        assert!(near(look.range[0], 300.0) && near(look.range[1], 400.0));
        assert!(look.has_lines && look.has_grid && !look.has_mesh);

        // A place is marked and has a value, until it is clicked again.
        let middle = [0.45 * SIZE[0] as f64, 0.45 * SIZE[1] as f64];
        user.click_at(middle);
        assert!(!user.app.model.pins.is_empty());
        user.click_at(middle);
        assert!(user.app.model.pins.is_empty());
        // The domain there was picked. Its row in the list on the left leads back.
        assert!(has_text(&user, "Derived Value"));
        user.click("Solution");

        // All of it becomes a part of the model.
        user.click("Add as Field Plot");
        let text = user.text();
        assert!(
            text.contains("[plot.T]\ncolor = T\nrange = 300, 400\n"),
            "{text}"
        );
        assert!(text.contains("\ncontours\ngrid"), "{text}");
        wait(&mut user.app, |app| app.model.tab == Tab::Plot(0));
        // Its own section says what the plot shows.
        user.app.frame([], SIZE, 1.0);
        user.click("Toggle Mesh");
        user.click("Toggle Grid");
        let text = user.text();
        assert!(
            text.contains("\nmesh") && !text.contains("\ngrid"),
            "{text}"
        );
        user.click("Solution");
        assert!(user.app.model.tab == Tab::Quantity);
    }

    #[test]
    fn solutions_follow_each_other() {
        let mut user = plate();
        user.app.model.edit(|draft| {
            draft.set("heat", "initial", Some("300"));
            draft.set("material.solid", "heat_capacity", Some("1"));
            draft.set("material.solid", "density", Some("1"));
            draft.set("study", "end", Some("0.1"));
        });
        user.app.frame([], SIZE, 1.0);
        wait(&mut user.app, |app| app.model.check_start.is_none());
        solve(&mut user);
        let count = user.app.model.solved.as_ref().unwrap().outcomes.len();
        assert!(count > 3);
        user.app.model.display.limits = Limits::Common;
        user.app.frame([], SIZE, 1.0);
        wait(&mut user.app, |app| !app.is_busy());
        let look = user.app.model.look();
        assert!(look.range[0].unwrap() < 300.01 && look.range[1].unwrap() > 399.99);
        user.click("Play Animation");
        wait(&mut user.app, |app| app.model.outcome == 2);
        user.app.frame([], SIZE, 1.0);
        // Its hint has the same name, but comes later.
        let mut texts = user.app.texts().iter();
        let button = texts.find(|(text, _)| text == "Stop Animation").unwrap().1;
        user.click_at(button);
        let outcome = user.app.model.outcome;
        std::thread::sleep(Duration::from_millis(150));
        user.app.frame([], SIZE, 1.0);
        assert!(user.app.model.playing.is_none());
        assert_eq!(user.app.model.outcome, outcome);
        assert!(!user.app.is_busy());
    }

    #[test]
    fn a_material_shows_what_the_physics_need() {
        let mut user = plate();
        user.app.model.edit(|draft| {
            draft.add_section("solid");
            draft.set("solid.x_min", "fixed", Some(""));
            draft.set("material.solid", "conductivity", None);
            draft.set("material.solid", "permeability", Some("1"));
        });
        user.app.frame([], SIZE, 1.0);
        wait(&mut user.app, |app| app.model.problem.is_some());
        // All that is missing is known at once.
        let message = &user.app.model.problem.as_ref().unwrap().message;
        for name in ["conductivity", "youngs_modulus", "poisson_ratio"] {
            assert!(message.contains(name), "{message}");
        }
        user.show("Physics");
        user.app.model.select("material.solid".to_owned());
        user.app.frame([], SIZE, 1.0);
        let count = |user: &User, text: &str| {
            let texts = user.app.texts().iter();
            texts.filter(|(other, _)| other == text).count()
        };
        assert_eq!(count(&user, "Required"), 3);
        assert!(!has_text(&user, "Not used"));

        user.app.model.edit(|draft| {
            draft.set("material.solid", "conductivity", Some("1"));
            draft.set("material.solid", "youngs_modulus", Some("1e9"));
            draft.set("material.solid", "poisson_ratio", Some("0.3"));
        });
        user.app.frame([], SIZE, 1.0);
        wait(&mut user.app, |app| {
            app.model
                .mesh
                .as_ref()
                .is_some_and(|mesh| mesh.inactive.len() == 1)
        });
        user.app.frame([], SIZE, 1.0);
        assert_eq!(count(&user, "Required"), 0);
        assert!(has_text(&user, "Thermal expansion: off") && has_text(&user, "Not used"));
        assert!(has_text(&user, "Heat Transfer → Solid Mechanics"));
        // The menu begins with what is missing.
        user.click("Property");
        user.app.frame([], SIZE, 1.0);
        assert!(has_text(&user, "Thermal expansion"));

        user.app
            .model
            .edit(|draft| draft.set("material.solid", "expansion", Some("1e-5")));
        user.app.frame([], SIZE, 1.0);
        wait(&mut user.app, |app| {
            app.model
                .mesh
                .as_ref()
                .is_some_and(|mesh| mesh.couplings.len() == 1)
        });
        let mesh = user.app.model.mesh.as_ref().unwrap();
        assert!(mesh.inactive.is_empty());
    }

    #[test]
    fn solutions_on_changing_meshes_follow_each_other() {
        let mut user = plate();
        user.app.model.edit(|draft| {
            draft.set("material.solid", "conductivity", Some("0.01"));
            draft.set("material.solid", "heat_capacity", Some("1"));
            draft.set("material.solid", "density", Some("1"));
            draft.set("heat", "initial", Some("300"));
            draft.set("study", "end", Some("0.5"));
            draft.add_section("refinement");
            draft.set("refinement", "tolerance", Some("0.1"));
            draft.add_section("graph.a");
            draft.set("graph.a", "results", Some("hottest"));
            draft.set("results", "hottest", Some("max: T"));
            draft.set("results", "mean", Some("average: T"));
        });
        user.app.frame([], SIZE, 1.0);
        wait(&mut user.app, |app| app.model.check_start.is_none());
        user.key(Key::Function(5));
        wait(&mut user.app, |app| app.model.solved.is_some());
        let solved = user.app.model.solved.as_ref().unwrap();
        let count = solved.outcomes.len();
        assert!(count > 3 && solved.has_meshes, "{count}");
        assert_eq!(solved.histories.len(), 1);

        user.app.model.tab = Tab::Mesh;
        let mut cells = Vec::new();
        for outcome in 0..count {
            user.app.model.choose_outcome(outcome);
            let number = user.app.model.number;
            user.app.frame([], SIZE, 1.0);
            // The last solution is the only one whose mesh may already be there.
            if outcome + 1 < count {
                wait(&mut user.app, |app| app.model.number > number);
            }
            cells.push(user.app.model.refined.as_ref().unwrap().cells);
        }
        assert!(cells.iter().any(|other| *other != cells[0]), "{cells:?}");

        // Every state has a picture, also after other results were asked for.
        for is_new in [false, true] {
            if is_new {
                user.app
                    .model
                    .edit(|draft| draft.set("results", "coldest", Some("min: T")));
                let has_new = |app: &App| {
                    let solved = app.model.solved.as_ref();
                    solved.is_some_and(|s| s.outcomes[0].results.len() == 3)
                };
                wait(&mut user.app, has_new);
            }
            user.app.model.tab = Tab::Quantity;
            for outcome in [0, count / 2, count - 1] {
                user.app.model.choose_outcome(outcome);
                user.app.frame([], SIZE, 1.0);
                wait(&mut user.app, |app| !app.is_busy());
                assert!(!user.app.model.is_outdated());
                assert!(user.app.model.complaint.is_none());
            }
        }
    }

    #[test]
    fn a_mesh_is_refined_for_a_quantity_and_shown() {
        let mut user = plate();
        user.show("Mesh");
        user.click("Add: mesh");
        user.write("Adaptive Refinement");
        assert!(
            user.text()
                .contains("[refinement]\ngoal = T\naccuracy = 1 %\n")
        );
        assert!(!has_text(&user, "Error fraction") && !has_text(&user, "Relative tolerance"));
        // The accuracy is behind the goal in older files.
        user.app.model.edit(|draft| {
            draft.set("refinement", "accuracy", None);
            draft.set("refinement", "goal", Some("T, 2 %"));
        });
        user.click("Whole Field");
        user.click("Point Value");
        assert!(user.text().contains("goal = at(0, 0): T\naccuracy = 2 %\n"));
        // The coordinates are in the next row.
        let texts = user.app.texts();
        let label = texts.iter().rev().find(|(text, _)| text == "Evaluation");
        let y = label.unwrap().1[1] + 34.0;
        user.click_at([SIZE[0] as f64 - 100.0, y]);
        user.write("0.5");
        assert!(user.text().contains("goal = at(0, 0.5): T\n"));
        user.click("Point Value");
        user.click("Whole Field");
        user.fill("Accuracy", "0.5 %");
        assert!(user.text().contains("goal = T\naccuracy = 0.5 %\n"));

        let cells = user.app.model.mesh.as_ref().unwrap().cells;
        user.key(Key::Function(5));
        wait(&mut user.app, |app| app.model.shown.is_some());
        user.app.model.tab = Tab::Mesh;
        user.app.frame([], SIZE, 1.0);
        let refined = user.app.model.refined.as_ref().unwrap().cells;
        assert!(refined > cells, "{refined} {cells}");
        let caption = format!("Refined mesh: {refined} elements, estimated error 0.");
        assert!(has_text(&user, &caption), "{:?}", user.app.texts());
        // It belongs to this model only.
        user.app
            .model
            .edit(|draft| draft.set("mesh", "accuracy", Some("normal")));
        wait(&mut user.app, |app| app.model.refined.is_none());
    }

    #[test]
    fn a_suitable_method_is_suggested_for_a_flow() {
        let mut user = plate();
        user.app.model.edit(|draft| {
            draft.set("geometry", "rectangle", None);
            draft.set("geometry", "box", Some("0, 0, 0, 1, 1, 1"));
            draft.set("mesh", "accuracy", None);
            draft.set("mesh", "divisions", Some("2, 2, 2"));
            draft.set("material.solid", "density", Some("1"));
            draft.set("material.solid", "viscosity", Some("0.001"));
            draft.set("material.solid", "heat_capacity", Some("1"));
            draft.set("flow", "turbulent", Some("sst"));
        });
        user.app.model.selected_section = Some("flow".to_owned());
        let has_suggestions = |app: &App| {
            let mesh = app.model.mesh.as_ref();
            mesh.is_some_and(|mesh| !mesh.suggestions.is_empty())
        };
        wait(&mut user.app, has_suggestions);
        user.app.frame([], SIZE, 1.0);
        assert!(has_text(&user, "closed heat balance"));
        user.click("Finite volumes");
        assert!(user.text().contains("method = volumes\n"));
        assert!(!has_text(&user, "Suggestion"));
    }

    #[test]
    fn names_are_suggested_as_the_model_grows() {
        let mut user = plate();
        user.app.model.edit(|draft| {
            draft.set("results", "peak", Some("max: T"));
            draft.set("refinement", "goal", Some("T"));
            // Quantities are known in spite of this mistake.
            draft.set("heat", "source", Some("5*"));
        });
        user.app.frame([], SIZE, 1.0);
        wait(&mut user.app, |app| app.model.has_mistakes());
        user.app.model.selected_section = Some("refinement".to_owned());
        user.app.frame([], SIZE, 1.0);
        user.fill("Quantity", "pea");
        assert!(user.text().contains("goal = peak\n"));
        user.fill("Quantity", "heat flux, x");
        assert!(user.text().contains("goal = qx\n"));
        // The list is opened with the button and used with the pointer.
        let texts = user.app.texts();
        let label = texts.iter().rev().find(|(text, _)| text == "Quantity");
        let y = label.unwrap().1[1];
        user.click_at([SIZE[0] as f64 - 25.0, y]);
        assert!(has_text(&user, "Derived value"));
        user.click("peak");
        assert!(user.text().contains("goal = peak\n"));
        assert!(!has_text(&user, "Derived value"));

        // Formulas are completed at the cursor.
        user.app.model.selected_section = Some("heat".to_owned());
        user.app.frame([], SIZE, 1.0);
        let texts = user.app.texts();
        // It is explained below as well while the pointer is there.
        let label = texts.iter().find(|(text, _)| text == "Heat source");
        let y = label.unwrap().1[1];
        user.click_at([SIZE[0] as f64 - 100.0, y]);
        for text in ["5*", "h", "o"] {
            user.send([Event::Text(text.to_owned())]);
        }
        assert!(has_text(&user, "Parameter = 400"), "{:?}", user.app.texts());
        user.key(Key::Tab);
        user.write("^2");
        assert!(
            user.text().contains("source = 5*hot^2\n"),
            "{}",
            user.text()
        );
        // Prescribed values do not depend on unknowns.
        let given = user.app.model.names(crate::library::Wanted::Given);
        assert!(given.iter().all(|row| row.value != "T"));
        assert!(given.iter().any(|row| row.value == "hot"));
    }

    #[test]
    fn a_material_gets_a_memory() {
        let mut user = plate();
        user.app.model.edit(|draft| {
            draft.set("study", "end", Some("1"));
            draft.set("material.solid", "density", Some("1"));
            draft.set("material.solid", "heat_capacity", Some("1"));
        });
        user.show("Physics");
        user.click("Add: physics");
        user.write("State Variable");
        user.fill("Value", "max(state1_old, T)");
        user.fill("Name", "hottest");
        let law = "[state.hottest]\nvalue = max(hottest_old, T)\n";
        assert!(user.text().contains(law), "{}", user.text());
        let remark = |user: &User, name: &str| {
            let rows = user.app.model.names(crate::library::Wanted::Formula(None));
            let row = rows.into_iter().find(|row| row.value == name);
            row.map(|row| row.remark)
        };
        assert_eq!(remark(&user, "hottest").as_deref(), Some("State variable"));
        let old = remark(&user, "hottest_old");
        assert_eq!(old.as_deref(), Some("hottest, previous time step"));
        wait(&mut user.app, |app| !app.model.has_mistakes());
        user.key(Key::Function(5));
        wait(&mut user.app, |app| app.model.shown.is_some());
        let solved = user.app.model.solved.as_ref().unwrap();
        assert!(solved.quantities.iter().any(|name| name == "hottest"));
        // Laws of rates know no value from before.
        user.app.model.edit(|draft| {
            draft.set("state.hottest", "value", None);
            draft.set("state.hottest", "rate", Some("T"));
        });
        user.app.frame([], SIZE, 1.0);
        assert_ne!(
            remark(&user, "hottest_old").as_deref(),
            Some("hottest, previous time step")
        );
    }

    #[test]
    fn a_typed_name_replaces_the_suggested_one() {
        let mut user = User::new();
        user.app.model.directory = std::env::temp_dir();
        let name = format!("weakform-{}", std::process::id());
        let control = Modifiers {
            control: true,
            ..Modifiers::default()
        };
        user.send([Event::Key(Key::Letter('s'), control)]);
        user.write(&name);
        let path = std::env::temp_dir().join(name + ".model");
        assert_eq!(std::fs::read_to_string(&path).unwrap(), TEMPLATE);
        std::fs::remove_file(path).unwrap();
        assert!(!user.app.title().starts_with('*'));
    }

    #[test]
    fn the_upper_edge_moves_the_window() {
        let mut app = App::new(|| ());
        let size = [1000, 700];
        app.frame([Event::Moved([450.0, 20.0])], size, 1.0);
        let drag = [Event::Pressed(Button::Left), Event::Moved([460.0, 25.0])];
        app.frame(drag.clone(), size, 1.0);
        // The desktop does it.
        assert_eq!(app.take_command(), None);
        app.frame([Event::Released(Button::Left)], size, 1.0);
        app.set_decoration(Decoration {
            is_needed: true,
            is_maximized: false,
        });
        app.frame([Event::Moved([450.0, 20.0])], size, 1.0);
        app.frame(drag, size, 1.0);
        assert_eq!(app.take_command(), Some(Command::Move));
        app.frame([Event::Released(Button::Left)], size, 1.0);
        // The button in the corner
        app.frame([Event::Moved([970.0, 25.0])], size, 1.0);
        let click = [Event::Pressed(Button::Left), Event::Released(Button::Left)];
        app.frame(click, size, 1.0);
        assert!(app.take_command().is_none() && app.has_quit());
    }

    /// Two blocks in a box, with conditions of all kinds.
    fn blocks() -> User {
        let mut user = User::new();
        let text = [
            "[geometry]",
            "shapes = core, core_ring, air",
            "[shape.core]",
            "box = 0.4, 0.4, 0.4, 0.6, 0.6, 0.6",
            "[shape.core_ring]",
            "box = 0.1, 0.1, 0.1, 0.2, 0.2, 0.2",
            "[shape.air]",
            "box = 0, 0, 0, 1, 1, 1",
            "[mesh]",
            "size = 0.3",
            "[material.steel]",
            "domains = core",
            "conductivity = 50",
            "[material.gas]",
            "domains = air, core_ring",
            "conductivity = 1",
            "[heat]",
            "[heat.sides]",
            "boundaries = air_x_min, air_x_max",
            "temperature = 300",
            "[heat.air_z_min]",
            "temperature = 400",
            "[heat.core]",
            "source = 5",
        ];
        let lines = text.map(str::to_owned).to_vec();
        user.app.model.editor.set_lines(lines);
        wait(&mut user.app, |app| !app.model.known.is_empty());
        user.app.frame([], SIZE, 1.0);
        user
    }

    #[test]
    fn the_picture_shows_what_a_section_is_about() {
        let mut user = blocks();
        for (section, domains, boundaries) in [
            ("material.steel", "core", ""),
            ("material.gas", "core_ring, air", ""),
            ("heat", "core, core_ring, air", ""),
            ("heat.core", "core", ""),
            ("heat.sides", "", "air_x_max, air_x_min"),
            ("heat.air_z_min", "", "air_z_min"),
            ("shape.core", "core", ""),
            ("mesh", "", ""),
        ] {
            user.app.model.select(section.to_owned());
            user.app.frame([], SIZE, 1.0);
            let model = &user.app.model;
            let (marked, mesh) = (model.marked(), model.visible_mesh().unwrap());
            let found = marked.domains.iter().map(|&i| mesh.domains[i].as_str());
            assert_eq!(found.collect::<Vec<_>>().join(", "), domains, "{section}");
            let found = marked
                .boundaries
                .iter()
                .map(|&i| &mesh.boundaries[i as usize]);
            let mut found: Vec<&str> = found.map(String::as_str).collect();
            found.sort_unstable();
            assert_eq!(found.join(", "), boundaries, "{section}");
        }
    }

    #[test]
    fn the_list_shows_what_refers_to_a_place() {
        let mut user = blocks();
        let mut referring = |place: Place, name: &str| {
            let model = &mut user.app.model;
            model.selected_section = None;
            let name = name.to_owned();
            model.picked = vec![Picked { place, name }];
            user.app.frame([], SIZE, 1.0);
            user.app.model.referring.join(", ")
        };
        let found = referring(Place::Boundary, "air_x_min");
        assert_eq!(found, "shape.air, heat.sides");
        let found = referring(Place::Domain, "core");
        assert_eq!(found, "shape.core, material.steel, heat, heat.core");
        // The neighbor of a shape has nothing to do with it.
        user.app.model.select("shape.core".to_owned());
        user.app.frame([], SIZE, 1.0);
        let found = user.app.model.referring.join(", ");
        assert_eq!(found, "material.steel, heat, heat.core");
    }

    #[test]
    fn what_creates_a_place_refers_to_it() {
        // Drawn curves, layers with and without names, and groups
        let sketch = "[geometry]\n[sketch]\na = point 0, 0\nb = point 1, 0\n\
            c = point 1, 1\nd = point 0, 1\nrim = line a, b, c, d, a\nplate = domain rim\n\
            [layer.low]\nthickness = 1\n[layer.high]\nthickness = 1\nnames = cover\n\
            [boundaries]\nlid = high_top of cover\n[mesh]\nsize = 1";
        // Only the surfaces remain.
        let shell = "[geometry]\nshapes = pipe\nsurfaces = pipe_side\n[shape.pipe]\n\
            cylinder = 0, 0, 0, 0, 0, 1, 0.5\n[mesh]\nsize = 0.5";
        for (text, place, name, expected) in [
            (sketch, Place::Domain, "plate", "sketch, layer.low"),
            (sketch, Place::Domain, "cover", "layer.high, boundaries"),
            (sketch, Place::Boundary, "lid", "boundaries"),
            (shell, Place::Domain, "pipe_side", "geometry, shape.pipe"),
        ] {
            let mut user = User::new();
            let lines = text.lines().map(|line| line.trim().to_owned()).collect();
            user.app.model.editor.set_lines(lines);
            wait(&mut user.app, |app| {
                let model = &app.model;
                !model.named(Some(place), &[name.to_owned()]).is_empty()
            });
            let name = name.to_owned();
            user.app.model.picked = vec![Picked { place, name }];
            user.app.frame([], SIZE, 1.0);
            assert_eq!(user.app.model.referring.join(", "), expected);
            // Nothing in particular is drawn.
            user.app.model.picked.clear();
            user.app.model.select("sketch".to_owned());
            assert!(user.app.model.marked().is_empty());
        }
    }

    #[test]
    fn domains_of_a_plane_are_picked() {
        let mut user = plate();
        // Close to the middle of the picture, where there is no boundary.
        user.click_at([660.0, 380.0]);
        user.app.frame([], SIZE, 1.0);
        let picked = user.app.model.picked();
        assert_eq!(picked[0].place, Place::Domain);
        assert!(has_text(&user, "Domain: "));
        assert_eq!(user.app.model.referring.join(", "), "material.solid, heat");
    }

    /// The value of a setting in the model.
    fn value(user: &User, section: &str, key: &str) -> String {
        let draft = user.app.model.draft();
        draft.value(section, key).unwrap_or_default()
    }

    #[test]
    fn places_are_chosen_for_a_field() {
        let mut user = blocks();
        user.app.model.select("material.steel".to_owned());
        user.app.frame([], SIZE, 1.0);
        let field = |user: &User, label: &str| {
            let texts = user.app.texts().iter();
            let mut found = texts.filter(|(text, at)| text == label && at[0] > 1000.0);
            [SIZE[0] as f64 - 100.0, found.next().unwrap().1[1]]
        };
        // The same names are in the suggestions, which are drawn last.
        let in_list = |user: &User, name: &str| {
            let texts = user.app.texts().iter();
            let mut found = texts.filter(|(text, at)| text == name && at[0] < 1000.0);
            found.rfind(|(_, at)| at[0] > 790.0).unwrap().1
        };
        user.click_at(field(&user, "Domains"));
        user.click_at(in_list(&user, "core_ring"));
        assert_eq!(value(&user, "material.steel", "domains"), "core, core_ring");
        user.click_at(in_list(&user, "core"));
        assert_eq!(value(&user, "material.steel", "domains"), "core_ring");
        // In the picture, a face stands for its domain.
        const PICTURE: [f64; 2] = [560.0, 420.0];
        user.click_at(PICTURE);
        assert_eq!(value(&user, "material.steel", "domains"), "core_ring, air");
        assert!(user.app.model.picked().is_empty());

        user.key(Key::Escape);
        user.app.model.select("heat.sides".to_owned());
        user.app.frame([], SIZE, 1.0);
        user.click_at(field(&user, "Boundaries"));
        user.click_at(PICTURE);
        let chosen = value(&user, "heat.sides", "boundaries");
        assert_eq!(split_list(&chosen).len(), 3, "{chosen}");
        // A domain only shortens the list, and the filter is another field.
        user.click_at(in_list(&user, "core"));
        assert!(has_text(&user, "Boundaries: core"));
        assert!(has_text(&user, "core/air"));
        user.click("Filter");
        user.send([Event::Text("x_m".to_owned())]);
        let texts = user.app.texts().iter();
        let mut listed = texts.filter(|(_, at)| (790.0..1000.0).contains(&at[0]));
        assert!(!listed.any(|(text, _)| text == "core/air"));
        user.key(Key::Enter);
        user.click_at(PICTURE);
        let chosen = value(&user, "heat.sides", "boundaries");
        assert_eq!(chosen, "air_x_min, air_x_max");

        // Without a field, a click shows what refers to a place.
        user.key(Key::Escape);
        user.click_at(PICTURE);
        assert!(has_text(&user, "Referenced By"));
    }

    /// Clicks on a name in the list of places, which adds it to others with the key Ctrl.
    fn pick(user: &mut User, name: &str, control: bool) {
        let texts = user.app.texts().iter();
        let mut found = texts.filter(|(text, at)| text == name && (790.0..1000.0).contains(&at[0]));
        let place = found.next().unwrap_or_else(|| panic!("no {name}")).1;
        let modifiers = |control| Modifiers {
            control,
            ..Modifiers::default()
        };
        user.send([Event::Modifiers(modifiers(control))]);
        user.click_at(place);
        user.send([Event::Modifiers(modifiers(false))]);
    }

    #[test]
    fn picked_places_are_set_up_on_the_spot() {
        let mut user = blocks();
        pick(&mut user, "core", false);
        user.fill("Thermal conductivity", "60");
        assert_eq!(value(&user, "material.steel", "conductivity"), "60");
        assert!(has_text(&user, "Domain: core"));

        // What a material also applies to is visible, and it can be separated.
        pick(&mut user, "core_ring", false);
        assert!(has_text(&user, "Shared with: air"));
        user.click("Separate Settings for Selection");
        assert_eq!(value(&user, "material.gas", "domains"), "air");
        assert_eq!(value(&user, "material.gas_1", "domains"), "core_ring");
        assert_eq!(value(&user, "material.gas_1", "conductivity"), "1");
        assert!(!has_text(&user, "Shared with: air"));

        // Another material takes the place of the present one, which remains without a use.
        // The check adds where its properties are used, which moves what is below.
        wait(&mut user.app, |app| {
            app.model.checked == app.model.editor.text()
        });
        wait(&mut user.app, |app| app.model.check_start.is_none());
        user.app.frame([], SIZE, 1.0);
        user.click("Material");
        // The library has one with the same name.
        let texts = user.app.texts().iter();
        let own = texts.clone().find(|(text, _)| text == "In Model");
        user.click_at(own.expect("a material").1);
        assert_eq!(value(&user, "material.steel", "domains"), "core, core_ring");
        assert_eq!(value(&user, "material.gas_1", "domains"), "");
        assert!(has_text(&user, "Shared with: core"));
        wait(&mut user.app, |app| {
            app.model.checked == app.model.editor.text()
        });
        wait(&mut user.app, |app| app.model.check_start.is_none());
        assert_eq!(user.app.model.problem, None);
    }

    #[test]
    fn several_places_are_set_up_together() {
        let mut user = blocks();
        pick(&mut user, "air_y_min", false);
        pick(&mut user, "air_y_max", true);
        assert!(has_text(&user, "2 Boundaries"));
        assert_eq!(user.app.model.marked().boundaries.len(), 2);
        user.click("Condition");
        user.click("Heat flux");
        user.write("7");
        assert_eq!(
            value(&user, "heat.group1", "boundaries"),
            "air_y_min, air_y_max"
        );
        assert_eq!(value(&user, "heat.group1", "flux"), "7");
        assert!(has_text(&user, "2 Boundaries"));
        // A second one for the same places belongs to the same section.
        user.click("Condition");
        user.click("Heat flux");
        assert!(user.app.model.draft().part("heat.group2").is_none());
        user.key(Key::Escape);

        // One of them alone shares it, and leaves it to the other one.
        pick(&mut user, "air_y_max", true);
        assert!(has_text(&user, "Shared with: air_y_max"));
        user.click("Remove from Selection");
        assert_eq!(value(&user, "heat.air_y_max", "flux"), "7");
        // Conditions that only apply to some of them say so.
        pick(&mut user, "air_y_max", true);
        assert!(has_text(&user, "Applies to 1 of 2 selected"));
        let texts = user.app.texts().iter();
        let mut found = texts.filter(|(text, at)| text == "Delete" && at[0] > 1000.0);
        user.click_at(found.next().unwrap().1);
        assert!(user.app.model.draft().part("heat.air_y_max").is_none());
    }

    #[test]
    fn domains_are_hidden_and_excluded_from_cuts_in_the_list() {
        let mut user = blocks();
        let row = |user: &User, name: &str| {
            let texts = user.app.texts().iter();
            let mut found = texts.filter(|(text, at)| text == name && at[0] > 790.0);
            found.next().unwrap_or_else(|| panic!("no {name}")).1
        };
        // The buttons are there while the pointer is on the row.
        let press = |user: &mut User, name: &str, button: &str| {
            let place = row(user, name);
            user.send([Event::Moved(place)]);
            user.click(button);
        };
        let is_drawn = |app: &App| {
            let mesh = app.model.visible_mesh();
            mesh.is_some_and(|mesh| mesh.cutaway == app.model.display.cutaway)
        };
        let parts = |user: &User| {
            let scene = &user.app.model.visible_mesh().unwrap().scene;
            let mut parts: Vec<u32> = scene.triangles.iter().map(|t| t.part).collect();
            parts.sort_unstable();
            parts.dedup();
            let names = parts.iter().map(|&i| scene.part_names[i as usize].clone());
            names.collect::<Vec<_>>().join(", ")
        };
        assert_eq!(parts(&user), "air");
        press(&mut user, "air", "Hide Domain");
        wait(&mut user.app, is_drawn);
        assert_eq!(parts(&user), "core, core_ring");
        // Nothing was picked by that.
        assert!(user.app.model.picked.is_empty());
        press(&mut user, "core", "Hide Domain");
        wait(&mut user.app, is_drawn);
        // The last one remains.
        let place = row(&user, "core_ring");
        user.send([Event::Moved(place)]);
        assert!(!has_text(&user, "Hide Domain"));
        user.click("Show All Domains");
        user.click("Clip Plane");
        press(&mut user, "core", "Exclude from Cut");
        press(&mut user, "core_ring", "Hide Domain");
        wait(&mut user.app, is_drawn);
        assert_eq!(parts(&user), "core, air");

        solve(&mut user);
        user.click("Add as Field Plot");
        let text = user.text();
        assert!(
            text.contains("\nhide = core_ring\nwhole = core\ncut = y, 0.5"),
            "{text}"
        );
        wait(&mut user.app, |app| {
            app.model.checked == app.model.editor.text()
        });
        wait(&mut user.app, |app| app.model.check_start.is_none());
        assert_eq!(user.app.model.problem, None);
    }

    #[test]
    fn picked_places_are_evaluated_on_the_spot() {
        let mut user = blocks();
        solve(&mut user);
        assert_eq!(user.app.model.marked(), References::default());
        pick(&mut user, "core", false);
        assert_eq!(user.app.model.page(), Page::Results);
        user.click("Derived Value");
        user.click("Average");
        assert_eq!(value(&user, "results", "average_core"), "average(core): T");
        // It is evaluated without another solution.
        let is_known = |app: &App| {
            let solved = app.model.solved.as_ref();
            solved.is_some_and(|solved| !solved.outcomes[0].results.is_empty())
        };
        wait(&mut user.app, is_known);
        let result = user.app.model.solved.as_ref().unwrap().outcomes[0].results[0].clone();
        assert!(result.1.ends_with(" K"), "{result:?}");
        let texts = user.app.texts().iter();
        // Next to the place and among all values
        assert_eq!(texts.filter(|(text, _)| *text == result.1).count(), 2);

        // The same place has settings and results.
        user.show("Physics");
        assert!(has_text(&user, "Domain: core") && has_text(&user, "Thermal conductivity"));
        user.click("Results");
        assert!(has_text(&user, "Domain: core") && has_text(&user, "Average: T"));

        // Faces that others hide belong to the picture, also behind a cut.
        let area = |user: &User| {
            let Some(Picture::Scene(scene)) = user.app.model.visible_picture() else {
                panic!("no scene");
            };
            let core = scene.part_names.iter().position(|name| name == "core");
            let core = core.unwrap() as u32;
            assert_eq!(scene.marked_parts, [core]);
            let faces = scene.inner.iter().filter(|face| face.parts.contains(&core));
            let areas = faces.map(|face| {
                let [a, b, c] = face.corners;
                let edge = |p: [f64; 3]| [0, 1, 2].map(|i| p[i] - a[i]);
                let (u, v) = (edge(b), edge(c));
                let product = [(1, 2), (2, 0), (0, 1)].map(|(i, j)| u[i] * v[j] - u[j] * v[i]);
                product.iter().map(|x| x * x).sum::<f64>().sqrt() / 2.0
            });
            areas.sum::<f64>()
        };
        wait(&mut user.app, |app| app.model.shown.is_some());
        user.app.frame([], SIZE, 1.0);
        assert!((area(&user) - 6.0 * 0.04).abs() < 1e-9);
        user.app.model.display.cutaway.cut = Some(weakform_model::Cut {
            axis: 0,
            position: 0.5,
            is_flipped: false,
        });
        user.app.frame([], SIZE, 1.0);
        wait(&mut user.app, |app| !app.model.is_outdated());
        user.app.frame([], SIZE, 1.0);
        assert!((area(&user) - 3.0 * 0.04).abs() < 1e-9);

        // A plot of the place alone
        user.click("Field Plot");
        assert_eq!(value(&user, "plot.T_core", "domains"), "core");
        assert!(user.app.model.picked.is_empty());
    }

    #[test]
    fn a_place_shows_what_refers_to_it_on_all_pages() {
        let mut user = blocks();
        user.app.model.edit(|draft| {
            draft.set("results", "hot", Some("max(core): T"));
            draft.set("results", "half", Some("hot/2"));
            draft.set("results", "other", Some("max(air): T"));
            draft.set("optimization", "minimize", Some("half"));
        });
        user.app.frame([], SIZE, 1.0);
        let counts = |user: &User| Page::ALL.map(|page| user.app.model.referring_count(page));
        assert_eq!(counts(&user), [0; 5]);
        // A shape stands for its domain, and what it makes is picked on other pages.
        user.app.model.select("shape.core".to_owned());
        user.app.frame([], SIZE, 1.0);
        assert_eq!(counts(&user), [0, 3, 0, 1, 2]);
        user.click("Results");
        assert!(has_text(&user, "Domain: core") && has_text(&user, "Formula: hot/2"));
        assert!(has_text(&user, "Other Pages: Physics") && has_text(&user, "Other Pages: Study"));
        assert!(!has_text(&user, "other"));
        assert_eq!(counts(&user), [1, 3, 0, 1, 2]);
        // Entries lead to their pages, and the place remains picked.
        let click_right = |user: &mut User, text: &str| {
            let texts = user.app.texts().iter();
            let mut found = texts.filter(|(known, at)| known == text && at[0] > 1000.0);
            let place = found.next().unwrap_or_else(|| panic!("no {text}")).1;
            user.click_at(place);
        };
        click_right(&mut user, "Optimization");
        assert_eq!(user.app.model.page(), Page::Study);
        assert!(has_text(&user, "Design Variables"));
        assert_eq!(user.app.model.picked().len(), 1);
        user.show("Physics");
        assert!(has_text(&user, "Domain: core") && has_text(&user, "Other Pages: Results"));
        click_right(&mut user, "hot");
        assert_eq!(user.app.model.page(), Page::Results);
        // Its form is open.
        assert!(has_text(&user, "Selection"));
    }

    #[test]
    fn entries_show_their_places_below_the_pointer() {
        let mut user = blocks();
        user.app.model.edit(|draft| {
            draft.set("results", "hot", Some("max(air_z_min): T"));
            draft.set("results", "half", Some("hot/2"));
        });
        user.app.frame([], SIZE, 1.0);
        let shown = |user: &User| {
            let scene = &user.app.model.visible_mesh().unwrap().scene;
            let parts = scene.marked_parts.iter();
            let parts = parts.map(|&index| scene.part_names[index as usize].as_str());
            let tags = scene.marked.iter();
            let tags = tags.map(|&index| scene.tag_names[index as usize].as_str());
            parts.chain(tags).collect::<Vec<_>>().join(", ")
        };
        let point = |user: &mut User, text: &str| {
            let texts = user.app.texts().iter();
            let mut found = texts.filter(|(known, at)| known == text && at[0] < 300.0);
            let place = found.next().unwrap_or_else(|| panic!("no {text}")).1;
            user.send([Event::Moved(place)]);
            shown(user)
        };
        user.show("Physics");
        pick(&mut user, "air_y_min", false);
        assert_eq!(point(&mut user, "steel"), "core");
        assert_eq!(point(&mut user, "air_z_min"), "air_z_min");
        // What is about nothing changes nothing.
        assert_eq!(point(&mut user, "Couplings"), "air_y_min");
        // The highlight never goes back to the old selection during a click.
        point(&mut user, "steel");
        user.send([Event::Pressed(Button::Left)]);
        assert_eq!(shown(&user), "core");
        user.send([Event::Moved([1.0, 1.0])]);
        assert_eq!(shown(&user), "core");
        point(&mut user, "steel");
        user.send([Event::Released(Button::Left)]);
        assert_eq!(shown(&user), "core");
        // In the picture, a press only becomes a rotation when the pointer moves.
        user.send([Event::Moved([560.0, 420.0])]);
        let seen = |user: &User| user.app.model.places.seen.clone();
        let pointed = seen(&user);
        assert!(pointed.is_some());
        user.send([Event::Pressed(Button::Left)]);
        assert_eq!(seen(&user), pointed);
        user.send([Event::Moved([580.0, 420.0])]);
        assert_eq!(seen(&user), None);
        user.send([Event::Released(Button::Left)]);
        user.click("Results");
        assert_eq!(point(&mut user, "Derived Values"), "air_z_min");
        let places = |name: &str| {
            let model = &user.app.model;
            model.places_of_target(Target::Value(name.to_owned()))
        };
        assert_eq!(places("half"), places("hot"));
        assert_eq!(places("half").boundaries.len(), 1);
    }

    #[test]
    fn a_gas_shows_its_couplings_and_its_mesh() {
        let mut user = User::new();
        let text = [
            "[geometry]",
            "[sketch]",
            "a = point 0, 0",
            "b = point 2, 0",
            "c = point 2, 1",
            "d = point 0, 1",
            "e = point 0, -1",
            "f = point 2, -1",
            "face = line a, b",
            "outside = line b, c, d, a",
            "foot = line b, f, e, a",
            "air = domain face, outside",
            "plate = domain face, foot",
            "[mesh]",
            "size = 0.5",
            "[material.air]",
            "domains = air",
            "viscosity = 1",
            "conductivity = 1",
            "[material.plate]",
            "domains = plate",
            "conductivity = 1",
            "density = 1",
            "heat_capacity = 1",
            "[gas]",
            "domains = air",
            "heat_capacity_ratio = 1.4",
            "gas_constant = 1",
            "initial = 1, 0, 0, 1",
            "[heat]",
            "domains = plate",
            "initial = 1",
            "[heat.foot]",
            "temperature = 1",
            "[study]",
            "end = 1",
        ];
        user.app
            .model
            .editor
            .set_lines(text.map(str::to_owned).to_vec());
        let settle = |user: &mut User| {
            user.app.frame([], SIZE, 1.0);
            wait(&mut user.app, |app| {
                app.model.check_start.is_none() && app.model.editor.text() == app.model.checked
            });
            user.app.frame([], SIZE, 1.0);
            assert_eq!(user.app.model.problem, None);
        };
        settle(&mut user);

        // Conditions are below their physics unless they are folded away.
        user.show("Physics");
        assert!(has_text(&user, "foot"));
        user.app.model.folded.insert("heat".to_owned());
        user.app.frame([], SIZE, 1.0);
        assert!(
            !user
                .app
                .texts()
                .iter()
                .any(|(text, at)| text == "foot" && at[0] < 300.0)
        );

        // What is exchanged is listed, and can be reduced.
        let couplings = user.app.model.couplings().to_vec();
        assert_eq!(couplings.len(), 1);
        user.app.model.select(crate::couplings::key(&couplings[0]));
        user.app.frame([], SIZE, 1.0);
        assert_eq!(user.app.model.marked().boundaries.len(), 1);
        user.click("Contact Type");
        user.click("Insulated Contact");
        user.write(&couplings[0].boundaries[0]);
        settle(&mut user);
        assert!(
            user.text().contains("contact = insulated"),
            "{}",
            user.text()
        );
        assert!(user.app.model.couplings().is_empty());

        // Only then, a refinement can be about one of the meshes.
        user.app
            .model
            .edit(|draft| draft.set("refinement", "tolerance", Some("0.1")));
        user.app.model.select("refinement".to_owned());
        user.app.frame([], SIZE, 1.0);
        assert!(!has_text(&user, "Meshes"));
        user.show("Physics");

        // The gas gets a mesh of its own, and loses it again.
        user.show("Compressible Flow");
        user.click("Shared");
        user.click("Separate");
        settle(&mut user);
        assert!(user.text().contains("[mesh.gas]"));
        assert!(user.app.model.visible_mesh().unwrap().has_gas_mesh());
        user.click("Shared Mesh");
        assert!(user.app.model.visible_mesh().unwrap().is_shared);
        user.app.model.select("mesh.gas".to_owned());
        assert_eq!(user.app.model.page(), Page::Mesh);
        assert!(!user.app.model.visible_mesh().unwrap().is_shared);
        let adaptive = |user: &User| [false, true].map(|gas| user.app.model.is_adaptive(gas));
        assert_eq!(adaptive(&user), [true, true]);
        user.app.model.select("refinement".to_owned());
        user.app.frame([], SIZE, 1.0);
        user.click("Meshes");
        let all = user.app.texts().iter().rfind(|(text, _)| text == "Meshes");
        let y = all.unwrap().1[1];
        user.click_at([SIZE[0] as f64 - 100.0, y]);
        user.click("Gas");
        assert_eq!(adaptive(&user), [false, true]);
        user.show("Physics");
        user.click("Separate");
        user.click("Shared");
        settle(&mut user);
        assert!(!user.text().contains("[mesh.gas]"));
        assert!(!user.app.model.visible_mesh().unwrap().has_gas_mesh());
    }

    #[test]
    fn the_list_leads_to_hidden_places() {
        let mut user = blocks();
        let find = |user: &User, name: &str| {
            let texts = user.app.texts().iter();
            let mut found = texts.filter(|(text, at)| text == name && at[0] > 790.0);
            found.next().unwrap().1
        };
        let place = find(&user, "core");
        user.send([Event::Moved(place)]);
        let pointed = user.app.model.places.pointed.clone().expect("a domain");
        assert_eq!(
            (pointed.place, pointed.name.as_str()),
            (Place::Domain, "core")
        );
        assert!(user.app.model.picked().is_empty());
        user.click_at(place);
        assert_eq!(user.app.model.picked(), [pointed]);
        assert!(has_text(&user, "Domain: core"));
        assert!(has_text(&user, "Boundaries: core"));
        // Another click takes it back.
        user.click_at(place);
        assert!(user.app.model.picked().is_empty());
        assert!(has_text(&user, "Boundaries"));
    }

    #[test]
    fn layers_domains_and_boundaries_of_a_drawing_are_picked() {
        let mut user = User::new();
        user.app.model.directory = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../examples");
        let text = ["[geometry]", "dxf = link.dxf"].map(str::to_owned);
        user.app.model.editor.set_lines(text.to_vec());
        wait(&mut user.app, |app| app.model.drawing.is_some());
        user.app.frame([], SIZE, 1.0);
        // The center line keeps the outline from being closed.
        assert!(user.app.model.problem.is_some());
        assert_eq!(user.app.model.tab, Tab::Drawing);
        user.click("Add: geometry");
        user.click("DXF Import");
        let texts = user.app.texts();
        let (_, [_, y]) = texts.iter().find(|(text, _)| text == "Layers").unwrap();
        user.click_at([SIZE[0] as f64 - 100.0, *y]);
        user.click("HOLES");
        user.click("OUTLINE");
        user.key(Key::Escape);
        assert!(user.text().contains("layers = HOLES, OUTLINE"));
        const PIXELS: f64 = 4000.0;
        user.app.model.drawing_camera = Some(([0.04, 0.005], PIXELS));
        user.click("Add: geometry");
        user.click("DXF Domains");
        let middle = SIZE.map(|size| 0.47 * size as f64);
        user.click_at(middle);
        let domain = user.app.model.draft().value("drawing.domains", "domain1");
        let domain = domain.unwrap();
        let (x, y) = domain.split_once(", ").unwrap();
        let [x, y] = [x, y].map(|text| text.parse::<f64>().unwrap());
        user.click("Add: geometry");
        user.click("DXF Boundaries");
        // The right hole ends here.
        let hole = [0.09, 0.0];
        user.click_at([
            middle[0] + (hole[0] - x) * PIXELS,
            middle[1] - (hole[1] - y) * PIXELS,
        ]);
        // Meshes of the steps before may still arrive.
        wait(&mut user.app, |app| {
            let is_named = app.model.mesh.as_ref().is_some_and(|mesh| {
                mesh.domains == ["domain1"]
                    && mesh.boundaries.iter().any(|name| name == "boundary1")
            });
            is_named && app.model.lacks_physics()
        });
    }

    #[test]
    fn a_dragged_point_gets_new_coordinates() {
        let mut user = User::new();
        let text = [
            "[geometry]",
            "",
            "[sketch]",
            "a = point 0, 0",
            "b = point 1, 0",
            "c = point 1, 1",
            "ab = line a, b",
            "bc = line b, c",
            "ca = line c, a",
            "d = domain ab, bc, ca",
        ];
        user.app
            .model
            .editor
            .set_lines(text.map(str::to_owned).to_vec());
        user.app.model.tab = Tab::Sketch;
        user.app.frame([], SIZE, 1.0);
        // The place of a point is known from one that is added.
        const PIXELS: f64 = 200.0;
        user.app.model.sketcher.set_camera([0.5, 0.5], PIXELS);
        user.click("Point");
        let start = SIZE.map(|size| 0.5 * size as f64 - 20.0);
        user.click_at(start);
        let added = user.app.model.draft().value("sketch", "p1").unwrap();
        let (x, y) = added["point ".len()..].split_once(", ").unwrap();
        let [x, y] = [x, y].map(|text| text.parse::<f64>().unwrap());
        user.key(Key::Escape);
        user.app.model.edit(|draft| draft.set("sketch", "p1", None));
        user.app.frame([], SIZE, 1.0);
        let at = |[px, py]: [f64; 2]| [start[0] + (px - x) * PIXELS, start[1] - (py - y) * PIXELS];
        user.send([Event::Moved(at([1.0, 1.0]))]);
        user.send([Event::Pressed(Button::Left)]);
        for place in [[1.1, 1.1], [1.2, 1.3], [1.5, 1.5]] {
            user.send([Event::Moved(at(place))]);
        }
        user.send([Event::Released(Button::Left)]);
        let value = user.app.model.draft().value("sketch", "c").unwrap();
        assert_eq!(value, "point 1.5, 1.5");
        // One step takes it back.
        user.app.model.editor.undo();
        assert!(user.text().contains("c = point 1, 1"));
    }
}
