//! Tutorials that lead through the steps of a simulation in the program itself.
//!
//! Each step names what has to be set, and a ring marks the control that comes next. The
//! model tells when a step is done, whichever way it was reached.

use crate::app::{Model, Tab};
use crate::controls::{Style, Ui, id, paragraph_height, width};
use crate::icons::{Icon, section_icon};
use crate::outline::Part;
use crate::paint::{Paint, Rect};

pub struct Step {
    title: &'static str,
    /// What has to be done.
    task: &'static str,
    /// Technical background or a result to compare with.
    remark: &'static str,
    /// Texts of the controls that lead there. The last one that is visible is marked.
    path: &'static [&'static str],
    is_done: fn(&Model) -> bool,
    perform: fn(&mut Model),
}

pub struct Tutorial {
    pub title: &'static str,
    pub remark: &'static str,
    /// The section whose sign it gets.
    pub physics: &'static str,
    /// Kind of the base shape in the first step.
    begin: &'static str,
    pub steps: &'static [Step],
}

/// Where the user is in a tutorial.
#[derive(Clone, Copy, Debug)]
pub struct Progress {
    tutorial: usize,
    step: usize,
    /// Whether the step was done when it began. It only goes on by itself if not.
    was_done: bool,
}

/// The value of a condition at a boundary, with all its keys in the text.
fn condition(model: &Model, physics: &str, boundary: &str, key: &str) -> Option<String> {
    let parts = model.parts();
    let is_there = |part: &&Part| {
        let list = part.items.iter().find(|item| item.key == "boundaries");
        part.path.len() == 2
            && part.path[0] == physics
            && match list {
                Some(list) => list.value.split(',').any(|name| name.trim() == boundary),
                None => part.path[1] == boundary,
            }
    };
    let mut items = parts.iter().filter(is_there).flat_map(|part| &part.items);
    items
        .find(|item| item.key == key)
        .map(|item| item.value.clone())
}

fn value(model: &Model, section: &str, key: &str) -> Option<String> {
    model.draft().value(section, key)
}

fn has_section(model: &Model, root: &str) -> bool {
    model.parts().iter().any(|part| part.path[0] == root)
}

/// Whether a list of numbers has certain values.
fn is_list(text: Option<String>, wanted: &[f64]) -> bool {
    let Some(text) = text else { return false };
    let numbers: Vec<Option<f64>> = text
        .split(',')
        .map(|part| part.trim().parse().ok())
        .collect();
    let is_near = |(number, wanted): (&Option<f64>, &f64)| {
        number.is_some_and(|number| (number - wanted).abs() <= 1e-9 * wanted.abs())
    };
    numbers.len() == wanted.len() && numbers.iter().zip(wanted).all(is_near)
}

/// Changes the model like the forms do.
fn change(model: &mut Model, section: &str, entries: &[(&str, &str)]) {
    let mut draft = model.draft();
    draft.add_section(section);
    for (key, value) in entries {
        draft.set(section, key, Some(value));
    }
    model.accept_draft(draft);
    model.select(section.to_owned());
}

/// Whether there is a derived value of a formula.
fn has_result(model: &Model, kind: &str, formula: &str) -> bool {
    let draft = model.draft();
    let items = draft.part("results").map_or(Vec::new(), |part| part.items);
    items.iter().any(|item| {
        let known = item.value.split_once(':');
        known.is_some_and(|(k, f)| k.trim() == kind && f.trim() == formula)
    })
}

fn is_solved(model: &Model) -> bool {
    model.has_current_solution()
}

/// Before the names of sections in the list.
const IN_LIST: char = '<';
/// Before the names of boundaries in the picture.
const IN_PICTURE: char = '@';

/// What the list with the quantity in the picture is called.
pub(crate) const QUANTITY: &str = "Quantity in Picture";
const SOLVE: &str = "Solve";

pub const TUTORIALS: [Tutorial; 2] = [BEAM, PLATE];

const BEAM: Tutorial = Tutorial {
    title: "Cantilever Beam",
    remark: "Load, stress, derived values, sweep",
    physics: "solid",
    begin: "Box",
    steps: &[
        Step {
            title: "Geometry",
            task: "Base Shape: Box, 200 × 20 × 20 mm. Set x1 = 0.2, y1 = 0.02, z1 = 0.02.",
            remark: "Lengths in m. Faces are named x_min, x_max, y_min, ...",
            path: &["<Base Shape", "x1"],
            is_done: |model| is_list(value(model, "geometry", "box"), &BEAM_SIZE),
            perform: |model| change(model, "geometry", &[("box", "0, 0, 0, 0.2, 0.02, 0.02")]),
        },
        Step {
            title: "Material",
            task: "Tab Physics, Materials: +, Material, steel.",
            remark: "Library values appear in gray. A value entered in a field replaces them.",
            path: &["<Physics", "Add: materials", "Material", "steel"],
            is_done: |model| has_section(model, "material"),
            perform: |model| change(model, "material.steel", &[("like", "steel")]),
        },
        Step {
            title: "Physics",
            task: "Physics: +, Solid Mechanics.",
            remark: "Any number of physics can be combined. Couplings follow from shared domains.",
            path: &["<Physics", "Add: physics", "Solid Mechanics"],
            is_done: |model| has_section(model, "solid"),
            perform: |model| change(model, "solid", &[]),
        },
        Step {
            title: "Support",
            task: "Click face x_min in the picture. +, Condition: Fixed support.",
            remark: "Drag: rotate. Right button: move. Wheel: zoom.",
            path: &["<Physics", "@x_min", "Condition", "Fixed support"],
            is_done: |model| condition(model, "solid", "x_min", "fixed").is_some(),
            perform: |model| change(model, "solid.x_min", &[("fixed", "")]),
        },
        Step {
            title: "Load",
            task: "Solid Mechanics: +, Surface traction, x_max. Set z = -1e6.",
            remark: "1 MPa on 20 × 20 mm: F = 400 N downwards.",
            path: &[
                "<Physics",
                "Add Condition: Solid Mechanics",
                "Surface traction",
                "x_max",
                "z",
            ],
            is_done: |model| {
                is_list(
                    condition(model, "solid", "x_max", "force"),
                    &[0.0, 0.0, -1e6],
                )
            },
            perform: |model| change(model, "solid.x_max", &[("force", "0, 0, -1e6")]),
        },
        Step {
            title: "Solution",
            task: "Click Solve or press F5.",
            remark: "Mesh and solver settings are automatic.",
            path: &[SOLVE],
            is_done: is_solved,
            perform: Model::solve,
        },
        Step {
            title: "Stress",
            task: "Tab Solution. Quantity: von_mises.",
            remark: "Bending theory at the support: 6·F·L/h³ = 60 MPa. Peaks at the clamped edge \
                     are singular.",
            path: &["Solution", QUANTITY, "von_mises"],
            is_done: |model| model.tab == Tab::Quantity && model.quantity == "von_mises",
            perform: |model| {
                model.tab = Tab::Quantity;
                model.choose_quantity("von_mises".to_owned());
            },
        },
        Step {
            title: "Derived value",
            task: "Tab Results: +, Derived Values. Name: deflection, Minimum, uz.",
            remark: "Beam theory: F·L³/(3·E·I) = 0.40 mm.",
            path: &[
                "Results",
                "Add: results",
                "Derived Values",
                "Maximum",
                "Minimum",
            ],
            is_done: |model| has_result(model, "min", "uz"),
            perform: |model| change(model, "results", &[("deflection", "min: uz")]),
        },
        Step {
            title: "Parameter",
            task: "Definitions: +, Parameters. Name: load, value: 1e6.",
            remark: "Parameters can be used in every field, also in formulas.",
            path: &["Add: definitions", "Parameters"],
            is_done: |model| {
                value(model, "parameters", "load").is_some_and(|text| !text.is_empty())
            },
            perform: |model| change(model, "parameters", &[("load", "1e6")]),
        },
        Step {
            title: "Load with parameter",
            task: "Tab Physics, x_max: Surface traction z = -load.",
            remark: "Dependent settings are solved again with the new value.",
            path: &["<Physics", "<x_max", "z"],
            is_done: |model| {
                let force = condition(model, "solid", "x_max", "force");
                force.is_some_and(|force| force.contains("load"))
            },
            perform: |model| change(model, "solid.x_max", &[("force", "0, 0, -load")]),
        },
        Step {
            title: "Parametric sweep",
            task: "Tab Study, Variation: +, Parametric Sweep. Parameter: load, values: 0, 1e6, 2e6, 3e6.",
            remark: "One solution per value.",
            path: &["Study", "Add: study", "Parametric Sweep"],
            is_done: |model| value(model, "sweep", "load").is_some_and(|text| text.contains(',')),
            perform: |model| change(model, "sweep", &[("load", "0, 1e6, 2e6, 3e6")]),
        },
        Step {
            title: "Graph",
            task: "Tab Results: +, Graph. Derived values: deflection.",
            remark: "With a sweep, derived values are plotted over the parameter.",
            path: &["Results", "Add: results", "Graph"],
            is_done: |model| has_section(model, "graph"),
            perform: |model| change(model, "graph.deflection", &[("results", "deflection")]),
        },
        Step {
            title: "Solution of the sweep",
            task: "Click Solve or press F5. Tab Solution: slider over the sweep.",
            remark: "Linear elasticity: deflection proportional to the load.",
            path: &[SOLVE],
            is_done: is_solved,
            perform: Model::solve,
        },
        SAVE,
    ],
};

const BEAM_SIZE: [f64; 6] = [0.0, 0.0, 0.0, 0.2, 0.02, 0.02];

/// The rectangle and the circle of the sketch. Names are those of the drawing tools.
const PLATE_SKETCH: [(&str, &str); 9] = [
    ("point1", "point 0, 0"),
    ("point2", "point 0.2, 0"),
    ("point3", "point 0.2, 0.1"),
    ("point4", "point 0, 0.1"),
    ("line1", "line point1, point2"),
    ("line2", "line point2, point3"),
    ("line3", "line point3, point4"),
    ("line4", "line point4, point1"),
    ("circle1", "circle 0.1, 0.05, 0.02"),
];

/// Whether the sketch has an entry with a certain first word.
fn has_sketched(model: &Model, kind: &str) -> bool {
    let part = model.draft().part("sketch");
    let items = part.map_or(Vec::new(), |part| part.items);
    items
        .iter()
        .any(|item| item.value.split(' ').next() == Some(kind))
}

fn has_condition(model: &Model, physics: &str, key: &str) -> bool {
    let parts = model.parts();
    let mut conditions = parts
        .iter()
        .filter(|part| part.path.len() == 2 && part.path[0] == physics);
    conditions.any(|part| {
        part.items
            .iter()
            .any(|item| item.key == key && !is_open(&item.value))
    })
}

/// Whether a value still has to be entered. Switches have none.
fn is_open(value: &str) -> bool {
    value.split(',').any(|part| part.trim().is_empty())
}

const PLATE: Tutorial = Tutorial {
    title: "Heated Plate with Hole",
    remark: "Sketch, heat transfer, thermal stress",
    physics: "heat",
    begin: "Sketch",
    steps: &[
        Step {
            title: "Outline",
            task: "Tab Sketch. Tool Rectangle: two opposite corners.",
            remark: "Exact coordinates: Sketch in the list. Example: 0, 0 and 0.2, 0.1.",
            path: &["Sketch", "Rectangle"],
            is_done: |model| has_sketched(model, "line"),
            perform: |model| change(model, "sketch", &PLATE_SKETCH[..8]),
        },
        Step {
            title: "Hole",
            task: "Tool Circle: center, then a point on the circle.",
            remark: "Select: drag points and curves.",
            path: &["Circle"],
            is_done: |model| has_sketched(model, "circle"),
            perform: |model| change(model, "sketch", &PLATE_SKETCH[8..]),
        },
        Step {
            title: "Domain",
            task: "Tool Add or Remove Domain: click between outline and hole.",
            remark: "Domains are meshed. Several domains can have different materials.",
            path: &["Add or Remove Domain"],
            is_done: |model| has_sketched(model, "domain"),
            perform: |model| {
                let mut draft = model.draft();
                let part = draft.part("sketch");
                let items = part.map_or(Vec::new(), |part| part.items);
                let of = |kind: &str| -> Vec<String> {
                    let is_kind = |value: &str| value.split(' ').next() == Some(kind);
                    let found = items.iter().filter(|item| is_kind(&item.value));
                    found.map(|item| item.key.clone()).collect()
                };
                let value = format!(
                    "domain {}; {}",
                    of("line").join(", "),
                    of("circle").join("; ")
                );
                draft.set("sketch", "domain1", Some(&value));
                model.accept_draft(draft);
            },
        },
        Step {
            title: "Material",
            task: "Tab Physics, Materials: +, Material, aluminium.",
            remark: "Heat transfer needs the conductivity, solid mechanics Young's modulus and \
                     Poisson's ratio.",
            path: &["<Physics", "Add: materials", "Material", "aluminium"],
            is_done: |model| has_section(model, "material"),
            perform: |model| change(model, "material.aluminium", &[("like", "aluminium")]),
        },
        Step {
            title: "Heat transfer",
            task: "Physics: +, Heat Transfer.",
            remark: "Boundaries without a condition are insulated.",
            path: &["<Physics", "Add: physics", "Heat Transfer"],
            is_done: |model| has_section(model, "heat"),
            perform: |model| change(model, "heat", &[]),
        },
        Step {
            title: "Hot hole",
            task: "Click the circle in the picture. +, Condition: Temperature = 400.",
            remark: "Temperatures in K.",
            path: &["<Physics", "Mesh", "@circle1", "Condition", "Temperature"],
            is_done: |model| has_condition(model, "heat", "temperature"),
            perform: |model| change(model, "heat.circle1", &[("temperature", "400")]),
        },
        Step {
            title: "Cooling",
            task: "Heat Transfer: +, Convection, line3. h = 50, ambient temperature 293.15.",
            remark: "Further edges: field Boundaries.",
            path: &[
                "<Physics",
                "Add Condition: Heat Transfer",
                "Convection",
                "line3",
            ],
            is_done: |model| has_condition(model, "heat", "convection"),
            perform: |model| change(model, "heat.line3", &[("convection", "50, 293.15")]),
        },
        Step {
            title: "Solid mechanics",
            task: "Physics: +, Solid Mechanics.",
            remark: "Thermal expansion follows from the temperature in the same domain.",
            path: &["<Physics", "Add: physics", "Solid Mechanics"],
            is_done: |model| has_section(model, "solid"),
            perform: |model| change(model, "solid", &[]),
        },
        Step {
            title: "Support",
            task: "Solid Mechanics: +, Fixed support, line4.",
            remark: "Boundaries without a condition are free.",
            path: &[
                "<Physics",
                "Add Condition: Solid Mechanics",
                "Fixed support",
                "line4",
            ],
            is_done: |model| {
                let parts = model.parts();
                let mut parts = parts.iter().filter(|part| part.path[0] == "solid");
                parts.any(|part| part.items.iter().any(|item| item.key == "fixed"))
            },
            perform: |model| change(model, "solid.line4", &[("fixed", "")]),
        },
        Step {
            title: "Solution",
            task: "Click Solve or press F5.",
            remark: "Both physics are solved together.",
            path: &[SOLVE],
            is_done: is_solved,
            perform: Model::solve,
        },
        Step {
            title: "Thermal stress",
            task: "Tab Solution. Quantity: von_mises. Deformed: on.",
            remark: "Displacements are scaled in the picture.",
            path: &["Solution", QUANTITY, "von_mises"],
            is_done: |model| model.tab == Tab::Quantity && model.quantity == "von_mises",
            perform: |model| {
                model.tab = Tab::Quantity;
                model.choose_quantity("von_mises".to_owned());
            },
        },
        Step {
            title: "Accuracy",
            task: "Tab Mesh, Mesh Settings. Accuracy: fine. Solve again and compare.",
            remark: "Automatic alternative: Mesh, Adaptive Refinement with a derived value as goal.",
            path: &["<Mesh", "<Mesh Settings", "Accuracy", "fine"],
            is_done: |model| value(model, "mesh", "accuracy").is_some_and(|text| text == "fine"),
            perform: |model| change(model, "mesh", &[("accuracy", "fine")]),
        },
        SAVE,
    ],
};

const SAVE: Step = Step {
    title: "File",
    task: "Save: Ctrl+S. Tab Model File: the model as text.",
    remark: "The same file runs without the interface: weakform run NAME.model",
    path: &["Save (Ctrl+S), Save As (Ctrl+Shift+S)"],
    is_done: Model::is_saved,
    perform: |model| {
        model.save(None);
    },
};

/// The space between a control and the ring around it.
const GAP: f64 = 3.0;

/// The area of the control with a text or a sign: around it, or on the right of a label.
fn control_at(paint: &Paint, name: &str, [x, y]: [f64; 2]) -> Rect {
    /// Larger areas are pictures or whole lists.
    const HIGHEST: f64 = 60.0;
    let controls = paint.controls.iter().rev();
    let mut small = controls.filter(|area| area.height() <= HIGHEST);
    if let Some(found) = small.clone().find(|area| area.contains([x, y])) {
        return *found;
    }
    let panel = paint.panels.iter().find(|panel| panel.contains([x, y]));
    let is_right = |area: &&Rect| {
        let place = [area.left, y];
        area.left > x && area.contains(place) && panel.is_some_and(|panel| panel.contains(place))
    };
    let text = Rect::new(x - 4.0, y - 10.0, width(name) + 8.0, 20.0);
    small.find(is_right).copied().unwrap_or(text)
}

/// The area of what a step names, if it is visible.
fn place_of(paint: &Paint, name: &str) -> Option<Rect> {
    if let Some(name) = name.strip_prefix(IN_PICTURE) {
        let (_, [x, y]) = paint.labels.iter().find(|(text, _)| text == name)?;
        let size = [width(name) + 8.0, 20.0];
        return Some(Rect::new(
            x - size[0] / 2.0,
            y - size[1] / 2.0,
            size[0],
            size[1],
        ));
    }
    // Lists are above everything else and come last, but sections are in the list.
    let (name, found) = match name.strip_prefix(IN_LIST) {
        Some(name) => (name, paint.texts.iter().find(|(text, _)| text == name)),
        None => (
            name,
            paint.texts.iter().rev().find(|(text, _)| text == name),
        ),
    };
    found.map(|(_, at)| control_at(paint, name, *at))
}

impl Model {
    pub(crate) fn begin_tutorial(&mut self, index: usize) {
        self.begin(TUTORIALS[index].begin);
        self.progress = Some(Progress {
            tutorial: index,
            step: 0,
            was_done: false,
        });
    }

    fn go_to_step(&mut self, step: usize) {
        if let Some(progress) = &mut self.progress {
            progress.step = step;
            let tutorial = &TUTORIALS[progress.tutorial];
            let is_done = tutorial.steps[step].is_done;
            let was_done = is_done(self);
            if let Some(progress) = &mut self.progress {
                progress.was_done = was_done;
            }
        }
    }

    /// The area of the control that comes next.
    pub(crate) fn place_of_next(&self, progress: Progress, paint: &Paint) -> Option<Rect> {
        let step = &TUTORIALS[progress.tutorial].steps[progress.step];
        if (step.is_done)(self) {
            return None;
        }
        let mut names = step.path.iter().rev();
        names.find_map(|name| place_of(paint, name))
    }

    /// Draws a ring around the control that comes next.
    pub(crate) fn mark_control(&self, ui: &mut Ui) {
        let Some(progress) = self.progress.filter(|_| !ui.paint.is_silent()) else {
            return;
        };
        let Some(place) = self.place_of_next(progress, ui.paint) else {
            return;
        };
        let middle = place.middle();
        let mut lit = ui.paint.fronts.clone();
        // An open list hides what is below it.
        if !lit.iter().any(|front| front.contains(middle)) {
            let panel = ui.paint.panels.iter().find(|panel| panel.contains(middle));
            lit.push(panel.copied().unwrap_or(place.inset(-GAP)));
        }
        let theme = ui.theme;
        ui.paint.fade_around(&lit, 10.0, theme.ground, 0.6);
        let place = place.inset(-GAP);
        for (width, part) in [(13.0, 0.12), (9.0, 0.2)] {
            ui.paint.glow(place, 8.0, width, (theme.accent, part));
        }
        ui.paint.ring(place, 8.0, 3.0, theme.accent);
    }

    /// The present step, above the picture. Returns the rest of the area.
    pub(crate) fn tutorial_card(&mut self, ui: &mut Ui, mut area: Rect) -> Rect {
        /// What title, buttons and margins need.
        const FRAME: f64 = 78.0;
        const MARGIN: f64 = 12.0;
        const SPACE: f64 = 8.0;
        let Some(progress) = self.progress else {
            return area;
        };
        let theme = ui.theme;
        let tutorial = &TUTORIALS[progress.tutorial];
        let step = &tutorial.steps[progress.step];
        let is_done = (step.is_done)(self);
        let is_last = progress.step + 1 == tutorial.steps.len();
        if is_done && !progress.was_done && !is_last {
            self.go_to_step(progress.step + 1);
        }
        let lines = |text| paragraph_height(text, area.width() - 2.0 * MARGIN);
        let place = area.take_top(FRAME + lines(step.task) + lines(step.remark));
        area.take_top(SPACE);
        ui.paint.fronts.push(place);
        ui.paint.frame(place, 10.0, theme.accent, theme.panel);
        let mut inner = place.inset(MARGIN);
        inner.top -= 3.0;
        let mut head = inner.take_top(24.0);
        let close = head.take_right(26.0);
        if ui.tool_button(id("end tutorial"), close, Icon::Cross, "End Tutorial", true) {
            self.progress = None;
            return area;
        }
        let count = format!("{} / {}", progress.step + 1, tutorial.steps.len());
        let counter = head.take_right(width(&count) + 12.0);
        ui.short_label(&count, counter, theme.faint);
        let (icon, kind) = section_icon(tutorial.physics);
        let sign = head.take_left(24.0);
        let at = [sign.left + 9.0, sign.middle()[1]];
        ui.paint.icon(icon, at, 17.0, theme.kinds[kind]);
        ui.title(
            &format!("{}: {}", tutorial.title, step.title),
            head,
            theme.ink,
        );
        // How far it is
        let mut row = inner.take_bottom(26.0);
        let next = row.take_right(84.0);
        row.take_right(SPACE);
        let perform = row.take_right(84.0);
        row.take_right(SPACE);
        let back = row.take_right(84.0);
        row.take_right(16.0);
        let line = Rect::new(row.left, row.middle()[1] - 2.0, row.width(), 4.0);
        ui.paint.fill_round(line, 2.0, theme.edge);
        let done = progress.step + usize::from(is_done);
        let part = done as f64 / tutorial.steps.len() as f64;
        let filled = Rect {
            right: line.left + part * line.width(),
            ..line
        };
        ui.paint.fill_round(filled, 2.0, theme.accent);
        let used = ui.paragraph(step.task, inner, theme.ink);
        inner.take_top(used + 1.0);
        ui.paragraph(step.remark, inner, theme.soft);
        if progress.step > 0 && ui.button(id("step back"), back, "Back", Style::Normal) {
            self.go_to_step(progress.step - 1);
        }
        if !is_done && ui.button(id("perform"), perform, "Apply", Style::Normal) {
            (step.perform)(self);
        }
        let (label, style) = match (is_last, is_done) {
            (true, _) => ("Finish", Style::Primary),
            (_, true) => ("Next", Style::Primary),
            _ => ("Skip", Style::Normal),
        };
        if ui.button(id("next step"), next, label, style) {
            if is_last {
                self.progress = None;
            } else {
                self.go_to_step(progress.step + 1);
            }
        }
        area
    }
}
