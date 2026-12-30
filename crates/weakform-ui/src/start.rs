//! The page that a session begins with: new models, tutorials, examples and recent files.

use std::path::{Path, PathBuf};

use crate::app::{Model, Next};
use crate::change::Draft;
use crate::controls::{CORNER, Ui, id};
use crate::icons::{Icon, section_icon};
use crate::list::{ROW, Row, list, matching};
use crate::paint::Rect;
use crate::settings;
use crate::tutorial::TUTORIALS;

/// An example that needs no other files.
struct Example {
    title: &'static str,
    /// The section whose sign it gets.
    physics: &'static str,
    remark: &'static str,
    text: &'static str,
}

macro_rules! example {
    ($file:literal, $physics:literal, $title:literal, $remark:literal) => {
        Example {
            title: $title,
            physics: $physics,
            remark: $remark,
            text: include_str!(concat!("../../../examples/", $file, ".model")),
        }
    };
}

/// Examples in the order of their physics.
const EXAMPLES: [Example; 48] = [
    example!(
        "cantilever",
        "solid",
        "Cantilever Arm",
        "Shape optimization"
    ),
    example!(
        "plastic_plate",
        "solid",
        "Plate with Hole",
        "Plasticity, residual stress"
    ),
    example!(
        "column",
        "solid",
        "Loaded Column",
        "Buckling, frequency sweep"
    ),
    example!("response", "solid", "Vibrating Bar", "Frequency response"),
    example!("steam_pipe", "solid", "Steam Pipe", "Creep, 10 years"),
    example!("roller", "solid", "Roller on Plate", "Contact"),
    example!(
        "seal",
        "solid",
        "Rubber Seal",
        "Hyperelasticity, contact, friction"
    ),
    example!("floor", "plate", "Concrete Floor", "Plate bending"),
    example!("tank", "shell", "Water Tank", "Shell, hydrostatic load"),
    example!(
        "board",
        "heat",
        "Circuit Board Trace",
        "Joule heating, thin film"
    ),
    example!(
        "chip",
        "heat",
        "Chip with Heat Sink",
        "Conduction, convection"
    ),
    example!(
        "laser",
        "heat",
        "Laser on Plate",
        "Moving source, adaptive mesh"
    ),
    example!("wax", "heat", "Phase-Change Cooling", "Melting"),
    example!(
        "oven",
        "heat",
        "Vacuum Oven",
        "Surface-to-surface radiation"
    ),
    example!(
        "combustion_chamber",
        "heat",
        "Combustion Chamber",
        "Radiation in a participating medium"
    ),
    example!(
        "round_furnace",
        "heat",
        "Round Furnace",
        "Radiation around an axis"
    ),
    example!(
        "saturated_rod",
        "heat",
        "Saturated Steel Rod",
        "Periodic study over 90000 cycles"
    ),
    example!(
        "glass_plate",
        "heat",
        "Cooling Glass Plate",
        "Radiation in bands of wavelengths"
    ),
    example!("thermostat", "heat", "Room with Thermostat", "Control loop"),
    example!(
        "heat_sink",
        "flow",
        "Heated Block in Channel",
        "Flow, heat transfer"
    ),
    example!(
        "junction",
        "flow",
        "Pipe Junction",
        "3D flow, conjugate heat transfer"
    ),
    example!(
        "backward_step",
        "flow",
        "Backward-Facing Step",
        "Turbulence"
    ),
    example!("wing", "flow", "Airfoil", "Turbulence, boundary layers"),
    example!("stirrer", "flow", "Rotating Lid", "Axisymmetric swirl flow"),
    example!("bubble", "flow", "Rising Bubble", "Two-phase flow"),
    example!(
        "boiling",
        "phases",
        "Film Boiling",
        "Evaporation, heat transfer"
    ),
    example!(
        "thermocouple",
        "flow",
        "Thermocouple Wire",
        "Vortex shedding, separate time scale"
    ),
    example!(
        "flap",
        "flow",
        "Flexible Flap",
        "Fluid-structure interaction"
    ),
    example!("nozzle", "gas", "Supersonic Nozzle", "Compressible flow"),
    example!(
        "wedge",
        "gas",
        "Oblique Shock",
        "Compressible flow, Mach 2.5"
    ),
    example!(
        "mhd",
        "gas",
        "Supersonic MHD Flow",
        "Lorentz force, separate gas mesh"
    ),
    example!("fuse", "electric", "Fuse", "Joule heating, transient"),
    example!(
        "switch",
        "electric",
        "Microswitch",
        "Electrostatic actuation"
    ),
    example!(
        "electromagnet",
        "magnetic",
        "Electromagnet",
        "Axisymmetric magnetostatics"
    ),
    example!(
        "magnets",
        "magnetic",
        "Disc Magnets",
        "Force over distance, unbounded exterior"
    ),
    example!(
        "induction_furnace",
        "magnetic",
        "Induction Furnace",
        "Eddy currents, heat transfer"
    ),
    example!(
        "battery",
        "electrolyte",
        "Lithium-Ion Cell",
        "Porous electrodes, discharge"
    ),
    example!(
        "transistor",
        "semiconductor",
        "Field-Effect Transistor",
        "Current over gate voltage"
    ),
    example!(
        "lens",
        "particles",
        "Electron Lens",
        "Beam focus over lens voltage"
    ),
    example!(
        "burning_glass",
        "rays",
        "Burning Glass",
        "Refraction, heating of a plate"
    ),
    example!(
        "antenna",
        "waves",
        "Rod Antenna",
        "Radiation, absorbing layer"
    ),
    example!(
        "filter",
        "waves",
        "Waveguide Filter",
        "S-parameters over frequency"
    ),
    example!(
        "microwave",
        "waves",
        "Microwave Heating",
        "Waveguide, heat transfer"
    ),
    example!("muffler", "sound", "Muffler", "Transmission loss"),
    example!("horn", "sound", "Horn", "Directivity, unbounded exterior"),
    example!("crack", "state", "Cracking Bar", "User-defined damage law"),
    example!(
        "pattern",
        "equation",
        "Reaction-Diffusion Pattern",
        "User-defined PDE"
    ),
    example!(
        "pellets",
        "equation",
        "Catalyst Pellets",
        "Two-scale model of a packed bed"
    ),
];

/// What a new model can begin with: title, remark, sign and kind of the base shape, or no kind
/// for a file.
const BEGINNINGS: [(&str, &str, Icon, Option<&str>); 6] = [
    (
        "2D Rectangle",
        "Plane or axisymmetric",
        Icon::Rectangle,
        Some("Rectangle"),
    ),
    (
        "2D Sketch",
        "Lines, arcs, circles; extrusion, revolution",
        Icon::Line,
        Some("Sketch"),
    ),
    ("3D Box", "Block", Icon::Cube, Some("Box")),
    (
        "3D Solid Shapes",
        "Union, difference, intersection",
        Icon::Layers,
        Some("Solid Shapes"),
    ),
    (
        "1D Interval",
        "Rod, beam, layer",
        Icon::Beam,
        Some("Interval"),
    ),
    ("CAD or Mesh File", "STEP, STL, DXF, MSH", Icon::Open, None),
];

const CARD: f64 = 50.0;
const GAP: f64 = 8.0;

/// The state of the page.
#[derive(Default)]
pub struct Start {
    pub is_open: bool,
    recent: Vec<PathBuf>,
}

impl Start {
    pub fn open(&mut self) {
        self.is_open = true;
        self.recent = settings::recent();
        self.recent.retain(|path| path.is_file());
    }
}

/// A row with a sign, a title and a remark below it. Returns whether it was clicked.
fn card(ui: &mut Ui, area: Rect, (icon, kind): (Icon, usize), title: &str, remark: &str) -> bool {
    let theme = ui.theme;
    let response = ui.touch(id(("card", title)), area);
    let (edge, ground) = match response.is_hovered {
        true => (theme.accent, theme.hover),
        false => (theme.edge, theme.surface),
    };
    ui.paint.frame(area, CORNER + 2.0, edge, ground);
    let mut inner = area.inset(8.0);
    let sign = inner.take_left(34.0);
    let sign = Rect::new(sign.left + 1.0, sign.top + 1.0, 32.0, 32.0);
    let color = theme.kinds[kind];
    let ground = crate::theme::faded(color, theme.surface);
    ui.paint.fill_round(sign, 7.0, ground);
    ui.paint.icon(icon, sign.middle(), 19.0, color);
    inner.take_left(10.0);
    ui.title(title, inner.take_top(17.0), theme.ink);
    ui.short_label(remark, inner, theme.faint);
    response.is_clicked
}

fn heading(ui: &mut Ui, area: &mut Rect, title: &str) {
    let row = area.take_top(32.0);
    ui.title(title, row, ui.theme.ink);
}

impl Model {
    /// Shows the page in the place of the model.
    pub(crate) fn start_page(&mut self, ui: &mut Ui, area: Rect) {
        const WIDEST: f64 = 1080.0;
        const COLUMN: f64 = 400.0;
        Self::panel(ui, area);
        let mut area = area.inset(20.0);
        let excess = (area.width() - WIDEST).max(0.0) / 2.0;
        area.left += excess;
        area.right -= excess;
        if let Some((note, false)) = &self.note {
            let row = area.take_top(32.0);
            ui.short_label(note, row, ui.theme.error);
        }
        let mut left = area.take_left(COLUMN.min(0.45 * area.width()));
        area.take_left(32.0);
        heading(ui, &mut left, "New Model");
        for (title, remark, icon, kind) in BEGINNINGS {
            let place = left.take_top(CARD);
            left.take_top(GAP);
            if card(ui, place, (icon, 0), title, remark) {
                match kind {
                    Some(kind) => self.begin(kind),
                    None => self.proceed(Next::Open),
                }
            }
        }
        left.take_top(GAP);
        heading(ui, &mut left, "Tutorials");
        for (index, tutorial) in TUTORIALS.iter().enumerate() {
            let place = left.take_top(CARD);
            left.take_top(GAP);
            let remark = format!("{}, {} steps", tutorial.remark, tutorial.steps.len());
            let sign = section_icon(tutorial.physics);
            if card(ui, place, sign, tutorial.title, &remark) {
                self.begin_tutorial(index);
            }
        }
        if !self.start.recent.is_empty() {
            heading(ui, &mut area, "Recent Files");
            for path in self.start.recent.clone() {
                let name = path.file_name().unwrap_or_default().to_string_lossy();
                let folder = path.parent().unwrap_or(Path::new("")).display().to_string();
                let mut row = area.take_top(ROW);
                let response = ui.touch(id(("recent", &path)), row);
                if response.is_hovered {
                    ui.paint.fill_round(row, CORNER, ui.theme.hover);
                }
                row.take_left(8.0);
                let title = row.take_left(0.4 * row.width());
                ui.short_label(&name, title, ui.theme.ink);
                row.take_left(10.0);
                ui.short_label(&folder, row, ui.theme.faint);
                if response.is_clicked {
                    self.load(&path);
                    return;
                }
            }
            area.take_top(2.0 * GAP);
        }
        let mut head = area.take_top(32.0);
        let field = head.take_right(200.0).inset(2.0);
        ui.title("Examples", head, ui.theme.ink);
        self.example_list(ui, area, field);
    }

    fn example_list(&mut self, ui: &mut Ui, area: Rect, field: Rect) {
        let entry = crate::controls::Entry {
            value: &self.start_filter,
            placeholder: "Filter",
            ..Default::default()
        };
        if let Some(text) = ui.field(id("example filter"), field, entry) {
            self.start_filter = text;
        }
        let rows: Vec<Row> = (EXAMPLES.iter())
            .map(|example| Row {
                icon: Some(section_icon(example.physics)),
                ..Row::titled(example.title, example.title, example.remark)
            })
            .collect();
        let rows = matching(&rows, self.start_filter.trim());
        if rows.is_empty() {
            ui.short_label("No matching examples", area, ui.theme.faint);
        }
        let clicked = list(ui, id("examples"), area, (&rows, None), None);
        if let Some(row) = clicked.and_then(|index| rows.get(index)) {
            let example = EXAMPLES.iter().find(|example| example.title == row.value);
            if let Some(example) = example {
                self.path = None;
                self.reset(example.text);
            }
        }
    }

    /// Starts a new model with a kind of shape.
    pub(crate) fn begin(&mut self, kind: &str) {
        let mut draft = Draft {
            lines: vec!["[geometry]".to_owned()],
        };
        draft.set_kind("geometry", kind);
        self.path = None;
        self.reset(&draft.lines.join("\n"));
        self.selected_section = Some("geometry".to_owned());
        if kind == "Sketch" {
            self.tab = crate::app::Tab::Sketch;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn examples_need_no_other_files() {
        for example in &EXAMPLES {
            let lines: Vec<String> = example.text.lines().map(str::to_owned).collect();
            for part in crate::outline::read(&lines) {
                let is_input = |key: &str| ["step", "stl", "dxf", "msh", "foam"].contains(&key);
                let has_input = part.name() == "geometry"
                    && part.items.iter().any(|item| is_input(&item.key))
                    || part.path[0] == "table" && part.items.iter().any(|item| item.key == "file");
                assert!(!has_input, "{}", example.title);
            }
        }
    }
}
