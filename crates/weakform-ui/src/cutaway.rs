//! Bodies of which a part is cut away, and plane models that are revolved around their axis.
//!
//! The mesh and the solution have the same settings, as they have the same camera.

use weakform_model::Cut;
use weakform_render::View;

use crate::app::{Model, Tab};
use crate::controls::{Entry, Ui, id};
use crate::display::group;
use crate::forms::{LINE, MARGIN, inner, plain};
use crate::icons::Icon;
use crate::list::Row;
use crate::paint::Rect;
use crate::popup::Popup;
use crate::steady::{decimals, decimals_of};
use crate::view::Camera;
use crate::worker::number;

/// Three quarters show what is inside.
const USUAL_ANGLE: f64 = 270.0;
/// Limits of the angle and its steps on the slider, in degrees.
const ANGLES: [f64; 2] = [1.0, 360.0];
const ANGLE_STEP: f64 = 5.0;
const BODY_AXES: &[&str] = &["x", "y", "z"];

/// Names and limits of the coordinates of a body.
type Room = (&'static [&'static str], [[f64; 3]; 2]);

impl Model {
    /// Whether a plane model can be shown as a body.
    pub(crate) fn can_revolve(&self) -> bool {
        self.visible_mesh().is_some_and(|mesh| mesh.can_revolve)
    }

    fn is_revolved(&self) -> bool {
        self.display.cutaway.revolution.is_some() && self.can_revolve()
    }

    /// Whether the picture shows a body without the planes in which streamlines are visible.
    pub(crate) fn is_closed(&self) -> bool {
        let is_full = |angle: f64| angle >= ANGLES[1];
        let revolution = self.display.cutaway.revolution;
        self.mesh_dimension() == 3 || self.is_revolved() && revolution.is_some_and(is_full)
    }

    /// The coordinates of the body in the picture, if there is one that can be cut.
    pub(crate) fn body(&self) -> Option<Room> {
        let mesh = self.visible_mesh()?;
        if mesh.is_solid {
            return Some((self.axes(), mesh.limits));
        }
        let [low, high] = mesh.limits;
        let radius = high[0].max(-low[0]);
        let limits = [[-radius, -radius, low[1]], [radius, radius, high[1]]];
        self.is_revolved().then_some((BODY_AXES, limits))
    }

    fn cut_along(&mut self, axis: Option<usize>) {
        let Some(room) = self.body() else {
            return;
        };
        self.display.cutaway.cut = axis.map(|axis| {
            let middle = (room.1[0][axis] + room.1[1][axis]) / 2.0;
            let cut = Cut {
                axis,
                position: middle,
                is_flipped: false,
            };
            let position = rounded(middle, (cut, room));
            Cut { position, ..cut }
        });
        self.complaint = None;
    }

    /// Cuts a body where the most is visible from the present direction, or makes it whole.
    pub(crate) fn toggle_cut(&mut self, view: View) {
        let axis = match (self.display.cutaway.cut, view) {
            (Some(_), _) => None,
            (None, View::Angles { around, above }) if above.abs() < 60.0 => {
                let (sin, cos) = around.to_radians().sin_cos();
                Some(usize::from(cos.abs() >= sin.abs()))
            }
            _ => Some(2),
        };
        self.cut_along(axis);
    }

    pub(crate) fn toggle_revolution(&mut self) {
        let revolution = &mut self.display.cutaway.revolution;
        *revolution = match revolution {
            Some(_) => None,
            None => Some(USUAL_ANGLE),
        };
        // The plane has other coordinates.
        self.display.cutaway.cut = None;
        self.mesh_camera = Camera::default();
        self.complaint = None;
    }

    /// Whether single domains can be hidden in the present tab.
    pub(crate) fn can_hide(&self) -> bool {
        let is_shape = self.visible_mesh().is_some_and(|mesh| mesh.dimension > 1);
        is_shape && matches!(self.tab, Tab::Mesh | Tab::Quantity)
    }

    /// Whether something is cut away of which single domains can be excluded.
    pub(crate) fn is_open(&self) -> bool {
        let is_cut = self.display.cutaway.cut.is_some() && self.body().is_some();
        is_cut || self.is_revolved() && !self.is_closed()
    }

    pub(crate) fn is_hidden(&self, domain: &str) -> bool {
        self.can_hide()
            && self
                .display
                .cutaway
                .hidden
                .iter()
                .any(|name| name == domain)
    }

    /// The buttons at the end of the row of a domain in the list.
    pub(crate) fn domain_buttons(&mut self, ui: &mut Ui, row: &mut Rect, domain: &str) {
        if !self.can_hide() || domain.is_empty() {
            return;
        }
        let is_over = ui.is_over(*row);
        let mut button = |ui: &mut Ui, icon, hint: &str, is_possible| {
            let place = row.take_right(24.0);
            let middle = place.middle();
            let place = Rect::new(middle[0] - 11.0, middle[1] - 11.0, 22.0, 22.0);
            ui.tool_button(id(("domain", hint, domain)), place, icon, hint, is_possible)
        };
        let is_hidden = self.is_hidden(domain);
        if is_hidden || is_over {
            let names = self.visible_mesh().map_or(&[][..], |mesh| &mesh.domains);
            let shown = names.iter().filter(|name| !self.is_hidden(name));
            // Something has to remain.
            let (icon, hint, is_possible) = match is_hidden {
                true => (Icon::Hidden, "Show Domain", true),
                false => (Icon::Eye, "Hide Domain", shown.count() > 1),
            };
            if button(ui, icon, hint, is_possible) {
                toggle(&mut self.display.cutaway.hidden, domain);
                self.complaint = None;
            }
        }
        let is_whole = self.display.cutaway.whole.iter().any(|name| name == domain);
        if self.is_open() && !is_hidden && (is_whole || is_over) {
            let (icon, hint) = match is_whole {
                true => (Icon::Cube, "Include in Cut"),
                false => (Icon::Clip, "Exclude from Cut"),
            };
            if button(ui, icon, hint, true) {
                toggle(&mut self.display.cutaway.whole, domain);
                self.complaint = None;
            }
        }
    }

    /// Asks for the mesh as it has to be visible.
    pub(crate) fn request_cutaway(&mut self) {
        let wanted = &self.display.cutaway;
        self.worker.set_cutaway(wanted);
        if self.tab != Tab::Mesh || self.is_cutting {
            return;
        }
        if let Some(mesh) = self.visible_mesh().filter(|mesh| mesh.cutaway != *wanted) {
            self.worker.cut(mesh);
            self.is_cutting = true;
        }
    }

    /// The settings above the picture, as long as there is something to set.
    pub(crate) fn cutaway_row(&mut self, ui: &mut Ui, area: &mut Rect) {
        let Some(room) = self.body() else { return };
        let is_revolved = self.is_revolved();
        let cut = self.display.cutaway.cut;
        if !is_revolved && cut.is_none() {
            return;
        }
        let mut row = area.take_top(36.0);
        row.take_left(MARGIN);
        row.take_right(MARGIN);
        let label = |ui: &mut Ui, row: &mut Rect, text: &str| {
            let place = row.take_left(crate::controls::width(text) + 10.0);
            ui.short_label(text, place, ui.theme.soft);
        };
        if is_revolved {
            label(ui, &mut row, "Revolution");
            let field = row.take_left(80.0);
            self.angle_field(ui, field, "row angle");
            row.take_left(10.0);
            if cut.is_none() {
                row.right = row.right.min(row.left + 320.0);
                self.angle_slider(ui, row, "row angle slider");
                return;
            }
        }
        let Some(cut) = cut else { return };
        label(ui, &mut row, "Clip plane");
        let field = row.take_left(60.0);
        self.cut_axis(ui, field, "row cut axis", room);
        row.take_left(8.0);
        let field = row.take_left(110.0);
        self.cut_position(ui, field, "row cut", (cut, room));
        row.take_left(8.0);
        self.cut_side(ui, row.take_left(84.0), "row cut side");
        row.take_left(8.0);
        if row.width() > 60.0 {
            row.right = row.right.min(row.left + 320.0);
            self.cut_slider(ui, row, "row cut position", (cut, room));
        }
    }

    /// The settings among others for the solution.
    pub(crate) fn cutaway_rows(&mut self, ui: &mut Ui, rows: &mut Rect) {
        if self.can_revolve() {
            group(ui, rows, "Revolution");
            let row = rows.take_top(LINE);
            let is_revolved = self.is_revolved();
            if ui.check_box(id("revolved"), row, "3D revolution", is_revolved) {
                self.toggle_revolution();
            }
            if is_revolved {
                let row = rows.take_top(LINE);
                let field = self.labelled(ui, row, "Angle");
                self.angle_field(ui, field, "angle");
                self.angle_slider(ui, rows.take_top(LINE), "angle slider");
            }
        }
        let Some(room) = self.body() else { return };
        group(ui, rows, "Clip Plane");
        let row = rows.take_top(LINE);
        let field = self.labelled(ui, row, "Normal");
        self.cut_axis(ui, field, "cut axis", room);
        let Some(cut) = self.display.cutaway.cut else {
            return;
        };
        let row = rows.take_top(LINE);
        let field = self.labelled(ui, row, "Position");
        self.cut_position(ui, field, "cut", (cut, room));
        self.cut_slider(ui, rows.take_top(LINE), "cut position", (cut, room));
        self.cut_side(ui, rows.take_top(LINE), "cut side");
    }

    fn angle_field(&mut self, ui: &mut Ui, area: Rect, name: &str) {
        let angle = self.display.cutaway.revolution.unwrap_or(USUAL_ANGLE);
        let entry = Entry {
            unit: "°",
            ..Entry::default()
        };
        let is_possible = |angle: f64| (ANGLES[0]..=ANGLES[1]).contains(&angle);
        let place = (number(angle), entry);
        let new = Self::number_text_field(ui, area, name, (&place.0, place.1), is_possible);
        if let Some(Some(angle)) = new {
            self.display.cutaway.revolution = Some(angle);
            self.complaint = None;
        }
    }

    fn angle_slider(&mut self, ui: &mut Ui, area: Rect, name: &str) {
        let [low, high] = ANGLES;
        let angle = self.display.cutaway.revolution.unwrap_or(USUAL_ANGLE);
        if let Some(part) = ui.slider(id(name), area, (angle - low) / (high - low)) {
            let angle = low + part * (high - low);
            let angle = ((angle / ANGLE_STEP).round() * ANGLE_STEP).clamp(ANGLE_STEP, high);
            self.display.cutaway.revolution = Some(angle);
            self.complaint = None;
        }
    }

    fn cut_axis(&mut self, ui: &mut Ui, field: Rect, name: &str, (axes, _): Room) {
        const NONE: &str = "None";
        let chosen = self.display.cutaway.cut.map_or(NONE, |cut| axes[cut.axis]);
        if let Some(at) = ui.drop_down(id(name), inner(field), plain(chosen)) {
            let names = [NONE].iter().chain(axes);
            let names = names.map(|name| Row::new(name, "")).collect();
            self.popup = Some(Popup::menu(names, at, move |model, name| {
                model.cut_along(axes.iter().position(|axis| *axis == name));
            }));
        }
    }

    fn cut_position(&mut self, ui: &mut Ui, field: Rect, name: &str, place: (Cut, Room)) {
        let (cut, _) = place;
        let digits = digits(place);
        let mut text = number(cut.position);
        if !text.contains('e') && decimals(&text) < digits {
            // As long as the others that the slider reaches.
            text = format!("{:.digits$}", cut.position);
        }
        let entry = Entry {
            unit: "m",
            ..Entry::default()
        };
        let new = Self::number_text_field(ui, field, name, (&text, entry), |_| true);
        if let Some(Some(position)) = new {
            self.change_cut(Cut { position, ..cut });
        }
    }

    fn cut_slider(&mut self, ui: &mut Ui, area: Rect, name: &str, place: (Cut, Room)) {
        let (cut, (_, limits)) = place;
        let [low, high] = [0, 1].map(|i| limits[i][cut.axis]);
        let part = (cut.position - low) / (high - low).max(1e-300);
        if let Some(part) = ui.slider(id(name), area, part) {
            // At the ends, the plane would touch a side, which hides all or nothing.
            let part = ((part * STEPS).round() / STEPS).clamp(0.5 / STEPS, 1.0 - 0.5 / STEPS);
            let position = rounded(low + part * (high - low), place);
            self.change_cut(Cut { position, ..cut });
        }
    }

    fn cut_side(&mut self, ui: &mut Ui, area: Rect, name: &str) {
        let Some(cut) = self.display.cutaway.cut else {
            return;
        };
        if ui.check_box(id(name), area, "Flip side", cut.is_flipped) {
            let is_flipped = !cut.is_flipped;
            self.change_cut(Cut { is_flipped, ..cut });
        }
    }

    fn change_cut(&mut self, cut: Cut) {
        if self.display.cutaway.cut != Some(cut) {
            self.display.cutaway.cut = Some(cut);
            self.complaint = None;
        }
    }
}

/// Adds a name, or removes it if it is there.
fn toggle(names: &mut Vec<String>, name: &str) {
    match names.iter().position(|known| known == name) {
        Some(index) => drop(names.remove(index)),
        None => names.push(name.to_owned()),
    }
}

/// Positions of the slider.
const STEPS: f64 = 200.0;

/// Decimal places that tell the positions of the slider apart.
fn digits((cut, (_, limits)): (Cut, Room)) -> usize {
    let length = limits[1][cut.axis] - limits[0][cut.axis];
    decimals_of(length.max(1e-12) / STEPS) + 1
}

/// A position with as many decimal places as those of the slider.
fn rounded(position: f64, place: (Cut, Room)) -> f64 {
    let digits = digits(place);
    let text = format!("{position:.digits$}");
    // Without a sign in front of zero
    text.parse()
        .map_or(position, |position: f64| position + 0.0)
}
