//! How the solution is shown: its colors, limits and lines, a cut and the deformed shape.

use std::ops::Range;

use weakform_model::{Cut, DENSITIES};
use weakform_render::{Coloring, Look, Map, Picture, Scale, Scene, View};

use crate::app::{Model, Tab};
use crate::catalog::Place;
use crate::controls::{Entry, Style, Ui, id};
use crate::forms::{LINE, MARGIN, inner, key_of, plain, readable};
use crate::icons::Icon;
use crate::list::Row;
use crate::paint::Rect;
use crate::popup::Popup;
use crate::quantities::vectors;
use crate::steady::{decimals, decimals_of};
use crate::worker::{PHASES, Wish, number};

/// Where the limits of the colors come from.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Limits {
    /// The values in the picture.
    #[default]
    Automatic,
    /// The values in the pictures of all solutions.
    Common,
    /// The user.
    Manual,
}

impl Limits {
    const ALL: [(&str, Limits); 3] = [
        ("Automatic", Limits::Automatic),
        ("All solutions", Limits::Common),
        ("Manual", Limits::Manual),
    ];
}

/// What is shown of a quantity besides its values.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Display {
    /// Its range has the limits that were entered.
    pub look: Look,
    pub limits: Limits,
    pub is_deformed: bool,
    /// The factor of the displacement, unless a suitable one is chosen.
    pub deformation: Option<f64>,
    pub cut: Option<Cut>,
    /// The vectors for arrows and for streamlines.
    pub arrows: Option<String>,
    pub streamlines: Option<String>,
    /// How many times as many of them there are along each axis as usual.
    pub density: Option<f64>,
}

/// The most triangles in all pictures that are kept.
const MOST_TRIANGLES: usize = 1_000_000;

/// Pictures that were shown before, so that they appear without waiting.
#[derive(Default)]
pub struct Gallery {
    /// The oldest one comes first.
    pictures: Vec<(Wish, Picture)>,
    /// The limits of the values in pictures, also of those that are gone.
    spans: Vec<(Wish, Option<Span>)>,
}

/// The limits of the values in a picture, and those of a scene along each axis.
#[derive(Clone, Copy)]
struct Span {
    values: [f64; 2],
    bounds: Option<[[f64; 2]; 3]>,
}

fn triangles(picture: &Picture) -> usize {
    match picture {
        Picture::Scene(scene) => scene.triangles.len(),
        Picture::Curves(_) => 1,
    }
}

/// The smallest and the largest value in a picture.
fn span(picture: &Picture) -> Option<[f64; 2]> {
    let widen = |[low, high]: [f64; 2], value: f64| [low.min(value), high.max(value)];
    let start = [f64::INFINITY, f64::NEG_INFINITY];
    let [low, high] = match picture {
        Picture::Scene(scene) => {
            let values = scene.triangles.iter().flat_map(|triangle| triangle.values);
            values.filter(|value| value.is_finite()).fold(start, widen)
        }
        Picture::Curves(curves) => {
            let parts = curves.series.iter().flat_map(|series| &series.parts);
            let values = parts.flatten().map(|point| point[1]);
            values.filter(|value| value.is_finite()).fold(start, widen)
        }
    };
    (low <= high).then_some([low, high])
}

impl Gallery {
    pub fn clear(&mut self) {
        *self = Gallery::default();
    }

    pub fn take(&mut self, wish: &Wish) -> Option<Picture> {
        let index = self.pictures.iter().position(|(known, _)| known == wish)?;
        Some(self.pictures.remove(index).1)
    }

    pub fn keep(&mut self, wish: Wish, picture: Picture) {
        self.take(&wish);
        self.pictures.push((wish, picture));
        let count = |pictures: &[(Wish, Picture)]| -> usize {
            pictures.iter().map(|(_, picture)| triangles(picture)).sum()
        };
        while count(&self.pictures) > MOST_TRIANGLES {
            self.pictures.remove(0);
        }
    }

    /// Remembers the limits of the values, or that there is no picture.
    pub fn note(&mut self, wish: &Wish, picture: Option<&Picture>) {
        /// As many as there are for some quantities of a long study.
        const MOST: usize = 2000;
        if self.spans.iter().all(|(known, _)| known != wish) {
            if self.spans.len() == MOST {
                self.spans.remove(0);
            }
            let span = picture.and_then(|picture| {
                let bounds = match picture {
                    Picture::Scene(scene) => Some(scene.bounds()),
                    Picture::Curves(_) => None,
                };
                Some(Span {
                    values: span(picture)?,
                    bounds,
                })
            });
            self.spans.push((wish.clone(), span));
        }
    }

    fn known(&self, wish: &Wish) -> Option<Option<Span>> {
        let found = self.spans.iter().find(|(known, _)| known == wish);
        found.map(|(_, span)| *span)
    }

    /// The common limits of several pictures, as far as they are known.
    fn common(&self, wishes: &[Wish]) -> [Option<f64>; 2] {
        let spans = wishes.iter().filter_map(|wish| self.known(wish).flatten());
        let spans = spans.map(|span| span.values);
        let found = spans.reduce(joined);
        found.map_or([None; 2], |limits| limits.map(Some))
    }
}

/// Limits with everything in two others.
fn joined(a: [f64; 2], b: [f64; 2]) -> [f64; 2] {
    [a[0].min(b[0]), a[1].max(b[1])]
}

/// Limits with zero in the middle where the colors make a difference between signs.
fn centered(limits: [Option<f64>; 2], coloring: Coloring) -> [Option<f64>; 2] {
    let [Some(low), Some(high)] = limits else {
        return limits;
    };
    let scale = Scale::new([low, high].into_iter(), [None; 2], coloring);
    [Some(scale.low), Some(scale.high)]
}

/// A title above some settings.
fn group(ui: &mut Ui, rows: &mut Rect, title: &str) {
    let line = Rect::new(rows.left, rows.top + 5.0, rows.width(), 1.0);
    ui.paint.fill(line, ui.theme.edge);
    rows.take_top(10.0);
    let row = rows.take_top(LINE);
    ui.title(title, row, ui.theme.ink);
}

impl Model {
    /// Whether the picture of the quantity is not the one that is wanted.
    pub(crate) fn is_outdated(&self) -> bool {
        let is_shown = |(shown, _): &(Wish, Picture)| *shown == self.wish();
        self.tab == Tab::Quantity && !self.shown.as_ref().is_some_and(is_shown)
    }

    /// The picture that has to be visible.
    fn wish(&self) -> Wish {
        Wish {
            outcome: self.outcome,
            quantity: self.quantity.clone(),
            is_deformed: self.display.is_deformed,
            deformation: self.display.deformation,
            cut: self.display.cut,
            arrows: self.display.arrows.clone(),
            streamlines: self.display.streamlines.clone(),
            density: self.display.density,
            phase: self.phase,
        }
    }

    /// Asks for the picture of a quantity if another one is shown, or for others whose
    /// limits are needed.
    pub(crate) fn request(&mut self) {
        let Some(solved) = self.solved.as_ref().filter(|_| !self.is_solving()) else {
            return;
        };
        if self.tab != Tab::Quantity || self.complaint.is_some() {
            return;
        }
        let wish = self.wish();
        let count = solved.outcomes.len();
        let related = self.display.limits == Limits::Common;
        let related = related.then(|| self.related(&wish, 0..count));
        let related = related.unwrap_or_default();
        let is_shown = self.shown.as_ref().is_some_and(|(shown, _)| *shown == wish);
        if !is_shown && let Some(picture) = self.gallery.take(&wish) {
            self.show_instead(wish, picture);
            return;
        }
        if self.wished.is_some() {
            return;
        }
        let next = match is_shown {
            false => Some(wish),
            true => {
                let mut related = related.into_iter();
                related.find(|wish| self.gallery.known(wish).is_none())
            }
        };
        if let Some(wish) = next {
            self.worker.show(wish.clone());
            self.wished = Some(wish);
        }
    }

    /// The same pictures of several solutions, and of all moments of an oscillation if one
    /// of them is shown.
    fn related(&self, wish: &Wish, outcomes: Range<usize>) -> Vec<Wish> {
        let phases = match wish.phase {
            Some(_) => (0..PHASES).map(Some).collect(),
            None => vec![None],
        };
        let pairs = outcomes.flat_map(|outcome| phases.iter().map(move |phase| (outcome, *phase)));
        let wishes = pairs.map(|(outcome, phase)| Wish {
            outcome,
            phase,
            ..wish.clone()
        });
        wishes.collect()
    }

    fn show_instead(&mut self, wish: Wish, picture: Picture) {
        self.number += 1;
        self.complaint = None;
        // A picture from before an evaluation belongs to no outcome.
        if let Some((wish, picture)) = self.shown.replace((wish, picture))
            && wish.outcome != usize::MAX
        {
            self.gallery.keep(wish, picture);
        }
    }

    /// Takes a picture that was asked for.
    pub(crate) fn take_picture(&mut self, wish: Wish, picture: Result<Picture, String>) {
        self.gallery.note(&wish, picture.as_ref().ok());
        // Meanwhile, another one may be wanted. This one is still better than none.
        let is_wanted = wish == self.wish();
        match picture {
            Ok(mut picture) => {
                self.name_picture(&mut picture);
                if is_wanted || self.is_dragging(&wish) {
                    self.show_instead(wish, picture);
                } else {
                    self.gallery.keep(wish, picture);
                }
            }
            Err(message) if is_wanted => {
                self.complaint = Some(message);
                self.shown = None;
            }
            Err(_) => {}
        }
    }

    /// Whether a picture only differs from the wanted one in what is being moved.
    fn is_dragging(&self, wish: &Wish) -> bool {
        let wanted = self.wish();
        let is_similar = wish.quantity == wanted.quantity
            && wish.outcome == wanted.outcome
            && wish.phase == wanted.phase;
        is_similar && *wish != wanted
    }

    /// How the quantity is drawn.
    pub(crate) fn look(&self) -> Look {
        let Display { look, limits, .. } = self.display;
        let wish = self.wish();
        let count = self.solved.as_ref().map_or(0, |s| s.outcomes.len());
        let range = match limits {
            // The colors of a moving picture must not change their meaning.
            Limits::Automatic if wish.phase.is_none() => [None; 2],
            Limits::Automatic | Limits::Common => {
                let outcomes = match limits {
                    Limits::Common => 0..count,
                    _ => wish.outcome..wish.outcome + 1,
                };
                let limits = self.gallery.common(&self.related(&wish, outcomes));
                centered(limits, look.coloring)
            }
            Limits::Manual => look.range,
        };
        Look { range, ..look }
    }

    /// The room that moving shapes need in the picture of the quantity.
    pub(crate) fn reach(&self) -> Option<[[f64; 2]; 3]> {
        if self.tab != Tab::Quantity || self.playing.is_none() && self.phase.is_none() {
            return None;
        }
        let wish = self.wish();
        // The opposite moment of an oscillation is known before it is shown.
        let count = self.solved.as_ref()?.outcomes.len();
        let related = match wish.phase {
            Some(_) => self.related(&wish, wish.outcome..wish.outcome + 1),
            None => self.related(&wish, 0..count),
        };
        let spans = related
            .iter()
            .filter_map(|wish| self.gallery.known(wish).flatten());
        let bounds = spans.filter_map(|span| span.bounds);
        bounds.reduce(|a, b| [0, 1, 2].map(|axis| joined(a[axis], b[axis])))
    }

    /// The settings for the picture of the solution.
    pub(crate) fn display_panel(&mut self, ui: &mut Ui, mut area: Rect) {
        let mut head = Self::heading(ui, &mut area, (Icon::Picture, 3), "Solution");
        let reset = head.take_right(28.0);
        let is_plain = self.display
            == Display {
                is_deformed: self.display.is_deformed,
                ..Display::default()
            };
        if ui.tool_button(id("reset display"), reset, Icon::Undo, "Reset", !is_plain) {
            self.display = Display {
                is_deformed: self.display.is_deformed,
                ..Display::default()
            };
            self.complaint = None;
        }
        let button = area.take_bottom(LINE + 12.0).inset(6.0);
        let button = Rect {
            left: area.left + MARGIN,
            right: area.right - MARGIN,
            ..button
        };
        let text = "Add as Field Plot";
        if ui.sign_button(
            id("add display"),
            button,
            Some(Icon::Add),
            text,
            Style::Normal,
        ) {
            self.add_display(None);
        }
        let clip = ui.paint.set_clip(area);
        let offset = ui.scroll(id("display"), area, self.display_height);
        let start = area.top - offset;
        let mut rows = Rect {
            left: area.left + MARGIN,
            right: area.right - MARGIN,
            top: start,
            bottom: f64::INFINITY,
        };
        let is_flat = self.mesh_dimension() == 1;
        if is_flat {
            self.limit_rows(ui, &mut rows);
        } else {
            self.color_rows(ui, &mut rows);
            self.overlay_rows(ui, &mut rows);
            self.vector_rows(ui, &mut rows);
            self.density_row(ui, &mut rows);
            if self.solved.as_ref().is_some_and(|solved| solved.can_deform) {
                self.deformation_rows(ui, &mut rows);
            }
            if self.mesh_dimension() == 3 {
                self.cut_rows(ui, &mut rows);
            }
        }
        self.display_height = rows.top - start + 16.0;
        ui.paint.set_clip(clip);
    }

    pub(crate) fn mesh_dimension(&self) -> usize {
        self.visible_mesh().map_or(2, |mesh| mesh.dimension)
    }

    /// A field for a number, which may be absent. Returns what was entered.
    fn number_field(
        &self,
        ui: &mut Ui,
        area: Rect,
        name: &str,
        (value, entry): (Option<f64>, Entry),
        is_possible: impl Fn(f64) -> bool,
    ) -> Option<Option<f64>> {
        let text = value.map_or(String::new(), number);
        Self::number_text_field(ui, area, name, (&text, entry), is_possible)
    }

    fn number_text_field(
        ui: &mut Ui,
        area: Rect,
        name: &str,
        (text, entry): (&str, Entry),
        is_possible: impl Fn(f64) -> bool,
    ) -> Option<Option<f64>> {
        let entry = Entry {
            value: text,
            ..entry
        };
        let new = ui.field(id(("display", name)), inner(area), entry)?;
        if new.trim().is_empty() {
            return Some(None);
        }
        // What is no number changes nothing.
        let new = new.trim().parse().ok();
        let new = new.filter(|value: &f64| value.is_finite() && is_possible(*value));
        new.map(Some)
    }

    fn color_rows(&mut self, ui: &mut Ui, rows: &mut Rect) {
        let row = rows.take_top(LINE);
        let field = self.labelled(ui, row, "Color map");
        let coloring = self.display.look.coloring;
        let names = Map::ALL.iter();
        let name = names.clone().find(|(_, map)| *map == coloring.map);
        let name = readable(name.map_or("", |(name, _)| name));
        if let Some(at) = ui.drop_down(id("color map"), inner(field), plain(&name)) {
            let names = names.map(|(name, _)| Row::titled(name, &readable(name), ""));
            self.popup = Some(Popup::menu(names.collect(), at, |model, name| {
                model.display.look.coloring.map = Map::named(name).unwrap_or_default();
            }));
        }
        let row = rows.take_top(LINE);
        let field = self.labelled(ui, row, "Color bands");
        let entry = Entry {
            placeholder: "Continuous",
            ..Entry::default()
        };
        let bands = coloring.bands.map(|bands| bands as f64);
        let is_possible = |count: f64| count.fract() == 0.0 && (2.0..=100.0).contains(&count);
        let new = self.number_field(ui, field, "bands", (bands, entry), is_possible);
        if let Some(bands) = new {
            self.display.look.coloring.bands = bands.map(|bands| bands as usize);
        }
        let coloring = &mut self.display.look.coloring;
        for (label, value) in [
            ("Reversed colors", &mut coloring.is_reversed),
            ("Logarithmic colors", &mut coloring.is_logarithmic),
        ] {
            let row = rows.take_top(LINE);
            if ui.check_box(id(("display", label)), row, label, *value) {
                *value = !*value;
            }
        }
        self.limit_rows(ui, rows);
    }

    fn limit_rows(&mut self, ui: &mut Ui, rows: &mut Rect) {
        let row = rows.take_top(LINE);
        let field = self.labelled(ui, row, "Range");
        let limits = self.display.limits;
        let name = Limits::ALL.iter().find(|(_, known)| *known == limits);
        let name = name.map_or("", |(name, _)| name);
        if let Some(at) = ui.drop_down(id("limits"), inner(field), plain(name)) {
            let has_several = self.solved.as_ref().is_some_and(|s| s.outcomes.len() > 1);
            let choices = Limits::ALL.iter();
            let choices = choices.filter(|(_, limits)| has_several || *limits != Limits::Common);
            let choices = choices.map(|(name, _)| Row::new(name, ""));
            self.popup = Some(Popup::menu(choices.collect(), at, |model, name| {
                let found = Limits::ALL.iter().find(|(known, _)| *known == name);
                model.choose_limits(found.map_or(Limits::Automatic, |(_, limits)| *limits));
            }));
        }
        if limits != Limits::Manual {
            return;
        }
        let mut row = rows.take_top(LINE);
        let mut first = row.take_left((row.width() + 6.0) / 2.0);
        first.right -= 6.0;
        let is_logarithmic = self.display.look.coloring.is_logarithmic;
        let [low, high] = self.display.look.range;
        for (index, (name, area)) in [("min", first), ("max", row)].into_iter().enumerate() {
            let entry = Entry {
                prefix: name,
                placeholder: "auto",
                ..Entry::default()
            };
            let is_possible = |value: f64| {
                let is_ordered = match index {
                    0 => high.is_none_or(|high| value < high),
                    _ => low.is_none_or(|low| value > low),
                };
                is_ordered && (!is_logarithmic || value > 0.0)
            };
            let value = self.display.look.range[index];
            if let Some(new) = self.number_field(ui, area, name, (value, entry), is_possible) {
                self.display.look.range[index] = new;
            }
        }
    }

    fn choose_limits(&mut self, limits: Limits) {
        if limits == Limits::Manual {
            // The present limits are where changes begin.
            let known = self.look().range;
            let picture = self.shown.as_ref().and_then(|(_, picture)| span(picture));
            let picture = picture.map_or([None; 2], |limits| limits.map(Some));
            self.display.look.range = [0, 1].map(|i| known[i].or(picture[i]));
        }
        self.display.limits = limits;
    }

    fn overlay_rows(&mut self, ui: &mut Ui, rows: &mut Rect) {
        group(ui, rows, "Overlays");
        let look = &mut self.display.look;
        for (label, value) in [
            ("Mesh edges", &mut look.has_mesh),
            ("Contour lines", &mut look.has_lines),
            ("Coordinate grid", &mut look.has_grid),
            ("Extremes", &mut look.has_extremes),
            ("Wireframe", &mut look.is_wireframe),
        ] {
            let row = rows.take_top(LINE);
            if ui.check_box(id(("display", label)), row, label, *value) {
                *value = !*value;
            }
        }
    }

    /// Which vectors have arrows and streamlines.
    fn vector_rows(&mut self, ui: &mut Ui, rows: &mut Rect) {
        const NONE: &str = "None";
        type Part = fn(&mut Display) -> &mut Option<String>;
        let Some(solved) = &self.solved else { return };
        let vectors = vectors(&solved.quantities, self.axes());
        if vectors.is_empty() {
            return;
        }
        group(ui, rows, "Vectors");
        let parts: [(&str, Part); 2] = [
            ("Arrows", |display| &mut display.arrows),
            ("Streamlines", |display| &mut display.streamlines),
        ];
        for (label, part) in parts {
            let row = rows.take_top(LINE);
            let field = self.labelled(ui, row, label);
            let chosen = part(&mut self.display).clone();
            let name = vectors
                .iter()
                .find(|(name, _)| Some(name) == chosen.as_ref());
            let name = name.map_or(NONE, |(_, label)| label);
            if let Some(at) = ui.drop_down(id(("vector", label)), inner(field), plain(name)) {
                let choices = vectors.iter();
                let choices = choices.map(|(name, label)| Row::titled(name, label, ""));
                let rows = [Row::titled("", NONE, "")].into_iter().chain(choices);
                self.popup = Some(Popup::menu(rows.collect(), at, move |model, name| {
                    let name = Some(name.to_owned()).filter(|name| !name.is_empty());
                    // Lines in a body are behind its surface.
                    if label == "Streamlines" && model.mesh_dimension() == 3 {
                        model.display.look.is_wireframe = name.is_some();
                    }
                    *part(&mut model.display) = name;
                    model.complaint = None;
                }));
            }
        }
    }

    fn density_row(&mut self, ui: &mut Ui, rows: &mut Rect) {
        if self.display.arrows.is_none() && self.display.streamlines.is_none() {
            return;
        }
        let row = rows.take_top(LINE);
        let field = self.labelled(ui, row, "Density");
        let entry = Entry {
            placeholder: "1",
            ..Entry::default()
        };
        let place = (self.display.density, entry);
        let is_possible = |density: f64| DENSITIES.contains(&density);
        if let Some(new) = self.number_field(ui, field, "density", place, is_possible) {
            self.display.density = new;
            self.complaint = None;
        }
    }

    fn deformation_rows(&mut self, ui: &mut Ui, rows: &mut Rect) {
        group(ui, rows, "Deformation");
        let row = rows.take_top(LINE);
        let is_deformed = self.display.is_deformed;
        if ui.check_box(id("deformed shape"), row, "Deformed shape", is_deformed) {
            self.display.is_deformed = !is_deformed;
            self.complaint = None;
        }
        if !self.display.is_deformed {
            return;
        }
        let row = rows.take_top(LINE);
        let field = self.labelled(ui, row, "Scale factor");
        let automatic = match self.visible_picture() {
            Some(Picture::Scene(Scene {
                exaggeration: Some(factor),
                ..
            })) => format!("Automatic: {factor}"),
            _ => "Automatic".to_owned(),
        };
        let entry = Entry {
            placeholder: &automatic,
            ..Entry::default()
        };
        let value = self.display.deformation;
        if let Some(new) = self.number_field(ui, field, "factor", (value, entry), |_| true) {
            self.display.deformation = new;
            self.complaint = None;
        }
    }

    fn cut_rows(&mut self, ui: &mut Ui, rows: &mut Rect) {
        const NONE: &str = "None";
        group(ui, rows, "Clip Plane");
        let Some(limits) = self.visible_mesh().map(|mesh| mesh.limits) else {
            return;
        };
        let axes = self.axes();
        let row = rows.take_top(LINE);
        let field = self.labelled(ui, row, "Normal");
        let cut = self.display.cut;
        let name = cut.map_or(NONE, |cut| axes[cut.axis]);
        if let Some(at) = ui.drop_down(id("cut axis"), inner(field), plain(name)) {
            let names = [NONE].iter().chain(axes);
            let names = names.map(|name| Row::new(name, "")).collect();
            self.popup = Some(Popup::menu(names, at, move |model, name| {
                let axis = axes.iter().position(|axis| *axis == name);
                model.display.cut = axis.map(|axis| Cut {
                    axis,
                    position: (limits[0][axis] + limits[1][axis]) / 2.0,
                    is_flipped: false,
                });
                model.complaint = None;
            }));
        }
        let Some(mut cut) = cut else { return };
        let [low, high] = [0, 1].map(|i| limits[i][cut.axis]);
        let row = rows.take_top(LINE);
        let field = self.labelled(ui, row, "Position");
        let entry = Entry {
            unit: "m",
            ..Entry::default()
        };
        /// Positions of the slider.
        const STEPS: f64 = 200.0;
        let digits = decimals_of((high - low).max(1e-12) / STEPS) + 1;
        let mut text = number(cut.position);
        if !text.contains('e') && decimals(&text) < digits {
            // As long as the others that the slider reaches.
            text = format!("{:.digits$}", cut.position);
        }
        let place = (text.as_str(), entry);
        if let Some(Some(position)) = Self::number_text_field(ui, field, "cut", place, |_| true) {
            cut.position = position;
        }
        let row = rows.take_top(LINE);
        let part = (cut.position - low) / (high - low).max(1e-300);
        if let Some(part) = ui.slider(id("cut position"), row, part) {
            // At the ends, the plane would touch a side, which hides all or nothing.
            let part = ((part * STEPS).round() / STEPS).clamp(0.5 / STEPS, 1.0 - 0.5 / STEPS);
            let position = format!("{:.digits$}", low + part * (high - low));
            cut.position = position.parse().unwrap_or(cut.position);
        }
        let row = rows.take_top(LINE);
        if ui.check_box(id("cut side"), row, "Flip side", cut.is_flipped) {
            cut.is_flipped = !cut.is_flipped;
        }
        if self.display.cut != Some(cut) {
            self.display.cut = Some(cut);
            self.complaint = None;
        }
    }

    /// Makes what is visible a part of the model.
    pub(crate) fn add_display(&mut self, selection: Option<(Place, &[String])>) {
        let Some(solved) = &self.solved else { return };
        let quantity = self.quantity.clone();
        let places = solved.places.get(&quantity).cloned().unwrap_or_default();
        let look = self.look();
        let mut entries = vec![("color", quantity.clone())];
        let mut add = |key: &'static str, value: String| entries.push((key, value));
        if let Some((place, names)) = selection {
            add(key_of(place), names.join(", "));
        } else if !places.is_empty() {
            add("boundaries", places.join(", "));
        }
        if look.range != [None; 2] {
            let limits = look.range.map(|x| x.map_or("auto".to_owned(), number));
            add("range", limits.join(", "));
        }
        if self.mesh_dimension() > 1 {
            let coloring = look.coloring;
            if coloring.map != Map::Automatic {
                let name = Map::ALL.iter().find(|(_, map)| *map == coloring.map);
                add("colors", name.map_or("", |(name, _)| name).to_owned());
            }
            if let Some(bands) = coloring.bands {
                add("bands", bands.to_string());
            }
            for (key, is_on) in [
                ("reversed", coloring.is_reversed),
                ("logarithmic", coloring.is_logarithmic),
                ("contours", look.has_lines),
                ("grid", look.has_grid),
                ("extremes", look.has_extremes),
                ("mesh", look.has_mesh),
                ("wireframe", look.is_wireframe),
            ] {
                if is_on {
                    add(key, String::new());
                }
            }
            for (key, vector) in [
                ("arrows", &self.display.arrows),
                ("streamlines", &self.display.streamlines),
            ] {
                if let Some(vector) = vector {
                    let axes = self.axes().iter();
                    let components: Vec<String> =
                        axes.map(|axis| format!("{vector}{axis}")).collect();
                    add(key, components.join(", "));
                }
            }
            let has_vectors = self.display.arrows.is_some() || self.display.streamlines.is_some();
            if let Some(density) = self.display.density.filter(|_| has_vectors) {
                add("density", number(density));
            }
            if self.display.is_deformed {
                let factor = self.display.deformation;
                add("deformation", factor.map_or("auto".to_owned(), number));
            }
        }
        if self.mesh_dimension() == 3 {
            if let Some(cut) = self.display.cut {
                let side = if cut.is_flipped { ", flipped" } else { "" };
                let axis = self.axes()[cut.axis];
                add("cut", format!("{axis}, {}{side}", number(cut.position)));
            }
            if let Some(View::Angles { around, above }) = self.mesh_camera.view {
                // The same direction with the smallest numbers
                let around = (around + 180.0).rem_euclid(360.0) - 180.0;
                add("view", format!("{around:.1}, {above:.1}"));
            }
        }
        let mut draft = self.draft();
        let name = match selection {
            Some((_, [name])) => format!("{quantity}_{name}"),
            _ => quantity.clone(),
        };
        let name = crate::change::clean_name(&name);
        let section = match draft.part(&format!("plot.{name}")) {
            None => format!("plot.{name}"),
            Some(_) => draft.free_section(&format!("plot.{name}_")),
        };
        draft.add_section(&section);
        for (key, value) in entries {
            draft.set(&section, key, Some(&value));
        }
        self.accept_draft(draft);
        self.select(section);
    }
}
