//! The view of a drawing file, in which layers, domains and boundaries are chosen.

use weakform_model::ImportedDrawing;

use weakform_render::MARK;

use crate::app::Model;
use crate::change::split_list;
use crate::controls::{CORNER, Pointer, Ui, id, width};
use crate::icons::Icon;
use crate::list::Row;
use crate::paint::Rect;
use crate::sketch::{Point, closest, coordinate, position};
use crate::sketcher::{paint_grid, round_step, rounded, zoomed};
use crate::worker::number;

const LAYERS: &str = "drawing";
const DOMAINS: &str = "drawing.domains";
const BOUNDARIES: &str = "drawing.boundaries";

/// All layers of a drawing in the order of their names.
fn layers(drawing: &ImportedDrawing) -> Vec<String> {
    let curves = drawing.curves.iter();
    let mut layers: Vec<String> = curves.map(|(layer, _)| layer.clone()).collect();
    layers.sort_unstable();
    layers.dedup();
    layers
}

impl Model {
    pub(crate) fn layer_rows(&self) -> Vec<Row> {
        let layers = self.drawing.iter().flat_map(layers);
        layers.map(|layer| Row::new(&layer, "Layer")).collect()
    }

    /// The layers that are imported.
    fn used_layers(&self, drawing: &ImportedDrawing) -> Vec<String> {
        let chosen = self.draft().value(LAYERS, "layers").unwrap_or_default();
        match split_list(&chosen) {
            chosen if chosen.is_empty() => layers(drawing),
            chosen => chosen,
        }
    }

    fn toggle_layer(&mut self, layer: &str, drawing: &ImportedDrawing) {
        let mut used = self.used_layers(drawing);
        match used.iter().position(|other| other == layer) {
            Some(index) => {
                used.remove(index);
            }
            None => used.push(layer.to_owned()),
        }
        // Without any choice, all layers are imported.
        let is_all = layers(drawing).iter().all(|layer| used.contains(layer));
        let value = match is_all {
            true => String::new(),
            false => used.join(", "),
        };
        self.assign(LAYERS, "layers", value, false);
    }

    /// Adds a point that selects a domain or a boundary.
    fn add_mark(&mut self, section: &str, prefix: &str, place: Point) {
        let mut draft = self.draft();
        let key = draft.free_key(&[DOMAINS, BOUNDARIES], prefix);
        draft.set(section, &key, Some(&position(place)));
        self.accept_draft(draft);
        self.wanted = Some((section.to_owned(), key));
    }

    pub(crate) fn drawing_tools(&mut self, ui: &mut Ui, strip: &mut Rect) {
        let place = strip.take_right(32.0);
        let place = Rect {
            top: place.top + 5.0,
            bottom: place.bottom - 5.0,
            left: place.left + 2.0,
            ..place
        };
        if ui.tool_button(id("fit drawing"), place, Icon::Fit, "Zoom to Fit", true) {
            self.drawing_camera = None;
        }
        strip.take_right(8.0);
    }

    pub(crate) fn drawing_view(&mut self, ui: &mut Ui, area: Rect) {
        const REACH: f64 = 9.0;
        let Some(drawing) = self.drawing.take() else {
            return;
        };
        let response = ui.touch(id("drawing"), area);
        let points = drawing.curves.iter().flat_map(|(_, points)| points);
        let screen = zoomed(ui, area, &mut self.drawing_camera, points.copied());
        let scale = screen.scale;
        let is_dragging = ui.is_over(area) && (ui.input.is_down[1] || ui.input.is_down[2]);
        if (response.is_held || is_dragging) && ui.input.moved != [0.0; 2] {
            let ([x, y], [cx, cy]) = (ui.input.moved, screen.center);
            self.drawing_camera = Some(([cx - x / scale, cy + y / scale], scale));
        }

        let section = self.selected_section.clone().unwrap_or_default();
        let used = self.used_layers(&drawing);
        let pointer = ui.input.pointer;
        let at = screen.position(pointer);
        let near = drawing.curves.iter().enumerate().map(|(index, curve)| {
            let (gap, place) = closest(&curve.1, at);
            (gap * scale, index, place)
        });
        // Only what is imported can be a boundary.
        let near = near.filter(|(_, index, _)| {
            section != BOUNDARIES || used.contains(&drawing.curves[*index].0)
        });
        let near = near
            .min_by(|a, b| a.0.total_cmp(&b.0))
            .filter(|(gap, ..)| *gap < REACH);
        let fine = round_step(0.5 / scale);
        let target = match (&near, section.as_str()) {
            (Some((_, _, place)), BOUNDARIES) => *place,
            _ => at,
        };
        let target = target.map(|x| rounded(x, fine));
        if response.is_clicked && ui.input.travelled < 4.0 {
            // The view must not jump when something changes.
            self.drawing_camera = Some((screen.center, scale));
            match (section.as_str(), &near) {
                (DOMAINS, _) => self.add_mark(DOMAINS, "domain", target),
                (BOUNDARIES, Some(_)) => self.add_mark(BOUNDARIES, "boundary", target),
                (LAYERS, Some((_, index, _))) => {
                    self.toggle_layer(&drawing.curves[*index].0, &drawing);
                }
                _ => {}
            }
        }

        let theme = ui.theme;
        let clip = ui.paint.set_clip(area);
        let grid = round_step(10.0 / scale);
        paint_grid(ui, area, screen, grid);
        // Imported curves cover the others.
        for is_used in [false, true] {
            for (index, (layer, points)) in drawing.curves.iter().enumerate() {
                if used.contains(layer) != is_used {
                    continue;
                }
                let is_near = near.is_some_and(|near| near.1 == index);
                let is_active = is_near && [LAYERS, BOUNDARIES].contains(&section.as_str());
                let (color, thickness) = match (is_active, is_used) {
                    (true, _) => (MARK, 3.0),
                    (_, true) => (theme.ink, 1.6),
                    _ => (theme.faint, 1.0),
                };
                for pair in points.windows(2) {
                    let ends = [screen.of(pair[0]), screen.of(pair[1])];
                    ui.paint.line(ends, thickness, color);
                }
            }
        }
        for (name, point) in drawing.domains.iter().chain(&drawing.boundaries) {
            let [x, y] = screen.of(*point);
            let mark = Rect::new(x - 4.0, y - 4.0, 8.0, 8.0);
            ui.paint.fill_round(mark, 2.0, theme.accent);
            ui.label(name, x + 9.0, y, theme.accent);
        }
        let axes = self.sketch_axes();
        let [x, y] = target.map(coordinate);
        let text = format!("{} = {x} m    {} = {y} m", axes[0], axes[1]);
        if ui.is_over(area) {
            let y = area.bottom - 16.0;
            let ground = Rect::new(area.left + 8.0, y - 11.0, width(&text) + 16.0, 22.0);
            ui.paint.fill_round(ground, CORNER, theme.surface);
            ui.label(&text, area.left + 16.0, y, theme.soft);
        }
        let step = format!("Grid {} m", number(grid));
        let x = area.right - width(&step) - 14.0;
        ui.label(&step, x, area.bottom - 16.0, theme.faint);
        ui.paint.set_clip(clip);
        if response.is_hovered {
            if let Some((_, index, _)) = near {
                let text = format!("Layer {}", drawing.curves[index].0);
                ui.memory.hint = Some((Rect::new(pointer[0], pointer[1], 0.0, 14.0), text));
            }
            ui.memory.pointer = Pointer::Hand;
        }
        self.drawing = Some(drawing);
    }
}
