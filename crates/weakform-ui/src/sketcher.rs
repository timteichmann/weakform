//! The view in which sketches are drawn.

use weakform_render::MARK;

use crate::app::Model;
use crate::controls::{CORNER, Pointer, Ui, id, width};
use crate::icons::Icon;
use crate::input::Key;
use crate::paint::Rect;
use crate::sketch::{Drawing, Point, arc_between, arc_points, closest, coordinate, position};
use crate::worker::number;

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Tool {
    #[default]
    Select,
    Point,
    Line,
    Rectangle,
    Arc,
    Circle,
    Domain,
}

const TOOLS: [(Tool, Icon, &str); 7] = [
    (Tool::Select, Icon::Arrow, "Select, Move"),
    (Tool::Point, Icon::Point, "Point"),
    (Tool::Line, Icon::Line, "Line"),
    (Tool::Rectangle, Icon::Rectangle, "Rectangle"),
    (Tool::Arc, Icon::Arc, "Arc (center, start, end)"),
    (Tool::Circle, Icon::Circle, "Circle"),
    (Tool::Domain, Icon::Domain, "Add or Remove Domain"),
];

/// The state of the view.
#[derive(Debug)]
pub struct Sketcher {
    pub tool: Tool,
    /// The position in the middle and the pixels per meter, unless everything is shown.
    camera: Option<(Point, f64)>,
    /// Where the current curve was clicked so far.
    clicks: Vec<Point>,
    pub selected: Option<String>,
    /// A point that is being moved, with its new position.
    moved: Option<(String, Point)>,
    is_snapping: bool,
    /// The text and what it draws.
    cache: (String, Drawing),
}

impl Default for Sketcher {
    fn default() -> Self {
        Sketcher {
            tool: Tool::Select,
            camera: None,
            clicks: Vec::new(),
            selected: None,
            moved: None,
            is_snapping: true,
            cache: Default::default(),
        }
    }
}

#[cfg(test)]
impl Sketcher {
    pub fn set_camera(&mut self, center: Point, scale: f64) {
        self.camera = Some((center, scale));
    }
}

/// Converts between positions in the sketch and on the screen.
#[derive(Clone, Copy)]
pub struct Screen {
    middle: Point,
    pub center: Point,
    pub scale: f64,
}

impl Screen {
    pub fn of(&self, [x, y]: Point) -> Point {
        let [cx, cy] = self.center;
        [
            self.middle[0] + (x - cx) * self.scale,
            self.middle[1] - (y - cy) * self.scale,
        ]
    }

    /// The largest coordinate or distance in an area.
    pub fn largest(&self, area: Rect) -> f64 {
        let corners = [[area.left, area.top], [area.right, area.bottom]];
        let corners = corners.map(|corner| self.position(corner));
        let diagonal = area.width().hypot(area.height()) / self.scale;
        corners
            .iter()
            .flatten()
            .fold(diagonal, |largest, x| largest.max(x.abs()))
    }

    pub fn position(&self, [x, y]: Point) -> Point {
        [
            self.center[0] + (x - self.middle[0]) / self.scale,
            self.center[1] - (y - self.middle[1]) / self.scale,
        ]
    }
}

/// The smallest of 1, 2, 5, 10, ... times a power of ten that is not below a size.
pub fn round_step(size: f64) -> f64 {
    let power = 10_f64.powf(size.log10().floor());
    let steps = [1.0, 2.0, 5.0, 10.0].map(|step| step * power);
    steps
        .into_iter()
        .find(|step| *step >= size * (1.0 - 1e-9))
        .unwrap_or(size)
}

/// The closest multiple of a step, without digits that come from rounding.
pub fn rounded(value: f64, step: f64) -> f64 {
    let digits = (2.0 - step.log10().floor()).max(0.0) as usize;
    let text = format!("{:.digits$}", (value / step).round() * step);
    text.parse().unwrap_or(value)
}

/// The position in the middle and the pixels per meter that show all points.
fn fitting(points: impl Iterator<Item = Point>, area: Rect) -> (Point, f64) {
    let mut limits = [[f64::INFINITY; 2], [f64::NEG_INFINITY; 2]];
    for point in points {
        for axis in 0..2 {
            limits[0][axis] = limits[0][axis].min(point[axis]);
            limits[1][axis] = limits[1][axis].max(point[axis]);
        }
    }
    let [low, high] = limits;
    let size = [high[0] - low[0], high[1] - low[1]];
    if !(size[0] > 0.0 || size[1] > 0.0) {
        let place = if low[0].is_finite() { low } else { [0.5, 0.5] };
        return (place, 0.35 * area.width().min(area.height()));
    }
    let room = [area.width() - 90.0, area.height() - 90.0].map(|room| room.max(20.0));
    let scale = (room[0] / size[0]).min(room[1] / size[1]);
    ([low[0].midpoint(high[0]), low[1].midpoint(high[1])], scale)
}

/// Zooms with the wheel around the pointer. Without a camera, all points are visible.
pub fn zoomed(
    ui: &Ui,
    area: Rect,
    camera: &mut Option<(Point, f64)>,
    points: impl Iterator<Item = Point>,
) -> Screen {
    const ZOOM: f64 = 1.15;
    let (center, scale) = camera.unwrap_or_else(|| fitting(points, area));
    let mut screen = Screen {
        middle: area.middle(),
        center,
        scale,
    };
    if ui.is_over(area) && ui.input.scrolled != 0.0 {
        let pointer = ui.input.pointer;
        let fixed = screen.position(pointer);
        screen.scale *= ZOOM.powf(ui.input.scrolled);
        let now = screen.position(pointer);
        screen.center = [0, 1].map(|i| screen.center[i] + fixed[i] - now[i]);
        *camera = Some((screen.center, screen.scale));
    }
    screen
}

/// Every fifth line of the grid is stronger, and the axes most of all.
pub fn paint_grid(ui: &mut Ui, area: Rect, screen: Screen, grid: f64) {
    let theme = ui.theme;
    let [low, high] = [
        screen.position([area.left, area.bottom]),
        screen.position([area.right, area.top]),
    ];
    let mut axes = Vec::new();
    for axis in 0..2 {
        let range = (low[axis] / grid).ceil() as i64..=(high[axis] / grid).floor() as i64;
        for index in range {
            let mut place = [0.0; 2];
            place[axis] = index as f64 * grid;
            let at = screen.of(place)[axis];
            let color = match index % 5 {
                0 => theme.edge,
                _ => theme.hover,
            };
            let line = match axis {
                0 => Rect::new(at, area.top, 1.0, area.height()),
                _ => Rect::new(area.left, at, area.width(), 1.0),
            };
            ui.paint.fill(line, color);
            axes.extend((index == 0).then_some(line));
        }
    }
    for line in axes {
        ui.paint.fill(line, theme.faint);
    }
}

impl Model {
    /// Buttons for what is drawn.
    pub(crate) fn sketch_tools(&mut self, ui: &mut Ui, strip: &mut Rect) {
        let mut tool = |ui: &mut Ui, icon: Icon, hint: &str, is_on: bool| {
            let place = strip.take_right(32.0);
            let place = Rect {
                top: place.top + 5.0,
                bottom: place.bottom - 5.0,
                left: place.left + 2.0,
                ..place
            };
            if is_on {
                ui.paint.fill_round(place, CORNER, ui.theme.selected);
            }
            ui.tool_button(id(("sketch tool", hint)), place, icon, hint, true)
        };
        if tool(ui, Icon::Fit, "Zoom to Fit", false) {
            self.sketcher.camera = None;
        }
        if tool(ui, Icon::Grid, "Snap to Grid", self.sketcher.is_snapping) {
            self.sketcher.is_snapping = !self.sketcher.is_snapping;
        }
        for (kind, icon, hint) in TOOLS.into_iter().rev() {
            if tool(ui, icon, hint, self.sketcher.tool == kind) {
                self.sketcher.tool = kind;
                self.sketcher.clicks.clear();
            }
        }
        strip.take_right(8.0);
    }

    fn change_sketch(&mut self, change: impl FnOnce(&mut crate::change::Draft)) {
        let mut draft = self.draft();
        draft.change_sketch(change);
        self.accept_draft(draft);
        self.select("sketch".to_owned());
    }

    /// Shows the sketch and lets the pointer change it.
    pub(crate) fn sketch_view(&mut self, ui: &mut Ui, area: Rect) {
        let text = self.editor.text();
        if self.sketcher.cache.0 != text {
            let drawing = Drawing::read(&text);
            self.sketcher.cache = (text, drawing);
        }
        let drawing = std::mem::take(&mut self.sketcher.cache.1);
        self.draw_sketch(ui, area, &drawing);
        self.sketcher.cache.1 = drawing;
    }

    fn draw_sketch(&mut self, ui: &mut Ui, area: Rect, drawing: &Drawing) {
        const REACH: f64 = 9.0;
        let response = ui.touch(id("sketch"), area);
        let is_over = ui.is_over(area);
        let points = drawing.points.iter().map(|(_, point)| *point);
        let curves = drawing.curves.iter().flat_map(|curve| &curve.points);
        let points = points.chain(curves.copied());
        let screen = zoomed(ui, area, &mut self.sketcher.camera, points);
        let (center, scale) = (screen.center, screen.scale);
        let pointer = ui.input.pointer;
        let near = |point: Point| {
            let [x, y] = screen.of(point);
            (x - pointer[0]).hypot(y - pointer[1])
        };
        // The point, curve or domain below the pointer
        let point = drawing
            .points
            .iter()
            .map(|(name, point)| (near(*point), name, *point));
        let point = point
            .min_by(|a, b| a.0.total_cmp(&b.0))
            .filter(|p| p.0 < REACH);
        let point = point.map(|(_, name, point)| (name.clone(), point));
        let at = screen.position(pointer);
        let curves = drawing.curves.iter().map(|curve| {
            let (far, place) = closest(&curve.points, at);
            (far * scale, curve.name.clone(), place)
        });
        let curve = curves
            .min_by(|a, b| a.0.total_cmp(&b.0))
            .filter(|c| c.0 < REACH);
        let domain = drawing
            .domains
            .iter()
            .find(|(_, loops)| crate::sketch::is_inside(&drawing.shape(loops), at));
        let domain = domain.map(|(name, _)| name.clone());

        let grid = round_step(10.0 / scale);
        let tool = self.sketcher.tool;
        // Where a click counts: at points, on curves, or on the grid
        let is_moving = self.sketcher.moved.is_some();
        let fine = round_step(0.5 / scale);
        let mut target = match (&point, &curve) {
            (Some((_, place)), _) if !is_moving => *place,
            (_, Some((_, _, place))) if tool != Tool::Select => {
                self.on_curve(*place, at, grid, drawing)
            }
            _ if self.sketcher.is_snapping => at.map(|x| rounded(x, grid)),
            _ => at.map(|x| rounded(x, fine)),
        };
        // The end of an arc lies on its circle.
        if let (Tool::Arc, [center, start]) = (tool, &self.sketcher.clicks[..]) {
            let radius = (start[0] - center[0]).hypot(start[1] - center[1]);
            let is_known = (radius - (target[0] - center[0]).hypot(target[1] - center[1])).abs()
                < 1e-9 * radius;
            if !is_known {
                let (dx, dy) = (target[0] - center[0], target[1] - center[1]);
                let length = dx.hypot(dy).max(f64::MIN_POSITIVE);
                target = [
                    center[0] + dx / length * radius,
                    center[1] + dy / length * radius,
                ];
            }
        }

        // Moving the view and points
        let is_panning = is_over && (ui.input.is_down[1] || ui.input.is_down[2]);
        let is_dragging = response.is_held && tool == Tool::Select;
        if response.is_held && ui.input.pressed[0] && tool == Tool::Select {
            let name = point.as_ref().map(|(name, _)| name.clone());
            let selected = name
                .or(curve.as_ref().map(|c| c.1.clone()))
                .or(domain.clone());
            self.sketcher.selected = selected;
            // Positions that are formulas are only changed in the table.
            self.sketcher.moved = point.clone().filter(|(name, _)| {
                let value = self.draft().value("sketch", name).unwrap_or_default();
                let numbers = value.trim_start_matches("point").split(',');
                numbers
                    .into_iter()
                    .all(|text| text.trim().parse::<f64>().is_ok())
            });
        } else if let Some((name, place)) = &mut self.sketcher.moved {
            if response.is_held && ui.input.travelled > 3.0 {
                *place = match &point {
                    Some((other, position)) if other != name => *position,
                    _ => target,
                };
            }
            if ui.input.released[0] || !response.is_held {
                let (name, place) = (name.clone(), *place);
                let old = drawing
                    .points
                    .iter()
                    .find(|(other, _)| *other == name)
                    .map(|p| p.1);
                self.sketcher.moved = None;
                if old.is_some_and(|old| old != place) {
                    // The view must not jump.
                    self.sketcher.camera = Some((center, scale));
                    self.move_point(&name, place, drawing);
                }
            }
        } else if (is_panning || is_dragging) && ui.input.moved != [0.0; 2] {
            let [x, y] = ui.input.moved;
            self.sketcher.camera = Some(([center[0] - x / scale, center[1] + y / scale], scale));
        }

        // Keys
        let is_typing = ui.memory.focus.is_some();
        if ui.is_enabled && !is_typing {
            if ui.input.take_key(Key::Escape, false) {
                if self.sketcher.clicks.is_empty() {
                    self.sketcher.tool = Tool::Select;
                    self.sketcher.selected = None;
                }
                self.sketcher.clicks.clear();
            }
            if ui.input.take_key(Key::Enter, false) {
                self.sketcher.clicks.clear();
            }
            let is_deleting =
                [Key::Delete, Key::Backspace].map(|key| ui.input.take_key(key, false));
            if is_deleting.contains(&true)
                && let Some(name) = self.sketcher.selected.take()
            {
                if drawing.domains.iter().any(|domain| domain.0 == name) {
                    let mut draft = self.draft();
                    draft.set("sketch", &name, None);
                    self.accept_draft(draft);
                } else {
                    self.change_sketch(|draft| draft.remove_from_sketch(&name));
                }
            }
        }

        if response.is_clicked && ui.input.travelled < 4.0 {
            // The view must not jump to what was drawn.
            self.sketcher.camera = Some((center, scale));
            self.click_sketch(tool, target, domain.as_deref(), at, drawing);
        }
        // Curves and domains follow a point while it moves. The sketch itself only changes
        // at the end.
        let preview = self.sketcher.moved.as_ref().map(|(name, place)| {
            let mut draft = self.draft();
            draft.set("sketch", name, Some(&format!("point {}", position(*place))));
            draft.drawing()
        });
        let shown = preview.as_ref().unwrap_or(drawing);
        self.paint_sketch(ui, area, shown, screen, grid);
        let clip = ui.paint.set_clip(area);
        self.paint_progress(
            ui,
            target,
            screen,
            response.is_hovered && tool != Tool::Select,
        );
        // The position of the pointer and the size of what is drawn
        let axes = self.sketch_axes();
        let names = [0, 1].map(|axis| format!("{} = ", axes[axis]));
        let mut lengths = vec![(&*names[0], target[0], " m"), (&*names[1], target[1], " m")];
        if let Some(last) = self.sketcher.clicks.last() {
            let size = [target[0] - last[0], target[1] - last[1]];
            match tool {
                Tool::Rectangle => {
                    lengths.extend([("", size[0].abs(), ""), ("× ", size[1].abs(), " m")]);
                }
                Tool::Line => lengths.push(("L = ", size[0].hypot(size[1]), " m")),
                _ => {
                    let first = self.sketcher.clicks[0];
                    let radius = (target[0] - first[0]).hypot(target[1] - first[1]);
                    lengths.push(("R = ", radius, " m"));
                }
            }
        }
        if is_over {
            ui.readout(area, &lengths, fine, screen.largest(area));
        }
        let step = format!("Grid {} m", number(grid));
        let x = area.right - width(&step) - 14.0;
        ui.label(&step, x, area.bottom - 16.0, ui.theme.faint);
        ui.paint.set_clip(clip);
        if response.is_hovered && self.sketcher.clicks.is_empty() {
            let name = point.map(|p| p.0).or(curve.map(|c| c.1)).or(domain);
            if let Some(name) = name.filter(|_| !is_dragging) {
                ui.memory.hint = Some((Rect::new(pointer[0], pointer[1], 0.0, 14.0), name));
            }
            ui.memory.pointer = Pointer::Hand;
        }
    }

    /// The place on a curve that is closest to a grid point near the pointer, or to the
    /// pointer itself.
    fn on_curve(&self, place: Point, at: Point, grid: f64, drawing: &Drawing) -> Point {
        if !self.sketcher.is_snapping {
            return place;
        }
        let snapped = at.map(|x| rounded(x, grid));
        let is_on = drawing.curves.iter().any(|curve| {
            curve.points.len() == 2 && closest(&curve.points, snapped).0 < 1e-9 * grid
        });
        // Along a level or upright line, one coordinate follows the grid.
        if is_on {
            return snapped;
        }
        for mixed in [[snapped[0], place[1]], [place[0], snapped[1]]] {
            let is_on = drawing.curves.iter().any(|curve| {
                curve.points.len() == 2 && closest(&curve.points, mixed).0 < 1e-12 * grid
            });
            if is_on {
                return mixed;
            }
        }
        snapped
    }

    /// Moves a point, or connects its curves to another one that is there already.
    fn move_point(&mut self, name: &str, place: Point, drawing: &Drawing) {
        let other = drawing
            .points
            .iter()
            .find(|(other, at)| other != name && *at == place);
        let other = other.map(|(other, _)| other.clone());
        self.change_sketch(|draft| match other {
            Some(other) => {
                for item in draft.part("sketch").map_or(Vec::new(), |part| part.items) {
                    if item.value.starts_with("line") || item.value.starts_with("arc") {
                        let value = crate::change::replace_word(&item.value, name, &other);
                        draft.set("sketch", &item.key, Some(&value));
                    }
                }
                draft.set("sketch", name, None);
                draft.remove_short_lines();
            }
            None => draft.set("sketch", name, Some(&format!("point {}", position(place)))),
        });
    }

    fn click_sketch(
        &mut self,
        tool: Tool,
        target: Point,
        domain: Option<&str>,
        at: Point,
        drawing: &Drawing,
    ) {
        let mut clicks = std::mem::take(&mut self.sketcher.clicks);
        clicks.push(target);
        match (tool, &clicks[..]) {
            (Tool::Select, _) => return,
            (Tool::Point, _) => {
                self.change_sketch(|draft| {
                    draft.point_at(target);
                });
                return;
            }
            (Tool::Domain, _) => {
                let mut draft = self.draft();
                if let Some(name) = domain {
                    draft.set("sketch", name, None);
                } else if let Some(region) = drawing
                    .regions()
                    .into_iter()
                    .find(|region| region.contains(at))
                {
                    let name = draft.free_key(&["sketch"], "domain");
                    draft.set("sketch", &name, Some(&region.entry()));
                }
                self.accept_draft(draft);
                return;
            }
            (Tool::Line, [a, b]) => {
                if a == b {
                    return;
                }
                // A chain ends where it meets other curves.
                let length = (b[0] - a[0]).hypot(b[1] - a[1]);
                let is_near = |points: &[Point]| closest(points, *b).0 < 1e-9 * length;
                let is_end = drawing.points.iter().any(|(_, point)| point == b)
                    || drawing.curves.iter().any(|curve| is_near(&curve.points));
                let ends = [*a, *b];
                self.change_sketch(|draft| {
                    let ends = ends.map(|place| draft.point_at(place));
                    let entry = format!("line {}", ends.join(", "));
                    draft.add_curve("line", &entry, &ends);
                });
                clicks = if is_end { Vec::new() } else { vec![target] };
            }
            (Tool::Rectangle, [a, b]) => {
                if a[0] == b[0] || a[1] == b[1] {
                    clicks.pop();
                } else {
                    let corners = [*a, [b[0], a[1]], *b, [a[0], b[1]]];
                    self.change_sketch(|draft| {
                        let names = corners.map(|place| draft.point_at(place));
                        for index in 0..4 {
                            let ends = [names[index].clone(), names[(index + 1) % 4].clone()];
                            let entry = format!("line {}", ends.join(", "));
                            draft.add_curve("line", &entry, &ends);
                        }
                    });
                    clicks.clear();
                }
            }
            (Tool::Circle, [center, edge]) => {
                let radius = (edge[0] - center[0]).hypot(edge[1] - center[1]);
                if radius > 0.0 {
                    let digits = (4.0 - radius.log10().floor()).max(0.0) as usize;
                    let text = format!("{radius:.digits$}");
                    let radius: f64 = text.parse().unwrap_or(radius);
                    let entry = format!("circle {}, {}", position(*center), coordinate(radius));
                    self.change_sketch(|draft| {
                        draft.add_curve("circle", &entry, &[]);
                    });
                    clicks.clear();
                }
            }
            (Tool::Arc, [a, b]) if a == b => {
                clicks.pop();
            }
            (Tool::Arc, [center, start, end]) => {
                if start == end {
                    clicks.pop();
                } else {
                    let places = [*center, *start, *end];
                    self.change_sketch(|draft| {
                        let names = places.map(|place| draft.point_at(place));
                        let entry = format!("arc {}", names.join(", "));
                        draft.add_curve("arc", &entry, &names[1..]);
                    });
                    clicks.clear();
                }
            }
            _ => {}
        }
        self.sketcher.clicks = clicks;
    }

    fn paint_sketch(&self, ui: &mut Ui, area: Rect, drawing: &Drawing, screen: Screen, grid: f64) {
        if ui.paint.is_silent() {
            return;
        }
        let theme = ui.theme;
        let clip = ui.paint.set_clip(area);
        paint_grid(ui, area, screen, grid);
        let selected = self.sketcher.selected.as_deref();
        let mesh = self.visible_mesh();
        let marked = self.preview.clone().unwrap_or_else(|| self.marked());
        let boundaries = marked.boundaries.iter();
        let marked_curves: Vec<&String> = boundaries
            .filter_map(|&index| mesh?.boundaries.get(index as usize))
            .collect();
        let domains = marked.domains.iter();
        let marked_domains: Vec<&String> = domains
            .filter_map(|&index| mesh?.domains.get(index))
            .collect();
        for (name, loops) in &drawing.domains {
            let shape = drawing.shape(loops);
            let shape: Vec<Vec<Point>> = shape
                .iter()
                .map(|points| points.iter().map(|point| screen.of(*point)).collect())
                .collect();
            let is_selected = selected == Some(name) || marked_domains.contains(&name);
            let (color, cover) = match is_selected {
                true => (MARK, 0.45),
                false => (theme.accent, 0.13),
            };
            ui.paint.tint(&shape, color, cover);
        }
        for curve in &drawing.curves {
            let is_selected = selected == Some(&curve.name) || marked_curves.contains(&&curve.name);
            let (color, width) = match is_selected {
                true => (MARK, 3.0),
                false => (theme.ink, 1.6),
            };
            for pair in curve.points.windows(2) {
                ui.paint
                    .line([screen.of(pair[0]), screen.of(pair[1])], width, color);
            }
        }
        for (name, point) in &drawing.points {
            let [x, y] = screen.of(*point);
            let (size, color) = match selected == Some(name) {
                true => (9.0, MARK),
                false => (6.0, theme.ink),
            };
            let place = Rect::new(x - size / 2.0, y - size / 2.0, size, size);
            ui.paint.fill_round(place, 1.5, color);
        }
        ui.paint.set_clip(clip);
    }

    /// What the next click would draw.
    fn paint_progress(&self, ui: &mut Ui, target: Point, screen: Screen, is_shown: bool) {
        if !is_shown {
            return;
        }
        let color = ui.theme.accent;
        let mut chain = |points: &[Point]| {
            for pair in points.windows(2) {
                ui.paint
                    .line([screen.of(pair[0]), screen.of(pair[1])], 1.6, color);
            }
        };
        match (self.sketcher.tool, &self.sketcher.clicks[..]) {
            (Tool::Line, [a]) => chain(&[*a, target]),
            (Tool::Rectangle, [a]) => {
                chain(&[*a, [target[0], a[1]], target, [a[0], target[1]], *a]);
            }
            (Tool::Circle, [center]) => {
                let radius = (target[0] - center[0]).hypot(target[1] - center[1]);
                chain(&arc_points(*center, radius, 0.0, std::f64::consts::TAU));
            }
            (Tool::Arc, [center]) => chain(&[*center, target]),
            (Tool::Arc, [center, start]) => chain(&arc_between([*center, *start, target])),
            _ => {}
        }
        let mut marks = self.sketcher.clicks.clone();
        marks.push(target);
        for mark in marks {
            let [x, y] = screen.of(mark);
            ui.paint
                .fill_round(Rect::new(x - 4.0, y - 4.0, 8.0, 8.0), 2.0, color);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn grids_have_round_steps() {
        for (size, step) in [(0.9, 1.0), (1.1, 2.0), (0.034, 0.05), (6e-7, 1e-6)] {
            assert!((round_step(size) / step - 1.0).abs() < 1e-12, "{size}");
        }
        assert_eq!(rounded(0.123, 0.02), 0.12);
        assert_eq!(rounded(-0.31, 0.1), -0.3);
        assert_eq!(rounded(1234.0, 50.0), 1250.0);
    }
}
