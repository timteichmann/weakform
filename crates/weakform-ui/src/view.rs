//! The picture in the middle: a mesh or a solution that can be moved and turned.

use std::time::{Duration, Instant};

use weakform_model::{InnerFace, NO_BOUNDARY};
use weakform_render::{
    Curves, Image, Look, Picture, Placement, SAMPLING, Scene, Style, View, short, short_among,
};

use crate::catalog::Place;
use crate::controls::{Pointer, TEXT, Ui, id};
use crate::paint::Rect;
use crate::references::{Picked, References};
use crate::theme::Theme;
use crate::worker::MeshView;

/// From where a scene is seen, as far as it differs from what the scene asks for.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Camera {
    pub view: Option<View>,
    pub placement: Option<Placement>,
}

/// What the image on the screen shows.
#[derive(Clone, Debug, PartialEq)]
struct Key {
    /// A number that is different for each picture.
    picture: u64,
    camera: Camera,
    size: [usize; 2],
    scale: f64,
    sampling: usize,
    marked: References,
    look: Look,
    reach: Option<[[f64; 2]; 3]>,
    pins: Vec<Pin>,
    style: Style,
}

/// A place on a surface that is marked with its value: a triangle and the parts that its
/// corners have there.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Pin {
    triangle: usize,
    parts: [f64; 3],
}

impl Pin {
    fn position(&self, scene: &Scene) -> [f64; 3] {
        let corners = scene.triangles[self.triangle].corners;
        [0, 1, 2].map(|axis| (0..3).map(|i| self.parts[i] * corners[i][axis]).sum())
    }

    fn value(&self, scene: &Scene) -> f64 {
        let values = scene.triangles[self.triangle].values;
        values
            .iter()
            .zip(self.parts)
            .map(|(v, part)| v * part)
            .sum()
    }

    /// Its value, and where it is if the shape is the real one.
    fn text(&self, scene: &Scene) -> String {
        let value = short_among(self.value(scene), scene.width());
        if scene.is_deformed {
            return value;
        }
        let count = if scene.view == View::Plane { 2 } else { 3 };
        let position = self.position(scene);
        let names = scene.axes.iter().zip(position).take(count);
        let places: Vec<String> = names
            .map(|(name, x)| format!("{name} {}", short(x)))
            .collect();
        format!("{value} at {}", places.join(", "))
    }
}

/// The marked places of a picture with a number of triangles.
#[derive(Clone, Debug, Default)]
pub struct Pins {
    pins: Vec<Pin>,
    count: usize,
}

impl Pins {
    pub fn is_empty(&self) -> bool {
        self.pins.is_empty()
    }

    /// Those of a scene. Other scenes have other triangles.
    fn of(&mut self, scene: &Scene) -> &[Pin] {
        if self.count != scene.triangles.len() {
            self.pins.clear();
            self.count = scene.triangles.len();
        }
        &self.pins
    }

    /// Adds a place, or removes the one that is already there.
    fn toggle(&mut self, scene: &Scene, pin: Pin) {
        const REACH: f64 = 8.0;
        let pixel = scene.pixels();
        let [x, y] = pixel(pin.position(scene));
        let is_far = |known: &Pin| {
            let [left, top] = pixel(known.position(scene));
            (left - x).hypot(top - y) > REACH
        };
        let before = self.pins.len();
        self.pins.retain(is_far);
        if self.pins.len() == before {
            self.pins.push(pin);
        }
    }
}

/// A picture with what decides on how it is seen.
pub struct Exhibit<'a> {
    /// A number that is different for each picture.
    pub number: u64,
    pub picture: &'a mut Picture,
    pub camera: &'a mut Camera,
    /// How it is drawn, unless as the picture itself asks for.
    pub look: Option<Look>,
    /// The limits along each axis that fit into it, if there are others than its own.
    pub reach: Option<[[f64; 2]; 3]>,
    /// Its mesh, if boundaries can be picked.
    pub mesh: Option<&'a MeshView>,
    /// Domains and boundaries that stand out.
    pub marked: References,
    /// The only places that can be picked, if not all of them can.
    pub wanted: Option<Place>,
    pub pins: &'a mut Pins,
}

/// The name of a boundary and its place in the picture.
type Label = (String, [f64; 2]);

#[derive(Default)]
pub struct Viewer {
    cache: Option<(Key, Image, Vec<Label>)>,
    last_change: Option<Instant>,
}

/// Radius of the lower corners.
const CORNER: f64 = 9.0;
/// How long nothing may move before edges become smooth.
const REST: Duration = Duration::from_millis(150);

impl Viewer {
    /// Whether a better image is possible without any input.
    pub fn is_waiting(&self) -> bool {
        self.last_change.is_some()
    }

    /// The size of the picture on the screen in pixels, and their number per unit.
    pub fn size(&self) -> Option<([usize; 2], f64)> {
        self.cache.as_ref().map(|(key, ..)| (key.size, key.scale))
    }

    /// Shows a picture. Returns the domain or boundary below the pointer, and whether there
    /// was a click.
    pub fn show(
        &mut self,
        ui: &mut Ui,
        area: Rect,
        Exhibit {
            number,
            picture,
            camera,
            look,
            reach,
            mesh: boundaries,
            marked,
            wanted,
            pins,
        }: Exhibit<'_>,
    ) -> (Option<Picked>, bool) {
        let control = id("view");
        let scale = ui.paint.scale();
        let size = [area.width(), area.height()].map(|x| (x * scale).round() as usize);
        if size.contains(&0) {
            return (None, false);
        }
        let theme = ui.theme;
        let style = style(theme);
        // Choosing places for a field goes on.
        let focus = ui.memory.focus;
        let response = ui.touch(control, area);
        ui.keep_choosing(focus);
        let mut found = None;
        let mut is_clicked = false;
        let mut name = None;
        let mut point = None;
        let mut shown = Look::default();
        let mut pinned = Vec::new();
        let at = [0, 1].map(|i| ui.input.pointer[i] - [area.left, area.top][i]);
        match picture {
            Picture::Curves(curves) => {
                (curves.size, curves.scale, curves.style) = (size, scale, style);
                if let Some(look) = look {
                    curves.range = look.range;
                }
                shown.range = curves.range;
                if response.is_hovered && !ui.paint.is_silent() {
                    point = curves.point_at(at);
                    name = point.map(|(index, point, _)| point_text(curves, index, point));
                }
            }
            Picture::Scene(scene) => {
                (scene.size, scene.scale, scene.style) = (size, scale, style);
                scene.look = look.unwrap_or(scene.look);
                shown = scene.look;
                scene.reach = reach;
                scene.lines.clear();
                scene.marked.clone_from(&marked.boundaries);
                scene.marked_parts.clone_from(&marked.domains);
                scene.inner.clear();
                if let Some(mesh) = boundaries {
                    let is_shown = |face: &&InnerFace| {
                        let is_marked = |index| marked.boundaries.contains(&index);
                        face.boundary.is_some_and(is_marked)
                            || face
                                .domains
                                .iter()
                                .any(|side| marked.domains.contains(side))
                    };
                    let inner = mesh.inner.iter().filter(is_shown);
                    scene.inner = inner.map(|face| face.corners).collect();
                    let is_marked = |line: &&(u32, _)| marked.boundaries.contains(&line.0);
                    let lines = mesh.lines.iter().filter(is_marked);
                    scene.lines = lines.map(|(_, line)| *line).collect();
                }
                place(scene, camera);
                if navigate(ui, scene, area, camera, response.is_held) {
                    self.last_change = Some(Instant::now());
                }
                place(scene, camera);
                let is_still = !ui.input.is_down.contains(&true);
                if let Some(mesh) = boundaries
                    && response.is_hovered
                    && (is_still || response.is_clicked)
                {
                    found = place_at(scene, mesh, at, wanted);
                    name = found.as_ref().map(|found| found.name.clone());
                    is_clicked = response.is_clicked && ui.input.travelled < 3.0;
                }
                if scene.parts.is_empty() {
                    let is_click = response.is_clicked && ui.input.travelled < 3.0;
                    let is_needed = is_click || is_still && !ui.paint.is_silent();
                    let found = scene
                        .triangle_at(at)
                        .filter(|_| response.is_hovered && is_needed);
                    let pin = found.map(|(triangle, parts)| Pin { triangle, parts });
                    pins.of(scene);
                    if let Some(pin) = pin {
                        name = Some(pin.text(scene));
                        if is_click {
                            pins.toggle(scene, pin);
                        }
                    }
                    pinned = pins.of(scene).to_vec();
                }
                let texts = pinned
                    .iter()
                    .map(|pin| (pin.position(scene), pin.text(scene)));
                scene.pins = texts.collect();
            }
        }
        if self.last_change.is_some_and(|time| time.elapsed() > REST) {
            self.last_change = None;
        }
        let key = Key {
            picture: number,
            camera: *camera,
            size,
            scale,
            sampling: if self.last_change.is_some() {
                1
            } else {
                SAMPLING
            },
            marked,
            look: shown,
            reach,
            pins: pinned,
            style,
        };
        let is_outdated = self.cache.as_ref().is_none_or(|(known, ..)| *known != key);
        if is_outdated && !ui.paint.is_silent() {
            if let Picture::Scene(scene) = &mut *picture {
                scene.sampling = key.sampling;
            }
            let labels = match (&*picture, boundaries) {
                (Picture::Scene(scene), Some(mesh)) => visible_labels(scene, mesh),
                _ => Vec::new(),
            };
            self.cache = Some((key, picture.draw(), labels));
        }
        if let Some((_, image, labels)) = &self.cache {
            ui.paint.copy(image, area, CORNER);
            let moved = |[x, y]: [f64; 2]| [area.left + x, area.top + y];
            let labels = labels.iter().map(|(name, at)| (name.clone(), moved(*at)));
            ui.paint.labels.extend(labels);
        }
        if let (Some((.., [x, y])), Picture::Curves(_)) = (point, &*picture) {
            let [x, y] = [area.left + x, area.top + y];
            let dot = |radius: f64| Rect::new(x - radius, y - radius, 2.0 * radius, 2.0 * radius);
            ui.paint.fill_round(dot(5.0), 5.0, theme.panel);
            ui.paint.fill_round(dot(3.5), 3.5, theme.ink);
        }
        if let Some(name) = name {
            if boundaries.is_some() {
                ui.memory.pointer = Pointer::Hand;
            }
            let [x, y] = ui.input.pointer;
            ui.memory.hint = Some((Rect::new(x, y, 0.0, 14.0), name));
        }
        (found, is_clicked)
    }
}

/// The colors of pictures.
pub fn style(theme: &Theme) -> Style {
    Style {
        surface: theme.panel,
        ink: theme.ink,
        soft: theme.soft,
        grid: theme.edge,
        text: TEXT,
    }
}

/// The name of a curve and a point on it.
fn point_text(curves: &Curves, index: usize, [x, y]: [f64; 2]) -> String {
    let place = format!("{} at {} {}", short(y), curves.axis, short(x));
    match curves.series.len() {
        1 => place,
        _ => format!("{}: {place}", curves.series[index].name),
    }
}

fn place(scene: &mut Scene, camera: &Camera) {
    if let Some(view) = camera.view {
        scene.view = view;
    }
    scene.placement = camera.placement.unwrap_or(Placement::Fitting);
}

/// Moves the camera and returns whether it moved.
fn navigate(ui: &mut Ui, scene: &Scene, area: Rect, camera: &mut Camera, is_held: bool) -> bool {
    const TURN: f64 = 0.4;
    const ZOOM: f64 = 1.15;
    let before = *camera;
    let is_over = ui.is_over(area);
    let input = &ui.input;
    let moved = input.moved;
    if is_over && input.is_double {
        *camera = Camera::default();
        return *camera != before;
    }
    let has_moved = moved != [0.0; 2];
    let is_other = is_over && (input.is_down[1] || input.is_down[2]);
    let is_turning = is_held && !input.modifiers.shift && !is_other;
    let ([right, up], factor) = scene.directions();
    let [low, high] = scene.frame();
    let middle = [0, 1].map(|i| (low[i] + high[i]) / 2.0);
    // The position in the middle of the picture, at the depth of the scene.
    let center = match scene.placement {
        Placement::Free { center, .. } => center,
        Placement::Fitting => {
            let mut limits = [[f64::INFINITY; 3], [f64::NEG_INFINITY; 3]];
            for corner in scene.triangles.iter().flat_map(|t| t.corners) {
                for i in 0..3 {
                    limits[0][i] = limits[0][i].min(corner[i]);
                    limits[1][i] = limits[1][i].max(corner[i]);
                }
            }
            let around = [0, 1, 2].map(|i| (limits[0][i] + limits[1][i]) / 2.0);
            let at = scene.pixels()(around);
            shifted(
                around,
                right,
                up,
                [0, 1].map(|i| (middle[i] - at[i]) / factor),
            )
        }
    };
    if input.scrolled != 0.0 && is_over {
        let scale_new = factor * ZOOM.powf(input.scrolled);
        // What is below the pointer remains there.
        let place = [area.left, area.top];
        let at = [0, 1].map(|i| input.pointer[i] - place[i] - middle[i]);
        let change = at.map(|x| x / factor - x / scale_new);
        camera.placement = Some(Placement::Free {
            center: shifted(center, right, up, change),
            scale: scale_new,
        });
    } else if let (true, true, View::Angles { around, above }) = (is_turning, has_moved, scene.view)
    {
        camera.view = Some(View::Angles {
            around: (around - TURN * moved[0]).rem_euclid(360.0),
            above: (above + TURN * moved[1]).clamp(-90.0, 90.0),
        });
        // The size would change with each angle otherwise.
        camera.placement = Some(Placement::Free {
            center,
            scale: factor,
        });
    } else if (is_held || is_other) && has_moved {
        let change = moved.map(|x| -x / factor);
        camera.placement = Some(Placement::Free {
            center: shifted(center, right, up, change),
            scale: factor,
        });
    }
    *camera != before
}

/// A position that is moved by distances to the right and down in the picture.
fn shifted(position: [f64; 3], right: [f64; 3], up: [f64; 3], [x, y]: [f64; 2]) -> [f64; 3] {
    [0, 1, 2].map(|i| position[i] + x * right[i] - y * up[i])
}

/// The names of the boundaries that can be picked where they are written.
fn visible_labels(scene: &Scene, mesh: &MeshView) -> Vec<Label> {
    let pixel = scene.pixels();
    let labels = scene.labels.iter().map(|(at, name)| (name, pixel(*at)));
    let is_visible = |(name, at): &(&String, [f64; 2])| {
        let found = boundary_at(scene, mesh, *at);
        found.and_then(|index| mesh.boundaries.get(index as usize)) == Some(name)
    };
    let visible = labels.filter(is_visible);
    visible.map(|(name, at)| (name.clone(), at)).collect()
}

/// The boundary at a place in the picture, or the domain if there is none. With `wanted`,
/// only this kind counts.
fn place_at(scene: &Scene, mesh: &MeshView, at: [f64; 2], wanted: Option<Place>) -> Option<Picked> {
    if wanted != Some(Place::Domain)
        && let Some(index) = boundary_at(scene, mesh, at)
    {
        return Some(Picked {
            place: Place::Boundary,
            name: mesh.boundaries.get(index as usize)?.clone(),
        });
    }
    if wanted == Some(Place::Boundary) {
        return None;
    }
    let (triangle, _) = scene.triangle_at(at)?;
    let domain = scene.triangles[triangle].values[0] as usize;
    Some(Picked {
        place: Place::Domain,
        name: mesh.domains.get(domain)?.clone(),
    })
}

fn boundary_at(scene: &Scene, mesh: &MeshView, at: [f64; 2]) -> Option<u32> {
    if mesh.is_volume {
        let (triangle, _) = scene.triangle_at(at)?;
        return Some(scene.triangles[triangle].tag).filter(|tag| *tag != NO_BOUNDARY);
    }
    const REACH: f64 = 7.0;
    let mut closest = None;
    let pixel = scene.pixels();
    for (index, line) in &mesh.lines {
        let [a, b] = line.map(&pixel);
        let along = [b[0] - a[0], b[1] - a[1]];
        let offset = [at[0] - a[0], at[1] - a[1]];
        let length = along[0].powi(2) + along[1].powi(2);
        let part = (offset[0] * along[0] + offset[1] * along[1]) / length.max(1e-300);
        let part = part.clamp(0.0, 1.0);
        let distance = (offset[0] - part * along[0]).hypot(offset[1] - part * along[1]);
        if distance < closest.map_or(REACH, |(known, _)| known) {
            closest = Some((distance, *index));
        }
    }
    closest.map(|(_, index)| index)
}
