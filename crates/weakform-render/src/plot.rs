//! Complete plots with a scale and axes.

use std::collections::HashMap;
use std::sync::OnceLock;

use crate::Image;
use crate::canvas::{Align, Canvas, Corner};
use crate::color::{
    Color, Coloring, GRID, INK, SECONDARY_INK, SURFACE, Scale, labels, mix, several, ticks,
    visible_on,
};
use crate::text::{Face, text_width};

/// Samples per pixel in each direction for pictures that are kept.
pub const SAMPLING: usize = 3;
/// Height of titles compared to other text.
const TITLE: f64 = 1.27;
const MARGIN: f64 = 24.0;
/// Colors of parts, in an order in which neighbors differ clearly.
const PARTS: [Color; 8] = [
    [0x25, 0x7d, 0xe0],
    [0xf4, 0x72, 0x30],
    [0x00, 0xb8, 0x94],
    [0xf2, 0xa6, 0x00],
    [0xee, 0x7f, 0xac],
    [0x00, 0x8a, 0x17],
    [0x6a, 0x4c, 0xe2],
    [0xec, 0x46, 0x47],
];
/// Colors of the directions in space.
const AXES: [Color; 3] = [[0xe0, 0x3e, 0x3e], [0x2f, 0x9e, 0x44], [0x2b, 0x6c, 0xe6]];
/// Number of colors between the smallest and the largest value.
const PALETTE: usize = 512;
/// The color of what stands out, far from those of all parts.
pub const MARK: Color = [0xcc, 0x00, 0xff];
/// Its share in the colors of parts that stand out, and in front of what is hidden.
const MARKED_PART: f64 = 0.85;
const VEIL: f64 = 0.55;
/// How much the other parts fade next to them.
const FADED: f64 = 0.6;
/// Pixels to the right of the drawing for the scale.
const SCALE_WIDTH: f64 = 130.0;

/// Colors of everything that does not stand for a value.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Style {
    pub surface: Color,
    pub ink: Color,
    pub soft: Color,
    pub grid: Color,
    /// Height of capital letters.
    pub text: f64,
}

impl Default for Style {
    /// Dark on white, as for documents.
    fn default() -> Self {
        Style {
            surface: SURFACE,
            ink: INK,
            soft: SECONDARY_INK,
            grid: GRID,
            text: 11.0,
        }
    }
}

/// A side of a triangle that is drawn as a line.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Side {
    Hidden,
    /// Between two cells of the mesh.
    Mesh,
    /// An edge of the geometry.
    Outline,
}

/// A piece of a surface.
#[derive(Clone, Copy, Debug)]
pub struct Triangle {
    pub corners: [[f64; 3]; 3],
    pub values: [f64; 3],
    /// Side `i` is opposite to corner `i`.
    pub sides: [Side; 3],
    /// The number of the face that it belongs to.
    pub tag: u32,
    /// The number of the part that it belongs to.
    pub part: u32,
}

/// A triangle between two parts of a shape or inside of one, which others hide.
#[derive(Clone, Copy, Debug)]
pub struct InnerFace {
    pub corners: [[f64; 3]; 3],
    pub tag: u32,
    /// The parts on both sides.
    pub parts: [u32; 2],
}

/// Directions that are perpendicular to a surface at each corner of its triangles.
///
/// Where the surface has no edge, triangles that meet have the same, so that it looks
/// round.
#[derive(Clone, Debug, Default)]
pub struct Normals(OnceLock<Vec<[[f64; 3]; 3]>>);

impl Normals {
    /// They are found when they are needed first, after which the triangles must not
    /// change.
    fn of(&self, triangles: &[Triangle]) -> &[[[f64; 3]; 3]] {
        self.0.get_or_init(|| {
            /// Cosine of the largest angle that is no edge, about 40 degrees
            const ROUND: f64 = 0.77;
            let corners = triangles.iter().flat_map(|t| t.corners).flatten();
            let size = corners.fold(0.0, |size: f64, x| size.max(x.abs()));
            // Positions are the same except for rounding errors.
            let key = |p: [f64; 3]| p.map(|x| (x / size * 1e7).round() as i64);
            let flat: Vec<[f64; 3]> = triangles.iter().map(Triangle::normal).collect();
            let mut around: HashMap<[i64; 3], Vec<u32>> = HashMap::new();
            for (index, triangle) in triangles.iter().enumerate() {
                for corner in triangle.corners {
                    around.entry(key(corner)).or_default().push(index as u32);
                }
            }
            let smooth = triangles.iter().zip(&flat).map(|(triangle, own)| {
                let own_length = dot(*own, *own).sqrt();
                triangle.corners.map(|corner| {
                    let mut sum = [0.0; 3];
                    for &other in &around[&key(corner)] {
                        let other = flat[other as usize];
                        let cosine = dot(*own, other) / (own_length * dot(other, other).sqrt());
                        // Sides of a surface are not told apart, so signs may differ.
                        if cosine.abs() > ROUND {
                            sum = [0, 1, 2].map(|i| sum[i] + cosine.signum() * other[i]);
                        }
                    }
                    let length = dot(sum, sum).sqrt();
                    sum.map(|x| if length > 0.0 { x / length } else { 0.0 })
                })
            });
            smooth.collect()
        })
    }
}

impl Triangle {
    /// A vector that is perpendicular to it and as long as twice its area.
    fn normal(&self) -> [f64; 3] {
        let [a, b, c] = self.corners;
        let edge = |p: [f64; 3]| [0, 1, 2].map(|i| p[i] - a[i]);
        let (u, v) = (edge(b), edge(c));
        [
            u[1] * v[2] - u[2] * v[1],
            u[2] * v[0] - u[0] * v[2],
            u[0] * v[1] - u[1] * v[0],
        ]
    }
}

/// A vector at a position.
#[derive(Clone, Copy, Debug)]
pub struct Arrow {
    pub position: [f64; 3],
    pub vector: [f64; 3],
}

/// How to look at a scene.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum View {
    /// The first two axes point to the right and up.
    Plane,
    /// From a direction given by angles in degrees: the one around the third axis,
    /// where 0 looks along the second axis, and the height above the horizon.
    Angles { around: f64, above: f64 },
}

impl View {
    /// Directions to the right, up and towards the viewer.
    fn directions(self) -> [[f64; 3]; 3] {
        let View::Angles { around, above } = self else {
            return [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
        };
        let (sin, cos) = around.to_radians().sin_cos();
        let (rise, level) = above.to_radians().sin_cos();
        [
            [cos, sin, 0.0],
            [-sin * rise, cos * rise, level],
            [sin * level, -cos * level, rise],
        ]
    }
}

/// Where a scene is in its picture.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Placement {
    /// As large as there is room.
    Fitting,
    /// A position is in the middle, and one unit of length appears as long as `scale`.
    Free { center: [f64; 3], scale: f64 },
}

/// How values are shown, whatever they are.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Look {
    /// Limits of the colors. Those that are missing follow from the values.
    pub range: [Option<f64>; 2],
    pub coloring: Coloring,
    /// Whether the cells of the mesh are drawn.
    pub has_mesh: bool,
    /// Whether there are lines along which the value is the same.
    pub has_lines: bool,
    /// Whether there are lines at round coordinates.
    pub has_grid: bool,
    /// Whether the places of the smallest and the largest value are marked.
    pub has_extremes: bool,
    /// Whether only the edges of the shape are drawn, so that lines inside are visible.
    pub is_wireframe: bool,
}

/// Everything that a plot of a surface shows.
#[derive(Clone, Debug)]
pub struct Scene {
    pub title: String,
    pub triangles: Vec<Triangle>,
    pub arrows: Vec<Arrow>,
    /// Length of the longest arrow in the units of the coordinates.
    pub arrow_length: f64,
    /// Lines along a vector: their points with values.
    pub streamlines: Vec<Vec<([f64; 3], f64)>>,
    pub axes: [String; 3],
    pub view: View,
    pub placement: Placement,
    /// The limits along each axis that fit into the picture, if they are not those of the
    /// scene. With them, scenes that follow each other are in the same place.
    pub reach: Option<[[f64; 2]; 3]>,
    /// Names of parts. If there are any, the values are the indices of parts, which
    /// decide on the colors.
    pub parts: Vec<String>,
    /// Whether the names are written next to their colors.
    pub has_legend: bool,
    /// What the tags and the parts of triangles are called.
    pub tag_names: Vec<String>,
    pub part_names: Vec<String>,
    /// Faces that stand out by their tags. In colors that stand for values, they are only
    /// hatched. Those that are behind others shine through.
    pub marked: Vec<u32>,
    /// Parts that stand out in the same way.
    pub marked_parts: Vec<u32>,
    /// What can only be seen if it stands out.
    pub inner: Vec<InnerFace>,
    /// Lines along the faces of a plane shape, with their tags.
    pub borders: Vec<(u32, [[f64; 3]; 2])>,
    /// Texts at positions on the surface.
    pub labels: Vec<([f64; 3], String)>,
    pub look: Look,
    /// Whether the shape is not the real one because displacements are exaggerated.
    pub is_deformed: bool,
    /// The factor of displacements that are not shown as they are, which the title tells.
    pub exaggeration: Option<f64>,
    /// Places on the surface that are marked, with their texts.
    pub pins: Vec<([f64; 3], String)>,
    /// Width and height in pixels.
    pub size: [usize; 2],
    /// Pixels per unit of the sizes of text and margins, for screens with small pixels.
    pub scale: f64,
    /// Samples per pixel in each direction, for smooth edges.
    pub sampling: usize,
    pub style: Style,
    pub normals: Normals,
}

/// Something that can be drawn.
#[derive(Clone, Debug)]
#[expect(clippy::large_enum_variant, reason = "there are few of them")]
pub enum Picture {
    Scene(Scene),
    Curves(Curves),
}

impl Picture {
    pub fn draw(&self) -> Image {
        match self {
            Picture::Scene(scene) => scene.draw(),
            Picture::Curves(curves) => curves.draw(),
        }
    }
}

fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

/// The limits of numbers, ignoring those that are not finite.
fn limits(values: impl Iterator<Item = f64>) -> [f64; 2] {
    let finite = values.filter(|value| value.is_finite());
    let [low, high] = finite.fold([f64::INFINITY, f64::NEG_INFINITY], |[low, high], value| {
        [low.min(value), high.max(value)]
    });
    if low <= high { [low, high] } else { [0.0, 0.0] }
}

/// A linear map from numbers to pixels.
#[derive(Clone, Copy)]
struct Axis {
    start: f64,
    origin: f64,
    factor: f64,
}

impl Axis {
    fn pixel(&self, value: f64) -> f64 {
        self.origin + self.factor * (value - self.start)
    }

    fn value(&self, pixel: f64) -> f64 {
        self.start + (pixel - self.origin) / self.factor
    }
}

/// How positions become pixels.
#[derive(Clone, Copy)]
struct Projection {
    right: [f64; 3],
    up: [f64; 3],
    front: [f64; 3],
    /// Pixels per unit.
    factor: f64,
    axes: [Axis; 2],
    /// Smallest and largest values to the right and up.
    limits: [[f64; 2]; 2],
}

impl Projection {
    fn pixel(&self, position: [f64; 3]) -> [f64; 2] {
        let [horizontal, vertical] = self.axes;
        [
            horizontal.pixel(dot(position, self.right)),
            vertical.pixel(dot(position, self.up)),
        ]
    }
}

impl Default for Scene {
    /// A scene that shows nothing.
    fn default() -> Self {
        Scene {
            title: String::new(),
            triangles: Vec::new(),
            arrows: Vec::new(),
            arrow_length: 0.0,
            streamlines: Vec::new(),
            axes: Default::default(),
            view: View::Plane,
            placement: Placement::Fitting,
            reach: None,
            parts: Vec::new(),
            has_legend: true,
            tag_names: Vec::new(),
            part_names: Vec::new(),
            marked: Vec::new(),
            marked_parts: Vec::new(),
            inner: Vec::new(),
            borders: Vec::new(),
            labels: Vec::new(),
            look: Look::default(),
            is_deformed: false,
            exaggeration: None,
            pins: Vec::new(),
            size: [1200, 900],
            scale: 1.0,
            sampling: SAMPLING,
            style: Style::default(),
            normals: Normals::default(),
        }
    }
}

impl Scene {
    fn is_marked(&self, triangle: &Triangle) -> bool {
        self.marked.contains(&triangle.tag) || self.marked_parts.contains(&triangle.part)
    }

    /// Shows what stands out without hiding colors that belong to parts or values.
    fn draw_marks(&self, canvas: &mut Canvas, end: impl Fn([f64; 3]) -> Corner) {
        /// The width of lines.
        const WIDTH: f64 = 3.5;
        const HATCHING: f64 = 0.8;
        if self.marked.is_empty() && self.marked_parts.is_empty() {
            return;
        }
        let is_plane = self.view == View::Plane;
        let has_values = self.parts.is_empty();
        let marked = self.triangles.iter().filter(|t| self.is_marked(t));
        if !is_plane {
            let is_shown = |face: &&InnerFace| {
                let mut parts = face.parts.iter();
                self.marked.contains(&face.tag) || parts.any(|i| self.marked_parts.contains(i))
            };
            let inner = self.inner.iter().filter(is_shown).map(|face| face.corners);
            let all = marked.clone().map(|triangle| triangle.corners).chain(inner);
            let all: Vec<[Corner; 3]> = all.map(|corners| corners.map(&end)).collect();
            match has_values {
                true => canvas.hatch(&all, MARK, HATCHING, 3.0),
                false => canvas.veil(&all, MARK, VEIL, 3.0),
            }
        }
        if has_values {
            for triangle in marked {
                for (i, side) in triangle.sides.iter().enumerate() {
                    if *side == Side::Outline {
                        let ends = [(i + 1) % 3, (i + 2) % 3].map(|i| triangle.corners[i]);
                        canvas.hidden_line(ends.map(&end), WIDTH, MARK, 3.0);
                    }
                }
            }
        }
        let borders = self.borders.iter();
        for (_, line) in borders.filter(|(tag, _)| self.marked.contains(tag)) {
            canvas.line(line.map(|position| end(position).position), WIDTH, MARK);
        }
    }

    /// The top left and the bottom right corner of the room for the drawing.
    /// Places in the picture are in pixels divided by its scale.
    pub fn frame(&self) -> [[f64; 2]; 2] {
        let [width, height] = self.size.map(|size| size as f64 / self.scale);
        let is_plane = self.view == View::Plane;
        let title = if self.title.is_empty() { 0.0 } else { 50.0 };
        // The numbers of a grid around a body need room.
        let has_box = self.look.has_grid && !is_plane;
        let space = if has_box { 44.0 } else { 0.0 };
        let left = if is_plane { 60.0 } else { space };
        let low = [MARGIN + left, MARGIN + title];
        // A single part needs no explanation of its color.
        let scale = if self.parts.len() == 1 || !self.parts.is_empty() && !self.has_legend {
            0.0
        } else {
            SCALE_WIDTH
        };
        let high = [
            width - MARGIN - scale - space,
            height - MARGIN - if is_plane { 40.0 } else { 0.75 * space },
        ];
        [low, [0, 1].map(|i| high[i].max(low[i] + 1.0))]
    }

    /// Whether a grid is drawn around a body.
    fn has_box(&self) -> bool {
        self.look.has_grid && self.view != View::Plane
    }

    /// The smallest and the largest coordinate along each axis.
    pub fn bounds(&self) -> [[f64; 2]; 3] {
        let corners = || self.triangles.iter().flat_map(|t| t.corners);
        [0, 1, 2].map(|axis| limits(corners().map(|p| p[axis])))
    }

    /// The colors of the values.
    fn value_scale(&self) -> Scale {
        let values = self.triangles.iter().flat_map(|t| t.values);
        Scale::new(values, self.look.range, self.look.coloring)
    }

    fn projection(&self) -> Projection {
        let [right, up, front] = self.view.directions();
        let [frame_low, frame_high] = self.frame();
        let room = [0, 1].map(|i| frame_high[i] - frame_low[i]);
        let is_boxed = self.has_box() || self.reach.is_some();
        let corners: &mut dyn FnMut([f64; 3]) -> [f64; 2] = match is_boxed {
            true => {
                let corners = box_corners(self.reach.unwrap_or_else(|| self.bounds()));
                &mut move |axis| limits(corners.iter().map(|p| dot(*p, axis)))
            }
            false => &mut |axis| {
                let corners = self.triangles.iter().flat_map(|t| t.corners);
                limits(corners.map(|p| dot(p, axis)))
            },
        };
        let [left, end] = corners(right);
        let [bottom, top] = corners(up);
        // The drawing is in the middle of the room.
        let (center, factor) = match self.placement {
            Placement::Fitting => {
                let extent = [(end - left).max(1e-300), (top - bottom).max(1e-300)];
                let factor = (room[0] / extent[0]).min(room[1] / extent[1]);
                ([(left + end) / 2.0, (bottom + top) / 2.0], factor)
            }
            Placement::Free { center, scale } => ([right, up].map(|axis| dot(center, axis)), scale),
        };
        let horizontal = Axis {
            start: center[0],
            origin: frame_low[0] + room[0] / 2.0,
            factor,
        };
        let vertical = Axis {
            start: center[1],
            origin: frame_low[1] + room[1] / 2.0,
            factor: -factor,
        };
        Projection {
            right,
            up,
            front,
            factor,
            axes: [horizontal, vertical],
            limits: [[left, end], [bottom, top]],
        }
    }

    /// Finds out where positions are in the picture.
    pub fn pixels(&self) -> impl Fn([f64; 3]) -> [f64; 2] + use<> {
        let projection = self.projection();
        move |position| projection.pixel(position)
    }

    /// Directions to the right and up in the picture, and how long one unit appears.
    pub fn directions(&self) -> ([[f64; 3]; 2], f64) {
        let projection = self.projection();
        ([projection.right, projection.up], projection.factor)
    }

    /// The closest triangle at a place in the picture, with the part that each of its
    /// corners has there.
    pub fn triangle_at(&self, [x, y]: [f64; 2]) -> Option<(usize, [f64; 3])> {
        let projection = self.projection();
        let mut closest: Option<(f64, usize, [f64; 3])> = None;
        for (index, triangle) in self.triangles.iter().enumerate() {
            let [a, b, c] = triangle.corners.map(|corner| projection.pixel(corner));
            let area = (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0]);
            let part = |p: [f64; 2], q: [f64; 2]| {
                ((p[0] - x) * (q[1] - y) - (p[1] - y) * (q[0] - x)) / area
            };
            let parts = [part(b, c), part(c, a), part(a, b)];
            if !parts.iter().all(|part| *part >= 0.0) {
                continue;
            }
            let depths = triangle.corners.iter().zip(parts);
            let depth = depths.map(|(corner, part)| part * dot(*corner, projection.front));
            let depth = depth.sum();
            if closest.is_none_or(|(known, ..)| depth > known) {
                closest = Some((depth, index, parts));
            }
        }
        closest.map(|(_, index, parts)| (index, parts))
    }

    pub fn draw(&self) -> Image {
        let Style { surface, ink, .. } = self.style;
        let [width, height] = self.size.map(|size| size as f64 / self.scale);
        let values = self.triangles.iter().flat_map(|t| t.values);
        let range = limits(values);
        let scale = self.value_scale();
        let mut palette: Vec<Color> = if self.parts.is_empty() {
            let entries = 0..PALETTE;
            entries
                .map(|i| scale.color_at(i as f64 / (PALETTE - 1) as f64))
                .collect()
        } else {
            (0..=PARTS.len())
                .map(|part| part_color(part, &self.style))
                .collect()
        };
        let marked = palette.len();
        palette.push(MARK);
        let tinted = palette.len();
        if !self.parts.is_empty() && !self.marked_parts.is_empty() {
            let marks = palette[..marked].iter().map(|&c| mix(c, MARK, MARKED_PART));
            let marks: Vec<Color> = marks.collect();
            for color in &mut palette[..marked] {
                *color = mix(*color, surface, FADED);
            }
            palette.extend(marks);
        }
        let mut canvas = Canvas::new(self.size, self.scale, self.sampling, palette, surface);
        let projection = self.projection();
        let Projection {
            right,
            up,
            front,
            factor,
            axes: [horizontal, vertical],
            ..
        } = projection;
        let is_plane = self.view == View::Plane;
        // From above and a little from the left of the viewer
        let light = [0, 1, 2].map(|i| -0.3 * right[i] + 0.45 * up[i] + 0.84 * front[i]);
        let [frame_low, frame_high] = self.frame();
        let project = |p: [f64; 3]| projection.pixel(p);

        let corner = |triangle: &Triangle, i: usize| Corner {
            position: project(triangle.corners[i]),
            depth: factor * dot(triangle.corners[i], front),
            value: if self.parts.is_empty() {
                scale.position(triangle.values[i]) * (PALETTE - 1) as f64
            } else {
                triangle.values[i].min(PARTS.len() as f64)
            },
        };
        if self.has_box() {
            self.draw_box(&mut canvas, front, project);
        }
        let normals = match is_plane {
            true => &[][..],
            false => self.normals.of(&self.triangles),
        };
        // The colors of parts are all that a mesh shows.
        let is_wireframe = self.look.is_wireframe && self.parts.is_empty();
        let filled = self.triangles.iter().filter(|_| !is_wireframe);
        for (index, triangle) in filled.enumerate() {
            let shades = normals.get(index).map_or([1.0; 3], |normals| {
                self.brightness(triangle, normals, light, front)
            });
            let mut corners = [0, 1, 2].map(|i| corner(triangle, i));
            if self.parts.is_empty() {
                // The colors belong to the values.
            } else if self.marked.contains(&triangle.tag) {
                corners.iter_mut().for_each(|c| c.value = marked as f64);
            } else if self.marked_parts.contains(&triangle.part) {
                corners.iter_mut().for_each(|c| c.value += tinted as f64);
            }
            canvas.triangle(corners, shades);
        }
        let styles = [
            (Side::Mesh, 0.7, mix(ink, surface, 0.45)),
            (Side::Outline, 1.4, ink),
        ];
        let styles = styles
            .iter()
            .filter(|(kind, ..)| self.look.has_mesh || *kind != Side::Mesh);
        for &(kind, width, color) in styles {
            for triangle in &self.triangles {
                for (i, _) in triangle
                    .sides
                    .iter()
                    .enumerate()
                    .filter(|(_, s)| **s == kind)
                {
                    let ends = [(i + 1) % 3, (i + 2) % 3].map(|i| corner(triangle, i));
                    canvas.hidden_line(ends, width, color, 3.0);
                }
            }
        }
        let end = |position: [f64; 3]| Corner {
            position: project(position),
            depth: factor * dot(position, front),
            value: 0.0,
        };
        if self.look.has_lines && self.parts.is_empty() {
            for level in scale.levels() {
                let color = match is_wireframe {
                    true => scale.color(level),
                    false => visible_on(scale.color(level)),
                };
                for triangle in &self.triangles {
                    if let Some([a, b]) = level_line(triangle, level) {
                        canvas.hidden_line([end(a), end(b)], 1.1, color, 3.0);
                    }
                }
            }
        }
        for line in &self.streamlines {
            for pair in line.windows(2) {
                let [(a, first), (b, second)] = [pair[0], pair[1]];
                let color = scale.color((first + second) / 2.0);
                // On the surface, lines are told from the values below them.
                let color = match is_wireframe {
                    true => color,
                    false => visible_on(color),
                };
                let width = if is_wireframe { 1.8 } else { 1.1 };
                canvas.hidden_line([end(a), end(b)], width, color, 3.0);
            }
        }
        self.draw_tips(&mut canvas, &scale, is_wireframe, end);
        self.draw_marks(&mut canvas, end);
        self.draw_arrows(&mut canvas, right, up, factor * self.arrow_length, end);
        if self.placement != Placement::Fitting {
            // The drawing may be larger than its frame, but not cover the rest.
            if self.parts.len() != 1 {
                canvas.rectangle([frame_high[0], 0.0], [width, height], surface);
            }
            if is_plane {
                canvas.rectangle([0.0, 0.0], [frame_low[0], height], surface);
                canvas.rectangle([0.0, 0.0], [width, frame_low[1]], surface);
                canvas.rectangle([0.0, frame_high[1]], [width, height], surface);
            }
        }
        if is_plane {
            // Only what is visible, if the drawing is larger than its frame.
            let limits = [0, 1].map(|i| {
                let axis = [horizontal, vertical][i];
                let [start, end] = [frame_low[i], frame_high[i]].map(|x| axis.value(x));
                let [low, high] = projection.limits[i];
                [low.max(start.min(end)), high.min(start.max(end))]
            });
            let [low, high] = [0, 1].map(|i| limits.map(|limits| limits[i]));
            if low[0] < high[0] && low[1] < high[1] {
                let names = (&self.axes, &self.style, self.look.has_grid);
                draw_axes(&mut canvas, [horizontal, vertical], low, high, names);
            }
        } else {
            self.draw_directions(
                &mut canvas,
                right,
                up,
                [MARGIN + 45.0, height - MARGIN - 45.0],
            );
        }
        let from = [width - MARGIN - SCALE_WIDTH + 30.0, frame_low[1]];
        if self.parts.is_empty() {
            draw_scale(&mut canvas, &scale, from, frame_high[1], range, &self.style);
        } else if self.has_legend {
            draw_parts(&mut canvas, &self.parts, from, &self.style);
        }
        for (position, text) in &self.labels {
            let at = Corner {
                position: project(*position),
                depth: factor * dot(*position, front),
                value: 0.0,
            };
            // Those of the outermost boundaries are on the edge of the frame.
            let is_inside =
                |i: usize| (frame_low[i] - 1.0..frame_high[i] + 1.0).contains(&at.position[i]);
            if (0..2).all(is_inside) {
                canvas.label(text, at, 9.0, 4.0, [ink, surface]);
            }
        }
        let extremes = match self.look.has_extremes && self.parts.is_empty() {
            true => self.extremes(),
            false => Vec::new(),
        };
        for (position, text) in extremes.iter().chain(&self.pins) {
            let at = Corner {
                position: project(*position),
                depth: factor * dot(*position, front),
                value: 0.0,
            };
            let is_inside =
                |i: usize| (frame_low[i] - 1.0..frame_high[i] + 1.0).contains(&at.position[i]);
            if (0..2).all(is_inside) {
                canvas.pin(text, at, 9.0, 4.0, [ink, surface]);
            }
        }
        let title = [MARGIN, MARGIN + TITLE * self.style.text / 2.0];
        let (kind, height) = ((ink, Face::Strong), TITLE * self.style.text);
        let text = match self.exaggeration {
            Some(factor) => format!("{}, deformation × {factor}", self.title),
            None => self.title.clone(),
        };
        canvas.write(&text, title, height, Align::Left, kind);
        canvas.finish()
    }

    /// The difference between the largest and the smallest value.
    pub fn width(&self) -> f64 {
        let [low, high] = limits(self.triangles.iter().flat_map(|t| t.values));
        high - low
    }

    /// The places with the largest and the smallest value.
    fn extremes(&self) -> Vec<([f64; 3], String)> {
        let corners = self.triangles.iter();
        let corners = corners.flat_map(|t| t.corners.into_iter().zip(t.values));
        let mut found: [Option<([f64; 3], f64)>; 2] = [None; 2];
        for (corner, value) in corners.filter(|(_, value)| value.is_finite()) {
            if found[0].is_none_or(|(_, known)| value > known) {
                found[0] = Some((corner, value));
            }
            if found[1].is_none_or(|(_, known)| value < known) {
                found[1] = Some((corner, value));
            }
        }
        let width = match found {
            [Some((_, high)), Some((_, low))] => high - low,
            _ => 0.0,
        };
        let names = ["max", "min"].into_iter().zip(found);
        names
            .filter_map(|(name, found)| {
                let (corner, value) = found?;
                Some((corner, format!("{name} {}", short_among(value, width))))
            })
            .collect()
    }

    /// Draws a grid with numbers behind a body, on the three sides of a box around it.
    fn draw_box(
        &self,
        canvas: &mut Canvas,
        front: [f64; 3],
        project: impl Fn([f64; 3]) -> [f64; 2],
    ) {
        /// Axes that appear shorter have no numbers.
        const SHORTEST: f64 = 40.0;
        let bounds = self.reach.unwrap_or_else(|| self.bounds());
        let size = bounds
            .iter()
            .fold(0.0, |a: f64, [low, high]| a.max(high - low));
        if size <= 0.0 {
            return;
        }
        // The sides that face the viewer from behind the body.
        let behind = [0, 1, 2].map(|i| bounds[i][usize::from(front[i] < 0.0)]);
        let before = [0, 1, 2].map(|i| bounds[i][usize::from(front[i] >= 0.0)]);
        let length = |axis: usize| {
            let [mut a, mut b] = [behind; 2];
            [a[axis], b[axis]] = bounds[axis];
            let [a, b] = [a, b].map(&project);
            (b[0] - a[0]).hypot(b[1] - a[1])
        };
        let marks = [0, 1, 2].map(|axis| {
            let count = ((length(axis) / 70.0) as usize).clamp(1, 8);
            ticks(bounds[axis][0], bounds[axis][1], count)
        });
        let color = mix(self.style.ink, self.style.surface, 0.78);
        for side in 0..3 {
            for along in (0..3).filter(|along| *along != side) {
                let across = 3 - side - along;
                let ends = bounds[across].iter().chain(&marks[across]);
                for &place in ends {
                    let [mut a, mut b] = [behind; 2];
                    (a[across], b[across]) = (place, place);
                    [a[along], b[along]] = bounds[along];
                    canvas.line([a, b].map(&project), 0.8, color);
                }
            }
        }
        let corners = box_corners(bounds).map(&project);
        let center = [0, 1].map(|i| corners.iter().map(|c| c[i]).sum::<f64>() / 8.0);
        for axis in (0..3).filter(|axis| length(*axis) >= SHORTEST) {
            // Numbers stand at an edge of the outline, below or on the left of the body.
            let [first, second] = [(axis + 1) % 3, (axis + 2) % 3];
            let edges = [first, second].map(|other| {
                let mut start = behind;
                start[other] = before[other];
                start
            });
            let middle = |mut edge: [f64; 3]| {
                edge[axis] = (bounds[axis][0] + bounds[axis][1]) / 2.0;
                project(edge)
            };
            let score = |edge: [f64; 3]| {
                let [x, y] = middle(edge);
                y - x
            };
            let edge = match score(edges[0]) >= score(edges[1]) {
                true => edges[0],
                false => edges[1],
            };
            let [x, y] = middle(edge);
            let away = [x - center[0], y - center[1]];
            // Only away from the edge, not along it.
            let [mut a, mut b] = [edge; 2];
            [a[axis], b[axis]] = bounds[axis];
            let [a, b] = [a, b].map(&project);
            let across = [b[1] - a[1], a[0] - b[0]];
            let sign = (across[0] * away[0] + across[1] * away[1]).signum();
            let size = across[0].hypot(across[1]).max(1e-9);
            let away = across.map(|x| sign * x / size);
            for (tick, label) in marks[axis].iter().zip(labels(&marks[axis])) {
                let mut at = edge;
                at[axis] = *tick;
                let [x, y] = project(at);
                let end = [x + 5.0 * away[0], y + 5.0 * away[1]];
                canvas.line([[x, y], end], 1.0, self.style.soft);
                let height = 0.9 * self.style.text;
                // Wide numbers need more distance to the sides than up and down.
                let half = text_width(&label, height, Face::Normal) / 2.0;
                let distance = 9.0 + half * away[0].abs() + 5.0 * away[1].abs();
                let place = [x + distance * away[0], y + distance * away[1]];
                canvas.text(&label, place, height, Align::Center, self.style.soft);
            }
        }
    }

    /// How bright the corners of a triangle are. Those that face the viewer have exactly
    /// the color of the scale.
    fn brightness(
        &self,
        triangle: &Triangle,
        normals: &[[f64; 3]; 3],
        light: [f64; 3],
        front: [f64; 3],
    ) -> [f64; 3] {
        // Which side is outside is not known, but only sides that face the viewer are seen.
        let side = dot(triangle.normal(), front).signum();
        // The normals of a flat triangle may point the other way than its own.
        normals.map(|normal| {
            let side = side * dot(triangle.normal(), normal).signum();
            0.7 + 0.3 * (side * dot(normal, light) / dot(front, light)).clamp(0.0, 1.0)
        })
    }

    /// Draws a tip in the middle of each streamline that shows its direction.
    fn draw_tips(
        &self,
        canvas: &mut Canvas,
        scale: &Scale,
        is_wireframe: bool,
        end: impl Fn([f64; 3]) -> Corner,
    ) {
        /// Shorter lines have no room for one.
        const SHORTEST: f64 = 25.0;
        const SIZE: f64 = 7.0;
        for line in &self.streamlines {
            let mut travelled = vec![0.0];
            for pair in line.windows(2) {
                let [a, b] = [end(pair[0].0), end(pair[1].0)].map(|end| end.position);
                let last = travelled[travelled.len() - 1];
                travelled.push(last + (b[0] - a[0]).hypot(b[1] - a[1]));
            }
            let length = travelled[travelled.len() - 1];
            if length.is_nan() || length < SHORTEST {
                continue;
            }
            let after = |part: f64| travelled.partition_point(|x| *x < part).min(line.len() - 1);
            let index = after(length / 2.0);
            let before = after(length / 2.0 - SIZE).min(index.saturating_sub(1));
            let (tip, value) = line[index];
            let (tip, start) = (end(tip), end(line[before].0));
            let [dx, dy] = [0, 1].map(|i| tip.position[i] - start.position[i]);
            let size = dx.hypot(dy);
            if size < 0.1 {
                continue;
            }
            let (cos, sin) = (SIZE * dx / size, SIZE * dy / size);
            let color = match is_wireframe {
                true => scale.color(value),
                false => visible_on(scale.color(value)),
            };
            for side in [-0.5, 0.5] {
                let [x, y] = tip.position;
                let position = [x - cos + side * sin, y - sin - side * cos];
                canvas.hidden_line([tip, Corner { position, ..tip }], 1.6, color, 3.0);
            }
        }
    }

    fn draw_arrows(
        &self,
        canvas: &mut Canvas,
        right: [f64; 3],
        up: [f64; 3],
        longest: f64,
        end: impl Fn([f64; 3]) -> Corner,
    ) {
        let largest = limits(self.arrows.iter().map(|a| dot(a.vector, a.vector).sqrt()))[1];
        let places: Vec<Corner> = self
            .arrows
            .iter()
            .map(|arrow| end(arrow.position))
            .collect();
        let grounds = canvas.colors(places.iter().map(|place| place.position));
        for ((arrow, place), ground) in self.arrows.iter().zip(places).zip(grounds) {
            if self.view != View::Plane && !canvas.is_visible(place, 3.0) {
                continue;
            }
            let [x, y] = place.position;
            let along = [dot(arrow.vector, right), -dot(arrow.vector, up)];
            let [dx, dy] = along.map(|part| part / largest * longest);
            let length = dx.hypot(dy);
            // Shorter arrows would be nothing but a head.
            if !length.is_finite() || length < 3.0 {
                continue;
            }
            let (start, tip) = ([x - dx / 2.0, y - dy / 2.0], [x + dx / 2.0, y + dy / 2.0]);
            let head = (0.35 * length).min(7.0);
            let (cos, sin) = (dx / length * head, dy / length * head);
            let color = visible_on(ground.unwrap_or(self.style.surface));
            canvas.line([start, tip], 1.4, color);
            for side in [-0.5, 0.5] {
                let end = [tip[0] - cos + side * sin, tip[1] - sin - side * cos];
                canvas.line([tip, end], 1.4, color);
            }
        }
    }

    /// Small axes that show how the scene is turned.
    fn draw_directions(
        &self,
        canvas: &mut Canvas,
        right: [f64; 3],
        up: [f64; 3],
        origin: [f64; 2],
    ) {
        for (axis, name) in self.axes.iter().enumerate() {
            let [dx, dy] = [right[axis], -up[axis]];
            let at = |length: f64| [origin[0] + length * dx, origin[1] + length * dy];
            let color = mix(AXES[axis], self.style.surface, 0.15);
            canvas.line([origin, at(30.0)], 2.2, color);
            let kind = (self.style.soft, Face::Strong);
            canvas.write(name, at(41.0), 9.5, Align::Center, kind);
        }
    }
}

/// The corners of a box between limits along each axis.
fn box_corners(bounds: [[f64; 2]; 3]) -> [[f64; 3]; 8] {
    std::array::from_fn(|corner| std::array::from_fn(|axis| bounds[axis][corner >> axis & 1]))
}

/// The line in a triangle along which the value is at a level.
fn level_line(triangle: &Triangle, level: f64) -> Option<[[f64; 3]; 2]> {
    let is_above = triangle.values.map(|value| value >= level);
    let mut ends = (0..3).filter_map(|i| {
        let j = (i + 1) % 3;
        if is_above[i] == is_above[j] {
            return None;
        }
        let [a, b] = [i, j].map(|i| triangle.values[i]);
        let part = (level - a) / (b - a);
        let [start, end] = [i, j].map(|i| triangle.corners[i]);
        Some([0, 1, 2].map(|k| start[k] + part * (end[k] - start[k])))
    });
    let line = [ends.next()?, ends.next()?];
    line.iter().flatten().all(|x| x.is_finite()).then_some(line)
}

/// Draws ticks and names below and to the left of a drawing.
fn draw_axes(
    canvas: &mut Canvas,
    [horizontal, vertical]: [Axis; 2],
    low: [f64; 2],
    high: [f64; 2],
    (names, style, has_grid): (&[String; 3], &Style, bool),
) {
    let soft = style.soft;
    let grid = mix(style.ink, style.surface, 0.6);
    const GAP: f64 = 8.0;
    let (bottom, left) = (vertical.pixel(low[1]) + GAP, horizontal.pixel(low[0]) - GAP);
    let (right, top) = (horizontal.pixel(high[0]), vertical.pixel(high[1]));
    // Labels need room, which small drawings lack.
    let count = |length: f64, room: f64| ((length / room) as usize).clamp(1, 8);
    let marks = several(low[0], high[0], count(right - left, 90.0));
    for (tick, label) in marks.iter().zip(labels(&marks)) {
        let x = horizontal.pixel(*tick);
        if has_grid {
            canvas.line([[x, bottom - GAP], [x, top]], 0.7, grid);
        }
        canvas.line([[x, bottom], [x, bottom + 5.0]], 1.0, soft);
        canvas.text(&label, [x, bottom + 15.0], style.text, Align::Center, soft);
    }
    let marks = several(low[1], high[1], count(bottom - top, 45.0));
    for (tick, label) in marks.iter().zip(labels(&marks)) {
        let y = vertical.pixel(*tick);
        if has_grid {
            canvas.line([[left + GAP, y], [right, y]], 0.7, grid);
        }
        canvas.line([[left - 5.0, y], [left, y]], 1.0, soft);
        canvas.text(&label, [left - 10.0, y], style.text, Align::Right, soft);
    }
    let middle = (left + right) / 2.0;
    canvas.text(
        &names[0],
        [middle, bottom + 34.0],
        style.text,
        Align::Center,
        soft,
    );
    canvas.text(
        &names[1],
        [left - 5.0, top - 16.0],
        style.text,
        Align::Center,
        soft,
    );
}

/// Draws the colors with their values and the limits that occur.
fn draw_scale(
    canvas: &mut Canvas,
    scale: &Scale,
    from: [f64; 2],
    bottom: f64,
    range: [f64; 2],
    style: &Style,
) {
    const WIDTH: f64 = 16.0;
    let [left, top] = from;
    let (top, bottom) = (top + 24.0, bottom - 24.0);
    let height = bottom - top;
    let steps = height.max(1.0) as usize;
    for step in 0..steps {
        let position = 1.0 - (step as f64 + 0.5) / steps as f64;
        let y = top + step as f64;
        canvas.rectangle([left, y], [left + WIDTH, y + 1.0], scale.color_at(position));
    }
    let marks = scale.marks(((height / 60.0) as usize).clamp(2, 8));
    // Only equal distances between round numbers need the same number of digits.
    let is_even = scale.coloring.bands.is_none() && !scale.coloring.is_logarithmic;
    let names = match is_even {
        true => labels(&marks),
        false => {
            let short = |mark: &f64| short_among(*mark, scale.high - scale.low);
            marks.iter().map(short).collect()
        }
    };
    for (tick, label) in marks.iter().zip(names) {
        let y = bottom - height * scale.position(*tick);
        canvas.line(
            [[left + WIDTH, y], [left + WIDTH + 5.0, y]],
            1.0,
            style.soft,
        );
        canvas.text(
            &label,
            [left + WIDTH + 10.0, y],
            style.text,
            Align::Left,
            style.soft,
        );
    }
    for (name, value, y) in [
        ("max", range[1], top - 14.0),
        ("min", range[0], bottom + 14.0),
    ] {
        let text = format!("{name} {}", short_among(value, range[1] - range[0]));
        canvas.text(&text, [left, y], style.text, Align::Left, style.ink);
    }
}

/// Names the parts next to their colors.
fn draw_parts(canvas: &mut Canvas, parts: &[String], [left, top]: [f64; 2], style: &Style) {
    // A single part needs no name, and more parts than colors cannot be told apart.
    if parts.len() == 1 {
        return;
    }
    let others = parts.len().saturating_sub(PARTS.len());
    let mut names: Vec<String> = parts.iter().take(PARTS.len()).cloned().collect();
    if others > 0 {
        names.push(format!("{others} others"));
    }
    for (index, name) in names.iter().enumerate() {
        let y = top + 24.0 * index as f64;
        canvas.rectangle(
            [left, y - 7.0],
            [left + 14.0, y + 7.0],
            part_color(index, style),
        );
        let shown: String = name.chars().take(14).collect();
        canvas.text(&shown, [left + 22.0, y], style.text, Align::Left, style.ink);
    }
}

/// A light color for each of the first parts, and gray for all others.
pub fn part_color(index: usize, style: &Style) -> Color {
    PARTS
        .get(index)
        .map_or(mix(style.ink, style.surface, 0.8), |&color| {
            mix(color, style.surface, 0.45)
        })
}

/// A number with four digits.
pub fn short(value: f64) -> String {
    short_among(value, value)
}

/// A number with at least four digits, and as many as it takes to tell it from others if
/// all of them are in a range with some width.
pub fn short_among(value: f64, width: f64) -> String {
    /// More digits are only rounding errors.
    const MOST: f64 = 9.0;
    let (size, width) = (value.abs(), width.abs());
    if size <= 1e-9 * width || size == 0.0 {
        return "0".to_owned();
    }
    let power = size.log10().floor();
    let distance = if width > 0.0 {
        power - width.log10().floor()
    } else {
        0.0
    };
    let digits = (distance + 3.0).clamp(4.0, MOST);
    if (1e-3..1e5).contains(&size) {
        let decimals = (digits - 1.0 - power).max(0.0) as usize;
        format!("{value:.decimals$}")
    } else {
        let decimals = digits as usize - 1;
        format!("{value:.decimals$e}")
    }
}

/// A quantity in a plot of curves.
#[derive(Clone, Debug)]
pub struct Series {
    pub name: String,
    /// Connected points in order.
    pub parts: Vec<Vec<[f64; 2]>>,
}

/// Curves of up to [`Curves::LARGEST_COUNT`] quantities over one coordinate.
#[derive(Clone, Debug)]
pub struct Curves {
    pub title: String,
    pub series: Vec<Series>,
    pub axis: String,
    /// Limits of the values. Those that are missing follow from the values.
    pub range: [Option<f64>; 2],
    /// Whether equal distances stand for equal ratios of the values.
    pub is_logarithmic: bool,
    pub size: [usize; 2],
    /// Pixels per unit of the sizes of text and margins, for screens with small pixels.
    pub scale: f64,
    pub style: Style,
}

/// Where the parts of a plot of curves are.
struct Layout {
    /// The top left and the bottom right corner of the room for the curves.
    frame: [[f64; 2]; 2],
    axes: [Axis; 2],
    /// Limits of the coordinate.
    across: [f64; 2],
    /// Positions on the vertical axis with their names.
    marks: Vec<(f64, String)>,
}

impl Curves {
    /// As many as there are colors that can be told apart.
    pub const LARGEST_COUNT: usize = PARTS.len();

    /// The value as it counts on the vertical axis.
    fn height(&self, value: f64) -> f64 {
        match self.is_logarithmic {
            true if value > 0.0 => value.log10(),
            true => f64::NAN,
            false => value,
        }
    }

    /// Whether the names of the curves stand at their ends.
    fn is_named(&self) -> bool {
        /// More names would be in each other's way.
        const LARGEST_NAMED: usize = 4;
        (2..=LARGEST_NAMED).contains(&self.series.len())
    }

    /// Finds out where everything is in the picture.
    fn layout(&self) -> Layout {
        let text = self.style.text;
        let [width, height] = self.size.map(|size| size as f64 / self.scale);
        let map = |value: f64| self.height(value);
        let points = || self.series.iter().flat_map(|s| s.parts.iter().flatten());
        let across = limits(points().map(|p| p[0]));
        let found = limits(points().map(|p| map(p[1])));
        let chosen = self.range.map(|limit| limit.map(map));
        let [low, high] = match chosen {
            [Some(low), Some(high)] => [low, high],
            // The other limit is that of the values.
            [Some(low), None] => [low, found[1].max(low)],
            [None, Some(high)] => [found[0].min(high), high],
            [None, None] => found,
        };
        let [low, high] = if self.is_logarithmic {
            // Whole powers of ten.
            let (low, high) = (low.floor(), high.ceil());
            [low, high.max(low + 1.0)]
        } else {
            let scale = Scale::covering(low, high);
            if scale.is_signed && self.series.len() == 1 || low == high {
                [scale.low, scale.high]
            } else {
                let space = 0.04 * (high - low);
                [low - space, high + space]
            }
        };
        let (marks, names) = if self.is_logarithmic {
            let step = ((high - low) / 8.0).ceil().max(1.0);
            let marks = (0..=((high - low) / step) as usize).map(|i| low + i as f64 * step);
            let marks: Vec<f64> = marks.collect();
            let names = marks.iter().map(|mark| format!("1e{mark}")).collect();
            (marks, names)
        } else {
            let marks = ticks(low, high, 6);
            let names: Vec<String> = labels(&marks);
            (marks, names)
        };
        let widest = |names: &mut dyn Iterator<Item = &String>| {
            names
                .map(|name| text_width(name, text, Face::Normal))
                .fold(0.0, f64::max)
        };
        // Usual numbers have the same room, so that plots that follow each other do not move.
        let usual = text_width("000000", text, Face::Normal);
        let from = MARGIN + widest(&mut names.iter()).max(usual) + 12.0;
        let has_legend = self.series.len() > 1;
        let room = if self.is_named() {
            widest(&mut self.series.iter().map(|s| &s.name)) + 12.0
        } else {
            0.0
        };
        let to = width - 2.0 * MARGIN - room;
        let horizontal = Axis {
            start: across[0],
            origin: from,
            factor: (to - from) / (across[1] - across[0]).max(1e-300),
        };
        let top = MARGIN + 40.0 + if has_legend { 24.0 } else { 0.0 };
        let bottom = height - MARGIN - 40.0;
        let vertical = Axis {
            start: low,
            origin: bottom,
            factor: (top - bottom) / (high - low),
        };
        Layout {
            frame: [[from, top], [to, bottom]],
            axes: [horizontal, vertical],
            across,
            marks: marks.into_iter().zip(names).collect(),
        }
    }

    /// The point of a curve that is closest to a place in the picture: the number of the
    /// curve, the point and its place.
    pub fn point_at(&self, [x, y]: [f64; 2]) -> Option<(usize, [f64; 2], [f64; 2])> {
        let Layout {
            frame: [low, high],
            axes: [horizontal, vertical],
            ..
        } = self.layout();
        let is_inside = |[x, y]: [f64; 2], reach: f64| {
            (low[0] - reach..=high[0] + reach).contains(&x)
                && (low[1] - reach..=high[1] + reach).contains(&y)
        };
        if !is_inside([x, y], 10.0) {
            return None;
        }
        let points = self.series.iter().take(Self::LARGEST_COUNT).enumerate();
        let points = points.flat_map(|(index, series)| {
            let points = series.parts.iter().flatten();
            points.map(move |point| (index, *point))
        });
        let places = points.map(|(index, point)| {
            let height = vertical.pixel(self.height(point[1]));
            (index, point, [horizontal.pixel(point[0]), height])
        });
        let distance = |place: [f64; 2]| (place[0] - x).hypot(place[1] - y);
        places
            .filter(|(.., place)| is_inside(*place, 1.0))
            .min_by(|a, b| distance(a.2).total_cmp(&distance(b.2)))
    }

    pub fn draw(&self) -> Image {
        let Style {
            surface,
            ink,
            soft,
            grid,
            text,
        } = self.style;
        let mut canvas = Canvas::new(self.size, self.scale, SAMPLING, vec![surface], surface);
        let Layout {
            frame: [[from, top], [to, bottom]],
            axes: [horizontal, vertical],
            across: [left, right],
            marks,
        } = self.layout();
        let has_legend = self.series.len() > 1;
        let is_named = self.is_named();
        for (tick, name) in &marks {
            let y = vertical.pixel(*tick);
            canvas.line([[from, y], [to, y]], 1.0, grid);
            canvas.text(name, [from - 10.0, y], text, Align::Right, soft);
        }
        let marks = ticks(left, right, 8);
        for (tick, name) in marks.iter().zip(labels(&marks)) {
            let x = horizontal.pixel(*tick);
            canvas.line([[x, bottom], [x, bottom + 5.0]], 1.0, soft);
            canvas.text(&name, [x, bottom + 15.0], text, Align::Center, soft);
        }
        let mut ends = Vec::new();
        for (series, color) in self.series.iter().zip(PARTS) {
            let mut last = None;
            for part in &series.parts {
                for pair in part.windows(2) {
                    let ends = [pair[0], pair[1]];
                    let ends =
                        ends.map(|[x, y]| [horizontal.pixel(x), vertical.pixel(self.height(y))]);
                    if !ends.iter().flatten().all(|value| value.is_finite()) {
                        continue;
                    }
                    if let Some(line) = between(ends, top, bottom) {
                        canvas.line(line, 2.0, color);
                        last = Some(line[1][1]);
                    }
                }
            }
            ends.push((last, &series.name));
        }
        if is_named {
            draw_names(&mut canvas, &ends, to + 10.0, [top, bottom], (soft, text));
        }
        let middle = (from + to) / 2.0;
        canvas.text(
            &self.axis,
            [middle, bottom + 34.0],
            text,
            Align::Center,
            soft,
        );
        let title = [MARGIN, MARGIN + TITLE * self.style.text / 2.0];
        let (kind, height) = ((ink, Face::Strong), TITLE * self.style.text);
        canvas.write(&self.title, title, height, Align::Left, kind);
        if has_legend {
            let y = MARGIN + 38.0;
            let mut x = MARGIN;
            for (series, color) in self.series.iter().zip(PARTS) {
                canvas.line([[x, y], [x + 18.0, y]], 3.0, color);
                canvas.text(&series.name, [x + 26.0, y], text, Align::Left, ink);
                x += 26.0 + text_width(&series.name, text, Face::Normal) + 24.0;
            }
        }
        canvas.finish()
    }
}

/// The part of a line between two heights.
fn between(line: [[f64; 2]; 2], top: f64, bottom: f64) -> Option<[[f64; 2]; 2]> {
    let [a, b] = line;
    let at = |y: f64| [a[0] + (b[0] - a[0]) * (y - a[1]) / (b[1] - a[1]), y];
    let bound = |p: [f64; 2]| {
        if p[1] < top {
            at(top)
        } else if p[1] > bottom {
            at(bottom)
        } else {
            p
        }
    };
    let is_outside = a[1].max(b[1]) < top || a[1].min(b[1]) > bottom;
    (!is_outside).then(|| [bound(a), bound(b)])
}

/// Writes the names of curves next to their ends without overlaps.
fn draw_names(
    canvas: &mut Canvas,
    ends: &[(Option<f64>, &String)],
    left: f64,
    [top, bottom]: [f64; 2],
    (color, height): (Color, f64),
) {
    const DISTANCE: f64 = 16.0;
    let mut names: Vec<(f64, &String)> = ends
        .iter()
        .filter_map(|&(y, name)| Some((y?, name)))
        .collect();
    names.sort_by(|a, b| a.0.total_cmp(&b.0));
    let mut lowest = top;
    for (y, _) in &mut names {
        *y = y.max(lowest);
        lowest = *y + DISTANCE;
    }
    // Those that went too far down push the others up again.
    let mut highest = bottom;
    for (y, _) in names.iter_mut().rev() {
        *y = y.min(highest);
        highest = *y - DISTANCE;
    }
    for (y, name) in names {
        canvas.text(name, [left, y], height, Align::Left, color);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Two squares above each other, seen from above and from below.
    #[test]
    fn closer_surfaces_hide_others() {
        let square = |height: f64, value: f64| {
            let corner = |x: f64, y: f64| [x, y, height];
            let (a, b) = (corner(0.0, 0.0), corner(1.0, 0.0));
            let (c, d) = (corner(1.0, 1.0), corner(0.0, 1.0));
            [[a, b, c], [a, c, d]].map(|corners| Triangle {
                corners,
                values: [value; 3],
                sides: [Side::Hidden; 3],
                tag: 0,
                part: 0,
            })
        };
        let mut scene = Scene {
            title: String::new(),
            triangles: [square(0.0, 0.0), square(1.0, 1.0)].concat(),
            arrows: Vec::new(),
            arrow_length: 0.0,
            axes: ["x", "y", "z"].map(str::to_owned),
            view: View::Plane,
            placement: Placement::Fitting,
            parts: Vec::new(),
            has_legend: true,
            marked: Vec::new(),
            marked_parts: Vec::new(),
            inner: Vec::new(),
            labels: Vec::new(),
            size: [400, 300],
            scale: 1.0,
            sampling: SAMPLING,
            ..Scene::default()
        };
        let scale = Scale::covering(0.0, 1.0);
        for (above, value) in [(90.0, 1.0), (-90.0, 0.0)] {
            let around = 0.0;
            scene.view = View::Angles { around, above };
            let image = scene.draw();
            // The drawing is next to the scale, below the title.
            let center = image.pixels[170 * 400 + 135];
            assert_eq!(center, scale.color(value));
        }
        // Without enough room, there is less to see.
        scene.size = [5, 300];
        assert_eq!(scene.draw().pixels.len(), 1500);
    }

    /// Three strips, with a small angle between the first two and a right one at the end.
    #[test]
    fn surfaces_without_edges_are_round() {
        let (sin, cos) = 0.4_f64.sin_cos();
        let low = [[-1.0, 0.0], [0.0, 0.0], [cos, sin], [cos - sin, sin + cos]];
        let strip = |i: usize| {
            let [a, b] = [low[i], low[i + 1]];
            let corners = [[a[0], 0.0, a[1]], [b[0], 0.0, b[1]], [b[0], 1.0, b[1]]];
            Triangle {
                corners,
                values: [0.0; 3],
                sides: [Side::Hidden; 3],
                tag: 0,
                part: 0,
            }
        };
        let normals = Normals::default();
        let normals = normals.of(&[strip(0), strip(1), strip(2)]);
        let angle = |normal: [f64; 3]| (-normal[0]).atan2(normal[2]);
        assert!(angle(normals[0][0]).abs() < 1e-9);
        assert!((angle(normals[0][1]) - 0.2).abs() < 1e-9);
        assert_eq!(normals[0][1], normals[1][0]);
        assert!((angle(normals[1][1]) - 0.4).abs() < 1e-9);
    }

    #[test]
    fn numbers_have_enough_digits() {
        let texts = [
            (349.943, 0.4),
            (0.5, 1.0),
            (1e-17, 1.0),
            (1.234567e8, 1e4),
            (0.0, 0.0),
            (1.0, 1e-30),
        ];
        let texts = texts.map(|(value, width)| short_among(value, width));
        let expected = ["349.943", "0.5000", "0", "1.234567e8", "0", "1.00000000"];
        assert_eq!(texts, expected);
    }

    /// A square with the value of its first coordinate.
    fn slope() -> Scene {
        let corners = [
            [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0]],
            [[0.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 1.0, 0.0]],
        ];
        let triangles = corners.map(|corners| Triangle {
            corners,
            values: corners.map(|corner| corner[0]),
            sides: [Side::Mesh; 3],
            tag: 0,
            part: 0,
        });
        Scene {
            triangles: triangles.to_vec(),
            axes: ["x", "y", "z"].map(str::to_owned),
            size: [400, 300],
            ..Scene::default()
        }
    }

    #[test]
    fn values_are_found_and_connected() {
        let scene = slope();
        let place = scene.pixels()([0.3, 0.6, 0.0]);
        let (triangle, parts) = scene.triangle_at(place).unwrap();
        assert_eq!(triangle, 1);
        let values = scene.triangles[triangle].values;
        let value: f64 = values.iter().zip(parts).map(|(v, part)| v * part).sum();
        assert!((value - 0.3).abs() < 1e-12);
        assert!(scene.triangle_at([1.0, 1.0]).is_none());

        let [start, end] = level_line(&scene.triangles[0], 0.25).unwrap();
        assert!([start, end].iter().all(|end| (end[0] - 0.25).abs() < 1e-12));
        assert!((start[1] - end[1]).abs() > 0.2);
        assert!(level_line(&scene.triangles[0], 2.0).is_none());

        let extremes = scene.extremes();
        assert_eq!([extremes[0].0[0], extremes[1].0[0]], [1.0, 0.0]);
        assert_eq!([&extremes[0].1, &extremes[1].1], ["max 1.000", "min 0"]);
    }

    /// Whatever is asked for, there is a picture.
    #[test]
    fn unusual_scenes_are_drawn() {
        let mut scenes = vec![Scene::default(), slope(), slope(), slope()];
        scenes[2].triangles[0].values = [f64::NAN; 3];
        for triangle in &mut scenes[3].triangles {
            triangle.values = [7.0; 3];
        }
        let look = Look {
            has_mesh: true,
            has_lines: true,
            has_grid: true,
            has_extremes: true,
            ..Look::default()
        };
        let angles = |around, above| View::Angles { around, above };
        for scene in &mut scenes {
            for view in [View::Plane, angles(-35.0, 25.0), angles(0.0, 90.0)] {
                scene.view = view;
                for is_logarithmic in [false, true] {
                    for range in [[None; 2], [Some(9.0), None], [Some(0.2), Some(0.4)]] {
                        let coloring = Coloring {
                            bands: Some(5),
                            is_logarithmic,
                            ..Coloring::default()
                        };
                        scene.look = Look {
                            range,
                            coloring,
                            ..look
                        };
                        for size in [[5, 5], [150, 90], [300, 200]] {
                            scene.size = size;
                            assert_eq!(scene.draw().pixels.len(), size[0] * size[1]);
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn points_of_curves_are_found() {
        let line = |factor: f64| Series {
            name: factor.to_string(),
            parts: vec![vec![
                [0.0, 1.0],
                [1.0, 1.0 + factor],
                [2.0, 1.0 + 9.0 * factor],
            ]],
        };
        let mut curves = Curves {
            title: String::new(),
            series: vec![line(1.0), line(11.0)],
            axis: "x".to_owned(),
            range: [None; 2],
            is_logarithmic: false,
            size: [400, 300],
            scale: 1.0,
            style: Style::default(),
        };
        for is_logarithmic in [false, true] {
            curves.is_logarithmic = is_logarithmic;
            let Layout { axes, .. } = curves.layout();
            let place = [
                axes[0].pixel(1.0) + 2.0,
                axes[1].pixel(curves.height(12.0)) - 3.0,
            ];
            let (index, point, _) = curves.point_at(place).unwrap();
            assert_eq!((index, point), (1, [1.0, 12.0]));
        }
        assert!(curves.point_at([1.0, 1.0]).is_none());
        // What is beyond the limits is not visible.
        curves.range = [None, Some(2.5)];
        let Layout { axes, .. } = curves.layout();
        let found = curves.point_at([axes[0].pixel(1.0), axes[1].pixel(0.35)]);
        assert_eq!(found.unwrap().0, 0);
    }
}
