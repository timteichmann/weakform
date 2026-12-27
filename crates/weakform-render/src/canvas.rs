//! Drawing with smooth edges.

use std::sync::{Mutex, PoisonError};

use weakform_kernels::{map, thread_count};

use crate::Image;
use crate::color::{self, Color};
use crate::text::{Face, stencil, text_width};

/// A corner of a triangle on the canvas.
#[derive(Clone, Copy, Debug, Default)]
pub struct Corner {
    /// Position in pixels from the top left.
    pub position: [f64; 2],
    /// Larger values are closer to the viewer.
    pub depth: f64,
    /// Which color of the palette to use. Those between two entries belong to the nearest.
    pub value: f64,
}

/// Something that is drawn, with positions in samples.
enum Shape {
    Triangle {
        corners: [Corner; 3],
        /// Darkens the color at each corner.
        shades: [f64; 3],
    },
    Line {
        ends: [Corner; 2],
        radius: f64,
        color: Color,
        /// Surfaces that are closer by more than this hide the line.
        tolerance: Option<f64>,
    },
    Rectangle {
        low: [f64; 2],
        high: [f64; 2],
        color: Color,
    },
    /// Part of a veil over surfaces that are closer than it by more than a tolerance.
    Veil {
        corners: [Corner; 3],
        tolerance: f64,
        kind: Veiling,
    },
}

impl Shape {
    /// The first and last row it could touch.
    fn rows(&self) -> [f64; 2] {
        let limits = |rows: &[f64], margin: f64| {
            let low = rows.iter().copied().fold(f64::INFINITY, f64::min);
            let high = rows.iter().copied().fold(f64::NEG_INFINITY, f64::max);
            [low - margin, high + margin]
        };
        match self {
            Shape::Triangle { corners, .. } | Shape::Veil { corners, .. } => {
                limits(&corners.map(|c| c.position[1]), 0.0)
            }
            Shape::Line { ends, radius, .. } => limits(&ends.map(|e| e.position[1]), *radius),
            Shape::Rectangle { low, high, .. } => [low[1], high[1]],
        }
    }
}

/// What a layer over surfaces does. It only counts where no layer did anything before.
#[derive(Clone, Copy, Debug)]
enum Veiling {
    /// Keeps places free where nothing is closer than the layer.
    Free,
    /// Mixes a color in with its share.
    Tint(Color, f64),
    Stripes {
        color: Color,
        share: f64,
        /// The distance between stripes along a row, and how much of it they cover.
        size: [f64; 2],
        /// Whether they are also where something is closer.
        is_through: bool,
    },
}

/// Some rows of samples.
struct Band {
    first: usize,
    width: usize,
    samples: Vec<Color>,
    depths: Vec<f32>,
    /// Samples that a veil already covers or must not cover, if there is one.
    veiled: Vec<bool>,
}

/// A picture on which shapes are drawn. They cover what was there before.
pub struct Canvas {
    width: usize,
    height: usize,
    /// Samples per pixel in each direction.
    sampling: usize,
    /// Samples per unit of the positions of shapes.
    factor: f64,
    /// Colors that the values of triangles stand for.
    palette: Vec<Color>,
    /// Shapes that have not been drawn yet.
    shapes: Vec<Shape>,
    /// Texts, which are above everything else and need no samples.
    texts: Vec<Text>,
    /// Number of rows of samples in each band but the last.
    rows: usize,
    bands: Vec<Mutex<Band>>,
}

/// A text that begins at a position in units.
struct Text {
    content: String,
    position: [f64; 2],
    height: f64,
    color: Color,
    face: Face,
    /// The color of a plate behind it, which hides a part of what is below.
    plate: Option<Color>,
}

/// Where text is relative to its position.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Align {
    Left,
    Center,
    Right,
}

impl Text {
    fn draw(&self, image: &mut Image, scale: f64) {
        let height = self.height * scale;
        let [mut left, middle] = self.position.map(|x| x * scale);
        if let Some(plate) = self.plate {
            const OPACITY: f64 = 0.86;
            let width = text_width(&self.content, height, self.face);
            // As a rectangle with round ends
            let [margin, radius] = [0.55 * height, 0.95 * height];
            let half = [(width / 2.0 + margin - radius).max(0.0), 0.0];
            let center = [left + width / 2.0, middle.round()];
            let reach = [half[0] + radius + 1.0, radius + 1.0];
            image.blend(center, reach, plate, |x, y| {
                let away = [(x - center[0]).abs() - half[0], (y - center[1]).abs()];
                let distance = away[0].max(0.0).hypot(away[1]) - radius;
                OPACITY * (0.5 - distance).clamp(0.0, 1.0)
            });
        }
        for character in self.content.chars() {
            let fraction = ((left - left.floor()) * 4.0).floor() / 4.0;
            let stencil = stencil(character, height, fraction, self.face);
            let first = [
                left.floor() as i64 + stencil.left,
                middle.round() as i64 + stencil.top,
            ];
            for (row, line) in stencil.cover.chunks_exact(stencil.width).enumerate() {
                for (column, &cover) in line.iter().enumerate().filter(|(_, cover)| **cover > 0) {
                    let (x, y) = (first[0] + column as i64, first[1] + row as i64);
                    if (0..image.width as i64).contains(&x) && (0..image.height as i64).contains(&y)
                    {
                        let pixel = &mut image.pixels[y as usize * image.width + x as usize];
                        *pixel = color::mix(*pixel, self.color, f64::from(cover) / 255.0);
                    }
                }
            }
            left += text_width(character.encode_utf8(&mut [0; 4]), height, self.face);
        }
    }
}

impl Image {
    /// Mixes a color into the pixels around a center, as much as a function of the
    /// position says.
    fn blend(
        &mut self,
        center: [f64; 2],
        reach: [f64; 2],
        color: Color,
        cover: impl Fn(f64, f64) -> f64,
    ) {
        let range = |i: usize, size: usize| {
            let low = (center[i] - reach[i]).floor().max(0.0) as usize;
            low..((center[i] + reach[i]).ceil().max(0.0) as usize).min(size)
        };
        for row in range(1, self.height) {
            for column in range(0, self.width) {
                let part = cover(column as f64 + 0.5, row as f64 + 0.5);
                let pixel = &mut self.pixels[row * self.width + column];
                *pixel = color::mix(*pixel, color, part);
            }
        }
    }
}

/// The samples whose centers lie between two positions.
fn covered(low: f64, high: f64, first: usize, end: usize) -> std::ops::Range<usize> {
    // Conversions of numbers that are too large or not finite end at the limits.
    let start = ((low - 0.5).ceil().max(0.0) as usize).max(first);
    let stop = ((high - 0.5).floor() + 1.0).max(0.0) as usize;
    // Something beyond the end covers nothing.
    let start = start.min(end);
    start..stop.min(end).max(start)
}

impl Band {
    fn draw(&mut self, shape: &Shape, palette: &[Color]) {
        let [top, bottom] = shape.rows();
        let end = self.first + self.samples.len() / self.width;
        for row in covered(top, bottom, self.first, end) {
            let y = row as f64 + 0.5;
            match shape {
                Shape::Triangle { corners, shades } => self.fill(row, y, corners, shades, palette),
                Shape::Line {
                    ends,
                    radius,
                    color,
                    tolerance,
                } => self.stroke(row, y, (ends, *radius), *color, *tolerance),
                Shape::Rectangle { low, high, color } => {
                    let columns = covered(low[0], high[0], 0, self.width);
                    let start = (row - self.first) * self.width;
                    self.samples[start + columns.start..start + columns.end].fill(*color);
                }
                Shape::Veil {
                    corners,
                    tolerance,
                    kind,
                } => self.veil(row, y, corners, *tolerance, *kind),
            }
        }
    }

    /// The samples of a row that a triangle covers. The part of each corner at a position is
    /// `start + slope * x`.
    fn span(&self, y: f64, corners: &[Corner; 3]) -> Option<(Parts, std::ops::Range<usize>)> {
        let [a, b, c] = corners.map(|corner| corner.position);
        let area = (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0]);
        if area == 0.0 || !area.is_finite() {
            return None;
        }
        let part = |p: [f64; 2], q: [f64; 2]| {
            let slope = (p[1] - q[1]) / area;
            ((p[0] * (q[1] - y) - (p[1] - y) * q[0]) / area, slope)
        };
        let parts = [part(b, c), part(c, a), part(a, b)];
        let (mut low, mut high) = (0.0_f64, self.width as f64);
        for (start, slope) in parts {
            // Samples on a common side belong to both triangles, which is harmless.
            let limit = -(start + 1e-9) / slope;
            if slope > 0.0 {
                low = low.max(limit);
            } else if slope < 0.0 {
                high = high.min(limit);
            } else if start < -1e-9 {
                return None;
            }
        }
        Some((parts, covered(low, high, 0, self.width)))
    }

    fn veil(&mut self, row: usize, y: f64, corners: &[Corner; 3], tolerance: f64, kind: Veiling) {
        let Some((parts, columns)) = self.span(y, corners) else {
            return;
        };
        self.veiled.resize(self.samples.len(), false);
        let start = (row - self.first) * self.width;
        for index in columns.clone().map(|column| start + column) {
            let x = (index - start) as f64 + 0.5;
            let depth: f64 = corners
                .iter()
                .zip(parts)
                .map(|(corner, (start, slope))| corner.depth * (start + slope * x))
                .sum();
            let is_visible = (depth + tolerance) as f32 >= self.depths[index];
            if self.veiled[index] {
                continue;
            }
            let (color, share) = match kind {
                Veiling::Free if is_visible => {
                    self.veiled[index] = true;
                    continue;
                }
                Veiling::Tint(color, share) => (color, share),
                Veiling::Stripes {
                    color,
                    share,
                    size: [distance, width],
                    is_through,
                } if is_visible || is_through => {
                    let is_between = (x + y).rem_euclid(distance) >= width;
                    (color, if is_between { 0.0 } else { share })
                }
                _ => continue,
            };
            self.veiled[index] = true;
            if share > 0.0 {
                self.samples[index] = color::mix(self.samples[index], color, share);
            }
        }
    }

    fn fill(
        &mut self,
        row: usize,
        y: f64,
        corners: &[Corner; 3],
        shades: &[f64; 3],
        palette: &[Color],
    ) {
        let Some((parts, columns)) = self.span(y, corners) else {
            return;
        };
        let sum = |get: fn(&Corner) -> f64| {
            let terms = corners.iter().zip(parts);
            terms.fold((0.0, 0.0), |(start, slope), (corner, part)| {
                (start + get(corner) * part.0, slope + get(corner) * part.1)
            })
        };
        let (depth, depth_slope) = sum(|corner| corner.depth);
        let (value, value_slope) = sum(|corner| corner.value);
        let shade = shades.iter().zip(parts);
        let (shade, shade_slope) = shade.fold((0.0, 0.0), |(start, slope), (shade, part)| {
            (start + shade * part.0, slope + shade * part.1)
        });
        let last = palette.len() - 1;
        let start = (row - self.first) * self.width;
        for column in columns {
            let x = column as f64 + 0.5;
            let depth = (depth + depth_slope * x) as f32;
            let index = start + column;
            if depth > self.depths[index] {
                self.depths[index] = depth;
                let entry = (value + value_slope * x + 0.5) as usize;
                self.samples[index] =
                    color::mix([0; 3], palette[entry.min(last)], shade + shade_slope * x);
            }
        }
    }

    fn stroke(
        &mut self,
        row: usize,
        y: f64,
        (ends, radius): (&[Corner; 2], f64),
        color: Color,
        tolerance: Option<f64>,
    ) {
        let [a, b] = ends.map(|end| end.position);
        let along = [b[0] - a[0], b[1] - a[1]];
        let square = along[0] * along[0] + along[1] * along[1];
        if !square.is_finite() {
            return;
        }
        let (mut low, mut high) = (a[0].min(b[0]) - radius, a[0].max(b[0]) + radius);
        if along[1].abs() > 1e-9 * square.sqrt() {
            // Where the endless line crosses the row, and how far its edges are from there.
            let middle = a[0] + (y - a[1]) * along[0] / along[1];
            let reach = radius * square.sqrt() / along[1].abs();
            (low, high) = (low.max(middle - reach), high.min(middle + reach));
        }
        let start = (row - self.first) * self.width;
        for column in covered(low, high, 0, self.width) {
            let offset = [column as f64 + 0.5 - a[0], y - a[1]];
            let fraction = if square > 0.0 {
                ((offset[0] * along[0] + offset[1] * along[1]) / square).clamp(0.0, 1.0)
            } else {
                0.0
            };
            let away = [0, 1].map(|i| offset[i] - fraction * along[i]);
            if away[0] * away[0] + away[1] * away[1] > radius * radius {
                continue;
            }
            let depth = ends[0].depth + fraction * (ends[1].depth - ends[0].depth);
            let index = start + column;
            let is_hidden = tolerance
                .is_some_and(|tolerance| ((depth + tolerance) as f32) < self.depths[index]);
            if !is_hidden {
                self.samples[index] = color;
            }
        }
    }
}

/// The parts of the corners along a row, each as its start and slope.
type Parts = [(f64, f64); 3];

impl Canvas {
    /// An empty picture with a size in pixels, of which `scale` are as long as one unit of
    /// the positions of shapes. More `sampling` makes edges smoother.
    pub fn new(
        [width, height]: [usize; 2],
        scale: f64,
        sampling: usize,
        palette: Vec<Color>,
        surface: Color,
    ) -> Self {
        assert!(!palette.is_empty() && sampling > 0);
        let (columns, all_rows) = (width * sampling, height * sampling);
        // Bands consist of whole pixels.
        let rows = sampling * height.div_ceil(4 * thread_count()).max(1);
        // Several threads together get the memory faster.
        let bands = map(all_rows.div_ceil(rows), |index| {
            let first = index * rows;
            let count = rows.min(all_rows - first) * columns;
            Mutex::new(Band {
                first,
                width: columns,
                samples: vec![surface; count],
                depths: vec![f32::NEG_INFINITY; count],
                veiled: Vec::new(),
            })
        });
        Canvas {
            width,
            height,
            sampling,
            factor: scale * sampling as f64,
            palette,
            shapes: Vec::new(),
            texts: Vec::new(),
            rows,
            bands,
        }
    }

    fn scaled(&self, corner: Corner) -> Corner {
        Corner {
            position: corner.position.map(|x| x * self.factor),
            ..corner
        }
    }

    /// Fills a triangle where nothing else is closer. `shades` darken the color at its
    /// corners.
    pub fn triangle(&mut self, corners: [Corner; 3], shades: [f64; 3]) {
        let corners = corners.map(|corner| self.scaled(corner));
        self.shapes.push(Shape::Triangle { corners, shades });
    }

    /// Lets triangles shine through what is in front of them. Where one of them is visible or
    /// several are behind each other, the color does not become stronger.
    pub fn veil(&mut self, triangles: &[[Corner; 3]], color: Color, share: f64, tolerance: f64) {
        for kind in [Veiling::Free, Veiling::Tint(color, share)] {
            self.add_layer(triangles, tolerance, kind);
        }
    }

    /// Covers triangles with slanted stripes, between which everything remains visible. They
    /// are closer to each other where the triangles are behind something else.
    pub fn hatch(&mut self, triangles: &[[Corner; 3]], color: Color, share: f64, tolerance: f64) {
        for (size, is_through) in [([20.0, 2.0], false), ([8.0, 2.4], true)] {
            let kind = Veiling::Stripes {
                color,
                share,
                size: size.map(|x: f64| x * self.factor),
                is_through,
            };
            self.add_layer(triangles, tolerance, kind);
        }
    }

    fn add_layer(&mut self, triangles: &[[Corner; 3]], tolerance: f64, kind: Veiling) {
        for corners in triangles {
            self.shapes.push(Shape::Veil {
                corners: corners.map(|corner| self.scaled(corner)),
                tolerance,
                kind,
            });
        }
    }

    fn add_line(&mut self, ends: [Corner; 2], width: f64, color: Color, tolerance: Option<f64>) {
        // Thinner lines would fall between the samples.
        let radius = (width * self.factor / 2.0).max(0.5);
        self.shapes.push(Shape::Line {
            ends: ends.map(|end| self.scaled(end)),
            radius,
            color,
            tolerance,
        });
    }

    /// Draws a line with round ends on top of everything.
    pub fn line(&mut self, ends: [[f64; 2]; 2], width: f64, color: Color) {
        let ends = ends.map(|position| Corner {
            position,
            ..Corner::default()
        });
        self.add_line(ends, width, color, None);
    }

    /// Draws a line that surfaces may hide.
    ///
    /// Surfaces must be closer by more than `tolerance`, so that lines on a surface
    /// are visible.
    pub fn hidden_line(&mut self, ends: [Corner; 2], width: f64, color: Color, tolerance: f64) {
        self.add_line(ends, width, color, Some(tolerance));
    }

    /// Colors at some positions, or nothing outside of the picture.
    pub fn colors(&mut self, places: impl Iterator<Item = [f64; 2]>) -> Vec<Option<Color>> {
        self.flush();
        let color = |place: [f64; 2]| {
            if place.iter().any(|x| *x < 0.0) {
                return None;
            }
            let [column, row] = place.map(|x| (x * self.factor) as usize);
            let band = self.bands.get(row / self.rows)?;
            let band = band.lock().unwrap_or_else(PoisonError::into_inner);
            let index = (row - band.first) * band.width + column;
            (column < band.width).then(|| band.samples.get(index).copied())?
        };
        places.map(color).collect()
    }

    pub fn rectangle(&mut self, low: [f64; 2], high: [f64; 2], color: Color) {
        let scale = self.factor;
        self.shapes.push(Shape::Rectangle {
            low: low.map(|x| x * scale),
            high: high.map(|x| x * scale),
            color,
        });
    }

    /// Writes text at a point at half of its height.
    pub fn text(
        &mut self,
        text: &str,
        position: [f64; 2],
        height: f64,
        align: Align,
        color: Color,
    ) {
        self.write(text, position, height, align, (color, Face::Normal));
    }

    /// Writes text of some kind.
    pub fn write(
        &mut self,
        text: &str,
        position: [f64; 2],
        height: f64,
        align: Align,
        (color, face): (Color, Face),
    ) {
        let width = text_width(text, height, face);
        let left = match align {
            Align::Left => position[0],
            Align::Center => position[0] - width / 2.0,
            Align::Right => position[0] - width,
        };
        self.texts.push(Text {
            content: text.to_owned(),
            position: [left, position[1]],
            height,
            color,
            face,
            plate: None,
        });
    }

    /// Whether nothing in front of a point hides it.
    pub fn is_visible(&mut self, at: Corner, tolerance: f64) -> bool {
        self.flush();
        let [column, row] = at.position;
        // Positions are in units, of which each may have several pixels.
        let unit = self.factor / self.sampling as f64;
        let [width, height] = [self.width, self.height].map(|size| size as f64 / unit);
        let is_outside = column < 0.0 || row < 0.0 || column >= width || row >= height;
        if is_outside {
            return false;
        }
        let [column, row] = [column, row].map(|x| (x * self.factor) as usize);
        let Some(band) = self.bands.get_mut(row / self.rows) else {
            return false;
        };
        let band = band.get_mut().unwrap_or_else(PoisonError::into_inner);
        let depth = band.depths.get((row - band.first) * band.width + column);
        depth.is_some_and(|depth| f64::from(*depth) <= at.depth + tolerance)
    }

    /// Marks a point, with a text on a plate next to it. If something hides the point, it
    /// is only a faint ring.
    pub fn pin(
        &mut self,
        text: &str,
        at: Corner,
        height: f64,
        tolerance: f64,
        [color, plate]: [Color; 2],
    ) {
        let is_visible = self.is_visible(at, tolerance);
        let [x, y] = at.position;
        let color = if is_visible {
            color
        } else {
            color::mix(color, plate, 0.5)
        };
        self.line([[x, y]; 2], 8.0, plate);
        self.line([[x, y]; 2], 5.0, color);
        if !is_visible {
            self.line([[x, y]; 2], 3.0, plate);
        }
        let half = text_width(text, height, Face::Normal) / 2.0;
        // Below the point if there is no room above it, and never beyond the sides.
        let up = if y > 3.0 * height { -1.0 } else { 1.0 };
        let last = self.width as f64 * self.sampling as f64 / self.factor - half - 6.0;
        let middle = x.min(last).max(half + 6.0);
        self.texts.push(Text {
            content: text.to_owned(),
            position: [middle - half, y + up * (height + 6.0)],
            height,
            color,
            face: Face::Normal,
            plate: Some(plate),
        });
    }

    /// Writes text on a plate, centered at a point, unless something hides it.
    pub fn label(
        &mut self,
        text: &str,
        at: Corner,
        height: f64,
        tolerance: f64,
        [color, plate]: [Color; 2],
    ) {
        if !self.is_visible(at, tolerance) {
            return;
        }
        let left = at.position[0] - text_width(text, height, Face::Normal) / 2.0;
        self.texts.push(Text {
            content: text.to_owned(),
            position: [left, at.position[1]],
            height,
            color,
            face: Face::Normal,
            plate: Some(plate),
        });
    }

    /// Draws all shapes that are waiting, on several threads.
    fn flush(&mut self) {
        if self.shapes.is_empty() {
            return;
        }
        let shapes = std::mem::take(&mut self.shapes);
        let mut lists: Vec<Vec<u32>> = vec![Vec::new(); self.bands.len()];
        for (index, shape) in shapes.iter().enumerate() {
            let [low, high] = shape.rows();
            let rows = covered(low, high, 0, self.height * self.sampling);
            if !rows.is_empty() {
                let bands = rows.start / self.rows..=(rows.end - 1) / self.rows;
                bands.for_each(|band| lists[band].push(index as u32));
            }
        }
        map(self.bands.len(), |index| {
            let mut band = self.bands[index]
                .lock()
                .unwrap_or_else(PoisonError::into_inner);
            for &shape in &lists[index] {
                band.draw(&shapes[shape as usize], &self.palette);
            }
        });
    }

    /// Averages the samples of each pixel.
    pub fn finish(mut self) -> Image {
        self.flush();
        let (sampling, width) = (self.sampling, self.width);
        let count = sampling * sampling;
        let parts = map(self.bands.len(), |index| {
            let mut band = self.bands[index]
                .lock()
                .unwrap_or_else(PoisonError::into_inner);
            if sampling == 1 {
                return std::mem::take(&mut band.samples);
            }
            let mut pixels = Vec::with_capacity(band.samples.len() / count);
            for rows in band.samples.chunks_exact(sampling * band.width) {
                for column in 0..width {
                    let mut sum = [0_usize; 3];
                    for row in rows.chunks_exact(band.width) {
                        for sample in &row[column * sampling..(column + 1) * sampling] {
                            for (sum, part) in sum.iter_mut().zip(sample) {
                                *sum += usize::from(*part);
                            }
                        }
                    }
                    pixels.push(sum.map(|sum| ((sum + count / 2) / count) as u8));
                }
            }
            pixels
        });
        let mut image = Image {
            width,
            height: self.height,
            pixels: parts.concat(),
        };
        let scale = self.factor / sampling as f64;
        for text in &self.texts {
            text.draw(&mut image, scale);
        }
        image
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_veil_covers_only_what_hides_it_and_only_once() {
        let mut canvas = Canvas::new([30, 10], 1.0, 1, vec![[0, 0, 200]], [255; 3]);
        let square = |[left, right]: [f64; 2], depth: f64| {
            let corner = |x: f64, y: f64| Corner {
                position: [x, y],
                depth,
                value: 0.0,
            };
            [
                [corner(left, 0.0), corner(right, 0.0), corner(right, 10.0)],
                [corner(left, 0.0), corner(right, 10.0), corner(left, 10.0)],
            ]
        };
        for corners in square([0.0, 20.0], 5.0) {
            canvas.triangle(corners, [1.0; 3]);
        }
        // Two layers behind a surface, of which the first one is visible beside it
        let layers = [square([10.0, 30.0], 0.0), square([10.0, 20.0], -5.0)];
        canvas.veil(&layers.concat(), [200, 0, 0], 0.5, 1.0);
        let image = canvas.finish();
        let at = |x: usize| image.pixels[5 * image.width + x];
        assert_eq!(at(5), [0, 0, 200]);
        assert_eq!(at(15), color::mix([0, 0, 200], [200, 0, 0], 0.5));
        assert_eq!(at(25), [255; 3]);
    }

    #[test]
    fn hatching_is_closer_behind_other_surfaces() {
        let mut canvas = Canvas::new([80, 10], 1.0, 1, vec![[0, 0, 200]], [255; 3]);
        let layer = |right: f64, depth: f64| {
            [[0.0, 0.0], [right, 0.0], [right, 1e3]].map(|position| Corner {
                position,
                depth,
                value: 0.0,
            })
        };
        // The first half is hidden. A second layer does not make the stripes stronger.
        canvas.triangle(layer(40.0, 5.0), [1.0; 3]);
        canvas.hatch(
            &[layer(80.0, 0.0), layer(80.0, -9.0)],
            [200, 0, 0],
            0.5,
            1.0,
        );
        let image = canvas.finish();
        let row = &image.pixels[..80];
        let count = |part: &[Color], below: Color| {
            let mixed = color::mix(below, [200, 0, 0], 0.5);
            assert!(part.iter().all(|color| [below, mixed].contains(color)));
            part.iter().filter(|color| **color == mixed).count()
        };
        let hidden = count(&row[..40], [0, 0, 200]);
        assert!((10..=15).contains(&hidden));
        assert_eq!(count(&row[40..], [255; 3]), 4);
    }
}
