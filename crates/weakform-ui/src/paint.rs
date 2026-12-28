//! Drawing the interface into a picture.

use std::collections::HashMap;
use std::ops::Range;

use weakform_render::{Color, Face, Image, Stencil, stencil, text_width};

use crate::icons::Icon;

/// A rectangle in units that are independent of the resolution.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Rect {
    pub left: f64,
    pub top: f64,
    pub right: f64,
    pub bottom: f64,
}

impl Rect {
    pub fn new(left: f64, top: f64, width: f64, height: f64) -> Self {
        Rect {
            left,
            top,
            right: left + width,
            bottom: top + height,
        }
    }

    pub fn width(&self) -> f64 {
        (self.right - self.left).max(0.0)
    }

    pub fn height(&self) -> f64 {
        (self.bottom - self.top).max(0.0)
    }

    pub fn middle(&self) -> [f64; 2] {
        [
            (self.left + self.right) / 2.0,
            (self.top + self.bottom) / 2.0,
        ]
    }

    pub fn contains(&self, [x, y]: [f64; 2]) -> bool {
        x >= self.left && x < self.right && y >= self.top && y < self.bottom
    }

    pub fn common(&self, other: &Rect) -> Rect {
        Rect {
            left: self.left.max(other.left),
            top: self.top.max(other.top),
            right: self.right.min(other.right),
            bottom: self.bottom.min(other.bottom),
        }
    }

    /// Smaller by a distance on all sides.
    pub fn inset(&self, distance: f64) -> Rect {
        Rect {
            left: self.left + distance,
            top: self.top + distance,
            right: self.right - distance,
            bottom: self.bottom - distance,
        }
    }

    /// Takes a strip away from the top.
    pub fn take_top(&mut self, height: f64) -> Rect {
        let strip = Rect {
            bottom: self.top + height,
            ..*self
        };
        self.top += height;
        strip
    }

    pub fn take_bottom(&mut self, height: f64) -> Rect {
        let strip = Rect {
            top: self.bottom - height,
            ..*self
        };
        self.bottom -= height;
        strip
    }

    pub fn take_left(&mut self, width: f64) -> Rect {
        let strip = Rect {
            right: self.left + width,
            ..*self
        };
        self.left += width;
        strip
    }

    pub fn take_right(&mut self, width: f64) -> Rect {
        let strip = Rect {
            left: self.right - width,
            ..*self
        };
        self.right -= width;
        strip
    }
}

/// A picture of the interface that is being drawn.
pub struct Paint {
    size: [usize; 2],
    /// Pixels per unit.
    scale: f64,
    /// Whether nothing is drawn, because nobody will see this picture.
    is_silent: bool,
    image: Image,
    clip: Rect,
    /// Characters by their height in pixels and quarter of a pixel.
    stencils: HashMap<(char, u32, u8, Face), Stencil>,
    /// Signs by their size in pixels.
    icons: HashMap<(Icon, usize), Vec<u8>>,
    /// Visible texts with their places.
    pub texts: Vec<(String, [f64; 2])>,
    /// Names of boundaries in the picture with their middles.
    pub labels: Vec<(String, [f64; 2])>,
    /// Visible areas of controls, those above others last.
    pub controls: Vec<Rect>,
    /// The panels of the window.
    pub panels: Vec<Rect>,
    /// What stands out while something is explained, such as open lists.
    pub fronts: Vec<Rect>,
}

fn blend(pixel: &mut Color, color: Color, cover: f64) {
    for (old, new) in pixel.iter_mut().zip(color) {
        let mixed = f64::from(*old) + (f64::from(new) - f64::from(*old)) * cover;
        *old = (mixed + 0.5) as u8;
    }
}

/// The distance of a point from a rectangle with round corners, negative inside.
fn round_distance([x, y]: [f64; 2], area: Rect, radius: f64) -> f64 {
    let middle = area.middle();
    let away = [
        (x - middle[0]).abs() - area.width() / 2.0 + radius,
        (y - middle[1]).abs() - area.height() / 2.0 + radius,
    ];
    let outside = away[0].max(0.0).hypot(away[1].max(0.0));
    outside + away[0].max(away[1]).min(0.0) - radius
}

/// The distance from a triangle whose corners follow each other clockwise on the screen,
/// negative inside of it.
fn triangle_distance([x, y]: [f64; 2], corners: [[f64; 2]; 3]) -> f64 {
    let sides = [0, 1, 2].map(|i| [corners[i], corners[(i + 1) % 3]]);
    let nearest = sides.map(|side| distance([x, y], side));
    let nearest = nearest.into_iter().fold(f64::INFINITY, f64::min);
    let is_inside = sides
        .iter()
        .all(|[a, b]| (b[0] - a[0]) * (y - a[1]) >= (b[1] - a[1]) * (x - a[0]));
    if is_inside { -nearest } else { nearest }
}

/// The distance of a point from a line between two others.
fn distance([x, y]: [f64; 2], [a, b]: [[f64; 2]; 2]) -> f64 {
    let along = [b[0] - a[0], b[1] - a[1]];
    let square = along[0] * along[0] + along[1] * along[1];
    let offset = [x - a[0], y - a[1]];
    let fraction = if square > 0.0 {
        ((offset[0] * along[0] + offset[1] * along[1]) / square).clamp(0.0, 1.0)
    } else {
        0.0
    };
    (offset[0] - fraction * along[0]).hypot(offset[1] - fraction * along[1])
}

impl Paint {
    pub fn new() -> Self {
        Paint {
            size: [0; 2],
            scale: 1.0,
            is_silent: false,
            image: Image {
                width: 0,
                height: 0,
                pixels: Vec::new(),
            },
            clip: Rect::default(),
            stencils: HashMap::new(),
            icons: HashMap::new(),
            texts: Vec::new(),
            labels: Vec::new(),
            controls: Vec::new(),
            panels: Vec::new(),
            fronts: Vec::new(),
        }
    }

    /// Starts a picture with a size in pixels. A silent one only finds out what controls
    /// do.
    pub fn begin(&mut self, size: [usize; 2], scale: f64, color: Color, is_silent: bool) {
        self.size = size;
        self.scale = scale;
        self.is_silent = is_silent;
        if !is_silent {
            self.texts.clear();
            self.labels.clear();
            self.controls.clear();
            self.panels.clear();
            self.fronts.clear();
            [self.image.width, self.image.height] = size;
            self.image.pixels.clear();
            self.image.pixels.resize(size[0] * size[1], color);
        }
        self.clip = self.area();
    }

    /// The whole picture.
    pub fn area(&self) -> Rect {
        let [width, height] = self.size.map(|size| size as f64 / self.scale);
        Rect::new(0.0, 0.0, width, height)
    }

    pub fn scale(&self) -> f64 {
        self.scale
    }

    pub fn is_silent(&self) -> bool {
        self.is_silent
    }

    /// The last picture that was not silent.
    pub fn image(&self) -> &Image {
        &self.image
    }

    pub fn clip(&self) -> Rect {
        self.clip
    }

    /// Draws only inside of a rectangle from now on, and returns the previous one.
    pub fn set_clip(&mut self, clip: Rect) -> Rect {
        std::mem::replace(&mut self.clip, clip)
    }

    /// The visible columns and rows near a rectangle, given in pixels.
    fn visible(&self, area: Rect) -> [Range<usize>; 2] {
        if self.is_silent {
            return [0..0, 0..0];
        }
        let clip = self.clip;
        let range = |low: f64, high: f64, clip: [f64; 2], size: usize| {
            let clip = clip.map(|x| (x * self.scale).round());
            let start = low.floor().max(clip[0]).max(0.0) as usize;
            let end = (high.ceil().min(clip[1]).max(0.0) as usize).min(size);
            start.min(end)..end
        };
        [
            range(area.left, area.right, [clip.left, clip.right], self.size[0]),
            range(area.top, area.bottom, [clip.top, clip.bottom], self.size[1]),
        ]
    }

    /// Calls a function with each visible pixel near a rectangle, given in pixels, and
    /// the position of its center.
    fn visit(&mut self, area: Rect, mut paint: impl FnMut(&mut Color, [f64; 2])) {
        let [columns, rows] = self.visible(area);
        for row in rows {
            let line = &mut self.image.pixels[row * self.size[0]..][..self.size[0]];
            for (pixel, column) in line[columns.clone()].iter_mut().zip(columns.clone()) {
                paint(pixel, [column as f64 + 0.5, row as f64 + 0.5]);
            }
        }
    }

    fn scaled(&self, area: Rect) -> Rect {
        let Rect {
            left,
            top,
            right,
            bottom,
        } = area;
        let [left, top, right, bottom] = [left, top, right, bottom].map(|x| x * self.scale);
        Rect {
            left,
            top,
            right,
            bottom,
        }
    }

    /// Fills whole pixels.
    pub fn fill(&mut self, area: Rect, color: Color) {
        let area = self.scaled(area);
        let [left, top, right, bottom] =
            [area.left, area.top, area.right, area.bottom].map(f64::round);
        let area = Rect {
            left,
            top,
            right,
            bottom,
        };
        let [columns, rows] = self.visible(area);
        for row in rows {
            let line = &mut self.image.pixels[row * self.size[0]..][..self.size[0]];
            line[columns.clone()].fill(color);
        }
    }

    /// Fills a rectangle with round corners.
    pub fn fill_round(&mut self, area: Rect, radius: f64, color: Color) {
        let place = self.scaled(area);
        let radius = (radius * self.scale)
            .min(place.width() / 2.0)
            .min(place.height() / 2.0);
        // Only the rows with corners need a closer look.
        let edge = radius.ceil() / self.scale + 1.0 / self.scale;
        let middle = Rect {
            top: ((area.top + edge) * self.scale).round() / self.scale,
            bottom: ((area.bottom - edge) * self.scale).round() / self.scale,
            left: ((area.left + 1.0 / self.scale) * self.scale).round() / self.scale,
            right: ((area.right - 1.0 / self.scale) * self.scale).round() / self.scale,
        };
        let is_large = middle.bottom - middle.top > 16.0 && middle.right > middle.left;
        if !is_large {
            self.cover_round(place, place, radius, color);
            return;
        }
        self.fill(middle, color);
        let inner = self.scaled(middle);
        for part in [
            Rect {
                bottom: inner.top,
                ..place
            },
            Rect {
                top: inner.bottom,
                ..place
            },
            Rect {
                right: inner.left,
                top: inner.top,
                bottom: inner.bottom,
                ..place
            },
            Rect {
                left: inner.right,
                top: inner.top,
                bottom: inner.bottom,
                ..place
            },
        ] {
            self.cover_round(place, part, radius, color);
        }
    }

    /// Fills the pixels of a part of a rectangle with round corners.
    fn cover_round(&mut self, area: Rect, part: Rect, radius: f64, color: Color) {
        self.visit(part, |pixel, center| {
            let cover = (0.5 - round_distance(center, area, radius)).clamp(0.0, 1.0);
            if cover > 0.0 {
                blend(pixel, color, cover);
            }
        });
    }

    /// A soft shadow around a rectangle with round corners, which has to be drawn after it.
    pub fn shadow(&mut self, area: Rect, radius: f64, reach: f64, strength: f64) {
        let shape = Rect {
            top: area.top + reach / 5.0,
            bottom: area.bottom + reach / 5.0,
            ..area
        };
        let (shape, inside) = (self.scaled(shape), self.scaled(area));
        let (radius, reach) = (radius * self.scale, reach * self.scale);
        self.visit(shape.inset(-reach), |pixel, center| {
            let hidden = (0.5 - round_distance(center, inside, radius)).clamp(0.0, 1.0);
            if hidden == 1.0 {
                return;
            }
            let far = (round_distance(center, shape, radius) / reach).clamp(0.0, 1.0);
            let part = strength * (1.0 - far).powi(2) * (1.0 - hidden);
            if part > 0.0 {
                blend(pixel, [0; 3], part);
            }
        });
    }

    /// A line of a width around a rectangle with round corners.
    pub fn ring(&mut self, area: Rect, radius: f64, width: f64, color: Color) {
        self.glow(area, radius, width, (color, 1.0));
    }

    /// The same, through which what is below can be seen.
    pub fn glow(&mut self, area: Rect, radius: f64, width: f64, (color, part): (Color, f64)) {
        let place = self.scaled(area);
        let (radius, half) = (radius * self.scale, width * self.scale / 2.0);
        self.visit(place.inset(-half - 1.0), |pixel, center| {
            let distance = round_distance(center, place, radius).abs();
            let cover = part * (0.5 + half - distance).clamp(0.0, 1.0);
            if cover > 0.0 {
                blend(pixel, color, cover);
            }
        });
    }

    /// Mixes a color into everything.
    pub fn dim(&mut self, color: Color, part: f64) {
        if !self.is_silent {
            let pixels = self.image.pixels.iter_mut();
            pixels.for_each(|pixel| blend(pixel, color, part));
        }
    }

    /// Mixes a color into everything outside of some rectangles with round corners.
    pub fn fade_around(&mut self, lit: &[Rect], radius: f64, color: Color, part: f64) {
        if self.is_silent {
            return;
        }
        let radius = radius * self.scale;
        let lit: Vec<Rect> = lit.iter().map(|area| self.scaled(*area)).collect();
        // Most pixels are far from all edges.
        let mixed: [[u8; 256]; 3] = color.map(|new| {
            std::array::from_fn(|old| {
                let mut pixel = [old as u8; 3];
                blend(&mut pixel, [new; 3], part);
                pixel[0]
            })
        });
        for (row, line) in self.image.pixels.chunks_mut(self.size[0]).enumerate() {
            let y = row as f64 + 0.5;
            let is_near = |area: &&Rect| y > area.top - 1.0 && y < area.bottom + 1.0;
            let near: Vec<&Rect> = lit.iter().filter(is_near).collect();
            for (column, pixel) in line.iter_mut().enumerate() {
                let x = column as f64 + 0.5;
                let mut hidden: f64 = 0.0;
                for area in &near {
                    if x > area.left - 1.0 && x < area.right + 1.0 {
                        let distance = round_distance([x, y], **area, radius);
                        hidden = hidden.max((0.5 - distance).clamp(0.0, 1.0));
                    }
                }
                if hidden == 0.0 {
                    for (value, mixed) in pixel.iter_mut().zip(&mixed) {
                        *value = mixed[usize::from(*value)];
                    }
                } else if hidden < 1.0 {
                    blend(pixel, color, part * (1.0 - hidden));
                }
            }
        }
    }

    /// A filled rectangle with round corners and an edge.
    pub fn frame(&mut self, area: Rect, radius: f64, edge: Color, inside: Color) {
        self.fill_round(area, radius, edge);
        self.fill_round(area.inset(1.0), radius - 1.0, inside);
    }

    /// Writes text to the right of a point at half of the height of capital letters.
    pub fn text(
        &mut self,
        text: &str,
        [x, y]: [f64; 2],
        height: f64,
        (color, face): (Color, Face),
    ) {
        if self.is_silent {
            return;
        }
        self.note_text(text, [x + 4.0, y]);
        self.write(text, [x, y], height, (color, face));
    }

    /// The same for a part of a text that is remembered as a whole.
    pub fn write(
        &mut self,
        text: &str,
        [x, y]: [f64; 2],
        height: f64,
        (color, face): (Color, Face),
    ) {
        if self.is_silent {
            return;
        }
        let size = height * self.scale;
        let mut left = x * self.scale;
        let middle = (y * self.scale).round() as i64;
        let clip = self.scaled(self.clip);
        for character in text.chars() {
            let start = left;
            left += text_width(character.encode_utf8(&mut [0; 4]), size, face);
            if character == ' ' || left < clip.left {
                continue;
            }
            if start > clip.right {
                break;
            }
            let quarter = ((start - start.floor()) * 4.0) as u8;
            let key = (character, (size * 16.0) as u32, quarter, face);
            let stencil = self
                .stencils
                .entry(key)
                .or_insert_with(|| stencil(character, size, f64::from(quarter) / 4.0, face));
            let first = [start.floor() as i64 + stencil.left, middle + stencil.top];
            let cover = (&stencil.cover[..], stencil.width);
            apply(&mut self.image.pixels, self.size, clip, first, cover, color);
        }
    }

    /// Remembers a text, or what a sign means, if its place is visible.
    pub fn note_text(&mut self, text: &str, place: [f64; 2]) {
        if !self.is_silent && !text.is_empty() && self.clip.contains(place) {
            self.texts.push((text.to_owned(), place));
        }
    }

    /// Draws a line with round ends.
    pub fn line(&mut self, ends: [[f64; 2]; 2], width: f64, color: Color) {
        let ends = ends.map(|end| end.map(|x| x * self.scale));
        let half = (width * self.scale).max(1.0) / 2.0;
        let reach = half + 1.0;
        let [a, b] = ends;
        let along = [b[0] - a[0], b[1] - a[1]];
        let area = Rect {
            left: a[0].min(b[0]) - reach,
            right: a[0].max(b[0]) + reach,
            top: a[1].min(b[1]) - reach,
            bottom: a[1].max(b[1]) + reach,
        };
        let [_, rows] = self.visible(area);
        // How far the line extends along a row, which matters for almost level ones
        let slope = along[0] / along[1];
        let side = reach * (1.0 + slope * slope).sqrt() + slope.abs();
        for row in rows {
            let middle = a[0] + (row as f64 + 0.5 - a[1]) * slope;
            let strip = match middle.is_finite() && side.is_finite() {
                true => Rect {
                    left: area.left.max(middle - side),
                    right: area.right.min(middle + side),
                    top: row as f64,
                    bottom: row as f64 + 1.0,
                },
                false => Rect {
                    top: row as f64,
                    bottom: row as f64 + 1.0,
                    ..area
                },
            };
            self.visit(strip, |pixel, center| {
                let cover = (half + 0.5 - distance(center, ends)).clamp(0.0, 1.0);
                if cover > 0.0 {
                    blend(pixel, color, cover);
                }
            });
        }
    }

    /// Tints what is inside an odd number of closed lines.
    pub fn tint(&mut self, loops: &[Vec<[f64; 2]>], color: Color, cover: f64) {
        if self.is_silent {
            return;
        }
        let scale = self.scale;
        let points = loops.iter().flatten();
        let low = points.clone().map(|p| p[1]).fold(f64::INFINITY, f64::min);
        let high = points.map(|p| p[1]).fold(f64::NEG_INFINITY, f64::max);
        let area = Rect {
            top: low * scale,
            bottom: high * scale,
            left: 0.0,
            right: self.size[0] as f64,
        };
        let [columns, rows] = self.visible(area);
        for row in rows {
            let places = crossings(loops, (row as f64 + 0.5) / scale);
            for pair in places.as_chunks::<2>().0 {
                let place = pair.map(|x| (x * scale).round().max(0.0) as usize);
                let range = place[0].max(columns.start)..place[1].min(columns.end);
                if range.start < range.end {
                    let line = &mut self.image.pixels[row * self.size[0]..][range];
                    line.iter_mut().for_each(|pixel| blend(pixel, color, cover));
                }
            }
        }
    }

    /// Draws a sign with its middle at a point.
    pub fn icon(&mut self, icon: Icon, [x, y]: [f64; 2], size: f64, color: Color) {
        const LINE: f64 = 1.75;
        if self.is_silent {
            return;
        }
        let pixels = (size * self.scale).round().max(1.0) as usize;
        let (clip, first) = self.placed(pixels, [x, y]);
        let cover = self.icons.entry((icon, pixels)).or_insert_with(|| {
            let unit = 24.0 / pixels as f64;
            let lines = icon.lines();
            // Small signs are drawn with lines of at least one pixel.
            let radius = (LINE / unit).max(1.1) / 2.0;
            let places = (0..pixels).flat_map(|row| (0..pixels).map(move |column| [column, row]));
            let cover = places.map(|place| {
                let center = place.map(|x| (x as f64 + 0.5) * unit);
                let nearest = lines.iter().map(|&line| distance(center, line));
                let nearest = nearest.fold(f64::INFINITY, f64::min) / unit;
                ((radius + 0.5 - nearest).clamp(0.0, 1.0) * 255.0) as u8
            });
            cover.collect()
        });
        let stencil = (&cover[..], pixels);
        apply(
            &mut self.image.pixels,
            self.size,
            clip,
            first,
            stencil,
            color,
        );
    }

    /// The area that may change and the first pixel of a square with its middle at a point,
    /// both in pixels.
    fn placed(&self, pixels: usize, [x, y]: [f64; 2]) -> (Rect, [i64; 2]) {
        let (clip, scale) = (self.clip, self.scale);
        let half = pixels as f64 / 2.0;
        let first = [x, y].map(|x| (x * scale - half).round() as i64);
        let clip = Rect {
            left: clip.left * scale,
            top: clip.top * scale,
            right: clip.right * scale,
            bottom: clip.bottom * scale,
        };
        (clip, first)
    }

    /// Draws the sign of the program without its ground: two coupled fields, each a nabla,
    /// form the letter W. The same shapes are in `desktop/weakform.svg`.
    pub fn logo(&mut self, area: Rect) {
        /// Side of the square in which the shapes are described.
        const SIDE: f64 = 128.0;
        const RADIUS: f64 = 6.0;
        const FIRST: [[f64; 2]; 3] = [[24.0, 40.0], [78.0, 40.0], [51.0, 90.0]];
        const SECOND: [[f64; 2]; 3] = [[50.0, 40.0], [104.0, 40.0], [77.0, 90.0]];
        const SKY: Color = [0x38, 0xbd, 0xf8];
        const WHITE: Color = [0xff, 0xff, 0xff];
        const NAVY: Color = [0x1e, 0x3a, 0x8a];
        if self.is_silent {
            return;
        }
        let pixels = (area.width() * self.scale).round().max(1.0) as usize;
        let unit = SIDE / pixels as f64;
        let (clip, first) = self.placed(pixels, area.middle());
        let stencil = |outside: &dyn Fn([f64; 2]) -> f64| -> Vec<u8> {
            let places = (0..pixels).flat_map(|row| (0..pixels).map(move |column| [column, row]));
            let cover = places.map(|place| {
                let center = place.map(|x| (x as f64 + 0.5) * unit);
                ((0.5 - (outside(center) - RADIUS) / unit).clamp(0.0, 1.0) * 255.0) as u8
            });
            cover.collect()
        };
        let both = |point| triangle_distance(point, FIRST).max(triangle_distance(point, SECOND));
        for (cover, color) in [
            (stencil(&|point| triangle_distance(point, FIRST)), SKY),
            (stencil(&|point| triangle_distance(point, SECOND)), WHITE),
            (stencil(&both), NAVY),
        ] {
            let stencil = (&cover[..], pixels);
            apply(
                &mut self.image.pixels,
                self.size,
                clip,
                first,
                stencil,
                color,
            );
        }
    }

    /// Copies a picture pixel by pixel to an area whose lower corners are round.
    pub fn copy(&mut self, image: &Image, area: Rect, radius: f64) {
        let [left, top] = [area.left, area.top].map(|x| (x * self.scale).round());
        let place = Rect::new(left, top, image.width as f64, image.height as f64);
        // The upper corners lie outside.
        let shape = Rect {
            top: top - 2.0 * radius * self.scale,
            ..place
        };
        let radius = radius * self.scale;
        let round = Rect {
            top: (place.bottom - radius).floor(),
            ..place
        };
        let [columns, rows] = self.visible(Rect {
            bottom: round.top,
            ..place
        });
        let (first_column, first_row) = (left as usize, top as usize);
        for row in rows.filter(|_| !columns.is_empty()) {
            let line = &mut self.image.pixels[row * self.size[0]..][..self.size[0]];
            let source = &image.pixels[(row - first_row) * image.width..][..image.width];
            let part = columns.start - first_column..columns.end - first_column;
            line[columns.clone()].copy_from_slice(&source[part]);
        }
        self.visit(round, |pixel, center| {
            let (column, row) = ((center[0] - left) as usize, (center[1] - top) as usize);
            let color = image.pixels[row * image.width + column];
            let cover = 0.5 - round_distance(center, shape, radius);
            blend(pixel, color, cover.clamp(0.0, 1.0));
        });
    }
}

/// Where a level line crosses closed lines, from left to right.
pub fn crossings(loops: &[Vec<[f64; 2]>], level: f64) -> Vec<f64> {
    let mut places = Vec::new();
    for points in loops {
        for (index, a) in points.iter().enumerate() {
            let b = points[(index + 1) % points.len()];
            if (a[1] <= level) != (b[1] <= level) {
                places.push(a[0] + (level - a[1]) / (b[1] - a[1]) * (b[0] - a[0]));
            }
        }
    }
    places.sort_by(f64::total_cmp);
    places
}

/// Colors the pixels that a stencil covers, whose first column and row are given.
fn apply(
    pixels: &mut [Color],
    size: [usize; 2],
    clip: Rect,
    first: [i64; 2],
    (cover, width): (&[u8], usize),
    color: Color,
) {
    let range = |low: f64, high: f64, size: usize| {
        (low.round().max(0.0) as i64)..(high.round().max(0.0) as i64).min(size as i64)
    };
    let columns = range(clip.left, clip.right, size[0]);
    let rows = range(clip.top, clip.bottom, size[1]);
    for (line, row) in cover.chunks_exact(width).zip(first[1]..) {
        if !rows.contains(&row) {
            continue;
        }
        let pixels = &mut pixels[row as usize * size[0]..][..size[0]];
        for (&cover, column) in line.iter().zip(first[0]..) {
            if cover > 0 && columns.contains(&column) {
                blend(
                    &mut pixels[column as usize],
                    color,
                    f64::from(cover) / 255.0,
                );
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn everything_fades_except_what_is_lit() {
        let mut paint = Paint::new();
        paint.begin([60, 40], 2.0, [200, 100, 0], false);
        let lit = [
            Rect::new(5.0, 5.0, 10.0, 10.0),
            Rect::new(12.0, 5.0, 10.0, 10.0),
        ];
        paint.fade_around(&lit, 2.0, [0, 100, 200], 0.5);
        let pixel = |x: usize, y: usize| paint.image.pixels[60 * y + x];
        let faded = pixel(2, 2);
        assert!(faded[0].abs_diff(100) <= 1 && faded[2].abs_diff(100) <= 1);
        assert_eq!(faded[1], 100);
        // Both rectangles, also where they overlap, and what is beside them
        for (x, y, is_lit) in [
            (20, 20, true),
            (28, 20, true),
            (40, 20, true),
            (50, 20, false),
        ] {
            let expected = if is_lit { [200, 100, 0] } else { faded };
            assert_eq!(pixel(x, y), expected, "{x}, {y}");
        }
    }
}
