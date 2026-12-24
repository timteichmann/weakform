//! Drawing with smooth edges.

use crate::color::Color;
use crate::font::{STROKE_WIDTH, text_strokes, text_width};
use crate::{Image, color};

/// Samples per pixel in each direction.
const SAMPLES: usize = 3;

/// A corner of a triangle on the canvas.
#[derive(Clone, Copy, Debug, Default)]
pub struct Corner {
    /// Position in pixels from the top left.
    pub position: [f64; 2],
    /// Larger values are closer to the viewer.
    pub depth: f64,
    /// Which color of the scale to use.
    pub value: f64,
}

pub struct Canvas {
    width: usize,
    height: usize,
    samples: Vec<Color>,
    depths: Vec<f64>,
}

/// Where text is relative to its position.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Align {
    Left,
    Center,
    Right,
}

impl Canvas {
    pub fn new(width: usize, height: usize) -> Self {
        let count = width * height * SAMPLES * SAMPLES;
        Canvas {
            width,
            height,
            samples: vec![color::SURFACE; count],
            depths: vec![f64::NEG_INFINITY; count],
        }
    }

    /// Calls a function with the index and position of all samples in a rectangle.
    fn samples_in(&self, low: [f64; 2], high: [f64; 2], mut visit: impl FnMut(usize, [f64; 2])) {
        let scale = SAMPLES as f64;
        let limits = [self.width * SAMPLES, self.height * SAMPLES];
        let range = |axis: usize| {
            let first = (low[axis] * scale - 0.5).ceil().max(0.0) as usize;
            let end = (high[axis] * scale - 0.5).floor() + 1.0;
            first..(end.max(0.0) as usize).min(limits[axis])
        };
        for row in range(1) {
            for column in range(0) {
                let position = [column, row].map(|i| (i as f64 + 0.5) / scale);
                visit(row * limits[0] + column, position);
            }
        }
    }

    /// Fills a triangle where nothing else is closer. `shade` darkens the color.
    pub fn triangle(&mut self, corners: [Corner; 3], shade: f64, color: impl Fn(f64) -> Color) {
        let [a, b, c] = corners.map(|corner| corner.position);
        let area = (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0]);
        if area == 0.0 || !area.is_finite() {
            return;
        }
        let low = [0, 1].map(|i| a[i].min(b[i]).min(c[i]));
        let high = [0, 1].map(|i| a[i].max(b[i]).max(c[i]));
        let mut hits = Vec::new();
        self.samples_in(low, high, |index, [x, y]| {
            let part = |p: [f64; 2], q: [f64; 2]| {
                ((p[0] - x) * (q[1] - y) - (p[1] - y) * (q[0] - x)) / area
            };
            let weights = [part(b, c), part(c, a), part(a, b)];
            // Samples on a common side belong to both triangles, which is harmless.
            if weights.iter().all(|&weight| weight >= -1e-9) {
                hits.push((index, weights));
            }
        });
        for (index, weights) in hits {
            let sum = |get: fn(&Corner) -> f64| -> f64 {
                corners.iter().zip(weights).map(|(c, w)| get(c) * w).sum()
            };
            let depth = sum(|corner| corner.depth);
            if depth > self.depths[index] {
                self.depths[index] = depth;
                let color = color(sum(|corner| corner.value));
                self.samples[index] = color::mix([0; 3], color, shade);
            }
        }
    }

    /// Draws a line with round ends on top of everything.
    pub fn line(&mut self, ends: [[f64; 2]; 2], width: f64, color: Color) {
        for (index, _) in self.samples_near(ends, width / 2.0) {
            self.samples[index] = color;
        }
    }

    /// Draws a line that surfaces may hide.
    ///
    /// Surfaces must be closer by more than `tolerance`, so that lines on a surface
    /// are visible.
    pub fn hidden_line(&mut self, ends: [Corner; 2], width: f64, color: Color, tolerance: f64) {
        let positions = ends.map(|end| end.position);
        for (index, fraction) in self.samples_near(positions, width / 2.0) {
            let depth = ends[0].depth + fraction * (ends[1].depth - ends[0].depth);
            if depth + tolerance >= self.depths[index] {
                self.samples[index] = color;
            }
        }
    }

    /// Samples around a line, with the fraction of the way to its end.
    fn samples_near(&self, [a, b]: [[f64; 2]; 2], radius: f64) -> Vec<(usize, f64)> {
        let along = [b[0] - a[0], b[1] - a[1]];
        let square = along[0] * along[0] + along[1] * along[1];
        let low = [0, 1].map(|i| a[i].min(b[i]) - radius);
        let high = [0, 1].map(|i| a[i].max(b[i]) + radius);
        let mut hits = Vec::new();
        self.samples_in(low, high, |index, [x, y]| {
            let offset = [x - a[0], y - a[1]];
            let fraction = if square > 0.0 {
                ((offset[0] * along[0] + offset[1] * along[1]) / square).clamp(0.0, 1.0)
            } else {
                0.0
            };
            let distance = (offset[0] - fraction * along[0]).hypot(offset[1] - fraction * along[1]);
            if distance <= radius {
                hits.push((index, fraction));
            }
        });
        hits
    }

    pub fn rectangle(&mut self, low: [f64; 2], high: [f64; 2], color: Color) {
        let mut hits = Vec::new();
        self.samples_in(low, high, |index, _| hits.push(index));
        for index in hits {
            self.samples[index] = color;
        }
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
        let width = text_width(text, height);
        let left = match align {
            Align::Left => position[0],
            Align::Center => position[0] - width / 2.0,
            Align::Right => position[0] - width,
        };
        for stroke in text_strokes(text, [left, position[1]], height) {
            self.line(stroke, height * STROKE_WIDTH, color);
        }
    }

    /// Writes text with a light edge, centered at a point, unless something hides it.
    pub fn label(&mut self, text: &str, at: Corner, height: f64, tolerance: f64) {
        let [column, row] = at.position.map(|x| (x * SAMPLES as f64) as usize);
        let index = row * self.width * SAMPLES + column;
        let is_hidden = self
            .depths
            .get(index)
            .is_none_or(|&d| d > at.depth + tolerance);
        if is_hidden {
            return;
        }
        let left = at.position[0] - text_width(text, height) / 2.0;
        let strokes = text_strokes(text, [left, at.position[1]], height);
        for (width, color) in [
            (0.6 * height, color::SURFACE),
            (height * STROKE_WIDTH, color::INK),
        ] {
            for &stroke in &strokes {
                self.line(stroke, width, color);
            }
        }
    }

    /// Averages the samples of each pixel.
    pub fn finish(self) -> Image {
        let mut image = Image {
            width: self.width,
            height: self.height,
            pixels: Vec::with_capacity(self.width * self.height),
        };
        let count = SAMPLES * SAMPLES;
        for row in 0..self.height {
            for column in 0..self.width {
                let mut sum = [0_usize; 3];
                for sample in 0..count {
                    let (dx, dy) = (sample % SAMPLES, sample / SAMPLES);
                    let index = (row * SAMPLES + dy) * self.width * SAMPLES;
                    let color = self.samples[index + column * SAMPLES + dx];
                    for (sum, part) in sum.iter_mut().zip(color) {
                        *sum += usize::from(part);
                    }
                }
                let pixel = sum.map(|sum| ((sum + count / 2) / count) as u8);
                image.pixels.push(pixel);
            }
        }
        image
    }
}
