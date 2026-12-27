//! The edge and shadow of a window that has to draw them itself, and pointers.

use std::ops::Range;

use weakform_render::Image;
use weakform_ui::Pointer;

use crate::wayland::Shape;

/// Width of the shadow in units.
pub const SHADOW: f64 = 28.0;
/// How far from the window its edge can still be grabbed.
pub const REACH: f64 = 10.0;
const RADIUS: f64 = 11.0;

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Border {
    pub scale: f64,
    pub is_active: bool,
}

/// The distance from a rectangle with round corners, negative inside.
fn distance([x, y]: [f64; 2], [width, height]: [f64; 2], radius: f64) -> f64 {
    let away = |x: f64, size: f64| (x - size / 2.0).abs() - size / 2.0 + radius;
    let (x, y) = (away(x, width), away(y, height));
    x.max(0.0).hypot(y.max(0.0)) + x.max(y).min(0.0) - radius
}

impl Border {
    /// Width of the shadow in pixels.
    pub fn pixels(&self) -> usize {
        (SHADOW * self.scale).round() as usize
    }

    /// How dark the shadow is at a position in units from the corner of the window.
    fn shadow(&self, [x, y]: [f64; 2], size: [f64; 2]) -> f64 {
        let (strength, drop) = if self.is_active {
            (0.34, 5.0)
        } else {
            (0.2, 3.0)
        };
        let far = distance([x, y - drop], size, RADIUS) / (SHADOW - drop);
        let soft = strength * (1.0 - far.clamp(0.0, 1.0)).powi(3);
        // A thin line keeps windows on a dark ground apart.
        let line = 0.22 * (1.5 - distance([x, y], size, RADIUS)).clamp(0.0, 1.0);
        soft + line * (1.0 - soft)
    }
}

/// Appends rows of a window with its border as blue, green, red and opacity.
pub fn draw(image: &Image, border: Option<&Border>, rows: Range<usize>, bytes: &mut Vec<u8>) {
    let row = |row: usize| &image.pixels[row * image.width..(row + 1) * image.width];
    let Some(border) = border else {
        let pixels = rows.flat_map(row);
        bytes.extend(pixels.flat_map(|&[r, g, b]| [b, g, r, 255]));
        return;
    };
    let edge = border.pixels();
    let size = [image.width, image.height].map(|size| size as f64 / border.scale);
    let corner = (RADIUS * border.scale).ceil() as usize;
    let mix = |bytes: &mut Vec<u8>, line: Option<&[[u8; 3]]>, column: usize, row: usize| {
        let place = [column, row].map(|x| (x as f64 + 0.5 - edge as f64) / border.scale);
        let shadow = border.shadow(place, size);
        let inside = column.checked_sub(edge);
        let color = line.and_then(|line| line.get(inside?));
        let cover = color.map_or(0.0, |_| {
            (0.5 - distance(place, size, RADIUS) * border.scale).clamp(0.0, 1.0)
        });
        let [r, g, b] = color.copied().unwrap_or_default();
        // Colors are multiplied with their opacity.
        bytes.extend([b, g, r].map(|part| (f64::from(part) * cover).round() as u8));
        bytes.push((255.0 * (cover + shadow * (1.0 - cover))).round() as u8);
    };
    for all_row in rows {
        let inner = all_row.checked_sub(edge).filter(|row| *row < image.height);
        let line = inner.map(row);
        let width = image.width + 2 * edge;
        let is_plain = inner.is_some_and(|row| row >= corner && row + corner < image.height);
        match line {
            Some(line) if is_plain => {
                (0..edge).for_each(|column| mix(bytes, None, column, all_row));
                bytes.extend(line.iter().flat_map(|&[r, g, b]| [b, g, r, 255]));
                (width - edge..width).for_each(|column| mix(bytes, None, column, all_row));
            }
            _ => (0..width).for_each(|column| mix(bytes, line, column, all_row)),
        }
    }
}

/// Draws a pointer. Returns the size in pixels, the position in units that it points at,
/// and the pixels.
pub fn cursor(shape: Shape, scale: f64) -> (usize, [i32; 2], Vec<u8>) {
    const SIZE: f64 = 24.0;
    const ARROW: [[f64; 2]; 7] = [
        [2.0, 2.0],
        [2.0, 18.0],
        [6.0, 14.4],
        [8.6, 20.4],
        [11.2, 19.3],
        [8.6, 13.4],
        [13.6, 13.4],
    ];
    // Lines from the middle to an end with a tip, or a beam for text
    let double = |x: f64, y: f64| {
        let mut lines = vec![[
            [12.0 - 8.0 * x, 12.0 - 8.0 * y],
            [12.0 + 8.0 * x, 12.0 + 8.0 * y],
        ]];
        for side in [-1.0, 1.0] {
            let end = [12.0 + side * 8.0 * x, 12.0 + side * 8.0 * y];
            for turn in [-1.0, 1.0] {
                let back = [
                    end[0] - side * 3.5 * (x + turn * y),
                    end[1] - side * 3.5 * (y - turn * x),
                ];
                lines.push([end, back]);
            }
        }
        lines
    };
    let slant = 0.5_f64.sqrt();
    let lines = match shape {
        Shape::Usual(Pointer::Arrow | Pointer::Hand) => Vec::new(),
        Shape::Usual(Pointer::Text) => vec![
            [[12.0, 4.0], [12.0, 20.0]],
            [[9.0, 4.0], [15.0, 4.0]],
            [[9.0, 20.0], [15.0, 20.0]],
        ],
        Shape::Usual(Pointer::Horizontal) | Shape::Edge(4 | 8) => double(1.0, 0.0),
        Shape::Usual(Pointer::Vertical) | Shape::Edge(1 | 2) => double(0.0, 1.0),
        Shape::Edge(6 | 9) => double(slant, -slant),
        Shape::Edge(_) => double(slant, slant),
    };
    let near = |[x, y]: [f64; 2], [a, b]: [[f64; 2]; 2]| {
        let along = [b[0] - a[0], b[1] - a[1]];
        let offset = [x - a[0], y - a[1]];
        let square = along[0] * along[0] + along[1] * along[1];
        let part = (offset[0] * along[0] + offset[1] * along[1]) / square;
        let part = part.clamp(0.0, 1.0);
        (offset[0] - part * along[0]).hypot(offset[1] - part * along[1])
    };
    // Up to where it is black
    let far = |at: [f64; 2]| {
        if !lines.is_empty() {
            let distances = lines.iter().map(|line| near(at, *line));
            return distances.fold(f64::INFINITY, f64::min) - 0.9;
        }
        let mut is_inside = false;
        let mut nearest = f64::INFINITY;
        for (index, a) in ARROW.into_iter().enumerate() {
            let b = ARROW[(index + 1) % ARROW.len()];
            nearest = nearest.min(near(at, [a, b]));
            let is_crossing = (a[1] > at[1]) != (b[1] > at[1]);
            let crossing = a[0] + (at[1] - a[1]) * (b[0] - a[0]) / (b[1] - a[1]);
            is_inside ^= is_crossing && at[0] < crossing;
        }
        if is_inside { -nearest } else { nearest }
    };
    let size = (SIZE * scale).round() as usize;
    let mut bytes = Vec::with_capacity(4 * size * size);
    for row in 0..size {
        for column in 0..size {
            let far = far([column, row].map(|x| (x as f64 + 0.5) / scale)) * scale;
            let black = (0.5 - far).clamp(0.0, 1.0);
            let all = (0.5 + 1.2 * scale - far).clamp(0.0, 1.0);
            bytes.extend([(255.0 * (all - black)).round() as u8; 3]);
            bytes.push((255.0 * all).round() as u8);
        }
    }
    let spot = if lines.is_empty() { [2; 2] } else { [12; 2] };
    (size, spot, bytes)
}
