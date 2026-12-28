//! Text of all kinds. Fonts of the desktop can be used instead of the built-in one.

use std::sync::OnceLock;

use crate::font::{STROKE_WIDTH, stroke_width_of, strokes_of};
use crate::truetype::TrueType;

/// What a text is for.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Face {
    Normal,
    /// Titles and what is important
    Strong,
    /// Characters of the same width, if there is a font with them
    Code,
}

/// Fonts for each kind of text. Missing ones are replaced.
#[derive(Default)]
pub struct Fonts {
    pub normal: Option<TrueType>,
    pub strong: Option<TrueType>,
    pub code: Option<TrueType>,
}

static FONTS: OnceLock<Fonts> = OnceLock::new();

/// Uses other fonts from now on. This has to happen before any text is drawn.
pub fn set_fonts(fonts: Fonts) {
    // Texts that are measured already keep their font.
    let _ = FONTS.set(fonts);
}

/// How the outline of a character is made: a font that has it, and whether it has to be made
/// bolder.
fn font(face: Face, character: char) -> Option<(&'static TrueType, bool)> {
    let fonts = FONTS.get()?;
    let normal = fonts.normal.as_ref();
    let (own, is_bolder) = match face {
        Face::Normal => (None, false),
        Face::Strong => (fonts.strong.as_ref(), true),
        Face::Code => (fonts.code.as_ref(), false),
    };
    match own.filter(|own| own.glyph(character).is_some()) {
        Some(own) => Some((own, false)),
        None => Some((normal?, is_bolder)),
    }
}

/// How much bolder letters are that have no font of their own, compared to their height.
const BOLDER: f64 = 0.05;

/// The room for a glyph. That of all digits is the same, so that numbers do not move what
/// follows them when they change.
fn advance(font: &TrueType, glyph: usize, character: char) -> f64 {
    match character.is_ascii_digit() {
        true => font.digit_width,
        false => font.width(glyph),
    }
}

fn character_width(character: char, height: f64, face: Face) -> f64 {
    let outline = font(face, character).and_then(|(font, is_bolder)| {
        let glyph = font.glyph(character)?;
        let more = if is_bolder { BOLDER } else { 0.0 };
        Some(advance(font, glyph, character) + more)
    });
    height * outline.unwrap_or_else(|| stroke_width_of(character))
}

/// The width of a text whose capital letters have the given height.
pub fn text_width(text: &str, height: f64, face: Face) -> f64 {
    let widths = text.chars().map(|c| character_width(c, height, face));
    widths.sum()
}

/// How much of each pixel a character covers.
pub struct Stencil {
    /// The first column and row, from the start of the character and from half of the
    /// height of capital letters.
    pub left: i64,
    pub top: i64,
    pub width: usize,
    /// Parts of 255 in rows.
    pub cover: Vec<u8>,
}

/// Draws a character that begins at a fraction of a pixel, with capital letters of a
/// height in pixels.
pub fn stencil(character: char, height: f64, fraction: f64, face: Face) -> Stencil {
    let outline = font(face, character).and_then(|(font, is_bolder)| {
        let glyph = font.glyph(character)?;
        // In the middle of its room
        let space = (advance(font, glyph, character) - font.width(glyph)) / 2.0;
        Some((font.shape(glyph), space, is_bolder))
    });
    let Some((shape, space, is_bolder)) = outline else {
        return stroke_stencil(character, height, fraction, face);
    };
    // The lower edge of capital letters is between two rows, so that it is sharp.
    let base = (height / 2.0).round();
    let lines: Vec<Vec<[f64; 2]>> = shape
        .iter()
        .map(|contour| {
            let place = |&[x, y]: &[f64; 2]| [fraction + (space + x) * height, base - y * height];
            contour.iter().map(place).collect()
        })
        .collect();
    let mut limits = [[f64::INFINITY; 2], [f64::NEG_INFINITY; 2]];
    for point in lines.iter().flatten() {
        for i in 0..2 {
            limits[0][i] = limits[0][i].min(point[i]);
            limits[1][i] = limits[1][i].max(point[i]);
        }
    }
    if limits[0][0] > limits[1][0] {
        return Stencil {
            left: 0,
            top: 0,
            width: 1,
            cover: Vec::new(),
        };
    }
    let shift = if is_bolder { BOLDER * height } else { 0.0 };
    let [left, top] = limits[0].map(|x| x.floor() as i64 - 1);
    let right = (limits[1][0] + shift).ceil() as i64 + 1;
    let bottom = limits[1][1].ceil() as i64 + 1;
    let size = [(right - left) as usize, (bottom - top) as usize];
    let filled = |offset: f64| {
        let origin = [left as f64 - offset, top as f64];
        filled(&lines, origin, size)
    };
    let mut cover = filled(0.0);
    if is_bolder {
        for part in [0.5, 1.0] {
            let moved = filled(part * shift);
            let pairs = cover.iter_mut().zip(moved);
            pairs.for_each(|(cover, moved)| *cover = cover.max(moved));
        }
    }
    let cover = cover.into_iter().map(|part| (part * 255.0).round() as u8);
    Stencil {
        left,
        top,
        width: size[0],
        cover: cover.collect(),
    }
}

/// Which part of each pixel lies inside of closed lines.
fn filled(contours: &[Vec<[f64; 2]>], origin: [f64; 2], [width, height]: [usize; 2]) -> Vec<f64> {
    // Each line changes the cover of all pixels to its right. The changes are collected
    // first and then added up along each row.
    let row_length = width + 2;
    let mut changes = vec![0.0; row_length * height];
    for contour in contours {
        for (index, start) in contour.iter().enumerate() {
            let end = contour[(index + 1) % contour.len()];
            let [a, b] = [*start, end].map(|p| [p[0] - origin[0], p[1] - origin[1]]);
            if a[1] == b[1] {
                continue;
            }
            let (sign, a, b) = if a[1] < b[1] {
                (1.0, a, b)
            } else {
                (-1.0, b, a)
            };
            let slope = (b[0] - a[0]) / (b[1] - a[1]);
            let first = a[1].max(0.0) as usize;
            let last = (b[1].ceil().max(0.0) as usize).min(height);
            for row in first..last {
                let top = a[1].max(row as f64);
                let bottom = b[1].min(row as f64 + 1.0);
                let part = bottom - top;
                if part <= 0.0 {
                    continue;
                }
                let ends = [top, bottom].map(|y| a[0] + (y - a[1]) * slope);
                let limit = |x: f64| x.clamp(0.0, width as f64);
                let (low, high) = (limit(ends[0].min(ends[1])), limit(ends[0].max(ends[1])));
                let line = &mut changes[row * row_length..][..row_length];
                // How much lies to the right of the line within the pixels before `x`
                let area = |x: f64| {
                    if x <= low {
                        0.0
                    } else if x >= high {
                        x - f64::midpoint(low, high)
                    } else {
                        (x - low).powi(2) / (2.0 * (high - low))
                    }
                };
                let mut before = 0.0;
                let mut last_cover = 0.0;
                let columns = low as usize..(high.ceil() as usize + 1).min(row_length);
                for (change, column) in line[columns.clone()].iter_mut().zip(columns) {
                    let until = area(column as f64 + 1.0);
                    let cover = until - before;
                    *change += sign * part * (cover - last_cover);
                    (before, last_cover) = (until, cover);
                }
            }
        }
    }
    let rows = changes.chunks_exact(row_length).flat_map(|line| {
        let mut sum = 0.0;
        line[..width].iter().map(move |change: &f64| {
            sum += change;
            sum.abs().min(1.0)
        })
    });
    rows.collect()
}

fn stroke_stencil(character: char, height: f64, fraction: f64, face: Face) -> Stencil {
    // Small text is easier to read with strokes of at least one pixel.
    let factor = if face == Face::Strong { 1.4 } else { 1.0 };
    let radius = (height * STROKE_WIDTH).max(1.0) * factor / 2.0;
    let strokes = strokes_of(character, [fraction, 0.0], height);
    let (left, top) = (-2, -(height as i64) - 2);
    let width = (height * stroke_width_of(character)) as usize + 5;
    let rows = 2 * (height as usize + 3);
    let mut cover = Vec::with_capacity(width * rows);
    for row in 0..rows as i64 {
        for column in 0..width as i64 {
            let center = [(left + column) as f64 + 0.5, (top + row) as f64 + 0.5];
            let nearest = strokes.iter().map(|&stroke| distance(center, stroke));
            let nearest = nearest.fold(f64::INFINITY, f64::min);
            cover.push(((radius + 0.5 - nearest).clamp(0.0, 1.0) * 255.0) as u8);
        }
    }
    Stencil {
        left,
        top,
        width,
        cover,
    }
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

#[cfg(test)]
mod tests {
    use std::sync::Arc;

    use super::*;

    /// A font with a square of 1000 units for the letter H and the same, moved by 500 and
    /// half as large, with a round hole, for the letter I.
    fn font() -> Vec<u8> {
        let words = |list: &[i32]| -> Vec<u8> {
            list.iter()
                .flat_map(|x| (*x as u16).to_be_bytes())
                .collect()
        };
        // The end of the only line, no program, flags and distances of the points
        let mut square = words(&[1, 0, 0, 1000, 1000, 3, 0]);
        square.extend([1; 4]);
        square.extend(words(&[0, 0, 1000, 0, 0, 1000, 0, -1000]));
        // A circle of four curves whose corners are not on the line
        let mut hole = words(&[1, 0, 0, 1000, 1000, 3, 0]);
        hole.extend([0; 4]);
        hole.extend(words(&[250, 500, 0, -500, 250, 0, 500, 0]));
        let half = 1 << 13;
        let mut both = words(&[-1, 0, 0, 0, 0, 0x2b, 1, 500, 0, half, 0x0b, 2, 500, 0, half]);
        both.extend([0; 2]);
        let glyphs = [square, hole, both];
        let mut locations = vec![0, 0];
        for glyph in &glyphs {
            assert_eq!(glyph.len() % 2, 0);
            locations.push(locations.last().unwrap() + glyph.len() as i32 / 2);
        }
        let mut head = vec![0; 27];
        head[25] = 0;
        let mut hhea = vec![0; 18];
        hhea[17] = 1;
        // One segment for both letters, and the one at the end
        let segments = [
            4, 40, 0, 4, 0, 0, 0, 0x49, 0xffff, 0, 0x48, 0xffff, 0, 1, 4, 0, 1, 3,
        ];
        let characters = [&[0, 1, 3, 1, 0, 12], &segments[..]].concat();
        let tables: [(&[u8; 4], Vec<u8>); 7] = [
            (b"cmap", words(&characters)),
            (b"glyf", glyphs.concat()),
            (b"head", words(&head)),
            (b"hhea", words(&hhea)),
            (b"hmtx", words(&[1200, 0])),
            (b"loca", words(&locations)),
            (b"maxp", words(&[0, 1, 4])),
        ];
        let mut file = words(&[1, 0, tables.len() as i32, 0, 0, 0]);
        let mut place = file.len() + 16 * tables.len();
        for (name, table) in &tables {
            file.extend(*name);
            for value in [0, place, table.len()] {
                file.extend((value as u32).to_be_bytes());
            }
            place += table.len();
        }
        file.extend(tables.into_iter().flat_map(|(_, table)| table));
        file
    }

    #[test]
    fn damaged_fonts_do_no_harm() {
        let file = font();
        let check = |file: Vec<u8>| {
            let Some(font) = TrueType::read(Arc::new(file), 0) else {
                return;
            };
            for glyph in "HI".chars().filter_map(|letter| font.glyph(letter)) {
                assert!(font.width(glyph) <= 8.0);
                let shape = font.shape(glyph);
                assert!(shape.iter().flatten().flatten().all(|x| x.abs() <= 8.0));
            }
        };
        for place in 0..file.len() {
            check(file[..place].to_vec());
            for value in [0, 1, 7, 0x7f, 0x80, 0xff] {
                let mut damaged = file.clone();
                damaged[place] = value;
                check(damaged);
            }
        }
    }

    #[test]
    fn glyphs_of_a_font_are_filled() {
        let file = font();
        let font = TrueType::read(Arc::new(file.clone()), 0).unwrap();
        assert_eq!(font.glyph('J'), None);
        assert_eq!(font.width(font.glyph('H').unwrap()), 1.2);
        let area = |character: char| {
            let mut shape = font.shape(font.glyph(character).unwrap());
            shape
                .iter_mut()
                .flatten()
                .flatten()
                .for_each(|x| *x *= 100.0);
            let cover = filled(&shape, [-0.3, -0.6], [120, 120]);
            assert!(cover.iter().all(|cover| (0.0..=1.0).contains(cover)));
            cover.iter().sum::<f64>()
        };
        assert!((area('H') - 1e4).abs() < 1e-6);
        // Parabolas between the middles of the sides leave 5/6 of the square between the
        // middles and the corners, and there are lines instead of curves.
        let hole = 2500.0 * 0.25 * 5.0 / 6.0;
        assert!(
            (area('I') - (2500.0 - hole)).abs() < 0.01 * hole,
            "{}",
            area('I')
        );
        // A file that is damaged does no harm.
        for end in 0..file.len() {
            if let Some(font) = TrueType::read(Arc::new(file[..end].to_vec()), 0) {
                font.shape(3);
            }
        }
    }
}
