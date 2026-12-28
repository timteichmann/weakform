//! Reading fonts in the TrueType format, which desktops provide.

use std::ops::Range;
use std::sync::Arc;

/// Points of a closed line in units of the font, with the first one not repeated.
type Contour = Vec<[f64; 2]>;

/// A font whose glyphs have outlines.
pub struct TrueType {
    data: Arc<Vec<u8>>,
    /// Where the outlines are, and where their positions are listed.
    outlines: Range<usize>,
    locations: usize,
    has_long_locations: bool,
    /// Where the widths are, and the number of them.
    widths: usize,
    width_count: usize,
    glyph_count: usize,
    characters: usize,
    /// Height of capital letters in units of the font.
    capital: f64,
    /// The width of the widest digit compared to the height of capital letters.
    pub digit_width: f64,
    /// 400 is usual, and larger numbers are bolder.
    pub weight: u16,
    pub is_slanted: bool,
}

struct Bytes<'a>(&'a [u8]);

impl Bytes<'_> {
    fn u8(&self, at: usize) -> Option<u8> {
        self.0.get(at).copied()
    }

    fn u16(&self, at: usize) -> Option<u16> {
        let bytes = self.0.get(at..)?.first_chunk()?;
        Some(u16::from_be_bytes(*bytes))
    }

    fn i16(&self, at: usize) -> Option<i16> {
        self.u16(at).map(u16::cast_signed)
    }

    fn u32(&self, at: usize) -> Option<usize> {
        let bytes = self.0.get(at..)?.first_chunk()?;
        Some(u32::from_be_bytes(*bytes) as usize)
    }
}

/// How many fonts a file contains.
pub fn count(data: &[u8]) -> usize {
    match data.starts_with(b"ttcf") {
        true => Bytes(data).u32(8).unwrap_or(0).min(256),
        false => 1,
    }
}

impl TrueType {
    /// Reads one of the fonts of a file. Those with other kinds of outlines are not
    /// supported.
    pub fn read(data: Arc<Vec<u8>>, index: usize) -> Option<Self> {
        let bytes = Bytes(&data);
        let start = match data.starts_with(b"ttcf") {
            true => bytes.u32(12 + 4 * index)?,
            false => 0,
        };
        let tables = usize::from(bytes.u16(start + 4)?);
        let table = |name: &[u8; 4]| {
            let mut entries = (0..tables).map(|i| start + 12 + 16 * i);
            let entry = entries.find(|&at| data.get(at..at + 4) == Some(name))?;
            let (from, length) = (bytes.u32(entry + 8)?, bytes.u32(entry + 12)?);
            Some(from..from.checked_add(length)?.min(data.len()))
        };
        let head = table(b"head")?.start;
        let characters = table(b"cmap")?.start;
        let list = (0..usize::from(bytes.u16(characters + 2)?)).filter_map(|i| {
            let at = characters + 4 + 8 * i;
            let place = characters + bytes.u32(at + 4)?;
            // All of Unicode is better than its first part.
            let rank = match (bytes.u16(at)?, bytes.u16(at + 2)?, bytes.u16(place)?) {
                (0 | 3, _, 12) => 2,
                (0, _, 4) | (3, 1, 4) => 1,
                _ => return None,
            };
            Some((rank, place))
        });
        let characters = list.max()?.1;
        let style = table(b"OS/2").map(|range| range.start);
        let mut font = TrueType {
            outlines: table(b"glyf")?,
            locations: table(b"loca")?.start,
            has_long_locations: bytes.u16(head + 50)? != 0,
            widths: table(b"hmtx")?.start,
            width_count: usize::from(bytes.u16(table(b"hhea")?.start + 34)?),
            glyph_count: usize::from(bytes.u16(table(b"maxp")?.start + 4)?),
            characters,
            capital: 0.0,
            digit_width: 0.0,
            weight: style.and_then(|at| bytes.u16(at + 4)).unwrap_or(400),
            is_slanted: style
                .and_then(|at| bytes.u16(at + 62))
                .is_some_and(|bits| bits & 1 != 0),
            data,
        };
        // The letter itself is more reliable than what the font says about it.
        let letter = font.outline(font.glyph('H')?);
        let heights = letter.iter().flatten().map(|point| point[1]);
        font.capital = heights.fold(0.0, f64::max);
        let digits = ('0'..='9').filter_map(|digit| font.glyph(digit));
        let widths = digits.map(|glyph| font.width(glyph));
        font.digit_width = widths.fold(0.0, f64::max);
        (font.capital > 0.0 && font.width_count > 0).then_some(font)
    }

    /// The number of the glyph for a character, if there is one.
    pub fn glyph(&self, character: char) -> Option<usize> {
        let bytes = Bytes(&self.data);
        let (at, code) = (self.characters, character as usize);
        let glyph = if bytes.u16(at)? == 12 {
            let (mut low, mut high) = (0, bytes.u32(at + 12)?);
            loop {
                if low >= high {
                    return None;
                }
                let middle = usize::midpoint(low, high);
                let group = at + 16 + 12 * middle;
                let (first, last) = (bytes.u32(group)?, bytes.u32(group + 4)?);
                if code < first {
                    high = middle;
                } else if code > last {
                    low = middle + 1;
                } else {
                    break bytes.u32(group + 8)? + code - first;
                }
            }
        } else {
            let size = usize::from(bytes.u16(at + 6)?);
            let ends = at + 14;
            let entry = |list: usize, i: usize| Some(usize::from(bytes.u16(list + 2 * i)?));
            let index = (0..size / 2).find(|&i| entry(ends, i).is_some_and(|end| end >= code))?;
            let starts = ends + size + 2;
            let (deltas, offsets) = (starts + size, starts + 2 * size);
            let (start, offset) = (entry(starts, index)?, entry(offsets, index)?);
            if code < start {
                return None;
            }
            let delta = entry(deltas, index)?;
            if offset == 0 {
                (code + delta) & 0xffff
            } else {
                let place = offsets + 2 * index + offset + 2 * (code - start);
                match usize::from(bytes.u16(place)?) {
                    0 => 0,
                    glyph => (glyph + delta) & 0xffff,
                }
            }
        };
        (glyph != 0 && glyph < self.glyph_count).then_some(glyph)
    }

    /// The width of a glyph compared to the height of capital letters.
    pub fn width(&self, glyph: usize) -> f64 {
        let index = glyph.min(self.width_count - 1);
        let width = Bytes(&self.data).u16(self.widths + 4 * index);
        (f64::from(width.unwrap_or(0)) / self.capital).min(8.0)
    }

    /// The outline of a glyph compared to the height of capital letters.
    pub fn shape(&self, glyph: usize) -> Vec<Contour> {
        /// Points that are further away belong to a broken glyph.
        const FURTHEST: f64 = 8.0;
        let mut outline = self.outline(glyph);
        let points = outline.iter_mut().flatten().flatten();
        points.for_each(|x| *x = (*x / self.capital).clamp(-FURTHEST, FURTHEST));
        outline
    }

    fn outline(&self, glyph: usize) -> Vec<Contour> {
        /// No font nests glyphs deeper, unless it is broken.
        const DEEPEST: usize = 6;
        let mut contours = Vec::new();
        // What is missing at the end of a broken glyph is left out.
        let _ = self.add_outline(glyph, DEEPEST, &mut contours);
        contours
    }

    fn add_outline(&self, glyph: usize, depth: usize, contours: &mut Vec<Contour>) -> Option<()> {
        let bytes = Bytes(&self.data);
        let location = |index: usize| match self.has_long_locations {
            true => bytes.u32(self.locations + 4 * index),
            false => Some(2 * usize::from(bytes.u16(self.locations + 2 * index)?)),
        };
        let (from, to) = (location(glyph)?, location(glyph + 1)?);
        if to <= from || depth == 0 {
            return None;
        }
        let at = self.outlines.start.checked_add(from)?;
        let count = bytes.i16(at)?;
        match usize::try_from(count) {
            Ok(count) => self.add_simple(at + 10, count, contours),
            Err(_) => self.add_parts(at + 10, depth, contours),
        }
    }

    /// Adds a glyph that consists of others.
    fn add_parts(&self, mut at: usize, depth: usize, contours: &mut Vec<Contour>) -> Option<()> {
        let bytes = Bytes(&self.data);
        loop {
            let (flags, glyph) = (bytes.u16(at)?, usize::from(bytes.u16(at + 2)?));
            let has = |bit: u16| flags & bit != 0;
            at += 4;
            let offset = if has(1) {
                at += 4;
                [bytes.i16(at - 4)?, bytes.i16(at - 2)?]
            } else {
                at += 2;
                [bytes.u8(at - 2)?, bytes.u8(at - 1)?].map(|x| i16::from(x.cast_signed()))
            };
            let mut factor = || {
                at += 2;
                Some(f64::from(bytes.i16(at - 2)?) / f64::from(1 << 14))
            };
            let [a, b, c, d] = if has(8) {
                let scale = factor()?;
                [scale, 0.0, 0.0, scale]
            } else if has(0x40) {
                [factor()?, 0.0, 0.0, factor()?]
            } else if has(0x80) {
                [factor()?, factor()?, factor()?, factor()?]
            } else {
                [1.0, 0.0, 0.0, 1.0]
            };
            // Offsets may also be numbers of points that have to meet, which is rare.
            let [dx, dy] = if has(2) {
                offset.map(f64::from)
            } else {
                [0.0; 2]
            };
            let first = contours.len();
            let _ = self.add_outline(glyph, depth - 1, contours);
            for [x, y] in contours[first..].iter_mut().flatten() {
                (*x, *y) = (a * *x + c * *y + dx, b * *x + d * *y + dy);
            }
            if !has(0x20) {
                return Some(());
            }
        }
    }

    fn add_simple(&self, at: usize, count: usize, contours: &mut Vec<Contour>) -> Option<()> {
        const IS_ON: u8 = 1;
        const REPEATS: u8 = 8;
        let bytes = Bytes(&self.data);
        let ends: Option<Vec<usize>> = (0..count)
            .map(|i| Some(usize::from(bytes.u16(at + 2 * i)?) + 1))
            .collect();
        let ends = ends?;
        let points = *ends.iter().max()?;
        let mut at = at + 2 * count;
        at += 2 + usize::from(bytes.u16(at)?);
        let mut flags = Vec::with_capacity(points);
        while flags.len() < points {
            let flag = bytes.u8(at)?;
            at += 1;
            let mut times = 1;
            if flag & REPEATS != 0 {
                times += usize::from(bytes.u8(at)?);
                at += 1;
            }
            flags.extend(std::iter::repeat_n(flag, times));
        }
        // Each coordinate is given by its distance from the last one, in one or two bytes.
        let mut coordinates = |short: u8, same: u8| -> Option<Vec<f64>> {
            let mut value = 0;
            let list = flags[..points].iter().map(|flag| {
                if flag & short != 0 {
                    let part = i32::from(bytes.u8(at)?);
                    at += 1;
                    value += if flag & same != 0 { part } else { -part };
                } else if flag & same == 0 {
                    value += i32::from(bytes.i16(at)?);
                    at += 2;
                }
                Some(f64::from(value))
            });
            list.collect()
        };
        let (across, up) = (coordinates(2, 16)?, coordinates(4, 32)?);
        let mut start = 0;
        for end in ends {
            let range = start..end.max(start);
            start = range.end;
            let points: Vec<([f64; 2], bool)> = range
                .map(|i| ([across[i], up[i]], flags[i] & IS_ON != 0))
                .collect();
            contours.push(flattened(&points));
        }
        Some(())
    }
}

/// Replaces the curves of a closed line by short lines. Points that are not on the line
/// pull it towards them.
fn flattened(points: &[([f64; 2], bool)]) -> Contour {
    const STEPS: usize = 8;
    let middle = |a: [f64; 2], b: [f64; 2]| [f64::midpoint(a[0], b[0]), f64::midpoint(a[1], b[1])];
    let count = points.len();
    if count < 2 {
        return Vec::new();
    }
    // Two such points in a row have one on the line between them.
    let mut whole = Vec::with_capacity(2 * count);
    for (index, &(point, is_on)) in points.iter().enumerate() {
        whole.push((point, is_on));
        let (next, is_next_on) = points[(index + 1) % count];
        if !is_on && !is_next_on {
            whole.push((middle(point, next), true));
        }
    }
    let first = whole.iter().position(|(_, is_on)| *is_on).unwrap_or(0);
    whole.rotate_left(first);
    whole.push(whole[0]);
    let mut contour = Vec::new();
    let mut index = 0;
    while index + 1 < whole.len() {
        let (start, _) = whole[index];
        contour.push(start);
        let (next, is_on) = whole[index + 1];
        if is_on {
            index += 1;
            continue;
        }
        let (end, _) = whole[(index + 2) % whole.len()];
        contour.extend((1..STEPS).map(|step| {
            let t = step as f64 / STEPS as f64;
            [0, 1].map(|i| {
                let (a, b) = (
                    start[i] + t * (next[i] - start[i]),
                    next[i] + t * (end[i] - next[i]),
                );
                a + t * (b - a)
            })
        }));
        index += 2;
    }
    contour
}
