//! Text made of strokes.

use std::sync::OnceLock;

/// Characters with the width of their strokes and a path: `m` moves to a point, `l` draws
/// lines to points, and `a` an arc given by its center, both radii and the angles in degrees
/// at which it starts and ends, to which a line leads from the last point.
///
/// Capital letters are 10 high and small ones 7, above a baseline at 0.
const GLYPHS: &[(char, f64, &str)] = &[
    (
        '0',
        6.0,
        "m 0 7 a 3 7 3 3 180 0 l 6 3 a 3 3 3 3 0 -180 l 0 7",
    ),
    ('1', 6.0, "m 1 8 l 3.6 10 3.6 0"),
    ('2', 6.0, "a 3 7.1 2.9 2.9 165 -30 l 0 0 6 0"),
    (
        '3',
        6.0,
        "a 2.9 7.5 2.6 2.5 150 -90 a 2.9 2.5 3 2.5 90 -150",
    ),
    ('4', 6.0, "m 4.6 0 l 4.6 10 0 3 6.2 3"),
    (
        '5',
        6.0,
        "m 5.4 10 l 1 10 0.6 5.4 a 2.9 3.1 3.1 3.1 130 -150",
    ),
    ('6', 6.0, "m 4.8 10 a 4.8 3 4.8 7 90 180 a 3 3 3 3 180 -180"),
    ('7', 6.0, "m 0 10 l 6 10 2.2 0"),
    ('8', 6.0, "a 3 7.6 2.5 2.4 -90 270 a 3 2.6 3 2.6 90 -270"),
    ('9', 6.0, "m 1.2 0 a 1.2 7 4.8 7 -90 0 a 3 7 3 3 0 360"),
    ('A', 7.0, "m 0 0 l 3.5 10 7 0 m 1.15 3.3 l 5.85 3.3"),
    (
        'B',
        6.0,
        "m 3.4 5.2 l 0 5.2 m 0 0 l 0 10 3.4 10 a 3.4 7.6 2.3 2.4 90 -90 a 3.4 2.6 2.6 2.6 90 -90 l 0 0",
    ),
    (
        'C',
        6.5,
        "a 3.4 6.6 3.4 3.4 25 180 l 0 3.4 a 3.4 3.4 3.4 3.4 180 335",
    ),
    (
        'D',
        6.6,
        "m 0 0 l 0 10 2.6 10 a 2.6 6 4 4 90 0 l 6.6 4 a 2.6 4 4 4 0 -90 l 0 0",
    ),
    ('E', 5.4, "m 5.4 10 l 0 10 0 0 5.4 0 m 0 5.2 l 4.6 5.2"),
    ('F', 5.2, "m 5.2 10 l 0 10 0 0 m 0 5 l 4.6 5"),
    (
        'G',
        6.8,
        "a 3.4 6.6 3.4 3.4 25 180 l 0 3.4 a 3.4 3.4 3.4 3.4 180 360 l 6.8 4.8 3.8 4.8",
    ),
    ('H', 6.6, "m 0 0 l 0 10 m 6.6 0 l 6.6 10 m 0 5.2 l 6.6 5.2"),
    ('I', 0.0, "m 0 0 l 0 10"),
    ('J', 4.4, "m 4.4 10 l 4.4 2.6 a 1.9 2.6 2.5 2.6 0 -140"),
    ('K', 6.0, "m 0 0 l 0 10 m 6 10 l 0 3.8 m 2.2 6.1 l 6.2 0"),
    ('L', 5.0, "m 0 10 l 0 0 5 0"),
    ('M', 8.0, "m 0 0 l 0 10 4 3.5 8 10 8 0"),
    ('N', 6.8, "m 0 0 l 0 10 6.8 0 6.8 10"),
    (
        'O',
        7.0,
        "m 0 6.5 a 3.5 6.5 3.5 3.5 180 0 l 7 3.5 a 3.5 3.5 3.5 3.5 0 -180 l 0 6.5",
    ),
    (
        'P',
        6.2,
        "m 0 0 l 0 10 3.4 10 a 3.4 7.2 2.8 2.8 90 -90 l 0 4.4",
    ),
    (
        'Q',
        7.0,
        "m 0 6.5 a 3.5 6.5 3.5 3.5 180 0 l 7 3.5 a 3.5 3.5 3.5 3.5 0 -180 l 0 6.5 m 4.4 2.4 l 7.2 -0.8",
    ),
    (
        'R',
        6.2,
        "m 0 0 l 0 10 3.4 10 a 3.4 7.2 2.8 2.8 90 -90 l 0 4.4 m 3.2 4.4 l 6.2 0",
    ),
    ('S', 6.0, "a 3 7.5 2.7 2.5 30 270 a 3 2.5 3 2.5 90 -150"),
    ('T', 6.6, "m 0 10 l 6.6 10 m 3.3 10 l 3.3 0"),
    (
        'U',
        6.6,
        "m 0 10 l 0 3.3 a 3.3 3.3 3.3 3.3 180 360 l 6.6 10",
    ),
    ('V', 7.0, "m 0 10 l 3.5 0 7 10"),
    ('W', 9.6, "m 0 10 l 2.4 0 4.8 8 7.2 0 9.6 10"),
    ('X', 6.4, "m 0 0 l 6.4 10 m 0 10 l 6.4 0"),
    ('Y', 6.6, "m 0 10 l 3.3 4.8 6.6 10 m 3.3 4.8 l 3.3 0"),
    ('Z', 6.0, "m 0 10 l 6 10 0 0 6 0"),
    (
        'a',
        5.2,
        "m 5.2 7 l 5.2 0 m 5.2 3.5 a 2.6 3.5 2.6 3.5 0 360",
    ),
    ('b', 5.4, "m 0 10 l 0 0 m 0 3.5 a 2.7 3.5 2.7 3.5 180 -180"),
    ('c', 4.7, "a 2.8 3.5 2.8 3.5 45 315"),
    (
        'd',
        5.3,
        "m 5.3 10 l 5.3 0 m 5.3 3.5 a 2.65 3.5 2.65 3.5 0 360",
    ),
    (
        'e',
        5.3,
        "m 0.1 3.6 l 5.3 3.6 a 2.65 3.6 2.65 3.4 0 180 a 2.65 3.4 2.65 3.4 180 320",
    ),
    ('f', 3.3, "a 3.2 8 1.9 2 80 180 l 1.3 0 m 0 7 l 3.3 7"),
    (
        'g',
        5.2,
        "m 5.2 7 l 5.2 -0.6 a 2.6 -0.6 2.6 2.4 0 -150 m 5.2 3.5 a 2.6 3.5 2.6 3.5 0 360",
    ),
    (
        'h',
        5.0,
        "m 0 10 l 0 0 m 0 4.4 a 2.5 4.4 2.5 2.6 180 0 l 5 0",
    ),
    ('i', 0.0, "m 0 7 l 0 0 m 0 9.7 l 0 9.8"),
    (
        'j',
        1.4,
        "m 1.4 7 l 1.4 -1 a -0.2 -1 1.6 2 0 -90 m 1.4 9.7 l 1.4 9.8",
    ),
    ('k', 4.7, "m 0 10 l 0 0 m 4.4 7 l 0 2.8 m 1.6 4.3 l 4.7 0"),
    ('l', 1.4, "m 0 10 l 0 1.5 a 1.5 1.5 1.5 1.5 180 270"),
    (
        'm',
        8.0,
        "m 0 7 l 0 0 m 0 4.8 a 2 4.8 2 2.2 180 0 l 4 0 m 4 4.8 a 6 4.8 2 2.2 180 0 l 8 0",
    ),
    (
        'n',
        5.0,
        "m 0 7 l 0 0 m 0 4.4 a 2.5 4.4 2.5 2.6 180 0 l 5 0",
    ),
    ('o', 5.6, "a 2.8 3.5 2.8 3.5 0 360"),
    ('p', 5.4, "m 0 7 l 0 -3 m 0 3.5 a 2.7 3.5 2.7 3.5 180 -180"),
    (
        'q',
        5.2,
        "m 5.2 7 l 5.2 -3 m 5.2 3.5 a 2.6 3.5 2.6 3.5 0 360",
    ),
    ('r', 3.2, "m 0 7 l 0 0 m 0 4.2 a 2.6 4.2 2.6 2.8 180 75"),
    (
        's',
        4.4,
        "a 2.2 5.25 2 1.75 30 270 a 2.2 1.75 2.3 1.75 90 -150",
    ),
    (
        't',
        3.3,
        "m 1.3 9.4 l 1.3 1.7 a 3 1.7 1.7 1.7 180 270 m 0 7 l 3.3 7",
    ),
    (
        'u',
        5.0,
        "m 0 7 l 0 2.6 a 2.5 2.6 2.5 2.6 180 360 m 5 7 l 5 0",
    ),
    ('v', 5.2, "m 0 7 l 2.6 0 5.2 7"),
    ('w', 7.6, "m 0 7 l 1.9 0 3.8 5.8 5.7 0 7.6 7"),
    ('x', 4.8, "m 0 0 l 4.8 7 m 0 7 l 4.8 0"),
    ('y', 5.2, "m 0 7 l 2.7 0 m 5.2 7 l 1.6 -3"),
    ('z', 4.6, "m 0 7 l 4.6 7 0 0 4.6 0"),
    (
        'ß',
        5.4,
        "m 0 0 l 0 7.6 a 2.4 7.6 2.4 2.4 180 0 a 2.4 7.4 2.4 2 0 -90 a 2.4 2.7 3 2.7 90 -110",
    ),
    (' ', 1.6, ""),
    ('!', 0.0, "m 0 10 l 0 3 m 0 0 l 0 0.1"),
    ('"', 2.2, "m 0 10 l 0 7.4 m 2.2 10 l 2.2 7.4"),
    (
        '#',
        6.4,
        "m 1.2 0 l 2.6 10 m 4 0 l 5.4 10 m 0 3.2 l 6 3.2 m 0.6 6.8 l 6.6 6.8",
    ),
    (
        '$',
        6.0,
        "a 3 7.1 2.7 2.1 30 270 a 3 2.8 3 2.2 90 -150 m 3 11 l 3 -1",
    ),
    (
        '%',
        8.0,
        "a 1.8 7.8 1.8 2.2 0 360 m 7 10 l 1 0 a 6.2 2.2 1.8 2.2 0 360",
    ),
    (
        '&',
        7.0,
        "m 7 0 l 1.5 6.4 a 2.8 7.9 1.9 2.1 210 -30 l 1 4.6 a 2.6 2.6 2.6 2.6 130 310 l 6.6 4.8",
    ),
    ('\'', 0.0, "m 0 10 l 0 7.4"),
    ('(', 2.2, "a 4.6 4.4 4.6 7 120 240"),
    (')', 2.2, "a -2.4 4.4 4.6 7 60 -60"),
    (
        '*',
        4.6,
        "m 2.3 9.8 l 2.3 5 m 0.2 8.6 l 4.4 6.2 m 4.4 8.6 l 0.2 6.2",
    ),
    ('+', 5.6, "m 2.8 1.4 l 2.8 7 m 0 4.2 l 5.6 4.2"),
    (',', 0.8, "m 0.7 0.3 l 0 -2"),
    ('-', 3.6, "m 0 4.2 l 3.6 4.2"),
    ('.', 0.0, "m 0 0 l 0 0.1"),
    ('/', 4.4, "m 0 -1 l 4.4 10.6"),
    (':', 0.0, "m 0 0 l 0 0.1 m 0 5.8 l 0 5.9"),
    (';', 0.8, "m 0.7 0.3 l 0 -2 m 0.7 5.8 l 0.7 5.9"),
    ('<', 5.0, "m 5 7.4 l 0 4.2 5 1"),
    ('=', 5.6, "m 0 5.8 l 5.6 5.8 m 0 2.6 l 5.6 2.6"),
    ('>', 5.0, "m 0 7.4 l 5 4.2 0 1"),
    (
        '?',
        5.0,
        "a 2.5 7.5 2.5 2.5 165 -40 a 5 3.4 2.5 2.4 130 180 l 2.5 3 m 2.5 0 l 2.5 0.1",
    ),
    (
        '@',
        9.0,
        "a 4.6 4 1.9 2.3 0 360 m 6.6 6.2 l 6.5 2.8 a 7.75 2.9 1.25 1.4 180 350 l 9 4 a 4.5 4 4.5 5 0 310",
    ),
    ('[', 2.0, "m 2 11 l 0 11 0 -2 2 -2"),
    ('\\', 4.4, "m 0 10.6 l 4.4 -1"),
    (']', 2.0, "m 0 11 l 2 11 2 -2 0 -2"),
    ('^', 4.6, "m 0 6.8 l 2.3 10 4.6 6.8"),
    ('_', 5.6, "m 0 -1.6 l 5.6 -1.6"),
    ('`', 1.4, "m 0 10 l 1.4 8.4"),
    (
        '{',
        2.6,
        "m 2.6 11 a 2.6 9.4 1.4 1.6 90 180 l 1.2 6 0 4.5 1.2 3 1.2 -0.4 a 2.6 -0.4 1.4 1.6 180 270",
    ),
    ('|', 0.0, "m 0 11 l 0 -2"),
    (
        '}',
        2.6,
        "m 0 11 a 0 9.4 1.4 1.6 90 0 l 1.4 6 2.6 4.5 1.4 3 1.4 -0.4 a 0 -0.4 1.4 1.6 0 -90",
    ),
    (
        '~',
        5.6,
        "m 0 3.6 a 1.4 3.6 1.4 1.3 180 0 a 4.2 3.6 1.4 1.3 180 360",
    ),
    ('°', 2.8, "a 1.4 8.6 1.4 1.4 0 360"),
    ('²', 3.2, "a 1.6 8.6 1.5 1.5 165 -30 l 0 5 3.2 5"),
    (
        '³',
        3.2,
        "a 1.5 8.8 1.4 1.3 150 -90 a 1.5 6.2 1.6 1.3 90 -150",
    ),
    (
        'µ',
        5.0,
        "m 0 7 l 0 -3 m 0 2.6 a 2.5 2.6 2.5 2.6 180 360 m 5 7 l 5 0",
    ),
    ('×', 4.6, "m 0 1.9 l 4.6 6.5 m 0 6.5 l 4.6 1.9"),
    ('·', 0.0, "m 0 4.2 l 0 4.3"),
    ('−', 5.6, "m 0 4.2 l 5.6 4.2"),
    ('–', 5.6, "m 0 4.2 l 5.6 4.2"),
    (
        '±',
        5.6,
        "m 2.8 2.6 l 2.8 8 m 0 5.3 l 5.6 5.3 m 0 0.4 l 5.6 0.4",
    ),
    ('…', 6.0, "m 0 0 l 0 0.1 m 3 0 l 3 0.1 m 6 0 l 6 0.1"),
    ('→', 8.0, "m 0 4.2 l 8 4.2 m 5 7 l 8 4.2 5 1.4"),
    ('∠', 6.5, "m 6 8.5 l 0 0 6.5 0"),
];

/// Letters with two dots above.
const DOTTED: [(char, char); 6] = [
    ('ä', 'a'),
    ('ö', 'o'),
    ('ü', 'u'),
    ('Ä', 'A'),
    ('Ö', 'O'),
    ('Ü', 'U'),
];

/// Height of capital letters in the units of the paths.
const CAPITAL: f64 = 10.0;
/// Space between the strokes of neighboring characters.
const GAP: f64 = 2.6;
/// Largest angle between two points of an arc in degrees.
const ARC_STEP: f64 = 22.5;

/// Width of the strokes compared to the height of capital letters.
pub const STROKE_WIDTH: f64 = 0.135;

/// A line between two points.
pub type Stroke = [[f64; 2]; 2];

struct Glyph {
    width: f64,
    strokes: Vec<Stroke>,
}

impl Glyph {
    fn new(width: f64, path: &str) -> Self {
        let mut strokes = Vec::new();
        let mut last: Option<[f64; 2]> = None;
        let mut words = path.split(' ').filter(|word| !word.is_empty()).peekable();
        while let Some(command) = words.next() {
            let mut numbers = Vec::new();
            while let Some(number) = words.peek().and_then(|word| word.parse::<f64>().ok()) {
                numbers.push(number);
                words.next();
            }
            let points: Vec<[f64; 2]> = match (command, &numbers[..]) {
                ("a", &[x, y, width, height, from, to]) => {
                    let steps = ((to - from).abs() / ARC_STEP).ceil();
                    let place = |step: usize| {
                        let angle = from + (to - from) * step as f64 / steps;
                        let (sin, cos) = angle.to_radians().sin_cos();
                        [x + width * cos, y + height * sin]
                    };
                    (0..=steps as usize).map(place).collect()
                }
                ("m", &[x, y]) => {
                    last = None;
                    vec![[x, y]]
                }
                _ => numbers.as_chunks::<2>().0.to_vec(),
            };
            for point in points {
                if let Some(last) = last.filter(|&last| last != point) {
                    strokes.push([last, point]);
                }
                last = Some(point);
            }
        }
        Glyph { width, strokes }
    }

    /// The glyph of a character, or that of a question mark.
    fn of(character: char) -> &'static Glyph {
        /// Characters below this are found by their number.
        const COMMON: usize = 128;
        type Table = (Vec<Option<usize>>, Vec<(char, Glyph)>);
        static TABLE: OnceLock<Table> = OnceLock::new();
        let (common, glyphs) = TABLE.get_or_init(|| {
            let mut glyphs: Vec<(char, Glyph)> = GLYPHS
                .iter()
                .map(|&(character, width, path)| (character, Glyph::new(width, path)))
                .collect();
            for (dotted, base) in DOTTED {
                let &(_, width, path) = GLYPHS
                    .iter()
                    .find(|(character, ..)| *character == base)
                    .expect("the letter without dots exists");
                let height = if base.is_uppercase() { 12.4 } else { 9.6 };
                let dots = [-1.3, 1.3].map(|side| {
                    let x = width / 2.0 + side;
                    format!(" m {x} {height} l {x} {}", height + 0.1)
                });
                glyphs.push((
                    dotted,
                    Glyph::new(width, &(path.to_owned() + &dots.concat())),
                ));
            }
            let mut common = vec![None; COMMON];
            for (index, (character, _)) in glyphs.iter().enumerate() {
                if let Some(place) = common.get_mut(*character as usize) {
                    *place = Some(index);
                }
            }
            (common, glyphs)
        });
        let index = match common.get(character as usize) {
            Some(index) => *index,
            None => glyphs.iter().position(|(other, _)| *other == character),
        };
        let index = index.or(common['?' as usize]).expect("this one exists");
        &glyphs[index].1
    }
}

/// The width of a character whose capital letters have the height 1.
pub fn stroke_width_of(character: char) -> f64 {
    (room_of(character) + GAP) / CAPITAL
}

/// The width of a character. All digits have that of the widest one.
fn room_of(character: char) -> f64 {
    let width = |character: char| Glyph::of(character).width;
    match character.is_ascii_digit() {
        true => ('0'..='9').map(width).fold(0.0, f64::max),
        false => width(character),
    }
}

/// Strokes of a character to the right of a point at half of the height of capital letters.
pub fn strokes_of(character: char, [x, y]: [f64; 2], height: f64) -> Vec<Stroke> {
    let size = height / CAPITAL;
    let space = (room_of(character) - Glyph::of(character).width) / 2.0;
    let left = x + (GAP / 2.0 + space) * size;
    let place = |[right, up]: [f64; 2]| [left + right * size, y + (CAPITAL / 2.0 - up) * size];
    let strokes = Glyph::of(character).strokes.iter();
    strokes.map(|stroke| stroke.map(place)).collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn strokes_stay_within_the_width_of_their_character() {
        for &(character, width, _) in GLYPHS {
            let strokes = &Glyph::of(character).strokes;
            assert!(character == ' ' || !strokes.is_empty(), "{character}");
            for [x, y] in strokes.iter().flatten() {
                let is_inside = (-0.6..=width + 0.6).contains(x) || character == 'j';
                assert!(
                    is_inside && (-4.0..=11.5).contains(y),
                    "{character}: {x} {y}"
                );
            }
        }
    }
}
