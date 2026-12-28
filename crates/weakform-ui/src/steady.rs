//! Numbers that change without moving what is next to them.

use weakform_render::{Color, Face, text_width};

use crate::controls::{CORNER, TEXT, Ui, width};
use crate::paint::Rect;

/// Distance between the texts of a readout.
const SPACE: f64 = 16.0;

/// The part of a word that is a number without a power of ten.
fn plain_number(word: &str) -> Option<&str> {
    let number = word.trim_end_matches([',', ':', '°']);
    let is_plain = |c: char| c.is_ascii_digit() || c == '.' || c == '-';
    let is_number = number.chars().all(is_plain) && number.parse::<f64>().is_ok();
    is_number.then_some(number)
}

pub fn decimals(number: &str) -> usize {
    number.split_once('.').map_or(0, |(_, part)| part.len())
}

/// Gives numbers at the same place of several texts the same decimals, but not more than
/// six digits.
pub fn pad<'a>(texts: impl Iterator<Item = &'a mut String>) {
    let texts: Vec<_> = texts.collect();
    if texts.len() < 2 {
        return;
    }
    let mut most: Vec<usize> = Vec::new();
    for text in &texts {
        for (index, word) in text.split(' ').enumerate() {
            let count = plain_number(word).map_or(0, decimals);
            match most.get_mut(index) {
                Some(most) => *most = count.max(*most),
                None => most.push(count),
            }
        }
    }
    if most.iter().all(|count| *count == 0) {
        return;
    }
    for text in texts {
        let words = text.split(' ').zip(&most).map(|(word, &most)| {
            let Some(number) = plain_number(word) else {
                return word.to_owned();
            };
            let size = number.parse::<f64>().map_or(0.0, f64::abs);
            let known = match size {
                0.0 => 5,
                _ => (5.0 - size.log10().floor()).max(0.0) as usize,
            };
            let (old, new) = (decimals(number), known.min(most));
            if new <= old {
                return word.to_owned();
            }
            let point = if old == 0 { "." } else { "" };
            let zeros = "0".repeat(new - old);
            format!("{number}{point}{zeros}{}", &word[number.len()..])
        });
        *text = words.collect::<Vec<_>>().join(" ");
    }
}

fn is_number(word: &str) -> bool {
    let word = word.trim_start_matches('(').trim_start_matches('-');
    word.starts_with(|c: char| c.is_ascii_digit())
}

/// The largest width of each word of texts that replace each other.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Columns(Vec<f64>);

impl Columns {
    pub fn of<'a>(texts: impl Iterator<Item = &'a str>, face: Face) -> Self {
        let mut columns = Self::default();
        for text in texts {
            columns.include(text, face);
        }
        columns
    }

    fn include(&mut self, text: &str, face: Face) {
        for (index, word) in text.split(' ').enumerate() {
            let width = text_width(word, TEXT, face);
            match self.0.get_mut(index) {
                Some(known) => *known = width.max(*known),
                None => self.0.push(width),
            }
        }
    }

    pub fn width(&self, face: Face) -> f64 {
        let gaps = self.0.len().saturating_sub(1) as f64;
        self.0.iter().sum::<f64>() + gaps * text_width(" ", TEXT, face)
    }
}

/// The room for a text that changes often. It only grows while the text is visible.
#[derive(Default)]
pub struct Progress {
    /// The words that are no numbers.
    words: Vec<String>,
    columns: Columns,
    width: f64,
}

impl Progress {
    pub fn follow(&mut self, text: &str) -> (&Columns, f64) {
        let name = |word: &str| match is_number(word) {
            true => String::new(),
            false => word.to_owned(),
        };
        let words: Vec<String> = text.split(' ').map(name).collect();
        if words != self.words {
            self.words = words;
            self.columns = Columns::default();
            // Most counters do not get longer than this.
            let longest = |word: &str| match is_number(word) {
                true => {
                    let is_digit = |c: char| c.is_ascii_digit();
                    let end = word.trim_start_matches(|c| !is_digit(c));
                    let start = &word[..word.len() - end.len()];
                    let end = end.trim_start_matches(|c| is_digit(c) || c == '.');
                    format!("{start}000{end}")
                }
                false => String::new(),
            };
            let longest: Vec<String> = text.split(' ').map(longest).collect();
            self.columns.include(&longest.join(" "), Face::Normal);
        }
        self.columns.include(text, Face::Normal);
        self.width = self.width.max(self.columns.width(Face::Normal));
        (&self.columns, self.width)
    }
}

/// A length in a readout, between two texts.
pub type Length<'a> = (&'a str, f64, &'a str);

/// The decimals of multiples of a round step.
pub fn decimals_of(step: f64) -> usize {
    (-(step * 1.001).log10().floor()).max(0.0) as usize
}

impl Ui<'_> {
    /// Text with its numbers at the right of their columns.
    pub fn steady_label(
        &mut self,
        text: &str,
        columns: &Columns,
        area: Rect,
        (color, face): (Color, Face),
    ) {
        if columns.width(face) > area.width() + 0.01 {
            match face {
                Face::Strong => self.title(text, area, color),
                _ => self.short_label(text, area, color),
            }
            return;
        }
        let y = area.middle()[1];
        self.paint.note_text(text, [area.left + 4.0, y]);
        let mut left = area.left;
        for (word, column) in text.split(' ').zip(&columns.0) {
            let free = match is_number(word) {
                true => column - text_width(word, TEXT, face),
                false => 0.0,
            };
            self.paint
                .write(word, [left + free, y], TEXT, (color, face));
            left += column + text_width(" ", TEXT, face);
        }
    }

    /// Shows lengths at the lower left of a drawing, each with room for the largest one.
    pub fn readout(&mut self, area: Rect, lengths: &[Length], step: f64, largest: f64) {
        let theme = self.theme;
        let digits = decimals_of(step);
        let room = width(&format!("-{largest:.digits$}"));
        let mut all = Vec::new();
        let mut left = area.left + SPACE;
        let mut places = Vec::new();
        for (before, value, after) in lengths {
            // Without a sign of zero.
            let value = if value.abs() < step / 2.0 {
                0.0
            } else {
                *value
            };
            let number = format!("{value:.digits$}");
            places.push((left, (*before).to_owned()));
            left += width(before) + room.max(width(&number));
            places.push((left - width(&number), number.clone()));
            places.push((left, (*after).to_owned()));
            left += width(after) + SPACE;
            all.push(format!("{before}{number}{after}"));
        }
        let y = area.bottom - 16.0;
        let start = area.left + SPACE / 2.0;
        let ground = Rect::new(start, y - 11.0, left - SPACE / 2.0 - start, 22.0);
        self.paint.fill_round(ground, CORNER, theme.surface);
        self.paint.note_text(&all.join("    "), [start + 12.0, y]);
        for (left, text) in places {
            self.paint
                .write(&text, [left, y], TEXT, (theme.soft, Face::Normal));
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn padded(texts: &[&str]) -> Vec<String> {
        let mut texts: Vec<String> = texts.iter().map(|text| (*text).to_owned()).collect();
        pad(texts.iter_mut());
        texts
    }

    #[test]
    fn numbers_of_a_series_have_the_same_length() {
        assert_eq!(
            padded(&["t = 0 s", "t = 0.05 s", "t = 0.1 s"]),
            ["t = 0.00 s", "t = 0.05 s", "t = 0.10 s"]
        );
        // Not more digits than are known
        assert_eq!(
            padded(&["9.99999 Pa", "10 Pa", "-1e-5 Pa", "1234.56 Pa"]),
            ["9.99999 Pa", "10.0000 Pa", "-1e-5 Pa", "1234.56 Pa"]
        );
        assert_eq!(
            padded(&["a = 1, Mode 2: 0.5 Hz", "a = 1.5, Mode 3: 2 Hz"]),
            ["a = 1.0, Mode 2: 0.5 Hz", "a = 1.5, Mode 3: 2.0 Hz"]
        );
        assert_eq!(padded(&["2.5 m"]), ["2.5 m"]);
    }

    #[test]
    fn progress_does_not_change_its_width() {
        let mut progress = Progress::default();
        let first = progress.follow("Step 9: change 12.34 % (9 s)").1;
        for text in [
            "Step 10: change 1.23 % (10 s)",
            "Step 111: change 71.11 % (111 s)",
            "Step 112 (112 s)",
        ] {
            assert!((progress.follow(text).1 - first).abs() < 1e-9, "{text}");
        }
    }
}
