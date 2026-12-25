//! Colors for values.

/// Red, green and blue.
pub type Color = [u8; 3];

pub const SURFACE: Color = [255, 255, 255];
pub const INK: Color = [0x19, 0x19, 0x19];
pub const SECONDARY_INK: Color = [0x66, 0x66, 0x66];
pub const GRID: Color = [0xe7, 0xe7, 0xe7];

const BLUE: [Color; 13] = [
    [0xcc, 0xe3, 0xfd],
    [0xb6, 0xd5, 0xf8],
    [0x9d, 0xc8, 0xf7],
    [0x84, 0xb9, 0xf3],
    [0x6a, 0xab, 0xf1],
    [0x51, 0x9c, 0xed],
    [0x33, 0x8c, 0xed],
    [0x25, 0x7d, 0xe0],
    [0x23, 0x70, 0xcd],
    [0x1b, 0x64, 0xbe],
    [0x17, 0x57, 0xac],
    [0x0f, 0x4a, 0x96],
    [0x0e, 0x3d, 0x7e],
];

/// From strong blue over gray to strong red.
const POLES: [Color; 7] = [
    [0x0f, 0x4a, 0x96],
    [0x25, 0x7d, 0xe0],
    [0x9d, 0xc8, 0xf7],
    [0xef, 0xef, 0xef],
    [0xf7, 0xb4, 0xb0],
    [0xdc, 0x3c, 0x3d],
    [0x8f, 0x1a, 0x20],
];

/// Equal steps from dark blue over green to yellow (the map viridis).
const VIRIDIS: [Color; 10] = [
    [0x44, 0x01, 0x54],
    [0x48, 0x28, 0x78],
    [0x3e, 0x49, 0x89],
    [0x31, 0x68, 0x8e],
    [0x26, 0x82, 0x8e],
    [0x1f, 0x9e, 0x89],
    [0x35, 0xb7, 0x79],
    [0x6e, 0xce, 0x58],
    [0xb5, 0xde, 0x2b],
    [0xfd, 0xe7, 0x25],
];

/// Equal steps from black over red to light yellow (the map inferno).
const INFERNO: [Color; 10] = [
    [0x00, 0x00, 0x04],
    [0x1b, 0x0c, 0x41],
    [0x4a, 0x0c, 0x6b],
    [0x78, 0x1c, 0x6d],
    [0xa5, 0x2c, 0x60],
    [0xcf, 0x44, 0x46],
    [0xed, 0x69, 0x25],
    [0xfb, 0x9b, 0x06],
    [0xf7, 0xd1, 0x3d],
    [0xfc, 0xff, 0xa4],
];

const GRAY: [Color; 2] = [[0x20, 0x20, 0x20], [0xf0, 0xf0, 0xf0]];

/// Known from many programs, although its steps do not look equal.
const RAINBOW: [Color; 5] = [
    [0x10, 0x30, 0xd8],
    [0x10, 0xc0, 0xe0],
    [0x28, 0xc0, 0x38],
    [0xf4, 0xdc, 0x20],
    [0xdc, 0x20, 0x18],
];

/// Colors from the smallest to the largest value.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Map {
    /// Blue, or from blue to red if there are values of both signs.
    #[default]
    Automatic,
    Blue,
    BlueRed,
    Viridis,
    Inferno,
    Gray,
    Rainbow,
}

impl Map {
    /// All maps with their names.
    pub const ALL: [(&str, Map); 7] = [
        ("automatic", Map::Automatic),
        ("blue", Map::Blue),
        ("blue-red", Map::BlueRed),
        ("viridis", Map::Viridis),
        ("inferno", Map::Inferno),
        ("gray", Map::Gray),
        ("rainbow", Map::Rainbow),
    ];

    pub fn named(name: &str) -> Option<Map> {
        let known = Self::ALL.iter().find(|(known, _)| *known == name);
        known.map(|(_, map)| *map)
    }

    fn steps(self, is_signed: bool) -> &'static [Color] {
        match self {
            Map::Automatic if is_signed => &POLES,
            Map::Automatic | Map::Blue => &BLUE,
            Map::BlueRed => &POLES,
            Map::Viridis => &VIRIDIS,
            Map::Inferno => &INFERNO,
            Map::Gray => &GRAY,
            Map::Rainbow => &RAINBOW,
        }
    }

    /// Whether the middle is a neutral color, which should stand for zero.
    fn has_middle(self) -> bool {
        matches!(self, Map::Automatic | Map::BlueRed)
    }
}

/// How values become colors.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Coloring {
    pub map: Map,
    pub is_reversed: bool,
    /// Number of parts with one color each, instead of smooth changes.
    pub bands: Option<usize>,
    /// Whether equal distances stand for equal ratios of the values.
    pub is_logarithmic: bool,
}

/// Assigns colors to the values in a range.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Scale {
    pub low: f64,
    pub high: f64,
    /// Whether zero is in the middle and the sign decides on the hue.
    pub is_signed: bool,
    pub coloring: Coloring,
}

impl Scale {
    /// A scale for values between two limits.
    ///
    /// Zero is the middle if there are values of both signs, unless those of one sign
    /// are negligible.
    pub fn covering(low: f64, high: f64) -> Self {
        let largest = low.abs().max(high.abs());
        if low < 0.0 && high > 0.0 && low.abs().min(high) > 0.05 * largest {
            return Scale {
                low: -largest,
                high: largest,
                is_signed: true,
                coloring: Coloring::default(),
            };
        }
        Self::between(low, high)
    }

    /// The same without a special role of zero.
    fn between(low: f64, high: f64) -> Self {
        let largest = low.abs().max(high.abs());
        // Differences that are only rounding errors are no pattern to show.
        let width = high - low;
        let widening = if width <= 1e-9 * largest {
            (0.5 * largest).max(0.5)
        } else {
            0.0
        };
        Scale {
            low: low - widening,
            high: high + widening,
            is_signed: false,
            coloring: Coloring::default(),
        }
    }

    /// A scale with chosen colors. The limits that are not given follow from the values.
    pub fn new(
        values: impl Iterator<Item = f64>,
        chosen: [Option<f64>; 2],
        coloring: Coloring,
    ) -> Self {
        /// The largest ratio of values in a logarithmic scale with automatic limits.
        const MOST: f64 = 1e8;
        let is_known =
            |value: &f64| value.is_finite() && (!coloring.is_logarithmic || *value > 0.0);
        let start = [f64::INFINITY, f64::NEG_INFINITY];
        let found = values.filter(is_known).fold(start, |[low, high], value| {
            [low.min(value), high.max(value)]
        });
        let [low, high] = if found[0] <= found[1] {
            found
        } else {
            [0.0, 1.0]
        };
        if coloring.is_logarithmic {
            // Without positive values, there is nothing to show.
            let high = chosen[1].unwrap_or(high).max(f64::MIN_POSITIVE);
            let low = chosen[0].unwrap_or(low.max(high / MOST));
            let is_useful = low > 0.0 && low < high * (1.0 - 1e-9);
            return Scale {
                low: if is_useful { low } else { high / 10.0 },
                high,
                is_signed: false,
                coloring,
            };
        }
        let automatic = match coloring.map.has_middle() {
            true => Self::covering(low, high),
            false => Self::between(low, high),
        };
        let (low, high) = match chosen {
            [None, None] => {
                return Scale {
                    coloring,
                    ..automatic
                };
            }
            // The other limit is that of the values.
            [Some(low), None] => (low, high.max(low)),
            [None, Some(high)] => (low.min(high), high),
            [Some(low), Some(high)] => (low, high),
        };
        let scale = if low < high {
            Scale {
                low,
                high,
                is_signed: low == -high,
                coloring,
            }
        } else {
            Self::between(low, low)
        };
        Scale { coloring, ..scale }
    }

    /// Where a value is between the limits, from 0 to 1.
    pub fn position(&self, value: f64) -> f64 {
        let position = if self.coloring.is_logarithmic {
            (value.max(f64::MIN_POSITIVE) / self.low).ln() / (self.high / self.low).ln()
        } else {
            (value - self.low) / (self.high - self.low)
        };
        position.clamp(0.0, 1.0)
    }

    /// The value at a position from 0 to 1.
    pub fn value(&self, position: f64) -> f64 {
        if self.coloring.is_logarithmic {
            self.low * (self.high / self.low).powf(position)
        } else {
            self.low + position * (self.high - self.low)
        }
    }

    /// The color at a position from 0 to 1.
    pub fn color_at(&self, position: f64) -> Color {
        let position = match self.coloring.bands {
            // The first and the last band have the colors of the ends.
            Some(bands) if bands > 1 => {
                let band = (position * bands as f64).min(bands as f64 - 1.0).floor();
                band / (bands as f64 - 1.0)
            }
            Some(_) => 0.5,
            None => position,
        };
        let position = match self.coloring.is_reversed {
            true => 1.0 - position,
            false => position,
        };
        let steps = self.coloring.map.steps(self.is_signed);
        let position = position * (steps.len() - 1) as f64;
        let index = (position as usize).min(steps.len() - 2);
        mix(steps[index], steps[index + 1], position - index as f64)
    }

    pub fn color(&self, value: f64) -> Color {
        self.color_at(self.position(value))
    }

    /// Values that are written next to the colors, at most about `count`.
    pub fn marks(&self, count: usize) -> Vec<f64> {
        match self.coloring.bands {
            Some(bands) if bands <= 2 * count => self.borders(bands),
            _ if self.coloring.is_logarithmic => powers(self.low, self.high, count),
            _ => several(self.low, self.high, count),
        }
    }

    /// The limits of all bands.
    fn borders(&self, bands: usize) -> Vec<f64> {
        let borders = 0..=bands;
        borders
            .map(|i| self.value(i as f64 / bands as f64))
            .collect()
    }

    /// Values at which lines are drawn: between the bands, or else round ones.
    pub fn levels(&self) -> Vec<f64> {
        let mut levels = match self.coloring.bands {
            Some(bands) => self.borders(bands),
            None if self.coloring.is_logarithmic => powers(self.low, self.high, 12),
            None => ticks(self.low, self.high, 12),
        };
        let reach = 1e-6;
        levels.retain(|level| (reach..=1.0 - reach).contains(&self.position(*level)));
        levels
    }
}

/// Values in a logarithmic scale: powers of ten, or also others if there are few.
fn powers(low: f64, high: f64, count: usize) -> Vec<f64> {
    let [first, last] = [low, high].map(|value| value.log10());
    let factors: &[f64] = match last - first {
        width if width < 1.0 => return ticks(low, high, count.min(5)),
        width if width < 3.0 => &[1.0, 2.0, 5.0],
        _ => &[1.0],
    };
    let step = ((last - first) / count as f64).ceil().max(1.0) as usize;
    let decades = (first.floor() as i32..=last.ceil() as i32).step_by(step);
    let values = decades.flat_map(|power| factors.iter().map(move |f| f * 10_f64.powi(power)));
    let is_inside = |value: &f64| (0.999_999 * low..=1.000_001 * high).contains(value);
    values.filter(is_inside).collect()
}

/// A color between two others.
pub fn mix(a: Color, b: Color, fraction: f64) -> Color {
    std::array::from_fn(|i| {
        let (a, b) = (f64::from(a[i]), f64::from(b[i]));
        (a + (b - a) * fraction).round() as u8
    })
}

/// Black or white, whichever is easier to see on a color.
pub fn visible_on(ground: Color) -> Color {
    let light = ground.map(|part| (f64::from(part) / 255.0).powf(2.2));
    let brightness = 0.2126 * light[0] + 0.7152 * light[1] + 0.0722 * light[2];
    // Here the contrast to both is the same.
    if brightness > 0.18 { INK } else { SURFACE }
}

/// Round numbers that divide a range into about `count` parts.
pub fn ticks(low: f64, high: f64, count: usize) -> Vec<f64> {
    let rough = (high - low) / count as f64;
    if rough.is_nan() || rough <= 0.0 || !rough.is_finite() {
        return Vec::new();
    }
    let power = 10_f64.powf(rough.log10().floor());
    let factor = [1.0, 2.0, 5.0, 10.0]
        .into_iter()
        .find(|factor| factor * power >= 0.999 * rough)
        .unwrap_or(10.0);
    let step = factor * power;
    let first = (low / step - 1e-6).ceil() as i64;
    let last = (high / step + 1e-6).floor() as i64;
    (first..=last).map(|i| i as f64 * step).collect()
}

/// The same with at least two numbers if possible, as a single one does not tell the size.
pub fn several(low: f64, high: f64, count: usize) -> Vec<f64> {
    let mut choices = (count..count + 3).map(|count| ticks(low, high, count));
    let found = choices.find(|marks| marks.len() > 1);
    found.unwrap_or_else(|| ticks(low, high, count))
}

/// Writes numbers with as many digits as their distance requires.
pub fn labels(ticks: &[f64]) -> Vec<String> {
    let largest = ticks.iter().fold(0.0, |a: f64, b| a.max(b.abs()));
    let step = ticks.get(1).map_or(largest, |second| second - ticks[0]);
    if largest == 0.0 || step <= 0.0 {
        return ticks.iter().map(|_| "0".to_owned()).collect();
    }
    let digits = |step: f64| (-(step * 1.001).log10().floor()).max(0.0) as usize;
    let is_long = !(1e-3..1e5).contains(&largest);
    let power = largest.log10().floor();
    let labels = ticks.iter().map(|tick| {
        if tick.abs() < 1e-6 * step {
            "0".to_owned()
        } else if is_long {
            let scaled = tick / 10_f64.powf(power);
            let precision = digits(step / 10_f64.powf(power));
            format!("{scaled:.precision$}e{power}")
        } else {
            format!("{:.1$}", tick, digits(step))
        }
    });
    labels.collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn ticks_are_round() {
        assert_eq!(
            labels(&ticks(0.0, 1.0, 5)),
            ["0", "0.2", "0.4", "0.6", "0.8", "1.0"]
        );
        assert_eq!(labels(&ticks(-3.1, 2.9, 3)), ["-2", "0", "2"]);
        assert_eq!(
            labels(&ticks(293.0, 296.1, 4)),
            ["293", "294", "295", "296"]
        );
        assert_eq!(labels(&ticks(0.0, 2.6e8, 3)), ["0", "1e8", "2e8"]);
        assert_eq!(
            labels(&ticks(0.0, 2.4e-6, 5)),
            ["0", "0.5e-6", "1.0e-6", "1.5e-6", "2.0e-6"]
        );
        assert!(ticks(1.0, 1.0, 5).is_empty());
    }

    #[test]
    fn scales_recognize_signs() {
        assert!(Scale::covering(-2.0, 1.0).is_signed);
        assert_eq!(Scale::covering(-2.0, 1.0).color(0.0), POLES[3]);
        assert!(!Scale::covering(-1e-9, 1.0).is_signed);
        let constant = Scale::covering(300.0, 300.0);
        assert!(constant.low < 300.0 && constant.high > 300.0);
    }

    #[test]
    fn limits_and_bands_can_be_chosen() {
        let values = || [-1.0, 4.0, f64::NAN].into_iter();
        let scale = |chosen, coloring| Scale::new(values(), chosen, coloring);
        let plain = Coloring::default();
        let limits = |scale: Scale| [scale.low, scale.high];
        assert_eq!(limits(scale([None, None], plain)), [-4.0, 4.0]);
        let map = Map::Viridis;
        let viridis = Coloring { map, ..plain };
        assert_eq!(limits(scale([None, None], viridis)), [-1.0, 4.0]);
        assert_eq!(limits(scale([Some(0.0), None], plain)), [0.0, 4.0]);
        assert_eq!(limits(scale([None, Some(1.0)], plain)), [-1.0, 1.0]);
        // A limit beyond all values
        let beyond = scale([Some(9.0), None], plain);
        assert!(beyond.low < 9.0 && beyond.high > 9.0);
        let bands = Some(4);
        let banded = scale([Some(0.0), Some(4.0)], Coloring { bands, ..viridis });
        assert_eq!(banded.color(0.1), VIRIDIS[0]);
        assert_eq!(banded.color(0.9), VIRIDIS[0]);
        assert_eq!(banded.color(1.1), VIRIDIS[3]);
        assert_eq!(banded.color(9.0), VIRIDIS[9]);
        assert_eq!(banded.levels(), [1.0, 2.0, 3.0]);
        assert_eq!(banded.marks(4), [0.0, 1.0, 2.0, 3.0, 4.0]);
        let is_reversed = true;
        let reversed = Coloring {
            is_reversed,
            ..viridis
        };
        assert_eq!(scale([None, None], reversed).color(4.0), VIRIDIS[0]);
    }

    #[test]
    fn logarithms_need_positive_values() {
        let is_logarithmic = true;
        let coloring = Coloring {
            is_logarithmic,
            ..Coloring::default()
        };
        let scale = |values: &[f64]| Scale::new(values.iter().copied(), [None, None], coloring);
        let usual = scale(&[-3.0, 0.0, 0.1, 1000.0]);
        assert_eq!([usual.low, usual.high], [0.1, 1000.0]);
        assert!((usual.position(10.0) - 0.5).abs() < 1e-12);
        assert!((usual.value(0.5) - 10.0).abs() < 1e-12);
        assert_eq!(usual.marks(8).len(), 5);
        for values in [&[-1.0, 0.0][..], &[], &[5.0, 5.0], &[1e-300, 1.0]] {
            let scale = scale(values);
            assert!(scale.low > 0.0 && scale.low < scale.high, "{values:?}");
            assert!(scale.position(-1.0) == 0.0 && scale.position(f64::MAX) == 1.0);
        }
    }
}
