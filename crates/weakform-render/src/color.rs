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

/// Assigns colors to the values in a range.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Scale {
    pub low: f64,
    pub high: f64,
    /// Whether zero is in the middle and the sign decides on the hue.
    pub is_signed: bool,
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
            };
        }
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
        }
    }

    pub fn color(&self, value: f64) -> Color {
        let steps: &[Color] = if self.is_signed { &POLES } else { &BLUE };
        let position = ((value - self.low) / (self.high - self.low)).clamp(0.0, 1.0);
        let position = position * (steps.len() - 1) as f64;
        let index = (position as usize).min(steps.len() - 2);
        mix(steps[index], steps[index + 1], position - index as f64)
    }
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
}
