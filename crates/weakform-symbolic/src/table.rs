//! Functions given by values at some points.

/// What a table returns outside of its points.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Outside {
    /// The value of the closest point.
    Constant,
    /// A straight line with the slope at the closest point.
    Linear,
}

/// A function of one variable through given points.
#[derive(Clone, Debug)]
pub struct Table {
    x: Vec<f64>,
    y: Vec<f64>,
    /// Coefficients of the second and third power in each interval, and the slope.
    coefficients: Vec<[f64; 3]>,
    last_slope: f64,
    outside: Outside,
}

impl Table {
    /// Connects points by smooth curves that rise and fall only where the points do.
    ///
    /// Fails unless there are two or more points with increasing `x`.
    pub fn smooth(x: Vec<f64>, y: Vec<f64>, outside: Outside) -> Result<Self, String> {
        let secants = secants(&x, &y)?;
        let widths: Vec<f64> = x.windows(2).map(|x| x[1] - x[0]).collect();
        let count = x.len();
        let mut slopes = vec![0.0; count];
        for i in 1..count - 1 {
            let [a, b] = [secants[i - 1], secants[i]];
            if a * b > 0.0 {
                // A weighted harmonic mean prevents overshoot.
                let [v, w] = [
                    2.0 * widths[i] + widths[i - 1],
                    widths[i] + 2.0 * widths[i - 1],
                ];
                slopes[i] = (v + w) / (v / a + w / b);
            }
        }
        if count == 2 {
            slopes.fill(secants[0]);
        } else {
            let last = count - 2;
            slopes[0] = end_slope([widths[0], widths[1]], [secants[0], secants[1]]);
            slopes[count - 1] = end_slope(
                [widths[last], widths[last - 1]],
                [secants[last], secants[last - 1]],
            );
        }
        let coefficients = (0..count - 1).map(|i| {
            let (h, secant) = (widths[i], secants[i]);
            let [a, b] = [slopes[i], slopes[i + 1]];
            [
                a,
                (3.0 * secant - 2.0 * a - b) / h,
                (a + b - 2.0 * secant) / (h * h),
            ]
        });
        Ok(Table {
            coefficients: coefficients.collect(),
            last_slope: slopes[count - 1],
            x,
            y,
            outside,
        })
    }

    /// Connects points by straight lines.
    ///
    /// Fails unless there are two or more points with increasing `x`.
    pub fn linear(x: Vec<f64>, y: Vec<f64>, outside: Outside) -> Result<Self, String> {
        let secants = secants(&x, &y)?;
        Ok(Table {
            coefficients: secants.iter().map(|&slope| [slope, 0.0, 0.0]).collect(),
            last_slope: secants[secants.len() - 1],
            x,
            y,
            outside,
        })
    }

    pub(crate) fn points(&self) -> &[f64] {
        &self.x
    }

    /// Where the slope is smallest or largest along the curve of an interval, or its extension.
    pub(crate) fn turn_of_slope(&self, interval: usize) -> Option<f64> {
        let [_, b, c] = self.coefficients[interval];
        (c != 0.0).then(|| self.x[interval] - b / (3.0 * c))
    }

    /// The value, or a derivative of the given order.
    pub fn evaluate(&self, x: f64, order: u8) -> f64 {
        let last = self.x.len() - 1;
        let beyond = |value: f64, slope: f64, distance: f64| match (order, self.outside) {
            (0, Outside::Constant) => value,
            (0, Outside::Linear) => value + slope * distance,
            (1, Outside::Linear) => slope,
            _ => 0.0,
        };
        if x.is_nan() {
            return x;
        }
        if x < self.x[0] {
            return beyond(self.y[0], self.coefficients[0][0], x - self.x[0]);
        }
        if x >= self.x[last] {
            return beyond(self.y[last], self.last_slope, x - self.x[last]);
        }
        let i = self.x.partition_point(|&start| start <= x) - 1;
        let [a, b, c] = self.coefficients[i];
        let d = x - self.x[i];
        match order {
            0 => self.y[i] + d * (a + d * (b + d * c)),
            1 => a + d * (2.0 * b + d * 3.0 * c),
            2 => 2.0 * b + d * 6.0 * c,
            3 => 6.0 * c,
            _ => 0.0,
        }
    }
}

fn secants(x: &[f64], y: &[f64]) -> Result<Vec<f64>, String> {
    if x.len() != y.len() {
        return Err(format!("{} values for {} points", y.len(), x.len()));
    }
    if x.len() < 2 {
        return Err("At least two points required".to_owned());
    }
    if x.iter().chain(y).any(|value| !value.is_finite()) {
        return Err("Finite values required".to_owned());
    }
    if let Some(pair) = x.windows(2).find(|pair| pair[0] >= pair[1]) {
        return Err(format!(
            "Points not in increasing order: {} after {}",
            pair[1], pair[0]
        ));
    }
    let intervals = x.windows(2).zip(y.windows(2));
    Ok(intervals
        .map(|(x, y)| (y[1] - y[0]) / (x[1] - x[0]))
        .collect())
}

/// The slope at an end of the parabola through the three closest points, limited such that the
/// curve does not overshoot.
fn end_slope([h, k]: [f64; 2], [a, b]: [f64; 2]) -> f64 {
    let slope = ((2.0 * h + k) * a - h * b) / (h + k);
    if slope * a <= 0.0 {
        0.0
    } else if a * b <= 0.0 && slope.abs() > 3.0 * a.abs() {
        3.0 * a
    } else {
        slope
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn curves_are_smooth_and_do_not_overshoot() {
        let x = vec![0.0, 1.0, 1.5, 3.0, 4.0];
        let y = vec![0.0, 0.1, 5.0, 5.0, 2.0];
        let table = Table::smooth(x.clone(), y.clone(), Outside::Linear).unwrap();
        for (x, y) in x.iter().zip(&y) {
            assert!((table.evaluate(*x, 0) - y).abs() < 1e-12);
        }
        let mut previous = 0.0;
        for i in 0..=5000 {
            let x = -0.5 + f64::from(i) * 1e-3;
            let value = table.evaluate(x, 0);
            assert!(value <= 5.0 + 1e-12);
            assert!(x > 3.0 || value >= previous - 1e-12 || i == 0);
            previous = value;
            let near = |order| table.evaluate(x + 1e-6, order) - table.evaluate(x - 1e-6, order);
            assert!((near(0) / 2e-6 - table.evaluate(x, 1)).abs() < 1e-3, "{x}");
        }
        // A parabola is met closely, and a line exactly.
        let points: Vec<f64> = (0..=20).map(f64::from).collect();
        let squares = points.iter().map(|x| x * x).collect();
        let table = Table::smooth(points.clone(), squares, Outside::Constant).unwrap();
        assert!((table.evaluate(10.5, 0) - 110.25).abs() < 0.02);
        assert_eq!(table.evaluate(25.0, 0), 400.0);
        assert_eq!(table.evaluate(25.0, 1), 0.0);
        let table = Table::smooth(points.clone(), points, Outside::Linear).unwrap();
        assert!((table.evaluate(30.0, 0) - 30.0).abs() < 1e-12);
        assert!((table.evaluate(7.3, 2)).abs() < 1e-12);
    }

    #[test]
    fn wrong_points_are_refused() {
        for (x, y) in [
            (vec![1.0], vec![1.0]),
            (vec![1.0, 1.0], vec![1.0, 2.0]),
            (vec![1.0, 2.0], vec![1.0]),
            (vec![1.0, 2.0], vec![1.0, f64::NAN]),
        ] {
            assert!(Table::linear(x, y, Outside::Constant).is_err());
        }
    }
}
