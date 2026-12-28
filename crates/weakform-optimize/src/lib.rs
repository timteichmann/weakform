//! Finds the best values of a few variables of an expensive computation.
//!
//! Each output of the computation is approximated by a quadratic function through the
//! points computed so far. The best point according to these functions, within a region
//! where they can be trusted, is computed next. This needs no derivatives and is not
//! confused by small jumps, which a new mesh causes, for example.

mod model;
mod trial;

use model::{Quadratic, choose_points, fit};
use trial::find_trial;

/// What to achieve.
#[derive(Clone, Debug)]
pub enum Goal {
    /// Makes the output with this index as small as possible.
    Minimize(usize),
    /// Makes outputs meet targets as closely as possible.
    Fit(Vec<Target>),
}

/// A value that an output should have.
#[derive(Clone, Copy, Debug)]
pub struct Target {
    pub output: usize,
    pub value: f64,
    /// Differences count relative to this.
    pub deviation: f64,
}

/// An output that must stay below or above a value.
#[derive(Clone, Copy, Debug)]
pub struct Limit {
    pub output: usize,
    pub value: f64,
    pub is_upper: bool,
}

#[derive(Clone, Debug)]
pub struct Task {
    pub start: Vec<f64>,
    /// The lowest and highest value of each variable.
    pub ranges: Vec<[f64; 2]>,
    pub goal: Goal,
    pub limits: Vec<Limit>,
    /// First change of the variables, relative to their ranges.
    pub first_step: f64,
    /// Accuracy of the variables, relative to their ranges.
    pub tolerance: f64,
    /// The largest number of points to compute.
    pub evaluations: usize,
}

/// The best point found.
#[derive(Clone, Debug)]
pub struct Optimum {
    pub variables: Vec<f64>,
    pub outputs: Vec<f64>,
    pub evaluations: usize,
    /// Whether the variables have the accuracy asked for.
    pub has_converged: bool,
    /// The largest violation of a limit relative to its size.
    pub violation: f64,
    /// For a fit, how the outputs change with each variable, by outputs and then
    /// variables.
    pub slopes: Vec<Vec<f64>>,
}

impl Optimum {
    /// Whether no limit is exceeded by more than a small part of its size.
    pub fn meets_limits(&self) -> bool {
        self.violation <= VIOLATION
    }
}

/// The violation of limits that does not matter, relative to their size.
const VIOLATION: f64 = 1e-3;

struct Point {
    /// Relative to the ranges, from 0 to 1.
    position: Vec<f64>,
    outputs: Vec<f64>,
}

/// What a point is worth, for outputs that may be approximations.
struct Merit {
    goal: Goal,
    limits: Vec<Limit>,
    /// Size of the goal and of each limit.
    goal_scale: f64,
    limit_scales: Vec<f64>,
    /// How much a violated limit counts compared to the goal: an exact penalty.
    penalty: f64,
}

impl Merit {
    fn new(task: &Task) -> Self {
        let scale = |limit: &Limit| limit.value.abs();
        Merit {
            goal: task.goal.clone(),
            limits: task.limits.clone(),
            goal_scale: 0.0,
            limit_scales: task.limits.iter().map(scale).collect(),
            penalty: 1.0,
        }
    }

    /// Finds the typical size of what has none by itself.
    fn update_scales(&mut self, points: &[Point]) {
        let spread = |output: usize| {
            let values = points.iter().map(|point| point.outputs[output]);
            let low = values.clone().fold(f64::INFINITY, f64::min);
            let high = values.fold(f64::NEG_INFINITY, f64::max);
            let size = high.abs().max(low.abs());
            if high - low > 1e-12 * size {
                high - low
            } else if size > 0.0 {
                size
            } else {
                1.0
            }
        };
        self.goal_scale = match self.goal {
            Goal::Minimize(output) => spread(output),
            Goal::Fit(_) => 1.0,
        };
        for (scale, limit) in self.limit_scales.iter_mut().zip(&self.limits) {
            if limit.value == 0.0 {
                *scale = spread(limit.output);
            }
        }
    }

    fn goal(&self, outputs: &[f64]) -> f64 {
        match &self.goal {
            Goal::Minimize(output) => outputs[*output] / self.goal_scale,
            Goal::Fit(targets) => {
                let square = |t: &Target| ((outputs[t.output] - t.value) / t.deviation).powi(2);
                targets.iter().map(square).sum::<f64>() / 2.0
            }
        }
    }

    /// The derivatives of the goal by the outputs.
    fn goal_slopes(&self, outputs: &[f64]) -> Vec<(usize, f64)> {
        match &self.goal {
            Goal::Minimize(output) => vec![(*output, 1.0 / self.goal_scale)],
            Goal::Fit(targets) => {
                let slope = |t: &Target| {
                    let difference = outputs[t.output] - t.value;
                    (t.output, difference / t.deviation.powi(2))
                };
                targets.iter().map(slope).collect()
            }
        }
    }

    /// How far each limit is exceeded, or negative values.
    fn excess(&self, outputs: &[f64]) -> impl Iterator<Item = f64> {
        let limits = self.limits.iter().zip(&self.limit_scales);
        limits.map(|(limit, scale)| {
            let difference = (outputs[limit.output] - limit.value) / scale;
            if limit.is_upper {
                difference
            } else {
                -difference
            }
        })
    }

    fn violation(&self, outputs: &[f64]) -> f64 {
        self.excess(outputs).fold(0.0, f64::max)
    }

    fn value(&self, outputs: &[f64]) -> f64 {
        let excess: f64 = self.excess(outputs).map(|value| value.max(0.0)).sum();
        self.goal(outputs) + self.penalty * excess
    }

    fn best(&self, points: &[Point]) -> usize {
        let values = points.iter().map(|point| self.value(&point.outputs));
        let best = values.enumerate().min_by(|a, b| a.1.total_cmp(&b.1));
        best.map_or(0, |(index, _)| index)
    }
}

/// Finds the best point for a task.
///
/// `evaluate` computes the outputs for given values of the variables, or returns nothing
/// if that is not possible for these. The result is nothing if that happens at the start.
/// The search follows the slope from the start, so it can miss a better point behind
/// worse ones.
///
/// # Panics
/// If the start is not within the ranges, or their number differs.
pub fn optimize(
    task: &Task,
    mut evaluate: impl FnMut(&[f64]) -> Option<Vec<f64>>,
) -> Option<Optimum> {
    let count = task.start.len();
    assert!(count > 0 && task.ranges.len() == count);
    let to_variables = |position: &[f64]| -> Vec<f64> {
        let ranges = position.iter().zip(&task.ranges);
        ranges
            .map(|(x, [low, high])| low + x * (high - low))
            .collect()
    };
    let mut evaluations = 0;
    let mut compute = |position: Vec<f64>| -> Option<Point> {
        evaluations += 1;
        let outputs = evaluate(&to_variables(&position))?;
        let is_finite = outputs.iter().all(|value| value.is_finite());
        is_finite.then_some(Point { position, outputs })
    };
    let ranges = task.start.iter().zip(&task.ranges);
    let start: Vec<f64> = ranges
        .map(|(x, [low, high])| {
            assert!(low < high && low <= x && x <= high);
            (x - low) / (high - low)
        })
        .collect();
    let mut points = vec![compute(start)?];
    let mut used = 1;
    let mut merit = Merit::new(task);
    merit.update_scales(&points);
    let mut radius = task.first_step.min(0.5);
    let mut has_converged = false;
    let mut models: Vec<Quadratic> = Vec::new();
    // The point around which the models were formed last.
    let mut origin = 0;
    let mut failures = 0;
    // Positions without a result, which need no second attempt.
    let mut failed: Vec<Vec<f64>> = Vec::new();
    // Whether the outputs around the best point are known, so that a small radius means that
    // the variables have their final values.
    let mut is_known = false;
    let mut attempts = 0;

    while used < task.evaluations {
        if radius < task.tolerance {
            let is_allowed = merit.violation(&points[merit.best(&points)].outputs) <= VIOLATION;
            if is_allowed || attempts == 3 {
                has_converged = is_allowed && is_known;
                break;
            }
            // Violated limits have to matter more, further away as well.
            attempts += 1;
            merit.penalty *= 10.0;
            radius = task.first_step.min(0.5);
            continue;
        }
        let center = merit.best(&points);
        let middle = points[center].position.clone();
        let (chosen, missing) = choose_points(&points, center, radius);
        if let Some(direction) = missing {
            // Towards the side with more space first.
            let along = |sign: f64| -> Vec<f64> {
                let moved = middle.iter().zip(&direction);
                moved
                    .map(|(x, d)| (x + sign * radius * d).clamp(0.0, 1.0))
                    .collect()
            };
            let distance = |position: &[f64]| -> f64 {
                let pairs = position.iter().zip(&middle);
                pairs.map(|(a, b)| (a - b).powi(2)).sum()
            };
            let mut sides = [along(1.0), along(-1.0)];
            if distance(&sides[1]) > 1.001 * distance(&sides[0]) {
                sides.swap(0, 1);
            }
            let is_first_round = points.len() <= count;
            let mut added = None;
            for side in sides {
                // Points close to the previous one say little about this direction.
                if added.is_none()
                    && used < task.evaluations
                    && distance(&side) > (0.3 * radius).powi(2)
                    && !failed.contains(&side)
                    && points.iter().all(|point| point.position != side)
                {
                    used += 1;
                    added = compute(side.clone());
                    if added.is_none() {
                        failed.push(side);
                    }
                }
            }
            match added {
                Some(point) => points.push(point),
                None => {
                    radius /= 2.0;
                    is_known = false;
                }
            }
            if is_first_round {
                merit.update_scales(&points);
            }
            continue;
        }

        models = fit(&points, &chosen, center, radius, &models);
        origin = center;
        is_known = true;
        let limits: Vec<[f64; 2]> = middle
            .iter()
            .map(|x| [(-x / radius).max(-1.0), ((1.0 - x) / radius).min(1.0)])
            .collect();
        let trial = find_trial(&models, &merit, &limits);
        if trial.penalty > merit.penalty {
            // Limits must matter enough for violations not to pay off.
            merit.penalty = trial.penalty;
            if merit.best(&points) != center {
                continue;
            }
        }
        let step = trial.step.iter().fold(0.0f64, |a, x| a.max(x.abs()));
        let expected: Vec<f64> = models
            .iter()
            .map(|model| model.value(&trial.step))
            .collect();
        let current = merit.value(&points[center].outputs);
        let hoped = current - merit.value(&expected);
        if step < 0.01 || hoped <= 1e-14 * current.abs() {
            radius /= 4.0;
            continue;
        }
        let position = middle.iter().zip(&trial.step);
        let position = position.map(|(x, d)| (x + radius * d).clamp(0.0, 1.0));
        used += 1;
        let Some(point) = compute(position.collect()) else {
            // The next step must end closer to the center than this one.
            radius *= 0.5 * step.min(1.0);
            is_known = false;
            continue;
        };
        let ratio = (current - merit.value(&point.outputs)) / hoped;
        points.push(point);
        if ratio < 0.1 {
            // The new point improves the approximations, so try them again first.
            failures += 1;
            if failures > count {
                radius /= 2.0;
                failures = 0;
            }
            continue;
        }
        failures = 0;
        if ratio > 0.7 && step > 0.9 {
            radius = (2.0 * radius).min(0.5);
        } else if ratio > 0.7 && step < 0.5 {
            // The best point seems to be inside of the region.
            radius *= (2.0 * step).max(0.1);
        }
    }

    let best = merit.best(&points);
    let slopes = if models.is_empty() || !matches!(task.goal, Goal::Fit(_)) {
        Vec::new()
    } else {
        let shift: Vec<f64> = points[best]
            .position
            .iter()
            .zip(&points[origin].position)
            .map(|(a, b)| a - b)
            .collect();
        let slopes = models.iter().enumerate().map(|(output, model)| {
            let slope = model::regression(&points, best, output);
            let slope = slope.unwrap_or_else(|| model.slope_at(&shift));
            let slope = slope.iter().zip(&task.ranges);
            slope.map(|(d, [low, high])| d / (high - low)).collect()
        });
        slopes.collect()
    };
    let Point { position, outputs } = &points[best];
    Some(Optimum {
        variables: to_variables(position),
        outputs: outputs.clone(),
        evaluations: used,
        has_converged,
        violation: merit.violation(outputs),
        slopes,
    })
}

impl Optimum {
    /// The standard deviation of each fitted variable, or nothing if the outputs do not
    /// determine all of them. They follow from the linearized outputs.
    ///
    /// If `is_absolute` is not set, the deviations of the targets are only relative to
    /// each other, and the size of the remaining differences tells their real size.
    pub fn deviations(&self, targets: &[Target], is_absolute: bool) -> Option<Vec<f64>> {
        let count = self.variables.len();
        if self.slopes.is_empty() || targets.len() < count {
            return None;
        }
        // Variables have different units, so they are scaled first.
        let row = |target: &Target| -> Vec<f64> {
            let slopes = &self.slopes[target.output];
            slopes
                .iter()
                .map(|slope| slope / target.deviation)
                .collect()
        };
        let rows: Vec<Vec<f64>> = targets.iter().map(row).collect();
        let norm = |i: usize| rows.iter().map(|row| row[i] * row[i]).sum::<f64>().sqrt();
        let norms: Vec<f64> = (0..count).map(norm).collect();
        if norms.contains(&0.0) {
            return None;
        }
        let normal = |i: usize, j: usize| {
            let products = rows.iter().map(|row| row[i] * row[j]);
            products.sum::<f64>() / (norms[i] * norms[j])
        };
        let mut matrix: Vec<Vec<f64>> = (0..count)
            .map(|i| (0..count).map(|j| normal(i, j)).collect())
            .collect();
        let mut inverse: Vec<Vec<f64>> = (0..count)
            .map(|i| (0..count).map(|j| f64::from(i == j)).collect())
            .collect();
        if !model::solve(&mut matrix, &mut inverse, 1e-12) {
            return None;
        }
        let factor = if is_absolute {
            1.0
        } else {
            let square = |t: &Target| ((self.outputs[t.output] - t.value) / t.deviation).powi(2);
            let sum: f64 = targets.iter().map(square).sum();
            match targets.len() - count {
                0 => return None,
                free => sum / free as f64,
            }
        };
        let deviation = |i: usize| (factor * inverse[i][i]).sqrt() / norms[i];
        Some((0..count).map(deviation).collect())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn task(start: &[f64], ranges: &[[f64; 2]], goal: Goal) -> Task {
        Task {
            start: start.to_vec(),
            ranges: ranges.to_vec(),
            goal,
            limits: Vec::new(),
            first_step: 0.1,
            tolerance: 1e-5,
            evaluations: 300,
        }
    }

    fn check(optimum: &Optimum, expected: &[f64], tolerance: f64) {
        for (value, expected) in optimum.variables.iter().zip(expected) {
            assert!(
                (value - expected).abs() < tolerance,
                "{:?} after {} evaluations",
                optimum.variables,
                optimum.evaluations
            );
        }
        assert!(optimum.has_converged);
    }

    #[test]
    fn follows_a_curved_valley() {
        let task = task(&[-1.2, 1.0], &[[-2.0, 2.0], [-2.0, 2.0]], Goal::Minimize(0));
        let optimum = optimize(&task, |x| {
            Some(vec![
                100.0 * (x[1] - x[0] * x[0]).powi(2) + (1.0 - x[0]).powi(2),
            ])
        });
        let optimum = optimum.unwrap();
        check(&optimum, &[1.0, 1.0], 1e-3);
        assert!(optimum.evaluations < 150, "{}", optimum.evaluations);
    }

    #[test]
    fn respects_limits() {
        // The lightest can with a given volume is as high as wide.
        let mut task = task(&[1.0, 1.0], &[[0.1, 5.0], [0.1, 5.0]], Goal::Minimize(0));
        task.limits = vec![Limit {
            output: 1,
            value: 2.0,
            is_upper: false,
        }];
        let pi = std::f64::consts::PI;
        let optimum = optimize(&task, |x| {
            let [radius, height] = [x[0], x[1]];
            Some(vec![
                2.0 * pi * radius * (radius + height),
                pi * radius * radius * height,
            ])
        });
        let optimum = optimum.unwrap();
        let radius = (1.0 / pi).cbrt();
        check(&optimum, &[radius, 2.0 * radius], 3e-3);
        assert!(optimum.violation < 1e-5, "{}", optimum.violation);
        assert!(optimum.evaluations < 80, "{}", optimum.evaluations);
    }

    #[test]
    fn stops_at_the_ranges() {
        let ranges = [[0.0, 1.0], [0.0, 1.0], [0.0, 1.0]];
        let task = task(&[0.5; 3], &ranges, Goal::Minimize(0));
        let optimum = optimize(&task, |x| {
            Some(vec![x[0] - 2.0 * x[1] + (x[2] - 0.3).powi(4) + x[0] * x[2]])
        });
        check(&optimum.unwrap(), &[0.0, 1.0, 0.3], 0.03);
    }

    #[test]
    fn fits_a_decay_and_tells_the_uncertainty() {
        let times: Vec<f64> = (0..10).map(f64::from).collect();
        // Alternating errors.
        let targets = times.iter().enumerate().map(|(i, t)| Target {
            output: i,
            value: 3.0 * (-0.4 * t).exp() + if i % 2 == 0 { 0.01 } else { -0.01 },
            deviation: 0.01,
        });
        let targets: Vec<Target> = targets.collect();
        let task = task(
            &[1.0, 1.0],
            &[[0.0, 10.0], [0.0, 2.0]],
            Goal::Fit(targets.clone()),
        );
        let optimum = optimize(&task, |x| {
            Some(times.iter().map(|t| x[0] * (-x[1] * t).exp()).collect())
        });
        let optimum = optimum.unwrap();
        check(&optimum, &[3.0, 0.4], 0.01);
        assert!(optimum.evaluations < 50, "{}", optimum.evaluations);
        // Compare with derivatives at the solution.
        let (mut aa, mut ab, mut bb) = (0.0, 0.0, 0.0);
        for t in &times {
            let decay = (-optimum.variables[1] * t).exp();
            let [a, b] = [decay / 0.01, -optimum.variables[0] * t * decay / 0.01];
            aa += a * a;
            ab += a * b;
            bb += b * b;
        }
        let determinant = aa * bb - ab * ab;
        let deviations = optimum.deviations(&targets, true).unwrap();
        for (value, square) in deviations.iter().zip([bb, aa]) {
            let expected = (square / determinant).sqrt();
            assert!((value / expected - 1.0).abs() < 0.02, "{value} {expected}");
        }
    }

    #[test]
    fn slopes_belong_to_the_best_point_when_evaluations_run_out() {
        let targets = [0.0, 1.0].iter().enumerate().map(|(output, value)| Target {
            output,
            value: *value,
            deviation: 1.0,
        });
        let ranges = [[-2.0, 2.0]; 2];
        let mut task = task(&[-1.2, 1.0], &ranges, Goal::Fit(targets.collect()));
        task.first_step = 0.05;
        for evaluations in 20..40 {
            task.evaluations = evaluations;
            let optimum = optimize(&task, |x| {
                Some(vec![10.0 * (x[1] - x[0].powi(3)), x[0] + 0.1 * x[1] * x[1]])
            });
            let optimum = optimum.unwrap();
            // The second output is quadratic, so that its approximation is exact.
            let expected = [1.0, 0.2 * optimum.variables[1]];
            for (slope, expected) in optimum.slopes[1].iter().zip(expected) {
                assert!((slope - expected).abs() < 1e-6, "{slope} {expected}");
            }
        }
    }

    #[test]
    fn uncertainties_survive_jumps() {
        let targets: Vec<Target> = [2.01, 1.20, 0.74, 0.44, 0.28, 0.155]
            .into_iter()
            .enumerate()
            .map(|(output, value)| Target {
                output,
                value,
                deviation: 0.01,
            })
            .collect();
        let ranges = [[0.5, 5.0], [0.1, 5.0]];
        let mut task = task(&[1.0, 1.0], &ranges, Goal::Fit(targets.clone()));
        task.tolerance = 1e-3;
        let deviations = |size: f64| {
            let optimum = optimize(&task, |x| {
                let output = |i: usize| {
                    let jump = size * (1e5 * (x[0] + 0.7 * x[1]) + i as f64).sin();
                    x[0] * (-x[1] * i as f64 / 3.0).exp() * (1.0 + jump)
                };
                Some((0..6).map(output).collect())
            });
            optimum.unwrap().deviations(&targets, true).unwrap()
        };
        for (value, exact) in deviations(1e-3).iter().zip(deviations(0.0)) {
            assert!((value / exact - 1.0).abs() < 0.1, "{value} {exact}");
        }
    }

    #[test]
    fn convergence_needs_results_around_the_start() {
        let task = task(&[0.5; 2], &[[0.0, 1.0]; 2], Goal::Minimize(0));
        let optimum = optimize(&task, |x| (x == [0.5; 2]).then(|| vec![1.0]));
        assert!(!optimum.unwrap().has_converged);
    }

    #[test]
    fn limits_matter_where_the_goal_is_flat() {
        // The start is the best point without the limit.
        for best in (0..20).map(|i| 0.3 + 0.0171 * f64::from(i)) {
            for gap in (1..20).map(|i| 0.0113 * f64::from(i)) {
                let mut task = task(&[best], &[[0.0, 1.0]], Goal::Minimize(0));
                task.limits = vec![Limit {
                    output: 1,
                    value: 1.0,
                    is_upper: true,
                }];
                let optimum = optimize(&task, |x| {
                    Some(vec![(x[0] - best).powi(2), 1.0 + x[0] - (best - gap)])
                });
                let optimum = optimum.unwrap();
                check(&optimum, &[best - gap], 1e-3);
                assert!(optimum.meets_limits());
            }
        }
    }

    #[test]
    fn survives_jumps_and_failures() {
        let mut task = task(&[0.9, 0.1], &[[0.0, 1.0], [0.0, 1.0]], Goal::Minimize(0));
        task.tolerance = 1e-3;
        let optimum = optimize(&task, |x| {
            // Irregular errors as from a mesh, and a region without solutions.
            let noise = 1e-5 * (1e4 * (x[0] + 0.7 * x[1])).sin();
            let value = (x[0] - 0.4).powi(2) + (x[1] - 0.6).powi(2) + x[0] * x[1];
            (x[0] + x[1] < 1.2).then(|| vec![value + noise])
        });
        // The slopes vanish at 2(x-0.4)+y = 0 and 2(y-0.6)+x = 0.
        check(&optimum.unwrap(), &[0.4 / 3.0, 1.6 / 3.0], 0.02);
    }
}
