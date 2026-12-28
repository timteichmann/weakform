use crate::Merit;
use crate::model::Quadratic;

/// The derivatives of a function by some of the outputs.
type OutputSlopes = Vec<(usize, f64)>;

pub(crate) struct Trial {
    pub step: Vec<f64>,
    /// How much limits must count for the step to be an improvement.
    pub penalty: f64,
}

/// Finds the best step according to approximations of the outputs.
///
/// Limits enter by the method of multipliers.
pub(crate) fn find_trial(models: &[Quadratic], merit: &Merit, ranges: &[[f64; 2]]) -> Trial {
    let mut step = vec![0.0; ranges.len()];
    // Within a small region, everything changes little. The search works with
    // quantities that change by about one instead.
    let outputs: Vec<f64> = models.iter().map(|model| model.value(&step)).collect();
    // The slope can vanish in the middle, but not everywhere.
    let mut places = vec![step.clone()];
    for axis in 0..ranges.len() {
        for end in ranges[axis] {
            let mut place = step.clone();
            place[axis] = end;
            places.push(place);
        }
    }
    let steepness = |slopes: &dyn Fn(&[f64]) -> OutputSlopes| -> f64 {
        let mut size = 0.0f64;
        for place in &places {
            let outputs: Vec<f64> = models.iter().map(|model| model.value(place)).collect();
            let mut gradient = vec![0.0; ranges.len()];
            for (output, slope) in slopes(&outputs) {
                for (total, part) in gradient.iter_mut().zip(models[output].gradient(place)) {
                    *total += slope * part;
                }
            }
            size = gradient.iter().fold(size, |a, x| a.max(x.abs()));
        }
        if size > 0.0 { 1.0 / size } else { 1.0 }
    };
    let initial = merit.goal(&outputs);
    let goal_factor = steepness(&|outputs| merit.goal_slopes(outputs));
    let limits = merit.limits.iter().zip(&merit.limit_scales);
    let limit_factors: Vec<f64> = limits
        .map(|(limit, scale)| steepness(&|_| vec![(limit.output, 1.0 / scale)]))
        .collect();
    let local_excess = |outputs: &[f64]| -> Vec<f64> {
        let factors = merit.excess(outputs).zip(&limit_factors);
        factors.map(|(excess, factor)| excess * factor).collect()
    };
    let mut multipliers = vec![0.0; merit.limits.len()];
    let mut stiffness = 10.0;
    let mut previous = f64::INFINITY;
    for _ in 0..30 {
        let function = |step: &[f64]| {
            let outputs: Vec<f64> = models.iter().map(|model| model.value(step)).collect();
            let forces: Vec<f64> = local_excess(&outputs)
                .iter()
                .zip(&multipliers)
                .map(|(excess, multiplier): (&f64, &f64)| {
                    (multiplier + stiffness * excess).max(0.0)
                })
                .collect();
            let squares: f64 = forces.iter().map(|force| force * force).sum();
            let goal = goal_factor * (merit.goal(&outputs) - initial);
            let value = goal + squares / (2.0 * stiffness);
            let mut slopes = vec![0.0; models.len()];
            for (output, slope) in merit.goal_slopes(&outputs) {
                slopes[output] += goal_factor * slope;
            }
            for (i, force) in forces.iter().enumerate() {
                let limit = &merit.limits[i];
                let sign = if limit.is_upper { 1.0 } else { -1.0 };
                slopes[limit.output] += sign * force * limit_factors[i] / merit.limit_scales[i];
            }
            let mut gradient = vec![0.0; step.len()];
            for (model, slope) in models
                .iter()
                .zip(&slopes)
                .filter(|(_, slope)| **slope != 0.0)
            {
                for (total, part) in gradient.iter_mut().zip(model.gradient(step)) {
                    *total += slope * part;
                }
            }
            (value, gradient)
        };
        step = descend(function, step, ranges);
        if multipliers.is_empty() {
            break;
        }
        let outputs: Vec<f64> = models.iter().map(|model| model.value(&step)).collect();
        let mut change = 0.0f64;
        for (multiplier, excess) in multipliers.iter_mut().zip(local_excess(&outputs)) {
            // Limits that cannot be met here must not grow without bounds.
            let new = (*multiplier + stiffness * excess).clamp(0.0, 1e4);
            change = change.max((new - *multiplier).abs() / stiffness);
            *multiplier = new;
        }
        if change < 1e-9 {
            break;
        }
        if change > 0.25 * previous {
            stiffness = (4.0 * stiffness).min(1e5);
        }
        previous = change;
    }
    let forces = multipliers.iter().zip(&limit_factors);
    let largest = forces
        .map(|(multiplier, factor)| multiplier * factor / goal_factor)
        .fold(0.0, f64::max);
    Trial {
        step,
        penalty: 2.0 * largest,
    }
}

/// Minimizes a smooth function within ranges, starting at a point.
///
/// The curvature is estimated from changes of the slope (BFGS), without the variables that are held
/// by their range.
fn descend(
    function: impl Fn(&[f64]) -> (f64, Vec<f64>),
    start: Vec<f64>,
    ranges: &[[f64; 2]],
) -> Vec<f64> {
    let count = start.len();
    let clamp = |x: f64, axis: usize| x.clamp(ranges[axis][0], ranges[axis][1]);
    let mut point = start;
    let (mut value, mut slope) = function(&point);
    // The inverse of the curvature.
    let identity = || -> Vec<Vec<f64>> {
        let row = |i| (0..count).map(|j| f64::from(i == j)).collect();
        (0..count).map(row).collect()
    };
    let mut inverse = identity();
    let mut is_fresh = true;
    for _ in 0..300 {
        // Variables at a limit that they are pushed against stay there.
        let is_held = |axis: usize| {
            let [low, high] = ranges[axis];
            point[axis] <= low && slope[axis] > 0.0 || point[axis] >= high && slope[axis] < 0.0
        };
        let free: Vec<bool> = (0..count).map(|axis| !is_held(axis)).collect();
        let size = (0..count)
            .filter(|&axis| free[axis])
            .map(|a| slope[a].abs());
        let size = size.fold(0.0, f64::max);
        if size <= 1e-11 * (1.0 + value.abs()) {
            break;
        }
        let mut direction: Vec<f64> = (0..count)
            .map(|i| {
                let parts = (0..count).filter(|&j| free[j]);
                let sum: f64 = parts.map(|j| inverse[i][j] * slope[j]).sum();
                if free[i] { -sum } else { 0.0 }
            })
            .collect();
        let descent =
            |direction: &[f64]| -> f64 { direction.iter().zip(&slope).map(|(d, s)| d * s).sum() };
        if descent(&direction) >= 0.0 {
            inverse = identity();
            is_fresh = true;
            direction = (0..count)
                .map(|i| if free[i] { -slope[i] } else { 0.0 })
                .collect();
        }
        if is_fresh {
            let factor = (1.0 / size).min(1.0);
            direction.iter_mut().for_each(|d| *d *= factor);
        }
        let mut length = 1.0;
        let mut found = None;
        for _ in 0..40 {
            let next: Vec<f64> = (0..count)
                .map(|i| clamp(point[i] + length * direction[i], i))
                .collect();
            let expected: f64 = (0..count).map(|i| slope[i] * (next[i] - point[i])).sum();
            let (new, gradient) = function(&next);
            if new <= value + 1e-4 * expected && expected < 0.0 {
                found = Some((next, new, gradient));
                break;
            }
            length /= 2.0;
        }
        let Some((next, new, gradient)) = found else {
            if is_fresh {
                break;
            }
            inverse = identity();
            is_fresh = true;
            continue;
        };
        let moved: Vec<f64> = next.iter().zip(&point).map(|(a, b)| a - b).collect();
        let turned: Vec<f64> = gradient.iter().zip(&slope).map(|(a, b)| a - b).collect();
        let product: f64 = moved.iter().zip(&turned).map(|(a, b)| a * b).sum();
        let norm = |v: &[f64]| v.iter().map(|x| x * x).sum::<f64>().sqrt();
        if product > 1e-10 * norm(&moved) * norm(&turned) {
            if is_fresh {
                let scale = product / norm(&turned).powi(2);
                let rows = inverse.iter_mut().flatten();
                rows.for_each(|value| *value *= scale);
            }
            is_fresh = false;
            let image: Vec<f64> = (0..count)
                .map(|i| (0..count).map(|j| inverse[i][j] * turned[j]).sum())
                .collect();
            let bend: f64 = image.iter().zip(&turned).map(|(a, b)| a * b).sum();
            let factor = (1.0 + bend / product) / product;
            for i in 0..count {
                for j in 0..count {
                    inverse[i][j] += factor * moved[i] * moved[j]
                        - (image[i] * moved[j] + moved[i] * image[j]) / product;
                }
            }
        }
        (point, value, slope) = (next, new, gradient);
    }
    point
}
