use crate::Point;

/// A quadratic function of the displacement from a center, relative to a radius.
#[derive(Clone, Debug)]
pub(crate) struct Quadratic {
    constant: f64,
    slope: Vec<f64>,
    curvature: Vec<Vec<f64>>,
    radius: f64,
}

fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(a, b)| a * b).sum()
}

impl Quadratic {
    pub fn value(&self, step: &[f64]) -> f64 {
        let bends = self.curvature.iter().zip(step);
        let bend: f64 = bends.map(|(row, x)| x * dot(row, step)).sum();
        self.constant + dot(&self.slope, step) + bend / 2.0
    }

    pub fn gradient(&self, step: &[f64]) -> Vec<f64> {
        let rows = self.slope.iter().zip(&self.curvature);
        rows.map(|(slope, row)| slope + dot(row, step)).collect()
    }

    /// The slope at a displacement that is not relative to the radius.
    pub fn slope_at(&self, shift: &[f64]) -> Vec<f64> {
        let step: Vec<f64> = shift.iter().map(|x| x / self.radius).collect();
        let gradient = self.gradient(&step);
        gradient.iter().map(|value| value / self.radius).collect()
    }
}

/// Solves linear systems by elimination, replacing the rows of `right` by the solution.
///
/// Returns whether the matrix is regular.
pub(crate) fn solve(matrix: &mut [Vec<f64>], right: &mut [Vec<f64>], smallest: f64) -> bool {
    let size = matrix.len();
    for column in 0..size {
        let pivot = (column..size)
            .max_by(|&a, &b| {
                let [a, b] = [a, b].map(|row| matrix[row][column].abs());
                a.total_cmp(&b)
            })
            .expect("there is a row left");
        if matrix[pivot][column].abs() <= smallest {
            return false;
        }
        matrix.swap(column, pivot);
        right.swap(column, pivot);
        let (row, source) = (matrix[column].clone(), right[column].clone());
        for other in (0..size).filter(|&other| other != column) {
            let factor = matrix[other][column] / row[column];
            if factor != 0.0 {
                for (value, source) in matrix[other].iter_mut().zip(&row) {
                    *value -= factor * source;
                }
                for (value, source) in right[other].iter_mut().zip(&source) {
                    *value -= factor * source;
                }
            }
        }
    }
    for (row, right) in matrix
        .iter()
        .zip(right)
        .enumerate()
        .map(|(i, (m, r))| (m[i], r))
    {
        right.iter_mut().for_each(|value| *value /= row);
    }
    true
}

/// Chooses points around a center for approximations.
///
/// If they do not cover all directions, a missing one is returned as well.
pub(crate) fn choose_points(
    points: &[Point],
    center: usize,
    radius: f64,
) -> (Vec<usize>, Option<Vec<f64>>) {
    let middle = &points[center].position;
    let count = middle.len();
    let step = |index: usize| -> Vec<f64> {
        let pairs = points[index].position.iter().zip(middle);
        pairs.map(|(a, b)| (a - b) / radius).collect()
    };
    let size = |step: &[f64]| step.iter().fold(0.0f64, |a, x| a.max(x.abs()));
    // The nearest ones first, and later ones before earlier ones.
    let mut near: Vec<(usize, Vec<f64>)> = (0..points.len())
        .rev()
        .filter(|&index| index != center)
        .map(|index| (index, step(index)))
        .filter(|(_, step)| size(step) <= 2.0 && size(step) > 1e-9)
        .collect();
    near.sort_by(|a, b| size(&a.1).total_cmp(&size(&b.1)));

    let mut chosen = vec![center];
    let mut basis: Vec<Vec<f64>> = Vec::new();
    let rest = |basis: &[Vec<f64>], vector: &[f64]| -> Vec<f64> {
        let mut rest = vector.to_vec();
        for direction in basis {
            let part = dot(direction, &rest);
            for (value, direction) in rest.iter_mut().zip(direction) {
                *value -= part * direction;
            }
        }
        rest
    };
    for _ in 0..count {
        let sizes = near.iter().enumerate().map(|(i, (_, step))| {
            let rest = rest(&basis, step);
            (i, dot(&rest, &rest).sqrt())
        });
        let best = sizes.max_by(|a, b| a.1.total_cmp(&b.1));
        let Some((index, _)) = best.filter(|&(_, size)| size > 0.25) else {
            break;
        };
        let (point, step) = near.remove(index);
        let mut direction = rest(&basis, &step);
        let size = dot(&direction, &direction).sqrt();
        direction.iter_mut().for_each(|value| *value /= size);
        basis.push(direction);
        chosen.push(point);
    }
    if basis.len() < count {
        let axes = (0..count).map(|axis| {
            let unit: Vec<f64> = (0..count).map(|i| f64::from(i == axis)).collect();
            rest(&basis, &unit)
        });
        let missing = axes.max_by(|a, b| dot(a, a).total_cmp(&dot(b, b)));
        let mut missing = missing.expect("there is a variable");
        let size = missing.iter().fold(0.0f64, |a, x| a.max(x.abs()));
        missing.iter_mut().for_each(|value| *value /= size);
        return (chosen, Some(missing));
    }
    let complete = (count + 1) * (count + 2) / 2;
    let others = near.iter().map(|(index, _)| *index);
    let free = complete - chosen.len();
    chosen.extend(others.take(free));
    (chosen, None)
}

/// Approximates each output by the function through the points whose curvature changes
/// the least compared to a previous one.
pub(crate) fn fit(
    points: &[Point],
    chosen: &[usize],
    center: usize,
    radius: f64,
    previous: &[Quadratic],
) -> Vec<Quadratic> {
    let middle = &points[center].position;
    let count = middle.len();
    let steps: Vec<Vec<f64>> = chosen
        .iter()
        .map(|&index| {
            let pairs = points[index].position.iter().zip(middle);
            pairs.map(|(a, b)| (a - b) / radius).collect()
        })
        .collect();
    let used = chosen.len();
    let size = used + count + 1;
    let mut matrix = vec![vec![0.0; size]; size];
    for i in 0..used {
        for j in 0..used {
            matrix[i][j] = dot(&steps[i], &steps[j]).powi(2) / 2.0;
        }
        // Points that are close to each other need not be met exactly.
        matrix[i][i] += 1e-9;
        matrix[i][used] = 1.0;
        matrix[used][i] = 1.0;
        for axis in 0..count {
            matrix[i][used + 1 + axis] = steps[i][axis];
            matrix[used + 1 + axis][i] = steps[i][axis];
        }
    }
    let output_count = points[center].outputs.len();
    // Curvatures relative to the new radius.
    let known: Vec<Vec<Vec<f64>>> = previous
        .iter()
        .map(|old| {
            let factor = (radius / old.radius).powi(2);
            let rows = old.curvature.iter();
            rows.map(|row| row.iter().map(|value| factor * value).collect())
                .collect()
        })
        .collect();
    let mut right = vec![vec![0.0; output_count]; size];
    for (row, (&index, step)) in right.iter_mut().zip(chosen.iter().zip(&steps)) {
        let outputs = points[index].outputs.iter().zip(&points[center].outputs);
        for (value, (output, center)) in row.iter_mut().zip(outputs) {
            *value = output - center;
        }
        for (value, curvature) in row.iter_mut().zip(&known) {
            let bends = curvature.iter().zip(step);
            *value -= bends.map(|(row, x)| x * dot(row, step)).sum::<f64>() / 2.0;
        }
    }
    let is_regular = solve(&mut matrix, &mut right, 0.0);
    debug_assert!(is_regular, "the points cover all directions");
    (0..output_count)
        .map(|output| {
            let curvature = (0..count).map(|a| {
                let bend = |b: usize| {
                    let parts = steps.iter().zip(&right);
                    let change: f64 = parts
                        .map(|(step, row)| row[output] * step[a] * step[b])
                        .sum();
                    known.get(output).map_or(0.0, |known| known[a][b]) + change
                };
                (0..count).map(bend).collect()
            });
            Quadratic {
                constant: points[center].outputs[output] + right[used][output],
                slope: (0..count).map(|a| right[used + 1 + a][output]).collect(),
                curvature: curvature.collect(),
                radius,
            }
        })
        .collect()
}

/// The slope of an output at a point from all others, or nothing if there are too few.
///
/// Close points say little about the slope where the outputs have irregular errors, and
/// distant ones where they bend. So the variance of each point is taken as the sum of a
/// constant and of a part that grows with the distance like the first term that is
/// neglected. Their ratio is the most likely one, and the outputs are linear or quadratic,
/// whatever makes the slope more certain.
pub(crate) fn regression(points: &[Point], center: usize, output: usize) -> Option<Vec<f64>> {
    let middle = &points[center];
    let near: Vec<(f64, Vec<f64>, f64)> = points
        .iter()
        .map(|point| {
            let pairs = point.position.iter().zip(&middle.position);
            let step: Vec<f64> = pairs.map(|(a, b)| a - b).collect();
            let change = point.outputs[output] - middle.outputs[output];
            (dot(&step, &step).sqrt(), step, change)
        })
        .collect();
    let results = [1, 2].into_iter().filter_map(|order| {
        let distances = near.iter().map(|(distance, ..)| *distance);
        let fits = distances
            .filter(|distance| *distance > 0.0)
            .filter_map(|distance| weighted(&near, order, distance));
        fits.min_by(|a, b| a.unlikeliness.total_cmp(&b.unlikeliness))
    });
    let best = results.min_by(|a, b| a.variance.total_cmp(&b.variance));
    best.map(|fit| fit.slope)
}

struct Regression {
    slope: Vec<f64>,
    /// The sum of the variances of all slopes.
    variance: f64,
    /// Minus the logarithm of the likelihood, without constants.
    unlikeliness: f64,
}

/// Fits a function of some order to changes of an output, given with the distances and steps.
///
/// At the distance `transition`, irregular errors are as large as neglected terms.
fn weighted(near: &[(f64, Vec<f64>, f64)], order: i32, transition: f64) -> Option<Regression> {
    let count = near[0].1.len();
    let row = |step: &[f64]| -> Vec<f64> {
        let steps: Vec<f64> = step.iter().map(|x| x / transition).collect();
        let mut row = vec![1.0];
        row.extend(&steps);
        if order == 2 {
            for (i, x) in steps.iter().enumerate() {
                row.extend(steps[..=i].iter().map(|y| x * y));
            }
        }
        row
    };
    let rows: Vec<Vec<f64>> = near.iter().map(|(_, step, _)| row(step)).collect();
    let size = rows[0].len();
    // Fewer differences could be small by chance.
    if near.len() < size + count + 1 {
        return None;
    }
    let weights = near.iter().map(|(distance, ..)| {
        let bend = (distance / transition).powi(2 * (order + 1));
        1.0 / (1.0 + bend)
    });
    let weights: Vec<f64> = weights.collect();
    let sum = |value: &dyn Fn(usize) -> f64| -> f64 {
        let terms = weights.iter().enumerate();
        terms.map(|(k, weight)| weight * value(k)).sum()
    };
    let normal = |i: usize, j: usize| sum(&|k| rows[k][i] * rows[k][j]);
    let scales: Vec<f64> = (0..size).map(|i| normal(i, i).sqrt()).collect();
    if scales.contains(&0.0) {
        return None;
    }
    let mut matrix: Vec<Vec<f64>> = (0..size)
        .map(|i| {
            let row = (0..size).map(|j| normal(i, j) / (scales[i] * scales[j]));
            row.collect()
        })
        .collect();
    let mut inverse: Vec<Vec<f64>> = (0..size)
        .map(|i| (0..size).map(|j| f64::from(i == j)).collect())
        .collect();
    if !solve(&mut matrix, &mut inverse, 1e-12) {
        return None;
    }
    let right: Vec<f64> = (0..size)
        .map(|i| sum(&|k| rows[k][i] * near[k].2) / scales[i])
        .collect();
    let result: Vec<f64> = (0..size)
        .map(|i| dot(&inverse[i], &right) / scales[i])
        .collect();
    let squares = sum(&|k| (dot(&rows[k], &result) - near[k].2).powi(2));
    let spread = |i: usize| inverse[i][i] / (scales[i] * transition).powi(2);
    let logarithms: f64 = weights.iter().map(|weight| weight.ln()).sum();
    Some(Regression {
        slope: result[1..=count].iter().map(|x| x / transition).collect(),
        variance: squares / (near.len() - size) as f64 * (1..=count).map(spread).sum::<f64>(),
        unlikeliness: near.len() as f64 * squares.max(f64::MIN_POSITIVE).ln() - logarithms,
    })
}
