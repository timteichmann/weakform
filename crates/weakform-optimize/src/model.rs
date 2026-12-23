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
