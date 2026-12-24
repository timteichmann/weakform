//! Quadrature on reference simplices.
//!
//! Gauss-Jacobi rules on collapsed coordinates work for any degree and have
//! only positive weights and interior points.

/// Value of the Jacobi polynomial of degree `n` with parameters `a` and `b`.
fn jacobi(n: usize, a: f64, b: f64, x: f64) -> f64 {
    let mut previous = 1.0;
    if n == 0 {
        return previous;
    }
    let mut current = a + 1.0 + (a + b + 2.0) * (x - 1.0) / 2.0;
    for k in 2..=n {
        let k = k as f64;
        let s = 2.0 * k + a + b;
        let next = ((s - 1.0) * (s * (s - 2.0) * x + a * a - b * b) * current
            - 2.0 * (k + a - 1.0) * (k + b - 1.0) * s * previous)
            / (2.0 * k * (k + a + b) * (s - 2.0));
        previous = current;
        current = next;
    }
    current
}

/// Points and weights on [0, 1] for the weight function `(1 - t)^a`.
fn gauss_jacobi(n: usize, a: f64) -> Vec<(f64, f64)> {
    let derivative = |x| (n as f64 + a + 1.0) / 2.0 * jacobi(n - 1, a + 1.0, 1.0, x);
    let mut roots: Vec<f64> = Vec::with_capacity(n);
    for k in 0..n {
        let mut x = -((2 * k + 1) as f64 * std::f64::consts::PI / (2 * n) as f64).cos();
        if let Some(last) = roots.last() {
            x = (x + last) / 2.0;
        }
        for _ in 0..100 {
            // Dividing out the known roots keeps the iteration from finding them again.
            let deflation: f64 = roots.iter().map(|r| 1.0 / (x - r)).sum();
            let value = jacobi(n, a, 0.0, x);
            let step = value / (derivative(x) - value * deflation);
            x -= step;
            if step.abs() < 1e-15 {
                break;
            }
        }
        roots.push(x);
    }
    roots
        .into_iter()
        .map(|x| {
            let weight = 1.0 / ((1.0 - x * x) * derivative(x).powi(2));
            ((x + 1.0) / 2.0, weight)
        })
        .collect()
}

/// Points and weights that integrate from 0 to 1, exactly for polynomials of a degree
/// below twice their number.
pub fn gauss_points(count: usize) -> Vec<(f64, f64)> {
    gauss_jacobi(count, 0.0)
}

/// Points and weights that integrate polynomials up to `degree` exactly.
///
/// The domain is the reference simplex of the given dimension, whose corners
/// are the origin and the ends of the unit vectors. Dimension 0 is a point.
pub(crate) fn simplex(dimension: usize, degree: usize) -> Vec<([f64; 3], f64)> {
    if (dimension, degree) == (3, 2) {
        // Half as many points as with the general rule.
        let [near, far] = [1.0 - 0.2_f64.sqrt(), 1.0 + 3.0 * 0.2_f64.sqrt()].map(|x| x / 4.0);
        let corners = (0..4).map(|corner| {
            let place = |axis: usize| if axis + 1 == corner { far } else { near };
            (std::array::from_fn(place), 1.0 / 24.0)
        });
        return corners.collect();
    }
    let mut points = vec![([0.0; 3], 1.0)];
    for axis in 0..dimension {
        // Later axes shrink towards the corners of the earlier ones.
        let rule = gauss_jacobi(degree / 2 + 1, (dimension - 1 - axis) as f64);
        points = points
            .into_iter()
            .flat_map(|(position, weight)| {
                rule.iter().map(move |&(t, w)| {
                    let mut position: [f64; 3] = position;
                    // The remaining length is the product of 1 - t over earlier axes.
                    position[axis] = t * (1.0 - position.iter().sum::<f64>());
                    (position, weight * w)
                })
            })
            .collect();
    }
    points
}

#[cfg(test)]
mod tests {
    use super::*;

    fn factorial(n: usize) -> f64 {
        (1..=n).map(|k| k as f64).product()
    }

    #[test]
    fn monomials_are_integrated_exactly() {
        for dimension in 0..=3 {
            for degree in 0..=9 {
                let rule = simplex(dimension, degree);
                for index in 0..(degree + 1).pow(dimension as u32) {
                    let base = degree + 1;
                    let powers = [index % base, index / base % base, index / (base * base)];
                    let total: usize = powers.iter().sum();
                    if total > degree {
                        continue;
                    }
                    let sum: f64 = rule
                        .iter()
                        .map(|(x, w)| {
                            w * (0..3).map(|i| x[i].powi(powers[i] as i32)).product::<f64>()
                        })
                        .sum();
                    let exact = powers.map(factorial).iter().product::<f64>()
                        / factorial(total + dimension);
                    assert!((sum - exact).abs() < 1e-14, "{dimension}D: {powers:?}");
                }
            }
        }
    }
}
