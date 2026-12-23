//! Quadrature on the reference triangle and tetrahedron.
//!
//! Gauss-Jacobi rules on collapsed coordinates work for any degree and have
//! only positive weights and interior points.

pub(crate) struct QuadraturePoint<const D: usize> {
    pub position: [f64; D],
    pub weight: f64,
}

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

/// Integrates polynomials up to `degree` exactly over the reference tetrahedron.
pub(crate) fn tetrahedron(degree: usize) -> Vec<QuadraturePoint<3>> {
    let n = degree / 2 + 1;
    let mut points = Vec::with_capacity(n * n * n);
    for &(u, wu) in &gauss_jacobi(n, 2.0) {
        for &(v, wv) in &gauss_jacobi(n, 1.0) {
            for &(w, ww) in &gauss_jacobi(n, 0.0) {
                points.push(QuadraturePoint {
                    position: [u, v * (1.0 - u), w * (1.0 - u) * (1.0 - v)],
                    weight: wu * wv * ww,
                });
            }
        }
    }
    points
}

/// Integrates polynomials up to `degree` exactly over the reference triangle.
pub(crate) fn triangle(degree: usize) -> Vec<QuadraturePoint<2>> {
    let n = degree / 2 + 1;
    let mut points = Vec::with_capacity(n * n);
    for &(u, wu) in &gauss_jacobi(n, 1.0) {
        for &(v, wv) in &gauss_jacobi(n, 0.0) {
            points.push(QuadraturePoint {
                position: [u, v * (1.0 - u)],
                weight: wu * wv,
            });
        }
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
        for degree in 0..=9 {
            let (tetrahedron, triangle) = (tetrahedron(degree), triangle(degree));
            for i in 0..=degree {
                for j in 0..=degree - i {
                    let sum: f64 = triangle
                        .iter()
                        .map(|q| {
                            q.weight * q.position[0].powi(i as i32) * q.position[1].powi(j as i32)
                        })
                        .sum();
                    let exact = factorial(i) * factorial(j) / factorial(i + j + 2);
                    assert!((sum - exact).abs() < 1e-14, "degree {degree}: {i} {j}");
                    for k in 0..=degree - i - j {
                        let sum: f64 = tetrahedron
                            .iter()
                            .map(|q| {
                                let [x, y, z] = q.position;
                                q.weight * x.powi(i as i32) * y.powi(j as i32) * z.powi(k as i32)
                            })
                            .sum();
                        let exact =
                            factorial(i) * factorial(j) * factorial(k) / factorial(i + j + k + 3);
                        assert!((sum - exact).abs() < 1e-14, "degree {degree}: {i} {j} {k}");
                    }
                }
            }
        }
    }
}
