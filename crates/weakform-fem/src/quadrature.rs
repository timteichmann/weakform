//! Quadrature on reference simplices.
//!
//! Triangles have symmetric rules. Gauss-Jacobi rules on collapsed coordinates work for any
//! degree and have only positive weights and interior points.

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

/// A weight and the first two barycentric coordinates of a point in a triangle. It stands for
/// all points whose coordinates have another order.
struct Orbit(f64, [f64; 2]);

impl Orbit {
    fn points(&self) -> impl Iterator<Item = ([f64; 3], f64)> {
        let &Orbit(weight, [a, b]) = self;
        let c = 1.0 - a - b;
        let all = [[a, b], [b, c], [c, a], [b, a], [c, b], [a, c]];
        let count = if a != b {
            6
        } else if (a - c).abs() < 1e-12 {
            1
        } else {
            3
        };
        // The reference triangle has an area of 1/2.
        let points = all.into_iter().take(count);
        points.map(move |[x, y]| ([x, y, 0.0], weight / 2.0))
    }
}

/// Rules that treat all corners of a triangle alike.
///
/// Cells on both sides of a facet have different first corners there. With these rules, they
/// share their points, so that forces between both sides cancel. They also need fewer points
/// than general ones.
fn triangle_orbits(degree: usize) -> Option<&'static [Orbit]> {
    const THIRD: f64 = 1.0 / 3.0;
    const SECOND: [Orbit; 1] = [Orbit(THIRD, [1.0 / 6.0; 2])];
    const FOURTH: [Orbit; 2] = [
        Orbit(0.223_381_589_678_011_47, [0.445_948_490_915_964_9; 2]),
        Orbit(0.109_951_743_655_321_87, [0.091_576_213_509_770_74; 2]),
    ];
    const FIFTH: [Orbit; 3] = [
        Orbit(0.225, [THIRD; 2]),
        Orbit(0.125_939_180_544_827_14, [0.101_286_507_323_456_34; 2]),
        Orbit(0.132_394_152_788_506_2, [0.470_142_064_105_115_1; 2]),
    ];
    const SIXTH: [Orbit; 3] = [
        Orbit(0.116_786_275_726_379_37, [0.249_286_745_170_910_43; 2]),
        Orbit(0.050_844_906_370_206_82, [0.063_089_014_491_502_23; 2]),
        Orbit(
            0.082_851_075_618_373_57,
            [0.053_145_049_844_816_95, 0.310_352_451_033_784_4],
        ),
    ];
    const EIGHTH: [Orbit; 5] = [
        Orbit(0.144_315_607_677_787_17, [THIRD; 2]),
        Orbit(0.095_091_634_267_284_62, [0.459_292_588_292_723_2; 2]),
        Orbit(0.103_217_370_534_718_24, [0.170_569_307_751_760_2; 2]),
        Orbit(0.032_458_497_623_198_08, [0.050_547_228_317_030_98; 2]),
        Orbit(
            0.027_230_314_174_434_99,
            [0.263_112_829_634_638_1, 0.008_394_777_409_957_61],
        ),
    ];
    match degree {
        2 => Some(&SECOND),
        3 | 4 => Some(&FOURTH),
        5 => Some(&FIFTH),
        6 => Some(&SIXTH),
        7 | 8 => Some(&EIGHTH),
        _ => None,
    }
}

/// The rule with 14 points for tetrahedra that treats all corners alike and is exact up to
/// degree 5.
///
/// It consists of two groups of four points on the lines from the corners to the middle, and
/// one of six on those between the middles of opposite edges. The six conditions for
/// polynomials that treat all corners alike determine their places and weights. They were
/// solved with Newton's method.
fn tetrahedron_of_degree_5() -> Vec<([f64; 3], f64)> {
    const NEAR_CORNERS: [(f64, f64); 2] = [
        (0.073_493_043_116_361_95, 0.092_735_250_310_891_23),
        (0.112_687_925_718_015_85, 0.310_885_919_263_300_6),
    ];
    const NEAR_EDGES: (f64, f64) = (0.042_546_020_777_081_47, 0.045_503_704_125_649_65);
    // The reference tetrahedron has a volume of 1/6.
    let near_corners = NEAR_CORNERS.into_iter().flat_map(|(weight, x)| {
        (0..4).map(move |corner| {
            let place = |axis: usize| if axis + 1 == corner { 1.0 - 3.0 * x } else { x };
            (std::array::from_fn(place), weight / 6.0)
        })
    });
    let (weight, x) = NEAR_EDGES;
    let near_edges = [[0, 1], [0, 2], [0, 3], [1, 2], [1, 3], [2, 3]].map(|pair| {
        let place = |axis: usize| {
            if pair.contains(&(axis + 1)) {
                0.5 - x
            } else {
                x
            }
        };
        (std::array::from_fn(place), weight / 6.0)
    });
    near_corners.chain(near_edges).collect()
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
    if matches!((dimension, degree), (3, 4 | 5)) {
        return tetrahedron_of_degree_5();
    }
    if dimension == 2
        && let Some(orbits) = triangle_orbits(degree)
    {
        return orbits.iter().flat_map(Orbit::points).collect();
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

    #[test]
    fn triangles_have_no_first_corner() {
        for degree in 0..=8 {
            let rule = simplex(2, degree);
            let has = |x: f64, y: f64, w: f64| {
                let differs = |(p, v): &([f64; 3], f64)| [p[0] - x, p[1] - y, v - w];
                let differences = rule.iter().map(differs);
                differences
                    .map(|d| d.iter().map(|d| d.abs()).fold(0.0, f64::max))
                    .any(|largest| largest < 1e-14)
            };
            for ([x, y, _], w) in &rule {
                assert!(has(*y, *x, *w) && has(1.0 - x - y, *x, *w), "{degree}");
            }
        }
    }
}
