//! Fields of points, and of rings around an axis, in empty space.

use std::f64::consts::PI;

use weakform_mesh::Point;

use super::panel::{Place, dot};

/// The equation outside, for sources that depend on the coordinates of the model.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(super) enum Kernel {
    /// Sources are lines perpendicular to the plane. The potential vanishes at this distance.
    Plane(f64),
    Space,
    /// Sources are rings around the axis.
    Ring,
    /// The potential is a vector around the axis, and sources are currents in rings.
    Current,
}

/// The potential of a source at one place at another place.
#[derive(Clone, Copy, Debug)]
pub(super) struct Values {
    pub potential: f64,
    /// The one between currents along the surface.
    pub mutual: f64,
    /// The derivative of the potential along the normal at the source.
    pub dipole: f64,
    /// For currents in rings only: the potential, multiplied by the squares of the cosine and
    /// of the sine.
    pub squares: [f64; 2],
}

impl Kernel {
    pub fn is_around_axis(self) -> bool {
        matches!(self, Kernel::Ring | Kernel::Current)
    }

    pub fn at(self, x: &Place, y: &Place) -> Values {
        let way = std::array::from_fn(|i| x.point[i] - y.point[i]);
        let square = dot(way, way);
        match self {
            Kernel::Plane(length) => {
                let potential = -(square / (length * length)).ln() / (4.0 * PI);
                Values {
                    potential,
                    mutual: potential,
                    dipole: dot(way, y.normal) / (2.0 * PI * square),
                    squares: [0.0; 2],
                }
            }
            Kernel::Space => {
                let potential = 1.0 / (4.0 * PI * square.sqrt());
                Values {
                    potential,
                    mutual: potential,
                    dipole: dot(way, y.normal) * potential / square,
                    squares: [0.0; 2],
                }
            }
            Kernel::Ring => ring(x, y),
            Kernel::Current => current(x, y),
        }
    }

    /// What integrals over a line contain in addition.
    pub fn weight(self, x: &Place, y: &Place) -> f64 {
        match self {
            Kernel::Ring | Kernel::Current => 2.0 * PI * x.point[0] * y.point[0],
            _ => 1.0,
        }
    }

    /// The same for integrals over one line alone.
    pub fn own_weight(self, x: &Place) -> f64 {
        match self {
            Kernel::Ring | Kernel::Current => 2.0 * PI * x.point[0],
            _ => 1.0,
        }
    }
}

/// Complete elliptic integrals of the first and the second kind for `m`, given `1 - m`, from
/// arithmetic and geometric means.
fn elliptic(rest: f64) -> [f64; 2] {
    let (mut a, mut b) = (1.0, rest.sqrt());
    let mut sum = 1.0 - (1.0 - rest) / 2.0;
    let mut power = 0.5;
    for _ in 0..10 {
        let half = (a - b) / 2.0;
        (a, b) = ((a + b) / 2.0, (a * b).sqrt());
        power *= 2.0;
        sum -= power * half * half;
        if half < 1e-9 * a {
            break;
        }
    }
    let first = PI / (2.0 * a);
    [first, first * sum]
}

/// `((2 - m) K - 2 E) / m`, where both parts nearly cancel for a small `m`.
fn mutual(m: f64, [first, second]: [f64; 2]) -> f64 {
    const SMALL: f64 = 0.05;
    const TERMS: usize = 9;
    if m > SMALL {
        return ((2.0 - m) * first - 2.0 * second) / m;
    }
    // From the series of both integrals
    let mut square = 1.0;
    let mut power = 1.0;
    let mut sum = 0.0;
    for n in 1..=TERMS {
        let n = n as f64;
        let next = square * ((2.0 * n - 1.0) / (2.0 * n)).powi(2);
        sum += power * (next * 4.0 * n / (2.0 * n - 1.0) - square);
        square = next;
        power *= m;
    }
    PI / 2.0 * sum
}

/// Integrals over the angle between two points on rings.
pub(super) struct Around {
    /// Of the inverse distance times powers of the cosine.
    pub potentials: [f64; 3],
    /// Of the inverse third power of the distance times powers of the cosine.
    cubes: [f64; 3],
}

impl Around {
    pub fn new([r, z, _]: Point, [s, w, _]: Point) -> Self {
        /// Below this, points are far away compared to the smaller ring.
        const SMALL: f64 = 1e-5;
        let nearest = (r - s).powi(2) + (z - w).powi(2);
        let farthest = (r + s).powi(2) + (z - w).powi(2);
        let m = 4.0 * r * s / farthest;
        let [first, second] = elliptic(nearest / farthest);
        let factor = 1.0 / (PI * farthest.sqrt());
        let potentials = [factor * first, factor * mutual(m, [first, second])];
        // The square of the distance is the mean minus the product times the cosine.
        let mean = (nearest + farthest) / 2.0;
        let product = 2.0 * r * s;
        if m < SMALL {
            let cube = 1.0 / (2.0 * mean * mean.sqrt());
            return Around {
                potentials: [potentials[0], potentials[1], potentials[0] / 2.0],
                cubes: [cube, 0.75 * product / mean * cube, cube / 2.0],
            };
        }
        let cube = factor * second / nearest;
        let next = (mean * cube - potentials[0]) / product;
        let last = (mean * next - potentials[1]) / product;
        let square = (2.0 * mean / product * potentials[1] + potentials[0]) / 3.0;
        Around {
            potentials: [potentials[0], potentials[1], square],
            cubes: [cube, next, last],
        }
    }

    /// The derivative of the potential times a power of the cosine.
    pub fn dipole(&self, x: &Place, y: &Place, power: usize) -> f64 {
        let ([r, z, _], [s, w, _]) = (x.point, y.point);
        let [cube, next] = [self.cubes[power], self.cubes[power + 1]];
        -(y.normal[0] * (s * cube - r * next) + y.normal[1] * (w - z) * cube)
    }
}

fn ring(x: &Place, y: &Place) -> Values {
    let around = Around::new(x.point, y.point);
    Values {
        potential: around.potentials[0],
        mutual: around.potentials[1],
        dipole: around.dipole(x, y, 0),
        squares: [0.0; 2],
    }
}

/// The part of a vector around the axis along a fixed direction changes with the cosine of
/// the angle.
fn current(x: &Place, y: &Place) -> Values {
    let around = Around::new(x.point, y.point);
    let [potential, mutual, square] = around.potentials;
    Values {
        potential: mutual,
        mutual,
        dipole: around.dipole(x, y, 1),
        squares: [square, potential - square],
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::exterior::panel::{FLUXES, TRACES};

    fn place(point: [f64; 3], normal: [f64; 3]) -> Place {
        Place {
            point,
            normal,
            weight: 1.0,
            traces: [0.0; TRACES],
            curls: [[0.0; 3]; TRACES],
            fluxes: [0.0; FLUXES],
            shares: [0.0; 3],
        }
    }

    #[test]
    fn rings_consist_of_points() {
        for (r, s, height) in [(1.0, 1.1, 0.2), (0.01, 2.0, 1.0), (3.0, 0.5, -4.0)] {
            let normal = [0.6, 0.8];
            let x = place([r, 0.0, 0.0], [0.0; 3]);
            let y = place([s, height, 0.0], [normal[0], normal[1], 0.0]);
            let found = [Kernel::Ring, Kernel::Current].map(|kernel| kernel.at(&x, &y));
            const COUNT: usize = 2000;
            let mut expected = [0.0; 6];
            for i in 0..COUNT {
                let (sin, cos) = (2.0 * PI * (i as f64 + 0.5) / COUNT as f64).sin_cos();
                let x = place([r, 0.0, 0.0], [0.0; 3]);
                let normal = [normal[0] * cos, normal[0] * sin, normal[1]];
                let part = Kernel::Space.at(&x, &place([s * cos, s * sin, height], normal));
                let step = 2.0 * PI / COUNT as f64;
                let square = part.potential * cos * cos;
                let parts = [
                    part.potential,
                    part.potential * cos,
                    part.dipole,
                    part.dipole * cos,
                    square,
                    part.potential - square,
                ];
                for (sum, part) in expected.iter_mut().zip(parts) {
                    *sum += part * step;
                }
            }
            let [ring, current] = found;
            let found = [
                ring.potential,
                current.potential,
                ring.dipole,
                current.dipole,
                current.squares[0],
                current.squares[1],
            ];
            for (found, expected) in found.iter().zip(expected) {
                assert!(
                    (found - expected).abs() < 1e-10 * expected.abs().max(1e-3),
                    "{found} {expected}"
                );
            }
        }
    }
}
