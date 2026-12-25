//! Lines along a vector field, at about equal distances from each other.
//!
//! Lines start next to others, at a chosen distance, and end where they come much closer
//! to one, after Jobard and Lefer. Places that this does not reach get lines of their own.

use std::collections::{HashMap, VecDeque};

use weakform_mesh::{Mesh, Point};

/// A vector field in the cells of a mesh.
pub(crate) trait Flow {
    fn mesh(&self) -> &Mesh;
    /// The vector at a point of a cell, given by its barycentric coordinates, or nothing
    /// where the field does not exist.
    fn vector(&self, cell: usize, coordinates: &[f64]) -> Option<Point>;
}

/// A point of a line: its cell and its barycentric coordinates there.
#[derive(Clone, Debug)]
pub(crate) struct Place {
    pub cell: usize,
    pub coordinates: Vec<f64>,
    pub position: Point,
}

/// The most points of all lines together, which limits the time for strange fields.
const MOST_POINTS: usize = 400_000;
/// Steps for the distance between two lines.
const STEPS: f64 = 5.0;
/// How close lines can come, compared with their distance at the beginning.
const CLOSEST: f64 = 0.5;

fn add(a: Point, b: Point, factor: f64) -> Point {
    std::array::from_fn(|i| a[i] + factor * b[i])
}

fn dot(a: Point, b: Point) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn cross(a: Point, b: Point) -> Point {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

fn distance(a: Point, b: Point) -> f64 {
    let difference = add(a, b, -1.0);
    dot(difference, difference).sqrt()
}

/// The barycentric coordinates of a point in a triangle or a tetrahedron.
fn coordinates(mesh: &Mesh, cell: usize, point: Point) -> Vec<f64> {
    let [a, b, c, d] = mesh.cell_points(cell);
    let from = |p: Point| add(p, a, -1.0);
    let (u, v, p) = (from(b), from(c), from(point));
    if mesh.dimension() == 2 {
        let area = u[0] * v[1] - u[1] * v[0];
        let second = (p[0] * v[1] - p[1] * v[0]) / area;
        let third = (u[0] * p[1] - u[1] * p[0]) / area;
        return vec![1.0 - second - third, second, third];
    }
    let w = from(d);
    let volume = dot(u, cross(v, w));
    let second = dot(p, cross(v, w)) / volume;
    let third = dot(u, cross(p, w)) / volume;
    let fourth = dot(u, cross(v, p)) / volume;
    vec![1.0 - second - third - fourth, second, third, fourth]
}

/// Finds a point by going from cell to cell, unless a boundary is in the way.
fn locate(mesh: &Mesh, mut cell: usize, position: Point) -> Option<Place> {
    /// More cells than between two points of a line, even if they are small.
    const MOST: usize = 500;
    for _ in 0..MOST {
        let coordinates = coordinates(mesh, cell, position);
        let smallest = coordinates.iter().enumerate();
        let (facet, smallest) = smallest.min_by(|a, b| a.1.total_cmp(b.1))?;
        if *smallest >= -1e-9 {
            return Some(Place {
                cell,
                coordinates,
                position,
            });
        }
        cell = mesh.neighbor(cell, facet)?;
    }
    None
}

/// Points of lines, in cubes as large as the distance between lines.
struct Crowd {
    distance: f64,
    cubes: HashMap<[i64; 3], Vec<Point>>,
}

impl Crowd {
    fn cube(&self, position: Point) -> [i64; 3] {
        position.map(|x| (x / self.distance).floor() as i64)
    }

    fn add(&mut self, position: Point) {
        let cube = self.cube(position);
        self.cubes.entry(cube).or_default().push(position);
    }

    /// Whether a point is within a part of the distance.
    fn is_near(&self, position: Point, part: f64) -> bool {
        let [i, j, k] = self.cube(position);
        let reach = part * self.distance;
        (0..27).any(|n| {
            let cube = [i + n % 3 - 1, j + n / 3 % 3 - 1, k + n / 9 - 1];
            let points = self.cubes.get(&cube).into_iter().flatten();
            points
                .into_iter()
                .any(|point| distance(*point, position) < reach)
        })
    }
}

struct Tracer<'a, F> {
    flow: &'a F,
    crowd: Crowd,
    /// Vectors below this do not count.
    smallest: f64,
    longest: f64,
}

impl<F: Flow> Tracer<'_, F> {
    /// The direction of the field at a place.
    fn direction(&self, place: &Place) -> Option<Point> {
        let vector = self.flow.vector(place.cell, &place.coordinates)?;
        let size = dot(vector, vector).sqrt();
        (size.is_finite() && size > self.smallest).then(|| vector.map(|x| x / size))
    }

    /// The next point after a step by the classical method of fourth order, without which
    /// lines around a point would be spirals.
    fn step(&self, place: &Place, length: f64) -> Option<Place> {
        let mesh = self.flow.mesh();
        let first = self.direction(place)?;
        let mut sum = first;
        let mut last = first;
        let mut cell = place.cell;
        for (part, weight) in [(0.5, 2.0), (0.5, 2.0), (1.0, 1.0)] {
            let position = add(place.position, last, part * length);
            let middle = locate(mesh, cell, position)?;
            cell = middle.cell;
            last = self.direction(&middle)?;
            sum = add(sum, last, weight);
        }
        locate(mesh, cell, add(place.position, sum, length / 6.0))
    }

    /// Follows the field in one direction. Returns whether the line is closed.
    fn follow(&self, seed: &Place, sign: f64, line: &mut Vec<Place>) -> bool {
        /// How often a step is halved at the end, so that lines reach boundaries.
        const HALVINGS: usize = 6;
        let step = self.crowd.distance / STEPS;
        let mut own = Crowd {
            distance: self.crowd.distance,
            cubes: HashMap::new(),
        };
        // Points of the line itself count as others when it has moved away from them.
        let mut recent: VecDeque<Point> = VecDeque::new();
        let recent_count = (3.0 * STEPS) as usize;
        let mut last = seed.clone();
        let mut travelled = 0.0;
        while travelled < self.longest {
            let Some(next) = self.step(&last, sign * step) else {
                let mut part = step;
                for _ in 0..HALVINGS {
                    part /= 2.0;
                    if let Some(next) = self.step(&last, sign * part) {
                        last = next;
                        line.push(last.clone());
                    }
                }
                return false;
            };
            travelled += step;
            let position = next.position;
            let is_back = distance(position, seed.position) < 0.8 * step;
            if travelled > 3.0 * step && is_back {
                line.push(seed.clone());
                return true;
            }
            if self.crowd.is_near(position, CLOSEST) || own.is_near(position, 0.5 * CLOSEST) {
                return false;
            }
            recent.push_back(position);
            if recent.len() > recent_count {
                own.add(recent.pop_front().unwrap_or(position));
            }
            line.push(next.clone());
            last = next;
        }
        false
    }

    /// The line through a point.
    fn trace(&self, seed: &Place) -> Vec<Place> {
        let mut forward = Vec::new();
        if self.follow(seed, 1.0, &mut forward) {
            forward.insert(0, seed.clone());
            return forward;
        }
        let mut line = Vec::new();
        self.follow(seed, -1.0, &mut line);
        line.reverse();
        line.push(seed.clone());
        line.extend(forward);
        line
    }
}

/// The points of a regular grid that are in cells, the first one of each.
fn grid(mesh: &Mesh, spacing: f64) -> Vec<Place> {
    let count = mesh.dimension() + 1;
    let mut found: HashMap<[i64; 3], Place> = HashMap::new();
    for cell in 0..mesh.cell_count() {
        let points = mesh.cell_points(cell);
        let range = |axis: usize| {
            if axis >= mesh.dimension() {
                return 0..=0;
            }
            let values = points[..count].iter().map(|p| p[axis] / spacing - 0.5);
            let low = values.clone().fold(f64::INFINITY, f64::min);
            let high = values.fold(f64::NEG_INFINITY, f64::max);
            low.ceil() as i64..=high.floor() as i64
        };
        for i in range(0) {
            for j in range(1) {
                for k in range(2) {
                    let index = [i, j, k];
                    if found.contains_key(&index) {
                        continue;
                    }
                    let position = std::array::from_fn(|axis| match axis < mesh.dimension() {
                        true => (index[axis] as f64 + 0.5) * spacing,
                        false => 0.0,
                    });
                    let coordinates = coordinates(mesh, cell, position);
                    if coordinates.iter().all(|part| *part >= -1e-9) {
                        let place = Place {
                            cell,
                            coordinates,
                            position,
                        };
                        found.insert(index, place);
                    }
                }
            }
        }
    }
    let mut places: Vec<([i64; 3], Place)> = found.into_iter().collect();
    places.sort_by_key(|(index, _)| *index);
    places.into_iter().map(|(_, place)| place).collect()
}

/// Lines at about a distance from each other.
pub(crate) fn streamlines(flow: &impl Flow, spacing: f64) -> Vec<Vec<Place>> {
    /// The part of the largest vector below which the field counts as zero.
    const NOTHING: f64 = 1e-6;
    /// Lines that are shorter than this many distances say nothing.
    const SHORTEST: f64 = 1.0;
    let mesh = flow.mesh();
    let mut seeds: Vec<(f64, Place)> = grid(mesh, spacing)
        .into_iter()
        .filter_map(|place| {
            let vector = flow.vector(place.cell, &place.coordinates)?;
            let size = dot(vector, vector).sqrt();
            size.is_finite().then_some((size, place))
        })
        .collect();
    seeds.sort_by(|a, b| b.0.total_cmp(&a.0));
    let largest = seeds.first().map_or(0.0, |(size, _)| *size);
    if largest <= 0.0 {
        return Vec::new();
    }
    let size = crate::plot::extent(mesh).into_iter().sum::<f64>();
    let mut tracer = Tracer {
        flow,
        crowd: Crowd {
            distance: spacing,
            cubes: HashMap::new(),
        },
        smallest: NOTHING * largest,
        longest: 5.0 * size,
    };
    let mut lines: Vec<Vec<Place>> = Vec::new();
    let mut count = 0;
    let mut seeds = seeds.into_iter().map(|(_, place)| place);
    // Places next to the lines that are there
    let mut waiting: VecDeque<Place> = VecDeque::new();
    while count < MOST_POINTS {
        let Some(seed) = waiting.pop_front().or_else(|| seeds.next()) else {
            break;
        };
        // Rounding must not refuse places at exactly this distance.
        if tracer.crowd.is_near(seed.position, 0.98) {
            continue;
        }
        let line = tracer.trace(&seed);
        let pairs = line.iter().zip(line.iter().skip(1));
        let length: f64 = pairs.map(|(a, b)| distance(a.position, b.position)).sum();
        if length < SHORTEST * spacing {
            continue;
        }
        for place in &line {
            tracer.crowd.add(place.position);
        }
        for place in line.iter().step_by(STEPS as usize) {
            let Some(along) = tracer.direction(place) else {
                continue;
            };
            // Two directions across the line, of which the second one leaves the plane.
            let axis = match along[2].abs() < 0.9 {
                true => [0.0, 0.0, 1.0],
                false => [1.0, 0.0, 0.0],
            };
            let first = cross(along, axis);
            let size = dot(first, first).sqrt();
            let first = first.map(|x| x / size);
            let second = cross(along, first);
            let directions = [first, second];
            for direction in &directions[..mesh.dimension() - 1] {
                for sign in [-1.0, 1.0] {
                    let position = add(place.position, *direction, sign * spacing);
                    waiting.extend(locate(mesh, place.cell, position));
                }
            }
        }
        count += line.len();
        lines.push(line);
    }
    lines
}

#[cfg(test)]
mod tests {
    use super::*;
    use weakform_mesh::rectangle_mesh;

    struct Turning(Mesh);

    impl Flow for Turning {
        fn mesh(&self) -> &Mesh {
            &self.0
        }

        fn vector(&self, cell: usize, coordinates: &[f64]) -> Option<Point> {
            let points = self.0.cell_points(cell);
            let [x, y] = [0, 1].map(|axis| {
                let terms = coordinates.iter().zip(points);
                terms.map(|(part, point)| part * point[axis]).sum::<f64>()
            });
            Some([-y, x, 0.0])
        }
    }

    #[test]
    fn lines_around_a_point_are_closed_circles() {
        let flow = Turning(rectangle_mesh([-1.0, -1.0], [1.0, 1.0], [12, 12]));
        const SPACING: f64 = 0.1;
        let lines = streamlines(&flow, SPACING);
        let radius = |place: &Place| place.position[0].hypot(place.position[1]);
        let mut radii = Vec::new();
        for line in &lines {
            let first = radius(&line[0]);
            let largest = line.iter().map(|p| (radius(p) - first).abs());
            assert!(largest.fold(0.0, f64::max) < 1e-3 * SPACING.max(first));
            let ends = [&line[0], &line[line.len() - 1]].map(|place| place.position);
            if first < 0.9 {
                assert!(distance(ends[0], ends[1]) < 0.5 * SPACING, "{first}");
                radii.push(first);
            }
        }
        // They cover everything without being too close to each other.
        radii.sort_by(f64::total_cmp);
        assert!(radii.len() >= 7, "{radii:?}");
        let gaps = radii.windows(2).map(|pair| pair[1] - pair[0]);
        for gap in gaps {
            assert!((0.45 * SPACING..2.1 * SPACING).contains(&gap), "{radii:?}");
        }
    }
}
