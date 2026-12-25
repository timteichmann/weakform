//! How much surfaces see of each other.

use std::cell::Cell;
use std::collections::BTreeMap;
use std::ops::Range;

use weakform_geometry::vector::{Point, add, cross, dot, norm, scale, sub};
use weakform_linalg::{for_each_chunk, schur_complement};

/// A flat piece of a surface: a point, a segment, a triangle or a quadrilateral for one,
/// two and three dimensions.
#[derive(Clone, Debug)]
pub struct Patch {
    pub corners: Vec<Point>,
    /// Towards the side that radiates.
    pub normal: Point,
}

/// A movement or reflection of space.
#[derive(Clone, Copy, Debug)]
pub struct Image {
    axes: [Point; 3],
    offset: Point,
    /// Number of images with the same view, for which it stands. None for the others.
    weight: f64,
}

impl Image {
    pub const SAME: Image = Image {
        axes: [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
        offset: [0.0; 3],
        weight: 1.0,
    };

    /// A turn around the third axis.
    pub fn turn(angle: f64) -> Self {
        let (sin, cos) = angle.sin_cos();
        Image {
            axes: [[cos, sin, 0.0], [-sin, cos, 0.0], [0.0, 0.0, 1.0]],
            ..Image::SAME
        }
    }

    /// A reflection at the plane where a coordinate has a value.
    pub fn mirror(axis: usize, position: f64) -> Self {
        let mut image = Image::SAME;
        image.axes[axis][axis] = -1.0;
        image.offset[axis] = 2.0 * position;
        image
    }

    /// This image, standing for a number of them with the same view.
    pub fn weighted(self, weight: f64) -> Self {
        Image { weight, ..self }
    }

    /// This image of another one.
    pub fn after(&self, first: &Image) -> Self {
        Image {
            axes: first.axes.map(|axis| self.turned(axis)),
            offset: self.moved(first.offset),
            weight: self.weight * first.weight,
        }
    }

    fn turned(&self, vector: Point) -> Point {
        let [x, y, z] = self.axes;
        add(
            add(scale(x, vector[0]), scale(y, vector[1])),
            scale(z, vector[2]),
        )
    }

    fn moved(&self, point: Point) -> Point {
        add(self.turned(point), self.offset)
    }

    fn patch(&self, patch: &Patch) -> Patch {
        Patch {
            corners: patch.corners.iter().map(|&p| self.moved(p)).collect(),
            normal: self.turned(patch.normal),
        }
    }
}

fn center(corners: &[Point]) -> Point {
    let sum = corners.iter().fold([0.0; 3], |sum, &p| add(sum, p));
    scale(sum, 1.0 / corners.len() as f64)
}

impl Patch {
    /// The area or, in two dimensions, the length.
    pub fn area(&self) -> f64 {
        match self.corners.as_slice() {
            [a, b] => norm(sub(*b, *a)),
            [first, rest @ ..] if rest.len() > 1 => {
                let parts = rest.windows(2);
                parts.map(|p| triangle_area([*first, p[0], p[1]])).sum()
            }
            _ => 1.0,
        }
    }

    fn center(&self) -> Point {
        center(&self.corners)
    }

    /// Distance from the center to the farthest corner.
    fn radius(&self) -> f64 {
        let center = self.center();
        let distances = self.corners.iter().map(|&p| norm(sub(p, center)));
        distances.fold(0.0, f64::max)
    }

    /// Whether a part of the other patch is in front of this one.
    fn faces(&self, other: &Patch) -> bool {
        let tolerance = 1e-9 * (self.radius() + other.radius());
        let origin = self.corners[0];
        let mut heights = other
            .corners
            .iter()
            .map(|&p| dot(sub(p, origin), self.normal));
        heights.any(|height| height > tolerance)
    }
}

fn triangle_area([a, b, c]: [Point; 3]) -> f64 {
    norm(cross(sub(b, a), sub(c, a))) / 2.0
}

/// Everything that blocks the view, sorted into boxes for a quick search.
struct Obstacles {
    /// Triangles, or segments whose last corner repeats the second one.
    shapes: Vec<[Point; 3]>,
    boxes: Vec<Bounds>,
    is_planar: bool,
}

struct Bounds {
    low: Point,
    high: Point,
    shapes: Range<usize>,
    /// The second half; the first one follows directly.
    second: Option<usize>,
}

/// Shares of a segment next to its ends that do not count as blocked.
const MARGIN: f64 = 1e-7;

impl Obstacles {
    fn new(outlines: impl Iterator<Item = Vec<Point>>, is_planar: bool) -> Self {
        let shapes = outlines.flat_map(|corners| -> Vec<[Point; 3]> {
            match corners.as_slice() {
                [a, b] => vec![[*a, *b, *b]],
                [first, rest @ ..] => {
                    let pairs = rest.windows(2);
                    pairs.map(|pair| [*first, pair[0], pair[1]]).collect()
                }
                [] => Vec::new(),
            }
        });
        let mut obstacles = Obstacles {
            shapes: shapes.collect(),
            boxes: Vec::new(),
            is_planar,
        };
        if !obstacles.shapes.is_empty() {
            obstacles.divide(0..obstacles.shapes.len());
        }
        obstacles
    }

    fn divide(&mut self, range: Range<usize>) {
        let points = self.shapes[range.clone()].iter().flatten();
        let mut low = [f64::INFINITY; 3];
        let mut high = [f64::NEG_INFINITY; 3];
        for point in points {
            for axis in 0..3 {
                low[axis] = low[axis].min(point[axis]);
                high[axis] = high[axis].max(point[axis]);
            }
        }
        let index = self.boxes.len();
        self.boxes.push(Bounds {
            low,
            high,
            shapes: range.clone(),
            second: None,
        });
        if range.len() <= 4 {
            return;
        }
        let widths: [f64; 3] = std::array::from_fn(|axis| high[axis] - low[axis]);
        let axis = (0..3).max_by(|&a, &b| widths[a].total_cmp(&widths[b]));
        let axis = axis.unwrap_or(0);
        let middle = range.len() / 2;
        self.shapes[range.clone()].select_nth_unstable_by(middle, |a, b| {
            let [a, b] = [a, b].map(|shape| shape[0][axis] + shape[1][axis] + shape[2][axis]);
            a.total_cmp(&b)
        });
        self.divide(range.start..range.start + middle);
        self.boxes[index].second = Some(self.boxes.len());
        self.divide(range.start + middle..range.end);
    }

    /// Whether something is between two points. `last` is the shape that was found before,
    /// which is likely to be in the way again.
    fn block(&self, from: Point, to: Point, last: &Cell<usize>) -> bool {
        let direction = sub(to, from);
        let known = self.shapes.get(last.get());
        if known.is_some_and(|shape| self.crosses(shape, from, direction)) {
            return true;
        }
        let inverse = direction.map(|x| 1.0 / x);
        let mut stack = [0usize; 64];
        let mut depth = usize::from(!self.boxes.is_empty());
        while depth > 0 {
            depth -= 1;
            let index = stack[depth];
            let bounds = &self.boxes[index];
            let (mut start, mut end) = (MARGIN, 1.0 - MARGIN);
            for axis in 0..3 {
                if direction[axis] == 0.0 {
                    if from[axis] < bounds.low[axis] || from[axis] > bounds.high[axis] {
                        start = f64::INFINITY;
                    }
                    continue;
                }
                let a = (bounds.low[axis] - from[axis]) * inverse[axis];
                let b = (bounds.high[axis] - from[axis]) * inverse[axis];
                // Flat boxes must not vanish due to rounding.
                start = start.max(a.min(b) - 1e-12);
                end = end.min(a.max(b) + 1e-12);
            }
            if start > end {
                continue;
            }
            match bounds.second {
                Some(second) => {
                    stack[depth] = second;
                    stack[depth + 1] = index + 1;
                    depth += 2;
                }
                None => {
                    let crosses =
                        |&index: &usize| self.crosses(&self.shapes[index], from, direction);
                    if let Some(index) = bounds.shapes.clone().find(crosses) {
                        last.set(index);
                        return true;
                    }
                }
            }
        }
        false
    }

    fn crosses(&self, &[a, b, c]: &[Point; 3], from: Point, direction: Point) -> bool {
        let is_between = |t: f64| t > MARGIN && t < 1.0 - MARGIN;
        let edge = sub(b, a);
        if self.is_planar {
            let turned = |p: Point, q: Point| p[0] * q[1] - p[1] * q[0];
            let determinant = turned(direction, edge);
            if determinant.abs() <= 1e-12 * norm(direction) * norm(edge) {
                return false;
            }
            let offset = sub(a, from);
            let along = turned(offset, direction) / determinant;
            return (-1e-9..=1.0 + 1e-9).contains(&along)
                && is_between(turned(offset, edge) / determinant);
        }
        let other = sub(c, a);
        let normal = cross(direction, other);
        let determinant = dot(edge, normal);
        if determinant.abs() <= 1e-12 * norm(direction) * norm(edge) * norm(other) {
            return false;
        }
        let offset = sub(from, a);
        let u = dot(offset, normal) / determinant;
        if !(-1e-9..=1.0 + 1e-9).contains(&u) {
            return false;
        }
        let turned = cross(offset, edge);
        let v = dot(direction, turned) / determinant;
        v >= -1e-9 && u + v <= 1.0 + 1e-9 && is_between(dot(other, turned) / determinant)
    }
}

/// Lines of sight of a single thread.
struct Rays<'a> {
    obstacles: &'a Obstacles,
    /// The shape that blocked the last one.
    last: Cell<usize>,
}

impl Rays<'_> {
    fn block(&self, from: Point, to: Point) -> bool {
        self.obstacles.block(from, to, &self.last)
    }
}

/// Removes the part of a polygon or segment that is behind a plane.
fn clip(corners: &[Point], origin: Point, normal: Point) -> Vec<Point> {
    let height = |p: Point| dot(sub(p, origin), normal);
    let mut result = Vec::with_capacity(corners.len() + 1);
    let count = corners.len();
    // A segment has only one side.
    let sides = if count == 2 { 1 } else { count };
    if count == 2 && height(corners[0]) >= 0.0 {
        result.push(corners[0]);
    }
    for i in 0..sides {
        let [a, b] = [corners[i], corners[(i + 1) % count]];
        let [from, to] = [height(a), height(b)];
        if (from < 0.0) != (to < 0.0) {
            result.push(add(a, scale(sub(b, a), from / (from - to))));
        }
        if to >= 0.0 {
            result.push(b);
        }
    }
    result
}

/// The part of what a point radiates that reaches a polygon in front of it.
fn view_of_polygon(point: Point, normal: Point, polygon: &[Point]) -> f64 {
    let clipped = clip(polygon, point, normal);
    let rays = clipped.iter().map(|&corner| {
        let ray = sub(corner, point);
        let length = norm(ray);
        if length > 0.0 {
            scale(ray, 1.0 / length)
        } else {
            ray
        }
    });
    let rays: Vec<Point> = rays.collect();
    let mut sum = 0.0;
    for (i, &ray) in rays.iter().enumerate() {
        let next = rays[(i + 1) % rays.len()];
        let axis = cross(ray, next);
        let size = norm(axis);
        if size > 1e-14 {
            sum += size.atan2(dot(ray, next)) * dot(axis, normal) / size;
        }
    }
    sum.abs() / std::f64::consts::TAU
}

/// Divides a segment, triangle or quadrilateral into equal parts and returns points in
/// their middles.
fn targets(corners: &[Point]) -> Vec<Point> {
    let middle = |a: Point, b: Point| scale(add(a, b), 0.5);
    match corners {
        [a, b, c] => {
            let [ab, bc, ca] = [middle(*a, *b), middle(*b, *c), middle(*c, *a)];
            let parts = [[*a, ab, ca], [*b, bc, ab], [*c, ca, bc], [ab, bc, ca]];
            parts.iter().map(|part| center(part)).collect()
        }
        _ => {
            let middle = center(corners);
            corners
                .iter()
                .map(|&p| scale(add(p, middle), 0.5))
                .collect()
        }
    }
}

/// The integral over a triangle of the view of a patch from there.
fn view_from_triangle(
    triangle: [Point; 3],
    normal: Point,
    patch: &Patch,
    rays: &Rays,
    (seed, depth): (u64, usize),
) -> f64 {
    let middle = center(&triangle);
    let radius = triangle
        .iter()
        .map(|&p| norm(sub(p, middle)))
        .fold(0.0, f64::max);
    // At least this far away.
    let gap = norm(sub(patch.center(), middle)) - patch.radius();
    if gap < 2.0 * radius && depth > 0 {
        let [a, b, c] = triangle;
        let half = |a: Point, b: Point| scale(add(a, b), 0.5);
        let [ab, bc, ca] = [half(a, b), half(b, c), half(c, a)];
        let parts = [[a, ab, ca], [b, bc, ab], [c, ca, bc], [ab, bc, ca]];
        let parts = parts.into_iter();
        return parts
            .zip(1..)
            .map(|(part, index)| {
                let place = (4 * seed + index, depth - 1);
                view_from_triangle(part, normal, patch, rays, place)
            })
            .sum();
    }
    let points = if gap > 15.0 * radius {
        vec![middle]
    } else {
        // The rule of degree two.
        triangle
            .iter()
            .map(|&p| scale(add(p, middle), 0.5))
            .collect()
    };
    let targets = targets(&patch.corners);
    let mut sum = 0.0;
    // For distant patches, one line from each point is enough on average.
    let is_near = gap < 4.0 * (radius + patch.radius());
    for (number, &point) in points.iter().enumerate() {
        let view = view_of_polygon(point, normal, &patch.corners);
        if view > 0.0 {
            // In regular meshes, many lines would hit the edges of obstacles exactly.
            // Irregular ones do not favor either side.
            let chosen = (0u64..)
                .zip(&targets)
                .filter(|(index, _)| is_near || *index as usize % 3 == number);
            let targets: Vec<Point> = chosen
                .map(|(index, &target)| {
                    let corner = patch.corners[index as usize % patch.corners.len()];
                    let shift = 0.3 * noise(16 * seed + 4 * number as u64 + index);
                    add(target, scale(sub(corner, target), shift))
                })
                .collect();
            let is_open = |&&target: &&Point| {
                dot(sub(target, point), normal) > 0.0 && !rays.block(point, target)
            };
            let in_front = |&&target: &&Point| dot(sub(target, point), normal) > 0.0;
            let open = targets.iter().filter(is_open).count();
            let count = targets.iter().filter(in_front).count();
            // If only a small corner is in front, nothing is known about it.
            sum += view
                * if count == 0 {
                    1.0
                } else {
                    open as f64 / count as f64
                };
        }
    }
    sum * triangle_area(triangle) / points.len() as f64
}

/// A reproducible pseudorandom number between -0.5 and 0.5.
fn noise(seed: u64) -> f64 {
    let mut x = seed.wrapping_add(1).wrapping_mul(0x9E37_79B9_7F4A_7C15);
    x = (x ^ (x >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    x = (x ^ (x >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    x ^= x >> 31;
    x as f64 / u64::MAX as f64 - 0.5
}

/// `seed` stands for the pair of patches. Choices that depend on it stay the same as the
/// patches move, so that the view does not jump.
fn view_from(from: &Patch, to: &Patch, rays: &Rays, seed: u64) -> f64 {
    let pairs = from.corners[1..].windows(2);
    let triangles = pairs.map(|pair| [from.corners[0], pair[0], pair[1]]);
    triangles
        .zip(0..)
        .map(|(t, index)| {
            view_from_triangle(t, from.normal, to, rays, (1000 * (4 * seed + index), 3))
        })
        .sum()
}

/// The view between two segments by crossed strings, which is exact as long as nothing is in
/// between.
fn view_of_segments(from: &Patch, to: &Patch, rays: &Rays) -> f64 {
    let a = clip(&from.corners, to.corners[0], to.normal);
    let b = clip(&to.corners, from.corners[0], from.normal);
    let ([a, b], [c, d]) = (a.as_slice(), b.as_slice()) else {
        return 0.0;
    };
    // Strings that cross minus those that do not.
    let strings = |a: Point, b: Point, c: Point, d: Point| {
        let length = |p: Point, q: Point| norm(sub(p, q));
        (length(a, c) + length(b, d) - length(a, d) - length(b, c)).abs() / 2.0
    };
    const PARTS: usize = 4;
    let along = |p: Point, q: Point, t: f64| add(p, scale(sub(q, p), t / PARTS as f64));
    let mut open = 0.0;
    let mut blocked = 0;
    for i in 0..PARTS {
        for j in 0..PARTS {
            let [i, j] = [i, j].map(|index| index as f64);
            if rays.block(along(*a, *b, i + 0.5), along(*c, *d, j + 0.5)) {
                blocked += 1;
            } else {
                let [a, b] = [along(*a, *b, i), along(*a, *b, i + 1.0)];
                open += strings(a, b, along(*c, *d, j), along(*c, *d, j + 1.0));
            }
        }
    }
    if blocked == 0 {
        strings(*a, *b, *c, *d)
    } else {
        open
    }
}

/// Patches that exchange radiation as a single one.
#[derive(Clone, Debug)]
pub struct Union {
    /// The number of the united patch for each patch.
    pub numbers: Vec<usize>,
    /// Number of united patches.
    pub count: usize,
}

impl Union {
    /// Every patch stays alone.
    pub fn none(count: usize) -> Self {
        Union {
            numbers: (0..count).collect(),
            count,
        }
    }

    /// The sum of values of all patches for each united one.
    pub fn sums(&self, values: &[f64]) -> Vec<f64> {
        let mut sums = vec![0.0; self.count];
        for (&number, value) in self.numbers.iter().zip(values) {
            sums[number] += value;
        }
        sums
    }
}

/// Unites patches of the same kind until there are at most `largest`, or one for each kind
/// and direction.
///
/// The united ones have similar areas and contain neighbors that face the same side.
pub fn unite(patches: &[Patch], areas: &[f64], kinds: &[usize], largest: usize) -> Union {
    if patches.len() <= largest {
        return Union::none(patches.len());
    }
    // Both sides of a thin wall must stay apart.
    let side = |patch: &Patch| {
        let sizes = patch.normal.map(f64::abs);
        let axis = (0..3).max_by(|&a, &b| sizes[a].total_cmp(&sizes[b]));
        axis.map(|axis| (axis, patch.normal[axis] > 0.0))
    };
    let mut groups: BTreeMap<_, Vec<usize>> = BTreeMap::new();
    for (index, (patch, kind)) in patches.iter().zip(kinds).enumerate() {
        groups.entry((kind, side(patch))).or_default().push(index);
    }
    let total = |group: &[usize]| group.iter().map(|&i| areas[i]).sum::<f64>();
    let mut parts: Vec<(f64, Vec<usize>)> = groups
        .into_values()
        .map(|group| (total(&group), group))
        .collect();
    let mut done = Vec::new();
    // Halves the largest ones, all of a similar size at a time.
    while !parts.is_empty() && parts.len() + done.len() < largest {
        parts.sort_by(|a, b| b.0.total_cmp(&a.0));
        let room = largest - parts.len() - done.len();
        let limit = parts[0].0 / 2.0;
        let count = parts.iter().take(room).take_while(|part| part.0 >= limit);
        for (_, mut group) in parts.drain(..count.count()).collect::<Vec<_>>() {
            if group.len() == 1 {
                done.push(group);
                continue;
            }
            let centers = |axis: usize| group.iter().map(move |&i| patches[i].center()[axis]);
            let width = |axis: usize| {
                let ends = centers(axis).fold([f64::INFINITY, f64::NEG_INFINITY], |[a, b], x| {
                    [a.min(x), b.max(x)]
                });
                ends[1] - ends[0]
            };
            let axis = (0..3).max_by(|&a, &b| width(a).total_cmp(&width(b)));
            let axis = axis.unwrap_or(0);
            let half = group.len() / 2;
            let place = |i: usize| patches[i].center()[axis];
            group.select_nth_unstable_by(half, |&a, &b| place(a).total_cmp(&place(b)));
            let other = group.split_off(half);
            parts.extend([group, other].map(|group| (total(&group), group)));
        }
    }
    done.extend(parts.into_iter().map(|(_, group)| group));
    let mut numbers = vec![0; patches.len()];
    for (number, group) in done.iter().enumerate() {
        group.iter().for_each(|&i| numbers[i] = number);
    }
    Union {
        numbers,
        count: done.len(),
    }
}

/// The view of each united patch on each other one, including its images, times its area.
///
/// `images` must form a group, starting with [`Image::SAME`]. `obstacles` block the view
/// in addition to the patches, unless they are transparent. The result has one row for
/// each united patch and is symmetric.
pub fn view_areas(
    dimension: usize,
    patches: &[Patch],
    union: &Union,
    obstacles: &[Vec<Point>],
    images: &[Image],
) -> Vec<f64> {
    let count = patches.len();
    let moved: Vec<Vec<Patch>> = images
        .iter()
        .map(|image| patches.iter().map(|patch| image.patch(patch)).collect())
        .collect();
    let copies = images.iter().flat_map(|image| {
        let outlines = obstacles.iter();
        outlines.map(|corners| corners.iter().map(|&p| image.moved(p)).collect())
    });
    let outlines = moved.iter().flatten().map(|patch| patch.corners.clone());
    let obstacles = Obstacles::new(outlines.chain(copies), dimension == 2);
    let view = |from: usize, to: usize, rays: &Rays| -> f64 {
        let first = &patches[from];
        let parts = moved.iter().enumerate().map(|(index, moved)| {
            let second = &moved[to];
            let weight = images[index].weight;
            if weight == 0.0
                || (from == to && index == 0)
                || !first.faces(second)
                || !second.faces(first)
            {
                return 0.0;
            }
            let view = match dimension {
                1 => 1.0,
                2 => view_of_segments(first, second, rays),
                _ => {
                    let pair = ((from * count + to) * images.len() + index) as u64;
                    let there = view_from(first, second, rays, 2 * pair);
                    let back = view_from(second, first, rays, 2 * pair + 1);
                    (there + back) / 2.0
                }
            };
            weight * view
        });
        parts.sum()
    };
    let size = union.count;
    let mut groups = vec![Vec::new(); size];
    for (patch, &number) in union.numbers.iter().enumerate() {
        groups[number].push(patch);
    }
    let between = |row: usize, column: usize, rays: &Rays| -> f64 {
        let pairs = groups[row].iter().flat_map(|&from| {
            let others = groups[column].iter();
            others.map(move |&to| (from.min(to), from.max(to)))
        });
        pairs.map(|(from, to)| view(from, to, rays)).sum()
    };
    let mut views = vec![0.0; size * size];
    for_each_chunk(&mut views, size, |row, values| {
        let rays = Rays {
            obstacles: &obstacles,
            last: Cell::new(usize::MAX),
        };
        for (column, value) in values.iter_mut().enumerate().skip(row) {
            *value = between(row, column, &rays);
        }
    });
    for row in 0..size {
        for column in 0..row {
            views[row * size + column] = views[column * size + row];
        }
    }
    views
}

/// The part of the view of each patch that others fill.
pub fn filled_views(views: &[f64], areas: &[f64]) -> Vec<f64> {
    let rows = views.chunks(areas.len()).zip(areas);
    rows.map(|(row, area)| row.iter().sum::<f64>() / area)
        .collect()
}

/// Removes small errors from the views, so that patches see others nowhere twice and,
/// if the space is closed, everywhere.
pub fn balance_views(views: &mut [f64], areas: &[f64], is_closed: bool) {
    let count = areas.len();
    let mut factors = vec![1.0; count];
    for _ in 0..100 {
        let mut change = 0.0f64;
        let new: Vec<f64> = (0..count)
            .map(|i| {
                let row = views[i * count..(i + 1) * count].iter().zip(&factors);
                let sum: f64 = row.map(|(view, factor)| view * factor).sum();
                let wanted = areas[i] / (sum * factors[i]);
                let wanted = if is_closed { wanted } else { wanted.min(1.0) };
                if sum > 0.0 {
                    factors[i] * wanted.sqrt()
                } else {
                    1.0
                }
            })
            .collect();
        for (old, new) in factors.iter().zip(&new) {
            change = change.max((old - new).abs());
        }
        factors = new;
        if change < 1e-12 {
            break;
        }
    }
    for i in 0..count {
        for j in 0..count {
            views[i * count + j] *= factors[i] * factors[j];
        }
    }
}

/// What patches absorb per area.
pub struct Absorption {
    /// For what each other patch emits per area, row by row.
    pub factors: Vec<f64>,
    /// For a black environment that emits one unit per area.
    pub environment: Vec<f64>,
}

/// Computes what gray patches absorb after any number of reflections.
///
/// The views have to be symmetric. The environment fills what is left of them.
pub fn absorption(views: &[f64], areas: &[f64], emissivities: &[f64]) -> Absorption {
    let count = areas.len();
    let left = filled_views(views, areas).into_iter().zip(areas);
    let left: Vec<f64> = left
        .map(|(filled, area)| (1.0 - filled).max(0.0) * area)
        .collect();
    // The environment is the last one.
    let view = |row: usize, column: usize| match (row == count, column == count) {
        (true, true) => 0.0,
        (true, false) => left[column],
        (false, true) => left[row],
        (false, false) => views[row * count + column],
    };
    // What patches reflect is unknown. With `V` for the views, `s` for the square root of
    // reflectivity over area and `r` for the reflecting patches, the equations for it are
    // symmetric, and `V + V s (1 - s V s)⁻¹ s V` arrives.
    let reflecting = (0..count).filter(|&i| emissivities[i] < 1.0);
    let reflecting = reflecting.map(|i| (i, ((1.0 - emissivities[i]) / areas[i]).sqrt()));
    let reflecting: Vec<(usize, f64)> = reflecting.collect();
    let size = reflecting.len() + count + 1;
    let mut matrix = vec![0.0; size * size];
    for_each_chunk(&mut matrix, size, |row, values| {
        let (own, others) = values.split_at_mut(reflecting.len());
        let (patch, factor) = match row.checked_sub(own.len()) {
            None => reflecting[row],
            Some(patch) => (patch, 1.0),
        };
        for (value, &(other, scale)) in own.iter_mut().zip(&reflecting) {
            *value = -factor * scale * view(patch, other);
        }
        if row < reflecting.len() {
            own[row] += 1.0;
        }
        for (other, value) in others.iter_mut().enumerate() {
            *value = -factor * view(patch, other);
        }
    });
    let arriving = schur_complement(matrix, size, reflecting.len());
    let mut factors = Vec::with_capacity(count * count);
    let mut environment = Vec::with_capacity(count);
    for (row, (area, emissivity)) in arriving
        .chunks(count + 1)
        .zip(areas.iter().zip(emissivities))
    {
        let absorbed = |value: &f64| -value * emissivity / area;
        factors.extend(row[..count].iter().map(absorbed));
        environment.push(absorbed(&row[count]));
    }
    Absorption {
        factors,
        environment,
    }
}

#[cfg(test)]
mod tests {
    use std::f64::consts::PI;

    use super::*;

    fn total(views: &[f64], count: usize, from: Range<usize>, to: Range<usize>) -> f64 {
        from.flat_map(|i| to.clone().map(move |j| views[i * count + j]))
            .sum()
    }

    /// Divides a rectangle into triangles.
    fn rectangle(origin: Point, u: Point, v: Point, n: usize) -> Vec<Patch> {
        let normal = cross(u, v);
        let normal = scale(normal, 1.0 / norm(normal));
        let at = |i: usize, j: usize| {
            let [s, t] = [i, j].map(|k| k as f64 / n as f64);
            add(origin, add(scale(u, s), scale(v, t)))
        };
        let mut patches = Vec::new();
        for (i, j) in (0..n * n).map(|k| (k % n, k / n)) {
            let [a, b, c, d] = [at(i, j), at(i + 1, j), at(i + 1, j + 1), at(i, j + 1)];
            for corners in [vec![a, b, c], vec![a, c, d]] {
                patches.push(Patch { corners, normal });
            }
        }
        patches
    }

    #[test]
    fn squares_of_a_cube_see_known_parts() {
        let ([x, y, z], n) = ([[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]], 4);
        let mut patches = rectangle([0.0; 3], x, y, n);
        patches.extend(rectangle(z, y, x, n));
        patches.extend(rectangle([0.0; 3], y, z, n));
        let views = view_areas(
            3,
            &patches,
            &Union::none(patches.len()),
            &[],
            &[Image::SAME],
        );
        let (count, side) = (patches.len(), 2 * n * n);
        let opposite = total(&views, count, 0..side, side..2 * side);
        assert!((opposite - 0.199_825).abs() < 2e-4, "{opposite}");
        let adjacent = total(&views, count, 0..side, 2 * side..3 * side);
        assert!((adjacent - 0.200_044).abs() < 1e-3, "{adjacent}");
    }

    #[test]
    fn neighbors_unite_on_each_side_of_a_wall() {
        let (x, y) = ([1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
        // Two walls with a thin one in between, of which both sides radiate.
        let mut patches = rectangle([0.0; 3], x, y, 4);
        patches.extend(rectangle([0.0, 0.0, 1.0], y, x, 4));
        patches.extend(rectangle([0.0, 0.0, 0.5], y, x, 4));
        patches.extend(rectangle([0.0, 0.0, 0.501], x, y, 4));
        let areas: Vec<f64> = patches.iter().map(Patch::area).collect();
        let union = unite(&patches, &areas, &vec![0; patches.len()], 16);
        assert_eq!(union.count, 16);
        for area in union.sums(&areas) {
            assert!((area - 0.25).abs() < 1e-12, "{area}");
        }
        let upwards: Vec<f64> = patches.iter().map(|patch| patch.normal[2]).collect();
        for sum in union.sums(&upwards) {
            assert_eq!(sum.abs(), 8.0);
        }
        let single = Union::none(patches.len());
        let single = view_areas(3, &patches, &single, &[], &[Image::SAME]);
        let united = view_areas(3, &patches, &union, &[], &[Image::SAME]);
        for (i, row) in united.chunks(16).enumerate() {
            let is_member = |patch: usize| union.numbers[patch] == i;
            let rows = single.chunks(patches.len()).enumerate();
            let rows = rows.filter(|&(patch, _)| is_member(patch));
            let expected: f64 = rows.map(|(_, row)| row.iter().sum::<f64>()).sum();
            assert!((row.iter().sum::<f64>() - expected).abs() < 1e-12);
        }
    }

    #[test]
    fn a_plate_hides_what_is_behind() {
        let (x, y) = ([1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
        let mut patches = rectangle([0.0; 3], x, y, 4);
        patches.extend(rectangle([0.0, 0.0, 1.0], y, x, 4));
        let half = [
            [0.0, 0.0, 0.5],
            [1.0, 0.0, 0.5],
            [1.0, 1.0, 0.5],
            [0.0, 1.0, 0.5],
        ];
        let views = view_areas(
            3,
            &patches,
            &Union::none(patches.len()),
            &[half.to_vec()],
            &[Image::SAME],
        );
        assert_eq!(total(&views, 64, 0..32, 32..64), 0.0);
        // A plate with a hole of half the width: the view from square to square through
        // it, compared with a fine sum.
        let hole = [
            rectangle([0.0, 0.0, 0.5], [0.25, 0.0, 0.0], y, 1),
            rectangle([0.75, 0.0, 0.5], [0.25, 0.0, 0.0], y, 1),
        ];
        let hole: Vec<Vec<Point>> = hole.into_iter().flatten().map(|p| p.corners).collect();
        let views = view_areas(
            3,
            &patches,
            &Union::none(patches.len()),
            &hole,
            &[Image::SAME],
        );
        let result = total(&views, 64, 0..32, 32..64);
        let n = 48;
        let mut expected = 0.0;
        let middle = |k: usize| (k as f64 + 0.5) / n as f64;
        for (i, k) in (0..n * n).map(|m| (m % n, m / n)) {
            let through = (middle(i) + middle(k)) / 2.0;
            // Lines that hit an edge count half.
            let distance = (through - 0.5).abs() - 0.25;
            if distance < 1e-9 {
                let weight = if distance > -1e-9 { 0.5 } else { 1.0 };
                for (j, l) in (0..n * n).map(|m| (m % n, m / n)) {
                    let square =
                        (middle(i) - middle(k)).powi(2) + (middle(j) - middle(l)).powi(2) + 1.0;
                    expected += weight / (PI * square * square) / (n as f64).powi(4);
                }
            }
        }
        assert!(
            (result / expected - 1.0).abs() < 0.03,
            "{result} {expected}"
        );
    }

    #[test]
    fn long_cylinders_see_each_other() {
        // Two parallel cylinders and the strings around them, with a mirror instead of
        // the second one.
        let (radius, distance) = (1.0, 3.0);
        let n = 60;
        let at = |i: usize| {
            let angle = 2.0 * PI * i as f64 / n as f64;
            [radius * angle.cos(), radius * angle.sin(), 0.0]
        };
        let patches: Vec<Patch> = (0..n)
            .map(|i| {
                let corners = vec![at(i), at(i + 1)];
                let normal = center(&corners);
                let normal = scale(normal, 1.0 / norm(normal));
                Patch { corners, normal }
            })
            .collect();
        let images = [Image::SAME, Image::mirror(0, distance / 2.0)];
        let views = view_areas(2, &patches, &Union::none(patches.len()), &[], &images);
        let result: f64 = views.iter().sum();
        let ratio: f64 = distance / (2.0 * radius);
        let expected = 2.0 * radius * ((ratio * ratio - 1.0).sqrt() + (1.0 / ratio).asin() - ratio);
        assert!(
            (result / expected - 1.0).abs() < 5e-3,
            "{result} {expected}"
        );
    }

    #[test]
    fn reflections_reach_everything_in_a_closed_space() {
        // Two endless plates with emissivities of 0.8 and 0.4.
        let views = [0.0, 1.0, 1.0, 0.0];
        let result = absorption(&views, &[1.0, 1.0], &[0.8, 0.4]);
        let exchanged = 1.0 / (1.0 / 0.8 + 1.0 / 0.4 - 1.0);
        assert!((0.8 * result.factors[2] - exchanged).abs() < 1e-12);
        // Everything that is emitted is absorbed somewhere.
        assert!((result.factors[0] + result.factors[2] - 1.0).abs() < 1e-12);
        assert!(result.environment.iter().all(|value| value.abs() < 1e-12));
    }
}
