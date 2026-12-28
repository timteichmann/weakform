//! The regions that the curves of a sketch enclose, and changes that keep domains in step
//! with them.

use std::collections::{HashMap, HashSet};
use std::f64::consts::TAU;

use weakform_model::{Outline, read_outlines};

use crate::change::{CURVE_SIZES, Draft, split_list};
use crate::outline::with_value;
use crate::paint::crossings;

pub type Point = [f64; 2];

const SECTION: &str = "sketch";

/// A curve as a chain of short lines.
#[derive(Clone, Debug)]
pub struct Curve {
    pub name: String,
    pub points: Vec<Point>,
}

/// An area without curves inside.
#[derive(Clone, Debug)]
pub struct Region {
    /// The curves of the outline, and then of each hole.
    pub loops: Vec<Vec<String>>,
    pub shape: Vec<Vec<Point>>,
    area: f64,
}

/// What is known about a sketch, also of one with mistakes.
#[derive(Clone, Debug, Default)]
pub struct Drawing {
    pub points: Vec<(String, Point)>,
    pub curves: Vec<Curve>,
    /// Domains with the curves of their loops.
    pub domains: Vec<(String, Vec<Vec<String>>)>,
}

fn distance(a: Point, b: Point) -> f64 {
    (a[0] - b[0]).hypot(a[1] - b[1])
}

/// Points on a circle from one angle to another.
pub fn arc_points(center: Point, radius: f64, from: f64, to: f64) -> Vec<Point> {
    let count = ((to - from).abs() / TAU * 72.0).ceil().max(2.0) as usize;
    let point = |i: usize| {
        let angle = from + (to - from) * i as f64 / count as f64;
        [
            center[0] + radius * angle.cos(),
            center[1] + radius * angle.sin(),
        ]
    };
    (0..=count).map(point).collect()
}

/// Points of an arc from a start to an end around a center, counterclockwise.
pub fn arc_between([center, start, end]: [Point; 3]) -> Vec<Point> {
    let angle = |p: Point| (p[1] - center[1]).atan2(p[0] - center[0]);
    let from = angle(start);
    let turn = (angle(end) - from).rem_euclid(TAU);
    let turn = if turn < 1e-9 { TAU } else { turn };
    let mut points = arc_points(center, distance(center, start), from, from + turn);
    if let Some(last) = points.last_mut() {
        *last = end;
    }
    points[0] = start;
    points
}

fn signed_area(points: &[Point]) -> f64 {
    let pairs = points.iter().zip(points.iter().cycle().skip(1));
    pairs.map(|(a, b)| (a[0] * b[1] - a[1] * b[0]) / 2.0).sum()
}

/// Whether a point is inside of an odd number of closed lines.
pub fn is_inside(shape: &[Vec<Point>], [x, y]: Point) -> bool {
    let left = crossings(shape, y).into_iter().filter(|place| *place < x);
    left.count() % 2 == 1
}

/// The distance of a point from a chain of lines, with the closest place on it.
pub fn closest(points: &[Point], [x, y]: Point) -> (f64, Point) {
    let places = points.windows(2).map(|pair| {
        let [a, b] = [pair[0], pair[1]];
        let along = [b[0] - a[0], b[1] - a[1]];
        let square = along[0] * along[0] + along[1] * along[1];
        let part = ((x - a[0]) * along[0] + (y - a[1]) * along[1]) / square.max(f64::MIN_POSITIVE);
        let part = part.clamp(0.0, 1.0);
        let place = [a[0] + part * along[0], a[1] + part * along[1]];
        (distance(place, [x, y]), place)
    });
    places
        .min_by(|a, b| a.0.total_cmp(&b.0))
        .unwrap_or((f64::INFINITY, [x, y]))
}

impl Region {
    fn names(&self) -> HashSet<&str> {
        self.loops.iter().flatten().map(String::as_str).collect()
    }

    /// Somewhere inside, away from the curves.
    pub fn middle(&self) -> Point {
        let levels = self.shape[0].iter().map(|p| p[1]);
        let low = levels.clone().fold(f64::INFINITY, f64::min);
        let high = levels.fold(f64::NEG_INFINITY, f64::max);
        let mut best = (0.0, self.shape[0][0]);
        for part in [0.5, 0.31, 0.72, 0.13, 0.89] {
            let level = low + part * (high - low);
            for pair in crossings(&self.shape, level).as_chunks::<2>().0 {
                if pair[1] - pair[0] > best.0 {
                    best = (pair[1] - pair[0], [pair[0].midpoint(pair[1]), level]);
                }
            }
        }
        best.1
    }

    pub fn contains(&self, point: Point) -> bool {
        is_inside(&self.shape, point)
    }

    /// The entry of a domain that fills the region.
    pub fn entry(&self) -> String {
        let loops: Vec<String> = self.loops.iter().map(|names| names.join(", ")).collect();
        format!("domain {}", loops.join("; "))
    }
}

impl Drawing {
    pub fn read(text: &str) -> Self {
        let mut drawing = Drawing::default();
        for (name, outline) in read_outlines(text) {
            let points = match outline {
                Outline::Point(position) => {
                    drawing.points.push((name, position));
                    continue;
                }
                Outline::Domain(loops) => {
                    drawing.domains.push((name, loops));
                    continue;
                }
                Outline::Line(points) => points,
                Outline::Arc(points) => arc_between(points),
                Outline::Circle(center, radius) => {
                    let mut points = arc_points(center, radius, 0.0, TAU);
                    points.pop();
                    points.push(points[0]);
                    points
                }
            };
            if points.len() > 1 {
                drawing.curves.push(Curve { name, points });
            }
        }
        drawing
    }

    pub fn curve(&self, name: &str) -> Option<&Curve> {
        self.curves.iter().find(|curve| curve.name == name)
    }

    /// The closed lines of a domain, as far as its curves are known.
    pub fn shape(&self, loops: &[Vec<String>]) -> Vec<Vec<Point>> {
        let shape = loops.iter().map(|names| {
            let mut rest: Vec<&Curve> = names.iter().filter_map(|name| self.curve(name)).collect();
            if rest.is_empty() {
                return Vec::new();
            }
            let first = rest.remove(0);
            let ends = [first.points[0], first.points[first.points.len() - 1]];
            let mut points = first.points.clone();
            // The first curve is reversed if the second one touches only its start.
            let touches = |curve: &&Curve, end: Point| {
                let points = &curve.points;
                points[0] == end || points[points.len() - 1] == end
            };
            if !rest.iter().any(|curve| touches(curve, ends[1])) {
                points.reverse();
            }
            while let Some(&end) = points.last()
                && let Some(index) = rest.iter().position(|curve| touches(curve, end))
            {
                let next = &rest.remove(index).points;
                if next[0] == end {
                    points.extend(&next[1..]);
                } else {
                    points.extend(next.iter().rev().skip(1));
                }
            }
            points
        });
        shape.filter(|points| points.len() > 2).collect()
    }

    /// All areas that curves enclose, each with its holes.
    pub fn regions(&self) -> Vec<Region> {
        // Numbers of the places where curves end
        let mut nodes: HashMap<[u64; 2], usize> = HashMap::new();
        let mut node = |point: Point| {
            let count = nodes.len();
            *nodes
                .entry(point.map(|x| (x + 0.0).to_bits()))
                .or_insert(count)
        };
        let ends: Vec<[usize; 2]> = self
            .curves
            .iter()
            .map(|curve| [curve.points[0], curve.points[curve.points.len() - 1]].map(&mut node))
            .collect();
        let count = nodes.len();
        // Curves with a loose end enclose nothing.
        let mut is_used = vec![true; ends.len()];
        loop {
            let mut degree = vec![0; count];
            for (ends, _) in ends.iter().zip(&is_used).filter(|(_, used)| **used) {
                degree[ends[0]] += 1;
                degree[ends[1]] += 1;
            }
            let loose =
                (0..ends.len()).find(|&i| is_used[i] && ends[i].iter().any(|&n| degree[n] < 2));
            match loose {
                Some(index) => is_used[index] = false,
                None => break,
            }
        }
        // Each curve is walked in both directions, with even and odd numbers.
        let points = |walk: usize| -> Vec<Point> {
            let points = &self.curves[walk / 2].points;
            match walk % 2 {
                0 => points.clone(),
                _ => points.iter().rev().copied().collect(),
            }
        };
        let start = |walk: usize| ends[walk / 2][walk % 2];
        let mut leaving: Vec<Vec<(f64, usize)>> = vec![Vec::new(); count];
        for walk in (0..2 * ends.len()).filter(|walk| is_used[walk / 2]) {
            let points = points(walk);
            let angle = (points[1][1] - points[0][1]).atan2(points[1][0] - points[0][0]);
            leaving[start(walk)].push((angle, walk));
        }
        for walks in &mut leaving {
            walks.sort_by(|a, b| a.0.total_cmp(&b.0));
        }
        // Turning right as far as possible at each node goes around the area on the left.
        let next = |walk: usize| {
            let back = walk ^ 1;
            let walks = &leaving[start(back)];
            let place = walks.iter().position(|(_, other)| *other == back);
            let place = place.expect("every curve leaves both of its ends");
            walks[(place + walks.len() - 1) % walks.len()].1
        };
        let mut is_done = vec![false; 2 * ends.len()];
        let (mut regions, mut borders) = (Vec::new(), Vec::new());
        for first in (0..2 * ends.len()).filter(|walk| is_used[walk / 2]) {
            if is_done[first] {
                continue;
            }
            let (mut names, mut shape) = (Vec::new(), Vec::new());
            let mut walk = first;
            while !is_done[walk] {
                is_done[walk] = true;
                names.push(self.curves[walk / 2].name.clone());
                let mut points = points(walk);
                points.pop();
                shape.extend(points);
                walk = next(walk);
            }
            let area = signed_area(&shape);
            let unique: HashSet<&String> = names.iter().collect();
            if area > 0.0 && unique.len() == names.len() {
                regions.push(Region {
                    loops: vec![names],
                    shape: vec![shape],
                    area,
                });
            } else if area < 0.0 {
                borders.push((names, shape));
            }
        }
        // What lies in a region without touching it is a hole.
        regions.sort_by(|a, b| a.area.total_cmp(&b.area));
        for (names, shape) in borders {
            let place = shape[0];
            let is_around = |region: &&mut Region| {
                region.shape[0].iter().all(|point| !shape.contains(point))
                    && is_inside(&region.shape[..1], place)
            };
            if let Some(region) = regions.iter_mut().find(is_around) {
                region.loops.push(names);
                region.shape.push(shape);
            }
        }
        regions
    }
}

/// A coordinate with as many digits as needed.
pub fn coordinate(value: f64) -> String {
    let value = if value == 0.0 { 0.0 } else { value };
    let text = format!("{value}");
    if text.len() > 14 && (value.abs() < 1e-4 || value.abs() >= 1e9) {
        return format!("{value:e}");
    }
    text
}

pub fn position([x, y]: Point) -> String {
    format!("{}, {}", coordinate(x), coordinate(y))
}

impl Draft {
    pub fn drawing(&self) -> Drawing {
        Drawing::read(&self.lines.join("\n"))
    }

    /// Changes curves of the sketch and adapts its domains: new areas become domains,
    /// also where one was divided, but holes that were left empty remain so.
    pub fn change_sketch(&mut self, change: impl FnOnce(&mut Draft)) {
        let before = self.drawing();
        let old = before.regions();
        change(self);
        let mut after = self.drawing().regions();
        // The largest part of an area keeps its name.
        after.reverse();
        let curves = |loops: &[Vec<String>]| -> HashSet<String> {
            loops.iter().flatten().cloned().collect()
        };
        let domain_of = |region: &Region| {
            let names = region.names();
            let mut domains = before.domains.iter();
            domains.find(|(_, loops)| {
                let curves = curves(loops);
                curves.len() == names.len() && names.iter().all(|name| curves.contains(*name))
            })
        };
        let managed: Vec<&String> = old.iter().filter_map(domain_of).map(|d| &d.0).collect();
        let mut taken: Vec<&String> = Vec::new();
        for region in &after {
            let place = region.middle();
            let mut parents = old.iter().filter(|parent| parent.contains(place));
            let entry = region.entry();
            let name = match parents.next().map(domain_of) {
                // An area that is empty on purpose
                Some(None) => continue,
                Some(Some((name, _))) if !taken.contains(&name) => {
                    taken.push(name);
                    name.clone()
                }
                _ => self.free_key(&[SECTION], "domain"),
            };
            let known = before.domains.iter().find(|(other, _)| *other == name);
            let is_same = known.is_some_and(|(_, loops)| {
                let names = region.names();
                let curves = curves(loops);
                curves.len() == names.len() && names.iter().all(|name| curves.contains(*name))
            });
            if !is_same {
                self.set(SECTION, &name, Some(&entry));
            }
        }
        for name in managed.into_iter().filter(|name| !taken.contains(name)) {
            self.set(SECTION, name, None);
        }
    }

    /// The name of the point at a place, which is added if there is none.
    pub fn point_at(&mut self, place: Point) -> String {
        let drawing = self.drawing();
        if let Some((name, _)) = drawing.points.iter().find(|(_, other)| *other == place) {
            return name.clone();
        }
        let name = self.free_key(&[SECTION], "p");
        self.set(SECTION, &name, Some(&format!("point {}", position(place))));
        name
    }

    /// Adds a curve such as `line a, b`, and divides others that it touches.
    pub fn add_curve(&mut self, prefix: &str, entry: &str, ends: &[String]) -> String {
        for end in ends {
            self.divide_at(end);
        }
        let name = self.free_key(&[SECTION], prefix);
        self.set(SECTION, &name, Some(entry));
        name
    }

    /// Divides lines and arcs at a point that lies on them, so that others can begin there.
    fn divide_at(&mut self, point: &str) {
        let drawing = self.drawing();
        let Some((_, place)) = drawing.points.iter().find(|(name, _)| name == point) else {
            return;
        };
        let place = *place;
        let Some(part) = self.part(SECTION) else {
            return;
        };
        let of = |name: &str| drawing.points.iter().find(|p| p.0 == name).map(|p| p.1);
        for item in part.items {
            let (kind, rest) = item.value.split_once(' ').unwrap_or((&item.value, ""));
            let names = split_list(rest);
            let parts: Option<[String; 2]> = match kind {
                "line" => {
                    let last = names.len().saturating_sub(1);
                    let is_on = |pair: &[String]| {
                        let ends = [of(&pair[0]), of(&pair[1])];
                        if let [Some(a), Some(b)] = ends {
                            let (far, _) = closest(&[a, b], place);
                            a != place && b != place && far < 1e-9 * distance(a, b)
                        } else {
                            false
                        }
                    };
                    let inside = (1..last).find(|&i| of(&names[i]) == Some(place));
                    let between = names.windows(2).position(is_on);
                    let cut = inside.map(|i| (i, i)).or(between.map(|i| (i + 1, i)));
                    cut.map(|(second, first)| {
                        let (mut a, mut b) = (names[..=first].to_vec(), names[second..].to_vec());
                        if inside.is_none() {
                            a.push(point.to_owned());
                            b.insert(0, point.to_owned());
                        }
                        [a, b].map(|names| format!("line {}", names.join(", ")))
                    })
                }
                "arc" if names.len() == 3 => {
                    let curve = drawing.curve(&item.key);
                    let [center, start, end] = [0, 1, 2].map(|i| of(&names[i]).unwrap_or(place));
                    let radius = distance(center, start);
                    let is_on = (distance(center, place) - radius).abs() < 1e-9 * radius;
                    // Between the ends, where the short lines are close enough
                    let far = curve.map_or(f64::INFINITY, |curve| closest(&curve.points, place).0);
                    let is_inner = place != start && place != end && place != center;
                    (is_on && is_inner && far < 2e-3 * radius).then(|| {
                        let [a, b, c] = [&names[0], &names[1], &names[2]];
                        [
                            format!("arc {a}, {b}, {point}"),
                            format!("arc {a}, {point}, {c}"),
                        ]
                    })
                }
                _ => None,
            };
            if let Some([first, second]) = parts {
                self.lines[item.line] = with_value(&self.lines[item.line], &first);
                let new = self.free_key(&[SECTION], &format!("{}_", item.key));
                self.set(SECTION, &new, Some(&second));
                self.extend_references(&item.key, &new);
                // The lines have moved.
                self.divide_at(point);
                return;
            }
        }
    }

    /// Lets everything that refers to a curve also refer to another one.
    fn extend_references(&mut self, old: &str, new: &str) {
        for part in self.parts() {
            let section = part.name();
            for item in &part.items {
                let extended = |names: &str| {
                    let names = names.split(',').flat_map(|name| {
                        let is_old = name.trim() == old;
                        [Some(name.trim()), is_old.then_some(new)]
                    });
                    names.flatten().collect::<Vec<_>>().join(", ")
                };
                let value = if section == SECTION && item.value.starts_with("domain ") {
                    let loops = item.value["domain ".len()..].split(';').map(extended);
                    format!("domain {}", loops.collect::<Vec<_>>().join("; "))
                } else if item.key == "boundaries" {
                    extended(&item.value)
                } else if section == "boundaries" {
                    match item.value.split_once(" of ") {
                        Some((names, domains)) => format!("{} of {domains}", extended(names)),
                        None => extended(&item.value),
                    }
                } else if (section == "results" || section == "refinement" && item.key == "goal")
                    && item.value.contains(':')
                    && let Some((kind, rest)) = item.value.split_once('(')
                    && let Some((places, formula)) = rest.split_once(')')
                    && kind.trim() != "at"
                {
                    format!("{kind}({}){formula}", extended(places))
                } else {
                    continue;
                };
                if value != item.value {
                    self.lines[item.line] = with_value(&self.lines[item.line], &value);
                }
            }
        }
        for section in CURVE_SIZES {
            if let Some(size) = self.value(section, old) {
                self.set(section, new, Some(&size));
            }
        }
        for part in self.parts() {
            let is_condition = part.path.len() > 1
                && crate::catalog::topic(&part.path, None).is_none()
                && part.path.last().is_some_and(|name| name == old);
            let has_list = part.items.iter().any(|item| item.key == "boundaries");
            if is_condition && !has_list {
                let list = format!("{old}, {new}");
                self.set(&part.name(), "boundaries", Some(&list));
            }
        }
    }

    /// Removes lines of which only one point is left.
    pub fn remove_short_lines(&mut self) {
        for item in self.part(SECTION).map_or(Vec::new(), |part| part.items) {
            let Some(rest) = item.value.strip_prefix("line ") else {
                continue;
            };
            let mut names = split_list(rest);
            let count = names.len();
            names.dedup();
            if names.len() < 2 {
                self.remove_from_sketch(&item.key);
            } else if names.len() < count {
                let value = format!("line {}", names.join(", "));
                self.set(SECTION, &item.key, Some(&value));
            }
        }
    }

    /// Removes a point, curve or domain with what cannot exist without it.
    pub fn remove_from_sketch(&mut self, name: &str) {
        let Some(value) = self.value(SECTION, name) else {
            return;
        };
        let (kind, rest) = value.split_once(' ').unwrap_or((&value, ""));
        let used = split_list(rest);
        self.set(SECTION, name, None);
        let items = self.part(SECTION).map_or(Vec::new(), |part| part.items);
        if kind == "point" {
            for item in &items {
                let (kind, rest) = item.value.split_once(' ').unwrap_or((&item.value, ""));
                let mut names = split_list(rest);
                if !matches!(kind, "line" | "arc") || !names.iter().any(|other| other == name) {
                    continue;
                }
                names.retain(|other| other != name);
                names.dedup();
                if kind == "line" && names.len() > 1 {
                    let value = format!("line {}", names.join(", "));
                    self.set(SECTION, &item.key, Some(&value));
                } else {
                    self.remove_from_sketch(&item.key);
                }
            }
        } else if matches!(kind, "line" | "arc") {
            let is_needed = |point: &String| {
                items.iter().any(|item| {
                    let (kind, rest) = item.value.split_once(' ').unwrap_or((&item.value, ""));
                    matches!(kind, "line" | "arc") && split_list(rest).contains(point)
                })
            };
            for point in used.iter().filter(|point| !is_needed(point)) {
                self.set(SECTION, point, None);
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn draw(draft: &mut Draft, points: &[Point]) {
        for pair in points.windows(2) {
            draft.change_sketch(|draft| {
                let ends = [pair[0], pair[1]].map(|place| draft.point_at(place));
                let entry = format!("line {}", ends.join(", "));
                draft.add_curve("line", &entry, &ends);
            });
        }
    }

    fn domains(draft: &Draft) -> Vec<(String, String)> {
        let items = draft.part("sketch").unwrap().items.into_iter();
        let domains = items.filter(|item| item.value.starts_with("domain"));
        domains.map(|item| (item.key, item.value)).collect()
    }

    #[test]
    fn closed_curves_become_domains() {
        let mut draft = Draft {
            lines: vec!["[sketch]".to_owned()],
        };
        draw(
            &mut draft,
            &[[0.0, 0.0], [2.0, 0.0], [2.0, 1.0], [0.0, 1.0]],
        );
        assert!(domains(&draft).is_empty());
        draw(&mut draft, &[[0.0, 1.0], [0.0, 0.0]]);
        assert_eq!(domains(&draft).len(), 1);
        // A line from side to side divides these and the domain.
        draft.set("heat", "source", Some("1"));
        draft.set("heat.line1", "flux", Some("1"));
        draft.set("boundaries", "floor", Some("line1 of domain1"));
        draft.set("refinement", "goal", Some("average(line1): T"));
        draw(&mut draft, &[[0.5, 0.0], [0.5, 1.0]]);
        let found = domains(&draft);
        assert_eq!(found.len(), 2);
        assert_eq!(found[0].0, "domain1");
        let list = draft.value("heat.line1", "boundaries").unwrap();
        assert_eq!(list, "line1, line1_1");
        let group = draft.value("boundaries", "floor").unwrap();
        assert_eq!(group, "line1, line1_1 of domain1");
        let goal = draft.value("refinement", "goal").unwrap();
        assert_eq!(goal, "average(line1, line1_1): T");
        // A circle becomes a domain in the larger part, which gets a hole.
        draft.change_sketch(|draft| {
            draft.add_curve("circle", "circle 1.2, 0.5, 0.2", &[]);
        });
        let found = domains(&draft);
        assert_eq!(found.len(), 3);
        assert!(found[0].1.ends_with("; circle1"), "{found:?}");
        // The hole remains empty when something else changes.
        draft.set("sketch", "domain3", None);
        draw(&mut draft, &[[2.0, 0.0], [3.0, 0.0], [2.0, 1.0]]);
        assert_eq!(domains(&draft).len(), 3);
        // Without the line in the middle, there are two again.
        let line = draft
            .drawing()
            .curves
            .into_iter()
            .find(|curve| curve.points == [[0.5, 0.0], [0.5, 1.0]]);
        draft.change_sketch(|draft| draft.remove_from_sketch(&line.unwrap().name));
        let found = domains(&draft);
        assert_eq!(found.len(), 2, "{found:?}");
        assert!(found[0].1.ends_with("; circle1"), "{found:?}");
    }

    #[test]
    fn arcs_are_divided_and_mixed_with_lines() {
        let text = "[sketch]\nc = point 0, 0\na = point 1, 0\nb = point -1, 0\nrim = arc c, a, b\n\
                    base = line b, a\nhalf = domain rim, base";
        let mut draft = Draft {
            lines: text.lines().map(str::to_owned).collect(),
        };
        let drawing = draft.drawing();
        assert_eq!(drawing.regions().len(), 1, "{drawing:?}");
        draw(&mut draft, &[[0.0, 0.0], [0.0, 1.0]]);
        let drawing = draft.drawing();
        assert_eq!(drawing.regions().len(), 2, "{:?}", draft.lines);
        assert_eq!(drawing.domains.len(), 2, "{:?}", draft.lines);
        assert_eq!(drawing.curves.len(), 5);
        let shape = drawing.shape(&drawing.domains[0].1);
        assert!((signed_area(&shape[0]).abs() - TAU / 8.0).abs() < 1e-2);
    }
}
