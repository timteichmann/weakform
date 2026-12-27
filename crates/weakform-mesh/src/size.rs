use std::ops::Range;

use weakform_geometry::vector::{Point, distance};

/// A place that needs a certain size of the mesh.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SizeSource {
    pub point: Point,
    /// Length of mesh edges.
    pub size: f64,
    /// Distance up to which the size applies, before it begins to grow.
    pub reach: f64,
}

impl SizeSource {
    fn size_at(&self, point: Point, growth: f64) -> f64 {
        self.size + growth * (distance(self.point, point) - self.reach).max(0.0)
    }
}

/// The desired length of mesh edges at each point.
///
/// Small elements needed in one place grow gradually with the distance from it.
pub(crate) struct SizeField {
    pub maximum: f64,
    /// Growth of the size per unit of distance.
    growth: f64,
    /// Places with a smaller size, grouped by the leaves of the tree.
    sources: Vec<SizeSource>,
    /// A binary tree of groups of sources. The first one contains all of them.
    groups: Vec<Group>,
}

/// Sources that are close to each other.
struct Group {
    low: Point,
    high: Point,
    smallest: f64,
    /// Longest reach of any of them.
    reach: f64,
    content: Content,
}

enum Content {
    Sources(Range<usize>),
    /// Two smaller groups.
    Groups([usize; 2]),
}

/// Most sources in a group that is not divided.
const LEAF: usize = 8;

impl SizeField {
    pub fn new(maximum: f64, growth: f64) -> Self {
        SizeField {
            maximum,
            growth,
            sources: Vec::new(),
            groups: Vec::new(),
        }
    }

    pub fn set_sources(&mut self, sources: Vec<SizeSource>) {
        self.sources = sources;
        self.groups.clear();
        if !self.sources.is_empty() {
            self.group(0..self.sources.len());
        }
    }

    /// Adds the group of a range of sources and returns its index.
    fn group(&mut self, range: Range<usize>) -> usize {
        let sources = &mut self.sources[range.clone()];
        let mut low = [f64::INFINITY; 3];
        let mut high = [f64::NEG_INFINITY; 3];
        let mut smallest = f64::INFINITY;
        let mut reach: f64 = 0.0;
        for source in sources.iter() {
            let point = source.point;
            low = std::array::from_fn(|i| low[i].min(point[i]));
            high = std::array::from_fn(|i| high[i].max(point[i]));
            smallest = smallest.min(source.size);
            reach = reach.max(source.reach);
        }
        let index = self.groups.len();
        self.groups.push(Group {
            low,
            high,
            smallest,
            reach,
            content: Content::Sources(range.clone()),
        });
        if range.len() > LEAF {
            let extent = |i: usize| high[i] - low[i];
            let axis = (1..3).fold(0, |a, b| if extent(b) > extent(a) { b } else { a });
            let half = range.len() / 2;
            sources.select_nth_unstable_by(half, |a, b| a.point[axis].total_cmp(&b.point[axis]));
            let middle = range.start + half;
            let parts = [range.start..middle, middle..range.end].map(|part| self.group(part));
            self.groups[index].content = Content::Groups(parts);
        }
        index
    }

    /// Whether nothing asks for smaller sizes.
    pub fn is_uniform(&self) -> bool {
        self.groups.is_empty()
    }

    pub fn at(&self, point: Point) -> f64 {
        match self.is_uniform() {
            true => self.maximum,
            false => self.search(0, point, self.maximum),
        }
    }

    /// Whether the size at a point is smaller than a limit. This is faster than the size.
    pub fn is_smaller(&self, point: Point, limit: f64) -> bool {
        self.maximum < limit || !self.is_uniform() && self.has_smaller(0, point, limit)
    }

    fn has_smaller(&self, group: usize, point: Point, limit: f64) -> bool {
        self.bound(group, point) < limit
            && match &self.groups[group].content {
                Content::Sources(range) => self.sources[range.clone()]
                    .iter()
                    .any(|source| source.size_at(point, self.growth) < limit),
                &Content::Groups(parts) => {
                    (parts.into_iter()).any(|part| self.has_smaller(part, point, limit))
                }
            }
    }

    /// The least size that the sources of a group allow in its surroundings.
    fn bound(&self, group: usize, point: Point) -> f64 {
        let Group {
            low,
            high,
            smallest,
            reach,
            ..
        } = &self.groups[group];
        let nearest = std::array::from_fn(|i| point[i].max(low[i]).min(high[i]));
        smallest + self.growth * (distance(nearest, point) - reach).max(0.0)
    }

    /// The smaller one of `best` and the size due to the sources of a group.
    fn search(&self, group: usize, point: Point, best: f64) -> f64 {
        match &self.groups[group].content {
            Content::Sources(range) => self.sources[range.clone()]
                .iter()
                .map(|source| source.size_at(point, self.growth))
                .fold(best, f64::min),
            &Content::Groups(parts) => {
                let mut parts = parts.map(|part| (self.bound(part, point), part));
                if parts[1].0 < parts[0].0 {
                    parts.swap(0, 1);
                }
                parts.into_iter().fold(best, |best, (bound, part)| {
                    if bound < best {
                        self.search(part, point, best)
                    } else {
                        best
                    }
                })
            }
        }
    }
}

/// A reproducible pseudorandom number between -0.5 and 0.5.
///
/// The mixing function of the generator SplitMix.
pub(crate) fn noise(index: usize) -> f64 {
    let mut x = (index as u64)
        .wrapping_add(1)
        .wrapping_mul(0x9E37_79B9_7F4A_7C15);
    x = (x ^ (x >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    x = (x ^ (x >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    x ^= x >> 31;
    x as f64 / u64::MAX as f64 - 0.5
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_tree_finds_the_smallest_size() {
        let point = |i: usize| [0, 1, 2].map(|axis| 10.0 * noise(3 * i + axis));
        let sources: Vec<_> = (0..300)
            .map(|i| SizeSource {
                point: point(i),
                size: 0.6 + noise(5000 + i),
                reach: 0.3 * (0.5 + noise(9000 + i)),
            })
            .collect();
        let mut field = SizeField::new(2.0, 0.4);
        assert_eq!(field.at([0.0; 3]), 2.0);
        field.set_sources(sources.clone());
        for i in 1000..1500 {
            let sizes = sources.iter().map(|source| source.size_at(point(i), 0.4));
            let size = sizes.fold(2.0, f64::min);
            assert_eq!(field.at(point(i)), size);
            assert!(!field.is_smaller(point(i), size) && field.is_smaller(point(i), 1.001 * size));
        }
    }
}
