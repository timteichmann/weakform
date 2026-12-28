//! Sizes of control volumes and of their faces in a mesh whose vertices have moved.
//!
//! They follow from the current places of the vertices and not from derivatives of the
//! displacement. So the areas around each volume add up to zero as vectors, and the volume
//! grows by exactly what its faces sweep over. Otherwise, a moving mesh would disturb even a
//! uniform flow, or lose some of what it contains.

use std::f64::consts::TAU;

use weakform_mesh::{EDGE_VERTICES, Point, facet_vertices};
use weakform_symbolic::Slot;

use crate::assembly::{Geometry, volume_and_slopes};
use crate::problem::{Coordinates, FieldData};
use crate::{Problem, State};

/// Weights of the corners of a cell for the mean over part of it.
type Weights = [f64; 4];

/// A face or a volume, or a part of it.
#[derive(Clone, Copy, Default)]
pub(crate) struct Moved {
    /// The normal of a face times its area.
    pub area: Point,
    /// The volume over which a face sweeps per time, in the direction of its normal, or the
    /// size of a volume.
    pub amount: f64,
    /// How fast a volume grows.
    pub growth: f64,
}

impl Moved {
    pub fn add(&mut self, other: &Moved, sign: f64) {
        for (total, part) in self.area.iter_mut().zip(other.area) {
            *total += sign * part;
        }
        self.amount += sign * other.amount;
        self.growth += sign * other.growth;
    }
}

/// A cell in its current shape.
pub(crate) struct MovedCell {
    corners: usize,
    is_axisymmetric: bool,
    places: [Point; 4],
    pub rates: [Point; 4],
    volume: f64,
    slopes: [Point; 4],
}

fn dot(a: Point, b: Point) -> f64 {
    a.iter().zip(b).map(|(a, b)| a * b).sum()
}

fn mean(weights: &Weights, values: &[Point; 4]) -> Point {
    std::array::from_fn(|i| weights.iter().zip(values).map(|(w, v)| w * v[i]).sum())
}

impl MovedCell {
    pub fn new(problem: &Problem, displacement: &FieldData, cell: usize, state: &State) -> Self {
        let dimension = problem.mesh.dimension();
        let mut places = problem.mesh.cell_points(cell);
        let mut rates = [[0.0; 3]; 4];
        for corner in 0..=dimension {
            let node = problem.node(displacement, cell, corner);
            let first = displacement.offset + node * displacement.stride;
            for axis in 0..dimension {
                places[corner][axis] += state.values[first + axis];
                rates[corner][axis] = state.rates[first + axis];
            }
        }
        let (volume, slopes) = volume_and_slopes(&Geometry::new(places), dimension);
        MovedCell {
            corners: dimension + 1,
            is_axisymmetric: problem.coordinates == Coordinates::Axisymmetric,
            places,
            rates,
            volume,
            slopes,
        }
    }

    /// Equal weights for some corners.
    fn middle(&self, corners: &[usize]) -> Weights {
        let mut weights = [0.0; 4];
        for &corner in corners {
            weights[corner] = 1.0 / corners.len() as f64;
        }
        weights
    }

    fn whole(&self) -> Weights {
        self.middle(&[0, 1, 2, 3][..self.corners])
    }

    /// A flat part with corners at the given places, the first and the last of which belong to
    /// both triangles that form it.
    fn part(&self, area: Point, places: &[Weights]) -> Moved {
        let (first, last) = (&places[0], &places[places.len() - 1]);
        if self.is_axisymmetric {
            let [near, far] = [first, last].map(|place| {
                let radius = TAU * mean(place, &self.places)[0];
                (radius, dot(mean(place, &self.rates), area))
            });
            let circumference = (near.0 + far.0) / 2.0;
            return Moved {
                area: area.map(|x| x * circumference),
                amount: (near.0 * near.1 + far.0 * far.1) / 3.0
                    + (near.0 * far.1 + far.0 * near.1) / 6.0,
                growth: 0.0,
            };
        }
        // The ends count twice in space, where the part consists of two equal triangles.
        let inner = &places[1..places.len().max(2) - 1];
        let ends = if inner.is_empty() { 1.0 } else { 2.0 };
        let total = 2.0 * ends + inner.len() as f64;
        let weights = std::array::from_fn(|corner| {
            let inner: f64 = inner.iter().map(|place| place[corner]).sum();
            (ends * (first[corner] + last[corner]) + inner) / total
        });
        Moved {
            area,
            amount: dot(mean(&weights, &self.rates), area),
            growth: 0.0,
        }
    }

    /// The part of the face between two volumes that is inside of the cell, with the normal
    /// from the first to the second one.
    pub fn face(&self, edge: usize) -> Moved {
        let [a, b] = EDGE_VERTICES[edge];
        let share = self.volume / self.corners as f64;
        let area = std::array::from_fn(|i| share * (self.slopes[b][i] - self.slopes[a][i]));
        let mut places = vec![self.middle(&[a, b])];
        if self.corners == 4 {
            let others = (0..4).filter(|&corner| corner != a && corner != b);
            places.extend(others.map(|corner| self.middle(&[a, b, corner])));
        }
        places.push(self.whole());
        self.part(area, &places)
    }

    /// The part of a volume inside of the cell.
    pub fn share(&self, corner: usize) -> Moved {
        let share = self.volume / self.corners as f64;
        let slopes = self.slopes[..self.corners].iter().zip(&self.rates);
        let growth = share * slopes.map(|(slope, rate)| dot(*slope, *rate)).sum::<f64>();
        let (mut circumference, mut widening) = (1.0, 0.0);
        if self.is_axisymmetric {
            // As for the initial volumes.
            let near = 5.0 / 12.0;
            let whole = self.whole();
            let around = |values: &[Point; 4]| {
                TAU * (near * values[corner][0] + (1.0 - near) * mean(&whole, values)[0])
            };
            (circumference, widening) = (around(&self.places), around(&self.rates));
        }
        Moved {
            area: [0.0; 3],
            amount: share * circumference,
            growth: growth * circumference + share * widening,
        }
    }

    /// The part of an outer facet that belongs to the volume around one of its corners.
    pub fn side(&self, facet: usize, corner: usize) -> Moved {
        let own = facet_vertices(self.corners - 1, facet);
        let opposite = (0..self.corners).find(|corner| !own.contains(corner));
        let opposite = opposite.expect("a cell has more corners than its facets");
        let area = self.slopes[opposite].map(|x| -self.volume * x);
        let mut places = vec![self.middle(&[corner])];
        if own.len() == 3 {
            let others = own.iter().filter(|&&other| other != corner);
            places.extend(others.map(|&other| self.middle(&[corner, other])));
        }
        places.push(self.middle(own));
        self.part(area, &places)
    }
}

/// What a [`weakform_symbolic::Symbol::Moved`] on a face stands for, compared to the initial
/// `size`. `rates` are those at the centers of the volumes on both sides.
pub(crate) fn on_face(slot: Slot, moved: &Moved, rates: [Point; 2], size: f64) -> f64 {
    if !slot.part.is_rate() {
        return moved.area[slot.component] / size;
    }
    let plain: Point = std::array::from_fn(|i| (rates[0][i] + rates[1][i]) / 2.0);
    (moved.amount - dot(plain, moved.area)) / size
}
