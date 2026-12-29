//! Sizes of control volumes and of their faces in a mesh whose vertices have moved.
//!
//! They follow from the current places of the vertices and not from derivatives of the
//! displacement. So the areas around each volume add up to zero as vectors, and the volume
//! grows by exactly what its faces sweep over. Otherwise, a moving mesh would disturb even a
//! uniform flow, or lose some of what it contains.

use std::f64::consts::TAU;

use weakform_geometry::vector::cross;
use weakform_mesh::{Point, facet_vertices};
use weakform_symbolic::Slot;

use crate::assembly::{Geometry, volume_and_slopes};
use crate::division::{Division, Weights, share};
use crate::problem::{Coordinates, FieldData};
use crate::{Problem, State};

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
    division: Division,
}

fn dot(a: Point, b: Point) -> f64 {
    a.iter().zip(b).map(|(a, b)| a * b).sum()
}

fn mean(weights: &Weights, values: &[Point; 4]) -> Point {
    std::array::from_fn(|i| weights.iter().zip(values).map(|(w, v)| w * v[i]).sum())
}

impl MovedCell {
    /// A cell in the mesh as it is.
    pub fn unmoved(problem: &Problem, cell: usize) -> Self {
        MovedCell::at(problem, cell, problem.mesh.cell_points(cell), [[0.0; 3]; 4])
    }

    /// A cell whose vertices are displaced by a field.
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
        MovedCell::at(problem, cell, places, rates)
    }

    fn at(problem: &Problem, cell: usize, places: [Point; 4], rates: [Point; 4]) -> Self {
        let dimension = problem.mesh.dimension();
        let (volume, slopes) = volume_and_slopes(&Geometry::new(places), dimension);
        MovedCell {
            corners: dimension + 1,
            is_axisymmetric: problem.coordinates == Coordinates::Axisymmetric,
            places,
            rates,
            volume,
            slopes,
            division: problem.division(cell),
        }
    }

    /// The vector between two places. Differences between corners keep it exact in small
    /// cells far from the origin.
    fn between(&self, from: &Weights, to: &Weights) -> Point {
        std::array::from_fn(|i| {
            let parts = (1..self.corners).map(|corner| {
                let offset = self.places[corner][i] - self.places[0][i];
                (to[corner] - from[corner]) * offset
            });
            parts.sum()
        })
    }

    /// A part of a face with a given area, as a triangle or by the ends of a line. The normal
    /// points in the direction of the area.
    fn part(&self, area: Point, places: &[Weights; 3]) -> Moved {
        if self.corners == 4 {
            let rate = |i: usize| places.iter().map(|place| mean(place, &self.rates)[i]).sum();
            let sum: Point = std::array::from_fn(rate);
            return Moved {
                area,
                amount: dot(sum, area) / 3.0,
                growth: 0.0,
            };
        }
        let ends = [&places[0], &places[1]].map(|place| {
            let radius = match self.is_axisymmetric {
                true => TAU * mean(place, &self.places)[0],
                false => 1.0,
            };
            (radius, dot(mean(place, &self.rates), area))
        });
        let [near, far] = ends;
        let circumference = (near.0 + far.0) / 2.0;
        Moved {
            area: area.map(|x| x * circumference),
            amount: (near.0 * near.1 + far.0 * far.1) / 3.0
                + (near.0 * far.1 + far.0 * near.1) / 6.0,
            growth: 0.0,
        }
    }

    /// The part of the face between two volumes that is inside of the cell, with the normal
    /// from the first to the second one.
    pub fn face(&self, edge: usize) -> Moved {
        let mut total = Moved::default();
        for places in self.division.face(edge) {
            let along = self.between(&places[0], &places[1]);
            let area = match self.corners {
                4 => {
                    let normal = cross(along, self.between(&places[0], &places[2]));
                    normal.map(|x| x / 2.0)
                }
                3 => [along[1], -along[0], 0.0],
                _ => [1.0, 0.0, 0.0],
            };
            total.add(&self.part(area, &places), 1.0);
        }
        total
    }

    /// The part of a volume inside of the cell.
    pub fn share(&self, corner: usize) -> Moved {
        let (share, center) = self.division.share(corner);
        let share = share * self.volume;
        let slopes = self.slopes[..self.corners].iter().zip(&self.rates);
        let growth = share * slopes.map(|(slope, rate)| dot(*slope, *rate)).sum::<f64>();
        let (mut circumference, mut widening) = (1.0, 0.0);
        if self.is_axisymmetric {
            let around = |values: &[Point; 4]| TAU * mean(&center, values)[0];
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
        let whole = -self.volume * (self.corners - 1) as f64;
        let mut total = Moved::default();
        for places in self.division.part_of_side(facet, corner) {
            let share = match self.corners {
                4 => share(&places),
                _ => 1.0 / (self.corners - 1) as f64,
            };
            let area = self.slopes[opposite].map(|x| whole * share * x);
            total.add(&self.part(area, &places), 1.0);
        }
        total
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
