//! Points that move through the fields of a solution, such as electrons, drops or light.
//!
//! Every point has a position and further unknowns, first of all its velocity, with ordinary
//! differential equations. Fields are smooth only within cells, so that each step ends where the
//! point leaves a cell. What points leave behind on their way goes to the corners of the cells.

use std::collections::HashMap;

use weakform_kernels::map;
use weakform_mesh::{BoundaryId, DomainId, Point};
use weakform_symbolic::{Expr, Graph, Program, Symbol};

use crate::assembly::{Layout, Side, facet_normal};
use crate::basis::Tables;
use crate::problem::{Coordinates, Region};
use crate::{Error, Field, Problem, State};

/// Coefficients of the method of order 5 and of its error.
const STAGES: [&[f64]; 6] = [
    &[1.0 / 5.0],
    &[3.0 / 40.0, 9.0 / 40.0],
    &[44.0 / 45.0, -56.0 / 15.0, 32.0 / 9.0],
    &[
        19372.0 / 6561.0,
        -25360.0 / 2187.0,
        64448.0 / 6561.0,
        -212.0 / 729.0,
    ],
    &[
        9017.0 / 3168.0,
        -355.0 / 33.0,
        46732.0 / 5247.0,
        49.0 / 176.0,
        -5103.0 / 18656.0,
    ],
    &[
        35.0 / 384.0,
        0.0,
        500.0 / 1113.0,
        125.0 / 192.0,
        -2187.0 / 6784.0,
        11.0 / 84.0,
    ],
];
const TIMES: [f64; 6] = [1.0 / 5.0, 3.0 / 10.0, 4.0 / 5.0, 8.0 / 9.0, 1.0, 1.0];
const ERRORS: [f64; 7] = [
    71.0 / 57600.0,
    0.0,
    -71.0 / 16695.0,
    71.0 / 1920.0,
    -17253.0 / 339200.0,
    22.0 / 525.0,
    -1.0 / 40.0,
];
/// Barycentric coordinates of this size are on a facet.
const ON_FACET: f64 = 1e-10;

/// An unknown of a moving point in formulas: first the components of its velocity.
pub fn own(index: usize) -> Expr {
    Expr::symbol(Symbol::Own(index))
}

/// What happens to a point at a boundary.
#[derive(Clone)]
pub enum Event {
    Ends,
    /// It stays on its side with new unknowns, formulas of the old ones and the outward normal.
    Returns(Vec<Expr>),
    /// One part of it passes and another one stays on its side, like light at a lens. An
    /// unknown says how large they are. Formulas may contain fields on the other side.
    Divides {
        ahead: Vec<Expr>,
        back: Vec<Expr>,
        share: usize,
        /// A part that is smaller goes with the other one.
        smallest: f64,
    },
}

/// The laws by which points move.
#[derive(Clone)]
pub struct Motion {
    /// Points end where they leave these domains.
    pub domains: Vec<DomainId>,
    /// How the position changes.
    pub velocity: Vec<Expr>,
    /// How the unknowns change.
    pub rates: Vec<Expr>,
    /// How many of them are components of a velocity. These come first.
    pub speeds: usize,
    /// Points end where one of these becomes negative.
    pub limits: Vec<Expr>,
    /// What a point leaves behind per time.
    pub deposits: Vec<Expr>,
    /// Points end at all other boundaries around the domains, and pass those inside.
    ///
    /// An event may only concern points that come from one domain.
    pub events: Vec<(BoundaryId, Option<DomainId>, Event)>,
    /// Relative errors of each step.
    pub tolerance: f64,
    /// Time after which points end.
    pub longest: f64,
}

/// Where a point begins.
#[derive(Clone, Debug)]
pub struct Start {
    pub time: f64,
    pub cell: usize,
    pub position: Point,
    pub unknowns: Vec<f64>,
    /// A factor for what it leaves behind, such as the number of particles per time.
    pub weight: f64,
}

#[derive(Clone, Debug)]
pub struct Moment {
    pub time: f64,
    pub cell: usize,
    pub position: Point,
    pub unknowns: Vec<f64>,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum End {
    /// The boundary, if it has a name, and the facet.
    Boundary(Option<BoundaryId>, usize),
    /// One of the limits was reached.
    Limit(usize),
    /// The time was over, or the point went around forever.
    Time,
}

/// The way of a point.
#[derive(Clone, Debug)]
pub struct Track {
    pub moments: Vec<Moment>,
    pub end: End,
    pub returns: Vec<Return>,
    pub weight: f64,
}

/// A place at a boundary at which a point has returned.
#[derive(Clone, Debug)]
pub struct Return {
    pub boundary: BoundaryId,
    pub facet: usize,
    pub position: Point,
    /// Before and after.
    pub unknowns: [Vec<f64>; 2],
}

/// Compiled formulas with the places of the own unknowns among their inputs.
struct Law {
    program: Program,
    own: Vec<(usize, usize)>,
    count: usize,
}

/// Memory that evaluations use again.
#[derive(Default)]
struct Memory {
    inputs: Vec<f64>,
    registers: Vec<f64>,
}

/// The state of a point: its position, then the unknowns.
type Values = Vec<f64>;

struct Follower<'a> {
    problem: &'a Problem,
    motion: &'a Motion,
    state: &'a State,
    layout: Layout,
    /// Velocities and rates.
    law: Law,
    limits: Law,
    deposits: Law,
    /// New unknowns after each of the events, unless points end there.
    events: Vec<Option<Law>>,
    boundaries: HashMap<(usize, usize), BoundaryId>,
    axes: usize,
}

impl Law {
    fn new(problem: &Problem, exprs: &[Expr], region: Region) -> Result<Self, Error> {
        let mut graph = Graph::default();
        let mut roots = Vec::new();
        for expr in exprs {
            roots.push(graph.insert(&problem.prepared(expr, region)?));
        }
        let program = graph.compile(&roots);
        problem.check_symbols(&program, region)?;
        let own = program.symbols().iter().enumerate();
        let own = own.filter_map(|(place, symbol)| match symbol {
            Symbol::Own(index) => Some((place, *index)),
            _ => None,
        });
        Ok(Law {
            own: own.collect(),
            program,
            count: exprs.len(),
        })
    }
}

impl Problem {
    /// The barycentric coordinates of points in cells.
    pub fn coordinates_in(&self, places: &[(usize, Point)]) -> Vec<Vec<f64>> {
        let place = |&(cell, position): &(usize, Point)| {
            let reference = self.side(cell).shape.unmap(position);
            let own = &reference[..self.mesh().dimension()];
            let mut all = vec![1.0 - own.iter().sum::<f64>()];
            all.extend_from_slice(own);
            all
        };
        places.iter().map(place).collect()
    }

    /// The values of formulas at points in given cells.
    pub fn evaluate_in_cells(
        &self,
        state: &State,
        exprs: &[Expr],
        places: &[(usize, Point)],
    ) -> Result<Vec<Vec<f64>>, Error> {
        let nothing = Motion {
            domains: Vec::new(),
            velocity: Vec::new(),
            rates: Vec::new(),
            speeds: 0,
            limits: Vec::new(),
            deposits: Vec::new(),
            events: Vec::new(),
            tolerance: 0.0,
            longest: 0.0,
        };
        let follower = Follower {
            problem: self,
            motion: &nothing,
            state,
            layout: self.layout(),
            law: Law::new(self, exprs, Region::Volume)?,
            limits: Law::new(self, &[], Region::Volume)?,
            deposits: Law::new(self, &[], Region::Volume)?,
            events: Vec::new(),
            boundaries: HashMap::new(),
            axes: self.mesh().axes(),
        };
        let mut memory = Memory::default();
        let value = |&(cell, point): &(usize, Point)| {
            let mut side = self.side(cell);
            follower.evaluate(&follower.law, (&mut side, None), (0.0, &point), &mut memory)
        };
        Ok(places.iter().map(value).collect())
    }

    /// Follows points through the fields of a state. Also returns what they leave behind per
    /// time in the surroundings of each vertex, one list for each of the deposits.
    pub fn follow(
        &self,
        state: &State,
        motion: &Motion,
        starts: &[Start],
    ) -> Result<(Vec<Track>, Vec<Vec<f64>>), Error> {
        let axes = self.mesh().axes();
        let inside = Region::Volume;
        let laws: Vec<Expr> = motion
            .velocity
            .iter()
            .chain(&motion.rates)
            .cloned()
            .collect();
        let mut events = Vec::new();
        for (boundary, domain, event) in &motion.events {
            let region = match domain {
                Some(domain) => Region::Side(*boundary, *domain),
                None => Region::Boundary(*boundary),
            };
            let unknowns = match event {
                Event::Ends => None,
                Event::Returns(unknowns) => Some(unknowns.clone()),
                Event::Divides { ahead, back, .. } => Some([&ahead[..], back].concat()),
            };
            let law = unknowns.map(|unknowns| Law::new(self, &unknowns, region));
            events.push(law.transpose()?);
        }
        let facets = self.mesh().boundary_facets().iter();
        let sides = facets.flat_map(|facet| {
            let sides = self.mesh().facet_sides(facet);
            sides.map(|side| (side, facet.boundary))
        });
        let follower = Follower {
            problem: self,
            motion,
            state,
            layout: self.layout(),
            law: Law::new(self, &laws, inside)?,
            limits: Law::new(self, &motion.limits, inside)?,
            deposits: Law::new(self, &motion.deposits, inside)?,
            events,
            boundaries: sides.collect(),
            axes,
        };
        let results = map(starts.len(), |index| {
            let mut waiting = vec![starts[index].clone()];
            let mut results = Vec::new();
            while let Some(start) = waiting.pop() {
                results.push(follower.follow(&start, &mut waiting));
            }
            results
        });
        let mut left = vec![vec![0.0; self.mesh().vertices().len()]; motion.deposits.len()];
        let mut tracks = Vec::with_capacity(results.len());
        for (track, deposits) in results.into_iter().flatten() {
            for (vertex, amounts) in deposits {
                for (sum, amount) in left.iter_mut().zip(amounts) {
                    sum[vertex] += track.weight * amount;
                }
            }
            tracks.push(track);
        }
        Ok((tracks, left))
    }
}

fn combine(start: &[f64], step: f64, slopes: &[Values], factors: &[f64]) -> Values {
    let mut result = start.to_vec();
    for (slope, factor) in slopes.iter().zip(factors) {
        for (value, slope) in result.iter_mut().zip(slope) {
            *value += step * factor * slope;
        }
    }
    result
}

/// A step within a cell.
struct Step {
    length: f64,
    ends: [Values; 2],
    slopes: [Values; 2],
    error: f64,
}

impl Step {
    /// The state after a part of the step, with an error of order 4.
    fn at(&self, part: f64) -> Values {
        let rest = 1.0 - part;
        let factors = [
            (1.0 + 2.0 * part) * rest * rest,
            part * part * (3.0 - 2.0 * part),
        ];
        let slopes = [
            self.length * part * rest * rest,
            -self.length * part * part * rest,
        ];
        (0..self.ends[0].len())
            .map(|i| {
                factors[0] * self.ends[0][i]
                    + factors[1] * self.ends[1][i]
                    + slopes[0] * self.slopes[0][i]
                    + slopes[1] * self.slopes[1][i]
            })
            .collect()
    }
}

impl Follower<'_> {
    fn point(&self, values: &[f64]) -> Point {
        let mut point = [0.0; 3];
        point[..self.axes].copy_from_slice(&values[..self.axes]);
        point
    }

    /// Barycentric coordinates in a cell.
    fn coordinates(&self, side: &Side, values: &[f64]) -> Vec<f64> {
        let dimension = self.problem.mesh().dimension();
        let reference = side.shape.unmap(self.point(values));
        let rest = 1.0 - reference[..dimension].iter().sum::<f64>();
        let mut all = vec![rest];
        all.extend_from_slice(&reference[..dimension]);
        all
    }

    /// Evaluates formulas for a point in a cell or on one of its facets, or a little outside.
    fn evaluate(
        &self,
        law: &Law,
        (side, facet): (&mut Side, Option<usize>),
        (time, values): (f64, &[f64]),
        memory: &mut Memory,
    ) -> Vec<f64> {
        self.evaluate_with(law, (side, facet, None), (time, values), memory)
    }

    /// The same with the cell on the other side of the facet.
    fn evaluate_with(
        &self,
        law: &Law,
        (side, facet, neighbor): (&mut Side, Option<usize>, Option<&mut Side>),
        (time, values): (f64, &[f64]),
        memory: &mut Memory,
    ) -> Vec<f64> {
        let mut results = vec![0.0; law.count];
        if law.count == 0 {
            return results;
        }
        let dimension = self.problem.mesh().dimension();
        let position = self.point(values);
        let reference = side.shape.unmap(position);
        let tables = Tables::reference(dimension, reference);
        let (_, geometry) = side.shape.at(reference, &tables);
        side.tables = geometry.physical_tables(&tables);
        let normal = side.shape.normal(&geometry);
        let place = (side.cell, facet);
        let mut location = self
            .problem
            .location(&side.shape, place, position, normal, &geometry);
        if let Some(facet) = facet {
            location.normal = facet_normal(&geometry, &tables, facet).0;
        }
        let neighbor = neighbor.map(|neighbor| {
            let reference = neighbor.shape.unmap(position);
            let tables = Tables::reference(dimension, reference);
            let (_, geometry) = neighbor.shape.at(reference, &tables);
            neighbor.tables = geometry.physical_tables(&tables);
            &*neighbor
        });
        self.problem.gather_inputs(
            &law.program,
            &self.layout,
            &location,
            (side, neighbor),
            self.state,
            &mut memory.inputs,
        );
        for &(place, index) in &law.own {
            memory.inputs[place] = values[self.axes + index];
        }
        for (place, symbol) in law.program.symbols().iter().enumerate() {
            if *symbol == Symbol::Time {
                memory.inputs[place] = self.state.time + time;
            }
        }
        law.program
            .evaluate(&memory.inputs, &mut memory.registers, &mut results);
        results
    }

    fn step(
        &self,
        side: &mut Side,
        (time, start): (f64, &Values),
        slope: &Values,
        length: f64,
        memory: &mut Memory,
    ) -> Step {
        let mut slopes = vec![slope.clone()];
        let mut end = Vec::new();
        for (factors, part) in STAGES.iter().zip(TIMES) {
            end = combine(start, length, &slopes, factors);
            let moment = (time + part * length, end.as_slice());
            slopes.push(self.evaluate(&self.law, (side, None), moment, memory));
        }
        let zero = vec![0.0; start.len()];
        let errors = combine(&zero, length, &slopes, &ERRORS);
        // Positions are compared with the cell, velocities with the speed.
        let size = |values: &Values, range: std::ops::Range<usize>| -> f64 {
            values[range].iter().map(|x| x * x).sum::<f64>().sqrt()
        };
        let axes = self.axes;
        let speeds = axes..axes + self.motion.speeds;
        let speed = size(start, speeds.clone()).max(size(&end, speeds.clone()));
        let mut error = size(&errors, 0..axes) / side.shape.size();
        error = error.max(size(&errors, speeds.clone()) / speed.max(f64::MIN_POSITIVE));
        for i in speeds.end..start.len() {
            let size = start[i].abs().max(end[i].abs()).max(f64::MIN_POSITIVE);
            error = error.max(errors[i].abs() / size);
        }
        let last = slopes.pop().expect("there are stages");
        Step {
            length,
            ends: [start.clone(), end],
            slopes: [slope.clone(), last],
            error: error / self.motion.tolerance,
        }
    }

    /// Follows a point until it ends. Parts that go other ways are added to those that wait.
    fn follow(&self, start: &Start, waiting: &mut Vec<Start>) -> (Track, Vec<(usize, Vec<f64>)>) {
        /// Steps after which a point is lost.
        const LARGEST_COUNT: usize = 200_000;
        /// Cells in a row that a point only touches, after which it is moved a little.
        const MOST_TOUCHED: usize = 20;
        let mut memory = Memory::default();
        let mut side = self.problem.side(start.cell);
        let mut values: Values = start.position[..self.axes].to_vec();
        values.extend_from_slice(&start.unknowns);
        let mut time = start.time;
        let mut length: Option<f64> = None;
        let mut touched = 0;
        let mut deposits: HashMap<usize, Vec<f64>> = HashMap::new();
        let mut returns = Vec::new();
        let mut others = Vec::new();
        let mut moments = vec![self.moment(time, &side, &values)];
        let mut end = End::Time;
        let speed = |slope: &Values| {
            let own = slope[..self.axes].iter().map(|x| x * x);
            own.sum::<f64>().sqrt()
        };
        let mut slope = self.evaluate(&self.law, (&mut side, None), (time, &values), &mut memory);
        for _ in 0..LARGEST_COUNT {
            if time >= self.motion.longest || !values.iter().all(|x| x.is_finite()) {
                break;
            }
            // A point on a facet that moves outwards is in the next cell already.
            let size = side.shape.size();
            let here = self.coordinates(&side, &values);
            let tiny = 1e-6 * size / speed(&slope).max(f64::MIN_POSITIVE);
            let ahead: Values = values
                .iter()
                .zip(&slope)
                .map(|(x, v)| x + tiny * v)
                .collect();
            let ahead = self.coordinates(&side, &ahead);
            let leaves = |i: &usize| here[*i] <= ON_FACET && ahead[*i] < here[*i];
            let leaving = (0..here.len()).filter(leaves);
            let leaving =
                leaving.min_by(|&a, &b| (ahead[a] - here[a]).total_cmp(&(ahead[b] - here[b])));
            if let Some(facet) = leaving {
                touched += 1;
                match self.cross(
                    (&mut side, facet),
                    (time, &mut values),
                    (&mut returns, &mut others),
                    &mut memory,
                ) {
                    None => {}
                    Some(found) => {
                        end = found;
                        break;
                    }
                }
                if touched > MOST_TOUCHED {
                    // Along an edge, points may go around it without an end.
                    let point = self.point(&values);
                    let corners = self.corners(&side);
                    let moved = std::array::from_fn(|i| {
                        let sum: f64 = corners.iter().map(|corner| corner[i]).sum();
                        point[i] + 1e-9 * (sum / corners.len() as f64 - point[i])
                    });
                    let domains = Some(self.motion.domains.as_slice());
                    let Some(cell) = self.problem.cell_at(moved, None, domains) else {
                        break;
                    };
                    side = self.problem.side(cell);
                    values[..self.axes].copy_from_slice(&moved[..self.axes]);
                    touched = 0;
                }
                slope = self.evaluate(&self.law, (&mut side, None), (time, &values), &mut memory);
                continue;
            }
            // Points at rest begin to move with their acceleration.
            let growth = slope[self.axes..self.axes + self.motion.speeds].iter();
            let growth = growth.map(|x| x * x).sum::<f64>().sqrt();
            let largest = (0.5 * size / speed(&slope))
                .min((size / growth).sqrt())
                .min(self.motion.longest - time);
            if !largest.is_finite() {
                break;
            }
            let mut trial = length.unwrap_or(0.1 * largest).min(largest);
            let mut step;
            loop {
                step = self.step(&mut side, (time, &values), &slope, trial, &mut memory);
                if step.error <= 1.0 {
                    break;
                }
                let factor = (0.9 * step.error.powf(-0.2)).clamp(0.1, 0.9);
                trial *= if factor.is_finite() { factor } else { 0.1 };
                if trial < 1e-14 * largest {
                    break;
                }
            }
            let growth = 0.9 * step.error.max(1e-10).powf(-0.2);
            length = Some(trial * growth.clamp(0.2, 4.0));
            // The first facet that the point reaches in this step
            if let Some(part) = self.way_out(&side, &step) {
                step = self.step(
                    &mut side,
                    (time, &values),
                    &slope,
                    part * trial,
                    &mut memory,
                );
                if part > 1e-9 {
                    touched = 0;
                }
            } else {
                touched = 0;
            }
            self.leave(&mut side, time, &step, &mut deposits, &mut memory);
            time += step.length;
            let Step { ends, slopes, .. } = step;
            [_, values] = ends;
            [_, slope] = slopes;
            moments.push(self.moment(time, &side, &values));
            let limits = self.evaluate(
                &self.limits,
                (&mut side, None),
                (time, &values),
                &mut memory,
            );
            if let Some(reached) = limits.iter().position(|&limit| limit < 0.0) {
                end = End::Limit(reached);
                break;
            }
        }
        waiting.extend(others.into_iter().map(|other| Start {
            weight: start.weight,
            ..other
        }));
        let track = Track {
            moments,
            end,
            returns,
            weight: start.weight,
        };
        let mut deposits: Vec<_> = deposits.into_iter().collect();
        deposits.sort_unstable_by_key(|(vertex, _)| *vertex);
        (track, deposits)
    }

    fn moment(&self, time: f64, side: &Side, values: &Values) -> Moment {
        Moment {
            time,
            cell: side.cell,
            position: self.point(values),
            unknowns: values[self.axes..].to_vec(),
        }
    }

    fn corners(&self, side: &Side) -> Vec<Point> {
        let mesh = self.problem.mesh();
        let vertices = mesh.cell_vertices(side.cell).iter();
        vertices.map(|&v| mesh.vertices()[v]).collect()
    }

    /// The part of a step after which the point leaves its cell, if it does.
    fn way_out(&self, side: &Side, step: &Step) -> Option<f64> {
        /// Places at which the way is looked at, as it may leave the cell and return.
        const PLACES: usize = 4;
        let count = self.problem.mesh().dimension() + 1;
        // Coordinates that begin on a facet become positive first.
        let begins = self.coordinates(side, &step.ends[0]);
        let is_outside = |part: f64| {
            let now = self.coordinates(side, &step.at(part));
            (0..count).any(|i| now[i] < -ON_FACET.min(begins[i].abs() + 1e-13))
        };
        let mut before = 0.0;
        for place in 1..=PLACES {
            let part = place as f64 / PLACES as f64;
            if !is_outside(part) {
                before = part;
                continue;
            }
            let mut range = [before, part];
            for _ in 0..60 {
                let middle = 0.5 * (range[0] + range[1]);
                range[usize::from(is_outside(middle))] = middle;
                if range[1] - range[0] < 1e-13 {
                    break;
                }
            }
            return Some(range[1]);
        }
        None
    }

    /// Lets a point pass a facet, or tells why it ends there.
    fn cross(
        &self,
        (side, facet): (&mut Side, usize),
        (time, values): (f64, &mut Values),
        (returns, others): (&mut Vec<Return>, &mut Vec<Start>),
        memory: &mut Memory,
    ) -> Option<End> {
        let mesh = self.problem.mesh();
        let boundary = self.boundaries.get(&(side.cell, facet)).copied();
        let next = mesh.neighbor(side.cell, facet);
        let next = next.filter(|&next| self.motion.domains.contains(&mesh.cell_domain(next)));
        if let Some(boundary) = boundary {
            let own = mesh.cell_domain(side.cell);
            let mut events = self.motion.events.iter();
            let event = events.position(|(known, domain, _)| {
                *known == boundary && domain.is_none_or(|domain| domain == own)
            });
            let law = event.and_then(|event| self.events[event].as_ref());
            if let Some((event, law)) = event.zip(law) {
                let before = values[self.axes..].to_vec();
                let mut other = next.map(|next| self.problem.side(next));
                let place = (&mut *side, Some(facet), other.as_mut());
                let mut after = self.evaluate_with(law, place, (time, values), memory);
                if let (
                    Event::Divides {
                        share, smallest, ..
                    },
                    Some(next),
                ) = (&self.motion.events[event].2, next)
                {
                    let mut back = after.split_off(before.len());
                    let parts = [after[*share], back[*share]];
                    if parts[0].min(parts[1]) >= *smallest {
                        others.push(Start {
                            time,
                            cell: side.cell,
                            position: self.point(values),
                            unknowns: back,
                            weight: 0.0,
                        });
                    } else if parts[1] > parts[0] {
                        back[*share] += parts[0];
                        values[self.axes..].copy_from_slice(&back);
                        return None;
                    } else {
                        after[*share] += parts[1];
                    }
                    values[self.axes..].copy_from_slice(&after);
                    *side = self.problem.side(next);
                    return None;
                }
                values[self.axes..].copy_from_slice(&after);
                let place = self.facet_number(side.cell, facet);
                returns.push(Return {
                    boundary,
                    facet: place,
                    position: self.point(values),
                    unknowns: [before, after],
                });
                return None;
            }
            if event.is_some() || next.is_none() && !self.is_axis(values, side) {
                return Some(End::Boundary(
                    Some(boundary),
                    self.facet_number(side.cell, facet),
                ));
            }
        }
        match next {
            Some(next) => {
                *side = self.problem.side(next);
                None
            }
            None if self.is_axis(values, side) => {
                // On the other side of the axis, everything is the same.
                values[0] = values[0].abs();
                values[self.axes] = -values[self.axes];
                None
            }
            None => Some(End::Boundary(None, usize::MAX)),
        }
    }

    fn is_axis(&self, values: &Values, side: &Side) -> bool {
        self.problem.coordinates() == Coordinates::Axisymmetric
            && values[0].abs() < 1e-9 * side.shape.size()
    }

    /// The number of a facet among those of the boundaries.
    fn facet_number(&self, cell: usize, facet: usize) -> usize {
        let facets = self.problem.mesh().boundary_facets();
        let is_same = |place: &weakform_mesh::BoundaryFacet| {
            let mut sides = self.problem.mesh().facet_sides(place);
            sides.any(|side| side == (cell, facet))
        };
        facets.iter().position(is_same).unwrap_or(usize::MAX)
    }

    /// Adds what a point leaves behind in a step to the corners of its cell.
    fn leave(
        &self,
        side: &mut Side,
        time: f64,
        step: &Step,
        deposits: &mut HashMap<usize, Vec<f64>>,
        memory: &mut Memory,
    ) {
        if self.deposits.count == 0 {
            return;
        }
        // Gauss points
        let offset = 0.6_f64.sqrt() / 2.0;
        let points = [
            (0.5 - offset, 5.0 / 18.0),
            (0.5, 4.0 / 9.0),
            (0.5 + offset, 5.0 / 18.0),
        ];
        let vertices = self.problem.mesh().cell_vertices(side.cell).to_vec();
        for (part, weight) in points {
            let values = step.at(part);
            let moment = (time + part * step.length, values.as_slice());
            let amounts = self.evaluate(&self.deposits, (side, None), moment, memory);
            let shares = self.coordinates(side, &values);
            for (vertex, share) in vertices.iter().zip(shares) {
                let sums = deposits
                    .entry(*vertex)
                    .or_insert_with(|| vec![0.0; amounts.len()]);
                for (sum, amount) in sums.iter_mut().zip(&amounts) {
                    *sum += weight * step.length * share * amount;
                }
            }
        }
    }
}

impl Problem {
    /// Sets a component of a linear field to a density whose integral over the surroundings of
    /// each vertex is the given amount, in domains or on boundaries.
    pub fn set_density(
        &self,
        state: &mut State,
        (field, component): (Field, usize),
        regions: &[Region],
        amounts: &[f64],
    ) -> Result<(), Error> {
        let mut measure = self.with_equations(Vec::new(), Vec::new());
        for &region in regions {
            measure.add_term(region, field.value_slot(component), 1.0.into());
        }
        let kernels = measure.compile_kernels(false)?;
        let sizes = measure.assemble(&kernels, &self.zero_state(), &self.no_rates(), None);
        let data = self.data(field);
        for (vertex, amount) in amounts.iter().enumerate() {
            let dof = data.offset + vertex * data.stride + component;
            let size = sizes.values[dof];
            state.values[dof] = if size > 0.0 { amount / size } else { 0.0 };
        }
        Ok(())
    }

    /// The cell that contains a position.
    pub fn cell_with(&self, position: Point) -> Option<usize> {
        self.cell_at(position, None, None)
    }

    /// All values of a field.
    pub fn values_of(&self, state: &State, field: Field) -> Vec<f64> {
        state.values[self.dof_range(self.data(field))].to_vec()
    }

    pub fn set_values_of(&self, state: &mut State, field: Field, values: &[f64]) {
        state.values[self.dof_range(self.data(field))].copy_from_slice(values);
    }
}
