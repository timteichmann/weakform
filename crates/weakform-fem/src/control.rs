//! Balances over control volumes around the nodes of linear fields.
//!
//! The volumes are polyhedra that share faces with their neighbors. All that is needed of
//! them are their sizes and, for each pair of neighbors, the total area of the faces
//! between them. Their unknowns are those of linear elements, so that both kinds of
//! equations can be solved together.

use std::collections::HashMap;
use std::sync::Arc;

use weakform_kernels::{for_each_chunk, map, thread_count, vectorized};
use weakform_linalg::CsrMatrix;
use weakform_mesh::{DomainId, EDGE_VERTICES, Mesh, Metric, NearestFacet, Point};
use weakform_symbolic::{LANES, Lanes, Part, Program, Slot, Symbol};

use crate::assembly::{Kernel, Remote, Shape, Side};
use crate::basis::Element;
use crate::moved::{Moved, MovedCell, on_face};
use crate::problem::Coordinates;
use crate::{Error, Problem, Region, State};

/// Number of volumes that a thread processes at a time.
const PART: usize = 512;

/// The faces between two volumes, seen from one of them.
struct Face {
    neighbor: u32,
    /// The way to the center of the neighbor. Where a mesh repeats itself, this is a copy
    /// next to the volume.
    offset: Point,
    /// The ways along which the gradients in the volume and in the neighbor tell the change
    /// between them, see [`ControlVolumes::follow_layers`].
    ways: [Point; 2],
    /// The normal times the area.
    area: Point,
    /// What the difference of the values contributes to the gradient.
    slope: Point,
    /// The entry of the matrix of linear elements for diffusion, with the opposite sign.
    conductance: f64,
}

impl Face {
    /// The area, which is never zero.
    fn size(&self) -> f64 {
        length(self.area).max(f64::MIN_POSITIVE)
    }
}

/// Control volumes with the connections between them.
pub(crate) struct ControlVolumes {
    /// The fields that have an unknown in each volume.
    fields: Vec<usize>,
    /// The first unknown of each field for each volume.
    unknowns: Vec<u32>,
    centers: Vec<Point>,
    sizes: Vec<f64>,
    metrics: Vec<[Point; 3]>,
    /// Position of the first face of each volume.
    starts: Vec<usize>,
    faces: Vec<Face>,
    cells: Vec<u32>,
    /// The volumes around the corners of each cell.
    members: Vec<[u32; 4]>,
    /// For each edge of each cell, the faces that belong to it as seen from both ends.
    edge_faces: Vec<[[u32; 2]; 6]>,
}

impl ControlVolumes {
    /// The volumes of a domain. `fields` must exist there and have values at vertices, or
    /// a single one everywhere.
    pub fn new(problem: &Problem, domain: DomainId, fields: Vec<usize>) -> Self {
        let dimension = problem.mesh.dimension();
        let corners = dimension + 1;
        let mesh = &problem.mesh;
        let cells = (0..mesh.cell_count()).filter(|&cell| mesh.cell_domain(cell) == domain);
        let mut known: HashMap<Vec<u32>, u32> = HashMap::new();
        let mut volumes = ControlVolumes {
            fields,
            unknowns: Vec::new(),
            centers: Vec::new(),
            sizes: Vec::new(),
            metrics: Vec::new(),
            starts: Vec::new(),
            faces: Vec::new(),
            cells: cells.clone().map(|cell| cell as u32).collect(),
            members: Vec::new(),
            edge_faces: Vec::new(),
        };
        // Both volumes, the way between them, the area and the slopes at both ends of each
        // edge of a cell, with the place of the cell, the edge and the end.
        type Origin = (u32, u8, u8);
        let mut parts: Vec<([u32; 2], Point, Point, (Point, f64), Origin)> = Vec::new();
        for (place, cell) in cells.enumerate() {
            let shape = Shape::new(mesh, cell);
            let (_, slopes) = shape.volume_and_slopes();
            let metric = shape.metric();
            let divided = MovedCell::unmoved(problem, cell);
            let shares: Vec<f64> = (0..corners).map(|i| divided.share(i).amount).collect();
            let amount: f64 = shares.iter().sum();
            let mut members = [0; 4];
            for (corner, member) in members[..corners].iter_mut().enumerate() {
                let position = mesh.vertices()[mesh.cell_vertices(cell)[corner]];
                let key = volumes.fields.iter().map(|&index| {
                    let field = &problem.fields[index];
                    let is_uniform = field.element == Element::Uniform;
                    let node = problem.node(field, cell, if is_uniform { 0 } else { corner });
                    (field.offset + node * field.stride) as u32
                });
                let key: Vec<u32> = key.collect();
                *member = *known.entry(key).or_insert_with_key(|key| {
                    volumes.unknowns.extend(key);
                    volumes.centers.push(position);
                    volumes.sizes.push(0.0);
                    volumes.metrics.push([[0.0; 3]; 3]);
                    (volumes.sizes.len() - 1) as u32
                });
                let share = shares[corner];
                volumes.sizes[*member as usize] += share;
                let total = volumes.metrics[*member as usize].iter_mut().flatten();
                for (total, value) in total.zip(metric.iter().flatten()) {
                    *total += share * value;
                }
            }
            volumes.members.push(members);
            for (edge, [a, b]) in EDGE_VERTICES.into_iter().enumerate() {
                if a.max(b) >= corners {
                    continue;
                }
                let area = divided.face(edge).area;
                let [first, second] = [a, b].map(|corner| members[corner]);
                let along_edge = |corner: usize, factor: f64| slopes[corner].map(|x| x * factor);
                let conductance = -amount * along(slopes[a], slopes[b]);
                let ends = [a, b].map(|corner| mesh.vertices()[mesh.cell_vertices(cell)[corner]]);
                let offset: Point = std::array::from_fn(|i| ends[1][i] - ends[0][i]);
                let back = |vector: Point| vector.map(|x| -x);
                let origin = |end: u8| (place as u32, edge as u8, end);
                parts.push((
                    [first, second],
                    offset,
                    area,
                    (along_edge(b, shares[a]), conductance),
                    origin(0),
                ));
                parts.push((
                    [second, first],
                    back(offset),
                    back(area),
                    (along_edge(a, shares[b]), conductance),
                    origin(1),
                ));
            }
        }
        for (metric, size) in volumes.metrics.iter_mut().zip(&volumes.sizes) {
            metric.iter_mut().flatten().for_each(|value| *value /= size);
        }
        parts.sort_by_key(|part| part.0);
        volumes.edge_faces = vec![[[0; 2]; 6]; volumes.cells.len()];
        volumes.starts = vec![0; volumes.sizes.len() + 1];
        let mut last = None;
        // The first face of the current pair.
        let mut first = 0;
        for (pair, offset, area, (slope, conductance), (place, edge, end)) in parts {
            if last != Some(pair) {
                last = Some(pair);
                first = volumes.faces.len();
            }
            // In a short mesh that repeats itself, a volume can have the same neighbor on
            // both sides.
            let is_same = |face: &Face| {
                let error = (0..3).map(|i| (face.offset[i] - offset[i]).abs());
                error.sum::<f64>() <= 1e-3 * length(offset)
            };
            let index = volumes.faces[first..].iter().position(is_same);
            let index = index.map_or(volumes.faces.len(), |index| first + index);
            if index == volumes.faces.len() {
                volumes.starts[pair[0] as usize + 1] += 1;
                volumes.faces.push(Face {
                    neighbor: pair[1],
                    offset,
                    ways: [offset; 2],
                    area: [0.0; 3],
                    slope: [0.0; 3],
                    conductance: 0.0,
                });
            }
            volumes.edge_faces[place as usize][edge as usize][end as usize] = index as u32;
            let face = &mut volumes.faces[index];
            face.conductance += conductance;
            for i in 0..3 {
                face.area[i] += area[i];
                face.slope[i] += slope[i] / volumes.sizes[pair[0] as usize];
            }
        }
        for i in 1..volumes.starts.len() {
            volumes.starts[i] += volumes.starts[i - 1];
        }
        volumes.follow_layers(mesh);
        volumes
    }

    /// Makes the ways between volumes follow layers of flat cells along curved walls.
    ///
    /// The straight way between two volumes of such a layer leaves it, often by many times its
    /// thickness. According to the steep gradient across the layer, everything would change
    /// a lot on this way, although it is the same at both ends. How far they are apart across
    /// the layer is told by their distances from the wall instead. A quantity that only depends on
    /// the distance then changes as much as it should. Nothing is different where the wall is
    /// plane.
    fn follow_layers(&mut self, mesh: &Mesh) {
        /// Ratio of length and thickness above which cells begin to form layers.
        const FLAT: f64 = 4.0;
        /// Least cosine of the angle between the directions across the cells and away from
        /// the wall.
        const ALIGNED: f64 = 0.9;
        if mesh.dimension() < 2 {
            return;
        }
        let domain = |cell: usize| mesh.cell_domain(cell);
        let cells = self.cells.iter().map(|&cell| cell as usize);
        let facets = cells.flat_map(|cell| (0..=mesh.dimension()).map(move |i| (cell, i)));
        let walls = facets.filter(|&(cell, facet)| {
            let neighbor = mesh.neighbor(cell, facet);
            let is_outside = neighbor.is_none_or(|other| domain(other) != domain(cell));
            is_outside && {
                let size = mesh.facet_measure(cell, facet);
                let size = size.powf(1.0 / (mesh.dimension() - 1) as f64);
                FLAT * mesh.height_above(cell, facet) < size
            }
        });
        let Some(nearest) = NearestFacet::among(mesh, walls) else {
            return;
        };
        let distances = map(self.count(), |volume| nearest.find(self.centers[volume]).0);
        let change =
            |volume: usize, face: &Face| distances[face.neighbor as usize] - distances[volume];
        // The way for which the distance grows by one, if there are layers at all.
        let directions = map(self.count(), |volume| {
            let mut slope = [0.0; 3];
            let mut spread = [[0.0; 3]; 3];
            for face in &self.faces[self.faces(volume)] {
                let square = along(face.offset, face.offset);
                let change = change(volume, face);
                for i in 0..3 {
                    slope[i] += change * face.slope[i];
                    for j in 0..3 {
                        // Diagonals of flat cells hardly count.
                        spread[i][j] += face.offset[i] * face.offset[j] / (square * square);
                    }
                }
            }
            let mut parts = Metric::from_matrix(spread).eigen();
            parts.sort_by(|a, b| b.0.total_cmp(&a.0));
            let [(largest, normal), (second, _), _] = parts;
            let size = length(slope);
            if size < 0.5 || along(slope, normal).abs() < ALIGNED * size {
                return (slope, [0.0; 3]);
            }
            let share = (1.0 - FLAT * FLAT * second / largest).max(0.0);
            (slope, slope.map(|x| share * x / (size * size)))
        });
        for volume in 0..self.count() {
            for index in self.faces(volume) {
                let face = &self.faces[index];
                let change = change(volume, face);
                let ways = [volume, face.neighbor as usize].map(|side| {
                    let (slope, direction) = directions[side];
                    let excess = change - along(slope, face.offset);
                    std::array::from_fn(|i| face.offset[i] + excess * direction[i])
                });
                self.faces[index].ways = ways;
            }
        }
    }

    fn count(&self) -> usize {
        self.sizes.len()
    }

    fn faces(&self, volume: usize) -> std::ops::Range<usize> {
        self.starts[volume]..self.starts[volume + 1]
    }

    fn unknown(&self, volume: usize, place: usize) -> usize {
        self.unknowns[volume * self.fields.len() + place] as usize
    }

    /// The gradient of a component in all volumes.
    fn gradients(&self, place: usize, component: usize, values: &[f64]) -> Vec<Point> {
        let value = |volume: usize| values[self.unknown(volume, place) + component];
        map(self.count().div_ceil(PART), |part| {
            let volumes = part * PART..((part + 1) * PART).min(self.count());
            let gradient = |volume: usize| {
                let own = value(volume);
                let mut gradient = [0.0; 3];
                for face in &self.faces[self.faces(volume)] {
                    let difference = value(face.neighbor as usize) - own;
                    (0..3).for_each(|i| gradient[i] += difference * face.slope[i]);
                }
                gradient
            };
            volumes.map(gradient).collect::<Vec<_>>()
        })
        .concat()
    }
}

/// The current shape of all volumes, see [`Symbol::Moved`].
struct MovedVolumes {
    /// The sizes.
    shares: Vec<Moved>,
    faces: Vec<Moved>,
    /// Velocities of the centers.
    rates: Vec<Point>,
}

/// Where the value of a symbol comes from.
enum Input {
    Coordinate(usize),
    /// The distance from the axis, which is never zero.
    Radius,
    Normal(usize),
    Offset(usize),
    /// The place among the exchanges.
    Exchange(usize),
    /// The place among the displacements.
    Moved(usize, Slot),
    CellSize,
    Conductance,
    CellMetric(usize, usize),
    Constant(f64),
    /// The place of the field, the component, whether it is the rate, and the side.
    Value(usize, usize, bool, bool),
    /// The place among the gradients, the axis and the side.
    Slope(usize, usize, bool),
    /// The gradient along the way to the neighbor.
    Ahead(usize, bool),
}

/// The contributions of some volumes.
#[derive(Default)]
struct Results {
    inputs: Vec<Lanes>,
    registers: Vec<Lanes>,
    outputs: Vec<Lanes>,
    /// The residual and its magnitude for each test function of each volume.
    residuals: Vec<[f64; 2]>,
    /// Derivatives with respect to the values in the volume and in all neighbors.
    own: Vec<f64>,
    others: Vec<f64>,
    /// Those with respect to [`Part::Ahead`] for each face.
    ahead: Vec<f64>,
}

/// One entry of the Jacobian: test function, place and component of the trial function,
/// output of the program and factor.
struct Entry {
    test: usize,
    place: usize,
    component: usize,
    output: usize,
    factor: f64,
}

impl Problem {
    /// The volumes for balances of the fields in `tests`, which refer to those in `slots`.
    pub(crate) fn control_volumes(
        &self,
        domain: DomainId,
        tests: &[Slot],
        slots: &[Slot],
    ) -> Result<ControlVolumes, Error> {
        let error = |slot: &Slot, message: &str| {
            let name = &self.fields[slot.field.0].name;
            Err(Error::InvalidSymbol(format!("\"{name}\" {message}")))
        };
        let element = |slot: &Slot| self.fields[slot.field.0].element;
        if let Some(slot) = tests.iter().find(|slot| element(slot) != Element::Linear) {
            return error(slot, "must be linear for balances over control volumes");
        }
        let has_values = |slot: &&Slot| {
            let element = element(slot);
            matches!(
                element,
                Element::Linear | Element::Quadratic | Element::Uniform
            )
        };
        if let Some(slot) = slots.iter().find(|slot| !has_values(slot)) {
            return error(
                slot,
                "has no values at vertices, which control volumes need",
            );
        }
        let used = tests.iter().chain(slots);
        let mut fields: Vec<usize> = used.map(|slot| slot.field.0).collect();
        fields.sort_unstable();
        fields.dedup();
        Ok(ControlVolumes::new(self, domain, fields))
    }

    /// The current shape of all volumes in a mesh displaced by a field.
    fn moved_volumes(&self, volumes: &ControlVolumes, field: usize, state: &State) -> MovedVolumes {
        let corners = self.mesh.dimension() + 1;
        let cells = map(volumes.cells.len().div_ceil(PART), |part| {
            let cells = volumes.cells[part * PART..].iter().take(PART);
            let shape = |cell: &u32| {
                let cell = MovedCell::new(self, &self.fields[field], *cell as usize, state);
                let shares = std::array::from_fn(|corner| match corner < corners {
                    true => cell.share(corner),
                    false => Moved::default(),
                });
                let faces = std::array::from_fn(|edge| {
                    let [a, b] = EDGE_VERTICES[edge];
                    match a.max(b) < corners {
                        true => cell.face(edge),
                        false => Moved::default(),
                    }
                });
                (shares, faces, cell.rates)
            };
            cells
                .map(shape)
                .collect::<Vec<([Moved; 4], [Moved; 6], [Point; 4])>>()
        });
        let mut moved = MovedVolumes {
            shares: vec![Moved::default(); volumes.count()],
            faces: vec![Moved::default(); volumes.faces.len()],
            rates: vec![[0.0; 3]; volumes.count()],
        };
        let cells = cells.iter().flatten();
        for (place, (shares, faces, rates)) in cells.enumerate() {
            for corner in 0..corners {
                let volume = volumes.members[place][corner] as usize;
                moved.shares[volume].add(&shares[corner], 1.0);
                moved.rates[volume] = rates[corner];
            }
            for (edge, [a, b]) in EDGE_VERTICES.into_iter().enumerate() {
                if a.max(b) < corners {
                    let [here, there] = volumes.edge_faces[place][edge];
                    moved.faces[here as usize].add(&faces[edge], 1.0);
                    moved.faces[there as usize].add(&faces[edge], -1.0);
                }
            }
        }
        moved
    }

    /// What passes each face per area for each [`Symbol::Exchange`] of a kernel.
    ///
    /// The slopes of the test functions at both ends of an edge belong to the area between
    /// their volumes in a cell. So the sums over all faces of a volume are the terms of the
    /// equations.
    fn exchanges(&self, kernel: &Kernel, volumes: &ControlVolumes, state: &State) -> Vec<Vec<f64>> {
        if kernel.exchanges.is_empty() {
            return Vec::new();
        }
        // That at the beginning of the step on the way to a stationary solution
        let mut last = state.clone();
        if state.is_approaching {
            for (value, rate) in last.values.iter_mut().zip(&mut last.rates) {
                *value -= state.time_step * std::mem::take(rate);
            }
        }
        let corners = self.mesh.dimension() + 1;
        let through_edges = |side: &Side, flux: Point| {
            let (volume, slopes) = side.shape.volume_and_slopes();
            EDGE_VERTICES.map(|[a, b]| {
                if a.max(b) >= corners {
                    return 0.0;
                }
                let area = std::array::from_fn(|i| slopes[b][i] - slopes[a][i]);
                volume / corners as f64 * along(area, flux)
            })
        };
        let exchange = |(_, program): &(Slot, Program)| {
            let cells = self.cell_means(&last, program, &volumes.cells, through_edges);
            let mut totals = vec![0.0; volumes.faces.len()];
            for (amounts, faces) in cells.iter().zip(&volumes.edge_faces) {
                for (amount, [here, there]) in amounts.iter().zip(faces) {
                    if *amount != 0.0 {
                        totals[*here as usize] += amount;
                        totals[*there as usize] -= amount;
                    }
                }
            }
            for (total, face) in totals.iter_mut().zip(&volumes.faces) {
                *total /= face.size();
            }
            totals
        };
        kernel.exchanges.iter().map(exchange).collect()
    }

    /// Adds the balances of a kernel, like [`Problem::assemble`].
    pub(crate) fn assemble_volumes(
        &self,
        kernel: &Kernel,
        state: &State,
        rate_factors: &[f64],
        totals: &mut [[f64; 2]],
        mut matrix: Option<&mut CsrMatrix>,
    ) -> Option<Extrapolation> {
        let volumes = kernel.volumes.as_ref().expect("prepared with the kernel");
        let place_of = |slot: Slot| {
            let place = volumes.fields.iter().position(|&f| f == slot.field.0);
            place.expect("volumes have all fields of the kernel")
        };
        let mut moved: Vec<(usize, MovedVolumes)> = Vec::new();
        let mut gradients: Vec<((usize, usize, bool), Vec<Point>)> = Vec::new();
        let mut input = |slot: Slot, is_other: bool| {
            let place = place_of(slot);
            let mut gradient = || {
                let key = (place, slot.component, slot.part.is_rate());
                let known = gradients.iter().position(|(other, _)| *other == key);
                known.unwrap_or_else(|| {
                    let source = if slot.part.is_rate() {
                        &state.rates
                    } else {
                        &state.values
                    };
                    let values = volumes.gradients(place, slot.component, source);
                    gradients.push((key, values));
                    gradients.len() - 1
                })
            };
            match slot.part {
                Part::Value => Input::Value(place, slot.component, false, is_other),
                Part::Rate => Input::Value(place, slot.component, true, is_other),
                Part::Derivative(axis) | Part::DerivativeRate(axis) => {
                    Input::Slope(gradient(), axis, is_other)
                }
                Part::Ahead | Part::AheadRate => Input::Ahead(gradient(), is_other),
            }
        };
        let symbols = kernel.program.symbols().iter();
        let inputs: Vec<Input> = symbols
            .map(|symbol| match *symbol {
                Symbol::Coordinate(0) if self.coordinates == Coordinates::Axisymmetric => {
                    Input::Radius
                }
                Symbol::Coordinate(axis) => Input::Coordinate(axis),
                Symbol::Normal(axis) => Input::Normal(axis),
                Symbol::Offset(axis) => Input::Offset(axis),
                Symbol::SecondNormal(_)
                | Symbol::SurfaceSize
                | Symbol::CellBend
                | Symbol::CellAxis(..)
                | Symbol::CornerSlope(..) => {
                    unreachable!("volumes do not meet or bend")
                }
                Symbol::Boundary(_) => unreachable!("follows from the region"),
                Symbol::Exchange(slot) => {
                    let place = kernel
                        .exchanges
                        .iter()
                        .position(|(other, _)| *other == slot);
                    Input::Exchange(place.expect("compiled with the kernel"))
                }
                Symbol::Moved(slot) => {
                    let known = moved.iter().position(|(field, _)| *field == slot.field.0);
                    let place = known.unwrap_or_else(|| {
                        let parts = self.moved_volumes(volumes, slot.field.0, state);
                        moved.push((slot.field.0, parts));
                        moved.len() - 1
                    });
                    Input::Moved(place, slot)
                }
                Symbol::CellSize => Input::CellSize,
                Symbol::Conductance => Input::Conductance,
                Symbol::CellMetric(row, column) => Input::CellMetric(row, column),
                Symbol::Time => Input::Constant(state.time),
                Symbol::AngularFrequency => Input::Constant(state.angular_frequency),
                Symbol::ImaginaryUnit => unreachable!("has no value"),
                Symbol::Disturbance => Input::Constant(0.0),
                Symbol::LoadShare => Input::Constant(1.0),
                Symbol::Own(_) => Input::Constant(f64::NAN),
                Symbol::TimeStep => Input::Constant(state.time_step),
                Symbol::Approach => Input::Constant(f64::from(u8::from(state.is_approaching))),
                // All volumes belong to the same domain.
                Symbol::Domain(index) | Symbol::NeighborDomain(index) => {
                    Input::Constant(f64::from(u8::from(
                        (kernel.region.volumes_of())
                            .is_some_and(|domain| self.is_in(domain, index)),
                    )))
                }
                Symbol::Field(slot) => input(slot, false),
                Symbol::Neighbor(slot) => input(slot, true),
            })
            .collect();
        let mut entries: [Vec<Entry>; 2] = [Vec::new(), Vec::new()];
        if matrix.is_some() {
            for (index, &(test, trial)) in kernel.jacobian.iter().enumerate() {
                let is_rate = trial.slot.part.is_rate();
                entries[usize::from(trial.neighbor)].push(Entry {
                    test,
                    place: place_of(trial.slot),
                    component: trial.slot.component,
                    output: kernel.tests.len() + index,
                    factor: if is_rate {
                        rate_factors[trial.slot.field.0]
                    } else {
                        1.0
                    },
                });
            }
        }
        let tests: Vec<(usize, usize)> = kernel
            .tests
            .iter()
            .map(|&test| (place_of(test), test.component))
            .collect();
        let plan = Balance {
            kernel,
            volumes,
            state,
            inputs,
            gradients: gradients.into_iter().map(|(_, values)| values).collect(),
            exchanges: self.exchanges(kernel, volumes, state),
            moved: moved.into_iter().map(|(_, parts)| parts).collect(),
            entries,
            tests,
        };

        let count = volumes.count();
        let threads = thread_count();
        let batch = 4 * threads;
        let mut extrapolation = (matrix.is_some() && !kernel.ahead.is_empty()).then(|| {
            let trials = kernel.ahead.iter().map(|&(test, trial)| {
                let place = place_of(trial.slot);
                let is_rate = trial.slot.part.is_rate();
                Trial {
                    test,
                    field: (place, trial.slot.component),
                    is_other: trial.neighbor,
                    factor: if is_rate {
                        rate_factors[trial.slot.field.0]
                    } else {
                        1.0
                    },
                }
            });
            Extrapolation {
                volumes: volumes.clone(),
                tests: plan.tests.clone(),
                trials: trials.collect(),
                values: Vec::with_capacity(volumes.faces.len() * kernel.ahead.len()),
            }
        });
        let mut parts: Vec<Results> = Vec::new();
        parts.resize_with(batch.min(count.div_ceil(PART)), Results::default);
        for first in (0..count).step_by(batch * PART) {
            let range = |index: usize| {
                let start = (first + index * PART).min(count);
                start..(start + PART).min(count)
            };
            for_each_chunk(&mut parts, 1, |index, part| {
                plan.evaluate(range(index), &mut part[0]);
            });
            let rows = totals.len().div_ceil(batch).max(1);
            for_each_chunk(totals, rows, |index, totals| {
                for (part, results) in parts.iter().enumerate() {
                    plan.add_residual(range(part), results, index * rows, totals);
                }
            });
            if let Some(matrix) = matrix.as_deref_mut() {
                let mut blocks = matrix.row_blocks(batch);
                for_each_chunk(&mut blocks, 1, |_, block| {
                    for (part, results) in parts.iter().enumerate() {
                        plan.add_matrix(range(part), results, &mut block[0]);
                    }
                });
            }
            if let Some(extrapolation) = &mut extrapolation {
                for (index, results) in parts.iter().enumerate() {
                    if !range(index).is_empty() {
                        extrapolation.values.extend_from_slice(&results.ahead);
                    }
                }
            }
        }
        extrapolation.and_then(Extrapolation::condensed)
    }
}

/// The part of a Jacobian that belongs to [`Part::Ahead`].
///
/// It couples volumes that are not neighbors. A matrix with these entries is several times
/// larger.
pub(crate) struct Extrapolation {
    volumes: Arc<ControlVolumes>,
    /// Place of the field and component.
    tests: Vec<(usize, usize)>,
    trials: Vec<Trial>,
    /// For each face and trial function.
    values: Vec<f64>,
}

#[derive(Clone, Copy)]
struct Trial {
    test: usize,
    /// Place and component of the field.
    field: (usize, usize),
    is_other: bool,
    /// How much the quantity changes with the value of the field.
    factor: f64,
}

impl Extrapolation {
    /// Adds up the derivatives with respect to values and rates of the same quantity.
    ///
    /// At the beginning of a step, they often add up to nothing. The result is empty if all
    /// of them do.
    fn condensed(self) -> Option<Self> {
        const ROUNDED: f64 = 1e-10;
        let key = |trial: &Trial| (trial.test, trial.field, trial.is_other);
        let mut trials = self.trials.clone();
        trials.sort_unstable_by_key(key);
        trials.dedup_by_key(|trial| key(trial));
        trials.iter_mut().for_each(|trial| trial.factor = 1.0);
        let place_of = |trial| trials.iter().position(|other| key(other) == key(trial));
        let places: Vec<usize> = self.trials.iter().filter_map(place_of).collect();
        let mut is_needed = vec![false; trials.len()];
        let mut sums = vec![[0.0; 2]; trials.len()];
        let mut values = Vec::with_capacity(self.volumes.faces.len() * trials.len());
        for face in self.values.chunks_exact(self.trials.len()) {
            sums.fill([0.0; 2]);
            for ((trial, &place), value) in self.trials.iter().zip(&places).zip(face) {
                let value = trial.factor * value;
                sums[place][0] += value;
                sums[place][1] += value.abs();
            }
            for (is_needed, [sum, size]) in is_needed.iter_mut().zip(&sums) {
                *is_needed |= sum.abs() > ROUNDED * size;
            }
            values.extend(sums.iter().map(|sum| sum[0]));
        }
        if !is_needed.contains(&true) {
            return None;
        }
        if is_needed.contains(&false) {
            let mut needed = is_needed.iter().cycle();
            values.retain(|_| *needed.next().expect("there are trial functions"));
            let mut needed = is_needed.iter();
            trials.retain(|_| *needed.next().expect("one for each trial function"));
        }
        Some(Extrapolation {
            trials,
            values,
            ..self
        })
    }
}

impl Remote for Extrapolation {
    fn add_entries(&self, rows: &mut [Vec<(u32, f64)>]) {
        let volumes = &self.volumes;
        for volume in 0..volumes.count() {
            for index in volumes.faces(volume) {
                let face = &volumes.faces[index];
                let values = &self.values[index * self.trials.len()..][..self.trials.len()];
                for (trial, value) in self.trials.iter().zip(values) {
                    let value = trial.factor * value;
                    if value == 0.0 {
                        continue;
                    }
                    let side = match trial.is_other {
                        true => face.neighbor as usize,
                        false => volume,
                    };
                    let (field, component) = self.tests[trial.test];
                    let row = &mut rows[volumes.unknown(volume, field) + component];
                    let (field, component) = trial.field;
                    let column = |volume| (volumes.unknown(volume, field) + component) as u32;
                    let way = face.ways[usize::from(trial.is_other)];
                    let mut own = 0.0;
                    for next in &volumes.faces[volumes.faces(side)] {
                        let entry = value * along(next.slope, way);
                        row.push((column(next.neighbor as usize), entry));
                        own -= entry;
                    }
                    row.push((column(side), own));
                }
            }
        }
    }

    fn add_product(&self, x: &[f64], y: &mut [f64]) {
        let volumes = &self.volumes;
        let mut fields: Vec<(usize, usize)> = Vec::new();
        // The gradients and sides along which the values are extrapolated.
        let mut slopes: Vec<(usize, bool)> = Vec::new();
        let place_of = |trial: &Trial| {
            let gradient = place_in(&mut fields, trial.field);
            place_in(&mut slopes, (gradient, trial.is_other))
        };
        let places: Vec<usize> = self.trials.iter().map(place_of).collect();
        let gradients: Vec<Vec<Point>> = fields
            .iter()
            .map(|&(place, component)| volumes.gradients(place, component, x))
            .collect();
        let tests = self.tests.len();
        let count = volumes.count();
        let parts = map(count.div_ceil(PART), |part| {
            let range = part * PART..((part + 1) * PART).min(count);
            let mut sums = vec![0.0; range.len() * tests];
            let mut ahead = vec![0.0; slopes.len()];
            for (volume, sums) in range.zip(sums.chunks_exact_mut(tests)) {
                for index in volumes.faces(volume) {
                    let other = volumes.faces[index].neighbor as usize;
                    let ways = volumes.faces[index].ways;
                    for (ahead, &(gradient, is_other)) in ahead.iter_mut().zip(&slopes) {
                        let side = if is_other { other } else { volume };
                        *ahead = along(gradients[gradient][side], ways[usize::from(is_other)]);
                    }
                    let values = &self.values[index * places.len()..][..places.len()];
                    for ((trial, &place), value) in self.trials.iter().zip(&places).zip(values) {
                        sums[trial.test] += trial.factor * value * ahead[place];
                    }
                }
            }
            sums
        });
        for (part, sums) in parts.iter().enumerate() {
            for (place, sums) in sums.chunks_exact(tests).enumerate() {
                for (&(field, component), sum) in self.tests.iter().zip(sums) {
                    y[volumes.unknown(part * PART + place, field) + component] += sum;
                }
            }
        }
    }
}

/// A kernel with everything that is the same for all volumes.
struct Balance<'a> {
    kernel: &'a Kernel,
    volumes: &'a ControlVolumes,
    state: &'a State,
    inputs: Vec<Input>,
    gradients: Vec<Vec<Point>>,
    /// What passes each face per area, for each [`Symbol::Exchange`].
    exchanges: Vec<Vec<f64>>,
    /// The current shape for each displacement.
    moved: Vec<MovedVolumes>,
    /// For the values in the volume and in its neighbor.
    entries: [Vec<Entry>; 2],
    /// Place of the field and component.
    tests: Vec<(usize, usize)>,
}

impl Balance<'_> {
    fn evaluate(&self, range: std::ops::Range<usize>, part: &mut Results) {
        let volumes = self.volumes;
        let has_faces = matches!(self.kernel.region, Region::VolumeFaces(_));
        let symbols = self.inputs.len();
        let faces = volumes.starts[range.start]..volumes.starts[range.end];
        let count = if has_faces { faces.len() } else { range.len() };
        part.inputs.clear();
        part.inputs
            .resize(count.div_ceil(LANES) * symbols, [0.0; LANES]);
        let mut point = 0;
        for volume in range.clone() {
            let own = if has_faces {
                volumes.faces(volume)
            } else {
                0..1
            };
            for index in own {
                let face = has_faces.then(|| &volumes.faces[index]);
                let lanes = &mut part.inputs[point / LANES * symbols..][..symbols];
                self.gather((volume, index), face, lanes, point % LANES);
                point += 1;
            }
        }
        // Unused lanes repeat the last point, because zeros could divide by zero.
        let rest = count % LANES;
        if rest > 0 {
            let start = part.inputs.len() - symbols;
            for lanes in &mut part.inputs[start..] {
                let last = lanes[rest - 1];
                lanes[rest..].fill(last);
            }
        }
        let outputs = self.kernel.output_count();
        part.outputs
            .resize(count.div_ceil(LANES) * outputs, [0.0; LANES]);
        for block in 0..count.div_ceil(LANES) {
            self.kernel.program.evaluate_lanes(
                &part.inputs[block * symbols..][..symbols],
                &mut part.registers,
                &mut part.outputs[block * outputs..][..outputs],
            );
        }

        let tests = self.tests.len();
        let [own_entries, other_entries] = &self.entries;
        part.residuals.clear();
        part.residuals.resize(range.len() * tests, [0.0; 2]);
        part.own.clear();
        part.own.resize(range.len() * own_entries.len(), 0.0);
        part.others.clear();
        part.ahead.clear();
        let first_ahead = tests + self.kernel.jacobian.len();
        let has_ahead = !own_entries.is_empty() || !other_entries.is_empty();
        let mut point = 0;
        for (place, volume) in range.enumerate() {
            let own = if has_faces {
                volumes.faces(volume)
            } else {
                0..1
            };
            let residuals = &mut part.residuals[place * tests..][..tests];
            let sums = &mut part.own[place * own_entries.len()..][..own_entries.len()];
            for index in own {
                let weight = if has_faces {
                    volumes.faces[index].size()
                } else {
                    volumes.sizes[volume]
                };
                let values = &part.outputs[point / LANES * outputs..][..outputs];
                let lane = point % LANES;
                for (residual, value) in residuals.iter_mut().zip(values) {
                    let value = weight * value[lane];
                    residual[0] += value;
                    residual[1] += value.abs();
                }
                for (sum, entry) in sums.iter_mut().zip(own_entries) {
                    *sum += weight * entry.factor * values[entry.output][lane];
                }
                let entries = other_entries.iter();
                part.others.extend(
                    entries.map(|entry| weight * entry.factor * values[entry.output][lane]),
                );
                if has_ahead {
                    let derivatives = values[first_ahead..].iter();
                    part.ahead
                        .extend(derivatives.map(|value| weight * value[lane]));
                }
                point += 1;
            }
        }
    }

    /// `index` is that of the face if there is one.
    fn gather(
        &self,
        (volume, index): (usize, usize),
        face: Option<&Face>,
        lanes: &mut [Lanes],
        lane: usize,
    ) {
        let volumes = self.volumes;
        let other = face.map_or(volume, |face| face.neighbor as usize);
        let area = face.map_or(1.0, Face::size);
        let center = volumes.centers[volume];
        let offset = face.map_or([0.0; 3], |face| face.offset);
        vectorized(|| {
            for (input, lanes) in self.inputs.iter().zip(lanes) {
                let side = |is_other: bool| if is_other { other } else { volume };
                lanes[lane] = match *input {
                    Input::Coordinate(axis) => center[axis] + offset[axis] / 2.0,
                    Input::Radius => {
                        // Quantities on the axis are those very close to it.
                        const LEAST: f64 = 1e-6;
                        let least = LEAST * volumes.sizes[volume].powf(1.0 / 3.0);
                        (center[0] + offset[0] / 2.0).max(least)
                    }
                    Input::Normal(axis) => face.map_or(f64::NAN, |face| face.area[axis] / area),
                    Input::Offset(axis) => offset[axis],
                    Input::Exchange(place) => self.exchanges[place][index],
                    Input::Moved(place, slot) if face.is_some() => {
                        let moved = &self.moved[place];
                        let rates = [volume, other].map(|volume| moved.rates[volume]);
                        on_face(slot, &moved.faces[index], rates, area)
                    }
                    Input::Moved(place, slot) => {
                        let share = &self.moved[place].shares[volume];
                        let amount = match slot.part.is_rate() {
                            true => share.growth,
                            false => share.amount,
                        };
                        amount / volumes.sizes[volume]
                    }
                    Input::Conductance => face.map_or(0.0, |face| face.conductance / face.size()),
                    Input::CellSize if face.is_some() => length(offset),
                    Input::CellSize => volumes.sizes[volume].powf(1.0 / 3.0),
                    Input::CellMetric(row, column) => {
                        let metric = |volume: usize| volumes.metrics[volume][row][column];
                        (metric(volume) + metric(other)) / 2.0
                    }
                    Input::Constant(value) => value,
                    Input::Value(place, component, is_rate, is_other) => {
                        let source = if is_rate {
                            &self.state.rates
                        } else {
                            &self.state.values
                        };
                        source[volumes.unknown(side(is_other), place) + component]
                    }
                    Input::Ahead(index, is_other) => {
                        let way = face.map_or([0.0; 3], |face| face.ways[usize::from(is_other)]);
                        along(self.gradients[index][side(is_other)], way)
                    }
                    Input::Slope(index, axis, is_other) => {
                        self.gradients[index][side(is_other)][axis]
                    }
                };
            }
        });
    }

    /// Adds what belongs to rows beginning with `first`.
    fn add_residual(
        &self,
        range: std::ops::Range<usize>,
        part: &Results,
        first: usize,
        totals: &mut [[f64; 2]],
    ) {
        for (volume, residuals) in range.zip(part.residuals.chunks_exact(self.tests.len())) {
            for (&(place, component), value) in self.tests.iter().zip(residuals) {
                let row = self.volumes.unknown(volume, place) + component;
                if let Some(total) = totals.get_mut(row.wrapping_sub(first)) {
                    total[0] += value[0];
                    total[1] += value[1];
                }
            }
        }
    }

    fn add_matrix(
        &self,
        range: std::ops::Range<usize>,
        part: &Results,
        target: &mut weakform_linalg::RowBlock,
    ) {
        let volumes = self.volumes;
        let rows = target.rows();
        let first_face = volumes.starts[range.start];
        let mut add = |volume: usize, other: usize, entries: &[Entry], values: &[f64]| {
            // Entries for the same unknowns of the other volume have the same column.
            let mut last = None;
            for (entry, value) in entries.iter().zip(values) {
                let (place, component) = self.tests[entry.test];
                let row = volumes.unknown(volume, place) + component;
                if !rows.contains(&row) {
                    continue;
                }
                let (columns, target) = target.row_mut(row);
                let column = volumes.unknown(other, entry.place);
                let start = match last {
                    Some((known, start)) if known == (row, column) => start,
                    _ => columns
                        .binary_search(&(column as u32))
                        .expect("the pattern contains all couplings"),
                };
                last = Some(((row, column), start));
                target[start + entry.component] += value;
            }
        };
        let [own_entries, other_entries] = &self.entries;
        for (place, volume) in range.enumerate() {
            let touches = |&(place, component): &(usize, usize)| {
                rows.contains(&(volumes.unknown(volume, place) + component))
            };
            if !self.tests.iter().any(touches) {
                continue;
            }
            let count = own_entries.len();
            add(volume, volume, own_entries, &part.own[place * count..]);
            if other_entries.is_empty() {
                continue;
            }
            for face in volumes.faces(volume) {
                let other = volumes.faces[face].neighbor as usize;
                let values = &part.others[(face - first_face) * other_entries.len()..];
                add(volume, other, other_entries, values);
            }
        }
    }
}

/// The place of an entry in a list, to which it is added if it is new.
fn place_in<T: PartialEq>(list: &mut Vec<T>, entry: T) -> usize {
    let known = list.iter().position(|other| *other == entry);
    known.unwrap_or_else(|| {
        list.push(entry);
        list.len() - 1
    })
}

fn along(a: Point, b: Point) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn length(vector: Point) -> f64 {
    vector.iter().map(|x| x * x).sum::<f64>().sqrt()
}
