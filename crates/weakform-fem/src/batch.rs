//! Fast assembly of residuals and Jacobians for many cells at once.
//!
//! Products of basis functions are computed once for the reference cell where possible.

use std::collections::HashMap;
use std::sync::{Arc, PoisonError};

use weakform_kernels::{for_each_chunk, map, thread_count, vectorized};
use weakform_linalg::{CsrMatrix, RowBlock};
use weakform_mesh::facet_vertices;
use weakform_symbolic::{LANES, Lanes, Part, Program, Slot, Symbol};

use crate::assembly::{
    Kernel, Layout, LocalMap, Location, Piece, Remote, Residual, Rules, Side, uses_neighbors,
};
use crate::basis::{Element, MAX_FUNCTIONS, MAX_NODES};
use crate::moved::{MovedCell, on_face};
use crate::volume::{CellBuffers, CellPlan};
use crate::{Problem, Region, State};

/// Number of tasks that are processed at the same time. It does not depend on the number of
/// threads, and so neither does the result.
const SEGMENTS: usize = 64;
/// Fewer pieces than this are processed by a single thread.
const PARALLEL_PIECES: usize = 64;
/// Number of pieces whose quadrature points are evaluated together.
pub(crate) const GROUP: usize = LANES;
/// Largest number of values that are collected before they are added up.
const BATCH_VALUES: usize = 1 << 20;

/// Values of all basis functions of an element at a point. The length lets the
/// compiler use vector instructions without a remainder.
type Values = [f64; MAX_FUNCTIONS];

/// Values or derivatives of basis functions, which several fields may share.
#[derive(Clone, Copy, PartialEq, Eq)]
pub(crate) struct Basis {
    pub neighbor: bool,
    pub element: Element,
    /// The axis of the derivative, if any.
    pub axis: Option<usize>,
    /// Only for elements on edges.
    pub component: usize,
}

/// Unknowns of one component of a field within those of a cell.
#[derive(Clone, Copy, PartialEq, Eq)]
pub(crate) struct Unknowns {
    pub first: usize,
    pub stride: usize,
    pub count: usize,
}

/// Where the value of a symbol comes from.
pub(crate) enum Input {
    Coordinate(usize),
    Normal(usize),
    Offset(usize),
    SecondNormal(usize),
    CellSize,
    SurfaceSize,
    CellBend,
    CellAxis(usize, usize),
    CornerSlope(usize, usize),
    CellMetric(usize, usize),
    /// Whether the cell, or the one on the other side, belongs to a domain.
    Domain(usize, bool),
    /// What became of a part of a facet when the mesh moved.
    Moved(Slot),
    /// The same everywhere.
    Constant(f64),
    Field {
        basis: usize,
        unknowns: Unknowns,
        is_rate: bool,
        neighbor: bool,
    },
}

/// A coefficient multiplied with a trial function.
pub(crate) struct TrialPart {
    pub output: usize,
    pub basis: usize,
    pub factor: f64,
}

/// Couples one component of a field to another one.
pub(crate) struct Block {
    pub row_component: usize,
    pub column_component: usize,
    /// Position of the values within those of a piece.
    pub offset: usize,
    /// The basis of the test function with everything it is multiplied with.
    pub parts: Vec<(usize, Vec<TrialPart>)>,
}

/// All blocks between two fields.
pub(crate) struct Coupling {
    pub neighbor: bool,
    /// Whether each component of a node has columns of its own.
    pub is_sparse: bool,
    pub rows: Unknowns,
    pub columns: Unknowns,
    pub blocks: Vec<Block>,
}

/// Everything that is the same for all points at which a program is evaluated.
pub(crate) struct Points<'a> {
    pub program: &'a Program,
    pub output_count: usize,
    pub rules: &'a Rules,
    pub layout: Layout,
    pub state: &'a State,
    pub is_boundary: bool,
    pub bases: Vec<Basis>,
    pub inputs: Vec<Input>,
}

/// A kernel with everything that is the same for all pieces.
pub(crate) struct Plan<'a> {
    pub kernel: &'a Kernel,
    pub points: Points<'a>,
    /// Unknowns and basis of each test function.
    pub tests: Vec<(Unknowns, usize)>,
    pub couplings: Vec<Coupling>,
    /// The first unknowns of nodes that stand for all places where a field does not exist.
    pub voids: Vec<usize>,
    /// Number of matrix entries of a piece.
    pub entries: usize,
}

/// Buffers and results of one thread, reused between batches.
#[derive(Default)]
pub(crate) struct Worker {
    pub inputs: Vec<Lanes>,
    pub registers: Vec<Lanes>,
    pub outputs: Vec<Lanes>,
    pub bases: Vec<Values>,
    pub weights: Vec<f64>,
    /// The circumference at each point for axial symmetry, otherwise one.
    pub circumferences: Vec<f64>,
    pub sides: Vec<(Side, Option<Side>)>,
    /// Unknowns of each piece and of its neighbor.
    pub rows: Vec<u32>,
    pub neighbor_rows: Vec<u32>,
    /// Residual and its magnitude for the unknowns of each piece.
    pub residuals: Vec<[f64; 2]>,
    pub matrix: Vec<f64>,
    pub cells: CellBuffers,
    /// Whether there are results for each block of rows.
    pub blocks: Vec<bool>,
}

/// Length of rows of local matrices, which are extended to suit vector instructions.
pub(crate) const fn padded(count: usize) -> usize {
    count.next_multiple_of(4)
}

impl Problem {
    fn unknowns(&self, layout: &Layout, field: usize, component: usize) -> Unknowns {
        let data = &self.fields[field];
        let component = if data.element.is_edge() { 0 } else { component };
        Unknowns {
            first: layout.offsets[field] + component,
            stride: data.stride,
            count: data.element.local_count(self.mesh.dimension()),
        }
    }

    /// Prepares the evaluation of a program with a number of results.
    pub(crate) fn points<'a>(
        &self,
        (program, output_count): (&'a Program, usize),
        rules: &'a Rules,
        state: &'a State,
        is_boundary: bool,
    ) -> Points<'a> {
        let layout = self.layout();
        let mut bases: Vec<Basis> = Vec::new();
        let mut field = |slot: Slot, neighbor: bool| Input::Field {
            basis: self.basis_of(&mut bases, slot, neighbor),
            unknowns: self.unknowns(&layout, slot.field.0, slot.component),
            is_rate: slot.part.is_rate(),
            neighbor,
        };
        let symbols = program.symbols().iter();
        let inputs = symbols.map(|symbol| match *symbol {
            Symbol::Coordinate(axis) => Input::Coordinate(axis),
            Symbol::Normal(axis) => Input::Normal(axis),
            Symbol::Offset(axis) => Input::Offset(axis),
            Symbol::SecondNormal(axis) => Input::SecondNormal(axis),
            Symbol::Boundary(_) => unreachable!("follows from the region"),
            Symbol::CellSize => Input::CellSize,
            Symbol::SurfaceSize => Input::SurfaceSize,
            Symbol::Conductance => unreachable!("only exists between volumes"),
            Symbol::CellBend => Input::CellBend,
            Symbol::CellAxis(index, axis) => Input::CellAxis(index, axis),
            Symbol::CornerSlope(axis, other) => Input::CornerSlope(axis, other),
            Symbol::CellMetric(row, column) => Input::CellMetric(row, column),
            Symbol::Time => Input::Constant(state.time),
            Symbol::AngularFrequency => Input::Constant(state.angular_frequency),
            Symbol::ImaginaryUnit => unreachable!("has no value"),
            Symbol::Disturbance => Input::Constant(0.0),
            Symbol::LoadShare => Input::Constant(1.0),
            Symbol::Own(_) => Input::Constant(f64::NAN),
            Symbol::TimeStep => Input::Constant(state.time_step),
            Symbol::Approach => Input::Constant(f64::from(u8::from(state.is_approaching))),
            Symbol::Domain(index) => Input::Domain(index, false),
            Symbol::NeighborDomain(index) => Input::Domain(index, true),
            Symbol::Field(slot) => field(slot, false),
            Symbol::Neighbor(slot) => field(slot, true),
            Symbol::Exchange(_) => unreachable!("only control volumes have faces"),
            Symbol::Moved(slot) => Input::Moved(slot),
        });
        let inputs = inputs.collect();
        Points {
            program,
            output_count,
            rules,
            layout,
            state,
            is_boundary,
            bases,
            inputs,
        }
    }

    /// The index of the basis of a slot, which is added if it is new.
    fn basis_of(&self, bases: &mut Vec<Basis>, slot: Slot, neighbor: bool) -> usize {
        let element = self.fields[slot.field.0].element;
        let basis = Basis {
            neighbor,
            element,
            axis: match slot.part {
                Part::Value | Part::Rate => None,
                Part::Derivative(axis) | Part::DerivativeRate(axis) => Some(axis),
                Part::Ahead | Part::AheadRate => unreachable!("only between control volumes"),
            },
            component: if element.is_edge() { slot.component } else { 0 },
        };
        let known = bases.iter().position(|&other| other == basis);
        known.unwrap_or_else(|| {
            bases.push(basis);
            bases.len() - 1
        })
    }

    fn plan<'a>(
        &self,
        kernel: &'a Kernel,
        state: &'a State,
        rate_factors: &[f64],
        with_matrix: bool,
    ) -> Plan<'a> {
        let rules = kernel.rules(self);
        let is_boundary = kernel.region.is_on_boundary();
        let program = (&kernel.program, kernel.output_count());
        let mut points = self.points(program, rules, state, is_boundary);
        let Points { layout, bases, .. } = &mut points;
        let layout = &*layout;
        let mut basis_of = |slot: Slot, neighbor: bool| self.basis_of(bases, slot, neighbor);
        let tests: Vec<(Unknowns, usize)> = kernel
            .tests
            .iter()
            .map(|&test| {
                let unknowns = self.unknowns(layout, test.field.0, test.component);
                (unknowns, basis_of(test, false))
            })
            .collect();
        let mut couplings: Vec<Coupling> = Vec::new();
        let mut entries = 0;
        let jacobian = if with_matrix {
            &kernel.jacobian[..]
        } else {
            &[]
        };
        for (index, &(test, trial)) in jacobian.iter().enumerate() {
            let test_slot = kernel.tests[test];
            let rows = self.unknowns(layout, test_slot.field.0, 0);
            let columns = self.unknowns(layout, trial.slot.field.0, 0);
            let is_same =
                |c: &Coupling| (c.neighbor, c.rows, c.columns) == (trial.neighbor, rows, columns);
            let place = couplings.iter().position(is_same).unwrap_or_else(|| {
                couplings.push(Coupling {
                    neighbor: trial.neighbor,
                    is_sparse: self.fields[test_slot.field.0].is_swept,
                    rows,
                    columns,
                    blocks: Vec::new(),
                });
                couplings.len() - 1
            });
            let blocks = &mut couplings[place].blocks;
            let components = [test_slot, trial.slot].map(|slot| {
                let is_edge = self.fields[slot.field.0].element.is_edge();
                if is_edge { 0 } else { slot.component }
            });
            let is_same = |b: &Block| [b.row_component, b.column_component] == components;
            let place = blocks.iter().position(is_same).unwrap_or_else(|| {
                blocks.push(Block {
                    row_component: components[0],
                    column_component: components[1],
                    offset: entries,
                    parts: Vec::new(),
                });
                entries += rows.count * padded(columns.count);
                blocks.len() - 1
            });
            let parts = &mut blocks[place].parts;
            let test_basis = tests[test].1;
            let place = parts
                .iter()
                .position(|part| part.0 == test_basis)
                .unwrap_or_else(|| {
                    parts.push((test_basis, Vec::new()));
                    parts.len() - 1
                });
            parts[place].1.push(TrialPart {
                output: kernel.tests.len() + index,
                basis: basis_of(trial.slot, trial.neighbor),
                factor: if trial.slot.part.is_rate() {
                    rate_factors[trial.slot.field.0]
                } else {
                    1.0
                },
            });
        }
        Plan {
            kernel,
            points,
            tests,
            couplings,
            voids: self.voids(),
            entries,
        }
    }

    /// Assembles the residual and, if a matrix is given, adds the Jacobian to it.
    ///
    /// `rate_factors` are the derivatives of the time derivatives of each field
    /// with respect to its values, which depend on the time step.
    pub(crate) fn assemble(
        &self,
        kernels: &[Kernel],
        state: &State,
        rate_factors: &[f64],
        mut matrix: Option<&mut CsrMatrix>,
    ) -> Residual {
        let size = self.dof_count();
        // The values with their magnitudes.
        let mut totals = vec![[0.0; 2]; size];
        let mut remote: Vec<Box<dyn Remote>> = Vec::new();
        // Buffers from last time need no new memory.
        let shared = kernels.first().map(|kernel| kernel.workers.clone());
        let mut workers = shared.as_ref().map_or_else(Vec::new, |workers| {
            std::mem::take(&mut *workers.lock().unwrap_or_else(PoisonError::into_inner))
        });
        // Where bodies meet, which is the same for the terms on both sides.
        let mut meetings: HashMap<usize, Arc<Vec<Piece>>> = HashMap::new();
        let mut seen: Vec<(&Kernel, Arc<Vec<Piece>>)> = Vec::new();
        for kernel in kernels {
            if kernel.volumes.is_some() {
                let matrix = matrix.as_deref_mut();
                let extrapolation =
                    self.assemble_volumes(kernel, state, rate_factors, &mut totals, matrix);
                if let Some(extrapolation) = extrapolation {
                    remote.push(Box::new(extrapolation));
                }
                continue;
            }
            if let Region::Meeting(index, side) | Region::Overlap(index, side) = kernel.region {
                let rules = kernel.rules(self);
                let own = meetings
                    .entry(index)
                    .or_insert_with(|| self.meeting_pieces(index, state, rules));
                seen.push(match side {
                    0 => (kernel, own.clone()),
                    _ => {
                        let others = own.iter().map(Piece::seen_from_neighbor);
                        (kernel, Arc::new(others.collect()))
                    }
                });
            }
        }
        let mut seen = seen.iter();
        let mut parts: Vec<(&Kernel, &[Piece])> = Vec::new();
        for kernel in kernels.iter().filter(|kernel| kernel.volumes.is_none()) {
            let pieces = match kernel.region {
                Region::Meeting(..) | Region::Overlap(..) => {
                    &seen.next().expect("found above").1[..]
                }
                region => kernel.pieces.get_or_init(|| {
                    let has_neighbors = uses_neighbors(&kernel.program);
                    self.pieces(region, has_neighbors, None)
                }),
            };
            parts.push((kernel, pieces));
        }
        let with_matrix = matrix.is_some();
        let plans = map(parts.len(), |index| {
            let plan = self.plan(parts[index].0, state, rate_factors, with_matrix);
            let cells = CellPlan::new(&plan, self.mesh.dimension());
            (plan, cells)
        });
        // Many kernels have few pieces, so that threads work on several of them at a time.
        let mut tasks: Vec<(usize, &[Piece])> = Vec::new();
        for (index, (_, pieces)) in parts.iter().enumerate() {
            let plan = &plans[index].0;
            let part = BATCH_VALUES / SEGMENTS / (plan.entries + 2 * plan.points.layout.size);
            let part = part.clamp(1, 32) * GROUP;
            // Threads work on distant parts of the mesh at the same time, so that their
            // results also belong to distant rows and can be added in parallel.
            let segment = pieces.len().div_ceil(SEGMENTS).next_multiple_of(GROUP);
            for start in (0..segment).step_by(part) {
                let length = part.min(segment - start);
                let segments = pieces.chunks(segment);
                let own = segments.filter_map(|pieces| pieces.get(start..));
                let own = own.map(|pieces| &pieces[..length.min(pieces.len())]);
                tasks.extend(own.filter(|own| !own.is_empty()).map(|own| (index, own)));
            }
        }
        let count: usize = parts.iter().map(|(_, pieces)| pieces.len()).sum();
        let is_parallel = count >= PARALLEL_PIECES;
        let blocks = if is_parallel { 4 * thread_count() } else { 1 };
        let rows = size.div_ceil(blocks).max(1);
        let round = if is_parallel { SEGMENTS } else { 1 };
        workers.resize_with(round.max(workers.len()), Worker::default);
        for tasks in tasks.chunks(round) {
            for_each_chunk(&mut workers[..tasks.len()], 1, |index, worker| {
                let (kernel, pieces) = tasks[index];
                let (plan, cells) = &plans[kernel];
                worker[0].process(self, (plan, cells.as_ref()), pieces);
                worker[0].find_blocks(rows, blocks);
            });
            let results = || {
                let plans = tasks.iter().map(|&(kernel, _)| &plans[kernel].0);
                workers.iter().zip(plans)
            };
            for_each_chunk(&mut totals, rows, |index, totals| {
                for (worker, plan) in results().filter(|(worker, _)| worker.blocks[index]) {
                    worker.add_residual(plan, index * rows, totals);
                }
            });
            let has_entries = || results().any(|(_, plan)| plan.entries > 0);
            if let Some(matrix) = matrix.as_deref_mut().filter(|_| has_entries()) {
                let mut blocks = matrix.row_blocks(blocks);
                for_each_chunk(&mut blocks, 1, |index, block| {
                    let own = results().filter(|(worker, _)| worker.blocks[index]);
                    for (worker, plan) in own.filter(|(_, plan)| plan.entries > 0) {
                        worker.add_matrix(plan, &mut block[0]);
                    }
                });
            }
        }
        if let Some(shared) = shared {
            *shared.lock().unwrap_or_else(PoisonError::into_inner) = workers;
        }
        let mut residual = Residual {
            values: totals.iter().map(|total| total[0]).collect(),
            magnitudes: totals.iter().map(|total| total[1]).collect(),
            remote,
        };
        self.add_exteriors(state, &mut residual, matrix.as_deref_mut());
        self.add_distant_sources(state, &mut residual, matrix);
        residual
    }
}

impl Worker {
    /// Computes the contributions of some pieces and stores them.
    fn process(
        &mut self,
        problem: &Problem,
        (plan, cells): (&Plan, Option<&CellPlan>),
        pieces: &[Piece],
    ) {
        self.rows.clear();
        self.neighbor_rows.clear();
        self.residuals.clear();
        self.residuals
            .resize(pieces.len() * plan.points.layout.size, [0.0; 2]);
        self.matrix.clear();
        self.matrix.resize(pieces.len() * plan.entries, 0.0);
        for (index, group) in pieces.chunks(GROUP).enumerate() {
            match cells {
                Some(cells) => self.process_cells(problem, (plan, cells), group, index * GROUP),
                None => self.process_group(problem, plan, group, index * GROUP),
            }
        }
    }

    /// Evaluates a program at all points of some pieces, at most [`GROUP`]. Returns the number
    /// of points up to the end of each piece.
    fn evaluate(&mut self, problem: &Problem, points: &Points, group: &[Piece]) -> [usize; GROUP] {
        let symbols = points.inputs.len();
        self.weights.clear();
        self.circumferences.clear();
        self.bases.clear();
        self.inputs.clear();
        self.sides.clear();
        let is_metric = |input: &Input| matches!(input, Input::CellMetric(..));
        let has_metric = points.inputs.iter().any(is_metric);
        let has_moved = points
            .inputs
            .iter()
            .any(|input| matches!(input, Input::Moved(_)));
        let mut ends = [0; GROUP];
        for (piece, end) in group.iter().zip(&mut ends) {
            let sides = (
                problem.side(piece.cell),
                piece.neighbor.map(|cell| problem.side(cell)),
            );
            let gather = |side: &Side, source: &[f64]| -> Vec<f64> {
                side.dofs.iter().map(|&dof| source[dof]).collect()
            };
            let state = points.state;
            let own = [&state.values, &state.rates].map(|source| gather(&sides.0, source));
            let other = sides.1.as_ref();
            let other =
                other.map(|side| [&state.values, &state.rates].map(|source| gather(side, source)));
            let shapes = (&sides.0.shape, sides.1.as_ref().map(|side| &side.shape));
            let metric = if has_metric {
                shapes.0.metric()
            } else {
                Default::default()
            };
            let moved_cells = points.inputs.iter().map(|input| match *input {
                Input::Moved(slot) => {
                    let field = &problem.fields[slot.field.0];
                    Some(MovedCell::new(problem, field, piece.cell, state))
                }
                _ => None,
            });
            let moved_cells: Vec<Option<MovedCell>> = match has_moved {
                true => moved_cells.collect(),
                false => Vec::new(),
            };
            let start = self.weights.len();
            let is_in = |index, neighbor| {
                let cell = match neighbor {
                    true => piece
                        .neighbor
                        .expect("checked when the program was compiled"),
                    false => piece.cell,
                };
                problem.is_in(problem.mesh.cell_domain(cell), index)
            };
            let visit = |weight: f64,
                         location: &Location,
                         own_map: &LocalMap,
                         other_map: Option<&LocalMap>| {
                let maps = [Some((own_map, piece.cell)), other_map.zip(piece.neighbor)];
                let bases = self.bases.len();
                add_bases(problem, points, maps, &mut self.bases);
                let bases = &self.bases[bases..];
                let point = self.weights.len();
                self.weights.push(weight);
                let circumference = problem.circumference(location.position);
                self.circumferences.push(circumference);
                if point.is_multiple_of(LANES) {
                    self.inputs
                        .resize(self.inputs.len() + symbols, [0.0; LANES]);
                }
                let lanes = &mut self.inputs[point / LANES * symbols..];
                for (index, (input, lanes)) in points.inputs.iter().zip(lanes).enumerate() {
                    lanes[point % LANES] = match *input {
                        Input::Coordinate(axis) => location.position[axis],
                        Input::Normal(axis) => location.normal[axis],
                        Input::Offset(axis) => location.offset[axis],
                        Input::SecondNormal(axis) => location.second_normal[axis],
                        Input::Moved(slot) => {
                            // The points are the vertices of the facet.
                            let facet = piece.facet.expect("checked with the region");
                            let own = facet_vertices(problem.mesh.dimension(), facet);
                            let corner = own[point - start];
                            let cell = moved_cells[index].as_ref().expect("made above");
                            let rate = cell.rates[corner];
                            on_face(slot, &cell.side(facet, corner), [rate; 2], weight)
                        }
                        Input::CellSize => location.cell_size,
                        Input::SurfaceSize => location.surface_size,
                        Input::CellBend => location.cell_bend,
                        Input::CellAxis(index, axis) => location.cell_axes[index][axis],
                        Input::CornerSlope(axis, other) => location.corner_slopes[axis][other],
                        Input::CellMetric(row, column) => metric[row][column],
                        Input::Domain(index, neighbor) => {
                            f64::from(u8::from(is_in(index, neighbor)))
                        }
                        Input::Constant(value) => value,
                        Input::Field {
                            basis,
                            unknowns,
                            is_rate,
                            neighbor,
                        } => {
                            let source = if neighbor {
                                other
                                    .as_ref()
                                    .expect("checked when the program was compiled")
                            } else {
                                &own
                            };
                            let values = source[usize::from(is_rate)][unknowns.first..]
                                .iter()
                                .step_by(unknowns.stride);
                            let basis = bases[basis][..unknowns.count].iter();
                            basis.zip(values).map(|(b, v)| b * v).sum()
                        }
                    };
                }
            };
            problem.visit_geometry(piece, points.is_boundary, points.rules, shapes, visit);
            *end = self.weights.len();
            self.sides.push(sides);
        }
        // Unused lanes repeat the last point, because zeros could divide by zero.
        let rest = self.weights.len() % LANES;
        if rest > 0 {
            let start = self.inputs.len() - symbols;
            for lanes in &mut self.inputs[start..] {
                let last = lanes[rest - 1];
                lanes[rest..].fill(last);
            }
        }
        let outputs = points.output_count;
        let blocks = self.weights.len().div_ceil(LANES);
        self.outputs.resize(blocks * outputs, [0.0; LANES]);
        for block in 0..blocks {
            points.program.evaluate_lanes(
                &self.inputs[block * symbols..][..symbols],
                &mut self.registers,
                &mut self.outputs[block * outputs..][..outputs],
            );
        }
        ends
    }

    /// Integrates all results of a program over some pieces, at most [`GROUP`]. `add` gets the
    /// piece with its own side, the integrals and the volume of its reference section.
    pub(crate) fn integrate(
        &mut self,
        problem: &Problem,
        points: &Points,
        group: &[Piece],
        mut add: impl FnMut(&Piece, &Side, &[f64], f64),
    ) {
        let ends = self.evaluate(problem, points, group);
        let outputs = points.output_count;
        let mut totals = vec![0.0; outputs];
        let mut point = 0;
        for ((piece, &end), (side, _)) in group.iter().zip(&ends).zip(&self.sides) {
            totals.fill(0.0);
            let mut volume = 0.0;
            for point in point..end {
                let weight = self.weights[point];
                let values = Results::new(&self.outputs[point / LANES * outputs..], point % LANES);
                for (index, total) in totals.iter_mut().enumerate() {
                    *total += weight * values.get(index);
                }
                volume += weight / self.circumferences[point];
            }
            add(piece, side, &totals, volume);
            point = end;
        }
    }

    fn process_group(&mut self, problem: &Problem, plan: &Plan, group: &[Piece], first: usize) {
        let ends = self.evaluate(problem, &plan.points, group);
        for (side, neighbor) in &self.sides {
            self.rows.extend(side.dofs.iter().map(|&dof| dof as u32));
            if let Some(neighbor) = neighbor {
                let rows = neighbor.dofs.iter().map(|&dof| dof as u32);
                self.neighbor_rows.extend(rows);
            }
        }
        let outputs = plan.points.output_count;
        let count = plan.points.bases.len();
        let mut point = 0;
        for (index, &end) in ends[..group.len()].iter().enumerate() {
            let size = plan.points.layout.size;
            let residual = &mut self.residuals[(first + index) * size..][..size];
            let matrix = &mut self.matrix[(first + index) * plan.entries..][..plan.entries];
            for point in point..end {
                let bases = &self.bases[point * count..][..count];
                let values = Results::new(&self.outputs[point / LANES * outputs..], point % LANES);
                accumulate(plan, self.weights[point], &values, bases, residual, matrix);
            }
            point = end;
        }
    }

    /// Notes which of the blocks with a number of `rows` the results belong to.
    fn find_blocks(&mut self, rows: usize, count: usize) {
        self.blocks.clear();
        self.blocks.resize(count, false);
        for &row in &self.rows {
            self.blocks[row as usize / rows] = true;
        }
    }

    /// Adds what belongs to rows beginning with `first`.
    fn add_residual(&self, plan: &Plan, first: usize, totals: &mut [[f64; 2]]) {
        let size = plan.points.layout.size;
        let pieces = self.rows.chunks_exact(size);
        for (rows, residual) in pieces.zip(self.residuals.chunks_exact(size)) {
            for (&row, [value, magnitude]) in rows.iter().zip(residual) {
                let row = (row as usize).wrapping_sub(first);
                if let Some(total) = totals.get_mut(row) {
                    total[0] += value;
                    total[1] += magnitude;
                }
            }
        }
    }

    fn add_matrix(&self, plan: &Plan, target: &mut RowBlock) {
        let size = plan.points.layout.size;
        let range = target.rows();
        let mut places = [0; MAX_FUNCTIONS];
        for (index, values) in self.matrix.chunks_exact(plan.entries).enumerate() {
            let own = &self.rows[index * size..][..size];
            for coupling in &plan.couplings {
                let others = if coupling.neighbor {
                    &self.neighbor_rows[index * size..][..size]
                } else {
                    own
                };
                let (rows, columns) = (coupling.rows, coupling.columns);
                for i in 0..rows.count {
                    let node = own[rows.first + i * rows.stride] as usize;
                    let is_outside = node >= range.end || node + rows.stride <= range.start;
                    if is_outside || plan.voids.contains(&node) {
                        continue;
                    }
                    let mut is_located = false;
                    for block in &coupling.blocks {
                        let row = node + block.row_component;
                        if !range.contains(&row) {
                            continue;
                        }
                        let (pattern, entries) = target.row_mut(row);
                        if coupling.is_sparse {
                            let start = block.offset + i * padded(columns.count);
                            for (j, value) in values[start..][..columns.count].iter().enumerate() {
                                let column = others[columns.first + j * columns.stride];
                                if plan.voids.contains(&(column as usize)) {
                                    continue;
                                }
                                let place = pattern
                                    .binary_search(&(column + block.column_component as u32))
                                    .expect("the pattern contains all couplings");
                                entries[place] += value;
                            }
                            continue;
                        }
                        // All unknowns of a node are coupled to the same columns, and
                        // those of another node have consecutive columns.
                        if !is_located {
                            for (j, place) in places[..columns.count].iter_mut().enumerate() {
                                let column = others[columns.first + j * columns.stride];
                                *place = if plan.voids.contains(&(column as usize)) {
                                    NOWHERE
                                } else {
                                    pattern
                                        .binary_search(&column)
                                        .expect("the pattern contains all couplings")
                                };
                            }
                            is_located = true;
                        }
                        let start = block.offset + i * padded(columns.count);
                        let values = &values[start..][..columns.count];
                        let places = places.iter().zip(values);
                        if plan.voids.is_empty() {
                            for (place, value) in places {
                                entries[place + block.column_component] += value;
                            }
                        } else {
                            for (place, value) in places.filter(|(place, _)| **place != NOWHERE) {
                                entries[place + block.column_component] += value;
                            }
                        }
                    }
                }
            }
        }
    }
}

/// The place of a column that does not matter, as the unknown there is zero.
const NOWHERE: usize = usize::MAX;

/// The outputs of a program at one of several points.
struct Results<'a> {
    outputs: &'a [Lanes],
    lane: usize,
}

impl<'a> Results<'a> {
    fn new(outputs: &'a [Lanes], lane: usize) -> Self {
        Results { outputs, lane }
    }

    #[inline(always)]
    fn get(&self, index: usize) -> f64 {
        self.outputs[index][self.lane]
    }
}

/// Computes all basis functions that a kernel needs at a point.
fn add_bases(
    problem: &Problem,
    points: &Points,
    maps: [Option<(&LocalMap, usize)>; 2],
    results: &mut Vec<Values>,
) {
    // Elements on edges need all derivatives at once.
    let mut physical = [None, None];
    for basis in &points.bases {
        let side = usize::from(basis.neighbor);
        let (map, cell) = maps[side].expect("checked when the program was compiled");
        let mut values = [0.0; MAX_FUNCTIONS];
        let reference = match basis.element {
            Element::Samples | Element::CornerSamples => {
                if basis.axis.is_none() {
                    let dimension = problem.mesh.dimension();
                    values = map.tables.samples(basis.element, dimension);
                }
                results.push(values);
                continue;
            }
            Element::Linear | Element::DiscontinuousLinear => &map.tables.linear,
            Element::Quadratic => &map.tables.quadratic,
            Element::Constant | Element::Uniform => {
                values[0] = if basis.axis.is_none() { 1.0 } else { 0.0 };
                results.push(values);
                continue;
            }
            Element::Facet => {
                results.push(map.tables.on_facet(basis.axis.is_none()));
                continue;
            }
            Element::Edge | Element::QuadraticEdge | Element::CubicEdge => {
                let tables =
                    physical[side].get_or_insert_with(|| map.geometry.physical_tables(map.tables));
                let part = basis.axis.map_or(Part::Value, Part::Derivative);
                let vertices = problem.mesh.cell_vertices(cell);
                results.push(tables.functions(basis.element, basis.component, part, vertices));
                continue;
            }
        };
        match basis.axis {
            None => values[..MAX_NODES].copy_from_slice(&reference[0]),
            Some(axis) => {
                map.geometry
                    .derivatives(reference, axis, &mut values[..MAX_NODES]);
            }
        }
        results.push(values);
    }
}

/// Adds the contributions of a quadrature point to those of its piece.
fn accumulate(
    plan: &Plan,
    weight: f64,
    outputs: &Results,
    bases: &[Values],
    residual: &mut [[f64; 2]],
    matrix: &mut [f64],
) {
    for (index, &(unknowns, basis)) in plan.tests.iter().enumerate() {
        let coefficient = weight * outputs.get(index);
        let targets = residual[unknowns.first..].iter_mut();
        let targets = targets.step_by(unknowns.stride);
        for (target, value) in targets.zip(&bases[basis][..unknowns.count]) {
            let contribution = coefficient * value;
            target[0] += contribution;
            target[1] += contribution.abs();
        }
    }
    vectorized(|| {
        for coupling in &plan.couplings {
            let (rows, columns) = (coupling.rows.count, padded(coupling.columns.count));
            for block in &coupling.blocks {
                let target = &mut matrix[block.offset..][..rows * columns];
                for (test, trials) in &block.parts {
                    let mut sums = [0.0; padded(MAX_FUNCTIONS)];
                    let sum = &mut sums[..columns];
                    let mut is_zero = true;
                    for trial in trials {
                        let coefficient = weight * trial.factor * outputs.get(trial.output);
                        if coefficient != 0.0 {
                            is_zero = false;
                            for (sum, value) in sum.iter_mut().zip(&bases[trial.basis]) {
                                *sum += coefficient * value;
                            }
                        }
                    }
                    if is_zero {
                        continue;
                    }
                    let tests = &bases[*test][..rows];
                    for (row, test) in target.chunks_exact_mut(columns).zip(tests) {
                        for (target, value) in row.iter_mut().zip(&*sum) {
                            *target += test * value;
                        }
                    }
                }
            }
        }
    });
}
