//! Integrals over cells in the coordinates of the reference cell.
//!
//! There, the basis functions and their derivatives are the same for all cells, so they
//! are tabulated once. The map to the actual cell only changes the coefficients.

use weakform_kernels::vectorized;
use weakform_mesh::{Mesh, Point};
use weakform_symbolic::{LANES, Lanes};

use crate::Problem;
use crate::assembly::{Piece, ReferencePoint, Shape};
use crate::basis::{Element, MAX_NODES, Tables};
use crate::batch::{Basis, GROUP, Input, Plan, Unknowns, Worker, padded};
use crate::problem::Coordinates;

/// The value of a function and its derivatives along three axes.
const PARTS: usize = 4;
/// Room for the basis functions of a cell, which suits vector instructions.
const WIDTH: usize = padded(MAX_NODES);
type Row = [f64; WIDTH];
/// All basis functions of an element with their reference derivatives at a point.
type Table = [Row; PARTS];

/// A field component whose values are needed.
#[derive(Clone, Copy, PartialEq)]
struct Source {
    unknowns: Unknowns,
    is_rate: bool,
    element: usize,
}

enum CellInput {
    Coordinate(usize),
    CellSize,
    SurfaceSize,
    CellBend,
    CellAxis(usize, usize),
    CornerSlope(usize, usize),
    /// That of a surface in space.
    Normal(usize),
    CellMetric(usize, usize),
    Domain(usize),
    Constant(f64),
    /// A source, and its value (0) or its derivative along an axis (1, 2, 3).
    Source(usize, usize),
}

/// All coefficients that are multiplied with test functions of one field component.
struct Test {
    unknowns: Unknowns,
    element: usize,
    outputs: Vec<(usize, usize)>,
}

/// All coefficients that couple one field component to another one.
struct Block {
    offset: usize,
    rows: usize,
    columns: usize,
    row_element: usize,
    column_element: usize,
    /// Parts of the test and the trial function, output and factor.
    coefficients: Vec<(usize, usize, usize, f64)>,
}

/// What is the same for all cells.
pub(crate) struct CellPlan {
    /// Number of elements with different basis functions.
    elements: usize,
    straight: Tabulated,
    curved: Tabulated,
    /// Integrals of products of all parts over the reference cell for each pair of
    /// elements, for coefficients that are constant.
    products: Vec<[[[Row; WIDTH]; PARTS]; PARTS]>,
    sources: Vec<Source>,
    inputs: Vec<CellInput>,
    tests: Vec<Test>,
    blocks: Vec<Block>,
}

/// Quadrature points of the reference cell with the functions there.
struct Tabulated {
    points: Vec<(Point, f64, Tables)>,
    /// For each point, one table per element.
    tables: Vec<Table>,
}

impl Tabulated {
    fn new(points: &[ReferencePoint], elements: &[Element], dimension: usize) -> Self {
        let tables = points.iter().flat_map(|point| {
            elements.iter().map(|element| {
                let mut table = [[0.0; WIDTH]; PARTS];
                let source = match element {
                    Element::Linear | Element::DiscontinuousLinear => &point.tables.linear,
                    Element::Samples | Element::CornerSamples => {
                        let functions = point.tables.samples(*element, dimension);
                        table[0].copy_from_slice(&functions[..WIDTH]);
                        return table;
                    }
                    Element::Quadratic => &point.tables.quadratic,
                    Element::Facet => return table,
                    _ => {
                        table[0][0] = 1.0;
                        return table;
                    }
                };
                for (row, source) in table.iter_mut().zip(source) {
                    row[..MAX_NODES].copy_from_slice(source);
                }
                table
            })
        });
        Tabulated {
            tables: tables.collect(),
            points: points
                .iter()
                .map(|point| (point.position, point.weight, point.tables.clone()))
                .collect(),
        }
    }
}

/// Buffers for a group of cells.
#[derive(Default)]
pub(crate) struct CellBuffers {
    weights: Vec<f64>,
    /// The inverse of the map to the cell at each point.
    inverses: Vec<[Point; 3]>,
    dofs: Vec<usize>,
}

impl CellPlan {
    /// Returns `None` if basis functions depend on more than their position, or are too many.
    pub fn new(plan: &Plan, dimension: usize) -> Option<Self> {
        if !plan.kernel.region.is_cells()
            || plan.points.bases.iter().any(|b| {
                b.neighbor || b.element.is_edge() || b.element.local_count(dimension) > WIDTH
            })
        {
            return None;
        }
        let mut elements: Vec<Element> = Vec::new();
        for basis in &plan.points.bases {
            if !elements.contains(&basis.element) {
                elements.push(basis.element);
            }
        }
        let element_of = |basis: usize| {
            let element = plan.points.bases[basis].element;
            elements.iter().position(|&other| other == element)
        };
        let element_of = |basis: usize| element_of(basis).expect("collected above");
        let part_of = |basis: &Basis| basis.axis.map_or(0, |axis| axis + 1);
        let mut sources: Vec<Source> = Vec::new();
        let inputs = plan.points.inputs.iter().map(|input| match *input {
            Input::Coordinate(axis) => CellInput::Coordinate(axis),
            Input::Normal(axis) => CellInput::Normal(axis),
            Input::Offset(_) | Input::SecondNormal(_) => {
                unreachable!("cells have no other side")
            }
            Input::Moved(_) => unreachable!("only for control volumes"),
            Input::CellSize => CellInput::CellSize,
            Input::SurfaceSize => CellInput::SurfaceSize,
            Input::CellBend => CellInput::CellBend,
            Input::CellAxis(index, axis) => CellInput::CellAxis(index, axis),
            Input::CornerSlope(axis, other) => CellInput::CornerSlope(axis, other),
            Input::CellMetric(row, column) => CellInput::CellMetric(row, column),
            Input::Domain(index, _) => CellInput::Domain(index),
            Input::Constant(value) => CellInput::Constant(value),
            Input::Field {
                basis,
                unknowns,
                is_rate,
                ..
            } => {
                let source = Source {
                    unknowns,
                    is_rate,
                    element: element_of(basis),
                };
                let known = sources.iter().position(|&other| other == source);
                let index = known.unwrap_or_else(|| {
                    sources.push(source);
                    sources.len() - 1
                });
                CellInput::Source(index, part_of(&plan.points.bases[basis]))
            }
        });
        let inputs = inputs.collect();
        let mut tests: Vec<Test> = Vec::new();
        for (output, &(unknowns, basis)) in plan.tests.iter().enumerate() {
            let part = (part_of(&plan.points.bases[basis]), output);
            match tests.iter_mut().find(|test| test.unknowns == unknowns) {
                Some(test) => test.outputs.push(part),
                None => tests.push(Test {
                    unknowns,
                    element: element_of(basis),
                    outputs: vec![part],
                }),
            }
        }
        let mut blocks = Vec::new();
        for coupling in &plan.couplings {
            for block in &coupling.blocks {
                let mut coefficients = Vec::new();
                for (test, trials) in &block.parts {
                    for trial in trials {
                        coefficients.push((
                            part_of(&plan.points.bases[*test]),
                            part_of(&plan.points.bases[trial.basis]),
                            trial.output,
                            trial.factor,
                        ));
                    }
                }
                blocks.push(Block {
                    offset: block.offset,
                    rows: coupling.rows.count,
                    columns: coupling.columns.count,
                    row_element: element_of(block.parts[0].0),
                    column_element: element_of(block.parts[0].1[0].basis),
                    coefficients,
                });
            }
        }
        let straight = Tabulated::new(&plan.points.rules.straight[0], &elements, dimension);
        let curved = plan
            .points
            .rules
            .curved
            .first()
            .map_or(&[][..], |points| points);
        let mut result = CellPlan {
            elements: elements.len(),
            products: Vec::new(),
            curved: Tabulated::new(curved, &elements, dimension),
            straight,
            sources,
            inputs,
            tests,
            blocks,
        };
        if !result.blocks.is_empty() {
            result.integrate_products();
        }
        Some(result)
    }

    fn integrate_products(&mut self) {
        let count = self.elements;
        self.products = vec![[[[[0.0; WIDTH]; WIDTH]; PARTS]; PARTS]; count * count];
        let points = self.straight.points.iter();
        for ((_, weight, _), tables) in points.zip(self.straight.tables.chunks_exact(count)) {
            for (pair, product) in self.products.iter_mut().enumerate() {
                let (rows, columns) = (&tables[pair / count], &tables[pair % count]);
                for (row, product) in rows.iter().zip(product) {
                    for (column, product) in columns.iter().zip(product) {
                        for (test, product) in row.iter().zip(product) {
                            for (trial, product) in column.iter().zip(product) {
                                *product += weight * test * trial;
                            }
                        }
                    }
                }
            }
        }
    }

    fn tabulated(&self, is_curved: bool) -> &Tabulated {
        if is_curved {
            &self.curved
        } else {
            &self.straight
        }
    }
}

/// The derivative along a physical axis from those along the reference axes.
#[inline(always)]
fn along(inverse: &[Point; 3], values: &[f64; PARTS], axis: usize) -> f64 {
    inverse[0][axis] * values[1] + inverse[1][axis] * values[2] + inverse[2][axis] * values[3]
}

#[inline(always)]
fn dot(a: &Row, b: &Row) -> f64 {
    let mut sums = [0.0; 4];
    for (a, b) in a.as_chunks::<4>().0.iter().zip(b.as_chunks::<4>().0) {
        for i in 0..4 {
            sums[i] += a[i] * b[i];
        }
    }
    sums[0] + sums[1] + sums[2] + sums[3]
}

fn gather(source: &[f64], dofs: &[usize], unknowns: Unknowns) -> Row {
    let mut values = [0.0; WIDTH];
    for (i, value) in values[..unknowns.count].iter_mut().enumerate() {
        *value = source[dofs[unknowns.first + i * unknowns.stride]];
    }
    values
}

impl Worker {
    /// Does the same as [`Worker::process_group`] for cells.
    pub(crate) fn process_cells(
        &mut self,
        problem: &Problem,
        (plan, cells): (&Plan, &CellPlan),
        group: &[Piece],
        first: usize,
    ) {
        let mesh: &Mesh = &problem.mesh;
        let symbols = cells.inputs.len();
        let buffers = &mut self.cells;
        buffers.weights.clear();
        buffers.inverses.clear();
        self.inputs.clear();
        let mut ends = [(0, false); GROUP];
        let mut sources: Vec<Row> = Vec::with_capacity(cells.sources.len());
        for (piece, end) in group.iter().zip(&mut ends) {
            buffers.dofs.clear();
            for field in &problem.fields {
                problem.cell_dofs(field, piece.cell, &mut buffers.dofs);
            }
            self.rows.extend(buffers.dofs.iter().map(|&dof| dof as u32));
            sources.clear();
            sources.extend(cells.sources.iter().map(|source| {
                let state = if source.is_rate {
                    &plan.points.state.rates
                } else {
                    &plan.points.state.values
                };
                gather(state, &buffers.dofs, source.unknowns)
            }));
            let shape = Shape::new(mesh, piece.cell);
            let domain = mesh.cell_domain(piece.cell);
            let size = shape.size();
            let metric = shape.metric();
            let tabulated = cells.tabulated(shape.is_curved());
            let start = buffers.weights.len();
            let end_point = start + tabulated.points.len();
            self.inputs
                .resize(end_point.div_ceil(LANES) * symbols, [0.0; LANES]);
            let tables = tabulated.tables.chunks_exact(cells.elements.max(1));
            for ((position, weight, reference), tables) in tabulated.points.iter().zip(tables) {
                let (position, geometry) = shape.at(*position, reference);
                let circumference = match problem.coordinates {
                    Coordinates::Cartesian => 1.0,
                    Coordinates::Axisymmetric => std::f64::consts::TAU * position[0],
                };
                let axes = shape.axes(&geometry);
                let slopes = shape.corner_slopes(&geometry);
                let point = buffers.weights.len();
                buffers
                    .weights
                    .push(weight * geometry.determinant * circumference);
                buffers.inverses.push(geometry.inverse);
                let lanes = &mut self.inputs[point / LANES * symbols..][..symbols];
                let lane = point % LANES;
                vectorized(|| {
                    // Values of the last source, as its parts follow each other.
                    let mut known = (usize::MAX, [0.0; PARTS]);
                    for (input, lanes) in cells.inputs.iter().zip(lanes) {
                        lanes[lane] = match *input {
                            CellInput::Coordinate(axis) => position[axis],
                            CellInput::CellSize => size,
                            CellInput::SurfaceSize => size,
                            CellInput::CellBend => shape.bend(),
                            CellInput::CellAxis(index, axis) => axes[index][axis],
                            CellInput::CornerSlope(axis, other) => slopes[axis][other],
                            CellInput::CellMetric(row, column) => metric[row][column],
                            CellInput::Domain(index) => {
                                f64::from(u8::from(problem.is_in(domain, index)))
                            }
                            CellInput::Constant(value) => value,
                            CellInput::Normal(axis) => geometry.inverse[2][axis],
                            CellInput::Source(index, part) => {
                                if known.0 != index {
                                    let table = &tables[cells.sources[index].element];
                                    let values = &sources[index];
                                    known.0 = index;
                                    for (known, row) in known.1.iter_mut().zip(table) {
                                        *known = dot(row, values);
                                    }
                                }
                                match part {
                                    0 => known.1[0],
                                    axis => along(&geometry.inverse, &known.1, axis - 1),
                                }
                            }
                        };
                    }
                });
            }
            *end = (buffers.weights.len(), shape.is_curved());
        }
        // Unused lanes repeat the last point, because zeros could divide by zero.
        let rest = buffers.weights.len() % LANES;
        if rest > 0 {
            let start = self.inputs.len() - symbols;
            for lanes in &mut self.inputs[start..] {
                let last = lanes[rest - 1];
                lanes[rest..].fill(last);
            }
        }
        let blocks = buffers.weights.len().div_ceil(LANES);
        let outputs = plan.points.output_count;
        self.outputs.resize(blocks * outputs, [0.0; LANES]);
        for block in 0..blocks {
            plan.points.program.evaluate_lanes(
                &self.inputs[block * symbols..][..symbols],
                &mut self.registers,
                &mut self.outputs[block * outputs..][..outputs],
            );
        }
        let mut start = 0;
        for (index, &(end, is_curved)) in ends[..group.len()].iter().enumerate() {
            let size = plan.points.layout.size;
            let values = CellValues {
                outputs: &self.outputs,
                count: outputs,
                start,
                weights: &buffers.weights[start..end],
                inverses: &buffers.inverses[start..end],
                tables: &cells.tabulated(is_curved).tables,
                elements: cells.elements,
                is_uniform: !is_curved && problem.coordinates == Coordinates::Cartesian,
                scale: buffers.weights[start] / cells.tabulated(is_curved).points[0].1,
            };
            let residual = &mut self.residuals[(first + index) * size..][..size];
            let matrix = &mut self.matrix[(first + index) * plan.entries..][..plan.entries];
            vectorized(|| {
                for test in &cells.tests {
                    values.add_residual(test, residual);
                }
                for block in &cells.blocks {
                    let matrix = &mut matrix[block.offset..];
                    match padded(block.columns) {
                        4 => values.add_block::<4>(block, &cells.products, matrix),
                        8 => values.add_block::<8>(block, &cells.products, matrix),
                        _ => values.add_block::<WIDTH>(block, &cells.products, matrix),
                    }
                }
            });
            start = end;
        }
    }
}

/// Everything that is known about the points of a cell.
struct CellValues<'a> {
    outputs: &'a [Lanes],
    /// Number of outputs per point.
    count: usize,
    /// Number of the first point within the group.
    start: usize,
    weights: &'a [f64],
    inverses: &'a [[Point; 3]],
    tables: &'a [Table],
    elements: usize,
    /// Whether the map to the cell is the same at all points.
    is_uniform: bool,
    /// Volume of the cell compared to the reference cell, if the map is uniform.
    scale: f64,
}

impl CellValues<'_> {
    #[inline(always)]
    fn output(&self, point: usize, index: usize) -> f64 {
        let point = self.start + point;
        self.outputs[point / LANES * self.count + index][point % LANES]
    }

    #[inline(always)]
    fn add_residual(&self, test: &Test, residual: &mut [[f64; 2]]) {
        let mut sums = [0.0; WIDTH];
        let mut magnitudes = [0.0; WIDTH];
        for (point, weight) in self.weights.iter().enumerate() {
            let mut reference = [0.0; PARTS];
            for &(part, output) in &test.outputs {
                let value = weight * self.output(point, output);
                match part {
                    0 => reference[0] += value,
                    axis => {
                        for (r, row) in reference[1..].iter_mut().zip(&self.inverses[point]) {
                            *r += value * row[axis - 1];
                        }
                    }
                }
            }
            let table = &self.tables[point * self.elements + test.element];
            for (value, row) in reference.iter().zip(table) {
                for i in 0..WIDTH {
                    let contribution = value * row[i];
                    sums[i] += contribution;
                    magnitudes[i] += contribution.abs();
                }
            }
        }
        let Unknowns {
            first,
            stride,
            count,
        } = test.unknowns;
        for i in 0..count {
            let target = &mut residual[first + i * stride];
            target[0] += sums[i];
            target[1] += magnitudes[i];
        }
    }

    /// Coefficients for the parts of both functions in reference coordinates.
    #[inline(always)]
    fn reference_coefficients(
        &self,
        block: &Block,
        point: usize,
        weight: f64,
    ) -> [[f64; PARTS]; PARTS] {
        let inverse = &self.inverses[point];
        // First only the trial functions are in reference coordinates.
        let mut mixed = [[0.0; PARTS]; PARTS];
        for &(test, trial, output, factor) in &block.coefficients {
            let value = weight * factor * self.output(point, output);
            match trial {
                0 => mixed[test][0] += value,
                axis => {
                    for d in 0..3 {
                        mixed[test][d + 1] += value * inverse[d][axis - 1];
                    }
                }
            }
        }
        let mut result = [mixed[0], [0.0; PARTS], [0.0; PARTS], [0.0; PARTS]];
        for d in 0..3 {
            for axis in 0..3 {
                for part in 0..PARTS {
                    result[d + 1][part] += inverse[d][axis] * mixed[axis + 1][part];
                }
            }
        }
        result
    }

    /// Whether all coefficients of a block have the same value at all points.
    #[inline(always)]
    fn is_constant(&self, block: &Block) -> bool {
        self.is_uniform
            && block.coefficients.iter().all(|&(_, _, output, _)| {
                let first = self.output(0, output);
                (1..self.weights.len()).all(|point| self.output(point, output) == first)
            })
    }

    #[inline(always)]
    fn add_block<const N: usize>(
        &self,
        block: &Block,
        products: &[[[[Row; WIDTH]; PARTS]; PARTS]],
        matrix: &mut [f64],
    ) {
        let target = &mut matrix.as_chunks_mut::<N>().0[..block.rows];
        if self.is_constant(block) {
            let coefficients = self.reference_coefficients(block, 0, self.scale);
            let product = &products[block.row_element * self.elements + block.column_element];
            for (coefficients, product) in coefficients.iter().zip(product) {
                for (&coefficient, product) in coefficients.iter().zip(product) {
                    if coefficient == 0.0 {
                        continue;
                    }
                    for (target, product) in target.iter_mut().zip(product) {
                        for j in 0..N {
                            target[j] += coefficient * product[j];
                        }
                    }
                }
            }
            return;
        }
        for (point, &weight) in self.weights.iter().enumerate() {
            let tables = &self.tables[point * self.elements..][..self.elements];
            let rows = &tables[block.row_element];
            let columns = &tables[block.column_element];
            let coefficients = self.reference_coefficients(block, point, weight);
            for (coefficients, row) in coefficients.iter().zip(rows) {
                if *coefficients == [0.0; PARTS] {
                    continue;
                }
                let mut sum = [0.0; N];
                for (coefficient, column) in coefficients.iter().zip(columns) {
                    for j in 0..N {
                        sum[j] += coefficient * column[j];
                    }
                }
                for (target, test) in target.iter_mut().zip(row) {
                    for j in 0..N {
                        target[j] += test * sum[j];
                    }
                }
            }
        }
    }
}
