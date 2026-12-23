//! Evaluation and assembly of integrals over the mesh.

use std::borrow::Cow;
use std::collections::{HashMap, HashSet};
use std::thread;

use weakform_geometry::vector::{cross, dot};
use weakform_linalg::{CsrMatrix, thread_count};
use weakform_mesh::{BoundaryId, Mesh, Point, facet_vertices};
use weakform_symbolic::{Expr, Graph, NodeId, Program, Slot, Symbol};

use crate::basis::{Element, MAX_FUNCTIONS, MAX_NODES, Table, Tables, reference_nodes};
use crate::problem::Coordinates;
use crate::{Error, Field, Problem, Region, State, quadrature};

/// Where the trial function of a Jacobian coefficient lives.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct Trial {
    slot: Slot,
    neighbor: bool,
}

/// Terms over one region, compiled for assembly.
pub(crate) struct Kernel {
    region: Region,
    /// Evaluates the residual coefficients followed by the Jacobian coefficients.
    program: Program,
    tests: Vec<Slot>,
    /// Index into `tests` and trial function of each Jacobian coefficient.
    jacobian: Vec<(usize, Trial)>,
}

/// Whether a program uses fields on the other side of facets.
fn uses_neighbors(program: &Program) -> bool {
    let is_neighbor = |symbol: &Symbol| matches!(symbol, Symbol::Neighbor(_));
    program.symbols().iter().any(is_neighbor)
}

/// Affine map from the reference tetrahedron to a cell, or the linear part of a
/// curved map at one point.
#[derive(Clone)]
pub(crate) struct Geometry {
    origin: Point,
    /// Column `d` is the image of reference axis `d`.
    columns: [Point; 3],
    /// Row `d` is the physical gradient of reference coordinate `d`.
    inverse: [Point; 3],
    determinant: f64,
}

impl Geometry {
    fn new([a, b, c, d]: [Point; 4]) -> Self {
        Self::from_columns(a, [b, c, d].map(|p| std::array::from_fn(|i| p[i] - a[i])))
    }

    fn from_columns(origin: Point, columns: [Point; 3]) -> Self {
        let normal = cross(columns[1], columns[2]);
        let determinant = dot(columns[0], normal);
        let inverse = [
            normal,
            cross(columns[2], columns[0]),
            cross(columns[0], columns[1]),
        ]
        .map(|row| row.map(|value| value / determinant));
        Geometry {
            origin,
            columns,
            inverse,
            determinant,
        }
    }

    fn map(&self, reference: Point) -> Point {
        std::array::from_fn(|i| {
            let offset: f64 = (0..3).map(|d| self.columns[d][i] * reference[d]).sum();
            self.origin[i] + offset
        })
    }

    /// The physical direction that belongs to one of the reference cell.
    pub(crate) fn along(&self, reference: Point) -> Point {
        std::array::from_fn(|i| (0..3).map(|d| self.columns[d][i] * reference[d]).sum())
    }

    fn unmap(&self, position: Point) -> Point {
        let offset = std::array::from_fn(|i| position[i] - self.origin[i]);
        self.inverse.map(|row| dot(row, offset))
    }

    /// Transforms derivatives along reference axes to physical ones.
    fn physical(&self, reference: &Table) -> Table {
        let mut table = *reference;
        for i in 0..3 {
            for (n, value) in table[i + 1].iter_mut().enumerate() {
                *value = self.inverse[0][i] * reference[1][n]
                    + self.inverse[1][i] * reference[2][n]
                    + self.inverse[2][i] * reference[3][n];
            }
        }
        table
    }

    pub(crate) fn physical_tables(&self, reference: &Tables) -> Tables {
        Tables {
            linear: self.physical(&reference.linear),
            quadratic: self.physical(&reference.quadratic),
        }
    }
}

/// The map from the reference simplex to a cell, which may have curved sides.
pub(crate) struct Shape {
    dimension: usize,
    straight: Geometry,
    bends: Option<[Point; 6]>,
}

impl Shape {
    pub(crate) fn new(mesh: &Mesh, cell: usize) -> Self {
        Shape {
            dimension: mesh.dimension(),
            straight: Geometry::new(mesh.cell_points(cell)),
            bends: mesh.cell_bends(cell),
        }
    }

    /// The length of a side of a cube that is as large as the cell, up to a factor.
    fn size(&self) -> f64 {
        self.straight.determinant.powf(1.0 / self.dimension as f64)
    }

    /// The position and the linear part of the map at a point of the reference
    /// simplex with its basis functions there.
    pub(crate) fn at(&self, reference: Point, tables: &Tables) -> (Point, Cow<'_, Geometry>) {
        let mut position = self.straight.map(reference);
        let Some(bends) = &self.bends else {
            return (position, Cow::Borrowed(&self.straight));
        };
        let mut columns = self.straight.columns;
        for (edge, bend) in bends.iter().enumerate() {
            // The basis function of the edge moves its middle.
            let node = self.dimension + 1 + edge;
            for i in 0..3 {
                position[i] += tables.quadratic[0][node] * bend[i];
                for (d, column) in columns.iter_mut().enumerate() {
                    column[i] += tables.quadratic[d + 1][node] * bend[i];
                }
            }
        }
        let geometry = Geometry::from_columns(position, columns);
        (position, Cow::Owned(geometry))
    }

    /// The reference coordinates of a position.
    ///
    /// Far outside of curved cells the result is that of the straight cell.
    fn unmap(&self, position: Point) -> Point {
        let start = self.straight.unmap(position);
        let far = |point: Point| point.iter().any(|x| !(-1.0..=2.0).contains(x));
        if self.bends.is_none() || far(start) {
            return start;
        }
        let mut reference = start;
        for _ in 0..20 {
            let tables = Tables::reference(self.dimension, reference);
            let (current, geometry) = self.at(reference, &tables);
            let offset: Point = std::array::from_fn(|i| position[i] - current[i]);
            let step = geometry.inverse.map(|row| dot(row, offset));
            reference = std::array::from_fn(|i| reference[i] + step[i]);
            if far(reference) || geometry.determinant <= 0.0 {
                return start;
            }
            if step.iter().all(|x| x.abs() < 1e-13) {
                break;
            }
        }
        reference
    }
}

/// A cell with everything needed to evaluate fields in it.
pub(crate) struct Side {
    cell: usize,
    shape: Shape,
    /// Degrees of freedom of all fields.
    dofs: Vec<usize>,
    tables: Tables,
}

/// A point of the reference cell with precomputed basis functions.
pub(crate) struct ReferencePoint {
    position: Point,
    weight: f64,
    tables: Tables,
}

/// A cell, or one of its facets, that is integrated over.
#[derive(Clone, Copy)]
pub(crate) struct Piece {
    pub cell: usize,
    pub facet: Option<usize>,
    pub neighbor: Option<usize>,
}

/// Quantities at the current evaluation point besides the fields.
pub(crate) struct Location {
    position: Point,
    normal: Point,
    cell_size: f64,
}

/// Position of the degrees of freedom of each field within those of a cell.
pub(crate) struct Layout {
    offsets: Vec<usize>,
    size: usize,
}

/// A kernel with everything that is the same for all pieces.
struct Job<'a> {
    kernel: &'a Kernel,
    points: Rules,
    layout: &'a Layout,
    state: &'a State,
    rate_factors: &'a [f64],
    with_matrix: bool,
}

/// Buffers that are reused between pieces.
#[derive(Default)]
struct Scratch {
    inputs: Vec<f64>,
    registers: Vec<f64>,
    outputs: Vec<f64>,
}

/// Contributions of one piece to the global system.
struct Contribution {
    rows: Vec<usize>,
    columns: Vec<usize>,
    residual: Vec<f64>,
    magnitudes: Vec<f64>,
    /// One row for each entry of `rows`.
    matrix: Vec<f64>,
}

/// Residual vector and scale information produced by assembly.
pub(crate) struct Residual {
    pub values: Vec<f64>,
    /// Sum of the magnitudes of all contributions to each entry.
    pub magnitudes: Vec<f64>,
}

/// Number of pieces that one thread processes before results are collected.
const BATCH: usize = 512;

/// Quadrature points for each facet, or for the whole cell.
pub(crate) struct Rules {
    straight: Vec<Vec<ReferencePoint>>,
    /// The map of curved cells adds to the degree of the integrands.
    curved: Vec<Vec<ReferencePoint>>,
}

fn reference_points(mesh: &Mesh, region: Region, degree: usize) -> Vec<Vec<ReferencePoint>> {
    let dimension = mesh.dimension();
    let point = |position: Point, weight: f64| ReferencePoint {
        position,
        weight,
        tables: Tables::reference(dimension, position),
    };
    match region {
        Region::Volume | Region::Domain(_) => vec![
            quadrature::simplex(dimension, degree)
                .into_iter()
                .map(|(position, weight)| point(position, weight))
                .collect(),
        ],
        Region::Boundary(_) | Region::Side(..) | Region::InnerFacets | Region::InnerFacetsOf(_) => {
            let corners = reference_nodes(dimension);
            (0..=dimension)
                .map(|facet| {
                    let vertices = facet_vertices(dimension, facet);
                    quadrature::simplex(dimension - 1, degree)
                        .into_iter()
                        .map(|(local, weight)| {
                            let origin = corners[vertices[0]];
                            let position = std::array::from_fn(|i| {
                                let along = vertices[1..].iter().zip(local);
                                let offset: f64 =
                                    along.map(|(&v, t)| t * (corners[v][i] - origin[i])).sum();
                                origin[i] + offset
                            });
                            point(position, weight)
                        })
                        .collect()
                })
                .collect()
        }
    }
}

impl Problem {
    pub(crate) fn layout(&self) -> Layout {
        let mut offsets = Vec::with_capacity(self.fields.len());
        let mut size = 0;
        for field in &self.fields {
            offsets.push(size);
            size += field.element.local_count(self.dimension()) * field.stride;
        }
        Layout { offsets, size }
    }

    pub(crate) fn side(&self, cell: usize) -> Side {
        let mut dofs = Vec::new();
        for field in &self.fields {
            self.cell_dofs(field, cell, &mut dofs);
        }
        Side {
            cell,
            shape: Shape::new(&self.mesh, cell),
            dofs,
            tables: Tables {
                linear: [[0.0; MAX_NODES]; 4],
                quadratic: [[0.0; MAX_NODES]; 4],
            },
        }
    }

    /// Basis values for a slot with the local position and stride of its unknowns.
    pub(crate) fn basis(
        &self,
        layout: &Layout,
        side: &Side,
        slot: Slot,
    ) -> ([f64; MAX_FUNCTIONS], usize, usize, usize) {
        let field = &self.fields[slot.field.0];
        let vertices = self.mesh.cell_vertices(side.cell);
        let values = side
            .tables
            .functions(field.element, slot.component, slot.part, vertices);
        let component = if field.element.is_edge() {
            0
        } else {
            slot.component
        };
        (
            values,
            layout.offsets[slot.field.0] + component,
            field.stride,
            field.element.local_count(self.dimension()),
        )
    }

    fn evaluate_slot(&self, layout: &Layout, side: &Side, slot: Slot, state: &State) -> f64 {
        let (values, first, stride, count) = self.basis(layout, side, slot);
        let source = if slot.part.is_rate() {
            &state.rates
        } else {
            &state.values
        };
        (0..count)
            .map(|i| values[i] * source[side.dofs[first + i * stride]])
            .sum()
    }

    /// Gathers the values of the program's symbols at a point.
    fn gather_inputs(
        &self,
        program: &Program,
        layout: &Layout,
        location: &Location,
        (side, neighbor): (&Side, Option<&Side>),
        state: &State,
        inputs: &mut Vec<f64>,
    ) {
        inputs.clear();
        inputs.extend(program.symbols().iter().map(|symbol| match *symbol {
            Symbol::Coordinate(axis) => location.position[axis],
            Symbol::Normal(axis) => location.normal[axis],
            Symbol::CellSize => location.cell_size,
            Symbol::Time => state.time,
            Symbol::TimeStep => state.time_step,
            Symbol::Approach => f64::from(u8::from(state.is_approaching)),
            Symbol::Domain(index) => {
                f64::from(u8::from(self.mesh.cell_domain(side.cell).0 == index))
            }
            Symbol::Field(slot) => self.evaluate_slot(layout, side, slot, state),
            Symbol::Neighbor(slot) => {
                let neighbor = neighbor.expect("checked when the program was compiled");
                self.evaluate_slot(layout, neighbor, slot, state)
            }
        }));
    }

    /// Whether the region consists of facets with a cell on both sides.
    fn has_neighbors(&self, region: Region) -> bool {
        let boundary = match region {
            Region::Volume | Region::Domain(_) => return false,
            Region::InnerFacets | Region::InnerFacetsOf(_) => return true,
            Region::Boundary(boundary) | Region::Side(boundary, _) => boundary,
        };
        let mut facets = self.mesh.boundary_facets().iter();
        facets.all(|f| f.boundary != boundary || self.mesh.neighbor(f.cell, f.facet).is_some())
    }

    /// Checks that all symbols of a program are defined in a region.
    fn check_symbols(&self, program: &Program, region: Region) -> Result<(), Error> {
        let on_facet = region.is_facets();
        let has_neighbors = !uses_neighbors(program) || self.has_neighbors(region);
        for symbol in program.symbols() {
            let valid = match symbol {
                Symbol::Normal(_) => on_facet,
                Symbol::Neighbor(_) if !has_neighbors => false,
                Symbol::Field(slot) | Symbol::Neighbor(slot) => self
                    .fields
                    .get(slot.field.0)
                    .is_some_and(|field| slot.component < field.components),
                _ => true,
            };
            if !valid {
                return Err(Error::InvalidSymbol(format!(
                    "{symbol:?} is not defined in {region:?}"
                )));
            }
        }
        Ok(())
    }

    /// Compiles all terms, with their derivatives if `with_jacobian` is set.
    pub(crate) fn compile_kernels(&self, with_jacobian: bool) -> Result<Vec<Kernel>, Error> {
        let mut regions: Vec<Region> = Vec::new();
        for term in &self.terms {
            if !regions.contains(&term.region) {
                regions.push(term.region);
            }
        }
        regions
            .into_iter()
            .map(|region| {
                let mut graph = Graph::default();
                let mut tests: Vec<Slot> = Vec::new();
                let mut sums: Vec<Expr> = Vec::new();
                for term in self.terms.iter().filter(|term| term.region == region) {
                    match tests.iter().position(|&test| test == term.test) {
                        Some(index) => sums[index] = &sums[index] + &term.coefficient,
                        None => {
                            tests.push(term.test);
                            sums.push(term.coefficient.clone());
                        }
                    }
                }
                let residuals: Vec<NodeId> = sums.iter().map(|sum| graph.insert(sum)).collect();
                let mut outputs = residuals.clone();
                let mut jacobian = Vec::new();
                if with_jacobian {
                    for (index, &residual) in residuals.iter().enumerate() {
                        for symbol in graph.compile(&[residual]).symbols() {
                            let trial = match *symbol {
                                Symbol::Field(slot) => Trial {
                                    slot,
                                    neighbor: false,
                                },
                                Symbol::Neighbor(slot) => Trial {
                                    slot,
                                    neighbor: true,
                                },
                                _ => continue,
                            };
                            let derivative = graph.derivative(residual, *symbol);
                            if !graph.is_zero(derivative) {
                                jacobian.push((index, trial));
                                outputs.push(derivative);
                            }
                        }
                    }
                }
                let program = graph.compile(&outputs);
                self.check_symbols(&program, region)?;
                Ok(Kernel {
                    region,
                    program,
                    tests,
                    jacobian,
                })
            })
            .collect()
    }

    /// Creates a zero matrix with an entry for every coupling in the kernels.
    pub(crate) fn create_matrix(&self, kernels: &[Kernel]) -> CsrMatrix {
        // Row and column field, separately for columns that belong to a neighbor.
        let mut couplings: HashSet<(usize, usize)> = HashSet::new();
        let mut outer_couplings: HashSet<(usize, usize)> = HashSet::new();
        let mut inner_regions = Vec::new();
        // Facets of boundaries across which fields are connected.
        let mut crossings: HashMap<(usize, usize), usize> = HashMap::new();
        for kernel in kernels {
            let mut has_neighbors = false;
            for &(test, trial) in &kernel.jacobian {
                let pair = (kernel.tests[test].field.0, trial.slot.field.0);
                if trial.neighbor {
                    has_neighbors = true;
                    outer_couplings.insert(pair);
                } else {
                    couplings.insert(pair);
                }
            }
            match kernel.region {
                _ if !has_neighbors => {}
                Region::InnerFacets | Region::InnerFacetsOf(_) => inner_regions.push(kernel.region),
                region => {
                    for piece in self.pieces(region, true) {
                        if let (Some(facet), Some(neighbor)) = (piece.facet, piece.neighbor) {
                            crossings.insert((piece.cell, facet), neighbor);
                        }
                    }
                }
            }
        }
        let connected = |cell: usize, facet: usize| {
            let known = crossings.get(&(cell, facet)).copied();
            known.or_else(|| {
                let neighbor = self.mesh.neighbor(cell, facet)?;
                let domains = [cell, neighbor].map(|cell| self.mesh.cell_domain(cell));
                let is_inside = |region: &Region| match region {
                    Region::InnerFacetsOf(domain) => domains == [*domain; 2],
                    _ => true,
                };
                inner_regions.iter().any(is_inside).then_some(neighbor)
            })
        };
        let distant = self.distant_couplings();
        let size = self.dof_count();
        let mut row_starts = Vec::with_capacity(size + 1);
        row_starts.push(0);
        let mut columns: Vec<u32> = Vec::new();
        let mut dofs = Vec::new();
        for (row_field, data) in self.fields.iter().enumerate() {
            let mut node_cells = vec![Vec::new(); self.node_count(data)];
            for cell in 0..self.mesh.cell_count() {
                for local in 0..data.element.local_count(self.dimension()) {
                    node_cells[self.node(data, cell, local)].push(cell);
                }
            }
            for (node, cells) in node_cells.iter().enumerate() {
                // All unknowns of a node couple to the same columns.
                dofs.clear();
                if cells.is_empty() {
                    // Another node takes its place, see `Problem::unite`.
                    let first = data.offset + node * data.stride;
                    dofs.extend(first..first + data.stride);
                }
                for &cell in cells {
                    for (column_field, column_data) in self.fields.iter().enumerate() {
                        // The diagonal block is always present to hold constraint rows.
                        if row_field == column_field
                            || couplings.contains(&(row_field, column_field))
                        {
                            self.cell_dofs(column_data, cell, &mut dofs);
                        }
                        if outer_couplings.contains(&(row_field, column_field)) {
                            for facet in 0..=self.dimension() {
                                if let Some(neighbor) = connected(cell, facet) {
                                    self.cell_dofs(column_data, neighbor, &mut dofs);
                                }
                            }
                        }
                    }
                }
                let first = data.offset + node * data.stride;
                for group in &distant {
                    if group.binary_search(&first).is_ok() {
                        dofs.extend(group);
                    }
                }
                dofs.sort_unstable();
                dofs.dedup();
                for _ in 0..data.stride {
                    columns.extend(
                        dofs.iter()
                            .map(|&dof| u32::try_from(dof).expect("too many degrees of freedom")),
                    );
                    row_starts.push(columns.len());
                }
            }
        }
        CsrMatrix::from_pattern(row_starts, columns)
    }

    /// Polynomial degree integrated exactly in the assembly.
    pub(crate) fn quadrature_degree(&self) -> usize {
        let largest = self.fields.iter().map(|f| f.element.degree()).max();
        2 * largest.unwrap_or(1) + self.extra_degree
    }

    /// Cells or facets of a region, optionally with the cells beyond a boundary.
    fn pieces(&self, region: Region, with_neighbors: bool) -> Vec<Piece> {
        let beyond = |cell: usize, facet: usize| {
            let neighbor = self.mesh.neighbor(cell, facet);
            neighbor.filter(|_| with_neighbors)
        };
        let cells = 0..self.mesh.cell_count();
        let whole = |cell| Piece {
            cell,
            facet: None,
            neighbor: None,
        };
        match region {
            Region::Volume => cells.map(whole).collect(),
            Region::Domain(domain) => cells
                .filter(|&cell| self.mesh.cell_domain(cell) == domain)
                .map(whole)
                .collect(),
            Region::Boundary(boundary) => self
                .mesh
                .boundary_facets()
                .iter()
                .filter(|facet| facet.boundary == boundary)
                .map(|facet| Piece {
                    cell: facet.cell,
                    facet: Some(facet.facet),
                    neighbor: beyond(facet.cell, facet.facet),
                })
                .collect(),
            Region::Side(boundary, domain) => self
                .mesh
                .boundary_facets()
                .iter()
                .filter(|facet| facet.boundary == boundary)
                .flat_map(|facet| self.mesh.facet_sides(facet))
                .filter(|&(cell, _)| self.mesh.cell_domain(cell) == domain)
                .map(|(cell, facet)| Piece {
                    cell,
                    facet: Some(facet),
                    neighbor: beyond(cell, facet),
                })
                .collect(),
            Region::InnerFacets => cells.flat_map(|cell| self.inner_facets(cell)).collect(),
            Region::InnerFacetsOf(domain) => {
                let is_inside = |cell: usize| self.mesh.cell_domain(cell) == domain;
                cells
                    .filter(|&cell| is_inside(cell))
                    .flat_map(|cell| self.inner_facets(cell))
                    .filter(|piece| piece.neighbor.is_some_and(is_inside))
                    .collect()
            }
        }
    }

    fn inner_facets(&self, cell: usize) -> impl Iterator<Item = Piece> {
        (0..=self.dimension()).filter_map(move |facet| {
            Some(Piece {
                cell,
                facet: Some(facet),
                neighbor: Some(self.mesh.neighbor(cell, facet)?),
            })
        })
    }

    /// Reference coordinates in a neighbor for a point on the common facet.
    fn across(&self, cell: usize, tables: &Tables, neighbor: usize) -> Point {
        let own = self.mesh.cell_vertices(cell);
        let mut reference = [0.0; 3];
        let others = self.mesh.cell_vertices(neighbor)[1..].iter();
        for (coordinate, vertex) in reference.iter_mut().zip(others) {
            if let Some(local) = own.iter().position(|other| other == vertex) {
                *coordinate = tables.linear[0][local];
            }
        }
        reference
    }

    pub(crate) fn rules(&self, region: Region, degree: usize, curved_degree: usize) -> Rules {
        let points = |degree| reference_points(&self.mesh, region, degree);
        Rules {
            straight: points(degree),
            curved: if self.mesh.is_curved() {
                points(curved_degree)
            } else {
                Vec::new()
            },
        }
    }

    /// Calls `visit` with the integration weight at each quadrature point of a piece.
    pub(crate) fn visit_points(
        &self,
        piece: Piece,
        is_boundary: bool,
        rules: &Rules,
        side: &mut Side,
        neighbor: &mut Option<Side>,
        mut visit: impl FnMut(f64, &Location, &Side, Option<&Side>),
    ) {
        let dimension = self.dimension();
        let mut cell_size = side.shape.size();
        if let Some(neighbor) = neighbor.as_ref().filter(|_| is_boundary) {
            // Both sides of an interface have to agree.
            cell_size = cell_size.min(neighbor.shape.size());
        }
        let points = match side.shape.bends {
            None => &rules.straight,
            Some(_) => &rules.curved,
        };
        for point in &points[piece.facet.unwrap_or(0)] {
            let (position, geometry) = side.shape.at(point.position, &point.tables);
            let tables = geometry.physical_tables(&point.tables);
            let (normal, measure) = match piece.facet {
                None => ([f64::NAN; 3], geometry.determinant),
                Some(facet) => {
                    // The barycentric coordinate that is zero on the facet grows
                    // against the normal. Weights refer to the reference simplex
                    // of the facet, whose size is that of the cell times the slope.
                    let gradient = [1, 2, 3].map(|row| tables.linear[row][facet]);
                    let slope = dot(gradient, gradient).sqrt();
                    let normal = gradient.map(|x| -x / slope);
                    (normal, geometry.determinant * slope)
                }
            };
            side.tables = tables;
            if let Some(neighbor) = neighbor {
                let reference = self.across(side.cell, &point.tables, neighbor.cell);
                let tables = Tables::reference(dimension, reference);
                let (_, geometry) = neighbor.shape.at(reference, &tables);
                neighbor.tables = geometry.physical_tables(&tables);
            }
            let circumference = match self.coordinates {
                Coordinates::Cartesian => 1.0,
                Coordinates::Axisymmetric => std::f64::consts::TAU * position[0],
            };
            let location = Location {
                position,
                normal,
                cell_size,
            };
            let weight = point.weight * measure * circumference;
            visit(weight, &location, side, neighbor.as_ref());
        }
    }

    /// Computes the contribution of one piece to the residual and Jacobian.
    fn contribution(&self, job: &Job<'_>, piece: Piece, scratch: &mut Scratch) -> Contribution {
        let (kernel, layout) = (job.kernel, job.layout);
        let mut side = self.side(piece.cell);
        let mut neighbor = piece.neighbor.map(|cell| self.side(cell));
        let rows = side.dofs.clone();
        let mut columns = Vec::new();
        if job.with_matrix {
            columns.clone_from(&rows);
            columns.extend(neighbor.iter().flat_map(|n| &n.dofs));
        }
        let width = columns.len();
        let mut result = Contribution {
            residual: vec![0.0; layout.size],
            magnitudes: vec![0.0; layout.size],
            matrix: vec![0.0; layout.size * width],
            rows,
            columns,
        };
        let Scratch {
            inputs,
            registers,
            outputs,
        } = scratch;
        outputs.resize(kernel.tests.len() + kernel.jacobian.len(), 0.0);
        let is_boundary = matches!(kernel.region, Region::Boundary(_) | Region::Side(..));
        self.visit_points(
            piece,
            is_boundary,
            &job.points,
            &mut side,
            &mut neighbor,
            |weight, location, side, neighbor| {
                self.gather_inputs(
                    &kernel.program,
                    layout,
                    location,
                    (side, neighbor),
                    job.state,
                    inputs,
                );
                kernel.program.evaluate(inputs, registers, outputs);
                let (coefficients, derivatives) = outputs.split_at(kernel.tests.len());
                let tests: Vec<_> = kernel
                    .tests
                    .iter()
                    .map(|&test| self.basis(layout, side, test))
                    .collect();
                for ((basis, first, stride, count), coefficient) in tests.iter().zip(coefficients) {
                    for i in 0..*count {
                        let contribution = weight * coefficient * basis[i];
                        result.residual[first + i * stride] += contribution;
                        result.magnitudes[first + i * stride] += contribution.abs();
                    }
                }
                if !job.with_matrix {
                    return;
                }
                for (&(test, trial), derivative) in kernel.jacobian.iter().zip(derivatives) {
                    if *derivative == 0.0 {
                        continue;
                    }
                    let source = match neighbor {
                        Some(neighbor) if trial.neighbor => neighbor,
                        _ => side,
                    };
                    let (values, trial_first, trial_stride, trial_count) =
                        self.basis(layout, source, trial.slot);
                    let offset = if trial.neighbor { layout.size } else { 0 };
                    let chain = if trial.slot.part.is_rate() {
                        job.rate_factors[trial.slot.field.0]
                    } else {
                        1.0
                    };
                    let (basis, first, stride, count) = &tests[test];
                    for (i, test_value) in basis[..*count].iter().enumerate() {
                        let factor = weight * derivative * chain * test_value;
                        let start = (first + i * stride) * width + offset + trial_first;
                        for (j, value) in values[..trial_count].iter().enumerate() {
                            result.matrix[start + j * trial_stride] += factor * value;
                        }
                    }
                }
            },
        );
        result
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
        let mut residual = Residual {
            values: vec![0.0; self.dof_count()],
            magnitudes: vec![0.0; self.dof_count()],
        };
        let layout = self.layout();
        let degree = self.quadrature_degree();
        let threads = thread_count();
        for kernel in kernels {
            let with_matrix = matrix.is_some() && !kernel.jacobian.is_empty();
            let job = Job {
                kernel,
                points: self.rules(kernel.region, degree, degree + 2),
                layout: &layout,
                state,
                rate_factors,
                with_matrix,
            };
            let process = |pieces: &[Piece]| -> Vec<Contribution> {
                let mut scratch = Scratch::default();
                pieces
                    .iter()
                    .map(|&piece| self.contribution(&job, piece, &mut scratch))
                    .collect()
            };
            let pieces = self.pieces(kernel.region, uses_neighbors(&kernel.program));
            for batch in pieces.chunks(BATCH * threads) {
                let results: Vec<Vec<Contribution>> = if batch.len() < BATCH / 4 {
                    vec![process(batch)]
                } else {
                    thread::scope(|scope| {
                        let handles: Vec<_> = batch
                            .chunks(batch.len().div_ceil(threads))
                            .map(|chunk| scope.spawn(|| process(chunk)))
                            .collect();
                        handles
                            .into_iter()
                            .map(|handle| handle.join().expect("evaluation does not panic"))
                            .collect()
                    })
                };
                for contribution in results.iter().flatten() {
                    for (i, &row) in contribution.rows.iter().enumerate() {
                        residual.values[row] += contribution.residual[i];
                        residual.magnitudes[row] += contribution.magnitudes[i];
                    }
                }
                if !with_matrix {
                    continue;
                }
                if let Some(matrix) = matrix.as_deref_mut() {
                    scatter(
                        matrix,
                        &results,
                        if batch.len() < BATCH / 4 { 1 } else { threads },
                    );
                }
            }
        }
        self.add_distant_sources(state, &mut residual, matrix);
        residual
    }

    /// What the constraints of a field supply through a boundary in total.
    ///
    /// This is the force on a body for a displacement or velocity and the heat
    /// flowing in for a temperature. It is balanced exactly with all other
    /// contributions and more accurate than an integral of derivatives.
    pub fn reaction(
        &self,
        state: &State,
        field: Field,
        component: usize,
        boundary: BoundaryId,
    ) -> Result<f64, Error> {
        assert!(component < field.components());
        let kernels = self.compile_kernels(false)?;
        let residual = self.assemble(&kernels, state, &self.no_rates(), None);
        let data = self.data(field);
        Ok(self
            .boundary_nodes(data, boundary)
            .into_iter()
            .map(|node| residual.values[data.offset + node * data.stride + component])
            .sum())
    }

    fn compile_single(&self, expr: &Expr, region: Region) -> Result<Program, Error> {
        let mut graph = Graph::default();
        let root = graph.insert(expr);
        let program = graph.compile(&[root]);
        self.check_symbols(&program, region)?;
        Ok(program)
    }

    /// Integrates an expression over a region for a given state.
    ///
    /// Polynomials up to `degree` in the coordinates are integrated exactly, except
    /// over curved facets, where the error is tiny.
    pub fn integrate(
        &self,
        state: &State,
        region: Region,
        integrand: &Expr,
        degree: usize,
    ) -> Result<f64, Error> {
        let parts = self.integrals(state, region, integrand, degree)?;
        Ok(parts.into_iter().map(|(_, value)| value).sum())
    }

    /// The parts of an integral like that of [`Problem::integrate`], each with its cell.
    pub(crate) fn integrals(
        &self,
        state: &State,
        region: Region,
        integrand: &Expr,
        degree: usize,
    ) -> Result<Vec<(usize, f64)>, Error> {
        let program = self.compile_single(integrand, region)?;
        let layout = self.layout();
        let points = self.rules(region, degree, 2 * degree + self.dimension());
        let (mut inputs, mut registers) = (Vec::new(), Vec::new());
        let mut parts = Vec::new();
        let is_boundary = matches!(region, Region::Boundary(_) | Region::Side(..));
        for piece in self.pieces(region, uses_neighbors(&program)) {
            let mut total = 0.0;
            let mut side = self.side(piece.cell);
            let mut neighbor = piece.neighbor.map(|cell| self.side(cell));
            self.visit_points(
                piece,
                is_boundary,
                &points,
                &mut side,
                &mut neighbor,
                |weight, location, side, neighbor| {
                    let sides = (side, neighbor);
                    self.gather_inputs(&program, &layout, location, sides, state, &mut inputs);
                    let mut value = [0.0];
                    program.evaluate(&inputs, &mut registers, &mut value);
                    total += weight * value[0];
                },
            );
            parts.push((piece.cell, total));
        }
        Ok(parts)
    }

    /// Integrates a flux through a closed surface around some domains, from outside to
    /// inside.
    ///
    /// The flux must have no sources next to the domains. It is averaged over the layer
    /// of cells that surrounds them, which is much more accurate than its values at
    /// the surface. `flux` has one component per axis and `degree` is as for
    /// [`Problem::integrate`].
    pub fn integrate_around(
        &self,
        state: &State,
        domains: &[weakform_mesh::DomainId],
        flux: &[Expr],
        degree: usize,
    ) -> Result<f64, Error> {
        let region = Region::Volume;
        let mut graph = Graph::default();
        let outputs: Vec<NodeId> = flux.iter().map(|expr| graph.insert(expr)).collect();
        let program = graph.compile(&outputs);
        self.check_symbols(&program, region)?;
        let layout = self.layout();
        let points = self.rules(region, degree, 2 * degree + self.dimension());
        let is_inside = |cell: usize| domains.contains(&self.mesh.cell_domain(cell));
        let mut is_touched = vec![false; self.mesh.vertices().len()];
        for cell in (0..self.mesh.cell_count()).filter(|&cell| is_inside(cell)) {
            for &vertex in self.mesh.cell_vertices(cell) {
                is_touched[vertex] = true;
            }
        }
        let (mut inputs, mut registers) = (Vec::new(), Vec::new());
        let mut values = vec![0.0; flux.len()];
        let mut total = 0.0;
        for piece in self.pieces(region, false) {
            let vertices = self.mesh.cell_vertices(piece.cell);
            if is_inside(piece.cell) || vertices.iter().all(|&vertex| !is_touched[vertex]) {
                continue;
            }
            let mut side = self.side(piece.cell);
            self.visit_points(
                piece,
                false,
                &points,
                &mut side,
                &mut None,
                |weight, location, side, neighbor| {
                    // A function that falls from 1 to 0 across the layer.
                    let slopes = |axis: usize| -> f64 {
                        let touched = (0..vertices.len()).filter(|&v| is_touched[vertices[v]]);
                        touched.map(|v| side.tables.linear[axis + 1][v]).sum()
                    };
                    let sides = (side, neighbor);
                    self.gather_inputs(&program, &layout, location, sides, state, &mut inputs);
                    program.evaluate(&inputs, &mut registers, &mut values);
                    let along = values.iter().enumerate();
                    let along: f64 = along.map(|(axis, value)| value * slopes(axis)).sum();
                    total -= weight * along;
                },
            );
        }
        Ok(total)
    }

    /// Evaluates an expression at all vertices and edge midpoints.
    ///
    /// Quantities that jump between cells are averaged over the adjacent cells,
    /// weighted by their size. Only cells of `region` are considered; the result
    /// is NaN at points outside of it.
    ///
    /// # Panics
    /// If the region does not consist of cells.
    pub fn nodal_average(
        &self,
        state: &State,
        region: Region,
        expr: &Expr,
    ) -> Result<Vec<f64>, Error> {
        let mut results = self.nodal_averages(state, region, std::slice::from_ref(expr))?;
        Ok(results.pop().expect("there is one result per expression"))
    }

    /// Computes several quantities at once, see [`Problem::nodal_average`].
    ///
    /// # Panics
    /// If the region does not consist of cells.
    pub fn nodal_averages(
        &self,
        state: &State,
        region: Region,
        exprs: &[Expr],
    ) -> Result<Vec<Vec<f64>>, Error> {
        assert!(
            matches!(region, Region::Volume | Region::Domain(_)),
            "values are averaged over cells"
        );
        let mut graph = Graph::default();
        let roots: Vec<NodeId> = exprs.iter().map(|expr| graph.insert(expr)).collect();
        let program = graph.compile(&roots);
        self.check_symbols(&program, region)?;
        let layout = self.layout();
        let dimension = self.dimension();
        // Expressions may contain a division by the distance from the axis, so
        // points are moved slightly into the cells there.
        let shift = match self.coordinates {
            Coordinates::Cartesian => 0.0,
            Coordinates::Axisymmetric => 1e-7,
        };
        let points: Vec<(Point, Tables)> = reference_nodes(dimension)
            .into_iter()
            .map(|node| {
                let mut point = [0.0; 3];
                for i in 0..dimension {
                    point[i] = node[i] + shift * (1.0 / (dimension + 1) as f64 - node[i]);
                }
                (point, Tables::reference(dimension, point))
            })
            .collect();
        let compute = |pieces: &[Piece]| -> Vec<f64> {
            let mut results = Vec::with_capacity(pieces.len() * points.len() * exprs.len());
            let mut values = vec![0.0; exprs.len()];
            let (mut inputs, mut registers) = (Vec::new(), Vec::new());
            for piece in pieces {
                let mut side = self.side(piece.cell);
                for (point, tables) in &points {
                    let (position, geometry) = side.shape.at(*point, tables);
                    let location = Location {
                        position,
                        normal: [f64::NAN; 3],
                        cell_size: side.shape.size(),
                    };
                    side.tables = geometry.physical_tables(tables);
                    let sides = (&side, None);
                    self.gather_inputs(&program, &layout, &location, sides, state, &mut inputs);
                    program.evaluate(&inputs, &mut registers, &mut values);
                    results.extend_from_slice(&values);
                }
            }
            results
        };
        let count = Element::Quadratic.node_count(&self.mesh);
        let mut sums = vec![vec![0.0; count]; exprs.len()];
        let mut weights = vec![0.0; count];
        let pieces = self.pieces(region, false);
        let threads = if pieces.len() < BATCH {
            1
        } else {
            thread_count()
        };
        let length = pieces.len().div_ceil(threads).max(1);
        thread::scope(|scope| {
            let parts: Vec<_> = pieces
                .chunks(length)
                .map(|part| (part, scope.spawn(|| compute(part))))
                .collect();
            for (part, handle) in parts {
                let values = handle.join().expect("evaluations do not panic");
                let mut values = values.chunks_exact(exprs.len().max(1));
                for piece in part {
                    let size = Shape::new(&self.mesh, piece.cell).straight.determinant;
                    for local in 0..points.len() {
                        let node = Element::Quadratic.node(&self.mesh, piece.cell, local);
                        weights[node] += size;
                        let values = values.next().unwrap_or_default();
                        for (sum, value) in sums.iter_mut().zip(values) {
                            sum[node] += size * value;
                        }
                    }
                }
            }
        });
        for sum in &mut sums {
            for (sum, weight) in sum.iter_mut().zip(&weights) {
                *sum /= weight;
            }
        }
        Ok(sums)
    }

    /// Evaluates an expression at a position, or returns `None` outside the mesh.
    pub fn evaluate(
        &self,
        state: &State,
        expr: &Expr,
        position: Point,
    ) -> Result<Option<f64>, Error> {
        let values = self.evaluate_at(state, std::slice::from_ref(expr), &[position])?;
        Ok(values[0].as_ref().map(|values| values[0]))
    }

    /// Evaluates formulas at several positions, which is faster than one by one if
    /// they are close to each other.
    pub fn evaluate_at(
        &self,
        state: &State,
        exprs: &[Expr],
        positions: &[Point],
    ) -> Result<Vec<Option<Vec<f64>>>, Error> {
        let programs = exprs.iter();
        let programs = programs.map(|expr| self.compile_single(expr, Region::Volume));
        let programs: Vec<Program> = programs.collect::<Result<_, _>>()?;
        let dimension = self.dimension();
        let layout = self.layout();
        let (mut inputs, mut registers) = (Vec::new(), Vec::new());
        let mut last = None;
        let mut results = Vec::new();
        for &position in positions {
            let Some(cell) = self.cell_at(position, last) else {
                results.push(None);
                continue;
            };
            last = Some(cell);
            let mut side = self.side(cell);
            let reference = side.shape.unmap(position);
            let tables = Tables::reference(dimension, reference);
            let (_, geometry) = side.shape.at(reference, &tables);
            side.tables = geometry.physical_tables(&tables);
            let location = Location {
                position,
                normal: [f64::NAN; 3],
                cell_size: side.shape.size(),
            };
            let mut values = Vec::new();
            for program in &programs {
                let sides = (&side, None);
                self.gather_inputs(program, &layout, &location, sides, state, &mut inputs);
                let mut value = [0.0];
                program.evaluate(&inputs, &mut registers, &mut value);
                values.push(value[0]);
            }
            results.push(Some(values));
        }
        Ok(results)
    }

    /// The cell that contains a position. `guess` is tried first.
    fn cell_at(&self, position: Point, guess: Option<usize>) -> Option<usize> {
        // Positions on the surface may lie outside by rounding, and those on
        // round parts because the curved sides of cells are not exactly there.
        let tolerance = if self.mesh.is_curved() { 1e-3 } else { 1e-9 };
        let dimension = self.dimension();
        // The smallest barycentric coordinate is negative outside a cell.
        let depth = |cell: usize| {
            let reference = Shape::new(&self.mesh, cell).unmap(position);
            let rest = 1.0 - reference[..dimension].iter().sum::<f64>();
            reference[..dimension].iter().copied().fold(rest, f64::min)
        };
        if let Some(guess) = guess.filter(|&guess| depth(guess) > 0.0) {
            return Some(guess);
        }
        let (mut best, mut cell) = (f64::NEG_INFINITY, 0);
        for candidate in 0..self.mesh.cell_count() {
            let value = depth(candidate);
            if value > best {
                (best, cell) = (value, candidate);
            }
        }
        if best < -tolerance || position[dimension..].iter().any(|&x| x != 0.0) {
            return None;
        }
        Some(cell)
    }
}

/// Adds local matrices to the global one.
///
/// Every thread is responsible for a block of rows, so no locks are needed and
/// the order of additions does not depend on the number of threads.
fn scatter(matrix: &mut CsrMatrix, results: &[Vec<Contribution>], threads: usize) {
    thread::scope(|scope| {
        let mut blocks = matrix.row_blocks(threads);
        let last = blocks.pop();
        let add = |mut block: weakform_linalg::RowBlock<'_>| {
            let rows = block.rows();
            for contribution in results.iter().flatten() {
                let width = contribution.columns.len();
                for (i, row) in contribution.rows.iter().enumerate() {
                    if rows.contains(row) {
                        let values = &contribution.matrix[i * width..(i + 1) * width];
                        block.add(*row, &contribution.columns, values);
                    }
                }
            }
        };
        for block in blocks {
            scope.spawn(move || add(block));
        }
        last.into_iter().for_each(add);
    });
}
