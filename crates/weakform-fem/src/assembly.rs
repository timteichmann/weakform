//! Evaluation and assembly of integrals over the mesh.

use std::borrow::Cow;
use std::collections::{BTreeSet, HashMap, HashSet};
use std::sync::{Arc, Mutex, OnceLock};

use weakform_geometry::vector::{cross, dot, sub};
use weakform_kernels::map;
use weakform_linalg::CsrMatrix;
use weakform_mesh::{BoundaryId, CellTree, Mesh, Point, facet_vertices};
use weakform_symbolic::{Expr, Graph, NodeId, Part, Program, Slot, Symbol};

use crate::basis::{Element, MAX_FUNCTIONS, MAX_NODES, Table, Tables, reference_nodes};
use crate::batch::{GROUP, Worker};
use crate::control::ControlVolumes;
use crate::harmonic::momentary;
use crate::meeting::Meetings;
use crate::problem::{Coordinates, FieldData, Term};
use crate::samples::Spread;
use crate::{Error, Field, Problem, Region, State, quadrature};

/// How far quantities on the axis of symmetry are evaluated beside it, compared to the cell.
const AXIS_DISTANCE: f64 = 1e-7;

/// Where the trial function of a Jacobian coefficient lives.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct Trial {
    pub slot: Slot,
    pub neighbor: bool,
}

/// Terms over one region, compiled for assembly.
pub(crate) struct Kernel {
    pub region: Region,
    /// Evaluates the residual coefficients followed by the Jacobian coefficients.
    pub program: Program,
    pub tests: Vec<Slot>,
    /// Index into `tests` and trial function of each Jacobian coefficient.
    pub jacobian: Vec<(usize, Trial)>,
    /// The same for [`Part::Ahead`], whose outputs follow those of the Jacobian.
    pub ahead: Vec<(usize, Trial)>,
    /// For [`Symbol::Exchange`]: a flux in the cells, with one component per axis.
    pub exchanges: Vec<(Slot, Program)>,
    /// Whether the Jacobian is the same for all values of the fields.
    pub is_linear: bool,
    /// Whether the terms are integrated at the points of [`Element::Samples`].
    pub is_sampled: bool,
    /// Set if the region consists of control volumes or of the faces between them.
    pub volumes: Option<Arc<ControlVolumes>>,
    /// See [`Self::rules`].
    rules: OnceLock<Rules>,
    /// The cells or facets, unless they depend on the state.
    pub pieces: OnceLock<Vec<Piece>>,
    /// Buffers that all kernels of a problem share.
    pub workers: Arc<Mutex<Vec<Worker>>>,
}

impl Kernel {
    /// The quadrature points, which are found when they are needed for the first time.
    pub fn rules(&self, problem: &Problem) -> &Rules {
        let find = || match self.is_sampled {
            true => problem.sampled_rules(self.region),
            false => problem.assembly_rules(self.region),
        };
        self.rules.get_or_init(find)
    }

    /// Number of values that the program computes.
    pub fn output_count(&self) -> usize {
        self.tests.len() + self.jacobian.len() + self.ahead.len()
    }

    /// Whether the Jacobian neglects something: how derivatives in control volumes, or what
    /// passes between them, depend on neighbors.
    pub fn leaves_out(&self) -> bool {
        let is_unknown = |symbol: &Symbol| match symbol {
            Symbol::Field(slot) | Symbol::Neighbor(slot) => {
                !matches!(slot.part, Part::Value | Part::Rate)
            }
            Symbol::Exchange(_) | Symbol::Moved(_) => true,
            _ => false,
        };
        self.volumes.is_some() && self.program.symbols().iter().any(is_unknown)
    }

    /// Whether something depends on the rates of the fields.
    pub fn uses_rates(&self) -> bool {
        let is_rate = |symbol: &Symbol| match symbol {
            Symbol::Field(slot) | Symbol::Neighbor(slot) => slot.part.is_rate(),
            _ => false,
        };
        self.program.symbols().iter().any(is_rate)
    }
}

/// Whether a program uses fields on the other side of facets.
pub(crate) fn uses_neighbors(program: &Program) -> bool {
    let is_neighbor =
        |symbol: &Symbol| matches!(symbol, Symbol::Neighbor(_) | Symbol::NeighborDomain(_));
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
    pub inverse: [Point; 3],
    pub determinant: f64,
}

impl Geometry {
    pub(crate) fn new([a, b, c, d]: [Point; 4]) -> Self {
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

    pub(crate) fn unmap(&self, position: Point) -> Point {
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

    /// The physical gradient of a function with these derivatives along the reference axes.
    fn gradient(&self, slopes: Point) -> Point {
        std::array::from_fn(|i| (0..3).map(|d| self.inverse[d][i] * slopes[d]).sum())
    }

    /// Values of a basis function table for the derivative along a physical axis.
    pub(crate) fn derivatives(&self, reference: &Table, axis: usize, values: &mut [f64]) {
        let factors = self.inverse.map(|row| row[axis]);
        for (n, value) in values.iter_mut().enumerate() {
            *value = factors[0] * reference[1][n]
                + factors[1] * reference[2][n]
                + factors[2] * reference[3][n];
        }
    }

    pub(crate) fn physical_tables(&self, reference: &Tables) -> Tables {
        Tables {
            linear: self.physical(&reference.linear),
            quadratic: self.physical(&reference.quadratic),
            facet: reference.facet,
            sample: reference.sample,
        }
    }
}

/// The volume of a cell with straight sides, and the gradients of the linear functions of its
/// corners.
pub(crate) fn volume_and_slopes(cell: &Geometry, dimension: usize) -> (f64, [Point; 4]) {
    let mut slopes = [[0.0; 3]; 4];
    for (d, slope) in cell.inverse[..dimension].iter().enumerate() {
        slopes[d + 1] = *slope;
        (0..3).for_each(|i| slopes[0][i] -= slope[i]);
    }
    let parts = [1.0, 1.0, 2.0, 6.0][dimension];
    (cell.determinant / parts, slopes)
}

/// The map from the reference cell at one point with its basis functions there.
pub(crate) struct LocalMap<'a> {
    pub geometry: &'a Geometry,
    pub tables: &'a Tables,
}

/// The map from the reference simplex to a cell, which may have curved sides.
#[derive(Clone)]
pub(crate) struct Shape {
    dimension: usize,
    is_surface: bool,
    bend: f64,
    straight: Geometry,
    bends: Option<[Point; 6]>,
}

impl Shape {
    pub(crate) fn new(mesh: &Mesh, cell: usize) -> Self {
        Shape {
            bend: mesh.cell_bend(cell),
            ..Self::outline(mesh, cell)
        }
    }

    /// Everything but the curvature, which takes longer.
    fn outline(mesh: &Mesh, cell: usize) -> Self {
        Shape {
            dimension: mesh.dimension(),
            is_surface: mesh.is_surface(),
            bend: f64::NAN,
            straight: Geometry::new(mesh.cell_points(cell)),
            bends: mesh.cell_bends(cell),
        }
    }

    /// The normal of a surface in space.
    pub(crate) fn normal(&self, geometry: &Geometry) -> Point {
        if self.is_surface {
            geometry.columns[2]
        } else {
            [f64::NAN; 3]
        }
    }

    /// See [`crate::cell_bend`].
    pub(crate) fn bend(&self) -> f64 {
        self.bend
    }

    /// See [`crate::cell_axis`].
    pub(crate) fn axes(&self, geometry: &Geometry) -> [Point; 2] {
        if !self.is_surface {
            return [[f64::NAN; 3]; 2];
        }
        let [along, _, normal] = self.straight.columns;
        let length = dot(along, along).sqrt();
        let first = along.map(|x| x / length);
        self.carried(geometry, [first, cross(normal, first)])
    }

    /// Where directions in the straight cell point to in the one with bent sides.
    fn carried(&self, geometry: &Geometry, directions: [Point; 2]) -> [Point; 2] {
        directions.map(|direction| {
            let reference = self.straight.inverse.map(|row| dot(row, direction));
            geometry.along(reference)
        })
    }

    /// The length of a side of a cube that is as large as the cell, up to a factor.
    pub(crate) fn size(&self) -> f64 {
        self.straight.determinant.powf(1.0 / self.dimension as f64)
    }

    /// The slopes along each axis of the coordinates if they are interpolated between the
    /// corners, as [`crate::corner_slope`] explains.
    pub(crate) fn corner_slopes(&self, geometry: &Geometry) -> [Point; 3] {
        if self.bends.is_none() {
            return [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
        }
        let mut slopes = [[0.0; 3]; 3];
        let columns = self.straight.columns[..self.dimension].iter();
        for (column, inverse) in columns.zip(&geometry.inverse) {
            for (row, along) in slopes.iter_mut().zip(inverse) {
                for (slope, x) in row.iter_mut().zip(column) {
                    *slope += along * x;
                }
            }
        }
        slopes
    }

    /// Describes the size along all axes, as [`crate::cell_metric`] explains.
    pub(crate) fn metric(&self) -> [Point; 3] {
        let slopes = &self.straight.inverse[..self.dimension];
        // The coordinates that are one at a corner and zero on the opposite side.
        let first: Point = std::array::from_fn(|i| -slopes.iter().map(|s| s[i]).sum::<f64>());
        let all = || slopes.iter().chain(std::iter::once(&first));
        std::array::from_fn(|i| {
            std::array::from_fn(|j| 2.0 * all().map(|s| s[i] * s[j]).sum::<f64>())
        })
    }

    /// The volume of the cell without its bends, and the gradients of the linear
    /// functions of its corners.
    pub(crate) fn volume_and_slopes(&self) -> (f64, [Point; 4]) {
        volume_and_slopes(&self.straight, self.dimension)
    }

    pub(crate) fn is_curved(&self) -> bool {
        self.bends.is_some()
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
        if self.is_surface {
            let normal = cross(columns[0], columns[1]);
            let length = dot(normal, normal).sqrt();
            columns[2] = normal.map(|x| x / length);
        }
        let geometry = Geometry::from_columns(position, columns);
        (position, Cow::Owned(geometry))
    }

    /// The reference coordinates of a position.
    ///
    /// Very far outside of curved cells the result is that of the straight cell. Sides of thin
    /// cells at round walls may be bent by many times their height.
    pub(crate) fn unmap(&self, position: Point) -> Point {
        let start = self.straight.unmap(position);
        let far = |point: Point| point.iter().any(|x| !(-100.0..=100.0).contains(x));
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
#[derive(Clone)]
pub(crate) struct Side {
    pub cell: usize,
    pub shape: Shape,
    /// Degrees of freedom of all fields.
    pub dofs: Vec<usize>,
    pub tables: Tables,
}

impl Side {
    /// Chooses the point at which fields are evaluated by its basis functions.
    pub(crate) fn set_tables(&mut self, tables: Tables) {
        self.tables = tables;
    }
}

/// A point of the reference cell with precomputed basis functions.
pub(crate) struct ReferencePoint {
    pub position: Point,
    pub weight: f64,
    pub tables: Tables,
}

/// A cell, or one of its facets, that is integrated over.
#[derive(Clone)]
pub(crate) struct Piece {
    pub cell: usize,
    pub facet: Option<usize>,
    pub neighbor: Option<usize>,
    /// Given if the piece is the part of a facet that meets a cell of another body, or that of
    /// a cell where another one lies at the same place.
    pub touch: Option<Touch>,
}

impl Piece {
    /// The same part of a facet for the cell of the other body.
    pub fn seen_from_neighbor(&self) -> Piece {
        let touch = self.touch.as_ref().map(|touch| Touch {
            points: touch.points.clone(),
            own: touch.own.clone(),
            seam: touch.seam,
            is_opposite: !touch.is_opposite,
        });
        Piece {
            cell: self.neighbor.expect("something is on the other side"),
            neighbor: Some(self.cell),
            touch,
            ..*self
        }
    }
}

/// A quadrature point of a facet and what it meets.
#[derive(Clone, Copy)]
pub(crate) struct TouchingPoint {
    /// The index of the point among those of the facet.
    pub index: usize,
    /// The place in the reference cell of the other body.
    pub place: Point,
    /// The facet of that cell, if surfaces meet.
    pub facet: usize,
}

/// The surface of domains that have a mesh of their own, see [`Problem::add_seam`].
#[derive(Clone, Copy)]
pub(crate) struct Seam {
    /// Whether the points are vertices, as in [`Region::VolumeSides`].
    pub is_at_vertices: bool,
}

/// Quadrature points on the surface of a body that meets another one.
#[derive(Clone)]
pub(crate) struct Touch {
    pub points: Vec<TouchingPoint>,
    /// The points on the facet, if they are not those of the usual rule.
    pub own: Option<Arc<Vec<ReferencePoint>>>,
    /// Given if both surfaces are the same one with two meshes.
    pub seam: Option<Seam>,
    /// Whether the piece is the cell of the other body. The facet always belongs to the
    /// surface with the points.
    pub is_opposite: bool,
}

/// The normal of a facet, with the slope of the barycentric coordinate that is zero on it.
pub(crate) fn facet_normal(geometry: &Geometry, tables: &Tables, facet: usize) -> (Point, f64) {
    // The coordinate grows against the normal.
    let slopes = [1, 2, 3].map(|row| tables.linear[row][facet]);
    let gradient = geometry.gradient(slopes);
    let slope = dot(gradient, gradient).sqrt();
    (gradient.map(|x| -x / slope), slope)
}

/// A quadrature point of a cell or facet in the initial shape.
struct Mapped<'a> {
    position: Point,
    geometry: Cow<'a, Geometry>,
    normal: Point,
    /// Includes the circumference for axial symmetry.
    weight: f64,
}

/// Quantities at the current evaluation point besides the fields.
pub(crate) struct Location {
    pub position: Point,
    pub normal: Point,
    /// The way to the point on the other side if it is at another place.
    pub offset: Point,
    /// The normal of the second surface where two bodies meet, as seen from its body.
    pub second_normal: Point,
    pub cell_size: f64,
    /// These describe the cell of a surface, or a facet on which fields live.
    pub surface_size: f64,
    pub cell_bend: f64,
    pub cell_axes: [Point; 2],
    /// The slopes along each axis of coordinates between the corners of the cell.
    pub corner_slopes: [Point; 3],
}

/// Position of the degrees of freedom of each field within those of a cell.
pub(crate) struct Layout {
    pub offsets: Vec<usize>,
    pub size: usize,
}

/// Residual vector and scale information produced by assembly.
pub(crate) struct Residual {
    pub values: Vec<f64>,
    /// Sum of the magnitudes of all contributions to each entry.
    pub magnitudes: Vec<f64>,
    /// What the matrix of the Jacobian does not contain.
    pub remote: Vec<Box<dyn Remote>>,
}

impl Residual {
    /// A copy without what belongs to a Jacobian.
    pub fn numbers(&self) -> Residual {
        Residual {
            values: self.values.clone(),
            magnitudes: self.magnitudes.clone(),
            remote: Vec::new(),
        }
    }
}

/// A part of a Jacobian that couples distant unknowns.
///
/// A matrix with its entries, and even more its factors, would be much larger, but the
/// products with vectors are cheap.
pub(crate) trait Remote: Send + Sync {
    /// Adds the column and value of each entry to the rows of a matrix.
    fn add_entries(&self, rows: &mut [Vec<(u32, f64)>]);

    /// Adds the product with `x` to `y`.
    fn add_product(&self, x: &[f64], y: &mut [f64]);

    /// Number of entries if there may be far more than in the matrix without them.
    fn dense_count(&self) -> usize {
        0
    }
}

/// Number of pieces that a thread processes at a time.
const PART: usize = 128;

/// How much more exact integrals are where bodies meet.
const EXTRA: usize = 6;

/// Quadrature points for each facet, or for the whole cell.
pub(crate) struct Rules {
    pub straight: Vec<Vec<ReferencePoint>>,
    /// The map of curved cells adds to the degree of the integrands.
    pub curved: Vec<Vec<ReferencePoint>>,
    /// Whether each point is a vertex that stands for the part of the facet around it, see
    /// [`Region::VolumeSides`].
    is_at_vertices: bool,
}

/// Every vertex of a facet with an equal share of it.
fn vertices_of_facets(dimension: usize) -> Vec<Vec<ReferencePoint>> {
    let corners = reference_nodes(dimension);
    // The size of the reference simplex of a facet is that of quadrature rules.
    let size: f64 = quadrature::simplex(dimension - 1, 1)
        .iter()
        .map(|p| p.1)
        .sum();
    let point = |facet: usize, vertex: usize| {
        let mut tables = Tables::reference(dimension, corners[vertex]);
        tables.facet = Some(facet);
        ReferencePoint {
            position: corners[vertex],
            weight: size / dimension as f64,
            tables,
        }
    };
    let facets = (0..=dimension).map(|facet| {
        let vertices = facet_vertices(dimension, facet).iter();
        vertices.map(|&vertex| point(facet, vertex)).collect()
    });
    facets.collect()
}

fn reference_points(mesh: &Mesh, region: Region, degree: usize) -> Vec<Vec<ReferencePoint>> {
    let dimension = mesh.dimension();
    let point = |position: Point, weight: f64| ReferencePoint {
        position,
        weight,
        tables: Tables::reference(dimension, position),
    };
    match region {
        Region::Volume | Region::Domain(_) | Region::Overlap(..) => vec![
            quadrature::simplex(dimension, degree)
                .into_iter()
                .map(|(position, weight)| point(position, weight))
                .collect(),
        ],
        Region::Volumes(_) | Region::VolumeFaces(_) => {
            unreachable!("control volumes need no quadrature")
        }
        Region::VolumeSides(..) => vertices_of_facets(dimension),
        Region::Boundary(_)
        | Region::Side(..)
        | Region::InnerFacets
        | Region::InnerFacetsOf(_)
        | Region::Meeting(..) => {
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
                            let mut point = point(position, weight);
                            point.tables.facet = Some(facet);
                            point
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
            size += field.element.local_count(self.mesh.dimension()) * field.stride;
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
                facet: None,
                sample: None,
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
            field.element.local_count(self.mesh.dimension()),
        )
    }

    pub(crate) fn evaluate_slot(
        &self,
        layout: &Layout,
        side: &Side,
        slot: Slot,
        state: &State,
    ) -> f64 {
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
    pub(crate) fn gather_inputs(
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
            Symbol::Offset(axis) => location.offset[axis],
            Symbol::SecondNormal(axis) => location.second_normal[axis],
            Symbol::Boundary(_) => unreachable!("follows from the region"),
            Symbol::Exchange(_) | Symbol::Moved(_) => {
                unreachable!("only for control volumes")
            }
            Symbol::CellSize => location.cell_size,
            Symbol::SurfaceSize => location.surface_size,
            Symbol::Conductance => unreachable!("only exists between volumes"),
            Symbol::CellBend => location.cell_bend,
            Symbol::CellAxis(index, axis) => location.cell_axes[index][axis],
            Symbol::CornerSlope(axis, other) => location.corner_slopes[axis][other],
            Symbol::CellMetric(row, column) => side.shape.metric()[row][column],
            Symbol::Time => state.time,
            Symbol::AngularFrequency => state.angular_frequency,
            Symbol::ImaginaryUnit => unreachable!("has no value"),
            Symbol::Disturbance => 0.0,
            Symbol::LoadShare => 1.0,
            // Whoever follows points sets it.
            Symbol::Own(_) => f64::NAN,
            Symbol::TimeStep => state.time_step,
            Symbol::Approach => f64::from(u8::from(state.is_approaching)),
            Symbol::Domain(index) => {
                let domain = self.mesh.cell_domain(side.cell);
                f64::from(u8::from(self.is_in(domain, index)))
            }
            Symbol::NeighborDomain(index) => {
                let neighbor = neighbor.expect("checked when the program was compiled");
                let domain = self.mesh.cell_domain(neighbor.cell);
                f64::from(u8::from(self.is_in(domain, index)))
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
            Region::Volume | Region::Domain(_) | Region::Volumes(_) => return false,
            Region::InnerFacets
            | Region::InnerFacetsOf(_)
            | Region::VolumeFaces(_)
            | Region::Meeting(..)
            | Region::Overlap(..) => return true,
            Region::Boundary(boundary)
            | Region::Side(boundary, _)
            | Region::VolumeSides(boundary, _) => boundary,
        };
        let mut facets = self.mesh.boundary_facets().iter();
        facets.all(|f| f.boundary != boundary || self.mesh.adjacent(f.cell, f.facet).is_some())
    }

    /// Checks that all symbols of a program are defined in a region.
    pub(crate) fn check_symbols(&self, program: &Program, region: Region) -> Result<(), Error> {
        let on_facet = region.is_facets();
        let has_neighbors = !uses_neighbors(program) || self.has_neighbors(region);
        for symbol in program.symbols() {
            let valid = match symbol {
                Symbol::Normal(_) => on_facet || self.mesh.is_surface(),
                Symbol::Offset(_) => {
                    matches!(
                        region,
                        Region::VolumeFaces(_) | Region::VolumeSides(..) | Region::Meeting(..)
                    )
                }
                Symbol::SecondNormal(_) => matches!(region, Region::Meeting(..)),
                Symbol::Exchange(_) | Symbol::Conductance => {
                    matches!(region, Region::VolumeFaces(_))
                }
                Symbol::Moved(slot) => {
                    let is_vector = (self.fields.get(slot.field.0))
                        .is_some_and(|field| field.components >= self.mesh.dimension());
                    is_vector
                        && matches!(
                            region,
                            Region::Volumes(_) | Region::VolumeFaces(_) | Region::VolumeSides(..)
                        )
                }
                Symbol::Field(slot) | Symbol::Neighbor(slot)
                    if slot.part.is_ahead() && !matches!(region, Region::VolumeFaces(_)) =>
                {
                    false
                }
                Symbol::Neighbor(_) | Symbol::NeighborDomain(_) if !has_neighbors => false,
                Symbol::Field(slot) | Symbol::Neighbor(slot) => self
                    .fields
                    .get(slot.field.0)
                    .is_some_and(|field| slot.component < field.components),
                Symbol::ImaginaryUnit => return Err(Error::ImaginaryUnit),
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
        self.compile_kernels_for(with_jacobian, &|_| true)
    }

    /// The same with only the derivatives by some of the fields.
    pub(crate) fn compile_kernels_for(
        &self,
        with_jacobian: bool,
        is_trial: &dyn Fn(usize) -> bool,
    ) -> Result<Vec<Kernel>, Error> {
        let is_sampled: Vec<bool> = self
            .terms
            .iter()
            .map(|term| self.is_sampled(term))
            .collect();
        let mut parts: Vec<(Region, bool)> = Vec::new();
        for (term, &is_sampled) in self.terms.iter().zip(&is_sampled) {
            let part = (term.region, is_sampled);
            if !parts.contains(&part) {
                parts.push(part);
            }
        }
        let workers: Arc<Mutex<Vec<Worker>>> = Arc::default();
        parts
            .into_iter()
            .map(|part| {
                let region = part.0;
                let mut graph = Graph::default();
                let mut tests: Vec<Slot> = Vec::new();
                let mut sums: Vec<Expr> = Vec::new();
                let terms = self.terms.iter().zip(&is_sampled);
                let terms = terms.filter(|(term, is_sampled)| (term.region, **is_sampled) == part);
                for (term, _) in terms {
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
                let mut ahead = Vec::new();
                let mut later = Vec::new();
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
                            if !is_trial(trial.slot.field.0) {
                                continue;
                            }
                            // The derivatives in control volumes depend on their neighbors.
                            let is_known = matches!(trial.slot.part, Part::Value | Part::Rate);
                            let is_ahead = trial.slot.part.is_ahead();
                            if region.volumes_of().is_some() && !is_known && !is_ahead {
                                continue;
                            }
                            let derivative = graph.derivative(residual, *symbol);
                            if graph.is_zero(derivative) {
                                continue;
                            }
                            if is_ahead {
                                ahead.push((index, trial));
                                later.push(derivative);
                            } else {
                                jacobian.push((index, trial));
                                outputs.push(derivative);
                            }
                        }
                    }
                }
                outputs.extend(later);
                let program = graph.compile(&outputs);
                let is_field =
                    |symbol: &Symbol| matches!(symbol, Symbol::Field(_) | Symbol::Neighbor(_));
                let derivatives = graph.compile(&outputs[residuals.len()..]);
                // Where bodies meet and what passes volumes depends on more than the formulas.
                let is_moved = |symbol: &Symbol| matches!(symbol, Symbol::Moved(_));
                let is_linear = !derivatives.symbols().iter().any(is_field)
                    && !derivatives.symbols().iter().any(is_moved)
                    && !matches!(region, Region::Meeting(..))
                    && region.volumes_of().is_none();
                self.check_symbols(&program, region)?;
                let used = program.symbols().iter().filter_map(|symbol| match symbol {
                    Symbol::Field(slot) | Symbol::Neighbor(slot) => Some(*slot),
                    _ => None,
                });
                let used: Vec<Slot> = used.collect();
                let volumes = match region.volumes_of() {
                    Some(domain) => Some(Arc::new(self.control_volumes(domain, &tests, &used)?)),
                    None => None,
                };
                let exchanges = program.symbols().iter().filter_map(|symbol| match symbol {
                    Symbol::Exchange(slot) => Some(self.exchange_program(region, *slot)),
                    _ => None,
                });
                Ok(Kernel {
                    region,
                    exchanges: exchanges.collect::<Result<_, _>>()?,
                    program,
                    tests,
                    jacobian,
                    ahead,
                    is_linear,
                    is_sampled: part.1,
                    volumes,
                    rules: OnceLock::new(),
                    pieces: OnceLock::new(),
                    workers: workers.clone(),
                })
            })
            .collect()
    }

    /// Compiles what the terms with derivatives of a test function let pass in each cell.
    fn exchange_program(&self, region: Region, slot: Slot) -> Result<(Slot, Program), Error> {
        let domain = region.volumes_of().expect("checked with the symbols");
        let mut graph = Graph::default();
        let fluxes = (0..3).map(|axis| {
            let test = Slot {
                part: Part::Derivative(axis),
                ..slot
            };
            let is_cause = |term: &&Term| {
                let region = term.region;
                term.test == test && (region == Region::Domain(domain) || region == Region::Volume)
            };
            let terms = self.all_terms().filter(is_cause);
            let flux = terms.fold(Expr::constant(0.0), |sum, term| sum - &term.coefficient);
            graph.insert(&flux)
        });
        let fluxes: Vec<NodeId> = fluxes.collect();
        let program = graph.compile(&fluxes);
        self.check_symbols(&program, Region::Domain(domain))?;
        Ok((slot, program))
    }

    /// Creates a zero matrix with an entry for every coupling in the kernels.
    ///
    /// `meetings` are the cells that currently meet each cell across a gap.
    pub(crate) fn create_matrix(&self, kernels: &[Kernel], meetings: &Meetings) -> CsrMatrix {
        // Row and column field, separately for columns that belong to a neighbor.
        let field_count = self.fields.len();
        let mut couplings = vec![vec![false; field_count]; field_count];
        let mut outer_couplings = couplings.clone();
        let mut inner_regions = Vec::new();
        let tests = kernels.iter().flat_map(|kernel| &kernel.tests);
        let solved: HashSet<usize> = tests.map(|test| test.field.0).collect();
        // Which components depend on each other in fields where most of them do not, in the same
        // cell and beyond its facets.
        let mut pairs: Vec<[HashSet<(usize, usize)>; 2]> = vec![Default::default(); field_count];
        // Facets of boundaries across which fields are connected.
        let mut crossings: HashMap<(usize, usize), usize> = HashMap::new();
        for kernel in kernels {
            let mut has_neighbors = false;
            for &(test, trial) in &kernel.jacobian {
                let (row, column) = (kernel.tests[test].field.0, trial.slot.field.0);
                if row == column && self.fields[row].is_swept {
                    let side = usize::from(trial.neighbor);
                    let row_component = kernel.tests[test].component;
                    pairs[row][side].insert((row_component, trial.slot.component));
                }
                // Neighboring control volumes belong to a common cell.
                if trial.neighbor && kernel.volumes.is_none() {
                    has_neighbors = true;
                    outer_couplings[row][column] = true;
                } else {
                    couplings[row][column] = true;
                }
            }
            match kernel.region {
                _ if !has_neighbors => {}
                Region::InnerFacets | Region::InnerFacetsOf(_) => inner_regions.push(kernel.region),
                Region::Meeting(..) | Region::Overlap(..) => {}
                region => {
                    for piece in self.pieces(region, true, None) {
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
                let neighbor = self.mesh.adjacent(cell, facet)?;
                let domains = [cell, neighbor].map(|cell| self.mesh.cell_domain(cell));
                let is_inside = |region: &Region| match region {
                    Region::InnerFacetsOf(domain) => domains == [*domain; 2],
                    _ => true,
                };
                inner_regions.iter().any(is_inside).then_some(neighbor)
            })
        };
        let is_connected = !crossings.is_empty() || !inner_regions.is_empty();
        let mut across: Vec<Option<&BTreeSet<usize>>> = vec![None; self.mesh.cell_count()];
        for (&cell, others) in meetings {
            across[cell] = Some(others);
        }
        // Nodes that stand for all places without a field would connect everything.
        let voids = self.fields.iter().filter_map(|field| {
            let first = field.offset + field.facets.as_ref()?.void() * field.stride;
            Some(first..first + field.stride)
        });
        let voids: Vec<std::ops::Range<usize>> = voids.collect();
        // The columns that all unknowns of a node are coupled to.
        let columns_of = |row_field: usize, node: usize, cells: &[u32], dofs: &mut Vec<usize>| {
            let data = &self.fields[row_field];
            dofs.clear();
            if cells.is_empty() || !solved.contains(&row_field) {
                // Another node takes its place, see `Problem::unite`, or the values are given.
                let first = data.offset + node * data.stride;
                dofs.extend(first..first + data.stride);
            } else {
                for (column_field, column_data) in self.fields.iter().enumerate() {
                    // The diagonal block is always present to hold constraint rows.
                    if row_field == column_field || couplings[row_field][column_field] {
                        for &cell in cells {
                            self.cell_dofs(column_data, cell as usize, dofs);
                        }
                    }
                    if outer_couplings[row_field][column_field] {
                        for cell in cells.iter().map(|&cell| cell as usize) {
                            let facets = 0..=self.mesh.dimension();
                            for facet in facets.filter(|_| is_connected) {
                                if let Some(neighbor) = connected(cell, facet) {
                                    self.cell_dofs(column_data, neighbor, dofs);
                                }
                            }
                            for &other in across[cell].into_iter().flatten() {
                                self.cell_dofs(column_data, other, dofs);
                            }
                        }
                    }
                }
            }
            if solved.contains(&row_field) {
                let across = self.nodes_across(row_field, node).iter();
                dofs.extend(across.map(|node| data.offset + node * data.stride));
            }
            if !cells.is_empty() {
                dofs.retain(|dof| !voids.iter().any(|void| void.contains(dof)));
            }
            dofs.sort_unstable();
            dofs.dedup();
        };
        let mut row_starts = Vec::with_capacity(self.dof_count() + 1);
        row_starts.push(0);
        let mut columns: Vec<u32> = Vec::new();
        for (row_field, data) in self.fields.iter().enumerate() {
            let void = data.facets.as_ref().map(|facets| facets.void());
            let (starts, cells) = self.cells_of_nodes(data);
            let count = self.node_count(data);
            let parts =
                map(count.div_ceil(PART), |part| {
                    let mut dofs = Vec::new();
                    let (mut lengths, mut columns) = (Vec::new(), Vec::<u32>::new());
                    for node in part * PART..((part + 1) * PART).min(count) {
                        let cells = match void == Some(node) {
                            true => &[],
                            false => &cells[starts[node]..starts[node + 1]],
                        };
                        columns_of(row_field, node, cells, &mut dofs);
                        let own = self.dof_range(data);
                        let mut near = Vec::new();
                        if data.is_swept {
                            for &cell in cells {
                                self.cell_dofs(data, cell as usize, &mut near);
                            }
                            near.sort_unstable();
                        }
                        for row in 0..data.stride {
                            let is_needed = |dof: usize| {
                                if !data.is_swept || !own.contains(&dof) {
                                    return true;
                                }
                                let column = (dof - data.offset) % data.stride;
                                let side = usize::from(near.binary_search(&dof).is_err());
                                row == column || pairs[row_field][side].contains(&(row, column))
                            };
                            let first = columns.len();
                            let needed = dofs.iter().filter(|&&dof| is_needed(dof));
                            columns.extend(needed.map(|&dof| {
                                u32::try_from(dof).expect("too many degrees of freedom")
                            }));
                            lengths.push(columns.len() - first);
                        }
                    }
                    (lengths, columns)
                });
            for (lengths, own) in parts {
                for length in lengths {
                    row_starts.push(row_starts[row_starts.len() - 1] + length);
                }
                columns.extend(own);
            }
        }
        CsrMatrix::from_pattern(row_starts, columns)
    }

    /// The cells around each node of a field, one node after the other, and where those of
    /// each begin.
    fn cells_of_nodes(&self, field: &FieldData) -> (Vec<usize>, Vec<u32>) {
        let locals = 0..field.element.local_count(self.mesh.dimension());
        let places = (0..self.mesh.cell_count())
            .flat_map(|cell| locals.clone().map(move |local| (cell, local)));
        let nodes: Vec<(u32, usize)> = places
            .map(|(cell, local)| (cell as u32, self.node(field, cell, local)))
            .collect();
        let mut starts = vec![0; self.node_count(field) + 1];
        for (_, node) in &nodes {
            starts[node + 1] += 1;
        }
        for node in 1..starts.len() {
            starts[node] += starts[node - 1];
        }
        let mut next = starts.clone();
        let mut cells = vec![0; nodes.len()];
        for (cell, node) in nodes {
            cells[next[node]] = cell;
            next[node] += 1;
        }
        (starts, cells)
    }

    /// Polynomial degree integrated exactly in the assembly.
    pub(crate) fn quadrature_degree(&self) -> usize {
        let largest = self.fields.iter().map(|f| f.element.degree()).max();
        let largest = largest.unwrap_or(1);
        // Linear elements in a volume need many cells, and are less accurate than this.
        let usual = usize::from(largest > 1 || self.mesh.dimension() < 3);
        2 * largest + self.extra_degree.unwrap_or(usual)
    }

    /// Cells or facets of a region, optionally with the cells beyond a boundary.
    ///
    /// Those of a meeting depend on the state, for the quadrature points of `rules`.
    pub(crate) fn pieces(
        &self,
        region: Region,
        with_neighbors: bool,
        state: Option<(&State, &Rules)>,
    ) -> Vec<Piece> {
        let beyond = |cell: usize, facet: usize| {
            let neighbor = self.mesh.adjacent(cell, facet);
            neighbor.filter(|_| with_neighbors)
        };
        let cells = 0..self.mesh.cell_count();
        let whole = |cell| Piece {
            cell,
            facet: None,
            neighbor: None,
            touch: None,
        };
        match region {
            Region::Meeting(index, side) | Region::Overlap(index, side) => {
                let (state, rules) = state.expect("the state tells where bodies meet");
                let pieces = self.meeting_pieces(index, state, rules);
                match side {
                    0 => pieces.to_vec(),
                    _ => pieces.iter().map(Piece::seen_from_neighbor).collect(),
                }
            }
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
                    touch: None,
                })
                .collect(),
            Region::Side(boundary, domain) | Region::VolumeSides(boundary, domain) => self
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
                    touch: None,
                })
                .collect(),
            Region::Volumes(_) | Region::VolumeFaces(_) => {
                unreachable!("control volumes do not consist of cells")
            }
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
        (0..=self.mesh.dimension()).filter_map(move |facet| {
            Some(Piece {
                cell,
                facet: Some(facet),
                neighbor: Some(self.mesh.adjacent(cell, facet)?),
                touch: None,
            })
        })
    }

    /// Reference coordinates in a neighbor for a point on the common facet.
    fn across(&self, piece: &Piece, tables: &Tables, neighbor: usize) -> Point {
        let mut reference = [0.0; 3];
        let mut place = |corner: usize, local: usize| {
            if corner > 0 {
                reference[corner - 1] = tables.linear[0][local];
            }
        };
        let link = piece.facet.and_then(|f| self.mesh.link(piece.cell, f));
        if let Some(link) = link {
            let own = facet_vertices(self.mesh.dimension(), piece.facet.unwrap_or(0));
            for (&local, &corner) in own.iter().zip(&link.corners) {
                place(corner, local);
            }
            return reference;
        }
        let own = self.mesh.cell_vertices(piece.cell);
        for (corner, vertex) in self.mesh.cell_vertices(neighbor).iter().enumerate() {
            if let Some(local) = own.iter().position(|other| other == vertex) {
                place(corner, local);
            }
        }
        reference
    }

    /// The quadrature points for integrals of polynomials of a degree. Results with values of
    /// materials are only known at the points of these.
    fn rules_for_integrals(&self, region: Region, program: &Program, degree: usize) -> Rules {
        if region.is_cells() && self.uses_samples(program) {
            return self.sampled_rules(region);
        }
        // The circumference is linear.
        let around = usize::from(self.coordinates == Coordinates::Axisymmetric);
        let curved = 2 * degree + self.mesh.dimension();
        self.rules(region, degree + around, curved + around)
    }

    /// The quadrature points for the terms of a region.
    pub(crate) fn assembly_rules(&self, region: Region) -> Rules {
        let degree = self.quadrature_degree();
        // With linear functions, this is enough for a pressure to balance its gradient exactly.
        let is_linear = self.fields.iter().all(|f| f.element.degree() <= 1);
        let bending = if is_linear { 1 } else { 2 };
        self.rules(region, degree, degree + bending)
    }

    pub(crate) fn rules(&self, region: Region, degree: usize, curved_degree: usize) -> Rules {
        // The facets of the other body have edges anywhere between the points.
        let extra = match region {
            Region::Meeting(..) => EXTRA,
            _ => 0,
        };
        let points = |degree| reference_points(&self.mesh, region, degree + extra);
        Rules {
            straight: points(degree),
            curved: if self.mesh.is_curved() {
                points(curved_degree)
            } else {
                Vec::new()
            },
            is_at_vertices: matches!(region, Region::VolumeSides(..)),
        }
    }

    /// Calls `visit` with the integration weight at each quadrature point of a piece.
    pub(crate) fn visit_points(
        &self,
        piece: &Piece,
        is_boundary: bool,
        rules: &Rules,
        side: &mut Side,
        neighbor: &mut Option<Side>,
        mut visit: impl FnMut(f64, &Location, &Side, Option<&Side>),
    ) {
        let shapes = (
            side.shape.clone(),
            neighbor.as_ref().map(|n| n.shape.clone()),
        );
        let shapes = (&shapes.0, shapes.1.as_ref());
        self.visit_geometry(
            piece,
            is_boundary,
            rules,
            shapes,
            |weight, location, own, other| {
                side.tables = own.geometry.physical_tables(own.tables);
                if let (Some(neighbor), Some(other)) = (neighbor.as_mut(), other) {
                    neighbor.tables = other.geometry.physical_tables(other.tables);
                }
                visit(weight, location, side, neighbor.as_ref());
            },
        );
    }

    /// Like [`Problem::visit_points`], with basis functions of the reference cell.
    pub(crate) fn visit_geometry(
        &self,
        piece: &Piece,
        is_boundary: bool,
        rules: &Rules,
        (shape, neighbor): (&Shape, Option<&Shape>),
        mut visit: impl FnMut(f64, &Location, &LocalMap, Option<&LocalMap>),
    ) {
        if let Some((touch, neighbor)) = piece.touch.as_ref().zip(neighbor) {
            self.visit_touch(
                (piece.cell, piece.facet),
                touch,
                rules,
                (shape, neighbor),
                visit,
            );
            return;
        }
        let dimension = self.mesh.dimension();
        let mut cell_size = shape.size();
        if let Some(neighbor) = neighbor.filter(|_| is_boundary) {
            // Both sides of an interface have to agree.
            cell_size = cell_size.min(neighbor.size());
        }
        let outline;
        let shape = if rules.is_at_vertices && shape.bends.is_some() {
            outline = Shape {
                bends: None,
                ..shape.clone()
            };
            &outline
        } else {
            shape
        };
        let points = match shape.bends {
            None => &rules.straight,
            Some(_) => &rules.curved,
        };
        let points = &points[piece.facet.unwrap_or(0)];
        // The middle of the part of the facet around a vertex is elsewhere.
        let middle = (rules.is_at_vertices).then(|| {
            let positions = points.iter().map(|p| shape.straight.map(p.position)[0]);
            positions.sum::<f64>() / points.len() as f64
        });
        // Vertices have equal shares of a line, but not always of a triangle.
        let division = rules.is_at_vertices.then(|| self.division(piece.cell));
        let center = division.as_ref().zip(piece.facet).map(|(division, facet)| {
            let vertices = self.mesh.cell_vertices(piece.cell);
            let own = facet_vertices(dimension, facet);
            let mut center = [0.0; 3];
            for &corner in own {
                let place = self.mesh.vertices()[vertices[corner]];
                for (sum, x) in center.iter_mut().zip(place) {
                    *sum += x / own.len() as f64;
                }
            }
            (center, division.way_to_middle())
        });
        for (place, point) in points.iter().enumerate() {
            let Mapped {
                position,
                geometry,
                normal,
                mut weight,
            } = self.map_point(shape, piece.facet, point, middle);
            if let (3, Some((division, facet))) = (dimension, division.as_ref().zip(piece.facet)) {
                let corner = facet_vertices(dimension, facet)[place];
                weight *= dimension as f64 * division.share_of_side(facet, corner);
            }
            let place = (piece.cell, piece.facet);
            let mut location = self.location(shape, place, position, normal, &geometry);
            location.cell_size = cell_size;
            if let Some((center, share)) = center {
                location.offset = sub(center, position).map(|x| share * x);
            }
            let own = LocalMap {
                geometry: &geometry,
                tables: &point.tables,
            };
            let Some((neighbor, cell)) = neighbor.zip(piece.neighbor) else {
                visit(weight, &location, &own, None);
                continue;
            };
            let reference = self.across(piece, &point.tables, cell);
            let tables = Tables::reference(dimension, reference);
            let (_, geometry) = neighbor.at(reference, &tables);
            let other = LocalMap {
                geometry: &geometry,
                tables: &tables,
            };
            visit(weight, &location, &own, Some(&other));
        }
    }

    /// Describes a point in a cell or on one of its facets.
    pub(crate) fn location(
        &self,
        shape: &Shape,
        (cell, facet): (usize, Option<usize>),
        position: Point,
        normal: Point,
        geometry: &Geometry,
    ) -> Location {
        let surface = facet.and_then(|facet| self.surface_shape(cell, facet));
        Location {
            position,
            normal,
            offset: [0.0; 3],
            second_normal: [f64::NAN; 3],
            cell_size: shape.size(),
            surface_size: surface.map_or(shape.size(), |surface| surface.size),
            cell_bend: surface.map_or(shape.bend(), |surface| surface.bend),
            cell_axes: match surface {
                Some(surface) => shape.carried(geometry, surface.axes),
                None => shape.axes(geometry),
            },
            corner_slopes: shape.corner_slopes(geometry),
        }
    }

    /// `middle` is the distance of a facet's middle from an axis if the point stands for all
    /// that is closer to it than to other vertices.
    fn map_point<'a>(
        &self,
        shape: &'a Shape,
        facet: Option<usize>,
        point: &ReferencePoint,
        middle: Option<f64>,
    ) -> Mapped<'a> {
        let (mut position, geometry) = shape.at(point.position, &point.tables);
        let (normal, measure) = match facet {
            None => (shape.normal(&geometry), geometry.determinant),
            Some(facet) => {
                // Weights refer to the reference simplex of the facet, whose size is that of
                // the cell times the slope.
                let (normal, slope) = facet_normal(&geometry, &point.tables, facet);
                (normal, geometry.determinant * slope)
            }
        };
        let mut place = position;
        if let Some(middle) = middle {
            place[0] = (place[0] + middle) / 2.0;
            if self.coordinates == Coordinates::Axisymmetric && position[0] <= 0.0 {
                // Formulas may divide by the distance from the axis.
                position[0] = place[0];
            }
        }
        Mapped {
            position,
            geometry,
            normal,
            weight: point.weight * measure * self.circumference(place),
        }
    }

    /// The length of the circle through a point, or 1 without an axis.
    pub(crate) fn circumference(&self, position: Point) -> f64 {
        match self.coordinates {
            Coordinates::Cartesian => 1.0,
            Coordinates::Axisymmetric => std::f64::consts::TAU * position[0],
        }
    }

    /// Like [`Problem::visit_geometry`] for points where two bodies meet.
    fn visit_touch(
        &self,
        (cell, facet): (usize, Option<usize>),
        touch: &Touch,
        rules: &Rules,
        (shape, neighbor): (&Shape, &Shape),
        mut visit: impl FnMut(f64, &Location, &LocalMap, Option<&LocalMap>),
    ) {
        let (surface, beyond) = if touch.is_opposite {
            (neighbor, shape)
        } else {
            (shape, neighbor)
        };
        let is_at_vertices = touch.seam.is_some_and(|seam| seam.is_at_vertices);
        let outline = (is_at_vertices && surface.is_curved()).then(|| Shape {
            bends: None,
            ..surface.clone()
        });
        let surface = outline.as_ref().unwrap_or(surface);
        let points = match (&touch.own, &surface.bends) {
            (Some(own), _) => own.as_slice(),
            (None, None) => &rules.straight[facet.unwrap_or(0)],
            (None, Some(_)) => &rules.curved[facet.unwrap_or(0)],
        };
        let middle = is_at_vertices.then(|| {
            let positions = points.iter().map(|p| surface.straight.map(p.position)[0]);
            positions.sum::<f64>() / points.len() as f64
        });
        for &TouchingPoint {
            index,
            place,
            facet: second,
        } in &touch.points
        {
            let point = &points[index];
            let mapped = self.map_point(surface, facet, point, middle);
            let tables = Tables::reference(self.mesh.dimension(), place);
            let (position, geometry) = beyond.at(place, &tables);
            let first = LocalMap {
                geometry: &mapped.geometry,
                tables: &point.tables,
            };
            let other = LocalMap {
                geometry: &geometry,
                tables: &tables,
            };
            if facet.is_none() {
                // Both cells are at the same place.
                let (own, other) = match touch.is_opposite {
                    true => (other, first),
                    false => (first, other),
                };
                let nowhere = [f64::NAN; 3];
                let place = (cell, None);
                let location = self.location(shape, place, mapped.position, nowhere, own.geometry);
                visit(mapped.weight, &location, &own, Some(&other));
                continue;
            }
            let mut location = Location {
                position: mapped.position,
                normal: mapped.normal,
                offset: sub(position, mapped.position),
                second_normal: facet_normal(&geometry, &tables, second).0,
                cell_size: shape.size().min(neighbor.size()),
                surface_size: f64::NAN,
                cell_bend: 0.0,
                cell_axes: [[f64::NAN; 3]; 2],
                corner_slopes: [[f64::NAN; 3]; 3],
            };
            if touch.seam.is_some() {
                // Everything is the same as seen from the first side.
                location.offset = [0.0; 3];
                match touch.is_opposite {
                    true => visit(mapped.weight, &location, &other, Some(&first)),
                    false => visit(mapped.weight, &location, &first, Some(&other)),
                }
                continue;
            }
            if touch.is_opposite {
                location.position = position;
                if touch.own.is_some() {
                    // After a rotation, the normals are not opposite.
                    std::mem::swap(&mut location.normal, &mut location.second_normal);
                } else {
                    location.normal = location.normal.map(|x| -x);
                }
                location.offset = location.offset.map(|x| -x);
                visit(mapped.weight, &location, &other, Some(&first));
            } else {
                visit(mapped.weight, &location, &first, Some(&other));
            }
        }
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
        self.prepare_exteriors()?;
        self.update_distant_sources(state, 1e-3)?;
        let residual = match self.at_a_moment()? {
            Some(problem) => {
                let kernels = problem.compile_kernels(false)?;
                problem.assemble(&kernels, state, &self.no_rates(), None)
            }
            None => {
                let kernels = self.compile_kernels(false)?;
                self.assemble(&kernels, state, &self.no_rates(), None)
            }
        };
        let data = self.data(field);
        Ok(self
            .boundary_nodes(data, boundary)
            .into_iter()
            .map(|node| residual.values[data.offset + node * data.stride + component])
            .sum())
    }

    /// What is compiled for an expression at some moment.
    pub(crate) fn prepared(&self, expr: &Expr, region: Region) -> Result<Expr, Error> {
        momentary(&region.resolve(expr))
    }

    fn compile_single(&self, expr: &Expr, region: Region) -> Result<Program, Error> {
        let mut graph = Graph::default();
        let root = graph.insert(&self.prepared(expr, region)?);
        let program = graph.compile(&[root]);
        self.check_symbols(&program, region)?;
        Ok(program)
    }

    /// The values of an expression at the quadrature points of a facet of a cell.
    pub(crate) fn evaluate_on_facet(
        &self,
        state: &State,
        expr: &Expr,
        (cell, facet): (usize, usize),
        degree: usize,
    ) -> Result<Vec<f64>, Error> {
        let region = Region::Boundary(BoundaryId(0));
        let program = self.compile_single(expr, region)?;
        let layout = self.layout();
        let rules = self.rules(region, degree, degree);
        let spread = Spread::new(self, &program);
        let piece = Piece {
            cell,
            facet: Some(facet),
            neighbor: None,
            touch: None,
        };
        let (mut inputs, mut registers, mut values) = (Vec::new(), Vec::new(), Vec::new());
        self.visit_points(
            &piece,
            false,
            &rules,
            &mut self.side(cell),
            &mut None,
            |_, location, side, neighbor| {
                let mut value = [0.0];
                if let Some(spread) = &spread {
                    let normal = Some(location.normal);
                    let samples = spread.samples((&program, &layout), state, side, &piece, normal);
                    spread.at(side.tables.linear[0], &samples, &mut value);
                    values.push(value[0]);
                    return;
                }
                let sides = (side, neighbor);
                self.gather_inputs(&program, &layout, location, sides, state, &mut inputs);
                program.evaluate(&inputs, &mut registers, &mut value);
                values.push(value[0]);
            },
        );
        Ok(values)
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

    /// The means of up to three integrands in cells, multiplied by the circumference for axial
    /// symmetry. They are taken at the same points as in the assembly.
    pub(crate) fn cell_means(
        &self,
        state: &State,
        program: &Program,
        cells: &[u32],
        measure: impl Fn(&Side, Point) -> [f64; 6] + Sync,
    ) -> Vec<[f64; 6]> {
        let rules = match self.uses_samples(program) {
            true => self.sampled_rules(Region::Volume),
            false => self.assembly_rules(Region::Volume),
        };
        let points = self.points((program, 3), &rules, state, false);
        let parts = map(cells.len().div_ceil(PART), |index| {
            let piece = |&cell: &u32| Piece {
                cell: cell as usize,
                facet: None,
                neighbor: None,
                touch: None,
            };
            let cells = cells[index * PART..].iter().take(PART);
            let pieces: Vec<Piece> = cells.map(piece).collect();
            let mut means = Vec::with_capacity(pieces.len());
            let mut worker = Worker::default();
            for group in pieces.chunks(GROUP) {
                worker.integrate(self, &points, group, |_, side, totals, volume| {
                    let mean = std::array::from_fn(|axis| totals[axis] / volume);
                    means.push(measure(side, mean));
                });
            }
            means
        });
        parts.concat()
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
        let rules = self.rules_for_integrals(region, &program, degree);
        if matches!(region, Region::Boundary(_) | Region::Side(..)) && self.uses_samples(&program) {
            return Ok(self.sampled_integrals(state, region, &program, &rules));
        }
        let pieces = self.pieces(region, uses_neighbors(&program), Some((state, &rules)));
        let points = self.points((&program, 1), &rules, state, region.is_on_boundary());
        let parts = map(pieces.len().div_ceil(PART), |index| {
            let pieces = &pieces[index * PART..];
            let pieces = &pieces[..PART.min(pieces.len())];
            let mut values = Vec::with_capacity(pieces.len());
            let mut worker = Worker::default();
            for group in pieces.chunks(GROUP) {
                worker.integrate(self, &points, group, |piece, _, totals, _| {
                    values.push((piece.cell, totals[0]));
                });
            }
            values
        });
        Ok(parts.concat())
    }

    /// The points at which integrals next to a surface are evaluated, in the layer of cells of
    /// a domain that touch it.
    ///
    /// Each has the values of expressions and a vector, whose integral over the layer is that
    /// of the normal vector over the surface, directed out of the domain. Products with it are
    /// therefore integrals over the surface, if their divergence vanishes in the layer, but
    /// much more accurate, see [`Problem::integrate_around`]. `degree` is as for
    /// [`Problem::integrate`].
    pub fn samples_along(
        &self,
        state: &State,
        domain: weakform_mesh::DomainId,
        surface: &[weakform_mesh::BoundaryId],
        exprs: &[Expr],
        degree: usize,
    ) -> Result<Vec<(Point, Vec<f64>)>, Error> {
        let region = Region::Domain(domain);
        let mut graph = Graph::default();
        let outputs: Vec<NodeId> = exprs
            .iter()
            .map(|expr| Ok(graph.insert(&momentary(expr)?)))
            .collect::<Result<_, Error>>()?;
        let program = graph.compile(&outputs);
        self.check_symbols(&program, region)?;
        let layout = self.layout();
        let rules = self.rules_for_integrals(region, &program, degree);
        let mut is_touched = vec![false; self.mesh.vertices().len()];
        for facet in self.mesh.boundary_facets() {
            if surface.contains(&facet.boundary) {
                let own = weakform_mesh::facet_vertices(self.mesh.dimension(), facet.facet);
                let vertices = self.mesh.cell_vertices(facet.cell);
                for &vertex in own {
                    is_touched[vertices[vertex]] = true;
                }
            }
        }
        let (mut inputs, mut registers) = (Vec::new(), Vec::new());
        let mut samples = Vec::new();
        for piece in self.pieces(region, false, None) {
            let vertices = self.mesh.cell_vertices(piece.cell);
            if vertices.iter().all(|&vertex| !is_touched[vertex]) {
                continue;
            }
            let mut side = self.side(piece.cell);
            self.visit_points(
                &piece,
                false,
                &rules,
                &mut side,
                &mut None,
                |weight, location, side, neighbor| {
                    // Of a function that falls from 1 to 0 across the layer.
                    let slope = |axis: usize| -> f64 {
                        let touched = (0..vertices.len()).filter(|&v| is_touched[vertices[v]]);
                        touched.map(|v| side.tables.linear[axis + 1][v]).sum()
                    };
                    let mut slopes = [0.0; 3];
                    for (axis, value) in slopes.iter_mut().enumerate() {
                        if axis < self.mesh.dimension() {
                            *value = weight * slope(axis);
                        }
                    }
                    let sides = (side, neighbor);
                    self.gather_inputs(&program, &layout, location, sides, state, &mut inputs);
                    let mut values = vec![0.0; exprs.len()];
                    program.evaluate(&inputs, &mut registers, &mut values);
                    samples.push((slopes, values));
                },
            );
        }
        Ok(samples)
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
        let outputs: Vec<NodeId> = flux
            .iter()
            .map(|expr| Ok(graph.insert(&momentary(expr)?)))
            .collect::<Result<_, Error>>()?;
        let program = graph.compile(&outputs);
        self.check_symbols(&program, region)?;
        let layout = self.layout();
        let points = self.rules_for_integrals(region, &program, degree);
        let is_inside = |cell: usize| domains.contains(&self.mesh.cell_domain(cell));
        let mut is_touched = vec![false; self.mesh.vertices().len()];
        for cell in (0..self.mesh.cell_count()).filter(|&cell| is_inside(cell)) {
            for &vertex in self.mesh.cell_vertices(cell) {
                is_touched[vertex] = true;
            }
        }
        let is_near = |cell: &usize| {
            let mut vertices = self.mesh.cell_vertices(*cell).iter();
            !is_inside(*cell) && vertices.any(|&vertex| is_touched[vertex])
        };
        let cells: Vec<usize> = (0..self.mesh.cell_count()).filter(is_near).collect();
        let sum = |cells: &[usize]| {
            let (mut inputs, mut registers) = (Vec::new(), Vec::new());
            let mut values = vec![0.0; flux.len()];
            let mut total = 0.0;
            for &cell in cells {
                let vertices = self.mesh.cell_vertices(cell);
                let piece = Piece {
                    cell,
                    facet: None,
                    neighbor: None,
                    touch: None,
                };
                self.visit_points(
                    &piece,
                    false,
                    &points,
                    &mut self.side(cell),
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
            total
        };
        let parts = map(cells.len().div_ceil(PART), |index| {
            sum(&cells[index * PART..((index + 1) * PART).min(cells.len())])
        });
        Ok(parts.into_iter().sum())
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
    /// If the region neither consists of cells nor of a boundary.
    pub fn nodal_averages(
        &self,
        state: &State,
        region: Region,
        exprs: &[Expr],
    ) -> Result<Vec<Vec<f64>>, Error> {
        assert!(
            region.is_cells() || matches!(region, Region::Boundary(_) | Region::Side(..)),
            "values are averaged over cells or facets"
        );
        let mut graph = Graph::default();
        let resolved = exprs.iter().map(|expr| momentary(&region.resolve(expr)));
        let roots: Vec<NodeId> = resolved
            .map(|expr| Ok(graph.insert(&expr?)))
            .collect::<Result<_, Error>>()?;
        let program = graph.compile(&roots);
        self.check_symbols(&program, region)?;
        let layout = self.layout();
        let dimension = self.mesh.dimension();
        // The nodes of each piece.
        let locals = |piece: &Piece| match piece.facet {
            None => (0..Element::Quadratic.local_count(dimension)).collect(),
            Some(facet) => Element::Quadratic.facet_nodes(dimension, facet),
        };
        // Expressions may contain a division by the distance from the axis, so
        // points are moved slightly into the cells there.
        let shift = match self.coordinates {
            Coordinates::Cartesian => 0.0,
            Coordinates::Axisymmetric => AXIS_DISTANCE,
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
        let spread = Spread::new(self, &program);
        let compute = |pieces: &[Piece]| -> Vec<f64> {
            let mut results = Vec::with_capacity(pieces.len() * points.len() * exprs.len());
            let mut values = vec![0.0; exprs.len()];
            let (mut inputs, mut registers) = (Vec::new(), Vec::new());
            for piece in pieces {
                let mut side = self.side(piece.cell);
                let in_cell = spread.as_ref().filter(|_| piece.facet.is_none());
                let in_cell = in_cell
                    .map(|spread| spread.samples((&program, &layout), state, &side, piece, None));
                for local in locals(piece) {
                    let (point, tables) = &points[local];
                    if let (Some(spread), Some(samples)) = (&spread, &in_cell) {
                        spread.at(tables.linear[0], samples, &mut values);
                        results.extend_from_slice(&values);
                        continue;
                    }
                    let (position, geometry) = side.shape.at(*point, tables);
                    let normal = match piece.facet {
                        None => side.shape.normal(&geometry),
                        Some(facet) => facet_normal(&geometry, tables, facet).0,
                    };
                    if let Some(spread) = &spread {
                        let known = (&program, &layout);
                        let samples = spread.samples(known, state, &side, piece, Some(normal));
                        spread.at(tables.linear[0], &samples, &mut values);
                        results.extend_from_slice(&values);
                        continue;
                    }
                    let place = (piece.cell, piece.facet);
                    let location = self.location(&side.shape, place, position, normal, &geometry);
                    side.tables = geometry.physical_tables(tables);
                    side.tables.facet = piece.facet;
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
        let pieces = self.pieces(region, false, None);
        let results = map(pieces.len().div_ceil(PART), |index| {
            compute(&pieces[index * PART..((index + 1) * PART).min(pieces.len())])
        });
        for (part, values) in pieces.chunks(PART).zip(results) {
            let mut values = values.chunks_exact(exprs.len().max(1));
            for piece in part {
                let size = match piece.facet {
                    None => Shape::outline(&self.mesh, piece.cell).straight.determinant,
                    Some(facet) => self.mesh.facet_measure(piece.cell, facet),
                };
                for local in locals(piece) {
                    let node = Element::Quadratic.node(&self.mesh, piece.cell, local);
                    weights[node] += size;
                    let values = values.next().unwrap_or_default();
                    for (sum, value) in sums.iter_mut().zip(values) {
                        sum[node] += size * value;
                    }
                }
            }
        }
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
        self.evaluate_in(None, state, exprs, positions)
    }

    /// Like [`Problem::evaluate_at`], but only in some domains, if any are given. This matters
    /// where several lie at the same place.
    pub fn evaluate_in(
        &self,
        domains: Option<&[weakform_mesh::DomainId]>,
        state: &State,
        exprs: &[Expr],
        positions: &[Point],
    ) -> Result<Vec<Option<Vec<f64>>>, Error> {
        let programs = exprs.iter();
        let programs = programs.map(|expr| self.compile_single(expr, Region::Volume));
        let programs: Vec<Program> = programs.collect::<Result<_, _>>()?;
        let spreads = programs.iter().map(|program| Spread::new(self, program));
        let spreads: Vec<Option<Spread>> = spreads.collect();
        let dimension = self.mesh.dimension();
        let layout = self.layout();
        let (mut inputs, mut registers) = (Vec::new(), Vec::new());
        let mut last = None;
        let mut results = Vec::new();
        for &position in positions {
            let Some(cell) = self.cell_at(position, last, domains) else {
                results.push(None);
                continue;
            };
            last = Some(cell);
            let mut side = self.side(cell);
            let mut reference = side.shape.unmap(position);
            // Expressions may contain a division by the distance from the axis.
            let is_on_axis = self.coordinates == Coordinates::Axisymmetric
                && position[0] < AXIS_DISTANCE * side.shape.size();
            if is_on_axis {
                for value in &mut reference[..dimension] {
                    *value += AXIS_DISTANCE * (1.0 / (dimension + 1) as f64 - *value);
                }
            }
            let tables = Tables::reference(dimension, reference);
            let (shifted, geometry) = side.shape.at(reference, &tables);
            side.tables = geometry.physical_tables(&tables);
            let normal = side.shape.normal(&geometry);
            let position = if is_on_axis { shifted } else { position };
            let location = self.location(&side.shape, (cell, None), position, normal, &geometry);
            let mut values = Vec::new();
            for (program, spread) in programs.iter().zip(&spreads) {
                if let Some(spread) = spread {
                    let piece = Piece {
                        cell,
                        facet: None,
                        neighbor: None,
                        touch: None,
                    };
                    let samples = spread.samples((program, &layout), state, &side, &piece, None);
                    let mut value = [0.0];
                    spread.at(tables.linear[0], &samples, &mut value);
                    values.push(value[0]);
                    continue;
                }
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
    pub(crate) fn cell_at(
        &self,
        position: Point,
        guess: Option<usize>,
        domains: Option<&[weakform_mesh::DomainId]>,
    ) -> Option<usize> {
        // Positions on the surface may lie outside by rounding, and those on
        // round parts because the curved sides of cells are not exactly there.
        let tolerance = if self.mesh.is_curved() { 1e-3 } else { 1e-9 };
        let dimension = self.mesh.dimension();
        // The smallest barycentric coordinate is negative outside a cell.
        let depth = |cell: usize| {
            let shape = Shape::outline(&self.mesh, cell);
            let reference = shape.unmap(position);
            let rest = 1.0 - reference[..dimension].iter().sum::<f64>();
            let inside = reference[..dimension].iter().copied().fold(rest, f64::min);
            if self.mesh.is_surface() {
                // The third coordinate is the distance from the surface.
                inside.min(-reference[2].abs() / shape.size())
            } else {
                inside
            }
        };
        if let Some(guess) = guess.filter(|&guess| depth(guess) > 0.0) {
            return Some(guess);
        }
        let (mut best, mut cell) = (f64::NEG_INFINITY, 0);
        let is_allowed = |cell: usize| {
            domains.is_none_or(|domains| domains.contains(&self.mesh.cell_domain(cell)))
        };
        let tree = self.cell_tree.get_or_init(|| CellTree::new(&self.mesh));
        // Barycentric coordinates change by one within the size of a cell.
        let margin = tolerance * (dimension + 1) as f64;
        tree.visit(position, margin, &mut |candidate| {
            if !is_allowed(candidate) {
                return;
            }
            let value = depth(candidate);
            if value > best || value == best && candidate < cell {
                (best, cell) = (value, candidate);
            }
        });
        if best < -tolerance || position[self.mesh.axes()..].iter().any(|&x| x != 0.0) {
            return None;
        }
        Some(cell)
    }
}
