use std::collections::HashSet;

use weakform_linalg::CsrMatrix;
use weakform_mesh::{BoundaryId, EDGE_VERTICES, FACE_VERTICES, Mesh, Point};
use weakform_symbolic::{Expr, FieldId, Graph, NodeId, Part, Program, Slot, Symbol};

use crate::basis::{Order, Table};
use crate::{Error, quadrature};

/// Part of the mesh over which a term is integrated.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Region {
    Volume,
    Boundary(BoundaryId),
}

/// Handle to a field of a [`Problem`], used to refer to it in expressions.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Field {
    id: FieldId,
    components: usize,
}

impl Field {
    pub fn id(self) -> FieldId {
        self.id
    }

    pub fn components(self) -> usize {
        self.components
    }

    /// The slot for the value of a component.
    pub fn value_slot(self, component: usize) -> Slot {
        self.slot(component, Part::Value)
    }

    /// The slot for the derivative of a component along a coordinate axis.
    pub fn derivative_slot(self, component: usize, axis: usize) -> Slot {
        assert!(axis < 3, "axis {axis} out of range");
        self.slot(component, Part::Derivative(axis))
    }

    fn slot(self, component: usize, part: Part) -> Slot {
        assert!(
            component < self.components,
            "component {component} out of range"
        );
        Slot {
            field: self.id,
            component,
            part,
        }
    }

    pub fn value(self, component: usize) -> Expr {
        Expr::symbol(Symbol::Field(self.value_slot(component)))
    }

    pub fn derivative(self, component: usize, axis: usize) -> Expr {
        Expr::symbol(Symbol::Field(self.derivative_slot(component, axis)))
    }
}

pub(crate) struct FieldData {
    pub name: String,
    pub components: usize,
    pub order: Order,
    /// Index of the first degree of freedom.
    pub offset: usize,
}

struct Term {
    region: Region,
    test: Slot,
    coefficient: Expr,
}

struct Constraint {
    field: Field,
    component: usize,
    boundary: BoundaryId,
    value: Expr,
}

/// Values of all degrees of freedom.
#[derive(Clone, Debug)]
pub struct State(pub(crate) Vec<f64>);

/// A coupled system of partial differential equations on a mesh.
pub struct Problem {
    mesh: Mesh,
    fields: Vec<FieldData>,
    terms: Vec<Term>,
    constraints: Vec<Constraint>,
}

/// Terms over one region, compiled for assembly.
pub(crate) struct Kernel {
    region: Region,
    /// Evaluates the residual coefficients followed by the Jacobian coefficients.
    program: Program,
    tests: Vec<Slot>,
    /// Index into `tests` and trial slot of each Jacobian coefficient.
    jacobian: Vec<(usize, Slot)>,
}

/// Affine map from the reference tetrahedron to a cell.
struct Geometry {
    origin: Point,
    /// Column `d` is the image of reference axis `d`.
    columns: [Point; 3],
    /// Row `d` is the physical gradient of reference coordinate `d`.
    inverse: [Point; 3],
    determinant: f64,
}

fn cross(a: Point, b: Point) -> Point {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

fn subtract(a: Point, b: Point) -> Point {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

impl Geometry {
    fn new([a, b, c, d]: [Point; 4]) -> Self {
        let columns = [b, c, d].map(|p| subtract(p, a));
        let normal = cross(columns[1], columns[2]);
        let determinant: f64 = (0..3).map(|i| columns[0][i] * normal[i]).sum();
        let inverse = [
            normal,
            cross(columns[2], columns[0]),
            cross(columns[0], columns[1]),
        ]
        .map(|row| row.map(|value| value / determinant));
        Geometry {
            origin: a,
            columns,
            inverse,
            determinant,
        }
    }

    fn map(&self, reference: Point) -> Point {
        [0, 1, 2].map(|i| {
            self.origin[i]
                + (0..3)
                    .map(|d| self.columns[d][i] * reference[d])
                    .sum::<f64>()
        })
    }

    fn physical_table(&self, reference: &Table) -> Table {
        let mut table = *reference;
        for i in 0..3 {
            table[i + 1] = std::array::from_fn(|n| {
                (0..3)
                    .map(|d| self.inverse[d][i] * reference[d + 1][n])
                    .sum()
            });
        }
        table
    }
}

/// Quantities at one evaluation point inside a cell.
struct EvaluationPoint {
    position: Point,
    normal: Point,
    /// Physical basis tables for linear and quadratic fields.
    tables: [Table; 2],
}

fn table_index(order: Order) -> usize {
    match order {
        Order::Linear => 0,
        Order::Quadratic => 1,
    }
}

fn table_row(part: Part) -> usize {
    match part {
        Part::Value => 0,
        Part::Derivative(axis) => axis + 1,
    }
}

/// A point in the reference cell with precomputed basis functions.
pub(crate) struct ReferencePoint {
    position: Point,
    weight: f64,
    tables: [Table; 2],
}

impl ReferencePoint {
    pub(crate) fn new(position: Point, weight: f64) -> Self {
        ReferencePoint {
            position,
            weight,
            tables: [Order::Linear, Order::Quadratic].map(|order| order.tabulate(position)),
        }
    }
}

/// Quadrature points in the reference cell: for the volume, or for each local face.
fn reference_points(region: Region, degree: usize) -> Vec<Vec<ReferencePoint>> {
    match region {
        Region::Volume => vec![
            quadrature::tetrahedron(degree)
                .iter()
                .map(|q| ReferencePoint::new(q.position, q.weight))
                .collect(),
        ],
        Region::Boundary(_) => {
            let vertices = crate::basis::reference_nodes();
            FACE_VERTICES
                .iter()
                .map(|&face| {
                    let [a, b, c] = face.map(|v| vertices[v]);
                    quadrature::triangle(degree)
                        .iter()
                        .map(|q| {
                            let [u, v] = q.position;
                            let position =
                                [0, 1, 2].map(|i| a[i] + u * (b[i] - a[i]) + v * (c[i] - a[i]));
                            ReferencePoint::new(position, q.weight)
                        })
                        .collect()
                })
                .collect()
        }
    }
}

/// Residual vector and scale information produced by assembly.
pub(crate) struct Residual {
    pub values: Vec<f64>,
    /// Sum of the magnitudes of all contributions to each entry.
    pub magnitudes: Vec<f64>,
}

impl Problem {
    pub fn new(mesh: Mesh) -> Self {
        Problem {
            mesh,
            fields: Vec::new(),
            terms: Vec::new(),
            constraints: Vec::new(),
        }
    }

    pub fn mesh(&self) -> &Mesh {
        &self.mesh
    }

    /// Adds an unknown function with the given number of components.
    pub fn add_field(&mut self, name: &str, components: usize, order: Order) -> Field {
        assert!(components > 0);
        let offset = self.dof_count();
        self.fields.push(FieldData {
            name: name.to_owned(),
            components,
            order,
            offset,
        });
        Field {
            id: FieldId(self.fields.len() - 1),
            components,
        }
    }

    /// Adds the integral of `coefficient * test` over `region` to the residual.
    ///
    /// The solution makes the sum of all such integrals vanish for every test
    /// function; `test` selects its value or one of its derivatives.
    pub fn add_term(&mut self, region: Region, test: Slot, coefficient: Expr) {
        self.terms.push(Term {
            region,
            test,
            coefficient,
        });
    }

    /// Prescribes a component on a boundary as a function of the coordinates.
    ///
    /// Where boundaries meet, the constraint added last takes precedence.
    pub fn constrain(
        &mut self,
        field: Field,
        component: usize,
        boundary: BoundaryId,
        value: impl Into<Expr>,
    ) {
        assert!(component < field.components);
        self.constraints.push(Constraint {
            field,
            component,
            boundary,
            value: value.into(),
        });
    }

    pub(crate) fn fields(&self) -> &[FieldData] {
        &self.fields
    }

    pub(crate) fn node_count(&self, order: Order) -> usize {
        match order {
            Order::Linear => self.mesh.vertices().len(),
            Order::Quadratic => self.mesh.vertices().len() + self.mesh.edges().len(),
        }
    }

    /// The range of degrees of freedom that belong to a field.
    pub(crate) fn dof_range(&self, field: &FieldData) -> std::ops::Range<usize> {
        field.offset..field.offset + self.node_count(field.order) * field.components
    }

    pub fn dof_count(&self) -> usize {
        self.fields.last().map_or(0, |f| self.dof_range(f).end)
    }

    fn cell_node(&self, cell: usize, local: usize) -> usize {
        if local < 4 {
            self.mesh.cells()[cell][local]
        } else {
            self.mesh.vertices().len() + self.mesh.cell_edges()[cell][local - 4]
        }
    }

    /// Writes the degrees of freedom of a field in a cell, components varying fastest.
    fn cell_dofs(&self, field: &FieldData, cell: usize, dofs: &mut Vec<usize>) {
        for local in 0..field.order.node_count() {
            let first = field.offset + self.cell_node(cell, local) * field.components;
            dofs.extend(first..first + field.components);
        }
    }

    /// A state with all fields set to zero.
    pub fn zero_state(&self) -> State {
        State(vec![0.0; self.dof_count()])
    }

    /// Sets one component of a field by interpolating a function of the coordinates.
    pub fn interpolate(
        &self,
        state: &mut State,
        field: Field,
        component: usize,
        value: &Expr,
    ) -> Result<(), Error> {
        assert!(component < field.components);
        let data = &self.fields[field.id.0];
        let function = CoordinateFunction::new(value)?;
        let mut scratch = Vec::new();
        for node in 0..self.node_count(data.order) {
            state.0[data.offset + node * data.components + component] =
                function.evaluate(self.node_position(node), &mut scratch);
        }
        Ok(())
    }

    /// Position of a vertex or, for higher indices, an edge midpoint.
    pub(crate) fn node_position(&self, node: usize) -> Point {
        let vertices = self.mesh.vertices();
        match node.checked_sub(vertices.len()) {
            None => vertices[node],
            Some(edge) => {
                let [a, b] = self.mesh.edges()[edge].map(|v| vertices[v]);
                [0, 1, 2].map(|i| (a[i] + b[i]) / 2.0)
            }
        }
    }

    /// Value of a field component at a vertex or, for higher indices, an edge midpoint.
    pub(crate) fn node_value(
        &self,
        state: &State,
        field: &FieldData,
        component: usize,
        node: usize,
    ) -> f64 {
        let value = |node| state.0[field.offset + node * field.components + component];
        match (field.order, node.checked_sub(self.mesh.vertices().len())) {
            (Order::Linear, Some(edge)) => {
                let [a, b] = self.mesh.edges()[edge];
                (value(a) + value(b)) / 2.0
            }
            _ => value(node),
        }
    }

    /// Writes the prescribed values into `state` and returns which entries are fixed.
    pub(crate) fn apply_constraints(&self, state: &mut State) -> Result<Vec<bool>, Error> {
        let mut fixed = vec![false; self.dof_count()];
        let mut scratch = Vec::new();
        for constraint in &self.constraints {
            let data = &self.fields[constraint.field.id.0];
            let function = CoordinateFunction::new(&constraint.value)?;
            for face in self.mesh.boundary_faces() {
                if face.boundary != constraint.boundary {
                    continue;
                }
                let corners = FACE_VERTICES[face.local_face];
                let edges = (0..6)
                    .filter(|&e| EDGE_VERTICES[e].iter().all(|v| corners.contains(v)))
                    .map(|e| e + 4);
                for local in corners.into_iter().chain(edges) {
                    if local >= data.order.node_count() {
                        continue;
                    }
                    let node = self.cell_node(face.cell, local);
                    let dof = data.offset + node * data.components + constraint.component;
                    fixed[dof] = true;
                    state.0[dof] = function.evaluate(self.node_position(node), &mut scratch);
                }
            }
        }
        Ok(fixed)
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
                            let Symbol::Field(trial) = *symbol else {
                                continue;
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

    fn check_symbols(&self, program: &Program, region: Region) -> Result<(), Error> {
        for symbol in program.symbols() {
            match symbol {
                Symbol::Normal(_) if region == Region::Volume => return Err(Error::NormalInVolume),
                Symbol::Field(slot)
                    if self
                        .fields
                        .get(slot.field.0)
                        .is_none_or(|field| slot.component >= field.components) =>
                {
                    return Err(Error::InvalidSymbol(format!(
                        "{slot:?} does not belong to this problem"
                    )));
                }
                _ => {}
            }
        }
        Ok(())
    }

    /// Creates a zero matrix with an entry for every coupling in the kernels.
    pub(crate) fn create_matrix(&self, kernels: &[Kernel]) -> CsrMatrix {
        let coupled: HashSet<(usize, usize)> = kernels
            .iter()
            .flat_map(|kernel| {
                kernel
                    .jacobian
                    .iter()
                    .map(|&(test, trial)| (kernel.tests[test].field.0, trial.field.0))
            })
            .collect();
        let node_count = self.node_count(Order::Quadratic);
        let mut node_cells: Vec<Vec<usize>> = vec![Vec::new(); node_count];
        for cell in 0..self.mesh.cells().len() {
            for local in 0..10 {
                node_cells[self.cell_node(cell, local)].push(cell);
            }
        }
        let size = self.dof_count();
        let mut row_starts = Vec::with_capacity(size + 1);
        row_starts.push(0);
        let mut columns: Vec<u32> = Vec::new();
        let mut dofs = Vec::new();
        for (row_field, data) in self.fields.iter().enumerate() {
            for cells in &node_cells[..self.node_count(data.order)] {
                // All components of a node couple to the same columns.
                dofs.clear();
                for &cell in cells {
                    for (column_field, column_data) in self.fields.iter().enumerate() {
                        // The diagonal block is always present to hold constraint rows.
                        if row_field == column_field || coupled.contains(&(row_field, column_field))
                        {
                            self.cell_dofs(column_data, cell, &mut dofs);
                        }
                    }
                }
                dofs.sort_unstable();
                dofs.dedup();
                for _ in 0..data.components {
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
    fn quadrature_degree(&self) -> usize {
        // One more than the product of two basis functions, as an allowance for
        // coefficients that vary within a cell.
        1 + 2 * self
            .fields
            .iter()
            .map(|f| f.order.degree())
            .max()
            .unwrap_or(1)
    }

    /// Cells of a region with the boundary face involved, if any.
    fn elements(&self, region: Region) -> Vec<(usize, Option<usize>)> {
        match region {
            Region::Volume => (0..self.mesh.cells().len())
                .map(|cell| (cell, None))
                .collect(),
            Region::Boundary(boundary) => self
                .mesh
                .boundary_faces()
                .iter()
                .filter(|face| face.boundary == boundary)
                .map(|face| (face.cell, Some(face.local_face)))
                .collect(),
        }
    }

    /// Volume or area scale of an element and its outward normal, if on the boundary.
    fn measure(&self, cell: usize, face: Option<usize>, geometry: &Geometry) -> (f64, Point) {
        let Some(face) = face else {
            return (geometry.determinant, [f64::NAN; 3]);
        };
        let points = self.mesh.cell_points(cell);
        let [a, b, c] = FACE_VERTICES[face].map(|v| points[v]);
        let normal = cross(subtract(b, a), subtract(c, a));
        let length = normal.iter().map(|n| n * n).sum::<f64>().sqrt();
        (length, normal.map(|n| n / length))
    }

    /// Gathers the values of the program's symbols at a point of a cell.
    fn gather_inputs(
        &self,
        program: &Program,
        point: &EvaluationPoint,
        cell: usize,
        state: &State,
        inputs: &mut Vec<f64>,
    ) {
        inputs.clear();
        inputs.extend(program.symbols().iter().map(|symbol| match *symbol {
            Symbol::Coordinate(axis) => point.position[axis],
            Symbol::Normal(axis) => point.normal[axis],
            Symbol::Field(slot) => {
                let field = &self.fields[slot.field.0];
                let basis = &point.tables[table_index(field.order)][table_row(slot.part)];
                (0..field.order.node_count())
                    .map(|local| {
                        let node = self.cell_node(cell, local);
                        let dof = field.offset + node * field.components + slot.component;
                        basis[local] * state.0[dof]
                    })
                    .sum()
            }
        }));
    }

    /// Assembles the residual and, if a matrix is given, adds the Jacobian to it.
    pub(crate) fn assemble(
        &self,
        kernels: &[Kernel],
        state: &State,
        mut matrix: Option<&mut CsrMatrix>,
    ) -> Residual {
        let size = self.dof_count();
        let mut residual = Residual {
            values: vec![0.0; size],
            magnitudes: vec![0.0; size],
        };
        // Position of each field in the local vectors of a cell.
        let mut local_offsets = Vec::new();
        let mut local_size = 0;
        for field in &self.fields {
            local_offsets.push(local_size);
            local_size += field.order.node_count() * field.components;
        }
        let mut local_matrix = vec![0.0; local_size * local_size];
        let mut dofs = Vec::new();
        let mut inputs = Vec::new();
        let mut registers = Vec::new();
        for kernel in kernels {
            let mut blocks: Vec<(usize, usize)> = kernel
                .jacobian
                .iter()
                .map(|&(test, trial)| (kernel.tests[test].field.0, trial.field.0))
                .collect();
            blocks.sort_unstable();
            blocks.dedup();
            let mut outputs = vec![0.0; kernel.tests.len() + kernel.jacobian.len()];
            let points = reference_points(kernel.region, self.quadrature_degree());
            for (cell, face) in self.elements(kernel.region) {
                let geometry = Geometry::new(self.mesh.cell_points(cell));
                let (measure, normal) = self.measure(cell, face, &geometry);
                dofs.clear();
                for field in &self.fields {
                    self.cell_dofs(field, cell, &mut dofs);
                }
                local_matrix.fill(0.0);
                for reference in &points[face.unwrap_or(0)] {
                    let point = EvaluationPoint {
                        position: geometry.map(reference.position),
                        normal,
                        tables: reference
                            .tables
                            .each_ref()
                            .map(|table| geometry.physical_table(table)),
                    };
                    let weight = reference.weight * measure;
                    self.gather_inputs(&kernel.program, &point, cell, state, &mut inputs);
                    kernel
                        .program
                        .evaluate(&inputs, &mut registers, &mut outputs);
                    let lookup = |slot: Slot| {
                        let field = &self.fields[slot.field.0];
                        let table = &point.tables[table_index(field.order)][table_row(slot.part)];
                        let first = local_offsets[slot.field.0] + slot.component;
                        (&table[..field.order.node_count()], first, field.components)
                    };
                    let (coefficients, derivatives) = outputs.split_at(kernel.tests.len());
                    for (&test, coefficient) in kernel.tests.iter().zip(coefficients) {
                        let (basis, first, stride) = lookup(test);
                        for (local, value) in basis.iter().enumerate() {
                            let dof = dofs[first + local * stride];
                            let contribution = weight * coefficient * value;
                            residual.values[dof] += contribution;
                            residual.magnitudes[dof] += contribution.abs();
                        }
                    }
                    if matrix.is_none() {
                        continue;
                    }
                    for (&(test, trial), derivative) in kernel.jacobian.iter().zip(derivatives) {
                        let (test_basis, test_first, test_stride) = lookup(kernel.tests[test]);
                        let (trial_basis, trial_first, trial_stride) = lookup(trial);
                        for (i, test_value) in test_basis.iter().enumerate() {
                            let row = (test_first + i * test_stride) * local_size;
                            let factor = weight * derivative * test_value;
                            for (j, trial_value) in trial_basis.iter().enumerate() {
                                local_matrix[row + trial_first + j * trial_stride] +=
                                    factor * trial_value;
                            }
                        }
                    }
                }
                let Some(matrix) = matrix.as_deref_mut() else {
                    continue;
                };
                let range = |field: usize| {
                    let data = &self.fields[field];
                    let start = local_offsets[field];
                    start..start + data.order.node_count() * data.components
                };
                for &(row_field, column_field) in &blocks {
                    for i in range(row_field) {
                        for j in range(column_field) {
                            matrix.add(dofs[i], dofs[j], local_matrix[i * local_size + j]);
                        }
                    }
                }
            }
        }
        residual
    }

    /// Integrates an expression over a region for a given state.
    ///
    /// Polynomials up to `degree` in the coordinates are integrated exactly.
    pub fn integrate(
        &self,
        state: &State,
        region: Region,
        integrand: &Expr,
        degree: usize,
    ) -> Result<f64, Error> {
        let mut graph = Graph::default();
        let root = graph.insert(integrand);
        let program = graph.compile(&[root]);
        self.check_symbols(&program, region)?;
        let points = reference_points(region, degree);
        let (mut inputs, mut registers) = (Vec::new(), Vec::new());
        let mut total = 0.0;
        for (cell, face) in self.elements(region) {
            let geometry = Geometry::new(self.mesh.cell_points(cell));
            let (measure, normal) = self.measure(cell, face, &geometry);
            for reference in &points[face.unwrap_or(0)] {
                let point = EvaluationPoint {
                    position: geometry.map(reference.position),
                    normal,
                    tables: reference
                        .tables
                        .each_ref()
                        .map(|table| geometry.physical_table(table)),
                };
                self.gather_inputs(&program, &point, cell, state, &mut inputs);
                let mut value = [0.0];
                program.evaluate(&inputs, &mut registers, &mut value);
                total += reference.weight * measure * value[0];
            }
        }
        Ok(total)
    }

    /// Evaluates an expression at all vertices and edge midpoints.
    ///
    /// Derivatives of fields jump between cells; the result is their average
    /// over the adjacent cells, weighted by volume.
    pub fn nodal_average(&self, state: &State, expr: &Expr) -> Result<Vec<f64>, Error> {
        let mut graph = Graph::default();
        let root = graph.insert(expr);
        let program = graph.compile(&[root]);
        self.check_symbols(&program, Region::Volume)?;
        let points = crate::basis::reference_nodes().map(|p| ReferencePoint::new(p, 0.0));
        let count = self.node_count(Order::Quadratic);
        let (mut sums, mut weights) = (vec![0.0; count], vec![0.0; count]);
        let (mut inputs, mut registers) = (Vec::new(), Vec::new());
        for cell in 0..self.mesh.cells().len() {
            let geometry = Geometry::new(self.mesh.cell_points(cell));
            for (local, reference) in points.iter().enumerate() {
                let point = EvaluationPoint {
                    position: geometry.map(reference.position),
                    normal: [f64::NAN; 3],
                    tables: reference
                        .tables
                        .each_ref()
                        .map(|table| geometry.physical_table(table)),
                };
                self.gather_inputs(&program, &point, cell, state, &mut inputs);
                let mut value = [0.0];
                program.evaluate(&inputs, &mut registers, &mut value);
                let node = self.cell_node(cell, local);
                sums[node] += geometry.determinant * value[0];
                weights[node] += geometry.determinant;
            }
        }
        Ok(sums.iter().zip(&weights).map(|(s, w)| s / w).collect())
    }
}

/// A compiled function of the coordinates only.
struct CoordinateFunction {
    program: Program,
    axes: Vec<usize>,
}

impl CoordinateFunction {
    fn new(expr: &Expr) -> Result<Self, Error> {
        let mut graph = Graph::default();
        let root = graph.insert(expr);
        let program = graph.compile(&[root]);
        let axes = program
            .symbols()
            .iter()
            .map(|symbol| match symbol {
                Symbol::Coordinate(axis) => Ok(*axis),
                other => Err(Error::InvalidSymbol(format!(
                    "a prescribed value may only depend on coordinates, not on {other:?}"
                ))),
            })
            .collect::<Result<_, _>>()?;
        Ok(CoordinateFunction { program, axes })
    }

    fn evaluate(&self, position: Point, scratch: &mut Vec<f64>) -> f64 {
        let mut inputs = [0.0; 3];
        for (input, &axis) in inputs.iter_mut().zip(&self.axes) {
            *input = position[axis];
        }
        let mut value = [0.0];
        self.program
            .evaluate(&inputs[..self.axes.len()], scratch, &mut value);
        value[0]
    }
}
