use std::collections::{BTreeMap, HashMap, HashSet};
use std::sync::{Arc, Mutex, OnceLock};

use weakform_geometry::vector::{cross, dot, sub};
use weakform_linalg::Analysis;
use weakform_mesh::{
    BoundaryFacet, BoundaryId, CellTree, DomainId, Mesh, Point, facet_vertices, match_points, unite,
};
use weakform_symbolic::{Expr, FieldId, Graph, Part, Program, Slot, Symbol};

use crate::Error;
use crate::basis::Element;
use crate::distant::PreparedSource;
use crate::division::Division;
use crate::exterior::ExteriorPart;
use crate::meeting::Meeting;

/// Part of the mesh over which a term is integrated.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Region {
    /// All cells.
    Volume,
    /// The cells of one domain.
    Domain(DomainId),
    /// The facets of a boundary or interface. At an interface, fields are taken
    /// from the cell that its normal points out of, and [`Field::neighbor`] gives
    /// access to the other one.
    Boundary(BoundaryId),
    /// The facets of a boundary or interface that touch a domain, seen from
    /// that domain.
    Side(BoundaryId, DomainId),
    /// All facets between two cells, visited once from each side.
    ///
    /// Test functions and fields belong to the current side, and
    /// [`Field::neighbor`] gives access to the other one.
    InnerFacets,
    /// All facets between two cells of the same domain, like [`Region::InnerFacets`].
    InnerFacetsOf(DomainId),
    /// Control volumes around the vertices of a domain, which only suit linear fields.
    ///
    /// The value of a field is that at the vertex, and its derivative an average over
    /// the volume. Only values of test functions are possible: that of the volume is one
    /// inside of it and zero elsewhere, so that a term is the balance of the volume.
    Volumes(DomainId),
    /// The faces between these control volumes, visited once from each side.
    ///
    /// Fields and test functions belong to the current side, and [`Field::neighbor`] gives
    /// access to the other one. A flux through a face leaves one volume and enters the
    /// other if its formula changes its sign when both sides are swapped. The normal
    /// points to the other side, [`cell_size`] is the distance to it, and [`offset`] the
    /// way.
    ///
    /// [`Field::ahead`] is the best way to use gradients here, because the Jacobian neglects
    /// how other derivatives depend on the values.
    VolumeFaces(DomainId),
    /// The parts of the facets of a boundary or interface that belong to the control volumes
    /// of a domain, seen from that domain like [`Region::Side`].
    ///
    /// Only the values at the vertices count, so that a flux through the boundary depends on
    /// the volume it leaves and not on others. Curved facets are straight, like the volumes.
    /// At an axis of symmetry, the first coordinate is that of the middle of the part.
    /// [`Symbol::Offset`] is the way to the place where fluxes that change along the boundary
    /// count for the part.
    VolumeSides(BoundaryId, DomainId),
    /// Where two bodies meet in their current shape, as seen from one of them, see
    /// [`Problem::add_meeting`].
    ///
    /// The integral is always taken over the initial shape of the first surface, whose
    /// normal the second one sees reversed. Points that are not close to the other surface
    /// do not belong to the region. [`Symbol::Offset`] is the way to the other side
    /// before any displacement.
    Meeting(usize, usize),
    /// What some domains have in common with others that lie at the same place, as seen from
    /// one of both, see [`Problem::add_overlap`].
    ///
    /// Fields and test functions belong to the cells of the current side, and
    /// [`Field::neighbor`] gives access to the other ones.
    Overlap(usize, usize),
}

impl Region {
    /// Replaces what the region already determines in an expression.
    pub(crate) fn resolve(self, expr: &Expr) -> Expr {
        expr.substitute(&|symbol| match (symbol, self) {
            (
                Symbol::Boundary(index),
                Region::Boundary(own) | Region::Side(own, _) | Region::VolumeSides(own, _),
            ) => Some(f64::from(u8::from(own.0 == index)).into()),
            (Symbol::Boundary(_), _) => Some(0.0.into()),
            _ => None,
        })
    }

    /// Whether the region consists of facets inside of domains.
    pub fn is_inner(self) -> bool {
        matches!(self, Region::InnerFacets | Region::InnerFacetsOf(_))
    }

    /// Whether the region belongs to a boundary or interface.
    pub(crate) fn is_on_boundary(self) -> bool {
        matches!(
            self,
            Region::Boundary(_) | Region::Side(..) | Region::VolumeSides(..) | Region::Meeting(..)
        )
    }

    pub(crate) fn is_cells(self) -> bool {
        matches!(self, Region::Volume | Region::Domain(_))
    }

    pub(crate) fn is_facets(self) -> bool {
        !matches!(
            self,
            Region::Volume | Region::Domain(_) | Region::Volumes(_) | Region::Overlap(..)
        )
    }

    /// The number of the meeting or overlap that the region is a side of.
    pub(crate) fn meeting(&self) -> Option<usize> {
        match *self {
            Region::Meeting(index, _) | Region::Overlap(index, _) => Some(index),
            _ => None,
        }
    }

    /// The domain whose control volumes or faces between them the region consists of.
    pub fn volumes_of(self) -> Option<DomainId> {
        match self {
            Region::Volumes(domain) | Region::VolumeFaces(domain) => Some(domain),
            _ => None,
        }
    }
}

/// Meaning of the coordinates.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Coordinates {
    Cartesian,
    /// Coordinate 0 is the distance from the axis and coordinate 1 runs along
    /// it. Integrals extend over the full circumference.
    Axisymmetric,
}

/// Handle to a field of a [`Problem`], used to refer to it in expressions.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Field {
    id: FieldId,
    components: usize,
}

impl Field {
    pub(crate) fn from_index(index: usize, components: usize) -> Self {
        Field {
            id: FieldId(index),
            components,
        }
    }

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

    /// The time derivative of a component.
    pub fn rate(self, component: usize) -> Expr {
        Expr::symbol(Symbol::Field(self.slot(component, Part::Rate)))
    }

    /// The time derivative of a derivative along a coordinate axis.
    pub fn derivative_rate(self, component: usize, axis: usize) -> Expr {
        assert!(axis < 3, "axis {axis} out of range");
        let part = Part::DerivativeRate(axis);
        Expr::symbol(Symbol::Field(self.slot(component, part)))
    }

    /// The derivative of a component on the other side of an inner facet.
    pub fn neighbor_derivative(self, component: usize, axis: usize) -> Expr {
        Expr::symbol(Symbol::Neighbor(self.derivative_slot(component, axis)))
    }

    /// How much a component would change on the way to the center of the other control
    /// volume with the gradient in the current one, see [`Region::VolumeFaces`].
    pub fn ahead(self, component: usize) -> Expr {
        Expr::symbol(Symbol::Field(self.slot(component, Part::Ahead)))
    }

    /// The same with the gradient in the other control volume.
    pub fn neighbor_ahead(self, component: usize) -> Expr {
        Expr::symbol(Symbol::Neighbor(self.slot(component, Part::Ahead)))
    }

    /// The time derivative of a component on the other side of an inner facet.
    pub fn neighbor_rate(self, component: usize) -> Expr {
        Expr::symbol(Symbol::Neighbor(self.slot(component, Part::Rate)))
    }

    /// The value of a component on the other side of an inner facet.
    pub fn neighbor(self, component: usize) -> Expr {
        Expr::symbol(Symbol::Neighbor(self.value_slot(component)))
    }
}

#[derive(Clone)]
pub(crate) struct FieldData {
    pub name: String,
    pub components: usize,
    pub element: Element,
    /// Index of the first degree of freedom.
    pub offset: usize,
    /// Number of degrees of freedom per node.
    pub stride: usize,
    /// Where the field exists, if not everywhere.
    pub domains: Option<Vec<DomainId>>,
    /// Whether rates may jump, so that they are taken from the last step alone.
    pub is_sudden: bool,
    /// Whether each component is carried from cell to cell on its own.
    pub is_swept: bool,
    /// Lists of groups of components of such a field that depend on each other. Without any, each
    /// one is on its own.
    pub groups: Vec<Vec<Vec<usize>>>,
    /// Whether it stays part of linear systems though its equations hold in each cell.
    pub is_kept: bool,
    /// Smaller values count as almost zero.
    pub typical_size: f64,
    /// Size of what equations add to the values, which rounding errors depend on.
    pub reference: f64,
    /// Limits changes in an iteration of the solver.
    pub largest_change: f64,
    /// Another field and a number, by which the difference to it is divided in an exponential.
    pub exponent: Option<(FieldId, f64)>,
    /// Boundaries across which the field may jump.
    pub gaps: Vec<BoundaryId>,
    /// Nodes in addition to those of the mesh, one on each further side of a gap,
    /// given by the node at the same place.
    pub copies: Vec<usize>,
    /// The nodes of cells that use copies.
    pub moved: HashMap<usize, Vec<usize>>,
    /// For each node, the one whose values it shares. Empty if all are independent.
    pub united: Vec<usize>,
    /// Set if the field only exists on boundaries.
    pub facets: Option<FacetNodes>,
    /// Boundaries where the field exists in addition to its domains.
    pub beyond: Vec<BoundaryId>,
}

/// The nodes of a field that only exists on some boundaries. There may be few of them
/// compared to those of the mesh, so that they have numbers of their own.
#[derive(Clone)]
pub(crate) struct FacetNodes {
    /// The number of each node of the mesh.
    numbers: HashMap<usize, usize>,
    pub nodes: Vec<usize>,
}

impl FacetNodes {
    /// The number of a node that stands for all places without the field.
    pub fn void(&self) -> usize {
        self.nodes.len()
    }

    pub fn number(&self, node: usize) -> Option<usize> {
        self.numbers.get(&node).copied()
    }
}

/// A facet as part of a surface in space.
#[derive(Clone, Copy)]
pub(crate) struct SurfaceShape {
    pub size: f64,
    pub bend: f64,
    /// Two perpendicular directions in the plane of its corners.
    pub axes: [Point; 2],
}

#[derive(Clone)]
pub(crate) struct Term {
    pub region: Region,
    pub test: Slot,
    pub coefficient: Expr,
}

#[derive(Clone)]
pub(crate) enum Constraint {
    Component {
        field: Field,
        component: usize,
        boundary: BoundaryId,
        /// Set if only the edge between both boundaries matters.
        other: Option<BoundaryId>,
        value: Expr,
    },
    Tangential {
        field: Field,
        boundary: BoundaryId,
        value: Vec<Expr>,
    },
    Point {
        field: Field,
        component: usize,
        position: Point,
        value: Expr,
    },
}

impl Constraint {
    /// The formulas of the prescribed values.
    pub fn values_mut(&mut self) -> &mut [Expr] {
        match self {
            Constraint::Component { value, .. } | Constraint::Point { value, .. } => {
                std::slice::from_mut(value)
            }
            Constraint::Tangential { value, .. } => value,
        }
    }
}

/// Values of all degrees of freedom at one time.
#[derive(Clone, Debug)]
pub struct State {
    pub(crate) values: Vec<f64>,
    pub(crate) rates: Vec<f64>,
    pub time: f64,
    /// The time since the previous step, or 1 without one.
    pub time_step: f64,
    /// Whether the state gradually approaches a stationary one, see [`delayed`](crate::delayed).
    pub is_approaching: bool,
    /// Set if the state is a moment of an [`Oscillation`](crate::Oscillation).
    pub angular_frequency: f64,
}

impl State {
    /// Whether all values are the same as those of another state.
    pub fn is_same(&self, other: &State) -> bool {
        self.time == other.time && self.values == other.values && self.rates == other.rates
    }

    /// The phase of an oscillation at the time of the state.
    pub(crate) fn phase(&self) -> f64 {
        self.angular_frequency * self.time
    }

    /// The same with all values and their rates multiplied by a factor.
    pub fn scaled(&self, factor: f64) -> State {
        let scale = |values: &[f64]| values.iter().map(|value| factor * value).collect();
        State {
            values: scale(&self.values),
            rates: scale(&self.rates),
            ..*self
        }
    }
}

/// A coupled system of partial differential equations on a mesh.
pub struct Problem {
    pub(crate) mesh: Mesh,
    /// Finds cells by position, once that is needed.
    pub(crate) cell_tree: Arc<OnceLock<CellTree>>,
    /// Domains whose cells also count as those of another one at the same place.
    copies: Vec<[DomainId; 2]>,
    /// Domains whose cells are divided as [`Problem::divide_layers_into_blocks`] says.
    blocky: Vec<DomainId>,
    pub(crate) coordinates: Coordinates,
    pub(crate) fields: Vec<FieldData>,
    pub(crate) terms: Vec<Term>,
    /// The element for what materials remember.
    pub(crate) samples: Element,
    /// The terms of all equations if these are only a part of them.
    given_terms: Vec<Term>,
    pub(crate) constraints: Vec<Constraint>,
    pub(crate) distant: Vec<Arc<PreparedSource>>,
    pub(crate) exteriors: Vec<ExteriorPart>,
    pub(crate) meetings: Vec<Meeting>,
    pub(crate) extra_degree: Option<usize>,
    /// The shapes of facets on which fields live, by cell and facet.
    surface_shapes: HashMap<(usize, usize), SurfaceShape>,
    /// Values that follow from the solution, see [`Problem::set_followers`].
    pub(crate) followers: Option<Followers>,
    /// How the last matrix was factorized, which often suits the next one.
    pub(crate) analysis: Mutex<Option<Analysis>>,
}

/// Changes values that follow from a state, given the number of times that this has been done
/// since the last step in time. Returns whether they already fit.
pub type Followers = Arc<dyn Fn(&Problem, &mut State, usize) -> Result<bool, Error> + Send + Sync>;

impl Problem {
    pub fn new(mesh: Mesh) -> Self {
        Problem::with_coordinates(mesh, Coordinates::Cartesian)
    }

    /// Lets values follow the solution in time that no equation describes.
    ///
    /// Each step is solved again until they fit. It begins with values that continue those of
    /// the last ones.
    pub fn set_followers(&mut self, followers: Followers) {
        self.followers = Some(followers);
    }

    /// Frees memory that only helps to solve the equations again.
    pub fn forget_matrix(&mut self) {
        self.analysis = Mutex::default();
    }

    /// Lets the cells of a domain also belong to another one at the same place, so that
    /// expressions for that one are valid in them.
    ///
    /// This concerns [`Symbol::Domain`], not regions.
    pub fn add_copy(&mut self, domain: DomainId, original: DomainId) {
        self.copies.push([domain, original]);
    }

    /// Lets control volumes in layers of flat cells be blocks, where they would otherwise
    /// contain an equal part of each cell.
    ///
    /// Hardly anything then flows between volumes that are only neighbors by a diagonal. Terms
    /// with [`Problem::exchange`] are only balances with equal parts.
    pub fn divide_layers_into_blocks(&mut self, domain: DomainId) {
        if !self.blocky.contains(&domain) {
            self.blocky.push(domain);
        }
    }

    /// How a cell is divided between the control volumes around its corners.
    pub(crate) fn division(&self, cell: usize) -> Division {
        match self.blocky.contains(&self.mesh.cell_domain(cell)) {
            true => Division::of_layers(&self.mesh, cell),
            false => Division::equal(self.mesh.dimension()),
        }
    }

    /// Whether what is in a domain also counts as in the one with an index.
    pub(crate) fn is_in(&self, domain: DomainId, index: usize) -> bool {
        domain.0 == index || self.copies.contains(&[domain, DomainId(index)])
    }

    /// Creates a problem that is symmetric around the axis `x = 0` of a planar mesh.
    ///
    /// # Panics
    /// If the mesh is not two-dimensional or extends to negative coordinates.
    pub fn axisymmetric(mesh: Mesh) -> Self {
        assert_eq!(
            mesh.dimension(),
            2,
            "axisymmetric problems need a planar mesh"
        );
        assert!(
            mesh.vertices().iter().all(|v| v[0] >= 0.0),
            "the distance from the axis must not be negative"
        );
        Problem::with_coordinates(mesh, Coordinates::Axisymmetric)
    }

    fn with_coordinates(mesh: Mesh, coordinates: Coordinates) -> Self {
        Problem {
            mesh,
            cell_tree: Arc::default(),
            copies: Vec::new(),
            blocky: Vec::new(),
            coordinates,
            fields: Vec::new(),
            terms: Vec::new(),
            samples: Element::CornerSamples,
            given_terms: Vec::new(),
            constraints: Vec::new(),
            distant: Vec::new(),
            exteriors: Vec::new(),
            meetings: Vec::new(),
            extra_degree: None,
            surface_shapes: HashMap::new(),
            followers: None,
            analysis: Mutex::default(),
        }
    }

    /// The value of a field with one component that a condition prescribes on a boundary.
    pub fn prescribed(&self, field: Field, boundary: BoundaryId) -> Option<&Expr> {
        self.constraints
            .iter()
            .find_map(|constraint| match constraint {
                Constraint::Component {
                    field: own,
                    boundary: place,
                    other: None,
                    value,
                    ..
                } if own.id() == field.id() && *place == boundary => Some(value),
                _ => None,
            })
    }

    /// Whether a condition prescribes a field on edges along a boundary.
    pub fn has_tangential_values(&self, field: Field, boundary: BoundaryId) -> bool {
        self.constraints.iter().any(|constraint| {
            matches!(constraint, Constraint::Tangential { field: own, boundary: place, .. }
                if own.id() == field.id() && *place == boundary)
        })
    }

    pub fn mesh(&self) -> &Mesh {
        &self.mesh
    }

    /// The number of coordinates, which is three for surfaces in space.
    pub fn dimension(&self) -> usize {
        self.mesh.axes()
    }

    pub fn coordinates(&self) -> Coordinates {
        self.coordinates
    }

    /// Sets the polynomial degree allowed for coefficients in the integration.
    ///
    /// The default is 1, and 0 for linear elements in a volume. It suffices for coefficients
    /// that vary little within a cell.
    pub fn set_coefficient_degree(&mut self, degree: usize) {
        self.extra_degree = Some(degree);
    }

    /// Adds an unknown function with the given number of components.
    ///
    /// # Panics
    /// If the number of components does not suit the element; fields on edges
    /// have as many as there are dimensions.
    pub fn add_field(&mut self, name: &str, components: usize, element: Element) -> Field {
        assert!(components > 0);
        let stride = if element.is_edge() {
            assert_eq!(
                components,
                self.mesh.dimension(),
                "edge elements represent vectors"
            );
            assert!(components > 1, "edge elements need two or three dimensions");
            1
        } else {
            components
        };
        let offset = self.dof_count();
        self.fields.push(FieldData {
            name: name.to_owned(),
            components,
            element,
            offset,
            stride,
            domains: None,
            is_sudden: false,
            is_swept: false,
            groups: Vec::new(),
            is_kept: false,
            typical_size: 0.0,
            reference: 0.0,
            largest_change: f64::INFINITY,
            exponent: None,
            gaps: Vec::new(),
            copies: Vec::new(),
            moved: HashMap::new(),
            united: Vec::new(),
            facets: None,
            beyond: Vec::new(),
        });
        Field {
            id: FieldId(self.fields.len() - 1),
            components,
        }
    }

    /// Tells that each component of a discontinuous field is carried from cell to cell in a
    /// direction of its own, and hardly depends on the others directly. Large linear systems
    /// are then solved along these directions.
    pub fn set_swept(&mut self, field: Field) {
        assert!(self.fields[field.id.0].element.is_cellwise());
        self.fields[field.id.0].is_swept = true;
    }

    /// The same if components depend on others. Those of a group depend on each other in a cell,
    /// and groups in the same list on each other without a circle.
    pub fn set_swept_in_groups(&mut self, field: Field, groups: Vec<Vec<Vec<usize>>>) {
        self.set_swept(field);
        self.fields[field.id.0].groups = groups;
    }

    /// Keeps a field in linear systems even if its equations hold in each cell on their own.
    ///
    /// This suits a sum over many components of another field on which all of them depend:
    /// without it, each of them would depend on all others.
    pub fn keep(&mut self, field: Field) {
        self.fields[field.id.0].is_kept = true;
    }

    /// Adds a field with the same nodes as another one, and tells where its unknowns begin.
    pub(crate) fn add_twin(&mut self, field: Field) -> (Field, usize) {
        let offset = self.dof_count();
        self.fields.push(FieldData {
            offset,
            exponent: None,
            typical_size: 0.0,
            reference: 0.0,
            ..self.data(field).clone()
        });
        let id = FieldId(self.fields.len() - 1);
        (Field { id, ..field }, offset)
    }

    /// The element that a field uses.
    pub fn element(&self, field: Field) -> Element {
        self.data(field).element
    }

    /// Declares that the rate of a field may change suddenly.
    ///
    /// Time steps are of first order for such a field. In return, a field whose
    /// rate becomes zero stops at once instead of continuing for some steps.
    pub fn expect_sudden_changes(&mut self, field: Field) {
        self.fields[field.id.0].is_sudden = true;
    }

    /// Limits a field to some domains. It is zero in all others.
    ///
    /// Only these domains may contribute terms to the equations of the field.
    pub fn restrict(&mut self, field: Field, domains: &[DomainId]) {
        self.fields[field.id.0].domains = Some(domains.to_vec());
    }

    /// Leaves a field only the nodes on some facets, given by a cell and the index of the facet.
    pub(crate) fn limit_to_facets(&mut self, field: Field, facets: &[(usize, usize)]) {
        let element = self.data(field).element;
        let mut nodes: Vec<usize> = Vec::new();
        for &(cell, facet) in facets {
            let locals = element
                .facet_nodes(self.mesh.dimension(), facet)
                .into_iter();
            nodes.extend(locals.map(|local| element.node(&self.mesh, cell, local)));
        }
        nodes.sort_unstable();
        nodes.dedup();
        let numbers = nodes.iter().enumerate().map(|(index, &node)| (node, index));
        let numbers = numbers.collect();
        self.fields[field.id.0].facets = Some(FacetNodes { numbers, nodes });
        self.number_unknowns();
    }

    /// Limits a field to some boundaries. It is zero everywhere else, and only terms on
    /// these boundaries may contribute to its equations.
    ///
    /// Terms can use the shape of the surface there, such as [`crate::cell_axis`].
    ///
    /// # Panics
    /// If the mesh does not have three dimensions, or the field has values inside of cells.
    pub fn restrict_to_boundaries(&mut self, field: Field, boundaries: &[BoundaryId]) {
        assert_eq!(self.mesh.dimension(), 3);
        let element = self.data(field).element;
        assert!(element.is_nodal() || element == Element::Facet);
        assert!(self.data(field).copies.is_empty());
        let facets = self.mesh.boundary_facets().iter();
        let facets = facets.filter(|facet| boundaries.contains(&facet.boundary));
        let facets: Vec<BoundaryFacet> = facets.copied().collect();
        let places: Vec<_> = facets.iter().map(|f| (f.cell, f.facet)).collect();
        self.limit_to_facets(field, &places);
        self.fields[field.id.0].beyond = boundaries.to_vec();

        let surface = self.mesh.surface(boundaries);
        for (index, facet) in facets.iter().enumerate() {
            let [a, b, c, end] = surface.cell_points(index);
            let [along, normal] = [sub(b, a), sub(end, a)];
            let first = along.map(|x| x / dot(along, along).sqrt());
            let area = dot(cross(along, sub(c, a)), normal).abs();
            let shape = SurfaceShape {
                size: area.sqrt(),
                bend: surface.cell_bend(index),
                axes: [first, cross(normal, first)],
            };
            self.surface_shapes.insert((facet.cell, facet.facet), shape);
        }
    }

    pub(crate) fn surface_shape(&self, cell: usize, facet: usize) -> Option<&SurfaceShape> {
        if self.surface_shapes.is_empty() {
            return None;
        }
        self.surface_shapes.get(&(cell, facet))
    }

    /// Lets a field that is limited to some domains also exist on boundaries of others.
    pub fn extend_to(&mut self, field: Field, boundaries: &[BoundaryId]) {
        self.fields[field.id.0].beyond.extend(boundaries);
    }

    /// The first unknowns of the nodes that stand for all places without a field.
    pub(crate) fn voids(&self) -> Vec<usize> {
        let fields = self.fields.iter();
        let voids = fields.filter_map(|field| {
            let facets = field.facets.as_ref()?;
            Some(field.offset + facets.void() * field.stride)
        });
        voids.collect()
    }

    /// Whether fields only exist on boundaries of a volume.
    pub(crate) fn has_surfaces(&self) -> bool {
        self.fields.iter().any(|field| field.facets.is_some())
    }

    /// The problem of only some fields, and their unknowns. It has no conditions, and
    /// coefficients still refer to all fields.
    pub(crate) fn part(&self, is_included: impl Fn(&FieldData) -> bool) -> (Problem, Vec<u32>) {
        let fields = self.fields.iter().filter(|field| is_included(field));
        let unknowns = fields.clone().flat_map(|field| self.dof_range(field));
        let unknowns = unknowns.map(|unknown| unknown as u32).collect();
        let mut count = 0;
        let numbers = self.fields.iter().map(|field| {
            count += usize::from(is_included(field));
            is_included(field).then(|| FieldId(count - 1))
        });
        let numbers: Vec<Option<FieldId>> = numbers.collect();
        let terms = self.terms.iter().filter_map(|term| {
            let mut term = term.clone();
            term.test.field = numbers[term.test.field.0]?;
            Some(term)
        });
        let mut problem = Problem {
            mesh: self.mesh.clone(),
            cell_tree: self.cell_tree.clone(),
            copies: self.copies.clone(),
            blocky: self.blocky.clone(),
            coordinates: self.coordinates,
            fields: fields.cloned().collect(),
            terms: terms.collect(),
            samples: self.samples,
            given_terms: Vec::new(),
            constraints: Vec::new(),
            distant: Vec::new(),
            exteriors: Vec::new(),
            meetings: Vec::new(),
            extra_degree: self.extra_degree,
            surface_shapes: HashMap::new(),
            followers: None,
            analysis: Mutex::default(),
        };
        problem.number_unknowns();
        (problem, unknowns)
    }

    /// The unknowns of thin parts on boundaries, including those that they share with
    /// volumes.
    pub(crate) fn unknowns_on_surfaces(&self) -> Vec<u32> {
        let mut unknowns = Vec::new();
        for field in &self.fields {
            if field.facets.is_some() {
                unknowns.extend(self.dof_range(field));
                continue;
            }
            for &boundary in &field.beyond {
                for node in self.boundary_nodes(field, boundary) {
                    let first = field.offset + node * field.stride;
                    unknowns.extend(first..first + field.stride);
                }
            }
        }
        unknowns.sort_unstable();
        unknowns.dedup();
        unknowns.into_iter().map(|unknown| unknown as u32).collect()
    }

    fn number_unknowns(&mut self) {
        let mut offset = 0;
        for index in 0..self.fields.len() {
            self.fields[index].offset = offset;
            offset = self.dof_range(&self.fields[index]).end;
        }
    }

    /// Whether a field exists in a domain, see [`Problem::restrict`].
    pub fn is_active(&self, field: FieldId, domain: DomainId) -> bool {
        let field = &self.fields[field.0];
        let domains = field.domains.as_ref();
        field.facets.is_none() && domains.is_none_or(|domains| domains.contains(&domain))
    }

    /// Whether a field exists on a boundary independently of the domains there, see
    /// [`Problem::extend_to`] and [`Problem::restrict_to_boundaries`].
    pub fn is_active_on(&self, field: FieldId, boundary: BoundaryId) -> bool {
        self.fields[field.0].beyond.contains(&boundary)
    }

    /// Whether a field has the same value everywhere.
    pub fn is_uniform(&self, field: FieldId) -> bool {
        self.fields[field.0].element == Element::Uniform
    }

    /// Whether a field only exists on boundaries, see
    /// [`Problem::restrict_to_boundaries`].
    pub fn is_on_boundaries(&self, field: FieldId) -> bool {
        self.fields[field.0].facets.is_some()
    }

    /// Lets a continuous field jump across some interfaces, whose sides get their
    /// own values.
    ///
    /// Without further terms, the sides do not know of each other. Terms on the
    /// interface can connect them with [`Field::neighbor`].
    ///
    /// # Panics
    /// If the field is not continuous.
    pub fn separate(&mut self, field: Field, boundaries: &[BoundaryId]) {
        let data = &self.fields[field.id.0];
        assert!(data.element.is_nodal(), "the field may already jump");
        assert!(data.united.is_empty(), "nodes must be united afterwards");
        let mut gaps = data.gaps.clone();
        gaps.extend(boundaries.iter().filter(|id| !data.gaps.contains(id)));
        let (copies, moved) = self.divide_nodes(data.element, &gaps);
        let data = &mut self.fields[field.id.0];
        (data.gaps, data.copies, data.moved) = (gaps, copies, moved);
        self.number_unknowns();
    }

    /// Creates copies of nodes for all sides of gaps, see [`FieldData`].
    ///
    /// Around the end of a gap inside of the mesh, cells stay connected.
    fn divide_nodes(
        &self,
        element: Element,
        gaps: &[BoundaryId],
    ) -> (Vec<usize>, HashMap<usize, Vec<usize>>) {
        let (mesh, dimension) = (&self.mesh, self.mesh.dimension());
        let mut closed: HashSet<(usize, usize)> = HashSet::new();
        // Cells around the nodes on gaps, with their local number of the node.
        let mut around: BTreeMap<usize, Vec<(usize, usize)>> = BTreeMap::new();
        for facet in mesh.boundary_facets() {
            if gaps.contains(&facet.boundary) {
                closed.extend(mesh.facet_sides(facet));
                for local in element.facet_nodes(dimension, facet.facet) {
                    around
                        .entry(element.node(mesh, facet.cell, local))
                        .or_default();
                }
            }
        }
        for cell in 0..mesh.cell_count() {
            for local in 0..element.local_count(dimension) {
                if let Some(cells) = around.get_mut(&element.node(mesh, cell, local)) {
                    cells.push((cell, local));
                }
            }
        }
        let count = element.node_count(mesh);
        let mut copies = Vec::new();
        let mut moved: HashMap<usize, Vec<usize>> = HashMap::new();
        let facet_nodes: Vec<Vec<usize>> = (0..=dimension)
            .map(|facet| element.facet_nodes(dimension, facet))
            .collect();
        for (node, mut left) in around {
            let mut is_first = true;
            while let Some(start) = left.pop() {
                // All cells that can be reached without crossing a gap.
                let mut group = vec![start];
                let mut next = 0;
                while next < group.len() {
                    let (cell, local) = group[next];
                    next += 1;
                    for (facet, nodes) in facet_nodes.iter().enumerate() {
                        if !nodes.contains(&local) || closed.contains(&(cell, facet)) {
                            continue;
                        }
                        let neighbor = mesh.neighbor(cell, facet);
                        let index = left.iter().position(|(other, _)| Some(*other) == neighbor);
                        if let Some(index) = index {
                            group.push(left.swap_remove(index));
                        }
                    }
                }
                if is_first {
                    is_first = false;
                    continue;
                }
                for (cell, local) in group {
                    let nodes = moved.entry(cell).or_insert_with(|| {
                        let locals = 0..element.local_count(dimension);
                        locals
                            .map(|local| element.node(mesh, cell, local))
                            .collect()
                    });
                    nodes[local] = count + copies.len();
                }
                copies.push(node);
            }
        }
        (copies, moved)
    }

    /// Lets a field have the same value on all of some boundaries, like the potential
    /// of a conductor.
    ///
    /// The value is an unknown. Without further terms on the boundaries, nothing is
    /// supplied there in total.
    ///
    /// # Panics
    /// If the field is not continuous.
    pub fn unite(&mut self, field: Field, boundaries: &[BoundaryId]) {
        let data = self.data(field);
        assert!(data.element.is_nodal(), "the field has no values at points");
        let nodes = boundaries.iter().map(|&id| self.boundary_nodes(data, id));
        let nodes: Vec<usize> = nodes.flatten().collect();
        let pairs = nodes.windows(2).map(|pair| [pair[0], pair[1]]).collect();
        self.unite_nodes(field, pairs);
    }

    /// Lets a field that surrounds bodies have one value on the whole surface of each of them.
    ///
    /// These values are unknowns, except for those of bodies that touch one of the `fixed`
    /// boundaries, which are zero. Where nothing else is fixed, one value of the field
    /// becomes zero as well, so that it is unique if its equations only contain gradients.
    /// `bodies` are the domains in which the field does not exist but might continue.
    ///
    /// # Panics
    /// If the field is not continuous.
    pub fn float(&mut self, field: Field, bodies: &[DomainId], fixed: &[BoundaryId]) {
        let data = self.data(field);
        assert!(data.element.is_nodal(), "the field has no values at points");
        let mesh = &self.mesh;
        let is_body = |cell: usize| bodies.contains(&mesh.cell_domain(cell));
        let exists = |cell: usize| {
            let domains = data.domains.as_ref();
            domains.is_none_or(|domains| domains.contains(&mesh.cell_domain(cell)))
        };
        // Everything that is connected, and each body. Corners represent both.
        let connect = |is_part: &dyn Fn(usize) -> bool| {
            let mut parts = mesh.vertex_classes();
            let cells = (0..mesh.cell_count()).filter(|&cell| is_part(cell));
            let pairs = cells.flat_map(|cell| {
                let corners = mesh.cell_vertices(cell);
                corners.windows(2).map(|pair| [pair[0], pair[1]])
            });
            unite(&mut parts, pairs.collect::<Vec<_>>());
            parts
        };
        let regions = connect(&|cell| is_body(cell) || exists(cell));
        let parts = connect(&is_body);
        let dimension = mesh.dimension();
        let mut has_zero = vec![false; mesh.vertices().len()];
        let mut is_fixed = vec![false; mesh.vertices().len()];
        for facet in mesh.boundary_facets() {
            if fixed.contains(&facet.boundary) {
                let corners = mesh.cell_vertices(facet.cell);
                for &corner in facet_vertices(dimension, facet.facet) {
                    is_fixed[parts[corners[corner]]] = true;
                    has_zero[regions[corners[corner]]] = true;
                }
            }
        }
        // One node on the surface of each body stands for the others.
        let mut nodes: BTreeMap<usize, usize> = BTreeMap::new();
        let mut pairs = Vec::new();
        for facet in mesh.boundary_facets() {
            let cells: Vec<usize> = mesh.facet_sides(facet).map(|(cell, _)| cell).collect();
            let &[a, b] = cells.as_slice() else {
                continue;
            };
            if is_body(a) == is_body(b) || !(exists(a) || exists(b)) {
                continue;
            }
            let corners = mesh.cell_vertices(facet.cell);
            let part = parts[corners[facet_vertices(dimension, facet.facet)[0]]];
            for local in data.element.facet_nodes(dimension, facet.facet) {
                let node = self.own_node(data, facet.cell, local);
                pairs.push([*nodes.entry(part).or_insert(node), node]);
            }
        }
        let mut zeros = Vec::new();
        for (&part, &node) in &nodes {
            if is_fixed[part] || !std::mem::replace(&mut has_zero[regions[part]], true) {
                zeros.push(self.node_position(data, node));
            }
        }
        // Regions without any body. The place should be the same in finer meshes.
        let mut closest: BTreeMap<usize, (f64, usize)> = BTreeMap::new();
        for cell in (0..mesh.cell_count()).filter(|&cell| exists(cell)) {
            for &corner in mesh.cell_vertices(cell) {
                let place = (
                    dot(mesh.vertices()[corner], mesh.vertices()[corner]),
                    corner,
                );
                let first = closest.entry(regions[corner]).or_insert(place);
                if place < *first {
                    *first = place;
                }
            }
        }
        for (region, (_, corner)) in closest {
            if !has_zero[region] {
                zeros.push(mesh.vertices()[corner]);
            }
        }
        self.unite_nodes(field, pairs);
        for position in zeros {
            self.constrain_point(field, 0, position, 0.0);
        }
    }

    /// The largest value at the vertices of a boundary, at the time 0.
    ///
    /// Returns `None` if the expression depends on more than position and time.
    pub fn largest_on(&self, boundary: BoundaryId, expr: &Expr) -> Option<f64> {
        let expr = Region::Boundary(boundary).resolve(expr);
        let function = PointFunction::new(&expr).ok()?;
        let mesh = self.mesh();
        let facets = mesh.boundary_facets().iter();
        let facets = facets.filter(|facet| facet.boundary == boundary);
        let values = facets.flat_map(|facet| {
            let vertices = mesh.cell_vertices(facet.cell);
            let corners = facet_vertices(mesh.dimension(), facet.facet).iter();
            corners.map(|&corner| function.evaluate(mesh.vertices()[vertices[corner]], 0.0))
        });
        values.reduce(f64::max)
    }

    /// Continues a field periodically: it has the same values on two boundaries that
    /// only differ by their position.
    ///
    /// Returns `false` without any effect if the nodes on both do not match. For fields on
    /// edges, [`Mesh::connect`] has to give them the same directions first.
    ///
    /// # Panics
    /// If the field is not continuous.
    pub fn repeat(&mut self, field: Field, first: BoundaryId, second: BoundaryId) -> bool {
        let data = self.data(field);
        assert!(
            data.element.is_nodal() || data.element.is_edge(),
            "the field is not continuous"
        );
        // Where boundaries meet, nodes may already be united with some far away.
        let nodes = |id| self.nodes_on(id, data, |cell, local| self.own_node(data, cell, local));
        let [first, second] = [first, second].map(nodes);
        let points = [&first, &second].map(|nodes| {
            let points = nodes.iter().map(|&node| {
                let kind = data.element.node_kind(&self.mesh, node);
                (self.node_position(data, node), kind)
            });
            points.collect::<Vec<_>>()
        });
        let Some(partners) = match_points(&points[0], &points[1]) else {
            return false;
        };
        let partners = partners.into_iter().map(|partner| second[partner]);
        let pairs = first.iter().zip(partners).map(|(&a, b)| [a, b]);
        self.unite_nodes(field, pairs.collect());
        true
    }

    fn unite_nodes(&mut self, field: Field, pairs: Vec<[usize; 2]>) {
        let count = self.node_count(self.data(field));
        let united = &mut self.fields[field.id.0].united;
        if united.is_empty() {
            united.extend(0..count);
        }
        unite(united, pairs);
    }

    pub(crate) fn node(&self, field: &FieldData, cell: usize, local: usize) -> usize {
        let node = self.own_node(field, cell, local);
        field.united.get(node).copied().unwrap_or(node)
    }

    /// The node at this place, even if another one stands for it.
    fn own_node(&self, field: &FieldData, cell: usize, local: usize) -> usize {
        if let Some(facets) = &field.facets {
            let number = facets.number(field.element.node(&self.mesh, cell, local));
            return number.unwrap_or_else(|| facets.void());
        }
        let moved = match field.moved.is_empty() {
            true => None,
            false => field.moved.get(&cell),
        };
        match moved {
            Some(nodes) => nodes[local],
            None => field.element.node(&self.mesh, cell, local),
        }
    }

    pub(crate) fn node_count(&self, field: &FieldData) -> usize {
        match &field.facets {
            Some(facets) => facets.nodes.len() + 1,
            None => field.element.node_count(&self.mesh) + field.copies.len(),
        }
    }

    pub(crate) fn node_position(&self, field: &FieldData, node: usize) -> Point {
        let node = match &field.facets {
            // Any place will do for the last one.
            Some(facets) => facets.nodes[node.min(facets.nodes.len() - 1)],
            None => node,
        };
        let own = field.element.node_count(&self.mesh);
        let node = node
            .checked_sub(own)
            .map_or(node, |copy| field.copies[copy]);
        field.element.node_position(&self.mesh, node)
    }

    /// Whether each node of a field carries values of its own and belongs to a domain
    /// in which the field exists.
    pub(crate) fn active_nodes(&self, field: &FieldData) -> Vec<bool> {
        let count = self.node_count(field);
        if let Some(facets) = &field.facets
            && field.united.is_empty()
        {
            let mut active = vec![true; count];
            active[facets.void()] = false;
            return active;
        }
        if field.domains.is_none() && field.united.is_empty() {
            return vec![true; count];
        }
        let domains = field.domains.as_ref();
        let mut active = vec![false; count];
        for cell in 0..self.mesh.cell_count() {
            let domain = self.mesh.cell_domain(cell);
            if domains.is_none_or(|domains| domains.contains(&domain)) {
                for local in 0..field.element.local_count(self.mesh.dimension()) {
                    active[self.node(field, cell, local)] = true;
                }
            }
        }
        for &boundary in &field.beyond {
            for node in self.boundary_nodes(field, boundary) {
                active[node] = true;
            }
        }
        if let Some(facets) = &field.facets {
            active[facets.void()] = false;
        }
        active
    }

    /// All fields in the order in which they were added.
    pub fn fields(&self) -> Vec<Field> {
        let fields = self.fields.iter().enumerate();
        fields
            .map(|(index, data)| Field::from_index(index, data.components))
            .collect()
    }

    pub fn field_name(&self, field: Field) -> &str {
        &self.data(field).name
    }

    /// Whether a field has the same values on both sides of a facet between cells.
    pub fn is_continuous(&self, field: Field) -> bool {
        self.data(field).element.is_nodal()
    }

    /// Number of terms so far, see [`Problem::replace_terms`].
    pub fn term_count(&self) -> usize {
        self.terms.len()
    }

    /// Replaces all terms from a certain number on.
    ///
    /// `replace` receives the arguments of [`Problem::add_term`]. It returns the
    /// test functions and coefficients of the new terms in the same region, or
    /// `None` to keep the term.
    pub fn replace_terms(
        &mut self,
        first: usize,
        replace: impl Fn(&Problem, Region, Slot, &Expr) -> Option<Vec<(Slot, Expr)>>,
    ) {
        let old = self.terms.split_off(first);
        for term in old {
            let Some(parts) = replace(self, term.region, term.test, &term.coefficient) else {
                self.terms.push(term);
                continue;
            };
            for (test, coefficient) in parts {
                // Terms with the same test function are cheaper together.
                let same = self.terms[first..]
                    .iter_mut()
                    .find(|other| other.region == term.region && other.test == test);
                if let Some(same) = same {
                    same.coefficient = &same.coefficient + coefficient;
                } else {
                    self.add_term(term.region, test, coefficient);
                }
            }
        }
    }

    /// What passes a face between control volumes per area, from the current side, because
    /// of terms of the equation of a linear field.
    ///
    /// These are the terms with derivatives of the test function in the domain of the
    /// volumes, whenever they are added. What leaves a volume through all its faces is
    /// exactly what they contribute to the equation at its center. So fields that a flow
    /// carries can follow the same balance of mass as the flow itself.
    ///
    /// On the way to a stationary solution, it is that at the beginning of the step.
    /// Otherwise its derivatives are missing in the Jacobian, so it should be small.
    pub fn exchange(&self, field: Field, component: usize) -> Expr {
        assert_eq!(self.data(field).element, Element::Linear);
        Expr::symbol(Symbol::Exchange(field.value_slot(component)))
    }

    /// The region, test function and coefficient of each term.
    pub fn terms(&self) -> impl Iterator<Item = (Region, Slot, Expr)> + '_ {
        let terms = self.terms.iter();
        terms.map(|term| (term.region, term.test, term.coefficient.clone()))
    }

    /// Replaces the regions and coefficients of all terms.
    pub fn change_terms(&mut self, mut change: impl FnMut(Region, Slot, &Expr) -> (Region, Expr)) {
        for term in &mut self.terms {
            (term.region, term.coefficient) = change(term.region, term.test, &term.coefficient);
        }
    }

    /// Adds the integral of `coefficient * test` over `region` to the residual.
    ///
    /// The solution makes the sum of all such integrals vanish for every test
    /// function; `test` selects its value or one of its derivatives.
    pub fn add_term(&mut self, region: Region, test: Slot, coefficient: Expr) {
        assert!(!test.part.is_rate(), "test functions do not depend on time");
        assert!(
            region.volumes_of().is_none() || test.part == Part::Value,
            "test functions are constant in control volumes"
        );
        self.terms.push(Term {
            region,
            test,
            coefficient: region.resolve(&coefficient),
        });
    }

    /// Prescribes a component on a boundary as a function of coordinates and time.
    ///
    /// Where boundaries with different values meet, the middle between the lowest and the
    /// highest one counts, whatever their order.
    ///
    /// # Panics
    /// If the field is not continuous.
    pub fn constrain(
        &mut self,
        field: Field,
        component: usize,
        boundary: BoundaryId,
        value: impl Into<Expr>,
    ) {
        assert!(component < field.components);
        assert!(
            self.data(field).element.is_nodal(),
            "only continuous fields can be constrained"
        );
        self.constraints.push(Constraint::Component {
            field,
            component,
            boundary,
            other: None,
            value: value.into(),
        });
    }

    /// Prescribes a component where two boundaries meet.
    ///
    /// # Panics
    /// If the field is not continuous.
    pub fn constrain_edge(
        &mut self,
        field: Field,
        component: usize,
        [boundary, other]: [BoundaryId; 2],
        value: impl Into<Expr>,
    ) {
        assert!(component < field.components);
        assert!(self.data(field).element.is_nodal());
        self.constraints.push(Constraint::Component {
            field,
            component,
            boundary,
            other: Some(other),
            value: value.into(),
        });
    }

    /// Whether two boundaries have an edge in common.
    pub fn share_edge(&self, [first, second]: [BoundaryId; 2]) -> bool {
        let edges = |id: BoundaryId| -> HashSet<usize> {
            let facets = self.mesh.boundary_facets().iter();
            let facets = facets.filter(|facet| facet.boundary == id);
            let edges = facets.flat_map(|facet| {
                let nodes = Element::Edge.facet_nodes(self.mesh.dimension(), facet.facet);
                let edges = self.mesh.cell_edges(facet.cell);
                nodes.into_iter().map(|local| edges[local])
            });
            edges.collect()
        };
        first != second && !edges(first).is_disjoint(&edges(second))
    }

    /// Prescribes the tangential part of an edge element field on a boundary.
    ///
    /// # Panics
    /// If the field does not use edge elements.
    pub fn constrain_tangential(&mut self, field: Field, boundary: BoundaryId, value: &[Expr]) {
        assert!(self.data(field).element.is_edge());
        assert_eq!(value.len(), field.components);
        self.constraints.push(Constraint::Tangential {
            field,
            boundary,
            value: value.to_vec(),
        });
    }

    /// Prescribes a component at the node closest to a position.
    ///
    /// This determines a field that is otherwise only known up to a constant,
    /// such as the pressure in a closed vessel.
    pub fn constrain_point(
        &mut self,
        field: Field,
        component: usize,
        position: Point,
        value: impl Into<Expr>,
    ) {
        assert!(component < field.components);
        assert!(!self.data(field).element.is_edge());
        self.constraints.push(Constraint::Point {
            field,
            component,
            position,
            value: value.into(),
        });
    }

    pub(crate) fn data(&self, field: Field) -> &FieldData {
        &self.fields[field.id.0]
    }

    /// Whether a field may have different values on both sides of a facet between cells.
    pub fn may_jump(&self, field: FieldId) -> bool {
        let element = self.fields[field.0].element;
        element.is_cellwise() || element == Element::Facet
    }

    /// Whether the unknowns of a field belong to edges, along which it is continuous.
    pub fn is_on_edges(&self, field: FieldId) -> bool {
        self.fields[field.0].element.is_edge()
    }

    /// Sets a size of values to which errors are relative as long as the field is smaller.
    ///
    /// Without it, a field that only begins to develop needs a high accuracy.
    pub fn set_typical_size(&mut self, field: Field, size: f64) {
        self.fields[field.id.0].typical_size = size;
    }

    /// Tells that equations add something of a certain size to the values of a field.
    ///
    /// This is so for displacements, which are changes of positions. They cannot be known
    /// better than rounding errors of the whole. The accuracy in time does not depend on it.
    pub fn set_reference(&mut self, field: Field, size: f64) {
        self.fields[field.id.0].reference = size;
    }

    /// Limits how much a field changes at once while the solution is searched.
    ///
    /// Large changes of logarithms may lead to solutions that only exist on the mesh.
    pub fn set_largest_change(&mut self, field: Field, change: f64) {
        self.fields[field.id.0].largest_change = change;
    }

    /// Tells that a density grows with `exp((base - field) / unit)`.
    ///
    /// Equations for densities are close to linear in them, but not in the potentials
    /// that they follow from. Steps towards the solution take this into account. Both fields
    /// need the same element.
    pub fn set_exponent(&mut self, field: Field, base: Field, unit: f64) {
        assert_eq!(self.data(field).element, self.data(base).element);
        self.fields[field.id.0].exponent = Some((base.id, unit));
    }

    /// The value of a degree of freedom that belongs to the typical size of a field.
    pub(crate) fn typical_value(&self, field: &FieldData) -> f64 {
        if field.typical_size > 0.0 && field.element.is_edge() {
            // The values of edges are integrals along them.
            field.typical_size * self.mean_cell_length()
        } else {
            field.typical_size
        }
    }

    /// For each degree of freedom the size of values that rounding errors depend on, besides
    /// its own.
    pub(crate) fn reference_values(&self) -> Vec<f64> {
        let mut values = vec![0.0; self.dof_count()];
        for field in &self.fields {
            values[self.dof_range(field)].fill(self.typical_value(field).max(field.reference));
        }
        values
    }

    /// A length that is typical of the whole mesh.
    pub fn mesh_length(&self) -> f64 {
        self.mesh_volume().powf(1.0 / self.mesh.dimension() as f64)
    }

    /// A length that is typical of the cells.
    pub fn mean_cell_length(&self) -> f64 {
        let count = self.mesh.cell_count() as f64;
        (self.mesh_volume() / count).powf(1.0 / self.mesh.dimension() as f64)
    }

    fn mesh_volume(&self) -> f64 {
        let cells = 0..self.mesh.cell_count();
        cells.map(|cell| self.mesh.cell_measure(cell)).sum()
    }

    /// The range of degrees of freedom that belong to a field.
    pub(crate) fn dof_range(&self, field: &FieldData) -> std::ops::Range<usize> {
        let count = self.node_count(field) * field.stride;
        field.offset..field.offset + count
    }

    pub fn dof_count(&self) -> usize {
        self.fields.last().map_or(0, |f| self.dof_range(f).end)
    }

    /// Adds the degrees of freedom of a field in a cell, components varying fastest.
    pub(crate) fn cell_dofs(&self, field: &FieldData, cell: usize, dofs: &mut Vec<usize>) {
        for local in 0..field.element.local_count(self.mesh.dimension()) {
            let node = self.node(field, cell, local);
            let first = field.offset + node * field.stride;
            dofs.extend(first..first + field.stride);
        }
    }

    /// A state at time zero with all fields set to zero.
    pub fn zero_state(&self) -> State {
        State {
            values: vec![0.0; self.dof_count()],
            rates: vec![0.0; self.dof_count()],
            time: 0.0,
            time_step: 1.0,
            is_approaching: false,
            angular_frequency: 0.0,
        }
    }

    /// Whether a state has the right size for this problem.
    pub fn fits(&self, state: &State) -> bool {
        state.values.len() == self.dof_count()
    }

    /// Sets one component of a field to a function of the coordinates.
    ///
    /// # Panics
    /// If the field uses edge elements.
    pub fn interpolate(
        &self,
        state: &mut State,
        field: Field,
        component: usize,
        value: &Expr,
    ) -> Result<(), Error> {
        assert!(component < field.components);
        let data = self.data(field);
        assert!(!data.element.is_edge());
        let function = PointFunction::new(value)?;
        for node in 0..self.node_count(data) {
            let position = self.node_position(data, node);
            state.values[data.offset + node * data.stride + component] =
                function.evaluate(position, state.time);
        }
        Ok(())
    }

    /// Like [`Problem::interpolate`], but only in one domain, including its boundaries.
    pub fn interpolate_in(
        &self,
        domain: DomainId,
        state: &mut State,
        field: Field,
        component: usize,
        value: &Expr,
    ) -> Result<(), Error> {
        assert!(component < field.components);
        let data = self.data(field);
        assert!(!data.element.is_edge());
        let function = PointFunction::new(value)?;
        for cell in (0..self.mesh.cell_count()).filter(|&c| self.mesh.cell_domain(c) == domain) {
            for local in 0..data.element.local_count(self.mesh.dimension()) {
                let node = self.node(data, cell, local);
                let position = self.node_position(data, node);
                state.values[data.offset + node * data.stride + component] =
                    function.evaluate(position, state.time);
            }
        }
        Ok(())
    }

    /// Sets one component of a field to the values of a function at its nodes.
    ///
    /// The function receives the index and the position of the node. For linear
    /// elements, nodes are the vertices of the mesh.
    ///
    /// # Panics
    /// If the field uses edge elements.
    pub fn set_values(
        &self,
        state: &mut State,
        field: Field,
        component: usize,
        function: impl Fn(usize, Point) -> f64,
    ) {
        assert!(component < field.components);
        let data = self.data(field);
        assert!(!data.element.is_edge());
        for node in 0..self.node_count(data) {
            let position = self.node_position(data, node);
            state.values[data.offset + node * data.stride + component] = function(node, position);
        }
    }

    /// The values of one component of a field at its nodes, see [`Problem::set_values`].
    ///
    /// # Panics
    /// If the field uses edge elements.
    pub fn values(&self, state: &State, field: Field, component: usize) -> Vec<f64> {
        assert!(component < field.components);
        let data = self.data(field);
        assert!(!data.element.is_edge());
        let node = |node: usize| state.values[data.offset + node * data.stride + component];
        (0..self.node_count(data)).map(node).collect()
    }

    /// The same problem with only the equations and prescribed values of one field.
    ///
    /// All other unknowns keep their values in its solutions.
    pub fn restricted_to(&self, field: Field) -> Problem {
        let terms = self
            .terms
            .iter()
            .filter(|term| term.test.field == field.id());
        let constraints = self.constraints.iter().filter(|constraint| {
            let own = match constraint {
                Constraint::Component { field, .. }
                | Constraint::Tangential { field, .. }
                | Constraint::Point { field, .. } => field,
            };
            own.id() == field.id()
        });
        self.with_equations(terms.cloned().collect(), constraints.cloned().collect())
    }

    /// The terms of this problem and of those that it is a part of.
    pub(crate) fn all_terms(&self) -> impl Iterator<Item = &Term> {
        match self.given_terms.is_empty() {
            true => self.terms.iter(),
            false => self.given_terms.iter(),
        }
    }

    /// The same mesh and fields with other equations.
    pub(crate) fn with_equations(&self, terms: Vec<Term>, constraints: Vec<Constraint>) -> Problem {
        let has_equation = |field: Field| terms.iter().any(|term| term.test.field == field.id());
        let exteriors = self.exteriors.iter();
        let exteriors = exteriors.filter(|exterior| has_equation(exterior.field()));
        let exteriors = exteriors.cloned().collect();
        Problem {
            mesh: self.mesh.clone(),
            cell_tree: self.cell_tree.clone(),
            copies: self.copies.clone(),
            blocky: self.blocky.clone(),
            coordinates: self.coordinates,
            fields: self.fields.clone(),
            terms,
            samples: self.samples,
            given_terms: self.all_terms().cloned().collect(),
            constraints,
            distant: Vec::new(),
            exteriors,
            meetings: self.meetings.clone(),
            extra_degree: self.extra_degree,
            surface_shapes: self.surface_shapes.clone(),
            followers: None,
            analysis: Mutex::default(),
        }
    }

    /// Writes the prescribed values into `state` and returns which entries are fixed.
    pub(crate) fn apply_constraints(&self, state: &mut State) -> Result<Vec<bool>, Error> {
        let mut fixed = vec![false; self.dof_count()];
        // The lowest and highest value where there are several
        let mut ranges: HashMap<usize, [f64; 2]> = HashMap::new();
        let mut prescribe = |state: &mut State, dof: usize, value: f64| {
            if !std::mem::replace(&mut fixed[dof], true) {
                state.values[dof] = value;
                return;
            }
            let first = state.values[dof];
            let [low, high] = ranges.entry(dof).or_insert([first; 2]);
            if value < *low || value.is_nan() {
                *low = value;
            }
            if value > *high {
                *high = value;
            }
            state.values[dof] = *low + 0.5 * (*high - *low);
        };
        let time = state.time;
        for constraint in &self.constraints {
            match constraint {
                Constraint::Component {
                    field,
                    component,
                    boundary,
                    other,
                    value,
                } => {
                    let data = self.data(*field);
                    let function = PointFunction::new(value)?;
                    let mut nodes = self.boundary_nodes(data, *boundary);
                    if let Some(other) = other {
                        let others = self.boundary_nodes(data, *other);
                        nodes.retain(|node| others.binary_search(node).is_ok());
                    }
                    let void = data.facets.as_ref().map(FacetNodes::void);
                    nodes.retain(|&node| Some(node) != void);
                    for node in nodes {
                        let dof = data.offset + node * data.stride + component;
                        let position = self.node_position(data, node);
                        prescribe(state, dof, function.evaluate(position, time));
                    }
                }
                Constraint::Tangential {
                    field,
                    boundary,
                    value,
                } => {
                    let data = self.data(*field);
                    let functions = value
                        .iter()
                        .map(PointFunction::new)
                        .collect::<Result<Vec<_>, _>>()?;
                    let vector = |position: Point| -> Point {
                        std::array::from_fn(|i| {
                            functions.get(i).map_or(0.0, |f| f.evaluate(position, time))
                        })
                    };
                    for (dof, value) in self.tangential_values(data, *boundary, &vector) {
                        prescribe(state, dof, value);
                    }
                }
                Constraint::Point {
                    field,
                    component,
                    position,
                    value,
                } => {
                    let data = self.data(*field);
                    let distance = |node: &usize| {
                        let p = self.node_position(data, *node);
                        (0..3).map(|i| (p[i] - position[i]).powi(2)).sum::<f64>()
                    };
                    let active = self.active_nodes(data);
                    // Another node may stand for the closest one.
                    let first = |node: usize| data.united.get(node).copied().unwrap_or(node);
                    let node = (0..active.len())
                        .filter(|&node| active[first(node)])
                        .min_by(|a, b| distance(a).total_cmp(&distance(b)))
                        .expect("a field exists somewhere");
                    let dof = data.offset + first(node) * data.stride + component;
                    let position = self.node_position(data, node);
                    let value = PointFunction::new(value)?.evaluate(position, time);
                    prescribe(state, dof, value);
                }
            }
        }
        let is_partial = |data: &&FieldData| {
            data.domains.is_some() || data.facets.is_some() || !data.united.is_empty()
        };
        for data in self.fields.iter().filter(is_partial) {
            for (node, active) in self.active_nodes(data).into_iter().enumerate() {
                if !active {
                    let first = data.offset + node * data.stride;
                    fixed[first..first + data.stride].fill(true);
                    state.values[first..first + data.stride].fill(0.0);
                }
            }
        }
        Ok(fixed)
    }

    /// All nodes of a field on a boundary, without repetition.
    pub(crate) fn boundary_nodes(&self, field: &FieldData, boundary: BoundaryId) -> Vec<usize> {
        self.nodes_on(boundary, field, |cell, local| self.node(field, cell, local))
    }

    fn nodes_on(
        &self,
        boundary: BoundaryId,
        field: &FieldData,
        node: impl Fn(usize, usize) -> usize,
    ) -> Vec<usize> {
        let mut nodes: Vec<usize> = self
            .mesh
            .boundary_facets()
            .iter()
            .filter(|facet| facet.boundary == boundary)
            .flat_map(|facet| {
                field
                    .element
                    .facet_nodes(self.mesh.dimension(), facet.facet)
                    .into_iter()
                    .map(|local| node(facet.cell, local))
            })
            .collect();
        nodes.sort_unstable();
        nodes.dedup();
        nodes
    }
}

/// A length that characterizes the size of the current cell.
pub fn cell_size() -> Expr {
    Expr::symbol(Symbol::CellSize)
}

/// A length that characterizes the size of the current cell of a surface in space.
///
/// Like [`cell_bend`] and [`cell_axis`], it is also defined at the facets of a boundary on
/// which a field lives, see [`Problem::restrict_to_boundaries`].
pub fn surface_size() -> Expr {
    Expr::symbol(Symbol::SurfaceSize)
}

/// The largest curvature of a surface in space around the current cell, which is the
/// inverse of a radius.
///
/// Folds do not count, and it is zero in all other meshes.
pub fn cell_bend() -> Expr {
    Expr::symbol(Symbol::CellBend)
}

/// A component of one of the two axes of the current cell of a surface in space.
///
/// They are perpendicular and have a length of 1 in the plane through the corners. In a cell
/// with curved sides they follow its shape: they are the derivatives of the position with
/// respect to that in the plane.
pub fn cell_axis(index: usize, axis: usize) -> Expr {
    Expr::symbol(Symbol::CellAxis(index, axis))
}

/// The way along an axis to the center of the other control volume, see
/// [`Region::VolumeFaces`].
pub fn offset(axis: usize) -> Expr {
    assert!(axis < 3, "axis {axis} out of range");
    Expr::symbol(Symbol::Offset(axis))
}

/// The slope along `axis` of the coordinate along `other` if it is interpolated between the
/// corners of the current cell.
///
/// Without bends, this is one if both are the same and zero otherwise. In curved cells,
/// linear elements can only balance the weight of a fluid at rest if it is described like the
/// gradient of their pressure.
pub fn corner_slope(axis: usize, other: usize) -> Expr {
    assert!(axis < 3 && other < 3, "axis out of range");
    Expr::symbol(Symbol::CornerSlope(axis, other))
}

/// A symmetric matrix that describes the size of the current cell in every direction.
///
/// For a direction `n` of length one, `n · M n` is about `(2 / h)²`, where `h` is the size
/// of the cell along `n`.
pub fn cell_metric(row: usize, column: usize) -> Expr {
    Expr::symbol(Symbol::CellMetric(row.min(column), row.max(column)))
}

/// A compiled function of position and time only.
pub(crate) struct PointFunction {
    program: Program,
}

/// What passes a face between two control volumes per area for a difference of one between their
/// values, as linear elements describe diffusion. Fluxes of this kind along the edges of the mesh
/// suit all cells, while the area of the face and the distance only do so for regular ones.
pub fn edge_conductance() -> Expr {
    Expr::symbol(Symbol::Conductance)
}

impl PointFunction {
    pub fn new(expr: &Expr) -> Result<Self, Error> {
        let mut graph = Graph::default();
        let root = graph.insert(&crate::path::at_share(expr, 1.0));
        let program = graph.compile(&[root]);
        for symbol in program.symbols() {
            if !matches!(symbol, Symbol::Coordinate(_) | Symbol::Time) {
                return Err(Error::InvalidSymbol(format!(
                    "Prescribed value only as function of position and time, not of {symbol:?}"
                )));
            }
        }
        Ok(PointFunction { program })
    }

    /// The real and the imaginary part of a complex function.
    pub fn parts(expr: &Expr) -> Result<[Self; 2], Error> {
        let [real, imaginary] = crate::harmonic::parts_of(expr)?;
        Ok([Self::new(&real)?, Self::new(&imaginary)?])
    }

    pub fn evaluate(&self, position: Point, time: f64) -> f64 {
        let inputs: Vec<f64> = self
            .program
            .symbols()
            .iter()
            .map(|symbol| match symbol {
                Symbol::Coordinate(axis) => position[*axis],
                _ => time,
            })
            .collect();
        let mut value = [0.0];
        self.program.evaluate(&inputs, &mut Vec::new(), &mut value);
        value[0]
    }
}
