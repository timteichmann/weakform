//! Regions whose shape changes, and the contact of flows with solids.

use weakform_fem::{DomainId, Field, Problem, Region, approaching, cell_size, offset};
use weakform_symbolic::{Expr, Part, Slot, Symbol, sum};

use crate::compressible::MeshMotion;
use crate::large_strain::Deformation;
use crate::motion::rate_of;
use crate::operators::{Tensor, add_tensor_flux};
use crate::volumes::other_side;

/// A mesh that moves with a boundary, while a fluid may move through it.
#[derive(Clone, Debug)]
pub struct MovingMesh {
    /// How far the points of the mesh have moved.
    pub displacement: Field,
    pub deformation: Deformation,
}

impl MovingMesh {
    /// Moves with a solid.
    pub fn of_solid(displacement: Field, deformation: Deformation) -> Self {
        MovingMesh {
            displacement,
            deformation,
        }
    }

    /// Uses a vector field for the displacement of the mesh.
    pub fn new(problem: &mut Problem, displacement: Field) -> Self {
        MovingMesh {
            displacement,
            deformation: Deformation::new(problem, displacement),
        }
    }

    /// Spreads the displacement of the boundary over the interior of the region.
    ///
    /// The displacement has to be given on the whole boundary, at least along
    /// one axis. Small elements resist more, which protects them near corners. All resist without
    /// limit as they are squeezed, so that others give way before one of them has no volume left.
    pub fn add_smoothing(&self, problem: &mut Problem, region: Region) {
        let Deformation {
            gradient,
            volume,
            cofactor,
            ..
        } = &self.deformation;
        let stiffness = cell_size().pow(-2.0) / volume;
        // That of a neo-Hookean solid, which is the symmetric gradient for small movements.
        let flux: Tensor = std::array::from_fn(|i| {
            std::array::from_fn(|j| &stiffness * (&gradient[i][j] - &cofactor[i][j] / volume))
        });
        add_tensor_flux(problem, region, self.displacement, &flux);
    }

    /// Moves the mesh with a solid at the boundary between both.
    ///
    /// `side` is the boundary as seen from the moving mesh.
    pub fn follow(&self, problem: &mut Problem, side: Region, displacement: Field) {
        const ADHESION: f64 = 1e6;
        for i in 0..problem.dimension() {
            let gap = self.displacement.value(i) - displacement.value(i);
            let adhesion = ADHESION * cell_size().pow(-3.0) * gap;
            problem.add_term(side, self.displacement.value_slot(i), adhesion);
        }
    }
}

/// A domain whose shape changes.
#[derive(Clone, Debug)]
struct MovingDomain {
    domain: DomainId,
    mesh: MovingMesh,
    /// Whether the material moves together with the mesh, as in a solid.
    is_solid: bool,
    /// Whether the mesh belongs to a solid and not to a region around it.
    has_own_mesh: bool,
    /// Fields that are distances from walls in the initial shape.
    distances: Vec<Field>,
}

/// Domains whose shape changes, while integrals are taken over the initial one.
///
/// Equations are first added as if nothing moved. Then they are converted, so that
/// they hold in the current shape: derivatives refer to current positions, normals
/// turn with the surface, and volumes and areas change.
#[derive(Clone, Debug, Default)]
pub struct MovingDomains {
    parts: Vec<MovingDomain>,
    distances: Vec<Field>,
}

impl MovingDomains {
    pub fn is_empty(&self) -> bool {
        self.parts.is_empty()
    }

    /// Adds a domain through which material can move. Time derivatives of fields are
    /// meant at a fixed place.
    pub fn add_space(&mut self, domain: DomainId, mesh: MovingMesh) {
        self.add(domain, mesh, [false, false]);
    }

    /// Adds a domain with a material that yields to the mesh without any resistance, like a
    /// very soft sponge. Time derivatives are meant at a fixed place of the material.
    pub fn add_sponge(&mut self, domain: DomainId, mesh: MovingMesh) {
        self.add(domain, mesh, [true, false]);
    }

    /// Adds a domain with a solid. Time derivatives of fields are meant at a fixed
    /// place of the material.
    pub fn add_solid(&mut self, domain: DomainId, mesh: MovingMesh) {
        self.add(domain, mesh, [true, true]);
    }

    fn add(&mut self, domain: DomainId, mesh: MovingMesh, [is_solid, has_own_mesh]: [bool; 2]) {
        let distances = self.distances.clone();
        self.parts.push(MovingDomain {
            domain,
            mesh,
            is_solid,
            has_own_mesh,
            distances,
        });
    }

    /// Lets a field, which is the distance from walls in the initial shape, become longer
    /// and shorter along with the mesh.
    ///
    /// What the equations contain is the distance in the current shape then. It is exact
    /// next to walls.
    pub fn add_distance(&mut self, distance: Field) {
        self.distances.push(distance);
        for part in &mut self.parts {
            part.distances.push(distance);
        }
    }

    /// The displacement of a domain, if its shape changes.
    pub fn displacement(&self, domain: DomainId) -> Option<Field> {
        self.find(domain).map(|part| part.mesh.displacement)
    }

    /// The displacement of the mesh in each domain through which material can move.
    pub fn displacements(&self) -> impl Iterator<Item = (DomainId, Field)> {
        let parts = self.parts.iter().filter(|part| !part.is_solid);
        parts.map(|part| (part.domain, part.mesh.displacement))
    }

    fn find(&self, domain: DomainId) -> Option<&MovingDomain> {
        self.parts.iter().find(|part| part.domain == domain)
    }

    /// The displacement of each region around solids, also if material moves along.
    pub fn surroundings(&self) -> impl Iterator<Item = (DomainId, Field)> {
        let parts = self.parts.iter().filter(|part| !part.has_own_mesh);
        parts.map(|part| (part.domain, part.mesh.displacement))
    }

    /// How the mesh of a domain without a solid moves.
    ///
    /// Steps towards a stationary solution do not describe a movement.
    pub fn motion(&self, problem: &Problem, domain: DomainId) -> Option<MeshMotion> {
        let part = self.find(domain).filter(|part| !part.is_solid)?;
        let displacement = part.mesh.displacement;
        let axes = 0..problem.dimension();
        let growth = self.expansion(problem, domain)?;
        let moved = |part| {
            let slot = displacement.value_slot(0);
            Expr::symbol(Symbol::Moved(Slot { part, ..slot }))
        };
        Some(MeshMotion {
            swept: (1.0 - approaching()) * moved(Part::Rate),
            growth: (1.0 - approaching()) * moved(Part::Rate) / moved(Part::Value),
            velocity: axes
                .map(|axis| (1.0 - approaching()) * displacement.rate(axis))
                .collect(),
            expansion: (1.0 - approaching()) * growth,
        })
    }

    /// How fast the volume of a domain grows compared to its current one.
    pub fn expansion(&self, problem: &Problem, domain: DomainId) -> Option<Expr> {
        let MovingMesh {
            displacement,
            deformation,
        } = &self.find(domain)?.mesh;
        Some(deformation.volume_rate(problem, *displacement) / &deformation.volume)
    }

    /// The moving domain on the other side of a boundary, if there is just one there.
    fn beyond(&self, problem: &Problem, region: Region) -> Option<&MovingDomain> {
        let (boundary, own) = match region {
            Region::Side(boundary, own) | Region::VolumeSides(boundary, own) => (boundary, own),
            Region::Meeting(index, side) => {
                return self.find(problem.meeting_domain(index, 1 - side));
            }
            _ => return None,
        };
        let mesh = problem.mesh();
        let mut found = None;
        for facet in mesh.boundary_facets() {
            if facet.boundary != boundary {
                continue;
            }
            let sides = mesh
                .facet_sides(facet)
                .map(|(cell, _)| mesh.cell_domain(cell));
            let sides: Vec<DomainId> = sides.collect();
            let &[first, second] = sides.as_slice() else {
                continue;
            };
            let other = match (first == own, second == own) {
                (true, _) => second,
                (_, true) => first,
                _ => continue,
            };
            if *found.get_or_insert(other) != other {
                return None;
            }
        }
        self.find(found?)
    }

    /// Converts all terms of a problem from a certain number on.
    ///
    /// Terms of continuous fields on facets between cells of the same domain stay as they
    /// are. They are meant to vanish for smooth solutions.
    pub fn convert_terms(&self, problem: &mut Problem, first: usize) {
        problem.replace_terms(first, |problem, region, test, coefficient| {
            let domains = match region {
                Region::InnerFacetsOf(domain) if problem.may_jump(test.field) => vec![domain],
                _ => domains_of(problem, region),
            };
            let beyond = self.beyond(problem, region);
            if domains.iter().all(|&domain| self.find(domain).is_none()) {
                return None;
            }
            let mut parts = Vec::new();
            for &domain in &domains {
                let share = match domains.len() {
                    1 => Expr::constant(1.0),
                    _ => Expr::symbol(Symbol::Domain(domain.0)),
                };
                let Some(moving) = self.find(domain) else {
                    parts.push((test, share * coefficient));
                    continue;
                };
                let coefficient =
                    share * moving.current_across(problem, region, coefficient, beyond);
                let dimension = problem.dimension();
                let slot = |component, part| Slot {
                    component,
                    part,
                    ..test
                };
                match test.part {
                    Part::Derivative(axis) if problem.is_on_edges(test.field) => {
                        let coefficient = 0.5 * coefficient * moving.growth(problem, region);
                        for [k, l] in planes(dimension) {
                            let factor = moving.turned_plane([axis, test.component], [k, l]);
                            let factor = &coefficient * factor;
                            parts.push((slot(k, Part::Derivative(l)), -&factor));
                            parts.push((slot(l, Part::Derivative(k)), factor));
                        }
                    }
                    part if problem.is_on_edges(test.field) => {
                        let coefficient = coefficient * moving.growth(problem, region);
                        for k in 0..dimension {
                            let factor = moving.turned(test.component, k);
                            parts.push((slot(k, part), &coefficient * factor));
                        }
                    }
                    Part::Derivative(axis) => {
                        let cofactor = &moving.mesh.deformation.cofactor[axis];
                        for (k, cofactor) in cofactor.iter().enumerate().take(dimension) {
                            parts.push((
                                slot(test.component, Part::Derivative(k)),
                                &coefficient * cofactor,
                            ));
                        }
                    }
                    _ => parts.push((test, coefficient * moving.growth(problem, region))),
                }
            }
            Some(parts)
        });
    }

    /// A quantity in the current shape of a domain, for an expression that was
    /// written as if nothing moved.
    pub fn current(&self, problem: &Problem, domain: DomainId, expr: &Expr) -> Expr {
        match self.find(domain) {
            Some(moving) => moving.current(problem, expr),
            None => expr.clone(),
        }
    }

    /// Like [`MovingDomains::current`], but valid in all domains.
    pub fn current_everywhere(&self, problem: &Problem, expr: &Expr) -> Expr {
        let needs_conversion = std::cell::Cell::new(false);
        expr.substitute(&|symbol| {
            let is_affected = match symbol {
                Symbol::Coordinate(_) => true,
                Symbol::Field(slot) => {
                    slot.part != Part::Value
                        || problem.is_on_edges(slot.field)
                        || self.distances.iter().any(|d| d.id() == slot.field)
                }
                _ => false,
            };
            needs_conversion.set(needs_conversion.get() || is_affected);
            None
        });
        if !needs_conversion.get() {
            return expr.clone();
        }
        let mut rest = Expr::constant(1.0);
        let mut parts = Vec::new();
        for moving in &self.parts {
            let share = Expr::symbol(Symbol::Domain(moving.domain.0));
            rest = rest - &share;
            parts.push(share * moving.current(problem, expr));
        }
        if self.parts.len() < problem.mesh().domain_names().len() {
            parts.push(rest * expr);
        }
        sum(parts)
    }

    /// The integrand over the initial region for an integral over the current one.
    /// The expression must already refer to the current shape, apart from normals.
    pub fn integrand(&self, problem: &Problem, region: Region, expr: &Expr) -> Expr {
        let domains = domains_of(problem, region);
        if domains.iter().all(|&domain| self.find(domain).is_none()) {
            return expr.clone();
        }
        self.shared(problem, region, |moving| match moving {
            Some(moving) => {
                moving.with_normals(problem, region, expr) * moving.growth(problem, region)
            }
            None => expr.clone(),
        })
    }

    /// An expression on a region that refers to the current shape, apart from normals,
    /// with the current normals as well.
    pub fn with_normals(&self, problem: &Problem, region: Region, expr: &Expr) -> Expr {
        let domains = domains_of(problem, region);
        if domains.iter().all(|&domain| self.find(domain).is_none()) {
            return expr.clone();
        }
        self.shared(problem, region, |moving| match moving {
            Some(moving) => moving.with_normals(problem, region, expr),
            None => expr.clone(),
        })
    }

    /// How much larger volumes or areas in a region of a domain are than initially.
    pub fn growth(&self, problem: &Problem, region: Region, domain: DomainId) -> Expr {
        match self.find(domain) {
            Some(moving) => moving.growth(problem, region),
            None => 1.0.into(),
        }
    }

    /// Takes the current areas of faces around control volumes on a boundary from the
    /// deformation, for terms that move to a surface which another mesh shares.
    pub fn smooth_faces(&self, problem: &Problem, domain: DomainId, expr: &Expr) -> Expr {
        let Some(moving) = self.find(domain) else {
            return expr.clone();
        };
        let displacement = moving.mesh.displacement.id();
        let dimension = problem.dimension();
        expr.substitute(&|symbol| match symbol {
            Symbol::Moved(slot) if slot.field == displacement && slot.part == Part::Value => {
                Some(moving.surface_vector(dimension, Region::Domain(domain), slot.component))
            }
            _ => None,
        })
    }

    /// Turns a flux per current area into one per initial area.
    pub fn initial_flux(&self, problem: &Problem, domain: DomainId, flux: &[Expr]) -> Vec<Expr> {
        let Some(moving) = self.find(domain) else {
            return flux.to_vec();
        };
        let cofactor = &moving.mesh.deformation.cofactor;
        let flux: Vec<Expr> = flux.iter().map(|f| moving.current(problem, f)).collect();
        (0..flux.len())
            .map(|k| sum((0..flux.len()).map(|j| &flux[j] * &cofactor[j][k])))
            .collect()
    }
}

impl MovingDomains {
    /// A quantity on a boundary in the current shape, for an expression that was written as
    /// if nothing moved.
    pub fn current_on(&self, problem: &Problem, region: Region, expr: &Expr) -> Expr {
        self.shared(problem, region, |moving| match moving {
            Some(moving) => moving.current_in(problem, region, expr),
            None => expr.clone(),
        })
    }

    /// The flux in a layer on a boundary along the initial axes, times its initial
    /// thickness.
    ///
    /// `flux` was written as if nothing moved, also times that thickness. The layer
    /// becomes thinner when it is stretched, because it keeps its volume.
    pub fn layer_flux(&self, problem: &Problem, region: Region, flux: &[Expr]) -> Vec<Expr> {
        let flux_along = |axis: usize, moving: Option<&MovingDomain>| {
            let Some(moving) = moving else {
                return flux[axis].clone();
            };
            let Deformation {
                volume, cofactor, ..
            } = &moving.mesh.deformation;
            let parts = flux.iter().zip(cofactor);
            let parts = parts
                .map(|(flux, cofactor)| moving.current_in(problem, region, flux) * &cofactor[axis]);
            sum(parts) / volume
        };
        let axes = 0..flux.len();
        axes.map(|axis| self.shared(problem, region, |moving| flux_along(axis, moving)))
            .collect()
    }

    /// What holds in each of the domains from which the fields in a region are taken.
    fn shared(
        &self,
        problem: &Problem,
        region: Region,
        part: impl Fn(Option<&MovingDomain>) -> Expr,
    ) -> Expr {
        match domains_of(problem, region).as_slice() {
            &[domain] => part(self.find(domain)),
            domains => sum(domains
                .iter()
                .map(|&domain| Expr::symbol(Symbol::Domain(domain.0)) * part(self.find(domain)))),
        }
    }
}

/// The domains from which the fields in a region are taken, or none for facets
/// inside of domains.
fn domains_of(problem: &Problem, region: Region) -> Vec<DomainId> {
    let mesh = problem.mesh();
    match region {
        Region::Volume => (0..mesh.domain_names().len()).map(DomainId).collect(),
        Region::Domain(domain)
        | Region::Side(_, domain)
        | Region::VolumeSides(_, domain)
        | Region::Volumes(domain)
        | Region::VolumeFaces(domain) => vec![domain],
        Region::Boundary(boundary) => {
            let mut domains = Vec::new();
            for facet in mesh.boundary_facets() {
                let domain = mesh.cell_domain(facet.cell);
                if facet.boundary == boundary && !domains.contains(&domain) {
                    domains.push(domain);
                }
            }
            domains
        }
        Region::Overlap(..) => Vec::new(),
        Region::Meeting(index, side) => vec![problem.meeting_domain(index, side)],
        Region::InnerFacets | Region::InnerFacetsOf(_) => Vec::new(),
    }
}

/// Pairs of different axes, each only once.
fn planes(dimension: usize) -> impl Iterator<Item = [usize; 2]> {
    (0..dimension).flat_map(|l| (0..l).map(move |k| [k, l]))
}

/// Whether terms belong to the faces of control volumes, also at boundaries.
fn is_around_volumes(region: Region) -> bool {
    is_between(region) || matches!(region, Region::VolumeSides(..))
}

/// Whether terms belong to faces between control volumes.
fn is_between(region: Region) -> bool {
    matches!(region, Region::VolumeFaces(_))
}

impl MovingDomain {
    /// The derivative of a quantity by a current coordinate.
    fn derivative(
        &self,
        dimension: usize,
        axis: usize,
        by_initial: impl Fn(usize) -> Expr,
    ) -> Expr {
        let Deformation {
            volume, cofactor, ..
        } = &self.mesh.deformation;
        sum((0..dimension).map(|k| by_initial(k) * &cofactor[axis][k])) / volume
    }

    fn current(&self, problem: &Problem, expr: &Expr) -> Expr {
        self.current_in(problem, Region::Domain(self.domain), expr)
    }

    fn current_in(&self, problem: &Problem, region: Region, expr: &Expr) -> Expr {
        self.current_across(problem, region, expr, None)
    }

    /// Also converts what belongs to the other side of a boundary, where another domain
    /// may move.
    fn current_across(
        &self,
        problem: &Problem,
        region: Region,
        expr: &Expr,
        beyond: Option<&MovingDomain>,
    ) -> Expr {
        let has_neighbors = is_between(region) || region.is_inner();
        let other = beyond.unwrap_or(self);
        let dimension = problem.dimension();
        let displacement = self.mesh.displacement;
        expr.substitute(&|symbol| match symbol {
            Symbol::Coordinate(axis) if axis < dimension => {
                Some(Expr::coordinate(axis) + displacement.value(axis))
            }
            Symbol::Normal(axis) if axis < dimension => {
                let vector = self.surface_vector(dimension, region, axis);
                Some(vector / self.area_growth(dimension, region))
            }
            // It refers to the initial area.
            Symbol::Exchange(_) => Some(Expr::symbol(symbol) / self.area_growth(dimension, region)),
            Symbol::Moved(slot) if slot.part.is_rate() && !matches!(region, Region::Volumes(_)) => {
                Some(Expr::symbol(symbol) / self.area_growth(dimension, region))
            }
            // The way to a neighbor. What changes along it with a gradient stays the same.
            Symbol::Offset(axis)
                if axis < dimension && matches!(region, Region::VolumeSides(..)) =>
            {
                let bends = (0..dimension).map(|k| displacement.derivative(axis, k) * offset(k));
                Some(Expr::symbol(symbol) + sum(bends))
            }
            Symbol::Offset(axis) if axis < dimension => {
                let change = displacement.neighbor(axis) - displacement.value(axis);
                Some(Expr::symbol(symbol) + change)
            }
            Symbol::Field(slot) | Symbol::Neighbor(slot)
                if slot.field != displacement.id()
                    && match symbol {
                        Symbol::Field(_) => problem.is_active(slot.field, self.domain),
                        _ if has_neighbors => problem.is_active(slot.field, self.domain),
                        _ => beyond.is_some_and(|beyond| {
                            slot.field != beyond.mesh.displacement.id()
                                && problem.is_active(slot.field, beyond.domain)
                        }),
                    } =>
            {
                let part = match symbol {
                    Symbol::Neighbor(_) => other,
                    _ => self,
                };
                if problem.is_on_edges(slot.field) {
                    let is_beyond = matches!(symbol, Symbol::Neighbor(_));
                    let value = part.current_on_edges(dimension, slot);
                    return Some(if is_beyond { other_side(&value) } else { value });
                }
                let slope_of = |axis, derivative: fn(usize) -> Part| {
                    let slope = part.derivative(dimension, axis, |k| {
                        let by = derivative(k);
                        Expr::symbol(Symbol::Field(Slot { part: by, ..slot }))
                    });
                    match symbol {
                        Symbol::Neighbor(_) => other_side(&slope),
                        _ => slope,
                    }
                };
                let slope = |axis| slope_of(axis, Part::Derivative);
                let stretch = part.distances.iter().find(|d| d.id() == slot.field);
                let stretch = stretch.map(|distance| {
                    let stretch = part.stretch(dimension, *distance);
                    match symbol {
                        Symbol::Neighbor(_) => other_side(&stretch),
                        _ => stretch,
                    }
                });
                let converted = match slot.part {
                    Part::Derivative(axis) => Some(slope(axis)),
                    Part::DerivativeRate(axis) => Some(slope_of(axis, Part::DerivativeRate)),
                    // Flows through the faces of control volumes already refer to moving faces.
                    Part::Rate if !part.is_solid && region.volumes_of().is_none() => {
                        // Seen from the moving mesh, a field also changes because the
                        // mesh reaches other places.
                        let rate = |axis| match symbol {
                            Symbol::Neighbor(_) => part.mesh.displacement.neighbor_rate(axis),
                            _ => part.mesh.displacement.rate(axis),
                        };
                        let drift = (0..dimension).map(|axis| rate(axis) * slope(axis));
                        // How the mesh gets to its place for a stationary solution does
                        // not matter.
                        Some(Expr::symbol(symbol) - (1.0 - approaching()) * sum(drift))
                    }
                    _ => None,
                };
                let Some(stretch) = stretch else {
                    return converted;
                };
                let mut current = &stretch * converted.unwrap_or_else(|| Expr::symbol(symbol));
                if slot.part == Part::Rate {
                    // The way from the wall also changes along with the shape.
                    let displacement = part.mesh.displacement;
                    let distance = Expr::symbol(Symbol::Field(Slot {
                        part: Part::Value,
                        ..slot
                    }));
                    let own = part.stretch(
                        dimension,
                        *(part.distances.iter().find(|d| d.id() == slot.field))
                            .expect("it has a stretch"),
                    );
                    let growth = rate_of(&own, displacement, dimension) * distance;
                    let growth = match symbol {
                        Symbol::Neighbor(_) => other_side(&growth),
                        _ => growth,
                    };
                    current = current + (1.0 - approaching()) * growth;
                }
                Some(current)
            }
            _ => None,
        })
    }

    /// A quantity of a field on edges, whose integrals along edges stay the same as they
    /// move. So its components turn and stretch with the shape.
    ///
    /// Of its derivatives, only those are meant that form the curl.
    fn current_on_edges(&self, dimension: usize, slot: Slot) -> Expr {
        let symbol = |component, part| {
            Expr::symbol(Symbol::Field(Slot {
                component,
                part,
                ..slot
            }))
        };
        let vector = |i: usize, part: Part| {
            let components = (0..dimension).map(|k| self.turned(i, k) * symbol(k, part));
            sum(components)
        };
        // Half of the difference between two derivatives that belong to a rotation.
        let half_curl = |axis: usize, component: usize, by: fn(usize) -> Part| {
            sum(planes(dimension).map(|[k, l]| {
                let difference = symbol(l, by(k)) - symbol(k, by(l));
                0.5 * self.turned_plane([axis, component], [k, l]) * difference
            }))
        };
        match slot.part {
            Part::Derivative(axis) => half_curl(axis, slot.component, Part::Derivative),
            Part::DerivativeRate(axis) => half_curl(axis, slot.component, Part::DerivativeRate),
            Part::Rate if !self.is_solid => {
                // At a fixed place, apart from a gradient, which has no meaning in a potential
                // and is tiny for waves, as they are so much faster than the mesh.
                let drift = (0..dimension).map(|axis| {
                    let curl = half_curl(slot.component, axis, Part::Derivative)
                        - half_curl(axis, slot.component, Part::Derivative);
                    self.mesh.displacement.rate(axis) * curl
                });
                vector(slot.component, Part::Rate) + (1.0 - approaching()) * sum(drift)
            }
            part => vector(slot.component, part),
        }
    }

    /// Entry of the matrix that turns a gradient by initial coordinates into the current one.
    fn turned(&self, axis: usize, initial: usize) -> Expr {
        &self.mesh.deformation.cofactor[axis][initial] / &self.mesh.deformation.volume
    }

    /// The same for the difference of derivatives in a plane.
    fn turned_plane(&self, [i, j]: [usize; 2], [k, l]: [usize; 2]) -> Expr {
        self.turned(i, k) * self.turned(j, l) - self.turned(i, l) * self.turned(j, k)
    }

    /// How much longer the way from a wall has become. Its direction is that in which the
    /// initial distance grows.
    fn stretch(&self, dimension: usize, distance: Field) -> Expr {
        // Prevents a division by zero in the middle between walls.
        const LEAST: f64 = 1e-6;
        let by_initial = |axis| distance.derivative(0, axis);
        let initial = (0..dimension).map(|axis| by_initial(axis).pow(2.0));
        let current =
            (0..dimension).map(|axis| self.derivative(dimension, axis, by_initial).pow(2.0));
        ((sum(initial) + LEAST) / (sum(current) + LEAST)).sqrt()
    }

    /// A component of the current surface vector for an initial area of one.
    fn surface_vector(&self, dimension: usize, region: Region, axis: usize) -> Expr {
        if is_around_volumes(region) {
            return self.moved(axis);
        }
        let row = &self.mesh.deformation.cofactor[axis];
        let vector = sum((0..dimension).map(|k| &row[k] * Expr::normal(k)));
        if matches!(region, Region::Meeting(_, 1)) {
            // Belongs to the surface of the other body, whose normal is seen reversed.
            other_side(&vector)
        } else {
            vector
        }
    }

    /// The current size of a volume or the current area of one of its faces along an axis,
    /// compared to the initial one.
    fn moved(&self, component: usize) -> Expr {
        Expr::symbol(Symbol::Moved(self.mesh.displacement.value_slot(component)))
    }

    fn area_growth(&self, dimension: usize, region: Region) -> Expr {
        let vector =
            (0..dimension).map(|axis| self.surface_vector(dimension, region, axis).pow(2.0));
        sum(vector).sqrt()
    }

    fn with_normals(&self, problem: &Problem, region: Region, expr: &Expr) -> Expr {
        let dimension = problem.dimension();
        expr.substitute(&|symbol| match symbol {
            Symbol::Normal(axis) if axis < dimension => {
                let vector = self.surface_vector(dimension, region, axis);
                Some(vector / self.area_growth(dimension, region))
            }
            _ => None,
        })
    }

    fn growth(&self, problem: &Problem, region: Region) -> Expr {
        match region {
            Region::Volume | Region::Domain(_) => self.mesh.deformation.volume.clone(),
            Region::Volumes(_) => self.moved(0),
            _ => self.area_growth(problem.dimension(), region),
        }
    }
}

/// Resistance against differences of the velocity at the surface of a fluid, compared to its
/// viscosity and the size of the cells. Own value.
const RESISTANCE: f64 = 1e4;

/// Keeps a fluid from flowing through a surface along which it can move freely.
pub fn add_flat_surface(
    problem: &mut Problem,
    side: Region,
    (velocity, pressure, viscosity): (Field, Field, &Expr),
) {
    let stress = crate::flow_stress(problem, velocity, pressure, viscosity);
    let dimension = problem.dimension();
    let along_normal =
        |part: &dyn Fn(usize) -> Expr| sum((0..dimension).map(|i| part(i) * Expr::normal(i)));
    let through = along_normal(&|i| velocity.value(i));
    let traction = along_normal(&|i| along_normal(&|j| stress[i][j].clone()));
    let force = RESISTANCE * viscosity / cell_size() * through - traction;
    for i in 0..dimension {
        problem.add_term(side, velocity.value_slot(i), &force * Expr::normal(i));
    }
}

/// Lets a fluid and a solid stick together and act on each other.
///
/// `side` is their interface as seen from the fluid.
pub fn add_flow_contact(
    problem: &mut Problem,
    side: Region,
    (velocity, pressure, viscosity): (Field, Field, &Expr),
    displacement: Field,
) {
    // The stress of the fluid is the exact force. The additional resistance only
    // acts on what remains of a difference of the velocities.
    let stress = crate::flow_stress(problem, velocity, pressure, viscosity);
    let dimension = problem.dimension();
    for (i, row) in stress.iter().enumerate().take(dimension) {
        let traction = sum((0..dimension).map(|j| &row[j] * Expr::normal(j)));
        // Steps towards a stationary solution do not describe a movement.
        let motion = (1.0 - approaching()) * displacement.rate(i);
        let slip = velocity.value(i) - motion;
        let force = RESISTANCE * viscosity / cell_size() * slip - traction;
        problem.add_term(side, displacement.value_slot(i), -&force);
        problem.add_term(side, velocity.value_slot(i), force);
    }
}

#[cfg(test)]
mod tests {
    use weakform_fem::{Element, TransientOptions, time};
    use weakform_mesh::rectangle_mesh;

    use super::*;

    #[test]
    fn the_distance_from_a_wall_does_not_change_at_a_fixed_place() {
        // The mesh is squeezed towards a wall at y = 0, which does not move.
        let mut problem = Problem::new(rectangle_mesh([0.0; 2], [1.0; 2], [2, 2]));
        let displacement = problem.add_field("displacement", 2, Element::Quadratic);
        let distance = problem.add_field("distance", 1, Element::Linear);
        let mesh = MovingMesh::new(&mut problem, displacement);
        let y = Expr::coordinate(1);
        let squeezed = displacement.value(1) + 0.2 * time() * &y;
        problem.add_term(
            Region::Volume,
            displacement.value_slot(0),
            displacement.value(0),
        );
        problem.add_term(Region::Volume, displacement.value_slot(1), squeezed);
        problem.add_term(
            Region::Volume,
            distance.value_slot(0),
            distance.value(0) - &y,
        );
        let mut shapes = MovingDomains::default();
        shapes.add_space(DomainId(0), mesh);
        shapes.add_distance(distance);
        let current = [distance.value(0), distance.rate(0)]
            .map(|value| shapes.current(&problem, DomainId(0), &value));
        let mut state = problem.zero_state();
        problem.interpolate(&mut state, distance, 0, &y).unwrap();
        let options = TransientOptions::fixed(1.0, 0.5);
        problem
            .solve_transient(&mut state, &options, |_| {})
            .unwrap();
        for (value, expected) in current.iter().zip([0.4, 0.0]) {
            let mean = problem.integrate(&state, Region::Volume, value, 4).unwrap();
            assert!(
                (mean - expected).abs() < 1e-5,
                "{mean} instead of {expected}"
            );
        }
    }
}
