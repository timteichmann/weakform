//! Interfaces that connect two sides without gluing them together.
//!
//! The fields must be separated at the interface, see [`Problem::separate`].

use weakform_fem::{
    BoundaryId, DomainId, Field, Problem, Region, approaching, cell_size, time_step,
};
use weakform_symbolic::{Expr, Symbol, sum};

use crate::large_strain::Deformation;
use crate::operators::{Tensor, add_source};

/// Where two bodies touch, as seen from each of them.
#[derive(Clone, Debug)]
pub struct Interface {
    pub sides: [(Region, DomainId); 2],
    /// The part of the surface through which something can pass.
    share: Expr,
}

impl Interface {
    /// A boundary between two domains.
    pub fn new(boundary: BoundaryId, domains: [DomainId; 2]) -> Self {
        Interface {
            sides: domains.map(|domain| (Region::Side(boundary, domain), domain)),
            share: 1.0.into(),
        }
    }

    /// Surfaces that may slide on each other by any distance, see
    /// [`Problem::add_meeting`].
    ///
    /// Something can only pass where the `distance` between both is not positive.
    pub fn of_meeting(problem: &Problem, index: usize, distance: &Expr) -> Self {
        /// Distance compared to the size of the cells up to which surfaces still touch,
        /// since stresses are not exact. Nothing passes any more at twice of it.
        const SMALL: f64 = 0.05;
        let share = 2.0 - distance / (SMALL * cell_size());
        Interface {
            sides: [0, 1].map(|side| {
                let domain = problem.meeting_domain(index, side);
                (Region::Meeting(index, side), domain)
            }),
            share: share.max(&0.0.into()).min(&1.0.into()),
        }
    }

    /// Each side with the other one.
    fn views(&self) -> [((Region, DomainId), DomainId); 2] {
        let [a, b] = self.sides;
        [(a, b.1), (b, a.1)]
    }
}

/// The same quantity as seen from the other side of an interface, where `domain` is.
pub fn other_side(expr: &Expr, domain: DomainId) -> Expr {
    expr.substitute(&|symbol| match symbol {
        Symbol::Field(slot) => Some(Expr::symbol(Symbol::Neighbor(slot))),
        Symbol::Neighbor(slot) => Some(Expr::symbol(Symbol::Field(slot))),
        Symbol::Normal(axis) => Some(-Expr::normal(axis)),
        Symbol::Offset(axis) => Some(-offset(axis)),
        Symbol::Domain(index) => Some(f64::from(u8::from(index == domain.0)).into()),
        Symbol::NeighborDomain(index) => Some(Expr::symbol(Symbol::Domain(index))),
        _ => None,
    })
}

/// The way to the initial place of the point on the other side.
fn offset(axis: usize) -> Expr {
    Expr::symbol(Symbol::Offset(axis))
}

/// The same quantity as seen from the other side of a region, where `domain` is.
fn beyond(region: Region, expr: &Expr, domain: DomainId) -> Expr {
    let expr = other_side(expr, domain);
    if !matches!(region, Region::Meeting(..)) {
        return expr;
    }
    expr.substitute(&|symbol| match symbol {
        Symbol::Coordinate(axis) => Some(Expr::coordinate(axis) + offset(axis)),
        _ => None,
    })
}

/// Adds the exchange of a scalar quantity through a thin layer.
///
/// The amount that passes per area is `coefficient` times the difference between
/// both sides.
pub fn add_exchange(
    problem: &mut Problem,
    interface: &Interface,
    coefficient: &Expr,
    field: Field,
) {
    for ((region, _), other) in interface.views() {
        // What leaves one side has to arrive at the other one.
        let coefficient =
            0.5 * &interface.share * (coefficient + beyond(region, coefficient, other));
        let difference = field.value(0) - field.neighbor(0);
        problem.add_term(region, field.value_slot(0), coefficient * difference);
    }
}

/// Adds the exchange of a scalar quantity through a thin layer that belongs to one of
/// two domains.
///
/// The `coefficient` is that of [`add_exchange`], formed with the fields in the
/// first domain.
pub fn add_layer_exchange(
    problem: &mut Problem,
    boundary: BoundaryId,
    [inside, outside]: [DomainId; 2],
    coefficient: &Expr,
    field: Field,
) {
    let seen_from_outside = other_side(coefficient, inside);
    for (domain, coefficient) in [(inside, coefficient), (outside, &seen_from_outside)] {
        let difference = field.value(0) - field.neighbor(0);
        let region = Region::Side(boundary, domain);
        problem.add_term(region, field.value_slot(0), coefficient * difference);
    }
}

/// Adds the heat that a current generates in a thin layer that resists it.
///
/// Half of it goes to each side.
pub fn add_contact_heating(
    problem: &mut Problem,
    interface: &Interface,
    conductance: &Expr,
    potential: Field,
    temperature: Field,
) {
    for ((region, _), other) in interface.views() {
        let conductance =
            0.5 * &interface.share * (conductance + beyond(region, conductance, other));
        let drop = potential.value(0) - potential.neighbor(0);
        let power = 0.5 * conductance * drop.pow(2.0);
        add_source(problem, region, temperature, &power);
    }
}

/// Two bodies that touch and may separate and slide on each other.
///
/// They only slide a little at a boundary between two domains, and as far as they want if
/// their surfaces meet, see [`Problem::add_meeting`].
///
/// The method of Nitsche requires no additional unknowns: the pressure between
/// the bodies is their stress, corrected by a stiff spring that only acts on what
/// remains of an overlap. The stiffness of both sides determines their weight in the stress.
pub struct Contact<'a> {
    pub interface: &'a Interface,
    pub displacement: Field,
    /// The stress and stiffness on each side.
    pub materials: [(&'a Tensor, &'a Expr); 2],
    /// Given if it may be large. Stresses are those per current area then.
    pub deformation: Option<&'a Deformation>,
    /// Distance between both sides without load. If negative, one body is too
    /// large, as in a press fit.
    pub gap: &'a Expr,
    /// The largest ratio of friction and pressure.
    pub friction: Option<&'a Expr>,
    /// Whether friction acts against the movement in each time step. Otherwise,
    /// it acts against the whole displacement, as if it grew steadily.
    pub is_incremental: bool,
    /// Whether the forces follow from an energy, which makes the equations symmetric as modes
    /// need them. Without friction, the solutions are the same.
    pub has_energy: bool,
}

/// Holds a body in place that nothing supports before it touches another one.
///
/// The resistance only acts on the way to a stationary solution, see
/// [`Problem::solve_gradually`]. `length` is the size of the model.
pub fn add_support(
    problem: &mut Problem,
    region: Region,
    displacement: Field,
    stiffness: &Expr,
    length: f64,
) {
    const STRENGTH: f64 = 0.1;
    let resistance = approaching() * STRENGTH / (length * length) * stiffness;
    for i in 0..displacement.components() {
        let force = &resistance * displacement.rate(i);
        problem.add_term(region, displacement.value_slot(i), force);
    }
}

impl Contact<'_> {
    /// The current normal of the second surface where bodies meet, times any factor.
    fn second_normal(&self, dimension: usize, domain: DomainId) -> Vec<Expr> {
        let normal = |axis| Expr::symbol(Symbol::SecondNormal(axis));
        match self.deformation {
            Some(deformation) => {
                let rows = deformation.cofactor.iter().take(dimension);
                let vector = rows.map(|row| sum((0..dimension).map(|k| &row[k] * normal(k))));
                vector.map(|value| other_side(&value, domain)).collect()
            }
            None => (0..dimension).map(normal).collect(),
        }
    }

    pub fn add(&self, problem: &mut Problem) {
        // About twice the bound for the stress of quadratic elements in steel. Much larger values
        // are not more accurate, but push points that begin to touch so hard that solutions are
        // difficult to find.
        const STIFFNESS: f64 = 10.0;
        /// Friction starts smoothly below this fraction of the stiffness.
        const SMALL: f64 = 1e-12;
        let dimension = problem.dimension();
        let mut normal: Vec<Expr> = (0..dimension).map(Expr::normal).collect();
        let mut growth = Expr::constant(1.0);
        if let Some(deformation) = self.deformation {
            let vector = deformation.surface_vector(dimension);
            growth = sum(vector.iter().map(|v| v.pow(2.0))).sqrt();
            normal = vector.iter().map(|v| v / &growth).collect();
        }
        let along_normal = |vector: &[Expr]| sum((0..dimension).map(|i| &vector[i] * &normal[i]));
        let is_meeting = |region| matches!(region, Region::Meeting(..));
        for (own, ((region, domain), other_domain)) in
            self.interface.views().into_iter().enumerate()
        {
            if own == 1 && is_meeting(region) {
                // The forces on the first body act on this one in the other direction.
                break;
            }
            let (stress, stiffness) = self.materials[own];
            let (other_stress, other_stiffness) = self.materials[1 - own];
            let other_stiffness = beyond(region, other_stiffness, other_domain);
            // The softer body determines how much both give way.
            let total = stiffness + &other_stiffness;
            let spring = STIFFNESS * 2.0 * stiffness * &other_stiffness / &total / cell_size();
            // The force on this side per area, more exact in the softer body.
            let force: Vec<Expr> = (0..dimension)
                .map(|i| {
                    let part = |j: usize| {
                        let own = &other_stiffness * &stress[i][j];
                        (own + stiffness * beyond(region, &other_stress[i][j], other_domain))
                            * &normal[j]
                    };
                    sum((0..dimension).map(part)) / &total
                })
                .collect();
            let jump: Vec<Expr> = (0..dimension)
                .map(|i| self.displacement.value(i) - self.displacement.neighbor(i))
                .collect();
            let overlap = if is_meeting(region) {
                // The point that is met moves along the second surface with each change. The
                // distance along the normal follows from the plane that touches it there.
                let second = self.second_normal(dimension, other_domain);
                let way = (0..dimension).map(|i| (&jump[i] - offset(i)) * &second[i]);
                sum(way) / along_normal(&second)
            } else {
                along_normal(&jump)
            };
            let overlap = overlap - self.gap;
            let tension = along_normal(&force);
            let pressure = (&spring * overlap - &tension).max(&0.0.into());
            if self.has_energy {
                // The variation of this contains the same pressure, and otherwise only what
                // vanishes with the overlap or the tension of an open gap.
                let energy = growth * (pressure.pow(2.0) - tension.pow(2.0)) / (2.0 * spring);
                self.add_variation(problem, &energy);
                break;
            }
            let mut traction: Vec<Expr> = normal.iter().map(|n| -&pressure * n).collect();
            if let Some(friction) = self.friction {
                let slip: Vec<Expr> = if self.is_incremental {
                    let rate = |i| self.displacement.rate(i) - self.displacement.neighbor_rate(i);
                    (0..dimension).map(|i| time_step() * rate(i)).collect()
                } else {
                    jump
                };
                // The force that would keep both sides together.
                let wanted: Vec<Expr> = (0..dimension)
                    .map(|i| &force[i] - &spring * &slip[i])
                    .collect();
                let through = along_normal(&wanted);
                let wanted: Vec<Expr> = (0..dimension)
                    .map(|i| &wanted[i] - &through * &normal[i])
                    .collect();
                let smallest = SMALL * stiffness * &other_stiffness / &total;
                let size = sum(wanted.iter().map(|w| w.pow(2.0))) + smallest.pow(2.0);
                let limit = friction * &pressure;
                let fraction = &limit / size.sqrt().max(&limit).max(&smallest);
                for (traction, wanted) in traction.iter_mut().zip(wanted) {
                    *traction = &*traction + &fraction * wanted;
                }
            }
            for (i, traction) in traction.iter().enumerate() {
                let force = -traction * &growth;
                let test = self.displacement.value_slot(i);
                if is_meeting(region) {
                    let (opposite, _) = self.interface.sides[1];
                    problem.add_term(opposite, test, -beyond(region, &force, domain));
                }
                problem.add_term(region, test, force);
            }
        }
    }

    /// Adds the variation of an energy per area as seen from the first side.
    fn add_variation(&self, problem: &mut Problem, energy: &Expr) {
        let [(region, domain), (opposite, _)] = self.interface.sides;
        let found = std::cell::RefCell::new(Vec::new());
        energy.substitute(&|symbol| {
            if let Symbol::Field(slot) | Symbol::Neighbor(slot) = symbol
                && slot.field == self.displacement.id()
                && !slot.part.is_rate()
                && !found.borrow().contains(&symbol)
            {
                found.borrow_mut().push(symbol);
            }
            None
        });
        for symbol in found.into_inner() {
            let change = energy.derivative(symbol);
            match symbol {
                Symbol::Field(slot) => problem.add_term(region, slot, change),
                Symbol::Neighbor(slot) => {
                    problem.add_term(opposite, slot, beyond(region, &change, domain));
                }
                _ => {}
            }
        }
    }
}
