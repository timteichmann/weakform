//! Interfaces that connect two sides without gluing them together.
//!
//! The fields must be separated at the interface, see [`Problem::separate`].

use weakform_fem::{
    BoundaryId, DomainId, Field, Problem, Region, approaching, cell_size, time_step,
};
use weakform_symbolic::{Expr, Symbol, sum};

use crate::operators::{Tensor, add_source};

/// The same quantity on the other side of an interface, where `domain` is.
fn other_side(expr: &Expr, domain: DomainId) -> Expr {
    expr.substitute(&|symbol| match symbol {
        Symbol::Field(slot) => Some(Expr::symbol(Symbol::Neighbor(slot))),
        Symbol::Normal(axis) => Some(-Expr::normal(axis)),
        Symbol::Domain(index) => Some(f64::from(u8::from(index == domain.0)).into()),
        _ => None,
    })
}

/// Adds the exchange of a scalar quantity through a thin layer.
///
/// The amount that passes per area is `coefficient` times the difference between
/// both sides. The interface is given by its boundary and the domains on both
/// sides.
pub fn add_exchange(
    problem: &mut Problem,
    boundary: BoundaryId,
    [a, b]: [DomainId; 2],
    coefficient: &Expr,
    field: Field,
) {
    for (domain, other) in [(a, b), (b, a)] {
        // What leaves one side has to arrive at the other one.
        let coefficient = 0.5 * (coefficient + other_side(coefficient, other));
        let difference = field.value(0) - field.neighbor(0);
        let region = Region::Side(boundary, domain);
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
    boundary: BoundaryId,
    [a, b]: [DomainId; 2],
    conductance: &Expr,
    potential: Field,
    temperature: Field,
) {
    for (domain, other) in [(a, b), (b, a)] {
        let conductance = 0.5 * (conductance + other_side(conductance, other));
        let drop = potential.value(0) - potential.neighbor(0);
        let power = 0.5 * conductance * drop.pow(2.0);
        add_source(problem, Region::Side(boundary, domain), temperature, &power);
    }
}

/// Two bodies that touch and may separate and slide on each other a little.
///
/// The method of Nitsche requires no additional unknowns: the pressure between
/// the bodies is their stress, corrected by a stiff spring that only acts on what
/// remains of an overlap.
pub struct Contact<'a> {
    pub boundary: BoundaryId,
    pub displacement: Field,
    /// The domain on each side with its stress and stiffness.
    pub sides: [(DomainId, &'a Tensor, &'a Expr); 2],
    /// Distance between both sides without load. If negative, one body is too
    /// large, as in a press fit.
    pub gap: &'a Expr,
    /// The largest ratio of friction and pressure.
    pub friction: Option<&'a Expr>,
    /// Whether friction acts against the movement in each time step. Otherwise,
    /// it acts against the whole displacement, as if it grew steadily.
    pub is_incremental: bool,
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
    pub fn add(&self, problem: &mut Problem) {
        // Large enough for quadratic elements. Larger values change nothing but
        // the accuracy of the linear solver.
        const STIFFNESS: f64 = 60.0;
        /// Friction starts smoothly below this fraction of the stiffness.
        const SMALL: f64 = 1e-12;
        let dimension = problem.dimension();
        let normal: Vec<Expr> = (0..dimension).map(Expr::normal).collect();
        let along_normal = |vector: &[Expr]| sum((0..dimension).map(|i| &vector[i] * &normal[i]));
        for (own, other) in [(0, 1), (1, 0)] {
            let (domain, stress, stiffness) = self.sides[own];
            let (other_domain, other_stress, other_stiffness) = self.sides[other];
            let other_stiffness = other_side(other_stiffness, other_domain);
            // The softer body determines how much both give way.
            let total = stiffness + &other_stiffness;
            let spring = STIFFNESS * 2.0 * stiffness * &other_stiffness / &total / cell_size();
            // The force on this side per area, more exact in the softer body.
            let force: Vec<Expr> = (0..dimension)
                .map(|i| {
                    let part = |j: usize| {
                        let own = &other_stiffness * &stress[i][j];
                        (own + stiffness * other_side(&other_stress[i][j], other_domain))
                            * &normal[j]
                    };
                    sum((0..dimension).map(part)) / &total
                })
                .collect();
            let jump: Vec<Expr> = (0..dimension)
                .map(|i| self.displacement.value(i) - self.displacement.neighbor(i))
                .collect();
            let overlap = along_normal(&jump) - self.gap;
            let pressure = (&spring * overlap - along_normal(&force)).max(&0.0.into());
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
                let region = Region::Side(self.boundary, domain);
                problem.add_term(region, self.displacement.value_slot(i), -traction);
            }
        }
    }
}
