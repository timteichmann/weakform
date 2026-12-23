//! Second derivatives in time.

use weakform_fem::{Field, Problem, Region, imaginary_unit};
use weakform_symbolic::Expr;

/// How quantities with inertia change in time.
#[derive(Clone, Copy, Debug)]
pub enum Motion {
    /// Natural oscillations, see [`Problem::solve_eigen`]. The eigenvalues are
    /// the squares of the angular frequencies.
    Modes,
    /// Forced oscillations with an angular frequency, see
    /// [`Problem::solve_harmonic`].
    Harmonic(f64),
    /// Any change in time. The field stands for the first derivative. It must
    /// have the same components and element as the quantity itself.
    Transient(Field),
}

impl Motion {
    /// The second time derivative of a component of a field.
    ///
    /// For natural oscillations it is replaced by the first one, which the
    /// solver expects.
    pub fn acceleration(self, field: Field, component: usize) -> Expr {
        match self {
            Motion::Modes => field.rate(component),
            Motion::Harmonic(frequency) => frequency * imaginary_unit() * field.rate(component),
            Motion::Transient(rate) => rate.rate(component),
        }
    }

    /// Adds inertia: `density` times the second time derivative of a field.
    pub fn add_inertia(self, problem: &mut Problem, region: Region, field: Field, density: &Expr) {
        for i in 0..field.components() {
            let term = density * self.acceleration(field, i);
            problem.add_term(region, field.value_slot(i), term);
            if let Motion::Transient(rate) = self {
                let definition = density * (rate.value(i) - field.rate(i));
                problem.add_term(region, rate.value_slot(i), definition);
            }
        }
    }
}
