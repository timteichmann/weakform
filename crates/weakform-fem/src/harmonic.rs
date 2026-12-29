//! Solutions that oscillate with a given frequency.

use std::sync::Arc;

use weakform_kernels::add_scaled;
use weakform_linalg::{
    Analysis, CsrMatrix, GmresOptions, Multigrid, MultigridOptions, Nodes, gmres, norm,
};
use weakform_symbolic::{Expr, Graph, Part, Slot, Symbol, sum};

use crate::assembly::Kernel;
use crate::exterior::ExteriorPart;
use crate::problem::{Constraint, Term};
use crate::solve::System;
use crate::{Error, Field, Problem, Region, State};

/// The imaginary unit in the equations of oscillating quantities.
pub fn imaginary_unit() -> Expr {
    Expr::imaginary_unit()
}

/// Marks what oscillates in equations that have an operating point, see
/// [`Problem::solve_harmonic_around`].
///
/// The product of an amplitude with it belongs to the oscillation, everything else to the
/// operating point.
pub fn disturbance() -> Expr {
    Expr::symbol(Symbol::Disturbance)
}

/// The value of an expression without any disturbance.
fn undisturbed(expr: &Expr) -> Expr {
    if !expr.contains(Symbol::Disturbance) {
        return expr.clone();
    }
    expr.substitute(&|symbol| (symbol == Symbol::Disturbance).then(|| 0.0.into()))
}

/// How an expression changes with a small disturbance.
fn disturbed(expr: &Expr) -> Expr {
    undisturbed(&expr.derivative(Symbol::Disturbance))
}

/// The value of an expression at a moment of an oscillation.
///
/// The product with the imaginary unit is what the expression was a quarter of an oscillation
/// later, which is its rate of change divided by the angular frequency.
pub(crate) fn momentary(expr: &Expr) -> Result<Expr, Error> {
    momentary_at(expr, &Expr::symbol(Symbol::AngularFrequency))
}

fn momentary_at(expr: &Expr, frequency: &Expr) -> Result<Expr, Error> {
    if !expr.contains(Symbol::ImaginaryUnit) {
        return Ok(expr.clone());
    }
    let [real, imaginary] = expr.complex_parts(&|_| None).ok_or(Error::ImaginaryUnit)?;
    let mut graph = Graph::default();
    let root = graph.insert(&imaginary);
    let mut result = real;
    for &symbol in graph.compile(&[root]).symbols() {
        let (Symbol::Field(slot) | Symbol::Neighbor(slot)) = symbol else {
            continue;
        };
        let (part, factor) = match slot.part {
            Part::Value => (Part::Rate, 1.0 / frequency),
            Part::Derivative(axis) => (Part::DerivativeRate(axis), 1.0 / frequency),
            Part::Rate => (Part::Value, -frequency),
            Part::DerivativeRate(axis) => (Part::Derivative(axis), -frequency),
            _ => return Err(Error::ImaginaryUnit),
        };
        let slot = Slot { part, ..slot };
        let later = match symbol {
            Symbol::Field(_) => Symbol::Field(slot),
            _ => Symbol::Neighbor(slot),
        };
        result = result + imaginary.derivative(symbol) * factor * Expr::symbol(later);
    }
    Ok(result)
}

/// The real and the imaginary part of an expression in which fields are real.
pub(crate) fn parts_of(expr: &Expr) -> Result<[Expr; 2], Error> {
    if !expr.contains(Symbol::ImaginaryUnit) {
        return Ok([expr.clone(), 0.0.into()]);
    }
    expr.complex_parts(&|_| None).ok_or(Error::ImaginaryUnit)
}

/// A quantity that oscillates with a single frequency, in equations of complex amplitudes.
///
/// The equations are the same in a problem for [`Problem::solve_harmonic`], where a single field
/// oscillates, and in any other one, where two fields are the parts of the amplitude.
#[derive(Clone, Copy, Debug)]
pub struct Amplitude {
    /// The field, or the real part if there is another one for the imaginary part.
    pub field: Field,
    pub imaginary: Option<Field>,
    pub angular_frequency: f64,
}

impl Amplitude {
    /// A value or a derivative of the amplitude, for a slot of [`Self::field`].
    pub fn at(&self, slot: Slot) -> Expr {
        let Some(imaginary) = self.imaginary else {
            return Expr::symbol(Symbol::Field(slot));
        };
        let (part, factor) = match slot.part {
            Part::Rate => (Part::Value, Some(self.angular_frequency)),
            Part::DerivativeRate(axis) => (Part::Derivative(axis), Some(self.angular_frequency)),
            part => (part, None),
        };
        let [real, imaginary] = [slot.field, imaginary.id()].map(|field| {
            Expr::symbol(Symbol::Field(Slot {
                field,
                part,
                ..slot
            }))
        });
        let value = real + imaginary_unit() * imaginary;
        match factor {
            Some(factor) => factor * imaginary_unit() * value,
            None => value,
        }
    }

    pub fn components(&self) -> usize {
        self.field.components()
    }

    pub fn value(&self, component: usize) -> Expr {
        self.at(self.field.value_slot(component))
    }

    pub fn rate(&self, component: usize) -> Expr {
        let slot = self.field.value_slot(component);
        self.at(Slot {
            part: Part::Rate,
            ..slot
        })
    }

    /// What a complex equation or value means for each field.
    pub fn split(&self, value: &Expr) -> Result<Vec<(Field, Expr)>, Error> {
        let Some(imaginary) = self.imaginary else {
            return Ok(vec![(self.field, value.clone())]);
        };
        let [first, second] = parts_of(value)?;
        Ok(vec![(self.field, first), (imaginary, second)])
    }

    /// Adds a term to the equation of the amplitude, see [`Problem::add_term`].
    pub fn add_term(
        &self,
        problem: &mut Problem,
        region: Region,
        test: Slot,
        coefficient: &Expr,
    ) -> Result<(), Error> {
        for (field, coefficient) in self.split(coefficient)? {
            let field = field.id();
            problem.add_term(region, Slot { field, ..test }, coefficient);
        }
        Ok(())
    }

    /// The real and the imaginary part of a formula of the amplitude, for results.
    ///
    /// With a single field they belong to the moment of the state. At phase zero that is the
    /// amplitude itself.
    pub fn parts(&self, value: &Expr) -> Result<[Expr; 2], Error> {
        if self.imaginary.is_some() {
            return parts_of(value);
        }
        let frequency = self.angular_frequency.into();
        let earlier = -imaginary_unit() * value;
        Ok([
            momentary_at(value, &frequency)?,
            momentary_at(&earlier, &frequency)?,
        ])
    }

    /// The square of its size, summed over all components.
    pub fn square(&self) -> Expr {
        let of = |field: Field, factor: f64, part: fn(Field, usize) -> Expr| {
            sum((0..field.components()).map(|i| (factor * part(field, i)).pow(2.0)))
        };
        let value = of(self.field, 1.0, Field::value);
        value
            + match self.imaginary {
                Some(field) => of(field, 1.0, Field::value),
                None => of(self.field, 1.0 / self.angular_frequency, Field::rate),
            }
    }
}

/// Values that oscillate as the real part of `(real + i imaginary) exp(i ω t)`, possibly around
/// others.
#[derive(Clone, Debug)]
pub struct Oscillation {
    pub angular_frequency: f64,
    real: Vec<f64>,
    imaginary: Vec<f64>,
    /// The operating point if there is one.
    base: Option<State>,
}

impl Oscillation {
    #[cfg(test)]
    pub(crate) fn new(angular_frequency: f64, real: Vec<f64>, imaginary: Vec<f64>) -> Self {
        Oscillation {
            angular_frequency,
            real,
            imaginary,
            base: None,
        }
    }

    /// The state around which everything oscillates, if it is not zero.
    pub fn base(&self) -> Option<&State> {
        self.base.as_ref()
    }

    /// The same with smaller or larger amplitudes.
    pub fn scaled(&self, factor: f64) -> Self {
        let scale = |values: &[f64]| values.iter().map(|value| factor * value).collect();
        Oscillation {
            real: scale(&self.real),
            imaginary: scale(&self.imaginary),
            ..self.clone()
        }
    }

    /// A factor for the amplitudes with which they are small compared to the operating point,
    /// so that everything depends on them linearly.
    pub fn small_factor(&self, problem: &Problem) -> f64 {
        /// Curvature then has an effect in the order of the square of this.
        const SMALL: f64 = 1e-4;
        let Some(base) = &self.base else {
            return 1.0;
        };
        let largest = |values: &[f64]| values.iter().fold(0.0_f64, |a, b| a.max(b.abs()));
        let factors = problem.fields.iter().map(|field| {
            let range = problem.dof_range(field);
            let own =
                largest(&self.real[range.clone()]).max(largest(&self.imaginary[range.clone()]));
            match largest(&base.values[range]) {
                size if size > 0.0 && own > 0.0 => SMALL * size / own,
                _ => 1.0,
            }
        });
        factors.fold(1.0, f64::min)
    }

    /// The state at the moment when the phase `ω t` has the given value.
    ///
    /// Products with [`imaginary_unit`] in expressions stand for their values a quarter of an
    /// oscillation later.
    pub fn at_phase(&self, phase: f64) -> State {
        let (sin, cos) = phase.sin_cos();
        let combine = |a: f64, b: f64| -> Vec<f64> {
            let pairs = self.real.iter().zip(&self.imaginary);
            pairs
                .map(|(real, imaginary)| a * real + b * imaginary)
                .collect()
        };
        let mut values = combine(cos, -sin);
        if let Some(base) = &self.base {
            add_scaled(&mut values, 1.0, &base.values);
        }
        State {
            values,
            rates: combine(-self.angular_frequency * sin, -self.angular_frequency * cos),
            time: phase / self.angular_frequency,
            time_step: 1.0,
            is_approaching: false,
            angular_frequency: self.angular_frequency,
        }
    }
}

/// The real matrix of twice the size that acts on alternating real and imaginary parts.
fn interleave(real: &CsrMatrix, imaginary: &CsrMatrix) -> CsrMatrix {
    let size = real.size();
    let mut starts = Vec::with_capacity(2 * size + 1);
    starts.push(0);
    let mut columns = Vec::with_capacity(4 * real.entry_count());
    let mut values = Vec::with_capacity(4 * real.entry_count());
    for row in 0..size {
        let (row_columns, a) = real.row(row);
        let (_, b) = imaginary.row(row);
        for part in 0..2 {
            for ((&column, &a), &b) in row_columns.iter().zip(a).zip(b) {
                columns.extend([2 * column, 2 * column + 1]);
                values.extend(if part == 0 { [a, -b] } else { [b, a] });
            }
            starts.push(columns.len());
        }
    }
    let mut matrix = CsrMatrix::from_pattern(starts, columns);
    matrix.values_mut().copy_from_slice(&values);
    matrix
}

/// Larger problems in three dimensions are solved iteratively if possible.
const DIRECT_LIMIT: usize = 20_000;
/// Relative error above which factors with single precision are not good enough.
const NEEDED_ACCURACY: f64 = 1e-9;
/// Iterations after which factors are used instead.
const MOST_ITERATIONS: usize = 300;
/// Damping that is added for the coarse grids, relative to the inertia. Without it, waves that
/// they do not resolve would be amplified.
const DAMPING: f64 = 1.0;

impl Problem {
    /// The unknowns at each point with their real and imaginary parts.
    fn complex_nodes(&self, fixed: &[bool], scale: &[f64]) -> Nodes {
        let nodes = self.nodes(fixed, scale, true);
        let count = nodes.mode_count;
        let unknowns = nodes.unknowns.iter().flat_map(|&unknown| match unknown {
            u32::MAX => [u32::MAX; 2],
            unknown => [2 * unknown, 2 * unknown + 1],
        });
        let mut modes = Vec::with_capacity(4 * nodes.modes.len());
        for modes_of_one in nodes.modes.chunks_exact(count.max(1)) {
            for part in 0..2 {
                let entries = modes_of_one.iter();
                modes.extend(entries.flat_map(|&m| if part == 0 { [m, 0.0] } else { [0.0, m] }));
            }
        }
        Nodes {
            size: 2 * nodes.size,
            unknowns: unknowns.collect(),
            mode_count: 2 * count,
            modes,
        }
    }

    /// The problems whose equations are the real and the imaginary part of those of this one, as
    /// if all fields were real.
    fn complex_equations(&self) -> Result<[Problem; 2], Error> {
        let mut terms = [Vec::new(), Vec::new()];
        for term in &self.terms {
            for (terms, coefficient) in terms.iter_mut().zip(parts_of(&term.coefficient)?) {
                if !coefficient.is_zero() {
                    terms.push(Term {
                        coefficient,
                        ..term.clone()
                    });
                }
            }
        }
        let mut constraints = [Vec::new(), Vec::new()];
        for constraint in &self.constraints {
            let mut own = [constraint.clone(), constraint.clone()];
            let count = own[0].values_mut().len();
            for index in 0..count {
                let parts = parts_of(&own[0].values_mut()[index])?;
                for (constraint, part) in own.iter_mut().zip(parts) {
                    constraint.values_mut()[index] = part;
                }
            }
            for (constraints, own) in constraints.iter_mut().zip(own) {
                constraints.push(own);
            }
        }
        let [first, second] = terms;
        let [real, imaginary] = constraints;
        let mut problems = [
            self.with_equations(first, real),
            self.with_equations(second, imaginary),
        ];
        problems[0].exteriors.clone_from(&self.exteriors);
        problems[1].exteriors = self.exteriors.iter().map(ExteriorPart::imaginary).collect();
        Ok(problems)
    }

    /// The problem with the equations of complex amplitudes as they are at a moment of an
    /// oscillation, or `None` if there are none.
    pub(crate) fn at_a_moment(&self) -> Result<Option<Problem>, Error> {
        let mut terms = self.terms.iter();
        if !terms.any(|term| term.coefficient.contains(Symbol::ImaginaryUnit)) {
            return Ok(None);
        }
        let terms = self.terms.iter().map(|term| {
            Ok(Term {
                coefficient: momentary(&term.coefficient)?,
                ..term.clone()
            })
        });
        let mut problem = self.with_equations(terms.collect::<Result<_, Error>>()?, Vec::new());
        problem.exteriors.clone_from(&self.exteriors);
        Ok(Some(problem))
    }

    /// Solves linear equations whose sources oscillate with the same frequency.
    ///
    /// Sources, prescribed values and material properties are complex numbers,
    /// written with [`imaginary_unit`]. Time derivatives become factors `i ω`.
    pub fn solve_harmonic(&self, angular_frequency: f64) -> Result<Oscillation, Error> {
        if !self.distant.is_empty() {
            // Radiation grows with the fourth power of the temperature.
            return Err(Error::NotLinear);
        }
        self.oscillate(None, angular_frequency)
    }

    /// The equations of the state around which everything oscillates, for
    /// [`Problem::solve_harmonic_around`].
    ///
    /// Nothing changes in time there, and what is multiplied with the imaginary unit vanishes:
    /// inertia, and the losses that complex properties describe. Waves that leave to the
    /// outside do not exist either.
    pub fn operating_point(&self) -> Result<Problem, Error> {
        let waves = self
            .exteriors
            .iter()
            .filter(|exterior| exterior.has_waves());
        let waves: Vec<_> = waves
            .flat_map(|exterior| [Some(exterior.field()), exterior.slope_field()])
            .flatten()
            .map(Field::id)
            .collect();
        let mut terms = Vec::new();
        for term in &self.terms {
            let [coefficient, _] = parts_of(&undisturbed(&term.coefficient))?;
            if !coefficient.is_zero() && !waves.contains(&term.test.field) {
                terms.push(Term {
                    coefficient,
                    ..term.clone()
                });
            }
        }
        let mut constraints = self.constraints.clone();
        for value in constraints.iter_mut().flat_map(Constraint::values_mut) {
            *value = parts_of(&undisturbed(value))?[0].clone();
        }
        let mut problem = self.with_equations(terms, constraints);
        problem.distant.clone_from(&self.distant);
        Ok(problem)
    }

    /// Solves for small oscillations around an operating point, which is a solution of
    /// [`Problem::operating_point`].
    ///
    /// Sources and prescribed values consist of a constant part and the product of a complex
    /// amplitude with [`disturbance`]. The equations may be nonlinear, but the result is
    /// proportional to the amplitudes.
    pub fn solve_harmonic_around(
        &self,
        state: &State,
        angular_frequency: f64,
    ) -> Result<Oscillation, Error> {
        let mut base = state.clone();
        base.rates.fill(0.0);
        base.is_approaching = false;
        self.oscillate(Some(base), angular_frequency)
    }

    /// The equations of small changes, apart from their sources.
    fn undisturbed(&self) -> Problem {
        let terms = self.terms.iter().map(|term| Term {
            coefficient: undisturbed(&term.coefficient),
            ..term.clone()
        });
        let mut constraints = self.constraints.clone();
        for value in constraints.iter_mut().flat_map(Constraint::values_mut) {
            *value = disturbed(value);
        }
        let mut problem = self.with_equations(terms.collect(), constraints);
        problem.exteriors.clone_from(&self.exteriors);
        problem
    }

    /// The real and imaginary part of the sources of small changes.
    fn disturbances(&self, base: &State) -> Result<Vec<Vec<f64>>, Error> {
        let terms = self.terms.iter().map(|term| Term {
            coefficient: disturbed(&term.coefficient),
            ..term.clone()
        });
        let terms = terms.filter(|term| !term.coefficient.is_zero()).collect();
        let mut sources = self.with_equations(terms, Vec::new());
        // What arrives from outside is no part of the operating point.
        sources.exteriors = Vec::new();
        let mut outside = self.with_equations(Vec::new(), Vec::new());
        let waves = self
            .exteriors
            .iter()
            .filter(|exterior| exterior.has_waves());
        outside.exteriors = waves.cloned().collect();
        let mut result = vec![vec![0.0; self.dof_count()]; 2];
        for (problem, state) in [(sources, base), (outside, &self.zero_state())] {
            for (part, result) in problem.complex_equations()?.iter().zip(&mut result) {
                part.prepare_exteriors()?;
                let kernels = part.compile_kernels(false)?;
                let own = part.assemble(&kernels, state, &self.no_rates(), None);
                add_scaled(result, 1.0, &own.values);
            }
        }
        Ok(result)
    }

    fn oscillate(&self, base: Option<State>, angular_frequency: f64) -> Result<Oscillation, Error> {
        let problems = match &base {
            Some(_) => self.undisturbed().complex_equations()?,
            None => self.complex_equations()?,
        };
        let around = base.clone().unwrap_or_else(|| self.zero_state());
        // All entries of either part have a place in both matrices.
        let terms = problems.iter().flat_map(|problem| &problem.terms);
        let mut all = self.with_equations(terms.cloned().collect(), Vec::new());
        all.exteriors.clone_from(&self.exteriors);
        let mut system = System::new(&all)?;
        if base.is_some() && system.leaves_out {
            return Err(Error::Linearization);
        }
        system.fit(&all, &around);
        let mut pattern = Arc::unwrap_or_clone(system.matrix);
        let size = self.dof_count();
        let mut fixed = Vec::new();
        let mut kernels = Vec::new();
        let mut prescribed = Vec::new();
        for problem in &problems {
            problem.prepare_exteriors()?;
            kernels.push(problem.compile_kernels(true)?);
            let mut state = self.zero_state();
            fixed = problem.apply_constraints(&mut state)?;
            prescribed.push(state.values);
        }
        // Entries for values and for rates, each with a real and an imaginary part.
        let mut stiffness = Vec::new();
        let mut rates = Vec::new();
        let mut source = Vec::new();
        for (problem, kernels) in problems.iter().zip(&kernels) {
            let mut assemble = |factor: f64| {
                pattern.set_zero();
                let factors = vec![factor; self.fields.len()];
                let residual = problem.assemble(kernels, &around, &factors, Some(&mut pattern));
                (pattern.values().to_vec(), residual.values)
            };
            let (values, own_source) = assemble(0.0);
            // Rates enter linearly, so their part is the difference to the matrices without them.
            let own_rates = if kernels.iter().any(Kernel::uses_rates) {
                let mut own_rates = assemble(angular_frequency).0;
                add_scaled(&mut own_rates, -1.0, &values);
                own_rates
            } else {
                vec![0.0; values.len()]
            };
            stiffness.push(values);
            rates.push(own_rates);
            source.push(own_source);
        }
        // Radiation between surfaces.
        let mut remote = vec![Vec::new(); size];
        if let Some(base) = &base {
            source = self.disturbances(base)?;
            pattern.set_zero();
            let mut others = self.with_equations(Vec::new(), Vec::new());
            others.exteriors = Vec::new();
            others.distant.clone_from(&self.distant);
            let rest = others.assemble(&[], base, &self.no_rates(), Some(&mut pattern));
            add_scaled(&mut stiffness[0], 1.0, pattern.values());
            for part in rest.remote {
                part.add_entries(&mut remote);
            }
        }
        // They are the values times `i ω`.
        let mut real = pattern.clone();
        let mut imaginary = pattern.clone();
        for (index, value) in real.values_mut().iter_mut().enumerate() {
            *value = stiffness[0][index] - rates[1][index];
        }
        for (index, value) in imaginary.values_mut().iter_mut().enumerate() {
            *value = stiffness[1][index] + rates[0][index];
        }

        let has_remote = remote.iter().any(|row| !row.is_empty());
        if has_remote {
            let mut places = remote.clone();
            for (_, value) in places.iter_mut().flatten() {
                *value = 0.0;
            }
            real = real.with_entries(remote);
            imaginary = imaginary.with_entries(places);
        }

        for part in [&real, &imaginary] {
            self.check_defined(0, |row| {
                part.row(row).1.iter().all(|value| value.is_finite())
            })?;
        }
        self.check_defined(0, |row| source.iter().all(|part| part[row].is_finite()))?;

        for (row, fixed) in fixed.iter_mut().enumerate() {
            let entries = real.row(row).1.iter().chain(imaginary.row(row).1);
            *fixed |= entries.into_iter().all(|&value| value == 0.0);
        }
        let uses_grids = self.mesh.dimension() == 3
            && size > DIRECT_LIMIT
            && !has_remote
            && self.solved_fields().all(|field| field.element.is_nodal());
        let mut damped = uses_grids.then(|| {
            let mut damping = imaginary.clone();
            let values = damping.values_mut().iter_mut().enumerate();
            values.for_each(|(i, value)| *value += DAMPING * rates[1][i]);
            interleave(&real, &damping)
        });
        let mut matrix = interleave(&real, &imaginary);
        let mut target = vec![0.0; 2 * size];
        for i in (0..size).filter(|&i| fixed[i]) {
            target[2 * i] = prescribed[0][i];
            target[2 * i + 1] = prescribed[1][i];
        }
        let mut right = vec![0.0; 2 * size];
        matrix.multiply(&target, &mut right);
        for i in 0..size {
            for (part, source) in [source[0][i], source[1][i]].into_iter().enumerate() {
                let index = 2 * i + part;
                right[index] = if fixed[i] {
                    target[index]
                } else {
                    -source - right[index]
                };
            }
        }
        let fixed: Vec<bool> = fixed.iter().flat_map(|&fixed| [fixed; 2]).collect();
        crate::solve::eliminate(&mut matrix, &fixed);

        // Scale by the absolute values, because either part may vanish.
        let mut magnitude = real.clone();
        for row in 0..size {
            let (columns, values) = magnitude.row_mut(row);
            for ((value, other), &column) in
                values.iter_mut().zip(imaginary.row(row).1).zip(columns)
            {
                let is_fixed = fixed[2 * row] || fixed[2 * column as usize];
                *value = match is_fixed {
                    true if row == column as usize => 1.0,
                    true => 0.0,
                    false => value.hypot(*other),
                };
            }
        }
        let single = self.scaling(&magnitude);
        let scale: Vec<f64> = single.iter().flat_map(|&s| [s; 2]).collect();
        matrix.scale_symmetrically(&scale);
        for ((value, scale), fixed) in right.iter_mut().zip(&scale).zip(&fixed) {
            *value *= if *fixed { 1.0 / scale } else { *scale };
        }
        let mut solution = vec![0.0; 2 * size];
        if norm(&right) > 0.0 {
            let grids = damped.take().and_then(|mut damped| {
                crate::solve::eliminate(&mut damped, &fixed);
                damped.scale_symmetrically(&scale);
                let of_one: Vec<bool> = fixed.iter().copied().step_by(2).collect();
                let nodes = self.complex_nodes(&of_one, &single);
                Multigrid::new(&damped, &nodes, &MultigridOptions::default()).ok()
            });
            let is_solved = grids.is_some_and(|grids| {
                let options = GmresOptions {
                    tolerance: 1e-9,
                    max_iterations: MOST_ITERATIONS,
                    ..GmresOptions::default()
                };
                let outcome = gmres(&matrix, &grids, &right, &mut solution, &options);
                outcome.converged
            });
            if !is_solved {
                let analysis = Analysis::new(&matrix, None).with_corrections();
                let options = GmresOptions {
                    tolerance: 1e-12,
                    max_iterations: 30,
                    restart: 30,
                };
                let mut factors = crate::solve::factors(&matrix, &analysis)?;
                let mut outcome = gmres(&matrix, &factors, &right, &mut solution, &options);
                if !outcome.is_within(NEEDED_ACCURACY) && factors.need_precision() {
                    drop(factors);
                    factors = crate::solve::factors(&matrix, &analysis)?;
                    outcome = gmres(&matrix, &factors, &right, &mut solution, &options);
                }
                if outcome.relative_residual.is_nan() || outcome.relative_residual > 1e-6 {
                    return Err(Error::Singular);
                }
            }
        }
        for (value, scale) in solution.iter_mut().zip(&scale) {
            *value *= scale;
        }

        let part = |first: usize| {
            let mut values: Vec<f64> = solution.iter().skip(first).step_by(2).copied().collect();
            self.update_outer_slopes(&mut values);
            values
        };
        let result = Oscillation {
            angular_frequency,
            real: part(0),
            imaginary: part(1),
            base,
        };
        if result.base.is_some() {
            return Ok(result);
        }
        // In a linear problem the matrices do not depend on the solution.
        for (problem, kernels) in problems.iter().zip(kernels) {
            let suspects: Vec<Kernel> = kernels.into_iter().filter(|k| !k.is_linear).collect();
            if suspects.is_empty() {
                continue;
            }
            let mut matrix_at = |state: &State| {
                pattern.set_zero();
                problem.assemble(&suspects, state, &self.no_rates(), Some(&mut pattern));
                pattern.values().to_vec()
            };
            let reference = matrix_at(&self.zero_state());
            for phase in [0.0, 1.0] {
                let mut changes = matrix_at(&result.at_phase(phase));
                add_scaled(&mut changes, -1.0, &reference);
                // Scaled entries have no unit, so that equations of all sizes count.
                let mut rest = changes.as_slice();
                for row in 0..size {
                    let columns = real.row(row).0;
                    let (changes, others) = rest.split_at(columns.len());
                    rest = others;
                    let is_small = |(&column, change): (&u32, &f64)| {
                        let column = column as usize;
                        let is_free = !fixed[2 * row] && !fixed[2 * column];
                        !is_free || (change * single[row] * single[column]).abs() <= 1e-6
                    };
                    if !columns.iter().zip(changes).all(is_small) {
                        return Err(Error::NotLinear);
                    }
                }
            }
        }
        Ok(result)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A loss is a value that lags behind.
    #[test]
    fn products_with_the_unit_are_later() {
        let mut problem = Problem::new(weakform_mesh::interval_mesh(0.0, 1.0, 2));
        let u = problem.add_field("u", 1, crate::Element::Linear);
        let count = problem.dof_count();
        let oscillation = Oscillation {
            angular_frequency: 5.0,
            real: vec![3.0; count],
            imaginary: vec![4.0; count],
            base: None,
        };
        // (2 + 0.5 i) (3 + 4 i) = 4 + 9.5 i, and its rate is that times 5 i
        let loss = 2.0 + 0.5 * imaginary_unit();
        let first = problem.mesh().boundary("x_min").unwrap();
        let region = crate::Region::Boundary(first);
        for (value, expected) in [(u.value(0), [4.0, 9.5]), (u.rate(0), [-47.5, 20.0])] {
            for phase in [0.0_f64, 0.7] {
                let state = oscillation.at_phase(phase);
                let result = problem.integrate(&state, region, &(&loss * value.clone()), 1);
                let expected = expected[0] * phase.cos() - expected[1] * phase.sin();
                assert!((result.unwrap() - expected).abs() < 1e-12);
            }
        }
    }
}
