//! Sections such as `[coil.a]`: conductors with a current or voltage.
//!
//! The current, the voltage and the linked flux are unknowns that are the same everywhere.
//! A coil of thin wires has the same current density everywhere, in a solid conductor it
//! follows from the electric field.

use std::f64::consts::{PI, TAU};

use weakform_fem::{Element, Field, Region};
use weakform_mesh::DomainId;
use weakform_physics::add_current;
use weakform_symbolic::{Expr, sum};

use crate::ModelError;
use crate::document::{Entry, Section};
use crate::periodic::total_area;
use crate::setup::{Setup, is_name, magnitude};

/// A field and its imaginary part if it oscillates.
pub(crate) type Parts = Vec<Field>;

pub(crate) struct Coil<'a> {
    section: &'a Section,
    /// Domains with the direction of the current in them.
    sides: Vec<(Vec<DomainId>, f64)>,
    /// Number of turns, or none for a solid conductor.
    turns: Option<f64>,
    current: Parts,
    voltage: Parts,
    /// The flux through all turns, if there are any.
    flux: Parts,
}

/// How fast a value changes, for each of its parts.
fn rates(parts: &[Field], component: usize, angular_frequency: Option<f64>) -> Vec<Expr> {
    match (parts, angular_frequency) {
        ([real, imaginary], Some(frequency)) => vec![
            -frequency * imaginary.value(component),
            frequency * real.value(component),
        ],
        _ => vec![parts[0].rate(component)],
    }
}

/// Creates the unknowns of all coils and the names for formulas.
pub(crate) fn create_coils<'a>(
    setup: &mut Setup<'a>,
    active: &[DomainId],
    part_count: usize,
) -> Result<Vec<Coil<'a>>, ModelError> {
    let mut coils: Vec<Coil<'a>> = Vec::new();
    for section in setup.document.subsections("coil") {
        let name = &section.path[1];
        let failed = |message: String| Err(ModelError::new(section.line, message));
        if !is_name(name) {
            return failed(format!("Invalid name of coil: \"{name}\""));
        }
        let dimension = setup.problem.dimension();
        if dimension == 1 {
            return failed("[coil] requires a two- or three-dimensional model".to_owned());
        }
        let mut sides = match section.get("domains") {
            Some(entry) => vec![(setup.domain_list(entry)?, 1.0)],
            None => match setup.problem.mesh().domain(name) {
                Some(id) => vec![(vec![id], 1.0)],
                None => return Err(section.require("domains").err().expect("it is missing")),
            },
        };
        let is_solid = match section.get("solid") {
            Some(entry) => {
                entry.switch()?;
                if dimension == 3 {
                    return Err(entry.error("Only available in two dimensions"));
                }
                true
            }
            None => false,
        };
        for key in ["turns", "return", "resistance", "fill"] {
            if let Some(entry) = section.get(key).filter(|_| is_solid) {
                return Err(entry.error("Not compatible with \"solid\""));
            }
        }
        if let Some(entry) = section.get("return") {
            if dimension == 3 {
                return Err(entry.error("Only available in two dimensions"));
            }
            sides.push((setup.domain_list(entry)?, -1.0));
        }
        let mut own: Vec<DomainId> = Vec::new();
        for &id in sides.iter().flat_map(|(domains, _)| domains) {
            let name = &setup.problem.mesh().domain_names()[id.0];
            if !active.contains(&id) {
                return failed(format!("[magnetic] not active in \"{name}\""));
            }
            if own.contains(&id) || coils.iter().any(|coil| coil.domains().any(|d| d == id)) {
                return failed(format!("Domain \"{name}\": duplicate coil"));
            }
            own.push(id);
        }
        let turns = match section.get("turns") {
            Some(entry) => Some(entry.positive(&setup.given)?),
            None => (!is_solid).then_some(1.0),
        };
        let mut quantities = vec!["current", "voltage"];
        if !is_solid {
            quantities.push("flux");
        }
        let mut fields = Vec::new();
        for quantity in quantities {
            let mut parts = Vec::new();
            for suffix in &["", "_im"][..part_count] {
                let key = format!("{quantity}_{name}{suffix}");
                let field = setup.problem.add_field(&key, 1, Element::Uniform);
                setup.define(&key, field.value(0))?;
                setup.global_names.insert(key, field.value(0));
                parts.push(field);
            }
            fields.push(parts);
        }
        let mut fields = fields.into_iter();
        let mut next = || fields.next().unwrap_or_default();
        coils.push(Coil {
            section,
            sides,
            turns,
            current: next(),
            voltage: next(),
            flux: next(),
        });
    }
    Ok(coils)
}

impl Coil<'_> {
    pub fn domains(&self) -> impl Iterator<Item = DomainId> {
        self.sides
            .iter()
            .flat_map(|(domains, _)| domains.iter().copied())
    }

    /// Adds the currents of the coil and its circuit. Returns the heat in its domains.
    pub fn add(
        &self,
        setup: &mut Setup<'_>,
        potential: &[Field],
        angular_frequency: Option<f64>,
        has_rates: bool,
    ) -> Result<Vec<(DomainId, Expr)>, ModelError> {
        let circuit = Circuit::new(setup, self.section, angular_frequency, has_rates)?;
        let heat = match self.turns {
            Some(turns) => self.add_winding(setup, &circuit, turns, potential)?,
            None => self.add_solid(setup, &circuit, potential)?,
        };
        // The mean over an oscillation is half of the value for the amplitude.
        let factor = if angular_frequency.is_some() {
            0.5
        } else {
            1.0
        };
        Ok(heat
            .into_iter()
            .map(|(domain, value)| (domain, factor * value))
            .collect())
    }

    /// Adds the equation that gives either the current or the voltage, on the unknown
    /// that it determines. Returns the other one, for which `Circuit::closes` is needed.
    fn add_supply(&self, setup: &mut Setup<'_>, circuit: &Circuit) -> Result<Parts, ModelError> {
        let [current, voltage] = ["current", "voltage"].map(|key| self.section.get(key));
        let (entry, given, open) = match (current, voltage) {
            (Some(_), Some(entry)) => {
                return Err(entry.error("Not compatible with \"current\""));
            }
            (Some(entry), None) => (entry, &self.current, &self.voltage),
            (None, Some(entry)) => (entry, &self.voltage, &self.current),
            (None, None) => {
                let message = format!(
                    "[{}]: \"current\" or \"voltage\" required",
                    self.section.name()
                );
                return Err(ModelError::new(self.section.line, message));
            }
        };
        let values = circuit.supply(setup, self.section, entry)?;
        for (&field, value) in given.iter().zip(values) {
            circuit.add(setup, field, field.value(0) - value);
        }
        Ok(open.clone())
    }

    fn add_winding(
        &self,
        setup: &mut Setup<'_>,
        circuit: &Circuit,
        turns: f64,
        potential: &[Field],
    ) -> Result<Vec<(DomainId, Expr)>, ModelError> {
        let fill = match self.section.get("fill") {
            Some(entry) => {
                let fill = entry.positive(&setup.given)?;
                if fill > 1.0 {
                    return Err(entry.error("Value between 0 and 1 required"));
                }
                fill
            }
            None => 1.0,
        };
        // Turns per area, along the direction of the current.
        let mut windings: Vec<(DomainId, Vec<Expr>)> = Vec::new();
        for (domains, sign) in &self.sides {
            let direction = self.direction(setup)?;
            let area = self.area(setup, circuit, domains)?;
            for &domain in domains {
                let density = direction.iter().map(|d| sign * turns / area * d);
                windings.push((domain, density.collect()));
            }
        }
        let resistance = match self.section.get("resistance") {
            Some(entry) => Some(entry.formula(&circuit.names)?),
            None => None,
        };
        let mut volume = 0.0;
        for (domain, _) in &windings {
            volume += circuit.length * total_area(setup, &[Region::Domain(*domain)])?;
        }
        // Resistance per volume for the current of the whole coil.
        let mut losses: Vec<(DomainId, Expr)> = Vec::new();
        for (domain, winding) in &windings {
            let loss = match &resistance {
                Some(resistance) => Some(resistance / volume),
                None => setup
                    .optional_property(*domain, "electrical_conductivity")?
                    .map(|value| square(winding) / (fill * value)),
            };
            losses.extend(loss.map(|loss| (*domain, loss)));
        }
        if losses.is_empty() && !circuit.has_rates && self.section.get("voltage").is_some() {
            let message = format!(
                "[{}]: \"resistance\" or \"electrical_conductivity\" of the material required",
                self.section.name()
            );
            return Err(ModelError::new(self.section.line, message));
        }

        let open = self.add_supply(setup, circuit)?;
        // The voltage is that of the resistance and of the changing flux. The sign makes the
        // coefficient of the unknown positive.
        let sign = if open == self.current { 1.0 } else { -1.0 };
        let changes = circuit.rates(&self.flux, 0);
        for (part, &test) in open.iter().enumerate() {
            let rest = &changes[part] - self.voltage[part].value(0);
            circuit.add(setup, test, sign * rest);
            for (domain, loss) in &losses {
                let term = sign * circuit.length * loss * self.current[part].value(0);
                let region = Region::Domain(*domain);
                setup.problem.add_term(region, test.value_slot(0), term);
            }
        }
        for (part, &flux) in self.flux.iter().enumerate() {
            circuit.add(setup, flux, flux.value(0));
            for (domain, winding) in &windings {
                let region = Region::Domain(*domain);
                let current = self.current[part].value(0);
                let density: Vec<Expr> = winding.iter().map(|w| w * &current).collect();
                add_current(&mut setup.problem, region, potential[part], &density);
                let linked = winding.iter().enumerate();
                let linked = sum(linked.map(|(i, w)| w * potential[part].value(i)));
                let term = -circuit.length * linked;
                setup.problem.add_term(region, flux.value_slot(0), term);
            }
        }
        let square = sum(self.current.iter().map(|part| part.value(0).pow(2.0)));
        Ok(losses
            .into_iter()
            .map(|(domain, loss)| (domain, loss * &square))
            .collect())
    }

    fn add_solid(
        &self,
        setup: &mut Setup<'_>,
        circuit: &Circuit,
        potential: &[Field],
    ) -> Result<Vec<(DomainId, Expr)>, ModelError> {
        let open = self.add_supply(setup, circuit)?;
        let sign = if open == self.current { 1.0 } else { -1.0 };
        for (part, &test) in open.iter().enumerate() {
            circuit.add(setup, test, sign * self.current[part].value(0));
        }
        let changes = circuit.rates(potential, 0);
        let mut heat = Vec::new();
        for domain in self.domains() {
            let region = Region::Domain(domain);
            let conductivity = setup.property(domain, "electrical_conductivity")?;
            let mut power = Expr::constant(0.0);
            for (part, &test) in open.iter().enumerate() {
                let field = self.voltage[part].value(0) / &circuit.path - &changes[part];
                let density = &conductivity * &field;
                add_current(
                    &mut setup.problem,
                    region,
                    potential[part],
                    std::slice::from_ref(&density),
                );
                let term = -sign * &density * &circuit.across;
                setup.problem.add_term(region, test.value_slot(0), term);
                power = power + density * field;
            }
            heat.push((domain, power));
        }
        Ok(heat)
    }

    /// The direction of the current, of length one.
    fn direction(&self, setup: &Setup<'_>) -> Result<Vec<Expr>, ModelError> {
        let is_solid = setup.problem.dimension() == 3;
        let entry = self.section.get("direction");
        if !is_solid {
            return match entry {
                Some(entry) => Err(entry.error("Only available in three dimensions")),
                None => Ok(vec![1.0.into()]),
            };
        }
        let direction = self
            .section
            .require("direction")?
            .formulas(&setup.names, 3)?;
        let length = magnitude(&direction);
        Ok(direction.iter().map(|value| value / &length).collect())
    }

    /// The area through which all turns pass.
    fn area(
        &self,
        setup: &Setup<'_>,
        circuit: &Circuit,
        domains: &[DomainId],
    ) -> Result<f64, ModelError> {
        if setup.problem.dimension() == 3 {
            return self.section.require("area")?.positive(&setup.given);
        }
        if let Some(entry) = self.section.get("area") {
            return Err(entry.error("Only available in three dimensions"));
        }
        let state = setup.problem.zero_state();
        let areas = domains.iter().map(|&id| {
            let region = Region::Domain(id);
            setup.problem.integrate(&state, region, &circuit.across, 4)
        });
        let area: Result<f64, _> = areas.sum();
        area.map_err(|error| ModelError::general(error.to_string()))
    }
}

/// What the equations of a coil have in common.
struct Circuit {
    names: crate::formula::Names,
    angular_frequency: Option<f64>,
    has_rates: bool,
    /// The volume over which equations of single numbers are spread.
    volume: f64,
    /// The length of the model perpendicular to a plane, for all copies in series. Around
    /// an axis and in space, it is part of the integrals.
    length: f64,
    /// The length of a turn at each place, for all copies.
    path: Expr,
    /// Turns integrals over the volume into those over the area across the current.
    across: Expr,
}

impl Circuit {
    fn new(
        setup: &Setup<'_>,
        section: &Section,
        angular_frequency: Option<f64>,
        has_rates: bool,
    ) -> Result<Self, ModelError> {
        let is_planar = setup.problem.dimension() == 2 && !setup.is_axisymmetric();
        let length = match section.get("length") {
            Some(entry) if !is_planar => {
                return Err(entry.error("Only available in a plane"));
            }
            Some(entry) => entry.positive(&setup.given)?,
            None => 1.0,
        };
        let copies = match section.get("copies") {
            Some(entry) => entry.positive(&setup.given)?,
            None => 1.0,
        };
        let length = copies * length;
        let around = || TAU * Expr::coordinate(0);
        let (path, across) = if setup.is_axisymmetric() {
            (length * around(), 1.0 / around())
        } else {
            (length.into(), 1.0.into())
        };
        let mut names = setup.given.clone();
        names.extend(setup.global_names.clone());
        Ok(Circuit {
            names,
            angular_frequency,
            has_rates: has_rates || angular_frequency.is_some(),
            volume: total_area(setup, &[Region::Volume])?,
            length,
            path,
            across,
        })
    }

    fn rates(&self, parts: &[Field], component: usize) -> Vec<Expr> {
        if self.has_rates {
            rates(parts, component, self.angular_frequency)
        } else {
            vec![0.0.into(); parts.len()]
        }
    }

    /// Adds a value that belongs to no place to the equation of an unknown.
    fn add(&self, setup: &mut Setup<'_>, unknown: Field, value: Expr) {
        let slot = unknown.value_slot(0);
        setup
            .problem
            .add_term(Region::Volume, slot, value / self.volume);
    }

    /// The parts of a given current or voltage.
    fn supply(
        &self,
        setup: &Setup<'_>,
        section: &Section,
        entry: &Entry,
    ) -> Result<Vec<Expr>, ModelError> {
        let value = entry.formula(&self.names)?;
        let phase = section.get("phase");
        if self.angular_frequency.is_none() {
            return match phase {
                Some(entry) => Err(entry.error("\"frequency\" in [magnetic] required")),
                None => Ok(vec![value]),
            };
        }
        // Unknowns such as the current of another coil have their own phase.
        let mut without = self.names.clone();
        let mut imaginary = self.names.clone();
        for name in self.names.keys() {
            if let Some(part) = self.names.get(&format!("{name}_im")) {
                without.insert(name.clone(), 0.0.into());
                imaginary.insert(name.clone(), part.clone());
            }
        }
        let given = entry.formula(&without)?;
        let phase = match phase {
            Some(entry) => entry.formula(&setup.given)? * (PI / 180.0),
            None => 0.0.into(),
        };
        Ok(vec![
            value - &given + &given * phase.cos(),
            entry.formula(&imaginary)? - &given + &given * phase.sin(),
        ])
    }
}

fn square(vector: &[Expr]) -> Expr {
    sum(vector.iter().map(|value| value * value))
}
