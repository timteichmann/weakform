//! The section `[phases]`: two fluids that do not mix.

use weakform_fem::{Element, Field, Problem, Region, cell_size};
use weakform_mesh::DomainId;
use weakform_physics::{FlowMethod, GrowingFlow, PhaseField, add_source};
use weakform_symbolic::{Expr, Symbol, sum};

use crate::ModelError;
use crate::document::{Document, Section};
use crate::formula::constant;
use crate::physics::{
    Active, Initial, StudyKind, boundaries, conditions, create_field, no_condition, prescribe,
    read_element, read_flow_method,
};
use crate::setup::{Check, Setup};
use crate::species::Species;

/// Cells per thickness of the interface that are necessary for a smooth motion, by own
/// experiments.
const CELLS_PER_INTERFACE: f64 = 1.5;

pub(crate) struct Phases<'a> {
    pub active: Active<'a>,
    potential: Field,
}

pub(crate) fn create_phases<'a>(
    setup: &mut Setup<'a>,
    study: StudyKind,
) -> Result<Option<Phases<'a>>, ModelError> {
    let Some(section) = setup.document.section("phases") else {
        return Ok(None);
    };
    if !matches!(study, StudyKind::Transient) {
        let message = "[phases] requires [study] with \"end\"";
        return Err(ModelError::new(section.line, message));
    }
    // What a flow with linear elements carries along would not be more accurate, and at
    // rest, the pressure can only balance the tension if both are linear.
    let default = match setup.document.section("flow") {
        Some(flow) => read_flow_method(setup, flow)?.0,
        None => Element::Quadratic,
    };
    let element = read_element(section, default)?;
    let active = create_field(setup, section, "phase", 1, element)?;
    let potential = create_field(setup, section, "phase_potential", 1, element)?.field;
    setup.define_unknown("phase", active.field, 0)?;
    setup.phase = Some(active.field);
    Ok(Some(Phases { active, potential }))
}

pub(crate) fn add_phases(
    setup: &mut Setup<'_>,
    phases: &Phases<'_>,
    others: &Partners<'_>,
    initial: &mut Vec<Initial>,
) -> Result<(), ModelError> {
    let active = &phases.active;
    let section = active.section;
    let flow = others.flow.map(|(velocity, _)| velocity);
    let evaporation = Evaporation::read(setup, section, others)?;
    let mut evaporated = Vec::new();
    let tension = section.require("surface_tension")?;
    let thickness = section.require("thickness")?.formula(&setup.given)?;
    let speed = section.require("speed")?.formula(&setup.given)?;
    // Slow currents due to the size of the cells must not determine the time steps.
    if let Some(flow) = flow
        && let Ok(speed) = section.require("speed")?.positive(&setup.given)
    {
        setup.problem.set_typical_size(flow.field, 0.01 * speed);
    }
    let surface_tension = tension.formula(&setup.names)?;
    let phase = PhaseField {
        fraction: active.field,
        potential: phases.potential,
        // A potential as large as that of the interface moves it at the given speed. This
        // is an own estimate.
        mobility: speed * thickness.pow(2.0) / (10.0 * &surface_tension),
        surface_tension,
        thickness: thickness.clone(),
    };
    let source = section.get("source");
    let source = source
        .map(|entry| entry.formula(&setup.names))
        .transpose()?;
    for &domain in &active.domains {
        let region = Region::Domain(domain);
        let velocity = flow.map(|flow| flow.field);
        let mut linear = setup.linear_flows.iter();
        let linear =
            linear.find(|(place, flow)| *place == domain && Some(flow.velocity()) == velocity);
        let volumes = setup
            .volume_flows
            .iter()
            .find(|(place, _)| *place == domain);
        let (method, stores) = match (volumes, linear) {
            (Some((_, flow)), _) => (FlowMethod::Volumes(flow), flow.stores()),
            (None, Some((_, flow))) => (FlowMethod::Linear(flow), region),
            (None, None) => (FlowMethod::Quadratic, region),
        };
        phase.add_separation(&mut setup.problem, region, stores);
        if let Some(source) = &source {
            add_source(&mut setup.problem, stores, active.field, source);
        }
        if let Some(flow) = flow.filter(|flow| flow.domains.contains(&domain))
            && !phase.add_flow(&mut setup.problem, region, flow.field, method)
        {
            return Err(tension.error("Derivatives not allowed"));
        }
        if let Some(evaporation) = &evaporation {
            let interface = phase.interface(&setup.problem);
            let rate = evaporation.rate(setup, domain, &thickness)?;
            let flow = others
                .flow
                .filter(|(flow, _)| flow.domains.contains(&domain));
            let flow = match flow {
                Some((flow, pressure)) => Some(GrowingFlow {
                    velocity: flow.field,
                    pressure,
                    viscosity: setup.property(domain, "viscosity")?,
                    method,
                }),
                None => None,
            };
            let densities = evaporation.densities(setup, &phase, domain, others)?;
            evaporation.add(
                &mut setup.problem,
                &phase,
                (domain, flow),
                (&rate, &densities),
                others,
            );
            evaporated.push((domain, rate * interface));
        }
        let slopes = (0..setup.problem.dimension()).map(|axis| active.field.derivative(0, axis));
        let steepness = sum(slopes.map(|slope| slope.pow(2.0))).sqrt();
        let name = &setup.problem.mesh().domain_names()[domain.0];
        setup.checks.push(Check {
            message: format!(
                "Mesh in \"{name}\" too coarse for the phase interface; reduce \"size\" or increase \"thickness\" in [phases]"
            ),
            region: Region::Domain(domain),
            value: steepness * cell_size(),
            limit: 1.1 / CELLS_PER_INTERFACE,
            is_for_volumes: false,
        });
    }
    if !evaporated.is_empty() {
        let value = setup.piecewise(&evaporated);
        setup.define("evaporation", value.clone())?;
        setup.output("evaporation", vec![value]);
    }
    let start = match (section.get("distance"), section.get("initial")) {
        (Some(entry), Some(_)) => {
            return Err(entry.error("Not compatible with \"initial\""));
        }
        (Some(entry), None) => PhaseField::profile(&entry.formula(&setup.given)?, &thickness),
        (None, Some(entry)) => entry.formula(&setup.given)?,
        (None, None) => {
            let message = "[phases]: \"distance\" or \"initial\" required";
            return Err(ModelError::new(section.line, message));
        }
    };
    initial.push((active.field, 0, start));

    for (section, target) in conditions(setup, "phases")? {
        let mut any = false;
        if let Some(entry) = section.get("contact_angle") {
            any = true;
            let targets = boundaries(entry, &target)?;
            let angle: Expr = entry.formula(&setup.given)? * (std::f64::consts::PI / 180.0);
            for &boundary in targets {
                for region in setup.sides(section.line, boundary, &active.domains)? {
                    phase.add_wall(&mut setup.problem, region, &angle);
                }
            }
        }
        if let Some(entry) = section.get("phase") {
            any = true;
            let targets = boundaries(entry, &target)?;
            let value = entry.formula(&setup.given)?;
            prescribe(setup, active, section, targets, &[Some(value)])?;
        }
        if !any {
            return Err(no_condition(section, "contact_angle and phase"));
        }
    }
    Ok(())
}

/// The entries that let a liquid evaporate.
const LAWS: [&str; 3] = ["evaporation", "boiling_temperature", "saturation"];

pub(crate) fn evaporates(document: &Document) -> bool {
    let section = document.section("phases");
    section.is_some_and(|section| LAWS.iter().any(|key| section.get(key).is_some()))
}

/// What takes part when a liquid evaporates.
pub(crate) struct Partners<'a> {
    /// The velocity and the pressure.
    pub flow: Option<(&'a Active<'a>, Field)>,
    pub heat: Option<&'a Active<'a>>,
    pub species: Option<&'a Species<'a>>,
}

/// The change of a liquid into its vapor and back.
struct Evaporation {
    law: Law,
    /// Heat per mass.
    heat: Option<Expr>,
    vapor: Option<Vapor>,
    /// The boiling temperature or another one at which the densities are compared.
    reference: Expr,
}

/// The substance that a liquid turns into.
struct Vapor {
    concentration: Field,
    index: usize,
    /// The number of all substances.
    count: usize,
    molar_mass: f64,
}

enum Law {
    /// Mass per area and time.
    Given(Expr),
    /// The liquid boils at this temperature.
    Boiling(Expr),
    /// The vapor has this concentration at the liquid.
    Saturated(Expr),
}

/// Heat or vapor reaches the interface as if it had this conductivity or diffusivity over its
/// thickness. By an own integration across the interface, the place of the change is then in
/// its middle, if both phases conduct equally well.
const TRANSFER: f64 = 6.0;

impl Evaporation {
    fn read(
        setup: &Setup<'_>,
        section: &Section,
        others: &Partners<'_>,
    ) -> Result<Option<Self>, ModelError> {
        let mut entries = LAWS.iter().filter_map(|key| section.get(key));
        let Some(entry) = entries.next() else {
            for key in ["evaporation_heat", "vapor"] {
                if let Some(entry) = section.get(key) {
                    let message =
                        "Requires \"boiling_temperature\", \"saturation\" or \"evaporation\"";
                    return Err(entry.error(message));
                }
            }
            return Ok(None);
        };
        if let Some(other) = entries.next() {
            return Err(other.error(format!("Not compatible with \"{}\"", entry.key)));
        }
        let vapor = match (section.get("vapor"), others.species) {
            (None, _) => None,
            (Some(entry), None) => return Err(entry.error("[species] required")),
            (Some(entry), Some(species)) => {
                let index = species.names.iter().position(|name| *name == entry.value);
                let index = index.ok_or_else(|| {
                    let known = species.names.join(", ");
                    entry.error(format!("Unknown substance; available: {known}"))
                })?;
                let mass = section.require("molar_mass")?.positive(&setup.given)?;
                Some(Vapor {
                    concentration: species.parts[index].field,
                    index,
                    count: species.parts.len(),
                    molar_mass: mass,
                })
            }
        };
        let value = entry.formula(&setup.names)?;
        let law = match entry.key.as_str() {
            "evaporation" => Law::Given(value.clone()),
            "boiling_temperature" if others.heat.is_none() => {
                return Err(entry.error("[heat] required"));
            }
            "boiling_temperature" => Law::Boiling(value.clone()),
            _ if vapor.is_none() => {
                return Err(entry.error("Requires \"vapor\""));
            }
            _ => Law::Saturated(value.clone()),
        };
        let heat = match (section.get("evaporation_heat"), others.heat) {
            (Some(entry), None) => return Err(entry.error("[heat] required")),
            (Some(entry), Some(_)) => Some(entry.formula(&setup.names)?),
            (None, Some(_)) => return Err(entry.error("Requires \"evaporation_heat\"")),
            (None, None) => None,
        };
        let reference = match law {
            Law::Boiling(_) => value,
            _ => 300.0.into(),
        };
        Ok(Some(Evaporation {
            law,
            heat,
            vapor,
            reference,
        }))
    }

    /// The mass that evaporates per area of the interface and time.
    fn rate(
        &self,
        setup: &Setup<'_>,
        domain: DomainId,
        thickness: &Expr,
    ) -> Result<Expr, ModelError> {
        Ok(match &self.law {
            Law::Given(rate) => rate.clone(),
            Law::Boiling(boiling) => {
                let conductivity = setup.property(domain, "conductivity")?;
                let heat = self.heat.as_ref().expect("there is a temperature");
                let excess = &setup.names["T"] - boiling;
                TRANSFER * conductivity / (thickness * heat) * excess
            }
            Law::Saturated(saturation) => {
                let vapor = self.vapor.as_ref().expect("checked before");
                let all = setup.list_property(domain, "diffusivity", vapor.count)?;
                let missing = saturation - vapor.concentration.value(0);
                TRANSFER * &all[vapor.index] / thickness * vapor.molar_mass * missing
            }
        })
    }

    /// The densities of both phases.
    fn densities(
        &self,
        setup: &Setup<'_>,
        phase: &PhaseField,
        domain: DomainId,
        others: &Partners<'_>,
    ) -> Result<Densities, ModelError> {
        let density = setup.property(domain, "density")?;
        let fraction = Symbol::Field(phase.fraction.value_slot(0));
        let values = [1.0, 0.0].map(|value: f64| {
            density.substitute(&|symbol| (symbol == fraction).then(|| value.into()))
        });
        // The vapor is the lighter one, for which the temperature matters little.
        let temperature = others
            .heat
            .map(|heat| Symbol::Field(heat.field.value_slot(0)));
        let typical = values.each_ref().map(|density| {
            let known = density.substitute(&|symbol| match symbol {
                _ if Some(symbol) == temperature => Some(self.reference.clone()),
                Symbol::Field(_) | Symbol::Coordinate(_) | Symbol::Time => Some(0.0.into()),
                _ => None,
            });
            constant(&known)
        });
        match typical {
            [Some(first), Some(second)] if first != second => Ok(Densities {
                values,
                vapor_is_first: first < second,
            }),
            _ => Err(ModelError::general(
                "\"density\" must differ between both phases for evaporation",
            )),
        }
    }

    /// Adds the change of a liquid into vapor in a domain, with the mass per area and time.
    fn add(
        &self,
        problem: &mut Problem,
        phase: &PhaseField,
        (domain, flow): (DomainId, Option<GrowingFlow<'_>>),
        (rate, densities): (&Expr, &Densities),
        others: &Partners<'_>,
    ) {
        let region = Region::Domain(domain);
        let gain = if densities.vapor_is_first {
            rate.clone()
        } else {
            -rate
        };
        let densities = &densities.values;
        let is_moving = flow.is_some();
        phase.add_exchange(problem, region, &gain, densities, flow);
        let interface = phase.interface(problem);
        let (rate, gain) = (rate * &interface, gain * interface);
        if let Some(heat) = others.heat.filter(|heat| heat.domains.contains(&domain))
            && let Some(per_mass) = &self.heat
        {
            add_source(problem, region, heat.field, &-(&rate * per_mass));
        }
        if let Some(vapor) = &self.vapor {
            let mut supply = &rate / vapor.molar_mass;
            if is_moving {
                // The flow carries concentrations as if it did not grow.
                let growth = &gain / &densities[0] - &gain / &densities[1];
                supply = supply - vapor.concentration.value(0) * growth;
            }
            add_source(problem, region, vapor.concentration, &supply);
        }
    }
}

/// The densities of the first and the second phase.
struct Densities {
    values: [Expr; 2],
    vapor_is_first: bool,
}
