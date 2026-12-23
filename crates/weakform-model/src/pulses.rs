//! The section `[waves]` without a frequency: electromagnetic waves in time.

use weakform_fem::{Element, Region};
use weakform_mesh::DomainId;
use weakform_physics::{Memory, Pulse};
use weakform_symbolic::Expr;

use crate::ModelError;
use crate::document::{Entry, Section};
use crate::formula::constant;
use crate::physics::{
    Active, Initial, StudyKind, boundaries, conditions, constrain_axis, create_field, no_condition,
    read_initial, touches,
};
use crate::setup::{Setup, Target, magnitude};
use crate::waves::{Material, Shape, absorption_rates, find_layers, read_direction, read_shape};

pub(crate) struct Pulses<'a> {
    electric: Active<'a>,
    potential: Active<'a>,
    /// Domains that absorb waves and the fields for them.
    layers: Vec<(DomainId, &'a Entry)>,
    memory: Memory,
    /// Names of the axes of the magnetic field.
    magnetic_axes: Vec<&'static str>,
}

impl Pulses<'_> {
    fn pulse(&self) -> Pulse {
        Pulse {
            field: self.electric.field,
            potential: self.potential.field,
        }
    }
}

/// Creates the fields if the waves have no frequency and the study is one in time.
pub(crate) fn create_pulses<'a>(
    setup: &mut Setup<'a>,
    study: StudyKind,
) -> Result<Option<Pulses<'a>>, ModelError> {
    let Some(section) = setup.document.section("waves") else {
        return Ok(None);
    };
    if !matches!(study, StudyKind::Transient) || section.get("frequency").is_some() {
        return Ok(None);
    }
    let Shape {
        element,
        electric_axes,
        magnetic_axes,
    } = read_shape(setup, section)?;
    let count = electric_axes.len();
    let electric = create_field(setup, section, "electric_field", count, element)?;
    let potential = create_field(setup, section, "vector_potential", count, element)?;
    let field = electric.field;
    let layers = find_layers(setup, &electric.domains)?;
    let mut memory = Memory {
        magnetic: Vec::new(),
        electric: None,
    };
    if !layers.is_empty() {
        let pulse = Pulse {
            field,
            potential: potential.field,
        };
        let (magnetic, has_electric) = pulse.memory(&setup.problem);
        // The curl has one order less than the field.
        let curl = match element {
            Element::Linear | Element::Edge => Element::Constant,
            _ => Element::DiscontinuousLinear,
        };
        let domains: Vec<DomainId> = layers.iter().map(|(domain, _)| *domain).collect();
        let rows = magnetic_axes.len();
        let names = ["first_memory", "second_memory"];
        for name in names.into_iter().take(magnetic) {
            let field = setup.problem.add_field(name, rows, curl);
            memory.magnetic.push(field);
        }
        if has_electric {
            memory.electric = Some(setup.problem.add_field("third_memory", count, element));
        }
        for &field in memory.magnetic.iter().chain(&memory.electric) {
            setup.problem.restrict(field, &domains);
            if let Some(entry) = section.get("typical_size") {
                let size = entry.positive(&setup.given)?;
                setup.problem.set_typical_size(field, size);
            }
        }
    }
    if let Some(entry) = section.get("typical_size") {
        // The potential changes by the electric field along the way of the wave, and
        // waves are longer than cells.
        let mesh = setup.problem.mesh();
        let cells = mesh.cell_count();
        let volume: f64 = (0..cells).map(|cell| mesh.cell_measure(cell)).sum();
        let length = (volume / cells as f64).powf(1.0 / mesh.dimension() as f64);
        let size = entry.positive(&setup.given)? * length;
        setup.problem.set_typical_size(potential.field, size);
    }
    for (i, axis) in electric_axes.iter().enumerate() {
        let name = format!("E{axis}");
        if count > 1 {
            setup.define(&name, field.value(i))?;
        } else {
            setup.define_unknown(&name, field, i)?;
        }
    }
    let components: Vec<Expr> = (0..count).map(|i| field.value(i)).collect();
    setup.define("E", magnitude(&components))?;
    Ok(Some(Pulses {
        electric,
        potential,
        layers,
        memory,
        magnetic_axes,
    }))
}

/// Adds the waves and returns the heat they generate.
pub(crate) fn add_pulses(
    setup: &mut Setup<'_>,
    pulses: &Pulses<'_>,
    initial: &mut Vec<Initial>,
) -> Result<Vec<(DomainId, Expr)>, ModelError> {
    let section = pulses.electric.section;
    let pulse = pulses.pulse();
    let components = pulse.field.components();
    let square = weakform_symbolic::sum((0..components).map(|i| pulse.field.value(i).pow(2.0)));
    let mut materials = Vec::new();
    let (mut strengths, mut fluxes) = (Vec::new(), Vec::new());
    let (mut energies, mut heating) = (Vec::new(), Vec::new());
    for &domain in &pulses.electric.domains {
        let material = Material::read(setup, section, domain)?;
        if constant(&material.loss_tangent) != Some(0.0) {
            let message = "a \"loss_tangent\" belongs to a single frequency; describe losses in \
                           time by an \"electrical_conductivity\"";
            return Err(ModelError::new(section.line, message));
        }
        let layer = pulses.layers.iter().find(|(id, _)| *id == domain);
        if let Some((_, entry)) = layer
            && material.loses_energy()
        {
            let message = "is only possible without an \"electrical_conductivity\" in a study in \
                           time";
            return Err(entry.error(message));
        }
        materials.push((domain, material));
    }
    let rates = absorption_rates(setup, &pulses.layers, &materials);
    for (domain, material) in &materials {
        let domain = *domain;
        let Material {
            permeability,
            permittivity,
            conductivity,
            ..
        } = material;
        let problem = &mut setup.problem;
        let region = Region::Domain(domain);
        strengths.push((domain, pulse.magnetic_field(problem, permeability)));
        if let Some((_, rates)) = rates.iter().find(|(id, _)| *id == domain) {
            // The energy there has no physical meaning.
            let memory = &pulses.memory;
            pulse.add_absorption(problem, region, permeability, permittivity, rates, memory);
            continue;
        }
        pulse.add_propagation(problem, region, permeability, permittivity, conductivity);
        fluxes.push((domain, pulse.energy_flux(problem, permeability)));
        energies.push((domain, pulse.energy(problem, permeability, permittivity)));
        if material.loses_energy() {
            heating.push((domain, conductivity * &square));
        }
    }
    let strength = setup.piecewise_vector(&strengths);
    for (axis, value) in pulses.magnetic_axes.iter().zip(&strength) {
        setup.define(&format!("H{axis}"), value.clone())?;
    }
    setup.output("magnetic_field", strength);
    let flux = setup.piecewise_vector(&fluxes);
    setup.define_vector("S", &flux)?;
    setup.output("energy_flux", flux);
    let energy = setup.piecewise(&energies);
    setup.define("wave_energy", energy)?;
    let power = setup.piecewise(&heating);
    setup.define("wave_heating", power.clone())?;
    setup.output("wave_heating", vec![power]);
    if components == 1 {
        read_initial(setup, &pulses.electric, initial)?;
        if setup.problem.dimension() == 2 {
            constrain_axis(setup, &pulses.electric);
            constrain_axis(setup, &pulses.potential);
        }
    } else if let Some(entry) = section.get("initial") {
        return Err(entry.error("is only possible for a field with a single component"));
    }
    add_conditions(setup, pulses, &materials)?;
    Ok(heating)
}

fn add_conditions(
    setup: &mut Setup<'_>,
    pulses: &Pulses<'_>,
    materials: &[(DomainId, Material)],
) -> Result<(), ModelError> {
    let pulse = pulses.pulse();
    let count = pulse.field.components();
    for (section, target) in &conditions(setup, "waves")? {
        let mut any = section.get("absorbing").is_some();
        for key in ["metal", "phase"] {
            if let Some(entry) = section.get(key) {
                return Err(entry.error("is only possible for waves of a single frequency"));
            }
        }
        if let Some(entry) = section.get("conductor") {
            entry.switch()?;
            any = true;
            prescribe_field(
                setup,
                pulses,
                section,
                (entry, target),
                &vec![0.0.into(); count],
            )?;
        }
        if let Some(entry) = section.get("electric_field") {
            any = true;
            let values = entry.formulas(&setup.given, count)?;
            prescribe_field(setup, pulses, section, (entry, target), &values)?;
        }
        if let Some(entry) = section.get("current_density") {
            any = true;
            let domains = &pulses.electric.domains;
            let (regions, names) = setup.load_regions(section, target, domains)?;
            let density = entry.formulas(&names, count)?;
            for region in regions {
                pulse.add_current(&mut setup.problem, region, &density);
            }
        }
        match ["open", "impedance"].map(|key| section.get(key)) {
            [Some(_), Some(other)] => {
                return Err(other.error("open and impedance exclude each other"));
            }
            [Some(entry), None] | [None, Some(entry)] => {
                any = true;
                add_open_boundary(setup, pulses, materials, section, (entry, target))?;
            }
            [None, None] => {
                if let Some(entry) = section.get("incoming") {
                    let message = "needs a boundary that is \"open\" or has an \"impedance\"";
                    return Err(entry.error(message));
                }
            }
        }
        if !any {
            let known = "conductor, open, impedance, electric_field, current_density and absorbing";
            return Err(no_condition(section, known));
        }
    }
    Ok(())
}

/// Prescribes the tangential electric field on boundaries.
fn prescribe_field(
    setup: &mut Setup<'_>,
    pulses: &Pulses<'_>,
    section: &Section,
    (entry, target): (&Entry, &Target),
    values: &[Expr],
) -> Result<(), ModelError> {
    let field = pulses.electric.field;
    for &boundary in boundaries(entry, target)? {
        setup.sides(section.line, boundary, &pulses.electric.domains)?;
        if let [value] = values {
            setup.problem.constrain(field, 0, boundary, value.clone());
        } else {
            setup.problem.constrain_tangential(field, boundary, values);
        }
    }
    Ok(())
}

/// Adds a boundary that waves pass or enter through.
fn add_open_boundary(
    setup: &mut Setup<'_>,
    pulses: &Pulses<'_>,
    materials: &[(DomainId, Material)],
    section: &Section,
    (entry, target): (&Entry, &Target),
) -> Result<(), ModelError> {
    let pulse = pulses.pulse();
    let mut names = setup.given.clone();
    setup.define_normal(&mut names);
    let incoming = section.get("incoming");
    let count = pulse.field.components();
    let incoming = incoming.map(|entry| entry.formulas(&names, count));
    let incoming = incoming.transpose()?;
    let dimension = setup.problem.dimension();
    let direction = read_direction(section, incoming.is_some(), &names, dimension)?;
    for &id in boundaries(entry, target)? {
        setup.sides(section.line, id, &pulses.electric.domains)?;
        for (domain, material) in materials {
            if !touches(setup, id, *domain) {
                continue;
            }
            let admittance = if entry.key == "open" {
                entry.switch()?;
                material.admittance()
            } else {
                1.0 / entry.formula(&names)?
            };
            let side = Region::Side(id, *domain);
            pulse.add_admittance(&mut setup.problem, side, &admittance);
            if let Some(field) = &incoming {
                let direction = direction.as_deref();
                pulse.add_incoming(&mut setup.problem, side, &admittance, field, direction);
            }
        }
    }
    Ok(())
}
