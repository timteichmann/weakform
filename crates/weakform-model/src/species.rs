//! The section `[species]`: dissolved substances that spread and react.

use weakform_fem::{Element, Field, Region};
use weakform_mesh::DomainId;
use weakform_physics::*;
use weakform_symbolic::Expr;

use crate::ModelError;
use crate::contact::add_barrier;
use crate::document::{Entry, Section};
use crate::formula::split_list;
use crate::gas_mesh::AVERAGES;
use crate::physics::{
    Active, Fluids, Initial, add_transport, boundaries, conditions, create_field, no_condition,
    prescribe, read_element, read_flow_method,
};
use crate::setup::{Setup, Target, components, is_name};

/// Turbulence spreads substances a little faster than momentum.
pub(crate) const TURBULENT_SCHMIDT_NUMBER: f64 = 0.7;

pub(crate) struct Species<'a> {
    pub section: &'a Section,
    pub domains: Vec<DomainId>,
    pub names: Vec<String>,
    /// The concentration of each substance.
    pub parts: Vec<Active<'a>>,
    /// The domains with the cells in which they are, which are others than those known to users
    /// if a gas with a mesh of its own carries them.
    pub cells: Vec<DomainId>,
    /// What other physics know of them in this case.
    pub seen: Vec<Field>,
}

/// An electric field that moves ions.
pub(crate) struct Drift {
    pub domains: Vec<DomainId>,
    pub field: Vec<Expr>,
}

/// The field of a gas is given if this carries the substances.
pub(crate) fn create_species<'a>(
    setup: &mut Setup<'a>,
    gas: Option<Field>,
) -> Result<Option<Species<'a>>, ModelError> {
    let Some(section) = setup.document.section("species") else {
        return Ok(None);
    };
    let element = match gas {
        Some(gas) => setup.problem.element(gas),
        None => {
            let element = match setup.document.section("flow") {
                Some(flow) => read_flow_method(setup, flow)?.0,
                None => Element::Quadratic,
            };
            read_element(section, element)?
        }
    };
    let entry = section.require("names")?;
    let names: Vec<String> = split_list(&entry.value)
        .into_iter()
        .map(str::to_owned)
        .collect();
    let domains = setup.active_domains(section)?;
    let has_own_mesh = gas.is_some() && setup.gas_mesh.exists();
    let cells = match has_own_mesh {
        true => setup.gas_mesh.copies(&domains),
        false => domains.clone(),
    };
    let (mut parts, mut seen) = (Vec::new(), Vec::new());
    for name in &names {
        if !is_name(name) {
            return Err(entry.error(format!("Invalid species name: \"{name}\"")));
        }
        let part = create_field(setup, section, name, 1, element)?;
        if has_own_mesh {
            setup.problem.restrict(part.field, &cells);
            let average = setup
                .problem
                .add_field(&format!("{name}_average"), 1, AVERAGES);
            setup.problem.restrict(average, &domains);
            let value = setup.either(&cells, &part.field.value(0), &average.value(0));
            setup.define(name, value)?;
            setup.unknowns.push((name.clone(), part.field, 0));
            seen.push(average);
        } else {
            setup.define_unknown(name, part.field, 0)?;
        }
        parts.push(part);
    }
    Ok(Some(Species {
        section,
        domains,
        names,
        parts,
        cells,
        seen,
    }))
}

impl Species<'_> {
    /// Reads one formula per substance, or one that applies to all of them.
    pub fn values(&self, setup: &Setup<'_>, entry: &Entry) -> Result<Vec<Expr>, ModelError> {
        let count = self.parts.len();
        if split_list(&entry.value).len() == 1 {
            return Ok(vec![entry.formula(&setup.names)?; count]);
        }
        entry.formulas(&setup.names, count)
    }

    /// Reads the initial values, and adds sources in all domains.
    pub fn start(
        &self,
        setup: &mut Setup<'_>,
        initial: &mut Vec<Initial>,
    ) -> Result<(), ModelError> {
        if let Some(entry) = self.section.get("initial") {
            let values = entry.formulas(&setup.given, self.parts.len())?;
            for (part, value) in self.parts.iter().zip(&values) {
                initial.push((part.field, 0, value.clone()));
            }
            for (&seen, value) in self.seen.iter().zip(values) {
                initial.push((seen, 0, value));
            }
        }
        if let Some(entry) = self.section.get("source") {
            let supplies = self.values(setup, entry)?;
            for (part, supply) in self.parts.iter().zip(supplies) {
                for &domain in &self.cells {
                    let region = Region::Domain(domain);
                    add_source(&mut setup.problem, region, part.field, &supply);
                }
            }
        }
        Ok(())
    }

    /// The parts of the mesh of the gas that belong to a target.
    fn own_regions(&self, setup: &Setup<'_>, target: &Target) -> Vec<Region> {
        let meshes = &setup.gas_mesh;
        let mesh = setup.problem.mesh();
        match target {
            Target::Domains(domains) => {
                let copies = meshes.copies(domains).into_iter();
                copies.map(Region::Domain).collect()
            }
            Target::Boundaries(boundaries) => {
                let mut regions = Vec::new();
                for &boundary in boundaries {
                    let own = meshes.own_boundary(boundary);
                    let facets = mesh.boundary_facets().iter();
                    for facet in facets.filter(|facet| facet.boundary == own) {
                        let region = Region::Side(own, mesh.cell_domain(facet.cell));
                        if !regions.contains(&region) {
                            regions.push(region);
                        }
                    }
                }
                regions
            }
        }
    }

    /// Adds what a section below `[species]` supplies, and returns whether it does so.
    pub fn supply(
        &self,
        setup: &mut Setup<'_>,
        section: &Section,
        target: &Target,
    ) -> Result<bool, ModelError> {
        let mut any = false;
        for (key, is_boundary) in [("inflow", true), ("source", false)] {
            let Some(entry) = section.get(key) else {
                continue;
            };
            any = true;
            if is_boundary != matches!(target, Target::Boundaries(_)) {
                let place = if is_boundary { "boundary" } else { "domain" };
                return Err(entry.error(format!("Only available for a {place}")));
            }
            let (mut regions, names) = setup.load_regions(section, target, &self.domains)?;
            if !self.seen.is_empty() {
                regions = self.own_regions(setup, target);
            }
            let supplies = entry.formulas(&names, self.parts.len())?;
            for (part, supply) in self.parts.iter().zip(supplies) {
                for &region in &regions {
                    add_source(&mut setup.problem, region, part.field, &supply);
                }
            }
        }
        Ok(any)
    }
}

pub(crate) fn add_species(
    setup: &mut Setup<'_>,
    species: &Species<'_>,
    fluids: &Fluids,
    drift: Option<&Drift>,
    temperature: Option<&Active<'_>>,
    has_rates: bool,
    initial: &mut Vec<Initial>,
) -> Result<(), ModelError> {
    let count = species.parts.len();
    let charges = match species.section.get("charges") {
        None => None,
        Some(entry) if drift.is_none() => {
            return Err(entry.error("[electric] required"));
        }
        Some(entry) => Some(entry.formulas(&setup.given, count)?),
    };
    let mut fluxes: Vec<Vec<(DomainId, Vec<Expr>)>> = vec![Vec::new(); count];
    for &domain in &species.domains {
        let region = Region::Domain(domain);
        let stream = fluids.stream(domain);
        let diffusivities = setup.list_property(domain, "diffusivity", count)?;
        // Only the pores of a material hold the fluid with the substances.
        let porosity = match stream {
            Some(stream) if stream.is_seeping => setup.property(domain, "porosity")?,
            _ => 1.0.into(),
        };
        let drift = drift.filter(|drift| drift.domains.contains(&domain));
        for (index, part) in species.parts.iter().enumerate() {
            let concentration = part.field;
            let mut diffusivity = &porosity * &diffusivities[index];
            let mut flux = diffusive_flux(&setup.problem, concentration, &diffusivity);
            if let (Some(charges), Some(drift)) = (&charges, drift) {
                let temperature = match temperature.filter(|t| t.domains.contains(&domain)) {
                    Some(temperature) => temperature.field.value(0),
                    None => {
                        let entry = species.section.require("temperature")?;
                        entry.formula(&setup.names)?
                    }
                };
                let field = &drift.field;
                let charge = &charges[index];
                let migration =
                    migration_flux(concentration, &diffusivity, charge, &temperature, field);
                flux = flux.iter().zip(&migration).map(|(a, b)| a + b).collect();
            }
            if let Some(viscosity) = fluids.eddy_viscosity(domain) {
                let spreading = viscosity / TURBULENT_SCHMIDT_NUMBER;
                let mixing = diffusive_flux(&setup.problem, concentration, &spreading);
                flux = flux.iter().zip(&mixing).map(|(a, b)| a + b).collect();
                diffusivity = diffusivity + spreading;
            }
            let inward: Vec<Expr> = flux.iter().map(|f| -f).collect();
            add_flux(&mut setup.problem, region, concentration, 0, &inward);
            fluxes[index].push((domain, flux));
            if has_rates || stream.is_some() {
                // Without a study in time, this helps to find the stationary flow.
                add_storage(&mut setup.problem, region, concentration, &porosity);
            }
            if let Some(stream) = stream {
                add_transport(setup, part, stream, &1.0.into(), &diffusivity)?;
                if !stream.is_seeping {
                    setup.substances.push((concentration, domain));
                }
            }
        }
    }
    for (index, name) in species.names.iter().enumerate() {
        let flux = setup.piecewise_vector(&fluxes[index]);
        setup.define_vector(&format!("j_{name}_"), &flux)?;
        setup.output(&format!("flux_{name}"), flux);
    }
    species.start(setup, initial)?;
    for (section, target) in conditions(setup, "species")? {
        let mut any = false;
        if let Some(entry) = section.get("concentration") {
            any = true;
            let values = components(entry, &setup.given, count)?;
            let targets = boundaries(entry, &target)?;
            for (part, value) in species.parts.iter().zip(values) {
                prescribe(setup, part, section, targets, &[value])?;
            }
        }
        if let Some(entry) = section.get("membrane") {
            any = true;
            let (_, names) = setup.load_regions(section, &target, &species.domains)?;
            let permeances = entry.formulas(&names, count)?;
            for (part, permeance) in species.parts.iter().zip(permeances) {
                let quantity = (part.field, &species.domains[..]);
                add_barrier(setup, entry, &target, quantity, &permeance)?;
            }
        }
        any |= species.supply(setup, section, &target)?;
        if !any {
            return Err(no_condition(
                section,
                "concentration, inflow, source and membrane",
            ));
        }
    }
    Ok(())
}
