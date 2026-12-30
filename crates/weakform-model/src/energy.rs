//! Materials with an `energy`, from which their equations follow.
//!
//! It adds to the energies of a linear elastic, a magnetic and a dielectric material with the
//! properties of the domain. Stress, magnetic field, electric displacement, forces of the field and the heat of all changes are
//! derivatives of the sum, so that no coupling between them can be left out.

use weakform_fem::{Coordinates, Field, Region};
use weakform_mesh::DomainId;
use weakform_physics::{
    FreeEnergy, LinearLaw, Tensor, VACUUM_PERMEABILITY, VACUUM_PERMITTIVITY, elastic_energy,
    electric_field, flux_density, magnetic_energy, missing_strain, small_strain, symbols,
    thermal_strain, total_rate,
};
use weakform_symbolic::{Expr, Part, Symbol, sum};

use crate::ModelError;
use crate::document::Entry;
use crate::physics::{Active, StudyKind, directional_material, is_directional, remanence};
use crate::setup::Setup;

/// The physics whose equations can follow from an energy or a dissipation.
pub(crate) struct Partners<'p, 'a> {
    pub solid: Option<&'p Active<'a>>,
    pub heat: Option<&'p Active<'a>>,
    pub magnetic: Option<&'p Active<'a>>,
    /// Electric fields without currents.
    pub electrostatic: Option<&'p Active<'a>>,
    /// Electric fields that drive currents.
    pub currents: Option<&'p Active<'a>>,
    pub states: Vec<&'p Active<'a>>,
    /// Physics that let the material flow or push from inside.
    pub fluids: Vec<&'p Active<'a>>,
}

impl Partners<'_, '_> {
    /// Those that are active in a domain. Materials must not flow.
    pub fn inside(&self, domain: DomainId, entry: &Entry) -> Result<Self, ModelError> {
        let is_active = |active: &&Active<'_>| active.domains.contains(&domain);
        if let Some(fluid) = self.fluids.iter().find(|active| is_active(active)) {
            let message = format!("Not compatible with [{}]", fluid.section.name());
            return Err(entry.error(message));
        }
        Ok(Partners {
            solid: self.solid.filter(is_active),
            heat: self.heat.filter(is_active),
            magnetic: self.magnetic.filter(is_active),
            electrostatic: self.electrostatic.filter(is_active),
            currents: self.currents.filter(is_active),
            states: self.states.iter().copied().filter(is_active).collect(),
            fluids: Vec::new(),
        })
    }
}

/// The material of a domain with an energy.
#[derive(Clone)]
pub(crate) struct Material {
    pub domain: DomainId,
    pub energy: FreeEnergy,
    /// The entropy per volume, without that of the heat capacity, if it is an unknown.
    entropy: Option<Field>,
    /// What the material remembers.
    states: Vec<Field>,
}

/// Ways to deform that have a law of their own.
const OTHER_LAWS: [&str; 5] = [
    "large_deformation",
    "plasticity",
    "creep",
    "relaxation",
    "plastic_heating",
];

/// Properties that belong to other laws of solids.
const OTHER_PROPERTIES: [&str; 3] = ["mooney_rivlin", "yeoh", "bulk_modulus"];

/// Reads the energies of all materials.
pub(crate) fn create_energies(
    setup: &mut Setup<'_>,
    partners: &Partners<'_, '_>,
    study: StudyKind,
) -> Result<(), ModelError> {
    let mut found = Vec::new();
    for domain in setup.all_domains() {
        if let Some(entry) = setup.property_entry(domain, "energy")? {
            found.push((domain, entry));
        }
    }
    let Some(&(_, first)) = found.first() else {
        return Ok(());
    };
    if !matches!(study, StudyKind::Stationary | StudyKind::Transient) {
        return Err(first.error("Stationary or time-dependent study required"));
    }
    for section in ["moving_mesh", "plate", "beam", "shell"] {
        if setup.document.section(section).is_some() {
            return Err(first.error(format!("Not compatible with [{section}]")));
        }
    }
    let mut outputs = Vec::new();
    for (domain, entry) in found {
        let inside = partners.inside(domain, entry)?;
        let material = read_energy(setup, &inside, (domain, entry))?;
        outputs.push((domain, material.energy.density()));
        setup.energies.push(material);
    }
    if let Some(heat) = partners
        .heat
        .filter(|_| matches!(study, StudyKind::Transient))
    {
        store_entropies(setup, heat);
    }
    let density = setup.piecewise(&outputs);
    setup.define("free_energy", density.clone())?;
    setup.output("free_energy", vec![density]);
    Ok(())
}

/// Adds an unknown for the entropy of materials where it is no linear function of the others.
fn store_entropies(setup: &mut Setup<'_>, heat: &Active<'_>) {
    let is_stored = |material: &Material| {
        let is_heated = heat.domains.contains(&material.domain);
        is_heated && !is_linear(&material.energy.entropy(heat.field))
    };
    let stored: Vec<bool> = setup.energies.iter().map(is_stored).collect();
    let materials = setup.energies.iter().zip(&stored);
    let domains = materials.filter(|(_, is_stored)| **is_stored);
    let domains: Vec<DomainId> = domains.map(|(material, _)| material.domain).collect();
    if domains.is_empty() {
        return;
    }
    let element = setup.problem.sample_element();
    let field = setup.problem.add_field("entropy", 1, element);
    if !setup.is_everywhere(&domains) {
        setup.problem.restrict(field, &domains);
    }
    setup.owners.add(field, "heat");
    setup.following.push(field);
    for (material, is_stored) in setup.energies.iter_mut().zip(stored) {
        material.entropy = is_stored.then_some(field);
    }
}

/// Whether the derivatives by all unknowns are the same for all their values.
fn is_linear(value: &Expr) -> bool {
    !is_curved(value, |symbol| matches!(symbol, Symbol::Field(_)))
}

/// The strains along axes that the model leaves out.
///
/// They are zero, or such that there is no stress along them in thin bodies. They then follow
/// from the others if the energy is quadratic, and are unknowns otherwise.
fn missing_strains(
    setup: &mut Setup<'_>,
    solid: Option<&Active<'_>>,
    domain: DomainId,
    value: &Expr,
) -> [Expr; 3] {
    let dimension = setup.problem.dimension();
    let zero = std::array::from_fn(|_| Expr::constant(0.0));
    let is_flat = setup.problem.coordinates() == Coordinates::Cartesian && dimension < 3;
    let thin = solid.filter(|_| is_flat).and_then(|solid| {
        let entry = solid.section.peek("out_of_plane")?;
        (entry.value == "stress").then_some(solid)
    });
    if thin.is_none() {
        return zero;
    }
    let at_zero = |value: &Expr| {
        value.substitute(&|symbol| {
            let mut axes = dimension..3;
            axes.any(|axis| symbol == strain_symbol(axis))
                .then(|| 0.0.into())
        })
    };
    let by = |value: &Expr, axis| value.derivative(strain_symbol(axis));
    let slopes: Vec<Expr> = (dimension..3).map(|axis| by(value, axis)).collect();
    let second = |i: usize, j: usize| by(&slopes[i], dimension + j);
    let count = slopes.len();
    let is_quadratic = (0..count).all(|i| {
        (0..count).all(|j| {
            let known = symbols(&second(i, j));
            (dimension..3).all(|axis| !known.contains(&strain_symbol(axis)))
        })
    });
    let solved: Vec<Expr> = if is_quadratic {
        let load: Vec<Expr> = slopes.iter().map(|slope| -at_zero(slope)).collect();
        match count {
            1 => vec![&load[0] / second(0, 0)],
            _ => {
                let determinant = second(0, 0) * second(1, 1) - second(0, 1) * second(1, 0);
                let first = &load[0] * second(1, 1) - &load[1] * second(0, 1);
                let other = &load[1] * second(0, 0) - &load[0] * second(1, 0);
                vec![first / &determinant, other / determinant]
            }
        }
    } else {
        let element = setup.problem.sample_element();
        let name = format!("out_of_plane_strain_{}", domain.0);
        let field = setup.problem.add_field(&name, count, element);
        if !setup.is_everywhere(&[domain]) {
            setup.problem.restrict(field, &[domain]);
        }
        setup.problem.set_reference(field, 1.0);
        setup.owners.add(field, "solid");
        for (component, slope) in slopes.iter().enumerate() {
            let slope = slope.substitute(&|symbol| {
                let axis = (dimension..3).find(|&axis| symbol == strain_symbol(axis))?;
                Some(field.value(axis - dimension))
            });
            let region = Region::Domain(domain);
            let test = field.value_slot(component);
            setup.problem.add_term(region, test, slope);
        }
        (0..count).map(|component| field.value(component)).collect()
    };
    std::array::from_fn(|axis| match axis.checked_sub(dimension) {
        Some(index) => solved[index].clone(),
        None => 0.0.into(),
    })
}

fn strain_symbol(axis: usize) -> Symbol {
    symbols(&missing_strain(axis))[0]
}

fn read_energy(
    setup: &mut Setup<'_>,
    partners: &Partners<'_, '_>,
    (domain, entry): (DomainId, &Entry),
) -> Result<Material, ModelError> {
    let Partners {
        solid,
        heat,
        magnetic,
        electrostatic,
        ..
    } = *partners;
    // Directions that the model leaves out have a strain as well, which has a stress.
    let mut names = setup.names.clone();
    let dimension = setup.problem.dimension();
    if solid.is_some() && setup.problem.coordinates() == Coordinates::Cartesian {
        for (axis, name) in ["exx", "eyy", "ezz"].iter().enumerate().skip(dimension) {
            let own = names.entry((*name).to_owned());
            own.or_insert_with(|| missing_strain(axis));
        }
    }
    let own = entry.formula(&names)?;
    let states: Vec<Field> = partners.states.iter().map(|state| state.field).collect();
    check_variables(setup, partners, (entry, &own), &states)?;

    let mut value = own.clone();
    if let Some(solid) = solid {
        for key in OTHER_LAWS {
            if let Some(entry) = solid.section.peek(key) {
                return Err(entry.error("Not compatible with \"energy\" of a material"));
            }
        }
        for name in OTHER_PROPERTIES {
            if let Some(entry) = setup.property_entry(domain, name)? {
                return Err(entry.error("Not compatible with \"energy\""));
            }
        }
        // An energy with squares of the strain can describe a material on its own.
        let is_complete = is_curved(&own, |symbol| depends(symbol, solid.field));
        if !is_complete || setup.has_property(domain, "youngs_modulus")? {
            let mut strain = small_strain(&setup.problem, solid.field);
            if setup.problem.coordinates() == Coordinates::Cartesian {
                for (axis, row) in strain.iter_mut().enumerate().skip(dimension) {
                    row[axis] = missing_strain(axis);
                }
            }
            value = value
                + if is_directional(setup, domain)? {
                    directional_energy(setup, partners, (domain, solid), &strain)?
                } else {
                    let stiffness = independent(setup, domain, "youngs_modulus", solid)?;
                    let contraction = independent(setup, domain, "poisson_ratio", solid)?;
                    let mut free = Expr::constant(0.0);
                    if let Some(heat) = heat
                        && setup.has_property(domain, "expansion")?
                    {
                        let expansion = independent(setup, domain, "expansion", solid)?;
                        let reference = solid.section.reference_temperature(&setup.given)?;
                        free = thermal_strain(&expansion, &heat.field.value(0), &reference);
                    }
                    elastic_energy((&stiffness, &contraction), &strain, &free)
                };
        }
    }
    if let Some(magnetic) = magnetic {
        if let Some(entry) = magnetic.section.peek("frequency") {
            return Err(entry.error("Not compatible with \"energy\" of a material"));
        }
        let relative = match setup.has_property(domain, "relative_permeability")? {
            true => independent(setup, domain, "relative_permeability", magnetic)?,
            false => 1.0.into(),
        };
        let flux = flux_density(&setup.problem, magnetic.field);
        let remanence = remanence(setup, domain, flux.len())?;
        let permeability = VACUUM_PERMEABILITY * relative;
        value = value + magnetic_energy(&permeability, &flux, remanence.as_deref());
    }
    if let Some(electric) = electrostatic {
        let field = electric_field(&setup.problem, electric.field);
        let mut flux = field.clone();
        if setup.has_property(domain, "relative_permittivity")? {
            flux = setup.directional_product(domain, "relative_permittivity", &field)?;
            if !flux.iter().all(|flux| is_linear_in(flux, electric.field)) {
                return Err(nonlinear(setup, domain, "relative_permittivity")?);
            }
        }
        let product = sum(field.iter().zip(&flux).map(|(e, d)| e * d));
        value = value - 0.5 * VACUUM_PERMITTIVITY * product;
    }
    let missing = missing_strains(setup, solid, domain, &value);
    Ok(Material {
        domain,
        energy: FreeEnergy { value, missing },
        entropy: None,
        states,
    })
}

/// The elastic energy of a material whose properties depend on the direction, or which is
/// piezoelectric.
fn directional_energy(
    setup: &Setup<'_>,
    partners: &Partners<'_, '_>,
    (domain, solid): (DomainId, &Active<'_>),
    strain: &Tensor,
) -> Result<Expr, ModelError> {
    let others = (partners.heat, partners.electrostatic);
    let (material, _) = directional_material(setup, solid, domain, others)?;
    let stress = material.stress_for(&setup.problem, strain);
    if !stress
        .iter()
        .flatten()
        .all(|value| is_linear_in(value, solid.field))
    {
        return Err(nonlinear(setup, domain, "youngs_modulus")?);
    }
    if let Some(electric) = partners.electrostatic {
        let mut strains = material.free_strain.iter().flatten();
        if !strains.all(|value| is_linear_in(value, electric.field)) {
            return Err(nonlinear(setup, domain, "piezoelectric")?);
        }
    }
    let parts = stress.iter().flatten();
    let strains = strain.iter().flatten();
    let strains = strains.zip(material.free_strain.iter().flatten());
    let products = parts.zip(strains).map(|(s, (e, free))| s * (e - free));
    Ok(0.5 * sum(products))
}

/// Everything else would have a counterpart of its own that the equations then lack.
fn check_variables(
    setup: &Setup<'_>,
    partners: &Partners<'_, '_>,
    (entry, value): (&Entry, &Expr),
    states: &[Field],
) -> Result<(), ModelError> {
    let is_axisymmetric = setup.is_axisymmetric();
    let has_slopes = [partners.solid, partners.magnetic, partners.electrostatic];
    let has_slopes = has_slopes.into_iter().flatten().map(|active| active.field);
    let has_slopes: Vec<_> = has_slopes.map(Field::id).collect();
    let has_values = partners.heat.iter().map(|heat| heat.field);
    let has_values = has_values.chain(states.iter().copied()).map(Field::id);
    let has_values: Vec<_> = has_values.collect();
    for symbol in symbols(value) {
        let is_known = match symbol {
            Symbol::Field(slot) => match slot.part {
                Part::Derivative(_) => has_slopes.contains(&slot.field),
                Part::Value => {
                    has_values.contains(&slot.field)
                        || is_axisymmetric
                            && slot.component == 0
                            && has_slopes.contains(&slot.field)
                            && !partners
                                .electrostatic
                                .is_some_and(|v| depends(&symbol, v.field))
                }
                _ => false,
            },
            Symbol::Coordinate(_) | Symbol::Time => true,
            _ => false,
        };
        if !is_known {
            let message = "Only strains, flux density, static electric field, temperature, states, position and t allowed";
            return Err(entry.error(message));
        }
    }
    Ok(())
}

/// Whether the second derivatives by some of the variables are not all zero.
pub(crate) fn is_curved(value: &Expr, is_part: impl Fn(&Symbol) -> bool) -> bool {
    let mut parts = symbols(value).into_iter().filter(&is_part);
    parts.any(|symbol| {
        let slope = value.derivative(symbol);
        symbols(&slope).iter().any(&is_part)
    })
}

fn is_linear_in(value: &Expr, field: Field) -> bool {
    !is_curved(value, |symbol| depends(symbol, field))
}

pub(crate) fn depends(symbol: &Symbol, field: Field) -> bool {
    matches!(symbol, Symbol::Field(slot) if slot.field == field.id())
}

/// A property that must not depend on the field to whose energy it belongs, as the derivative
/// would then not be the usual law.
fn independent(
    setup: &Setup<'_>,
    domain: DomainId,
    name: &str,
    active: &Active<'_>,
) -> Result<Expr, ModelError> {
    if setup.is_list(domain, name)? {
        let entry = setup.property_entry(domain, name)?;
        let entry = entry.expect("a list is given");
        return Err(entry.error("One value per axis not compatible with \"energy\""));
    }
    let value = setup.property(domain, name)?;
    if symbols(&value).iter().any(|s| depends(s, active.field)) {
        return Err(nonlinear(setup, domain, name)?);
    }
    Ok(value)
}

fn nonlinear(setup: &Setup<'_>, domain: DomainId, name: &str) -> Result<ModelError, ModelError> {
    let message = "Nonlinear law not compatible with \"energy\"; enter it as part of the energy";
    let entry = setup.property_entry(domain, name)?;
    Ok(match entry {
        Some(entry) => entry.error(message),
        None => ModelError::general(message),
    })
}

impl Setup<'_> {
    /// The energy of the material in a domain, if it has one.
    pub fn energy(&self, domain: DomainId) -> Option<Material> {
        let mut all = self.energies.iter();
        all.find(|material| material.domain == domain).cloned()
    }
}

impl Material {
    /// Whether thin bodies strain so that there is no stress across them.
    pub fn is_thin(&self) -> bool {
        self.energy.missing.iter().any(|strain| !strain.is_zero())
    }

    /// The stiffness of the material, for contacts.
    pub fn stiffness(&self, solid: Field) -> Expr {
        let slot = solid.derivative_slot(0, 0);
        self.energy.by(slot).derivative(Symbol::Field(slot))
    }

    /// Whether a change of the temperature alone takes up heat.
    pub fn has_heat_capacity(&self, temperature: Field) -> bool {
        is_curved(&self.energy.value, |symbol| depends(symbol, temperature))
    }

    /// Adds the heat that all changes take up: the absolute temperature times the change of
    /// the entropy, less what is lost when the material remembers something else.
    ///
    /// Unless it is linear, the entropy is an unknown, so that its changes add up exactly, also
    /// if a field jumps in a single step.
    pub fn add_heat(&self, setup: &mut Setup<'_>, temperature: Field) {
        let region = Region::Domain(self.domain);
        let value = self.energy.entropy(temperature);
        let problem = &mut setup.problem;
        let change = match self.entropy {
            Some(entropy) => {
                let difference = entropy.value(0) - value;
                problem.add_term(region, entropy.value_slot(0), difference);
                entropy.rate(0)
            }
            None => total_rate(&value),
        };
        let lost = self.states.iter().map(|state| {
            let force = -self.energy.by(state.value_slot(0));
            force * state.rate(0)
        });
        let term = temperature.value(0) * change - sum(lost);
        problem.add_term(region, temperature.value_slot(0), term);
    }
}
