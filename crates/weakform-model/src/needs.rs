//! Which physics needs which properties of materials.
//!
//! This is noted while the equations are written, so that it always suits the study and the
//! settings of the model.

use std::cell::RefCell;

use weakform_mesh::DomainId;

use crate::document::Section;
use crate::setup::Setup;
use crate::{Coupling, ModelError};

/// A property of a material that a physics uses, or could use.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Need {
    /// The name of the section of the physics.
    pub physics: String,
    /// The name of the section of the material, if the domain has one.
    pub material: Option<String>,
    pub domain: String,
    pub property: String,
    pub is_given: bool,
    pub is_required: bool,
    /// What the model lacks without the property, if that is worth knowing.
    pub effect: Option<&'static str>,
}

/// Two physics that do not depend on each other because a property is missing.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct InactiveCoupling {
    /// The names of their sections. The second one would depend on the first one.
    pub sections: [String; 2],
    pub effect: &'static str,
    pub property: String,
    pub domains: Vec<String>,
    /// The materials that lack the property.
    pub materials: Vec<String>,
}

/// What a model without a property goes without.
struct Effect {
    physics: &'static str,
    property: &'static str,
    title: &'static str,
    /// Another physics without which this does not matter.
    partner: Option<&'static str>,
}

const EFFECTS: [Effect; 12] = [
    effect("heat", "latent_heat", "Melting", None),
    effect("solid", "expansion", "Thermal expansion", Some("heat")),
    effect("shell", "expansion", "Thermal expansion", Some("heat")),
    effect(
        "heat",
        "seebeck_coefficient",
        "Thermoelectric effect",
        Some("electric"),
    ),
    effect(
        "solid",
        "piezoelectric",
        "Piezoelectric effect",
        Some("electric"),
    ),
    effect("solid", "yield_stress", "Plasticity", None),
    effect("solid", "creep_rate", "Creep", None),
    effect("solid", "relaxation_fractions", "Viscoelasticity", None),
    effect("magnetic", "electrical_conductivity", "Eddy currents", None),
    effect("gas", "viscosity", "Friction, heat conduction", None),
    effect("gas", "diffusivity", "Diffusion", None),
    effect("porous", "storage", "Storage", None),
];

const fn effect(
    physics: &'static str,
    property: &'static str,
    title: &'static str,
    partner: Option<&'static str>,
) -> Effect {
    Effect {
        physics,
        property,
        title,
        partner,
    }
}

struct Note {
    physics: String,
    domain: DomainId,
    property: String,
    is_given: bool,
    is_required: bool,
}

/// What the equations have asked for so far.
#[derive(Default)]
pub(crate) struct Notes {
    physics: RefCell<String>,
    all: RefCell<Vec<Note>>,
}

impl Notes {
    pub fn add(&self, domain: DomainId, property: &str, is_given: bool, is_required: bool) {
        let physics = self.physics.borrow();
        let mut all = self.all.borrow_mut();
        let known = all.iter_mut().find(|note| {
            note.domain == domain && note.property == property && note.physics == *physics
        });
        match known {
            Some(note) => {
                note.is_given |= is_given;
                note.is_required |= is_required;
            }
            None => all.push(Note {
                physics: physics.clone(),
                domain,
                property: property.to_owned(),
                is_given,
                is_required,
            }),
        }
    }
}

impl Setup<'_> {
    /// Properties that are asked for from now on belong to a physics.
    pub fn reads_for(&self, physics: &str) {
        physics.clone_into(&mut self.notes.physics.borrow_mut());
    }

    /// All properties without which the model cannot be solved.
    pub fn missing_properties(&self) -> Option<ModelError> {
        let mut missing: Vec<(DomainId, Vec<String>)> = Vec::new();
        for note in self.notes.all.borrow().iter() {
            if note.is_given || !note.is_required {
                continue;
            }
            let position = missing.iter().position(|(id, _)| *id == note.domain);
            let position = position.unwrap_or_else(|| {
                missing.push((note.domain, Vec::new()));
                missing.len() - 1
            });
            let names = &mut missing[position].1;
            let name = format!("\"{}\"", note.property);
            if !names.contains(&name) {
                names.push(name);
            }
        }
        let texts = missing.iter().map(|(domain, names)| {
            let domain = &self.problem.mesh().domain_names()[domain.0];
            let kind = match names.len() {
                1 => "property",
                _ => "properties",
            };
            format!(
                "Domain \"{domain}\": material {kind} {} missing",
                names.join(", ")
            )
        });
        let texts: Vec<String> = texts.collect();
        (!texts.is_empty()).then(|| ModelError::general(texts.join("; ")))
    }

    /// What the physics need, as far as this matters to users.
    pub fn needs(&self) -> Vec<Need> {
        let names = self.problem.mesh().domain_names();
        let all = self.notes.all.borrow();
        let needs = all.iter().filter_map(|note| {
            let effect = EFFECTS.iter().find(|effect| {
                effect.physics == note.physics
                    && effect.property == note.property
                    && effect
                        .partner
                        .is_none_or(|partner| self.is_active(partner, note.domain))
                    // Not possible with currents
                    && (note.property != "piezoelectric" || self.is_electrostatic())
            });
            if !note.is_given && !note.is_required && effect.is_none() {
                return None;
            }
            let material = self.material(note.domain).ok().flatten();
            Some(Need {
                physics: note.physics.clone(),
                material: material.map(Section::name),
                domain: names[note.domain.0].clone(),
                property: note.property.clone(),
                is_given: note.is_given,
                is_required: note.is_required,
                effect: effect.map(|effect| effect.title),
            })
        });
        needs.collect()
    }

    fn is_electrostatic(&self) -> bool {
        let section = self.document.section("electric");
        let kind = section.and_then(|section| section.peek("kind"));
        kind.is_some_and(|entry| entry.value == "static")
    }

    /// Whether a section describes the physics in a domain.
    fn is_active(&self, section: &str, domain: DomainId) -> bool {
        let section = self.document.section(section);
        let domains = section.and_then(|section| self.active_domains(section).ok());
        domains.is_some_and(|domains| domains.contains(&domain))
    }
}

/// Physics at the same place that a missing property keeps apart.
pub(crate) fn inactive_couplings(needs: &[Need], couplings: &[Coupling]) -> Vec<InactiveCoupling> {
    let mut found: Vec<InactiveCoupling> = Vec::new();
    for need in needs.iter().filter(|need| !need.is_given) {
        let effect = EFFECTS
            .iter()
            .find(|effect| effect.physics == need.physics && Some(effect.title) == need.effect);
        let Some((effect, partner)) = effect.and_then(|e| Some((e, e.partner?))) else {
            continue;
        };
        let sections = [partner.to_owned(), need.physics.clone()];
        let is_coupled = couplings.iter().any(|coupling| {
            sections.iter().all(|name| coupling.sections.contains(name))
                && coupling.domains.contains(&need.domain)
        });
        if is_coupled {
            continue;
        }
        let known = found
            .iter()
            .position(|other| other.sections == sections && other.property == need.property);
        let index = known.unwrap_or_else(|| {
            found.push(InactiveCoupling {
                sections,
                effect: effect.title,
                property: need.property.clone(),
                domains: Vec::new(),
                materials: Vec::new(),
            });
            found.len() - 1
        });
        let coupling = &mut found[index];
        coupling.domains.push(need.domain.clone());
        if let Some(material) = &need.material
            && !coupling.materials.contains(material)
        {
            coupling.materials.push(material.clone());
        }
    }
    found
}
