//! Solids that yield, creep or relax.

use weakform_fem::{Field, Region};
use weakform_mesh::DomainId;
use weakform_physics::{
    Deformation, LinearLaw, Plasticity, Relaxation, RubberEnergy, Tensor, add_heat_source,
    rubber_deviator, small_strain, stress_without,
};
use weakform_symbolic::{Expr, sum};

use crate::ModelError;
use crate::document::Entry;
use crate::physics::{Active, StudyKind};
use crate::setup::Setup;

/// How a material resists the part of its deformation that is elastic.
#[derive(Clone, Copy)]
pub(crate) enum Law<'a> {
    Linear(&'a dyn LinearLaw),
    /// The mean stress, which keeps the volume, is not part of it.
    Rubber {
        energy: &'a RubberEnergy,
        shear_modulus: &'a Expr,
        free_stretch: &'a Expr,
    },
}

/// The first tensor plus the second one times a factor.
fn combine(first: &Tensor, second: &Tensor, factor: f64) -> Tensor {
    std::array::from_fn(|i| std::array::from_fn(|j| &first[i][j] + factor * &second[i][j]))
}

/// The deformation of solids that is not elastic.
pub(crate) struct Inelastic {
    plasticity: Option<Plasticity>,
    yielding: Vec<DomainId>,
    creeping: Vec<DomainId>,
    /// The fraction of the work that turns into heat.
    heating: Option<Expr>,
    /// Parts of the stiffness that fade, each in some of the domains.
    parts: Vec<Relaxation>,
    relaxing: Vec<DomainId>,
}

pub(crate) fn create_inelastic(
    setup: &mut Setup<'_>,
    solid: &Active<'_>,
    is_large: bool,
    study: StudyKind,
) -> Result<Option<Inelastic>, ModelError> {
    let section = solid.section;
    let heating = section.get("plastic_heating");
    let mut any = false;
    // The domains with a property if the switch for it is on.
    let mut find = |key: &str, property: &str| {
        let Some(entry) = section.get(key) else {
            return Ok(Vec::new());
        };
        any = true;
        entry.switch()?;
        let is_possible = match study {
            StudyKind::Transient => true,
            StudyKind::Harmonic(_) => key == "relaxation",
            _ => false,
        };
        if !is_possible {
            let message = "needs a study with an \"end\", because the order of the loads matters";
            return Err(entry.error(message));
        }
        let mut domains = Vec::new();
        for &domain in &solid.domains {
            if setup.has_property(domain, property)? {
                domains.push(domain);
            }
        }
        if domains.is_empty() {
            return Err(entry.error(format!("needs a material with an entry \"{property}\"")));
        }
        Ok(domains)
    };
    let yielding = find("plasticity", "yield_stress")?;
    let creeping = find("creep", "creep_rate")?;
    let relaxing = find("relaxation", "relaxation_times")?;
    if let Some(entry) = heating.filter(|_| yielding.is_empty() && creeping.is_empty()) {
        return Err(entry.error("needs the switch \"plasticity\" or \"creep\""));
    }
    if !any {
        return Ok(None);
    }

    let mut plasticity = None;
    if !yielding.is_empty() || !creeping.is_empty() {
        let is_sudden = !yielding.is_empty();
        let fields = Plasticity::add_fields(&mut setup.problem, solid.field, is_sudden);
        let domains = [&yielding[..], &creeping[..]].concat();
        for field in [fields.strain, fields.accumulated] {
            restrict(setup, field, &domains);
        }
        setup.define("ep", fields.accumulated.value(0))?;
        plasticity = Some(fields);
    }
    let heating = match heating {
        Some(entry) => Some(entry.formula(&setup.names)?),
        None => None,
    };
    let mut parts = Vec::new();
    let mut count = 0;
    for &domain in &relaxing {
        count = count.max(read_parts(setup, domain)?.len());
    }
    for index in 0..count {
        let name = format!("relaxed_strain_{}", index + 1);
        let part = Relaxation::add_field(&mut setup.problem, solid.field, &name);
        let mut domains = Vec::new();
        for &domain in &relaxing {
            if read_parts(setup, domain)?.len() > index {
                domains.push(domain);
            }
        }
        restrict(setup, part.strain, &domains);
        parts.push(part);
    }
    if is_large {
        // The strain follows from lengths compared to one.
        let fields = plasticity.map(|plasticity| [plasticity.strain, plasticity.accumulated]);
        let fields = fields.into_iter().flatten();
        for field in fields.chain(parts.iter().map(|part| part.strain)) {
            setup.problem.set_reference(field, 1.0);
        }
    }
    Ok(Some(Inelastic {
        plasticity,
        yielding,
        creeping,
        heating,
        parts,
        relaxing,
    }))
}

fn restrict(setup: &mut Setup<'_>, field: Field, domains: &[DomainId]) {
    let all = setup.all_domains();
    let domains: Vec<DomainId> = all
        .iter()
        .copied()
        .filter(|d| domains.contains(d))
        .collect();
    if domains.len() < all.len() {
        setup.problem.restrict(field, &domains);
    }
}

/// Fractions of the stiffness that fade, with their times.
fn read_parts(setup: &Setup<'_>, domain: DomainId) -> Result<Vec<(Expr, Expr)>, ModelError> {
    let read = |name: &str| -> Result<(&Entry, Vec<Expr>), ModelError> {
        let entry = setup.property_entry(domain, name)?;
        let entry = entry.ok_or_else(|| setup.missing_property(domain, name))?;
        let count = crate::formula::split_list(&entry.value).len();
        Ok((entry, entry.formulas(&setup.names, count)?))
    };
    let (_, times) = read("relaxation_times")?;
    let (entry, fractions) = read("relaxation_fractions")?;
    if times.len() != fractions.len() {
        return Err(entry.error("needs as many values as \"relaxation_times\""));
    }
    Ok(fractions.into_iter().zip(times).collect())
}

impl Inelastic {
    pub fn contains(&self, domain: DomainId) -> bool {
        let lists = [&self.yielding, &self.creeping, &self.relaxing];
        lists.iter().any(|list| list.contains(&domain))
    }

    /// Adds the equations of the material in a domain and returns its stress.
    ///
    /// For large deformations, the material relates the logarithmic strain to the stress
    /// per initial volume that belongs to it, and the result is the stress per initial area.
    pub fn add(
        &self,
        setup: &mut Setup<'_>,
        (domain, displacement, deformation): (DomainId, Field, Option<&Deformation>),
        material: Law<'_>,
        heat: Option<&Active<'_>>,
    ) -> Result<Tensor, ModelError> {
        let region = Region::Domain(domain);
        let [yields, creeps, relaxes] = [&self.yielding, &self.creeping, &self.relaxing]
            .map(|domains| domains.contains(&domain));
        let parts = if relaxes {
            read_parts(setup, domain)?
        } else {
            Vec::new()
        };
        let plasticity = self.plasticity.filter(|_| yields || creeps);
        let mut strains: Vec<Tensor> = Vec::new();
        strains.extend(plasticity.map(|p| p.strain_tensor(&setup.problem)));
        for (part, (fraction, _)) in self.parts.iter().zip(&parts) {
            strains.push(part.strain_tensor(&setup.problem, fraction));
        }
        // Rubber stretches further than metals.
        let terms = match material {
            Law::Linear(_) => 6,
            Law::Rubber { .. } => 10,
        };
        let (shear_modulus, stress, result) = match material {
            Law::Linear(material) => {
                let strain = match deformation {
                    Some(deformation) => deformation.logarithmic_strain(terms),
                    None => small_strain(&setup.problem, displacement),
                };
                let stress = stress_without(&setup.problem, material, &strain, &strains);
                let shear = material.shear_modulus();
                // What remains of plastic strain never causes stress, so parts of the
                // stiffness do not adapt to it.
                let mut target = material.strain_for(&stress);
                for relaxed in &strains[usize::from(plasticity.is_some())..] {
                    target = combine(&target, relaxed, 1.0);
                }
                for (part, (_, time)) in self.parts.iter().zip(&parts) {
                    part.add_equation(&mut setup.problem, region, &shear, &target, time);
                }
                let result = match deformation {
                    Some(deformation) => deformation.logarithmic_stress(&stress, terms),
                    None => stress.clone(),
                };
                (shear, stress, result)
            }
            Law::Rubber {
                energy,
                shear_modulus,
                free_stretch,
            } => {
                let deformation = deformation.expect("rubber has large deformations");
                let mut elastic = deformation.logarithmic_strain(terms);
                if let Some(plasticity) = plasticity {
                    let plastic = plasticity.strain_tensor(&setup.problem);
                    elastic = combine(&elastic, &plastic, -1.0);
                }
                // Energies count per initial volume.
                let growth = free_stretch.pow(3.0);
                let share = |fraction: &Expr| -> Vec<(Expr, [i32; 2])> {
                    let terms = energy.iter();
                    terms.map(|(c, powers)| (c * fraction, *powers)).collect()
                };
                let lasting = 1.0 - sum(parts.iter().map(|(fraction, _)| fraction.clone()));
                let zero = |_| Expr::constant(0.0);
                let mut stress: Tensor = [[(); 3]; 3].map(|row| row.map(zero));
                for (part, (fraction, time)) in self.parts.iter().zip(&parts) {
                    let relaxed = part.whole_strain(&setup.problem);
                    let own = combine(&elastic, &relaxed, -1.0);
                    let own = rubber_deviator(&share(&(fraction * &growth)), &own);
                    stress = combine(&stress, &own, 1.0);
                    let problem = &mut setup.problem;
                    part.add_equation(problem, region, shear_modulus, &elastic, time);
                }
                let result = if plasticity.is_some() {
                    let own = rubber_deviator(&share(&(lasting * &growth)), &elastic);
                    stress = combine(&stress, &own, 1.0);
                    deformation.logarithmic_stress(&stress, terms)
                } else {
                    // This is exact for any stretch, unlike the logarithm.
                    let own = share(&lasting);
                    let own = deformation.rubber_stress(&own, &0.0.into(), free_stretch);
                    combine(&deformation.logarithmic_stress(&stress, terms), &own, 1.0)
                };
                (shear_modulus.clone(), stress, result)
            }
        };
        let Some(plasticity) = plasticity else {
            return Ok(result);
        };
        // What the material can bear is meant for the current area.
        let growth = deformation.map(|deformation| &deformation.volume);
        let stress = match growth {
            Some(growth) => stress.map(|row| row.map(|value| value / growth)),
            None => stress,
        };
        let equivalent = Plasticity::equivalent_stress(&shear_modulus, &stress);
        let limit = if yields {
            Some(setup.property(domain, "yield_stress")?)
        } else {
            None
        };
        let rate = if creeps {
            // The stress is only now known to formulas.
            let old = setup
                .names
                .insert("von_mises".to_owned(), equivalent.clone());
            let rate = setup.property(domain, "creep_rate");
            setup.names.remove("von_mises");
            setup
                .names
                .extend(old.map(|old| ("von_mises".to_owned(), old)));
            Some(rate?)
        } else {
            None
        };
        let problem = &mut setup.problem;
        plasticity.add_flow_rule(
            problem,
            region,
            &shear_modulus,
            &stress,
            limit.as_ref(),
            rate.as_ref(),
        );
        if let Some(fraction) = &self.heating
            && let Some(heat) = heat.filter(|heat| heat.domains.contains(&domain))
        {
            // Without creep, the material only flows at the yield stress.
            let stress = limit.filter(|_| !creeps).unwrap_or(equivalent);
            let mut power = fraction * plasticity.power(&stress);
            if let Some(growth) = growth {
                power = power * growth;
            }
            add_heat_source(problem, region, heat.field, &power);
        }
        Ok(result)
    }
}
