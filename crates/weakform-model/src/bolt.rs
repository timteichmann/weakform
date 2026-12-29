//! Sections such as `[bolt.a]`: a part of a solid that is shortened until it pulls with a
//! given force, like the shank of a bolt that is tightened.
//!
//! The shortening is a single unknown and a strain that would be there without stress. The
//! force does work on it, so the equations stay symmetric.

use weakform_fem::{Element, Field, Region};
use weakform_mesh::DomainId;
use weakform_physics::Tensor;
use weakform_symbolic::{Expr, Symbol, sum};

use crate::ModelError;
use crate::document::Section;
use crate::periodic::total_area;
use crate::physics::{Active, Body, StudyKind};
use crate::setup::{Setup, is_name};

pub(crate) struct Bolt<'a> {
    section: &'a Section,
    name: String,
    pub domains: Vec<DomainId>,
    /// Along the shank, with a length of one.
    axis: [f64; 3],
    length: f64,
    volume: f64,
    /// How much shorter the shank would be without stress, and the unknown for it if it is
    /// not given.
    tightening: Expr,
    unknown: Option<Field>,
}

pub(crate) fn create_bolts<'a>(
    setup: &mut Setup<'a>,
    solid: Option<&Active<'_>>,
    study: StudyKind,
) -> Result<Vec<Bolt<'a>>, ModelError> {
    let mut bolts: Vec<Bolt<'a>> = Vec::new();
    for section in setup.document.subsections("bolt") {
        let name = section.path[1].clone();
        let failed = |message: String| Err(ModelError::new(section.line, message));
        if !is_name(&name) {
            return failed(format!("Invalid name of bolt: \"{name}\""));
        }
        let Some(solid) = solid else {
            return failed("[bolt] requires [solid]".to_owned());
        };
        if let Some(entry) = solid.section.get("large_deformation") {
            return Err(entry.error("Not compatible with [bolt]"));
        }
        if matches!(study, StudyKind::Harmonic(_)) && !setup.has_operating_point {
            let message = "[bolt] in frequency domain requires \"operating_point\" in [study]";
            return failed(message.to_owned());
        }
        let domains = match section.get("domains") {
            Some(entry) => setup.domain_list(entry)?,
            None => match setup.problem.mesh().domain(&name) {
                Some(id) => vec![id],
                None => return Err(section.require("domains").err().expect("it is missing")),
            },
        };
        for id in &domains {
            let domain = &setup.problem.mesh().domain_names()[id.0];
            if !solid.domains.contains(id) {
                return failed(format!("[solid] not active in \"{domain}\""));
            }
            if bolts.iter().any(|bolt| bolt.domains.contains(id)) {
                return failed(format!("Domain \"{domain}\": duplicate bolt"));
            }
        }
        let dimension = setup.problem.dimension();
        let mut axis = [0.0; 3];
        match section.get("axis") {
            Some(entry) => {
                axis[..dimension].copy_from_slice(&entry.numbers(&setup.given, dimension)?);
                let size = axis.iter().map(|x| x * x).sum::<f64>().sqrt();
                if size == 0.0 {
                    return Err(entry.error("Vector ≠ 0 required"));
                }
                if setup.is_axisymmetric() && axis[0] != 0.0 {
                    return Err(entry.error("Axis of symmetry required: 0, 1"));
                }
                axis = axis.map(|x| x / size);
            }
            None if setup.is_axisymmetric() => axis[1] = 1.0,
            None => return Err(section.require("axis").err().expect("it is missing")),
        }
        let length = extent(setup, &domains, axis);
        let regions: Vec<Region> = domains.iter().map(|&id| Region::Domain(id)).collect();
        let volume = total_area(setup, &regions)?;
        let (tightening, unknown) = match (section.get("preload"), section.get("tightening")) {
            (Some(_), Some(entry)) => return Err(entry.error("Not compatible with \"preload\"")),
            (None, None) => {
                return failed(format!(
                    "[{}]: \"preload\" or \"tightening\" required",
                    section.name()
                ));
            }
            (None, Some(entry)) => (entry.formula(&setup.given)?, None),
            (Some(_), None) => {
                let key = format!("tightening_{name}");
                let field = setup.problem.add_field(&key, 1, Element::Uniform);
                (field.value(0), Some(field))
            }
        };
        let key = format!("tightening_{name}");
        setup.define(&key, tightening.clone())?;
        setup.global_names.insert(key, tightening.clone());
        bolts.push(Bolt {
            section,
            name,
            domains,
            axis,
            length,
            volume,
            tightening,
            unknown,
        });
    }
    Ok(bolts)
}

/// The length of domains along an axis.
fn extent(setup: &Setup<'_>, domains: &[DomainId], axis: [f64; 3]) -> f64 {
    let mesh = setup.problem.mesh();
    let cells = (0..mesh.cell_count()).filter(|&cell| domains.contains(&mesh.cell_domain(cell)));
    let vertices = cells.flat_map(|cell| mesh.cell_vertices(cell));
    let places = vertices.map(|&vertex| {
        let point = mesh.vertices()[vertex];
        (0..3).map(|i| point[i] * axis[i]).sum::<f64>()
    });
    let (low, high) = places.fold((f64::INFINITY, f64::NEG_INFINITY), |(low, high), place| {
        (low.min(place), high.max(place))
    });
    high - low
}

impl Bolt<'_> {
    /// The elastic strain due to the shortening.
    pub fn strain(&self) -> Tensor {
        let strain = &self.tightening / self.length;
        std::array::from_fn(|i| {
            std::array::from_fn(|j| self.axis[i] * self.axis[j] * strain.clone())
        })
    }

    /// Adds the balance of the force in the shank.
    pub fn add(
        &self,
        setup: &mut Setup<'_>,
        body: &Body,
        is_transient: bool,
    ) -> Result<(), ModelError> {
        let mut forces = Vec::new();
        for &domain in &self.domains {
            let mut found = body.materials.iter().filter(|(other, ..)| *other == domain);
            let (_, stress, stiffness) = found.next().expect("the solid is active there");
            let along = sum((0..3).flat_map(|i| {
                (0..3).map(move |j| self.axis[i] * self.axis[j] * stress[i][j].clone())
            }));
            // The mean over the length of the forces in all cross-sections.
            forces.push((domain, &along * (self.volume / self.length)));
            let Some(unknown) = self.unknown else {
                continue;
            };
            let entry = self.section.get("preload").expect("the unknown needs it");
            let mut names = setup.given.clone();
            names.extend(setup.global_names.clone());
            let preload = entry.formula(&names)?;
            let mut balance = along / self.length - preload / self.volume;
            if let Some(entry) = self.section.get("until") {
                if !is_transient {
                    return Err(entry.error("Time-dependent study required"));
                }
                let end = entry.positive(&setup.given)?;
                // One until then, and zero after it.
                let rest = end * (1.0 + 1e-9) - Expr::symbol(Symbol::Time);
                let is_pulled = 0.5 + 0.5 * &rest / rest.abs();
                let resistance = stiffness / self.length.powi(2) * end;
                balance = &is_pulled * balance + (1.0 - &is_pulled) * resistance * unknown.rate(0);
            }
            let slot = unknown.value_slot(0);
            setup
                .problem
                .add_term(Region::Domain(domain), slot, balance);
        }
        let force = setup.piecewise(&forces);
        setup.define(&format!("bolt_force_{}", self.name), force)
    }
}
