//! Which physics depend on each other, and where.
//!
//! This follows from the equations themselves: one physics acts on another one if its unknowns
//! appear in the terms of the other.

use weakform_fem::{Field, Region};
use weakform_mesh::{BoundaryId, DomainId};
use weakform_symbolic::{Expr, FieldId, Symbol};

use crate::setup::Setup;

/// Two physics of which at least one depends on the other.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Coupling {
    /// The names of their sections.
    pub sections: [String; 2],
    /// The unknowns of each of them that the other one needs.
    pub given: [Vec<String>; 2],
    /// Where they meet.
    pub domains: Vec<String>,
    pub boundaries: Vec<String>,
}

/// Which fields belong to which section.
#[derive(Default)]
pub(crate) struct Owners(Vec<(FieldId, String)>);

impl Owners {
    fn section(&self, field: FieldId) -> Option<&str> {
        let owner = self.0.iter().find(|(id, _)| *id == field);
        owner.map(|(_, section)| section.as_str())
    }

    pub fn add(&mut self, field: Field, section: &str) {
        if self.section(field.id()).is_none() {
            self.0.push((field.id(), section.to_owned()));
        }
    }
}

impl Setup<'_> {
    /// Notes that a section created all fields that do not belong to another one yet.
    pub fn own(&mut self, section: &str) {
        for field in self.problem.fields() {
            self.owners.add(field, section);
        }
    }
}

/// What users call an unknown.
fn label(field: &str) -> String {
    let name = match field {
        "conserved" | "gas_average" => "density, velocity, pressure",
        _ => field.trim_end_matches("_im"),
    };
    let mut letters = name.chars();
    let first = letters.next().map(|letter| letter.to_ascii_uppercase());
    first
        .into_iter()
        .chain(letters)
        .collect::<String>()
        .replace('_', " ")
}

/// The fields in a formula, as far as they count in a domain.
fn fields_in(setup: &Setup<'_>, value: &Expr, domain: Option<DomainId>) -> Vec<FieldId> {
    let value = value.substitute(&|symbol| match (symbol, domain) {
        (Symbol::Domain(index), Some(domain)) => {
            let is_here = index == domain.0 || index == setup.gas_mesh.original(domain).0;
            Some(f64::from(u8::from(is_here)).into())
        }
        _ => None,
    });
    let found = std::cell::RefCell::new(Vec::new());
    value.substitute(&|symbol| {
        if let Symbol::Field(slot)
        | Symbol::Neighbor(slot)
        | Symbol::Exchange(slot)
        | Symbol::Moved(slot) = symbol
        {
            let mut found = found.borrow_mut();
            if !found.contains(&slot.field) {
                found.push(slot.field);
            }
        }
        None
    });
    found.into_inner()
}

/// Reads the couplings from the terms, before both sides of an interface are connected.
pub(crate) fn find_couplings(setup: &Setup<'_>) -> Vec<Coupling> {
    let fields = setup.problem.fields();
    debug_assert!(
        fields
            .iter()
            .all(|field| setup.owners.section(field.id()).is_some()),
        "a field without a section"
    );
    let mesh = setup.problem.mesh();
    let mut couplings: Vec<Coupling> = Vec::new();
    for (region, test, value) in setup.problem.terms() {
        let Some(own) = setup.owners.section(test.field) else {
            continue;
        };
        let (domains, boundary): (Vec<DomainId>, Option<BoundaryId>) = match region {
            Region::Domain(domain)
            | Region::Volumes(domain)
            | Region::VolumeFaces(domain)
            | Region::InnerFacetsOf(domain) => (vec![domain], None),
            Region::Side(boundary, domain) | Region::VolumeSides(boundary, domain) => {
                (vec![domain], Some(boundary))
            }
            Region::Boundary(boundary) => (Vec::new(), Some(boundary)),
            Region::Volume => {
                let all = (0..mesh.domain_names().len()).map(DomainId);
                let all = all.filter(|&domain| setup.problem.is_active(test.field, domain));
                (all.collect(), None)
            }
            // What one physics exchanges between parts of its own
            _ => continue,
        };
        // Most terms do not contain anything else.
        let all = fields_in(setup, &value, None);
        let is_other = |field: &FieldId| {
            let owner = setup.owners.section(*field);
            owner.is_some_and(|owner| owner != own)
        };
        if !all.iter().any(is_other) {
            continue;
        }
        let places: Vec<Option<DomainId>> = match domains.is_empty() {
            true => vec![None],
            false => domains.into_iter().map(Some).collect(),
        };
        for domain in places {
            for field in fields_in(setup, &value, domain) {
                let other = setup.owners.section(field).filter(|other| *other != own);
                let known = fields.iter().find(|other| other.id() == field);
                let (Some(other), Some(known)) = (other, known) else {
                    continue;
                };
                let position = couplings.iter().position(|coupling| {
                    let sections = &coupling.sections;
                    sections.iter().any(|s| s == own) && sections.iter().any(|s| s == other)
                });
                let position = position.unwrap_or_else(|| {
                    couplings.push(Coupling {
                        sections: [other.to_owned(), own.to_owned()],
                        given: Default::default(),
                        domains: Vec::new(),
                        boundaries: Vec::new(),
                    });
                    couplings.len() - 1
                });
                let coupling = &mut couplings[position];
                let side = usize::from(coupling.sections[1] == other);
                let mut add = |list: fn(&mut Coupling, usize) -> &mut Vec<String>, name: String| {
                    let list = list(coupling, side);
                    if !name.is_empty() && !list.contains(&name) {
                        list.push(name);
                    }
                };
                add(
                    |coupling, side| &mut coupling.given[side],
                    label(setup.problem.field_name(*known)),
                );
                match (boundary, domain) {
                    (Some(boundary), _) => {
                        let boundary = setup.gas_mesh.original_boundary(boundary);
                        let name = mesh.boundary_names()[boundary.0].clone();
                        add(|coupling, _| &mut coupling.boundaries, name);
                    }
                    (None, Some(domain)) => {
                        let domain = setup.gas_mesh.original(domain);
                        let name = mesh.domain_names()[domain.0].clone();
                        add(|coupling, _| &mut coupling.domains, name);
                    }
                    (None, None) => {}
                }
            }
        }
    }
    couplings
}
