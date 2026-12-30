//! Conditions that contradict each other in the same place.
//!
//! Loads and sources add up, wherever they are given. Everything else can only be given once
//! for a place, in the section of a physics or in one below it. A second value is an error
//! instead of a silent choice between both.

use weakform_mesh::{BoundaryId, DomainId};

use crate::ModelError;
use crate::document::{Entry, Section};
use crate::formula::split_list;
use crate::setup::{PROPERTIES, Setup, Target};

/// What the conditions of a physics do to one of its unknowns.
struct Rule {
    physics: &'static str,
    /// Entries that prescribe the unknown, or some of its components.
    fixing: &'static [&'static str],
    /// Entries that change nothing where all of the unknown is prescribed.
    loads: &'static [&'static str],
    /// Entries of which there can be only one.
    single: &'static [&'static str],
}

const fn rule(
    physics: &'static str,
    fixing: &'static [&'static str],
    loads: &'static [&'static str],
    single: &'static [&'static str],
) -> Rule {
    Rule {
        physics,
        fixing,
        loads,
        single,
    }
}

const RULES: [Rule; 23] = [
    rule(
        "heat",
        &["temperature"],
        &["flux", "convection", "radiation"],
        &["exterior"],
    ),
    rule(
        "solid",
        &["fixed", "displacement"],
        &["force", "pressure", "spring", "damper"],
        &[],
    ),
    rule(
        "plate",
        &["clamped", "supported", "deflection"],
        &["force"],
        &[],
    ),
    rule("plate", &["clamped", "rotation"], &["moment"], &[]),
    rule(
        "beam",
        &["clamped", "supported", "deflection"],
        &["force"],
        &[],
    ),
    rule("beam", &["clamped", "rotation"], &["moment"], &[]),
    rule(
        "shell",
        &["clamped", "supported", "symmetry", "displacement"],
        &["force"],
        &[],
    ),
    rule("shell", &["clamped", "rotation"], &["moment"], &[]),
    rule(
        "electric",
        &["potential", "floating", "circuit", "current", "charge"],
        &["current_density", "charge_density"],
        &["exterior"],
    ),
    rule(
        "magnetic",
        &["insulated"],
        &["current_density", "exterior"],
        &["exterior"],
    ),
    rule(
        "waves",
        &["conductor", "electric_field"],
        &["open", "impedance", "metal", "port", "current_density"],
        &["open", "impedance", "metal", "port"],
    ),
    rule(
        "sound",
        &["pressure"],
        &["velocity", "open", "impedance"],
        &["open", "impedance", "exterior"],
    ),
    rule("flow", &["wall", "velocity"], &["pressure", "force"], &[]),
    // Walls are at rest around the axis unless something else is given with them.
    rule("flow", &["wall", "rotation", "swirl"], &[], &[]),
    rule("phases", &["phase"], &["contact_angle"], &[]),
    rule("species", &["concentration"], &["inflow"], &[]),
    rule(
        "semiconductor",
        &["voltage", "gate"],
        &["surface_recombination", "charge_density"],
        &[],
    ),
    rule("particles", &[], &[], &["bounce", "absorbs"]),
    rule("rays", &[], &[], &["mirror", "coating", "absorbs"]),
    rule("electrolyte", &["potential"], &["current_density"], &[]),
    rule("electrolyte", &["concentration"], &["inflow"], &[]),
    rule("porous", &["pressure"], &["inflow"], &[]),
    rule("equation", &["value"], &["inflow"], &["exterior"]),
];

/// Entries that do not add up, so that each of them can be there only once for a place.
const UNIQUE: [(&str, &[&str]); 12] = [
    ("heat", &["contact_conductance"]),
    (
        "radiation",
        &["emissivity", "surroundings", "absorption", "scattering"],
    ),
    ("plate", &["thickness", "tension", "temperature_difference"]),
    (
        "beam",
        &[
            "width",
            "height",
            "area",
            "second_moment",
            "tension",
            "temperature_difference",
        ],
    ),
    ("shell", &["thickness", "temperature_difference"]),
    ("electric", &["contact_conductance"]),
    ("flow", &["pressure", "mesh_displacement"]),
    ("moving_mesh", &["displacement"]),
    ("phases", &["contact_angle"]),
    ("species", &["membrane"]),
    ("equation", &["flux", "inner_flux", "storage"]),
    ("state", &["value", "rate"]),
];

/// Physics whose sections have a name of their own, such as `[equation.u]`.
const NAMED: [&str; 5] = ["equation", "particles", "radiation", "rays", "state"];

#[derive(Clone, Copy, PartialEq, Eq)]
enum Place {
    Boundary(BoundaryId),
    Domain(DomainId),
}

struct Condition<'a> {
    section: &'a Section,
    places: Vec<Place>,
}

impl<'a> Condition<'a> {
    fn entries(&self, keys: &[&str]) -> impl Iterator<Item = &'a Entry> {
        let section = self.section;
        keys.iter().filter_map(|key| section.peek(key))
    }

    fn shared(&self, other: &Condition<'_>) -> Option<Place> {
        let mut places = self.places.iter();
        places.find(|place| other.places.contains(place)).copied()
    }
}

/// Which components an entry prescribes, or `None` for all of them.
fn components(entry: &Entry) -> Option<Vec<bool>> {
    if entry.key == "symmetry" {
        return Some(["x", "y", "z"].map(|axis| entry.value == axis).to_vec());
    }
    let parts = split_list(&entry.value);
    let given: Vec<bool> = parts.iter().map(|part| *part != "free").collect();
    given.contains(&false).then_some(given)
}

fn overlap(first: &Entry, second: &Entry) -> bool {
    match (components(first), components(second)) {
        (Some(first), Some(second)) => first.iter().zip(&second).any(|(a, b)| *a && *b),
        (Some(given), None) | (None, Some(given)) => given.contains(&true),
        (None, None) => true,
    }
}

/// Reports values that are prescribed twice, and conditions without effect next to them.
pub(crate) fn check_overlaps(setup: &Setup<'_>) -> Result<(), ModelError> {
    for physics in &setup.document.sections {
        let name = physics.path[0].as_str();
        let depth = 1 + usize::from(NAMED.contains(&name));
        let rules: Vec<&Rule> = RULES.iter().filter(|rule| rule.physics == name).collect();
        let mut unique: Vec<&str> = Vec::new();
        for (_, keys) in UNIQUE.iter().filter(|(physics, _)| *physics == name) {
            unique.extend(*keys);
        }
        if name == "shell" {
            unique.extend(PROPERTIES);
        }
        if physics.path.len() != depth || rules.is_empty() && unique.is_empty() {
            continue;
        }
        let mut conditions: Vec<Condition<'_>> = Vec::new();
        for section in setup.document.sections_below(&physics.path) {
            // What starts at a point has no other place.
            if ["particles", "rays"].contains(&name) && section.peek("position").is_some() {
                continue;
            }
            if setup.inner_end(section).is_some() {
                continue;
            }
            let places = match setup.target(section)? {
                Target::Boundaries(ids) => ids.into_iter().map(Place::Boundary).collect(),
                Target::Domains(ids) => ids.into_iter().map(Place::Domain).collect(),
            };
            let condition = Condition { section, places };
            let is_known = |entry: &&Entry| physics.peek(&entry.key).is_some();
            let twice = condition.entries(&unique).find(is_known);
            if let Some(entry) = twice
                && let Some(place) = condition.places.first()
            {
                return Err(defined(setup, *place, entry, physics));
            }
            for other in &conditions {
                if let Some(place) = condition.shared(other) {
                    check_twice(setup, &rules, &unique, place, [other, &condition])?;
                }
            }
            conditions.push(condition);
        }
        for rule in rules {
            check_effect(setup, rule, &conditions)?;
        }
    }
    Ok(())
}

fn title(setup: &Setup<'_>, place: Place) -> String {
    let mesh = setup.problem.mesh();
    match place {
        Place::Boundary(id) => format!("Boundary \"{}\"", mesh.boundary_names()[id.0]),
        Place::Domain(id) => format!("Domain \"{}\"", mesh.domain_names()[id.0]),
    }
}

/// Compares two conditions of the same place.
fn check_twice(
    setup: &Setup<'_>,
    rules: &[&Rule],
    unique: &[&str],
    place: Place,
    [first, second]: [&Condition<'_>; 2],
) -> Result<(), ModelError> {
    let known = |rule: &&Rule| {
        let is_known = |entry: &&Entry| {
            let mut known = first.entries(rule.fixing);
            known.any(|known| overlap(known, entry))
        };
        let single = second.entries(rule.single).next();
        let single = single.filter(|_| first.entries(rule.single).next().is_some());
        second.entries(rule.fixing).find(is_known).or(single)
    };
    let mut same = second.entries(unique);
    let same = same.find(|entry| first.section.peek(&entry.key).is_some());
    let Some(entry) = rules.iter().find_map(known).or(same) else {
        return Ok(());
    };
    Err(defined(setup, place, entry, first.section))
}

fn defined(setup: &Setup<'_>, place: Place, entry: &Entry, section: &Section) -> ModelError {
    let (title, name) = (title(setup, place), section.name());
    entry.error(format!("{title}: already defined in [{name}]"))
}

/// Finds loads where all of the unknown is prescribed.
fn check_effect(
    setup: &Setup<'_>,
    rule: &Rule,
    conditions: &[Condition<'_>],
) -> Result<(), ModelError> {
    for other in conditions {
        let mut fixing = other.entries(rule.fixing);
        let Some(fixed) = fixing.find(|entry| components(entry).is_none()) else {
            continue;
        };
        for condition in conditions {
            if let Some(place) = condition.shared(other)
                && let Some(entry) = condition.entries(rule.loads).next()
            {
                let (title, name) = (title(setup, place), other.section.name());
                let message = format!("{title}: no effect next to \"{}\" in [{name}]", fixed.key);
                return Err(entry.error(message));
            }
        }
    }
    Ok(())
}
