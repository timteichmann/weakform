//! Models that repeat periodically.

use weakform_fem::Region;
use weakform_mesh::{BoundaryId, Mesh};

use crate::ModelError;
use crate::document::{Document, Section};
use crate::formula::split_list;
use crate::setup::Setup;

/// Continues all fields across the pairs of boundaries in sections like `[periodic.x]`.
///
/// Fields must have all their nodes when this is called.
pub(crate) fn add_periodic_boundaries(setup: &mut Setup<'_>) -> Result<(), ModelError> {
    if let Some(section) = setup.document.section("periodic") {
        return Err(ModelError::new(
            section.line,
            "expected a section with a name, like [periodic.x]",
        ));
    }
    for section in setup.document.subsections("periodic") {
        let pairs = pairs_of(setup.document, section, setup.problem.mesh());
        if pairs.is_empty() {
            // Explains unknown names.
            setup.target(section)?;
            let message = "needs \"boundaries\" with two names";
            return Err(ModelError::new(section.line, message));
        }
        let fields = setup.problem.fields();
        let choices = fields
            .iter()
            .flat_map(|&f| pairs.iter().map(move |&pair| (f, pair)));
        for (field, [first, second]) in choices {
            let failed = |message: String| Err(ModelError::new(section.line, message));
            let problem = &mut setup.problem;
            let has_nodes = problem.is_continuous(field) || problem.is_on_edges(field.id());
            // Other fields are connected by the fluxes between cells.
            let is_repeated = if has_nodes {
                problem.repeat(field, first, second)
            } else {
                problem.mesh().is_connected([first, second])
            };
            if !is_repeated {
                let names = [first, second].map(|id| &setup.problem.mesh().boundary_names()[id.0]);
                let [a, b] = names;
                return failed(format!(
                    "the meshes of \"{a}\" and \"{b}\" do not match; they need the same shape \
                     and the same size of the mesh"
                ));
            }
        }
    }
    Ok(())
}

/// The boundaries in sections like `[periodic.x]`. Mistakes are reported later.
pub(crate) fn periodic_pairs(document: &Document, mesh: &Mesh) -> Vec<[BoundaryId; 2]> {
    let sections = document.subsections("periodic");
    let pairs = sections.flat_map(|section| pairs_of(document, section, mesh));
    pairs.collect()
}

fn names_of(section: &Section) -> Option<[&str; 2]> {
    split_list(&section.get("boundaries")?.value)
        .try_into()
        .ok()
}

/// Pairs of names that may be those of faces of a solid.
pub(crate) fn periodic_names(document: &Document) -> Vec<[String; 2]> {
    let sections = document.subsections("periodic").filter_map(names_of);
    sections.map(|names| names.map(str::to_owned)).collect()
}

fn layers(document: &Document) -> impl Iterator<Item = &str> {
    let sections = document.subsections("layer");
    sections.map(|section| section.path[1].as_str())
}

/// Curves of a sketch stand for the sides of all layers above them.
fn pairs_of(document: &Document, section: &Section, mesh: &Mesh) -> Vec<[BoundaryId; 2]> {
    let find = |names: [&str; 2]| Some([mesh.boundary(names[0])?, mesh.boundary(names[1])?]);
    let Some(names) = names_of(section) else {
        return Vec::new();
    };
    if let Some(pair) = find(names) {
        return vec![pair];
    }
    let sides = layers(document).filter_map(|layer| {
        let [first, second] = names.map(|name| format!("{layer}_{name}"));
        find([&first, &second])
    });
    sides.collect()
}

/// Pairs of names that may be those of curves in a sketch. The sides of a layer belong to
/// the curves below them.
pub(crate) fn periodic_curves(document: &Document) -> Vec<[&str; 2]> {
    let sections = document.subsections("periodic").filter_map(names_of);
    let pairs = sections.flat_map(|names| {
        let below = layers(document).filter_map(move |layer| {
            let side = |name: &str| name.strip_prefix(layer)?.strip_prefix('_').map(str::len);
            let [first, second] = [side(names[0])?, side(names[1])?];
            Some([
                &names[0][names[0].len() - first..],
                &names[1][names[1].len() - second..],
            ])
        });
        std::iter::once(names).chain(below)
    });
    pairs.collect()
}

/// The size of boundaries in the initial shape.
pub(crate) fn total_area(setup: &Setup<'_>, regions: &[Region]) -> Result<f64, ModelError> {
    let state = setup.problem.zero_state();
    let sizes = regions
        .iter()
        .map(|&region| setup.problem.integrate(&state, region, &1.0.into(), 2));
    let total: Result<f64, _> = sizes.sum();
    total.map_err(|error| ModelError::general(error.to_string()))
}
