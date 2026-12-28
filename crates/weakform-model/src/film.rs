//! Sections such as `[film.NAME]`: thin layers on boundaries.

use weakform_fem::Field;
use weakform_physics::{
    Film, OutOfPlane, add_film_conduction, add_heat_source, add_heat_storage, electric_field,
    tangential, thermal_strain, von_mises,
};
use weakform_symbolic::{Expr, sum};

use crate::ModelError;
use crate::document::Section;
use crate::formula::Names;
use crate::physics::{Active, Body, boundaries};
use crate::setup::{PROPERTIES, Setup};

/// The physics that films take part in.
pub(crate) struct Fields<'a> {
    pub heat: Option<&'a Active<'a>>,
    /// Only with currents.
    pub electric: Option<&'a Active<'a>>,
    pub solid: Option<(&'a Active<'a>, &'a Body)>,
}

pub(crate) fn add_films(
    setup: &mut Setup<'_>,
    fields: &Fields<'_>,
    has_rates: bool,
) -> Result<(), ModelError> {
    let document = setup.document;
    if let Some(section) = document.section("film") {
        let message = "Film name missing, e.g. [film.coating]";
        return Err(ModelError::new(section.line, message));
    }
    for section in document.subsections("film") {
        for entry in section.all() {
            let own = ["boundaries", "thickness", "source", "prestress"];
            let known = [&own[..], &PROPERTIES[..]].concat();
            if !known.contains(&entry.key.as_str()) {
                return Err(
                    entry.error(format!("Unknown property; available: {}", known.join(", ")))
                );
            }
        }
        add_film(setup, fields, section, has_rates)?;
    }
    Ok(())
}

fn add_film(
    setup: &mut Setup<'_>,
    fields: &Fields<'_>,
    section: &Section,
    has_rates: bool,
) -> Result<(), ModelError> {
    let thickness = section.require("thickness")?;
    let target = setup.target(section)?;
    let targets = boundaries(thickness, &target)?;
    let mut names = setup.names.clone();
    setup.define_normal(&mut names);
    let thickness = thickness.formula(&names)?;
    let property = |name: &str| section.require(name)?.formula(&names);
    let mut is_used = false;

    // Boundaries of a film may belong to different physics.
    let regions = |setup: &Setup<'_>, active: &Active<'_>, is_heat: bool| {
        let mesh = setup.problem.mesh();
        let touches = |boundary| {
            let facets = mesh.boundary_facets().iter();
            let mut facets = facets.filter(|facet| facet.boundary == boundary);
            facets.any(|facet| {
                let mut sides = mesh.facet_sides(facet);
                sides.any(|(cell, _)| active.domains.contains(&mesh.cell_domain(cell)))
            })
        };
        let mut regions = Vec::new();
        for &boundary in targets.iter().filter(|&&boundary| touches(boundary)) {
            let sides = if is_heat {
                setup.wall_sides(section.line, boundary, &active.domains)?
            } else {
                setup.sides(section.line, boundary, &active.domains)?
            };
            if sides.len() > 1 {
                let name = &mesh.boundary_names()[boundary.0];
                let message =
                    format!("Film \"{name}\": several adjacent domains, separate films required");
                return Err(ModelError::new(section.line, message));
            }
            regions.extend(sides);
        }
        Ok(regions)
    };

    let mut heating = None;
    if let Some(electric) = fields.electric {
        let regions = regions(setup, electric, false)?;
        if !regions.is_empty() && section.get("electrical_conductivity").is_some() {
            is_used = true;
            let conductance = property("electrical_conductivity")? * &thickness;
            for region in regions {
                let (problem, shapes) = (&mut setup.problem, &setup.shapes);
                add_film_conduction(problem, region, shapes, electric.field, &conductance);
            }
            let field = tangential(&electric_field(&setup.problem, electric.field));
            let square = sum(field.iter().map(|e| e * e));
            heating = Some((conductance, square, &electric.domains));
        }
    }
    if let Some(heat) = fields.heat {
        let regions = regions(setup, heat, true)?;
        let storage = has_rates && section.get("heat_capacity").is_some();
        let source = section.get("source");
        for region in regions {
            is_used = true;
            let conductance = property("conductivity")? * &thickness;
            let problem = &mut setup.problem;
            add_film_conduction(problem, region, &setup.shapes, heat.field, &conductance);
            if storage {
                let capacity = property("density")? * property("heat_capacity")? * &thickness;
                add_heat_storage(problem, region, heat.field, &capacity);
            }
            if let Some(entry) = source {
                let power = entry.formula(&names)? * &thickness;
                add_heat_source(problem, region, heat.field, &power);
            }
            if let Some((conductance, square, domains)) = &heating {
                if domains.iter().any(|domain| !heat.domains.contains(domain)) {
                    let message = "Conducting film: [heat] required in all domains with currents";
                    return Err(ModelError::new(section.line, message));
                }
                // All of these are per initial area, for the initial thickness.
                let power = conductance * setup.shapes.current_on(problem, region, square);
                add_heat_source(problem, region, heat.field, &power);
            }
        }
    }
    if let Some((solid, body)) = fields.solid {
        let regions = regions(setup, solid, false)?;
        if !regions.is_empty() && section.get("youngs_modulus").is_some() {
            is_used = true;
            let film = read_film(setup, section, &names, fields.heat, solid)?;
            for region in regions {
                let problem = &mut setup.problem;
                let stress = match &body.deformation {
                    Some(deformation) => {
                        film.add_large(problem, region, solid.field, deformation, &thickness)
                    }
                    None => film.add(problem, region, solid.field, &thickness),
                };
                let name = format!("{}_von_mises", section.path[1]);
                setup.define_on_boundaries(&name, von_mises(&stress));
                if let Some(motion) = body.motion {
                    let mass = property("density")? * &thickness;
                    motion.add_inertia(&mut setup.problem, region, solid.field, &mass);
                }
            }
        }
    }
    if !is_used {
        let message = "Film without effect; [heat], [solid] with \"youngs_modulus\", or currents with \"electrical_conductivity\" required";
        return Err(ModelError::new(section.line, message));
    }
    Ok(())
}

fn read_film(
    setup: &Setup<'_>,
    section: &Section,
    names: &Names,
    heat: Option<&Active<'_>>,
    solid: &Active<'_>,
) -> Result<Film, ModelError> {
    let temperature = |field: Field| field.value(0);
    let mut free_strain = Expr::constant(0.0);
    if let Some(heat) = heat
        && let Some(expansion) = section.get("expansion")
    {
        let reference = solid.section.reference_temperature(&setup.given)?;
        free_strain = thermal_strain(
            &expansion.formula(names)?,
            &temperature(heat.field),
            &reference,
        );
    }
    let is_stress = solid.section.get("out_of_plane");
    let is_stress = is_stress.is_some_and(|entry| entry.value == "stress");
    Ok(Film {
        youngs_modulus: section.require("youngs_modulus")?.formula(names)?,
        poisson_ratio: section.require("poisson_ratio")?.formula(names)?,
        free_strain,
        prestress: match section.get("prestress") {
            Some(entry) => entry.formula(names)?,
            None => Expr::constant(0.0),
        },
        out_of_plane: if is_stress {
            OutOfPlane::Stress
        } else {
            OutOfPlane::Strain
        },
    })
}
