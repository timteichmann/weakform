//! The sections `[plate]` and `[beam]`: bending of thin parts.

use weakform_fem::{Element, Region};
use weakform_mesh::DomainId;
use weakform_physics::{Motion, Plate, PlateStiffness, Tensor, add_source};
use weakform_symbolic::{Expr, sum};

use crate::ModelError;
use crate::document::{Entry, Section};
use crate::physics::{
    Active, Body, Initial, StudyKind, boundaries, conditions, create_field, create_motion,
    no_condition, prescribe, read_initial,
};
use crate::setup::{Setup, Target, components};

/// Shear compared to that of a stress that is the same over the cross-section, for
/// rectangular ones.
pub(crate) const SHEAR_FACTOR: f64 = 5.0 / 6.0;

/// The unknowns of a plate or beam.
pub(crate) struct ActivePlate<'a> {
    pub deflection: Active<'a>,
    pub rotation: Active<'a>,
    pub shear: Active<'a>,
}

pub(crate) fn create_plate<'a>(
    setup: &mut Setup<'a>,
) -> Result<Option<ActivePlate<'a>>, ModelError> {
    let document = setup.document;
    let dimension = setup.problem.dimension();
    let kinds = [("plate", 2, "two"), ("beam", 1, "one")];
    let mut found = None;
    for (name, needed, count) in kinds {
        if let Some(section) = document.section(name) {
            if dimension != needed || setup.is_axisymmetric() {
                let message = format!("[{name}] requires a planar {count}D model");
                return Err(ModelError::new(section.line, message));
            }
            found = Some(section);
        }
    }
    let Some(section) = found else {
        return Ok(None);
    };
    let mut field = |name, count, element| create_field(setup, section, name, count, element);
    let plate = ActivePlate {
        deflection: field("deflection", 1, Element::Quadratic)?,
        rotation: field("rotation", dimension, Element::Quadratic)?,
        shear: field("shear", dimension, Element::Constant)?,
    };
    // It only helps the others and need not be accurate.
    setup.main_fields.pop();
    setup.define_unknown("w", plate.deflection.field, 0)?;
    for (i, axis) in setup.axes().iter().enumerate() {
        setup.define_unknown(&format!("r{axis}"), plate.rotation.field, i)?;
    }
    Ok(Some(plate))
}

impl ActivePlate<'_> {
    fn plate(&self) -> Plate {
        Plate {
            deflection: self.deflection.field,
            rotation: self.rotation.field,
            shear: self.shear.field,
        }
    }

    /// The strain that large deflections cause, if they are taken into account.
    ///
    /// Then `[solid]` is required for the movement in the plane.
    pub fn stretch(
        &self,
        setup: &Setup<'_>,
        solid: Option<&Active<'_>>,
        study: StudyKind,
    ) -> Result<Option<Tensor>, ModelError> {
        let section = self.deflection.section;
        let Some(entry) = section.get("large_deflection") else {
            return Ok(None);
        };
        entry.switch()?;
        if matches!(study, StudyKind::Harmonic(_)) && !setup.has_operating_point {
            let message = "Frequency-domain study: \"operating_point\" in [study] required";
            return Err(entry.error(message));
        }
        let covered = solid.is_some_and(|solid| {
            let domains = self.deflection.domains.iter();
            solid.domains.len() == domains.len()
                && domains.clone().all(|id| solid.domains.contains(id))
        });
        if !covered {
            let message = "Large deflection requires [solid] in the same domains";
            return Err(entry.error(message));
        }
        Ok(Some(self.plate().stretch(&setup.problem)))
    }
}

/// The cross-section of a beam or a strip of a plate with a width of 1.
struct Shape {
    area: Expr,
    second_moment: Expr,
    height: Option<Expr>,
}

pub(crate) fn add_plate(
    setup: &mut Setup<'_>,
    active: &ActivePlate<'_>,
    solid: Option<(&Active<'_>, &Body)>,
    study: StudyKind,
    initial: &mut Vec<Initial>,
) -> Result<(), ModelError> {
    let section = active.deflection.section;
    let dimension = setup.problem.dimension();
    let plate = active.plate();
    let motions = read_motion(setup, active, study)?;
    let mut forces = Vec::new();
    let mut stresses = Vec::new();
    let mut bending = Vec::new();
    for &domain in &active.deflection.domains {
        let region = Region::Domain(domain);
        let shape = read_shape(setup, section, domain)?;
        let e = setup.property(domain, "youngs_modulus")?;
        let nu = setup.property(domain, "poisson_ratio")?;
        let free_curvature = match find(setup, section, domain, "temperature_difference") {
            None => Expr::constant(0.0),
            Some(entry) => {
                let height = shape.height.as_ref().ok_or_else(|| {
                    entry.error("\"height\" required instead of \"second_moment\"")
                })?;
                let expansion = setup.property(domain, "expansion")?;
                // The warmer upper side becomes longer.
                -expansion * entry.formula(&setup.names)? / height
            }
        };
        let factor = match section.get("shear_factor") {
            Some(entry) => entry.formula(&setup.given)?,
            None => SHEAR_FACTOR.into(),
        };
        let shear = factor * &e / (2.0 * (1.0 + &nu)) * &shape.area;
        let stiffness = if dimension == 1 {
            PlateStiffness {
                bending: &e * &shape.second_moment,
                poisson_ratio: 0.0.into(),
                shear,
                free_curvature,
            }
        } else {
            PlateStiffness {
                bending: &e * &shape.second_moment / (1.0 - &nu * &nu),
                poisson_ratio: nu,
                shear,
                free_curvature,
            }
        };
        bending.push((domain, stiffness.bending.clone()));
        let result = plate.add(&mut setup.problem, region, &stiffness);
        if let Some(motions) = motions {
            let density = setup.property(domain, "density")?;
            let mass = &density * &shape.area;
            let turning = density * &shape.second_moment;
            plate.add_inertia(&mut setup.problem, region, motions, &mass, &turning);
        }
        if let Some(tension) = tension(setup, section, domain, solid, &shape.area)? {
            if matches!(study, StudyKind::Buckling) {
                plate.add_buckling(&mut setup.problem, region, &tension);
            } else {
                plate.add_tension(&mut setup.problem, region, &tension);
            }
        }
        if let Some(height) = &shape.height {
            let value = |i: usize, j: usize| result.moments[i][j].clone();
            let moment = if dimension == 1 {
                value(0, 0).abs()
            } else {
                let [x, y, xy] = [value(0, 0), value(1, 1), value(0, 1)];
                (&x * &x - &x * &y + &y * &y + 3.0 * &xy * &xy).sqrt()
            };
            stresses.push((domain, moment * height / (2.0 * &shape.second_moment)));
        }
        let all: Vec<Expr> = result
            .moments
            .into_iter()
            .flatten()
            .chain(result.shear)
            .collect();
        forces.push((domain, all));
    }
    let forces = setup.piecewise_vector(&forces);
    let names: &[(&str, usize)] = if dimension == 1 {
        &[("M", 0), ("Q", 1)]
    } else {
        &[("Mxx", 0), ("Mxy", 1), ("Myy", 3), ("Qx", 4), ("Qy", 5)]
    };
    for &(name, index) in names {
        setup.define(name, forces[index].clone())?;
    }
    if stresses.len() == active.deflection.domains.len() {
        let stress = setup.piecewise(&stresses);
        setup.define("bending_stress", stress.clone())?;
        setup.output("bending_stress", vec![stress]);
    }
    let (moments, shear) = forces.split_at(dimension * dimension);
    setup.output("moment", moments.to_vec());
    setup.output("shear_force", shear.to_vec());
    read_initial(setup, &active.deflection, initial)?;
    let bending = setup.piecewise(&bending);
    load_plate(setup, active, &plate, &bending)
}

/// The entries for a domain, in the section of the whole plate and in those of its parts.
/// They add up.
pub(crate) fn find_all<'a>(
    setup: &Setup<'a>,
    section: &'a Section,
    domain: DomainId,
    key: &str,
) -> Vec<&'a Entry> {
    let own = setup.document.sections_below(&section.path);
    let own = own.filter(|part| match setup.target(part) {
        Ok(Target::Domains(ids)) => ids.contains(&domain),
        _ => false,
    });
    let sections = [section].into_iter().chain(own);
    sections.filter_map(|part| part.get(key)).collect()
}

/// An entry of which there can be only one for a domain, see `check_overlaps`.
pub(crate) fn find<'a>(
    setup: &Setup<'a>,
    section: &'a Section,
    domain: DomainId,
    key: &str,
) -> Option<&'a Entry> {
    find_all(setup, section, domain, key).pop()
}

fn read_shape(setup: &Setup<'_>, section: &Section, domain: DomainId) -> Result<Shape, ModelError> {
    let value = |key: &str| {
        let entry = find(setup, section, domain, key);
        entry.map(|entry| entry.formula(&setup.names)).transpose()
    };
    if setup.problem.dimension() == 2 {
        let missing = || ModelError::new(section.line, "[plate]: \"thickness\" missing");
        let thickness = value("thickness")?.ok_or_else(missing)?;
        return Ok(Shape {
            second_moment: thickness.pow(3.0) / 12.0,
            area: thickness.clone(),
            height: Some(thickness),
        });
    }
    let [width, height, area, second_moment] = [
        value("width")?,
        value("height")?,
        value("area")?,
        value("second_moment")?,
    ];
    match (width, height, area, second_moment) {
        (Some(width), Some(height), None, None) => Ok(Shape {
            area: &width * &height,
            second_moment: width * height.pow(3.0) / 12.0,
            height: Some(height),
        }),
        (None, height, Some(area), Some(second_moment)) => Ok(Shape {
            area,
            second_moment,
            height,
        }),
        _ => {
            let message =
                "[beam]: \"width\" and \"height\", or \"area\" and \"second_moment\" required";
            Err(ModelError::new(section.line, message))
        }
    }
}

fn read_motion(
    setup: &mut Setup<'_>,
    active: &ActivePlate<'_>,
    study: StudyKind,
) -> Result<Option<[Motion; 2]>, ModelError> {
    match active.deflection.section.get("inertia") {
        None if matches!(study, StudyKind::Modes) => Ok(Some([Motion::Modes; 2])),
        None => Ok(None),
        Some(entry) => {
            entry.switch()?;
            let motions = [
                create_motion(setup, &active.deflection, "deflection_rate", study),
                create_motion(setup, &active.rotation, "rotation_rate", study),
            ];
            let [Some(across), Some(turning)] = motions else {
                let message = "Study with \"end\", \"modes\" or \"frequency\" required";
                return Err(entry.error(message));
            };
            Ok(Some([across, turning]))
        }
    }
}

/// Tension along a plate or beam: what is given and what follows from `[solid]`.
fn tension(
    setup: &Setup<'_>,
    section: &Section,
    domain: DomainId,
    solid: Option<(&Active<'_>, &Body)>,
    area: &Expr,
) -> Result<Option<Vec<Vec<Expr>>>, ModelError> {
    let dimension = setup.problem.dimension();
    let mut stress = None;
    if let Some((solid, body)) = solid
        && let Some((_, own, _)) = body.materials.iter().find(|(id, ..)| *id == domain)
    {
        let is_flat = solid.section.get("out_of_plane");
        if is_flat.is_none_or(|entry| entry.value != "stress") {
            let message = "Plates and beams require \"out_of_plane = stress\"";
            return Err(ModelError::new(solid.section.line, message));
        }
        stress = Some(own);
    }
    let given = find(setup, section, domain, "tension");
    if stress.is_none() && given.is_none() {
        return Ok(None);
    }
    let given = given.map(|entry| entry.formula(&setup.names)).transpose()?;
    let rows = (0..dimension).map(|i| {
        let row = (0..dimension).map(|j| {
            let own = stress.map(|stress| area * &stress[i][j]);
            let given = given.clone().filter(|_| i == j);
            sum(own.into_iter().chain(given))
        });
        row.collect()
    });
    Ok(Some(rows.collect()))
}

/// Adds loads and supports.
fn load_plate(
    setup: &mut Setup<'_>,
    active: &ActivePlate<'_>,
    plate: &Plate,
    bending: &Expr,
) -> Result<(), ModelError> {
    let section = active.deflection.section;
    let dimension = setup.problem.dimension();
    for &domain in &active.deflection.domains {
        for entry in find_all(setup, section, domain, "load") {
            let load = entry.formula(&setup.names)?;
            let region = Region::Domain(domain);
            add_source(&mut setup.problem, region, plate.deflection, &load);
        }
    }
    for (part, target) in conditions(setup, &section.path[0])? {
        if let Target::Domains(_) = target {
            let keys = ["load", "tension", "temperature_difference", "thickness"];
            let keys = keys
                .iter()
                .chain(&["width", "height", "area", "second_moment"]);
            if !keys.clone().any(|key| part.get(key).is_some()) {
                let known = "load, tension, temperature_difference and the shape";
                return Err(no_condition(part, known));
            }
            continue;
        }
        let mut any = false;
        let zero = || Expr::constant(0.0);
        let (mut deflection, mut rotation) = (None, None);
        if let Some(entry) = part.get("clamped") {
            entry.switch()?;
            deflection = Some((entry, zero()));
            rotation = Some((entry, vec![Some(zero()); dimension]));
        }
        if let Some(entry) = part.get("supported") {
            entry.switch()?;
            deflection = Some((entry, zero()));
            for &boundary in boundaries(entry, &target)? {
                for region in setup.sides(part.line, boundary, &active.deflection.domains)? {
                    plate.add_straight_edge(&mut setup.problem, region, bending);
                }
            }
        }
        if let Some(entry) = part.get("deflection") {
            deflection = Some((entry, entry.formula(&setup.given)?));
        }
        if let Some(entry) = part.get("rotation") {
            rotation = Some((entry, components(entry, &setup.given, dimension)?));
        }
        if let Some((entry, value)) = deflection {
            any = true;
            let targets = boundaries(entry, &target)?;
            prescribe(setup, &active.deflection, part, targets, &[Some(value)])?;
        }
        if let Some((entry, values)) = rotation {
            any = true;
            let targets = boundaries(entry, &target)?;
            prescribe(setup, &active.rotation, part, targets, &values)?;
        }
        let (regions, names) = setup.load_regions(part, &target, &active.deflection.domains)?;
        if let Some(entry) = part.get("force") {
            any = true;
            let force = entry.formula(&names)?;
            for &region in &regions {
                add_source(&mut setup.problem, region, plate.deflection, &force);
            }
        }
        if let Some(entry) = part.get("moment") {
            any = true;
            let moment = entry.formula(&names)?;
            for &region in &regions {
                for i in 0..dimension {
                    let slot = plate.rotation.value_slot(i);
                    let value = -&moment * Expr::normal(i);
                    setup.problem.add_term(region, slot, value);
                }
            }
        }
        if !any {
            let known = "clamped, supported, deflection, rotation, force and moment";
            return Err(no_condition(part, known));
        }
    }
    Ok(())
}
