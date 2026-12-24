//! The section `[shell]`: thin parts of any shape in space.

use weakform_fem::{Element, Region};
use weakform_physics::{Motion, Shell, ShellStiffness, add_force, thermal_strain};
use weakform_symbolic::Expr;

use crate::ModelError;
use crate::physics::{
    Active, Initial, StudyKind, boundaries, conditions, create_field, create_motion, no_condition,
    prescribe, read_initial,
};
use crate::plate::{SHEAR_FACTOR, find};
use crate::setup::{Setup, Target, components};

/// The unknowns of a shell.
pub(crate) struct ActiveShell<'a> {
    pub displacement: Active<'a>,
    pub rotation: Active<'a>,
    pub shear: Active<'a>,
    pub stretch: Active<'a>,
}

/// Physics that need a volume.
const VOLUMES_ONLY: [&str; 12] = [
    "solid",
    "plate",
    "beam",
    "flow",
    "gas",
    "phases",
    "magnetic",
    "waves",
    "moving_mesh",
    "refinement",
    "film",
    "radiation",
];

/// Rejects sections that make no sense for the kind of mesh.
pub(crate) fn check_surface(setup: &Setup<'_>) -> Result<(), ModelError> {
    let document = setup.document;
    if !setup.problem.mesh().is_surface() {
        return match document.section("shell") {
            Some(section) => {
                let message = "[shell] needs an entry \"surfaces\" in [geometry]";
                Err(ModelError::new(section.line, message))
            }
            None => Ok(()),
        };
    }
    for name in VOLUMES_ONLY {
        let below = document.subsections(name).next();
        if let Some(section) = document.section(name).or(below) {
            let message = format!(
                "[{name}] is not possible on surfaces; thin parts are described by [shell]"
            );
            return Err(ModelError::new(section.line, message));
        }
    }
    Ok(())
}

pub(crate) fn create_shell<'a>(
    setup: &mut Setup<'a>,
) -> Result<Option<ActiveShell<'a>>, ModelError> {
    let Some(section) = setup.document.section("shell") else {
        return Ok(None);
    };
    let mut field = |name, count, element| create_field(setup, section, name, count, element);
    let shell = ActiveShell {
        displacement: field("displacement", 3, Element::Quadratic)?,
        rotation: field("rotation", 3, Element::Quadratic)?,
        shear: field("shear", 2, Element::Constant)?,
        stretch: field("stretch", 3, Element::Constant)?,
    };
    // These only help the others and need not be accurate.
    setup.main_fields.truncate(setup.main_fields.len() - 2);
    for (prefix, field) in [("u", shell.displacement.field), ("r", shell.rotation.field)] {
        for (i, axis) in setup.axes().iter().enumerate() {
            setup.define_unknown(&format!("{prefix}{axis}"), field, i)?;
        }
    }
    Ok(Some(shell))
}

impl ActiveShell<'_> {
    pub fn parts(&self) -> [&Active<'_>; 4] {
        [
            &self.displacement,
            &self.rotation,
            &self.shear,
            &self.stretch,
        ]
    }
}

pub(crate) fn add_shell(
    setup: &mut Setup<'_>,
    active: &ActiveShell<'_>,
    heat: Option<&Active<'_>>,
    study: StudyKind,
    initial: &mut Vec<Initial>,
) -> Result<(), ModelError> {
    let section = active.displacement.section;
    let shell = Shell {
        displacement: active.displacement.field,
        rotation: active.rotation.field,
        shear: active.shear.field,
        stretch: active.stretch.field,
    };
    let motions = read_motion(setup, active, study)?;
    let mut results = Vec::new();
    for &domain in &active.displacement.domains {
        let region = Region::Domain(domain);
        let entry = find(setup, section, domain, "thickness");
        let missing = || ModelError::new(section.line, "[shell] needs a \"thickness\"");
        let thickness = entry.ok_or_else(missing)?.formula(&setup.names)?;
        let expansion = setup.optional_property(domain, "expansion")?;
        let free_strain = match (&expansion, heat) {
            (Some(expansion), Some(heat)) if heat.domains.contains(&domain) => {
                let reference = section.require("reference_temperature")?;
                let reference = reference.formula(&setup.given)?;
                thermal_strain(expansion, &heat.field.value(0), &reference)
            }
            _ => 0.0.into(),
        };
        let free_curvature = match find(setup, section, domain, "temperature_difference") {
            None => 0.0.into(),
            Some(entry) => {
                let expansion = setup.property(domain, "expansion")?;
                expansion * entry.formula(&setup.names)? / &thickness
            }
        };
        let shear_factor = match section.get("shear_factor") {
            Some(entry) => entry.formula(&setup.given)?,
            None => SHEAR_FACTOR.into(),
        };
        let stiffness = ShellStiffness {
            youngs_modulus: setup.property(domain, "youngs_modulus")?,
            poisson_ratio: setup.property(domain, "poisson_ratio")?,
            thickness: thickness.clone(),
            shear_factor,
            free_strain,
            free_curvature,
        };
        let result = shell.add(&mut setup.problem, region, &stiffness);
        if let Some(motions) = motions {
            let density = setup.property(domain, "density")?;
            let mass = &density * &thickness;
            let turning = density * thickness.pow(3.0) / 12.0;
            shell.add_inertia(&mut setup.problem, region, motions, &mass, &turning);
        }
        // The equivalent stress on the side of the normal and on the other one.
        let stress = [1.0, -1.0].map(|side| {
            let value = |i: usize, j: usize| {
                let bending = 6.0 * &result.moments[i][j] / thickness.pow(2.0);
                &result.forces[i][j] / &thickness + side * bending
            };
            let trace = value(0, 0) + value(1, 1) + value(2, 2);
            let squares = (0..9).map(|k| value(k / 3, k % 3).pow(2.0));
            let square = 1.5 * weakform_symbolic::sum(squares) - 0.5 * trace.pow(2.0);
            // Rounding must not make it negative.
            square.abs().sqrt()
        });
        let [outer, inner] = &stress;
        let larger = 0.5 * (outer + inner + (outer - inner).abs());
        let mut all = vec![larger, outer.clone(), inner.clone()];
        for matrix in [&result.forces, &result.moments] {
            all.extend(matrix.iter().flatten().cloned());
        }
        all.extend(result.shear);
        results.push((domain, all));
    }
    let results = setup.piecewise_vector(&results);
    let names = ["von_mises", "von_mises_outside", "von_mises_inside"];
    for (name, value) in names.into_iter().zip(&results) {
        setup.define(name, value.clone())?;
        setup.output(name, vec![value.clone()]);
    }
    let axes = setup.axes();
    for (name, start) in [("N", 3), ("M", 12)] {
        for i in 0..3 {
            for j in i..3 {
                let name = format!("{name}{}{}", axes[i], axes[j]);
                setup.define(&name, results[start + 3 * i + j].clone())?;
            }
        }
    }
    setup.define_vector("Q", &results[21..24])?;
    setup.output("force", results[3..12].to_vec());
    setup.output("moment", results[12..21].to_vec());
    read_initial(setup, &active.displacement, initial)?;
    load_shell(setup, active)
}

fn read_motion(
    setup: &mut Setup<'_>,
    active: &ActiveShell<'_>,
    study: StudyKind,
) -> Result<Option<[Motion; 2]>, ModelError> {
    let Some(entry) = active.displacement.section.get("inertia") else {
        let is_free = matches!(study, StudyKind::Modes);
        return Ok(is_free.then_some([Motion::Modes; 2]));
    };
    entry.switch()?;
    let motions = [
        create_motion(setup, &active.displacement, "velocity", study),
        create_motion(setup, &active.rotation, "rotation_rate", study),
    ];
    let [Some(moving), Some(turning)] = motions else {
        let message = "needs a study with an \"end\", \"modes\" or a \"frequency\"";
        return Err(entry.error(message));
    };
    Ok(Some([moving, turning]))
}

/// Adds loads and supports.
fn load_shell(setup: &mut Setup<'_>, active: &ActiveShell<'_>) -> Result<(), ModelError> {
    let section = active.displacement.section;
    let displacement = active.displacement.field;
    for &domain in &active.displacement.domains {
        let region = Region::Domain(domain);
        if let Some(entry) = find(setup, section, domain, "load") {
            let load = entry.formulas(&setup.names, 3)?;
            add_force(&mut setup.problem, region, displacement, &load);
        }
        if let Some(entry) = find(setup, section, domain, "pressure") {
            let pressure = entry.formula(&setup.names)?;
            let load = [0, 1, 2].map(|i| -&pressure * Expr::normal(i));
            add_force(&mut setup.problem, region, displacement, &load);
        }
    }
    for (part, target) in conditions(setup, "shell")? {
        if let Target::Domains(_) = target {
            let keys = ["thickness", "load", "pressure", "temperature_difference"];
            if !keys.iter().any(|key| part.get(key).is_some()) {
                let known = "thickness, load, pressure and temperature_difference";
                return Err(no_condition(part, known));
            }
            continue;
        }
        let fixed = || vec![Some(Expr::constant(0.0)); 3];
        let mut any = false;
        let mut moving = Vec::new();
        let mut turning = Vec::new();
        for (key, turns) in [("clamped", true), ("supported", false)] {
            if let Some(entry) = part.get(key) {
                entry.switch()?;
                moving.push((entry, fixed()));
                if turns {
                    turning.push((entry, fixed()));
                }
            }
        }
        if let Some(entry) = part.get("symmetry") {
            let axis = setup.axes().iter().position(|axis| *axis == entry.value);
            let message = "expected the axis across the plane of symmetry: x, y or z";
            let axis = axis.ok_or_else(|| entry.error(message))?;
            let zero = |is_zero: bool| is_zero.then(|| Expr::constant(0.0));
            moving.push((entry, (0..3).map(|i| zero(i == axis)).collect()));
            turning.push((entry, (0..3).map(|i| zero(i != axis)).collect()));
        }
        if let Some(entry) = part.get("displacement") {
            moving.push((entry, components(entry, &setup.given, 3)?));
        }
        if let Some(entry) = part.get("rotation") {
            turning.push((entry, components(entry, &setup.given, 3)?));
        }
        for (values, field) in [(moving, &active.displacement), (turning, &active.rotation)] {
            let mut given = [false; 3];
            for (entry, values) in values {
                any = true;
                for (given, value) in given.iter_mut().zip(&values) {
                    if *given && value.is_some() {
                        return Err(entry.error("this is prescribed by another entry already"));
                    }
                    *given |= value.is_some();
                }
                prescribe(setup, field, part, boundaries(entry, &target)?, &values)?;
            }
        }
        let (regions, names) = setup.load_regions(part, &target, &active.displacement.domains)?;
        for (key, field) in [("force", displacement), ("moment", active.rotation.field)] {
            if let Some(entry) = part.get(key) {
                any = true;
                let force = entry.formulas(&names, 3)?;
                for &region in &regions {
                    add_force(&mut setup.problem, region, field, &force);
                }
            }
        }
        if !any {
            let known = "clamped, supported, symmetry, displacement, rotation, force and moment";
            return Err(no_condition(part, known));
        }
    }
    Ok(())
}

/// Defines the components of the normal, which exist everywhere on a surface.
pub(crate) fn define_surface_normal(setup: &mut Setup<'_>) -> Result<(), ModelError> {
    if setup.problem.mesh().is_surface() {
        let normal: Vec<Expr> = (0..3).map(Expr::normal).collect();
        setup.define_vector("n", &normal)?;
    }
    Ok(())
}
