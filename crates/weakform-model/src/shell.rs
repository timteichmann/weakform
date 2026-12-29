//! The section `[shell]`: thin parts of any shape in space.

use weakform_fem::{Element, Region};
use weakform_mesh::{BoundaryId, DomainId};
use weakform_physics::{Motion, Shell, ShellStiffness, add_force, thermal_strain};
use weakform_symbolic::{Expr, Symbol};

use crate::ModelError;
use crate::document::{Entry, Section};
use crate::formula::Names;
use crate::physics::{
    Active, Body, Initial, StudyKind, conditions, create_field, create_motion, no_condition,
    prescribe, read_initial, touches,
};
use crate::plate::{SHEAR_FACTOR, find_all};
use crate::setup::{PROPERTIES, Setup, Target, check_property, components};

/// The unknowns of a shell.
pub(crate) struct ActiveShell<'a> {
    pub displacement: Active<'a>,
    pub rotation: Active<'a>,
    pub shear: Active<'a>,
    pub stretch: Active<'a>,
    /// How displacement and rotation change in time.
    motions: Option<[Motion; 2]>,
    /// Whether the displacement is that of a solid, which the shell covers.
    is_skin: bool,
    /// Whether the loads are looked for at which it buckles.
    buckles: bool,
}

/// A part of a shell: a domain of a surface or a boundary of a volume.
#[derive(Clone, Copy, PartialEq)]
enum Part {
    Domain(DomainId),
    Boundary(BoundaryId),
}

impl Part {
    fn region(self) -> Region {
        match self {
            Part::Domain(domain) => Region::Domain(domain),
            Part::Boundary(boundary) => Region::Boundary(boundary),
        }
    }

    /// The entries for this part, in the section of the whole shell and in those of its
    /// parts. They add up.
    fn find_all<'a>(self, setup: &Setup<'a>, section: &'a Section, key: &str) -> Vec<&'a Entry> {
        let boundary = match self {
            Part::Domain(domain) => return find_all(setup, section, domain, key),
            Part::Boundary(boundary) => boundary,
        };
        let own = setup.document.sections_below(&section.path);
        let own = own.filter(|part| match setup.target(part) {
            Ok(Target::Boundaries(ids)) => ids.contains(&boundary),
            _ => false,
        });
        let sections = [section].into_iter().chain(own);
        sections.filter_map(|part| part.get(key)).collect()
    }

    /// An entry of which there can be only one for this part, see `check_overlaps`.
    fn find<'a>(self, setup: &Setup<'a>, section: &'a Section, key: &str) -> Option<&'a Entry> {
        self.find_all(setup, section, key).pop()
    }

    /// A property of the material, which is given for the shell or for the domain.
    fn optional_property(
        self,
        setup: &Setup<'_>,
        section: &Section,
        names: &Names,
        key: &str,
    ) -> Result<Option<Expr>, ModelError> {
        match (self.find(setup, section, key), self) {
            (Some(entry), _) => {
                if let Part::Domain(domain) = self
                    && setup.has_property(domain, key)?
                {
                    let name = &setup.problem.mesh().domain_names()[domain.0];
                    let message = format!("Domain \"{name}\": already defined in its material");
                    return Err(entry.error(message));
                }
                if let Part::Domain(domain) = self {
                    setup.notes.add(domain, key, true, false);
                }
                let value = entry.formula(names)?;
                check_property(entry, &value)?;
                Ok(Some(value))
            }
            (None, Part::Domain(domain)) => setup.optional_property(domain, key),
            (None, Part::Boundary(_)) => Ok(None),
        }
    }

    fn property(
        self,
        setup: &Setup<'_>,
        section: &Section,
        names: &Names,
        key: &str,
    ) -> Result<Expr, ModelError> {
        let value = self.optional_property(setup, section, names, key)?;
        if let (None, Part::Domain(domain)) = (&value, self) {
            return setup.property(domain, key);
        }
        value.ok_or_else(|| {
            let message = format!("[shell]: \"{key}\" or \"like\" missing");
            ModelError::new(section.line, message)
        })
    }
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
        return Ok(());
    }
    for name in VOLUMES_ONLY {
        let below = document.subsections(name).next();
        if let Some(section) = document.section(name).or(below) {
            let message = format!("[{name}] not available on surfaces; thin solids: [shell]");
            return Err(ModelError::new(section.line, message));
        }
    }
    Ok(())
}

pub(crate) fn create_shell<'a>(
    setup: &mut Setup<'a>,
    solid: Option<&Active<'a>>,
) -> Result<Option<ActiveShell<'a>>, ModelError> {
    let Some(section) = setup.document.section("shell") else {
        return Ok(None);
    };
    if !setup.problem.mesh().is_surface() {
        return create_on_boundaries(setup, section, solid).map(Some);
    }
    let mut field = |name, count, element| create_field(setup, section, name, count, element);
    let shell = ActiveShell {
        displacement: field("displacement", 3, Element::Quadratic)?,
        rotation: field("rotation", 3, Element::Quadratic)?,
        shear: field("shear", 2, Element::Constant)?,
        stretch: field("stretch", 3, Element::Constant)?,
        motions: None,
        is_skin: false,
        buckles: false,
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

/// Creates a shell on boundaries of volumes, which moves together with a solid if there is
/// one.
fn create_on_boundaries<'a>(
    setup: &mut Setup<'a>,
    section: &'a Section,
    solid: Option<&Active<'a>>,
) -> Result<ActiveShell<'a>, ModelError> {
    if setup.problem.mesh().dimension() != 3 {
        let message = "[shell] requires a 3D model";
        return Err(ModelError::new(section.line, message));
    }
    let Some(entry) = section.get("boundaries") else {
        let message = "[shell]: \"boundaries\", or \"surfaces\" in [geometry] required";
        return Err(ModelError::new(section.line, message));
    };
    let boundaries = setup.boundary_list(entry)?;
    for &boundary in &boundaries {
        // Reports faces without a mesh, such as those between two parts.
        setup.sides(entry.line, boundary, &setup.all_domains())?;
    }
    setup.shell.clone_from(&boundaries);
    let mut field = |name, count, element| {
        let field = setup.problem.add_field(name, count, element);
        let problem = &mut setup.problem;
        problem.restrict_to_boundaries(field, &boundaries);
        Active {
            section,
            domains: Vec::new(),
            boundaries: boundaries.clone(),
            field,
        }
    };
    let own = solid.is_none();
    let own = own.then(|| field("shell_displacement", 3, Element::Quadratic));
    let [rotation, shear, stretch] = [
        ("shell_rotation", 3, Element::Quadratic),
        ("shell_shear", 2, Element::Facet),
        ("shell_stretch", 3, Element::Facet),
    ]
    .map(|(name, count, element)| field(name, count, element));
    let displacement = match (own, solid) {
        (Some(own), _) => own,
        (None, Some(solid)) => {
            if setup.problem.element(solid.field) != Element::Quadratic {
                let message = "[shell] requires [solid] with \"order = 2\"";
                return Err(ModelError::new(section.line, message));
            }
            setup.problem.extend_to(solid.field, &boundaries);
            Active {
                section,
                domains: solid.domains.clone(),
                boundaries,
                field: solid.field,
            }
        }
        (None, None) => unreachable!("one of them exists"),
    };
    let mut fields = vec![("r", rotation.field)];
    if solid.is_none() {
        fields.push(("u", displacement.field));
    }
    for (prefix, field) in fields {
        for (i, axis) in setup.axes().iter().enumerate() {
            let name = format!("{prefix}{axis}");
            setup.define_on_boundaries(&name, field.value(i));
            setup.unknowns.push((name, field, i));
        }
    }
    Ok(ActiveShell {
        displacement,
        rotation,
        shear,
        stretch,
        motions: None,
        is_skin: solid.is_some(),
        buckles: false,
    })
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

    /// How the displacement changes in time, if it does.
    pub fn motion(&self) -> Option<Motion> {
        self.motions.map(|[moving, _]| moving)
    }

    /// Finds out how the shell moves, which others need to know.
    pub fn prepare(
        &mut self,
        setup: &mut Setup<'_>,
        solid: Option<&Body>,
        study: StudyKind,
    ) -> Result<(), ModelError> {
        self.buckles = matches!(study, StudyKind::Buckling);
        let section = self.displacement.section;
        let boundaries = &self.displacement.boundaries;
        if solid.is_some_and(|solid| solid.deformation.is_some()) {
            let message = "[shell] not compatible with \"large_deformation\"";
            return Err(ModelError::new(section.line, message));
        }
        if !self.is_skin {
            self.motions = read_motion(setup, self, study)?;
            return Ok(());
        }
        if let Some(entry) = section.get("inertia") {
            let message = "Defined in [solid]; displacement shared with shell";
            return Err(entry.error(message));
        }
        let Some(moving) = solid.and_then(|solid| solid.motion) else {
            return Ok(());
        };
        if let Motion::Transient(rate) = moving {
            setup.problem.extend_to(rate, boundaries);
        }
        let turning = create_motion(setup, &self.rotation, "shell_rotation_rate", study);
        self.motions = turning.map(|turning| [moving, turning]);
        Ok(())
    }

    fn parts_of_surface(&self) -> Vec<Part> {
        let boundaries = &self.displacement.boundaries;
        if boundaries.is_empty() {
            let domains = self.displacement.domains.iter();
            return domains.copied().map(Part::Domain).collect();
        }
        boundaries.iter().copied().map(Part::Boundary).collect()
    }
}

pub(crate) fn add_shell(
    setup: &mut Setup<'_>,
    active: &ActiveShell<'_>,
    heat: Option<&Active<'_>>,
    initial: &mut Vec<Initial>,
) -> Result<(), ModelError> {
    let section = active.displacement.section;
    let mut names = setup.names.clone();
    if !active.displacement.boundaries.is_empty() {
        setup.define_normal(&mut names);
    }
    let shell = Shell {
        displacement: active.displacement.field,
        rotation: active.rotation.field,
        shear: active.shear.field,
        stretch: active.stretch.field,
    };
    let mut results = Vec::new();
    for part in active.parts_of_surface() {
        let region = part.region();
        let property = |setup: &Setup<'_>, key| part.property(setup, section, &names, key);
        let entry = part.find(setup, section, "thickness");
        let missing = || ModelError::new(section.line, "[shell]: \"thickness\" missing");
        let thickness = entry.ok_or_else(missing)?.formula(&names)?;
        let expansion = part.optional_property(setup, section, &names, "expansion")?;
        let free_strain = match (&expansion, heat) {
            (Some(expansion), Some(heat)) if is_heated(setup, heat, part) => {
                let reference = section.reference_temperature(&setup.given)?;
                thermal_strain(expansion, &heat.field.value(0), &reference)
            }
            _ => 0.0.into(),
        };
        let free_curvature = match part.find(setup, section, "temperature_difference") {
            None => 0.0.into(),
            Some(entry) => {
                let expansion = property(setup, "expansion")?;
                expansion * entry.formula(&names)? / &thickness
            }
        };
        let shear_factor = match section.get("shear_factor") {
            Some(entry) => entry.formula(&setup.given)?,
            None => SHEAR_FACTOR.into(),
        };
        let stiffness = ShellStiffness {
            youngs_modulus: property(setup, "youngs_modulus")?,
            poisson_ratio: property(setup, "poisson_ratio")?,
            thickness: thickness.clone(),
            shear_factor,
            free_strain,
            free_curvature,
        };
        let result = shell.add(&mut setup.problem, region, &stiffness);
        if active.buckles {
            shell.add_buckling(&mut setup.problem, region, &result.forces);
        }
        if let Some(motions) = active.motions {
            let density = property(setup, "density")?;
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
        results.push((part, all));
    }
    define_results(setup, results)?;
    if !active.is_skin {
        read_initial(setup, &active.displacement, initial)?;
    }
    load_shell(setup, active, &names)
}

/// Whether a part of a shell has the temperature of the model.
fn is_heated(setup: &Setup<'_>, heat: &Active<'_>, part: Part) -> bool {
    match part {
        Part::Domain(domain) => heat.domains.contains(&domain),
        Part::Boundary(boundary) => {
            let mut domains = heat.domains.iter();
            domains.any(|&domain| touches(setup, boundary, domain))
        }
    }
}

/// Defines names for the stresses, forces and moments of all parts.
fn define_results(setup: &mut Setup<'_>, parts: Vec<(Part, Vec<Expr>)>) -> Result<(), ModelError> {
    let axes = setup.axes();
    let mut names = ["von_mises", "von_mises_outside", "von_mises_inside"]
        .map(str::to_owned)
        .to_vec();
    for name in ["N", "M"] {
        for i in 0..9 {
            names.push(format!("{name}{}{}", axes[i / 3], axes[i % 3]));
        }
    }
    names.extend(axes.iter().map(|axis| format!("Q{axis}")));
    let mut on_domains = Vec::new();
    let mut on_boundaries = vec![Expr::constant(0.0); names.len()];
    for (part, values) in parts {
        match part {
            Part::Domain(domain) => on_domains.push((domain, values)),
            Part::Boundary(boundary) => {
                let share = Expr::symbol(Symbol::Boundary(boundary.0));
                for (total, value) in on_boundaries.iter_mut().zip(values) {
                    *total = &*total + &share * value;
                }
            }
        }
    }
    // Matrices are symmetric.
    let is_repeated = |index: usize| {
        let place = (index + 6) % 9;
        (3..21).contains(&index) && place / 3 > place % 3
    };
    if on_domains.is_empty() {
        // Solids may have quantities with the same names there.
        let named = names.iter().zip(on_boundaries).enumerate();
        for (_, (name, value)) in named.filter(|(index, _)| !is_repeated(*index)) {
            setup.define_on_boundaries(&format!("shell_{name}"), value);
        }
        return Ok(());
    }
    let results = setup.piecewise_vector(&on_domains);
    for (index, (name, value)) in names.iter().zip(&results).enumerate() {
        if !is_repeated(index) {
            setup.define(name, value.clone())?;
        }
        if index < 3 {
            setup.output(name, vec![value.clone()]);
        }
    }
    setup.output("force", results[3..12].to_vec());
    setup.output("moment", results[12..21].to_vec());
    Ok(())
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
        let message = "Study with \"end\", \"modes\" or \"frequency\" required";
        return Err(entry.error(message));
    };
    Ok(Some([moving, turning]))
}

/// Where a support acts.
enum Place {
    Boundary(BoundaryId),
    /// Where two boundaries meet.
    Edge([BoundaryId; 2]),
}

/// Finds the edges of a shell on boundaries, or the parts themselves, that a section means.
fn find_places(
    setup: &Setup<'_>,
    active: &ActiveShell<'_>,
    section: &Section,
    targets: &[BoundaryId],
) -> Result<Vec<Place>, ModelError> {
    let own = &active.displacement.boundaries;
    let mut places = Vec::new();
    for &target in targets {
        if own.is_empty() || own.contains(&target) {
            places.push(Place::Boundary(target));
            continue;
        }
        let edges = own.iter().map(|&part| [part, target]);
        let edges = edges.filter(|edge| setup.problem.share_edge(*edge));
        let count = places.len();
        places.extend(edges.map(Place::Edge));
        if places.len() == count {
            let name = &setup.problem.mesh().boundary_names()[target.0];
            let message = format!("Boundary \"{name}\" not adjacent to shell");
            return Err(ModelError::new(section.line, message));
        }
    }
    Ok(places)
}

/// Adds loads and supports.
fn load_shell(
    setup: &mut Setup<'_>,
    active: &ActiveShell<'_>,
    names: &Names,
) -> Result<(), ModelError> {
    let section = active.displacement.section;
    let displacement = active.displacement.field;
    let is_volume = !active.displacement.boundaries.is_empty();
    for part in active.parts_of_surface() {
        let region = part.region();
        for entry in part.find_all(setup, section, "load") {
            let load = entry.formulas(names, 3)?;
            add_force(&mut setup.problem, region, displacement, &load);
        }
        for entry in part.find_all(setup, section, "pressure") {
            let pressure = entry.formula(names)?;
            let load = [0, 1, 2].map(|i| -&pressure * Expr::normal(i));
            add_force(&mut setup.problem, region, displacement, &load);
        }
    }
    if is_volume {
        // Properties without use are fine, so that materials can be copied.
        let sections = setup.document.subsections("shell").chain([section]);
        for part in sections {
            for name in PROPERTIES {
                part.get(name);
            }
        }
    }
    for (part, target) in conditions(setup, "shell")? {
        let mut any = false;
        let is_part = match &target {
            Target::Domains(_) => true,
            Target::Boundaries(ids) => {
                let own = &active.displacement.boundaries;
                ids.iter().all(|id| own.contains(id))
            }
        };
        if is_part {
            let keys = ["thickness", "load", "pressure", "temperature_difference"];
            let mut keys = keys
                .into_iter()
                .chain(PROPERTIES.into_iter().filter(|_| is_volume));
            any = keys.any(|key| part.get(key).is_some());
        }
        let places = match &target {
            Target::Domains(_) if is_volume => {
                let message = "Shell in a volume model requires boundaries, not domains";
                return Err(ModelError::new(part.line, message));
            }
            Target::Domains(_) if any => continue,
            Target::Domains(_) => {
                let known = "thickness, load, pressure and temperature_difference";
                return Err(no_condition(part, known));
            }
            Target::Boundaries(ids) => find_places(setup, active, part, ids)?,
        };
        let fixed = || vec![Some(Expr::constant(0.0)); 3];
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
            let message = "Normal axis of symmetry plane required: x, y or z";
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
                        return Err(entry.error("Already prescribed by another entry"));
                    }
                    *given |= value.is_some();
                }
                support(setup, field, part, &places, &values)?;
            }
        }
        if is_volume {
            if !any {
                let known = "clamped, supported, symmetry, displacement and rotation, or for \
                             parts of the shell thickness, load, pressure, \
                             temperature_difference and properties of the material";
                return Err(no_condition(part, known));
            }
            continue;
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

/// Prescribes components of the displacement or rotation, except for those that are `None`.
fn support(
    setup: &mut Setup<'_>,
    active: &Active<'_>,
    section: &Section,
    places: &[Place],
    values: &[Option<Expr>],
) -> Result<(), ModelError> {
    for place in places {
        let edge = match *place {
            Place::Boundary(boundary) if active.boundaries.is_empty() => {
                prescribe(setup, active, section, &[boundary], values)?;
                continue;
            }
            Place::Boundary(boundary) => [boundary; 2],
            Place::Edge(edge) => edge,
        };
        for (component, value) in values.iter().enumerate() {
            if let Some(value) = value {
                let problem = &mut setup.problem;
                problem.constrain_edge(active.field, component, edge, value.clone());
            }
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
