//! Translation of a document into a problem.

use std::path::Path;
use std::sync::Arc;

use weakform_fem::{
    Element, Field, Measure, Passage, Problem, Region, disturbance, imaginary_unit, time,
};
use weakform_mesh::{BoundaryId, DomainId, Mesh, Meshes};
use weakform_physics::{LinearFlow, MovingDomains, Tensor, VolumeFlow, diagonal, turned};
use weakform_symbolic::{Expr, Symbol, sum};

use crate::ModelError;
use crate::contact::SlidingContact;
use crate::couplings::{Coupling, Owners};
use crate::dissipation::Dissipation;
use crate::document::{Document, Entry, Section};
use crate::energy::Material;
use crate::far_field::FarField;
use crate::formula::{Names, function_key, split_list};
use crate::functions::{argument, define_functions};
use crate::gas_mesh::{GasMesh, build_meshes, is_repeated};
use crate::needs::Notes;
use crate::physics::{Streamlines, TurbulenceStart};
use crate::port::Port;
use crate::streams::Stream;

/// Properties that materials may have.
pub(crate) const PROPERTIES: [&str; 62] = [
    "energy",
    "dissipation",
    "conductivity",
    "density",
    "heat_capacity",
    "latent_heat",
    "melting_range",
    "loss_factor",
    "mass_damping",
    "stiffness_damping",
    "youngs_modulus",
    "poisson_ratio",
    "mooney_rivlin",
    "yeoh",
    "bulk_modulus",
    "shear_modulus",
    "angle",
    "piezoelectric",
    "polarization",
    "yield_stress",
    "fatigue_strength",
    "ultimate_strength",
    "creep_rate",
    "relaxation_fractions",
    "relaxation_times",
    "expansion",
    "relative_permittivity",
    "electrical_conductivity",
    "ionic_conductivity",
    "transference_number",
    "thermodynamic_factor",
    "seebeck_coefficient",
    "relative_permeability",
    "loss_tangent",
    "viscosity",
    "sound_speed",
    "magnetization",
    "remanence",
    "remanence_direction",
    "hysteresis_loss",
    "lamination_thickness",
    "excess_loss",
    "permeability",
    "porosity",
    "tortuosity",
    "storage",
    "biot_coefficient",
    "fluid_density",
    "fluid_heat_capacity",
    "diffusivity",
    "band_gap",
    "electron_affinity",
    "conduction_states",
    "valence_states",
    "electron_mobility",
    "hole_mobility",
    "electron_lifetime",
    "hole_lifetime",
    "radiative_recombination",
    "auger_recombination",
    "refractive_index",
    "absorption",
];

/// Properties that must be larger than zero.
const POSITIVE: [&str; 13] = [
    "band_gap",
    "conduction_states",
    "valence_states",
    "electron_mobility",
    "hole_mobility",
    "electron_lifetime",
    "hole_lifetime",
    "youngs_modulus",
    "bulk_modulus",
    "sound_speed",
    "ionic_conductivity",
    "tortuosity",
    "refractive_index",
];

/// Properties that may be zero, but not less.
const NOT_NEGATIVE: [&str; 15] = [
    "hysteresis_loss",
    "lamination_thickness",
    "excess_loss",
    "conductivity",
    "density",
    "heat_capacity",
    "latent_heat",
    "yield_stress",
    "viscosity",
    "permeability",
    "porosity",
    "storage",
    "fluid_density",
    "fluid_heat_capacity",
    "diffusivity",
];

/// Complains about a constant value that a property cannot have.
///
/// The solution would otherwise grow without limits or not exist at all, which is hard
/// to understand.
pub(crate) fn check_property(entry: &Entry, value: &Expr) -> Result<(), ModelError> {
    let key = entry.key.as_str();
    let Some(value) = crate::formula::constant(value) else {
        return Ok(());
    };
    if POSITIVE.contains(&key) && value <= 0.0 {
        return Err(entry.error("Value > 0 required"));
    }
    if NOT_NEGATIVE.contains(&key) && value < 0.0 {
        return Err(entry.error("Value ≥ 0 required"));
    }
    if key == "poisson_ratio" && !(value > -1.0 && value < 0.5) {
        let message =
            "Valid range: -1 to 0.5; incompressible material: \"mooney_rivlin\", \"yeoh\"";
        return Err(entry.error(message));
    }
    Ok(())
}

/// A contact whose pressure has to be resolved by the mesh.
pub(crate) struct ContactCheck {
    /// The name of the section.
    pub name: String,
    pub pressure: Vec<(Region, Expr)>,
}

/// A value that must not become too large anywhere in a region.
pub(crate) struct Check {
    /// What is wrong otherwise.
    pub message: String,
    pub region: Region,
    pub value: Expr,
    pub limit: f64,
    /// Whether control volumes would help.
    pub is_for_volumes: bool,
}

/// The solution of an equation, or both parts of a complex one.
#[derive(Clone)]
pub(crate) struct MainField {
    /// The name of the section.
    pub physics: String,
    pub parts: Vec<Field>,
    /// Which errors matter.
    pub measure: Measure,
}

/// What a section below a physics applies to.
pub(crate) enum Target {
    Boundaries(Vec<BoundaryId>),
    Domains(Vec<DomainId>),
}

/// A thin layer of turbulent flow next to a wall, which resists heat.
pub(crate) struct WallLayer {
    pub boundary: BoundaryId,
    /// The domain of the fluid.
    pub domain: DomainId,
    /// The domain behind the wall that conducts heat, if there is one.
    pub outside: Option<DomainId>,
}

/// A problem under construction with everything needed to read further sections.
pub(crate) struct Setup<'a> {
    pub document: &'a Document,
    pub problem: Problem,
    /// The mesh of the gas if it has its own.
    pub gas_mesh: GasMesh,
    /// Reasons for the sizes of the mesh.
    pub mesh_notes: Vec<String>,
    /// The kinds of equations that were chosen automatically, with reasons.
    pub method_notes: Vec<String>,
    /// Names that only depend on position and time.
    pub given: Names,
    /// All names that are defined so far, including fields.
    pub names: Names,
    /// Global unknowns, which are also part of `names`.
    pub global_names: Names,
    /// Names that are only defined on boundaries.
    pub boundary_names: Names,
    /// Scalar unknowns by their name in formulas.
    pub unknowns: Vec<(String, Field, usize)>,
    pub main_fields: Vec<MainField>,
    /// Derived quantities that are written to result files.
    pub outputs: Vec<weakform_fem::Output>,
    /// Boundaries on the axis of an axisymmetric model.
    pub axis: Vec<BoundaryId>,
    /// Conditions for accurate solutions.
    pub checks: Vec<Check>,
    /// Substances that a flow carries through a domain.
    pub substances: Vec<(Field, DomainId)>,
    /// Initial values in single domains, which replace those for all.
    pub starts: Vec<(Field, DomainId, Expr)>,
    pub contacts: Vec<ContactCheck>,
    /// The surface from which waves far away follow.
    pub far_field: Option<Arc<FarField>>,
    /// Where known waves enter and leave.
    pub ports: Vec<Port>,
    /// The pressure on boundaries of a solid.
    pub contact_pressure: Option<Expr>,
    /// Boundaries of volumes that a shell covers.
    pub shell: Vec<BoundaryId>,
    /// Fields that oscillate in a study of natural frequencies.
    pub vibrating: Vec<Field>,
    /// Flows with linear elements, which treat forces differently.
    pub linear_flows: Vec<(DomainId, LinearFlow)>,
    /// Flows that control volumes describe, which also carry other quantities.
    pub volume_flows: Vec<(DomainId, VolumeFlow)>,
    /// Flows that carry linear fields.
    pub streamlines: Vec<Streamlines>,
    /// How the mesh moves if a section says so.
    pub mesh_displacement: Option<Field>,
    /// Where the mesh moves, and how much larger its cells are than initially.
    pub mesh_volume: Option<(Vec<DomainId>, Expr)>,
    /// Whether this is a study in time.
    pub is_transient: bool,
    /// Whether everything oscillates around a stationary solution.
    pub has_operating_point: bool,
    /// Whether the equations allow to approach a stationary solution step by step,
    /// see [`Problem::solve_gradually`].
    pub can_approach: bool,
    /// Whether solutions are found by raising loads, see [`Problem::solve_along_path`].
    pub has_path: bool,
    /// What the turbulence needs before the solution starts.
    pub turbulence: Vec<TurbulenceStart>,
    /// What conditions supply that are similar to prescribed values, per initial area.
    pub supplies: Vec<(Field, BoundaryId, Region, Expr)>,
    /// Unknowns that also depend on an inner coordinate.
    pub inner_unknowns: Vec<InnerUnknown>,
    /// Others, per current area, as if nothing moved.
    pub current_supplies: Vec<(Field, BoundaryId, Region, Expr)>,
    /// Where the temperature of a wall differs from that of the fluid next to it.
    pub wall_layers: Vec<WallLayer>,
    /// Particles and light.
    pub streams: Vec<Arc<Stream>>,
    /// What belongs to a single particle, by the name of its kind.
    pub particle_names: Vec<(String, Vec<(String, Expr)>)>,
    /// Boundaries of semiconductors with a voltage.
    pub terminals: Vec<BoundaryId>,
    /// The current between them.
    pub passage: Option<Passage>,
    /// Stresses of electric and magnetic fields.
    pub field_stresses: Vec<(DomainId, Tensor)>,
    /// The same on the outside of boundaries where fields continue without a mesh, with the
    /// domain inside.
    pub outer_stresses: Vec<(BoundaryId, DomainId, Tensor)>,
    /// Boundaries on which a field has a single value, which is not known.
    pub conductors: Vec<(Field, Vec<BoundaryId>)>,
    /// Terms for the initial shape that are added last.
    pub final_terms: Vec<(Region, Field, Expr)>,
    /// Solids that slide on each other by any distance.
    pub sliding: Vec<SlidingContact>,
    /// Domains whose shape changes.
    pub shapes: MovingDomains,
    /// The fraction of the first one of two fluids.
    pub phase: Option<Field>,
    /// The melted fraction in domains that can melt.
    pub melting: Vec<(DomainId, Field)>,
    pub owners: Owners,
    pub couplings: Vec<Coupling>,
    /// Which properties of materials the physics need.
    pub notes: Notes,
    /// Materials whose equations follow from an energy.
    pub energies: Vec<Material>,
    /// The potential of an electric field without currents.
    pub electrostatic: Option<Field>,
    /// Materials whose losses follow from a single formula.
    pub dissipations: Vec<Dissipation>,
    /// Fields that follow from all others at the start of a study in time.
    pub following: Vec<Field>,
}

/// Names of the coordinates.
pub(crate) fn axis_names(is_axisymmetric: bool) -> &'static [&'static str] {
    if is_axisymmetric {
        &["r", "z"]
    } else {
        &["x", "y", "z"]
    }
}

/// Whether everything oscillates around a stationary solution.
pub(crate) fn has_operating_point(document: &Document) -> Result<bool, ModelError> {
    let study = document.section("study");
    let Some((study, entry)) = study.and_then(|s| s.get("operating_point").map(|e| (s, e))) else {
        return Ok(false);
    };
    entry.switch()?;
    if study.get("frequency").is_none() {
        return Err(entry.error("\"frequency\" required"));
    }
    Ok(true)
}

/// The names that may be used where nothing else is known: axes, time and parameters.
pub(crate) fn read_parameters(
    document: &Document,
    overrides: &[(String, f64)],
) -> Result<Names, ModelError> {
    let mut given = Names::new();
    let study = document.section("study");
    let has_frequency = study.is_some_and(|study| study.get("frequency").is_some());
    if has_frequency {
        // All quantities are complex amplitudes.
        given.insert("i".to_owned(), imaginary_unit());
    } else {
        given.insert("t".to_owned(), time());
    }
    // Only studies with a frequency contain oscillating parts, and only an operating point
    // tells them from constant ones.
    let share = match has_frequency {
        true if has_operating_point(document)? => disturbance(),
        true => 1.0.into(),
        false => 0.0.into(),
    };
    let amplitude = Expr::symbol(argument(0));
    given.insert(function_key("oscillating", 1), amplitude * share);
    let geometry = document.section("geometry");
    let is_axisymmetric = geometry.is_some_and(|section| section.get("axisymmetric").is_some());
    for (axis, name) in axis_names(is_axisymmetric).iter().enumerate() {
        given.insert((*name).to_owned(), Expr::coordinate(axis));
    }
    let mut unused: Vec<&str> = overrides.iter().map(|(name, _)| name.as_str()).collect();
    if let Some(section) = document.section("parameters") {
        for entry in section.all() {
            if given.contains_key(&entry.key) || entry.key == "pi" {
                return Err(entry.error("Duplicate name"));
            }
            check_name(entry)?;
            let replaced = overrides.iter().rfind(|(name, _)| *name == entry.key);
            unused.retain(|name| *name != entry.key);
            let value = match replaced {
                Some((_, value)) => Expr::constant(*value),
                None => entry.formula(&given)?,
            };
            if crate::formula::independent_value(&value).is_some_and(|value| !value.is_finite()) {
                let message = "No finite value; check for division by zero or invalid arguments";
                return Err(entry.error(message));
            }
            given.insert(entry.key.clone(), value);
        }
    }
    if let Some(name) = unused.first() {
        let message = format!("Unknown parameter \"{name}\"");
        return Err(ModelError::general(message));
    }
    Ok(given)
}

/// Parameters that can be evaluated, for a model with mistakes.
pub(crate) fn read_valid_parameters(document: &Document) -> Names {
    let mut names = Names::new();
    if let Some(section) = document.section("parameters") {
        for entry in &section.entries {
            if let Ok(value) = entry.formula(&names) {
                names.insert(entry.key.clone(), value);
            }
        }
    }
    names
}

/// The values of all parameters that are numbers.
pub fn parameter_values(text: &str) -> Vec<(String, f64)> {
    let Ok(document) = Document::parse(text) else {
        return Vec::new();
    };
    let names = read_valid_parameters(&document);
    let entries = document.section("parameters").map(|s| s.entries.iter());
    let values = entries.into_iter().flatten().filter_map(|entry| {
        let value = crate::formula::constant(names.get(&entry.key)?)?;
        Some((entry.key.clone(), value))
    });
    values.collect()
}

fn ambiguous(name: &str) -> ModelError {
    ModelError::general(format!("Ambiguous name \"{name}\"; rename the parameter"))
}

impl<'a> Setup<'a> {
    pub fn new(
        document: &'a Document,
        overrides: &[(String, f64)],
        (directory, meshes): (&Path, &Meshes),
        refined: Option<Mesh>,
    ) -> Result<Self, ModelError> {
        let axisymmetric = match document
            .section("geometry")
            .and_then(|s| s.get("axisymmetric"))
        {
            Some(entry) => {
                entry.switch()?;
                Some(entry)
            }
            None => None,
        };
        let mut given = read_parameters(document, overrides)?;
        let mut mesh_notes = Vec::new();
        let mut mesh = match refined {
            Some(mesh) => mesh,
            None => build_meshes(document, &given, (directory, meshes), &mut mesh_notes)?,
        };
        let gas_mesh = GasMesh::find(&mesh);
        let mut axis = Vec::new();
        if let Some(entry) = axisymmetric {
            if mesh.dimension() != 2 {
                return Err(entry.error("Rectangle or sketch required"));
            }
            let radii = mesh.vertices().iter().map(|vertex| vertex[0]);
            let largest = radii.fold(0.0, f64::max);
            mesh.flatten(0, 1e-9 * largest);
            if mesh.vertices().iter().any(|v| v[0] < 0.0) {
                return Err(entry.error("Radius r ≥ 0 required"));
            }
            axis = (0..mesh.boundary_names().len())
                .map(BoundaryId)
                .filter(|&id| {
                    let mut facets = mesh.boundary_facets().iter().filter(|f| f.boundary == id);
                    facets.all(|facet| {
                        let vertices = mesh.cell_vertices(facet.cell);
                        weakform_mesh::facet_vertices(2, facet.facet)
                            .iter()
                            .all(|&v| mesh.vertices()[vertices[v]][0] == 0.0)
                    })
                })
                .collect();
        }
        let mut problem = if axisymmetric.is_some() {
            Problem::axisymmetric(mesh)
        } else {
            Problem::new(mesh)
        };
        if document.subsections("state").next().is_some() {
            problem.use_all_points();
        }
        gas_mesh.declare(&mut problem);
        for name in axis_names(axisymmetric.is_some())
            .iter()
            .skip(problem.dimension())
        {
            given.remove(*name);
        }
        define_functions(document, &mut given, directory)?;
        let setup = Setup {
            document,
            problem,
            gas_mesh,
            mesh_notes,
            method_notes: Vec::new(),
            names: given.clone(),
            given,
            boundary_names: Names::new(),
            global_names: Names::new(),
            unknowns: Vec::new(),
            main_fields: Vec::new(),
            outputs: Vec::new(),
            axis,
            checks: Vec::new(),
            substances: Vec::new(),
            starts: Vec::new(),
            contacts: Vec::new(),
            far_field: None,
            ports: Vec::new(),
            contact_pressure: None,
            shell: Vec::new(),
            vibrating: Vec::new(),
            linear_flows: Vec::new(),
            volume_flows: Vec::new(),
            streamlines: Vec::new(),
            is_transient: false,
            has_operating_point: has_operating_point(document)?,
            can_approach: false,
            has_path: false,
            mesh_displacement: None,
            mesh_volume: None,
            turbulence: Vec::new(),
            supplies: Vec::new(),
            inner_unknowns: Vec::new(),
            current_supplies: Vec::new(),
            wall_layers: Vec::new(),
            sliding: Vec::new(),
            streams: Vec::new(),
            particle_names: Vec::new(),
            terminals: Vec::new(),
            passage: None,
            field_stresses: Vec::new(),
            outer_stresses: Vec::new(),
            conductors: Vec::new(),
            final_terms: Vec::new(),
            shapes: MovingDomains::default(),
            phase: None,
            melting: Vec::new(),
            owners: Owners::default(),
            couplings: Vec::new(),
            notes: Notes::default(),
            energies: Vec::new(),
            dissipations: Vec::new(),
            electrostatic: None,
            following: Vec::new(),
        };
        setup.check_materials()?;
        Ok(setup)
    }

    pub fn axes(&self) -> &'static [&'static str] {
        &axis_names(self.is_axisymmetric())[..self.problem.dimension()]
    }

    /// All domains, without those that only repeat the place of others.
    pub fn all_domains(&self) -> Vec<DomainId> {
        let all = (0..self.problem.mesh().domain_names().len()).map(DomainId);
        all.filter(|&domain| self.gas_mesh.original(domain) == domain)
            .collect()
    }

    /// Whether some domains are all that the mesh consists of.
    pub fn is_everywhere(&self, domains: &[DomainId]) -> bool {
        domains.len() == self.problem.mesh().domain_names().len()
    }

    /// Defines a name for formulas that follow.
    pub fn define(&mut self, name: &str, value: Expr) -> Result<(), ModelError> {
        match self.names.insert(name.to_owned(), value) {
            Some(_) => Err(ambiguous(name)),
            None => Ok(()),
        }
    }

    /// Defines a name that may have another meaning in other domains already, but not in the
    /// parameters.
    pub fn define_in(
        &mut self,
        domains: &[DomainId],
        name: &str,
        value: Expr,
    ) -> Result<(), ModelError> {
        if self.given.contains_key(name) {
            return Err(ambiguous(name));
        }
        let value = match self.names.get(name) {
            Some(other) => self.either(domains, &value, other),
            None => value,
        };
        self.names.insert(name.to_owned(), value);
        Ok(())
    }

    /// Adds results that other domains may have with the same name already.
    pub fn output_in(&mut self, domains: &[DomainId], name: &str, components: Vec<Expr>) {
        let index = self.outputs.iter().position(|output| output.name == name);
        let Some(index) = index else {
            self.output(name, components);
            return;
        };
        let others = std::mem::take(&mut self.outputs[index].components);
        let pairs = components.iter().zip(&others);
        let components = pairs.map(|(own, other)| self.either(domains, own, other));
        self.outputs[index].components = components.collect();
    }

    /// One value in some domains and another one everywhere else.
    pub fn either(&self, domains: &[DomainId], value: &Expr, other: &Expr) -> Expr {
        let share = share_of(domains);
        &share * value + (1.0 - &share) * other
    }

    /// Defines one name per axis, such as `vx` and `vy`.
    pub fn define_vector(&mut self, prefix: &str, values: &[Expr]) -> Result<(), ModelError> {
        for (axis, value) in self.axes().iter().zip(values) {
            self.define(&format!("{prefix}{axis}"), value.clone())?;
        }
        Ok(())
    }

    /// Makes a component of a field and its derivatives available to formulas.
    pub fn define_unknown(
        &mut self,
        name: &str,
        field: Field,
        component: usize,
    ) -> Result<(), ModelError> {
        self.define(name, field.value(component))?;
        for (index, axis) in self.axes().iter().enumerate() {
            self.define(
                &format!("{name}_{axis}"),
                field.derivative(component, index),
            )?;
        }
        self.unknowns.push((name.to_owned(), field, component));
        Ok(())
    }

    pub fn output(&mut self, name: &str, components: Vec<Expr>) {
        self.outputs.push(weakform_fem::Output {
            name: name.to_owned(),
            components,
        });
    }

    /// The domains in which a physics is active.
    pub fn active_domains(&self, section: &Section) -> Result<Vec<DomainId>, ModelError> {
        match section.get("domains") {
            None => Ok(self.all_domains()),
            // Materials can wait for their use.
            Some(entry) if entry.value.is_empty() && section.path[0] == "material" => {
                Ok(Vec::new())
            }
            Some(entry) => self.domain_list(entry),
        }
    }

    pub fn domain_list(&self, entry: &Entry) -> Result<Vec<DomainId>, ModelError> {
        split_list(&entry.value)
            .into_iter()
            .map(|name| {
                let mesh = self.problem.mesh();
                mesh.domain(name)
                    .ok_or_else(|| entry.error(unknown("domain", name, mesh.domain_names())))
            })
            .collect()
    }

    pub fn boundary_list(&self, entry: &Entry) -> Result<Vec<BoundaryId>, ModelError> {
        let mesh = self.problem.mesh();
        let names = split_list(&entry.value).into_iter();
        names
            .map(|name| {
                let id = mesh.boundary(name);
                id.ok_or_else(|| entry.error(unknown("boundary", name, mesh.boundary_names())))
            })
            .collect()
    }

    pub fn is_axisymmetric(&self) -> bool {
        self.problem.coordinates() == weakform_fem::Coordinates::Axisymmetric
    }

    /// Finds out what a section such as `[heat.left]` applies to.
    pub fn target(&self, section: &Section) -> Result<Target, ModelError> {
        let mesh = self.problem.mesh();
        match (section.get("boundaries"), section.get("domains")) {
            (Some(_), Some(entry)) => {
                Err(entry.error("\"boundaries\" and \"domains\" are mutually exclusive"))
            }
            (None, Some(entry)) => self.domain_list(entry).map(Target::Domains),
            (Some(entry), None) => self.boundary_list(entry).map(Target::Boundaries),
            (None, None) => {
                let name = section.path.last().expect("a section has a name");
                if let Some(id) = mesh.boundary(name) {
                    return Ok(Target::Boundaries(vec![id]));
                }
                if let Some(id) = mesh.domain(name) {
                    return Ok(Target::Domains(vec![id]));
                }
                let names = [mesh.boundary_names(), mesh.domain_names()].concat();
                let message = unknown("boundary or domain", name, &names);
                Err(ModelError::new(section.line, message))
            }
        }
    }

    /// Regions that cover a boundary once, seen from the given domains.
    pub fn sides(
        &self,
        line: usize,
        boundary: BoundaryId,
        domains: &[DomainId],
    ) -> Result<Vec<Region>, ModelError> {
        let mesh = self.problem.mesh();
        let (mut all_first, mut any_both) = (true, false);
        let mut touching: Vec<DomainId> = Vec::new();
        for facet in mesh
            .boundary_facets()
            .iter()
            .filter(|f| f.boundary == boundary)
        {
            let sides: Vec<DomainId> = mesh
                .facet_sides(facet)
                .map(|(cell, _)| mesh.cell_domain(cell))
                .collect();
            all_first &= domains.contains(&sides[0]);
            any_both |= sides.len() == 2 && sides.iter().all(|side| domains.contains(side));
            for side in sides {
                if domains.contains(&side) && !touching.contains(&side) {
                    touching.push(side);
                }
            }
        }
        let name = &mesh.boundary_names()[boundary.0];
        if touching.is_empty() {
            let message = format!("Boundary \"{name}\" not adjacent to a domain with this physics");
            return Err(ModelError::new(line, message));
        }
        if all_first {
            return Ok(vec![Region::Boundary(boundary)]);
        }
        if any_both {
            let message = format!(
                "Boundary \"{name}\": partly interior, partly exterior; separate names required"
            );
            return Err(ModelError::new(line, message));
        }
        Ok(touching
            .into_iter()
            .map(|domain| Region::Side(boundary, domain))
            .collect())
    }

    /// Like [`Setup::sides`], but with the temperature of the wall instead of that of
    /// turbulent flow next to it.
    pub fn wall_sides(
        &self,
        line: usize,
        boundary: BoundaryId,
        domains: &[DomainId],
    ) -> Result<Vec<Region>, ModelError> {
        let mut layers = self.wall_layers.iter();
        let Some(layer) = layers.find(|layer| layer.boundary == boundary) else {
            return self.sides(line, boundary, domains);
        };
        match layer.outside {
            Some(outside) => Ok(vec![Region::Side(boundary, outside)]),
            None => {
                let name = &self.problem.mesh().boundary_names()[boundary.0];
                let message = format!(
                    "Boundary \"{name}\" next to turbulent flow: [heat] required in a domain behind it"
                );
                Err(ModelError::new(line, message))
            }
        }
    }

    /// The regions on which a load acts, and the names its formulas may use.
    pub fn load_regions(
        &self,
        section: &Section,
        target: &Target,
        domains: &[DomainId],
    ) -> Result<(Vec<Region>, Names), ModelError> {
        let mut names = self.names.clone();
        match target {
            Target::Domains(targets) => {
                if let Some(other) = targets.iter().find(|id| !domains.contains(id)) {
                    let name = &self.problem.mesh().domain_names()[other.0];
                    let message = format!("Physics not active in \"{name}\"");
                    return Err(ModelError::new(section.line, message));
                }
                Ok((
                    targets.iter().map(|&id| Region::Domain(id)).collect(),
                    names,
                ))
            }
            Target::Boundaries(targets) => {
                self.define_normal(&mut names);
                let mut regions = Vec::new();
                for &boundary in targets {
                    regions.extend(self.sides(section.line, boundary, domains)?);
                }
                Ok((regions, names))
            }
        }
    }

    pub fn define_normal(&self, names: &mut Names) {
        for (index, axis) in self.axes().iter().enumerate() {
            names.insert(format!("n{axis}"), Expr::normal(index));
        }
        for (name, value) in &self.boundary_names {
            names.insert(name.clone(), value.clone());
        }
    }

    /// Defines a name that has no meaning inside of domains.
    pub fn define_on_boundaries(&mut self, name: &str, value: Expr) {
        self.boundary_names.insert(name.to_owned(), value);
    }

    fn materials(&self) -> impl Iterator<Item = &'a Section> {
        self.document.subsections("material")
    }

    fn check_materials(&self) -> Result<(), ModelError> {
        let mut described: Vec<DomainId> = Vec::new();
        for section in self.materials() {
            for domain in self.active_domains(section)? {
                if described.contains(&domain) {
                    let name = &self.problem.mesh().domain_names()[domain.0];
                    let message = format!("Domain \"{name}\": duplicate material");
                    return Err(ModelError::new(section.line, message));
                }
                described.push(domain);
            }
            // Properties without use are fine, so that materials can be copied.
            for entry in section.all().filter(|entry| entry.key != "domains") {
                if !PROPERTIES.contains(&entry.key.as_str()) {
                    let known = PROPERTIES.join(", ");
                    return Err(entry.error(format!("Unknown property; available: {known}")));
                }
            }
        }
        Ok(())
    }

    /// The material in a domain.
    pub fn material(&self, domain: DomainId) -> Result<Option<&'a Section>, ModelError> {
        for section in self.materials() {
            if self.active_domains(section)?.contains(&domain) {
                return Ok(Some(section));
            }
        }
        Ok(None)
    }

    /// A property as it is given. That it was asked for is noted.
    pub fn property_entry(
        &self,
        domain: DomainId,
        name: &str,
    ) -> Result<Option<&'a Entry>, ModelError> {
        let domain = self.gas_mesh.original(domain);
        let section = self.material(domain)?;
        let entry = section.and_then(|section| section.get(name));
        self.notes.add(domain, name, entry.is_some(), false);
        Ok(entry)
    }

    /// Whether the material in a domain has a property.
    pub fn has_property(&self, domain: DomainId, name: &str) -> Result<bool, ModelError> {
        Ok(self.property_entry(domain, name)?.is_some())
    }

    /// A property of the material in a domain, if it is given.
    pub fn optional_property(
        &self,
        domain: DomainId,
        name: &str,
    ) -> Result<Option<Expr>, ModelError> {
        self.property_entry(domain, name)?
            .map(|entry| {
                let value = entry.formula(&self.names)?;
                check_property(entry, &value)?;
                Ok(self.limited(&value))
            })
            .transpose()
    }

    /// A property of the material in a domain that the model cannot do without.
    ///
    /// If it is missing, another value takes its place for the moment, so that all that are
    /// missing can be found, see [`Setup::missing_properties`].
    pub fn property(&self, domain: DomainId, name: &str) -> Result<Expr, ModelError> {
        /// Valid for every property, also for Poisson's ratio.
        const ANY: f64 = 0.25;
        let value = self.optional_property(domain, name)?;
        let domain = self.gas_mesh.original(domain);
        self.notes.add(domain, name, value.is_some(), true);
        Ok(value.unwrap_or_else(|| ANY.into()))
    }

    fn values(&self, entry: &Entry, count: usize) -> Result<Vec<Expr>, ModelError> {
        let values = entry.formulas(&self.names, count)?;
        for value in &values {
            check_property(entry, value)?;
        }
        Ok(values.iter().map(|value| self.limited(value)).collect())
    }

    /// A property for a fraction of the phases that is between 0 and 1.
    ///
    /// The fraction exceeds these limits slightly, which must not lead to a negative
    /// density or viscosity.
    fn limited(&self, value: &Expr) -> Expr {
        let Some(phase) = self.phase else {
            return value.clone();
        };
        let symbol = Symbol::Field(phase.value_slot(0));
        value.substitute(&|other| {
            let limited = || phase.value(0).max(&0.0.into()).min(&1.0.into());
            (other == symbol).then(limited)
        })
    }

    /// The error for a property without which the equations cannot be continued.
    pub fn missing_property(&self, domain: DomainId, name: &str) -> ModelError {
        self.notes
            .add(self.gas_mesh.original(domain), name, false, true);
        let domain = &self.problem.mesh().domain_names()[domain.0];
        ModelError::general(format!(
            "Domain \"{domain}\": material property \"{name}\" missing"
        ))
    }

    /// A property with one component per axis.
    pub fn vector_property(
        &self,
        domain: DomainId,
        name: &str,
        count: usize,
    ) -> Result<Option<Vec<Expr>>, ModelError> {
        self.property_entry(domain, name)?
            .map(|entry| self.values(entry, count))
            .transpose()
    }

    /// Whether a property is given as a list of values.
    pub fn is_list(&self, domain: DomainId, name: &str) -> Result<bool, ModelError> {
        let entry = self.property_entry(domain, name)?;
        Ok(entry.is_some_and(|entry| split_list(&entry.value).len() > 1))
    }

    /// The angle in radians by which the axes of a material are turned.
    pub fn material_angle(&self, domain: DomainId) -> Result<Option<Expr>, ModelError> {
        let Some(entry) = self.property_entry(domain, "angle")? else {
            return Ok(None);
        };
        if self.problem.dimension() == 1 {
            return Err(entry.error("2D or 3D model required"));
        }
        Ok(Some(
            entry.formula(&self.names)? * (std::f64::consts::PI / 180.0),
        ))
    }

    /// A vector that is given with three components or those of the model.
    pub fn direction(&self, domain: DomainId, name: &str) -> Result<[Expr; 3], ModelError> {
        let entry = self.property_entry(domain, name)?;
        let entry = entry.ok_or_else(|| self.missing_property(domain, name))?;
        let count = split_list(&entry.value).len();
        let count = if count == self.problem.dimension() {
            count
        } else {
            3
        };
        let mut values = self.values(entry, count)?;
        values.resize(3, 0.0.into());
        Ok(std::array::from_fn(|i| values[i].clone()))
    }

    /// A property, or that along the first axis if it depends on the direction.
    pub fn first_value(&self, domain: DomainId, name: &str) -> Result<Expr, ModelError> {
        match self.property_entry(domain, name)? {
            Some(entry) => {
                let count = split_list(&entry.value).len();
                Ok(self.values(entry, count)?.swap_remove(0))
            }
            None => self.property(domain, name),
        }
    }

    /// The product of a vector and a property that may depend on the direction.
    ///
    /// Three values belong to the axes of the material; the last one can be left
    /// out in two dimensions.
    pub fn directional_product(
        &self,
        domain: DomainId,
        name: &str,
        vector: &[Expr],
    ) -> Result<Vec<Expr>, ModelError> {
        let entry = self.property_entry(domain, name)?;
        let count = entry.map_or(1, |entry| split_list(&entry.value).len());
        if count == 1 {
            let value = self.property(domain, name)?;
            return Ok(vector.iter().map(|v| &value * v).collect());
        }
        let count = if count == self.problem.dimension() {
            count
        } else {
            3
        };
        let mut values = self.list_property(domain, name, count)?;
        values.resize(3, 0.0.into());
        let mut tensor = diagonal(std::array::from_fn(|i| values[i].clone()));
        if let Some(angle) = self.material_angle(domain)? {
            tensor = turned(&tensor, &-angle);
        }
        let rows = tensor.iter().take(vector.len());
        Ok(rows
            .map(|row| sum(row.iter().zip(vector).map(|(a, b)| a * b)))
            .collect())
    }

    /// A property with one value for each of several things, or one for all.
    pub fn list_property(
        &self,
        domain: DomainId,
        name: &str,
        count: usize,
    ) -> Result<Vec<Expr>, ModelError> {
        match self.property_entry(domain, name)? {
            Some(entry) if split_list(&entry.value).len() > 1 => self.values(entry, count),
            _ => Ok(vec![self.property(domain, name)?; count]),
        }
    }

    /// Combines quantities that are defined separately in each domain.
    ///
    /// The result is zero in domains that are not listed.
    pub fn piecewise(&self, parts: &[(DomainId, Expr)]) -> Expr {
        if let [(_, value)] = parts
            && self.problem.mesh().domain_names().len() == 1
        {
            return value.clone();
        }
        sum(parts
            .iter()
            .map(|(domain, value)| Expr::symbol(Symbol::Domain(domain.0)) * value))
    }

    /// Where a domain stores the quantity that a field describes.
    pub fn stores(&self, domain: DomainId, field: Field) -> Region {
        let mut flows = self.volume_flows.iter();
        match flows.find(|(other, _)| *other == domain) {
            Some((_, flow)) if self.problem.element(field) == Element::Linear => flow.stores(),
            _ => Region::Domain(domain),
        }
    }

    /// The velocity of the mesh in a domain through which material can move, or nothing if
    /// it stays in place.
    pub fn mesh_motion(&self, domain: DomainId) -> Vec<Expr> {
        let mut meshes = self.shapes.displacements();
        let Some((_, displacement)) = meshes.find(|(other, _)| *other == domain) else {
            return Vec::new();
        };
        let axes = 0..self.problem.dimension();
        axes.map(|axis| displacement.rate(axis)).collect()
    }

    /// Combines vectors that are defined separately in each domain.
    pub fn piecewise_vector(&self, parts: &[(DomainId, Vec<Expr>)]) -> Vec<Expr> {
        let count = parts.first().map_or(0, |(_, values)| values.len());
        (0..count)
            .map(|i| {
                let component: Vec<(DomainId, Expr)> = parts
                    .iter()
                    .map(|(domain, values)| (*domain, values[i].clone()))
                    .collect();
                self.piecewise(&component)
            })
            .collect()
    }
}

/// An unknown that also depends on an inner coordinate.
pub(crate) struct InnerUnknown {
    pub name: String,
    pub field: Field,
    pub component_count: usize,
    /// The size of the range of the coordinate, by which its equations are divided.
    pub size: f64,
    /// Whether it may jump between cells, so that no value is prescribed exactly.
    pub is_carried: bool,
}

/// One in some domains and zero in others.
pub(crate) fn share_of(domains: &[DomainId]) -> Expr {
    sum(domains.iter().map(|id| Expr::symbol(Symbol::Domain(id.0))))
}

/// The length of a vector, with a derivative that is defined at zero.
pub(crate) fn magnitude(components: &[Expr]) -> Expr {
    const FLOOR: f64 = 1e-40;
    (sum(components.iter().map(|c| c.pow(2.0))) + FLOOR).sqrt()
}

/// Parses a list in which components may be `free`.
pub(crate) fn components(
    entry: &Entry,
    names: &Names,
    count: usize,
) -> Result<Vec<Option<Expr>>, ModelError> {
    let parts = split_list(&entry.value);
    if parts.len() != count {
        return Err(entry.error(format!("{count} comma-separated values required")));
    }
    parts
        .into_iter()
        .map(|part| match part {
            "free" => Ok(None),
            _ => crate::formula::parse(part, names)
                .map(Some)
                .map_err(|message| entry.error(message)),
        })
        .collect()
}

pub(crate) fn unknown(kind: &str, name: &str, available: &[String]) -> String {
    let available = available.iter().filter(|name| !is_repeated(name));
    let available: Vec<&str> = available.map(String::as_str).collect();
    let available = available.join(", ");
    format!("Unknown {kind} \"{name}\"; available: {available}")
}

/// Whether formulas can refer to a name.
pub(crate) fn is_name(name: &str) -> bool {
    let starts_well = name.starts_with(|c: char| c.is_alphabetic() || c == '_');
    starts_well && name.chars().all(|c| c.is_alphanumeric() || c == '_')
}

/// Checks that a name can be used in formulas.
pub(crate) fn check_name(entry: &Entry) -> Result<(), ModelError> {
    if is_name(&entry.key) {
        Ok(())
    } else {
        Err(entry.error("Invalid name; allowed: letters, digits, underscore"))
    }
}
