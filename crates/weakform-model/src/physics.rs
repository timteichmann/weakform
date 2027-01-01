//! The physics that sections of a model file add to a problem.

use std::collections::HashSet;
use std::f64::consts::{PI, TAU};
use std::sync::Arc;

use weakform_fem::{
    Amplitude, Coordinates, Element, Error, Field, Measure, Problem, Region, State, approaching,
    cell_size, corner_slope, imaginary_unit,
};
use weakform_mesh::{BoundaryId, DomainId, Point, facet_vertices};
use weakform_physics::*;
use weakform_symbolic::{Expr, Symbol, sum};

use crate::bolt::{Bolt, create_bolts};
use crate::coil::{Coil, create_coils};
use crate::contact::{Stiff, add_barrier, find_sliding, read_contact};
use crate::core_loss::{Change, core_loss, is_laminated};
use crate::couplings::find_couplings;
use crate::dissipation::create_dissipations;
use crate::document::{Entry, Section};
use crate::electrolyte::{Surroundings, add_electrolyte, create_electrolyte};
use crate::energy::{self, create_energies};
use crate::equation::{add_equations, create_equations};
use crate::exterior::{DISTANT, Space, create_exterior};
use crate::fatigue::add_fatigue;
use crate::film::{Fields, add_films};
use crate::formula::{constant, split_list};
use crate::gas::{GasFlow, GasNeighbors, add_gas, create_gas};
use crate::gas_mesh::connect_meshes;
use crate::global::{add_globals, create_globals};
use crate::inelastic::{Inelastic, Law, create_inelastic};
use crate::inner::create_inners;
use crate::medium::{add_media, create_media};
use crate::mixture::add_mixture;
use crate::moving_mesh::{add_moving_mesh, convert_names, create_moving_mesh};
use crate::particles::{Feelings, add_particles, create_particles};
use crate::periodic::periodic_pairs;
use crate::periodic::{add_periodic_boundaries, total_area};
use crate::phases::{Partners, add_phases, create_phases, evaporates};
use crate::plate::{add_plate, create_plate};
use crate::plot::extent;
use crate::porous::{add_porous, balanced_density, biot_coefficient, create_porous, without_pores};
use crate::pulses::{add_pulses, create_pulses};
use crate::radiation::add_surface_radiation;
use crate::rays::{add_rays, create_rays};
use crate::remote::{Remote, create_remotes};
use crate::rotation::create_joints;
use crate::semiconductor::{add_semiconductor, create_semiconductor};
use crate::setup::{Check, MainField, Setup, Target, components, magnitude};
use crate::shell::{ActiveShell, add_shell, check_surface, create_shell, define_surface_normal};
use crate::species::{Drift, add_species, create_species};
use crate::state::{add_states, create_states, define_strains};
use crate::streams::follow_in_time;
use crate::time_scale::apply_time_scales;
use crate::waves::{add_waves, create_waves};
use crate::{ModelError, failed};

/// Changes of the velocity of a fluid that enters, compared to the velocity.
const INCOMING_INTENSITY: f64 = 0.02;
/// Viscosity in the turbulence model of a fluid that enters, compared to its own.
pub(crate) const INCOMING_TURBULENCE: f64 = 3.0;
/// Turbulence spreads heat a little faster than momentum.
pub(crate) const TURBULENT_PRANDTL_NUMBER: f64 = 0.9;
/// Transport through a cell compared to diffusion above which a solution with
/// sharp changes may oscillate visibly. Own estimate.
const LARGEST_TRANSPORT_RATIO: f64 = 50.0;

/// A physics that is part of the model, with its unknowns.
pub(crate) struct Active<'a> {
    pub section: &'a Section,
    pub domains: Vec<DomainId>,
    /// Boundaries on which it is active as well, as shells are.
    pub boundaries: Vec<BoundaryId>,
    pub field: Field,
}

/// A fluid that carries things along.
pub(crate) struct Stream {
    pub domain: DomainId,
    pub velocity: Vec<Expr>,
    /// Whether it flows through the pores of a material.
    pub is_seeping: bool,
}

struct Flow<'a> {
    velocity: Active<'a>,
    pressure: Field,
    turbulence: Option<Turbulence>,
    /// The velocity around the axis.
    swirl: Option<Swirl>,
    /// Whether control volumes describe it instead of elements.
    has_volumes: bool,
}

struct Electric<'a> {
    potential: Active<'a>,
    /// Whether currents flow, rather than charges being at rest.
    is_conducting: bool,
}

struct Magnetic<'a> {
    /// The field, or its real and imaginary part if it oscillates.
    parts: Vec<MagneticPart<'a>>,
    /// Set if the field oscillates fast compared to everything else.
    angular_frequency: Option<f64>,
    coils: Vec<Coil<'a>>,
    /// Where the field continues after a rotation.
    joints: Vec<Joint>,
}

struct MagneticPart<'a> {
    potential: Active<'a>,
    gauge: Option<Field>,
}

/// All moving fluids of a model.
#[derive(Default)]
pub(crate) struct Fluids {
    streams: Vec<Stream>,
    /// Kinematic viscosities that turbulence adds.
    turbulent: Vec<(DomainId, Expr)>,
    /// Walls next to turbulent flow.
    walls: Vec<Wall>,
}

/// A wall with a thin layer of turbulent flow that the mesh does not contain.
struct Wall {
    boundary: BoundaryId,
    domain: DomainId,
    turbulence: Turbulence,
    velocity: Field,
    motion: Vec<Expr>,
}

impl Fluids {
    pub fn stream(&self, domain: DomainId) -> Option<&Stream> {
        self.streams.iter().find(|stream| stream.domain == domain)
    }

    pub fn eddy_viscosity(&self, domain: DomainId) -> Option<&Expr> {
        let mut found = self.turbulent.iter().filter(|(id, _)| *id == domain);
        found.next().map(|(_, viscosity)| viscosity)
    }
}

/// What is computed, which decides on the terms that the physics add.
#[derive(Clone, Copy)]
pub(crate) enum StudyKind {
    Stationary,
    Transient,
    /// Natural frequencies.
    Modes,
    /// Loads at which a structure buckles.
    Buckling,
    /// Oscillations with an angular frequency.
    Harmonic(f64),
}

impl StudyKind {
    /// Whether time derivatives matter.
    fn has_rates(self) -> bool {
        matches!(self, StudyKind::Transient | StudyKind::Harmonic(_))
    }
}

/// Initial values: a formula for a component of a field.
pub(crate) type Initial = (Field, usize, Expr);

/// What the turbulence needs before the solution starts.
pub(crate) struct TurbulenceStart {
    pub turbulence: Turbulence,
    walls: Vec<BoundaryId>,
    /// Kinematic viscosities of the fluid.
    viscosities: Vec<(DomainId, Expr)>,
    /// A typical velocity of the fluid that enters.
    speed: f64,
    /// The largest velocity of walls.
    wall_speed: f64,
    /// Set if its initial values are only a guess.
    guessed_velocity: Option<Field>,
    /// The gas that carries the turbulence, if it is one.
    gas: Option<(Field, Gas)>,
}

impl TurbulenceStart {
    /// That of a gas with some kinematic viscosities and a typical speed.
    pub fn of_gas(
        turbulence: Turbulence,
        walls: Vec<BoundaryId>,
        viscosities: Vec<(DomainId, Expr)>,
        speed: f64,
        gas: (Field, Gas),
    ) -> Self {
        TurbulenceStart {
            turbulence,
            walls,
            viscosities,
            speed,
            wall_speed: 0.0,
            guessed_velocity: None,
            gas: Some(gas),
        }
    }

    /// The conserved quantities of a gas that is slower along walls, with the same density and
    /// pressure.
    fn slow_down(&self, slowdown: &Expr) -> Vec<(Field, usize, Expr)> {
        let Some((field, gas)) = &self.gas else {
            return Vec::new();
        };
        let (density, velocity, pressure) = gas.primitive(*field);
        let velocity: Vec<Expr> = velocity.iter().map(|value| value * slowdown).collect();
        let values = gas.conserved(&density, &velocity, &pressure, &gas.shares(*field));
        let values = gas.stored(*field, &values);
        let values = values.into_iter().enumerate();
        values.map(|(i, value)| (*field, i, value)).collect()
    }

    /// Sets the distances from walls, which stay the same.
    pub fn set_distances(&self, problem: &Problem, state: &mut State) {
        self.turbulence.set_distances(problem, state, &self.walls);
    }

    /// Sets initial values that allow the turbulence to grow.
    pub fn initialize(&self, problem: &Problem, state: &mut State) -> Result<(), Error> {
        let known = state.clone();
        for (domain, viscosity) in &self.viscosities {
            let region = Region::Domain(*domain);
            let speed = self.speed;
            let mut start = self
                .turbulence
                .initial_values(viscosity, INCOMING_TURBULENCE, speed.max(self.wall_speed))
                .into_iter()
                .map(|(field, value)| (field, 0, value))
                .collect::<Vec<_>>();
            let is_guess = self.guessed_velocity.is_some() || self.gas.is_some();
            if is_guess
                && let Some(layer) =
                    self.turbulence
                        .starting_layer(problem, &self.walls, viscosity, speed)
            {
                if let Some(velocity) = self.guessed_velocity {
                    for component in 0..velocity.components() {
                        let value = velocity.value(component) * &layer.slowdown;
                        start.push((velocity, component, value));
                    }
                }
                start.extend(self.slow_down(&layer.slowdown));
                if let Some(strength) = layer.strength {
                    start[0].2 = &start[0].2 + strength;
                }
            }
            if let Some((field, gas)) = &self.gas {
                start[0].2 = &start[0].2 * gas.value(*field, 0);
            }
            for (field, component, value) in start {
                let values = problem.nodal_average(&known, region, &value)?;
                let old = problem.values(state, field, component);
                problem.set_values(state, field, component, |node, _| {
                    // Another domain may be responsible.
                    match values[node].is_nan() {
                        true => old[node],
                        false => values[node],
                    }
                });
            }
        }
        Ok(())
    }
}

/// Adds all physics of the document to the problem.
pub(crate) fn add_physics(
    setup: &mut Setup<'_>,
    study: StudyKind,
) -> Result<Vec<Initial>, ModelError> {
    let initial = add_equations_of_all(setup, study);
    // Whatever failed after them may only be a consequence.
    match setup.missing_properties() {
        Some(error) => Err(error),
        None => initial,
    }
}

fn add_equations_of_all(
    setup: &mut Setup<'_>,
    study: StudyKind,
) -> Result<Vec<Initial>, ModelError> {
    let has_rates = study.has_rates();
    setup.is_transient = matches!(study, StudyKind::Transient);
    if matches!(study, StudyKind::Harmonic(_)) && !setup.has_operating_point {
        for section in ["flow", "gas"] {
            if let Some(section) = setup.document.section(section) {
                let message = "Flow in frequency domain requires \"operating_point\" in [study]";
                return Err(ModelError::new(section.line, message));
            }
        }
    }
    check_surface(setup)?;
    define_surface_normal(setup)?;
    create_inners(setup)?;
    // All unknowns come first, because any formula may refer to any of them.
    // What a flow with linear elements carries along would not be more accurate.
    let flow_element = match setup.document.section("flow") {
        Some(section) => read_flow_method(setup, section)?.0,
        // The heat of currents is balanced in control volumes.
        None if setup.document.section("semiconductor").is_some() => Element::Linear,
        None => Element::Quadratic,
    };
    setup.reads_for("heat");
    let heat = create(setup, "heat", "temperature", flow_element, |_| 1)?;
    if let Some(heat) = &heat {
        setup.define_unknown("T", heat.field, 0)?;
        create_melting(setup, heat)?;
        setup.own("heat");
    }
    setup.reads_for("solid");
    let solid = create(
        setup,
        "solid",
        "displacement",
        Element::Quadratic,
        |dimension| dimension,
    )?;
    if let Some(solid) = &solid {
        for (i, axis) in setup.axes().iter().enumerate() {
            setup.define_unknown(&format!("u{axis}"), solid.field, i)?;
        }
        define_strains(setup, solid.field);
    }
    let plate = create_plate(setup)?;
    setup.reads_for("shell");
    let mut shell = create_shell(setup, solid.as_ref())?;
    setup.own("shell");
    setup.reads_for("electric");
    let electric = create_electric(setup)?;
    setup.own("electric");
    setup.reads_for("magnetic");
    let mut magnetic = create_magnetic(setup, study)?;
    setup.own("magnetic");
    setup.reads_for("waves");
    let pulses = create_pulses(setup, study)?;
    let mut waves = match pulses {
        Some(_) => None,
        None => create_waves(setup, study)?,
    };
    setup.own("waves");
    setup.reads_for("flow");
    let flow = create_flow(setup, study)?;
    setup.own("flow");
    let moving = create_moving_mesh(setup)?;
    setup.reads_for("gas");
    let mut gas = create_gas(setup, heat.is_some())?;
    let mixed = gas.as_mut().and_then(|gas| gas.species.take());
    setup.own("gas");
    setup.reads_for("phases");
    let phases = create_phases(setup, study)?;
    setup.reads_for("sound");
    let sound = create(setup, "sound", "sound_pressure", Element::Quadratic, |_| 1)?;
    if let Some(sound) = &sound {
        let has_other = ["flow", "gas"].map(|name| setup.document.section(name).is_some());
        let name = if has_other.contains(&true) {
            "p_sound"
        } else {
            "p"
        };
        setup.define_unknown(name, sound.field, 0)?;
    }
    setup.reads_for("porous");
    let porous = create_porous(setup, solid.is_some())?;
    // A gas carries the substances if nothing else does.
    let is_mixture = match (&gas, setup.document.section("species")) {
        (Some(gas), Some(section)) => {
            let domains = setup.active_domains(section)?;
            let is_alone = flow.is_none() && porous.is_none();
            is_alone || domains.iter().any(|id| gas.active.domains.contains(id))
        }
        _ => false,
    };
    let carrier = gas.as_ref().filter(|_| is_mixture);
    let species = match mixed {
        Some(species) => Some(species),
        None => create_species(setup, carrier.map(|gas| gas.active.field))?,
    };
    setup.reads_for("electrolyte");
    let electrolyte = create_electrolyte(setup, study)?;
    setup.own("electrolyte");
    setup.reads_for("semiconductor");
    let semiconductor = create_semiconductor(setup)?;
    setup.own("semiconductor");
    setup.reads_for("");
    let equations = create_equations(setup)?;
    let mut media = create_media(setup, heat.as_ref(), study)?;
    let states = create_states(setup, study)?;
    let particles = create_particles(setup)?;
    let rays = create_rays(setup)?;
    let globals = create_globals(setup)?;
    if let Some(magnetic) = &mut magnetic {
        let fields: Vec<Field> = magnetic.parts.iter().map(|p| p.potential.field).collect();
        magnetic.joints = create_joints(setup, &magnetic.parts[0].potential.domains, &fields)?;
    } else {
        create_joints(setup, &[], &[])?;
    }
    if matches!(study, StudyKind::Buckling) && solid.is_none() && plate.is_none() && shell.is_none()
    {
        let message = "Buckling study requires [solid], [plate], [beam] or [shell]";
        return Err(ModelError::general(message));
    }
    if matches!(study, StudyKind::Modes | StudyKind::Buckling) {
        let vibrating = [&solid, &sound]
            .into_iter()
            .flatten()
            .map(|part| part.field);
        setup.vibrating = vibrating.collect();
        if let Some(plate) = &plate {
            // A solid only provides its tension.
            let parts = [&plate.deflection, &plate.rotation, &plate.shear];
            setup.vibrating = parts.map(|part| part.field).to_vec();
        } else if let Some(shell) = shell.as_ref().filter(|_| sound.is_none()) {
            setup.vibrating = shell.parts().map(|part| part.field).to_vec();
        } else if shell
            .as_ref()
            .is_some_and(|shell| !shell.displacement.boundaries.is_empty())
            || setup.vibrating.len() + usize::from(waves.is_some()) != 1
        {
            let message = "Eigenfrequency study requires [solid], [plate], [beam], [shell], [sound] or [waves]";
            return Err(ModelError::general(message));
        }
    }
    setup.reads_for("solid");
    let bolts = create_bolts(setup, solid.as_ref(), study)?;
    let remotes = create_remotes(setup, solid.as_ref())?;
    setup.own("solid");
    if solid
        .as_ref()
        .is_some_and(|solid| setup.vibrating.contains(&solid.field))
    {
        // Bolts keep their length while a body vibrates or buckles.
        setup
            .vibrating
            .extend(remotes.iter().flat_map(Remote::fields));
    }
    let has_others = magnetic.is_some() || waves.is_some() || pulses.is_some() || gas.is_some();
    let has_others = has_others || !particles.is_empty() || !rays.is_empty();
    if setup.unknowns.is_empty() && equations.is_empty() && !has_others {
        return Err(ModelError::general("No physics defined"));
    }

    if let Some(gas) = &gas {
        let others = [
            ("heat", &heat),
            ("solid", &solid),
            ("sound", &sound),
            ("porous", &porous),
        ];
        let velocity = flow.as_ref().map(|flow| ("flow", &flow.velocity));
        let others = others
            .into_iter()
            .filter_map(|(name, other)| Some((name, other.as_ref()?)))
            .chain(velocity);
        check_gas(setup, gas, others, study)?;
    }
    if let Some(flow) = &flow {
        check_flow(setup, flow, solid.as_ref(), study)?;
        if let Some(porous) = &porous
            && let Some(domain) = shared(setup, &flow.velocity, &porous.domains)
        {
            let message = format!("[flow] and [porous] both active in \"{domain}\"");
            return Err(ModelError::new(porous.section.line, message));
        }
    }

    if let Some(moving) = &moving {
        add_moving_mesh(setup, moving, structure_of(shell.as_ref(), solid.as_ref()))?;
    }
    let fluids = [
        flow.as_ref().map(|flow| &flow.velocity),
        gas.as_ref().map(|gas| &gas.active),
        porous.as_ref(),
    ];
    let potential_if = |is_conducting: bool| {
        let electric = electric.as_ref();
        let electric = electric.filter(|electric| electric.is_conducting == is_conducting);
        electric.map(|electric| &electric.potential)
    };
    let partners = energy::Partners {
        solid: solid.as_ref(),
        heat: heat.as_ref(),
        magnetic: magnetic.as_ref().map(|field| &field.parts[0].potential),
        electrostatic: potential_if(false),
        currents: potential_if(true),
        states: states.iter().collect(),
        fluids: fluids.into_iter().flatten().collect(),
    };
    create_energies(setup, &partners, study)?;
    create_dissipations(setup, &partners, study)?;
    let mut initial = Vec::new();
    let known_names: HashSet<String> = setup.names.keys().cloned().collect();
    let first_output = setup.outputs.len();
    // Physics whose results others depend on come first.
    let body = match &solid {
        Some(solid) => {
            let porous = porous.as_ref();
            let heat = heat.as_ref();
            let electric = electric.as_ref();
            let others = (heat, porous);
            let stretch = match &plate {
                Some(plate) => plate.stretch(setup, Some(solid), study)?,
                None => None,
            };
            Some(add_solid(
                setup,
                solid,
                others,
                electric,
                (stretch, &bolts),
                study,
                &mut initial,
            )?)
        }
        None => {
            if let Some(plate) = &plate {
                plate.stretch(setup, None, study)?;
            }
            None
        }
    };
    for dissipation in setup.dissipations.clone() {
        dissipation.add_viscosity(setup);
    }
    if let Some(solid) = &solid {
        find_sliding(setup, solid)?;
    }
    setup.own("solid");
    // The equations of the solid are written for its changing shape. All others are
    // converted.
    let finished = setup.names.keys().chain(setup.boundary_names.keys());
    let mut finished: HashSet<String> = finished.cloned().collect();
    finished.retain(|name| !known_names.contains(name));
    let finished_outputs = first_output..setup.outputs.len();
    if let (Some(solid), Some(body)) = (&solid, &body)
        && let Some(deformation) = &body.deformation
    {
        let mesh = MovingMesh::of_solid(solid.field, deformation.clone());
        for &domain in &solid.domains {
            setup.shapes.add_solid(domain, mesh.clone());
        }
    }
    setup.reads_for("shell");
    if let Some(shell) = &mut shell {
        shell.prepare(setup, body.as_ref(), study)?;
    }
    // Whatever fluids move or push at.
    let structure = structure_of(shell.as_ref(), solid.as_ref());
    if let Some(sound) = &sound {
        separate_sides(setup, sound, &[sound.field], structure);
    }
    if let Some(flow) = &flow {
        let mut fields = vec![flow.velocity.field, flow.pressure];
        let turbulence = flow.turbulence.iter();
        fields.extend(turbulence.flat_map(|turbulence| turbulence.unknowns()));
        separate_sides(setup, &flow.velocity, &fields, structure);
    }
    let first_term = setup.problem.term_count();
    setup.reads_for("electric");
    let mut currents = Currents::default();
    if let Some(electric) = &electric {
        let charges = body.as_ref().map_or(&[][..], |body| &body.charges);
        let flow = flow.as_ref();
        if let Some(entry) = electric.potential.section.get("magnetic_field")
            && flow.is_some_and(|flow| flow.swirl.is_some())
        {
            return Err(entry.error("Not compatible with \"swirl\""));
        }
        let fluids = MovingConductors {
            gas: gas.as_ref(),
            flow: flow.map(|flow| &flow.velocity),
        };
        let others = (heat.as_ref(), &fluids);
        currents = add_electric(setup, electric, others, charges, study, &mut initial)?;
        if !charges.is_empty() && matches!(study, StudyKind::Modes) {
            setup.vibrating.push(electric.potential.field);
        }
    }
    setup.own("electric");
    setup.reads_for("magnetic");
    let mut heating = Vec::new();
    if let Some(magnetic) = &magnetic {
        heating = add_magnetic(setup, magnetic, has_rates, &mut initial)?;
        if matches!(study, StudyKind::Harmonic(_)) && !setup.has_operating_point {
            // Heat has no single frequency, as it depends on squares.
            heating.clear();
        }
    }
    setup.own("magnetic");
    setup.reads_for("waves");
    if let Some(waves) = &mut waves {
        heating.extend(add_waves(setup, waves)?);
    }
    if let Some(pulses) = &pulses {
        heating.extend(add_pulses(setup, pulses, &mut initial)?);
    }
    setup.own("waves");
    setup.reads_for("flow");
    let mut fluids = Fluids::default();
    if let Some(flow) = &flow {
        for &domain in &flow.velocity.domains {
            fluids.streams.push(Stream {
                domain,
                velocity: velocity_of(flow.velocity.field),
                is_seeping: false,
            });
            if let Some(turbulence) = &flow.turbulence {
                let density = setup.property(domain, "density")?;
                let viscosity = setup.property(domain, "viscosity")? / density;
                fluids.turbulent.push((
                    domain,
                    turbulence.eddy_viscosity(&setup.problem, flow.velocity.field, &viscosity),
                ));
            }
        }
        if let Some(turbulence) = flow.turbulence {
            let active = &flow.velocity;
            let mut walls = match structure {
                Some(solid) => find_contacts(setup, active, solid)?,
                None => Vec::new(),
            };
            without_pores(setup, active, &mut walls)?;
            let motion = wall_motion(setup, &walls, flow.swirl.is_some())?;
            for (section, target) in conditions(setup, "flow")? {
                let Some(entry) = section.get("wall") else {
                    continue;
                };
                for &wall in boundaries(entry, &target)? {
                    walls.extend(domain_sides(setup, wall, &active.domains));
                }
            }
            fluids
                .walls
                .extend(walls.into_iter().map(|(boundary, domain)| Wall {
                    boundary,
                    domain,
                    turbulence,
                    velocity: active.field,
                    motion: motion.clone(),
                }));
        }
    }
    setup.reads_for("porous");
    if let Some(porous) = &porous {
        let flow = flow.as_ref().map(|flow| &flow.velocity);
        let solid = solid.as_ref();
        fluids.streams.extend(add_porous(
            setup,
            porous,
            (solid, heat.as_ref()),
            flow,
            has_rates,
            &mut initial,
        )?);
    }
    setup.reads_for("flow");
    // How heat and substances are carried along depends on the method of the flow.
    if let Some(flow) = &flow {
        add_flow(setup, flow, structure, &mut initial)?;
    }
    setup.reads_for("electrolyte");
    if let Some(electrolyte) = &electrolyte {
        let electric = electric.as_ref();
        let electric = electric.filter(|electric| electric.is_conducting);
        let others = Surroundings {
            electric: electric.map(|electric| &electric.potential),
            heat: heat.as_ref(),
            fluids: &fluids,
        };
        add_electrolyte(setup, electrolyte, &others, has_rates, &mut initial)?;
        setup.own("electrolyte");
    }
    setup.reads_for("semiconductor");
    if let Some(semiconductor) = &semiconductor {
        add_semiconductor(setup, semiconductor, heat.as_ref(), &mut initial)?;
        setup.own("semiconductor");
    }
    setup.reads_for("heat");
    if let Some(heat) = &heat {
        add_heat(
            setup,
            heat,
            electric.as_ref().map(|electric| (electric, &currents)),
            &heating,
            &fluids,
            has_rates,
            &mut initial,
        )?;
    }
    setup.reads_for("species");
    if let Some(species) = species.as_ref().filter(|_| !is_mixture) {
        let drift = electric.as_ref().map(|electric| Drift {
            domains: electric.potential.domains.clone(),
            field: electric_field(&setup.problem, electric.potential.field),
        });
        add_species(
            setup,
            species,
            &fluids,
            drift.as_ref(),
            heat.as_ref(),
            has_rates,
            &mut initial,
        )?;
    }
    setup.reads_for("sound");
    if let Some(sound) = &sound {
        let motion = match &shell {
            Some(shell) => shell.motion(),
            None => body.as_ref().and_then(|body| body.motion),
        };
        add_sound_waves(setup, sound, structure.zip(motion), study, &mut initial)?;
        setup.own("sound");
    }
    setup.reads_for("gas");
    if let Some(gas) = &gas {
        let others = GasNeighbors {
            heat: heat.as_ref(),
            solid: structure,
            flow: flow.as_ref().map(|flow| (&flow.velocity, flow.pressure)),
            porous: porous.as_ref(),
        };
        let has_own_mesh = setup.gas_mesh.exists();
        if setup.problem.element(gas.active.field) == Element::Linear && !has_own_mesh {
            let mut fields = vec![gas.active.field];
            fields.extend(gas.turbulence.map(|turbulence| turbulence.strength));
            if let Some(species) = species.as_ref().filter(|_| is_mixture) {
                fields.extend(species.parts.iter().map(|part| part.field));
            }
            separate_sides(setup, &gas.active, &fields, structure);
        }
        let place = add_gas(setup, gas, &others, &mut initial)?;
        setup.own("gas");
        if let Some(species) = species.as_ref().filter(|_| is_mixture) {
            add_mixture(setup, species, gas, &place, &mut initial)?;
        }
    }
    setup.reads_for("phases");
    if let Some(phases) = &phases {
        let partners = Partners {
            flow: flow.as_ref().map(|flow| (&flow.velocity, flow.pressure)),
            heat: heat.as_ref(),
            species: species.as_ref(),
        };
        add_phases(setup, phases, &partners, &mut initial)?;
    }
    setup.reads_for("");
    add_equations(setup, &equations, has_rates, &mut initial)?;
    setup.reads_for("heat");
    add_media(setup, &mut media, heat.as_ref(), &mut initial)?;
    setup.reads_for("");
    add_states(setup, &states, study, &mut initial)?;
    let mut surroundings = Vec::new();
    let open = open_physics(
        (heat.as_ref(), electric.as_ref()),
        magnetic.as_ref(),
        sound.as_ref(),
        &equations,
    );
    for (active, fields, space) in open {
        let found = create_exterior(setup, active, &fields, space, study)?;
        surroundings.extend(found.map(|found| (active, found)));
    }
    setup.reads_for("solid");
    if let Some(solid) = &solid {
        add_forces_of_fields(setup, solid)?;
    }
    let streams = particles.iter().map(|active| active.section);
    let streams = streams.chain(rays.iter().map(|active| active.section));
    for section in streams {
        if !matches!(study, StudyKind::Stationary | StudyKind::Transient) {
            let message = "Only available in stationary and time-dependent studies";
            return Err(ModelError::new(section.line, message));
        }
    }
    if !particles.is_empty() {
        let of_carriers = semiconductor.as_ref().map(|active| &active.potential);
        let others = Feelings {
            potential: electric
                .as_ref()
                .map(|electric| &electric.potential)
                .or(of_carriers),
            fluids: MovingConductors {
                gas: gas.as_ref(),
                flow: flow.as_ref().map(|flow| &flow.velocity),
            },
            heat: heat.as_ref(),
        };
        for active in &particles {
            let added = add_particles(setup, active, &others)?;
            setup.streams.push(Arc::new(added));
        }
    }
    for active in &rays {
        let added = add_rays(setup, active, heat.as_ref())?;
        setup.streams.push(Arc::new(added));
    }
    if matches!(study, StudyKind::Transient) {
        follow_in_time(&mut setup.problem, &setup.streams);
    }
    add_streamlines(setup);
    setup.shapes.convert_terms(&mut setup.problem, first_term);
    for (field, boundary, region, supply) in std::mem::take(&mut setup.current_supplies) {
        let (problem, shapes) = (&setup.problem, &setup.shapes);
        let supply = shapes.current_on(problem, region, &supply);
        let supply = shapes.integrand(problem, region, &supply);
        setup.supplies.push((field, boundary, region, supply));
    }
    convert_names(setup, &finished, finished_outputs);
    if let (Some(solid), Some(body)) = (&solid, &body) {
        load_solid(setup, solid, body, study)?;
        for bolt in &bolts {
            bolt.add(setup, body, matches!(study, StudyKind::Transient))?;
        }
        for remote in &remotes {
            remote.add(setup, solid, body)?;
        }
    }
    setup.reads_for("fatigue");
    add_fatigue(setup, solid.as_ref())?;
    let fields = Fields {
        heat: heat.as_ref(),
        electric: electric
            .as_ref()
            .filter(|electric| electric.is_conducting)
            .map(|electric| &electric.potential),
        solid: solid.as_ref().zip(body.as_ref()),
    };
    add_films(setup, &fields, has_rates)?;
    setup.reads_for("plate");
    if let Some(plate) = &plate {
        if !setup.shapes.is_empty() {
            let line = plate.deflection.section.line;
            let message = "Plates not supported with moving mesh";
            return Err(ModelError::new(line, message));
        }
        add_plate(setup, plate, fields.solid, study, &mut initial)?;
    }
    setup.reads_for("shell");
    if let Some(shell) = &shell {
        add_shell(setup, shell, heat.as_ref(), &mut initial)?;
    }
    setup.reads_for("heat");
    add_surface_radiation(setup, heat.as_ref(), study)?;
    add_globals(setup, &globals, has_rates, &mut initial)?;
    // Now all fields have their nodes.
    for (field, boundaries) in std::mem::take(&mut setup.conductors) {
        setup.problem.unite(field, &boundaries);
    }
    for (region, field, supply) in std::mem::take(&mut setup.final_terms) {
        add_source(&mut setup.problem, region, field, &supply);
    }
    add_periodic_boundaries(setup)?;
    for (active, surroundings) in surroundings {
        surroundings.add(setup, active)?;
    }
    setup.couplings = find_couplings(setup);
    apply_time_scales(setup)?;
    if let Some(gas) = &gas {
        let species = species.iter().filter(|_| is_mixture);
        let carried = species.flat_map(|species| {
            let parts = species.parts.iter().map(|part| part.field);
            parts.zip(species.seen.iter().copied())
        });
        let carried: Vec<[Field; 2]> = carried.map(|(own, seen)| [own, seen]).collect();
        connect_meshes(setup, gas, &carried)?;
    }
    Ok(initial)
}

/// The physics whose fields can continue in the space around the model, with their fields.
fn open_physics<'s, 'a>(
    (heat, electric): (Option<&'s Active<'a>>, Option<&'s Electric<'a>>),
    magnetic: Option<&'s Magnetic<'a>>,
    sound: Option<&'s Active<'a>>,
    equations: &'s [Active<'a>],
) -> Vec<(&'s Active<'a>, Vec<Field>, Space)> {
    let mut all = Vec::new();
    all.extend(heat.map(|heat| (heat, vec![heat.field], Space::Heat)));
    all.extend(electric.map(|electric| {
        let space = match electric.is_conducting {
            true => Space::Conductor,
            false => Space::Dielectric,
        };
        let active = &electric.potential;
        (active, vec![active.field], space)
    }));
    all.extend(magnetic.map(|magnetic| {
        let fields = magnetic.parts.iter().map(|part| part.potential.field);
        (
            &magnetic.parts[0].potential,
            fields.collect(),
            Space::Magnetic,
        )
    }));
    all.extend(sound.map(|sound| (sound, vec![sound.field], Space::Sound)));
    let equations = equations.iter();
    all.extend(equations.map(|equation| (equation, vec![equation.field], Space::Equation)));
    all
}

/// Whatever fluids push at: solids, including shells on boundaries of volumes.
fn structure_of<'s, 'a>(
    shell: Option<&'s ActiveShell<'a>>,
    solid: Option<&'s Active<'a>>,
) -> Option<&'s Active<'a>> {
    match shell {
        Some(shell) if !shell.displacement.boundaries.is_empty() => Some(&shell.displacement),
        _ => solid,
    }
}

/// The name of a domain in which a physics is active that is also in a list.
pub(crate) fn shared(
    setup: &Setup<'_>,
    active: &Active<'_>,
    others: &[DomainId],
) -> Option<String> {
    let shared = active.domains.iter().find(|domain| others.contains(domain));
    Some(setup.problem.mesh().domain_names()[shared?.0].clone())
}

/// Rejects combinations of a gas with other physics that are not possible.
fn check_gas<'a>(
    setup: &Setup<'a>,
    gas: &GasFlow<'a>,
    others: impl Iterator<Item = (&'static str, &'a Active<'a>)>,
    study: StudyKind,
) -> Result<(), ModelError> {
    let section = gas.active.section;
    let is_possible = match study {
        StudyKind::Stationary | StudyKind::Transient => true,
        StudyKind::Harmonic(_) => setup.has_operating_point,
        StudyKind::Modes | StudyKind::Buckling => false,
    };
    if !is_possible {
        let message = "[gas] requires a stationary or time-dependent study, or \"operating_point\" with a frequency";
        return Err(ModelError::new(section.line, message));
    }
    for (name, other) in others {
        if let Some(domain) = shared(setup, &gas.active, &other.domains) {
            let message =
                format!("[gas] and [{name}] both active in \"{domain}\"; restrict \"domains\"");
            return Err(ModelError::new(section.line, message));
        }
    }
    Ok(())
}

/// Rejects combinations of flow with other physics that are not possible.
fn check_flow(
    setup: &Setup<'_>,
    flow: &Flow<'_>,
    solid: Option<&Active<'_>>,
    study: StudyKind,
) -> Result<(), ModelError> {
    let section = flow.velocity.section;
    if let Some(domain) = solid.and_then(|solid| shared(setup, &flow.velocity, &solid.domains)) {
        let message = format!("[flow] and [solid] both active in \"{domain}\"");
        return Err(ModelError::new(section.line, message));
    }
    if matches!(study, StudyKind::Modes | StudyKind::Buckling) {
        let message = "Eigenfrequency and buckling studies not supported with [flow]";
        return Err(ModelError::new(section.line, message));
    }
    Ok(())
}

/// Boundaries between some domains and all others in a second list, with the
/// domains on both sides.
pub(crate) fn touching_domains(
    setup: &Setup<'_>,
    first: &[DomainId],
    second: &[DomainId],
) -> Vec<(BoundaryId, DomainId, DomainId)> {
    let mesh = setup.problem.mesh();
    let mut contacts = Vec::new();
    for facet in mesh.boundary_facets() {
        let sides: Vec<DomainId> = mesh
            .facet_sides(facet)
            .map(|(cell, _)| mesh.cell_domain(cell))
            .collect();
        let [a, b] = sides[..] else {
            continue;
        };
        for (inner, outer) in [(a, b), (b, a)] {
            let is_contact =
                first.contains(&inner) && second.contains(&outer) && !first.contains(&outer);
            let contact = (facet.boundary, inner, outer);
            if is_contact && !contacts.contains(&contact) {
                contacts.push(contact);
            }
        }
    }
    contacts
}

/// Boundaries at which a fluid touches a solid, with the domain of the fluid.
pub(crate) fn find_contacts(
    setup: &Setup<'_>,
    flow: &Active<'_>,
    solid: &Active<'_>,
) -> Result<Vec<(BoundaryId, DomainId)>, ModelError> {
    let mesh = setup.problem.mesh();
    let mut contacts: Vec<(BoundaryId, DomainId)> = Vec::new();
    let mut others = Vec::new();
    for facet in mesh.boundary_facets() {
        let sides: Vec<DomainId> = mesh
            .facet_sides(facet)
            .map(|(cell, _)| mesh.cell_domain(cell))
            .collect();
        let fluid = sides.iter().find(|side| flow.domains.contains(side));
        let Some(&fluid) = fluid else {
            continue;
        };
        let pair = (facet.boundary, fluid);
        if solid.boundaries.contains(&facet.boundary) {
            // A thin wall, which may have a fluid on both sides.
            for &side in sides.iter().filter(|side| flow.domains.contains(side)) {
                if !contacts.contains(&(facet.boundary, side)) {
                    contacts.push((facet.boundary, side));
                }
            }
        } else if sides.iter().any(|side| solid.domains.contains(side)) {
            if !contacts.contains(&pair) {
                contacts.push(pair);
            }
        } else if !others.contains(&facet.boundary) {
            others.push(facet.boundary);
        }
    }
    if let Some((boundary, _)) = contacts.iter().find(|(id, _)| others.contains(id)) {
        let name = &mesh.boundary_names()[boundary.0];
        let message = format!(
            "Boundary \"{name}\": only partly a fluid-solid interface, separate names required"
        );
        return Err(ModelError::new(flow.section.line, message));
    }
    Ok(contacts)
}

/// Lets the fields of a fluid differ on both sides of thin walls inside of it.
fn separate_sides(
    setup: &mut Setup<'_>,
    fluid: &Active<'_>,
    fields: &[Field],
    structure: Option<&Active<'_>>,
) {
    let mesh = setup.problem.mesh();
    let is_inside = |boundary: &BoundaryId| {
        let facets = mesh.boundary_facets().iter();
        let mut facets = facets.filter(|facet| facet.boundary == *boundary);
        facets.any(|facet| {
            let sides = mesh.facet_sides(facet);
            let fluids = sides.filter(|&(cell, _)| fluid.domains.contains(&mesh.cell_domain(cell)));
            fluids.count() == 2
        })
    };
    let walls = structure.map_or(&[][..], |structure| &structure.boundaries);
    let walls: Vec<BoundaryId> = walls.iter().copied().filter(is_inside).collect();
    if !walls.is_empty() {
        for &field in fields {
            setup.problem.separate(field, &walls);
        }
    }
}

/// All components of a vector field.
fn velocity_of(field: Field) -> Vec<Expr> {
    (0..field.components()).map(|i| field.value(i)).collect()
}

/// Creates the field of a physics if the model has a section for it.
pub(crate) fn create<'a>(
    setup: &mut Setup<'a>,
    section: &str,
    field: &str,
    element: Element,
    components: impl Fn(usize) -> usize,
) -> Result<Option<Active<'a>>, ModelError> {
    let Some(section) = setup.document.section(section) else {
        return Ok(None);
    };
    let element = read_element(section, element)?;
    let count = components(setup.problem.dimension());
    create_field(setup, section, field, count, element).map(Some)
}

/// The element that the entry `order` selects.
pub(crate) fn read_element(section: &Section, default: Element) -> Result<Element, ModelError> {
    match section.get("order") {
        None => Ok(default),
        Some(entry) => match entry.value.as_str() {
            "1" => Ok(Element::Linear),
            "2" => Ok(Element::Quadratic),
            _ => Err(entry.error("Valid values: 1, 2")),
        },
    }
}

/// The element of the velocity, and whether control volumes describe the flow.
///
/// Turbulent flow in three dimensions needs so many cells that linear elements are the
/// default there. All other flows are more accurate with quadratic ones.
pub(crate) fn read_flow_method(
    setup: &Setup<'_>,
    section: &Section,
) -> Result<(Element, bool), ModelError> {
    let is_linear = setup.problem.dimension() == 3 && section.get("turbulent").is_some();
    let has_volumes = match section.get("method") {
        None => false,
        Some(entry) => match entry.value.as_str() {
            "elements" => false,
            "volumes" => true,
            _ => return Err(entry.error("Valid values: \"elements\", \"volumes\"")),
        },
    };
    let default = if is_linear || has_volumes {
        Element::Linear
    } else {
        Element::Quadratic
    };
    let element = read_element(section, default)?;
    if has_volumes && element != Element::Linear {
        let entry = section.require("order")?;
        return Err(entry.error("\"method = volumes\" requires order 1"));
    }
    Ok((element, has_volumes))
}

/// Fields whose errors only matter as far as they affect others.
const AUXILIARY: [&str; 3] = ["mesh_displacement", "phase_potential", "vector_potential"];

pub(crate) fn create_field<'a>(
    setup: &mut Setup<'a>,
    section: &'a Section,
    name: &str,
    components: usize,
    element: Element,
) -> Result<Active<'a>, ModelError> {
    let domains = setup.active_domains(section)?;
    let field = setup.problem.add_field(name, components, element);
    setup.owners.add(field, &section.name());
    if !setup.is_everywhere(&domains) {
        setup.problem.restrict(field, &domains);
    }
    // The densities of a gas are never small, and other fields of a physics have
    // different units.
    if name != "conserved"
        && element != Element::Uniform
        && !AUXILIARY.contains(&name)
        && setup
            .main_fields
            .last()
            .is_none_or(|last| last.physics != section.name() || name.ends_with("_im"))
        && let Some(entry) = section.get("typical_size")
    {
        let size = entry.positive(&setup.given)?;
        setup.problem.set_typical_size(field, size);
    }
    if name.ends_with("_im")
        && let Some(real) = setup.main_fields.last_mut()
    {
        real.parts.push(field);
    } else if !AUXILIARY.contains(&name) && element != Element::Uniform {
        setup.main_fields.push(MainField {
            physics: section.name(),
            parts: vec![field],
            measure: if name == "pressure" {
                Measure::Values
            } else {
                Measure::Derivatives
            },
        });
    }
    Ok(Active {
        section,
        domains,
        boundaries: Vec::new(),
        field,
    })
}

/// Reads the initial values of a field, which are zero by default.
pub(crate) fn read_initial(
    setup: &Setup<'_>,
    active: &Active<'_>,
    initial: &mut Vec<Initial>,
) -> Result<(), ModelError> {
    if let Some(entry) = active.section.get("initial") {
        let values = entry.formulas(&setup.given, active.field.components())?;
        for (component, value) in values.into_iter().enumerate() {
            initial.push((active.field, component, value));
        }
    }
    Ok(())
}

/// The conditions below a physics, with what they apply to.
pub(crate) fn conditions<'a>(
    setup: &Setup<'a>,
    physics: &str,
) -> Result<Vec<(&'a Section, Target)>, ModelError> {
    setup
        .document
        .subsections(physics)
        .map(|section| Ok((section, setup.target(section)?)))
        .collect()
}

/// The boundaries of a condition that makes no sense in a domain.
pub(crate) fn boundaries<'t>(
    entry: &Entry,
    target: &'t Target,
) -> Result<&'t [BoundaryId], ModelError> {
    match target {
        Target::Boundaries(ids) => Ok(ids),
        Target::Domains(_) => Err(entry.error("Only available on boundaries")),
    }
}

/// Prescribes components of a vector field, except for those that are `None`.
pub(crate) fn prescribe(
    setup: &mut Setup<'_>,
    active: &Active<'_>,
    section: &Section,
    targets: &[BoundaryId],
    values: &[Option<Expr>],
) -> Result<(), ModelError> {
    for &boundary in targets {
        setup.sides(section.line, boundary, &active.domains)?;
        for (component, value) in values.iter().enumerate() {
            if let Some(value) = value {
                setup
                    .problem
                    .constrain(active.field, component, boundary, value.clone());
            }
        }
    }
    Ok(())
}

/// Keeps the radial or only component of a field zero on the axis of symmetry.
pub(crate) fn constrain_axis(setup: &mut Setup<'_>, active: &Active<'_>) {
    for boundary in setup.axis.clone() {
        setup.problem.constrain(active.field, 0, boundary, 0.0);
    }
}

fn add_force_everywhere(
    setup: &mut Setup<'_>,
    active: &Active<'_>,
    regions: &[Region],
    force: &[Expr],
) {
    for &region in regions {
        let is_here = |domain: DomainId, velocity: Field| {
            region == Region::Domain(domain) && velocity == active.field
        };
        let mut linear = setup.linear_flows.iter();
        let mut volumes = setup.volume_flows.iter();
        if let Some((_, flow)) = linear.find(|(at, flow)| is_here(*at, flow.velocity())) {
            flow.add_force(&mut setup.problem, region, force);
        } else if let Some((_, flow)) = volumes.find(|(at, flow)| is_here(*at, flow.velocity())) {
            flow.add_force(&mut setup.problem, region, force);
        } else {
            add_force(&mut setup.problem, region, active.field, force);
        }
    }
}

/// Reads forces and pressures, which solids and fluids have in common.
///
/// Returns whether there was any.
fn read_forces(
    setup: &mut Setup<'_>,
    active: &Active<'_>,
    section: &Section,
    target: &Target,
    deformation: Option<&Deformation>,
) -> Result<bool, ModelError> {
    let (force, pressure) = (section.get("force"), section.get("pressure"));
    if force.is_none() && pressure.is_none() {
        return Ok(false);
    }
    let (regions, names) = setup.load_regions(section, target, &active.domains)?;
    let dimension = setup.problem.dimension();
    if let Some(entry) = force {
        let force = entry.formulas(&names, dimension)?;
        add_force_everywhere(setup, active, &regions, &force);
    }
    if let Some(entry) = pressure {
        boundaries(entry, target)?;
        let pressure = entry.formula(&names)?;
        if let Some(deformation) = deformation {
            for &region in &regions {
                deformation.add_pressure(&mut setup.problem, region, active.field, &pressure);
            }
            return Ok(true);
        }
        let force: Vec<Expr> = (0..dimension)
            .map(|axis| -&pressure * Expr::normal(axis))
            .collect();
        add_force_everywhere(setup, active, &regions, &force);
    }
    Ok(true)
}

pub(crate) fn no_condition(section: &Section, known: &str) -> ModelError {
    let message = format!("[{}] without effect; available: {known}", section.name());
    ModelError::new(section.line, message)
}

/// Adds what a flow carries of a quantity, and what keeps it from oscillating.
///
/// `capacity` is the amount per volume and unit of the unknown.
pub(crate) fn add_transport(
    setup: &mut Setup<'_>,
    active: &Active<'_>,
    stream: &Stream,
    capacity: &Expr,
    diffusivity: &Expr,
) -> Result<(), ModelError> {
    let (domain, velocity) = (stream.domain, &stream.velocity);
    let problem = &mut setup.problem;
    let mut flows = setup.volume_flows.iter();
    let volumes = flows.find(|(other, _)| *other == domain);
    let volumes = volumes.filter(|_| !stream.is_seeping);
    let is_in_volumes = volumes.is_some() && problem.element(active.field) == Element::Linear;
    if let Some((_, flow)) = volumes.filter(|_| is_in_volumes) {
        // Tiny differences do not matter.
        let negligible = 1e-4 * active.field.value(0).abs() + 1e-30;
        flow.carry(problem, active.field, (capacity, diffusivity), &negligible);
    } else {
        let region = Region::Domain(domain);
        add_advection(problem, region, velocity, active.field, capacity);
    }
    let factors = (capacity, diffusivity);
    stabilize(setup, active, domain, velocity, factors, is_in_volumes)
}

/// Stabilizes the transport of an unknown if the section asks for it.
///
/// Quadratic elements need this only on coarse meshes, linear ones always. Without it, the
/// ratio of transport to diffusion within a cell is checked later.
pub(crate) fn stabilize(
    setup: &mut Setup<'_>,
    active: &Active<'_>,
    domain: DomainId,
    velocity: &[Expr],
    (capacity, diffusivity): (&Expr, &Expr),
    is_in_volumes: bool,
) -> Result<(), ModelError> {
    if setup.problem.element(active.field) == Element::Linear {
        if let Some(entry) = active.section.get("stabilized") {
            entry.switch()?;
        }
        // What volumes carry is the difference of terms on their faces.
        let along = velocity.iter().enumerate();
        let along = sum(along.map(|(axis, v)| v * active.field.derivative(0, axis)));
        setup.streamlines.push(Streamlines {
            domain,
            velocity: velocity.to_vec(),
            field: active.field,
            capacity: capacity.clone(),
            diffusivity: diffusivity.clone(),
            missing: match is_in_volumes {
                true => capacity * along,
                false => 0.0.into(),
            },
        });
    } else if let Some(entry) = active.section.get("stabilized") {
        entry.switch()?;
        // Oscillations arise where the flow passes through the cells.
        let relative = compared_to(velocity, &setup.mesh_motion(domain));
        let problem = &mut setup.problem;
        add_transport_stabilization(problem, domain, &relative, active.field, capacity);
    } else {
        let ratio = capacity * magnitude(velocity) * cell_size() / diffusivity;
        let section = active.section.name();
        let name = &setup.problem.mesh().domain_names()[domain.0];
        setup.checks.push(Check {
            message: format!(
                "Mesh in \"{name}\" too coarse for this flow; reduce \"size\" or set \"stabilized\" in [{section}]"
            ),
            region: Region::Domain(domain),
            value: ratio,
            limit: LARGEST_TRANSPORT_RATIO,
            // They carry momentum in the same way as linear elements.
            is_for_volumes: active.section.name() != "flow",
        });
    }
    Ok(())
}

/// A flow that carries a linear field, which has to be kept from oscillating.
pub(crate) struct Streamlines {
    domain: DomainId,
    velocity: Vec<Expr>,
    field: Field,
    /// The amount per volume and unit of the field that the flow carries.
    capacity: Expr,
    diffusivity: Expr,
    /// The part of the balance that no term in the cells describes.
    missing: Expr,
}

/// Stabilizes linear fields that a flow carries, once all that supplies them is known.
///
/// Whatever takes part in the balance of a cell matters. Without a source, for example, the
/// stabilization would mistake the slope that it causes for an oscillation.
fn add_streamlines(setup: &mut Setup<'_>) {
    for part in std::mem::take(&mut setup.streamlines) {
        let region = Region::Domain(part.domain);
        let test = part.field.value_slot(0);
        let terms = setup.problem.terms();
        let terms = terms.filter(|(place, slot, _)| {
            (*place == region || *place == Region::Volume) && *slot == test
        });
        let excess = part.missing + sum(terms.map(|(.., coefficient)| coefficient));
        let motion = setup.mesh_motion(part.domain);
        add_streamline_stabilization(
            &mut setup.problem,
            region,
            (&part.velocity, &motion),
            part.field,
            (&part.capacity, &part.diffusivity),
            &excess,
            setup.is_transient,
        );
    }
}

/// The velocity of a fluid as seen from a mesh with a certain `motion`, which is empty if
/// it does not move.
fn compared_to(velocity: &[Expr], motion: &[Expr]) -> Vec<Expr> {
    let relative = velocity.iter().enumerate();
    let relative = relative.map(|(axis, velocity)| match motion.get(axis) {
        Some(motion) => velocity - motion,
        None => velocity.clone(),
    });
    relative.collect()
}

/// Creates the melted fraction for materials with a `latent_heat`.
fn create_melting(setup: &mut Setup<'_>, heat: &Active<'_>) -> Result<(), ModelError> {
    let element = setup.problem.element(heat.field);
    for &domain in &heat.domains {
        if !setup.has_property(domain, "latent_heat")? {
            continue;
        }
        // Each material melts at other temperatures, so the fraction may jump.
        let name = &setup.problem.mesh().domain_names()[domain.0];
        let name = format!("melted_{name}");
        let field = setup.problem.add_field(&name, 1, element);
        setup.problem.restrict(field, &[domain]);
        setup.problem.set_typical_size(field, 1.0);
        setup.melting.push((domain, field));
    }
    if !setup.melting.is_empty() {
        // The field carries the heat. Formulas follow the temperature at every point instead: in
        // the liquid next to a front, the field is a little below 1, where already a small part
        // of a solid with a large viscosity would stop the flow.
        let mut parts = Vec::new();
        for (domain, fraction) in setup.melting.clone() {
            let value = match setup.list_property(domain, "melting_range", 2) {
                Ok(range) if range.iter().all(|end| constant(end).is_some()) => {
                    let melting = Melting {
                        fraction,
                        range: [range[0].clone(), range[1].clone()],
                        heat: 1.0.into(),
                    };
                    melting.fraction_at(&heat.field.value(0))
                }
                // It depends on fields that do not exist yet. Mistakes are reported later.
                _ => fraction.value(0).max(&0.0.into()).min(&1.0.into()),
            };
            parts.push((domain, value));
        }
        let melted = setup.piecewise(&parts);
        setup.define("melted", melted.clone())?;
        setup.output("melted", vec![melted]);
    }
    Ok(())
}

fn add_melting(
    setup: &mut Setup<'_>,
    heat: &Active<'_>,
    fluids: &Fluids,
    initial: &mut Vec<Initial>,
) -> Result<(), ModelError> {
    let start = match heat.section.get("initial") {
        Some(entry) => entry.formula(&setup.given)?,
        None => 0.0.into(),
    };
    for (domain, fraction) in setup.melting.clone() {
        let range = setup.list_property(domain, "melting_range", 2)?;
        let range = [range[0].clone(), range[1].clone()];
        let values = [&range[0], &range[1]].map(constant);
        if let [Some(low), Some(high)] = values
            && low >= high
        {
            let message = "melting_range: solidus below liquidus required";
            return Err(ModelError::new(heat.section.line, message));
        }
        let stream = fluids.stream(domain);
        let heat_per_volume =
            setup.property(domain, "density")? * setup.property(domain, "latent_heat")?;
        let melting = Melting {
            fraction,
            range,
            heat: heat_per_volume,
        };
        initial.push((fraction, 0, melting.fraction_at(&start)));
        // In a porous material, what melts stays in its place, like ice in the ground.
        let stream = stream.filter(|stream| !stream.is_seeping);
        let velocity = stream.map(|stream| stream.velocity.as_slice());
        let region = Region::Domain(domain);
        melting.add(&mut setup.problem, region, heat.field, velocity);
    }
    Ok(())
}

fn add_heat(
    setup: &mut Setup<'_>,
    heat: &Active<'_>,
    electric: Option<(&Electric<'_>, &Currents)>,
    induction: &[(DomainId, Expr)],
    fluids: &Fluids,
    has_rates: bool,
    initial: &mut Vec<Initial>,
) -> Result<(), ModelError> {
    let temperature = heat.field;
    let mut fluxes = Vec::new();
    add_melting(setup, heat, fluids, initial)?;
    for &domain in &heat.domains {
        let region = Region::Domain(domain);
        let gradient: Vec<Expr> = (0..setup.problem.dimension())
            .map(|axis| temperature.derivative(0, axis))
            .collect();
        let mut flow = if setup.is_replaced(domain, "conductivity", temperature)? {
            vec![0.0.into(); gradient.len()]
        } else {
            setup.directional_product(domain, "conductivity", &gradient)?
        };
        if let Some(dissipation) = setup.dissipation(domain) {
            // Heat flows with the entropy, at the absolute temperature.
            let slopes = dissipation.by_slopes(temperature, gradient.len());
            for (flow, slope) in flow.iter_mut().zip(slopes) {
                *flow = &*flow + temperature.value(0) * slope;
            }
            dissipation.add_viscous_heat(setup, temperature);
        }
        let stream = fluids.stream(domain);
        let mut turbulent = Expr::constant(0.0);
        if let Some(viscosity) = fluids.eddy_viscosity(domain) {
            // Turbulence spreads heat almost as fast as momentum.
            let capacity =
                setup.property(domain, "density")? * setup.property(domain, "heat_capacity")?;
            turbulent = capacity * viscosity / TURBULENT_PRANDTL_NUMBER;
            for (flow, slope) in flow.iter_mut().zip(&gradient) {
                *flow = &*flow + &turbulent * slope;
            }
        }
        add_flux(&mut setup.problem, region, temperature, 0, &flow);
        let is_seeping = stream.is_some_and(|stream| stream.is_seeping);
        let material = setup.energy(domain).filter(|_| has_rates);
        if let Some(material) = &material {
            material.add_heat(setup, temperature);
        }
        // An energy can contain the heat capacity.
        let is_complete = material.is_some_and(|material| material.has_heat_capacity(temperature))
            && !setup.has_property(domain, "heat_capacity")?;
        if !is_complete && (has_rates || (stream.is_some() && !is_seeping)) {
            let capacity =
                setup.property(domain, "density")? * setup.property(domain, "heat_capacity")?;
            // Without a study in time, this helps to find the stationary flow.
            add_heat_storage(&mut setup.problem, region, temperature, &capacity);
        }
        if let Some(stream) = stream {
            // In a porous material, only the fluid moves.
            let [density, capacity] = if is_seeping {
                ["fluid_density", "fluid_heat_capacity"]
            } else {
                ["density", "heat_capacity"]
            };
            let capacity = setup.property(domain, density)? * setup.property(domain, capacity)?;
            let conductivity = setup.first_value(domain, "conductivity")? + turbulent;
            add_transport(setup, heat, stream, &capacity, &conductivity)?;
        }
        let inside = electric.and_then(|(_, currents)| currents.inside(domain));
        if let Some(Current { density, power }) = inside {
            add_heat_source(&mut setup.problem, region, temperature, power);
            if let Some(coefficient) = setup.optional_property(domain, "seebeck_coefficient")? {
                // The effect of Peltier, for absolute temperatures.
                let carried = &coefficient * temperature.value(0);
                let carried: Vec<Expr> = density.iter().map(|j| &carried * j).collect();
                let gradient: Vec<Expr> = carried.iter().map(|value| -value).collect();
                add_flux(&mut setup.problem, region, temperature, 0, &gradient);
                for (flow, carried) in flow.iter_mut().zip(&carried) {
                    *flow = &*flow - carried;
                }
            }
        }
        fluxes.push((domain, flow.iter().map(|value| -value).collect()));
        for (_, power) in induction.iter().filter(|(id, _)| *id == domain) {
            add_heat_source(&mut setup.problem, region, temperature, power);
        }
    }
    if let Some((electric, currents)) = electric {
        for (interface, conductance) in &currents.contacts {
            let mut sides = interface.sides.iter();
            if sides.all(|(_, domain)| heat.domains.contains(domain)) {
                let (problem, potential) = (&mut setup.problem, electric.potential.field);
                add_contact_heating(problem, interface, conductance, potential, temperature);
            }
        }
    }
    let mut layers = add_wall_layers(setup, heat, fluids)?;
    let flux = setup.piecewise_vector(&fluxes);
    setup.define_vector("q", &flux)?;
    setup.output("heat_flux", flux);
    read_initial(setup, heat, initial)?;

    if let Some(entry) = heat.section.get("source") {
        let power = entry.formula(&setup.names)?;
        for &domain in &heat.domains {
            add_heat_source(
                &mut setup.problem,
                Region::Domain(domain),
                temperature,
                &power,
            );
        }
    }
    for (section, target) in conditions(setup, "heat")? {
        let mut any = false;
        if let Some(entry) = section.get("temperature") {
            any = true;
            let value = entry.formula(&setup.given)?;
            for &boundary in boundaries(entry, &target)? {
                let layers = layers_at(setup, &mut layers, boundary, entry)?;
                if layers.is_empty() {
                    prescribe(setup, heat, section, &[boundary], &[Some(value.clone())])?;
                }
                for layer in layers {
                    if layer.is_interface {
                        let message = "Not allowed between turbulent flow and solid";
                        return Err(entry.error(message));
                    }
                    layer.given = Some(value.clone());
                }
            }
        }
        if let Some(entry) = section.get("contact_conductance") {
            any = true;
            let (_, names) = setup.load_regions(section, &target, &heat.domains)?;
            let conductance = entry.formula(&names)?;
            let quantity = (temperature, &heat.domains[..]);
            add_barrier(setup, entry, &target, quantity, &conductance)?;
        }
        let entries = ["source", "flux", "convection", "radiation"].map(|key| section.get(key));
        if entries.iter().any(Option::is_some) {
            any = true;
            let (regions, names) = setup.load_regions(section, &target, &heat.domains)?;
            let [source, flux, convection, radiation] = entries;
            if let (Some(entry), Target::Boundaries(_)) = (source, &target) {
                return Err(entry.error("Only available in domains; use \"flux\" on boundaries"));
            }
            if let Some(entry) = source {
                let power = entry.formula(&names)?;
                for &region in &regions {
                    add_heat_source(&mut setup.problem, region, temperature, &power);
                }
            }
            for entry in [flux, convection, radiation].into_iter().flatten() {
                let ids = boundaries(entry, &target)?;
                let count = if entry.key == "flux" { 1 } else { 2 };
                let values = entry.formulas(&names, count)?;
                for &boundary in ids {
                    // It reaches the wall, and the fluid gets what the wall does not lose.
                    let layers = layers_at(setup, &mut layers, boundary, entry)?;
                    let is_open = layers.iter().any(|layer| !layer.is_interface);
                    for layer in layers {
                        let gain = &mut layer.gain;
                        match (entry.key.as_str(), values.as_slice()) {
                            ("convection", [a, b]) => gain.convection.push([a.clone(), b.clone()]),
                            ("radiation", [a, b]) => gain.radiation.push([a.clone(), b.clone()]),
                            _ => gain.fluxes.extend(values.iter().cloned()),
                        }
                    }
                    if is_open {
                        continue;
                    }
                    for region in setup.wall_sides(section.line, boundary, &heat.domains)? {
                        let problem = &mut setup.problem;
                        match (entry.key.as_str(), values.as_slice()) {
                            ("convection", [a, b]) => {
                                add_convection(problem, region, temperature, a, b);
                            }
                            ("radiation", [a, b]) => {
                                add_radiation(problem, region, temperature, a, b);
                            }
                            _ => add_heat_source(problem, region, temperature, &values[0]),
                        }
                    }
                }
            }
        }
        any |= ["exterior", DISTANT]
            .iter()
            .any(|key| section.peek(key).is_some());
        if !any {
            let known = "temperature, flux, convection, radiation, exterior, source and contact_conductance";
            return Err(no_condition(section, known));
        }
    }
    for layer in layers.iter().filter(|layer| !layer.is_interface) {
        let region = Region::Side(layer.boundary, layer.domain);
        let fluid = temperature.value(0);
        let inflow = match &layer.given {
            Some(value) => &layer.transfer * (value - fluid),
            None => layer.gain.passing(&layer.transfer, &fluid),
        };
        add_heat_source(&mut setup.problem, region, temperature, &inflow);
        if layer.given.is_some() {
            let supply = (temperature, layer.boundary, region, inflow);
            setup.current_supplies.push(supply);
        }
    }
    Ok(())
}

/// The thin layer of turbulent flow next to a wall, which resists heat.
struct HeatLayer {
    boundary: BoundaryId,
    domain: DomainId,
    /// Heat per area and difference between the temperatures of wall and fluid.
    transfer: Expr,
    /// Whether there is heat conduction on the other side as well.
    is_interface: bool,
    /// The temperature of the wall, if it is prescribed.
    given: Option<Expr>,
    /// What the wall gains otherwise.
    gain: WallHeat,
}

/// The layers at a boundary, which must be next to turbulent flow everywhere or nowhere.
fn layers_at<'l>(
    setup: &Setup<'_>,
    layers: &'l mut [HeatLayer],
    boundary: BoundaryId,
    entry: &Entry,
) -> Result<Vec<&'l mut HeatLayer>, ModelError> {
    let found = layers.iter_mut().filter(|layer| layer.boundary == boundary);
    let found: Vec<&mut HeatLayer> = found.collect();
    let mesh = setup.problem.mesh();
    let mut facets = mesh.boundary_facets().iter();
    let is_apart = |facet: &weakform_mesh::BoundaryFacet| {
        let mut sides = mesh
            .facet_sides(facet)
            .map(|(cell, _)| mesh.cell_domain(cell));
        facet.boundary == boundary
            && !sides.any(|domain| found.iter().any(|layer| layer.domain == domain))
    };
    if !found.is_empty() && facets.any(is_apart) {
        let name = &mesh.boundary_names()[boundary.0];
        let message =
            format!("Boundary \"{name}\": partly next to turbulent flow; separate names required");
        return Err(entry.error(message));
    }
    Ok(found)
}

/// Lets the temperature change suddenly at walls next to turbulent flow.
fn add_wall_layers(
    setup: &mut Setup<'_>,
    heat: &Active<'_>,
    fluids: &Fluids,
) -> Result<Vec<HeatLayer>, ModelError> {
    let mut layers = Vec::new();
    for wall in &fluids.walls {
        let (boundary, domain) = (wall.boundary, wall.domain);
        if !heat.domains.contains(&domain) {
            continue;
        }
        let density = setup.property(domain, "density")?;
        let viscosity = setup.property(domain, "viscosity")? / &density;
        let capacity = density * setup.property(domain, "heat_capacity")?;
        let conductivity = setup.first_value(domain, "conductivity")?;
        let transfer = wall.turbulence.heat_transfer(
            &setup.problem,
            (wall.velocity, &wall.motion),
            &viscosity,
            &capacity,
            &conductivity,
        );
        let others = touching_domains(setup, &[domain], &heat.domains);
        let others = others.iter().filter(|(id, ..)| *id == boundary);
        let mut behind = None;
        for &(_, inside, outside) in others {
            if behind.is_some() {
                let name = &setup.problem.mesh().boundary_names()[boundary.0];
                let message = format!("Wall \"{name}\": several adjacent domains");
                return Err(ModelError::new(heat.section.line, message));
            }
            behind = Some(outside);
            setup.problem.separate(heat.field, &[boundary]);
            let problem = &mut setup.problem;
            add_layer_exchange(problem, boundary, [inside, outside], &transfer, heat.field);
        }
        setup.wall_layers.push(crate::setup::WallLayer {
            boundary,
            domain,
            outside: behind,
        });
        layers.push(HeatLayer {
            boundary,
            domain,
            transfer,
            is_interface: behind.is_some(),
            given: None,
            gain: WallHeat::default(),
        });
    }
    Ok(layers)
}

/// How the material of a solid behaves.
pub(crate) struct Body {
    pub motion: Option<Motion>,
    /// Electric displacement that stresses cause.
    charges: Vec<(DomainId, [Expr; 3])>,
    pub materials: Vec<Stiff>,
    /// Only for large deformations.
    pub deformation: Option<Deformation>,
}

fn add_solid(
    setup: &mut Setup<'_>,
    solid: &Active<'_>,
    (heat, porous): (Option<&Active<'_>>, Option<&Active<'_>>),
    electric: Option<&Electric<'_>>,
    (added_strain, bolts): (Option<Tensor>, &[Bolt<'_>]),
    study: StudyKind,
    initial: &mut Vec<Initial>,
) -> Result<Body, ModelError> {
    let displacement = solid.field;
    let dimension = setup.problem.dimension();
    let out_of_plane = match solid.section.get("out_of_plane") {
        None => OutOfPlane::Strain,
        Some(entry)
            if dimension == 3 || setup.problem.coordinates() == Coordinates::Axisymmetric =>
        {
            return Err(entry.error("Only available for 1D and 2D models"));
        }
        Some(entry) => match entry.value.as_str() {
            "strain" => OutOfPlane::Strain,
            "stress" => OutOfPlane::Stress,
            _ => return Err(entry.error("Valid values: \"strain\", \"stress\"")),
        },
    };
    let deformation = match solid.section.get("large_deformation") {
        None => None,
        Some(entry) => {
            entry.switch()?;
            if matches!(study, StudyKind::Buckling) {
                let message =
                    "Not compatible with a buckling study, which assumes small deformation";
                return Err(entry.error(message));
            }
            Some(if out_of_plane == OutOfPlane::Stress {
                let deformation = Deformation::of_sheet(&mut setup.problem, displacement);
                if let Some(thickening) = deformation.thickening {
                    setup.problem.restrict(thickening, &solid.domains);
                }
                deformation
            } else {
                Deformation::new(&mut setup.problem, displacement)
            })
        }
    };
    if let Some(entry) = solid
        .section
        .get("plastic_heating")
        .filter(|_| heat.is_none())
    {
        return Err(entry.error("[heat] required"));
    }
    let inelastic = create_inelastic(setup, solid, deformation.is_some(), study)?;
    constrain_axis(setup, solid);
    let motion = match solid.section.get("inertia") {
        None if matches!(study, StudyKind::Modes) => Some(Motion::Modes),
        None => None,
        Some(entry) => {
            entry.switch()?;
            let motion = create_motion(setup, solid, "velocity", study);
            let message = "Study with \"end\", \"modes\" or \"frequency\" required";
            Some(motion.ok_or_else(|| entry.error(message))?)
        }
    };
    {
        for &domain in &solid.domains {
            let is_tightened = bolts.iter().any(|bolt| bolt.domains.contains(&domain));
            if added_strain.is_none() && !is_tightened {
                continue;
            }
            let is_inelastic = inelastic.as_ref().is_some_and(|i| i.contains(domain));
            if is_inelastic || is_directional(setup, domain)? {
                let message = "Large deflection of plates and beams, and bolts not compatible with plasticity, creep, relaxation or anisotropic materials";
                return Err(ModelError::new(solid.section.line, message));
            }
        }
    }
    let mut stresses: Vec<(DomainId, Vec<Expr>)> = Vec::new();
    let mut equivalent = Vec::new();
    let mut materials: Vec<Stiff> = Vec::new();
    let mut charges = Vec::new();
    for &domain in &solid.domains {
        let region = Region::Domain(domain);
        if let Some(material) = setup.energy(domain) {
            if bolts.iter().any(|bolt| bolt.domains.contains(&domain)) {
                let message = "Bolts not compatible with \"energy\" of a material";
                return Err(ModelError::new(solid.section.line, message));
            }
            let mut stress = material.energy.stress(&setup.problem, displacement);
            if material.is_thin() {
                for (axis, row) in stress.iter_mut().enumerate().skip(dimension) {
                    row[axis] = 0.0.into();
                }
            }
            damp(setup, solid, domain, &stress, None, study)?;
            balance(setup, region, displacement, None, &stress);
            if let Some(motion) = motion {
                let density = setup.property(domain, "density")?;
                motion.add_inertia(&mut setup.problem, region, displacement, &density);
            }
            materials.push((domain, stress.clone(), material.stiffness(displacement)));
            stresses.push((domain, stress.iter().flatten().cloned().collect()));
            equivalent.push((domain, von_mises(&stress)));
            continue;
        }
        if is_directional(setup, domain)? {
            let inelastic = inelastic.as_ref().filter(|i| i.contains(domain));
            let place = (domain, out_of_plane, deformation.as_ref());
            let directional =
                add_directional(setup, solid, place, (heat, porous), electric, inelastic)?;
            let mut stress = directional.stress;
            damp(setup, solid, domain, &stress, deformation.as_ref(), study)?;
            if let Some(deformation) = &deformation {
                add_pore_pressure(setup, solid, porous, domain, deformation, &mut stress)?;
            }
            balance(setup, region, displacement, deformation.as_ref(), &stress);
            if matches!(study, StudyKind::Buckling) {
                add_buckling(&mut setup.problem, region, displacement, &stress);
            }
            charges.extend(directional.charge.map(|charge| (domain, charge)));
            materials.push((domain, stress.clone(), directional.stiffness));
            if let Some(deformation) = &deformation {
                stress = deformation.true_stress(&stress);
            }
            if let Some(motion) = motion {
                let density = setup.property(domain, "density")?;
                motion.add_inertia(&mut setup.problem, region, displacement, &density);
            }
            stresses.push((domain, stress.iter().flatten().cloned().collect()));
            equivalent.push((domain, von_mises(&stress)));
            continue;
        }
        let rubber = read_rubber(setup, solid, domain, deformation.is_some())?;
        let (youngs_modulus, poisson_ratio) = match &rubber {
            // Those for small strains, from which the stiffness of contacts follows.
            Some(rubber) => (rubber.youngs_modulus(), 0.5.into()),
            None => (
                setup.property(domain, "youngs_modulus")?,
                setup.property(domain, "poisson_ratio")?,
            ),
        };
        let stiffness = youngs_modulus.clone();
        let mut free_strain = Expr::constant(0.0);
        if let Some(heat) = heat.filter(|heat| heat.domains.contains(&domain))
            && let Some(expansion) = setup.optional_property(domain, "expansion")?
        {
            let reference = solid.section.reference_temperature(&setup.given)?;
            free_strain = thermal_strain(&expansion, &heat.field.value(0), &reference);
        }
        if deformation.is_none()
            && let Some(porous) = porous.filter(|porous| porous.domains.contains(&domain))
        {
            // The fluid pushes from inside like a strain that the solid would like
            // to have. Stresses are those of both together.
            let bulk = &youngs_modulus / (3.0 * (1.0 - 2.0 * &poisson_ratio));
            let pressure = biot_coefficient(setup, domain)? * porous.field.value(0);
            free_strain = free_strain + pressure / (3.0 * bulk);
        }
        let inelastic = inelastic.as_ref().filter(|i| i.contains(domain));
        let place = (domain, displacement, deformation.as_ref());
        let mut stress = if let (Some(rubber), Some(deformation)) = (&rubber, &deformation) {
            let free_stretch = 1.0 + free_strain;
            let tension = rubber.add_tension(
                setup,
                domain,
                deformation,
                &free_stretch,
                inelastic.is_some(),
            );
            if let Some(inelastic) = inelastic {
                let law = Law::Rubber {
                    energy: &rubber.energy,
                    shear_modulus: &(youngs_modulus / 3.0),
                    free_stretch: &free_stretch,
                };
                let mut stress = inelastic.add(setup, place, law, heat)?;
                let mean = deformation.pressure_stress(&-tension);
                for (stress, mean) in stress.iter_mut().flatten().zip(mean.iter().flatten()) {
                    *stress = &*stress + mean;
                }
                stress
            } else {
                deformation.rubber_stress(&rubber.energy, &tension, &free_stretch)
            }
        } else if let Some(inelastic) = inelastic {
            let material = Elasticity::new(youngs_modulus, poisson_ratio);
            let material = if deformation.is_some() {
                material.with_free_strain((1.0 + free_strain).ln())
            } else {
                material
                    .with_free_strain(free_strain)
                    .with_out_of_plane(out_of_plane)
            };
            inelastic.add(setup, place, Law::Linear(&material), heat)?
        } else if let Some(deformation) = &deformation {
            let free_stretch = 1.0 + free_strain;
            deformation.neo_hookean_stress(&youngs_modulus, &poisson_ratio, &free_stretch)
        } else {
            let bolt = bolts.iter().find(|bolt| bolt.domains.contains(&domain));
            let own = bolt.map(Bolt::strain);
            let material = Elasticity::new(youngs_modulus, poisson_ratio)
                .with_free_strain(free_strain)
                .with_added_strain(own.or_else(|| added_strain.clone()))
                .with_out_of_plane(out_of_plane);
            material.stress(&setup.problem, displacement)
        };
        damp(setup, solid, domain, &stress, deformation.as_ref(), study)?;
        if let Some(deformation) = &deformation {
            add_pore_pressure(setup, solid, porous, domain, deformation, &mut stress)?;
        }
        balance(setup, region, displacement, deformation.as_ref(), &stress);
        if matches!(study, StudyKind::Buckling) {
            add_buckling(&mut setup.problem, region, displacement, &stress);
        }
        materials.push((domain, stress.clone(), stiffness));
        if let Some(deformation) = &deformation {
            stress = deformation.true_stress(&stress);
        }
        if let Some(motion) = motion {
            let density = setup.property(domain, "density")?;
            motion.add_inertia(&mut setup.problem, region, displacement, &density);
        }
        stresses.push((domain, stress.iter().flatten().cloned().collect()));
        equivalent.push((domain, von_mises(&stress)));
    }
    let stress = setup.piecewise_vector(&stresses);
    let labels = match setup.problem.coordinates() {
        Coordinates::Cartesian => ["x", "y", "z"],
        Coordinates::Axisymmetric => ["r", "z", "t"],
    };
    for i in 0..3 {
        for j in i..3 {
            let name = format!("s{}{}", labels[i], labels[j]);
            setup.define(&name, stress[3 * i + j].clone())?;
        }
    }
    let equivalent = setup.piecewise(&equivalent);
    setup.define("von_mises", equivalent.clone())?;
    let pressure = sum((0..dimension).flat_map(|i| {
        let row = &stress[3 * i..3 * i + dimension];
        let row = row.iter().enumerate();
        row.map(move |(j, s)| -Expr::normal(i) * s * Expr::normal(j))
    }));
    setup.contact_pressure = Some(pressure.clone());
    setup.define_on_boundaries("contact_pressure", pressure);
    setup.output("stress", stress);
    setup.output("von_mises_stress", vec![equivalent]);
    read_initial(setup, solid, initial)?;
    Ok(Body {
        motion,
        charges,
        materials,
        deformation,
    })
}

/// Adds the forces of a stress, which is that per initial area for large deformations.
fn balance(
    setup: &mut Setup<'_>,
    region: Region,
    displacement: Field,
    deformation: Option<&Deformation>,
    stress: &Tensor,
) {
    let problem = &mut setup.problem;
    match deformation {
        Some(deformation) => deformation.add_stress(problem, region, displacement, stress),
        None => add_elasticity(problem, region, displacement, stress),
    }
}

/// A material that may stretch several times its length.
struct Rubber {
    /// Coefficients of the energy with powers of both invariants.
    energy: Vec<(Expr, [i32; 2])>,
    /// Without it, the volume does not change at all.
    bulk_modulus: Option<Expr>,
}

fn read_rubber(
    setup: &Setup<'_>,
    solid: &Active<'_>,
    domain: DomainId,
    is_large: bool,
) -> Result<Option<Rubber>, ModelError> {
    // The materials of Mooney, Rivlin and Yeoh.
    let laws: [(&str, &[[i32; 2]]); 2] = [
        ("mooney_rivlin", &[[1, 0], [0, 1]]),
        ("yeoh", &[[1, 0], [2, 0], [3, 0]]),
    ];
    let mut energy = Vec::new();
    for (name, powers) in laws {
        if !setup.has_property(domain, name)? {
            continue;
        }
        if !energy.is_empty() {
            let message = "\"mooney_rivlin\" and \"yeoh\" are mutually exclusive";
            return Err(ModelError::new(solid.section.line, message));
        }
        let values = setup.vector_property(domain, name, powers.len())?;
        let values = values.into_iter().flatten();
        energy = values.zip(powers.iter().copied()).collect();
    }
    if energy.is_empty() {
        return Ok(None);
    }
    if !is_large {
        let message = "Hyperelastic material requires \"large_deformation\" in [solid]";
        return Err(ModelError::new(solid.section.line, message));
    }
    Ok(Some(Rubber {
        energy,
        bulk_modulus: setup.optional_property(domain, "bulk_modulus")?,
    }))
}

impl Rubber {
    /// The stiffness at small strains.
    fn youngs_modulus(&self) -> Expr {
        let linear = self
            .energy
            .iter()
            .filter(|(_, powers)| powers[0] + powers[1] == 1);
        6.0 * sum(linear.map(|(coefficient, _)| coefficient.clone()))
    }

    /// Adds what keeps the volume and returns the mean stress for it.
    fn add_tension(
        &self,
        setup: &mut Setup<'_>,
        domain: DomainId,
        deformation: &Deformation,
        free_stretch: &Expr,
        is_inelastic: bool,
    ) -> Expr {
        // The mean stress jumps between materials.
        let name = &setup.problem.mesh().domain_names()[domain.0];
        let name = format!("tension_{name}");
        let tension = setup.problem.add_field(&name, 1, Element::Linear);
        setup.problem.restrict(tension, &[domain]);
        let compliance = match &self.bulk_modulus {
            Some(modulus) => 1.0 / modulus,
            None => 0.0.into(),
        };
        let region = Region::Domain(domain);
        let problem = &mut setup.problem;
        let shear_modulus = self.youngs_modulus() / 3.0;
        let moduli = (&compliance, is_inelastic.then_some(&shear_modulus));
        deformation.add_volume_constraint(problem, region, tension, moduli, free_stretch)
    }
}

/// Lets the fluid in the pores of a solid push against it and take up its place, for
/// deformations of any size. Stresses are those of both together.
fn add_pore_pressure(
    setup: &mut Setup<'_>,
    solid: &Active<'_>,
    porous: Option<&Active<'_>>,
    domain: DomainId,
    deformation: &Deformation,
    stress: &mut Tensor,
) -> Result<(), ModelError> {
    let Some(porous) = porous.filter(|porous| porous.domains.contains(&domain)) else {
        return Ok(());
    };
    let coefficient = biot_coefficient(setup, domain)?;
    let pressure = deformation.pressure_stress(&(&coefficient * porous.field.value(0)));
    for (stress, pressure) in stress.iter_mut().flatten().zip(pressure.iter().flatten()) {
        *stress = &*stress + pressure;
    }
    // Without a study in time, the solid does not move.
    let expansion = deformation.volume_rate(&setup.problem, solid.field);
    let density = balanced_density(setup, porous, domain)?;
    let slot = porous.field.value_slot(0);
    let region = Region::Domain(domain);
    setup
        .problem
        .add_term(region, slot, density * coefficient * expansion);
    Ok(())
}

/// Adds the damping that belongs to a material, if there is any.
fn damp(
    setup: &mut Setup<'_>,
    solid: &Active<'_>,
    domain: DomainId,
    stress: &Tensor,
    deformation: Option<&Deformation>,
    study: StudyKind,
) -> Result<(), ModelError> {
    let loss = setup.optional_property(domain, "loss_factor")?;
    let drag = setup.optional_property(domain, "mass_damping")?;
    let time = setup.optional_property(domain, "stiffness_damping")?;
    let loss = match study {
        // Natural frequencies are those without damping, and nothing moves in a
        // stationary state.
        StudyKind::Modes | StudyKind::Stationary | StudyKind::Buckling => return Ok(()),
        StudyKind::Harmonic(frequency) => loss.map(|loss| loss / frequency),
        StudyKind::Transient if loss.is_some() => {
            let message = "\"loss_factor\" only valid in frequency domain; time domain: \"mass_damping\", \"stiffness_damping\"";
            return Err(ModelError::new(solid.section.line, message));
        }
        StudyKind::Transient => None,
    };
    if loss.is_none() && drag.is_none() && time.is_none() {
        return Ok(());
    }
    let zero = || Expr::constant(0.0);
    let drag = match drag {
        Some(drag) => drag * setup.property(domain, "density")?,
        None => zero(),
    };
    let time = time.unwrap_or_else(zero) + loss.unwrap_or_else(zero);
    let (problem, region) = (&mut setup.problem, Region::Domain(domain));
    match deformation {
        Some(deformation) => {
            let rates = deformation.viscous_stress(problem, solid.field, stress, &time);
            deformation.add_stress(problem, region, solid.field, &rates);
            for i in 0..solid.field.components() {
                let term = &drag * solid.field.rate(i);
                problem.add_term(region, solid.field.value_slot(i), term);
            }
        }
        None => add_damping(problem, region, solid.field, stress, &time, &drag),
    }
    Ok(())
}

/// Reads springs and dampers that hold a boundary.
fn read_springs(
    setup: &mut Setup<'_>,
    solid: &Active<'_>,
    section: &Section,
    target: &Target,
    study: StudyKind,
) -> Result<bool, ModelError> {
    let dimension = setup.problem.dimension();
    let mut values = [Vec::new(), Vec::new()];
    for (key, values) in ["spring", "damper"].into_iter().zip(&mut values) {
        let Some(entry) = section.get(key) else {
            continue;
        };
        boundaries(entry, target)?;
        let is_useless = !study.has_rates();
        if key == "damper" && is_useless {
            let message = "Study with \"end\" or \"frequency\" required";
            return Err(entry.error(message));
        }
        let (_, names) = setup.load_regions(section, target, &solid.domains)?;
        *values = if split_list(&entry.value).len() == 1 {
            vec![entry.formula(&names)?; dimension]
        } else {
            entry.formulas(&names, dimension)?
        };
    }
    let [stiffness, drag] = values;
    if stiffness.is_empty() && drag.is_empty() {
        return Ok(false);
    }
    let (regions, _) = setup.load_regions(section, target, &solid.domains)?;
    for region in regions {
        add_springs(&mut setup.problem, region, solid.field, &stiffness, &drag);
    }
    Ok(true)
}

/// Lets electric and magnetic fields pull at a solid.
fn add_forces_of_fields(setup: &mut Setup<'_>, solid: &Active<'_>) -> Result<(), ModelError> {
    match solid.section.get("field_forces") {
        Some(entry) => {
            entry.switch()?;
            if setup.field_stresses.is_empty() {
                let message = "[magnetic] or [electric] with \"kind = static\" required";
                return Err(entry.error(message));
            }
        }
        // They belong to the energy.
        None => {
            let mut energies = setup.energies.iter();
            if !energies.any(|material| solid.domains.contains(&material.domain)) {
                return Ok(());
            }
        }
    }
    let stresses = setup.field_stresses.clone();
    let outside: Vec<DomainId> = stresses.iter().map(|(domain, _)| *domain).collect();
    let contacts = touching_domains(setup, &solid.domains, &outside);
    for (domain, stress) in &stresses {
        if solid.domains.contains(domain) {
            let region = Region::Domain(*domain);
            add_field_forces(&mut setup.problem, region, solid.field, stress);
            continue;
        }
        // A boundary can touch several domains of the solid.
        let mut boundaries: Vec<BoundaryId> = Vec::new();
        for &(boundary, _, outer) in &contacts {
            if outer == *domain && !boundaries.contains(&boundary) {
                boundaries.push(boundary);
            }
        }
        for boundary in boundaries {
            let side = Region::Side(boundary, *domain);
            add_outer_field_forces(&mut setup.problem, side, solid.field, stress);
        }
    }
    // Here, the normal points away from the solid.
    for (boundary, domain, stress) in setup.outer_stresses.clone() {
        if solid.domains.contains(&domain) {
            let stress = stress.map(|row| row.map(|value| -value));
            let side = Region::Side(boundary, domain);
            add_outer_field_forces(&mut setup.problem, side, solid.field, &stress);
        }
    }
    Ok(())
}

/// What a material whose properties depend on the direction adds to a solid.
struct Directional {
    stress: Tensor,
    /// Typical stiffness.
    stiffness: Expr,
    /// Electric displacement due to stress.
    charge: Option<[Expr; 3]>,
}

pub(crate) fn is_directional(setup: &Setup<'_>, domain: DomainId) -> Result<bool, ModelError> {
    for name in ["youngs_modulus", "poisson_ratio", "expansion"] {
        if setup.is_list(domain, name)? {
            return Ok(true);
        }
    }
    Ok(setup.has_property(domain, "shear_modulus")?
        || setup.has_property(domain, "piezoelectric")?)
}

/// The elastic law of a material whose properties depend on the direction, with all strains
/// that it would like to have, and what makes it piezoelectric.
pub(crate) fn directional_material(
    setup: &Setup<'_>,
    solid: &Active<'_>,
    domain: DomainId,
    (heat, electrostatic): (Option<&Active<'_>>, Option<&Active<'_>>),
) -> Result<(Orthotropic, Option<Piezoelectric>), ModelError> {
    let triple = |name: &str| -> Result<[Expr; 3], ModelError> {
        let values = setup.list_property(domain, name, 3)?;
        Ok(std::array::from_fn(|i| values[i].clone()))
    };
    let youngs_moduli = triple("youngs_modulus")?;
    let poisson_ratios = triple("poisson_ratio")?;
    let is_uniform =
        !setup.is_list(domain, "youngs_modulus")? && !setup.is_list(domain, "poisson_ratio")?;
    let shear_moduli = if is_uniform && !setup.has_property(domain, "shear_modulus")? {
        std::array::from_fn(|_| &youngs_moduli[0] / (2.0 * (1.0 + &poisson_ratios[0])))
    } else {
        triple("shear_modulus")?
    };
    let angle = setup.material_angle(domain)?;
    let mut free_strain = diagonal([0.0, 0.0, 0.0].map(Expr::constant));
    if let Some(heat) = heat.filter(|heat| heat.domains.contains(&domain))
        && setup.has_property(domain, "expansion")?
    {
        let reference = solid.section.reference_temperature(&setup.given)?;
        let temperature = heat.field.value(0);
        let strains = triple("expansion")?;
        let strains = strains.map(|value| thermal_strain(&value, &temperature, &reference));
        free_strain = diagonal(strains);
        if let Some(angle) = &angle {
            free_strain = turned(&free_strain, &-angle);
        }
    }
    let mut piezoelectric = None;
    if setup.has_property(domain, "piezoelectric")?
        && let Some(electric) = electrostatic.filter(|active| active.domains.contains(&domain))
    {
        let direction = setup.direction(domain, "polarization")?;
        let length = magnitude(&direction);
        let material = Piezoelectric {
            coefficients: triple("piezoelectric")?,
            polarization: direction.map(|value| value / &length),
        };
        let known = electric_field(&setup.problem, electric.field);
        let field = std::array::from_fn(|i| known.get(i).cloned().unwrap_or_else(|| 0.0.into()));
        let strain = material.free_strain(&field);
        for (row, other) in free_strain.iter_mut().zip(&strain) {
            for (value, other) in row.iter_mut().zip(other) {
                *value = &*value + other;
            }
        }
        piezoelectric = Some(material);
    }
    let material = Orthotropic {
        youngs_moduli,
        poisson_ratios,
        shear_moduli,
        free_strain,
        angle,
        out_of_plane: OutOfPlane::Strain,
    };
    Ok((material, piezoelectric))
}

fn add_directional(
    setup: &mut Setup<'_>,
    solid: &Active<'_>,
    (domain, out_of_plane, deformation): (DomainId, OutOfPlane, Option<&Deformation>),
    (heat, porous): (Option<&Active<'_>>, Option<&Active<'_>>),
    electric: Option<&Electric<'_>>,
    inelastic: Option<&Inelastic>,
) -> Result<Directional, ModelError> {
    let electric = electric.filter(|electric| electric.potential.domains.contains(&domain));
    if let Some(electric) = electric.filter(|electric| electric.is_conducting)
        && setup.has_property(domain, "piezoelectric")?
    {
        let message = "Piezoelectric material requires \"kind = static\"";
        return Err(ModelError::new(electric.potential.section.line, message));
    }
    let others = (heat, electric.map(|electric| &electric.potential));
    let (mut material, piezoelectric) = directional_material(setup, solid, domain, others)?;
    if deformation.is_none() {
        material.out_of_plane = out_of_plane;
    }
    let stiffness = sum(material.youngs_moduli.iter().cloned()) / 3.0;
    let stress = match deformation {
        Some(_) if let Some(inelastic) = inelastic => inelastic.add(
            setup,
            (domain, solid.field, deformation),
            Law::Linear(&material),
            heat,
        )?,
        Some(deformation) => {
            let stress = material.stress_for(&setup.problem, &deformation.strain());
            deformation.nominal_stress(&stress)
        }
        None => {
            if let Some(porous) = porous.filter(|porous| porous.domains.contains(&domain)) {
                // The fluid pushes from inside like a strain that the solid would like to have.
                let pressure = biot_coefficient(setup, domain)? * porous.field.value(0);
                let swelling = material.swelling(&pressure);
                let free = material.free_strain.iter_mut().flatten();
                for (free, swelling) in free.zip(swelling.iter().flatten()) {
                    *free = &*free + swelling;
                }
            }
            match inelastic {
                Some(inelastic) => inelastic.add(
                    setup,
                    (domain, solid.field, None),
                    Law::Linear(&material),
                    heat,
                )?,
                None => material.stress(&setup.problem, solid.field),
            }
        }
    };
    let charge = piezoelectric.zip(electric).map(|(material, electric)| {
        let Some(deformation) = deformation else {
            return material.displacement(&stress);
        };
        // The equations of the field are converted to the current shape later.
        let flux = material.displacement(&deformation.material_stress(&stress));
        let potential = electric.potential.field;
        let dimension = setup.problem.dimension();
        let flux = deformation.current_flux(&flux);
        flux.map(|flux| deformation.by_current_position(&flux, potential, dimension))
    });
    Ok(Directional {
        stress,
        stiffness,
        charge,
    })
}

/// Reads what acts on a solid, which may depend on the results of all other physics.
fn load_solid(
    setup: &mut Setup<'_>,
    solid: &Active<'_>,
    body: &Body,
    study: StudyKind,
) -> Result<(), ModelError> {
    let dimension = setup.problem.dimension();
    if let Some(entry) = solid.section.get("force") {
        let force = entry.formulas(&setup.names, dimension)?;
        let regions: Vec<Region> = solid.domains.iter().map(|&d| Region::Domain(d)).collect();
        add_force_everywhere(setup, solid, &regions, &force);
    }
    let mut has_contact = false;
    for (section, target) in conditions(setup, "solid")? {
        let mut any = false;
        let mut values = None;
        if let Some(entry) = section.get("fixed") {
            entry.switch()?;
            values = Some((entry, vec![Some(Expr::constant(0.0)); dimension]));
        }
        if let Some(entry) = section.get("displacement") {
            if values.is_some() {
                return Err(entry.error("Not compatible with \"fixed\""));
            }
            values = Some((entry, components(entry, &setup.given, dimension)?));
        }
        if let Some((entry, values)) = values {
            any = true;
            prescribe(setup, solid, section, boundaries(entry, &target)?, &values)?;
        }
        any |= read_forces(setup, solid, section, &target, body.deformation.as_ref())?;
        any |= read_springs(setup, solid, section, &target, study)?;
        if read_contact(setup, solid, section, &target, body, study)? {
            any = true;
            has_contact = true;
        }
        if !any {
            let known =
                "fixed, displacement, force, pressure, spring, damper, contact and contact_with";
            return Err(no_condition(section, known));
        }
    }
    if has_contact && !matches!(study, StudyKind::Transient) {
        // A body may be loose until it touches another one.
        let length = extent(setup.problem.mesh()).into_iter().fold(0.0, f64::max);
        for (domain, _, stiffness) in &body.materials {
            let region = Region::Domain(*domain);
            add_support(&mut setup.problem, region, solid.field, stiffness, length);
        }
        setup.can_approach = true;
    }
    Ok(())
}

/// How a quantity with inertia changes in the study, if it does.
pub(crate) fn create_motion(
    setup: &mut Setup<'_>,
    active: &Active<'_>,
    rate_name: &str,
    study: StudyKind,
) -> Option<Motion> {
    match study {
        StudyKind::Stationary | StudyKind::Buckling => None,
        StudyKind::Modes => Some(Motion::Modes),
        StudyKind::Harmonic(frequency) => Some(Motion::Harmonic(frequency)),
        StudyKind::Transient => {
            let element = setup.problem.element(active.field);
            let count = active.field.components();
            let rate = setup.problem.add_field(rate_name, count, element);
            if active.domains.is_empty() {
                let problem = &mut setup.problem;
                problem.restrict_to_boundaries(rate, &active.boundaries);
            } else if !setup.is_everywhere(&active.domains) {
                setup.problem.restrict(rate, &active.domains);
            }
            Some(Motion::Transient(rate))
        }
    }
}

/// Adds sound, which acts on solids that have inertia.
fn add_sound_waves(
    setup: &mut Setup<'_>,
    sound: &Active<'_>,
    solid: Option<(&Active<'_>, Motion)>,
    study: StudyKind,
    initial: &mut Vec<Initial>,
) -> Result<(), ModelError> {
    let pressure = sound.field;
    let Some(motion) = create_motion(setup, sound, "sound_pressure_rate", study) else {
        let message = "[sound] requires a study with \"end\", \"modes\" or \"frequency\"";
        return Err(ModelError::new(sound.section.line, message));
    };
    let mut densities = Vec::new();
    for &domain in &sound.domains {
        let density = setup.property(domain, "density")?;
        let speed = setup.property(domain, "sound_speed")?;
        let region = Region::Domain(domain);
        add_sound(
            &mut setup.problem,
            region,
            pressure,
            motion,
            &density,
            &speed,
        );
        densities.push((domain, density));
    }
    if let StudyKind::Harmonic(frequency) = study {
        // The product of the pressure and the velocity at the same moment. The velocity is
        // `i` times the gradient by the density and the angular frequency.
        let density = setup.piecewise(&densities);
        let axes = 0..setup.problem.dimension();
        let intensity = axes.map(|axis| {
            let later = pressure.derivative_rate(0, axis) / frequency;
            pressure.value(0) * later / (frequency * &density)
        });
        let intensity: Vec<Expr> = intensity.collect();
        for (axis, value) in setup.axes().iter().zip(&intensity) {
            let name = format!("I{axis}");
            setup.names.entry(name).or_insert_with(|| value.clone());
        }
        setup.output("sound_intensity", intensity);
    }
    read_initial(setup, sound, initial)?;
    let mut contacts = Vec::new();
    if let Some((solid, motion_of_solid)) = solid {
        if let Some(domain) = sound.domains.iter().find(|id| solid.domains.contains(id)) {
            let name = &setup.problem.mesh().domain_names()[domain.0];
            let message = format!("[sound] and [solid] both active in \"{name}\"");
            return Err(ModelError::new(sound.section.line, message));
        }
        contacts = find_contacts(setup, sound, solid)?;
        for &(boundary, domain) in &contacts {
            let side = Region::Side(boundary, domain);
            let displacement = solid.field;
            add_sound_contact(
                &mut setup.problem,
                side,
                pressure,
                displacement,
                motion_of_solid,
            );
        }
    }
    for (section, target) in conditions(setup, "sound")? {
        let mut any = false;
        if let Target::Boundaries(ids) = &target
            && contacts.iter().any(|(contact, _)| ids.contains(contact))
        {
            let message = "Acoustic-structure interface; no condition required";
            return Err(ModelError::new(section.line, message));
        }
        if let Some(entry) = section.get("pressure") {
            any = true;
            let value = Some(entry.formula(&setup.given)?);
            prescribe(setup, sound, section, boundaries(entry, &target)?, &[value])?;
        }
        if let Some(entry) = section.get("velocity") {
            any = true;
            boundaries(entry, &target)?;
            let (regions, _) = setup.load_regions(section, &target, &sound.domains)?;
            let mut names = setup.given.clone();
            setup.define_normal(&mut names);
            let velocity = entry.formula(&names)?;
            let acceleration = match study {
                StudyKind::Harmonic(frequency) => frequency * imaginary_unit() * velocity,
                _ => velocity.derivative(Symbol::Time),
            };
            for region in regions {
                add_sound_source(&mut setup.problem, region, pressure, &acceleration);
            }
        }
        let kinds = ["open", "impedance", "exterior"].map(|key| section.peek(key));
        let mut kinds = kinds.into_iter().flatten();
        if let (Some(first), Some(second)) = (kinds.next(), kinds.next()) {
            let message = format!("Not compatible with \"{}\"", first.key);
            return Err(second.error(message));
        }
        let open = section.get("open");
        if let Some(entry) = open.or(section.get("impedance")) {
            any = true;
            boundaries(entry, &target)?;
            let Target::Boundaries(ids) = &target else {
                continue;
            };
            if matches!(study, StudyKind::Modes | StudyKind::Buckling) {
                return Err(entry.error("Not supported in eigenfrequency studies"));
            }
            for &id in ids {
                for &domain in &sound.domains {
                    // Every domain has its own impedance.
                    if !touches(setup, id, domain) {
                        continue;
                    }
                    let impedance = if open.is_some() {
                        entry.switch()?;
                        let density = setup.property(domain, "density")?;
                        density * setup.property(domain, "sound_speed")?
                    } else {
                        entry.formula(&setup.given)?
                    };
                    let side = Region::Side(id, domain);
                    add_sound_absorption(&mut setup.problem, side, pressure, &impedance);
                }
            }
        }
        any |= ["exterior", "incoming"]
            .iter()
            .any(|key| section.peek(key).is_some());
        if !any {
            let known = "pressure, velocity, open, impedance and exterior";
            return Err(no_condition(section, known));
        }
    }
    Ok(())
}

/// Whether a boundary has facets at a domain.
pub(crate) fn touches(setup: &Setup<'_>, boundary: BoundaryId, domain: DomainId) -> bool {
    let mesh = setup.problem.mesh();
    let mut facets = mesh
        .boundary_facets()
        .iter()
        .filter(|f| f.boundary == boundary);
    facets.any(|facet| {
        mesh.facet_sides(facet)
            .any(|(cell, _)| mesh.cell_domain(cell) == domain)
    })
}

fn create_electric<'a>(setup: &mut Setup<'a>) -> Result<Option<Electric<'a>>, ModelError> {
    let Some(potential) = create(
        setup,
        "electric",
        "electric_potential",
        Element::Quadratic,
        |_| 1,
    )?
    else {
        return Ok(None);
    };
    let kind = potential.section.require("kind")?;
    let is_conducting = match kind.value.as_str() {
        "currents" => true,
        "static" => false,
        _ => return Err(kind.error("Valid values: \"currents\", \"static\"")),
    };
    setup.define_unknown("V", potential.field, 0)?;
    setup.electrostatic = (!is_conducting).then_some(potential.field);
    let field = electric_field(&setup.problem, potential.field);
    setup.define_vector("E", &field)?;
    setup.define("E", magnitude(&field))?;
    setup.output("electric_field", field);
    Ok(Some(Electric {
        potential,
        is_conducting,
    }))
}

/// Adds the divergence of a flux to the equation of a potential.
fn add_outflow(setup: &mut Setup<'_>, region: Region, field: Field, flux: &[Expr]) {
    let flux: Vec<Expr> = flux.iter().map(|value| -value).collect();
    add_flux(&mut setup.problem, region, field, 0, &flux);
}

/// The current due to a field and, in thermoelectric materials, to differences in
/// temperature.
fn current_density(
    setup: &Setup<'_>,
    domain: DomainId,
    field: &[Expr],
    heat: Option<&Active<'_>>,
) -> Result<Vec<Expr>, ModelError> {
    let mut driving = field.to_vec();
    if let Some(heat) = heat
        && heat.domains.contains(&domain)
        && let Some(coefficient) = setup.optional_property(domain, "seebeck_coefficient")?
    {
        let axes = 0..setup.problem.dimension();
        for (axis, value) in axes.zip(&mut driving) {
            *value = &*value - &coefficient * heat.field.derivative(0, axis);
        }
    }
    setup.directional_product(domain, "electrical_conductivity", &driving)
}

/// The currents in conductors, as far as they heat them.
#[derive(Default)]
struct Currents {
    inside: Vec<(DomainId, Current)>,
    /// Interfaces that resist the current, with their conductance.
    contacts: Vec<(Interface, Expr)>,
}

impl Currents {
    fn inside(&self, domain: DomainId) -> Option<&Current> {
        let mut inside = self.inside.iter();
        inside.find_map(|(id, current)| (*id == domain).then_some(current))
    }
}

struct Current {
    /// Along the axes of the model.
    density: Vec<Expr>,
    /// What it takes from the field that the moving conductor feels, per volume.
    power: Expr,
}

/// Fluids in which currents may flow.
#[derive(Clone, Copy)]
pub(crate) struct MovingConductors<'a> {
    gas: Option<&'a GasFlow<'a>>,
    flow: Option<&'a Active<'a>>,
}

impl MovingConductors<'_> {
    /// The velocity in a domain along the axes of the model.
    pub fn velocity(&self, domain: DomainId) -> Option<Vec<Expr>> {
        if let Some(gas) = self.gas.filter(|gas| gas.active.domains.contains(&domain)) {
            return Some(gas.gas.primitive(gas.seen).1);
        }
        let flow = self.flow.filter(|flow| flow.domains.contains(&domain));
        flow.map(|flow| velocity_of(flow.field))
    }

    pub fn is_gas(&self, domain: DomainId) -> bool {
        self.gas
            .is_some_and(|gas| gas.active.domains.contains(&domain))
    }

    pub fn add_force(&self, setup: &mut Setup<'_>, domain: DomainId, force: &[Expr]) {
        let region = Region::Domain(domain);
        if let Some(gas) = self.gas.filter(|gas| gas.active.domains.contains(&domain)) {
            let region = Region::Domain(setup.gas_mesh.copy(domain));
            add_gas_force(
                &mut setup.problem,
                region,
                gas.active.field,
                &gas.gas,
                force,
            );
        } else if let Some(flow) = self.flow.filter(|flow| flow.domains.contains(&domain)) {
            let force = balanced(setup, flow, domain, force);
            add_force_everywhere(setup, flow, &[region], &force);
        }
    }
}

/// A vector with three components at right angles, of which the model describes the first ones.
fn in_space(vector: &[Expr]) -> [Expr; 3] {
    std::array::from_fn(|i| vector.get(i).cloned().unwrap_or_else(|| 0.0.into()))
}

/// Reads a given magnetic flux density, with the components along the axes of the model first.
fn read_magnetic_field(
    setup: &Setup<'_>,
    electric: &Electric<'_>,
) -> Result<Option<[Expr; 3]>, ModelError> {
    let Some(entry) = electric.potential.section.get("magnetic_field") else {
        return Ok(None);
    };
    if !electric.is_conducting {
        return Err(entry.error("\"kind = currents\" required"));
    }
    let values = entry.formulas(&setup.names, 3)?;
    let [x, y, z] = [0, 1, 2].map(|i| values[i].clone());
    Ok(Some(match setup.is_axisymmetric() {
        // The angle grows from z to r and not from r to z.
        true => [x, z, -y],
        false => [x, y, z],
    }))
}

fn add_electric(
    setup: &mut Setup<'_>,
    electric: &Electric<'_>,
    (heat, fluids): (Option<&Active<'_>>, &MovingConductors<'_>),
    charges: &[(DomainId, [Expr; 3])],
    study: StudyKind,
    initial: &mut Vec<Initial>,
) -> Result<Currents, ModelError> {
    let active = &electric.potential;
    let field = electric_field(&setup.problem, active.field);
    let magnetic = read_magnetic_field(setup, electric)?;
    let displaces = match active.section.get("displacement_current") {
        Some(entry) if !electric.is_conducting => {
            return Err(entry.error("\"kind = currents\" required"));
        }
        Some(entry) => {
            entry.switch()?;
            true
        }
        None => false,
    };
    let mut fluxes = Vec::new();
    let mut inside = Vec::new();
    let mut forces = Vec::new();
    for &domain in &active.domains {
        let region = Region::Domain(domain);
        let mut flux: Vec<Expr>;
        if electric.is_conducting {
            let power: Expr;
            let velocity = magnetic.as_ref().and_then(|_| fluids.velocity(domain));
            if let Some((magnetic, velocity)) = magnetic.as_ref().zip(velocity) {
                // Currents across the plane of the model meet no resistance elsewhere.
                let moved = motional_field(&in_space(&velocity), magnetic);
                let field = in_space(&field);
                let felt: Vec<Expr> = field.iter().zip(&moved).map(|(e, m)| e + m).collect();
                let current = current_density(setup, domain, &felt, heat)?;
                power = sum(felt.iter().zip(&current).map(|(e, j)| e * j));
                let force = lorentz_force(&in_space(&current), magnetic);
                let force = force[..velocity.len()].to_vec();
                fluids.add_force(setup, domain, &force);
                forces.push((domain, force));
                flux = current[..velocity.len()].to_vec();
            } else {
                flux = if setup.is_replaced(domain, "electrical_conductivity", active.field)? {
                    vec![0.0.into(); field.len()]
                } else {
                    current_density(setup, domain, &field, heat)?
                };
                power = sum(field.iter().zip(&flux).map(|(e, j)| e * j));
            }
            // What carries heat along according to the properties.
            let density = flux.clone();
            let mut power = power;
            if let Some(dissipation) = setup.dissipation(domain) {
                let slopes = dissipation.by_slopes(active.field, field.len());
                for ((flux, slope), field) in flux.iter_mut().zip(slopes).zip(&field) {
                    // The field is minus the slope of the potential.
                    *flux = &*flux - &slope;
                    power = power - slope * field;
                }
            }
            let mut total = flux.clone();
            // Changing fields also cause a displacement current.
            if let StudyKind::Harmonic(frequency) = study
                && setup.has_property(domain, "relative_permittivity")?
            {
                let displaced =
                    setup.directional_product(domain, "relative_permittivity", &field)?;
                let factor = frequency * imaginary_unit() * VACUUM_PERMITTIVITY;
                for (total, displaced) in total.iter_mut().zip(displaced) {
                    *total = &*total + &factor * displaced;
                }
            }
            if displaces && matches!(study, StudyKind::Transient) {
                let axes = 0..field.len();
                let rates = axes.map(|axis| -active.field.derivative_rate(0, axis));
                let rates: Vec<Expr> = rates.collect();
                let displaced = match setup.has_property(domain, "relative_permittivity")? {
                    true => setup.directional_product(domain, "relative_permittivity", &rates)?,
                    false => rates,
                };
                for (total, displaced) in total.iter_mut().zip(displaced) {
                    *total = &*total + VACUUM_PERMITTIVITY * displaced;
                }
            }
            inside.push((domain, Current { density, power }));
            add_outflow(setup, region, active.field, &total);
        } else {
            flux = if setup.has_property(domain, "relative_permittivity")? {
                setup.directional_product(domain, "relative_permittivity", &field)?
            } else {
                field.clone()
            };
            for value in &mut flux {
                *value = VACUUM_PERMITTIVITY * &*value;
            }
            for (_, charge) in charges.iter().filter(|(id, _)| *id == domain) {
                for (value, charge) in flux.iter_mut().zip(charge) {
                    *value = &*value + charge;
                }
            }
            let mut stress = field_stress(&field, &flux);
            if let Some(material) = setup.energy(domain) {
                flux = material.energy.displacement(&setup.problem, active.field);
                stress = material
                    .energy
                    .electric_stress(&setup.problem, active.field);
            }
            add_outflow(setup, region, active.field, &flux);
            setup.field_stresses.push((domain, stress));
        }
        fluxes.push((domain, flux));
    }
    let flux = setup.piecewise_vector(&fluxes);
    if electric.is_conducting {
        setup.define_vector("J", &flux)?;
        setup.output("current_density", flux);
        let powers = inside.iter();
        let powers = powers.map(|(domain, current)| (*domain, current.power.clone()));
        let power = setup.piecewise(&powers.collect::<Vec<_>>());
        setup.define("joule_heating", power)?;
        if magnetic.is_some() {
            let force = setup.piecewise_vector(&forces);
            setup.define_vector("lorentz_", &force)?;
            setup.output("lorentz_force", force);
        }
    } else {
        setup.define_vector("D", &flux)?;
        setup.output("electric_displacement", flux);
    }
    read_initial(setup, active, initial)?;

    // Sources are charges or currents, depending on the kind.
    let (key, wrong_key) = if electric.is_conducting {
        ("current_density", "charge_density")
    } else {
        ("charge_density", "current_density")
    };
    let mut contacts = Vec::new();
    for (section, target) in conditions(setup, "electric")? {
        let mut any = false;
        if let Some(entry) = section.get("potential") {
            any = true;
            let value = Some(entry.formula(&setup.given)?);
            prescribe(
                setup,
                active,
                section,
                boundaries(entry, &target)?,
                &[value],
            )?;
        }
        any |= add_electrode(setup, electric, section, &target)?;
        if let Some(entry) = section.get("contact_conductance") {
            any = true;
            if !electric.is_conducting {
                return Err(entry.error("\"kind = currents\" required"));
            }
            let (_, names) = setup.load_regions(section, &target, &active.domains)?;
            let conductance = entry.formula(&names)?;
            let quantity = (active.field, &active.domains[..]);
            for contact in add_barrier(setup, entry, &target, quantity, &conductance)? {
                contacts.push((contact, conductance.clone()));
            }
        }
        if let Some(entry) = section.get(wrong_key) {
            return Err(entry.error(format!("Use \"{key}\" for this formulation")));
        }
        if let Some(entry) = section.get(key) {
            any = true;
            let (regions, names) = setup.load_regions(section, &target, &active.domains)?;
            let density = entry.formula(&names)?;
            for region in regions {
                add_charge(&mut setup.problem, region, active.field, &density);
            }
        }
        any |= section.peek("exterior").is_some();
        if !any {
            let known =
                format!("potential, floating, circuit, contact_conductance, exterior and {key}");
            return Err(no_condition(section, &known));
        }
    }
    Ok(Currents { inside, contacts })
}

/// Adds a conductor whose potential is not known, but the same everywhere.
fn add_electrode(
    setup: &mut Setup<'_>,
    electric: &Electric<'_>,
    section: &Section,
    target: &Target,
) -> Result<bool, ModelError> {
    let (key, wrong_key) = if electric.is_conducting {
        ("current", "charge")
    } else {
        ("charge", "current")
    };
    if let Some(entry) = section.get(wrong_key) {
        return Err(entry.error(format!("Use \"{key}\" for this formulation")));
    }
    let entries = [key, "floating", "circuit"].map(|key| section.get(key));
    let mut given = entries.iter().flatten();
    let Some(entry) = given.next() else {
        return Ok(false);
    };
    if let Some(other) = given.next().copied().or(section.get("potential")) {
        return Err(other.error(format!("Not compatible with \"{}\"", entry.key)));
    }
    let active = &electric.potential;
    let targets = boundaries(entry, target)?;
    let mut regions = Vec::new();
    for &boundary in targets {
        regions.extend(setup.sides(section.line, boundary, &active.domains)?);
    }
    let area = total_area(setup, &regions)?;
    let mut names = setup.given.clone();
    names.extend(setup.global_names.clone());
    let supply = match entry.key.as_str() {
        "floating" => {
            entry.switch()?;
            None
        }
        "circuit" => {
            if !electric.is_conducting {
                return Err(entry.error("\"kind = currents\" required"));
            }
            let values = entry.formulas(&names, 2)?;
            Some((&values[0] - active.field.value(0)) / &values[1])
        }
        _ => Some(entry.formula(&names)?),
    };
    setup.conductors.push((active.field, targets.to_vec()));
    if let Some(supply) = supply {
        let density = supply / area;
        for region in regions {
            let (Region::Boundary(boundary) | Region::Side(boundary, _)) = region else {
                continue;
            };
            let field = active.field;
            setup.final_terms.push((region, field, density.clone()));
            setup
                .supplies
                .push((field, boundary, region, density.clone()));
        }
    }
    Ok(true)
}

fn create_magnetic<'a>(
    setup: &mut Setup<'a>,
    study: StudyKind,
) -> Result<Option<Magnetic<'a>>, ModelError> {
    let Some(section) = setup.document.section("magnetic") else {
        return Ok(None);
    };
    let angular_frequency = match section.get("frequency") {
        Some(entry) if matches!(study, StudyKind::Harmonic(_)) => {
            return Err(entry.error("Frequency already defined in [study]"));
        }
        Some(entry) => Some(TAU * entry.positive(&setup.given)?),
        None => None,
    };
    let mut parts = vec![create_magnetic_part(setup, section, "")?];
    if angular_frequency.is_some() {
        parts.push(create_magnetic_part(setup, section, "_im")?);
    }
    let mut components = Vec::new();
    for (part, suffix) in parts.iter().zip(["", "_im"]) {
        let flux_density = flux_density(&setup.problem, part.potential.field);
        for (axis, value) in magnetic_axes(setup).iter().zip(&flux_density) {
            setup.define(&format!("B{axis}{suffix}"), value.clone())?;
        }
        components.extend(flux_density.iter().cloned());
        setup.output(&format!("magnetic_flux_density{suffix}"), flux_density);
    }
    setup.define("B", magnitude(&components))?;
    let coils = create_coils(setup, &parts[0].potential.domains, parts.len())?;
    Ok(Some(Magnetic {
        parts,
        angular_frequency,
        coils,
        joints: Vec::new(),
    }))
}

/// Directions of the components of a magnetic field.
fn magnetic_axes(setup: &Setup<'_>) -> &'static [&'static str] {
    match setup.problem.dimension() {
        1 => &["y"],
        _ => setup.axes(),
    }
}

/// Creates the unknowns for a magnetic field, or for one part of a complex one.
fn create_magnetic_part<'a>(
    setup: &mut Setup<'a>,
    section: &'a Section,
    suffix: &str,
) -> Result<MagneticPart<'a>, ModelError> {
    let name = format!("magnetic_potential{suffix}");
    match setup.problem.dimension() {
        1 | 2 => {
            let potential = create(setup, "magnetic", &name, Element::Quadratic, |_| 1)?;
            let potential = potential.expect("the section exists");
            setup.define_unknown(&format!("A{suffix}"), potential.field, 0)?;
            Ok(MagneticPart {
                potential,
                gauge: None,
            })
        }
        _ => {
            let element = match section.get("order") {
                None => Element::QuadraticEdge,
                Some(entry) => match entry.value.as_str() {
                    "1" => Element::Edge,
                    "2" => Element::QuadraticEdge,
                    _ => return Err(entry.error("Valid values: 1, 2")),
                },
            };
            let potential = create_field(setup, section, &name, 3, element)?;
            for (i, axis) in setup.axes().iter().enumerate() {
                setup.define(&format!("A{axis}{suffix}"), potential.field.value(i))?;
            }
            let name = format!("gauge{suffix}");
            let gauge = setup.problem.add_field(&name, 1, gauge_element(element));
            if !setup.is_everywhere(&potential.domains) {
                setup.problem.restrict(gauge, &potential.domains);
            }
            Ok(MagneticPart {
                potential,
                gauge: Some(gauge),
            })
        }
    }
}

/// Adds the magnetic field and returns the heat that induced currents generate.
fn add_magnetic(
    setup: &mut Setup<'_>,
    magnetic: &Magnetic<'_>,
    has_rates: bool,
    initial: &mut Vec<Initial>,
) -> Result<Vec<(DomainId, Expr)>, ModelError> {
    let domains = &magnetic.parts[0].potential.domains;
    let has_induction = has_rates || magnetic.angular_frequency.is_some();
    // Where currents are induced, they make the potential unique, and the gauge
    // would contradict them.
    let mut insulators = Vec::new();
    let mut heating = Vec::new();
    let coils = &magnetic.coils;
    let of_coils: Vec<DomainId> = coils.iter().flat_map(|coil| coil.domains()).collect();
    for &domain in domains {
        // Coils add their own currents.
        if of_coils.contains(&domain) {
            insulators.push(domain);
            continue;
        }
        let is_solid = has_induction && !is_laminated(setup, domain)?;
        let conductivity = match is_solid {
            true => setup.optional_property(domain, "electrical_conductivity")?,
            false => None,
        };
        let Some(conductivity) = conductivity else {
            insulators.push(domain);
            continue;
        };
        heating.push((
            domain,
            add_induction(setup, magnetic, domain, &conductivity)?,
        ));
    }
    if has_induction {
        let power = setup.piecewise(&heating);
        setup.define("induction_heating", power.clone())?;
        setup.output("induction_heating", vec![power]);
    }
    if !coils.is_empty() {
        let potential: Vec<Field> = magnetic.parts.iter().map(|p| p.potential.field).collect();
        let mut losses = Vec::new();
        for coil in coils {
            losses.extend(coil.add(setup, &potential, magnetic.angular_frequency, has_rates)?);
        }
        let power = setup.piecewise(&losses);
        setup.define("coil_heating", power.clone())?;
        setup.output("coil_heating", vec![power]);
        heating.extend(losses);
    }
    heating.extend(add_core_losses(setup, magnetic)?);
    for (part, suffix) in magnetic.parts.iter().zip(["", "_im"]) {
        add_magnetic_part(setup, magnetic, part, suffix, &insulators, initial)?;
    }
    Ok(heating)
}

/// Defines the losses in magnetic cores and returns them.
fn add_core_losses(
    setup: &mut Setup<'_>,
    magnetic: &Magnetic<'_>,
) -> Result<Vec<(DomainId, Expr)>, ModelError> {
    let parts = magnetic.parts.iter();
    let flux: Vec<Expr> = parts
        .flat_map(|part| flux_density(&setup.problem, part.potential.field))
        .collect();
    let change = match magnetic.angular_frequency {
        Some(frequency) => Change::Oscillation(flux, frequency),
        None if setup.is_transient => {
            let rates = flux.iter().map(linear_rate).collect();
            Change::Rate(flux, rates)
        }
        None => return Ok(Vec::new()),
    };
    let mut losses = Vec::new();
    for &domain in &magnetic.parts[0].potential.domains {
        if let Some(loss) = core_loss(setup, domain, &change)? {
            losses.push((domain, loss));
        }
    }
    if !losses.is_empty() {
        let power = setup.piecewise(&losses);
        setup.define("core_loss", power.clone())?;
        setup.output("core_loss", vec![power]);
    }
    Ok(losses)
}

/// The flux density that a magnet has without a field, from its `remanence` or its
/// `magnetization`.
pub(crate) fn remanence(
    setup: &Setup<'_>,
    domain: DomainId,
    count: usize,
) -> Result<Option<Vec<Expr>>, ModelError> {
    let magnetization = setup.vector_property(domain, "magnetization", count)?;
    let direction = setup.vector_property(domain, "remanence_direction", count)?;
    let Some(entry) = setup.property_entry(domain, "remanence")? else {
        if let Some(entry) = setup.property_entry(domain, "remanence_direction")? {
            return Err(entry.error("\"remanence\" required"));
        }
        let flux = |m: Expr| VACUUM_PERMEABILITY * m;
        return Ok(magnetization.map(|values| values.into_iter().map(flux).collect()));
    };
    if magnetization.is_some() {
        return Err(entry.error("Not compatible with \"magnetization\""));
    }
    let direction =
        direction.ok_or_else(|| setup.missing_property(domain, "remanence_direction"))?;
    if direction.iter().all(|value| constant(value) == Some(0.0)) {
        return Err(entry.error("\"remanence_direction\": vector ≠ 0 required"));
    }
    let strength = setup.property(domain, "remanence")? / magnitude(&direction);
    Ok(Some(direction.iter().map(|d| d * &strength).collect()))
}

/// Adds the induced currents in a domain and returns the heat they generate.
fn add_induction(
    setup: &mut Setup<'_>,
    magnetic: &Magnetic<'_>,
    domain: DomainId,
    conductivity: &Expr,
) -> Result<Expr, ModelError> {
    let region = Region::Domain(domain);
    let field = magnetic.parts[0].potential.field;
    let Some(angular_frequency) = magnetic.angular_frequency else {
        add_eddy_currents(&mut setup.problem, region, field, conductivity);
        let rates = (0..field.components()).map(|i| field.rate(i).pow(2.0));
        return Ok(conductivity * sum(rates));
    };
    let potential = Amplitude {
        field,
        imaginary: Some(magnetic.parts[1].potential.field),
        angular_frequency,
    };
    for i in 0..field.components() {
        let current = conductivity * potential.rate(i);
        let test = field.value_slot(i);
        potential
            .add_term(&mut setup.problem, region, test, &current)
            .map_err(failed)?;
    }
    // The mean of the square of an oscillation is half of that of its amplitude.
    Ok(0.5 * angular_frequency * angular_frequency * conductivity * potential.square())
}

fn add_magnetic_part(
    setup: &mut Setup<'_>,
    magnetic: &Magnetic<'_>,
    part: &MagneticPart<'_>,
    suffix: &str,
    insulators: &[DomainId],
    initial: &mut Vec<Initial>,
) -> Result<(), ModelError> {
    let active = &part.potential;
    let gauge = part.gauge;
    let dimension = setup.problem.dimension();
    if let Some(gauge) = gauge {
        setup.problem.restrict(gauge, insulators);
    }
    let flux_density = flux_density(&setup.problem, active.field);
    let mut strengths = Vec::new();
    let mut relatives = Vec::new();
    for &domain in &active.domains {
        let region = Region::Domain(domain);
        let relative = setup
            .optional_property(domain, "relative_permeability")?
            .unwrap_or_else(|| 1.0.into());
        relatives.push((domain, relative.clone()));
        let permeability = VACUUM_PERMEABILITY * relative;
        let mut strength: Vec<Expr> = flux_density.iter().map(|b| b / &permeability).collect();
        if let Some(remanence) = remanence(setup, domain, dimension)? {
            if magnetic.angular_frequency.is_some() {
                let message = "Magnets not compatible with \"frequency\"";
                return Err(ModelError::new(active.section.line, message));
            }
            for (h, b) in strength.iter_mut().zip(remanence) {
                *h = &*h - b / &permeability;
            }
        }
        let material = setup.energy(domain);
        if let Some(material) = &material {
            strength = material.energy.magnetic_field(&setup.problem, active.field);
        }
        add_magnetic_field(&mut setup.problem, region, active.field, &strength);
        let mut stress = if let Some(material) = &material {
            let problem = &setup.problem;
            let electric = setup.electrostatic;
            material
                .energy
                .field_stress(problem, active.field, electric)
        } else if dimension == 1 {
            // The field is perpendicular to the axis.
            let along_second = |value: &Expr| [0.0.into(), value.clone()];
            field_stress(&along_second(&strength[0]), &along_second(&flux_density[0]))
        } else {
            field_stress(&strength, &flux_density)
        };
        if magnetic.angular_frequency.is_some() {
            // The mean over time.
            stress = stress.map(|row| row.map(|value| 0.5 * value));
        }
        setup.field_stresses.push((domain, stress));
        strengths.push((domain, strength));
        if let Some(gauge) = gauge.filter(|_| insulators.contains(&domain)) {
            let gauge = (gauge, VACUUM_PERMEABILITY);
            add_gauge(&mut setup.problem, region, active.field, gauge);
        }
    }
    let strength = setup.piecewise_vector(&strengths);
    if !magnetic.joints.is_empty() {
        let relative = setup.piecewise(&relatives);
        let reluctivity = 1.0 / (VACUUM_PERMEABILITY * relative);
        // The curl of the test function times the field, as a product with its gradient.
        let flux = [-&strength[1], strength[0].clone()];
        for joint in &magnetic.joints {
            add_joint(&mut setup.problem, joint, active.field, &flux, &reluctivity);
        }
    }
    for (axis, value) in magnetic_axes(setup).iter().zip(&strength) {
        setup.define(&format!("H{axis}{suffix}"), value.clone())?;
    }
    setup.output(&format!("magnetic_field{suffix}"), strength);
    if dimension < 3 {
        constrain_axis(setup, active);
        if suffix.is_empty() {
            read_initial(setup, active, initial)?;
        }
    }

    let mut insulated = Vec::new();
    for (section, target) in conditions(setup, "magnetic")? {
        let mut any = false;
        if let Some(entry) = section.get("insulated") {
            entry.switch()?;
            any = true;
            for &boundary in boundaries(entry, &target)? {
                insulated.push(boundary);
                setup.sides(section.line, boundary, &active.domains)?;
                match gauge {
                    None => setup.problem.constrain(active.field, 0, boundary, 0.0),
                    Some(gauge) => {
                        let zero = [0.0; 3].map(Expr::constant);
                        setup
                            .problem
                            .constrain_tangential(active.field, boundary, &zero);
                        setup.problem.constrain(gauge, 0, boundary, 0.0);
                    }
                }
            }
        }
        if let Some(entry) = section.get("current_density") {
            any = true;
            let count = active.field.components();
            let (regions, names) = setup.load_regions(section, &target, &active.domains)?;
            let mut density = entry.formulas(&names, count)?;
            if magnetic.angular_frequency.is_some() {
                let phase = match section.get("phase") {
                    Some(entry) => entry.formula(&names)? * (PI / 180.0),
                    None => 0.0.into(),
                };
                let factor = if suffix.is_empty() {
                    phase.cos()
                } else {
                    phase.sin()
                };
                density = density.iter().map(|value| value * &factor).collect();
            }
            for region in regions {
                add_current(&mut setup.problem, region, active.field, &density);
            }
        }
        any |= section.peek("exterior").is_some();
        if !any {
            let known = "insulated, exterior and current_density";
            return Err(no_condition(section, known));
        }
    }
    if let Some(gauge) = gauge {
        let conductors = active.domains.iter().copied();
        let conductors: Vec<DomainId> = conductors.filter(|id| !insulators.contains(id)).collect();
        setup.problem.float(gauge, &conductors, &insulated);
    }
    Ok(())
}

/// How fast a fluid deforms: the difference of velocity per distance in simple shear.
fn shear_rate(problem: &Problem, velocity: Field) -> Expr {
    let slopes = gradient(problem, velocity);
    let pairs = (0..3).flat_map(|i| (0..3).map(move |j| [i, j]));
    let parts = pairs.map(|[i, j]| 0.5_f64.sqrt() * (&slopes[i][j] + &slopes[j][i]));
    magnitude(&parts.collect::<Vec<Expr>>())
}

fn create_flow<'a>(
    setup: &mut Setup<'a>,
    study: StudyKind,
) -> Result<Option<Flow<'a>>, ModelError> {
    let Some(section) = setup.document.section("flow") else {
        return Ok(None);
    };
    let dimension = setup.problem.dimension();
    if dimension == 1 {
        let message = "[flow] requires a 2D or 3D model";
        return Err(ModelError::new(section.line, message));
    }
    let (element, has_volumes) = read_flow_method(setup, section)?;
    let velocity = create_field(setup, section, "flow_velocity", dimension, element)?;
    let pressure = create_field(setup, section, "pressure", 1, Element::Linear)?.field;
    for (i, axis) in setup.axes().iter().enumerate() {
        setup.define_unknown(&format!("v{axis}"), velocity.field, i)?;
    }
    setup.define_unknown("p", pressure, 0)?;
    let mut shear_rate = shear_rate(&setup.problem, velocity.field);
    let mut components = velocity_of(velocity.field);
    let swirl = create_swirl(setup, section, &velocity)?;
    if let Some(swirl) = &swirl {
        components.push(swirl.field.value(0));
        let slopes = swirl.slopes().map(|slope| slope.pow(2.0));
        shear_rate = (shear_rate.pow(2.0) + sum(slopes)).sqrt();
    }
    setup.define("speed", magnitude(&components))?;
    setup.define("shear_rate", shear_rate)?;
    let turbulence = match section.get("turbulent") {
        None => None,
        Some(entry) => {
            let model = match entry.value.as_str() {
                "k_epsilon" => TurbulenceModel::Dissipation,
                "sst" => TurbulenceModel::ShearStress,
                "spalart_allmaras" => TurbulenceModel::Viscosity,
                _ if entry.switch().is_ok() => TurbulenceModel::Viscosity,
                _ => {
                    let message = "Valid values: spalart_allmaras, k_epsilon, sst";
                    return Err(entry.error(message));
                }
            };
            if !matches!(study, StudyKind::Stationary | StudyKind::Transient) {
                return Err(entry.error("Stationary or time-dependent study required"));
            }
            let mut turbulence = Turbulence::add_fields(&mut setup.problem, model);
            turbulence.swirl = swirl.as_ref().map(|swirl| swirl.field);
            setup.shapes.add_distance(turbulence.distance);
            if !setup.is_everywhere(&velocity.domains) {
                for field in turbulence.unknowns().chain([turbulence.distance]) {
                    setup.problem.restrict(field, &velocity.domains);
                }
            }
            Some(turbulence)
        }
    };
    Ok(Some(Flow {
        velocity,
        pressure,
        turbulence,
        swirl,
        has_volumes,
    }))
}

/// Creates the velocity around the axis if the section asks for it.
fn create_swirl(
    setup: &mut Setup<'_>,
    section: &Section,
    velocity: &Active<'_>,
) -> Result<Option<Swirl>, ModelError> {
    let Some(entry) = section.get("swirl") else {
        return Ok(None);
    };
    entry.switch()?;
    if setup.problem.coordinates() != Coordinates::Axisymmetric {
        return Err(entry.error("Axisymmetric model required"));
    }
    let element = setup.problem.element(velocity.field);
    let field = setup.problem.add_field("swirl_velocity", 1, element);
    if !setup.is_everywhere(&velocity.domains) {
        setup.problem.restrict(field, &velocity.domains);
    }
    setup.define_unknown("vt", field, 0)?;
    setup.output("swirl_velocity", vec![field.value(0)]);
    Ok(Some(Swirl { field }))
}

/// Reads how fast walls and fluid that enters turn around the axis.
fn read_swirl(
    setup: &mut Setup<'_>,
    flow: &Flow<'_>,
    section: &Section,
    target: &Target,
) -> Result<bool, ModelError> {
    let mut given = ["rotation", "swirl"].into_iter();
    let entry = given.find_map(|key| section.get(key));
    let Some(swirl) = &flow.swirl else {
        return match entry {
            Some(entry) => Err(entry.error("\"swirl\" in [flow] required")),
            None => Ok(false),
        };
    };
    let (entry, value) = match entry {
        Some(entry) if entry.key == "rotation" => {
            if section.get("swirl").is_some() {
                return Err(entry.error("Not compatible with \"swirl\""));
            }
            (entry, Expr::coordinate(0) * entry.formula(&setup.given)?)
        }
        Some(entry) => (entry, entry.formula(&setup.given)?),
        // Walls are at rest, and so is fluid that enters unless something else is given.
        None => {
            let still = match (section.get("wall"), section.get("velocity")) {
                (Some(entry), _) => Some(entry),
                (None, Some(entry)) => {
                    let values = components(entry, &setup.given, 2)?;
                    values.iter().all(Option::is_some).then_some(entry)
                }
                (None, None) => None,
            };
            match still {
                Some(entry) => (entry, 0.0.into()),
                None => return Ok(false),
            }
        }
    };
    let targets = boundaries(entry, target)?;
    if flow.turbulence.is_some() && section.get("wall").is_some() {
        // The friction at the wall drags the fluid along.
        return Ok(true);
    }
    for &boundary in targets {
        setup
            .problem
            .constrain(swirl.field, 0, boundary, value.clone());
    }
    Ok(true)
}

fn add_flow(
    setup: &mut Setup<'_>,
    flow: &Flow<'_>,
    solid: Option<&Active<'_>>,
    initial: &mut Vec<Initial>,
) -> Result<(), ModelError> {
    let active = &flow.velocity;
    let dimension = setup.problem.dimension();
    constrain_axis(setup, active);
    let transport = velocity_of(active.field);
    let is_linear = setup.problem.element(active.field) == Element::Linear;
    let mut contacts = match solid {
        Some(solid) => find_contacts(setup, active, solid)?,
        None => Vec::new(),
    };
    without_pores(setup, active, &mut contacts)?;
    let motion = wall_motion(setup, &contacts, flow.swirl.is_some())?;
    let (mut eddies, mut viscosities) = (Vec::new(), Vec::new());
    let mut stresses = Vec::new();
    let (mut frictions, mut distances) = (vec![Vec::new(); dimension], Vec::new());
    for &domain in &active.domains {
        let region = Region::Domain(domain);
        let density = setup.property(domain, "density")?;
        let viscosity = setup.property(domain, "viscosity")?;
        let kinematic = &viscosity / &density;
        let mut total = viscosity.clone();
        if let Some(turbulence) = &flow.turbulence {
            let eddy = turbulence.eddy_viscosity(&setup.problem, active.field, &kinematic);
            total = &viscosity + &density * &eddy;
            eddies.push((domain, eddy));
        }
        let mesh_motion = setup.mesh_motion(domain);
        let volumes = flow.has_volumes.then(|| {
            let (velocity, pressure) = (active.field, flow.pressure);
            let problem = &mut setup.problem;
            let transient = setup.is_transient;
            let place = (domain, &mesh_motion[..]);
            VolumeFlow::add(
                problem, place, velocity, pressure, &density, &total, transient,
            )
        });
        if let Some(turbulence) = &flow.turbulence {
            viscosities.push((domain, kinematic.clone()));
            let is_moving = !mesh_motion.is_empty();
            let problem = &mut setup.problem;
            let parts =
                turbulence.add_transport(problem, region, active.field, &density, &kinematic);
            turbulence.add_storage(problem, region, &density, is_moving);
            if is_linear {
                for mut part in parts {
                    let change = turbulence.change_with_distance(part.field, &density);
                    if let Some(change) = change.filter(|_| is_moving) {
                        part.excess = part.excess + change;
                    }
                    add_streamline_stabilization(
                        problem,
                        region,
                        (&transport, &mesh_motion),
                        part.field,
                        (&density, &part.diffusivity),
                        &part.excess,
                        setup.is_transient,
                    );
                }
            } else if active.section.get("stabilized").is_some() {
                let relative = compared_to(&transport, &mesh_motion);
                for field in turbulence.unknowns() {
                    add_transport_stabilization(problem, domain, &relative, field, &density);
                }
            }
        }
        let friction = match &flow.turbulence {
            Some(turbulence) => {
                let kinematic = &viscosity / &density;
                let (friction, distance) = turbulence.wall_friction(
                    &setup.problem,
                    (active.field, &motion),
                    &density,
                    &kinematic,
                );
                distances.push((domain, distance));
                if let Some(around) = friction.get(dimension) {
                    // That of the wall on the fluid
                    stresses.push((domain, -around));
                }
                friction
            }
            None => {
                let slopes = gradient(&setup.problem, active.field);
                let along = |i: usize| {
                    let along =
                        (0..dimension).map(|j| (&slopes[i][j] + &slopes[j][i]) * Expr::normal(j));
                    -&viscosity * sum(along)
                };
                (0..dimension).map(along).collect()
            }
        };
        for (values, friction) in frictions.iter_mut().zip(friction) {
            values.push((domain, friction));
        }
        let (problem, fields) = (&mut setup.problem, (active.field, flow.pressure));
        if is_linear && let Some(entry) = active.section.get("stabilized") {
            // Has no further effect.
            entry.switch()?;
        }
        let linear = (is_linear && volumes.is_none()).then(|| {
            let place = (region, &mesh_motion[..]);
            if evaporates(setup.document) {
                return LinearFlow::add_growing(problem, place, fields, (&density, &total));
            }
            LinearFlow::add(
                problem,
                place,
                fields.0,
                fields.1,
                &density,
                &total,
                setup.is_transient,
            )
        });
        if !is_linear {
            add_incompressible_flow(problem, region, fields.0, fields.1, &density, &total);
            stabilize(setup, active, domain, &transport, (&density, &total), false)?;
        }
        if let Some(swirl) = &flow.swirl {
            let problem = &mut setup.problem;
            let method = match (&linear, &volumes) {
                (Some(flow), _) => FlowMethod::Linear(flow),
                (_, Some(flow)) => FlowMethod::Volumes(flow),
                _ => FlowMethod::Quadratic,
            };
            swirl.add(problem, region, active.field, method, (&density, &total));
            if !is_linear && active.section.get("stabilized").is_some() {
                add_transport_stabilization(problem, domain, &transport, swirl.field, &density);
            }
            if flow.turbulence.is_none() {
                let slopes = swirl.slopes();
                let slope = sum((0..2).map(|axis| &slopes[axis] * Expr::normal(axis)));
                stresses.push((domain, &total * slope));
            }
        }
        if let Some(volumes) = volumes {
            setup.volume_flows.push((domain, volumes));
        }
        if let Some(flow) = linear {
            setup.linear_flows.push((domain, flow));
        }
        // Without a study in time, these help to find the stationary flow.
        let stores = setup.stores(domain, active.field);
        add_momentum_storage(&mut setup.problem, stores, active.field, &density);
    }
    setup.can_approach = true;
    read_initial(setup, active, initial)?;
    for (axis, values) in setup.axes().to_vec().iter().zip(&frictions) {
        let friction = setup.piecewise(values);
        setup.define_on_boundaries(&format!("friction_{axis}"), friction);
    }
    if !distances.is_empty() {
        let distance = setup.piecewise(&distances);
        setup.define_on_boundaries("y_plus", distance);
    }
    if let Some(swirl) = &flow.swirl {
        for boundary in setup.axis.clone() {
            setup.problem.constrain(swirl.field, 0, boundary, 0.0);
        }
        let stress = setup.piecewise(&stresses);
        setup.define_on_boundaries("swirl_stress", stress);
    }
    if let Some(turbulence) = &flow.turbulence {
        let eddy = setup.piecewise(&eddies);
        setup.define("nu_t", eddy.clone())?;
        setup.output("eddy_viscosity", vec![eddy]);
        if let Some((energy, frequency)) = turbulence.energy_and_frequency() {
            setup.define("k_t", energy)?;
            setup.define("omega_t", frequency)?;
        }
        setup.turbulence.push(TurbulenceStart {
            turbulence: *turbulence,
            walls: Vec::new(),
            viscosities,
            speed: 0.0,
            wall_speed: 0.0,
            guessed_velocity: (!setup.is_transient).then_some(active.field),
            gas: None,
        });
    }
    if let Some(solid) = solid
        && let Some(turbulence) = &flow.turbulence
    {
        if setup.is_transient && !contacts.is_empty() {
            let moving: Vec<DomainId> = setup.shapes.displacements().map(|(id, _)| id).collect();
            if contacts.iter().any(|(_, domain)| !moving.contains(domain)) {
                let message = "Turbulent flow around moving solids requires \"deforms\"";
                return Err(ModelError::new(active.section.line, message));
            }
        }
        let fields = (active, flow.pressure, Some(solid.field));
        add_turbulent_walls(setup, fields, turbulence, &motion, &contacts)?;
    } else if let Some(solid) = solid {
        for &(boundary, domain) in &contacts {
            if let Some(swirl) = &flow.swirl {
                setup.problem.constrain(swirl.field, 0, boundary, 0.0);
            }
            let viscosity = setup.property(domain, "viscosity")?;
            add_flow_contact(
                &mut setup.problem,
                Region::Side(boundary, domain),
                (active.field, flow.pressure, &viscosity),
                solid.field,
            );
        }
    }
    if let Some(entry) = active.section.get("force") {
        let force = entry.formulas(&setup.names, dimension)?;
        for &domain in &active.domains {
            let force = balanced(setup, active, domain, &force);
            add_force_everywhere(setup, active, &[Region::Domain(domain)], &force);
        }
    }
    if let Some(entry) = active.section.get("gravity") {
        let gravity = entry.formulas(&setup.given, dimension)?;
        let mut densities = Vec::new();
        for &domain in &active.domains {
            let density = setup.property(domain, "density")?;
            let force: Vec<Expr> = gravity.iter().map(|g| g * &density).collect();
            let force = balanced(setup, active, domain, &force);
            densities.push(constant(&density));
            let region = Region::Domain(domain);
            add_force_everywhere(setup, active, &[region], &force);
        }
        if let Some(&Some(density)) = densities.first()
            && densities.iter().all(|other| *other == Some(density))
            && !setup.is_transient
        {
            // Without this pressure, all of the fluid would begin to fall, which has little to
            // do with the solution.
            let (level, pressure) = known_pressure(setup, active)?;
            let axes = 0..dimension;
            let weight = sum(axes.map(|axis| {
                &gravity[axis] * (Expr::coordinate(axis) - Expr::constant(level[axis]))
            }));
            initial.push((flow.pressure, 0, pressure + density * weight));
        }
    }
    if let Some(entry) = active.section.get("zero_pressure_at") {
        let values = entry.numbers(&setup.given, dimension)?;
        let position = std::array::from_fn(|i| values.get(i).copied().unwrap_or(0.0));
        setup
            .problem
            .constrain_point(flow.pressure, 0, position, 0.0);
    }
    for (section, target) in conditions(setup, "flow")? {
        let mut any = section.get("mesh_displacement").is_some();
        if any && active.section.get("deforms").is_none() {
            let message = "\"mesh_displacement\" requires \"deforms\" in [flow]";
            return Err(ModelError::new(section.line, message));
        }
        if let Target::Boundaries(ids) = &target
            && contacts.iter().any(|(contact, _)| ids.contains(contact))
        {
            let message = "Fluid-solid interface; no condition required";
            return Err(ModelError::new(section.line, message));
        }
        let mut values = None;
        if let (Some(turbulence), Some(entry)) = (&flow.turbulence, section.get("wall")) {
            entry.switch()?;
            any = true;
            let mut sides = Vec::new();
            for &wall in boundaries(entry, &target)? {
                setup.sides(section.line, wall, &active.domains)?;
                // Materials can differ along the wall.
                sides.extend(domain_sides(setup, wall, &active.domains));
            }
            let fields = (active, flow.pressure, None);
            add_turbulent_walls(setup, fields, turbulence, &motion, &sides)?;
        } else if let Some(entry) = section.get("velocity") {
            values = Some((entry, components(entry, &setup.given, dimension)?));
        } else if let Some(entry) = section.get("wall") {
            entry.switch()?;
            values = Some((entry, vec![Some(Expr::constant(0.0)); dimension]));
        }
        if let Some((entry, values)) = values {
            any = true;
            let targets = boundaries(entry, &target)?;
            prescribe(setup, active, section, targets, &values)?;
            if let Some(turbulence) = &flow.turbulence
                && values.iter().all(Option::is_some)
            {
                let velocity: Vec<Expr> = values.iter().flatten().cloned().collect();
                add_turbulent_inlet(setup, active, turbulence, section, &velocity, targets)?;
            }
        }
        any |= read_forces(setup, active, section, &target, None)?;
        any |= read_swirl(setup, flow, section, &target)?;
        if !any {
            let known = "wall, velocity, pressure and force";
            return Err(no_condition(section, known));
        }
    }
    let walls = solid.map_or(&[][..], |solid| &solid.boundaries);
    add_openings(setup, flow, walls)
}

/// A place where the pressure of a flow is given, and its value there.
fn known_pressure(setup: &Setup<'_>, active: &Active<'_>) -> Result<(Point, Expr), ModelError> {
    if let Some(entry) = active.section.get("zero_pressure_at") {
        let values = entry.numbers(&setup.given, setup.problem.dimension())?;
        let position = std::array::from_fn(|i| values.get(i).copied().unwrap_or(0.0));
        return Ok((position, 0.0.into()));
    }
    let mesh = setup.problem.mesh();
    for (section, target) in conditions(setup, "flow")? {
        let (Target::Boundaries(ids), Some(entry)) = (target, section.get("pressure")) else {
            continue;
        };
        let mut facets = mesh.boundary_facets().iter();
        // Others may depend on things that are not known yet.
        if let Ok(value) = entry.formula(&setup.given)
            && constant(&value).is_some()
            && let Some(facet) = facets.find(|facet| ids.contains(&facet.boundary))
        {
            let corner = facet_vertices(mesh.dimension(), facet.facet)[0];
            let vertex = mesh.cell_vertices(facet.cell)[corner];
            return Ok((mesh.vertices()[vertex], value));
        }
    }
    Ok(([0.0; 3], 0.0.into()))
}

/// A force on a fluid that its pressure can balance exactly in curved cells, if the force is
/// the same everywhere.
///
/// Forces that vary are described this way only if the velocity is not more accurate.
fn balanced(setup: &Setup<'_>, active: &Active<'_>, domain: DomainId, force: &[Expr]) -> Vec<Expr> {
    let is_linear = setup.problem.element(active.field) == Element::Linear;
    let is_simple = is_linear || force.iter().all(|f| constant(f).is_some());
    let is_curved = setup.problem.mesh().is_curved();
    if !is_curved || !is_simple || !setup.mesh_motion(domain).is_empty() {
        return force.to_vec();
    }
    let axes = 0..force.len();
    axes.map(|axis| {
        let slopes = force.iter().enumerate();
        sum(slopes.map(|(other, f)| corner_slope(axis, other) * f))
    })
    .collect()
}

/// Lets fluid enter from still surroundings where no other pressure is given.
fn add_openings(
    setup: &mut Setup<'_>,
    flow: &Flow<'_>,
    walls: &[BoundaryId],
) -> Result<(), ModelError> {
    let mut closed = [&setup.axis, walls].concat();
    closed.extend(periodic_pairs(setup.document, setup.problem.mesh()).concat());
    for (section, target) in conditions(setup, "flow")? {
        let given = ["wall", "pressure", "force"];
        if let Target::Boundaries(ids) = target
            && given.iter().any(|name| section.get(name).is_some())
        {
            closed.extend(ids);
        }
    }
    let velocity = flow.velocity.field;
    let mut components: Vec<(Field, usize)> = (0..velocity.components())
        .map(|component| (velocity, component))
        .collect();
    components.extend(flow.swirl.as_ref().map(|swirl| (swirl.field, 0)));
    let mesh = setup.problem.mesh();
    let domains: Vec<DomainId> = (0..mesh.domain_names().len()).map(DomainId).collect();
    let boundaries = (0..mesh.boundary_names().len()).map(BoundaryId);
    for boundary in boundaries.filter(|boundary| !closed.contains(boundary)) {
        // Nothing is outside only if a single domain is there.
        let &[(_, domain)] = domain_sides(setup, boundary, &domains).as_slice() else {
            continue;
        };
        if !flow.velocity.domains.contains(&domain) {
            continue;
        }
        let density = setup.property(domain, "density")?;
        let side = Region::Side(boundary, domain);
        let motion = setup.mesh_motion(domain);
        add_opening(&mut setup.problem, side, &components, &motion, &density);
    }
    Ok(())
}

/// The velocity of the walls of a flow: that of solids, or as given together with `wall`.
/// If the flow has a velocity around the axis, that of the walls comes last.
fn wall_motion(
    setup: &Setup<'_>,
    contacts: &[(BoundaryId, DomainId)],
    has_swirl: bool,
) -> Result<Vec<Expr>, ModelError> {
    let dimension = setup.problem.dimension();
    let on = |boundary: BoundaryId| Expr::symbol(Symbol::Boundary(boundary.0));
    let mut motion = vec![Expr::constant(0.0); dimension];
    for &(boundary, domain) in contacts {
        let part = on(boundary) * Expr::symbol(Symbol::Domain(domain.0));
        // Steps towards a stationary solution do not describe a movement.
        let part = part * (1.0 - approaching());
        for (motion, mesh) in motion.iter_mut().zip(setup.mesh_motion(domain)) {
            *motion = &*motion + &part * mesh;
        }
    }
    for (section, target) in conditions(setup, "flow")? {
        let (Some(_), Some(entry)) = (section.get("wall"), section.get("velocity")) else {
            continue;
        };
        let values = components(entry, &setup.given, dimension)?;
        for &boundary in boundaries(entry, &target)? {
            for (motion, value) in motion.iter_mut().zip(&values) {
                let Some(value) = value else {
                    let message = "Wall requires all velocity components";
                    return Err(entry.error(message));
                };
                *motion = &*motion + on(boundary) * value;
            }
        }
    }
    if has_swirl {
        let mut around = Expr::constant(0.0);
        for (section, target) in conditions(setup, "flow")? {
            let (Some(_), Some(entry)) = (section.get("wall"), section.get("rotation")) else {
                continue;
            };
            let value = Expr::coordinate(0) * entry.formula(&setup.given)?;
            for &boundary in boundaries(entry, &target)? {
                around = around + on(boundary) * &value;
            }
        }
        motion.push(around);
    }
    Ok(motion)
}

/// Adds the friction at walls and the forces on solids behind them.
fn add_turbulent_walls(
    setup: &mut Setup<'_>,
    (active, pressure, displacement): (&Active<'_>, Field, Option<Field>),
    turbulence: &Turbulence,
    motion: &[Expr],
    sides: &[(BoundaryId, DomainId)],
) -> Result<(), ModelError> {
    let speed = magnitude(motion);
    for &(boundary, domain) in sides {
        let density = setup.property(domain, "density")?;
        let viscosity = setup.property(domain, "viscosity")? / &density;
        // The motion only has a value on its own wall.
        let largest = setup.problem.largest_on(boundary, &speed);
        let wall = TurbulentWall {
            side: Region::Side(boundary, domain),
            motion,
            displacement,
        };
        turbulence.add_wall(
            &mut setup.problem,
            &wall,
            (active.field, pressure),
            &density,
            &viscosity,
        );
        if let Some(start) = setup.turbulence.last_mut() {
            start.walls.push(boundary);
            start.wall_speed = start.wall_speed.max(largest.unwrap_or(0.0));
        }
    }
    Ok(())
}

/// Prescribes the turbulence in the fluid that enters.
fn add_turbulent_inlet(
    setup: &mut Setup<'_>,
    active: &Active<'_>,
    turbulence: &Turbulence,
    section: &Section,
    velocity: &[Expr],
    inlets: &[BoundaryId],
) -> Result<(), ModelError> {
    let ratio = match section.get("turbulence") {
        Some(entry) => entry.formula(&setup.given)?,
        None => INCOMING_TURBULENCE.into(),
    };
    let intensity = match (section.get("intensity"), turbulence.frequency) {
        (Some(entry), Some(_)) => entry.formula(&setup.given)?,
        (Some(entry), None) => {
            return Err(entry.error("Turbulence model k_epsilon or sst required"));
        }
        (None, _) => INCOMING_INTENSITY.into(),
    };
    let speed = magnitude(velocity);
    for &inlet in inlets {
        for (boundary, domain) in domain_sides(setup, inlet, &active.domains) {
            let density = setup.property(domain, "density")?;
            let viscosity = setup.property(domain, "viscosity")? / &density;
            let side = Region::Side(boundary, domain);
            turbulence.add_inlet(
                &mut setup.problem,
                side,
                velocity,
                (&density, &viscosity),
                &ratio,
                &(&intensity * &speed),
            );
        }
        // Formulas that depend on more than the position have no value yet.
        let largest = setup.problem.largest_on(inlet, &speed);
        if let (Some(start), Some(largest)) = (setup.turbulence.last_mut(), largest) {
            start.speed = start.speed.max(largest);
        }
    }
    Ok(())
}

/// The domains among those given that touch a boundary.
fn domain_sides(
    setup: &Setup<'_>,
    boundary: BoundaryId,
    domains: &[DomainId],
) -> Vec<(BoundaryId, DomainId)> {
    let touching = domains
        .iter()
        .filter(|&&domain| touches(setup, boundary, domain));
    touching.map(|&domain| (boundary, domain)).collect()
}
