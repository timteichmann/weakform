//! The section `[waves]`: electromagnetic waves of a single frequency. See `pulses.rs`
//! for others.

use std::f64::consts::{PI, TAU};

use weakform_fem::{Amplitude, Element, Field, Region, cell_size, imaginary_unit};
use weakform_mesh::{DomainId, Point};
use weakform_physics::*;
use weakform_symbolic::{Expr, sum};

use crate::document::{Entry, Section};
use crate::formula::Names;
use crate::physics::{
    Active, StudyKind, boundaries, conditions, constrain_axis, create_field, no_condition,
    read_element, touches,
};
use crate::port::add_port;
use crate::setup::{Check, Setup, Target};
use crate::{ModelError, failed};

/// Phase in radians per cell above which the shape of a wave is not resolved.
const LARGEST_PHASE: f64 = 1.5;
/// How much a wave has decayed, as a natural logarithm, after it passed an
/// absorbing layer in both directions.
const ABSORPTION: f64 = 14.0;

pub(crate) struct Waves<'a> {
    /// The electric field, or its real part.
    active: Active<'a>,
    /// Without a wave, natural frequencies are computed.
    wave: Option<Wave>,
    /// Names of the axes of the magnetic field.
    magnetic_axes: Vec<&'static str>,
}

pub(crate) fn create_waves<'a>(
    setup: &mut Setup<'a>,
    study: StudyKind,
) -> Result<Option<Waves<'a>>, ModelError> {
    let Some(section) = setup.document.section("waves") else {
        return Ok(None);
    };
    let (angular_frequency, is_separate) = match (section.get("frequency"), study) {
        (Some(entry), StudyKind::Harmonic(_)) => {
            return Err(entry.error("Frequency already defined in [study]"));
        }
        (Some(entry), StudyKind::Modes) => {
            return Err(entry.error("Without effect in eigenfrequency studies"));
        }
        (Some(entry), _) => (Some(TAU * entry.positive(&setup.given)?), true),
        (None, StudyKind::Harmonic(frequency)) => (Some(frequency), false),
        (None, StudyKind::Modes) => (None, false),
        (None, _) => {
            let message = "[waves]: \"frequency\" missing; alternatives: [study] with \"frequency\", \"modes\" or \"end\"";
            return Err(ModelError::new(section.line, message));
        }
    };
    let Shape {
        element,
        electric_axes,
        magnetic_axes,
    } = read_shape(setup, section)?;
    let count = electric_axes.len();
    let is_vector = count > 1;
    let active = create_field(setup, section, "electric_field", count, element)?;
    let mut imaginary = None;
    if is_separate {
        imaginary = Some(create_field(setup, section, "electric_field_im", count, element)?.field);
    }
    for (field, suffix) in [(Some(active.field), ""), (imaginary, "_im")] {
        let Some(field) = field else {
            continue;
        };
        for (i, axis) in electric_axes.iter().enumerate() {
            let name = format!("E{axis}{suffix}");
            if is_vector {
                setup.define(&name, field.value(i))?;
            } else {
                setup.define_unknown(&name, field, i)?;
            }
        }
    }
    let wave = angular_frequency.map(|angular_frequency| Wave {
        amplitude: Amplitude {
            field: active.field,
            imaginary,
            angular_frequency,
        },
    });
    if let Some(wave) = &wave {
        const FLOOR: f64 = 1e-40;
        setup.define("E", (wave.squared_amplitude() + FLOOR).sqrt())?;
    }
    Ok(Some(Waves {
        active,
        wave,
        magnetic_axes,
    }))
}

/// How the fields of waves are represented.
pub(crate) struct Shape {
    pub element: Element,
    /// Names of the axes of both fields.
    pub electric_axes: Vec<&'static str>,
    pub magnetic_axes: Vec<&'static str>,
}

pub(crate) fn read_shape(setup: &Setup<'_>, section: &Section) -> Result<Shape, ModelError> {
    let dimension = setup.problem.dimension();
    let is_axisymmetric = !setup.axis.is_empty() || setup.axes()[0] == "r";
    let in_plane = match section.get("polarization") {
        Some(entry) if dimension != 2 => {
            return Err(entry.error("Only available for 2D models"));
        }
        Some(entry) => match entry.value.as_str() {
            "out_of_plane" => false,
            "in_plane" => true,
            _ => return Err(entry.error("Valid values: \"out_of_plane\", \"in_plane\"")),
        },
        None => false,
    };
    let is_vector = dimension == 3 || in_plane;
    // Waves over long distances need a higher order most.
    let is_cubic = section.get("order").is_some_and(|entry| entry.value == "3");
    if is_cubic {
        if !is_vector {
            let entry = section.get("order").expect("it is known");
            return Err(entry.error("3 requires a 3D model or \"polarization = in_plane\""));
        }
        if setup.is_transient && section.get("frequency").is_none() {
            let entry = section.get("order").expect("it is known");
            return Err(entry.error("3 requires a \"frequency\""));
        }
    }
    let element = match is_cubic {
        true => Element::CubicEdge,
        false => read_element(section, Element::Quadratic)?,
    };
    let element = match element {
        Element::CubicEdge => element,
        _ if !is_vector => element,
        Element::Linear => Element::Edge,
        _ => Element::QuadraticEdge,
    };
    let third = if is_axisymmetric { "phi" } else { "z" };
    let (electric_axes, magnetic_axes) = match (dimension, is_vector) {
        (1, _) => (vec!["y"], vec!["z"]),
        (2, false) => (vec![third], setup.axes().to_vec()),
        (2, true) => (setup.axes().to_vec(), vec![third]),
        _ => (setup.axes().to_vec(), setup.axes().to_vec()),
    };
    Ok(Shape {
        element,
        electric_axes,
        magnetic_axes,
    })
}

/// Adds the waves and returns the heat they generate, if this can be used.
pub(crate) fn add_waves(
    setup: &mut Setup<'_>,
    waves: &Waves<'_>,
) -> Result<Vec<(DomainId, Expr)>, ModelError> {
    let section = waves.active.section;
    let mut heating = Vec::new();
    let mut materials = Vec::new();
    for &domain in &waves.active.domains {
        materials.push((domain, Material::read(setup, section, domain)?));
    }
    let layers = find_layers(setup, &waves.active.domains)?;
    if let (Some((_, entry)), None) = (layers.first(), &waves.wave) {
        return Err(entry.error("Not supported in eigenfrequency studies"));
    }
    let layers = absorption_rates(setup, &layers, &materials);
    let Some(wave) = waves.wave else {
        for (domain, material) in &materials {
            if material.loses_energy() {
                let message = "Eigenfrequency study requires lossless materials";
                return Err(ModelError::new(section.line, message));
            }
            // Eigenvalues are the squares of angular frequencies.
            let unit = Wave {
                amplitude: Amplitude {
                    field: waves.active.field,
                    imaginary: None,
                    angular_frequency: 0.0,
                },
            };
            let region = Region::Domain(*domain);
            let permeability = [(); 3].map(|()| material.permeability.clone());
            let nothing = [0.0; 3].map(Expr::constant);
            unit.add_propagation(&mut setup.problem, region, &permeability, &nothing)
                .map_err(failed)?;
            let permittivity = &material.permittivity;
            add_mass(&mut setup.problem, region, waves.active.field, permittivity);
        }
        if !setup.vibrating.contains(&waves.active.field) {
            setup.vibrating.push(waves.active.field);
        }
        add_conditions(setup, waves, &materials)?;
        return Ok(Vec::new());
    };

    let omega = wave.amplitude.angular_frequency;
    let is_pair = wave.amplitude.imaginary.is_some();
    let (mut strengths, mut others) = (Vec::new(), Vec::new());
    let mut fluxes = Vec::new();
    for (domain, material) in &materials {
        let region = Region::Domain(*domain);
        let [permittivity, permeability] = material.complex_at(omega);
        let layer = layers.iter().find(|(id, _)| id == domain);
        let factors = match layer {
            Some((_, rates)) => absorbing_factors(
                &rates
                    .each_ref()
                    .map(|rate| 1.0 - imaginary_unit() * rate / omega),
            ),
            None => [1.0; 3].map(Expr::constant),
        };
        let scaled = |value: &Expr, axes: &[usize]| -> Vec<Expr> {
            axes.iter().map(|&axis| value * &factors[axis]).collect()
        };
        let permittivity = scaled(&permittivity, wave.electric_axes(&setup.problem));
        let permeabilities = scaled(&permeability, wave.curl_axes(&setup.problem));
        wave.add_propagation(&mut setup.problem, region, &permeabilities, &permittivity)
            .map_err(failed)?;
        let [now, other] = wave
            .amplitudes(&setup.problem, &permeability)
            .map_err(failed)?;
        // The field in absorbing layers has no physical meaning.
        if layer.is_none() {
            if material.loses_energy() {
                let square = |values: &[Expr]| sum(values.iter().map(|value| value.pow(2.0)));
                let losses = [material.loss(omega), material.magnetic_loss.clone()];
                // Without a separate imaginary part, this is the power at a moment.
                let power = |fields: &[Vec<Expr>; 2]| {
                    let pairs = losses.iter().zip(fields);
                    omega * sum(pairs.map(|(loss, field)| loss * square(field)))
                };
                heating.push(match is_pair {
                    true => (*domain, 0.5 * (power(&now) + power(&other))),
                    false => (*domain, power(&now)),
                });
            }
            let flux = wave
                .energy_flux(&setup.problem, &permeability)
                .map_err(failed)?;
            fluxes.push((*domain, flux));
        }
        let ([_, real], [_, imaginary]) = (now, other);
        strengths.push((*domain, real));
        if is_pair {
            others.push((*domain, imaginary));
        }
        // Waves that are shorter than a few cells have the wrong speed.
        let index = (&material.permittivity * &material.permeability).sqrt();
        let domain_name = &setup.problem.mesh().domain_names()[domain.0];
        setup.checks.push(Check {
            message: format!(
                "Mesh in \"{domain_name}\" too coarse; at least 5 elements per wavelength required"
            ),
            region: Region::Domain(*domain),
            value: omega * index * cell_size(),
            limit: LARGEST_PHASE,
            is_for_volumes: false,
        });
    }
    for (strengths, suffix) in [(strengths, ""), (others, "_im")] {
        if strengths.is_empty() {
            continue;
        }
        let strength = setup.piecewise_vector(&strengths);
        for (axis, value) in waves.magnetic_axes.iter().zip(&strength) {
            setup.define(&format!("H{axis}{suffix}"), value.clone())?;
        }
        setup.output(&format!("magnetic_field{suffix}"), strength);
    }
    let flux = setup.piecewise_vector(&fluxes);
    setup.define_vector("S", &flux)?;
    setup.output("energy_flux", flux);
    let power = setup.piecewise(&heating);
    setup.define("wave_heating", power.clone())?;
    setup.output("wave_heating", vec![power]);
    add_conditions(setup, waves, &materials)?;
    let outside = materials.iter().filter(|(domain, material)| {
        !material.loses_energy() && layers.iter().all(|(layer, _)| layer != domain)
    });
    crate::far_field::add_far_field(setup, &wave, outside)?;
    if !is_pair {
        // Heat has no single frequency.
        heating.clear();
    }
    Ok(heating)
}

pub(crate) struct Material {
    pub permeability: Expr,
    pub permittivity: Expr,
    /// The negative imaginary parts of both.
    pub magnetic_loss: Expr,
    pub dielectric_loss: Expr,
    pub loss_tangent: Expr,
    pub conductivity: Expr,
}

impl Material {
    pub fn read(
        setup: &Setup<'_>,
        section: &Section,
        domain: DomainId,
    ) -> Result<Self, ModelError> {
        let parts = |name: &str, default: f64| -> Result<[Expr; 2], ModelError> {
            let value = setup.optional_property(domain, name)?;
            let value = value.unwrap_or_else(|| default.into());
            let parts = value.complex_parts(&|_| None);
            parts.ok_or_else(|| {
                let message = format!("[waves]: {}", weakform_fem::Error::ImaginaryUnit);
                ModelError::new(section.line, message)
            })
        };
        let real = |name: &str| -> Result<Expr, ModelError> {
            let [value, other] = parts(name, 0.0)?;
            if !other.is_zero() {
                let message = format!("[waves]: real {name} required");
                return Err(ModelError::new(section.line, message));
            }
            Ok(value)
        };
        let [permeability, magnetic_gain] = parts("relative_permeability", 1.0)?;
        let [permittivity, dielectric_gain] = parts("relative_permittivity", 1.0)?;
        Ok(Material {
            permeability: VACUUM_PERMEABILITY * permeability,
            permittivity: VACUUM_PERMITTIVITY * permittivity,
            magnetic_loss: -VACUUM_PERMEABILITY * magnetic_gain,
            dielectric_loss: -VACUUM_PERMITTIVITY * dielectric_gain,
            loss_tangent: real("loss_tangent")?,
            conductivity: real("electrical_conductivity")?,
        })
    }

    pub fn loses_energy(&self) -> bool {
        let zero = Some(0.0);
        let parts = [
            &self.loss_tangent,
            &self.conductivity,
            &self.magnetic_loss,
            &self.dielectric_loss,
        ];
        parts
            .iter()
            .any(|part| crate::formula::constant(part) != zero)
    }

    /// The ratio of the tangential magnetic and electric field of a plane wave if nothing
    /// is lost.
    pub fn admittance(&self) -> Expr {
        (&self.permittivity / &self.permeability).sqrt()
    }

    /// What losses add to the permittivity, as the negative imaginary part.
    pub fn loss(&self, angular_frequency: f64) -> Expr {
        &self.conductivity / angular_frequency
            + &self.permittivity * &self.loss_tangent
            + &self.dielectric_loss
    }

    /// The complex permittivity and permeability.
    pub fn complex_at(&self, angular_frequency: f64) -> [Expr; 2] {
        let i = imaginary_unit();
        [
            &self.permittivity - &i * self.loss(angular_frequency),
            &self.permeability - &i * &self.magnetic_loss,
        ]
    }
}

/// Smallest and largest coordinates of some domains.
fn extent(setup: &Setup<'_>, domains: &[DomainId]) -> [Point; 2] {
    let mesh = setup.problem.mesh();
    let mut result = [[f64::INFINITY; 3], [f64::NEG_INFINITY; 3]];
    for cell in 0..mesh.cell_count() {
        if domains.contains(&mesh.cell_domain(cell)) {
            for &vertex in mesh.cell_vertices(cell) {
                for (axis, x) in mesh.vertices()[vertex].into_iter().enumerate() {
                    result[0][axis] = result[0][axis].min(x);
                    result[1][axis] = result[1][axis].max(x);
                }
            }
        }
    }
    result
}

/// Domains with the condition `absorbing`, with the entries.
pub(crate) fn find_layers<'d>(
    setup: &Setup<'d>,
    active: &[DomainId],
) -> Result<Vec<(DomainId, &'d Entry)>, ModelError> {
    let mut found = Vec::new();
    for (section, target) in conditions(setup, "waves")? {
        let Some(entry) = section.get("absorbing") else {
            continue;
        };
        entry.switch()?;
        let Target::Domains(domains) = &target else {
            return Err(entry.error("Only available in domains; boundaries: \"open\""));
        };
        if domains.iter().any(|domain| !active.contains(domain)) {
            return Err(entry.error("[waves] not active in this domain"));
        }
        found.extend(domains.iter().map(|&domain| (domain, entry)));
    }
    if let Some((_, entry)) = found.first()
        && active
            .iter()
            .all(|id| found.iter().any(|(domain, _)| domain == id))
    {
        return Err(entry.error("At least one non-absorbing domain required"));
    }
    Ok(found)
}

/// How fast waves decay in absorbing layers along each axis, per time.
///
/// Lengths in the layers are stretched by a factor `1 + rate / (i ω)`, more so with
/// the depth in each direction beyond the box around all other domains.
pub(crate) fn absorption_rates(
    setup: &Setup<'_>,
    layers: &[(DomainId, &Entry)],
    materials: &[(DomainId, Material)],
) -> Vec<(DomainId, [Expr; 3])> {
    let is_layer = |id: DomainId| layers.iter().any(|(domain, _)| *domain == id);
    let all: Vec<DomainId> = materials.iter().map(|(id, _)| *id).collect();
    let others: Vec<DomainId> = all.iter().copied().filter(|id| !is_layer(*id)).collect();
    let [inner_low, inner_high] = extent(setup, &others);
    let [low, high] = extent(setup, &all);
    let speeds = materials.iter().filter(|(id, _)| is_layer(*id));
    let speeds: Vec<(DomainId, Expr)> = speeds
        .map(|(id, material)| {
            let square = &material.permittivity * &material.permeability;
            (*id, 1.0 / square.sqrt())
        })
        .collect();
    // Waves along an interface of two layers would be reflected if the rate jumped.
    let constants: Option<Vec<f64>> = speeds
        .iter()
        .map(|(_, speed)| crate::formula::constant(speed))
        .collect();
    let largest = constants.map(|speeds| speeds.into_iter().fold(0.0, f64::max));
    let mut result = Vec::new();
    for (domain, speed) in speeds {
        let speed = largest.map_or(speed, Expr::constant);
        let mut rates = [0.0, 0.0, 0.0].map(Expr::constant);
        for axis in 0..setup.problem.dimension() {
            let x = Expr::coordinate(axis);
            let sides = [
                (inner_low[axis] - low[axis], inner_low[axis] - &x),
                (high[axis] - inner_high[axis], &x - inner_high[axis]),
            ];
            for (thickness, depth) in sides {
                if thickness <= 1e-9 * (high[axis] - low[axis]) {
                    continue;
                }
                let depth = depth.max(&0.0.into());
                // The integral over the thickness, passed twice, gives the decay.
                let strength = 1.5 * ABSORPTION / thickness.powi(3) * &speed;
                rates[axis] = &rates[axis] + &strength * depth.pow(2.0);
                if axis == 0 && setup.axes()[0] == "r" {
                    // The circumference grows with the stretched radius.
                    rates[2] = strength * depth.pow(3.0) / (3.0 * &x);
                }
            }
        }
        result.push((domain, rates));
    }
    result
}

/// The factor for a phase in degrees.
fn read_phase(section: &Section, names: &Names) -> Result<Expr, ModelError> {
    match section.get("phase") {
        None => Ok(1.0.into()),
        Some(entry) => {
            let phase = entry.formula(names)? * (PI / 180.0);
            Ok((imaginary_unit() * phase).exp())
        }
    }
}

fn read_amplitudes(
    section: &Section,
    entry: &Entry,
    names: &Names,
    count: usize,
) -> Result<Vec<Expr>, ModelError> {
    let phase = read_phase(section, names)?;
    let values = entry.formulas(names, count)?;
    Ok(values.into_iter().map(|value| value * &phase).collect())
}

fn add_conditions(
    setup: &mut Setup<'_>,
    waves: &Waves<'_>,
    materials: &[(DomainId, Material)],
) -> Result<(), ModelError> {
    let active = &waves.active;
    let count = active.field.components();
    let is_scalar = count == 1;
    let conditions = conditions(setup, "waves")?;
    for (section, target) in &conditions {
        let mut any = section.get("absorbing").is_some();
        if let Some(entry) = section.get("conductor") {
            entry.switch()?;
            any = true;
            let nothing = vec![Expr::constant(0.0); count];
            prescribe_field(setup, waves, section, entry, target, &nothing)?;
        }
        if let Some(entry) = section.get("electric_field") {
            any = true;
            require_wave(waves, entry)?;
            let names = setup.given.clone();
            let values = read_amplitudes(section, entry, &names, count)?;
            prescribe_field(setup, waves, section, entry, target, &values)?;
        }
        if let Some(entry) = section.get("current_density") {
            any = true;
            let wave = require_wave(waves, entry)?;
            let (regions, names) = setup.load_regions(section, target, &active.domains)?;
            let density = read_amplitudes(section, entry, &names, count)?;
            for region in regions {
                wave.add_current(&mut setup.problem, region, &density)
                    .map_err(failed)?;
            }
        }
        let kinds = ["open", "impedance", "metal"].map(|key| section.get(key));
        let given_kind = kinds.iter().flatten().next();
        let mut given = kinds.iter().flatten();
        if let Some(entry) = given.next() {
            any = true;
            if let Some(other) = given.next() {
                return Err(
                    other.error("\"open\", \"impedance\" and \"metal\" are mutually exclusive")
                );
            }
            let wave = require_wave(waves, entry)?;
            add_open_boundary(setup, waves, wave, materials, section, (entry, target))?;
        } else if let Some(entry) = section.get("incoming") {
            return Err(entry.error("\"open\" or \"impedance\" required on this boundary"));
        }
        if let Some(entry) = section.get("port") {
            any = true;
            let wave = require_wave(waves, entry)?;
            if let Some(other) = given_kind {
                let message = format!("Not compatible with \"{}\"", other.key);
                return Err(entry.error(message));
            }
            let ids = boundaries(entry, target)?;
            let values = materials.iter().map(|(domain, material)| {
                let values = [&material.permittivity, &material.permeability];
                (*domain, values.map(Expr::clone))
            });
            let values: Vec<(DomainId, [Expr; 2])> = values.collect();
            add_port(setup, wave, section, entry, ids, &values)?;
        }
        if !any {
            let known = "conductor, open, port, impedance, metal, electric_field, current_density and \
                         absorbing";
            return Err(no_condition(section, known));
        }
    }
    if is_scalar && setup.problem.dimension() == 2 {
        constrain_axis(setup, active);
        if let Some(field) = waves.wave.and_then(|wave| wave.amplitude.imaginary) {
            for boundary in setup.axis.clone() {
                setup.problem.constrain(field, 0, boundary, 0.0);
            }
        }
    }
    Ok(())
}

fn require_wave<'w>(waves: &'w Waves<'_>, entry: &Entry) -> Result<&'w Wave, ModelError> {
    let wave = waves.wave.as_ref();
    wave.ok_or_else(|| entry.error("Not supported in eigenfrequency studies"))
}

/// Prescribes the tangential electric field on boundaries.
fn prescribe_field(
    setup: &mut Setup<'_>,
    waves: &Waves<'_>,
    section: &Section,
    entry: &Entry,
    target: &Target,
    values: &[Expr],
) -> Result<(), ModelError> {
    let amplitude = waves.wave.map_or(
        Amplitude {
            field: waves.active.field,
            imaginary: None,
            angular_frequency: 0.0,
        },
        |wave| wave.amplitude,
    );
    // For each field its value of every component.
    let mut parts: Vec<(Field, Vec<Expr>)> = Vec::new();
    for value in values {
        for (index, (field, part)) in amplitude
            .split(value)
            .map_err(failed)?
            .into_iter()
            .enumerate()
        {
            if parts.len() <= index {
                parts.push((field, Vec::new()));
            }
            parts[index].1.push(part);
        }
    }
    for &boundary in boundaries(entry, target)? {
        setup.sides(section.line, boundary, &waves.active.domains)?;
        for &(field, ref values) in &parts {
            if values.len() == 1 {
                let value = values[0].clone();
                setup.problem.constrain(field, 0, boundary, value);
            } else {
                setup.problem.constrain_tangential(field, boundary, values);
            }
        }
    }
    Ok(())
}

/// The unit vector along which a wave enters, if it is given.
pub(crate) fn read_direction(
    section: &Section,
    is_incoming: bool,
    names: &Names,
    dimension: usize,
) -> Result<Option<Vec<Expr>>, ModelError> {
    Ok(match section.get("direction") {
        Some(entry) if !is_incoming => {
            return Err(entry.error("\"incoming\" required"));
        }
        Some(entry) => {
            let values = entry.formulas(names, dimension)?;
            let length = crate::setup::magnitude(&values);
            Some(
                values
                    .iter()
                    .map(|value| value / &length)
                    .collect::<Vec<_>>(),
            )
        }
        None => None,
    })
}

/// Adds a boundary that waves pass, are absorbed by or enter through.
fn add_open_boundary(
    setup: &mut Setup<'_>,
    waves: &Waves<'_>,
    wave: &Wave,
    materials: &[(DomainId, Material)],
    section: &Section,
    (entry, target): (&Entry, &Target),
) -> Result<(), ModelError> {
    let active = &waves.active;
    let count = active.field.components();
    let dimension = setup.problem.dimension();
    let frequency = wave.amplitude.angular_frequency;
    let mut names = setup.given.clone();
    setup.define_normal(&mut names);
    let incoming = match section.get("incoming") {
        Some(entry) => Some(read_amplitudes(section, entry, &names, count)?),
        None => None,
    };
    let direction = read_direction(section, incoming.is_some(), &names, dimension)?;
    let ids = boundaries(entry, target)?.to_vec();
    for id in ids {
        setup.sides(section.line, id, &active.domains)?;
        for (domain, material) in materials {
            // Every domain has its own impedance.
            if !touches(setup, id, *domain) {
                continue;
            }
            let admittance = match entry.key.as_str() {
                "open" => {
                    entry.switch()?;
                    let [permittivity, permeability] = material.complex_at(frequency);
                    (permittivity / permeability).sqrt()
                }
                "impedance" => 1.0 / entry.formula(&names)?,
                _ => {
                    // The field decays within a thin skin of the metal.
                    let conductivity = entry.formula(&names)?;
                    let square = 2.0 / (frequency * &conductivity);
                    let depth = (square / VACUUM_PERMEABILITY).sqrt();
                    0.5 * conductivity * depth * (1.0 - imaginary_unit())
                }
            };
            let side = Region::Side(id, *domain);
            wave.add_admittance(&mut setup.problem, side, &admittance)
                .map_err(failed)?;
            if let Some(incoming) = &incoming {
                let direction = direction.as_deref();
                wave.add_incoming(&mut setup.problem, side, &admittance, incoming, direction)
                    .map_err(failed)?;
            }
        }
    }
    Ok(())
}
