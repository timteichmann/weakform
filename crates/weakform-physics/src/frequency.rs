//! Turbulence described by its energy and its frequency.

use std::sync::{Arc, LazyLock};

use weakform_fem::{Field, Problem, Region, delayed};
use weakform_symbolic::{Expr, Outside, Table, sum};

use crate::flow::{flow_gradient, material_rate};
use crate::operators::{Tensor, add_flux};
use crate::turbulence::{KARMAN, Transported, distance_from};
use crate::volumes::VolumeFlow;

/// Decay of the energy by the frequency.
const DECAY: f64 = 0.09;
/// Largest shear stress compared to the energy, next to walls.
const STRESS_LIMIT: f64 = 0.31;
/// Largest production of energy compared to its decay.
const PRODUCTION_LIMIT: f64 = 10.0;

/// Constants next to walls and far from them.
struct Constants {
    /// Spreading of the frequency.
    frequency: [f64; 2],
    decay: [f64; 2],
    growth: [f64; 2],
}

// With this growth, the slope of the velocity next to walls is that of the known profile.
const CONSTANTS: Constants = Constants {
    frequency: [0.5, 0.856],
    decay: [0.075, 0.0828],
    // The root of the decay of the energy is 0.3.
    growth: [0.075 / DECAY - 0.5 * KARMAN * KARMAN / 0.3, 0.44],
};

/// Spreading of the energy next to walls and far from them.
///
/// Next to walls, Menter's model with a limit for the stress has another value.
fn energy_spreading(limits_stress: bool) -> [f64; 2] {
    [if limits_stress { 0.85 } else { 0.5 }, 1.0]
}

/// The energy `k`, the logarithm of the product of frequency and distance, and the
/// distance from the wall.
///
/// This logarithm is constant next to walls outside of the viscous layer, so that even
/// coarse cells can describe it.
type Fields<'a> = (&'a Expr, Field, &'a Expr);

pub(crate) fn frequency(field: Field, distance: &Expr) -> Expr {
    field.value(0).exp() / distance
}

/// The larger of two positive values, with a smooth change from one to the other.
///
/// At a sharp one, the solver would jump back and forth between both sides. The result is
/// exact if the values differ by more than 3 %, as both limits of the viscosity do in
/// ordinary flow along walls.
fn larger(a: &Expr, b: &Expr) -> Expr {
    const WIDTH: f64 = 0.015;
    let zero = Expr::constant(0.0);
    let width = WIDTH * (a + b);
    let excess = a - b;
    let blended = (&excess + &width).max(&zero).min(&(2.0 * &width));
    b + blended.pow(2.0) / (4.0 * &width) + (excess - width).max(&zero)
}

fn smaller(a: &Expr, b: &Expr) -> Expr {
    a * b / larger(a, b)
}

/// Rises from 0 to 1 around 1.
fn step(value: &Expr, power: f64) -> Expr {
    let argument = value.min(&Expr::constant(3.0)).pow(power);
    let square = (-2.0 * argument).exp();
    (1.0 - &square) / (1.0 + square)
}

/// The magnitude of the rate at which the fluid is sheared.
fn shear(slopes: &Tensor, floor: &Expr) -> Expr {
    let pairs = (0..3).flat_map(|i| (0..3).map(move |j| [i, j]));
    let square = sum(pairs.map(|[i, j]| 0.5 * (&slopes[i][j] + &slopes[j][i]).pow(2.0)));
    (square + floor.pow(2.0)).sqrt()
}

/// The lowest shear that matters.
fn floor(viscosity: &Expr, distance: &Expr) -> Expr {
    1e-6 * viscosity / distance.pow(2.0)
}

/// Two estimates of the size of eddies compared to the distance from the wall.
fn sizes((energy, field, distance): Fields<'_>, viscosity: &Expr) -> [Expr; 2] {
    let frequency = frequency(field, distance);
    // Far below any relevant energy, which keeps the derivative of the root finite.
    let floor = (1e-3 * viscosity / distance).pow(2.0);
    [
        (energy + floor).sqrt() / (DECAY * &frequency * distance),
        500.0 * viscosity / (distance.pow(2.0) * frequency),
    ]
}

/// Where the shear stress is limited: a number that falls from 1 to 0 far from walls.
fn stress_limit(fields: Fields<'_>, viscosity: &Expr) -> Expr {
    let [turbulent, viscous] = sizes(fields, viscosity);
    step(&larger(&(2.0 * turbulent), &viscous), 2.0)
}

/// The denominator in the ratio of energy and viscosity, with the [`stress_limit`] if there
/// is one.
fn limited_frequency(shear: &Expr, fields: Fields<'_>, limit: Option<&Expr>) -> Expr {
    let frequency = frequency(fields.1, fields.2);
    match limit {
        Some(limit) => larger(&frequency, &(shear * limit / STRESS_LIMIT)),
        None => frequency,
    }
}

/// The kinematic viscosity caused by turbulence.
pub(crate) fn limited_viscosity(
    gradient: &Tensor,
    fields: Fields<'_>,
    viscosity: &Expr,
    limits_stress: bool,
) -> Expr {
    let shear = shear(gradient, &floor(viscosity, fields.2));
    let limit = limits_stress.then(|| stress_limit(fields, viscosity));
    fields.0 / limited_frequency(&shear, fields, limit.as_ref())
}

/// Adds the generation, transport and decay of the energy and of the frequency.
///
/// The latter equation is divided by the frequency, whose logarithm it describes then.
pub(crate) fn add_frequency_transport(
    problem: &mut Problem,
    region: Region,
    (velocity, swirl, flow): (Field, Option<Field>, Option<&VolumeFlow>),
    (strength, field, distance_field): (Field, Field, Field),
    (density, viscosity): (&Expr, &Expr),
    limits_stress: bool,
) -> Vec<Transported> {
    let distance = distance_from(distance_field);
    let energy = strength.value(0).max(&Expr::constant(0.0));
    let omega = frequency(field, &distance);
    let fields = (&energy, field, &distance);
    let slopes = |field: Field| -> Vec<Expr> {
        (0..problem.dimension())
            .map(|axis| field.derivative(0, axis))
            .collect()
    };
    let (energy_slopes, distance_slopes) = (slopes(strength), slopes(distance_field));
    // Those of the logarithm of the frequency.
    let slopes: Vec<Expr> = (slopes(field).iter().zip(&distance_slopes))
        .map(|(slope, distance_slope)| slope - distance_slope / &distance)
        .collect();
    let common = sum(energy_slopes.iter().zip(&slopes).map(|(a, b)| a * b));

    // Whether the equation for the frequency holds, or else that for the dissipation,
    // which differs by a term with both gradients.
    let cross = 2.0 * CONSTANTS.frequency[1] * common;
    let near_wall = {
        let [turbulent, viscous] = sizes(fields, viscosity);
        let square = distance.pow(2.0);
        // Without energy, the ratio must be large as well.
        let energy = &energy + (1e-2 * viscosity / &distance).pow(2.0);
        let crossing = (&cross * square).max(&Expr::constant(0.0)) + 1e-6 * &energy;
        let outer = 4.0 * CONSTANTS.frequency[1] * energy / crossing;
        step(&smaller(&outer, &larger(&turbulent, &viscous)), 4.0)
    };
    let mixed = |[inner, outer]: [f64; 2]| outer + (inner - outer) * &near_wall;
    // This and the limit of the stress change so suddenly in fluid at rest that steps would
    // hardly converge.
    let delayed_near_wall = delayed(&near_wall);
    let delayed_mixed = |[inner, outer]: [f64; 2]| outer + (inner - outer) * &delayed_near_wall;

    let gradient = flow_gradient(problem, velocity, swirl);
    let shear = shear(&gradient, &floor(viscosity, &distance));
    let stress_limit = limits_stress.then(|| stress_limit(fields, viscosity));
    let current_eddies = &energy / limited_frequency(&shear, fields, stress_limit.as_ref());
    let stress_limit = stress_limit.as_ref().map(delayed);
    let limited = limited_frequency(&shear, fields, stress_limit.as_ref());
    // Where the fluid hits an obstacle, much more would be generated.
    let limit = PRODUCTION_LIMIT * DECAY * &omega * &limited;
    let square = smaller(&shear.pow(2.0), &limit);
    let eddies = &energy / &limited;

    let generating = delayed(&strength.value(0)).max(&Expr::constant(0.0));
    let source = generating * &square / &limited - DECAY * &omega * strength.value(0);
    // Control volumes only leave the part that the distance contributes.
    let transport = match flow {
        Some(_) => Expr::constant(0.0),
        None => material_rate(problem, velocity, strength, 0),
    };
    let excess = density * (transport - source);
    problem.add_term(region, strength.value_slot(0), excess.clone());
    let energy_excess = excess + density * strength.rate(0);
    let energy_diffusivity =
        density * (viscosity + mixed(energy_spreading(limits_stress)) * &current_eddies);
    let spreading =
        density * (viscosity + delayed_mixed(energy_spreading(limits_stress)) * &eddies);
    let flux: Vec<Expr> = energy_slopes
        .iter()
        .map(|slope| &spreading * slope)
        .collect();
    add_flux(problem, region, strength, 0, &flux);
    if let Some(flow) = flow {
        let negligible = 0.1 * &energy + (1e-2 * viscosity / &distance).pow(2.0);
        flow.add_transport(
            problem,
            (strength, 0),
            density,
            &energy_diffusivity,
            &negligible,
        );
    }

    let diffusivity = density * (viscosity + mixed(CONSTANTS.frequency) * current_eddies);
    let spreading = viscosity + delayed_mixed(CONSTANTS.frequency) * eddies;
    let steepness = sum(slopes.iter().map(|slope| slope.pow(2.0)));
    let source = delayed_mixed(CONSTANTS.growth) * square / &omega
        - delayed_mixed(CONSTANTS.decay) * &omega
        + &spreading * steepness
        + (1.0 - &delayed_near_wall) * cross / omega;
    let carried = match flow {
        Some(_) => distance_slopes
            .iter()
            .map(|slope| -slope / &distance)
            .collect(),
        None => slopes.clone(),
    };
    let transport = sum(carried
        .iter()
        .enumerate()
        .map(|(axis, slope)| velocity.value(axis) * slope));
    let excess = density * (transport - source);
    problem.add_term(region, field.value_slot(0), excess.clone());
    let spreading = density * spreading;
    let flux: Vec<Expr> = slopes.iter().map(|slope| &spreading * slope).collect();
    add_flux(problem, region, field, 0, &flux);
    if let Some(flow) = flow {
        flow.add_transport(problem, (field, 0), density, &diffusivity, &0.1.into());
    }
    vec![
        Transported {
            field: strength,
            excess: energy_excess,
            diffusivity: energy_diffusivity,
        },
        Transported {
            field,
            excess: excess + density * field.rate(0),
            diffusivity,
        },
    ]
}

// The solution of the equations next to a wall, where the shear stress is constant. All
// quantities are in units of the viscosity and of the friction velocity.

/// Distance from the wall, velocity, energy and frequency.
type Profile = [[f64; 4]; 25];

/// Without a limit for the stress. Computed on a fine grid.
const BASELINE_PROFILE: Profile = [
    [0.50182, 0.50182, 0.00031483, 317.7],
    [0.99638, 0.99637, 0.0028839, 80.635],
    [1.9981, 1.9977, 0.027191, 20.231],
    [3.0035, 2.9982, 0.099803, 9.2462],
    [4.007, 3.9778, 0.2423, 5.5382],
    [4.9866, 4.8886, 0.45145, 3.9005],
    [6.0232, 5.7713, 0.72395, 2.96],
    [8.0357, 7.1914, 1.2668, 1.9967],
    [10.0, 8.2433, 1.696, 1.4896],
    [11.959, 9.056, 2.0098, 1.1724],
    [15.031, 10.023, 2.339, 0.86516],
    [20.054, 11.137, 2.6435, 0.59437],
    [24.956, 11.916, 2.8087, 0.45066],
    [30.144, 12.552, 2.9174, 0.35693],
    [39.818, 13.438, 3.0353, 0.25558],
    [59.853, 14.654, 3.1473, 0.15958],
    [100.36, 16.1, 3.2285, 0.089969],
    [199.28, 17.918, 3.283, 0.043268],
    [502.28, 20.27, 3.314, 0.016623],
    [997.31, 21.977, 3.3237, 0.0082723],
    [3006.3, 24.695, 3.3302, 0.0027194],
    [10009.0, 27.638, 3.3324, 0.00081381],
    [29874.0, 30.309, 3.333, 0.00027234],
    [100460.0, 33.268, 3.3332, 0.000080947],
    [199460.0, 34.941, 3.3333, 0.000040765],
];

/// With a limit for the stress. Computed on a fine grid.
const LIMITED_PROFILE: Profile = [
    [0.50182, 0.50182, 0.00035256, 317.7],
    [0.99638, 0.99638, 0.0032294, 80.635],
    [1.9981, 1.9977, 0.03044, 20.229],
    [3.0035, 2.9976, 0.11151, 9.2423],
    [4.007, 3.9746, 0.26903, 5.5296],
    [4.9866, 4.8786, 0.49503, 3.8873],
    [6.0232, 5.7496, 0.77959, 2.944],
    [8.0357, 7.1442, 1.3181, 1.9845],
    [10.0, 8.181, 1.7272, 1.4868],
    [11.959, 8.9958, 2.0255, 1.1756],
    [15.031, 9.9774, 2.3396, 0.87026],
    [20.054, 11.107, 2.63, 0.59836],
    [24.956, 11.894, 2.79, 0.45402],
    [30.144, 12.538, 2.8975, 0.3597],
    [39.818, 13.436, 3.0165, 0.25753],
    [59.853, 14.667, 3.1323, 0.16066],
    [100.36, 16.127, 3.2184, 0.090439],
    [199.28, 17.956, 3.2774, 0.043418],
    [502.28, 20.317, 3.3117, 0.016653],
    [997.31, 22.028, 3.3225, 0.0082814],
    [3006.3, 24.748, 3.3298, 0.0027207],
    [10009.0, 27.693, 3.3323, 0.00081396],
    [29874.0, 30.364, 3.333, 0.00027237],
    [100460.0, 33.323, 3.3332, 0.000080957],
    [199460.0, 34.996, 3.3333, 0.000040768],
];

struct Tables {
    distance: Arc<Table>,
    energy: Arc<Table>,
    frequency: Arc<Table>,
}

/// Logarithms over that of the Reynolds number with distance and velocity. They are
/// almost linear at both ends.
fn create_tables(profile: &Profile) -> Tables {
    let reynolds: Vec<f64> = profile.iter().map(|row| (row[0] * row[1]).ln()).collect();
    let table = |column: usize| {
        let values = profile.iter().map(|row| row[column].ln()).collect();
        let table = Table::smooth(reynolds.clone(), values, Outside::Linear);
        Arc::new(table.expect("the numbers increase"))
    };
    Tables {
        distance: table(0),
        energy: table(2),
        frequency: table(3),
    }
}

/// The tables of a model with or without a limit for the stress.
fn tables(limits_stress: bool) -> &'static Tables {
    static BASELINE: LazyLock<Tables> = LazyLock::new(|| create_tables(&BASELINE_PROFILE));
    static LIMITED: LazyLock<Tables> = LazyLock::new(|| create_tables(&LIMITED_PROFILE));
    if limits_stress { &LIMITED } else { &BASELINE }
}

/// The distance from a wall, from the Reynolds number formed with it and the velocity.
pub(crate) fn wall_distance(reynolds: &Expr, limits_stress: bool) -> Expr {
    reynolds.ln().look_up(&tables(limits_stress).distance).exp()
}

/// The energy and the logarithm of the frequency at a distance from a wall.
pub(crate) fn wall_turbulence(reynolds: &Expr, limits_stress: bool) -> (Expr, Expr) {
    let tables = tables(limits_stress);
    let logarithm = reynolds.ln();
    let energy = logarithm.look_up(&tables.energy).exp();
    (energy, logarithm.look_up(&tables.frequency))
}
