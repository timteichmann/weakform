//! Gases in finite volumes compared with exact solutions.

use std::f64::consts::PI;

use weakform_mesh::{BoundaryId, DomainId, Mesh, Point, interval_mesh, rectangle_mesh};
use weakform_volumes::{Beyond, GasState, IdealGas, Polyhedra, VolumeGas};

const AIR: IdealGas = IdealGas {
    heat_capacity_ratio: 1.4,
    gas_constant: 1.0,
};
const ALL: [DomainId; 1] = [DomainId(0)];

fn fill(mesh: &Mesh, volumes: Polyhedra, initial: impl Fn(Point) -> GasState) -> VolumeGas {
    VolumeGas::new(volumes, AIR, mesh.boundary_names().len(), initial)
}

/// The density behind the shock and the pressure and speed between the waves of a tube with
/// gas at rest, whose temperature is that of the pressure on both sides at a density of one.
fn between_waves(high: f64, low: f64) -> (f64, f64, f64) {
    let g = AIR.heat_capacity_ratio;
    let fan = |p: f64| {
        let sound = (g * high).sqrt();
        2.0 * sound / (g - 1.0) * (1.0 - (p / high).powf((g - 1.0) / (2.0 * g)))
    };
    let shock = |p: f64| (p - low) * (2.0 / (g + 1.0) / (p + (g - 1.0) / (g + 1.0) * low)).sqrt();
    let (mut below, mut above) = (low, high);
    for _ in 0..200 {
        let middle = 0.5 * (below + above);
        if shock(middle) < fan(middle) {
            below = middle;
        } else {
            above = middle;
        }
    }
    let ratio = below / low;
    let edge = (g - 1.0) / (g + 1.0);
    ((ratio + edge) / (edge * ratio + 1.0), below, shock(below))
}

#[test]
fn shocks_of_any_strength_are_captured() {
    for ratio in [1e1, 1e3, 1e5, 1e7] {
        let mesh = interval_mesh(0.0, 1.0, 400);
        let volumes = Polyhedra::around_vertices(&mesh, &ALL);
        let mut tube = fill(&mesh, volumes, |[x, ..]| GasState {
            density: 1.0,
            velocity: [0.0; 3],
            pressure: if x < 0.5 { ratio } else { 1.0 },
        });
        let (density, pressure, speed) = between_waves(ratio, 1.0);
        // The shock moves by 0.35.
        let shock = speed * density / (density - 1.0);
        let before = tube.energy();
        tube.advance(0.35 / shock).unwrap();
        let states = tube.states();
        let contact = 0.5 + 0.35 * speed / shock;
        let near = |x: f64| states[(x * 400.0).round() as usize];
        let found = near(0.5 * (contact + 0.85));
        println!("{ratio:e} {found:?} exact {density} {speed} {pressure}");
        assert!((found.density / density - 1.0).abs() < 0.02);
        assert!((found.velocity[0] / speed - 1.0).abs() < 0.01);
        assert!((found.pressure / pressure - 1.0).abs() < 0.01);
        assert!((near(0.87).pressure - 1.0).abs() < 0.01);
        let highest = states.iter().map(|state| state.density).fold(0.0, f64::max);
        assert!(highest < 1.02 * density, "{highest}");
        assert!((tube.energy() / before - 1.0).abs() < 1e-12);
    }
}

#[test]
fn standing_shocks_stay_straight() {
    // Strong shocks that stand still collapse if a method is unstable.
    let mesh = rectangle_mesh([0.0; 2], [24.0, 16.0], [24, 16]);
    let volumes = Polyhedra::around_vertices(&mesh, &ALL);
    // A shock at Mach 10.
    let ahead = GasState {
        density: 1.4,
        velocity: [10.0, 0.0, 0.0],
        pressure: 1.0,
    };
    let behind = GasState {
        density: 8.0,
        velocity: [1.75, 0.0, 0.0],
        pressure: 116.5,
    };
    let mut channel = fill(
        &mesh,
        volumes,
        |[x, ..]| if x < 8.5 { ahead } else { behind },
    );
    for (name, state) in [("x_min", ahead), ("x_max", behind)] {
        let boundary = mesh.boundary(name).unwrap();
        channel.set_boundary(boundary, Beyond::Gas(state));
    }
    channel.advance(30.0).unwrap();
    // The mass in each row of volumes tells where the shock is.
    let mut rows = [[0.0; 2]; 17];
    let volumes = channel.volumes();
    let places = volumes.centers().iter().zip(volumes.sizes());
    for (state, (center, size)) in channel.states().iter().zip(places) {
        let [mass, area] = &mut rows[center[1].round() as usize];
        *mass += size * state.density;
        *area += size;
    }
    let position = |[mass, area]: &[f64; 2]| 24.0 * (8.0 - mass / area) / (8.0 - 1.4);
    let positions: Vec<f64> = rows.iter().map(position).collect();
    let first = positions.iter().copied().fold(f64::INFINITY, f64::min);
    let last = positions.iter().copied().fold(0.0, f64::max);
    println!("shock between {first} and {last}");
    assert!(last - first < 0.5, "half a cell");
}

/// Mean error of the density after a vortex has moved with the flow through an irregular mesh.
fn vortex_error(n: usize) -> f64 {
    let wave = |a: f64, b: f64| (PI * a / 5.0).sin() * (PI * b / 5.0).sin();
    let mesh = rectangle_mesh([0.0; 2], [10.0; 2], [n, n])
        .with_positions(|[x, y, _]| [x + 0.4 * wave(x, y), y - 0.4 * wave(x, y), 0.0]);
    let exact = |[x, y, _]: Point, time: f64| {
        let (x, y) = (x - 4.0 - time, y - 5.0);
        let swirl = 3.0 / (2.0 * PI) * (0.5 - x * x - y * y).exp();
        let g = AIR.heat_capacity_ratio;
        let temperature = 1.0 - (g - 1.0) / (4.0 * g) * swirl * swirl;
        let density = temperature.powf(1.0 / (g - 1.0));
        GasState {
            density,
            velocity: [1.0 - swirl * y, swirl * x, 0.0],
            pressure: density * temperature,
        }
    };
    let volumes = Polyhedra::around_vertices(&mesh, &ALL);
    let mut flow = fill(&mesh, volumes, |place| exact(place, 0.0));
    let far = exact([1e3, 1e3, 0.0], 0.0);
    for boundary in 0..4 {
        flow.set_boundary(BoundaryId(boundary), Beyond::Gas(far));
    }
    flow.advance(1.0).unwrap();
    let volumes = flow.volumes();
    let states = flow.states();
    let errors = states.iter().zip(volumes.centers()).zip(volumes.sizes());
    errors
        .map(|((state, &center), size)| (state.density - exact(center, 1.0).density).abs() * size)
        .sum::<f64>()
        / 100.0
}

#[test]
fn vortices_converge_with_second_order() {
    let [coarse, fine] = [40, 80].map(vortex_error);
    let rate = (coarse / fine).log2();
    println!("vortex {coarse:e} {fine:e} rate {rate}");
    assert!(rate > 1.7, "{rate}");
}

#[test]
fn gas_at_rest_stays_at_rest() {
    let mesh = weakform_mesh::box_mesh([1.0; 3], [4, 3, 3])
        .with_positions(|[x, y, z]| [x + 0.2 * y * z, y - 0.1 * x, z + 0.2 * x * y]);
    let volumes = Polyhedra::around_vertices(&mesh, &ALL);
    let mut gas = fill(&mesh, volumes, |_| GasState {
        density: 1.2,
        velocity: [0.0; 3],
        pressure: 1e5,
    });
    gas.advance(0.1).unwrap();
    assert!(gas.step_count() > 100);
    for state in gas.states() {
        assert!((state.density - 1.2).abs() < 1e-10);
        assert!(state.velocity.iter().all(|v| v.abs() < 1e-8));
    }
}
