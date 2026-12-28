//! A gas on polyhedra and an electric field on the elements of another mesh.

use weakform_fem::{Element, Problem, Region, SolveOptions};
use weakform_mesh::{BoundaryId, DomainId, Mesh, rectangle_mesh};
use weakform_physics::{add_electric_currents, joule_heating};
use weakform_symbolic::Expr;
use weakform_volumes::{Beyond, GasState, IdealGas, Overlap, Polyhedra, VolumeGas};

const GAS: IdealGas = IdealGas {
    heat_capacity_ratio: 1.4,
    gas_constant: 1.0,
};
const ALL: [DomainId; 1] = [DomainId(0)];

/// The heat in each cell of a mesh, by a voltage of one between `y_min` and `y_max`,
/// and its total.
fn heat_of_current(mesh: &Mesh, conductivity: &[f64]) -> (Vec<f64>, f64) {
    let mut problem = Problem::new(mesh.clone());
    let potential = problem.add_field("potential", 1, Element::Linear);
    let given = problem.add_field("conductivity", 1, Element::Constant);
    let heat = problem.add_field("heat", 1, Element::Constant);
    add_electric_currents(&mut problem, Region::Volume, potential, &given.value(0));
    for (name, value) in [("y_min", 0.0), ("y_max", 1.0)] {
        let boundary = mesh.boundary(name).unwrap();
        problem.constrain(potential, 0, boundary, Expr::from(value));
    }
    let source = joule_heating(&problem, potential, &given.value(0));
    problem.add_term(Region::Volume, heat.value_slot(0), heat.value(0) - &source);
    let mut state = problem.zero_state();
    problem.set_values(&mut state, given, 0, |cell, _| conductivity[cell]);
    let options = SolveOptions::default();
    problem
        .restricted_to(potential)
        .solve(&mut state, &options)
        .unwrap();
    problem
        .restricted_to(heat)
        .solve(&mut state, &options)
        .unwrap();
    let total = problem
        .integrate(&state, Region::Volume, &source, 2)
        .unwrap();
    // All cells of a channel have the same size.
    let size = 0.25 / mesh.cell_count() as f64;
    let values = problem.values(&state, heat, 0).into_iter();
    (values.map(|value| value * size).collect(), total)
}

#[test]
fn a_current_heats_and_slows_a_supersonic_flow() {
    // The electric field has a coarse mesh whose cells do not fit to those of the gas.
    let channel = |divisions| rectangle_mesh([0.0; 2], [1.0, 0.25], divisions);
    let (gas_mesh, field_mesh) = (channel([40, 8]), channel([13, 3]));
    let volumes = Polyhedra::around_vertices(&gas_mesh, &ALL);
    let overlap = Overlap::new(&volumes, (&gas_mesh, &ALL), (&field_mesh, &ALL));
    let inlet = GasState {
        density: 1.4,
        velocity: [3.0, 0.0, 0.0],
        pressure: 1.0,
    };
    let boundary = |name: &str| -> BoundaryId { gas_mesh.boundary(name).unwrap() };
    let names = gas_mesh.boundary_names().len();
    let run = |conductivity: &dyn Fn(f64) -> f64, exchanges: usize| {
        let mut flow = VolumeGas::new(volumes.clone(), GAS, names, |_| inlet);
        flow.set_boundary(boundary("x_min"), Beyond::Gas(inlet));
        flow.set_boundary(boundary("x_max"), Beyond::Same);
        let mut power = 0.0;
        for _ in 0..exchanges {
            let states = flow.states();
            let values: Vec<f64> = states
                .iter()
                .map(|state| conductivity(GAS.temperature(state)))
                .collect();
            let values: Option<Vec<f64>> = overlap.to_cells(&values).into_iter().collect();
            let (heat, total) = heat_of_current(&field_mesh, &values.unwrap());
            power = total;
            flow.set_heating(overlap.to_volumes(&heat));
            flow.advance(0.1).unwrap();
        }
        (flow, power)
    };
    // The energy that leaves in some time, less what enters, is the heat of the current.
    let gained = |flow: &mut VolumeGas| {
        let before = flow.energy_loss().iter().sum::<f64>();
        flow.advance(0.1).unwrap();
        (flow.energy_loss().iter().sum::<f64>() - before) / 0.1
    };

    // With a constant conductivity, the solution is known: the flow of mass, momentum and
    // energy follows from the heat up to each place (Rayleigh flow).
    let (mut flow, power) = run(&|_| 0.1, 15);
    let heating = 0.1 / 0.25_f64.powi(2);
    assert!((power / (heating * 0.25) - 1.0).abs() < 1e-9);
    assert!((gained(&mut flow) / power - 1.0).abs() < 1e-3);
    let g = GAS.heat_capacity_ratio;
    let mass = inlet.density * inlet.velocity[0];
    let push = inlet.pressure + mass * inlet.velocity[0];
    let enthalpy = g / (g - 1.0) * inlet.pressure / inlet.density + 4.5;
    for (state, center) in flow.states().iter().zip(flow.volumes().centers()) {
        let total = enthalpy + heating * center[0] / mass;
        // g/(g - 1)*(push - mass*u)*u/mass + u^2/2 = total, for the supersonic branch.
        let (a, b) = (g / (g - 1.0) - 0.5, g / (g - 1.0) * push / mass);
        let speed = (b + (b * b - 4.0 * a * total).sqrt()) / (2.0 * a);
        let pressure = push - mass * speed;
        assert!((state.velocity[0] / speed - 1.0).abs() < 0.01, "{center:?}");
        assert!((state.pressure / pressure - 1.0).abs() < 0.01, "{center:?}");
    }

    // Hot gas conducts better, so that both influence each other.
    let (mut flow, power) = run(&|temperature| 0.15 * temperature, 25);
    let gained = gained(&mut flow);
    println!("electric power {power}, gained by the gas {gained}");
    assert!((gained / power - 1.0).abs() < 1e-3);
}
