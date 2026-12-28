//! Coupled physics compared with solutions that were chosen beforehand.
//!
//! The sources that such a solution needs follow from the equations. Errors must then fall
//! with the size of the cells as fast as the elements allow, which shows that every term is
//! right, also those that connect the physics.

use std::path::Path;

use weakform_model::Simulation;

fn solve(text: &str) -> Vec<(String, f64)> {
    let mut simulation =
        Simulation::new(text, Path::new(""), &[]).unwrap_or_else(|e| panic!("{e}"));
    let (solutions, _) = simulation
        .run(None, |_| ())
        .unwrap_or_else(|e| panic!("{e}"));
    let last = solutions.last().unwrap();
    simulation.results(&last.state).unwrap()
}

/// Checks how fast the errors fall if the cells become half as large.
fn check_orders(model: impl Fn(usize) -> String, coarse: usize, orders: &[(&str, f64)]) {
    let [first, second] = [coarse, 2 * coarse].map(|n| solve(&model(n)));
    for ((name, before), (_, after)) in first.iter().zip(&second) {
        // The results are mean squares.
        let order = 0.5 * (before / after).log2();
        println!("{name}: error {:.2e}, order {order:.2}", after.sqrt());
        let least = orders.iter().find(|(other, _)| other == name);
        let (_, least) = least.unwrap_or_else(|| panic!("{name}"));
        assert!(order > *least, "{name}: order {order}");
    }
}

/// A flow whose viscosity depends on the temperature, which friction and a substance
/// heat, while both push the fluid.
fn warm_flow(method: &str, n: usize) -> String {
    format!(
        "
        [parameters]
        psi = cos(x + 0.3)*sin(1.5*y + 0.2)
        u = derivative(psi, y)
        v = -derivative(psi, x)
        P = sin(2*x)*cos(y)
        W = 1 + 0.3*sin(2*x + y)
        C = 1 + 0.3*cos(x - 2*y)
        mu = 0.1*(1 + 0.5*W)
        xx = 2*mu*derivative(u, x)
        xy = mu*(derivative(u, y) + derivative(v, x))
        yy = 2*mu*derivative(v, y)
        fx = 2*(u*derivative(u, x) + v*derivative(u, y)) + derivative(P, x) - derivative(xx, x) - derivative(xy, y)
        fy = 2*(u*derivative(v, x) + v*derivative(v, y)) + derivative(P, y) - derivative(xy, x) - derivative(yy, y)
        friction = xx*derivative(u, x) + yy*derivative(v, y) + xy*(derivative(u, y) + derivative(v, x))
        k = 0.1*(1 + 0.2*C)
        warmth = 6*(u*derivative(W, x) + v*derivative(W, y)) - derivative(k*derivative(W, x), x) - derivative(k*derivative(W, y), y)
        d = 0.1*W
        amount = u*derivative(C, x) + v*derivative(C, y) - derivative(d*derivative(C, x), x) - derivative(d*derivative(C, y), y)
        [geometry]
        rectangle = 0, 0, 1, 1
        [mesh]
        divisions = {n}, {n}
        [material.fluid]
        density = 2
        viscosity = 0.1*(1 + 0.5*T)
        heat_capacity = 3
        conductivity = 0.1*(1 + 0.2*c)
        diffusivity = 0.1*T
        [flow]
        {method}
        force = fx + (c - C), fy - 2*(T - W)
        [flow.sides]
        boundaries = x_min, y_min, y_max
        velocity = u, v
        [flow.x_max]
        force = (xx - P)*nx + xy*ny, xy*nx + (yy - P)*ny
        [heat]
        initial = 1
        source = warmth + 0.1*(1 + 0.5*T)*shear_rate^2 - friction + 2*(c^2 - C^2)
        [heat.all]
        boundaries = x_min, x_max, y_min, y_max
        temperature = W
        [species]
        names = c
        initial = 1
        source = amount - T*c + W*C
        [species.all]
        boundaries = x_min, x_max, y_min, y_max
        concentration = C
        [results]
        velocity = average: (vx - u)^2 + (vy - v)^2
        pressure = average: (p - P)^2
        temperature = average: (T - W)^2
        substance = average: (c - C)^2
        "
    )
}

#[test]
fn warm_flow_with_a_substance_converges() {
    let quadratic = [
        ("velocity", 2.7),
        ("pressure", 1.8),
        ("temperature", 2.7),
        ("substance", 2.7),
    ];
    let linear = [
        ("velocity", 1.8),
        ("pressure", 1.3),
        ("temperature", 1.8),
        ("substance", 1.8),
    ];
    for (method, orders) in [
        ("order = 2", quadratic),
        ("order = 1", linear),
        ("method = volumes", linear),
    ] {
        println!("{method}");
        check_orders(|n| warm_flow(method, n), 12, &orders);
    }
}

/// Heat, a substance and a flow that act on each other in a region whose boundary moves in
/// both directions, for any change in time.
fn moving_flow(method: &str, n: usize) -> String {
    // The solution at any place.
    let u = |x: &str, y: &str| format!("(1 + 0.5*sin(3*t))*1.5*cos({x} + 0.3)*cos(1.5*{y} + 0.2)");
    let v = |x: &str, y: &str| format!("(1 + 0.5*sin(3*t))*sin({x} + 0.3)*sin(1.5*{y} + 0.2)");
    let p = |x: &str, y: &str| format!("cos(2*t)*sin(2*{x})*cos({y})");
    let w = |x: &str, y: &str| format!("(1 + 0.3*sin(2*{x} + {y} - 2*t))");
    let c = |x: &str, y: &str| format!("(1 + 0.3*cos({x} - 2*{y} + 3*t))");
    let [us, vs, ps, ws, cs] = [
        u("x", "y"),
        v("x", "y"),
        p("x", "y"),
        w("x", "y"),
        c("x", "y"),
    ];
    // The same where the mesh has moved to.
    let (x, y) = ("(x + mesh_x)", "(y + mesh_y)");
    let [um, vm, pm, wm, cm] = [u(x, y), v(x, y), p(x, y), w(x, y), c(x, y)];
    let (x, y) = ("(x + mx)", "(y + my)");
    let [ub, vb, wb, cb] = [u(x, y), v(x, y), w(x, y), c(x, y)];
    let step = 0.4 / n as f64;
    format!(
        "
        [parameters]
        mx = 0.1*sin(2*t)*sin(3*y + x)
        my = 0.1*sin(3*t)*cos(2*x - y)
        u = {us}
        v = {vs}
        P = {ps}
        W = {ws}
        C = {cs}
        mu = 0.1*(1 + 0.5*W)
        xx = 2*mu*derivative(u, x)
        xy = mu*(derivative(u, y) + derivative(v, x))
        yy = 2*mu*derivative(v, y)
        fx = 2*(derivative(u, t) + u*derivative(u, x) + v*derivative(u, y)) + derivative(P, x) - derivative(xx, x) - derivative(xy, y)
        fy = 2*(derivative(v, t) + u*derivative(v, x) + v*derivative(v, y)) + derivative(P, y) - derivative(xy, x) - derivative(yy, y)
        friction = xx*derivative(u, x) + yy*derivative(v, y) + xy*(derivative(u, y) + derivative(v, x))
        k = 0.1*(1 + 0.2*C)
        warmth = 6*(derivative(W, t) + u*derivative(W, x) + v*derivative(W, y)) - derivative(k*derivative(W, x), x) - derivative(k*derivative(W, y), y)
        d = 0.1*W
        amount = derivative(C, t) + u*derivative(C, x) + v*derivative(C, y) - derivative(d*derivative(C, x), x) - derivative(d*derivative(C, y), y)
        [geometry]
        rectangle = 0, 0, 1, 1
        [mesh]
        divisions = {n}, {n}
        [material.fluid]
        density = 2
        viscosity = 0.1*(1 + 0.5*T)
        heat_capacity = 3
        conductivity = 0.1*(1 + 0.2*c)
        diffusivity = 0.1*T
        [moving_mesh]
        [moving_mesh.all]
        boundaries = x_min, x_max, y_min, y_max
        displacement = mx, my
        [flow]
        {method}
        initial = u, v
        force = fx + (c - C), fy - 2*(T - W)
        [flow.sides]
        boundaries = x_min, y_min, y_max
        velocity = {ub}, {vb}
        [flow.x_max]
        force = (xx - P)*nx + xy*ny, xy*nx + (yy - P)*ny
        [heat]
        initial = W
        source = warmth + 0.1*(1 + 0.5*T)*shear_rate^2 - friction + 2*(c^2 - C^2)
        [heat.all]
        boundaries = x_min, x_max, y_min, y_max
        temperature = {wb}
        [species]
        names = c
        initial = C
        source = amount - T*c + W*C
        [species.all]
        boundaries = x_min, x_max, y_min, y_max
        concentration = {cb}
        [study]
        end = 0.2
        step = {step}
        [results]
        velocity = average: (vx - {um})^2 + (vy - {vm})^2
        pressure = average: (p - {pm})^2
        temperature = average: (T - {wm})^2
        substance = average: (c - {cm})^2
        "
    )
}

#[test]
fn flow_in_a_region_that_moves_converges() {
    // The steps in time become shorter together with the cells, and their errors fall with
    // the square of both.
    let orders = [
        ("velocity", 1.8),
        ("pressure", 1.3),
        ("temperature", 1.8),
        ("substance", 1.8),
    ];
    for (method, coarse) in [
        ("order = 2", 6),
        ("order = 1", 16),
        ("method = volumes", 16),
    ] {
        println!("{method}");
        check_orders(|n| moving_flow(method, n), coarse, &orders);
    }
}

/// Formulas for a field at a position with the coordinates `x` and `y`.
type Formula = fn(&str, &str) -> String;

fn warmth(x: &str, y: &str) -> String {
    format!("(1 + 0.3*sin(2*{x} + {y} - 2*t))")
}

/// A solid that stretches far, expands when it is warm, and is subject to other physics.
///
/// Displacements are functions of the initial position, everything else of the current one,
/// for which the temperature is `W`. `stress` is what other physics add to the stress of
/// the solid: `xx`, `xy` and `yy`. `source` is the heat that they need besides that for
/// storage and conduction. In formulas, `SPEEDX`, `SPEEDY` and `GROWTH` stand for the
/// velocity of the material and the rate of its volume.
struct StretchedSolid {
    stress: [Formula; 3],
    parameters: &'static str,
    material: &'static str,
    source: &'static str,
    /// Further entries for the solid.
    entries: &'static str,
    /// Each unknown with its name in the model.
    fields: &'static [(&'static str, Formula)],
    sections: &'static str,
}

impl StretchedSolid {
    fn model(&self, n: usize) -> String {
        let dx = |x: &str, y: &str| format!("0.2*sin(2*t)*sin({x} + 2*{y})");
        let dy = |x: &str, y: &str| format!("0.2*sin(3*t)*cos(2*{x} - {y})");
        let (x, y) = (
            format!("(x + {})", dx("x", "y")),
            format!("(y + {})", dy("x", "y")),
        );
        let (dx, dy) = (dx("x", "y"), dy("x", "y"));
        let start = warmth(&x, &y);
        let now = warmth("x", "y");
        let [sxx, sxy, syy] = self.stress.map(|stress| stress(&x, &y));
        let mut results = format!("temperature = average: (T - {start})^2\n");
        let mut sections = self.sections.to_owned();
        for (name, exact) in self.fields {
            let exact = exact(&x, &y);
            results += &format!("{name} = average: ({name} - {exact})^2\n");
            sections = sections.replace(&format!("EXACT_{name}"), &exact);
        }
        let step = 0.4 / n as f64;
        let Self {
            parameters,
            material,
            source,
            entries,
            ..
        } = self;
        let text = format!(
            "
            [parameters]
            dx = {dx}
            dy = {dy}
            a = 1 + derivative(dx, x)
            b = derivative(dx, y)
            c = derivative(dy, x)
            d = 1 + derivative(dy, y)
            J = a*d - b*c
            g = 1 + 0.1*({start} - 1)
            G = 1/2.6
            L = 0.3/(1.3*0.4)
            m = g^3*(L*log(J/g^3) - G)/J
            sxx0 = {sxx}
            sxy0 = {sxy}
            syy0 = {syy}
            pxx = g*G*a + m*d + sxx0*d - sxy0*b
            pxy = g*G*b - m*c - sxx0*c + sxy0*a
            pyx = g*G*c - m*b + sxy0*d - syy0*b
            pyy = g*G*d + m*a - sxy0*c + syy0*a
            W = {now}
            {parameters}
            [geometry]
            rectangle = 0, 0, 1, 1
            [mesh]
            divisions = {n}, {n}
            [material.matter]
            youngs_modulus = 1
            poisson_ratio = 0.3
            expansion = 0.1
            density = 2
            heat_capacity = 3
            {material}
            [solid]
            large_deformation
            {entries}
            reference_temperature = 1
            initial = dx, dy
            force = -derivative(pxx, x) - derivative(pxy, y), -derivative(pyx, x) - derivative(pyy, y)
            [solid.sides]
            boundaries = x_min, y_min, y_max
            displacement = dx, dy
            [solid.x_max]
            force = pxx*nx + pxy*ny, pyx*nx + pyy*ny
            [heat]
            initial = {start}
            source = 6*(derivative(W, t) + SPEEDX*derivative(W, x) + SPEEDY*derivative(W, y)) - derivative(k*derivative(W, x), x) - derivative(k*derivative(W, y), y) + {source}
            [heat.all]
            boundaries = x_min, x_max, y_min, y_max
            temperature = {start}
            {sections}
            [study]
            end = 0.4
            step = {step}
            [results]
            displacement = average: (ux - dx)^2 + (uy - dy)^2
            {results}
            "
        );
        // The movement of the material at a current position.
        let along = "((x - ux) + 2*(y - uy))";
        let across = "(2*(x - ux) - (y - uy))";
        let gradient = |x: &str, y: &str| {
            [
                format!("{x}*cos({along})"),
                format!("2*{x}*cos({along})"),
                format!("(-2)*{y}*sin({across})"),
                format!("{y}*sin({across})"),
            ]
        };
        let [xx, xy, yx, yy] = gradient("0.2*sin(2*t)", "0.2*sin(3*t)");
        let [rxx, rxy, ryx, ryy] = gradient("0.4*cos(2*t)", "0.6*cos(3*t)");
        // The rate of the determinant over the determinant.
        let growth = format!(
            "(({rxx})*(1 + {yy}) + (1 + {xx})*({ryy}) - ({rxy})*({yx}) - ({xy})*({ryx}))\
             /((1 + {xx})*(1 + {yy}) - ({xy})*({yx}))"
        );
        text.replace("SPEEDX", &format!("0.4*cos(2*t)*sin({along})"))
            .replace("SPEEDY", &format!("0.6*cos(3*t)*cos({across})"))
            .replace("GROWTH", &growth)
    }

    /// The errors are limited by the steps in time, which become shorter together with the
    /// cells.
    fn check(&self) {
        let own = [("displacement", 1.8), ("temperature", 1.8)];
        let others = self.fields.iter().map(|&(name, _)| (name, 1.8));
        let orders: Vec<_> = own.into_iter().chain(others).collect();
        check_orders(|n| self.model(n), 8, &orders);
    }
}

fn nothing(_: &str, _: &str) -> String {
    "0".to_owned()
}

#[test]
fn wet_solids_converge() {
    fn pressure(x: &str, y: &str) -> String {
        format!("0.5*cos(2*t)*sin({x} + 2*{y})")
    }
    fn pushing(x: &str, y: &str) -> String {
        format!("(-0.8)*{}", pressure(x, y))
    }
    // The water also carries heat.
    let solid = StretchedSolid {
        stress: [pushing, nothing, pushing],
        parameters: "
            P = 0.5*cos(2*t)*sin(x + 2*y)
            k = 1 + 0.2*P",
        material: "
            conductivity = 1 + 0.2*pp
            permeability = 0.1*T
            viscosity = 1
            biot_coefficient = 0.8
            fluid_density = 1
            fluid_heat_capacity = 2
            storage = 0.5",
        source: "(-0.2)*W*(derivative(P, x)*derivative(W, x) + derivative(P, y)*derivative(W, y))",
        entries: "",
        fields: &[("pp", pressure)],
        sections: "
            [porous]
            initial = EXACT_pp
            [porous.domain_1]
            source = 0.5*(derivative(P, t) + SPEEDX*derivative(P, x) + SPEEDY*derivative(P, y)) + 0.8*GROWTH - derivative(0.1*W*derivative(P, x), x) - derivative(0.1*W*derivative(P, y), y)
            [porous.all]
            boundaries = x_min, x_max, y_min, y_max
            pressure = EXACT_pp",
    };
    solid.check();
}

/// Currents that differences in temperature drive as well, and which carry heat.
#[test]
fn solids_with_currents_converge() {
    fn potential(x: &str, y: &str) -> String {
        format!("cos(2*t)*sin({x} + 2*{y})")
    }
    let solid = StretchedSolid {
        stress: [nothing; 3],
        parameters: "
            P = cos(2*t)*sin(x + 2*y)
            k = 1 + 0.2*W
            ex = -derivative(P, x)
            ey = -derivative(P, y)
            s = 0.5*(1 + 0.3*W)
            jx = s*(ex - 0.4*derivative(W, x))
            jy = s*(ey - 0.4*derivative(W, y))",
        material: "
            conductivity = 1 + 0.2*T
            electrical_conductivity = 0.5*(1 + 0.3*T)
            seebeck_coefficient = 0.4",
        source: "derivative(0.4*W*jx, x) + derivative(0.4*W*jy, y) - ex*jx - ey*jy",
        entries: "",
        fields: &[("V", potential)],
        sections: "
            [electric]
            kind = currents
            [electric.domain_1]
            current_density = derivative(jx, x) + derivative(jy, y)
            [electric.all]
            boundaries = x_min, x_max, y_min, y_max
            potential = EXACT_V",
    };
    solid.check();
}

/// An insulator that is pulled into an electric field. With a free side and much stronger
/// fields, there are other solutions besides this one.
#[test]
fn solids_in_electric_fields_converge() {
    fn potential(x: &str, y: &str) -> String {
        format!("0.2*cos(2*t)*sin({x} + 2*{y})")
    }
    fn permittivity(x: &str, y: &str) -> String {
        format!("(1 + 0.2*{})", warmth(x, y))
    }
    // The strength is (-c, -2*c).
    fn strength(x: &str, y: &str) -> String {
        format!("(0.2*cos(2*t)*cos({x} + 2*{y}))")
    }
    fn xx(x: &str, y: &str) -> String {
        format!("(-1.5)*{}*{}^2", permittivity(x, y), strength(x, y))
    }
    fn xy(x: &str, y: &str) -> String {
        format!("2*{}*{}^2", permittivity(x, y), strength(x, y))
    }
    fn yy(x: &str, y: &str) -> String {
        format!("1.5*{}*{}^2", permittivity(x, y), strength(x, y))
    }
    let solid = StretchedSolid {
        stress: [xx, xy, yy],
        parameters: "
            P = 0.2*cos(2*t)*sin(x + 2*y)
            k = 1",
        material: "
            conductivity = 1
            relative_permittivity = (1 + 0.2*T)/8.8541878188e-12",
        source: "0",
        entries: "field_forces",
        fields: &[("V", potential)],
        sections: "
            [electric]
            kind = static
            [electric.domain_1]
            charge_density = -derivative((1 + 0.2*W)*derivative(P, x), x) - derivative((1 + 0.2*W)*derivative(P, y), y)
            [electric.all]
            boundaries = x_min, x_max, y_min, y_max
            potential = EXACT_V",
    };
    solid.check();
}

/// A conductor that moves through a changing magnetic field, which induces currents that
/// heat it and pulls at it.
#[test]
fn solids_in_magnetic_fields_converge() {
    fn potential(x: &str, y: &str) -> String {
        format!("0.5*cos(2*t)*sin({x} + 2*{y})")
    }
    // The flux density is (2*c, -c), and one over the permeability is that of the material.
    fn density(x: &str, y: &str) -> String {
        format!("(0.5*cos(2*t)*cos({x} + 2*{y}))")
    }
    fn permeability(x: &str, y: &str) -> String {
        format!("(1 + 0.2*{})", warmth(x, y))
    }
    fn xx(x: &str, y: &str) -> String {
        format!("1.5*{}^2/{}", density(x, y), permeability(x, y))
    }
    fn xy(x: &str, y: &str) -> String {
        format!("(-2)*{}^2/{}", density(x, y), permeability(x, y))
    }
    fn yy(x: &str, y: &str) -> String {
        format!("(-1.5)*{}^2/{}", density(x, y), permeability(x, y))
    }
    let solid = StretchedSolid {
        stress: [xx, xy, yy],
        parameters: "
            P = 0.5*cos(2*t)*sin(x + 2*y)
            k = 1",
        material: "
            conductivity = 1
            electrical_conductivity = 0.5*(1 + 0.3*T)
            relative_permeability = (1 + 0.2*T)/(4e-7*pi)",
        source: "(-0.5)*(1 + 0.3*W)*(derivative(P, t) + SPEEDX*derivative(P, x) + SPEEDY*derivative(P, y))^2",
        entries: "field_forces",
        fields: &[("A", potential)],
        sections: "
            [magnetic]
            initial = EXACT_A
            [magnetic.domain_1]
            current_density = 0.5*(1 + 0.3*W)*(derivative(P, t) + SPEEDX*derivative(P, x) + SPEEDY*derivative(P, y)) - derivative(derivative(P, x)/(1 + 0.2*W), x) - derivative(derivative(P, y)/(1 + 0.2*W), y)
            [magnetic.all]
            boundaries = x_min, x_max, y_min, y_max
            current_density = (derivative(P, x)*nx + derivative(P, y)*ny)/(1 + 0.2*W)",
    };
    solid.check();
}

/// A gas with a substance in a region that moves. The first entry is the strength of a
/// vortex that drifts with the wind.
fn windy(strength: f64, order: &str, n: usize) -> String {
    let state = |x: &str, y: &str| {
        let (x, y) = (
            format!("({x} - 0.4 - 0.5*t)"),
            format!("({y} - 0.5 - 0.2*t)"),
        );
        let radius = format!("(4*({x}^2 + {y}^2))");
        let spin = format!("{strength}*exp((1 - {radius})/2)");
        let warmth = format!("(1 - 0.4/(2*1.4)*({spin})^2)");
        [
            format!("{warmth}^2.5"),
            format!("(0.5 - 2*{y}*{spin})"),
            format!("(0.2 + 2*{x}*{spin})"),
            format!("{warmth}^3.5"),
            format!("{warmth}^2.5*(1 + 0.3*exp(-{radius}))"),
        ]
    };
    let [density, vx, vy, pressure, amount] = state("x", "y");
    let [
        density_moved,
        vx_moved,
        vy_moved,
        pressure_moved,
        amount_moved,
    ] = state("(x + mesh_x)", "(y + mesh_y)");
    let step = 0.4 / n as f64;
    format!(
        "
        [geometry]
        rectangle = 0, 0, 1, 1
        [mesh]
        divisions = {n}, {n}
        [material.air]
        [moving_mesh]
        [moving_mesh.all]
        boundaries = x_min, x_max, y_min, y_max
        displacement = 0.1*sin(4*t)*sin(3*y + x), 0.1*sin(5*t)*cos(2*x - y)
        [gas]
        {order}
        heat_capacity_ratio = 1.4
        gas_constant = 1
        initial = {density}, {vx}, {vy}, {pressure}
        [gas.all]
        boundaries = x_min, x_max, y_min, y_max
        state = {density}, {vx}, {vy}, {pressure}
        [species]
        names = c
        initial = {amount}
        [species.all]
        boundaries = x_min, x_max, y_min, y_max
        concentration = {amount}
        [study]
        end = 0.4
        step = {step}
        [results]
        density = average: (rho - {density_moved})^2
        velocity = average: (vx - {vx_moved})^2 + (vy - {vy_moved})^2
        pressure = average: (p - {pressure_moved})^2
        substance = average: (c - {amount_moved})^2
        "
    )
}

#[test]
fn a_moving_mesh_does_not_disturb_wind() {
    for order in ["order = 0", "order = 1", "method = volumes"] {
        for (name, error) in solve(&windy(0.0, order, 6)) {
            println!("{name}: {error:.1e}");
            // The substance is not uniform.
            assert!(
                name == "substance" || error.sqrt() < 1e-8,
                "{name}: {error}"
            );
        }
    }
}

#[test]
fn a_vortex_drifts_through_a_moving_mesh() {
    let orders = ["density", "velocity", "pressure", "substance"].map(|name| (name, 1.8));
    check_orders(|n| windy(0.5, "order = 1", n), 8, &orders);
    check_orders(|n| windy(0.5, "method = volumes", n), 12, &orders);
}

/// The inside of a shock, where friction and conduction balance the compression, drifts
/// through a moving mesh. For a Prandtl number of 3/4, Becker found the solution.
#[test]
fn a_shock_with_friction_drifts_through_a_moving_mesh() {
    let model = |n: usize| {
        // The velocity halves from 2 to 1 as seen from the shock, which moves with 0.3.
        let state = |x: &str| {
            let growth = format!("exp(3*2.4/(8*1.4*0.01)*({x} - 0.5 - 0.3*t))");
            let speed = format!("((4 + {growth} - sqrt((4 + {growth})*{growth}))/2)");
            let warmth = format!("(0.4/1.4*(6 - {speed}^2/2))");
            [
                format!("1/{speed}"),
                format!("({speed} + 0.3)"),
                format!("{warmth}/{speed}"),
                warmth,
            ]
        };
        let [density, speed, pressure, _] = state("x");
        let [density_moved, speed_moved, _, warmth_moved] = state("(x + mesh_x)");
        let (rows, step) = (n / 30, 0.4 / n as f64);
        format!(
            "
            [geometry]
            rectangle = 0, 0, 1, 0.05
            [mesh]
            divisions = {n}, {rows}
            [material.air]
            viscosity = 0.01
            conductivity = 0.01*3.5/0.75
            [moving_mesh]
            [moving_mesh.all]
            boundaries = x_min, x_max, y_min, y_max
            displacement = 0.02*sin(20*t)*sin(6*x + 20*y), 0.01*sin(15*t)*sin(pi*y/0.05)*cos(20*x)
            [gas]
            order = 1
            heat_capacity_ratio = 1.4
            gas_constant = 1
            initial = {density}, {speed}, 0, {pressure}
            [gas.ends]
            boundaries = x_min, x_max
            state = {density}, {speed}, 0, {pressure}
            [study]
            end = 0.05
            step = {step}
            [results]
            density = average: (rho - {density_moved})^2
            velocity = average: (vx - {speed_moved})^2 + vy^2
            temperature = average: (T - {warmth_moved})^2
            "
        )
    };
    let orders = ["density", "velocity", "temperature"].map(|name| (name, 1.8));
    check_orders(model, 60, &orders);
}

/// Two fluids with a tension that depends on the temperature, on a mesh that slides along
/// the edges of the region.
fn two_fluids(method: &str, n: usize) -> String {
    let (x, y) = ("(x + mesh_x)", "(y + mesh_y)");
    let u = |x: &str, y: &str| format!("(1 + 0.5*sin(3*t))*0.5*sin(pi*{x})*cos(pi*{y})");
    let v = |x: &str, y: &str| format!("(-0.5)*(1 + 0.5*sin(3*t))*cos(pi*{x})*sin(pi*{y})");
    let p = |x: &str, y: &str| format!("0.2*cos(2*t)*cos(pi*{x})*cos(pi*{y})");
    let c = |x: &str, y: &str| {
        format!("(0.5 + 0.2*cos(2*t)*cos(pi*{x})*cos(pi*{y}) + 0.1*sin(3*t)*cos(2*pi*{y}))")
    };
    // Nothing passes the edges, so no field has a slope there.
    let w = |x: &str, y: &str| format!("(1 + 0.3*cos(3*t)*cos(pi*{x})*cos(2*pi*{y}))");
    let step = 0.2 / n as f64;
    let [ue, ve, pe, ce] = [u("x", "y"), v("x", "y"), p("x", "y"), c("x", "y")];
    let [um, vm, cm, wm] = [u(x, y), v(x, y), c(x, y), w(x, y)];
    let wall = w("(x + mx)", "(y + my)");
    let now = w("x", "y");
    format!(
        "
        [parameters]
        mx = 0.1*sin(5*t)*sin(pi*x)*cos(3*y)
        my = 0.1*sin(4*t)*sin(pi*y)*cos(2*x)
        u = {ue}
        v = {ve}
        P = {pe}
        C = {ce}
        W = {now}
        th = 0.8
        h = log(3)
        tension = 0.1*(1 + 0.3*W)
        slope = 12*h/th*2*C*(1 - C)*(1 - 2*C)
        cx = derivative(C, x)
        cy = derivative(C, y)
        stiff = 1.5/h*th*tension
        potential = tension*slope - derivative(stiff*cx, x) - derivative(stiff*cy, y)
        mobility = 0.5*th^2/(10*tension)
        change = derivative(C, t) + u*cx + v*cy - derivative(mobility*derivative(potential, x), x) - derivative(mobility*derivative(potential, y), y)
        energy = 0.75/h*th*(cx^2 + cy^2) + 12*h/th*C^2*(1 - C)^2
        pullx = potential*cx + energy*derivative(tension, x)
        pully = potential*cy + energy*derivative(tension, y)
        mu = 0.1*(1 + C)
        xx = 2*mu*derivative(u, x)
        xy = mu*(derivative(u, y) + derivative(v, x))
        yy = 2*mu*derivative(v, y)
        fx = (1 + 2*C)*(derivative(u, t) + u*derivative(u, x) + v*derivative(u, y)) + derivative(P, x) - derivative(xx, x) - derivative(xy, y) - pullx
        fy = (1 + 2*C)*(derivative(v, t) + u*derivative(v, x) + v*derivative(v, y)) + derivative(P, y) - derivative(xy, x) - derivative(yy, y) - pully
        warmth = (1 + 2*C)*(derivative(W, t) + u*derivative(W, x) + v*derivative(W, y)) - derivative(0.1*derivative(W, x), x) - derivative(0.1*derivative(W, y), y)
        [geometry]
        rectangle = 0, 0, 1, 1
        [mesh]
        divisions = {n}, {n}
        [material.fluids]
        density = 1 + 2*phase
        viscosity = 0.1*(1 + phase)
        heat_capacity = 1
        conductivity = 0.1
        [moving_mesh]
        [moving_mesh.all]
        boundaries = x_min, x_max, y_min, y_max
        displacement = mx, my
        [flow]
        {method}
        initial = u, v
        force = fx, fy
        zero_pressure_at = 0.5, 0
        [flow.x]
        boundaries = x_min, x_max
        velocity = 0, {vb}
        [flow.y]
        boundaries = y_min, y_max
        velocity = {ub}, 0
        [heat]
        initial = W
        source = warmth
        [heat.all]
        boundaries = x_min, x_max, y_min, y_max
        temperature = {wall}
        [phases]
        initial = C
        thickness = 0.8
        speed = 0.5
        surface_tension = 0.1*(1 + 0.3*T)
        source = change
        [study]
        end = 0.1
        step = {step}
        [results]
        velocity = average: (vx - {um})^2 + (vy - {vm})^2
        phase = average: (phase - {cm})^2
        temperature = average: (T - {wm})^2
        ",
        ub = u("(x + mx)", "(y + my)"),
        vb = v("(x + mx)", "(y + my)"),
    )
}

#[test]
fn two_fluids_with_varying_tension_converge() {
    let orders = ["velocity", "phase", "temperature"].map(|name| (name, 1.8));
    for (method, coarse) in [
        ("order = 2", 6),
        ("order = 1", 12),
        ("method = volumes", 12),
    ] {
        println!("{method}");
        check_orders(|n| two_fluids(method, n), coarse, &orders);
    }
}
