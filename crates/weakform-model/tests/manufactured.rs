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
        end = 0.4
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
        ("order = 2", 8),
        ("order = 1", 32),
        ("method = volumes", 32),
    ] {
        println!("{method}");
        check_orders(|n| moving_flow(method, n), coarse, &orders);
    }
}

/// A solid that stretches far, expands when it is warm, and has water in its pores.
///
/// Displacements are functions of the initial position, temperature and pressure of the
/// current one.
fn soaked_solid(n: usize) -> String {
    let ux = |x: &str, y: &str| format!("0.2*sin(2*t)*sin({x} + 2*{y})");
    let uy = |x: &str, y: &str| format!("0.2*sin(3*t)*cos(2*{x} - {y})");
    let w = |x: &str, y: &str| format!("(1 + 0.3*sin(2*{x} + {y} - 2*t))");
    let p = |x: &str, y: &str| format!("0.5*cos(2*t)*sin({x} + 2*{y})");
    let [dx, dy] = [ux("x", "y"), uy("x", "y")];
    let (x, y) = (format!("(x + {dx})"), format!("(y + {dy})"));
    let [ws, ps] = [w(&x, &y), p(&x, &y)];
    let [wc, pc] = [w("x", "y"), p("x", "y")];
    // The movement of the material at a current position.
    let a = "((x - ux) + 2*(y - uy))";
    let b = "(2*(x - ux) - (y - uy))";
    let step = 0.4 / n as f64;
    format!(
        "
        [parameters]
        dx = {dx}
        dy = {dy}
        a = 1 + derivative(dx, x)
        b = derivative(dx, y)
        c = derivative(dy, x)
        d = 1 + derivative(dy, y)
        J = a*d - b*c
        g = 1 + 0.1*({ws} - 1)
        G = 1/2.6
        L = 0.3/(1.3*0.4)
        m = g^3*(L*log(J/g^3) - G)/J - 0.8*{ps}
        pxx = g*G*a + m*d
        pxy = g*G*b - m*c
        pyx = g*G*c - m*b
        pyy = g*G*d + m*a
        W = {wc}
        P = {pc}
        [geometry]
        rectangle = 0, 0, 1, 1
        [mesh]
        divisions = {n}, {n}
        [material.ground]
        youngs_modulus = 1
        poisson_ratio = 0.3
        expansion = 0.1
        density = 2
        heat_capacity = 3
        conductivity = 1 + 0.2*pp
        permeability = 0.1*T
        viscosity = 1
        biot_coefficient = 0.8
        fluid_density = 1
        fluid_heat_capacity = 2
        storage = 0.5
        [solid]
        large_deformation
        reference_temperature = 1
        initial = dx, dy
        force = -derivative(pxx, x) - derivative(pxy, y), -derivative(pyx, x) - derivative(pyy, y)
        [solid.sides]
        boundaries = x_min, y_min, y_max
        displacement = dx, dy
        [solid.x_max]
        force = pxx*nx + pxy*ny, pyx*nx + pyy*ny
        [heat]
        initial = {ws}
        source = 6*(derivative(W, t) + SPEEDX*derivative(W, x) + SPEEDY*derivative(W, y)) - 0.2*W*(derivative(P, x)*derivative(W, x) + derivative(P, y)*derivative(W, y)) - derivative((1 + 0.2*P)*derivative(W, x), x) - derivative((1 + 0.2*P)*derivative(W, y), y)
        [heat.all]
        boundaries = x_min, x_max, y_min, y_max
        temperature = {ws}
        [porous]
        initial = {ps}
        [porous.domain_1]
        source = 0.5*(derivative(P, t) + SPEEDX*derivative(P, x) + SPEEDY*derivative(P, y)) + 0.8*GROWTH - derivative(0.1*W*derivative(P, x), x) - derivative(0.1*W*derivative(P, y), y)
        [porous.all]
        boundaries = x_min, x_max, y_min, y_max
        pressure = {ps}
        [study]
        end = 0.4
        step = {step}
        [results]
        displacement = average: (ux - dx)^2 + (uy - dy)^2
        temperature = average: (T - {ws})^2
        pressure = average: (pp - {ps})^2
        "
    )
    .replace("SPEEDX", &format!("0.4*cos(2*t)*sin({a})"))
    .replace("SPEEDY", &format!("0.6*cos(3*t)*cos({b})"))
    .replace(
        "GROWTH",
        // The rate of the determinant over the determinant.
        &{
            let (sa, sb) = ("0.2*sin(2*t)", "0.2*sin(3*t)");
            let (ra, rb) = ("0.4*cos(2*t)", "0.6*cos(3*t)");
            let xx = |s: &str| format!("{s}*cos({a})");
            let xy = |s: &str| format!("2*{s}*cos({a})");
            let yx = |s: &str| format!("(-2)*{s}*sin({b})");
            let yy = |s: &str| format!("{s}*sin({b})");
            format!(
                "(({})*(1 + {}) + (1 + {})*({}) - ({})*({}) - ({})*({}))/((1 + {})*(1 + {}) - ({})*({}))",
                xx(ra), yy(sb), xx(sa), yy(rb), xy(ra), yx(sb), xy(sa), yx(rb),
                xx(sa), yy(sb), xy(sa), yx(sb)
            )
        },
    )
}

#[test]
fn soaked_warm_solids_converge() {
    // Limited by the steps in time, which become shorter together with the cells.
    let orders = [
        ("displacement", 1.8),
        ("temperature", 1.8),
        ("pressure", 1.8),
    ];
    check_orders(soaked_solid, 8, &orders);
}
