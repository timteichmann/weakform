//! An airplane and the air around it, as an example of smooth shapes that meet.

use std::f64::consts::PI;
use std::sync::Arc;

use weakform_geometry::vector::{Point, add, cross, distance, dot, scale, sub};
use weakform_geometry::{
    Body, Curve, Edge, EdgeUse, Face, Frame, Patch, Shape, Solid, SplineCurve, SplineSurface,
    Surface,
};
use weakform_mesh::{Mesh, MeshOptions, mesh_solid};
use weakform_solids::{block, difference, intersection, union};

/// Knots of a spline that starts at its first and ends at its last point.
fn knots(count: usize, degree: usize) -> Vec<f64> {
    let pieces = count - degree;
    let inner = (1..pieces).map(|i| i as f64 / pieces as f64);
    let mut knots = vec![0.0; degree + 1];
    knots.extend(inner);
    knots.extend(vec![1.0; degree + 1]);
    knots
}

/// Control points of a wing profile, from its sharp rear end around the front.
fn profile(thickness: f64) -> Vec<[f64; 2]> {
    const COUNT: usize = 14;
    let height = |x: f64| {
        let polynomial = -0.126 * x - 0.3516 * x * x + 0.2843 * x.powi(3) - 0.1036 * x.powi(4);
        5.0 * thickness * (0.2969 * x.sqrt() + polynomial)
    };
    let upper = (0..COUNT).map(|i| {
        let x = 0.5 * (1.0 + (PI * i as f64 / COUNT as f64).cos());
        [x, height(x)]
    });
    let upper: Vec<[f64; 2]> = upper.collect();
    let lower = upper.iter().rev().map(|[x, y]| [*x, -y]);
    let front = std::iter::once([0.0, 0.0]);
    upper.iter().copied().chain(front).chain(lower).collect()
}

/// A wing between the first and the last of some sections, each given by its foremost
/// point and its length.
fn wing(name: &str, sections: &[(Point, f64)], up: Point, thickness: f64) -> Solid {
    let profile = profile(thickness);
    let along: Point = [1.0, 0.0, 0.0];
    let place = |[x, y]: [f64; 2], (front, length): (Point, f64)| {
        let offset = add(scale(along, x * length), scale(up, y * length));
        add(front, offset)
    };
    let points: Vec<Point> = profile
        .iter()
        .flat_map(|&p| sections.iter().map(move |&section| place(p, section)))
        .collect();
    let counts = [profile.len(), sections.len()];
    let degrees = [3, 1];
    let both = [0, 1].map(|i| knots(counts[i], degrees[i]));
    let skin = SplineSurface::new(degrees, &points, counts, both, None).unwrap();
    let ends = [sections[0], sections[sections.len() - 1]];
    let axis = cross(along, up);
    let axis = scale(axis, dot(sub(ends[1].0, ends[0].0), axis).signum());
    let edges = [0, 1].map(|end| {
        let points: Vec<Point> = profile.iter().map(|&p| place(p, ends[end])).collect();
        let curve = SplineCurve::new(3, &points, knots(points.len(), 3), None).unwrap();
        Edge {
            curve: Curve::Spline {
                curve: Arc::new(curve),
                start: 0.0,
                end: 1.0,
            },
            vertices: [end; 2],
            mesh_size: None,
        }
    });
    let around = |end: usize| {
        vec![EdgeUse {
            edge: end,
            reversed: false,
        }]
    };
    let cap = |end: usize| Face {
        name: format!("{name}_{}", ["root", "tip"][end]),
        surface: Surface::Plane(
            Frame::new(ends[end].0, scale(axis, [-1.0, 1.0][end]), None).unwrap(),
        ),
        loops: vec![around(end)],
        mesh_size: None,
    };
    let skin = Face {
        name: format!("{name}_skin"),
        surface: Surface::Patch(Arc::new(Patch::new(Shape::Spline(skin), 0.0).unwrap())),
        loops: vec![around(0), around(1)],
        mesh_size: None,
    };
    Solid {
        vertices: ends.map(|end| place(profile[0], end)).to_vec(),
        edges: edges.to_vec(),
        faces: vec![cap(0), cap(1), skin],
        bodies: vec![Body {
            name: name.to_owned(),
            faces: vec![0, 1, 2],
        }],
    }
}

/// A round body along the x axis without any edges.
fn fuselage(length: f64, radius: f64) -> Solid {
    let outline = [
        [0.0, 0.0],
        [0.0, 0.6],
        [0.06, 1.0],
        [0.2, 1.03],
        [0.45, 1.0],
        [0.65, 1.0],
        [0.85, 0.55],
        [0.97, 0.35],
        [1.0, 0.15],
        [1.0, 0.0],
    ];
    let points = outline.map(|[x, r]| [x * length, 0.0, r * radius]);
    let curve = SplineCurve::new(3, &points, knots(points.len(), 3), None).unwrap();
    let shape = Shape::Revolution {
        curve: Curve::Spline {
            curve: Arc::new(curve),
            start: 0.0,
            end: 1.0,
        },
        frame: Frame::new([0.0; 3], [1.0, 0.0, 0.0], None).unwrap(),
    };
    Solid {
        faces: vec![Face {
            name: "fuselage".to_owned(),
            surface: Surface::Patch(Arc::new(Patch::new(shape, 0.0).unwrap())),
            loops: Vec::new(),
            mesh_size: None,
        }],
        bodies: vec![Body {
            name: "fuselage".to_owned(),
            faces: vec![0],
        }],
        ..Solid::default()
    }
}

fn volume(mesh: &Mesh) -> f64 {
    (0..mesh.cell_count())
        .map(|cell| mesh.cell_measure(cell))
        .sum()
}

/// Total length of the edges of the boundary that run along a line.
fn length_along(mesh: &Mesh, [start, end]: [Point; 2]) -> f64 {
    let length = distance(start, end);
    let is_on = |vertex: usize| {
        let point = mesh.vertices()[vertex];
        distance(start, point) + distance(point, end) < length * (1.0 + 1e-9)
    };
    let edges = mesh
        .edges()
        .iter()
        .filter(|edge| edge.iter().all(|&v| is_on(v)));
    edges
        .map(|&[a, b]| distance(mesh.vertices()[a], mesh.vertices()[b]))
        .sum()
}

#[test]
fn airplane_in_air() {
    let up = [0.0, 0.0, 1.0];
    let [left, right] = [("left", 1.0), ("right", -1.0)].map(|(name, side)| {
        let sections = [([3.4, 0.0, -0.2], 2.4), ([5.6, side * 5.0, 0.25], 0.7)];
        wing(name, &sections, up, 0.12)
    });
    let [tail_left, tail_right] = [("tail_left", 1.0), ("tail_right", -1.0)].map(|(name, side)| {
        let sections = [([8.3, 0.0, 0.15], 1.2), ([9.2, side * 1.8, 0.25], 0.6)];
        wing(name, &sections, up, 0.1)
    });
    let sections = [([8.0, 0.0, 0.1], 1.5), ([9.3, 0.0, 1.9], 0.7)];
    let fin = wing("fin", &sections, [0.0, 1.0, 0.0], 0.1);
    let body = fuselage(10.0, 0.6);
    let parts = [&body, &left, &right, &tail_left, &tail_right, &fin];
    let airplane = union("airplane", &parts).unwrap();
    let box_ = block("air", [-10.0, -12.0, -8.0], [24.0, 12.0, 8.0]).unwrap();
    let air = difference("air", &[&box_, &airplane]).unwrap();

    let [inside, outside] = std::thread::scope(|scope| {
        [(&airplane, 0.8), (&air, 3.0)]
            .map(|(solid, size)| {
                scope.spawn(move || mesh_solid(solid, &MeshOptions::with_size(size)).unwrap())
            })
            .map(|thread| thread.join().unwrap())
    });
    let total = 34.0 * 24.0 * 16.0;
    let sum = volume(&inside) + volume(&outside);
    assert!((sum - total).abs() < 1e-3 * volume(&inside), "{sum}");
    for mesh in [&inside, &outside] {
        for name in [
            "fuselage",
            "left_skin",
            "right_tip",
            "tail_left_skin",
            "fin_tip",
        ] {
            let boundary = mesh.boundary(name).expect(name);
            assert!(mesh.boundary_measure(boundary) > 0.0);
        }
        // The mesh follows the sharp rear edge from the fuselage to the tip.
        for side in [1.0, -1.0] {
            let line = [[5.8, 0.0, -0.2], [6.3, side * 5.0, 0.25]];
            let length = length_along(mesh, line);
            let whole = distance(line[0], line[1]);
            assert!(length > 0.86 * whole && length < 0.92 * whole, "{length}");
        }
    }
}

/// The faces of the parts reach both ends of the body, where its surface shrinks to a point.
/// Those of a quarter meet on the axis between them.
#[test]
fn parts_of_a_round_body() {
    let body = fuselage(10.0, 0.6);
    let Surface::Patch(patch) = &body.faces[0].surface else {
        panic!("the body has a surface of revolution");
    };
    // Slices between points along the outline.
    let [_, [low, high]] = patch.limits();
    let outline = (0..=2000).map(|i| {
        let point = patch
            .at([0.0, low + (high - low) * f64::from(i) / 2000.0])
            .point;
        [point[0], point[1].hypot(point[2])]
    });
    let outline: Vec<[f64; 2]> = outline.collect();
    let slices = outline.windows(2).map(|pair| {
        let [[a, r], [b, s]] = [pair[0], pair[1]];
        PI / 3.0 * (b - a) * (r * r + r * s + s * s)
    });
    let whole: f64 = slices.sum();
    // One or two planes along the axis, which also turn with the body.
    let place = Frame::rotation([1.0, 2.0, -0.7], 0.9).unwrap();
    let place = Frame {
        origin: [3.0, -2.0, 5.0],
        ..place
    };
    let half = block("half", [-1.0, 0.0, -1.0], [11.0, 1.0, 1.0]).unwrap();
    let quarter = block("quarter", [-1.0, 0.0, 0.0], [11.0, 1.0, 1.0]).unwrap();
    let turned = half.placed(&Frame::rotation([1.0, 0.0, 0.0], PI / 2.0).unwrap());
    let placed = [&body, &half, &turned].map(|solid| solid.placed(&place));
    let cases = [
        (vec![&body, &half], 0.5),
        (vec![&body, &quarter], 0.25),
        (placed.iter().collect(), 0.25),
    ];
    for (solids, share) in cases {
        let part = intersection("part", &solids).unwrap();
        let mesh = mesh_solid(&part, &MeshOptions::with_size(0.6)).unwrap();
        let volume = volume(&mesh);
        assert!((volume / whole - share).abs() < 1e-4, "{volume}");
    }
}
