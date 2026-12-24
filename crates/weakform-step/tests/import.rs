use weakform_geometry::vector::distance;
use weakform_geometry::{Solid, Surface};
use weakform_step::{StepError, read_step};

const PLATE: &str = include_str!("data/plate_with_hole.step");
const PIPE: &str = include_str!("data/pipe.step");
const BRACKET: &str = include_str!("data/bracket.step");
/// A shaft with a cone, a torus and a sphere.
const SHAFT: &str = include_str!("data/shaft.step");
/// A drilled hole whose cone is given in degrees and has a loop at its tip.
const DRILLED: &str = include_str!("data/drilled.step");
/// Parts with splines, some of them rational, and swept curves.
const SPLINES: [&str; 4] = [
    include_str!("data/spline_shaft.step"),
    include_str!("data/wave.step"),
    include_str!("data/vase.step"),
    include_str!("data/cam.step"),
];
const ELBOW: &str = include_str!("data/elbow_seam.step");

fn read(text: &str) -> Solid {
    read_step(text.as_bytes()).unwrap()
}

#[test]
fn topology_and_units_are_read() {
    let plate = read(PLATE);
    assert_eq!((plate.faces.len(), plate.edges.len()), (7, 15));
    assert!(plate.vertices.contains(&[0.1, 0.06, 0.01]));
    assert_eq!(plate.faces[1].name, "right");
    let pipe = read(PIPE);
    assert_eq!((pipe.faces.len(), pipe.edges.len()), (4, 4));
    let bracket = read(BRACKET);
    assert_eq!(bracket.faces.len(), 12);
    let radius = bracket.faces.iter().find_map(|face| match face.surface {
        Surface::Cylinder { radius, .. } => Some(radius),
        _ => None,
    });
    assert!((radius.unwrap() - 0.25 * 0.0254).abs() < 1e-15);
}

#[test]
fn curved_surfaces_are_read() {
    let kinds: Vec<&str> = read(SHAFT).faces.iter().map(|f| f.surface.kind()).collect();
    let expected = [
        "plane", "cone", "cylinder", "plane", "torus", "cylinder", "sphere",
    ];
    assert_eq!(kinds, expected);
    let drilled = read(DRILLED);
    let Surface::Cone(cone) = drilled.faces[4].surface else {
        panic!("the tip is a cone");
    };
    assert!((cone.half_angle.tan() - 5.0 / 3.0).abs() < 1e-9);
    assert!(distance(cone.tip(), [0.0, 0.0, 0.007]) < 1e-12);
    assert_eq!(drilled.faces[4].loops.len(), 1);
}

#[test]
fn edges_lie_on_their_faces() {
    let parts = [PLATE, PIPE, BRACKET, SHAFT, DRILLED, ELBOW];
    for solid in parts.into_iter().chain(SPLINES).map(read) {
        for face in &solid.faces {
            for edge in face.loops.iter().flatten() {
                for t in [0.0, 0.3, 0.8, 1.0] {
                    let point = solid.edges[edge.edge].curve.point(t);
                    let projected = face.surface.project(point);
                    assert!(distance(point, projected) < 1e-12);
                }
            }
        }
    }
}

#[test]
fn damaged_and_unsupported_files_are_reported() {
    let other = PIPE.replace("CYLINDRICAL_SURFACE", "OFFSET_SURFACE");
    assert!(matches!(
        read_step(other.as_bytes()),
        Err(StepError::Unsupported(_))
    ));
    let no_unit = PLATE.replace("LENGTH_UNIT", "MASS_UNIT");
    assert!(matches!(
        read_step(no_unit.as_bytes()),
        Err(StepError::Invalid(_))
    ));
    // Whatever is cut off or removed, reading must fail without a panic.
    for length in (0..PLATE.len() - 20).step_by(97) {
        assert!(read_step(&PLATE.as_bytes()[..length]).is_err());
    }
    for part in [PLATE, SPLINES[1], SPLINES[3]] {
        let lines: Vec<&str> = part.lines().collect();
        for removed in 0..lines.len() {
            let text: Vec<&str> = [&lines[..removed], &lines[removed + 1..]].concat();
            let _ = read_step(text.join("\n").as_bytes());
        }
    }
    // Wrong degrees and knots.
    for (old, new) in [
        ("KNOTS('',3,3,", "KNOTS('',4,3,"),
        ("KNOTS('',3,3,", "KNOTS('',0,3,"),
        ("KNOTS('',3,(", "KNOTS('',2,("),
        ("(4,1,1,1,4)", "(4,1,1,4)"),
        ("(4,1,1,1,4)", "(4,-1,3,1,4)"),
        ("(0.0,0.25,", "(0.3,0.25,"),
    ] {
        assert!(SPLINES[1].contains(old), "{old}");
        let text = SPLINES[1].replace(old, new);
        let result = read_step(text.as_bytes());
        assert!(matches!(result, Err(StepError::Invalid(_))), "{new}");
    }
}

#[test]
fn solids_of_assemblies_are_named_and_placed() {
    let stack = read(include_str!("data/stack.step"));
    let names: Vec<&str> = stack.bodies.iter().map(|body| &body.name[..]).collect();
    assert_eq!(names, ["plate", "block", "step", "pin", "disc"]);
    // Two solids have a face with the same name.
    let face = |name: &str| stack.faces.iter().position(|face| face.name == name);
    assert!(
        stack.bodies[0]
            .faces
            .contains(&face("plate_right").unwrap())
    );
    assert!(
        stack.bodies[1]
            .faces
            .contains(&face("block_right").unwrap())
    );
    assert!(face("left").is_some() && face("right").is_none());

    let pegs = read(include_str!("data/pegs.step"));
    let names: Vec<&str> = pegs.bodies.iter().map(|body| &body.name[..]).collect();
    assert_eq!(names, ["base_plate", "peg_1", "peg_2"]);
    let heights = |body: usize| {
        let faces = pegs.bodies[body]
            .faces
            .iter()
            .map(|&face| &pegs.faces[face]);
        let edges = faces.flat_map(|face| face.loops.iter().flatten());
        let values = edges.map(|edge| pegs.edges[edge.edge].curve.point(0.0)[2]);
        let low = values.clone().fold(f64::INFINITY, f64::min);
        [low, values.fold(f64::NEG_INFINITY, f64::max)]
    };
    for (body, expected) in [[0.0, 0.01], [0.0, 0.02], [-0.01, 0.01]].iter().enumerate() {
        let found = heights(body);
        for i in 0..2 {
            assert!((found[i] - expected[i]).abs() < 1e-12, "{body}: {found:?}");
        }
    }
    // Damaged assemblies must not cause a panic either.
    let text = include_str!("data/pegs.step");
    let lines: Vec<&str> = text.lines().collect();
    for removed in 0..lines.len() {
        let text: Vec<&str> = [&lines[..removed], &lines[removed + 1..]].concat();
        let _ = read_step(text.join("\n").as_bytes());
    }
}

#[test]
fn surfaces_without_a_solid_form_one() {
    let (before, solid) = PLATE.split_once("MANIFOLD_SOLID_BREP('").unwrap();
    let (name, rest) = solid.split_once("',").unwrap();
    let (shell, after) = rest.split_once(");").unwrap();
    let text = format!("{before}SHELL_BASED_SURFACE_MODEL('{name}',({shell}));{after}");
    let text = text.replace("CLOSED_SHELL", "OPEN_SHELL");
    let [open, closed] = [&text, PLATE].map(|text| read_step(text.as_bytes()).unwrap());
    assert_eq!(open.faces.len(), closed.faces.len());
    assert_eq!(open.edges.len(), closed.edges.len());
}
