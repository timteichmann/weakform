use weakform_geometry::vector::distance;
use weakform_geometry::{Solid, Surface};
use weakform_step::{StepError, read_step};

const PLATE: &str = include_str!("data/plate_with_hole.step");
const PIPE: &str = include_str!("data/pipe.step");
const BRACKET: &str = include_str!("data/bracket.step");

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
fn edges_lie_on_their_faces() {
    for solid in [PLATE, PIPE, BRACKET].map(read) {
        for face in &solid.faces {
            for edge in face.loops.iter().flatten() {
                for t in [0.0, 0.3, 0.8, 1.0] {
                    let point = solid.edges[edge.edge].curve.point(t);
                    let projected = face.surface.point(face.surface.chart(point));
                    assert!(distance(point, projected) < 1e-12);
                }
            }
        }
    }
}

#[test]
fn damaged_and_unsupported_files_are_reported() {
    let torus = PIPE.replace("CYLINDRICAL_SURFACE", "TOROIDAL_SURFACE");
    assert!(matches!(
        read_step(torus.as_bytes()),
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
    let lines: Vec<&str> = PLATE.lines().collect();
    for removed in 0..lines.len() {
        let text: Vec<&str> = [&lines[..removed], &lines[removed + 1..]].concat();
        let _ = read_step(text.join("\n").as_bytes());
    }
}
