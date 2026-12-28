//! Meshes that are written to files here and read again.

use std::path::PathBuf;

use weakform_foam::{FoamError, read_foam};
use weakform_mesh::Mesh;

const HEADER: &str = "/* A comment { */\nFoamFile\n{\n    format ascii; // or binary\n}\n";

/// The files of a mesh by name.
type Files = Vec<(&'static str, String)>;

fn list<T: ToString>(values: &[T]) -> String {
    let values: Vec<String> = values.iter().map(T::to_string).collect();
    format!("{HEADER}\n{}\n(\n{}\n)\n", values.len(), values.join("\n"))
}

/// Writes files to a directory of their own and reads the mesh.
fn read(name: &str, files: &Files, unit: f64) -> Result<Mesh, FoamError> {
    let case: PathBuf = std::env::temp_dir().join(format!("{name}_{}", std::process::id()));
    let directory = case.join("constant/polyMesh");
    std::fs::create_dir_all(&directory).unwrap();
    for (name, text) in files {
        std::fs::write(directory.join(name), text).unwrap();
    }
    let mesh = read_foam(&case, unit);
    std::fs::remove_dir_all(&case).unwrap();
    mesh
}

/// Two boxes on top of each other. The upper one consists of two cells, so that the lower one
/// has seven faces.
fn boxes() -> Files {
    let mut points = Vec::new();
    for z in 0..3 {
        for y in 0..2 {
            for x in 0..3 {
                points.push(format!("({x} {y} {z})"));
            }
        }
    }
    // Inner faces come first.
    let faces = [
        "4(6 7 10 9)",
        "4(7 8 11 10)",
        "4(13 16 10 7)", // between cells
        "4(0 3 5 2)",    // bottom
        "4(12 13 16 15)",
        "4(13 14 17 16)", // top
        "4(0 6 9 3)",
        "5(2 5 11 8 8)",
        "5(0 2 8 7 6)",
        "5(3 9 10 11 5)", // around the lower cell
        "4(6 12 15 9)",
        "4(6 7 13 12)",
        "4(9 15 16 10)", // the first one above
        "4(8 11 17 14)",
        "4(7 8 14 13)",
        "4(10 16 17 11)", // the second one
    ];
    let faces = faces.map(|face| match face {
        "5(2 5 11 8 8)" => "4(2 5 11 8)",
        "4(13 16 10 7)" => "4(7 10 16 13)",
        face => face,
    });
    let owners = [0, 0, 1, 0, 1, 2, 0, 0, 0, 0, 1, 1, 1, 2, 2, 2];
    let boundary = format!(
        "{HEADER}3\n(\nbottom {{ type wall; inGroups 1(wall); nFaces 1; startFace 3; }}\n\
         top {{ type patch; nFaces 2; startFace 4; }}\n\
         \"the sides\" {{ type wall; nFaces 10; startFace 6; }}\n)\n"
    );
    let zones = format!(
        "{HEADER}1\n(\nupper\n{{\n    type cellZone;\n    cellLabels List<label> 2(1 2);\n}}\n)\n"
    );
    vec![
        ("points", list(&points)),
        ("faces", list(&faces)),
        ("owner", list(&owners)),
        ("neighbour", list(&[1, 2, 2])),
        ("boundary", boundary),
        ("cellZones", zones),
    ]
}

fn area(mesh: &Mesh, name: &str) -> f64 {
    mesh.boundary_measure(mesh.boundary(name).expect(name))
}

fn size(mesh: &Mesh, domain: &str) -> f64 {
    let domain = mesh.domain(domain).expect(domain);
    let cells = (0..mesh.cell_count()).filter(|&cell| mesh.cell_domain(cell) == domain);
    cells.map(|cell| mesh.cell_measure(cell)).sum()
}

#[test]
fn polyhedra_with_different_faces_are_read() {
    let mesh = read("foam_boxes", &boxes(), 0.1).unwrap();
    assert_eq!(mesh.boundary_names()[..3], ["bottom", "top", "the_sides"]);
    for (value, expected) in [
        (area(&mesh, "bottom"), 2.0),
        (area(&mesh, "top"), 2.0),
        (area(&mesh, "the_sides"), 12.0),
        (area(&mesh, "upper/rest"), 2.0),
        (10.0 * size(&mesh, "upper"), 2.0),
        (10.0 * size(&mesh, "rest"), 2.0),
    ] {
        assert!(
            (100.0 * value - expected).abs() < 1e-12,
            "{value} {expected}"
        );
    }
}

#[test]
fn layers_between_empty_patches_are_planar() {
    // A rectangle of two polygons with a kink between them, in the plane of x and z.
    let corners = [[0, 0], [2, 0], [4, 0], [4, 2], [2, 2], [0, 2], [3, 1]];
    let points = [0, 1].map(|y| corners.map(|[x, z]| format!("({x} {y} {z})")));
    let polygons = [vec![0, 1, 6, 4, 5], vec![1, 2, 3, 4, 6]];
    let polygon = |corners: &[usize], shift: usize| {
        let corners: Vec<String> = corners.iter().map(|c| (c + shift).to_string()).collect();
        format!("{}({})", corners.len(), corners.join(" "))
    };
    let side = |a: usize, b: usize| format!("4({a} {b} {} {})", b + 7, a + 7);
    // Inner faces, those around, and those at both ends.
    let mut faces = vec![side(1, 6), side(6, 4)];
    faces.extend([
        side(0, 1),
        side(1, 2),
        side(2, 3),
        side(3, 4),
        side(4, 5),
        side(5, 0),
    ]);
    let reversed = |corners: &[usize]| corners.iter().rev().copied().collect::<Vec<_>>();
    faces.extend(polygons.iter().map(|corners| polygon(corners, 0)));
    faces.extend(
        polygons
            .iter()
            .map(|corners| polygon(&reversed(corners), 7)),
    );
    let boundary = format!(
        "{HEADER}3\n(\nfloor {{ type wall; nFaces 2; startFace 2; }}\n\
         rest {{ type patch; nFaces 4; startFace 4; }}\n\
         ends {{ type empty; nFaces 4; startFace 8; }}\n)\n"
    );
    let files = vec![
        ("points", list(&points.concat())),
        ("faces", list(&faces)),
        ("owner", list(&[0, 0, 0, 1, 1, 1, 0, 0, 0, 1, 0, 1])),
        ("neighbour", list(&[1, 1])),
        ("boundary", boundary),
    ];
    let mesh = read("foam_planar", &files, 1.0).unwrap();
    assert_eq!(mesh.dimension(), 2);
    assert_eq!(mesh.boundary_names(), ["floor", "rest"]);
    assert!((area(&mesh, "floor") - 4.0).abs() < 1e-12);
    assert!((area(&mesh, "rest") - 8.0).abs() < 1e-12);
    assert!((size(&mesh, "domain_1") - 8.0).abs() < 1e-12);
}

#[test]
fn mistakes_in_files_are_errors() {
    let change = |file: &str, old: &str, new: &str| {
        let mut files = boxes();
        let (_, text) = files.iter_mut().find(|(name, _)| *name == file).unwrap();
        assert!(text.contains(old), "{old}");
        *text = text.replacen(old, new, 1);
        let name = format!("foam_{}", old.replace(|c: char| !c.is_alphanumeric(), "_"));
        read(&name, &files, 1.0).unwrap_err().to_string()
    };
    for (file, old, new, message) in [
        ("points", "ascii", "binary", "binary format"),
        ("points", "(0 1 2)", "(0 1)", "number expected"),
        ("points", "18", "19", "wrong length"),
        ("faces", "4(0 3 5 2)", "4(0 3 5 20)", "Point missing"),
        (
            "faces",
            "4(13 14 17 16)",
            "4(16 17 14 13)",
            "not convex enough",
        ),
        ("boundary", "nFaces 10", "nFaces 9", "without a patch"),
        ("boundary", "nFaces 1;", "", "nFaces missing"),
        ("cellZones", "2(1 2)", "2(1 7)", "cell missing"),
    ] {
        let error = change(file, old, new);
        assert!(error.contains(message), "{error}");
    }
    let mut files = boxes();
    files.remove(1);
    let error = read("foam_missing", &files, 1.0).unwrap_err();
    assert!(matches!(error, FoamError::File(..)), "{error}");
}
