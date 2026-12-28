//! Meshes that are written to files here and read again.

use std::fmt::Write;

use weakform_geometry::Sketch;
use weakform_mesh::{BoundaryId, Mesh, MeshOptions, box_mesh, facet_vertices, mesh_sketch};
use weakform_msh::{MshError, read_msh};

/// An element: type, group, dimension and nodes.
type Element = (usize, usize, usize, String);

/// Nodes have arbitrary numbers.
fn node(index: usize) -> usize {
    3 * index + 7
}

/// The nodes of an element: its corners, and the middles of its edges.
fn nodes(mesh: &Mesh, corners: &[usize], is_curved: bool) -> String {
    let edges = [[0, 1], [1, 2], [2, 0], [3, 0], [2, 3], [1, 3]];
    let count = corners.len() * (corners.len() - 1) / 2;
    let mut list: Vec<String> = corners.iter().map(|&v| node(v).to_string()).collect();
    for [a, b] in edges.into_iter().take(count).filter(|_| is_curved) {
        let key = [corners[a].min(corners[b]), corners[a].max(corners[b])];
        let edge = mesh.edges().iter().position(|edge| *edge == key).unwrap();
        list.push(node(mesh.vertices().len() + edge).to_string());
    }
    list.join(" ")
}

/// All elements with a group for each domain and each boundary but the last one.
fn elements(mesh: &Mesh, is_curved: bool) -> Vec<Element> {
    let dimension = mesh.dimension();
    let kinds = if is_curved { [8, 9, 11] } else { [1, 2, 4] };
    let mut elements = Vec::new();
    for facet in mesh.boundary_facets() {
        let cell = mesh.cell_vertices(facet.cell);
        let corners = facet_vertices(dimension, facet.facet).iter();
        let corners: Vec<usize> = corners.map(|&v| cell[v]).collect();
        if facet.boundary.0 + 1 < mesh.boundary_names().len() {
            let nodes = nodes(mesh, &corners, is_curved);
            let group = facet.boundary.0 + 1;
            elements.push((kinds[dimension - 2], group, dimension - 1, nodes));
        }
    }
    for cell in 0..mesh.cell_count() {
        let mut corners = mesh.cell_vertices(cell).to_vec();
        if cell % 2 == 0 {
            corners.swap(0, 1);
        }
        let group = mesh.cell_domain(cell).0 + 51;
        let nodes = nodes(mesh, &corners, is_curved);
        elements.push((kinds[dimension - 1], group, dimension, nodes));
    }
    elements
}

fn write(mesh: &Mesh, version: usize, is_curved: bool) -> String {
    let dimension = mesh.dimension();
    let boundaries = mesh.boundary_names().len() - 1;
    let domains = mesh.domain_names().len();
    let number = if version == 2 { "2.2" } else { "4.1" };
    let mut text = format!("$MeshFormat\n{number} 0 8\n$EndMeshFormat\n");
    writeln!(text, "$PhysicalNames\n{}", boundaries + domains).unwrap();
    let names = mesh.boundary_names()[..boundaries].iter().enumerate();
    let names = names.map(|(index, name)| (dimension - 1, index + 1, name));
    let others = mesh.domain_names().iter().enumerate();
    for (dimension, tag, name) in names.chain(others.map(|(i, name)| (dimension, i + 51, name))) {
        writeln!(text, "{dimension} {tag} \"{name}\"").unwrap();
    }
    text += "$EndPhysicalNames\n";

    let mut points = mesh.vertices().to_vec();
    if is_curved {
        points.extend((0..mesh.edges().len()).map(|edge| mesh.edge_middle(edge)));
    }
    // In millimeters.
    let coordinates = |index: usize| {
        let [x, y, z] = points[index].map(|x| x * 1e3);
        format!("{x} {y} {z}")
    };
    let elements = elements(mesh, is_curved);
    if version == 2 {
        writeln!(text, "$Nodes\n{}", points.len()).unwrap();
        for index in 0..points.len() {
            writeln!(text, "{} {}", node(index), coordinates(index)).unwrap();
        }
        writeln!(text, "$EndNodes\n$Elements\n{}", elements.len()).unwrap();
        for (index, (kind, group, _, nodes)) in elements.iter().enumerate() {
            writeln!(
                text,
                "{} {kind} 2 {group} {} {nodes}",
                index + 1,
                group + 100
            )
            .unwrap();
        }
        return text + "$EndElements\n";
    }
    // A part of the geometry for each group, whose number differs by 100.
    let mut counts = [0; 4];
    counts[dimension - 1] = boundaries;
    counts[dimension] = domains;
    let [a, b, c, d] = counts;
    writeln!(text, "$Entities\n{a} {b} {c} {d}").unwrap();
    for group in (1..=boundaries).chain(51..51 + domains) {
        // The sign tells the orientation of the part within its group.
        let sign = ["", "-"][group % 2];
        writeln!(text, "{} 0 0 0 1 1 1 1 {sign}{group} 2 5 -6", group + 100).unwrap();
    }
    let count = points.len();
    writeln!(text, "$EndEntities\n$Nodes\n2 {count} 7 {}", node(count)).unwrap();
    // The second block of nodes has parameters.
    for (range, parameters) in [(0..count / 2, ""), (count / 2..count, " 0.1 0.2")] {
        let flag = usize::from(!parameters.is_empty());
        writeln!(text, "2 1 {flag} {}", range.len()).unwrap();
        for index in range.clone() {
            writeln!(text, "{}", node(index)).unwrap();
        }
        for index in range {
            writeln!(text, "{}{parameters}", coordinates(index)).unwrap();
        }
    }
    writeln!(text, "$EndNodes\n$Elements\n{0} {0} 1 {0}", elements.len()).unwrap();
    for (index, (kind, group, dimension, nodes)) in elements.iter().enumerate() {
        writeln!(
            text,
            "{dimension} {} {kind} 1\n{index} {nodes}",
            group + 100
        )
        .unwrap();
    }
    text + "$EndElements\n"
}

fn compare(mesh: &Mesh, is_curved: bool) {
    let volume = |mesh: &Mesh, domain: usize| -> f64 {
        let cells = (0..mesh.cell_count()).filter(|&cell| mesh.cell_domain(cell).0 == domain);
        cells.map(|cell| mesh.cell_measure(cell)).sum()
    };
    for version in [2, 4] {
        let read = read_msh(write(mesh, version, is_curved).as_bytes(), 1e-3).unwrap();
        assert_eq!(read.cell_count(), mesh.cell_count());
        assert_eq!(read.vertices().len(), mesh.vertices().len());
        assert_eq!(read.is_curved(), is_curved);
        for (index, name) in mesh.domain_names().iter().enumerate() {
            let other = read.domain(name).unwrap().0;
            assert!((volume(mesh, index) - volume(&read, other)).abs() < 1e-12);
        }
        let last = mesh.boundary_names().len() - 1;
        for (index, name) in mesh.boundary_names().iter().enumerate() {
            let name = if index == last { "outside" } else { name };
            let measure = read.boundary_measure(read.boundary(name).unwrap());
            let expected = mesh.boundary_measure(BoundaryId(index));
            assert!(
                (measure - expected).abs() < 1e-12,
                "{name} {measure} {expected}"
            );
        }
    }
}

#[test]
fn solids_are_read() {
    let mesh = box_mesh([1.0, 2.0, 3.0], [2, 2, 3]);
    let is_upper = |cell| mesh.cell_points(cell).iter().any(|point| point[2] > 2.0);
    let domains: Vec<usize> = (0..mesh.cell_count()).map(|c| is_upper(c).into()).collect();
    let names = ["lower", "upper"].map(String::from).to_vec();
    let mesh = mesh.with_domains(names, &domains);
    compare(&mesh, false);
    let read = read_msh(write(&mesh, 4, false).as_bytes(), 1e-3).unwrap();
    let contact = read.boundary("lower/upper").unwrap();
    assert!((read.boundary_measure(contact) - 2.0).abs() < 1e-12);
}

#[test]
fn curved_cells_are_read() {
    let mut sketch = Sketch::default();
    let rim = sketch.circle("rim", [0.0, 0.0], 1.0);
    let hole = sketch.circle("hole", [0.2, 0.0], 0.3);
    sketch.domain("disk", &[&[rim], &[hole]]);
    let mesh = mesh_sketch(&sketch, &MeshOptions::with_size(0.3)).unwrap();
    compare(&mesh, true);
}

#[test]
fn mistakes_are_reported() {
    let text = write(&box_mesh([1.0; 3], [1, 1, 1]), 2, false);
    let read = |text: &str| read_msh(text.as_bytes(), 1.0);
    for (from, to) in [
        ("2.2 0 8", "2.2 1 8"),
        ("2.2 0 8", "3 0 8"),
        ("$EndNodes", ""),
        ("$Nodes\n8", "$Nodes\n9"),
        ("\n7 0 0 0\n", "\n8 0 0 0\n"),
        (" 0 0 0\n", " 0 x 0\n"),
    ] {
        let wrong = text.replacen(from, to, 1);
        assert_ne!(wrong, text, "{from}");
        assert!(matches!(read(&wrong), Err(MshError::Syntax(_))), "{from}");
    }
    // A quadrilateral.
    let wrong = text.replacen("\n1 2 2", "\n1 3 2", 1);
    assert_ne!(wrong, text);
    assert!(matches!(read(&wrong), Err(MshError::Invalid(_))));
    assert!(read("").is_err());
}

#[test]
fn cells_of_other_shapes_are_divided() {
    // A cube, a pyramid on top of it with a tetrahedron at its side, a prism next to the cube,
    // and the sides of some of them.
    let text = "$MeshFormat\n2.2 0 8\n$EndMeshFormat\n$PhysicalNames\n3\n2 1 \"floor\"\n\
        3 2 \"block\"\n3 3 \"roof\"\n$EndPhysicalNames\n$Nodes\n12\n\
        11 0 0 0\n2 1 0 0\n13 1 1 0\n4 0 1 0\n5 0 0 1\n16 1 0 1\n7 1 1 1\n8 0 1 1\n\
        9 0.5 0.5 2\n10 2 0 0\n1 2 0 1\n12 0.5 -1 1.5\n$EndNodes\n$Elements\n6\n\
        1 5 2 2 1 11 2 13 4 5 16 7 8\n2 7 2 3 2 5 8 7 16 9\n3 6 2 2 3 2 10 13 16 1 7\n\
        4 4 2 3 2 5 16 9 12\n5 3 2 1 1 11 2 13 4\n6 2 2 1 1 2 10 13\n$EndElements\n";
    let mesh = read_msh(text.as_bytes(), 1.0).unwrap();
    let floor = mesh.boundary("floor").unwrap();
    assert!((mesh.boundary_measure(floor) - 1.5).abs() < 1e-14);
    let volume = |name: &str| -> f64 {
        let domain = mesh.domain(name).unwrap();
        let cells = (0..mesh.cell_count()).filter(|&cell| mesh.cell_domain(cell) == domain);
        cells.map(|cell| mesh.cell_measure(cell)).sum()
    };
    assert!((volume("block") - 1.5).abs() < 1e-14);
    // The tetrahedron has the triangle 5, 16, 9 of the pyramid as its base.
    let edges = [[1.0, 0.0, 0.0], [0.5, 0.5, 1.0], [0.5, -1.0, 0.5]];
    let determinant: f64 = edges[0][0] * (edges[1][1] * edges[2][2] - edges[1][2] * edges[2][1]);
    let expected = 1.0 / 3.0 + determinant.abs() / 6.0;
    assert!((volume("roof") - expected).abs() < 1e-14);
    // Quadrilaterals of a planar mesh, one of them with corners in clockwise order.
    let text = "$MeshFormat\n2.2 0 8\n$EndMeshFormat\n$Nodes\n6\n1 0 0 0\n2 1 0 0\n3 3 0 0\n\
        4 0 1 0\n5 1 1 0\n6 3 2 0\n$EndNodes\n$Elements\n3\n1 3 2 0 1 1 2 5 4\n\
        2 3 2 0 1 2 5 6 3\n3 1 2 0 7 1 2\n$EndElements\n";
    let mesh = read_msh(text.as_bytes(), 1.0).unwrap();
    let area: f64 = (0..mesh.cell_count())
        .map(|cell| mesh.cell_measure(cell))
        .sum();
    assert!((area - 4.0).abs() < 1e-14);
    assert_eq!(mesh.cell_count(), 4);
    assert!(mesh.boundary("face_7").is_some());
}
