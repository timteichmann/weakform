use std::io::{self, Write};

use weakform_mesh::{FACE_VERTICES, Mesh};
use weakform_symbolic::Expr;

use crate::{Order, Problem, State};

/// An additional quantity to write, with one expression per component.
pub struct Output {
    pub name: String,
    pub components: Vec<Expr>,
}

/// Writes all fields and the given derived quantities as a VTK XML file (`.vtu`).
///
/// Cells are written as quadratic tetrahedra if any field is quadratic.
pub fn write_vtu(
    writer: &mut dyn Write,
    problem: &Problem,
    state: &State,
    outputs: &[Output],
) -> io::Result<()> {
    let mesh = problem.mesh();
    let quadratic = problem
        .fields()
        .iter()
        .any(|field| field.order == Order::Quadratic);
    let vertex_count = mesh.vertices().len();
    let node_count = vertex_count + if quadratic { mesh.edges().len() } else { 0 };
    let cell_count = mesh.cells().len();
    writeln!(writer, r#"<?xml version="1.0"?>"#)?;
    writeln!(
        writer,
        r#"<VTKFile type="UnstructuredGrid" version="1.0" byte_order="LittleEndian">"#
    )?;
    writeln!(writer, "<UnstructuredGrid>")?;
    writeln!(
        writer,
        r#"<Piece NumberOfPoints="{node_count}" NumberOfCells="{cell_count}">"#
    )?;

    writeln!(writer, "<Points>")?;
    write_array(writer, "Points", 3, node_count, |node, component| {
        problem.node_position(node)[component]
    })?;
    writeln!(writer, "</Points>")?;

    writeln!(writer, "<Cells>")?;
    writeln!(
        writer,
        r#"<DataArray type="Int64" Name="connectivity" format="ascii">"#
    )?;
    for (cell, edges) in mesh.cells().iter().zip(mesh.cell_edges()) {
        for vertex in cell {
            write!(writer, "{vertex} ")?;
        }
        if quadratic {
            for edge in edges {
                write!(writer, "{} ", vertex_count + edge)?;
            }
        }
        writeln!(writer)?;
    }
    writeln!(writer, "</DataArray>")?;
    let (nodes_per_cell, cell_type) = if quadratic { (10, 24) } else { (4, 10) };
    writeln!(
        writer,
        r#"<DataArray type="Int64" Name="offsets" format="ascii">"#
    )?;
    for cell in 1..=cell_count {
        writeln!(writer, "{}", cell * nodes_per_cell)?;
    }
    writeln!(writer, "</DataArray>")?;
    writeln!(
        writer,
        r#"<DataArray type="UInt8" Name="types" format="ascii">"#
    )?;
    for _ in 0..cell_count {
        writeln!(writer, "{cell_type}")?;
    }
    writeln!(writer, "</DataArray>")?;
    writeln!(writer, "</Cells>")?;

    writeln!(writer, "<PointData>")?;
    for field in problem.fields() {
        write_array(
            writer,
            &field.name,
            field.components,
            node_count,
            |node, component| problem.node_value(state, field, component, node),
        )?;
    }
    for output in outputs {
        let values = output
            .components
            .iter()
            .map(|expr| problem.nodal_average(state, expr))
            .collect::<Result<Vec<_>, _>>()
            .map_err(io::Error::other)?;
        write_array(
            writer,
            &output.name,
            values.len(),
            node_count,
            |node, component| values[component][node],
        )?;
    }
    writeln!(writer, "</PointData>")?;
    writeln!(writer, "</Piece>\n</UnstructuredGrid>\n</VTKFile>")
}

fn write_array(
    writer: &mut dyn Write,
    name: &str,
    components: usize,
    count: usize,
    value: impl Fn(usize, usize) -> f64,
) -> io::Result<()> {
    let name = name
        .replace('&', "&amp;")
        .replace('<', "&lt;")
        .replace('"', "&quot;");
    writeln!(
        writer,
        r#"<DataArray type="Float64" Name="{name}" NumberOfComponents="{components}" format="ascii">"#
    )?;
    for index in 0..count {
        for component in 0..components {
            write!(writer, "{:e} ", value(index, component))?;
        }
        writeln!(writer)?;
    }
    writeln!(writer, "</DataArray>")
}

/// Writes a mesh and its boundary faces as a VTK XML file (`.vtu`).
///
/// The cell data `boundary` is the index of the boundary of a face, or -1 for
/// tetrahedra.
pub fn write_mesh_vtu(writer: &mut dyn Write, mesh: &Mesh) -> io::Result<()> {
    let faces = mesh.boundary_faces();
    let cell_count = mesh.cells().len() + faces.len();
    let point_count = mesh.vertices().len();
    writeln!(
        writer,
        r#"<?xml version="1.0"?>
<VTKFile type="UnstructuredGrid" version="1.0" byte_order="LittleEndian">
<UnstructuredGrid>
<Piece NumberOfPoints="{point_count}" NumberOfCells="{cell_count}">
<Points>"#
    )?;
    write_array(writer, "Points", 3, point_count, |vertex, component| {
        mesh.vertices()[vertex][component]
    })?;
    let corners = faces
        .iter()
        .flat_map(|face| FACE_VERTICES[face.local_face].map(|v| mesh.cells()[face.cell][v] as i64));
    let tetrahedra = mesh.cells().iter().flatten().map(|&v| v as i64);
    let tetrahedron_count = mesh.cells().len() as i64;
    let face_count = faces.len() as i64;
    writeln!(writer, "</Points>\n<Cells>")?;
    write_integers(writer, "Int64", "connectivity", tetrahedra.chain(corners))?;
    let offsets = (1..=tetrahedron_count)
        .map(|i| 4 * i)
        .chain((1..=face_count).map(|i| 4 * tetrahedron_count + 3 * i));
    write_integers(writer, "Int64", "offsets", offsets)?;
    let types = (0..tetrahedron_count)
        .map(|_| 10)
        .chain((0..face_count).map(|_| 5));
    write_integers(writer, "UInt8", "types", types)?;
    writeln!(writer, "</Cells>\n<CellData>")?;
    let boundaries = (0..tetrahedron_count)
        .map(|_| -1)
        .chain(faces.iter().map(|face| face.boundary.0 as i64));
    write_integers(writer, "Int64", "boundary", boundaries)?;
    writeln!(
        writer,
        "</CellData>\n</Piece>\n</UnstructuredGrid>\n</VTKFile>"
    )
}

fn write_integers(
    writer: &mut dyn Write,
    kind: &str,
    name: &str,
    values: impl Iterator<Item = i64>,
) -> io::Result<()> {
    writeln!(
        writer,
        r#"<DataArray type="{kind}" Name="{name}" format="ascii">"#
    )?;
    for value in values {
        writeln!(writer, "{value}")?;
    }
    writeln!(writer, "</DataArray>")
}
