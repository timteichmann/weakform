use std::io::{self, Write};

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
