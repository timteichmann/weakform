use std::io::{self, Write};

use weakform_mesh::Mesh;
use weakform_symbolic::Expr;

use crate::basis::Element;
use crate::{Field, Problem, Region, State};

/// An additional quantity to write, with one expression per component.
pub struct Output {
    pub name: String,
    pub components: Vec<Expr>,
}

const HEADER: &str = r#"<?xml version="1.0"?>
<VTKFile type="UnstructuredGrid" version="1.0" byte_order="LittleEndian">
<UnstructuredGrid>"#;

/// VTK cell types of simplices by dimension.
const LINEAR_TYPES: [i64; 4] = [1, 3, 5, 10];
const QUADRATIC_TYPES: [i64; 4] = [1, 21, 22, 24];

/// Writes all fields and the given derived quantities as a VTK XML file (`.vtu`).
///
/// Cells are written as quadratic ones if any field is quadratic or cells are curved. Fields that
/// are not continuous are averaged at the vertices.
pub fn write_vtu(
    writer: &mut dyn Write,
    problem: &Problem,
    state: &State,
    outputs: &[Output],
) -> io::Result<()> {
    let mesh = problem.mesh();
    let is_quadratic = problem
        .fields
        .iter()
        .any(|field| field.element == Element::Quadratic)
        || mesh.is_curved();
    let (element, types) = if is_quadratic {
        (Element::Quadratic, QUADRATIC_TYPES)
    } else {
        (Element::Linear, LINEAR_TYPES)
    };
    let nodes_per_cell = element.local_count(mesh.dimension());
    let node_count = element.node_count(mesh);
    let cell_count = mesh.cell_count();
    writeln!(writer, "{HEADER}")?;
    writeln!(
        writer,
        r#"<Piece NumberOfPoints="{node_count}" NumberOfCells="{cell_count}">"#
    )?;
    writeln!(writer, "<Points>")?;
    write_array(writer, "Points", 3, node_count, |node, component| {
        element.node_position(mesh, node)[component]
    })?;
    writeln!(writer, "</Points>\n<Cells>")?;
    let connectivity = (0..cell_count).flat_map(|cell| {
        (0..nodes_per_cell).map(move |local| element.node(mesh, cell, local) as i64)
    });
    write_integers(writer, "Int64", "connectivity", connectivity)?;
    let offsets = (1..=cell_count).map(|cell| (cell * nodes_per_cell) as i64);
    write_integers(writer, "Int64", "offsets", offsets)?;
    let types = (0..cell_count).map(|_| types[mesh.dimension()]);
    write_integers(writer, "UInt8", "types", types)?;
    writeln!(writer, "</Cells>\n<PointData>")?;
    let mut write = |name: &str, components: &[Expr]| -> io::Result<()> {
        let mut values = components
            .iter()
            .map(|expr| problem.nodal_average(state, Region::Volume, expr))
            .collect::<Result<Vec<_>, _>>()
            .map_err(io::Error::other)?;
        if values.len() == 2 {
            // Programs that read the file expect vectors to have three components.
            values.push(vec![0.0; values[0].len()]);
        }
        write_array(writer, name, values.len(), node_count, |node, component| {
            values[component][node]
        })
    };
    for (index, data) in problem.fields.iter().enumerate() {
        let field = Field::from_index(index, data.components);
        let components: Vec<Expr> = (0..data.components).map(|i| field.value(i)).collect();
        write(&data.name, &components)?;
    }
    for output in outputs {
        write(&output.name, &output.components)?;
    }
    writeln!(writer, "</PointData>\n<CellData>")?;
    let domains = (0..cell_count).map(|cell| mesh.cell_domain(cell).0 as i64);
    write_integers(writer, "Int64", "domain", domains)?;
    writeln!(
        writer,
        "</CellData>\n</Piece>\n</UnstructuredGrid>\n</VTKFile>"
    )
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

/// Writes a mesh and its boundary facets as a VTK XML file (`.vtu`).
///
/// The cell data `boundary` is the index of the boundary of a facet, or -1 for
/// the cells of the mesh.
pub fn write_mesh_vtu(writer: &mut dyn Write, mesh: &Mesh) -> io::Result<()> {
    let (dimension, facets) = (mesh.dimension(), mesh.boundary_facets());
    let cells = mesh.cell_count();
    let total = cells + facets.len();
    let (element, types) = if mesh.is_curved() {
        (Element::Quadratic, QUADRATIC_TYPES)
    } else {
        (Element::Linear, LINEAR_TYPES)
    };
    let point_count = element.node_count(mesh);
    writeln!(writer, "{HEADER}")?;
    writeln!(
        writer,
        r#"<Piece NumberOfPoints="{point_count}" NumberOfCells="{total}">"#
    )?;
    writeln!(writer, "<Points>")?;
    write_array(writer, "Points", 3, point_count, |node, component| {
        element.node_position(mesh, node)[component]
    })?;
    writeln!(writer, "</Points>\n<Cells>")?;
    let corners = facets.iter().flat_map(|facet| {
        let nodes = element.facet_nodes(dimension, facet.facet).into_iter();
        nodes.map(|local| element.node(mesh, facet.cell, local) as i64)
    });
    let per_cell = element.local_count(dimension);
    let per_facet = element.local_count(dimension - 1);
    let inner = (0..cells)
        .flat_map(|cell| (0..per_cell).map(move |local| element.node(mesh, cell, local) as i64));
    write_integers(writer, "Int64", "connectivity", inner.chain(corners))?;
    let end = cells * per_cell;
    let offsets = (1..=cells)
        .map(|i| i * per_cell)
        .chain((1..=facets.len()).map(|i| end + i * per_facet))
        .map(|offset| offset as i64);
    write_integers(writer, "Int64", "offsets", offsets)?;
    let types = (0..total).map(|i| types[if i < cells { dimension } else { dimension - 1 }]);
    write_integers(writer, "UInt8", "types", types)?;
    writeln!(writer, "</Cells>\n<CellData>")?;
    let boundaries = facets.iter().map(|facet| facet.boundary.0 as i64);
    let boundaries = (0..cells).map(|_| -1).chain(boundaries);
    write_integers(writer, "Int64", "boundary", boundaries)?;
    let domains = (0..cells)
        .chain(facets.iter().map(|facet| facet.cell))
        .map(|cell| mesh.cell_domain(cell).0 as i64);
    write_integers(writer, "Int64", "domain", domains)?;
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
