use std::collections::HashMap;
use std::io::{self, Write};

use weakform_mesh::{DomainId, Mesh};
use weakform_symbolic::Expr;

use crate::basis::Element;
use crate::{Error, Field, Problem, Region, State, Turn};

/// An additional quantity to write, with one expression per component.
pub struct Output {
    pub name: String,
    pub components: Vec<Expr>,
}

/// The XML format of the Visualization Toolkit.
const HEADER: &str = r#"<?xml version="1.0"?>
<VTKFile type="UnstructuredGrid" version="1.0" byte_order="LittleEndian">
<UnstructuredGrid>"#;

/// VTK cell types of simplices by dimension.
const LINEAR_TYPES: [i64; 4] = [1, 3, 5, 10];
const QUADRATIC_TYPES: [i64; 4] = [1, 21, 22, 24];

/// Writes all fields and the given derived quantities as a VTK XML file (`.vtu`).
///
/// Cells are written as quadratic ones if any field is quadratic or cells are
/// curved. Every domain has its own points, since quantities may jump between
/// them. Within a domain, those that are not continuous are averaged. Only the given domains
/// are written, if any, with the fields that exist there.
pub fn write_vtu(
    writer: &mut dyn Write,
    (problem, domains): (&Problem, Option<&[DomainId]>),
    state: &State,
    outputs: &[Output],
) -> io::Result<()> {
    let mesh = problem.mesh();
    let is_written =
        |&cell: &usize| domains.is_none_or(|domains| domains.contains(&mesh.cell_domain(cell)));
    let cells: Vec<usize> = (0..mesh.cell_count()).filter(is_written).collect();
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
    let cell_count = cells.len();
    // The points of each domain, given by their nodes, and the point of each
    // node of each cell.
    let domain_count = mesh.domain_names().len();
    let mut points: Vec<(usize, usize)> = Vec::new();
    let mut known = vec![HashMap::new(); domain_count];
    let mut connectivity = Vec::with_capacity(cell_count * nodes_per_cell);
    for &cell in &cells {
        let domain = mesh.cell_domain(cell).0;
        for local in 0..nodes_per_cell {
            let node = element.node(mesh, cell, local);
            let point = *known[domain].entry(node).or_insert_with(|| {
                points.push((domain, node));
                points.len() - 1
            });
            connectivity.push(point as i64);
        }
    }
    let node_count = points.len();
    writeln!(writer, "{HEADER}")?;
    writeln!(
        writer,
        r#"<Piece NumberOfPoints="{node_count}" NumberOfCells="{cell_count}">"#
    )?;
    writeln!(writer, "<Points>")?;
    let turns = (0..domain_count).map(|domain| problem.turn_of(DomainId(domain), state));
    let turns: Vec<Option<Turn>> = turns.collect();
    write_array(writer, "Points", 3, node_count, |point, component| {
        let (domain, node) = points[point];
        let position = element.node_position(mesh, node);
        turns[domain].map_or(position, |turn| turn.point(position))[component]
    })?;
    writeln!(writer, "</Points>\n<Cells>")?;
    write_integers(writer, "Int64", "connectivity", connectivity.into_iter())?;
    let offsets = (1..=cell_count).map(|cell| (cell * nodes_per_cell) as i64);
    write_integers(writer, "Int64", "offsets", offsets)?;
    let types = (0..cell_count).map(|_| types[mesh.dimension()]);
    write_integers(writer, "UInt8", "types", types)?;
    writeln!(writer, "</Cells>\n<PointData>")?;
    let mut write = |name: &str, components: &[Expr]| -> io::Result<()> {
        let parts = (0..domain_count)
            .map(|domain| {
                let region = Region::Domain(DomainId(domain));
                problem.nodal_averages(state, region, components)
            })
            .collect::<Result<Vec<_>, Error>>()
            .map_err(io::Error::other)?;
        let component = |i: usize| {
            let values = points.iter().map(|&(domain, node)| parts[domain][i][node]);
            values.collect::<Vec<f64>>()
        };
        let mut values: Vec<Vec<f64>> = (0..components.len()).map(component).collect();
        if values.len() == 2 {
            // Programs that read the file expect vectors to have three components.
            values.push(vec![0.0; values[0].len()]);
            for (node, (domain, _)) in points.iter().enumerate() {
                if let Some(turn) = turns[*domain] {
                    let turned = turn.vector([0, 1, 2].map(|i| values[i][node]));
                    for (values, value) in values.iter_mut().zip(turned) {
                        values[node] = value;
                    }
                }
            }
        }
        write_array(writer, name, values.len(), node_count, |node, component| {
            values[component][node]
        })
    };
    for (index, data) in problem.fields.iter().enumerate() {
        let field = Field::from_index(index, data.components);
        let mut selected = domains.unwrap_or_default().iter();
        if domains.is_some() && !selected.any(|&domain| problem.is_active(field.id(), domain)) {
            continue;
        }
        let components: Vec<Expr> = (0..data.components).map(|i| field.value(i)).collect();
        write(&data.name, &components)?;
    }
    for output in outputs {
        write(&output.name, &output.components)?;
    }
    writeln!(writer, "</PointData>\n<CellData>")?;
    let domains = cells.iter().map(|&cell| mesh.cell_domain(cell).0 as i64);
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
