//! Geometry and mesh of a model.

use std::collections::HashMap;
use std::path::Path;

use weakform_dxf::{Selection, read_chains, read_dxf};
use weakform_foam::read_foam;
use weakform_geometry::{Sketch, Solid};
use weakform_mesh::{
    BoundaryId, BoundaryLayers, Layer, LooseSurface, MOST_CELLS, Mesh, MeshError, MeshOptions,
    Meshes, Shape, box_mesh, extrude, interval_mesh, mesh_sketch, rectangle_mesh, revolve,
};
use weakform_msh::read_msh;

use crate::ModelError;
use crate::document::{Document, Entry, Section};
use crate::formula::Names;
use crate::periodic::{periodic_curves, periodic_names, periodic_pairs};
use crate::rotation::sector_curves;
use crate::setup::unknown;
use crate::shapes::{WRAP_HINT, build_shapes, import, import_surface};
use crate::sizing::{Accuracy, Demands, find_layers, read_accuracy};

/// Edges of a sketch that are drawn by one entry, connected in order.
struct Chain {
    edges: Vec<usize>,
    /// First and last point.
    ends: [usize; 2],
}

pub(crate) fn build_mesh(
    document: &Document,
    names: &Names,
    (directory, meshes): (&Path, &Meshes),
    notes: &mut Vec<String>,
) -> Result<Mesh, ModelError> {
    let mut mesh = mesh_geometry(document, names, (directory, meshes), notes)?;
    if let Some(section) = document.section("boundaries") {
        let mut groups = Vec::new();
        for entry in section.all() {
            name_part(&mut mesh, entry, &groups)?;
            groups.push(entry.key.as_str());
        }
    }
    // Layers have to continue as well.
    mesh.connect(&periodic_pairs(document, &mesh));
    let mut sections = document.subsections("mesh");
    if let Some(section) = sections.find(|section| section.path[1] == "layers") {
        mesh = add_layers(&mesh, section, names)?;
    } else if let Some(accuracy) = read_accuracy(document)?
        && mesh.dimension() > 1
    {
        for (layers, reason) in find_layers(document, names, &mesh, accuracy) {
            // Without enough room, the other cells have to do.
            if let Ok(new) = mesh.with_layers(&layers) {
                mesh = new;
                notes.push(reason);
            }
        }
    }
    let geometry = document.section("geometry");
    match geometry.and_then(|geometry| geometry.get("surfaces")) {
        Some(entry) => extract_surfaces(&mesh, entry, document),
        None => Ok(mesh),
    }
}

/// Keeps nothing but some boundaries of a solid.
fn extract_surfaces(mesh: &Mesh, entry: &Entry, document: &Document) -> Result<Mesh, ModelError> {
    if mesh.dimension() != 3 {
        return Err(entry.error("3D geometry required"));
    }
    let boundaries = if entry.value == "all" {
        (0..mesh.boundary_names().len()).map(BoundaryId).collect()
    } else {
        find_boundaries(mesh, entry, &entry.value)?
    };
    let mut surface = mesh.surface(&boundaries);
    surface.connect(&periodic_pairs(document, &surface));
    Ok(surface)
}

fn find_boundaries(mesh: &Mesh, entry: &Entry, list: &str) -> Result<Vec<BoundaryId>, ModelError> {
    let names = crate::formula::split_list(list).into_iter();
    let boundaries = names.map(|name| {
        let id = mesh.boundary(name);
        id.ok_or_else(|| entry.error(unknown("boundary", name, mesh.boundary_names())))
    });
    boundaries.collect()
}

/// Resolves steep changes next to walls with thin layers of cells.
fn add_layers(mesh: &Mesh, section: &Section, names: &Names) -> Result<Mesh, ModelError> {
    let entry = section.require("boundaries")?;
    let boundaries = find_boundaries(mesh, entry, &entry.value)?;
    let mut domains = Vec::new();
    if let Some(entry) = section.get("domains") {
        for name in crate::formula::split_list(&entry.value) {
            let id = mesh.domain(name);
            domains
                .push(id.ok_or_else(|| entry.error(unknown("domain", name, mesh.domain_names())))?);
        }
    }
    let count = match section.get("count") {
        Some(entry) => entry.count(names)?,
        None => 8,
    };
    let growth = match section.get("growth") {
        Some(entry) => entry.positive(names)?,
        None => 1.3,
    };
    let mut heights: Vec<f64> = (0..count).map(|layer| growth.powi(layer as i32)).collect();
    let factor = match (section.get("first"), section.get("thickness")) {
        (Some(_), Some(entry)) => {
            return Err(entry.error("Not compatible with \"first\""));
        }
        (Some(entry), None) => entry.positive(names)?,
        (None, Some(entry)) => entry.positive(names)? / heights.iter().sum::<f64>(),
        (None, None) => {
            let message = "\"first\" or \"thickness\" required";
            return Err(ModelError::new(section.line, message));
        }
    };
    for height in &mut heights {
        *height *= factor;
    }
    let layers = BoundaryLayers {
        boundaries,
        domains,
        heights,
    };
    let new = mesh.with_layers(&layers);
    new.map_err(|error| entry.error(error))
}

/// Names the part of boundaries next to some domains, such as `top of chip`.
///
/// `all` stands for all outer ones that are not in one of the groups.
fn name_part(mesh: &mut Mesh, entry: &Entry, groups: &[&str]) -> Result<(), ModelError> {
    let (boundaries, domains) = entry
        .value
        .split_once(" of ")
        .ok_or_else(|| entry.error("Boundaries and domains required, e.g. \"top of chip\""))?;
    let domains = crate::formula::split_list(domains).into_iter().map(|name| {
        let id = mesh.domain(name);
        id.ok_or_else(|| entry.error(unknown("domain", name, mesh.domain_names())))
    });
    let domains = domains.collect::<Result<Vec<_>, _>>()?;
    let boundaries = if boundaries.trim() == "all" {
        let mut outer = mesh.outer_boundaries(&domains);
        outer.retain(|boundary| !groups.contains(&mesh.boundary_names()[boundary.0].as_str()));
        outer
    } else {
        find_boundaries(mesh, entry, boundaries)?
    };
    if mesh.boundary(&entry.key).is_some() || mesh.domain(&entry.key).is_some() {
        return Err(entry.error("Duplicate name"));
    }
    match mesh.split_boundary(&entry.key, &boundaries, &domains) {
        0 => Err(entry.error("Selected boundaries and domains not adjacent")),
        _ => Ok(()),
    }
}

fn mesh_geometry(
    document: &Document,
    names: &Names,
    (directory, meshes): (&Path, &Meshes),
    notes: &mut Vec<String>,
) -> Result<Mesh, ModelError> {
    let geometry = document
        .section("geometry")
        .ok_or_else(|| ModelError::general("[geometry] missing"))?;
    let kinds = [
        "interval",
        "rectangle",
        "box",
        "step",
        "stl",
        "dxf",
        "msh",
        "foam",
        "shapes",
    ];
    let mut chosen = kinds.iter().filter_map(|kind| geometry.get(kind));
    let shape = chosen.next();
    if let Some(second) = chosen.next() {
        return Err(second.error("Only one shape allowed"));
    }
    let sketch = document.section("sketch");
    let options = document.section("mesh");
    let accuracy = read_accuracy(document)?;
    match (shape, sketch) {
        (None, None) => {
            let message = "[geometry]: \"interval\", \"rectangle\", \"box\", \"step\", \"stl\", \"dxf\", \"msh\", \"foam\", \"shapes\" or [sketch] required";
            Err(ModelError::new(geometry.line, message))
        }
        (Some(_), Some(sketch)) => {
            let message = "[sketch] not compatible with another shape";
            Err(ModelError::new(sketch.line, message))
        }
        (None, Some(section)) => {
            let sketch = build_sketch(section, document, names)?;
            mesh_drawing(
                (&sketch, section.line),
                geometry,
                document,
                names,
                meshes,
                notes,
            )
        }
        (Some(entry), None) if ["msh", "foam"].contains(&entry.key.as_str()) => {
            let path = directory.join(&entry.value);
            let mesh = if entry.key == "foam" {
                let unit = geometry.get("unit").map(|unit| unit.positive(names));
                read_foam(&path, unit.transpose()?.unwrap_or(1.0))
                    .map_err(|error| entry.error(error))?
            } else {
                let data = std::fs::read(&path)
                    .map_err(|error| entry.error(format!("{}: {error}", path.display())))?;
                // The files do not tell their unit.
                let unit = geometry.require("unit")?.positive(names)?;
                read_msh(&data, unit).map_err(|error| entry.error(error))?
            };
            if !is_swept(geometry, document) {
                return Ok(mesh);
            }
            if mesh.dimension() != 2 {
                return Err(entry.error("Extrusion and revolution require a planar mesh"));
            }
            let options = mesh_options(options, names, mesh_diagonal(&mesh), 3, accuracy)?;
            sweep(mesh, geometry, document, names, &options, 1.0)
        }
        (Some(entry), None) if entry.key == "dxf" => {
            let sketch = import_drawing(entry, geometry, document, names, directory)?;
            mesh_drawing(
                (&sketch, entry.line),
                geometry,
                document,
                names,
                meshes,
                notes,
            )
        }
        (Some(entry), None) if entry.key == "shapes" => {
            let solid = build_shapes(entry, document, names, directory, notes)?;
            mesh_part(&solid, document, names, meshes, notes)?.map_err(|error| entry.error(error))
        }
        (Some(entry), None) if ["step", "stl"].contains(&entry.key.as_str()) => {
            if let Some(wrap) = geometry.get("wrap") {
                let width = wrap.positive(names)?;
                let surface = import_surface(entry, geometry, names, directory, width)?;
                return wrap_part(&surface, wrap, width, document, names, notes);
            }
            let solid = import(entry, geometry, names, directory, notes)?;
            mesh_part(&solid, document, names, meshes, notes)?.map_err(|error| match error {
                MeshError::InvalidOptions | MeshError::TooLarge { .. } | MeshError::NoRoom => {
                    entry.error(error)
                }
                _ => entry.error(format!("{error}{WRAP_HINT}")),
            })
        }
        (Some(entry), None) => structured_mesh(entry, options, document, names, notes),
    }
}

/// Whether a planar shape becomes a solid.
fn is_swept(geometry: &Section, document: &Document) -> bool {
    let has_entry = ["extrude", "revolve"].map(|key| geometry.get(key).is_some());
    has_entry.contains(&true) || document.subsections("layer").count() > 0
}

fn mesh_diagonal(mesh: &Mesh) -> f64 {
    let squares = (0..3).map(|axis| {
        let values = mesh.vertices().iter().map(|vertex| vertex[axis]);
        let low = values.clone().fold(f64::INFINITY, f64::min);
        (values.fold(f64::NEG_INFINITY, f64::max) - low).powi(2)
    });
    squares.sum::<f64>().sqrt()
}

/// Meshes a solid with given sizes or with those that suit it.
fn mesh_part(
    solid: &Solid,
    document: &Document,
    names: &Names,
    meshes: &Meshes,
    notes: &mut Vec<String>,
) -> Result<Result<Mesh, MeshError>, ModelError> {
    let accuracy = read_accuracy(document)?;
    let options = mesh_options(
        document.section("mesh"),
        names,
        solid.diagonal(),
        3,
        accuracy,
    )?;
    let pairs = periodic_names(document);
    let Some(accuracy) = accuracy else {
        return Ok(meshes.periodic_solid(solid, &pairs, &options));
    };
    let mut domains: Vec<String> = solid.bodies.iter().map(|body| body.name.clone()).collect();
    if domains.is_empty() {
        domains.push("domain_1".to_owned());
    }
    let demands = Demands::new(document, names, &domains, 3, accuracy);
    let shape = Shape::Solid(solid, &pairs);
    let result = meshes.automatic(shape, &demands.sizing(options));
    Ok(result.map(|(mesh, found)| {
        notes.extend(demands.describe(&found));
        mesh
    }))
}

/// Meshes what a surface encloses that has gaps or parts that cross.
fn wrap_part(
    surface: &LooseSurface,
    entry: &Entry,
    width: f64,
    document: &Document,
    names: &Names,
    notes: &mut Vec<String>,
) -> Result<Mesh, ModelError> {
    let accuracy = read_accuracy(document)?;
    let section = document.section("mesh");
    let mut options = mesh_options(section, names, surface.diagonal(), 3, accuracy)?;
    if let Some(accuracy) = accuracy {
        let demands = Demands::new(document, names, &["domain_1".to_owned()], 3, accuracy);
        options.size = options.size.min(demands.ceiling());
    }
    let mesh = surface.wrapped(width, &options);
    let mesh = mesh.map_err(|error| entry.error(error))?;
    notes.extend(surface.notes(&mesh, width));
    Ok(mesh)
}

/// Meshes a sketch and extrudes or revolves it if asked for.
fn mesh_drawing(
    (sketch, line): (&Sketch, usize),
    geometry: &Section,
    document: &Document,
    names: &Names,
    meshes: &Meshes,
    notes: &mut Vec<String>,
) -> Result<Mesh, ModelError> {
    let is_swept = is_swept(geometry, document);
    let dimension = if is_swept { 3 } else { 2 };
    let diagonal = sketch.geometry().diagonal() * if is_swept { 2.0 } else { 1.0 };
    let accuracy = read_accuracy(document)?;
    let mut options = mesh_options(
        document.section("mesh"),
        names,
        diagonal,
        dimension,
        accuracy,
    )?;
    let failed = |error: MeshError| ModelError::new(line, error.to_string());
    let Some(accuracy) = accuracy else {
        let mesh = mesh_sketch(sketch, &options).map_err(failed)?;
        if is_swept {
            return sweep(mesh, geometry, document, names, &options, 1.0);
        }
        return Ok(mesh);
    };
    let faces = sketch.geometry().faces.iter();
    let domains: Vec<String> = faces.map(|face| face.name.clone()).collect();
    let mut demands = Demands::new(document, names, &domains, dimension, accuracy);
    if is_swept {
        // Layers give domains other names, so that all of them have to be resolved.
        demands.add_all(document, names, &swept_domains(document));
        options.size = options.size.min(demands.ceiling());
    }
    let mut sizing = demands.sizing(options);
    if is_swept {
        // Three tetrahedra for each triangle, and at least that many layers of them.
        sizing.cells /= 3 * demands.across() as usize;
    }
    let result = meshes.automatic(Shape::Sketch(sketch), &sizing);
    let (mesh, found) = result.map_err(failed)?;
    notes.extend(demands.describe(&found));
    if is_swept {
        sweep(mesh, geometry, document, names, &options, demands.across())
    } else {
        Ok(mesh)
    }
}

/// The names that layers give to the domains of a sketch.
fn swept_domains(document: &Document) -> Vec<String> {
    let layers = document.subsections("layer");
    let entries = layers.filter_map(|layer| layer.get("names"));
    let names = entries.flat_map(|entry| crate::formula::split_list(&entry.value));
    names.map(str::to_owned).collect()
}

/// Reads a drawing with the names given in `[drawing.domains]` and
/// `[drawing.boundaries]`.
fn import_drawing(
    entry: &Entry,
    geometry: &Section,
    document: &Document,
    names: &Names,
    directory: &Path,
) -> Result<Sketch, ModelError> {
    let path = directory.join(&entry.value);
    let data = std::fs::read(&path)
        .map_err(|error| entry.error(format!("{}: {error}", path.display())))?;
    let mut selection = Selection::default();
    if let Some(unit) = geometry.get("unit") {
        selection.unit = Some(unit.positive(names)?);
    }
    let section = document.section("drawing");
    if let Some(layers) = section.and_then(|section| section.get("layers")) {
        let layers = crate::formula::split_list(&layers.value);
        selection.layers = layers.into_iter().map(str::to_owned).collect();
    }
    for section in document.subsections("drawing") {
        let target = match section.path[1].as_str() {
            "domains" => &mut selection.domains,
            "boundaries" => &mut selection.boundaries,
            _ => {
                let message = "Valid sections: [drawing.domains], [drawing.boundaries]";
                return Err(ModelError::new(section.line, message));
            }
        };
        for entry in section.all() {
            let position = entry.numbers(names, 2)?;
            target.push((entry.key.clone(), [position[0], position[1]]));
        }
    }
    let mut sketch = read_dxf(&data, &selection).map_err(|error| entry.error(error))?;
    let edges = |sketch: &Sketch, name: &str| -> Vec<usize> {
        let names = sketch.edge_names().iter().enumerate();
        names
            .filter(|(_, other)| *other == name)
            .map(|(i, _)| i)
            .collect()
    };
    for entry in curve_sizes(document)? {
        let size = entry.positive(names)?;
        let edges = edges(&sketch, &entry.key);
        if edges.is_empty() {
            return Err(entry.error("Curve not found in drawing"));
        }
        for edge in edges {
            sketch.refine(edge, size);
        }
    }
    // Other names are boundaries of a solid or reported later.
    for pair in periodic_curves(document) {
        let [first, second] = pair.map(|name| edges(&sketch, name));
        if !first.is_empty() && !second.is_empty() {
            sketch.repeat(&first, &second);
        }
    }
    for (pair, center) in sector_curves(document, names) {
        let [first, second] = pair.map(|name| edges(&sketch, name));
        if !first.is_empty() && !second.is_empty() {
            sketch.repeat_turned(&first, &second, center);
        }
    }
    Ok(sketch)
}

/// Mesh sizes for curves.
fn curve_sizes(document: &Document) -> Result<Vec<&Entry>, ModelError> {
    let mut entries = Vec::new();
    for section in document.subsections("mesh") {
        match section.path[1].as_str() {
            "curves" => entries.extend(section.all()),
            "layers" => {}
            _ => {
                let message = "Valid sections: [mesh.curves], [mesh.layers], [mesh.gas]";
                return Err(ModelError::new(section.line, message));
            }
        }
    }
    Ok(entries)
}

fn mesh_options(
    section: Option<&Section>,
    names: &Names,
    diagonal: f64,
    dimension: usize,
    accuracy: Option<Accuracy>,
) -> Result<MeshOptions, ModelError> {
    let accuracy = accuracy.unwrap_or_default();
    let mut options = MeshOptions::with_size(accuracy.size(diagonal, dimension));
    options.max_angle = accuracy.choose([0.6, 0.4, 0.25]);
    let Some(section) = section else {
        return Ok(options);
    };
    for (key, target) in [
        ("size", &mut options.size),
        ("growth", &mut options.growth),
        ("max_angle", &mut options.max_angle),
    ] {
        if let Some(entry) = section.get(key) {
            *target = entry.positive(names)?;
        }
    }
    Ok(options)
}

/// Whether areas and volumes of something with a length remain finite and nonzero.
fn is_representable(length: f64) -> bool {
    (1e-60..1e60).contains(&length)
}

/// Turns the mesh of a sketch into one of a solid.
fn sweep(
    base: Mesh,
    geometry: &Section,
    document: &Document,
    names: &Names,
    options: &MeshOptions,
    across: f64,
) -> Result<Mesh, ModelError> {
    let divisions = |entry: Option<&Entry>, default: f64| match entry {
        Some(entry) => entry.count(names),
        None => Ok((default - 1e-9).ceil().max(across) as usize),
    };
    // Each triangle becomes three tetrahedra in every division.
    let check = |count: usize| match 3.0 * base.cell_count() as f64 * count as f64 {
        cells if cells > MOST_CELLS as f64 => {
            let error = MeshError::too_large(0.0);
            Err(ModelError::new(geometry.line, error.to_string()))
        }
        _ => Ok(()),
    };
    let layers: Vec<&Section> = document.subsections("layer").collect();
    let number = geometry.get("divisions");
    if let Some(entry) = geometry.get("revolve") {
        let other = geometry.get("extrude").map(|entry| entry.line);
        if let Some(line) = other.or(layers.first().map(|section| section.line)) {
            let message = "\"extrude\" and \"revolve\" are mutually exclusive";
            return Err(ModelError::new(line, message));
        }
        let angle = entry.positive(names)?;
        if angle > 360.0 {
            return Err(entry.error("Maximum angle: 360°"));
        }
        let radii = base.vertices().iter().map(|point| point[0]);
        let largest = radii.clone().fold(0.0, f64::max);
        if radii.fold(f64::INFINITY, f64::min) < -1e-9 * largest {
            return Err(entry.error("Revolution requires x ≥ 0 for all sketch points"));
        }
        let angle = angle.to_radians();
        let default = (angle / options.max_angle).max(angle * largest / options.size);
        let count = divisions(number, default)?;
        if angle / count as f64 > 2.2 {
            return Err(entry.error("Number of divisions too low"));
        }
        check(count)?;
        return Ok(revolve(&base, angle, count));
    }
    let same = || base.domain_names().iter().cloned().map(Some);
    if let Some(entry) = geometry.get("extrude") {
        if let Some(section) = layers.first() {
            let message = "\"extrude\" and layers are mutually exclusive";
            return Err(ModelError::new(section.line, message));
        }
        let ends = ["bottom", "top"];
        if let Some(name) = ends.iter().find(|name| base.boundary(name).is_some()) {
            let message = format!("Curve name \"{name}\" reserved for end faces");
            return Err(entry.error(message));
        }
        let thickness = entry.positive(names)?;
        let layer = Layer {
            name: None,
            thickness,
            divisions: divisions(number, thickness / options.size)?,
            domains: same().collect(),
        };
        check(layer.divisions)?;
        return Ok(extrude(&base, &[layer]));
    }
    let layers = layers.into_iter().map(|section| {
        let thickness = section.require("thickness")?.positive(names)?;
        let mut domains: Vec<Option<String>> = same().collect();
        let selection = section.get("domains");
        if let Some(entry) = selection {
            domains.fill(None);
            for name in crate::formula::split_list(&entry.value) {
                let id = base.domain(name);
                let id =
                    id.ok_or_else(|| entry.error(unknown("domain", name, base.domain_names())))?;
                domains[id.0] = Some(name.to_owned());
            }
        }
        if let Some(entry) = section.get("names") {
            // In the order of the selection, or of the sketch.
            let selected: Vec<usize> = match selection {
                Some(entry) => crate::formula::split_list(&entry.value)
                    .into_iter()
                    .filter_map(|name| Some(base.domain(name)?.0))
                    .collect(),
                None => (0..domains.len()).collect(),
            };
            let mut new = crate::formula::split_list(&entry.value);
            if new.len() == 1 {
                // The whole layer is one domain.
                new = vec![new[0]; selected.len()];
            }
            if new.len() != selected.len() {
                let message = format!("{} domain names required", selected.len());
                return Err(entry.error(message));
            }
            for (index, name) in selected.into_iter().zip(new) {
                domains[index] = Some(name.to_owned());
            }
        }
        Ok(Layer {
            name: Some(section.path[1].clone()),
            thickness,
            divisions: divisions(section.get("divisions"), thickness / options.size)?,
            domains,
        })
    });
    let layers = layers.collect::<Result<Vec<_>, _>>()?;
    check(layers.iter().map(|layer| layer.divisions).sum())?;
    Ok(extrude(&base, &layers))
}

fn structured_mesh(
    entry: &Entry,
    options: Option<&Section>,
    document: &Document,
    names: &Names,
    notes: &mut Vec<String>,
) -> Result<Mesh, ModelError> {
    let dimension = match entry.key.as_str() {
        "interval" => 1,
        "rectangle" => 2,
        _ => 3,
    };
    let limits = entry.numbers(names, 2 * dimension)?;
    let (low, high) = limits.split_at(dimension);
    if low.iter().zip(high).any(|(a, b)| a >= b) {
        return Err(entry.error("Minimum corner required before maximum corner"));
    }
    if low.iter().zip(high).any(|(a, b)| !is_representable(b - a)) {
        return Err(entry.error("Size out of range"));
    }
    let divisions = options.and_then(|options| options.get("divisions"));
    let grid: Vec<Vec<f64>> = match divisions {
        Some(divisions) => {
            let counts = divisions.numbers(names, dimension)?;
            if counts
                .iter()
                .any(|n| *n < 1.0 || n.fract() != 0.0 || *n >= 1e6)
            {
                return Err(divisions.error("Positive integers required"));
            }
            let limits = low.iter().zip(high).zip(counts);
            limits
                .map(|((low, high), count)| {
                    let position = |i: usize| low + (high - low) * i as f64 / count;
                    (0..=count as usize).map(position).collect()
                })
                .collect()
        }
        None => fitting_grid(low, high, options, document, names, notes)?,
    };
    let counts: Vec<usize> = grid.iter().map(|positions| positions.len() - 1).collect();
    let share = [1.0, 2.0, 6.0][dimension - 1];
    if share * counts.iter().map(|&n| n as f64).product::<f64>() > MOST_CELLS as f64 {
        let place = divisions.unwrap_or(entry);
        return Err(place.error("Mesh too large"));
    }
    let ends = |axis: usize| counts[axis] as f64;
    let mesh = match dimension {
        1 => interval_mesh(0.0, ends(0), counts[0]),
        2 => rectangle_mesh([0.0; 2], [0, 1].map(ends), [counts[0], counts[1]]),
        _ => box_mesh([0, 1, 2].map(ends), [counts[0], counts[1], counts[2]]),
    };
    let mesh = mesh.with_positions(|vertex| {
        [0, 1, 2].map(|axis| {
            let positions = grid.get(axis);
            positions.map_or(0.0, |positions| positions[vertex[axis].round() as usize])
        })
    });
    divide(mesh, document, names)
}

/// Positions of grid lines for a size of the cells, with some at the sides of all blocks.
fn fitting_grid(
    low: &[f64],
    high: &[f64],
    options: Option<&Section>,
    document: &Document,
    names: &Names,
    notes: &mut Vec<String>,
) -> Result<Vec<Vec<f64>>, ModelError> {
    let dimension = low.len();
    let sizes = low.iter().zip(high).map(|(low, high)| high - low);
    let diagonal = sizes.map(|size| size * size).sum::<f64>().sqrt();
    let mut corners: Vec<Vec<f64>> = (0..dimension).map(|i| vec![low[i], high[i]]).collect();
    if let Some(section) = document.section("domains") {
        for entry in section.all() {
            let limits = entry.numbers(names, 2 * dimension)?;
            for (index, position) in limits.into_iter().enumerate() {
                let axis = index % dimension;
                if low[axis] < position && position < high[axis] {
                    corners[axis].push(position);
                }
            }
        }
    }
    for corners in &mut corners {
        corners.sort_by(f64::total_cmp);
        corners.dedup_by(|a, b| (*a - *b).abs() < 1e-9 * diagonal);
    }
    let count = |pair: &[f64], size: f64, across: f64| {
        ((pair[1] - pair[0]) / size - 1e-9).ceil().max(across)
    };
    // Every block of the grid has one, two or six cells.
    let cells = |size: f64, across: f64| {
        let counts = corners.iter().map(|corners| {
            let parts = corners.windows(2);
            parts.map(|pair| count(pair, size, across)).sum::<f64>()
        });
        counts.product::<f64>() * [1.0, 2.0, 6.0][dimension - 1]
    };
    let build = |size: f64, across: f64| -> Vec<Vec<f64>> {
        let grid = corners.iter().map(|corners| {
            let mut positions = vec![corners[0]];
            for pair in corners.windows(2) {
                let length = pair[1] - pair[0];
                let count = count(pair, size, across);
                let position = |i: usize| pair[0] + length * i as f64 / count;
                positions.extend((1..=count as usize).map(position));
            }
            positions
        });
        grid.collect()
    };
    if let Some(entry) = options.and_then(|options| options.get("size")) {
        let size = entry.positive(names)?;
        if cells(size, 1.0) > MOST_CELLS as f64 {
            return Err(entry.error(MeshError::too_large(0.0)));
        }
        return Ok(build(size, 1.0));
    }
    let accuracy = read_accuracy(document)?.unwrap_or_default();
    let mut domains = vec!["rest".to_owned()];
    if let Some(section) = document.section("domains") {
        domains.extend(section.all().map(|entry| entry.key.clone()));
    }
    let demands = Demands::new(document, names, &domains, dimension, accuracy);
    let mut size = accuracy.size(diagonal, dimension);
    if demands.ceiling() < size {
        size = demands.ceiling().max(1e-12 * diagonal);
        notes.push(format!("All domains: {size:.3e} m, wavelength"));
    }
    let limit = accuracy.cells(dimension) as f64;
    let smallest = size;
    while cells(size, demands.across()) > limit && size < diagonal {
        size *= 1.1;
    }
    if size > smallest {
        notes.push(format!(
            "All domains: {size:.3e} m, limited by number of cells"
        ));
    }
    Ok(build(size, demands.across()))
}

/// Assigns the cells of a structured mesh to the blocks in the section `[domains]`.
fn divide(mesh: Mesh, document: &Document, names: &Names) -> Result<Mesh, ModelError> {
    let Some(section) = document.section("domains") else {
        return Ok(mesh);
    };
    let dimension = mesh.dimension();
    let mut domain_names = vec!["rest".to_owned()];
    let mut domains = vec![0; mesh.cell_count()];
    for entry in section.all() {
        let limits = entry.numbers(names, 2 * dimension)?;
        let (low, high) = limits.split_at(dimension);
        let index = domain_names.len();
        domain_names.push(entry.key.clone());
        let mut measure = 0.0;
        for (cell, domain) in domains.iter_mut().enumerate() {
            let points = mesh.cell_points(cell);
            let is_inside = (0..dimension).all(|axis| {
                let corners = &points[..=dimension];
                let center = corners.iter().map(|p| p[axis]).sum::<f64>() / corners.len() as f64;
                low[axis] < center && center < high[axis]
            });
            if is_inside {
                if *domain != 0 {
                    return Err(entry.error("Overlap with another domain"));
                }
                *domain = index;
                measure += mesh.cell_measure(cell);
            }
        }
        let expected: f64 = low.iter().zip(high).map(|(a, b)| b - a).product();
        if measure == 0.0 || (measure - expected).abs() > 1e-6 * expected {
            return Err(entry.error("Block not aligned with mesh divisions"));
        }
    }
    if !domains.contains(&0) {
        // The blocks cover everything.
        domain_names.remove(0);
        for domain in &mut domains {
            *domain -= 1;
        }
    }
    if let Some(unused) = (0..domain_names.len()).find(|index| !domains.contains(index)) {
        let message = format!("Domain \"{}\" empty", domain_names[unused]);
        return Err(ModelError::new(section.line, message));
    }
    Ok(mesh.with_domains(domain_names, &domains).with_interfaces())
}

/// The points and curves drawn so far.
#[derive(Default)]
struct Drawing {
    sketch: Sketch,
    points: HashMap<String, usize>,
    chains: HashMap<String, Chain>,
}

impl Drawing {
    fn point(&self, entry: &Entry, name: &str) -> Result<usize, ModelError> {
        let name = name.trim();
        let index = self.points.get(name);
        index
            .copied()
            .ok_or_else(|| entry.error(format!("Unknown point \"{name}\"")))
    }

    fn position(&self, point: usize) -> [f64; 2] {
        let [x, y, _] = self.sketch.geometry().vertices[point];
        [x, y]
    }

    fn add_line(&mut self, entry: &Entry, points: &str) -> Result<(), ModelError> {
        let points = points
            .split(',')
            .map(|name| self.point(entry, name))
            .collect::<Result<Vec<_>, _>>()?;
        if points.len() < 2 || points.windows(2).any(|w| w[0] == w[1]) {
            return Err(entry.error("Line requires at least two different points"));
        }
        let edges = points
            .windows(2)
            .map(|w| self.sketch.line(&entry.key, w[0], w[1]))
            .collect();
        self.add_chain(entry, edges, [points[0], points[points.len() - 1]]);
        Ok(())
    }

    fn add_arc(&mut self, entry: &Entry, points: &str) -> Result<(), ModelError> {
        let points = points
            .split(',')
            .map(|name| self.point(entry, name))
            .collect::<Result<Vec<_>, _>>()?;
        let [center, start, end] = points[..] else {
            return Err(entry.error("Arc requires center, start and end point"));
        };
        let [c, a, b] = [center, start, end].map(|p| self.position(p));
        let radius = |p: [f64; 2]| (p[0] - c[0]).hypot(p[1] - c[1]);
        if start == end
            || !is_representable(radius(a))
            || (radius(a) - radius(b)).abs() >= 1e-9 * radius(a)
        {
            let message =
                "Arc start and end must be different points at equal distance from the center";
            return Err(entry.error(message));
        }
        let edge = self.sketch.arc(&entry.key, c, start, end);
        self.add_chain(entry, vec![edge], [start, end]);
        Ok(())
    }

    fn add_chain(&mut self, entry: &Entry, edges: Vec<usize>, ends: [usize; 2]) {
        self.chains.insert(entry.key.clone(), Chain { edges, ends });
    }

    /// Adds a domain given by loops, which are separated by semicolons.
    fn add_domain(&mut self, entry: &Entry, loops: &str) -> Result<(), ModelError> {
        let loops = loops
            .split(';')
            .map(|names| self.connect(entry, names))
            .collect::<Result<Vec<_>, _>>()?;
        let loops: Vec<&[usize]> = loops.iter().map(Vec::as_slice).collect();
        self.sketch.domain(&entry.key, &loops);
        Ok(())
    }

    /// The edges of a loop, with chains reversed where needed.
    fn connect(&self, entry: &Entry, names: &str) -> Result<Vec<usize>, ModelError> {
        let chains = names
            .split(',')
            .map(|name| {
                let name = name.trim();
                let chain = self.chains.get(name);
                chain.ok_or_else(|| entry.error(format!("Unknown curve \"{name}\"")))
            })
            .collect::<Result<Vec<&Chain>, _>>()?;
        // Each curve continues where the one before ends, in any order and direction.
        for first_end in [0, 1] {
            let mut rest = chains.clone();
            let first = rest.remove(0);
            let start = first.ends[first_end];
            let mut position = first.ends[1 - first_end];
            let mut edges = first.edges.clone();
            if first_end == 1 {
                edges.reverse();
            }
            while let Some(index) = rest.iter().position(|chain| chain.ends.contains(&position)) {
                let chain = rest.remove(index);
                if chain.ends[0] == position {
                    position = chain.ends[1];
                    edges.extend(&chain.edges);
                } else {
                    position = chain.ends[0];
                    edges.extend(chain.edges.iter().rev());
                }
            }
            if rest.is_empty() && position == start {
                return Ok(edges);
            }
        }
        let message = format!("\"{}\": curves do not form a closed loop", names.trim());
        Err(entry.error(message))
    }
}

/// The content of a drawing file, whether it can be meshed or not.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct ImportedDrawing {
    /// Chains of points with their layers.
    pub curves: Vec<(String, Vec<[f64; 2]>)>,
    /// Named points that select domains and boundaries.
    pub domains: Vec<(String, [f64; 2])>,
    pub boundaries: Vec<(String, [f64; 2])>,
}

/// Reads the drawing file of a model, also if there are mistakes elsewhere.
pub fn read_drawing(text: &str, directory: &Path) -> Option<ImportedDrawing> {
    let document = Document::parse(text).ok()?;
    let geometry = document.section("geometry")?;
    let data = std::fs::read(directory.join(&geometry.get("dxf")?.value)).ok()?;
    let names = crate::setup::read_valid_parameters(&document);
    let unit = geometry.get("unit");
    let unit = unit.and_then(|unit| unit.positive(&names).ok());
    // Without a unit, at least the shape is right.
    let chains = read_chains(&data, unit).or_else(|_| read_chains(&data, Some(1.0)));
    let points = |kind: &str| {
        let sections = document.subsections("drawing");
        let sections = sections.filter(|section| section.path[1] == kind);
        let entries = sections.flat_map(Section::all);
        let point = |entry: &Entry| {
            let position = entry.numbers(&names, 2).ok()?;
            Some((entry.key.clone(), [position[0], position[1]]))
        };
        entries.filter_map(point).collect()
    };
    Some(ImportedDrawing {
        curves: chains
            .ok()?
            .into_iter()
            .map(|chain| (chain.layer, chain.points))
            .collect(),
        domains: points("domains"),
        boundaries: points("boundaries"),
    })
}

/// What an entry of a sketch draws.
#[derive(Clone, Debug, PartialEq)]
pub enum Outline {
    Point([f64; 2]),
    Line(Vec<[f64; 2]>),
    /// Center, start and end, counterclockwise.
    Arc([[f64; 2]; 3]),
    Circle([f64; 2], f64),
    /// Names of the curves of each loop.
    Domain(Vec<Vec<String>>),
}

/// Reads as much of a sketch as possible, also from a model with mistakes elsewhere.
/// Returns the names of its entries with what they draw.
pub fn read_outlines(text: &str) -> Vec<(String, Outline)> {
    let Ok(document) = Document::parse(text) else {
        return Vec::new();
    };
    let names = crate::setup::read_valid_parameters(&document);
    let Some(section) = document.section("sketch") else {
        return Vec::new();
    };
    let words = |entry: &Entry| -> (String, String) {
        let parts = entry.value.split_once(char::is_whitespace);
        let (kind, rest) = parts.unwrap_or((&entry.value, ""));
        (kind.to_owned(), rest.to_owned())
    };
    let numbers = |text: &str| -> Option<Vec<f64>> {
        let values = crate::formula::split_list(text).into_iter();
        values
            .map(|text| crate::formula::constant(&crate::formula::parse(text, &names).ok()?))
            .collect()
    };
    let mut points: HashMap<&str, [f64; 2]> = HashMap::new();
    for entry in &section.entries {
        let (kind, rest) = words(entry);
        if kind == "point"
            && let Some([x, y]) = numbers(&rest).as_deref()
        {
            points.insert(&entry.key, [*x, *y]);
        }
    }
    let positions = |rest: &str| -> Option<Vec<[f64; 2]>> {
        let names = rest.split(',').map(str::trim);
        names.map(|name| points.get(name).copied()).collect()
    };
    let outline = |entry: &Entry| {
        let (kind, rest) = words(entry);
        match kind.as_str() {
            "point" => points.get(entry.key.as_str()).copied().map(Outline::Point),
            "line" => positions(&rest).map(Outline::Line),
            "arc" => {
                let points = positions(&rest)?;
                points.try_into().ok().map(Outline::Arc)
            }
            "circle" => match numbers(&rest)?[..] {
                [x, y, radius] => Some(Outline::Circle([x, y], radius)),
                _ => None,
            },
            "domain" => {
                let names = |text: &str| {
                    let names = text.split(',').map(|name| name.trim().to_owned());
                    names.collect()
                };
                Some(Outline::Domain(rest.split(';').map(names).collect()))
            }
            _ => None,
        }
    };
    let entries = section.entries.iter();
    entries
        .filter_map(|entry| Some((entry.key.clone(), outline(entry)?)))
        .collect()
}

fn build_sketch(
    section: &Section,
    document: &Document,
    names: &Names,
) -> Result<Sketch, ModelError> {
    let mut drawing = Drawing::default();
    // The order of the entries does not matter.
    let mut entries: Vec<&Entry> = section.all().collect();
    entries.sort_by_key(|entry| match entry.value.split_whitespace().next() {
        Some("point") => 0,
        Some("domain") => 2,
        _ => 1,
    });
    for entry in entries {
        let (kind, rest) = entry
            .value
            .split_once(char::is_whitespace)
            .unwrap_or((&entry.value, ""));
        let numbers = |count| {
            crate::formula::split_list(rest)
                .into_iter()
                .map(|text| {
                    crate::formula::parse(text, names)
                        .map_err(|message| entry.error(message))
                        .and_then(|value| {
                            crate::formula::constant(&value)
                                .ok_or_else(|| entry.error("Constant numbers required"))
                        })
                })
                .collect::<Result<Vec<f64>, _>>()
                .and_then(|values| {
                    if values.len() == count {
                        Ok(values)
                    } else {
                        Err(entry.error(format!("{kind}: {count} numbers required")))
                    }
                })
        };
        match kind {
            "point" => {
                let position = numbers(2)?;
                let point = drawing.sketch.point(position[0], position[1]);
                drawing.points.insert(entry.key.clone(), point);
            }
            "line" => drawing.add_line(entry, rest)?,
            "arc" => drawing.add_arc(entry, rest)?,
            "circle" => {
                let values = numbers(3)?;
                if values[2] <= 0.0 {
                    return Err(entry.error("Positive radius required"));
                }
                let is_exact = |x: f64| ((x + values[2] - x) / values[2] - 1.0).abs() < 1e-9;
                if !is_representable(values[2]) || !is_exact(values[0]) {
                    return Err(entry.error("Radius out of range"));
                }
                let edge = drawing
                    .sketch
                    .circle(&entry.key, [values[0], values[1]], values[2]);
                let start = drawing.sketch.geometry().edges[edge].vertices[0];
                drawing.add_chain(entry, vec![edge], [start, start]);
            }
            "domain" => drawing.add_domain(entry, rest)?,
            _ => {
                let message = "Valid types: \"point\", \"line\", \"arc\", \"circle\", \"domain\"";
                return Err(entry.error(message));
            }
        }
    }
    if drawing.sketch.geometry().faces.is_empty() {
        return Err(ModelError::new(section.line, "No domain in sketch"));
    }
    for entry in curve_sizes(document)? {
        let size = entry.positive(names)?;
        let chain = drawing
            .chains
            .get(&entry.key)
            .ok_or_else(|| entry.error("Curve not found in sketch"))?;
        for &edge in &chain.edges {
            drawing.sketch.refine(edge, size);
        }
    }
    // Other names are boundaries of a solid or reported later.
    for [first, second] in periodic_curves(document) {
        if let Some(first) = drawing.chains.get(first)
            && let Some(second) = drawing.chains.get(second)
        {
            drawing.sketch.repeat(&first.edges, &second.edges);
        }
    }
    for ([first, second], center) in sector_curves(document, names) {
        if let Some(first) = drawing.chains.get(first)
            && let Some(second) = drawing.chains.get(second)
        {
            let (first, second) = (&first.edges, &second.edges);
            drawing.sketch.repeat_turned(first, second, center);
        }
    }
    Ok(drawing.sketch)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn regular_meshes_fit_blocks() {
        let text = "[parameters]\nh = 0.3\n[geometry]\nbox = -1, 0, 1, 1, 1, 2\n\
             [mesh]\nsize = 0.4\n[domains]\nchip = 0, 0, 1, 0.1, h, 1.1";
        let document = Document::parse(text).unwrap();
        let names = crate::setup::read_parameters(&document, &[]).unwrap();
        let mesh = build_mesh(
            &document,
            &names,
            (Path::new(""), &Meshes::default()),
            &mut Vec::new(),
        )
        .unwrap();
        // 3 + 1 + 3, 1 + 2 and 1 + 3 blocks with 6 cells each
        assert_eq!(mesh.cell_count(), 6 * 7 * 3 * 4);
        assert_eq!(mesh.domain_names(), ["rest", "chip"]);
        assert_eq!(mesh.vertices()[0], [-1.0, 0.0, 1.0]);
        let id = mesh.boundary("z_max").unwrap();
        assert!((mesh.boundary_measure(id) - 2.0).abs() < 1e-12);
    }

    #[test]
    fn sketches_with_mistakes_are_drawn() {
        let text = "[parameters]\nwrong = 1 +\nw = 2\n[sketch]\nedge = line a, b\n\
             half = domain edge, rim\na = point 0, w\nb = point 0, -w/2\nc = point q, 0\n\
             rim = arc a, b, c\nhole = circle 0, 1, w";
        let outlines = read_outlines(text);
        let names: Vec<&str> = outlines.iter().map(|(name, _)| name.as_str()).collect();
        assert_eq!(names, ["edge", "half", "a", "b", "hole"]);
        assert_eq!(outlines[0].1, Outline::Line(vec![[0.0, 2.0], [0.0, -1.0]]));
        assert_eq!(outlines[4].1, Outline::Circle([0.0, 1.0], 2.0));
    }
}
