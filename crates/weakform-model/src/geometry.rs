//! Geometry and mesh of a model.

use std::collections::HashMap;
use std::path::Path;

use weakform_dxf::{Selection, read_dxf};
use weakform_geometry::Sketch;
use weakform_mesh::{
    BoundaryId, BoundaryLayers, Layer, Mesh, MeshOptions, box_mesh, extrude, interval_mesh,
    mesh_periodic_solid, mesh_sketch, rectangle_mesh, revolve,
};
use weakform_msh::read_msh;

use crate::ModelError;
use crate::document::{Document, Entry, Section};
use crate::formula::Names;
use crate::periodic::{periodic_curves, periodic_names, periodic_pairs};
use crate::setup::unknown;
use crate::shapes::{build_shapes, import};

/// Edges of a sketch that are drawn by one entry, connected in order.
struct Chain {
    edges: Vec<usize>,
    /// First and last point.
    ends: [usize; 2],
}

pub(crate) fn build_mesh(
    document: &Document,
    names: &Names,
    directory: &Path,
) -> Result<Mesh, ModelError> {
    let mut mesh = mesh_geometry(document, names, directory)?;
    if let Some(section) = document.section("boundaries") {
        for entry in section.all() {
            name_part(&mut mesh, entry)?;
        }
    }
    // Layers have to continue as well.
    mesh.connect(&periodic_pairs(document, &mesh));
    let mut sections = document.subsections("mesh");
    if let Some(section) = sections.find(|section| section.path[1] == "layers") {
        mesh = add_layers(&mesh, section, names)?;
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
        return Err(entry.error("needs a shape in three dimensions"));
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
            return Err(entry.error("cannot be combined with \"first\""));
        }
        (Some(entry), None) => entry.positive(names)?,
        (None, Some(entry)) => entry.positive(names)? / heights.iter().sum::<f64>(),
        (None, None) => {
            let message = "needs an entry \"first\" or \"thickness\"";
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
fn name_part(mesh: &mut Mesh, entry: &Entry) -> Result<(), ModelError> {
    let (boundaries, domains) = entry
        .value
        .split_once(" of ")
        .ok_or_else(|| entry.error("expected boundaries and domains, such as \"top of chip\""))?;
    let boundaries = find_boundaries(mesh, entry, boundaries)?;
    let domains = crate::formula::split_list(domains).into_iter().map(|name| {
        let id = mesh.domain(name);
        id.ok_or_else(|| entry.error(unknown("domain", name, mesh.domain_names())))
    });
    let domains = domains.collect::<Result<Vec<_>, _>>()?;
    if mesh.boundary(&entry.key).is_some() || mesh.domain(&entry.key).is_some() {
        return Err(entry.error("this name exists already"));
    }
    match mesh.split_boundary(&entry.key, &boundaries, &domains) {
        [0, _] => Err(entry.error("these boundaries and domains do not touch")),
        [_, 0] => Err(entry.error("this is all of the boundary, which has a name already")),
        _ => Ok(()),
    }
}

fn mesh_geometry(document: &Document, names: &Names, directory: &Path) -> Result<Mesh, ModelError> {
    let geometry = document
        .section("geometry")
        .ok_or_else(|| ModelError::general("the section [geometry] is missing"))?;
    let kinds = [
        "interval",
        "rectangle",
        "box",
        "step",
        "stl",
        "dxf",
        "msh",
        "shapes",
    ];
    let mut chosen = kinds.iter().filter_map(|kind| geometry.get(kind));
    let shape = chosen.next();
    if let Some(second) = chosen.next() {
        return Err(second.error("only one shape is possible"));
    }
    let sketch = document.section("sketch");
    let options = document.section("mesh");
    match (shape, sketch) {
        (None, None) => {
            let message = "[geometry] needs one of \"interval\", \"rectangle\", \"box\", \
                           \"step\", \"stl\", \"dxf\", \"msh\" and \"shapes\", or a section [sketch]";
            Err(ModelError::new(geometry.line, message))
        }
        (Some(_), Some(sketch)) => {
            let message = "a [sketch] cannot be combined with another shape";
            Err(ModelError::new(sketch.line, message))
        }
        (None, Some(section)) => {
            let sketch = build_sketch(section, document, names)?;
            mesh_drawing(&sketch, section.line, geometry, document, names)
        }
        (Some(entry), None) if entry.key == "msh" => {
            let path = directory.join(&entry.value);
            let data = std::fs::read(&path)
                .map_err(|error| entry.error(format!("{}: {error}", path.display())))?;
            // The files do not tell their unit.
            let unit = geometry.require("unit")?.positive(names)?;
            let mesh = read_msh(&data, unit).map_err(|error| entry.error(error))?;
            if !is_swept(geometry, document) {
                return Ok(mesh);
            }
            if mesh.dimension() != 2 {
                return Err(entry.error("only planar meshes can be extruded or revolved"));
            }
            let options = mesh_options(options, names, mesh_diagonal(&mesh))?;
            sweep(mesh, geometry, document, names, &options)
        }
        (Some(entry), None) if entry.key == "dxf" => {
            let sketch = import_drawing(entry, geometry, document, names, directory)?;
            mesh_drawing(&sketch, entry.line, geometry, document, names)
        }
        (Some(entry), None) if entry.key == "shapes" => {
            let solid = build_shapes(entry, document, names, directory)?;
            let options = mesh_options(options, names, solid.diagonal())?;
            mesh_periodic_solid(&solid, &periodic_names(document), &options)
                .map_err(|error| entry.error(error))
        }
        (Some(entry), None) if ["step", "stl"].contains(&entry.key.as_str()) => {
            let solid = import(entry, geometry, names, directory)?;
            let options = mesh_options(options, names, solid.diagonal())?;
            mesh_periodic_solid(&solid, &periodic_names(document), &options)
                .map_err(|error| entry.error(error))
        }
        (Some(entry), None) => structured_mesh(entry, options, document, names),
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

/// Meshes a sketch and extrudes or revolves it if asked for.
fn mesh_drawing(
    sketch: &Sketch,
    line: usize,
    geometry: &Section,
    document: &Document,
    names: &Names,
) -> Result<Mesh, ModelError> {
    let is_swept = is_swept(geometry, document);
    let diagonal = sketch.geometry().diagonal() * if is_swept { 2.0 } else { 1.0 };
    let options = mesh_options(document.section("mesh"), names, diagonal)?;
    let mesh =
        mesh_sketch(sketch, &options).map_err(|error| ModelError::new(line, error.to_string()))?;
    if is_swept {
        sweep(mesh, geometry, document, names, &options)
    } else {
        Ok(mesh)
    }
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
                let message = "only [drawing.domains] and [drawing.boundaries] are possible";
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
            return Err(entry.error("there is no such curve in the drawing"));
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
                let message = "only [mesh.curves] and [mesh.layers] are possible here";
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
) -> Result<MeshOptions, ModelError> {
    let mut options = MeshOptions::with_size(diagonal / 30.0);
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

/// Turns the mesh of a sketch into one of a solid.
fn sweep(
    base: Mesh,
    geometry: &Section,
    document: &Document,
    names: &Names,
    options: &MeshOptions,
) -> Result<Mesh, ModelError> {
    let divisions = |entry: Option<&Entry>, default: f64| match entry {
        Some(entry) => entry.count(names),
        None => Ok((default - 1e-9).ceil().max(1.0) as usize),
    };
    let layers: Vec<&Section> = document.subsections("layer").collect();
    let number = geometry.get("divisions");
    if let Some(entry) = geometry.get("revolve") {
        let other = geometry.get("extrude").map(|entry| entry.line);
        if let Some(line) = other.or(layers.first().map(|section| section.line)) {
            let message = "a sketch can be either extruded or revolved";
            return Err(ModelError::new(line, message));
        }
        let angle = entry.positive(names)?;
        if angle > 360.0 {
            return Err(entry.error("must be an angle of up to 360 degrees"));
        }
        let radii = base.vertices().iter().map(|point| point[0]);
        let largest = radii.clone().fold(0.0, f64::max);
        if radii.fold(f64::INFINITY, f64::min) < -1e-9 * largest {
            return Err(entry.error("the sketch must not have points with a negative x"));
        }
        let angle = angle.to_radians();
        let default = (angle / options.max_angle).max(angle * largest / options.size);
        let count = divisions(number, default)?;
        if angle / count as f64 > 2.2 {
            return Err(entry.error("needs more divisions"));
        }
        return Ok(revolve(&base, angle, count));
    }
    let same = || base.domain_names().iter().cloned().map(Some);
    if let Some(entry) = geometry.get("extrude") {
        if let Some(section) = layers.first() {
            let message = "use either \"extrude\" or layers";
            return Err(ModelError::new(section.line, message));
        }
        let ends = ["bottom", "top"];
        if let Some(name) = ends.iter().find(|name| base.boundary(name).is_some()) {
            let message =
                format!("the ends are called \"bottom\" and \"top\"; rename the curve \"{name}\"");
            return Err(entry.error(message));
        }
        let thickness = entry.positive(names)?;
        let layer = Layer {
            name: None,
            thickness,
            divisions: divisions(number, thickness / options.size)?,
            domains: same().collect(),
        };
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
                let message = format!("expected {} names for the domains", selected.len());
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
    Ok(extrude(&base, &layers))
}

fn structured_mesh(
    entry: &Entry,
    options: Option<&Section>,
    document: &Document,
    names: &Names,
) -> Result<Mesh, ModelError> {
    let dimension = match entry.key.as_str() {
        "interval" => 1,
        "rectangle" => 2,
        _ => 3,
    };
    let limits = entry.numbers(names, 2 * dimension)?;
    let (low, high) = limits.split_at(dimension);
    if low.iter().zip(high).any(|(a, b)| a >= b) {
        return Err(entry.error("expected the lowest corner followed by the highest"));
    }
    let options = options
        .ok_or_else(|| entry.error("the section [mesh] with an entry \"divisions\" is missing"))?;
    let divisions = options.require("divisions")?;
    let counts: Vec<usize> = divisions
        .numbers(names, dimension)?
        .into_iter()
        .map(|n| {
            if n >= 1.0 && n.fract() == 0.0 && n < 1e6 {
                Ok(n as usize)
            } else {
                Err(divisions.error("must be positive whole numbers"))
            }
        })
        .collect::<Result<_, _>>()?;
    if counts.iter().map(|&n| n as f64).product::<f64>() > 1e8 {
        return Err(divisions.error("the mesh would be too large"));
    }
    let mesh = match dimension {
        1 => interval_mesh(low[0], high[0], counts[0]),
        2 => rectangle_mesh([low[0], low[1]], [high[0], high[1]], [counts[0], counts[1]]),
        _ => {
            if low.iter().any(|&x| x != 0.0) {
                return Err(entry.error("a box must start at 0, 0, 0"));
            }
            box_mesh(
                [high[0], high[1], high[2]],
                [counts[0], counts[1], counts[2]],
            )
        }
    };
    divide(mesh, document, names)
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
                    return Err(entry.error("overlaps with another domain"));
                }
                *domain = index;
                measure += mesh.cell_measure(cell);
            }
        }
        let expected: f64 = low.iter().zip(high).map(|(a, b)| b - a).product();
        if measure == 0.0 || (measure - expected).abs() > 1e-6 * expected {
            return Err(entry.error("does not line up with the divisions of the mesh"));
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
        let message = format!("the domain \"{}\" is empty", domain_names[unused]);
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
            .ok_or_else(|| entry.error(format!("there is no point \"{name}\" above")))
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
            return Err(entry.error("a line needs at least two different points"));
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
            return Err(entry.error("an arc needs a center, a start and an end"));
        };
        let [c, a, b] = [center, start, end].map(|p| self.position(p));
        let radius = |p: [f64; 2]| (p[0] - c[0]).hypot(p[1] - c[1]);
        if start == end || radius(a) == 0.0 || (radius(a) - radius(b)).abs() >= 1e-9 * radius(a) {
            let message = "start and end must be different points at the same distance \
                           from the center";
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
                chain.ok_or_else(|| entry.error(format!("there is no curve \"{name}\" above")))
            })
            .collect::<Result<Vec<&Chain>, _>>()?;
        for first_end in [0, 1] {
            let start = chains[0].ends[first_end];
            let mut position = start;
            let mut edges = Vec::new();
            let connected = chains.iter().enumerate().all(|(index, chain)| {
                let forward = if index == 0 {
                    first_end == 0
                } else {
                    chain.ends[0] == position
                };
                let [from, to] = if forward {
                    chain.ends
                } else {
                    [chain.ends[1], chain.ends[0]]
                };
                let fits = from == position;
                position = to;
                if forward {
                    edges.extend(&chain.edges);
                } else {
                    edges.extend(chain.edges.iter().rev());
                }
                fits
            });
            if connected && position == start {
                return Ok(edges);
            }
        }
        let message = format!(
            "\"{}\" is not a closed loop of consecutive curves",
            names.trim()
        );
        Err(entry.error(message))
    }
}

fn build_sketch(
    section: &Section,
    document: &Document,
    names: &Names,
) -> Result<Sketch, ModelError> {
    let mut drawing = Drawing::default();
    for entry in section.all() {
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
                                .ok_or_else(|| entry.error("expected constant numbers"))
                        })
                })
                .collect::<Result<Vec<f64>, _>>()
                .and_then(|values| {
                    if values.len() == count {
                        Ok(values)
                    } else {
                        Err(entry.error(format!("{kind} needs {count} numbers")))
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
                    return Err(entry.error("the radius must be positive"));
                }
                let edge = drawing
                    .sketch
                    .circle(&entry.key, [values[0], values[1]], values[2]);
                let start = drawing.sketch.geometry().edges[edge].vertices[0];
                drawing.add_chain(entry, vec![edge], [start, start]);
            }
            "domain" => drawing.add_domain(entry, rest)?,
            _ => {
                let message = "expected \"point\", \"line\", \"arc\", \"circle\" or \"domain\"";
                return Err(entry.error(message));
            }
        }
    }
    if drawing.sketch.geometry().faces.is_empty() {
        return Err(ModelError::new(section.line, "the sketch has no domain"));
    }
    for entry in curve_sizes(document)? {
        let size = entry.positive(names)?;
        let chain = drawing
            .chains
            .get(&entry.key)
            .ok_or_else(|| entry.error("there is no such curve in the sketch"))?;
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
    Ok(drawing.sketch)
}
