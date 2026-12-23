//! Geometry and mesh of a model.

use std::collections::HashMap;
use std::path::Path;

use weakform_geometry::Sketch;
use weakform_mesh::{
    Mesh, MeshOptions, box_mesh, interval_mesh, mesh_sketch, mesh_solid, rectangle_mesh,
};
use weakform_step::read_step;

use crate::ModelError;
use crate::document::{Document, Entry, Section};
use crate::formula::Names;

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
    let geometry = document
        .section("geometry")
        .ok_or_else(|| ModelError::general("the section [geometry] is missing"))?;
    let kinds = ["interval", "rectangle", "box", "step"];
    let mut chosen = kinds.iter().filter_map(|kind| geometry.get(kind));
    let shape = chosen.next();
    if let Some(second) = chosen.next() {
        return Err(second.error("only one shape is possible"));
    }
    let sketch = document.section("sketch");
    let options = document.section("mesh");
    match (shape, sketch) {
        (None, None) => {
            let message = "[geometry] needs one of \"interval\", \"rectangle\", \"box\" \
                           and \"step\", or a section [sketch]";
            Err(ModelError::new(geometry.line, message))
        }
        (Some(_), Some(sketch)) => {
            let message = "a [sketch] cannot be combined with another shape";
            Err(ModelError::new(sketch.line, message))
        }
        (None, Some(section)) => {
            let sketch = build_sketch(section, document, names)?;
            let options = mesh_options(options, names, sketch.geometry().diagonal())?;
            mesh_sketch(&sketch, &options)
                .map_err(|error| ModelError::new(section.line, error.to_string()))
        }
        (Some(entry), None) if entry.key == "step" => {
            let path = directory.join(&entry.value);
            let text = std::fs::read(&path)
                .map_err(|error| entry.error(format!("{}: {error}", path.display())))?;
            let solid = read_step(&text).map_err(|error| entry.error(error))?;
            let options = mesh_options(options, names, solid.diagonal())?;
            mesh_solid(&solid, &options).map_err(|error| entry.error(error))
        }
        (Some(entry), None) => structured_mesh(entry, options, document, names),
    }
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
    for section in document.subsections("mesh") {
        if section.path[1] != "curves" {
            let message = "only [mesh.curves] is possible here";
            return Err(ModelError::new(section.line, message));
        }
        for entry in section.all() {
            let size = entry.positive(names)?;
            let chain = drawing
                .chains
                .get(&entry.key)
                .ok_or_else(|| entry.error("there is no such curve in the sketch"))?;
            for &edge in &chain.edges {
                drawing.sketch.refine(edge, size);
            }
        }
    }
    Ok(drawing.sketch)
}
