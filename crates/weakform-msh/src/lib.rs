//! Import of meshes from text files in the MSH format, versions 2 and 4.
//!
//! Physical groups of volumes, or of surfaces in planar meshes, become domains, and
//! those one dimension below become boundaries.
//!
//! The format is that of the mesh generator Gmsh, described in its manual.

use std::str::FromStr;

use weakform_geometry::hash::{HashMap, HashSet};
use weakform_mesh::{Mesh, Point, Polyhedral, divide_polygons, facet_vertices};

#[derive(Clone, Debug, PartialEq)]
pub enum MshError {
    /// The file does not follow the format.
    Syntax(String),
    /// The mesh cannot be used.
    Invalid(String),
}

impl std::fmt::Display for MshError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            MshError::Syntax(message) => write!(f, "Invalid MSH file: {message}"),
            MshError::Invalid(message) => write!(f, "{message}"),
        }
    }
}

impl std::error::Error for MshError {}

fn syntax<T>(message: impl Into<String>) -> Result<T, MshError> {
    Err(MshError::Syntax(message.into()))
}

/// A cell of any dimension.
struct Element {
    dimension: usize,
    /// Corners, followed by the middles of the edges for curved ones.
    nodes: Vec<usize>,
    /// Which group it belongs to, or else which part of the geometry.
    group: Group,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
enum Group {
    Physical(i64),
    Entity(i64),
}

/// Words of a section, read one after another.
struct Words<'a> {
    section: &'a str,
    words: std::str::SplitWhitespace<'a>,
}

impl Words<'_> {
    fn next<T: FromStr>(&mut self) -> Result<T, MshError> {
        let word = self.words.next();
        let value = word.and_then(|word| word.parse().ok());
        value.ok_or_else(|| {
            let found = word.map_or("its end".to_owned(), |word| format!("\"{word:.40}\""));
            let message = format!("number expected instead of {found} in ${}", self.section);
            MshError::Syntax(message)
        })
    }

    fn skip(&mut self, count: usize) -> Result<(), MshError> {
        (0..count).try_for_each(|_| self.next::<f64>().map(drop))
    }
}

/// The dimension and the number of nodes of the types of elements that are supported.
fn shape(kind: usize) -> Result<(usize, usize), MshError> {
    Ok(match kind {
        15 => (0, 1),
        1 => (1, 2),
        8 => (1, 3),
        2 => (2, 3),
        9 => (2, 6),
        3 => (2, 4),
        4 => (3, 4),
        11 => (3, 10),
        7 => (3, 5),
        6 => (3, 6),
        5 => (3, 8),
        _ => {
            let message = format!(
                "element type {kind} not supported; supported: linear and quadratic lines, triangles, tetrahedra, linear quadrilaterals, hexahedra, prisms, pyramids"
            );
            return Err(MshError::Invalid(message));
        }
    })
}

/// The edges of a cell as pairs of corners; the first ones are those of smaller cells.
const EDGES: [[usize; 2]; 6] = [[0, 1], [1, 2], [0, 2], [0, 3], [1, 3], [2, 3]];

struct File {
    names: HashMap<(usize, i64), String>,
    nodes: HashMap<usize, Point>,
    elements: Vec<Element>,
}

fn read(text: &str) -> Result<File, MshError> {
    let mut sections: HashMap<&str, &str> = HashMap::default();
    let mut rest = text;
    while let Some(start) = rest.find('$') {
        rest = &rest[start + 1..];
        let length = rest.find(char::is_whitespace).unwrap_or(rest.len());
        let name = &rest[..length];
        let end = format!("$End{name}");
        let Some(position) = rest.find(&end) else {
            return syntax(format!("end of ${name:.40} missing"));
        };
        sections.insert(name, &rest[length..position]);
        rest = &rest[position + end.len()..];
    }
    let section = |name: &'static str| {
        let words = sections.get(name).map(|text| text.split_whitespace());
        let words = words.map(|words| Words {
            section: name,
            words,
        });
        words.ok_or_else(|| MshError::Syntax(format!("${name} missing")))
    };

    let mut format = section("MeshFormat")?;
    let version: f64 = format.next()?;
    let is_binary = format.next::<usize>()? != 0;
    if is_binary {
        return syntax("binary format not supported, ASCII format required");
    }
    let is_old = (2.0..3.0).contains(&version);
    if !is_old && !(4.1..5.0).contains(&version) {
        return syntax(format!(
            "version {version} not supported; supported: 2, 4.1"
        ));
    }

    // Names are in quotation marks and may contain spaces.
    let mut names = HashMap::default();
    for line in sections.get("PhysicalNames").unwrap_or(&"").lines() {
        let Some((numbers, name)) = line.split_once('"') else {
            continue;
        };
        let mut numbers = numbers.split_whitespace();
        let dimension = numbers.next().and_then(|word| word.parse().ok());
        let tag = numbers.next().and_then(|word| word.parse().ok());
        let (Some(dimension), Some(tag)) = (dimension, tag) else {
            return syntax("$PhysicalNames contains a wrong line");
        };
        let name = name.trim_end().trim_end_matches('"').trim();
        names.insert((dimension, tag), name.replace([' ', ',', ';'], "_"));
    }

    // The first group of each part of the geometry.
    let mut groups: HashMap<(usize, i64), i64> = HashMap::default();
    if !is_old && sections.contains_key("Entities") {
        let mut words = section("Entities")?;
        let counts: [usize; 4] = [words.next()?, words.next()?, words.next()?, words.next()?];
        for (dimension, count) in counts.into_iter().enumerate() {
            for _ in 0..count {
                let tag = words.next()?;
                words.skip(if dimension == 0 { 3 } else { 6 })?;
                let physical: usize = words.next()?;
                for index in 0..physical {
                    let group: i64 = words.next()?;
                    if index == 0 {
                        // The sign tells the orientation within the group.
                        groups.insert((dimension, tag), group.abs());
                    }
                }
                if dimension > 0 {
                    let bounding = words.next()?;
                    words.skip(bounding)?;
                }
            }
        }
    }

    let mut nodes = HashMap::default();
    let mut words = section("Nodes")?;
    let mut point = |words: &mut Words, tag| -> Result<(), MshError> {
        nodes.insert(tag, [words.next()?, words.next()?, words.next()?]);
        Ok(())
    };
    if is_old {
        for _ in 0..words.next::<usize>()? {
            let tag = words.next()?;
            point(&mut words, tag)?;
        }
    } else {
        let blocks: usize = words.next()?;
        words.skip(3)?;
        for _ in 0..blocks {
            let dimension: usize = words.next()?;
            words.skip(1)?;
            let is_parametric = words.next::<usize>()? != 0;
            let count: usize = words.next()?;
            let mut tags = Vec::new();
            for _ in 0..count {
                tags.push(words.next()?);
            }
            for tag in tags {
                point(&mut words, tag)?;
                words.skip(if is_parametric { dimension } else { 0 })?;
            }
        }
    }

    let mut elements = Vec::new();
    let mut words = section("Elements")?;
    let mut element = |words: &mut Words, kind, group| -> Result<(), MshError> {
        let (dimension, count) = shape(kind)?;
        let mut nodes = Vec::with_capacity(count);
        for _ in 0..count {
            nodes.push(words.next()?);
        }
        elements.push(Element {
            dimension,
            nodes,
            group,
        });
        Ok(())
    };
    if is_old {
        for _ in 0..words.next::<usize>()? {
            words.skip(1)?;
            let kind = words.next()?;
            let count: usize = words.next()?;
            let mut tags: Vec<i64> = Vec::new();
            for _ in 0..count {
                tags.push(words.next()?);
            }
            let group = match tags[..] {
                [0, entity, ..] => Group::Entity(entity),
                [physical, ..] => Group::Physical(physical),
                [] => Group::Entity(0),
            };
            element(&mut words, kind, group)?;
        }
    } else {
        let blocks: usize = words.next()?;
        words.skip(3)?;
        for _ in 0..blocks {
            let dimension: usize = words.next()?;
            let entity: i64 = words.next()?;
            let kind = words.next()?;
            let count: usize = words.next()?;
            let group = match groups.get(&(dimension, entity)) {
                Some(&physical) => Group::Physical(physical),
                None => Group::Entity(entity),
            };
            for _ in 0..count {
                words.skip(1)?;
                element(&mut words, kind, group)?;
            }
        }
    }
    Ok(File {
        names,
        nodes,
        elements,
    })
}

/// Numbers for names in the order in which they appear.
#[derive(Default)]
struct Numbering {
    names: Vec<String>,
    numbers: HashMap<Group, usize>,
}

impl Numbering {
    fn number(&mut self, group: Group, name: impl FnOnce() -> String) -> usize {
        if let Some(&number) = self.numbers.get(&group) {
            return number;
        }
        let name = name();
        let known = self.names.iter().position(|other| *other == name);
        let number = known.unwrap_or_else(|| {
            self.names.push(name);
            self.names.len() - 1
        });
        self.numbers.insert(group, number);
        number
    }
}

/// Reads a mesh whose lengths are in the given unit in meters.
///
/// Its dimension is that of the elements with the highest one.
pub fn read_msh(data: &[u8], unit: f64) -> Result<Mesh, MshError> {
    let mut file = read(&String::from_utf8_lossy(data))?;
    let dimension = file.elements.iter().map(|e| e.dimension).max();
    if (file.elements.iter()).any(|e| Some(e.dimension) == dimension && !faces_of(e).is_empty()) {
        file = divide(file)?;
    }
    match dimension {
        Some(1) => build::<2>(&file, unit),
        Some(2) => build::<3>(&file, unit),
        Some(3) => build::<4>(&file, unit),
        _ => Err(MshError::Invalid("mesh without cells".to_owned())),
    }
}

/// The sides of cells that are no triangles or tetrahedra as places among their nodes.
/// Seen from outside, their order is counterclockwise.
fn faces_of(element: &Element) -> &'static [&'static [usize]] {
    match (element.dimension, element.nodes.len()) {
        (2, 4) => &[&[0, 1, 2, 3]],
        (3, 5) => &[
            &[0, 3, 2, 1],
            &[0, 1, 4],
            &[1, 2, 4],
            &[2, 3, 4],
            &[3, 0, 4],
        ],
        (3, 6) => &[
            &[0, 2, 1],
            &[3, 4, 5],
            &[0, 1, 4, 3],
            &[1, 2, 5, 4],
            &[2, 0, 3, 5],
        ],
        (3, 8) => &[
            &[0, 3, 2, 1],
            &[4, 5, 6, 7],
            &[0, 1, 5, 4],
            &[1, 2, 6, 5],
            &[2, 3, 7, 6],
            &[3, 0, 4, 7],
        ],
        _ => &[],
    }
}

fn sorted(nodes: &[usize]) -> Vec<usize> {
    let mut nodes = nodes.to_vec();
    nodes.sort_unstable();
    nodes
}

/// Divides cells of all shapes into triangles or tetrahedra, and their sides alike.
fn divide(file: File) -> Result<File, MshError> {
    const TETRAHEDRON: [&[usize]; 4] = [&[0, 2, 1], &[0, 1, 3], &[1, 2, 3], &[2, 0, 3]];
    let dimension = file.elements.iter().map(|e| e.dimension).max().unwrap_or(0);
    let (cells, others): (Vec<Element>, Vec<Element>) = file
        .elements
        .into_iter()
        .partition(|e| e.dimension == dimension);
    let is_curved = |e: &Element| faces_of(e).is_empty() && e.nodes.len() > dimension + 1;
    if cells.iter().any(is_curved) {
        let message =
            "quadratic cells not supported next to quadrilaterals, hexahedra, prisms and pyramids";
        return Err(MshError::Invalid(message.to_owned()));
    }
    // Points in the order of the numbers of the nodes, so that sides are divided alike.
    let mut tags = sorted(
        &cells
            .iter()
            .flat_map(|e| e.nodes.clone())
            .collect::<Vec<_>>(),
    );
    tags.dedup();
    let place = |node: &usize| tags.binary_search(node).expect("all nodes are there");
    let mut points = Vec::new();
    for tag in &tags {
        match file.nodes.get(tag) {
            Some(point) => points.push(*point),
            None => return syntax(format!("node {tag} missing")),
        }
    }
    // A cell in several groups may be listed several times.
    let mut known = HashSet::default();
    let cells: Vec<Element> = cells
        .into_iter()
        .filter(|e| known.insert(sorted(&e.nodes)))
        .collect();
    let error = |cell: usize| {
        let nodes = &cells[cell].nodes;
        MshError::Invalid(format!("degenerate cell with nodes {nodes:?}"))
    };
    let mut elements = Vec::new();
    let mut add = |corners: &[usize], group: Group| {
        elements.push(Element {
            dimension: corners.len() - 1,
            nodes: corners.to_vec(),
            group,
        });
    };
    if dimension == 2 {
        let polygons = cells.iter().map(|cell| {
            let mut corners: Vec<usize> = cell.nodes.iter().map(place).collect();
            let [a, b, c] = [0, 1, 2].map(|i| points[corners[i]]);
            // The third corner is on the same side of the first line if the shape is convex.
            if measure(&[a, b, c]) < 0.0 {
                corners.reverse();
            }
            corners
        });
        let polygons: Vec<Vec<usize>> = polygons.collect();
        let divided = divide_polygons(&mut points, &polygons).map_err(|e| error(e.cell))?;
        for (corners, origin) in divided.0.iter().zip(divided.1) {
            add(corners, cells[origin].group);
        }
        for element in others.iter().filter(|e| e.dimension == 1) {
            let corners = element.nodes[..2].iter();
            let corners = corners.map(|node| tags.binary_search(node).ok());
            if let Some(corners) = corners.collect::<Option<Vec<usize>>>() {
                add(&corners, element.group);
            }
        }
    } else {
        let mut numbers: HashMap<Vec<usize>, usize> = HashMap::default();
        let (mut faces, mut sides) = (Vec::new(), Vec::new());
        for (index, cell) in cells.iter().enumerate() {
            let own = match faces_of(cell) {
                [] => &TETRAHEDRON,
                own => own,
            };
            let own: Vec<Vec<usize>> = own
                .iter()
                .map(|face| face.iter().map(|&i| place(&cell.nodes[i])).collect())
                .collect();
            // Programs may turn cells inside out. The sum over all sides is their volume.
            let origin = points[own[0][0]];
            let volume: f64 = own
                .iter()
                .flat_map(|face| (1..face.len() - 1).map(|i| [face[0], face[i], face[i + 1]]))
                .map(|[a, b, c]| measure(&[origin, points[a], points[b], points[c]]))
                .sum();
            for mut face in own {
                if volume < 0.0 {
                    face.reverse();
                }
                let count = faces.len();
                let number = *numbers.entry(sorted(&face)).or_insert(count);
                if number == count {
                    faces.push(face);
                    sides.push((index, None));
                } else if sides[number].1.replace(index).is_some() {
                    let place = points[face[0]];
                    let message = format!("facet shared by more than two cells at {place:?}");
                    return Err(MshError::Invalid(message));
                }
            }
        }
        let mesh = Polyhedral {
            points,
            faces,
            sides,
            cell_count: cells.len(),
        };
        let divided = mesh.divide().map_err(|e| error(e.cell))?;
        points = divided.points;
        for (corners, origin) in divided.cells.iter().zip(divided.origins) {
            add(corners, cells[origin].group);
        }
        for element in others.iter().filter(|e| e.dimension == 2) {
            let corners: Option<Vec<usize>> = element
                .nodes
                .iter()
                .map(|node| tags.binary_search(node).ok())
                .collect();
            let face = corners.and_then(|corners| numbers.get(&sorted(&corners)));
            for triangle in face.map_or(&[][..], |&face| &divided.triangles[face]) {
                add(triangle, element.group);
            }
        }
    }
    Ok(File {
        names: file.names,
        nodes: points.into_iter().enumerate().collect(),
        elements,
    })
}

fn build<const N: usize>(file: &File, unit: f64) -> Result<Mesh, MshError> {
    let dimension = N - 1;
    let invalid = |message: String| Err(MshError::Invalid(message));
    let mut indices: HashMap<usize, usize> = HashMap::default();
    let mut vertices: Vec<Point> = Vec::new();
    let position = |node: usize| match file.nodes.get(&node) {
        Some(point) => Ok(point.map(|x| x * unit)),
        None => syntax(format!("node {node} missing")),
    };
    let mut cells: Vec<[usize; N]> = Vec::new();
    let mut domains = Numbering::default();
    let mut domain_of = Vec::new();
    let mut middles: HashMap<[usize; 2], Point> = HashMap::default();
    // A cell in several groups may be listed several times.
    let mut known = HashSet::default();
    for element in file.elements.iter().filter(|e| e.dimension == dimension) {
        let mut cell = [0; N];
        for (target, &node) in cell.iter_mut().zip(&element.nodes) {
            let point = position(node)?;
            *target = *indices.entry(node).or_insert_with(|| {
                vertices.push(point);
                vertices.len() - 1
            });
        }
        let mut sorted = cell;
        sorted.sort_unstable();
        if !known.insert(sorted) {
            continue;
        }
        for &node in &element.nodes[N..] {
            // Programs number these nodes in different ways, but each is close to the
            // middle of its edge.
            let point = position(node)?;
            let gap = |[a, b]: [usize; 2]| -> f64 {
                let [p, q] = [a, b].map(|corner| vertices[cell[corner]]);
                let parts = (0..3).map(|i| (point[i] - (p[i] + q[i]) / 2.0).powi(2));
                parts.sum()
            };
            let edges = EDGES[..N * dimension / 2].iter().copied();
            let nearest = edges.min_by(|&a, &b| gap(a).total_cmp(&gap(b)));
            if let Some([a, b]) = nearest {
                let [a, b] = [cell[a], cell[b]];
                middles.insert([a.min(b), a.max(b)], point);
            }
        }
        let measure = measure(&cell.map(|v| vertices[v]));
        if measure == 0.0 || !measure.is_finite() {
            return invalid(format!("degenerate cell with nodes {:?}", element.nodes));
        }
        if measure < 0.0 {
            cell.swap(0, 1);
        }
        cells.push(cell);
        let group = element.group;
        domain_of.push(domains.number(group, || name(file, group, dimension, "domain")));
    }
    for axis in dimension..3 {
        let values = vertices.iter().map(|vertex| vertex[axis]);
        let (low, high) = values.fold((f64::INFINITY, f64::NEG_INFINITY), |(low, high), x| {
            (low.min(x), high.max(x))
        });
        let extent = vertices
            .iter()
            .flatten()
            .fold(0.0_f64, |a, x| a.max(x.abs()));
        if high - low > 1e-9 * extent {
            let axes = ["y and z", "z"][dimension - 1];
            return invalid(format!("constant {axes} required for all cells"));
        }
        vertices.iter_mut().for_each(|vertex| vertex[axis] = 0.0);
        middles.values_mut().for_each(|middle| middle[axis] = 0.0);
    }

    let mut boundaries = Numbering::default();
    let mut facets: HashMap<Vec<usize>, usize> = HashMap::default();
    for element in file
        .elements
        .iter()
        .filter(|e| e.dimension + 1 == dimension)
    {
        // Those without a cell next to them are of no use.
        let corners = element.nodes[..dimension].iter();
        let corners: Option<Vec<usize>> = corners.map(|v| indices.get(v).copied()).collect();
        let Some(mut corners) = corners else {
            continue;
        };
        corners.sort_unstable();
        // Parts of the geometry within a volume are only interesting with a name.
        let group = element.group;
        let number = boundaries.number(group, || name(file, group, dimension - 1, "face"));
        facets.entry(corners).or_insert(number);
    }
    let mut counts: HashMap<Vec<usize>, usize> = HashMap::default();
    for cell in &cells {
        for facet in 0..N {
            *counts.entry(key(cell, facet)).or_default() += 1;
        }
    }
    if let Some((corners, _)) = counts.iter().find(|(_, count)| **count > 2) {
        let place = vertices[corners[0]];
        return invalid(format!("facet shared by more than two cells at {place:?}"));
    }
    let mut rest = None;
    for (corners, count) in &counts {
        if *count == 1 && !facets.contains_key(corners) {
            let number = *rest.get_or_insert_with(|| {
                boundaries.names.push("outside".to_owned());
                boundaries.names.len() - 1
            });
            facets.insert(corners.clone(), number);
        }
    }
    let mut mesh = Mesh::new(vertices, cells, boundaries.names, |facet| {
        facets.get(facet).copied()
    });
    if !middles.is_empty() {
        mesh.bend_edges(&middles);
    }
    Ok(mesh
        .with_domains(domains.names, &domain_of)
        .with_interfaces())
}

fn key<const N: usize>(cell: &[usize; N], facet: usize) -> Vec<usize> {
    let corners = facet_vertices(N - 1, facet).iter();
    let mut corners: Vec<usize> = corners.map(|&v| cell[v]).collect();
    corners.sort_unstable();
    corners
}

/// The length, area or volume of a cell, negative if its corners have the wrong order.
fn measure(corners: &[Point]) -> f64 {
    let [mut u, mut v, mut w] = [[0.0; 3], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
    for (target, corner) in [&mut u, &mut v, &mut w].into_iter().zip(&corners[1..]) {
        *target = [0, 1, 2].map(|i| corner[i] - corners[0][i]);
    }
    u[0] * (v[1] * w[2] - v[2] * w[1]) - u[1] * (v[0] * w[2] - v[2] * w[0])
        + u[2] * (v[0] * w[1] - v[1] * w[0])
}

fn name(file: &File, group: Group, dimension: usize, kind: &str) -> String {
    match group {
        Group::Physical(tag) => match file.names.get(&(dimension, tag)) {
            Some(name) if !name.is_empty() => name.clone(),
            _ => format!("{kind}_{tag}"),
        },
        Group::Entity(tag) => format!("{kind}_{tag}"),
    }
}
