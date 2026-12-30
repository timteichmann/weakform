//! Images of solutions, described by sections like `[plot.temperature]`.

mod revolved;

use std::collections::HashMap;
use std::sync::Arc;

use weakform_fem::tracks::{Moment, Track};
use weakform_fem::{Coordinates, Problem, Region, State, Turn};
use weakform_mesh::{
    BoundaryFacet, BoundaryId, DomainId, EDGE_VERTICES, Mesh, Point, facet_vertices,
};
use weakform_render::{
    Arrow, Coloring, Curves, Image, InnerFace, Look, Map, Picture, Scene, Series, Side, Style,
    Triangle, View,
};
use weakform_symbolic::{Expr, Symbol, sum};

use crate::ModelError;
use crate::document::{Entry, Section};
use crate::formula::{Names, split_list};
use crate::gas_mesh::{GasMesh, is_repeated};
use crate::results::regions;
use crate::setup::Setup;
use crate::shape::{
    displacement_everywhere, is_known_in, moving_domains, suitable_factor, without_collapse,
};
use crate::streamlines::{Flow, Place, streamlines};
use crate::streams::Stream;

/// Arrows along the longer side of an image.
const ARROW_COUNT: f64 = 30.0;
/// Streamlines along the longer side of planar models and of bodies.
const LINE_COUNTS: [f64; 2] = [36.0, 14.0];
/// What the density of arrows and lines can be.
pub const DENSITIES: std::ops::RangeInclusive<f64> = 0.1..=5.0;

/// The coordinates of bodies, also of those that a plane model with an axis stands for.
const BODY_AXES: [&str; 3] = ["x", "y", "z"];

/// How bodies are seen unless a `view` is given.
const DEFAULT_VIEW: View = View::Angles {
    around: -35.0,
    above: 25.0,
};

/// The domains with some names, also those that a gas has at the same places.
fn named_domains(mesh: &Mesh, meshes: &GasMesh, names: &[String]) -> Vec<DomainId> {
    let domains = (0..mesh.domain_names().len()).map(DomainId);
    let name = |domain: DomainId| &mesh.domain_names()[meshes.original(domain).0];
    domains
        .filter(|domain| names.contains(name(*domain)))
        .collect()
}

/// A plane that hides everything on one side of it.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Cut {
    pub axis: usize,
    pub position: f64,
    /// Whether the side is hidden that the viewer would not see.
    pub is_flipped: bool,
}

/// Which body is shown of a model, and which part of it.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Cutaway {
    /// Only for bodies.
    pub cut: Option<Cut>,
    /// The angle in degrees by which a plane model with an axis is revolved around it. Without
    /// one, the plane is shown.
    pub revolution: Option<f64>,
    /// The names of domains that are not shown.
    pub hidden: Vec<String>,
    /// The names of domains that remain whole where others are cut away.
    pub whole: Vec<String>,
}

impl Cutaway {
    /// What is possible for a mesh, whose first coordinate may be the distance from an axis.
    fn suited(self, mesh: &Mesh, is_axisymmetric: bool) -> Self {
        let is_plane = is_axisymmetric && mesh.dimension() == 2 && mesh.axes() == 2;
        let revolution = self.revolution.filter(|_| is_plane);
        let revolution =
            revolution.map(|angle| angle.clamp(*revolved::ANGLES.start(), *revolved::ANGLES.end()));
        let is_body = mesh.dimension() == 3 || revolution.is_some();
        Cutaway {
            cut: self.cut.filter(|_| is_body),
            revolution,
            ..self
        }
    }
}

/// What to show of a solution besides the plots that a model asks for.
#[derive(Clone, Debug, Default)]
pub struct Display<'a> {
    /// The name of a quantity.
    pub name: &'a str,
    pub is_deformed: bool,
    /// The factor of the displacement. Without it, a suitable one is chosen.
    pub deformation: Option<f64>,
    pub cutaway: Cutaway,
    /// The beginning of the names of the components of a vector, such as `v`, for arrows
    /// and for streamlines.
    pub arrows: Option<&'a str>,
    pub streamlines: Option<&'a str>,
    /// The name of particles whose ways are shown.
    pub tracks: Option<&'a str>,
    /// How many times as many arrows and streamlines there are along each axis, unless it
    /// is one.
    pub density: Option<f64>,
}

/// A boundary that is shown, with the regions in which its quantities are known.
#[derive(Clone)]
struct Face {
    boundary: BoundaryId,
    color: Vec<Region>,
    displacement: Vec<Region>,
}

/// An image of each solution.
pub(crate) struct Plot {
    pub file: String,
    title: String,
    color: Expr,
    arrows: Option<Vec<Expr>>,
    /// The vector that lines follow.
    streamlines: Option<Vec<Expr>>,
    /// The particles whose ways are shown.
    tracks: Vec<Arc<Stream>>,
    /// How many times as many arrows and lines there are along each axis.
    density: f64,
    /// The displacement and the factor that exaggerates it, if it is given.
    deformation: Option<(Vec<Expr>, Option<f64>)>,
    /// Whether the size of displacements means something, unlike for modes.
    has_amplitude: bool,
    domains: Vec<DomainId>,
    /// Domains that are not among them because they were hidden.
    hidden: Vec<DomainId>,
    /// Those of which nothing is cut away.
    whole: Vec<DomainId>,
    /// If there are any, nothing else is shown.
    faces: Vec<Face>,
    look: Look,
    cut: Option<Cut>,
    /// The angle in degrees by which a plane model is revolved around its axis.
    revolution: Option<f64>,
    view: View,
    size: [usize; 2],
    axes: [String; 3],
}

/// Reads all sections `[plot.NAME]`.
pub(crate) fn read_plots(setup: &Setup<'_>) -> Result<Vec<Plot>, ModelError> {
    let sections = setup.document.subsections("plot");
    sections.map(|section| read_plot(setup, section)).collect()
}

/// The name of the image file that a section describes.
pub(crate) fn read_file_name(section: &Section) -> Result<String, ModelError> {
    Ok(match section.get("file") {
        Some(entry) if !entry.value.ends_with(".png") => {
            return Err(entry.error("File extension .png required"));
        }
        Some(entry) => entry.value.clone(),
        None => format!("{}.png", section.path[1]),
    })
}

/// The width and height of the image that a section describes.
pub(crate) fn read_size(setup: &Setup<'_>, section: &Section) -> Result<[usize; 2], ModelError> {
    let size = match section.get("size") {
        Some(entry) => {
            let values = entry.numbers(&setup.given, 2)?;
            if values.iter().any(|size| !(200.0..=8000.0).contains(size)) {
                return Err(entry.error("Valid range: 200 to 8000 px"));
            }
            [values[0] as usize, values[1] as usize]
        }
        None => [1200, 800],
    };
    Ok(size)
}

fn read_plot(setup: &Setup<'_>, section: &Section) -> Result<Plot, ModelError> {
    let dimension = setup.problem.dimension();
    let only_in = |entry: &Entry, dimensions: &[usize]| {
        if dimensions.contains(&dimension) {
            return Ok(());
        }
        let known: Vec<String> = dimensions.iter().map(usize::to_string).collect();
        let message = format!("Only available for {}D models", known.join(" or "));
        Err(entry.error(message))
    };
    let color = section.require("color")?;
    let mut names = setup.names.clone();
    let mut shown = Vec::new();
    if let Some(entry) = section.get("boundaries") {
        only_in(entry, &[3])?;
        if setup.problem.mesh().is_surface() {
            return Err(entry.error("Only available for volume meshes"));
        }
        if let Some(domains) = section.get("domains") {
            return Err(domains.error("Not compatible with \"boundaries\""));
        }
        shown = setup.boundary_list(entry)?;
        setup.define_normal(&mut names);
    }
    let color_value = color.formula(&names)?;
    let file = read_file_name(section)?;
    let vector = |key: &str| match section.get(key) {
        Some(entry) => {
            only_in(entry, &[2, 3])?;
            if section.get("boundaries").is_some() {
                return Err(entry.error("Not compatible with \"boundaries\""));
            }
            let is_shell = setup.problem.mesh().is_surface();
            if key == "streamlines" && is_shell {
                return Err(entry.error("Not available for surface meshes"));
            }
            Ok(Some(entry.formulas(&setup.names, setup.axes().len())?))
        }
        None => Ok(None),
    };
    let arrows = vector("arrows")?;
    let streamlines = vector("streamlines")?;
    let tracks = match section.get("tracks") {
        Some(entry) => {
            only_in(entry, &[2, 3])?;
            if section.get("boundaries").is_some() {
                return Err(entry.error("Not compatible with \"boundaries\""));
            }
            let find = |name: &str| {
                let mut all = setup.streams.iter();
                let found = all.find(|particles| particles.name == name);
                found.cloned().ok_or_else(|| {
                    let known = setup.streams.iter().map(|known| known.name.as_str());
                    let known = known.collect::<Vec<_>>().join(", ");
                    entry.error(format!("Unknown particles \"{name}\"; available: {known}"))
                })
            };
            let names = split_list(&entry.value).into_iter();
            names.map(find).collect::<Result<_, _>>()?
        }
        None => Vec::new(),
    };
    let density = match section.get("density") {
        Some(entry) => {
            only_in(entry, &[2, 3])?;
            let density = entry.number(&setup.given)?;
            if !DENSITIES.contains(&density) {
                return Err(entry.error("Valid range: 0.1 to 5"));
            }
            density
        }
        None => 1.0,
    };
    let deformation = match section.get("deformation") {
        Some(entry) => {
            only_in(entry, &[2, 3])?;
            let displacement =
                displacement(setup, &names).ok_or_else(|| entry.error("[solid] required"))?;
            let factor = match entry.value.as_str() {
                "auto" => None,
                _ => Some(entry.number(&setup.given)?),
            };
            Some((displacement, factor))
        }
        None => None,
    };
    let mut faces = Vec::new();
    for boundary in shown {
        let find = |value: &Expr| regions(setup, color, value, &[boundary], &[]);
        let displacement = match &deformation {
            Some((components, _)) => find(&sum(components.iter().cloned()))?,
            None => Vec::new(),
        };
        let color = find(&color_value)?;
        let own = setup.gas_mesh.own_boundary(boundary);
        let is_own = |region: &Region| matches!(region, Region::Side(side, _) if *side == own);
        let boundary = if color.iter().all(is_own) {
            own
        } else {
            boundary
        };
        faces.push(Face {
            boundary,
            color,
            displacement,
        });
    }
    let look = read_look(setup, section)?;
    let revolution = match section.get("revolve") {
        Some(entry) => {
            if dimension != 2 || !setup.is_axisymmetric() {
                return Err(entry.error("Axisymmetric 2D model required"));
            }
            let angle = entry.number(&setup.given)?;
            if !revolved::ANGLES.contains(&angle) {
                return Err(entry.error("Valid range: 1 to 360"));
            }
            Some(angle)
        }
        None => None,
    };
    let only_of_bodies = |entry: &Entry| match revolution {
        Some(_) => Ok(()),
        None if setup.is_axisymmetric() => Err(entry.error("\"revolve\" required")),
        None => only_in(entry, &[3]),
    };
    let names: &[&str] = match revolution {
        Some(_) => &BODY_AXES,
        None => setup.axes(),
    };
    let cut = match section.get("cut") {
        Some(entry) => {
            only_of_bodies(entry)?;
            Some(read_cut(setup, names, entry)?)
        }
        None => None,
    };
    let everywhere = |entry: &Entry| -> Result<Vec<DomainId>, ModelError> {
        let mut domains = setup.domain_list(entry)?;
        domains.extend(setup.gas_mesh.copies(&domains));
        Ok(domains)
    };
    let whole = match section.get("whole") {
        Some(entry) if cut.is_none() && revolution.is_none() => {
            return Err(entry.error("\"cut\" or \"revolve\" required"));
        }
        Some(entry) => everywhere(entry)?,
        None => Vec::new(),
    };
    let hidden = match section.get("hide") {
        Some(entry) if section.get("boundaries").is_some() => {
            return Err(entry.error("Not compatible with \"boundaries\""));
        }
        Some(entry) => everywhere(entry)?,
        None => Vec::new(),
    };
    let view = match section.get("view") {
        Some(entry) => {
            only_of_bodies(entry)?;
            let angles = entry.numbers(&setup.given, 2)?;
            View::Angles {
                around: angles[0],
                above: angles[1],
            }
        }
        None if dimension == 3 || revolution.is_some() => DEFAULT_VIEW,
        None => View::Plane,
    };
    let size = read_size(setup, section)?;
    let mut axes = [const { String::new() }; 3];
    for (name, axis) in axes.iter_mut().zip(names) {
        (*axis).clone_into(name);
    }
    // The finest cells in which everything is known
    let vectors = [&arrows, &streamlines].into_iter().flatten().flatten();
    let shown = sum(vectors.cloned()) + &color_value;
    let meshes = &setup.gas_mesh;
    let mut domains = setup.active_domains(section)?;
    if section.get("domains").is_none() {
        let is_known = |domain: &DomainId| is_known_in(&setup.problem, *domain, &shown);
        if domains.iter().any(is_known) {
            domains.retain(is_known);
        }
    }
    domains.retain(|domain| !hidden.contains(domain));
    let domains = domains.into_iter();
    let domains = domains.map(|domain| meshes.best(&setup.problem, domain, &shown));
    Ok(Plot {
        file,
        title: match section.get("title") {
            Some(entry) => entry.value.clone(),
            None => color.value.clone(),
        },
        color: color_value,
        arrows,
        streamlines,
        tracks,
        density,
        deformation,
        has_amplitude: true,
        domains: domains.collect(),
        hidden,
        whole,
        faces,
        look,
        cut,
        revolution,
        view,
        size,
        axes,
    })
}

/// A limit of values, or nothing for `auto`.
pub(crate) fn read_limits(
    setup: &Setup<'_>,
    entry: &Entry,
) -> Result<[Option<f64>; 2], ModelError> {
    let parts = split_list(&entry.value);
    let [low, high] = parts.as_slice() else {
        return Err(entry.error("2 values required, separated by commas"));
    };
    let limit = |text: &str| -> Result<Option<f64>, ModelError> {
        if text == "auto" {
            return Ok(None);
        }
        let value = crate::formula::parse(text, &setup.given).map_err(|e| entry.error(e))?;
        let value = crate::formula::constant(&value);
        value
            .map(Some)
            .ok_or_else(|| entry.error("Number or \"auto\" required"))
    };
    let limits = [limit(low)?, limit(high)?];
    if let [Some(low), Some(high)] = limits
        && low >= high
    {
        return Err(entry.error("Minimum must be less than maximum"));
    }
    Ok(limits)
}

/// Reads how the values of a plot are shown.
fn read_look(setup: &Setup<'_>, section: &Section) -> Result<Look, ModelError> {
    let is_flat = setup.problem.dimension() == 1;
    let find = |key: &str| match section.get(key) {
        Some(entry) if is_flat => Err(entry.error("Only available for 2D or 3D models")),
        entry => Ok(entry),
    };
    let switch = |key: &str| -> Result<bool, ModelError> {
        let entry = find(key)?;
        entry.map(Entry::switch).transpose()?;
        Ok(entry.is_some())
    };
    let map = match find("colors")? {
        Some(entry) => Map::named(&entry.value).ok_or_else(|| {
            let names: Vec<&str> = Map::ALL.iter().map(|(name, _)| *name).collect();
            entry.error(format!("Valid: {}", names.join(", ")))
        })?,
        None => Map::Automatic,
    };
    let bands = match find("bands")? {
        Some(entry) => {
            let count = entry.number(&setup.given)?;
            if count.fract() != 0.0 || !(2.0..=100.0).contains(&count) {
                return Err(entry.error("Integer from 2 to 100 required"));
            }
            Some(count as usize)
        }
        None => None,
    };
    let coloring = Coloring {
        map,
        bands,
        is_reversed: switch("reversed")?,
        is_logarithmic: switch("logarithmic")?,
    };
    let range = match section.get("range") {
        Some(entry) => {
            let range = read_limits(setup, entry)?;
            if coloring.is_logarithmic && range.iter().flatten().any(|limit| *limit <= 0.0) {
                return Err(entry.error("\"logarithmic\" requires positive values"));
            }
            range
        }
        None => [None; 2],
    };
    Ok(Look {
        range,
        coloring,
        has_mesh: switch("mesh")?,
        has_lines: switch("contours")?,
        has_grid: switch("grid")?,
        has_extremes: switch("extremes")?,
        is_wireframe: switch("wireframe")?,
    })
}

/// The displacement of solids and of the regions between them, which move along.
fn displacement(setup: &Setup<'_>, known: &Names) -> Option<Vec<Expr>> {
    let names = setup.axes().iter().map(|axis| format!("u{axis}"));
    let displacement: Option<Vec<Expr>> = names.map(|name| known.get(&name).cloned()).collect();
    let mut displacement = displacement?;
    // The solid also has values at the surface that it shares with a region around it. They
    // must not count twice there.
    for (domain, field) in setup.shapes.surroundings() {
        for (i, component) in displacement.iter_mut().enumerate() {
            let share = Expr::symbol(Symbol::Domain(domain.0));
            *component = (1.0 - &share) * &*component + share * field.value(i);
        }
    }
    Some(displacement)
}

/// Reads a plane such as `x = 0.1`, written as `x, 0.1`, or `x, 0.1, flipped` to keep the
/// other side.
fn read_cut(setup: &Setup<'_>, axes: &[&str], entry: &Entry) -> Result<Cut, ModelError> {
    let parts = split_list(&entry.value);
    let axis = parts
        .first()
        .and_then(|name| axes.iter().position(|axis| axis == name));
    let (Some(axis), Some(position)) = (axis, parts.get(1)) else {
        return Err(entry.error("Axis and position required, e.g. \"x, 0.1\""));
    };
    let is_flipped = match &parts[2..] {
        [] => false,
        [word] if *word == "flipped" => true,
        _ => return Err(entry.error("Only \"flipped\" possible after the position")),
    };
    let position = crate::formula::parse(position, &setup.given)
        .ok()
        .as_ref()
        .and_then(crate::formula::constant)
        .ok_or_else(|| entry.error("Numeric position required"))?;
    Ok(Cut {
        axis,
        position,
        is_flipped,
    })
}

/// A point of the surface with what is shown there.
#[derive(Clone, Copy)]
struct Sample {
    /// Where the point is without the deformation, which decides on the cut.
    origin: Point,
    position: Point,
    value: f64,
    /// For arrows.
    vector: Point,
}

/// What is known at the vertices and edge midpoints of a mesh.
struct Nodes<'a> {
    mesh: &'a Mesh,
    color: Vec<f64>,
    displacement: Vec<Vec<f64>>,
    factor: f64,
    /// Components of the vector for arrows or streamlines.
    vector: Vec<Vec<f64>>,
    /// How the domain has turned since the start, which vectors do not contain.
    turn: Option<Turn>,
}

impl Nodes<'_> {
    fn position(&self, node: usize) -> Point {
        let vertices = self.mesh.vertices();
        match node.checked_sub(vertices.len()) {
            None => vertices[node],
            Some(edge) => self.mesh.edge_middle(edge),
        }
    }

    /// The nodes of a cell: its corners and then its edges.
    fn of_cell(&self, cell: usize) -> Vec<usize> {
        let edges = self.mesh.cell_edges(cell).iter();
        let first = self.mesh.vertices().len();
        let corners = self.mesh.cell_vertices(cell).iter().copied();
        corners.chain(edges.map(|edge| first + edge)).collect()
    }

    /// Adds up nodes with weights.
    fn combine(&self, weights: &[(usize, f64)]) -> Sample {
        let mut origin = [0.0; 3];
        let mut position = [0.0; 3];
        let mut value = 0.0;
        let mut vector = [0.0; 3];
        for &(node, weight) in weights {
            let point = self.position(node);
            for axis in 0..3 {
                origin[axis] += weight * point[axis];
                let moved = self.displacement.get(axis).map_or(0.0, |u| u[node]);
                position[axis] += weight * (point[axis] + self.factor * moved);
            }
            value += weight * self.color[node];
            for (sum, values) in vector.iter_mut().zip(&self.vector) {
                *sum += weight * values[node];
            }
        }
        Sample {
            origin,
            position: self.turn.map_or(position, |turn| turn.point(position)),
            value,
            vector,
        }
    }

    fn sample(&self, node: usize) -> Sample {
        self.combine(&[(node, 1.0)])
    }
}

/// Values of the quadratic basis for barycentric coordinates: corners, then edges.
fn quadratic(coordinates: &[f64]) -> Vec<f64> {
    let count = coordinates.len();
    let corners = coordinates.iter().map(|x| x * (2.0 * x - 1.0));
    let edges = EDGE_VERTICES
        .iter()
        .filter(|[a, b]| *a < count && *b < count)
        .map(|&[a, b]| 4.0 * coordinates[a] * coordinates[b]);
    corners.chain(edges).collect()
}

/// Divides a triangle, given by its corners and then its sides, into flat ones.
fn subdivide(
    nodes: &Nodes<'_>,
    triangle: [usize; 6],
    sides: [Side; 3],
    parts: usize,
    add: &mut impl FnMut([Sample; 3], [Side; 3]),
) {
    let place = |[i, j]: [usize; 2]| {
        let [x, y] = [i, j].map(|k| k as f64 / parts as f64);
        let weights = quadratic(&[1.0 - x - y, x, y]);
        let weights: Vec<(usize, f64)> = triangle.into_iter().zip(weights).collect();
        let mut sample = nodes.combine(&weights);
        // Between the nodes, a parabola can exceed the values that occur.
        let known = triangle.map(|node| nodes.color[node]);
        let low = known.into_iter().fold(f64::INFINITY, f64::min);
        let high = known.into_iter().fold(f64::NEG_INFINITY, f64::max);
        if low <= high {
            sample.value = sample.value.clamp(low, high);
        }
        sample
    };
    // Which sides of the whole triangle a point is on.
    let is_on = |[i, j]: [usize; 2], side: usize| [i + j == parts, i == 0, j == 0][side];
    let mut add_part = |corners: [[usize; 2]; 3]| {
        let outer = std::array::from_fn(|k| {
            let ends = [corners[(k + 1) % 3], corners[(k + 2) % 3]];
            let side = (0..3).find(|&side| ends.iter().all(|&end| is_on(end, side)));
            side.map_or(Side::Hidden, |side| sides[side])
        });
        add(corners.map(place), outer);
    };
    for i in 0..parts {
        for j in 0..parts - i {
            add_part([[i, j], [i + 1, j], [i, j + 1]]);
            if i + j + 1 < parts {
                add_part([[i + 1, j], [i + 1, j + 1], [i, j + 1]]);
            }
        }
    }
}

/// A point between two others.
fn between(a: Sample, b: Sample, fraction: f64) -> Sample {
    let mix = |a: f64, b: f64| a + fraction * (b - a);
    Sample {
        origin: std::array::from_fn(|i| mix(a.origin[i], b.origin[i])),
        position: std::array::from_fn(|i| mix(a.position[i], b.position[i])),
        value: mix(a.value, b.value),
        vector: std::array::from_fn(|i| mix(a.vector[i], b.vector[i])),
    }
}

/// Removes the part of a triangle where `height` is positive.
fn clip(
    corners: [Sample; 3],
    sides: [Side; 3],
    height: &impl Fn(&Sample) -> f64,
    add: &mut impl FnMut([Sample; 3], [Side; 3]),
) {
    let heights = corners.each_ref().map(height);
    if heights.iter().all(|&h| h <= 0.0) {
        add(corners, sides);
        return;
    }
    // Corners of the rest, each with the side that starts there.
    let mut rest: Vec<(Sample, Side)> = Vec::new();
    for i in 0..3 {
        let next = (i + 1) % 3;
        let side = sides[(i + 2) % 3];
        let (start, end) = (heights[i], heights[next]);
        if start <= 0.0 {
            rest.push((corners[i], side));
        }
        if (start <= 0.0) != (end <= 0.0) {
            let fraction = start / (start - end);
            let point = between(corners[i], corners[next], fraction);
            // The cut starts where a side leaves the rest.
            let side = if start <= 0.0 { Side::Outline } else { side };
            rest.push((point, side));
        }
    }
    for i in 2..rest.len() {
        let first = if i == 2 { rest[0].1 } else { Side::Hidden };
        let last = if i + 1 == rest.len() {
            rest[i].1
        } else {
            Side::Hidden
        };
        let corners = [rest[0].0, rest[i - 1].0, rest[i].0];
        add(corners, [rest[i - 1].1, last, first]);
    }
}

/// The surface inside of a cell where `height` is zero.
fn section(
    nodes: &Nodes<'_>,
    cell: usize,
    height: &impl Fn(&Sample) -> f64,
    add: &mut impl FnMut([Sample; 3], [Side; 3]),
) {
    /// The edge midpoints 4 to 9 follow the order of [`EDGE_VERTICES`].
    const PARTS: [[usize; 4]; 8] = [
        [0, 4, 6, 7],
        [1, 4, 5, 8],
        [2, 5, 6, 9],
        [3, 7, 8, 9],
        [4, 6, 7, 8],
        [4, 5, 6, 8],
        [6, 7, 8, 9],
        [5, 6, 8, 9],
    ];
    let samples: Vec<Sample> = nodes
        .of_cell(cell)
        .into_iter()
        .map(|node| nodes.sample(node))
        .collect();
    let heights: Vec<f64> = samples.iter().map(height).collect();
    let is_above = |i: usize| heights[i] > 0.0;
    if (0..samples.len()).all(is_above) || !(0..samples.len()).any(is_above) {
        return;
    }
    let mesh = nodes.mesh;
    let faces = [0, 1, 2, 3].map(|facet| match mesh.neighbor(cell, facet) {
        Some(other) if mesh.cell_domain(other) == mesh.cell_domain(cell) => Side::Mesh,
        _ => Side::Outline,
    });
    // Whether a node is a corner or on an edge that ends there.
    let is_next_to = |node: usize, corner: usize| match node.checked_sub(4) {
        None => node == corner,
        Some(edge) => EDGE_VERTICES[edge].contains(&corner),
    };
    for part in PARTS {
        let (above, below): (Vec<usize>, Vec<usize>) = part.iter().partition(|&&i| is_above(i));
        let cross = |a: usize, b: usize| {
            let part = heights[a] / (heights[a] - heights[b]);
            (between(samples[a], samples[b], part), [a, b])
        };
        let polygon: Vec<(Sample, [usize; 2])> = match (above.as_slice(), below.as_slice()) {
            (&[a], rest) | (rest, &[a]) if rest.len() == 3 => {
                rest.iter().map(|&b| cross(a, b)).collect()
            }
            (&[a, b], &[c, d]) => vec![cross(a, c), cross(a, d), cross(b, d), cross(b, c)],
            _ => continue,
        };
        // The line between two corners may be on a face of the whole cell.
        let side = |i: usize, j: usize| {
            let nodes = [polygon[i].1, polygon[j].1];
            let nodes = nodes.as_flattened();
            let facet = (0..4).find(|corner| nodes.iter().all(|node| !is_next_to(*node, *corner)));
            facet.map_or(Side::Hidden, |facet| faces[facet])
        };
        let last = polygon.len() - 1;
        for i in 2..=last {
            let first = if i == 2 { side(0, 1) } else { Side::Hidden };
            let end = if i == last {
                side(last, 0)
            } else {
                Side::Hidden
            };
            let corners = [polygon[0], polygon[i - 1], polygon[i]].map(|(sample, _)| sample);
            add(corners, [side(i - 1, i), end, first]);
        }
    }
}

impl Plot {
    /// What the plot shows for a solution.
    pub fn picture(
        &self,
        problem: &Problem,
        state: &State,
    ) -> Result<Picture, weakform_fem::Error> {
        let mesh = problem.mesh();
        let evaluate = |domain: DomainId, expr: &Expr| {
            problem.nodal_average(state, Region::Domain(domain), expr)
        };
        if !self.faces.is_empty() {
            return self.picture_of_faces(problem, state);
        }
        let factor = self.factor(problem, state)?;
        let evaluate_all = |domain: DomainId, components: &[Expr]| {
            let components = components.iter().map(|value| evaluate(domain, value));
            components.collect::<Result<Vec<_>, _>>()
        };
        let mut surface = Surface::default();
        let mut borders = match self.revolution {
            Some(_) => Vec::new(),
            None => boundary_lines(mesh),
        };
        let mut arrows = Vec::new();
        let mut parts = Vec::new();
        let mut curves = Vec::new();
        let size = match self.revolution {
            Some(_) => revolved::size(mesh),
            None => extent(mesh).into_iter().fold(0.0, f64::max),
        };
        let spacing = size / (ARROW_COUNT * self.density);
        let has_plane = mesh.axes() == 2 && self.revolution.is_none();
        let around = match &self.deformation {
            Some((displacement, _)) => self.surroundings(problem, state, displacement)?,
            None => None,
        };
        for &domain in &self.domains {
            let mut nodes = Nodes {
                mesh,
                color: evaluate(domain, &self.color)?,
                displacement: Vec::new(),
                factor,
                vector: match &self.arrows {
                    Some(vector) => evaluate_all(domain, vector)?,
                    None => Vec::new(),
                },
                turn: problem.turn_of(domain, state),
            };
            if let Some((displacement, _)) = &self.deformation {
                // Both sides of a gap may have values at the same vertices.
                nodes.displacement = match &around {
                    Some((moving, around)) if !moving.contains(&domain) => around.clone(),
                    _ => evaluate_all(domain, displacement)?,
                };
            }
            match mesh.dimension() {
                1 => curves.extend(curve(&nodes, domain)),
                2 if let Some(angle) = self.revolution => {
                    self.add_revolved(&nodes, domain, angle, &mut surface);
                }
                2 => {
                    self.add_plane(&nodes, domain, &mut surface);
                    move_borders(&nodes, domain, &mut borders);
                }
                _ => self.add_surface(&nodes, domain, &mut surface),
            }
            if self.arrows.is_some() && has_plane {
                add_arrows(&nodes, domain, spacing, &mut arrows);
            }
            if let Some(vector) = &self.streamlines {
                nodes.vector = evaluate_all(domain, vector)?;
            }
            if self.streamlines.is_some() || !self.tracks.is_empty() {
                parts.push((domain, nodes));
            }
        }
        if self.arrows.is_some() && mesh.axes() > 1 && !has_plane {
            surface.add_arrows(spacing, &mut arrows);
        }
        if mesh.dimension() == 1 {
            return Ok(Picture::Curves(Curves {
                title: self.title.clone(),
                series: vec![Series {
                    name: self.title.clone(),
                    parts: curves,
                }],
                is_logarithmic: false,
                axis: self.axes[0].clone(),
                range: self.look.range,
                size: self.size,
                scale: 1.0,
                style: Style::default(),
            }));
        }
        let mut lines = match self.streamlines.is_some() && !parts.is_empty() {
            true => lines_along(mesh, &parts, self.density),
            false => Vec::new(),
        };
        for particles in &self.tracks {
            let tracks = particles.visible_tracks(problem, state);
            let tracks = tracks.map_err(|error| weakform_fem::Error::Exchange(error.message))?;
            lines.extend(lines_of(problem, &parts, &tracks, self.density));
        }
        let lines = match self.revolution {
            Some(angle) => self.revolved_lines(&lines, angle),
            None => lines,
        };
        self.drop_hidden(mesh, &mut borders);
        let mut scene = self.scene(surface, (arrows, 0.9 * spacing), lines, mesh);
        scene.exaggeration = self.exaggeration(factor);
        scene.borders = borders;
        GasMesh::find(mesh).hide_numbers(&mut scene);
        Ok(Picture::Scene(scene))
    }

    /// The domains that move, and the displacement at all nodes, if some of the visible
    /// domains have none of their own.
    #[expect(clippy::type_complexity)]
    fn surroundings(
        &self,
        problem: &Problem,
        state: &State,
        displacement: &[Expr],
    ) -> Result<Option<(Vec<DomainId>, Vec<Vec<f64>>)>, weakform_fem::Error> {
        let moving = moving_domains(problem, displacement);
        let is_moving = |domain: &DomainId| moving.contains(domain);
        if moving.is_empty() || self.domains.iter().all(is_moving) {
            return Ok(None);
        }
        let around = displacement_everywhere(problem, state, displacement, &moving)?;
        Ok(Some((moving, around)))
    }

    /// The factor of the displacements if they are not shown as they are.
    fn exaggeration(&self, factor: f64) -> Option<f64> {
        let is_changed = self.has_amplitude && factor != 1.0 && factor != 0.0;
        (self.deformation.is_some() && is_changed).then_some(factor)
    }

    /// Allows shapes to have any size, as those of modes.
    pub fn without_amplitude(&mut self) {
        self.has_amplitude = false;
    }

    /// How much displacements are exaggerated.
    fn factor(&self, problem: &Problem, state: &State) -> Result<f64, weakform_fem::Error> {
        let displacement = match &self.deformation {
            None => return Ok(0.0),
            Some((_, Some(chosen))) => return Ok(*chosen),
            Some((displacement, None)) => displacement,
        };
        let evaluate = |region: Region, value: &Expr| problem.nodal_average(state, region, value);
        if self.faces.is_empty() {
            // All quantities have the same one, also where nothing moves.
            let mut domains = moving_domains(problem, displacement);
            if domains.is_empty() {
                domains.clone_from(&self.domains);
            }
            let own: Vec<Vec<Vec<f64>>> = domains
                .iter()
                .map(|&domain| problem.nodal_averages(state, Region::Domain(domain), displacement))
                .collect::<Result<_, _>>()?;
            let mesh = problem.mesh();
            let mut factor = self.factor_for(mesh, own.iter().flatten().cloned().map(Ok))?;
            if self.has_amplitude {
                for (domain, own) in domains.iter().zip(&own) {
                    factor = without_collapse(mesh, *domain, own, factor);
                }
            }
            return Ok(factor);
        }
        let values = self.faces.iter().flat_map(|face| {
            let regions = face.displacement.iter();
            regions.flat_map(|&region| {
                let components = displacement.iter();
                components.map(move |value| evaluate(region, value))
            })
        });
        self.factor_for(problem.mesh(), values)
    }

    /// The factor that suits the largest of all components.
    fn factor_for(
        &self,
        mesh: &Mesh,
        components: impl Iterator<Item = Result<Vec<f64>, weakform_fem::Error>>,
    ) -> Result<f64, weakform_fem::Error> {
        let mut largest = 0.0_f64;
        for values in components {
            largest = values?.into_iter().fold(largest, |a, b| a.max(b.abs()));
        }
        Ok(suitable_factor(mesh, largest, self.has_amplitude))
    }

    /// Exaggerates displacements as it suits a state, also for others.
    pub fn fix_factor(
        &mut self,
        problem: &Problem,
        state: &State,
    ) -> Result<(), weakform_fem::Error> {
        let factor = self.factor(problem, state)?;
        if let Some((_, chosen)) = &mut self.deformation {
            *chosen = Some(factor);
        }
        Ok(())
    }

    fn scene(
        &self,
        surface: Surface,
        (arrows, arrow_length): (Vec<Arrow>, f64),
        streamlines: Vec<Vec<([f64; 3], f64)>>,
        mesh: &Mesh,
    ) -> Scene {
        let mut scene = Scene {
            title: self.title.clone(),
            triangles: surface.triangles,
            arrows,
            arrow_length,
            streamlines,
            axes: self.axes.clone(),
            view: self.view,
            tag_names: mesh.boundary_names().to_vec(),
            part_names: mesh.domain_names().to_vec(),
            inner: surface.inner,
            look: self.look,
            is_deformed: self.deformation.is_some(),
            size: self.size,
            ..Scene::default()
        };
        GasMesh::find(mesh).hide_numbers(&mut scene);
        scene
    }

    /// Shows some boundaries of volumes.
    fn picture_of_faces(
        &self,
        problem: &Problem,
        state: &State,
    ) -> Result<Picture, weakform_fem::Error> {
        let mesh = problem.mesh();
        let evaluate = |regions: &[Region], value: &Expr| {
            let mut values = vec![f64::NAN; mesh.vertices().len() + mesh.edges().len()];
            for &region in regions {
                let found = problem.nodal_average(state, region, value)?;
                for (value, found) in values.iter_mut().zip(found) {
                    if value.is_nan() {
                        *value = found;
                    }
                }
            }
            Ok(values)
        };
        let factor = self.factor(problem, state)?;
        // The faces that meet at each edge of the mesh. A single one ends there.
        let mut meeting: HashMap<usize, Vec<Option<BoundaryId>>> = HashMap::new();
        let mut facets = vec![Vec::new(); self.faces.len()];
        for facet in mesh.boundary_facets() {
            let mut faces = self.faces.iter();
            if let Some(index) = faces.position(|face| face.boundary == facet.boundary) {
                let own = mesh.cell_edges(facet.cell);
                let edges = facet_edges(facet.facet).map(|edge| own[edge]);
                for edge in edges {
                    let faces = meeting.entry(edge).or_default();
                    faces.push(Some(facet.boundary));
                }
                facets[index].push((facet.cell, facet.facet, edges));
            }
        }
        for faces in meeting.values_mut().filter(|faces| faces.len() == 1) {
            faces.push(None);
        }
        let mut surface = Surface::default();
        for (face, facets) in self.faces.iter().zip(facets) {
            let displacement = match &self.deformation {
                Some((displacement, _)) => {
                    let components = displacement.iter();
                    let components = components.map(|u| evaluate(&face.displacement, u));
                    components.collect::<Result<_, _>>()?
                }
                None => Vec::new(),
            };
            let nodes = Nodes {
                mesh,
                color: evaluate(&face.color, &self.color)?,
                displacement,
                factor,
                turn: None,
                vector: Vec::new(),
            };
            let tag = |_, _| face.boundary.0 as u32;
            self.add_facets(&nodes, facets, &meeting, &tag, &mut surface);
        }
        let mut scene = self.scene(surface, (Vec::new(), 0.0), Vec::new(), mesh);
        scene.exaggeration = self.exaggeration(factor);
        Ok(Picture::Scene(scene))
    }

    fn add_plane(&self, nodes: &Nodes<'_>, domain: DomainId, surface: &mut Surface) {
        let mesh = nodes.mesh;
        let parts = if mesh.cell_count() > 20_000 { 2 } else { 4 };
        for cell in cells_of(mesh, domain) {
            let sides = sides_in_plane(mesh, cell);
            let own = nodes.of_cell(cell);
            let own = std::array::from_fn(|i| own[i]);
            subdivide(nodes, own, sides, parts, &mut |corners, sides| {
                surface.add(corners, sides, (NO_BOUNDARY, domain));
            });
        }
    }

    fn add_surface(&self, nodes: &Nodes<'_>, domain: DomainId, surface: &mut Surface) {
        let mesh = nodes.mesh;
        let faces: HashMap<(usize, usize), BoundaryId> = mesh
            .boundary_facets()
            .iter()
            .flat_map(|f| mesh.facet_sides(f).map(move |side| (side, f.boundary)))
            .collect();
        // Facets that can be seen, unless something is cut away.
        let mut visible = Vec::new();
        // The faces of the geometry that meet at each edge of the mesh.
        let mut meeting: HashMap<usize, Vec<Option<BoundaryId>>> = HashMap::new();
        for cell in cells_of(mesh, domain) {
            for facet in 0..4 {
                let neighbor = mesh.neighbor(cell, facet);
                // Contacts with other parts are inside of the model.
                let is_hidden = neighbor.is_some_and(|other| self.is_covered(mesh, cell, other));
                let is_within = neighbor.is_some_and(|other| mesh.cell_domain(other) == domain);
                let is_face = !is_within || faces.contains_key(&(cell, facet));
                // Both sides are the same face.
                if is_hidden && is_face && neighbor.is_some_and(|other| cell < other) {
                    self.add_inner(nodes, (cell, facet), &faces, surface);
                }
                if is_within {
                    continue;
                }
                let edges = facet_edges(facet).map(|edge| mesh.cell_edges(cell)[edge]);
                let face = faces.get(&(cell, facet)).copied();
                for edge in edges {
                    meeting.entry(edge).or_default().push(face);
                }
                if !is_hidden || self.deformation.is_some() {
                    visible.push((cell, facet, edges));
                }
            }
        }
        let tag = |cell, facet| {
            let boundary = faces.get(&(cell, facet));
            boundary.map_or(NO_BOUNDARY, |boundary| boundary.0 as u32)
        };
        self.add_facets(nodes, visible, &meeting, &tag, surface);
        if let Some(height) = self.height(Some(domain)) {
            let mut add = |corners: [Sample; 3], sides: [Side; 3]| {
                surface.add(corners, sides, (NO_BOUNDARY, domain));
            };
            for cell in cells_of(mesh, domain) {
                section(nodes, cell, &height, &mut add);
            }
        }
    }

    /// Adds a face that cannot be seen, given by a cell and its number there.
    fn add_inner(
        &self,
        nodes: &Nodes<'_>,
        (cell, facet): (usize, usize),
        faces: &HashMap<(usize, usize), BoundaryId>,
        surface: &mut Surface,
    ) {
        let mesh = nodes.mesh;
        let domain = |cell: usize| mesh.cell_domain(cell).0 as u32;
        let parts = [cell, mesh.neighbor(cell, facet).unwrap_or(cell)].map(domain);
        let boundary = faces.get(&(cell, facet));
        let tag = boundary.map_or(NO_BOUNDARY, |boundary| boundary.0 as u32);
        let vertices = mesh.cell_vertices(cell);
        let corners = facet_vertices(3, facet);
        let corners = std::array::from_fn(|i| nodes.sample(vertices[corners[i]]));
        let mut add = |corners: [Sample; 3], _| {
            surface.inner.push(InnerFace {
                corners: corners.map(|sample| sample.position),
                tag,
                parts,
            });
        };
        match self.height(Some(mesh.cell_domain(cell))) {
            Some(height) => clip(corners, [Side::Hidden; 3], &height, &mut add),
            None => add(corners, [Side::Hidden; 3]),
        }
    }

    /// Whether nothing is cut away of a domain although something is of others.
    fn is_whole(&self, domain: DomainId) -> bool {
        let is_open = self
            .revolution
            .is_some_and(|angle| !revolved::is_full(angle));
        (self.cut.is_some() || is_open) && self.whole.contains(&domain)
    }

    /// Whether another cell hides the face that it shares with a cell.
    fn is_covered(&self, mesh: &Mesh, cell: usize, other: usize) -> bool {
        let [own, other] = [cell, other].map(|cell| mesh.cell_domain(cell));
        self.domains.contains(&other) && (!self.is_whole(own) || self.is_whole(other))
    }

    /// The domains of the cells next to a face that are not hidden.
    fn shown_beside<'a>(
        &'a self,
        mesh: &'a Mesh,
        facet: &'a BoundaryFacet,
    ) -> impl Iterator<Item = DomainId> + 'a {
        let domains = mesh
            .facet_sides(facet)
            .map(|(cell, _)| mesh.cell_domain(cell));
        domains.filter(|domain| !self.hidden.contains(domain))
    }

    /// Removes the lines of [`boundary_lines`] that are only next to hidden domains.
    fn drop_hidden(&self, mesh: &Mesh, borders: &mut Vec<(u32, [Point; 2])>) {
        if self.hidden.is_empty() || borders.is_empty() {
            return;
        }
        let facets = mesh.boundary_facets();
        let lines_of_facet = borders.len() / facets.len();
        let mut index = 0;
        borders.retain(|_| {
            let facet = &facets[index / lines_of_facet];
            index += 1;
            self.shown_beside(mesh, facet).next().is_some()
        });
    }

    /// The distance from the plane of the cut, which is positive for what is hidden. There is
    /// none for domains that remain whole.
    fn height(&self, domain: Option<DomainId>) -> Option<impl Fn(&Sample) -> f64 + use<>> {
        // The viewer sees the plane of the cut from the front.
        let towards_viewer = |axis: usize| match self.view {
            View::Plane => 1.0,
            View::Angles { around, above } => {
                let (sin, cos) = around.to_radians().sin_cos();
                let (rise, level) = above.to_radians().sin_cos();
                [sin * level, -cos * level, rise][axis]
            }
        };
        let is_cut = domain.is_none_or(|domain| !self.is_whole(domain));
        self.cut.filter(|_| is_cut).map(|cut| {
            let Cut { axis, position, .. } = cut;
            let side = if cut.is_flipped { -1.0 } else { 1.0 };
            let sign = side * f64::signum(towards_viewer(axis));
            move |sample: &Sample| sign * (sample.origin[axis] - position)
        })
    }

    /// Whether a point of the shape without deformation is cut away.
    fn hides(&self, point: Point) -> bool {
        let sample = Sample {
            origin: point,
            position: point,
            value: 0.0,
            vector: [0.0; 3],
        };
        self.height(None)
            .is_some_and(|height| height(&sample) > 0.0)
    }

    /// Draws facets, given by a cell, the number in it and their edges.
    fn add_facets(
        &self,
        nodes: &Nodes<'_>,
        visible: Vec<(usize, usize, [usize; 3])>,
        meeting: &HashMap<usize, Vec<Option<BoundaryId>>>,
        tag: &dyn Fn(usize, usize) -> u32,
        surface: &mut Surface,
    ) {
        let mesh = nodes.mesh;
        let parts = if visible.len() > 20_000 { 1 } else { 2 };
        for (cell, facet, edges) in visible {
            let tag = tag(cell, facet);
            let height = self.height(Some(mesh.cell_domain(cell)));
            let mut add = |corners: [Sample; 3], sides: [Side; 3]| {
                surface.add(corners, sides, (tag, mesh.cell_domain(cell)));
            };
            let corners = facet_vertices(3, facet);
            let first = mesh.vertices().len();
            let own: [usize; 6] = std::array::from_fn(|i| match i {
                0..3 => mesh.cell_vertices(cell)[corners[i]],
                _ => first + edges[i - 3],
            });
            // Edge `i` joins the corners `i` and `i + 1`, side `i` is opposite to corner `i`.
            let sides = [1, 2, 0].map(|i: usize| {
                let faces = &meeting[&edges[i]];
                if faces.iter().all(|face| *face == faces[0]) {
                    Side::Mesh
                } else {
                    Side::Outline
                }
            });
            subdivide(
                nodes,
                own,
                sides,
                parts,
                &mut |corners, sides| match &height {
                    Some(height) => clip(corners, sides, height, &mut add),
                    None => add(corners, sides),
                },
            );
        }
    }
}

/// How the sides of a triangle are drawn.
fn sides_in_plane(mesh: &Mesh, cell: usize) -> [Side; 3] {
    [0, 1, 2].map(|side| match mesh.neighbor(cell, side) {
        Some(other) if mesh.cell_domain(other) == mesh.cell_domain(cell) => Side::Mesh,
        _ => Side::Outline,
    })
}

/// Draws the surface of a mesh with the names of its faces.
///
/// The angles in degrees are those around the third axis and above the horizon.
pub fn draw_mesh(mesh: &Mesh, title: &str, [around, above]: [f64; 2]) -> Image {
    let mut scene = mesh_scene(mesh, title, &BODY_AXES, Cutaway::default());
    scene.view = View::Angles { around, above };
    scene.draw()
}

/// The height of the strip that stands for an interval, compared with its length.
const STRIP: f64 = 0.05;

/// The parts of a mesh with the names of its boundaries. An interval becomes a strip.
///
/// The tags of triangles are the numbers of boundaries, or [`NO_BOUNDARY`]. The first one of
/// the axes is called `r` if the mesh can be revolved.
pub fn mesh_scene(mesh: &Mesh, title: &str, axes: &[&str], cutaway: Cutaway) -> Scene {
    let meshes = GasMesh::find(mesh);
    let is_visible = |domain: DomainId| !meshes.is_hidden(domain);
    scene_of(mesh, title, (axes, cutaway), (&meshes, &is_visible))
}

/// The mesh that all physics share, if a gas has another one.
pub fn shared_mesh_scene(mesh: &Mesh, axes: &[&str], cutaway: Cutaway) -> Option<Scene> {
    let meshes = GasMesh::find(mesh);
    let is_visible = |domain: DomainId| meshes.original(domain) == domain;
    let shape = (axes, cutaway);
    (meshes.exists()).then(|| scene_of(mesh, "", shape, (&meshes, &is_visible)))
}

fn scene_of(
    mesh: &Mesh,
    title: &str,
    (axes, cutaway): (&[&str], Cutaway),
    (meshes, is_visible): (&GasMesh, &dyn Fn(DomainId) -> bool),
) -> Scene {
    /// With more faces, their names would cover the picture.
    const MOST_LABELS: usize = 60;
    let Cutaway {
        cut,
        revolution,
        hidden,
        whole,
    } = cutaway.suited(mesh, axes.first() == Some(&"r"));
    let [hidden, whole] = [hidden, whole].map(|names| named_domains(mesh, meshes, &names));
    let is_body = mesh.axes() == 3 || revolution.is_some();
    let names = if is_body { &BODY_AXES } else { axes };
    let domains = (0..mesh.domain_names().len()).map(DomainId);
    let plot = Plot {
        file: String::new(),
        title: title.to_owned(),
        color: 0.0.into(),
        arrows: None,
        streamlines: None,
        tracks: Vec::new(),
        density: 1.0,
        deformation: None,
        has_amplitude: true,
        domains: domains
            .filter(|domain| is_visible(*domain) && !hidden.contains(domain))
            .collect(),
        hidden,
        whole,
        faces: Vec::new(),
        look: Look {
            has_mesh: true,
            ..Look::default()
        },
        cut,
        revolution,
        view: if is_body { DEFAULT_VIEW } else { View::Plane },
        size: [1600, 1100],
        axes: std::array::from_fn(|i| names.get(i).unwrap_or(&BODY_AXES[i]).to_string()),
    };
    let mut surface = Surface::default();
    for &domain in &plot.domains {
        let count = mesh.vertices().len() + mesh.edges().len();
        let nodes = Nodes {
            mesh,
            color: vec![meshes.original(domain).0 as f64; count],
            displacement: Vec::new(),
            factor: 0.0,
            vector: Vec::new(),
            turn: None,
        };
        match mesh.dimension() {
            1 => add_strip(mesh, domain, &mut surface),
            2 if let Some(angle) = revolution => {
                plot.add_revolved(&nodes, domain, angle, &mut surface);
            }
            2 => plot.add_plane(&nodes, domain, &mut surface),
            _ => plot.add_surface(&nodes, domain, &mut surface),
        }
    }
    let mut labels = Vec::new();
    if mesh.boundary_names().len() <= MOST_LABELS {
        let names = mesh.boundary_names().iter().enumerate();
        for (index, name) in names.filter(|(_, name)| !is_repeated(name)) {
            let boundary = BoundaryId(index);
            let position = match revolution {
                Some(angle) => plot.revolved_middle(mesh, boundary, angle),
                None => middle(mesh, boundary, &|facet, point| {
                    let mut beside = plot.shown_beside(mesh, facet).peekable();
                    beside.peek().is_some()
                        && (!plot.hides(point) || beside.any(|domain| plot.is_whole(domain)))
                }),
            };
            if let Some(position) = position {
                labels.push((position, name.clone()));
            }
        }
    }
    let mut borders = match revolution {
        Some(_) => Vec::new(),
        None => boundary_lines(mesh),
    };
    plot.drop_hidden(mesh, &mut borders);
    let mut scene = Scene {
        title: plot.title,
        triangles: surface.triangles,
        axes: plot.axes,
        view: plot.view,
        parts: mesh.domain_names().to_vec(),
        tag_names: mesh.boundary_names().to_vec(),
        part_names: mesh.domain_names().to_vec(),
        inner: surface.inner,
        borders,
        labels,
        look: plot.look,
        size: plot.size,
        ..Scene::default()
    };
    meshes.hide_numbers(&mut scene);
    scene
}

fn add_strip(mesh: &Mesh, domain: DomainId, surface: &mut Surface) {
    let half = STRIP / 2.0 * extent(mesh)[0];
    for cell in cells_of(mesh, domain) {
        let vertices = mesh.cell_vertices(cell);
        let [left, right] = [0, 1].map(|end| mesh.vertices()[vertices[end]][0]);
        let sample = |x: f64, y: f64| Sample {
            position: [x, y, 0.0],
            origin: [x, y, 0.0],
            value: domain.0 as f64,
            vector: [0.0; 3],
        };
        let corners = [
            sample(left, -half),
            sample(right, -half),
            sample(right, half),
            sample(left, half),
        ];
        // The first side of each triangle is outside, and the second one is an end.
        for [a, b, c] in [[0, 1, 2], [2, 3, 0]] {
            let corners = [a, b, c].map(|i: usize| corners[i]);
            let sides = [Side::Outline, Side::Mesh, Side::Hidden];
            surface.add(corners, sides, (NO_BOUNDARY, domain));
        }
    }
}

/// Lines along the boundaries of a mesh in one or two dimensions, each with the number
/// of its boundary.
fn boundary_lines(mesh: &Mesh) -> Vec<(u32, [Point; 2])> {
    if mesh.dimension() == 3 {
        return Vec::new();
    }
    if mesh.dimension() == 1 {
        let half = STRIP / 2.0 * extent(mesh)[0];
        let facets = mesh.boundary_facets().iter();
        let lines = facets.map(|facet| {
            let end = facet_vertices(1, facet.facet)[0];
            let [x, ..] = mesh.vertices()[mesh.cell_vertices(facet.cell)[end]];
            (facet.boundary.0 as u32, [[x, -half, 0.0], [x, half, 0.0]])
        });
        return lines.collect();
    }
    let first = mesh.vertices().len();
    let position = |node: usize| match node.checked_sub(first) {
        None => mesh.vertices()[node],
        Some(edge) => mesh.edge_middle(edge),
    };
    let lines = mesh.boundary_facets().iter().flat_map(|facet| {
        let [start, middle, end] = border(mesh, facet.cell, facet.facet).map(position);
        [[start, middle], [middle, end]].map(|line| (facet.boundary.0 as u32, line))
    });
    lines.collect()
}

/// The nodes along a side of a cell in a plane: its ends with the middle between them.
fn border(mesh: &Mesh, cell: usize, side: usize) -> [usize; 3] {
    let corners = facet_vertices(2, side);
    let ends = [corners[0], corners[1]];
    let edge = EDGE_VERTICES
        .iter()
        .position(|edge| edge.iter().all(|end| ends.contains(end)))
        .expect("two corners are joined by an edge");
    let [start, end] = ends.map(|corner| mesh.cell_vertices(cell)[corner]);
    let middle = mesh.vertices().len() + mesh.cell_edges(cell)[edge];
    [start, middle, end]
}

/// Moves the lines along boundaries with the domain next to them.
fn move_borders(nodes: &Nodes<'_>, domain: DomainId, borders: &mut [(u32, [Point; 2])]) {
    if nodes.displacement.is_empty() && nodes.turn.is_none() {
        return;
    }
    let mesh = nodes.mesh;
    // There are two lines for each facet.
    for (facet, lines) in mesh.boundary_facets().iter().zip(borders.chunks_mut(2)) {
        let mut sides = mesh.facet_sides(facet);
        if let Some((cell, side)) = sides.find(|(cell, _)| mesh.cell_domain(*cell) == domain) {
            let points = border(mesh, cell, side).map(|node| nodes.sample(node).position);
            if points.iter().flatten().all(|x| x.is_finite()) {
                let [start, middle, end] = points;
                (lines[0].1, lines[1].1) = ([start, middle], [middle, end]);
            }
        }
    }
}

/// A visible point on a boundary close to its middle.
fn middle(
    mesh: &Mesh,
    boundary: BoundaryId,
    is_visible: &dyn Fn(&BoundaryFacet, Point) -> bool,
) -> Option<Point> {
    let facets = mesh.boundary_facets().iter();
    let centers: Vec<Point> = facets
        .filter(|facet| facet.boundary == boundary)
        .filter_map(|facet| {
            let vertices = mesh.cell_vertices(facet.cell);
            let corners = facet_vertices(mesh.dimension(), facet.facet);
            let center = std::array::from_fn(|axis| {
                let values = corners.iter().map(|&i| mesh.vertices()[vertices[i]][axis]);
                values.sum::<f64>() / corners.len() as f64
            });
            is_visible(facet, center).then_some(center)
        })
        .collect();
    let mean: Point = std::array::from_fn(|axis| {
        centers.iter().map(|center| center[axis]).sum::<f64>() / centers.len() as f64
    });
    let distance = |p: &Point| (0..3).map(|i| (p[i] - mean[i]).powi(2)).sum::<f64>();
    centers
        .into_iter()
        .min_by(|a, b| distance(a).total_cmp(&distance(b)))
}

fn cells_of(mesh: &Mesh, domain: DomainId) -> impl Iterator<Item = usize> {
    (0..mesh.cell_count()).filter(move |&cell| mesh.cell_domain(cell) == domain)
}

/// Edges of a tetrahedron around one of its facets, starting at each corner.
fn facet_edges(facet: usize) -> [usize; 3] {
    let corners = facet_vertices(3, facet);
    std::array::from_fn(|i| {
        let ends = [corners[i], corners[(i + 1) % 3]];
        EDGE_VERTICES
            .iter()
            .position(|edge| edge.iter().all(|end| ends.contains(end)))
            .expect("two corners are joined by an edge")
    })
}

/// Marks triangles that do not belong to a boundary.
pub const NO_BOUNDARY: u32 = u32::MAX;

/// What is visible of domains.
#[derive(Default)]
struct Surface {
    triangles: Vec<Triangle>,
    /// The vectors for arrows at the corners of each triangle.
    vectors: Vec<[Point; 3]>,
    /// Faces between and inside of domains.
    inner: Vec<InnerFace>,
}

impl Surface {
    /// Adds a triangle with the number of its boundary and its domain.
    fn add(&mut self, corners: [Sample; 3], sides: [Side; 3], (tag, domain): (u32, DomainId)) {
        self.triangles.push(Triangle {
            tag,
            part: domain.0 as u32,
            corners: corners.map(|sample| sample.position),
            values: corners.map(|sample| sample.value),
            sides,
        });
        self.vectors.push(corners.map(|sample| sample.vector));
    }

    /// Adds arrows with about equal distances: in each cube of a grid, the point of the
    /// surface that is closest to its middle.
    fn add_arrows(&self, spacing: f64, arrows: &mut Vec<Arrow>) {
        /// The most parts into which a side of a triangle is divided.
        const MOST: f64 = 200.0;
        let mut found: HashMap<[i64; 3], (f64, Arrow)> = HashMap::new();
        for (triangle, vectors) in self.triangles.iter().zip(&self.vectors) {
            let corners = triangle.corners;
            let length = |i: usize, j: usize| {
                let parts = (0..3).map(|k| (corners[i][k] - corners[j][k]).powi(2));
                parts.sum::<f64>().sqrt()
            };
            let longest = length(0, 1).max(length(1, 2)).max(length(2, 0));
            let parts = (3.0 * longest / spacing).ceil().clamp(1.0, MOST) as usize;
            for i in 0..parts {
                for j in 0..parts - i {
                    // The middle of the part next to a point
                    let [x, y] = [i, j].map(|k| (k as f64 + 1.0 / 3.0) / parts as f64);
                    let weights = [1.0 - x - y, x, y];
                    let mix = |points: &[Point; 3]| -> Point {
                        let terms = |axis: usize| (0..3).map(move |k| weights[k] * points[k][axis]);
                        std::array::from_fn(|axis| terms(axis).sum())
                    };
                    let position = mix(&corners);
                    let cube = position.map(|x| (x / spacing).floor() as i64);
                    let away = (0..3).map(|k| {
                        let middle = (cube[k] as f64 + 0.5) * spacing;
                        (position[k] - middle).powi(2)
                    });
                    let away = away.sum::<f64>();
                    if found.get(&cube).is_none_or(|(known, _)| away < *known) {
                        let vector = mix(vectors);
                        found.insert(cube, (away, Arrow { position, vector }));
                    }
                }
            }
        }
        let mut found: Vec<([i64; 3], Arrow)> = found
            .into_iter()
            .map(|(cube, (_, arrow))| (cube, arrow))
            .collect();
        found.sort_by_key(|(cube, _)| *cube);
        arrows.extend(found.into_iter().map(|(_, arrow)| arrow));
    }
}

/// A vector whose components are known in some domains.
struct Parts<'a> {
    mesh: &'a Mesh,
    /// The nodes for each domain that has some.
    nodes: Vec<Option<&'a Nodes<'a>>>,
}

impl Parts<'_> {
    fn sample(&self, cell: usize, coordinates: &[f64]) -> Option<Sample> {
        let nodes = self.nodes[self.mesh.cell_domain(cell).0]?;
        let own = nodes.of_cell(cell);
        let weights = own.into_iter().zip(quadratic(coordinates));
        Some(nodes.combine(&weights.collect::<Vec<_>>()))
    }
}

impl Flow for Parts<'_> {
    fn mesh(&self) -> &Mesh {
        self.mesh
    }

    fn vector(&self, cell: usize, coordinates: &[f64]) -> Option<Point> {
        let sample = self.sample(cell, coordinates)?;
        // Another domain may have no such vector.
        let is_known = sample.vector.iter().all(|x| x.is_finite());
        is_known.then_some(sample.vector)
    }
}

/// Lines along a vector, with the shown value at each point.
fn lines_along(
    mesh: &Mesh,
    parts: &[(DomainId, Nodes<'_>)],
    density: f64,
) -> Vec<Vec<([f64; 3], f64)>> {
    let mut nodes = vec![None; mesh.domain_names().len()];
    for (domain, own) in parts {
        nodes[domain.0] = Some(own);
    }
    let parts = Parts { mesh, nodes };
    let size = extent(mesh).into_iter().fold(0.0, f64::max);
    let count = LINE_COUNTS[usize::from(mesh.dimension() == 3)];
    let lines = streamlines(&parts, size / (count * density)).into_iter();
    let shown = |place: &Place| {
        let sample = parts.sample(place.cell, &place.coordinates)?;
        Some((sample.position, sample.value))
    };
    let turns = |place: &Place| {
        let nodes = parts.nodes[mesh.cell_domain(place.cell).0];
        nodes.is_some_and(|nodes| nodes.turn.is_some())
    };
    // Lines end where one part turns and the other one does not.
    let mut result = Vec::new();
    for line in lines {
        for part in line.chunk_by(|a, b| turns(a) == turns(b)) {
            result.push(part.iter().filter_map(shown).collect());
        }
    }
    result
}

/// The ways of some of the particles, with the shown value at each point.
fn lines_of(
    problem: &Problem,
    parts: &[(DomainId, Nodes<'_>)],
    tracks: &[Track],
    density: f64,
) -> Vec<Vec<([f64; 3], f64)>> {
    /// More lines would hide each other.
    const COUNT: f64 = 30.0;
    let mesh = problem.mesh();
    let mut nodes = vec![None; mesh.domain_names().len()];
    for (domain, own) in parts {
        nodes[domain.0] = Some(own);
    }
    let parts = Parts { mesh, nodes };
    let distance = (tracks.len() as f64 / (COUNT * density)).ceil().max(1.0) as usize;
    let shown = |(moment, coordinates): (&Moment, Vec<f64>)| {
        let sample = parts.sample(moment.cell, &coordinates)?;
        Some((sample.position, sample.value))
    };
    let mut lines = Vec::new();
    for track in tracks.iter().skip(distance / 2).step_by(distance) {
        // Hidden domains interrupt them.
        let places = track.moments.iter();
        let places: Vec<_> = places.map(|now| (now.cell, now.position)).collect();
        let coordinates = problem.coordinates_in(&places);
        let points: Vec<_> = track.moments.iter().zip(coordinates).map(shown).collect();
        let parts = points.split(Option::is_none).filter(|part| part.len() > 1);
        lines.extend(parts.map(|part| part.iter().flatten().copied().collect()));
    }
    lines
}

/// The size of a mesh along each axis.
pub(crate) fn extent(mesh: &Mesh) -> [f64; 3] {
    let vertices = mesh.vertices();
    std::array::from_fn(|axis| {
        let values = vertices.iter().map(|v| v[axis]);
        let high = values.clone().fold(f64::NEG_INFINITY, f64::max);
        high - values.fold(f64::INFINITY, f64::min)
    })
}

/// Points of the graph in each group of cells that touch.
fn curve(nodes: &Nodes<'_>, domain: DomainId) -> Vec<Vec<[f64; 2]>> {
    const PARTS: usize = 8;
    let start = |cell: usize| {
        let ends = nodes.mesh.cell_vertices(cell).iter();
        let values = ends.map(|&v| nodes.mesh.vertices()[v][0]);
        values.fold(f64::INFINITY, f64::min)
    };
    let mut cells: Vec<usize> = cells_of(nodes.mesh, domain).collect();
    cells.sort_by(|&a, &b| start(a).total_cmp(&start(b)));
    let mut parts: Vec<Vec<[f64; 2]>> = Vec::new();
    for cell in cells {
        let own = nodes.of_cell(cell);
        let mut points: Vec<[f64; 2]> = (0..=PARTS)
            .map(|part| {
                let x = part as f64 / PARTS as f64;
                let weights = quadratic(&[1.0 - x, x]);
                let weights: Vec<(usize, f64)> = own.iter().copied().zip(weights).collect();
                let sample = nodes.combine(&weights);
                [sample.origin[0], sample.value]
            })
            .collect();
        points.sort_by(|a, b| a[0].total_cmp(&b[0]));
        match parts.last_mut() {
            Some(last) if last.last().map(|p| p[0]) == Some(points[0][0]) => {
                last.extend(&points[1..]);
            }
            _ => parts.push(points),
        }
    }
    parts
}

/// Adds arrows on a regular grid.
fn add_arrows(nodes: &Nodes<'_>, domain: DomainId, spacing: f64, arrows: &mut Vec<Arrow>) {
    let mesh = nodes.mesh;
    let mut used = std::collections::HashSet::new();
    for cell in cells_of(mesh, domain) {
        let [a, b, c, _] = mesh.cell_points(cell);
        let range = |axis: usize| {
            let values = [a[axis], b[axis], c[axis]].map(|x| x / spacing);
            let low = values.iter().copied().fold(f64::INFINITY, f64::min);
            let high = values.iter().copied().fold(f64::NEG_INFINITY, f64::max);
            // Points are in the middle between multiples of the spacing.
            (low - 0.5).ceil() as i64..=(high - 0.5).floor() as i64
        };
        let area = (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0]);
        for column in range(0) {
            for row in range(1) {
                let point = [column, row].map(|i| (i as f64 + 0.5) * spacing);
                let part = |p: Point, q: Point| {
                    let (u, v) = (
                        [p[0] - point[0], p[1] - point[1]],
                        [q[0] - point[0], q[1] - point[1]],
                    );
                    (u[0] * v[1] - u[1] * v[0]) / area
                };
                let coordinates = [part(b, c), part(c, a), part(a, b)];
                if coordinates.iter().any(|&x| x < -1e-9) || !used.insert((column, row)) {
                    continue;
                }
                let own = nodes.of_cell(cell);
                let weights = quadratic(&coordinates);
                let weights: Vec<(usize, f64)> = own.into_iter().zip(weights).collect();
                let sample = nodes.combine(&weights);
                arrows.push(Arrow {
                    position: sample.position,
                    vector: match nodes.turn {
                        Some(turn) => turn.vector(sample.vector),
                        None => sample.vector,
                    },
                });
            }
        }
    }
}

/// Quantities that can be shown without a section `[plot.NAME]`.
pub(crate) struct Quantities {
    /// Their names and formulas, beginning with the unknowns.
    formulas: Vec<(String, Expr)>,
    /// The displacement of solids and what moves with them.
    displacement: Option<Vec<Expr>>,
    /// Boundaries with a shell, and what is only known there.
    shell: Vec<BoundaryId>,
    of_shell: Vec<(String, Expr)>,
    shell_displacement: Option<Vec<Expr>>,
    axes: [String; 3],
    particles: Vec<Arc<Stream>>,
}

impl Quantities {
    pub fn new(setup: &Setup<'_>) -> Self {
        let mut formulas: Vec<(String, Expr)> = Vec::new();
        let unknowns = setup.unknowns.iter().map(|(name, ..)| name.as_str());
        // Scalars that say more than the components of a vector come first.
        const LEADING: [&str; 6] = ["T", "speed", "von_mises", "V", "B", "E"];
        let mut others: Vec<&str> = setup.names.keys().map(String::as_str).collect();
        others.sort_unstable();
        for name in LEADING.into_iter().chain(unknowns).chain(others) {
            let is_known = formulas.iter().any(|(known, _)| known == name)
                || setup.given.contains_key(name)
                || setup.global_names.contains_key(name)
                || name.contains('(');
            let has_place = |formula: &&Expr| setup.names.check_places(formula).is_ok();
            if let Some(formula) = setup
                .names
                .get(name)
                .filter(|_| !is_known)
                .filter(has_place)
            {
                formulas.push((name.to_owned(), formula.clone()));
            }
        }
        let mut axes = [const { String::new() }; 3];
        for (name, axis) in axes.iter_mut().zip(setup.axes()) {
            (*axis).clone_into(name);
        }
        let shell = setup.shell.clone();
        let mut of_shell = Vec::new();
        let mut on_shell = setup.names.clone();
        if !shell.is_empty() {
            setup.define_normal(&mut on_shell);
            let moving = setup.unknowns.iter().map(|(name, ..)| name);
            let moving = moving.filter(|name| !setup.names.contains_key(*name));
            let mut stresses: Vec<&String> = on_shell
                .keys()
                .filter(|name| name.starts_with("shell_"))
                .collect();
            stresses.sort_unstable_by_key(|name| (!name.contains("von_mises"), *name));
            let names = stresses.into_iter().chain(moving);
            of_shell = names
                .map(|name| (name.clone(), on_shell[name].clone()))
                .collect();
        }
        Quantities {
            formulas,
            displacement: displacement(setup, &setup.names),
            shell_displacement: displacement(setup, &on_shell).filter(|_| !shell.is_empty()),
            shell,
            of_shell,
            axes,
            particles: setup.streams.clone(),
        }
    }

    pub fn names(&self) -> Vec<String> {
        let all = self.formulas.iter().chain(&self.of_shell);
        all.map(|(name, _)| name.clone()).collect()
    }

    /// The quantities that are only known on boundaries, with those.
    pub fn places(&self) -> impl Iterator<Item = (&String, &[BoundaryId])> {
        self.of_shell
            .iter()
            .map(|(name, _)| (name, &self.shell[..]))
    }

    /// A plot of a quantity where it has values.
    pub fn plot(
        &self,
        Display {
            name,
            is_deformed,
            deformation,
            cutaway,
            arrows,
            streamlines,
            tracks,
            density,
        }: Display<'_>,
        problem: &Problem,
        state: &State,
    ) -> Result<Option<Plot>, weakform_fem::Error> {
        let mut all = self.formulas.iter().chain(&self.of_shell);
        let Some((_, color)) = all.find(|(known, _)| known == name) else {
            return Ok(None);
        };
        let mesh = problem.mesh();
        let is_of_shell = self.of_shell.iter().any(|(known, _)| known == name);
        let shell = self.shell.iter().filter(|_| is_of_shell);
        let faces = shell.map(|&boundary| Face {
            boundary,
            color: vec![Region::Boundary(boundary)],
            displacement: vec![Region::Boundary(boundary)],
        });
        let faces: Vec<Face> = faces.collect();
        let mut domains = Vec::new();
        for domain in (0..mesh.domain_names().len()).map(DomainId) {
            if is_of_shell {
                break;
            }
            // Shared vertices also have values on the other side.
            if !is_known_in(problem, domain, color) {
                continue;
            }
            let values = problem.nodal_average(state, Region::Domain(domain), color)?;
            if values
                .into_iter()
                .any(|value| value.is_finite() && value != 0.0)
            {
                domains.push(domain);
            }
        }
        if domains.is_empty() {
            domains = (0..mesh.domain_names().len()).map(DomainId).collect();
        }
        let meshes = GasMesh::find(mesh);
        domains.retain(|&domain| meshes.best(problem, meshes.original(domain), color) == domain);
        let displacement = if is_of_shell {
            &self.shell_displacement
        } else {
            &self.displacement
        };
        let displacement = displacement.clone().filter(|_| is_deformed);
        // The components of a vector along all axes
        let vector = |name: Option<&str>| -> Option<Vec<Expr>> {
            let name = name.filter(|_| !is_of_shell)?;
            let axes = self.axes.iter().take(mesh.axes());
            let component = |axis: &String| {
                let wanted = format!("{name}{axis}");
                let mut all = self.formulas.iter();
                all.find(|(known, _)| *known == wanted)
                    .map(|(_, value)| value.clone())
            };
            axes.map(component).collect()
        };
        let is_axisymmetric = problem.coordinates() == Coordinates::Axisymmetric;
        let Cutaway {
            cut,
            revolution,
            hidden,
            whole,
        } = cutaway.suited(mesh, is_axisymmetric);
        let [hidden, whole] = [hidden, whole].map(|names| named_domains(mesh, &meshes, &names));
        domains.retain(|domain| !hidden.contains(domain));
        let is_body = mesh.axes() == 3 || revolution.is_some();
        Ok(Some(Plot {
            file: String::new(),
            title: name.to_owned(),
            color: color.clone(),
            arrows: vector(arrows).filter(|_| mesh.dimension() > 1),
            streamlines: vector(streamlines).filter(|_| mesh.dimension() > 1 && !mesh.is_surface()),
            tracks: match tracks.filter(|_| mesh.dimension() > 1 && !is_of_shell) {
                Some(name) => {
                    let all = self.particles.iter();
                    all.filter(|particles| particles.name == name)
                        .cloned()
                        .collect()
                }
                None => Vec::new(),
            },
            density: density.unwrap_or(1.0),
            deformation: displacement.map(|displacement| (displacement, deformation)),
            has_amplitude: true,
            domains,
            hidden,
            whole,
            faces,
            look: Look::default(),
            cut,
            revolution,
            view: if is_body { DEFAULT_VIEW } else { View::Plane },
            size: [1200, 800],
            axes: match revolution {
                Some(_) => BODY_AXES.map(str::to_owned),
                None => self.axes.clone(),
            },
        }))
    }

    /// Whether nothing stays in its place while solids move.
    pub fn moves_everywhere(&self, problem: &Problem) -> bool {
        let displacement = self.displacement.as_deref().unwrap_or_default();
        let moving = moving_domains(problem, displacement);
        moving.is_empty() || moving.len() == problem.mesh().domain_names().len()
    }

    /// Whether there is a displacement that can be shown.
    pub fn can_deform(&self, problem: &Problem) -> bool {
        self.displacement.is_some() && problem.dimension() > 1
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn area(corners: &[Sample; 3]) -> f64 {
        let [a, b, c] = corners.map(|s| s.position);
        let edge = |p: Point| [0, 1, 2].map(|i| p[i] - a[i]);
        let normal = cross_product(edge(b), edge(c));
        0.5 * normal.iter().map(|x| x * x).sum::<f64>().sqrt()
    }

    fn cross_product(u: Point, v: Point) -> Point {
        [
            u[1] * v[2] - u[2] * v[1],
            u[2] * v[0] - u[0] * v[2],
            u[0] * v[1] - u[1] * v[0],
        ]
    }

    #[test]
    fn a_cut_closes_the_surface() {
        let mesh = weakform_mesh::box_mesh([1.0, 2.0, 3.0], [2, 3, 4]);
        let count = mesh.vertices().len() + mesh.edges().len();
        let mut nodes = Nodes {
            mesh: &mesh,
            color: vec![0.0; count],
            displacement: Vec::new(),
            factor: 0.0,
            vector: Vec::new(),
            turn: None,
        };
        nodes.color = (0..count).map(|node| nodes.position(node)[2]).collect();
        // A slanted plane that passes no vertex.
        let height = |s: &Sample| s.origin[0] + 0.1 * s.origin[2] - 0.63;
        let mut total = 0.0;
        for cell in 0..mesh.cell_count() {
            section(&nodes, cell, &height, &mut |corners, _| {
                for corner in &corners {
                    assert!(height(corner).abs() < 1e-12);
                    assert!((corner.value - corner.position[2]).abs() < 1e-12);
                }
                total += area(&corners);
            });
        }
        // The plane leaves the box only through the sides across.
        assert!((total - 2.0 * 3.0 * 1.01_f64.sqrt()).abs() < 1e-12);
    }

    #[test]
    fn clipping_keeps_the_part_below() {
        let sample = |x: f64, y: f64| Sample {
            origin: [x, y, 0.0],
            position: [x, y, 0.0],
            value: x,
            vector: [0.0; 3],
        };
        let corners = [sample(0.0, 0.0), sample(1.0, 0.0), sample(0.0, 1.0)];
        for (position, expected) in [(-0.1, 0.0), (0.25, 0.21875), (2.0, 0.5)] {
            for turn in 0..3 {
                let corners = std::array::from_fn(|i| corners[(i + turn) % 3]);
                let height = |s: &Sample| s.origin[0] - position;
                let (mut total, mut outlines) = (0.0, 0);
                clip(
                    corners,
                    [Side::Hidden; 3],
                    &height,
                    &mut |corners, sides| {
                        total += area(&corners);
                        outlines += sides.iter().filter(|side| **side == Side::Outline).count();
                    },
                );
                assert!((total - expected).abs() < 1e-14);
                assert_eq!(outlines, usize::from(position == 0.25));
            }
        }
    }

    /// The area of what is visible of a domain.
    fn visible(scene: &Scene, part: u32) -> f64 {
        let triangles = scene.triangles.iter().filter(|t| t.part == part);
        let areas = triangles.map(|triangle| {
            area(&triangle.corners.map(|position| Sample {
                origin: position,
                position,
                value: 0.0,
                vector: [0.0; 3],
            }))
        });
        areas.sum()
    }

    #[test]
    fn domains_are_hidden_or_remain_whole() {
        // The inner domain of a box is what is next to the axis z, or a cylinder there.
        let is_core = |x: f64, z: f64| x < 1.0 && (1.0..2.0).contains(&z);
        let names = || ["air", "core"].map(str::to_owned).to_vec();
        let split = |mesh: Mesh| {
            let middle = |cell: usize| {
                let points = mesh.cell_points(cell);
                let count = mesh.dimension() + 1;
                let mean = |axis: usize| {
                    let sum: f64 = points[..count].iter().map(|p| p[axis]).sum();
                    sum / count as f64
                };
                is_core(mean(0), mean(mesh.dimension() - 1))
            };
            let domains = (0..mesh.cell_count()).map(|cell| usize::from(middle(cell)));
            let domains: Vec<usize> = domains.collect();
            mesh.with_domains(names(), &domains)
        };
        let cut = Some(Cut {
            axis: 1,
            position: 0.5,
            is_flipped: false,
        });
        let core = || vec!["core".to_owned()];
        let body = split(weakform_mesh::box_mesh([2.0, 1.0, 3.0], [4, 2, 6]));
        let draw = |cutaway: Cutaway| mesh_scene(&body, "", &BODY_AXES, cutaway);
        let near = |found: f64, expected: f64| {
            assert!((found - expected).abs() < 1e-9, "{found}, not {expected}");
        };
        // The core reaches from one side of the box to the other, and touches a third one.
        let whole = draw(Cutaway::default());
        near(visible(&whole, 1), 3.0);
        let halves = draw(Cutaway {
            cut,
            ..Cutaway::default()
        });
        near(visible(&halves, 1), 0.5 + 1.0 + 1.0);
        // Front and back, top and bottom, and the ends, of which one is without the core
        near(visible(&halves, 0), 2.0 * 5.0 + 2.0 * 1.0 + 1.0 + 1.5);
        // All its faces are there, and those of the other one are as before.
        let kept = draw(Cutaway {
            cut,
            whole: core(),
            ..Cutaway::default()
        });
        near(visible(&kept, 1), 6.0);
        near(visible(&kept, 0), visible(&halves, 0));
        // Without a cut, this changes nothing.
        let same = draw(Cutaway {
            whole: core(),
            ..Cutaway::default()
        });
        near(visible(&same, 1), 3.0);
        // Where the other one is not shown, the faces in between are visible.
        let hidden = |name: &str, revolution: Option<f64>| Cutaway {
            hidden: vec![name.to_owned()],
            revolution,
            ..Cutaway::default()
        };
        let alone = draw(hidden("air", None));
        near(visible(&alone, 0), 0.0);
        near(visible(&alone, 1), 6.0);
        near(visible(&draw(hidden("core", None)), 0), 22.0 - 3.0 + 3.0);

        let plane = split(weakform_mesh::rectangle_mesh([0.0; 2], [2.0, 3.0], [4, 6]));
        let draw = |cutaway: Cutaway| mesh_scene(&plane, "", &["r", "z"], cutaway);
        let full = visible(&draw(hidden("air", Some(360.0))), 1);
        let kept = draw(Cutaway {
            revolution: Some(90.0),
            whole: core(),
            ..Cutaway::default()
        });
        near(visible(&kept, 1), full);
        // A cylinder with the radius and the height 1
        assert!((full / (4.0 * std::f64::consts::PI) - 1.0).abs() < 2e-3);
        // In the plane, lines that are only next to what is hidden cannot be picked.
        let lines = |cutaway| draw(cutaway).borders.len();
        assert!(lines(hidden("air", None)) < lines(Cutaway::default()));
        // Nothing at all can be drawn as well.
        let nothing = draw(Cutaway {
            hidden: names(),
            ..Cutaway::default()
        });
        assert!(nothing.triangles.is_empty() && nothing.draw().pixels.len() > 1);
    }
}
