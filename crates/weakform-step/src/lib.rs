//! Import of solids from STEP files.
//!
//! Supported are solids and assemblies of them, bounded by planes, cylinders, cones, spheres,
//! tori, spline surfaces and swept curves, with lines, circles, ellipses and
//! splines as edges. Everything else is reported as an error.
//!
//! The meaning of the entities is that of the standard.

mod assembly;
mod parser;

use std::collections::{HashMap, HashSet};
use std::f64::consts::{FRAC_PI_2, TAU};
use std::sync::Arc;

use parser::{Instances, Record, Value};
use weakform_geometry::vector::{Point, add, distance, scale, sub, unit};
use weakform_geometry::{
    Body, Cone, Curve, Edge, EdgeUse, Face, Frame, Patch, Repairs, Shape, Solid, SplineCurve,
    SplineSurface, Surface,
};

#[derive(Clone, Debug, PartialEq)]
pub enum StepError {
    /// The file does not follow the syntax of STEP files.
    Syntax { line: usize, message: String },
    /// The content is incomplete or contradictory.
    Invalid(String),
    /// The content is valid but not supported yet.
    Unsupported(String),
}

impl std::fmt::Display for StepError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            StepError::Syntax { line, message } => write!(f, "line {line}: {message}"),
            StepError::Invalid(message) => write!(f, "invalid geometry: {message}"),
            StepError::Unsupported(message) => write!(f, "not supported: {message}"),
        }
    }
}

impl std::error::Error for StepError {}

type Result<T> = std::result::Result<T, StepError>;

fn invalid<T>(message: impl Into<String>) -> Result<T> {
    Err(StepError::Invalid(message.into()))
}

fn unsupported<T>(message: impl Into<String>) -> Result<T> {
    Err(StepError::Unsupported(message.into()))
}

/// Reads the solids in a STEP file, each with its place in the assembly. Lengths are converted
/// to meters.
pub fn read_step(text: &[u8]) -> Result<Solid> {
    Ok(read_step_with_repairs(text)?.0)
}

/// Like [`read_step`], with what was changed to close gaps between faces.
pub fn read_step_with_repairs(text: &[u8]) -> Result<(Solid, Repairs)> {
    read_step_faces(text)?
        .repaired()
        .map_err(StepError::Invalid)
}

/// Reads the faces as they are in the file, which need not enclose a volume.
pub fn read_step_faces(text: &[u8]) -> Result<Solid> {
    let instances = parser::parse(text)?;
    let mut reader = Reader {
        instances: &instances,
        unit: 1.0,
        angle_unit: 1.0,
        extent: 1.0,
        placement: Frame::identity(),
        solid: Solid::default(),
        vertices: HashMap::new(),
        edges: HashMap::new(),
    };
    reader.unit = match reader.assigned_unit("LENGTH_UNIT")? {
        Some(size) => size,
        None => return invalid("length unit missing"),
    };
    reader.angle_unit = reader.assigned_unit("PLANE_ANGLE_UNIT")?.unwrap_or(1.0);
    reader.extent = reader.largest_distance()?;
    reader.read_solids()?;
    Ok(reader.solid)
}

struct Reader<'a> {
    instances: &'a Instances,
    /// Length of one file unit in meters.
    unit: f64,
    /// Angle of one file unit in radians.
    angle_unit: f64,
    /// A length beyond the size of the solid, for surfaces without an end.
    extent: f64,
    /// Moves points of the solid that is being read to their place.
    placement: Frame,
    solid: Solid,
    /// Indices into the solid by instance number.
    vertices: HashMap<u64, usize>,
    edges: HashMap<u64, usize>,
}

/// An instance of an expected type with access to its values.
struct Entity<'a> {
    id: u64,
    record: &'a Record,
}

/// The entries of a list of numbers.
fn numbers(value: &Value) -> Option<Vec<f64>> {
    let Value::List(values) = value else {
        return None;
    };
    values
        .iter()
        .map(|value| match value {
            Value::Number(number) => Some(*number),
            _ => None,
        })
        .collect()
}

impl<'a> Entity<'a> {
    fn value(&self, index: usize) -> Result<&'a Value> {
        match self.record.values.get(index) {
            Some(value) => Ok(value),
            None => invalid(format!("too few values in #{}", self.id)),
        }
    }

    fn wrong<T>(&self, index: usize, expected: &str) -> Result<T> {
        invalid(format!(
            "value {} of #{} ({}): {expected} expected",
            index + 1,
            self.id,
            self.record.name
        ))
    }

    fn number(&self, index: usize) -> Result<f64> {
        match self.value(index)? {
            Value::Number(value) => Ok(*value),
            _ => self.wrong(index, "a number"),
        }
    }

    fn length(&self, index: usize, unit: f64) -> Result<f64> {
        match self.number(index)? {
            value if value > 0.0 => Ok(value * unit),
            _ => self.wrong(index, "positive length"),
        }
    }

    /// A whole number that is not negative.
    fn count(&self, index: usize) -> Result<usize> {
        match self.number(index)? {
            value if value >= 0.0 && value.fract() == 0.0 && value < 1e6 => Ok(value as usize),
            _ => self.wrong(index, "integer"),
        }
    }

    fn numbers(&self, index: usize) -> Result<Vec<f64>> {
        match numbers(self.value(index)?) {
            Some(values) => Ok(values),
            None => self.wrong(index, "list of numbers"),
        }
    }

    /// Knots given by their multiplicities and values.
    fn knots(&self, multiplicities: usize, values: usize) -> Result<Vec<f64>> {
        let repeats = self.numbers(multiplicities)?;
        let knots = self.numbers(values)?;
        let valid = |&m: &f64| (0.0..100.0).contains(&m) && m.fract() == 0.0;
        if repeats.len() != knots.len() || !repeats.iter().all(valid) {
            return self.wrong(multiplicities, "one multiplicity per knot");
        }
        let repeated = knots.iter().zip(&repeats);
        Ok(repeated
            .flat_map(|(&knot, &count)| std::iter::repeat_n(knot, count as usize))
            .collect())
    }

    fn flag(&self, index: usize) -> Result<bool> {
        match self.value(index)? {
            Value::Enumeration(name) if name == "T" => Ok(true),
            Value::Enumeration(name) if name == "F" => Ok(false),
            _ => self.wrong(index, "boolean"),
        }
    }

    fn reference(&self, index: usize) -> Result<u64> {
        match self.value(index)? {
            Value::Reference(id) => Ok(*id),
            _ => self.wrong(index, "a reference"),
        }
    }

    fn references(&self, index: usize) -> Result<Vec<u64>> {
        let Value::List(values) = self.value(index)? else {
            return self.wrong(index, "a list");
        };
        values
            .iter()
            .map(|value| match value {
                Value::Reference(id) => Ok(*id),
                _ => self.wrong(index, "list of references"),
            })
            .collect()
    }

    fn point(&self, index: usize) -> Result<Point> {
        if let Value::List(values) = self.value(index)?
            && let [Value::Number(x), Value::Number(y), Value::Number(z)] = values[..]
        {
            return Ok([x, y, z]);
        }
        self.wrong(index, "list of three numbers")
    }
}

impl<'a> Reader<'a> {
    fn records(&self, id: u64) -> Result<&'a [Record]> {
        match self.instances.get(&id) {
            Some(records) => Ok(records),
            None => invalid(format!("#{id} missing")),
        }
    }

    /// Looks up an instance that consists of a single record.
    fn entity(&self, id: u64) -> Result<Entity<'a>> {
        match self.records(id)? {
            [record] => Ok(Entity { id, record }),
            records => {
                let names: Vec<_> = records.iter().map(|r| r.name.as_str()).collect();
                unsupported(format!("geometry type {} (#{id})", names.join("+")))
            }
        }
    }

    fn typed_entity(&self, id: u64, name: &str) -> Result<Entity<'a>> {
        let entity = self.entity(id)?;
        if entity.record.name == name {
            Ok(entity)
        } else {
            invalid(format!("#{id}: {} instead of {name}", entity.record.name))
        }
    }

    /// Instance numbers of all instances with a record of the given name, sorted.
    fn find_all(&self, name: &str) -> Vec<u64> {
        let mut ids: Vec<u64> = self
            .instances
            .iter()
            .filter(|(_, records)| records.iter().any(|r| r.name == name))
            .map(|(&id, _)| id)
            .collect();
        ids.sort_unstable();
        ids
    }

    /// The size in SI units of the unit of some kind that the geometry uses.
    fn assigned_unit(&self, kind: &str) -> Result<Option<f64>> {
        let mut found: Option<f64> = None;
        for context in self.find_all("GLOBAL_UNIT_ASSIGNED_CONTEXT") {
            for record in self.records(context)? {
                if record.name != "GLOBAL_UNIT_ASSIGNED_CONTEXT" {
                    continue;
                }
                let entity = Entity {
                    id: context,
                    record,
                };
                for unit in entity.references(0)? {
                    if !self.records(unit)?.iter().any(|r| r.name == kind) {
                        continue;
                    }
                    let size = self.unit_size(unit, 0)?;
                    if found.is_some_and(|other| (other / size - 1.0).abs() > 1e-9) {
                        return unsupported(format!("multiple units of type {kind}"));
                    }
                    found = Some(size);
                }
            }
        }
        Ok(found)
    }

    /// The length of the diagonal of a box around all vertices and curve centers.
    fn largest_distance(&self) -> Result<f64> {
        let (mut low, mut high) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
        for id in self.find_all("CARTESIAN_POINT") {
            // Points in the plane belong to curves in parameter space.
            let Ok(point) = self.read_point(id) else {
                continue;
            };
            for i in 0..3 {
                low[i] = low[i].min(point[i]);
                high[i] = high[i].max(point[i]);
            }
        }
        match distance(low, high) {
            size if size > 0.0 && size.is_finite() => Ok(size),
            _ => invalid("no points"),
        }
    }

    fn unit_size(&self, id: u64, depth: usize) -> Result<f64> {
        if depth > 8 {
            return invalid(format!("circular definition of unit #{id}"));
        }
        for record in self.records(id)? {
            let entity = Entity { id, record };
            match record.name.as_str() {
                "SI_UNIT" => {
                    // The dimensions are omitted or left unset in complex instances.
                    let offset = record.values.len().saturating_sub(2);
                    return match entity.value(offset)? {
                        Value::Unset => Ok(1.0),
                        Value::Enumeration(prefix) => match prefix.as_str() {
                            "KILO" => Ok(1e3),
                            "DECI" => Ok(1e-1),
                            "CENTI" => Ok(1e-2),
                            "MILLI" => Ok(1e-3),
                            "MICRO" => Ok(1e-6),
                            "NANO" => Ok(1e-9),
                            other => unsupported(format!("unit prefix {other}")),
                        },
                        _ => entity.wrong(offset, "unit prefix"),
                    };
                }
                "CONVERSION_BASED_UNIT" => {
                    let measure = entity.reference(1)?;
                    for record in self.records(measure)? {
                        if !record.name.ends_with("MEASURE_WITH_UNIT") {
                            continue;
                        }
                        let entity = Entity {
                            id: measure,
                            record,
                        };
                        let factor = match entity.value(0)? {
                            Value::Number(factor) => *factor,
                            Value::Typed(_, values) => match values[..] {
                                [Value::Number(factor)] => factor,
                                _ => return entity.wrong(0, "a measure"),
                            },
                            _ => return entity.wrong(0, "a measure"),
                        };
                        if factor <= 0.0 {
                            return entity.wrong(0, "positive");
                        }
                        return Ok(factor * self.unit_size(entity.reference(1)?, depth + 1)?);
                    }
                }
                _ => {}
            }
        }
        invalid(format!("unit #{id} not defined"))
    }

    fn read_solids(&mut self) -> Result<()> {
        let mut solids = self.find_all("MANIFOLD_SOLID_BREP");
        solids.extend(self.find_all("BREP_WITH_VOIDS"));
        if solids.is_empty() {
            // Faces without a solid may form a closed surface nevertheless.
            solids = self.find_all("SHELL_BASED_SURFACE_MODEL");
        }
        let instances = assembly::instances(self, &solids)?;
        match instances.len() {
            0 => return invalid("no solid"),
            1 => {
                self.placement = instances[0].placement;
                self.read_solid(instances[0].solid)?;
                let mut known = HashSet::new();
                for (index, face) in self.solid.faces.iter_mut().enumerate() {
                    if !known.insert(face.name.clone()) {
                        face.name = format!("face_{}", index + 1);
                        known.insert(face.name.clone());
                    }
                }
            }
            _ => {
                for instance in &instances {
                    let first = self.solid.faces.len();
                    self.placement = instance.placement;
                    self.vertices.clear();
                    self.edges.clear();
                    self.read_solid(instance.solid)?;
                    self.solid.bodies.push(Body {
                        name: instance.name.clone(),
                        faces: (first..self.solid.faces.len()).collect(),
                    });
                }
                self.make_names_unique();
            }
        }
        let mut names = HashSet::new();
        for face in &self.solid.faces {
            if !names.insert(&face.name) {
                return invalid(format!("duplicate name {}", face.name));
            }
        }
        Ok(())
    }

    /// Adds the name of the body to those of faces that several faces have.
    fn make_names_unique(&mut self) {
        for with_body in [true, false] {
            let mut counts: HashMap<String, usize> = HashMap::new();
            for face in &self.solid.faces {
                *counts.entry(face.name.clone()).or_default() += 1;
            }
            for body in &self.solid.bodies {
                for &index in &body.faces {
                    let face = &mut self.solid.faces[index];
                    if counts[&face.name] > 1 {
                        face.name = if with_body {
                            format!("{}_{}", body.name, face.name)
                        } else {
                            format!("face_{}", index + 1)
                        };
                    }
                }
            }
        }
    }

    fn read_solid(&mut self, id: u64) -> Result<()> {
        let entity = self.entity(id)?;
        let mut shells = if entity.record.name == "SHELL_BASED_SURFACE_MODEL" {
            entity.references(1)?
        } else {
            vec![entity.reference(1)?]
        };
        if entity.record.name == "BREP_WITH_VOIDS" {
            for void in entity.references(2)? {
                // Loop orientations are not used, so neither is that of the shell.
                shells.push(
                    self.typed_entity(void, "ORIENTED_CLOSED_SHELL")?
                        .reference(2)?,
                );
            }
        }
        for shell in shells {
            let shell = self.entity(shell)?;
            if !matches!(shell.record.name.as_str(), "CLOSED_SHELL" | "OPEN_SHELL") {
                return invalid(format!("#{} not a shell", shell.id));
            }
            for face in shell.references(1)? {
                let default_name = format!("face_{}", self.solid.faces.len() + 1);
                let face = self.read_face(face, &default_name)?;
                self.solid.faces.push(face);
            }
        }
        Ok(())
    }

    /// The direction given by an instance, after the placement of the solid.
    fn read_direction(&self, id: u64) -> Result<Point> {
        let direction = self.typed_entity(id, "DIRECTION")?.point(1)?;
        Ok(self.placement.direction(direction))
    }

    fn read_face(&mut self, id: u64, default_name: &str) -> Result<Face> {
        let entity = self.typed_entity(id, "ADVANCED_FACE")?;
        let name = match entity.value(0)? {
            // Some programs write a placeholder instead of an empty name.
            Value::Text(name) if !matches!(name.trim(), "" | "NONE") => name.trim().to_owned(),
            _ => default_name.to_owned(),
        };
        let surface = self.read_surface(entity.reference(2)?)?;
        // Loops run around the normal of the face, which may be opposite to that
        // of its surface.
        let same_sense = entity.flag(3)?;
        let mut loops = Vec::new();
        for bound in entity.references(1)? {
            let bound = self.entity(bound)?;
            if !matches!(
                bound.record.name.as_str(),
                "FACE_BOUND" | "FACE_OUTER_BOUND"
            ) {
                return invalid(format!("#{} not a face boundary", bound.id));
            }
            let boundary = self.entity(bound.reference(1)?)?;
            if boundary.record.name == "VERTEX_LOOP" {
                // Marks the tip of a cone or a point of a closed surface.
                continue;
            }
            if boundary.record.name != "EDGE_LOOP" {
                return unsupported(format!("boundary type {}", boundary.record.name));
            }
            let mut edges: Vec<EdgeUse> = boundary
                .references(1)?
                .into_iter()
                .map(|edge| {
                    let oriented = self.typed_entity(edge, "ORIENTED_EDGE")?;
                    Ok(EdgeUse {
                        edge: self.read_edge(oriented.reference(3)?)?,
                        reversed: !oriented.flag(4)?,
                    })
                })
                .collect::<Result<_>>()?;
            if bound.flag(2)? != same_sense {
                edges.reverse();
                for edge in &mut edges {
                    edge.reversed = !edge.reversed;
                }
            }
            loops.push(edges);
        }
        Ok(Face {
            name,
            surface,
            loops,
            mesh_size: None,
        })
    }

    /// Reads a surface that arises from the motion of a curve.
    fn read_swept(&self, entity: &Entity<'_>) -> Result<Surface> {
        let curve = self.read_whole_curve(entity.reference(1)?)?;
        let shape = if entity.record.name == "SURFACE_OF_LINEAR_EXTRUSION" {
            let vector = self.typed_entity(entity.reference(2)?, "VECTOR")?;
            let direction = self.read_direction(vector.reference(1)?)?;
            Shape::Extrusion { curve, direction }
        } else {
            let axis = self.typed_entity(entity.reference(2)?, "AXIS1_PLACEMENT")?;
            let origin = self.read_point(axis.reference(1)?)?;
            let direction = match axis.value(2)? {
                Value::Unset => self.placement.z,
                _ => self.read_direction(axis.reference(2)?)?,
            };
            match Frame::new(origin, direction, None) {
                Some(frame) => Shape::Revolution { curve, frame },
                None => return invalid(format!("axis of #{} without direction", entity.id)),
            }
        };
        self.patch(shape, entity.id)
    }

    fn patch(&self, shape: Shape, id: u64) -> Result<Surface> {
        match Patch::new(shape, self.extent) {
            Ok(patch) => Ok(Surface::Patch(Arc::new(patch))),
            Err(message) => invalid(format!("{message} (#{id})")),
        }
    }

    /// Reads a curve that is not bounded by vertices.
    fn read_whole_curve(&self, id: u64) -> Result<Curve> {
        if let Some(curve) = self.read_spline_curve(id)? {
            let [start, end] = curve.range();
            let curve = Arc::new(curve);
            return Ok(Curve::Spline { curve, start, end });
        }
        let entity = self.entity(id)?;
        match entity.record.name.as_str() {
            "LINE" => {
                let point = self.read_point(entity.reference(1)?)?;
                let vector = self.typed_entity(entity.reference(2)?, "VECTOR")?;
                let direction = self.read_direction(vector.reference(1)?)?;
                let Some(direction) = unit(direction) else {
                    return invalid(format!("line #{id} without direction"));
                };
                let reach = scale(direction, self.extent);
                Ok(Curve::Line {
                    start: sub(point, reach),
                    end: add(point, reach),
                })
            }
            "CIRCLE" | "ELLIPSE" => {
                let frame = self.read_frame(entity.reference(1)?)?;
                let first = entity.length(2, self.unit)?;
                let second = match entity.record.name.as_str() {
                    "CIRCLE" => first,
                    _ => entity.length(3, self.unit)?,
                };
                Ok(Curve::Arc {
                    center: frame.origin,
                    x: scale(frame.x, first),
                    y: scale(frame.y, second),
                    start_angle: 0.0,
                    sweep: TAU,
                })
            }
            other => unsupported(format!("curve type {other} (#{id})")),
        }
    }

    /// Reads the part of a hyperbola or parabola between two points as a rational curve.
    fn read_open_conic(&self, entity: &Entity<'a>, ends: [Point; 2]) -> Result<Curve> {
        let frame = self.read_frame(entity.reference(1)?)?;
        let first = entity.length(2, self.unit)?;
        // The tangents at both ends meet in the middle control point.
        let (middle, weight) = if entity.record.name == "HYPERBOLA" {
            // The points are [first cosh(t), second sinh(t)].
            let second = entity.length(3, self.unit)?;
            let [a, b] = ends.map(|point| (frame.local(point)[1] / second).asinh());
            let (mean, half) = ((a + b) / 2.0, (b - a) / 2.0);
            let weight = half.cosh();
            let middle = [first * mean.cosh() / weight, second * mean.sinh() / weight];
            (middle, weight)
        } else {
            // The points are [first t^2, 2 first t].
            let [a, b] = ends.map(|point| frame.local(point)[1] / (2.0 * first));
            ([first * a * b, first * (a + b)], 1.0)
        };
        let points = [ends[0], frame.global([middle[0], middle[1], 0.0]), ends[1]];
        let knots = vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0];
        match SplineCurve::new(2, &points, knots, Some(&[1.0, weight, 1.0])) {
            Ok(curve) => Ok(Curve::Spline {
                curve: Arc::new(curve),
                start: 0.0,
                end: 1.0,
            }),
            Err(message) => invalid(format!("{message} (#{})", entity.id)),
        }
    }

    /// The records of an instance by their name.
    fn part(&self, id: u64, name: &str) -> Result<Option<Entity<'a>>> {
        let mut records = self.records(id)?.iter();
        let record = records.find(|record| record.name == name);
        Ok(record.map(|record| Entity { id, record }))
    }

    /// Reads a spline curve, or returns `None` if the curve is of another type.
    fn read_spline_curve(&self, id: u64) -> Result<Option<SplineCurve>> {
        let with_knots = self.part(id, "B_SPLINE_CURVE_WITH_KNOTS")?;
        // In a complex instance the values are divided among several records,
        // and otherwise they follow the name.
        let is_complex = self.records(id)?.len() > 1;
        let (general, start) = match (self.part(id, "B_SPLINE_CURVE")?, &with_knots) {
            (Some(general), _) if is_complex => (general, 0),
            (_, Some(simple)) if !is_complex => (Entity { ..*simple }, 1),
            _ => return self.read_uniform_curve(id),
        };
        let degree = general.count(start)?;
        let points = self.read_points(&general.references(start + 1)?)?;
        let Some(with_knots) = with_knots else {
            return unsupported(format!("spline #{id} without knots"));
        };
        let offset = if is_complex { 0 } else { 6 };
        let knots = with_knots.knots(offset, offset + 1)?;
        let weights = match self.part(id, "RATIONAL_B_SPLINE_CURVE")? {
            Some(rational) => Some(rational.numbers(0)?),
            None => None,
        };
        match SplineCurve::new(degree, &points, knots, weights.as_deref()) {
            Ok(curve) => Ok(Some(curve)),
            Err(message) => invalid(format!("{message} (#{id})")),
        }
    }

    /// Reads a spline curve whose knots follow from its type.
    fn read_uniform_curve(&self, id: u64) -> Result<Option<SplineCurve>> {
        let [record] = self.records(id)? else {
            return Ok(None);
        };
        let entity = Entity { id, record };
        let inner = match record.name.as_str() {
            "QUASI_UNIFORM_CURVE" => 1,
            "BEZIER_CURVE" => 0,
            _ => return Ok(None),
        };
        let degree = entity.count(1)?;
        let points = self.read_points(&entity.references(2)?)?;
        let count = points.len();
        if degree == 0 || degree > 25 || count <= degree || (count - 1) % degree * (1 - inner) != 0
        {
            return invalid(format!("points and degree of #{id} inconsistent"));
        }
        // Inner knots are single, or repeated so that the pieces are independent.
        let repeat = if inner == 1 { 1 } else { degree };
        let pieces = (count - 1 - degree) / repeat + 1;
        let mut knots = vec![0.0; degree + 1];
        for piece in 1..pieces {
            knots.extend(std::iter::repeat_n(piece as f64, repeat));
        }
        knots.extend(std::iter::repeat_n(pieces as f64, degree + 1));
        match SplineCurve::new(degree, &points, knots, None) {
            Ok(curve) => Ok(Some(curve)),
            Err(message) => invalid(format!("{message} (#{id})")),
        }
    }

    fn read_points(&self, ids: &[u64]) -> Result<Vec<Point>> {
        ids.iter().map(|&id| self.read_point(id)).collect()
    }

    fn read_spline_surface(&self, id: u64) -> Result<Surface> {
        let is_complex = self.records(id)?.len() > 1;
        let Some(with_knots) = self.part(id, "B_SPLINE_SURFACE_WITH_KNOTS")? else {
            return unsupported(format!("spline surface #{id} without knots"));
        };
        let (general, start) = if is_complex {
            match self.part(id, "B_SPLINE_SURFACE")? {
                Some(general) => (general, 0),
                None => return invalid(format!("spline surface #{id} without points")),
            }
        } else {
            (Entity { ..with_knots }, 1)
        };
        let degrees = [general.count(start)?, general.count(start + 1)?];
        let Value::List(rows) = general.value(start + 2)? else {
            return general.wrong(start + 2, "a list");
        };
        let mut points = Vec::new();
        for row in rows {
            let Value::List(row) = row else {
                return general.wrong(start + 2, "list of lists");
            };
            for point in row {
                let Value::Reference(point) = point else {
                    return general.wrong(start + 2, "grid of references");
                };
                points.push(self.read_point(*point)?);
            }
        }
        let counts = [rows.len(), points.len() / rows.len().max(1)];
        let offset = if is_complex { 0 } else { 8 };
        let knots = [
            with_knots.knots(offset, offset + 2)?,
            with_knots.knots(offset + 1, offset + 3)?,
        ];
        let weights = match self.part(id, "RATIONAL_B_SPLINE_SURFACE")? {
            Some(rational) => {
                let Value::List(rows) = rational.value(0)? else {
                    return rational.wrong(0, "a list");
                };
                let mut weights = Vec::new();
                for row in rows {
                    match numbers(row) {
                        Some(row) => weights.extend(row),
                        None => return rational.wrong(0, "grid of numbers"),
                    }
                }
                Some(weights)
            }
            None => None,
        };
        match SplineSurface::new(degrees, &points, counts, knots, weights.as_deref()) {
            Ok(surface) => self.patch(Shape::Spline(surface), id),
            Err(message) => invalid(format!("{message} (#{id})")),
        }
    }

    fn read_surface(&self, id: u64) -> Result<Surface> {
        if self.part(id, "B_SPLINE_SURFACE")?.is_some() {
            return self.read_spline_surface(id);
        }
        let entity = self.entity(id)?;
        match entity.record.name.as_str() {
            "PLANE" => Ok(Surface::Plane(self.read_frame(entity.reference(1)?)?)),
            "B_SPLINE_SURFACE_WITH_KNOTS" => self.read_spline_surface(id),
            "SURFACE_OF_LINEAR_EXTRUSION" | "SURFACE_OF_REVOLUTION" => self.read_swept(&entity),
            "CYLINDRICAL_SURFACE" => Ok(Surface::Cylinder {
                frame: self.read_frame(entity.reference(1)?)?,
                radius: entity.length(2, self.unit)?,
            }),
            "SPHERICAL_SURFACE" => Ok(Surface::Sphere {
                frame: self.read_frame(entity.reference(1)?)?,
                radius: entity.length(2, self.unit)?,
            }),
            "CONICAL_SURFACE" => {
                let half_angle = entity.number(3)? * self.angle_unit;
                if !(half_angle > 0.0 && half_angle < FRAC_PI_2) {
                    return entity.wrong(3, "angle between 0 and 90°");
                }
                // The radius may be zero if the frame is at the tip.
                let radius = entity.number(2)? * self.unit;
                if radius < 0.0 {
                    return entity.wrong(2, "a radius");
                }
                Ok(Surface::Cone(Cone {
                    frame: self.read_frame(entity.reference(1)?)?,
                    radius,
                    half_angle,
                }))
            }
            "TOROIDAL_SURFACE" => {
                let (major, minor) = (entity.length(2, self.unit)?, entity.length(3, self.unit)?);
                if major <= minor {
                    return unsupported(format!("tori without a hole (#{id})"));
                }
                Ok(Surface::Torus {
                    frame: self.read_frame(entity.reference(1)?)?,
                    major,
                    minor,
                })
            }
            other => unsupported(format!("surface type {other} (#{id})")),
        }
    }

    fn read_frame(&self, id: u64) -> Result<Frame> {
        let entity = self.typed_entity(id, "AXIS2_PLACEMENT_3D")?;
        let direction = |index| match entity.value(index)? {
            Value::Unset => Ok(None),
            _ => self.read_direction(entity.reference(index)?).map(Some),
        };
        let origin = self.read_point(entity.reference(1)?)?;
        let z = direction(2)?.unwrap_or(self.placement.z);
        let x = direction(3)?.unwrap_or(self.placement.x);
        match Frame::new(origin, z, Some(x)) {
            Some(frame) => Ok(frame),
            None => invalid(format!("axis of #{id} without direction")),
        }
    }

    fn read_point(&self, id: u64) -> Result<Point> {
        let point = self.typed_entity(id, "CARTESIAN_POINT")?.point(1)?;
        Ok(self.placement.global(scale(point, self.unit)))
    }

    fn read_vertex(&mut self, id: u64) -> Result<usize> {
        if let Some(&index) = self.vertices.get(&id) {
            return Ok(index);
        }
        let entity = self.typed_entity(id, "VERTEX_POINT")?;
        let point = self.read_point(entity.reference(1)?)?;
        self.solid.vertices.push(point);
        let index = self.solid.vertices.len() - 1;
        self.vertices.insert(id, index);
        Ok(index)
    }

    fn read_edge(&mut self, id: u64) -> Result<usize> {
        if let Some(&index) = self.edges.get(&id) {
            return Ok(index);
        }
        let entity = self.typed_entity(id, "EDGE_CURVE")?;
        let start = self.read_vertex(entity.reference(1)?)?;
        let end = self.read_vertex(entity.reference(2)?)?;
        let same_direction = entity.flag(4)?;
        let points = [start, end].map(|v| self.solid.vertices[v]);
        let curve = self.read_curve(entity.reference(3)?, points, start == end, same_direction)?;
        // Vertices that miss their curve would leave gaps between faces.
        // Gaps between short edges are as wide as elsewhere.
        let size = distance(points[0], points[1])
            .max(curve.length())
            .max(self.extent);
        for (t, point) in [(0.0, points[0]), (1.0, points[1])] {
            if distance(curve.point(t), point) > 1e-4 * size {
                return invalid(format!("edge #{id} not connected to its vertices"));
            }
        }
        self.solid.edges.push(Edge {
            curve,
            vertices: [start, end],
            mesh_size: None,
        });
        let index = self.solid.edges.len() - 1;
        self.edges.insert(id, index);
        Ok(index)
    }

    fn read_curve(
        &self,
        id: u64,
        [start, end]: [Point; 2],
        closed: bool,
        same_direction: bool,
    ) -> Result<Curve> {
        if let Some(curve) = self.read_spline_curve(id)? {
            let [mut from, mut to] = [start, end].map(|point| curve.project(point));
            if curve.is_closed() {
                let [low, high] = curve.range();
                // The part between two points of a closed curve depends on the
                // direction, and may include the place where it closes.
                let (first, last) = if same_direction {
                    (from, &mut to)
                } else {
                    (to, &mut from)
                };
                let least = if closed { 1e-9 * (high - low) } else { 0.0 };
                if *last <= first + least {
                    *last += high - low;
                }
            } else if closed {
                return invalid(format!("spline #{id} open, but edge closed"));
            }
            return Ok(Curve::Spline {
                curve: Arc::new(curve),
                start: from,
                end: to,
            });
        }
        let entity = self.entity(id)?;
        let radii = match entity.record.name.as_str() {
            "LINE" if closed => return invalid(format!("line #{id} with zero length")),
            "LINE" => return Ok(Curve::Line { start, end }),
            // These wrap a curve in space together with its images on the surfaces.
            "SURFACE_CURVE" | "SEAM_CURVE" | "INTERSECTION_CURVE" => {
                let curve = entity.reference(1)?;
                if matches!(
                    self.entity(curve)?.record.name.as_str(),
                    "SURFACE_CURVE" | "SEAM_CURVE" | "INTERSECTION_CURVE"
                ) {
                    return invalid(format!("#{id}: nested surface curve"));
                }
                return self.read_curve(curve, [start, end], closed, same_direction);
            }
            "CIRCLE" => [entity.length(2, self.unit)?; 2],
            "ELLIPSE" => [entity.length(2, self.unit)?, entity.length(3, self.unit)?],
            "HYPERBOLA" | "PARABOLA" if closed => {
                return invalid(format!("open curve #{id}, but edge closed"));
            }
            "HYPERBOLA" | "PARABOLA" => return self.read_open_conic(&entity, [start, end]),
            other => return unsupported(format!("edge type {other} (#{id})")),
        };
        let frame = self.read_frame(entity.reference(1)?)?;
        let angle = |point| {
            let [x, y, _] = frame.local(point);
            (y / radii[1]).atan2(x / radii[0])
        };
        let start_angle = angle(start);
        let direction = if same_direction { 1.0 } else { -1.0 };
        let sweep = if closed {
            TAU
        } else {
            ((angle(end) - start_angle) * direction).rem_euclid(TAU)
        };
        Ok(Curve::Arc {
            center: frame.origin,
            x: scale(frame.x, radii[0]),
            y: scale(frame.y, radii[1]),
            start_angle,
            sweep: direction * sweep,
        })
    }
}
