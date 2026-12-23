//! Import of solids from STEP files.
//!
//! Supported are single solids bounded by planes, cylinders, cones, spheres and
//! tori, with lines, circles and ellipses as edges. Everything else is reported as an error.

mod parser;

use std::collections::{HashMap, HashSet};
use std::f64::consts::{FRAC_PI_2, TAU};

use parser::{Instances, Record, Value};
use weakform_geometry::vector::{Point, distance, scale};
use weakform_geometry::{Cone, Curve, Edge, EdgeUse, Face, Frame, Solid, Surface};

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
            StepError::Unsupported(message) => write!(f, "not supported yet: {message}"),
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

/// Reads the solid in a STEP file. Lengths are converted to meters.
pub fn read_step(text: &[u8]) -> Result<Solid> {
    let instances = parser::parse(text)?;
    let mut reader = Reader {
        instances: &instances,
        unit: 1.0,
        angle_unit: 1.0,
        solid: Solid::default(),
        vertices: HashMap::new(),
        edges: HashMap::new(),
    };
    reader.unit = match reader.assigned_unit("LENGTH_UNIT")? {
        Some(size) => size,
        None => return invalid("the unit of length is missing"),
    };
    reader.angle_unit = reader.assigned_unit("PLANE_ANGLE_UNIT")?.unwrap_or(1.0);
    reader.read_solid()?;
    reader.solid.validate().map_err(StepError::Invalid)?;
    Ok(reader.solid)
}

struct Reader<'a> {
    instances: &'a Instances,
    /// Length of one file unit in meters.
    unit: f64,
    /// Angle of one file unit in radians.
    angle_unit: f64,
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

impl<'a> Entity<'a> {
    fn value(&self, index: usize) -> Result<&'a Value> {
        match self.record.values.get(index) {
            Some(value) => Ok(value),
            None => invalid(format!("#{} has too few values", self.id)),
        }
    }

    fn wrong<T>(&self, index: usize, expected: &str) -> Result<T> {
        invalid(format!(
            "value {} of #{} ({}) is not {expected}",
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
            _ => self.wrong(index, "a positive length"),
        }
    }

    fn flag(&self, index: usize) -> Result<bool> {
        match self.value(index)? {
            Value::Enumeration(name) if name == "T" => Ok(true),
            Value::Enumeration(name) if name == "F" => Ok(false),
            _ => self.wrong(index, "true or false"),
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
                _ => self.wrong(index, "a list of references"),
            })
            .collect()
    }

    fn point(&self, index: usize) -> Result<Point> {
        if let Value::List(values) = self.value(index)?
            && let [Value::Number(x), Value::Number(y), Value::Number(z)] = values[..]
        {
            return Ok([x, y, z]);
        }
        self.wrong(index, "a list of three numbers")
    }
}

impl<'a> Reader<'a> {
    fn records(&self, id: u64) -> Result<&'a [Record]> {
        match self.instances.get(&id) {
            Some(records) => Ok(records),
            None => invalid(format!("#{id} does not exist")),
        }
    }

    /// Looks up an instance that consists of a single record.
    fn entity(&self, id: u64) -> Result<Entity<'a>> {
        match self.records(id)? {
            [record] => Ok(Entity { id, record }),
            records => {
                let names: Vec<_> = records.iter().map(|r| r.name.as_str()).collect();
                unsupported(format!("geometry of type {} (#{id})", names.join("+")))
            }
        }
    }

    fn typed_entity(&self, id: u64, name: &str) -> Result<Entity<'a>> {
        let entity = self.entity(id)?;
        if entity.record.name == name {
            Ok(entity)
        } else {
            invalid(format!("#{id} is {} instead of {name}", entity.record.name))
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
                        return unsupported(format!("files with several units of type {kind}"));
                    }
                    found = Some(size);
                }
            }
        }
        Ok(found)
    }

    fn unit_size(&self, id: u64, depth: usize) -> Result<f64> {
        if depth > 8 {
            return invalid(format!("the definition of unit #{id} is circular"));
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
                            other => unsupported(format!("the unit prefix {other}")),
                        },
                        _ => entity.wrong(offset, "a unit prefix"),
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
        invalid(format!("unit #{id} is not defined"))
    }

    fn read_solid(&mut self) -> Result<()> {
        let mut solids = self.find_all("MANIFOLD_SOLID_BREP");
        let with_voids = self.find_all("BREP_WITH_VOIDS");
        solids.extend(&with_voids);
        let id = match solids[..] {
            [id] => id,
            [] => return invalid("the file contains no solid"),
            _ => return unsupported(format!("files with several solids ({})", solids.len())),
        };
        let entity = self.entity(id)?;
        let mut shells = vec![entity.reference(1)?];
        if with_voids.contains(&id) {
            for void in entity.references(2)? {
                // Loop orientations are not used, so neither is that of the shell.
                shells.push(
                    self.typed_entity(void, "ORIENTED_CLOSED_SHELL")?
                        .reference(2)?,
                );
            }
        }
        let mut names = HashSet::new();
        for shell in shells {
            for face in self.typed_entity(shell, "CLOSED_SHELL")?.references(1)? {
                let default_name = format!("face_{}", self.solid.faces.len() + 1);
                let mut face = self.read_face(face, &default_name)?;
                if !names.insert(face.name.clone()) {
                    face.name = default_name;
                    if !names.insert(face.name.clone()) {
                        return invalid(format!("the name {} is used twice", face.name));
                    }
                }
                self.solid.faces.push(face);
            }
        }
        Ok(())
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
                return invalid(format!("#{} is not the boundary of a face", bound.id));
            }
            let boundary = self.entity(bound.reference(1)?)?;
            if boundary.record.name == "VERTEX_LOOP" {
                // Marks the tip of a cone or a point of a closed surface.
                continue;
            }
            if boundary.record.name != "EDGE_LOOP" {
                return unsupported(format!("boundaries of type {}", boundary.record.name));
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
        })
    }

    fn read_surface(&self, id: u64) -> Result<Surface> {
        let entity = self.entity(id)?;
        match entity.record.name.as_str() {
            "PLANE" => Ok(Surface::Plane(self.read_frame(entity.reference(1)?)?)),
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
                    return entity.wrong(3, "an angle between 0 and 90 degrees");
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
            other => unsupported(format!("surfaces of type {other} (#{id})")),
        }
    }

    fn read_frame(&self, id: u64) -> Result<Frame> {
        let entity = self.typed_entity(id, "AXIS2_PLACEMENT_3D")?;
        let direction = |index| match entity.value(index)? {
            Value::Unset => Ok(None),
            _ => self
                .typed_entity(entity.reference(index)?, "DIRECTION")?
                .point(1)
                .map(Some),
        };
        let origin = self.read_point(entity.reference(1)?)?;
        let z = direction(2)?.unwrap_or([0.0, 0.0, 1.0]);
        let x = direction(3)?.unwrap_or([1.0, 0.0, 0.0]);
        match Frame::new(origin, z, Some(x)) {
            Some(frame) => Ok(frame),
            None => invalid(format!("the axis of #{id} has no direction")),
        }
    }

    fn read_point(&self, id: u64) -> Result<Point> {
        let point = self.typed_entity(id, "CARTESIAN_POINT")?.point(1)?;
        Ok(scale(point, self.unit))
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
        let size = distance(points[0], points[1]).max(curve.length());
        for (t, point) in [(0.0, points[0]), (1.0, points[1])] {
            if distance(curve.point(t), point) > 1e-4 * size {
                return invalid(format!("edge #{id} does not end at its vertices"));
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
        let entity = self.entity(id)?;
        let radii = match entity.record.name.as_str() {
            "LINE" if closed => return invalid(format!("line #{id} starts where it ends")),
            "LINE" => return Ok(Curve::Line { start, end }),
            // These wrap a curve in space together with its images on the surfaces.
            "SURFACE_CURVE" | "SEAM_CURVE" => {
                let curve = entity.reference(1)?;
                if matches!(
                    self.entity(curve)?.record.name.as_str(),
                    "SURFACE_CURVE" | "SEAM_CURVE"
                ) {
                    return invalid(format!("#{id} is based on another surface curve"));
                }
                return self.read_curve(curve, [start, end], closed, same_direction);
            }
            "CIRCLE" => [entity.length(2, self.unit)?; 2],
            "ELLIPSE" => [entity.length(2, self.unit)?, entity.length(3, self.unit)?],
            other => return unsupported(format!("edges of type {other} (#{id})")),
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
