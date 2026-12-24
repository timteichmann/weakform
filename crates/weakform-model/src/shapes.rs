//! Solids that are described in the model file and combined with imported ones.

use std::collections::HashMap;
use std::path::Path;
use std::rc::Rc;

use weakform_geometry::vector::Point;
use weakform_geometry::{Body, Frame, Solid};
use weakform_mesh::{LooseSurface, MeshOptions};
use weakform_solids::{
    block, cone, cylinder, difference, intersection, sphere, together, torus, union,
};
use weakform_step::{StepError, read_step_faces, read_step_with_repairs};
use weakform_stl::{StlError, read_stl, read_stl_triangles};

use crate::ModelError;
use crate::document::{Document, Entry, Section};
use crate::formula::{Names, split_list};
use crate::setup::unknown;

const KINDS: [&str; 11] = [
    "box",
    "cylinder",
    "cone",
    "sphere",
    "torus",
    "step",
    "stl",
    "copy",
    "union",
    "difference",
    "intersection",
];

/// Reads the solids of an imported file. `notes` tell what was changed to close gaps.
pub(crate) fn import(
    entry: &Entry,
    section: &Section,
    names: &Names,
    directory: &Path,
    notes: &mut Vec<String>,
) -> Result<Solid, ModelError> {
    let data = read_file(entry, directory)?;
    // Only a base shape can be wrapped.
    let hint = if section.path.len() == 1 {
        WRAP_HINT
    } else {
        ""
    };
    if entry.key == "step" {
        let (solid, repairs) = read_step_with_repairs(&data).map_err(|error| match error {
            StepError::Invalid(_) => entry.error(format!("{error}{hint}")),
            _ => entry.error(error),
        })?;
        notes.extend(repairs.notes());
        return Ok(solid);
    }
    // The files do not tell their unit.
    let unit = section.require("unit")?.positive(names)?;
    read_stl(&data, unit).map_err(|error| match error {
        StlError::Invalid(_) => entry.error(format!("{error}{hint}")),
        _ => entry.error(error),
    })
}

/// Added to errors that wrapping avoids.
pub(crate) const WRAP_HINT: &str = "; \"wrap\" closes defects";

fn read_file(entry: &Entry, directory: &Path) -> Result<Vec<u8>, ModelError> {
    let path = directory.join(&entry.value);
    std::fs::read(&path).map_err(|error| entry.error(format!("{}: {error}", path.display())))
}

/// Reads the faces of a file that need not enclose a volume, as triangles suitable for
/// wrapping with a width.
pub(crate) fn import_surface(
    entry: &Entry,
    section: &Section,
    names: &Names,
    directory: &Path,
    width: f64,
) -> Result<LooseSurface, ModelError> {
    let data = read_file(entry, directory)?;
    if entry.key == "step" {
        let solid = read_step_faces(&data).map_err(|error| entry.error(error))?;
        let options = MeshOptions::with_size(TRIANGLES * width);
        return Ok(LooseSurface::new(&solid, &options));
    }
    let unit = section.require("unit")?.positive(names)?;
    let triangles = read_stl_triangles(&data, unit).map_err(|error| entry.error(error))?;
    Ok(LooseSurface::from_triangles(&triangles))
}

/// The size of triangles on faces that are wrapped, relative to the width.
const TRIANGLES: f64 = 3.0;

/// The solid that consists of the shapes listed in an entry.
pub(crate) fn build_shapes(
    entry: &Entry,
    document: &Document,
    names: &Names,
    directory: &Path,
    notes: &mut Vec<String>,
) -> Result<Rc<Solid>, ModelError> {
    let mut builder = Builder {
        sections: document.subsections("shape").collect(),
        names,
        directory,
        known: HashMap::new(),
        started: Vec::new(),
        notes,
    };
    let solids = builder.operands(entry, 1)?;
    let mut bodies: Vec<&str> = Vec::new();
    for body in solids.iter().flat_map(|solid| &solid.bodies) {
        if bodies.contains(&body.name.as_str()) {
            return Err(entry.error(format!("Duplicate body name \"{}\"", body.name)));
        }
        bodies.push(&body.name);
    }
    if let [solid] = &solids[..] {
        return Ok(Rc::clone(solid));
    }
    let solids: Vec<&Solid> = solids.iter().map(Rc::as_ref).collect();
    let result = together(&solids).map_err(|error| entry.error(error))?;
    Ok(Rc::new(result))
}

struct Builder<'a> {
    sections: Vec<&'a Section>,
    names: &'a Names,
    directory: &'a Path,
    known: HashMap<String, Rc<Solid>>,
    /// Shapes that wait for others.
    started: Vec<String>,
    notes: &'a mut Vec<String>,
}

impl Builder<'_> {
    /// The shapes listed in an entry, of which there must be some.
    fn operands(&mut self, entry: &Entry, least: usize) -> Result<Vec<Rc<Solid>>, ModelError> {
        let list = split_list(&entry.value);
        if list.len() < least || list.iter().any(|name| name.is_empty()) {
            let message = match least {
                1 => "Shape names required",
                _ => "At least two shapes required",
            };
            return Err(entry.error(message));
        }
        list.into_iter()
            .map(|name| self.shape(name, entry))
            .collect()
    }

    /// The shape with a name that is used in an entry.
    fn shape(&mut self, name: &str, user: &Entry) -> Result<Rc<Solid>, ModelError> {
        if let Some(solid) = self.known.get(name) {
            return Ok(Rc::clone(solid));
        }
        let mut sections = self.sections.iter();
        let section = sections.find(|section| section.path[1] == name);
        let Some(&section) = section else {
            let names = self.sections.iter().map(|section| section.path[1].clone());
            return Err(user.error(unknown("shape", name, &names.collect::<Vec<_>>())));
        };
        if self.started.iter().any(|other| other == name) {
            return Err(user.error(format!("Shape \"{name}\" contains itself")));
        }
        self.started.push(name.to_owned());
        let mut solid = self.create(section)?;
        self.started.pop();
        if let Some(place) = self.place(section)? {
            solid = solid.placed(&place);
        }
        if let Some(entry) = section.get("size") {
            let size = entry.positive(self.names)?;
            for face in &mut solid.faces {
                face.mesh_size = Some(size);
            }
        }
        let solid = Rc::new(solid);
        self.known.insert(name.to_owned(), Rc::clone(&solid));
        Ok(solid)
    }

    fn create(&mut self, section: &Section) -> Result<Solid, ModelError> {
        let name = &section.path[1];
        let mut chosen = KINDS.iter().filter_map(|kind| section.get(kind));
        let Some(entry) = chosen.next() else {
            let message = format!("[{}]: one of {} required", section.name(), KINDS.join(", "));
            return Err(ModelError::new(section.line, message));
        };
        if let Some(second) = chosen.next() {
            return Err(second.error("Only one shape type allowed"));
        }
        let point = |numbers: &[f64]| -> Point { [numbers[0], numbers[1], numbers[2]] };
        let numbers = |count: usize| entry.numbers(self.names, count);
        let simple = match entry.key.as_str() {
            "box" => {
                let n = numbers(6)?;
                block(name, point(&n), point(&n[3..]))
            }
            "cylinder" => {
                let n = numbers(7)?;
                cylinder(name, point(&n), point(&n[3..]), n[6])
            }
            "cone" => {
                let n = numbers(8)?;
                cone(name, point(&n), point(&n[3..]), [n[6], n[7]])
            }
            "sphere" => {
                let n = numbers(4)?;
                sphere(name, point(&n), n[3])
            }
            "torus" => {
                let n = numbers(8)?;
                torus(name, point(&n), point(&n[3..]), n[6], n[7])
            }
            "step" | "stl" => {
                let mut solid = import(entry, section, self.names, self.directory, self.notes)?;
                rename(&mut solid, name, None);
                return Ok(solid);
            }
            "copy" => {
                let original = self.shape(&entry.value, entry)?;
                let mut solid = Solid::clone(&original);
                rename(&mut solid, name, Some(&entry.value));
                return Ok(solid);
            }
            kind => {
                let solids = self.operands(entry, 2)?;
                let solids: Vec<&Solid> = solids.iter().map(Rc::as_ref).collect();
                let result = match kind {
                    "union" => union(name, &solids),
                    "difference" => difference(name, &solids),
                    _ => intersection(name, &solids),
                };
                return result.map_err(|error| entry.error(error));
            }
        };
        simple.ok_or_else(|| entry.error("Shape has zero volume"))
    }

    /// Where a shape is moved to. It is turned around the origin before.
    fn place(&self, section: &Section) -> Result<Option<Frame>, ModelError> {
        let mut place = None;
        if let Some(entry) = section.get("turn") {
            let n = entry.numbers(self.names, 4)?;
            let frame = Frame::rotation([n[0], n[1], n[2]], n[3].to_radians());
            place = Some(frame.ok_or_else(|| entry.error("Non-zero axis direction required"))?);
        }
        if let Some(entry) = section.get("move") {
            let n = entry.numbers(self.names, 3)?;
            place.get_or_insert_with(Frame::identity).origin = [n[0], n[1], n[2]];
        }
        Ok(place)
    }
}

/// Gives the bodies and faces of a solid names that start with the one of its shape,
/// instead of that of the shape that it is a copy of.
fn rename(solid: &mut Solid, name: &str, original: Option<&str>) {
    let renamed = |old: &str| match original.and_then(|original| old.strip_prefix(original)) {
        Some(rest) if rest.is_empty() || rest.starts_with('_') => format!("{name}{rest}"),
        _ => format!("{name}_{old}"),
    };
    for face in &mut solid.faces {
        face.name = renamed(&face.name);
    }
    match &mut solid.bodies[..] {
        [] => solid.bodies.push(Body {
            name: name.to_owned(),
            faces: (0..solid.faces.len()).collect(),
        }),
        [body] => name.clone_into(&mut body.name),
        bodies => {
            for body in bodies {
                body.name = renamed(&body.name);
            }
        }
    }
}
