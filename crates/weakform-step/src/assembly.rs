//! The solids of an assembly and their places in it.

use std::collections::{HashMap, HashSet};

use weakform_geometry::Frame;
use weakform_geometry::vector::sub;

use crate::parser::Value;
use crate::{Entity, Reader, Result, invalid};

pub(crate) const IDENTITY: Frame = Frame {
    origin: [0.0; 3],
    x: [1.0, 0.0, 0.0],
    y: [0.0, 1.0, 0.0],
    z: [0.0, 0.0, 1.0],
};

/// Deeper assemblies are assumed to contain themselves.
const MAX_DEPTH: usize = 50;
const MAX_INSTANCES: usize = 10_000;

/// A solid at one of its places.
pub(crate) struct Instance {
    pub solid: u64,
    pub name: String,
    /// Moves points of the solid to their place.
    pub placement: Frame,
}

/// Movement that applies `first` and then `second`.
fn combine(second: &Frame, first: &Frame) -> Frame {
    let turn = |direction| sub(second.global(direction), second.origin);
    Frame {
        origin: second.global(first.origin),
        x: turn(first.x),
        y: turn(first.y),
        z: turn(first.z),
    }
}

/// The movement that takes one frame to another.
fn movement(from: &Frame, to: &Frame) -> Frame {
    let image = |point| to.global(from.local(point));
    let origin = image([0.0; 3]);
    let axis = |direction| sub(image(direction), origin);
    Frame {
        origin,
        x: axis(IDENTITY.x),
        y: axis(IDENTITY.y),
        z: axis(IDENTITY.z),
    }
}

/// Shapes that are described by several representations count as one.
#[derive(Default)]
struct Shapes {
    same: HashMap<u64, u64>,
}

impl Shapes {
    fn find(&self, mut id: u64) -> u64 {
        while let Some(&other) = self.same.get(&id) {
            id = other;
        }
        id
    }

    fn unite(&mut self, a: u64, b: u64) {
        let (a, b) = (self.find(a), self.find(b));
        if a != b {
            self.same.insert(a, b);
        }
    }
}

/// Finds all places of the given solids.
pub(crate) fn instances(reader: &Reader<'_>, solids: &[u64]) -> Result<Vec<Instance>> {
    let mut shapes = Shapes::default();
    // Places of shapes within others: the inner shape, the outer one, and the movement.
    let mut relations = Vec::new();
    for id in reader.find_all("REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION") {
        relations.push(id);
    }
    for id in reader.find_all("SHAPE_REPRESENTATION_RELATIONSHIP") {
        if let [record] = reader.records(id)? {
            let entity = Entity { id, record };
            shapes.unite(entity.reference(2)?, entity.reference(3)?);
        }
    }
    let products = Products::new(reader)?;
    let mut parents: HashMap<u64, Vec<(u64, Frame)>> = HashMap::new();
    for id in relations {
        let (Some(relation), Some(transformation)) = (
            reader.part(id, "REPRESENTATION_RELATIONSHIP")?,
            reader.part(id, "REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION")?,
        ) else {
            return invalid(format!("#{id} is incomplete"));
        };
        let ends = [relation.reference(2)?, relation.reference(3)?].map(|end| shapes.find(end));
        let transformation =
            reader.typed_entity(transformation.reference(0)?, "ITEM_DEFINED_TRANSFORMATION")?;
        let frames = [
            reader.read_frame(transformation.reference(2)?)?,
            reader.read_frame(transformation.reference(3)?)?,
        ];
        // The first shape should be the inner one, but some programs swap them.
        let is_swapped = products
            .outer_shape
            .get(&id)
            .is_some_and(|&outer| shapes.find(outer) == ends[0] && ends[0] != ends[1]);
        let (inner, outer) = if is_swapped { (1, 0) } else { (0, 1) };
        parents
            .entry(ends[inner])
            .or_default()
            .push((ends[outer], movement(&frames[inner], &frames[outer])));
    }

    // Shapes that list the solids, or other shapes, among their items.
    let mut owners: HashMap<u64, Vec<u64>> = HashMap::new();
    for (&id, records) in reader.instances {
        for record in records {
            let is_shape = record.name.ends_with("REPRESENTATION");
            if let (true, Some(Value::List(items))) = (is_shape, record.values.get(1)) {
                for item in items {
                    if let Value::Reference(item) = item {
                        owners.entry(*item).or_default().push(shapes.find(id));
                    }
                }
            }
        }
    }
    owners.values_mut().for_each(|owners| {
        owners.sort_unstable();
        owners.dedup();
    });
    for id in reader.find_all("MAPPED_ITEM") {
        let item = reader.entity(id)?;
        let map = reader.typed_entity(item.reference(1)?, "REPRESENTATION_MAP")?;
        let from = reader.read_frame(map.reference(0)?)?;
        let to = reader.read_frame(item.reference(2)?)?;
        let inner = shapes.find(map.reference(1)?);
        for &outer in owners.get(&id).into_iter().flatten() {
            let place = (outer, movement(&from, &to));
            parents.entry(inner).or_default().push(place);
        }
    }

    let mut result: Vec<Instance> = Vec::new();
    for &solid in solids {
        let own_name = match reader.entity(solid)?.value(0)? {
            Value::Text(name) if !matches!(name.trim(), "" | "NONE") => Some(name.clone()),
            _ => None,
        };
        let mut places = Vec::new();
        match owners.get(&solid) {
            None => places.push((IDENTITY, None)),
            Some(shapes_with_solid) => {
                for &shape in shapes_with_solid {
                    let name = products
                        .names
                        .iter()
                        .find(|(id, _)| shapes.find(*id) == shape);
                    let mut found = Vec::new();
                    collect(&parents, shape, IDENTITY, 0, &mut found)?;
                    let name = name.map(|(_, name)| name.clone());
                    places.extend(found.into_iter().map(|place| (place, name.clone())));
                }
            }
        }
        for (placement, product) in places {
            let name = own_name.clone().or(product);
            result.push(Instance {
                solid,
                name: name.map_or_else(|| "solid".to_owned(), |name| simple_name(&name)),
                placement,
            });
        }
    }
    number_equal_names(&mut result);
    Ok(result)
}

/// Follows a shape through all assemblies that contain it.
fn collect(
    parents: &HashMap<u64, Vec<(u64, Frame)>>,
    shape: u64,
    placement: Frame,
    depth: usize,
    found: &mut Vec<Frame>,
) -> Result<()> {
    if depth > MAX_DEPTH || found.len() > MAX_INSTANCES {
        return invalid("the assembly contains itself or is too large");
    }
    match parents.get(&shape) {
        None => found.push(placement),
        Some(parents_of_shape) => {
            for (parent, movement) in parents_of_shape {
                let placement = combine(movement, &placement);
                collect(parents, *parent, placement, depth + 1, found)?;
            }
        }
    }
    Ok(())
}

/// Replaces everything but letters, digits and underscores.
fn simple_name(name: &str) -> String {
    let valid = |c: char| if c.is_alphanumeric() { c } else { '_' };
    name.trim().chars().map(valid).collect()
}

fn number_equal_names(instances: &mut [Instance]) {
    let mut counts: HashMap<String, usize> = HashMap::new();
    for instance in instances.iter() {
        *counts.entry(instance.name.clone()).or_default() += 1;
    }
    let mut taken: HashSet<String> = HashSet::new();
    let unique = counts.iter().filter(|(_, count)| **count == 1);
    taken.extend(unique.map(|(name, _)| name.clone()));
    for instance in instances {
        if counts[&instance.name] > 1 {
            let candidates = (1..).map(|number| format!("{}_{number}", instance.name));
            let free = candidates.into_iter().find(|name| !taken.contains(name));
            instance.name = free.expect("there are enough numbers");
            taken.insert(instance.name.clone());
        }
    }
}

/// Information about the products whose shapes a file describes.
#[derive(Default)]
struct Products {
    /// Shapes with the names of their products.
    names: Vec<(u64, String)>,
    /// The shape of the assembly in which each relation places another shape.
    outer_shape: HashMap<u64, u64>,
}

impl Products {
    fn new(reader: &Reader<'_>) -> Result<Self> {
        let mut result = Products::default();
        // Shapes by product definition.
        let mut shape_of = HashMap::new();
        for id in reader.find_all("SHAPE_DEFINITION_REPRESENTATION") {
            let entity = reader.entity(id)?;
            let definition = entity.reference(0)?;
            let Ok(definition) = reader.typed_entity(definition, "PRODUCT_DEFINITION_SHAPE") else {
                continue;
            };
            let (definition, shape) = (definition.reference(2)?, entity.reference(1)?);
            shape_of.insert(definition, shape);
            if let Some(name) = product_name(reader, definition) {
                result.names.push((shape, name));
            }
        }
        for id in reader.find_all("CONTEXT_DEPENDENT_SHAPE_REPRESENTATION") {
            let entity = reader.entity(id)?;
            let usage = reader
                .entity(entity.reference(1)?)
                .and_then(|shape| reader.entity(shape.reference(2)?));
            if let Ok(usage) = usage
                && usage.record.name == "NEXT_ASSEMBLY_USAGE_OCCURRENCE"
                && let Some(&shape) = shape_of.get(&usage.reference(3)?)
            {
                result.outer_shape.insert(entity.reference(0)?, shape);
            }
        }
        Ok(result)
    }
}

fn product_name(reader: &Reader<'_>, definition: u64) -> Option<String> {
    let formation = reader.entity(definition).ok()?.reference(2).ok()?;
    let product = reader.entity(formation).ok()?.reference(2).ok()?;
    let product = reader.typed_entity(product, "PRODUCT").ok()?;
    [1, 0]
        .into_iter()
        .find_map(|index| match product.value(index) {
            Ok(Value::Text(name)) if !name.trim().is_empty() => Some(name.clone()),
            _ => None,
        })
}
