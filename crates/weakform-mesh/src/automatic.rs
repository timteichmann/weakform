//! Sizes of cells that follow from the shape of the geometry.
//!
//! A first mesh is made with sizes for the whole and for curved parts. It tells how thick
//! walls and gaps are and how large each domain is. The final mesh takes that into account.

use std::sync::{Arc, Mutex, PoisonError};

use weakform_geometry::hash::HashMap;
use weakform_geometry::vector::{Point, add, cross, distance, dot, norm, scale, sub};
use weakform_geometry::{Sketch, Solid};

use crate::optimize::{POOR, quality};
use crate::repeat::root;
use crate::volume::{Draft, Making, Progress, draft_solid};
use crate::{
    BoundaryId, DomainId, Mesh, MeshError, MeshOptions, SizeSource, Wishes, facet_vertices,
    mesh_periodic_solid, mesh_sketch_with,
};

/// What is meshed.
#[derive(Clone, Copy, Debug)]
pub enum Shape<'a> {
    /// A solid with pairs of boundaries that get the same triangles.
    Solid(&'a Solid, &'a [[String; 2]]),
    Sketch(&'a Sketch),
}

/// What a domain needs.
#[derive(Clone, Copy, Debug)]
pub struct DomainSizing {
    /// Largest size of the cells.
    pub ceiling: f64,
    /// Number of cells across walls and gaps.
    pub across: f64,
    /// Least number of cells along the diagonal of each separate part of its boundary, such
    /// as a hole or an obstacle.
    pub around: f64,
}

/// The rules for sizes.
#[derive(Clone, Debug)]
pub struct Sizing {
    pub options: MeshOptions,
    /// Least number of cells along the diagonal of each domain.
    pub along: f64,
    /// For each domain. Others have neither a ceiling nor thin parts.
    pub domains: Vec<DomainSizing>,
    /// Sizes that are wanted at certain places.
    pub sources: Vec<SizeSource>,
    /// The number of cells that the mesh must not exceed much.
    pub cells: usize,
    /// The number of cells for the shape alone, before its smallest details are left out.
    pub most: usize,
}

/// Why cells are smaller than the general size.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Reason {
    /// The domain is small.
    Extent,
    /// The largest size that was given for the domain.
    Ceiling,
    /// A hole or an obstacle is small.
    Obstacle,
    /// Walls or gaps with this thickness.
    Thickness(f64),
    /// Smaller sizes were wanted, but would need too many cells.
    Budget,
}

/// The smallest size in a domain for one reason.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SizeNote {
    /// None if it concerns the whole mesh.
    pub domain: Option<usize>,
    pub size: f64,
    pub reason: Reason,
}

/// Details smaller than this fraction of the general size are not resolved.
const DETAIL: f64 = 0.002;
/// Growth of the smallest size while there are too many cells.
const COARSER: f64 = 1.6;
/// The general size grows at most by that factor. Beyond it the details of the shape determine
/// the number of cells, and larger sizes save none.
const COARSEST: f64 = 2.5;
/// The details of a shape may take that many times more cells than usual.
const MOST_FOR_DETAILS: usize = 64;
/// Walls are opposite each other if the cosine between their normals is larger.
const OPPOSITE: f64 = 0.8;

/// A smaller size that is wanted somewhere.
struct Demand {
    size: f64,
    /// The volume of the cells of that size, or the area of a wall next to them.
    measure: Measure,
    reason: Reason,
    domain: usize,
}

enum Measure {
    /// All of the domain.
    Volume(f64),
    /// A facet with the number of cells to the opposite wall if there is one.
    Wall(Wall, f64),
}

impl Demand {
    /// About how many cells there are if sizes are not smaller than `floor`.
    fn cells(&self, floor: f64, dimension: usize, growth: f64) -> f64 {
        let size = self.size.max(floor);
        // Cells with sides of this length in a unit of volume.
        let density = if dimension == 2 { 2.3 } else { 8.5 };
        let power = dimension as i32;
        match &self.measure {
            Measure::Volume(volume) => density * volume / size.powi(power),
            Measure::Wall(wall, across) => {
                // Cells grow with the distance until they reach the other side.
                let layers = across.min(1.0 / (growth * f64::from(power - 1)));
                density * wall.area() * layers / size.powi(power - 1)
            }
        }
    }
}

/// Meshes that were made last, for models that differ in something else than their shape.
///
/// Everything that a mesh depends on is compared, so that one that is used again is the same
/// as a new one.
#[derive(Clone, Default)]
pub struct Meshes(Arc<Mutex<Known>>);

#[derive(Default)]
struct Known {
    first: Option<(String, First)>,
    /// The last mesh with additional sizes.
    fine: Option<(String, Arc<Mesh>)>,
    /// The last meshes, of which a model can have two.
    last: Vec<(String, Mesh, Vec<SizeNote>)>,
}

/// A mesh for the shape alone.
#[derive(Clone)]
struct First {
    mesh: Arc<Mesh>,
    /// The number of cells without flat ones, most of which vanish as shapes improve.
    cells: usize,
    options: MeshOptions,
    curve_floor: f64,
}

impl Meshes {
    /// Makes a mesh whose sizes suit the shape.
    pub fn automatic(
        &self,
        shape: Shape<'_>,
        sizing: &Sizing,
    ) -> Result<(Mesh, Vec<SizeNote>), MeshError> {
        self.find(format!("{shape:?} {sizing:?}"), || {
            mesh_automatically(shape, sizing, self)
        })
    }

    /// Like [`mesh_periodic_solid`].
    pub fn periodic_solid(
        &self,
        solid: &Solid,
        pairs: &[[String; 2]],
        options: &MeshOptions,
    ) -> Result<Mesh, MeshError> {
        let found = self.find(format!("{solid:?} {pairs:?} {options:?}"), || {
            Ok((mesh_periodic_solid(solid, pairs, options)?, Vec::new()))
        });
        found.map(|(mesh, _)| mesh)
    }

    fn known(&self) -> std::sync::MutexGuard<'_, Known> {
        self.0.lock().unwrap_or_else(PoisonError::into_inner)
    }

    fn find(
        &self,
        key: String,
        make: impl FnOnce() -> Result<(Mesh, Vec<SizeNote>), MeshError>,
    ) -> Result<(Mesh, Vec<SizeNote>), MeshError> {
        if let Some((_, mesh, notes)) = self.known().last.iter().find(|last| last.0 == key) {
            return Ok((mesh.clone(), notes.clone()));
        }
        let (mesh, notes) = make()?;
        let mut known = self.known();
        known.last.truncate(1);
        known.last.insert(0, (key, mesh.clone(), notes.clone()));
        Ok((mesh, notes))
    }
}

impl<'a> Raw<'a> {
    /// Separates a mesh from an attempt that may go on.
    fn or_failure(
        result: Result<Progress<'a>, MeshError>,
    ) -> Result<Raw<'a>, (MeshError, Option<Failure<'a>>)> {
        match result {
            Ok(Progress::Done(draft)) => Ok(Raw::Draft(Box::new(draft))),
            Ok(Progress::Stopped(making)) => {
                let shortest = making.shortest;
                let error = MeshError::TooLarge {
                    shortest,
                    needed: 0,
                };
                Err((error, Some(Failure::Stopped(making))))
            }
            Err(error) => Err(Self::failure(error)),
        }
    }

    fn failure(error: MeshError) -> (MeshError, Option<Failure<'a>>) {
        let failure = match error {
            MeshError::TooLarge { needed, .. } => Some(Failure::Needs(needed)),
            _ => None,
        };
        (error, failure)
    }
}

/// A mesh that may still need better cells.
enum Raw<'a> {
    Draft(Box<Draft<'a>>),
    Mesh(Box<Mesh>),
}

/// What is known from an attempt that needed too many vertices.
enum Failure<'a> {
    /// Fewer vertices than this are not enough.
    Needs(usize),
    /// It can go on.
    Stopped(Box<Making<'a>>),
}

impl Raw<'_> {
    fn finish(self) -> Result<Mesh, MeshError> {
        match self {
            Raw::Draft(draft) => draft.finish(),
            Raw::Mesh(mesh) => Ok(*mesh),
        }
    }
}

fn mesh_automatically(
    shape: Shape<'_>,
    sizing: &Sizing,
    meshes: &Meshes,
) -> Result<(Mesh, Vec<SizeNote>), MeshError> {
    let mut options = sizing.options;
    // Each inner vertex has about that many cells of its own.
    let (dimension, share) = match shape {
        Shape::Solid(..) => (3, 5),
        Shape::Sketch(_) => (2, 2),
    };
    let generate = |ceilings: &[f64],
                    sources: Vec<SizeSource>,
                    options: &MeshOptions,
                    curve_floor: f64,
                    cells: usize| {
        let mut wishes = Wishes {
            sources,
            floor: curve_floor,
            limit: cells / share,
            grades_from_faces: true,
            ..Wishes::default()
        };
        match shape {
            Shape::Sketch(sketch) => {
                wishes.faces = ceilings.to_vec();
                let mesh = mesh_sketch_with(sketch, options, &wishes);
                mesh.map(|mesh| Raw::Mesh(Box::new(mesh)))
                    .map_err(Raw::failure)
            }
            Shape::Solid(solid, pairs) => {
                wishes.faces = vec![f64::INFINITY; solid.faces.len()];
                for (body, &size) in solid.bodies.iter().zip(ceilings) {
                    for &face in &body.faces {
                        wishes.faces[face] = wishes.faces[face].min(size);
                    }
                }
                if solid.bodies.is_empty() {
                    let only = ceilings.first().copied();
                    wishes.faces.fill(only.unwrap_or(f64::INFINITY));
                }
                wishes.bodies = ceilings.to_vec();
                Raw::or_failure(draft_solid(solid, pairs, options, &wishes))
            }
        }
    };
    // The shape alone.
    let none = vec![f64::INFINITY; sizing.domains.len()];
    let key = format!("{shape:?} {options:?} {} {}", none.len(), sizing.most);
    let known = meshes.known().first.clone();
    let known = known.filter(|(own, _)| *own == key).map(|(_, first)| first);
    let mut most = sizing.most;
    let last = MOST_FOR_DETAILS * most;
    let mut curve_floor = DETAIL * options.size;
    // Whether more cells than allowed were needed with any of the sizes.
    let mut is_limited = false;
    let mut raw = None;
    // Attempts that needed too many cells, by their sizes.
    let mut failures: Vec<([f64; 2], Failure)> = Vec::new();
    while known.is_none() && raw.is_none() {
        let sizes = [options.size, curve_floor];
        let same = failures.iter().position(|failure| failure.0 == sizes);
        let repeat = || generate(&none, Vec::new(), &options, curve_floor, most);
        let result = match same.map(|index| failures.swap_remove(index).1) {
            Some(Failure::Needs(needed)) if needed > most / share => {
                Err(Raw::failure(MeshError::too_large(needed as f64)))
            }
            Some(Failure::Stopped(making)) => match making.go_on(most / share) {
                // Smaller sizes may help.
                Err(MeshError::NoTermination) => repeat(),
                progress => Raw::or_failure(progress),
            },
            _ => repeat(),
        };
        let result = result.map_err(|(error, failure)| {
            failures.extend(failure.map(|failure| (sizes, failure)));
            error
        });
        is_limited |= matches!(result, Err(MeshError::TooLarge { .. }));
        match result {
            // Without the finest details, places where surfaces almost touch can be easier.
            Err(MeshError::TooLarge { .. } | MeshError::NoTermination)
                if curve_floor < options.size / 3.0 =>
            {
                let shortest = match result {
                    Err(MeshError::TooLarge { shortest, .. }) => shortest,
                    _ => 0.0,
                };
                curve_floor *= 2.0 * COARSER;
                // Edges are at most about twice as long as wanted, so that nothing would change
                // if smaller sizes were left out.
                while 2.0 * curve_floor < shortest && curve_floor < options.size / 3.0 {
                    curve_floor *= 2.0 * COARSER;
                }
            }
            Err(MeshError::TooLarge { .. }) if options.size < COARSEST * sizing.options.size => {
                options.size *= COARSER;
            }
            // Sizes that suit the shape need more cells.
            Err(_) if is_limited && most < last => {
                is_limited = false;
                most *= 2;
                options.size = sizing.options.size;
                curve_floor = DETAIL * options.size;
            }
            result => raw = Some(result?),
        }
    }
    drop(failures);
    let first = known.unwrap_or_else(|| {
        let mesh = Arc::new(match &raw {
            Some(Raw::Draft(draft)) => draft.sketch(),
            Some(Raw::Mesh(mesh)) => Mesh::clone(mesh),
            None => unreachable!("the loop ends with a mesh"),
        });
        let is_flat = |&cell: &usize| quality(mesh.cell_points(cell)) < POOR;
        let flat = match mesh.dimension() {
            3 => (0..mesh.cell_count()).filter(is_flat).count(),
            _ => 0,
        };
        let first = First {
            cells: mesh.cell_count() - flat,
            mesh,
            options,
            curve_floor,
        };
        meshes.known().first = Some((key.clone(), first.clone()));
        first
    });
    let First {
        mesh: first,
        cells: first_cells,
        options,
        curve_floor,
    } = first;
    // The first mesh with better cells. If it was made earlier, this repeats it.
    let finish_first = |raw: Option<Raw>| match raw {
        Some(raw) => raw.finish(),
        None => generate(&none, Vec::new(), &options, curve_floor, usize::MAX)
            .map_err(|(error, _)| error)?
            .finish(),
    };
    let demands = find_demands(&first, sizing, &options);
    if demands.is_empty() && sizing.sources.is_empty() {
        return Ok((finish_first(raw)?, Vec::new()));
    }
    let limit = sizing.cells.max(first_cells * 13 / 10) as f64;
    let estimate = |floor: f64| {
        let cells = |demand: &Demand| demand.cells(floor, dimension, options.growth);
        demands.iter().map(cells).sum::<f64>() + first_cells as f64
    };
    // Below all wanted sizes, it would have no effect.
    let wanted = demands.iter().map(|demand| demand.size);
    let wanted = wanted.chain(sizing.sources.iter().map(|source| source.size));
    let smallest = wanted.fold(options.size, f64::min);
    let mut floor = smallest.max(DETAIL * options.size);
    while estimate(floor) > limit && floor < options.size {
        floor *= 1.05;
    }
    loop {
        let mut ceilings = none.clone();
        let mut sources = sizing.sources.clone();
        for demand in &demands {
            let size = demand.size.max(floor);
            match &demand.measure {
                Measure::Volume(_) => {
                    ceilings[demand.domain] = ceilings[demand.domain].min(size);
                }
                Measure::Wall(wall, _) if size < 0.9 * options.size => {
                    wall.add_sources(size, &mut sources);
                }
                Measure::Wall(..) => {}
            }
        }
        for source in &mut sources {
            source.size = source.size.max(floor);
        }
        let is_larger = |&ceiling: &f64| ceiling >= options.size;
        if sources.is_empty() && ceilings.iter().all(is_larger) {
            // This would be the first mesh again.
            return Ok((finish_first(raw)?, notes(&demands, floor, &options)));
        }
        let most = (1.5 * limit) as usize;
        // Other wishes often lead to the same sizes.
        let key = format!("{key} {options:?} {curve_floor} {ceilings:?} {sources:?} {most}");
        let known = meshes.known().fine.clone();
        if let Some((_, mesh)) = known.filter(|(own, _)| *own == key) {
            return Ok((Mesh::clone(&mesh), notes(&demands, floor, &options)));
        }
        let result = generate(&ceilings, sources, &options, curve_floor, most);
        match result.map_err(|(error, _)| error) {
            // The estimate was too low, or cells next to each other differ too much.
            Err(MeshError::TooLarge { .. } | MeshError::NoTermination) if floor < options.size => {
                floor *= COARSER;
            }
            Err(MeshError::TooLarge { .. } | MeshError::NoTermination) => {
                return Ok((finish_first(raw)?, notes(&demands, floor, &options)));
            }
            result => {
                let mesh = result?.finish()?;
                meshes.known().fine = Some((key, Arc::new(mesh.clone())));
                return Ok((mesh, notes(&demands, floor, &options)));
            }
        }
    }
}

/// The smallest size for each domain and kind of reason.
fn notes(demands: &[Demand], floor: f64, options: &MeshOptions) -> Vec<SizeNote> {
    let mut notes: Vec<SizeNote> = Vec::new();
    let mut is_limited = false;
    for demand in demands {
        let size = demand.size.max(floor);
        is_limited |= demand.size < floor;
        if size >= options.size {
            continue;
        }
        let note = SizeNote {
            domain: Some(demand.domain),
            size,
            reason: demand.reason,
        };
        let kind = std::mem::discriminant(&note.reason);
        let same = notes.iter_mut().find(|other| {
            other.domain == note.domain && std::mem::discriminant(&other.reason) == kind
        });
        match same {
            None => notes.push(note),
            Some(same) => {
                let is_thinner = match (note.reason, same.reason) {
                    (Reason::Thickness(a), Reason::Thickness(b)) => a < b,
                    _ => note.size < same.size,
                };
                if is_thinner {
                    *same = note;
                }
            }
        }
    }
    if is_limited {
        notes.push(SizeNote {
            domain: None,
            size: floor.min(options.size),
            reason: Reason::Budget,
        });
    }
    notes
}

/// Finds everything that needs smaller cells than a first mesh for the shape alone.
fn find_demands(mesh: &Mesh, sizing: &Sizing, options: &MeshOptions) -> Vec<Demand> {
    let mut demands = Vec::new();
    let mut volumes = vec![0.0; mesh.domain_names().len()];
    for cell in 0..mesh.cell_count() {
        volumes[mesh.cell_domain(cell).0] += mesh.cell_measure(cell);
    }
    let mut ceilings = vec![options.size; sizing.domains.len()];
    for (index, extent) in extents(mesh).into_iter().enumerate() {
        let Some(domain) = sizing.domains.get(index) else {
            continue;
        };
        let own = extent / sizing.along;
        let (size, reason) = if own < domain.ceiling {
            (own, Reason::Extent)
        } else {
            (domain.ceiling, Reason::Ceiling)
        };
        if size < 0.9 * options.size {
            ceilings[index] = size;
            demands.push(Demand {
                size,
                measure: Measure::Volume(volumes[index]),
                reason,
                domain: index,
            });
        }
    }
    for wall in measure_walls(mesh) {
        let index = wall.domain;
        let Some(domain) = sizing.domains.get(index) else {
            continue;
        };
        let around = wall.extent / domain.around;
        let (mut size, mut reason) = (around, Reason::Obstacle);
        let mut across = f64::INFINITY;
        if let Some(thickness) = wall.thickness {
            across = domain.across;
            if thickness / across < around {
                (size, reason) = (thickness / across, Reason::Thickness(thickness));
            }
        }
        if size < 0.9 * ceilings[index] {
            demands.push(Demand {
                size,
                measure: Measure::Wall(wall, across),
                reason,
                domain: index,
            });
        }
    }
    demands
}

/// The diagonals of the domains.
fn extents(mesh: &Mesh) -> Vec<f64> {
    let mut boxes = vec![([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]); mesh.domain_names().len()];
    for cell in 0..mesh.cell_count() {
        let (low, high) = &mut boxes[mesh.cell_domain(cell).0];
        for &vertex in mesh.cell_vertices(cell) {
            let point = mesh.vertices()[vertex];
            *low = std::array::from_fn(|i| low[i].min(point[i]));
            *high = std::array::from_fn(|i| high[i].max(point[i]));
        }
    }
    boxes
        .iter()
        .map(|&(low, high)| distance(low, high))
        .collect()
}

/// A facet as seen from a domain.
struct Wall {
    corners: Vec<Point>,
    domain: usize,
    /// The diagonal of all facets that are connected with it.
    extent: f64,
    /// The distance to an opposite wall.
    thickness: Option<f64>,
}

impl Wall {
    /// The area of a triangle or the length of a segment.
    fn area(&self) -> f64 {
        match self.corners[..] {
            [a, b, c] => norm(cross(sub(b, a), sub(c, a))) / 2.0,
            [a, b] => distance(a, b),
            _ => 0.0,
        }
    }

    /// Covers the facet with places that need a size.
    fn add_sources(&self, size: f64, sources: &mut Vec<SizeSource>) {
        // Beyond that number, there would be far too many cells anyway.
        const MOST: f64 = 50.0;
        let corner = |i: usize| self.corners[i % self.corners.len()];
        let sides = (0..self.corners.len()).map(|i| distance(corner(i), corner(i + 1)));
        let longest = sides.fold(0.0, f64::max);
        let count = (longest / (2.0 * size)).ceil().clamp(1.0, MOST) as usize;
        let step = 1.0 / count as f64;
        let reach = 0.6 * longest * step;
        let mut add_source = |weights: &[f64]| {
            let parts = self.corners.iter().zip(weights);
            let point = parts.fold([0.0; 3], |sum, (&p, &w)| add(sum, scale(p, w)));
            sources.push(SizeSource { point, size, reach });
        };
        for i in 0..count {
            let u = (i as f64 + 1.0 / self.corners.len() as f64) * step;
            if self.corners.len() == 2 {
                add_source(&[1.0 - u, u]);
                continue;
            }
            for j in 0..count - i {
                let v = (j as f64 + 1.0 / 3.0) * step;
                add_source(&[1.0 - u - v, u, v]);
            }
        }
    }
}

/// All facets of the walls of each domain with their dimensions.
fn measure_walls(mesh: &Mesh) -> Vec<Wall> {
    let dimension = mesh.dimension();
    if dimension == 1 {
        return Vec::new();
    }
    let mut is_wall = vec![[false; 4]; mesh.cell_count()];
    for facet in mesh.boundary_facets() {
        for (cell, side) in mesh.facet_sides(facet) {
            is_wall[cell][side] = true;
        }
    }
    let mut walls = Vec::new();
    for domain in 0..mesh.domain_names().len() {
        let facets = mesh.boundary_facets().iter();
        let sides: Vec<(usize, usize)> = facets
            .flat_map(|facet| mesh.facet_sides(facet))
            .filter(|&(cell, _)| mesh.cell_domain(cell).0 == domain)
            .collect();
        let vertices = |(cell, side): (usize, usize)| {
            let own = mesh.cell_vertices(cell);
            let local = facet_vertices(dimension, side).iter();
            local.map(|&v| own[v]).collect::<Vec<usize>>()
        };
        let mut parents: Vec<usize> = (0..mesh.vertices().len()).collect();
        for &side in &sides {
            let ends = vertices(side);
            for pair in ends.windows(2) {
                let [a, b] = [pair[0], pair[1]].map(|v| root(&mut parents, v));
                parents[a.max(b)] = a.min(b);
            }
        }
        let mut boxes: HashMap<usize, [Point; 2]> = HashMap::default();
        for &side in &sides {
            for vertex in vertices(side) {
                let point = mesh.vertices()[vertex];
                let group = root(&mut parents, vertex);
                let [low, high] = boxes.entry(group).or_insert([point; 2]);
                *low = std::array::from_fn(|i| low[i].min(point[i]));
                *high = std::array::from_fn(|i| high[i].max(point[i]));
            }
        }
        for (cell, side) in sides {
            let own = vertices((cell, side));
            let [low, high] = boxes[&root(&mut parents, own[0])];
            let corners: Vec<Point> = own.iter().map(|&v| mesh.vertices()[v]).collect();
            let sum = corners.iter().fold([0.0; 3], |sum, &point| add(sum, point));
            let start = scale(sum, 1.0 / corners.len() as f64);
            let direction = scale(mesh.facet_normal(cell, side).0, -1.0);
            walls.push(Wall {
                corners,
                domain,
                extent: distance(low, high),
                thickness: follow(mesh, &is_wall, cell, side, start, direction)
                    .map(|path| path.length),
            });
        }
    }
    walls
}

/// A narrow part of a domain between opposite walls.
#[derive(Clone, Copy, Debug)]
pub struct Gap {
    pub boundary: BoundaryId,
    /// The boundary on the other side.
    pub opposite: BoundaryId,
    /// The area of the wall, or its length.
    pub area: f64,
    pub thickness: f64,
    /// The number of equal layers in which linear functions follow a parabola between the
    /// walls as well as in these cells. A viscous flow is too low by about one part in the
    /// square of this number.
    pub layers: f64,
}

impl Mesh {
    /// Measures a domain between the given boundaries, for each of their facets that is
    /// opposite to another one.
    pub fn gaps(&self, domain: DomainId, boundaries: &[BoundaryId]) -> Vec<Gap> {
        let mut is_wall = vec![[false; 4]; self.cell_count()];
        let mut boundary_of = HashMap::default();
        let facets = self.boundary_facets().iter();
        let walls: Vec<_> = facets
            .filter(|facet| boundaries.contains(&facet.boundary))
            .flat_map(|facet| {
                self.facet_sides(facet)
                    .map(|(cell, side)| (cell, side, facet.boundary))
            })
            .filter(|&(cell, ..)| self.cell_domain(cell) == domain)
            .collect();
        for &(cell, side, boundary) in &walls {
            is_wall[cell][side] = true;
            boundary_of.insert((cell, side), boundary);
        }
        let gaps = walls.into_iter().filter_map(|(cell, side, boundary)| {
            let corners = facet_vertices(self.dimension(), side).iter();
            let sum = corners.fold([0.0; 3], |sum, &corner| {
                add(sum, self.vertices()[self.cell_vertices(cell)[corner]])
            });
            let start = scale(sum, 1.0 / self.dimension() as f64);
            let (normal, area) = self.facet_normal(cell, side);
            let direction = scale(normal, -1.0);
            let path = follow(self, &is_wall, cell, side, start, direction)?;
            Some(Gap {
                boundary,
                opposite: boundary_of[&path.end],
                area,
                thickness: path.length,
                layers: path.length / path.height,
            })
        });
        gaps.collect()
    }
}

/// A line from one wall to another.
struct Path {
    length: f64,
    /// The height of equal layers that would be as good as the cells on it.
    height: f64,
    /// The cell and its side where it ends.
    end: (usize, usize),
}

/// The square of the height of a layer in which the slope of linear functions deviates from
/// that of a parabola along a direction as much as in a cell.
///
/// Cells that are neither parallel nor normal to the direction have wrong slopes across it too.
fn squared_height(mesh: &Mesh, cell: usize, direction: Point) -> f64 {
    let dimension = mesh.dimension();
    let points = mesh.cell_points(cell);
    let along: [f64; 4] = std::array::from_fn(|i| dot(sub(points[i], points[0]), direction));
    let along = &along[..=dimension];
    let count = along.len() as f64;
    let mean = along.iter().sum::<f64>() / count;
    let spread = along.iter().map(|a| (a - mean).powi(2)).sum::<f64>() / (count * (count + 1.0));
    let volume = mesh.cell_measure(cell);
    let slope = (0..=dimension).fold([0.0; 3], |slope, side| {
        let (normal, area) = mesh.facet_normal(cell, side);
        let share = -area / (dimension as f64 * volume);
        add(slope, scale(normal, share * along[side].powi(2) / 2.0))
    });
    let error = sub(slope, scale(direction, mean));
    12.0 * (spread + dot(error, error))
}

/// The way to the next wall if it is opposite to the first one.
fn follow(
    mesh: &Mesh,
    is_wall: &[[bool; 4]],
    mut cell: usize,
    mut entry: usize,
    start: Point,
    direction: Point,
) -> Option<Path> {
    let (mut position, mut squares) = (0.0, 0.0);
    // Rounding could lead back and forth between the same cells.
    for _ in 0..mesh.cell_count() {
        let points = mesh.cell_points(cell);
        let sides = (0..=mesh.dimension()).filter(|&side| side != entry);
        let exits = sides.filter_map(|side| {
            let (normal, _) = mesh.facet_normal(cell, side);
            let speed = dot(normal, direction);
            let corner = points[facet_vertices(mesh.dimension(), side)[0]];
            (speed > 1e-12).then(|| (dot(sub(corner, start), normal) / speed, side, speed))
        });
        let (length, side, speed) = exits.min_by(|a, b| a.0.total_cmp(&b.0))?;
        squares += (length - position).max(0.0) * squared_height(mesh, cell, direction);
        position = length.max(position);
        if is_wall[cell][side] {
            return (speed > OPPOSITE && length > 0.0).then_some(Path {
                length,
                height: (squares / position).sqrt(),
                end: (cell, side),
            });
        }
        let next = mesh.neighbor(cell, side)?;
        entry = (0..=mesh.dimension()).find(|&side| mesh.neighbor(next, side) == Some(cell))?;
        cell = next;
    }
    None
}

#[cfg(test)]
mod tests {
    use weakform_solids::{block, cylinder, together};

    use super::*;

    fn sizing(size: f64, domains: usize, across: f64) -> Sizing {
        Sizing {
            options: MeshOptions::with_size(size),
            along: 1.0,
            domains: vec![
                DomainSizing {
                    ceiling: f64::INFINITY,
                    across,
                    around: 1.0,
                };
                domains
            ],
            sources: Vec::new(),
            cells: 100_000,
            most: 500_000,
        }
    }

    /// A square with a slot that leaves a thin wall next to its right side.
    fn slotted(wall: f64) -> Sketch {
        let mut sketch = Sketch::default();
        let square = [[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]];
        let sides = sketch.polygon(&square, &["south", "east", "north", "west"]);
        let [low, high] = [0.9 - wall, 1.0 - wall];
        let slot = [[low, 0.2], [high, 0.2], [high, 0.8], [low, 0.8]];
        let slot = sketch.polygon(&slot, &["slot"; 4]);
        sketch.domain("plate", &[&sides, &slot]);
        sketch
    }

    #[test]
    fn thin_walls_get_enough_cells() {
        let wall = 0.02;
        let sketch = slotted(wall);
        let (mesh, notes) = Meshes::default()
            .automatic(Shape::Sketch(&sketch), &sizing(0.1, 1, 3.0))
            .unwrap();
        assert!(notes.iter().any(|note| {
            matches!(note.reason, Reason::Thickness(t) if (t / wall - 1.0).abs() < 1e-9)
        }));
        let in_wall = |cell: &usize| {
            let points = mesh.cell_points(*cell);
            let center: [f64; 2] =
                [0, 1].map(|i| points[..3].iter().map(|p| p[i]).sum::<f64>() / 3.0);
            center[0] > 1.0 - wall && (0.3..0.7).contains(&center[1])
        };
        let count = (0..mesh.cell_count()).filter(in_wall).count();
        // Two triangles for every square with a third of the thickness.
        let wanted = 2.0 * 3.0 * 0.4 / (wall / 3.0);
        assert!((0.5..2.0).contains(&(count as f64 / wanted)), "{count}");
        // Far away, cells are large.
        assert!(mesh.cell_count() < 4 * count, "{}", mesh.cell_count());
    }

    #[test]
    fn meshes_used_again_are_the_same() {
        let solid = cylinder("pin", [0.0; 3], [0.0, 0.0, 1.0], 0.3).unwrap();
        let shape = Shape::Solid(&solid, &[]);
        let meshes = Meshes::default();
        let coarse = sizing(0.5, 1, 1.0);
        let fine = sizing(0.5, 1, 4.0);
        let vertices = |meshes: &Meshes, sizing: &Sizing| {
            meshes
                .automatic(shape, sizing)
                .unwrap()
                .0
                .vertices()
                .to_vec()
        };
        // The first mesh suits all, the last one only the same sizes.
        let expected = [&coarse, &fine].map(|sizing| vertices(&Meshes::default(), sizing));
        assert_ne!(expected[0].len(), expected[1].len());
        for (index, sizing) in [(0, &coarse), (1, &fine), (1, &fine), (0, &coarse)] {
            assert_eq!(vertices(&meshes, sizing), expected[index]);
        }
    }

    #[test]
    fn the_number_of_cells_stays_within_its_limit() {
        let sketch = slotted(1e-3);
        let mut sizing = sizing(0.1, 1, 4.0);
        sizing.cells = 3000;
        let (mesh, notes) = Meshes::default()
            .automatic(Shape::Sketch(&sketch), &sizing)
            .unwrap();
        assert!(mesh.cell_count() < 3500, "{}", mesh.cell_count());
        assert_eq!(notes.last().unwrap().reason, Reason::Budget);
    }

    #[test]
    fn many_details_get_the_cells_they_need() {
        // Thin round pins below a plate, for which so few cells can never be enough.
        let radius = 0.04;
        let mut bodies = vec![block("plate", [0.0; 3], [1.0, 1.0, 0.1]).unwrap()];
        for i in 0..9 {
            let [x, y] = [i % 3, i / 3].map(|i| 0.2 + 0.3 * f64::from(i));
            let pin = cylinder(&format!("pin_{i}"), [x, y, -0.1], [0.0, 0.0, 0.1], radius);
            bodies.push(pin.unwrap());
        }
        let solid = together(&bodies.iter().collect::<Vec<_>>()).unwrap();
        let mut sizing = sizing(0.5, 10, 1.0);
        (sizing.cells, sizing.most) = (40, 200);
        let (mesh, _) = Meshes::default()
            .automatic(Shape::Solid(&solid, &[]), &sizing)
            .unwrap();
        let pins = (0..mesh.cell_count()).filter(|&cell| mesh.cell_domain(cell).0 > 0);
        let volume: f64 = pins.map(|cell| mesh.cell_measure(cell)).sum();
        // They remain at least hexagons.
        let exact = 9.0 * 0.1 * std::f64::consts::PI * radius * radius;
        assert!(volume > 0.82 * exact, "{}", volume / exact);
        assert!(mesh.cell_count() < 3000, "{}", mesh.cell_count());
    }

    #[test]
    fn cells_are_compared_with_equal_layers() {
        let mean = |mesh: &Mesh, walls: [&str; 2]| {
            let walls = walls.map(|name| mesh.boundary(name).unwrap());
            let gaps = mesh.gaps(DomainId(0), &walls);
            let losses = gaps.iter().map(|gap| gap.layers.powi(-2));
            (gaps.len() as f64 / losses.sum::<f64>()).sqrt()
        };
        let mesh = crate::rectangle_mesh([0.0, 0.0], [2.0, 1.0], [8, 5]);
        let layers = mean(&mesh, ["y_min", "y_max"]);
        assert!((layers / 5.0 - 1.0).abs() < 0.1, "{layers}");
        // Good triangles are lower than their sides are long.
        let mut sketch = Sketch::default();
        let corners = [[0.0, 0.0], [2.0, 0.0], [2.0, 1.0], [0.0, 1.0]];
        let sides = sketch.polygon(&corners, &["low", "right", "high", "left"]);
        sketch.domain("channel", &[&sides]);
        let (mesh, _) = Meshes::default()
            .automatic(Shape::Sketch(&sketch), &sizing(0.2, 1, 1.0))
            .unwrap();
        let layers = mean(&mesh, ["low", "high"]);
        assert!((5.0..6.5).contains(&layers), "{layers}");
    }
}
