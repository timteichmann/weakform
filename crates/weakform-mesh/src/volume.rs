//! Tetrahedral meshing of solids.

use weakform_geometry::Solid;
use weakform_geometry::hash::{HashMap, HashSet};
use weakform_geometry::vector::{Point, add, cross, distance, dot, norm, scale, sub};

use crate::delaunay3::{Delaunay3, ENCLOSING, sorted3};
use crate::optimize::Optimizer;
use crate::size::SizeSource;
use crate::surface::SurfaceMesh;
use crate::{Mesh, signed_volume};

/// Meshes with more cells are not made, whatever sizes are asked for, so that a mistake does
/// not use up the memory.
pub const MOST_CELLS: usize = 10_000_000;

#[derive(Clone, Copy, Debug)]
pub struct MeshOptions {
    /// Desired length of the mesh edges. Small features get smaller elements.
    pub size: f64,
    /// Growth of the element size per unit of distance from small features.
    pub growth: f64,
    /// Largest angle in radians that one element spans on a curved surface.
    pub max_angle: f64,
    /// Whether the sides of cells follow curved surfaces.
    pub curved: bool,
}

impl MeshOptions {
    pub fn with_size(size: f64) -> Self {
        MeshOptions {
            size,
            growth: 0.4,
            max_angle: 0.4,
            curved: true,
        }
    }

    pub(crate) fn validate(&self) -> Result<(), MeshError> {
        let valid = |x: f64| x > 0.0 && x.is_finite();
        if valid(self.size) && valid(self.growth) && valid(self.max_angle) {
            Ok(())
        } else {
            Err(MeshError::InvalidOptions)
        }
    }
}

/// Sizes that do not follow from the geometry alone.
#[derive(Clone, Debug)]
pub struct Wishes {
    pub sources: Vec<SizeSource>,
    /// Largest sizes on the faces of a solid or in the domains of a sketch. It may be empty.
    pub faces: Vec<f64>,
    /// The same inside the bodies of a solid.
    pub bodies: Vec<f64>,
    /// Curved surfaces need no smaller sizes than this.
    pub floor: f64,
    /// Meshing is given up beyond this number of vertices.
    pub limit: usize,
    /// Whether the size inside a solid also grows from the triangles on its faces.
    pub grades_from_faces: bool,
}

impl Default for Wishes {
    fn default() -> Self {
        Wishes {
            sources: Vec::new(),
            faces: Vec::new(),
            bodies: Vec::new(),
            floor: 0.0,
            // There are about five tetrahedra for each vertex.
            limit: MOST_CELLS / 5,
            grades_from_faces: false,
        }
    }
}

#[derive(Clone, Debug, PartialEq)]
pub enum MeshError {
    InvalidOptions,
    InvalidSolid(String),
    /// A face has a shape that cannot be meshed.
    Face {
        face: String,
        reason: String,
    },
    /// There would be more cells than allowed.
    TooLarge {
        /// The shortest edge on the surface, or 0 if it was not meshed.
        shortest: f64,
        /// The same happens again if fewer vertices than this are allowed.
        needed: usize,
    },
    /// Layers along walls do not fit into the mesh.
    NoRoom,
    /// Two curves of a sketch cross at a point.
    Crossing {
        curves: [String; 2],
        point: [f64; 2],
    },
    /// Refinement does not end, for instance at very sharp angles.
    NoTermination,
    /// The mesh does not enclose a volume although all faces were meshed.
    Inconsistent,
    /// Openings of a surface are too wide to be closed by wrapping.
    Open,
}

impl MeshError {
    /// More than a certain number of vertices would be needed.
    pub fn too_large(needed: f64) -> Self {
        MeshError::TooLarge {
            shortest: 0.0,
            needed: needed.ceil() as usize,
        }
    }
}

impl std::fmt::Display for MeshError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            MeshError::InvalidOptions => write!(f, "Positive mesh size required"),
            MeshError::InvalidSolid(message) => write!(f, "Invalid solid: {message}"),
            MeshError::Face { face, reason } => write!(f, "Meshing of {face} failed: {reason}"),
            MeshError::TooLarge { .. } => write!(f, "Mesh too large"),
            MeshError::NoRoom => write!(f, "Insufficient space for boundary layer mesh"),
            MeshError::Crossing {
                curves: [a, b],
                point: [x, y],
            } => write!(
                f,
                "Curves \"{a}\" and \"{b}\" intersect near ({x:.4e}, {y:.4e})"
            ),
            MeshError::NoTermination => write!(
                f,
                "Mesh refinement not converged; check geometry for self-intersections and sharp angles"
            ),
            MeshError::Inconsistent => write!(f, "Surface mesh not closed or bodies overlapping"),
            MeshError::Open => write!(
                f,
                "No enclosed volume; openings too wide or part too thin for the wrap width"
            ),
        }
    }
}

impl std::error::Error for MeshError {}

/// Meshes a solid with tetrahedra. Boundaries get the names of its faces.
///
/// If it has several bodies, each becomes a domain. Areas where two of them touch
/// form a boundary with a name like `a/b` instead of those of their faces.
///
/// Where faces meet at very sharp angles, elements can become smaller than desired.
pub fn mesh_solid(solid: &Solid, options: &MeshOptions) -> Result<Mesh, MeshError> {
    mesh_periodic_solid(solid, &[], options)
}

/// Like [`mesh_solid`], with the same triangles on pairs of boundaries with given names.
///
/// This has no effect on pairs that are no moved copies of each other.
pub fn mesh_periodic_solid(
    solid: &Solid,
    pairs: &[[String; 2]],
    options: &MeshOptions,
) -> Result<Mesh, MeshError> {
    mesh_solid_with(solid, pairs, options, &Wishes::default())
}

/// Like [`mesh_periodic_solid`] with further sizes.
pub fn mesh_solid_with(
    solid: &Solid,
    pairs: &[[String; 2]],
    options: &MeshOptions,
    wishes: &Wishes,
) -> Result<Mesh, MeshError> {
    match draft_solid(solid, pairs, options, wishes)? {
        Progress::Done(draft) => draft.finish(),
        Progress::Stopped(making) => Err(MeshError::TooLarge {
            shortest: making.shortest,
            needed: 0,
        }),
    }
}

/// Cells of a solid with the wanted sizes, but not yet with the best shapes.
pub(crate) struct Draft<'a> {
    solid: &'a Solid,
    points: Vec<Point>,
    /// The vertices and the body of each cell.
    cells: Vec<([usize; 4], usize)>,
    /// The first points, which are on the surface.
    fixed: usize,
    /// All triangles on the surface with their face if there is only one.
    faces: HashMap<[usize; 3], Option<usize>>,
    /// Middles of curved edges.
    middles: HashMap<[usize; 2], Point>,
}

/// How far the first part of [`mesh_solid_with`] got.
pub(crate) enum Progress<'a> {
    Done(Draft<'a>),
    /// More vertices than allowed are needed.
    Stopped(Box<Making<'a>>),
}

/// The first part of [`mesh_solid_with`].
pub(crate) fn draft_solid<'a>(
    solid: &'a Solid,
    pairs: &[[String; 2]],
    options: &MeshOptions,
    wishes: &Wishes,
) -> Result<Progress<'a>, MeshError> {
    const ATTEMPTS: usize = 3;
    options.validate()?;
    solid.validate().map_err(MeshError::InvalidSolid)?;
    let mut options = *options;
    let start = |options: &MeshOptions| {
        let making = Making::new(solid, pairs, options, wishes)?;
        Box::new(making).go_on(wishes.limit)
    };
    let mut result = start(&options);
    for _ in 1..ATTEMPTS {
        if !matches!(result, Err(MeshError::NoTermination)) {
            break;
        }
        // Faces that almost touch are only told apart by small elements.
        options.size /= 2.0;
        options.max_angle /= 1.5;
        result = start(&options);
    }
    result
}

/// A draft that is being made. If it needs more vertices than allowed, it can go on later as
/// if more had been allowed from the beginning.
pub(crate) struct Making<'a> {
    solid: &'a Solid,
    is_curved: bool,
    wishes: Wishes,
    surface: SurfaceMesh,
    /// The shortest edge on the surface at first.
    pub shortest: f64,
    /// The body of each face.
    body_of: Vec<usize>,
    embedding: Embedding,
    filling: Option<Filling>,
}

/// The triangles that all cells have to respect, and the cells to look at.
struct Filling {
    fixed: usize,
    faces: HashMap<[usize; 3], Option<usize>>,
    queue: Vec<(usize, [usize; 4])>,
}

impl<'a> Making<'a> {
    fn new(
        solid: &'a Solid,
        pairs: &[[String; 2]],
        options: &MeshOptions,
        wishes: &Wishes,
    ) -> Result<Self, MeshError> {
        let surface = SurfaceMesh::new(solid, &[], pairs, options, wishes)?;
        let mut body_of = vec![0; solid.faces.len()];
        for (index, body) in solid.bodies.iter().enumerate() {
            body.faces.iter().for_each(|&face| body_of[face] = index);
        }
        Ok(Making {
            solid,
            is_curved: options.curved,
            wishes: wishes.clone(),
            shortest: surface.shortest_edge(),
            embedding: Embedding::new(&surface),
            surface,
            body_of,
            filling: None,
        })
    }

    /// Continues with at most `limit` vertices.
    pub fn go_on(mut self: Box<Self>, limit: usize) -> Result<Progress<'a>, MeshError> {
        self.wishes.limit = limit;
        self.surface.limit_points(limit);
        let filling = match &mut self.filling {
            Some(filling) => filling,
            None => {
                if !self
                    .embedding
                    .finish(&mut self.surface, &self.body_of, limit)?
                {
                    return Ok(Progress::Stopped(self));
                }
                let triangles = self.surface.triangles();
                let faces = triangles.map(|(vertices, faces)| {
                    let single = (faces.len() == 1).then_some(faces[0]);
                    (sorted3(vertices), single)
                });
                let filling = Filling {
                    fixed: self.surface.points.len(),
                    faces: faces.collect(),
                    queue: Vec::new(),
                };
                if self.wishes.grades_from_faces {
                    self.surface.grade_from_faces();
                }
                let volume = &self.embedding.volume;
                let inner = volume.cells().filter(|&cell| volume.is_inside(cell));
                let queue = inner.map(|cell| (cell, volume.vertices(cell))).collect();
                self.filling.insert(Filling { queue, ..filling })
            }
        };
        let volume = &mut self.embedding.volume;
        if !fill(volume, &self.surface, &self.wishes, &mut filling.queue) {
            return Ok(Progress::Stopped(self));
        }
        let cells = volume
            .cells()
            .filter(|&cell| volume.is_inside(cell))
            .map(|cell| {
                let vertices = volume.vertices(cell).map(|v| v - ENCLOSING);
                (vertices, volume.body(cell))
            })
            .collect();
        Ok(Progress::Done(Draft {
            solid: self.solid,
            points: volume.points()[ENCLOSING..].to_vec(),
            cells,
            fixed: filling.fixed,
            faces: std::mem::take(&mut filling.faces),
            middles: match self.is_curved {
                true => self.surface.edge_middles(),
                false => HashMap::default(),
            },
        }))
    }
}

impl Draft<'_> {
    /// Improves the shapes of the cells and makes a mesh of them.
    pub fn finish(self) -> Result<Mesh, MeshError> {
        let surface = self.faces.keys().copied().collect();
        let mut optimizer = Optimizer::new(self.points, self.cells, self.fixed, surface);
        optimizer.run();
        let (points, cells, bodies) = optimizer.finish();
        let positive = |cell: &[usize; 4]| signed_volume(cell.map(|v| points[v])) > 0.0;
        if cells.is_empty() || !cells.iter().all(positive) {
            return Err(MeshError::Inconsistent);
        }
        Ok(name_parts(
            (points, cells, bodies),
            self.solid,
            &self.faces,
            &self.middles,
        ))
    }

    /// A mesh to measure the shape with, whose cells may be flat.
    pub fn sketch(&self) -> Mesh {
        let (cells, bodies) = self.cells.iter().copied().unzip();
        let parts = (self.points.clone(), cells, bodies);
        name_parts(parts, self.solid, &self.faces, &self.middles)
    }
}

/// Makes a mesh of points, cells and their bodies with the names of a solid.
fn name_parts(
    (points, cells, bodies): (Vec<Point>, Vec<[usize; 4]>, Vec<usize>),
    solid: &Solid,
    faces: &HashMap<[usize; 3], Option<usize>>,
    middles: &HashMap<[usize; 2], Point>,
) -> Mesh {
    let names = solid.faces.iter().map(|face| face.name.clone()).collect();
    let mut mesh = Mesh::new(points, cells, names, |face| {
        faces.get(face).copied().flatten()
    });
    if !middles.is_empty() {
        mesh.bend_edges(middles);
    }
    if solid.bodies.is_empty() {
        return mesh.with_united_boundaries();
    }
    let names = solid.bodies.iter().map(|body| body.name.clone()).collect();
    mesh.with_domains(names, &bodies)
        .with_interfaces()
        .with_united_boundaries()
}

/// Number of the round of refinement from which on connections are changed instead.
const RECOVERY: usize = 3;
/// Rounds after which refinement ends if it does not get closer to a mesh with all triangles.
const PATIENCE: usize = 5;

/// Tetrahedra between the vertices of a surface.
struct Embedding {
    volume: Delaunay3,
    /// The number of vertices beyond which this seems to have no end.
    endless: usize,
    rounds: usize,
    /// The fewest triangles that were not recovered, and the round of refinement.
    fewest: (usize, usize),
}

impl Embedding {
    fn new(surface: &SurfaceMesh) -> Self {
        let bound = |start: f64, choose: fn(f64, f64) -> f64| {
            std::array::from_fn(|i| surface.points.iter().map(|p| p[i]).fold(start, choose))
        };
        Embedding {
            volume: Delaunay3::new(
                bound(f64::INFINITY, f64::min),
                bound(f64::NEG_INFINITY, f64::max),
            ),
            endless: 20 * surface.points.len() + 10_000,
            rounds: 0,
            fewest: (usize::MAX, 0),
        }
    }

    /// Connects the vertices of the surface with tetrahedra, refining it until all
    /// its triangles are among their faces.
    ///
    /// Returns whether `most` vertices were enough.
    fn finish(
        &mut self,
        surface: &mut SurfaceMesh,
        body_of: &[usize],
        most: usize,
    ) -> Result<bool, MeshError> {
        let Embedding {
            volume,
            endless,
            rounds,
            fewest,
        } = self;
        loop {
            let present = volume.points().len() - ENCLOSING;
            if !volume.insert_all(&surface.points[present..]) {
                return Err(MeshError::NoTermination);
            }
            if surface.points.len() > *endless {
                return Err(MeshError::NoTermination);
            }
            if surface.points.len() > most {
                return Ok(false);
            }
            let shifted = surface
                .numbered_segments()
                .map(|(key, segment)| (key, segment.map(|v| v + ENCLOSING)));
            let missing = volume.missing_edges(shifted);
            if !missing.is_empty() {
                surface.split_segments(missing)?;
                surface.recover_segments()?;
                continue;
            }
            let shifted = surface
                .numbered_triangles()
                .map(|(key, triangle)| (key, triangle.map(|v| v + ENCLOSING)));
            let missing = volume.missing_faces(shifted);
            if missing.is_empty() {
                if surface.separate_faces() {
                    continue;
                }
                break;
            }
            *rounds += 1;
            if *rounds < RECOVERY || surface.separate_faces() {
                surface.refine_triangles(missing)?;
                surface.recover_segments()?;
                continue;
            }
            // Where surfaces almost touch, more points would never be enough.
            let (keys, wanted): (Vec<_>, Vec<_>) = surface
                .numbered_triangles()
                .map(|(key, triangle)| (key, triangle.map(|v| v + ENCLOSING)))
                .unzip();
            let missing: HashSet<_> = missing.into_iter().collect();
            let missing: Vec<usize> = (0..keys.len())
                .filter(|&i| missing.contains(&keys[i]))
                .collect();
            let open = volume.recover(&wanted, &missing);
            if open.is_empty() {
                break;
            }
            if open.len() < fewest.0 {
                *fewest = (open.len(), *rounds);
            } else if *rounds > fewest.1 + PATIENCE {
                return Err(MeshError::NoTermination);
            }
            surface.refine_triangles(open.into_iter().map(|i| keys[i]).collect())?;
            surface.recover_segments()?;
        }
        volume.walls = surface
            .triangles()
            .map(|(vertices, faces)| {
                let bodies = faces.iter().map(|&face| body_of[face]).collect();
                (sorted3(vertices.map(|v| v + ENCLOSING)), bodies)
            })
            .collect();
        if volume.classify() {
            Ok(true)
        } else {
            Err(MeshError::Inconsistent)
        }
    }
}

/// Center and radius of the sphere through the vertices of a tetrahedron.
fn circumsphere([a, b, c, d]: [Point; 4]) -> (Point, f64) {
    let [u, v, w] = [b, c, d].map(|p| sub(p, a));
    let numerator = add(
        scale(cross(v, w), dot(u, u)),
        add(scale(cross(w, u), dot(v, v)), scale(cross(u, v), dot(w, w))),
    );
    let offset = scale(numerator, 0.5 / dot(u, cross(v, w)));
    (add(a, offset), norm(offset))
}

/// Adds points inside the solid until its tetrahedra are small and well shaped.
///
/// They are the centers of the spheres around bad cells.
///
/// The `queue` has the cells to look at. Returns whether the allowed number of vertices was
/// enough.
fn fill(
    volume: &mut Delaunay3,
    surface: &SurfaceMesh,
    wishes: &Wishes,
    queue: &mut Vec<(usize, [usize; 4])>,
) -> bool {
    // Whether the size at a point in a cell is smaller than a limit.
    let is_smaller = |point: Point, cell: usize, volume: &Delaunay3, limit: f64| {
        let ceiling = wishes.bodies.get(volume.body(cell));
        ceiling.is_some_and(|&ceiling| ceiling < limit) || surface.sizes.is_smaller(point, limit)
    };
    while let Some((cell, vertices)) = queue.pop() {
        if !volume.exists(cell, vertices) {
            continue;
        }
        let corners = volume.corners(cell);
        let (center, radius) = circumsphere(corners);
        if !radius.is_finite() {
            continue;
        }
        let shortest = crate::EDGE_VERTICES
            .iter()
            .map(|&[a, b]| distance(corners[a], corners[b]))
            .fold(f64::INFINITY, f64::min);
        let middle = scale(corners.into_iter().fold([0.0; 3], add), 0.25);
        // A regular tetrahedron has a radius of 0.61 times its edge length.
        if radius <= 2.0 * shortest && !is_smaller(middle, cell, volume, radius / 0.75) {
            continue;
        }
        let Some(cavity) = volume.cavity_near(cell, center) else {
            continue;
        };
        // Points close to the surface would create flat elements.
        const CLEARANCE: f64 = 0.4;
        // Beyond a wall, a point would not remove the cell.
        if !cavity.replaces(cell) {
            continue;
        }
        let room = volume.wall_distance(&cavity) / CLEARANCE;
        if room < radius && !is_smaller(center, cell, volume, room) {
            continue;
        }
        if volume.points().len() > wishes.limit {
            queue.push((cell, vertices));
            return false;
        }
        let created = volume.fill(cavity);
        queue.extend(created.into_iter().map(|c| (c, volume.vertices(c))));
    }
    true
}
