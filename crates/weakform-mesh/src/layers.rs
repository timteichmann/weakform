//! Thin layers of cells along walls.
//!
//! Prisms grow from the triangles of walls and are divided into tetrahedra by the order of their
//! vertices. The existing mesh makes room for them like a net of springs.

use weakform_geometry::hash::HashMap;
use weakform_geometry::vector::{add, dot, norm, scale, sub, unit};

use crate::repeat::{root, unite};
use crate::{
    BoundaryId, DomainId, MOST_CELLS, Mesh, MeshError, NONE, Point, facet_vertices, signed_volume,
};

/// Describes layers of flat cells that resolve steep changes next to walls.
#[derive(Clone, Debug)]
pub struct BoundaryLayers {
    pub boundaries: Vec<BoundaryId>,
    /// The domains in which the layers are, or all if this is empty.
    pub domains: Vec<DomainId>,
    /// Height of each layer, beginning at the wall.
    pub heights: Vec<f64>,
}

/// Normals that differ less count as the same for the ends of layers.
const SAME_PLANE: f64 = 0.35;
/// The same for all other vertices, which must stay on the boundary.
const FLAT: f64 = 1e-3;
/// Layers end where their direction is less than this away from the wall.
const LEAST_RISE: f64 = 0.1;
/// The largest length of the sides of layers in corners, in heights of the layers.
const LONGEST_SIDE: f64 = 2.5;
/// Cells must keep this part of their size when they make room.
const LEAST_SIZE: f64 = 0.15;

/// The cells around a vertex that are not separated by walls.
#[derive(Clone, Default)]
struct Fan {
    vertex: usize,
    walls: Vec<Point>,
    /// Independent directions in which the vertex cannot move.
    fixed: Vec<Point>,
    /// Whether cells without layers follow.
    is_blocked: bool,
}

/// The way in which the vertex of a wall moves to make room.
struct Side {
    vertex: usize,
    /// The vertex at the other end of the side.
    top: usize,
    movement: Point,
    /// Reduction of the height where there is little room.
    factor: f64,
}

/// The layers between a facet of a wall and a cell.
struct Column {
    cell: usize,
    /// Local index of the facet.
    facet: usize,
}

impl Mesh {
    /// Inserts layers of cells at walls, for which the other cells make room.
    ///
    /// The layers become thinner where there is too little room for them, and end where
    /// a boundary without layers continues the wall. If the mesh repeats itself, the new one
    /// does as well.
    pub fn with_layers(&self, layers: &BoundaryLayers) -> Result<Mesh, MeshError> {
        // Thinner layers would vanish by rounding.
        let coordinates = self.vertices().iter().flatten();
        let largest = coordinates.fold(0.0, |largest: f64, x| largest.max(x.abs()));
        let is_valid = |height: &f64| *height > 1e-12 * largest && height.is_finite();
        if !layers.heights.iter().all(is_valid) {
            return Err(MeshError::NoRoom);
        }
        let builder = Builder::new(self, layers);
        // Each side of a layer becomes a quadrilateral or a prism.
        let share = if self.dimension() == 3 { 3 } else { 2 };
        let added = (share * builder.sides.len()).saturating_mul(layers.heights.len());
        if self.cell_count() + added > MOST_CELLS {
            return Err(MeshError::TooLarge { shortest: 0.0 });
        }
        builder.build(&layers.heights)
    }
}

struct Builder<'a> {
    mesh: &'a Mesh,
    is_layered: Vec<bool>,
    /// The boundary of each facet of each cell.
    boundaries: Vec<[usize; 4]>,
    is_wall: Vec<bool>,
    /// The new vertices of the cells.
    cells: Vec<[usize; 4]>,
    /// For all vertices, including the new ones at the tops of the layers.
    vertices: Vec<Point>,
    sides: Vec<Side>,
    /// The side that ends at a vertex.
    side_of: Vec<usize>,
    columns: Vec<Column>,
    /// For each vertex, the first one of those that are the same where the mesh repeats
    /// itself.
    classes: Vec<usize>,
}

impl<'a> Builder<'a> {
    fn new(mesh: &'a Mesh, layers: &BoundaryLayers) -> Self {
        let mut boundaries = vec![[NONE; 4]; mesh.cell_count()];
        for facet in mesh.boundary_facets() {
            for (cell, side) in mesh.facet_sides(facet) {
                boundaries[cell][side] = facet.boundary.0;
            }
        }
        let mut is_wall = vec![false; mesh.boundary_names().len()];
        for boundary in &layers.boundaries {
            is_wall[boundary.0] = true;
        }
        let is_layered = (0..mesh.cell_count())
            .map(|cell| {
                layers.domains.is_empty() || layers.domains.contains(&mesh.cell_domain(cell))
            })
            .collect();
        let mut builder = Builder {
            mesh,
            is_layered,
            boundaries,
            is_wall,
            cells: mesh.cells.clone(),
            vertices: mesh.vertices().to_vec(),
            sides: Vec::new(),
            side_of: vec![NONE; mesh.vertices().len()],
            columns: Vec::new(),
            classes: Vec::new(),
        };
        builder.find_sides();
        builder.classes = (0..builder.vertices.len()).collect();
        let cells = &builder.cells;
        let pairs = mesh.linked_corners();
        let pairs = pairs.map(|pair| pair.map(|(cell, corner)| cells[cell][corner]));
        unite(&mut builder.classes, pairs);
        builder
    }

    fn is_wall(&self, cell: usize, facet: usize) -> bool {
        let boundary = self.boundaries[cell][facet];
        boundary != NONE && self.is_wall[boundary]
    }

    /// Finds the directions in which the layers grow and detaches the cells from walls.
    fn find_sides(&mut self) {
        let dimension = self.mesh.dimension();
        let mut groups: Vec<usize> = (0..4 * self.cells.len()).collect();
        let layered = |cell: &usize| self.is_layered[*cell];
        for cell in (0..self.cells.len()).filter(layered) {
            for facet in 0..=dimension {
                let Some(other) = self.mesh.neighbor(cell, facet) else {
                    continue;
                };
                if self.is_wall(cell, facet) || other < cell || !self.is_layered[other] {
                    continue;
                }
                for &corner in facet_vertices(dimension, facet) {
                    let vertex = self.cells[cell][corner];
                    let same = self.cells[other].iter().position(|&v| v == vertex);
                    let same = same.expect("neighbors share the vertices of the facet");
                    let [a, b] = [4 * cell + corner, 4 * other + same];
                    let [a, b] = [a, b].map(|corner| root(&mut groups, corner));
                    groups[a.max(b)] = a.min(b);
                }
            }
        }
        let mut columns = Vec::new();
        let mut fans: HashMap<usize, Fan> = HashMap::default();
        for cell in (0..self.cells.len()).filter(layered) {
            for facet in (0..=dimension).filter(|&facet| self.is_wall(cell, facet)) {
                let (normal, _) = self.mesh.facet_normal(cell, facet);
                for &corner in facet_vertices(dimension, facet) {
                    let fan = fans
                        .entry(root(&mut groups, 4 * cell + corner))
                        .or_default();
                    fan.vertex = self.cells[cell][corner];
                    fan.walls.push(scale(normal, -1.0));
                }
                columns.push(Column { cell, facet });
            }
        }
        for cell in (0..self.cells.len()).filter(layered) {
            for facet in 0..=dimension {
                let other = self.mesh.neighbor(cell, facet);
                let is_open = other.is_some_and(|other| !self.is_layered[other]);
                let is_inside = other.is_some() && self.boundaries[cell][facet] == NONE;
                if self.is_wall(cell, facet) || is_inside && !is_open {
                    continue;
                }
                let (normal, _) = self.mesh.facet_normal(cell, facet);
                for &corner in facet_vertices(dimension, facet) {
                    if let Some(fan) = fans.get_mut(&root(&mut groups, 4 * cell + corner)) {
                        fan.is_blocked |= is_open;
                        add_direction(&mut fan.fixed, normal, SAME_PLANE);
                    }
                }
            }
        }
        self.columns = columns;
        // Walls may continue where the mesh repeats itself.
        let mut classes = groups.clone();
        for pair in self.mesh.linked_corners() {
            if pair.iter().all(|(cell, _)| self.is_layered[*cell]) {
                let [a, b] = pair.map(|(cell, corner)| root(&mut classes, 4 * cell + corner));
                classes[a.max(b)] = a.min(b);
            }
        }
        // The order of the new vertices follows that of the others, which is the same at
        // both ends.
        let mut keys: Vec<usize> = fans.keys().copied().collect();
        keys.sort_unstable_by_key(|key| (fans[key].vertex, *key));
        let mut united: HashMap<usize, Fan> = HashMap::default();
        for key in &keys {
            let (own, all) = (&fans[key], united.entry(root(&mut classes, *key)));
            let all = all.or_default();
            all.walls.extend(&own.walls);
            all.is_blocked |= own.is_blocked;
            for &normal in &own.fixed {
                add_direction(&mut all.fixed, normal, SAME_PLANE);
            }
        }
        let movements = united.into_iter().map(|(class, fan)| {
            let movement = fan.movement().filter(|_| !fan.is_blocked);
            (class, movement)
        });
        let movements: HashMap<usize, Option<Point>> = movements.collect();
        let mut tops = HashMap::default();
        for key in keys {
            let fan = &fans[&key];
            let Some(movement) = movements[&root(&mut classes, key)] else {
                continue;
            };
            let top = self.vertices.len();
            tops.insert(key, top);
            self.vertices.push(self.vertices[fan.vertex]);
            self.side_of.push(self.sides.len());
            self.sides.push(Side {
                vertex: fan.vertex,
                top,
                movement,
                factor: 1.0,
            });
        }
        for cell in 0..self.cells.len() {
            for (corner, vertex) in self.cells[cell][..=dimension].iter_mut().enumerate() {
                if let Some(&top) = tops.get(&root(&mut groups, 4 * cell + corner)) {
                    *vertex = top;
                }
            }
        }
    }

    fn build(mut self, heights: &[f64]) -> Result<Mesh, MeshError> {
        let thickness: f64 = heights.iter().sum();
        self.make_room(thickness)?;
        let dimension = self.mesh.dimension();
        // Where a vertex comes from, for the bends of edges.
        let mut origins: Vec<usize> = (0..self.mesh.vertices().len()).collect();
        origins.extend(self.sides.iter().map(|side| side.vertex));
        // The vertices along each side, from the wall to the top.
        let chains: Vec<Vec<usize>> = self
            .sides
            .iter()
            .map(|side| {
                let [start, end] = [side.vertex, side.top].map(|v| self.vertices[v]);
                let mut chain = vec![side.vertex];
                let mut height = 0.0;
                for layer in &heights[..heights.len() - 1] {
                    height += layer;
                    chain.push(self.vertices.len());
                    let along = scale(sub(end, start), height / thickness);
                    self.vertices.push(add(start, along));
                    origins.push(side.vertex);
                }
                chain.push(side.top);
                chain
            })
            .collect();
        let vertex = |top: usize, level: usize| match self.side_of.get(top) {
            Some(&side) if side != NONE => chains[side][level],
            _ => top,
        };

        let mut cells = self.cells.clone();
        let mut domains: Vec<usize> = (0..cells.len())
            .map(|cell| self.mesh.cell_domain(cell).0)
            .collect();
        let mut facets = HashMap::default();
        for facet in self.mesh.boundary_facets() {
            let (cell, side) = (facet.cell, facet.facet);
            // The layers are between a wall and the cells.
            let corners = facet_vertices(dimension, side).iter();
            let corners = corners.map(|&corner| {
                if self.is_wall(cell, side) {
                    self.mesh.cells[cell][corner]
                } else {
                    self.cells[cell][corner]
                }
            });
            facets.insert(facet_key(corners), facet.boundary.0);
        }
        for column in &self.columns {
            let cell = &self.cells[column.cell];
            let mut base = facet_vertices(dimension, column.facet).to_vec();
            base.sort_unstable_by_key(|&corner| cell[corner]);
            let tops: Vec<usize> = base.iter().map(|&corner| cell[corner]).collect();
            let mut order = base.clone();
            order.push(column.facet);
            let is_odd = is_odd(&order);
            for level in 0..heights.len() {
                for (simplex, is_reversed) in simplices(&tops, level, &vertex) {
                    let mut new = [NONE; 4];
                    new[..simplex.len()].copy_from_slice(&simplex);
                    if is_odd != is_reversed {
                        new.swap(dimension - 1, dimension);
                    }
                    cells.push(new);
                    domains.push(self.mesh.cell_domain(column.cell).0);
                }
            }
            if dimension == 1 {
                continue;
            }
            for &corner in &base {
                let Some(boundary) = self.boundary_beside(column, corner) else {
                    continue;
                };
                let ends = base.iter().filter(|&&other| other != corner);
                let ends: Vec<usize> = ends.map(|&corner| cell[corner]).collect();
                for level in 0..heights.len() {
                    for (simplex, _) in simplices(&ends, level, &vertex) {
                        facets.insert(facet_key(simplex.into_iter()), boundary);
                    }
                }
            }
        }

        let vertices = self.vertices;
        let names = self.mesh.boundary_names().to_vec();
        let classify = |facet: &[usize]| facets.get(&facet_key(facet.iter().copied())).copied();
        let mut mesh = match dimension {
            1 => {
                let cells = cells.iter().map(|&[a, b, ..]| [a, b]).collect();
                Mesh::new(vertices, cells, names, classify)
            }
            2 => {
                let cells = cells.iter().map(|&[a, b, c, _]| [a, b, c]).collect();
                Mesh::new(vertices, cells, names, classify)
            }
            _ => Mesh::new(vertices, cells, names, classify),
        }
        .with_domains(self.mesh.domain_names().to_vec(), &domains);
        if self.mesh.is_curved() {
            // The layers have the shape of the wall.
            let bends: HashMap<[usize; 2], Point> = (self.mesh.edges().iter().copied())
                .zip(self.mesh.bends.iter().copied())
                .collect();
            let middles = mesh.edges().iter().filter_map(|&[a, b]| {
                let ends = [origins[a].min(origins[b]), origins[a].max(origins[b])];
                let middle = scale(add(mesh.vertices[a], mesh.vertices[b]), 0.5);
                Some(([a, b], add(middle, *bends.get(&ends)?)))
            });
            let middles = middles.collect();
            mesh.bend_edges(&middles);
        }
        mesh.connect_like(self.mesh);
        mesh.has_layers = true;
        Ok(mesh)
    }

    /// The boundary that a column of layers touches with its side opposite of a corner.
    fn boundary_beside(&self, column: &Column, corner: usize) -> Option<usize> {
        let dimension = self.mesh.dimension();
        let (mut cell, mut entry, mut exit) = (column.cell, column.facet, corner);
        loop {
            if self.is_wall(cell, exit) {
                return None;
            }
            if self.boundaries[cell][exit] != NONE {
                return Some(self.boundaries[cell][exit]);
            }
            let next = self.mesh.neighbor(cell, exit)?;
            let shared = |vertex: usize| {
                self.mesh
                    .cell_vertices(next)
                    .iter()
                    .position(|&v| v == vertex)
            };
            // The facet opposite of the corner that is behind the one crossed leads on.
            let behind = self.mesh.cell_vertices(cell)[entry];
            let from = (0..=dimension).find(|&f| self.mesh.neighbor(next, f) == Some(cell))?;
            (exit, entry, cell) = (shared(behind)?, from, next);
        }
    }

    /// Moves vertices so that the layers fit between the walls and the cells.
    fn make_room(&mut self, thickness: f64) -> Result<(), MeshError> {
        const ATTEMPTS: usize = 100;
        const REDUCTION: f64 = 0.75;
        let room = Room::new(self);
        let original = self.vertices.clone();
        let mut movement = vec![[0.0; 3]; original.len()];
        for _ in 0..ATTEMPTS {
            self.limit_changes();
            for side in &self.sides {
                movement[side.top] = scale(side.movement, side.factor * thickness);
            }
            room.spread(&mut movement);
            for (vertex, (start, movement)) in
                self.vertices.iter_mut().zip(original.iter().zip(&movement))
            {
                *vertex = add(*start, *movement);
            }
            let tight = self.tight_sides(&room);
            if tight.is_empty() {
                return Ok(());
            }
            for side in tight {
                self.sides[side].factor *= REDUCTION;
            }
        }
        Err(MeshError::NoRoom)
    }

    /// Prevents that the heights of layers change suddenly along a wall.
    fn limit_changes(&mut self) {
        const LARGEST_CHANGE: f64 = 1.5;
        let dimension = self.mesh.dimension();
        let mut has_changed = true;
        while has_changed {
            has_changed = false;
            let mut least: HashMap<usize, f64> = HashMap::default();
            for side in &self.sides {
                let factor = least.entry(self.classes[side.top]).or_insert(side.factor);
                *factor = factor.min(side.factor);
            }
            for side in &mut self.sides {
                side.factor = least[&self.classes[side.top]];
            }
            for column in &self.columns {
                let corners = facet_vertices(dimension, column.facet).iter();
                let sides: Vec<usize> = corners
                    .map(|&corner| self.side_of[self.cells[column.cell][corner]])
                    .filter(|&side| side != NONE)
                    .collect();
                let factors = sides.iter().map(|&side| self.sides[side].factor);
                let limit = LARGEST_CHANGE * factors.fold(f64::INFINITY, f64::min);
                for side in sides {
                    if self.sides[side].factor > limit * (1.0 + 1e-9) {
                        self.sides[side].factor = limit;
                        has_changed = true;
                    }
                }
            }
        }
    }

    /// The sides of layers next to cells that have become too small.
    fn tight_sides(&self, room: &Room) -> Vec<usize> {
        /// Layers whose height is reduced below this hardly move any cells.
        const VANISHED: f64 = 0.1;
        let dimension = self.mesh.dimension();
        let mut found = Vec::new();
        let mut marks = vec![false; self.vertices.len()];
        for column in &self.columns {
            let cell = &self.cells[column.cell];
            let mut base = facet_vertices(dimension, column.facet).to_vec();
            base.sort_unstable_by_key(|&corner| cell[corner]);
            let tops: Vec<usize> = base.iter().map(|&corner| cell[corner]).collect();
            let side = |top: usize| Some(self.side_of[top]).filter(|&side| side != NONE);
            let vertex = |top: usize, level: usize| match side(top) {
                Some(side) if level == 0 => self.sides[side].vertex,
                _ => top,
            };
            let mut order = base.clone();
            order.push(column.facet);
            let is_odd = is_odd(&order);
            let is_inverted = simplices(&tops, 0, &vertex).any(|(simplex, is_reversed)| {
                let volume = self.volume(&simplex);
                (if is_odd != is_reversed {
                    -volume
                } else {
                    volume
                }) <= 0.0
            });
            if is_inverted {
                found.extend(tops.iter().filter_map(|&top| side(top)));
            }
        }
        for &cell in &room.cells {
            let old = signed_volume(self.mesh.cell_points(cell));
            if self.volume(&self.cells[cell][..=dimension]) < LEAST_SIZE * old {
                for &vertex in &self.cells[cell][..=dimension] {
                    marks[vertex] = true;
                }
            }
        }
        // For cells further away, the walls next to each connected group of them are
        // responsible, and those behind them where hardly any layers are left.
        let mut group: Vec<usize> = (0..marks.len()).collect();
        let mut front: Vec<usize> = (0..marks.len()).filter(|&vertex| marks[vertex]).collect();
        for &vertex in &front {
            for &(other, _) in room.neighbors(vertex).iter().filter(|(v, _)| marks[*v]) {
                let [a, b] = [vertex, other].map(|vertex| root(&mut group, vertex));
                group[a.max(b)] = a.min(b);
            }
        }
        for vertex in 0..group.len() {
            group[vertex] = root(&mut group, vertex);
        }
        let mut is_done = vec![false; marks.len()];
        while !front.is_empty() {
            for &vertex in &front {
                let side = self.side_of[vertex];
                if side != NONE {
                    found.push(side);
                    is_done[group[vertex]] |= self.sides[side].factor > VANISHED;
                }
            }
            let mut next = Vec::new();
            for vertex in front {
                if is_done[group[vertex]] {
                    continue;
                }
                for &(other, _) in room.neighbors(vertex) {
                    if !marks[other] {
                        marks[other] = true;
                        group[other] = group[vertex];
                        next.push(other);
                    }
                }
            }
            front = next;
        }
        found.sort_unstable();
        found.dedup();
        found
    }

    fn volume(&self, simplex: &[usize]) -> f64 {
        let first = self.vertices[simplex[0]];
        signed_volume(std::array::from_fn(|i| match simplex.get(i) {
            Some(&vertex) => self.vertices[vertex],
            None => {
                let mut axis = [0.0; 3];
                axis[i - 1] = 1.0;
                add(first, axis)
            }
        }))
    }
}

impl Fan {
    /// How the vertex moves for layers of height 1, unless there is no direction for it.
    ///
    /// It is the most normal direction.
    fn movement(&self) -> Option<Point> {
        const STEPS: usize = 200;
        let allowed: Vec<Point> = self
            .walls
            .iter()
            .map(|&normal| without(normal, &self.fixed))
            .collect();
        // The center of the smallest sphere around the normals is as far as possible
        // from all walls.
        let mut center = allowed[0];
        for step in 1..STEPS {
            let distance = |normal: &Point| norm(sub(*normal, center));
            let furthest = allowed.iter().copied();
            let furthest = furthest
                .max_by(|a, b| distance(a).total_cmp(&distance(b)))
                .unwrap_or(center);
            let share = 1.0 / (step as f64 + 1.0);
            center = add(center, scale(sub(furthest, center), share));
        }
        let direction = unit(center)?;
        let rises = self.walls.iter().map(|&normal| dot(normal, direction));
        let least = rises.fold(f64::INFINITY, f64::min);
        (least > LEAST_RISE).then(|| scale(direction, (1.0 / least).min(LONGEST_SIDE)))
    }
}

/// The part of the mesh that makes room for layers.
struct Room {
    cells: Vec<usize>,
    /// For each vertex, the range of its neighbors.
    starts: Vec<usize>,
    /// Neighboring vertices with the stiffness of the connection.
    connections: Vec<(usize, f64)>,
    /// Directions in which vertices cannot move, or `None` if they are given.
    fixed: Vec<Option<Vec<Point>>>,
    /// See [`Builder::classes`].
    classes: Vec<usize>,
}

impl Room {
    fn new(builder: &Builder<'_>) -> Self {
        let mesh = builder.mesh;
        let dimension = mesh.dimension();
        let count = builder.vertices.len();
        let mut fixed = vec![None; count];
        let cells: Vec<usize> = (0..mesh.cell_count())
            .filter(|&cell| builder.is_layered[cell])
            .collect();
        let mut edges = Vec::new();
        for &cell in &cells {
            let corners = &builder.cells[cell][..=dimension];
            for (i, &a) in corners.iter().enumerate() {
                fixed[a] = Some(Vec::new());
                for &b in &corners[..i] {
                    edges.extend([(a, b), (b, a)]);
                }
            }
        }
        edges.sort_unstable();
        edges.dedup();
        let mut starts = vec![0; count + 1];
        for &(a, _) in &edges {
            starts[a + 1] += 1;
        }
        for vertex in 0..count {
            starts[vertex + 1] += starts[vertex];
        }
        let connections = edges
            .iter()
            .map(|&(a, b)| {
                let length = norm(sub(builder.vertices[a], builder.vertices[b]));
                (b, 1.0 / length.powi(2))
            })
            .collect();
        for &cell in &cells {
            for facet in 0..=dimension {
                let is_inside = mesh.neighbor(cell, facet).is_some();
                if is_inside && builder.boundaries[cell][facet] == NONE {
                    continue;
                }
                let (normal, _) = mesh.facet_normal(cell, facet);
                for &corner in facet_vertices(dimension, facet) {
                    let vertex = builder.cells[cell][corner];
                    if builder.is_wall(cell, facet) {
                        fixed[vertex] = None;
                    } else if let Some(fixed) = &mut fixed[vertex] {
                        add_direction(fixed, normal, FLAT);
                    }
                }
            }
        }
        for (cell, _) in builder
            .is_layered
            .iter()
            .enumerate()
            .filter(|(_, is)| !**is)
        {
            for &vertex in &builder.cells[cell][..=dimension] {
                fixed[vertex] = None;
            }
        }
        for side in &builder.sides {
            fixed[side.top] = None;
        }
        for vertex in 0..count {
            // Vertices that are the same have the same limits.
            let class = builder.classes[vertex];
            if class != vertex {
                fixed[class] = match (fixed[class].take(), &fixed[vertex]) {
                    (Some(mut all), Some(own)) => {
                        own.iter().for_each(|&n| add_direction(&mut all, n, FLAT));
                        Some(all)
                    }
                    _ => None,
                };
            }
        }
        let fixed = builder.classes.iter().map(|&class| fixed[class].clone());
        let fixed = fixed.collect();
        Room {
            cells,
            starts,
            connections,
            fixed,
            classes: builder.classes.clone(),
        }
    }

    fn neighbors(&self, vertex: usize) -> &[(usize, f64)] {
        &self.connections[self.starts[vertex]..self.starts[vertex + 1]]
    }

    /// The force of the springs along all edges on each vertex that can move.
    fn forces(&self, movement: &[Point]) -> Vec<Point> {
        let mut forces = vec![[0.0; 3]; self.fixed.len()];
        for (vertex, &class) in self.classes.iter().enumerate() {
            if self.fixed[class].is_some() {
                for &(other, stiffness) in self.neighbors(vertex) {
                    let difference = sub(movement[other], movement[vertex]);
                    forces[class] = add(forces[class], scale(difference, stiffness));
                }
            }
        }
        for (force, fixed) in forces.iter_mut().zip(&self.fixed) {
            if let Some(fixed) = fixed {
                *force = without(*force, fixed);
            }
        }
        self.classes.iter().map(|&class| forces[class]).collect()
    }

    /// Lets the vertices inside follow those at the walls, by conjugate gradients.
    ///
    /// The stiffness of each vertex is the preconditioner.
    fn spread(&self, movement: &mut [Point]) {
        const TOLERANCE: f64 = 1e-3;
        const LIMIT: usize = 2000;
        let mut stiffness = vec![0.0; self.fixed.len()];
        for (vertex, &class) in self.classes.iter().enumerate() {
            stiffness[class] += self.neighbors(vertex).iter().map(|(_, s)| s).sum::<f64>();
        }
        let stiffness: Vec<f64> = self.classes.iter().map(|&class| stiffness[class]).collect();
        let scaled = |forces: &[Point]| -> Vec<Point> {
            let pairs = forces.iter().zip(&stiffness);
            pairs
                .map(|(&force, &s)| {
                    if s > 0.0 {
                        scale(force, 1.0 / s)
                    } else {
                        force
                    }
                })
                .collect()
        };
        // Vertices that are the same count once.
        let product = |a: &[Point], b: &[Point]| -> f64 {
            let own = self
                .classes
                .iter()
                .enumerate()
                .filter(|(v, class)| v == *class);
            own.map(|(vertex, _)| dot(a[vertex], b[vertex])).sum()
        };
        let mut forces = self.forces(movement);
        let mut direction = scaled(&forces);
        let mut energy = product(&forces, &direction);
        // Compared to the movement of the walls alone.
        let given: Vec<Point> = (movement.iter().zip(&self.fixed))
            .map(|(&movement, fixed)| if fixed.is_none() { movement } else { [0.0; 3] })
            .collect();
        let scale_of_forces = self.forces(&given);
        let target = TOLERANCE.powi(2) * product(&scale_of_forces, &scaled(&scale_of_forces));
        for _ in 0..LIMIT {
            if energy <= target {
                break;
            }
            let answer = self.forces(&direction);
            let step = -energy / product(&direction, &answer);
            for (movement, &direction) in movement.iter_mut().zip(&direction) {
                *movement = add(*movement, scale(direction, step));
            }
            for (force, &answer) in forces.iter_mut().zip(&answer) {
                *force = add(*force, scale(answer, step));
            }
            let next = scaled(&forces);
            let new = product(&forces, &next);
            for (direction, next) in direction.iter_mut().zip(next) {
                *direction = add(next, scale(*direction, new / energy));
            }
            energy = new;
        }
    }
}

/// The cells of one layer above a facet, given by the sorted vertices at its top.
///
/// All prisms with a common side divide it in the same way. The second value tells
/// whether the simplex has the opposite orientation of the facet with a point above.
fn simplices<'a>(
    tops: &'a [usize],
    level: usize,
    vertex: &'a impl Fn(usize, usize) -> usize,
) -> impl Iterator<Item = (Vec<usize>, bool)> + 'a {
    (0..tops.len()).filter_map(move |last| {
        let lower = tops[..=last].iter().map(|&top| vertex(top, level));
        let upper = tops[last..].iter().map(|&top| vertex(top, level + 1));
        // Only the ends of the side at `last` can be equal, where layers end.
        let is_flat = vertex(tops[last], level) == vertex(tops[last], level + 1);
        let is_reversed = (tops.len() - 1 - last) % 2 == 1;
        (!is_flat).then(|| (lower.chain(upper).collect(), is_reversed))
    })
}

fn facet_key(vertices: impl Iterator<Item = usize>) -> [usize; 3] {
    let mut key = [NONE; 3];
    for (key, vertex) in key.iter_mut().zip(vertices) {
        *key = vertex;
    }
    key.sort_unstable();
    key
}

/// Whether an order results from an odd number of swaps.
fn is_odd(order: &[usize]) -> bool {
    let inversions = (0..order.len()).map(|i| {
        let before = order[..i].iter();
        before.filter(|&&other| other > order[i]).count()
    });
    inversions.sum::<usize>() % 2 == 1
}

/// Adds a direction to orthogonal ones unless it nearly depends on them.
fn add_direction(directions: &mut Vec<Point>, new: Point, tolerance: f64) {
    let rest = without(new, directions);
    if norm(rest) > tolerance {
        directions.extend(unit(rest));
    }
}

/// The part of a vector that is orthogonal to some orthogonal directions.
fn without(vector: Point, directions: &[Point]) -> Point {
    directions.iter().fold(vector, |rest, &direction| {
        sub(rest, scale(direction, dot(rest, direction)))
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{MeshOptions, box_mesh, interval_mesh, mesh_sketch, rectangle_mesh};
    use weakform_geometry::Sketch;

    fn volume(mesh: &Mesh) -> f64 {
        (0..mesh.cell_count())
            .map(|cell| mesh.cell_measure(cell))
            .sum()
    }

    fn layers(mesh: &Mesh, names: &[&str], heights: &[f64]) -> BoundaryLayers {
        BoundaryLayers {
            boundaries: names
                .iter()
                .map(|name| mesh.boundary(name).unwrap())
                .collect(),
            domains: Vec::new(),
            heights: heights.to_vec(),
        }
    }

    fn assert_same_shape(mesh: &Mesh, new: &Mesh) {
        assert!((volume(new) / volume(mesh) - 1.0).abs() < 1e-9);
        for id in (0..mesh.boundary_names().len()).map(BoundaryId) {
            let [old, new] = [mesh, new].map(|mesh| mesh.boundary_measure(id));
            assert!(
                (new / old - 1.0).abs() < 1e-9,
                "boundary {id:?}: {old} {new}"
            );
        }
    }

    /// The lowest height of the cells at a boundary.
    fn first_height(mesh: &Mesh, name: &str) -> f64 {
        let id = mesh.boundary(name).unwrap();
        let facets = mesh.boundary_facets().iter();
        let heights = facets.filter(|facet| facet.boundary == id).map(|facet| {
            let size = mesh.cell_measure(facet.cell) * mesh.dimension() as f64;
            size / mesh.facet_measure(facet.cell, facet.facet)
        });
        heights.fold(f64::INFINITY, f64::min)
    }

    #[test]
    fn an_interval_gets_layers_at_its_end() {
        let mesh = interval_mesh(0.0, 1.0, 5);
        let new = mesh
            .with_layers(&layers(&mesh, &["x_min"], &[0.01, 0.02]))
            .unwrap();
        assert_same_shape(&mesh, &new);
        assert_eq!(new.cell_count(), 7);
        assert!((first_height(&new, "x_min") - 0.01).abs() < 1e-12);
    }

    #[test]
    fn a_channel_gets_layers_at_its_walls() {
        let mesh = rectangle_mesh([0.0, 0.0], [3.0, 1.0], [12, 6]);
        let heights = [0.01, 0.02, 0.04, 0.08];
        let new = mesh
            .with_layers(&layers(&mesh, &["y_min", "y_max"], &heights))
            .unwrap();
        assert_same_shape(&mesh, &new);
        assert_eq!(new.cell_count(), mesh.cell_count() + 2 * 12 * 2 * 4);
        assert!((first_height(&new, "y_min") - 0.01).abs() < 1e-12);
        // Corners between walls.
        let heights = [0.01, 0.02, 0.04];
        let new = mesh
            .with_layers(&layers(&mesh, &["y_min", "y_max", "x_min"], &heights))
            .unwrap();
        assert_same_shape(&mesh, &new);
        assert!((first_height(&new, "x_min") - 0.01).abs() < 1e-12);
    }

    #[test]
    fn layers_become_thinner_without_room() {
        let mesh = rectangle_mesh([0.0, 0.0], [3.0, 1.0], [12, 6]);
        let new = mesh
            .with_layers(&layers(&mesh, &["y_min", "y_max"], &[0.3, 0.6]))
            .unwrap();
        assert_same_shape(&mesh, &new);
        assert!(first_height(&new, "y_min") < 0.17);
    }

    #[test]
    fn every_tight_place_gets_thinner_layers() {
        // Sharp teeth of different length leave little room in many places.
        const TEETH: u32 = 4;
        let length = f64::from(TEETH);
        let mut corners = vec![[0.0, 0.0], [length, 0.0], [length, 1.0]];
        for tooth in (0..TEETH).rev().map(f64::from) {
            let tip = 0.2 + 0.7 * tooth / length;
            corners.extend([[tooth + 0.7, 1.0], [tooth + 0.5, tip], [tooth + 0.3, 1.0]]);
        }
        corners.push([0.0, 1.0]);
        let mut sketch = Sketch::default();
        let sides = sketch.polygon(&corners, &vec!["wall"; corners.len()]);
        sketch.domain("channel", &[&sides]);
        let mesh = mesh_sketch(&sketch, &MeshOptions::with_size(0.03)).unwrap();
        let new = mesh
            .with_layers(&layers(&mesh, &["wall"], &[0.1; 2]))
            .unwrap();
        assert_same_shape(&mesh, &new);
    }

    #[test]
    fn a_box_gets_layers_at_adjacent_walls() {
        let mesh = box_mesh([1.0, 1.0, 1.0], [4, 4, 4]);
        for names in [
            &["z_min"][..],
            &["z_min", "x_max"],
            &["z_min", "x_max", "y_min"],
        ] {
            let new = mesh
                .with_layers(&layers(&mesh, names, &[0.01, 0.02, 0.04]))
                .unwrap();
            assert_same_shape(&mesh, &new);
            assert_eq!(
                new.cell_count(),
                mesh.cell_count() + names.len() * 32 * 3 * 3
            );
            for name in names {
                assert!((first_height(&new, name) - 0.01).abs() < 1e-12);
            }
        }
    }

    #[test]
    fn layers_are_in_the_chosen_domain_only() {
        // A block at rest on the floor, surrounded by a fluid.
        let mesh = rectangle_mesh([0.0, 0.0], [3.0, 2.0], [12, 8]);
        let domains: Vec<usize> = (0..mesh.cell_count())
            .map(|cell| {
                let corners = &mesh.cell_points(cell)[..3];
                let [x, y] = [0, 1].map(|axis| corners.iter().map(|p| p[axis]).sum::<f64>() / 3.0);
                usize::from((1.0..2.0).contains(&x) && y < 1.0)
            })
            .collect();
        let names = vec!["fluid".to_owned(), "block".to_owned()];
        let mesh = mesh.with_domains(names, &domains).with_interfaces();
        let area = |mesh: &Mesh, domain: usize| -> f64 {
            let cells = (0..mesh.cell_count()).filter(|&cell| mesh.cell_domain(cell).0 == domain);
            cells.map(|cell| mesh.cell_measure(cell)).sum()
        };
        for walls in [&["fluid/block"][..], &["fluid/block", "y_min"], &["y_min"]] {
            for domains in [vec![DomainId(0)], Vec::new()] {
                let options = BoundaryLayers {
                    domains,
                    ..layers(&mesh, walls, &[0.01, 0.02, 0.04])
                };
                let new = mesh.with_layers(&options).unwrap();
                assert_same_shape(&mesh, &new);
                for domain in 0..2 {
                    assert!((area(&new, domain) - area(&mesh, domain)).abs() < 1e-9);
                }
                let has_many = new.cell_count() > mesh.cell_count() + 40;
                assert!(has_many, "{} cells", new.cell_count());
            }
        }
    }
}
