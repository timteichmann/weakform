//! Surfaces in space from the boundaries of solids.

use weakform_geometry::hash::HashMap;

use std::collections::BTreeMap;

use crate::delaunay2::sorted2;
use crate::{BoundaryId, Mesh, NONE, Point, facet_vertices};

impl Mesh {
    /// The surface that consists of some boundaries and interfaces of a mesh of tetrahedra.
    ///
    /// Each of them becomes a domain, whose normal points out of the cells that the boundary
    /// belongs to. The edges between different boundaries of the original mesh become
    /// boundaries with names like `a/b`, where those in the surface come first.
    ///
    /// # Panics
    /// If the mesh does not consist of tetrahedra.
    pub fn surface(&self, boundaries: &[BoundaryId]) -> Mesh {
        assert_eq!(self.dimension(), 3);
        let place = |id: BoundaryId| boundaries.iter().position(|&other| other == id);
        let mut numbers = vec![NONE; self.vertices().len()];
        let mut vertices: Vec<Point> = Vec::new();
        let (mut cells, mut domains) = (Vec::new(), Vec::new());
        // The boundaries at each edge, in the order of their names.
        let mut beside: HashMap<[usize; 2], Vec<usize>> = HashMap::default();
        for facet in self.boundary_facets() {
            let cell = self.cell_vertices(facet.cell);
            let corners = [0, 1, 2].map(|i| cell[facet_vertices(3, facet.facet)[i]]);
            let own = place(facet.boundary);
            let order = own.unwrap_or(boundaries.len() + facet.boundary.0);
            for i in 0..3 {
                let edge = sorted2([corners[i], corners[(i + 1) % 3]]);
                beside.entry(edge).or_default().push(order);
            }
            let Some(own) = own else {
                continue;
            };
            domains.push(own);
            cells.push(corners.map(|vertex| {
                if numbers[vertex] == NONE {
                    numbers[vertex] = vertices.len();
                    vertices.push(self.vertices()[vertex]);
                }
                numbers[vertex]
            }));
        }
        let name = |order: usize| {
            let id = boundaries.get(order).copied();
            let id = id.unwrap_or_else(|| BoundaryId(order - boundaries.len()));
            self.boundary_names()[id.0].clone()
        };
        let mut groups: BTreeMap<Vec<usize>, Vec<[usize; 2]>> = BTreeMap::new();
        for (edge, mut orders) in beside {
            let count = orders.len();
            orders.sort_unstable();
            orders.dedup();
            let is_inside = orders.len() == 1 && count == 2;
            if !is_inside && orders[0] < boundaries.len() {
                let edge = sorted2(edge.map(|vertex| numbers[vertex]));
                groups.entry(orders).or_default().push(edge);
            }
        }
        let (mut names, mut classes) = (Vec::new(), HashMap::default());
        for (orders, edges) in groups {
            classes.extend(edges.into_iter().map(|edge| (edge, names.len())));
            let parts: Vec<String> = orders.into_iter().map(name).collect();
            names.push(parts.join("/"));
        }
        let classify = |facet: &[usize]| classes.get(&sorted2([facet[0], facet[1]])).copied();
        let mut surface = Mesh::in_space(3, vertices, cells, names, classify);
        let own_names = boundaries.iter().map(|id| &self.boundary_names()[id.0]);
        surface = surface.with_domains(own_names.cloned().collect(), &domains);
        if self.is_curved() {
            let edges = self.edges().iter().enumerate();
            let middles = edges.filter_map(|(index, edge)| {
                let ends = edge.map(|vertex| numbers[vertex]);
                let middle = self.edge_middle(index);
                (!ends.contains(&NONE)).then(|| (sorted2(ends), middle))
            });
            surface.bend_edges(&middles.collect());
        }
        surface
    }
}
