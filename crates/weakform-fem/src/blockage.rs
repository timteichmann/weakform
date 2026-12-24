//! Finds passages that a mesh blocks.

use std::collections::{HashMap, HashSet};

use weakform_geometry::vector::{add, scale};
use weakform_mesh::{BoundaryId, Point, unite};

use crate::problem::{Constraint, Field, FieldData, Problem};

impl Problem {
    /// Places where a field cannot pass because its value is given at all nodes of the cells
    /// between opposite boundaries, as at the walls of a gap that is one cell wide.
    ///
    /// The free nodes of connected cells then form several groups, or there are none.
    pub fn blockages(&self, field: Field) -> Vec<Point> {
        let data = self.data(field);
        let mesh = self.mesh();
        let sides = 0..=mesh.dimension();
        let is_active = |cell: usize| self.is_active(field.id(), mesh.cell_domain(cell));
        let cells: Vec<usize> = (0..mesh.cell_count()).filter(|&c| is_active(c)).collect();
        let (is_fixed, is_closed) = self.fixed_nodes(field, data);
        let locals = data.element.local_count(mesh.dimension());
        let free = |cell: usize| {
            let nodes = (0..locals).map(move |local| self.node(data, cell, local));
            nodes.filter(|&node| !is_fixed[node])
        };

        let mut groups: Vec<usize> = (0..is_fixed.len()).collect();
        let pairs = cells.iter().flat_map(|&cell| {
            let first = free(cell).next();
            free(cell).filter_map(move |node| Some([first?, node]))
        });
        unite(&mut groups, pairs);
        let group_of = |cell: usize| free(cell).next().map(|node| groups[node]);

        // Whatever is on both sides of a wall is separate.
        let mut closed = HashSet::new();
        for facet in mesh.boundary_facets() {
            if is_closed[facet.boundary.0] {
                closed.extend(mesh.facet_sides(facet));
            }
        }
        let neighbors = |cell: usize| {
            let open = sides
                .clone()
                .filter(|&side| !closed.contains(&(cell, side)));
            let next = open.filter_map(|side| mesh.neighbor(cell, side));
            next.filter(|&next| is_active(next)).collect::<Vec<_>>()
        };
        let mut regions: Vec<usize> = (0..mesh.cell_count()).collect();
        let pairs = cells
            .iter()
            .flat_map(|&cell| neighbors(cell).into_iter().map(move |next| [cell, next]));
        unite(&mut regions, pairs);

        // The number of cells in each group of each region.
        let mut sizes: HashMap<usize, HashMap<usize, usize>> = HashMap::new();
        for &cell in &cells {
            let region = sizes.entry(regions[cell]).or_default();
            if let Some(group) = group_of(cell) {
                *region.entry(group).or_default() += 1;
            }
        }
        let mut sizes: Vec<_> = sizes.into_iter().collect();
        sizes.sort_unstable_by_key(|(region, _)| *region);
        let mut blockages = Vec::new();
        for (region, groups) in sizes {
            let Some((&largest, _)) = groups.iter().max_by_key(|(group, size)| (**size, **group))
            else {
                blockages.push(self.center(region));
                continue;
            };
            let mut others: Vec<usize> = groups.into_keys().filter(|&g| g != largest).collect();
            others.sort_unstable();
            for group in others {
                // The shortest way to another group leads through the blockage.
                let mut path: Vec<usize> = cells
                    .iter()
                    .copied()
                    .filter(|&cell| group_of(cell) == Some(group))
                    .collect();
                let mut before: HashMap<usize, usize> = path.iter().map(|&c| (c, c)).collect();
                let mut next = 0;
                while next < path.len() {
                    let cell = path[next];
                    if group_of(cell).is_some_and(|other| other != group) {
                        let step = |cell: &usize| Some(before[cell]).filter(|last| last != cell);
                        let way: Vec<usize> = std::iter::successors(Some(cell), step).collect();
                        blockages.push(self.center(way[way.len() / 2]));
                        break;
                    }
                    for other in neighbors(cell) {
                        before.entry(other).or_insert_with(|| {
                            path.push(other);
                            cell
                        });
                    }
                    next += 1;
                }
            }
        }
        blockages
    }

    /// The nodes and boundaries where all components of a field are given.
    fn fixed_nodes(&self, field: Field, data: &FieldData) -> (Vec<bool>, Vec<bool>) {
        let boundary_count = self.mesh().boundary_names().len();
        let mut counts = vec![0; self.node_count(data)];
        let mut boundary_counts = vec![0; boundary_count];
        for wanted in 0..field.components() {
            let mut given: Vec<usize> = Vec::new();
            for constraint in &self.constraints {
                if let Constraint::Component {
                    field: other,
                    component,
                    boundary,
                    other: None,
                    ..
                } = constraint
                    && (*other, *component) == (field, wanted)
                {
                    given.push(boundary.0);
                }
            }
            given.sort_unstable();
            given.dedup();
            let mut nodes: Vec<usize> = (given.iter())
                .flat_map(|&boundary| self.boundary_nodes(data, BoundaryId(boundary)))
                .collect();
            nodes.sort_unstable();
            nodes.dedup();
            given.into_iter().for_each(|b| boundary_counts[b] += 1);
            nodes.into_iter().for_each(|node| counts[node] += 1);
        }
        let [nodes, boundaries] = [counts, boundary_counts].map(|counts| {
            let is_given = counts.into_iter().map(|count| count == field.components());
            is_given.collect()
        });
        (nodes, boundaries)
    }

    fn center(&self, cell: usize) -> Point {
        let count = self.dimension() + 1;
        let points = self.mesh().cell_points(cell);
        let sum = points[..count].iter().fold([0.0; 3], |sum, &p| add(sum, p));
        scale(sum, 1.0 / count as f64)
    }
}

#[cfg(test)]
mod tests {
    use weakform_mesh::rectangle_mesh;

    use super::*;
    use crate::Element;

    /// The blockages of a channel with walls at the bottom and top.
    fn blockages(across: usize, element: Element) -> usize {
        let mesh = rectangle_mesh([0.0, 0.0], [10.0, 1.0], [10, across]);
        let walls = ["y_min", "y_max"].map(|name| mesh.boundary(name).unwrap());
        let mut problem = Problem::new(mesh);
        let velocity = problem.add_field("velocity", 2, element);
        for wall in walls {
            for component in 0..2 {
                problem.constrain(velocity, component, wall, 0.0);
            }
        }
        problem.blockages(velocity).len()
    }

    #[test]
    fn a_single_linear_cell_blocks_a_channel() {
        assert_eq!(blockages(1, Element::Linear), 1);
        assert_eq!(blockages(2, Element::Linear), 0);
        assert_eq!(blockages(1, Element::Quadratic), 0);
    }
}
