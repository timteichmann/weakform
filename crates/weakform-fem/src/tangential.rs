//! Prescribed tangential parts of fields on edge elements.

use weakform_geometry::vector::dot;
use weakform_mesh::{BoundaryId, Point, facet_vertices};
use weakform_symbolic::Part;

use crate::assembly::Shape;
use crate::basis::{Tables, reference_nodes};
use crate::problem::FieldData;
use crate::{Problem, quadrature};

/// Exact for functions of this degree more than needed for the element.
const DEGREE: usize = 7;

impl Problem {
    /// Unknowns that determine the tangential part of a field on a boundary, with
    /// the values that represent a given vector field best.
    pub(crate) fn tangential_values(
        &self,
        field: &FieldData,
        boundary: BoundaryId,
        value: &dyn Fn(Point) -> Point,
    ) -> Vec<(usize, f64)> {
        let nodes = self.boundary_nodes(field, boundary);
        let edge_count = self.mesh.edges().len();
        let [per_edge, per_triangle] = field.element.edge_values();
        let rule = quadrature::simplex(1, DEGREE);
        let mut result: Vec<(usize, f64)> = Vec::with_capacity(nodes.len());
        let is_edge = |node: &&usize| **node < edge_count;
        for &edge in nodes.iter().take_while(is_edge) {
            // Along an edge, the functions are 1, 1 - 2 t and 1 - 6 t + 6 t^2, which are
            // orthogonal.
            let mut parts = [0.0; 3];
            for ([t, ..], weight) in &rule {
                let (position, tangent) = self.mesh.edge_curve(edge, *t);
                let along = weight * dot(value(position), tangent);
                parts[0] += along;
                parts[1] += 3.0 * along * (1.0 - 2.0 * t);
                parts[2] += 5.0 * along * (1.0 - 6.0 * t + 6.0 * t * t);
            }
            for (k, part) in parts.into_iter().take(per_edge).enumerate() {
                result.push((field.offset + k * edge_count + edge, part));
            }
        }
        if per_triangle > 0 && self.mesh.dimension() == 3 {
            let known = result.iter().copied().collect();
            for facet in self.mesh.boundary_facets() {
                if facet.boundary == boundary {
                    result.extend(self.face_values(field, facet.cell, facet.facet, value, &known));
                }
            }
        }
        result
    }

    /// The part on a face that remains after subtracting that of its edges.
    fn face_values(
        &self,
        field: &FieldData,
        cell: usize,
        facet: usize,
        value: &dyn Fn(Point) -> Point,
        known: &std::collections::HashMap<usize, f64>,
    ) -> Vec<(usize, f64)> {
        let element = field.element;
        let [_, count] = element.edge_values();
        let shape = Shape::new(&self.mesh, cell);
        let vertices = self.mesh.cell_vertices(cell);
        let locals = element.facet_nodes(3, facet);
        let (edges, faces) = locals.split_at(locals.len() - count);
        let corners = reference_nodes(3);
        let [origin, u, v] = [0, 1, 2].map(|i| corners[facet_vertices(3, facet)[i]]);
        let directions = [u, v].map(|end| -> Point { std::array::from_fn(|i| end[i] - origin[i]) });
        // The normal equations with their right side.
        let mut rows = vec![vec![0.0; count + 1]; count];
        for ([s, t, _], weight) in quadrature::simplex(2, DEGREE) {
            let reference: Point =
                std::array::from_fn(|i| origin[i] + s * directions[0][i] + t * directions[1][i]);
            let tables = Tables::reference(3, reference);
            let (position, geometry) = shape.at(reference, &tables);
            let tables = geometry.physical_tables(&tables);
            let values: Vec<_> = (0..3)
                .map(|i| tables.functions(element, i, Part::Value, vertices))
                .collect();
            let function = |local: usize| -> Point { std::array::from_fn(|i| values[i][local]) };
            let mut rest = value(position);
            for &local in edges {
                let factor = known[&(field.offset + self.node(field, cell, local))];
                let part = function(local);
                for i in 0..3 {
                    rest[i] -= factor * part[i];
                }
            }
            for direction in directions {
                let tangent = geometry.along(direction);
                let mut parts: Vec<f64> = (faces.iter())
                    .map(|&local| dot(function(local), tangent))
                    .collect();
                parts.push(dot(rest, tangent));
                for (row, own) in rows.iter_mut().zip(&parts) {
                    for (entry, part) in row.iter_mut().zip(&parts) {
                        *entry += weight * own * part;
                    }
                }
            }
        }
        // The matrix is positive definite, so that no exchanges are needed.
        for k in 0..count {
            let own = rows[k].clone();
            for (_, row) in rows.iter_mut().enumerate().filter(|(i, _)| *i != k) {
                let factor = row[k] / own[k];
                row.iter_mut().zip(&own).for_each(|(a, b)| *a -= factor * b);
            }
        }
        let solution = rows.iter().enumerate().map(|(k, row)| {
            let node = self.node(field, cell, faces[k]);
            (field.offset + node, row[count] / row[k])
        });
        solution.collect()
    }
}
