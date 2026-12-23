//! Prescribed tangential parts of fields on edge elements.

use weakform_mesh::{BoundaryId, Point, facet_vertices};
use weakform_symbolic::Part;

use crate::assembly::Shape;
use crate::basis::{Element, Tables, reference_nodes};
use crate::problem::FieldData;
use crate::{Problem, quadrature};

/// Exact for functions of this degree more than needed for the element.
const DEGREE: usize = 5;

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
        let rule = quadrature::simplex(1, DEGREE);
        let mut result: Vec<(usize, f64)> = Vec::with_capacity(nodes.len());
        let is_edge = |node: &&usize| **node < edge_count;
        for &edge in nodes.iter().take_while(is_edge) {
            // Along an edge, the functions are 1 and 1 - 2 t.
            let (mut mean, mut slope) = (0.0, 0.0);
            for ([t, ..], weight) in &rule {
                let (position, tangent) = self.mesh.edge_curve(edge, *t);
                let along = weight * dot(value(position), tangent);
                mean += along;
                slope += 3.0 * along * (1.0 - 2.0 * t);
            }
            result.push((field.offset + edge, mean));
            if field.element == Element::QuadraticEdge {
                result.push((field.offset + edge_count + edge, slope));
            }
        }
        if field.element == Element::QuadraticEdge && self.dimension() == 3 {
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
    ) -> [(usize, f64); 2] {
        let element = field.element;
        let shape = Shape::new(&self.mesh, cell);
        let vertices = self.mesh.cell_vertices(cell);
        let locals = element.facet_nodes(3, facet);
        let (edges, faces) = locals.split_at(locals.len() - 2);
        let corners = reference_nodes(3);
        let [origin, u, v] = [0, 1, 2].map(|i| corners[facet_vertices(3, facet)[i]]);
        let directions = [u, v].map(|end| -> Point { std::array::from_fn(|i| end[i] - origin[i]) });
        let mut matrix = [[0.0; 2]; 2];
        let mut right = [0.0; 2];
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
                let factor = known[&(field.offset + element.node(&self.mesh, cell, local))];
                let part = function(local);
                for i in 0..3 {
                    rest[i] -= factor * part[i];
                }
            }
            for direction in directions {
                let tangent = geometry.along(direction);
                let parts = [0, 1].map(|k| dot(function(faces[k]), tangent));
                for i in 0..2 {
                    right[i] += weight * parts[i] * dot(rest, tangent);
                    for j in 0..2 {
                        matrix[i][j] += weight * parts[i] * parts[j];
                    }
                }
            }
        }
        let [[a, b], [c, d]] = matrix;
        let determinant = a * d - b * c;
        let solution = [
            (d * right[0] - b * right[1]) / determinant,
            (a * right[1] - c * right[0]) / determinant,
        ];
        [0, 1].map(|k| {
            let node = element.node(&self.mesh, cell, faces[k]);
            (field.offset + node, solution[k])
        })
    }
}

fn dot(a: Point, b: Point) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
