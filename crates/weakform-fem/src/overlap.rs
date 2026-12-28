//! Domains that lie at the same place with a mesh each.
//!
//! Integrals over what two cells have in common use the fields of both. Since the terms of
//! both sides share their quadrature points, nothing is lost or created by an exchange.

use std::collections::HashMap;
use std::sync::Arc;

use weakform_geometry::vector::{add, scale};
use weakform_kernels::map;
use weakform_mesh::common::{Simplex, common_parts, share};
use weakform_mesh::{DomainId, Locator, Point};

use crate::assembly::{Piece, ReferencePoint, Rules, Seam, Touch, TouchingPoint};
use crate::basis::Tables;
use crate::meeting::{Meeting, Way};
use crate::{Problem, Region, quadrature};

/// Cells of which the others cover less than this are too far outside to rely on the rest.
const LEAST_COVER: f64 = 0.01;

impl Problem {
    /// Lets the terms in some domains use fields in others that lie at the same place.
    ///
    /// Returns the number of the overlap for [`Region::Overlap`]. Every cell of the first
    /// domains counts completely, also where it reaches beyond the others along curved
    /// boundaries. All fields must exist already, because they determine the quadrature.
    ///
    /// # Panics
    /// If one of the sides has no cells.
    pub fn add_overlap(&mut self, sides: [&[DomainId]; 2]) -> usize {
        let mesh = &self.mesh;
        let is_in = |side: usize, cell: usize| sides[side].contains(&mesh.cell_domain(cell));
        let cells: Vec<usize> = (0..mesh.cell_count()).filter(|&c| is_in(0, c)).collect();
        assert!((0..mesh.cell_count()).any(|cell| is_in(1, cell)));
        let locator = Locator::new(mesh);
        let rule = quadrature::simplex(mesh.dimension(), self.quadrature_degree());
        let pieces = map(cells.len(), |index| {
            overlap_pieces(&locator, cells[index], &rule, |cell| is_in(1, cell))
        });
        self.meetings.push(Meeting {
            way: Way::Overlap(Arc::new(pieces.concat())),
            sides: [Vec::new(), Vec::new()],
        });
        self.meetings.len() - 1
    }
}

impl Problem {
    /// Lets the terms on a boundary use fields in cells of another mesh that ends there, or
    /// is divided by the same surface.
    ///
    /// `region` is a [`Region::Side`] or [`Region::VolumeSides`], and `other` the side of the
    /// other mesh. Returns the number for [`Region::Meeting`], whose first side is `region`.
    /// Both sides have the normal and the position of the first one, so that what leaves it
    /// enters the other one.
    ///
    /// # Panics
    /// If one of the sides has no facets.
    pub fn add_seam(&mut self, region: Region, other: Region) -> usize {
        let mesh = &self.mesh;
        let locator = Locator::new(mesh);
        let dimension = mesh.dimension();
        let targets = self.pieces(other, false, None).into_iter();
        let targets = targets.map(|piece| (piece.cell, piece.facet.expect("on a boundary")));
        let mut facets: HashMap<usize, Vec<usize>> = HashMap::default();
        targets.for_each(|(cell, facet)| facets.entry(cell).or_default().push(facet));
        let Rules {
            straight, curved, ..
        } = self.assembly_rules(region);
        let [straight, curved] = [straight, curved].map(|rules| {
            rules
                .into_iter()
                .map(Arc::new)
                .collect::<Vec<Arc<Vec<_>>>>()
        });
        let is_at_vertices = matches!(region, Region::VolumeSides(..));
        let pieces = self.pieces(region, false, None);
        let pieces = map(pieces.len(), |index| {
            let Piece { cell, facet, .. } = pieces[index];
            let facet = facet.expect("on a boundary");
            let shape = self.side(cell).shape;
            let own = match shape.is_curved() && !is_at_vertices {
                true => &curved[facet],
                false => &straight[facet],
            };
            let mut points = own.iter().enumerate().map(|(index, point)| {
                let (position, _) = shape.at(point.position, &point.tables);
                let place = locator.place(position, cell, |cell| facets.contains_key(&cell));
                let (target, place) = place.expect("the other side has facets");
                let share = |facet: usize| match facet {
                    0 => 1.0 - place[..dimension].iter().sum::<f64>(),
                    _ => place[facet - 1],
                };
                let near = facets[&target].iter().copied();
                let near = near.min_by(|&a, &b| share(a).total_cmp(&share(b)));
                let facet = near.expect("cells are only listed with facets");
                (
                    target,
                    TouchingPoint {
                        index,
                        place,
                        facet,
                    },
                )
            });
            let mut points: Vec<(usize, TouchingPoint)> = points.by_ref().collect();
            points.sort_by_key(|(target, _)| *target);
            let groups = points.chunk_by(|a, b| a.0 == b.0).map(|group| Piece {
                cell,
                facet: Some(facet),
                neighbor: Some(group[0].0),
                touch: Some(Touch {
                    points: group.iter().map(|(_, point)| *point).collect(),
                    own: Some(own.clone()),
                    seam: Some(Seam { is_at_vertices }),
                    is_opposite: false,
                }),
            });
            groups.collect::<Vec<_>>()
        });
        assert!(!pieces.is_empty());
        self.meetings.push(Meeting {
            way: Way::Overlap(Arc::new(pieces.concat())),
            sides: [Vec::new(), Vec::new()],
        });
        self.meetings.len() - 1
    }
}

/// The parts of a cell that others have in common with it.
fn overlap_pieces(
    locator: &Locator<'_>,
    cell: usize,
    rule: &[(Point, f64)],
    is_other: impl Fn(usize) -> bool,
) -> Vec<Piece> {
    let mesh = locator.mesh();
    let dimension = mesh.dimension();
    let corners = mesh.cell_points(cell);
    let mut parts = common_parts(locator, cell, locator, &is_other);
    let sizes = parts.iter().flat_map(|(_, simplices)| simplices);
    let covered: f64 = sizes.map(|simplex| share(simplex, dimension)).sum();
    let is_covered = covered >= LEAST_COVER;
    if !is_covered {
        // The closest places have to do.
        let mut whole = Simplex::default();
        (0..=dimension).for_each(|corner| whole[corner][corner] = 1.0);
        parts = vec![(usize::MAX, vec![whole])];
    }
    let factor = if is_covered { 1.0 / covered } else { 1.0 };
    let mut pieces = Vec::new();
    for (other, simplices) in parts {
        let (mut own, mut places) = (Vec::new(), Vec::new());
        for simplex in &simplices {
            let size = share(simplex, dimension) * factor;
            for (reference, weight) in rule {
                let first = 1.0 - reference[..dimension].iter().sum::<f64>();
                let place: [f64; 4] = std::array::from_fn(|i| {
                    let rest = (0..dimension).map(|d| simplex[d + 1][i] * reference[d]);
                    first * simplex[0][i] + rest.sum::<f64>()
                });
                let position = corners[..=dimension].iter().zip(place);
                let position =
                    position.fold([0.0; 3], |sum, (&p, share)| add(sum, scale(p, share)));
                let beyond = if is_covered {
                    Some((other, inner(locator.coordinates(other, position))))
                } else {
                    locator.place(position, cell, &is_other)
                };
                let reference = inner(place);
                own.push(ReferencePoint {
                    position: reference,
                    weight: weight * size,
                    tables: Tables::reference(dimension, reference),
                });
                places.push(beyond.expect("the other side has cells"));
            }
        }
        let own = Arc::new(own);
        let mut order: Vec<usize> = (0..places.len()).collect();
        order.sort_by_key(|&index| places[index].0);
        for group in order.chunk_by(|&a, &b| places[a].0 == places[b].0) {
            let points = group.iter().map(|&index| TouchingPoint {
                index,
                place: places[index].1,
                facet: 0,
            });
            pieces.push(Piece {
                cell,
                facet: None,
                neighbor: Some(places[group[0]].0),
                touch: Some(Touch {
                    points: points.collect(),
                    own: Some(own.clone()),
                    seam: None,
                    is_opposite: false,
                }),
            });
        }
    }
    pieces
}

/// Reference coordinates from barycentric ones.
fn inner([_, x, y, z]: [f64; 4]) -> Point {
    [x, y, z]
}

#[cfg(test)]
mod tests {
    use weakform_mesh::{Mesh, box_mesh, rectangle_mesh};
    use weakform_symbolic::Expr;

    use super::*;
    use crate::{Element, SolveOptions};

    /// Two fields at the same place, which are coupled in both directions.
    fn check(meshes: [Mesh; 2], twist: impl Fn(Point) -> Point + Copy) {
        let [first, second] = meshes;
        let mesh = first.with_overlay(&second.with_positions(twist), &|name| {
            Some(format!("{name}'"))
        });
        let dimension = mesh.dimension();
        let domains = [DomainId(0), DomainId(1)];
        let mut problem = Problem::new(mesh);
        let fields = ["u", "v"].map(|name| problem.add_field(name, 1, Element::Linear));
        for (field, domain) in fields.iter().zip(domains) {
            problem.restrict(*field, &[domain]);
        }
        // u - f = 0 and v - 2u + v^2/100 = 0, each tested on its own mesh.
        let [u, v] = fields;
        let x = Expr::coordinate(0);
        let own = problem.add_overlap([&domains[..1], &domains[1..]]);
        let exchange = u.neighbor(0) * 2.0;
        let square = 0.01 * v.value(0).pow(2.0);
        problem.add_term(Region::Domain(domains[0]), u.value_slot(0), u.value(0) - &x);
        let gain = Region::Overlap(own, 1);
        problem.add_term(gain, v.value_slot(0), v.value(0) + square - &exchange);
        let mut state = problem.zero_state();
        let report = problem.solve(&mut state, &SolveOptions::default());
        assert!(report.unwrap().newton_iterations < 6);
        // What one side gives is what the other one gets.
        let sum = |region, value: &Expr| problem.integrate(&state, region, value, 4).unwrap();
        let received = sum(Region::Overlap(own, 1), &exchange);
        let given = sum(Region::Overlap(own, 0), &(2.0 * u.value(0)));
        let total = sum(Region::Domain(domains[0]), &(2.0 * u.value(0)));
        assert!((given - received).abs() < 1e-12, "{given} {received}");
        assert!((given - total).abs() < 1e-12, "{given} {total}");
        let value = v.value(0) + 0.01 * v.value(0).pow(2.0) - 2.0 * x;
        let error = sum(Region::Domain(domains[1]), &value.pow(2.0)).sqrt();
        assert!(error < 1e-3, "{error} in {dimension} dimensions");
    }

    #[test]
    fn heat_passes_between_meshes_at_a_wall() {
        // One half conducts five times better, and has a mesh of its own.
        let halves = |divisions| {
            let mesh = rectangle_mesh([0.0; 2], [2.0, 1.0], divisions);
            let sum = |cell| {
                mesh.cell_points(cell)[..3]
                    .iter()
                    .map(|p| p[0])
                    .sum::<f64>()
            };
            let half = |cell| usize::from(sum(cell) > 3.0);
            let domains: Vec<usize> = (0..mesh.cell_count()).map(half).collect();
            mesh.with_domains(vec!["a".into(), "b".into()], &domains)
                .with_interfaces()
        };
        let fine = halves([8, 7]);
        let mesh =
            halves([4, 3]).with_overlay(&fine, &|name| (name != "a").then(|| format!("{name}'")));
        let [left, right] = ["a", "b'"].map(|name| mesh.domain(name).unwrap());
        let ends = ["x_min", "x_max'"].map(|name| mesh.boundary(name).unwrap());
        let [wall, other] = ["a/b'", "a/b"].map(|name| mesh.boundary(name).unwrap());
        for is_lumped in [false, true] {
            let mut problem = Problem::new(mesh.clone());
            let fields = ["u", "v"].map(|name| problem.add_field(name, 1, Element::Linear));
            for ((field, domain), (conductivity, end)) in
                (fields.iter().zip([left, right])).zip([(1.0, 0), (5.0, 1)])
            {
                problem.restrict(*field, &[domain]);
                for axis in 0..2 {
                    let flux = conductivity * field.derivative(0, axis);
                    let test = field.derivative_slot(0, axis);
                    problem.add_term(Region::Domain(domain), test, flux);
                }
                problem.constrain(*field, 0, ends[end], Expr::from(end as f64));
            }
            let region = match is_lumped {
                true => Region::VolumeSides(wall, right),
                false => Region::Side(wall, right),
            };
            let seam = problem.add_seam(region, Region::Side(other, left));
            let [u, v] = fields;
            let sides = [0, 1].map(|side| Region::Meeting(seam, side));
            let resistance = 0.3;
            let leaving = (v.value(0) - u.neighbor(0)) / resistance;
            problem.add_term(sides[0], v.value_slot(0), leaving);
            let entering = (v.neighbor(0) - u.value(0)) / resistance;
            problem.add_term(sides[1], u.value_slot(0), -entering);
            let mut state = problem.zero_state();
            let options = SolveOptions {
                tolerance: 1e-12,
                ..SolveOptions::default()
            };
            problem.solve(&mut state, &options).unwrap();
            let flux = 1.0 / (1.0 + resistance + 0.2);
            // What leaves one side enters the other one. The flux is not quite the same
            // everywhere, because facets end between the nodes of others.
            let supply = [0, 1].map(|i| problem.reaction(&state, fields[i], 0, ends[i]).unwrap());
            assert!((supply[0] + supply[1]).abs() < 1e-10, "{supply:?}");
            assert!((supply[1].abs() - flux).abs() < 1e-4, "{supply:?} {flux}");
            // The normal is the same on both sides.
            let x = |side| problem.integrate(&state, sides[side], &Expr::normal(0), 2);
            assert!((x(0).unwrap() + 1.0).abs() < 1e-12);
            assert!((x(1).unwrap() + 1.0).abs() < 1e-12);
        }
    }

    #[test]
    fn meshes_at_the_same_place_exchange_everything() {
        let twist = |[x, y, z]: Point| {
            let bell = x * (1.0 - x) * y * (1.0 - y);
            [x + 0.8 * bell, y - 0.6 * bell, z]
        };
        let square = |divisions| rectangle_mesh([0.0; 2], [1.0; 2], divisions);
        check([square([7, 5]), square([12, 13])], twist);
        let cube = |divisions| box_mesh([1.0; 3], divisions);
        check([cube([3, 4, 2]), cube([5, 4, 5])], twist);
    }
}
