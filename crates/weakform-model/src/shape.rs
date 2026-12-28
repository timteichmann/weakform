//! The deformed shape in pictures: how much it is exaggerated, and what is around solids.

use weakform_fem::{Error, Problem, Region, State};
use weakform_mesh::{DomainId, Locator, Mesh};
use weakform_symbolic::{Expr, Symbol};

use crate::gas_mesh::GasMesh;
use crate::plot::extent;

/// The displacement that is wanted at least, compared to the size of the model.
const VISIBLE: f64 = 0.05;
/// The distance at which nothing follows a solid anymore, compared to the size of the model.
const REACH: f64 = 0.15;

/// The factor that makes a displacement visible. It is a round number, and nothing that is
/// large already becomes larger. Shapes with any amplitude, as those of modes, become as large as
/// wanted.
pub(crate) fn suitable_factor(mesh: &Mesh, largest: f64, has_amplitude: bool) -> f64 {
    let size = extent(mesh).into_iter().fold(0.0, f64::max);
    let wanted = VISIBLE * size / largest;
    if !wanted.is_finite() {
        return 0.0;
    }
    if !has_amplitude {
        return wanted;
    }
    round_down(wanted).max(1.0)
}

/// The next smaller one of 1, 2, 5, 10, 20 and so on.
fn round_down(value: f64) -> f64 {
    let power = 10.0_f64.powf(value.log10().floor());
    let steps = [5.0, 2.0, 1.0].map(|step| step * power);
    let round = steps.into_iter().find(|step| *step <= value);
    round.unwrap_or(power)
}

/// Reduces a factor until no cell of a domain is nearly crushed or turned inside out, as
/// those in a gap that closes. The displacement is given at all vertices.
pub(crate) fn without_collapse(
    mesh: &Mesh,
    domain: DomainId,
    displacement: &[Vec<f64>],
    mut factor: f64,
) -> f64 {
    /// What has to remain of the volume of a cell.
    const REMAINDER: f64 = 0.2;
    let dimension = mesh.dimension();
    if mesh.is_surface() || displacement.len() < dimension {
        return factor;
    }
    let volume = |corners: &[usize], factor: f64| {
        let place = |vertex: usize, axis: usize| {
            mesh.vertices()[vertex][axis] + factor * displacement[axis][vertex]
        };
        let mut sides = [[0.0; 3], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
        for (side, &corner) in sides.iter_mut().zip(&corners[1..]) {
            for (axis, value) in side.iter_mut().enumerate().take(dimension) {
                *value = place(corner, axis) - place(corners[0], axis);
            }
        }
        let [a, b, c] = sides;
        a[0] * (b[1] * c[2] - b[2] * c[1]) - a[1] * (b[0] * c[2] - b[2] * c[0])
            + a[2] * (b[0] * c[1] - b[1] * c[0])
    };
    for cell in (0..mesh.cell_count()).filter(|&cell| mesh.cell_domain(cell) == domain) {
        let corners = mesh.cell_vertices(cell);
        let before = volume(corners, 0.0);
        while factor > 1.0 && volume(corners, factor) / before < REMAINDER {
            factor = round_down(0.99 * factor).max(1.0);
        }
    }
    factor
}

/// Whether a formula has a meaning in a domain: one of the fields in it exists there.
pub(crate) fn is_known_in(problem: &Problem, domain: DomainId, value: &Expr) -> bool {
    let (has_field, has_active) = (std::cell::Cell::new(false), std::cell::Cell::new(false));
    let original = GasMesh::find(problem.mesh()).original(domain);
    let is_here = |index: usize| index == domain.0 || index == original.0;
    // Parts for other domains vanish first.
    let here = value.substitute(&|symbol| match symbol {
        Symbol::Domain(index) => Some(f64::from(u8::from(is_here(index))).into()),
        _ => None,
    });
    here.substitute(&|symbol| {
        let field = match symbol {
            Symbol::Field(slot) => slot.field,
            _ => return None,
        };
        has_field.set(true);
        // Others may still be given everywhere, as those on boundaries.
        let is_active = problem.is_active(field, domain) || problem.is_on_boundaries(field);
        has_active.set(has_active.get() || is_active);
        None
    });
    !has_field.get() || has_active.get()
}

/// The domains with a displacement of their own.
pub(crate) fn moving_domains(problem: &Problem, displacement: &[Expr]) -> Vec<DomainId> {
    let all = (0..problem.mesh().domain_names().len()).map(DomainId);
    let is_moving = |domain: &DomainId| {
        let mut components = displacement.iter();
        components.any(|value| is_known_in(problem, *domain, value))
    };
    all.filter(is_moving).collect()
}

/// The displacement at all vertices and edges. What has none of its own follows solids close
/// to it, so that nothing tears in a picture. This is a drawing aid of our own.
pub(crate) fn displacement_everywhere(
    problem: &Problem,
    state: &State,
    displacement: &[Expr],
    moving: &[DomainId],
) -> Result<Vec<Vec<f64>>, Error> {
    let mesh = problem.mesh();
    let count = mesh.vertices().len() + mesh.edges().len();
    let mut all = vec![vec![f64::NAN; count]; displacement.len()];
    for &domain in moving {
        let own = problem.nodal_averages(state, Region::Domain(domain), displacement)?;
        for (values, own) in all.iter_mut().zip(own) {
            for (value, own) in values.iter_mut().zip(own) {
                if own.is_finite() {
                    *value = own;
                }
            }
        }
    }
    let is_axisymmetric = problem.coordinates() == weakform_fem::Coordinates::Axisymmetric;
    let around = Surroundings::new(mesh, moving);
    for (axis, values) in all.iter_mut().enumerate() {
        around.fill(mesh, values, is_axisymmetric && axis == 0);
    }
    Ok(all)
}

/// Links between the vertices of cells that do not move by themselves.
struct Surroundings {
    /// For each edge of these cells its ends and its stiffness.
    links: Vec<([usize; 2], f64)>,
    /// How much each vertex is held in its place.
    support: Vec<f64>,
    /// Vertices in the mesh of a gas, each with those around it in the other mesh.
    copies: Vec<(usize, [(usize, f64); 4])>,
}

impl Surroundings {
    fn new(mesh: &Mesh, moving: &[DomainId]) -> Self {
        let meshes = GasMesh::find(mesh);
        let reach = REACH * extent(mesh).into_iter().fold(0.0, f64::max);
        let mut stiffness = vec![0.0; mesh.edges().len()];
        let mut support = vec![0.0; mesh.vertices().len()];
        let mut copies = Vec::new();
        let mut is_copied = vec![false; mesh.vertices().len()];
        let mut locator = None;
        for cell in 0..mesh.cell_count() {
            let domain = mesh.cell_domain(cell);
            let corners = mesh.cell_vertices(cell);
            if moving.contains(&domain) {
                continue;
            }
            let original = meshes.original(domain);
            if original != domain {
                // Both meshes have the same shape.
                let locator = locator.get_or_insert_with(|| Locator::new(mesh));
                let is_there = |other: usize| mesh.cell_domain(other) == original;
                for &vertex in corners {
                    if std::mem::replace(&mut is_copied[vertex], true) {
                        continue;
                    }
                    let start = copies.last().map_or(0, |(_, start, _)| *start);
                    if let Some((other, shares)) =
                        locator.find(mesh.vertices()[vertex], start, is_there)
                    {
                        let mut around = [(0, 0.0); 4];
                        let known = mesh.cell_vertices(other).iter().zip(shares);
                        for (slot, (&corner, share)) in around.iter_mut().zip(known) {
                            *slot = (corner, share);
                        }
                        copies.push((vertex, other, around));
                    }
                }
                continue;
            }
            let size = mesh.cell_measure(cell);
            for &corner in corners {
                support[corner] += size / corners.len() as f64;
            }
            for &edge in mesh.cell_edges(cell) {
                let [a, b] = mesh.edges()[edge].map(|vertex| mesh.vertices()[vertex]);
                let square: f64 = (0..3).map(|i| (a[i] - b[i]).powi(2)).sum();
                stiffness[edge] += reach * reach * size / square;
            }
        }
        let links = mesh.edges().iter().copied().zip(stiffness);
        let copies = copies.into_iter();
        Surroundings {
            links: links.filter(|(_, stiffness)| *stiffness > 0.0).collect(),
            support,
            copies: copies.map(|(vertex, _, around)| (vertex, around)).collect(),
        }
    }

    /// Replaces unknown values by those that fade away with the distance from known ones.
    fn fill(&self, mesh: &Mesh, values: &mut [f64], is_radial: bool) {
        const STEPS: usize = 500;
        const ACCURACY: f64 = 1e-4;
        let count = mesh.vertices().len();
        let is_free: Vec<bool> = (0..count)
            .map(|vertex| {
                let is_on_axis = is_radial && mesh.vertices()[vertex][0].abs() < 1e-12;
                values[vertex].is_nan() && !is_on_axis && self.support[vertex] > 0.0
            })
            .collect();
        for value in values[..count].iter_mut().filter(|value| value.is_nan()) {
            *value = 0.0;
        }
        // The balance of forces at the free vertices, solved by conjugate gradients.
        let forces = |u: &[f64]| {
            let mut sum: Vec<f64> = u.iter().zip(&self.support).map(|(u, s)| u * s).collect();
            for ([a, b], stiffness) in &self.links {
                let force = stiffness * (u[*a] - u[*b]);
                sum[*a] += force;
                sum[*b] -= force;
            }
            for (sum, _) in sum.iter_mut().zip(&is_free).filter(|(_, free)| !**free) {
                *sum = 0.0;
            }
            sum
        };
        let mut diagonal = self.support.clone();
        for ([a, b], stiffness) in &self.links {
            diagonal[*a] += stiffness;
            diagonal[*b] += stiffness;
        }
        let dot = |a: &[f64], b: &[f64]| a.iter().zip(b).map(|(a, b)| a * b).sum::<f64>();
        let scaled = |r: &[f64]| -> Vec<f64> {
            let pairs = r.iter().zip(&diagonal);
            pairs
                .map(|(r, d)| if *d > 0.0 { r / d } else { 0.0 })
                .collect()
        };
        let mut solution = values[..count].to_vec();
        let mut rest: Vec<f64> = forces(&solution).iter().map(|force| -force).collect();
        let mut direction = scaled(&rest);
        let mut square = dot(&rest, &direction);
        let first = square;
        for _ in 0..STEPS {
            if square <= ACCURACY * ACCURACY * first {
                break;
            }
            let change = forces(&direction);
            let length = square / dot(&direction, &change);
            for i in 0..count {
                solution[i] += length * direction[i];
                rest[i] -= length * change[i];
            }
            let next = scaled(&rest);
            let new = dot(&rest, &next);
            for (direction, next) in direction.iter_mut().zip(next) {
                *direction = next + new / square * *direction;
            }
            square = new;
        }
        values[..count].copy_from_slice(&solution);
        for (vertex, around) in &self.copies {
            values[*vertex] = around.iter().map(|&(v, share)| share * solution[v]).sum();
        }
        for (edge, &[a, b]) in mesh.edges().iter().enumerate() {
            if values[count + edge].is_nan() {
                values[count + edge] = 0.5 * (values[a] + values[b]);
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_gap_does_not_close_by_exaggeration() {
        // The top moves down by a hundredth of the height, which stays visible.
        let mesh = weakform_mesh::box_mesh([1.0, 1.0, 1.0], [2, 2, 2]);
        let height = |vertex: &[f64; 3]| -0.01 * vertex[2];
        let down = mesh.vertices().iter().map(height).collect();
        let still = vec![0.0; mesh.vertices().len()];
        let displacement = [still.clone(), still, down];
        let limit = |factor| without_collapse(&mesh, DomainId(0), &displacement, factor);
        assert!((limit(1000.0) - 50.0).abs() < 1e-9);
        assert!((limit(20.0) - 20.0).abs() < 1e-9);
    }

    #[test]
    fn factors_are_round_and_never_reduce_a_displacement() {
        let mesh = weakform_mesh::box_mesh([1.0, 1.0, 1.0], [1, 1, 1]);
        for (largest, factor) in [(1e-5, 5000.0), (3e-4, 100.0), (0.04, 1.0), (0.5, 1.0)] {
            let found = suitable_factor(&mesh, largest, true);
            assert!((found / factor - 1.0).abs() < 1e-9, "{largest}: {found}");
        }
        assert!((suitable_factor(&mesh, 0.5, false) - 0.1).abs() < 1e-12);
        assert_eq!(suitable_factor(&mesh, 0.0, true), 0.0);
    }
}
