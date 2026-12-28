//! Sizes and shapes of cells that suit a solution.
//!
//! They follow from a metric with the second derivatives of the fields.

use weakform_geometry::vector::{Point, add, cross, dot, scale, sub};
use weakform_mesh::{DomainId, Locator, Metric, count_cells, metric_of_cell};
use weakform_symbolic::Expr;

use crate::{Element, Error, Field, Problem, Region, State};

/// Cells are not longer than this, relative to their thickness.
const LONGEST: f64 = 30.0;
/// The part of the mean curvature that counts everywhere, so that rounding does not.
const LEAST_CURVATURE: f64 = 0.01;
/// Squared errors, relative to the size of a field in a cell, that belong to cells which
/// resolve it well, or not at all.
const RESOLVED: f64 = 1e-4;
const UNRESOLVED: f64 = 0.01;
/// The power of the size with which squared errors fall in cells that resolve nothing.
const ROUGH: f64 = 1.5;
/// Changes of the size of cells at a time.
const SMALLER: f64 = 0.03;
const LARGER: f64 = 2.0;
/// The rate at which sizes grow with the distance.
const GROWTH: f64 = 0.6;

/// What is known about a cell of the present mesh.
struct Part {
    /// The part of the sum of all squared errors.
    error: f64,
    /// The powers of the size with which the error of a new cell falls, and that of all of
    /// them that take the place of this one.
    own: f64,
    all: f64,
    is_kept: bool,
}

impl Part {
    /// The size of new cells with a wanted error, relative to the present size.
    fn size(&self, error: f64) -> f64 {
        if self.is_kept {
            return 1.0;
        }
        let size = (error / self.error).powf(1.0 / self.own);
        size.clamp(SMALLER, LARGER)
    }
}

/// What the cells of a new mesh have to suit.
pub struct Adaptation {
    /// For each vertex, the sum of the curvatures of all fields, each relative to its mean.
    curvatures: Vec<Metric>,
    /// The highest degree of a field.
    degree: usize,
}

impl Adaptation {
    pub fn new(problem: &Problem) -> Self {
        Adaptation {
            curvatures: vec![Metric([0.0; 6]); problem.mesh().vertices().len()],
            degree: 1,
        }
    }

    /// The highest degree of a field.
    pub fn degree(&self) -> usize {
        self.degree
    }

    /// Considers how a field varies in all directions.
    ///
    /// Fields of edge elements only count with the errors of cells.
    pub fn add(&mut self, problem: &Problem, state: &State, field: Field) -> Result<(), Error> {
        let element = problem.fields[field.id().0].element;
        self.degree = self.degree.max(element.degree());
        let Some(own) = problem.curvatures(state, field)? else {
            return Ok(());
        };
        let sizes = own.iter().map(trace);
        let mean = sizes.sum::<f64>() / own.len() as f64;
        if mean > 0.0 {
            for (sum, own) in self.curvatures.iter_mut().zip(own) {
                *sum = Metric::combine([(1.0, *sum), (1.0 / mean, own)]);
            }
        }
        Ok(())
    }

    /// The metric at the vertices of a mesh in which all cells have a similar error, if they
    /// have the given contributions to its square at present.
    ///
    /// `roughness` is the squared error in each cell relative to the square of the size of
    /// the field there. It is small where the mesh resolves the solution. The sum of all
    /// contributions falls to the part `reduction`, unless this needs more cells than `limit`.
    /// There are not fewer cells than at present. Cells keep their size where `is_kept` is
    /// true.
    pub fn metrics(
        &self,
        problem: &Problem,
        (squares, roughness): (&[f64], &[f64]),
        is_kept: &dyn Fn(DomainId) -> bool,
        reduction: f64,
        limit: f64,
    ) -> Vec<Metric> {
        let mesh = problem.mesh();
        let dimension = mesh.dimension();
        let power = dimension as f64;
        let smooth = 2.0 * self.degree as f64;
        let sum: f64 = squares.iter().sum();
        let parts = squares.iter().zip(roughness).enumerate();
        let parts = parts.map(|(cell, (error, rough))| {
            // Errors fall slowly at places that are never resolved, such as sharp corners.
            let rough = (rough / RESOLVED).max(1.0).ln() / (UNRESOLVED / RESOLVED).ln();
            let rough = rough.min(1.0);
            // The error of all new cells, and that of each of them, fall with these powers of
            // the size. Not all new cells touch the rough place.
            let all = smooth + rough * (ROUGH - smooth);
            let own = all + power - rough;
            Part {
                error: error / sum,
                own,
                all,
                is_kept: is_kept(mesh.cell_domain(cell)),
            }
        });
        let parts: Vec<Part> = parts.collect();
        let present = parts.len() as f64;
        let is_sufficient = |wanted: f64| {
            let (mut count, mut error) = (0.0, 0.0);
            for part in &parts {
                let size = part.size(wanted);
                count += size.powf(-power);
                error += part.error * size.powf(part.all);
            }
            count >= limit || error <= reduction && count >= present
        };
        // The error of each new cell.
        let (mut low, mut high) = (1e-30, 1.0);
        for _ in 0..60 {
            let middle = f64::sqrt(low * high);
            if is_sufficient(middle) {
                low = middle;
            } else {
                high = middle;
            }
        }
        // Means of the logarithms of the density in the cells around each vertex.
        let mut densities = vec![(0.0, 0.0); mesh.vertices().len()];
        for (cell, part) in parts.iter().enumerate() {
            let own = metric_of_cell(&mesh.cell_points(cell), dimension);
            let density = own.determinant().sqrt() * part.size(low).powf(-power);
            for &v in mesh.cell_vertices(cell) {
                densities[v].0 += density.ln();
                densities[v].1 += 1.0;
            }
        }
        let shapes = self.curvatures.iter().zip(densities);
        let wanted: Vec<Metric> = shapes
            .map(|(curvature, (sum, number))| {
                shape(curvature, dimension).scaled_in(f64::exp(sum / number), dimension)
            })
            .collect();
        // Limits of sizes and the shapes of cells change their number.
        let planned = parts.iter().map(|part| part.size(low).powf(-power));
        let planned = planned.sum::<f64>().min(limit);
        let mut level = 1.0;
        let mut metrics = Vec::new();
        for _ in 0..4 {
            let scaled = wanted.iter().map(|m| m.scaled_in(level, dimension));
            metrics = scaled.collect();
            mesh.limit_metrics(&mut metrics, GROWTH);
            let count = count_cells(mesh, &metrics);
            level *= (planned / count).max(1.0) * (limit / count).min(1.0);
        }
        metrics
    }
}

fn trace(metric: &Metric) -> f64 {
    metric.0[..3].iter().sum()
}

/// The metric with a determinant of 1 for cells that are long where a field varies little.
fn shape(curvature: &Metric, dimension: usize) -> Metric {
    let eigen = curvature.eigen();
    // One of the axes is perpendicular to a plane.
    let is_used = |axis: &Point| dimension == 3 || axis[2].abs() < 0.5;
    let used = eigen.iter().filter(|(_, axis)| is_used(axis));
    let highest = used.map(|(value, _)| *value).fold(0.0, f64::max) + LEAST_CURVATURE;
    let lowest = highest / (LONGEST * LONGEST);
    let values = eigen.map(|(value, axis)| {
        let value = if is_used(&axis) {
            (value + LEAST_CURVATURE).max(lowest)
        } else {
            1.0
        };
        (value, axis)
    });
    let product: f64 = values.iter().map(|(value, _)| value).product();
    let factor = product.powf(-1.0 / dimension as f64);
    Metric::from_eigen(values.map(|(value, axis)| {
        let is_used = is_used(&axis);
        (if is_used { factor * value } else { 1.0 }, axis)
    }))
}

impl Problem {
    /// The sum of the absolute second derivatives of all components of a field at the
    /// vertices, as matrices with positive eigenvalues.
    fn curvatures(&self, state: &State, field: Field) -> Result<Option<Vec<Metric>>, Error> {
        let data = &self.fields[field.id().0];
        let is_cellwise = matches!(
            data.element,
            Element::Constant | Element::DiscontinuousLinear
        );
        if !is_cellwise && !data.element.is_nodal() {
            return Ok(None);
        }
        let dimension = self.dimension();
        let count = self.mesh.vertices().len();
        let mut sums = vec![Metric([0.0; 6]); count];
        let mut weights = vec![0.0; count];
        for domain in (0..self.mesh.domain_names().len()).map(DomainId) {
            if !self.is_active(field.id(), domain) {
                continue;
            }
            let region = Region::Domain(domain);
            let cells = 0..self.mesh.cell_count();
            let cells: Vec<usize> = cells
                .filter(|&c| self.mesh.cell_domain(c) == domain)
                .collect();
            for component in 0..data.components {
                let gradients: Vec<Vec<f64>> = if data.element.is_nodal() {
                    let slopes = (0..dimension).map(|axis| field.derivative(component, axis));
                    self.nodal_averages(state, region, &slopes.collect::<Vec<Expr>>())?
                } else {
                    // The derivatives within cells do not know about jumps.
                    let values = self.nodal_average(state, region, &field.value(component))?;
                    self.recovered_gradient(&cells, &values)
                };
                for &cell in &cells {
                    let rows = gradients
                        .iter()
                        .map(|slope| self.linear_gradient(cell, slope));
                    let mut matrix = [[0.0; 3]; 3];
                    for (row, slope) in matrix.iter_mut().zip(rows) {
                        *row = slope;
                    }
                    let mean = std::array::from_fn(|i| {
                        std::array::from_fn(|j| (matrix[i][j] + matrix[j][i]) / 2.0)
                    });
                    let own = Metric::from_matrix(mean).map(f64::abs);
                    let volume = self.mesh.cell_measure(cell);
                    for &v in self.mesh.cell_vertices(cell) {
                        sums[v] = Metric::combine([(1.0, sums[v]), (volume, own)]);
                        weights[v] += volume;
                    }
                }
            }
        }
        for (sum, weight) in sums.iter_mut().zip(weights) {
            if weight > 0.0 {
                *sum = sum.scaled(1.0 / weight);
            }
        }
        Ok(Some(sums))
    }

    /// The gradient of a linear function in a cell, given at the vertices.
    fn linear_gradient(&self, cell: usize, values: &[f64]) -> Point {
        let points = self.mesh.cell_points(cell);
        let [a, b, c] = [1, 2, 3].map(|i| sub(points[i], points[0]));
        let volume = dot(a, cross(b, c));
        let normals = [cross(b, c), cross(c, a), cross(a, b)];
        let vertices = self.mesh.cell_vertices(cell);
        let others = vertices[1..].iter().zip(normals);
        others.fold([0.0; 3], |sum, (&v, normal)| {
            let change = values[v] - values[vertices[0]];
            add(sum, scale(normal, change / volume))
        })
    }

    /// Means of the gradients of a linear function in the cells around each vertex.
    fn recovered_gradient(&self, cells: &[usize], values: &[f64]) -> Vec<Vec<f64>> {
        let count = self.mesh.vertices().len();
        let mut sums = vec![vec![0.0; count]; self.dimension()];
        let mut weights = vec![0.0; count];
        for &cell in cells {
            let gradient = self.linear_gradient(cell, values);
            let volume = self.mesh.cell_measure(cell);
            for &v in self.mesh.cell_vertices(cell) {
                weights[v] += volume;
                for (sum, slope) in sums.iter_mut().zip(gradient) {
                    sum[v] += volume * slope;
                }
            }
        }
        for sum in &mut sums {
            for (sum, weight) in sum.iter_mut().zip(&weights) {
                *sum /= weight;
            }
        }
        sums
    }

    /// Transfers a solution to this problem from one with the same fields on any other mesh
    /// of the same shape. Fields of edge elements and those with one value per facet are zero
    /// in the result.
    ///
    /// # Panics
    /// If the domains or fields are not the same.
    pub fn transfer_from(&self, other: &Problem, state: &State) -> State {
        assert_eq!(self.mesh.domain_names(), other.mesh.domain_names());
        let locator = Locator::new(&other.mesh);
        // Neighboring points are often in the same cell.
        let mut last = 0;
        let states = std::slice::from_ref(state);
        let mut states = self.transfer_all(other, states, |cell, place| {
            let point = self.mesh.position(cell, place);
            let domain = self.mesh.cell_domain(cell);
            let found = locator.place(point, last, |c| other.mesh.cell_domain(c) == domain);
            let (cell, place) = found.expect("every domain has cells");
            last = cell;
            (cell, place)
        });
        states.swap_remove(0)
    }
}
