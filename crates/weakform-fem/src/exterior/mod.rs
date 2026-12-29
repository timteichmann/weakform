//! Empty space around a model, which needs no mesh.
//!
//! Outside, potentials follow from their values and fluxes on the surface alone, by integrals
//! over it. What leaves through the surface is a linear function of the potential there, which
//! takes the place of a condition for it.

mod bessel;
mod kernel;
mod outside;
mod pairs;
mod panel;
mod sheet;
mod waves;

use std::collections::HashMap;
use std::f64::consts::PI;
use std::sync::{Arc, OnceLock};

use weakform_kernels::map;
use weakform_linalg::{CsrMatrix, dot, symmetric_elimination, symmetric_schur_complement};
use weakform_mesh::{EDGE_VERTICES, Point, facet_vertices};
use weakform_symbolic::{Expr, sum};

use crate::assembly::Residual;
use crate::problem::PointFunction;
use crate::{Coordinates, Element, Error, Field, Problem, State};
use kernel::Kernel;
use pairs::{Ball, Block, Rules};
use panel::{Panel, Place};
use sheet::Sheet;

/// Largest size of the dense matrix, which needs 1.2 GB.
const MOST_UNKNOWNS: usize = 12_000;
/// Number of panels whose results are kept at a time.
const BATCH: usize = 64;

/// What happens to a potential in the plane far away. In space, it always vanishes there.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Horizon {
    /// It approaches a constant that is not known. All that leaves the surface comes back.
    Closed,
    /// It changes with the logarithm of the distance, and vanishes at some of them.
    Open,
}

/// A plane perpendicular to an axis that continues outside, with the same behind it.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Mirror {
    pub axis: usize,
    pub position: f64,
    /// Whether the potential vanishes in the plane, so that it has the opposite sign behind
    /// it. Otherwise nothing passes through the plane.
    pub is_opposite: bool,
}

/// Space outside of some facets, in which a potential has no sources.
pub struct Exterior {
    pub field: Field,
    /// Cells inside with the index of their facet.
    pub facets: Vec<(usize, usize)>,
    pub mirrors: Vec<Mirror>,
    pub horizon: Horizon,
    /// The flux for a gradient of one.
    pub coefficient: f64,
    /// The potential far away, in space.
    pub distant: f64,
    /// Whether the potential is a vector: the one perpendicular to the plane or around the
    /// axis, of which the curl is a flux density. In space, it is a field on edges.
    pub is_vector: bool,
    /// A field that gets the derivative of the potential along the normal, see
    /// [`Problem::add_outer_slope`].
    pub slope: Option<Field>,
    /// For waves of a single frequency in problems for [`Problem::solve_harmonic`].
    pub waves: Option<OuterWaves>,
}

/// Waves outside, which are the solution of `Δu + k² u = 0`, and leave the surface.
#[derive(Clone, Debug)]
pub struct OuterWaves {
    /// The wavenumber `k`, in radians per length.
    pub wavenumber: f64,
    /// A wave that arrives from outside, as a complex function of the position. What enters
    /// with it through the surface has to be a term of the problem.
    pub incoming: Option<Expr>,
}

pub(crate) struct PreparedExterior {
    field: Field,
    /// Nodes of the field in ascending order.
    nodes: Vec<usize>,
    surface: Surface,
    /// For a vector potential in space.
    sheet: Option<Sheet>,
    horizon: Horizon,
    /// For each pair of nodes, row by row, what leaves at one of them for a potential at the
    /// other one. It is symmetric. This takes a while, so that it waits until it is needed.
    factors: OnceLock<Option<Factors>>,
    /// The field for the derivative along the normal, with the facets.
    slope: Option<(Field, Vec<(usize, usize)>)>,
    coefficient: f64,
    distant: f64,
    wavenumber: Option<f64>,
    /// Real and imaginary part of the incoming wave at the nodes.
    incoming: Option<[Vec<f64>; 2]>,
    /// The same as functions of the position.
    wave: Option<[PointFunction; 2]>,
}

/// The real or the imaginary part of an exterior.
#[derive(Clone)]
pub(crate) struct ExteriorPart {
    whole: Arc<PreparedExterior>,
    part: usize,
}

impl std::ops::Deref for ExteriorPart {
    type Target = PreparedExterior;

    fn deref(&self) -> &PreparedExterior {
        &self.whole
    }
}

impl ExteriorPart {
    pub fn imaginary(&self) -> Self {
        ExteriorPart {
            whole: self.whole.clone(),
            part: 1,
        }
    }

    /// Whether these are waves of a single frequency.
    pub fn has_waves(&self) -> bool {
        self.wavenumber.is_some()
    }

    /// What leaves for the values of the unknowns in a state.
    fn leaving(&self, state: &State, dofs: &[usize]) -> Vec<f64> {
        let factors = self.factors().expect("it was computed for the matrix");
        let mut sum = vec![0.0; dofs.len()];
        let mut add = |part: usize, values: &[f64]| {
            // Without waves, there is no imaginary part.
            let rows = factors.leaving[part].chunks_exact(dofs.len());
            for (sum, row) in sum.iter_mut().zip(rows) {
                *sum += dot(row, values);
            }
        };
        let values = dofs.iter().map(|&dof| state.values[dof] - self.distant);
        add(self.part, &values.collect::<Vec<f64>>());
        if state.angular_frequency != 0.0 {
            // At a moment of an oscillation
            let later = |&dof: &usize| state.rates[dof] / state.angular_frequency;
            add(1, &dofs.iter().map(later).collect::<Vec<f64>>());
        }
        if let Some([real, imaginary]) = &self.incoming {
            // The product with the wave, of which one part counts
            let phase = state.phase() - self.part as f64 * PI / 2.0;
            let (sin, cos) = phase.sin_cos();
            let pairs = || real.iter().zip(imaginary);
            let now = pairs().map(|(a, b)| b * sin - a * cos);
            add(0, &now.collect::<Vec<f64>>());
            let later = pairs().map(|(a, b)| a * sin + b * cos);
            add(1, &later.collect::<Vec<f64>>());
        }
        sum
    }
}

impl PreparedExterior {
    pub fn field(&self) -> Field {
        self.field
    }

    pub fn slope_field(&self) -> Option<Field> {
        self.slope.as_ref().map(|(field, _)| *field)
    }

    /// The unknowns of a vector potential in space, and the potentials and loops of the current
    /// on the surface that follow from them.
    fn sheet_values(&self, problem: &Problem, values: &[f64]) -> [Vec<f64>; 2] {
        let data = problem.data(self.field);
        let nodes = self.nodes.iter();
        let known = nodes.map(|node| values[data.offset + node * data.stride]);
        let known: Vec<f64> = known.collect();
        let factors = self.factors().expect("it was computed for the matrix");
        let rows = factors.slopes[0].chunks_exact(known.len());
        let currents = rows.map(|row| dot(row, &known)).collect();
        [known, currents]
    }

    fn factors(&self) -> Option<&Factors> {
        let compute = || match self.wavenumber {
            _ if self.sheet.is_some() => self.surface.sheet_operator(self.sheet.as_ref()?),
            Some(wavenumber) => self.surface.wave_operator(wavenumber, self.slope.is_some()),
            None => self.surface.operator(self.horizon, self.slope.is_some()),
        };
        self.factors.get_or_init(compute).as_ref()
    }
}

/// Real and imaginary parts, of which the latter are empty without waves.
struct Factors {
    leaving: [Vec<f64>; 2],
    /// For each function of the flux, the derivative along the normal for a potential at each
    /// node, if that is needed.
    slopes: [Vec<f64>; 2],
    /// The constant far away in a plane for a potential at each node, if it is not zero.
    constant: Vec<f64>,
}

/// The surface with its images.
struct Surface {
    kernel: Kernel,
    panels: Vec<Panel>,
    /// Behind the mirrors, in the same order for each combination of them.
    images: Vec<Panel>,
    unknown_count: usize,
}

impl Surface {
    /// Adds the images. Corners in the plane of a mirror are their own image. Fails with a
    /// position if the surface has a gap there.
    fn new(kernel: Kernel, panels: Vec<Panel>, mirrors: &[Mirror]) -> Result<Self, Point> {
        let extent = extent(&panels);
        let corner_count = panels.iter().flat_map(|panel| &panel.corners).max();
        let mut corner_count = corner_count.map_or(0, |corner| corner + 1);
        let unknowns = panels.iter().flat_map(|panel| &panel.unknowns);
        let unknown_count = unknowns.max().map_or(0, |unknown| unknown + 1);
        let mut all = panels.clone();
        for mirror in mirrors {
            let reflected = all.iter().map(|panel| {
                let mut image = panel.clone();
                image.side = -panel.side;
                if mirror.is_opposite {
                    image.sign = -panel.sign;
                }
                for (i, node) in image.nodes.iter_mut().enumerate() {
                    let distance = node[mirror.axis] - mirror.position;
                    node[mirror.axis] = mirror.position - distance;
                    if let Some(corner) = image.corners.get_mut(i)
                        && distance.abs() > 1e-9 * extent
                    {
                        *corner += corner_count;
                    }
                }
                image
            });
            let reflected: Vec<Panel> = reflected.collect();
            all.extend(reflected);
            corner_count *= 2;
        }
        if let Some(gap) = gap(kernel, &all, extent) {
            return Err(gap);
        }
        let images = all.split_off(panels.len());
        Ok(Surface {
            kernel,
            panels,
            images,
            unknown_count,
        })
    }

    /// The flux that leaves for each unknown of the trace. All of them are integrals with the
    /// functions of the trace. Gives `None` if rounding errors are too large.
    fn operator(&self, horizon: Horizon, has_slopes: bool) -> Option<Factors> {
        let is_plane = matches!(self.kernel, Kernel::Plane(_));
        let is_opposite = self.images.iter().any(|image| image.sign < 0.0);
        // A constant outside needs no flux, but contradicts mirrors that change the sign.
        let is_closed = is_plane && horizon == Horizon::Closed && !is_opposite;
        let (mut matrix, size) = self.matrix(is_closed, 0.5);
        let first = size - self.unknown_count;
        let flux_count = first - usize::from(is_closed);
        let scale = scale(&mut matrix, size, flux_count, first);
        let [mut factors, mut slopes] = match has_slopes || is_closed {
            true => symmetric_elimination(matrix, size, first)?,
            false => [symmetric_schur_complement(matrix, size, first)?, Vec::new()],
        };
        let count = self.unknown_count;
        for (line, own) in slopes.chunks_exact_mut(count).zip(&scale) {
            for (value, other) in line.iter_mut().zip(&scale[first..]) {
                *value *= -own / other;
            }
        }
        let constant = match is_closed {
            true => slopes.split_off(flux_count * count),
            false => Vec::new(),
        };
        for row in 0..count {
            for column in row..count {
                let value = -factors[row * count + column];
                let value = value / (scale[first + row] * scale[first + column]);
                factors[row * count + column] = value;
                factors[column * count + row] = value;
            }
        }
        Some(Factors {
            leaving: [factors, Vec::new()],
            slopes: [slopes, Vec::new()],
            constant,
        })
    }

    /// The matrix for the functions of the flux, the constant in the plane if the surface is
    /// closed, and those of the trace. The products of the first and last ones at the same place
    /// count with a factor.
    fn matrix(&self, is_closed: bool, share: f64) -> (Vec<f64>, usize) {
        let fluxes = self.panels[0].flux_count();
        let flux_count = self.panels.len() * fluxes;
        let first = flux_count + usize::from(is_closed);
        let size = first + self.unknown_count;
        let mut matrix = vec![0.0; size * size];
        let rules = Rules::new(self.panels[0].is_line());
        let sources: Vec<&Panel> = self.panels.iter().chain(&self.images).collect();
        let places = map(sources.len(), |i| rules.places(sources[i]));
        let balls: Vec<Ball> = sources.iter().map(|panel| Ball::new(panel)).collect();
        let traces = self.panels[0].unknowns.len();
        for start in (0..self.panels.len()).step_by(BATCH) {
            let count = BATCH.min(self.panels.len() - start);
            let rows = map(count, |i| {
                let row = start + i;
                let mut own = vec![0.0; (fluxes + traces) * size];
                let (single, steep) = own.split_at_mut(fluxes * size);
                for (column, source) in sources.iter().enumerate() {
                    let mut block = Block::new(self.kernel, source);
                    rules.integrate(
                        [(&self.panels[row], &places[row]), (source, &places[column])],
                        [&balls[row], &balls[column]],
                        &mut block,
                    );
                    let place = column % self.panels.len() * fluxes;
                    for (k, line) in single.chunks_exact_mut(size).enumerate() {
                        for (j, value) in block.single[k][..fluxes].iter().enumerate() {
                            line[place + j] += value;
                        }
                        for (&unknown, value) in source.unknowns.iter().zip(&block.double[k]) {
                            line[first + unknown] -= value;
                        }
                    }
                    for (line, values) in steep.chunks_exact_mut(size).zip(&block.steep) {
                        for (&unknown, value) in source.unknowns.iter().zip(values) {
                            line[first + unknown] -= value;
                        }
                    }
                }
                if self.kernel == Kernel::Current {
                    self.add_hoop(&rules.own(&self.panels[row]), row, first, (steep, size));
                }
                self.add_mass(
                    &rules.own(&self.panels[row]),
                    row,
                    first,
                    (is_closed, share),
                    (single, size),
                );
                own
            });
            for (i, own) in rows.into_iter().enumerate() {
                let row = start + i;
                let (single, steep) = own.split_at(fluxes * size);
                matrix[row * fluxes * size..][..fluxes * size].copy_from_slice(single);
                let lines = steep.chunks_exact(size).zip(&self.panels[row].unknowns);
                for (line, unknown) in lines {
                    let target = &mut matrix[(first + unknown) * size..][..size];
                    for (sum, value) in target.iter_mut().zip(line) {
                        *sum += value;
                    }
                }
            }
        }
        self.balance(&mut matrix, size);
        (matrix, size)
    }

    /// Adds a share of the products of the functions of a panel, and the integral of the flux.
    fn add_mass(
        &self,
        points: &[Place],
        row: usize,
        first: usize,
        (is_closed, share): (bool, f64),
        (lines, size): (&mut [f64], usize),
    ) {
        let panel = &self.panels[row];
        for place in points {
            let weight = place.weight * self.kernel.own_weight(place);
            for (k, line) in lines.chunks_exact_mut(size).enumerate() {
                let factor = weight * place.fluxes[k];
                for (&unknown, value) in panel.unknowns.iter().zip(&place.traces) {
                    line[first + unknown] += share * factor * value;
                }
                if is_closed {
                    line[first - 1] -= factor;
                }
            }
        }
    }

    /// Around an axis, the curl contains more than the derivative along the normal: the
    /// potential divided by the radius.
    fn add_hoop(
        &self,
        points: &[Place],
        row: usize,
        first: usize,
        (lines, size): (&mut [f64], usize),
    ) {
        let panel = &self.panels[row];
        for place in points {
            let weight = 2.0 * PI * place.weight * place.normal[0];
            for (line, value) in lines.chunks_exact_mut(size).zip(&place.traces) {
                for (&unknown, other) in panel.unknowns.iter().zip(&place.traces) {
                    line[first + unknown] += weight * value * other;
                }
            }
        }
    }

    /// Makes the part of the matrix with integrals over pairs symmetric. Their errors do not
    /// matter where a panel is seen from both sides then.
    fn balance(&self, matrix: &mut [f64], size: usize) {
        let first = size - self.unknown_count;
        for (start, end) in [(0, first), (first, size)] {
            for row in start..end {
                for column in row + 1..end {
                    let (above, below) = (row * size + column, column * size + row);
                    // The equation for the constant is only given above the diagonal.
                    if matrix[below] != 0.0 {
                        matrix[above] = (matrix[above] + matrix[below]) / 2.0;
                    }
                }
            }
        }
    }
}

/// Makes the diagonal one, and that of the constant similar. Returns the factors.
fn scale(matrix: &mut [f64], size: usize, flux_count: usize, first: usize) -> Vec<f64> {
    let diagonal = |i: usize| match matrix[i * size + i].abs() {
        0.0 => 1.0,
        value => 1.0 / value.sqrt(),
    };
    let mut scale: Vec<f64> = (0..size).map(diagonal).collect();
    if first > flux_count {
        let column =
            (0..flux_count).map(|row| (matrix[row * size + flux_count] * scale[row]).powi(2));
        scale[flux_count] = 1.0 / column.sum::<f64>().sqrt();
    }
    for (row, line) in matrix.chunks_exact_mut(size).enumerate() {
        for (value, factor) in line.iter_mut().zip(&scale) {
            *value *= factor * scale[row];
        }
    }
    scale
}

/// The largest distance along an axis.
fn extent(panels: &[Panel]) -> f64 {
    let points = || panels.iter().flat_map(|panel| &panel.nodes);
    let along = |axis: usize| {
        let values = points().map(|point| point[axis]);
        let [low, high] = values.fold([f64::INFINITY, f64::NEG_INFINITY], |[low, high], x| {
            [low.min(x), high.max(x)]
        });
        high - low
    };
    (0..3).map(along).fold(0.0, f64::max)
}

/// A place where the surface ends.
fn gap(kernel: Kernel, panels: &[Panel], extent: f64) -> Option<Point> {
    let mut rims: HashMap<Vec<usize>, (usize, Point)> = HashMap::new();
    for panel in panels {
        let count = panel.corners.len();
        for i in 0..count {
            // An end of a line, or an edge of a triangle
            let other = (i + 1) % count;
            let mut rim = vec![panel.corners[i]];
            if !panel.is_line() {
                rim.push(panel.corners[other]);
                rim.sort_unstable();
            }
            rims.entry(rim).or_insert((0, panel.nodes[i])).0 += 1;
        }
    }
    let is_open = |(count, point): &&(usize, Point)| {
        let is_axis = kernel.is_around_axis() && point[0].abs() < 1e-9 * extent;
        count % 2 == 1 && !is_axis
    };
    let gaps = rims.values().filter(is_open).map(|(_, point)| *point);
    // The same one every time
    gaps.min_by(|a, b| a.partial_cmp(b).expect("positions are finite"))
}

/// The value of a field from [`Problem::add_outer_slope`].
pub fn outer_slope(field: Field) -> Expr {
    outer_slopes(field, 1).remove(0)
}

/// The values of a field from [`Problem::add_outer_slope`] with a number of them.
pub fn outer_slopes(field: Field, count: usize) -> Vec<Expr> {
    let parts = field.components() / count;
    let slopes = (0..count).map(|index| {
        let first = index * parts;
        let along = (1..parts).map(|i| field.value(first + i) * Expr::coordinate(i - 1));
        field.value(first) + sum(along)
    });
    slopes.collect()
}

impl Problem {
    /// Lets a field continue in empty space outside of some facets. Terms of the field inside
    /// have to contain its gradient times a coefficient.
    ///
    /// # Panics
    /// If the field is not a single continuous one in a plane or in space.
    pub fn add_exterior(&mut self, exterior: Exterior) -> Result<(), String> {
        let Exterior { field, .. } = exterior;
        let dimension = self.mesh.dimension();
        let data = self.data(field);
        let element = data.element;
        let has_edges = exterior.is_vector && dimension == 3;
        if has_edges {
            assert!(element.is_edge() && exterior.waves.is_none());
        } else {
            assert!(field.components() == 1 && element.is_nodal() && dimension > 1);
        }
        let nodes_of = |(cell, facet): (usize, usize)| -> Vec<usize> {
            let mut locals = element.facet_nodes(dimension, facet);
            if element == Element::QuadraticEdge {
                // The second functions of the edges are gradients, without a flux.
                locals.drain(3..6);
            }
            let locals = locals.into_iter();
            locals.map(|local| self.node(data, cell, local)).collect()
        };
        let facets = exterior.facets.iter();
        let mut nodes: Vec<usize> = facets.clone().flat_map(|&facet| nodes_of(facet)).collect();
        nodes.sort_unstable();
        nodes.dedup();
        let number = |node: usize| nodes.binary_search(&node).expect("it is listed");
        let on_facets = facets.clone().map(|&facet| -> Vec<usize> {
            let unknowns = nodes_of(facet).into_iter().map(number);
            unknowns.collect()
        });
        let on_facets: Vec<Vec<usize>> = on_facets.collect();
        let traces = if has_edges {
            self.potentials_on(&exterior.facets, element)
        } else {
            on_facets.clone()
        };
        let panels = facets.zip(traces).map(|(&facet, unknowns)| {
            let mut panel = self.panel(facet, unknowns);
            panel.has_forms = has_edges;
            panel
        });
        let panels: Vec<Panel> = panels.collect();
        if panels.is_empty() {
            return Err("No outer boundary".to_owned());
        }
        let flux_count = panels.len() * panels[0].flux_count();
        let size = match exterior.waves {
            // Complex numbers and an additional unknown
            Some(_) => (2 * nodes.len() + flux_count) * 7 / 5,
            // Two matrices
            None if has_edges => {
                let potentials = panels.iter().flat_map(|panel| &panel.unknowns);
                let potentials = potentials.max().map_or(0, |last| last + 1);
                let sizes = [flux_count, nodes.len()].map(|count| (count + potentials) as f64);
                sizes[0].hypot(sizes[1]) as usize
            }
            None => nodes.len() + flux_count,
        };
        if size > MOST_UNKNOWNS {
            let most = panels.len() * MOST_UNKNOWNS / size;
            let message = format!(
                "{} facets, maximum {most}; use a coarser mesh",
                panels.len()
            );
            return Err(message);
        }
        let kernel = match (dimension, self.coordinates()) {
            (3, _) => Kernel::Space,
            (_, Coordinates::Axisymmetric) if exterior.is_vector => Kernel::Current,
            (_, Coordinates::Axisymmetric) => Kernel::Ring,
            // The energy is positive if the potential vanishes only far away.
            (..) => Kernel::Plane(4.0 * extent(&panels) * (1 << exterior.mirrors.len()) as f64),
        };
        let surface = Surface::new(kernel, panels, &exterior.mirrors);
        let surface = surface
            .map_err(|[x, y, z]| format!("Surface not closed at ({x:.3e}, {y:.3e}, {z:.3e})"))?;
        let sheet = has_edges.then(|| Sheet::new(&surface.panels, &on_facets, &exterior.mirrors));
        let sheet = sheet.transpose()?;
        let wavenumber = exterior.waves.as_ref().map(|waves| waves.wavenumber);
        let wave = exterior.waves.and_then(|waves| waves.incoming);
        let wave = wave.map(|wave| PointFunction::parts(&wave)).transpose();
        let wave = wave.map_err(|error| error.to_string())?;
        let incoming = wave.as_ref().map(|parts| {
            parts.each_ref().map(|part| {
                let positions = nodes
                    .iter()
                    .map(|&n| self.node_position(self.data(field), n));
                positions.map(|x| part.evaluate(x, 0.0)).collect()
            })
        });
        let whole = Arc::new(PreparedExterior {
            field,
            nodes,
            surface,
            sheet,
            horizon: exterior.horizon,
            factors: OnceLock::new(),
            slope: exterior.slope.map(|slope| (slope, exterior.facets)),
            coefficient: exterior.coefficient,
            distant: exterior.distant,
            wavenumber,
            incoming,
            wave,
        });
        self.exteriors.push(ExteriorPart { whole, part: 0 });
        Ok(())
    }

    /// Numbers for the nodes of the potential that goes with a field on edges, for each facet.
    fn potentials_on(&self, facets: &[(usize, usize)], element: Element) -> Vec<Vec<usize>> {
        let nodal = match element {
            Element::QuadraticEdge => Element::Quadratic,
            _ => Element::Linear,
        };
        let on_facets = facets.iter().map(|&(cell, facet)| -> Vec<usize> {
            let locals = nodal.facet_nodes(3, facet).into_iter();
            locals
                .map(|local| nodal.node(&self.mesh, cell, local))
                .collect()
        });
        let mut on_facets: Vec<Vec<usize>> = on_facets.collect();
        let mut all = on_facets.concat();
        all.sort_unstable();
        all.dedup();
        for node in on_facets.iter_mut().flatten() {
            *node = all.binary_search(node).expect("it is listed");
        }
        on_facets
    }

    fn panel(&self, (cell, facet): (usize, usize), unknowns: Vec<usize>) -> Panel {
        let dimension = self.mesh.dimension();
        let vertices = self.mesh.cell_vertices(cell);
        let locals = facet_vertices(dimension, facet);
        let corners: Vec<usize> = locals.iter().map(|&local| vertices[local]).collect();
        let mut nodes: Vec<Point> = corners.iter().map(|&c| self.mesh.vertices()[c]).collect();
        if self.mesh.cell_bends(cell).is_some() {
            let edges = self.mesh.cell_edges(cell);
            for ends in &EDGE_VERTICES[..dimension * (dimension - 1) / 2] {
                let ends = ends.map(|end| locals[end]);
                let joins = |edge: &[usize; 2]| ends.iter().all(|end| edge.contains(end));
                let edge = EDGE_VERTICES.iter().position(joins);
                let edge = edges[edge.expect("two corners are joined by an edge")];
                nodes.push(self.mesh.edge_middle(edge));
            }
        }
        let mut panel = Panel {
            corners,
            nodes,
            unknowns,
            side: 1.0,
            sign: 1.0,
            has_forms: false,
        };
        let shares = [1.0 / dimension as f64; 3];
        let place = panel.place(shares, 1.0);
        let (normal, _) = self.mesh.facet_normal(cell, facet);
        panel.side = panel::dot(place.normal, normal).signum();
        panel
    }

    /// Computes how fields continue outside.
    pub(crate) fn prepare_exteriors(&self) -> Result<(), Error> {
        for exterior in &self.exteriors {
            if exterior.factors().is_none() {
                let message = "Exterior: surface mesh too distorted";
                return Err(Error::Exchange(message.to_owned()));
            }
        }
        Ok(())
    }

    /// Adds what leaves through the surface. The matrix has entries for all of its nodes.
    pub(crate) fn add_exteriors(
        &self,
        state: &State,
        residual: &mut Residual,
        mut matrix: Option<&mut CsrMatrix>,
    ) {
        for exterior in &self.exteriors {
            let data = self.data(exterior.field);
            let nodes = exterior.nodes.iter();
            let dofs: Vec<usize> = nodes.map(|node| data.offset + node * data.stride).collect();
            let leaving = exterior.leaving(state, &dofs);
            for (&dof, value) in dofs.iter().zip(leaving) {
                let part = exterior.coefficient * value;
                residual.values[dof] += part;
                residual.magnitudes[dof] += part.abs();
            }
            let factors = exterior.factors().expect("it was computed for the matrix");
            let rows = factors.leaving[exterior.part].chunks_exact(dofs.len());
            for (&dof, row) in dofs.iter().zip(rows) {
                let Some(matrix) = matrix.as_deref_mut() else {
                    continue;
                };
                let (columns, entries) = matrix.row_mut(dof);
                let mut entries = columns.iter().zip(entries);
                for (&column, factor) in dofs.iter().zip(row) {
                    let entry = entries.find(|(other, _)| **other as usize == column);
                    let (_, entry) = entry.expect("the pattern contains the surface");
                    *entry += exterior.coefficient * factor;
                }
            }
        }
    }

    /// Adds a field for the derivative of a potential along the normal, on the outside of
    /// facets, for [`Exterior::slope`]. Its value is that of [`outer_slope`]. For a vector
    /// potential in space, there are three of them: the flux density along the surface.
    pub fn add_outer_slope(
        &mut self,
        name: &str,
        facets: &[(usize, usize)],
        count: usize,
    ) -> Field {
        let components = count * (1 + self.mesh.dimension());
        let field = self.add_field(name, components, Element::Facet);
        self.limit_to_facets(field, facets);
        field
    }

    pub(crate) fn outer_slope_unknowns(&self) -> impl Iterator<Item = std::ops::Range<usize>> {
        let slopes = self.exteriors.iter().filter_map(|e| e.slope_field());
        slopes.map(|slope| self.dof_range(self.data(slope)))
    }

    /// Calculates the derivatives along the normal on the outside.
    pub(crate) fn update_outer_slopes(&self, values: &mut [f64]) {
        for exterior in &self.exteriors {
            let Some((slope, facets)) = &exterior.slope else {
                continue;
            };
            if let Some(sheet) = &exterior.sheet {
                let [_, currents] = exterior.sheet_values(self, values);
                let data = self.data(*slope);
                let panels = exterior.surface.panels.iter().enumerate();
                for ((index, panel), &(cell, facet)) in panels.zip(facets) {
                    let first = data.offset + self.node(data, cell, facet) * data.stride;
                    let fields = sheet.along(index, panel, &currents);
                    for axis in 0..3 {
                        let own: Vec<f64> = fields.iter().map(|field| field[axis]).collect();
                        let linear = panel.linear(&own);
                        values[first + axis * linear.len()..][..linear.len()]
                            .copy_from_slice(&linear);
                    }
                }
                continue;
            }
            let factors = exterior.factors().expect("it was computed for the matrix");
            let data = self.data(exterior.field);
            let nodes = exterior.nodes.iter();
            let known = nodes.map(|node| values[data.offset + node * data.stride]);
            let known: Vec<f64> = known.map(|value| value - exterior.distant).collect();
            let rows = factors.slopes[0].chunks_exact(known.len());
            let slopes: Vec<f64> = rows.map(|row| dot(row, &known)).collect();
            let panels = &exterior.surface.panels;
            let data = self.data(*slope);
            let parts = slopes.chunks_exact(panels[0].flux_count()).zip(panels);
            for ((slopes, panel), &(cell, facet)) in parts.zip(facets) {
                let first = data.offset + self.node(data, cell, facet) * data.stride;
                let linear = panel.linear(slopes);
                values[first..][..linear.len()].copy_from_slice(&linear);
            }
        }
    }

    /// The nodes that a node of a field is connected to through the outside.
    pub(crate) fn nodes_across(&self, field: usize, node: usize) -> &[usize] {
        let own = self.exteriors.iter().filter(|e| e.field.id().0 == field);
        let mut nodes = own.map(|exterior| &exterior.nodes[..]);
        let nodes = nodes.find(|nodes| nodes.binary_search(&node).is_ok());
        nodes.unwrap_or_default()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Region, SolveOptions};
    use weakform_mesh::{Mesh, box_mesh, rectangle_mesh};

    /// A disc or a ball with a radius of one, from a square or a cube, with bent edges.
    pub(super) fn round(mesh: &Mesh, middle: Point) -> Mesh {
        mesh.mapped(|point| {
            let way: Point = std::array::from_fn(|i| point[i] - middle[i]);
            let largest = way.iter().fold(0.0f64, |a, b| a.max(b.abs()));
            let size = panel::dot(way, way).sqrt();
            let factor = if size > 0.0 { largest / size } else { 1.0 };
            std::array::from_fn(|i| middle[i] + way[i] * factor)
        })
    }

    pub(super) fn outside(problem: &Problem) -> Vec<(usize, usize)> {
        let facets = problem.mesh().boundary_facets().iter();
        facets.map(|facet| (facet.cell, facet.facet)).collect()
    }

    pub(super) fn exterior(field: Field, facets: Vec<(usize, usize)>) -> Exterior {
        Exterior {
            field,
            facets,
            mirrors: Vec::new(),
            horizon: Horizon::Closed,
            coefficient: 1.0,
            distant: 0.0,
            is_vector: false,
            slope: None,
            waves: None,
        }
    }

    /// The energy outside for a potential on the whole boundary.
    fn energy(problem: &Problem, field: Field, value: impl Fn(Point) -> f64) -> f64 {
        let exterior = &problem.exteriors[0];
        let element = problem.data(field).element;
        let nodes = exterior.nodes.iter();
        let values = nodes.map(|&node| value(element.node_position(problem.mesh(), node)));
        let values: Vec<f64> = values.collect();
        let rows = exterior.factors().unwrap().leaving[0]
            .chunks_exact(values.len())
            .zip(&values);
        rows.map(|(row, value)| value * dot(row, &values)).sum()
    }

    #[test]
    fn harmonics_leave_a_circle() {
        // On a circle, the flux of cos(k φ) is k times its value.
        for (element, count, tolerance) in
            [(Element::Linear, 32, 1e-2), (Element::Quadratic, 8, 1e-3)]
        {
            let mesh = rectangle_mesh([-1.0; 2], [1.0; 2], [count; 2]);
            let mut problem = Problem::new(round(&mesh, [0.0; 3]));
            let field = problem.add_field("u", 1, element);
            let facets = outside(&problem);
            problem.add_exterior(exterior(field, facets)).unwrap();
            for order in 0..4 {
                let found = energy(&problem, field, |[x, y, _]| {
                    (f64::from(order) * y.atan2(x)).cos()
                });
                let expected = f64::from(order) * PI;
                assert!(
                    (found - expected).abs() < tolerance * expected.max(1e-3),
                    "{element:?} {order}: {found} {expected}"
                );
            }
        }
    }

    #[test]
    fn harmonics_leave_a_ball() {
        // On a ball, the flux of a harmonic of degree n is n + 1 times its value.
        for (element, count, tolerance) in
            [(Element::Linear, 8, 4e-2), (Element::Quadratic, 8, 3e-3)]
        {
            let mesh = box_mesh([2.0; 3], [count; 3]);
            let mut problem = Problem::new(round(&mesh, [1.0; 3]));
            let field = problem.add_field("u", 1, element);
            let facets = outside(&problem);
            problem.add_exterior(exterior(field, facets)).unwrap();
            let constant = energy(&problem, field, |_| 1.0);
            let first = energy(&problem, field, |[_, _, z]| z - 1.0);
            for (found, expected) in [(constant, 4.0 * PI), (first, 8.0 * PI / 3.0)] {
                assert!(
                    (found / expected - 1.0).abs() < tolerance,
                    "{element:?}: {found} {expected}"
                );
            }
        }
    }

    #[test]
    fn potentials_leave_a_ball_around_an_axis() {
        let mesh = rectangle_mesh([0.0, -1.0], [1.0, 1.0], [6, 12]);
        let mesh = round(&mesh, [0.0; 3]);
        let mut problem = Problem::axisymmetric(mesh);
        let field = problem.add_field("u", 1, Element::Quadratic);
        let facets = problem.mesh().boundary_facets().iter();
        let facets = facets.filter(|facet| {
            let (normal, _) = problem.mesh().facet_normal(facet.cell, facet.facet);
            normal[0] > -0.999
        });
        let facets = facets.map(|facet| (facet.cell, facet.facet)).collect();
        let facets: Vec<(usize, usize)> = facets;
        problem
            .add_exterior(exterior(field, facets.clone()))
            .unwrap();
        let constant = energy(&problem, field, |_| 1.0);
        let first = energy(&problem, field, |[_, z, _]| z);
        // The vector potential of a dipole, of which the field along the surface is its value
        problem.exteriors.clear();
        let exterior = Exterior {
            is_vector: true,
            ..exterior(field, facets)
        };
        problem.add_exterior(exterior).unwrap();
        let dipole = energy(&problem, field, |[r, _, _]| r);
        let third = 8.0 * PI / 3.0;
        for (found, expected) in [(constant, 4.0 * PI), (first, third), (dipole, third)] {
            assert!((found / expected - 1.0).abs() < 1e-3, "{found} {expected}");
        }
    }

    #[test]
    fn mirrors_replace_the_other_half() {
        // The upper half of a disc, below which the potential is the same or the opposite.
        let whole = rectangle_mesh([-1.0; 2], [1.0; 2], [8, 8]);
        let half = rectangle_mesh([-1.0, 0.0], [1.0, 1.0], [8, 4]);
        for is_opposite in [false, true] {
            let value = |[x, y, _]: Point| {
                if is_opposite {
                    y * (1.0 + x)
                } else {
                    x + y * y
                }
            };
            let mut energies = Vec::new();
            for (mesh, is_half) in [(&whole, false), (&half, true)] {
                let mut problem = Problem::new(round(mesh, [0.0; 3]));
                let field = problem.add_field("u", 1, Element::Quadratic);
                let mut exterior = exterior(field, outside(&problem));
                if is_half {
                    exterior.facets.retain(|&(cell, facet)| {
                        problem.mesh().facet_normal(cell, facet).0[1] > -0.999
                    });
                    exterior.mirrors.push(Mirror {
                        axis: 1,
                        position: 0.0,
                        is_opposite,
                    });
                }
                problem.add_exterior(exterior).unwrap();
                energies.push(energy(&problem, field, value));
            }
            assert!(
                (2.0 * energies[1] / energies[0] - 1.0).abs() < 1e-6,
                "{is_opposite}: {energies:?}"
            );
        }
    }

    #[test]
    fn a_dielectric_disc_bends_a_uniform_field() {
        // In a field E outside, that inside of a disc with a permittivity of e is
        // 2 E / (1 + e). The potential outside is what the disc adds, so that the field
        // enters as a source at the surface.
        let mesh = rectangle_mesh([-1.0; 2], [1.0; 2], [8; 2]);
        let mut problem = Problem::new(round(&mesh, [0.0; 3]));
        let field = problem.add_field("u", 1, Element::Quadratic);
        let permittivity = 4.0;
        for axis in 0..2 {
            let given = if axis == 0 { permittivity - 1.0 } else { 0.0 };
            let flux = permittivity * field.derivative(0, axis) - given;
            problem.add_term(Region::Volume, field.derivative_slot(0, axis), flux);
        }
        let facets = outside(&problem);
        problem.add_exterior(exterior(field, facets)).unwrap();
        problem.constrain_point(field, 0, [0.0; 3], Expr::constant(0.0));
        let mut state = problem.zero_state();
        problem.solve(&mut state, &SolveOptions::default()).unwrap();
        let place = [0.5, 0.0, 0.0];
        let found = problem.evaluate(&state, &field.value(0), place).unwrap();
        let expected = 0.5 * (1.0 - 2.0 / (1.0 + permittivity));
        assert!(
            (found.unwrap() / expected - 1.0).abs() < 1e-4,
            "{found:?} {expected}"
        );
    }

    #[test]
    fn slopes_are_known_outside() {
        // The square of the slope of x outside of a disc is the square of the cosine.
        let mesh = rectangle_mesh([-1.0; 2], [1.0; 2], [8; 2]);
        let mut problem = Problem::new(round(&mesh, [0.0; 3]));
        let field = problem.add_field("u", 1, Element::Quadratic);
        let facets = outside(&problem);
        let slope = problem.add_outer_slope("slope", &facets, 1);
        let exterior = Exterior {
            slope: Some(slope),
            ..exterior(field, facets)
        };
        problem.add_exterior(exterior).unwrap();
        for id in 0..4 {
            problem.constrain(field, 0, crate::BoundaryId(id), Expr::coordinate(0));
        }
        for axis in 0..2 {
            let flux = field.derivative(0, axis);
            problem.add_term(Region::Volume, field.derivative_slot(0, axis), flux);
        }
        let mut state = problem.zero_state();
        problem.solve(&mut state, &SolveOptions::default()).unwrap();
        let value = outer_slope(slope);
        for (value, expected) in [(value.pow(2.0), PI), (value * Expr::coordinate(0), -PI)] {
            let sides = (0..4).map(|id| Region::Boundary(crate::BoundaryId(id)));
            let parts = sides.map(|side| problem.integrate(&state, side, &value, 4).unwrap());
            let found: f64 = parts.sum();
            assert!((found / expected - 1.0).abs() < 1e-3, "{found} {expected}");
        }
    }

    #[test]
    fn open_surfaces_are_refused() {
        let mut problem = Problem::new(rectangle_mesh([0.0; 2], [1.0; 2], [2; 2]));
        let field = problem.add_field("u", 1, Element::Linear);
        let mut facets = outside(&problem);
        facets.pop();
        let message = problem.add_exterior(exterior(field, facets)).unwrap_err();
        assert!(message.starts_with("Surface not closed"), "{message}");
    }
}
