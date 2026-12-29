//! Steady streams of particles or light through the fields of a solution.
//!
//! What they carry and lose on their way acts on the fields again, so that both are computed in
//! turn. In studies in time, a stream is steady at each moment.

use std::sync::{Arc, Mutex, PoisonError};

use weakform_fem::tracks::{End, Event, Motion, Track};
use weakform_fem::{Element, Error, Field, Mixing, Problem, Region, State};
use weakform_mesh::{BoundaryId, DomainId, Point, facet_vertices};
use weakform_physics::add_source;
use weakform_symbolic::{Expr, Symbol};

use crate::formula::constant;
use crate::physics::Active;
use crate::release::{Release, corner_points, size_of};
use crate::setup::Setup;
use crate::{ModelError, failed};

/// Particles of one kind, or the light of some sources.
pub(crate) struct Stream {
    pub name: String,
    pub motion: Motion,
    pub releases: Vec<Release>,
    /// The refractive index if this is light.
    pub index: Option<Expr>,
    /// The energy that a point carries.
    pub energy: Expr,
    /// By how much a point counts when it arrives.
    pub amount: Expr,
    /// A function of time that multiplies the stream.
    pub factor: Expr,
    /// What points leave behind per volume, one for each deposit.
    pub densities: Vec<Density>,
    pub heating: Option<Heating>,
    /// The solution for a state, which several results need.
    pub known: Mutex<Option<(State, Arc<Vec<Track>>)>>,
}

/// A component of a field for something per volume in some domains.
pub(crate) struct Density {
    pub field: Field,
    pub component: usize,
    pub domains: Vec<DomainId>,
}

/// The energy that arrives per area on some boundaries.
pub(crate) struct Heating {
    field: Field,
    regions: Vec<Region>,
    boundaries: Vec<BoundaryId>,
}

/// Lets a stream heat the surfaces of bodies whose temperature is computed.
///
/// `is_absorbed` tells whether it ends at a boundary of its domains, given whether there is
/// something behind.
pub(crate) fn add_heating(
    setup: &mut Setup<'_>,
    (name, domains, factor): (&str, &[DomainId], &Expr),
    heat: &Active<'_>,
    is_absorbed: impl Fn(BoundaryId, bool) -> bool,
) -> Option<Heating> {
    let mesh = setup.problem.mesh();
    let mut regions: Vec<Region> = Vec::new();
    let mut boundaries = Vec::new();
    for facet in mesh.boundary_facets() {
        let sides: Vec<DomainId> = mesh
            .facet_sides(facet)
            .map(|(cell, _)| mesh.cell_domain(cell))
            .collect();
        let is_reached = sides.iter().any(|side| domains.contains(side));
        let has_body = sides.iter().any(|side| !domains.contains(side));
        let is_reached = is_reached && is_absorbed(facet.boundary, has_body);
        let warm = sides.iter().find(|side| {
            // The body behind the surface comes first.
            heat.domains.contains(side) && (sides.len() == 1 || !domains.contains(side))
        });
        let warm = warm.or(sides.iter().find(|side| heat.domains.contains(side)));
        if let Some(&warm) = warm.filter(|_| is_reached) {
            let region = Region::Side(facet.boundary, warm);
            if !regions.contains(&region) {
                regions.push(region);
                boundaries.push(facet.boundary);
            }
        }
    }
    if regions.is_empty() {
        return None;
    }
    let name = format!("{name}_heating");
    let field = setup.problem.add_field(&name, 1, Element::Linear);
    for &region in &regions {
        add_source(
            &mut setup.problem,
            region,
            heat.field,
            &(factor * field.value(0)),
        );
    }
    Some(Heating {
        field,
        regions,
        boundaries,
    })
}

/// Whether a formula depends on the time or a solution.
fn is_changing(value: &Expr) -> bool {
    let found = std::cell::Cell::new(false);
    value.substitute(&|symbol| {
        if matches!(
            symbol,
            Symbol::Field(_) | Symbol::Neighbor(_) | Symbol::Time
        ) {
            found.set(true);
        }
        None
    });
    found.get()
}

impl Stream {
    /// Whether nothing changes the tracks.
    fn is_lasting(&self) -> bool {
        let motion = &self.motion;
        let laws = [
            &motion.velocity,
            &motion.rates,
            &motion.limits,
            &motion.deposits,
        ];
        let mut formulas: Vec<Expr> = laws.into_iter().flatten().cloned().collect();
        for (_, _, event) in &motion.events {
            match event {
                Event::Ends => {}
                Event::Returns(unknowns) => formulas.extend(unknowns.iter().cloned()),
                Event::Divides { ahead, back, .. } => {
                    formulas.extend(ahead.iter().chain(back).cloned());
                }
            }
        }
        formulas.extend(self.releases.iter().flat_map(Release::formulas));
        !formulas.iter().any(is_changing)
    }

    /// The ways of all particles through the fields of a state.
    pub fn tracks(&self, problem: &Problem, state: &State) -> Result<Arc<Vec<Track>>, ModelError> {
        let lock = || self.known.lock().unwrap_or_else(PoisonError::into_inner);
        if let Some((_, tracks)) = lock().as_ref().filter(|(known, _)| known.is_same(state)) {
            return Ok(Arc::clone(tracks));
        }
        let (tracks, _) = self.follow(problem, state)?;
        let tracks = Arc::new(tracks);
        *lock() = Some((state.clone(), Arc::clone(&tracks)));
        Ok(tracks)
    }

    fn follow(
        &self,
        problem: &Problem,
        state: &State,
    ) -> Result<(Vec<Track>, Vec<Vec<f64>>), ModelError> {
        let mut starts = Vec::new();
        for release in &self.releases {
            starts.extend(release.starts(problem, state, self.index.as_ref())?);
        }
        let found = problem
            .follow(state, &self.motion, &starts)
            .map_err(failed)?;
        let lasting = found
            .0
            .iter()
            .filter(|track| track.end == End::Time)
            .count();
        if lasting > 0 && self.motion.longest.is_infinite() {
            return Err(ModelError::general(format!(
                "\"{}\": {lasting} of {} do not reach a boundary; \"longest_time\" required",
                self.name,
                starts.len()
            )));
        }
        Ok(found)
    }

    fn fields(&self) -> impl Iterator<Item = Field> {
        let mut fields: Vec<Field> = self.densities.iter().map(|density| density.field).collect();
        fields.extend(self.heating.as_ref().map(|heating| heating.field));
        fields.dedup();
        fields.into_iter()
    }

    /// Writes what the particles leave behind into the fields that belong to them.
    fn update(&self, problem: &Problem, state: &mut State) -> Result<(), ModelError> {
        let (tracks, deposits) = self.follow(problem, state)?;
        let mut set = |field: (Field, usize), regions: &[Region], amounts: &[f64]| {
            problem
                .set_density(state, field, regions, amounts)
                .map_err(failed)
        };
        for (density, amounts) in self.densities.iter().zip(&deposits) {
            let regions = density.domains.iter().map(|&domain| Region::Domain(domain));
            let regions: Vec<Region> = regions.collect();
            set((density.field, density.component), &regions, amounts)?;
        }
        if let Some(heating) = &self.heating {
            let amounts = self.arriving_energy(problem, &tracks, &heating.boundaries);
            set((heating.field, 0), &heating.regions, &amounts)?;
        }
        Ok(())
    }

    /// The energy that arrives per time around each vertex.
    fn arriving_energy(
        &self,
        problem: &Problem,
        tracks: &[Track],
        boundaries: &[BoundaryId],
    ) -> Vec<f64> {
        let mesh = problem.mesh();
        let mut amounts = vec![0.0; mesh.vertices().len()];
        let energy = |unknowns: &[f64]| {
            let value = self.energy.substitute(&|symbol| match symbol {
                Symbol::Own(index) => Some(unknowns[index].into()),
                _ => None,
            });
            constant(&value).expect("the velocity is all it depends on")
        };
        let mut add = |facet: usize, place: Point, amount: f64| {
            let facet = mesh.boundary_facets().get(facet);
            let Some(facet) = facet.filter(|facet| boundaries.contains(&facet.boundary)) else {
                return;
            };
            let corners = facet_vertices(mesh.dimension(), facet.facet);
            let vertices = mesh.cell_vertices(facet.cell);
            let points = corner_points(mesh, facet.cell, corners);
            for (&corner, share) in corners.iter().zip(shares_at(&points, place)) {
                amounts[vertices[corner]] += share * amount;
            }
        };
        for track in tracks {
            let last = track.moments.last().expect("a track has a start");
            if let End::Boundary(_, facet) = track.end {
                let amount = track.weight * energy(&last.unknowns);
                add(facet, last.position, amount);
            }
            for hit in &track.returns {
                let lost = energy(&hit.unknowns[0]) - energy(&hit.unknowns[1]);
                add(hit.facet, hit.position, track.weight * lost);
            }
        }
        amounts
    }

    /// The tracks that matter in pictures.
    pub fn visible_tracks(
        &self,
        problem: &Problem,
        state: &State,
    ) -> Result<Vec<Track>, ModelError> {
        /// The part of the power of a ray below which reflections are not shown.
        const FAINT: f64 = 0.1;
        let is_visible = |track: &&Track| {
            let first = &track.moments[0].unknowns;
            let amount = self.amount.substitute(&|symbol| match symbol {
                Symbol::Own(index) => Some(first[index].into()),
                _ => None,
            });
            track.weight != 0.0 && constant(&amount).is_some_and(|amount| amount >= FAINT)
        };
        let tracks = self.tracks(problem, state)?;
        Ok(tracks.iter().filter(is_visible).cloned().collect())
    }

    /// The sum of a formula over all particles that arrive at some boundaries per time.
    pub fn arriving(
        &self,
        problem: &Problem,
        state: &State,
        boundaries: &[BoundaryId],
        formula: &Expr,
    ) -> Result<f64, ModelError> {
        let mut total = 0.0;
        for track in self.tracks(problem, state)?.iter() {
            let End::Boundary(Some(boundary), _) = track.end else {
                continue;
            };
            if !boundaries.contains(&boundary) {
                continue;
            }
            let last = track.moments.last().expect("a track has a start");
            let value = &self.amount * formula;
            let value = value.substitute(&|symbol| match symbol {
                Symbol::Own(index) => Some(last.unknowns[index].into()),
                Symbol::Time => Some(last.time.into()),
                Symbol::Coordinate(axis) => Some(last.position[axis].into()),
                _ => None,
            });
            let value = constant(&value).ok_or_else(|| {
                ModelError::general("arriving: only formulas of the particles and the position")
            })?;
            total += track.weight * value;
        }
        let factor = self.factor.substitute(&|symbol| match symbol {
            Symbol::Time => Some(state.time.into()),
            _ => None,
        });
        Ok(total * constant(&factor).expect("a function of time only"))
    }
}

/// The shares of the corners of a facet in a point on it.
fn shares_at(corners: &[Point], place: Point) -> Vec<f64> {
    let total = size_of(corners);
    if corners.len() == 1 {
        return vec![1.0];
    }
    let share = |index: usize| {
        let mut points = corners.to_vec();
        points[index] = place;
        size_of(&points) / total
    };
    let parts: Vec<f64> = (0..corners.len()).map(share).collect();
    let sum: f64 = parts.iter().sum();
    parts.into_iter().map(|part| part / sum).collect()
}

/// The search for a common state of streams and fields.
#[derive(Default)]
struct Search {
    mixing: Mixing,
    /// The size of each field.
    scales: Vec<f64>,
    round: usize,
}

impl Search {
    /// Changes what the streams leave behind according to a solution for the fields. Returns
    /// whether it has already the given accuracy, and then changes nothing.
    fn advance(
        &mut self,
        problem: &Problem,
        all: &[Arc<Stream>],
        state: &mut State,
        accuracy: f64,
    ) -> Result<bool, ModelError> {
        let fields: Vec<Field> = all.iter().flat_map(|stream| stream.fields()).collect();
        let values = |state: &State| -> Vec<Vec<f64>> {
            let values = fields.iter().map(|&field| problem.values_of(state, field));
            values.collect()
        };
        let norm = |values: &[f64]| values.iter().map(|x| x * x).sum::<f64>().sqrt();
        let before = values(state);
        let mut next = state.clone();
        begin_streams(problem, all, &mut next)?;
        let after = values(&next);
        // Densities of electrons and forces on fluids have very different sizes.
        if self.round < 2 {
            let sizes = after
                .iter()
                .map(|values| norm(values).max(f64::MIN_POSITIVE));
            self.scales = sizes.collect();
            self.mixing = Mixing::default();
        }
        self.round += 1;
        let mut step = Vec::new();
        let mut largest: f64 = 0.0;
        for ((before, after), scale) in before.iter().zip(&after).zip(&self.scales) {
            let own = after.iter().zip(before).map(|(a, b)| (a - b) / scale);
            let own: Vec<f64> = own.collect();
            let size = norm(after).max(f64::MIN_POSITIVE) / scale;
            largest = largest.max(norm(&own) / size);
            step.extend(own);
        }
        if largest <= accuracy {
            return Ok(true);
        }
        self.mixing.improve(&mut step);
        let mut step = step.into_iter();
        for ((&field, before), scale) in fields.iter().zip(&before).zip(&self.scales) {
            let changed = before
                .iter()
                .map(|value| value + scale * step.next().expect("one for each value"));
            let changed: Vec<f64> = changed.collect();
            problem.set_values_of(state, field, &changed);
        }
        Ok(false)
    }
}

const MOST_ROUNDS: usize = 100;

/// Repeats the solution for the fields until the streams no longer change what they leave
/// behind.
pub(crate) fn solve_with_streams(
    problem: &Problem,
    all: &[Arc<Stream>],
    state: &mut State,
    mut solve: impl FnMut(&mut State, bool) -> Result<(), ModelError>,
) -> Result<(), ModelError> {
    /// Relative change of the densities.
    const ACCURACY: f64 = 1e-6;
    let mut search = Search::default();
    for round in 0..MOST_ROUNDS {
        solve(state, round == 0)?;
        if search.advance(problem, all, state, ACCURACY)? {
            return Ok(());
        }
    }
    let message = "Streams and fields find no common state; lower the current or refine the mesh";
    Err(ModelError::general(message))
}

/// Computes the streams for an initial state.
pub(crate) fn begin_streams(
    problem: &Problem,
    all: &[Arc<Stream>],
    state: &mut State,
) -> Result<(), ModelError> {
    all.iter()
        .try_for_each(|stream| stream.update(problem, state))
}

/// Lets streams follow the fields in time.
pub(crate) fn follow_in_time(problem: &mut Problem, all: &[Arc<Stream>]) {
    /// Steps in time have larger errors than this.
    const ACCURACY: f64 = 1e-4;
    let changing = all.iter().filter(|stream| !stream.is_lasting());
    let changing: Vec<Arc<Stream>> = changing.cloned().collect();
    if changing.is_empty() {
        return;
    }
    let search = Mutex::new(Search::default());
    problem.set_followers(Arc::new(move |problem, state, round| {
        let mut search = search.lock().unwrap_or_else(PoisonError::into_inner);
        if round == 0 {
            *search = Search::default();
        }
        if round == MOST_ROUNDS {
            return Err(Error::NotConverged {
                iterations: round,
                field: changing[0].name.clone(),
                residual: ACCURACY,
            });
        }
        let is_known = search.advance(problem, &changing, state, ACCURACY);
        is_known.map_err(|error| Error::Exchange(error.message))
    }));
}
