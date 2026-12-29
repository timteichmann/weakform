//! Sizes of cells that follow from the physics.
//!
//! The mesh comes before the equations, so this reads the few entries it needs by itself.
//! What cannot be evaluated yet, such as a material that depends on an unknown, is estimated
//! or left out.

use std::f64::consts::PI;

use weakform_geometry::vector::distance;
use weakform_mesh::{
    BoundaryId, BoundaryLayers, DomainId, DomainSizing, Mesh, MeshOptions, Reason, SizeNote, Sizing,
};

use crate::ModelError;
use crate::document::{Document, Entry, Section};
use crate::formula::{Names, constant, split_list};

#[derive(Clone, Copy, Debug, Default, PartialEq)]
enum Level {
    Coarse,
    #[default]
    Normal,
    Fine,
}

/// How fine a mesh is that is chosen automatically.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub(crate) struct Accuracy {
    level: Level,
    /// Whether the equations can only be solved with factors. In space, these need so much
    /// memory that meshes have to be coarser.
    needs_factors: bool,
}

/// What a mesh has to resolve.
pub(crate) struct Demands {
    accuracy: Accuracy,
    dimension: usize,
    /// The limits for each domain with the reasons for their ceilings.
    domains: Vec<(DomainSizing, &'static str)>,
    names: Vec<String>,
}

/// Growth of the height from one layer to the next.
const LAYER_GROWTH: f64 = 1.3;
/// More layers than this would hardly add accuracy.
const MOST_LAYERS: usize = 30;
const SPEED_OF_LIGHT: f64 = 299_792_458.0;

/// The accuracy of a mesh that is chosen automatically, or `None` if there are sizes.
pub(crate) fn read_accuracy(document: &Document) -> Result<Option<Accuracy>, ModelError> {
    let study = document.section("study");
    let accuracy = |level| Accuracy {
        level,
        needs_factors: document.section("waves").is_some()
            || study.is_some_and(|study| {
                ["modes", "buckling"]
                    .iter()
                    .any(|key| study.get(key).is_some())
            }),
    };
    let Some(section) = document.section("mesh") else {
        return Ok(Some(accuracy(Level::Normal)));
    };
    let has_size = ["size", "divisions"]
        .iter()
        .any(|key| section.get(key).is_some());
    let Some(entry) = section.get("accuracy") else {
        return Ok((!has_size).then_some(accuracy(Level::Normal)));
    };
    if has_size {
        return Err(entry.error("Not compatible with \"size\" and \"divisions\""));
    }
    match entry.value.as_str() {
        "coarse" => Ok(Some(accuracy(Level::Coarse))),
        "normal" => Ok(Some(accuracy(Level::Normal))),
        "fine" => Ok(Some(accuracy(Level::Fine))),
        _ => Err(entry.error("Valid values: \"coarse\", \"normal\", \"fine\"")),
    }
}

impl Accuracy {
    pub fn choose<T>(self, [coarse, normal, fine]: [T; 3]) -> T {
        match self.level {
            Level::Coarse => coarse,
            Level::Normal => normal,
            Level::Fine => fine,
        }
    }

    /// The general size of cells in a model with this diagonal.
    pub fn size(self, diagonal: f64, dimension: usize) -> f64 {
        diagonal
            / match dimension {
                1 => self.choose([100.0, 300.0, 1000.0]),
                2 => self.choose([25.0, 40.0, 80.0]),
                _ if self.needs_factors => self.choose([12.0, 18.0, 27.0]),
                _ => self.choose([20.0, 30.0, 45.0]),
            }
    }

    /// The most cells for a number of dimensions.
    pub fn cells(self, dimension: usize) -> usize {
        match dimension {
            3 if self.needs_factors => self.choose([5_000, 15_000, 75_000]),
            3 => self.choose([20_000, 60_000, 300_000]),
            _ => self.choose([10_000, 40_000, 200_000]),
        }
    }

    /// The most cells for the details of a shape.
    fn most_cells(self, dimension: usize) -> usize {
        // More than the memory can hold are worth less than fewer details.
        let factor = if self.needs_factors { 2 } else { 5 };
        factor * self.cells(dimension)
    }
}

/// Looks up entries without marking them as used, so that mistakes are still found.
fn find<'a>(document: &'a Document, section: &str, key: &str) -> Option<&'a Entry> {
    let section = document.sections.iter().find(|s| s.path == [section])?;
    peek(section, key)
}

fn peek<'a>(section: &'a Section, key: &str) -> Option<&'a Entry> {
    section.entries.iter().find(|entry| entry.key == key)
}

fn is_active(section: &Section, domain: &str) -> bool {
    let domains = peek(section, "domains");
    domains.is_none_or(|entry| split_list(&entry.value).contains(&domain))
}

impl Demands {
    pub fn new(
        document: &Document,
        given: &Names,
        domains: &[String],
        dimension: usize,
        accuracy: Accuracy,
    ) -> Self {
        let reader = Reader::new(document, given, dimension, accuracy);
        Demands {
            accuracy,
            dimension,
            domains: domains.iter().map(|name| reader.demand(name)).collect(),
            names: domains.to_vec(),
        }
    }

    /// Lets every domain fulfill the demands of others as well.
    pub fn add_all(&mut self, document: &Document, given: &Names, others: &[String]) {
        let others = Demands::new(document, given, others, self.dimension, self.accuracy);
        for (other, reason) in others.domains {
            for (domain, own) in &mut self.domains {
                domain.across = domain.across.max(other.across);
                if other.ceiling < domain.ceiling {
                    domain.ceiling = other.ceiling;
                    *own = reason;
                }
            }
        }
    }

    /// The largest size that all domains accept.
    pub fn ceiling(&self) -> f64 {
        let ceilings = self.domains.iter().map(|(domain, _)| domain.ceiling);
        ceilings.fold(f64::INFINITY, f64::min)
    }

    /// Enough cells across walls for all domains.
    pub fn across(&self) -> f64 {
        let counts = self.domains.iter().map(|(domain, _)| domain.across);
        counts.fold(1.0, f64::max)
    }

    pub fn sizing(&self, options: MeshOptions) -> Sizing {
        Sizing {
            options,
            along: self.accuracy.choose([7.0, 10.0, 15.0]),
            domains: self.domains.iter().map(|(domain, _)| *domain).collect(),
            sources: Vec::new(),
            cells: self.accuracy.cells(self.dimension),
            most: self.accuracy.most_cells(self.dimension),
        }
    }

    /// Explains sizes to the user, with one line for all domains with the same size and reason.
    pub fn describe(&self, notes: &[SizeNote]) -> Vec<String> {
        let mut lines: Vec<(String, Option<usize>, usize)> = Vec::new();
        for note in notes {
            let text = self.reason(note);
            match lines.iter_mut().find(|line| line.0 == text) {
                Some(line) => line.2 += 1,
                None => lines.push((text, note.domain, 0)),
            }
        }
        let line = |(text, domain, more): (String, Option<usize>, usize)| {
            let Some(domain) = domain else {
                return text;
            };
            let name = &self.names[domain];
            match more {
                0 => format!("{name}: {text}"),
                1 => format!("{name} and 1 other: {text}"),
                _ => format!("{name} and {more} others: {text}"),
            }
        };
        lines.into_iter().map(line).collect()
    }

    fn reason(&self, note: &SizeNote) -> String {
        let Some(domain) = note.domain else {
            return format!(
                "Sizes below {:.3e} m increased, number of cells limited",
                note.size
            );
        };
        let reason = match note.reason {
            Reason::Extent => "size of domain".to_owned(),
            Reason::Ceiling => self.domains[domain].1.to_owned(),
            Reason::Obstacle => "hole or obstacle".to_owned(),
            Reason::Thickness(thickness) => format!("wall or gap of {thickness:.3e} m"),
            Reason::Budget => "limited by number of cells".to_owned(),
        };
        format!("{:.3e} m, {reason}", note.size)
    }
}

/// Thin layers of cells that the physics needs, with the reasons.
pub(crate) fn find_layers(
    document: &Document,
    given: &Names,
    mesh: &Mesh,
    accuracy: Accuracy,
) -> Vec<(BoundaryLayers, String)> {
    let reader = Reader::new(document, given, mesh.dimension(), accuracy);
    let of_gas = reader.gas_layers(mesh);
    let mut found: Vec<_> = reader.viscous_layers(mesh).into_iter().collect();
    if found.is_empty() {
        found = reader.gap_layers(mesh);
    }
    found.extend(of_gas);
    found.extend(reader.skins(mesh));
    found
}

/// Layers with a height at the wall that reach a distance from it.
fn layers(
    boundaries: Vec<BoundaryId>,
    domains: Vec<DomainId>,
    first: f64,
    thickness: f64,
) -> BoundaryLayers {
    let count = (1.0 + thickness * (LAYER_GROWTH - 1.0) / first).ln() / LAYER_GROWTH.ln();
    let count = (count.ceil() as usize).clamp(1, MOST_LAYERS);
    BoundaryLayers {
        boundaries,
        domains,
        heights: (0..count)
            .map(|layer| first * LAYER_GROWTH.powi(layer as i32))
            .collect(),
    }
}

struct Reader<'a> {
    document: &'a Document,
    names: Names,
    accuracy: Accuracy,
    dimension: usize,
}

/// An entry with only a part of a list as its value.
fn copy_of(entry: &Entry, value: &str) -> Entry {
    Entry::new(entry.line, entry.key.clone(), value.to_owned())
}

/// The diagonal of some boundaries.
fn extent(mesh: &Mesh, boundaries: &[BoundaryId]) -> Option<f64> {
    let mut limits: Option<[[f64; 3]; 2]> = None;
    let facets = mesh.boundary_facets().iter();
    for facet in facets.filter(|facet| boundaries.contains(&facet.boundary)) {
        for &local in weakform_mesh::facet_vertices(mesh.dimension(), facet.facet) {
            let point = mesh.vertices()[mesh.cell_vertices(facet.cell)[local]];
            let [low, high] = limits.get_or_insert([point; 2]);
            *low = std::array::from_fn(|i| low[i].min(point[i]));
            *high = std::array::from_fn(|i| high[i].max(point[i]));
        }
    }
    limits.map(|[low, high]| distance(low, high))
}

impl<'a> Reader<'a> {
    fn new(document: &'a Document, given: &Names, dimension: usize, accuracy: Accuracy) -> Self {
        let mut names = given.clone();
        // Typical values of the unknowns that materials depend on most often.
        for (name, value) in [
            ("T", 293.15),
            ("B", 0.0),
            ("E", 0.0),
            ("melted", 0.0),
            ("i", 0.0),
        ] {
            names.insert(name.to_owned(), value.into());
        }
        Reader {
            document,
            names,
            accuracy,
            dimension,
        }
    }

    /// The domains of a flow and the boundaries where its velocity is given, which are the
    /// walls and, on request, the inlets.
    fn flow_walls(
        &self,
        flow: &Section,
        mesh: &Mesh,
        has_inlets: bool,
    ) -> (Vec<usize>, Vec<BoundaryId>) {
        let domains: Vec<usize> = (0..mesh.domain_names().len())
            .filter(|&domain| is_active(flow, &mesh.domain_names()[domain]))
            .filter(|&domain| {
                self.physics("solid", &mesh.domain_names()[domain])
                    .is_none()
            })
            .collect();
        let mut walls = Vec::new();
        for section in self.conditions(&flow.path[0]) {
            let is_given = peek(section, "wall").is_some()
                || has_inlets && peek(section, "velocity").is_some();
            if is_given {
                let names = match peek(section, "boundaries") {
                    Some(entry) => split_list(&entry.value),
                    None => vec![section.path[1].as_str()],
                };
                walls.extend(names.into_iter().filter_map(|name| mesh.boundary(name)));
            }
        }
        // Other domains next to the flow are walls as well.
        for facet in mesh.boundary_facets() {
            let mut sides = mesh.facet_sides(facet);
            let is_flow = |(cell, _)| domains.contains(&mesh.cell_domain(cell).0);
            if let (Some(first), Some(second)) = (sides.next(), sides.next())
                && is_flow(first) != is_flow(second)
                && !walls.contains(&facet.boundary)
            {
                walls.push(facet.boundary);
            }
        }
        (domains, walls)
    }

    fn conditions(&self, physics: &str) -> impl Iterator<Item = &Section> {
        let sections = self.document.sections.iter();
        sections.filter(move |section| section.path.len() == 2 && section.path[0] == physics)
    }

    /// Layers in narrow gaps where the velocity is linear in each cell.
    ///
    /// If all vertices of a cell are on walls, nothing flows through it. Quadratic
    /// velocities have no such limit, even with a single cell across the gap.
    fn gap_layers(&self, mesh: &Mesh) -> Vec<(BoundaryLayers, String)> {
        /// The part of a boundary that has to be in a gap. Cells are always few in the
        /// corners between walls, where little flows.
        const LEAST_PART: f64 = 0.25;
        /// The part of the wanted resolution that needs no layers.
        const ENOUGH: f64 = 0.9;
        let Some(flow) = self.section("flow") else {
            return Vec::new();
        };
        let is_linear = match peek(flow, "order") {
            Some(entry) => entry.value == "1",
            None => {
                peek(flow, "method").is_some_and(|entry| entry.value == "volumes")
                    || self.dimension == 3 && peek(flow, "turbulent").is_some()
            }
        };
        if !is_linear {
            return Vec::new();
        }
        // A wide gap then lets about 4, 2 or 1 % too little through, and a duct twice that.
        let wanted = self.accuracy.choose([5.0, 7.0, 10.0]);
        let (domains, walls) = self.flow_walls(flow, mesh, true);
        let mut areas = vec![0.0; mesh.boundary_names().len()];
        for facet in mesh.boundary_facets() {
            areas[facet.boundary.0] += mesh.facet_normal(facet.cell, facet.facet).1;
        }
        let find = |domain: usize| {
            let mut gaps = mesh.gaps(DomainId(domain), &walls);
            gaps.retain(|gap| gap.layers < ENOUGH * wanted);
            let mut parts = vec![0.0; areas.len()];
            for gap in &gaps {
                parts[gap.boundary.0] += gap.area;
            }
            gaps.retain(|gap| parts[gap.boundary.0] > LEAST_PART * areas[gap.boundary.0]);
            let mut boundaries: Vec<BoundaryId> = gaps
                .iter()
                .flat_map(|gap| [gap.boundary, gap.opposite])
                .collect();
            boundaries.sort_unstable_by_key(|boundary| boundary.0);
            boundaries.dedup();
            gaps.sort_by(|a, b| a.thickness.total_cmp(&b.thickness));
            let half = gaps.iter().map(|gap| gap.area).sum::<f64>() / 2.0;
            let mut sum = 0.0;
            let median = gaps.iter().find(|gap| {
                sum += gap.area;
                sum >= half
            })?;
            // The cells that are there already remain between the layers at both walls.
            let losses = gaps.iter().map(|gap| gap.area / gap.layers.powi(2));
            let present = (2.0 * half / losses.sum::<f64>()).sqrt();
            let count = ((wanted - present) / 2.0).ceil().max(1.0) as usize;
            let height = median.thickness / wanted;
            let name = &mesh.domain_names()[domain];
            let reason = format!(
                "{name}: {height:.3e} m at wall, gap of {:.3e} m",
                median.thickness
            );
            let layers = BoundaryLayers {
                boundaries,
                domains: vec![DomainId(domain)],
                heights: vec![height; count],
            };
            Some((layers, reason))
        };
        domains.into_iter().filter_map(find).collect()
    }

    /// Layers at the walls of a turbulent flow.
    fn viscous_layers(&self, mesh: &Mesh) -> Option<(BoundaryLayers, String)> {
        let flow = self.section("flow")?;
        peek(flow, "turbulent")?;
        let (domains, walls) = self.flow_walls(flow, mesh, false);
        let mut speed: f64 = 0.0;
        for section in self.conditions("flow") {
            if peek(section, "wall").is_none()
                && let Some(entry) = peek(section, "velocity")
            {
                speed = speed.max(self.magnitude(entry, &split_list(&entry.value), mesh));
            }
        }
        if speed == 0.0
            && let Some(entry) = peek(flow, "typical_size")
        {
            speed = self.number(entry)?;
        }
        let name = &mesh.domain_names()[*domains.first()?];
        let kinematic = self.property(name, "viscosity")? / self.property(name, "density")?;
        let y_plus = match self.dimension {
            2 => self.accuracy.choose([30.0, 1.0, 0.5]),
            // Cells are more expensive there, and the law of the wall is known.
            _ => self.accuracy.choose([60.0, 30.0, 1.0]),
        };
        self.layers_of_plate(mesh, (domains, walls), (speed, kinematic), y_plus)
    }

    /// Layers at the walls of a turbulent gas, which have to resolve everything there.
    fn gas_layers(&self, mesh: &Mesh) -> Option<(BoundaryLayers, String)> {
        let gas = self.section("gas")?;
        peek(gas, "turbulent")?;
        let (domains, walls) = self.flow_walls(gas, mesh, false);
        // The largest speed and the lowest kinematic viscosity follow from the given states.
        let states = self.conditions("gas").filter_map(|s| peek(s, "state"));
        let (mut speed, mut lowest) = (0.0_f64, f64::INFINITY);
        for entry in states.chain(peek(gas, "initial")) {
            let values = split_list(&entry.value);
            let [density, velocity @ .., pressure] = &values[..] else {
                continue;
            };
            speed = speed.max(self.magnitude(entry, velocity, mesh));
            let number = |value: &str| self.largest(&copy_of(entry, value), mesh);
            let (Some(density), Some(pressure)) = (number(density), number(pressure)) else {
                continue;
            };
            let constant = self.number(peek(gas, "gas_constant")?)?;
            let mut warm = Reader::new(self.document, &self.names, self.dimension, self.accuracy);
            let temperature = pressure / (density * constant);
            warm.names.insert("T".to_owned(), temperature.into());
            let name = &mesh.domain_names()[*domains.first()?];
            lowest = lowest.min(warm.property(name, "viscosity")? / density);
        }
        let y_plus = self.accuracy.choose([2.0, 1.0, 0.5]);
        self.layers_of_plate(mesh, (domains, walls), (speed, lowest), y_plus)
    }

    /// The magnitude of a velocity whose components may depend on the position, or zero where
    /// they are not known.
    fn magnitude(&self, entry: &Entry, components: &[&str], mesh: &Mesh) -> f64 {
        let values = components.iter().map(|value| {
            let value = copy_of(entry, value);
            self.largest(&value, mesh).unwrap_or(0.0)
        });
        values.map(|value| value * value).sum::<f64>().sqrt()
    }

    /// Layers as at a plate that is as long as the walls.
    fn layers_of_plate(
        &self,
        mesh: &Mesh,
        (domains, walls): (Vec<usize>, Vec<BoundaryId>),
        (speed, kinematic): (f64, f64),
        y_plus: f64,
    ) -> Option<(BoundaryLayers, String)> {
        let length = extent(mesh, &walls)?;
        let reynolds = speed * length / kinematic;
        if reynolds.is_nan() || reynolds < 1e4 {
            return None;
        }
        // Friction and thickness of the layer at a plate, by power laws. The friction only needs to
        // be roughly right.
        let friction = speed * (0.026 / reynolds.powf(1.0 / 7.0) / 2.0).sqrt();
        // The distance from the wall is that of the first inner vertices.
        let first = y_plus * kinematic / friction;
        let thickness = 0.37 * length / reynolds.powf(0.2);
        let reason = format!("Wall layers: {first:.3e} m at wall, y_plus = {y_plus}");
        let domains = domains.into_iter().map(DomainId).collect();
        Some((layers(walls, domains, first, thickness), reason))
    }

    /// Layers in conductors that an oscillating field does not penetrate.
    fn skins(&self, mesh: &Mesh) -> Vec<(BoundaryLayers, String)> {
        let own = |section| self.entry(section, "frequency");
        let Some(frequency) = own("magnetic").or_else(|| own("study")) else {
            return Vec::new();
        };
        let names = mesh.domain_names().iter().enumerate();
        let skins = names.filter_map(|(domain, name)| {
            self.physics("magnetic", name)?;
            let conductivity = self.property(name, "electrical_conductivity")?;
            let permeability =
                4e-7 * PI * self.property(name, "relative_permeability").unwrap_or(1.0);
            let depth = (PI * frequency * permeability * conductivity)
                .recip()
                .sqrt();
            let mut inner = Vec::new();
            for facet in mesh.boundary_facets() {
                let is_own = |(cell, _): (usize, usize)| mesh.cell_domain(cell).0 == domain;
                if mesh.facet_sides(facet).count() == 2
                    && mesh.facet_sides(facet).filter(|&side| is_own(side)).count() == 1
                    && !inner.contains(&facet.boundary)
                {
                    inner.push(facet.boundary);
                }
            }
            let cells = (0..mesh.cell_count()).filter(|&cell| mesh.cell_domain(cell).0 == domain);
            let (sum, count) = cells.fold((0.0, 0), |(sum, count), cell| {
                let [a, b, ..] = mesh.cell_points(cell);
                (sum + distance(a, b), count + 1)
            });
            let first = depth / self.accuracy.choose([1.0, 2.0, 4.0]);
            // The other cells are small enough already.
            if inner.is_empty() || !depth.is_normal() || sum / f64::from(count) < 1.5 * first {
                return None;
            }
            let reason = format!("{name}: {first:.3e} m at surface, skin depth {depth:.3e} m");
            Some((
                layers(inner, vec![DomainId(domain)], first, 3.0 * depth),
                reason,
            ))
        });
        skins.collect()
    }

    /// The largest absolute value of an entry that may depend on the position.
    fn largest(&self, entry: &Entry, mesh: &Mesh) -> Option<f64> {
        if let Some(value) = self.number(entry) {
            return Some(value.abs());
        }
        let step = (mesh.vertices().len() / 1000).max(1);
        let mut names = self.names.clone();
        names.insert("t".to_owned(), 1.0.into());
        let points = mesh.vertices().iter().step_by(step);
        let values = points.filter_map(|point| {
            for (axis, coordinate) in point.iter().enumerate() {
                names.insert(["x", "y", "z"][axis].to_owned(), (*coordinate).into());
            }
            constant(&entry.formula(&names).ok()?)
        });
        values.map(f64::abs).max_by(f64::total_cmp)
    }

    fn number(&self, entry: &Entry) -> Option<f64> {
        constant(&entry.formula(&self.names).ok()?)
    }

    fn entry(&self, section: &str, key: &str) -> Option<f64> {
        self.number(find(self.document, section, key)?)
    }

    fn section(&self, name: &str) -> Option<&Section> {
        let mut sections = self.document.sections.iter();
        sections.find(|section| section.path == [name])
    }

    /// The physics, if it is active in a domain.
    fn physics(&self, name: &str, domain: &str) -> Option<&Section> {
        let mut sections = self.document.sections.iter();
        sections.find(|section| section.path == [name] && is_active(section, domain))
    }

    fn property(&self, domain: &str, name: &str) -> Option<f64> {
        let mut materials = self.document.sections.iter().filter(|section| {
            section.path.len() == 2 && section.path[0] == "material" && is_active(section, domain)
        });
        let entry = peek(materials.next()?, name)?;
        // Directions make little difference for the size.
        let first = split_list(&entry.value).first()?.to_string();
        self.number(&Entry::new(entry.line, entry.key.clone(), first))
    }

    fn demand(&self, domain: &str) -> (DomainSizing, &'static str) {
        let has_flow = ["flow", "gas"].map(|name| self.physics(name, domain).is_some());
        // Velocities vary strongly between walls and around obstacles.
        let (across, around) = match (has_flow.contains(&true), self.dimension) {
            (false, 3) => ([1.0, 2.0, 3.0], [5.0, 7.0, 10.0]),
            (false, _) => ([2.0, 3.0, 5.0], [6.0, 10.0, 16.0]),
            (true, 3) => ([4.0, 6.0, 10.0], [7.0, 12.0, 20.0]),
            (true, _) => ([6.0, 12.0, 20.0], [15.0, 30.0, 60.0]),
        };
        let mut around = self.accuracy.choose(around);
        // Where such a flow detaches depends on details of the shape.
        if self.dimension == 2
            && (["flow", "gas"].iter())
                .filter_map(|name| self.physics(name, domain))
                .any(|flow| peek(flow, "turbulent").is_some())
        {
            around *= 2.0;
        }
        let mut sizing = DomainSizing {
            ceiling: f64::INFINITY,
            across: self.accuracy.choose(across),
            around,
        };
        let mut reason = "";
        if let Some(length) = self.shortest_wave(domain) {
            // Fewer cells do not represent a wave at all.
            sizing.ceiling = length / self.accuracy.choose([5.0, 5.0, 8.0]);
            reason = "wavelength";
        }
        (sizing, reason)
    }

    /// The shortest wavelength in a domain.
    fn shortest_wave(&self, domain: &str) -> Option<f64> {
        let frequency = self
            .entry("study", "frequency")
            .or_else(|| self.entry("study", "near_frequency"));
        let property = |name| self.property(domain, name);
        let waves = self.physics("waves", domain).and_then(|_| {
            let frequency = frequency.or_else(|| self.entry("waves", "frequency"))?;
            let index = property("relative_permittivity").unwrap_or(1.0)
                * property("relative_permeability").unwrap_or(1.0);
            // With the third order, cells of twice the size are as accurate.
            let is_cubic = self
                .physics("waves", domain)
                .and_then(|waves| peek(waves, "order"))
                .is_some_and(|order| order.value == "3");
            let factor = if is_cubic { 2.0 } else { 1.0 };
            Some(factor * SPEED_OF_LIGHT / (frequency * index.abs().sqrt()))
        });
        let sound = self
            .physics("sound", domain)
            .and_then(|_| Some(property("sound_speed")? / frequency?));
        let solid = self.physics("solid", domain).and_then(|_| {
            // Shear waves are the shortest ones.
            let ratio = property("poisson_ratio").unwrap_or(0.3);
            let modulus = property("youngs_modulus")? / (2.0 * (1.0 + ratio));
            Some((modulus / property("density")?).sqrt() / frequency?)
        });
        let lengths = [waves, sound, solid].into_iter().flatten();
        let lengths = lengths.filter(|length| *length > 0.0 && length.is_finite());
        lengths.min_by(f64::total_cmp)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn waves_limit_the_size() {
        let text = "[material.air]\ndomains = air\n\
            [material.glass]\ndomains = lens\nrelative_permittivity = 4\n\
            [waves]\n[study]\nfrequency = 299792458";
        let document = Document::parse(text).unwrap();
        let names = ["air", "lens"].map(str::to_owned);
        let demands = Demands::new(&document, &Names::new(), &names, 2, Accuracy::default());
        let ceilings = demands.domains.iter().map(|(domain, _)| domain.ceiling);
        assert_eq!(ceilings.collect::<Vec<_>>(), [0.2, 0.1]);
        assert_eq!(demands.ceiling(), 0.1);
        let cubic = text.replace("[waves]", "[waves]\norder = 3");
        let cubic = Document::parse(&cubic).unwrap();
        let demands = Demands::new(&cubic, &Names::new(), &names, 2, Accuracy::default());
        assert_eq!(demands.ceiling(), 0.2);
        // No accuracy has fewer cells for each wave than are asked for.
        let coarse = Accuracy {
            level: Level::Coarse,
            needs_factors: true,
        };
        let demands = Demands::new(&document, &Names::new(), &names, 2, coarse);
        assert!(demands.ceiling() <= 0.1);
    }
}
