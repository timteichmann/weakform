//! Import of polyhedral meshes in the format of OpenFOAM.
//!
//! A mesh is a directory with the files `points`, `faces`, `owner`, `neighbour` and
//! `boundary`. Patches become boundaries and the zones in `cellZones` domains. Cells are
//! divided into tetrahedra, if possible without additional points. Meshes of one layer
//! between patches of the type `empty` become planar.

use std::collections::HashMap;
use std::path::{Path, PathBuf};
use std::str::FromStr;

use weakform_geometry::vector::{add, cross};
use weakform_mesh::{Indivisible, Mesh, Point, Polyhedral, divide_polygons};

#[derive(Clone, Debug, PartialEq)]
pub enum FoamError {
    /// A file cannot be read.
    File(PathBuf, String),
    /// A file does not follow the format.
    Syntax(&'static str, String),
    /// The mesh cannot be used.
    Invalid(String),
}

impl std::fmt::Display for FoamError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            FoamError::File(path, message) => write!(f, "{}: {message}", path.display()),
            FoamError::Syntax(name, message) => write!(f, "Invalid file \"{name}\": {message}"),
            FoamError::Invalid(message) => write!(f, "{message}"),
        }
    }
}

impl std::error::Error for FoamError {}

fn invalid<T>(message: impl Into<String>) -> Result<T, FoamError> {
    Err(FoamError::Invalid(message.into()))
}

impl From<Indivisible> for FoamError {
    fn from(error: Indivisible) -> Self {
        let Indivisible { cell, place } = error;
        FoamError::Invalid(format!("Cell {cell} at {place:?}: not convex enough"))
    }
}

/// Words and brackets of a file without its header, read one after another.
struct Words<'a> {
    name: &'static str,
    text: &'a str,
}

impl<'a> Words<'a> {
    fn new(name: &'static str, text: &'a str) -> Result<Self, FoamError> {
        let mut words = Words { name, text };
        if words.peek() == Some("FoamFile") {
            words.next()?;
            words.expect("{")?;
            while words.peek() != Some("}") {
                if words.next()? == "format" && words.next()? != "ascii" {
                    return words.error("binary format not supported, ASCII format required");
                }
            }
            words.next()?;
        }
        Ok(words)
    }

    fn error<T>(&self, message: impl Into<String>) -> Result<T, FoamError> {
        Err(FoamError::Syntax(self.name, message.into()))
    }

    fn skip_blanks(&mut self) {
        loop {
            self.text = self.text.trim_start();
            let end = if self.text.starts_with("//") {
                self.text.find('\n')
            } else if self.text.starts_with("/*") {
                self.text.find("*/").map(|end| end + 2)
            } else {
                return;
            };
            self.text = &self.text[end.unwrap_or(self.text.len())..];
        }
    }

    fn peek(&mut self) -> Option<&'a str> {
        self.skip_blanks();
        let is_single = |c: char| "(){};".contains(c);
        let first = self.text.chars().next()?;
        let end = if first == '"' {
            self.text[1..].find('"').map(|end| end + 2)
        } else if is_single(first) {
            Some(1)
        } else {
            (self.text).find(|c: char| c.is_whitespace() || is_single(c))
        };
        Some(&self.text[..end.unwrap_or(self.text.len())])
    }

    fn next(&mut self) -> Result<&'a str, FoamError> {
        let Some(word) = self.peek() else {
            return self.error("unexpected end");
        };
        self.text = &self.text[word.len()..];
        Ok(word)
    }

    fn expect(&mut self, wanted: &str) -> Result<(), FoamError> {
        match self.next()? {
            word if word == wanted => Ok(()),
            word => self.error(format!("\"{wanted}\" expected instead of \"{word:.40}\"")),
        }
    }

    fn number<T: FromStr>(&mut self) -> Result<T, FoamError> {
        let word = self.next()?;
        let number = word.parse().ok();
        number.map_or_else(
            || self.error(format!("number expected instead of \"{word:.40}\"")),
            Ok,
        )
    }

    /// A list with or without its length in front, or a value that is the same everywhere.
    fn list<T: Clone>(
        &mut self,
        mut read: impl FnMut(&mut Self) -> Result<T, FoamError>,
    ) -> Result<Vec<T>, FoamError> {
        let count = match self.peek() {
            Some("(") => None,
            _ => Some(self.number::<usize>()?),
        };
        if self.peek() == Some("{") {
            self.next()?;
            let value = read(self)?;
            self.expect("}")?;
            return Ok(vec![value; count.unwrap_or(0)]);
        }
        self.expect("(")?;
        let mut values = Vec::new();
        while self.peek() != Some(")") {
            values.push(read(self)?);
        }
        self.next()?;
        if count.is_some_and(|count| count != values.len()) {
            return self.error("wrong length of a list");
        }
        Ok(values)
    }

    /// The entries of a dictionary, each with all of its words.
    fn entries(&mut self) -> Result<HashMap<&'a str, Vec<&'a str>>, FoamError> {
        self.expect("{")?;
        let mut entries = HashMap::new();
        loop {
            let key = self.next()?;
            if key == "}" {
                return Ok(entries);
            }
            let mut values = Vec::new();
            loop {
                match self.next()? {
                    ";" => break,
                    word => values.push(word),
                }
            }
            entries.insert(key, values);
        }
    }
}

#[derive(Clone)]
struct Patch {
    name: String,
    is_empty: bool,
    faces: std::ops::Range<usize>,
}

impl Patch {
    /// Whether it has faces where a single layer of cells ends.
    fn is_end(&self) -> bool {
        self.is_empty && !self.faces.is_empty()
    }
}

/// Names can be used in lists that are separated by commas.
fn plain_name(name: &str) -> String {
    name.trim_matches('"').replace([' ', ',', ';'], "_")
}

fn read_patches(text: &str) -> Result<Vec<Patch>, FoamError> {
    let mut words = Words::new("boundary", text)?;
    words.list(|words| {
        let name = plain_name(words.next()?);
        let entries = words.entries()?;
        let number = |key: &str| {
            let value = entries.get(key).and_then(|words| words.first());
            let value = value.and_then(|word| word.parse::<usize>().ok());
            value.ok_or_else(|| FoamError::Syntax("boundary", format!("{name}: {key} missing")))
        };
        let start = number("startFace")?;
        let faces = start..start + number("nFaces")?;
        let is_empty = entries
            .get("type")
            .is_some_and(|words| words[..] == ["empty"]);
        Ok(Patch {
            name,
            is_empty,
            faces,
        })
    })
}

/// The cells of each zone.
fn read_zones(text: &str) -> Result<Vec<(String, Vec<usize>)>, FoamError> {
    let mut words = Words::new("cellZones", text)?;
    words.list(|words| {
        let name = plain_name(words.next()?);
        words.expect("{")?;
        let mut cells = Vec::new();
        loop {
            match words.next()? {
                "}" => return Ok((name, cells)),
                "cellLabels" => {
                    if words.peek().is_some_and(|word| word.starts_with("List")) {
                        words.next()?;
                    }
                    cells = words.list(Words::number)?;
                    words.expect(";")?;
                }
                _ => while words.next()? != ";" {},
            }
        }
    })
}

/// The directory with the files of the mesh, where a case or one of the files may be given.
fn find_directory(path: &Path) -> PathBuf {
    let start = match path.is_file() {
        true => path.parent().unwrap_or(Path::new("")),
        false => path,
    };
    let places = ["", "polyMesh", "constant/polyMesh"].map(|place| start.join(place));
    let mut places = places.into_iter();
    let has_mesh = |place: &PathBuf| place.join("faces").exists();
    places.find(has_mesh).unwrap_or_else(|| start.to_owned())
}

/// Reads the mesh in a directory, whose lengths are in the given unit in meters.
///
/// The directory may also be that of a case, or the path that of a file of the mesh.
pub fn read_foam(path: &Path, unit: f64) -> Result<Mesh, FoamError> {
    let directory = find_directory(path);
    let read = |name: &str| -> Result<String, FoamError> {
        let path = directory.join(name);
        let data = std::fs::read(&path).map_err(|error| {
            let message = match directory.join(format!("{name}.gz")).exists() {
                true => "compressed; uncompressed files required".to_owned(),
                false => error.to_string(),
            };
            FoamError::File(path, message)
        })?;
        Ok(String::from_utf8_lossy(&data).into_owned())
    };
    let text = read("points")?;
    let points = Words::new("points", &text)?.list(|words| {
        words.expect("(")?;
        let point = [words.number()?, words.number()?, words.number()?];
        words.expect(")")?;
        Ok(point.map(|x: f64| x * unit))
    })?;
    let text = read("faces")?;
    let faces = Words::new("faces", &text)?.list(|words| words.list(Words::number::<usize>))?;
    let text = read("owner")?;
    let owners = Words::new("owner", &text)?.list(Words::number::<usize>)?;
    let text = read("neighbour")?;
    // Old files contain -1 for faces with a single cell.
    let neighbors = Words::new("neighbour", &text)?.list(Words::number::<i64>)?;
    let patches = read_patches(&read("boundary")?)?;
    let zones = match directory.join("cellZones").exists() {
        true => read_zones(&read("cellZones")?)?,
        false => Vec::new(),
    };

    if faces.iter().any(|face| face.len() < 3) {
        return invalid("Face with less than three corners");
    }
    if faces.iter().flatten().any(|&corner| corner >= points.len()) {
        return invalid("Point missing");
    }
    if owners.len() != faces.len() || neighbors.len() > faces.len() {
        return invalid("Different numbers of faces in \"faces\", \"owner\" and \"neighbour\"");
    }
    if points.iter().flatten().any(|x| !x.is_finite()) {
        return invalid("Point without a finite place");
    }
    let second = |face: usize| {
        neighbors
            .get(face)
            .and_then(|&cell| usize::try_from(cell).ok())
    };
    let sides: Vec<(usize, Option<usize>)> = owners
        .iter()
        .copied()
        .enumerate()
        .map(|(face, owner)| (owner, second(face)))
        .collect();
    let cells = sides
        .iter()
        .flat_map(|&(first, second)| [Some(first), second]);
    let cell_count = cells.flatten().max().map_or(0, |last| last + 1);
    if cell_count > 4 * faces.len() {
        return invalid("Cells without faces");
    }
    let mut patch_of = vec![None; faces.len()];
    for (index, patch) in patches.iter().enumerate() {
        let Some(own) = patch_of.get_mut(patch.faces.clone()) else {
            return invalid(format!("Patch \"{}\": faces missing", patch.name));
        };
        own.fill(Some(index));
    }
    let is_outer = |face: usize| sides[face].1.is_none();
    if (0..faces.len()).any(|face| is_outer(face) != patch_of[face].is_some()) {
        return invalid("Outer faces without a patch, or patches of inner ones");
    }

    let mut domain_of = vec![None; cell_count];
    for (index, (name, cells)) in zones.iter().enumerate() {
        for &cell in cells {
            let Some(domain) = domain_of.get_mut(cell) else {
                return invalid(format!("Zone \"{name}\": cell missing"));
            };
            domain.get_or_insert(index);
        }
    }
    let layout = Layout {
        points,
        faces,
        sides,
        patches,
        patch_of,
        cell_count,
    };
    let (mesh, origins) = match layout.patches.iter().any(Patch::is_end) {
        true => layout.planar()?,
        false => layout.solid()?,
    };
    if zones.is_empty() {
        return Ok(mesh);
    }
    let mut names: Vec<String> = zones.into_iter().map(|(name, _)| name).collect();
    let rest = names.len();
    if domain_of.contains(&None) {
        names.push("rest".to_owned());
    }
    let domains = origins.iter().map(|&cell| domain_of[cell].unwrap_or(rest));
    let domains: Vec<usize> = domains.collect();
    // Zones may be empty, or lie in others.
    let used: Vec<usize> = (0..names.len())
        .filter(|index| domains.contains(index))
        .collect();
    let names = used.iter().map(|&index| names[index].clone()).collect();
    let place = |domain: &usize| used.binary_search(domain).expect("it is used");
    let domains: Vec<usize> = domains.iter().map(place).collect();
    Ok(mesh.with_domains(names, &domains).with_interfaces())
}

/// The mesh of the files.
struct Layout {
    points: Vec<Point>,
    faces: Vec<Vec<usize>>,
    sides: Vec<(usize, Option<usize>)>,
    patches: Vec<Patch>,
    patch_of: Vec<Option<usize>>,
    cell_count: usize,
}

impl Layout {
    /// The mesh, and the cell in the files that each of its cells belongs to.
    fn solid(self) -> Result<(Mesh, Vec<usize>), FoamError> {
        let Layout {
            patches, patch_of, ..
        } = self;
        let divided = Polyhedral {
            points: self.points,
            faces: self.faces,
            sides: self.sides,
            cell_count: self.cell_count,
        };
        let divided = divided.divide()?;
        let (names, places) = boundaries(&patches);
        let mut facets: HashMap<[usize; 3], usize> = HashMap::new();
        for (triangles, patch) in divided.triangles.iter().zip(&patch_of) {
            for triangle in triangles {
                let mut corners = *triangle;
                corners.sort_unstable();
                if let Some(patch) = patch {
                    facets.insert(corners, places[*patch]);
                }
            }
        }
        check(&divided.cells)?;
        let (points, cells) = without_unused(divided.points, divided.cells, &mut facets);
        let find = |facet: &[usize]| facets.get(facet).copied();
        Ok((Mesh::new(points, cells, names, find), divided.origins))
    }

    /// The same for a layer of cells between empty patches.
    fn planar(self) -> Result<(Mesh, Vec<usize>), FoamError> {
        let is_empty =
            |face: &usize| self.patch_of[*face].is_some_and(|patch| self.patches[patch].is_empty);
        let normal = |face: usize| {
            let corners = &self.faces[face];
            let mut sum = [0.0; 3];
            for (i, &corner) in corners.iter().enumerate() {
                let [a, b] = [corner, corners[(i + 1) % corners.len()]].map(|v| self.points[v]);
                sum = add(sum, cross(a, b));
            }
            sum
        };
        let mut empty = (0..self.faces.len()).filter(is_empty);
        let first = normal(empty.next().expect("checked before"));
        let axis = (0..3)
            .max_by(|&a, &b| first[a].abs().total_cmp(&first[b].abs()))
            .expect("there are three");
        // Those on one side, whose corners have a counterclockwise order in the plane.
        let [across, up] = [[1, 2], [0, 2], [0, 1]][axis];
        let sign = if axis == 1 { -1.0 } else { 1.0 };
        let chosen: Vec<usize> = (0..self.faces.len())
            .filter(is_empty)
            .filter(|&face| sign * normal(face)[axis] > 0.0)
            .collect();
        let mut origins: Vec<usize> = chosen.iter().map(|&face| self.sides[face].0).collect();
        origins.sort_unstable();
        origins.dedup();
        let level = |face: &usize| self.faces[*face].iter().map(|&v| self.points[v][axis]);
        let levels = chosen.iter().flat_map(level);
        let (low, high) = levels.fold((f64::INFINITY, f64::NEG_INFINITY), |(low, high), x| {
            (low.min(x), high.max(x))
        });
        let extent = self
            .points
            .iter()
            .flatten()
            .fold(0.0_f64, |a, x| a.max(x.abs()));
        let is_flat = high - low <= 1e-6 * extent;
        if !is_flat || chosen.len() != self.cell_count || origins.len() != self.cell_count {
            return invalid(
                "Patches of type \"empty\": single layer of cells between coordinate planes required",
            );
        }
        let mut points: Vec<Point> = self
            .points
            .iter()
            .map(|point| [point[across], point[up], 0.0])
            .collect();
        let polygons: Vec<Vec<usize>> = chosen
            .iter()
            .map(|&face| self.faces[face].clone())
            .collect();
        let (cells, origins) = divide_polygons(&mut points, &polygons)?;
        let origins = origins
            .into_iter()
            .map(|polygon| self.sides[chosen[polygon]].0);

        let (names, places) = boundaries(&self.patches);
        let mut is_corner = vec![false; self.points.len()];
        polygons
            .iter()
            .flatten()
            .for_each(|&corner| is_corner[corner] = true);
        let mut facets: HashMap<[usize; 2], usize> = HashMap::new();
        for (corners, patch) in self.faces.iter().zip(&self.patch_of) {
            let Some(patch) = patch.filter(|&patch| !self.patches[patch].is_empty) else {
                continue;
            };
            for (i, &corner) in corners.iter().enumerate() {
                let next = corners[(i + 1) % corners.len()];
                if is_corner[corner] && is_corner[next] {
                    facets.insert([corner.min(next), corner.max(next)], places[patch]);
                }
            }
        }
        check(&cells)?;
        let (points, cells) = without_unused(points, cells, &mut facets);
        let find = |facet: &[usize]| facets.get(facet).copied();
        Ok((Mesh::new(points, cells, names, find), origins.collect()))
    }
}

/// The names of all patches with faces that remain, and the place of each among them.
fn boundaries(patches: &[Patch]) -> (Vec<String>, Vec<usize>) {
    let mut names = Vec::new();
    let mut places = Vec::new();
    for patch in patches {
        places.push(names.len());
        if !patch.is_empty && !patch.faces.is_empty() {
            names.push(patch.name.clone());
        }
    }
    (names, places)
}

/// Checks whether at most two cells share each side.
fn check<const N: usize>(cells: &[[usize; N]]) -> Result<(), FoamError> {
    if cells.is_empty() {
        return invalid("Mesh without cells");
    }
    let mut counts: HashMap<Vec<usize>, usize> = HashMap::new();
    for cell in cells {
        for left_out in 0..N {
            let corners = (0..N).filter(|&i| i != left_out).map(|i| cell[i]);
            let mut corners: Vec<usize> = corners.collect();
            corners.sort_unstable();
            *counts.entry(corners).or_default() += 1;
        }
    }
    match counts.values().all(|&count| count <= 2) {
        true => Ok(()),
        false => invalid("Side shared by more than two cells"),
    }
}

/// Leaves out points without a cell, also in the numbers of facets.
fn without_unused<const N: usize, const M: usize>(
    points: Vec<Point>,
    mut cells: Vec<[usize; N]>,
    facets: &mut HashMap<[usize; M], usize>,
) -> (Vec<Point>, Vec<[usize; N]>) {
    let mut numbers = vec![usize::MAX; points.len()];
    cells.iter().flatten().for_each(|&v| numbers[v] = 0);
    let mut kept = Vec::new();
    for (number, point) in numbers.iter_mut().zip(points) {
        if *number == 0 {
            *number = kept.len();
            kept.push(point);
        }
    }
    cells.iter_mut().flatten().for_each(|v| *v = numbers[*v]);
    // The order of the points stays the same, and so does that of sorted corners.
    let old = std::mem::take(facets);
    facets.extend(
        old.into_iter()
            .map(|(corners, place)| (corners.map(|v| numbers[v]), place)),
    );
    (kept, cells)
}
