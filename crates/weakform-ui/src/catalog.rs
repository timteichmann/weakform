//! Sections and settings that the interface offers, with titles, units and inputs.
//!
//! All text of the interface is terse: labels, technical terms and units, no sentences.

use std::sync::OnceLock;

const TEXT: &str = include_str!("catalog.txt");

/// The group of names that all other settings can use.
pub const DEFINITIONS: &str = "definitions";
pub const GEOMETRY: &str = "geometry";
pub const MESH: &str = "mesh";
pub const MATERIALS: &str = "materials";
pub const PHYSICS: &str = "physics";
/// The group of what moves or repeats parts of the device.
pub const MOTION: &str = "motion";
/// The group of what physics exchange with each other.
pub const COUPLINGS: &str = "couplings";
/// The group of the settings that tell how a model is solved.
pub const STUDY: &str = "study";
/// The group of what is made of a solution.
pub const RESULTS: &str = "results";

/// The models for which something is offered.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Space {
    Any,
    Dimension(usize),
    /// One or two dimensions without an axis.
    Plane,
    Axisymmetric,
    /// More than one dimension.
    Surface,
    /// What is or can become a body in space.
    Body,
}

impl Space {
    fn read(name: &str) -> Self {
        match name {
            "" => Space::Any,
            "plane" => Space::Plane,
            "axisymmetric" => Space::Axisymmetric,
            "surface" => Space::Surface,
            "body" => Space::Body,
            _ => Space::Dimension(name.parse().expect("a number of dimensions")),
        }
    }

    pub fn suits(self, dimension: usize, is_axisymmetric: bool) -> bool {
        match self {
            Space::Any => true,
            Space::Dimension(needed) => needed == dimension,
            Space::Plane => dimension < 3 && !is_axisymmetric,
            Space::Axisymmetric => is_axisymmetric,
            Space::Surface => dimension > 1,
            Space::Body => dimension == 3 || is_axisymmetric,
        }
    }
}

/// How a value is entered.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Input {
    Expression,
    /// One expression per axis.
    Vector,
    /// Expressions with names.
    Components(Vec<&'static str>),
    OneOf(Vec<&'static str>),
    /// Without a value.
    Switch,
    Domains,
    Boundaries,
    Shape,
    Shapes,
    /// Names of derived values.
    Outcomes,
    /// Names of layers of the drawing.
    Layers,
    /// With possible endings of its name.
    File(Vec<&'static str>),
    Material,
    /// Domains of the sketch.
    SketchDomains,
    /// Boundaries that a model of surfaces keeps.
    Surfaces,
    /// Sections with physics.
    Physics,
    Quantity,
    /// Expressions with commas in between.
    Formulas,
    /// The same, which are plain quantities most of the time.
    Quantities,
    /// What the mesh is refined for.
    Goal,
    Text,
}

#[derive(Clone, Debug)]
pub struct Setting {
    pub key: &'static str,
    pub space: Space,
    pub label: &'static str,
    pub input: Input,
    /// None, one, or one for each component.
    pub units: Vec<&'static str>,
    /// What applies without the setting.
    pub default: &'static str,
    /// What a new section starts with.
    pub initial: Option<&'static str>,
    /// Whether the value can only depend on parameters, position and time.
    pub is_given: bool,
    pub note: &'static str,
}

impl Setting {
    pub fn unit(&self, component: usize) -> &'static str {
        let unit = self.units.get(component).or(self.units.first());
        unit.copied().filter(|unit| *unit != "-").unwrap_or("")
    }
}

/// What a condition belongs to.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Place {
    Boundary,
    Domain,
}

/// How the settings of a section are arranged.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Form {
    /// All settings.
    All,
    /// Settings are added one by one.
    List,
    /// Rows with names that the user chooses.
    Table(Table),
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Table {
    Parameters,
    Functions,
    Blocks,
    Sketch,
    Points,
    Groups,
    Sizes,
    Sweep,
    Ranges,
    Limits,
    Targets,
    Results,
    Fields,
}

/// One of several forms of a section, such as a rectangle for the geometry.
#[derive(Clone, Debug)]
pub struct Kind {
    pub title: &'static str,
    /// The entry that selects it.
    pub key: Option<&'static str>,
    pub settings: Vec<&'static str>,
}

#[derive(Clone, Debug)]
pub struct Topic {
    /// Names, of which `*` stands for any one.
    pub path: Vec<&'static str>,
    pub place: Option<Place>,
    pub title: &'static str,
    pub group: &'static str,
    pub space: Space,
    pub form: Form,
    pub kinds: Vec<Kind>,
    pub settings: Vec<Setting>,
}

impl Topic {
    pub fn setting(&self, key: &str) -> Option<&Setting> {
        self.settings.iter().find(|setting| setting.key == key)
    }

    /// The kind that a section with some keys has.
    pub fn kind_of(&self, keys: &[&str]) -> Option<&Kind> {
        let has_key = |kind: &&Kind| kind.key.is_some_and(|key| keys.contains(&key));
        let without = || self.kinds.iter().find(|kind| kind.key.is_none());
        self.kinds.iter().find(has_key).or_else(without)
    }

    /// Whether the user names sections of this topic.
    pub fn has_name(&self) -> bool {
        self.place.is_some() || self.path.last() == Some(&"*")
    }

    fn matches(&self, path: &[String], place: Option<Place>) -> bool {
        let extra = usize::from(self.place.is_some());
        let mut names = self.path.iter().zip(path);
        (self.place.is_none() || self.place == place)
            && self.path.len() + extra == path.len()
            && names.all(|(known, name)| *known == "*" || known == name)
    }
}

fn read_form(name: &str) -> Form {
    Form::Table(match name {
        "form" => return Form::All,
        "list" => return Form::List,
        "parameters" => Table::Parameters,
        "functions" => Table::Functions,
        "blocks" => Table::Blocks,
        "sketch" => Table::Sketch,
        "points" => Table::Points,
        "groups" => Table::Groups,
        "sizes" => Table::Sizes,
        "sweep" => Table::Sweep,
        "ranges" => Table::Ranges,
        "limits" => Table::Limits,
        "targets" => Table::Targets,
        "results" => Table::Results,
        "fields" => Table::Fields,
        _ => unreachable!("form {name}"),
    })
}

fn read_input(text: &'static str) -> (Input, Vec<&'static str>) {
    let (word, rest) = text.split_once(' ').unwrap_or((text, ""));
    let words = |text: &'static str| text.split_whitespace().collect::<Vec<_>>();
    let units = |text: &'static str| -> Vec<&'static str> {
        let units = text.split(',').map(str::trim);
        units.filter(|unit| !unit.is_empty()).collect()
    };
    let input = match word {
        "n" => Input::Expression,
        "v" => Input::Vector,
        "c" | "c:" => {
            let (unit, names) = text[1..].split_once(':').expect("names of components");
            return (Input::Components(words(names)), units(unit));
        }
        "one:" => return (Input::OneOf(words(rest)), Vec::new()),
        "sw" => Input::Switch,
        "domains" => Input::Domains,
        "boundaries" => Input::Boundaries,
        "shape" => Input::Shape,
        "shapes" => Input::Shapes,
        "outcomes" => Input::Outcomes,
        "layers" => Input::Layers,
        "file" => return (Input::File(words(rest)), Vec::new()),
        "material" => Input::Material,
        "sketch_domains" => Input::SketchDomains,
        "surfaces" => Input::Surfaces,
        "physics" => Input::Physics,
        "q" => Input::Quantity,
        "qs" => Input::Quantities,
        "f" => Input::Formulas,
        "goal" => Input::Goal,
        "text" => Input::Text,
        _ => unreachable!("input {text}"),
    };
    (input, units(rest))
}

fn read_topics() -> Vec<Topic> {
    let mut topics: Vec<Topic> = Vec::new();
    for line in TEXT.lines() {
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let mut cells = line.split('|').map(str::trim);
        let first = cells.next().unwrap_or("");
        let mut next = || cells.next().unwrap_or("");
        if let Some(head) = first.strip_prefix('[') {
            let (path, title) = head.split_once(']').expect("the end of a section");
            let (path, place) = match path.split_once('@') {
                Some((path, "b")) => (path, Some(Place::Boundary)),
                Some((path, _)) => (path, Some(Place::Domain)),
                None => (path, None),
            };
            let path: Vec<&str> = path.split('.').collect();
            let parent = topics.iter().find(|topic| topic.path == path);
            let (title, group, form, space) = match parent {
                Some(parent) => (parent.title, parent.group, Form::List, parent.space),
                None => (title.trim(), next(), read_form(next()), Space::read(next())),
            };
            topics.push(Topic {
                path,
                place,
                title,
                group,
                space,
                form,
                kinds: Vec::new(),
                settings: Vec::new(),
            });
            continue;
        }
        let topic = topics.last_mut().expect("a section before settings");
        if let Some(title) = first.strip_prefix('>') {
            let key = Some(next()).filter(|key| !key.is_empty());
            topic.kinds.push(Kind {
                title: title.trim(),
                key,
                settings: next().split_whitespace().collect(),
            });
            continue;
        }
        let (key, space) = first.split_once(" @").unwrap_or((first, ""));
        let label = next();
        let input = next();
        let is_given = input.starts_with("given ");
        let (input, units) = read_input(input.trim_start_matches("given "));
        let default = next();
        let initial = default.strip_prefix('!');
        topic.settings.push(Setting {
            key,
            space: Space::read(space),
            label,
            input,
            units,
            default: if initial.is_some() { "" } else { default },
            initial,
            is_given,
            note: next(),
        });
    }
    // A few conditions fit on a form.
    for topic in &mut topics {
        if topic.place.is_some() && topic.settings.len() <= 2 {
            topic.form = Form::All;
        }
    }
    topics
}

pub fn topics() -> &'static [Topic] {
    static TOPICS: OnceLock<Vec<Topic>> = OnceLock::new();
    TOPICS.get_or_init(read_topics)
}

/// What is known about a section. `place` matters for conditions.
pub fn topic(path: &[String], place: Option<Place>) -> Option<&'static Topic> {
    topics().iter().find(|topic| topic.matches(path, place))
}

/// The order of a section among others.
pub fn rank(path: &[String]) -> usize {
    let is_same = |place| topics().iter().position(|topic| topic.matches(path, place));
    let known = is_same(None).or_else(|| is_same(Some(Place::Boundary)));
    known.unwrap_or(usize::MAX)
}

/// Whether sections below this one are conditions for boundaries or domains.
pub fn places(path: &[String]) -> Vec<Place> {
    let mut path = path.to_vec();
    path.push(String::new());
    [Place::Boundary, Place::Domain]
        .into_iter()
        .filter(|place| topic(&path, Some(*place)).is_some_and(|topic| topic.place.is_some()))
        .collect()
}

pub fn is_physics(path: &[String]) -> bool {
    topic(path, None).is_some_and(|topic| topic.group == "physics" && topic.place.is_none())
}

/// The entry of `[geometry]` that reads a file, if there is one.
pub fn geometry_key(path: &std::path::Path) -> Option<&'static str> {
    let name = path.file_name()?.to_string_lossy().to_lowercase();
    let geometry = topic(&["geometry".to_owned()], None)?;
    let is_suitable = |setting: &&Setting| match &setting.input {
        Input::File(endings) => endings.iter().any(|ending| name.ends_with(ending)),
        _ => false,
    };
    geometry.settings.iter().find(is_suitable).map(|s| s.key)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::outline;

    #[test]
    fn all_entries_of_the_examples_are_known() {
        let folder = concat!(env!("CARGO_MANIFEST_DIR"), "/../../examples");
        let parts = std::fs::read_dir(format!("{folder}/parts")).unwrap();
        for file in std::fs::read_dir(folder).unwrap().chain(parts) {
            let path = file.unwrap().path();
            if path.extension().is_none_or(|ending| ending != "model") {
                continue;
            }
            let text = std::fs::read_to_string(&path).unwrap();
            let lines: Vec<String> = text.lines().map(str::to_owned).collect();
            for part in outline::read(&lines) {
                let topics = [None, Some(Place::Boundary), Some(Place::Domain)]
                    .map(|place| topic(&part.path, place));
                let place = format!("{} in {}", part.name(), path.display());
                assert!(topics.iter().any(Option::is_some), "{place}");
                let mut topics = topics.iter().flatten();
                if topics.any(|topic| matches!(topic.form, Form::Table(_))) {
                    continue;
                }
                for item in &part.items {
                    let is_selection = matches!(item.key.as_str(), "boundaries" | "domains");
                    let is_known = |place| {
                        let topic = topic(&part.path, place);
                        topic.is_some_and(|topic| topic.setting(&item.key).is_some())
                    };
                    let places = [None, Some(Place::Boundary), Some(Place::Domain)];
                    let is_condition = part.path.len() > 1;
                    assert!(
                        places.into_iter().any(is_known) || is_selection && is_condition,
                        "{} of {place}",
                        item.key
                    );
                }
            }
        }
    }

    #[test]
    fn all_settings_are_documented() {
        let docs = include_str!("../../../docs/model-files.md");
        let words: std::collections::HashSet<&str> = docs
            .split(|c: char| !c.is_alphanumeric() && c != '_')
            .collect();
        for topic in topics() {
            for setting in &topic.settings {
                assert!(
                    words.contains(
                        setting
                            .key
                            .replace("mirror_y", "mirror_x")
                            .replace("mirror_z", "mirror_x")
                            .as_str()
                    ),
                    "{:?} {}",
                    topic.path,
                    setting.key
                );
            }
            for kind in &topic.kinds {
                for key in kind.settings.iter().chain(&kind.key) {
                    assert!(topic.setting(key).is_some(), "{key}");
                }
            }
        }
    }

    #[test]
    fn documented_entries_are_offered() {
        // Every entry in the tables of the documentation
        let docs = include_str!("../../../docs/model-files.md");
        let mut is_table = false;
        for line in docs.lines() {
            match line.split('|').nth(1).map(str::trim) {
                Some("Entry" | "Property") => is_table = true,
                None => is_table = false,
                Some(cell) if is_table => {
                    for entry in cell.split('`').skip(1).step_by(2) {
                        // Operations of results are no keys.
                        if entry.contains(':') {
                            continue;
                        }
                        let key = entry.split('=').next().unwrap_or("").trim();
                        let mut topics = topics().iter();
                        assert!(topics.any(|topic| topic.setting(key).is_some()), "{key}");
                    }
                }
                _ => {}
            }
        }
    }
}
