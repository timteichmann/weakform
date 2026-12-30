//! The library of everything that a model can refer to by a name.

use weakform_model::parameter_values;

use crate::app::Model;
use crate::catalog::{Input, Place, Setting, Topic};
use crate::change::split_list;
use crate::completion::Refers;
use crate::list::Row;
use crate::outline::Part;
use crate::popup::library;
use crate::quantities::describe;
use crate::references::Target;
use crate::worker::number;

/// The unknowns of each coil, with its name behind.
const COIL_QUANTITIES: [(&str, &str); 3] = [
    ("current", "Coil current [A]"),
    ("voltage", "Coil voltage [V]"),
    ("flux", "Flux linkage [Wb]"),
];

/// What a field can refer to.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Wanted<'a> {
    /// A formula of parameters.
    Constant,
    /// A formula of parameters, position and time.
    Given,
    /// A formula of everything that is known inside, or at a boundary as well.
    Formula(Option<Place>),
    /// The body of a function with its arguments.
    Body(&'a str),
    /// A formula that is a quantity most of the time.
    Quantity(Option<Place>),
    /// Several of them.
    Quantities,
    /// A formula of derived values.
    Objective,
    /// A formula of the derived values above this one.
    ResultsAbove(&'a str),
    /// What the mesh is refined for.
    Goal,
    Parameter,
    Outcome,
    Outcomes,
    Places(Place),
    /// Boundaries and domains.
    AnyPlaces,
    Surfaces,
    Curve,
    /// The outline of a domain.
    Outline,
    Points,
    SketchDomains,
    Layers,
    Physics,
    Shape(&'a str),
    Shapes(&'a str),
    Material,
    Axis,
    Port,
    /// One of some words with their titles.
    Words(&'a [(&'a str, &'a str)]),
}

/// Functions that every formula can use.
const FUNCTIONS: [(&str, &str); 12] = [
    ("sin(x)", "Sine"),
    ("cos(x)", "Cosine"),
    ("tan(x)", "Tangent"),
    ("tanh(x)", "Hyperbolic tangent"),
    ("exp(x)", "Exponential"),
    ("log(x)", "Natural logarithm"),
    ("sqrt(x)", "Square root"),
    ("abs(x)", "Absolute value"),
    ("min(a, b)", "Minimum of two values"),
    ("max(a, b)", "Maximum of two values"),
    ("step(a, w)", "Smooth step of width w"),
    ("derivative(f, x)", "Derivative of f by x"),
];

fn function(title: &str, remark: &str) -> Row {
    let name = title.split('(').next().unwrap_or(title).trim();
    Row::titled(&format!("{name}("), title, remark)
}

impl Wanted<'_> {
    /// What the value of a setting can refer to.
    pub fn by<'a>(topic: &Topic, setting: &Setting, section: &'a str) -> Option<Wanted<'a>> {
        let shape = section.strip_prefix("shape.").unwrap_or("");
        Some(match setting.input {
            Input::Expression | Input::Vector | Input::Components(_) | Input::Formulas => {
                match topic.group {
                    _ if setting.is_given => Wanted::Given,
                    "materials" | "physics" => Wanted::Formula(topic.place),
                    _ if matches!(setting.key, "minimize" | "maximize") => Wanted::Objective,
                    _ => Wanted::Constant,
                }
            }
            Input::Quantity => Wanted::Quantity(None),
            Input::Quantities => Wanted::Quantities,
            Input::Goal => Wanted::Goal,
            Input::Domains => Wanted::Places(Place::Domain),
            Input::Boundaries => Wanted::Places(Place::Boundary),
            Input::SketchDomains => Wanted::SketchDomains,
            Input::Surfaces => Wanted::Surfaces,
            Input::Physics => Wanted::Physics,
            Input::Shape => Wanted::Shape(shape),
            Input::Shapes => Wanted::Shapes(shape),
            Input::Outcomes => Wanted::Outcomes,
            Input::Layers => Wanted::Layers,
            Input::Material => Wanted::Material,
            Input::OneOf(_) | Input::Switch | Input::File(_) | Input::Text => return None,
        })
    }

    pub fn refers(self) -> Refers {
        match self {
            Wanted::Constant
            | Wanted::Given
            | Wanted::Formula(_)
            | Wanted::Body(_)
            | Wanted::Objective
            | Wanted::ResultsAbove(_)
            | Wanted::Outline => Refers::Formula,
            Wanted::Quantity(_) | Wanted::Quantities | Wanted::Goal => Refers::Quantity,
            Wanted::Parameter
            | Wanted::Outcome
            | Wanted::Curve
            | Wanted::Shape(_)
            | Wanted::Material
            | Wanted::Axis
            | Wanted::Port
            | Wanted::Words(_) => Refers::Name,
            Wanted::Outcomes
            | Wanted::Places(_)
            | Wanted::AnyPlaces
            | Wanted::Surfaces
            | Wanted::Points
            | Wanted::SketchDomains
            | Wanted::Layers
            | Wanted::Physics
            | Wanted::Shapes(_) => Refers::List,
        }
    }
}

impl Model {
    /// Everything that a field can refer to, with its meaning.
    pub(crate) fn names(&self, wanted: Wanted) -> Vec<Row> {
        let mut rows = match wanted {
            Wanted::Constant => self.constant_rows(),
            Wanted::Given => [self.position_rows(), self.constant_rows()].concat(),
            Wanted::Quantities => self.names(Wanted::Quantity(None)),
            Wanted::Formula(place) | Wanted::Quantity(place) => {
                let mut rows = self.quantity_rows();
                if place == Some(Place::Boundary) {
                    rows.extend(self.normal_rows());
                }
                [rows, self.position_rows(), self.constant_rows()].concat()
            }
            Wanted::Body(function) => {
                let arguments = function.split_once('(').map_or("", |(_, rest)| rest);
                let arguments = split_list(arguments.trim_end().trim_end_matches(')'));
                let arguments = arguments.iter().map(|name| Row::new(name, "Argument"));
                let own = function.split('(').next().unwrap_or("").trim();
                let mut rows = [
                    arguments.collect(),
                    self.position_rows(),
                    self.constant_rows(),
                ]
                .concat();
                rows.retain(|row| row.value != format!("{own}("));
                rows
            }
            Wanted::Objective => {
                let mut rows = self.outcome_rows();
                rows.extend(self.frequency_rows());
                rows.extend(self.constant_rows());
                rows
            }
            Wanted::ResultsAbove(name) => [self.results_above(name), self.constant_rows()].concat(),
            Wanted::Goal => {
                let mut rows = self.outcome_rows();
                rows.extend(self.frequency_rows());
                rows.extend(self.quantity_rows());
                rows
            }
            Wanted::Parameter => self.parameter_rows(),
            Wanted::Outcome | Wanted::Outcomes => self.outcome_rows(),
            Wanted::Places(place) => self.place_rows(place),
            Wanted::AnyPlaces => [Place::Boundary, Place::Domain]
                .map(|place| self.place_rows(place))
                .concat(),
            Wanted::Surfaces => {
                let all = Row::new("all", "All boundaries");
                [vec![all], self.place_rows(Place::Boundary)].concat()
            }
            Wanted::Curve => self.curve_rows(),
            Wanted::Outline => self.sketch_rows(&["line", "arc", "circle"], "Curve"),
            Wanted::Points => self.sketch_rows(&["point"], "Point"),
            Wanted::SketchDomains => match self.sketch_rows(&["domain"], "Domain") {
                rows if rows.is_empty() => self.place_rows(Place::Domain),
                rows => rows,
            },
            Wanted::Layers => self.layer_rows(),
            Wanted::Physics => self.physics_rows(),
            Wanted::Shape(own) | Wanted::Shapes(own) => self.shape_rows(own),
            Wanted::Material => library(),
            Wanted::Axis => {
                let axes = self.axes().iter();
                axes.map(|axis| Row::new(axis, "Axis")).collect()
            }
            Wanted::Port => {
                let parts = self.parts().into_iter();
                let ports = parts.filter(|part| {
                    let is_condition = part.path[0] == "waves" && part.path.len() == 2;
                    is_condition && part.items.iter().any(|item| item.key == "port")
                });
                ports.map(|part| Row::new(&part.path[1], "Port")).collect()
            }
            Wanted::Words(words) => {
                let words = words.iter();
                words.map(|(word, title)| Row::new(word, title)).collect()
            }
        };
        // The first meaning of a name counts.
        let mut known = std::collections::HashSet::new();
        rows.retain(|row| known.insert(row.value.clone()));
        rows
    }

    /// Keys of a section.
    fn keys(&self, section: &str) -> Vec<String> {
        let parts = self.parts();
        let part = parts.iter().find(|part| part.name() == section);
        let items = part.into_iter().flat_map(|part| &part.items);
        items.map(|item| item.key.clone()).collect()
    }

    fn parameter_rows(&self) -> Vec<Row> {
        let values = parameter_values(&self.editor.text());
        let row = |name: &String| {
            let value = values.iter().find(|(known, _)| known == name);
            let value = value.map_or(String::new(), |(_, v)| format!(" = {}", number(*v)));
            Row::new(name, &format!("Parameter{value}"))
        };
        self.keys("parameters").iter().map(row).collect()
    }

    /// Parameters and functions.
    fn constant_rows(&self) -> Vec<Row> {
        let mut rows = self.parameter_rows();
        let functions = self.keys("functions");
        rows.extend(functions.iter().map(|title| function(title, "Function")));
        let parts = self.parts();
        let tables = parts
            .iter()
            .filter(|part| part.path[0] == "table" && part.path.len() == 2);
        rows.extend(tables.map(|part| function(&format!("{}(x)", part.path[1]), "Table")));
        rows.push(Row::new("pi", "π"));
        rows.extend(FUNCTIONS.map(|(title, remark)| function(title, remark)));
        rows
    }

    /// Coordinates and the time, or the imaginary unit where it takes its place.
    fn position_rows(&self) -> Vec<Row> {
        let mut names: Vec<String> = self.axes().iter().map(|&axis| axis.to_owned()).collect();
        let study = self.keys("study");
        let has = |key: &str| study.iter().any(|other| other == key);
        if has("end") || has("period") {
            names.push("t".to_owned());
        }
        let mut rows = self.described(&names);
        if has("frequency") {
            rows.push(Row::new("i", "Imaginary unit"));
        }
        rows
    }

    fn normal_rows(&self) -> Vec<Row> {
        let names = self.axes().iter().map(|axis| format!("n{axis}"));
        self.described(&names.collect::<Vec<_>>())
    }

    /// Names of concentrations.
    pub(crate) fn species(&self) -> Vec<String> {
        let names = self.draft().value("species", "names");
        names.map_or(Vec::new(), |names| split_list(&names))
    }

    /// Quantities with their meaning and unit.
    pub(crate) fn described(&self, names: &[String]) -> Vec<Row> {
        let species = self.species();
        let rows = names.iter().map(|name| {
            let known = describe(name, &species);
            let remark = known.map_or(String::new(), |(label, unit)| format!("{label} [{unit}]"));
            Row::new(name, &remark)
        });
        rows.collect()
    }

    /// Unknowns, what is derived from them, and names that the user defined for them.
    pub(crate) fn quantity_rows(&self) -> Vec<Row> {
        let parts = self.parts();
        let part_names = |root: &str| -> Vec<String> {
            let parts = parts.iter().filter(|part| part.path[0] == root);
            let names = parts.filter_map(|part| part.path.get(1).cloned());
            names.collect()
        };
        let mut own: Vec<Row> = Vec::new();
        for (names, remark) in [
            (self.keys("fields"), "Field variable"),
            (part_names("equation"), "PDE unknown"),
            (part_names("state"), "State variable"),
            (part_names("particles"), "Number density [1/m³]"),
            (part_names("rays"), "Intensity [W/m²]"),
            (part_names("global"), "ODE unknown"),
        ] {
            own.extend(names.iter().map(|name| Row::new(name, remark)));
        }
        // Laws of rates know no value from before.
        let study = self.keys("study");
        if study.iter().any(|key| key == "end" || key == "period") {
            let laws = parts.iter().filter(|part| part.path[0] == "state");
            let is_rate = |name: &String| {
                let mut laws = laws.clone().filter(|part| part.path.get(1) == Some(name));
                laws.any(|part| part.items.iter().any(|item| item.key == "rate"))
            };
            let mut names = part_names("state");
            names.dedup();
            let olds = names.iter().filter(|name| !is_rate(name));
            own.extend(olds.map(|name| {
                Row::new(
                    &format!("{name}_old"),
                    &format!("{name}, previous time step"),
                )
            }));
        }
        for name in part_names("coil") {
            for (quantity, remark) in COIL_QUANTITIES {
                own.push(Row::new(&format!("{quantity}_{name}"), remark));
            }
        }
        let mut rows = self.described(&self.quantities());
        for row in &mut rows {
            if let Some(known) = own.iter().find(|other| other.value == row.value) {
                row.clone_from(known);
            }
        }
        // Without a valid model, names from before may have disappeared since then.
        if self.has_mistakes() {
            rows.retain(|row| !row.remark.is_empty());
        }
        rows.extend(own);
        rows
    }

    fn outcome_rows(&self) -> Vec<Row> {
        let names = self.keys("results");
        let rows = names.iter().map(|name| Row {
            target: Some(Target::Value(name.clone())),
            ..Row::new(name, "Derived value")
        });
        rows.collect()
    }

    /// The derived values that a formula in the given one can use.
    pub(crate) fn results_above(&self, name: &str) -> Vec<Row> {
        let mut rows = self.outcome_rows();
        let count = rows.iter().position(|row| row.value == name);
        rows.truncate(count.unwrap_or(rows.len()));
        // Titles with spaces are no names in formulas.
        rows.retain(|row| row.value.chars().all(|c| c.is_alphanumeric() || c == '_'));
        rows
    }

    /// Names of natural frequencies or load factors.
    fn frequency_rows(&self) -> Vec<Row> {
        const MOST_MODES: usize = 100;
        let draft = self.draft();
        let (count, name, title) = match (
            draft.value("study", "modes"),
            draft.value("study", "buckling"),
        ) {
            (Some(count), _) => (count, "frequency", "Natural frequency"),
            (_, Some(count)) => (count, "load_factor", "Load factor"),
            _ => return Vec::new(),
        };
        let count = count.parse().unwrap_or(1).min(MOST_MODES);
        let rows = (1..=count).map(|mode| {
            let unit = if name == "frequency" { " [Hz]" } else { "" };
            Row::new(&format!("{name}_{mode}"), &format!("{title} {mode}{unit}"))
        });
        rows.collect()
    }

    /// Names of boundaries or domains.
    pub(crate) fn place_rows(&self, place: Place) -> Vec<Row> {
        let mesh = self.mesh.as_ref();
        let (names, remark) = match place {
            Place::Boundary => (mesh.map(|mesh| &mesh.boundaries), "Boundary"),
            Place::Domain => (mesh.map(|mesh| &mesh.domains), "Domain"),
        };
        let names = names.into_iter().flatten().filter(|name| !name.is_empty());
        let row = |name: &String| Row {
            target: Some(Target::Place(place, name.clone())),
            ..Row::new(name, remark)
        };
        let mut rows: Vec<Row> = names.map(row).collect();
        // New groups exist before there is a mesh with them.
        if place == Place::Boundary {
            let groups = self.keys("boundaries");
            rows.extend(groups.iter().map(row));
        }
        let mut known = std::collections::HashSet::new();
        rows.retain(|row| known.insert(row.value.clone()));
        rows
    }

    /// Entries of the sketch that begin with one of some words.
    fn sketch_rows(&self, kinds: &[&str], remark: &str) -> Vec<Row> {
        let parts = self.parts();
        let sketch = parts.iter().filter(|part| part.name() == "sketch");
        let items = sketch.flat_map(|part| &part.items);
        let items = items.filter(|item| {
            let kind = item.value.split(' ').next().unwrap_or("");
            kinds.contains(&kind)
        });
        items.map(|item| Row::new(&item.key, remark)).collect()
    }

    fn curve_rows(&self) -> Vec<Row> {
        match self.parts().iter().any(|part| part.name() == "sketch") {
            true => self.sketch_rows(&["line", "arc", "circle"], "Curve"),
            false => self.place_rows(Place::Boundary),
        }
    }

    fn shape_rows(&self, own: &str) -> Vec<Row> {
        let parts = self.parts().into_iter();
        let shapes = parts.filter(|part| part.path[0] == "shape" && part.path.len() == 2);
        let names = shapes.map(|part| part.path[1].clone());
        let others = names.filter(|name| name != own);
        others.map(|name| Row::new(&name, "Shape")).collect()
    }

    /// Sections with unknowns.
    fn physics_rows(&self) -> Vec<Row> {
        let parts = self.parts();
        let is_physics = |part: &&Part| {
            crate::catalog::is_physics(&part.path)
                && ![
                    "global",
                    "radiation",
                    "coil",
                    "remote",
                    "bolt",
                    "fatigue",
                    "electrode",
                    "reaction",
                ]
                .contains(&part.path[0].as_str())
        };
        let parts = parts.iter().filter(is_physics);
        let rows = parts.map(|part| {
            let title = self.topic_of(part).map_or("", |topic| topic.title);
            Row::new(&part.name(), title)
        });
        rows.collect()
    }
}
