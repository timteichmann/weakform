//! Changes of a model that keep its text consistent, such as names and what refers to them.

use weakform_model::split_comment;

use crate::catalog::{self, Input};
use crate::outline::{self, Part, with_value};

/// Sections with the sizes of elements along curves.
pub const CURVE_SIZES: [&str; 2] = ["mesh.curves", "mesh.gas.curves"];

/// The lines of a model that is being changed.
pub struct Draft {
    pub lines: Vec<String>,
}

fn is_word(c: char) -> bool {
    c.is_alphanumeric() || c == '_'
}

/// Replaces a name where it stands alone.
pub fn replace_word(text: &str, old: &str, new: &str) -> String {
    let mut result = String::new();
    let mut rest = text;
    if old.is_empty() {
        return text.to_owned();
    }
    while let Some(place) = rest.find(old) {
        let (before, after) = rest.split_at(place);
        let after = &after[old.len()..];
        let last = before.chars().last().or(result.chars().last());
        let is_alone = !last.is_some_and(is_word) && !after.chars().next().is_some_and(is_word);
        result += before;
        result += if is_alone { new } else { old };
        rest = after;
    }
    result + rest
}

/// Parts of a list, without those inside of parentheses.
pub fn split_list(text: &str) -> Vec<String> {
    let mut parts = vec![String::new()];
    let mut depth = 0;
    for c in text.chars() {
        match c {
            '(' => depth += 1,
            ')' => depth -= 1,
            ',' if depth == 0 => {
                parts.push(String::new());
                continue;
            }
            _ => {}
        }
        parts.last_mut().expect("never empty").push(c);
    }
    let parts: Vec<String> = parts.iter().map(|part| part.trim().to_owned()).collect();
    if parts == [""] { Vec::new() } else { parts }
}

/// What a name refers to.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Scope {
    /// Parameters, functions, tables and unknowns.
    Formula,
    Point,
    /// Curves, boundaries and domains.
    Place,
    Outcome,
    None,
}

/// Entries whose values are no formulas.
fn is_formula(key: &str) -> bool {
    let words = [
        "title",
        "file",
        "like",
        "names",
        "layers",
        "domains",
        "boundaries",
        "shapes",
        "union",
        "difference",
        "intersection",
        "copy",
        "step",
        "stl",
        "dxf",
        "msh",
        "foam",
        "surfaces",
        "results",
    ];
    !words.contains(&key)
}

/// A goal, and its accuracy if it is in the same entry.
pub fn split_accuracy(value: &str) -> (&str, Option<&str>) {
    let is_accuracy = |text: &str| {
        let number = text.strip_suffix('%').unwrap_or(text).trim();
        number.parse::<f64>().is_ok()
    };
    match value.rsplit_once(',') {
        Some((goal, end)) if is_accuracy(end.trim()) => (goal.trim_end(), Some(end.trim())),
        _ => (value, None),
    }
}

/// Names cannot contain what separates parts of a line.
pub fn clean_name(name: &str) -> String {
    let name: String = name.chars().filter(|c| !"[]#=".contains(*c)).collect();
    name.trim().to_owned()
}

impl Draft {
    pub fn parts(&self) -> Vec<Part> {
        outline::read(&self.lines)
    }

    pub fn part(&self, section: &str) -> Option<Part> {
        self.parts().into_iter().find(|p| p.name() == section)
    }

    pub fn value(&self, section: &str, key: &str) -> Option<String> {
        let part = self.part(section)?;
        let item = part.items.into_iter().find(|item| item.key == key)?;
        Some(item.value)
    }

    /// Changes, adds or removes an entry. An empty value is that of a switch.
    pub fn set(&mut self, section: &str, key: &str, value: Option<&str>) {
        if self.part(section).is_none() {
            if value.is_none() {
                return;
            }
            self.add_section(section);
        }
        let Some(part) = self.part(section) else {
            return;
        };
        let known = part.items.iter().find(|item| item.key == key);
        match (known, value) {
            (Some(item), Some(value)) => {
                self.lines[item.line] = with_value(&self.lines[item.line], value);
            }
            (Some(item), None) => {
                self.lines.remove(item.line);
            }
            (None, Some(value)) => {
                let line = with_value(key, value);
                self.lines.insert(part.end, line);
            }
            (None, None) => {}
        }
    }

    /// Adds an empty section where it is read best, unless it exists.
    pub fn add_section(&mut self, name: &str) {
        if self.part(name).is_some() {
            return;
        }
        let path: Vec<String> = name.split('.').map(str::to_owned).collect();
        let parts = self.parts();
        let is_family = |part: &&Part| part.path[0] == path[0] && path.len() > 1;
        let rank = catalog::rank(&path[..1]).min(catalog::rank(&path));
        let is_before =
            |part: &&Part| catalog::rank(&part.path[..1]).min(catalog::rank(&part.path)) <= rank;
        let family = parts.iter().filter(is_family).map(|part| part.end).max();
        let before = parts.iter().filter(is_before).map(|part| part.end).max();
        let line = family.or(before).unwrap_or(0);
        let mut lines = vec![format!("[{name}]")];
        if line > 0 {
            lines.insert(0, String::new());
        } else if !self.lines.iter().all(|line| line.is_empty()) {
            lines.push(String::new());
        }
        if self.lines == [""] {
            self.lines.clear();
        }
        self.lines.splice(line..line, lines);
    }

    /// Removes a section with its conditions and an empty line.
    pub fn remove_section(&mut self, name: &str) {
        let Some(part) = self.part(name) else { return };
        let has_children = part.path.len() > 1
            || catalog::is_physics(&part.path)
            || matches!(part.path[0].as_str(), "optimization" | "moving_mesh");
        let parts = self.parts();
        let is_child = |other: &&Part| has_children && other.path.starts_with(&part.path);
        for other in parts
            .iter()
            .rev()
            .filter(|other| other.line == part.line || is_child(other))
        {
            let mut end = other.end;
            // Comments below belong to the next section, but one empty line is enough.
            if self
                .lines
                .get(end)
                .is_some_and(|line| line.trim().is_empty())
            {
                end += 1;
            }
            self.lines.drain(other.line..end);
        }
        if self.lines.is_empty() {
            self.lines.push(String::new());
        }
        // There is no choice between meshes without that of a gas.
        if name == "mesh.gas" && self.part("refinement").is_some() {
            self.set("refinement", "meshes", None);
        }
        if part.path[0] == "shape" {
            self.change_list("geometry", "shapes", &part.path[1], None);
        }
    }

    /// Replaces a name in a list or adds or removes it.
    fn change_list(&mut self, section: &str, key: &str, old: &str, new: Option<&str>) {
        let Some(value) = self.value(section, key) else {
            return;
        };
        let names = split_list(&value).into_iter();
        let names = names.filter_map(|name| match name == old {
            true => new.map(str::to_owned),
            false => Some(name),
        });
        let names: Vec<String> = names.collect();
        let text = names.join(", ");
        self.set(
            section,
            key,
            Some(text.as_str()).filter(|text| !text.is_empty()),
        );
    }

    /// A name that no section has: the prefix with a number, or alone if it is free.
    pub fn free_section(&self, prefix: &str) -> String {
        let parts = self.parts();
        let is_free = |name: &String| parts.iter().all(|part| part.name() != *name);
        let names = (1..).map(|number| format!("{prefix}{number}"));
        names.into_iter().find(is_free).unwrap_or_default()
    }

    /// The first name with a number that no entry has in some sections.
    pub fn free_key(&self, sections: &[&str], prefix: &str) -> String {
        let parts = self.parts();
        let parts = parts
            .iter()
            .filter(|p| sections.contains(&p.name().as_str()));
        let known: Vec<&str> = parts
            .flat_map(|part| &part.items)
            .map(|item| item.key.split('(').next().unwrap_or(""))
            .collect();
        let mut names = (1..).map(|number| format!("{prefix}{number}"));
        names
            .find(|name| !known.contains(&name.as_str()))
            .unwrap_or_default()
    }

    /// Gives a section another last name and returns the new name.
    pub fn rename_section(&mut self, section: &str, name: &str) -> Option<String> {
        let name = clean_name(name).replace('.', "_");
        let part = self.part(section)?;
        let old = part.path.last()?.clone();
        let depth = part.path.len() - 1;
        let mut path = part.path.clone();
        path[depth].clone_from(&name);
        let new = path.join(".");
        if name.is_empty() || self.part(&new).is_some() {
            return None;
        }
        for other in self.parts() {
            if other.path.starts_with(&part.path) {
                let mut path = other.path.clone();
                path[depth].clone_from(&name);
                self.rename_head(other.line, &path);
            }
        }
        match part.path[0].as_str() {
            "shape" => {
                for other in self.parts() {
                    for item in &other.items {
                        let words = ["shapes", "copy", "union", "difference", "intersection"];
                        if words.contains(&item.key.as_str()) {
                            self.replace_value(item.line, &item.value, &old, &name);
                        }
                    }
                }
            }
            "state" if depth == 1 => {
                for end in ["", "_old"] {
                    let [old, new] = [&old, &name].map(|name| format!("{name}{end}"));
                    self.replace_names(Scope::Formula, &old, &new);
                }
            }
            "particles" | "rays" if depth == 1 => {
                for end in [
                    "",
                    "_vx",
                    "_vy",
                    "_vz",
                    "_vr",
                    "_vphi",
                    "_speed",
                    "_energy",
                    "_kx",
                    "_ky",
                    "_kz",
                    "_kr",
                    "_kphi",
                    "_absorbed",
                ] {
                    let [old, new] = [&old, &name].map(|name| format!("{name}{end}"));
                    self.replace_names(Scope::Formula, &old, &new);
                }
                for other in self.parts() {
                    for item in other.items.iter().filter(|item| item.key == "tracks") {
                        self.replace_value(item.line, &item.value, &old, &name);
                    }
                }
            }
            "equation" | "global" if depth == 1 => {
                self.replace_names(Scope::Formula, &old, &name);
                let inner = self
                    .parts()
                    .into_iter()
                    .filter(|part| part.path[0] == "inner");
                let inner = inner.filter_map(|part| part.path.get(1).cloned());
                let axes = ["x", "y", "z", "r"].map(str::to_owned).into_iter();
                for axis in axes.chain(inner) {
                    let [old, new] = [&old, &name].map(|name| format!("{name}_{axis}"));
                    self.replace_names(Scope::Formula, &old, &new);
                }
                let [old, new] = [&old, &name].map(|name| format!("mean_{name}"));
                self.replace_names(Scope::Formula, &old, &new);
            }
            "inner" if depth == 1 => {
                for axis in ["", "x", "y", "z"] {
                    let [old, new] = [&old, &name].map(|name| format!("{name}{axis}"));
                    self.replace_names(Scope::Formula, &old, &new);
                }
                let mut before = ["integral", "mean", "at"].map(str::to_owned).to_vec();
                for other in self.parts() {
                    if other.path[0] != "equation" || other.path.len() < 2 {
                        continue;
                    }
                    before.push(other.path[1].clone());
                    for item in other.items.iter().filter(|item| item.key == "inner") {
                        self.replace_value(item.line, &item.value, &old, &name);
                    }
                    for end in ["_min", "_max"] {
                        if other.path.len() == 3 && other.path[2] == format!("{old}{end}") {
                            let path = [&other.path[..2], &[format!("{name}{end}")]].concat();
                            self.rename_head(other.line, &path);
                        }
                    }
                }
                before.sort_unstable();
                before.dedup();
                for before in before {
                    let [old, new] = [&old, &name].map(|name| format!("{before}_{name}"));
                    self.replace_names(Scope::Formula, &old, &new);
                }
            }
            "coil" if depth == 1 => {
                for quantity in ["current", "voltage", "flux"] {
                    for suffix in ["", "_im"] {
                        let [old, new] =
                            [&old, &name].map(|name| format!("{quantity}_{name}{suffix}"));
                        self.replace_names(Scope::Formula, &old, &new);
                    }
                }
            }
            "electrode" | "reaction" if depth == 1 => {
                for quantity in [
                    "reaction",
                    "overpotential",
                    "filling",
                    "mean_filling",
                    "potential",
                ] {
                    let [old, new] = [&old, &name].map(|name| format!("{quantity}_{name}"));
                    self.replace_names(Scope::Formula, &old, &new);
                }
                for other in self.parts() {
                    for item in other.items.iter().filter(|item| item.key == "electrode") {
                        self.replace_value(item.line, &item.value, &old, &name);
                    }
                }
            }
            "bolt" | "remote" if depth == 1 => {
                let quantities: Vec<String> = match section.starts_with("bolt") {
                    true => ["tightening", "bolt_force"].map(str::to_owned).to_vec(),
                    false => ["shift", "tilt", "force", "moment"]
                        .iter()
                        .flat_map(|name| ["x", "y", "z"].map(|axis| format!("{name}_{axis}")))
                        .collect(),
                };
                for quantity in quantities {
                    let [old, new] = [&old, &name].map(|name| format!("{quantity}_{name}"));
                    self.replace_names(Scope::Formula, &old, &new);
                }
            }
            // Ports of several boundaries have names of their own.
            "waves" if depth == 1 => {
                for part in self.parts().iter().filter(|part| part.name() == "results") {
                    for item in &part.items {
                        if let Some((head, value)) = item.value.rsplit_once(':')
                            && head.starts_with("port")
                        {
                            let value = format!("{}:{value}", replace_word(head, &old, &name));
                            self.lines[item.line] = with_value(&self.lines[item.line], &value);
                        }
                    }
                }
            }
            "table" => self.replace_names(Scope::Formula, &old, &name),
            _ => {}
        }
        Some(new)
    }

    /// Writes another name of a section, before its comment.
    fn rename_head(&mut self, line: usize, path: &[String]) {
        let text = &self.lines[line];
        let comment = split_comment(text).1;
        let gap = if comment.is_empty() { "" } else { " " };
        self.lines[line] = format!("[{}]{gap}{comment}", path.join("."));
    }

    fn replace_value(&mut self, line: usize, value: &str, old: &str, new: &str) {
        let value = replace_word(value, old, new);
        self.lines[line] = with_value(&self.lines[line], &value);
    }

    /// Replaces a name wherever something refers to it.
    fn replace_names(&mut self, scope: Scope, old: &str, new: &str) {
        for part in self.parts() {
            let section = part.name();
            for item in &part.items {
                let (kind, rest) = item.value.split_once(' ').unwrap_or((&item.value, ""));
                let is_drawn = |kinds: &[&str]| section == "sketch" && kinds.contains(&kind);
                match scope {
                    // A goal is the name of a result, or a formula behind the places.
                    Scope::Outcome if section == "refinement" && item.key == "goal" => {
                        let (goal, _) = split_accuracy(&item.value);
                        if goal == old {
                            let value = format!("{new}{}", &item.value[goal.len()..]);
                            self.lines[item.line] = with_value(&self.lines[item.line], &value);
                        }
                    }
                    Scope::Outcome if section == "study" && item.key == "stop" => {
                        self.replace_value(item.line, &item.value, old, new);
                    }
                    Scope::Formula => {
                        let is_name =
                            matches!(section.as_str(), "sweep" | "optimization.variables");
                        if is_name && item.key == old {
                            self.rename_key(item.line, new);
                        }
                        let has_names = is_drawn(&["line", "arc", "domain"])
                            || section == "boundaries"
                            || !is_formula(&item.key);
                        if !has_names {
                            // The places of results are no formulas.
                            let (head, text) = match section.as_str() {
                                "results" | "refinement"
                                    if !["at", "far_field"]
                                        .iter()
                                        .any(|kind| item.value.starts_with(kind)) =>
                                {
                                    let place = item.value.rfind(':').map_or(0, |i| i + 1);
                                    item.value.split_at(place)
                                }
                                _ => ("", item.value.as_str()),
                            };
                            let value = format!("{head}{}", replace_word(text, old, new));
                            self.lines[item.line] = with_value(&self.lines[item.line], &value);
                        }
                    }
                    Scope::Point if is_drawn(&["line", "arc"]) => {
                        let value = format!("{kind} {}", replace_word(rest, old, new));
                        self.lines[item.line] = with_value(&self.lines[item.line], &value);
                    }
                    Scope::Place => {
                        if is_drawn(&["domain"]) {
                            let value = format!("{kind} {}", replace_word(rest, old, new));
                            self.lines[item.line] = with_value(&self.lines[item.line], &value);
                        } else if CURVE_SIZES.contains(&section.as_str()) && item.key == old {
                            self.rename_key(item.line, new);
                        } else if section == "boundaries"
                            || matches!(item.key.as_str(), "domains" | "boundaries" | "surfaces")
                        {
                            self.replace_value(item.line, &item.value, old, new);
                        } else if (section == "results"
                            || section == "refinement" && item.key == "goal")
                            && let Some((head, text)) = item.value.rsplit_once(':')
                            && !["at", "far_field"]
                                .iter()
                                .any(|kind| head.starts_with(kind))
                        {
                            let value = format!("{}:{text}", replace_word(head, old, new));
                            self.lines[item.line] = with_value(&self.lines[item.line], &value);
                        }
                    }
                    Scope::Outcome => {
                        let is_name = matches!(
                            section.as_str(),
                            "optimization.limits" | "optimization.targets"
                        );
                        if is_name && item.key == old {
                            self.rename_key(item.line, new);
                        }
                        let is_objective = section == "optimization"
                            && matches!(item.key.as_str(), "minimize" | "maximize");
                        let is_formula = section == "results" && !item.value.contains(':');
                        if is_objective || is_formula || item.key == "results" {
                            self.replace_value(item.line, &item.value, old, new);
                        }
                    }
                    _ => {}
                }
            }
            // Conditions carry the name of their boundary or domain.
            let is_condition = catalog::topic(&part.path, None).is_none();
            let last = part.path.last().map_or("", String::as_str);
            if scope == Scope::Place && is_condition && part.path.len() > 1 {
                let name = replace_word(last, old, new);
                if name != last {
                    let mut path = part.path.clone();
                    path.pop();
                    path.push(name);
                    self.rename_head(part.line, &path);
                }
            }
        }
    }

    fn rename_key(&mut self, line: usize, key: &str) {
        let text = &self.lines[line];
        self.lines[line] = match text.split_once('=') {
            Some((_, rest)) => format!("{key} ={rest}"),
            None => key.to_owned(),
        };
    }

    /// Gives an entry another name, also where it is used.
    pub fn rename_item(&mut self, section: &str, old: &str, new: &str) {
        let new = clean_name(new);
        let Some(part) = self.part(section) else {
            return;
        };
        let Some(item) = part.items.iter().find(|item| item.key == old) else {
            return;
        };
        if new.is_empty() || part.items.iter().any(|item| item.key == new) {
            return;
        }
        let kind = item.value.split(' ').next().unwrap_or("");
        let scope = match (section, kind) {
            ("parameters" | "functions" | "fields", _) => Scope::Formula,
            ("sketch", "point") => Scope::Point,
            ("sketch" | "domains" | "boundaries" | "drawing.domains" | "drawing.boundaries", _) => {
                Scope::Place
            }
            ("results", _) => Scope::Outcome,
            _ => Scope::None,
        };
        self.rename_key(item.line, &new);
        // Functions have their arguments in their keys.
        let bare = |name: &str| name.split('(').next().unwrap_or("").trim().to_owned();
        self.replace_names(scope, &bare(old), &bare(&new));
    }

    /// Gives the accuracy of a goal its own entry if both are in one.
    pub fn split_goal(&mut self) {
        const SECTION: &str = "refinement";
        let Some(value) = self.value(SECTION, "goal") else {
            return;
        };
        if let (goal, Some(accuracy)) = split_accuracy(&value) {
            self.set(SECTION, "goal", Some(goal));
            if self.value(SECTION, "accuracy").is_none() {
                self.set(SECTION, "accuracy", Some(accuracy));
            }
        }
    }

    /// Chooses another kind of a section and drops what does not belong to it.
    pub fn set_kind(&mut self, section: &str, title: &str) {
        let path: Vec<String> = section.split('.').map(str::to_owned).collect();
        let Some(topic) = catalog::topic(&path, None) else {
            return;
        };
        let Some(kind) = topic.kinds.iter().find(|kind| kind.title == title) else {
            return;
        };
        self.add_section(section);
        let items = self.part(section).map_or(Vec::new(), |part| part.items);
        for item in items {
            let key = item.key.as_str();
            if kind.key != Some(key) && !kind.settings.contains(&key) {
                self.set(section, key, None);
            }
        }
        if let Some(key) = kind.key
            && self.value(section, key).is_none()
            && let Some(setting) = topic.setting(key)
        {
            let is_empty = matches!(setting.input, Input::File(_));
            let value = setting.initial.unwrap_or("");
            if !is_empty {
                self.set(section, key, Some(value));
            }
        }
        for key in &kind.settings {
            // Cycles without an end are those that repeat themselves.
            if kind.key == Some("period") && *key == "end" {
                continue;
            }
            if let Some(value) = topic.setting(key).and_then(|setting| setting.initial)
                && self.value(section, key).is_none()
            {
                self.set(section, key, Some(value));
            }
        }
        if section == "geometry" {
            self.fit_geometry(title);
        }
        if section == "study" {
            self.fit_frequency();
        }
    }

    /// Waves have a frequency of their own unless the study defines it.
    pub fn fit_frequency(&mut self) {
        let Some(waves) = self.part("waves") else {
            return;
        };
        let has = |draft: &Draft, key| draft.value("study", key).is_some();
        if has(self, "frequency") || has(self, "modes") {
            self.set("waves", "frequency", None);
        } else if !has(self, "end")
            && !has(self, "period")
            && waves.items.iter().all(|item| item.key != "frequency")
        {
            self.set("waves", "frequency", Some("1e9"));
        }
    }

    /// Adds and removes the sections that a kind of geometry needs or excludes.
    fn fit_geometry(&mut self, title: &str) {
        for (section, kinds) in [
            ("sketch", &["Sketch"][..]),
            ("domains", &["Interval", "Rectangle", "Box"]),
            ("drawing", &["DXF File"]),
            ("drawing.domains", &["DXF File"]),
            ("drawing.boundaries", &["DXF File"]),
            (CURVE_SIZES[0], &["Sketch", "DXF File"]),
            (CURVE_SIZES[1], &["Sketch", "DXF File"]),
        ] {
            if !kinds.contains(&title) {
                self.remove_section(section);
            }
        }
        self.set("mesh", "divisions", None);
        self.set("mesh.gas", "divisions", None);
        let is_empty = |part: Part| part.items.is_empty();
        if self.part("mesh").is_some_and(is_empty) {
            self.remove_section("mesh");
        }
        if title == "Sketch" {
            self.add_section("sketch");
        }
        let shapes: Vec<Part> = self
            .parts()
            .into_iter()
            .filter(|p| p.path[0] == "shape")
            .collect();
        if title != "Solid Shapes" {
            for shape in shapes {
                self.remove_section(&shape.name());
            }
        } else if shapes.is_empty() {
            self.add_shape();
        } else {
            let names: Vec<&str> = shapes.iter().map(|p| p.path[1].as_str()).collect();
            self.set("geometry", "shapes", Some(&names.join(", ")));
        }
    }

    /// Leaves out solids that only serve to make another one.
    pub fn take_operands(&mut self, section: &str, key: &str) {
        let is_operation = matches!(key, "union" | "difference" | "intersection");
        if !section.starts_with("shape.") || !is_operation {
            return;
        }
        let read = |value: Option<String>| split_list(&value.unwrap_or_default());
        let operands = read(self.value(section, key));
        let mut names = read(self.value("geometry", "shapes"));
        names.retain(|name| !operands.contains(name));
        self.set("geometry", "shapes", Some(&names.join(", ")));
    }

    /// Adds a box to the solids of the geometry and returns the name of its section.
    pub fn add_shape(&mut self) -> String {
        let section = self.free_section("shape.shape");
        self.set_kind(&section, "Box");
        let mut names = split_list(&self.value("geometry", "shapes").unwrap_or_default());
        names.retain(|name| !name.is_empty());
        names.push(section["shape.".len()..].to_owned());
        self.set("geometry", "shapes", Some(&names.join(", ")));
        section
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn draft(text: &str) -> Draft {
        Draft {
            lines: text.lines().map(str::to_owned).collect(),
        }
    }

    #[test]
    fn names_change_wherever_they_are_used() {
        let mut model = draft(
            "[parameters]\nw = 1 # width\nh = 2*w\n[sketch]\na = point w, 0\nw_2 = line a, b\n\
             rim = circle 0, 0, w\npart = domain w_2; rim\n[refinement]\ngoal = max(rim): T, 2 %\n\
             [heat]\n[heat.rim] # hot\nflux = w*T\n\
             [heat.ends]\nboundaries = rim, w_2\n[results]\nq = integral(rim): w*qx\n\
             ratio = q/w\n[graph.g]\nresults = q\ntitle = w and q\n",
        );
        model.rename_item("parameters", "w", "width");
        model.rename_item("sketch", "a", "p");
        model.rename_item("sketch", "rim", "hole");
        model.rename_item("results", "q", "power");
        let expected = "[parameters]\nwidth = 1 # width\nh = 2*width\n[sketch]\np = point width, 0\n\
             w_2 = line p, b\nhole = circle 0, 0, width\npart = domain w_2; hole\n\
             [refinement]\ngoal = max(hole): T, 2 %\n[heat]\n[heat.hole] # hot\nflux = width*T\n[heat.ends]\nboundaries = hole, w_2\n[results]\n\
             power = integral(hole): width*qx\nratio = power/width\n[graph.g]\nresults = power\n\
             title = w and q";
        assert_eq!(model.lines.join("\n"), expected);
    }

    #[test]
    fn sections_are_placed_renamed_and_removed() {
        let mut model = draft("[geometry]\nrectangle = 0, 0, 1, 1\n\n[results]\na = max: u");
        model.set("mesh", "size", Some("0.1"));
        model.set("equation.u", "source", Some("u_x"));
        model.set("equation.u.x_min", "value", Some("0"));
        model.set("heat", "order", Some("1"));
        model.rename_section("equation.u", "v");
        let expected = "[geometry]\nrectangle = 0, 0, 1, 1\n\n[mesh]\nsize = 0.1\n\n\
             [heat]\norder = 1\n\n[equation.v]\nsource = v_x\n\n[equation.v.x_min]\nvalue = 0\n\n\
             [results]\na = max: v";
        assert_eq!(model.lines.join("\n"), expected);
        model.remove_section("equation.v");
        model.remove_section("heat");
        assert_eq!(model.parts().len(), 3);
    }

    #[test]
    fn the_kind_of_geometry_changes_with_what_belongs_to_it() {
        let mut model = draft("[geometry]\nrectangle = 0, 0, 1, 1\n\n[mesh]\ndivisions = 2, 2");
        model.set_kind("geometry", "Solid Shapes");
        assert_eq!(model.value("geometry", "shapes").unwrap(), "shape1");
        assert!(model.value("shape.shape1", "box").is_some());
        assert_eq!(model.add_shape(), "shape.shape2");
        model.rename_section("shape.shape1", "core");
        assert_eq!(model.value("geometry", "shapes").unwrap(), "core, shape2");
        model.remove_section("shape.shape2");
        assert_eq!(model.value("geometry", "shapes").unwrap(), "core");
        model.set_kind("geometry", "Sketch");
        assert_eq!(model.lines.join("\n").trim(), "[geometry]\n\n[sketch]");
    }
}
