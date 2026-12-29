//! Materials with known properties.

use crate::ModelError;
use crate::document::{Document, Entry, Section};
use crate::formula::function_key;
use crate::setup::unknown;

/// The library of materials, in the format of model files.
pub const MATERIAL_LIBRARY: &str = include_str!("materials.txt");

/// The switch for curves over the temperature, also the name of their sections in the library.
const TEMPERATURE_DEPENDENT: &str = "temperature_dependent";

/// Completes materials, films and shells with an entry such as `like = steel` from the library.
pub(crate) fn complete_materials(document: &mut Document) -> Result<(), ModelError> {
    let library = Document::parse(MATERIAL_LIBRARY)?;
    let mut formulas = Vec::new();
    for kind in ["material", "film", "shell"] {
        complete(document, &library, kind, &mut formulas)?;
    }
    add_tables(document, library, &formulas)
}

/// Collects lines and values of the completed sections in `formulas`.
fn complete(
    document: &mut Document,
    library: &Document,
    kind: &str,
    formulas: &mut Vec<(usize, String)>,
) -> Result<(), ModelError> {
    for section in document.sections_of(kind) {
        let Some(entry) = section.get("like") else {
            continue;
        };
        let line = entry.line;
        let Some(known) = library.section(&entry.value) else {
            let names: Vec<String> = library.names().filter(|name| !name.contains('.')).collect();
            return Err(entry.error(unknown("material", &entry.value, &names)));
        };
        let mut sources = vec![known];
        if let Some(switch) = section.get(TEMPERATURE_DEPENDENT) {
            switch.switch()?;
            let with_curves = |section: &&Section| section.path[1] == TEMPERATURE_DEPENDENT;
            let mut curves = library.sections_below(&known.path).filter(with_curves);
            let Some(curves) = curves.next() else {
                let all = library.sections.iter().filter(|s| s.path.len() == 2);
                let names = all.filter(with_curves).map(|s| s.path[0].clone());
                let names = names.collect::<Vec<_>>().join(", ");
                let message = format!("No curves for \"{}\"; available: {names}", entry.value);
                return Err(switch.error(message));
            };
            sources.insert(0, curves);
        }
        let own = ["like", TEMPERATURE_DEPENDENT];
        section
            .entries
            .retain(|entry| !own.contains(&&entry.key[..]));
        for property in sources.iter().flat_map(|source| &source.entries) {
            if section.entries.iter().all(|own| own.key != property.key) {
                let (key, value) = (property.key.clone(), property.value.clone());
                let entry = Entry::new(line, key, value);
                // Not every model needs all of them.
                entry.used.set(true);
                section.entries.push(entry);
            }
        }
        let values = section.entries.iter();
        formulas.extend(values.map(|entry| (entry.line, entry.value.clone())));
    }
    Ok(())
}

/// Adds the tables of the library that formulas call.
fn add_tables(
    document: &mut Document,
    library: Document,
    formulas: &[(usize, String)],
) -> Result<(), ModelError> {
    for mut section in library.sections {
        if section.path[0] != "table" {
            continue;
        }
        let name = &section.path[1];
        let Some((line, _)) = formulas.iter().find(|(_, value)| calls(value, name)) else {
            continue;
        };
        let key = function_key(name, 1);
        let functions = document.section("functions");
        let has_function = functions.is_some_and(|section| {
            let mut keys = section.entries.iter().map(|entry| entry.key.as_str());
            keys.any(|own| own.split('(').next().map(str::trim) == Some(name.as_str()))
        });
        if has_function
            || document
                .subsections("table")
                .any(|own| own.path[1] == *name)
        {
            let message = format!("The library of materials already has a function \"{key}\"");
            return Err(ModelError::new(*line, message));
        }
        section.line = *line;
        document.sections.push(section);
    }
    Ok(())
}

/// Whether a formula calls a function.
fn calls(formula: &str, name: &str) -> bool {
    let is_part = |c: char| c.is_alphanumeric() || c == '_';
    formula.match_indices(name).any(|(start, _)| {
        let rest = formula[start + name.len()..].trim_start();
        !formula[..start].ends_with(is_part) && rest.starts_with('(')
    })
}

#[cfg(test)]
mod tests {
    use std::path::Path;

    use super::*;
    use crate::formula::Names;
    use crate::functions::define_functions;
    use crate::setup::PROPERTIES;

    /// The names that formulas of the library may use.
    fn names(temperature: f64, library: &Document) -> Names {
        let mut names = Names::new();
        let pi = std::f64::consts::PI;
        for (name, value) in [
            ("T", temperature),
            ("B", 1.0),
            ("pi", pi),
            ("impurities", 0.0),
        ] {
            names.insert(name.to_owned(), value.into());
        }
        define_functions(library, &mut names, Path::new("")).unwrap();
        names
    }

    #[test]
    fn the_library_has_valid_entries() {
        let library = Document::parse(MATERIAL_LIBRARY).unwrap();
        assert!(library.names().count() > 10);
        for temperature in [100.0, 293.15, 700.0, 2000.0] {
            let names = names(temperature, &library);
            for section in library.sections.iter().filter(|s| s.path[0] != "table") {
                for entry in &section.entries {
                    let place = format!("{}: {}", section.name(), entry.key);
                    assert!(PROPERTIES.contains(&&entry.key[..]), "{place}");
                    let is_valid = match entry.key.as_str() {
                        "auger_recombination" => entry.formulas(&names, 2).is_ok(),
                        _ => entry.positive(&names).is_ok(),
                    };
                    assert!(is_valid, "{place}");
                }
            }
        }
    }

    #[test]
    fn curves_agree_with_the_constants_at_room_temperature() {
        let library = Document::parse(MATERIAL_LIBRARY).unwrap();
        // The sources give their constants at temperatures between 20 and 27 °C.
        let [cool, warm] = [293.15, 300.15].map(|temperature| names(temperature, &library));
        let curves = library.sections.iter().filter(|s| s.path.len() == 2);
        let curves = curves.filter(|s| s.path[1] == TEMPERATURE_DEPENDENT);
        let mut count = 0;
        for section in curves {
            let constants = library.section(&section.path[0]).unwrap();
            for entry in &section.entries {
                let constant = constants.get(&entry.key).unwrap().positive(&cool).unwrap();
                let [a, b] = [&cool, &warm].map(|names| entry.positive(names).unwrap());
                let place = format!("{}: {}", section.name(), entry.key);
                let range = 0.99 * a.min(b)..1.01 * a.max(b);
                assert!(range.contains(&constant), "{place}: {a} to {b}");
                count += 1;
            }
        }
        assert!(count > 20);
    }

    #[test]
    fn curves_replace_constants() {
        let text = "[material.a]\nlike = copper\ntemperature_dependent\ndensity = 1";
        let mut document = Document::parse(text).unwrap();
        complete_materials(&mut document).unwrap();
        let section = document.subsections("material").next().unwrap();
        let value = |key: &str| section.get(key).unwrap().value.as_str();
        assert_eq!(value("conductivity"), "copper_conductivity(T)");
        assert_eq!(value("density"), "1");
        assert_eq!(value("youngs_modulus"), "124e9");
        assert_eq!(document.subsections("table").count(), 3);

        let error = |text: &str| complete_materials(&mut Document::parse(text).unwrap());
        let message = error("[material.a]\nlike = lead\ntemperature_dependent").unwrap_err();
        assert_eq!(message.line, Some(3));
        assert!(message.message.contains("copper"), "{message}");
        let taken = format!("{text}\n[table.copper_resistivity]\nx = 0, 1\ny = 0, 1");
        assert!(error(&taken).is_err());
    }

    #[test]
    fn calls_are_whole_names() {
        assert!(calls("2*k (T)", "k"));
        assert!(!calls("dark(T) + k", "k"));
    }

    #[test]
    fn own_entries_come_first() {
        let text = "[material.wall]\nyield_stress = 400e6\nlike = steel";
        let mut document = Document::parse(text).unwrap();
        complete_materials(&mut document).unwrap();
        let section = document.subsections("material").next().unwrap();
        assert_eq!(section.get("yield_stress").unwrap().value, "400e6");
        assert_eq!(section.get("density").unwrap().value, "7850");
        let mut document = Document::parse("[material.a]\nlike = stel").unwrap();
        let error = complete_materials(&mut document).unwrap_err();
        assert_eq!(error.line, Some(2));
        assert!(error.message.contains("steel"));
    }
}
