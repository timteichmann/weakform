//! Materials with known properties.

use crate::ModelError;
use crate::document::{Document, Entry};
use crate::setup::unknown;

/// The library of materials, in the format of model files.
pub const MATERIAL_LIBRARY: &str = include_str!("materials.txt");

/// Completes materials, films and shells with an entry such as `like = steel` from the library.
pub(crate) fn complete_materials(document: &mut Document) -> Result<(), ModelError> {
    let library = Document::parse(MATERIAL_LIBRARY)?;
    for kind in ["material", "film", "shell"] {
        complete(document, &library, kind)?;
    }
    Ok(())
}

fn complete(document: &mut Document, library: &Document, kind: &str) -> Result<(), ModelError> {
    for section in document.sections_of(kind) {
        let Some(entry) = section.get("like") else {
            continue;
        };
        let line = entry.line;
        let Some(known) = library.section(&entry.value) else {
            let names: Vec<String> = library.names().collect();
            return Err(entry.error(unknown("material", &entry.value, &names)));
        };
        section.entries.retain(|entry| entry.key != "like");
        for property in &known.entries {
            if section.entries.iter().all(|own| own.key != property.key) {
                let (key, value) = (property.key.clone(), property.value.clone());
                let entry = Entry::new(line, key, value);
                // Not every model needs all of them.
                entry.used.set(true);
                section.entries.push(entry);
            }
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::setup::PROPERTIES;

    #[test]
    fn the_library_has_valid_entries() {
        let library = Document::parse(MATERIAL_LIBRARY).unwrap();
        assert!(library.names().count() > 10);
        for name in library.names() {
            for entry in &library.section(&name).unwrap().entries {
                assert!(
                    PROPERTIES.contains(&&entry.key[..]),
                    "{name}: {}",
                    entry.key
                );
                assert!(entry.positive(&crate::formula::Names::new()).is_ok());
            }
        }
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
