//! The code and `docs/methods.md` agree about the sources.

use std::collections::BTreeSet;
use std::fs;
use std::path::{Path, PathBuf};

fn add_files(directory: &Path, files: &mut Vec<PathBuf>) {
    for entry in fs::read_dir(directory).unwrap() {
        let path = entry.unwrap().path();
        if path.is_dir() {
            add_files(&path, files);
        } else if path
            .extension()
            .is_some_and(|name| name == "rs" || name == "txt")
        {
            files.push(path);
        }
    }
}

/// Whether a word is a name with a year, such as `Turek2006`.
fn is_key(word: &str) -> bool {
    let Some((name, year)) = word
        .len()
        .checked_sub(4)
        .and_then(|at| word.split_at_checked(at))
    else {
        return false;
    };
    let is_name = name.len() > 1 && name.chars().all(|letter| letter.is_ascii_alphabetic());
    is_name
        && year
            .parse()
            .is_ok_and(|year: u32| (1800..2100).contains(&year))
}

fn keys(text: &str) -> BTreeSet<&str> {
    let words = text.split(|letter: char| !letter.is_ascii_alphanumeric());
    words.filter(|word| is_key(word)).collect()
}

#[test]
fn every_reference_is_listed_and_used() {
    let root = Path::new(env!("CARGO_MANIFEST_DIR")).join("../..");
    let text = fs::read_to_string(root.join("docs/methods.md")).unwrap();
    let (tables, bibliography) = text.split_once("## Bibliography").unwrap();
    let entries = bibliography
        .lines()
        .filter_map(|line| line.strip_prefix("- **"));
    let names = entries.map(|entry| entry.split_once("**").unwrap().0);
    let listed: BTreeSet<&str> = names.filter(|name| is_key(name)).collect();
    let mut files = Vec::new();
    add_files(&root.join("crates"), &mut files);
    let sources: Vec<String> = files
        .iter()
        .map(|file| fs::read_to_string(file).unwrap())
        .collect();
    let cited: BTreeSet<&str> = sources.iter().flat_map(|source| keys(source)).collect();
    let in_tables = keys(tables);
    let missing: Vec<&&str> = cited.difference(&listed).collect();
    assert!(missing.is_empty(), "not in the bibliography: {missing:?}");
    // The tables tell what every work is used for.
    let differences: Vec<&&str> = in_tables.symmetric_difference(&listed).collect();
    assert!(
        differences.is_empty(),
        "only in the tables or the bibliography: {differences:?}"
    );
}
