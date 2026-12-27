//! Finding fonts that the desktop provides.

use std::path::{Path, PathBuf};
use std::sync::Arc;

use weakform_render::{Fonts, TrueType, count_fonts, set_fonts};

/// Beginnings of file names without separators, the best ones first.
const NORMAL: [&str; 22] = [
    "intervariable",
    "interregular",
    "inter",
    "adwaitasansregular",
    "sfns",
    "segoeui",
    "robotoregular",
    "roboto",
    "notosansregular",
    "notosans[",
    "notosansvf",
    "opensansregular",
    "sourcesans3regular",
    "sourcesansproregular",
    "ibmplexsansregular",
    "ubuntur",
    "ubuntusans",
    "firasansregular",
    "latoregular",
    "liberationsansregular",
    "dejavusans",
    "arial",
];
const CODE: [&str; 16] = [
    "jetbrainsmonoregular",
    "jetbrainsmono[",
    "adwaitamonoregular",
    "cascadiacode",
    "cascadiamono",
    "firacoderegular",
    "firacode[",
    "sfmono",
    "ibmplexmonoregular",
    "sourcecodeproregular",
    "hackregular",
    "notosansmonoregular",
    "notosansmono[",
    "consola",
    "dejavusansmono",
    "liberationmonoregular",
];

fn directories() -> Vec<PathBuf> {
    let mut directories = Vec::new();
    if let Some(home) = std::env::home_dir() {
        let own = [".local/share/fonts", ".fonts", "Library/Fonts"];
        directories.extend(own.map(|name| home.join(name)));
    }
    let shared = std::env::var_os("XDG_DATA_DIRS").unwrap_or_default();
    directories.extend(std::env::split_paths(&shared).map(|path| path.join("fonts")));
    let usual = [
        "/usr/share/fonts",
        "/usr/local/share/fonts",
        "/run/current-system/sw/share/X11/fonts",
        "/run/host/fonts",
        "/System/Library/Fonts",
        "/system/fonts",
        "C:\\Windows\\Fonts",
    ];
    directories.extend(usual.map(PathBuf::from));
    directories
}

/// Adds the fonts below a directory with the parts of their names that matter.
fn collect(directory: &Path, depth: usize, files: &mut Vec<(String, PathBuf)>) {
    /// More fonts than any desktop has are a mistake.
    const MOST: usize = 50_000;
    let Ok(entries) = std::fs::read_dir(directory) else {
        return;
    };
    for entry in entries.flatten() {
        let path = entry.path();
        if path.is_dir() {
            if depth > 0 && files.len() < MOST {
                collect(&path, depth - 1, files);
            }
            continue;
        }
        let kind = path.extension().unwrap_or_default().to_ascii_lowercase();
        if kind == "ttf" || kind == "ttc" {
            let name = path.file_stem().unwrap_or_default().to_string_lossy();
            let name = name.to_lowercase().replace(['-', '_', ' '], "");
            files.push((name, path));
        }
    }
}

/// The first font of the list that exists with a suitable weight, and the name of its file.
fn find(
    files: &[(String, PathBuf)],
    wanted: &[&str],
    weights: std::ops::RangeInclusive<u16>,
) -> Option<(TrueType, String)> {
    for name in wanted {
        // The whole name is better than its beginning, which may belong to another style.
        let mut matching: Vec<_> = files.iter().filter(|(n, _)| n.starts_with(name)).collect();
        matching.sort_by_key(|(name, _)| name.len());
        for (file, path) in matching.into_iter().take(12) {
            let Ok(data) = std::fs::read(path).map(Arc::new) else {
                continue;
            };
            for index in 0..count_fonts(&data) {
                let font = TrueType::read(data.clone(), index);
                let is_suitable =
                    |font: &TrueType| weights.contains(&font.weight) && !font.is_slanted;
                if let Some(font) = font.filter(is_suitable) {
                    return Some((font, file.clone()));
                }
            }
        }
    }
    None
}

/// Uses the best fonts that are installed. Without any, the built-in one remains.
pub fn load_fonts() {
    let mut files = Vec::new();
    for directory in directories() {
        collect(&directory, 6, &mut files);
    }
    files.sort();
    files.dedup();
    let normal = find(&files, &NORMAL, 350..=450);
    // Titles have the same style, or are made bolder from it.
    let family = normal.as_ref().map(|(_, name)| {
        let end = ["regular", "variable", "[", "vf"].iter();
        let end = end.filter_map(|word| name.find(word)).min();
        &name[..end.unwrap_or(name.len())]
    });
    let bold = |family: &str| {
        let names = ["semibold", "medium", "bold", "bd", "b", ""];
        let names = names.map(|style| format!("{family}{style}"));
        find(&files, &names.each_ref().map(String::as_str), 500..=750)
    };
    let strong = family.and_then(bold);
    let code = find(&files, &CODE, 350..=450);
    let [normal, strong, code] = [normal, strong, code].map(|found| found.map(|(font, _)| font));
    set_fonts(Fonts {
        normal,
        strong,
        code,
    });
}
