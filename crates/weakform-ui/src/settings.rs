//! What the program remembers for the next time.

use std::path::{Path, PathBuf};

/// Number of files that are remembered.
const RECENT: usize = 6;

/// The file for the settings of the user, which has lines with a name and a value.
fn path() -> Option<PathBuf> {
    let directory = std::env::var_os("XDG_CONFIG_HOME").map(PathBuf::from);
    let directory = directory
        .filter(|path| path.is_absolute())
        .or_else(|| Some(std::env::home_dir()?.join(".config")))?;
    Some(directory.join("weakform").join("settings"))
}

fn read() -> String {
    let text = path().and_then(|path| std::fs::read_to_string(path).ok());
    text.unwrap_or_default()
}

fn values<'a>(text: &'a str, name: &'a str) -> impl Iterator<Item = &'a str> {
    let pairs = text.lines().filter_map(|line| line.split_once('='));
    let pairs = pairs.filter(move |(key, _)| key.trim() == name);
    pairs.map(|(_, value)| value.trim())
}

/// The text with other values for a name.
fn with_values(text: &str, name: &str, values: &[String]) -> String {
    let is_other = |line: &&str| {
        let key = line.split('=').next().unwrap_or("");
        key.trim() != name
    };
    let others = text.lines().filter(is_other).map(str::to_owned);
    let lines = others.chain(values.iter().map(|value| format!("{name} = {value}")));
    lines.map(|line| line + "\n").collect()
}

fn remember(name: &str, values: &[String]) {
    if let Some(path) = path() {
        // The program also works without remembering anything.
        let _ = path.parent().map(std::fs::create_dir_all);
        let _ = std::fs::write(path, with_values(&read(), name, values));
    }
}

/// Whether the dark colors were chosen the last time.
pub fn is_dark() -> bool {
    values(&read(), "theme").any(|value| value == "dark")
}

pub fn remember_theme(is_dark: bool) {
    let name = if is_dark { "dark" } else { "light" };
    remember("theme", &[name.to_owned()]);
}

/// Files that were open, the last one first.
pub fn recent() -> Vec<PathBuf> {
    values(&read(), "recent").map(PathBuf::from).collect()
}

pub fn remember_file(path: &Path) {
    let text = path.display().to_string();
    // Such a name would not come back.
    if text.contains('\n') || text.trim() != text {
        return;
    }
    let known = recent().into_iter().map(|path| path.display().to_string());
    let others = known.filter(|known| *known != text);
    let files: Vec<String> = std::iter::once(text.clone())
        .chain(others)
        .take(RECENT)
        .collect();
    remember("recent", &files);
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn values_are_replaced_and_others_stay() {
        let text = "theme = dark\nrecent = /a = b\nrecent = /c\n";
        let found: Vec<&str> = values(text, "recent").collect();
        assert_eq!(found, ["/a = b", "/c"]);
        let changed = with_values(text, "recent", &["/d".to_owned()]);
        assert_eq!(changed, "theme = dark\nrecent = /d\n");
    }
}
