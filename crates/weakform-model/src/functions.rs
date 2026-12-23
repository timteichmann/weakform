//! Functions of the user: `[functions]` with formulas, and tables such as `[table.NAME]`.

use std::path::Path;
use std::sync::Arc;

use weakform_symbolic::{Expr, Outside, Symbol, Table};

use crate::ModelError;
use crate::document::{Document, Entry, Section};
use crate::formula::{Names, constant, function_key, parse, split_list};
use crate::setup::is_name;

/// Stands for an argument until a formula calls the function. There are no more than
/// three coordinates, so these are never used otherwise.
pub(crate) fn argument(index: usize) -> Symbol {
    Symbol::Coordinate(1000 + index)
}

/// Adds all functions to the names that formulas may use.
pub(crate) fn define_functions(
    document: &Document,
    names: &mut Names,
    directory: &Path,
) -> Result<(), ModelError> {
    for section in document.subsections("table") {
        let name = &section.path[1];
        if !is_name(name) {
            let message = format!("\"{name}\" cannot be the name of a function");
            return Err(ModelError::new(section.line, message));
        }
        let table = Arc::new(read_table(section, names, directory)?);
        let value = Expr::symbol(argument(0)).look_up(&table);
        names.insert(function_key(name, 1), value);
    }
    let Some(section) = document.section("functions") else {
        return Ok(());
    };
    for entry in section.all() {
        let wrong = || entry.error("expected a function such as k(T) on the left");
        let (name, rest) = entry.key.split_once('(').ok_or_else(wrong)?;
        let arguments = rest.strip_suffix(')').ok_or_else(wrong)?;
        let arguments = split_list(arguments);
        if !is_name(name.trim()) || !arguments.iter().all(|name| is_name(name)) {
            return Err(wrong());
        }
        let mut inside = names.clone();
        for (index, argument_name) in arguments.iter().enumerate() {
            let value = Expr::symbol(argument(index));
            inside.insert((*argument_name).to_owned(), value);
        }
        let value = parse(&entry.value, &inside).map_err(|message| entry.error(message))?;
        let key = function_key(name.trim(), arguments.len());
        if names.insert(key, value).is_some() {
            return Err(entry.error("this function exists already"));
        }
    }
    Ok(())
}

fn read_table(section: &Section, names: &Names, directory: &Path) -> Result<Table, ModelError> {
    let (x, y) = match section.get("file") {
        Some(entry) => read_columns(section, entry, directory)?,
        None => {
            let list = |key| {
                let entry = section.require(key)?;
                let parts = split_list(&entry.value).into_iter().map(|part| {
                    let value = parse(part, names).map_err(|message| entry.error(message))?;
                    constant(&value).ok_or_else(|| entry.error("expected constant numbers"))
                });
                parts.collect::<Result<Vec<f64>, _>>()
            };
            (list("x")?, list("y")?)
        }
    };
    let outside = match section.get("outside") {
        None => Outside::Constant,
        Some(entry) => match entry.value.as_str() {
            "constant" => Outside::Constant,
            "linear" => Outside::Linear,
            _ => return Err(entry.error("must be \"constant\" or \"linear\"")),
        },
    };
    let create = match section.get("interpolation") {
        None => Table::smooth,
        Some(entry) => match entry.value.as_str() {
            "smooth" => Table::smooth,
            "linear" => Table::linear,
            _ => return Err(entry.error("must be \"smooth\" or \"linear\"")),
        },
    };
    create(x, y, outside).map_err(|message| ModelError::new(section.line, message))
}

/// Reads two columns of a file. Lines that do not start with a number are skipped.
fn read_columns(
    section: &Section,
    entry: &Entry,
    directory: &Path,
) -> Result<(Vec<f64>, Vec<f64>), ModelError> {
    let columns = match section.get("columns") {
        None => [1, 2],
        Some(entry) => {
            let columns = entry.numbers(&Names::new(), 2)?;
            if columns.iter().any(|&c| c < 1.0 || c.fract() != 0.0) {
                return Err(entry.error("must be positive whole numbers"));
            }
            [columns[0] as usize, columns[1] as usize]
        }
    };
    let path = directory.join(&entry.value);
    let text = std::fs::read_to_string(&path)
        .map_err(|error| entry.error(format!("{}: {error}", path.display())))?;
    let (mut x, mut y) = (Vec::new(), Vec::new());
    for (index, line) in text.lines().enumerate() {
        let separators = |c: char| c == ',' || c == ';' || c == '\t';
        let line = line.trim();
        let parts: Vec<&str> = if line.contains(separators) {
            line.split(separators).map(str::trim).collect()
        } else {
            line.split_whitespace().collect()
        };
        if parts
            .first()
            .is_none_or(|part| part.parse::<f64>().is_err())
        {
            continue;
        }
        let [a, b] = columns.map(|column| parts.get(column - 1)?.parse::<f64>().ok());
        let (Some(a), Some(b)) = (a, b) else {
            let message = format!("{}: line {} is not complete", path.display(), index + 1);
            return Err(entry.error(message));
        };
        x.push(a);
        y.push(b);
    }
    Ok((x, y))
}
