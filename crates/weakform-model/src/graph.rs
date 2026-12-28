//! Curves of results, described by sections like `[graph.heating]`.

use std::sync::Arc;

use weakform_fem::{Problem, State};
use weakform_mesh::{DomainId, Point};
use weakform_render::{Curves, Series, Style};
use weakform_symbolic::Expr;

use crate::ModelError;
use crate::document::{Entry, Section};
use crate::far_field::FarField;
use crate::formula::{parse, split_list};
use crate::setup::{Setup, unknown};

/// Positions at which formulas are evaluated along a line.
const POINTS: usize = 400;

/// What the curves show.
enum Content {
    /// Results over time or over the parameter of a sweep, by name.
    Results(Vec<String>),
    /// Formulas along a line, for each solution.
    Line {
        ends: [Point; 2],
        formulas: Vec<(String, Expr)>,
        /// The domains in which they are evaluated if some lie at the same place.
        places: Option<Vec<DomainId>>,
        /// What the horizontal axis shows: a coordinate or the distance.
        axis: Option<usize>,
        axis_name: String,
    },
    /// The waves far away, over the angle between two axes.
    Directions {
        far: Arc<FarField>,
        axes: [usize; 2],
        axis_name: String,
    },
}

/// Results in the order in which they were computed.
#[derive(Clone, Debug, Default)]
pub struct History {
    names: Vec<String>,
    rows: Vec<(f64, Vec<f64>)>,
}

impl History {
    /// Adds the results at a time or for the value of a parameter.
    ///
    /// Results that were not there at first are left out.
    pub fn add(&mut self, at: f64, results: &[(String, f64)]) {
        if self.names.is_empty() {
            self.names = results.iter().map(|(name, _)| name.clone()).collect();
        }
        let value = |name: &String| {
            let found = results.iter().find(|(other, _)| other == name);
            found.map_or(f64::NAN, |(_, value)| *value)
        };
        self.rows.push((at, self.names.iter().map(value).collect()));
    }

    /// A table as comma-separated values.
    pub(crate) fn table(&self, first: &str) -> String {
        let mut table = first.to_owned();
        for name in &self.names {
            table.push(',');
            table.push_str(name);
        }
        table.push('\n');
        for (at, values) in &self.rows {
            table.push_str(&format!("{at:e}"));
            for value in values {
                table.push_str(&format!(",{value:e}"));
            }
            table.push('\n');
        }
        table
    }

    fn series(&self, name: &str) -> Series {
        let column = self.names.iter().position(|other| other == name);
        let points = column.map(|column| {
            let rows = self.rows.iter();
            rows.map(|(at, values)| [*at, values[column]]).collect()
        });
        Series {
            name: name.to_owned(),
            parts: points.into_iter().collect(),
        }
    }
}

/// An image with curves.
pub(crate) struct Graph {
    pub file: String,
    title: String,
    content: Content,
    range: [Option<f64>; 2],
    is_logarithmic: bool,
    size: [usize; 2],
}

/// Reads all sections `[graph.NAME]`. `results` are the names in `[results]`.
pub(crate) fn read_graphs(
    setup: &Setup<'_>,
    results: &[&str],
    is_transient: bool,
) -> Result<Vec<Graph>, ModelError> {
    let sections = setup.document.subsections("graph");
    let has_history = is_transient || setup.document.section("sweep").is_some();
    sections
        .map(|section| read_graph(setup, section, results, has_history))
        .collect()
}

fn read_graph(
    setup: &Setup<'_>,
    section: &Section,
    results: &[&str],
    has_history: bool,
) -> Result<Graph, ModelError> {
    let far = section.get("far_field");
    let (content, names) = match (section.get("results"), section.get("values"), far) {
        (None, None, Some(entry)) => {
            if let Some(entry) = section.get("line") {
                return Err(entry.error("Requires \"values\", not \"far_field\""));
            }
            if let Some(entry) = section.get("logarithmic") {
                return Err(entry.error("Decibels are logarithmic already"));
            }
            (read_directions(setup, entry)?, entry)
        }
        (Some(entry), None, None) => {
            if !has_history {
                let message = "Study with \"end\" or [sweep] required";
                return Err(entry.error(message));
            }
            if let Some(entry) = section.get("line") {
                return Err(entry.error("Requires \"values\", not \"results\""));
            }
            (Content::Results(read_names(entry, results)?), entry)
        }
        (None, Some(entry), None) => (read_line(setup, section, entry)?, entry),
        _ => {
            let message = format!(
                "[{}]: \"results\", \"values\" with \"line\", or \"far_field\" required",
                section.name()
            );
            return Err(ModelError::new(section.line, message));
        }
    };
    let count = match &content {
        Content::Results(names) => names.len(),
        Content::Line { formulas, .. } => formulas.len(),
        Content::Directions { .. } => 1,
    };
    if count > Curves::LARGEST_COUNT {
        let message = format!("Maximum number of curves: {}", Curves::LARGEST_COUNT);
        return Err(names.error(message));
    }
    let is_logarithmic = match section.get("logarithmic") {
        Some(entry) => {
            entry.switch()?;
            true
        }
        None => false,
    };
    let range = section.get("range");
    let range = range.map(|entry| {
        let limits = crate::plot::read_limits(setup, entry)?;
        if is_logarithmic && limits.iter().flatten().any(|limit| *limit <= 0.0) {
            return Err(entry.error("\"logarithmic\" requires positive values"));
        }
        Ok(limits)
    });
    Ok(Graph {
        file: crate::plot::read_file_name(section)?,
        title: match section.get("title") {
            Some(entry) => entry.value.clone(),
            None if far.is_some() => "Directivity in dB".to_owned(),
            None if count == 1 => names.value.clone(),
            None => section.path[1].replace('_', " "),
        },
        content,
        range: range.transpose()?.unwrap_or_default(),
        is_logarithmic,
        size: crate::plot::read_size(setup, section)?,
    })
}

fn read_names(entry: &Entry, results: &[&str]) -> Result<Vec<String>, ModelError> {
    let names = split_list(&entry.value).into_iter();
    names
        .map(|name| {
            // How many modes there are is not known yet.
            if results.contains(&name) || crate::is_mode_value(name) {
                Ok(name.to_owned())
            } else {
                let known: Vec<String> = results.iter().map(|&name| name.to_owned()).collect();
                Err(entry.error(unknown("result", name, &known)))
            }
        })
        .collect()
}

/// Reads the axis at which the angle is zero and the one at 90 degrees.
fn read_directions(setup: &Setup<'_>, entry: &Entry) -> Result<Content, ModelError> {
    let far = crate::far_field::require(setup, entry)?;
    let known = setup.axes();
    let names = split_list(&entry.value).into_iter();
    let axes: Option<Vec<usize>> = names
        .map(|name| known.iter().position(|other| *other == name))
        .collect();
    let axes: Option<[usize; 2]> = axes.and_then(|axes| axes.try_into().ok());
    let Some([first, second]) = axes.filter(|[first, second]| first != second) else {
        let message = format!("Two of the axes required: {}", known.join(", "));
        return Err(entry.error(message));
    };
    Ok(Content::Directions {
        far,
        axes: [first, second],
        axis_name: format!("Angle from {} to {} in °", known[first], known[second]),
    })
}

fn read_line(setup: &Setup<'_>, section: &Section, values: &Entry) -> Result<Content, ModelError> {
    let dimension = setup.problem.dimension();
    let entry = section.require("line")?;
    let numbers = entry.numbers(&setup.given, 2 * dimension)?;
    let point = |first: usize| -> Point {
        std::array::from_fn(|axis| {
            if axis < dimension {
                numbers[first + axis]
            } else {
                0.0
            }
        })
    };
    let ends = [point(0), point(dimension)];
    let changing: Vec<usize> = (0..dimension)
        .filter(|&axis| ends[0][axis] != ends[1][axis])
        .collect();
    if changing.is_empty() {
        return Err(entry.error("Line start and end are identical"));
    }
    let formulas = split_list(&values.value).into_iter().map(|text| {
        let expr = parse(text, &setup.names).map_err(|message| values.error(message))?;
        Ok((text.to_owned(), expr))
    });
    // Lines along an axis show the coordinate.
    let axis = match changing.as_slice() {
        &[axis] => Some(axis),
        _ => None,
    };
    let formulas: Vec<(String, Expr)> = formulas.collect::<Result<_, ModelError>>()?;
    let values: Vec<Expr> = formulas.iter().map(|(_, value)| value.clone()).collect();
    Ok(Content::Line {
        ends,
        places: setup.gas_mesh.places(&setup.problem, &values),
        formulas,
        axis,
        axis_name: axis
            .map_or("distance", |axis| setup.axes()[axis])
            .to_owned(),
    })
}

impl Graph {
    /// Whether the graph shows results of the whole study.
    pub fn is_history(&self) -> bool {
        matches!(self.content, Content::Results(_))
    }

    /// Results over time or over a parameter, if the graph is meant for them.
    pub fn history(&self, history: &History, axis: &str) -> Option<Curves> {
        let Content::Results(names) = &self.content else {
            return None;
        };
        let series = names.iter().map(|name| history.series(name)).collect();
        Some(self.curves(series, axis))
    }

    /// The values along a line or over angles, if the graph is meant for them.
    pub fn line(
        &self,
        problem: &Problem,
        state: &State,
    ) -> Result<Option<Curves>, weakform_fem::Error> {
        if let Content::Directions {
            far,
            axes: [first, second],
            axis_name,
        } = &self.content
        {
            let angles = 0..=360;
            let directions = angles.clone().map(|angle| {
                let (sin, cos) = f64::from(angle).to_radians().sin_cos();
                let mut direction = [0.0; 3];
                direction[*first] = cos;
                direction[*second] = sin;
                direction
            });
            let values = far.decibels(problem, state, &directions.collect::<Vec<_>>())?;
            let mut parts = vec![Vec::new()];
            for (angle, value) in angles.zip(values) {
                match value {
                    Some(value) => parts
                        .last_mut()
                        .expect("there is always one")
                        .push([f64::from(angle), value]),
                    None => parts.push(Vec::new()),
                }
            }
            parts.retain(|part| !part.is_empty());
            let name = "directivity".to_owned();
            return Ok(Some(self.curves(vec![Series { name, parts }], axis_name)));
        }
        let Content::Line {
            ends,
            formulas,
            places,
            axis,
            axis_name,
        } = &self.content
        else {
            return Ok(None);
        };
        let fractions = (0..=POINTS).map(|i| i as f64 / POINTS as f64);
        let positions: Vec<Point> = fractions
            .map(|x| std::array::from_fn(|i| ends[0][i] + x * (ends[1][i] - ends[0][i])))
            .collect();
        let exprs: Vec<Expr> = formulas.iter().map(|(_, expr)| expr.clone()).collect();
        let values = problem.evaluate_in(places.as_deref(), state, &exprs, &positions)?;
        let along = |position: &Point| match axis {
            Some(axis) => position[*axis],
            None => {
                let squares = (0..3).map(|i| (position[i] - ends[0][i]).powi(2));
                squares.sum::<f64>().sqrt()
            }
        };
        let series = formulas.iter().enumerate().map(|(index, (name, _))| {
            let mut parts = vec![Vec::new()];
            for (position, values) in positions.iter().zip(&values) {
                match values {
                    Some(values) => parts
                        .last_mut()
                        .expect("there is always one")
                        .push([along(position), values[index]]),
                    // The line leaves the model.
                    None => parts.push(Vec::new()),
                }
            }
            parts.retain(|part| !part.is_empty());
            Series {
                name: name.clone(),
                parts,
            }
        });
        Ok(Some(self.curves(series.collect(), axis_name)))
    }

    fn curves(&self, series: Vec<Series>, axis: &str) -> Curves {
        Curves {
            title: self.title.clone(),
            series,
            axis: axis.to_owned(),
            range: self.range,
            is_logarithmic: self.is_logarithmic,
            size: self.size,
            scale: 1.0,
            style: Style::default(),
        }
    }
}
