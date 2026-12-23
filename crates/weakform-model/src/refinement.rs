//! Meshes that are refined where a first solution is not accurate.

use weakform_fem::{Error, Problem, State};

use crate::ModelError;
use crate::document::Section;
use crate::formula::split_list;
use crate::setup::{MainField, Setup, unknown};

/// How the mesh is refined.
#[derive(Clone)]
pub(crate) struct Refinement {
    /// Number of times.
    pub steps: usize,
    /// The part of the squared error that the refined cells have together.
    fraction: f64,
    /// No refinement takes place beyond this number of cells.
    pub limit: usize,
    /// The relative error that is accurate enough.
    pub tolerance: f64,
    fields: Vec<MainField>,
    is_transient: bool,
}

/// The errors of a solution, relative to its size.
pub(crate) struct Errors {
    /// Squares in each cell.
    pub squares: Vec<f64>,
}

impl Errors {
    pub fn total(&self) -> f64 {
        self.squares.iter().sum::<f64>().sqrt()
    }
}

pub(crate) fn read_refinement(
    setup: &mut Setup<'_>,
    section: &Section,
    is_transient: bool,
) -> Result<Refinement, ModelError> {
    let names = &setup.given;
    let mut refinement = Refinement {
        steps: section.require("steps")?.count(names)?,
        fraction: 0.5,
        limit: if is_transient { 50_000 } else { 200_000 },
        tolerance: 0.0,
        fields: Vec::new(),
        is_transient,
    };
    if is_transient {
        // Without it, the mesh would be as fine as possible at all times.
        section.require("tolerance")?;
    }
    if let Some(entry) = section.get("fraction") {
        if is_transient {
            return Err(entry.error("has no effect in studies with an \"end\""));
        }
        refinement.fraction = entry.positive(names)?;
        if refinement.fraction > 1.0 {
            return Err(entry.error("must not be larger than 1"));
        }
    }
    if let Some(entry) = section.get("cells") {
        refinement.limit = entry.count(names)?;
    }
    if let Some(entry) = section.get("tolerance") {
        refinement.tolerance = entry.positive(names)?;
    }
    let mut known: Vec<String> = Vec::new();
    for field in &setup.main_fields {
        if !known.contains(&field.physics) {
            known.push(field.physics.clone());
        }
    }
    let selected = match section.get("physics") {
        None => known,
        Some(entry) => split_list(&entry.value)
            .into_iter()
            .map(|name| {
                let name = name.to_owned();
                if known.contains(&name) {
                    Ok(name)
                } else {
                    Err(entry.error(unknown("physics", &name, &known)))
                }
            })
            .collect::<Result<_, _>>()?,
    };
    let fields = std::mem::take(&mut setup.main_fields).into_iter();
    refinement.fields = fields
        .filter(|field| selected.contains(&field.physics))
        .collect();
    Ok(refinement)
}

impl Refinement {
    /// Estimates the errors of solutions that count equally. Each one is given by
    /// states whose errors count together.
    pub fn estimate(&self, problem: &Problem, solutions: &[Vec<State>]) -> Result<Errors, Error> {
        self.estimate_with(problem, solutions, &mut Vec::new())
    }

    /// Like [`Refinement::estimate`], but relative to the largest size of each field so
    /// far, which `largest` holds.
    pub fn estimate_with(
        &self,
        problem: &Problem,
        solutions: &[Vec<State>],
        largest: &mut Vec<f64>,
    ) -> Result<Errors, Error> {
        largest.resize(self.fields.len(), 0.0);
        let mut squares = vec![0.0; problem.mesh().cell_count()];
        for states in solutions {
            for (field, largest) in self.fields.iter().zip(&mut *largest) {
                let mut parts = Vec::new();
                for state in states {
                    for &part in &field.parts {
                        parts.push(problem.estimate_error(state, part, field.measure)?);
                    }
                }
                let scale: f64 = parts.iter().map(|part| part.scale).sum();
                let scale = if self.is_transient {
                    *largest = scale.max(*largest);
                    *largest
                } else {
                    scale
                };
                if scale == 0.0 {
                    continue;
                }
                for part in &parts {
                    for (sum, square) in squares.iter_mut().zip(&part.squares) {
                        *sum += square / scale;
                    }
                }
            }
        }
        Ok(Errors { squares })
    }

    /// The cells to refine, or `None` if the mesh is good enough or too large.
    pub fn cells(&self, errors: &Errors) -> Option<Vec<usize>> {
        let squares = &errors.squares;
        if errors.total() <= self.tolerance || squares.len() >= self.limit {
            return None;
        }
        let mut order: Vec<usize> = (0..squares.len()).collect();
        order.sort_by(|&a, &b| squares[b].total_cmp(&squares[a]));
        let wanted = self.fraction * squares.iter().sum::<f64>();
        let mut sum = 0.0;
        let count = order.iter().take_while(|&&cell| {
            let is_needed = sum < wanted;
            sum += squares[cell];
            is_needed
        });
        let count = count.count();
        order.truncate(count);
        Some(order)
    }
}
