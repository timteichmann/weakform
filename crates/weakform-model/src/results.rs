//! Numbers that are computed from a solution.

use weakform_fem::{Field, Problem, Region, State};
use weakform_mesh::{BoundaryId, Point};
use weakform_symbolic::Expr;

use crate::ModelError;
use crate::document::Entry;
use crate::formula::{constant, parse, split_list};
use crate::setup::{Setup, unknown};

/// Polynomials up to this degree are integrated exactly.
const DEGREE: usize = 5;

enum Operation {
    Largest(Vec<Region>, Expr),
    Smallest(Vec<Region>, Expr),
    Integral(Vec<Region>, Expr),
    Average(Vec<Region>, Expr),
    At(Point, Expr),
    Reaction(Vec<BoundaryId>, Field, usize),
}

/// A named result.
pub(crate) struct Quantity {
    pub name: String,
    operation: Operation,
}

/// Reads the section `[results]`, with entries like `largest = max: T`.
pub(crate) fn read_results(setup: &Setup<'_>) -> Result<Vec<Quantity>, ModelError> {
    let Some(section) = setup.document.section("results") else {
        return Ok(Vec::new());
    };
    section
        .all()
        .map(|entry| {
            Ok(Quantity {
                name: entry.key.clone(),
                operation: read_operation(setup, entry)?,
            })
        })
        .collect()
}

fn read_operation(setup: &Setup<'_>, entry: &Entry) -> Result<Operation, ModelError> {
    // Names of faces may contain any character, so the last colon counts.
    let Some((head, formula)) = entry.value.rsplit_once(':') else {
        return Err(entry.error("expected an operation like \"max: T\" or \"integral(left): T\""));
    };
    let head = head.trim();
    let (kind, arguments) = match head.split_once('(') {
        None => (head, Vec::new()),
        Some((kind, rest)) => {
            let arguments = rest
                .strip_suffix(')')
                .ok_or_else(|| entry.error("\")\" is missing"))?;
            (kind.trim(), split_list(arguments))
        }
    };
    let formula = formula.trim();
    let mesh = setup.problem.mesh();
    if kind == "reaction" {
        let boundaries = arguments
            .iter()
            .map(|name| {
                let id = mesh.boundary(name);
                id.ok_or_else(|| entry.error(unknown("boundary", name, mesh.boundary_names())))
            })
            .collect::<Result<Vec<_>, _>>()?;
        if boundaries.is_empty() {
            return Err(entry.error("expected boundaries, as in \"reaction(left): T\""));
        }
        let unknowns = &setup.unknowns;
        let Some((_, field, component)) = unknowns.iter().find(|(name, ..)| name == formula) else {
            let names: Vec<String> = unknowns.iter().map(|(name, ..)| name.clone()).collect();
            return Err(entry.error(unknown("unknown", formula, &names)));
        };
        return Ok(Operation::Reaction(boundaries, *field, *component));
    }

    let mut names = setup.names.clone();
    if kind == "at" {
        let expr = parse(formula, &names).map_err(|message| entry.error(message))?;
        let dimension = setup.problem.dimension();
        let coordinates = arguments
            .iter()
            .map(|text| parse(text, &setup.given).ok().as_ref().and_then(constant))
            .collect::<Option<Vec<f64>>>()
            .filter(|coordinates| coordinates.len() == dimension)
            .ok_or_else(|| entry.error(format!("expected {dimension} coordinates")))?;
        let position = std::array::from_fn(|i| coordinates.get(i).copied().unwrap_or(0.0));
        return Ok(Operation::At(position, expr));
    }

    // Arguments are boundaries, domains, or boundaries seen from a domain.
    let (mut boundaries, mut domains) = (Vec::new(), Vec::new());
    for name in &arguments {
        if let Some(id) = mesh.boundary(name) {
            boundaries.push(id);
        } else if let Some(id) = mesh.domain(name) {
            domains.push(id);
        } else {
            let known = [mesh.boundary_names(), mesh.domain_names()].concat();
            return Err(entry.error(unknown("boundary or domain", name, &known)));
        }
    }
    let regions: Vec<Region> = match (boundaries.as_slice(), domains.as_slice()) {
        // Quantities may jump between domains, so these are kept apart.
        ([], []) => setup
            .all_domains()
            .into_iter()
            .map(Region::Domain)
            .collect(),
        ([], domains) => domains.iter().map(|&id| Region::Domain(id)).collect(),
        (boundaries, []) => boundaries.iter().map(|&id| Region::Boundary(id)).collect(),
        (boundaries, domains) => boundaries
            .iter()
            .flat_map(|&b| domains.iter().map(move |&d| Region::Side(b, d)))
            .collect(),
    };
    if !boundaries.is_empty() {
        setup.define_normal(&mut names);
        if matches!(kind, "max" | "min") {
            return Err(entry.error(format!("{kind} is only possible in domains")));
        }
    }
    let expr = parse(formula, &names).map_err(|message| entry.error(message))?;
    match kind {
        "max" => Ok(Operation::Largest(regions, expr)),
        "min" => Ok(Operation::Smallest(regions, expr)),
        "integral" => Ok(Operation::Integral(regions, expr)),
        "average" => Ok(Operation::Average(regions, expr)),
        _ => {
            let known = "max, min, integral, average, at and reaction";
            Err(entry.error(format!(
                "there is no operation \"{kind}\"; there are {known}"
            )))
        }
    }
}

impl Quantity {
    pub fn evaluate(&self, problem: &Problem, state: &State) -> Result<f64, ModelError> {
        let failed = |message: String| ModelError::general(format!("{}: {message}", self.name));
        self.compute(problem, state)
            .map_err(|error| failed(error.to_string()))?
            .ok_or_else(|| failed("the position is outside of the model".to_owned()))
    }

    fn compute(
        &self,
        problem: &Problem,
        state: &State,
    ) -> Result<Option<f64>, weakform_fem::Error> {
        let extreme = |regions: &[Region], expr: &Expr, pick: fn(f64, f64) -> f64| {
            let mut result = f64::NAN;
            for &region in regions {
                // Points outside of the region are NaN, which is never picked.
                let values = problem.nodal_average(state, region, expr)?;
                result = values.into_iter().fold(result, pick);
            }
            Ok(result)
        };
        let integrate = |regions: &[Region], expr: &Expr| -> Result<f64, weakform_fem::Error> {
            regions
                .iter()
                .map(|&region| problem.integrate(state, region, expr, DEGREE))
                .sum()
        };
        match &self.operation {
            Operation::Largest(regions, expr) => extreme(regions, expr, f64::max).map(Some),
            Operation::Smallest(regions, expr) => extreme(regions, expr, f64::min).map(Some),
            Operation::Integral(regions, expr) => integrate(regions, expr).map(Some),
            Operation::Average(regions, expr) => {
                let size = integrate(regions, &1.0.into())?;
                Ok(Some(integrate(regions, expr)? / size))
            }
            Operation::At(position, expr) => problem.evaluate(state, expr, *position),
            Operation::Reaction(boundaries, field, component) => boundaries
                .iter()
                .map(|&id| problem.reaction(state, *field, *component, id))
                .sum::<Result<f64, _>>()
                .map(Some),
        }
    }
}
