//! Finding the best values of parameters.

use weakform_optimize::{Goal, Limit, Optimum, Target, Task, optimize};
use weakform_symbolic::Expr;

use crate::ModelError;
use crate::document::{Document, Entry};
use crate::formula::{Names, constant, parse, split_list};
use crate::setup::read_parameters;

type Values = Vec<(String, f64)>;

/// What the section `[optimization]` asks for.
pub struct Optimization {
    names: Vec<String>,
    /// The results that count, followed by the goal if it is a formula.
    outputs: Vec<(String, usize)>,
    /// A formula of results, its line, and whether it should be large.
    formula: Option<(String, usize, bool)>,
    /// Whether the targets have a known uncertainty.
    is_absolute: bool,
    task: Task,
}

/// The best parameters of a model.
pub struct BestParameters {
    pub parameters: Values,
    /// Standard deviations of fitted parameters, if the targets determine them.
    pub deviations: Option<Vec<f64>>,
    /// The number of times the model was solved.
    pub evaluations: usize,
    /// Whether the parameters are as accurate as the section asks for.
    pub has_converged: bool,
    /// Whether all results are within their limits.
    pub meets_limits: bool,
}

/// The optimization that a model asks for.
pub fn read_optimization(
    text: &str,
    overrides: &[(String, f64)],
) -> Result<Option<Optimization>, ModelError> {
    let document = Document::parse(text)?;
    let Some(section) = document.section("optimization") else {
        if let Some(section) = document.subsections("optimization").next() {
            let message = "the section [optimization] is missing";
            return Err(ModelError::new(section.line, message));
        }
        return Ok(None);
    };
    if let Some(sweep) = document.section("sweep") {
        let message = "[sweep] is not possible together with [optimization]";
        return Err(ModelError::new(sweep.line, message));
    }
    let given = read_parameters(&document, overrides, false)?;
    let mut names = Vec::new();
    let mut outputs: Vec<(String, usize)> = Vec::new();
    let mut output = |entry: &Entry| {
        let known = outputs.iter().position(|(name, _)| *name == entry.key);
        known.unwrap_or_else(|| {
            outputs.push((entry.key.clone(), entry.line));
            outputs.len() - 1
        })
    };
    let mut task = Task {
        start: Vec::new(),
        ranges: Vec::new(),
        goal: Goal::Minimize(0),
        limits: Vec::new(),
        first_step: 0.1,
        tolerance: 1e-3,
        evaluations: 200,
    };
    let mut targets = Vec::new();
    let mut deviations = 0;
    for part in document.subsections("optimization") {
        for entry in part.all() {
            let count = split_list(&entry.value).len();
            match part.path[1].as_str() {
                "variables" => {
                    let limits = entry.numbers(&given, 2)?;
                    if limits[0] >= limits[1] {
                        return Err(entry.error("expected the lowest and the highest value"));
                    }
                    let is_parameter = document
                        .section("parameters")
                        .is_some_and(|section| section.get(&entry.key).is_some());
                    let start = given.get(&entry.key).filter(|_| is_parameter);
                    let start = start.ok_or_else(|| entry.error("there is no such parameter"))?;
                    let start = constant(start)
                        .ok_or_else(|| entry.error("the parameter is not a constant number"))?;
                    if start < limits[0] || start > limits[1] {
                        let message = format!("the parameter starts at {start}, outside of this");
                        return Err(entry.error(message));
                    }
                    names.push(entry.key.clone());
                    task.start.push(start);
                    task.ranges.push([limits[0], limits[1]]);
                }
                "limits" => {
                    let values = entry.numbers(&given, count.clamp(1, 2))?;
                    let output = output(entry);
                    let is_upper: &[bool] = if count == 1 { &[true] } else { &[false, true] };
                    for (&value, &is_upper) in values.iter().zip(is_upper) {
                        task.limits.push(Limit {
                            output,
                            value,
                            is_upper,
                        });
                    }
                }
                "targets" => {
                    let values = entry.numbers(&given, count.clamp(1, 2))?;
                    deviations += count - 1;
                    let deviation = values.get(1).copied().unwrap_or(values[0].abs());
                    if deviation <= 0.0 {
                        let message = "needs a positive uncertainty as a second number";
                        return Err(entry.error(message));
                    }
                    targets.push(Target {
                        output: output(entry),
                        value: values[0],
                        deviation,
                    });
                }
                _ => {
                    let message = "expected [optimization.variables], [optimization.limits] or \
                                   [optimization.targets]";
                    return Err(ModelError::new(part.line, message));
                }
            }
        }
    }
    let failed = |message: &str| Err(ModelError::new(section.line, message));
    if names.is_empty() {
        return failed("the section [optimization.variables] is missing");
    }
    let formulas = [section.get("minimize"), section.get("maximize")];
    let formula = match (formulas, targets.is_empty()) {
        ([Some(entry), None], true) => Some((entry.value.clone(), entry.line, false)),
        ([None, Some(entry)], true) => Some((entry.value.clone(), entry.line, true)),
        ([None, None], false) => None,
        _ => {
            return failed(
                "needs either \"minimize\", \"maximize\" or the section [optimization.targets]",
            );
        }
    };
    if deviations != 0 && deviations != targets.len() {
        return failed("either all targets need an uncertainty or none");
    }
    task.goal = match formula {
        Some(_) => Goal::Minimize(outputs.len()),
        None => Goal::Fit(targets),
    };
    if let Some(entry) = section.get("tolerance") {
        task.tolerance = entry.positive(&given)?;
    }
    if let Some(entry) = section.get("first_step") {
        task.first_step = entry.positive(&given)?;
    }
    if let Some(entry) = section.get("solutions") {
        task.evaluations = entry.count(&given)?;
    }
    if let Some(entry) = section.unused() {
        return Err(entry.error("is not known here"));
    }
    Ok(Some(Optimization {
        names,
        outputs,
        formula,
        is_absolute: deviations > 0,
        task,
    }))
}

impl Optimization {
    /// Solves the model with different parameters until the best ones are found.
    ///
    /// `solve` computes the results for given parameters. If it fails, the search
    /// avoids these parameters, unless they are the first ones.
    pub fn run<E: From<ModelError>>(
        &self,
        mut solve: impl FnMut(&[(String, f64)]) -> Result<Values, E>,
    ) -> Result<BestParameters, E> {
        let named = |values: &[f64]| -> Values {
            let pairs = self.names.iter().cloned().zip(values.iter().copied());
            pairs.collect()
        };
        let mut failure = None;
        let mut is_first = true;
        let optimum = optimize(&self.task, |values| {
            if failure.is_some() {
                return None;
            }
            let results = match solve(&named(values)) {
                Ok(results) => results,
                Err(error) => {
                    if is_first {
                        failure = Some(error);
                    }
                    return None;
                }
            };
            is_first = false;
            match self.select(&results) {
                Ok(outputs) => Some(outputs),
                Err(error) => {
                    failure = Some(error.into());
                    None
                }
            }
        });
        if let Some(error) = failure {
            return Err(error);
        }
        let optimum: Optimum = optimum.ok_or_else(|| {
            E::from(ModelError::general(
                "a result is not a finite number at the start of the optimization",
            ))
        })?;
        let deviations = match &self.task.goal {
            Goal::Fit(targets) => optimum.deviations(targets, self.is_absolute),
            Goal::Minimize(_) => None,
        };
        Ok(BestParameters {
            parameters: named(&optimum.variables),
            deviations,
            evaluations: optimum.evaluations,
            has_converged: optimum.has_converged,
            meets_limits: optimum.violation <= 1e-3,
        })
    }

    /// The values that the optimization needs.
    fn select(&self, results: &Values) -> Result<Vec<f64>, ModelError> {
        let mut outputs = Vec::with_capacity(self.outputs.len() + 1);
        for (name, line) in &self.outputs {
            let found = results.iter().find(|(other, _)| other == name);
            let (_, value) = found.ok_or_else(|| {
                ModelError::new(*line, format!("there is no result \"{name}\" in [results]"))
            })?;
            outputs.push(*value);
        }
        if let Some((formula, line, is_maximum)) = &self.formula {
            let names: Names = results
                .iter()
                .map(|(name, value)| (name.clone(), Expr::constant(*value)))
                .collect();
            let failed = |message: String| ModelError::new(*line, message);
            let value = parse(formula, &names).map_err(failed)?;
            let value = constant(&value);
            let value = value.ok_or_else(|| failed("expected a formula of results".to_owned()))?;
            outputs.push(if *is_maximum { -value } else { value });
        }
        Ok(outputs)
    }
}
