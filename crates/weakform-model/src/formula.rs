//! Formulas as they are written in model files.

use std::collections::{HashMap, hash_map};
use std::ops::{Deref, DerefMut};

use weakform_symbolic::{Expr, Symbol};

use crate::ModelError;
use crate::document::Entry;
use crate::functions::argument;
use crate::inner::Inners;

/// Named quantities that formulas can refer to.
#[derive(Clone, Debug, Default)]
pub(crate) struct Names {
    all: HashMap<String, Expr>,
    /// Coordinates besides those in space.
    pub inner: Inners,
}

impl Names {
    pub fn new() -> Self {
        Names::default()
    }
}

impl Deref for Names {
    type Target = HashMap<String, Expr>;

    fn deref(&self) -> &Self::Target {
        &self.all
    }
}

impl DerefMut for Names {
    fn deref_mut(&mut self) -> &mut Self::Target {
        &mut self.all
    }
}

impl IntoIterator for Names {
    type Item = (String, Expr);
    type IntoIter = hash_map::IntoIter<String, Expr>;

    fn into_iter(self) -> Self::IntoIter {
        self.all.into_iter()
    }
}

impl<'a> IntoIterator for &'a Names {
    type Item = (&'a String, &'a Expr);
    type IntoIter = hash_map::Iter<'a, String, Expr>;

    fn into_iter(self) -> Self::IntoIter {
        self.all.iter()
    }
}

impl<'a> IntoIterator for &'a mut Names {
    type Item = (&'a String, &'a mut Expr);
    type IntoIter = hash_map::IterMut<'a, String, Expr>;

    fn into_iter(self) -> Self::IntoIter {
        self.all.iter_mut()
    }
}

impl FromIterator<(String, Expr)> for Names {
    fn from_iter<I: IntoIterator<Item = (String, Expr)>>(all: I) -> Self {
        Names {
            all: all.into_iter().collect(),
            inner: Inners::default(),
        }
    }
}

/// The key under which a function of the user is stored among the names.
pub(crate) fn function_key(name: &str, count: usize) -> String {
    format!("{name}({count}")
}

/// Bounds recursion so that nested parentheses cannot overflow the stack.
const MAX_DEPTH: usize = 100;

struct Parser<'a> {
    text: &'a str,
    position: usize,
    names: &'a Names,
    depth: usize,
}

/// Parses a formula with operators `+ - * / ^`, functions, and names.
///
/// The result does not depend on an inner coordinate.
pub(crate) fn parse(text: &str, names: &Names) -> Result<Expr, String> {
    let result = parse_inside(text, names)?;
    names.check_places(&result)?;
    Ok(result)
}

/// Parses a formula that may depend on an inner coordinate.
fn parse_inside(text: &str, names: &Names) -> Result<Expr, String> {
    let mut parser = Parser {
        text,
        position: 0,
        names,
        depth: 0,
    };
    let result = parser.sum()?;
    match parser.peek() {
        None => Ok(result),
        Some(c) => Err(format!("Unexpected \"{c}\" in \"{text}\"")),
    }
}

/// Splits a list at commas that are not inside parentheses.
pub(crate) fn split_list(text: &str) -> Vec<&str> {
    let mut depth = 0;
    let mut start = 0;
    let mut parts = Vec::new();
    for (index, c) in text.char_indices() {
        match c {
            '(' => depth += 1,
            ')' => depth -= 1,
            ',' if depth == 0 => {
                parts.push(text[start..index].trim());
                start = index + 1;
            }
            _ => {}
        }
    }
    parts.push(text[start..].trim());
    parts
}

impl Entry {
    pub fn error(&self, message: impl std::fmt::Display) -> ModelError {
        ModelError::new(self.line, format!("{}: {message}", self.key))
    }

    pub fn formula(&self, names: &Names) -> Result<Expr, ModelError> {
        parse(&self.value, names).map_err(|message| self.error(message))
    }

    /// Parses a list of `count` formulas separated by commas.
    pub fn formulas(&self, names: &Names, count: usize) -> Result<Vec<Expr>, ModelError> {
        let parts = split_list(&self.value);
        if parts.len() != count {
            return Err(self.error(format!("{count} comma-separated values required")));
        }
        parts
            .into_iter()
            .map(|part| parse(part, names).map_err(|message| self.error(message)))
            .collect()
    }

    /// Parses a list of formulas that may depend on an inner coordinate.
    pub fn inner_formulas(&self, names: &Names, count: usize) -> Result<Vec<Expr>, ModelError> {
        let parts = split_list(&self.value);
        if parts.len() != count {
            return Err(self.error(format!("{count} comma-separated values required")));
        }
        let parse = |part| parse_inside(part, names).map_err(|message| self.error(message));
        parts.into_iter().map(parse).collect()
    }

    /// Evaluates a formula that may only contain constants.
    pub fn number(&self, names: &Names) -> Result<f64, ModelError> {
        constant(&self.formula(names)?).ok_or_else(|| self.error("Constant number required"))
    }

    pub fn numbers(&self, names: &Names, count: usize) -> Result<Vec<f64>, ModelError> {
        self.formulas(names, count)?
            .iter()
            .map(|e| constant(e).ok_or_else(|| self.error("Constant numbers required")))
            .collect()
    }

    pub fn positive(&self, names: &Names) -> Result<f64, ModelError> {
        match self.number(names)? {
            value if value > 0.0 => Ok(value),
            _ => Err(self.error("Positive value required")),
        }
    }

    /// Parses a positive whole number.
    pub fn count(&self, names: &Names) -> Result<usize, ModelError> {
        let value = self.positive(names)?;
        if value.fract() == 0.0 && value < 1e6 {
            Ok(value as usize)
        } else {
            Err(self.error("Positive integer required"))
        }
    }

    /// Checks that a switch has no value.
    pub fn switch(&self) -> Result<(), ModelError> {
        if self.value.is_empty() {
            Ok(())
        } else {
            Err(self.error("No value allowed"))
        }
    }
}

/// The finite value of an expression that does not depend on anything.
pub(crate) fn constant(expr: &Expr) -> Option<f64> {
    independent_value(expr).filter(|value| value.is_finite())
}

/// The value of an expression that does not depend on anything, which may be no number.
pub(crate) fn independent_value(expr: &Expr) -> Option<f64> {
    let mut graph = weakform_symbolic::Graph::default();
    let root = graph.insert(expr);
    let program = graph.compile(&[root]);
    if !program.symbols().is_empty() {
        return None;
    }
    let mut value = [0.0];
    program.evaluate(&[], &mut Vec::new(), &mut value);
    Some(value[0])
}

impl Parser<'_> {
    fn peek(&mut self) -> Option<char> {
        let rest = &self.text[self.position..];
        let trimmed = rest.trim_start();
        self.position += rest.len() - trimmed.len();
        trimmed.chars().next()
    }

    fn accept(&mut self, c: char) -> bool {
        let found = self.peek() == Some(c);
        if found {
            self.position += c.len_utf8();
        }
        found
    }

    fn sum(&mut self) -> Result<Expr, String> {
        self.depth += 1;
        if self.depth > MAX_DEPTH {
            return Err("Expression nested too deeply".to_owned());
        }
        let mut result = self.product()?;
        loop {
            if self.accept('+') {
                result = result + self.product()?;
            } else if self.accept('-') {
                result = result - self.product()?;
            } else {
                self.depth -= 1;
                return Ok(result);
            }
        }
    }

    fn product(&mut self) -> Result<Expr, String> {
        let mut result = self.signed()?;
        loop {
            if self.accept('*') {
                result = result * self.signed()?;
            } else if self.accept('/') {
                result = result / self.signed()?;
            } else {
                return Ok(result);
            }
        }
    }

    /// A sign applies to the whole power: `-x^2` is `-(x^2)`.
    fn signed(&mut self) -> Result<Expr, String> {
        let mut negative = false;
        loop {
            if self.accept('-') {
                negative = !negative;
            } else if !self.accept('+') {
                let value = self.power()?;
                return Ok(if negative { -value } else { value });
            }
        }
    }

    fn power(&mut self) -> Result<Expr, String> {
        let base = self.atom()?;
        if !self.accept('^') {
            return Ok(base);
        }
        self.depth += 1;
        if self.depth > MAX_DEPTH {
            return Err("Expression nested too deeply".to_owned());
        }
        // Powers are evaluated from right to left.
        let exponent = self.signed()?;
        self.depth -= 1;
        Ok(match constant(&exponent) {
            Some(exponent) => base.pow(exponent),
            None => (exponent * base.ln()).exp(),
        })
    }

    fn atom(&mut self) -> Result<Expr, String> {
        match self.peek() {
            Some('(') => {
                self.position += 1;
                let value = self.sum()?;
                self.close()?;
                Ok(value)
            }
            Some(c) if c.is_ascii_digit() || c == '.' => self.number(),
            Some(c) if c.is_alphabetic() || c == '_' => self.named(),
            Some(c) => Err(format!("Unexpected \"{c}\" in \"{}\"", self.text)),
            None => Err(if self.text.is_empty() {
                "Value missing".to_owned()
            } else {
                format!("Incomplete expression: \"{}\"", self.text)
            }),
        }
    }

    fn close(&mut self) -> Result<(), String> {
        if self.accept(')') {
            Ok(())
        } else {
            Err(format!("\")\" missing in \"{}\"", self.text))
        }
    }

    fn number(&mut self) -> Result<Expr, String> {
        let bytes = self.text.as_bytes();
        let start = self.position;
        let mut end = start;
        while end < bytes.len() {
            let c = bytes[end];
            let is_exponent_sign =
                matches!(c, b'+' | b'-') && end > start && matches!(bytes[end - 1], b'e' | b'E');
            if c.is_ascii_digit() || matches!(c, b'.' | b'e' | b'E') || is_exponent_sign {
                end += 1;
            } else {
                break;
            }
        }
        self.position = end;
        let text = &self.text[start..end];
        text.parse::<f64>()
            .map(Expr::constant)
            .map_err(|_| format!("Invalid number: \"{text}\""))
    }

    fn named(&mut self) -> Result<Expr, String> {
        let rest = &self.text[self.position..];
        let length = rest
            .find(|c: char| !c.is_alphanumeric() && c != '_')
            .unwrap_or(rest.len());
        let name = &rest[..length];
        self.position += length;
        if !self.accept('(') {
            return match name {
                "pi" => Ok(std::f64::consts::PI.into()),
                _ => self
                    .names
                    .get(name)
                    .cloned()
                    .ok_or_else(|| format!("Unknown variable \"{name}\"")),
            };
        }
        let mut arguments = vec![self.sum()?];
        while self.accept(',') {
            arguments.push(self.sum()?);
        }
        self.close()?;
        if let Some(function) = self.names.get(&function_key(name, arguments.len())) {
            return Ok(function.substitute(&|symbol| {
                let index = (0..arguments.len()).find(|&index| argument(index) == symbol);
                index.map(|index| arguments[index].clone())
            }));
        }
        if let Some(result) = self.names.inner.call(name, &arguments) {
            return result;
        }
        let [x, others @ ..] = arguments.as_slice() else {
            return Err(format!("Function {name}: argument missing"));
        };
        match (name, others) {
            ("sin", []) => Ok(x.sin()),
            ("cos", []) => Ok(x.cos()),
            ("tan", []) => Ok(x.sin() / x.cos()),
            ("tanh", []) => Ok(2.0 * (2.0 * x).logistic() - 1.0),
            ("exp", []) => Ok(x.exp()),
            ("log", []) => Ok(x.ln()),
            ("sqrt", []) => Ok(x.sqrt()),
            ("abs", []) => Ok(x.abs()),
            ("min", [y]) => Ok(x.min(y)),
            ("max", [y]) => Ok(x.max(y)),
            // Rises from 0 to 1 around zero, over a distance given by the second value.
            ("step", [width]) => Ok((4.0 * x / width).logistic()),
            ("derivative", [by]) => derivative(x, by),
            _ => Err(format!(
                "Function {name}: no version with {} arguments",
                arguments.len()
            )),
        }
    }
}

/// The derivative of a known formula by a coordinate or the time.
fn derivative(value: &Expr, by: &Expr) -> Result<Expr, String> {
    let symbols = |expr: &Expr| {
        let found = std::cell::RefCell::new(Vec::new());
        expr.substitute(&|symbol| {
            found.borrow_mut().push(symbol);
            None
        });
        found.into_inner()
    };
    let is_known = |symbol: &Symbol| matches!(symbol, Symbol::Coordinate(_) | Symbol::Time);
    let is_plain = |symbol| {
        let start = by.substitute(&|_| Some(0.0.into()));
        constant(&start) == Some(0.0) && constant(&by.derivative(symbol)) == Some(1.0)
    };
    let symbol = match symbols(by).as_slice() {
        &[symbol] if is_known(&symbol) && is_plain(symbol) => symbol,
        _ => return Err("Derivative variable: coordinate or t required".to_owned()),
    };
    if !symbols(value).iter().all(is_known) {
        // Its dependence on the place is not part of the formula.
        return Err("Derivative of unknowns not supported".to_owned());
    }
    Ok(value.derivative(symbol))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn value(text: &str) -> Result<f64, String> {
        let names = Names::from_iter([("a".to_owned(), Expr::constant(3.0))]);
        parse(text, &names).map(|e| constant(&e).unwrap())
    }

    #[test]
    fn precedence_and_functions() {
        for (text, expected) in [
            ("1 + 2*a^2", 19.0),
            ("-2^2", -4.0),
            ("2^3^2", 512.0),
            ("2^-1", 0.5),
            ("8/2/2", 2.0),
            ("1 - 2 - 3", -4.0),
            ("1.5e-3*1E3", 1.5),
            ("max(1, min(a, 2))", 2.0),
            ("2*(a - 1) + sqrt(16)", 8.0),
            ("cos(pi)", -1.0),
            ("a^a", 27.0),
        ] {
            let result = value(text).unwrap();
            assert!((result - expected).abs() < 1e-12, "{text}: {result}");
        }
    }

    #[test]
    fn derivatives_of_formulas() {
        let names = Names::from_iter([
            ("x".to_owned(), Expr::coordinate(0)),
            ("t".to_owned(), Expr::symbol(Symbol::Time)),
        ]);
        let value = |text: &str| {
            let at = |symbol| match symbol {
                Symbol::Time => Some(3.0.into()),
                _ => Some(2.0.into()),
            };
            parse(text, &names).map(|e| constant(&e.substitute(&at)).unwrap())
        };
        assert_eq!(value("derivative(t*x^3, x)"), Ok(36.0));
        assert_eq!(value("derivative(derivative(t^2*x, t), x)"), Ok(6.0));
        assert!(value("derivative(x, 2*x)").is_err());
        assert!(value("derivative(x, 1)").is_err());
    }

    #[test]
    fn mistakes_are_reported() {
        let nested = "(".repeat(100_000);
        for text in [
            "",
            "1 +",
            "2 3",
            "(1",
            "b",
            "sin()",
            "sin(1, 2)",
            "1..2",
            "%",
            &nested,
        ] {
            assert!(value(text).is_err(), "{text}");
        }
        assert_eq!(value("b + 1").unwrap_err(), "Unknown variable \"b\"");
    }

    #[test]
    fn lists_respect_parentheses() {
        assert_eq!(split_list("max(1, 2), 3"), ["max(1, 2)", "3"]);
    }
}
