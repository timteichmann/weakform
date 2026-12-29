//! Limits of expressions over ranges of their symbols.

use std::f64::consts::{PI, TAU};

use crate::expr::{Choice, Unary};
use crate::graph::{Instruction, Operation, power};
use crate::{Graph, NodeId, Program, Symbol, Table};

/// The smallest and the largest value.
pub type Bounds = [f64; 2];

const ALL: Bounds = [f64::NEG_INFINITY, f64::INFINITY];

fn hull(values: impl IntoIterator<Item = f64>) -> Bounds {
    let mut result = [f64::INFINITY, f64::NEG_INFINITY];
    for value in values {
        if value.is_nan() {
            return ALL;
        }
        result = [result[0].min(value), result[1].max(value)];
    }
    result
}

fn contains_zero([low, high]: Bounds) -> bool {
    low <= 0.0 && high >= 0.0
}

fn sine([low, high]: Bounds) -> Bounds {
    let width = high - low;
    if width.is_nan() || width >= TAU {
        return [-1.0, 1.0];
    }
    // Whether a point that repeats with the period is inside.
    let has = |point: f64| ((high - point) / TAU).floor() >= ((low - point) / TAU).ceil();
    let [least, most] = hull([low.sin(), high.sin()]);
    [
        if has(-0.5 * PI) { -1.0 } else { least },
        if has(0.5 * PI) { 1.0 } else { most },
    ]
}

fn raised(x: Bounds, exponent: f64) -> Bounds {
    let is_whole = exponent.fract() == 0.0;
    if (exponent < 0.0 && contains_zero(x)) || (!is_whole && x[0] < 0.0) {
        return ALL;
    }
    let ends = x.map(|x| power(x, exponent));
    let has_turn = exponent > 0.0 && contains_zero(x);
    hull(ends.into_iter().chain(has_turn.then_some(0.0)))
}

/// Factors of zero and infinity give anything, except for chains, where they give zero.
fn product(a: Bounds, b: Bounds) -> Bounds {
    hull([a[0] * b[0], a[0] * b[1], a[1] * b[0], a[1] * b[1]])
}

fn applied(function: Unary, x: Bounds) -> Bounds {
    match function {
        Unary::Sin => sine(x),
        Unary::Cos => sine(x.map(|x| x + 0.5 * PI)),
        Unary::Ln if x[0] < 0.0 => ALL,
        Unary::Abs if contains_zero(x) => [0.0, x[1].max(-x[0])],
        Unary::Exp | Unary::Ln | Unary::Abs | Unary::Sign => hull(x.map(|x| function.apply(x))),
    }
}

impl Program {
    /// Values that no output exceeds while each symbol is somewhere in its range, except for
    /// rounding errors.
    ///
    /// They are close to the smallest and largest value if the ranges are short.
    pub fn bounds(&self, inputs: &[Bounds]) -> Vec<Bounds> {
        assert_eq!(inputs.len(), self.symbols().len());
        let mut registers = vec![ALL; self.register_count];
        for &(target, instruction) in &self.instructions {
            let result = match instruction {
                Instruction::Constant(value) => [value; 2],
                Instruction::Input(index) => inputs[index],
                Instruction::Unary(function, x) => applied(function, registers[x]),
                Instruction::Table(table, order, x) => {
                    self.tables[table].bounds(registers[x], order)
                }
                Instruction::Power(x, exponent) => raised(registers[x], exponent),
                Instruction::Add(a, b) => {
                    let [a, b] = [registers[a], registers[b]];
                    [a[0] + b[0], a[1] + b[1]]
                }
                Instruction::Mul(a, b) => product(registers[a], registers[b]),
                Instruction::Choice(choice, a, b) => {
                    let [a, b] = [registers[a], registers[b]];
                    [0, 1].map(|end| match choice {
                        Choice::Larger => a[end].max(b[end]),
                        Choice::Smaller => a[end].min(b[end]),
                    })
                }
                Instruction::Chain(_, b) if registers[b] == [0.0; 2] => [0.0; 2],
                Instruction::Chain(a, b) => product(registers[a], registers[b]),
            };
            registers[target] = if result.iter().any(|value| value.is_nan()) {
                ALL
            } else {
                result
            };
        }
        let outputs = self.outputs.iter();
        outputs.map(|&register| registers[register]).collect()
    }
}

impl Table {
    /// The smallest and largest value of a derivative of the given order over a range.
    fn bounds(&self, [low, high]: Bounds, order: u8) -> Bounds {
        // Between two points, all derivatives are largest at the ends, except for the slope,
        // which may also have a turn. The values do not overshoot.
        let points = self.points();
        let first = points.partition_point(|&x| x <= low);
        let last = points.partition_point(|&x| x < high).max(first);
        let inner = points[first..last].iter();
        // Derivatives jump at the points.
        let sides = inner.flat_map(|&x| [x, x.next_down()]);
        let turns = (first.max(1)..=last.min(points.len() - 1))
            .filter(|_| order == 1)
            .filter_map(|end| self.turn_of_slope(end - 1))
            .filter(|&turn| turn > low && turn < high);
        let places = [low, high].into_iter().chain(sides).chain(turns);
        hull(places.map(|x| self.evaluate(x, order)))
    }
}

impl Graph {
    /// The largest parts of some nodes that depend on nothing but a symbol.
    ///
    /// What such parts add to the same sum counts as one of them.
    pub fn functions_of(&mut self, roots: &[NodeId], symbol: Symbol) -> Vec<NodeId> {
        #[derive(Clone, Copy, PartialEq)]
        enum Kind {
            Constant,
            Function,
            Other,
        }
        let mut kinds: Vec<Kind> = Vec::with_capacity(self.operations.len());
        for operation in &self.operations {
            let operands = operation.operands().into_iter().flatten();
            let mut kind = match operation {
                Operation::Symbol(own) if *own == symbol => Kind::Function,
                Operation::Symbol(_) => Kind::Other,
                _ => Kind::Constant,
            };
            for operand in operands {
                kind = match (kind, kinds[operand.0]) {
                    (Kind::Other, _) | (_, Kind::Other) => Kind::Other,
                    (Kind::Function, _) | (_, Kind::Function) => Kind::Function,
                    _ => Kind::Constant,
                };
            }
            kinds.push(kind);
        }
        let needed = self.mark_needed(roots);
        let mut sums: Vec<Vec<NodeId>> = Vec::new();
        for &root in roots {
            if kinds[root.0] == Kind::Function {
                sums.push(vec![root]);
            }
        }
        // Sums inside of other sums belong to them.
        let mut is_inner = vec![false; kinds.len()];
        for index in (0..kinds.len()).rev() {
            if !needed[index] || kinds[index] != Kind::Other {
                continue;
            }
            let operation = self.operations[index];
            if !matches!(operation, Operation::Add(..)) {
                let operands = operation.operands().into_iter().flatten();
                let own = operands.filter(|x| kinds[x.0] == Kind::Function);
                sums.extend(own.map(|x| vec![x]));
                continue;
            }
            if is_inner[index] && !roots.contains(&NodeId(index)) {
                continue;
            }
            let mut parts = Vec::new();
            let mut rest = vec![NodeId(index)];
            while let Some(node) = rest.pop() {
                match (kinds[node.0], self.operations[node.0]) {
                    (Kind::Function, _) => parts.push(node),
                    (Kind::Other, Operation::Add(a, b)) => {
                        is_inner[node.0] = true;
                        rest.extend([a, b]);
                    }
                    _ => {}
                }
            }
            sums.push(parts);
        }
        let sums = sums.into_iter().filter_map(|parts| {
            let mut parts = parts.into_iter();
            let first = parts.next()?;
            Some(parts.fold(first, |sum, part| self.add(sum, part)))
        });
        let mut result: Vec<NodeId> = sums.collect();
        result.sort_unstable();
        result.dedup();
        result
    }
}

#[cfg(test)]
mod tests {
    use std::sync::Arc;

    use super::*;
    use crate::{Expr, Outside};

    #[test]
    fn bounds_contain_all_values_and_get_close_to_them() {
        let x = Expr::coordinate(0);
        let points = vec![-1.0, 0.0, 0.5, 2.0, 3.0];
        let values = vec![0.0, 2.0, 2.5, -1.0, 4.0];
        let table = Arc::new(Table::smooth(points, values, Outside::Linear).unwrap());
        for expr in [
            (3.0 * &x).sin() * (-&x).exp(),
            (5.0 * &x).cos() + x.pow(2.0),
            (x.pow(3.0) - 1.0).abs().max(&(2.0 * &x)).min(&3.0.into()),
            (x.pow(2.0) + 0.1).pow(-1.5) + (x.pow(2.0) + 0.5).ln(),
            x.look_up(&table),
            x.look_up_slope(&table),
        ] {
            let mut graph = Graph::default();
            let root = graph.insert(&expr);
            let program = graph.compile(&[root]);
            let value = |x: f64| {
                let mut result = [0.0];
                program.evaluate(&[x], &mut Vec::new(), &mut result);
                result[0]
            };
            for width in [2.0, 0.3, 1e-4] {
                for start in 0..40 {
                    let low = -1.5 + 0.1 * f64::from(start);
                    let samples = (0..=200).map(|i| value(low + width * f64::from(i) / 200.0));
                    let exact = hull(samples);
                    let found = program.bounds(&[[low, low + width]])[0];
                    let rounding = 1e-12;
                    assert!(found[0] <= exact[0] + rounding && found[1] >= exact[1] - rounding);
                    if width == 1e-4 {
                        let excess = (exact[0] - found[0]).max(found[1] - exact[1]);
                        assert!(excess < 1e-2, "{found:?} {exact:?}");
                    }
                }
            }
        }
    }

    #[test]
    fn parts_that_depend_on_one_symbol_are_found() {
        let [t, x] = [Symbol::Time, Symbol::Coordinate(0)].map(Expr::symbol);
        let expr = &x * t.sin() + t.exp() + (&x * &t).cos() - t.cos() + 2.0;
        let mut graph = Graph::default();
        let root = graph.insert(&expr);
        let found = graph.functions_of(&[root], Symbol::Time);
        let mut expected = [t.sin(), t.clone(), t.exp() - t.cos()].map(|expr| graph.insert(&expr));
        expected.sort_unstable();
        assert_eq!(found, expected);
        assert!(graph.functions_of(&[root], Symbol::CellSize).is_empty());
    }
}
