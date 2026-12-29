//! The real and the imaginary part of formulas.

use crate::expr::Unary;
use crate::graph::{Graph, NodeId, Operation};
use crate::{Expr, Symbol};

/// Whole powers above this are found with roots and angles.
const LARGEST_POWER: f64 = 64.0;

/// Both parts of a node.
type Parts = [NodeId; 2];

impl Expr {
    /// The imaginary unit, which only [`Expr::complex_parts`] gives a meaning.
    pub fn imaginary_unit() -> Self {
        Expr::symbol(Symbol::ImaginaryUnit)
    }

    /// Splits a formula into its real and its imaginary part.
    ///
    /// `parts` gives those of symbols; all others except the imaginary unit are real. Roots
    /// have a positive real part. `None` if there is a function that has no value for complex
    /// numbers here, such as the larger one of two.
    pub fn complex_parts(&self, parts: &dyn Fn(Symbol) -> Option<[Expr; 2]>) -> Option<[Expr; 2]> {
        let mut source = Graph::default();
        let root = source.insert(self);
        let needed = source.mark_needed(&[root]);
        let mut graph = Graph::default();
        graph.tables.clone_from(&source.tables);
        let zero = graph.constant(0.0);
        let mut split: Vec<Parts> = vec![[zero; 2]; root.0 + 1];
        for index in (0..=root.0).filter(|&index| needed[index]) {
            split[index] = graph.split(source.operations[index], &split, parts)?;
        }
        Some(split[root.0].map(|part| graph.expression(part)))
    }

    /// Whether a symbol occurs in the formula.
    pub fn contains(&self, symbol: Symbol) -> bool {
        let mut graph = Graph::default();
        let root = graph.insert(self);
        graph.compile(&[root]).symbols().contains(&symbol)
    }
}

impl Graph {
    fn split(
        &mut self,
        operation: Operation,
        split: &[Parts],
        parts: &dyn Fn(Symbol) -> Option<[Expr; 2]>,
    ) -> Option<Parts> {
        let zero = self.constant(0.0);
        let one = self.constant(1.0);
        let get = |id: NodeId| split[id.0];
        let operands = operation.operands().into_iter().flatten();
        let is_real = operands.clone().all(|id| get(id)[1] == zero);
        Some(match operation {
            Operation::Symbol(Symbol::ImaginaryUnit) => [zero, one],
            Operation::Symbol(symbol) => match parts(symbol) {
                Some(parts) => parts.map(|part| self.insert(&part)),
                None => [self.intern(operation), zero],
            },
            Operation::Constant(_) => [self.intern(operation), zero],
            Operation::Add(a, b) => {
                let (a, b) = (get(a), get(b));
                [self.add(a[0], b[0]), self.add(a[1], b[1])]
            }
            Operation::Mul(a, b) => self.product(get(a), get(b)),
            Operation::Chain(a, b) => {
                let (a, b) = (get(a), get(b));
                let products = [(0, 0), (1, 1), (0, 1), (1, 0)];
                let [first, second, third, fourth] = products.map(|(i, j)| self.chain(a[i], b[j]));
                let second = self.negative(second);
                [self.add(first, second), self.add(third, fourth)]
            }
            Operation::Unary(function, x) if is_real => [self.unary(function, get(x)[0]), zero],
            Operation::Table(table, order, x) if is_real => {
                [self.look_up(table, order, get(x)[0]), zero]
            }
            Operation::Choice(choice, a, b) if is_real => {
                [self.choose(choice, get(a)[0], get(b)[0]), zero]
            }
            Operation::Power(x, bits) => {
                let exponent = f64::from_bits(bits);
                match is_real {
                    // The root of a negative constant is known not to be real.
                    true if !self.is_negative(get(x)[0]) || exponent.fract() == 0.0 => {
                        [self.power(get(x)[0], exponent), zero]
                    }
                    _ => self.complex_power(get(x), exponent)?,
                }
            }
            Operation::Unary(function, x) => {
                let x = get(x);
                match function {
                    Unary::Exp => {
                        let size = self.unary(Unary::Exp, x[0]);
                        [Unary::Cos, Unary::Sin].map(|function| {
                            let share = self.unary(function, x[1]);
                            self.mul(size, share)
                        })
                    }
                    Unary::Sin | Unary::Cos => {
                        let [cosh, sinh] = self.hyperbolic(x[1]);
                        let sin = self.unary(Unary::Sin, x[0]);
                        let cos = self.unary(Unary::Cos, x[0]);
                        if function == Unary::Sin {
                            [self.mul(sin, cosh), self.mul(cos, sinh)]
                        } else {
                            let other = self.mul(sin, sinh);
                            [self.mul(cos, cosh), self.negative(other)]
                        }
                    }
                    Unary::Abs => [self.size(x), zero],
                    Unary::Ln | Unary::Sign => return None,
                }
            }
            Operation::Table(..) | Operation::Choice(..) => return None,
        })
    }

    fn is_negative(&self, id: NodeId) -> bool {
        self.constant_value(id).is_some_and(|value| value < 0.0)
    }

    fn negative(&mut self, x: NodeId) -> NodeId {
        let minus = self.constant(-1.0);
        self.mul(minus, x)
    }

    fn product(&mut self, a: Parts, b: Parts) -> Parts {
        let products = [(0, 0), (1, 1), (0, 1), (1, 0)];
        let [first, second, third, fourth] = products.map(|(i, j)| self.mul(a[i], b[j]));
        let second = self.negative(second);
        [self.add(first, second), self.add(third, fourth)]
    }

    /// The hyperbolic cosine and sine.
    fn hyperbolic(&mut self, x: NodeId) -> [NodeId; 2] {
        let half = self.constant(0.5);
        let minus = self.negative(x);
        let [grown, shrunk] = [x, minus].map(|x| {
            let value = self.unary(Unary::Exp, x);
            self.mul(half, value)
        });
        let other = self.negative(shrunk);
        [self.add(grown, shrunk), self.add(grown, other)]
    }

    fn squared_size(&mut self, x: Parts) -> NodeId {
        let [a, b] = x.map(|part| self.power(part, 2.0));
        self.add(a, b)
    }

    fn size(&mut self, x: Parts) -> NodeId {
        let square = self.squared_size(x);
        self.power(square, 0.5)
    }

    fn complex_power(&mut self, x: Parts, exponent: f64) -> Option<Parts> {
        if let (Some(real), Some(imaginary)) =
            (self.constant_value(x[0]), self.constant_value(x[1]))
            && exponent.fract() != 0.0
        {
            let size = real.hypot(imaginary).powf(exponent);
            let angle = exponent * imaginary.atan2(real);
            return Some([size * angle.cos(), size * angle.sin()].map(|part| self.constant(part)));
        }
        if (2.0 * exponent).fract() != 0.0 || exponent.abs() > LARGEST_POWER {
            return None;
        }
        let (mut base, count) = match exponent.fract() == 0.0 {
            true => (x, exponent.abs()),
            false => (self.root(x), 2.0 * exponent.abs()),
        };
        let mut count = count as u32;
        let mut result = [1.0, 0.0].map(|part| self.constant(part));
        while count > 0 {
            if count % 2 == 1 {
                result = self.product(result, base);
            }
            base = self.product(base, base);
            count /= 2;
        }
        if exponent < 0.0 {
            let square = self.squared_size(result);
            let inverse = self.power(square, -1.0);
            let opposite = self.negative(result[1]);
            result = [result[0], opposite].map(|part| self.mul(part, inverse));
        }
        Some(result)
    }

    /// The root with a positive real part, without a loss of digits where one part is small.
    fn root(&mut self, x: Parts) -> Parts {
        let half = self.constant(0.5);
        let one = self.constant(1.0);
        let size = self.size(x);
        let own = self.unary(Unary::Abs, x[0]);
        let sum = self.add(size, own);
        let square = self.mul(half, sum);
        let large = self.power(square, 0.5);
        let inverse = self.power(large, -1.0);
        let inverse = self.mul(half, inverse);
        let small = self.chain(inverse, x[1]);
        // One above zero and zero below. Both roots are the same size at zero.
        let sign = self.unary(Unary::Sign, x[0]);
        let sum = self.add(one, sign);
        let is_positive = self.mul(half, sum);
        let minus = self.negative(is_positive);
        let is_negative = self.add(one, minus);
        // The sign of the imaginary part, or one if there is none.
        let sign = self.unary(Unary::Sign, x[1]);
        let sum = self.add(sign, half);
        let side = self.unary(Unary::Sign, sum);
        let turned = [self.unary(Unary::Abs, small), self.mul(side, large)];
        let mut parts = [large, small];
        for (part, other) in parts.iter_mut().zip(turned) {
            let first = self.mul(is_positive, *part);
            let second = self.mul(is_negative, other);
            *part = self.add(first, second);
        }
        parts
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn value(expr: &Expr, x: f64) -> f64 {
        let mut graph = Graph::default();
        let root = graph.insert(expr);
        let program = graph.compile(&[root]);
        let inputs: Vec<f64> = program.symbols().iter().map(|_| x).collect();
        let mut result = [0.0];
        program.evaluate(&inputs, &mut Vec::new(), &mut result);
        result[0]
    }

    /// Powers, functions and quotients agree with those from sizes and angles.
    #[test]
    fn formulas_have_two_parts() {
        let i = Expr::imaginary_unit();
        let x = Expr::coordinate(0);
        for at in [-1.7_f64, -1e-9, 0.4, 2.3] {
            for sign in [1.0, -1.0] {
                let z = &x + sign * 0.3 * &i;
                let (size, angle) = (at.hypot(0.3), (sign * 0.3).atan2(at));
                let power =
                    |n: f64| [n * angle].map(|a| [a.cos(), a.sin()])[0].map(|c| c * size.powf(n));
                let y = sign * 0.3;
                let expected = [
                    (z.pow(5.0), power(5.0)),
                    (z.pow(-3.0), power(-3.0)),
                    (z.pow(0.5), power(0.5)),
                    (z.pow(-1.5), power(-1.5)),
                    (1.0 / (&z * &z), power(-2.0)),
                    (z.abs(), [size, 0.0]),
                    (z.exp(), [at.exp() * y.cos(), at.exp() * y.sin()]),
                    (z.sin(), [at.sin() * y.cosh(), at.cos() * y.sinh()]),
                    (z.cos(), [at.cos() * y.cosh(), -at.sin() * y.sinh()]),
                    (z.max(&1.0.into()) * 0.0 + &i * &i, [-1.0, 0.0]),
                ];
                for (index, (formula, expected)) in expected.iter().enumerate() {
                    let Some(parts) = formula.complex_parts(&|_| None) else {
                        assert_eq!(index, 9);
                        continue;
                    };
                    for (part, expected) in parts.iter().zip(expected) {
                        let error = value(part, at) - expected;
                        assert!(
                            error.abs() < 1e-12 * expected.abs().max(1.0),
                            "{index} {at}"
                        );
                    }
                }
            }
        }
        let constant = |formula: Expr| {
            let parts = formula.complex_parts(&|_| None).unwrap();
            parts.map(|part| value(&part, 0.0))
        };
        // Any power of a constant is known, such as that of a material that creeps.
        let [real, imaginary] = constant((2.0 * &i).pow(0.3));
        let angle = 0.15 * std::f64::consts::PI;
        assert!((real - 2.0_f64.powf(0.3) * angle.cos()).abs() < 1e-14);
        assert!((imaginary - 2.0_f64.powf(0.3) * angle.sin()).abs() < 1e-14);
        assert!((constant((4.0 * &i * &i).sqrt())[1] - 2.0).abs() < 1e-14);
        // Small losses keep all their digits.
        let [_, loss] = constant(
            (1.0 + 1e-14 * &x + 1e-12 * &i)
                .sqrt()
                .substitute(&|symbol| (symbol == Symbol::Coordinate(0)).then(|| 0.0.into())),
        );
        assert!((loss / 0.5e-12 - 1.0).abs() < 1e-12);
    }

    /// Parts of symbols take their places.
    #[test]
    fn symbols_have_parts() {
        let [x, y] = [0, 1].map(Expr::coordinate);
        let formula = &x * &x * Expr::imaginary_unit() + 3.0;
        let parts = formula.complex_parts(&|symbol| {
            (symbol == Symbol::Coordinate(0)).then(|| [x.clone(), y.clone()])
        });
        // i (x + i y)² + 3 with x = y = 2
        let [real, imaginary] = parts.unwrap().map(|part| value(&part, 2.0));
        assert_eq!([real, imaginary], [-5.0, 0.0]);
    }
}
