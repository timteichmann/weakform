use std::ops::{Add, Div, Mul, Neg, Sub};
use std::sync::Arc;

use crate::{Graph, Symbol, Table};

/// An immutable scalar expression. Cloning is cheap.
#[derive(Clone, Debug)]
pub struct Expr(pub(crate) Arc<Node>);

#[derive(Debug)]
pub(crate) enum Node {
    Constant(f64),
    Symbol(Symbol),
    Unary(Unary, Expr),
    /// A derivative of the given order of a table.
    Table(Arc<Table>, u8, Expr),
    Power(Expr, f64),
    Add(Expr, Expr),
    Mul(Expr, Expr),
    Choice(Choice, Expr, Expr),
    /// The product of two values, or zero where the second one is zero.
    Chain(Expr, Expr),
}

/// The product of an outer and an inner derivative.
///
/// The outer one is infinite where a root is zero. The root of a sum of squares, such as a
/// speed, has no slope there, for which zero is the mean value of those around it.
#[inline(always)]
pub(crate) fn chain(outer: f64, inner: f64) -> f64 {
    if inner == 0.0 { 0.0 } else { outer * inner }
}

/// Which of two values counts.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub(crate) enum Choice {
    Larger,
    Smaller,
}

impl Choice {
    /// Values that are no numbers are kept.
    #[inline(always)]
    pub(crate) fn apply(self, a: f64, b: f64) -> f64 {
        let is_first = match self {
            Choice::Larger => a > b,
            Choice::Smaller => a < b,
        };
        if is_first || a.is_nan() { a } else { b }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub(crate) enum Unary {
    Sin,
    Cos,
    Exp,
    Ln,
    Abs,
    Sign,
}

impl Unary {
    pub(crate) fn apply(self, x: f64) -> f64 {
        match self {
            Unary::Sin => x.sin(),
            Unary::Cos => x.cos(),
            Unary::Exp => x.exp(),
            Unary::Ln => x.ln(),
            Unary::Abs => x.abs(),
            Unary::Sign if x == 0.0 => 0.0,
            Unary::Sign => x.signum(),
        }
    }
}

impl Expr {
    pub(crate) fn new(node: Node) -> Self {
        Expr(Arc::new(node))
    }

    pub fn constant(value: f64) -> Self {
        Expr::new(Node::Constant(value))
    }

    pub fn symbol(symbol: Symbol) -> Self {
        Expr::new(Node::Symbol(symbol))
    }

    /// Whether the expression is the constant zero.
    pub fn is_zero(&self) -> bool {
        matches!(&*self.0, Node::Constant(value) if *value == 0.0)
    }

    /// The spatial coordinate along `axis`.
    pub fn coordinate(axis: usize) -> Self {
        assert!(axis < 3, "axis {axis} out of range");
        Expr::symbol(Symbol::Coordinate(axis))
    }

    /// The component of the outward boundary normal along `axis`.
    pub fn normal(axis: usize) -> Self {
        assert!(axis < 3, "axis {axis} out of range");
        Expr::symbol(Symbol::Normal(axis))
    }

    pub fn sin(&self) -> Self {
        Expr::new(Node::Unary(Unary::Sin, self.clone()))
    }

    pub fn cos(&self) -> Self {
        Expr::new(Node::Unary(Unary::Cos, self.clone()))
    }

    pub fn exp(&self) -> Self {
        Expr::new(Node::Unary(Unary::Exp, self.clone()))
    }

    pub fn ln(&self) -> Self {
        Expr::new(Node::Unary(Unary::Ln, self.clone()))
    }

    /// The value that a table has for this expression.
    pub fn look_up(&self, table: &Arc<Table>) -> Self {
        Expr::new(Node::Table(table.clone(), 0, self.clone()))
    }

    /// The slope that a table has there.
    pub fn look_up_slope(&self, table: &Arc<Table>) -> Self {
        Expr::new(Node::Table(table.clone(), 1, self.clone()))
    }

    pub fn abs(&self) -> Self {
        Expr::new(Node::Unary(Unary::Abs, self.clone()))
    }

    /// The larger of two expressions.
    pub fn max(&self, other: &Expr) -> Self {
        Expr::new(Node::Choice(Choice::Larger, self.clone(), other.clone()))
    }

    /// The smaller of two expressions.
    pub fn min(&self, other: &Expr) -> Self {
        Expr::new(Node::Choice(Choice::Smaller, self.clone(), other.clone()))
    }

    /// Rises from 0 to 1 around zero: 1/(1 + exp(-x)).
    ///
    /// Small values and slopes far away are as accurate as others.
    pub fn logistic(&self) -> Self {
        // Exponentials of larger numbers are infinite, and so are their slopes.
        const LIMIT: f64 = 700.0;
        let x = self.max(&(-LIMIT).into()).min(&LIMIT.into());
        1.0 / (1.0 + (-x).exp())
    }

    pub fn sqrt(&self) -> Self {
        self.pow(0.5)
    }

    /// Raises the expression to a constant power.
    pub fn pow(&self, exponent: f64) -> Self {
        Expr::new(Node::Power(self.clone(), exponent))
    }

    /// The exact partial derivative with respect to `symbol`.
    ///
    /// Symbols are independent of each other: the derivative of a field value
    /// with respect to a coordinate is zero. Use [`Expr::substitute`] first to
    /// replace fields by functions of the coordinates.
    pub fn derivative(&self, symbol: Symbol) -> Self {
        let mut graph = Graph::default();
        let root = graph.insert(self);
        let derivative = graph.derivative(root, symbol);
        graph.expression(derivative)
    }

    /// Replaces every symbol for which `replacement` returns an expression.
    pub fn substitute(&self, replacement: &dyn Fn(Symbol) -> Option<Expr>) -> Self {
        let mut graph = Graph::default();
        let root = graph.insert_with(self, replacement);
        graph.expression(root)
    }
}

/// Adds up expressions; an empty sum is zero.
pub fn sum(terms: impl IntoIterator<Item = Expr>) -> Expr {
    terms
        .into_iter()
        .reduce(|a, b| a + b)
        .unwrap_or_else(|| Expr::constant(0.0))
}

impl From<f64> for Expr {
    fn from(value: f64) -> Self {
        Expr::constant(value)
    }
}

fn add(a: Expr, b: Expr) -> Expr {
    Expr::new(Node::Add(a, b))
}

fn mul(a: Expr, b: Expr) -> Expr {
    Expr::new(Node::Mul(a, b))
}

fn sub(a: Expr, b: Expr) -> Expr {
    add(a, -b)
}

fn div(a: Expr, b: Expr) -> Expr {
    mul(a, b.pow(-1.0))
}

macro_rules! binary_operator {
    ($trait:ident, $method:ident, $function:ident) => {
        impl $trait<Expr> for Expr {
            type Output = Expr;
            fn $method(self, other: Expr) -> Expr {
                $function(self, other)
            }
        }
        impl $trait<&Expr> for Expr {
            type Output = Expr;
            fn $method(self, other: &Expr) -> Expr {
                $function(self, other.clone())
            }
        }
        impl $trait<Expr> for &Expr {
            type Output = Expr;
            fn $method(self, other: Expr) -> Expr {
                $function(self.clone(), other)
            }
        }
        impl $trait<&Expr> for &Expr {
            type Output = Expr;
            fn $method(self, other: &Expr) -> Expr {
                $function(self.clone(), other.clone())
            }
        }
        impl $trait<f64> for Expr {
            type Output = Expr;
            fn $method(self, other: f64) -> Expr {
                $function(self, other.into())
            }
        }
        impl $trait<f64> for &Expr {
            type Output = Expr;
            fn $method(self, other: f64) -> Expr {
                $function(self.clone(), other.into())
            }
        }
        impl $trait<Expr> for f64 {
            type Output = Expr;
            fn $method(self, other: Expr) -> Expr {
                $function(self.into(), other)
            }
        }
        impl $trait<&Expr> for f64 {
            type Output = Expr;
            fn $method(self, other: &Expr) -> Expr {
                $function(self.into(), other.clone())
            }
        }
    };
}

binary_operator!(Add, add, add);
binary_operator!(Sub, sub, sub);
binary_operator!(Mul, mul, mul);
binary_operator!(Div, div, div);

impl Neg for Expr {
    type Output = Expr;
    fn neg(self) -> Expr {
        mul((-1.0).into(), self)
    }
}

impl Neg for &Expr {
    type Output = Expr;
    fn neg(self) -> Expr {
        -self.clone()
    }
}
