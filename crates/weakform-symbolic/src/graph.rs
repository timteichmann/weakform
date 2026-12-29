use std::collections::HashMap;
use std::sync::Arc;

use crate::expr::{Choice, Node, Unary, chain};
use crate::{Expr, Symbol, Table};

/// Refers to a node of a [`Graph`].
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct NodeId(pub(crate) usize);

/// Constants are stored as bit patterns so that operations can be hashed.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub(crate) enum Operation {
    Constant(u64),
    Symbol(Symbol),
    Unary(Unary, NodeId),
    /// The number of a table and the order of the derivative.
    Table(usize, u8, NodeId),
    Power(NodeId, u64),
    Add(NodeId, NodeId),
    Mul(NodeId, NodeId),
    Choice(Choice, NodeId, NodeId),
    /// See [`chain`].
    Chain(NodeId, NodeId),
}

impl Operation {
    pub(crate) fn operands(self) -> [Option<NodeId>; 2] {
        match self {
            Operation::Constant(_) | Operation::Symbol(_) => [None, None],
            Operation::Unary(_, x) | Operation::Table(_, _, x) | Operation::Power(x, _) => {
                [Some(x), None]
            }
            Operation::Add(a, b)
            | Operation::Mul(a, b)
            | Operation::Choice(_, a, b)
            | Operation::Chain(a, b) => [Some(a), Some(b)],
        }
    }
}

/// Expressions in which every distinct subexpression is stored once.
///
/// Operands always precede the operations that use them. Derivatives are exact and share
/// subexpressions with the values.
#[derive(Default)]
pub struct Graph {
    pub(crate) operations: Vec<Operation>,
    ids: HashMap<Operation, NodeId>,
    tables: Vec<Arc<Table>>,
}

impl Graph {
    pub fn insert(&mut self, expr: &Expr) -> NodeId {
        self.insert_with(expr, &|_| None)
    }

    pub(crate) fn insert_with(
        &mut self,
        expr: &Expr,
        replacement: &dyn Fn(Symbol) -> Option<Expr>,
    ) -> NodeId {
        self.insert_node(expr, replacement, &mut HashMap::new())
    }

    fn insert_node(
        &mut self,
        expr: &Expr,
        replacement: &dyn Fn(Symbol) -> Option<Expr>,
        visited: &mut HashMap<*const Node, NodeId>,
    ) -> NodeId {
        let address = Arc::as_ptr(&expr.0);
        if let Some(&id) = visited.get(&address) {
            return id;
        }
        let id = match &*expr.0 {
            Node::Constant(value) => self.constant(*value),
            Node::Symbol(symbol) => match replacement(*symbol) {
                Some(new) => self.insert(&new),
                None => self.intern(Operation::Symbol(*symbol)),
            },
            Node::Unary(function, x) => {
                let x = self.insert_node(x, replacement, visited);
                self.unary(*function, x)
            }
            Node::Table(table, order, x) => {
                let x = self.insert_node(x, replacement, visited);
                let known = self
                    .tables
                    .iter()
                    .position(|known| Arc::ptr_eq(known, table));
                let table = known.unwrap_or_else(|| {
                    self.tables.push(table.clone());
                    self.tables.len() - 1
                });
                self.look_up(table, *order, x)
            }
            Node::Power(x, exponent) => {
                let x = self.insert_node(x, replacement, visited);
                self.power(x, *exponent)
            }
            Node::Add(a, b) => {
                let a = self.insert_node(a, replacement, visited);
                let b = self.insert_node(b, replacement, visited);
                self.add(a, b)
            }
            Node::Mul(a, b) => {
                let a = self.insert_node(a, replacement, visited);
                let b = self.insert_node(b, replacement, visited);
                self.mul(a, b)
            }
            Node::Choice(choice, a, b) => {
                let a = self.insert_node(a, replacement, visited);
                let b = self.insert_node(b, replacement, visited);
                self.choose(*choice, a, b)
            }
            Node::Chain(a, b) => {
                let a = self.insert_node(a, replacement, visited);
                let b = self.insert_node(b, replacement, visited);
                self.chain(a, b)
            }
        };
        visited.insert(address, id);
        id
    }

    fn intern(&mut self, operation: Operation) -> NodeId {
        *self.ids.entry(operation).or_insert_with(|| {
            self.operations.push(operation);
            NodeId(self.operations.len() - 1)
        })
    }

    fn constant(&mut self, value: f64) -> NodeId {
        // Adding zero turns -0.0 into 0.0, so both share one node.
        self.intern(Operation::Constant((value + 0.0).to_bits()))
    }

    fn constant_value(&self, id: NodeId) -> Option<f64> {
        match self.operations[id.0] {
            Operation::Constant(bits) => Some(f64::from_bits(bits)),
            _ => None,
        }
    }

    /// Whether the node is known to be zero for all inputs.
    pub fn is_zero(&self, id: NodeId) -> bool {
        self.constant_value(id) == Some(0.0)
    }

    fn unary(&mut self, function: Unary, x: NodeId) -> NodeId {
        match self.constant_value(x) {
            Some(value) => self.constant(function.apply(value)),
            None => self.intern(Operation::Unary(function, x)),
        }
    }

    fn look_up(&mut self, table: usize, order: u8, x: NodeId) -> NodeId {
        match self.constant_value(x) {
            Some(value) => self.constant(self.tables[table].evaluate(value, order)),
            None => self.intern(Operation::Table(table, order, x)),
        }
    }

    fn power(&mut self, x: NodeId, exponent: f64) -> NodeId {
        if exponent == 0.0 {
            self.constant(1.0)
        } else if exponent == 1.0 {
            x
        } else if let Some(value) = self.constant_value(x) {
            self.constant(power(value, exponent))
        } else {
            self.intern(Operation::Power(x, exponent.to_bits()))
        }
    }

    pub(crate) fn add(&mut self, a: NodeId, b: NodeId) -> NodeId {
        match (self.constant_value(a), self.constant_value(b)) {
            (Some(x), Some(y)) => self.constant(x + y),
            (Some(0.0), _) => b,
            (_, Some(0.0)) => a,
            _ => self.intern(Operation::Add(a.min(b), a.max(b))),
        }
    }

    fn mul(&mut self, a: NodeId, b: NodeId) -> NodeId {
        match (self.constant_value(a), self.constant_value(b)) {
            (Some(x), Some(y)) => self.constant(x * y),
            (Some(0.0), _) | (_, Some(0.0)) => self.constant(0.0),
            (Some(1.0), _) => b,
            (_, Some(1.0)) => a,
            _ => self.intern(Operation::Mul(a.min(b), a.max(b))),
        }
    }

    fn chain(&mut self, outer: NodeId, inner: NodeId) -> NodeId {
        match self.constant_value(inner) {
            Some(_) => self.mul(outer, inner),
            None => self.intern(Operation::Chain(outer, inner)),
        }
    }

    fn choose(&mut self, choice: Choice, a: NodeId, b: NodeId) -> NodeId {
        match (self.constant_value(a), self.constant_value(b)) {
            (Some(x), Some(y)) => self.constant(choice.apply(x, y)),
            _ if a == b => a,
            _ => self.intern(Operation::Choice(choice, a.min(b), a.max(b))),
        }
    }

    pub(crate) fn mark_needed(&self, roots: &[NodeId]) -> Vec<bool> {
        let mut needed = vec![false; self.operations.len()];
        for root in roots {
            needed[root.0] = true;
        }
        for index in (0..needed.len()).rev() {
            if !needed[index] {
                continue;
            }
            for operand in self.operations[index].operands().into_iter().flatten() {
                needed[operand.0] = true;
            }
        }
        needed
    }

    /// Adds the partial derivative of `root` with respect to `symbol`.
    pub fn derivative(&mut self, root: NodeId, symbol: Symbol) -> NodeId {
        let needed = self.mark_needed(&[root]);
        let zero = self.constant(0.0);
        let mut derivatives = vec![zero; root.0 + 1];
        for index in 0..=root.0 {
            if !needed[index] {
                continue;
            }
            derivatives[index] = match self.operations[index] {
                Operation::Constant(_) => zero,
                Operation::Symbol(other) => self.constant(if other == symbol { 1.0 } else { 0.0 }),
                Operation::Unary(function, x) => {
                    let inner = derivatives[x.0];
                    if self.is_zero(inner) {
                        continue;
                    }
                    let outer = match function {
                        Unary::Sin => self.unary(Unary::Cos, x),
                        Unary::Cos => {
                            let sin = self.unary(Unary::Sin, x);
                            let minus_one = self.constant(-1.0);
                            self.mul(minus_one, sin)
                        }
                        Unary::Exp => NodeId(index),
                        Unary::Ln => self.power(x, -1.0),
                        Unary::Abs => self.unary(Unary::Sign, x),
                        Unary::Sign => zero,
                    };
                    self.mul(outer, inner)
                }
                Operation::Table(table, order, x) => {
                    let inner = derivatives[x.0];
                    if self.is_zero(inner) {
                        continue;
                    }
                    let outer = self.look_up(table, order + 1, x);
                    self.mul(outer, inner)
                }
                Operation::Power(x, bits) => {
                    let inner = derivatives[x.0];
                    if self.is_zero(inner) {
                        continue;
                    }
                    let exponent = f64::from_bits(bits);
                    let factor = self.constant(exponent);
                    let reduced = self.power(x, exponent - 1.0);
                    let outer = self.mul(factor, reduced);
                    match exponent > 0.0 && exponent < 1.0 {
                        true => self.chain(outer, inner),
                        false => self.mul(outer, inner),
                    }
                }
                Operation::Add(a, b) => self.add(derivatives[a.0], derivatives[b.0]),
                Operation::Mul(a, b) => {
                    let left = self.mul(derivatives[a.0], b);
                    let right = self.mul(a, derivatives[b.0]);
                    self.add(left, right)
                }
                Operation::Chain(a, b) => {
                    let left = self.chain(derivatives[a.0], b);
                    let right = self.mul(a, derivatives[b.0]);
                    self.add(left, right)
                }
                Operation::Choice(choice, a, b) => {
                    let inner = [derivatives[a.0], derivatives[b.0]];
                    if inner.iter().all(|&inner| self.is_zero(inner)) {
                        continue;
                    }
                    // Half of each where both are the same.
                    let minus_one = self.constant(-1.0);
                    let minus_b = self.mul(minus_one, b);
                    let excess = self.add(a, minus_b);
                    let sign = self.unary(Unary::Sign, excess);
                    let half = self.constant(0.5);
                    let shares = [0.5, -0.5].map(|factor| {
                        let factor = match choice {
                            Choice::Larger => factor,
                            Choice::Smaller => -factor,
                        };
                        let factor = self.constant(factor);
                        let part = self.mul(factor, sign);
                        self.add(half, part)
                    });
                    let first = self.mul(shares[0], inner[0]);
                    let second = self.mul(shares[1], inner[1]);
                    self.add(first, second)
                }
            };
        }
        derivatives[root.0]
    }

    /// The largest degree of some nodes as polynomials of a symbol, or `None` if one of them
    /// is no polynomial.
    pub fn degree(&self, roots: &[NodeId], symbol: Symbol) -> Option<u32> {
        let mut degrees: Vec<Option<u32>> = Vec::with_capacity(self.operations.len());
        for operation in &self.operations {
            let degree = |id: NodeId| degrees[id.0];
            let own = match *operation {
                Operation::Constant(_) => Some(0),
                Operation::Symbol(own) => Some(u32::from(own == symbol)),
                Operation::Unary(_, x) | Operation::Table(_, _, x) => {
                    degree(x).filter(|&degree| degree == 0)
                }
                Operation::Power(x, bits) => match (degree(x), f64::from_bits(bits)) {
                    (Some(0), _) => Some(0),
                    (Some(degree), power) if (1.0..=9.0).contains(&power) => {
                        (power.fract() == 0.0).then_some(degree.saturating_mul(power as u32))
                    }
                    _ => None,
                },
                Operation::Add(a, b) => degree(a).zip(degree(b)).map(|(a, b)| a.max(b)),
                Operation::Mul(a, b) => degree(a).zip(degree(b)).map(|(a, b)| a.saturating_add(b)),
                Operation::Choice(_, a, b) | Operation::Chain(a, b) => degree(a)
                    .zip(degree(b))
                    .and_then(|(a, b)| (a + b == 0).then_some(0)),
            };
            degrees.push(own);
        }
        let mut roots = roots.iter().map(|root| degrees[root.0]);
        roots.try_fold(0, |largest, degree| Some(largest.max(degree?)))
    }

    /// Converts a node back into a standalone expression.
    pub fn expression(&self, root: NodeId) -> Expr {
        let needed = self.mark_needed(&[root]);
        let mut exprs: Vec<Option<Expr>> = vec![None; root.0 + 1];
        for index in 0..=root.0 {
            if !needed[index] {
                continue;
            }
            let get = |id: NodeId| exprs[id.0].clone().expect("operands precede their users");
            let node = match self.operations[index] {
                Operation::Constant(bits) => Node::Constant(f64::from_bits(bits)),
                Operation::Symbol(symbol) => Node::Symbol(symbol),
                Operation::Unary(function, x) => Node::Unary(function, get(x)),
                Operation::Table(table, order, x) => {
                    Node::Table(self.tables[table].clone(), order, get(x))
                }
                Operation::Power(x, bits) => Node::Power(get(x), f64::from_bits(bits)),
                Operation::Add(a, b) => Node::Add(get(a), get(b)),
                Operation::Mul(a, b) => Node::Mul(get(a), get(b)),
                Operation::Choice(choice, a, b) => Node::Choice(choice, get(a), get(b)),
                Operation::Chain(a, b) => Node::Chain(get(a), get(b)),
            };
            exprs[index] = Some(Expr::new(node));
        }
        exprs[root.0].take().expect("the root is always needed")
    }

    /// Compiles the nodes in `outputs` into a program that evaluates them all.
    pub fn compile(&self, outputs: &[NodeId]) -> Program {
        let needed = self.mark_needed(outputs);
        // The last operation that uses each result, after which its register is free.
        let mut last_use: Vec<usize> = (0..self.operations.len()).collect();
        for (index, operation) in self.operations.iter().enumerate() {
            if needed[index] {
                for operand in operation.operands().into_iter().flatten() {
                    last_use[operand.0] = index;
                }
            }
        }
        for output in outputs {
            last_use[output.0] = usize::MAX;
        }
        let mut registers = vec![usize::MAX; self.operations.len()];
        // Free registers, of which the one used last is most likely in the cache.
        let mut free: Vec<usize> = Vec::new();
        let mut register_count = 0;
        let mut symbols = Vec::new();
        let mut instructions = Vec::new();
        for (index, operation) in self.operations.iter().enumerate() {
            if !needed[index] {
                continue;
            }
            let instruction = match *operation {
                Operation::Constant(bits) => Instruction::Constant(f64::from_bits(bits)),
                Operation::Symbol(symbol) => {
                    symbols.push(symbol);
                    Instruction::Input(symbols.len() - 1)
                }
                Operation::Unary(function, x) => Instruction::Unary(function, registers[x.0]),
                Operation::Table(table, order, x) => {
                    Instruction::Table(table, order, registers[x.0])
                }
                Operation::Power(x, bits) => {
                    Instruction::Power(registers[x.0], f64::from_bits(bits))
                }
                Operation::Add(a, b) => Instruction::Add(registers[a.0], registers[b.0]),
                Operation::Mul(a, b) => Instruction::Mul(registers[a.0], registers[b.0]),
                Operation::Chain(a, b) => Instruction::Chain(registers[a.0], registers[b.0]),
                Operation::Choice(choice, a, b) => {
                    Instruction::Choice(choice, registers[a.0], registers[b.0])
                }
            };
            let [a, b] = operation.operands();
            let second = b.filter(|_| a != b);
            for operand in [a, second].into_iter().flatten() {
                if last_use[operand.0] == index {
                    free.push(registers[operand.0]);
                }
            }
            registers[index] = free.pop().unwrap_or_else(|| {
                register_count += 1;
                register_count - 1
            });
            instructions.push((registers[index], instruction));
        }
        Program {
            symbols,
            instructions,
            register_count,
            outputs: outputs.iter().map(|id| registers[id.0]).collect(),
            tables: self.tables.clone(),
        }
    }
}

/// Splits an exponent into a whole number of roots, if it is a small one.
fn half_powers(exponent: f64) -> Option<i32> {
    let double = 2.0 * exponent;
    (double.fract() == 0.0 && double.abs() <= 128.0).then_some(double as i32)
}

/// The value for all lanes must be exactly that of a single one.
pub(crate) fn power(x: f64, exponent: f64) -> f64 {
    let mut result = [0.0; LANES];
    power_lanes(&[x; LANES], exponent, &mut result);
    result[0]
}

#[derive(Clone, Copy, Debug)]
pub(crate) enum Instruction {
    Constant(f64),
    Input(usize),
    Unary(Unary, usize),
    Table(usize, u8, usize),
    Power(usize, f64),
    Add(usize, usize),
    Mul(usize, usize),
    Choice(Choice, usize, usize),
    Chain(usize, usize),
}

/// A compiled list of expressions. Each instruction writes a register, whose earlier value
/// is not needed any more.
#[derive(Clone, Debug)]
pub struct Program {
    symbols: Vec<Symbol>,
    /// Together with the registers that they write.
    pub(crate) instructions: Vec<(usize, Instruction)>,
    pub(crate) register_count: usize,
    pub(crate) outputs: Vec<usize>,
    pub(crate) tables: Vec<Arc<Table>>,
}

impl Program {
    /// The symbols whose values [`Program::evaluate`] expects, in order.
    pub fn output_count(&self) -> usize {
        self.outputs.len()
    }

    pub fn symbols(&self) -> &[Symbol] {
        &self.symbols
    }

    /// Evaluates all outputs. `registers` is scratch space that can be reused.
    pub fn evaluate(&self, inputs: &[f64], registers: &mut Vec<f64>, outputs: &mut [f64]) {
        assert_eq!(inputs.len(), self.symbols.len());
        assert_eq!(outputs.len(), self.outputs.len());
        registers.clear();
        registers.resize(self.register_count, 0.0);
        for &(target, instruction) in &self.instructions {
            let value = match instruction {
                Instruction::Constant(value) => value,
                Instruction::Input(index) => inputs[index],
                Instruction::Unary(function, x) => function.apply(registers[x]),
                Instruction::Table(table, order, x) => {
                    self.tables[table].evaluate(registers[x], order)
                }
                Instruction::Power(x, exponent) => power(registers[x], exponent),
                Instruction::Add(a, b) => registers[a] + registers[b],
                Instruction::Mul(a, b) => registers[a] * registers[b],
                Instruction::Choice(choice, a, b) => choice.apply(registers[a], registers[b]),
                Instruction::Chain(a, b) => chain(registers[a], registers[b]),
            };
            registers[target] = value;
        }
        for (output, &register) in outputs.iter_mut().zip(&self.outputs) {
            *output = registers[register];
        }
    }

    /// Evaluates all outputs for several sets of inputs at once, which is much faster.
    pub fn evaluate_lanes(
        &self,
        inputs: &[Lanes],
        registers: &mut Vec<Lanes>,
        outputs: &mut [Lanes],
    ) {
        assert_eq!(inputs.len(), self.symbols.len());
        assert_eq!(outputs.len(), self.outputs.len());
        registers.resize(self.register_count.max(registers.len()), [0.0; LANES]);
        weakform_kernels::vectorized(|| {
            for &(target, instruction) in &self.instructions {
                let mut result = [0.0; LANES];
                match instruction {
                    Instruction::Constant(value) => result = [value; LANES],
                    Instruction::Input(index) => result = inputs[index],
                    Instruction::Unary(Unary::Abs, x) => {
                        for (result, x) in result.iter_mut().zip(&registers[x]) {
                            *result = x.abs();
                        }
                    }
                    Instruction::Unary(function, x) => {
                        result = registers[x].map(|x| function.apply(x));
                    }
                    Instruction::Table(table, order, x) => {
                        result = registers[x].map(|x| self.tables[table].evaluate(x, order));
                    }
                    Instruction::Power(x, exponent) => {
                        power_lanes(&registers[x], exponent, &mut result);
                    }
                    Instruction::Add(a, b) => {
                        let (a, b) = (&registers[a], &registers[b]);
                        for i in 0..LANES {
                            result[i] = a[i] + b[i];
                        }
                    }
                    Instruction::Mul(a, b) => {
                        let (a, b) = (&registers[a], &registers[b]);
                        for i in 0..LANES {
                            result[i] = a[i] * b[i];
                        }
                    }
                    Instruction::Choice(choice, a, b) => {
                        let (a, b) = (&registers[a], &registers[b]);
                        for i in 0..LANES {
                            result[i] = choice.apply(a[i], b[i]);
                        }
                    }
                    Instruction::Chain(a, b) => {
                        let (a, b) = (&registers[a], &registers[b]);
                        for i in 0..LANES {
                            result[i] = chain(a[i], b[i]);
                        }
                    }
                }
                registers[target] = result;
            }
        });
        for (output, &register) in outputs.iter_mut().zip(&self.outputs) {
            *output = registers[register];
        }
    }
}

/// Number of values that [`Program::evaluate_lanes`] computes at once.
pub const LANES: usize = 8;
/// Values of one quantity for several sets of inputs.
pub type Lanes = [f64; LANES];

/// Computes powers, those of roots and of whole numbers with vector instructions.
#[inline(always)]
fn power_lanes(x: &Lanes, exponent: f64, target: &mut Lanes) {
    let Some(halves) = half_powers(exponent) else {
        *target = x.map(|x| x.powf(exponent));
        return;
    };
    let mut factor = *x;
    let mut rest = halves.unsigned_abs();
    if rest % 2 == 1 {
        factor.iter_mut().for_each(|value| *value = value.sqrt());
    } else {
        rest /= 2;
    }
    let mut result = [1.0; LANES];
    let mut is_first = true;
    while rest > 0 {
        if rest % 2 == 1 {
            if is_first {
                result = factor;
                is_first = false;
            } else {
                for i in 0..LANES {
                    result[i] *= factor[i];
                }
            }
        }
        rest /= 2;
        if rest > 0 {
            factor.iter_mut().for_each(|value| *value *= *value);
        }
    }
    if halves < 0 {
        result.iter_mut().for_each(|value| *value = 1.0 / *value);
    }
    *target = result;
}

#[cfg(test)]
mod tests {
    use super::*;

    fn evaluate(expr: &Expr, point: [f64; 3]) -> f64 {
        let mut graph = Graph::default();
        let root = graph.insert(expr);
        let program = graph.compile(&[root]);
        let inputs: Vec<f64> = program
            .symbols()
            .iter()
            .map(|symbol| match symbol {
                Symbol::Coordinate(axis) => point[*axis],
                other => panic!("unexpected symbol {other:?}"),
            })
            .collect();
        let mut output = [0.0];
        program.evaluate(&inputs, &mut Vec::new(), &mut output);
        let lanes: Vec<Lanes> = inputs.iter().map(|&input| [input; LANES]).collect();
        let mut several = [[0.0; LANES]];
        program.evaluate_lanes(&lanes, &mut Vec::new(), &mut several);
        assert_eq!(several[0], [output[0]; LANES]);
        output[0]
    }

    #[test]
    fn roots_of_squares_have_no_slope_at_zero() {
        let [x, y] = [0, 1].map(|axis| Expr::symbol(Symbol::Coordinate(axis)));
        let speed = (x.pow(2.0) + y.pow(2.0)).sqrt();
        let slope = speed.derivative(Symbol::Coordinate(0));
        assert_eq!(evaluate(&slope, [0.0; 3]), 0.0);
        assert!((evaluate(&slope, [3.0, 4.0, 0.0]) - 0.6).abs() < 1e-15);
        let root = x.abs().sqrt().derivative(Symbol::Coordinate(0));
        assert_eq!(evaluate(&root, [0.0; 3]), 0.0);
        // The slope of the root itself is infinite.
        let root = x.sqrt().derivative(Symbol::Coordinate(0));
        assert_eq!(evaluate(&root, [0.0; 3]), f64::INFINITY);
    }

    #[test]
    fn logistic_functions_are_accurate_far_away() {
        let x = Expr::coordinate(0);
        let value = x.logistic();
        let slope = value.derivative(Symbol::Coordinate(0));
        for (x, expected, slope_there) in [
            (0.0, 0.5, 0.25),
            (-100.0, f64::exp(-100.0), f64::exp(-100.0)),
            (100.0, 1.0, f64::exp(-100.0)),
            (1e6, 1.0, 0.0),
            (-1e6, 0.0, 0.0),
        ] {
            let found = [&value, &slope].map(|expr| evaluate(expr, [x, 0.0, 0.0]));
            for (found, expected) in found.into_iter().zip([expected, slope_there]) {
                assert!((found - expected).abs() <= 1e-13 * expected + 1e-300);
            }
        }
    }

    #[test]
    fn degrees_of_polynomials() {
        let [x, y] = [0, 1].map(Expr::coordinate);
        for (expr, degree) in [
            (y.sin(), Some(0)),
            (2.0 * &x * y.exp() + 3.0, Some(1)),
            ((1.0 + &x * &y).pow(2.0) * &x, Some(3)),
            ((&y + 1.0).pow(0.5) / &y, Some(0)),
            (&y / (1.0 + &x), None),
            (&y + x.sin(), None),
        ] {
            let mut graph = Graph::default();
            let root = graph.insert(&expr);
            assert_eq!(graph.degree(&[root], Symbol::Coordinate(0)), degree);
        }
    }

    #[test]
    fn derivatives_match_finite_differences() {
        let [x, y, z] = [0, 1, 2].map(Expr::coordinate);
        let expr = (&x * &y).sin() * (&z / &x).exp() + (1.0 + &x * &x).ln() * y.cos()
            - (&x + &z).sqrt() / (2.0 + z.pow(3.0))
            + (&x - &y).abs() * x.max(&z).min(&y);
        let point = [0.7, 1.3, 0.4];
        for axis in 0..3 {
            let exact = evaluate(&expr.derivative(Symbol::Coordinate(axis)), point);
            let step = 1e-5;
            let (mut low, mut high) = (point, point);
            low[axis] -= step;
            high[axis] += step;
            let approximate = (evaluate(&expr, high) - evaluate(&expr, low)) / (2.0 * step);
            assert!(
                (exact - approximate).abs() < 1e-8,
                "axis {axis}: {exact} vs {approximate}"
            );
        }
    }

    #[test]
    fn tables_have_exact_derivatives() {
        use crate::Outside;
        let table = Table::smooth(vec![0.0, 1.0, 3.0], vec![1.0, 4.0, 5.0], Outside::Linear);
        let table = Arc::new(table.unwrap());
        let expr = (Expr::coordinate(0) * Expr::coordinate(1)).look_up(&table);
        let derivative = expr.derivative(Symbol::Coordinate(0));
        let mixed = derivative.derivative(Symbol::Coordinate(1));
        let (a, step) = ([0.8, 2.1, 0.0], 1e-5);
        for (expr, derivative, axis) in [(&expr, &derivative, 0), (&derivative, &mixed, 1)] {
            let moved = [-step, step].map(|step| {
                let mut point = a;
                point[axis] += step;
                evaluate(expr, point)
            });
            let slope = (moved[1] - moved[0]) / (2.0 * step);
            assert!((slope - evaluate(derivative, a)).abs() < 1e-7);
        }
    }

    #[test]
    fn the_smaller_value_does_not_depend_on_the_larger_one() {
        let x = Expr::coordinate(0);
        for limit in [1e20, f64::INFINITY] {
            let limit = Expr::constant(limit);
            assert_eq!(evaluate(&x.min(&limit), [300.0, 0.0, 0.0]), 300.0);
            assert_eq!(evaluate(&x.max(&-limit), [300.0, 0.0, 0.0]), 300.0);
        }
        assert_eq!(evaluate(&x.min(&1.0.into()), [1e-20, 0.0, 0.0]), 1e-20);
        // Half of both slopes where both are the same.
        let slope = x.max(&(3.0 * &x)).derivative(Symbol::Coordinate(0));
        let slopes = [-1.0, 0.0, 1.0].map(|x| evaluate(&slope, [x, 0.0, 0.0]));
        assert_eq!(slopes, [1.0, 2.0, 3.0]);
    }

    #[test]
    fn common_subexpressions_are_shared() {
        let x = Expr::coordinate(0);
        let mut graph = Graph::default();
        let a = graph.insert(&(x.sin() * 2.0));
        let b = graph.insert(&(2.0 * Expr::coordinate(0).sin()));
        assert_eq!(a, b);
    }

    #[test]
    fn independent_derivative_is_structurally_zero() {
        let mut graph = Graph::default();
        let root = graph.insert(&(Expr::coordinate(0).exp() * 3.0));
        let derivative = graph.derivative(root, Symbol::Coordinate(1));
        assert!(graph.is_zero(derivative));
    }

    #[test]
    fn substitution_enables_total_derivatives() {
        // d/dy of x^2 with x replaced by 3y is 18y.
        let square = Expr::coordinate(0).pow(2.0);
        let replaced = square.substitute(&|symbol| {
            (symbol == Symbol::Coordinate(0)).then(|| 3.0 * Expr::coordinate(1))
        });
        let derivative = replaced.derivative(Symbol::Coordinate(1));
        assert!((evaluate(&derivative, [9.0, 2.0, 0.0]) - 36.0).abs() < 1e-12);
    }
}
