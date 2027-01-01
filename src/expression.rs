//! Arithmetic expressions of netlists: `.param` values, `{...}` and B sources.

use std::collections::HashMap;

use crate::parser::parse_value;

/// A quantity of the circuit that an expression reads.
#[derive(Debug, Clone, PartialEq)]
pub enum Quantity {
    /// Node voltage, `v(node)`. `v(a,b)` reads two of them.
    Voltage(String),
    /// Branch current of a voltage source or inductor, `i(name)`.
    Current(String),
    /// Simulation time, `time`.
    Time,
}

#[derive(Debug, Clone, Copy)]
enum Unary { Neg, Not, Abs, Sqrt, Exp, Ln, Log10, Sin, Cos, Tan, Asin, Acos, Atan, Sinh, Cosh, Tanh, Step, Ramp, Sign, Floor, Ceil, Int }

#[derive(Debug, Clone, Copy)]
enum Binary { Add, Sub, Mul, Div, Pow, Min, Max, Atan2, Lt, Le, Gt, Ge, Eq, Ne, And, Or }

#[derive(Debug, Clone, Copy)]
enum Node {
    Const(f64),
    Read(usize),
    Unary(Unary, usize),
    Binary(Binary, usize, usize),
    /// condition, value if true, value if false
    Select(usize, usize, usize),
}

/// Purpose: An expression that can be evaluated together with its derivatives.
/// Rationale: The nodes are stored in evaluation order, so one pass forward gives the value and one pass backward gives every derivative, whatever the number of quantities read.
#[derive(Debug, Clone)]
pub struct Expression {
    nodes: Vec<Node>,
    /// The quantities read; `evaluate` takes their values in this order.
    pub reads: Vec<Quantity>,
}

/// Work space of `Expression::evaluate`, kept to avoid an allocation per call.
#[derive(Debug, Clone, Default)]
pub struct Scratch {
    values: Vec<f64>,
    adjoints: Vec<f64>,
}

fn truth(x: bool) -> f64 { if x { 1.0 } else { 0.0 } }

impl Expression {
    /// Parse `text`. Names found in `parameters` (lower case) become constants.
    pub fn parse(text: &str, parameters: &HashMap<String, f64>) -> Result<Self, String> {
        let mut parser = Parser { text, rest: text, parameters, nodes: Vec::new(), reads: Vec::new() };
        parser.ternary()?;
        if !parser.rest.trim_start().is_empty() {
            return Err(format!("unexpected '{}' in expression '{text}'", parser.rest.trim()));
        }
        Ok(Self { nodes: parser.nodes, reads: parser.reads })
    }

    /// The value of an expression that reads nothing from the circuit.
    pub fn constant(text: &str, parameters: &HashMap<String, f64>) -> Result<f64, String> {
        let expression = Self::parse(text, parameters)?;
        if !expression.reads.is_empty() {
            return Err(format!("'{text}' is not constant"));
        }
        let value = expression.evaluate(&[], &mut [], &mut Scratch::default());
        if value.is_finite() { Ok(value) } else { Err(format!("'{text}' has no finite value")) }
    }

    /// Evaluate at `inputs` and write the derivative to each input into `gradient`.
    pub fn evaluate(&self, inputs: &[f64], gradient: &mut [f64], scratch: &mut Scratch) -> f64 {
        let values = &mut scratch.values;
        values.clear();
        for node in &self.nodes {
            let value = match *node {
                Node::Const(c) => c,
                Node::Read(i) => inputs[i],
                Node::Unary(op, a) => unary(op, values[a]),
                Node::Binary(op, a, b) => binary(op, values[a], values[b]),
                Node::Select(c, a, b) => if values[c] != 0.0 { values[a] } else { values[b] },
            };
            values.push(value);
        }
        let result = values[values.len() - 1];
        gradient.fill(0.0);
        if gradient.is_empty() {
            return result;
        }

        let adjoints = &mut scratch.adjoints;
        adjoints.clear();
        adjoints.resize(values.len(), 0.0);
        adjoints[values.len() - 1] = 1.0;
        for (i, node) in self.nodes.iter().enumerate().rev() {
            let adjoint = adjoints[i];
            // Also keeps the branch of a select that was not taken from giving 0 * infinity.
            if adjoint == 0.0 {
                continue;
            }
            match *node {
                Node::Const(_) => {}
                Node::Read(input) => gradient[input] += adjoint,
                Node::Unary(op, a) => adjoints[a] += adjoint * unary_slope(op, values[a], values[i]),
                Node::Binary(op, a, b) => {
                    let (da, db) = binary_slopes(op, values[a], values[b], values[i]);
                    adjoints[a] += adjoint * da;
                    adjoints[b] += adjoint * db;
                }
                Node::Select(c, a, b) => adjoints[if values[c] != 0.0 { a } else { b }] += adjoint,
            }
        }
        result
    }
}

fn unary(op: Unary, x: f64) -> f64 {
    match op {
        Unary::Neg => -x,
        Unary::Not => truth(x == 0.0),
        Unary::Abs => x.abs(),
        Unary::Sqrt => x.sqrt(),
        Unary::Exp => x.exp(),
        Unary::Ln => x.ln(),
        Unary::Log10 => x.log10(),
        Unary::Sin => x.sin(),
        Unary::Cos => x.cos(),
        Unary::Tan => x.tan(),
        Unary::Asin => x.asin(),
        Unary::Acos => x.acos(),
        Unary::Atan => x.atan(),
        Unary::Sinh => x.sinh(),
        Unary::Cosh => x.cosh(),
        Unary::Tanh => x.tanh(),
        Unary::Step => truth(x > 0.0),
        Unary::Ramp => x.max(0.0),
        Unary::Sign => if x > 0.0 { 1.0 } else if x < 0.0 { -1.0 } else { 0.0 },
        Unary::Floor => x.floor(),
        Unary::Ceil => x.ceil(),
        Unary::Int => x.trunc(),
    }
}

/// Derivative at `x`, where the function has the value `y`.
fn unary_slope(op: Unary, x: f64, y: f64) -> f64 {
    match op {
        Unary::Neg => -1.0,
        Unary::Abs => if x < 0.0 { -1.0 } else { 1.0 },
        Unary::Sqrt => 0.5 / y,
        Unary::Exp => y,
        Unary::Ln => 1.0 / x,
        Unary::Log10 => std::f64::consts::LOG10_E / x,
        Unary::Sin => x.cos(),
        Unary::Cos => -x.sin(),
        Unary::Tan => 1.0 + y * y,
        Unary::Asin => 1.0 / (1.0 - x * x).sqrt(),
        Unary::Acos => -1.0 / (1.0 - x * x).sqrt(),
        Unary::Atan => 1.0 / (1.0 + x * x),
        Unary::Sinh => x.cosh(),
        Unary::Cosh => x.sinh(),
        Unary::Tanh => 1.0 - y * y,
        Unary::Ramp => truth(x > 0.0),
        Unary::Not | Unary::Step | Unary::Sign | Unary::Floor | Unary::Ceil | Unary::Int => 0.0,
    }
}

fn binary(op: Binary, a: f64, b: f64) -> f64 {
    match op {
        Binary::Add => a + b,
        Binary::Sub => a - b,
        Binary::Mul => a * b,
        Binary::Div => a / b,
        Binary::Pow => a.powf(b),
        Binary::Min => a.min(b),
        Binary::Max => a.max(b),
        Binary::Atan2 => a.atan2(b),
        Binary::Lt => truth(a < b),
        Binary::Le => truth(a <= b),
        Binary::Gt => truth(a > b),
        Binary::Ge => truth(a >= b),
        Binary::Eq => truth(a == b),
        Binary::Ne => truth(a != b),
        Binary::And => truth(a != 0.0 && b != 0.0),
        Binary::Or => truth(a != 0.0 || b != 0.0),
    }
}

/// Derivatives to both operands, where the operation has the value `y`.
fn binary_slopes(op: Binary, a: f64, b: f64, y: f64) -> (f64, f64) {
    match op {
        Binary::Add => (1.0, 1.0),
        Binary::Sub => (1.0, -1.0),
        Binary::Mul => (b, a),
        Binary::Div => (1.0 / b, -y / b),
        Binary::Pow => (b * a.powf(b - 1.0), if a > 0.0 { y * a.ln() } else { 0.0 }),
        Binary::Min => if a <= b { (1.0, 0.0) } else { (0.0, 1.0) },
        Binary::Max => if a >= b { (1.0, 0.0) } else { (0.0, 1.0) },
        Binary::Atan2 => {
            let square = a * a + b * b;
            (b / square, -a / square)
        }
        _ => (0.0, 0.0),
    }
}

/// Binary operators, loosest first. Within a level a longer spelling comes before its prefix.
const LEVELS: [&[(&str, Binary)]; 6] = [
    &[("||", Binary::Or)],
    &[("&&", Binary::And)],
    &[("==", Binary::Eq), ("!=", Binary::Ne), ("<>", Binary::Ne)],
    &[("<=", Binary::Le), (">=", Binary::Ge), ("<", Binary::Lt), (">", Binary::Gt)],
    &[("+", Binary::Add), ("-", Binary::Sub)],
    &[("*", Binary::Mul), ("/", Binary::Div)],
];

struct Parser<'a> {
    text: &'a str,
    rest: &'a str,
    parameters: &'a HashMap<String, f64>,
    nodes: Vec<Node>,
    reads: Vec<Quantity>,
}

impl<'a> Parser<'a> {
    fn push(&mut self, node: Node) -> usize {
        self.nodes.push(node);
        self.nodes.len() - 1
    }

    fn accept(&mut self, token: &str) -> bool {
        self.rest = self.rest.trim_start();
        // "**" is a power, never a product.
        if token == "*" && self.rest.starts_with("**") {
            return false;
        }
        match self.rest.strip_prefix(token) {
            Some(rest) => { self.rest = rest; true }
            None => false,
        }
    }

    fn expect(&mut self, token: &str) -> Result<(), String> {
        if self.accept(token) { Ok(()) } else { Err(format!("'{token}' expected in '{}' at '{}'", self.text, self.rest)) }
    }

    /// The characters up to the first one that `keep` refuses.
    fn take(&mut self, keep: impl Fn(char) -> bool) -> &'a str {
        let end = self.rest.find(|c| !keep(c)).unwrap_or(self.rest.len());
        let (taken, rest) = self.rest.split_at(end);
        self.rest = rest;
        taken
    }

    fn ternary(&mut self) -> Result<usize, String> {
        let condition = self.level(0)?;
        if !self.accept("?") {
            return Ok(condition);
        }
        let yes = self.ternary()?;
        self.expect(":")?;
        let no = self.ternary()?;
        Ok(self.push(Node::Select(condition, yes, no)))
    }

    fn level(&mut self, depth: usize) -> Result<usize, String> {
        let Some(operators) = LEVELS.get(depth) else { return self.sign() };
        let mut left = self.level(depth + 1)?;
        while let Some(&(_, op)) = operators.iter().find(|(token, _)| self.accept(token)) {
            let right = self.level(depth + 1)?;
            left = self.push(Node::Binary(op, left, right));
        }
        Ok(left)
    }

    fn sign(&mut self) -> Result<usize, String> {
        if self.accept("-") {
            let operand = self.sign()?;
            return Ok(self.push(Node::Unary(Unary::Neg, operand)));
        }
        if self.accept("!") {
            let operand = self.sign()?;
            return Ok(self.push(Node::Unary(Unary::Not, operand)));
        }
        if self.accept("+") {
            return self.sign();
        }
        let base = self.primary()?;
        if self.accept("^") || self.accept("**") {
            let exponent = self.sign()?;
            return Ok(self.push(Node::Binary(Binary::Pow, base, exponent)));
        }
        Ok(base)
    }

    fn primary(&mut self) -> Result<usize, String> {
        if self.accept("(") {
            let inner = self.ternary()?;
            self.expect(")")?;
            return Ok(inner);
        }
        // `accept` has skipped the white space.
        match self.rest.chars().next() {
            Some(c) if c.is_ascii_digit() || c == '.' => self.number(),
            Some(c) if c.is_ascii_alphabetic() || c == '_' => self.name(),
            _ => Err(format!("operand expected in '{}' at '{}'", self.text, self.rest)),
        }
    }

    fn number(&mut self) -> Result<usize, String> {
        let start = self.rest;
        self.take(|c| c.is_ascii_digit() || c == '.');
        let exponent = self.rest.strip_prefix(['e', 'E']).map(|r| r.strip_prefix(['+', '-']).unwrap_or(r));
        if let Some(digits) = exponent && digits.starts_with(|c: char| c.is_ascii_digit()) {
            self.rest = digits;
            self.take(|c| c.is_ascii_digit());
        }
        self.take(|c| c.is_ascii_alphanumeric());
        let value = parse_value(&start[..start.len() - self.rest.len()])?;
        Ok(self.push(Node::Const(value)))
    }

    fn name(&mut self) -> Result<usize, String> {
        let name = self.take(|c| c.is_ascii_alphanumeric() || c == '_').to_ascii_lowercase();
        if !self.accept("(") {
            if let Some(&value) = self.parameters.get(&name) {
                return Ok(self.push(Node::Const(value)));
            }
            return match name.as_str() {
                "pi" => Ok(self.push(Node::Const(std::f64::consts::PI))),
                "time" => Ok(self.read(Quantity::Time)),
                _ => Err(format!("unknown parameter '{name}' in '{}'", self.text)),
            };
        }
        if name == "v" || name == "i" {
            let inside = self.take(|c| c != ')').to_string();
            self.expect(")")?;
            let mut names = inside.split(',').map(|n| n.trim().to_string());
            let (first, second) = (names.next().unwrap_or_default(), names.next());
            if first.is_empty() || names.next().is_some() || (name == "i" && second.is_some()) {
                return Err(format!("invalid {name}({inside}) in '{}'", self.text));
            }
            if name == "i" {
                return Ok(self.read(Quantity::Current(first)));
            }
            let positive = self.read(Quantity::Voltage(first));
            let Some(second) = second else { return Ok(positive) };
            let negative = self.read(Quantity::Voltage(second));
            return Ok(self.push(Node::Binary(Binary::Sub, positive, negative)));
        }
        let mut arguments = vec![self.ternary()?];
        while self.accept(",") {
            arguments.push(self.ternary()?);
        }
        self.expect(")")?;
        let node = match (name.as_str(), arguments.as_slice()) {
            ("min", &[a, b]) => Node::Binary(Binary::Min, a, b),
            ("max", &[a, b]) => Node::Binary(Binary::Max, a, b),
            ("pow", &[a, b]) => Node::Binary(Binary::Pow, a, b),
            ("atan2", &[a, b]) => Node::Binary(Binary::Atan2, a, b),
            ("ternary_fcn", &[c, a, b]) => Node::Select(c, a, b),
            (_, &[a]) => Node::Unary(unary_name(&name).ok_or_else(|| format!("unknown function '{name}' in '{}'", self.text))?, a),
            _ => return Err(format!("unknown function '{name}' with {} arguments in '{}'", arguments.len(), self.text)),
        };
        Ok(self.push(node))
    }

    fn read(&mut self, quantity: Quantity) -> usize {
        // Ground is not a variable.
        if matches!(&quantity, Quantity::Voltage(node) if node == "0") {
            return self.push(Node::Const(0.0));
        }
        let input = self.reads.iter().position(|q| *q == quantity).unwrap_or_else(|| {
            self.reads.push(quantity);
            self.reads.len() - 1
        });
        self.push(Node::Read(input))
    }
}

fn unary_name(name: &str) -> Option<Unary> {
    Some(match name {
        "abs" => Unary::Abs,
        "sqrt" => Unary::Sqrt,
        "exp" => Unary::Exp,
        "ln" | "log" => Unary::Ln,
        "log10" => Unary::Log10,
        "sin" => Unary::Sin,
        "cos" => Unary::Cos,
        "tan" => Unary::Tan,
        "asin" => Unary::Asin,
        "acos" => Unary::Acos,
        "atan" => Unary::Atan,
        "sinh" => Unary::Sinh,
        "cosh" => Unary::Cosh,
        "tanh" => Unary::Tanh,
        "u" => Unary::Step,
        "uramp" => Unary::Ramp,
        "sgn" => Unary::Sign,
        "floor" => Unary::Floor,
        "ceil" => Unary::Ceil,
        "int" => Unary::Int,
        _ => return None,
    })
}

/// Rename what an expression reads, for the expansion of a subcircuit.
///
/// `node` gets the names inside `v(...)` and `source` the one inside `i(...)`.
pub fn rename_reads(text: &str, node: impl Fn(&str) -> String, source: impl Fn(&str) -> String) -> String {
    let mut out = String::new();
    let mut rest = text;
    while let Some(c) = rest.chars().next() {
        if !(c.is_ascii_alphanumeric() || c == '_') {
            out.push(c);
            rest = &rest[c.len_utf8()..];
            continue;
        }
        let end = rest.find(|c: char| !(c.is_ascii_alphanumeric() || c == '_')).unwrap_or(rest.len());
        let (word, after) = rest.split_at(end);
        out.push_str(word);
        rest = after;
        let voltage = word.eq_ignore_ascii_case("v");
        if !(voltage || word.eq_ignore_ascii_case("i")) {
            continue;
        }
        if let Some(inside) = after.trim_start().strip_prefix('(') && let Some((names, tail)) = inside.split_once(')') {
            let names: Vec<String> = names.split(',')
                .map(|n| if voltage { node(n.trim()) } else { source(n.trim()) })
                .collect();
            out.push_str(&format!("({})", names.join(",")));
            rest = tail;
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    fn constant(text: &str) -> f64 {
        Expression::constant(text, &HashMap::from([("x".to_string(), 3.0)])).unwrap()
    }

    #[test]
    fn precedence_and_suffixes() {
        assert_eq!(constant("1+2*x"), 7.0);
        assert_eq!(constant("-2^2"), -4.0);
        assert_eq!(constant("2**3*2"), 16.0);
        assert_eq!(constant("8/2/2"), 2.0);
        assert!((constant("10n/2.2k") - 1e-8 / 2200.0).abs() < 1e-24);
        assert_eq!(constant("1e-6*1Meg"), constant("1u*1e6"));
        assert_eq!(constant("x > 0.5 ? 0.02 : 1e9"), 0.02);
        assert_eq!(constant("x < 1 || x == 3 && !0"), 1.0);
        assert_eq!(constant("min(x, max(1, 2))"), 2.0);
    }

    #[test]
    fn errors_are_reported() {
        for text in ["1+", "y", "foo(1)", "(1", "1 2", "1/0", "v(a)"] {
            assert!(Expression::constant(text, &HashMap::new()).is_err(), "{text}");
        }
    }

    #[test]
    fn derivatives_match_differences() {
        let none = HashMap::new();
        for text in [
            "v(a)*v(b)-v(a,b)^3", "min(v(a),v(b))+max(v(a),2)", "tanh(2*(v(a)-v(b)))/v(b)",
            "v(a)>v(b) ? v(a)*2 : sqrt(v(b))", "exp(-v(a))*sin(v(b))", "atan2(v(a),v(b))+ln(v(a))+abs(v(b))",
            "pow(v(a),v(b))",
        ] {
            let e = Expression::parse(text, &none).unwrap();
            assert_eq!(e.reads.len(), 2);
            let mut scratch = Scratch::default();
            for at in [[0.7, 1.3], [1.9, 0.4]] {
                let mut gradient = [0.0; 2];
                e.evaluate(&at, &mut gradient, &mut scratch);
                for i in 0..2 {
                    let (mut up, mut down) = (at, at);
                    up[i] += 1e-6;
                    down[i] -= 1e-6;
                    let slope = (e.evaluate(&up, &mut [], &mut scratch) - e.evaluate(&down, &mut [], &mut scratch)) / 2e-6;
                    assert!((slope - gradient[i]).abs() < 1e-6, "{text} at {at:?}: {slope} {}", gradient[i]);
                }
            }
        }
    }

    #[test]
    fn untaken_branch_has_no_influence() {
        let e = Expression::parse("v(a) > 0 ? v(a) : 1/v(b)", &HashMap::new()).unwrap();
        let mut gradient = [0.0; 2];
        assert_eq!(e.evaluate(&[2.0, 0.0], &mut gradient, &mut Scratch::default()), 2.0);
        assert_eq!(gradient, [1.0, 0.0]);
    }

    #[test]
    fn reads_are_renamed() {
        let text = rename_reads("v(a)+max(V(b, 0),i(v1))*rev(2)", |n| format!("x.{n}"), |n| format!("v.x.{n}"));
        assert_eq!(text, "v(x.a)+max(V(x.b,x.0),i(v.x.v1))*rev(2)");
    }
}
