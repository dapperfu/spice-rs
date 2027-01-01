//! What ngspice does with a netlist before it parses devices: `.include` files and parameters.

use std::collections::HashMap;
use std::path::Path;

use crate::expression::Expression;

/// Read a netlist file with the files it includes, as one text.
///
/// The path of an included file is relative to the file that includes it.
pub fn read_netlist(path: &Path) -> Result<String, String> {
    let mut out = String::new();
    include(path, 0, &mut out)?;
    Ok(out)
}

fn include(path: &Path, depth: usize, out: &mut String) -> Result<(), String> {
    const DEEPEST: usize = 20;
    if depth > DEEPEST {
        return Err(format!("{}: includes itself", path.display()));
    }
    let text = std::fs::read_to_string(path).map_err(|e| format!("{}: {e}", path.display()))?;
    for line in text.lines() {
        let mut words = line.split_whitespace();
        if words.next().is_some_and(|w| w.eq_ignore_ascii_case(".include") || w.eq_ignore_ascii_case(".inc")) {
            let name = words.next().ok_or_else(|| format!("{}: .include without a file", path.display()))?;
            let name = name.trim_matches(['"', '\'']);
            include(&path.parent().unwrap_or(Path::new("")).join(name), depth + 1, out)?;
        } else {
            out.push_str(line);
            out.push('\n');
        }
    }
    Ok(())
}

/// Parameters by lower-case name.
pub type Parameters = HashMap<String, f64>;

/// Split `name=value` pairs. A value is a word, or anything inside `{...}` or quotes.
pub fn assignments(text: &str) -> Result<Vec<(String, String)>, String> {
    let mut pairs = Vec::new();
    let mut rest = text.trim_start();
    while !rest.is_empty() {
        let (name, after) = rest.split_once('=').ok_or_else(|| format!("name=value expected at '{rest}'"))?;
        let name = name.trim();
        if name.is_empty() || name.contains(char::is_whitespace) {
            return Err(format!("name=value expected at '{rest}'"));
        }
        let after = after.trim_start();
        let (value, tail) = match after.chars().next() {
            Some(open @ ('{' | '\'')) => {
                let close = if open == '{' { '}' } else { '\'' };
                after[1..].split_once(close).ok_or_else(|| format!("'{close}' missing in '{text}'"))?
            }
            _ => after.split_at(after.find(char::is_whitespace).unwrap_or(after.len())),
        };
        pairs.push((name.to_lowercase(), value.to_string()));
        rest = tail.trim_start();
    }
    Ok(pairs)
}

/// Apply a `.param` line. A parameter may use those defined before it.
pub fn define(line: &str, parameters: &mut Parameters) -> Result<(), String> {
    let text = line.trim().split_once(char::is_whitespace).map_or("", |(_, rest)| rest);
    for (name, value) in assignments(text)? {
        let value = Expression::constant(&value, parameters).map_err(|e| format!("{e} in: {line}"))?;
        parameters.insert(name, value);
    }
    Ok(())
}

pub fn is_param(line: &str) -> bool {
    line.split_whitespace().next().is_some_and(|w| w.eq_ignore_ascii_case(".param"))
}

/// Replace every `{expression}` in a line by its value.
pub fn substitute(line: &str, parameters: &Parameters) -> Result<String, String> {
    let mut out = String::new();
    let mut rest = line;
    while let Some((before, after)) = rest.split_once('{') {
        let (expression, tail) = after.split_once('}').ok_or_else(|| format!("'}}' missing in: {line}"))?;
        let value = Expression::constant(expression, parameters).map_err(|e| format!("{e} in: {line}"))?;
        out.push_str(before);
        out.push_str(&format!("{value:e}"));
        rest = tail;
    }
    out.push_str(rest);
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn parameters_build_on_each_other() {
        let mut p = Parameters::new();
        define(".param a=2k b={a > 1 ? 3 : 4} c='a*b'", &mut p).unwrap();
        assert_eq!(p["c"], 6000.0);
        assert_eq!(substitute("R1 a 0 {c/a} ; {b}", &p).unwrap(), "R1 a 0 3e0 ; 3e0");
        assert!(define(".param d={e}", &mut p).is_err());
        assert!(substitute("R1 a 0 {c", &p).is_err());
    }
}
