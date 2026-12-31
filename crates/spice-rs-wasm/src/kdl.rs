//! Minimal KDL reader and SPICE emitter for the docs-site circuit dialect.

use std::collections::{BTreeMap, BTreeSet};

#[derive(Clone, Debug)]
enum Value {
    Str(String),
    Ident(String),
    Bool(bool),
}

impl Value {
    fn as_text(&self) -> String {
        match self {
            Value::Str(s) | Value::Ident(s) => s.clone(),
            Value::Bool(b) => {
                if *b {
                    "true".into()
                } else {
                    "false".into()
                }
            }
        }
    }
    fn as_bool(&self) -> bool {
        match self {
            Value::Bool(b) => *b,
            other => matches!(other.as_text().as_str(), "true" | "#true"),
        }
    }
}

#[derive(Clone, Debug)]
struct Node {
    name: String,
    args: Vec<Value>,
    props: BTreeMap<String, Value>,
    children: Vec<Node>,
}

struct Parser<'a> {
    src: &'a str,
    i: usize,
}

impl<'a> Parser<'a> {
    fn new(src: &'a str) -> Self {
        Self { src, i: 0 }
    }

    fn peek(&self) -> Option<char> {
        self.src[self.i..].chars().next()
    }

    fn bump(&mut self) -> Option<char> {
        let c = self.peek()?;
        self.i += c.len_utf8();
        Some(c)
    }

    fn skip_ws(&mut self) {
        loop {
            while matches!(self.peek(), Some(c) if c.is_whitespace() || c == ';') {
                self.bump();
            }
            if self.src[self.i..].starts_with("//") {
                while let Some(c) = self.bump() {
                    if c == '\n' {
                        break;
                    }
                }
                continue;
            }
            break;
        }
    }

    fn skip_inline_ws(&mut self) {
        while matches!(self.peek(), Some(' ' | '\t' | '\r')) {
            self.bump();
        }
    }

    fn parse_string(&mut self) -> Result<String, String> {
        self.bump();
        let mut out = String::new();
        while let Some(c) = self.bump() {
            if c == '"' {
                return Ok(out);
            }
            if c == '\\' {
                if let Some(n) = self.bump() {
                    out.push(n);
                }
            } else {
                out.push(c);
            }
        }
        Err("unterminated string".into())
    }

    fn parse_ident(&mut self) -> String {
        let start = self.i;
        while matches!(self.peek(), Some(c) if c.is_ascii_alphanumeric() || c == '_' || c == '-' || c == '.')
        {
            self.bump();
        }
        self.src[start..self.i].to_string()
    }

    fn parse_value(&mut self) -> Result<Value, String> {
        self.skip_ws();
        match self.peek() {
            Some('"') => Ok(Value::Str(self.parse_string()?)),
            Some('#') => {
                self.bump();
                let ident = self.parse_ident();
                Ok(Value::Bool(ident == "true"))
            }
            Some(c) if c.is_ascii_alphabetic() || c == '_' || c.is_ascii_digit() || c == '-' => {
                Ok(Value::Ident(self.parse_ident()))
            }
            other => Err(format!("expected value, found {other:?}")),
        }
    }

    fn parse_node(&mut self) -> Result<Option<Node>, String> {
        self.skip_ws();
        if self.peek().is_none() || self.peek() == Some('}') {
            return Ok(None);
        }
        let name = if self.peek() == Some('"') {
            self.parse_string()?
        } else {
            self.parse_ident()
        };
        if name.is_empty() {
            return Err("empty node name".into());
        }
        let mut node = Node {
            name,
            args: Vec::new(),
            props: BTreeMap::new(),
            children: Vec::new(),
        };
        loop {
            self.skip_inline_ws();
            match self.peek() {
                None | Some('}') | Some('{') | Some('\n') | Some(';') => break,
                Some(_) => {
                    // property if ident followed by '='
                    let save = self.i;
                    if matches!(self.peek(), Some(c) if c.is_ascii_alphabetic() || c == '_') {
                        let key = self.parse_ident();
                        self.skip_inline_ws();
                        if self.peek() == Some('=') {
                            self.bump();
                            let val = self.parse_value()?;
                            node.props.insert(key, val);
                            continue;
                        }
                    }
                    self.i = save;
                    node.args.push(self.parse_value()?);
                }
            }
        }
        self.skip_inline_ws();
        if self.peek() == Some(';') {
            self.bump();
        }
        if self.peek() == Some('\n') {
            // A newline ends a node unless a child block follows on the next line.
            let save = self.i;
            self.skip_ws();
            if self.peek() != Some('{') {
                self.i = save;
            }
        }
        if self.peek() == Some('{') {
            self.bump();
            loop {
                self.skip_ws();
                if self.peek() == Some('}') {
                    self.bump();
                    break;
                }
                if let Some(child) = self.parse_node()? {
                    node.children.push(child);
                } else {
                    break;
                }
            }
        }
        Ok(Some(node))
    }

    fn parse_document(&mut self) -> Result<Vec<Node>, String> {
        let mut nodes = Vec::new();
        loop {
            self.skip_ws();
            if self.peek().is_none() {
                break;
            }
            if let Some(n) = self.parse_node()? {
                nodes.push(n);
            } else {
                break;
            }
        }
        Ok(nodes)
    }
}

#[derive(Clone, Debug)]
pub struct KdlNode {
    pub name: String,
    pub ground: bool,
    pub rail: bool,
    pub voltage: Option<String>,
    pub label: Option<String>,
}

#[derive(Clone, Debug)]
pub struct KdlComp {
    pub name: String,
    pub kind: String,
    pub value: Option<String>,
    pub model: Option<String>,
    pub model_params: BTreeMap<String, String>,
    pub ports: Vec<(String, String)>,
}

#[derive(Clone, Debug)]
pub struct KdlCircuit {
    pub title: String,
    pub nodes: Vec<KdlNode>,
    pub comps: Vec<KdlComp>,
}

fn walk_collect(node: &Node, circuit: &mut KdlCircuit) {
    match node.name.as_str() {
        "circuit" => {
            if let Some(arg) = node.args.first() {
                circuit.title = arg.as_text();
            }
            for child in &node.children {
                walk_collect(child, circuit);
            }
        }
        "node" => {
            let name = node
                .args
                .first()
                .map(|v| v.as_text())
                .unwrap_or_else(|| "unnamed".into());
            let role = node.props.get("role").map(|v| v.as_text()).unwrap_or_default();
            circuit.nodes.push(KdlNode {
                name,
                ground: node.props.get("ground").map(|v| v.as_bool()).unwrap_or(false)
                    || role.eq_ignore_ascii_case("ground"),
                rail: node.props.get("rail").map(|v| v.as_bool()).unwrap_or(false)
                    || role.eq_ignore_ascii_case("supply"),
                voltage: node.props.get("voltage").map(|v| v.as_text()),
                label: node.props.get("label").map(|v| v.as_text()),
            });
        }
        "group" => {
            for child in &node.children {
                walk_collect(child, circuit);
            }
        }
        "component" => {
            let name = node
                .args
                .first()
                .map(|v| v.as_text())
                .unwrap_or_else(|| "X".into());
            let kind = node
                .props
                .get("type")
                .map(|v| v.as_text())
                .unwrap_or_else(|| "resistor".into());
            let mut comp = KdlComp {
                name,
                kind,
                value: None,
                model: None,
                model_params: BTreeMap::new(),
                ports: Vec::new(),
            };
            for child in &node.children {
                match child.name.as_str() {
                    "value" => {
                        comp.value = child.args.first().map(|v| v.as_text());
                    }
                    "model" => {
                        comp.model = child.args.first().map(|v| v.as_text());
                        for (k, v) in &child.props {
                            comp.model_params.insert(k.clone(), v.as_text());
                        }
                    }
                    "port" => {
                        let pname = child
                            .args
                            .first()
                            .map(|v| v.as_text())
                            .unwrap_or_default();
                        let net = child
                            .props
                            .get("net")
                            .map(|v| v.as_text())
                            .unwrap_or_else(|| "0".into());
                        comp.ports.push((pname, net));
                    }
                    _ => {}
                }
            }
            circuit.comps.push(comp);
        }
        _ => {
            for child in &node.children {
                walk_collect(child, circuit);
            }
        }
    }
}

pub fn parse_kdl(src: &str) -> Result<KdlCircuit, String> {
    let mut parser = Parser::new(src);
    let nodes = parser.parse_document()?;
    let mut circuit = KdlCircuit {
        title: "circuit".into(),
        nodes: Vec::new(),
        comps: Vec::new(),
    };
    for n in &nodes {
        walk_collect(n, &mut circuit);
    }
    if circuit.comps.is_empty() {
        return Err("KDL circuit has no components".into());
    }
    Ok(circuit)
}

fn spice_net(circuit: &KdlCircuit, net: &str) -> String {
    if circuit
        .nodes
        .iter()
        .any(|n| n.ground && n.name.eq_ignore_ascii_case(net))
        || net == "0"
        || net.eq_ignore_ascii_case("gnd")
    {
        "0".into()
    } else {
        net.to_string()
    }
}

fn port<'a>(comp: &'a KdlComp, names: &[&str]) -> Option<&'a str> {
    for want in names {
        if let Some((_, net)) = comp.ports.iter().find(|(p, _)| p.eq_ignore_ascii_case(want)) {
            return Some(net.as_str());
        }
    }
    None
}

fn two_nets(comp: &KdlComp) -> (String, String) {
    let a = port(comp, &["1", "pos", "p", "anode", "drain"])
        .or_else(|| comp.ports.first().map(|(_, n)| n.as_str()))
        .unwrap_or("0");
    let b = port(comp, &["2", "neg", "n", "cathode", "source"])
        .or_else(|| comp.ports.get(1).map(|(_, n)| n.as_str()))
        .unwrap_or("0");
    (a.to_string(), b.to_string())
}

fn source_spec(value: &str) -> String {
    let v = value.trim();
    let upper = v.to_ascii_uppercase();
    if upper.starts_with("DC ")
        || upper.starts_with("AC ")
        || upper.starts_with("PULSE")
        || upper.starts_with("SIN")
        || upper.starts_with("PWL")
        || upper == "DC"
        || upper == "AC"
    {
        v.to_string()
    } else if upper.contains("HZ") || upper.starts_with("AC") {
        // "AC 5V 60Hz"
        let parts: Vec<&str> = v.split_whitespace().collect();
        if parts.len() >= 3 && parts[0].eq_ignore_ascii_case("AC") {
            let mag = parts[1].trim_end_matches(['V', 'v']);
            let freq = parts[2].trim_end_matches(['H', 'h', 'Z', 'z']);
            format!("DC 0 AC {mag} SIN(0 {mag} {freq})")
        } else {
            format!("DC {v}")
        }
    } else {
        format!("DC {v}")
    }
}

pub fn kdl_to_spice_netlist(circuit: &KdlCircuit, analysis: &str) -> String {
    let mut lines = Vec::new();
    lines.push(circuit.title.clone());
    let mut models: BTreeSet<String> = BTreeSet::new();
    let driven: BTreeSet<String> = circuit
        .comps
        .iter()
        .filter(|c| c.kind == "voltage-source" || c.kind == "vsource")
        .filter_map(|c| port(c, &["pos", "1", "p"]).map(|s| s.to_string()))
        .collect();

    for node in &circuit.nodes {
        if node.rail {
            if let Some(v) = &node.voltage {
                if !driven.contains(&node.name) {
                    let net = spice_net(circuit, &node.name);
                    if net != "0" {
                        lines.push(format!("V{} {} 0 DC {}", node.name, net, v));
                    }
                }
            }
        }
    }

    for comp in &circuit.comps {
        match comp.kind.as_str() {
            "resistor" => {
                let (a, b) = two_nets(comp);
                let val = comp.value.clone().unwrap_or_else(|| "1k".into());
                lines.push(format!(
                    "{} {} {} {}",
                    comp.name,
                    spice_net(circuit, &a),
                    spice_net(circuit, &b),
                    val
                ));
            }
            "capacitor" => {
                let (a, b) = two_nets(comp);
                let val = comp.value.clone().unwrap_or_else(|| "1u".into());
                lines.push(format!(
                    "{} {} {} {}",
                    comp.name,
                    spice_net(circuit, &a),
                    spice_net(circuit, &b),
                    val
                ));
            }
            "inductor" => {
                let (a, b) = two_nets(comp);
                let val = comp.value.clone().unwrap_or_else(|| "1m".into());
                lines.push(format!(
                    "{} {} {} {}",
                    comp.name,
                    spice_net(circuit, &a),
                    spice_net(circuit, &b),
                    val
                ));
            }
            "voltage-source" | "vsource" => {
                let pos = port(comp, &["pos", "1", "p"]).unwrap_or("0");
                let neg = port(comp, &["neg", "2", "n"]).unwrap_or("0");
                let val = source_spec(comp.value.as_deref().unwrap_or("0"));
                lines.push(format!(
                    "{} {} {} {}",
                    comp.name,
                    spice_net(circuit, pos),
                    spice_net(circuit, neg),
                    val
                ));
            }
            "current-source" | "isource" => {
                let pos = port(comp, &["pos", "1", "p"]).unwrap_or("0");
                let neg = port(comp, &["neg", "2", "n"]).unwrap_or("0");
                let val = source_spec(comp.value.as_deref().unwrap_or("0"));
                lines.push(format!(
                    "{} {} {} {}",
                    comp.name,
                    spice_net(circuit, pos),
                    spice_net(circuit, neg),
                    val
                ));
            }
            "diode" => {
                let a = port(comp, &["anode", "1", "pos"]).unwrap_or("0");
                let c = port(comp, &["cathode", "2", "neg"]).unwrap_or("0");
                let model = comp.model.clone().unwrap_or_else(|| "DMOD".into());
                models.insert(format!(".model {model} D (IS=1e-14 N=1)"));
                lines.push(format!(
                    "{} {} {} {}",
                    comp.name,
                    spice_net(circuit, a),
                    spice_net(circuit, c),
                    model
                ));
            }
            "nmos" | "pmos" => {
                let d = port(comp, &["drain", "d"]).unwrap_or("0");
                let g = port(comp, &["gate", "g"]).unwrap_or("0");
                let s = port(comp, &["source", "s"]).unwrap_or("0");
                let b = port(comp, &["bulk", "body", "b"]).unwrap_or(s);
                let default_model = if comp.kind == "pmos" { "PMOS" } else { "NMOS" };
                let model = comp.model.clone().unwrap_or_else(|| default_model.into());
                let mos_type = if comp.kind == "pmos" { "PMOS" } else { "NMOS" };
                let mut params = format!("LEVEL=1");
                if mos_type == "PMOS" {
                    params.push_str(" VTO=-0.7 KP=50u");
                } else {
                    params.push_str(" VTO=0.7 KP=110u");
                }
                for (k, v) in &comp.model_params {
                    if k.eq_ignore_ascii_case("level") {
                        continue;
                    }
                    params.push_str(&format!(" {k}={v}"));
                }
                if let Some(level) = comp.model_params.get("level") {
                    params = params.replacen("LEVEL=1", &format!("LEVEL={level}"), 1);
                }
                models.insert(format!(".model {model} {mos_type} ({params})"));
                lines.push(format!(
                    "{} {} {} {} {} {} W=10u L=1u",
                    comp.name,
                    spice_net(circuit, d),
                    spice_net(circuit, g),
                    spice_net(circuit, s),
                    spice_net(circuit, b),
                    model
                ));
            }
            "npn" | "pnp" => {
                let c = port(comp, &["collector", "c"]).unwrap_or("0");
                let b = port(comp, &["base", "b"]).unwrap_or("0");
                let e = port(comp, &["emitter", "e"]).unwrap_or("0");
                let default_model = if comp.kind == "pnp" { "PNP" } else { "NPN" };
                let model = comp.model.clone().unwrap_or_else(|| default_model.into());
                let kind = if comp.kind == "pnp" { "PNP" } else { "NPN" };
                models.insert(format!(".model {model} {kind} (IS=1e-16 BF=100)"));
                lines.push(format!(
                    "{} {} {} {} {}",
                    comp.name,
                    spice_net(circuit, c),
                    spice_net(circuit, b),
                    spice_net(circuit, e),
                    model
                ));
            }
            "jfet" | "njf" | "pjf" => {
                let d = port(comp, &["drain", "d"]).unwrap_or("0");
                let g = port(comp, &["gate", "g"]).unwrap_or("0");
                let s = port(comp, &["source", "s"]).unwrap_or("0");
                let model = comp.model.clone().unwrap_or_else(|| "NJF".into());
                models.insert(format!(".model {model} NJF (VTO=-2 BETA=1e-3)"));
                lines.push(format!(
                    "{} {} {} {} {}",
                    comp.name,
                    spice_net(circuit, d),
                    spice_net(circuit, g),
                    spice_net(circuit, s),
                    model
                ));
            }
            other => {
                lines.push(format!("* unsupported component type {other} {}", comp.name));
            }
        }
    }
    for m in models {
        lines.push(m);
    }
    lines.push(analysis.to_string());
    lines.push(".end".into());
    lines.join("\n") + "\n"
}

pub fn annotation_nodes(circuit: &KdlCircuit) -> Vec<String> {
    let mut names = Vec::new();
    for n in &circuit.nodes {
        if n.ground {
            continue;
        }
        if n.label.is_some() || !n.rail {
            names.push(n.name.clone());
        }
    }
    names
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn parses_voltage_divider_components() {
        let src = r#"circuit "Voltage Divider" {
    node "vin" label="VDD" rail=#true voltage="10"
    node "gnd" ground=#true
    group "divider" topology="voltage-divider" {
        component "R1" type="resistor" role="divider-upper" {
            value "1k"
            port "1" net="vin"
            port "2" net="vmid"
        }
        component "R2" type="resistor" role="divider-lower" {
            value "1k"
            port "1" net="vmid"
            port "2" net="gnd"
        }
    }
    node "vmid" label="Vmid"
}"#;
        let circuit = parse_kdl(src).expect("parse");
        assert_eq!(circuit.comps.len(), 2);
        let netlist = kdl_to_spice_netlist(&circuit, ".op");
        assert!(netlist.contains("R1"));
        assert!(netlist.contains("Vvin"));
    }

    #[test]
    fn parses_docs_observable_divider() {
        let src = r#"circuit "Voltage Divider" {
    group "divider" {
        component "R1" type="resistor" { value "1k"; port "1" net="vin"; port "2" net="vmid"; place col=0 row=0 }
        component "R2" type="resistor" { value "1k"; port "1" net="vmid"; port "2" net="gnd"; place col=0 row=2 }
    }
    node "vin" role="supply" voltage="10" label="VDD"
    node "gnd" role="ground"
    node "vmid" label="Vmid"
}"#;
        let circuit = parse_kdl(src).expect("parse");
        assert_eq!(circuit.comps.len(), 2);
        assert!(circuit.nodes.iter().any(|n| n.name == "vin" && n.rail));
        let netlist = kdl_to_spice_netlist(&circuit, ".op");
        assert!(netlist.contains("R1 vin vmid 1k"));
        assert!(netlist.contains("Vvin vin 0 DC 10"));
    }
}

pub fn extract_params(circuit: &KdlCircuit) -> Vec<(String, String, String)> {
    let mut out = Vec::new();
    for n in &circuit.nodes {
        if let Some(v) = &n.voltage {
            out.push((n.name.clone(), "voltage".into(), v.clone()));
        }
    }
    for c in &circuit.comps {
        if let Some(v) = &c.value {
            out.push((c.name.clone(), "value".into(), v.clone()));
        }
    }
    out
}
