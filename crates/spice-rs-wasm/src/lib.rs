//! wasm-bindgen SimulationEngine matching the docs-observable API.

mod kdl;

use std::collections::HashMap;

use serde::Deserialize;
use serde_json::{json, Map, Value};
use wasm_bindgen::prelude::*;

use spice_rs::parser::{parse_netlist, Analysis};
use spice_rs::runner::{
    run_netlist, run_netlist_ac, run_netlist_dc_sweep, run_netlist_eqmap, run_netlist_tran_waveform,
};

fn js_err(msg: impl ToString) -> JsError {
    JsError::new(&msg.to_string())
}

fn json_escape_map(map: &HashMap<String, f64>) -> Map<String, Value> {
    let mut out = Map::new();
    for (k, v) in map {
        out.insert(k.clone(), json!(v));
    }
    out
}

fn dc_nodes_json(netlist: &str) -> Result<String, String> {
    let (vals, _) = run_netlist(netlist)?;
    let mut nodes = Map::new();
    for (k, v) in vals {
        let name = if let Some(inner) = k.strip_prefix("v(").and_then(|s| s.strip_suffix(')')) {
            inner.to_string()
        } else {
            k
        };
        nodes.insert(name, json!(v));
    }
    Ok(json!({ "nodes": nodes }).to_string())
}

fn tran_json(netlist: &str) -> Result<String, String> {
    let (names, wave) = run_netlist_tran_waveform(netlist)?;
    let mut signals = Map::new();
    for (i, name) in names.iter().enumerate() {
        if i == 0 {
            continue;
        }
        let series: Vec<f64> = wave
            .values
            .iter()
            .map(|row| row.get(i).copied().unwrap_or(0.0))
            .collect();
        signals.insert(name.clone(), json!(series));
    }
    Ok(json!({
        "times": wave.times,
        "signals": signals,
        "names": names.into_iter().filter(|n| n != "gnd").collect::<Vec<_>>(),
        "accepted": wave.accepted,
        "rejected": wave.rejected,
    })
    .to_string())
}

fn dc_sweep_json(netlist: &str) -> Result<String, String> {
    let wave = run_netlist_dc_sweep(netlist)?;
    Ok(json!({
        "sweep_values": wave.sweep_values,
        "signals": wave.signals,
        "names": wave.names,
    })
    .to_string())
}

fn ac_json(netlist: &str) -> Result<String, String> {
    let wave = run_netlist_ac(netlist)?;
    let mut mag = Map::new();
    let mut phase = Map::new();
    for name in &wave.names {
        let re = wave.signals_re.get(name).cloned().unwrap_or_default();
        let im = wave.signals_im.get(name).cloned().unwrap_or_default();
        let m: Vec<f64> = re
            .iter()
            .zip(im.iter())
            .map(|(r, i)| (r * r + i * i).sqrt())
            .collect();
        let p: Vec<f64> = re
            .iter()
            .zip(im.iter())
            .map(|(r, i)| i.atan2(*r).to_degrees())
            .collect();
        mag.insert(name.clone(), json!(m));
        phase.insert(name.clone(), json!(p));
    }
    Ok(json!({
        "frequencies": wave.frequencies,
        "signals_re": wave.signals_re,
        "signals_im": wave.signals_im,
        "signals_mag": mag,
        "signals_phase": phase,
        "names": wave.names,
    })
    .to_string())
}

fn simulate_json(netlist: &str) -> Result<String, String> {
    let parsed = parse_netlist(netlist)?;
    match parsed.analysis {
        Analysis::Tran { .. } => {
            let mut v: Value = serde_json::from_str(&tran_json(netlist)?).map_err(|e| e.to_string())?;
            v["analysis"] = json!("Tran");
            Ok(v.to_string())
        }
        Analysis::DcSweep { .. } => {
            let mut v: Value =
                serde_json::from_str(&dc_sweep_json(netlist)?).map_err(|e| e.to_string())?;
            v["analysis"] = json!("DcSweep");
            Ok(v.to_string())
        }
        Analysis::Ac { .. } => {
            let mut v: Value = serde_json::from_str(&ac_json(netlist)?).map_err(|e| e.to_string())?;
            v["analysis"] = json!("Ac");
            Ok(v.to_string())
        }
        _ => {
            let mut v: Value = serde_json::from_str(&dc_nodes_json(netlist)?).map_err(|e| e.to_string())?;
            v["analysis"] = json!("Op");
            Ok(v.to_string())
        }
    }
}

fn spice_from_kdl(kdl_src: &str, analysis: &str) -> Result<(kdl::KdlCircuit, String), String> {
    let circuit = kdl::parse_kdl(kdl_src)?;
    let netlist = kdl::kdl_to_spice_netlist(&circuit, analysis);
    Ok((circuit, netlist))
}

fn measures_from_nodes(circuit: &kdl::KdlCircuit, nodes: &Map<String, Value>) -> Vec<Value> {
    let mut measures = Vec::new();
    for name in kdl::annotation_nodes(circuit) {
        let key = name.to_lowercase();
        let value = nodes
            .get(&name)
            .or_else(|| nodes.get(&key))
            .and_then(|v| v.as_f64())
            .unwrap_or(0.0);
        let label = circuit
            .nodes
            .iter()
            .find(|n| n.name == name)
            .and_then(|n| n.label.clone())
            .unwrap_or_else(|| name.clone());
        measures.push(json!({"label": label, "value": value, "unit": "V", "kind": "voltage"}));
    }
    measures
}

#[derive(Deserialize)]
struct BuilderConfig {
    kdl: String,
    #[serde(default)]
    sources: HashMap<String, Value>,
    #[serde(default)]
    analysis: Value,
    #[serde(default)]
    ic: HashMap<String, f64>,
    #[serde(default)]
    measures: Vec<Value>,
    #[serde(default)]
    render_svg: bool,
}

fn analysis_directive(analysis: &Value) -> String {
    if analysis.as_str() == Some("op") || analysis.get("op").is_some() {
        return ".op".into();
    }
    if let Some(tran) = analysis.get("tran") {
        let step = tran.get("step").and_then(|v| v.as_f64()).unwrap_or(1e-6);
        let stop = tran.get("stop").and_then(|v| v.as_f64()).unwrap_or(1e-3);
        let uic = tran.get("uic").and_then(|v| v.as_bool()).unwrap_or(false);
        return if uic {
            format!(".tran {step} {stop} uic")
        } else {
            format!(".tran {step} {stop}")
        };
    }
    if let Some(dc) = analysis.get("dc_sweep") {
        let src = dc.get("src").and_then(|v| v.as_str()).unwrap_or("V1");
        let start = dc.get("start").and_then(|v| v.as_f64()).unwrap_or(0.0);
        let stop = dc.get("stop").and_then(|v| v.as_f64()).unwrap_or(5.0);
        let step = dc.get("step").and_then(|v| v.as_f64()).unwrap_or(0.1);
        return format!(".dc {src} {start} {stop} {step}");
    }
    if let Some(ac) = analysis.get("ac") {
        let sweep = ac.get("sweep").and_then(|v| v.as_str()).unwrap_or("dec");
        let npts = ac.get("npts").and_then(|v| v.as_u64()).unwrap_or(20);
        let fstart = ac.get("fstart").and_then(|v| v.as_f64()).unwrap_or(1.0);
        let fstop = ac.get("fstop").and_then(|v| v.as_f64()).unwrap_or(1e6);
        return format!(".ac {sweep} {npts} {fstart} {fstop}");
    }
    ".op".into()
}

fn source_name_matches(line_name: &str, refdes: &str) -> bool {
    if line_name.eq_ignore_ascii_case(refdes) {
        return true;
    }
    let ln = line_name.to_ascii_lowercase();
    let rd = refdes.to_ascii_lowercase();
    ln.trim_start_matches('v') == rd.trim_start_matches('v')
}

/// The SPICE waveform of a source requested through the builder, or None when the request has none.
fn builder_waveform(spec: &Value) -> Option<String> {
    Some(if let Some(dc) = spec.get("dc") {
        format!("DC {}", dc)
    } else if let Some(pulse) = spec.get("pulse") {
        format!(
            "PULSE({} {} {} {} {} {} {})",
            pulse.get("v1").unwrap_or(&json!(0)),
            pulse.get("v2").unwrap_or(&json!(5)),
            pulse.get("td").unwrap_or(&json!(0)),
            pulse.get("tr").unwrap_or(&json!(1e-9)),
            pulse.get("tf").unwrap_or(&json!(1e-9)),
            pulse.get("pw").unwrap_or(&json!(1e-3)),
            pulse.get("per").unwrap_or(&json!(2e-3)),
        )
    } else if let Some(sine) = spec.get("sine") {
        format!(
            "SIN({} {} {} {} {} {})",
            sine.get("vo").unwrap_or(&json!(0)),
            sine.get("va").unwrap_or(&json!(1)),
            sine.get("freq").unwrap_or(&json!(1000)),
            sine.get("td").unwrap_or(&json!(0)),
            sine.get("theta").unwrap_or(&json!(0)),
            sine.get("phase").unwrap_or(&json!(0)),
        )
    } else if let Some(ac) = spec.get("ac") {
        format!(
            "DC {} AC {}",
            ac.get("dc").unwrap_or(&json!(0)),
            ac.get("mag").unwrap_or(&json!(1))
        )
    } else {
        return None;
    })
}

fn apply_builder_sources(netlist: &str, sources: &HashMap<String, Value>) -> String {
    if sources.is_empty() {
        return netlist.to_string();
    }
    let mut out = Vec::new();
    for line in netlist.lines() {
        let mut replaced = false;
        for (refdes, spec) in sources {
            let line_name = line.split_whitespace().next().unwrap_or("");
            if source_name_matches(line_name, refdes) {
                let parts: Vec<&str> = line.split_whitespace().collect();
                if parts.len() >= 3 {
                    let wave = builder_waveform(spec).unwrap_or_else(|| parts[3..].join(" "));
                    out.push(format!("{} {} {} {}", parts[0], parts[1], parts[2], wave));
                    replaced = true;
                    break;
                }
            }
        }
        if !replaced {
            out.push(line.to_string());
        }
    }
    // A source that the circuit does not draw drives the net of the same name. It goes after the title line.
    let mut missing: Vec<String> = sources
        .iter()
        .filter(|(refdes, _)| {
            !netlist.lines().skip(1).any(|line| source_name_matches(line.split_whitespace().next().unwrap_or(""), refdes))
        })
        .filter_map(|(refdes, spec)| {
            let net = refdes.to_ascii_lowercase();
            let used = netlist
                .lines()
                .skip(1)
                .filter(|line| !line.starts_with('.'))
                .any(|line| line.split_whitespace().skip(1).any(|word| word.eq_ignore_ascii_case(&net)));
            let wave = builder_waveform(spec).filter(|_| used && net.starts_with('v'))?;
            Some(format!("{refdes} {net} 0 {wave}"))
        })
        .collect();
    missing.sort();
    let after_title = out.len().min(1);
    out.splice(after_title..after_title, missing);
    let mut text = out.join("\n");
    text.push('\n');
    text
}

fn apply_ic(netlist: &str, ic: &HashMap<String, f64>) -> String {
    if ic.is_empty() {
        return netlist.to_string();
    }
    let mut text = String::new();
    for line in netlist.lines() {
        if line.trim().eq_ignore_ascii_case(".end") {
            continue;
        }
        text.push_str(line);
        text.push('\n');
    }
    for (node, val) in ic {
        text.push_str(&format!(".ic v({node})={val}\n"));
    }
    text.push_str(".end\n");
    text
}

fn parse_eng(text: &str) -> f64 {
    let s = text.trim();
    let lower = s.to_ascii_lowercase();
    let suffixes = [
        ("meg", 1e6),
        ("t", 1e12),
        ("g", 1e9),
        ("k", 1e3),
        ("m", 1e-3),
        ("u", 1e-6),
        ("n", 1e-9),
        ("p", 1e-12),
        ("f", 1e-15),
    ];
    for (suf, mult) in suffixes {
        if lower.ends_with(suf) {
            return s[..s.len() - suf.len()].parse::<f64>().unwrap_or(0.0) * mult;
        }
    }
    s.parse().unwrap_or(0.0)
}

fn node_voltage(result: &Value, net: &str) -> f64 {
    let key = net.to_ascii_lowercase();
    if let Some(nodes) = result.get("nodes").and_then(|v| v.as_object()) {
        if let Some(v) = nodes.get(net).or_else(|| nodes.get(&key)).and_then(|v| v.as_f64()) {
            return v;
        }
    }
    if let Some(signals) = result.get("signals").or_else(|| result.get("signals_mag")).and_then(|v| v.as_object()) {
        let name = format!("v({key})");
        if let Some(arr) = signals.get(&name).and_then(|v| v.as_array()) {
            return arr.last().and_then(|v| v.as_f64()).unwrap_or(0.0);
        }
    }
    0.0
}

fn builder_measures(circuit: &kdl::KdlCircuit, requested: &[Value], result: &Value) -> Vec<Value> {
    if requested.is_empty() {
        return measures_from_nodes(
            circuit,
            result.get("nodes").and_then(|v| v.as_object()).unwrap_or(&Map::new()),
        );
    }
    let mut out = Vec::new();
    for m in requested {
        let label = m.get("label").and_then(|v| v.as_str()).unwrap_or("").to_string();
        let kind = m.get("kind").and_then(|v| v.as_str()).unwrap_or("voltage");
        if kind == "voltage" {
            let net = m.get("net").and_then(|v| v.as_str()).unwrap_or("");
            out.push(json!({"label": label, "value": node_voltage(result, net), "unit": "V", "kind": "voltage"}));
        } else if kind == "current" {
            let comp_name = m.get("component").and_then(|v| v.as_str()).unwrap_or("");
            let mut current = 0.0;
            if let Some(comp) = circuit.comps.iter().find(|c| c.name.eq_ignore_ascii_case(comp_name)) {
                if comp.kind == "resistor" {
                    let r = parse_eng(comp.value.as_deref().unwrap_or("1"));
                    let a = comp.ports.iter().find(|(p, _)| p == "1").map(|(_, n)| n.as_str()).unwrap_or("0");
                    let b = comp.ports.iter().find(|(p, _)| p == "2").map(|(_, n)| n.as_str()).unwrap_or("0");
                    let va = if a.eq_ignore_ascii_case("gnd") { 0.0 } else { node_voltage(result, a) };
                    let vb = if b.eq_ignore_ascii_case("gnd") { 0.0 } else { node_voltage(result, b) };
                    if r != 0.0 {
                        current = (va - vb) / r;
                    }
                }
            }
            out.push(json!({"label": label, "value": current, "unit": "A", "kind": "current"}));
        } else {
            out.push(json!({"label": label, "value": 0.0, "unit": "", "kind": kind}));
        }
    }
    out
}

#[wasm_bindgen]
pub struct SimulationEngine {}

#[wasm_bindgen]
impl SimulationEngine {
    #[wasm_bindgen(constructor)]
    pub fn new() -> SimulationEngine {
        SimulationEngine {}
    }

    pub fn dc_op(&self, netlist: &str) -> Result<String, JsError> {
        dc_nodes_json(netlist).map_err(js_err)
    }

    pub fn tran(&self, netlist: &str) -> Result<String, JsError> {
        tran_json(netlist).map_err(js_err)
    }

    pub fn dc_sweep(&self, netlist: &str) -> Result<String, JsError> {
        dc_sweep_json(netlist).map_err(js_err)
    }

    pub fn ac(&self, netlist: &str) -> Result<String, JsError> {
        ac_json(netlist).map_err(js_err)
    }

    pub fn simulate(&self, netlist: &str) -> Result<String, JsError> {
        simulate_json(netlist).map_err(js_err)
    }

    pub fn parse_nodes(&self, netlist: &str) -> Result<String, JsError> {
        let eqs = run_netlist_eqmap(netlist).map_err(js_err)?;
        let arr: Vec<Value> = eqs
            .into_iter()
            .map(|(eq, name, kind)| {
                json!({
                    "eq": eq,
                    "name": name,
                    "node_type": if kind == "V" { "voltage" } else { "current" },
                })
            })
            .collect();
        Ok(Value::Array(arr).to_string())
    }

    pub fn kdl_to_spice(&self, kdl_src: &str) -> Result<String, JsError> {
        let (circuit, netlist) = spice_from_kdl(kdl_src, ".op").map_err(js_err)?;
        Ok(json!({
            "netlist": netlist,
            "annotation_nodes": kdl::annotation_nodes(&circuit),
        })
        .to_string())
    }

    pub fn kdl_to_svg(&self, kdl_src: &str) -> Result<String, JsError> {
        let (_, netlist) = spice_from_kdl(kdl_src, ".op").map_err(js_err)?;
        Ok(schematic_layout::netlist_to_svg(&netlist))
    }

    pub fn kdl_extract_params(&self, kdl_src: &str) -> Result<String, JsError> {
        let circuit = kdl::parse_kdl(kdl_src).map_err(js_err)?;
        let arr: Vec<Value> = kdl::extract_params(&circuit)
            .into_iter()
            .map(|(ref_des, kind, current)| json!({"ref_des": ref_des, "kind": kind, "current": current}))
            .collect();
        Ok(Value::Array(arr).to_string())
    }

    pub fn simulate_circuit(&self, kdl_src: &str) -> Result<String, JsError> {
        let (circuit, netlist) = spice_from_kdl(kdl_src, ".op").map_err(js_err)?;
        let svg = schematic_layout::netlist_to_svg(&netlist);
        let nodes_json = dc_nodes_json(&netlist).map_err(js_err)?;
        let parsed: Value = serde_json::from_str(&nodes_json).map_err(|e| js_err(e))?;
        let nodes = parsed
            .get("nodes")
            .and_then(|v| v.as_object())
            .cloned()
            .unwrap_or_default();
        Ok(json!({
            "svg": svg,
            "measures": measures_from_nodes(&circuit, &nodes),
            "netlist": netlist,
        })
        .to_string())
    }

    pub fn simulate_builder(&self, json_config: &str) -> Result<String, JsError> {
        let cfg: BuilderConfig = serde_json::from_str(json_config).map_err(|e| js_err(e))?;
        let directive = analysis_directive(&cfg.analysis);
        let (circuit, mut netlist) = spice_from_kdl(&cfg.kdl, &directive).map_err(js_err)?;
        netlist = apply_builder_sources(&netlist, &cfg.sources);
        netlist = apply_ic(&netlist, &cfg.ic);
        let mut result: Value =
            serde_json::from_str(&simulate_json(&netlist).map_err(js_err)?).map_err(|e| js_err(e))?;
        if cfg.render_svg {
            result["svg"] = json!(schematic_layout::netlist_to_svg(&netlist));
        }
        result["netlist"] = json!(netlist);
        result["measures"] = json!(builder_measures(&circuit, &cfg.measures, &result));
        Ok(result.to_string())
    }
}

impl Default for SimulationEngine {
    fn default() -> Self {
        Self::new()
    }
}

// silence unused helper in native builds
#[allow(dead_code)]
fn _keep_json_escape(map: &HashMap<String, f64>) -> Map<String, Value> {
    json_escape_map(map)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn builder_adds_a_source_that_the_circuit_does_not_draw() {
        let kdl = r#"circuit "RC Filter" {
            group "rc" {
                component "R1" type="resistor" { value "1k"; port "1" net="vin"; port "2" net="vout" }
                component "C1" type="capacitor" { value "1n"; port "1" net="vout"; port "2" net="gnd" }
            }
            node "gnd" role="ground"
            node "vout" label="Vout"
        }"#;
        let config = json!({
            "kdl": kdl,
            "sources": {"VIN": {"ac": {"dc": 0, "mag": 1, "phase": 0}}},
            "analysis": {"ac": {"sweep": "dec", "npts": 20, "fstart": 1, "fstop": 1e7}},
            "measures": [{"label": "Vout", "kind": "voltage", "net": "vout"}],
        });
        let Ok(text) = SimulationEngine::new().simulate_builder(&config.to_string()) else { panic!("analysis failed") };
        let result: Value = serde_json::from_str(&text).unwrap();
        let magnitudes = result["signals_mag"]["v(vout)"].as_array().unwrap();
        assert_eq!(&result["measures"][0]["value"], magnitudes.last().unwrap());
        for (f, mag) in result["frequencies"].as_array().unwrap().iter().zip(magnitudes) {
            let wrc = 2.0 * std::f64::consts::PI * f.as_f64().unwrap() * 1e-6;
            assert!((mag.as_f64().unwrap() - 1.0 / (1.0 + wrc * wrc).sqrt()).abs() < 1e-9);
        }
    }

    #[test]
    fn builder_replaces_a_source_that_the_circuit_draws() {
        let sources = HashMap::from([("VIN".to_string(), json!({"dc": 2}))]);
        let text = apply_builder_sources("T\nVin vin 0 DC 1\nR1 vin 0 1k\n.op\n.end\n", &sources);
        assert_eq!(text, "T\nVin vin 0 DC 2\nR1 vin 0 1k\n.op\n.end\n");
    }
}
