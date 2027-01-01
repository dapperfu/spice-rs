//! spice-eval: compare spice-rs against `/usr/bin/ngspice` 45.2.

use std::collections::{BTreeMap, HashMap};
use std::env;
use std::fs;
use std::io::Write;
use std::path::{Path, PathBuf};
use std::process::Command;

use spice_rs::parser::{parse_netlist, Analysis};
use spice_rs::runner::{
    run_netlist, run_netlist_ac, run_netlist_conductances, run_netlist_dc_op_profiled,
    run_netlist_dc_sweep, run_netlist_params, run_netlist_tran_waveform, run_netlist_translate,
};

const NGSPICE: &str = "/usr/bin/ngspice";

#[derive(Clone, Debug)]
struct CircuitSpec {
    name: String,
    file: String,
    abs: f64,
    rel: f64,
}

#[derive(Clone, Debug)]
struct CircuitResult {
    name: String,
    status: String,
    max_abs: f64,
    max_rel: f64,
    bit_identical: bool,
    detail: Vec<String>,
}

fn eval_root() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("eval")
}

fn parse_args() -> HashMap<String, String> {
    let mut map = HashMap::new();
    for arg in env::args().skip(1) {
        if let Some(rest) = arg.strip_prefix("--") {
            if let Some((k, v)) = rest.split_once('=') {
                map.insert(k.to_string(), v.to_string());
            } else {
                map.insert(rest.to_string(), "1".to_string());
            }
        }
    }
    map
}

fn load_manifest(path: &Path) -> Result<Vec<CircuitSpec>, String> {
    let text = fs::read_to_string(path).map_err(|e| format!("manifest: {e}"))?;
    let mut circuits = Vec::new();
    let mut cur: Option<CircuitSpec> = None;
    for raw in text.lines() {
        let line = raw.trim();
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        if line == "[[circuit]]" {
            if let Some(c) = cur.take() {
                circuits.push(c);
            }
            cur = Some(CircuitSpec {
                name: String::new(),
                file: String::new(),
                abs: 0.01,
                rel: 0.01,
            });
            continue;
        }
        let Some(c) = cur.as_mut() else { continue };
        if let Some((k, v)) = line.split_once('=') {
            let key = k.trim();
            let val = v.trim().trim_matches('"');
            match key {
                "name" => c.name = val.to_string(),
                "file" => c.file = val.to_string(),
                "abs" => c.abs = val.parse().unwrap_or(c.abs),
                "rel" => c.rel = val.parse().unwrap_or(c.rel),
                _ => {}
            }
        }
    }
    if let Some(c) = cur {
        circuits.push(c);
    }
    Ok(circuits)
}

fn inject_ngspice_deck(netlist: &str, names: &[String], analysis: &Analysis) -> String {
    let mut body = String::new();
    for line in netlist.lines() {
        let t = line.trim();
        let u = t.to_ascii_uppercase();
        if u == ".END" || u.starts_with(".END ") {
            continue;
        }
        if u.starts_with(".PRINT") || u.starts_with(".PLOT") || u.starts_with(".CONTROL") {
            continue;
        }
        body.push_str(line);
        body.push('\n');
    }
    body.push_str(".control\nset noaskquit\nset nobreak\n");
    /*
     * Purpose: Compare the internal nodes of devices with series resistance, such as m1#drain.
     * Rationale: ngspice leaves them out of "print all" unless each one is saved by name, and "save all" drops them again.
     * Constraints: Decks without such nodes keep the default save list.
     */
    if names.iter().any(|name| name.starts_with("v(") && name.contains('#')) {
        body.push_str(&format!("save {}\n", names.join(" ")));
    }
    match analysis {
        Analysis::Op => {
            body.push_str("op\nprint all\n");
        }
        _ => {
            body.push_str("run\nprint all\n");
        }
    }
    body.push_str(".endc\n.end\n");
    body
}

fn node_print_names(netlist: &str) -> Vec<String> {
    let Ok(parsed) = parse_netlist(netlist) else {
        return Vec::new();
    };
    parsed
        .circuit
        .nodes
        .iter()
        .enumerate()
        .filter(|(i, _)| *i != 0)
        .map(|(_, n)| {
            if n.node_type == spice_rs::node::NodeType::Voltage {
                format!("v({})", n.name.to_lowercase())
            } else if n.name.to_lowercase().ends_with("#branch") {
                format!("i({})", n.name.trim_end_matches("#branch").to_lowercase())
            } else {
                n.name.to_lowercase()
            }
        })
        .collect()
}

fn run_ngspice(deck: &str) -> Result<String, String> {
    let dir = env::temp_dir();
    let path = dir.join(format!("spice-eval-{}.cir", std::process::id()));
    fs::write(&path, deck).map_err(|e| e.to_string())?;
    let out = Command::new(NGSPICE)
        .args(["-b", path.to_str().unwrap()])
        .output()
        .map_err(|e| format!("failed to spawn {NGSPICE}: {e}"))?;
    let _ = fs::remove_file(&path);
    let mut text = String::from_utf8_lossy(&out.stdout).into_owned();
    text.push_str(&String::from_utf8_lossy(&out.stderr));
    if !out.status.success() && text.trim().is_empty() {
        return Err(format!("ngspice exited {}", out.status));
    }
    Ok(text)
}

fn parse_number(s: &str) -> Option<f64> {
    s.trim().trim_end_matches(',').parse().ok()
}

fn parse_op_output(text: &str) -> HashMap<String, f64> {
    let mut map = HashMap::new();
    for line in text.lines() {
        let line = line.trim();
        if let Some((k, v)) = line.split_once('=') {
            if let Some(val) = parse_number(v) {
                map.insert(normalize_name(k.trim()), val);
            }
            continue;
        }
        let parts: Vec<&str> = line.split_whitespace().collect();
        if parts.len() >= 2 {
            if let Some(val) = parse_number(parts[parts.len() - 1]) {
                let key = parts[0];
                if key.eq_ignore_ascii_case("node")
                    || key.eq_ignore_ascii_case("source")
                    || key.starts_with('-')
                    || key.eq_ignore_ascii_case("index")
                {
                    continue;
                }
                if key.to_ascii_lowercase().starts_with('v')
                    || key.contains('#')
                    || key.chars().next().map(|c| c.is_ascii_alphabetic()).unwrap_or(false)
                {
                    map.insert(normalize_name(key), val);
                }
            }
        }
    }
    map
}

fn normalize_name(name: &str) -> String {
    let n = name.trim().to_ascii_lowercase();
    if let Some(inner) = n.strip_prefix("v(").and_then(|s| s.strip_suffix(')')) {
        return format!("v({inner})");
    }
    if let Some(inner) = n.strip_prefix("i(").and_then(|s| s.strip_suffix(')')) {
        return format!("{inner}#branch");
    }
    n
}

fn skip_table_header(name: &str) -> bool {
    matches!(
        name,
        "time" | "frequency" | "v-sweep" | "i-sweep" | "index" | "temp-sweep"
    )
}

fn parse_row_values(line: &str) -> Option<(usize, Vec<(f64, Option<f64>)>)> {
    let tokens: Vec<&str> = line.split_whitespace().collect();
    if tokens.is_empty() {
        return None;
    }
    let index = tokens[0].parse::<usize>().ok()?;
    let mut values = Vec::new();
    let mut i = 1;
    while i < tokens.len() {
        let tok = tokens[i].trim_end_matches(',');
        let Ok(re) = tok.parse::<f64>() else {
            i += 1;
            continue;
        };
        let mut im = None;
        if tokens[i].ends_with(',') && i + 1 < tokens.len() {
            if let Ok(v) = tokens[i + 1].trim_end_matches(',').parse::<f64>() {
                im = Some(v);
                i += 1;
            }
        }
        values.push((re, im));
        i += 1;
    }
    Some((index, values))
}

fn parse_print_tables(text: &str) -> HashMap<String, f64> {
    struct Table {
        headers: Vec<String>,
        last_index: usize,
        last_vals: Vec<(f64, Option<f64>)>,
    }
    let mut tables: Vec<Table> = Vec::new();
    let mut current: Option<usize> = None;
    for line in text.lines() {
        let t = line.trim();
        if t.starts_with("Index") {
            let headers: Vec<String> = t.split_whitespace().skip(1).map(|s| s.to_string()).collect();
            if let Some(i) = tables.iter().position(|tb| tb.headers == headers) {
                current = Some(i);
            } else {
                tables.push(Table {
                    headers,
                    last_index: 0,
                    last_vals: Vec::new(),
                });
                current = Some(tables.len() - 1);
            }
            continue;
        }
        if t.starts_with("---") || t.is_empty() || t.starts_with("Total ") || t.starts_with("Note:") {
            continue;
        }
        let Some(table_idx) = current else { continue };
        let Some((index, values)) = parse_row_values(t) else { continue };
        let table = &mut tables[table_idx];
        if table.last_vals.is_empty() || index >= table.last_index {
            table.last_index = index;
            table.last_vals = values;
        }
    }
    let mut map = HashMap::new();
    for table in tables {
        for (header, (re, im)) in table.headers.iter().zip(table.last_vals.iter()) {
            let key = normalize_name(header);
            if skip_table_header(&key) {
                continue;
            }
            map.insert(key.clone(), *re);
            if let Some(imag) = im {
                map.insert(format!("{key}-imag"), *imag);
            }
        }
    }
    map
}

fn remap_ngspice_names(
    raw: HashMap<String, f64>,
    parsed: &spice_rs::parser::ParseResult,
) -> HashMap<String, f64> {
    let mut voltage = std::collections::HashSet::new();
    let mut current = std::collections::HashSet::new();
    for (i, node) in parsed.circuit.nodes.iter().enumerate() {
        if i == 0 {
            continue;
        }
        let name = node.name.to_lowercase();
        if node.node_type == spice_rs::node::NodeType::Voltage {
            voltage.insert(name);
        } else {
            current.insert(name);
        }
    }
    let mut map = HashMap::new();
    for (key, val) in raw {
        let imag = key.ends_with("-imag");
        let base = if imag {
            key.trim_end_matches("-imag").to_string()
        } else {
            key.clone()
        };
        let mapped = if let Some(inner) = base.strip_prefix("v(").and_then(|s| s.strip_suffix(')')) {
            format!("v({inner})")
        } else if current.contains(&base) {
            base.clone()
        } else if voltage.contains(&base) {
            format!("v({base})")
        } else if base.contains('#') {
            base.clone()
        } else {
            format!("v({base})")
        };
        let out = if imag { format!("{mapped}-imag") } else { mapped };
        map.insert(out, val);
    }
    map
}

fn compare_maps(
    spice: &HashMap<String, f64>,
    ng: &HashMap<String, f64>,
    abs_tol: f64,
    rel_tol: f64,
) -> (f64, f64, bool, Vec<String>) {
    let mut max_abs: f64 = 0.0;
    let mut max_rel: f64 = 0.0;
    let mut identical = true;
    let mut detail = Vec::new();
    let mut keys: Vec<String> = spice.keys().cloned().collect();
    keys.sort();
    for key in keys {
        let a = spice[&key];
        let Some(&b) = ng.get(&key).or_else(|| {
            // try alternate branch naming
            None
        }) else {
            detail.push(format!("{key}: spice-rs={a:.6e} ngspice=MISSING"));
            max_abs = max_abs.max(abs_tol + 1.0);
            identical = false;
            continue;
        };
        let abs_err = (a - b).abs();
        let rel_err = if b.abs() > 0.0 { abs_err / b.abs() } else { abs_err };
        max_abs = max_abs.max(abs_err);
        max_rel = max_rel.max(rel_err);
        if abs_err > 0.0 {
            identical = false;
        }
        let pass = abs_err <= abs_tol + rel_tol * b.abs();
        detail.push(format!(
            "{key}: spice-rs={a:.6e} ngspice={b:.6e} abs={abs_err:.3e} rel={rel_err:.3e} {}",
            if pass { "PASS" } else { "FAIL" }
        ));
        if !pass {
            max_abs = max_abs.max(abs_err);
        }
    }
    (max_abs, max_rel, identical, detail)
}

fn maps_pass(spice: &HashMap<String, f64>, ng: &HashMap<String, f64>, abs_tol: f64, rel_tol: f64) -> bool {
    for (key, &a) in spice {
        let Some(&b) = ng.get(key) else { return false };
        if (a - b).abs() > abs_tol + rel_tol * b.abs() {
            return false;
        }
    }
    !spice.is_empty()
}

fn evaluate_circuit(spec: &CircuitSpec, netlist: &str, detail_mode: bool) -> CircuitResult {
    let parsed = match parse_netlist(netlist) {
        Ok(p) => p,
        Err(e) => {
            return CircuitResult {
                name: spec.name.clone(),
                status: "ERROR".into(),
                max_abs: 0.0,
                max_rel: 0.0,
                bit_identical: false,
                detail: vec![format!("spice-rs parse error: {e}")],
            };
        }
    };
    let names = node_print_names(netlist);
    let spice = match run_netlist(netlist) {
        Ok((vals, _)) => vals,
        Err(e) => {
            return CircuitResult {
                name: spec.name.clone(),
                status: "ERROR".into(),
                max_abs: 0.0,
                max_rel: 0.0,
                bit_identical: false,
                detail: vec![format!("spice-rs error: {e}")],
            };
        }
    };
    let deck = inject_ngspice_deck(netlist, &names, &parsed.analysis);
    let ng_text = match run_ngspice(&deck) {
        Ok(t) => t,
        Err(e) => {
            return CircuitResult {
                name: spec.name.clone(),
                status: "NG-ERR".into(),
                max_abs: 0.0,
                max_rel: 0.0,
                bit_identical: false,
                detail: vec![e],
            };
        }
    };
    let ng_raw = match parsed.analysis {
        Analysis::Op => parse_op_output(&ng_text),
        _ => {
            let table = parse_print_tables(&ng_text);
            if table.is_empty() {
                parse_op_output(&ng_text)
            } else {
                table
            }
        }
    };
    let ng_map = remap_ngspice_names(ng_raw, &parsed);
    if ng_map.is_empty() {
        return CircuitResult {
            name: spec.name.clone(),
            status: "NG-ERR".into(),
            max_abs: 0.0,
            max_rel: 0.0,
            bit_identical: false,
            detail: vec!["ngspice produced no comparable values".into(), ng_text],
        };
    }
    let (max_abs, max_rel, identical, detail) = compare_maps(&spice, &ng_map, spec.abs, spec.rel);
    let pass = maps_pass(&spice, &ng_map, spec.abs, spec.rel);
    CircuitResult {
        name: spec.name.clone(),
        status: if pass { "PASS".into() } else { "FAIL".into() },
        max_abs,
        max_rel,
        bit_identical: identical && pass,
        detail: if detail_mode || !pass { detail } else { Vec::new() },
    }
}

fn print_summary(results: &[CircuitResult]) {
    println!(
        "{:<52} {:>8} {:>13} {:>13}",
        "Circuit", "Status", "Max AbsErr", "Max RelErr"
    );
    println!("{}", "-".repeat(90));
    let mut pass = 0;
    let mut fail = 0;
    let mut error = 0;
    let mut ngerr = 0;
    let mut identical = 0;
    for r in results {
        println!(
            "{:<52} {:>8} {:>13.3e} {:>13.3e}",
            r.name, r.status, r.max_abs, r.max_rel
        );
        match r.status.as_str() {
            "PASS" => {
                pass += 1;
                if r.bit_identical {
                    identical += 1;
                }
            }
            "FAIL" => fail += 1,
            "NG-ERR" => ngerr += 1,
            _ => error += 1,
        }
        for line in &r.detail {
            println!("    {line}");
        }
    }
    println!();
    println!(
        "{pass} passed, {fail} failed, {error} errors, {ngerr} ngspice errors, {identical} bit-identical"
    );
}

fn save_results(path: &Path, results: &[CircuitResult]) {
    let mut prev: BTreeMap<String, String> = BTreeMap::new();
    if let Ok(text) = fs::read_to_string(path) {
        for line in text.lines() {
            if let Some((n, s)) = line.split_once('\t') {
                prev.insert(n.to_string(), s.to_string());
            }
        }
    }
    if let Ok(mut f) = fs::File::create(path) {
        for r in results {
            let _ = writeln!(f, "{}\t{}", r.name, r.status);
            if prev.get(&r.name).map(|s| s.as_str()) == Some("PASS") && r.status != "PASS" {
                eprintln!("REGRESSION: {} was PASS, now {}", r.name, r.status);
            }
        }
    }
}

fn find_circuit<'a>(circuits: &'a [CircuitSpec], needle: &str) -> Option<&'a CircuitSpec> {
    let n = needle.to_ascii_lowercase();
    circuits
        .iter()
        .find(|c| c.name.to_ascii_lowercase().contains(&n) || c.file.to_ascii_lowercase().contains(&n))
}

fn mode_diverge(spec: &CircuitSpec, netlist: &str, deep: bool) {
    println!("=== diverge{}: {} ===", if deep { "-deep" } else { "" }, spec.name);
    if deep {
        match run_netlist_dc_op_profiled(netlist) {
            Ok((_, snaps)) => {
                println!("spice-rs NR snapshots: {}", snaps.len());
                for s in snaps {
                    println!(
                        "  iter={} mode={:#06x} noncon={} values={:?}",
                        s.iter, s.mode, s.noncon, s.values
                    );
                }
            }
            Err(e) => println!("profile error: {e}"),
        }
        match run_netlist_conductances(netlist) {
            Ok(conds) => {
                for (dev, ps) in conds {
                    println!("  {dev}: {ps:?}");
                }
            }
            Err(e) => println!("conductance error: {e}"),
        }
    }
    let parsed = parse_netlist(netlist);
    match parsed {
        Ok(p) => match p.analysis {
            Analysis::Tran { .. } => match run_netlist_tran_waveform(netlist) {
                Ok((names, wave)) => {
                    println!("spice-rs tran points: {}", wave.times.len());
                    if let (Some(t), Some(v)) = (wave.times.last(), wave.values.last()) {
                        println!("  last t={t} values={v:?} names={names:?}");
                    }
                }
                Err(e) => println!("tran error: {e}"),
            },
            Analysis::Ac { .. } => match run_netlist_ac(netlist) {
                Ok(ac) => println!("spice-rs ac points: {}", ac.frequencies.len()),
                Err(e) => println!("ac error: {e}"),
            },
            Analysis::DcSweep { .. } => match run_netlist_dc_sweep(netlist) {
                Ok(dc) => println!("spice-rs dc sweep points: {}", dc.sweep_values.len()),
                Err(e) => println!("dc error: {e}"),
            },
            _ => {}
        },
        Err(e) => println!("parse error: {e}"),
    }
    let result = evaluate_circuit(spec, netlist, true);
    print_summary(&[result]);
}

fn mode_check_params(circuits: &[CircuitSpec], root: &Path) {
    for spec in circuits {
        let path = root.join(&spec.file);
        let Ok(netlist) = fs::read_to_string(&path) else { continue };
        println!("== {} ==", spec.name);
        match run_netlist_params(&netlist) {
            Ok(params) => {
                for (dev, ps) in params {
                    print!("  {dev}:");
                    for (k, v) in ps {
                        print!(" {k}={v}");
                    }
                    println!();
                }
            }
            Err(e) => println!("  parse error: {e}"),
        }
    }
}

fn mode_check_translate(circuits: &[CircuitSpec], root: &Path) {
    for spec in circuits {
        let path = root.join(&spec.file);
        let Ok(netlist) = fs::read_to_string(&path) else { continue };
        match run_netlist_translate(&netlist) {
            Ok(map) => println!("{} translate={map:?}", spec.name),
            Err(e) => println!("{} translate error: {e}", spec.name),
        }
    }
}

fn main() {
    let args = parse_args();
    let root = eval_root();
    let manifest = root.join("manifest.toml");
    let circuits = match load_manifest(&manifest) {
        Ok(c) => c,
        Err(e) => {
            eprintln!("{e}");
            std::process::exit(1);
        }
    };

    if args.contains_key("check-params") {
        mode_check_params(&circuits, &root);
        return;
    }
    if args.contains_key("check-translate") {
        mode_check_translate(&circuits, &root);
        return;
    }
    if let Some(name) = args.get("diverge") {
        if let Some(spec) = find_circuit(&circuits, name) {
            let netlist = fs::read_to_string(root.join(&spec.file)).unwrap_or_default();
            mode_diverge(spec, &netlist, false);
        } else {
            eprintln!("circuit not found: {name}");
        }
        return;
    }
    if let Some(name) = args.get("diverge-deep") {
        if let Some(spec) = find_circuit(&circuits, name) {
            let netlist = fs::read_to_string(root.join(&spec.file)).unwrap_or_default();
            mode_diverge(spec, &netlist, true);
        } else {
            eprintln!("circuit not found: {name}");
        }
        return;
    }
    if let Some(name) = args.get("trace").or_else(|| args.get("profile")) {
        if let Some(spec) = find_circuit(&circuits, name) {
            let netlist = fs::read_to_string(root.join(&spec.file)).unwrap_or_default();
            match run_netlist_dc_op_profiled(&netlist) {
                Ok((_, snaps)) => {
                    for s in snaps {
                        println!("iter={} values={:?}", s.iter, s.values);
                    }
                }
                Err(e) => eprintln!("{e}"),
            }
        }
        return;
    }

    let filter = args.get("filter").map(|s| s.to_ascii_lowercase());
    let detail = args.contains_key("detail");
    let mut results = Vec::new();
    for spec in &circuits {
        if let Some(f) = &filter {
            if !spec.name.to_ascii_lowercase().contains(f) && !spec.file.to_ascii_lowercase().contains(f)
            {
                continue;
            }
        }
        let path = root.join(&spec.file);
        let netlist = match fs::read_to_string(&path) {
            Ok(t) => t,
            Err(e) => {
                results.push(CircuitResult {
                    name: spec.name.clone(),
                    status: "ERROR".into(),
                    max_abs: 0.0,
                    max_rel: 0.0,
                    bit_identical: false,
                    detail: vec![format!("read {}: {e}", path.display())],
                });
                continue;
            }
        };
        results.push(evaluate_circuit(spec, &netlist, detail));
    }
    print_summary(&results);
    if filter.is_none() {
        save_results(&root.join("results.txt"), &results);
    }
}
