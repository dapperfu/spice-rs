//! A transient analysis that is stopped, given new sources and continued.

use spice_rs::analysis::transient::Transient;
use spice_rs::parser::parse_netlist;
use spice_rs::runner::{apply_options, prepare};
use spice_rs::waveform::Waveform;
use spice_rs::SimConfig;

const EDGES: [(f64, f64); 9] = [
    (0.0, 0.0), (12e-6, 0.0), (12.01e-6, 3.0), (47e-6, 3.0), (47.01e-6, 1.0),
    (63.2e-6, 1.0), (63.21e-6, 2.5), (63.9e-6, 2.5), (63.91e-6, 0.5),
];

fn deck(source: &str) -> String {
    format!(
        "stepping\nV1 in 0 {source}\nR1 in out 1k\nC1 out 0 5n\nS1 out d in 0 SWT\nR2 d 0 3k\n\
         .model SWT SW(vt=2 vh=0.2 ron=10 roff=1e9)\n.tran 1u 1 0 2u\n.end\n"
    )
}

fn run(netlist: &str, quantum: f64, change_source: bool) -> Vec<(f64, f64)> {
    let mut parsed = parse_netlist(netlist).unwrap();
    let mut config = SimConfig::default();
    apply_options(&mut config, &parsed);
    prepare(&mut parsed, &config).unwrap();
    let out = parsed.circuit.find_node("out").unwrap();
    let source = parsed.circuit.devices.iter().position(|d| d.name() == "V1").unwrap();
    let mut transient = Transient::start(&mut parsed.circuit, &config, 1e-6, 1.0, Some(0.1e-6), 50, false, &[]).unwrap();
    let mut points = vec![(0.0, transient.values()[out])];
    for n in 1..=(100e-6 / quantum).round() as usize {
        let (start, end) = (transient.time(), n as f64 * quantum);
        if change_source {
            // Only the corners of this quantum, and the level it starts at.
            let level = EDGES.iter().rev().find(|(t, _)| *t <= start).unwrap().1;
            let mut pairs = vec![(start, level)];
            pairs.extend(EDGES.iter().filter(|(t, _)| *t > start && *t <= end));
            transient.set_waveform(source, Waveform::Pwl { pairs }).unwrap();
        }
        transient.run_until(end, |t, v| points.push((t, v[out]))).unwrap();
        assert!((transient.time() - end).abs() < 1e-12, "stopped at {} instead of {end}", transient.time());
    }
    points
}

fn at(points: &[(f64, f64)], t: f64) -> f64 {
    let i = points.partition_point(|p| p.0 < t).max(1);
    let ((t0, v0), (t1, v1)) = (points[i - 1], points[i]);
    v0 + (v1 - v0) * (t - t0) / (t1 - t0)
}

#[test]
fn changing_a_source_while_paused_equals_one_waveform() {
    let corners: Vec<String> = EDGES.iter().map(|(t, v)| format!("{t:e} {v}")).collect();
    let whole = run(&deck(&format!("PWL({})", corners.join(" "))), 100e-6, false);
    let pieces = run(&deck("DC 0"), 10e-6, true);
    // Every edge has to be hit at its own time, not at the end of a quantum.
    for (t, _) in &EDGES[1..] {
        assert!(pieces.iter().any(|p| (p.0 - t).abs() < 1e-10), "no time point at {t}");
    }
    for n in 1..100 {
        let t = n as f64 * 1e-6;
        let (a, b) = (at(&whole, t), at(&pieces, t));
        assert!((a - b).abs() < 2e-3, "{t}: {a} {b}");
    }
}

#[test]
fn only_voltage_sources_take_a_waveform() {
    let mut parsed = parse_netlist(&deck("DC 0")).unwrap();
    let config = SimConfig::default();
    prepare(&mut parsed, &config).unwrap();
    let resistor = parsed.circuit.devices.iter().position(|d| d.name() == "R1").unwrap();
    let mut transient = Transient::start(&mut parsed.circuit, &config, 1e-6, 1.0, None, 50, false, &[]).unwrap();
    assert!(transient.set_waveform(resistor, Waveform::Dc(1.0)).is_err());
}

#[test]
fn a_pause_does_not_restart_the_step_control() {
    let netlist = "pause\nV1 in 0 PWL(0 0 1u 1)\nR1 in out 1k\nC1 out 0 1u\n.tran 1u 1 0 20u\n.end\n";
    let mut parsed = parse_netlist(netlist).unwrap();
    let config = SimConfig::default();
    prepare(&mut parsed, &config).unwrap();
    let out = parsed.circuit.find_node("out").unwrap();
    let mut transient = Transient::start(&mut parsed.circuit, &config, 1e-6, 1.0, Some(20e-6), 50, false, &[]).unwrap();
    transient.run_until(1e-3, |_, _| {}).unwrap();
    let before = transient.accepted;
    for n in 1..=50 {
        transient.run_until(1e-3 + n as f64 * 20e-6, |_, _| {}).unwrap();
    }
    assert!((transient.time() - 2e-3).abs() < 1e-12);
    assert!(transient.accepted - before <= 60, "{} steps for 50 quanta", transient.accepted - before);
    let exact = 1.0 - (-(2e-3f64 - 0.5e-6) / 1e-3).exp();
    assert!((transient.values()[out] - exact).abs() < 1e-3, "{} instead of {exact}", transient.values()[out]);
}
