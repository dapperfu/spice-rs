//! Run a deck through spice-rs, timing the analysis only.

use std::collections::HashMap;
use std::time::Instant;

use spice_rs::SimConfig;
use spice_rs::analysis::{ac::ac_analysis, dc::dc_sweep, transient::transient};
use spice_rs::node::NodeType;
use spice_rs::parser::{Analysis, parse_netlist, resolve_coupled_inductors};
use spice_rs::runner::apply_options;

use crate::Run;
use crate::waveform::Waveforms;

pub fn run(deck: &str) -> Result<Run, String> {
    let mut parsed = parse_netlist(deck)?;
    let mut config = SimConfig::default();
    apply_options(&mut config, &parsed);
    parsed.circuit.setup();
    resolve_coupled_inductors(&mut parsed.circuit, &parsed.k_specs)?;
    parsed.circuit.temperature(&config);

    let circuit = &mut parsed.circuit;
    let start = Instant::now();
    let (axis, rows) = match &parsed.analysis {
        Analysis::Tran { step, stop, max_step, uic } => {
            let r = transient(circuit, &config, *step, *stop, *max_step, 50, *uic, &parsed.ic_nodes)
                .map_err(|e| e.to_string())?;
            (r.times, r.values)
        }
        Analysis::Ac { sweep_type, num_points, fstart, fstop } => {
            let r = ac_analysis(circuit, &config, *sweep_type, *num_points, *fstart, *fstop)
                .map_err(|e| e.to_string())?;
            let magnitude = |(re, im): (Vec<f64>, Vec<f64>)| re.iter().zip(&im).map(|(a, b)| a.hypot(*b)).collect();
            (r.frequencies, r.values_re.into_iter().zip(r.values_im).map(magnitude).collect())
        }
        Analysis::DcSweep { src1, start1, stop1, step1, src2, start2, stop2, step2 } => {
            let r = dc_sweep(
                circuit, &config, src1, *start1, *stop1, *step1, src2.as_deref(), *start2, *stop2, *step2,
            )
            .map_err(|e| e.to_string())?;
            (r.sweep_values, r.values)
        }
        _ => return Err("only .tran, .ac and .dc decks are benchmarked".to_string()),
    };
    let seconds = start.elapsed().as_secs_f64();

    let mut signals = HashMap::new();
    for (eq, node) in circuit.nodes.iter().enumerate().skip(1) {
        let name = node.name.to_lowercase();
        let key = if node.node_type == NodeType::Voltage { format!("v({name})") } else { name };
        signals.insert(key, rows.iter().map(|row: &Vec<f64>| row[eq]).collect());
    }
    Ok(Run { seconds, waveforms: Waveforms { axis, signals } })
}
