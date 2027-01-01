//! Run the `.tran` of a netlist file, with its includes, and print the end values.
//!
//!   cargo run --release --example deck -- board.cir v(out) v(in)

use std::path::Path;
use std::time::Instant;

use spice_rs::netlist::read_netlist;
use spice_rs::runner::run_netlist_tran_waveform;

fn main() -> Result<(), String> {
    let arguments: Vec<String> = std::env::args().skip(1).collect();
    let (file, signals) = arguments.split_first().ok_or("usage: deck FILE [v(node)...]")?;
    let text = read_netlist(Path::new(file))?;
    let start = Instant::now();
    let (names, result) = run_netlist_tran_waveform(&text)?;
    println!("{} equations, {} steps, {} rejected, {:.2?}", names.len() - 1, result.accepted, result.rejected, start.elapsed());
    for signal in signals {
        let index = names.iter().position(|n| n == signal).ok_or_else(|| format!("no signal {signal}"))?;
        println!("{signal} = {:.6}", result.values[result.values.len() - 1][index]);
    }
    Ok(())
}
