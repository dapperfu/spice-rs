//! Run a deck through ngspice in batch mode and read back its binary raw file.

use std::collections::HashMap;
use std::process::Command;
use std::{env, fs};

use crate::Run;
use crate::waveform::Waveforms;

#[derive(Clone, Copy)]
pub enum Solver {
    Sparse,
    Klu,
}

/// Purpose: Run ngspice with the same amount of parallelism as spice-rs.
/// Rationale: Distribution builds load BSIM devices on two OpenMP threads unless told otherwise.
fn with_control_block(deck: &str, solver: Solver, raw: &str) -> String {
    let body = deck.trim_end().trim_end_matches(".end");
    let options = match solver {
        Solver::Sparse => "",
        Solver::Klu => ".options klu\n",
    };
    format!("{body}{options}.control\nset num_threads=1\nrun\nrusage all\nwrite {raw}\nquit\n.endc\n.end\n")
}

pub fn run(deck: &str, solver: Solver) -> Result<Run, String> {
    let program = env::var("NGSPICE").unwrap_or_else(|_| "ngspice".to_string());
    let stem = env::temp_dir().join(format!("spice-rs-bench-{}", std::process::id()));
    let (cir, raw) = (stem.with_extension("cir"), stem.with_extension("raw"));
    fs::write(&cir, with_control_block(deck, solver, &raw.to_string_lossy())).map_err(|e| e.to_string())?;
    let output = Command::new(&program).arg("-b").arg(&cir).output();
    let bytes = fs::read(&raw);
    let _ = fs::remove_file(&cir);
    let _ = fs::remove_file(&raw);

    let output = output.map_err(|e| format!("{program}: {e}"))?;
    let text = String::from_utf8_lossy(&output.stdout);
    let seconds = text
        .lines()
        .find_map(|l| l.strip_prefix("Total analysis time (seconds) ="))
        .and_then(|v| v.trim().parse().ok())
        .ok_or_else(|| format!("ngspice reported no analysis time: {}", String::from_utf8_lossy(&output.stderr)))?;
    let bytes = bytes.map_err(|e| format!("ngspice wrote no raw file: {e}"))?;
    Ok(Run { seconds, waveforms: parse_raw(&bytes)? })
}

fn parse_raw(bytes: &[u8]) -> Result<Waveforms, String> {
    const MARK: &[u8] = b"Binary:\n";
    let at = bytes.windows(MARK.len()).position(|w| w == MARK).ok_or("raw file has no binary section")?;
    let header = String::from_utf8_lossy(&bytes[..at]);
    let complex = header.lines().any(|l| l.starts_with("Flags:") && l.contains("complex"));
    let names: Vec<String> = header
        .lines()
        .skip_while(|l| !l.starts_with("Variables:"))
        .skip(1)
        .filter_map(|l| l.split_whitespace().nth(1))
        .map(str::to_lowercase)
        .collect();
    let width = names.len() * if complex { 2 } else { 1 };
    if width == 0 {
        return Err("raw file names no variables".to_string());
    }
    let numbers: Vec<f64> =
        bytes[at + MARK.len()..].chunks_exact(8).map(|c| f64::from_le_bytes(c.try_into().unwrap())).collect();
    let column = |i: usize| -> Vec<f64> {
        numbers
            .chunks_exact(width)
            .map(|row| if complex { row[2 * i].hypot(row[2 * i + 1]) } else { row[i] })
            .collect()
    };
    let signals: HashMap<_, _> = names.iter().enumerate().skip(1).map(|(i, n)| (n.clone(), column(i))).collect();
    Ok(Waveforms { axis: column(0), signals })
}
