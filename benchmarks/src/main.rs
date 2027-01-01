//! Purpose: Time spice-rs against ngspice on the same decks and check that they agree.
//! Rationale: Both engines report analysis time only, so parsing and output do not blur the result.
//! Assumptions: ngspice is on PATH, or named by the NGSPICE environment variable.
//! Reference: plans/20261231_185018_ngspice-benchmarks-and-acceleration.md

mod ngspice;
mod rust_engine;
mod waveform;

use std::collections::HashMap;
use std::fs;
use std::path::{Path, PathBuf};

use ngspice::Solver;
use waveform::Waveforms;

/// What one engine did on one deck.
pub struct Run {
    /// Analysis time in seconds, excluding parsing and output.
    pub seconds: f64,
    pub waveforms: Waveforms,
}

struct Options {
    filter: String,
    repeats: usize,
    klu: bool,
    rust_only: bool,
    dump: Option<PathBuf>,
    circuits: PathBuf,
}

const USAGE: &str = "usage: benchmarks [--filter=NAME] [--repeats=N] [--no-klu] [--rust-only] [--dump=DIR] [--circuits=DIR]

  --filter=NAME  run only decks whose name contains NAME
  --repeats=N    keep the fastest of N runs (default 3)
  --no-klu       skip ngspice's KLU solver
  --rust-only    skip ngspice
  --dump=DIR     write each spice-rs waveform as raw f64 bits, for exact comparison
  --circuits=DIR read decks from DIR instead of benchmarks/circuits";

fn parse_options() -> Result<Options, String> {
    let mut opts = Options {
        filter: String::new(),
        repeats: 3,
        klu: true,
        rust_only: false,
        dump: None,
        circuits: Path::new(env!("CARGO_MANIFEST_DIR")).join("circuits"),
    };
    for arg in std::env::args().skip(1) {
        let (key, value) = arg.split_once('=').unwrap_or((&arg, ""));
        match key {
            "--filter" => opts.filter = value.to_string(),
            "--repeats" => {
                opts.repeats = value.parse().ok().filter(|&n| n > 0).ok_or("--repeats needs a positive number")?;
            }
            "--no-klu" => opts.klu = false,
            "--rust-only" => opts.rust_only = true,
            "--circuits" => opts.circuits = PathBuf::from(value),
            "--dump" => opts.dump = Some(PathBuf::from(value)),
            _ => return Err(USAGE.to_string()),
        }
    }
    Ok(opts)
}

fn decks(dir: &Path, filter: &str) -> Result<Vec<(String, String)>, String> {
    let mut found = Vec::new();
    for entry in fs::read_dir(dir).map_err(|e| format!("{}: {e}", dir.display()))? {
        let path = entry.map_err(|e| e.to_string())?.path();
        let name = path.file_stem().unwrap_or_default().to_string_lossy().into_owned();
        if path.extension().is_some_and(|x| x == "cir") && name.contains(filter) {
            found.push((name, fs::read_to_string(&path).map_err(|e| e.to_string())?));
        }
    }
    found.sort();
    Ok(found)
}

/// Purpose: Keep every timing on one core.
/// Rationale: Hybrid CPUs mix fast and slow cores, and migration between them swamps the differences being measured.
/// Constraints: Children inherit the mask, so ngspice is measured on the same core.
fn pin_to_one_core() {
    let core = std::env::var("BENCH_CORE").unwrap_or_else(|_| "0".to_string());
    let pinned = std::process::Command::new("taskset")
        .args(["-pc", &core, &std::process::id().to_string()])
        .output()
        .is_ok_and(|o| o.status.success());
    if !pinned {
        eprintln!("warning: could not pin to core {core}; timings may be noisy");
    }
}

fn fastest(repeats: usize, mut run: impl FnMut() -> Result<Run, String>) -> Result<Run, String> {
    let mut best = run()?;
    for _ in 1..repeats {
        let next = run()?;
        if next.seconds < best.seconds {
            best = next;
        }
    }
    Ok(best)
}

fn report(name: &str, deck: &str, opts: &Options) -> Result<(), String> {
    let rust = fastest(opts.repeats, || rust_engine::run(deck))?;
    if let Some(dir) = &opts.dump {
        fs::create_dir_all(dir).map_err(|e| e.to_string())?;
        fs::write(dir.join(format!("{name}.bin")), rust.waveforms.to_bytes()).map_err(|e| e.to_string())?;
    }
    let ms = |r: &Run| r.seconds * 1e3;
    let (eqs, points) = (rust.waveforms.signals.len(), rust.waveforms.axis.len());
    if opts.rust_only {
        println!("| {name} | {eqs} | {points} | {:.1} |", ms(&rust));
        return Ok(());
    }
    let sparse = fastest(opts.repeats, || ngspice::run(deck, Solver::Sparse))?;
    let klu = if opts.klu { Some(fastest(opts.repeats, || ngspice::run(deck, Solver::Klu))?) } else { None };
    let error = waveform::worst_rms_error(&rust.waveforms, &sparse.waveforms)?;
    println!(
        "| {name} | {eqs} | {points} / {} | {:.1} | {:.1} | {} | {:.2}x | {:.3}% |",
        sparse.waveforms.axis.len(),
        ms(&rust),
        ms(&sparse),
        klu.as_ref().map_or("-".to_string(), |k| format!("{:.1}", ms(k))),
        sparse.seconds / rust.seconds,
        error * 100.0,
    );
    Ok(())
}

fn main() {
    let opts = parse_options().unwrap_or_else(|e| {
        eprintln!("{e}");
        std::process::exit(2);
    });
    pin_to_one_core();
    if opts.rust_only {
        println!("| circuit | unknowns | points | spice-rs ms |\n|---|--:|--:|--:|");
    } else {
        println!("| circuit | unknowns | points rs / ng | spice-rs ms | ngspice ms | ngspice KLU ms | speed vs ngspice | worst RMS error |");
        println!("|---|--:|--:|--:|--:|--:|--:|--:|");
    }
    let mut failures = HashMap::new();
    match decks(&opts.circuits, &opts.filter) {
        Ok(list) => {
            for (name, deck) in list {
                if let Err(e) = report(&name, &deck, &opts) {
                    failures.insert(name, e);
                }
            }
        }
        Err(e) => {
            failures.insert("circuits".to_string(), e);
        }
    }
    for (name, error) in &failures {
        eprintln!("FAILED {name}: {error}");
    }
    std::process::exit(i32::from(!failures.is_empty()));
}
