# spice-rs

A faithful port of [ngspice](https://ngspice.sourceforge.io/) to pure Rust — no C dependencies, no FFI. Compiles to WebAssembly for browser-based circuit simulation.

**[Read the docs](https://ferrite-systems.github.io/spice-rs/)**

## Getting started

Everything needed to build, run and validate spice-rs is now in this repository: the engine, the sparse matrix solver, the WebAssembly crate, the validation circuits and the benchmarks. You need Rust 1.88 or later.

```bash
git clone https://github.com/ferrite-systems/spice-rs.git
cd spice-rs
cargo test
```

Run the transient analysis of a netlist file and print the final value of chosen nodes:

```bash
cargo run --release --example deck -- benchmarks/circuits/rlc_line_tran.cir "v(x1)"
```

Or call the engine from Rust:

```rust
use spice_rs::runner::run_netlist;

let (values, _) = run_netlist("Divider\nV1 in 0 10\nR1 in out 1k\nR2 out 0 1k\n.op\n.end\n")?;
println!("{}", values["v(out)"]);
```

Compare every validation circuit with ngspice. This needs `ngspice` installed; the results below are against version 45.2:

```bash
cargo run --release -p spice-eval
```

## What's new

| | Previous release | Now |
|---|---|---|
| Building | Needed a separate, unpublished `sparse-rs` crate | Builds from a plain clone; the solver is in `crates/sparse-rs` |
| Validation circuits passing | 199 of 226 | 280 of 280 |
| Validation harness and circuits | Not in the repository | `crates/spice-eval` |
| WebAssembly engine source | Compiled binary only | `crates/spice-rs-wasm` |
| BSIM4 | In progress, 3 circuits failing | DC, AC and transient, in forward and reverse mode |
| BSIM3 with Vds < 0 | Wrong matrix signs; could fail to converge | Fixed |
| Switches (S), behavioral sources (B), Gear integration | None | Validated against ngspice |
| `.param`, `{expression}`, subcircuit parameters, `.global`, `.include` | None | Yes; `.include` through `netlist::read_netlist` |
| Co-simulation | Ran from start to end | `Transient` stops at any time, takes new source waveforms and continues |
| Benchmarks against ngspice | None | 11 circuits in `benchmarks` |

The solver, harness and circuits were rebuilt for this release, because the earlier ones were not published. The two pass counts therefore come from different sets of circuits. BSIM4 options that are not ported, such as stress and gate tunneling, are reported as errors; the [BSIM4 reference](docs/src/reference/ch14-06-bsim4.md) lists them.

### Speed

Analysis time for 11 circuits of 44 to 1602 unknowns, single-threaded, on an Intel Core Ultra 7 355:

| circuit | before tuning ms | now ms | gain | ngspice 45.2 ms | now vs ngspice |
|---|--:|--:|--:|--:|--:|
| BJT filter, AC | 77.0 | 15.8 | 4.9x | 14.0 | 0.89x |
| BJT filter, transient | 119.2 | 31.6 | 3.8x | 36.3 | 1.15x |
| BSIM3 adder | 186.8 | 126.5 | 1.5x | 130.3 | 1.03x |
| BSIM3 multiplier | 324.2 | 220.1 | 1.5x | 230.7 | 1.05x |
| BSIM4 inverter chain, DC | 122.4 | 36.2 | 3.4x | 55.1 | 1.52x |
| Diode multiplier | 504.4 | 157.3 | 3.2x | 161.6 | 1.03x |
| MOS1 ring oscillator | 1271.5 | 532.3 | 2.4x | 538.5 | 1.01x |
| RC mesh, AC | 91.8 | 23.7 | 3.9x | 28.2 | 1.19x |
| RC mesh, large | 1262.7 | 205.0 | 6.2x | 527.9 | 2.58x |
| RC mesh | 497.5 | 111.7 | 4.5x | 254.0 | 2.27x |
| RLC line | 1347.7 | 311.2 | 4.3x | 353.3 | 1.14x |
| **total** | **5805** | **1771** | **3.3x** | **2330** | **1.32x** |

- "Before tuning" is the new code at an earlier stage, without the speedups. The previous release could not be timed, because its solver was not published.
- ngspice ran with its default solver. Its optional KLU solver totals 1798 ms and is faster than spice-rs on the ring and the three meshes.
- Treat differences under about 5% as ties.

The gains come from replaying recorded matrix positions instead of hashing them, a flat-array LU solver, fewer per-step device lookups, and a vectorized timestep error estimate. The speedups changed no output bit in the 103 waveforms checked. The BSIM4 gain also includes its later accuracy fixes.

```bash
cargo run --release -p benchmarks
```

This needs `ngspice` installed. See [benchmarks/README.md](benchmarks/README.md) for the method, accuracy figures, rejected experiments and known problems.

## What this is

spice-rs is an experiment in using LLMs to port a large, complex C codebase to Rust — and in discovering what it actually takes to make that work.

ngspice is roughly 500,000 lines of C: decades of numerical algorithms, device physics models, and solver heuristics accumulated since Berkeley SPICE in 1973. We wanted to know if an LLM-assisted workflow could faithfully translate this code — not approximate it, not rewrite it from textbook equations, but produce a Rust implementation that matches ngspice at machine precision, device model by device model, timestep by timestep.

The answer: yes, but only with rigorous evaluation infrastructure. The LLM reads ngspice's C and produces plausible Rust translations, but "plausible" is not "correct." Getting to bit-identical required an **evaluation harness** that pinpoints exactly where the Rust output diverges from ngspice — which device, which parameter, which Newton-Raphson iteration, which matrix entry. The human designs testing infrastructure and diagnoses root causes; the LLM does the high-volume translation. Neither could do this alone.

## Status

- **280 / 280** validation circuits passing against ngspice 45.2 (abs=0.01, rel=0.01)
- **33** of those are bit-identical to ngspice output
- Covers: resistors, capacitors, inductors, diodes, MOSFETs (Level 1/2/3, BSIM3, BSIM4), BJTs, JFETs, coupled inductors, transmission lines, switches, behavioral sources, all source types
- Analysis modes: `.OP`, `.TRAN`, `.DC`, `.AC`, `.TF`, `.SENS`, `.PZ`

## Documentation

The docs site at **[ferrite-systems.github.io/spice-rs](https://ferrite-systems.github.io/spice-rs/)** is an interactive textbook — every circuit diagram, simulation result, and waveform is computed live in your browser via the same WASM-compiled engine that passes the validation suite. No server, no pre-rendered images.

The site covers:
- **Learn SPICE** — From Kirchhoff's laws to BSIM3, with interactive simulations
- **Reference** — Netlist syntax, device models, simulation options, API
- **Internals** — Architecture, porting process, sparse-rs solver, validation methodology

## License

spice-rs uses the license that matches each upstream source:

- **BSD-3-Clause** — spice-rs source code (derived from ngspice, BSD-licensed). See [LICENSE-BSD](LICENSE-BSD).
- **MIT** — Sparse matrix algorithms (derived from Sparse 1.3 by K. Kundert). See [LICENSE-MIT](LICENSE-MIT).
- **LGPL-2.1-or-later** — sparse-rs dependency (derived from SuiteSparse KLU/BTF).

See [NOTICES](NOTICES) for full upstream attribution, license texts, and the ngspice contributor list.
