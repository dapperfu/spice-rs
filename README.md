# spice-rs

A faithful port of [ngspice](https://ngspice.sourceforge.io/) to pure Rust — no C dependencies, no FFI. Compiles to WebAssembly for browser-based circuit simulation.

This is a fork of [ferrite-systems/spice-rs](https://github.com/ferrite-systems/spice-rs). It builds from a plain clone, runs 3.3x faster than it did before optimization, and has a working BSIM4 model.

**[Read the upstream docs](https://ferrite-systems.github.io/spice-rs/)**

## What this fork changes

Compared with upstream `main` at `fbaa224`:

| | upstream | this fork |
|---|---|---|
| Builds from a plain clone | No: needs a `sparse-rs` crate that is not published | Yes: matrix solver included in `crates/sparse-rs` |
| Validation circuits | Reports 199 of 226 passing; harness and circuits not published | 280 of 280 passing; harness and circuits in `crates/spice-eval` |
| WebAssembly engine source | Compiled binary only | `crates/spice-rs-wasm` |
| BSIM4 | In progress, 3 circuits failing | DC, AC and transient, in forward and reverse mode |
| BSIM3 with Vds < 0 | Wrong matrix signs; could fail to converge | Fixed |
| Switches (S), behavioral sources (B), Gear integration | None | Validated against ngspice |
| `.param`, `{expression}`, subcircuit parameters, `.global`, `.include` | None | Yes; `.include` through `netlist::read_netlist` |
| Co-simulation | Runs from start to end | `Transient` stops at any time, takes new source waveforms and continues |
| Benchmarks against ngspice | None | 11 circuits in `benchmarks` |

The original solver and circuits were not available, so this fork wrote its own. Its pass and bit-identical counts are therefore not directly comparable with upstream's.

### Speed

Analysis time for 11 circuits of 44 to 1602 unknowns, single-threaded, on an Intel Core Ultra 7 355:

| circuit | before ms | now ms | gain | ngspice 45.2 ms | now vs ngspice |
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

- "Before" is this fork before the speedups, not upstream, which cannot be built to time. Part of the gain is in the solver this fork added.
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

- **276 / 276** validation circuits passing against ngspice 45.2 (abs=0.01, rel=0.01)
- **33** of those are bit-identical to ngspice output
- Covers: resistors, capacitors, inductors, diodes, MOSFETs (Level 1/2/3, BSIM3, BSIM4), BJTs, JFETs, coupled inductors, transmission lines, all source types
- Analysis modes: `.OP`, `.TRAN`, `.DC`, `.AC`, `.TF`, `.SENS`, `.PZ`

## Documentation

The upstream docs site, which does not cover this fork's changes, is at **[ferrite-systems.github.io/spice-rs](https://ferrite-systems.github.io/spice-rs/)**. It is an interactive textbook — every circuit diagram, simulation result, and waveform is computed live in your browser via the same WASM-compiled engine that passes the validation suite. No server, no pre-rendered images.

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
