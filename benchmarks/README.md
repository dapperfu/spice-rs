# benchmarks: spice-rs against ngspice

Times both engines on the same decks and checks that they compute the same waveforms.

```bash
cargo run --release -p benchmarks
```

`--help` lists the options. `python3 benchmarks/generate.py` rebuilds the decks in `circuits/`.
`NGSPICE` selects another ngspice binary, and `BENCH_CORE` the CPU to pin to (default 0).

## Results

Measured on an Intel Core Ultra 7 355 against ngspice 45.2.

| circuit | unknowns | before ms | now ms | gain | ngspice ms | ngspice KLU ms | now vs ngspice | worst RMS error |
|---|--:|--:|--:|--:|--:|--:|--:|--:|
| bjt_filter_ac | 470 | 98.9 | 18.5 | 5.3x | 15.2 | 22.1 | 0.82x | 0.000% |
| bjt_filter_tran | 470 | 145.0 | 35.4 | 4.1x | 39.4 | 40.6 | 1.11x | 0.000% |
| bsim3_adder_tran | 148 | 221.2 | 136.7 | 1.6x | 138.7 | 140.8 | 1.01x | 0.000% |
| bsim3_multiplier_tran | 234 | 386.2 | 241.8 | 1.6x | 246.3 | 247.2 | 1.02x | 0.000% |
| bsim4_chain_dc | 44 | 145.4 | 97.2 | 1.5x | 59.8 | 60.7 | 0.62x | 0.004% |
| diode_multiplier_tran | 83 | 594.6 | 174.3 | 3.4x | 180.2 | 215.4 | 1.03x | 0.000% |
| mos1_ring_tran | 56 | 1498.1 | 587.1 | 2.6x | 592.5 | 495.4 | 1.01x | 2.260% |
| rc_mesh_ac | 578 | 106.1 | 26.4 | 4.0x | 29.5 | 20.3 | 1.12x | 0.000% |
| rc_mesh_large_tran | 1602 | 1338.9 | 224.7 | 6.0x | 527.2 | 139.6 | 2.35x | 0.000% |
| rc_mesh_tran | 578 | 537.8 | 118.1 | 4.6x | 252.8 | 110.5 | 2.14x | 0.000% |
| rlc_line_tran | 603 | 1476.3 | 348.8 | 4.2x | 376.9 | 482.0 | 1.08x | 0.000% |
| **total** | | 6548 | 2009 | 3.3x | 2458 | 1975 | 1.22x | |

- Times are the best of 7 runs (5 for "before"), analysis only, in series, pinned to one core. Parsing and output are
  excluded. ngspice ran with `num_threads=1`.
- "Before" is spice-rs with the BSIM3 fix below but none of the speedups.
- "ngspice" is its default Sparse 1.3 solver. The last ratio column is against that solver. KLU is still faster than
  spice-rs on `mos1_ring_tran`, `rc_mesh_ac`, `rc_mesh_tran` and `rc_mesh_large_tran`, and either ngspice solver is
  faster on `bsim4_chain_dc`.
- Other programs were using the machine (load average 5 to 9), so treat differences under about 5% as ties.
- `mos1_ring_tran` is a free-running oscillator. In an 11-stage version the engines start from operating points 1.7 mV
  apart, which is inside the default tolerance, and the phase difference then grows. With `reltol=1e-5` over 50 ns the
  51-stage ring agrees to 0.021%.

## Where the time went

| hot spot | change |
|---|---|
| A hash lookup for every matrix stamp | Record the stamp order once and replay it, checking each key (`src/mna.rs`) |
| Linked-list LU refactor and solve | Flat index arrays compiled from the pivot order (`crates/sparse-rs/src/markowitz/plan.rs`) |
| Re-sorting the whole matrix on each pivot exchange | Re-sort only the rows and columns the exchange touches |
| Up to 13 downcasts per device per timestep | One trait method on `Device` |
| Copying the BSIM3 model on every load | Share it through `Rc` |
| Copying the right-hand side on every solve | Solve in place |
| Truncation error, one charge at a time | Four charges per step in vectorizable arrays (`src/integration.rs`) |

Every step left all 103 benchmark waveforms bit-identical.

## SIMD and compiler options

| option | measured | decision |
|---|---|---|
| Truncation error in groups of 4 | 5 to 8% on the MOS1, RLC and diode decks | kept; portable, no `unsafe` |
| AVX2 in the LU kernel | 3% on the mesh decks, within noise elsewhere | dropped; rows are too short and scattered |
| Fat LTO, one codegen unit | 1.3%, with a 1m42s build | dropped |
| `target-cpu=native` plus LTO | 2.5%, and the binary is tied to one CPU | dropped |

About 70% of the time in the BSIM decks is now the transistor model itself. Going faster there means evaluating several
transistors at once, by SIMD or threads. Neither has been tried.

## Engine problems found

Fixed: BSIM3 with Vds < 0 stamped gm and gmbs with the wrong sign, so the adder's DC solution did not converge.

Not fixed:

- BSIM4 has no AC load, so `.ac` silently returns zero for its response.
- BSIM4 with Vds < 0 is wrong in DC: 13% off ngspice on a two-transistor pass-gate deck.
- BSIM4 charge is not integrated in transient analysis. This is why the BSIM4 benchmark is a DC sweep.
- `AD`, `AS`, `PD` and `PS` on a MOSFET line are ignored without a warning. The ring deck uses `CBD` and `CBS` instead.
- BSIM3 `capMod` 0 to 2 is not implemented.
