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
| bjt_filter_ac | 470 | 77.0 | 15.8 | 4.9x | 14.0 | 19.9 | 0.89x | 0.000% |
| bjt_filter_tran | 470 | 119.2 | 31.6 | 3.8x | 36.3 | 36.1 | 1.15x | 0.000% |
| bsim3_adder_tran | 148 | 186.8 | 126.5 | 1.5x | 130.3 | 130.9 | 1.03x | 0.000% |
| bsim3_multiplier_tran | 234 | 324.2 | 220.1 | 1.5x | 230.7 | 227.6 | 1.05x | 0.000% |
| bsim4_chain_dc | 44 | 122.4 | 36.2 | 3.4x | 55.1 | 56.0 | 1.52x | 0.005% |
| diode_multiplier_tran | 83 | 504.4 | 157.3 | 3.2x | 161.6 | 195.0 | 1.03x | 0.000% |
| mos1_ring_tran | 56 | 1271.5 | 532.3 | 2.4x | 538.5 | 456.6 | 1.01x | 2.260% |
| rc_mesh_ac | 578 | 91.8 | 23.7 | 3.9x | 28.2 | 18.4 | 1.19x | 0.000% |
| rc_mesh_large_tran | 1602 | 1262.7 | 205.0 | 6.2x | 527.9 | 129.5 | 2.58x | 0.000% |
| rc_mesh_tran | 578 | 497.5 | 111.7 | 4.5x | 254.0 | 100.5 | 2.27x | 0.000% |
| rlc_line_tran | 603 | 1347.7 | 311.2 | 4.3x | 353.3 | 427.7 | 1.14x | 0.000% |
| **total** | | 5805 | 1771 | 3.3x | 2330 | 1798 | 1.32x | |

- Times are the best of 7 runs (5 for "before"), analysis only, in series, pinned to one core. Parsing and output are
  excluded. ngspice ran with `num_threads=1`.
- "Before" is spice-rs with the BSIM3 fix below but none of the speedups. The `bsim4_chain_dc` gain also includes the later
  BSIM4 fixes, which changed its waveform; on its own the speedup work took it from 145 to 97 ms in an earlier run.
- "ngspice" is its default Sparse 1.3 solver. The last ratio column is against that solver. KLU is still faster than
  spice-rs on `mos1_ring_tran`, `rc_mesh_ac`, `rc_mesh_tran` and `rc_mesh_large_tran`, and the default
  solver on `bjt_filter_ac`.
- Other programs were using the machine (load average 2 to 3), so treat differences under about 5% as ties.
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

Every speedup left all 103 benchmark waveforms bit-identical.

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

Fixed:

- BSIM3 with Vds < 0 stamped gm and gmbs with the wrong sign, so the adder's DC solution did not converge.
- BSIM4 with Vds < 0 was wrong in DC, had no AC response, and ignored charge in transient analysis.
- BSIM4 ignored `AD`, `AS`, `PD` and `PS`.

Not fixed:

- `AD`, `AS`, `PD` and `PS` on any MOSFET other than BSIM4 are ignored without a warning. The ring deck uses `CBD` and `CBS` instead.
- BSIM3 `capMod` 0 to 2 is not implemented.
