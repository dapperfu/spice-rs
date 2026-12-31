# Benchmark spice-rs against ngspice and remove its pinch points

Goal: time spice-rs and `/usr/bin/ngspice` 45.2 on fairly complex circuits, find
where spice-rs spends its time, and make those places faster without changing
any simulation result.

## TODO

- [x] Save this plan to `plans/`
- [x] Generate the benchmark circuits under `benchmarks/circuits/`
- [ ] Add the `benchmarks` runner: timing, step counts, waveform agreement
- [ ] Record the baseline against ngspice (Sparse 1.3 and KLU)
- [ ] Profile spice-rs on the suite
- [ ] Remove the measured hot spots
- [ ] Measure SIMD and compiler-level acceleration; keep only what pays
- [ ] Verify: eval suite, unit tests, waveforms bit-identical to the baseline
- [ ] Write up the results in `benchmarks/README.md`

## Rules for the work

- An optimization must leave every waveform bit-identical to the pre-change
  engine. Anything that changes rounding is measured and reported, not merged.
- Timing runs are serial. Correctness runs may be parallel.
- ngspice is held to one thread for the main comparison because spice-rs has one.

## Questions, with the default taken

The request was direct, so work started on these defaults. Any can be changed.

1. Which ngspice? System 45.2, the oracle the eval suite already uses.
2. Which ngspice solver? Both: default Sparse 1.3 and `.options klu`.
3. ngspice threads? One for the comparison; it links OpenMP.
4. Time what? Analysis time inside each engine, excluding parsing and output.
5. How large? Tens to thousands of equations, at most a few seconds each.
6. Does accuracy gate a benchmark? Yes, each run reports waveform error.
7. May results change by an ulp for speed? No.
8. May the engine use nightly or `unsafe` SIMD? Only if stable code cannot match it.
9. Must WASM keep building? Yes, so no x86-only code without a fallback.
10. Default to KLU in spice-rs? No, pivot order would change results.
11. Multithread device loading? Out of scope; evaluate after serial hot spots are gone.
12. BSIM4 transient? Not benchmarked. The transient engine never integrates
    BSIM4 charge, so timing it would compare different work. DC sweep instead.
