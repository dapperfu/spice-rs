# Restore spice-rs parity and missing infrastructure

## What the README actually lists

[`README.md`](README.md) has no dedicated shortcomings section. The implied gaps are:

- Status is **199 / 226** passing, **176** bit-identical.
- Coverage omits **BSIM4**.
- Docs linked from the README ([Current Status](docs/src/internals/ch20-04-status.md), live [ch20](https://ferrite-systems.github.io/spice-rs/internals/ch20)) name remaining work: BSIM4 incomplete, 3–4 failed circuits (BSIM4 plus BSIM3 transient junction-charge precision), 3 DC convergence errors, then more edge-case circuits.

This checkout also cannot currently match the README claims:

- [`Cargo.toml`](Cargo.toml) depends on missing `../sparse-rs`.
- Original `sim/spice-eval`, 226 circuits, `sparse-rs` sources, and `spice-rs-wasm` sources are not in this repo or the public ferrite tree.
- [`ngspice/`](ngspice/) is an untracked **ngspice 47+** checkout (`ngspice-47-292-g69fd6d479`).
- Prebuilt WASM exists under [`docs-observable/src/components/`](docs-observable/src/components/); Rust WASM sources do not.
- Known incomplete ports already in tree: [`src/device/bsim4.rs`](src/device/bsim4.rs) is ~2400 lines vs ngspice `b4ld.c` 5561 + `b4temp.c` 2414; [`src/device/bsim3.rs`](src/device/bsim3.rs) still has `TODO: port capMod 0, 1, 2`; [`src/analysis/dc.rs`](src/analysis/dc.rs) notes spice3 gmin stepping is not implemented.

Scope chosen: **documented parity gaps**, **restore missing build/eval/WASM first**, oracle = **system ngspice 45.2**, reconstruct the **226-circuit suite**, workspace **inside this repo**, WASM includes **simulation + KDL/schematic**, success = **226/226 at abs=0.01, rel=0.01**, **Markowitz first**, `ngspice/` stays **untracked**, README updated **only after a real eval count**.

## Decisions locked in

- Close documented parity first; do not expand into `.NOISE`, XSPICE, CIDER, switches, B-sources.
- Restore missing crates before chasing circuits.
- Eval against `/usr/bin/ngspice` 45.2.
- Rebuild the 226-circuit suite from the docs layer list plus ngspice examples.
- In-repo workspace: `crates/sparse-rs`, `crates/spice-eval`, `crates/spice-rs-wasm`.
- WASM: simulation methods plus KDL/schematic via [`docs/schematic-layout`](docs/schematic-layout) and a reconstructed KDL adapter (docs site calls `kdl_to_svg` / `simulate_circuit`).
- Pass bar: all reconstructed circuits within 0.01/0.01; bit-identical is reported, not required.
- Markowitz first; KLU after circuits pass.
- Leave `ngspice/` untracked.
- Update README/docs only after the restored harness prints a real count.

## Architecture after restore

```mermaid
flowchart TD
  suite[eval circuits plus manifest]
  eval[spice-eval]
  engine[spice-rs engine]
  sparse[sparse-rs Markowitz]
  ngspice["/usr/bin/ngspice 45.2"]
  wasm[spice-rs-wasm]
  docs[docs-observable]

  suite --> eval
  eval --> engine
  eval --> ngspice
  engine --> sparse
  wasm --> engine
  docs --> wasm
```

Porting reference: use the untracked [`ngspice/`](ngspice/) C for reading, but **check it out to tag `ngspice-45.2` locally** so translations match the oracle. Do not commit that tree.

Eval oracle: invoke `ngspice -b` and parse batch output. The installed package provides `/usr/bin/ngspice` 45.2; `libngspice` is not installed, so the first harness should not depend on FFI.

## Phase 0 — Make the engine build

Convert the repo to a Cargo workspace. Keep the engine crate at the root unless the workspace layout requires moving it; point `sparse-rs` at `crates/sparse-rs`.

Re-port Markowitz from [`ngspice/src/maths/sparse/`](ngspice/src/maths/sparse/) (Sparse 1.3) to the API already used by [`src/mna.rs`](src/mna.rs) and [`src/analysis/pz.rs`](src/analysis/pz.rs):

- `MarkowitzMatrix::{new,get_element,el,el_mut,clear,mna_preorder}`
- fields: `diag`, `first_in_col`, `rows_linked`, TRANSLATE maps
- `order_and_factor_in_place`, `refactor_in_place`, `solve_with_matrix`
- `factor_complex_in_place`, `solve_complex_with_matrix`, `order_and_factor_complex_in_place`
- PZ helpers: `add_col`, `zero_col`, `determinant_complex`
- `matrix::NONE`

Match Sparse 1.3 control flow, including TRANSLATE, preorder, and refactor. Validate with existing [`tests/phase0.rs`](tests/phase0.rs) and [`tests/phase1.rs`](tests/phase1.rs), then L1 circuits.

KLU stays out of this phase.

## Phase 1 — Restore spice-eval and the 226-circuit suite

Add `crates/spice-eval` implementing the modes documented in [`docs/src/internals/ch18-03-eval-harness.md`](docs/src/internals/ch18-03-eval-harness.md): summary, `--filter`, `--detail`, `--diverge`, `--diverge-deep`, `--trace`, `--check-params`.

Reconstruct circuits from [`docs/src/internals/ch20-01-test-circuits.md`](docs/src/internals/ch20-01-test-circuits.md) layer counts (L1=5, L2=6, L3=10, L4=6, L5=5, L6+=remainder to 226). Use ngspice examples only when a named circuit is missing. Every circuit must run in ngspice 45.2 before it enters the manifest.

Tolerance rule stays: never loosen to pass. Standard abs=0.01, rel=0.01; L1 tighter as documented.

Run the harness and record the real baseline. The published 199/226 figure is unverified in this checkout and may not reproduce.

## Phase 2 — Close documented circuit failures

Work from eval diagnostics, in this order:

1. **BSIM4 DC/transient** — complete [`src/device/bsim4.rs`](src/device/bsim4.rs) against ngspice 45.2 `bsim4/b4ld.c`, `b4temp.c`, `b4set.c`. Current comments show `rgateMod=0` / no `rbodyMod`; docs say charge models were not fully ported.
2. **BSIM3 transient precision** — junction charge / `capMod` path in [`src/device/bsim3.rs`](src/device/bsim3.rs).
3. **Three DC convergence errors** — compare gmin/source-stepping schedules in [`src/analysis/dc.rs`](src/analysis/dc.rs) against `cktop.c`. Implement spice3 gmin stepping if a reconstructed circuit sets `numGminSteps > 1`.
4. Any other FAIL/ERROR the new baseline shows, using `--check-params` then `--diverge-deep`. Parser mismatches are fixed before model equations.

Do not treat last-bit libm differences as bugs if the circuit still passes 0.01/0.01.

## Phase 3 — Restore WASM and the docs pipeline

Add `crates/spice-rs-wasm` with `wasm-bindgen` methods matching [`docs-observable/src/components/spice_rs_wasm.d.ts`](docs-observable/src/components/spice_rs_wasm.d.ts): `dc_op`, `tran`, `dc_sweep`, `ac`, `simulate`, `parse_nodes`, `simulate_builder`, plus KDL methods.

KDL: reconstruct a parser sufficient for the docs-site circuits; emit SPICE; render SVG through [`docs/schematic-layout`](docs/schematic-layout) (`netlist_to_svg`). Replace the checked-in WASM blob only after a smoke run of the Observable pages that call `spice.js`.

Verify in the browser: load the docs site, run a DC divider and one transient, confirm node values and waveforms update.

## Phase 4 — KLU and status docs

Port KLU from [`ngspice/src/maths/KLU/`](ngspice/src/maths/KLU/) into `sparse-rs` and add a small sparse-eval that checks solutions against Markowitz. Keep Markowitz as the engine default.

After the harness reports a real count, update [`README.md`](README.md), [`docs/src/internals/ch20-04-status.md`](docs/src/internals/ch20-04-status.md), and [`docs/src/introduction.md`](docs/src/introduction.md) to that count. Do not republish 199/226 unless the new run matches it.

## Out of scope

- Full ngspice device/analysis coverage beyond the current engine.
- Committing or submoduling `ngspice/`.
- `.INCLUDE` / `.LIB` / `.PARAM` unless a reconstructed eval circuit needs them.
- Matching the original unpublished ferrite `sim/` tree file-for-file.

## Risks

- Reconstructed circuits will not be the original 226; the pass count is against the new suite.
- ngspice 47+ vs 45.2 model differences will create false failures if the local C tree is not switched to 45.2.
- WASM KDL is undocumented at the source level; docs-site circuits are the acceptance set.
- sparse-rs is unpublished; the Markowitz re-port is the critical path for every later phase.

## TODOs

- [ ] Save the approved plan to plans/ with a timestamped filename and commit only that file
- [ ] Create in-repo workspace and re-port Markowitz sparse-rs so spice-rs builds and phase0/phase1 tests pass
- [ ] Add crates/spice-eval that compares spice-rs to /usr/bin/ngspice 45.2 with the documented CLI modes
- [ ] Rebuild a 226-circuit manifest from docs layers and ngspice examples; record a real baseline
- [ ] Complete BSIM4 against ngspice 45.2 until BSIM4 eval circuits pass at 0.01/0.01
- [ ] Fix BSIM3 transient/junction-charge (capMod) divergences found by eval
- [ ] Fix DC operating-point convergence errors by matching gmin/source-stepping to cktop.c
- [ ] Drive remaining FAIL/ERROR circuits to pass using check-params and diverge-deep
- [ ] Restore spice-rs-wasm including KDL/schematic methods and verify docs-observable in the browser
- [ ] Port KLU after circuits pass; update README/docs status from the real eval count
