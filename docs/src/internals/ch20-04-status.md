# Current Status

Summary of spice-rs parity with ngspice as of the latest eval run against `/usr/bin/ngspice` 45.2.

## Overall

| Metric | Count |
|--------|-------|
| Total test circuits | 280 |
| **Passed** | 280 |
| **Bit-identical** | 33 |
| **Failed** | 0 |
| **Errors** | 0 |

Standard tolerance: abs=0.01, rel=0.01 (never loosened to pass a test). L1 circuits use the tighter documented bar.

The reconstructed suite is L1=5, L2=6, L3=10, L4=6, L5=5, L6=244, L7=4. The 23 BSIM4 reverse-mode, AC, series-resistance and junction decks use a tighter rel=0.001, and the 14 BSIM4 transient decks use rel=1e-5, and the 13 subthreshold, GISL, ADOS, temperature and explicit-zero decks use rel=0.0001.

## Bit-identical results

33 of 280 circuits produce results that are bit-for-bit identical to ngspice (zero absolute error on every compared value). Bit-identical is reported; the pass bar is the 0.01/0.01 tolerance.

## Passing but not bit-identical

247 circuits pass (within tolerance) but have nonzero error. Sources of these divergences:

- **Floating-point non-associativity**: Different evaluation order of summations produces different rounding.
- **Library function differences**: `exp`, `ln`, and `sqrt` may produce different last-bit results between Rust and C libm.
- **Convergence path sensitivity**: A last-bit difference can change whether an extra Newton-Raphson iteration is taken.

These are not treated as bugs when the circuit still passes 0.01/0.01.

## Failed circuits

None in the latest run.

## Error circuits

None in the latest run. The suite includes source-stepping and gmin-stepping circuits; both pass.

## Device model coverage

| Device | Status | Test circuits |
|--------|--------|--------------|
| Resistor | Complete, passing | L1-L2, many L6+ |
| Capacitor | Complete, passing | L1-L2, many L6+ |
| Inductor | Complete, passing | L1-L2, many L6+ |
| Mutual Inductor | Complete, passing | L6+ |
| Voltage Source (DC, AC, PULSE, SIN, PWL) | Complete, passing | All layers |
| Current Source (DC, AC, PULSE, SIN, PWL) | Complete, passing | All layers |
| Diode | Complete, passing | L3-L6+ |
| MOSFET Level 1 | Complete, passing | L3-L6+ |
| MOSFET Level 2 | Complete, passing | L6+ |
| MOSFET Level 3 | Complete, passing | L6+ |
| BSIM3v3 | Complete, passing | 12 DC + 12 TRAN in L6+ |
| BSIM4 | DC, AC and transient (capMod 2) passing, no L/W/P binning, stress, well proximity, gate tunneling, RDSMOD, RGATEMOD, RBODYMOD or MTRLMOD | 62 circuits in L6+ |
| BJT (NPN/PNP) | Complete, passing | L3-L6+ |
| JFET (N/P) | Complete, passing | L3-L6+ |
| Switch (S) | Complete, passing | 3 circuits in L7 |
| Behavioral source (B) | Complete, passing | 2 circuits in L7 |
| VCVS | Complete, passing | L1, L6+ |
| VCCS | Complete, passing | L6+ |
| CCCS | Present in the engine | Not in this 280-circuit suite |
| CCVS | Present in the engine | Not in this 280-circuit suite |
| Transmission Line | Complete, passing | L6+ |

## Analysis type coverage

| Analysis | Status |
|----------|--------|
| DC Operating Point (.OP) | Complete |
| DC Sweep (.DC) | Complete |
| Transient (.TRAN) | Complete |
| AC (.AC) | Complete |
| Transfer Function (.TF) | Present in the engine, not in this suite |
| Sensitivity (.SENS) | Present in the engine, not in this suite |
| Pole-Zero (.PZ) | Present in the engine, not in this suite |

## Solver coverage

| Solver | Status |
|--------|--------|
| Markowitz (default) | Complete, used for all eval circuits |
| KLU | Complete, validated via sparse-eval against Markowitz |

## Next targets

1. **BSIM4 options** -- stress, well proximity, gate tunneling and the other options that now stop with an error
2. **Suite coverage** -- circuits for CCCS, CCVS, .TF, .SENS and .PZ
