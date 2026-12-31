#!/usr/bin/env python3
"""Write the benchmark decks to benchmarks/circuits/.

Each deck uses only syntax that both spice-rs and ngspice accept, carries one
analysis line, and is deterministic, so regenerating leaves no diff.
"""

from __future__ import annotations

from pathlib import Path

# Purpose: Produce circuits large enough that engine time dominates startup time.
# Rationale: The eval suite circuits have a handful of nodes and finish in microseconds.
# Constraints: No BSIM4 transient deck, because spice-rs does not integrate BSIM4 charge.
# Reference: plans/20261231_185018_ngspice-benchmarks-and-acceleration.md
OUT = Path(__file__).resolve().parent / "circuits"

MOS1 = """\
.model NM NMOS (LEVEL=1 VTO=0.7 KP=110u GAMMA=0.4 LAMBDA=0.04 PHI=0.7 TOX=20n CGSO=0.2n CGDO=0.2n CJ=0.3m CJSW=0.3n)
.model PM PMOS (LEVEL=1 VTO=-0.8 KP=40u GAMMA=0.5 LAMBDA=0.05 PHI=0.7 TOX=20n CGSO=0.2n CGDO=0.2n CJ=0.5m CJSW=0.35n)"""

_BSIM3 = (
    "LEVEL=49 VERSION=3.3.0 TNOM=27 TOX=4.1n XJ=0.1u NCH=2.35e17 K1=0.58 K2=0.003 K3=80 "
    "W0=2.5u NLX=0.174u DVT0=1.3 DVT1=0.4 DVT2=0.03 UA=-1.4n UB=2.3e-18 UC=5.1e-11 "
    "VSAT=1.0e5 A0=1.9 AGS=0.42 KETA=-0.012 RDSW=105 PRWG=0.5 PRWB=-0.2 VOFF=-0.09 "
    "NFACTOR=2.3 ETA0=3.1m ETAB=9.7u DSUB=0.017 PCLM=0.73 PDIBLC1=0.18 PDIBLC2=2.2m "
    "DROUT=0.73 DELTA=0.01 CGDO=0.78n CGSO=0.78n CGBO=1p CJ=0.96m PB=0.8 MJ=0.38 "
    "CJSW=0.26n PBSW=0.8 MJSW=0.1"
)
BSIM3 = f""".model NM NMOS ({_BSIM3} VTH0=0.37 U0=280)
.model PM PMOS ({_BSIM3} VTH0=-0.39 U0=115)"""

_BSIM4 = "LEVEL=14 VERSION=4.5 TOXE=3n"
BSIM4 = f""".model NM NMOS ({_BSIM4} VTH0=0.4 U0=0.04)
.model PM PMOS ({_BSIM4} VTH0=-0.4 U0=0.012)"""

# uA741 at transistor level: 20 BJTs, 11 resistors, one compensation capacitor.
OPAMP = """\
.subckt ua741 inp inn out vcc vee
Q1 c8 inp e1 QN
Q2 c8 inn e2 QN
Q3 c3 b34 e1 QP
Q4 c4 b34 e2 QP
Q5 c3 b56 e5 QN
Q6 c4 b56 e6 QN
Q7 vcc c3 b56 QN
Q8 c8 c8 vcc QP
Q9 b34 c8 vcc QP
Q10 b34 b11 e10 QN
Q11 b11 b11 vee QN
Q12 b12 b12 vcc QP
Q13 c13 b12 vcc QP
Q14 vcc c13 e14 QN
Q16 vcc c4 e16 QN
Q17 c17 e16 e17 QN
Q18 c13 b18 c17 QN
Q20 vee c17 e20 QP
R1 e5 vee 1k
R2 e6 vee 1k
R3 b56 vee 50k
R4 e10 vee 5k
R5 b12 b11 39k
R6 e14 out 27
R7 out e20 22
R8 e17 vee 100
R9 e16 vee 50k
R10 c13 b18 4.5k
R11 b18 c17 7.5k
CC c4 c17 30p
.ends ua741
.model QN NPN (IS=1e-14 BF=200 VAF=100 RB=200 RC=20 CJE=1p CJC=0.5p TF=0.35n TR=10n IKF=10m)
.model QP PNP (IS=1e-14 BF=50 VAF=50 RB=300 RC=30 CJE=1.5p CJC=1p TF=20n TR=200n IKF=5m)"""

# 28-transistor mirror full adder. Ports: a b ci s co vdd.
FULL_ADDER = """\
.subckt fa a b ci s co vdd
MP1 n1 a vdd vdd PM W=2u L={L}
MP2 n1 b vdd vdd PM W=2u L={L}
MP3 cb ci n1 vdd PM W=2u L={L}
MP4 n2 a vdd vdd PM W=2u L={L}
MP5 cb b n2 vdd PM W=2u L={L}
MN1 n3 a 0 0 NM W=1u L={L}
MN2 n3 b 0 0 NM W=1u L={L}
MN3 cb ci n3 0 NM W=1u L={L}
MN4 n4 a 0 0 NM W=1u L={L}
MN5 cb b n4 0 NM W=1u L={L}
MP6 n5 a vdd vdd PM W=2u L={L}
MP7 n5 b vdd vdd PM W=2u L={L}
MP8 n5 ci vdd vdd PM W=2u L={L}
MP9 sb cb n5 vdd PM W=2u L={L}
MP10 n6 a vdd vdd PM W=3u L={L}
MP11 n7 b n6 vdd PM W=3u L={L}
MP12 sb ci n7 vdd PM W=3u L={L}
MN6 n8 a 0 0 NM W=1u L={L}
MN7 n8 b 0 0 NM W=1u L={L}
MN8 n8 ci 0 0 NM W=1u L={L}
MN9 sb cb n8 0 NM W=1u L={L}
MN10 n9 a 0 0 NM W=1.5u L={L}
MN11 n10 b n9 0 NM W=1.5u L={L}
MN12 sb ci n10 0 NM W=1.5u L={L}
MP13 co cb vdd vdd PM W=2u L={L}
MN13 co cb 0 0 NM W=1u L={L}
MP14 s sb vdd vdd PM W=2u L={L}
MN14 s sb 0 0 NM W=1u L={L}
.ends fa"""

AND2 = """\
.subckt and2 a b y vdd
MP1 x a vdd vdd PM W=2u L={L}
MP2 x b vdd vdd PM W=2u L={L}
MN1 x a n 0 NM W=2u L={L}
MN2 n b 0 0 NM W=2u L={L}
MP3 y x vdd vdd PM W=2u L={L}
MN3 y x 0 0 NM W=1u L={L}
.ends and2"""


def rc_mesh(n: int, source: str) -> list[str]:
    """n x n resistor grid, a capacitor at every node, driven at one corner."""
    lines = [f"VIN in 0 {source}", "RIN in n0_0 50"]
    for r in range(n):
        for c in range(n):
            lines.append(f"C{r}_{c} n{r}_{c} 0 {50 + 10 * ((r * 7 + c * 3) % 5)}f")
            if c + 1 < n:
                lines.append(f"RH{r}_{c} n{r}_{c} n{r}_{c + 1} {90 + (r + c) % 4 * 10}")
            if r + 1 < n:
                lines.append(f"RV{r}_{c} n{r}_{c} n{r + 1}_{c} {90 + (r * c) % 4 * 10}")
    return lines


def rlc_line(sections: int) -> list[str]:
    lines = ["VIN in 0 PULSE(0 1 0 50p 50p 5n 10n)", "RS in x0 50"]
    for i in range(sections):
        lines += [
            f"L{i} x{i} y{i} 0.25n",
            f"R{i} y{i} x{i + 1} 0.05",
            f"C{i} x{i + 1} 0 0.1p",
        ]
    lines.append(f"RL x{sections} 0 50")
    return lines


def ring_oscillator(stages: int) -> list[str]:
    lines = ["VDD vdd 0 5", "VEN en 0 PULSE(0 5 1n 0.1n 0.1n 1u 2u)"]
    # Stage 0 is a NAND so the ring starts from a defined DC state.
    lines += [
        f"MPA s0 s{stages - 1} vdd vdd PM W=8u L=1u AD=16p AS=16p PD=12u PS=12u",
        "MPB s0 en vdd vdd PM W=8u L=1u AD=16p AS=16p PD=12u PS=12u",
        f"MNA s0 s{stages - 1} mid 0 NM W=8u L=1u AD=16p AS=16p PD=12u PS=12u",
        "MNB mid en 0 0 NM W=8u L=1u AD=16p AS=16p PD=12u PS=12u",
    ]
    for i in range(1, stages):
        lines += [
            f"MP{i} s{i} s{i - 1} vdd vdd PM W=8u L=1u AD=16p AS=16p PD=12u PS=12u",
            f"MN{i} s{i} s{i - 1} 0 0 NM W=4u L=1u AD=8p AS=8p PD=8u PS=8u",
            f"CL{i} s{i} 0 10f",
        ]
    return lines + [MOS1]


def ripple_adder(bits: int) -> list[str]:
    """Carry ripples end to end each time bit 0 of A toggles."""
    lines = [FULL_ADDER.replace("{L}", "0.18u"), "VDD vdd 0 1.8", "VC c0 0 0"]
    lines.append("VA0 a0 0 PULSE(0 1.8 0.5n 50p 50p 2n 4n)")
    lines += [f"VA{i} a{i} 0 0" for i in range(1, bits)]
    lines += [f"VB{i} b{i} 0 1.8" for i in range(bits)]
    for i in range(bits):
        lines += [f"XFA{i} a{i} b{i} c{i} s{i} c{i + 1} vdd fa", f"CS{i} s{i} 0 5f"]
    return lines + [f"CO c{bits} 0 5f", BSIM3]


def array_multiplier(n: int) -> list[str]:
    """n x n array multiplier: n^2 AND gates and n(n-1) full adders."""
    lines = [
        FULL_ADDER.replace("{L}", "0.18u"),
        AND2.replace("{L}", "0.18u"),
        "VDD vdd 0 1.8",
    ]
    for i in range(n):
        lines.append(f"VA{i} a{i} 0 PULSE(0 1.8 {0.3 + 0.1 * i:.1f}n 50p 50p {1.5 + 0.5 * i:.1f}n 5n)")
        lines.append(f"VB{i} b{i} 0 PULSE(0 1.8 {0.2 + 0.1 * i:.1f}n 50p 50p {2.5 - 0.3 * i:.1f}n 6n)")
    for i in range(n):
        for j in range(n):
            lines.append(f"XA{i}_{j} a{j} b{i} p{i}_{j} vdd and2")
    # Row i adds partial product i to the running sum shifted right by one.
    above = [f"p0_{j}" for j in range(1, n)] + ["0"]
    lines.append("CP0 p0_0 0 5f")
    for i in range(1, n):
        carry, sums = "0", []
        for j in range(n):
            lines.append(f"XF{i}_{j} p{i}_{j} {above[j]} {carry} s{i}_{j} k{i}_{j} vdd fa")
            carry = f"k{i}_{j}"
            sums.append(f"s{i}_{j}")
        lines.append(f"CP{i} {sums[0]} 0 5f")
        above = sums[1:] + [carry]
    lines += [f"CPH{j} {node} 0 5f" for j, node in enumerate(above)]
    return lines + [BSIM3]


def opamp_filter(sections: int, source: str) -> list[str]:
    """Cascade of unity-gain Sallen-Key low-pass sections."""
    lines = [OPAMP, "VCC vcc 0 15", "VEE vee 0 -15", f"VIN f0 0 {source}"]
    for i in range(sections):
        lines += [
            f"RA{i} f{i} m{i} 10k",
            f"RB{i} m{i} p{i} 10k",
            f"CA{i} m{i} f{i + 1} 2.2n",
            f"CB{i} p{i} 0 1n",
            f"XU{i} p{i} f{i + 1} f{i + 1} vcc vee ua741",
        ]
    return lines + [f"RL f{sections} 0 10k"]


def cockcroft_walton(stages: int) -> list[str]:
    lines = ["VAC a0 0 SIN(0 100 50k)", "RG b0 0 1m"]
    for i in range(stages):
        lines += [
            f"CA{i} a{i} a{i + 1} 100n",
            f"CB{i} b{i} b{i + 1} 100n",
            f"DA{i} b{i} a{i + 1} DM",
            f"DB{i} a{i + 1} b{i + 1} DM",
        ]
    return lines + [f"RL b{stages} 0 10meg", ".model DM D (IS=1e-12 N=1.5 RS=0.5 CJO=10p VJ=0.7 M=0.4 TT=50n BV=1000)"]


def bsim4_chain(stages: int) -> list[str]:
    lines = ["VDD vdd 0 1.2", "VIN x0 0 0"]
    for i in range(stages):
        lines += [
            f"MP{i} x{i + 1} x{i} vdd vdd PM W=2u L=0.1u",
            f"MN{i} x{i + 1} x{i} 0 0 NM W=1u L=0.1u",
        ]
    return lines + [BSIM4]


PULSE = "PULSE(0 1.8 0 20p 20p 1n 2n)"

DECKS: dict[str, tuple[str, list[str], str]] = {
    "rc_mesh_tran": ("RC mesh 24x24, clock transient", rc_mesh(24, PULSE), ".tran 20p 10n"),
    "rc_mesh_large_tran": ("RC mesh 40x40, clock transient", rc_mesh(40, PULSE), ".tran 50p 5n"),
    "rc_mesh_ac": ("RC mesh 24x24, AC sweep", rc_mesh(24, "DC 0 AC 1"), ".ac dec 20 1meg 100g"),
    "rlc_line_tran": ("Lossy RLC line, 200 sections", rlc_line(200), ".tran 20p 40n"),
    "mos1_ring_tran": ("MOS1 ring oscillator, 51 stages", ring_oscillator(51), ".tran 0.1n 200n"),
    "bsim3_adder_tran": ("BSIM3 8-bit ripple-carry adder", ripple_adder(8), ".tran 20p 8n"),
    "bsim3_multiplier_tran": ("BSIM3 4x4 array multiplier", array_multiplier(4), ".tran 20p 6n"),
    "bjt_filter_tran": ("uA741 filter, 8 sections, transient", opamp_filter(8, "SIN(0 1 5k)"), ".tran 2u 1m"),
    "bjt_filter_ac": ("uA741 filter, 8 sections, AC sweep", opamp_filter(8, "DC 0 AC 1"), ".ac dec 100 10 10meg"),
    "diode_multiplier_tran": ("Cockcroft-Walton multiplier, 20 stages", cockcroft_walton(20), ".tran 0.2u 1m"),
    "bsim4_chain_dc": ("BSIM4 inverter chain, 40 stages, DC sweep", bsim4_chain(40), ".dc VIN 0 1.2 0.002"),
}


def main() -> None:
    OUT.mkdir(exist_ok=True)
    for name, (title, body, analysis) in DECKS.items():
        text = "\n".join([f"* {title}", *body, analysis, ".end"]) + "\n"
        (OUT / f"{name}.cir").write_text(text)


if __name__ == "__main__":
    main()
