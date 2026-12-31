#!/usr/bin/env python3
"""Generate one reconstructed eval circuit by 1-based index (1..226)."""

from __future__ import annotations

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent


def named_circuits() -> list[tuple[str, str, str, float, float]]:
    l1 = (1e-9, 1e-6)
    l2 = (1e-3, 1e-3)
    std = (0.01, 0.01)
    out: list[tuple[str, str, str, float, float]] = []

    def add(name: str, rel: str, body: str, tol: tuple[float, float]) -> None:
        out.append((name, rel, body, tol[0], tol[1]))

    add("[L1] Single Resistor", "dc/L1_single_resistor.cir",
        "[L1] Single Resistor\nV1 1 0 5\nR1 1 0 1k\n.op\n.end\n", l1)
    add("[L1] 3-Resistor Divider", "dc/L1_3res_divider.cir",
        "[L1] 3-Resistor Divider\nV1 top 0 12\nR1 top a 1k\nR2 a b 2k\nR3 b 0 3k\n.op\n.end\n", l1)
    add("[L1] Capacitor DC", "dc/L1_capacitor_dc.cir",
        "[L1] Capacitor DC\nV1 1 0 5\nR1 1 2 1k\nC1 2 0 1u\n.op\n.end\n", l1)
    add("[L1] Inductor DC", "dc/L1_inductor_dc.cir",
        "[L1] Inductor DC\nV1 1 0 5\nR1 1 2 1k\nL1 2 0 1m\n.op\n.end\n", l1)
    add("[L1] VCVS Gain", "dc/L1_vcvs_gain.cir",
        "[L1] VCVS Gain\nV1 in 0 1\nR1 in 0 1k\nE1 out 0 in 0 2\nR2 out 0 1k\n.op\n.end\n", l1)

    add("[L2] RC Lowpass AC", "ac/L2_rc_lowpass.cir",
        "[L2] RC Lowpass AC\nV1 1 0 AC 1\nR1 1 2 1k\nC1 2 0 1u\n.ac dec 5 1 10k\n.end\n", l2)
    add("[L2] RL Highpass AC", "ac/L2_rl_highpass.cir",
        "[L2] RL Highpass AC\nV1 1 0 AC 1\nR1 1 2 1k\nL1 2 0 10m\n.ac dec 5 1 10k\n.end\n", l2)
    add("[L2] RLC Series Resonance", "ac/L2_rlc_series.cir",
        "[L2] RLC Series Resonance\nV1 1 0 AC 1\nR1 1 2 10\nL1 2 3 1m\nC1 3 0 1u\n.ac dec 5 100 100k\n.end\n", l2)
    add("[L2] RC Step Tran", "tran/L2_rc_step.cir",
        "[L2] RC Step Tran\nV1 1 0 5\nR1 1 2 1k\nC1 2 0 1u\n.tran 10u 5m\n.end\n", l2)
    add("[L2] RL Step Tran", "tran/L2_rl_step.cir",
        "[L2] RL Step Tran\nV1 1 0 5\nR1 1 2 100\nL1 2 0 10m\n.tran 1u 500u\n.end\n", l2)
    add("[L2] RLC Tran", "tran/L2_rlc_tran.cir",
        "[L2] RLC Tran\nV1 1 0 PULSE(0 5 0 1n 1n 1m 2m)\nR1 1 2 10\nL1 2 3 1m\nC1 3 0 1u\n.tran 1u 2m\n.end\n", l2)

    add("[L3] Diode Forward DC", "dc/L3_diode_fwd.cir",
        "[L3] Diode Forward DC\nV1 1 0 0.7\nR1 1 2 1k\nD1 2 0 DMOD\n.model DMOD D (IS=1e-14 N=1)\n.op\n.end\n", std)
    add("[L3] Diode Reverse DC", "dc/L3_diode_rev.cir",
        "[L3] Diode Reverse DC\nV1 1 0 -5\nR1 1 2 1k\nD1 2 0 DMOD\n.model DMOD D (IS=1e-14 N=1)\n.op\n.end\n", std)
    add("[L3] NMOS Level 1 DC", "dc/L3_nmos_l1.cir",
        "[L3] NMOS Level 1 DC\nVDD d 0 5\nVGS g 0 2\nM1 d g 0 0 NMOD W=10u L=1u\n.model NMOD NMOS (LEVEL=1 VTO=0.7 KP=110u)\n.op\n.end\n", std)
    add("[L3] NMOS Level 1 Body Effect", "dc/L3_nmos_body.cir",
        "[L3] NMOS Level 1 Body Effect\nVDD d 0 5\nVGS g 0 2\nVBS b 0 -1\nM1 d g 0 b NMOD W=10u L=1u\n.model NMOD NMOS (LEVEL=1 VTO=0.7 KP=110u GAMMA=0.5)\n.op\n.end\n", std)
    add("[L3] PMOS Level 1 DC", "dc/L3_pmos_l1.cir",
        "[L3] PMOS Level 1 DC\nVDD s 0 5\nVSG s g 2\nM1 0 g s s PMOD W=10u L=1u\n.model PMOD PMOS (LEVEL=1 VTO=-0.7 KP=50u)\n.op\n.end\n", std)
    add("[L3] BJT NPN DC", "dc/L3_bjt_npn.cir",
        "[L3] BJT NPN DC\nVCC vcc 0 5\nVBB b 0 0.7\nRC vcc c 1k\nQ1 c b 0 NPNMOD\n.model NPNMOD NPN (IS=1e-16 BF=100)\n.op\n.end\n", std)
    add("[L3] BJT PNP DC", "dc/L3_bjt_pnp.cir",
        "[L3] BJT PNP DC\nVEE e 0 5\nVB b 0 4.3\nRC c 0 1k\nQ1 c b e PNPMOD\n.model PNPMOD PNP (IS=1e-16 BF=80)\n.op\n.end\n", std)
    add("[L3] JFET N-Channel DC", "dc/L3_jfet_n.cir",
        "[L3] JFET N-Channel DC\nVDD d 0 5\nVGS g 0 -0.5\nJ1 d g 0 JMOD\n.model JMOD NJF (VTO=-2 BETA=1e-3)\n.op\n.end\n", std)
    add("[L3] Diode Tran", "tran/L3_diode_tran.cir",
        "[L3] Diode Tran\nV1 1 0 PULSE(0 5 0 1n 1n 1u 2u)\nR1 1 2 1k\nD1 2 0 DMOD\n.model DMOD D (IS=1e-14)\n.tran 10n 2u\n.end\n", std)
    add("[L3] NMOS Tran", "tran/L3_nmos_tran.cir",
        "[L3] NMOS Tran\nVDD d 0 5\nVG g 0 PULSE(0 3 0 1n 1n 50n 100n)\nRD d out 1k\nM1 out g 0 0 NMOD W=10u L=1u\n.model NMOD NMOS (LEVEL=1 VTO=0.7 KP=110u)\n.tran 1n 100n\n.end\n", std)

    add("[L4] Body Effect Sweep", "dc/L4_body_sweep.cir",
        "[L4] Body Effect Sweep\nVDD d 0 5\nVGS g 0 2\nVBS b 0 0\nM1 d g 0 b NMOD W=10u L=1u\n.model NMOD NMOS (LEVEL=1 VTO=0.7 KP=110u GAMMA=0.4)\n.dc VBS -2 0 0.5\n.end\n", std)
    add("[L4] High-Gain Amplifier", "dc/L4_high_gain.cir",
        "[L4] High-Gain Amplifier\nVDD vdd 0 5\nVIN in 0 1.5\nRD vdd out 10k\nM1 out in 0 0 NMOD W=50u L=1u\n.model NMOD NMOS (LEVEL=1 VTO=0.7 KP=110u)\n.op\n.end\n", std)
    add("[L4] DC Sweep NMOS", "dc/L4_dc_sweep_nmos.cir",
        "[L4] DC Sweep NMOS\nVDD d 0 0\nVGS g 0 2\nM1 d g 0 0 NMOD W=10u L=1u\n.model NMOD NMOS (LEVEL=1 VTO=0.7 KP=110u)\n.dc VDD 0 5 0.5\n.end\n", std)
    add("[L4] Resistor Sweep", "dc/L4_res_sweep.cir",
        "[L4] Resistor Sweep\nV1 1 0 0\nR1 1 0 1k\n.dc V1 0 5 1\n.end\n", std)
    add("[L4] Source Stepping", "dc/L4_source_step.cir",
        "[L4] Source Stepping\nV1 1 0 5\nR1 1 2 100\nD1 2 0 DMOD\nD2 2 3 DMOD\nR2 3 0 100\n.model DMOD D (IS=1e-14)\n.op\n.end\n", std)
    add("[L4] Gmin Stepping", "dc/L4_gmin_step.cir",
        "[L4] Gmin Stepping\nV1 1 0 1\nR1 1 2 1k\nD1 2 3 DMOD\nD2 0 3 DMOD\nR2 3 0 1k\n.model DMOD D (IS=1e-15)\n.op\n.end\n", std)

    add("[L5] CMOS Inverter", "dc/L5_cmos_inv.cir",
        "[L5] CMOS Inverter\nVDD vdd 0 5\nVIN in 0 0\nM1 out in vdd vdd PMOD W=20u L=1u\nM2 out in 0 0 NMOD W=10u L=1u\n.model NMOD NMOS (LEVEL=1 VTO=0.7 KP=110u)\n.model PMOD PMOS (LEVEL=1 VTO=-0.7 KP=50u)\n.op\n.end\n", std)
    add("[L5] Differential Pair", "dc/L5_diff_pair.cir",
        "[L5] Differential Pair\nVDD vdd 0 5\nVIN1 in1 0 1.5\nVIN2 in2 0 1.5\nRD1 vdd o1 5k\nRD2 vdd o2 5k\nM1 o1 in1 s 0 NMOD W=20u L=1u\nM2 o2 in2 s 0 NMOD W=20u L=1u\nISS s 0 200u\n.model NMOD NMOS (LEVEL=1 VTO=0.7 KP=110u)\n.op\n.end\n", std)
    add("[L5] Diode Bridge", "dc/L5_diode_bridge.cir",
        "[L5] Diode Bridge\nV1 ac1 0 SIN(0 5 1k)\nD1 ac1 p DMOD\nD2 0 p DMOD\nD3 n ac1 DMOD\nD4 n 0 DMOD\nR1 p n 1k\n.model DMOD D (IS=1e-14)\n.tran 10u 2m\n.end\n", std)
    add("[L5] BJT Amplifier", "dc/L5_bjt_amp.cir",
        "[L5] BJT Amplifier\nVCC vcc 0 12\nVIN in 0 0.7\nRC vcc c 2k\nRB in b 10k\nRE e 0 500\nQ1 c b e NPNMOD\n.model NPNMOD NPN (IS=1e-16 BF=100)\n.op\n.end\n", std)
    add("[L5] Cascode", "dc/L5_cascode.cir",
        "[L5] Cascode\nVDD vdd 0 5\nVIN in 0 1.5\nVB b 0 2.5\nRD vdd out 5k\nM1 mid in 0 0 NMOD W=20u L=1u\nM2 out b mid 0 NMOD W=20u L=1u\n.model NMOD NMOS (LEVEL=1 VTO=0.7 KP=110u)\n.op\n.end\n", std)
    return out


def generated(index: int) -> tuple[str, str, str, float, float]:
    """index is 0-based into the L6+ block (0..193)."""
    std = (0.01, 0.01)
    k = index
    family = k % 16
    n = k // 16
    if family == 0:
        r = 500 + 50 * n
        body = f"[L6] Resistor ladder {n}\nV1 1 0 5\nR1 1 2 {r}\nR2 2 3 {r+100}\nR3 3 0 {r+200}\n.op\n.end\n"
        return (f"[L6] Resistor ladder {n}", f"dc/L6_rladder_{n}.cir", body, *std)
    if family == 1:
        c = 0.5e-6 * (n + 1)
        body = f"[L6] RC DC {n}\nV1 1 0 3.3\nR1 1 2 2k\nC1 2 0 {c}\n.op\n.end\n"
        return (f"[L6] RC DC {n}", f"dc/L6_rc_dc_{n}.cir", body, *std)
    if family == 2:
        body = f"[L6] RC tran {n}\nV1 1 0 PULSE(0 5 0 1n 1n 20u 40u)\nR1 1 2 {1000+100*n}\nC1 2 0 1u\n.tran 1u 40u\n.end\n"
        return (f"[L6] RC tran {n}", f"tran/L6_rc_tran_{n}.cir", body, *std)
    if family == 3:
        body = f"[L6] RL tran {n}\nV1 1 0 5\nR1 1 2 {50+10*n}\nL1 2 0 {5+n}m\n.tran 1u 200u\n.end\n"
        return (f"[L6] RL tran {n}", f"tran/L6_rl_tran_{n}.cir", body, *std)
    if family == 4:
        body = f"[L6] RC AC {n}\nV1 1 0 AC 1\nR1 1 2 {1000+50*n}\nC1 2 0 1u\n.ac dec 4 10 10k\n.end\n"
        return (f"[L6] RC AC {n}", f"ac/L6_rc_ac_{n}.cir", body, *std)
    if family == 5:
        v = 0.4 + 0.02 * (n % 15)
        body = f"[L6] Diode bias {n}\nV1 1 0 {v:.3f}\nR1 1 2 1k\nD1 2 0 DMOD\n.model DMOD D (IS=1e-14 N=1)\n.op\n.end\n"
        return (f"[L6] Diode bias {n}", f"dc/L6_diode_{n}.cir", body, *std)
    if family == 6:
        vg = 1.0 + 0.1 * (n % 20)
        body = (
            f"[L6] NMOS L1 bias {n}\nVDD d 0 5\nVGS g 0 {vg:.2f}\n"
            f"M1 d g 0 0 NMOD W={10+n}u L=1u\n"
            ".model NMOD NMOS (LEVEL=1 VTO=0.7 KP=110u)\n.op\n.end\n"
        )
        return (f"[L6] NMOS L1 bias {n}", f"dc/L6_nmos_l1_{n}.cir", body, *std)
    if family == 7:
        vg = 1.2 + 0.1 * (n % 15)
        body = (
            f"[L6] NMOS L2 bias {n}\nVDD d 0 5\nVGS g 0 {vg:.2f}\n"
            f"M1 d g 0 0 NMOD W=10u L=1u\n"
            ".model NMOD NMOS (LEVEL=2 VTO=0.7 KP=80u GAMMA=0.4 PHI=0.6)\n.op\n.end\n"
        )
        return (f"[L6] NMOS L2 bias {n}", f"dc/L6_nmos_l2_{n}.cir", body, *std)
    if family == 8:
        vg = 1.2 + 0.1 * (n % 15)
        body = (
            f"[L6] NMOS L3 bias {n}\nVDD d 0 5\nVGS g 0 {vg:.2f}\n"
            f"M1 d g 0 0 NMOD W=10u L=1u\n"
            ".model NMOD NMOS (LEVEL=3 VTO=0.7 KP=80u)\n.op\n.end\n"
        )
        return (f"[L6] NMOS L3 bias {n}", f"dc/L6_nmos_l3_{n}.cir", body, *std)
    if family == 9:
        vg = 0.8 + 0.05 * (n % 20)
        body = (
            f"[L6] BSIM3 NMOS {n}\nVDD d 0 2.5\nVGS g 0 {vg:.2f}\n"
            f"M1 d g 0 0 NMOD W=10u L=0.5u\n"
            ".model NMOD NMOS (LEVEL=49 TOX=4n VTH0=0.4 U0=400)\n.op\n.end\n"
        )
        return (f"[L6] BSIM3 NMOS {n}", f"dc/L6_bsim3_n_{n}.cir", body, *std)
    if family == 10:
        vg = 0.8 + 0.05 * (n % 20)
        body = (
            f"[L6] BSIM4 NMOS {n}\nVDD d 0 1.8\nVGS g 0 {vg:.2f}\n"
            f"M1 d g 0 0 NMOD W=10u L=0.18u\n"
            ".model NMOD NMOS (LEVEL=14 VERSION=4.5 TOXE=3n VTH0=0.4 U0=400)\n.op\n.end\n"
        )
        return (f"[L6] BSIM4 NMOS {n}", f"dc/L6_bsim4_n_{n}.cir", body, *std)
    if family == 11:
        vg = 0.8 + 0.05 * (n % 20)
        body = (
            f"[L6] BSIM3 TRAN {n}\nVDD d 0 2.5\n"
            f"VG g 0 PULSE(0 {vg:.2f} 0 1n 1n 20n 40n)\n"
            "RD d out 5k\nM1 out g 0 0 NMOD W=10u L=0.5u\n"
            ".model NMOD NMOS (LEVEL=49 TOX=4n VTH0=0.4 U0=400)\n.tran 1n 40n\n.end\n"
        )
        return (f"[L6] BSIM3 TRAN {n}", f"tran/L6_bsim3_tran_{n}.cir", body, *std)
    if family == 12:
        g = 0.001 * (1 + n % 5)
        body = (
            f"[L6] VCCS {n}\nV1 in 0 1\nR1 in 0 1k\n"
            f"G1 out 0 in 0 {g}\nR2 out 0 1k\n.op\n.end\n"
        )
        return (f"[L6] VCCS {n}", f"dc/L6_vccs_{n}.cir", body, *std)
    if family == 13:
        body = (
            f"[L6] Coupled inductors {n}\nV1 1 0 AC 1\nR1 1 2 50\n"
            f"L1 2 0 {1+n}m\nL2 3 0 {1+n}m\nK1 L1 L2 0.9\nR2 3 0 50\n"
            ".ac dec 4 10 10k\n.end\n"
        )
        return (f"[L6] Coupled inductors {n}", f"ac/L6_coupled_{n}.cir", body, *std)
    if family == 14:
        td = 1 + n
        body = (
            f"[L6] Transmission line {n}\nV1 1 0 PULSE(0 1 0 0.1n 0.1n 5n 20n)\n"
            f"R1 1 2 50\nT1 2 0 3 0 Z0=50 TD={td}n\nR2 3 0 50\n.tran 0.1n 20n\n.end\n"
        )
        return (f"[L6] Transmission line {n}", f"tran/L6_tline_{n}.cir", body, *std)
    temp = 27 + n
    body = (
        f"[L6] Diode temp {n}\nV1 1 0 0.6\nR1 1 2 1k\nD1 2 0 DMOD\n"
        f".model DMOD D (IS=1e-14 N=1)\n.temp {temp}\n.op\n.end\n"
    )
    return (f"[L6] Diode temp {n}", f"dc/L6_diode_temp_{n}.cir", body, *std)


def circuit(index: int) -> tuple[str, str, str, float, float]:
    named = named_circuits()
    if index < len(named):
        return named[index]
    return generated(index - len(named))


def main() -> None:
    if len(sys.argv) != 2:
        print("usage: generate_suite.py INDEX", file=sys.stderr)
        sys.exit(2)
    idx = int(sys.argv[1])
    if idx < 0 or idx >= 226:
        raise SystemExit("index must be 0..225")
    name, rel, body, abs_tol, rel_tol = circuit(idx)
    path = ROOT / rel
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(body)
    print(f"{name}\t{rel}\t{abs_tol}\t{rel_tol}")


if __name__ == "__main__":
    main()
