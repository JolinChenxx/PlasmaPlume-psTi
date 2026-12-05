"""Pulse-number estimates for the experiment (PREREG_psTi A6; ESTIMATES, not fitted to any image).
Inputs: measured single-pulse depth law d1(F) (R1/R2), incubation F_th(N) = F_th(1) N^(S-1) with S from R1 (0.24 J/cm^2,
N=1) and Zheng 2014 (0.109 J/cm^2, N=2000; both 10 ps, 1064 nm, Ti6Al4V), and an absorptance ratio a_n = A_n/A_1 bracket
for LIPSS-covered surfaces. Per-pulse depth: d_n(F) = d1(a_n F F_th(1)/F_th(n)) (Liu-type shift of the log law).
Outputs: per-pulse removed mass m_n relative to m_1, cumulative centre crater depth, for 10 and 30 mW, w0 = 31 um."""
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))
from lipsim.source.semi_empirical import measured_depth_nm  # noqa: E402

S = 1 + np.log(0.109 / 0.24) / np.log(2000.0)
RHO = 4430.0
out = {"S_incubation": S, "cases": []}
r = np.linspace(0, 60e-6, 3001)
for P in (10, 30):
    E = P * 1e-3 / 1000
    w0 = 31e-6
    F0 = 2 * E / (np.pi * w0**2) / 1e4
    for a_sat in (1.0, 1.5, 2.0):
        rows = []
        cum = 0.0
        m1 = None
        for n in range(1, 1001):
            a_n = 1 + (a_sat - 1) * (1 - np.exp(-(n - 1) / 10.0))   # LIPSS absorptance growth, e-folding 10 pulses (bracket)
            shift = a_n * n ** (1 - S)                               # F_th(1)/F_th(n) = n^(1-S)
            F = F0 * np.exp(-2 * r**2 / w0**2)
            d = measured_depth_nm(F * shift)
            m = float(np.trapezoid(2 * np.pi * r * d * 1e-9 * RHO, r))
            m1 = m1 or m
            cum += float(d[0])
            if n in (1, 2, 3, 5, 10, 20, 50, 100, 200, 500, 1000):
                rows.append({"n": n, "m_rel": m / m1, "d_centre_nm": float(d[0]), "crater_centre_um": cum / 1e3,
                             "r_th_um": float(r[d > 0].max() * 1e6) if (d > 0).any() else 0.0})
        out["cases"].append({"P_mW": P, "F0": F0, "A_ratio_sat": a_sat, "rows": rows})
        print(f"P={P} mW F0={F0:.2f} A_sat/A1={a_sat}: " + "; ".join(f"n={x['n']}: m/m1={x['m_rel']:.2f}, crater={x['crater_centre_um']:.2f}um" for x in rows if x['n'] in (1, 5, 10, 50, 100, 1000)))
Path(sys.argv[1]).write_text(json.dumps(out, indent=1))
print("S =", round(S, 4))
