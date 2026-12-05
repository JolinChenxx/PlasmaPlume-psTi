"""Build the semi-empirical source A (PREREG_psTi A5) for P in {10, 30} mW, w0 in {27, 31, 32} um, EOS {L, H},
f_u in {0.5, 1}. Step 1 (per EOS): 1D runs on a fluence grid; per-cell release states vs mass column.
Step 2: rings (40 over r <= 1.6 w0), interpolated in ln F. Output: results/source_A/<member>/...
Usage: python scripts/source/build_source_A.py <member> <out_dir>"""
import json
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))
from lipsim.source import semi_empirical as se  # noqa: E402

member, out = sys.argv[1], Path(sys.argv[2])
out.mkdir(parents=True, exist_ok=True)
RHO0 = 4430.0
Fgrid = np.geomspace(0.245, 2.9, 25)
runs = []
t0 = time.time()
for F in Fgrid:
    r = se.run_fluence(float(F), member)
    mu = np.cumsum(r.dm)                       # mass column at cell bottoms, kg/m^2
    runs.append({"F": float(F), "mu": mu.tolist(), "x": r.x.tolist(), "dh": r.dh.tolist(), "Tf": r.Tf.tolist(),
                 "d_fp_nm": r.d_first_principles * 1e9, "d_meas_nm": float(se.measured_depth_nm(F)[0])})
    print(json.dumps({"F": float(F), "cells": len(r.x), "d_meas": runs[-1]["d_meas_nm"], "d_fp": runs[-1]["d_fp_nm"],
                      "x_mean": float(np.mean(r.x)) if len(r.x) else None, "t": round(time.time() - t0)}), flush=True)
(out / "fluence_runs.json").write_text(json.dumps(runs))


def profile(F, mu_q):
    """x, dh, Tf at mass columns mu_q for fluence F: linear in ln F between the bracketing grid runs."""
    lF = np.log(Fgrid)
    j = int(np.clip(np.searchsorted(lF, np.log(F)) - 1, 0, len(Fgrid) - 2))
    w = float(np.clip((np.log(F) - lF[j]) / (lF[j + 1] - lF[j]), 0, 1))
    res = []
    for k in (j, j + 1):
        R = runs[k]
        mu = np.concatenate([[0.0], R["mu"]])
        res.append([np.interp(mu_q, mu[1:] - 0.5 * np.diff(mu), np.asarray(R[q])) if len(R[q]) else np.zeros_like(mu_q)
                    for q in ("x", "dh", "Tf")])
    return [(1 - w) * a + w * b for a, b in zip(*res)], (1 - w) * runs[j]["d_fp_nm"] + w * runs[j + 1]["d_fp_nm"]


summary = []
for P_mW in (10, 30):
    E = P_mW * 1e-3 / 1000.0
    for w0 in (27e-6, 31e-6, 32e-6):
        F0 = 2 * E / (np.pi * w0**2) / 1e4
        edges = np.linspace(0, 1.6 * w0, 41)
        rings = []
        for fu in (0.5, 1.0):
            tot = {"M": 0.0, "Mv": 0.0, "Mc": 0.0, "Pv": 0.0, "Pc": 0.0, "KEv": 0.0, "KEc": 0.0, "M_fp": 0.0}
            for a, b in zip(edges[:-1], edges[1:]):
                rm = 0.5 * (a + b)
                area = np.pi * (b * b - a * a)
                F = F0 * np.exp(-2 * rm * rm / (w0 * w0))
                d = float(se.measured_depth_nm(F)[0])
                mA = RHO0 * d * 1e-9                  # kg/m^2
                row = {"r_um": rm * 1e6, "F": F, "d_nm": d, "mA": mA, "area_m2": area}
                if mA > 0:
                    mu_q = np.linspace(0, mA, 200)
                    (x, dh, Tf), dfp = profile(F, mu_q)
                    u = np.sqrt(2 * fu * np.maximum(dh, 0))
                    trap = lambda y: float(np.trapezoid(y, mu_q))
                    Mv, Mc = trap(x), trap(1 - x)
                    row.update({"Mv": Mv, "Mc": Mc, "uv": trap(x * u) / max(Mv, 1e-30), "uc": trap((1 - x) * u) / max(Mc, 1e-30),
                                "Tv": trap(x * Tf) / max(Mv, 1e-30), "d_fp_nm": dfp, "ratio_A_fp": d / max(dfp, 1e-9)})
                    tot["M"] += area * mA
                    tot["Mv"] += area * Mv
                    tot["Mc"] += area * Mc
                    tot["Pv"] += area * trap(x * u)
                    tot["Pc"] += area * trap((1 - x) * u)
                    tot["KEv"] += area * trap(x * u * u) / 2
                    tot["KEc"] += area * trap((1 - x) * u * u) / 2
                    tot["M_fp"] += area * RHO0 * dfp * 1e-9
                if fu == 1.0:
                    rings.append(row)
            s = {"P_mW": P_mW, "w0_um": w0 * 1e6, "F0_Jcm2": F0, "f_u": fu, "M_ng": tot["M"] * 1e12,
                 "vap_frac": tot["Mv"] / max(tot["M"], 1e-30), "uv_mean": tot["Pv"] / max(tot["Mv"], 1e-30),
                 "uc_mean": tot["Pc"] / max(tot["Mc"], 1e-30), "KE_uJ": (tot["KEv"] + tot["KEc"]) * 1e6,
                 "E_pulse_uJ": E * 1e6, "M_A_over_M_fp": tot["M"] / max(tot["M_fp"], 1e-30)}
            summary.append(s)
            print(json.dumps({k: (round(v, 4) if isinstance(v, float) else v) for k, v in s.items()}), flush=True)
        (out / f"rings_P{P_mW}_w{int(w0 * 1e6)}.json").write_text(json.dumps(rings, indent=1))
(out / "summary.json").write_text(json.dumps(summary, indent=1))
print("DONE", member)
