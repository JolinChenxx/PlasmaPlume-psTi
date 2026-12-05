"""Pulse-n source estimates (PREREG_psTi A7). Reuses source A machinery; extends the fluence grid as needed (cached).
Usage: python scripts/source/source_vs_n.py <out_dir>"""
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))
from lipsim.source import semi_empirical as se  # noqa: E402

out = Path(sys.argv[1])
out.mkdir(parents=True, exist_ok=True)
RHO = 4430.0
S = 1 + np.log(0.109 / 0.24) / np.log(2000.0)
cache = out / "fluence_runs_L.json"
runs = json.loads(cache.read_text()) if cache.exists() else []
Fg = np.geomspace(0.245, 6.5, 32)


def get_run(F):
    for r in runs:
        if abs(r["F"] - F) < 1e-9:
            return r
    rr = se.run_fluence(float(F), "L", max_depth_nm=260.0)     # store states down to 260 nm (covers d_n)
    mu = np.cumsum(rr.dm)
    r = {"F": float(F), "mu": mu.tolist(), "x": rr.x.tolist(), "dh": rr.dh.tolist(), "Tf": rr.Tf.tolist()}
    runs.append(r)
    cache.write_text(json.dumps(runs))
    print("run F", round(F, 3), flush=True)
    return r


grid = [get_run(F) for F in Fg]


def prof(F, mu_q):
    lF = np.log(Fg)
    j = int(np.clip(np.searchsorted(lF, np.log(F)) - 1, 0, len(Fg) - 2))
    w = float(np.clip((np.log(F) - lF[j]) / (lF[j + 1] - lF[j]), 0, 1))
    vals = []
    for k in (j, j + 1):
        R = grid[k]
        mu = np.concatenate([[0.0], R["mu"]])
        mid = mu[1:] - 0.5 * np.diff(mu)
        vals.append([np.interp(mu_q, mid, np.asarray(R[q])) for q in ("x", "dh", "Tf")])
    return [(1 - w) * a + w * b for a, b in zip(*vals)]


res = []
w0 = 31e-6
edges = np.linspace(0, 1.6 * w0, 41)
for P in (10, 30):
    F0 = 2 * P * 1e-6 / (np.pi * w0**2) / 1e4
    for a_sat in (1.0, 1.5, 2.0):
        for nL in (3.0, 10.0):
            for n in (1, 2, 3, 5, 10):
                a_n = 1 + (a_sat - 1) * (1 - np.exp(-(n - 1) / nL))
                M = Mv = Pv = KE = 0.0
                for a, b in zip(edges[:-1], edges[1:]):
                    rm = 0.5 * (a + b)
                    area = np.pi * (b * b - a * a)
                    F = F0 * np.exp(-2 * rm * rm / w0**2)
                    d = float(se.measured_depth_nm(F * a_n * n ** (1 - S))[0])
                    if d <= 0:
                        continue
                    mA = RHO * d * 1e-9
                    mu_q = np.linspace(0, mA, 200)
                    x, dh, Tf = prof(F * a_n, mu_q)
                    u = np.sqrt(2 * np.maximum(dh, 0))
                    tr = lambda y: float(np.trapezoid(y, mu_q))
                    M += area * mA
                    Mv += area * tr(x)
                    Pv += area * tr(x * u)
                    KE += area * tr(u * u) / 2
                row = {"P_mW": P, "a_sat": a_sat, "n_L": nL, "n": n, "a_n": a_n, "M_ng": M * 1e12, "Mv_ng": Mv * 1e12,
                       "vap_frac": Mv / max(M, 1e-30), "uv_kms": Pv / max(Mv, 1e-30) / 1e3, "KE_uJ": KE * 1e6}
                res.append(row)
                print(json.dumps({k: round(v, 3) if isinstance(v, float) else v for k, v in row.items()}), flush=True)
(out / "source_vs_n.json").write_text(json.dumps(res, indent=1))
print("DONE")
