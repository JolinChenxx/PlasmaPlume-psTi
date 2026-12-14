"""A9.3 smoke diagnostic (astra 1214-psTi-J item 2): sound speed across a condensation boundary.

    python scripts/p2/c2_crossing.py --tables <v2e3_t dir> [--rho 1,10] [--Y 1,0.3] [--T 3000:5000:41] [--out c2.csv]

For each (rho, Y) and T on the path, compares
  c_tab_raw   : c^2 = p_rho + (p_T/e_T)(p/rho^2 - e_rho) from the TABLE (same finite differences as pluto/lip/lip_tables.c),
  c_tab_clip  : the same after the Gamma1 floor (g1min.txt) and the 5/3 cap,
  c_direct    : the same closure from DIRECT equilibrium(condense=True) evaluations (no table interpolation).
"""
from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from farfield_setup import table  # noqa: E402
from lipsim.eos import mixture_ti as mt  # noqa: E402


def closure(pf, ef, rho, T, h=1e-3):
    p_r = (pf(rho * (1 + h), T) - pf(rho * (1 - h), T)) / (2 * h * rho)
    p_T = (pf(rho, T * (1 + h)) - pf(rho, T * (1 - h))) / (2 * h * T)
    e_T = (ef(rho, T * (1 + h)) - ef(rho, T * (1 - h))) / (2 * h * T)
    e_r = (ef(rho * (1 + h), T) - ef(rho * (1 - h), T)) / (2 * h * rho)
    p = pf(rho, T)
    return (p_r + (p_T / e_T) * (p / rho ** 2 - e_r)) if e_T > 0 else p_r, p


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--tables", type=Path, required=True)
    ap.add_argument("--rho", default="1,10")
    ap.add_argument("--Y", default="1,0.3")
    ap.add_argument("--T", default="3000:5000:41")
    ap.add_argument("--out", type=Path, default=Path("c2_crossing.csv"))
    a = ap.parse_args(argv)
    t0, t1, nt = a.T.split(":")
    Ts = np.linspace(float(t0), float(t1), int(nt))
    e_t, _ = table(a.tables / "eos.bin", "e")
    p_t, _ = table(a.tables / "eos.bin", "p")
    g1 = float((a.tables / "g1min.txt").read_text().split()[0]) if (a.tables / "g1min.txt").exists() else 1.0
    rows = []
    for rho in [float(x) for x in a.rho.split(",")]:
        for Y in [float(x) for x in a.Y.split(",")]:
            for T in Ts:
                c2t, pt = closure(lambda r, t: float(p_t(r, t, Y).ravel()[0]), lambda r, t: float(e_t(r, t, Y).ravel()[0]), rho, T)
                g = c2t * rho / pt
                c2c = min(max(g, g1), 5 / 3) * pt / rho
                try:
                    c2d, _ = closure(lambda r, t: mt.equilibrium(r, t, Y, condense=True).p,
                                     lambda r, t: mt.equilibrium(r, t, Y, condense=True).e, rho, T)
                except Exception:   # noqa: BLE001
                    c2d = float("nan")
                rows.append({"rho": rho, "Y": Y, "T": T, "c_tab_raw": np.sqrt(max(c2t, 0)), "c_tab_clip": np.sqrt(c2c),
                             "c_direct": np.sqrt(c2d) if c2d == c2d and c2d > 0 else float("nan"), "Gamma1_tab": g})
    with open(a.out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    r = np.array([[x["c_tab_clip"], x["c_direct"]] for x in rows])
    ok = np.isfinite(r).all(1)
    print(f"{a.out}: max |c_clip/c_direct - 1| = {np.max(np.abs(r[ok, 0] / r[ok, 1] - 1)):.3f} over {ok.sum()} points")


if __name__ == "__main__":
    main()
