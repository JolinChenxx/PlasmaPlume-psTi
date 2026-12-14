"""A9.1 §2 diagnostic (astra 1214-psTi-F2): fraction of the metal mass in cells whose (log rho, log T, Y) table
interpolation stencil touches a failed (filled) node of the v2e tables, per snapshot of a run.

    python scripts/p2/failed_stencil.py <run_dir> --tables <v2e table dir> [--every 4] [--out file.csv]
"""
from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))
from lipsim.io import pluto  # noqa: E402
from lipsim.tables.build import read_bin  # noqa: E402


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("run", type=Path)
    ap.add_argument("--tables", type=Path, required=True)
    ap.add_argument("--every", type=int, default=4)
    ap.add_argument("--out", type=Path, default=None)
    a = ap.parse_args(argv)
    ax, cnd = read_bin(a.tables / "cond.bin")
    lr, lt, Yg = ax["log10_rho"], ax["log10_T"], ax["Y_met"]
    fm = (lambda m: (m > 0.5) & (m < 1.5))(np.nan_to_num(cnd["failmask"], nan=1.0))  # A9.3: 2 = cold limit, not a failure
    g = pluto.read_grid(a.run / "grid.out")
    idx = pluto.read_index(a.run / "dbl.out")
    er, ez = np.asarray(g.x1_edges), np.asarray(g.x2_edges)
    V = np.outer(np.diff(ez), np.pi * (er[1:] ** 2 - er[:-1] ** 2))
    rows = []
    for k in range(0, len(idx), a.every):
        n = idx[k][0]
        s = pluto.read_snapshot(a.run, n, g)
        v = s.vars
        rho, T, Y = v["rho"], v["T"], np.clip(v["tr1"], 0, 1)
        i = np.clip(np.searchsorted(lr, np.log10(np.maximum(rho, 1e-30)), "right") - 1, 0, len(lr) - 2)
        j = np.clip(np.searchsorted(lt, np.log10(np.maximum(T, 1.0)), "right") - 1, 0, len(lt) - 2)
        q = np.clip(np.searchsorted(Yg, Y, "right") - 1, 0, len(Yg) - 2)
        touch = np.zeros(rho.shape, bool)
        for di in (0, 1):
            for dj in (0, 1):
                for dq in (0, 1):
                    touch |= fm[i + di, j + dj, q + dq]
        mm = rho * Y * V
        rows.append({"snap": n, "t_ns": s.t, "metal_mass_frac_failed_stencil": float(mm[touch].sum() / max(mm.sum(), 1e-300)),
                     "cell_frac_failed_stencil_Y>0.01": float((touch & (Y > 0.01)).sum() / max((Y > 0.01).sum(), 1))})
    out = a.out or (a.run / "failed_stencil.csv")
    with open(out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    print(out, max(r["metal_mass_frac_failed_stencil"] for r in rows))


if __name__ == "__main__":
    main()
