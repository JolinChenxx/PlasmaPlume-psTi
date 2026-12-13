"""Quick-look maps of a PLUTO psTi run: log rho, T, Y_met and v_z at selected snapshots.
    python scripts/p2/quicklook.py <run_dir> [--snaps 0,2,6] [--out file.png]"""
import argparse
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))
from lipsim.io import pluto  # noqa: E402

ap = argparse.ArgumentParser()
ap.add_argument("run", type=Path)
ap.add_argument("--snaps", default=None)
ap.add_argument("--out", type=Path, default=None)
a = ap.parse_args()
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
g = pluto.read_grid(a.run / "grid.out")
idx = pluto.read_index(a.run / "dbl.out")
ns = [int(x) for x in a.snaps.split(",")] if a.snaps else [idx[0][0], idx[len(idx) // 2][0], idx[-1][0]]
er, ez = np.asarray(g.x1_edges), np.asarray(g.x2_edges)
q = [("rho", "log10 ρ (kg/m³)", lambda v: np.log10(v["rho"]), "viridis"), ("T", "log10 T (K)", lambda v: np.log10(v["T"]), "inferno"),
     ("Y", "Y_met", lambda v: v["tr1"], "magma"), ("vz", "v_z (km/s)", lambda v: v["vx2"], "coolwarm")]
fig, axs = plt.subplots(len(ns), 4, figsize=(14, 3.4 * len(ns)), constrained_layout=True, squeeze=False)
for i, n in enumerate(ns):
    s = pluto.read_snapshot(a.run, n, g)
    for j, (k, lab, f, cm) in enumerate(q):
        ax = axs[i, j]
        im = ax.pcolormesh(er, ez, f(s.vars), cmap=cm, shading="flat")
        ax.set_aspect("equal")
        ax.set_title(f"t = {s.t:.2f} ns  {lab}", fontsize=9)
        fig.colorbar(im, ax=ax, shrink=0.8)
        if i == len(ns) - 1:
            ax.set_xlabel("r (µm)")
        if j == 0:
            ax.set_ylabel("z (µm)")
out = a.out or a.run / "quicklook.png"
fig.savefig(out, dpi=110)
print(out)
