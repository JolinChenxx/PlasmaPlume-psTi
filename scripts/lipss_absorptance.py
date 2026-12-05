"""LIPSS absorptance table at 1030 nm (cold Ti6Al4V, n = 3.50, k = 3.99): sinusoidal 1D grating, RCWA (lipsim.optics.rcwa),
M = 80 orders, 48 staircase layers (converged to ~1% for TM). Writes results/lipss_absorptance/table.json and a figure."""
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from lipsim import params  # noqa: E402
from lipsim.optics import rcwa  # noqa: E402

nk = params.get("psTi_nk_1030")
em = complex(nk["n"], nk["k"]) ** 2
lam = params.get("psTi_lambda")
periods = [0.7e-6, 0.8e-6, 0.9e-6, 1.0e-6]
depths = [0, 25e-9, 50e-9, 100e-9, 150e-9, 200e-9, 300e-9]
out = {"wavelength": lam, "n": nk["n"], "k": nk["k"], "M": 80, "layers": 48, "rows": []}
for P in periods:
    for h in depths:
        row = {"period_um": P * 1e6, "depth_nm": h * 1e9}
        for pol in ("TE", "TM"):
            R, Rm, A, T = rcwa.reflectance(em, P, lam, rcwa.sinusoid_layers(h, em, 48), M=80, pol=pol)
            row[f"A_{pol}"] = A
        out["rows"].append(row)
        print(json.dumps({k: round(v, 4) for k, v in row.items()}), flush=True)
Path("results/lipss_absorptance/table.json").write_text(json.dumps(out, indent=1))
import matplotlib  # noqa: E402
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
fig, ax = plt.subplots(1, 2, figsize=(10, 3.8), sharey=True)
for i, pol in enumerate(("TM", "TE")):
    for P in periods:
        rr = [r for r in out["rows"] if abs(r["period_um"] - P * 1e6) < 1e-9]
        ax[i].plot([r["depth_nm"] for r in rr], [r[f"A_{pol}"] for r in rr], "o-", label=f"Λ = {P*1e6:.1f} µm")
    ax[i].axhline(1 - ((nk["n"] - 1) ** 2 + nk["k"] ** 2) / ((nk["n"] + 1) ** 2 + nk["k"] ** 2), color="k", ls=":", lw=1, label="flat")
    ax[i].set(xlabel="ripple depth h (nm)", title=f"{pol}: E {'⊥' if pol=='TM' else '∥'} ripples")
ax[0].set_ylabel("absorptance at 1030 nm")
ax[0].legend(fontsize=8)
fig.suptitle("Sinusoidal LIPSS on Ti6Al4V, cold optics, RCWA", fontsize=10)
fig.tight_layout()
fig.savefig("results/lipss_absorptance/absorptance_vs_depth.png", dpi=130)
