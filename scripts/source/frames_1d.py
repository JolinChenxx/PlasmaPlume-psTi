"""Frame sequence of one first-principles 1D source run (for presentation; no new physics, no comparison data).

Case: ring centre of 30 mW, w0 = 31 um (F0 = 1.99 J/cm^2), 1030 nm, 10 ps, EOS-L (A2), v2 optics, n = 1.
Frames: lattice density, lattice and electron temperature against height above the original surface, at fixed times.
Usage: python scripts/source/frames_1d.py [F0_Jcm2] [out_dir]
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

from lipsim.source.hydro1d import RunConfig, Target1D

TIMES_PS = (-10, 0, 10, 20, 50, 100, 200, 500)


def main():
    F = float(sys.argv[1]) if len(sys.argv) > 1 else 1.99
    out = Path(sys.argv[2]) if len(sys.argv) > 2 else Path("results/frames_1d")
    out.mkdir(parents=True, exist_ok=True)
    cfg = RunConfig(F0=F * 1e4, eos_member="L", optics="v2", t_end=0.5e-9 + 1e-15,
                    snapshots=tuple(t * 1e-12 for t in TIMES_PS))
    tg = Target1D(cfg)
    snaps = tg.run()
    rm = tg.removed_mask()
    meta = {"F0_Jcm2": F, "eos": "L (A2)", "optics": "v2", "closure": tg.closure(),
            "ablation_depth_nm": tg.ablation_depth() * 1e9, "partition_kg_m2": tg.partition(),
            "times_ps": [k * 1e12 for k in snaps]}
    ser = {f"{k*1e12:.0f}": {q: np.asarray(v).tolist() for q, v in s.items() if q in ("z", "rho", "Tl", "Te", "frag", "two")}
           for k, s in snaps.items()}
    ser["removed_final"] = rm.tolist()
    (out / "frames.json").write_text(json.dumps(ser))
    (out / "meta.json").write_text(json.dumps(meta, indent=1, default=float))

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    rho0 = tg.eos.inp.rho0
    fig, axs = plt.subplots(2, 4, figsize=(15, 7.4), sharey=True, constrained_layout=True)
    for ax, (k, s) in zip(axs.flat, sorted(snaps.items())):
        zc = 0.5 * (s["z"][1:] + s["z"][:-1])
        h = -zc * 1e9                                    # height above the original surface (nm); target below 0
        ax.semilogy(h, s["rho"] / rho0, color="#1f4e79", lw=1.6, label="ρ/ρ₀")
        ax.fill_between(h, 1e-4, s["rho"] / rho0, where=rm, color="#9ecae1", alpha=0.5, step="mid",
                        label="removed by 0.5 ns")
        ax.set_ylim(3e-4, 2)
        ax.axvline(0, color="0.6", lw=0.8, ls=":")
        ax2 = ax.twinx()
        ax2.semilogy(h, s["Te"], color="#c0392b", lw=1.2, label="T_e")
        ax2.semilogy(h, s["Tl"], color="#e67e22", lw=1.6, label="T_l")
        ax2.set_ylim(2e2, 1e5)
        if ax not in axs[:, -1]:
            ax2.set_yticklabels([])
        else:
            ax2.set_ylabel("temperature (K)")
        ax.set_title(f"t = {k*1e12:.0f} ps", fontsize=11)
        ax.set_xlim(-300, max(300.0, 1.08 * h.max()))
        ax.set_xlabel("height above original surface (nm)", fontsize=9)
    for ax in axs[:, 0]:
        ax.set_ylabel("lattice density ρ/ρ₀")
    h1, l1 = axs[0, 0].get_legend_handles_labels()
    fig.legend(h1 + [plt.Line2D([], [], color="#c0392b"), plt.Line2D([], [], color="#e67e22")],
               l1 + ["electron T_e", "lattice T_l"], loc="outside lower center", ncol=4, frameon=False)
    fig.suptitle(f"Ti6Al4V, 10 ps / 1030 nm, single pulse, F₀ = {F:.2f} J/cm² (ring centre, 30 mW, w₀ = 31 µm)\n"
                 f"1D two-temperature hydrodynamics, first-principles (EOS-L, v2 optics); t = 0 at the pulse peak; "
                 f"this model under-removes (G1: ×0.3–0.5 of measured depth)", fontsize=11)
    fig.savefig(out / "frames_1d.png", dpi=160)
    print(json.dumps(meta, default=float))


if __name__ == "__main__":
    main()
