"""Target/evaporation source tables for PLUTO (W4).

    python -m lipsim.target.build --case configs/cases/<case>.yaml --out <dir> [--shielding <run_dir>]

Without --shielding: Picard iteration 0 (unshielded intensity; vapour-mass upper bound).
With --shielding <run_dir>: reads <run_dir>/surface_transmission.npz (r [m], t [s], trans[t, r]) produced by
the PLUTO post-processing, relaxes it with the transmission used by that run (<run_dir>/source/source_meta.json
→ previous target_source.npz), and recomputes. Outputs <out>/target_source.bin (LIPTAB01, axes t, r),
<out>/target_source.npz, <out>/source_meta.json (budget, iteration index, hashes).
"""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import yaml
from scipy.interpolate import RegularGridInterpolator

from lipsim import params as P
from lipsim.tables.build import write_bin
from lipsim.target import model as tm


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--case", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--shielding", type=Path, default=None)
    a = ap.parse_args(argv)
    cfg = P.resolve(yaml.safe_load(a.case.read_text(encoding="utf-8")))
    num = cfg["numerics"]
    las = tm.Laser(cfg["laser"]["energy"], cfg["laser"]["diameter_1e2"], cfg["laser"]["fwhm"], cfg["laser"].get("waveform"))
    r = np.linspace(0.0, num["r_max_over_w"] * las.w, num["rings"])
    it, shield, tau_grid = 0, None, None
    if a.shielding is not None:
        d = np.load(a.shielding / "surface_transmission.npz")
        prev_meta = json.loads((a.shielding / "source" / "source_meta.json").read_text())
        it = prev_meta["picard_iteration"] + 1
        new = RegularGridInterpolator((d["t"], d["r"]), d["trans"], bounds_error=False, fill_value=1.0)
        prev = np.load(a.shielding / "source" / "target_source.npz")
        tg, rg = prev["t"], prev["r"]
        T_, R_ = np.meshgrid(tg, rg, indexing="ij")
        tau_new = new(np.stack([T_, R_], -1))
        tau_grid = num["picard_relax"] * tau_new + (1 - num["picard_relax"]) * prev["trans_used"]
        interp = RegularGridInterpolator((tg, rg), tau_grid, bounds_error=False, fill_value=1.0)
        shield = lambda rr, tt: interp(np.stack([np.full_like(rr, tt), rr], -1))  # noqa: E731
    mat = tm.Material()
    pe = bool(cfg.get("target", {}).get("phase_explosion", False))
    bp = bool(cfg.get("target", {}).get("back_pressure", False))
    pwall = None
    if bp and a.shielding is not None and "pwall" in d.files:
        # v1k: wall-cell gas pressure of the previous run (unrelaxed; the solver applies the current pressure itself)
        pint = RegularGridInterpolator((d["t"], d["r"]), d["pwall"], bounds_error=False, fill_value=0.0)
        pwall = lambda rr, tt: pint(np.stack([np.full_like(rr, tt), rr], -1))  # noqa: E731
    o = tm.run(las, mat, r, t_end=num["t_end_ns"] * 1e-9, dt=num["dt_ns"] * 1e-9, shielding=shield, phase_explosion=pe,  # math (ns -> s)
               wall_pressure=pwall)
    trans_used = np.ones_like(o["mdot"]) if shield is None else np.array([shield(r, t) for t in o["t"]])
    A = tm.ring_area(r)
    E = {k: float((v * A).sum()) for k, v in o["E_area"].items()}
    E["stored"] = float((o["stored_area"] * A).sum())
    a.out.mkdir(parents=True, exist_ok=True)
    hm = o["melt_depth_max"]
    molten = hm > 0
    melt = {"melt_depth_axis_m": float(hm[0]),
            "melt_depth_mean_m": float((hm * A)[molten].sum() / A[molten].sum()) if molten.any() else 0.0,  # area mean over molten rings
            "melt_radius_m": float(r[molten].max()) if molten.any() else 0.0}
    # v1x3 (review_1202 N2): melt history -> crater depth D(t) = area mean over the rings molten by t of their running
    # deepest liquid layer, kept non-decreasing (a crater does not refill); crater radius R(t) = outermost molten ring by t
    mh = o["melt_depth_hist"]
    Dt, Rt = np.zeros(len(o["t"])), np.zeros(len(o["t"]))
    for n in range(len(o["t"])):
        mo = mh[n] > 0
        if mo.any():
            Dt[n] = (mh[n] * A)[mo].sum() / A[mo].sum()
            Rt[n] = r[mo].max()
    Dt, Rt = np.maximum.accumulate(Dt), np.maximum.accumulate(Rt)
    keep = np.unique(np.linspace(0, len(o["t"]) - 1, min(len(o["t"]), 2001)).astype(int))  # num (table resolution)
    (a.out / "melt_history.csv").write_text("t_ns,D_m,R_m\n" + "".join(f"{o['t'][k] * 1e9:.4f},{Dt[k]:.6e},{Rt[k]:.6e}\n" for k in keep))  # math (s -> ns)
    fields = {k: o[k] for k in ("mdot", "Tv", "rhov", "uv", "Ts", "A", "I_inc", "q_abs", "q_overcap", "mdot_bp")}
    np.savez_compressed(a.out / "target_source.npz", t=o["t"], r=r, trans_used=trans_used, **fields)
    write_bin(a.out / "target_source.bin", {"t": o["t"], "r": r}, {k: fields[k] for k in ("mdot", "Tv", "rhov", "uv", "Ts", "A")})
    meta = {"case": cfg["name"], "picard_iteration": it, "shielding_from": str(a.shielding) if a.shielding else None,
            "budget_J": E, "absorbed_fraction": E["abs"] / E["inc"], "overcap_fraction_of_absorbed": E["overcap"] / E["abs"],
            "U4_triggered": E["overcap"] / E["abs"] > 0.2,  # num: PLAN v3 §3.6 threshold
            "vaporised_mass_kg": E["mass"], "phase_explosion": pe, "back_pressure": bp,
            "wall_pressure_from_previous_run": pwall is not None, "pe_mass_kg": E.get("pe_mass", 0.0), **melt, "registry_sha256": P.registry_hash(),
            "bin_sha256": hashlib.sha256((a.out / "target_source.bin").read_bytes()).hexdigest()}
    (a.out / "source_meta.json").write_text(json.dumps(meta, indent=1))
    print(json.dumps({k: meta[k] for k in ("case", "picard_iteration", "absorbed_fraction", "vaporised_mass_kg", "U4_triggered")}))


if __name__ == "__main__":
    main()
