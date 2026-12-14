"""Consistent refill of the NP fields of a v2e table set (astra 1214-psTi-H major 1; PREREG_psTi A9.2).

    python scripts/p2/fix_np_fill.py <v2e_t dir> --out <new dir> [--g1min 0.01]

At failed nodes (cond.bin failmask = 1) the builder filled every field independently, so nec_np could exceed nec_thin.
Here, at fixed (rho, Y) along log T, using successful nodes only:
  - Efv_np, fv_np, Ycond and the c_* densities are refilled by LINEAR interpolation (they vanish across phase
    boundaries; log interpolation would erase them);
  - nec_np is recomputed from Efv_np and T with the declared 300-1100 nm Rayleigh band integral;
  - the gas part of the thin NEC, g = nec_thin - nec_np (successful nodes), is refilled in log space;
  - nec_thin = g + nec_np at every node (the identity is checked everywhere). nec_trap (gas only) is unchanged.
eos.bin, species.bin, pop.bin are copied unchanged; g1min.txt (Gamma1 floor read by pluto/lip/lip_tables.c) is written.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import shutil
import sys
from pathlib import Path

import numpy as np
from scipy.integrate import trapezoid

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))
from lipsim import params as P  # noqa: E402
from lipsim.tables.build import read_bin, write_bin  # noqa: E402


def nec_np(efv, T):
    h, c, k = P.get("h"), P.get("c"), P.get("k_B")
    lam = np.linspace(300e-9, 1100e-9, 401)
    x = np.minimum(h * c / (lam[:, None] * k * T[None, :]), 700.0)
    Bl = 2 * h * c * c / lam[:, None] ** 5 / np.expm1(x)
    return 6 * np.pi * efv * trapezoid(Bl / lam[:, None], lam, axis=0)[None, :, None]


def refill(v, bad, lt, log):
    v = v.copy()
    for i in range(v.shape[0]):
        for k in range(v.shape[2]):
            b = bad[i, :, k]
            if not b.any():
                continue
            g = ~b
            if g.sum() < 2:
                continue
            if log:
                col = np.log(np.maximum(v[i, g, k], 1e-300))
                v[i, b, k] = np.exp(np.interp(lt[b], lt[g], col))
            else:
                v[i, b, k] = np.interp(lt[b], lt[g], v[i, g, k])
    return v


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("src", type=Path)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--g1min", type=float, default=0.01)
    a = ap.parse_args(argv)
    if a.out.resolve() == a.src.resolve():
        raise SystemExit("write to a new directory")
    a.out.mkdir(parents=True, exist_ok=False)
    ax, cnd = read_bin(a.src / "cond.bin")
    axo, opt = read_bin(a.src / "opt.bin")
    lt = ax["log10_T"]
    T = 10.0 ** lt
    bad = np.nan_to_num(cnd["failmask"], nan=1.0) > 0.5
    cnd = dict(cnd)
    for k in [k for k in cnd if k.startswith("c_")] + ["Efv_np", "fv_np", "Ycond"]:
        cnd[k] = np.maximum(refill(cnd[k], bad, lt, log=False), 0.0)
    cnd["nec_np"] = nec_np(cnd["Efv_np"], T)
    gas = np.maximum(opt["nec_thin"] - np.where(bad, 0.0, cnd["nec_np"]), 1e-300)
    gas = refill(gas, bad, lt, log=True)
    opt = dict(opt)
    opt["nec_thin"] = gas + cnd["nec_np"]
    ident = float(np.max(np.abs(opt["nec_thin"] - gas - cnd["nec_np"]) / np.maximum(opt["nec_thin"], 1e-300)))
    assert ident < 1e-12 and np.all(opt["nec_thin"] >= cnd["nec_np"]) and np.all(np.isfinite(opt["nec_thin"]))
    write_bin(a.out / "opt.bin", axo, opt)
    write_bin(a.out / "cond.bin", ax, cnd)
    for fn in ("eos.bin", "species.bin", "pop.bin"):
        shutil.copy2(a.src / fn, a.out / fn)
    (a.out / "g1min.txt").write_text(f"{a.g1min}\n")
    sha = {fn: hashlib.sha256((a.out / fn).read_bytes()).hexdigest() for fn in ("eos.bin", "species.bin", "pop.bin", "opt.bin", "cond.bin", "g1min.txt")}
    (a.out / "SHA256SUMS").write_text("".join(f"{v}  {k}\n" for k, v in sha.items()))
    man = {"source": str(a.src), "failed_nodes": int(bad.sum()), "identity_max_rel": ident, "g1min": a.g1min,
           "nodes_np_exceeding_total_before": None, "files": sha}
    (a.out / "manifest_fix.json").write_text(json.dumps(man, indent=1))
    print(json.dumps(man, indent=1)[:600])


if __name__ == "__main__":
    main()
