"""Validate a ps-Ti table directory (astra 1214-psTi-F2 conditions for starting v2e members).

    python scripts/p2/validate_tables.py <table_dir> [--out validation.json]

Reports: non-finite / non-positive / non-monotone (in T at fixed rho, Y) counts of e and p; failed-node counts
(cond.bin failmask) in total, for T >= 1500 K, and per Y node; and, for the plume-relevant box
(1e-3 <= rho <= 1e2 kg/m3, 1500 <= T <= 8000 K, Y >= 0.01), the failed fraction and the largest relative jump of e
between T neighbours (to spot fill artefacts).
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))
from lipsim.tables.build import read_bin  # noqa: E402


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("dir", type=Path)
    ap.add_argument("--out", type=Path, default=None)
    a = ap.parse_args(argv)
    ax, eos = read_bin(a.dir / "eos.bin")
    lr, lt, Y = ax["log10_rho"], ax["log10_T"], ax["Y_met"]
    e, p = eos["e"], eos["p"]
    out = {"shape": list(e.shape),
           "nonfinite_e_p": int((~np.isfinite(e)).sum() + (~np.isfinite(p)).sum()),
           "nonpositive_e_p": int(((e <= 0) | (p <= 0)).sum()),
           "nonmonotone_e": int((np.diff(e, axis=1) <= 0).sum()),
           "nonmonotone_p": int((np.diff(p, axis=1) <= 0).sum())}
    if (a.dir / "cond.bin").exists():
        axc, cnd = read_bin(a.dir / "cond.bin")
        if "failmask" not in cnd:
            raise SystemExit("cond.bin without failmask (astra 1214-psTi-H minor)")
        for k in ("log10_rho", "log10_T", "Y_met"):
            if not np.array_equal(axc[k], ax[k]):
                raise SystemExit(f"axis {k} differs between eos.bin and cond.bin")
        out["cold_limit_nodes"] = int((np.nan_to_num(cnd["failmask"]) > 1.5).sum())
        out["g1min_file"] = (a.dir / "g1min.txt").read_text().strip() if (a.dir / "g1min.txt").exists() else None
        fm = (lambda m: (m > 0.5) & (m < 1.5))(np.nan_to_num(cnd["failmask"], nan=1.0))  # A9.3: 2 = cold limit, not a failure
        T = 10.0 ** lt
        R = 10.0 ** lr
        out["failed_total"] = int(fm.sum())
        out["failed_T_ge_1500K"] = int(fm[:, T >= 1500.0, :].sum())
        out["failed_per_Y"] = {f"{y:g}": int(fm[:, :, k].sum()) for k, y in enumerate(Y)}
        box = (R[:, None, None] >= 1e-3) & (R[:, None, None] <= 1e2) & (T[None, :, None] >= 1500) & \
              (T[None, :, None] <= 8000) & (Y[None, None, :] >= 0.01)
        out["plume_box_nodes"] = int(box.sum())
        out["plume_box_failed"] = int((fm & box).sum())
        jump = np.abs(np.diff(np.log(np.maximum(e, 1e-300)), axis=1))
        bj = box[:, 1:, :] & box[:, :-1, :]
        out["plume_box_max_dlnE_per_node"] = float(jump[bj].max()) if bj.any() else float("nan")
        out["Ycond_max"] = float(np.nanmax(cnd.get("Ycond", np.zeros(1))))
    if (a.dir / "cond.bin").exists():   # v2.1 schema: Efv_np in opt.bin identical to cond.bin, finite, >= 0
        _, opt = read_bin(a.dir / "opt.bin")
        _, cnd2 = read_bin(a.dir / "cond.bin")
        out["opt_has_Efv_np"] = "Efv_np" in opt
        out["Efv_np_ok"] = bool("Efv_np" in opt and np.array_equal(opt["Efv_np"], cnd2["Efv_np"])
                                and np.all(np.isfinite(opt["Efv_np"])) and np.all(opt["Efv_np"] >= 0))
    bad = out["nonfinite_e_p"] + out["nonpositive_e_p"] + out["nonmonotone_e"] + out["nonmonotone_p"]
    out["PASS"] = bool(bad == 0 and out.get("Efv_np_ok", True))
    s = json.dumps(out, indent=1)
    print(s)
    if a.out:
        a.out.write_text(s)
    if not out["PASS"]:                  # astra 1214-psTi-J item 2: release gate
        raise SystemExit("table validation FAILED")


if __name__ == "__main__":
    main()
