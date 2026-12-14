"""v1 delivery package (PREREG_psTi A8, astra 1214-psTi-D items 2-3): per member, frames of filter b (self-absorbed),
S2 + S3 on one common detector canvas, the declared defocus applied there, and a metrics table computed from the
absolute radiance with ONE gain per member (series maximum over all delays).

    python scripts/p2/delivery.py --root results/T002 --out results/T002/DELIVERY

Metrics per member, delay and defocus (low = in focus, baseline = 250 um):
  L_rad          integrated band radiance [W m^-2 sr^-1 summed over pixels]
  L_rel          L_rad / max over the member's delays
  peak_8bit      peak grey level with the member gain (max -> 255)
  zc, sigma_x, sigma_z   radiance-weighted centroid height and widths [um] (lipsim.pipeline.metrics.radiance_moments)
  top_um         highest pixel row whose radiance exceeds 5% of the member's in-focus series maximum
  frac_np_thin   thin NP fraction of the in-band radiance (v2e only; empty for v1)
"""
from __future__ import annotations

import argparse
import csv
import json
import sys
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "src"))
sys.path.insert(0, str(REPO / "scripts" / "p2"))
from frames_figure import canvas, load_member  # noqa: E402
from lipsim import params as P  # noqa: E402
from lipsim.image import camera  # noqa: E402
from lipsim.pipeline.metrics import radiance_moments  # noqa: E402

MEMBERS = {  # id: (label, stages)
    "M1": ("30 mW, w0 31, f_u 1 (central)", "S2,S3"), "M2": ("10 mW, w0 31, f_u 1 (central)", "S2,S3"),
    "M3": ("30 mW, f_u 0.5", "S2,S3"), "M4": ("10 mW, f_u 0.5", "S2,S3"), "M5": ("30 mW, NEC trap", "S2,S3"),
    "M6": ("30 mW, w0 27", "S2,S3"), "M7": ("10 mW, NEC trap", "S2,S3"), "M8": ("10 mW, w0 27", "S2,S3"),
    "M9": ("30 mW, w0 32", "S2,S3"),
}


def member_frames(d: Path, stages, defocus_um):
    ts, fr, um = load_member(d, "b", "sa", stages)
    H = max(f.shape[0] for f in fr)
    W = max(f.shape[1] for f in fr)
    fr = canvas(fr, H, W)
    return ts, [camera.blur(f, um, defocus_um) for f in fr], um


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", type=Path, default=REPO / "results/T002")
    ap.add_argument("--out", type=Path, default=REPO / "results/T002/DELIVERY")
    a = ap.parse_args(argv)
    a.out.mkdir(parents=True, exist_ok=True)
    dfc = P.get("defocus_um_scenarios")
    rows = []
    for mid, (label, st) in MEMBERS.items():
        d = a.root / mid
        if not d.exists():
            continue
        stages = st.split(",")
        ts, foc, um = member_frames(d, stages, dfc["low"])
        gmax_focus = max(float(np.nanmax(f)) for f in foc)
        for dname in ("low", "baseline"):
            ts_, frs, _ = (ts, foc, um) if dname == "low" else member_frames(d, stages, dfc[dname])
            Ls = [float(np.nansum(f)) for f in frs]
            Lmax = max(Ls)
            gmax = max(float(np.nanmax(f)) for f in frs)
            for t, f, L in zip(ts_, frs, Ls):
                m = radiance_moments(f, um)
                above = np.where((f > 0.05 * gmax_focus).any(axis=1))[0]
                top = (f.shape[0] - above.min()) * um if above.size else 0.0
                rows.append({"member": mid, "label": label, "defocus": dname, "t_ns": t, "L_rad": L,
                             "L_rel": L / Lmax if Lmax > 0 else float("nan"),
                             "peak_8bit": int(round(255 * float(np.nanmax(f)) / gmax)) if gmax > 0 else 0,
                             "zc_um": m["rad_zc_um"], "sigma_x_um": m["rad_sigma_x_um"], "sigma_z_um": m["rad_sigma_z_um"],
                             "top_um": top})
    with open(a.out / "metrics_v1_filter_b_sa.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        for r in rows:
            w.writerow({k: (f"{v:.6g}" if isinstance(v, float) else v) for k, v in r.items()})
    (a.out / "members.json").write_text(json.dumps(MEMBERS, indent=1, ensure_ascii=False))
    print(len(rows), "rows")


if __name__ == "__main__":
    main()
