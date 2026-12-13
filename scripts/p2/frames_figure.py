"""Camera-style frame sequence figure for ps-Ti members (PREREG_psTi A8 §3; display only, no fitting).

    python scripts/p2/frames_figure.py --members M1=<dir>[,label] M2=<dir> ... --out fig.png
           [--filter b] [--mode sa|thin] [--defocus baseline|low|high] [--stages S2,S3] [--norm member|shared]
           [--times 10,20,...] [--crop-um W,H]

Each member dir holds img_<stage>/ (lipsim.image.run_ti outputs: frames_<filter>.npz). Per astra 1214-psTi-D:
- one stage set per row (--stages, e.g. S2,S3 or S2c,S3c for the resolution member), duplicate delays rejected;
- the UNBLURRED radiance of every stage is placed on one common detector canvas (surface at the bottom edge, axis at the
  centre, size = the largest stage frame) and the declared defocus disk (registry defocus_um_scenarios) is applied there,
  so S2 and S3 frames are blurred identically;
- norm=member: one 8-bit gain per member row over all its frames (series maximum -> 255); norm=shared: one absolute log
  scale for all rows (W m^-2 sr^-1).
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))


def load_member(d: Path, filt: str, mode: str, stages):
    ts, fr, um = [], [], None
    for st in stages:
        f = d / f"img_{st}" / f"frames_{filt}.npz"
        if not f.exists():
            continue
        z = np.load(f, allow_pickle=True)
        for t, a in zip(z["t_ns"], z[mode]):
            if any(abs(float(t) - u) < 1e-6 for u in ts):
                raise ValueError(f"{d}: duplicate delay {t} ns across stages {stages}")
            ts.append(float(t))
            fr.append(np.asarray(a, float))
        u = float(z["um_per_px"])
        if um is not None and abs(u - um) > 1e-9:  # astra 1214-psTi-E: reject mixed pixel scales
            raise ValueError(f"{d}: stages have different um_per_px ({um} vs {u})")
        um = u
    missing = [st for st in stages if not (d / f"img_{st}" / f"frames_{filt}.npz").exists()]
    if missing:
        print(f"warning: {d}: requested stages without frames: {missing}")
    return ts, fr, um


def canvas(frames, H, W):
    out = []
    for a in frames:
        h, w = a.shape
        c = np.zeros((H, W))
        x0 = (W - w) // 2
        c[H - h:, x0:x0 + w] = a          # surface row at the bottom, axis column centred (W, w odd)
        out.append(c)
    return out


def crop(a, um, W_um, H_um):
    H, W = a.shape
    w = int(round(W_um / um / 2))
    h = int(round(H_um / um))
    c = W // 2
    return a[max(H - h, 0):, max(c - w, 0):c + w + 1]


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--members", nargs="+", required=True)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--filter", default="b")
    ap.add_argument("--mode", default="sa", choices=["sa", "thin"])
    ap.add_argument("--defocus", default="baseline")
    ap.add_argument("--stages", default="S2,S3")
    ap.add_argument("--norm", default="member", choices=["member", "shared"])
    ap.add_argument("--times", default=None)
    ap.add_argument("--crop-um", default="600,450")
    ap.add_argument("--title", default="")
    a = ap.parse_args(argv)
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import LogNorm
    from lipsim import params as P
    from lipsim.image import camera
    defoc = float(P.get("defocus_um_scenarios")[a.defocus])
    Wc, Hc = (float(x) for x in a.crop_um.split(","))
    rows = []
    for spec in a.members:
        name, rest = spec.split("=", 1)
        path, _, label = rest.partition(",")
        stages = [s.strip() for s in (a.stages.split(";")[0]).split(",")]
        if ":" in name:  # per-member stage override: M1c:S2c+S3c=dir
            name, st = name.split(":", 1)
            stages = st.split("+")
        ts, fr, um = load_member(Path(path), a.filter, a.mode, stages)
        if fr:
            H = max(f.shape[0] for f in fr)
            W = max(f.shape[1] for f in fr)
            fr = [camera.blur(f, um, defoc) for f in canvas(fr, H, W)]
        rows.append((label or name, ts, fr, um))
    tsel = [float(x) for x in a.times.split(",")] if a.times else sorted({t for r in rows for t in r[1]})
    nr, nc = len(rows), len(tsel)
    fig, axs = plt.subplots(nr, nc, figsize=(1.55 * nc + 1.2, 1.35 * nr * Hc / Wc * 1.25 + 0.9), squeeze=False)
    gmax = max((np.nanmax(f) for r in rows for f in r[2] if f.size), default=1.0)
    for i, (label, ts, fr, um) in enumerate(rows):
        rmax = max((np.nanmax(f) for f in fr), default=1.0)
        for j, t in enumerate(tsel):
            ax = axs[i, j]
            ax.set_xticks([]); ax.set_yticks([])
            for s in ax.spines.values():
                s.set_visible(False)
            k = [n for n, tt in enumerate(ts) if abs(tt - t) < 1e-6]
            if not k:
                ax.set_facecolor("0.85")
                continue
            img = crop(fr[k[0]], um, Wc, Hc)
            ext = [-img.shape[1] * um / 2, img.shape[1] * um / 2, 0, img.shape[0] * um]
            if a.norm == "member":
                g = np.clip(np.rint(255 * img / rmax), 0, 255)
                ax.imshow(g, cmap="gray", vmin=0, vmax=255, extent=ext, interpolation="nearest")
            else:
                ax.imshow(np.maximum(img, gmax * 1e-4), cmap="inferno", norm=LogNorm(gmax * 1e-4, gmax), extent=ext,
                          interpolation="nearest")
            if i == 0:
                ax.set_title(f"{t:g} ns", fontsize=9)
            if j == 0:
                ax.set_ylabel(label, fontsize=8)
                ax.plot([ext[0] + 0.08 * Wc, ext[0] + 0.08 * Wc + 100], [0.9 * ext[3]] * 2, color="w", lw=2)
                ax.text(ext[0] + 0.08 * Wc + 50, 0.93 * ext[3], "100 µm", color="w", fontsize=6, ha="center", va="bottom")
    fig.suptitle(a.title or f"Synthetic side-view frames, filter {a.filter}, {a.mode}, defocus {a.defocus}, norm = {a.norm}",
                 fontsize=10)
    fig.tight_layout()
    fig.savefig(a.out, dpi=150, facecolor="white")
    print(a.out)


if __name__ == "__main__":
    main()
