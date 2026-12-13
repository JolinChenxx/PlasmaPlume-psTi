"""Camera-style frame sequence figure for ps-Ti members (PREREG_psTi A8 §3; display only, no fitting).

    python scripts/p2/frames_figure.py --members M1=<dir>[,label] M2=<dir> ... --out fig.png
           [--filter b] [--key sa_blur_baseline] [--norm member|shared] [--times 10,20,...] [--crop-um W,H]

Each member dir holds img_S2/ and/or img_S3/ (lipsim.image.run_ti outputs: frames_<filter>.npz). Rows = members,
columns = frame times. norm=member: each row scaled to its own series maximum (one gain per series, like the camera's
8-bit rendering, §6); norm=shared: one absolute scale (log) for all rows. The target surface is the bottom edge.
"""
from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np


def load_member(d: Path, filt: str, key: str):
    ts, fr, um = [], [], None
    for sub in ("img_S2", "img_S2c", "img_S3", "img_S3c"):
        f = d / sub / f"frames_{filt}.npz"
        if not f.exists():
            continue
        z = np.load(f, allow_pickle=True)
        k = key if key in z.files else key.replace("_blur_baseline", "")
        for t, a in zip(z["t_ns"], z[k]):
            ts.append(float(t))
            fr.append(np.asarray(a, float))
        um = float(z["um_per_px"])
    return ts, fr, um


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
    ap.add_argument("--key", default="sa_blur_baseline")
    ap.add_argument("--norm", default="member", choices=["member", "shared"])
    ap.add_argument("--times", default=None)
    ap.add_argument("--crop-um", default="600,450")
    ap.add_argument("--title", default="")
    a = ap.parse_args(argv)
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import LogNorm
    Wc, Hc = (float(x) for x in a.crop_um.split(","))
    rows = []
    for spec in a.members:
        name, rest = spec.split("=", 1)
        path, _, label = rest.partition(",")
        ts, fr, um = load_member(Path(path), a.filter, a.key)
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
    fig.suptitle(a.title or f"Synthetic side-view frames, filter {a.filter}, {a.key}, norm = {a.norm}", fontsize=10)
    fig.tight_layout()
    fig.savefig(a.out, dpi=150, facecolor="white")
    print(a.out)


if __name__ == "__main__":
    main()
