"""Pulse-number image series (ps-Ti, PREREG_psTi §0 and A6): sealed ingest and metrics.

Blinding:
- `ingest` copies the files into data/exp_psTi/<set>/ (git-ignored: unpublished data never enters the public repo) and
  writes a manifest of SHA-256 hashes and the user's metadata. It never reads pixel data.
- `compute` reads the pixels and writes per-frame metrics to results/exp_sealed/<set>/ (git-ignored). With sealed=True
  (default) it returns only the SHA-256 of the metrics file, so nothing is shown until unblinding (§0) is declared.
- `series_summary` turns the metrics into per-delay trends against pulse number n (for use after unblinding).

Metadata CSV (one row per image), columns: file, P_mW, n, delay_ns, gate_ns, gain, um_per_px, [background_file].
Metrics: lipsim.pipeline.metrics.frame_metrics with the saturation level from the bit depth and a noise-relative
threshold (the 8-bit 'threshold 27' of the ns paper is not used for raw 16-bit data).
"""
from __future__ import annotations

import csv
import hashlib
import json
import shutil
from dataclasses import asdict
from pathlib import Path

import numpy as np

from lipsim.pipeline import metrics as mt

REPO = Path(__file__).resolve().parents[3]
EXP = REPO / "data" / "exp_psTi"
SEALED = REPO / "results" / "exp_sealed"
REQUIRED = ("file", "P_mW", "n", "delay_ns", "gate_ns", "gain", "um_per_px")


def _sha(p: Path) -> str:
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def read_metadata(csv_path: Path) -> list[dict]:
    with open(csv_path, newline="", encoding="utf-8-sig") as f:
        rows = list(csv.DictReader(f))
    missing = [c for c in REQUIRED if rows and c not in rows[0]]
    if missing:
        raise ValueError(f"metadata CSV lacks columns {missing}")
    for r in rows:
        for k in ("P_mW", "delay_ns", "gate_ns", "gain", "um_per_px"):
            r[k] = float(r[k])
        r["n"] = int(r["n"])
    return rows


def ingest(src_dir: Path, metadata_csv: Path, set_name: str, dest_root: Path = EXP) -> Path:
    """Copy images + metadata without opening them; write manifest.json with hashes. Returns the set directory."""
    dest = Path(dest_root) / set_name
    dest.mkdir(parents=True, exist_ok=True)
    rows = read_metadata(metadata_csv)
    files = {}
    for r in rows:
        for key in ("file", "background_file"):
            fn = r.get(key)
            if fn:
                s = Path(src_dir) / fn
                shutil.copy2(s, dest / fn)
                files[fn] = _sha(dest / fn)
    shutil.copy2(metadata_csv, dest / "metadata.csv")
    man = {"set": set_name, "n_images": len(rows), "files_sha256": files, "metadata_sha256": _sha(dest / "metadata.csv"),
           "viewed": False, "note": "ingested without reading pixel data (PREREG_psTi §0)"}
    (dest / "manifest.json").write_text(json.dumps(man, indent=1))
    return dest


def _load(path: Path) -> tuple[np.ndarray, int]:
    from PIL import Image
    im = Image.open(path)
    a = np.asarray(im)
    if a.ndim == 3:
        a = a[..., :3].astype(np.float64).mean(axis=2)
    bits = 16 if a.dtype in (np.uint16, np.int32) or a.max() > 255 else 8
    return a.astype(np.float64), bits


def compute(set_name: str, sealed: bool = True, exp_root: Path = EXP, out_root: Path = SEALED) -> str | list[dict]:
    d = Path(exp_root) / set_name
    rows = read_metadata(d / "metadata.csv")
    out = []
    for r in rows:
        img, bits = _load(d / r["file"])
        if r.get("background_file"):
            bg, _ = _load(d / r["background_file"])
            img = img - bg
        sat = (2 ** bits - 1) * 0.98
        B, s = mt.corner_stats(img)
        thr = B + 10.0 * s          # noise-relative threshold region (declared, replaces the 8-bit 27)
        old = mt.SAT_LEVEL
        mt.SAT_LEVEL = sat
        try:
            fm = asdict(mt.frame_metrics(img, r["delay_ns"], r["um_per_px"], threshold=thr))
        finally:
            mt.SAT_LEVEL = old
        fm.update({"file": r["file"], "P_mW": r["P_mW"], "n": r["n"], "gate_ns": r["gate_ns"], "gain": r["gain"],
                   "L_per_gain": fm["L"] / r["gain"] if r["gain"] else float("nan"), "bits": bits})
        out.append(fm)
    od = Path(out_root) / set_name
    od.mkdir(parents=True, exist_ok=True)
    p = od / "metrics.json"
    p.write_text(json.dumps(out, indent=1, default=float))
    return _sha(p) if sealed else out


def series_summary(metrics: list[dict], n_ref: int | None = None) -> dict:
    """Per (P, delay): arrays over n of L/gain, centroid height, sigma_x, sigma_z; normalised to n_ref (default max n)."""
    res = {}
    for m in metrics:
        res.setdefault((m["P_mW"], m["t_ns"]), []).append(m)
    out = {}
    for (P, t), ms in res.items():
        ms = sorted(ms, key=lambda x: x["n"])
        n = np.array([x["n"] for x in ms])
        L = np.array([x["L_per_gain"] for x in ms])
        ref = n_ref if n_ref is not None else n.max()
        Lref = L[n == ref][0] if (n == ref).any() else np.nan
        out[f"P{P:g}_t{t:g}"] = {"n": n.tolist(), "L_rel": (L / Lref).tolist(),
                                 "zc_um": [x["zc_um"] for x in ms],
                                 "sigma_x_um": [float(np.sqrt(x["sigma_x2_um2"])) for x in ms],
                                 "sigma_z_um": [float(np.sqrt(x["sigma_z2_um2"])) for x in ms]}
    return out
