"""Pulse-number image pipeline on synthetic frames only (no experimental data)."""
import csv
import json

import numpy as np
import pytest
from PIL import Image

from lipsim.pipeline import nseries as ns


def _plume(h=120, w=160, amp=1000.0, z0=40, sx=15, sz=10, bg=100.0, seed=0):
    rng = np.random.default_rng(seed)
    y, x = np.mgrid[0:h, 0:w]
    zz = h - 1 - y
    img = bg + amp * np.exp(-((x - w / 2) ** 2) / (2 * sx**2) - ((zz - z0) ** 2) / (2 * sz**2))
    return np.clip(img + rng.normal(0, 3, img.shape), 0, 65535).astype(np.uint16)


def test_ingest_is_blind_and_compute_is_sealed(tmp_path):
    src = tmp_path / "src"
    src.mkdir()
    rows = []
    for n, amp in [(1, 200.0), (2, 500.0), (5, 900.0), (10, 1000.0)]:
        fn = f"P10_n{n}_t100.tif"
        Image.fromarray(_plume(amp=amp, seed=n)).save(src / fn)
        rows.append({"file": fn, "P_mW": 10, "n": n, "delay_ns": 100, "gate_ns": 10, "gain": 1, "um_per_px": 2.0})
    meta = tmp_path / "meta.csv"
    with open(meta, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    d = ns.ingest(src, meta, "synthetic", dest_root=tmp_path / "exp")
    man = json.loads((d / "manifest.json").read_text())
    assert man["viewed"] is False and len(man["files_sha256"]) == 4
    h = ns.compute("synthetic", sealed=True, exp_root=tmp_path / "exp", out_root=tmp_path / "sealed")
    assert isinstance(h, str) and len(h) == 64
    m = ns.compute("synthetic", sealed=False, exp_root=tmp_path / "exp", out_root=tmp_path / "sealed")
    s = ns.series_summary(m)["P10_t100"]
    assert s["n"] == [1, 2, 5, 10]
    assert s["L_rel"][0] == pytest.approx(0.2, rel=0.05)
    assert s["zc_um"][-1] == pytest.approx(80.0, rel=0.05)      # z0 = 40 px at 2 um/px
