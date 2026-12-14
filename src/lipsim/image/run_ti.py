"""Synthetic side-view camera frames of a ps-Ti6Al4V PLUTO run (PREREG_psTi §5; port of lipsim.image.run, native path).

    python -m lipsim.image.run_ti --run <PLUTO output dir> --tables <dir> --times-ns 10,20,... --out <dir>
        [--filters a,b,c] [--defocus baseline|low|high[,...]] [--um-per-px 10.72] [--frame-px H,W] [--workers N]

Per PLUTO snapshot needed by a gate: SI fields from the code units of pluto/lip (definitions.h UNIT_*, lip_glue.h
LIP_*_SI); T = the stored uservar T when present (--T-source auto), otherwise the PLUTO EOS inverse of (ρ, p, Y)
(TablesTi.T_from_p, identical to lip_eos_T_from_p). Each native z row is transferred (forward_ti.band_image) at the
pixel-centre impact parameters; the emergent radiance is averaged over each pixel row with overlap weights (what a
detector row integrates; the ns native transfer path). The target surface (z = 0) is the bottom edge of the frame.

Frame labelled t: mean radiance over [t, t + gate_width] (registry), piecewise-linear in time between snapshots
(camera.gate_exact) when snapshots bracket the gate, otherwise the trapezoid over the snapshots inside the gate
(≥ 2 needed), else NaN. Blur: camera.blur with registry defocus_um_scenarios.

Outputs in --out:
  frames_<f>.npz   t_ns, um_per_px, <mode>, <mode>_lines, <mode>_continuum (unblurred, W/m^2/sr per pixel) for
                   mode in (thin, sa), and <mode>_blur_<defocus>; gate_mode per frame
  metrics_<f>_<mode>_<defocus>.csv   lipsim.pipeline.metrics.frame_metrics on the 8-bit relative rendering (series
                   maximum -> 255; the experimental gain is unknown), plus L_radiance and the mask-free radiance moments
  quicklook_<mode>_<defocus>_{log,lin,8bit}.png, image_summary.json
"""
from __future__ import annotations

import argparse
import ast
import csv
import json
import operator
import os
import re
import subprocess
import sys
import time
from dataclasses import asdict
from pathlib import Path

import numpy as np

from lipsim import params as P
from lipsim.image import camera
from lipsim.image import forward_ti as fw
from lipsim.io import pluto
from lipsim.pipeline import metrics as mt

REPO = Path(__file__).resolve().parents[3]
PLUTO_LIP = REPO / "pluto" / "lip"


# ------------------------------------------------------------------------------------------------------------ code units
_OPS = {ast.Add: operator.add, ast.Sub: operator.sub, ast.Mult: operator.mul, ast.Div: operator.truediv,
        ast.USub: operator.neg, ast.UAdd: operator.pos}


def _eval(expr: str, names: dict) -> float:
    def ev(n):
        if isinstance(n, ast.Expression):
            return ev(n.body)
        if isinstance(n, ast.Constant) and isinstance(n.value, (int, float)):
            return float(n.value)
        if isinstance(n, ast.Name) and n.id in names:
            return names[n.id]
        if isinstance(n, ast.BinOp) and type(n.op) in _OPS:
            return _OPS[type(n.op)](ev(n.left), ev(n.right))
        if isinstance(n, ast.UnaryOp) and type(n.op) in _OPS:
            return _OPS[type(n.op)](ev(n.operand))
        raise ValueError(f"unsupported expression in header: {expr!r}")
    return ev(ast.parse(expr, mode="eval"))


def _defines(path: Path) -> dict:
    out = {}
    for ln in Path(path).read_text().splitlines():
        m = re.match(r"\s*#define\s+(\w+)\s+(.+?)\s*(/\*.*)?$", ln)
        if m:
            out[m.group(1)] = m.group(2).strip()
    return out


def code_units(lip_dir: Path = PLUTO_LIP) -> dict:
    """SI value of one code unit: rho [kg/m^3], len [m], vel [m/s], time [s], prs [Pa], from definitions.h (UNIT_*,
    cgs) and the LIP_*_SI macros of lip_glue.h."""
    d = _defines(Path(lip_dir) / "definitions.h")
    names = {k: _eval(d[k], {}) for k in ("UNIT_DENSITY", "UNIT_LENGTH", "UNIT_VELOCITY")}
    g = _defines(Path(lip_dir) / "lip_glue.h")
    for k in ("LIP_RHO_SI", "LIP_LEN_SI", "LIP_VEL_SI", "LIP_TIME_SI", "LIP_PRS_SI"):
        names[k] = _eval(g[k], names)
    return {"rho": names["LIP_RHO_SI"], "len": names["LIP_LEN_SI"], "vel": names["LIP_VEL_SI"],
            "time": names["LIP_TIME_SI"], "prs": names["LIP_PRS_SI"]}


# ------------------------------------------------------------------------------------------------------------ snapshots
def snapshot_fields(run_dir, nfile, grid, units, tables: fw.TablesTi, T_source="auto"):
    """(t [s], rho [kg/m^3], T [K], Y [-], T_used) on [z, r] cells of one snapshot."""
    s = pluto.read_snapshot(run_dir, nfile, grid)
    v = s.vars
    rho = v["rho"] * units["rho"]
    Y = np.clip(v["tr1"], 0.0, 1.0)                                  # lip_Y
    if T_source not in ("auto", "stored", "eos"):
        raise ValueError(T_source)
    if T_source == "stored" or (T_source == "auto" and "T" in v):
        if "T" not in v:
            raise KeyError("snapshot has no uservar T (use --T-source eos)")
        T, used = np.asarray(v["T"], float), "stored"
    else:
        T, _ = tables.T_from_p(rho, v["prs"] * units["prs"], Y)
        used = "eos"
    return s.t * units["time"], rho, T, Y, used


def pixel_row_matrix(z_edges, row_edges):
    """M[k, j]: length of native row j inside pixel row k."""
    lo = np.maximum(row_edges[:-1, None], z_edges[None, :-1])
    hi = np.minimum(row_edges[1:, None], z_edges[None, 1:])
    return np.clip(hi - lo, 0.0, None)


def to_pixel_rows(img_native, M, px=None):
    """Overlap-weighted mean of native-row radiance over each pixel row; rows outside the domain are zero.
    Returns image with row 0 = top of the frame."""
    # astra 1213-psTi-B item 5: divide by the full pixel height (zero radiance outside the domain), so a partially
    # covered top row is not brightened
    h = np.full(M.shape[0], px) if px is not None else M.sum(1)
    out = (M @ img_native) / np.where(h > 0, h, 1.0)[:, None]
    return out[::-1]


_W = {}


def _init_worker(tables_dir, run_dir, units, T_source):
    _W["tab"] = fw.TablesTi(tables_dir)
    _W["run"] = Path(run_dir)
    _W["grid"] = pluto.read_grid(Path(run_dir) / "grid.out")
    _W["units"] = units
    _W["T_source"] = T_source


def _snapshot_images(args):
    """{filter: {mode: {component: [H, W]}}} for one snapshot."""
    nfile, filters, um, hw, r_max_m = args
    t0 = time.monotonic()
    grid, units = _W["grid"], _W["units"]
    _, rho, T, Y, used = snapshot_fields(_W["run"], nfile, grid, units, _W["tab"], _W["T_source"])
    h, w = hw
    px = um * 1e-6  # math (um -> m)
    r_edges = grid.x1_edges * units["len"]
    z_edges = grid.x2_edges * units["len"]
    nr = len(r_edges) - 1
    if r_max_m is not None:
        nr = max(min(int(np.searchsorted(r_edges, r_max_m + 1e-12, "right")) - 1, nr), 1)  # num (float guard)
    M = pixel_row_matrix(z_edges, np.arange(h + 1) * px)
    zrows = np.where(M.sum(0) > 0)[0]                                # native rows that reach the frame
    x = (np.arange(w) - (w - 1) / 2) * px
    out = {}
    for fname, (c, hwid) in filters.items():
        comps = ("total", "lines", "continuum") + (("np",) if getattr(_W["tab"], "has_np", False) else ())  # A9
        res = {m: {k: np.zeros((len(z_edges) - 1, w)) for k in comps if not (m == "sa" and k == "np")} for m in ("thin", "sa")}
        if len(zrows):
            img = fw.band_image(r_edges[:nr + 1], rho[zrows, :nr], T[zrows, :nr], Y[zrows, :nr], _W["tab"], (c, hwid), x)
            for m in img:
                for k in img[m]:
                    res[m][k][zrows] = img[m][k]
        out[fname] = {m: {k: to_pixel_rows(res[m][k], M, px) for k in res[m]} for m in res}
    return nfile, out, used, time.monotonic() - t0


# ---------------------------------------------------------------------------------------------------------------- gates
def gate_frames(snap_t, stacks, t0, width):
    """Mean over [t0, t0 + width]: exact piecewise-linear integral when snapshots bracket the gate, else the trapezoid
    over the snapshots inside (≥ 2), else None. Returns (frame or None, mode)."""
    ts = np.asarray(snap_t, float)
    eps = 1e-6 * width  # num (float guard, s; astra 1213-psTi-B item 2: was up to 0.8 ns at 800 ns)
    if len(ts) >= 2 and ts[0] <= t0 + eps and ts[-1] >= t0 + width - eps:
        lo = max(int(np.searchsorted(ts, t0 + eps, "right")) - 1, 0)
        hi = min(int(np.searchsorted(ts, t0 + width - eps, "left")), len(ts) - 1)
        sel = list(range(lo, hi + 1))
        if len(sel) >= 2:
            return camera.gate_exact(ts[sel], np.array([stacks[k] for k in sel]), t0, width), "exact"
    sel = [k for k, t in enumerate(ts) if t0 - eps <= t <= t0 + width + eps]
    if len(sel) >= 2:
        fs = np.array([stacks[k] for k in sel])
        return np.trapezoid(fs, ts[sel], axis=0) / (ts[sel][-1] - ts[sel][0]), "inside"
    return None, "none"


def _gate_need(snap_t, t0, width):
    ts = np.asarray(snap_t, float)
    eps = 1e-6 * width  # num (float guard, s)
    need = {k for k, t in enumerate(ts) if t0 - eps <= t <= t0 + width + eps}
    before = np.where(ts < t0 - eps)[0]
    after = np.where(ts > t0 + width + eps)[0]
    if len(before):
        need.add(int(before[-1]))
    if len(after):
        need.add(int(after[0]))
    return need


# ------------------------------------------------------------------------------------------------------------ quicklook
def quicklook(path, frames_by_filter, t_ns, um, metrics_by_filter, kind, title):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import LogNorm, Normalize
    fnames = list(frames_by_filter)
    nt = len(t_ns)
    ncol = min(nt, 10)  # num (panels per row)
    rows_per = int(np.ceil(nt / ncol))
    h, w = next(iter(frames_by_filter.values())).shape[1:]
    pw = 1.6
    fig, axs = plt.subplots(len(fnames) * rows_per, ncol, figsize=(pw * ncol + 1.2, pw * h / w * len(fnames) * rows_per + 0.6),
                            squeeze=False)
    ext = [-(w / 2) * um, (w / 2) * um, 0, h * um]
    for fi, fname in enumerate(fnames):
        fr = frames_by_filter[fname]
        good = np.isfinite(fr)
        vmax = float(np.nanmax(fr)) if good.any() and np.nanmax(fr) > 0 else 1.0
        if kind == "log":
            norm, data = LogNorm(vmin=vmax * 1e-4, vmax=vmax), np.maximum(fr, vmax * 1e-6)  # num (4 decades shown)
        elif kind == "lin":
            norm, data = Normalize(0, vmax), fr
        else:
            norm, data = Normalize(0, 255), camera.to_8bit(fr, 255.0 / vmax)
        im = None
        for k in range(rows_per * ncol):
            ax = axs[fi * rows_per + k // ncol, k % ncol]
            ax.set_xticks([])
            ax.set_yticks([])
            if k >= nt:
                ax.axis("off")
                continue
            im = ax.imshow(data[k], origin="upper", extent=ext, norm=norm, cmap="inferno", interpolation="nearest")
            m = metrics_by_filter[fname].get(float(t_ns[k]))
            lab = f"{fname} t={t_ns[k]:g} ns"
            if m is not None and np.isfinite(m.get("sigma_z2_um2", np.nan)):
                lab += (f"\nσz {np.sqrt(m['sigma_z2_um2']):.0f} σx {np.sqrt(m['sigma_x2_um2']):.0f}"
                        f"\nzc {m['zc_um']:.0f} µm")
            ax.text(0.02, 0.98, lab, transform=ax.transAxes, va="top", ha="left", fontsize=5.5, color="w")
        if im is not None:
            cb = fig.colorbar(im, ax=axs[fi * rows_per:(fi + 1) * rows_per, :].ravel().tolist(), fraction=0.02, pad=0.01)
            cb.set_label("8-bit (series max = 255)" if kind == "8bit" else "W m$^{-2}$ sr$^{-1}$", fontsize=6)
            cb.ax.tick_params(labelsize=5)
    fig.suptitle(title, fontsize=7)
    fig.savefig(path, dpi=150)
    plt.close(fig)


# ----------------------------------------------------------------------------------------------------------------- main
def write_csv(path, rows):
    cols = list(rows[0]) if rows else ["t_ns"]
    with open(path, "w", newline="") as fh:
        wr = csv.writer(fh)
        wr.writerow(cols)
        for r in rows:
            wr.writerow([f"{r[c]:.6g}" if isinstance(r[c], float) else r[c] for c in cols])


def _parse_list(s, typ=str):
    return [typ(v) for v in str(s).replace(" ", "").split(",") if v != ""]


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--run", type=Path, required=True, help="PLUTO output directory (grid.out, dbl.out, data.*.dbl)")
    ap.add_argument("--tables", type=Path, required=True, help="psTi table directory (eos.bin, pop.bin, species.bin)")
    ap.add_argument("--times-ns", required=True, help="frame times (gate opening), comma separated, ns on the PLUTO clock")
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--filters", default="a,b,c", help="keys of registry filter_scenarios_nm")
    ap.add_argument("--defocus", default="baseline", help="keys of registry defocus_um_scenarios (comma list)")
    ap.add_argument("--um-per-px", type=float, default=None,
                    help="pixel scale; default registry um_per_px_S4 (ns imaging system; ps-Ti metadata pending)")
    ap.add_argument("--frame-px", default=None, help="H,W; default: covers the PLUTO domain (W odd)")
    ap.add_argument("--r-max-um", type=float, default=None, help="optional radial cut of the transfer domain")
    ap.add_argument("--T-source", choices=["auto", "stored", "eos"], default="auto",
                    help="auto: stored uservar T if present, else EOS inverse of (rho, p, Y)")
    ap.add_argument("--workers", type=int, default=1)
    ap.add_argument("--units-dir", type=Path, default=PLUTO_LIP, help="directory with definitions.h and lip_glue.h")
    a = ap.parse_args(argv)

    t_start = time.monotonic()
    units = code_units(a.units_dir)
    fsc = P.get("filter_scenarios_nm")
    filters = {k: tuple(fsc[k]) for k in _parse_list(a.filters)}
    dsc = P.get("defocus_um_scenarios")
    defoci = {k: float(dsc[k]) for k in _parse_list(a.defocus)}
    um = float(a.um_per_px) if a.um_per_px is not None else float(P.get("um_per_px_S4"))
    gate = float(P.get("gate_width"))
    times = sorted(set(_parse_list(a.times_ns, float)))
    grid = pluto.read_grid(a.run / "grid.out")
    r_edges = grid.x1_edges * units["len"]
    z_edges = grid.x2_edges * units["len"]
    px = um * 1e-6  # math (um -> m)
    if a.frame_px:
        h, w = _parse_list(a.frame_px, int)
    else:
        rmax = r_edges[-1] if a.r_max_um is None else min(r_edges[-1], a.r_max_um * 1e-6)  # math
        h = max(int(np.ceil(z_edges[-1] / px)), 1)
        w = 2 * max(int(np.ceil(rmax / px)), 1) + 1
    idx = {}
    for n, t, _, _ in pluto.read_index(a.run / "dbl.out"):
        idx[n] = t * units["time"]                                   # later lines (restarts) replace earlier ones
    nfiles = sorted(idx, key=lambda n: idx[n])
    nfiles = [n for n in nfiles if (a.run / f"data.{n:04d}.dbl").exists()]
    snap_t = np.array([idx[n] for n in nfiles])
    need = sorted(set().union(*[_gate_need(snap_t, t * 1e-9, gate) for t in times])) if len(snap_t) else []  # math
    a.out.mkdir(parents=True, exist_ok=True)
    r_max_m = None if a.r_max_um is None else a.r_max_um * 1e-6  # math
    jobs = [(nfiles[k], filters, um, (h, w), r_max_m) for k in need]
    imgs, used, tsnap = {}, {}, {}
    n_jobs = len(jobs)
    if a.workers > 1 and n_jobs > 1:
        # Threads share the immutable table/grid state and avoid Windows spawn/ProcessPool
        # failures observed on the 64-rank workstation. SciPy/NumPy kernels release the GIL.
        from concurrent.futures import ThreadPoolExecutor, as_completed
        for ev in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
            os.environ.setdefault(ev, "1")
        _init_worker(str(a.tables), str(a.run), units, a.T_source)
        with ThreadPoolExecutor(max_workers=a.workers) as ex:
            futs = [ex.submit(_snapshot_images, j) for j in jobs]
            for done, fut in enumerate(as_completed(futs), 1):
                n, out, u, dt = fut.result()
                imgs[n], used[n], tsnap[n] = out, u, dt
                print(f"[run_ti] {done}/{n_jobs} snap={n} {dt:.1f}s", file=sys.stderr, flush=True)
    else:
        _init_worker(str(a.tables), str(a.run), units, a.T_source)
        for done, j in enumerate(jobs, 1):
            n, out, u, dt = _snapshot_images(j)
            imgs[n], used[n], tsnap[n] = out, u, dt
            print(f"[run_ti] {done}/{n_jobs} snap={n} {dt:.1f}s", file=sys.stderr, flush=True)

    summary = {"settings": {"run": str(a.run), "tables": str(a.tables), "filters": filters, "defocus_um": defoci,
                            "um_per_px": um, "frame_px": [h, w], "gate_width_s": gate, "T_source": a.T_source,
                            "T_used": sorted(set(used.values())), "units_SI": units, "r_max_um": a.r_max_um,
                            "stark": False, "n_lines": {f: len(fw.band_lines(c - hw_, c + hw_)) for f, (c, hw_) in filters.items()},
                            "numerics": {k: getattr(fw, k) for k in ("BAND_NODES", "RT_MIN", "TAU_THIN", "TAU_WING",
                                                                       "NSIG_MIN", "SINH_A", "SINH_DU", "REL_CUT", "ROW_SKIP")}},
               "snapshots": {str(n): {"t_ns": float(idx[n] * 1e9), "seconds": round(tsnap[n], 2)} for n in imgs}}  # math
    try:
        summary["settings"]["code_rev"] = subprocess.run(["git", "-C", str(REPO), "rev-parse", "--short", "HEAD"],
                                                         capture_output=True, text=True, timeout=10).stdout.strip() or "unknown"
    except Exception:  # noqa: BLE001
        summary["settings"]["code_rev"] = "unknown"
    man = a.tables / "manifest.json"
    if man.exists():
        summary["settings"]["tables_files_sha256"] = json.loads(man.read_text()).get("files")
    tarr = np.array(times, float)
    blurred_all = {}
    metrics_all = {}
    for fname in filters:
        save = {"t_ns": tarr, "um_per_px": um}
        gmode = []
        for mode in ("thin", "sa"):
            first = next(iter(imgs.values()))[fname][mode]
            for comp in [c_ for c_ in ("total", "lines", "continuum", "np") if c_ in first]:   # np: A9 thin NP part
                key = mode if comp == "total" else f"{mode}_{comp}"
                frs = []
                for t in times:
                    stacks = {k: imgs[nfiles[k]][fname][mode][comp] for k in need}
                    ks = sorted(stacks)
                    f, gm = gate_frames(snap_t[ks], [stacks[k] for k in ks], t * 1e-9, gate)  # math (ns -> s)
                    frs.append(f if f is not None else np.full((h, w), np.nan))
                    if mode == "thin" and comp == "total":
                        gmode.append(gm)
                save[key] = np.array(frs)
            for dname, dfoc in defoci.items():
                bl = np.array([camera.blur(f, um, dfoc) if np.isfinite(f).all() else f for f in save[mode]])
                save[f"{mode}_blur_{dname}"] = bl
                blurred_all[(fname, mode, dname)] = bl
        save["gate_mode"] = np.array(gmode)
        np.savez_compressed(a.out / f"frames_{fname}.npz", **save)
        for mode in ("thin", "sa"):
            for dname in defoci:
                bl = blurred_all[(fname, mode, dname)]
                ok = np.array([np.isfinite(f).all() for f in bl])
                smax = float(np.nanmax(bl[ok])) if ok.any() else 0.0
                G = 255.0 / smax if smax > 0 else 0.0                # 8-bit relative: series maximum -> 255
                rows = []
                for t, f, good in zip(times, bl, ok):
                    if not good:
                        continue
                    m = asdict(mt.frame_metrics(camera.to_8bit(f, G), t, um))
                    m.update(mt.radiance_moments(f, um))
                    m["L_radiance"] = float(f.sum())
                    m["gain_8bit_rel"] = G
                    rows.append(m)
                write_csv(a.out / f"metrics_{fname}_{mode}_{dname}.csv", rows)
                metrics_all[(fname, mode, dname)] = {float(r["t_ns"]): r for r in rows}
                summary.setdefault("series", {})[f"{fname}_{mode}_{dname}"] = {
                    "series_max_W_m2_sr": smax, "frames_ok": int(ok.sum()),
                    "gate_modes": dict(zip(*np.unique(gmode, return_counts=True))) if gmode else {}}
    for mode in ("sa", "thin"):
        for dname in defoci:
            fb = {f: blurred_all[(f, mode, dname)] for f in filters}
            mb = {f: metrics_all[(f, mode, dname)] for f in filters}
            for kind in ("log", "lin", "8bit"):
                quicklook(a.out / f"quicklook_{mode}_{dname}_{kind}.png", fb, tarr, um, mb, kind,
                          f"{a.run.name}  {'self-absorbed' if mode == 'sa' else 'thin'}  defocus {dname}  {kind}"
                          + ("  (per-filter series max = 255)" if kind == "8bit" else "  (shared scale per filter)"))
    summary["seconds_total"] = round(time.monotonic() - t_start, 1)
    (a.out / "image_summary.json").write_text(json.dumps(summary, indent=1, default=lambda o: o.item() if hasattr(o, "item") else str(o)))
    print(json.dumps({"out": str(a.out), "snapshots": n_jobs, "seconds": summary["seconds_total"],
                      "n_lines": summary["settings"]["n_lines"]}))


if __name__ == "__main__":
    main()
