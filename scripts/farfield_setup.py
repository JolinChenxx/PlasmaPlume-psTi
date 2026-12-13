"""(psTi copy of the ns script, 2026-12-13: Y axis name Y_met accepted; --seg-edges-um for the A8 staged domains.)

Far-field continuation of a run for the long-time shock (PREREG 2026-11-30 'long-time shock', T054; solver build v1y).

    python scripts/farfield_setup.py <src_run_dir> --tables <dir> --out <new_run_dir> [--snap N] [--cell-um 10]
                                     [--extent-um 30000] [--tstop-ns 80000] [--dbl-dt-ns 250]

Takes one snapshot of an existing run (default: the last one) and writes a new run directory:
  remap_in/grid0.out, remap_in/{rho,vx1,vx2,prs,tr1,tr2}.dbl, remap_in/remap.txt (t0)
  pluto.ini  (copy of the source ini; grid, tstop and dbl cadence replaced; SRC_ON, COND_SIG, DROP_M, BD_ON, CROWN_ON = 0)
  lip_tables/ (copied from the source run)
Target grid, the same in r and z: uniform cell c up to 1500 um, 2c up to 4000 um, 4c up to the extent (piecewise uniform).
The remap is conservative: mass, momentum, total energy (table e(rho, T, Y) + kinetic) and tracer mass are cell-overlap
averaged. The source domain is extended by the undisturbed ambient state (it must still contain the whole disturbance).
The temperature is found by inverting e on the table and the pressure is written as p_amb + [p(target) - p(ambient)]
from the table, so that the undisturbed gas is reproduced exactly. Total energy and mass before/after are printed.
"""
from __future__ import annotations

import argparse
import re
import shutil
from pathlib import Path

import numpy as np
from scipy import sparse
from scipy.interpolate import RegularGridInterpolator

from lipsim.io import pluto
from lipsim.tables.build import read_bin

SEG_EDGES_UM = (1500.0, 4000.0)  # num (piecewise-uniform target grid breaks, declared in PREREG T054)
OFF_PARAMS = ("SRC_ON", "COND_SIG", "DROP_M", "BD_ON", "CROWN_ON")  # sources that are clocked from t = 0 or need the target model


def edges(cell, extent):
    e, x = [0.0], 0.0
    for k, top in enumerate(tuple(t for t in SEG_EDGES_UM if t < extent) + (extent,)):
        dx = cell * 2 ** k
        n = int(round((top - x) / dx))
        e += list(x + dx * np.arange(1, n + 1))
        x = e[-1]
    return np.array(e)


def segments_line(name, cell, extent):
    parts, x = [], 0.0
    for k, top in enumerate(tuple(t for t in SEG_EDGES_UM if t < extent) + (extent,)):
        dx = cell * 2 ** k
        n = int(round((top - x) / dx))
        x += n * dx
        parts.append(f"{n}  u  {x:.1f}")
    return f"{name}    {len(parts)}  0.0  " + "  ".join(parts)


def overlap(et, es, radial):
    lo = np.maximum(et[:-1, None], es[None, :-1])
    hi = np.minimum(et[1:, None], es[None, 1:])
    w = np.where(hi > lo, (hi ** 2 - lo ** 2) / 2 if radial else hi - lo, 0.0)
    return w


def remap_field(q, wz, wr):
    """Conservative overlap map without dense BLAS matmul (unstable in the workstation NumPy build)."""
    return (wr @ (wz @ q).T).T


def table(path, name):
    ax, f = read_bin(path)
    axes = (ax["log10_rho"], ax["log10_T"], ax["Y_cu"] if "Y_cu" in ax else ax["Y_met"])  # psTi tables name the axis Y_met
    it = RegularGridInterpolator(axes, np.log10(np.maximum(f[name], 1e-300)), bounds_error=False, fill_value=None)  # num (log floor)
    lo, hi = [a[0] for a in axes], [a[-1] for a in axes]

    def call(rho, T, Y):
        p = np.stack(np.broadcast_arrays(np.log10(np.maximum(rho, 1e-30)), np.log10(np.maximum(T, 1.0)), Y), -1)  # num (guards)
        return 10.0 ** it(np.clip(p.reshape(-1, 3), lo, hi)).reshape(p.shape[:-1])
    return call, ax["log10_T"]


def write_grid(path, er, ez):
    with open(path, "w") as f:
        f.write("# PLUTO 4.4 Grid File (farfield_setup)\n# DIMENSIONS: 2\n# GEOMETRY:   CYLINDRICAL\n")
        for e in (er, ez, np.array([0.0, 1.0])):
            f.write(f"{len(e) - 1} \n")
            for i in range(len(e) - 1):
                f.write(f" {i + 1}   {e[i]:.12e}    {e[i + 1]:.12e}\n")


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("src", type=Path)
    ap.add_argument("--tables", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--snap", type=int, default=None)
    ap.add_argument("--cell-um", type=float, default=10.0)  # num (T054 FF; FFc = 20)
    ap.add_argument("--extent-um", type=float, default=30000.0)  # num
    ap.add_argument("--tstop-ns", type=float, default=80000.0)  # num
    ap.add_argument("--dbl-dt-ns", type=float, default=250.0)  # num
    ap.add_argument("--seg-edges-um", type=str, default=None,
                    help="comma list of piecewise-uniform break points (psTi staging); default 1500,4000 (ns T054)")
    a = ap.parse_args(argv)
    if a.seg_edges_um is not None:
        global SEG_EDGES_UM
        SEG_EDGES_UM = tuple(float(x) for x in a.seg_edges_um.split(",") if x.strip())
    g = pluto.read_grid(a.src / "grid.out")
    idx = pluto.read_index(a.src / "dbl.out")
    n = idx[-1][0] if a.snap is None else a.snap
    s = pluto.read_snapshot(a.src, n, g)
    t0, v = s.t, s.vars
    ers, ezs = np.asarray(g.x1_edges), np.asarray(g.x2_edges)
    er, ez = edges(a.cell_um, a.extent_um), edges(a.cell_um, a.extent_um)
    if er[-1] <= ers[-1] or ez[-1] <= ezs[-1]:
        raise ValueError("target extent must exceed the source domain")
    e_t, lT = table(a.tables / "eos.bin", "e")
    p_t, _ = table(a.tables / "eos.bin", "p")
    rho, T, vr, vz = v["rho"], v["T"], v["vx1"], v["vx2"]  # code: kg/m^3, K, km/s
    Y1, Y2 = np.clip(v["tr1"], 0, 1), v.get("tr2", np.zeros_like(rho))
    # ambient = undisturbed far corner of the source
    ra, Ta, pa = float(rho[-1, -1]), float(T[-1, -1]), float(v["prs"][-1, -1])
    for arr, nm in ((v["prs"][-1, :], "top row"), (v["prs"][:, -1], "outer column")):
        if np.max(np.abs(arr / pa - 1)) > 1e-3:  # num (undisturbed check)
            raise ValueError(f"source {nm} is disturbed: the shock has left the source domain at t = {t0} ns")
    ea = float(e_t(ra, Ta, 0.0).ravel()[0])
    v2 = (vr ** 2 + vz ** 2) * 1e6  # math (km/s -> m/s)^2
    Q = {"m": rho, "pr": rho * vr, "pz": rho * vz, "y1": rho * Y1, "y2": rho * Y2, "E": rho * e_t(rho, T, Y1) + 0.5 * rho * v2}
    amb = {"m": ra, "pr": 0.0, "pz": 0.0, "y1": 0.0, "y2": 0.0, "E": ra * ea}
    Wr = sparse.csr_matrix(overlap(er, ers, True))
    Wz = sparse.csr_matrix(overlap(ez, ezs, False))
    Vt = np.outer(np.diff(ez), (er[1:] ** 2 - er[:-1] ** 2) / 2)
    # Coverage of an all-ones source factors into independent z/r overlap sums.
    # The previous dense @ expression crashes inside this workstation's BLAS DLL.
    Vc = np.outer(np.asarray(Wz.sum(axis=1)).ravel(), np.asarray(Wr.sum(axis=1)).ravel())
    Vs = np.outer(np.diff(ezs), (ers[1:] ** 2 - ers[:-1] ** 2) / 2)
    out = {k: (remap_field(q, Wz, Wr) + amb[k] * (Vt - Vc)) / Vt for k, q in Q.items()}
    rt = out["m"]
    vrt, vzt = out["pr"] / rt, out["pz"] / rt
    y1t, y2t = np.clip(out["y1"] / rt, 0, 1), out["y2"] / rt
    et = (out["E"] - 0.5 * rt * (vrt ** 2 + vzt ** 2) * 1e6) / rt  # math
    prs = np.full_like(rt, pa)
    sel = Vc > 0
    Tg = 10.0 ** np.linspace(lT[0], lT[-1], 600)  # num (inversion grid on the table range)
    rs, ys, es_ = rt[sel], y1t[sel], et[sel]
    ec = e_t(rs[:, None], Tg[None, :], ys[:, None])
    ec = np.maximum.accumulate(ec, axis=1)
    Tt = np.array([np.interp(es_[k], ec[k], Tg) for k in range(rs.size)])
    prs[sel] = pa + (p_t(rs, Tt, ys) - float(p_t(ra, Ta, 0.0).ravel()[0])) * 1e-6  # math (Pa -> code 1e6 Pa)
    # budgets (2*pi omitted on both sides)
    for k, lab in (("m", "mass"), ("E", "energy")):
        before = float((Q[k] * Vs).sum() + amb[k] * (Vt.sum() - Vs.sum()))
        after = float((out[k] * Vt).sum())
        print(f"{lab}: before {before:.6e} after {after:.6e} rel {after / before - 1:+.2e}")
    ex = float(((Q["E"] - amb["E"]) * Vs).sum())
    print(f"excess energy over ambient (source): {ex:.6e}; target: {float(((out['E'] - amb['E']) * Vt).sum()):.6e}")
    print(f"t0 = {t0} ns, target grid {len(er) - 1} x {len(ez) - 1}, max dp/p {np.max(prs / pa - 1):.3e}")
    # write
    o = a.out
    (o / "remap_in").mkdir(parents=True, exist_ok=True)
    write_grid(o / "remap_in/grid0.out", er, ez)
    for nm, arr in (("rho", rt), ("vx1", vrt), ("vx2", vzt), ("prs", prs), ("tr1", y1t), ("tr2", y2t)):
        np.ascontiguousarray(arr, dtype="<f8").tofile(o / f"remap_in/{nm}.dbl")
    (o / "remap_in/remap.txt").write_text(f"{t0:.9e}\n# source {a.src} snapshot {n}\n")
    if (a.src / "lip_tables").exists() and not (o / "lip_tables").exists():
        shutil.copytree(a.src / "lip_tables", o / "lip_tables")
    ini = (a.src / "pluto.ini").read_text().splitlines()
    new = []
    for line in ini:
        w = line.split()
        if w and w[0] == "X1-grid":
            line = segments_line("X1-grid", a.cell_um, a.extent_um)
        elif w and w[0] == "X2-grid":
            line = segments_line("X2-grid", a.cell_um, a.extent_um)
        elif w and w[0] == "tstop":
            line = f"tstop {a.tstop_ns:g}"
        elif w and w[0] == "dbl":
            line = re.sub(r"^dbl\s+\S+", f"dbl {a.dbl_dt_ns:g}", line)
        elif w and w[0] in OFF_PARAMS:
            line = f"{w[0]:<12} 0"
        new.append(line)
    have = {ln.split()[0] for ln in new if ln.split()}
    for k in ("CROWN_ON", "CRATER_D", "CRATER_R", "CROWN_W", "CROWN_TB"):  # v1x parameters absent from pre-v1x source inis (T054 workstation fix)
        if k not in have:
            new.append(f"{k:<12} 0")
    (o / "pluto.ini").write_text("\n".join(new) + "\n")
    print(f"wrote {o}")


if __name__ == "__main__":
    main()
