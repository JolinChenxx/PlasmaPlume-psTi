"""Run the staged ps-Ti plume chain S1 -> S2 -> S3 (PREREG_psTi A8 §2, A8.1 §5-6) for one member directory.

    python scripts/p2/chain.py <member_dir> --pluto <exe> [--launcher "mpiexec -n 8"] [--tables <dir>]
                               [--coarse]   (resolution member: S2 1 um, S3 4/8 um)
                               [--from-stage S2]

<member_dir>/S1 must already exist (scripts/p2/setup_ti.py). Each stage runs in <member_dir>/<stage>; a stage whose run.out
ends with "Done" is not rerun. Between stages scripts/farfield_setup.py remaps the last snapshot that passes its
undisturbed-boundary test (stepping back one snapshot at a time) and the metal mass, z-momentum and total energy before and
after are written to <member_dir>/chain_log.json.
"""
from __future__ import annotations

import argparse
import json
import shlex
import subprocess
import sys
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "src"))
from lipsim.io import pluto  # noqa: E402

STAGES = {  # A8.1 §6 (frozen)
    "S2": {"cell": 0.5, "extent": 300.0, "seg": "", "tstop": 50.0, "dbl": 2.5},
    "S3": {"cell": 2.0, "extent": 1200.0, "seg": "600", "tstop": 1000.0, "dbl": 2.5},
}
COARSE = {"S2": {"cell": 1.0}, "S3": {"cell": 4.0}}


def done(d: Path) -> bool:
    f = d / "run.out"
    return f.exists() and "Done" in f.read_text(errors="ignore")[-2000:]


def run(d: Path, exe: str, launcher: str):
    cmd = shlex.split(launcher) + [exe, "-no-x3par"] if launcher else [exe, "-no-x3par"]
    with open(d / "run.out", "w") as f:
        r = subprocess.run(cmd, cwd=d, stdout=f, stderr=subprocess.STDOUT)
    if r.returncode != 0 or not done(d):
        raise SystemExit(f"stage {d} failed (exit {r.returncode})")


def budget(d: Path, n: int | None = None) -> dict:
    g = pluto.read_grid(d / "grid.out")
    idx = pluto.read_index(d / "dbl.out")
    n = idx[-1][0] if n is None else n
    s = pluto.read_snapshot(d, n, g)
    er, ez = np.asarray(g.x1_edges), np.asarray(g.x2_edges)
    V = np.outer(np.diff(ez), np.pi * (er[1:] ** 2 - er[:-1] ** 2))  # um^3, [nz, nr]
    v = s.vars
    return {"t_ns": s.t, "snap": n, "M_met": float((v["rho"] * v["tr1"] * V).sum() * 1e-18),
            "Pz": float((v["rho"] * v["vx2"] * V).sum() * 1e-18 * 1e3), "M": float((v["rho"] * V).sum() * 1e-18)}


def remap(src: Path, dst: Path, st: dict, tables: Path | None) -> dict:
    g_idx = pluto.read_index(src / "dbl.out")
    last = None
    for n in [i[0] for i in g_idx][::-1]:
        cmd = [sys.executable, str(REPO / "scripts/farfield_setup.py"), str(src), "--tables", str(tables or src / "lip_tables"),
               "--out", str(dst), "--snap", str(n), "--cell-um", str(st["cell"]), "--extent-um", str(st["extent"]),
               "--seg-edges-um", st["seg"], "--tstop-ns", str(st["tstop"]), "--dbl-dt-ns", str(st["dbl"])]
        r = subprocess.run(cmd, capture_output=True, text=True)
        last = r
        if r.returncode == 0:
            return {"snap": n, "stdout": r.stdout}
        if "disturbed" not in (r.stderr + r.stdout):
            break
    raise SystemExit(f"remap {src} -> {dst} failed:\n{last.stdout}\n{last.stderr}")


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("member", type=Path)
    ap.add_argument("--pluto", required=True)
    ap.add_argument("--launcher", default="")
    ap.add_argument("--tables", type=Path, default=None)
    ap.add_argument("--coarse", action="store_true")
    ap.add_argument("--from-stage", default="S1")
    a = ap.parse_args(argv)
    m = a.member
    logf = m / ("chain_log_coarse.json" if a.coarse else "chain_log.json")
    log = json.loads(logf.read_text()) if logf.exists() else {}
    order = ["S1", "S2", "S3"]
    prev = m / "S1"
    for stg in order[order.index(a.from_stage):]:
        d = m / (stg + ("c" if a.coarse and stg != "S1" else ""))
        if stg != "S1" and not (d / "pluto.ini").exists():
            st = dict(STAGES[stg])
            if a.coarse:
                st.update(COARSE[stg])
            info = remap(prev, d, st, a.tables)
            log[f"{d.name}_remap"] = {"from": str(prev), "snap": info["snap"], "farfield": info["stdout"][-600:],
                                      "src_budget": budget(prev, info["snap"])}
            logf.write_text(json.dumps(log, indent=1))
        if not done(d):
            run(d, a.pluto, a.launcher)
        log[f"{d.name}_first"] = budget(d, pluto.read_index(d / "dbl.out")[0][0])
        log[f"{d.name}_last"] = budget(d)
        logf.write_text(json.dumps(log, indent=1))
        prev = d
    print(json.dumps(log, indent=1)[-3000:])


if __name__ == "__main__":
    main()
