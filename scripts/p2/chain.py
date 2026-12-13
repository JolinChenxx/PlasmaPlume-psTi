"""Run the staged ps-Ti plume chain S1 -> S2 -> S3 (PREREG_psTi A8 §2, A8.1 §5-6) for one member directory.

    python scripts/p2/chain.py <member_dir> --pluto <exe> [--launcher "mpiexec -n 8"] [--tables <dir>]
                               [--coarse]   (resolution member: S2 1 um, S3 4/8 um)
                               [--from-stage S2]

<member_dir>/S1 must already exist (scripts/p2/setup_ti.py). Each stage runs in <member_dir>/<stage>; a stage whose run.out
ends with "Done" is not rerun. Between stages scripts/farfield_setup.py remaps the last snapshot (the frozen transition
time); if it fails the undisturbed-boundary test the chain stops (A8.1 §5) and the metal mass, z-momentum and total energy before and
after are written to <member_dir>/chain_log.json.
"""
from __future__ import annotations

import argparse
import json
import os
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
FINE = {"S2": {"cell": 0.25}, "S3": {"cell": 1.0}}   # A8.4: finer resolution member (suffix f)


def done(d: Path) -> bool:
    # On Windows MPI, PLUTO may send its completion banner to a rank log
    # rather than the redirected launcher stdout. Accept either canonical
    # stream, but require the banner at the tail of a log.
    logs = [d / "run.out", *d.glob("pluto.*.log")]
    for f in logs:
        if f.exists() and "Done" in f.read_text(errors="ignore")[-2000:]:
            return True
    return False


def run(d: Path, exe: str, launcher: str):
    launch = shlex.split(launcher) if launcher else []
    cmd = launch + [exe, "-no-x3par"]
    # LipSource requires full z columns on each rank. Match PLUTO's radial
    # decomposition to the MPI rank count, leaving the z decomposition at 1.
    for flag in ("-n", "-np"):
        if flag in launch:
            i = launch.index(flag)
            if i + 1 < len(launch) and launch[i + 1].isdigit():
                cmd += ["-dec", launch[i + 1], "1"]
                break
    with open(d / "run.out", "w") as f:
        r = subprocess.run(cmd, cwd=d, stdout=f, stderr=subprocess.STDOUT)
    if r.returncode != 0 or not done(d):
        raise SystemExit(f"stage {d} failed (exit {r.returncode})")


def budget(d: Path, n: int | None = None) -> dict:
    """Metal mass, z-momentum, total mass and EXCESS total energy (table e(rho, T, Y) + kinetic, minus the ambient energy
    density times the domain volume) of one snapshot as loaded by PLUTO (astra 1213-psTi-A2 item 5)."""
    sys.path.insert(0, str(REPO / "scripts"))
    from farfield_setup import table
    g = pluto.read_grid(d / "grid.out")
    idx = pluto.read_index(d / "dbl.out")
    n = idx[-1][0] if n is None else n
    s = pluto.read_snapshot(d, n, g)
    er, ez = np.asarray(g.x1_edges), np.asarray(g.x2_edges)
    V = np.outer(np.diff(ez), np.pi * (er[1:] ** 2 - er[:-1] ** 2))  # um^3, [nz, nr]
    v = s.vars
    e_t, _ = table(d / "lip_tables" / "eos.bin", "e")
    Y = np.clip(v["tr1"], 0, 1)
    E = v["rho"] * e_t(v["rho"], v["T"], Y) + 0.5 * v["rho"] * (v["vx1"] ** 2 + v["vx2"] ** 2) * 1e6  # J/m^3
    amb = float(v["rho"][-1, -1] * e_t(v["rho"][-1, -1], v["T"][-1, -1], 0.0).ravel()[0])
    return {"t_ns": s.t, "snap": n, "M_met": float((v["rho"] * v["tr1"] * V).sum() * 1e-18),
            "Pz": float((v["rho"] * v["vx2"] * V).sum() * 1e-18 * 1e3), "M": float((v["rho"] * V).sum() * 1e-18),
            "E_excess_J": float(((E - amb) * V).sum() * 1e-18), "E_total_J": float((E * V).sum() * 1e-18)}


def remap(src: Path, dst: Path, st: dict, tables: Path | None) -> dict:
    g_idx = pluto.read_index(src / "dbl.out")
    last = None
    for n in [g_idx[-1][0]]:  # astra 1213-psTi-C major 2: only the frozen transition snapshot (A8.1 §5); no stepping back
        cmd = [sys.executable, str(REPO / "scripts/farfield_setup.py"), str(src), "--tables", str(tables or src / "lip_tables"),
               "--out", str(dst), "--snap", str(n), "--cell-um", str(st["cell"]), "--extent-um", str(st["extent"]),
               "--seg-edges-um", st["seg"], "--tstop-ns", str(st["tstop"]), "--dbl-dt-ns", str(st["dbl"])]
        env = dict(os.environ)
        env["PYTHONPATH"] = str(REPO / "src") + os.pathsep + env.get("PYTHONPATH", "")  # farfield_setup imports lipsim
        r = subprocess.run(cmd, capture_output=True, text=True, env=env)
        last = r
        if r.returncode == 0:
            return {"snap": n, "stdout": r.stdout}
        if "disturbed" not in (r.stderr + r.stdout):
            break
    msg = (f"remap {src} -> {dst} failed: returncode {last.returncode}\ncmd: {' '.join(map(str, last.args))}\n"
           f"--- stdout ---\n{last.stdout}\n--- stderr ---\n{last.stderr}")
    (Path(dst).parent / f"remap_fail_{Path(dst).name}.log").write_text(msg)
    raise SystemExit(msg)


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("member", type=Path)
    ap.add_argument("--pluto", required=True)
    ap.add_argument("--launcher", default="")
    ap.add_argument("--tables", type=Path, default=None)
    ap.add_argument("--coarse", action="store_true")
    ap.add_argument("--fine", action="store_true")
    ap.add_argument("--from-stage", default="S1")
    a = ap.parse_args(argv)
    m = a.member
    if a.coarse and a.fine:
        raise SystemExit("--coarse and --fine are mutually exclusive")  # astra 1214-psTi-E
    sfx = "c" if a.coarse else ("f" if a.fine else "")
    logf = m / ({"c": "chain_log_coarse.json", "f": "chain_log_fine.json"}.get(sfx, "chain_log.json"))
    log = json.loads(logf.read_text()) if logf.exists() else {}
    order = ["S1", "S2", "S3"]
    i0 = order.index(a.from_stage)
    prev = m / (order[i0 - 1] + (sfx if i0 - 1 > 0 else "")) if i0 > 0 else m / "S1"  # A2 item 5
    for stg in order[i0:]:
        d = m / (stg + (sfx if stg != "S1" else ""))
        if stg != "S1" and not (d / "pluto.ini").exists():
            st = dict(STAGES[stg])
            if sfx:
                st.update((COARSE if sfx == "c" else FINE)[stg])
            info = remap(prev, d, st, a.tables)
            log[f"{d.name}_remap"] = {"from": str(prev), "snap": info["snap"], "farfield": info["stdout"][-600:],
                                      "src_budget": budget(prev, info["snap"])}
            logf.write_text(json.dumps(log, indent=1))
        if not done(d):
            run(d, a.pluto, a.launcher)
        log[f"{d.name}_first"] = budget(d, pluto.read_index(d / "dbl.out")[0][0])
        log[f"{d.name}_last"] = budget(d)
        if f"{d.name}_remap" in log:
            src, dst = log[f"{d.name}_remap"]["src_budget"], log[f"{d.name}_first"]
            log[f"{d.name}_transition_check"] = {k: dst[k] / src[k] - 1.0 for k in ("M_met", "Pz", "E_excess_J") if src.get(k)}
        if stg == "S1" and (m / "S1" / "handoff_meta.json").exists():
            hm = json.loads((m / "S1" / "handoff_meta.json").read_text())["budget"]
            log["S1_handoff_vs_loaded_E_total"] = log[f"{d.name}_first"]["E_total_J"] / hm["E_total_domain_J"] - 1.0
        logf.write_text(json.dumps(log, indent=1))
        prev = d
    print(json.dumps(log, indent=1)[-3000:])


if __name__ == "__main__":
    main()
