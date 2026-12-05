"""Batch runner for PLUTO+lip cases (PLAN v3 §11), incl. the Picard chain of the one-way target coupling.

    python -m lipsim.batch configs/batches/<name>.yaml --max-cores 60 [--dry-run]

Batch YAML:
  name: T011
  pluto_exe: <path to pluto(.exe)>            # serial or MPI build
  mpiexec: mpiexec                              # omitted -> serial
  tables: <dir with eos.bin, opt.bin>
  root: <output root>                           # run dirs: <root>/<run id>/
  numerics:
    runs:
      - {id: high_thin_G0, case: configs/cases/v0_high.yaml, grid: G0, nec: thin, tstop_ns: 1000,
         procs: 8, picard: 2, src_on: 1}
Each run: it0 target source (unshielded) -> PLUTO -> merge surftrans -> target.build --shielding -> it1 ...
Every launched PLUTO run (complete or not) is appended to results/run_registry.csv (PLAN §1.5).
"""
from __future__ import annotations

import argparse
import csv
import datetime as dt
import hashlib
import json
import shutil
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import yaml

from lipsim import params as P

REPO = Path(__file__).resolve().parents[2]
NEC = {"thin": 0, "trap": 1, "ub": 2, "ubdep": 3}  # 2/3: v2u blackbody upper-bound bracket (PREREG 2026-12-02 B2)


def _sha(p: Path) -> str:
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def _commit() -> str:
    try:
        return subprocess.run(["git", "-C", str(REPO), "rev-parse", "--short", "HEAD"], capture_output=True,
                              text=True).stdout.strip()
    except Exception:  # noqa: BLE001
        return "unknown"


def grid_lines(level: str) -> list[str]:
    g = yaml.safe_load((REPO / "configs/grids/levels.yaml").read_text())["numerics"][level]
    out = []
    for name, segs in (("X1-grid", g["x1"]), ("X2-grid", g["x2"])):
        parts = [str(len(segs))]
        for k, (a, n, typ, b) in enumerate(segs):
            parts += ([f"{a}"] if k == 0 else []) + [f"{n}", typ, f"{b}"]
        out.append(f"{name}    " + "  ".join(parts))
    out.append("X3-grid    1  0.0  1  u  1.0")
    return out


def droplet_params(case_cfg: dict, vaporised_mass_kg: float) -> list:
    """v1j droplet bound (PREREG 2026-11-24). With target.droplets = "upper", the condensed ejecta mass is the single-shot
    Cu removal (registry cu_removal_efficiency × pulse energy × solid density) minus the vapour mass of this
    iteration's target model. Released into the Cu core from the end of the pulse (t_peak + FWHM/2) to t_ref.
    Off by default (DROP_M = 0)."""
    from lipsim.target.model import Laser, Material
    las = Laser(case_cfg["laser"]["energy"], case_cfg["laser"]["diameter_1e2"], case_cfg["laser"]["fwhm"], case_cfg["laser"].get("waveform"))
    mat = Material()
    mode = (case_cfg.get("target") or {}).get("droplets", "off")
    m_d = 0.0
    if mode == "upper":
        m_rem = P.get("cu_removal_efficiency") * las.E * mat.rho
        m_d = max(m_rem - vaporised_mass_kg, 0.0)
    elif mode != "off":
        raise ValueError(f"target.droplets must be off|upper, got {mode}")
    return [("DROP_M", m_d), ("DROP_TCAP", mat.T_cap), ("DROP_LV", mat.Lv),
            ("DROP_T0", las.t_peak + 0.5 * las.fwhm), ("DROP_T1", P.get("t_ref_norm"))]  # math (end of pulse to t_ref)


def droplet_radius(case_cfg: dict, melt_depth_m: float) -> float:
    """v1r launch radius (PREREG 2026-11-25). target.droplet_size = "melt_rp": Rayleigh-Plateau breakup of a crown rim
    whose diameter is the area-mean maximum melt depth of this iteration's target model (registry droplet_size_model);
    a number: fixed radius in m (pre-registered sensitivity scan). 0 when v1r is off (no target.droplet_size)."""
    t = case_cfg.get("target") or {}
    ds = t.get("droplet_size")
    if ds is None:
        return 0.0
    if t.get("droplet_release") != "energy_limited" or not t.get("spatter_speed") or t.get("spatter_plateau"):
        raise ValueError("v1r needs droplet_release energy_limited, spatter_speed and no spatter_plateau")
    if ds == "melt_rp":
        if not melt_depth_m > 0:
            raise ValueError("v1r melt_rp needs the target model's melt depth (source_meta melt_depth_mean_m)")
        return 0.5 * P.get("rp_drop_over_jet") * melt_depth_m
    return float(ds)


def write_pulse_table(case_cfg: dict, path: Path):
    """Measured-waveform scenario (PREREG 2026-11-26 'waveform'): P(t) in W on the solver's time base (t = 0 at the
    10%-of-peak leading-edge crossing), 0.1 ns spacing, read by lip_glue.c when PULSE_TAB = 1."""
    from lipsim.target.model import Laser
    las = Laser(case_cfg["laser"]["energy"], case_cfg["laser"]["diameter_1e2"], case_cfg["laser"]["fwhm"], case_cfg["laser"]["waveform"])
    t = np.arange(0.0, 400e-9, 0.1e-9)  # num
    path.parent.mkdir(parents=True, exist_ok=True)
    np.savetxt(path, np.column_stack([t, las.power(t)]), fmt="%.10e", header=f"{len(t)}", comments="")


def crater_params(case_cfg: dict, melt_depth_m: float, melt_radius_m: float) -> list:
    """v1x crater + crown walls (PREREG 2026-11-30 'crater collimation'): depth = model melt depth (mean), radius = model
    melt radius, wall thickness = depth (declared); crown height from crown.txt (write_crown_table). Off unless requested."""
    mode = (case_cfg.get("target") or {}).get("crater_collimation", False)
    on = bool(mode)
    if on and not (melt_depth_m > 0 and melt_radius_m > 0):
        raise ValueError("crater_collimation needs melt_depth_mean_m and melt_radius_m in source_meta")
    d_um, r_um = melt_depth_m * 1e6, melt_radius_m * 1e6  # math (m -> um, solver length unit)
    if mode == "wide":  # T053 bracket (PREREG 2026-11-30): crown at the wide-rim radius of imaging v2_rimw (single source)
        import yaml
        r_um = float(yaml.safe_load((REPO / "configs/imaging/v2_rimw.yaml").read_text())["numerics"]["rim_occlusion"]["half_width_um"])
    elif on and mode not in (True, "breakup", "crater_only", "growing", "growing_breakup", "growing_sunk"):
        raise ValueError(f"crater_collimation must be true, 'wide', 'breakup', 'crater_only', 'growing', 'growing_breakup' or 'growing_sunk', got {mode!r}")
    tb = crown_breakup_ns(melt_depth_m, melt_radius_m) if mode in ("breakup", "growing_breakup") else 0.0
    return [("CROWN_ON", 1 if on else 0), ("CRATER_D", d_um if on else 0.0), ("CRATER_R", r_um if on else 0.0),
            ("CROWN_W", (-1.0 if mode == "growing_sunk" else d_um) if on else 0.0), ("CROWN_TB", tb)]  # T063: CROWN_W < 0 = sunk crater (init.c)  # v1x3: growing geometry = lip_tables/crater.txt (write_crater_table)


def crown_breakup_ns(melt_depth_m: float, melt_radius_m: float) -> float:
    """v1x2 (PREREG 2026-12-01): crown sheet of the melt volume V = pi R^2 D spread over the measured spatter-top height
    h(t), thickness delta = V / (2 pi R h); it breaks at the first time its age t - t0 reaches the capillary time
    sqrt(rho_l delta^3 / sigma) (t0 = first nonzero h). Returned on the solver clock (+ t0_offset_shock) in ns."""
    import pandas as pd
    sp = pd.read_csv(REPO / "data/exp/paper/spatter_top_fig4e1.csv", comment="#")
    t, h = sp.t_ns.to_numpy(float), sp.h_um.to_numpy(float) * 1e-6  # math (um -> m)
    V = np.pi * melt_radius_m ** 2 * melt_depth_m
    rho, sig = float(P.get("cu_rho_liquid")), float(P.get("cu_surface_tension_liquid"))
    t0 = float(t[np.argmax(h > 0)])
    tt = np.linspace(t0, t[-1], 20001)  # num (fine time grid for the crossing)
    hh = np.interp(tt, t, h)
    ok = hh > 0
    tc = np.full_like(tt, np.inf)
    tc[ok] = np.sqrt(rho * (V / (2 * np.pi * melt_radius_m * hh[ok])) ** 3 / sig) * 1e9  # math (s -> ns)
    hit = np.where((tt - t0) >= tc)[0]
    if not hit.size:
        raise ValueError("v1x2: crown never breaks within the measured curve")
    return float(tt[hit[0]] + float(P.get("t0_offset_shock")))


def write_crater_table(melt_csv: Path, path: Path):
    """v1x3 (review_1202 N2): crater depth and radius on the solver clock from the target model's melt history
    (lipsim.target.build melt_history.csv; the target model runs on the solver clock). Columns: t [ns], D [um], R [um]."""
    import pandas as pd
    mh = pd.read_csv(melt_csv)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("".join(f"{t:.4f} {d * 1e6:.5f} {r * 1e6:.5f}\n" for t, d, r in zip(mh.t_ns, mh.D_m, mh.R_m)))  # math (m -> um)


def write_crown_table(path: Path, crater_only: bool = False):
    """Measured spatter-top height (paper Fig. 4e1, data/exp/paper/spatter_top_fig4e1.csv, plume-image clock) on the solver
    clock: t_model = t_exp + t0_offset_shock. Two columns, t [ns] and h [um]."""
    import pandas as pd
    sp = pd.read_csv(REPO / "data/exp/paper/spatter_top_fig4e1.csv", comment="#")
    off = float(P.get("t0_offset_shock"))  # registry unit: ns
    path.parent.mkdir(parents=True, exist_ok=True)
    zero = crater_only  # v1x2 crater-only split (PREREG 2026-12-01): crown height 0 at all times
    path.write_text("".join(f"{t + off:.3f} {0.0 if zero else h:.3f}\n" for t, h in zip(sp.t_ns, sp.h_um)))


def make_ini(case_cfg: dict, level: str, nec: str, tstop_ns: float, src_on: int, rmax_par: float | None = None,
             vaporised_mass_kg: float = 0.0, melt_depth_m: float = 0.0, melt_radius_m: float = 0.0) -> str:
    """pluto.ini with every physical number taken from the registry via the resolved case config."""
    num = yaml.safe_load((REPO / "configs/grids/levels.yaml").read_text())["numerics"]
    from lipsim.target.model import Laser
    las = Laser(case_cfg["laser"]["energy"], case_cfg["laser"]["diameter_1e2"], case_cfg["laser"]["fwhm"], case_cfg["laser"].get("waveform"))
    params = [("E_PULSE", las.E), ("D_BEAM", las.D), ("FWHM", las.fwhm), ("T_PEAK", las.t_peak),
              ("NEC_LIMIT", NEC[nec]), ("P_AMB", P.get("p_ambient")), ("T_AMB", P.get("T_ambient")),
              ("SRC_ON", src_on), ("T_FLOOR", P.get("T_ambient"))] + droplet_params(case_cfg, vaporised_mass_kg) + \
             [("BACKP", 1 if (case_cfg.get("target") or {}).get("back_pressure", False) else 0),
              ("BD_ON", 1 if (case_cfg.get("plasma") or {}).get("breakdown_2t", False) else 0),
              ("SIG_EN", P.get("sigma_en_Cu")), ("LOTZ_A", P.get("lotz_a_cu")),
              ("DROP_TB", P.get("cu_T_boil") if (case_cfg.get("target") or {}).get("droplet_release") == "energy_limited" else 0.0),
              ("VMOM", 1 if (case_cfg.get("target") or {}).get("vapour_momentum", False) else 0),
              ("DROP_VD", float((case_cfg.get("target") or {}).get("spatter_speed", 0.0) or 0.0)),
              ("DROP_TPL", float((case_cfg.get("target") or {}).get("spatter_plateau", 0.0) or 0.0)),
              ("DROP_A0", droplet_radius(case_cfg, melt_depth_m)), ("DROP_RL", P.get("cu_rho_liquid")),
              ("COND_SIG", P.get("cu_condensation_coeff") if (case_cfg.get("target") or {}).get("recondensation", False) else 0.0),
              ("COND_TB", P.get("cu_T_boil")),
              ("PULSE_TAB", 1 if las.waveform else 0)] + crater_params(case_cfg, melt_depth_m, melt_radius_m)
    L = ["[Grid]", "", *grid_lines(level), "", "[Chombo Refinement]", "", "Levels 4", "Ref_ratio 2 2 2 2 2",
         "Regrid_interval 2 2 2 2", "Refine_thresh 0.3", "Tag_buffer_size 3", "Block_factor 8", "Max_grid_size 64",
         "Fill_ratio 0.75", "", "[Time]", "", f"CFL {num['cfl']}", "CFL_max_var 1.1", f"tstop {tstop_ns}",
         *([f"rmax_par {rmax_par}"] if rmax_par else []),
         "first_dt 1.e-5", "", "[Solver]", "", "Solver hllc", "", "[Boundary]", "", "X1-beg axisymmetric",
         "X1-end outflow", "X2-beg reflective", "X2-end outflow", "X3-beg outflow", "X3-end outflow", "",
         "[Static Grid Output]", "", "uservar 3 T qlas qrad", f"dbl {num['output_dt_ns']} -1 single_file",
         "flt -1.0 -1 single_file", "vtk -1.0 -1 single_file", "tab -1.0 -1", "ppm -1.0 -1", "png -1.0 -1",
         "log 1000", f"analysis {num['analysis_dt_ns']} -1", "", "[Particles]", "", "Nparticles 0 -1",
         "particles_dbl 1.0 -1", "particles_flt -1.0 -1", "particles_vtk -1.0 -1", "particles_tab -1.0 -1", "",
         "[Parameters]", ""]
    L += [f"{k:<12s} {v:.10g}" for k, v in params]
    return "\n".join(L) + "\n"


def merge_surftrans(run_dir: Path):
    rows = []
    for f in sorted(run_dir.glob("surftrans_*.txt")):
        a = np.loadtxt(f, ndmin=2)
        if a.size:
            rows.append(a)
    if not rows:
        return None
    a = np.concatenate(rows)
    t = np.unique(a[:, 0])
    r = np.unique(a[:, 1])
    trans = np.ones((len(t), len(r)))
    it = np.searchsorted(t, a[:, 0])
    ir = np.searchsorted(r, a[:, 1])
    trans[it, ir] = a[:, 2]
    extra = {}
    if a.shape[1] >= 4:  # v1k builds also write the wall-cell gas pressure [Pa]
        pw = np.zeros((len(t), len(r)))
        pw[it, ir] = a[:, 3]
        extra["pwall"] = pw
    np.savez_compressed(run_dir / "surface_transmission.npz", t=t, r=r, trans=trans, **extra)
    return run_dir / "surface_transmission.npz"


def registry_append(row: dict):
    f = REPO / "results/run_registry.csv"
    new = not f.exists()
    with open(f, "a", newline="") as fp:
        w = csv.DictWriter(fp, fieldnames=list(row))
        if new:
            w.writeheader()
        w.writerow(row)


def run_one(spec: dict, batch: dict, dry: bool = False) -> dict:
    root = Path(batch["root"])
    ov = {k: (float(v) if isinstance(v, str) else v) for k, v in (spec.get("overrides") or {}).items()}
    reg = P.registry()
    for k in ov:
        if k not in reg:
            raise KeyError(f"{spec['id']}: override of unregistered parameter {k}")
    P.set_thread_overrides(ov)   # in-process (make_ini, droplet mass); subprocesses get the env below
    sub_env = {**__import__("os").environ, "PYTHONPATH": str(REPO / "src")}
    if ov:
        sub_env[P.ENV_OVERRIDES] = json.dumps(ov, sort_keys=True)
    case_cfg = P.resolve(yaml.safe_load((REPO / spec["case"]).read_text()))
    log = []
    # Picard continuation (STATE 2026-11-18): start at iteration `start_it` using the finished run `prev_run`
    # (directory of iteration start_it-1) as the shielding input; the iteration count itself is unchanged.
    prev = Path(spec["prev_run"]) if spec.get("prev_run") else None
    it_start = int(spec.get("start_it", 0))
    if (it_start > 0) != (prev is not None):
        raise ValueError(f"{spec['id']}: start_it > 0 requires prev_run and vice versa")
    for it in range(it_start, int(spec.get("picard", 0)) + 1):
        rd = root / spec["id"] / f"it{it}"
        (rd / "lip_tables").mkdir(parents=True, exist_ok=True)
        for f in ("eos.bin", "opt.bin"):
            shutil.copy2(Path(spec.get("tables", batch["tables"])) / f, rd / "lip_tables" / f)
        src_out = rd / "source"
        cmd = [sys.executable, "-m", "lipsim.target.build", "--case", str(REPO / spec["case"]), "--out", str(src_out)]
        if prev is not None:
            cmd += ["--shielding", str(prev)]
        if not dry:
            subprocess.run(cmd, check=True, cwd=REPO, env=sub_env)
            shutil.copy2(src_out / "target_source.bin", rd / "lip_tables/target_source.bin")
        mvap, hmelt, rmelt = 0.0, 0.0, 0.0
        if not dry and (src_out / "source_meta.json").exists():
            sm = json.loads((src_out / "source_meta.json").read_text())
            mvap, hmelt = float(sm.get("vaporised_mass_kg", 0.0)), float(sm.get("melt_depth_mean_m", 0.0))
            rmelt = float(sm.get("melt_radius_m", 0.0))
        (rd / "pluto.ini").write_text(make_ini(case_cfg, spec["grid"], spec["nec"], spec["tstop_ns"], spec.get("src_on", 1),
                                                spec.get("rmax_par"), mvap, hmelt, rmelt))
        if (case_cfg.get("target") or {}).get("crater_collimation", False):
            cmode = (case_cfg.get("target") or {}).get("crater_collimation")
            write_crown_table(rd / "lip_tables" / "crown.txt", crater_only=cmode in ("crater_only", "growing", "growing_sunk"))
            if cmode in ("growing", "growing_breakup", "growing_sunk"):
                write_crater_table(src_out / "melt_history.csv", rd / "lip_tables" / "crater.txt")
        if ov:
            (rd / "overrides.json").write_text(json.dumps(ov, indent=1, sort_keys=True))
        if case_cfg["laser"].get("waveform"):
            write_pulse_table(case_cfg, rd / "lip_tables" / "pulse.txt")
        pk = float((case_cfg.get("plasma") or {}).get("preion_k", 0.0) or 0.0)  # v1y bracket (PREREG 2026-12-03)
        if pk > 1.0:
            (rd / "lip_tables" / "preion.txt").write_text(f"{pk:.6g}\n")
        procs = int(spec.get("procs", 1))
        exe = str(Path(batch["pluto_exe"]).resolve())
        pcmd = ([batch["mpiexec"], "-n", str(procs), exe, "-dec", str(procs), "1"] if procs > 1 and batch.get("mpiexec")
                else [exe])
        t0 = dt.datetime.now()
        rc = None
        if not dry:
            with open(rd / "pluto.log", "w") as fo:
                rc = subprocess.run(pcmd, cwd=rd, stdout=fo, stderr=subprocess.STDOUT).returncode
            merge_surftrans(rd)
        row = {"time": t0.isoformat(timespec="seconds"), "batch": batch.get("name", ""), "run": spec["id"],
               "picard_it": it, "grid": spec["grid"], "nec": spec["nec"], "case": spec["case"], "procs": procs,
               "returncode": rc, "seconds": round((dt.datetime.now() - t0).total_seconds(), 1),
               "commit": _commit(), "registry_sha256": P.registry_hash()[:16],
               "ini_sha256": _sha(rd / "pluto.ini")[:16], "dir": str(rd)}
        if not dry:
            registry_append(row)
        log.append(row)
        if rc not in (0, None):
            break
        prev = rd
    return {"id": spec["id"], "iterations": log}


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("batch", type=Path)
    ap.add_argument("--max-cores", type=int, default=60)
    ap.add_argument("--dry-run", action="store_true")
    a = ap.parse_args(argv)
    batch = yaml.safe_load(a.batch.read_text())
    # Scheduling/run controls belong under numerics for provenance checking.
    # Retain compatibility with existing external batch files.
    runs = batch["numerics"]["runs"] if "numerics" in batch else batch["runs"]
    # pack by cores: a member starts as soon as its MPI ranks fit into the free cores (max_cores in total)
    import threading
    free = [a.max_cores]
    cv = threading.Condition()
    # Explicit T034-only engineering option; every other batch retains its fixed limit.
    read_capacity = None
    if batch.get("name") == "T034" and __import__("os").environ.get("LIPSIM_T034_SHARED_CAP") == "1":
        from lipsim.workstation_capacity import capacity_reader
        assert a.max_cores == 16 and all(int(r['procs']) == 8 for r in runs)
        read_capacity = capacity_reader(REPO)
    used = [0]

    def gated(spec):
        need = min(int(spec.get("procs", 1)), a.max_cores)
        with cv:
            if read_capacity is None:
                cv.wait_for(lambda: free[0] >= need)
                free[0] -= need
            else:
                while used[0] + need > read_capacity():
                    cv.wait(timeout=15)
                used[0] += need
        try:
            return run_one(spec, batch, a.dry_run)
        finally:
            with cv:
                if read_capacity is None:
                    free[0] += need
                else:
                    used[0] -= need
                cv.notify_all()

    with ThreadPoolExecutor(max_workers=len(runs)) as ex:
        res = list(ex.map(gated, runs))
    out = Path(batch["root"]) / "batch_summary.json"
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(res, indent=1, default=str))
    print(json.dumps([{"id": r["id"], "rc": [i["returncode"] for i in r["iterations"]]} for r in res]))


if __name__ == "__main__":
    main()
