"""Stage-S1 run directory for the ps-Ti single-pulse plume (PREREG_psTi A8 §1–2).

    python scripts/p2/setup_ti.py --P 30 --w0 31 --fu 1 --out runs/p2/P30_w31_fu1/S1 \
        [--tables runs/tables/psTi_tables_v1t2] [--member L] [--nec thin|trap]
        [--r-um 80 --dr-um 0.4 --z-um 60 --dz-um 0.05] [--tstop-ns 5] [--dbl-ns 0.25]

Writes, in --out:
  remap_in/{grid0.out, rho,vx1,vx2,prs,tr1,tr2.dbl, remap.txt}  initial state at t_h = 0.5 ns, read by init.c InitDomain
  lip_tables/{eos.bin, opt.bin, target_source.bin}              LTE tables (+transport) and an all-zero source table
  pluto.ini                                                       uniform grid equal to grid0.out, SRC_ON = 0, E_PULSE = 0
  handoff_meta.json                                               budgets (vapour mass, momentum, KE; NP mass) and hashes
  np_list.npz                                                     condensed part for a later NP phase (not in the gas)
Code units (pluto/lip/definitions.h): length 1 um, velocity 1 km/s, time 1 ns, density 1 kg/m^3, pressure 1 MPa.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import shutil
import sys
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "src"))
sys.path.insert(0, str(REPO / "scripts"))

from lipsim import params as P  # noqa: E402
from lipsim.source import handoff as ho  # noqa: E402
from lipsim.tables.build import read_bin, write_bin  # noqa: E402
from farfield_setup import table, write_grid  # noqa: E402

T_H = 0.5e-9  # s, PREREG_psTi A5 §4 / A8 §1
PARAM_NAMES = ["E_PULSE", "D_BEAM", "FWHM", "T_PEAK", "NEC_LIMIT", "P_AMB", "T_AMB", "SRC_ON", "T_FLOOR", "DROP_M",
               "DROP_TCAP", "DROP_LV", "DROP_T0", "DROP_T1", "BACKP", "BD_ON", "SIG_EN", "LOTZ_A", "DROP_TB", "VMOM",
               "DROP_VD", "DROP_TPL", "DROP_A0", "DROP_RL", "COND_SIG", "COND_TB", "PULSE_TAB", "CROWN_ON", "CRATER_D",
               "CRATER_R", "CROWN_W", "CROWN_TB"]


def _sha(p: Path) -> str:
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def ambient_rho(p_t, p_amb, T_amb):
    lo, hi = -5.0, 3.0
    for _ in range(200):  # num (bisection on the table, as init.c ambient_density)
        mid = 0.5 * (lo + hi)
        if float(p_t(10 ** mid, T_amb, 0.0).ravel()[0]) > p_amb:
            hi = mid
        else:
            lo = mid
    return 10 ** (0.5 * (lo + hi))


def invert_T(e_t, lT, rho, e, Y):
    Tg = 10.0 ** np.linspace(lT[0], lT[-1], 800)  # num (inversion grid on the table range)
    out = np.empty(rho.size)
    r, y, ee = rho.ravel(), Y.ravel(), e.ravel()
    for k0 in range(0, r.size, 4096):  # num (chunking)
        sl = slice(k0, k0 + 4096)
        ec = e_t(r[sl, None], Tg[None, :], y[sl, None])
        ec = np.maximum.accumulate(ec, axis=1)
        out[sl] = [np.interp(ee[sl][k], ec[k], Tg) for k in range(ec.shape[0])]
    return out.reshape(rho.shape)


def zero_source(path: Path, r_max_m: float):
    t = np.array([0.0, 1.0e-3])  # s, num (any span covering the run; all fields zero)
    r = np.array([0.0, r_max_m])
    z = np.zeros((2, 2))
    write_bin(path, {"t": t, "r": r}, {k: z for k in ("mdot", "Tv", "rhov", "uv", "A", "Ts")})


def make_ini(nr, rmax, nz, zmax, tstop, dbl_dt, params: dict, cfl=0.3, analysis_dt=0.25):
    L = ["[Grid]", "", f"X1-grid    1  0.0  {nr}  u  {rmax:.6g}", f"X2-grid    1  0.0  {nz}  u  {zmax:.6g}",
         "X3-grid    1  0.0  1  u  1.0", "", "[Chombo Refinement]", "", "Levels 4", "Ref_ratio 2 2 2 2 2",
         "Regrid_interval 2 2 2 2", "Refine_thresh 0.3", "Tag_buffer_size 3", "Block_factor 8", "Max_grid_size 64",
         "Fill_ratio 0.75", "", "[Time]", "", f"CFL {cfl}", "CFL_max_var 1.1", f"tstop {tstop:g}", "first_dt 1.e-6", "",
         "[Solver]", "", "Solver hllc", "", "[Boundary]", "", "X1-beg axisymmetric", "X1-end outflow",
         "X2-beg reflective", "X2-end outflow", "X3-beg outflow", "X3-end outflow", "", "[Static Grid Output]", "",
         "uservar 3 T qlas qrad", f"dbl {dbl_dt:g} -1 single_file", "flt -1.0 -1 single_file", "vtk -1.0 -1 single_file",
         "tab -1.0 -1", "ppm -1.0 -1", "png -1.0 -1", "log 1000", f"analysis {analysis_dt:g} -1", "", "[Particles]", "",
         "Nparticles 0 -1", "particles_dbl 1.0 -1", "particles_flt -1.0 -1", "particles_vtk -1.0 -1",
         "particles_tab -1.0 -1", "", "[Parameters]", ""]
    L += [f"{k:<12s} {params.get(k, 0.0):.10g}" for k in PARAM_NAMES]
    return "\n".join(L) + "\n"


def build_state(P_mW, w0_um, f_u, member, tables, er_um, ez_um, all_mass=False):
    src = REPO / "results/source_A" / member
    rings = ho.load_rings(src / f"rings_P{P_mW:g}_w{w0_um:g}.json")
    runs = json.loads((src / "fluence_runs.json").read_text())
    rings_l = rings["rings"] if isinstance(rings, dict) else rings
    prof = ho.ring_profiles(runs, rings_l, f_u)
    if all_mass:   # PREREG_psTi A9 §5 (limit E): vapour AND condensed parts of source A enter the gas at T_f
        prof = [None if p is None else {**p, "x": np.ones_like(p["x"])} for p in prof]
    e_t, lT = table(tables / "eos.bin", "e")
    p_amb_T = P.get("psTi_ambient")["T_K"]
    e_of = (lambda r, T: e_t(r, np.maximum(T, p_amb_T), 1.0)) if all_mass else None   # A9 / astra 1214-psTi-F item 3
    fields, np_list, tot, grid_tot = ho.deposit(rings_l, prof, er_um * 1e-6, ez_um * 1e-6, T_H, e_of=e_of)
    if tot["lost_Mv"] > 1e-6 * tot["Mv"]:  # num
        raise ValueError(f"vapour outside the S1 grid: {tot['lost_Mv'] / tot['Mv']:.2e} of Mv")
    vol = np.pi * (er_um[1:, None] ** 2 - er_um[:-1, None] ** 2) * np.diff(ez_um)[None, :] * 1e-18  # m^3, [nr, nz]
    rho_v = fields["rho_v"]
    Mv = rho_v * vol
    p_t, _ = table(tables / "eos.bin", "p")
    p_amb, T_amb = P.get("psTi_ambient")["p_Pa"], P.get("psTi_ambient")["T_K"]
    ra = ambient_rho(p_t, p_amb, T_amb)
    ea = float(e_t(ra, T_amb, 0.0).ravel()[0])
    pa_tab = float(p_t(ra, T_amb, 0.0).ravel()[0])
    has = Mv > 0
    rho = ra + rho_v
    Y = np.where(has, rho_v / rho, 0.0)
    pz_v = Mv * fields["vz"]                                    # kg m/s (vapour momentum; air at rest)
    ke_v = Mv * (0.5 * fields["vz"] ** 2 + fields["ke_spread"])  # J, directed + intra-cell spread (thermalised below)
    if "eint" in fields:   # extensive parcel energies (A9 limit E)
        ev = np.where(has, fields["eint"] / np.maximum(rho_v, 1e-300), 0.0)
    else:
        ev = np.where(has, e_t(np.maximum(rho_v, 1e-12), np.maximum(fields["T"], T_amb), 1.0), 0.0)  # J/kg at T_f, Y = 1
    m = rho * vol
    vz = pz_v / m
    E_int = Mv * ev + ra * vol * ea + ke_v - 0.5 * m * vz ** 2   # J: total energy minus the bulk kinetic energy
    e_cell = E_int / m
    T = np.full(rho.shape, T_amb)
    T[has] = invert_T(e_t, lT, rho[has], e_cell[has], Y[has])
    prs = np.full(rho.shape, p_amb)
    prs[has] = p_t(rho[has], T[has], Y[has])   # A8.1 (astra 1213-psTi-A): absolute table pressure; ambient cells p_amb (= p_t(ra) to bisection accuracy)
    budget = {"Mv_kg": float(Mv.sum()), "Pz_vapour_kgms": float(pz_v.sum()), "KE_vapour_J": float(ke_v.sum()),
              "E_int_excess_J": float((E_int - ra * vol * ea).sum()), "Mc_NP_kg": float(tot["Mc"]),
              "deposit_tot": {k: float(v) for k, v in tot.items()}, "rho_amb": ra, "T_max_K": float(T.max()),
              "p_max_Pa": float(prs.max()), "pa_tab_minus_pamb_Pa": float(pa_tab - p_amb),
              "E_total_domain_J": float((E_int + 0.5 * m * vz ** 2).sum()), "Y_max": float(Y.max()), "vz_max_kms": float(vz.max() * 1e-3)}
    return {"rho": rho, "vx1": np.zeros_like(rho), "vx2": vz * 1e-3, "prs": prs * 1e-6, "tr1": Y,
            "tr2": np.zeros_like(rho)}, budget, np_list


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--P", type=float, required=True)
    ap.add_argument("--w0", type=float, default=31.0)
    ap.add_argument("--fu", type=float, default=1.0)
    ap.add_argument("--member", default="L")
    ap.add_argument("--nec", default="thin", choices=["thin", "trap"])
    ap.add_argument("--tables", type=Path, default=REPO / "runs/tables/psTi_tables_v1t2")  # A8.1 tables (astra 1213-psTi-C major 3)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--r-um", type=float, default=80.0)
    ap.add_argument("--dr-um", type=float, default=0.4)
    ap.add_argument("--z-um", type=float, default=60.0)
    ap.add_argument("--dz-um", type=float, default=0.05)
    ap.add_argument("--tstop-ns", type=float, default=5.0)
    ap.add_argument("--dbl-ns", type=float, default=0.25)
    ap.add_argument("--all-mass", action="store_true", help="A9 limit E: put all removed mass (vapour + condensed) in the gas; use with v2e tables")
    a = ap.parse_args(argv)
    # A9.3 (astra 1214-psTi-I): validate the table bundle BEFORE writing anything
    has_cond, has_g1 = (a.tables / "cond.bin").exists(), (a.tables / "g1min.txt").exists()
    if a.all_mass and not (has_cond and has_g1):
        raise SystemExit("--all-mass needs a condensing table bundle with cond.bin AND g1min.txt")
    if a.all_mass:   # astra 1214-psTi-J: v2.1 schema and the declared floor
        if abs(float((a.tables / "g1min.txt").read_text().split()[0]) - 0.01) > 1e-12:
            raise SystemExit("g1min.txt must contain 0.01 (PREREG A9.2/A9.3)")
        from lipsim.tables.build import read_bin as _rb
        if "Efv_np" not in _rb(a.tables / "opt.bin")[1]:
            raise SystemExit("opt.bin lacks Efv_np: not a v2.1 (A9.3) table bundle")
    if not a.all_mass and (has_cond or has_g1):
        raise SystemExit("gas-only (N) member with a condensing table bundle: use the v1 tables")
    if a.out.exists() and any(a.out.iterdir()):
        raise SystemExit(f"{a.out} is not empty")
    nr, nz = int(round(a.r_um / a.dr_um)), int(round(a.z_um / a.dz_um))
    er, ez = np.linspace(0, a.r_um, nr + 1), np.linspace(0, a.z_um, nz + 1)
    V, budget, np_list = build_state(a.P, a.w0, a.fu, a.member, a.tables, er, ez, all_mass=a.all_mass)
    o = a.out
    (o / "remap_in").mkdir(parents=True, exist_ok=True)
    (o / "lip_tables").mkdir(exist_ok=True)
    write_grid(o / "remap_in/grid0.out", er, ez)
    for nm in ("rho", "vx1", "vx2", "prs", "tr1", "tr2"):
        np.ascontiguousarray(V[nm].T, dtype="<f8").tofile(o / f"remap_in/{nm}.dbl")   # x1 fastest
    (o / "remap_in/remap.txt").write_text(f"{T_H * 1e9:.9e}\n# psTi source A handoff (A8 §1): P={a.P} mW w0={a.w0} um f_u={a.fu} {a.member}\n")
    for fn in ("eos.bin", "opt.bin"):
        shutil.copy2(a.tables / fn, o / "lip_tables" / fn)
    if (a.tables / "g1min.txt").exists():   # A9.2: Gamma1 floor of condensing tables, read by lip_eos_init
        shutil.copy2(a.tables / "g1min.txt", o / "lip_tables" / "g1min.txt")

    zero_source(o / "lip_tables/target_source.bin", a.r_um * 1e-6)
    amb = P.get("psTi_ambient")
    params = {"E_PULSE": 0.0, "D_BEAM": 2 * a.w0 * 1e-6, "FWHM": P.get("psTi_tau_fwhm"), "T_PEAK": 0.0,
              "NEC_LIMIT": 0.0 if a.nec == "thin" else 1.0, "P_AMB": amb["p_Pa"], "T_AMB": amb["T_K"], "SRC_ON": 0.0,
              "T_FLOOR": amb["T_K"], "SIG_EN": P.get("psTi_sigma_en_metal")["Ti"]}
    (o / "pluto.ini").write_text(make_ini(nr, a.r_um, nz, a.z_um, a.tstop_ns, a.dbl_ns, params))
    np.savez_compressed(o / "np_list.npz", **{f"ring{k}_{q}": np.asarray(v) for k, d in enumerate(np_list) for q, v in d.items()})
    meta = {"P_mW": a.P, "w0_um": a.w0, "f_u": a.fu, "member": a.member, "nec": a.nec, "t_h_ns": T_H * 1e9,
            "all_mass": a.all_mass,
            "grid": {"nr": nr, "r_um": a.r_um, "nz": nz, "z_um": a.z_um}, "budget": budget,
            "tables": {fn: _sha(o / "lip_tables" / fn) for fn in ("eos.bin", "opt.bin")}}
    (o / "handoff_meta.json").write_text(json.dumps(meta, indent=1))
    print(json.dumps(meta["budget"], indent=1))


if __name__ == "__main__":
    main()
