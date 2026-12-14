"""Transport fields for the Ti6Al4V–air LTE tables (PREREG_psTi A8 §2): kappa, D_cuair, dh_dY added to opt.bin.

Same models as the Cu–air v1 tables (lipsim.transport.kappa / diffusion, registry kappa_e_model, kappa_h_model,
diff_cuair_model), evaluated directly from the tabulated equilibrium composition (species.bin) and n_e (eos.bin), so no
new equilibrium solve is needed:
- kappa = kappa_e + kappa_h [W/m/K]:
  - kappa_e = 3.16 n_e k² T / (m_e (ν_ei + ν_en)); ν_ei NRL with Σ z² n_z; ν_en = v_th Σ n_neutral σ_en
    (metal atoms and monoxides: psTi_sigma_en_metal; air neutrals: sigma_en_air);
  - kappa_h = mole-fraction mean of the hard-sphere (75/64) k/d² sqrt(kT/(π m)) over heavy species with a diameter
    (psTi_hs_diameter, hs_diameter for air).
- D_cuair [m²/s]: binary hard-sphere Chapman–Enskog D between the metal pseudo-species (Ti, Al, V atoms and ions and the
  metal oxides) and the air pseudo-species. The field keeps the legacy name D_cuair that the PLUTO glue reads
  (pluto/lip/lip_glue.c); here it means metal–air.
- dh_dY [J/kg] = ∂h/∂Y at fixed p and T, h = e + p/ρ, from the eos.bin table: for each (T, Y) the neighbouring Y nodes are
  brought to the same p by interpolation in log ρ, then a central (one-sided at the ends) difference in Y.

    python -m lipsim.tables.transport_ti --src runs/tables/psTi_tables_v1 --out runs/tables/psTi_tables_v1t
"""
from __future__ import annotations

import argparse
import hashlib
import json
import shutil
from pathlib import Path

import numpy as np

from lipsim import params as P
from lipsim.tables.build import read_bin, write_bin

K_B = P.get("k_B")
M_E = P.get("m_e")
AMU = P.get("amu")
E_CH = P.get("e")
METAL_ATOMS = ("Ti", "Al", "V")
OXIDES = {"TiO": ("Ti", "O"), "TiO2": ("Ti", "O", "O"), "ALO": ("Al", "O"), "VO": ("V", "O")}
AIR_MOL = {"N2": ("N", "N"), "O2": ("O", "O"), "NO": ("N", "O")}
Z_RES = 2.0  # declared effective charge of the non-exported ion stages (A8.1; bracket 1..3)


def _masses():
    w = dict(P.get("atomic_weights_air"))
    w.update(P.get("psTi_atomic_weights"))
    m = {k: v * AMU for k, v in w.items()}
    for mol, at in {**OXIDES, **AIR_MOL}.items():
        m[mol] = sum(w[a] for a in at) * AMU
    return m


def _parse(key):
    """'Ti+1' -> ('Ti', 1); 'TiO' -> ('TiO', 0)."""
    if "+" in key:
        sp, z = key[2:].split("+") if key.startswith("n_") else key.split("+")
        return sp, int(z)
    return (key[2:] if key.startswith("n_") else key), 0


def transport_fields(eos_f: dict, sp_f: dict, axes: dict) -> dict:
    T = 10.0 ** axes["log10_T"][None, :, None]
    ne = eos_f["ne"]
    m = _masses()
    d = dict(P.get("hs_diameter"))
    d.update(P.get("psTi_hs_diameter"))
    s_en_met = P.get("psTi_sigma_en_metal")
    s_en_air = P.get("sigma_en_air")
    nz2 = np.zeros_like(ne)
    nu_en_sum = np.zeros_like(ne)
    kh_num = np.zeros_like(ne)
    n_tot = np.zeros_like(ne)
    met = {"n": np.zeros_like(ne), "m": np.zeros_like(ne), "d": np.zeros_like(ne)}
    air = {"n": np.zeros_like(ne), "m": np.zeros_like(ne), "d": np.zeros_like(ne)}
    for key, n in sp_f.items():
        sp, z = _parse(key)
        n = np.maximum(n, 0.0)
        if z > 0:
            nz2 += z * z * n
        if z == 0:
            if sp in s_en_met:
                nu_en_sum += n * s_en_met[sp]
            elif sp in ("N", "O", "Ar", "N2", "O2", "NO"):
                nu_en_sum += n * s_en_air
        if sp not in d:
            continue
        ks = 75.0 / 64.0 * K_B / d[sp] ** 2 * np.sqrt(K_B * T / (np.pi * m[sp]))  # reg:kappa_h_model
        kh_num += n * ks
        n_tot += n
        grp = met if (sp in METAL_ATOMS or sp in OXIDES) else air
        grp["n"] += n
        grp["m"] += n * m[sp]
        grp["d"] += n * d[sp]
    # A8.1 (astra 1213-psTi-A): species.bin exports Ti+0..2, Al/V/N/O +0..1, Ar+0 only, while n_e comes from the full
    # equilibrium (all stages). The charge not carried by exported ions, q_res = n_e - sum z n_z >= 0, is assigned to
    # ions of declared effective charge Z_RES = 2 (bracket 1..3): sum z^2 n_z += Z_RES q_res, heavy count += q_res / Z_RES
    # (as metal ions). The closure fraction is reported in the manifest.
    q_known = np.zeros_like(ne)
    for key, n in sp_f.items():
        sp, z = _parse(key)
        q_known += z * np.maximum(n, 0.0)
    q_res = np.maximum(ne - q_known, 0.0)
    nz2 += Z_RES * q_res
    n_res = q_res / Z_RES
    ks_res = 75.0 / 64.0 * K_B / d["Ti"] ** 2 * np.sqrt(K_B * T / (np.pi * m["Ti"]))  # reg:kappa_h_model (Ti-like ion)
    kh_num += n_res * ks_res
    n_tot += n_res
    met["n"] += n_res
    met["m"] += n_res * m["Ti"]
    met["d"] += n_res * d["Ti"]
    Tev = K_B * T / E_CH
    ne_cc = np.maximum(ne * 1e-6, 1e-30)  # math (m^-3 -> cm^-3)
    lnL = np.maximum(23.0 - np.log(np.sqrt(ne_cc) * Tev ** -1.5), 2.0)  # reg:kappa_e_model
    nu_ei = 2.91e-6 * (nz2 * 1e-6) * lnL * Tev ** -1.5  # reg:kappa_e_model (NRL, cgs density)
    v_th = np.sqrt(8 * K_B * T / (np.pi * M_E))  # math
    nu = nu_ei + v_th * nu_en_sum
    with np.errstate(divide="ignore", invalid="ignore"):
        k_e = np.where((ne > 0) & (nu > 0), 3.16 * ne * K_B ** 2 * T / (M_E * nu), 0.0)  # reg:kappa_e_model
        k_h = np.where(n_tot > 0, kh_num / n_tot, 0.0)
        # metal-air binary D (hard sphere); pure-metal / pure-air limits: trace partner behaves as Ti / N2
        mm = np.where(met["n"] > 0, met["m"] / met["n"], m["Ti"])
        dm = np.where(met["n"] > 0, met["d"] / met["n"], d["Ti"])
        ma = np.where(air["n"] > 0, air["m"] / air["n"], m["N2"])
        da = np.where(air["n"] > 0, air["d"] / air["n"], d["N2"])
        mu = mm * ma / (mm + ma)
        d12 = 0.5 * (dm + da)  # math
        n = met["n"] + air["n"]
        D = np.where(n > 0, 3.0 / (8.0 * n * d12 ** 2) * np.sqrt(K_B * T / (2.0 * np.pi * mu)), 0.0)  # reg:diff_cuair_model
    return {"kappa": k_e + k_h, "kappa_e": k_e, "kappa_h": k_h, "D_cuair": D,
            "q_res_frac": np.where(ne > 0, q_res / np.maximum(ne, 1e-300), 0.0)}


def dh_dY(eos_f: dict, axes: dict):
    """∂h/∂Y |_{p,T} on the table nodes (h = e + p/ρ, energies with the table reference offsets).
    A8.1 (astra 1213-psTi-A): three-point derivative on the non-uniform Y grid; a neighbouring composition is used only if
    the node pressure lies inside its tabulated pressure range at that T (no silent clamping); with one valid neighbour
    the derivative is one-sided; with none it is 0 and counted. Returns (dh_dY, counts)."""
    lr, Yg = axes["log10_rho"], axes["Y_met"]
    rho = 10.0 ** lr
    e, p = eos_f["e"], eos_f["p"]
    h = e + p / rho[:, None, None]
    out = np.zeros_like(e)
    nY = len(Yg)
    cnt = {"central": 0, "one_sided": 0, "none": 0}
    for k in range(nY):
        for it in range(e.shape[1]):
            lp0 = np.log10(np.maximum(p[:, it, k], 1e-300))
            f0 = h[:, it, k]
            nb = {}
            for kk in (k - 1, k + 1):
                if kk < 0 or kk >= nY:
                    continue
                lpk = np.maximum.accumulate(np.log10(np.maximum(p[:, it, kk], 1e-300)))
                ok = (lp0 >= lpk[0]) & (lp0 <= lpk[-1])
                lr_at = np.interp(lp0, lpk, lr)
                nb[kk] = (np.interp(lr_at, lr, h[:, it, kk]), ok)
            d = np.zeros_like(f0)
            done = np.zeros(f0.shape, bool)
            if (k - 1) in nb and (k + 1) in nb:
                hm, hp = Yg[k] - Yg[k - 1], Yg[k + 1] - Yg[k]
                (fm, okm), (fp, okp) = nb[k - 1], nb[k + 1]
                both = okm & okp
                d[both] = ((fp[both] - f0[both]) * hm * hm + (f0[both] - fm[both]) * hp * hp) / (hm * hp * (hm + hp))
                done |= both
                cnt["central"] += int(both.sum())
            for kk, (fk, okk) in nb.items():
                sel = okk & ~done
                d[sel] = (fk[sel] - f0[sel]) / (Yg[kk] - Yg[k])
                done |= sel
                cnt["one_sided"] += int(sel.sum())
            cnt["none"] += int((~done).sum())
            out[:, it, k] = d
    return out, cnt


def _sha(p: Path) -> str:
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--src", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    a = ap.parse_args(argv)
    a.out.mkdir(parents=True, exist_ok=True)
    ax, eos_f = read_bin(a.src / "eos.bin")
    _, sp_f = read_bin(a.src / "species.bin")
    ax_o, opt_f = read_bin(a.src / "opt.bin")
    tf = transport_fields(eos_f, sp_f, ax)
    opt_f = dict(opt_f)
    opt_f["kappa"] = tf["kappa"]
    opt_f["D_cuair"] = tf["D_cuair"]
    opt_f["dh_dY"], dh_counts = dh_dY(eos_f, ax)
    for k, v in opt_f.items():
        if not np.all(np.isfinite(v)):
            raise ValueError(f"non-finite values in {k}")
    write_bin(a.out / "opt.bin", ax_o, opt_f)
    for fn in ("eos.bin", "species.bin", "pop.bin", "cond.bin"):   # cond.bin: A9 v2e tables
        if (a.src / fn).exists():
            shutil.copy2(a.src / fn, a.out / fn)
    man = {"source_tables": str(a.src), "added_fields": ["kappa", "D_cuair", "dh_dY"],
           "registry": ["psTi_sigma_en_metal", "psTi_hs_diameter", "psTi_atomic_weights", "sigma_en_air", "hs_diameter",
                        "kappa_e_model", "kappa_h_model", "diff_cuair_model"],
           "Z_RES": Z_RES, "dh_dY_counts": dh_counts,
           "q_res_frac_max_T_le_30kK": float(tf["q_res_frac"][:, 10.0 ** ax["log10_T"] <= 3e4, :].max()),
           "q_res_frac_max_all": float(tf["q_res_frac"].max()),
           "files": {fn: _sha(a.out / fn) for fn in ("eos.bin", "species.bin", "pop.bin", "opt.bin", "cond.bin") if (a.out / fn).exists()}}
    (a.out / "manifest_transport.json").write_text(json.dumps(man, indent=1))
    print(json.dumps(man["files"], indent=1))


if __name__ == "__main__":
    main()
