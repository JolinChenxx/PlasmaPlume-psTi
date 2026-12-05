"""Band-b molecular emission/absorption tables from ExoMol line lists (ps-Ti6Al4V, review_ps_ti §2.1: TiO, AlO).

    python scripts/build_band_molecules.py --src <dir with ExoMol files> --mol TiO --out data/molecules
    python scripts/build_band_molecules.py --src <dir> --mol AlO --out data/molecules

Sources (downloaded 2026-12-05 with the user's approval; raw files are kept outside the repo, SHA-256 recorded):
  TiO: ExoMol 48Ti-16O "Toto" (McKemmish et al., MNRAS 488, 2836, 2019), version 20240509
  AlO: ExoMol 27Al-16O "ATP" (Patrascu, Yurchenko & Tennyson, MNRAS 449, 3613, 2015)
Main isotopologue only (48Ti 73.7%, 27Al 100%); the other Ti isotopologues shift band heads slightly and are not included
(declared). Wavelengths are converted to air (Ciddor/Edlen, standard air) to match the NIST air wavelengths used for the
atomic lines and the filter specification.

Output per molecule (npz): T grid [K], air-wavelength bin edges [nm] (0.02 nm bins, 476-540 nm), Q(T),
  emis[T, bin]  thin spontaneous emission per molecule, W sr^-1 nm^-1  (sum h c nu A g_u exp(-c2 E_u/T) / (4 pi Q) / dlam)
  sigma[T, bin] bin-averaged absorption cross-section per molecule incl. stimulated emission, m^2
Bin averaging smooths individual lines; valid for optically thin or weakly absorbing columns (TiO/AlO in the plume shell);
the imaging check must report the band optical depth.
"""
from __future__ import annotations

import argparse
import bz2
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd

H = 6.62607015e-34
C = 2.99792458e8
K_B = 1.380649e-23
C2 = 1.438776877  # cm K
SETS = {"TiO": "48Ti-16O__Toto", "AlO": "27Al-16O__ATP"}
NU_LO, NU_HI = 18500.0, 21050.0          # cm^-1 (vacuum), covers 476-540 nm in air
LAM_EDGES = np.round(np.arange(476.0, 540.0 + 1e-9, 0.02), 4)  # nm, air
T_GRID = np.arange(1000.0, 8000.0 + 1, 250.0)


def n_air(lam_vac_nm):
    """Refractive index of standard dry air (Ciddor 1996 / Edlen form), lambda in vacuum nm."""
    s2 = (1e3 / lam_vac_nm) ** 2  # um^-2
    return 1 + 0.05792105 / (238.0185 - s2) + 0.00167917 / (57.362 - s2)


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--src", type=Path, required=True)
    ap.add_argument("--mol", choices=list(SETS), required=True)
    ap.add_argument("--out", type=Path, default=Path("data/molecules"))
    ap.add_argument("--chunk", type=int, default=4_000_000)
    a = ap.parse_args(argv)
    stem = SETS[a.mol]
    f_states, f_trans, f_pf = (a.src / f"{stem}.states.bz2", a.src / f"{stem}.trans.bz2", a.src / f"{stem}.pf")
    st = pd.read_csv(f_states, sep=r"\s+", header=None, usecols=[0, 1, 2], names=["i", "E", "g"],
                     compression="bz2", dtype={"i": np.int64, "E": np.float64, "g": np.float64})
    n = int(st.i.max()) + 1
    E = np.full(n, np.nan)
    g = np.zeros(n)
    E[st.i.values] = st.E.values
    g[st.i.values] = st.g.values
    pf = np.loadtxt(f_pf)
    Q = np.interp(T_GRID, pf[:, 0], pf[:, 1])
    keep = {"nu": [], "A": [], "gu": [], "Eu": [], "El": [], "gl": []}
    ntot = 0
    with bz2.open(f_trans, "rt") as fh:
        for ch in pd.read_csv(fh, sep=r"\s+", header=None, usecols=[0, 1, 2], names=["u", "l", "A"],
                              dtype={"u": np.int64, "l": np.int64, "A": np.float64}, chunksize=a.chunk):
            ntot += len(ch)
            u, lo, A = ch.u.values, ch.l.values, ch.A.values
            nu = E[u] - E[lo]
            m = (nu >= NU_LO) & (nu <= NU_HI)
            keep["nu"].append(nu[m]); keep["A"].append(A[m]); keep["gu"].append(g[u[m]]); keep["Eu"].append(E[u[m]])
            keep["El"].append(E[lo[m]]); keep["gl"].append(g[lo[m]])
            print(f"{a.mol}: {ntot:,} transitions read, {sum(len(x) for x in keep['nu']):,} in band", flush=True)
    k = {key: np.concatenate(v) for key, v in keep.items()}
    lam_vac = 1e7 / k["nu"]
    lam_air = lam_vac / n_air(lam_vac)
    ib = np.searchsorted(LAM_EDGES, lam_air) - 1
    ok = (ib >= 0) & (ib < len(LAM_EDGES) - 1)
    ib = ib[ok]
    k = {key: v[ok] for key, v in k.items()}
    nb = len(LAM_EDGES) - 1
    dlam = np.diff(LAM_EDGES)
    nu_bin_w = 1e7 / LAM_EDGES[:-1] - 1e7 / LAM_EDGES[1:]          # cm^-1 width of each bin (approx, air ~ vac)
    emis = np.zeros((len(T_GRID), nb))
    sigma = np.zeros((len(T_GRID), nb))
    hcnu = H * C * k["nu"] * 100.0                                    # J
    for it, T in enumerate(T_GRID):
        w_e = hcnu * k["A"] * k["gu"] * np.exp(-C2 * k["Eu"] / T) / (4 * np.pi * Q[it])   # W sr^-1 per molecule
        emis[it] = np.bincount(ib, w_e, nb) / dlam
        # integrated line strength per molecule [cm^2 cm^-1]: S = g_u A exp(-c2 El/T)(1-exp(-c2 nu/T)) / (8 pi c nu^2 Q)
        S = k["gu"] * k["A"] * np.exp(-C2 * k["El"] / T) * (-np.expm1(-C2 * k["nu"] / T)) / (8 * np.pi * (C * 100) * k["nu"] ** 2 * Q[it])
        sigma[it] = np.bincount(ib, S, nb) / nu_bin_w * 1e-4          # cm^2 -> m^2
    a.out.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(a.out / f"{a.mol}_band_b.npz", T=T_GRID, lam_edges_air_nm=LAM_EDGES, Q=Q, emis=emis, sigma=sigma)
    meta = {"molecule": a.mol, "dataset": stem, "n_transitions_total": int(ntot), "n_in_band": int(len(ib)),
            "nu_window_cm": [NU_LO, NU_HI], "sha256": {p.name: sha(p) for p in (f_states, f_trans, f_pf)},
            "units": {"emis": "W sr^-1 nm^-1 per molecule (thin)", "sigma": "m^2 per molecule, bin-averaged, incl. stimulated emission"}}
    (a.out / f"{a.mol}_band_b.json").write_text(json.dumps(meta, indent=1))
    band = (LAM_EDGES[:-1] >= 498) & (LAM_EDGES[1:] <= 522)
    for T in (2000, 3000, 4000, 5000, 6000):
        it = int(np.argmin(abs(T_GRID - T)))
        e = emis[it] * dlam
        pk = LAM_EDGES[:-1][band][np.argmax(emis[it][band])]
        print(f"{a.mol} T={T_GRID[it]:.0f} K: band-b emission {e[band].sum():.3e} W/sr/molecule, peak bin {pk:.2f} nm, "
              f"max sigma in band {sigma[it][band].max():.2e} m^2")


if __name__ == "__main__":
    main()
