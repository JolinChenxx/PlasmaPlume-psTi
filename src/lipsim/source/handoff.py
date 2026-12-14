"""Handoff of source A to the plume grid (P2 draft; PREREG_psTi A5 §4). Python side only: builds the vapour initial
condition at t_h on a cylindrical (r, z) cell grid and checks conservation. The PLUTO reader is a separate (C) step.

Placement rule (declared draft, to be frozen in the P2 PREREG section before any plume run):
- each removed mass element (ring k, mass column mu) with vapour fraction x and speed u (closure f_u) moves ballistically
  along +z from the surface: z = u t_h (1D free flight; the ambient is displaced, its mass is small: 1 atm air over a few
  um is ~1e-5 of the vapour column);
- its vapour mass x dmu goes to the (r_k, z) cell; momentum and kinetic energy follow; the thermal state is the 1-bar
  release temperature T_f (declared; the LTE table then gives p and e at the local density);
- the condensed part (1 - x) dmu is returned separately for the NP phase (positions, speeds, T_f).
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np


def load_rings(path: Path):
    return json.loads(Path(path).read_text())


def ring_profiles(fluence_runs: list, rings: list, f_u: float, n_mu: int = 200):
    """Per ring: arrays (mu, dmu, x, u, Tf) over the removed mass column, interpolated in ln F from the fluence runs."""
    Fg = np.array([r["F"] for r in fluence_runs])
    lF = np.log(Fg)
    out = []
    for R in rings:
        mA = R["mA"]
        if mA <= 0:
            out.append(None)
            continue
        F = R["F"]
        j = int(np.clip(np.searchsorted(lF, np.log(F)) - 1, 0, len(Fg) - 2))
        w = float(np.clip((np.log(F) - lF[j]) / (lF[j + 1] - lF[j]), 0, 1))
        edges = np.linspace(0, mA, n_mu + 1)
        mu = 0.5 * (edges[1:] + edges[:-1])
        vals = []
        for k in (j, j + 1):
            run = fluence_runs[k]
            m = np.concatenate([[0.0], run["mu"]])
            mid = m[1:] - 0.5 * np.diff(m)
            vals.append([np.interp(mu, mid, np.asarray(run[q])) if run[q] else np.zeros_like(mu) for q in ("x", "dh", "Tf")])
        x, dh, Tf = [(1 - w) * a + w * b for a, b in zip(*vals)]
        u = np.sqrt(2 * f_u * np.maximum(dh, 0))
        out.append({"mu": mu, "dmu": np.diff(edges), "x": x, "u": u, "Tf": Tf})
    return out


def deposit(rings: list, profiles: list, r_edges: np.ndarray, z_edges: np.ndarray, t_h: float, e_of=None):
    """Vapour mass, z-momentum, kinetic energy and mass-weighted T on the (r, z) grid; NP list; and the totals.
    e_of(rho, T) (optional, PREREG_psTi A9 §5 / astra 1214-psTi-F item 3): the internal energy is deposited
    extensively, sum_i m_i e(rho_cell, T_f,i), with rho_cell the deposited density of the parcel's cell (second pass);
    returned as fields["eint"] [J/m^3]."""
    nr, nz = len(r_edges) - 1, len(z_edges) - 1
    vol = np.pi * (r_edges[1:, None] ** 2 - r_edges[:-1, None] ** 2) * np.diff(z_edges)[None, :]
    M = np.zeros((nr, nz))
    Pz = np.zeros((nr, nz))
    KE = np.zeros((nr, nz))
    MT = np.zeros((nr, nz))
    np_list = []
    tot = {"Mv": 0.0, "Pv": 0.0, "KEv": 0.0, "Mc": 0.0, "lost_Mv": 0.0}
    rr = np.array([R["r_um"] for R in rings]) * 1e-6
    dr = rr[1] - rr[0] if len(rr) > 1 else rr[0] * 2
    for R, P in zip(rings, profiles):
        if P is None:
            continue
        area = R["area_m2"]
        rm = R["r_um"] * 1e-6
        a, b = max(rm - 0.5 * dr, 0.0), rm + 0.5 * dr
        # area overlap of the ring [a, b] with each radial grid cell (mass spread uniformly over the ring area)
        lo = np.clip(r_edges[:-1], a, b)
        hi = np.clip(r_edges[1:], a, b)
        wr = (hi**2 - lo**2) / (b * b - a * a)
        z = P["u"] * t_h
        iz = np.searchsorted(z_edges, z, side="right") - 1  # z = 0 (resting parcel) -> first cell (astra 1213-psTi-C minor)
        mv = P["x"] * P["dmu"] * area
        mc = (1 - P["x"]) * P["dmu"] * area
        tot["Mv"] += mv.sum()
        tot["Pv"] += (mv * P["u"]).sum()
        tot["KEv"] += 0.5 * (mv * P["u"] ** 2).sum()
        tot["Mc"] += mc.sum()
        okz = (iz >= 0) & (iz < nz)
        tot["lost_Mv"] += mv[~okz].sum() + mv[okz].sum() * (1 - wr.sum())
        for ir in np.where(wr > 0)[0]:
            np.add.at(M[ir], iz[okz], wr[ir] * mv[okz])
            np.add.at(Pz[ir], iz[okz], wr[ir] * (mv * P["u"])[okz])
            np.add.at(KE[ir], iz[okz], wr[ir] * (0.5 * mv * P["u"] ** 2)[okz])
            np.add.at(MT[ir], iz[okz], wr[ir] * (mv * P["Tf"])[okz])
        np_list.append({"r": rm, "z": z, "u": P["u"], "m": mc, "T": P["Tf"]})
    EI = None
    if e_of is not None:
        rho_cell = M / vol
        EI = np.zeros((nr, nz))
        for R, P in zip(rings, profiles):
            if P is None:
                continue
            rm = R["r_um"] * 1e-6
            a, b = max(rm - 0.5 * dr, 0.0), rm + 0.5 * dr
            lo = np.clip(r_edges[:-1], a, b)
            hi = np.clip(r_edges[1:], a, b)
            wr = (hi**2 - lo**2) / (b * b - a * a)
            iz = np.searchsorted(z_edges, P["u"] * t_h, side="right") - 1
            okz = (iz >= 0) & (iz < nz)
            mv = P["x"] * P["dmu"] * R["area_m2"]
            for ir in np.where(wr > 0)[0]:
                rc = rho_cell[ir, iz[okz]]
                ei = e_of(np.maximum(rc, 1e-12), P["Tf"][okz])
                np.add.at(EI[ir], iz[okz], wr[ir] * mv[okz] * ei)
    with np.errstate(invalid="ignore", divide="ignore"):
        fields = {"rho_v": M / vol, "vz": np.where(M > 0, Pz / M, 0.0), "T": np.where(M > 0, MT / M, 0.0),
                  "ke_spread": np.where(M > 0, KE / M - 0.5 * (Pz / np.where(M > 0, M, 1)) ** 2, 0.0)}
        if EI is not None:
            fields["eint"] = EI / vol
    grid_tot = {"Mv": M.sum(), "Pv": Pz.sum(), "KEv": KE.sum()}
    return fields, np_list, tot, grid_tot
