"""LTE equilibrium of the Ti6Al4V–air mixture (P1 tables for P2; PREREG_psTi §4).

Species: Ti, Al, V, N, O, Ar atoms and ions (Saha–Boltzmann on NIST levels, Debye–Hückel lowering bounded by the
ion-sphere radius: the same choices as the Cu–air model, lipsim.eos.mixture); neutral molecules N2, O2, NO, TiO, TiO2,
AlO, VO with equilibrium constants from NASA Glenn 9-coefficient data (data/thermo, lipsim.eos.nasa9).

Model-form choices (grade F): single temperature, ideal mixture; molecular ions and other molecules (VO2, Al2O, N2O,
TiN ...) neglected; the molecule-forming density of an element is its neutral ground-configuration atom density from
the Saha ladder (the NASA atomic data include the same electronic states); the metal is a fixed-composition element
group with mass fraction Y (psTi_composition_at).

Energy reference: cold N2 and O2 (via D0/2 per atom) and Ar atoms have zero energy. Metal atoms carry a constant offset
(METAL_REF_eV) slightly above the binding energy of their most stable gaseous oxide relative to O2 (TiO2 8.1 eV per Ti,
AlO 2.75 eV per Al, VO 3.84 eV per V, from the NASA enthalpies of formation), so e > 0 everywhere, as the PLUTO tables
(log10 e interpolation) require. A constant per-element offset has no dynamical effect because Y is advected conservatively.
"""
from __future__ import annotations

from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

from lipsim import params
from lipsim.eos import nasa9, saha
from lipsim.eos.mixture import ROMAN, air_element_fractions
from lipsim.eos.nist_io import read_ground_level, read_ionization, read_levels
from lipsim.eos.saha import EV, K_B
from lipsim.eos.thermo import mean_excitation_eV

AMU = params.get("amu")
NIST = Path(__file__).resolve().parents[3] / "data" / "atomic" / "nist"
METALS = ("Ti", "Al", "V")
AIR = ("N", "O", "Ar")
STAGES = {"Ti": 6, "Al": 4, "V": 5, "N": 4, "O": 4, "Ar": 3}
MASS = {"Ti": 47.867, "Al": 26.9815385, "V": 50.9415, **params.get("atomic_weights_air")}
MOLECULES = ("N2", "O2", "NO", "TiO", "TiO2", "ALO", "VO")
NASA_ATOM = {"Ti": "Ti", "Al": "AL", "V": "V", "N": "N", "O": "O", "Ar": "Ar"}
P0 = 1e5
METAL_REF_eV = {"Ti": 8.5, "Al": 3.0, "V": 4.0}


@lru_cache(maxsize=None)
def species(el: str) -> saha.Species:
    ie = read_ionization(NIST / f"{el}_ionization.csv")
    names = [f"{el} {ROMAN[k]}" for k in range(STAGES[el])]
    lv = [read_levels(NIST / f"{n.replace(' ', '_')}_levels.csv", n) if (NIST / f"{n.replace(' ', '_')}_levels.csv").exists()
          else read_ground_level(NIST / f"{el}_ionization.csv", n) for n in names]
    return saha.Species(el, lv, [ie[n] for n in names])


@lru_cache(maxsize=1)
def molecule_data():
    out = []
    for m in MOLECULES:
        sp = nasa9.species(m)
        nu = {k: v for k, v in sp.formula.items()}
        out.append((m, nu, sp, [nasa9.species(NASA_ATOM[e]) for e in nu]))
    return out


def lnK_n(T: float):
    """ln of n_M / prod n_e^nu (SI number densities) for each molecule, and the molecular energy offset per molecule
    relative to its separated atoms at the same T (J): du = kT [h_M - sum nu h_e] - (1 - sum nu) kT.
    Above the top of a species' NASA range the molecule is omitted (fully dissociated there; the polynomials are not
    extrapolated)."""
    lk, du = {}, {}
    for m, nu, sp, atoms in molecule_data():
        if T > min([sp.ranges[-1][1]] + [a.ranges[-1][1] for a in atoms]):
            continue
        dg = sp.g_RT(T) - sum(nu[e] * a.g_RT(T) for e, a in zip(nu, atoms))
        dh = sp.h_RT(T) - sum(nu[e] * a.h_RT(T) for e, a in zip(nu, atoms))
        s = sum(nu.values())
        lk[m] = float(-dg + (s - 1) * np.log(K_B * T / P0))
        du[m] = float(K_B * T * dh - (1 - s) * K_B * T)
    return lk, du


def metal_fractions():
    return dict(params.get("psTi_composition_at"))


def element_densities(rho: float, Y: float) -> dict:
    fm = metal_fractions()
    fa = air_element_fractions()
    m_met = sum(fm[e] * MASS[e] for e in fm) * AMU
    m_air = sum(fa[e] * MASS[e] for e in fa) * AMU
    out = {e: fm[e] * rho * Y / m_met for e in fm}
    out.update({e: fa[e] * rho * (1 - Y) / m_air for e in fa})
    return out


def _ladder(sp: saha.Species, T: float, ne: float, dchi: float):
    lpref = np.log(2 * saha.saha_prefactor(T) / ne)
    Q = [max(saha.partition_function(sp.levels[z], T, sp.chi_eV[z] - (z + 1) * dchi), 1e-300) for z in range(sp.stages - 1)]
    Q.append(sp.g_top)
    lr = np.zeros(sp.stages)
    for z in range(sp.stages - 1):
        chi = sp.chi_eV[z] - (z + 1) * dchi
        lr[z + 1] = lr[z] + lpref + np.log(Q[z + 1] / Q[z]) - chi * EV / (K_B * T)
    m = lr.max()
    f = np.exp(lr - m)
    return f / f.sum(), np.array(Q)


@dataclass
class StateTi:
    T: float
    rho: float
    Y: float
    ne: float
    n: dict
    p: float
    u: float
    e: float
    dchi_eV: float
    Q: dict = None   # element -> stage partition functions (truncated, ground-referenced), for line emission


def _lse(v):
    m = np.max(v)
    return m + np.log(np.sum(np.exp(v - m)))


def _solve_elements(N: dict, f0: dict, lk: dict):
    """Element balance A_e + sum_M nu_eM n_M = N_e, with A_e = n0_e / f0_e and n_M = K_M prod n0_e^nu.
    Element-potential (dual) method: lam_e = ln n0_e maximises the concave D(lam) = sum N_e lam_e - sum_s n_s(lam),
    whose gradient is the element residual. Newton with backtracking on D converges from any start."""
    els = [e for e in N if N[e] > 0]
    mols = [(m, nu) for m, nu, _, _ in molecule_data() if m in lk and all(e in els for e in nu)]
    idx = {e: i for i, e in enumerate(els)}
    ne_ = len(els)
    # species table: ln n_s = c_s + a_s . lam
    c = [-np.log(max(f0[e], 1e-300)) for e in els]
    a = [np.eye(ne_)[idx[e]] for e in els]
    for m, nu in mols:
        c.append(lk[m])
        row = np.zeros(ne_)
        for e, k in nu.items():
            row[idx[e]] = k
        a.append(row)
    c = np.array(c)
    a = np.array(a)
    Nv = np.array([N[e] for e in els])
    scale = Nv.sum()

    def D(lam):
        ln = c + a @ lam
        if ln.max() > 700.0:          # outside the representable range: reject (keeps D concave and the search honest)
            return -np.inf, None
        n = np.exp(ln)
        return (Nv @ lam - n.sum()) / scale, n

    lam = np.log(Nv) + np.log(np.array([max(f0[e], 1e-300) for e in els]))   # atoms-only start
    d, n = D(lam)
    while not np.isfinite(d):          # start outside the range: lower all potentials until representable
        lam = lam - 5.0
        d, n = D(lam)
    dlast = 1.0
    for it in range(3000):
        g = Nv - a.T @ n
        if np.all(np.abs(g) <= 1e-10 * Nv):
            break
        if it > 50 and np.all(np.abs(g) <= 1e-7 * Nv) and abs(dlast) < 1e-15:
            break   # stalled at round-off
        Hm = (a.T * n) @ a + np.diag(1e-14 * Nv)   # regularised: an element whose species all underflow stays solvable
        tot = a.T @ n + 1e-300
        accepted = False
        if np.max(np.abs(g) / Nv) > 1e-3:
            # far from the solution: log-residual Newton step, accepted only if it raises D
            Jl = Hm / tot[:, None]
            sl = np.linalg.solve(Jl, np.log(Nv) - np.log(tot))
            if np.all(np.isfinite(sl)):
                t = 1.0
                while t > 1e-3:
                    dn, nn = D(lam + t * sl)
                    if dn > d:
                        accepted, step = True, sl
                        break
                    t *= 0.5
        if not accepted:
            step = np.linalg.solve(Hm, g)
            if not np.all(np.isfinite(step)):
                step = np.sign(g)
            mx = np.max(np.abs(step))
            if mx > 10.0:
                step *= 10.0 / mx
            t = 1.0
            while True:
                dn, nn = D(lam + t * step)
                if dn >= d or t < 1e-8:
                    break
                t *= 0.5
        lam = lam + t * step
        dlast = dn - d
        d, n = dn, nn
    else:
        raise RuntimeError("element balance did not converge")
    A = {e: n[idx[e]] for e in els}
    nm = {m: float(n[ne_ + j]) for j, (m, _) in enumerate(mols)}
    return A, nm


def equilibrium(rho: float, T: float, Y: float, max_outer: int = 30) -> StateTi:
    N = element_densities(rho, Y)
    els = [e for e in METALS + AIR if N[e] > 0]
    sps = {e: species(e) for e in els}
    lk, du = lnK_n(T)
    n_tot = sum(N.values())
    dchi = 0.0
    for _ in range(max_outer):
        def solve(ne):
            F = {e: _ladder(sps[e], T, ne, dchi)[0] for e in els}
            A, nm = _solve_elements(N, {e: F[e][0] for e in els}, lk)
            charge = sum(A[e] * np.dot(np.arange(sps[e].stages), F[e]) for e in els)
            return charge, A, nm, F

        def resid(lne):
            return np.log(solve(np.exp(lne))[0] + 1e-300) - lne
        lne = brentq(resid, -600.0, np.log(n_tot * 10.0), xtol=1e-12)
        ne = np.exp(lne)
        charge, A, nm, F = solve(ne)
        nz2 = sum(A[e] * np.dot(np.arange(sps[e].stages) ** 2, F[e]) for e in els)
        lam = saha.debye_length(T, ne, nz2)
        n_heavy = sum(A.values()) + sum(nm.values())
        a_is = (3.0 / (4 * np.pi * max(n_heavy, 1.0))) ** (1.0 / 3.0)
        new = saha.E_CH / (4 * np.pi * saha.EPS0 * max(lam, a_is))
        if abs(new - dchi) <= 1e-8 * max(new, 1e-6):
            dchi = new
            break
        dchi = new
    x = K_B * T / EV
    ref = {"N": params.get("mol_N2")["D0_eV"] / 2, "O": params.get("mol_O2")["D0_eV"] / 2, "Ar": 0.0, **METAL_REF_eV}
    n = {}
    u_eV = 0.0
    nh = 0.0
    exc0 = {}
    for e in els:
        sp = sps[e]
        cum = 0.0
        for z in range(sp.stages):
            nz = A[e] * F[e][z]
            if z > 0:
                cum += sp.chi_eV[z - 1] - z * dchi
            exc = mean_excitation_eV(sp.levels[z], T, sp.chi_eV[z] - (z + 1) * dchi) if z < sp.stages - 1 else 0.0
            if z == 0:
                exc0[e] = exc
            n[f"{e}+{z}"] = nz
            u_eV += nz * (1.5 * x + cum + exc + ref[e])
            nh += nz
    for m, nu, _, _ in molecule_data():
        if m not in nm:
            continue
        n[m] = nm[m]
        u_eV += nm[m] * (sum(c * (1.5 * x + exc0[e] + ref[e]) for e, c in nu.items()) + du[m] / EV)
        nh += nm[m]
    u_eV += 1.5 * ne * x
    p = (nh + ne) * K_B * T
    u = u_eV * EV
    Q = {e: _ladder(sps[e], T, ne, dchi)[1] for e in els}
    return StateTi(T, rho, Y, ne, n, p, u, u / rho, dchi, Q)
