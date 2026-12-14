"""Pure condensed phases for the Ti6Al4V–air equilibrium (PREREG_psTi A9 §2, equilibrium-condensation limit E).

For every condensed compound j (formula ν_je over neutral atoms e) the most stable NASA-9 phase at T (crystal or liquid,
NASA Glenn data, grade B) gives the saturation product of neutral-atom number densities:

    Σ_e ν_je ln n0_e  ≤  ln S_j(T) = [g_j,cond − Σ_e ν_je g_e,gas](T) − s_j ln(kT/p°),    s_j = Σ_e ν_je,

(g = G/RT, pure condensed phase: μ = G°, atoms: μ = G° + kT ln(n kT/p°)), with equality when the phase is present.
The internal energy of one condensed formula unit relative to its separated gas atoms at the same T is
du_j = kT [h_j,cond − Σ ν_je h_e,gas] + s_j kT (U ≈ H for the condensed phase, U = H − kT per gas atom).
"""
from __future__ import annotations

from functools import lru_cache

import numpy as np

from lipsim.eos import nasa9
from lipsim.eos.saha import K_B

P0 = 1e5
# compound -> NASA phase entries (crystal phases first, liquid last)
CONDENSED = {
    "Ti": ("Ti(a)", "Ti(b)", "Ti(L)"),
    "Al": ("AL(cr)", "AL(L)"),
    "V": ("V(cr)", "V(L)"),
    "TiO": ("TiO(a)", "TiO(b)", "TiO(c)", "TiO(L)"),
    "TiO2": ("TiO2(cr)", "TiO2(L)"),
    "Ti2O3": ("Ti2O3(I)", "Ti2O3(I')", "Ti2O3(L)"),
    "Ti3O5": ("Ti3O5(a)", "Ti3O5(b)", "Ti3O5(L)"),
    "Al2O3": ("AL2O3(a)", "AL2O3(L)"),
    "VO": ("VO(cr)", "VO(L)"),
    "V2O3": ("V2O3(cr)", "V2O3(L)"),
}
NASA_ATOM = {"Ti": "Ti", "Al": "AL", "V": "V", "N": "N", "O": "O", "Ar": "Ar"}


@lru_cache(maxsize=None)
def _phases(comp: str):
    return [nasa9.species(n) for n in CONDENSED[comp]]


@lru_cache(maxsize=None)
def formula(comp: str) -> dict:
    return dict(_phases(comp)[0].formula)


def _phase_at(comp: str, T: float):
    """Most stable phase whose NASA range contains T; below all ranges the lowest phase; None above all ranges."""
    ph = _phases(comp)
    lo = min(r[0] for p in ph for r in p.ranges)
    hi = max(r[1] for p in ph for r in p.ranges)
    if T > hi:
        return None
    if T < lo:
        return min(ph, key=lambda p: p.ranges[0][0])
    cand = [p for p in ph if p.ranges[0][0] - 1e-9 <= T <= p.ranges[-1][1] + 1e-9]
    return min(cand, key=lambda p: float(p.g_RT(T)))


def saturation(T: float, elements) -> dict:
    """{compound: (nu dict, lnS, du_J)} for compounds whose elements are all present and whose NASA data cover T."""
    out = {}
    for comp in CONDENSED:
        nu = formula(comp)
        if not all(e in elements for e in nu):
            continue
        ph = _phase_at(comp, T)
        if ph is None:
            continue
        atoms = {e: nasa9.species(NASA_ATOM[e]) for e in nu}
        dg = float(ph.g_RT(T)) - sum(nu[e] * float(atoms[e].g_RT(T)) for e in nu)
        dh = float(ph.h_RT(T)) - sum(nu[e] * float(atoms[e].h_RT(T)) for e in nu)
        s = sum(nu.values())
        out[comp] = (nu, dg - s * np.log(K_B * T / P0), K_B * T * dh + s * K_B * T)
    return out


def phase_name(comp: str, T: float) -> str:
    ph = _phase_at(comp, T)
    return ph.name if ph is not None else ""
