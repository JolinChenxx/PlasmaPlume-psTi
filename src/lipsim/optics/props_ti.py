"""Radiative properties of the LTE Ti6Al4V–air mixture for the PLUTO NEC source term (PREREG_psTi §4: thin NEC with the
ns-model limiter). Same physics as lipsim.optics.props (Cu–air): all NIST lines with A values of the first two spectra
of every element, plus free–free (Kramers) and hydrogenic recombination continuum; 'trap' removes resonance lines.
No gas-phase laser absorption (review_ps_ti §1), so no alpha field."""
from __future__ import annotations

from functools import lru_cache
from pathlib import Path

import numpy as np

from lipsim import params as P
from lipsim.eos import mixture_ti as mt
from lipsim.eos.nist_io import read_lines

K_B = P.get("k_B")
H = P.get("h")
C = P.get("c")
E_CH = P.get("e")
M_E = P.get("m_e")
EPS0 = P.get("eps0")
EV = E_CH
NIST = Path(__file__).resolve().parents[3] / "data" / "atomic" / "nist"
LINE_SPECTRA = {"Ti": ["I", "II"], "Al": ["I", "II"], "V": ["I", "II"], "N": ["I", "II"], "O": ["I", "II"], "Ar": ["I", "II"]}


@lru_cache(maxsize=1)
def line_data():
    out = []
    for el, sps in LINE_SPECTRA.items():
        for z, sp in enumerate(sps):
            f = NIST / f"{el}_{sp}_lines.tsv"
            if f.exists():
                out.append((el, z, read_lines(f, f"{el} {sp}")))
    return out


def nec(state: mt.StateTi, limit: str = "thin") -> float:
    """Net emission coefficient W/m^3/sr (lines + continuum)."""
    T = state.T
    kT = K_B * T
    tot = 0.0
    for el, z, L in line_data():
        nz = state.n.get(f"{el}+{z}", 0.0)
        if nz <= 0 or state.Q is None or el not in state.Q:
            continue
        Qz = state.Q[el][z]
        sel = np.ones(len(L.A), bool)
        if limit == "trap":
            sel &= L.Ei > 0.0
        lim = mt.species(el).chi_eV[z] - (z + 1) * state.dchi_eV
        sel &= L.Ek < lim
        nu = C / (L.wl_nm[sel] * 1e-9)
        tot += np.sum(H * nu * L.A[sel] * nz * L.gk[sel] * np.exp(-L.Ek[sel] * EV / kT) / Qz) / (4 * np.pi)
    e2 = E_CH ** 2 / (4 * np.pi * EPS0)
    pff_coef = 32 * np.pi / 3 * np.sqrt(2 * np.pi / (3 * M_E)) * e2 ** 3 / (M_E * C ** 3 * H) * np.sqrt(kT) * P.get("gaunt_ff")
    for key, n in state.n.items():
        if "+" in key and n > 0:
            el, z = key.split("+")
            z = int(z)
            if z == 0:
                continue
            p_ff = pff_coef * z ** 2 * state.ne * n
            ch = mt.species(el).chi_eV
            chi = ch[z - 1] * EV if z - 1 < len(ch) else 0.0
            tot += p_ff * (1.0 + chi / kT) / (4 * np.pi)
    return float(tot)
