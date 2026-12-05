"""Two-temperature material functions for Ti6Al4V (PREREG_psTi A1, A2).

Tables: Hobmaier et al., Phys. Rev. Mater. 10, 105002 (2026), data/ttm/*.npz (baseline Ti6Al4V; elemental Ti as the
G1 sensitivity member). The tables are at the solid density rho0.

Rules (A2 §2):
- C_e and G are per volume and scale with rho/rho0 (constant per atom). kappa_e scales the same way (kappa ~ C_e v_F^2 tau / 3).
- Beyond the kappa table (T_l > 2500 K): kappa_e(T_e, T_l) = kappa_e(T_e, 2500 K) * 2500 K / T_l.
- Above T_e = 49,960 K the last tabulated C_e and G are held; kappa_e is held at its last T_e column.
- Electron pressure p_e = Gamma_e * rho * (eps_e(T_e) - eps_e(T_l)), Gamma_e = 2/3.
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
from scipy.interpolate import RegularGridInterpolator

from lipsim import params

REPO = Path(__file__).resolve().parents[3]


class TTMMaterial:
    def __init__(self, member: str = "TiAlV"):
        d = np.load(REPO / "data" / "ttm" / f"hobmaier2026_{member}.npz")
        self.rho0 = float(params.get("psTi_rho_solid_293"))
        self.Gamma_e = float(params.get("psTi_Gamma_e"))
        # prepend T = 0 for C_e (C_e -> 0 linearly) and G (held)
        Te = np.concatenate([[0.0], d["Te_Ce"]])
        Ce = np.concatenate([[0.0], d["Ce"]])
        self.Te_tab = Te
        self.Ce_tab = Ce
        self.TeG = np.concatenate([[0.0], d["Te_G"]])
        self.G_tab = np.concatenate([[d["G"][0]], d["G"]])
        # electron specific energy per mass at rho0 (trapezoid), J/kg
        eps = np.concatenate([[0.0], np.cumsum(0.5 * (Ce[1:] + Ce[:-1]) * np.diff(Te))]) / self.rho0
        self.eps_tab = eps
        self.Te_max = Te[-1]
        self.kTe = d["kappa_Te"]
        self.kTl = d["kappa_Tl"]
        self._k = RegularGridInterpolator((self.kTe, self.kTl), d["kappa_e"], bounds_error=False, fill_value=None)

    # per volume at the local density
    def Ce(self, Te, rho):
        s = rho / self.rho0
        Tc = np.minimum(Te, self.Te_max)
        return s * np.interp(Tc, self.Te_tab, self.Ce_tab)

    def G(self, Te, rho):
        return (rho / self.rho0) * np.interp(np.minimum(Te, self.Te_max), self.TeG, self.G_tab)

    def kappa(self, Te, Tl, rho):
        Tl_c = np.clip(Tl, self.kTl[0], self.kTl[-1])
        Te_c = np.clip(Te, self.kTe[0], self.kTe[-1])
        k = self._k(np.column_stack([Te_c, Tl_c]))
        k = k * np.where(Tl > self.kTl[-1], self.kTl[-1] / np.maximum(Tl, 1.0), 1.0)
        return (rho / self.rho0) * k

    # per mass
    def eps(self, Te):
        Te = np.asarray(Te, float)
        out = np.interp(np.minimum(Te, self.Te_max), self.Te_tab, self.eps_tab)
        over = Te > self.Te_max
        if np.any(over):
            out = out + np.where(over, (Te - self.Te_max) * self.Ce_tab[-1] / self.rho0, 0.0)
        return out

    def Te_of_eps(self, eps):
        eps = np.asarray(eps, float)
        top = self.eps_tab[-1]
        T = np.interp(np.minimum(eps, top), self.eps_tab, self.Te_tab)
        return np.where(eps > top, self.Te_max + (eps - top) * self.rho0 / self.Ce_tab[-1], np.maximum(T, 1.0))

    def p_e(self, Te, Tl, rho):
        return self.Gamma_e * rho * (self.eps(Te) - self.eps(Tl))
