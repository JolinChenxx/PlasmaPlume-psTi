"""Semi-empirical source A (PREREG_psTi A5).

Removed mass per ring from the measured single-pulse depth d(F) (R1 threshold + R2 depths); the state of every removed
Lagrangian cell from the first-principles 1D run (A2 EOS member, v2 optics) at its peak specific internal energy;
isentropic release of that state to 1 bar on the same EOS (equilibrium, path-independent), with the electrons
equilibrated into the lattice at constant total energy. Output per ring: vapour and condensed mass, speeds, temperatures.
"""
from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

from lipsim.source.eos import KB, LatticeEOS, get_eos
from lipsim.source.hydro1d import RunConfig, Target1D
from lipsim.source.ttm import TTMMaterial

REPO = Path(__file__).resolve().parents[3]
P_1BAR = 1.0e5


# ---------------------------------------------------------------------- measured depth d(F)
def _isotonic(y):
    """Pool-adjacent-violators: non-decreasing least-squares fit."""
    blocks = [[v, 1] for v in y]
    out = []
    for b in blocks:
        out.append(b)
        while len(out) > 1 and out[-2][0] > out[-1][0]:
            v2, n2 = out.pop()
            v1, n1 = out.pop()
            out.append([(v1 * n1 + v2 * n2) / (n1 + n2), n1 + n2])
    res = []
    for v, n in out:
        res += [v] * n
    return np.array(res)


def measured_depth_table():
    """(F [J/cm^2], d [nm]) nodes: R1 threshold (0.24, 0) and the R2 points, isotonic in F (A5 §1)."""
    r2 = np.loadtxt(REPO / "data/g1/cheng2009_ass_fig3_Ti6Al4V_exp.csv", delimiter=",")
    F = np.concatenate([[0.24], r2[:, 0]])
    d = np.concatenate([[0.0], r2[:, 1]])
    o = np.argsort(F)
    return F[o], _isotonic(d[o])


def measured_depth_nm(F_Jcm2):
    Fn, dn = measured_depth_table()
    F = np.atleast_1d(np.asarray(F_Jcm2, float))
    d = np.interp(np.log(np.maximum(F, 1e-6)), np.log(Fn), dn)
    return np.where(F < Fn[0], 0.0, np.where(F > Fn[-1], dn[-1], d))


# ---------------------------------------------------------------------- thermodynamics for the release
class Release:
    """Isentropic release to 1 bar on the A2 lattice EOS plus the TTM electrons (per mass)."""

    def __init__(self, eos: LatticeEOS, mat: TTMMaterial):
        self.eos, self.mat = eos, mat
        Te, Ce = mat.Te_tab, mat.Ce_tab
        # electronic entropy per mass s_e(T) = int C_e/(rho0 T) dT (C_e ~ T at low T, integrand finite)
        integrand = np.where(Te > 0, Ce / np.maximum(Te, 1e-12), Ce[1] / Te[1]) / mat.rho0
        self._Te, self._se = Te, np.concatenate([[0.0], np.cumsum(0.5 * (integrand[1:] + integrand[:-1]) * np.diff(Te))])
        self.Tb = float(np.interp(np.log(P_1BAR), eos.bin_lnp, eos.bin_T))
        _, self.vl_b, self.vg_b = eos.maxwell(self.Tb)

    def s_e(self, T):
        """Electronic entropy per mass; above the table it continues with the held C_e, as eps_e does (review #4)."""
        T = np.asarray(T, float)
        top = self._Te[-1]
        base = np.interp(np.minimum(T, top), self._Te, self._se)
        return base + np.where(T > top, self.mat.Ce_tab[-1] / self.mat.rho0 * np.log(np.maximum(T, top) / top), 0.0)

    def s_lat(self, v, T):
        """Lattice entropy per mass (common constants dropped)."""
        eos, inp = self.eos, self.eos.inp
        Tc = np.clip(T, inp.T_sol, inp.T_liq)
        s_m = inp.Lf / (inp.T_liq - inp.T_sol) * np.log(Tc / inp.T_sol)
        return (KB * eos.Phi(v) + 3 * KB * np.log(T)) / eos.m + s_m

    def s_tot(self, v, T):
        return self.s_lat(v, T) + self.s_e(T)

    def e_tot(self, v, T):
        return self.eos.e_vT(v, T) + self.mat.eps(T)

    def h_tot(self, v, T):
        return self.e_tot(v, T) + self.eos.p_vT(v, T) * v / self.eos.m

    def T_equil(self, v, e):
        """Common T after electron-lattice equilibration at fixed v and total energy e."""
        return brentq(lambda T: self.e_tot(v, T) - e, 1.0, 2e6, xtol=1e-6)

    def gas_v(self, T):
        """Gas-branch volume at 1 bar and T."""
        eos = self.eos
        # below Tc the 1-bar gas (T > Tb) lies beyond the binodal vapour volume, where p = p_sat(T) > 1 bar
        lo = eos.binodal(min(T, eos.bin_T[-1]))[2] if T < eos.Tc else eos.vc
        return eos._root_v(T, P_1BAR, lo, max(1e3 * KB * T / P_1BAR, 10 * lo))

    def release(self, rho, e):
        """Final 1-bar state of a cell with peak (rho, e): returns x_vap, T_final, e_peak - h_final [J/kg].
        A5.1: the energy available for directed motion of a finite layer expanding against the ambient at 1 bar is
        e_peak - e_final - p_amb v_final = e_peak - h_final (energy conservation; the peak flow work p v is internal)."""
        eos = self.eos
        v = eos.m / rho
        T0 = self.T_equil(v, e)
        S = self.s_tot(v, T0)
        h0 = e   # A5.1: e_peak (not h_peak)
        Tb, vl, vg = self.Tb, self.vl_b, self.vg_b
        Sl, Sg = self.s_tot(vl, Tb), self.s_tot(vg, Tb)
        if S <= Sl:   # ends as liquid at or below Tb: v at 1 bar on the liquid branch
            def f(T):
                ps, vlT, _ = eos.binodal(T)
                vv = eos._root_v(T, P_1BAR, eos.v0 * 0.5, vlT * 1.0000001) if eos.p_vT(vlT, T) <= P_1BAR else vlT
                return self.s_tot(vv, T) - S
            Tf = brentq(f, min(300.0, 0.9 * T0), Tb, xtol=1e-3)   # cold deep cells: bracket below T0
            ps, vlT, _ = eos.binodal(Tf)
            vf = eos._root_v(Tf, P_1BAR, eos.v0 * 0.5, vlT * 1.0000001) if eos.p_vT(vlT, Tf) <= P_1BAR else vlT
            return 0.0, Tf, h0 - self.h_tot(vf, Tf)
        if S >= Sg:   # ends as gas above Tb
            Tf = brentq(lambda T: self.s_tot(self.gas_v(T), T) - S, Tb, 2e5, xtol=1e-3)
            return 1.0, Tf, h0 - self.h_tot(self.gas_v(Tf), Tf)
        x = (S - Sl) / (Sg - Sl)
        hf = (1 - x) * self.h_tot(vl, Tb) + x * self.h_tot(vg, Tb)
        return x, Tb, h0 - hf


# ---------------------------------------------------------------------- per-fluence cell states
@dataclass
class FluenceRun:
    F: float
    z0: np.ndarray       # cell bottoms (initial depth), m
    dm: np.ndarray       # kg/m^2
    x: np.ndarray        # vapour fraction at 1 bar
    dh: np.ndarray       # enthalpy drop J/kg
    Tf: np.ndarray       # final temperature K
    d_first_principles: float


def run_fluence(F_Jcm2, member="L", t_end=60e-12, max_depth_nm=None):
    cfg = RunConfig(F0=F_Jcm2 * 1e4, wavelength=1030e-9, eos_member=member, optics="v2", t_end=t_end)
    tg = Target1D(cfg)
    tg.run()
    d_fp = tg.ablation_depth()
    rel = Release(tg.eos, tg.mat)
    dmax = (max_depth_nm or float(measured_depth_nm(F_Jcm2)[0])) * 1e-9
    sel = np.where(tg.z0[1:] <= dmax + 1e-12)[0]
    sel = np.arange(0, max(len(sel), 1) + 1) if dmax > 0 else np.array([], int)
    x, dh, Tf = [], [], []
    for i in sel:
        xi, Ti, dhi = rel.release(tg.rho_at_peak[i], tg.e_peak[i])
        x.append(xi)
        dh.append(dhi)
        Tf.append(Ti)
    return FluenceRun(F_Jcm2, tg.z0[1:][sel], tg.dm[sel], np.array(x), np.array(dh), np.array(Tf), d_fp)
