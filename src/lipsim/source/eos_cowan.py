"""Lattice EOS for Ti6Al4V, POST-G1 amendment A4 (route B): Cowan ion model with an exact Sackur-Tetrode limit.

Per atom (mean mass m):  f(v, T) = phi_c(v) + f_th(v, T) + f_m(T)
- phi_c: the A2 cold curve (UBER with the kappa tail; kappa set by T_c).
- Melting curve (Lindemann, constant gamma0): T_m(v) = T_m0 (v/v0)^a, a = 2/3 - 2 gamma0.
- y = min(1, (T_m/T)^(1/3)), u = (1 - y)^2 (A4.1: u is quadratic so that e is continuous at T_m).
- Fluid (T >= T_m): f_th = -kT [1 + ln v + 1.5 ln T + C_ST] + 4.5 k T^(2/3) T_m^(1/3) - kT lnQ_el(T) u,
  C_ST = 1.5 ln(2 pi m k / h^2) (so f -> ideal monatomic gas with electronic states as T_m -> 0).
- Solid (T < T_m): f_th = -3kT ln T + A(v) T, A(v) = -k[1 + ln v - 1.5 ln T_m + C_ST] + 4.5 k (continuous f, s, e).
- f_m: latent heat L_f as the density-independent ramp of A2 (Cowan carries none).

Derived (per atom):
  e_th = 1.5kT(1+y) + kT [L1 u + (2/3) lnQ (1-y) y]          (fluid);  3kT (solid);  L1 = dlnQ/dlnT
  p_th = (kT/v) [1 - 1.5 a y - (2/3) a lnQ (1-y) y]           (fluid);  3 gamma0 kT / v (solid)
The spinodal is tested locally, (dp/dv)_T >= 0. The binodal uses the outermost liquid and vapour branches.
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
from scipy.optimize import brentq

from lipsim import params
from lipsim.eos.nist_io import read_levels
from lipsim.source.eos import AMU, EV, KB, EOSInputs, LatticeEOS

H = 6.62607015e-34
NIST = Path(__file__).resolve().parents[3] / "data" / "atomic" / "nist"


class _ColdCurve(LatticeEOS):
    """Only the cold-curve methods of LatticeEOS are used (no thermal part, no tables)."""

    def __init__(self, inp, kappa):  # noqa: D401 - bypass the parent constructor
        self.inp = inp
        self.m = inp.m
        self.v0 = inp.m / inp.rho0
        self.kappa = kappa
        self._set_r0(self.v0)


class CowanEOS:
    def __init__(self, inp: EOSInputs, kappa: float | None = None, n_T: int = 400):
        self.inp = inp
        self.diag = {"two_phase_calls": 0, "two_phase_multiroot": 0, "two_phase_max_rel_eres": 0.0, "T_floor_hits": 0}
        self.m = inp.m
        self.v0 = inp.m / inp.rho0
        self.T_ref = 293.15
        self.g0 = inp.gamma0
        self.a = 2.0 / 3.0 - 2.0 * inp.gamma0
        self.Tm0 = inp.T_liq
        self.cv_atom = 3 * KB  # nominal (used only for floor diagnostics)
        self.C_ST = 1.5 * np.log(2 * np.pi * self.m * KB / H**2)
        self._build_lnQ()
        self.cold = _ColdCurve(inp, 0.3 if kappa is None else kappa)
        for _ in range(4):
            if kappa is None:
                self._fit_kappa(inp.Tc_target)
            self._solve_r0()
        self.kappa = self.cold.kappa
        self.Tc, self.vc = self.critical_point()
        self.pc = float(self.p_vT(self.vc, self.Tc))
        self._build_binodal(n_T)

    # ------------------------------------------------------------------ electronic partition function of the vapour
    def _build_lnQ(self):
        x = params.get("psTi_composition_at")
        lv = {el: read_levels(NIST / f"{el}_I_levels.csv", f"{el} I") for el in x}
        lnT = np.linspace(np.log(50.0), np.log(1e6), 4000)
        T = np.exp(lnT)
        lnQ = np.zeros_like(T)
        for el, xe in x.items():
            E = lv[el].energy_eV[:, None] * EV
            lnQ += xe * np.log(np.sum(lv[el].g[:, None] * np.exp(-E / (KB * T[None, :])), axis=0))
        self._lnT, self._lnQ = lnT, lnQ
        self._L1 = np.gradient(lnQ, lnT)

    def lnQ(self, T):
        return np.interp(np.log(T), self._lnT, self._lnQ)

    def L1(self, T):
        return np.interp(np.log(T), self._lnT, self._L1)

    # ------------------------------------------------------------------ cold curve delegation
    def phi_c(self, v):
        return self.cold.phi_c(v)

    def phi_c_v(self, v):
        return self.cold.phi_c_v(v)

    def _solve_r0(self):
        c = self.cold

        def f(x):
            c._set_r0(self.v0 * x)
            return self.p_vT(self.v0, self.T_ref)
        x = brentq(f, 0.9, 1.0, xtol=1e-14)
        c._set_r0(self.v0 * x)
        self.vcold0 = c.vcold0

    # ------------------------------------------------------------------ thermal part (per atom)
    def Tm(self, v):
        return self.Tm0 * (v / self.v0) ** self.a

    def _y(self, v, T):
        return np.minimum(1.0, (self.Tm(v) / T) ** (1.0 / 3.0))

    def p_vT(self, v, T):
        v = np.asarray(v, float)
        T = np.asarray(T, float)
        y = self._y(v, T)
        lq = self.lnQ(T)
        pth = KB * T / v * (1 - 1.5 * self.a * y - (2.0 / 3.0) * self.a * lq * (1 - y) * y)
        return -self.phi_c_v(v) + pth

    def eth_atom(self, v, T):
        y = self._y(v, T)
        u = (1 - y) ** 2
        return 1.5 * KB * T * (1 + y) + KB * T * (self.L1(T) * u + (2.0 / 3.0) * self.lnQ(T) * (1 - y) * y)

    def fth_atom(self, v, T):
        Tm = self.Tm(v)
        fluid = T >= Tm
        y = self._y(v, T)
        ff = (-KB * T * (1 + np.log(v) + 1.5 * np.log(T) + self.C_ST) + 4.5 * KB * T ** (2 / 3) * Tm ** (1 / 3)
              - KB * T * self.lnQ(T) * (1 - y) ** 2)
        A = -KB * (1 + np.log(v) - 1.5 * np.log(Tm) + self.C_ST) + 4.5 * KB
        fs = -3 * KB * T * np.log(T) + A * T
        return np.where(fluid, ff, fs)

    def gibbs_atom(self, v, T, p):
        return self.phi_c(v) + self.fth_atom(v, T) + p * v

    def dpdv_T(self, v, T, h=1e-6):
        return (self.p_vT(v * (1 + h), T) - self.p_vT(v * (1 - h), T)) / (2 * h * v)

    def dpdT_v(self, v, T, h=1e-6):
        return (self.p_vT(v, T * (1 + h)) - self.p_vT(v, T * (1 - h))) / (2 * h * T)

    # ------------------------------------------------------------------ caloric (per mass)
    def e_melt(self, T):
        inp = self.inp
        return inp.Lf * np.clip((T - inp.T_sol) / (inp.T_liq - inp.T_sol), 0.0, 1.0)

    def e_vT(self, v, T):
        return (self.phi_c(v) + self.eth_atom(v, T)) / self.m + self.e_melt(T)

    def cv_mass_rT(self, rho, T, h=1e-5):
        v = self.m / rho
        return (self.e_vT(v, T * (1 + h)) - self.e_vT(v, T * (1 - h))) / (2 * h * T)

    def T_of_v_e(self, v, e):
        """Invert e(v, T) at fixed v: monotonic in T. Vectorised bisection in ln T (1 K .. 1e6 K)."""
        v = np.asarray(v, float)
        e = np.asarray(e, float)
        lo = np.zeros_like(v)
        hi = np.full_like(v, np.log(1e6))
        for _ in range(48):
            mid = 0.5 * (lo + hi)
            below = self.e_vT(v, np.exp(mid)) < e
            lo = np.where(below, mid, lo)
            hi = np.where(below, hi, mid)
        return np.exp(0.5 * (lo + hi))

    # ------------------------------------------------------------------ critical point
    def _has_loop(self, T):
        V = self.v0 * np.exp(np.linspace(0.0, 7.0, 6000))
        return bool(np.any(np.diff(self.p_vT(V, T)) > 0))

    def critical_point(self):
        lo, hi = 1000.0, 200000.0
        if not self._has_loop(lo):
            raise RuntimeError("no van der Waals loop at 1000 K")
        for _ in range(60):
            mid = 0.5 * (lo + hi)
            if self._has_loop(mid):
                lo = mid
            else:
                hi = mid
        Tc = lo
        V = self.v0 * np.exp(np.linspace(0.0, 7.0, 60000))
        d = self.dpdv_T(V, Tc)
        vc = float(V[np.argmax(d)])
        return Tc, vc

    def _fit_kappa(self, Tc):
        c = self.cold

        def f(k):
            c.kappa = k
            return self.critical_point()[0] - Tc
        c.kappa = brentq(f, -5.0, 20.0, xtol=1e-8)

    # ------------------------------------------------------------------ binodal
    def _root_v(self, T, ps, lo, hi):
        y = brentq(lambda x: self.p_vT(self.v0 * np.exp(x), T) - ps, np.log(lo / self.v0), np.log(hi / self.v0),
                   xtol=1e-14, rtol=1e-14, maxiter=500)
        return self.v0 * np.exp(y)

    def spinodal_volumes(self, T):
        """Outermost spinodals at T < Tc: the first local minimum of p(v) (liquid side) and the last local maximum
        (vapour side), refined on (dp/dv)_T = 0."""
        V = self.v0 * np.exp(np.linspace(-0.05, 9.5, 120000))
        P = self.p_vT(V, T)
        dP = np.diff(P)
        up = np.where(dP > 0)[0]
        if len(up) == 0:
            raise RuntimeError(f"no loop at T={T}")
        i1, i2 = up[0], up[-1] + 1
        f = lambda x: self.dpdv_T(self.v0 * np.exp(x), T)
        x = np.log(V / self.v0)
        xl = brentq(f, x[max(i1 - 2, 0)], x[i1 + 1]) if f(x[max(i1 - 2, 0)]) * f(x[i1 + 1]) < 0 else x[i1]
        xg = brentq(f, x[i2 - 1], x[min(i2 + 2, len(x) - 1)]) if f(x[i2 - 1]) * f(x[min(i2 + 2, len(x) - 1)]) < 0 else x[i2]
        return self.v0 * np.exp(xl), self.v0 * np.exp(xg)

    def maxwell(self, T):
        vsl, vsg = self.spinodal_volumes(T)
        pmin, pmax = float(self.p_vT(vsl, T)), float(self.p_vT(vsg, T))
        if not pmax > max(pmin, 0.0):
            raise RuntimeError(f"Maxwell: vapour spinodal pressure below liquid spinodal pressure at T={T}")
        vlo = self.v0 * 0.5

        def dg(lps):
            ps = np.exp(lps)
            vl = self._root_v(T, ps, vlo, vsl)
            vg = self._root_v(T, ps, vsg, max(vsg * 10, 50 * KB * T / ps))
            return (self.gibbs_atom(vl, T, ps) - self.gibbs_atom(vg, T, ps)) / EV, vl, vg

        floor = np.log(1e-250)
        lo = np.log(pmin * (1 + 1e-12)) if pmin > 0 else floor
        hi = np.log(pmax * (1 - 1e-12))
        if not dg(hi)[0] < 0:
            raise RuntimeError(f"Maxwell: liquid not favoured at the vapour spinodal, T={T}")
        a = hi
        while True:
            b = max(a - 2.0, lo)
            if dg(b)[0] > 0:
                break
            if b <= lo:
                raise RuntimeError(f"Maxwell: no sign change down to the search floor, T={T}")
            a = b
        lps = brentq(lambda x: dg(x)[0], b, a, xtol=1e-13)
        _, vl, vg = dg(lps)
        return float(np.exp(lps)), float(vl), float(vg)

    def _build_binodal(self, n_T):
        T_lo = 300.0
        s = np.linspace(0, 1, n_T)
        T = T_lo + (self.Tc - T_lo) * (1 - (1 - s) ** 2) * 0.999
        ps, vl, vg = np.empty(n_T), np.empty(n_T), np.empty(n_T)
        for i, t in enumerate(T):
            ps[i], vl[i], vg[i] = self.maxwell(t)
        self.bin_T, self.bin_lnp, self.bin_vl, self.bin_lnvg = T, np.log(ps), vl, np.log(vg)
        self.bin_el = self.e_vT(vl, T)
        self.bin_eg = self.e_vT(vg, T)

    def binodal(self, T):
        T = np.asarray(T, float)
        return (np.exp(np.interp(T, self.bin_T, self.bin_lnp)), np.interp(T, self.bin_T, self.bin_vl),
                np.exp(np.interp(T, self.bin_T, self.bin_lnvg)))

    # ------------------------------------------------------------------ hydro interface (per mass, SI)
    def single_phase(self, rho, e):
        v = self.m / rho
        T = self.T_of_v_e(v, e)
        return T, self.p_vT(v, T)

    def cs2_single(self, rho, T):
        v = self.m / rho
        cv = self.cv_mass_rT(rho, T)
        a = -(v * v / self.m) * self.dpdv_T(v, T)
        b = T * self.dpdT_v(v, T) ** 2 * v * v / (self.m**2 * cv)
        return a + b

    def inside_spinodal(self, rho, T):
        v = self.m / rho
        return (T < self.Tc) & (v > self.v0) & (self.dpdv_T(v, T) >= 0)

    def two_phase(self, rho, e):
        rho = np.atleast_1d(np.asarray(rho, float))
        e = np.atleast_1d(np.asarray(e, float))
        v = self.m / rho
        V = v[:, None]
        vl = self.bin_vl[None, :]
        vg = np.exp(self.bin_lnvg)[None, :]
        inside = (V > vl) & (V < vg)
        x = np.clip((V - vl) / (vg - vl), 0.0, 1.0)
        # outside the dome at a table temperature: single-phase energy at (v, T)
        e_single = self.e_vT(V, self.bin_T[None, :])
        h = np.where(inside, (1 - x) * self.bin_el[None, :] + x * self.bin_eg[None, :], e_single) - e[:, None]
        cross = (h[:, :-1] <= 0) & (h[:, 1:] > 0)
        has = cross.any(axis=1)
        self.diag["two_phase_calls"] += len(v)
        self.diag["two_phase_multiroot"] += int(np.sum(cross.sum(axis=1) > 1))
        k = np.argmax(cross, axis=1)
        a = self.bin_T[k].copy()
        b = self.bin_T[k + 1].copy()

        def hfun(t):
            _, vl_, vg_ = self.binodal(t)
            x_ = np.clip((v - vl_) / (vg_ - vl_), 0.0, 1.0)
            ins = (v > vl_) & (v < vg_)
            em = (1 - x_) * self.e_vT(vl_, t) + x_ * self.e_vT(vg_, t)
            return np.where(ins, em, self.e_vT(v, t)) - e

        for _ in range(40):
            mid = 0.5 * (a + b)
            hm = hfun(mid)
            a = np.where(hm <= 0, mid, a)
            b = np.where(hm <= 0, b, mid)
        t = 0.5 * (a + b)
        ps, vli, vgi = self.binodal(t)
        two = has & (vli < v) & (v < vgi)
        if np.any(two):
            xx = (v - vli) / (vgi - vli)
            erec = (1 - xx) * self.e_vT(vli, t) + xx * self.e_vT(vgi, t)
            res = np.abs(erec - e)[two] / np.maximum(np.abs(e[two]), 1.0)
            self.diag["two_phase_max_rel_eres"] = max(self.diag["two_phase_max_rel_eres"], float(res.max()))
        Ts, psing = self.single_phase(rho, e)
        T = np.where(two, t, Ts)
        p = np.where(two, ps, psing)
        xv = np.where(two, (v - vli) / (vgi - vli), np.where(has & (v >= vgi), 1.0, 0.0))
        return T, p, xv, two

    def summary(self) -> dict:
        Tb = float(np.interp(np.log(101325.0), self.bin_lnp, self.bin_T))
        ps, vl, vg = self.maxwell(Tb)
        dH = (self.m * (self.e_vT(vg, Tb) - self.e_vT(vl, Tb)) + ps * (vg - vl)) / EV
        V = self.v0 * np.exp(np.linspace(0, 2, 20001))
        return {"kappa": self.kappa, "Tc_K": self.Tc, "rho_c": self.m / self.vc, "Pc_GPa": self.pc / 1e9,
                "Zc": self.pc * self.vc / (KB * self.Tc), "Tb_1bar_K": Tb, "rho_l_Tb": self.m / vl, "dHvap_eV": float(dH),
                "dSvap_k": float(dH * EV / (KB * Tb)), "p_spinodal_GPa_300K": float(self.p_vT(V, 300.0).min()) / 1e9}


_CACHE: dict = {}


def get_cowan_eos(member: str) -> CowanEOS:
    member = member.upper()
    if member not in _CACHE:
        _CACHE[member] = CowanEOS(EOSInputs.from_registry(member))
    return _CACHE[member]
