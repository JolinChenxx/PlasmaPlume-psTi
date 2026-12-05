"""Wide-range lattice EOS for Ti6Al4V, PREREG_psTi amendment A2.

Per atom (mean mass m), Helmholtz free energy
    f(v, T) = phi_c(v) - k T Phi(v) + f_T(T) + f_m(T)
- phi_c: universal binding-energy relation (Rose et al., PRB 29, 2963 (1984)); for expansion the scaled separation a is
  replaced by A = a / sqrt(1 + kappa a), which keeps E_coh and B0 and softens the attractive tail. kappa is the only
  parameter fixed by the critical temperature (EOS-L 12.0 kK, EOS-H 15.5 kK).
- Phi(v) = ln(v/v0) + (c/q) (1 - (v0/v)^q), c = 3 gamma0 - 1, so (dp/dT)_v = k g(v), g = [1 + c (v0/v)^q] / v
  (Mie-Grueneisen 3 gamma0 k / v0 at v0, ideal gas k/v at large v). q = 1 (A2). The 1-bar boiling point is a
  prediction (about 4.6 kK against 3.56 kK measured, a consequence of C_v = 3k in the vapour); see docs/source_eos.md.
- f_T: C_v = 3k per atom at all densities. f_m: latent heat L_f as a density-independent ramp across solidus-liquidus.

Pressure is linear in T, p = -phi_c'(v) + k T g(v), so the spinodal is a curve T_spin(v) = phi_c''(v) / (k g'(v)) and
the critical point is its maximum. The binodal (Maxwell construction) is tabulated on a T grid.
Electrons are not part of this EOS (two-temperature model, lipsim.source.ttm).
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy.optimize import brentq, minimize_scalar

from lipsim import params

KB = 1.380649e-23
EV = 1.602176634e-19
AMU = 1.66053906660e-27


@dataclass
class EOSInputs:
    m: float          # mean atomic mass, kg
    rho0: float       # kg/m3
    Ecoh: float       # J per atom
    B0: float         # Pa
    gamma0: float
    Lf: float         # J/kg
    T_sol: float      # K
    T_liq: float      # K
    Tc_target: float  # K
    Tb_ref: float     # K, measured 1-bar boiling point, for comparison only

    @classmethod
    def from_registry(cls, member: str) -> "EOSInputs":
        member = member.upper()
        tc = params.get("psTi_eos_L" if member == "L" else "psTi_eos_H")["Tc_K"]
        melt = params.get("psTi_melting")
        return cls(m=params.get("psTi_mean_atomic_mass") * AMU, rho0=params.get("psTi_rho_solid_293"),
                   Ecoh=params.get("psTi_Ecoh") * EV, B0=params.get("psTi_B0"), gamma0=params.get("psTi_gamma0"),
                   Lf=params.get("psTi_Lf"), T_sol=melt["solidus_K"], T_liq=melt["liquidus_K"], Tc_target=float(tc),
                   Tb_ref=float(params.get("psTi_Tb_1bar")))


class LatticeEOS:
    def __init__(self, inp: EOSInputs, kappa: float | None = None, q: float | None = None, n_T: int = 500):
        self.inp = inp
        self.diag = {"two_phase_calls": 0, "two_phase_multiroot": 0, "two_phase_max_rel_eres": 0.0, "T_floor_hits": 0}
        self.m = inp.m
        self.v0 = inp.m / inp.rho0          # reference volume of the thermal term: the 293 K density
        self.T_ref = 293.15
        self.c = 3 * inp.gamma0 - 1
        self.cv_atom = 3 * KB
        self.q = 1.0 if q is None else q  # A2: fixed form; the boiling point is a prediction, not an anchor
        # The cold-curve minimum r0 sits slightly below the 293 K volume so that p(rho0, 293 K) = 0 (no initial stress).
        self._set_r0(self.v0)
        self.kappa = 0.3 if kappa is None else kappa
        for _ in range(4):
            if kappa is None:
                self._fit_kappa(inp.Tc_target)
            self._solve_r0()
        self.Tc, self.vc = self.critical_point()
        self.pc = float(self.p_vT(self.vc, self.Tc))
        self._build_binodal(n_T)

    # ------------------------------------------------------------------ cold curve
    def _set_r0(self, vc0):
        self.vcold0 = vc0
        self.r0 = (3 * vc0 / (4 * np.pi)) ** (1 / 3)
        self.ell = np.sqrt(self.inp.Ecoh / (12 * np.pi * self.inp.B0 * self.r0))

    def _solve_r0(self):
        def f(x):
            self._set_r0(self.v0 * x)
            return self.p_vT(self.v0, self.T_ref)
        x = brentq(f, 0.95, 1.0, xtol=1e-14)
        self._set_r0(self.v0 * x)

    def _A(self, a):
        k = self.kappa
        ap = np.maximum(a, 0.0)
        if k >= 0:  # A2: softened tail
            s = np.sqrt(1 + k * ap)
            A = np.where(a > 0, a / s, a)
            A1 = np.where(a > 0, (1 + 0.5 * k * ap) / s**3, 1.0)
            A2 = np.where(a > 0, -(k / 4) * (4 + k * ap) / s**5, 0.0)
        else:       # A4.1: stiffened tail, A = a sqrt(1 + |k| a); E_coh and B0 unchanged
            kk = -k
            s = np.sqrt(1 + kk * ap)
            A = np.where(a > 0, a * s, a)
            A1 = np.where(a > 0, (2 + 3 * kk * ap) / (2 * s), 1.0)
            A2 = np.where(a > 0, kk * (4 + 3 * kk * ap) / (4 * s**3), 0.0)
        return A, A1, A2

    def _r(self, v):
        return (3 * v / (4 * np.pi)) ** (1 / 3)

    def phi_c(self, v):
        a = (self._r(v) - self.r0) / self.ell
        A, _, _ = self._A(a)
        return self.inp.Ecoh * (1 - (1 + A + 0.05 * A**3) * np.exp(-A))

    def phi_c_v(self, v):
        r = self._r(v)
        a = (r - self.r0) / self.ell
        A, A1, _ = self._A(a)
        F1 = (A - 0.15 * A**2 + 0.05 * A**3) * np.exp(-A)
        return self.inp.Ecoh / self.ell * F1 * A1 / (4 * np.pi * r * r)

    def phi_c_vv(self, v):
        r = self._r(v)
        a = (r - self.r0) / self.ell
        A, A1, A2 = self._A(a)
        F1 = (A - 0.15 * A**2 + 0.05 * A**3) * np.exp(-A)
        F2 = (1 - 1.3 * A + 0.3 * A**2 - 0.05 * A**3) * np.exp(-A)
        E = self.inp.Ecoh
        d1 = E / self.ell * F1 * A1
        d2 = E / self.ell**2 * (F2 * A1**2 + F1 * A2)
        rv = 1 / (4 * np.pi * r * r)
        rvv = -2 / (16 * np.pi**2 * r**5)
        return d2 * rv**2 + d1 * rvv

    # ------------------------------------------------------------------ thermal part
    def g(self, v):
        return (1 + self.c * (self.v0 / v) ** self.q) / v

    def g_v(self, v):
        return -1 / v**2 - (1 + self.q) * self.c * (self.v0 / v) ** self.q / v**2

    def Phi(self, v):
        return np.log(v / self.v0) + self.c / self.q * (1 - (self.v0 / v) ** self.q)

    def p_vT(self, v, T):
        return -self.phi_c_v(v) + KB * T * self.g(v)

    def dpdv_T(self, v, T):
        return -self.phi_c_vv(v) + KB * T * self.g_v(v)

    def T_spin(self, v):
        """Spinodal temperature: (dp/dv)_T = 0. Returns -inf where the cold curve is still convex."""
        num = self.phi_c_vv(v)
        return np.where(num < 0, num / (KB * self.g_v(v)), -np.inf)

    def critical_point(self):
        x = np.linspace(0.0, 8.0, 8001)  # log(v/v0)
        Ts = self.T_spin(self.v0 * np.exp(x))
        i = int(np.clip(np.argmax(Ts), 1, len(x) - 2))
        res = minimize_scalar(lambda y: -self.T_spin(self.v0 * np.exp(y)), bounds=(x[i - 1], x[i + 1]), method="bounded",
                              options={"xatol": 1e-12})
        return float(-res.fun), float(self.v0 * np.exp(res.x))

    def _fit_kappa(self, Tc):
        def f(k):
            self.kappa = k
            return self.critical_point()[0] - Tc
        self.kappa = brentq(f, 0.0, 20.0, xtol=1e-10)
        return self.kappa

    def _Tb(self):
        # 1-bar boiling point: bisection on ln p_sat(T) = ln(1 bar)
        Tc = self.critical_point()[0]
        return brentq(lambda T: np.log(self.maxwell(T)[0] / 101325.0), 1000.0, 0.9 * Tc, xtol=0.01)

    # ------------------------------------------------------------------ caloric (per mass)
    def e_th(self, T):
        inp = self.inp
        ramp = np.clip((T - inp.T_sol) / (inp.T_liq - inp.T_sol), 0.0, 1.0)
        return self.cv_atom / self.m * T + inp.Lf * ramp

    def cv_mass(self, T):
        inp = self.inp
        inramp = (T > inp.T_sol) & (T < inp.T_liq)
        return self.cv_atom / self.m + np.where(inramp, inp.Lf / (inp.T_liq - inp.T_sol), 0.0)

    def cv_mass_rT(self, rho, T):
        return self.cv_mass(T)

    def T_of_eth(self, eth):
        inp = self.inp
        cv = self.cv_atom / self.m
        e1 = cv * inp.T_sol
        e2 = cv * inp.T_liq + inp.Lf
        T = np.where(eth <= e1, eth / cv,
                     np.where(eth >= e2, (eth - inp.Lf) / cv,
                              inp.T_sol + (eth - e1) / (e2 - e1) * (inp.T_liq - inp.T_sol)))
        return np.maximum(T, 1.0)

    def e_vT(self, v, T):
        return self.phi_c(v) / self.m + self.e_th(T)

    # ------------------------------------------------------------------ binodal
    def _root_v(self, T, ps, lo, hi):
        x = brentq(lambda y: self.p_vT(self.v0 * np.exp(y), T) - ps, np.log(lo / self.v0), np.log(hi / self.v0),
                   xtol=1e-14, rtol=1e-14, maxiter=500)
        return self.v0 * np.exp(x)

    def spinodal_volumes(self, T):
        """Liquid and vapour spinodal volumes at T < Tc: the two roots of T_spin(v) = T on either side of v_c
        (review #1, item 1: solved, not sampled)."""
        if not T < self.Tc:
            raise ValueError(f"no spinodal at T={T} >= Tc={self.Tc}")
        xc = np.log(self.vc / self.v0)
        f = lambda x: self.T_spin(self.v0 * np.exp(x)) - T
        # liquid side: T_spin rises from -inf (convex cold curve) to Tc at xc
        x = np.linspace(0.0, xc, 2001)
        fx = f(x)
        j = np.where((fx[:-1] < 0) & (fx[1:] >= 0))[0]
        if len(j) == 0:
            raise RuntimeError(f"liquid spinodal not bracketed at T={T}")
        xl = brentq(f, x[j[-1]], x[j[-1] + 1], xtol=1e-14)
        # vapour side: T_spin falls from Tc toward 0 as v -> inf
        hi = xc + 1.0
        while f(hi) > 0:
            hi += 2.0
            if hi > 200:
                raise RuntimeError(f"vapour spinodal not bracketed at T={T}")
        xg = brentq(f, xc, hi, xtol=1e-14)
        return self.v0 * np.exp(xl), self.v0 * np.exp(xg)

    def maxwell(self, T):
        """Saturation pressure and coexisting volumes at T < Tc."""
        vsl, vsg = self.spinodal_volumes(T)
        pmin, pmax = float(self.p_vT(vsl, T)), float(self.p_vT(vsg, T))
        vlo = self.v0 * 0.5

        def dg(lps):
            ps = np.exp(lps)
            vl = self._root_v(T, ps, vlo, vsl)
            vg = self._root_v(T, ps, vsg, max(vsg * 10, 50 * KB * T / ps))
            gl = self.phi_c(vl) - KB * T * self.Phi(vl) + ps * vl
            gg = self.phi_c(vg) - KB * T * self.Phi(vg) + ps * vg
            return (gl - gg) / EV, vl, vg

        floor = np.log(1e-250)
        lo = np.log(pmin * (1 + 1e-12)) if pmin > 0 else floor
        hi = np.log(pmax * (1 - 1e-12))
        if not dg(hi)[0] < 0:
            raise RuntimeError(f"Maxwell: liquid not favoured at the vapour spinodal, T={T}")
        a, b = hi, hi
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
        # cluster points toward Tc
        s = np.linspace(0, 1, n_T)
        T = T_lo + (self.Tc - T_lo) * (1 - (1 - s) ** 2) * 0.9995
        ps, vl, vg = np.empty(n_T), np.empty(n_T), np.empty(n_T)
        for i, t in enumerate(T):
            ps[i], vl[i], vg[i] = self.maxwell(t)
        self.bin_T, self.bin_lnp, self.bin_vl, self.bin_lnvg = T, np.log(ps), vl, np.log(vg)
        self.bin_phil = self.phi_c(vl)
        self.bin_phig = self.phi_c(vg)

    def binodal(self, T):
        T = np.asarray(T, float)
        lnp = np.interp(T, self.bin_T, self.bin_lnp)
        vl = np.interp(T, self.bin_T, self.bin_vl)
        vg = np.exp(np.interp(T, self.bin_T, self.bin_lnvg))
        return np.exp(lnp), vl, vg

    # ------------------------------------------------------------------ hydro interface (per mass, SI)
    def single_phase(self, rho, e):
        v = self.m / rho
        eth = e - self.phi_c(v) / self.m
        T = self.T_of_eth(eth)
        p = self.p_vT(v, T)
        return T, p

    def cs2_single(self, rho, T):
        v = self.m / rho
        cv = self.cv_mass(T)
        a = -(v * v / self.m) * self.dpdv_T(v, T)
        b = T * (KB * self.g(v)) ** 2 * v * v / (self.m**2 * cv)
        return a + b

    def inside_spinodal(self, rho, T):
        v = self.m / rho
        return (T < self.Tc) & (T < self.T_spin(v))

    def two_phase(self, rho, e):
        """Equilibrium state of a fragmented cell at (rho, e). Returns T, p, x_vap, is_two_phase.
        Two-phase when v_l(T) < v < v_g(T) and T < Tc at the solution; otherwise single phase."""
        rho = np.atleast_1d(np.asarray(rho, float))
        e = np.atleast_1d(np.asarray(e, float))
        v = self.m / rho
        Tg = self.bin_T[None, :]
        vl = self.bin_vl[None, :]
        vg = np.exp(self.bin_lnvg)[None, :]
        V = v[:, None]
        x = np.clip((V - vl) / (vg - vl), 0.0, 1.0)
        inside = (V > vl) & (V < vg)
        phi_state = np.where(inside, (1 - x) * self.bin_phil[None, :] + x * self.bin_phig[None, :], self.phi_c(V))
        h = self.e_th(Tg) + phi_state / self.m - e[:, None]
        cross = (h[:, :-1] <= 0) & (h[:, 1:] > 0)
        has = cross.any(axis=1)
        self.diag["two_phase_calls"] += len(v)
        self.diag["two_phase_multiroot"] += int(np.sum(cross.sum(axis=1) > 1))
        k = np.argmax(cross, axis=1)
        rows = np.arange(len(v))
        # refine inside the bracketing table interval by bisection on the interpolated binodal (review #1, item 4)
        a = self.bin_T[k].copy()
        b = self.bin_T[k + 1].copy()

        def hfun(t):
            _, vl_, vg_ = self.binodal(t)
            x_ = np.clip((v - vl_) / (vg_ - vl_), 0.0, 1.0)
            ins = (v > vl_) & (v < vg_)
            ph = np.where(ins, (1 - x_) * self.phi_c(vl_) + x_ * self.phi_c(vg_), self.phi_c(v))
            return self.e_th(t) + ph / self.m - e

        for _ in range(40):
            mid = 0.5 * (a + b)
            hm = hfun(mid)
            a = np.where(hm <= 0, mid, a)
            b = np.where(hm <= 0, b, mid)
        t = 0.5 * (a + b)
        ps, vli, vgi = self.binodal(t)
        two = has & (vli < v) & (v < vgi)
        if np.any(two):  # back-substitution residual of the lever-rule energy (review #1, item 4)
            xx = (v - vli) / (vgi - vli)
            erec = self.e_th(t) + ((1 - xx) * self.phi_c(vli) + xx * self.phi_c(vgi)) / self.m
            res = np.abs(erec - e)[two] / np.maximum(np.abs(e[two]), 1.0)
            self.diag["two_phase_max_rel_eres"] = max(self.diag["two_phase_max_rel_eres"], float(res.max()))
        Ts, psing = self.single_phase(rho, e)
        T = np.where(two, t, Ts)
        p = np.where(two, ps, psing)
        xv = np.where(two, (v - vli) / (vgi - vli), np.where(has & (v >= vgi), 1.0, 0.0))
        return T, p, xv, two

    def summary(self) -> dict:
        # 1-bar boiling point and vaporisation enthalpy (predictions, PREREG A2)
        lnp = self.bin_lnp
        Tb = float(np.interp(np.log(101325.0), lnp, self.bin_T))
        ps, vl, vg = self.maxwell(Tb)
        dH = (self.phi_c(vg) - self.phi_c(vl) + ps * (vg - vl)) / EV
        return {"q": self.q, "kappa": self.kappa, "Tc_K": self.Tc, "rho_c": self.m / self.vc, "Pc_GPa": self.pc / 1e9,
                "Zc": self.pc * self.vc / (KB * self.Tc), "Tb_1bar_K": Tb, "rho_l_Tb": self.m / vl, "dHvap_eV": float(dH),
                "p_spinodal_GPa_300K": float(self.maxwell_pmin(300.0)) / 1e9}

    def maxwell_pmin(self, T):
        V = self.v0 * np.exp(np.linspace(0, 2, 20001))
        return self.p_vT(V, T).min()


_CACHE: dict = {}


def get_eos(member: str) -> LatticeEOS:
    member = member.upper()
    if member not in _CACHE:
        _CACHE[member] = LatticeEOS(EOSInputs.from_registry(member))
    return _CACHE[member]
