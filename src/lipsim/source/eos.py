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
        s = np.sqrt(1 + k * ap)
        A = np.where(a > 0, a / s, a)
        A1 = np.where(a > 0, (1 + 0.5 * k * ap) / s**3, 1.0)
        A2 = np.where(a > 0, -(k / 4) * (4 + k * ap) / s**5, 0.0)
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

    def maxwell(self, T):
        """Saturation pressure and coexisting volumes at T < Tc."""
        V = self.v0 * np.exp(np.linspace(-0.05, np.log(1e4), 60000))
        P = self.p_vT(V, T)
        idx = np.where(np.diff(P) > 0)[0]
        i1, i2 = idx[0], idx[-1] + 1
        pmin, pmax = P[i1], P[i2]

        def dg(lps):
            ps = np.exp(lps)
            vl = self._root_v(T, ps, V[0], V[i1])
            vg = self._root_v(T, ps, V[i2], max(V[-1], 50 * KB * T / ps))
            gl = self.phi_c(vl) - KB * T * self.Phi(vl) + ps * vl
            gg = self.phi_c(vg) - KB * T * self.Phi(vg) + ps * vg
            return (gl - gg) / EV, vl, vg

        lo = np.log(pmin * (1 + 1e-9)) if pmin > 0 else np.log(1e-300)
        hi = np.log(pmax * (1 - 1e-9))
        # bracket from above: dg(hi) < 0 (liquid favoured at high p); scan down
        a = hi
        b = hi
        for _ in range(200):
            b = a - 2.0
            if b < lo:
                b = lo
            if dg(b)[0] > 0:
                break
            a = b
        lps = brentq(lambda x: dg(x)[0], b, a, xtol=1e-12)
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
        T = self.T_of_eth(e - self.phi_c(v) / self.m)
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
        T = np.empty_like(v)
        p = np.empty_like(v)
        xv = np.zeros_like(v)
        two = np.zeros(v.shape, bool)
        for i in range(len(v)):
            hi = h[i]
            k = np.where((hi[:-1] <= 0) & (hi[1:] > 0))[0]
            if len(k) == 0:
                T[i], p[i] = self.single_phase(rho[i], e[i])
                continue
            k = k[0]
            w = -hi[k] / (hi[k + 1] - hi[k])
            t = self.bin_T[k] + w * (self.bin_T[k + 1] - self.bin_T[k])
            ps, vli, vgi = self.binodal(t)
            if vli < v[i] < vgi:
                T[i], p[i] = t, ps
                xv[i] = (v[i] - vli) / (vgi - vli)
                two[i] = True
            else:
                T[i], p[i] = self.single_phase(rho[i], e[i])
                xv[i] = 1.0 if v[i] >= vgi else 0.0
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
