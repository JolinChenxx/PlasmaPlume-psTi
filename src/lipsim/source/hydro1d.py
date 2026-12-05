"""1D Lagrangian two-temperature hydrodynamics of the target (P1 source model, PREREG_psTi §2 and A2).

Geometry: z is depth into the target (z > 0 is material, the free surface is node 0 at z = 0 initially). One radial
ring per run; the laser fluence of that ring is the input.

Per step (operator split):
1. hydro: staggered leapfrog. Node velocities from total pressure p_l + p_e + q; the PdV work goes to the lattice
   (p_l + q) and to the electrons (p_e). Free surface at p_amb; bottom node fixed (rigid, far below).
2. electrons: implicit electron conduction + electron-lattice coupling (lattice temperature eliminated per cell),
   laser deposited into the electrons: v1 Beer-Lambert in the mass coordinate with cold optics (A2 §5), or v2 evolving
   Drude response + transfer matrix (A3, lipsim.source.optics).
   Energies are updated from the solved fluxes, so the step conserves energy exactly; T_e is recovered from eps_e.
3. EOS: single-phase cells are tested against the spinodal; a cell that reaches it is fragmented irreversibly and is
   evaluated with the Maxwell two-phase EOS from then on (A2 §3).

Removal (A2 §4, A2.1): depth = initial depth of the bottom of the deepest cell that is, at t_h, fragmented and two-phase,
or on the vapour side of the critical density (rho < rho_c).
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
from scipy.linalg import solve_banded
from scipy.special import erf

from lipsim import params
from lipsim.source.eos import KB, LatticeEOS, get_eos
from lipsim.source.optics import DrudeOptics
from lipsim.source.ttm import TTMMaterial


@dataclass
class RunConfig:
    F0: float                      # peak fluence of the ring, J/m^2
    wavelength: float = 1030e-9
    n_opt: float = 3.50
    k_opt: float = 3.99
    tau_fwhm: float = 10e-12
    t_start: float = -30e-12
    t_end: float = 0.5e-9
    eos_member: str = "L"
    eos_form: str = "A2"           # "A2": linear-thermal EOS (pre-registered); "A4": Cowan ion model (post-G1, route B)
    ttm_member: str = "TiAlV"
    dz0: float = 1e-9              # surface cell
    growth: float = 1.02
    dz_max: float = 20e-9
    depth: float = 6e-6
    p_amb: float = 101325.0
    cfl: float = 0.3
    q_lin: float = 0.3
    q_quad: float = 1.5
    dt_pulse: float = 0.05e-12     # max dt while the pulse is on
    max_steps: int = 2_000_000
    snapshots: tuple = ()
    hydro: bool = True             # False: frozen lattice (pure TTM check)
    optics: str = "v1"             # "v1": cold Beer-Lambert (A2 §5); "v2": evolving Drude + transfer matrix (A3)
    extra: dict = field(default_factory=dict)

    @property
    def R(self):
        n, k = self.n_opt, self.k_opt
        return ((n - 1) ** 2 + k**2) / ((n + 1) ** 2 + k**2)

    @property
    def alpha(self):
        return 4 * np.pi * self.k_opt / self.wavelength


def make_grid(cfg: RunConfig):
    dz = []
    z = 0.0
    d = cfg.dz0
    while z < cfg.depth:
        dz.append(d)
        z += d
        d = min(d * cfg.growth, cfg.dz_max)
    return np.array(dz)


class Target1D:
    def __init__(self, cfg: RunConfig, eos: LatticeEOS | None = None, mat: TTMMaterial | None = None):
        self.cfg = cfg
        if eos is None:
            if cfg.eos_form == "A4":
                from lipsim.source.eos_cowan import get_cowan_eos
                eos = get_cowan_eos(cfg.eos_member)
            else:
                eos = get_eos(cfg.eos_member)
        self.eos = eos
        self.mat = mat or TTMMaterial(cfg.ttm_member)
        rho0 = self.eos.inp.rho0
        self.opt = None
        if cfg.optics == "v2":
            self.opt = DrudeOptics(cfg.n_opt, cfg.k_opt, cfg.wavelength, rho0, self.eos.m,
                                   float(params.get("psTi_Z_valence")), self.eos.m / self.eos.vc)
        self.R_hist = []
        dz = make_grid(cfg)
        self.N = len(dz)
        self.dm = rho0 * dz                                   # kg/m^2 per cell
        self.z = np.concatenate([[0.0], np.cumsum(dz)])       # node positions
        self.z0 = self.z.copy()                               # initial (Lagrangian label)
        self.u = np.zeros(self.N + 1)
        self.mnode = np.zeros(self.N + 1)
        self.mnode[:-1] += 0.5 * self.dm
        self.mnode[1:] += 0.5 * self.dm
        self.mu_top = np.concatenate([[0.0], np.cumsum(self.dm)[:-1]])   # mass column above each cell
        T0 = 293.15
        self.rho = np.full(self.N, rho0)
        self.el = self.eos.e_vT(self.eos.m / self.rho, np.full(self.N, T0))
        self.Tl = np.full(self.N, T0)
        self.Te = np.full(self.N, T0)
        self.ee = self.mat.eps(self.Te)
        self._eps_1K = float(self.mat.eps(np.array([1.0]))[0])
        self.frag = np.zeros(self.N, bool)
        self.two = np.zeros(self.N, bool)
        self.xvap = np.zeros(self.N)
        self.pl = np.zeros(self.N)
        self.q = np.zeros(self.N)
        self.t = cfg.t_start
        self.dt = 1e-16
        self.E_laser = 0.0
        self.E_amb_work = 0.0
        self.Tl_max = self.Tl.copy()
        self.e_peak = np.full(self.N, -np.inf)  # source A (PREREG A5): max specific internal energy (lattice + electrons)
        self.rho_at_peak = np.full(self.N, rho0)
        self.p_min = np.zeros(self.N)          # diagnostic only: most tensile lattice pressure seen by each cell
        self.T_at_pmin = np.full(self.N, T0)
        self._eos_update()
        self.E0 = self.total_energy()
        self.history = []

    # ------------------------------------------------------------------ helpers
    def total_energy(self):
        ke = 0.5 * np.sum(self.mnode * self.u**2)
        return ke + np.sum(self.dm * (self.el + self.ee))

    def _eos_update(self):
        eos = self.eos
        T, p = eos.single_phase(self.rho, self.el)
        # review #1 item 6 / #2 item 3: count genuine 1 K floor hits (single-phase cells only; energy is never altered)
        eth = self.el - eos.phi_c(eos.m / self.rho) / eos.m
        eos.diag["T_floor_hits"] += int(np.sum((~self.frag) & (eth < eos.cv_atom / eos.m)))
        self.diag_e_floor = getattr(self, "diag_e_floor", 0) + int(np.sum(self.ee < self._eps_1K))
        newfrag = (~self.frag) & eos.inside_spinodal(self.rho, T)
        if newfrag.any():
            if not hasattr(self, "t_frag"):
                self.t_frag = np.full(self.N, np.nan)
            self.t_frag[newfrag] = self.t
        self.frag |= newfrag
        two = np.zeros(self.N, bool)
        x = np.zeros(self.N)
        if self.frag.any():
            i = np.where(self.frag)[0]
            T2, p2, x2, t2 = eos.two_phase(self.rho[i], self.el[i])
            T[i], p[i], x[i], two[i] = T2, p2, x2, t2
        self.Tl, self.pl, self.two, self.xvap = T, p, two, x
        self.Tl_max = np.maximum(self.Tl_max, T)
        if hasattr(self, "e_peak"):
            etot = self.el + self.ee
            up = etot > self.e_peak
            self.e_peak = np.where(up, etot, self.e_peak)
            self.rho_at_peak = np.where(up, self.rho, self.rho_at_peak)
        if hasattr(self, "p_min"):
            lower = p < self.p_min
            self.p_min = np.where(lower, p, self.p_min)
            self.T_at_pmin = np.where(lower, T, self.T_at_pmin)

    def _state(self, rho, el):
        """Lattice T and p at (rho, el) under the current fragmentation flags, without changing any state."""
        eos = self.eos
        T, p = eos.single_phase(rho, el)
        if self.frag.any():
            i = np.where(self.frag)[0]
            T2, p2, _, _ = eos.two_phase(rho[i], el[i])
            T[i], p[i] = T2, p2
        return T, p

    def _cs2(self):
        eos = self.eos
        cs2 = np.where(self.two, 5.0 / 3.0 * np.maximum(self.pl, 0) / self.rho + KB * self.Tl / eos.m,
                       eos.cs2_single(self.rho, self.Tl))
        pe = self.mat.p_e(self.Te, self.Tl, self.rho)
        cs2 = cs2 + (1 + self.mat.Gamma_e) * np.maximum(pe, 0) / self.rho
        return np.maximum(cs2, KB * self.Tl / eos.m)

    def laser_fluence_absorbed(self, t1, t2):
        cfg = self.cfg
        tg = cfg.tau_fwhm / (2 * np.sqrt(np.log(2)))
        frac = 0.5 * (erf(t2 / tg) - erf(t1 / tg))
        return (1 - cfg.R) * cfg.F0 * frac

    # ------------------------------------------------------------------ step
    def step(self):
        cfg, eos, mat = self.cfg, self.eos, self.mat
        N = self.N
        # ---- time step
        dz = np.diff(self.z)
        cs = np.sqrt(self._cs2())
        du = np.diff(self.u)
        dt = cfg.cfl * np.min(dz / (cs + np.abs(du) + 1e-30))
        if abs(self.t) < 3 * cfg.tau_fwhm:
            dt = min(dt, cfg.dt_pulse)
        dt = min(dt, 1.2 * self.dt, cfg.t_end - self.t)
        if dt < 1e-17:
            raise FloatingPointError(f"time step collapsed to {dt:.2e} s at t={self.t:.3e} (review #2 item 5)")
        self.dt = dt
        # ---- hydro
        pe = mat.p_e(self.Te, self.Tl, self.rho)
        if cfg.hydro:
            comp = du < 0
            self.q = np.where(comp, self.rho * (cfg.q_quad * du**2 + cfg.q_lin * cs * np.abs(du)), 0.0)
            P = self.pl + pe + self.q
            F = np.empty(N + 1)
            F[0] = cfg.p_amb - P[0]
            F[1:-1] = P[:-1] - P[1:]
            F[-1] = 0.0
            u_new = self.u + dt * F / self.mnode
            u_new[-1] = 0.0
            z_new = self.z + dt * u_new
            dz_new = np.diff(z_new)
            if np.any(dz_new <= 0):
                raise FloatingPointError(f"tangled mesh at t={self.t:.3e}")
            rho_new = self.dm / dz_new
            dv = 1 / rho_new - 1 / self.rho
            # predictor-corrector PdV work with time-centred pressures (second order in the energy update)
            el_p = self.el - (self.pl + self.q) * dv
            ee_p = self.ee - pe * dv
            Tl_p, pl_p = self._state(rho_new, el_p)
            pe_p = mat.p_e(mat.Te_of_eps(ee_p), Tl_p, rho_new)
            self.el = self.el - (0.5 * (self.pl + pl_p) + self.q) * dv
            self.ee = self.ee - 0.5 * (pe + pe_p) * dv
            self.E_amb_work += cfg.p_amb * (z_new[0] - self.z[0])  # work done on the target by the ambient (force +z)
            self.u, self.z, self.rho = u_new, z_new, rho_new
            self.Te = mat.Te_of_eps(self.ee)
            self._eos_update()
        # ---- laser + electron conduction + coupling (implicit, energy-conserving update)
        dz = np.diff(self.z)
        if self.opt is None:
            Eabs = self.laser_fluence_absorbed(self.t, self.t + dt)
            a = cfg.alpha / eos.inp.rho0                      # absorption per unit mass column
            dep = Eabs * (np.exp(-a * self.mu_top) - np.exp(-a * (self.mu_top + self.dm)))   # J/m^2 per cell
        else:
            Einc = self.laser_fluence_absorbed(self.t, self.t + dt) / (1 - cfg.R)   # incident fluence in this step
            if Einc > 1e-12 * cfg.F0:
                f, R = self.opt.absorption(dz, self.rho, self.Te)
                dep = Einc * f
                self.R_hist.append((self.t, R))
            else:
                dep = np.zeros(N)
            Eabs = float(dep.sum())
        self.E_laser += Eabs
        Ce = mat.Ce(self.Te, self.rho)
        G = mat.G(self.Te, self.rho)
        k = mat.kappa(self.Te, self.Tl, self.rho)
        cl = self.rho * eos.cv_mass_rT(self.rho, self.Tl)   # lattice heat capacity per volume
        Geff = G * (cl / dt) / (cl / dt + G)
        # interface conductances (W/m^2/K)
        K = 1.0 / (0.5 * dz[:-1] / k[:-1] + 0.5 * dz[1:] / k[1:])
        # tridiagonal: (Ce dz/dt + Geff dz) Te* - sum K (Te*_nb - Te*) = Ce dz/dt Te + Geff dz Tl + dep/dt
        diag = Ce * dz / dt + Geff * dz
        diag[:-1] += K
        diag[1:] += K
        ab = np.zeros((3, N))
        ab[0, 1:] = -K
        ab[1] = diag
        ab[2, :-1] = -K
        rhs = Ce * dz / dt * self.Te + Geff * dz * self.Tl + dep / dt
        Tes = solve_banded((1, 1), ab, rhs)
        flux = K * (Tes[1:] - Tes[:-1])                     # W/m^2 from cell i+1 into cell i
        net = np.zeros(N)
        net[:-1] += flux
        net[1:] -= flux
        Q = Geff * (Tes - self.Tl) * dz * dt                # J/m^2 to the lattice
        self.ee = self.ee + (net * dt + dep - Q) / self.dm
        self.el = self.el + Q / self.dm
        self.Te = mat.Te_of_eps(self.ee)
        self._eos_update()
        self.t += dt

    # ------------------------------------------------------------------ run
    def run(self, verbose=False):
        cfg = self.cfg
        snaps = sorted(cfg.snapshots)
        out = {}
        n = 0
        while self.t < cfg.t_end - 1e-18 and n < cfg.max_steps:
            self.step()
            n += 1
            while snaps and self.t >= snaps[0]:
                out[snaps.pop(0)] = self.snapshot()
            if verbose and n % 2000 == 0:
                print(f"step {n} t={self.t*1e12:.2f} ps dt={self.dt*1e15:.2f} fs Te_max={self.Te.max():.0f} "
                      f"Tl_max={self.Tl.max():.0f} frag={self.frag.sum()} closure={self.closure():.2e}")
        self.nsteps = n
        return out

    def closure(self):
        """(E_now - E0 - E_laser - ambient work) / max(E_laser, tiny)."""
        return (self.total_energy() - self.E0 - self.E_laser - self.E_amb_work) / max(self.E_laser, 1e-30)

    def removed_mask(self):
        """A2 §3-4: fragmented two-phase cells, plus every cell on the vapour side of the critical density (single-phase
        gas, metastable supersaturated vapour, or supercritical with rho < rho_c), which has binodal quality 1."""
        eos = self.eos
        return (self.frag & self.two) | (self.rho < eos.m / eos.vc)

    def ablation_depth(self):
        rm = self.removed_mask()
        if not rm.any():
            return 0.0
        i = np.where(rm)[0].max()
        return float(self.z0[i + 1])

    def partition(self):
        """Removed mass split by binodal vapour quality (A2 §3; supercritical rho<rho_c and gas count as vapour)."""
        rm = self.removed_mask()
        i_max = np.where(rm)[0].max() + 1 if rm.any() else 0
        sel = np.arange(self.N) < i_max
        eos = self.eos
        vapq = np.where(self.two, self.xvap, np.where(rm, 1.0, 0.0))
        m_tot = float(np.sum(self.dm[sel]))
        m_vap = float(np.sum(self.dm[sel] * vapq[sel]))
        return {"m_removed": m_tot, "m_vapour": m_vap, "m_condensed": m_tot - m_vap}

    def snapshot(self):
        return {"t": self.t, "z": self.z.copy(), "z0": self.z0.copy(), "u": self.u.copy(), "rho": self.rho.copy(),
                "Tl": self.Tl.copy(), "Te": self.Te.copy(), "p": self.pl.copy(), "frag": self.frag.copy(),
                "two": self.two.copy(), "xvap": self.xvap.copy()}
