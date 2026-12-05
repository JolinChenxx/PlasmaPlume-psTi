"""v2 optics of the source model (PREREG_psTi amendment A3): evolving Drude response + transfer-matrix (Helmholtz) solution.

- Drude: eps = 1 - wp^2 / (w (w + i nu)). wp0 and nu0 are fixed by the registered cold (n, k) at the run wavelength, so the
  cold limit reproduces R and the optical depth exactly.
- wp^2 scales with rho / rho0 (fixed valence electrons per atom) in condensed and two-phase cells (mean density).
- nu = nu0 + (k_B T_e)^2 / (hbar E_F): alloy/impurity scattering (constant, it dominates the Ti6Al4V resistivity) plus
  Fermi-liquid electron-electron scattering. E_F is the free-electron Fermi energy for Z valence electrons per atom.
- Vapour-side cells (rho < rho_c) are transparent (eps = 1): gas-phase absorption is excluded (review_ps_ti §1).
- Normal incidence; the field is solved with characteristic matrices through the Lagrangian cells; the deposition per
  cell is the drop of the Poynting flux across it. Below the depth where the cumulative optical thickness exceeds
  tau_cut, the remaining flux is deposited by Beer-Lambert with the local absorption coefficient.
"""
from __future__ import annotations

import numpy as np

HBAR = 1.054571817e-34
C = 299792458.0
KB = 1.380649e-23
ME = 9.1093837015e-31
E0 = 8.8541878128e-12
QE = 1.602176634e-19


def drude_from_nk(n, k, wavelength):
    """Return (wp^2, nu) of the Drude function that reproduces eps = (n + i k)^2 at the given wavelength."""
    w = 2 * np.pi * C / wavelength
    er = n * n - k * k
    ei = 2 * n * k
    X = 1 - er                    # wp^2 / (w^2 + nu^2)
    if X <= 0:
        raise ValueError("eps_r >= 1: not a Drude metal at this wavelength")
    nu = ei / X * w
    wp2 = X * (w * w + nu * nu)
    return wp2, nu


def fermi_energy(n_atoms, Z):
    ne = Z * n_atoms
    return HBAR**2 * (3 * np.pi**2 * ne) ** (2 / 3) / (2 * ME)


class DrudeOptics:
    def __init__(self, n_cold, k_cold, wavelength, rho0, m_atom, Z_valence, rho_c, tau_cut=40.0):
        self.w = 2 * np.pi * C / wavelength
        self.k0 = 2 * np.pi / wavelength
        self.wp2_0, nu_fit = drude_from_nk(n_cold, k_cold, wavelength)
        self.rho0 = rho0
        self.EF = fermi_energy(rho0 / m_atom, Z_valence)
        self.T_cold = 293.15
        self.nu0 = nu_fit - (KB * self.T_cold) ** 2 / (HBAR * self.EF)   # exact cold (n, k) at 293 K
        self.rho_c = rho_c
        self.tau_cut = tau_cut

    def eps(self, rho, Te):
        nu = self.nu0 + (KB * Te) ** 2 / (HBAR * self.EF)
        wp2 = self.wp2_0 * rho / self.rho0
        e = 1 - wp2 / (self.w * (self.w + 1j * nu))
        return np.where(rho < self.rho_c, 1.0 + 0j, e)

    def index(self, rho, Te):
        n = np.sqrt(self.eps(rho, Te).astype(complex))
        return np.where(n.imag < 0, -n, n)

    def absorption(self, dz, rho, Te):
        """Fraction of the incident intensity absorbed in each cell (top cell first), and the reflectance."""
        N = len(dz)
        nidx = self.index(rho, Te)
        tau = np.cumsum(2 * self.k0 * nidx.imag * dz)
        jcut = int(np.searchsorted(tau, self.tau_cut))
        jcut = min(max(jcut, 1), N - 1)
        # substrate = cell jcut (semi-infinite, index of that cell); layers 0..jcut-1
        ns = nidx[jcut]
        E = 1.0 + 0j
        H = ns * E
        S = np.empty(jcut + 1)           # Poynting flux (arbitrary units) at the top of each layer, S[jcut] = into substrate
        S[jcut] = 0.5 * np.real(E * np.conj(H))
        for j in range(jcut - 1, -1, -1):
            nj = nidx[j]
            d = self.k0 * nj * dz[j]
            c, s = np.cos(d), np.sin(d)
            E, H = c * E - 1j * s / nj * H, -1j * nj * s * E + c * H
            S[j] = 0.5 * np.real(E * np.conj(H))
        Einc = 0.5 * (E + H)             # vacuum above (n = 1)
        Eref = 0.5 * (E - H)
        Iinc = 0.5 * abs(Einc) ** 2
        R = abs(Eref) ** 2 / abs(Einc) ** 2
        f = np.zeros(N)
        f[:jcut] = (S[:-1] - S[1:]) / Iinc
        # remaining flux below the cut: Beer-Lambert with the local absorption coefficients
        rest = S[jcut] / Iinc
        a = 2 * self.k0 * nidx.imag[jcut:]
        tt = np.concatenate([[0.0], np.cumsum(a * dz[jcut:])])
        f[jcut:] = rest * (np.exp(-tt[:-1]) - np.exp(-tt[1:]))
        return f, R
