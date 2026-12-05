"""Rigorous coupled-wave analysis (RCWA) of a 1D periodic surface: absorptance of a LIPSS-covered metal (PREREG_psTi A6
work item 2). Normal incidence from air; TE (E parallel to the ripples) or TM (E perpendicular, i.e. along the grating
vector, with Li's Fourier factorisation rules). The surface profile is a staircase of binary layers. Scattering matrices
after Rumpf, PIER 2011 ("Improved formulation of scattering matrices for semi-analytical methods").

Conventions: fields ~ exp(-lambda k0 z) in each layer, lambda = -i kz with Im(kz) >= 0 (decaying / outgoing).
"""
from __future__ import annotations

import numpy as np


def _toeplitz(coef, M):
    n = 2 * M + 1
    idx = np.arange(n)
    return coef[(idx[:, None] - idx[None, :]) + 2 * M]


def _binary_harmonics(eps_in, eps_out, fill, M):
    """Fourier coefficients (orders -2M..2M) of eps(x) = eps_in on |x| <= fill*L/2 (centred), eps_out elsewhere."""
    m = np.arange(-2 * M, 2 * M + 1)
    c = np.where(m == 0, eps_out + (eps_in - eps_out) * fill,
                 (eps_in - eps_out) * np.sin(np.pi * m * fill) / (np.pi * np.where(m == 0, 1, m)))
    return c.astype(complex)


def _branch(lam):
    """lambda with Re > 0; for Re ~ 0 (lossless propagating), Im <= 0 (lambda = -i kz, kz > 0)."""
    lam = np.where(lam.real < 0, -lam, lam)
    flip = (np.abs(lam.real) < 1e-12 * np.maximum(1.0, np.abs(lam))) & (lam.imag > 0)
    return np.where(flip, -lam, lam)


def _homog(eps, kx, pol):
    lam = _branch(np.sqrt(kx**2 - eps + 0j))
    W = np.eye(len(kx), dtype=complex)
    V = np.diag(lam) if pol == "TE" else np.diag(lam / eps)
    return W, V, lam


def _layer(eps_in, eps_out, fill, kx, M, pol):
    Kx = np.diag(kx)
    I = np.eye(len(kx))
    E = _toeplitz(_binary_harmonics(eps_in, eps_out, fill, M), M)
    if pol == "TE":
        Om2 = Kx @ Kx - E
        q2, W = np.linalg.eig(Om2)
        lam = _branch(np.sqrt(q2 + 0j))
        V = W @ np.diag(lam)
    else:
        P = _toeplitz(_binary_harmonics(1 / eps_in, 1 / eps_out, fill, M), M)     # [1/eps] for E_x (inverse rule)
        Om2 = np.linalg.solve(P, Kx @ np.linalg.solve(E, Kx) - I)
        q2, W = np.linalg.eig(Om2)
        lam = _branch(np.sqrt(q2 + 0j))
        V = P @ W @ np.diag(lam)
    return W, V, lam


def _star(SA, SB):
    I = np.eye(SA[0].shape[0])
    D = SA[1] @ np.linalg.inv(I - SB[0] @ SA[3])
    F = SB[2] @ np.linalg.inv(I - SA[3] @ SB[0])
    return (SA[0] + D @ SB[0] @ SA[2], D @ SB[1], F @ SA[2], SB[3] + F @ SA[3] @ SB[1])


def reflectance(eps_sub, period, wavelength, layers, M=20, pol="TM", eps_sup=1.0):
    """layers: list of (thickness, eps_in, eps_out, fill) from the top (superstrate side) down.
    Returns (R_total, R_orders, A) where A = 1 - R for an absorbing semi-infinite substrate."""
    k0 = 2 * np.pi / wavelength
    m = np.arange(-M, M + 1)
    kx = (m * wavelength / period).astype(complex)           # normal incidence, normalised by k0
    n = len(kx)
    I = np.eye(n)
    W0, V0, _ = _homog(1.0, kx, pol)                          # gap medium
    Wr, Vr, lr = _homog(eps_sup, kx, pol)
    A = np.linalg.solve(W0, Wr) + np.linalg.solve(V0, Vr)
    B = np.linalg.solve(W0, Wr) - np.linalg.solve(V0, Vr)
    Ai = np.linalg.inv(A)
    S = (-Ai @ B, 2 * Ai, 0.5 * (A - B @ Ai @ B), B @ Ai)
    for (L, ein, eout, fill) in layers:
        W, V, lam = _layer(ein, eout, fill, kx, M, pol)
        Wi, Vi = np.linalg.inv(W), np.linalg.inv(V)
        A = Wi @ W0 + Vi @ V0
        B = Wi @ W0 - Vi @ V0
        X = np.diag(np.exp(-lam * k0 * L))
        Ai = np.linalg.inv(A)
        T = np.linalg.inv(A - X @ B @ Ai @ X @ B)
        S11 = T @ (X @ B @ Ai @ X @ A - B)
        S12 = T @ X @ (A - B @ Ai @ B)
        S = _star(S, (S11, S12, S12, S11))
    Wt, Vt, lt = _homog(eps_sub, kx, pol)
    A = np.linalg.solve(W0, Wt) + np.linalg.solve(V0, Vt)
    B = np.linalg.solve(W0, Wt) - np.linalg.solve(V0, Vt)
    Ai = np.linalg.inv(A)
    S = _star(S, (B @ Ai, 0.5 * (A - B @ Ai @ B), 2 * Ai, -Ai @ B))
    c_inc = np.zeros(n, complex)
    c_inc[M] = 1.0
    r = Wr @ (S[0] @ c_inc)
    kz_r = 1j * lr                                            # kz = i lambda
    if pol == "TE":
        Rm = np.real(kz_r / kz_r[M]) * np.abs(r) ** 2
    else:
        Rm = np.real((kz_r / eps_sup) / (kz_r[M] / eps_sup)) * np.abs(r) ** 2
    t = Wt @ (S[2] @ c_inc)
    kz_t = 1j * lt
    if pol == "TE":
        Tm = np.real(kz_t / kz_r[M]) * np.abs(t) ** 2
    else:
        Tm = np.real((kz_t / eps_sub) / (kz_r[M] / eps_sup)) * np.abs(t) ** 2
    R = float(Rm.sum())
    return R, Rm, 1.0 - R, float(Tm.sum())


def sinusoid_layers(depth, eps_metal, n_layers=24, eps_air=1.0):
    """Staircase of a sinusoidal surface z = (depth/2) cos(2 pi x / period), metal below. Layer k at height z_k has the
    metal on |x| <= a(z_k), a = (period / 2 pi) arccos(2 z / depth); fill = 2a / period."""
    if depth <= 0:
        return []
    dz = depth / n_layers
    zc = depth / 2 - (np.arange(n_layers) + 0.5) * dz
    fill = np.arccos(np.clip(2 * zc / depth, -1, 1)) / np.pi
    return [(dz, eps_metal, eps_air, f) for f in fill]
