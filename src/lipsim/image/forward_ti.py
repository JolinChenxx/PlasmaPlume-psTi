"""Synthetic side-view band images of an axisymmetric LTE Ti6Al4V–air plume (PREREG_psTi §5, P2 imaging).

Port of the ns-Cu imaging kernel (lipsim.image.forward at ns origin/ws, v3 spectral treatment and the 1209-A fix of the
formal solution) to the Ti6Al4V–air tables of lipsim.tables.build_ti. Per snapshot (fields on r–z cell centres):

  1. Table values at (log10 ρ, log10 T, Y_met) per cell (TablesTi): log10-bilinear in (ρ, T) at the two bracketing Y
     nodes and linear in Y, so a species absent at a Y node (metal at Y = 0, air at Y = 1) goes to zero in proportion to
     its abundance (the ns 'trace_linear' option, PREREG 2026-12-06, used here as the only mode).
  2. Lines: every NIST line with an A value of the first two spectra of Ti, Al, V, N, O, Ar inside the filter band
     (exactly the line list of lipsim.optics.props_ti, which feeds the PLUTO NEC). LTE levels n_u = (n_z/Q_z) g_u
     exp(−E_u/kT) from pop.bin; levels at or above the lowered limit E_u ≥ χ_z − (z+1)Δχ neither emit nor absorb (the
     props_ti / hydro NEC rule). ∫κ dλ = λ⁴/(8πc) A (g_u/g_l) n_l (1 − e^{−hc/λkT}); line source j_l/∫κ dλ (= B_λ up to
     the air/vacuum wavelength difference, so the thin limit is exact). Profiles: Gaussian Doppler with the element mass
     (registry psTi_atomic_weights, atomic_weights_air). **Stark broadening is OFF**: there are no Stark widths for the
     Ti/Al/V lines in the registry (declared; it can only narrow the line wings here, see PREREG amendment).
  3. Continuum: Kramers free–free plus hydrogenic (Kramers–Unsöld) recombination continuum, the spectral form whose
     frequency integral is exactly the props_ti NEC continuum p_ff (1 + χ_{z−1}/kT):
        j_ν = C_z e^{−x} e^{min(x, χ_{z−1}/kT)},   C_z = K_ν(T) Z² n_e n_z 2hν³/c²,   x = hν/kT,
     κ_ν = j_ν / B_ν (LTE). Ions from species.bin (Ti⁺, Ti²⁺, Al⁺, V⁺, N⁺, O⁺); the charge n_e − Σ z n_z carried by ions
     not stored in species.bin (Ar⁺, Al²⁺, V²⁺, Ti³⁺ ...) is added as singly charged ions (lower bound for Z > 1).
     For every ion here χ_{z−1} ≥ 5.99 eV > hν (visible bands), so the continuum is flat in ν (Unsöld) inside the band.
  4. Transfer: rays perpendicular to the line of sight through concentric shells (exact chord lengths), thin
     (chord integral of j) and self-absorbed (formal solution, LTE source). In the self-absorbed image every line that
     is not optically thin is transferred together with the continuum (κ = κ_c + Σκ_l, blends on one wavelength grid)
     and its excess over the continuum-only intensity is added; the band continuum is transferred on BAND_NODES
     wavelengths. Rectangular filter: only wavelength nodes inside [λc − Δ, λc + Δ] count.

Returns a component split: 'continuum' (continuum-only transfer) and 'lines' (thin: line emission; self-absorbed: the
excess over the continuum), which add up to 'total' in both modes.
"""
from __future__ import annotations

from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path

import numpy as np

from lipsim import params as P

K_B = P.get("k_B")
H = P.get("h")
C = P.get("c")
E_CH = P.get("e")
M_E = P.get("m_e")
EPS0 = P.get("eps0")
AMU = P.get("amu")
MASS_AMU = {**P.get("psTi_atomic_weights"), **P.get("atomic_weights_air")}  # reg:psTi_atomic_weights, atomic_weights_air
# continuum ions stored in species.bin (element, charge); the remaining charge is added as Z = 1 (see module docstring)
CONT_IONS = (("Ti", 1), ("Ti", 2), ("Al", 1), ("V", 1), ("N", 1), ("O", 1))

BAND_NODES = 9     # num: wavelengths for the band continuum (trapezoid; κ_c ∝ λ³(e^x − 1) is smooth across ≤ 40 nm)
RT_MIN = 1e-8      # num: lines that are not optically thin and carry less than this fraction of the row's thin
                   # line power are dropped from the self-absorbed image (optically thin lines are always kept, thin)
TAU_THIN = 1e-3    # num: line and continuum peak optical depth (longest chord) below which the thin line value is used
TAU_WING = 1e-4    # num: line grid half-span reaches the wavelength where the peak line optical depth falls to this
NSIG_MIN = 5.0     # num: minimum line grid half-span in Gaussian σ (fraction outside 5σ: 6e-7)
SINH_A = 1.0       # num: line grid lam0 + a sinh(u), a = SINH_A × narrowest relevant Gaussian σ of the row (ns v3 form)
SINH_DU = 0.15     # num: step in u (centre spacing 0.15 σ_min; spacing ≈ 0.15 |λ − λ0| in the wings)
REL_CUT = 1e-6     # num (ns v3): cells below this fraction of the row maximum do not set the narrowest σ
ROW_SKIP = 1e-12   # num: rows whose thin band radiance is below this fraction of the snapshot maximum keep the thin value
FCHUNK_ELEMS = 400_000  # num: elements (rays × shells × wavelengths) per formal-solution chunk (memory/speed only)
LOG_FLOOR = 1e-300  # num: log10 floor for zero table entries (placeholder of an absent species)


# --------------------------------------------------------------------------------------------------------------- tables
class TablesTi:
    """psTi LIPTAB01 tables (eos.bin, pop.bin, species.bin) on (log10 ρ, log10 T, Y_met)."""

    def __init__(self, table_dir):
        from lipsim.tables.build import read_bin
        self.dir = Path(table_dir)
        ax, eos = read_bin(self.dir / "eos.bin")
        _, pop = read_bin(self.dir / "pop.bin")
        _, spc = read_bin(self.dir / "species.bin")
        self.axes = (np.asarray(ax["log10_rho"]), np.asarray(ax["log10_T"]), np.asarray(ax["Y_met"]))
        self.lf = {}
        cnd = {}
        if (self.dir / "cond.bin").exists():          # PREREG_psTi A9: equilibrium-condensation tables (v2e)
            _, cnd = read_bin(self.dir / "cond.bin")
        self.has_np = "Efv_np" in cnd
        for k, v in {**eos, **pop, **spc}.items():
            self.lf[k] = np.log10(np.maximum(v, LOG_FLOOR))
        # astra 1214-psTi-H blocker: condensed fields vanish across a phase boundary; log interpolation with a zero
        # floor erases them, so they are interpolated LINEARLY (zero-aware)
        self.lin = {k: np.asarray(cnd[k], float) for k in ("Efv_np", "fv_np") if k in cnd}
        self.p_all_positive = bool(np.all(eos["p"] > 0))

    @staticmethod
    def _locate(ax, x):
        """Vectorised lip_tables.c locate(): cell index and weight, x clamped to the axis."""
        i = np.clip(np.searchsorted(ax, x, side="right") - 1, 0, len(ax) - 2)
        w = np.clip((x - ax[i]) / (ax[i + 1] - ax[i]), 0.0, 1.0)
        return i, w

    def weights(self, rho, T, Y):
        lr = np.log10(np.maximum(rho, LOG_FLOOR))
        lt = np.log10(np.maximum(T, LOG_FLOOR))
        return (*self._locate(self.axes[0], lr), *self._locate(self.axes[1], lt),
                *self._locate(self.axes[2], np.asarray(Y, float)))

    def field(self, name, wts):
        """log10 bilinear in (ρ, T) at the two Y nodes, linear in Y; placeholder zeros stay zero."""
        i, wa, j, wb, k, wc = wts
        if name in getattr(self, "lin", {}):
            v = self.lin[name]
            out = 0.0
            for dk, fk in ((0, 1.0 - wc), (1, wc)):
                out = out + fk * ((1 - wa) * (1 - wb) * v[i, j, k + dk] + wa * (1 - wb) * v[i + 1, j, k + dk]
                                  + (1 - wa) * wb * v[i, j + 1, k + dk] + wa * wb * v[i + 1, j + 1, k + dk])
            return np.maximum(out, 0.0)
        v = self.lf[name]
        out = 0.0
        for dk, fk in ((0, 1.0 - wc), (1, wc)):
            lg = ((1 - wa) * (1 - wb) * v[i, j, k + dk] + wa * (1 - wb) * v[i + 1, j, k + dk]
                  + (1 - wa) * wb * v[i, j + 1, k + dk] + wa * wb * v[i + 1, j + 1, k + dk])
            val = 10.0 ** lg
            out = out + fk * np.where(val <= 1e-299, 0.0, val)  # num (placeholder of an absent species is zero)
        return out

    def __call__(self, name, rho, T, Y):
        return self.field(name, self.weights(rho, T, Y))

    # ---- PLUTO EOS inverse (pluto/lip/lip_tables.c: lip_interp with log = 1, invert_T), vectorised
    def p_of(self, rho, T, Y):
        """lip_eos_p: trilinear interpolation of log10 p in (log10 ρ, log10 T, Y)."""
        i, wa, j, wb, k, wc = self.weights(rho, T, Y)
        v = self.lf["p"]
        r = 0.0
        for di in (0, 1):
            for dj in (0, 1):
                for dk in (0, 1):
                    w = (wa if di else 1 - wa) * (wb if dj else 1 - wb) * (wc if dk else 1 - wc)
                    r = r + w * v[i + di, j + dj, k + dk]
        return 10.0 ** r

    def T_from_p(self, rho, p, Y):
        """T(ρ, p, Y) exactly as lip_eos_T_from_p: log10 p node values along T at fixed (ρ, Y) (bilinear in log10 ρ, Y),
        first node with log10 p_target ≤ node value, linear in log10 T between nodes; clamps at the table ends and
        returns the table floor for p ≤ 0. Returns (T, flag) with the C return codes (0 ok, 1 floor, 2 top, 3 p ≤ 0)."""
        rho = np.asarray(rho, float)
        p = np.asarray(p, float)
        shape = np.broadcast_shapes(rho.shape, p.shape, np.shape(Y))
        rho, p, Y = (np.broadcast_to(a, shape).ravel() for a in (rho, p, np.asarray(Y, float)))
        ax0, ax1, ax2 = self.axes
        bad = ~((p > 0) & (rho > 0))
        i, wa = self._locate(ax0, np.log10(np.where(rho > 0, rho, 1.0)))
        k, wc = self._locate(ax2, Y)
        v = self.lf["p"]
        y = ((1 - wa) * (1 - wc))[:, None] * v[i, :, k] + (wa * (1 - wc))[:, None] * v[i + 1, :, k] \
            + ((1 - wa) * wc)[:, None] * v[i, :, k + 1] + (wa * wc)[:, None] * v[i + 1, :, k + 1]   # [n, nT]
        lv = np.log10(np.where(p > 0, p, 1.0))
        ge = lv[:, None] <= y
        anyge = ge.any(1)
        jj = np.argmax(ge, axis=1)
        flag = np.where(anyge, np.where(jj == 0, 1, 0), 2)
        jm = np.clip(jj - 1, 0, len(ax1) - 2)
        jp = jm + 1
        ylo = y[np.arange(len(lv)), jm]
        yhi = y[np.arange(len(lv)), jp]
        with np.errstate(invalid="ignore", divide="ignore"):
            w = (lv - ylo) / (yhi - ylo)
        lt = np.where(flag == 0, ax1[jm] + w * (ax1[jp] - ax1[jm]), np.where(flag == 1, ax1[0], ax1[-1]))
        lt = np.where(bad, ax1[0], lt)
        flag = np.where(bad, 3, flag)
        return (10.0 ** lt).reshape(shape), flag.reshape(shape)


# ---------------------------------------------------------------------------------------------------------------- lines
@dataclass
class BandLines:
    el: list
    z: np.ndarray
    wl: np.ndarray    # m (NIST convention: air wavelength 200–2000 nm)
    A: np.ndarray
    El: np.ndarray    # eV
    Eu: np.ndarray
    gl: np.ndarray
    gu: np.ndarray
    mass: np.ndarray  # kg
    chi: np.ndarray   # eV, ionisation energy of the emitting stage (unlowered)

    def __len__(self):
        return len(self.wl)


@lru_cache(maxsize=16)  # num (cache size)
def band_lines(lmin_nm: float, lmax_nm: float) -> BandLines:
    """All lines of lipsim.optics.props_ti.line_data() with λ in [lmin, lmax] (nm)."""
    from lipsim.eos import mixture_ti as mt
    from lipsim.optics import props_ti as pt
    rows = []
    for el, z, L in pt.line_data():
        chi = mt.species(el).chi_eV[z]
        for i in np.where((L.wl_nm >= lmin_nm) & (L.wl_nm <= lmax_nm))[0]:
            rows.append((el, z, L.wl_nm[i] * 1e-9, L.A[i], L.Ei[i], L.Ek[i], L.gi[i], L.gk[i], chi))  # math (nm -> m)
    if not rows:
        e = np.zeros(0)
        return BandLines([], e.astype(int), e, e, e, e, e, e, e, e)
    el = [r[0] for r in rows]
    a = np.array([r[1:] for r in rows], float)
    return BandLines(el, a[:, 0].astype(int), a[:, 1], a[:, 2], a[:, 3], a[:, 4], a[:, 5], a[:, 6],  # math (columns)
                     np.array([MASS_AMU[e] * AMU for e in el]), a[:, 7])


# ------------------------------------------------------------------------------------------------------------ continuum
def planck_lambda(lam, T):
    with np.errstate(over="ignore"):
        return 2 * H * C ** 2 / lam ** 5 / np.expm1(np.minimum(H * C / (lam * K_B * T), 700.0))  # math (overflow guard)


def kramers_K(nu, T):
    """Kramers coefficient for Z = 1 (m^5), κ'_ff = K Z² n_e n_i without stimulated emission; same expression and
    Gaunt factor (registry gaunt_ff) as lipsim.optics.props._K and the props_ti NEC continuum."""
    e2 = E_CH ** 2 / (4 * np.pi * EPS0)  # math
    return (4.0 / 3.0) * np.sqrt(2 * np.pi / (3 * M_E * K_B * T)) * e2 ** 3 / (H * C * M_E * nu ** 3) * P.get("gaunt_ff")  # math


def continuum_ions(tables: TablesTi, wts, ne):
    """[(Z, χ_{z−1} [eV], n_z)] for the Kramers continuum; the residual charge as Z = 1 with no edge (χ = ∞)."""
    from lipsim.eos import mixture_ti as mt
    out, q = [], 0.0
    for el, z in CONT_IONS:
        n = tables.field(f"n_{el}+{z}", wts)
        out.append((z, mt.species(el).chi_eV[z - 1], n))
        q = q + z * n
    out.append((1, np.inf, np.maximum(ne - q, 0.0)))
    return out


def kappa_np(lam, efv):
    """A9 §4: Rayleigh absorption of nanoparticles, kappa = (6 pi / lam) sum_j f_v,j E_j (size independent) [1/m]."""
    return 6.0 * np.pi / lam * efv


def kappa_cont(lam, T, ne, ions, efv=None):
    """Continuum absorption coefficient [1/m] at wavelength lam (LTE, incl. stimulated emission); with efv (A9) the
    nanoparticle Rayleigh absorption is added (source function B_lambda(T), particles at the gas temperature)."""
    nu = C / lam
    x = np.minimum(H * nu / (K_B * T), 700.0)  # num (overflow guard)
    K = kramers_K(nu, T)
    s = 0.0
    for Z, chi, n in ions:
        xe = np.minimum(x, chi * E_CH / (K_B * T)) if np.isfinite(chi) else x
        s = s + Z ** 2 * n * np.exp(np.minimum(xe, 700.0))  # num (overflow guard)
    out = K * ne * s * (-np.expm1(-x))
    if efv is not None:
        out = out + kappa_np(lam, efv)
    return out


# ------------------------------------------------------------------------------------------------------------- transfer
def chord_matrix(r_edges: np.ndarray, x: np.ndarray) -> np.ndarray:
    """Half-chord length ds[x, i] of the ray at impact parameter |x| inside shell i (r_edges[i]..r_edges[i+1])."""
    xa = np.abs(np.asarray(x, float))[:, None]
    so = np.sqrt(np.clip(r_edges[None, 1:] ** 2 - xa ** 2, 0, None))
    si = np.sqrt(np.clip(r_edges[None, :-1] ** 2 - xa ** 2, 0, None))
    return so - si


def _formal(kap: np.ndarray, S: np.ndarray, ds: np.ndarray) -> np.ndarray:
    """Emergent intensity along rays crossing the shells twice (far half then near half).
    kap, S: [nr, nf]; ds: [nx, nr]. Returns [nx, nf]. Foreground depths are shifted (exclusive) cumulative sums in
    both directions (ns fix 8abba110 / astra 1209-A: no difference of large partial sums)."""
    tau = ds[:, :, None] * kap[None]                                  # [nx, nr, nf]
    fwd = np.cumsum(tau, axis=1)
    cum_in = np.concatenate([np.zeros_like(fwd[:, :1]), fwd[:, :-1]], axis=1)   # sum_{j<i}
    tot_half = fwd[:, -1:]
    rev = np.cumsum(tau[:, ::-1], axis=1)[:, ::-1]                    # sum_{j>=i}
    beyond_near = np.concatenate([rev[:, 1:], np.zeros_like(rev[:, :1])], axis=1)  # sum_{j>i}
    contrib = S[None] * (-np.expm1(-tau))
    return (contrib * (np.exp(-beyond_near) + np.exp(-(tot_half + cum_in)))).sum(1)


def _formal_chunked(kap, S, ds):
    out = np.empty((ds.shape[0], kap.shape[1]))
    ch = max(16, FCHUNK_ELEMS // max(ds.size, 1))  # num
    for k0 in range(0, kap.shape[1], ch):
        out[:, k0:k0 + ch] = _formal(kap[:, k0:k0 + ch], S[:, k0:k0 + ch], ds)
    return out


def _trap_w(x):
    """Trapezoid weights for nodes x."""
    w = np.zeros(len(x))
    if len(x) > 1:
        d = np.diff(x)
        w[:-1] += 0.5 * d
        w[1:] += 0.5 * d
    return w


# --------------------------------------------------------------------------------------------------------------- image
@dataclass
class SnapshotState:
    """Per-cell quantities of one snapshot for one filter band ([nz, nr] arrays; lines [nl, nz, nr])."""
    T: np.ndarray
    ne: np.ndarray
    ions: list
    jl: np.ndarray      # thin line emissivity integrated over the profile [W/m^3/sr]
    kint: np.ndarray    # ∫κ_l dλ [1] (m^-1 · m)
    sig: np.ndarray     # Doppler σ_λ [m]
    efv: np.ndarray = None   # A9: sum_j f_v,j E_j of the condensed phases (None without cond.bin)


def snapshot_state(rho, T, Y, tables: TablesTi, bl: BandLines) -> SnapshotState:
    wts = tables.weights(rho, T, Y)
    ne = tables.field("ne", wts)
    dchi = tables.field("dchi_eV", wts)
    ions = continuum_ions(tables, wts, ne)
    kT = K_B * T
    nl = len(bl)
    jl = np.zeros((nl,) + T.shape)
    kint = np.zeros_like(jl)
    sig = np.zeros_like(jl)
    nQ = {(el, z): tables.field(f"nQ_{el}{z}", wts) for el, z in sorted(set(zip(bl.el, bl.z.tolist())))}
    for i in range(nl):
        z = int(bl.z[i])
        alive = bl.Eu[i] < bl.chi[i] - (z + 1) * dchi
        nq = nQ[(bl.el[i], z)]
        lam = bl.wl[i]
        jl[i] = np.where(alive, H * C / lam * bl.A[i] * nq * bl.gu[i] * np.exp(-bl.Eu[i] * E_CH / kT) / (4 * np.pi), 0.0)  # math
        n_l = nq * bl.gl[i] * np.exp(-bl.El[i] * E_CH / kT)
        kint[i] = np.where(alive, lam ** 4 / (8 * np.pi * C) * bl.A[i] * bl.gu[i] / bl.gl[i] * n_l
                           * (-np.expm1(-H * C / (lam * kT))), 0.0)  # math
        sig[i] = lam * np.sqrt(kT / (bl.mass[i] * C ** 2))
    efv = tables.field("Efv_np", wts) if getattr(tables, "has_np", False) else None
    return SnapshotState(T, ne, ions, jl, kint, sig, efv)


def band_image(r_edges, rho, T, Y, tables: TablesTi, filt, x, modes=("thin", "sa"), bl: BandLines | None = None):
    """Band-integrated radiance [W/m^2/sr] on (rows of rho) × (columns x) for one snapshot.

    r_edges [nr+1] (m); rho [kg/m^3], T [K], Y [-]: [nz, nr]; filt = (centre_nm, halfwidth_nm), rectangular;
    x: ray impact parameters (m, signed). Returns {mode: {"total", "lines", "continuum"}} with mode in
    ("thin", "sa") (sa = self-absorbed)."""
    lmin, lmax = (filt[0] - filt[1]) * 1e-9, (filt[0] + filt[1]) * 1e-9  # math (nm -> m)
    bl = band_lines(float(filt[0] - filt[1]), float(filt[0] + filt[1])) if bl is None else bl
    rho = np.asarray(rho, float)
    T = np.maximum(np.asarray(T, float), 1.0)  # num (guard)
    Y = np.clip(np.asarray(Y, float), 0.0, 1.0)
    st = snapshot_state(rho, T, Y, tables, bl)
    xu, x_inv = np.unique(np.abs(np.asarray(x, float)), return_inverse=True)
    ds = chord_matrix(r_edges, xu)                                   # [nxu, nr]
    nz, nr = T.shape
    nxu = len(xu)
    r_dom = float(r_edges[-1])
    # band continuum on BAND_NODES wavelengths
    lam_n = np.linspace(lmin, lmax, BAND_NODES)
    wn = _trap_w(lam_n)
    kc_n = np.stack([kappa_cont(l, T, st.ne, st.ions, st.efv) for l in lam_n], -1)   # [nz, nr, nb]
    B_n = np.stack([planck_lambda(l, T) for l in lam_n], -1)
    jc_band = (kc_n * B_n) @ wn                                      # [nz, nr], W/m^3/sr
    # thin images (all rows at once)
    thin_c = jc_band @ (2 * ds).T                                    # [nz, nxu]
    jl_tot = st.jl.sum(0) if len(bl) else np.zeros_like(T)
    thin_l = jl_tot @ (2 * ds).T
    out = {}
    if "thin" in modes:
        out["thin"] = {"continuum": thin_c[:, x_inv], "lines": thin_l[:, x_inv], "total": (thin_c + thin_l)[:, x_inv]}
        if st.efv is not None:   # A9 §4: thin NP part of the continuum, reported separately
            jnp_band = (np.stack([kappa_np(l, st.efv) for l in lam_n], -1) * B_n) @ wn
            out["thin"]["np"] = (jnp_band @ (2 * ds).T)[:, x_inv]
    if "sa" not in modes:
        return out
    sa_c = thin_c.copy()
    sa_l = thin_l.copy()
    row_pow = (thin_c + thin_l).max(1)
    pmax = float(row_pow.max()) if row_pow.size else 0.0
    for iz in range(nz):
        if not (row_pow[iz] > ROW_SKIP * pmax and pmax > 0):
            continue                                                 # dark row: the thin value (an upper bound) is kept
        kc_row = kc_n[iz]
        jl_row = st.jl[:, iz]                                        # [nl, nr]
        emit = jc_band[iz] + jl_row.sum(0)
        # astra 1213-psTi-B item 1: shells are kept if they emit OR absorb (continuum or line-centre opacity)
        kl_row = (st.kint[:, iz] / (np.sqrt(2 * np.pi) * np.maximum(st.sig[:, iz], 1e-30))).max(0) if len(bl) else 0.0
        act = (emit > 1e-15 * emit.max()) | (kc_row.max(1) * r_dom > 1e-12) | (kl_row * r_dom > 1e-12)  # num
        if not act.any():
            continue
        jlast = int(np.where(act)[0][-1]) + 1
        nray = int(np.searchsorted(xu, r_edges[jlast], side="left"))
        if nray <= 0:
            continue
        dsr = ds[:nray, :jlast]
        chord = 2.0 * r_edges[jlast]
        # continuum
        if kc_row[:jlast].max() * chord > TAU_THIN:
            Ic = _formal(kc_row[:jlast], B_n[iz, :jlast], dsr)       # [nray, nb]
            sa_c[iz, :nray] = Ic @ wn
        # lines
        if not len(bl):
            continue
        jlr = jl_row[:, :jlast]
        thin_rays = jlr @ (2 * dsr).T                                # [nl, nray] thin line radiance
        lp = thin_rays.sum(1)                                        # thin power per line (sum over rays)
        # astra 1213-psTi-B2: no early exit on zero line emission; absorption-only rows go through the opacity-aware
        # selector below (lines that only absorb the continuum are kept)
        Ti = T[iz, :jlast]
        ne_r = st.ne[iz, :jlast]
        ions_r = [(Z, chi, n[iz, :jlast]) for Z, chi, n in st.ions]
        sg = st.sig[:, iz, :jlast]
        ki = st.kint[:, iz, :jlast]
        kpk = ki / (np.sqrt(2 * np.pi) * sg)                         # peak line opacity per cell
        kc_l = kappa_cont(bl.wl[:, None], Ti[None], ne_r[None], ions_r,
                          None if st.efv is None else st.efv[iz, :jlast][None])  # continuum at each line [nl, jlast]
        tau0 = kpk.max(1) * chord
        # astra 1213-psTi-B item 1: a line is used if it emits OR absorbs; no line is dropped for weak emission; a line is
        # "thin" (thin value kept, O(τ)) only if its own centre depth, the continuum depth AND the depth of every
        # overlapping non-thin line are below TAU_THIN
        use = ((lp > 0) | (tau0 >= TAU_THIN)) & (bl.wl >= lmin) & (bl.wl <= lmax)
        thin = use & (tau0 < TAU_THIN) & (kc_l.max(1) * chord < TAU_THIN)
        thick = np.where(use & ~thin)[0]
        if len(thick) and thin.any():
            sgmax = sg.max(1)
            span_k = sgmax[thick] * np.maximum(NSIG_MIN, np.sqrt(2.0 * np.log(np.maximum(tau0[thick], 1.0) / TAU_WING)))
            for i in np.where(thin)[0]:
                if np.any(np.abs(bl.wl[thick] - bl.wl[i]) < span_k + NSIG_MIN * sgmax[i]):
                    thin[i] = False                                  # blended with an optically thick line
        exc = thin_rays[thin].sum(0)                                 # optically thin, unblended lines: thin to O(τ)
        exact = np.where(use & ~thin)[0]
        cand = []
        for i in exact:
            rel = (jlr[i] >= REL_CUT * jlr[i].max()) | (kpk[i] >= REL_CUT * kpk[i].max())
            smin, smax = float(sg[i][rel].min()), float(sg[i][rel].max())
            span = smax * max(NSIG_MIN, np.sqrt(2.0 * np.log(max(tau0[i], 1.0) / TAU_WING)))
            cand.append((bl.wl[i], span, SINH_A * smin, i))
        if cand:
            cand.sort(key=lambda c: c[0])
            groups, cur = [], [cand[0]]
            for c in cand[1:]:
                if c[0] - c[1] <= max(m[0] + m[1] for m in cur):
                    cur.append(c)
                else:
                    groups.append(cur)
                    cur = [c]
            groups.append(cur)
            kap_cols, S_cols, w_cols, kcG, BG, nG = [], [], [], [], [], []
            for g in groups:
                nodes = []
                for lam0, span, a_s, _ in g:
                    um_ = np.arcsinh(span / a_s)
                    n = max(int(np.ceil(um_ / SINH_DU)), 1)
                    nodes.append(lam0 + a_s * np.sinh(np.linspace(-um_, um_, 2 * n + 1)))
                lg = np.sort(np.concatenate(nodes))
                hmin = min(m[2] for m in g) * SINH_DU
                keep = np.concatenate([[True], np.diff(lg) > 0.25 * hmin])  # num (merge coincident nodes)
                lg = lg[keep]
                lo, hi = max(lg[0], lmin), min(lg[-1], lmax)
                lg = np.unique(np.concatenate([[lo], lg[(lg > lo) & (lg < hi)], [hi]]))
                if len(lg) < 2:
                    continue
                mem = [m[3] for m in g]
                kc_g = kc_l[mem].mean(0)                             # continuum at the group (members within pm)
                Bg = planck_lambda(float(np.mean(bl.wl[mem])), Ti)
                kl = np.zeros((jlast, len(lg)))
                kS = np.zeros((jlast, len(lg)))
                for i, own in zip(mem, nodes):
                    # discrete profile normalised to unit area on the line's own (unclipped) grid, so that the line
                    # strength is conserved by the quadrature (trapezoid on the sinh grid overestimates the area by
                    # ~0.3% at SINH_DU = 0.15); power outside the filter edges is still excluded
                    gau = lambda lam: np.exp(-0.5 * ((lam[None] - bl.wl[i]) / sg[i][:, None]) ** 2)  # noqa: E731
                    phi = gau(lg) / (gau(own) @ _trap_w(own))[:, None]
                    k_i = ki[i][:, None] * phi
                    S_i = np.where(ki[i] > 0, jlr[i] / np.where(ki[i] > 0, ki[i], 1.0), 0.0)  # line source j/∫κ
                    kl += k_i
                    kS += k_i * S_i[:, None]
                kap = kc_g[:, None] + kl
                Seff = np.where(kap > 0, (kc_g * Bg)[:, None] + kS, 0.0) / np.where(kap > 0, kap, 1.0)
                kap_cols.append(kap)
                S_cols.append(Seff)
                w_cols.append(_trap_w(lg))
                kcG.append(kc_g)
                BG.append(Bg)
                nG.append(len(lg))
            if kap_cols:
                It = _formal_chunked(np.concatenate(kap_cols, 1), np.concatenate(S_cols, 1), dsr)
                Icont = np.repeat(_formal_chunked(np.stack(kcG, 1), np.stack(BG, 1), dsr), nG, axis=1)
                exc = exc + (It - Icont) @ np.concatenate(w_cols)
        sa_l[iz, :nray] = exc
        sa_l[iz, nray:] = 0.0
    out["sa"] = {"continuum": sa_c[:, x_inv], "lines": sa_l[:, x_inv], "total": (sa_c + sa_l)[:, x_inv]}
    return out
