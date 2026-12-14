"""LTE equilibrium of the Ti6Al4V–air mixture (P1 tables for P2; PREREG_psTi §4).

Species: Ti, Al, V, N, O, Ar atoms and ions (Saha–Boltzmann on NIST levels, Debye–Hückel lowering bounded by the
ion-sphere radius: the same choices as the Cu–air model, lipsim.eos.mixture); neutral molecules N2, O2, NO, TiO, TiO2,
AlO, VO with equilibrium constants from NASA Glenn 9-coefficient data (data/thermo, lipsim.eos.nasa9).

Model-form choices (grade F): single temperature, ideal mixture; molecular ions and other molecules (VO2, Al2O, N2O,
TiN ...) neglected; the molecule-forming density of an element is its neutral ground-configuration atom density from
the Saha ladder (the NASA atomic data include the same electronic states); the metal is a fixed-composition element
group with mass fraction Y (psTi_composition_at).

Energy reference: cold N2 and O2 (via D0/2 per atom) and Ar atoms have zero energy. Metal atoms carry a constant offset
(METAL_REF_eV) slightly above the binding energy of their most stable gaseous oxide relative to O2 (TiO2 8.1 eV per Ti,
AlO 2.75 eV per Al, VO 3.84 eV per V, from the NASA enthalpies of formation), so e > 0 everywhere, as the PLUTO tables
(log10 e interpolation) require. A constant per-element offset has no dynamical effect because Y is advected conservatively.
"""
from __future__ import annotations

from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

from lipsim import params
from lipsim.eos import nasa9, saha
from lipsim.eos.mixture import ROMAN, air_element_fractions
from lipsim.eos.nist_io import read_ground_level, read_ionization, read_levels
from lipsim.eos.saha import EV, K_B
from lipsim.eos.thermo import mean_excitation_eV

AMU = params.get("amu")
NIST = Path(__file__).resolve().parents[3] / "data" / "atomic" / "nist"
METALS = ("Ti", "Al", "V")
AIR = ("N", "O", "Ar")
STAGES = {"Ti": 6, "Al": 4, "V": 5, "N": 4, "O": 4, "Ar": 3}
MASS = {"Ti": 47.867, "Al": 26.9815385, "V": 50.9415, **params.get("atomic_weights_air")}
MOLECULES = ("N2", "O2", "NO", "TiO", "TiO2", "ALO", "VO")
NASA_ATOM = {"Ti": "Ti", "Al": "AL", "V": "V", "N": "N", "O": "O", "Ar": "Ar"}
P0 = 1e5
METAL_REF_eV = {"Ti": 8.5, "Al": 3.0, "V": 4.0}


@lru_cache(maxsize=None)
def species(el: str) -> saha.Species:
    ie = read_ionization(NIST / f"{el}_ionization.csv")
    names = [f"{el} {ROMAN[k]}" for k in range(STAGES[el])]
    lv = [read_levels(NIST / f"{n.replace(' ', '_')}_levels.csv", n) if (NIST / f"{n.replace(' ', '_')}_levels.csv").exists()
          else read_ground_level(NIST / f"{el}_ionization.csv", n) for n in names]
    return saha.Species(el, lv, [ie[n] for n in names])


@lru_cache(maxsize=1)
def molecule_data():
    out = []
    for m in MOLECULES:
        sp = nasa9.species(m)
        nu = {k: v for k, v in sp.formula.items()}
        out.append((m, nu, sp, [nasa9.species(NASA_ATOM[e]) for e in nu]))
    return out


def lnK_n(T: float):
    """ln of n_M / prod n_e^nu (SI number densities) for each molecule, and the molecular energy offset per molecule
    relative to its separated atoms at the same T (J): du = kT [h_M - sum nu h_e] - (1 - sum nu) kT.
    Above the top of a species' NASA range the molecule is omitted (fully dissociated there; the polynomials are not
    extrapolated)."""
    lk, du = {}, {}
    for m, nu, sp, atoms in molecule_data():
        if T > min([sp.ranges[-1][1]] + [a.ranges[-1][1] for a in atoms]):
            continue
        dg = sp.g_RT(T) - sum(nu[e] * a.g_RT(T) for e, a in zip(nu, atoms))
        dh = sp.h_RT(T) - sum(nu[e] * a.h_RT(T) for e, a in zip(nu, atoms))
        s = sum(nu.values())
        lk[m] = float(-dg + (s - 1) * np.log(K_B * T / P0))
        du[m] = float(K_B * T * dh - (1 - s) * K_B * T)
    return lk, du


def metal_fractions():
    return dict(params.get("psTi_composition_at"))


def element_densities(rho: float, Y: float) -> dict:
    fm = metal_fractions()
    fa = air_element_fractions()
    m_met = sum(fm[e] * MASS[e] for e in fm) * AMU
    m_air = sum(fa[e] * MASS[e] for e in fa) * AMU
    out = {e: fm[e] * rho * Y / m_met for e in fm}
    out.update({e: fa[e] * rho * (1 - Y) / m_air for e in fa})
    return out


def _ladder(sp: saha.Species, T: float, ne: float, dchi: float):
    lpref = np.log(2 * saha.saha_prefactor(T) / ne)
    Q = [max(saha.partition_function(sp.levels[z], T, sp.chi_eV[z] - (z + 1) * dchi), 1e-300) for z in range(sp.stages - 1)]
    Q.append(sp.g_top)
    lr = np.zeros(sp.stages)
    for z in range(sp.stages - 1):
        chi = sp.chi_eV[z] - (z + 1) * dchi
        lr[z + 1] = lr[z] + lpref + np.log(Q[z + 1] / Q[z]) - chi * EV / (K_B * T)
    m = lr.max()
    f = np.exp(lr - m)
    return f / f.sum(), np.array(Q)


@dataclass
class StateTi:
    T: float
    rho: float
    Y: float
    ne: float
    n: dict
    p: float
    u: float
    e: float
    dchi_eV: float
    Q: dict = None   # element -> stage partition functions (truncated, ground-referenced), for line emission
    cond: dict = None  # A9: condensed compound -> formula units per m^3 (equilibrium-condensation limit only)
    flag: str = ""     # A9.3: "cold_oxidized" when the fully-oxidised cold limit was used


def _lse(v):
    m = np.max(v)
    return m + np.log(np.sum(np.exp(v - m)))


def _solve_elements(N: dict, f0: dict, lk: dict, cond: dict | None = None):
    """Element balance A_e + sum_M nu_eM n_M = N_e, with A_e = n0_e / f0_e and n_M = K_M prod n0_e^nu.
    Element-potential (dual) method: lam_e = ln n0_e maximises the concave D(lam) = sum N_e lam_e - sum_s n_s(lam),
    whose gradient is the element residual. Newton with backtracking on D converges from any start."""
    els = [e for e in N if N[e] > 0]
    mols = [(m, nu) for m, nu, _, _ in molecule_data() if m in lk and all(e in els for e in nu)]
    idx = {e: i for i, e in enumerate(els)}
    ne_ = len(els)
    # species table: ln n_s = c_s + a_s . lam
    c = [-np.log(max(f0[e], 1e-300)) for e in els]
    a = [np.eye(ne_)[idx[e]] for e in els]
    for m, nu in mols:
        c.append(lk[m])
        row = np.zeros(ne_)
        for e, k in nu.items():
            row[idx[e]] = k
        a.append(row)
    c = np.array(c)
    a = np.array(a)
    Nv = np.array([N[e] for e in els])
    scale = Nv.sum()

    def D(lam):
        ln = c + a @ lam
        if ln.max() > 700.0:          # outside the representable range: reject (keeps D concave and the search honest)
            return -np.inf, None
        n = np.exp(ln)
        return (Nv @ lam - n.sum()) / scale, n

    lam = np.log(Nv) + np.log(np.array([max(f0[e], 1e-300) for e in els]))   # atoms-only start
    d, n = D(lam)
    while not np.isfinite(d):          # start outside the range: lower all potentials until representable
        lam = lam - 5.0
        d, n = D(lam)
    dlast = 1.0
    for it in range(3000):
        g = Nv - a.T @ n
        if np.all(np.abs(g) <= 1e-10 * Nv):
            break
        if it > 50 and np.all(np.abs(g) <= 1e-7 * Nv) and abs(dlast) < 1e-15:
            break   # stalled at round-off
        Hm = (a.T * n) @ a + np.diag(1e-14 * Nv)   # regularised: an element whose species all underflow stays solvable
        tot = a.T @ n + 1e-300
        accepted = False
        if np.max(np.abs(g) / Nv) > 1e-3:
            # far from the solution: log-residual Newton step, accepted only if it raises D
            Jl = Hm / tot[:, None]
            sl = np.linalg.solve(Jl, np.log(Nv) - np.log(tot))
            if np.all(np.isfinite(sl)):
                t = 1.0
                while t > 1e-3:
                    dn, nn = D(lam + t * sl)
                    if dn > d:
                        accepted, step = True, sl
                        break
                    t *= 0.5
        if not accepted:
            step = np.linalg.solve(Hm, g)
            if not np.all(np.isfinite(step)):
                step = np.sign(g)
            mx = np.max(np.abs(step))
            if mx > 10.0:
                step *= 10.0 / mx
            t = 1.0
            while True:
                dn, nn = D(lam + t * step)
                if dn >= d or t < 1e-8:
                    break
                t *= 0.5
        lam = lam + t * step
        dlast = dn - d
        d, n = dn, nn
    else:
        raise RuntimeError("element balance did not converge")
    Nc = {}
    if cond:
        lam, n, Nc = _condense(lam, n, c, a, Nv, els, idx, cond)
    A = {e: n[idx[e]] for e in els}
    nm = {m: float(n[ne_ + j]) for j, (m, _) in enumerate(mols)}
    if cond is not None:
        return A, nm, Nc
    return A, nm


def _condense(lam, n, c, a, Nv, els, idx, cond):
    """PREREG_psTi A9 §2: maximise the concave dual D(lam) = N.lam - sum n_s(lam) subject to nu_j . lam <= lnS_j for the
    pure condensed compounds j whose elements are all present. The multipliers are the condensed amounts N_j >= 0
    (formula units per m^3). Interior-point (log-barrier) Newton from a strictly feasible start, mu -> 0, then N_j =
    scale mu / s_j; finally a KKT Newton polish on the active set {N_j > 0} (kept only if it stays consistent)."""
    comps = [k for k, (nu, _, _) in cond.items() if all(e in idx for e in nu)]
    if not comps:
        return lam, n, {}
    Ar = np.zeros((len(comps), len(els)))
    b = np.zeros(len(comps))
    for k, comp in enumerate(comps):
        nu, lnS, _ = cond[comp]
        for e, v in nu.items():
            Ar[k, idx[e]] = v
        b[k] = lnS
    if np.all(Ar @ lam - b <= 0.0):
        return lam, n, {}
    scale = Nv.sum()
    stot = Ar.sum(1)
    delta = max(0.0, float(np.max((Ar @ lam - b) / stot))) + 1.0
    lam = lam - delta                      # strictly feasible start (all rows of Ar are non-negative)

    def F(l, mu):
        sl = b - Ar @ l
        if np.any(sl <= 0.0):
            return -np.inf, None, None
        ln = c + a @ l
        if ln.max() > 700.0:
            return -np.inf, None, None
        nn = np.exp(ln)
        return (Nv @ l - nn.sum()) / scale + mu * np.log(sl).sum(), nn, sl

    mu = 1.0
    f, n, sl = F(lam, mu)
    while mu > 1e-7:   # num: s_j ~ mu, i.e. saturation products reached to ~1e-6 relative; KKT polish below
        for it in range(300):
            g = (Nv - a.T @ n) / scale - mu * Ar.T @ (1.0 / sl)
            H = (a.T * n) @ a / scale + mu * (Ar.T / sl ** 2) @ Ar + np.diag(1e-14 * Nv / scale)
            res = (Nv - a.T @ n - Ar.T @ (scale * mu / sl)) / Nv
            if np.max(np.abs(res)) < 1e-11:
                break
            Dg = 1.0 / np.sqrt(np.diag(H))           # num: diagonal (Jacobi) scaling of the Newton system
            d = Dg * np.linalg.solve(Dg[:, None] * H * Dg[None, :], Dg * g)
            dec = float(g @ d)
            if not np.isfinite(dec) or dec <= 0.0:
                break
            t = 1.0
            while t > 1e-12:
                fn, nn, sn = F(lam + t * d, mu)
                if fn >= f + 1e-4 * t * dec or (np.isfinite(fn) and t < 1e-6 and fn >= f):
                    break
                t *= 0.5
            if t <= 1e-12:
                break
            lam, f, n, sl = lam + t * d, fn, nn, sn
        mu *= 0.1
        f, n, sl = F(lam, mu)
    Ncv = scale * mu * 10.0 / sl           # barrier multipliers at the last converged mu: initial active set only
    act = [k for k in range(len(comps)) if Ncv[k] > 1e-6 * scale]
    try:
        return _kkt_polish(lam, c, a, Nv, els, Ar, b, comps, act, scale)
    except RuntimeError:
        hint = [comps.index(h) for h in _HINT.get("act", ()) if h in comps]
        if hint and sorted(hint) != sorted(act):   # continuation hint: assemblage of the last converged neighbour
            try:
                return _kkt_polish(lam, c, a, Nv, els, Ar, b, comps, hint, scale)
            except RuntimeError:
                pass
        # A9.3: cold nodes (metals fully condensed: D is ~linear in their potentials, Newton is ill-posed) ->
        # constrained trust-region on -D/scale with the linear saturation constraints; its multipliers give the
        # active set, which the KKT polish then makes exact (same acceptance tests)
        act2 = _trust_constr_active(lam, c, a, Nv, Ar, b, scale)
        if act2 is not None:
            return _kkt_polish(lam if act2[1] is None else act2[1], c, a, Nv, els, Ar, b, comps, act2[0], scale)
        raise


def _trust_constr_active(lam, c, a, Nv, Ar, b, scale):
    from scipy.optimize import LinearConstraint, minimize

    def f(l):
        ln = np.minimum(c + a @ l, 700.0)
        n = np.exp(ln)
        return -(Nv @ l - n.sum()) / scale, -(Nv - a.T @ n) / scale

    def hess(l):
        n = np.exp(np.minimum(c + a @ l, 700.0))
        return (a.T * n) @ a / scale + np.eye(len(l)) * 1e-12

    x0 = lam - (max(0.0, float(np.max((Ar @ lam - b) / Ar.sum(1)))) + 1.0)
    try:
        r = minimize(lambda l: f(l)[0], x0, jac=lambda l: f(l)[1], hess=hess, method="trust-constr",
                     constraints=[LinearConstraint(Ar, -np.inf, b)],
                     options={"maxiter": 3000, "gtol": 1e-12, "xtol": 1e-14, "verbose": 0})
    except Exception:   # noqa: BLE001
        return None
    if not np.all(np.isfinite(r.x)):
        return None
    mult = np.maximum(np.asarray(r.v[0]), 0.0) * scale if r.v else np.zeros(len(b))   # amounts = positive part (astra J item 3)
    _HINT["trust_status"] = int(getattr(r, "status", -1))
    slack = b - Ar @ r.x
    act = [k for k in range(len(b)) if mult[k] > 1e-6 * scale or slack[k] < 1e-6]
    return (act, r.x)


_HINT = {}


def _kkt_polish(lam, c, a, Nv, els, Ar, b, comps, act, scale):
    act = list(act)
    # astra 1214-psTi-F item 2: exact KKT on the active set by a Jacobi-scaled Schur complement; accepted only if
    # element balance, active equalities, inactive feasibility and N >= 0 hold independently; else the node fails.
    for attempt in range(24):
        l2 = lam.copy()
        Nk = np.zeros(len(act))
        conv = False
        for it in range(150):
            ln = c + a @ l2
            if ln.max() > 700.0:
                break
            nn = np.exp(ln)
            g = Nv - a.T @ nn
            H = (a.T * nn) @ a
            hd = np.diag(H)
            H = H + np.eye(len(hd)) * (1e-13 * max(hd.max(), 1e-300) + 1e-300)
            Dg = 1.0 / np.sqrt(np.diag(H))                  # Jacobi scaling; metal directions are fixed by Ac
            if act:
                Ac = Ar[act]
                r = b[act] - Ac @ l2
                nA = len(act)
                cs = 1.0 / np.maximum(np.max(np.abs(Ac * Dg[None, :]), axis=1), 1e-300)   # constraint row scaling
                K = np.block([[Dg[:, None] * H * Dg[None, :], (Ac * Dg[None, :]).T * cs[None, :]],
                              [cs[:, None] * Ac * Dg[None, :], np.zeros((nA, nA))]])
                rhs = np.concatenate([Dg * g, cs * r])
                try:
                    sol = np.linalg.solve(K, rhs)
                except np.linalg.LinAlgError:
                    sol = np.linalg.lstsq(K, rhs, rcond=None)[0]
                d = Dg * sol[:len(els)]
                Nk = sol[len(els):] * cs
            else:
                d = Dg * np.linalg.solve(Dg[:, None] * H * Dg[None, :], Dg * g)
            mx = np.max(np.abs(d))
            if mx > 20.0:
                d *= 20.0 / mx
            l2 = l2 + d
            nn_ = np.exp(np.minimum(c + a @ l2, 700.0))
            Nf_ = np.zeros(len(comps))
            if act:
                Nf_[act] = Nk
            res_ = np.max(np.abs(Nv - a.T @ nn_ - Ar.T @ Nf_) / Nv)
            eq_ = np.max(np.abs(Ar[act] @ l2 - b[act])) if act else 0.0
            if mx < 1e-11 or (res_ <= 1e-8 and eq_ <= 1e-5):   # num: lam of a fully condensed element is noise-limited
                conv = True
                break
        if not conv:
            if act and np.min(Nk) < 0.0:         # a phase must leave the assemblage (e.g. Ti3O5 when TiO2 enters)
                act.remove(act[int(np.argmin(Nk))])
                continue
            raise RuntimeError("condensed equilibrium: KKT polish did not converge")
        if act:   # projection onto the active saturation equalities in the potentials of STARVED elements only (gas
            Ac = Ar[act]                       # share < 1e-12: their gas densities underflow, so Newton cannot fix them)
            n0 = np.exp(np.minimum(c + a @ l2, 700.0))
            gas_share = (a.T @ n0) / Nv
            sv = np.where(gas_share < 1e-12)[0]
            if sv.size:
                corr = np.linalg.lstsq(Ac[:, sv], b[act] - Ac @ l2, rcond=None)[0]
                l2 = l2.copy()
                l2[sv] += corr
        nn = np.exp(np.minimum(c + a @ l2, 700.0))
        Nfull = np.zeros(len(comps))
        Nfull[act] = Nk
        res = np.abs(Nv - a.T @ nn - Ar.T @ Nfull) / Nv
        eq_ok = (not act) or np.max(np.abs(Ar[act] @ l2 - b[act])) <= 1e-5   # saturation products to 1e-5 relative
        inact = [k for k in range(len(comps)) if k not in act]
        viol = (Ar[inact] @ l2 - b[inact]) if inact else np.zeros(0)
        if act and np.min(Nk) < 0.0:
            act.remove(act[int(np.argmin(Nk))])
            continue
        if viol.size and np.max(viol) > 1e-6:
            act.append(inact[int(np.argmax(viol))])
            continue
        if np.max(res) <= 1e-8 and eq_ok:
            _HINT["act"] = tuple(comps[k] for k in act)
            return l2, nn, {comps[k]: float(Nfull[k]) for k in range(len(comps)) if Nfull[k] > 0.0}
        raise RuntimeError(f"condensed equilibrium: residual {np.max(res):.1e}")
    raise RuntimeError("condensed equilibrium: active set did not settle")


def equilibrium(rho: float, T: float, Y: float, max_outer: int = 30, condense: bool = False, _N: dict | None = None) -> StateTi:
    """condense=True: PREREG_psTi A9 equilibrium-condensation limit (pure condensed phases, lipsim.eos.condensed_ti).
    A9.3: if the condensed solve fails at T <= COLD_T_MAX and oxygen suffices to oxidise all metal to TiO2, Al2O3 and
    V2O3, the fully-oxidised cold limit is used (flag "cold_oxidized")."""
    if condense and _N is None:
        try:
            return _equilibrium(rho, T, Y, max_outer, True, None)
        except RuntimeError:
            if T > COLD_T_MAX or Y <= 0.0:
                raise
            return _cold_oxidized(rho, T, Y)
    return _equilibrium(rho, T, Y, max_outer, condense, _N)


COLD_T_MAX = 1000.0   # K, A9.3


def _exc0(el, T, dchi):
    """Mean excitation energy (eV) of the neutral atom of element el, as in the solved branch of _equilibrium."""
    sp = species(el)
    return mean_excitation_eV(sp.levels[0], T, sp.chi_eV[0] - dchi)


def _cold_oxidized(rho, T, Y):
    from lipsim.eos import condensed_ti as ct
    N = element_densities(rho, Y)
    need_O = 2.0 * N["Ti"] + 1.5 * N["Al"] + 1.5 * N["V"]
    if N["O"] < need_O * (1.0 + 1e-9):
        raise RuntimeError("cold limit: oxygen insufficient for full oxidation")
    Ng = {e: (0.0 if e in METALS else v) for e, v in N.items()}
    Ng["O"] = N["O"] - need_O
    sg = _equilibrium(rho, T, 0.0, 30, False, Ng)
    sat = ct.saturation(T, {"Ti", "Al", "V", "O"})
    cond = {"TiO2": N["Ti"], "Al2O3": 0.5 * N["Al"], "V2O3": 0.5 * N["V"]}
    x = K_B * T / EV
    ref = {"O": params.get("mol_O2")["D0_eV"] / 2, **params.get("psTi_metal_ref_cond_eV")}
    u_eV = 0.0
    for comp, Nj in cond.items():   # same accounting as the solved branch (astra 1214-psTi-J item 1): per atom
        nu = sat[comp][0]           # 1.5 kT + neutral-atom mean excitation + reference offset, plus du of the compound
        u_eV += Nj * (sum(cv * (1.5 * x + _exc0(e, T, sg.dchi_eV) + ref[e]) for e, cv in nu.items()) + sat[comp][2] / EV)
    u = sg.u + u_eV * EV
    return StateTi(T, rho, Y, sg.ne, sg.n, sg.p, u, u / rho, sg.dchi_eV, sg.Q, cond, "cold_oxidized")


def _equilibrium(rho: float, T: float, Y: float, max_outer: int = 30, condense: bool = False, _N: dict | None = None) -> StateTi:
    N = element_densities(rho, Y) if _N is None else dict(_N)
    els = [e for e in METALS + AIR if N[e] > 0]
    sps = {e: species(e) for e in els}
    lk, du = lnK_n(T)
    cond = None
    if condense:
        from lipsim.eos import condensed_ti
        cond = condensed_ti.saturation(T, set(els))
    NC = {}
    n_tot = sum(N.values())
    dchi = 0.0
    for _ in range(max_outer):
        def solve(ne):
            F = {e: _ladder(sps[e], T, ne, dchi)[0] for e in els}
            if cond is not None:
                A, nm, nc = _solve_elements(N, {e: F[e][0] for e in els}, lk, cond)
                NC.clear()
                NC.update(nc)
            else:
                A, nm = _solve_elements(N, {e: F[e][0] for e in els}, lk)
            charge = sum(A[e] * np.dot(np.arange(sps[e].stages), F[e]) for e in els)
            return charge, A, nm, F

        def resid(lne):
            return np.log(solve(np.exp(lne))[0] + 1e-300) - lne
        lne = brentq(resid, -600.0, np.log(n_tot * 10.0), xtol=1e-12)
        ne = np.exp(lne)
        charge, A, nm, F = solve(ne)
        nz2 = sum(A[e] * np.dot(np.arange(sps[e].stages) ** 2, F[e]) for e in els)
        lam = saha.debye_length(T, ne, nz2)
        n_heavy = sum(A.values()) + sum(nm.values())
        a_is = (3.0 / (4 * np.pi * max(n_heavy, 1.0))) ** (1.0 / 3.0)
        new = saha.E_CH / (4 * np.pi * saha.EPS0 * max(lam, a_is))
        if abs(new - dchi) <= 1e-8 * max(new, 1e-6):
            dchi = new
            break
        dchi = new
    x = K_B * T / EV
    ref = {"N": params.get("mol_N2")["D0_eV"] / 2, "O": params.get("mol_O2")["D0_eV"] / 2, "Ar": 0.0,
           **(params.get("psTi_metal_ref_cond_eV") if condense else METAL_REF_eV)}   # A9: larger offsets for v2e
    n = {}
    u_eV = 0.0
    nh = 0.0
    exc0 = {}
    for e in els:
        sp = sps[e]
        cum = 0.0
        for z in range(sp.stages):
            nz = A[e] * F[e][z]
            if z > 0:
                cum += sp.chi_eV[z - 1] - z * dchi
            exc = mean_excitation_eV(sp.levels[z], T, sp.chi_eV[z] - (z + 1) * dchi) if z < sp.stages - 1 else 0.0
            if z == 0:
                exc0[e] = exc
            n[f"{e}+{z}"] = nz
            u_eV += nz * (1.5 * x + cum + exc + ref[e])
            nh += nz
    for m, nu, _, _ in molecule_data():
        if m not in nm:
            continue
        n[m] = nm[m]
        u_eV += nm[m] * (sum(c * (1.5 * x + exc0[e] + ref[e]) for e, c in nu.items()) + du[m] / EV)
        nh += nm[m]
    if cond is not None:
        for comp, Nj in NC.items():   # A9: condensed energy relative to separated atoms; no pressure contribution
            nu = cond[comp][0]
            u_eV += Nj * (sum(cv * (1.5 * x + exc0.get(e, 0.0) + ref[e]) for e, cv in nu.items()) + cond[comp][2] / EV)
    u_eV += 1.5 * ne * x
    p = (nh + ne) * K_B * T
    u = u_eV * EV
    Q = {e: _ladder(sps[e], T, ne, dchi)[1] for e in els}
    return StateTi(T, rho, Y, ne, n, p, u, u / rho, dchi, Q, dict(NC) if cond is not None else None)
