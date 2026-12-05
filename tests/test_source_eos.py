"""Checks of the lattice EOS (PREREG_psTi A2): thermodynamic consistency, anchors, binodal and spinodal."""
import numpy as np
import pytest

from lipsim.source.eos import KB, get_eos


@pytest.fixture(scope="module", params=["L", "H"])
def eos(request):
    return get_eos(request.param)


def test_critical_temperature_anchor(eos):
    assert abs(eos.Tc - eos.inp.Tc_target) < 1.0


def test_no_initial_stress(eos):
    assert abs(eos.p_vT(eos.v0, 293.15)) < 1e3  # Pa


def test_cold_derivatives_match_finite_differences(eos):
    v = eos.v0 * np.array([0.8, 0.95, 1.0, 1.2, 1.6, 2.5, 5.0, 20.0])
    h = v * 1e-6
    d1 = (eos.phi_c(v + h) - eos.phi_c(v - h)) / (2 * h)
    d2 = (eos.phi_c_v(v + h) - eos.phi_c_v(v - h)) / (2 * h)
    np.testing.assert_allclose(eos.phi_c_v(v), d1, rtol=1e-6, atol=1e-6 * np.abs(d1).max())
    np.testing.assert_allclose(eos.phi_c_vv(v), d2, rtol=1e-5, atol=1e-5 * np.abs(d2).max())


def test_pressure_is_minus_dfdv(eos):
    # f(v,T) = phi_c - kT Phi + f_T(T); p = -(df/dv)_T
    v = eos.v0 * np.array([0.9, 1.0, 1.5, 3.0, 10.0])
    T = 5000.0
    h = v * 1e-6
    f = lambda vv: eos.phi_c(vv) - KB * T * eos.Phi(vv)
    np.testing.assert_allclose(eos.p_vT(v, T), -(f(v + h) - f(v - h)) / (2 * h), rtol=1e-5, atol=1e3)


def test_bulk_modulus(eos):
    # isothermal B at the cold minimum equals the registered B0
    B = eos.vcold0 * eos.phi_c_vv(eos.vcold0)
    assert B == pytest.approx(eos.inp.B0, rel=1e-6)


def test_cohesive_energy_asymptote(eos):
    assert eos.phi_c(eos.v0 * 1e6) == pytest.approx(eos.inp.Ecoh, rel=1e-9)


def test_energy_inversion_roundtrip(eos):
    rho = eos.inp.rho0 * np.array([1.1, 1.0, 0.8, 0.5, 0.1])
    T = np.array([300.0, 1900.0, 1950.0, 6000.0, 20000.0])
    e = eos.e_vT(eos.m / rho, T)
    T2, p2 = eos.single_phase(rho, e)
    np.testing.assert_allclose(T2, T, rtol=1e-10)
    np.testing.assert_allclose(p2, eos.p_vT(eos.m / rho, T), rtol=1e-10)


@pytest.mark.parametrize("T", [1500.0, 4000.0, 8000.0, 11000.0])
def test_maxwell_equal_pressure_and_gibbs(eos, T):
    ps, vl, vg = eos.maxwell(T)
    # liquid-side pressure is a difference of ~10 GPa terms: absolute floor ~1 Pa
    assert eos.p_vT(vl, T) == pytest.approx(ps, rel=1e-8, abs=1.0)
    assert eos.p_vT(vg, T) == pytest.approx(ps, rel=1e-8)
    gl = eos.phi_c(vl) - KB * T * eos.Phi(vl) + ps * vl
    gg = eos.phi_c(vg) - KB * T * eos.Phi(vg) + ps * vg
    assert abs(gl - gg) < 1e-6 * KB * T


def test_clausius_clapeyron(eos):
    T = 6000.0
    dT = 1.0
    p1, _, _ = eos.maxwell(T - dT)
    p2, _, _ = eos.maxwell(T + dT)
    ps, vl, vg = eos.maxwell(T)
    ds = KB * (eos.Phi(vg) - eos.Phi(vl))  # entropy difference per atom (f_T, f_m cancel)
    assert (p2 - p1) / (2 * dT) == pytest.approx(ds / (vg - vl), rel=1e-4)


def test_spinodal_is_zero_slope(eos):
    v = eos.v0 * np.array([1.3, 1.6, 2.0, 3.0])
    Ts = eos.T_spin(v)
    ok = np.isfinite(Ts) & (Ts > 0)
    assert ok.any()
    np.testing.assert_allclose(eos.dpdv_T(v[ok], Ts[ok]), 0.0, atol=1e-6 * eos.inp.B0 / eos.v0)


def test_binodal_inside_spinodal_order(eos):
    for T in [2000.0, 6000.0, 10000.0]:
        ps, vl, vg = eos.maxwell(T)
        V = eos.v0 * np.exp(np.linspace(0, 6, 20000))
        sp = V[eos.inside_spinodal(eos.m / V, np.full_like(V, T))]
        assert vl < sp.min() and sp.max() < vg


def test_two_phase_roundtrip(eos):
    T = 7000.0
    ps, vl, vg = eos.binodal(T)
    x = 0.3
    v = vl + x * (vg - vl)
    e = ((1 - x) * eos.phi_c(vl) + x * eos.phi_c(vg)) / eos.m + eos.e_th(T)
    T2, p2, x2, two = eos.two_phase(np.array([eos.m / v]), np.array([e]))
    assert two[0]
    assert T2[0] == pytest.approx(T, rel=2e-3)
    assert x2[0] == pytest.approx(x, abs=5e-3)
    assert p2[0] == pytest.approx(ps, rel=2e-2)


def test_sound_speed_ambient(eos):
    cs = np.sqrt(eos.cs2_single(np.array([eos.inp.rho0]), np.array([293.15])))[0]
    assert 4500 < cs < 6500  # Ti6Al4V bulk sound speed ~5.1 km/s


def test_maxwell_near_critical_and_cold(eos):
    for T in [300.0, 0.999 * eos.Tc]:
        ps, vl, vg = eos.maxwell(T)
        assert vl < eos.vc < vg
        assert ps > 0


def test_binodal_table_interpolation_isobaric(eos):
    # midpoints between table nodes: interpolated v_l, v_g give the interpolated p_sat on the vapour side within 3%
    T = 0.5 * (eos.bin_T[1:] + eos.bin_T[:-1])[::25]
    ps, vl, vg = eos.binodal(T)
    pg = eos.p_vT(vg, T)
    np.testing.assert_allclose(pg, ps, rtol=3e-2)


def test_two_phase_diagnostics_clean(eos):
    T = np.linspace(2000, 0.95 * eos.Tc, 20)
    ps, vl, vg = eos.binodal(T)
    x = np.linspace(0.05, 0.95, 20)
    v = vl + x * (vg - vl)
    e = ((1 - x) * eos.phi_c(vl) + x * eos.phi_c(vg)) / eos.m + eos.e_th(T)
    before = dict(eos.diag)
    T2, p2, x2, two = eos.two_phase(eos.m / v, e)
    assert two.all()
    assert eos.diag["two_phase_multiroot"] == before["two_phase_multiroot"]
    assert eos.diag["two_phase_max_rel_eres"] < 1e-3
    np.testing.assert_allclose(T2, T, rtol=5e-3)


def test_stiffened_tail_derivatives():
    from lipsim.source.eos import EOSInputs, LatticeEOS
    e = LatticeEOS.__new__(LatticeEOS)
    e.inp = EOSInputs.from_registry("L")
    e.m = e.inp.m
    e.v0 = e.m / e.inp.rho0
    e.kappa = -0.4
    e._set_r0(e.v0)
    v = e.v0 * np.array([0.9, 1.2, 1.6, 2.5, 5.0])
    h = v * 1e-6
    np.testing.assert_allclose(e.phi_c_v(v), (e.phi_c(v + h) - e.phi_c(v - h)) / (2 * h), rtol=1e-6)
    np.testing.assert_allclose(e.phi_c_vv(v), (e.phi_c_v(v + h) - e.phi_c_v(v - h)) / (2 * h), rtol=1e-5)
    assert e.phi_c(e.v0 * 1e6) == pytest.approx(e.inp.Ecoh, rel=1e-9)
