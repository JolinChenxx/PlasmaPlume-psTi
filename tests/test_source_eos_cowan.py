"""Checks of the A4 (Cowan) lattice EOS: anchors, consistency, continuity at melting, Maxwell construction."""
import numpy as np
import pytest

from lipsim.source.eos import KB
from lipsim.source.eos_cowan import get_cowan_eos


@pytest.fixture(scope="module", params=["L", "H"])
def eos(request):
    return get_cowan_eos(request.param)


def test_anchors(eos):
    assert abs(eos.Tc - eos.inp.Tc_target) < 2.0
    assert abs(eos.p_vT(eos.v0, 293.15)) < 1e3


def test_pressure_is_minus_dfdv(eos):
    for T in [500.0, 3000.0, 8000.0]:
        v = eos.v0 * np.array([1.0, 1.3, 2.0, 5.0, 50.0])
        h = v * 1e-6
        f = lambda vv: eos.phi_c(vv) + eos.fth_atom(vv, T)
        np.testing.assert_allclose(eos.p_vT(v, T), -(f(v + h) - f(v - h)) / (2 * h), rtol=1e-5, atol=2e4)


def test_energy_is_f_plus_Ts(eos):
    for T in [500.0, 3000.0, 8000.0, 20000.0]:
        v = eos.v0 * np.array([1.0, 1.3, 2.0, 5.0, 50.0])
        h = 1e-5
        dfdT = (eos.fth_atom(v, T * (1 + h)) - eos.fth_atom(v, T * (1 - h))) / (2 * h * T)
        e = eos.fth_atom(v, T) - T * dfdT
        np.testing.assert_allclose(eos.eth_atom(v, T), e, rtol=2e-4)


def test_continuity_at_melting(eos):
    v = eos.v0 * 1.1
    Tm = eos.Tm(v)
    for g in (eos.fth_atom, eos.eth_atom, eos.p_vT):
        a, b = g(v, Tm * (1 - 1e-7)), g(v, Tm * (1 + 1e-7))
        assert a == pytest.approx(b, rel=1e-5)


def test_ideal_gas_limit(eos):
    v = eos.v0 * 1e12   # y ~ v^(-0.58): the limit is approached slowly
    T = 20000.0
    assert eos.p_vT(v, T) * v / (KB * T) == pytest.approx(1.0, rel=1e-3)
    assert eos.eth_atom(v, T) / (KB * T) == pytest.approx(1.5 + eos.L1(T), rel=1e-3)


def test_maxwell_equal_p_and_g(eos):
    for T in [2000.0, 5000.0, 0.95 * eos.Tc]:
        ps, vl, vg = eos.maxwell(T)
        assert eos.p_vT(vl, T) == pytest.approx(ps, rel=1e-7, abs=1.0)
        assert eos.p_vT(vg, T) == pytest.approx(ps, rel=1e-7)
        assert abs(eos.gibbs_atom(vl, T, ps) - eos.gibbs_atom(vg, T, ps)) < 1e-6 * KB * T


def test_boiling_point_near_measured(eos):
    s = eos.summary()
    assert 3000 < s["Tb_1bar_K"] < 4000  # prediction; NASA CEA Ti 3635 K


def test_single_loop_global_tangent_positive_cv(eos):
    """Review #3 items 1, 2, 4: one van der Waals loop below Tc (no kink- or electron-induced loops), the Maxwell
    tangent is global (no intermediate branch with lower Gibbs energy), and C_v > 0 so e(T) is invertible."""
    V = eos.v0 * np.exp(np.linspace(-0.05, 9.5, 100000))
    for T in np.linspace(300.0, 0.99 * eos.Tc, 12):
        d = eos.dpdv_T(V, T)
        assert int(np.sum(np.diff(np.sign(d)) != 0)) == 2
        ps, vl, vg = eos.maxwell(T)
        g = eos.gibbs_atom(V, T, ps)
        assert (g - eos.gibbs_atom(vl, T, ps)).min() > -1e-9 * KB * T
    VV = eos.v0 * np.exp(np.linspace(-0.1, 12, 120))
    for t in np.geomspace(50, 1e6, 120):
        assert np.all(eos.cv_mass_rT(eos.m / VV, np.full_like(VV, t)) > 0)
