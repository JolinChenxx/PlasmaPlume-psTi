"""v2 optics (PREREG_psTi A3): Drude fit to cold (n, k) and transfer-matrix absorption."""
import numpy as np
import pytest

from lipsim.source.optics import DrudeOptics, drude_from_nk

LAM = 1064e-9


def make(**kw):
    return DrudeOptics(3.50, 3.99, LAM, 4430.0, 44.71 * 1.66053906660e-27, 3.93, 1040.0, **kw)


def test_drude_reproduces_cold_nk():
    o = make()
    n = o.index(np.array([4430.0]), np.array([293.15]))[0]
    assert n.real == pytest.approx(3.50, rel=1e-10)
    assert n.imag == pytest.approx(3.99, rel=1e-10)


def test_uniform_bulk_matches_fresnel_and_conserves_flux():
    o = make()
    dz = np.full(400, 1e-9)
    rho = np.full(400, 4430.0)
    f, R = o.absorption(dz, rho, np.full(400, 293.15))
    n = 3.50 + 3.99j
    assert R == pytest.approx(abs((1 - n) / (1 + n)) ** 2, rel=1e-9)
    assert f.sum() + R == pytest.approx(1.0, abs=1e-6)
    assert np.all(f >= -1e-15)
    # Beer-Lambert profile with alpha = 4 pi k / lambda
    a = 4 * np.pi * 3.99 / LAM
    assert f[10] / f[0] == pytest.approx(np.exp(-a * 10e-9), rel=1e-6)


def test_transparent_vapour_layer_changes_nothing():
    o = make()
    dz = np.concatenate([np.full(20, 50e-9), np.full(300, 1e-9)])
    rho = np.concatenate([np.full(20, 5.0), np.full(300, 4430.0)])
    f, R = o.absorption(dz, rho, np.full(320, 293.15))
    assert np.allclose(f[:20], 0.0, atol=1e-12)
    assert R == pytest.approx(abs((1 - (3.5 + 3.99j)) / (1 + 3.5 + 3.99j)) ** 2, rel=1e-9)


def test_expanded_layer_absorbs_and_flux_closes():
    o = make()
    dz = np.concatenate([np.full(30, 3e-9), np.full(300, 1e-9)])
    rho = np.concatenate([np.full(30, 1500.0), np.full(300, 4430.0)])
    f, R = o.absorption(dz, rho, np.full(330, 20000.0))
    assert f.sum() + R == pytest.approx(1.0, abs=1e-6)
    assert np.all(f >= -1e-12)
