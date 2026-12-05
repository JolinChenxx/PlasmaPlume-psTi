"""RCWA checks: Fresnel limit, energy conservation for a lossless grating, convergence for a metal grating."""
import numpy as np
import pytest

from lipsim.optics import rcwa


@pytest.mark.parametrize("pol", ["TE", "TM"])
def test_flat_surface_is_fresnel(pol):
    n = 3.5 + 3.99j
    R, _, A, _ = rcwa.reflectance(n**2, 0.9e-6, 1.03e-6, [], M=5, pol=pol)
    assert R == pytest.approx(abs((1 - n) / (1 + n)) ** 2, rel=1e-12)


@pytest.mark.parametrize("pol", ["TE", "TM"])
def test_lossless_grating_conserves_energy(pol):
    R, _, _, T = rcwa.reflectance(2.25, 1.5e-6, 0.6e-6, rcwa.sinusoid_layers(0.3e-6, 2.25, 20), M=15, pol=pol)
    assert R + T == pytest.approx(1.0, abs=1e-10)


def test_metal_grating_converges():
    em = (3.5 + 3.99j) ** 2
    a = [rcwa.reflectance(em, 0.9e-6, 1.03e-6, rcwa.sinusoid_layers(0.2e-6, em, 24), M=M, pol="TE")[2] for M in (20, 40)]
    assert a[0] == pytest.approx(a[1], abs=2e-3)
