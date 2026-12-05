"""Semi-empirical source A (PREREG_psTi A5): measured depth law and the isentropic release."""
import numpy as np
import pytest

from lipsim.source import semi_empirical as se
from lipsim.source.eos import get_eos
from lipsim.source.ttm import TTMMaterial


def test_measured_depth_monotone_and_threshold():
    F = np.geomspace(0.05, 25, 400)
    d = se.measured_depth_nm(F)
    assert np.all(np.diff(d) >= -1e-12)
    assert np.all(d[F < 0.24] == 0)
    assert se.measured_depth_nm(1.13)[0] == pytest.approx(40.1, abs=0.5)


@pytest.fixture(scope="module")
def rel():
    return se.Release(get_eos("L"), TTMMaterial("TiAlV"))


def test_release_limits(rel):
    eos = rel.eos
    v0 = eos.v0
    # barely melted liquid at rho0 stays liquid, small enthalpy drop
    e_low = rel.e_tot(v0, 2500.0)
    x, Tf, dh = rel.release(eos.inp.rho0, e_low)
    assert x == 0.0 and Tf < rel.Tb and abs(dh) < 2e6
    # very hot material ends as gas
    e_hi = rel.e_tot(v0, 60000.0)
    x, Tf, dh = rel.release(eos.inp.rho0, e_hi)
    assert x == 1.0 and dh > 0


def test_release_conserves_entropy_in_two_phase(rel):
    eos = rel.eos
    v0 = eos.v0
    e = rel.e_tot(v0, 9000.0)
    x, Tf, dh = rel.release(eos.inp.rho0, e)
    assert 0 < x < 1 and Tf == pytest.approx(rel.Tb)
    S0 = rel.s_tot(v0, rel.T_equil(v0, e))
    Sf = (1 - x) * rel.s_tot(rel.vl_b, rel.Tb) + x * rel.s_tot(rel.vg_b, rel.Tb)
    assert Sf == pytest.approx(S0, rel=1e-9)
