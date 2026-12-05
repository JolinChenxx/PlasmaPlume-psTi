"""Checks of the 1D two-temperature hydro source model (PREREG_psTi A2)."""
import numpy as np
import pytest

from lipsim.source.hydro1d import RunConfig, Target1D


def test_cold_target_stays_at_rest():
    tg = Target1D(RunConfig(F0=0.0, t_end=50e-12))
    tg.run()
    # only the 1 atm ambient load: acoustic velocity p_amb / (rho c) = 4.6 mm/s, stress ~ p_amb
    assert np.abs(tg.u).max() < 2 * 101325 / (4430 * 5000)
    assert np.abs(tg.pl).max() < 2 * 101325
    assert not tg.frag.any()


def test_frozen_lattice_absorbs_A_F0_and_conserves_energy():
    cfg = RunConfig(F0=0.3e4, t_end=40e-12, hydro=False)
    tg = Target1D(cfg)
    tg.run()
    assert tg.E_laser == pytest.approx((1 - cfg.R) * cfg.F0, rel=1e-6)
    assert abs(tg.closure()) < 1e-9


@pytest.mark.parametrize("member", ["L", "H"])
def test_energy_closure_with_hydro(member):
    tg = Target1D(RunConfig(F0=1.0e4, t_end=100e-12, eos_member=member))
    tg.run()
    assert abs(tg.closure()) < 5e-3
    assert tg.ablation_depth() > 0


def test_electrons_and_lattice_equilibrate():
    tg = Target1D(RunConfig(F0=0.1e4, t_end=200e-12))
    tg.run()
    assert np.max(np.abs(tg.Te - tg.Tl)) < 0.02 * tg.Tl.max()


def test_v2_optics_cold_limit_matches_v1_absorbed_energy_at_low_fluence():
    # at low fluence the surface barely expands, so v2 absorbs (1-R_cold) F0 like v1
    t1 = Target1D(RunConfig(F0=0.02e4, t_end=40e-12, optics="v1"))
    t1.run()
    t2 = Target1D(RunConfig(F0=0.02e4, t_end=40e-12, optics="v2"))
    t2.run()
    assert t2.E_laser == pytest.approx(t1.E_laser, rel=1e-2)
    assert abs(t2.closure()) < 5e-3


def test_A4_eos_runs_and_conserves_energy():
    tg = Target1D(RunConfig(F0=1.0e4, t_end=30e-12, optics="v2", eos_form="A4"))
    tg.run()
    assert abs(tg.closure()) < 5e-3
    assert tg.eos.diag["two_phase_multiroot"] == 0
