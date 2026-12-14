"""PREREG_psTi A9: equilibrium condensation (pure condensed phases) in the Ti6Al4V-air LTE mixture."""
import numpy as np
import pytest

from lipsim.eos import condensed_ti as ct
from lipsim.eos import mixture_ti as mt
from lipsim.eos.saha import K_B


def test_no_condensation_when_hot_or_dilute():
    s = mt.equilibrium(0.01, 6000.0, 0.5, condense=True)
    assert not s.cond
    s0 = mt.equilibrium(0.01, 6000.0, 0.5)
    assert s.p == pytest.approx(s0.p, rel=1e-9)


def test_pure_metal_condenses_at_saturation():
    rho, T = 10.0, 2500.0
    s = mt.equilibrium(rho, T, 1.0, condense=True)
    assert "Ti" in s.cond and s.cond["Ti"] > 0
    lnS = ct.saturation(T, {"Ti", "Al", "V"})["Ti"][1]
    assert np.log(s.n["Ti+0"]) == pytest.approx(lnS, abs=1e-5)      # neutral Ti atoms at saturation
    # element balance: gas + condensed = total
    N = mt.element_densities(rho, 1.0)
    ti_gas = sum(v for k, v in s.n.items() if k.startswith("Ti+")) + s.n.get("TiO", 0) + s.n.get("TiO2", 0)
    assert (ti_gas + s.cond["Ti"]) / N["Ti"] == pytest.approx(1.0, rel=1e-6)
    # condensation lowers the pressure and the internal energy at fixed (rho, T)
    s0 = mt.equilibrium(rho, T, 1.0)
    assert s.p < 0.1 * s0.p


def test_oxides_condense_with_air_and_energy_positive():
    s = mt.equilibrium(1.0, 2000.0, 0.3, condense=True)
    assert any(k in s.cond for k in ("TiO2", "Ti2O3", "Ti3O5", "TiO"))
    assert s.e > 0.0              # psTi_metal_ref_cond_eV keeps the v2e energies positive


def test_energy_increases_with_T_across_condensation():
    es = [mt.equilibrium(1.0, T, 1.0, condense=True).e for T in (2000.0, 2500.0, 3000.0, 3500.0, 4000.0)]
    assert np.all(np.diff(es) > 0)


def test_cold_limit_matches_solved_branch():
    """A9.3 / astra 1214-psTi-J item 1: where the solved branch finds TiO2 + Al2O3 + V2O3, the cold limit agrees."""
    s = mt._equilibrium(1.0, 900.0, 0.01, 30, True, None)
    assert sorted(s.cond) == ["Al2O3", "TiO2", "V2O3"]
    c = mt._cold_oxidized(1.0, 900.0, 0.01)
    assert c.e == pytest.approx(s.e, rel=1e-8)
    assert c.p == pytest.approx(s.p, rel=1e-8)
