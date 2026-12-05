"""Ti6Al4V–air LTE equilibrium (lipsim.eos.mixture_ti) and the NASA 9-coefficient reader."""
import numpy as np
import pytest

from lipsim.eos import mixture as mc
from lipsim.eos import mixture_ti as mt
from lipsim.eos import nasa9


def test_nasa_reader_known_values():
    R = nasa9.R
    assert nasa9.species("NO").h_RT(298.15) * R * 298.15 / 1e3 == pytest.approx(91.27, abs=0.05)
    assert nasa9.species("N2").s_R(298.15) * R == pytest.approx(191.61, abs=0.02)
    assert nasa9.species("Ti").h_RT(298.15) * R * 298.15 / 1e3 == pytest.approx(473.0, abs=0.05)


@pytest.mark.parametrize("T", [300.0, 3000.0, 6000.0])
def test_pure_air_matches_cu_air_model(T):
    a = mt.equilibrium(1.2, T, 0.0)
    b = mc.equilibrium(1.2, T, 0.0)
    assert a.p == pytest.approx(b.p, rel=5e-3)
    assert a.e == pytest.approx(b.e, rel=1e-2)


@pytest.mark.parametrize("rho,T,Y", [(1.0, 1000.0, 0.5), (0.1, 3500.0, 0.2), (10.0, 8000.0, 0.9), (1e-3, 20000.0, 0.03)])
def test_element_conservation_and_positive_energy(rho, T, Y):
    s = mt.equilibrium(rho, T, Y)
    N = mt.element_densities(rho, Y)
    from lipsim.eos.mixture_ti import molecule_data
    for el in N:
        tot = sum(v for k, v in s.n.items() if k.startswith(el + "+"))
        for m, nu, _, _ in molecule_data():
            tot += nu.get(el, 0) * s.n.get(m, 0.0)
        assert tot == pytest.approx(N[el], rel=1e-7)  # solver tolerance (stall criterion 1e-7)
    assert s.e > 0
    charge = sum(int(k.split("+")[1]) * v for k, v in s.n.items() if "+" in k)
    assert charge == pytest.approx(s.ne, rel=1e-8)


def test_oxygen_goes_to_TiO_when_metal_rich():
    s = mt.equilibrium(1.0, 1000.0, 0.5)
    N = mt.element_densities(1.0, 0.5)
    assert s.n["TiO"] > 0.9 * N["O"]


def test_nec_positive_and_trap_below_thin():
    from lipsim.optics import props_ti as pt
    for Y in (0.0, 0.5, 1.0):
        s = mt.equilibrium(0.1, 10000.0, Y)
        thin, trap = pt.nec(s, "thin"), pt.nec(s, "trap")
        assert thin > 0 and 0 < trap <= thin
