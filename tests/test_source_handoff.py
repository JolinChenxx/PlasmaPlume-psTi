"""Source A handoff to the plume grid: conservation of vapour mass, momentum and kinetic energy."""
import json
from pathlib import Path

import numpy as np
import pytest

from lipsim.source import handoff as ho

RES = Path(__file__).resolve().parents[1] / "results" / "source_A" / "L"


@pytest.mark.skipif(not (RES / "fluence_runs.json").exists(), reason="source A not built")
def test_handoff_conserves_vapour_mass_momentum_energy():
    runs = json.loads((RES / "fluence_runs.json").read_text())
    rings = json.loads((RES / "rings_P30_w31.json").read_text())
    prof = ho.ring_profiles(runs, rings, f_u=1.0)
    r_edges = np.linspace(0, 60e-6, 121)
    z_edges = np.linspace(0, 5e-6, 501)        # 10 nm cells, u t_h < 5 um for u < 10 km/s
    fields, nps, tot, grid = ho.deposit(rings, prof, r_edges, z_edges, t_h=0.5e-9)
    assert abs(tot["lost_Mv"]) < 1e-12 * tot["Mv"]
    for k in ("Mv", "Pv", "KEv"):
        assert grid[k] == pytest.approx(tot[k], rel=1e-12)
    # the ring totals agree with the summary of the build (same interpolation, finer mass sampling)
    summ = [s for s in json.loads((RES / "summary.json").read_text()) if s["P_mW"] == 30 and s["w0_um"] == 31.0 and s["f_u"] == 1.0][0]
    assert tot["Mv"] / (tot["Mv"] + tot["Mc"]) == pytest.approx(summ["vap_frac"], rel=2e-2)
    assert (tot["Mv"] + tot["Mc"]) * 1e12 == pytest.approx(summ["M_ng"], rel=2e-2)
