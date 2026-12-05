"""DIAGNOSTIC ONLY (not a model change, not a G1 input): the most tensile lattice pressure reached by each Lagrangian
cell, against depth, at the R1/R2 fluences. Used to judge whether the spinodal spall criterion (A2 §3) controls the
depth deficit. Usage: python scripts/source/diag_tension.py <EOS member> <out.json>"""
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))
from lipsim.source.hydro1d import RunConfig, Target1D  # noqa: E402

member, out = sys.argv[1], Path(sys.argv[2])
res = []
for F in [0.57, 1.13, 1.68, 2.81]:
    tg = Target1D(RunConfig(F0=F * 1e4, wavelength=1064e-9, eos_member=member, optics="v2"))
    tg.run()
    d = tg.ablation_depth()
    sel = (tg.z0[1:] > d) & (tg.z0[1:] < 300e-9)
    zc = 0.5 * (tg.z0[1:] + tg.z0[:-1])
    # deepest cell below the recession front that reached a tension beyond X GPa
    reach = {}
    for X in [1.0, 1.5, 2.0, 3.0, 4.0]:
        m = sel & (tg.p_min < -X * 1e9)
        reach[str(X)] = float(tg.z0[1:][m].max() * 1e9) if m.any() else None
    prof = [(round(zc[i] * 1e9, 1), round(tg.p_min[i] / 1e9, 2), round(float(tg.T_at_pmin[i]))) for i in np.where(sel)[0][::3]]
    r = {"F_Jcm2": F, "depth_nm": d * 1e9, "max_tension_GPa_below_front": float(-tg.p_min[sel].min() / 1e9),
         "deepest_cell_beyond_X_GPa_nm": reach, "profile_z_pmin_T": prof[:25]}
    print(json.dumps({k: v for k, v in r.items() if k != "profile_z_pmin_T"}), flush=True)
    res.append(r)
out.parent.mkdir(parents=True, exist_ok=True)
out.write_text(json.dumps(res, indent=1))
