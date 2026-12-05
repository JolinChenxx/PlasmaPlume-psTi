"""DIAGNOSTIC ONLY (no model change, not a G1 input): how deep a spall would reach if the hot liquid had a finite tensile
strength X instead of the ideal spinodal. For each R2 fluence: the deepest cell that was liquid (T > solidus) at the time
of its most tensile state and reached p < -X. Usage: python scripts/source/diag_spall.py <member> <form> <out.json>"""
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))
from lipsim.source.hydro1d import RunConfig, Target1D  # noqa: E402

member, form, out = sys.argv[1], sys.argv[2], Path(sys.argv[3])
R2 = np.loadtxt(Path(__file__).resolve().parents[2] / "data/g1/cheng2009_ass_fig3_Ti6Al4V_exp.csv", delimiter=",")
rows = []
for F, dexp in R2[[0, 1, 2, 3]]:
    tg = Target1D(RunConfig(F0=F * 1e4, wavelength=1064e-9, eos_member=member, optics="v2", eos_form=form))
    tg.run()
    zb = tg.z0[1:]
    liquid = tg.T_at_pmin > tg.eos.inp.T_sol
    r = {"F_Jcm2": float(F), "exp_nm": float(dexp), "removal_nm": tg.ablation_depth() * 1e9}
    for X in (0.5, 1.0, 1.5, 2.0, 3.0):
        m = liquid & (tg.p_min < -X * 1e9)
        r[f"spall_depth_if_{X}GPa_nm"] = float(zb[m].max() * 1e9) if m.any() else 0.0
    r["max_tension_in_liquid_GPa"] = float(-tg.p_min[liquid].min() / 1e9) if liquid.any() else 0.0
    print(json.dumps(r), flush=True)
    rows.append(r)
out.parent.mkdir(parents=True, exist_ok=True)
out.write_text(json.dumps(rows, indent=1))
