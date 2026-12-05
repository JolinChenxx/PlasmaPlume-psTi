"""DIAGNOSTIC ONLY (not a G1 input, no model change): depth scales at t_h for the R2 fluences under v2 optics.
- model removal depth (A2/A2.1 rule);
- melt depth: deepest cell with T_l,max >= liquidus;
- 'superheat' depths: deepest cell with T_l,max >= 3560 K (measured Ti boiling point) and >= the model's own T_b;
- hot-liquid depth at t_h: cells below the front still above 3560 K.
Usage: python scripts/source/diag_depths.py <EOS member> <out.json>"""
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))
from lipsim.source.hydro1d import RunConfig, Target1D  # noqa: E402

member, out = sys.argv[1], Path(sys.argv[2])
form = sys.argv[3] if len(sys.argv) > 3 else "A2"
R2 = np.loadtxt(Path(__file__).resolve().parents[2] / "data/g1/cheng2009_ass_fig3_Ti6Al4V_exp.csv", delimiter=",")
rows = []
for F, dexp in R2[[0, 1, 2, 3, 6, 9, 13, 16]]:
    tg = Target1D(RunConfig(F0=F * 1e4, wavelength=1064e-9, eos_member=member, optics="v2", eos_form=form))
    tg.run()
    zb = tg.z0[1:]
    deep = lambda m: float(zb[m].max() * 1e9) if m.any() else 0.0
    d = tg.ablation_depth()
    Tb_model = (4598.0 if member == "L" else 4593.0) if form == "A2" else 3498.0
    r = {"F_Jcm2": float(F), "exp_nm": float(dexp), "removal_nm": d * 1e9,
         "melt_nm": deep(tg.Tl_max >= tg.eos.inp.T_liq),
         "Tmax_ge_3560K_nm": deep(tg.Tl_max >= 3560.0), "Tmax_ge_Tb_model_nm": deep(tg.Tl_max >= Tb_model),
         "hot_liquid_at_th_nm": deep((zb > d) & (tg.Tl >= 3560.0)), "closure": tg.closure()}
    print(json.dumps(r), flush=True)
    rows.append(r)
out.parent.mkdir(parents=True, exist_ok=True)
out.write_text(json.dumps(rows, indent=1))
