"""G1 preliminary scan (v1 cold optics) at the R1/R2 conditions: 1064 nm, 10 ps, single pulse, peak-fluence ring.
Usage: python scripts/source/g1_scan.py <EOS member L|H> <out_dir> [ttm member] [optics v1|v2] [EOS form A2|A4]"""
import json
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))
from lipsim.source.hydro1d import RunConfig, Target1D  # noqa: E402

member = sys.argv[1]
out = Path(sys.argv[2])
ttm = sys.argv[3] if len(sys.argv) > 3 else "TiAlV"
optics = sys.argv[4] if len(sys.argv) > 4 else "v1"
form = sys.argv[5] if len(sys.argv) > 5 else "A2"
out.mkdir(parents=True, exist_ok=True)
R2 = np.loadtxt(Path(__file__).resolve().parents[2] / "data/g1/cheng2009_ass_fig3_Ti6Al4V_exp.csv", delimiter=",")


def run(F, **kw):
    cfg = RunConfig(F0=F * 1e4, wavelength=1064e-9, eos_member=member, ttm_member=ttm, optics=optics, eos_form=form, **kw)
    t0 = time.time()
    tg = Target1D(cfg)
    tg.run()
    r = {"F_Jcm2": F, "depth_nm": tg.ablation_depth() * 1e9, "closure": tg.closure(), "steps": tg.nsteps,
         "wall_s": time.time() - t0, "optics": optics, "R_min": min([r for _, r in tg.R_hist], default=None), "Tl_max_surface": float(tg.Tl_max[0]), "n_frag": int(tg.frag.sum()),
         **{k: v for k, v in tg.partition().items()}, **{k: v for k, v in kw.items()},
         "eos_diag": dict(tg.eos.diag)}
    print(json.dumps(r), flush=True)
    return r


rows = []
# threshold: lowest peak fluence with depth >= 1 nm (A2 §4), bisection in ln F
lo, hi = 0.02, 1.0
dlo = run(lo)["depth_nm"]
rows.append({"F_Jcm2": lo, "depth_nm": dlo})
while run(hi)["depth_nm"] < 1.0:
    hi *= 2
for _ in range(9):
    mid = np.sqrt(lo * hi)
    d = run(mid)["depth_nm"]
    if d >= 1.0:
        hi = mid
    else:
        lo = mid
Fth = hi
res = {"member": member, "ttm": ttm, "optics": optics, "eos_form": form, "F_th_Jcm2": Fth, "F_th_bracket": [lo, hi], "points": []}
for F in [1.0, 5.0] + list(R2[:, 0]):
    res["points"].append(run(float(F)))
# numerical checks at 1 J/cm2: grid 0.5 nm, handoff 1.0 ns
res["check_dz05"] = run(1.0, dz0=0.5e-9)
res["check_th1ns"] = run(1.0, t_end=1.0e-9)
(out / f"g1_{member}_{ttm}_{optics}_{form}.json").write_text(json.dumps(res, indent=1))
print("DONE", member, "F_th", Fth)
