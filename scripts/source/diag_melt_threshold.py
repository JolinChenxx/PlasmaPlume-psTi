"""DIAGNOSTIC (independent check, not a G1 gate): single-pulse melting threshold of the model at the R1 conditions
(1064 nm, 10 ps), surface T_l,max >= liquidus, vs R1's measured 0.09 J/cm^2.
Usage: python scripts/source/diag_melt_threshold.py <member> <form> <optics>"""
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))
from lipsim.source.hydro1d import RunConfig, Target1D  # noqa: E402

member, form, optics = sys.argv[1:4]
ttm = sys.argv[4] if len(sys.argv) > 4 else "TiAlV"


def melts(F):
    tg = Target1D(RunConfig(F0=F * 1e4, wavelength=1064e-9, eos_member=member, eos_form=form, optics=optics, ttm_member=ttm, t_end=150e-12))
    tg.run()
    return bool(tg.Tl_max[0] >= tg.eos.inp.T_liq), float(tg.Tl_max[0])


lo, hi = 0.01, 0.3
for _ in range(10):
    mid = np.sqrt(lo * hi)
    if melts(mid)[0]:
        hi = mid
    else:
        lo = mid
print(json.dumps({"member": member, "form": form, "optics": optics, "ttm": ttm, "F_melt_Jcm2": hi, "bracket": [lo, hi], "R1_measured": 0.09}))
