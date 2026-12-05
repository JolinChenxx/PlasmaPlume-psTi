"""Build the Ti6Al4V–air LTE EOS and species tables (LIPTAB01, same layout as lipsim.tables.build).

    python -m lipsim.tables.build_ti --config configs/tables/psTi_eos_v0.yaml --out <dir> --workers N

eos.bin      e [J/kg], p [Pa], ne [m^-3], dchi_eV on (log10_rho, log10_T, Y_met)
species.bin  n_<species> [m^-3] for the oxides, N2/O2/NO and the first stages of each element (imaging, NP chemistry)
opt.bin      nec_thin, nec_trap [W/m^3/sr] (lipsim.optics.props_ti) for the PLUTO radiative-loss term
pop.bin      nQ_<El><z> = n_z / Q_z [m^-3] (z = 0, 1) for exact level populations in the imaging
manifest.json  config, registry hash, code commit, failures, per-file SHA-256
"""
from __future__ import annotations

import argparse
import json
import subprocess
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import yaml

from lipsim import params
from lipsim.tables.build import _sha, write_bin

SPECIES = ["TiO", "TiO2", "ALO", "VO", "N2", "O2", "NO", "Ti+0", "Ti+1", "Ti+2", "Al+0", "Al+1", "V+0", "V+1",
           "N+0", "N+1", "O+0", "O+1", "Ar+0"]


POP = {"Ti": [0, 1], "Al": [0, 1], "V": [0, 1], "N": [0, 1], "O": [0, 1], "Ar": [0, 1]}
OPT = ["nec_thin", "nec_trap"]


def _row(args):
    from lipsim.eos import mixture_ti as mt
    from lipsim.optics import props_ti as pt
    lrho, Y, lts = args
    out = []
    for lt in lts:
        try:
            s = mt.equilibrium(10.0 ** lrho, 10.0 ** lt, float(Y))
            d = {"e": s.e, "p": s.p, "ne": s.ne, "dchi_eV": s.dchi_eV, "fail": 0.0}
            d.update({f"n_{k}": s.n.get(k, 0.0) for k in SPECIES})
            d["nec_thin"] = pt.nec(s, "thin")
            d["nec_trap"] = pt.nec(s, "trap")
            for el, zs in POP.items():
                for z in zs:
                    q = s.Q[el][z] if (s.Q and el in s.Q) else 1.0
                    d[f"nQ_{el}{z}"] = s.n.get(f"{el}+{z}", 0.0) / q
        except Exception:  # noqa: BLE001 - recorded as a failure, filled afterwards
            d = {"e": np.nan, "p": np.nan, "ne": np.nan, "dchi_eV": np.nan, "fail": 1.0}
            d.update({f"n_{k}": np.nan for k in SPECIES})
            d.update({k: np.nan for k in OPT})
            d.update({f"nQ_{el}{z}": np.nan for el, zs in POP.items() for z in zs})
        out.append(d)
    return out


def repair_monotone(fields: dict, lt: np.ndarray) -> int:
    """PLUTO inverts e(T) and p(T) at fixed (rho, Y): both must rise strictly with T. Filled failure points at the
    cold end of the table can break this (np.interp clamps at the ends). Such nodes are replaced, from the top down,
    by geometric extrapolation from the next two nodes. Returns the number of nodes changed (recorded in the manifest)."""
    n = 0
    for k in ("e", "p"):
        v = fields[k]
        for i in range(v.shape[0]):
            for j in range(v.shape[2]):
                col = v[i, :, j]
                for t in range(len(col) - 3, -1, -1):
                    if not col[t] < col[t + 1]:
                        r = col[t + 1] / col[t + 2]
                        col[t] = col[t + 1] * min(r, 0.999)
                        n += 1
    return n


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--workers", type=int, default=1)
    a = ap.parse_args(argv)
    cfg = yaml.safe_load(a.config.read_text(encoding="utf-8"))
    n = cfg["numerics"]
    lr = np.linspace(n["log10_rho"]["min"], n["log10_rho"]["max"], n["log10_rho"]["n"])
    lt = np.linspace(n["log10_T"]["min"], n["log10_T"]["max"], n["log10_T"]["n"])
    Y = np.asarray(n["Y_met"], float)
    jobs = [(r, y, lt) for y in Y for r in lr]
    t0 = time.time()
    if a.workers > 1:
        with ProcessPoolExecutor(max_workers=a.workers) as ex:
            rows = list(ex.map(_row, jobs, chunksize=4))
    else:
        rows = [_row(j) for j in jobs]
    names = list(rows[0][0].keys())
    arr = np.array([[[d[k] for k in names] for d in r] for r in rows]).reshape(len(Y), len(lr), len(lt), len(names))
    arr = arr.transpose(1, 2, 0, 3)
    f = {k: arr[..., i] for i, k in enumerate(names)}
    nfail = int(np.nansum(f["fail"]))
    # isolated solver failures: fill along log10 T at fixed (rho, Y), in log space for positive fields (recorded)
    for k in [k for k in f if k != "fail"]:
        v = f[k]
        for i in range(v.shape[0]):
            for j in range(v.shape[2]):
                col = v[i, :, j]
                bad = ~np.isfinite(col)
                if bad.any() and (~bad).sum() >= 2:
                    good = ~bad
                    if np.all(col[good] > 0):
                        col[bad] = np.exp(np.interp(lt[bad], lt[good], np.log(col[good])))
                    else:
                        col[bad] = np.interp(lt[bad], lt[good], col[good])
    nrep = repair_monotone(f, lt)
    axes = {"log10_rho": lr, "log10_T": lt, "Y_met": Y}
    a.out.mkdir(parents=True, exist_ok=True)
    write_bin(a.out / "eos.bin", axes, {k: f[k] for k in ("e", "p", "ne", "dchi_eV")})
    write_bin(a.out / "species.bin", axes, {f"n_{k}": f[f"n_{k}"] for k in SPECIES})
    write_bin(a.out / "opt.bin", axes, {k: f[k] for k in OPT})
    write_bin(a.out / "pop.bin", axes, {k: f[k] for k in f if k.startswith("nQ_")})
    repo = Path(__file__).resolve().parents[3]
    commit = subprocess.run(["git", "-C", str(repo), "rev-parse", "HEAD"], capture_output=True, text=True).stdout.strip()
    man = {"config": cfg, "registry_sha256": params.registry_hash(), "code_commit": commit, "seconds": round(time.time() - t0, 1),
           "failures": nfail, "monotone_repairs": nrep, "e_min": float(np.nanmin(f["e"])), "files": {fn: _sha(a.out / fn) for fn in ("eos.bin", "species.bin", "opt.bin", "pop.bin")}}
    (a.out / "manifest.json").write_text(json.dumps(man, indent=1, default=str))
    print(json.dumps({k: man[k] for k in ("seconds", "failures", "e_min")}))


if __name__ == "__main__":
    main()
