"""Reader for NASA Glenn 9-coefficient thermodynamic data (McBride, Zehe & Gordon, NASA/TP-2002-211556), data/thermo.

Per species and temperature interval:
  Cp/R = a1 T^-2 + a2 T^-1 + a3 + a4 T + a5 T^2 + a6 T^3 + a7 T^4
  H/RT = -a1 T^-2 + a2 ln T / T + a3 + a4 T/2 + a5 T^2/3 + a6 T^3/4 + a7 T^4/5 + b1/T
  S/R  = -a1 T^-2/2 - a2/T + a3 ln T + a4 T + a5 T^2/2 + a6 T^3/3 + a7 T^4/4 + b2
H includes the 298.15 K enthalpy of formation (elements in their reference states). Outside the tabulated range the
nearest interval is extrapolated (used only for T > 20 kK, where the molecules are fully dissociated).
"""
from __future__ import annotations

from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path

import numpy as np

THERMO = Path(__file__).resolve().parents[3] / "data" / "thermo" / "src" / "thermo.inp"
R = 8.314462618


def _f(s: str) -> float:
    s = s.strip().replace("D", "E")
    return float(s) if s else 0.0


@dataclass
class Species9:
    name: str
    formula: dict
    mw: float          # g/mol
    phase: int         # 0 gas
    ranges: list       # [(Tlo, Thi, a[7], b[2])]

    def _coef(self, T):
        T = np.asarray(T, float)
        idx = np.zeros(T.shape, int)
        for i, (lo, hi, _, _) in enumerate(self.ranges):
            idx = np.where(T >= lo, i, idx)
        A = np.array([r[2] for r in self.ranges])[idx]
        B = np.array([r[3] for r in self.ranges])[idx]
        return A, B

    def cp_R(self, T):
        A, _ = self._coef(T)
        T = np.asarray(T, float)
        return (A[..., 0] * T**-2 + A[..., 1] / T + A[..., 2] + A[..., 3] * T + A[..., 4] * T**2 + A[..., 5] * T**3
                + A[..., 6] * T**4)

    def h_RT(self, T):
        A, B = self._coef(T)
        T = np.asarray(T, float)
        return (-A[..., 0] * T**-2 + A[..., 1] * np.log(T) / T + A[..., 2] + A[..., 3] * T / 2 + A[..., 4] * T**2 / 3
                + A[..., 5] * T**3 / 4 + A[..., 6] * T**4 / 5 + B[..., 0] / T)

    def s_R(self, T):
        A, B = self._coef(T)
        T = np.asarray(T, float)
        return (-A[..., 0] * T**-2 / 2 - A[..., 1] / T + A[..., 2] * np.log(T) + A[..., 3] * T + A[..., 4] * T**2 / 2
                + A[..., 5] * T**3 / 3 + A[..., 6] * T**4 / 4 + B[..., 1])

    def g_RT(self, T):
        return self.h_RT(T) - self.s_R(T)


@lru_cache(maxsize=1)
def _index():
    lines = THERMO.read_text(encoding="latin-1").splitlines()
    out = {}
    i = 0
    while i < len(lines):
        ln = lines[i]
        if ln and not ln.startswith("!") and not ln.startswith(" ") and i + 1 < len(lines):
            nxt = lines[i + 1]
            try:
                nint = int(nxt[0:2])
            except ValueError:
                i += 1
                continue
            name = ln[:18].strip()
            out.setdefault(name, i)
            i += 2 + 3 * max(nint, 1)
            continue
        i += 1
    return lines, out


@lru_cache(maxsize=None)
def species(name: str) -> Species9:
    lines, idx = _index()
    if name not in idx:
        raise KeyError(f"{name} not in thermo.inp")
    i = idx[name]
    hdr = lines[i + 1]
    nint = int(hdr[0:2])
    formula = {}
    for k in range(5):
        el = hdr[10 + 8 * k:12 + 8 * k].strip()
        cnt = hdr[12 + 8 * k:18 + 8 * k].strip()
        if el and cnt and float(cnt) != 0:
            formula[el.capitalize()] = float(cnt)
    phase = int(hdr[50:52])
    mw = float(hdr[52:65])
    ranges = []
    for r in range(nint):
        l1, l2, l3 = lines[i + 2 + 3 * r: i + 5 + 3 * r]
        lo, hi = float(l1[0:11]), float(l1[11:22])
        a = [_f(l2[16 * k:16 * (k + 1)]) for k in range(5)] + [_f(l3[0:16]), _f(l3[16:32])]
        b = [_f(l3[48:64]), _f(l3[64:80])]
        ranges.append((lo, hi, np.array(a), np.array(b)))
    return Species9(name, formula, mw, phase, ranges)
