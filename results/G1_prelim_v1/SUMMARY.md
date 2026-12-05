# G1 preliminary, v1 cold optics (NOT the G1 verdict; PREREG_psTi A2 §5)
Runs: 2026-12-05 20:05–20:15 UTC+8, code at commit a32ee45 (scan script `scripts/source/g1_scan.py`).
Conditions are those of R1/R2: 1064 nm, 10 ps, single pulse, peak-fluence ring, t_h = 0.5 ns. Two-temperature data: Hobmaier 2026 Ti6Al4V.

| | EOS-L (T_c 12 kK) | EOS-H (T_c 15.5 kK) | Gate |
|---|---|---|---|
| F_th(1), J/cm² | 0.373 | 0.473 | R1 0.17–0.31 → **fail** (×1.55 / ×1.97 of 0.24) |
| depth at 1.0 J/cm², nm | 16.0 | 13.4 | R1 27–60 → **fail** |
| R2 0.57 / 1.13 / 1.68 / 2.81 J/cm², ratio model/exp | 0.44 / 0.46 / 0.38 / 0.40 | 0.21 / 0.37 / 0.33 / 0.36 | each within ×1.5 → **fail** |
| R2 above 3 J/cm² (reported), ratio | 0.13–0.35 | 0.13–0.32 | — |
| removed mass that is vapour (1 J/cm²) | 0.89 | 0.87 | — |

Numerical checks at 1 J/cm²:
- grid 0.5 nm: depth 16.0 (L) and 12.9 nm (H), against 16.0 and 13.4 at 1 nm;
- handoff 1.0 ns: depth unchanged;
- energy closure: worst case 0.98% over all runs (gate < 2%).

## Reading
- The deficit is systematic, a factor 2–7, and grows with fluence. The model's depth rises only logarithmically with an e-folding of ≈ 15 nm; the experiment's high-fluence slope is 128 nm (R1).
- At 1 J/cm² the surface reaches ≈ 20 kK, supercritical. Removal is by vaporisation and phase explosion of the top ≈ 16 nm. The tensile wave (−2 GPa) stays well short of the spinodal (≈ −6.6 GPa at 4.5 kK), so there is no spallation.
- So the energy is too concentrated at the surface. Candidates, in the order they will be examined:
  1. **v1 optics:** the cold absorptance (0.39) and optical depth (21 nm) are fixed in time. The PREREG model (v2, evolving Drude response) is not yet run.
  2. **Electron heat conduction:** the Hobmaier Ti6Al4V κ_e is 6.4× below elemental Ti. A diagnostic run with the Hobmaier elemental-Ti set (not a G1 member) shows how much the depth depends on it.
  3. The EOS vapour side: T_b is 29% too high (docs/source_eos.md).
- No parameter is changed on the basis of these numbers. v2 optics is declared in a PREREG amendment before it runs.
