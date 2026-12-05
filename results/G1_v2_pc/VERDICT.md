# G1 verdict (PREREG_psTi §3, A1–A3): v2 optics, 2026-12-05 20:45 UTC+8
Code: commit 47dca07 (predictor-corrector PdV). Scan script `scripts/source/g1_scan.py <L|H> results/G1_v2_pc TiAlV v2`.
Conditions are those of R1/R2: 1064 nm, 10 ps, single pulse, peak-fluence ring, t_h = 0.5 ns. Baseline TTM data: Hobmaier 2026 Ti6Al4V.

| Test (fixed before running) | EOS-L (T_c 12 kK) | EOS-H (T_c 15.5 kK) | Pass range | Result |
|---|---|---|---|---|
| R1 F_th(1), J/cm² | 0.346 | 0.432 | 0.17–0.31 | **fail / fail** |
| R1 depth at 1.0 J/cm², nm | 17.3 | 14.7 | 27–60 | **fail / fail** |
| R2 depth ratio at 0.57 / 1.13 / 1.68 / 2.81 J/cm² | 0.39 / 0.46 / 0.43 / 0.48 | 0.30 / 0.40 / 0.38 / 0.42 | each within ×1.5 (0.67–1.5) | **fail / fail** |
| Energy closure (all runs) | max 0.09% | max 0.09% | < 2% | pass |
| Handoff 0.5 → 1.0 ns (1 J/cm²) | 0% | 0% | < 5% | pass |
| Grid 1 → 0.5 nm (1 J/cm², depth) | −3% | −7% | (convergence) | ok |

- R2 above 3 J/cm² (reported, not gated): ratio 0.20–0.55 (L), 0.19–0.53 (H).
- Reflectance at 1 J/cm² falls from 0.61 (cold) to 0.53 during the pulse.
- At 1 J/cm², about 90% of the removed mass is vapour.

**Verdict: G1 fails under both EOS members.** The deficit is systematic, a factor ≈ 2–3 in depth at every fluence and a factor 1.4–1.8 in threshold. The numerical checks pass, so the failure is in the physics of the source model, not in the numerics.

## Consequence under the PREREG
- §3: "If both fail, the source falls back to option (c) of the review (measured removal and time-of-flight), declared as semi-empirical."
- Choosing between the pre-registered fallback and a physics amendment (which would be labelled post-G1) is a new physics direction, so it is **the user's decision** (CLAUDE.md rule). Diagnostics that inform it are in `results/diag_tension/` and `results/diag_depths/`. They are not inputs.
- v1 results (results/G1_prelim_v1*) came from the first-order PdV integrator (closure up to 1%) and are superseded.
