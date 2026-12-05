# G1 with the post-G1 EOS (A4/A4.1, route B): CONDITIONAL result, 2026-12-05 22:53 UTC+8
Code c5bea9f; v2 optics; same scan and rules as results/G1_v2_pc. The pre-registered G1 verdict (fail) is unchanged; this run tests only whether the vapour-side EOS defect explains the failure.

| Test | EOS-L A4 | EOS-H A4 | (A2 for comparison: L / H) | Pass range |
|---|---|---|---|---|
| F_th(1), J/cm² | 0.359 | 0.448 | 0.346 / 0.432 | 0.17–0.31 → fail |
| depth at 1.0 J/cm², nm | 18.6 | 13.4 | 17.3 / 14.7 | 27–60 → fail |
| R2 ratio at 0.57 / 1.13 / 1.68 / 2.81 | 0.34 / 0.53 / 0.51 / 0.53 | 0.16 / 0.40 / 0.41 / 0.46 | 0.39–0.48 / 0.30–0.42 | 0.67–1.5 → fail |
| R2 above 3 J/cm² | 0.22–0.62 | 0.20–0.55 | | reported |
| closure max | 0.15% | 0.12% | | < 2% |
| grid 0.5 nm / handoff 1 ns (1 J/cm²) | 18.5 / 18.6 | 14.4 / 13.4 | | |

**Reading:**
- Correcting the boiling point (4.6 → 3.5 kK) changes the depth by ≈ +10% and leaves the threshold unchanged. The vapour-side EOS defect is **not** what explains the factor 2–3.
- The removal mechanism at t_h (supercritical expansion plus phase explosion of the top layer) is insensitive to T_b.
- What remains open is the removal that happens after t_h (option C) and the semi-empirical fallback (option A). That choice is the user's.
