# Source-model lattice EOS (PREREG_psTi A2): members and predictions
Code: `src/lipsim/source/eos.py`; tests: `tests/test_source_eos.py` (32 checks: anchors, no initial stress, derivatives, p = −∂f/∂v, B0, E_coh asymptote, inversion, Maxwell equal p and g, Clausius–Clapeyron, spinodal, two-phase round trip, sound speed).

| | EOS-L | EOS-H | Reference (not tuned to) |
|---|---|---|---|
| κ (tail) | 0.426 | 0.165 | set by T_c only |
| T_c (K) | 12,000 | 15,500 | bracket anchors |
| ρ_c (kg/m³) | 1041 | 1138 | Kerley 500; Cheng 2009 1009 |
| P_c (GPa) | 0.52 | 1.12 | Kerley 0.7 |
| Z_c | 0.22 | 0.34 | metals 0.2–0.3 typical; Kerley 0.52 |
| 1-bar boiling point (K) | 4598 | 4593 | Ti 3560 (**+29%**) |
| ΔH_vap at T_b (eV) | 5.01 | 5.02 | Ti ≈ 4.4 (**+14%**) |
| spinodal p at 300 K (GPa) | −12.9 | −15.2 | ideal tensile strength, order 10 GPa |
| bulk sound speed 293 K (km/s) | 5.02 | 5.05 | Ti6Al4V ≈ 5.1 |
| cold minimum v / v(293 K) | 0.992 | 0.992 | p(ρ0, 293 K) = 0 |

**Known limitation:** the boiling point and ΔH_vap are too high because the vapour heat capacity is 3k, not 3k/2 (A2 §1). A boiling-point anchor through the decay exponent q was tried and rejected before any source run:
- it cannot reach T_c = 15.5 kK in this family at all;
- for T_c = 12 kK it pushes P_c to 2.0 GPa and ρ_c to 1.47 g/cc, which degrades the critical region.

The critical region and the spinodal govern 10 ps phase explosion and spallation; the 1-bar boiling point does not. This is recorded rather than tuned. If G1 points at the vapour side, the fix is a density-dependent C_v with the Sackur–Tetrode constant, declared as an amendment first.
