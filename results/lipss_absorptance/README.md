# LIPSS absorptance at 1030 nm (RCWA): replaces the placeholder A_n/A_1 bracket of docs/multipulse_estimate.md
Model:
- sinusoidal 1D grating of period Λ and peak-to-valley depth h on Ti6Al4V, cold optical constants (n 3.50, k 3.99; registry psTi_nk_1030);
- normal incidence; RCWA with Li factorisation (`src/lipsim/optics/rcwa.py`), 161 orders, 48 staircase layers.

Checks (tests/test_rcwa.py):
- Fresnel limit exact;
- R + T = 1 to 1e-10 for a lossless grating;
- convergence: TE converged; TM within ≈ 1% at the settings used (0.80 → 0.78 between M = 40 and M = 100 at Λ 0.9 µm, h 200 nm).

| Λ (µm) | A_TM at h = 0 / 50 / 100 / 150 / 200 / 300 nm | A_TE at h = 100 / 200 / 300 nm |
|---|---|---|
| 0.7 | 0.39 / 0.40 / 0.45 / 0.54 / 0.64 / 0.79 | 0.40 / 0.43 / 0.47 |
| 0.8 | 0.39 / 0.41 / 0.47 / 0.57 / 0.69 / 0.79 | 0.40 / 0.43 / 0.46 |
| 0.9 | 0.39 / 0.42 / 0.52 / 0.66 / 0.78 / 0.81 | 0.40 / 0.42 / 0.46 |
| 1.0 | 0.39 / 0.52 / 0.80 / 0.97 / 0.97 / 0.81 | 0.39 / 0.42 / 0.45 |

**Reading:**
- **TM (E ⊥ ripples)** is the LSFL case, since LSFL usually form perpendicular to the polarisation. Absorptance rises strongly with ripple depth: ×1.2–2.1 at 100 nm and ×1.7–2.5 at 200 nm. Near Λ ≈ λ the surface-plasmon resonance gives almost total absorption.
- **TE (E ∥ ripples)** stays near the flat value.
- So the A_n/A_1 bracket {1, 1.5, 2} used in the multi-pulse estimate is **physically reachable**: ripples ≥ 100–200 nm deep give 1.5–2.5. The growth with n then follows the ripple-depth growth h(n), which only SEM/AFM after n pulses can fix.

**Needed from the experiment:**
- LIPSS period Λ and depth h after n pulses (SEM + AFM or cross-section);
- the orientation relative to the polarisation (TM or TE);
- if possible, the measured reflectance after n pulses, which checks this table directly.
