# Pulse-number evolution: first estimates (PREREG_psTi A6). Not blind to the n-trend, not fitted to any image
Script: `scripts/source/multipulse_estimate.py` → `results/multipulse/estimate.json`.

## Inputs (literature only)
- Single-pulse depth law d1(F): R1/R2 (Cheng 2009, 10 ps, Ti6Al4V), the same law as source A.
- **Incubation:** F_th(N) = F_th(1) N^{S−1}, with S = 1 + ln(0.109/0.24)/ln 2000 = **0.896**, from R1 (N = 1) and Zheng 2014 (N = 2000), same 10 ps / 1064 nm / Ti6Al4V. Not fitted.
- **LIPSS absorptance:** A_n/A_1 rises to a bracket {1, 1.5, 2} with an e-folding of 10 pulses. This is a placeholder bracket until measured reflectance after n pulses is available.
- Per-pulse depth d_n(F) = d1(F × (A_n/A_1) × F_th(1)/F_th(n)): the log law shifted by the effective threshold. The surface is treated as flat; the crater geometry is ignored, so the large-n values are upper bounds.

## Results (w0 = 31 µm)
| P | A_sat/A_1 | m_n/m_1 at n = 5 / 10 / 50 / 100 | centre crater depth after n = 10 / 50 / 100 |
|---|---|---|---|
| 10 mW (F0 0.66 J/cm²) | 1.0 | 1.34 / 1.50 / 1.90 / 2.08 | 0.3 / 1.8 / 3.7 µm |
| | 1.5 | 1.68 / 2.13 / 3.09 / 3.37 | 0.35 / 2.3 / 5.1 µm |
| | 2.0 | 2.01 / 2.74 / 4.25 / 4.60 | 0.4 / 2.9 / 6.3 µm |
| 30 mW (F0 1.99 J/cm²) | 1.0 | 1.18 / 1.27 / 1.48 / 1.58 | 0.7 / 4.0 / 8.6 µm |
| | 1.5 | 1.37 / 1.61 / 2.27 / 2.45 | 0.8 / 6.7 / 15 µm |
| | 2.0 | 1.54 / 2.01 / 3.06 / 3.30 | 1.0 / 8.4 / 19 µm |

## Reading
- **Per-pulse mass grows with n** by ×1.3–2 within 5–10 pulses and ×2–4.6 by n = 100, then saturates slowly. The relative growth is larger at 10 mW (near threshold) than at 30 mW. Incubation alone gives ×1.5–2 by n = 100; LIPSS-enhanced absorption on top gives the faster early rise and a plateau once the ripples saturate.
  - This matches the reported trend (weak at n = 1, growing to a steady state). That agreement is **not a blind test** (A6).
  - Plume brightness should grow faster than the mass, because the vapour fraction and temperature also rise with the effective fluence.
- **Crater:** per pulse only 30–70 nm, so the crater is negligible for n ≲ 10 (< 1 µm). It reaches µm scale by n ≈ 50–100: 2–6 µm at 10 mW, 4–19 µm at 30 mW, against a spot diameter of ~60 µm and an early plume front of ~4 µm at 0.5 ns.
  - So the ns-model crater ingredient (plume confinement by a growing crater) becomes relevant only for n ≳ 50–100 and is irrelevant for the first pulses. This is unlike the ns case, where one pulse already made a deep crater.
- **What decides the early-n plume is the surface state:** LIPSS absorptance and incubation, not the crater.

## Needed from the experiment (requests; surface data and metadata do not break the blinding)
1. Which pulse numbers n were imaged, and is each image single-shot at pulse n?
2. Reflectance (1030 nm, integrating sphere) of the spot after n = 1, 2, 5, 10, 20, 50, 100 pulses.
3. Crater depth and profile after the same n (white-light / confocal), and SEM of the LIPSS (period, orientation relative to polarisation, ripple depth).
4. The imaging metadata of review_ps_ti §4: filter, focus, gate, delays, µm/px, gains, background.

## Note (2026-12-06 01:55): the experiment probably goes to about N = 10 (user, not yet confirmed)
At n ≤ 10 the centre crater is only 0.3–1.0 µm deep (10–30 mW, all brackets): **no crater confinement**. The plume change over n = 1…10 must then come from the surface state: incubation (×1.2–1.5 in mass by n = 10) plus LIPSS absorptance (up to ×2.7 combined at 10 mW). The ns crater-growth ingredient is not needed for this series.

## Update 02:40: the absorptance bracket now has a physical basis (results/lipss_absorptance, RCWA)
- For LSFL (E ⊥ ripples, TM), A rises from 0.39 (flat) to 0.45–0.80 at 100 nm ripple depth and to 0.64–0.97 at 200 nm, depending on the period (0.7–1.0 µm). A_n/A_1 = 1.5–2.5 is therefore reached once the ripples are ~150–200 nm deep.
- The n-dependence of the absorptance is set by the ripple-depth growth h(n). That growth is not modelled here and must come from SEM/AFM after n pulses.
- With measured h(n) and Λ, the per-pulse removed mass m_n follows from this table and the incubation law without any free parameter.

## Literature check of the absorptance bracket (03:50, 2026-12-06; context only, no model input)
- No published measurement of Ti or Ti6Al4V absorptance, or of LIPSS ripple depth, against pulse number at ~1 µm was found in two searches.
- Closest analogues (other metals and regimes, so grade D context and not registered as parameters):
  - Vorobyev & Guo (fs, gold, calorimetric; US patents 8685185 / 10786874): absorptance 0.12 → 0.25–0.33 over the first ~1–10 shots, i.e. ×2–2.75, then roughly flat. This is consistent with the upper A7 bracket (A_sat/A1 = 2, n_L = 3–10).
  - Wang et al., Metals 10:1237 (2020), 45# steel: +38% with high-quality LIPSS at the spot centre (×1.38, near the lower bracket); absorptance falls again once LIPSS melt at higher n.
  - Stainless steel, fs (arXiv 2308.15562): AFM trench depth vs N is a usable method template for Ti6Al4V.
- So the A7 brackets span the published analogues, and a measured Ti6Al4V reflectance or ripple depth vs n remains the only way to collapse them.
