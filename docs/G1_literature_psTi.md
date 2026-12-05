# G1 reference list: ps-Ti6Al4V source gate (PREREG_psTi §3, amendment A1)
Fixed 2026-12-05, before any source run and before any experimental plume image has been seen. Entries can only be **added** (with a date) or marked unusable with a reason; a value is never changed to suit the model.

## Situation
- No **verified** single-pulse (N = 1) threshold and depth for Ti or Ti6Al4V at ~10 ps and ~1 µm has been read in full yet. The two candidates (Cheng et al. 2009) are behind paywalls.
- So G1 is run **at each reference's own conditions** (wavelength, pulse duration, spot size, N = 1, fluence convention). The 1D source model is physics, so it can be checked at 130 fs as well as at 10 ps (amendment A1).
- Multi-pulse thresholds are not used for G1: converting them to N = 1 needs an incubation exponent, which would be a fitted number.

## References
| # | Reference | Material | λ, τ | N | Quantity | Status |
|---|---|---|---|---|---|---|
| R1 | Cheng, Perrie, Sharp et al., Appl. Phys. A 95, 739 (2009), doi:10.1007/s00339-008-5037-6 | Ti6Al4V (+Au, Al) | 1064 nm, 10 ps | 1 | F_th, single-pulse depth | **Read in full 2026-12-05 (PDF supplied by the user, SHA-256 534cd2a9…37a0, kept out of git). Primary 10 ps reference.** Values in the section below. |
| R2 | Cheng, Perrie, Wu et al., Appl. Surf. Sci. 255, 8171 (2009), doi:10.1016/j.apsusc.2009.05.036 | Ti6Al4V and other metals | 1064 nm, 10 ps | 1 (single shot) | depth vs F, 0.84–8.4 J/cm² | **Primary for depth, closed access.** Covers our 0.6–2.0 J/cm² range. Needs the PDF. The PDF supplied on 2026-12-05 was a different article (Xue et al., Appl. Surf. Sci. 255, 1625, on enzyme supports), so R2 is still unread. |
| R3 | Maharjan et al., Appl. Phys. A 124, 519 (2018) | Ti6Al4V | 790 nm, 130 fs | 1 | F_th = 0.272 ± 0.021 J/cm² (D², Liu) | Value seen in two independent sources (NTU repository, Hobmaier 2026). Usable as a cross-condition check. |
| R4 | Mannion et al., Appl. Surf. Sci. 233, 275 (2004) | Ti | 775 nm, 150 fs | 1? | F_th ≈ 0.28 ± 0.02 J/cm² | Hobmaier 2026 (in summary) quotes 0.28. Zheng 2014 quotes 0.1021 for "Mannion, Ti". **N and value to be verified.** |
| R5 | Zheng et al., AIP Adv. 4, 031310 (2014), doi:10.1063/1.4867088 (CC BY) | Ti6Al4V | 1064 nm, 10 ps | **2000** | F_th(2000) = 0.109 J/cm² (peak, D²) | Verified, but N = 2000. **Not used for G1.** Reported as context only. |

## How G1 reads (per EOS, per TTM parameter set)
- For each usable reference, run the source at its conditions. Compare F_th(1) (lowest peak fluence with net removal, i.e. mass above the recession front at t_h) within ±30%. Where depth data exist, compare depth per pulse within ×1.5.
- G1 passes for an EOS when **every usable 10 ps reference** passes. Without a usable 10 ps reference, R3 (and R4 once verified) must pass, and G1 is reported as **"passed at fs conditions only"**. That is weaker, and it will be stated in every result that depends on it.
- The experimenters' own single-pulse D²–ln E data, if supplied, become R0 and take priority. They are E-grade inputs on the target, not plume images, so using them does not break the blinding.

## Still to do
- PDFs of R1 and R2: the user or experimenters, through institutional access.
- Verify R4 (value and N).
- Hobmaier 2026 Data.zip (Zenodo, CC BY 4.0, 88.5 MB): download needs the user's approval. Only the data tables will be read; the bundled code will not be run.

## R1 values (amendment of 2026-12-05, read before any source run)
Conditions:
- Ti6Al4V, 1064 nm, τ = 10 ps, single pulse.
- 2w0 = 22 ± 0.2 µm from the D² slope (23.8 µm calculated, M² = 1.1).
- Pulse energy 0.2–100 µJ, fluence 0.01–30 J/cm².
- Fluence convention: the Liu relation D² = 2w0² ln(φ/φ_th) is used, so φ is the peak fluence. The paper does not say so explicitly.
- No incubation: the authors note their thresholds should be higher than multi-shot values.

| Quantity | Value | Where | G1 use |
|---|---|---|---|
| Ablation threshold φ_th-Ablation | **0.24 J/cm²** | D² extrapolation over 1–30 J/cm² (Fig. 2) | **F_th(1) gate, ±30% → 0.17–0.31 J/cm²** |
| Melting threshold φ_th-Melting | 0.09 J/cm² | low-fluence D² branch | reported, not gated |
| Depth slope, low fluence (< ~3 J/cm²) | α⁻¹ = 39 nm | Fig. 3, L = α⁻¹ ln(φ/φ_th) | reported |
| Depth slope, high fluence | 128 nm | Fig. 3 | reported |
| Hole depth at 1 J/cm² | ≈ 40 nm (centre) | cross-section, Fig. 4a | **depth gate, ×1.5 → 27–60 nm** |
| Hole depth at 5 J/cm² | ≈ 150 nm | text, Fig. 4b | depth gate (outside our 0.6–2.6 J/cm² range; secondary) |
| Hole depth at 20 J/cm² | ≈ 400 nm | text, Fig. 4c | not used (beyond the experiment) |

Notes:
- Single-shot depths scatter. The authors average five holes per fluence, and the error bars in Fig. 3 are of order ±20–50 nm at 1–5 J/cm².
- The model is run at R1's own conditions (1064 nm, 10 ps, w0 = 11 µm), per amendment A1. At 1064 vs 1030 nm the cold Ti optical constants differ by a few per cent, and the cold values used at 1064 nm will be registered before the run.
- The paper's Table 1 values for Ti6Al4V (g = 4×10¹⁷ W m⁻³ K⁻¹, T_v 3560 K, L_v 8854 J/g) are partly elemental Ti. They are **not** inputs; our inputs stay as registered (G from Hobmaier 2026, which is ~2.5× higher at 300 K).
