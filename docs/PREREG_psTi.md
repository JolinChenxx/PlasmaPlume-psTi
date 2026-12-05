# PREREG: 10 ps ablation of Ti6Al4V, plume 0–800 ns (sub-project of PlasmaPlume)
Declared 2026-12-05 (UTC+8), **before any experimental plume image of this series has been seen by Claude.** Basis: docs/review_ps_ti.md.

Each section is frozen when committed. Changes are appended as dated amendments with a reason; nothing is overwritten. An amendment made after an experimental image has been viewed must say so, and it cannot change a reading rule for that image.

## 0. Blinding
- The user may send images at any time. Claude stores them under data/exp_psTi/ **without viewing them** until §1–§6 are complete and committed with model results for n = 1.
- Allowed before then: reading the metadata (filter, focus position, gate, delays, µm/px, which (P, n) exist) and the experimenters' surface data, both of which are model inputs.

## 1. Inputs (grade per PLAN §1.1)
- **Pulse:** 1030 nm, 10 ps FWHM Gaussian in time (D); E = P / 1 kHz from the stated power (D).
  - Spatial profile Gaussian, w0 (1/e²) ∈ **{27, 31, 32} µm, one locked bracket for every (P, n)**. 31 µm is the reference. w0 is never chosen by agreement with images.
  - A measured D²–ln E series, if supplied, replaces the bracket by its value ± its uncertainty (amendment).
- **Target:** Ti6Al4V at 293 K, flat and polished for n = 1.
  - Optical constants at 1030 nm (Johnson & Christy 1974 / Palik), grade B. Hot-state absorptance from the two-temperature model's Drude response (§2).
- **Ambient:** air, 1 atm, 293 K, at rest.

## 2. Source model (P1). Declared structure; parameter values from the registry with grades
- **Model:** per radial ring (≥ 30 rings over r ≤ 1.6 w0), a 1D Lagrangian two-temperature + single-fluid two-phase hydrodynamics model, from t = −30 ps to the handoff time t_h.
  - Electron–phonon coupling G(T_e) and C_e(T_e) from Lin, Zhigilei & Celli (PRB 2008, Ti).
  - Electron conduction.
  - Laser deposition by the Helmholtz/Beer–Lambert response of the evolving dielectric function.
- **EOS bracket:** two wide-range EOS built in-house from published formulas (no downloaded code).
  - EOS-L with T_c ≈ 12 kK (Levashov & Khishchenko / Povarnitsyn);
  - EOS-H with T_c ≈ 15.5 kK (Kerley SAND2003-3785, critical point 15,500 K, 0.7 GPa, 0.5 g/cc).
  - Both use a Maxwell construction above the boiling point and leave a tensile region below it.
- **Spall:** a declared tensile criterion (the spinodal of the EOS), fixed before G1.
- **Handoff:** t_h = 0.5 ns (check 1.0 ns). Per ring:
  - mass, normal momentum and total energy above the recession front;
  - split by the EOS binodal vapour quality α_vap. Vapour/plasma goes to PLUTO; condensed mass goes to the nanoparticle (NP) phase with its velocity and temperature.
  - **No other partition rule is allowed.**
- **Check (c):** isentropes from the isochoric profile to 1 bar on the same EOS. Reported, not judged.

## 3. Gates before any plume comparison
- **G1 (source):** under each EOS, single-pulse ablation threshold F_th(1) within ±30% and ablation depth per pulse within a factor of 1.5, against published 10 ps / ~1 µm data for Ti6Al4V or Ti (list fixed in the registry before running).
  - Also: energy closure < 2%, and < 5% change in vapour mass and energy between t_h = 0.5 and 1.0 ns.
  - An EOS that fails G1 is dropped and reported. If both fail, the source falls back to option (c) of the review (measured removal and time-of-flight), declared as semi-empirical.
- **G2 (plume):** < 5% change in (L, σx, σz, R_shock) under 2× refinement of the mixing layer; mass and energy drift < 3%.

## 4. Plume model (P2)
- PLUTO 2D axisymmetric LTE, as in the ns model.
- New LTE tables: Ti6Al4V (Ti0.862 Al0.102 V0.036 by atom) plus air, with gas-phase TiO, TiO₂, AlO and VO (NASA CEA polynomials, data/thermo).
- Conduction; thin NEC radiation with the ns-model limiter.
- NP phase:
  - Lagrangian particles or an Eulerian passive phase with Epstein drag;
  - T_p brackets: inert (evaporative and conductive cooling) and oxidative (held at 3500–3900 K where mixed with O₂).
  - Reported as brackets.
- No gas-phase laser absorption.

## 5. Imaging (P2/P3)
- Band-b emission from Ti I/II, V I/II, Al lines (NIST), air lines, ff/fb continuum, TiO α and AlO B–X bands (ExoMol Toto/ATP band tables, data/molecules), plus the NP continuum (Rayleigh, from the T_p brackets).
- Self-absorption by ordered rays.
- **PSF, gate and filter:** from the experimenters' metadata. Until then the ns values (NA 0.4) with the focus position unknown, which means no comparison.
- **Late-light split reported per frame:** atoms, oxide bands, particles.

## 6. Comparison metrics and reading rules (P3). To be completed before unblinding
- Same metric code as S4: L(t)/L(t_ref), σx, σz, σz/σx, centroid, peak lift, plus R_shock if shadowgraphs exist. One gain per series. Detection floor = the measured noise floor.
- **Reading:**
  - a model element is "supported" only if the metric lies inside the envelope of the declared brackets (w0 × EOS × NP T_p);
  - an envelope that spans the data is reported as "not discriminating", not as agreement.
- The pulse-number reading (P4) is declared separately once surface data exist.

## 7. First scope
- P = 10 and 30 mW (fallback 20 mW if 30 mW was not imaged), n = 1.

## Amendments
### A1 (2026-12-05, before any source run; no experimental image has been viewed)
Reason: the literature check (docs/G1_literature_psTi.md) found no fully readable N = 1 Ti/Ti6Al4V reference at ~10 ps and ~1 µm, and a first-principles two-temperature data set specific to Ti6Al4V (Hobmaier et al. 2026) appeared.
1. **G1 is run at each reference's own conditions** (λ, τ, w0, N = 1, fluence convention), not only at 10 ps / 1030 nm. The fixed list and the pass rule are in docs/G1_literature_psTi.md.
   - If only fs references are usable, G1 is reported as "passed at fs conditions only".
   - Multi-pulse thresholds are excluded from G1, because converting them to N = 1 would need a fitted incubation exponent.
2. **Two-temperature parameters.**
   - Baseline: Hobmaier et al., Phys. Rev. Mater. 10, 105002 (2026), Ti6Al4V set (C_e, G, κ_e).
   - Sensitivity member in G1 only: Lin, Zhigilei & Celli (2008), elemental Ti.
   - The baseline is not switched after G1. If the baseline fails and Lin passes, this is reported, and the source falls under the G1 failure rule (§3).
3. **Fluence convention:** peak fluence F0 = 2E/(π w0²), which reproduces Table 1 at w0 = 31 µm. Literature values are converted to peak fluence before comparison, using the convention each paper states.
