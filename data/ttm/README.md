# Two-temperature material functions for Ti and Ti6Al4V (ps-Ti sub-project)
**Source:** K. Hobmaier, G. E. Allemand, A. Marmodoro, M. J. Verstraete, J. Minár, H. P. Huber, D. Redka, "First-principles electronic transport properties of Ti and Ti-6Al-4V for modeling ultrashort-pulse laser ablation", Phys. Rev. Mater. 10, 105002 (2026), doi:10.1103/6sn3-ltl4.
**Data:** Zenodo doi:10.5281/zenodo.23043355, licence CC BY 4.0. Downloaded 2026-12-05 with the user's approval.
- The original Data.zip is in the scratchpad, outside the repo. Its SHA-256 and the hashes of the three source tables are in hobmaier2026_sources.json.
- Only data tables were read. **The bundled code was not run.**

## Files
- `hobmaier2026_TiAlV.npz` (baseline, PREREG_psTi A1) and `hobmaier2026_Ti.npz`:
  - `Te_G`, `G`: electron–phonon coupling, W m⁻³ K⁻¹, T_e from 60 K to 49,960 K (999 points, as published).
  - `Te_Ce`, `Ce`: electron heat capacity, J m⁻³ K⁻¹ (same grid).
  - `kappa_Te`, `kappa_Tl`, `kappa_e[Te, Tl]`: electron thermal conductivity, W m⁻¹ K⁻¹.
    - Published grid 4971 × 221, thinned to every 10th T_e and every 2nd T_l (498 × 111). Linear-interpolation error ≤ 5e-4.
    - **Range T_l ≤ 2500 K. Values above 2100 K are the authors' extrapolation.** Beyond 2500 K the PREREG must declare a rule (open item, P1).
- `hobmaier2026_melting_threshold_vs_tau.dat`: their TTM melting threshold (surface T_l = 1.4 T_m) vs τ.
  - At 10 ps: 0.0668 J/cm² (Ti) and 0.0660 J/cm² (Ti6Al4V), at 1030 nm with R = 0.614.
  - This is a model value, not an experiment, so it is not a G1 reference.
- `hobmaier2026_TTM_sensitivity.dat`: normalised sensitivities of the threshold.
  - At 10 ps: lattice heat capacity 0.74, optical depth 0.59, κ_e0 0.20, γ_e 0.10, G −0.045.
  - **G hardly matters at 10 ps.** So the Lin 2008 G member is expected to change G1 by only a few per cent, while the lattice/EOS side dominates.
- `hobmaier2026_laser_TTM_parameters.dat`, `hobmaier2026_lattice_heat_capacity_inputs.dat`: their scalar inputs (T_m 1928 K and L_f 290 kJ/kg for Ti6Al4V).
  - They take **T_c(Ti) = 8980 K** for their phase-explosion criterion (0.9 T_c), below both our EOS brackets (12 and 15.5 kK). Recorded as a literature spread, not adopted.

## Use
Only C_e, G and κ_e are taken. The lattice side (heat capacity, latent heat, phase change) comes from our two EOS. The authors' broadened C_l(T_l) is not used.

## Sampled values (Ti6Al4V)
| T_e (K) | 300 | 5,000 | 10,000 | 20,000 | 30,000 |
|---|---|---|---|---|---|
| G (10¹⁸ W m⁻³ K⁻¹) | 1.03 | 1.92 | 1.73 | 1.28 | 0.97 |
| C_e (10⁶ J m⁻³ K⁻¹) | 0.076 | 1.54 | 2.13 | 2.04 | 1.89 |
| κ_e at T_l = 300 K (W m⁻¹ K⁻¹) | 5 | 108 | 238 | 365 | 432 |
| κ_e at T_l = 1900 K (W m⁻¹ K⁻¹) | 5 | 84 | 167 | 257 | 304 |
