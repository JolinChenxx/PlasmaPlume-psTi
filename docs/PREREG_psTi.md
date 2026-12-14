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

### A2 (2026-12-05 20:40 UTC+8, before any source run; no experimental image has been viewed)
Reason: §2 left the EOS formulas, the spall/fragmentation criterion, the recession-front definition and the κ_e rule beyond its table open. They are fixed here. A prototype of the EOS was evaluated only for its own thermodynamic properties (critical point, boiling point), never against ablation data.

1. **EOS form (both members), per atom of mean mass 44.71 u:** f(v, T) = φ_c(v) − k T Φ(v) + f_T(T) + f_m(T).
   - **Cold curve φ_c:** universal binding-energy relation (Rose, Smith, Guinea & Ferrante, PRB 29, 2963 (1984)), φ_c = E_coh [1 − (1 + a + 0.05 a³) e^(−a)], a = (r_ws − r_ws0)/ℓ, ℓ = [E_coh/(12π B0 r_ws0)]^½, with E_coh, B0 and ρ0 from the registry.
   - For expansion (a > 0) a is replaced by a/(1 + κ a)^½. This keeps E_coh and B0 unchanged and softens the attractive tail. **κ is the only parameter set by the critical point:** EOS-L T_c = 12.0 kK, EOS-H T_c = 15.5 kK.
   - ρ_c, P_c, the 1-bar boiling point and ΔH_vap are **predictions**, reported against Kerley 2003 (0.5 g/cc, 0.7 GPa) and handbook Ti (3560 K, ≈ 4.4 eV). They are not tuned.
   - **Thermal term:** Φ(v) = ln(v/v0) + (3γ0 − 1)(1 − v0/v), i.e. a thermal-pressure coefficient (∂p/∂T)_v = (k/v)[1 + (3γ0 − 1) v0/v]: Mie–Grüneisen 3γ0 k/v0 at v0, ideal gas k/v as v → ∞.
   - **f_T:** C_v = 3k per atom at all densities. Limitation: the vapour heat capacity is 3k instead of 3k/2. This changes the vapour temperature, not the mass partition; after handoff PLUTO uses its own LTE tables with the transferred energy.
   - **f_m:** latent heat L_f added as a density-independent enthalpy ramp across solidus–liquidus. It carries no pressure; the melting volume change is neglected (limitation).
2. **Electrons:** C_e, G, κ_e from the TTM tables (A1). Per-volume quantities scale with ρ/ρ0 (constant per atom). Electron pressure p_e = (2/3) ρ ∫_{T_l}^{T_e} c_e dT (free-electron Grüneisen 2/3, form choice F).
   - **κ_e beyond the table (T_l > 2500 K):** κ_e(T_e, T_l) = κ_e(T_e, 2500 K) · 2500 K / T_l (electron–phonon scattering ∝ T_l). Above T_e = 49,960 K the table's last value is held.
3. **Phase change in the hydro (single criterion, also the spall criterion of §2):**
   - A cell evolves on the single-phase EOS, including metastable and tensile states, while (∂p/∂v)_T < 0.
   - A cell that reaches the spinodal ((∂p/∂v)_T ≥ 0) is **fragmented**: irreversibly switched to the equilibrium two-phase (Maxwell) state at its (v, e). Below the temperature where the spinodal pressure is negative this is spallation; above it, phase explosion.
   - Supercritical cells (T > T_c) are single-phase. At handoff they count as vapour if ρ < ρ_c and as condensed otherwise (extension of the binodal-quality rule, which is undefined above T_c).
4. **Recession front and removal:** the ablation depth is the initial (cold-target) depth of the bottom of the deepest cell that is fragmented at t_h and still two-phase (v > v_liquid(T)). Everything above it is removed. F_th(1) = the lowest peak fluence with depth ≥ 1 nm.
5. **Optics, staged:**
   - **v1:** cold optical constants at the run's wavelength (A = 1 − R, Beer–Lambert depth λ/(4πk)), fixed in time.
   - **v2 (PREREG model):** evolving Drude response. Its formulas are declared in a later amendment before it runs.
   - G1 results from v1 are labelled "preliminary (v1 optics)" and **do not count as the G1 verdict**. Only v2 gives the verdict.
   - At 1064 nm (R1, R2) the 1030 nm constants (n 3.50, k 3.99) are used, with their registered spread.
6. **Boundary and numerics:** free surface at p = 101,325 Pa (the air is not modelled during the source phase). Lagrangian grid of 1 nm at the surface, growing geometrically to ≥ 6 µm depth; quadratic + linear artificial viscosity; implicit electron conduction. Convergence is checked at 0.5 nm. Pulse 10 ps FWHM Gaussian centred at t = 0, start at −30 ps.
7. **G1 at R1/R2 conditions:** 1D run at the peak-fluence ring (1064 nm, 10 ps; w0 = 11 µm enters only through the fluence). Pass rules as in docs/G1_literature_psTi.md (R1 threshold 0.17–0.31 J/cm², R1 depth 27–60 nm at 1 J/cm², R2 four points ≤ 3 J/cm² within ×1.5).

#### A2.1 (2026-12-05 20:05 UTC+8, clarification; first smoke run at 1 J/cm² seen, no G1 comparison made, no plume image viewed)
- A2 §4 did not classify single-phase cells that went supercritical, expanded and cooled back below T_c into the **metastable vapour** region (ρ_g(T) < ρ < ρ_c, never crossing the spinodal from the liquid side).
- They are on the vapour branch, so their binodal quality is 1. The removal mask is therefore: (fragmented and two-phase) **or** ρ < ρ_c.
- In the smoke run these cells lay above the deepest fragmented cell, so the depth was unchanged (16.0 nm).

### A3 (2026-12-05 20:10 UTC+8): v2 optics, declared before any v2 run; v1 G1 preliminary results seen (results/G1_prelim_v1); no plume image viewed
Reason: A2 §5 staged the optics; v2 is the PREREG §2 model ("evolving dielectric function"). Its form is fixed here from physics alone. The v1 deficit motivated running v2 now, but it does not set any v2 number.
1. **Dielectric function:** Drude, ε = 1 − ω_p²/(ω(ω + iν)).
   - ω_p0 and ν0 are fixed so that ε reproduces the registered cold (n, k) at the run wavelength and 293 K exactly. At 1064 nm: ħω_p0 = 15.3 eV, ν0 = 1.06e16 s⁻¹. Interband absorption is folded into these effective values (limitation).
2. **Density:** ω_p² ∝ ρ/ρ0 (fixed valence electrons per atom) in condensed and two-phase cells, using the cell's mean density (limitation: no effective-medium treatment of foam).
3. **Collisions:** ν = ν0 + (k_B T_e)²/(ħ E_F).
   - ν0 is the alloy/impurity term, constant, consistent with the weak T-dependence of the Ti6Al4V resistivity.
   - The second term is Fermi-liquid electron–electron scattering with prefactor 1. E_F is the free-electron value for Z = 3.93 valence electrons per atom (13.9 eV).
   - No electron–phonon term is added: ν0 already includes the room-temperature phonon part, and the alloy is in the resistivity-saturation regime.
4. **Vapour side:** cells with ρ < ρ_c are transparent (ε = 1), since gas-phase absorption is excluded (review_ps_ti §1).
5. **Field:** normal incidence, transfer-matrix (Helmholtz) solution through the Lagrangian cells. The deposition is the drop of the Poynting flux in each cell. Below a cumulative optical thickness of 40 the remaining flux is deposited by Beer–Lambert. Reflectance is computed, not prescribed.
6. **G1 verdict:** G1 is read from v2 under the A2/A2.1 rules. Both EOS members and the baseline TTM set; numerical checks as in the v1 scan.

### A4 (2026-12-05 21:35 UTC+8): POST-G1 amendment, EOS vapour side (route B, chosen by the user). G1 v2 results have been seen; no plume image has been viewed
**Status:** G1 stays failed as pre-registered (results/G1_v2_pc/VERDICT.md). Any G1 result with this EOS is reported as **"conditional on a post-G1 amendment"** and never replaces the pre-registered verdict.
- Reason: docs/source_eos.md recorded before G1 that the A2 vapour side had C_v = 3k and gave T_b = 4.6 kK (real 3.56–3.63 kK). The G1 diagnostics point at a superheated liquid layer that this EOS makes too stable. The user chose to fix the vapour side (2026-12-05 21:05).
- No parameter of A4 is chosen from ablation data. The two EOS members keep T_c = 12.0 and 15.5 kK.

1. **Ion thermal part:** the Cowan ion model of QEOS (More, Warren, Young & Zimmerman, Phys. Fluids 31, 3059 (1988)), with the Lindemann relation fixed by the exact ideal-gas (Sackur–Tetrode) limit. Per atom:
   - fluid, T ≥ T_m(v): f_th = −kT[1 + ln(v/λ³)] + (9/2) k T^{2/3} T_m(v)^{1/3}, λ = h/(2πmkT)^{1/2};
   - solid, T < T_m(v): classical Debye/Einstein, f_th = −3kT ln T + A(v) T. A(v) is set so that f, s and e are continuous at T_m(v); the Cowan construction makes this exact, with no latent heat.
   - It follows that C_v goes from 3k (solid, and fluid at T_m) through 2.5k at T_m⁺ to 1.5k (T ≫ T_m or ρ → 0). The thermal pressure is kT/v · [1 + (3γ0 − 1)(T_m/T)^{1/3}]: Mie–Grüneisen 3γ0 at melting, ideal gas in the limit. (∂p/∂T)_v > 0 everywhere.
2. **Melting curve:** Lindemann with constant γ0, T_m(v) = T_m0 (v/v0)^{2/3 − 2γ0}, with T_m0 = the registered liquidus (1923 K). The latent heat L_f stays as the A2 density-independent ramp (Cowan carries none).
3. **Vapour electronic states:** the atoms' electronic partition function Q_el(T) = Σ x_el Σ g_i e^{−E_i/kT} (NIST levels of Ti I, Al I, V I; composition-weighted ln Q) enters as −kT ln Q_el(T) · u, with u = 1 − min(1, (T_m/T)^{1/3}) (0 in the condensed state at melting, 1 for free atoms). The band electrons stay in the TTM tables (unchanged, identical per atom in all phases).
4. **Kept from A2:** UBER cold curve with the κ tail (κ refitted to each member's T_c); p(ρ0, 293 K) = 0; the spinodal fragmentation and removal rules (A2 §3–4, A2.1); v2 optics (A3).
5. **Predictions reported against NASA CEA Ti thermochemistry (not tuned):** T_b(1 bar) 3635 K, ΔH_vap(T_b) 4.24 eV, ΔS_vap/k 13.5; ρ_c and P_c against Kerley.
6. **Numerics:** the spinodal is tested locally, as the sign of (∂p/∂v)_T at the cell state. The binodal Maxwell construction uses the outermost liquid and vapour branches, with monotonicity checks. Everything else is as in A2.

#### A4.1 (2026-12-05 21:50 UTC+8, before any A4 source run; only EOS-property evaluations so far)
1. The vapour electronic weight is u = (1 − y)², not 1 − y. The linear weight put a step of (kT_m/3) ln Q ≈ 0.16 eV per atom into e at T_m, a spurious second latent heat. The quadratic weight is continuous with zero slope at y = 1.
2. The κ tail is extended to κ < 0 as A = a(1 + |κ|a)^{1/2}, a stiffened tail that still keeps E_coh and B0. Under A4 the critical temperature at κ = 0 is below 15.5 kK, so EOS-H cannot be anchored with κ ≥ 0. κ is still fixed by T_c alone.
3. First A4 property evaluation (EOS-L): T_b = 3499 K (NASA 3635 K), ΔH_vap = 4.65 eV (4.24), ΔS_vap = 15.4 k (13.5), c_s(293 K) = 5.04 km/s. Critical prediction: ρ_c 1.46 g/cc, P_c 2.2 GPa, Z_c 0.66, against Kerley's 0.5 g/cc and 0.7 GPa. The vapour side improves while the critical region moves away from Kerley. Both are reported; nothing is tuned.

### A5 (2026-12-06 01:00 UTC+8): source = semi-empirical option (c) of §3 ("A"), adopted on the user's instruction after G1 failed under A2 and under the post-G1 A4
No plume image has been viewed. The design was posted as docs/draft_A_source.md (b911bb6); it is fixed here before any A run.
1. **Removed mass per ring:** m(r) = ρ0 d(F(r)).
   - d(F): piecewise-linear in ln F through (0.24 J/cm², 0) (R1 threshold) and the R2 points, made monotone by isotonic regression on the full R2 set (the scatter above 9 J/cm² is not used for the experiment's range).
   - F(r) = F0 exp(−2r²/w0²), F0 = 2E/(π w0²), E = P / 1 kHz, w0 ∈ {27, 31, 32} µm, P ∈ {10, 30} mW.
   - The 1064 nm d(F) is used at 1030 nm unchanged (stated limitation).
2. **Peak state of each removed Lagrangian cell (z0 < d):** the first-principles 1D run (A2 member, v2 optics) at that ring's fluence. Each cell takes the state (ρ, e_lattice + e_electron) at the time of its maximum specific internal energy.
3. **Isentropic release to 1 bar** on the same EOS member:
   - the vapour fraction x is the lever rule where the isentrope meets the binodal (x = 1 if it passes above the critical point and stays gas);
   - the directed speed is u = [2 (h_peak − h_1bar)]^{1/2}, the upper bound. The declared bracket is f_u ∈ {0.5, 1} of the enthalpy drop.
   - The electrons are equilibrated into the lattice at the peak state (T_e = T_l, energy conserved).
4. **Handoff:** per ring, vapour mass x·m with speed u → PLUTO gas; condensed mass (1 − x)·m → NP phase, with the §4 T_p brackets.
5. **Labelling:**
   - every result says "semi-empirical source (A); G1 failed (first-principles removal ×0.3–0.5 of measured)";
   - the ratio m_A / m_first-principles is reported per ring.

#### A5.1 (2026-12-06 01:25 UTC+8, before any A result was produced or compared)
The directed-speed rule of A5 §3 is corrected from u = [2(h_peak − h_1bar)]^{1/2} (steady-flow Bernoulli) to **u = [2 f_u (e_peak − h_1bar)]^{1/2}**.
- A finite layer expanding against the 1-bar ambient has kinetic energy e_peak − e_final − p_amb v_final = e_peak − h_final, by energy conservation.
- The peak flow work p_peak v_peak (several GPa × v0, ~10% of the drop) is internal to the layer and must not be counted.
- Found during the self-check while the first A build was running. That build was stopped and restarted; none of its output was used.

### A6 (2026-12-06 01:35 UTC+8): blinding note and change of priority (user instruction)
**What Claude was told (no image has been viewed by Claude):** the user, who has looked at the experimental images, reported that
- at pulse n = 1 the plume is weak;
- it becomes more pronounced over n = 2, 3, … and reaches a steady state;
- the user suspects that the plume morphology is linked to the LIPSS formed on the surface.

**Consequences for the blinding (§0):**
- Any statement made from now on about the pulse-number dependence of the plume (weak at n = 1, growth, saturation) is **not blind**, and will be labelled so.
- The quantitative n = 1 image metrics (§6) remain unseen. They stay blind, and the §6 reading rules are unchanged.

**Change of priority (user):** until the images and metadata arrive, the work is organised around the experiment:
1. the multi-pulse evolution (incubation, surface and absorptance change, LIPSS, crater accumulation);
2. whether the ns-model ingredients carry over (in particular, a crater deep enough to shape the plume);
3. an image-analysis pipeline for pulse-number series.

The single-pulse source (A, A5) stays as the n = 1 input.

### A7 (2026-12-06 02:15 UTC+8): pulse-n source brackets for P4, before surface data. Not blind to the n-trend (A6); no image viewed
Pulse n is the n = 1 source A on a modified surface, through declared brackets only:
1. **Removed depth:** d_n(F) = d1(F · a_n · n^{1−S}), with S = 0.896 (incubation from R1 + Zheng 2014, same laser and alloy) and a_n = A_n/A_1.
2. **Absorptance ratio:** a_n = 1 + (a_sat − 1)(1 − e^{−(n−1)/n_L}), a_sat ∈ {1, 1.5, 2} (RCWA table: ripples 0, ~120, ~180 nm deep for LSFL at Λ 0.8–0.9 µm), n_L ∈ {3, 10}. To be replaced by the measured reflectance or by RCWA with the measured Λ and h(n).
3. **Thermodynamic state of the removed cells:** taken from the first-principles runs at the absorbed-equivalent fluence F · a_n. Incubation is not applied: it lowers the removal threshold, not the deposited energy.
4. Everything else as A5/A5.1.
5. **Reported:** per-pulse vapour and condensed mass, mean speeds, KE for n = 1, 2, 3, 5, 10, at P = 10 and 30 mW, w0 = 31 µm, EOS-L, f_u = 1.
6. **Label:** "estimate with declared brackets; the n-trend is not a blind prediction".

### A8 (2026-12-13 01:00 UTC+8): P2 v1, single-pulse (n = 1) plume and synthetic camera frames. Declared before any plume run; no experimental image has been viewed
Goal set by the user (2026-12-13): synthetic side-view camera frames of the single-pulse plume under the experimental conditions, delivered by 2026-12-14 14:00 UTC+8. v1 is a reduced-scope version of §4–§5. Every reduction below is a declared limitation, not a tuned choice.

**1. Source and handoff (t_h = 0.5 ns), from A5/A5.1 and the handoff draft (src/lipsim/source/handoff.py):**
- Rings, mass per ring, vapour fraction x, release temperature T_f and directed speed u = [2 f_u (e_peak − h_1bar)]^½ from source A, EOS-L, n = 1.
- Each removed mass element flies ballistically along +z: z = u t_h. Its vapour mass x·dμ goes to the (r, z) cell, spread radially over the ring area.
- Cell state, conservative:
  - ρ = ρ_v + ρ_air (ambient air already in the cell is kept);
  - Y = ρ_v / ρ;
  - v_z = momentum / (cell mass);
  - internal energy = m_v e(ρ_v-share, T_f, Y=1) + m_air e_air(293 K) + the kinetic energy of the velocity spread inside the cell (thermalised), from the LTE table;
  - T and p by inverting the LTE table at (ρ, e, Y).
- The condensed part (1 − x) is not put in the gas. Its mass, positions, speeds and T_f are written out for a later NP phase.

**2. Plume (PLUTO 2D axisymmetric, r–z, LTE):**
- Ti6Al4V–air LTE tables v1 (results/tables/psTi_tables_v1: Saha + NASA-9 molecules incl. TiO, TiO₂, AlO, VO).
- Transport fields added with the ns v1 models and Ti parameters registered at grade C (same rule and grade as the Cu values):
  - κ: electron (NRL ν_ei + e–neutral) + heavy (hard spheres);
  - D (Fick, metal vs air);
  - dh/dY.
- NEC: thin (baseline) with the ns limiter; trap as the bracket.
- No gas-phase laser absorption (the pulse is over before t_h). No mass source after t_h.
- Flat reflective wall at z = 0 (n = 1: no crater, §A7 / multipulse note). Ambient: 1 atm air, 293 K. Outflow at the outer boundaries.
- **Staged domains with conservative remap (ns v1y method, scripts/farfield_setup.py):**

| Stage | Time | Domain (r × z) | Cells |
|---|---|---|---|
| S1 | 0.5 → 10 ns | ≥ 100 µm × 150 µm | uniform 50 nm core |
| S2 | 10 ns → 1 µs | ≥ 0.8 mm × 0.8 mm | uniform 0.5 µm core, stretched outside |

  Exact grids go in the run cards. Output cadence ≤ 2.5 ns for imaging.
- **Members:**
  - P ∈ {10, 30} mW × f_u ∈ {1, 0.5}, w0 = 31 µm;
  - brackets at 30 mW, f_u = 1: NEC trap; w0 = 27 µm;
  - resolution member: S1 at 100 nm and S2 at 1 µm (G2: < 5% change in L, σx, σz, centroid).
- Not in v1: the NP phase and its light (§4); EOS-H (A5 found ≤ 3% difference in vapour fraction and speeds once the mass is fixed).

**3. Synthetic camera frames:**
- Lines of Ti, Al, V, N, O, Ar (I–II, NIST) with LTE populations from the tables; Doppler profiles; Stark broadening off (no Ti Stark data); Kramers ff + hydrogenic recombination continuum consistent with props_ti.
- Thin and self-absorbed transfer along chords through the axisymmetric shells.
- Not in v1 (declared): TiO α and AlO B–X band emission (§5); NP continuum.
- **Camera:** the same side-view system as the ns experiment (user, 2026-12-05), with the ns registry values as declared defaults until the ps metadata arrive:
  - gate 10 ns, frame t integrating [t, t + 10 ns];
  - filter scenarios a/b/c;
  - pixel scale and NA;
  - defocus scenarios.
- **Delays:** 10, 20, 30, 40, 50, 60, 80, 100, 120, 150, 200, 250, 300, 400, 500, 600, 700, 800 ns after the pulse. They are replaced by the experimental list when it arrives; that re-images saved snapshots and is not a model change.
- **Intensity:** frames are reported in absolute radiance (W m⁻² sr⁻¹ per pixel) and as an 8-bit rendering normalised to the series maximum (one gain per series, §6). No gain is taken from experimental images.

**4. Label:** "v1 synthetic frames: model prediction with declared limitations (no NP light, no oxide bands, ns camera defaults); not a comparison". The P3 comparison under §6 needs the images, the metadata and unblinding (§0).

### A8.1 (2026-12-13 20:45 UTC+8): fixes from astra 1213-psTi-A (NO-GO), before any production plume result was used
1. **Wall:** the target wall z = 0 is adiabatic (reflective, no conductive exchange). In lip_glue.c a source-table T_s ≤ 0 now disables the wall exchange; the zero source table has T_s = 0. Previously the zero value was raised to 293 K, which made a thermostatted wall.
2. **Diffusion velocity limiter:** uses the Ti6Al4V mean atomic mass 44.71 u (registry psTi_mean_atomic_mass), not Cu.
3. **Transport tables (runs/tables/psTi_tables_v1t2):**
   - The charge not carried by the exported ion stages, q_res = n_e − Σ z n_z, is assigned to ions of declared effective charge Z_res = 2 (bracket 1–3), entering Σz²n and the heavy-particle count as Ti-like ions.
   - Plume-relevant range (ρ 10⁻³–10² kg/m³, T ≤ 20 kK): q_res ≤ 2% of n_e at Y ≤ 0.5 and ≤ 15% at Y = 1, 10⁻³ kg/m³. It is large only at ≥ 30 kK.
   - dh/dY at fixed p,T: three-point non-uniform derivative in Y. A neighbour is used only when the node pressure lies inside its tabulated range; otherwise one-sided. Counts: 116 964 central, 28 864 one-sided, 318 nodes set to 0.
   - Metal oxides are a pseudo-species closure, counted with the metal (stated).
4. **Handoff:**
   - The vapour internal energy is evaluated at the cell-mean release temperature, M_v e(ρ_v, ⟨T_f⟩_m, 1). This is a declared averaging, not a sum over parcel states.
   - The initial pressure is the absolute table pressure p(ρ, T, Y).
   - The total energy of the initial state is recorded (handoff_meta E_total_domain_J) and checked against PLUTO's first budget row.
5. **Per stage:** metal mass, z-momentum and excess total energy are checked after each remap load. The 5 ns snapshot must pass farfield_setup's undisturbed-boundary test (10⁻³ in p on both outer faces).
6. **Stage extents, frozen for v2 production:**

| Stage | Time | Domain | Cell |
|---|---|---|---|
| S1 | 0.5 → 5 ns | r 0–80 µm × z 0–60 µm | Δr 0.4 µm, Δz 0.05 µm, uniform |
| S2 | 5 → 50 ns | 0–300 µm × 0–300 µm | 0.5 µm uniform |
| S3 | 50 → 1000 ns | 0–1200 µm × 0–1200 µm | 2 µm uniform to 600 µm, 4 µm beyond |

7. **Resolution check (G2 in v1):** at 30 mW, f_u = 1, S2 and S3 are repeated with doubled cells from the same S1. The change in L(t), σx, σz and centroid of the band-b frames is reported. The existing §3 G2 items (shock radius, < 3% drift) are reported where computable.
8. **Members in v2 production (local, serial, because the workstation path is blocked by the commit permission):**
   - P ∈ {10, 30} mW × f_u ∈ {1, 0.5}, w0 = 31 µm, NEC thin.
   - The NEC-trap and w0 = 27 µm brackets follow if time allows; if they do not, that is stated.

### A8.2 (2026-12-13 21:00 UTC+8): extra bracket members, no result seen yet
The user asked for all workstation cores to be used. The spare capacity goes to members of the bracket types A8 already declares; no new physics:
- NEC trap at 10 mW;
- w0 = 27 µm at 10 mW;
- w0 = 32 µm at 30 mW.
Members T002 M7–M9.

### A8.3 (2026-12-13 21:10 UTC+8): limitation recorded from astra 1213-psTi-C, no result seen
- Source A's release (semi_empirical.Release) treats a peak state recorded inside two-phase coexistence as homogeneous: T_equil inverts the homogeneous e(v, T) and the entropy is evaluated at the mean volume.
- This affects T_f and the vapour fraction of such cells. The frozen P2 v1 members keep it, as a declared limitation of source A v1.
- A two-phase fixed-(v, e) inversion is a follow-up and needs its own amendment.

### A8.4 (2026-12-14 03:00 UTC+8): finer resolution member, after the coarse/standard comparison was seen
- The G2 comparison (A8.1 §7) at 10–40 ns, filter b, self-absorbed, in focus, gives standard (0.5 µm) / coarse (1 µm) integrated radiance 1.18–1.24 and peak radiance 1.18–1.38. That exceeds the 5% criterion, so the frames are **not yet grid-converged**.
- Numerical check only, no physics change: a finer member M1f is added, from the same M1 S1, with S2 at 0.25 µm and, if time allows, S3 at 1 µm.
- The three resolutions are reported side by side. No extrapolated "converged" frame is constructed unless the three show a monotone trend; any such extrapolation is labelled as one.
- A8.4 addendum (03:55): the workstation has 32 idle cores, so the same finer member is also run at 10 mW (M2f, from M2 S1). Numerical check only.

### A9 (2026-12-14 08:40 UTC+8): condensation and nanoparticles (P2 v2). Approved by the user ("同意做冷凝和纳米颗粒模型"); written before any v2 result
**Motivation (v1 diagnostics, no experimental image seen):**
- The metal-mass-weighted plume temperature stays at 2.5–3 kK from 10 to 800 ns, below the 1-bar boiling point of Ti (3560 K).
- The v1 LTE gas table cannot condense, so the vapour stays supersaturated and keeps emitting atomic lines.
- Source A also puts 43–55% of the removed mass in a condensed part that v1 leaves out of the gas.

**1. Bracket by two limits.** No new free parameter:
- **(N) no condensation** = P2 v1 (A8), as already computed.
- **(E) instantaneous local equilibrium condensation** (this amendment). The truth lies between N and E. Kinetics (nucleation/growth) is a later amendment, written only if the N–E envelope does not discriminate.

**2. Equilibrium with pure condensed phases (E).** The Ti6Al4V–air equilibrium of A8 (Saha + NASA-9 molecules, element-potential dual method) is extended by pure condensed species with NASA-9 (Glenn) Gibbs energies, grade B:
- metals Ti, Al, V (crystal and liquid phases);
- oxides TiO, TiO2, Ti2O3, Ti3O5, Al2O3, VO, V2O3 (crystal or liquid).

At each T the most stable available phase of each compound is used.

Equilibrium condition: the constrained maximum of the dual function D(λ) subject to Σ_e ν_je λ_e ≤ ln S_j(T) for every condensed species j. ln S_j is the saturation product of neutral atoms in number-density units:
- ln S_j = [g_j,cond − Σ_e ν_je g_e,gas]_NASA (G/RT) − Σ_e ν_je ln(kT/p°).

The Lagrange multipliers are the condensed amounts N_j ≥ 0. They are solved by an active-set Newton method on the KKT system.

Other declared choices:
- **Pure phases**: no solution model; Raoult mixing is not included and is stated as a limitation.
- **Pressure**: condensed matter adds no pressure and occupies no volume (volume fraction ≪ 1 is checked and reported).
- **Energy**: condensed species carry the NASA enthalpy difference relative to the gas atoms on the existing energy reference, so latent heat is released to the gas automatically.
- **Single fluid**: particles move with the gas (no slip; nm–100 nm particles, Epstein stopping time ≪ 1 ns at 1 atm) and share the gas temperature.

**3. Tables v2e.** Same grid as v1. New fields:
- condensed number densities n_c_<species>;
- condensed metal mass fraction;
- NP volume fraction f_v, from the condensed densities registered as grade C.

eos.bin (e, p, n_e) is rebuilt with the condensed phase. Transport is recomputed from the gas-phase composition. NEC (gas emission only, used in PLUTO's cooling) is recomputed from the gas phase. The NP radiation loss is included in the PLUTO cooling field as 4π κ_NP B (Planck-mean over the band 300–1100 nm, thin), so cooling and imaging use the same NP emissivity.

**4. NP light in the camera.**
- Rayleigh (small-particle) absorption, independent of size: κ_λ = (6π/λ) f_v Im[(m²−1)/(m²+2)].
- Emission j_λ = κ_λ B_λ(T), with T = the gas temperature.
- It is added to the atomic lines and continuum in the same self-absorbed transfer.
- m = n + ik at ~500 nm, registered with a bracket:
  - liquid/solid metal (Ti-like) for the metal phases;
  - oxide values for the oxides (TiO2: weakly absorbing; bracket on k).
- The NP and atomic contributions are reported separately per frame.

**5. Handoff (E).** All removed mass of source A (vapour and condensed parts) goes into the gas cells at t_h, each part with its own ballistic position and speed. The internal energy is m e_v2e(ρ_part, T_f, Y=1), and the v2e table then sets the phase split. Mass, momentum and energy budgets are as in A8.1.

**6. Members (E).**
- First M1e (30 mW, w0 31, f_u 1) and M2e (10 mW, same).
- Then, if time allows, f_u 0.5 at both powers.
- Same stages, grids, camera and delays as A8.1. The N limit is the existing M1/M2.

**7. Reading.**
- The frames are shown as the N–E envelope.
- A frame feature counts as robust only if it appears in both limits.
- The brightness decay and plume size versus time are reported for both.

### A9.1 (2026-12-14 10:00 UTC+8): fixes from astra 1214-psTi-F (NO-GO), before any v2 run
1. **NP cooling:**
   - The Planck integral is taken over the declared 300–1100 nm band only.
   - NP cooling becomes a bracket, chosen by the existing NEC_LIMIT switch:
     - NEC_LIMIT 0 = gas thin + NP thin (maximum-loss case);
     - NEC_LIMIT 1 = gas with trapped resonance lines and no NP loss (minimum-loss case).
   - Members M1e/M2e use NEC_LIMIT 0. Twins M1e-t/M2e-t with NEC_LIMIT 1 are added when cores allow.
   - The test row quoted in the review used ρ = 10 kg/m³ (log10 ρ = 1). The f_v ≈ 2.1–2.5e-3 there is consistent with the condensed-density bound.
2. **Solver:**
   - The barrier result only proposes the initial active set.
   - The KKT system on the active set is solved directly with Jacobi and constraint-row scaling.
   - Phases with negative amounts are removed; violated inactive phases are added.
   - The element potentials of starved elements (gas share < 1e-12) are projected onto the active saturation equalities.
   - Acceptance requires, checked independently:
     - element balance ≤ 1e-8;
     - active saturation equalities ≤ 1e-5 in ln S;
     - inactive feasibility ≤ 1e-6;
     - N_j ≥ 0.
   - Otherwise the node fails. Table rows are computed from hot to cold, with the last converged assemblage as a continuation hint.
   - Failed nodes are filled as in v1 and recorded in cond.bin `failmask`.
   - Each member reports the fraction of metal mass in cells whose interpolation stencil touches a failed node.
3. **Handoff:** the internal energy is deposited extensively, Σ_i m_i e(ρ_cell, T_f,i, 1), with ρ_cell the deposited density of the parcel's cell. The loaded-versus-handoff total energy check of the chain is kept.
4. **Reading:** N and E are reported as two scenarios, not as proven bounds on the condensed mass or the brightness. Lagging evaporation on reheating can exceed E's equilibrium inventory.
- A9.1 addendum (astra 1214-psTi-F2, conditional GO):
  - Element-balance acceptance ≤ 1e-8 applies to nodes with condensed phases. Gas-only nodes keep the v1 acceptance of the gas solver (≤ 1e-7).
  - The builder writes a validation block to the manifest: non-finite, non-positive and non-monotone e/p counts, and failed-node counts in total and above 1500 K.
  - Members start only if the EOS validation counts are zero.
  - `np.trapezoid` is replaced by `scipy.integrate.trapezoid` (NumPy 1.26 compatibility).

### A9.2 (2026-12-14 13:40 UTC+8): fixes from astra 1214-psTi-H. The first v2 (E) members are superseded and rerun
1. **Imaging:** the condensed fields Efv_np and fv_np are interpolated LINEARLY (zero-aware). With log interpolation and a zero floor they vanished across phase boundaries: 2.7e-6 → 7e-54 at 1 kg/m³, 4200 K. The NP light of the first v2 frames was therefore strongly underestimated.
2. **Tables v2e_t2** (scripts/p2/fix_np_fill.py):
   - At failed nodes, the condensed fields are refilled linearly.
   - nec_np is recomputed from the refilled Efv_np with the declared band integral.
   - The gas part of the thin NEC is refilled separately, and nec_thin = gas + nec_np holds everywhere (checked).
   - Before the fix, 500 plume-box nodes had nec_np > nec_thin.
3. **Sound speed:**
   - The Gamma1 ≥ 1 bound in pluto/lip/lip_tables.c holds only for reacting ideal gases. The two-phase equilibrium sound speed is lower (Gamma1 ≈ 0.06 at 30 kg/m³, 2500 K, Y = 1), and the bound overestimated c by ~4x.
   - Condensing tables now carry g1min.txt with a numerical floor of 0.01. v1 tables have no file, so the default stays 1.
4. **Consequence:** the members M1e–M4e, M1e-t and M2e-t computed with the v2e_t tables and the old executable are SUPERSEDED. Their frames (sent 13:00 as preliminary) are not used for conclusions; they are rerun with v2e_t2 and the rebuilt executable.
5. **Exposure metric:** the failed-stencil metal-mass fraction is kept. Interpolation-weighted exposure, weighted by metal mass and by emissivity, is added in the next diagnostic pass.

### A9.3 (2026-12-14 21:00 UTC+8): v2.1 condensation tables and coupling, after astra 1214-psTi-I and the late-time exposure (S3 failed-stencil metal mass 34% mean, 52% max). The A9.2 members are kept as v2.0, preliminary
1. **Cold nodes:**
   - When the KKT polish fails (also with the continuation hint), a constrained trust-region solve (scipy trust-constr on −D with the linear saturation constraints) proposes the active set, which the KKT polish then makes exact (same acceptance tests).
   - If that also fails at T ≤ 1000 K and oxygen suffices to oxidise all metal to TiO2, Al2O3 and V2O3, the fully oxidised cold limit is used. In that limit, the gas is air with the oxygen used up removed; the metal atoms are taken in their ground state; the condensed energies are as A9 §2. These nodes are flagged failmask = 2 and counted separately; they are not failures.
   - Coarse sample (225 nodes, 300–6000 K): failures drop from 45 to 12. The rest are all O-poor (Y = 0.6) at ≤ 700 K.
2. **NP cooling at the query state:**
   - opt.bin nec_thin/nec_trap are gas-only. opt.bin carries Efv_np.
   - PLUTO adds 6π Efv_np(ρ, T, Y) I_band(T) to the NEC_LIMIT 0 loss, with Efv_np linearly interpolated (zero-aware) and I_band(T) = ∫ B_λ/λ over 300–1100 nm (tabulated at init).
   - So the NP loss is never interpolated in log across a phase boundary. Imaging uses the same Efv_np interpolation.
3. **Sound speed:** c² = p_ρ|T + (p_T/e_T)(p/ρ² − e_ρ|T) from the interpolated table (conservative closure, no thermodynamic-identity assumption). The Gamma1 floor stays g1min.txt (0.01 for condensing tables).
4. **Setup:** setup_ti validates the table bundle before writing anything:
   - an E member needs cond.bin and g1min.txt;
   - an N member must not use a condensing bundle;
   - the output directory must be empty.
5. **Failed nodes:** condensed fields at failed nodes are filled linearly in T; validate_tables checks the failmask and the axes. failmask = 2 (cold limit) is not counted as failed in failed_stencil.
6. **Members v2.1:** M1e, M2e, M3e, M4e, M1e-t, M2e-t rerun with tables v2e3 and the rebuilt executable. A phase-crossing shock/rarefaction smoke test, comparing the solver's c with the closure c along the path, comes first.

- A9.3 addendum (astra 1214-psTi-J, NO-GO → fixed before any v2.1 table):
  - The cold-limit energy now uses the same per-atom accounting as the solved branch, including the neutral-atom mean excitation of the metals and the bound O. At (1 kg/m³, 900 K, Y = 0.01) the two branches agree to 1e-11 in e and p, and a test is added.
  - The cold limit is a **restricted-phase** cold limit (TiO2, Al2O3, V2O3). V2O5 is not in the phase set, although NASA data favour it above ~2e-9 bar O2 at 1000 K.
  - trust-constr amounts are the positive part of the multipliers; non-finite proposals are rejected.
  - Release gates: validate_tables exits non-zero on any bad EOS count or on a v2.1 schema mismatch (Efv_np identical in opt.bin and cond.bin, finite, ≥ 0). setup_ti checks g1min = 0.01 and the Efv_np field.
  - The smoke step adds scripts/p2/c2_crossing.py. It compares the solver's c (raw and clipped) with the closure evaluated on direct equilibrium states along T paths across the condensation boundary.
