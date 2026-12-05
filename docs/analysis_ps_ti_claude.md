# Independent analysis: Claude (commander), written before reading astra and carbon
Brief: docs/brief_ps_ti.md. Order-of-magnitude numbers are my own estimates, to be checked against data.

## 1. Physics: what changes, what stays
- **Deposition.** For Ti at 1030 nm (n ≈ 3.5, k ≈ 3.4; Johnson & Christy 1974):
  - flat absorptance A ≈ 0.43;
  - optical depth δ = λ/4πk ≈ 24 nm;
  - heat diffusion in 10 ps ≈ √(Dτ) ≈ 9 nm (D ≈ 8e-6 m²/s);
  - acoustic time δ/c_s ≈ 5 ps ≈ τ, so partial stress confinement: spallation near threshold, phase explosion above.
  - Ti's electron–phonon coupling is strong (g ~ 1e18 W m⁻³ K⁻¹, τ_ep ~ 0.1–0.5 ps), so single-T inside the target is accurate to ~τ_ep/τ ≈ 5%. **No two-temperature model is needed for 10 ps** (it would be for fs).
- **Energy density at 20 mW (F0 1.3 J/cm²):** A·F0 / 40 nm ≈ 1.5e11 J/m³ ≈ 34 MJ/kg. That is about 3× the Ti vaporisation enthalpy (≈ 9 MJ/kg + ≈ 1.5 heating). So the top tens of nm become supercritical fluid, and the layer below crosses the spinodal: phase explosion. Ablation depth is about δ·ln(F/F_th) ≈ 50–80 nm per pulse.
- **Mass and energy:**
  - ablated mass per pulse ≈ (πw0²/4) δ ln²(F0/F_th) ρ ≈ 0.3–1 ng, much less than the ns-Cu case;
  - energy in the gas: the plume's kinetic and thermal energy is probably 20–40% of A·E, so ~3–6 µJ at 20 mW;
  - Sedov (hemisphere, ρ0 = 1.2): R ≈ 130–160 µm at 100 ns and 300–360 µm at 800 ns; pressure balance at R0 = (E/p0)^{1/3} ≈ 0.3–0.4 mm. A domain of 1 × 1 mm is enough.
- **Dropped from the ns model:** gas-phase laser absorption (IB/photo-ionisation), the Picard loop, the Knight/Clausius–Clapeyron evaporation source, the growing crater during the pulse, and droplets as modelled for ns.
- **Kept:** 2D PLUTO LTE hydro, Saha EOS and opacity tables (extended to Ti/Al/V), conduction, NEC radiation, and the imaging pipeline (new lines).
- **LTE in the plume:** dense early (n_e ~ 1e25–1e26 m⁻³) is fine. After ~200 ns some lines fail McWhirter, as in the ns case: report the diagnostic, do not upgrade.

## 2. Source model (central choice)
- **Recommendation: (a) per-ring 1D Lagrangian target hydrodynamics,** the same architecture slot as the ns target model.
  - Single-T, heat conduction, Beer–Lambert deposition A·I(r,t) with δ, a wide-range EOS with liquid–vapour coexistence.
  - Run 0 to ~2–5 ns per ring (F(r) Gaussian). Pass the mass, momentum and energy flux through a fixed Eulerian interface to PLUTO's first cells as the time-dependent source; that slot already exists.
  - Phase explosion and spallation then follow from the EOS, without a threshold parameter.
- **(b) as a quick bracket before (a):** instantaneous isochoric heating of the layer with A·F(r)·e^{−z/δ}; material whose energy exceeds the 0.9 T_c (spinodal) enthalpy is ablated; its expansion is taken from a self-similar rarefaction. This is cheap and parameter-light, and it shows the plume's sensitivity to the source before (a) is built.
- **EOS:** the largest model-form uncertainty. Literature critical-point estimates for Ti range widely (roughly T_c 1.1–2.0e4 K).
  - Candidates: SESAME (LANL, access restricted?); ANEOS parameters for Ti, if published; Lomonosov / Fortov multiphase EOS for Ti; a soft-sphere / van-der-Waals-type analytic EOS anchored to liquid density, sound speed and two published critical-point estimates (grade C).
  - Carry two EOS as a declared bracket.
  - Ti6Al4V as Ti with Al/V as trace species in the gas phase. Liquid thermophysical data from Boivineau et al. (2006, Int. J. Thermophys.).
- **Independent verification, before any comparison with the plume images:** single-pulse ablation threshold and depth per pulse of Ti/Ti6Al4V at ~10 ps from published data (e.g. Neuenschwander et al. ps ablation rates; Mannion et al. 2004), within 2×.

## 3. Multi-pulse
- **n = 1 on a polished surface** is the only fully specified case, and it is the first deliverable.
- **For n > 1 the change is in the surface:**
  - absorptance A(n), which rises with roughness and LIPSS, possibly to 0.6–0.8;
  - incubation, F_th(N) = F_th(1) N^{S−1} with S ≈ 0.8 for Ti;
  - crater depth and shape: depth grows ~50–100 nm per pulse, so a few µm after tens of pulses. Plume confinement by the crater is the mechanism we already know matters, from the ns crater model;
  - redeposited debris or nanoparticles and oxide.
- **Honest representation:** pulse n = n = 1 physics with a measured surface state.
  - Crater profile after n−1 pulses, used as a wall, as in v1x4.
  - A(n) from a measured reflectance of the spot; without one, a declared bracket from A_flat to a literature value for LIPSS-covered Ti.
  - Never fit A(n) to the images.
- **Ask the experimenters:** crater depth and profile (profilometer or SEM cross-section) vs n; reflectance of the processed spot vs n; single-pulse threshold (D² vs ln E) or the number of pulses imaged; LIPSS period and orientation relative to the camera's line of sight; whether a debris or nanoparticle cloud persists between pulses at 1 kHz.

## 4. Nanoparticles
- For ps ablation a large part of the ablated mass leaves as nanoparticles (literature: often more than half). They are slow (~100 m/s, against 1e4 m/s for the atomic plume), so at 800 ns they are within ~50–100 µm of the surface, near the face.
- They glow thermally. At 510 nm, B(3500 K)/B(1.2e4 K) ≈ 3e-3 per unit emissivity. An optically thick particle cloud at the Ti boiling point can therefore compete with a cooled, thin atomic plume after ~200–400 ns. **It can dominate the late near-face light.**
- **Parameter-free bound:**
  - Upper: the cloud's projected area × B(T ≤ T_boil = 3560 K) × emissivity ≤ 1 (optically thick limit) within the 800 ns mass envelope.
  - Lower: zero.
  - If the upper bound is ≪ the plume light in the frames, nanoparticles are irrelevant. If not, the late frames are bracketed, not predicted.

## 5. Imaging
- **Lines:** Ti I dominates band b (multiplets at 498–506 nm and 517–521 nm, A ~ 1e7–1e8 s⁻¹). Ti II has a few lines; V I minor; Al I has none in band. Air N/O lines are weak at these energies.
  - NIST levels and lines are needed for Ti I–IV, Al I–III, V I–III (the download needs the user's approval).
  - Self-absorption of Ti I resonance-multiplet lines will be strong early.
- **PSF, gate, gain:** same chain if it is the same system, but the defocus d must be re-confirmed. The plume is smaller (~100–300 µm), so the 218 µm defocus disk would dominate σx and σz even more than for ns: **instrument limitation is a first-order risk.**
- **Must obtain:** filter band, gate width and delays, defocus or focus position, µm/px, whether a frame is single-shot or accumulated, which pulse numbers n, the background or face-row frame, and whether the "1st pulse" frames at different delays come from fresh spots.

## 6. Powers
**40 mW and 10 mW.**
- 40 mW: the brightest plume, best signal-to-noise, the regime farthest from threshold where the model is most robust.
- 10 mW: 2–3× the single-pulse threshold, the spallation / phase-explosion boundary, which tests the source model's threshold behaviour.
- If the images show 10 mW too faint, use 20 mW.

## 7. Phased plan (gates use model-internal or independent literature data only)
| Phase | Content | Effort | Gate |
|---|---|---|---|
| P0 | Data: Ti6Al4V registry (optical constants, thermophysics, critical point); NIST Ti/Al/V download; Saha tables for Ti6Al4V–air; band-b line list; imaging smoke test | 2–3 cloud days, ~20 core-h tables | Tables pass the same verification suite as Cu |
| P1 | Source: (b) quick bracket, then (a) 1D ps target hydro with two EOS | 3–5 cloud days, ~50 core-h | Threshold and ablation depth vs literature within 2×; energy closure < 1% |
| P2 | 2D PLUTO plume, n = 1, 2 powers × w0 {27, 30, 32} × 2 EOS, to 1 µs | 1–2 cloud days, ~300–600 core-h | Mass/energy closure; Sedov sanity; grid convergence member |
| P3 | Imaging and comparison when the images arrive; nanoparticle upper bound | 1–2 days | Pre-registered metrics as for S4 |
| P4 | Multi-pulse with measured surface state (crater wall, A(n)) | 2–4 days after the data arrive | Pre-registered |

- **Total:** about 2–3 weeks to n = 1 for two powers with imaging, plus P4.
- **Risks:**
  - EOS choice as hidden tuning: fix two before any comparison;
  - the nanoparticle fraction;
  - A(n) for n > 1;
  - the instrument PSF dominating a small plume;
  - w0: carried as a declared bracket {27, 30, 32} µm with power as the input; never pick the w0 that fits.
