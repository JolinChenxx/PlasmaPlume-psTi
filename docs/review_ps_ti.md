# Consolidated review 2026-12-05 (astra high, carbon high, Claude) and decision: migrating to 10 ps ablation of Ti6Al4V (LIPSS, multi-pulse)

**Sources:**
- docs/analysis_ps_ti_claude.md, committed before reading the others (c6e2f570);
- docs/analysis_ps_ti_astra.md;
- docs/analysis_ps_ti_carbon.md;
- brief: docs/brief_ps_ti.md.

**User confirmations (2026-12-05):** pulse 10 ps (the table rules); 1 atm air; same side-view imaging system as the ns experiment; 1–2 powers first. Supervisor: power is the input, not fluence; w0 is "~30 µm" with 27–32 µm uncertainty.

## 1. Agreement
| Point | Claude | Astra | Carbon | Verdict |
|---|---|---|---|---|
| Drop gas-phase laser absorption, Picard and Knight evaporation | yes | yes | yes (I0 two orders below breakdown) | **Unanimous** |
| Keep PLUTO 2D LTE hydro, conduction, NEC and the imaging chain; replace the Cu data with Ti/Al/V | yes | yes | yes | **Unanimous** |
| The **source** is the central uncertainty; build (a), a per-ring 1D target hydro over 0 → ~0.5–1 ns handed to PLUTO as fluxes or initial conditions; (b) and (c) only as checks | yes | yes | yes ("naive (b) violates energy conservation": 44–88 MJ/kg at 20–40 mW, so supercritical) | **Unanimous** |
| Two EOS as a declared bracket (Ti critical point unmeasured) | yes | yes (Kerley 2003, Ti and Ti6Al4V) | yes (T_c ≈ 12.0 against 14.5 kK; FEOS/QEOS; Levashov; Lomonosov) | **Unanimous** |
| Independent gate before any plume comparison: blind reproduction of the literature single-pulse threshold and ablation depth | within 2× | yes (removal and flight data) | within ±30% | Unanimous (tolerance: see §3) |
| Nanoparticles carry a large share of the mass and must be booked in the source; their light is bounded, not fitted | yes | yes | yes (50–85%; Rayleigh opacity; T_p brackets) | **Unanimous** |
| Pulse n = n = 1 physics on the measured surface after n−1 pulses; without data, declared brackets only | yes | yes | yes (States I/II/III) | **Unanimous** |
| w0 = one locked bracket {27, 30/31, 32} µm across all (P, n), E = P/f as input, never chosen by fit | yes | yes | yes (Liu D²–ln E can narrow it) | **Unanimous** |
| The ns PSF (218 µm disk) would wipe out a 50–250 µm plume; the focus position and a depth-resolved PSF are first-order | yes | yes | yes | **Unanimous** |
| Heat accumulation at 1 kHz is negligible | yes | estimate it | yes (ΔT ≈ 20 K) | 2 + check |

## 2. Points raised by one reviewer, and my assessment
1. **TiO α-system (head at 516.7 nm) and AlO B–X (507.9–512.3 nm) inside band b, from exothermic oxidation in the contact shell (Carbon; Astra mentions TiO bands).**
   - **Accepted. This is the most important addition to our brief.** Cu had no comparable band.
   - Add TiO, TiO₂, AlO and VO to the EOS (NASA Glenn polynomials) and the bands to the imaging (ExoMol line lists, filtered to the band).
   - Late light must be split three ways: atoms, oxide bands, particles.
2. **Two-temperature front end (Astra: reference; Carbon: cheap, recommended).** I had said it was not needed at 10 ps.
   - **Accepted:** τ_ep lengthens to 1–2 ps at high T_e, and A and P_e change by 15–25%.
   - Single-T stays as a check, adopted only if it reproduces the two-temperature mass and energy partition.
3. **Fragmentation is not given by an equilibrium EOS alone (Astra); binodal vapour quality at handoff partitions vapour and NP (Carbon).**
   - **Decision:** the vapour/condensed split at handoff is the binodal quality, fixed before any comparison. Spall uses a declared criterion (spinodal or Grady).
   - The phase partition is reported under both EOS. Astra's caution goes into the PREREG as a stated limitation.
4. **Counter-pressure: the Ti contact front stalls at 120–280 µm, with plume splitting (Carbon).** PLUTO handles this. It gives a prediction to check, not a model change.
5. **3D depth-resolved PSF plus grazing target-face reflection (Carbon; Astra: measure the PSF through depth).** Accepted for the imaging upgrade. The numbers wait for the metadata.
6. **Residual nanoparticle aerosol between pulses (Carbon: 2–8%).** Report as a bound for n > 1; no model.
7. **Option (c), measured removal and time-of-flight distributions as the source (Astra).** Kept as the fallback if the EOS route fails gate G1.

## 3. Decision (Claude; executed unless the user objects)
- **Powers: 10 mW and 30 mW, shot n = 1 first.**
  - All three reviewers chose 10 mW.
  - For the second, Carbon and I wanted a high-signal case away from threshold. Carbon's argument against 40 mW (melt and crater, the largest dense-plasma uncertainty) is accepted. Astra's 20 mW is the fallback if no 30 mW images exist.
- **Gate G1 tolerance:** threshold F_th(1) within ±30%, single-pulse ablation depth within a factor 1.5, against published 10 ps / ~1 µm Ti or Ti6Al4V data. This is fixed before any plume data are seen.
- **The phase plan below is adopted.** Every model element (EOS pair, vapour-quality rule, spall criterion, nanoparticle T_p brackets, oxide chemistry, PSF model, detection floor) goes into a PREREG section **before the experimental images are viewed**.

| Phase | Content | Effort (estimate) | Gate |
|---|---|---|---|
| **P0** Data and PREREG | Ti6Al4V registry (optics: Johnson & Christy / Palik; Boivineau liquid data; two-temperature G(T_e), C_e(T_e) from Lin et al. 2008; F_th literature); NIST Ti/Al/V levels and lines; NASA Glenn TiO/TiO₂/AlO/VO; ExoMol TiO/AlO band subsets; EOS route; PREREG | 2–3 cloud days | PREREG committed |
| **P1** Tables and source | Ti6Al4V–air LTE tables with oxides; 1D two-temperature + two-phase hydro per ring (two EOS, T_c ≈ 12 and 14.5 kK) to 0.5–1 ns; handoff (vapour → PLUTO, condensed → NP phase); isentrope check (c) | 5–7 cloud days, ~50 core-h | **G1:** threshold and depth vs literature; closure < 2%; < 5% change between 0.5 and 1.0 ns handoff |
| **P2** n = 1 plume | PLUTO at 10 and 30 mW × w0 {27, 31, 32} × 2 EOS + one convergence member (~13 runs to 1 µs); imaging upgrade (Ti/Al/V lines, TiO/AlO bands, NP envelope, depth-resolved PSF, gate integration) | 5–7 cloud days, ~600–1000 core-h | **G2:** < 5% grid shift in (L, σx, σz, R_s); closure < 3% |
| **P3** Comparison | Unblinded comparison with the n = 1 images under the PREREG metrics | 1–2 days after the images and metadata arrive | Pre-registered |
| **P4** Multi-pulse | States II/III from measured A(n) and craters | 4–6 days after the surface data arrive | Pre-registered |

- **Timeline:** n = 1 simulations at two powers ready in ~2.5–3 weeks. The comparison follows as soon as the images and metadata are in. Multi-pulse takes about another week once the surface data arrive.
- **Main risks:**
  - the source (EOS, vapour/NP split): two EOS and the G1 gate;
  - late light ambiguous between atoms, TiO and NPs: three-way split, reported unresolved if the envelope spans the data;
  - the PSF dominating a small plume;
  - A(n)/w0 degeneracy;
  - grid-dependent TiO mixing.

## 4. Requests (to the user and the experimenters)
1. **Imaging metadata:**
   - filter band and transmission curve;
   - focus plane (on the spot axis, or the front edge and its distance);
   - µm/px; gate width; the delay list and t = 0;
   - single-shot at pulse n or accumulated over pulses; raw bit depth (16-bit raw if possible);
   - gain per delay; a background frame.
2. **Which (P, n) were imaged:** is n = 1 included, and are there 10 and 30 mW (or 20 mW) series?
3. **Surface data vs n:** crater depth and profile (confocal or white-light) at the imaged (P, n); 1030 nm reflectance (integrating sphere) of the spot after n pulses; SEM.
4. **Single-pulse craters D² vs ln E (Liu method),** if available. They give w0 at the target to ±1 µm and F_th(1), which removes the main input uncertainty.
5. Laser polarisation relative to the camera's line of sight; exhaust or cross-flow; any shadowgraph or Schlieren (shock) data.
