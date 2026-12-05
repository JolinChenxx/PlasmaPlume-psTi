# Briefing for independent analysis (2026-12-xx): migrating the ns-Cu plume model to 10 ps laser ablation of Ti6Al4V (LIPSS, multi-pulse)

You are asked for an independent expert analysis and plan. All the information you need is below; you cannot run code or open files. Be quantitative where you can, and say clearly what you are unsure of.

## 1. What exists: the adopted ns model (Cu, Chen et al. LPR 2025, Fig. S4)
- **Solver:** PLUTO 2D axisymmetric, single-temperature LTE, tabulated EOS and opacities for a Cu–air mixture.
  - Cu to Cu IX, N/O/Ar atoms and ions, N₂/O₂/NO, Debye–Hückel lowering; T up to 3e5 K.
  - HLLC, thermal conduction, optically thin NEC radiation (with a limiter), Cu mass-fraction tracer.
  - Domain 1.2 × 1.5 mm, open boundaries, graded grid (0.25 µm cells near the face).
- **Source (ns-specific):** 1064 nm inverse bremsstrahlung + photo-ionisation in the gas along each column. The remainder reaches a per-ring 1D thermal target model: enthalpy method, A(T) from optical constants + Drude, Clausius–Clapeyron, Knight Knudsen layer with back-pressure. Picard-coupled to PLUTO. A growing crater with conservative walls follows the melt history. Droplets (v1r).
- **Synthetic imaging:**
  - LTE band-b emission (510 ± 12 nm: Cu I/II, N, O, Ar lines from NIST + Kramers continuum), Doppler/Voigt lines with self-absorption, Abel side view;
  - defocus disk PSF (R = 218 µm, NA 0.4, focus on the camera-side front edge), 10 ns gate, one 8-bit gain per series;
  - metrics: L (total brightness), σx, σz, σz/σx, centroid, peak lift.
- **Results:** experiment's 80–300 ns plume and Fig. 3d shock reproduced within the pre-declared rules: shock log-RMSE 0.08; σz 94–128 µm against 144–153 µm, the residual partly instrumental. The supervisor considers it "very good".
- **Project rules, which carry over:**
  - no parameter is tuned to the comparison data;
  - every new mechanism is pre-registered with a reading rule before results;
  - inputs are graded by source quality;
  - instrument quantities that cannot be fixed independently are declared brackets, not fits.

## 2. The new experiment (images of the plume will be sent later; simulation work starts now)
- **Laser:** 1030 nm, **10 ps** (confirmed; the user first called it "fs"), Gaussian beam, w0 (1/e² radius) about 31 µm.
  - **Supervisor's note:** w0 is uncertain, "27–32 µm, think of it as ~30 µm". Use the **power** as the input and avoid the fluence where possible.
- **Power and pulse:** 5, 10, 15, 20, 30, 40 mW at 1 kHz, so E = 5–40 µJ per pulse.
  - The table's fluences 0.33–2.64 J/cm² equal the **peak** fluence 2E/(πw0²) at w0 = 31 µm.
  - Peak intensity ≈ 3e10–2.5e11 W/cm². At w0 = 27 µm both are 1.32× higher.
- **Target:** Ti6Al4V (Ti with 6 wt% Al and 4 wt% V), presumably polished. LIPSS fabrication.
- **Ambient:** air, 1 atm (confirmed).
- **Protocol:** a fixed spot is hit repeatedly (1 kHz). The question is how the plume morphology at 0–~800 ns after arrival changes from pulse 1 to pulse n. Our job is to reproduce the experimental images in simulation.
- **Imaging:** the user says it is the same side-view system as in the ns experiment. The author confirmed it as a cooled CCD with NA 0.4 for the ns work; the filter and band are to be confirmed and band b is assumed. Gate, delays, single-shot or averaged, and which n were imaged: unknown for now.
- **Initial scope:** 1–2 powers first (user).

## 3. Points we see (to check, extend or correct)
- **No laser–plume coupling:** 10 ps ≪ any plume time. The expansion during the pulse is about 0.1 µm, so the whole ns-specific gas-absorption and Picard machinery is irrelevant. The laser energy A·E goes into a ~10–100 nm surface layer of the target.
  - Optical penetration of Ti at 1030 nm is about 20–30 nm. The thermal diffusion length in 10 ps is about 10 nm. The electron–phonon coupling time of Ti is ≲ 1 ps, so single-temperature is plausible.
- **Ablation mechanism:** at 2–20× the single-pulse threshold (Ti ~0.1–0.3 J/cm² for ps; lower after incubation) it is likely phase explosion / spallation of a superheated layer. This produces atoms and ions plus a large nanoparticle fraction, not Knudsen-layer evaporation. The Knight-layer target model does not apply.
- **Scales:**
  - if ~10–30% of E ends in the gas, the blast wave reaches ~150–200 µm at 100 ns and ~350–450 µm at 800 ns (Sedov), approaching pressure balance at ~0.5 mm;
  - plume luminosity is probably short-lived for atoms and ions (≲ 100–200 ns), later possibly dominated by hot nanoparticles (continuum).
- **Material data needed:** Ti/Al/V levels and lines (NIST), Saha tables for the Ti6Al4V–air mixture, Ti optical constants at 1030 nm (A ≈ 0.4–0.45 for a flat surface), and a wide-range EOS (critical point of Ti ~ 1e4 K?).
  - Band b contains strong Ti I lines (498–506, 517–521 nm).
- **Multi-pulse n:** 1 ms between pulses, so the gas recovers and heat does not accumulate. Pulse-to-pulse changes come from the **surface**:
  - absorptance rising with roughness, LIPSS and oxide;
  - incubation lowering the threshold;
  - crater depth and shape;
  - possibly a residual nanoparticle cloud.
  Without measured surface data, n is a set of declared brackets, not a fit.

## 4. Please answer
1. **Physics:** which processes must the ps-Ti model contain to predict the plume morphology at 0–800 ns (side-view band emission), and which ns-model parts are dropped? Is single-T LTE adequate at 10 ps for the source, and for the plume?
2. **Source model, the central design choice:** how should the ablated mass and energy (vapour/plasma/nanoparticles, velocity and temperature distributions) be generated without free parameters?
   - Options: (a) 1D target hydrodynamics with a wide-range EOS over 0–1 ns, handed to PLUTO; (b) a thermodynamic "superheated layer → phase explosion at ~0.9 T_c" initial condition from A·F(r); (c) other.
   - Which EOS and material data are available and citable for Ti or Ti6Al4V?
3. **Multi-pulse:** what is the minimum honest way to represent pulse n? Which measurements should we ask the experimenters for (crater depth or volume per pulse, reflectance or absorptance vs n, LIPSS period, ablation rate)?
4. **Nanoparticles:** do they matter for 0–800 ns band-b images, and how can they be bounded without tuning?
5. **Imaging:** what changes in the forward model (lines, continuum, PSF, gate)? Which experimental parameters must we obtain?
6. **Which 1–2 powers to start with,** and why?
7. **A phased plan** with go/no-go gates, rough effort (cloud code days, workstation core-hours), and the main risks, including where tuning could creep in and how the w0 = 27–32 µm uncertainty should be carried.
