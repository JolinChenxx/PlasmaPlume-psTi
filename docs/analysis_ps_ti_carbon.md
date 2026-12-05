# Independent analysis: gemini-4-carbon high (desk PC), 2026-12-05. Condensed faithful summary
Thread: https://app.t3.codes/threads/3df5c583-38c1-4eb0-9e12-1f3bf05e6821/mcp%3A120d0f61-545a-4ef5-bf66-2776de0238e9 (brief: docs/brief_ps_ti.md)

## 1. Physics
- **Drop:**
  - gas-phase absorption and the Picard loop: I0 = 3e10–3.3e11 W/cm² is ~2 orders below clean-air breakdown at 10 ps (Couairon & Mysyrowicz 2007), and the surface moves only 10–25 nm during the pulse;
  - the Knight / Clausius–Clapeyron flux as the main source: it fails above ~2 F_th, and post-pulse evaporation adds < 3% of the mass;
  - crater growth within a run: 10–120 nm per pulse, so freeze the wall per run and update it between pulse states.
- **Three upgrades:**
  1. **Gas-phase oxide chemistry, TiO and AlO (missed in our brief):** Ti and Al oxidation is strongly exothermic (D0 TiO 6.87 eV, AlO 5.27 eV).
     - In the cooling contact shell (3000–6500 K, t ≳ 100–250 ns) TiO forms fast and radiates the **TiO α-system (C³Δ–X³Δ) with its (0,0) head at 516.7 nm, inside band b** (Hermann et al., J. Phys. D 1998; Kautz, Phillips & Harilal, JAP 2020).
     - Omitting it risks blaming late outer-shell light on nanoparticles.
  2. **Counter-pressure:** R0 = (2E_gas/p0)^{1/3} ≈ 240–540 µm, so Sedov fails from ~30–80 ns. The shock decays to Mach 1.1–1.4 at 800 ns (R ≈ 360–530 µm). The Ti contact front stalls at 120–280 µm, with internal shock reflection and plume splitting (Arnold, Urbassek & Vlastos, PRB 1999; Harilal et al., RMP 2022).
  3. **A decoupled condensed nanoparticle phase,** for mass and energy (50–85% of the ablated mass) and for the near-surface glow.
- **Single-T in the target:** passable to ~25%, but a 1D two-temperature model front end is cheap and recommended.
  - G = 0.8–1.8e18 W m⁻³ K⁻¹ (Lin, Zhigilei & Celli 2008), but at T_e 2–4e4 K, C_e ~ C_l, so τ_ep lengthens to 1–2 ps.
  - Transient T_e ≈ 1.5–2.5 T_i changes A and P_e by 15–25% (Winter et al., ASS 2021).
  - The alloy's low conductivity keeps l_th ≈ 10–20 nm ≲ δ_opt ≈ 21 nm.
- **Plume LTE: adequate** where it matters, because 1 atm confinement prevents freeze-out. n_e is 1e16–1e18 cm⁻³ over 5–150 ns, above McWhirter (2–5e15).
  - It fails in bounded regimes: t ≲ 5 ns; shocked air (dark in band b); and 250–800 ns once ionisation freezes, while Ti I and TiO excitation stay thermalised by collisions.
  - TiO chemistry is fast (5–30 ns) once mixed, so **mixing resolution** is the main uncertainty (±30% on late TiO brightness).

## 2. Source
- **Naive (b) fails energy conservation.** Δh0 = A F0/(ρ δ_eff) with δ_eff ≈ 28 nm and A ≈ 0.42:
  - 11 MJ/kg at 5 mW (≈ ΔH_vap = 9.8);
  - 44–88 MJ/kg (21–43 eV/atom) at 20–40 mW. The top 15–30 nm become supercritical warm dense plasma at 25–60 kK and 25–80 GPa.
  - Clamping at 0.9 T_c violates energy conservation or forces a choice. One Gaussian spans supercritical unloading, phase explosion and spallation (τ_ac ≈ 5–6 ps, partial stress confinement).
- **Recommended: (a) per-ring 1D Lagrangian two-temperature model + wide-range two-phase hydro, 0 → 0.5–1.0 ns, mapped onto PLUTO.**
  - References: Povarnitsyn et al., PRB 2007 and ASS 2009; Noel, Hermann & Itina, APA 2007.
  - Helmholtz wave optics gives a dynamic A(t).
  - 30–50 rings, from z = −2 µm into +6 µm of air.
  - Spall criterion: spinodal or Grady (JMPS 1988).
  - Lateral motion ≲ 2–3 µm by 0.5 ns, so 1D is accurate to < 10%.
  - At handoff the binodal splits each cell into vapour mass α_vap ρ (to PLUTO) and condensed mass (to the nanoparticle phase, with its v and T), **with no tunable source parameter**.
- **(c), check:** isentropes from the isochoric profile down to 1 bar on the same EOS (Arnold et al. 1999), ±15–20%; no spall or early air work.
- **EOS:** the Ti critical point has never been measured, so bracket it.
  - Levashov & Khishchenko (2008) / Povarnitsyn (2007): T_c 11.8–12.9 kK, ρ_c 1.15–1.31 g/cm³, P_c 0.75–1.1 GPa.
  - Fortov & Lomonosov (Phys.-Usp. 2014): T_c 13.5–15.5 kK.
  - Open route: **FEOS** (Faik, Tauschwitz & Iosilevskiy, CPC 2018; a QEOS extension, More et al. 1988, with Maxwell construction), anchored to solid/liquid Ti (Greeff et al. 2001). SESAME 2961/2962 if licensed.
  - **Two EOS brackets: T_c ≈ 12.0 and 14.5 kK** (15–20% shift in the vapour/NP split).
- **Ti6Al4V data:**
  - Boivineau et al. 2006 and Mills 2002 for the liquid. κ_RT ≈ 6.7, κ_liq ≈ 28–34 W m⁻¹ K⁻¹.
  - F_th(1) ≈ 0.20–0.28 J/cm² at 10 ps, 1030 nm (Neuenschwander et al. 2013; Di Niso et al. 2014).
  - Treat the alloy as stoichiometric Ti0.862 Al0.102 V0.036. Al enrichment is a ≲ 20% low-fluence effect.
- **Optics:** n ≈ 3.35, k ≈ 3.95, A_RT ≈ 0.40 ± 0.03 (Johnson & Christy; Palik). Hot Ti: Bévillon et al. PRB 2014; Winter et al. 2021.
- **Gas tables:** NIST ASD plus Kurucz levels above 15 kK (so the open-d-shell Ti partition functions are not underestimated). NASA Glenn polynomials for TiO, TiO₂, AlO, VO, N₂, O₂, NO.

## 3. Multi-pulse
- **Heat accumulation negligible:** ΔT_DC ≈ 20 K even with 35% residual heat at 40 mW (Weber et al. 2014; Bauer et al. 2012).
- **Residual aerosol:** 10–30 nm TiO₂ nanoparticles diffuse only 20–60 µm in 1 ms, so 2–8% scattering or absorption may persist (König et al. 2005).
- **Two regimes:**
  1. n ≈ 1–50 (pit ≲ 3 µm): absorptance and incubation. LIPSS (Λ 750–950 nm), roughness and TiOx raise A to 0.60–0.82 (Vorobyev & Guo 2007). Incubation S ≈ 0.82–0.88. LIPSS grooves do not collimate the plume (≤ 5–10% azimuthal ellipticity), so the wall stays flat and n enters through A(n).
  2. n ≳ 100–1000 (d/2w0 ≳ 0.25): crater nozzle collimation plus fluence dilution by cos θ. Impose the measured crater z_s(r, n), use F_loc = F cos θ, and give the cavity absorptance from 1–2 Fresnel bounces.
- **Brackets without data:** State I (n = 1, A 0.40, flat); State II (saturated LIPSS, A 0.60–0.80, flat); State III (deep measured crater).
- **Requests:**
  - 3D confocal or white-light crater profiles z_s(x, y, n) at the imaged (P, n): wall geometry plus ρ dV/dn, a mass check on the source;
  - integrating-sphere R_tot(n) at 1030 nm, which pins A(n) to ±0.04;
  - **single-pulse D² vs ln E (Liu 1982): measures w0 in situ to ±1 µm and F_th(1);**
  - SEM vs n, polarisation relative to the camera, exhaust or cross-flow.

## 4. Nanoparticles
- **Dynamically decisive:** 50–85% of the mass (Amoruso 2007; Noel 2007; Wu & Zhigilei 2014). All-vapour would overestimate E_gas by 2–4×. Epstein drag stops 10 nm droplets within 80–200 µm, so they form a slow stem at z ≲ 150 µm.
- **Radiatively:** negligible below 150 ns (gas brighter by 1e2–1e4). Over 200–800 ns visible only if T_p stays at 3300–3900 K; below 2800 K, > 20× dimmer at 510 nm.
- **Bound without tuning:**
  - Rayleigh limit (r_p ≲ 25 nm): κ_λ = (6π/λ)(ρ_NP/ρ_Ti) Im[(ε−1)/(ε+2)], independent of size.
  - Two T_p brackets: inert cooling (Hertz–Knudsen evaporation plus conduction) against oxidative micro-heating (Ti → TiO₂, −9.8 eV/Ti; Ermoline et al. 2011) holding near 3500–3900 K.

## 5. Imaging
- **Lines:**
  - Ti I ground-term resonance multiplet a³F–z³F° at **517.37, 519.30, 521.04 nm** (E_l 0–0.05 eV): strongly self-absorbed;
  - a⁵F–y⁵G° at 498.2–502.5 nm;
  - Ti II at 512.9, 515.4, 518.6, 518.9 nm.
  - Full Voigt with Stark (Konjević 2002) and 1 atm broadening.
- **Molecular bands:** TiO α (ExoMol "Toto", McKemmish et al. MNRAS 2019) and AlO B–X Δv = −1 at 507.9–512.3 nm (ExoMol "ATP", Patrascu et al. 2015), with the exact filter curve.
- **PSF:** **a 218 µm disk would obliterate a 50–250 µm plume.** Even when focused on the axis, NA 0.4 blurs shells at |y| = 150 µm by 65 µm. Use 3D ray integration with depth-resolved blur plus grazing target-face reflection (R_Ti(510 nm) ≈ 0.52).
- **Gate:** an 8 km/s front moves 40–80 µm in 5–10 ns, so snapshots every ≤ 0.5 ns for t < 30 ns, integrated over the gate.
- **Metadata required before unblinding:**
  - T(λ) and OD at 1030 and 515 nm;
  - focus plane (on the spot, or the front-edge distance), µm/px, NA, z = 0 fiducial;
  - gate, t = 0 and jitter, delay list;
  - single-shot at n or accumulated; raw bit depth (16-bit raw requested); gain across delays; dark floor;
  - any shadowgraph or Schlieren data.

## 6. Powers
**30 mW + 10 mW.**
- Not 5 mW: too close to F_th; the area above threshold swings 2.5–4× over w0.
- Not 40 mW first: craters and melt destroy clean LIPSS, and dense-plasma uncertainty is largest.
- 30 mW (~8 F_th): high signal-to-noise to 800 ns; tests TiO against NP glow and shock arrest.
- 10 mW (~2.7 F_th): inside the canonical LIPSS window (0.4–0.9 J/cm²); a 3× lever arm.

## 7. Plan and risks
- **w0:** index every run by (P, n), E = P/1 kHz. At 30 mW, E_gas varies only 8–14% over w0, so R_s varies < 4%. But early σx ∝ w0, σz/σx is 15–25% taller at 27 µm, and crater aspect ∝ w0⁻³. **One locked w0 bracket {27, 30, 32} applies to all (P, n, t),** unless narrowed by a D²–ln E measurement.
- **Phases:**

  | Phase | Content | Effort | Gate |
  |---|---|---|---|
  | P0 | Metadata request and PREREG lock | 1–2 d | — |
  | P1 | Tables (with TiO/AlO), 1D two-temperature/EOS source | 4–6 d, ~30 core-h | Blind reproduction of literature F_th(1) and ablation depth within ±30%; handoff closure < 2%; < 5% sensitivity to t_handoff 0.5 against 1.0 ns |
  | P2 | n = 1 PLUTO at 30 and 10 mW × w0 {27, 30, 32} × 2 EOS + convergence (12 runs, ~45 core-h each); camera upgrade | 5–7 d, ~550 core-h | < 5% convergence shift; < 3% drift |
  | P3 | States II and III plus the unblinded comparison | 4–6 d, ~700 core-h | — |

  Total 14–21 cloud days, ~1300 core-h.
- **Tuning traps and guards:**
  1. Vapour/NP cutoff: lock it to the binodal quality.
  2. A(n)/w0 degeneracy: lock w0 and measure R_tot and D².
  3. Grid-dependent TiO mixing: enforce mixing-layer convergence.
  4. Gain and noise floor: one calibration per series; threshold the synthetic frames at the measured noise floor.
