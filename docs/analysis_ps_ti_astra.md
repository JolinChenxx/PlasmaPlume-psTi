# Independent analysis: gpt-6.2-astra high (desk PC), 2026-12-05. Condensed faithful summary
Thread: https://app.t3.codes/threads/3df5c583-38c1-4eb0-9e12-1f3bf05e6821/mcp%3Af116a98b-21dc-4c53-87d0-adb36bdf446c (brief: docs/brief_ps_ti.md)

**Headline:** the least constrained part is the source handed to PLUTO. The same removed mass can leave as fast vapour or as slow liquid fragments. Treat **air shock, emitting gas and condensed ejecta as three separate observables**: agreement on one validates only part of the model.

## 1. Physics
- **Keep:** 2D axisymmetric hydro, the target boundary, air chemistry, tracers, side-view imaging.
- **Replace:** Cu thermodynamics, opacities and emissivities. Carry Ti, Al and V separately where the source allows fractionation.
- **Drop:** the ns column absorption, the Picard loop, and the Knight flux as the main source.
- **Surface during the pulse:** 0.1 µm of expansion in 10 ps justifies neglecting absorption by a *developed* plume. It still allows a changing, ionising surface layer, and a laser pedestal could matter.
- **Two-temperature model as the reference for the solid:** C_e/G varies with T_e, so a room-temperature τ_ep < 1 ps does not prove equilibration through the pulse peak (Lin, Zhigilei & Celli, PRB 2008).
  - The acoustic transit time of a 20–50 nm layer is 4–10 ps, so stress release overlaps the deposition.
  - Single-T is acceptable **if** it reproduces the two-temperature model's ejected mass and energy partition over the power and w0 brackets.
- **Plume LTE:**
  - separate thermal equilibration from LTE populations;
  - McWhirter is necessary but not sufficient (≈ 4e15 cm⁻³ for 3 eV at 1e4 K);
  - compare kinetic times with expansion and cooling times in the cells that supply detected photons (Cristoforetti et al., SAB 2010);
  - check optical depth before using the thin NEC in dense Ti vapour.
- **Blast:** for 10–30% of E: 84–160 µm at 100 ns; the formal 800 ns extrapolation is 190–370 µm.
  - Sound travels about 275 µm in 800 ns, so ambient pressure matters, especially at low power.
  - (E_b/p0)^{1/3} = 0.17–0.49 mm.
  - None of these radii predicts the bright-metal contour.

## 2. Source
- **Option (a), constrained by independent removal data.** (b) is a sensitivity case only.
  - No source gives a unique vapour fraction, droplet spectrum and velocity from A·E alone. "No free parameters" means **no parameters inferred from the comparison images**; some material and fragmentation inputs stay as declared intervals.
  - Per radial column: two-temperature energy balance, electron conduction, lattice enthalpy, compressible release; temperature-dependent optics where supported (Johnson & Christy 1974 as the prior for polished Ti; not valid for oxidised or textured Ti6Al4V).
- **A multiphase equilibrium EOS alone does not predict fragmentation.**
  - A Maxwell construction removes the metastable path of explosive boiling.
  - Hydro without a tensile-failure law can miss spall.
  - Compare acoustic and heating times, peak tension and release path before assigning a mechanism; the Gaussian wings can be in a different regime from the centre.
  - 0.9 T_c only says which material *can* phase-explode, not how much leaves, at what size or speed (Miotello & Kelly, APA 1999; Zhigilei, Lin & Ivanov, JPCC 2009).
- **EOS:**
  - **Kerley, Sandia report "Equations of State for Titanium and Ti6Al4V Alloy" (2003)** covers both compositions. Check table access, phase treatment, low-density release coverage, energy zero, and compatibility with a separate electronic energy.
  - Boivineau et al. (IJT 2006): measured solid and liquid Ti6Al4V properties; good on the heating branch, weak near the critical point.
  - A pure-Ti critical point is a model-dependent proxy. Al-enriched vapour needs a separate composition model.
- **Handoff to PLUTO:** time- and radius-resolved mass, normal momentum and total energy fluxes, with composition and condensed mass booked separately.
  - Hand off where 1D release is resolved and lateral motion is still small.
  - Check conservation, consistent ionisation and latent-energy references, and insensitivity to the handoff position.
- **Option (c) if EOS or failure data are missing:** prescribe independently measured differential removal and time-of-flight distributions, and bound the missing phase partition by mass and absorbed-energy conservation. Crater volume alone gives no launch temperature or velocity.

## 3. Pulse number
- The far-field air resets in 1 ms. The surface may not: √(αΔt) ≈ 55 µm in 1 ms (α ≈ 3e-6 m²/s) is comparable with the spot. Estimate the pre-pulse temperature; slow aerosol and redeposition need a pre-pulse background frame.
- **Shot n = the surface after n−1 shots.** Highest-value measurements:
  - matched 3D crater profiles at n−1 and n on replicate sites, including rim volume and redeposition (displaced melt is not airborne);
  - total (specular + diffuse) 1030 nm reflectance vs n at the experimental polarisation and incidence; pulse-resolved reflected energy would add transient absorption;
  - threshold or ablated diameter vs measured pulse energy for each n; oxide state; LIPSS orientation, period and amplitude; polarisation relative to the camera;
  - exact shot history, spot registration, missed pulses, and the averaging protocol (fresh identical sites vs consecutive shots on one site).
- Without these: a virgin surface plus bounded conditioned cases. Assign an actual n only when its surface state is independently supported. Use an azimuthally averaged crater; check orientation dependence.

## 4. Nanoparticles
- Much mass, possibly few green photons. At 510 nm, cooling from 3000 to 2000 K drops B by about 110×. But a small hot droplet population can stay visible near the surface after the atomic light fades.
- **Also candidates for late light:** TiO bands and a hot crater floor.
- **Bound:** a gas-only image plus a mass- and energy-constrained condensed-emission envelope, 4π C_abs(λ, a) B_λ(T) with size-dependent Mie efficiencies. Velocities come from independent flight data, with drag and cooling, and the mass and energy are returned to the source budget.
- Discriminating measurement: a gated spectrum (metal line plus adjacent continuum) or two-band imaging. If the allowed envelope spans the measured signal, report the late morphology as unresolved.

## 5. Imaging
- **Confirm the passband first:** lines near the 498/522 nm edges are weighted very differently.
- NIST Ti I/II, Al I/II, V I/II and air lines; ff/fb continuum; test molecular emission; check line optical depths and use ordered-ray transfer, not Abel, when self-absorption matters.
- **Obtain:** filter transmission, QE, magnification, µm/px, 1030 nm blocking, focus plane, depth-dependent PSF (measured with a point or edge translated through depth), gate shape and width, delay zero and jitter, gain, background, saturation, shot averaging.
- Pre-declare the signal floor below which the centroid and widths are unreportable.

## 6. Powers
- **20 mW shot 1, then 10 mW shot 1:** peak fluence 1.24–1.75 and 0.62–0.87 J/cm² over w0 27–32 µm.
- 5 mW (≈ 0.31 J/cm² at 32 µm) is too near threshold. If only one: 20 mW, virgin and conditioned.

## 7. Plan
| Phase | Effort | Gate |
|---|---|---|
| Inputs, diagnostics, reading rules | 2–4 d; < 50 core-h | energy at target, waist convention, provenance, camera brackets, detection rule, held-out comparisons recorded |
| Radial target source + handoff | 6–12 d; 100–1000 core-h | mass/energy closure, converged release, independent removal/flight check; phase partition as brackets |
| Virgin-surface PLUTO + imaging | 5–10 d; 500–4000 core-h | grid/handoff/domain convergence; shock and image metrics separately; LTE/opacity checks |
| Conditioned surfaces + late emission | 4–10 d; 500–5000 core-h | n assigned from measured surface states; trend only beyond the uncertainties |

- E = P/f is the input. Carry w0 = 27, 31 and 32 µm through the **entire source calculation** at fixed energy: peak fluence +32% / −6% against 31 µm.
- w0 is a shared systematic across powers taken with the same focus.
- Pre-register absorptance, phase partition, emission model, PSF, gain and detection floor before seeing the plume series.
- **Strongest test:** whether the same inputs predict the change from 20 to 10 mW and from shot 1 to a documented shot n, including when the green image falls below detection.
