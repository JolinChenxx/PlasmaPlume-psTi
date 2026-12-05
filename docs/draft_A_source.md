# DRAFT (needs the user's go-ahead): semi-empirical source A (PREREG_psTi §3 fallback "option (c)")
Prepared 2026-12-06 00:30 UTC+8. Nothing below has been run.

## Principle
The only empirical input is the **removed mass per ring**, from the measured single-pulse crater depth d(F) (R2, interpolated in ln F; d = 0 below F_th = 0.24 J/cm², R1). Everything else stays physics, on the declared EOS (A2 members, the pre-registered ones):
1. **Mass per ring:** m(r) = ρ0 · d(F(r)), F(r) = F0 exp(−2r²/w0²), w0 ∈ {27, 31, 32} µm, F0 = 2E/(π w0²), E = P / 1 kHz.
   - At 1030 nm the 1064 nm d(F) of R2 is used unchanged (cold optics differ by a few per cent; stated limitation).
2. **State of each removed layer:** the isochoric peak state from the existing 1D TTM run at that ring's fluence. That is the lattice energy at the first time T_e ≈ T_l, before significant expansion: e_peak(z) for 0 ≤ z ≤ d.
3. **Expansion:** the isentrope from (ρ0, e_peak(z)) to 1 bar on the same EOS (the PREREG §2 check (c)).
   - Vapour fraction x(z): the lever rule on the binodal where the isentrope enters the dome.
   - Asymptotic flow speed u(z) = [2 (h_peak − h_1bar)]^½: energy conservation, all enthalpy drop into directed motion (upper bound; the declared bracket uses 0.5 and 1 of that).
4. **Handoff to PLUTO at t_h = 0.5 ns:**
   - vapour mass with u(z), T on the binodal → PLUTO gas;
   - condensed mass → the NP phase, with the bracketed T_p of PREREG §4.
5. **Reporting:**
   - every plume result carries "semi-empirical source (A), G1 failed";
   - the ratio of A's removed mass to the first-principles removal (≈ 2–3) is stated beside each result.

## What A cannot claim
- Any prediction of the removed mass. It is measured.
- The time-of-flight distribution: it is not measured, so u(z) from the isentropes is a model.

## Effort
About 1 day: a ring loop over the existing TTM runs plus isentrope integration on the EOS tables. Then P2 can start on the workstation (PLUTO, the LTE tables of results/tables/psTi_eos_v0).
