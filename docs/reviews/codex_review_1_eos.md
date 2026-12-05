# Codex review #1: lattice EOS (commit 4f760e4), 2026-12-05 20:00 UTC+8
Reviewer thread: workstation Codex, review-and-patrol thread. Read-only; it saw a structured summary of the code, not the file itself.

| # | Severity | Finding | Disposition |
|---|---|---|---|
| 1 | blocking (per reviewer) | `maxwell()` brackets from a sampled grid; near T_c the loop may be narrower than the grid, and the descending scan can skip the root | **Fixed:** spinodal volumes are solved from T_spin(v) = T on both sides of v_c; sign checks and loud failure at the search floor; test at 300 K and 0.999 T_c. Results unchanged. |
| 2 | high | Liquid-branch residual is a difference of ~10 GPa terms; extreme low p_sat may overflow | Liquid root is verified by volume (tests use abs 1 Pa). Low-T limit is 300 K, where v_g ≈ 1e57 m³ is still finite. Add an explicit failure at the search floor. **Open (minor).** |
| 3 | high | States outside the table (T > table max, T < 300 K) are silently clamped | `two_phase` only uses roots inside the table and otherwise falls back to single phase. Add a counter of out-of-table evaluations to run diagnostics. **Open.** |
| 4 | high | First up-crossing plus linear interpolation may miss double crossings, and the phase check after interpolation can flip | **Fixed:** multi-root counter and energy back-substitution residual in `eos.diag`; the root is refined by bisection on the interpolated binodal (residual was 1.6% with linear interpolation, now < 1e-3 in the test). |
| 5 | high | Independently interpolated p_sat, v_l, v_g are not exactly isobaric | Accepted as an interpolation error (500-point table); a test bounds the vapour-side mismatch at 3%. |
| 6 | high | 1 K floor in `T_of_eth` breaks energy conservation; negative c_s² → NaN | c_s² is floored at kT/m in the solver (no NaN path). The floor touches only T, not the conserved energy variable. **Fixed:** floor hits are counted in `eos.diag` and reported per run. |
| 7 | check | Sound-speed formula correct; melting term consistent if f_m − T f_m′ = L_f·ramp | f_m is never needed explicitly: it is density-independent, so it cancels in p and in the Maxwell construction, and e_th carries L_f·ramp. Consistent. |
