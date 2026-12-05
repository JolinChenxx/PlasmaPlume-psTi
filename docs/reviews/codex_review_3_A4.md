# Codex review #3: A4 Cowan EOS and the κ < 0 tail (commit c5bea9f), 2026-12-05 22:55 UTC+8
The repository clone on the workstation failed (HTTP 403: the workstation's Git credentials do not cover the new private repository; the user is to grant read access). The review was done on pasted code.

| # | Severity | Finding | Disposition |
|---|---|---|---|
| 1 | blocking (risk) | With several loops, the outermost equal-p, equal-g pair may be metastable | **Checked globally:** for both members, at 60 temperatures from 300 K to 0.995 T_c, g(v) − g_coex ≥ −1e-14 kT over 2e5 volumes from 0.95 v0 to 1.3e4 v0. The tangent is global. Now a test. |
| 2 | high | `any(diff(p) > 0)` cannot tell the liquid–vapour loop from kink- or electron-term loops | **Checked:** (∂p/∂v)_T changes sign exactly twice at every T below T_c, a single loop. Now a test. |
| 3 | high | Neighbouring grid points need not bracket the derivative zero; 0.5 v0 and the ln-p step of 2 are fixed choices | Real robustness points. The checks in 1–2 show the current tables are correct. Generalising the bracketing is deferred; the code fails loudly if a bracket is missing (brentq raises). |
| 4 | high | Non-monotone e(T) would break the bisection | **Checked:** C_v > 0 on a 400 × 400 (v, T) grid. The minimum is 1.5k/m, the ideal-gas value, so e(T) is strictly monotone. Now a test. |
| 5 | pass | Solid branch: p_th = 3γ0 kT/v, e_th = 3kT, continuous at y = 1; electron-term signs and coefficients correct | — |
| 6 | pass | κ < 0 formulas correct; A″ jumps at a = 0 | φ_c″ = (E/ℓ²)(F2 A′² + F1 A″) with F1(0) = 0, so the jump does not reach φ_c″. Tests avoid central differences across a = 0. |
