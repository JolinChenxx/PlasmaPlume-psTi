# Codex review #2: 1D TTM-hydro solver, v2 optics, TTM functions (commit 7e6bcea), 2026-12-05 20:12 UTC+8
Read-only review of a structured code summary.

| # | Severity (reviewer) | Finding | Disposition |
|---|---|---|---|
| 1 | blocking | Displacement uses u_new while the kinetic-energy change corresponds to the mean velocity: a systematic loss of ½Σm(Δu)² per step | Real. It is second order in Δu. After the predictor-corrector PdV fix (47dca07) the measured closure is 0.04% at 1 J/cm² and 0.09% at 22.6 J/cm² (was 2.4%). **Accepted at this level**; the loss is inside the < 2% gate by a factor of 20. A compatible total-energy update is a possible later refinement. |
| 2 | high | `dz` computed at step start and reused after the hydro push | **Not present in the code:** `dz = np.diff(self.z)` is recomputed after the push, before optics and TTM (the summary was ambiguous). |
| 3 | high | `ee` can fall below the 1 K energy; floored T_e no longer matches `ee` | Counted in the solver (e30a9ea). **Zero hits** for electrons and for non-fragmented lattice cells at 1.13 and 22.6 J/cm². The earlier large `T_floor_hits` count was a counter artefact: the single-phase fallback was being evaluated for fragmented cells and its result discarded. |
| 4 | high | Spinodal checked only at step end: a cell might skip across, or trigger at a transient state | The spinodal region spans 1.3–20 v0 in volume. Steps are CFL-limited (relative volume change ≪ 1%), so skipping across is not possible. **Checked (1.13 J/cm²):** halving CFL and the pulse dt leaves the first fragmentation time (−2.11 vs −2.06 ps), the deepest fragmented cell and its time (36.73 vs 36.74 ps) and the depth (18.64 nm) unchanged. Fragmentation times are now recorded per cell. **Closed.** |
| 5 | high | dt floor 1e-18 s could override CFL | The floor is never reached (the minimum dt in the runs is ≈ 10 fs). Now a hard failure below 1e-17 s. **Closed.** |
| 6 | high | Two-phase c_l ignores the latent part; T_e from inversion ≠ T_e* | Affects only the accuracy of the exchange split within a step; energy is conserved exactly. **Accepted**; covered by the dt and grid checks (depth change ≤ 4%). |
| 7 | high | `jcut` clamp when τ never reaches 40, or a thick cut cell | The clamp makes the 6 µm-deep cold solid the substrate. This is correct, since the bottom is always solid. Near the cut, cells are ≤ 20 nm (Δτ ≤ 1). **No change.** |
| 8 | medium | An isolated deep two-phase cell would mark all mass above it as removed | This is the declared rule (A2 §4: a spalled layer is removed). Detached mass and damage depth will be reported separately in the next diagnostics. |
| 9 | medium | E_laser must accumulate the actual deposition in v2 | **Already so:** v2 adds `dep.sum()`. |
