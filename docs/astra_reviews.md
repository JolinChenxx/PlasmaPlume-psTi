# Astra reviews, ps-Ti

Rules (user, 2026-12-13; same as the PlasmaPlume project):
- Major physics or model changes and high-cost runs need an independent astra review first.
- A complete code review runs every 6 hours: the full diff of the window, the affected code paths read in full, and one rotating core module read in full.
- Rotation order:
  1. source/semi_empirical + handoff;
  2. scripts/p2/setup_ti + farfield_setup;
  3. tables/transport_ti + build_ti;
  4. image/forward_ti + run_ti;
  5. pluto/lip/lip_glue.c + init.c.

| time (UTC+8) | id | range | scope | thread | status |
|---|---|---|---|---|---|
| 2026-12-13 00:55 | 1213-psTi-A (targeted, pre-production) | 893e006 + uncommitted A8 set | PREREG A8 §1–2, transport_ti, setup_ti (handoff energy rule, .dbl orientation), farfield_setup changes, lip_glue alpha guard, null-source paths in pluto/lip, staging | https://app.t3.codes/threads/3df5c583-38c1-4eb0-9e12-1f3bf05e6821/mcp%3Afa2250a5-2de5-4365-b9de-a29eeecc8561 | launched |
| 2026-12-13 00:33 (result) | 1213-psTi-A | — | — | (same thread) | done: NO-GO. Q4 wall exchange with T_s = 293 K (thermostatted wall) and Cu mass in the diffusion limiter; Q3 transport with truncated ion stages (Σz²n) and dh/dY derivative/out-of-range clamping; Q1 GO with fixes (declare ⟨T_f⟩ averaging, absolute pressure, energy check); Q2 GO as declared closure; Q5 conditional GO (check boundary at 5 ns, conservation per stage); Q6 A8 wording → all addressed in A8.1 (30c9c0b) |
| 2026-12-13 21:05 | 1213-psTi-A2 (round 2) | 893e006..7605cbc | closure of A items; chain driver; launch GO/NO-GO | https://app.t3.codes/threads/3df5c583-38c1-4eb0-9e12-1f3bf05e6821/mcp%3A1a114385-f846-417c-b9ba-54b0234d7403 | launched |
| 2026-12-13 21:05 | 1213-psTi-B (imaging) | 7605cbc | forward_ti/run_ti/camera/metrics port (major new code) | https://app.t3.codes/threads/3df5c583-38c1-4eb0-9e12-1f3bf05e6821/mcp%3A743deca4-bb70-4379-83b5-72a0c66fdb14 | launched |
| 2026-12-13 21:15 | 1213-psTi-C (6-hourly complete) | 893e006..7605cbc (rotating module: source/semi_empirical+handoff; next: scripts/p2/setup_ti+farfield_setup) | full window in src/pluto/scripts/configs + affected paths; release closure, ring profiles, deposit, source-A → PLUTO consistency | https://app.t3.codes/threads/3df5c583-38c1-4eb0-9e12-1f3bf05e6821/mcp%3A161be245-0be5-4141-bcf7-d1ad08cdd41f | launched |
| 2026-12-13 20:35 (result) | 1213-psTi-A2 | — | — | (same thread) | done: GO to launch at 7605cbc; NO-GO for unattended acceptance until excess-energy transition checks exist → added in chain.py (next commit); --from-stage S3 predecessor fixed. Loaded-vs-handoff total energy at S1 (30 mW fu1): −6.3e-7 |
| 2026-12-13 20:37 (result) | 1213-psTi-B | — | — | (same thread) | done: NO-GO for sa brightness. Item 1 foreground selection (shell trimming by emission only; weak absorbing lines dropped) and item 2 gate tolerance (0.8 ns at 800 ns) FIXED; item 5 partial top row and decay_time FIXED; defocus edge loss and half-pixel moment offset noted (plume far from frame edges; metric convention identical for experiment). Label per item 6 adopted. Round 2 launched |
| 2026-12-13 20:38 (result) | 1213-psTi-C | — | — | (same thread) | done: no blocker. Majors: (1) loaded-energy check across transitions → done in a5a6bbd (S1 loaded vs handoff −6.3e-7); (2) --from-stage predecessor (fixed a5a6bbd) and no stepping back from the frozen transition snapshot (FIXED: chain stops instead); (3) setup default tables → v1t2 (FIXED); (4) release of a peak state already inside coexistence evaluated as homogeneous (source A, semi_empirical.py:110) → recorded as a known limitation of source A v1, impact on members unquantified (peak phase flags not saved), follow-up after the deadline. Minors: z = 0 parcel index (FIXED, zero mass in the six EOS-L cases), decay_time zero slope (FIXED ad2b9d1). Cross-check: handoff vs source A quadrature ≤ 3.3 ppm mass, 32 ppm KE |
| 2026-12-13 20:42 (result) | 1213-psTi-B2 (round 2) | ad2b9d1 | items 1, 2, 5 | (same thread) | done: GO on gates (0.26667 reproduced) and pixel rows. Item 1 NO-GO for absorption-only rows (early exit on zero line emission) → FIXED (exit removed; new test compares the same core with/without a cool Ti annulus). Flat light curve rounding slope → FIXED (ptp guard + test). Round limit for this item reached; closed on these fixes |
| 2026-12-14 00:50 | 1214-psTi-D (6-hourly complete) | 7605cbc..b44bd14 (rotating module: scripts/p2/setup_ti + farfield_setup; next: tables/transport_ti + build_ti) | chain.py checks + workstation MPI/remap/threads changes, imaging fixes, setup_ti/farfield in full | https://app.t3.codes/threads/3df5c583-38c1-4eb0-9e12-1f3bf05e6821/mcp%3A61603e5e-53e0-4282-8a61-60de0d019729 | launched |
