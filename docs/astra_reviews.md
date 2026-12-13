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
