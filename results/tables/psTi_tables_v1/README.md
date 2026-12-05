# Ti6Al4V–air LTE tables v1 (supersedes v0; same grid, same EOS fields)
Built 2026-12-06 00:10–00:42 UTC+8 (4 workers, 1985 s) from commit 7ad339c: `python -m lipsim.tables.build_ti --config configs/tables/psTi_eos_v0.yaml --workers 4`. The binaries stay out of git; their SHA-256 values are in manifest.json.
- eos.bin (e, p, ne, dchi_eV), species.bin (oxides, air molecules, first stages); as in v0.
- **opt.bin:** nec_thin, nec_trap [W/m³/sr] (lipsim.optics.props_ti). **pop.bin:** nQ_<El><z> for z = 0, 1.
- Checks: all fields finite; e, p > 0 and strictly increasing in T; NEC ≥ 0 and trap ≤ thin.
- Failures: 967 (0.66%), filled along log T as in v0.
- Monotone repairs: applied in the builder, same as v0.

**Not yet in the table (needed before PLUTO runs):**
- kappa (electron + heavy-particle conduction), the Ti–air binary diffusion coefficient, and dh_dY.
- They need Ti/Al/V collision inputs (e–neutral momentum-transfer cross sections, hard-sphere diameters, polarisabilities) that are not yet registered from verified sources. Registering them comes first (P2).
- The PLUTO glue also expects an `alpha1064` field: it will be written as 0, since gas-phase absorption is off for the ps source (review_ps_ti §1).
