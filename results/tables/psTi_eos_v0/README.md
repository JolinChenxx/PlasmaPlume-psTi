# Ti6Al4V–air LTE EOS table v0 (P1 → P2)
Built 2026-12-05 23:00–23:57 UTC+8 on the cloud machine (2 workers, 3148 s), with `python -m lipsim.tables.build_ti --config configs/tables/psTi_eos_v0.yaml`.
The binaries (eos.bin 4.7 MB, species.bin 22 MB) are not in git, per the raw-data rule. They are rebuilt on the workstation from the same commit and checked against the SHA-256 in manifest.json.

- Axes: log10 ρ −6…3 (91), log10 T 2.4…5.3 (146), Y_met {0, 0.001, …, 1} (11).
- eos.bin: e, p, ne, dchi_eV. species.bin: TiO, TiO2, AlO, VO, N2, O2, NO and the first charge states of Ti, Al, V, N, O, Ar.
- Solver failures: 967 of 146,146 points (0.66%), filled along log T (log space). The remaining failures are isolated points, mostly at the coldest nodes of metal-bearing mixtures.
- Monotone repairs: 22 nodes at T ≤ 290 K (e and p must rise with T for the PLUTO inversion).
- Checks: e > 0 everywhere (metal energy reference, lipsim.eos.mixture_ti); e(T) and p(T) strictly monotone; pure air agrees with the Cu–air model within 0.5% in p and 1% in e (tests/test_mixture_ti.py).
- Limitations (grade F): gas phase only (condensation is in the NP phase); molecular ions and other molecules neglected; NASA polynomials not extrapolated (molecules dropped above their data range: 6 kK for TiO2, 20 kK for the others).
