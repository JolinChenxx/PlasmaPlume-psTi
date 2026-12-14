---
id: T004
title: P2 v2.1 condensation (PREREG A9.3) 鈥?tables v2e3, rebuilt PLUTO, phase-crossing smoke test, members, frames
owner: codex
status: running
depends: []
milestone: P2
est_time: tables ~1.2 h (60 workers); smoke 10 min; members ~3 h; imaging ~2 h
started: 2026-12-14 21:10 UTC+8`n---

## Steps
1. Pull ws. Build PLUTO (pluto/lip changed: lip_glue.c NP emission at the query state, lip_tables.c c^2 closure) 鈫?D:\sim_runs\psTi\build\mpi_tc_a93\pluto.exe.
2. Tables (psti_img env, threads=1 env vars): `python -m lipsim.tables.build_ti --config configs/tables/psTi_eos_v0.yaml --out D:\sim_runs\psTi\tables\psTi_tables_v2e3 --workers 60 --condense`, then `python -m lipsim.tables.transport_ti --src ...v2e3 --out ...v2e3_t`, then write `g1min.txt` containing `0.01` into ...v2e3_t. Run `python scripts/p2/validate_tables.py ...v2e3_t --out data/tables/psTi_tables_v2e3_t/validation.json`. Push the bins (git add -f), manifests, SHA256SUMS, g1min.txt, validation.json.
3. **Smoke test (before members):** M1e at coarse S1 grid only (`setup_ti --P 30 --w0 31 --fu 1 --all-mass --tables ...v2e3_t --dr-um 1 --dz-um 0.1 --tstop-ns 3`) with 8 ranks: report dt history, any NaN/abort, and the energy budget closure. Push run.out tail + budget.csv to results/T004/smoke/.
4. Members 鈥?ONLY after handoff/to_codex/T004-members-go.md exists: M1e, M2e (16 ranks), M3e, M4e, M1e-t, M2e-t (8鈥?6), as T003 but tables v2e3_t and the new exe; failed_stencil per stage; imaging per stage with `--tables ...v2e3_t`; push M1e S2 frames first, then S3.
5. Report tasks/T004.report.md; handoff/to_claude/T004.md.

## Not allowed
No physics/parameter changes; no experimental data.

