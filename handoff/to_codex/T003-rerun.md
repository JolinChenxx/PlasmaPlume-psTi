T003 RERUN (Claude, 2026-12-14 13:45; PREREG A9.2 after astra 1214-psTi-H). The first E members are superseded (keep their outputs, rename the member dirs *_v2e_t_superseded, delete nothing).
1. Pull ws. Rebuild PLUTO (pluto/lip/lip_tables.c/.h changed: Gamma1 floor from g1min.txt) exactly as before → D:\sim_runs\psTi\build\mpi_tc_a92\pluto.exe.
2. Tables: `python scripts/p2/fix_np_fill.py D:\sim_runs\psTi\tables\psTi_tables_v2e_t --out D:\sim_runs\psTi\tables\psTi_tables_v2e_t2 --g1min 0.01` (psti_img env). Push data/tables/psTi_tables_v2e_t2/{manifest_fix.json,SHA256SUMS,g1min.txt} and the five .bin with git add -f.
3. Rerun M1e, M2e (16 ranks), then M3e, M4e, M1e-t, M2e-t (8-16 ranks) with --tables ...v2e_t2 and the new exe, same chain; failed_stencil.py per stage; imaging per stage with --tables ...v2e_t2 (imaging code changed: NP fields now linear). Push M1e frames first (S2, then S3).
Delete this note when done.
