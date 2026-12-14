---
id: T003
title: P2 v2 limit E (equilibrium condensation + NP light, PREREG A9) 鈥?tables, members M1e/M2e, frames
owner: codex
status: running
depends: []
milestone: P2
est_time: tables ~1 h on 60 workers; members ~2-3 h; imaging ~1 h
started: 2026-12-14 09:45 UTC+8`r`n---

## Goal
Build the equilibrium-condensation tables (v2e), run the single-pulse members in the condensation limit, and image them,
exactly as T002 but with A9 changes. Highest priority after T002's remaining imaging.

## Steps
1. **Tables v2e** with the working env `D:\sim_tools\envs\psti_img` (the old lipsim env has the broken BLAS), set
   OMP/OPENBLAS/MKL_NUM_THREADS=1 before python starts:
   `python -m lipsim.tables.build_ti --config configs/tables/psTi_eos_v0.yaml --out D:\sim_runs\psTi\tables\psTi_tables_v2e --workers 60 --condense`
   then `python -m lipsim.tables.transport_ti --src D:\sim_runs\psTi\tables\psTi_tables_v2e --out D:\sim_runs\psTi\tables\psTi_tables_v2e_t`.
   Report manifest: seconds, failures, monotone repairs, e_min (must be > 0). If the spawn ProcessPool fails again,
   split the job into independent processes per Y node (11 processes, `--threads` is for debugging only) 鈥?engineering fix
   allowed; report it.
   Push the four .bin + cond.bin + manifests to `data/tables/psTi_tables_v2e_t/` with SHA256SUMS (each < 100 MB).
2. **Members** (8鈥?6 ranks each, all free cores):
   | id | setup_ti |
   |---|---|
   | M1e | `--P 30 --w0 31 --fu 1 --all-mass --tables D:\sim_runs\psTi\tables\psTi_tables_v2e_t --out D:\sim_runs\psTi\T003\M1e\S1` |
   | M2e | `--P 10 --w0 31 --fu 1 --all-mass --tables ... --out D:\sim_runs\psTi\T003\M2e\S1` |
   | M3e | `--P 30 --w0 31 --fu 0.5 --all-mass ...` (when cores free) |
   | M4e | `--P 10 --w0 31 --fu 0.5 --all-mass ...` (when cores free) |
   Chain exactly as T002: `python scripts/p2/chain.py <member> --pluto <card exe> --launcher "mpiexec -n N"`.
3. **Frames**: run_ti per stage (same delays, filters a,b,c, defocus baseline/low/high, --T-source eos) with
   `--tables D:\sim_runs\psTi\tables\psTi_tables_v2e_t` (cond.bin present 鈫?NP emission included; frames npz gets a
   thin_np component). Push results/T003/<member>/ like T002 (frames_b.npz, quicklooks, metrics, image_summary,
   chain_log, handoff_meta, plume_diag.csv with the same columns + condensed metal mass fraction if easy).
4. Report tasks/T003.report.md, handoff/to_claude/T003.md. Push M1e frames first.

## Acceptance
- Table manifest e_min > 0, failures reported; chain_log metal mass constant (< 1e-10 rel), transitions at 5 and 50 ns.
- No physics or parameter changes; no experimental data read.
