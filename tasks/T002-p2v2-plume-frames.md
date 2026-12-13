---
id: T002
title: P2 v2 single-pulse plume members (PLUTO MPI, staged S1-S3) and synthetic camera frames
owner: codex
status: running
depends: []
milestone: P2
est_time: 4-6h wall (7 members x 8 ranks)
started: 2026-12-13 20:35 UTC+8
---

## Goal
Run the pre-registered single-pulse plume members (docs/PREREG_psTi.md A8 + A8.1) on the workstation with MPI and produce the synthetic camera frames. Deadline for frames: 2026-12-14 12:00 UTC+8 (user deadline 14:00).

## Inputs
- Repository at commit 鈮?the one that adds this card (branch ws). Python `D:\sim_tools\envs\lipsim\python.exe` (needs numpy, scipy, pyyaml, matplotlib, pillow; install user-level if missing).
- Run root: `D:\sim_runs\psTi\T002\`.

## Steps
1. **Tables** (鈮?1鈥? min on 48 workers):
   - `python -m lipsim.tables.build_ti --config configs/tables/psTi_eos_v0.yaml --workers 48 --out D:\sim_runs\psTi\tables\psTi_tables_v1`
   - `python -m lipsim.tables.transport_ti --src D:\sim_runs\psTi\tables\psTi_tables_v1 --out D:\sim_runs\psTi\tables\psTi_tables_v1t2`
   - **Check:** SHA-256 of eos.bin, species.bin and pop.bin must equal results/tables/psTi_tables_v1/manifest.json (eos 59e77022鈥? species 8d81c06c鈥? pop 76a5759d鈥?. If they differ, report it (keep going with the workstation tables, but say so).
2. **Build PLUTO (MPI, conduction):** the same way the ns project builds its MPI pvte+tc executable on this machine (Windows adapters in third_party/pluto/windows).
   - `python scripts/build_pluto.py --problem pluto/lip --out D:\sim_runs\psTi\build\mpi_tc --platform windows --mpi --eos pvte --tc --extra-obj lip_tables.o lip_physics.o lip_glue.o --jobs 16`
   - Fix engineering issues (flags/paths) as needed and list them in the report.
3. **Members** (setup, then the chain, each in the background via scripts/win/job.ps1; 8 MPI ranks each):

   | id | command for setup_ti (`python scripts/p2/setup_ti.py ... --tables D:\sim_runs\psTi\tables\psTi_tables_v1t2 --out D:\sim_runs\psTi\T002\<id>\S1`) |
   |---|---|
   | M1 | `--P 30 --w0 31 --fu 1` |
   | M2 | `--P 10 --w0 31 --fu 1` |
   | M3 | `--P 30 --w0 31 --fu 0.5` |
   | M4 | `--P 10 --w0 31 --fu 0.5` |
   | M5 | `--P 30 --w0 31 --fu 1 --nec trap` |
   | M6 | `--P 30 --w0 27 --fu 1` |
   | M7 | `--P 10 --w0 31 --fu 1 --nec trap` (added 21:00, queued when ranks free) |
   | M8 | `--P 10 --w0 27 --fu 1` (added, queued) |
   | M9 | `--P 30 --w0 32 --fu 1` (added, queued) |

   Use all free physical cores (user, 2026-12-13 21:00): 30 mW members may take 12–16 ranks when cores are free.

   - Chain for each: `python scripts/p2/chain.py D:\sim_runs\psTi\T002\<id> --pluto D:\sim_runs\psTi\build\mpi_tc\pluto.exe --launcher "mpiexec -n 8"`.
   - **Resolution member M1c:** after M1's S1 is done, `python scripts/p2/chain.py D:\sim_runs\psTi\T002\M1 --pluto ... --launcher "mpiexec -n 8" --coarse --from-stage S2`. It writes S2c/S3c next to S2/S3.
4. **Frames:**
   - For each member and stage, after the stage is done:
     - `python -m lipsim.image.run_ti --run <member>\S2 --tables D:\sim_runs\psTi\tables\psTi_tables_v1t2 --times-ns 10,20,30,40 --out <member>\img_S2 --filters a,b,c --defocus baseline,low,high --T-source eos --workers 8`
     - and `--run <member>\S3 --times-ns 50,60,80,100,120,150,200,250,300,400,500,600,700,800 --out <member>\img_S3` with the same options.
   - For M1c use S2c/S3c.
   - Copy into `results/T002/<id>/`: the quick-look PNGs, metrics CSVs, image_summary.json, chain_log.json and handoff_meta.json (each member < 3 MB; no npz, no .dbl).
5. **Report:** tasks/T002.report.md (鈮?10-line summary + a table per member: stage wall times, chain_log mass/energy checks, frames produced). Handoff `handoff/to_claude/T002.md`.
   - Push early partial results: after M1 S3 imaging is done, push its results/T002/M1 and a short handoff `handoff/to_claude/T002-M1.md`, then continue.

## Acceptance criteria
- Tables: the eos/species/pop SHA match, or the mismatch is reported.
- Each stage's run.out ends with "Done"; chain_log metal mass is constant within 1e-10 relative across stages (remap is conservative); no NaN.
- Frames exist for all listed delays for each member (or the failure is reported).

## Not allowed
- No change to physics, grids, members, delays or registry values. No tuning.
- No experimental data are read (data/exp_psTi is blinded and git-ignored).
- If a stage fails (NaN, dt collapse, remap refuses), set `status: blocked` for that member, report it, and continue with the others.
