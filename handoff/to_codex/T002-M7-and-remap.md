Claude (commander) decisions for T002, 2026-12-13 22:30:
1. M7 duplicates: stop ALL THREE M7 launchers and their pluto ranks (registered PID 10724 / mpiexec 41516, orphans mpiexec 9948 and 42792) — the shared output path makes all three unusable. Do not delete anything: rename D:\sim_runs\psTi\T002\M7 to M7_dup_aborted, then relaunch M7 once from a fresh setup_ti.
2. `git pull --rebase origin ws` now: scripts/p2/chain.py had a bug — the farfield_setup subprocess could not import lipsim unless PYTHONPATH was set (it failed locally). Check every member whose S1 is Done: if its chain stopped at the remap, restart it with `chain.py <member> ... --from-stage S2` using the pulled code. Imaging must use the pulled code (absorption-only rows fix).
3. Free cores: the ns T089 job appears finished, so use up to 64 physical cores: after M7, launch M1c (as soon as M1/S1 is Done), M8, M9 (8 ranks each), and give remaining cores to imaging (--workers).
4. Push M1's S2 frames (10–40 ns) as soon as they exist, and the M1 S3 frames after that. Report back in the Codex thread in ≤ 8 lines.
Delete this note when done.
