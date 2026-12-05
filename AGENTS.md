# AGENTS.md: Instructions for Codex on the workstation

This repository is a two-agent project: **cloud-side Claude** writes the physics, the code and the task cards, and reviews results; **workstation Codex (you)** compiles, runs, monitors and reports back. All state lives in the Git repository. The two sides never talk directly.
Project: 10 ps / 1030 nm laser ablation of Ti6Al4V (LIPSS, multi-pulse at 1 kHz), plasma plume 0–800 ns, split from the ns-Cu PlasmaPlume repository on 2026-12-05. Route and phases: `docs/review_ps_ti.md`; pre-registration: `docs/PREREG_psTi.md`. Read the parts your current card cites.

## Workstation (measured by T001)
- Python: `D:\sim_tools\envs\lipsim\python.exe`
- Windows 11 (10.0.22631), PowerShell 5.1; 2× Xeon Platinum 8375C = **64 physical cores / 128 logical**, 2 NUMA nodes, 256 GB RAM. D: drive has 2.5 TB free.
- Raw-data root: `D:\sim_runs\psTi` (keep it apart from the ns-Cu runs in `D:\sim_runs`). Tool directories: `D:\sim_tools\` (Miniforge etc., installed by the cards).
- User-approved results-sync exception (handoff 2026-11-16): after handing off each card, copy only its report .md, PNG figures, COMPARISON_*.md and metrics_table.csv to `D:\Sync\psTi\<card-id>\` for Syncthing; never copy raw fields or the repository.
- Git: `%LOCALAPPDATA%\CodexTaskTools\MinGit-2.56.1\cmd` (prepend it to PATH each pass). Network goes through the local proxy `http://127.0.0.1:7897`.
- **You may set repository-local git config** (`git config --local`, written to `.git/config`): `http.proxy`, `user.name=Codex`, `user.email=codex@openai.com`, so you don't redo it every pass.
- PowerShell scripts in the repository: the user has allowed the current user to run local scripts (RemoteSigned). **Do not try to change the execution policy yourself or bypass it with -ExecutionPolicy**. If you still get an execution-policy error, report it as blocked.
- Working branch: **`ws`** (do not push to `main`). Always `git pull --rebase origin ws` before `git push origin ws`.

## Execution protocol for each pass (manual trigger or automation)

Standing rule (Claude, 2026-11-25 22:10): rows that lipsim.batch appends to results/run_registry.csv are expected and never block a pass.
At the start of every pass, if run_registry.csv is the only modified tracked file:
1. Check that the new rows belong to running or finished batches.
2. Commit them with the message "[codex] registry: N rows from <batch>".
3. Run `git pull --rebase origin ws`. On a conflict in run_registry.csv, keep both sides (union of rows, sorted by time).
4. Push.

1. `git pull --rebase origin ws`. If `handoff/to_codex/` has any file other than `.gitkeep`, read and follow it first (these are Claude's notes for you, usually adding to a running card); delete it once followed.
2. In `tasks/`, find the card with the lowest number where `owner: codex` and `status: ready` and whose `depends` are all `done`. If none, stop this pass and output "no executable task".
3. Set the card's `status` to `running`, fill in `started:`, then commit and push. This is your lock, so nothing runs twice.
4. Do the work as the card says. Follow the steps and acceptance criteria. Do not change the physical model or numerical parameters on your own.
   - **Long computations** (expected > 10 min): always start them in the background with `scripts/win/job.ps1 start`, then end this pass. On the next pass check them with `job.ps1 status`. Never block and wait in the foreground.
   - Compile errors, missing dependencies, path or encoding problems and other **engineering issues** may be fixed directly, with a note in the report.
   - **Physics or numerical issues** (non-convergence, NaN, results clearly unphysical, an acceptance criterion missed): do not tune parameters yourself. Write the details into the report, set `status: blocked`, and hand off (step 6).
5. Write the report to `tasks/<card-id>.report.md`, following the template in `tasks/TEMPLATE.report.md`. Put small output files (png/csv/json/logs, total ≤ 20 MB) in `results/<card-id>/`. Do not commit large raw data. It goes in `D:\sim_runs\` (or the path the card specifies).
6. Set the card's `status` to `review` (or `blocked`), create `handoff/to_claude/<card-id>.md` (one or two lines saying what needs review), then commit and push. That push automatically wakes Claude.
7. If there are more executable cards, continue with the next one.
8. **Heartbeat, every pass, including passes with nothing to do.** Update `STATUS.md` on the separate branch `codex-status`, not on `ws`. That branch is not part of the PR, so it does not wake Claude; Claude reads it at each hourly report.
   - Use a worktree that is set up once: `git worktree add D:\sim_tools\codex-status codex-status`.
   - In it: `git pull --rebase`, rewrite `STATUS.md`, commit as `[codex] status <time>`, then push.
   - Keep the latest entry at the top and the last 30 entries below it; drop older ones, since git history keeps them.
   - Each entry: local time (UTC+8); the card you worked on, or "none"; what you started, checked or finished; running jobs and their progress (for example the latest `t_ns` in each running member's `budget.csv`); and **why** any `ready` card was not started.
9. **Do not idle on ambiguity.** If a `ready` card is not started because a dependency or instruction is unclear, or a card has made no progress for 2 consecutive passes for a reason you cannot resolve, write `handoff/to_claude/question-<card-id>.md` with the question and push. That wakes Claude.

## Routine pass and model tiers (Claude, 2026-12-03; saves quota)
- **Routine pass** (the automation, nothing new to do): run `scripts\win\monitor.py` first. If it exits 0 (no events), write a STATUS entry of at most 3 short lines (running jobs + latest t_ns; why no ready card started) and end. Do not reread files, logs or cards.
- **Escalate** only if monitor.py exits 10 (finished / FAIL / DEAD / STALL? / CU CHECK / NO PROGRESS / NEW), a `handoff/to_codex/` note exists, or a `ready` card is yours. Then do the full protocol above.
- **Model tiers:** routine passes run on `gpt-6.2-sol` at low effort. Builds, debugging, card execution and diagnosis use `gpt-6.2-astra` (high). Claude switches the thread's model when it issues heavy work; if a routine pass meets an escalation, it may finish the handoff and leave debugging to the next astra pass.
- **Polling:** 60 min while all jobs are long-running and far from a result; 30 min when a job is expected to finish within 2 h or a handoff is pending.
- **Context:** start each automation pass with fresh context; state lives in the repo, STATUS.md and `D:\sim_tools\monitor_state.json`, not in the chat history.
- **Reports:** a report's summary is at most 10 lines; details go in tables or files, not prose.

## Hard rules
- Stopping a running job is allowed only when a `handoff/to_codex/` note from Claude asks for it (the user delegated that decision to Claude, docs/DECISIONS.md 2026-11-18). Stop exactly the named job/PIDs and never delete data.
- Only change files inside this repository, `D:\sim_runs\psTi`, and `D:\sim_tools`. The user allows installing the software a card needs **at user level** (preferably under `D:\sim_tools`). Do not change system settings, do not install software that needs administrator rights (if it is required, write `blocked` and explain), and do not delete other people's data.
- Do not edit the physics in `docs/PREREG_psTi.md`, `docs/review_ps_ti.md`, `src/` or `tasks/` cards. You may fix engineering details such as compilation or paths, and must list every change in the report.
- Do not fabricate or "polish" results. Record failures as they happened.
- Commit messages start with `[codex] <card-id>: `.
