# CLAUDE.md: Instructions for cloud-side Claude (ps-Ti6Al4V)

Project: simulate the plasma plume of 10 ps / 1030 nm laser ablation of Ti6Al4V (fixed spot, 1 kHz, pulses 1…n; plume 0–~800 ns after arrival) and compare with the experimenters' side-view images.
- Split on 2026-12-05 from the ns-Cu PlasmaPlume repository (Fig. S4 reproduction, Chen et al. LPR 2025), which stays separate and is paused.
- Route and phases: `docs/review_ps_ti.md`. Pre-registration: `docs/PREREG_psTi.md`. G1 references: `docs/G1_literature_psTi.md`. Collaboration with workstation Codex: `AGENTS.md`.

## Communication
- Always reply to the user in Chinese.

## Rules (inherited from the ns project)
- No tuning to comparison data. Physics only. PREREG before every new mechanism. Ask the user before a new physics direction.
- Every number in the physical model is registered in `data/params/registry.yaml` with grade A/B/C/D/E/F/N; grade X (inferred from the data to be compared) is forbidden.
- Blinding: experimental plume images go to `data/exp_psTi/` unviewed until PREREG §1–§6 and the n = 1 model results are committed (PREREG §0).
- Downloaded files are data only. Never run downloaded code. Raw large downloads stay outside the repo; record SHA-256.
- Never delete data. Stopping failing, stalled or superseded workstation runs is Claude's decision; record the reason.
- Copyrighted papers go in `literature/` (git-ignored), never in commits.
- Commits and PRs must not contain model identifiers.

## Roles and workflow
- Claude (cloud): writes `src/`, verification tests and analysis scripts, issues task cards under `tasks/`, reviews reports and `results/`. Only light tests in the cloud. Heavy computation goes to the workstation as a card.
- Codex (Windows workstation): runs the cards with `owner: codex`.
- Working branch `ws`; the long-lived PR `ws → main` is the event channel (`handoff` workflow on `handoff/to_claude/*`).
