"""One-command pass check for the workstation (Codex routine passes; see AGENTS.md "Routine pass").

    D:\\sim_tools\\envs\\lipsim\\python.exe scripts\\win\\monitor.py [--root D:\\sim_runs] [--stall-min 45] [--state D:\\sim_tools\\monitor_state.json]

What it does, read-only (never starts, stops or deletes anything):
  - every job under <root>/<id>/job.json: alive (pid), finished (exitcode.txt, value), last stdout line;
  - every budget.csv under <root> written in the last 48 h: latest t_ns, progress since the previous call,
    Cu check M_Cu / M_src (after the source is on) and the domain mass change;
  - stall: a live job whose directory tree has had no file written for --stall-min minutes, or a budget.csv whose
    t_ns did not advance since the previous call while its job is alive;
  - image sets: metrics*.csv / frames written since the previous call are listed as NEW.
Prints a short table and one line per event. Exit code: 0 = nothing changed that needs judgement (routine pass may end
with a STATUS entry); 10 = something finished, failed, stalled, a Cu check is off by > 1 %, or a new result appeared
(escalate: do the card's handoff work with the full model).
Each event is reported once: the next call lists it under KNOWN and does not escalate on it again.
Delete the state file to re-report everything.
"""
from __future__ import annotations

import argparse
import csv
import json
import os
import subprocess
import sys
import time
from pathlib import Path

NOW = time.time()


def alive(pid: int) -> bool:
    if os.name == "nt":
        r = subprocess.run(["tasklist", "/FI", f"PID eq {pid}", "/NH"], capture_output=True, text=True)
        return str(pid) in r.stdout
    try:
        os.kill(pid, 0)
        return True
    except OSError:
        return False


def newest_mtime(d: Path, limit: int = 20000) -> float:
    best, n = 0.0, 0
    for p, _, files in os.walk(d):
        for f in files:
            n += 1
            try:
                best = max(best, os.path.getmtime(os.path.join(p, f)))
            except OSError:
                pass
            if n > limit:
                return best
    return best


def last_line(p: Path) -> str:
    try:
        with open(p, "rb") as f:
            f.seek(0, 2)
            f.seek(max(f.tell() - 4096, 0))
            lines = [x for x in f.read().decode("utf-8", "replace").splitlines() if x.strip()]
        return lines[-1][:140] if lines else ""
    except OSError:
        return ""


def budget(p: Path):
    with open(p, newline="") as f:
        rows = list(csv.DictReader(f))
    if not rows:
        return None
    first, last = rows[0], rows[-1]
    g = lambda r, k: float(r.get(k) or 0.0)
    t = g(last, "t_ns")
    msrc, mcu = g(last, "M_src"), g(last, "M_Cu")
    cu = mcu / msrc if msrc > 0 else None
    m0 = g(first, "M_total")
    dm = (g(last, "M_total") - m0 - msrc) / m0 if m0 > 0 else None
    return {"t_ns": t, "cu_ratio": cu, "dm_domain": dm}


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", type=Path, default=Path(os.environ.get("SIM_RUN_ROOT", r"D:\sim_runs")))
    ap.add_argument("--stall-min", type=float, default=45.0)
    ap.add_argument("--state", type=Path, default=Path(r"D:\sim_tools\monitor_state.json"))
    a = ap.parse_args(argv)
    prev = {}
    if a.state.exists():
        try:
            prev = json.loads(a.state.read_text())
        except ValueError:
            prev = {}
    last_call = prev.get("time", NOW - 3600)
    events, state = [], {"time": NOW, "budget": {}, "jobs": {}}

    print(f"{'job':<28}{'state':<10}{'idle_min':>9}  last stdout")
    for meta in sorted(a.root.glob("*/job.json")):
        try:
            m = json.loads(meta.read_text(encoding="utf-8-sig"))
        except (ValueError, OSError):
            continue
        d, jid = meta.parent, m.get("id", meta.parent.name)
        ec = d / "exitcode.txt"
        if ec.exists():
            code = ec.read_text().strip()
            st = "done" if code == "0" else f"FAIL({code})"
            if ec.stat().st_mtime > last_call:
                events.append(f"FINISHED {jid}: exit {code}")
            elif os.path.getmtime(meta) < NOW - 48 * 3600:
                continue  # old finished job, not shown
        elif alive(int(m.get("pid", 0))):
            idle = (NOW - newest_mtime(d)) / 60
            st = "running"
            if idle > a.stall_min:
                st = "STALL?"
                events.append(f"STALL? {jid}: no file written for {idle:.0f} min")
        else:
            st = "DEAD"
            events.append(f"DEAD {jid}: pid gone, no exitcode.txt")
        state["jobs"][jid] = st
        idle = (NOW - newest_mtime(d)) / 60 if st in ("running", "STALL?") else float("nan")
        print(f"{jid:<28}{st:<10}{idle:>9.0f}  {last_line(d / 'stdout.log')}")

    print(f"\n{'budget.csv (48 h)':<60}{'t_ns':>9}{'dt_ns':>8}{'Cu/src':>8}{'dM_dom':>9}")
    for b in sorted(a.root.rglob("budget.csv")):
        if b.stat().st_mtime < NOW - 48 * 3600:
            continue
        try:
            r = budget(b)
        except (OSError, ValueError, csv.Error):
            r = None
        if r is None:
            continue
        key = str(b.relative_to(a.root).parent)
        t0 = prev.get("budget", {}).get(key)
        dt = r["t_ns"] - t0 if t0 is not None else float("nan")
        state["budget"][key] = r["t_ns"]
        cu = r["cu_ratio"]
        cs = f"{cu:.4f}" if cu is not None else "-"
        dm = f"{r['dm_domain']:+.2e}" if r["dm_domain"] is not None else "-"
        print(f"{key[-60:]:<60}{r['t_ns']:>9.2f}{dt:>8.2f}{cs:>8} {dm:>9}")
        if cu is not None and abs(cu - 1) > 0.01 and r["t_ns"] > 20:
            events.append(f"CU CHECK {key}: M_Cu/M_src = {cu:.4f}")
        if t0 is not None and dt == 0 and b.stat().st_mtime < NOW - a.stall_min * 60:
            events.append(f"NO PROGRESS {key}: t_ns {r['t_ns']:.2f} unchanged since last call")

    new = [p for pat in ("metrics*.csv", "COMPARISON_*.md", "*.report.md")
           for p in a.root.rglob(pat) if p.stat().st_mtime > last_call]
    for p in sorted(new)[:20]:
        events.append(f"NEW {p.relative_to(a.root)}")

    # report each event once: an event already reported by an earlier call is "known" and does not escalate
    seen = set(prev.get("seen", []))
    fresh = [e for e in events if e.split(":")[0] not in seen or e.startswith("NEW ")]
    known = [e for e in events if e not in fresh]
    state["seen"] = sorted(seen | {e.split(":")[0] for e in events if not e.startswith("NEW ")})
    a.state.parent.mkdir(parents=True, exist_ok=True)
    a.state.write_text(json.dumps(state))
    print("\nEVENTS:" if fresh else "\nEVENTS: none")
    for e in fresh:
        print("  " + e)
    if known:
        print(f"KNOWN (reported before, not escalated): {len(known)}")
    return 10 if fresh else 0


if __name__ == "__main__":
    # A redirected Windows console may not encode every character in a job log.
    sys.stdout.reconfigure(errors="backslashreplace")
    sys.exit(main())
