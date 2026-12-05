import os
from pathlib import Path
import subprocess
import sys


SCRIPT = Path(__file__).resolve().parents[1] / "scripts" / "win" / "monitor.py"


def test_monitor_classifies_events_on_strict_gbk_stdout(tmp_path):
    job = tmp_path / "example"
    job.mkdir()
    (job / "job.json").write_text('{}', encoding="utf-8")
    (job / "stdout.log").write_bytes(b"last line: \xff\n")
    (job / "exitcode.txt").write_text("0", encoding="ascii")
    for expected_code in (10, 0):
        run = subprocess.run(
            [sys.executable, str(SCRIPT), "--root", str(tmp_path),
             "--state", str(tmp_path / "state.json")],
            env={**os.environ, "PYTHONIOENCODING": "gbk:strict"}, capture_output=True,
        )
        assert run.returncode == expected_code, run.stderr
        assert b"last line: \\ufffd" in run.stdout
        assert (b"FINISHED example: exit 0" if expected_code else b"EVENTS: none") in run.stdout
