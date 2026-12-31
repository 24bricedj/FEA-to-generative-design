"""
The two steps before printing, for ge_tilt5, one job after the other, without Claude: fill its flat pits, judge the filled part with the third frozen verifier, predict
its resin print (print_ready.py). The list of the last queue, with all final numbers, the piston and the tilt study, is in the history of this file.

    .venv/Scripts/python break-testing/overnight.py             run everything that is not done yet
    .venv/Scripts/python break-testing/overnight.py --list      only show the list and what is done

Run it in its own window. It keeps the computer awake (not with the lid closed). Stop it with Ctrl+C. Started again, it goes on
where it was: finished jobs are skipped, and a design run continues from its last stored step. Tables and the chart are made again every time.

Writes results/print-ready/queue/summary.txt (read this first) and one log per job. It stops if the code changes in between, so that
all numbers come from the same code. Build new code in another git worktree, not in this folder.
"""
import ctypes
import hashlib
import json
import os
import subprocess
import sys
import time
from datetime import datetime
from pathlib import Path

from folders import RESULTS, ROOT

OUT = RESULTS/"print-ready"/"queue"
NUMBER, STUDY, READY = "break-testing/final_numbers.py", "break-testing/tilt_study.py", "break-testing/print_ready.py"

JOBS = [                                                    # name, folder, arguments, exit codes that count as finished, jobs it needs
    ("fill", ROOT, [READY, "fill"], (0,), []),
    ("ge_tilt5_filled", ROOT, [NUMBER, "ge_tilt5_filled"], (0,), ["fill"]),                    # as planned, and tilted by 5 degrees along the pin
    ("tilt_ge_tilt5_filled", ROOT, [STUDY, "ge_tilt5_filled", "0", "5"], (0,), ["fill"]),      # towards any side
    ("resin", ROOT, [READY, "resin"], (0,), ["fill"]),
    ("table", ROOT, [READY, "table"], (0,), ["ge_tilt5_filled", "tilt_ge_tilt5_filled"]),
]

PROOF = {}                                                  # name: a file that a job must have written to count, if it may also end with exit 1 (as a crash does)
AGAIN = ("table",)                                          # made again at every start. It takes seconds, and the last time a number may have been missing


def fingerprint(folder=ROOT):
    """One number for all code in this folder that the results depend on."""
    h = hashlib.sha256()
    for file in sorted(f for q in ("caldera/*.py", "break-testing/*.py", "examples/*.yaml", "break-testing/blind/*.yaml") for f in Path(folder).glob(q)):
        if file.name != Path(__file__).name:
            h.update(file.relative_to(folder).as_posix().encode() + file.read_bytes().replace(b"\r\n", b"\n"))
    return h.hexdigest()[:12]


def awake(on):
    """Windows: no sleep while this runs. The screen may turn off."""
    if os.name == "nt":
        ctypes.windll.kernel32.SetThreadExecutionState(0x80000000 | (0x00000001 if on else 0))


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    state_file, start, folders = OUT/"state.json", fingerprint(), {name: folder for name, folder, *_ in JOBS}
    state = json.loads(state_file.read_text(encoding="utf-8")) if state_file.exists() else {}
    done = lambda name: name not in AGAIN and state.get(name, {}).get("ok") and state[name]["code"] == fingerprint(folders[name])
    left = lambda: [name for name in folders if name not in AGAIN and not done(name)]
    written = lambda name: PROOF[name].stat().st_mtime_ns if name in PROOF and PROOF[name].exists() else None

    if "--list" in sys.argv:
        for name, *_ in JOBS:
            print(f"{'done' if done(name) else 'again' if name in AGAIN else 'open':5} {name}")
        return

    def say(text):
        line = f"{datetime.now():%d %b %H:%M}  {text}"
        print(line, flush=True)
        with open(OUT/"summary.txt", "a", encoding="utf-8") as f:
            f.write(line + "\n")

    say(f"start, code {start}, {len(left())} of {len(JOBS)} jobs open")
    awake(True)
    try:
        for name, folder, args, fine, needs in JOBS:
            if done(name):
                continue
            missing = [n for n in needs if not done(n)]
            if missing:
                say(f"{name}: SKIPPED, it needs {', '.join(missing)}")
                continue
            if not Path(folder).is_dir():
                say(f"{name}: SKIPPED, there is no {folder}")
                continue
            if fingerprint() != start:
                say("STOPPED: the code has changed since the start. Start again when it is final")
                return
            say(f"{name}: running")
            t, log, code, before = time.time(), OUT/f"{name}.log", fingerprint(folder), written(name)
            with open(log, "a", encoding="utf-8") as f:
                f.write(f"\n===== {datetime.now():%Y-%m-%d %H:%M} =====\n")
                f.flush()
                exit_code = subprocess.run([sys.executable, *args], cwd=folder, stdout=f, stderr=subprocess.STDOUT,
                                           env=os.environ | {"PYTHONUTF8": "1", "PYTHONUNBUFFERED": "1"}).returncode
            changed, proven = fingerprint(folder) != code, name not in PROOF or written(name) not in (None, before)
            ok = exit_code in fine and proven and not changed
            state[name] = dict(ok=ok, exit=exit_code, code=code, minutes=round((time.time() - t)/60, 1))
            state_file.write_text(json.dumps(state, indent=1), encoding="utf-8")
            lines = [s for s in log.read_text(encoding="utf-8", errors="replace").splitlines() if s.strip()]
            say(f"{name}: {'finished' if ok else 'FAILED'}, exit {exit_code}, {state[name]['minutes']:g} min" + (", but the CODE CHANGED while it ran" if changed else "") + ("" if proven else f", it has not written {PROOF[name].name}") + f". Last line: {lines[-1][:160]}")
        say("end, " + (f"still open: {', '.join(left())}" if left() else "every job is done"))
    except KeyboardInterrupt:
        say("stopped by hand. Start it again to go on")
    finally:
        awake(False)


if __name__ == "__main__":
    main()
