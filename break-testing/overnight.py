"""
All final numbers, the first piston and the tilt study with the third frozen verifier, one job after the other, without Claude.
The piston has a folder of its own: its branch with this verifier merged in.

    .venv/Scripts/python break-testing/overnight.py             run everything that is not done yet
    .venv/Scripts/python break-testing/overnight.py --list      only show the list and what is done

Run it in its own window. It keeps the computer awake (not with the lid closed). Stop it with Ctrl+C. Started again, it goes on
where it was: finished jobs are skipped, and a design run continues from its last stored step. Tables and the chart are made again every time.

Writes results/verifier-3/overnight/summary.txt (read this first) and one log per job. results/verifier-3/old_and_new.md has the old and the new numbers side by
side. It stops if the code changes in between, so that all numbers come from the same code. Build new code in another git worktree, not in this folder.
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

from folders import NUMBERS, RESULTS, ROOT

OUT = NUMBERS/"overnight"
NUMBER, STUDY, TABLE = "break-testing/final_numbers.py", "break-testing/tilt_study.py", ["break-testing/old_and_new.py"]
PISTON = RESULTS/"worktrees"/"piston-1"                     # branch piston-1. Its two jobs are skipped if the folder is not there when their turn comes

JOBS = [                                                    # name, folder, arguments, exit codes that count as finished, jobs it needs
    ("ge_tilt5", ROOT, [NUMBER, "ge_tilt5"], (0,), []),     # first what the new rules may change
    ("piston", PISTON, ["-m", "caldera", "run", "examples/piston_pressure.yaml", "--out", str(RESULTS/"piston")], (0, 1), []),      # 1: a part came out but misses a limit
    ("piston_heat", PISTON, ["break-testing/piston_study.py", "finished"], (0,), ["piston"]),
    *[(name, ROOT, [NUMBER, name], (0,), []) for name in ("ge_bracket_walls", "ge_winner", "ge_bracket", "engine_mount", "engine_mount_overhang", "upright", "bell_crank", "ge_254g", "ge_254g_walls")],
    ("table", ROOT, TABLE, (0,), []),
    ("tilt_ge_tilt5", ROOT, [STUDY, "ge_tilt5", "0", "5", "10", "allowed"], (0,), []),
    ("tilt_ge_bracket", ROOT, [STUDY, "ge_bracket", "5", "10", "allowed"], (0,), ["ge_bracket"]),
    ("tilt_ge_winner", ROOT, [STUDY, "ge_winner", "0", "5", "10"], (0,), []),
    ("pin_ge_tilt5", ROOT, [STUDY, "ge_tilt5", "pin", "allowed"], (0,), []),
    ("ge_side5", ROOT, [NUMBER, "ge_side5"], (0,), []),     # last: it has less than 1% to spare, so it is marginal at best
    ("tilt_ge_side5", ROOT, [STUDY, "ge_side5", "0", "5", "10", "allowed"], (0,), []),
    ("pin_ge_side5", ROOT, [STUDY, "ge_side5", "pin", "allowed"], (0,), []),
    ("chart", ROOT, ["break-testing/tilt_chart.py", str(NUMBERS/"ge_tilt.png")], (0,), ["tilt_ge_side5"]),
    ("table_at_the_end", ROOT, TABLE, (0,), []),
]

PROOF = {"piston": RESULTS/"piston"/"summary.json"}         # a crash ends with exit 1 too, so this job only counts if it has written this file
AGAIN = "table", "chart", "table_at_the_end"                # made again at every start. It takes seconds, and the last time a number may have been missing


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
