"""
All final numbers and the tilt study with the second frozen verifier, one job after the other, without Claude. At the end the first piston, if it is ready.

    .venv/Scripts/python break-testing/overnight.py             run everything that is not done yet
    .venv/Scripts/python break-testing/overnight.py --list      only show the list and what is done

Run it in its own window. It keeps the computer awake (not with the lid closed). Stop it with Ctrl+C. Started again, it goes on
where it was: finished jobs are skipped, and a design run continues from its last stored step.

Writes results/verifier-2/overnight/summary.txt (read this first) and one log per job. results/verifier-2/old_and_new.md has the old and the new numbers side by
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
PISTON = RESULTS/"worktrees"/"piston-0"                     # branch piston-0. Its two jobs are skipped if the folder is not there when their turn comes

JOBS = [                                                    # name, folder, arguments, exit codes that count as finished, jobs it needs
    ("ge_tilt5", ROOT, [NUMBER, "ge_tilt5"], (0,), []),     # first the two brackets that the old verifier had judged in two ways
    ("tilt_0_ge_tilt5", ROOT, [STUDY, "ge_tilt5", "0"], (0,), []),
    ("ge_side5", ROOT, [NUMBER, "ge_side5"], (0,), []),
    ("tilt_0_ge_side5", ROOT, [STUDY, "ge_side5", "0"], (0,), []),
    *[(name, ROOT, [NUMBER, name], (0,), []) for name in ("ge_bracket", "ge_bracket_walls", "engine_mount", "engine_mount_overhang", "upright", "bell_crank", "ge_254g", "ge_254g_walls", "ge_winner")],
    ("table", ROOT, TABLE, (0,), []),
    ("tilt_ge_tilt5", ROOT, [STUDY, "ge_tilt5", "5", "10", "allowed"], (0,), []),
    ("tilt_ge_side5", ROOT, [STUDY, "ge_side5", "5", "10", "allowed"], (0,), []),
    ("tilt_ge_bracket", ROOT, [STUDY, "ge_bracket", "5", "10", "allowed"], (0,), ["ge_bracket"]),
    ("tilt_ge_winner", ROOT, [STUDY, "ge_winner", "0", "5", "10"], (0,), []),
    ("pin_ge_tilt5", ROOT, [STUDY, "ge_tilt5", "pin", "allowed"], (0,), []),
    ("pin_ge_side5", ROOT, [STUDY, "ge_side5", "pin", "allowed"], (0,), []),
    ("chart", ROOT, ["break-testing/tilt_chart.py", str(NUMBERS/"ge_tilt.png")], (0,), ["tilt_ge_side5"]),
    ("table_at_the_end", ROOT, TABLE, (0,), []),
    ("piston", PISTON, ["-m", "caldera", "run", "examples/piston_pressure.yaml", "--out", str(RESULTS/"piston")], (0, 1), []),      # 1: a part came out but misses a limit
    ("piston_heat", PISTON, ["break-testing/piston_study.py", "finished"], (0,), ["piston"]),
]


def fingerprint():
    """One number for all code that the results depend on."""
    h = hashlib.sha256()
    for file in sorted([*ROOT.glob("caldera/*.py"), *ROOT.glob("break-testing/*.py"), *ROOT.glob("examples/*.yaml"), *ROOT.glob("break-testing/blind/*.yaml")]):
        if file.resolve() != Path(__file__).resolve():
            h.update(file.relative_to(ROOT).as_posix().encode() + file.read_bytes().replace(b"\r\n", b"\n"))
    return h.hexdigest()[:12]


def awake(on):
    """Windows: no sleep while this runs. The screen may turn off."""
    if os.name == "nt":
        ctypes.windll.kernel32.SetThreadExecutionState(0x80000000 | (0x00000001 if on else 0))


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    state_file, code = OUT/"state.json", fingerprint()
    state = json.loads(state_file.read_text(encoding="utf-8")) if state_file.exists() else {}
    done = lambda name: state.get(name, {}).get("ok") and state[name]["code"] == code

    if "--list" in sys.argv:
        for name, *_ in JOBS:
            print(f"{'done' if done(name) else 'open':5} {name}")
        return

    def say(text):
        line = f"{datetime.now():%d %b %H:%M}  {text}"
        print(line, flush=True)
        with open(OUT/"summary.txt", "a", encoding="utf-8") as f:
            f.write(line + "\n")

    say(f"start, code {code}, {sum(not done(n) for n, *_ in JOBS)} of {len(JOBS)} jobs open")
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
            if fingerprint() != code:
                say("STOPPED: the code has changed since the start. Start again when it is final")
                return
            say(f"{name}: running")
            t, log = time.time(), OUT/f"{name}.log"
            with open(log, "a", encoding="utf-8") as f:
                f.write(f"\n===== {datetime.now():%Y-%m-%d %H:%M} =====\n")
                f.flush()
                exit_code = subprocess.run([sys.executable, *args], cwd=folder, stdout=f, stderr=subprocess.STDOUT,
                                           env=os.environ | {"PYTHONUTF8": "1", "PYTHONUNBUFFERED": "1"}).returncode
            changed = fingerprint() != code
            ok = exit_code in fine and not changed
            state[name] = dict(ok=ok, exit=exit_code, code=code, minutes=round((time.time() - t)/60, 1))
            state_file.write_text(json.dumps(state, indent=1), encoding="utf-8")
            lines = [s for s in log.read_text(encoding="utf-8", errors="replace").splitlines() if s.strip()]
            say(f"{name}: {'finished' if ok else 'FAILED'}, exit {exit_code}, {state[name]['minutes']:g} min" + (", but the CODE CHANGED while it ran" if changed else "") + f". Last line: {lines[-1][:160]}")
        say(f"end, {sum(bool(done(n)) for n, *_ in JOBS)} of {len(JOBS)} jobs done")
    except KeyboardInterrupt:
        say("stopped by hand. Start it again to go on")
    finally:
        awake(False)


if __name__ == "__main__":
    main()
