"""
The long calculations that are left on `side-loads`, one after the other, without Claude.

    .venv/Scripts/python break-testing/overnight.py             run everything that is not done yet
    .venv/Scripts/python break-testing/overnight.py --list      only show the list and what is done

Run it in its own window. It keeps the computer awake (not with the lid closed). Stop it with Ctrl+C. Started again, it goes on
where it was: finished jobs are skipped, and the design run continues from its last stored step.

Writes results/overnight/summary.txt (read this first) and one log per job. It stops if the code changes in between, so that
all numbers come from the same code. Build new code in a git worktree, not in this folder.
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

ROOT = Path(os.environ.get("OVERNIGHT_ROOT", Path(__file__).resolve().parents[1]))
OUT = ROOT/"results"/"overnight"
FROZEN = ROOT/"results"/"code"/"2f7c1dd"                    # the read-only copy that designed the side force bracket
STUDY = "break-testing/tilt_study.py"

JOBS = [                                                    # name, folder, arguments, exit codes that count as finished, jobs it needs
    ("design_tilt5", FROZEN, ["-m", "caldera", "run", "../../../examples/ge_bracket_tilt5.yaml", "--out", "../../ge_bracket_tilt5"], (0, 1), []),   # 1: a part came out but misses a limit
    ("judge_tilt5", ROOT, ["break-testing/final_numbers.py", "ge_tilt5"], (0,), ["design_tilt5"]),
    ("tilt_ge_tilt5", ROOT, [STUDY, "ge_tilt5", "0", "5", "10", "allowed"], (0,), ["judge_tilt5"]),
    ("tilt_ge_side5", ROOT, [STUDY, "ge_side5", "0", "5", "10", "allowed"], (0,), []),
    ("tilt_ge_bracket", ROOT, [STUDY, "ge_bracket", "5", "10", "allowed"], (0,), []),
    ("tilt_ge_winner", ROOT, [STUDY, "ge_winner", "0", "5", "10"], (0,), []),
    ("chart", ROOT, ["-X", "utf8", "break-testing/tilt_chart.py", "images/ge_tilt.png"], (0,), ["tilt_ge_side5"]),
    ("pin_ge_tilt5", ROOT, [STUDY, "ge_tilt5", "pin", "allowed"], (0,), ["judge_tilt5"]),
    ("pin_ge_side5", ROOT, [STUDY, "ge_side5", "pin", "allowed"], (0,), []),
]


def fingerprint():
    """One number for all code that the results depend on."""
    h = hashlib.sha256()
    for file in sorted([*ROOT.glob("caldera/*.py"), *ROOT.glob("break-testing/*.py"), *ROOT.glob("examples/ge_*.yaml"), *FROZEN.glob("caldera/*.py")]):
        if file.resolve() != Path(__file__).resolve():
            h.update(file.relative_to(ROOT).as_posix().encode() + file.read_bytes().replace(b"\r\n", b"\n"))
    return h.hexdigest()[:12]


def awake(on):
    """Windows: no sleep while this runs. The screen may turn off."""
    if os.name == "nt":
        ctypes.windll.kernel32.SetThreadExecutionState(0x80000000 | (0x00000001 if on else 0))


def main():
    if not FROZEN.is_dir():
        sys.exit(f"{FROZEN} is missing, so the 5 degree design cannot run with the frozen code. Nothing was started.")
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
