"""
Is the small plate cured? The runs of PLATE_CURE.md, each in a process of its own.

    python break-testing/plate_cure.py                         all runs that are not done yet, one after the other, with the program of this folder. Some hours, in its own window
    python break-testing/plate_cure.py --code ../linux-test    the same with the program of another folder, for comparison
    python break-testing/plate_cure.py --plate long            the second plate
    python break-testing/plate_cure.py --one t2                a single run, here and now
    python break-testing/plate_cure.py --table                 what came out so far

The check of such a plate needs about 11 GB of memory for a short time. A queue with other calculations goes first: a run is stopped, and done again later, as soon as the queue could be short of
memory. On 28 December the runs were made on GitHub's computers instead, one for each run.
Writes results/plate_cure/<which program>/<plate>/<run>.json, a folder with each part, and results/plate_cure/summary.txt.
"""
import argparse
import copy
import json
import os
import re
import shutil
import subprocess
import sys
import time
from datetime import datetime
from pathlib import Path

HERE = Path(__file__).resolve().parents[1]
CODE = Path(sys.argv[sys.argv.index("--code") + 1] if "--code" in sys.argv else HERE).resolve()
sys.dont_write_bytecode = True
sys.path[:0] = [str(CODE), str(CODE/"tests"), str(HERE/"break-testing")]
import numpy as np                                                                              # noqa: E402
import psutil                                                                                   # noqa: E402
from folders import RESULTS, _fingerprint                                                       # noqa: E402

OUT = RESULTS/"plate_cure"
PROGRAM = _fingerprint(*sorted(f for f in CODE.glob("caldera/*.py") if f.stem not in ("report", "__main__")))        # which program: all code that can change a number
QUEUE = RESULTS/"verifier-3"/"overnight"/"summary.txt"
KEEP, WINNER = 9.5, 16.0                # GB that the queue has to find when its next check starts. GE's winner has 1.28 million elements, so the verifier asks for 15.3 GB
TEST_LIMIT = 0.75*40*24*4*2.7e-3        # g: what tests/test_end_to_end.py allows, 7.78

RUNS = {                                # what is different from the test
    "t2": {}, "t1": dict(threads=1), "t3": dict(threads=3), "t8": dict(threads=8), "old": dict(env={"OPENBLAS_CORETYPE": "Nehalem", "MKL_CBWR": "COMPATIBLE"}),
    "force+": dict(force=1.001), "force-": dict(force=0.999), "start1": dict(start=1), "start2": dict(start=2), "mesh1": dict(mesh=1), "mesh2": dict(mesh=2),
    "both": dict(threads=3, force=1.0005, start=3, mesh=3)}
DISTURBED = [name for name, run in RUNS.items() if {"force", "start", "mesh"} & set(run)]
PLATES = {"test": dict(cells=(20, 2, 12), size=(40, 4, 24), tip=[[39, -1, 8], [41, 5, 16]], limit=14, runs=list(RUNS)),
          "long": dict(cells=(24, 2, 10), size=(48, 4, 20), tip=[[47, -1, 12], [49, 5, 20]], limit=25, runs=["t2", *DISTURBED])}


def write(folder, plate, run):
    """The problem file of a run: the plate of the test, or the second one, with the run's disturbance."""
    import meshio
    import yaml
    from conftest import box_mesh
    from test_end_to_end import PLATE
    p, d = PLATES[plate], copy.deepcopy(PLATE)
    X, T = box_mesh(p["cells"], p["size"], **(dict(jitter=0.01, seed=run["mesh"]) if "mesh" in run else {}))
    meshio.write_points_cells(folder/"plate.vtu", X, [("tetra", T)])
    d["regions"]["tip"] = {"all_of": [{"plane": {"normal": "x", "offset": p["size"][0]}}, {"box": p["tip"]}]}
    d["load_cases"]["down"][0]["force"] = [0, 0, -100*run.get("force", 1)]
    d["constraints"] = {"max_stress": p["limit"]}
    (folder/"plate.yaml").write_text(yaml.safe_dump(d))
    return folder/"plate.yaml"


def computer():
    info = Path("/proc/cpuinfo")
    return re.search(r"model name\s*: (.*)", info.read_text())[1] if info.exists() else os.environ.get("PROCESSOR_IDENTIFIER", "?")


def one(plate, name):
    """One run from the problem file to the checked part, as `caldera run` does it."""
    import caldera.optimize as optimizer
    from caldera.pipeline import run as caldera_run
    run, folder, t = RUNS[name], OUT/PROGRAM/plate/name, time.time()
    shutil.rmtree(folder, ignore_errors=True)
    folder.mkdir(parents=True)
    if "start" in run:
        start = optimizer.start_design
        optimizer.start_design = lambda model: np.clip(start(model) - 0.01*np.random.default_rng(run["start"]).uniform(0, 1, len(model.V)), 0.001, 1)
    r = caldera_run(write(folder, plate, run), folder/"out")
    found = dict(program=PROGRAM, computer=computer(), system=sys.platform, threads=os.environ["CALDERA_THREADS"], verifier=_fingerprint(CODE/"caldera"/"verify.py"), plate=plate, run=name, mass=r.part.mass, ok=bool(r.ok), peak=r.checked.peak, limit=PLATES[plate]["limit"],
                 rounds=[dict(mass=q["mass"], peak=q["peak"], verdict=q["verdict"], kept=q["kept"], steps=q["iterations"]) for q in r.rounds],
                 minutes=(time.time() - t)/60, memory_gb=getattr(psutil.Process().memory_info(), "peak_wset", 0)/2**30, notes=r.notes)
    folder.with_suffix(".json").write_text(json.dumps(found, indent=1), encoding="utf-8")
    print("RESULT " + json.dumps(found), flush=True)


def start(plate, name, log=None):
    """The run in a process of its own, because the libraries read their settings when they start. MKL_DYNAMIC: else MKL takes fewer threads than asked for on a computer with few cores."""
    run = RUNS[name]
    env = {**os.environ, "PYTHONUTF8": "1", "PYTHONUNBUFFERED": "1", "PYTHONDONTWRITEBYTECODE": "1", "MPLBACKEND": "Agg", "MKL_DYNAMIC": "FALSE",
           "CALDERA_THREADS": str(run.get("threads", 2)), **run.get("env", {}), "PLATE_RUN": name}
    return subprocess.Popen([sys.executable, __file__, "--one", name, "--plate", plate, "--code", str(CODE)], cwd=OUT, env=env, stdout=log, stderr=subprocess.STDOUT if log else None,
                            creationflags=getattr(subprocess, "BELOW_NORMAL_PRIORITY_CLASS", 0))


def queue():
    """How much memory the queue holds now, and how much its next check needs."""
    holds = 0.0
    for p in psutil.process_iter(["cmdline"]):
        if any("overnight.py" in q for q in p.info["cmdline"] or []):
            try:
                holds = max(holds, sum(q.memory_info().rss for q in [p, *p.children(recursive=True)])/2**30)
            except psutil.Error:
                pass
    last = re.findall(r"  (\w+): (\w+)", QUEUE.read_text(encoding="utf-8")) if QUEUE.exists() else []
    return holds, WINNER if last and last[-1][1] == "running" and "winner" in last[-1][0] else KEEP if holds else 4.0


def batch(plate, names):
    todo, running = [n for n in names if not (OUT/PROGRAM/plate/f"{n}.json").exists()], {}
    (OUT/PROGRAM/plate).mkdir(parents=True, exist_ok=True)

    def say(text):
        line = f"{datetime.now():%d %b %H:%M}  {PROGRAM} {plate}: {text}"
        print(line, flush=True)
        with open(OUT/"summary.txt", "a", encoding="utf-8") as f:
            f.write(line + "\n")

    say(f"start, {len(todo)} of {len(names)} runs open")
    while todo or running:
        time.sleep(1)
        for name, p in list(running.items()):
            if p.poll() is not None:
                del running[name]
                file = OUT/PROGRAM/plate/f"{name}.json"
                if file.exists():
                    q = json.loads(file.read_text(encoding="utf-8"))
                    say(f"{name}: {q['mass']:.3f} g, at most {q['peak']:.2f} of {q['limit']} MPa, {'meets' if q['ok'] else 'MISSES'} its limits, {len(q['rounds'])} rounds, {q['minutes']:.0f} min, {q['memory_gb']:.1f} GB")
                else:
                    say(f"{name}: CRASHED with exit {p.returncode}, see {name}.log")
        holds, needs = queue()
        free = psutil.virtual_memory().available/2**30
        if running and (free + holds < needs or free < 3):
            name, p = running.popitem()
            for q in [*psutil.Process(p.pid).children(recursive=True), psutil.Process(p.pid)]:
                q.kill()
            todo.append(name)
            say(f"{name}: stopped, the queue needs the memory ({free:.0f} GB are free). It starts again later")
            time.sleep(20)
        elif todo and not running and free + holds > needs + 9:
            name = todo.pop(0)
            with open(OUT/PROGRAM/plate/f"{name}.log", "w", encoding="utf-8") as log:
                running[name] = start(plate, name, log)
            time.sleep(5)
    say("finished")


def table():
    """Every program and plate with results: the parts, and what PLATE_CURE.md asks for."""
    for folder in sorted(q for q in OUT.glob("*/*") if q.is_dir() and any(q.glob("*.json"))):
        names = PLATES[folder.name]["runs"]
        found = {n: json.loads((folder/f"{n}.json").read_text(encoding="utf-8")) for n in names if (folder/f"{n}.json").exists()}
        print(f"\nprogram {folder.parent.name}, plate {folder.name}: {len(found)} of {len(names)} runs\n\n| Run | First part (g) | Finished (g) | At most (MPa) | Limits | Rounds | Processor |\n|---|---|---|---|---|---|---|")
        for n, q in found.items():
            print(f"| `{n}` | {q['rounds'][0]['mass']:.3f} | {q['mass']:.3f} | {q['peak']:.2f} of {q['limit']} | {'met' if q['ok'] else '**missed**'} | {len(q['rounds'])} | {q.get('computer', '?')} |")
        for what, some in (("all", list(found)), ("disturbed", [n for n in found if n in DISTURBED])):
            if some:
                m = [found[n]["mass"] for n in some]
                print(f"{what}: {len(m)} runs, {min(m):.3f} to {max(m):.3f} g, the heaviest is {100*(max(m)/min(m) - 1):.1f}% heavier; {sum(found[n]['ok'] for n in some)} meet every limit"
                      + (f"; {sum(q < TEST_LIMIT for q in m)} below {TEST_LIMIT:.2f} g" if folder.name == "test" else ""))


if __name__ == "__main__":
    a = argparse.ArgumentParser()
    a.add_argument("--code", default=str(HERE))
    a.add_argument("--plate", choices=list(PLATES), default="test")
    a.add_argument("--one", choices=list(RUNS))
    a.add_argument("--runs", nargs="+", choices=list(RUNS))
    a.add_argument("--table", action="store_true")
    a = a.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    if a.one and os.environ.get("PLATE_RUN") != a.one:
        sys.exit(start(a.plate, a.one).wait())
    table() if a.table else one(a.plate, a.one) if a.one else batch(a.plate, a.runs or PLATES[a.plate]["runs"])
