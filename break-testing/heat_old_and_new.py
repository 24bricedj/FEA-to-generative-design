"""
The three parts of HEAT_REPORT.md once more, designed and checked from nothing with the code as it is now, next to the numbers of an older run.

    python break-testing/heat_old_and_new.py OLD NEW

OLD is a results folder with heat_bracket_study/study.json and heated_plate/summary.json in it, and is only read. NEW is a folder that does not exist yet.
Writes NEW/old_and_new.json. Every number is calculated and none is tested. These are checks and no verifications: the verifier does not know heat.
"""
import json
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT), str(ROOT/"break-testing")]
from heat_bracket_study import NAMES, numbers                      # noqa: E402

from caldera.geometry import load_geometry                         # noqa: E402
from caldera.heat_check import check_heat                          # noqa: E402
from caldera.model import build_model                              # noqa: E402
from caldera.pipeline import run                                   # noqa: E402
from caldera.problem import load_problem                           # noqa: E402


def compare(old, new, log=print):
    new.mkdir(parents=True)                                        # never into a folder with results in it
    quiet = lambda *a, **k: None
    read = lambda f: json.loads(f.read_text(encoding="utf-8"))
    commit = subprocess.run(["git", "-C", str(ROOT), "rev-parse", "--short", "HEAD"], capture_output=True, text=True).stdout.strip()
    found = {"commit": commit, "old": dict(read(old/"heat_bracket_study"/"study.json")), "new": {}}
    warm = load_problem(ROOT/"examples"/"heat_bracket.yaml")
    exclude = build_model(warm, load_geometry(warm.geometry, warm.regions)).exclude
    for name, what in NAMES.items():
        t = time.time()
        r = run(ROOT/"examples"/f"{name}.yaml", new/name, log=quiet)
        c = check_heat(warm, r.part.nodes, r.part.tets, r.part.regions, exclude, log=quiet)
        found["new"][what] = {**numbers(r.part, c), "its own limits are met": bool(r.ok), "rounds": len(r.rounds)}
        log(f"{what}: {time.time() - t:.0f} s", flush=True)
        for age in ("old", "new"):
            n = found[age][what]
            log(f"  {age}: {n['mass_g']:.4f} g, {n['highest_temperature']['value']:.4f} °C, "
                + ", ".join(f"{k} {v['value']:.4f} MPa" for k, v in n["highest_stress"].items()) + f", every limit met: {all(q['met'] for q in n['limits'])}", flush=True)
    r = run(ROOT/"examples"/"heated_plate.yaml", new/"heated_plate", log=quiet)
    for age, folder in (("old", old), ("new", new)):
        s = read(folder/"heated_plate"/"summary.json")
        found[age]["heated plate"] = {k: s[k] for k in ("mass_g", "limits", "ok")}
        log(f"  plate, {age}: {s['mass_g']:.4f} g, " + ", ".join(f"{q['name']} {q['value']:.4f} of {q['limit']}" for q in s["limits"]) + f", ok: {s['ok']}", flush=True)
    (new/"old_and_new.json").write_text(json.dumps(found, indent=1), encoding="utf-8")
    return found


if __name__ == "__main__":
    compare(*map(Path, sys.argv[1:3]))
