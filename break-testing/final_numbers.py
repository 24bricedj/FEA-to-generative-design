"""
The final numbers: every finished part, judged once more by the frozen verifier.

    python break-testing/final_numbers.py                       all of them, one after the other (about two hours)
    python break-testing/final_numbers.py upright ge_bracket    only these

Nothing is designed or changed. A part is taken as the run that made it stored it. Its new report, summary and log are in
results/final/<name>. What is there already is not done again, unless the rules of the verifier have changed since.

ge_bracket_walls, ge_254g_walls: the same parts, held at the walls of the bolt holes only, as GE's winner is.

It needs the results of the runs, which are not in the repository, and for the brackets data that may not be.
"""
import dataclasses
import json
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(Path(__file__).parent))
from robustness import walls_only                                                               # noqa: E402

from caldera import report, store                                                               # noqa: E402
from caldera.geometry import load_geometry                                                      # noqa: E402
from caldera.model import build_model                                                           # noqa: E402
from caldera.pipeline import Log, Result, _deliver, _printable, verify_stl                      # noqa: E402
from caldera.problem import load_problem                                                        # noqa: E402
from caldera.verify import RULES, verify                                                        # noqa: E402

EXAMPLES, BLIND, RESULTS = ROOT/"examples", ROOT/"break-testing"/"blind", ROOT/"results"
WINNER = RESULTS/"break"/"winner_input"
PARTS = {                                                   # name -> (problem file, the round that was delivered)
    "engine_mount": (EXAMPLES/"engine_mount.yaml", "engine_mount/work/result2.npz"),
    "engine_mount_overhang": (RESULTS/"_work"/"tools"/"mount_overhang.yaml", "engine_mount_overhang/work/result2.npz"),
    "upright": (EXAMPLES/"upright.yaml", "upright/work/result3.npz"),
    "bell_crank": (BLIND/"bell_crank_rounded.yaml", "blind_bell_crank_rounded/work/result1.npz"),
    "ge_bracket": (EXAMPLES/"ge_bracket.yaml", "ge_bracket/work/result1.npz"),
    "ge_bracket_walls": (EXAMPLES/"ge_bracket.yaml", "ge_bracket/work/result1.npz"),
    "ge_254g": (EXAMPLES/"ge_bracket.yaml", "ge_254g/work/result2.npz"),
    "ge_254g_walls": (EXAMPLES/"ge_bracket.yaml", "ge_254g/work/result2.npz"),
    "ge_winner": (WINNER/"winner.yaml", None),
}


def judge(name):
    source, file = PARTS[name]
    out = RESULTS/"final"/name
    if file is None:
        return verify_stl(source, WINNER/"winner.stl", out)
    out.mkdir(parents=True, exist_ok=True)
    say = Log(out/"log.txt")
    problem = load_problem(source)
    model = build_model(problem, load_geometry(problem.geometry, problem.regions))
    with np.load(RESULTS/file) as f:
        key = str(f["key"])
    part = store.load(RESULTS/file, key)[1]
    if name.endswith("_walls"):
        regions, info = walls_only(part)
        part = dataclasses.replace(part, regions=regions)
        say(f"held at the walls of the bolt holes only: {info['area_walls']:.0f} of {info['area_all']:.0f} mm^2")
    say(f"{name}: {part.mass:.4g} g, {len(part.tets)} tets, as it was stored in {file}")
    checked = verify(problem, part.nodes, part.tets, part.regions, model.exclude, log=say)
    ok = all(met for *_, met in checked.limits) and _printable(problem, part)
    r = Result(problem, model, None, part, checked, [], [], ok, out, False, time.time() - say.start, [*part.notes, *checked.notes])
    _deliver(r, report, say)
    say.file.close()
    return r


def main(names):
    table = RESULTS/"final"/"numbers.json"
    table.parent.mkdir(parents=True, exist_ok=True)
    for name in names or PARTS:
        known = json.loads(table.read_text(encoding="utf-8")) if table.exists() else {}
        if known.get(name, {}).get("rules") == RULES:
            continue
        r = judge(name)
        v = r.checked
        known[name] = dict(rules=RULES, mass=r.part.mass, ok=r.ok, limits=[dict(name=n, value=a, limit=b, met=bool(c)) for n, a, b, c in v.limits], rising=v.rising, bounded=bool(v.bounded),
                           at_most=float(v.peak), computed=float(v.finest), places=v.places, rise=v.rise, needed=v.needed, element=v.size, tets=len(r.part.tets),
                           stiffness_error=v.stiffness_error, compliance={k: float(q) for k, q in v.compliance.items()}, notes=v.notes, seconds=round(r.seconds))
        table.write_text(json.dumps(known, indent=1, default=float), encoding="utf-8")


if __name__ == "__main__":
    main(sys.argv[1:])
