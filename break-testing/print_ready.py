"""
The two steps before printing, for the GE bracket for tilted loads (ge_tilt5): fill its flat pits, then judge the filled part.

    python break-testing/print_ready.py fill       fills it (caldera/pits.py) -> results/print-ready/ge_tilt5_filled.stl, fill.json and work/ge_tilt5_filled.npz
    python break-testing/print_ready.py resin      the resin predictions for the filled part, by the method of resin_test.py -> resin_ge_tilt5_filled.json
    python break-testing/print_ready.py table      before and after, side by side

The filled part is judged by final_numbers.py ge_tilt5_filled (the problem file: GE's four loads, and the pulls tilted by 5 degrees along the pin) and by
tilt_study.py ge_tilt5_filled 0 5 (GE's four loads alone, and tilted by 5 degrees towards any side), as ge_tilt5 was. overnight.py runs all of it, one job after the other.
Everything it makes follows GE's design space and stays out of git.
"""
import json
import sys

import numpy as np
from final_numbers import NUMBERS, RESULTS, the_part

from caldera import store
from caldera.part import part_size, write_stl
from caldera.pits import fill_pits, pits

OUT, NAME = RESULTS/"print-ready", "ge_tilt5_filled"


def fill():
    _, model, part = the_part("ge_tilt5")
    new, places = fill_pits(model, part)
    drawn = np.unique(part.triangles[part.own])
    assert np.array_equal(new.vertices[drawn], part.vertices[drawn]) and np.array_equal(new.triangles, part.triangles), "a drawn face has moved"
    (OUT/"work").mkdir(parents=True, exist_ok=True)
    store.save(OUT/"work"/f"{NAME}.npz", "filled", (None, new, None))
    write_stl(OUT/f"{NAME}.stl", new.vertices, new.triangles)
    left = pits(new.vertices, new.triangles, part_size(model))[0]
    keep = ("thinnest_wall", "narrowest_gap", "watertight", "bodies", "cavities", "holes", "degenerate", "volume")
    done = dict(mass_before_g=part.mass, mass_after_g=new.mass, places=places, pits_left=len(left), before={k: part.checks[k] for k in keep}, after={k: new.checks[k] for k in keep})
    (OUT/"fill.json").write_text(json.dumps(done, indent=1, default=float), encoding="utf-8")
    print(json.dumps(done, default=float), flush=True)
    if left or not all(p["filled"] for p in places):
        raise SystemExit("a pit is left")


def resin():
    """The contest bracket goes first: its numbers of 25 December have to come out again, or this is another method."""
    from orientation import ways
    from resin_test import predict
    from robustness import OUT as OLD
    from robustness import the_part as printed
    old, again = json.loads((OLD/"resin.json").read_text())["ours"]["holds"], predict("ours", *printed("ours"))["holds"]
    for hold in old:
        for what in ("stiffness_N_per_mm", "tension_MPa"):
            assert np.isclose(again[hold][what], old[hold][what], rtol=1e-3), (hold, what, old[hold][what], again[hold][what])
    problem, model, part = the_part(NAME)
    found = predict(NAME, problem, model, part)
    found["ways"] = ways(NAME, part, found["holds"])
    (OUT/f"resin_{NAME}.json").write_text(json.dumps(found, indent=1), encoding="utf-8")


def table():
    final = json.loads((NUMBERS/"final"/"numbers.json").read_text(encoding="utf-8"))
    tilt = lambda name, angle: json.loads((NUMBERS/"tilt"/f"{name}_{angle}.json").read_text(encoding="utf-8"))
    print("| | " + " | ".join(("ge_tilt5", NAME)) + " |\n|---|---|---|")
    both = [final["ge_tilt5"], final[NAME]]
    print("| mass | " + " | ".join(f"{q['mass']:.3f} g" for q in both) + " |")
    for a, b in zip(*(q["limits"] for q in both)):
        print(f"| problem file, {a['name']}, limit {a['limit']:g} | " + " | ".join(f"{q['value']:.1f}{'' if q['met'] else ' MISSED'}" for q in (a, b)) + " |")
    print("| problem file, verdict | " + " | ".join(f"{'passes' if q['ok'] else 'MISSES'}, rising: {q['rising'] or 'none'}" for q in both) + " |")
    for angle in (0, 5):
        for (n, a, limit, k), (_, b, _, m) in zip(tilt("ge_tilt5", angle)["stress"], tilt(NAME, angle)["stress"]):
            print(f"| {angle} degrees to any side, {n}, limit {limit:g} | {a:.1f}{'' if k else ' MISSED'} | {b:.1f}{'' if m else ' MISSED'} |")


if __name__ == "__main__":
    dict(fill=fill, resin=resin, table=table)[sys.argv[1]]()
