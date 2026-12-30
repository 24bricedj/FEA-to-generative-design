"""
The verifier on shapes whose exact stress is known (tests/known_answers.py), each on many random meshes. No part of this project is among them.

    python break-testing/known_shapes.py                              every shape, 6 meshes each, with the verifier in this folder
    python break-testing/known_shapes.py --code ../verifier-2         the same shapes and meshes with the verifier in another folder
    python break-testing/known_shapes.py --only corner --seeds 0 20   only shapes whose name begins with this, other meshes
    python break-testing/known_shapes.py --show a.json b.json         the tables of finished runs, side by side

What has to come out: at a smooth fillet or cavity the stress settles, and the bound contains the exact stress. At a true sharp inside corner and at a slit it
counts as rising, because the exact stress is infinite there. Four processes side by side, some 2 GB each. Writes results/verifier-3/known_shapes/<fingerprint of the verifier>.json.
"""
import argparse
import hashlib
import json
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

os.environ.setdefault("CALDERA_THREADS", "4")
HERE = Path(__file__).resolve().parents[1]
RESULTS = HERE.parents[1] if HERE.parent.name == "worktrees" else HERE/"results"
OUT = RESULTS/"verifier-3"/"known_shapes"

PULL, SHEAR = [1.0], [0.6 - 0.5j]
SMOOTH = {**{f"fillet r{r:g} {name}": ("fillet", (r,), a) for r in (2.0, 3.0, 4.5, 7.0, 12.0, 18.0) for name, a in (("pulled", PULL), ("sheared", SHEAR), ("bent", [1.0, 0.12, -0.02]))},
          **{f"neck {t:g} r{r:g} {name}": ("neck", (t, r), a) for t, r in ((2.0, 6.0), (2.0, 2.0), (3.0, 6.0), (3.0, 12.0)) for name, a in (("pulled", [1.0, 0]), ("bent", [0, 1.0]))},
          **{f"cavity r{r:g} {name}": ("cavity", (r,), far) for r in (2.0, 3.5) for name, far in (("pulled", [[0, 0, 0], [0, 0, 0], [0, 0, 1.0]]),
             ("sheared", [[1.0, 0.3, 0], [0.3, -0.7, 0.2], [0, 0.2, 0.1]]))}}
SHARP = {**{f"corner {d:g} {name}": ("corner", (d,), a) for d in (225.0, 240.0, 270.0, 300.0, 330.0, 356.0) for name, a in (("pulled", [1.0, 0]), ("sheared", [0.4, 1.0]))
            if d > 257.5 or name == "pulled"},
         **{f"slot {w:g}": ("slot", (w,), [1.0, 0]) for w in (0.2, 0.5)},
         **{f"shadow {d:g} {a:g}": ("shadow", (2.0, d, a), PULL) for d, a in ((2.0, 0.8), (2.5, 0.6), (3.0, 1.0))},
         # what the review of 27 December 2026 found: a corner far behind a hotter groove, the point of a drilled pit, tapers without a fillet
         "far 8 corners": ("shadow", (1.0, 5.3, 1.85, 0, 8), PULL), **{f"pit {d:g} with {n} facets": ("pit", (n, d, deep), None) for n, d, deep in ((6, 118.0, 2.5), (8, 118.0, 2.5), (10, 118.0, 2.5), (8, 140.0, 1.5))},
         **{f"taper {d:g}": ("corner", (d,), [1.0, 0]) for d in (200.0, 205.0, 213.0)}}


def attempt(*job):
    """An error as text: not every kind of error finds its way back out of another process."""
    try:
        return one(*job)
    except Exception as err:
        return f"{type(err).__name__}: {err}"


def one(code, name, seed, close):
    """One shape on one mesh. `close`: the limit lies 10% above the exact highest stress, otherwise far above everything."""
    sys.path[:0] = [str(code), str(HERE/"tests")]
    import numpy as np
    import known_answers as known
    from caldera.element import mises
    kind, args, load = {**SMOOTH, **SHARP}[name]
    shape, t = known.shadow(*args[:3], seed, args[4]) if len(args) == 5 else getattr(known, kind)(*args, seed=seed), time.time()
    field = (lambda X: np.tile([50.0, 50, 0, 0, 0, 0], (len(X), 1))) if kind == "pit" else shape.stress(np.array(load) if kind == "cavity" else load)
    sharp, at = kind in ("corner", "slot", "shadow", "pit"), shape.at
    exact = np.inf
    if kind in ("fillet", "neck", "shadow"):
        exact = known.highest(shape, field)
    elif kind == "cavity":
        n = np.random.default_rng(1).normal(size=(200_000, 3))
        exact = float(mises(field(args[0]*n/np.linalg.norm(n, axis=1)[:, None])).max())
    scale = 100/(exact if np.isfinite(exact) else float(mises(field(np.array([[1.0, 0, 0]])))[0]))                 # 100 MPa at the hottest smooth point, or 1 mm from the corner
    limit = (110.0 if not sharp else 5000.0) if close else 1e6
    v = known.judged(shape, {"load": lambda X: scale*field(X)}, limit=limit)
    checks = [dict(x=c.x, levels=c.levels, growing=c.growing, upper=c.upper, stiff=getattr(c, "stiff", None), why=c.why, exact=float(scale*mises(field(np.array([c.x])))[0]) if not sharp else None,
                   from_the_corner=float(np.hypot(c.x[0] - at[0], c.x[1] - at[1])) if sharp else None) for c in v.checks]
    return dict(name=name, seed=seed, close=close, sharp=sharp, exact=scale*exact if not sharp else None, peak=v.peak, bounded=bool(v.bounded), met=all(q for *_, q in v.limits), places=v.places, tets=len(shape.T),
                size=v.size, stiffness_error=v.stiffness_error, checks=checks, notes=v.notes, seconds=round(time.time() - t, 1))


def table(runs):
    """One line per shape."""
    lines, names = ["| Shape | Meshes | Wrong | Highest bound / exact stress | Bound below the exact stress | Places |", "|---|---|---|---|---|---|"], list(dict.fromkeys(r["name"] for r in runs))
    for name in names:
        mine = [r for r in runs if r["name"] == name]
        if mine[0]["sharp"]:
            wrong = f"{sum(r['bounded'] for r in mine)} called settled"
            lines.append(f"| {name} | {len(mine)} | {wrong} | no bound exists | – | {min(r['places'] for r in mine)} to {max(r['places'] for r in mine)} |")
        else:
            ratio = [r["peak"]/r["exact"] for r in mine]
            low = sum(c["exact"] > c["upper"] for r in mine for c in r["checks"] if not c["growing"])
            lines.append(f"| {name} | {len(mine)} | {sum(not r['bounded'] for r in mine)} called rising | {min(ratio):.3f} to {max(ratio):.3f} | {sum(q < 1 for q in ratio)} parts, {low} of {sum(len(r['checks']) for r in mine)} places | "
                         f"{min(r['places'] for r in mine)} to {max(r['places'] for r in mine)} |")
    smooth, sharp = [r for r in runs if not r["sharp"]], [r for r in runs if r["sharp"]]
    lines += ["", f"Smooth shapes called rising: {sum(not r['bounded'] for r in smooth)} of {len(smooth)}. Sharp corners called settled: {sum(r['bounded'] for r in sharp)} of {len(sharp)}. "
              f"Bound below the exact highest stress: {sum(r['peak'] < r['exact'] for r in smooth)} of {len(smooth)}."]
    return "\n".join(lines)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--code", type=Path, default=HERE)
    p.add_argument("--only", default="")
    p.add_argument("--seeds", type=int, nargs=2, default=(0, 6))
    p.add_argument("--close", action="store_true")
    p.add_argument("--jobs", type=int, default=4)
    p.add_argument("--name", default="")
    p.add_argument("--show", type=Path, nargs="+")
    a = p.parse_args()
    sys.stdout.reconfigure(encoding="utf-8")
    if a.show:
        for f in a.show:
            print(f"\n{f.name}\n\n" + table(json.loads(f.read_text(encoding="utf-8"))["runs"]))
        raise SystemExit
    code = a.code.resolve()
    judge = hashlib.sha256((code/"caldera"/"verify.py").read_bytes().replace(b"\r\n", b"\n")).hexdigest()[:12]
    file, runs = OUT/f"{judge}{a.name and '_' + a.name}.json", []
    OUT.mkdir(parents=True, exist_ok=True)
    with ProcessPoolExecutor(a.jobs) as pool:
        jobs = {pool.submit(attempt, code, n, s, a.close): (n, s) for s in range(*a.seeds) for n in {**SMOOTH, **SHARP} if n.startswith(a.only)}
        for j in as_completed(jobs):
            if isinstance(j.result(), str):
                print(jobs[j], j.result()[:300], flush=True)
                continue
            runs.append(j.result())
            r = runs[-1]
            order = [n for n in {**SMOOTH, **SHARP}]
            runs.sort(key=lambda r: (order.index(r["name"]), r["seed"]))
            file.write_text(json.dumps(dict(verifier=judge, code=str(code), close=a.close, runs=runs), indent=1), encoding="utf-8")
            print(f"{r['name']:22s} mesh {r['seed']:3d}: " + (f"at most {r['peak']:6.1f}" if r["bounded"] else "rises          ") + ("" if r["sharp"] else f" exact {r['exact']:.1f}") + f", {r['places']} places, {r['seconds']} s", flush=True)
    print("\n" + table(runs))
