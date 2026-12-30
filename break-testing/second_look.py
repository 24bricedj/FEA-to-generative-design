"""
Does the stress at one place settle? A closer look than the verifier takes, for places where two answers of a verifier differ.

    python break-testing/second_look.py ge_side5 diagonal -139.9 -31.8 0.6            part (final_numbers.py), load case, place in mm
    python break-testing/second_look.py ge_side5 diagonal -139.9 -31.8 0.6 --from -139.9 -35.0 3.8     the ball is centred somewhere else
    python break-testing/second_look.py ge_tilt5 "diagonal (bolts)" -65.8 -45.6 27.7 --tilt 5     the load as tilt_study.py tilted it: its worst direction, as saved there

The verifier takes the highest stress inside a ball. If the stress still climbs towards a hotter place outside, this highest value lies at the edge of
what is read, and every finer mesh has nodes closer to that edge. So the reading rises, and it looks like a stress without a bound.
Here the stress is followed at fixed points: the nodes of the whole part's mesh are in every finer mesh too. At a point where the stress is finite its
steps get smaller. Beside a sharp inside corner they do not.

It changes no verdict. It prints the evidence, and writes it to results/verifier-3/second_look.
"""
import argparse
import dataclasses
import json
import sys
import time
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree

sys.path.insert(0, str(Path(__file__).parent))
from final_numbers import JUDGE, NUMBERS, the_part                                              # noqa: E402

from caldera.verify import GAP, RADIUS, Ball, WholePart                                          # noqa: E402


class Watched(Ball):
    """A ball that remembers the stress at its nodes on every mesh, and how far the highest one lies from the edge of what is read."""

    def _read(self, stress):
        self.stresses, self.tops = getattr(self, "stresses", []), getattr(self, "tops", [])
        read = super()._read(stress)
        self.stresses.append(stress[:, 0].copy())
        X, cut = self.X[:len(stress)], np.unique(self.faces[~self.skin[self.first]])
        far = cKDTree(X[cut[cut < len(X)]]).query(self.where[0])[0] - GAP*self.part.size
        self.tops.append([dict(at=self.where[0, z].round(2).tolist(), stress=float(self.peaks[-1][0, z]), from_the_edge=float(far[z])) for z in range(len(far)) if np.isfinite(self.peaks[-1][0, z])])
        return read


def leaning(problem, name, case, tilt):
    """The problem with one load case more: the load `case` in the direction that tilt_study.py gave to the verifier."""
    saved = json.loads((NUMBERS/"tilt"/f"{name}_{tilt:g}.json").read_text(encoding="utf-8"))
    if saved["verifier"] != JUDGE:
        raise SystemExit("these directions are from another verifier")
    straight = case.removesuffix(" (bolts)")
    load, = problem.load_cases[straight]
    way = np.array(saved["scan"][straight]["direction" + case.removeprefix(straight)])
    turn = np.linalg.norm(load.force) == 0
    v = way*np.linalg.norm(load.moment if turn else load.force)
    new = dataclasses.replace(load, moment=v) if turn else dataclasses.replace(load, force=v)
    return dataclasses.replace(problem, load_cases={**problem.load_cases, case: [new]})


def look(name, case, place, centre=None, meshes=4, radius=RADIUS, near=1.6, say=print, tilt=0.0):
    problem, model, part = the_part(name, say)
    if tilt:
        problem = leaning(problem, name, case, tilt)
    alone = dataclasses.replace(problem, load_cases={case: problem.load_cases[case]}, constraints=dataclasses.replace(problem.constraints, max_compliance={}))
    whole = WholePart(alone, part.nodes, part.tets, part.regions, model.exclude)
    t, h = time.time(), whole.size
    ball = Watched(whole, np.array(centre or place, float), radius)
    points = np.where(np.linalg.norm(ball.X[:len(ball.stresses[0])] - np.array(place), axis=1) < near*h)[0]
    ok, joint = whole.zones(ball.X[points])
    points = points[ok]                                                                          # only where the verifier reads the stress too
    for _ in range(meshes - 1):
        ball.refine()
    S = np.array([s[points] for s in ball.stresses])                                                 # (meshes, points)
    hottest, d = S[-1].argmax(), np.diff(S, axis=0)
    say(f"{name}, {case!r}, {len(points)} fixed points within {near*h:.1f} mm of {place}, ball of {radius*h:.1f} mm around {centre or place}, elements of {h:.2g} to {h/2**(meshes - 1):.2g} mm, "
        f"{len(ball.T)} tets, {time.time() - t:.0f} s")
    say("  the hottest fixed point: " + " -> ".join(f"{q:.1f}" for q in S[:, hottest]) + " MPa")
    say("  largest change at any of them, per halving: " + ", ".join(f"{q:.2f}" for q in np.abs(d).max(axis=1)) + " MPa; mean change: " + ", ".join(f"{q:.2f}" for q in np.abs(d).mean(axis=1)))
    for k, zones in enumerate(ball.tops):
        say(f"  highest value on mesh {k + 1}: " + "; ".join(f"{z['stress']:.1f} MPa at {z['at']}, {z['from_the_edge']:.2f} mm from the edge of what is read" for z in zones))
    done = dict(part=name, case=case, place=list(place), centre=list(centre or place), verifier=JUDGE, tilt=tilt, h=h, radius=radius, points=ball.X[points].tolist(), stress=S.tolist(), highest=ball.tops)
    out = NUMBERS/"second_look"
    out.mkdir(parents=True, exist_ok=True)
    (out/f"{name}_{case.replace(' ', '_')}_{'_'.join(f'{q:g}' for q in place)}{'_from_' + '_'.join(f'{q:g}' for q in centre) if centre else ''}{f'_tilt{tilt:g}' if tilt else ''}_r{radius:g}_m{meshes}.json").write_text(json.dumps(done, indent=1), encoding="utf-8")
    return done


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("part")
    p.add_argument("case")
    p.add_argument("place", type=float, nargs=3)
    p.add_argument("--from", dest="centre", type=float, nargs=3)
    p.add_argument("--meshes", type=int, default=4)
    p.add_argument("--radius", type=float, default=RADIUS)
    p.add_argument("--tilt", type=float, default=0.0)
    a = p.parse_args()
    look(a.part, a.case, a.place, a.centre, a.meshes, a.radius, tilt=a.tilt)
