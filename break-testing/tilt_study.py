"""
How far may the loads of the GE bracket tilt before a part misses a stress limit? Asked of every bracket of this project.

    python break-testing/tilt_study.py ge_bracket 0 5 10            verify at these angles
    python break-testing/tilt_study.py ge_side5 0 5 10 allowed      and then search for the largest angle that passes

The names are those of final_numbers.py. The brackets that end in _walls are held at the walls of the bolt holes only. So are both new ones.

A load can tilt towards any side (for torsion: the axis of the moment). The model is linear, so six unit loads on the whole part give
the stress for every direction: 72 are tried, and for every load the worst one for the part and the worst one near the bolts go to the
frozen verifier. The size of the load stays the same. So "passes at 4 degrees" means: whichever way they tilt.

allowed: a scan over all angles says where a limit is reached, corrected by what the verifier found at the angles so far. That angle, rounded
down to 0.1 degrees, is verified. This is repeated until an angle passes and one at most 0.3 degrees above it does not.

Only the two stress limits count here. The limits on the stiffness belong to the four loads as they were planned.
It needs the results of the runs, which follow GE's and SimJEB's shapes and are not in the repository. Its own go to results/tilt.
"""
import dataclasses
import json
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT), str(Path(__file__).parent)]
from final_numbers import JUDGE, RESULTS, the_part                                              # noqa: E402
from robustness import Units, results, tilted, tilted_cases, with_loads                         # noqa: E402

from caldera.element import mises                                                               # noqa: E402
from caldera.verify import verify                                                               # noqa: E402

OUT = RESULTS/"tilt"
PLANNED = "vertical", "horizontal", "diagonal", "torsion"                    # GE's four. The new problems have more load cases


class Study:
    def __init__(self, name):
        self.name, (problem, self.model, self.part) = name, the_part(name)
        self.problem = dataclasses.replace(problem, load_cases={n: problem.load_cases[n] for n in PLANNED})
        self.limits = np.array([self.problem.constraints.max_stress, self.problem.stress.joints[0].max_stress])
        self._units = self._scan = None

    @property
    def units(self):
        self._units = self._units or Units(self.problem, self.model, self.part)
        return self._units

    def verified(self, angle):
        """What the verifier says when every load may tilt by this many degrees towards any side."""
        file = OUT/f"{self.name}_{angle:g}.json"
        if file.exists():
            old = json.loads(file.read_text(encoding="utf-8"))
            if old["verifier"] == JUDGE and abs(old["mass"] - self.part.mass) < 1e-6*self.part.mass:
                return old
        t, scan = time.time(), {}
        problem = with_loads(self.problem, tilted_cases(self.problem, self.units, angle, scan)) if angle else self.problem
        lines = []
        v = verify(problem, self.part.nodes, self.part.tets, self.part.regions, self.model.exclude, log=lambda s: lines.append(str(s)))
        stress = [(n, a, b, bool(k)) for n, a, b, k in v.limits if n.startswith("max_stress")]
        done = dict(part=self.name, mass=self.part.mass, angle=angle, verifier=JUDGE, passes=all(k for *_, k in stress), stress=stress, rising=v.rising, cases=results(v), scan=scan,
                    compliance=v.compliance, limits=v.limits, places=v.places, needed=v.needed, notes=v.notes, log=lines, seconds=time.time() - t)
        OUT.mkdir(parents=True, exist_ok=True)
        file.write_text(json.dumps(done, indent=1, default=float), encoding="utf-8")
        print(f"{self.name} at {angle:g} degrees: " + "; ".join(f"{n} {a:.4g} of {b:.4g} {'ok' if k else 'MISSED'}" for n, a, b, k in stress)
              + (f"; rising: {v.rising}" if v.rising else "") + f"; {v.places} places, {done['seconds']:.0f} s", flush=True)
        return done

    def scan(self, angles, ways=72):
        """Highest stress on the whole part, in the part and near the bolts, over all loads and directions: (angles, 2)."""
        u = self.units
        load = [(load.force, load.moment) for (load,) in self.problem.load_cases.values()]
        turn = [np.linalg.norm(f) == 0 for f, _ in load]

        def mixes(angle, n):
            vectors = [[tilted(m if t else f, angle, 2*np.pi*k/n) for k in range(n)] for (f, m), t in zip(load, turn)]
            return np.array([np.r_[np.zeros(3), v] if t else np.r_[v, np.zeros(3)] for vs, t in zip(vectors, turn) for v in vs])/u.scale

        zones = [np.where(u.ok & (u.joint < 0))[0], np.where(u.ok & (u.joint >= 0))[0]]
        out = np.zeros((len(angles), 2))
        for z, nodes in enumerate(zones):
            hot = set()                                                        # only nodes that are hot at one of a few angles are looked at closely
            for a in (0.0, 0.5*max(angles), max(angles)):
                for mix in mixes(a, 8):
                    s = mises(np.einsum("c,cnk->nk", mix, u.S[:, nodes]))
                    hot |= set(nodes[np.argsort(-s)[:800]].tolist())
            S = u.S[:, sorted(hot)]
            for i, a in enumerate(angles):
                out[i, z] = max(mises(np.einsum("ac,cnk->ank", part, S)).max() for part in np.array_split(mixes(a, ways), 8))
        return out

    def known(self):
        """What this verifier has found so far: angle -> result."""
        found = {}
        for file in OUT.glob(f"{self.name}_*.json"):
            old = json.loads(file.read_text(encoding="utf-8"))
            if (old.get("part"), old.get("verifier")) == (self.name, JUDGE) and "angle" in old and abs(old["mass"] - self.part.mass) < 1e-6*self.part.mass:
                found[old["angle"]] = old
        return dict(sorted(found.items()))

    def allowed(self, most=15.0, close=0.3):
        """(the largest angle that was verified to pass, the smallest that was verified not to). (None, 0): it misses a limit without any tilt."""
        angles = np.arange(0, most + 0.05, 0.1).round(1)
        self.verified(0.0)
        while True:
            known = self.known()
            bad = min([a for a, d in known.items() if not d["passes"]], default=np.inf)
            if bad == 0:
                return None, 0.0
            good = max(a for a, d in known.items() if d["passes"] and a < bad)
            if bad - good <= close + 1e-9 or good >= most:
                return good, bad
            if self._scan is None:
                self._scan = self.scan(angles)
            at, share = list(known), []
            for z, limit in enumerate(self.limits):                            # the scan, corrected so that it agrees with the verifier at every known angle
                found = [next((v for n, v, *_ in d["stress"] if ("near" in n) == bool(z)), 0.0) for d in known.values()]
                share.append(self._scan[:, z]*np.interp(angles, at, found/np.interp(at, angles, self._scan[:, z]))/limit)
            fits = np.max(share, axis=0) <= 1
            reach = angles[fits.argmin() - 1] if not fits.all() else most
            new = reach if good < reach < bad else good + close if reach <= good else max(bad - close, 0.5*(good + bad))
            self.verified(float(np.round(min(new, most), 1)))


def main(name, what):
    study = Study(name)
    for w in what:
        if w == "allowed":
            good, bad = study.allowed()
            text = "misses a limit without any tilt" if good is None else f"passes at {good:g} degrees, not at {bad:g}"
            print(f"{name}: {text}", flush=True)
            (OUT/f"allowed_{name}.json").write_text(json.dumps(dict(part=name, mass=study.part.mass, verifier=JUDGE, passes=good, fails=bad), indent=1), encoding="utf-8")
        else:
            study.verified(float(w))


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2:])
