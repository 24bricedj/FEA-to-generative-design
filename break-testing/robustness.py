"""
What happens to a finished bracket when the loads or the walls are not quite what was planned?

    python break-testing/robustness.py ours   as_made tilt5 tilt10 load10 thin
    python break-testing/robustness.py winner as_made tilt5 tilt10 load10 thin

The verifier (caldera/verify.py) is used as it is. Nothing is designed again.

tilt5, tilt10   Every load (for torsion: the axis of the moment) is tilted by 5 or 10 degrees. It can tilt towards any side.
                The model is linear, so six unit loads on the whole part give the stress for every direction: 72 are tried, and
                the worst one for the part and the worst one near the bolts go to the verifier. Size of the load unchanged.
load10          All loads 10% larger.
thin            Every surface moves 0.05 mm into the material, so every wall loses 0.1 mm. Bolt holes and pin bore too.

walls           Our bracket held at the walls of its bolt holes only, as GE's winner is (without the flat rings around the holes).
as_made         Nothing changed: the comparison for the others.

It needs results/ge_bracket, and the winner's files from examples/ge_winner.py in results/break/winner_input. They follow GE's and
SimJEB's shapes and are not in the repository.
"""
import dataclasses
import json
import sys
import time

import numpy as np
import psutil

from folders import CODE, JUDGE, NUMBERS, RESULTS, ROOT, ours

sys.path.insert(0, str(ROOT))
from caldera import store                                                                       # noqa: E402
from caldera.element import signed_volumes                                                      # noqa: E402
from caldera.geometry import load_geometry                                                      # noqa: E402
from caldera.loads import triangle_areas, triangle_normals                                   # noqa: E402
from caldera.mesh import boundary_faces                                                         # noqa: E402
from caldera.model import build_model                                                           # noqa: E402
from caldera.part import adopt, even_and_fill, read_stl                                                   # noqa: E402
from caldera.problem import Load, load_problem                                                  # noqa: E402
from caldera.regions import Region                                                          # noqa: E402
from caldera.verify import WholePart, mises, quadratic_corner_stress, verify                         # noqa: E402

OUT, NEW = RESULTS/"break", NUMBERS/"break"                 # OUT: GE's winner, and what the first verifier found. NEW: what this one finds
WINNER_SIZE = 1.7        # mm. The final numbers used 1.15, which takes 15 GB of memory, too much next to other programs. So compare with `as_made`


def the_part(name):
    """Problem, model, finished part, as they were judged for the final numbers."""
    if name == "ours":
        problem = load_problem(ROOT/"examples"/"ge_bracket.yaml")
        model = build_model(problem, load_geometry(problem.geometry, problem.regions))
        file = RESULTS/"ge_bracket"/"work"/"result1.npz"
        with np.load(file) as f:
            key = str(f["key"])
        return problem, model, store.load(file, key)[1]
    problem = load_problem(OUT/"winner_input"/"winner.yaml")
    problem.settings.part_mesh_size = WINNER_SIZE
    model = build_model(problem, load_geometry(problem.geometry, problem.regions))
    file = OUT/f"winner_part_{WINNER_SIZE}.npz"
    saved = store.load(file, "winner")
    if saved is None:
        X, F = read_stl(OUT/"winner_input"/"winner.stl")
        X, F, *_ = even_and_fill(X, F, np.ones(len(F), np.int64), WINNER_SIZE)       # smooth, as for the final numbers: facets fake a rising stress
        saved = (adopt(model, X, F),)
        store.save(file, "winner", saved)
    return problem, model, saved[0]


def with_loads(problem, cases):
    """The same problem under other loads. cases: name -> (region, force, moment). A limit on the stiffness goes when its load case goes."""
    spread, c = next(iter(problem.load_cases.values()))[0].spread, problem.constraints
    return dataclasses.replace(problem, load_cases={n: [Load(r, np.asarray(f, float), np.asarray(m, float), 0.0, spread)] for n, (r, f, m) in cases.items()},
                               constraints=dataclasses.replace(c, max_compliance={n: v for n, v in c.max_compliance.items() if n in cases}))


def tilted(v, degrees, azimuth):
    """The vector v tilted by `degrees`, towards the side `azimuth` (radians) around it."""
    size = np.linalg.norm(v)
    a = v/size
    e = np.eye(3)[np.argmin(np.abs(a))]
    e1 = np.cross(a, e)/np.linalg.norm(np.cross(a, e))
    side = np.cos(azimuth)*e1 + np.sin(azimuth)*np.cross(a, e1)
    t = np.radians(degrees)
    return size*(np.cos(t)*a + np.sin(t)*side)


class Units:
    """Stress of the whole part under unit loads. Every other load is a sum of them."""

    def __init__(self, problem, model, part):
        region = next(iter(problem.load_cases.values()))[0].region
        size = 40000.0                                                   # N and N mm: only for healthy numbers
        cases = {f"f{k}": (region, size*np.eye(3)[k], np.zeros(3)) for k in range(3)}
        cases |= {f"m{k}": (region, np.zeros(3), 10*size*np.eye(3)[k]) for k in range(3)}
        w = WholePart(with_loads(problem, cases), part.nodes, part.tets, part.regions, model.exclude)
        from caldera.element import add_midpoints
        T2, n, m = add_midpoints(w.X, w.T)[1], len(w.X), problem.material
        around = np.bincount(w.T.ravel(), np.repeat(w.V, 4), n)
        self.S = np.zeros((6, n, 6))                                     # nodal averages of the stress tensor
        for c in range(6):
            s = quadratic_corner_stress(w.X, w.T, T2, w.U2.reshape(-1, 6)[:, c], m.E, m.nu)
            for k in range(6):
                self.S[c, :, k] = np.bincount(w.T.ravel(), (w.V[:, None]*s[..., k]).ravel(), n)/np.maximum(around, 1e-30)
        self.scale = np.r_[[size]*3, [10*size]*3]
        self.ok, self.joint = w.zones(w.X)

    def peaks(self, force, moment):
        """Highest stress in the part, and near the bolts."""
        s = mises(np.einsum("c,cnk->nk", np.r_[force, moment]/self.scale, self.S))
        return s[self.ok & (self.joint < 0)].max(), s[self.ok & (self.joint >= 0)].max()


def tilted_cases(problem, units, degrees, scan):
    """For every load case the worst direction of the tilt, and the worst one for the bolts if that is another one."""
    cases, limit, near = {}, problem.constraints.max_stress, problem.stress.joints[0].max_stress
    for name, (load,) in problem.load_cases.items():
        turn = np.linalg.norm(load.force) == 0
        v = load.moment if turn else load.force
        both = lambda u: (np.zeros(3), u) if turn else (u, np.zeros(3))
        base = units.peaks(*both(v))
        ways = [tilted(v, degrees, 2*np.pi*k/72) for k in range(72)]
        p = np.array([units.peaks(*both(u)) for u in ways])
        scan[name] = dict(straight=base, worst=p.max(axis=0).tolist(), best=p.min(axis=0).tolist())
        chosen = list(dict.fromkeys([int(p[:, 0].argmax()), int(p[:, 1].argmax())]))
        if len(chosen) == 2 and p[chosen[0], 1] > 0.99*p[chosen[1], 1]:           # nearly the same: one direction covers both
            chosen = chosen[:1]
        for k, which in zip(chosen, ("", " (bolts)")):
            cases[name + which] = (load.region, *both(ways[k]))
            scan[name]["direction" + which] = (ways[k]/np.linalg.norm(v)).round(4).tolist()
    return cases


def thinner(part, by):
    """The nodes of the part after every surface has moved `by` mm into the material."""
    X, F = part.nodes.copy(), boundary_faces(part.tets)[0]
    n = np.cross(X[F[:, 1]] - X[F[:, 0]], X[F[:, 2]] - X[F[:, 0]])
    area = np.linalg.norm(n, axis=1)
    n /= area[:, None]
    out = np.sign(np.einsum("ij,ij->", X[F].mean(axis=1), n*area[:, None]))      # divergence theorem: +1 if the normals point out
    # each node goes where all its triangles have moved by the same distance: least squares, so edges keep their shape
    A, b = np.zeros((len(X), 3, 3)), np.zeros((len(X), 3))
    for k in range(3):
        np.add.at(A, F[:, k], area[:, None, None]*n[:, :, None]*n[:, None, :])
        np.add.at(b, F[:, k], -out*by*area[:, None]*n)
    skin = np.unique(F)
    A = A[skin]/np.trace(A[skin], axis1=1, axis2=2)[:, None, None]
    b = b[skin]/np.bincount(F.ravel(), np.repeat(area, 3), len(X))[skin, None]
    move = np.linalg.solve(A + 1e-3*np.eye(3), b[..., None])[..., 0]                                # the small term stops spikes where triangles almost agree
    size = np.linalg.norm(move, axis=1)
    move *= np.minimum(1, 2*by/np.maximum(size, 1e-12))[:, None]
    before, share = signed_volumes(X, part.tets), np.ones(len(X))
    full = np.zeros_like(X)
    full[skin] = move
    while True:                                                                  # a flat element may not turn inside out
        new = X + share[:, None]*full
        bad = signed_volumes(new, part.tets) < 0.1*before
        if not bad.any():
            break
        share[part.tets[bad]] *= 0.5
    moved = -out*np.einsum("ij,ij->i", (new - X)[F].mean(axis=1), n)
    volume = lambda P: np.abs(signed_volumes(P, part.tets)).sum()
    note = dict(volume_before=volume(X), volume_after=volume(new), area=0.5*area.sum(), nodes_held_back=int((share < 1).sum()),
                moved_mean=float(np.average(moved, weights=area)), moved_5_95=np.percentile(moved, [5, 95]).tolist())
    return new, note


def walls_only(part):
    """The bolts hold only the walls of their holes, as on GE's winner. GE's design space marks the flat rings around the holes as well."""
    r = part.regions["bolts"]
    n, a = triangle_normals(part.nodes, r.faces), triangle_areas(part.nodes, r.faces)
    wall = np.abs(n[:, 2]) < 0.5
    held = Region(r.name, r.faces[wall], np.unique(r.faces[wall]), None if r.patch is None else np.asarray(r.patch)[wall] if np.ndim(r.patch) and len(r.patch) == len(wall) else r.patch)
    return part.regions | {"bolts": held}, dict(area_all=float(a.sum()), area_walls=float(a[wall].sum()))


def results(v):
    """Per load case and zone: the highest bound among places that settle, and what still rises."""
    rows = {}
    for c in v.checks:
        r = rows.setdefault(c.case, {}).setdefault(c.zone or "part", dict(at_most=0.0, computed=0.0, rising=[], limit=c.limit))
        if c.growing:
            r["rising"].append(dict(x=np.round(c.x, 1).tolist(), levels=np.round(c.levels, 1).tolist()))
        elif c.upper > r["at_most"]:
            r.update(at_most=c.upper, computed=c.levels[-1], x=np.round(c.x, 1).tolist(), meshes=len(c.levels))
    return rows


def main(name, scenarios):
    NEW.mkdir(parents=True, exist_ok=True)
    print(f"{psutil.virtual_memory().available/2**30:.1f} GB free", flush=True)
    problem, model, part = the_part(name)
    print(f"{name}: {len(part.tets)} tets, {part.mass:.1f} g", flush=True)
    units = None
    for scenario in scenarios:
        file = NEW/f"{name}_{scenario}.json"
        if file.exists() and ours(json.loads(file.read_text(encoding="utf-8"))):
            continue                                                     # done before an interruption
        t, nodes, regions, info, scan = time.time(), part.nodes, part.regions, {}, {}
        loads = {n: (l.region, l.force, l.moment) for n, (l,) in problem.load_cases.items()}
        if scenario.startswith("tilt"):
            units = units or Units(problem, model, part)
            loads = tilted_cases(problem, units, float(scenario[4:]), scan)
            print(json.dumps(scan), flush=True)
        elif scenario.startswith("load"):
            loads = {n: (r, f*(1 + float(scenario[4:])/100), m*(1 + float(scenario[4:])/100)) for n, (r, f, m) in loads.items()}
        elif scenario == "thin":
            nodes, info = thinner(part, 0.05)
            print(json.dumps(info), flush=True)
        elif scenario == "walls":
            regions, info = walls_only(part)
            print(json.dumps(info), flush=True)
        elif scenario != "as_made":
            raise SystemExit(f"unknown scenario {scenario}")
        v = verify(with_loads(problem, loads), nodes, part.tets, regions, model.exclude, log=lambda s: None)
        rows = results(v)
        done = dict(part=name, verifier=JUDGE, code=CODE, scenario=scenario, loads={n: dict(force=np.round(f, 1).tolist(), moment=np.round(m, 1).tolist()) for n, (r, f, m) in loads.items()},
                    scan=scan, thinning=info, cases=rows, limits=v.limits, bounded=v.bounded, compliance=v.compliance, places=v.places, needed=v.needed,
                    stiffness_error=v.stiffness_error, notes=v.notes, seconds=time.time() - t)
        file.write_text(json.dumps(done, indent=1), encoding="utf-8")
        print(f"{name} {scenario}: " + "; ".join(f"{n} {a:.4g} of {b:.4g} {'ok' if k else 'MISSED'}" for n, a, b, k in v.limits)
              + f"; {v.places} places, bounded {v.bounded}, {time.time() - t:.0f} s", flush=True)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2:])
