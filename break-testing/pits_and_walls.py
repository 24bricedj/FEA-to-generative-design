"""
Flat pits, and walls about one element thick, on the surface of a finished part. In both the third verifier can call a sharp corner settled (flaw 16 in VERIFIER_FLAWS.md).

    python break-testing/pits_and_walls.py              ge_tilt5 and the designed piston: every such place, the stress there, and how far that is below the limit
    python break-testing/pits_and_walls.py --control    does the search find what it looks for? Shapes with a known answer, and artificial pits in the two parts

Geometry only: nothing is solved. The stress is what the stored check of the part has read there. Writes results/pits_and_walls/<part>.json.
"""
import json
import sys
from pathlib import Path

sys.dont_write_bytecode = True
ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT), str(ROOT/"tests"), str(Path(__file__).parent)]
import numpy as np                                                                              # noqa: E402
from folders import RESULTS                                                                     # noqa: E402
from scipy.sparse import coo_matrix, identity                                                   # noqa: E402
from scipy.spatial import cKDTree                                                               # noqa: E402

from caldera.curved import triangle_normals, twins                                              # noqa: E402
from caldera.mesh import boundary_faces                                                         # noqa: E402
from caldera.part import straight_through                                                       # noqa: E402
from caldera.verify import FOLD, POINT, SHALLOW, SHARP, sharp, turns                            # noqa: E402

CONE = 5.0              # degrees: how steeply the surface has to rise from a point to be listed, on the average of all sides. The verifier marks a point from 18 on, on its flattest side
THIN = 1.5              # a wall is "about one element thick" if it is thinner than so many edges of the triangles on it, or if a mesh edge leads straight from one side to the other
PARTS = {               # name: the stored check, the stored round with the surfaces, the problem file (GE's design space is only in the main folder)
    "ge_tilt5": ("verifier-3/final/ge_tilt5", "ge_bracket_tilt5/work/result1.npz", RESULTS.parent/"examples"/"ge_bracket_tilt5.yaml"),
    "piston": ("piston", "piston/work/result2.npz", RESULTS/"worktrees"/"piston-1"/"examples"/"piston_pressure.yaml")}


def normals_at(X, F):
    """The outward direction at every node, as the verifier takes it: the mean of the normals of its triangles."""
    n = np.zeros((len(X), 3))
    np.add.at(n, F.ravel(), np.repeat(triangle_normals(X, F), 3, axis=0))
    return n/np.maximum(np.linalg.norm(n, axis=1, keepdims=True), 1e-300)


def points(X, F):
    """How much of a point every node of a surface is: (rise, cone), both in degrees.

    rise: how steeply the surface goes up from the node along the flattest of its edges. That is what the verifier looks at.
    cone: how much of its hollow is a point and not a round one, on the average of all sides. At the distance r from the bottom of a round hollow the surface stands at sin(angle) = r/2R:
          nothing at the bottom itself, and more with the distance. On the flank of a cone the angle is the same everywhere. So over three rings of nodes around each one

              sin(angle) = sin(cone) (1, cos 2x, sin 2x) + a tilt of the normal (cos x, sin x) + r (curvature: 1, cos 2x, sin 2x)        x: the direction

          is fitted by least squares, and what is left at r = 0 is the cone. Only for nodes that rise by at least 2 degrees on all sides, else 0. Nodes whose surface looks more than 60 degrees another
          way belong to another face, behind an outside edge, and do not count."""
    n = triangle_normals(X, F)
    rise, up, cone = turns(X, F, n)[1], normals_at(X, F), np.zeros(len(X))
    E = np.vstack([F[:, [0, 1]], F[:, [1, 2]], F[:, [2, 0]]])
    A = coo_matrix((np.ones(2*len(E)), (np.r_[E[:, 0], E[:, 1]], np.r_[E[:, 1], E[:, 0]])), (len(X), len(X))).tocsr() + identity(len(X), format="csr")
    low = np.where(rise > 2)[0]
    around = (A[low] @ A @ A).tocsr()
    for k, v in enumerate(low):
        near = around.indices[around.indptr[k]:around.indptr[k + 1]]
        near = near[(near != v) & (up[near] @ up[v] > 0.5)]
        d = X[near] - X[v]
        r, z = np.linalg.norm(d, axis=1), up[v]
        if len(near) < 12:
            cone[v] = np.degrees(np.arcsin(np.clip((d @ z/r).mean(), -1, 1))) if len(near) else rise[v]
            continue
        e = np.cross(z, np.eye(3)[np.abs(z).argmin()])
        e /= np.linalg.norm(e)
        x, one = np.arctan2(d @ np.cross(z, e), d @ e), np.ones(len(r))
        M = np.stack([one, np.cos(2*x), np.sin(2*x), np.cos(x), np.sin(x), r, r*np.cos(2*x), r*np.sin(2*x)], axis=1)
        cone[v] = np.degrees(np.arcsin(np.clip(np.linalg.lstsq(M, d @ z/r, rcond=None)[0][0], -1, 1)))
    return np.where(rise > -90, rise, 0), cone


def pits(X, F, size):
    """The flat pits: nodes from which the surface goes up like a cone by at least CONE degrees, and that the verifier does not mark as sharp. [(node, rise, cone)]"""
    rise, cone = points(X, F)
    at, _ = sharp(X, F)
    seen = cKDTree(at).query(X, distance_upper_bound=FOLD*size)[0] < np.inf if len(at) else np.zeros(len(X), bool)
    return [(int(v), float(rise[v]), float(cone[v])) for v in np.where((cone >= CONE) & ~seen)[0]], rise, cone, seen


def walls(X, T, F):
    """Where the part is one element thick: the mesh edges that lead through the material from one side straight to the other, (k, 2) nodes. The two sides look opposite ways, within 45 degrees,
    and the edge stands within 60 degrees of upright on both. And how thick the part is behind every triangle, in mm, and in mesh edges of the surface there; inf where no far side looks the other way."""
    E = np.unique(np.sort(np.vstack([T[:, [i, j]] for i in range(4) for j in range(i + 1, 4)]), axis=1), axis=0)
    skin = np.unique(np.sort(np.vstack([F[:, [0, 1]], F[:, [1, 2]], F[:, [2, 0]]]), axis=1), axis=0)
    on, m, code = np.zeros(len(X), bool), normals_at(X, F), lambda q: q[:, 0]*len(X) + q[:, 1]
    on[F.ravel()] = True
    inner = E[on[E].all(axis=1)]
    inner = inner[~np.isin(code(inner), code(skin))]
    u, a, b = X[inner[:, 1]] - X[inner[:, 0]], m[inner[:, 0]], m[inner[:, 1]]
    u /= np.linalg.norm(u, axis=1, keepdims=True)
    dot = lambda p, q: np.einsum("ij,ij->i", p, q)
    through = inner[(dot(u, a) < -0.5) & (dot(u, b) > 0.5) & (dot(a, b) < -np.cos(np.radians(45)))]
    way, n, c = straight_through(X, F), triangle_normals(X, F), X[F].mean(axis=1)
    hit = cKDTree(c).query(c - np.where(np.isfinite(way), way, 0)[:, None]*n)[1]
    way = np.where(np.isfinite(way) & (dot(n, n[hit]) < -np.cos(np.radians(45))), way, np.inf)
    long = np.linalg.norm(X[F] - X[F[:, [1, 2, 0]]], axis=2).mean(axis=1)
    return through, way, way/long


def folds(X, F):
    """The middle of every edge of the surface that folds inward, and by how many degrees."""
    n, twin = triangle_normals(X, F), twins(F)
    h = np.where(twin > np.arange(len(twin)))[0]
    f, g, a, b = h//3, twin[h]//3, F.ravel()[h], F[:, [1, 2, 0]].ravel()[h]
    angle = np.degrees(np.arccos(np.clip(np.einsum("ij,ij->i", n[f], n[g]), -1, 1)))
    inward = np.einsum("ij,ij->i", n[f], X[F[g]].mean(axis=1) - X[a]) > 0
    return 0.5*(X[a] + X[b])[inward], angle[inward]


def lonely(X, F):
    """Single inside folds of 15 to 35 degrees between flat triangles: (middle, degrees). The verifier drops them because no other fold goes on from there. On a sheet of one element a
    whole sharp corner is only one such edge."""
    n, twin = triangle_normals(X, F), twins(F)
    turn, _ = turns(X, F, n)
    h = np.where(twin > np.arange(len(twin)))[0]
    f, g, far = h//3, twin[h]//3, F[:, [2, 0, 1]].ravel()
    a, b = F.ravel()[h], F[:, [1, 2, 0]].ravel()[h]
    angle = np.degrees(np.arccos(np.clip(np.einsum("ij,ij->i", n[f], n[g]), -1, 1)))
    inward = np.einsum("ij,ij->i", n[f], X[F[g]].mean(axis=1) - X[a]) > 0
    fold = inward & ((angle > SHARP) | (angle > SHALLOW) & (4*np.maximum(turn[far[h]], turn[far[twin[h]]]) < angle))
    meet = np.bincount(np.r_[a[fold], b[fold]], minlength=len(X))
    alone = fold & (angle <= SHARP) & (meet[a] < 2) & (meet[b] < 2)
    return 0.5*(X[a[alone]] + X[b[alone]]), angle[alone]


def groups(P, distance):
    """Neighbours belong to one place: the index of the first point of its group for every point, which come in the order of their importance."""
    of = np.full(len(P), -1)
    for i in range(len(P)):
        if of[i] < 0:
            of[(of < 0) & (np.linalg.norm(P - P[i], axis=1) < distance)] = i
    return of


# ------------------------------------------------------------------------------------ the two parts
def load(name):
    """The mesh that was checked, its elements, and at every node the highest stress of all load cases (nan where none is read) and its limit. And the checks and the thinnest wall of the report."""
    import pyvista as pv

    from caldera import store
    from caldera.model import may_read, near
    from caldera.problem import load_problem
    folder, work, source = PARTS[name]
    m, file = pv.read(RESULTS/folder/"part.vtu"), RESULTS/work
    X, T = np.asarray(m.points, float), m.cells_dict[10].astype(np.int64)
    with np.load(file) as f:
        key = str(f["key"])
    part, checked = store.load(file, key)[1:3]
    assert len(part.nodes) == len(X) and np.abs(part.nodes - X).max() < 1e-4, "the stored round is another part"
    problem = load_problem(source)
    limit = np.full(len(X), float(problem.constraints.max_stress))
    for joint in problem.stress.joints:
        limit[near(part.regions[joint.region], X, joint.within)] = joint.max_stress
    read = may_read(problem, part.regions, X, problem.stress.exclude, checked.size)
    stress = np.max([np.asarray(m.point_data[k]) for k in m.point_data if k.startswith("stress")], axis=0)              # the limits are the same in every load case
    report = json.loads((RESULTS/folder/"summary.json").read_text(encoding="utf-8"))
    return X, T, boundary_faces(T)[0], checked.size, np.where(read, stress, np.nan), limit, report["peak_stress"]["checks"], report["part"]["thinnest_wall"]


def there(x, X, stress, limit, checks, size):
    """What is known about the stress at a place: the highest reading within one element, its limit, and the bound of the verifier if it has looked within three."""
    near = np.where(np.linalg.norm(X - x, axis=1) < size)[0]
    near = near if len(near) else np.array([np.linalg.norm(X - x, axis=1).argmin()])
    if not np.isfinite(stress[near]).any():
        return dict(stress=None, limit=float(limit[near].min()), below=None, bound=None)
    top = near[np.nanargmax(stress[near]/limit[near])]
    bound = max([c["upper"] for c in checks if np.linalg.norm(np.subtract(c["x"], x)) < 3*size], default=None)
    return dict(stress=float(stress[top]), limit=float(limit[top]), below=float(1 - stress[top]/limit[top]), bound=bound)


def look(name):
    X, T, F, size, stress, limit, checks, thinnest = load(name)
    found, rise, cone, seen = pits(X, F, size)
    through, way, thick = walls(X, T, F)
    skin, (middle, bend) = np.unique(F), folds(X, F)
    fold_at = cKDTree(middle)
    out = dict(part=name, triangles=len(F), size=size, hollow=dict(nodes=int((rise[skin] > 2).sum()), of=len(skin), steepest=float(rise[skin].max()), marked=int((seen & (rise > POINT)).sum())), pits=[], walls=[], folds=[])

    def what(x):
        near = fold_at.query_ball_point(x, 1.5*size)
        return dict(x=np.round(x, 1).tolist(), fold=float(bend[near].max()) if near else 0.0, **there(x, X, stress, limit, checks, size))

    P = sorted(found, key=lambda q: -q[2])
    at = X[[v for v, *_ in P]].reshape(-1, 3)
    of = groups(at, 3*size)
    out["pits"] = [dict(nodes=int((of == i).sum()), rise=max(P[j][1] for j in np.where(of == i)[0]), cone=P[i][2], **what(at[i])) for i in np.unique(of)]
    c = X[F].mean(axis=1)
    tree, thin = cKDTree(c), np.where(thick < THIN)[0]
    thin = thin[np.argsort(thick[thin])]
    mid = np.vstack([c[thin] - 0.5*way[thin, None]*triangle_normals(X, F)[thin], X[through].mean(axis=1).reshape(-1, 3)])              # the middle of the wall
    of = groups(mid, 4*size)
    for i in np.unique(of):
        j = np.unique(np.concatenate([tree.query_ball_point(x, size) for x in mid[of == i]]).astype(int))
        around = [what(x) for x in c[thin][of[:len(thin)] == i]] or [what(x) for x in mid[of == i]]
        hot = max(around, key=lambda w: (w["stress"] or 0)/w["limit"])                                                                  # the hottest spot on it speaks for the place
        out["walls"].append(dict(mm=float(way[j].min(initial=np.inf)), surface_edges=float(thick[j].min(initial=np.inf)), area=float(0.5*np.linalg.norm(np.cross(
            X[F[thin][of[:len(thin)] == i][:, 1]] - X[F[thin][of[:len(thin)] == i][:, 0]], X[F[thin][of[:len(thin)] == i][:, 2]] - X[F[thin][of[:len(thin)] == i][:, 0]]), axis=1).sum()),
            straight=int((of[len(thin):] == i).sum())) | hot | dict(fold=max(w["fold"] for w in around)))
    middle, angle = lonely(X, F)
    for x, a in sorted(zip(middle, angle), key=lambda q: -q[1]):
        near = tree.query_ball_point(x, size) or [tree.query(x)[1]]
        out["folds"].append(dict(degrees=float(a), mm=float(way[near].min()), at_a_thin_wall=bool(len(mid) and np.linalg.norm(mid - x, axis=1).min() < 3*size), **what(x)))
    k = np.where(np.isfinite(way))[0]
    out["thinnest"] = dict(mm=thinnest, surface_edges=float(thick[k].min()), there=c[k][thick[k].argmin()].round(1).tolist())
    for kind in ("pits", "walls", "folds"):
        out[kind].sort(key=lambda q: -(q["stress"] or 0)/q["limit"])

    row = lambda q: (f"{q['stress']:.0f} of {q['limit']:.0f} | {100*q['below']:.0f}% | " if q["stress"] is not None else f"not read, next to a support or load ({q['limit']:.0f}) | – | ") + (f"{q['bound']:.0f}" if q["bound"] else "–")
    print(f"\n## {name}: {len(F)} triangles, elements of {size:.2f} mm\n\n{out['hollow']['nodes']} of {len(skin)} nodes lie in a hollow (up by more than 2 degrees on all sides). The steepest rises by {rise[skin].max():.1f} degrees on "
          f"its flattest side. The verifier marks from {POINT:g} on: {out['hollow']['marked']}.\n\nFlat pits (a cone of {CONE:g} degrees or more): {len(out['pits'])} places")
    if out["pits"]:
        print("\n| Place (mm) | Cone | Flattest side | Sharpest inside fold there | Stress there (MPa) | Below the limit | The verifier's bound there |\n|---|---|---|---|---|---|---|")
    for q in out["pits"]:
        print(f"| {tuple(q['x'])} | {q['cone']:.1f}° | {q['rise']:.1f}° | {q['fold']:.0f}° | {row(q)} |")
    print(f"\nWalls about one element thick (thinner than {THIN:g} of their own triangle edges): {len(out['walls'])} places, {len(through)} mesh edges lead straight from one side to the other. The thinnest is {out['thinnest']['surface_edges']:.2f} edges, at {out['thinnest']['there']}. (Thinnest wall in the report of the part: {thinnest:.2f} mm)")
    if out["walls"]:
        print("\n| Place (mm) | Thickness | in triangle edges | Area like that | Sharpest inside fold there | Stress there (MPa) | Below the limit | The verifier's bound there |\n|---|---|---|---|---|---|---|---|")
    for q in out["walls"]:
        print(f"| {tuple(q['x'])} | {q['mm']:.2f} mm | {q['surface_edges']:.2f} | {q['area']:.0f} mm² | {q['fold']:.0f}° | {row(q)} |")
    print(f"\nSingle inside folds of {SHALLOW:g} to {SHARP:g} degrees, which the verifier drops because they do not go on: {len(out['folds'])}, at such a wall: {sum(q['at_a_thin_wall'] for q in out['folds'])}")
    if out["folds"]:
        print("\n| Place (mm) | Folds by | Thickness | At such a wall | Stress there (MPa) | Below the limit | The verifier's bound there |\n|---|---|---|---|---|---|---|")
    for q in out["folds"]:
        print(f"| {tuple(q['x'])} | {q['degrees']:.1f}° | {q['mm']:.1f} mm | {'**yes**' if q['at_a_thin_wall'] else 'no'} | {row(q)} |")
    (RESULTS/"pits_and_walls").mkdir(exist_ok=True)
    (RESULTS/"pits_and_walls"/f"{name}.json").write_text(json.dumps(out, indent=1), encoding="utf-8")
    return out


# --------------------------------------------------------------------------- does it find what it looks for?
def plant(X, F, degrees, wide, spacing, seed=0):
    """Artificial flat pits in a surface: cones that go in by `degrees`, `wide` mesh edges from the middle to the rim, at random nodes that are `spacing` mesh edges apart. (new X, the nodes in the middle)"""
    skin, up = np.unique(F), normals_at(X, F)
    E = np.vstack([F[:, [0, 1]], F[:, [1, 2]], F[:, [2, 0]]])
    long = np.linalg.norm(X[E[:, 0]] - X[E[:, 1]], axis=1)
    edge = np.bincount(E.ravel(), np.repeat(long, 2), len(X))/np.maximum(np.bincount(E.ravel(), minlength=len(X)), 1)
    A = coo_matrix((np.ones(2*len(E)), (np.r_[E[:, 0], E[:, 1]], np.r_[E[:, 1], E[:, 0]])), (len(X), len(X))).tocsr() + identity(len(X), format="csr")
    chosen, new = [], X.copy()
    for v in np.random.default_rng(seed).permutation(skin):
        if len(chosen) == 200:
            break
        if all(np.linalg.norm(X[v] - X[w]) > spacing*max(edge[v], edge[w]) for w in chosen):
            chosen.append(int(v))
    for v in chosen:
        near, row = np.array([v]), A[v]
        for _ in range(int(np.ceil(1.5*wide))):                                  # on the same side of a wall only
            row = row @ A
        near = row.indices
        r = np.linalg.norm(X[near] - X[v], axis=1)/(wide*edge[v])
        near, r = near[r < 1], r[r < 1]
        new[near] -= (np.tan(np.radians(degrees))*wide*edge[v]*(1 - r))[:, None]*up[v]
    return new, np.array(chosen)


def control():
    import known_answers as known
    print("shapes with a known answer (elements of about 1 mm)")
    size = lambda s: float(np.median(np.linalg.norm(s.X[s.T[:, 0]] - s.X[s.T[:, 1]], axis=1)))
    for a in (17, 14, 10, 7, 5.5):
        shapes = [known.pit(facets, 180 - 2*a, 4*np.tan(np.radians(a)), seed=seed) for facets in (8, 12) for seed in range(2)]
        hits = [pits(s.X, boundary_faces(s.T)[0], size(s))[0] for s in shapes]
        right = [any(np.linalg.norm(s.X[v] - s.at) < 1e-6 for v, *_ in h) for s, h in zip(shapes, hits)]
        print(f"  pit that rises by {a:g} degrees: found on {sum(right)} of 4 meshes, cones {[round(max((c for *_, c in h), default=0), 1) for h in hits]}, elsewhere {sum(len(h) for h in hits) - sum(right)}")
    for what, make in (("round cavity, radius 1.5", lambda q: known.cavity(1.5, q)), ("round cavity, radius 2", lambda q: known.cavity(2.0, q)), ("round cavity, radius 3.5", lambda q: known.cavity(3.5, q)),
                       ("fillet, radius 2", lambda q: known.fillet(2.0, q)), ("fillet, radius 4.5", lambda q: known.fillet(4.5, q)), ("fillet, radius 12", lambda q: known.fillet(12.0, q))):
        got = [pits(s.X, boundary_faces(s.T)[0], size(s)) for s in (make(q) for q in range(2))]
        print(f"  {what}: {sum(len(g[0]) for g in got)} flat pits on 2 meshes; the steepest node rises by {max(g[1].max() for g in got):.1f} degrees, of it a cone {max(g[2].max() for g in got):.1f}")
    for thick in (1.0, 1.5, 3.0, 6.0):
        for seed in (0, 1):
            s = known.corner(213, seed, half=6.0, thick=thick)
            F = boundary_faces(s.T)[0]
            through, way, edges = walls(s.X, s.T, F)
            print(f"  sheet of {thick:g} mm with a taper of 33 degrees, mesh {seed}: thinnest {way.min():.2f} mm, {edges.min():.2f} surface edges; {len(through)} mesh edges straight from side to side; "
                  f"single folds {len(lonely(s.X, F)[1])}, marked by the verifier {len(sharp(s.X, F)[1]) > 0}")
    print("artificial pits in the two parts, 4 mesh edges from the middle to the rim")
    for name in PARTS:
        X, T, F, size_, *_ = load(name)
        before = {v for v, *_ in pits(X, F, size_)[0]}
        for a in (17, 10):
            new, chosen = plant(X, F, a, wide=4, spacing=12)
            found, _, cone, seen = pits(new, F, size_)
            got = np.isin(chosen, [v for v, *_ in found]) | seen[chosen]
            turn = turns(X, F, triangle_normals(X, F))[0][chosen]
            print(f"  {name}, {a} degrees: {got.sum()} of {len(chosen)} found, {np.isin(chosen, list(before)).sum()} of them were there before. Missed ones: the surface already turned there by "
                  f"{np.round(np.sort(turn[~got]), 0).astype(int).tolist()} degrees, cones {np.round(cone[chosen[~got]], 1).tolist()}")


if __name__ == "__main__":
    if "--control" in sys.argv:
        control()
    else:
        for part in PARTS:
            look(part)
