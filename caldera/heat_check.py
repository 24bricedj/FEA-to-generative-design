"""
The check of a finished part with heat, on two meshes. This is not the verifier.

verify.py does not know heat, and it is frozen. So a part with heat is checked here, in a simpler way. It is called checked, and never verified.

    mesh 1    the finished part, as it was meshed
    mesh 2    every tet of it cut into 8, with the new nodes of its surface on the smooth surface (curved.Curved)

On both, linear tets give the temperatures (heat.steady_heat). Quadratic tets, inside which the temperature runs from corner to corner, give the
displacements and the stress (heat_quadratic). Linear tets would show stress that is not there wherever the temperature changes inside a wall.

What is compared with a limit is not the finest reading q2, but

    q2 + |q2 - q1|        at every node by itself

If the error goes with h^p, half as large elements leave |q2 - q1|/(2^p - 1) of it, which is no more than |q2 - q1| if p is 1 or more. Two meshes cannot
show what p is. That it is 1 or more is an ASSUMPTION, and the reason why this is a check. (The verifier takes three to five meshes at
every hot place and measures p.) At a sharp inside corner p is below 0, because the exact stress is infinite. Such places have no bound, as in the verifier.
Where a surface with a given temperature ends on a flat face or in a hollow, p is known and below 1. There the last step counts more than once, see slowest. LEARNING.md, section 30.

Stress is not read within stress.exclude of a support or of a load with a force or a moment, as in the verifier: the edge of a rigid or evenly pulled surface is not real. Unlike in the
verifier it is read on a surface that carries nothing but pressure (`where_read`). A pressure is smooth, and where it ends the stress makes a step but does not rise. LEARNING.md, section 33.

Units: mm, N, MPa, degrees C and mW.
"""
from dataclasses import dataclass, field, replace

import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import eigsh
from scipy.spatial import cKDTree

from . import heat_quadratic as hq
from .curved import Curved, split_faces
from .element import add_midpoints, fix_orientation, mises, signed_volumes
from .heat import steady_heat
from .loads import free_motions, hang
from .mesh import boundary_faces, typical_size
from .model import average_displacement, inertia, may_read, near, supports_and_loads
from .problem import ProblemError
from .regions import Region
from .solver import free_memory_gb, settle
from .verify import APART, GB_PER_MILLION, Check, Verification, _limits, children, onto, sharp, triangle_normals, twins, unsettled

RULES = "heat 4"             # goes up when a verdict changes its meaning, like verify.RULES
MORE = 8                     # so many times the elements of the finished part has mesh 2
STEP = 0.005                 # a smaller step is none, as in verify.settles
PLACES = 6                   # hot places that are listed for every load case and zone. The verdict looks at every node
REACH = 10                   # a fluid that warms or cools the part within fewer elements than this holds its temperature, as far as the mesh can tell
BEND = 0.9                   # a bend in the end of a given temperature is a corner if the power there is below this share of the straight edge's
TOLERANCE = 1e-10            # of the displacements: large ones without stress cancel, which costs digits


@dataclass
class HeatCheck(Verification):
    """A Verification by its fields, but only checked on two meshes. Every value contains the last step from mesh to mesh, so stiffness_error is 0, and linear_error is not known."""
    temperatures: np.ndarray = None                       # °C at the nodes of the part, from mesh 2. The same in every hot load case
    hottest: list = field(default_factory=list)           # the readings of mesh 1 and mesh 2 at the place that decides
    where: list = field(default_factory=list)             # that place
    flow: dict = field(default_factory=dict)              # surface of the heat block -> mW that come in there
    often: float = 1.0                                    # how many times the last step from mesh to mesh is added to the finest reading, see slowest

    most: np.ndarray = None                               # MPa at the nodes of the part, (nodes, cases): the stress with the last step in it. nan where it is not read

    @property
    def highest(self):
        """The highest temperature with the last step in it, in °C. This is what is compared with max_temperature."""
        return self.hottest[1] + self.often*abs(self.hottest[1] - self.hottest[0])


@dataclass
class Solved:
    """What one mesh says."""
    T: np.ndarray                 # °C at the nodes
    flow: list
    U: np.ndarray                 # (corner nodes, 3, cases)
    stress: np.ndarray            # von Mises, (corner nodes, cases)
    compliance: np.ndarray        # forces times displacements, (cases,)
    forces: dict                  # ball joint -> {load case: [x, y, z]}


def solve(problem, X, T, regions):
    """Temperatures on linear tets, displacements and stress on quadratic ones, with the forces and the heat of every load case. Without the heat it is what verify.WholePart does."""
    m, warmth, cases, n = problem.material, problem.heat, list(problem.load_cases), len(X)
    X2, T2, ends = add_midpoints(X, T)
    on2 = {}
    for k, r in regions.items():
        f = split_faces(r.faces, ends, n)
        on2[k] = Region(k, f[3*len(r.faces):], np.unique(f), r.patch)                            # all nodes, but only the middle quarters
    fixed, means, F = supports_and_loads(X2, on2, problem, area=4.0, accelerated=True)
    F = F + inertia(problem, X2, T2)
    loose = free_motions(X2, fixed, means)
    if loose:
        raise ProblemError(f"the finished part is not held, it can still move: {', '.join(loose)}. Too little of the support surfaces is left on it")
    warm, hot = steady_heat(X, T, regions, m.conductivity, warmth.surfaces), np.array([c in warmth.hot for c in cases])
    push = F + np.outer(hq.thermal_load(X, T, T2, warm.T, warmth.reference, m.E, m.nu, m.expansion), hot)
    balls, held, columns = [s for s in problem.supports if s.joint == "ball"], fixed, push
    if balls:                                                                                    # see solver.settle
        R, pins = hang(X2, fixed, np.concatenate([regions[s.region].nodes for s in balls]))
        held, columns = np.union1d(fixed, pins), np.column_stack([push, means.T])
    U, some = np.zeros_like(columns), np.abs(columns).max(axis=0) > 0
    U[:, some] = hq.displacements(X, T, T2, ends, held, columns[:, some], m.E, m.nu, tol=TOLERANCE)
    forces = {s.region: {c: [0.0]*3 for c in cases} for s in balls}
    if balls:
        U, f = settle(push, U[:, :len(cases)], means.T, U[:, len(cases):], R)
        for (name, k), q in zip([(s.region, k) for s in balls for k in s.axes], f):
            for c, one in zip(cases, q):
                forces[name][c][k] += float(one)

    V = signed_volumes(X, T)
    around, stress = np.bincount(T.ravel(), np.repeat(V, 4), n), np.zeros((n, len(cases)))
    for c in range(len(cases)):
        s = hq.stress(X, T, T2, U[:, c], m.E, m.nu, *((warm.T, warmth.reference, m.expansion) if hot[c] else ()))
        stress[:, c] = np.bincount(T.ravel(), (V[:, None]*mises(s)).ravel(), n)/around
    return Solved(warm.T, warm.flow, U.reshape(-1, 3, len(cases))[:n], stress, np.einsum("ij,ij->j", F, U), forces)


def finer(X, T, regions):
    """Mesh 2: (nodes, the old ones first; tets; the two old nodes that every new one lies between; regions)."""
    F, n = boundary_faces(T)[0], len(X)
    P, T10, ends = add_midpoints(X, T)
    T2, middle = children(P, T10), split_faces(F, ends, n)[-len(F):]                             # the midpoints of ab, bc and ca
    node, first = np.unique(middle, return_index=True)
    face, side = np.divmod(first, 3)
    P = onto(P, T2, node, Curved(X, F)(face, 0.5*(np.eye(3) + np.eye(3)[[1, 2, 0]])[side]))
    on = {}
    for k, r in regions.items():
        f = split_faces(r.faces, ends, n)
        on[k] = Region(k, f, np.unique(f), r.patch)
    return P, T2, ends, on


def power(rays, tets, given, straight):
    """a at a corner, a node where the end of a given temperature has a bend: T goes with r^a there, and r is the distance from the node.

    T = r^a f(direction) solves the heat equation if f belongs to the eigenvalue a (a + 1) on the unit sphere, on the piece of it that the material fills. f is zero where the temperature is given.
    rays: the directions to the node's neighbours. tets: its tets, each of them a triangle between three rays. given: its faces with the given temperature, as pairs of rays. straight: the power
    of the edges that meet there. With it the values of two meshes on the sphere give the exact one, because their error falls with h^(2 straight)."""
    P, found = rays/np.linalg.norm(rays, axis=1, keepdims=True), []
    for level in range(1, 6):
        n, code = len(P), lambda e, n=len(P): np.sort(e, axis=1) @ np.array([n, 1])             # every triangle becomes four
        edges = np.concatenate([tets[:, [1, 2]], tets[:, [2, 0]], tets[:, [0, 1]]])
        u, first, to = np.unique(code(edges), return_index=True, return_inverse=True)
        half = P[edges[first]].sum(axis=1)
        P = np.vstack([P, half/np.linalg.norm(half, axis=1, keepdims=True)])
        (a, b, c), (x, y, z), g = tets.T, n + to.reshape(3, -1), n + np.searchsorted(u, code(given))
        tets = np.stack([np.concatenate(q) for q in ((a, z, y, x), (z, b, x, y), (y, x, c, z))], axis=1)
        given = np.concatenate([np.stack([given[:, 0], g], axis=1), np.stack([g, given[:, 1]], axis=1)])
        if level > 3:                                                                            # linear elements on the sphere
            a, b, c = P[tets].transpose(1, 0, 2)
            side, area = np.stack([c - b, a - c, b - a], axis=1), np.linalg.norm(np.cross(b - a, c - a), axis=1)[:, None, None]/2
            i, j, free = np.repeat(tets, 3, axis=1).ravel(), np.tile(tets, 3).ravel(), np.setdiff1d(tets, given)
            K, M = (sp.csc_matrix((q.ravel(), (i, j)))[free][:, free] for q in (side @ side.transpose(0, 2, 1)/(4*area), (1 + np.eye(3))*area/12))
            found.append(np.sqrt(0.25 + eigsh(K, 1, M, sigma=0, v0=np.ones(len(free)))[0][0]) - 0.5)
    return found[1] - (found[0] - found[1])/(4**straight - 1)


def slowest(problem, X, T, F, regions, size):
    """How many times the last step has to count: (times, degrees that the material fills, region, jumps, corners).

    Where a surface with a given temperature ends and an insulated one begins, T goes with r^a near the edge, and a = 90/w if the material fills w degrees between the two. At an outside
    edge w is 90 and a is 1. On a flat face a is 1/2, and in a hollow of 270 degrees 1/3. The heat flux is infinite there, the error of T falls only with h^a, and T brings it to every
    stress that comes from heat. After the last step 1/(2^a - 1) times that step is left. The worst edge counts for the whole part, if there is at least one element's length of it.

    A fluid counts as a given temperature if it cools so hard that T changes a lot within a few elements: conductivity/convection is the length over which it does. Where two given temperatures
    meet that are not the same, T jumps from one to the other within that length, and no number of steps is enough. jumps: [(points along the edge, the two surfaces, their °C, the length in mm)].

    Where the edge has a bend, as at the corner of a square pad, a is smaller still (`power`). That counts for the stress near by. corners: [(the point, the surface, times)]."""
    k, surfaces = problem.material.conductivity, problem.heat.surfaces
    code = lambda f: np.sort(f, axis=1) @ np.array([len(X)**2, len(X), 1], dtype=np.int64)
    kinds, of = np.unique(np.array([np.isin(code(F), code(regions[s.region].faces)) for s in surfaces]).T, axis=0, return_inverse=True)
    of = of.reshape(-1)

    def felt(kind):
        """The temperature that faces feel which belong to all of these surfaces at once, the length within which they feel it, and a name. The order in the file does not matter."""
        here = [s for s, yes in zip(surfaces, kind) if yes]
        for s in here:
            if s.temperature is not None:
                return s.temperature, 0.0, repr(s.region)
        film = sum(s.convection for s in here if s.convection)
        if not film or k/film >= REACH*size:
            return np.nan, np.inf, ""
        return sum(s.convection*s.fluid if s.convection else s.flux for s in here)/film, k/film, " with ".join(repr(s.region) for s in here)

    degrees, far, names = zip(*(felt(kind) for kind in kinds))
    degrees, far = np.array(degrees), np.array(far)
    n, twin = triangle_normals(X, F), twins(F)
    h = np.where(twin > np.arange(len(twin)))[0]                                                 # each edge once
    one, two = of[h//3], of[twin[h]//3]
    jump = np.isfinite(far[one]) & np.isfinite(far[two]) & (degrees[one] != degrees[two])
    ends = jump | (far[one] != far[two])
    h, one, two, jump = h[ends], one[ends], two[ends], jump[ends]
    if len(h) == 0:
        return 1.0, 90.0, "", [], []
    f, g, a, b = h//3, twin[h]//3, F.ravel()[h], F[:, [1, 2, 0]].ravel()[h]
    turn = np.degrees(np.arccos(np.clip(np.einsum("ij,ij->i", n[f], n[g]), -1, 1)))
    fills = 180 + np.where(np.einsum("ij,ij->i", n[f], X[F[g]].mean(axis=1) - X[a]) > 0, turn, -turn)
    long = np.linalg.norm(X[a] - X[b], axis=1)
    o = np.argsort(-fills, kind="stable")
    i = o[min(np.searchsorted(np.cumsum(long[o]), size), len(o) - 1)]
    jumps = []
    for p, q in sorted({(min(u), max(u)) for u in zip(one[jump].tolist(), two[jump].tolist())}):
        here = jump & (np.minimum(one, two) == p) & (np.maximum(one, two) == q)
        if long[here].sum() >= size:
            jumps.append((np.vstack([X[a[here]], X[b[here]]]), (names[p], names[q]), (degrees[p], degrees[q]), max(far[p], far[q])))
    corners, slow = [], np.where((fills > 100) & ~jump)[0]                                       # nothing is slow at 90 degrees, with or without a bend
    nodes = np.union1d(a[slow], b[slow])
    around = T[np.isin(T, nodes).any(axis=1)]
    for v in nodes:
        tets, faces = around[(around == v).any(axis=1)], (F == v).any(axis=1)
        hard = far[of[faces]]
        rays, tets = np.unique(tets[tets != v].reshape(-1, 3), return_inverse=True)
        cold = F[faces][hard == hard.min()]
        straight = 90/fills[(a == v) | (b == v)].max()
        p = power(X[rays] - X[v], tets.reshape(-1, 3), np.searchsorted(rays, cold[cold != v].reshape(-1, 2)), straight)
        if p < BEND*straight:
            corners.append((X[v], names[of[faces][hard.argmin()]], 1/(2**p - 1)))
    return max(1.0, 1/(2**(90/fills[i]) - 1)), float(fills[i]), names[one[i] if far[one[i]] <= far[two[i]] else two[i]], jumps, corners


def where_read(problem, regions, points, exclude, size):
    """Mask of the points where the stress of one load case is read, as model.may_read has it, but also on and beside surfaces that carry nothing but pressure."""
    (name, loads), = problem.load_cases.items()
    return may_read(replace(problem, load_cases={name: [l for l in loads if not only_pressure(l)]}), regions, points, exclude, size)


def only_pressure(load):
    return bool(load.pressure) and not np.any(load.force) and not np.any(load.moment)


def check_heat(problem, X, T, regions, exclude, log=print):
    """Temperature, stress and stiffness of a finished part with its heat, against the limits: a HeatCheck. The parameters are those of verify.verify."""
    p, c, cases, joints = problem, problem.constraints, list(problem.load_cases), problem.stress.joints
    X, T = np.asarray(X, float), fix_orientation(X, T)
    use = {s.region: "support" for s in p.supports} | {l.region: "load surface" for ls in p.load_cases.values() for l in ls} | {s.region: "surface of the heat block" for s in p.heat.surfaces}
    for name, what in use.items():
        if len(regions[name].faces) == 0:
            raise ProblemError(f"nothing is left of region {name!r} on this part, but it is needed as a {what}")
    need, free = GB_PER_MILLION*MORE*len(T)/1e6, free_memory_gb()
    if need > free:
        raise ProblemError(f"the finished part has {len(T)} elements, and its check with heat needs a second mesh with {MORE} times as many. That takes about {need:.2g} GB of memory, and only "
                           f"{free:.2g} GB are free. Close other programs and give the same command again (it goes on where it stopped), or set a larger settings.part_mesh_size")
    V = signed_volumes(X, T)
    size = typical_size(V)

    def says(k, s, tets, h):
        log(f"heat check, mesh {k}: {tets} quadratic tets of {h:.2g} mm, up to {s.T.max():.4g} °C. Highest stress read: "
            + ", ".join(f"{n} {s.stress[read[:len(s.stress), i], i].max():.4g}" for i, n in enumerate(cases)) + " MPa")

    P, T2, ends, on = finer(X, T, regions)
    read = np.stack([where_read(replace(p, load_cases={n: p.load_cases[n]}), on, P, exclude, size) for n in cases], axis=1)     # next to a force only the other cases are read
    if not read[:len(X)].any(axis=0).all():
        raise ProblemError(f"stress.exclude = {exclude:g} mm covers the whole finished part, so its stress is read nowhere")
    a = solve(p, X, T, regions)
    says(1, a, len(T), size)
    b = solve(p, P, T2, on)
    says(2, b, len(T2), size/2)

    before = lambda q: np.concatenate([q, 0.5*(q[ends[:, 0]] + q[ends[:, 1]])])                  # mesh 1 at the nodes of mesh 2
    F = boundary_faces(T)[0]
    often, fills, edge, jumps, corners = slowest(p, X, T, F, regions, size)
    worst = lambda old, new, times=often: new + times*np.abs(new - old)
    t = worst(before(a.T), b.T)
    first, second = before(a.stress), b.stress
    times = np.full((len(P), 1), often)
    for point, _, more in corners:
        close = np.linalg.norm(P - point, axis=1) < 3*size
        times[close] = np.maximum(times[close], more)
    upper = worst(first, second, times)
    zone = np.full(len(P), -1)
    for j, rule in enumerate(joints):
        zone[near(on[rule.region], P, rule.within)] = j
    limit_of = lambda j: joints[j].max_stress if j >= 0 else c.max_stress
    beside = lambda points: cKDTree(points).query(P, distance_upper_bound=3*size)[0] < np.inf if len(points) else np.zeros(len(P), bool)
    at_fold, at_jump = beside(sharp(X, F)[0]), beside(np.vstack([np.zeros((0, 3))] + [q for q, *_ in jumps]))

    checks = []
    for i, case in enumerate(cases):
        rises = (at_fold | at_jump) & (second[:, i] - first[:, i] > STEP*second[:, i])           # no bound there: the exact stress in a sharp inside corner is infinite
        for j in range(-1, len(joints)):
            for group in (rises, ~rises):                                                        # by themselves, or a corner could hide behind other places
                q = np.where(read[:, i] & (zone == j) & group)[0]
                q = q[np.argsort(-upper[q, i], kind="stable")]
                for _ in range(PLACES):
                    if len(q) == 0:
                        break
                    k = q[0]
                    levels = [float(first[k, i]), float(second[k, i])]
                    checks.append(Check(x=P[k].tolist(), why="two meshes", case=case, zone=joints[j].region if j >= 0 else "", limit=limit_of(j), levels=levels, h=size/2,
                                        finest=levels[1], estimate=levels[1], upper=float(upper[k, i]), rate=np.nan, growing=bool(rises[k])))
                    q = q[np.linalg.norm(P[q] - P[k], axis=1) > APART*size]
    checks.sort(key=lambda k: -k.upper*((c.max_stress or 1.0)/k.limit if k.limit else 1))
    bad = unsettled(checks)
    notes = ["checked on two meshes, and not verified: the verifier does not know heat. Every value is the finest reading plus all of its change from one mesh to the next. That is enough "
             "if every mesh at least halves the error, and two meshes cannot show that it does"]
    if often > 1.05:                                                                             # the rim of a round hole is a little uneven, that is no blunt edge
        notes.append(f"the temperature of {edge} is given, and this surface ends {'in a hollow' if fills > 200 else 'on a flat face' if fills > 160 else 'at a blunt edge'} (the material fills {fills:.0f} "
                     f"degrees there). The heat flux is infinite at such an edge, and a finer mesh takes away less than half of the error. So every change from mesh to mesh counts {often:.1f} times")
    notes += [f"the end of {name} has a corner at {np.round(point, 1).tolist()}. The temperature settles even more slowly there, so within {3*size:.2g} mm every change of the stress counts {more:.1f} times. "
              "A rounded corner needs less" for point, name, more in corners[:3]] + [f"{len(corners) - 3} more such corners"]*(len(corners) > 3)
    notes += [f"the limit of {rule.max_stress:g} MPa near {rule.region} is not checked: all of the part there is closer than stress.exclude = {exclude:g} mm to a support or a force, where no stress is read"
              for j, rule in enumerate(joints) if not read[zone == j].any()]
    notes += [f"the temperature jumps where {m} ({u:g} °C) and {n} ({w:g} °C) meet: " + (f"it changes within {far:.2g} mm there, and the elements have {size:.2g} mm" if far else "it has two values there")
              + ". Leave a gap between the two surfaces, or make the elements much smaller (settings.part_mesh_size)" for _, (m, n), (u, w), far in jumps]
    for k in bad[:3]:
        near_by = next((names for points, names, *_ in jumps if np.linalg.norm(points - k.x, axis=1).min() < 3*size), None)
        notes.append(f"the stress near {np.round(k.x, 1).tolist()} (case {k.case!r}) has no bound: {k.levels[0]:.0f} -> {k.levels[1]:.0f} MPa beside "
                     + (f"the edge between {near_by[0]} and {near_by[1]}, where the temperature jumps" if near_by else "a sharp inside corner, where the exact stress is infinite"))

    moved, two = [], [(x, r, s.U.reshape(-1, len(cases))) for x, r, s in ((X, regions, a), (P, on, b))]
    for d in c.max_displacement:
        u = [average_displacement(x, r[d.region], q) for x, r, q in two]
        u = worst(*(np.abs(d.direction @ q) if d.direction is not None else np.linalg.norm(q, axis=0) for q in u))
        moved.append({n: float(u[i]) for i, n in enumerate(cases) if d.case in (None, n)})
    n, top = len(X), int(t.argmax())
    v = HeatCheck(peak=max(k.upper for k in checks), finest=float(second[read].max()), estimate=float(second[read].max()), whole=float(a.stress[read[:n]].max()), bounded=not bad, checks=checks,
                  limits=[], compliance=dict(zip(cases, worst(a.compliance, b.compliance).tolist())), displacement=moved, stiffness_error=0.0, linear_error=float("nan"), size=size,
                  stress={k: second[:n, i] for i, k in enumerate(cases)}, U=b.U[:n], places=len(checks), forces=b.forces, notes=notes,
                  allowed=np.where(read[:n], np.array([c.max_stress or np.nan] + [j.max_stress for j in joints])[zone[:n] + 1, None], np.nan),
                  temperatures=b.T[:n], hottest=[float(before(a.T)[top]), float(b.T[top])], where=P[top].tolist(), flow=dict(zip([s.region for s in p.heat.surfaces], b.flow)), often=float(often),
                  most=np.where(read[:n], upper[:n], np.nan))
    v.limits = _limits(p, v, float(V.sum()), 1.0, X, T)
    if c.max_temperature is not None:
        v.limits.insert(0, ("max_temperature (°C)", float(t[top]), c.max_temperature, bool(t[top] <= c.max_temperature)))
    return v
