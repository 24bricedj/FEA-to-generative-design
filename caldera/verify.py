"""
A peak stress that can be trusted.

One mesh reads the peak low: up to 30% at 1 mm on the GE bracket. Meshing the part again
at another size does not help, because a new element layout alone moves the peak by 5%. So,
as in Phase 8's submodel_converge.py:

  1. Solve the whole part once, with elements of size s.
  2. Around a hot place, cut out a ball of radius 4.5 s and hold its cut surface at the
     displacements of step 1. Displacements converge faster than stress, so they are good
     enough when the stress is not.
  3. Split every tet in the ball into 8, twice. Each mesh contains the one before, so the
     element size is the only thing that changes.
  4. From the stress at h, h/2 and h/4 follow the rate of convergence, the value for h -> 0,
     and a band that covers the uncertainty (judge; Phase 10's summarize_verification.py).

What is new compared with Phases 8 and 10:

  * Step 1 uses quadratic tets. "Good enough" is not true for linear ones where a thin wall
    bends: with two layers through the thickness they are 50% too stiff, so the ball is
    pulled too gently, and the stress settles neatly on 180 MPa where 286 is right. Nothing in the
    ball itself can show that. (tests/test_verify.py has this case.)
  * New nodes on a curved surface are moved onto it by curved patches (Curved). That works
    for any surface, also for one that only exists as an STL file.
  * Where the steps grow instead of shrink, the band means nothing, and where it is wide, the limit
    may lie inside it. Those places get a fourth mesh in a smaller ball, and if need be a
    fifth (look_closer). If the stress still does not settle, the result is called unbounded.
  * If the highest value lies at the edge of what a ball reads, the stress may still climb outside. Every
    finer mesh then has nodes closer to that edge, so the reading rises although the stress is
    finite. Such a place gets a new ball around this value (move). Only a ball that has its highest value
    inside may answer for a place in doubt.
  * At a sharp inside corner the exact stress is infinite. So nothing there counts as settled, whatever a few
    meshes show, and every such fold has a reading of its own in each ball: a smooth place beside it may be
    hotter on these meshes, settle, and hide it. The search also goes on at folds that are much cooler than the
    hottest place, because their stress has no end.
  * What is sharp shows in the surface: a fold of more than 35 degrees, a flatter one between two flat faces, and the point of a pit,
    where no edge has to fold much (sharp). A fold of less than 15 degrees is not seen. The stress there rises too, but slowly.
  * A bound rests on steps that get smaller, each at most 0.71 of the one before. Where the readings are slower, the bound is wider (verdict), and
    where a step is more than 0.87 of the one before, there is none (judge).
  * The ball hangs on the displacements of the whole part, and the mesh of the whole part is a little too stiff:
    its elements are coarse, and across a hollow surface its flat faces leave slivers of material that the part does
    not have. In a thin wall this made the stress up to 12% too low. The ball itself shows how much it is: the
    energy that it holds on the first mesh, over that on its finest one. Every bound gets this share (Ball.refine),
    and a little for the curved surface, which is only known at the nodes.
  * The hottest place on the whole part need not hold the highest stress. Every place is
    checked that could exceed the highest one so far, if finer meshes added as much there as at
    the worst place yet, and at least RISE times its reading. Where the stress jumps from one element
    to the next, the mesh does not resolve it, and the reading says little: at a cavity of 0.5 mm a
    mesh of 1.4 mm read 117 MPa, and finer ones 269 and more. So JUMP times that jump is added there.
  * Every limit has a search of its own: a place near a joint is only held against others near that
    joint. So each number is the highest of its zone, also when another limit is missed. If a search is broken off, its limit is not met.
  * Every load case is judged as if it were the only one, and the part gets the worst of the answers. One thing
    is shared: each stress is made larger by the error of the stiffness, and by the largest one of all load cases. So a part can
    miss a limit by that error under several load cases and meet it under each of them alone, but never the other way
    round. The search drops a place as soon as it cannot matter any more. When it was held against all load cases together, a
    hotter one ended the search early in the others. So a bracket met its limits under ten load cases and missed one under four
    of the same ten. Now fewer load cases can never give a worse verdict on the same part.
"""
from copy import copy
from dataclasses import dataclass, field, replace
from types import SimpleNamespace

import numpy as np
from scipy.spatial import cKDTree

from .curved import Curved, split_faces, triangle_normals, twins
from .element import add_midpoints, fix_orientation, iso_D_3d, mises, precompute_3d_fast, quadratic_corner_stress, signed_volumes
from .loads import free_motions, hang
from .mesh import boundary_faces, typical_size
from .model import average_displacement, may_read, near, supports_and_loads
from .overhang import hanging
from .problem import ProblemError
from .regions import Region
from .solver import NestedSolver, free_memory_gb, have_pardiso, make_solver, settle

RULES = 4                               # goes up when a verdict changes its meaning; pipeline does not take the word of an older verifier
RADIUS, GAP, APART = 4.5, 1.0, 4.5      # in elements: ball, zone next to the cut that is not read, spacing
GB_PER_MILLION = 12                     # memory the whole part takes, measured with 0.2 to 1 million tets
MOVES = 12                              # how many new balls a place gets whose highest value lies at the edge of what is read
CLOSER, CROWDED = 2.5, 1.6              # smaller balls: for a fourth and a fifth mesh, and for a fifth one where the elements are small
SURFACE = 0.003                         # what may be missing because a curved surface is only known at its nodes. On shapes with a known stress it was up to 0.0013
MOST_TETS = 3e6                         # that the fifth mesh may have. They take about 15 GB
FOLD = 0.25                             # in elements: what is this close to a sharp inside fold has a reading of its own
SHARP, SHALLOW, POINT = 35.0, 15.0, 18.0        # degrees: what counts as a sharp inside fold, see `sharp`
FS, P_MIN, P_MAX = 1.25, 0.5, 1.0       # Roache's safety factor; the range the rate is clipped to
P_SLOW = 0.2                            # the slowest rate that still counts as settling: each step 0.87 of the one before
RISE = 1.4                              # how many times its reading on the whole part the stress of an unchecked place may have
JUMP = 2.0                              # and how many times the jump of the stress between its elements it may lie above that reading
FOLDED = 2**1.5                         # how many times its reading on the whole part a sharp inside fold may read three meshes later: at a slit the stress goes with 1/sqrt(distance)
MATTERS = 0.6                           # a stress without a bound counts from this share of the highest one that settles, or of the limit


# ------------------------------------------------------------------ from levels to a number
def judge(levels):
    """Peak stress on each mesh -> finest value, extrapolated value and upper bound.

    With three meshes or more, from the last three:

        2^p = (s1 - s0) / (s2 - s1),    estimate = s2 + (s2 - s1)/(2^p - 1),
        upper = s2 + 1.25 |s2 - s1|/(2^p - 1)        (grid convergence index, Roache 1994)

    with p clipped to [0.5, 1]. Below 0.5 the formula blows small changes up. Above 1 lies what
    only quadratic tets can do, and only away from sharp corners, so nothing is claimed for
    it and the band errs on the wide side. This is Phase 10's rule, unchanged.

    With two meshes the rate is unknown. The slowest one (0.5) plus 20% of the stress gives a
    bound that is only good for ruling a place out. The 20% come from experience: at 51 places
    of a finished GE bracket the third mesh went past the bound 7 times without them (by up to
    5%), and never with them.

    `growing`: the last step is more than half a percent, and it is the largest of all or more than 0.87 of the one before. A peak that settles does not do that. At a sharp
    inside corner, or at the point of a pit, the steps never get smaller. It used to be enough that the last step was not the largest of
    all: 106, 127, 152, 177 MPa at the point of a pit, and "at most 255". For steps between 0.71 and 0.87 see `verdict`."""
    d = np.diff(levels)
    last = float(levels[-1])
    if len(levels) == 2:
        k = 1/(2**P_MIN - 1)
        return dict(finest=last, estimate=last, upper=float(1.2*last + FS*abs(d[0])*k), rate=np.nan, growing=False)
    rate = float(np.log2(d[-2]/d[-1])) if d[-2]*d[-1] > 0 else np.nan
    p = P_MIN if not np.isfinite(rate) else float(np.clip(rate, P_MIN, P_MAX))
    k = 1/(2**p - 1)
    return dict(finest=last, estimate=float(max(last, last + d[-1]*k)), upper=float(last + FS*abs(d[-1])*k),
                rate=rate, growing=bool(d[-1] > max(min(2**-P_SLOW*abs(d[-2]), d[:-1].max()), 0.005*abs(last))))


def settles(levels):
    """Do the readings themselves show that they settle? The band of `judge` takes for granted that each further step is at most
    0.71 of the one before (p = 0.5). Here the last step has to be that much smaller, and all steps have to go the same way.
    Steps of less than half a percent do not count."""
    d = np.diff(levels)
    d = d[np.abs(d) > 0.005*abs(levels[-1])]
    if abs(levels[-1] - levels[-2]) <= 0.005*abs(levels[-1]):
        return True
    return len(d) > 1 and bool((d > 0).all() or (d < 0).all()) and bool(abs(d[-1]) <= 2**-P_MIN*abs(d[-2]))


def verdict(part, levels, x, h, stiff, fold=0.0):
    """`judge` with a look at the surface. On a smooth one, theory says that the peak settles. At a sharp inside corner it says the
    opposite: the exact stress is infinite there. So a place beside one only counts as settled if its readings show it (`settles`),
    and on four meshes: 719, 1100, 1330 MPa looked good too, and went on to 1608. A slit in a surface read 792, 7725, 7261, 8134 MPa.
    Its first step was the largest, so the last one looked harmless. At a `fold` itself (its angle) no number of meshes is enough: 97.5, 96.8, 99.6, 99.9 MPa
    looked settled, at a corner that was pulled along its edge and only a little across it. `stiff`: see Ball.refine.

    The band of `judge` takes for granted that each step is at most 0.71 of the one before (p = 0.5). Where the readings are slower than that, it gets as wide as they say:
    10.83, 11.00, 11.12, 11.23, 11.33 MPa on a smooth surface, with steps of 0.8 times the one before, end at 11.8 at most and not at 11.6."""
    v = dict(judge(levels), levels=levels, x=x, h=h, stiff=float(stiff), fold=float(fold))
    step = levels[-1] - levels[-2]
    if not v["growing"] and v["rate"] < P_MIN and step > 0.005*abs(levels[-1]):
        more = step/(2**v["rate"] - 1)
        v["estimate"], v["upper"] = float(levels[-1] + more), float(levels[-1] + FS*more)
    v["upper"] *= 1 + v["stiff"]
    v["growing"] |= fold > 0
    if len(levels) > 2 and not v["growing"] and not (len(levels) > 3 and settles(levels)):
        v["growing"] = _sharp_inside_corner(part, np.array(x))
    return v


def unclear(v, share, limit):
    """Does this place need another mesh for a clear answer? It does if the finest reading is below the limit and its
    bound above it, and if the two are more than 5% apart at a place that matters. `share` turns stress into stress
    against `limit`. A place with only two meshes is not meant: it has been ruled out, or gets its third."""
    finest, upper = share*v["finest"], share*v["upper"]
    return len(v["levels"]) > 2 and (finest <= limit < upper or upper > max(1.05*finest, 0.9*limit))


# ------------------------------------------------------------------ where the exact stress has no end
def turns(X, F, n):
    """How the surface runs around every node, in degrees: how far it turns, which is the largest angle between the normals n of two of its triangles, and
    how steeply it rises, which is the smallest angle between an edge and the plane through the node. That is only positive where it rises on all sides, at the bottom of a pit."""
    corner, count = F.ravel(), np.bincount(F.ravel(), minlength=len(X))
    order, first, turn = np.argsort(corner, kind="stable"), np.cumsum(count) - count, np.zeros(len(X))
    for k in np.unique(count[count > 1]):
        v = np.where(count == k)[0]
        t = order[first[v][:, None] + np.arange(k)]//3
        turn[v] = np.degrees(np.arccos(np.clip(n[t] @ n[t].transpose(0, 2, 1), -1, 1))).max(axis=(1, 2))
    up = np.stack([np.bincount(corner, np.repeat(q, 3), len(X)) for q in n.T], axis=1)
    up /= np.maximum(np.linalg.norm(up, axis=1, keepdims=True), 1e-300)
    way = X[F[:, [1, 2, 0]].ravel()] - X[corner]                                 # every edge is there twice, once from each of its ends
    rise = np.where(count > 0, 1.0, -1.0)
    np.minimum.at(rise, corner, np.einsum("ij,ij->i", way, up[corner])/np.linalg.norm(way, axis=1))
    return turn, np.degrees(np.arcsin(np.clip(rise, -1, 1)))


def sharp(X, F):
    """Where the exact stress is infinite: points along the sharp inside folds of the surface, close together, and by how many degrees it folds there.

    The surface is given by triangles, and a round hollow folds a little at every edge. A sharp fold is

      * an edge that folds inward by more than SHARP. The triangles of a hollow that is rounded with an element or more fold less.
      * an edge that folds by more than SHALLOW, if all of that happens at this edge: at the far corners of its two triangles the surface turns by less than a quarter of it. A
        round hollow goes on turning there. And the fold has to go on at one of its ends, or it is only an uneven triangle. A taper without a
        fillet folds by 33 degrees, and its infinite stress was "at most 215 MPa".
      * a node around which the surface rises on all sides by more than POINT, like the point of a drilled pit (20 to 31 degrees). No edge has to fold much there. In a
        round cavity it rises that much only if the radius is about an element or less."""
    n, twin = triangle_normals(X, F), twins(F)
    turn, rise = turns(X, F, n)
    h = np.where(twin > np.arange(len(twin)))[0]                                 # each edge once
    f, g, far = h//3, twin[h]//3, F[:, [2, 0, 1]].ravel()
    a, b = F.ravel()[h], F[:, [1, 2, 0]].ravel()[h]
    angle = np.degrees(np.arccos(np.clip(np.einsum("ij,ij->i", n[f], n[g]), -1, 1)))
    inward = np.einsum("ij,ij->i", n[f], X[F[g]].mean(axis=1) - X[a]) > 0
    fold = inward & ((angle > SHARP) | (angle > SHALLOW) & (4*np.maximum(turn[far[h]], turn[far[twin[h]]]) < angle))
    meet = np.bincount(np.r_[a[fold], b[fold]], minlength=len(X))
    fold &= (angle > SHARP) | (meet[a] > 1) | (meet[b] > 1)
    a, b, angle, point = X[a[fold]], X[b[fold]], angle[fold], (rise > POINT) & (meet == 0)
    return np.vstack([(1 - t)*a + t*b for t in np.linspace(0, 1, 9)] + [X[point]]), np.r_[np.tile(angle, 9), turn[point]]


# -------------------------------------------------------------------- nested refinement
def children(X, T10):
    """The 8 linear tets inside every quadratic one: one at each corner, and 4 in the
    octahedron that is left in the middle, around the shortest of its 3 diagonals."""
    v0, v1, v2, v3, m01, m02, m03, m12, m13, m23 = T10.T
    corners = [np.c_[v0, m01, m02, m03], np.c_[m01, v1, m12, m13], np.c_[m02, m12, v2, m23], np.c_[m03, m13, m23, v3]]
    ways = [(m01, m23, (m02, m03, m13, m12)), (m02, m13, (m01, m03, m23, m12)), (m03, m12, (m01, m02, m23, m13))]
    shortest = np.argmin([np.linalg.norm(X[a] - X[b], axis=1) for a, b, _ in ways], axis=0)
    middle = [np.c_[a, b, ring[j], ring[(j + 1) % 4]][shortest == k] for k, (a, b, ring) in enumerate(ways) for j in range(4)]
    return fix_orientation(X, np.vstack(corners + middle))


def onto(X, T, nodes, target, least=0.2):
    """Move nodes to their places on the curved surface, or as far as the tets allow.

    Under a hollow surface they move into the part, and could go right through a tet that is
    flatter than their way is long. Where a tet would lose more than 80% of its volume, its
    nodes go only half the way, or a quarter, and so on."""
    way, share = np.zeros_like(X), np.ones(len(X))
    way[nodes] = target - X[nodes]
    T = T[(way[T] != 0).any(axis=(1, 2))]
    before = signed_volumes(X, T)
    while True:
        new = X + share[:, None]*way
        bad = signed_volumes(new, T) < least*before
        if not bad.any():
            return new
        share[T[bad]] *= 0.5


def split(X, T, faces):
    """Every tet into 8 at the midpoints of its edges, every face into 4. Returns the nodes
    (old ones first), tets, faces and, for each new node, the two old nodes it lies between."""
    P, T10, ends = add_midpoints(X, T)
    return P, children(P, T10), split_faces(faces, ends, len(X)), ends


# --------------------------------------------------------------------------- the results
@dataclass
class Check:
    """One place in one load case."""
    x: list                       # where the stress peaks on the finest mesh
    why: str
    case: str
    zone: str                     # name of a joint region with its own limit, or ""
    limit: float                  # MPa, or None
    levels: list                  # peak von Mises stress on each mesh
    h: float                      # mm, elements of the finest mesh
    finest: float
    estimate: float
    upper: float
    rate: float
    growing: bool                 # the stress does not settle, so `upper` is no bound


@dataclass
class Verification:
    """What the finished part really does under its loads, and how that compares with the limits."""
    peak: float                   # MPa: the largest upper bound
    finest: float                 # the largest stress computed on any mesh
    estimate: float               # the largest extrapolated value
    whole: float                  # what the whole-part model alone says
    bounded: bool                 # False: somewhere the stress keeps growing with refinement
    checks: list                  # [Check], worst first
    limits: list                  # [(name, value, limit, met)]
    compliance: dict              # load case -> N mm
    displacement: list            # one per displacement limit: {case: mm}
    stiffness_error: float        # estimated share by which the whole-part model is too stiff
    linear_error: float           # the same for linear tets on the same mesh
    size: float                   # mm, elements of the whole-part mesh
    stress: dict                  # load case -> von Mises stress at the nodes of the whole-part model
    allowed: np.ndarray           # the stress limit at each of these nodes in every load case (nodes, cases), nan where its stress is not read
    U: np.ndarray                 # displacements of the mesh nodes (nodes, 3, cases)
    places: int = 0               # how many places were studied
    rise: float = 1.0             # largest upper bound at one of them, over what the whole part reads there
    needed: float = np.inf        # what that would have to be at the hottest of all other places to exceed the peak of its load case
    rising: dict = field(default_factory=dict)       # name of a stress limit -> MPa on the finest mesh, if the stress there has no bound
    forces: dict = field(default_factory=dict)       # ball joint -> {load case: [x, y, z] in N, what the joint pushes the part with}
    notes: list = field(default_factory=list)


# ------------------------------------------------------------------------ the whole part
class WholePart:
    """The finished part, solved once with quadratic tets."""

    def __init__(self, problem, X, T, regions, exclude, size=None):
        self.problem, self.regions, self.exclude, self.cases = problem, regions, exclude, list(problem.load_cases)
        m, supports = problem.material, {s.region for s in problem.supports}
        self.named = sorted(supports | {l.region for ls in problem.load_cases.values() for l in ls})
        for name in self.named:
            if len(regions[name].faces) == 0:
                raise ProblemError(f"nothing is left of region {name!r} on this part, but it is needed as a "
                                   + ("support" if name in supports else "load surface"))
        need, free = GB_PER_MILLION*len(T)/1e6, free_memory_gb()
        if need > free:                                                    # it would run for hours, and nothing else would
            raise ProblemError(f"the finished part has {len(T)} elements. To check its stress takes about {need:.2g} GB of memory, and only "
                               f"{free:.2g} GB are free. Close other programs and give the same command again (it goes on where it stopped), or "
                               "set a larger settings.part_mesh_size. Without it, elements of the finished part are half as long as mesh_size")
        KE, self.V, edof, T = precompute_3d_fast(X, T, m.E, m.nu)
        self.X, self.T, self.centre, n = X, T, X[T].mean(axis=1), len(X)
        self.size = size or typical_size(self.V)
        X2, T2, self.ends = add_midpoints(X, T)
        on2 = {}
        for k, r in regions.items():
            f = split_faces(r.faces, self.ends, n)
            on2[k] = Region(k, f[3*len(r.faces):], np.unique(f), r.patch)                # all nodes, but only the middle quarters
        fixed, means, F = supports_and_loads(X2, on2, problem, area=4.0)
        loose = free_motions(X2, fixed, means)
        if loose:
            raise ProblemError(f"the finished part is not held, it can still move: {', '.join(loose)}. "
                               "Too little of the support surfaces is left on it")
        cases, balls = F.shape[1], [s for s in problem.supports if s.joint == "ball"]
        self.forces = {s.region: {c: [0.0]*3 for c in self.cases} for s in balls}
        if balls:                                                          # see solver.settle
            R, pins = hang(X2, fixed, np.concatenate([regions[s.region].nodes for s in balls]))
            fixed, F = np.union1d(fixed, pins), np.column_stack([F, means.T])
        if have_pardiso():
            linear = NestedSolver(KE, T, 3*n, fixed[fixed < 3*n])
        else:
            linear = make_solver(KE, edof, 3*n, fixed[fixed < 3*n], X, "multigrid")
            linear.factor(np.ones(len(T)))
        solver = NestedSolver(KE, T2, 3*len(X2), fixed, linear, self.ends)
        del KE
        F1, U1, U = [], [], []
        for f in F.T[:, :, None]:                                          # one at a time: together, the last digits of each would depend on the others
            F1.append(solver.carry(solver.down, f))                        # the same load on the linear mesh
            U1.append(linear.solve(F1[-1]))
            U.append(solver.solve(f, solver.carry(solver.up, U1[-1])))
        F1, U1, U = map(np.hstack, (F1, U1, U))
        del solver, linear
        if balls:
            hung = lambda F, U, R: zip(*(settle(F[:, [c]], U[:, [c]], F[:, cases:], U[:, cases:], R) for c in range(cases)))
            U1 = np.hstack(list(hung(F1, U1, R[:3*n]))[0])
            U, forces = map(np.hstack, hung(F, U, R))
            for (name, k), row in zip([(s.region, k) for s in balls for k in s.axes], forces):
                for c, f in zip(self.cases, row):
                    self.forces[name][c][k] += float(f)
            F1, F = F1[:, :cases], F[:, :cases]
        C1, C = (np.concatenate([np.einsum("ij,ij->j", f[:, [c]], u[:, [c]]) for c in range(cases)]) for f, u in ((F1, U1), (F, U)))
        self.compliance = dict(zip(self.cases, C.tolist()))
        self.linear_error = float((1 - C1/C).max())
        self.U2 = U.reshape(-1, 3, len(self.cases))                        # all nodes, midpoints last
        self.U = self.U2[:n]

        around = np.bincount(T.ravel(), np.repeat(self.V, 4), n)
        average = lambda q: np.bincount(T.ravel(), (self.V[:, None]*q).ravel(), n)/np.maximum(around, 1e-30)
        self.stress, self.jump, self.errors = np.zeros((n, len(self.cases))), np.zeros((n, len(self.cases))), []
        self.energy = np.zeros((len(T), len(self.cases)))
        for c in range(len(self.cases)):
            s = quadratic_corner_stress(X, T, T2, U[:, c], m.E, m.nu)
            self.stress[:, c] = average(mises(s))
            off = np.stack([average(s[..., k])[T] for k in range(6)], axis=2) - s               # the average at a node, minus what each element says there
            np.maximum.at(self.jump[:, c], T.ravel(), mises(off).ravel())
            self.errors.append(float(self._energy(off).sum()/C[c]))
            self.energy[:, c] = self._energy(s)
        self.stiffness_error = max(self.errors)

        self.faces, _ = boundary_faces(T)
        self.curved = Curved(X, self.faces)
        self.codes = self._code(self.faces)
        self.order = np.argsort(self.codes)
        self.held = self._held()
        at, self.degrees = sharp(X, self.faces)
        self.folds = cKDTree(at) if len(at) else None

    def at_a_fold(self, X):
        """Which points lie at a sharp inside fold of the surface?"""
        return self.folds.query(X, distance_upper_bound=FOLD*self.size)[0] < np.inf if self.folds else np.zeros(len(X), bool)

    def fold(self, x):
        """By how many degrees the surface folds at x, 0 if there is no sharp inside fold."""
        far, k = self.folds.query(x) if self.folds else (np.inf, 0)
        return float(self.degrees[k]) if far < FOLD*self.size else 0.0

    def _held(self):
        """The nodes on the surfaces that are held or loaded."""
        held, p = np.zeros(len(self.X), bool), self.problem
        for name in {s.region for s in p.supports} | {l.region for loads in p.load_cases.values() for l in loads}:
            held[self.regions[name].nodes] = True
        return held

    def alone(self, case):
        """The same part as if this were its only load case. A surface that only other load cases use is then a surface like any other."""
        one, c = copy(self), self.cases.index(case)
        one.problem, one.cases = replace(self.problem, load_cases={case: self.problem.load_cases[case]}), [case]
        one.stress, one.jump, one.U, one.U2 = (q[..., [c]] for q in (self.stress, self.jump, self.U, self.U2))
        one.errors, one.stiffness_error, one.energy = [self.errors[c]], self.errors[c], self.energy[:, [c]]
        one.held = one._held()
        return one

    def _energy(self, stress):
        """The integral of stress times strain over each tet. stress: (ne, 4 corners, 6), linear in between.

        Of the difference between the stress of each element and the average at the nodes, which is closer to the truth, this is the energy
        that the mesh misses (Zienkiewicz and Zhu, 1987). The compliance is too low by exactly that."""
        m = self.problem.material
        C = np.linalg.inv(iso_D_3d(m.E, m.nu))
        mass = (np.ones((4, 4)) + np.eye(4))/20                            # integrals of L_i L_j over a tet of volume 1
        return self.V*np.einsum("eik,eik->e", np.einsum("ij,ejk->eik", mass, stress), stress @ C)

    def _code(self, faces):
        n = len(self.X)
        return np.sort(faces, axis=1) @ np.array([n*n, n, 1])

    def zones(self, X):
        """For each point: may stress be read there, and which joint does it belong to (-1: none)?"""
        ok = may_read(self.problem, self.regions, X, self.exclude, self.size)
        joint = np.full(len(X), -1)
        for j, rule in enumerate(self.problem.stress.joints):
            joint[near(self.regions[rule.region], X, rule.within)] = j
        return ok, joint

    def limit_at(self, joint):
        limit, rules = self.problem.constraints.max_stress, self.problem.stress.joints
        return rules[joint].max_stress if joint >= 0 else limit


# ------------------------------------------------------------------------------ one place
class Ball:
    """A ball cut out of the part, with its cut surface held at the displacements of the
    whole part, on finer and finer meshes that contain each other.

    The first level is the whole part's own solution. Each further one splits every tet into
    8 and solves again with quadratic tets. Multigrid goes down through the linear tets of
    all meshes so far."""

    def __init__(self, part, P, radius):
        self.part = part
        near = np.linalg.norm(part.centre - P, axis=1) < radius*part.size
        ids, t = np.unique(part.T[near], return_inverse=True)
        self.X, self.T, m = part.X[ids], t.reshape(-1, 4), part.problem.material
        self.faces, _ = boundary_faces(self.T)
        # which of its faces belong to the part's own surface, and which one is it there?
        glob = ids[self.faces]
        codes = part._code(glob)
        at = part.order[np.minimum(np.searchsorted(part.codes, codes, sorter=part.order), len(part.codes) - 1)]
        self.skin, self.patch = part.codes[at] == codes, at
        same = part.faces[at][:, None, :] == glob[:, :, None]                    # the corners may be listed in another order
        self.turn = np.where(self.skin, same[:, 0].argmax(axis=1), 0)
        # Displacements are given on the cut and on supports and load surfaces. The six nodes of
        # those faces in the whole part's mesh define them everywhere on the face.
        self.given = ~self.skin | part.held[glob].all(axis=1)
        middle = split_faces(glob, part.ends, len(part.X))[-len(glob):]          # midpoints of ab, bc, ca
        self.six = part.U2[np.hstack([glob, middle])]
        self.first = np.arange(len(self.faces))                                  # each face's ancestor among them
        self.w = np.tile(np.eye(3), (len(self.faces), 1, 1))                     # its corners in barycentric coordinates there
        self.known = part.held[ids].copy()
        self.known[self.faces[~self.skin]] = True
        self.U = part.U[ids]
        KE, *_ = precompute_3d_fast(self.X, self.T, m.E, m.nu)
        self.energy, self.surface = part.energy[near].sum(axis=0), SURFACE*self._curved()
        self.stiff = np.full(part.stress.shape[1], self.surface)
        self.solver = NestedSolver(KE, self.T, 3*len(self.X), self._fixed())
        self.peaks = []
        self.seen = ids[self._read(part.stress[ids])]                            # nodes of the whole part where this ball reads the stress
        self._midpoints()

    def _curved(self):
        """Is any of its surface curved? Between the nodes that is a guess (curved.py), and a small bump in it changes the stress."""
        skin, X = self.patch[self.skin], self.part.X[self.part.faces[self.patch[self.skin]]]
        outward = np.cross(X[:, 1] - X[:, 0], X[:, 2] - X[:, 0])/2               # as long as the area of the face
        out = np.zeros(len(skin))                                                # volume between the face and the curved surface, which is highest at the midpoints
        for w in 0.5*(np.eye(3) + np.eye(3)[[1, 2, 0]]):
            out += ((self.part.curved(skin, np.tile(w, (len(skin), 1))) - w @ X)*outward).sum(axis=1)/3
        return bool((np.abs(out) > 1e-6*self.part.size*np.linalg.norm(outward, axis=1)).any())

    def _fixed(self):
        return (3*np.where(self.known)[0][:, None] + np.arange(3)).ravel()

    def _midpoints(self):
        """Add the midpoints of all edges, with the displacements that are given there."""
        n = len(self.X)
        self.X, self.T10, self.ends = add_midpoints(self.X, self.T)
        self.faces, self.first = split_faces(self.faces, self.ends, n), np.tile(self.first, 4)
        w, mid = self.w, 0.5*(self.w + self.w[:, [1, 2, 0]])                     # midpoints of ab, bc, ca
        self.w = np.concatenate([np.stack(q, axis=1) for q in ((w[:, 0], mid[:, 0], mid[:, 2]), (w[:, 1], mid[:, 1], mid[:, 0]),
                                                               (w[:, 2], mid[:, 2], mid[:, 1]), (mid[:, 0], mid[:, 1], mid[:, 2]))])
        new = self.faces >= n
        self.new = self.faces[new], np.broadcast_to(self.first[:, None], self.faces.shape)[new], self.w[new]
        node, f, w = self.new
        g = self.given[f]
        self.known = np.r_[self.known, np.zeros(len(self.ends), bool)]
        self.known[node[g]] = True
        a, b, c = w[g].T
        shape = np.stack([a*(2*a - 1), b*(2*b - 1), c*(2*c - 1), 4*a*b, 4*b*c, 4*c*a], axis=1)
        self.U = np.vstack([self.U, 0.5*(self.U[self.ends[:, 0]] + self.U[self.ends[:, 1]])])
        self.U[node[g]] = np.einsum("ns,nsdc->ndc", shape, self.six[f[g]])

    def refine(self):
        """Split every tet into 8, put new surface nodes on the curved surface, solve again.

        `stiff`: by what share the stress in this ball may be too low in every load case. The cut moves as in the whole part, whose mesh is too stiff here. With
        given displacements the energy, half of force times displacement, only goes down from mesh to mesh, and the force through the ball goes down with it. A wall
        that has to carry a given load therefore moves more, by the share that is lost, and so does its stress. In a thick part the material around carries some of that, and there it is less.
        The energy on the finest mesh is not the exact one either, so the share gets the safety factor of the band (FS)."""
        m, nc = self.part.problem.material, self.U.shape[2]
        node, f, w = self.new
        s = self.skin[f]
        turned = np.take_along_axis(w[s], (np.arange(3) - self.turn[f[s], None]) % 3, axis=1)
        self.T = children(self.X, self.T10)
        self.X = onto(self.X, self.T, node[s], self.part.curved(self.patch[f[s]], turned))
        KE, V, _, self.T = precompute_3d_fast(self.X, self.T, m.E, m.nu)
        self.solver = NestedSolver(KE, self.T, 3*len(self.X), self._fixed(), self.solver, self.ends)
        X, n = self.X, len(self.X)
        self._midpoints()
        lift = np.where(self.known[:, None, None], self.U, 0.0).reshape(-1, nc)
        quadratic = NestedSolver(KE, self.T10, len(lift), self._fixed(), self.solver, self.ends)
        U = lift + quadratic.solve(-quadratic.force(lift), self.U.reshape(-1, nc))           # K u = 0, with some of u given
        self.U = U.reshape(-1, 3, nc)
        if len(self.peaks) < 3:
            self.stiff = FS*np.maximum(self.energy/np.maximum((U*quadratic.force(U)).sum(axis=0), 1e-300) - 1, 0) + self.surface
        around = np.bincount(self.T.ravel(), np.repeat(V, 4), n)
        vm = [mises(quadratic_corner_stress(X, self.T, self.T10, U[:, c], m.E, m.nu)) for c in range(nc)]
        self._read(np.stack([np.bincount(self.T.ravel(), (V[:, None]*q).ravel(), n)/np.maximum(around, 1e-30) for q in vm], axis=1))

    def _read(self, stress):
        """The peak in every load case and zone, where it lies, and whether that is at the edge of what is read: a node next to it is not read, because
        it is too close to the cut. Every zone counts twice, first without its sharp inside folds and then only these. stress: (corner nodes, cases)."""
        part, X = self.part, self.X[:len(stress)]
        nz = 1 + len(part.problem.stress.joints)
        ok, joint = part.zones(X)
        cut = np.unique(self.faces[~self.skin[self.first]])
        cut = cut[cut < len(X)]
        far = cKDTree(X[cut]).query(X, workers=-1)[0] > GAP*part.size if len(cut) else np.ones(len(X), bool)
        ok, zone, shape = ok & far, joint + 1 + nz*part.at_a_fold(X), (stress.shape[1], 2*nz)
        peaks, self.where, self.edge = np.full(shape, np.nan), np.zeros((*shape, 3)), np.zeros(shape, bool)
        for z in range(2*nz):
            q = np.where(ok & (zone == z))[0]
            if len(q):
                top = q[stress[q].argmax(axis=0)]
                peaks[:, z], self.where[:, z] = stress[q].max(axis=0), X[top]
                self.edge[:, z] = [not far[self.T[(self.T == i).any(axis=1)]].all() for i in top]
        self.peaks.append(peaks)
        return ok

    def verdicts(self):
        """{(case, zone): verdict on its peaks} for all that are read on every mesh. The second half of the zones are the sharp folds (_read)."""
        P = np.array(self.peaks)
        folds = (P.shape[2] + 1)//2
        return {(c, z): verdict(self.part, P[:, c, z].tolist(), self.where[c, z].tolist(), self.part.size/2**(len(P) - 1), self.stiff[c], self.part.fold(self.where[c, z]) if z >= folds else 0.0)
                for c in range(P.shape[1]) for z in range(P.shape[2]) if np.isfinite(P[:, c, z]).all()}


def move(part, ball, key, answered):
    """Follow the stress up: a ball around the highest value of this one, with as many meshes, and so on, until the highest value lies inside. Or until it lies where an
    earlier ball that has its highest value inside has read the stress: `answered(x)` is the verdict of that one. Returns (verdict, ball if it is a new one); None if there is none."""
    for _ in range(MOVES):
        x = ball.where[key].copy()
        if answered(x):
            return dict(answered(x)), None
        ball, meshes = Ball(part, x, RADIUS), len(ball.peaks)
        while len(ball.peaks) < meshes:
            ball.refine()
        if not np.isfinite([q[key] for q in ball.peaks]).all():
            break
        if not ball.edge[key]:
            return ball.verdicts()[key], ball
    return None, None


def look_closer(part, found, doubtful):
    """Give every place where `doubtful(key, verdict)` holds a fourth mesh, and if that is not enough a fifth.

    Each finer mesh has 8 times as many tets, so its ball has to be smaller, and the cut comes closer to the
    peak. That lowers all its readings a little, but hardly changes the step from one mesh to the next. So a
    smaller ball only adds its last step to what the larger one has read. Several zones often peak side by side.
    A ball around the hottest of them serves all whose peak lies in the inner half of the zone that it reads.

    The fifth mesh is one more in the same ball. Where the elements are so small that it would get too many tets, it comes from a still smaller ball."""
    balls, mine = [], {}                                                         # (centre, ball), and which of them has answered for a place
    tets = lambda x, radius, meshes: 8**(meshes - 1)*(np.linalg.norm(part.centre - x, axis=1) < radius*part.size).sum()
    for fifth in (False, True):
        for key in sorted([k for k, v in found.items() if doubtful(k, v)], key=lambda k: -found[k]["upper"]):
            old, x, ball = found[key]["levels"], np.array(found[key]["x"]), mine.pop(key, None)
            if not fifth:
                ball = next((b for at, b in balls if np.linalg.norm(at - x) < 0.5*(CLOSER - GAP)*part.size), None)
                if ball is None:
                    ball = Ball(part, x, CLOSER)
                    balls.append((x, ball))
                mine[key] = ball
            elif ball is None or _sharp_inside_corner(part, x):
                continue                                                         # at a sharp corner the exact stress is infinite
            elif tets(x, CLOSER, len(old) + 1) > MOST_TETS:
                if tets(x, CROWDED, len(old) + 1) > MOST_TETS:
                    continue
                ball = Ball(part, x, CROWDED)
            while len(ball.peaks) <= len(old):
                ball.refine()
            step = ball.peaks[len(old)][key] - ball.peaks[len(old) - 1][key]
            if np.isfinite(step):
                levels = old + [float(old[-1] + step)]
                found[key] = verdict(part, levels, ball.where[key].tolist(), part.size/2**(len(levels) - 1), found[key]["stiff"], found[key].get("fold", 0.0))
        balls.clear()


def unsettled(checks):
    """The checks without a bound that matter in their zone and load case: those above 60% of its highest stress that settles, or of its
    limit if that is lower. They are not held against each other. A value without a bound means nothing, and a very high one would hide the
    rest: "10,828 MPa" at a slit once hid real corners at 1,608 MPa that were still rising. Nor are they held against other load cases."""
    top, of = {}, lambda c: (c.zone, c.case)
    for key in {of(c) for c in checks}:
        mine = [c for c in checks if of(c) == key]
        top[key] = max([c.upper for c in mine if not c.growing] or [c.upper for c in mine])
    return [c for c in checks if c.growing and c.upper > MATTERS*min(top[of(c)], c.limit or np.inf)]


# ------------------------------------------------------------------ one load case
def _search(part, per_case, most, log, before=0):
    """Look for the highest stress of every zone of a part with one load case (WholePart.alone). `before`: places that other load cases have had."""
    problem, notes = part.problem, []
    X, s, cases, joints = part.X, part.size, part.cases, problem.stress.joints
    ok, joint = part.zones(X)
    if not ok.any():
        raise ProblemError(f"stress.exclude = {part.exclude:g} mm covers the whole part, so stress can be read nowhere (load case {cases[0]!r})")
    limit, share = problem.constraints.max_stress, 1 + part.stiffness_error
    top, zone = limit or 1.0, joint + 1                                      # zone 0 is the part, and every joint has one more
    limits = [part.limit_at(z - 1) or np.inf for z in range(1 + len(joints))]
    for z, j in enumerate(joints, 1):
        if not (ok & (zone == z)).any():
            notes.append(f"the limit of {j.max_stress:g} MPa near {j.region} is not checked: all of the part there is closer than stress.exclude = {part.exclude:g} mm to a "
                         "support or load, where no stress is read")
    relative = np.array([1.0] + [top/j.max_stress for j in joints])          # stress in a joint counts more: its limit is lower
    read = np.where(ok[:, None], part.stress, 0.0)
    hot = read*relative[zone][:, None]
    checks, done, covered, broken = [], [], np.zeros(len(X), bool), []
    nz = len(limits)                                                         # what a ball reads at sharp folds has the zone's number plus nz
    calm, sure = np.zeros(nz), np.zeros(nz)                                  # per zone, the highest stress that settles; or that was read where it does not
    answers, by = [], np.full((nz, len(X)), -1)                              # the verdicts of all balls with their highest value inside, and which of them holds at a node
    peak, rise, factor = 0.0, 1.0, 1.0                                       # verified so far; largest correction seen; largest where the stress settles

    def study(node, why):
        """Finer and finer meshes around one node of the whole part, until its peak is settled or ruled out."""
        nonlocal peak, rise, factor
        P = X[node]
        ball = Ball(part, P, RADIUS)
        ball.refine()
        # Two meshes can only rule a place out: as the highest stress of its zone, and as one that misses its limit. Without a bound a lower stress counts too
        if any(share*v["upper"] > (MATTERS if z >= nz else 1)*min(sure[z % nz], limits[z % nz]) for (_, z), v in ball.verdicts().items()) or _sharp_inside_corner(part, P):
            ball.refine()
        found, stuck = ball.verdicts(), set()

        def doubtful(key, v):
            """Does the stress not settle, or is its bound too vague this close to the limit?"""
            z = key[1] % nz
            here = max([calm[z]] + [share*q["upper"] for (_, y), q in found.items() if y % nz == z and not q["growing"]])
            matters = share*v["upper"] > MATTERS*min(here or np.inf, limits[z]) or not here
            return key not in stuck and (v["growing"] and matters or unclear(v, share, limits[z] if limit else here))

        inside = np.zeros(len(X), bool)                                      # what this place has an answer for
        inside[ball.seen] = inside[node] = True
        holds = {k: ball for k in found if k[1] < nz and not ball.edge[k]}
        for key in [k for k in found if k[1] < nz and ball.edge[k] and doubtful(k, found[k])]:
            def answered(x, z=key[1]):
                at = by[z, np.linalg.norm(X - x, axis=1).argmin()]
                return answers[at] if at >= 0 else None
            v, around = move(part, ball, key, answered)
            if v:
                found[key] = v
            if around:
                holds[key] = around
            else:                                                            # a closer look adds nothing: the ball that has answered has had it already,
                stuck.add(key)                                               # or nobody has seen the top, and a smaller ball would see even less
        look_closer(part, found, doubtful)
        for (c, z), its in holds.items():
            mine = its.seen[(zone[its.seen] == z) & ~part.at_a_fold(X[its.seen])]
            by[z, mine], inside[mine] = len(answers), True
            answers.append(dict(found[c, z]))
        best, settled, risen = 0.0, 0.0, 0.0
        for (c, z), v in found.items():
            z = z % nz
            v["upper"] *= share
            best = max(best, v["upper"]*relative[z])
            sure[z] = max(sure[z], v["finest"] if v["growing"] else v["upper"])
            if v["growing"]:
                risen = max(risen, v["finest"]*relative[z])
            else:
                calm[z], settled = max(calm[z], v["upper"]), max(settled, v["upper"]*relative[z])
            checks.append(Check(why=why, case=cases[c], zone=joints[z - 1].region if z else "", limit=part.limit_at(z - 1), **{k: q for k, q in v.items() if k not in ("stiff", "fold")}))
        peak, reads = max(peak, best), max(hot[inside].max(), 1e-300)
        rise = max(rise, best/reads) if best > 0.6*peak else rise
        factor = max(factor, settled/reads) if settled > 0.6*(calm*relative).max() else factor
        done.append(node)
        covered[inside] = True
        log(f"[{before + len(done):2d}] {why:14s} at ({P[0]:.0f}, {P[1]:.0f}, {P[2]:.0f}): {hot[inside].max():.0f} MPa on the whole part, "
            + (f"at most {settled:.0f}" if settled >= risen else f"{risen:.0f} and not settled") + f" after {max(len(v['levels']) for v in found.values())} meshes")

    first = []
    for c, case in enumerate(cases):
        rest = hot[:, c].copy()
        for rank in range(per_case):
            i = int(rest.argmax())
            if rest[i] <= 0:
                break
            first.append((rest[i], i, f"{case} #{rank + 1}"))
            rest[np.linalg.norm(X - X[i], axis=1) < APART*s] = 0
    for _, i, why in sorted(first, reverse=True):
        if all(np.linalg.norm(X[i] - X[j]) > 0.5*APART*s for j in done):
            study(i, why)
    fold = part.at_a_fold(X)

    def bar():
        """From which stress on a place counts, node by node: from the highest one of its zone. At a sharp inside fold a lower one counts too, because it has no bound. Once such a
        place is known in a zone, more of them change nothing."""
        known = {c.zone for c in unsettled(checks)}
        new = np.array([(joints[z - 1].region if z else "") not in known for z in range(nz)])
        return np.maximum(np.where(fold & new[zone], MATTERS*np.minimum(sure, limits)[zone], sure[zone]), 1e-9)[:, None]

    while True:                                                # could any other place still count?
        could = np.where((ok & ~covered)[:, None], np.maximum(max(factor, RISE)*read, read + JUMP*part.jump), 0.0)
        could[fold & ok & ~covered] = np.maximum(could, FOLDED*read)[fold & ok & ~covered]
        over = could/bar()
        i, c = np.unravel_index(over.argmax(), over.shape)
        if over[i, c] <= 1:
            break
        if len(done) >= most:
            where = f" near {joints[zone[i] - 1].region}" if zone[i] else ""
            notes.append(f"stopped after {most} places in load case {cases[0]!r}, so the search{where} is not complete, and its limit does not count as met. An unchecked place there reads "
                         f"{read[i, c]:.0f} MPa on the whole part, and up to about {could[i, c]:.0f} MPa are possible")
            broken = [joints[z - 1].region if z else "" for z in np.unique(zone[(over > 1).any(axis=1)])]
            break
        study(int(i), f"{cases[c]} (extra)")
    left = np.where(covered[:, None], 0.0, read)/bar()
    needed = float(1/left.max()) if left.max() > 0 else np.inf
    return SimpleNamespace(checks=checks, notes=notes, places=len(done), rise=float(rise), needed=needed, ok=ok, joint=joint, broken=broken)


# --------------------------------------------------------------------------- everything
def verify(problem, X, T, regions, exclude, size=None, per_case=3, most=150, log=print):
    """Verified stress, stiffness and limits of a finished part.

    Parameters
    ----------
    X, T : nodes and tets of the part (part.make_part, or an STL filled by geometry.fill_surface)
    regions : dict
        The named surfaces on this mesh.
    exclude : float
        mm around supports and loads where stress is not read. Use the optimizer's value:
        this is not a knob for getting a nicer number.
    per_case : int
        Hot places to start with, per load case. More are added until none is left that
        could matter in this load case, or `most` places have been checked for it.
    """
    part = WholePart(problem, X, T, regions, exclude, size)
    X, s, cases, joints = part.X, part.size, part.cases, problem.stress.joints
    log(f"whole part: {len(T)} quadratic tets of {s:.2g} mm, about {100*part.stiffness_error:.1f}% too stiff "
        f"(linear ones: {100*part.linear_error:.0f}%)")
    found, places = {}, 0
    for case in cases:
        found[case] = _search(part.alone(case), per_case, most, log, places)
        places += found[case].places
    share, top = 1 + part.stiffness_error, problem.constraints.max_stress or 1.0
    checks, notes = [], list(dict.fromkeys(n for q in found.values() for n in q.notes))
    for case, own in zip(cases, part.errors):
        for c in found[case].checks:
            c.upper *= share/(1 + own)                                       # the search takes the error of the load case, the verdict the largest of all
            checks.append(c)

    checks.sort(key=lambda c: -c.upper*(top/c.limit if c.limit else 1))
    raw, read = max(c.upper for c in checks), np.stack([q.ok for q in found.values()], axis=1)
    bad = unsettled(checks)
    for c in _apart(bad, APART*s):
        notes.append(f"the stress near {np.round(c.x, 1).tolist()} (case {c.case!r}) does not settle as the mesh gets finer: "
                     + " -> ".join(f"{q:.0f}" for q in c.levels) + " MPa. "
                     + ("The part has a sharp inside corner there, where the exact stress is infinite"
                        if _sharp_inside_corner(part, np.array(c.x)) else "So the peak is not bounded there"))
    moved = []
    for d in problem.constraints.max_displacement:
        u = average_displacement(X, regions[d.region], part.U.reshape(-1, len(cases)))
        size_ = np.abs(d.direction @ u) if d.direction is not None else np.linalg.norm(u, axis=0)
        moved.append({n: float(size_[i]) for i, n in enumerate(cases) if d.case in (None, n)})
    v = Verification(peak=raw, finest=max(max(c.levels) for c in checks), estimate=max(c.estimate for c in checks),
                     whole=float(part.stress[read].max()), bounded=not bad, checks=checks, limits=[], compliance=part.compliance,
                     displacement=moved, stiffness_error=part.stiffness_error, linear_error=part.linear_error, size=s,
                     stress={n: part.stress[:, i] for i, n in enumerate(cases)}, U=part.U, places=places, rise=max(q.rise for q in found.values()), needed=min(q.needed for q in found.values()),
                     notes=notes, forces=part.forces,
                     allowed=np.where(read, np.array([problem.constraints.max_stress or np.nan] + [j.max_stress for j in joints])[found[cases[0]].joint + 1, None], np.nan))
    v.limits = _limits(problem, v, float(part.V.sum()), share, X, T, broken={z for q in found.values() for z in q.broken})
    return v


def _limits(problem, v, volume, share, X, T, broken=()):
    """Every limit of the problem against the finished part. `broken`: the zones ("" is the part) with places that count and that nobody has looked at. Their limit is not met."""
    c, rho, rows = problem.constraints, problem.material.density, []
    if c.max_stress:
        for zone in ["", *dict.fromkeys(j.region for j in problem.stress.joints)]:
            mine = [k for k in v.checks if k.zone == zone]
            if mine:
                worst, name = max(mine, key=lambda k: k.upper), "max_stress" + (f" near {zone}" if zone else "") + " (MPa)"
                rising = [k.finest for k in unsettled(mine)]
                settled = max((k for k in mine if not k.growing), key=lambda k: k.upper, default=None)
                if rising and settled and settled.upper > max(settled.limit, *rising):
                    worst = settled                                              # a plain miss says more than a lower stress that still rises
                elif rising:
                    v.rising[name] = max(rising)
                rows.append((name, worst.upper, worst.limit, worst.upper <= worst.limit and not rising and zone not in broken))
    if c.max_volume:
        rows.append(("max_mass (g)", volume*rho, c.max_volume*rho, volume <= 1.005*c.max_volume))
    for case, limit in c.max_compliance.items():
        rows.append((f"max_compliance {case} (N mm)", v.compliance[case]*share, limit, v.compliance[case]*share <= limit))
    for d, u in zip(c.max_displacement, v.displacement):
        worst = max(u.values())*share
        rows.append((f"max_displacement {d.region} (mm)", worst, d.limit, worst <= d.limit))
    if c.max_overhang:
        area = hanging(X, boundary_faces(T)[0], [problem.manufacturing.build_direction])[0]
        rows.append(("max_overhang (mm²)", area, c.max_overhang, area <= c.max_overhang))
    return [(n, float(a), float(b), bool(k)) for n, a, b, k in rows]


def _apart(checks, distance):
    """One check per place."""
    out = []
    for c in checks:
        if all(np.linalg.norm(np.subtract(c.x, q.x)) > distance for q in out):
            out.append(c)
    return out


def _sharp_inside_corner(part, x):
    """Is there an edge near x where the surface folds inward?"""
    return part.folds is not None and part.folds.query(x)[0] < 3*part.size
