"""
Problem + mesh -> everything that stays the same while the design changes: supports,
loads, zones that stay solid, and where stress is measured.

This is also where impossible problems are caught. build_model() finds mistakes in the
setup (a part that can slide away, an empty region, a design space cut in two), and
check_targets() analyses the completely solid part once. No design can be stiffer than
that, so a limit it cannot meet is impossible, and we know it after seconds.
"""
from dataclasses import dataclass, field
from functools import cached_property

import numpy as np

from .element import iso_D_3d, precompute_3d_fast, signed_volumes, tet_B, von_mises
from .curved import inside_corners
from .loads import bearing_load, free_motions, nodal_areas, pressure_load, spread_load
from .mesh import Mesh, MeshError, boundary_faces, check_mesh, typical_size
from .problem import ABSOLUTE_ZERO, ProblemError, Zone, refuse_acceleration
from .regions import Patch, direction, select
from .solver import OnJoints, make_solver

E_MIN = 1e-9          # stiffness of empty space, relative to solid (Phase 9's 2D solver used this too)

EMPTY = "leaves empty elements under a heat flux"          # a remark of build_model. A finished part cannot have that


# --------------------------------------------------------------------- zones of elements
def shape_distance(selector, X, group=None):
    """Signed distance from points to the surface of a shape, negative inside. A list is the
    union of its shapes. `group(name)` must give the distances for a mesh group.

    One definition serves twice: the sign at an element's centre decides whether the
    optimizer may touch that element, and the zero level is the surface of the finished part."""
    if isinstance(selector, list):
        return np.minimum.reduce([shape_distance(s, X, group) for s in selector])
    (kind, a), = selector.items()
    if kind == "all_of":
        return np.maximum.reduce([shape_distance(s, X, group) for s in a])
    if kind == "group" and group:
        return group(a)
    if kind == "box":
        return _outside(np.maximum(np.asarray(a[0], float) - X, X - np.asarray(a[1], float)))
    if kind == "sphere":
        return np.linalg.norm(X - a["center"], axis=1) - a["radius"]
    if kind == "cylinder":
        axis = direction(a["axis"])
        lo, hi = a.get("range", (-np.inf, np.inf))
        d = np.full(len(X), np.inf)
        for p in a.get("centers") or []:
            p = np.asarray(p, float)
            if len(p) == 2:                             # two numbers: skip the axis coordinate
                p = np.insert(p, int(np.argmax(np.abs(axis))), 0.0)
            r = X - p
            d = np.minimum(d, np.linalg.norm(r - np.outer(r @ axis, axis), axis=1) - a["radius"])
        return _outside(np.stack([d, np.maximum(lo - X @ axis, X @ axis - hi)], axis=1))
    raise ProblemError(f"a zone of the volume cannot be chosen with {kind!r}: use group, box, sphere or cylinder")


def _outside(q):
    """Distance to a shape bounded by perpendicular surfaces, from the distance beyond each:
    inside, the nearest surface counts; outside, the ones that are passed add like a diagonal."""
    return np.linalg.norm(np.maximum(q, 0), axis=1) + np.minimum(q.max(axis=1), 0)


def inside(selector, mesh):
    """Mask of the elements whose centre lies inside a shape or belongs to a tet group."""
    def group(name):
        if name not in mesh.tet_groups:
            raise ProblemError(f"the mesh has no volume group {name!r}. It has: {', '.join(mesh.tet_groups) or 'none'}")
        d = np.ones(len(mesh.tets))
        d[mesh.tet_groups[name]] = -1.0
        return d
    return shape_distance(selector, mesh.centroids, group) <= 0


def near(region, points, distance):
    """Mask of the points within `distance` of a region's surface."""
    return np.isfinite(Patch(region.patch).closest(points, within=distance)[0])


def may_read(problem, regions, points, exclude, size):
    """Mask of the points where the stress of a finished part is read: those farther than `exclude` from every
    support and load.

    A solid layer is often as thick as that zone, so a whole surface lies right at its edge. A margin of 3% of
    the element size makes sure that all of it is read, and not every other node."""
    ok = np.ones(len(points), bool)
    for name in {s.region for s in problem.supports} | {l.region for loads in problem.load_cases.values() for l in loads}:
        ok &= ~near(regions[name], points, exclude - 0.03*size)
    return ok


def cut_mesh(mesh, keep):
    """The part of a mesh made of the elements in the mask `keep`."""
    used, inverse = np.unique(mesh.tets[keep], return_inverse=True)
    new = np.full(len(mesh.nodes), -1, dtype=np.int64)
    new[used] = np.arange(len(used))
    number = np.cumsum(keep) - 1
    return Mesh(mesh.nodes[used], inverse.reshape(-1, 4),
                {k: new[f][(new[f] >= 0).all(axis=1)] for k, f in mesh.face_groups.items()},
                {k: new[n][new[n] >= 0] for k, n in mesh.node_groups.items()},
                {k: number[t[keep[t]]] for k, t in mesh.tet_groups.items()})


# ------------------------------------------------------- supports and loads, on any mesh
def supports_and_loads(X, regions, problem, area=1.0, accelerated=False):
    """(fixed DOFs, held averages, load vectors). Used for the design mesh and again for the
    finished part, whose regions were found on a completely different mesh.

    There is one load vector per case. A ball joint holds no single DOF but the average displacement
    of its surface. Each held direction is a row c with c @ u = 0, and the force of the joint is spread
    evenly over the surface, like a load.

    For quadratic tets, pass the middle quarter of every face as the region's faces, all nodes
    as its nodes, and area=4. A uniform pressure puts a third of a face's force on each edge
    midpoint and nothing on its corners, and that is what the rule for linear faces gives for
    the middle quarter, times 4.

    An acceleration acts on the mass, and there are no elements here. Who adds it with `inertia` says so with accelerated=True, everybody else is refused: the
    verifier is frozen and does not know it."""
    if not accelerated:
        refuse_acceleration(problem, "the verifier does not know it")
    ndof = 3*len(X)
    rigid = [3*regions[s.region].nodes + k for s in problem.supports if s.joint == "rigid" for k in s.axes]
    fixed = np.unique(np.concatenate(rigid)) if rigid else np.zeros(0, dtype=np.int64)
    means = [displacement_load(X, regions[s.region], np.eye(3)[k]) for s in problem.supports if s.joint == "ball" for k in s.axes]
    on_joint = {s.region for s in problem.supports if s.joint == "ball" and len(s.axes) == 3}
    held = np.zeros(ndof, bool)
    held[fixed] = True
    F = np.zeros((ndof, len(problem.load_cases)))
    for c, (case, loads) in enumerate(problem.load_cases.items()):
        for i, l in enumerate(loads):
            r, where = regions[l.region], f"load_cases.{case}[{i}]"
            if held.reshape(-1, 3)[r.nodes].all() or l.region in on_joint and not np.any(l.moment) and not l.pressure:
                raise ProblemError(f"{where}: every node of region {l.region!r} is held by a support, so this load "
                                   "goes straight into the support and the part never feels it")
            try:
                force = l.force
                if l.spread == "bearing":
                    if not np.any(l.force):
                        raise ValueError("spread: bearing needs a force; use area or equal for a moment")
                    F[:, c] += bearing_load(X, r.faces, ndof, l.force)
                    force = np.zeros(3)
                if np.any(force) or np.any(l.moment):
                    w = None if l.spread == "equal" else nodal_areas(X, r.faces)[r.nodes]
                    F[:, c] += spread_load(X, r.nodes, ndof, force, l.moment, w)
                if l.pressure:
                    F[:, c] += area*pressure_load(X, r.faces, ndof, l.pressure)
            except ValueError as err:
                raise ProblemError(f"{where}: {err}") from err
    return fixed, np.reshape(means, (-1, ndof)), F


def inertia(problem, X, T):
    """The load of the mass on every node, (3 nodes, load cases): minus density times acceleration in every point of the part, for linear (4 columns) or quadratic tets (10).

    The part is accelerated, and in its own frame its mass pulls the other way. The mean of the shape functions is 1/4 for a linear tet. For a quadratic one with straight
    edges it is -1/20 at a corner and 1/5 at the middle of an edge. LEARNING.md, section 36."""
    share = np.full(4, 1/4) if T.shape[1] == 4 else np.r_[np.full(4, -1/20), np.full(6, 1/5)]
    a = np.array([problem.acceleration.get(c, np.zeros(3)) for c in problem.load_cases])           # m/s^2; g times m/s^2 is mN
    mass = np.bincount(T.ravel(), np.outer(np.abs(signed_volumes(X, T[:, :4])), share).ravel(), len(X))*problem.material.density
    return -np.einsum("i,ck->ikc", mass/1000, a).reshape(3*len(X), len(a))


# -------------------------------------------------------------------------------- the model
@dataclass
class Model:
    """A problem on its mesh, ready to be solved: everything that stays the same while the optimizer changes the density."""
    problem: object
    mesh: Mesh
    regions: dict                 # name -> Region
    KE: np.ndarray
    V: np.ndarray
    edof: np.ndarray
    fixed: np.ndarray             # DOF numbers
    means: np.ndarray             # (held directions of ball joints, ndof): means @ u = 0
    cases: list                   # names of the load cases
    F: np.ndarray                 # (ndof, number of cases)
    keep: np.ndarray              # mask: elements that stay solid
    exclude: float                # mm around supports and loads where stress is not measured
    measured: np.ndarray          # elements where stress is measured
    weight: np.ndarray            # for those: global limit / limit that applies there
    kappa: np.ndarray = None      # (cases, measured): coarse -> verified stress correction
    zones: list = field(default_factory=list)          # the solid zones, with their final thickness
    notes: list = field(default_factory=list)

    @property
    def nodes(self):
        return self.mesh.nodes

    @property
    def tets(self):
        return self.mesh.tets

    @property
    def ndof(self):
        return 3*len(self.mesh.nodes)

    @cached_property
    def solver(self):
        def make(fixed):
            return make_solver(self.KE, self.edof, self.ndof, fixed, self.nodes, self.problem.settings.solver)
        return OnJoints(make, self.nodes, self.fixed, self.means) if len(self.means) else make(self.fixed)

    @cached_property
    def warmth(self):
        """The heat of the problem file for any density (coupled.Warmth), or None."""
        from .coupled import of_model
        return of_model(self) if self.problem.heat else None

    @property
    def hot(self):
        """Mask of the load cases in which the part has its heat."""
        return np.array([bool(self.problem.heat) and n in self.problem.heat.hot for n in self.cases])

    @cached_property
    def stress(self):
        from .stress import StressMeasure
        s, m, S = self.problem.settings, self.problem.material, self.measured
        return StressMeasure(tet_B(self.nodes, self.tets[S]), iso_D_3d(m.E, m.nu), self.edof[S], self.ndof,
                             q=s.relaxation, P=s.p_norm)


def build_model(problem, mesh):
    """Set the problem up on a mesh. Raises ProblemError, MeshError or RegionError, each
    with a sentence that says what is wrong and what to do about it."""
    notes = []
    gone = np.zeros(len(mesh.tets), bool)
    for i, z in enumerate(problem.void):
        if z.selector is None:
            raise ProblemError(f"void[{i}]: a void zone needs a mesh group or a shape, not a surface region")
        mask = inside(z.selector, mesh)
        if not mask.any():
            raise ProblemError(f"void[{i}]: no elements lie in this zone")
        gone |= mask
    if gone.any():                         # space without elements can never get material
        mesh = cut_mesh(mesh, ~gone)
    try:
        notes += check_mesh(mesh)
    except MeshError as err:
        raise MeshError(f"{err}" + (" This happens after the void zones are cut out." if gone.any() else "")) from err

    KE, V, edof, tets = precompute_3d_fast(mesh.nodes, mesh.tets, problem.material.E, problem.material.nu)
    mesh.tets = tets
    X, centre, h = mesh.nodes, mesh.centroids, mesh.size
    faces, _ = boundary_faces(tets)
    regions = {name: select(name, s, mesh, faces) for name, s in problem.regions.items()}

    fixed, means, F = supports_and_loads(X, regions, problem, accelerated=True)
    F += inertia(problem, X, tets)
    loose = free_motions(X, fixed, means)
    if loose:
        raise ProblemError(f"the part is not held, it can still move: {', '.join(loose)}. "
                           "Fix more directions or more regions")

    # solid zones
    limit = problem.constraints.max_stress
    exclude = problem.stress.exclude or 2*h
    layer = max(problem.manufacturing.min_wall or 0.0, 2*h, exclude if limit else 0.0)
    keep, chosen, zones = np.zeros(len(tets), bool), set(), []
    for i, z in enumerate(problem.keep):
        if z.region:
            chosen.add(z.region)
            if z.thickness == 0:
                continue
            z = Zone(z.region, z.thickness or layer)
            mask = near(regions[z.region], centre, z.thickness)
        else:
            mask = inside(z.selector, mesh)
        if not mask.any():
            raise ProblemError(f"keep[{i}]: no elements lie in this zone (elements are about {h:.2g} mm)")
        keep |= mask
        zones.append(z)
    # Loads need a surface on the finished part, and so do ball joints, whose force is spread over their
    # surface. Rigid supports need material too when stress is limited: stress is not measured next to them, so
    # the optimizer would empty that zone (a plate was left 8% solid at its clamp, hiding 39 MPa against a limit of 14).
    loaded = {s.region: "the force of a ball joint" for s in problem.supports if s.joint == "ball"}
    loaded |= {l.region: "a load" for loads in problem.load_cases.values() for l in loads}
    # Heat that comes through a surface has no density in it (coupled.py). Behind an empty surface it would still warm or cool the part.
    # A given temperature has no such trouble, but the finished part must still have the surface that it is cooled by.
    warm = {}
    for s in problem.heat.surfaces if problem.heat else []:
        what = "a given temperature" if s.temperature is not None else "a heat flux" if s.flux is not None else "a fluid"
        warm[s.region] = "a fluid" if "a fluid" in (what, warm.get(s.region)) else what                    # a region may be listed twice
    owner = _elements_behind(tets, regions)
    for name in dict.fromkeys([*loaded, *(s.region for s in problem.supports if limit), *warm]):
        if keep[owner[name]].all():
            continue
        if name in chosen:
            if name in warm and name not in loaded:
                if warm[name] == "a fluid":
                    raise ProblemError(f"keep around {name!r}: a fluid touches this surface, so the elements behind it cannot be empty. The optimizer would go on being "
                                       f"cooled or heated by a surface that is not there. Make its solid layer thicker than one element (about {h:.2g} mm)")
                if warm[name] == "a heat flux":
                    notes.append(f"keep around {name!r} {EMPTY}. Their heat still counts, as if a thin skin caught it. That is the plate "
                                 "of the textbooks, which makes heat everywhere, and not a part with a heated surface")
            elif name in loaded:
                raise ProblemError(f"keep around {name!r}: its solid layer is thinner than one element (about {h:.2g} mm), "
                                   f"but {loaded[name]} needs material to act on. Make it thicker")
            continue
        only_warm = name in warm and name not in loaded
        thick = max(problem.manufacturing.min_wall or 0.0, 2*h) if only_warm else layer                  # stress is read right up to a warm surface
        keep |= near(regions[name], centre, thick)
        zones.append(Zone(name, thick))
        why = (f"{warm[name] if only_warm else loaded[name]} needs a surface to act on" if only_warm or name in loaded else
               "stress is not measured that close to a support, and the optimizer would hide high stress there")
        notes.append(f"added a solid layer of {thick:.2g} mm behind {name!r}, because {why}. To choose the thickness, add it "
                     f"to keep: {{around: {name}, thickness: ...}}"
                     + ("" if name in loaded or only_warm and warm[name] != "a given temperature" else "; 0 leaves it out" if only_warm else
                        "; 0 leaves it out, and stress is then measured right up to the support"))
    if keep.all():
        raise ProblemError("the solid zones fill the whole design space, so there is nothing left to optimize")

    # where stress means something (see problem.StressRule)
    skip = np.zeros(len(tets), bool)
    for name in {s.region for s in problem.supports} | set(loaded):
        skip |= near(regions[name], centre, exclude)
        edge = typical_size(mesh.volumes[owner[name]])
        if limit and exclude < 1.5*edge:
            notes.append(f"stress is measured from {exclude:g} mm off {name!r}, but elements there are {edge:.2g} mm: the "
                         "artificial peak at a rigid edge reaches 1 to 2 elements. Refine there or raise stress.exclude")
    out = 100*mesh.volumes[skip].sum()/mesh.volumes.sum()
    if limit and out > 33:
        notes.append(f"stress.exclude = {exclude:g} mm leaves out {out:.0f}% of the design space when the finished part is checked: everything that "
                     f"close to a support or a load. Usually 2 or 3 elements ({2*h:.2g} to {3*h:.2g} mm) are enough")
    if limit:
        note = _corner_note(mesh, [regions[n] for n in {s.region for s in problem.supports} | set(loaded)], exclude)
        notes += [note] if note else []
        skip &= keep                       # ignore stress only where the material cannot be removed
    measured = np.where(~skip)[0]
    if len(measured) == 0:
        raise ProblemError(f"stress.exclude = {exclude:g} mm covers the whole part, so stress is measured nowhere")
    weight = np.ones(len(measured))
    for j in problem.stress.joints:
        if limit is None:
            raise ProblemError("stress.joints needs constraints.max_stress as well")
        close = near(regions[j.region], centre[measured], j.within)
        weight[close] = np.maximum(weight[close], limit/j.max_stress)
    return Model(problem, mesh, regions, KE, V, edof, fixed, means, list(problem.load_cases), F, keep, exclude,
                 measured, weight, zones=zones, notes=notes)


def _corner_note(mesh, joints, exclude):
    """A sentence about the sharp inside corners of the design space, or None. Those where stress is
    not read anyway, next to supports and loads, do not count."""
    X, F = mesh.nodes, boundary_faces(mesh.tets)[0]
    a, b = X[inside_corners(X, F)].transpose(1, 0, 2)
    seen = np.ones(len(a), bool)
    for r in joints:
        seen &= ~near(r, 0.5*(a + b), exclude) if len(a) else seen
    if not seen.any():
        return None
    a, b = a[seen], b[seen]
    at = np.round(0.5*(a + b)[np.linalg.norm(a - b, axis=1).argmax()], 1).tolist()
    return (f"the design space has sharp inside corners, {np.linalg.norm(a - b, axis=1).sum():.0f} mm of them in all, one near {at}. If "
            "material stays there, its exact stress is infinite, and no design can meet a stress limit. Round them in the geometry file")


def _elements_behind(tets, regions):
    """The tets that own the surface triangles of each region."""
    faces, owner = boundary_faces(tets)
    row = {tuple(f): t for f, t in zip(np.sort(faces, axis=1).tolist(), owner.tolist())}
    return {name: np.unique([row[tuple(f)] for f in np.sort(r.faces, axis=1).tolist()]) for name, r in regions.items()}


# --------------------------------------------------------------------- the solid part
@dataclass
class Solid:
    """The completely solid design space, analysed once."""
    U: np.ndarray
    compliance: dict              # load case -> N mm
    peak: dict                    # load case -> MPa (element values, where stress is measured)
    displacement: list            # one per constraint: {case: mm}
    volume: float                 # mm^3
    notes: list = field(default_factory=list)
    temperature: float = None     # degrees C, the highest one; None without heat


def displacement_load(X, region, axis):
    """The vector L for which L @ u is the average displacement of a region along `axis`.

    A unit force spread over the region does work equal to that average, so L is the unit
    force itself. The same vector is the right-hand side of the adjoint solve."""
    return spread_load(X, region.nodes, 3*len(X), axis, weights=nodal_areas(X, region.faces)[region.nodes])


def average_displacement(X, region, U):
    """Average displacement vector of a region for every load case, shape (3, cases)."""
    return np.stack([displacement_load(X, region, e) @ U for e in np.eye(3)])


def check_targets(model):
    """Analyse the solid part and refuse limits that no design can meet.

    In a hot load case the solid part proves less: with less material a part can be cooler and softer, and so less stressed by its own heat. What it misses there
    is only a warning."""
    from .coupled import fields
    p, c, notes = model.problem, model.problem.constraints, []
    total, kept = model.V.sum(), model.V[model.keep].sum()
    rho = p.material.density
    budget = min([v for v in (c.max_volume, c.volume_fraction and c.volume_fraction*total) if v] or [np.inf])
    if budget < kept:
        raise ProblemError(f"the material limit is {budget:.0f} mm^3 = {budget*rho:.3g} g, but the solid zones alone take "
                           f"{kept:.0f} mm^3 = {kept*rho:.3g} g. Raise the limit or make the keep zones thinner")
    if np.isfinite(budget) and budget > total:
        notes.append(f"the material limit ({budget*rho:.3g} g) is more than the whole design space ({total*rho:.3g} g), so it does nothing")

    U, _, T = fields(model, np.ones(len(model.V)))
    hot = dict(zip(model.cases, model.hot))

    def missed(text, case, why="", refuse=True):
        """A limit that the solid part does not meet."""
        if hot[case]:
            notes.append(text + ". The part is hot in this case, and less material can be cooler and softer, so this is only a warning")
        elif refuse:
            raise ProblemError(text + why)
        else:
            notes.append(text + ". A rounder shape there may still meet it, so this is only a warning")

    if len(model.means):
        load, push = np.linalg.norm(model.F.reshape(-1, 3, len(model.cases)), axis=1).sum(axis=0), model.solver.forces
        if T is not None:                                                          # the last column belongs to the heat alone
            push = push[:, :-1] + model.hot*push[:, -1:]
            load = np.where(load > 0, load, np.maximum(np.abs(push).max(axis=0), 1e-300))
        carried, owner = np.abs(push/load).max(axis=1), [s.region for s in p.supports if s.joint == "ball" for _ in s.axes]
        for name in dict.fromkeys(owner):
            if max(q for q, n in zip(carried, owner) if n == name) < 0.01:
                notes.append(f"the ball joint {name!r} carries almost nothing in any load case, so nothing will connect it to the rest of the "
                             "part. Is a load case missing, or does a load act at a slightly different place?")
    compliance = {n: float(model.F[:, i] @ U[:, i]) for i, n in enumerate(model.cases)}
    for case, limit in c.max_compliance.items():
        if compliance[case] > limit:
            missed(f"max_compliance for {case!r} is {limit:g} N mm, but even the completely solid part has "
                   f"{compliance[case]:.4g}", case, ". Nothing that fits in this space can be stiffer")
    moved = []
    for d in c.max_displacement:
        u = average_displacement(model.nodes, model.regions[d.region], U)
        size = np.abs(d.direction @ u) if d.direction is not None else np.linalg.norm(u, axis=0)
        moved.append({n: float(size[i]) for i, n in enumerate(model.cases) if d.case in (None, n)})
        for worst in sorted(moved[-1], key=moved[-1].get, reverse=True):
            if moved[-1][worst] > d.limit:
                missed(f"max_displacement of {d.region!r} is {d.limit:g} mm, but even the completely solid part moves "
                       f"{moved[-1][worst]:.4g} mm in case {worst!r}", worst)
    peak = {}
    for i, n in enumerate(model.cases):
        s = model.weight*von_mises(model.nodes, model.tets[model.measured], U[:, i], p.material.E, p.material.nu)
        peak[n] = float(s.max())
        if c.max_stress and peak[n] > c.max_stress:
            over = model.V[model.measured][s > c.max_stress].sum()/model.V[model.measured].sum()
            at = np.round(model.mesh.centroids[model.measured[s.argmax()]], 1).tolist()
            text = (f"max_stress is {c.max_stress:g} MPa, but the completely solid part reaches {peak[n]:.4g} MPa in case {n!r} "
                    f"at {at}, and {100*over:.2g}% of it is above the limit")
            missed(text, n, ". The loads are too high for this space and material", over > 0.01)
    return Solid(U, compliance, peak, moved, float(total), notes, None if T is None else _too_hot(model, T, notes))


def _too_hot(model, T, notes):
    """The highest temperature of the solid part, in degrees C. Refuses a limit that no design can meet.

    With only one given temperature T_0 there is a proof. Q.(T - T_0), the heat that comes in times how warm it is where it comes in, only grows when any element
    conducts less. So no design has a lower average there than the solid part, and its hottest place is at least as hot. The hottest place itself has no such
    proof: a design can lead the heat of one place around another."""
    w, limit = model.warmth, model.problem.constraints.max_temperature
    top = float(w.zero + T.max())
    if w.zero + T.min() < ABSOLUTE_ZERO:
        raise ProblemError(f"the completely solid part gets {w.zero + T.min():.4g} °C cold near {np.round(model.nodes[T.argmin()], 1).tolist()}, which is below absolute zero. The heat block "
                           "takes out more heat than can come in")
    if limit is not None and top > limit:
        text = (f"max_temperature is {limit:g} °C, but the completely solid part reaches {top:.4g} °C near "
                f"{np.round(model.nodes[T.argmax()], 1).tolist()}")
        least = w.zero + w.heat @ T/w.heat.sum() if len(set(model.problem.heat.given)) == 1 and (w.heat >= 0).all() else -np.inf
        if least > limit:
            raise ProblemError(text + f", and {least:.4g} °C on average where the heat comes in. No design that fits in this space is cooler there")
        notes.append(text + ". A design that leads the heat of one place around another may still meet it, so this is only a warning")
    return top
