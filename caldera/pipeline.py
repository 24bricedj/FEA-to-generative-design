"""
The whole way in one call: problem file -> results folder.

    check       can any design meet these limits? (seconds)
    optimize    the lightest or stiffest design on the design mesh
    part        that design as one clean, closed solid
    verify      its true peak stress and stiffness
    learn       where a limit is missed, tell the optimizer by how much, and go again
    strengthen  if only a little is missing, or that is still not enough, keep the best layout and add material where it is needed
    stop        if the stress has no bound at a sharp inside corner of the drawing: no design can win there, so name it
    report      the STL, and everything that can be said about it

The optimizer needs hundreds of solutions, so its elements are 1 to 3 mm. They read stress too
low, and by a different amount in every corner. Making the limit stricter by the worst of these
errors would cost weight all over the part. So the verifier measures the error at the hot
places, and the optimizer gets a stricter limit only there. (Phase 10's compute_kappa_spots.py
did this by hand, for one part.)
"""
import hashlib
import json
import re
import shutil
import time
from dataclasses import asdict, dataclass, field, replace
from datetime import datetime
from functools import partial
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree

from . import __version__, heat_check, store
from .coupled import fields
from .curved import inside_corners
from .frames import Frames
from .geometry import load_geometry
from .heat import heat_solid_part
from .heat_check import MORE, HeatCheck, check_heat
from .mesh import MeshError, boundary_faces
from .model import EMPTY, build_model, check_targets
from .optimize import NO_GRADIENT, fingerprint, given, optimize
from .overhang import STEEP, hanging, islands, least_support
from .part import LOOK, PartError, adopt, hollows, make_part, part_size, read_stl, straight_through, thin_cad_wall, wanted_gap, write_stl
from .pits import fill_pits
from .problem import ProblemError, load_problem, refuse_acceleration
from .regions import RegionError, as_written
from .solver import SolveError, installed_memory_gb
from .surface import Repair
from .verify import GB_PER_MILLION, RULES, unsettled, verify

KNOWN = (ProblemError, MeshError, RegionError, PartError, SolveError)       # errors that explain themselves
COARSER = 1.6             # preview: element sizes times this, so a quarter of the elements
SPARE = 0.99              # aim this far below a limit that was missed, once more with every round, or the last one misses it by a hair
AIM = 0.97                # and this far when a layout is kept and only gets more material: the same design, made and verified twice, differs by 2 to 3%
NEAR = 1.10               # a stress that is less than this too high is not worth another optimization


@dataclass
class Result:
    """What `run` returns: the best round's part, its verification, and how it got there."""
    problem: object
    model: object
    design: object
    part: object
    checked: object                    # Verification; None for a preview
    rounds: list                       # one dict per round
    histories: list                    # what the optimizer logged in each round
    ok: bool                           # every limit is met and every printing check passes
    folder: Path
    preview: bool
    seconds: float
    notes: list = field(default_factory=list)


class Log:
    """Prints lines and keeps them in a file, with the time since the start. If the last run in that file was
    interrupted, this one goes on where it stopped, and so does the time."""

    def __init__(self, path, show=print):
        path = Path(path)
        lines = re.findall(r"^ *([\d.]+) s  (.*)$", path.read_text(encoding="utf-8"), re.M) if path.exists() else []
        ended = not lines or "Results in" in lines[-1][1] or lines[-1][1].startswith("stopped: ")
        self.show, self.start = show, time.time() - (0 if ended else float(lines[-1][0]))
        self.file = open(path, "a", encoding="utf-8")
        self.file.write(f"\n===== {datetime.now():%Y-%m-%d %H:%M}, caldera {__version__}\n")

    def __call__(self, text=""):
        self.show(text)
        self.file.write(f"{time.time() - self.start:8.1f} s  {text}\n")
        self.file.flush()


# ------------------------------------------------------------- learning from verified numbers
@dataclass
class Lessons:
    """How far the optimizer's own numbers are off."""
    known: np.ndarray                  # (cases, measured) true / computed stress where it was checked, else nan
    usual: np.ndarray                  # (cases,) what to expect everywhere else
    compliance: dict = field(default_factory=dict)       # load case -> factor on its limit
    displacement: dict = field(default_factory=dict)     # number of the limit -> factor on it
    volume: float = 1.0
    overhang: float = 1.0
    temperature: float = 1.0           # factor on how much warmer than the coldest given temperature the part may get

    @classmethod
    def none(cls, model):
        return cls(np.full((len(model.cases), len(model.measured)), np.nan), np.ones(len(model.cases)))

    @property
    def kappa(self):
        return np.where(np.isnan(self.known), self.usual[:, None], self.known)


def computed_stress(model, design):
    """What the optimizer itself computes for its design, with its heat: (cases, measured), scaled to the global limit."""
    U, rho = fields(model, design.rho_b)[0], np.maximum(design.rho_b[model.measured], 1e-6)
    return np.stack([model.stress.evaluate(rho, U[:, i], model.weight)[1] for i in range(len(model.cases))])


def hot_spots(X, checked, spacing, least=0.5):
    """Where the whole-part solution comes near a limit: [(place, load case, share of the limit)],
    the hottest node in every cube of size `spacing`."""
    out = []
    for (case, stress), allowed in zip(checked.stress.items(), np.transpose(checked.allowed)):
        share = stress/allowed
        j = np.where(share > least)[0]
        j = j[np.argsort(-share[j])]
        _, first = np.unique(np.floor(X[j]/spacing).astype(int), axis=0, return_index=True)
        out += [(X[n], case, float(share[n])) for n in j[first]]
    return out


def telling(checks, meshes=3):
    """The checks that say how much a finer mesh adds. Places far below their limit do not, nor do those
    checked on two meshes only: their bound is rough. (With heat there are only two, see heat_check. The value there is the finest reading plus the last step.)"""
    return [k for k in checks if k.limit and k.upper > 0.6*k.limit and len(k.levels) >= meshes]


def refining_adds(checks):
    """How much higher the true stress is than that of the whole-part model, typically."""
    return max(1.0, float(np.median([k.upper/k.levels[0] for k in checks]))) if checks else 1.0


def learn(model, design, checks, old, compliance=None, displacement=None, volume=None, overhang=None, whole=(), spare=SPARE, temperature=None, ease=False):
    """Compare one design with its finished part, and add what that teaches to `old`.

    Stress: near every checked place, true stress / computed stress, clipped to 1 to 2 and never
    taken back (taking it back lets the design jump to and fro between two layouts). Places far
    below the limit teach nothing, nor do those checked on two meshes only: their bound is rough.

    The verifier only checks where the peak could be. An inside corner that is not the worst one
    yet has the same kind of error, and would be the worst one in the next round. So the whole
    part's own solution counts as well, at all its `hot_spots`, times what refining typically
    adds at the checked places. Everywhere else the median of the load case is assumed.

    Corners get sharper while the optimizer reacts to their correction. So a place that had one
    and is still over its limit gets what was missing twice.

    Compliance, displacement, volume, overhang: computed / true, as a factor on the limit.

    Temperature: the same for how much warmer than the coldest given temperature the part gets. But grey elements conduct with rho^3, less than they weigh, so a design is up
    to a third warmer than the part that is made of it, and its limit costs more material than it has to. `ease` allows a factor above 1. It is only set after a part that met every
    limit: an eased limit gives another layout, and what is known about the stress of the last one does not fit there."""
    c = model.problem.constraints
    new = Lessons(old.known.copy(), old.usual.copy(), dict(old.compliance), dict(old.displacement), old.volume, old.overhang, old.temperature)
    hot = telling(checks, 2 if model.problem.heat else 3)
    if c.max_stress and hot:
        s, reach = computed_stress(model, design), 1.5*model.mesh.size
        solid = np.where(design.rho_b[model.measured] > 0.5)[0]
        tree = cKDTree(model.mesh.centroids[model.measured[solid]])
        ratios = [[] for _ in model.cases]
        adds = refining_adds(hot)
        for x, case, share in [(k.x, k.case, k.upper/k.limit) for k in hot] + [(x, case, adds*share) for x, case, share in whole]:
            i, here = model.cases.index(case), solid[tree.query_ball_point(x, reach)]
            if len(here) == 0:
                d, j = tree.query(x)
                if d > 2*reach:
                    continue
                here = solid[[j]]
            true = share*c.max_stress                                 # a joint has its own limit, so shares of it count
            r = true/spare/s[i, here].max()
            had = np.nan_to_num(old.known[i, here], nan=0.0).max()
            if share > 1 and 0 < had < r:                             # corrected before, and still over the limit
                r *= r/had
            r = round(float(np.clip(r, 1, 2)), 6)                     # rounded, so that a run that goes on finds its later rounds
            new.known[i, here] = np.fmax(new.known[i, here], r)
            ratios[i].append(r)
        new.usual = np.array([max(np.median(r), 1.0) if r else u for r, u in zip(ratios, old.usual)])
    for case in c.max_compliance if compliance else ():
        own, true = design.info["compliance"][case], compliance[case]
        if own <= 0 or true <= 0:                                     # a warm part may have no load, or be pushed back against it
            continue
        f = min(1.0, own/true)*spare
        new.compliance[case] = min(f, old.compliance.get(case, 1.0))
    for j, moved in enumerate(displacement or []):
        f = min(1.0, min(design.info["displacement"][j][case]/u for case, u in moved.items() if u > 0))*spare
        new.displacement[j] = min(f, old.displacement.get(j, 1.0))
    if volume and (c.max_volume or c.volume_fraction):
        new.volume = min(old.volume, design.info["volume"]/volume)
    if overhang and c.max_overhang:
        new.overhang = min(old.overhang, design.info["overhang"]/overhang*spare)
    if temperature is not None and c.max_temperature is not None:
        zero = model.problem.heat.zero
        ratio = (design.info["temperature"] - zero)/max(temperature - zero, 1e-9)
        new.temperature = float(np.clip(ratio*SPARE, 0.5, 2.0)) if ease else min(old.temperature, float(np.clip(ratio*spare, 0.5, 2.0)))
    return new


@dataclass
class Try:
    """One round: what the optimizer knew, what it made, and what the verifier says."""
    design: object
    part: object
    checked: object
    lessons: Lessons
    row: dict
    printable: bool = True


def correct(model, tries, left):
    """What to do about a missed limit when `left` more rounds are allowed: (Lessons, rho to start from,
    None) to optimize again, or (Lessons, None, what `stronger` returns).

    What the last part taught is local, so the next layout can be a different one: a small hole closes,
    a new corner appears, and there is something new to learn. So the layout is kept, and only gets more
    material, in the last two rounds, and as soon as nothing is wrong but a stress that is less than 10%
    too high. (Unless more material cannot help.)"""
    last = tries[-1]
    hot = all(name.startswith("max_stress") for name, _, _, met in last.checked.limits if not met)
    more = stronger(model, tries) if left <= 2 or hot and last.row["over"] < NEAR - 1 else None
    if more:
        return last.lessons, None, more
    return *next_try(model, tries), None


def next_try(model, tries):
    """What the next optimization should know, and the design it starts from: (Lessons, rho)."""
    t, v = tries[-1], tries[-1].checked
    hanging_over = next((found for name, found, _, met in v.limits if name.startswith("max_overhang") and not met), None)
    warm = next((found for name, found, _, _ in v.limits if name.startswith("max_temperature")), None)
    lessons = learn(model, t.design, v.checks, t.lessons, v.compliance, v.displacement, t.part.checks["volume"], hanging_over,
                    whole=hot_spots(t.part.nodes, v, model.mesh.size), spare=SPARE**len(tries), temperature=warm, ease=t.row["ok"])
    return lessons, t.design.rho


def wasted(model, last):
    """Is this part cooler than it has to be, although the limit on the temperature cost material? That is so when the design used up what it was allowed, and its
    part stays more than 5% of the allowed rise below the limit. (Grey elements conduct too little, see learn.)"""
    found = next((value for name, value, _, _ in last.checked.limits if name.startswith("max_temperature")), None)
    if found is None:
        return False
    zero = model.problem.heat.zero
    allowed = model.problem.constraints.max_temperature - zero
    return found - zero < 0.95*allowed and last.design.info["temperature"] - zero > 0.97*allowed*last.lessons.temperature


def stronger(model, tries):
    """The best layout so far with more material where its part missed a limit: (design, what was done, in
    words), or None if more material is no cure for what it missed, or none is left.

    Another optimization moves material and makes new corners, and whether those hold is a gamble: an
    engine mount went from 1% over its limit to 4% over. The same layout with a little more is predictable.

    Stress is too high at single places, and only they get more (see repair).

    Compliance and displacement belong to the whole part, so there all its members get thicker. The surface
    of a part is drawn so that it encloses the volume of its design (surface.design_field), so asking for
    more volume moves the whole surface outward. The stiffness of a member with the cross-section A goes
    with A in tension and with A^1.5 to A^2 in bending; the exponent used here is 1.25.

    With heat it is always None. A thicker wall leads more heat away and carries more, but it also holds more of the growth back, so nobody can say what
    it does to the stress. The optimizer has the gradient of both."""
    if model.problem.heat:
        return None
    best, c = best_of(tries), model.problem.constraints
    best = [t for t in tries if np.array_equal(t.design.nodal, best.design.nodal)][-1]       # with everything that was added since
    d, own, free = best.design, best.design.info["volume"], best.design.info["volume"] - model.V[model.keep].sum()
    missed = {name: value/limit for name, value, limit, met in best.checked.limits if not met}
    if any(name.startswith(("max_mass", "max_overhang")) for name in missed):
        return None
    most = min([v for v in (c.max_volume, c.volume_fraction and c.volume_fraction*model.V.sum()) if v] or [np.inf])
    room = most/max(1.0, best.part.checks["volume"]/own) - own           # closed gaps and thickened walls come on top
    if room < 1e-3*free:
        return None
    soft = [ratio for name, ratio in missed.items() if not name.startswith("max_stress")]
    share = min((max(soft)/AIM - 1)/1.25, room/free) if soft else 0.0
    fix = repair(model, best.part, best.checked, d.repairs) if len(soft) < len(missed) else None
    did = [f"{100*share:.1f}% more material everywhere"] if share > 1e-3 else []
    if fix:
        places = lambda n: f"{n} place" + "s"*(n != 1)
        did += [f"{what} at {places(int(n))}" for what, n in (("a larger radius", (fix.radius > 0).sum()), ("a thicker wall", (fix.added > 0).sum())) if n]
    if not did:
        return None
    volume = own + share*free
    d = replace(d, info={**d.info, "volume": volume, "mass": volume*model.problem.material.density}, history=[], repairs=[*d.repairs, *([fix] if fix else [])])
    return d, " and ".join(did)


def aim(model):
    """The share of a stress limit that a repaired place should end up at."""
    return min(AIM, 1 - model.problem.constraints.margin)


def repair(model, part, checked, before=()):
    """More material where a finished part is too hot: a surface.Repair, or None if no place is.

    Too hot is a checked place whose bound lies above `aim` times its limit, or that has no bound, and any
    other place where the whole part's own solution does, with what refining typically adds (see learn).

    What helps depends on the place. In a hollow it is a larger radius. Measured on an engine mount, the
    stress went with the radius to the power of -0.2 to -0.4, much as handbooks have it for the fillet of a
    stepped shaft. So the radius gets need^5 times as large, and at least 1.5 times. Anywhere else the wall is
    too thin, and also in a hollow that is wide compared with it: 9.4 mm radius in a wall of 3.6 mm was the
    worst place of a suspension upright, and there is no notch in that. The stress goes with 1/thickness in
    tension and faster in bending. (Growing outward at a sharper hollow made things worse, because it
    takes away from the radius.)

    The side of a round hole is a hollow too, but no larger ball fits in there: filling until one does would
    plug the hole. So the radius stays below 0.4 of the way across the opening, and where that leaves no
    room for a quarter more, the wall gets thicker. A hole smaller than two elements is plugged, though. The
    optimizer cannot have meant it: it is a dip of the density just below one half. (The ball gets twice the
    width of the hole. A small one reaches into it from both sides and leaves a thin skin, or nothing.)

    Both a radius and a thicker wall go to a hollow that belongs to the geometry file, because only its
    designer can fill it, and to a place that was filled before and is still too hot.

    A wall grows by one element size at most. A peak without a bound says little about how much is needed.
    And a wall that was made thicker before and is still too hot gets twice as much as this rule says, then four times:
    at a free edge the thickness behind the spot is not what counts.

    before : the repairs that this part has already had."""
    size, hot, goal = model.mesh.size, telling(checked.checks), aim(model)
    adds = refining_adds(hot)
    rising = unsettled(checked.checks)
    spots = [(k.x, max(k.upper/k.limit, goal)) for k in checked.checks if k.limit and (k.upper > goal*k.limit or any(k is q for q in rising))]
    spots += [(x, adds*share) for x, _, share in hot_spots(part.nodes, checked, size, least=goal/adds)]
    if not spots:
        return None
    spots = sorted(spots, key=lambda s: -s[1])
    P, need = np.array([x for x, _ in spots], float), np.array([share for _, share in spots])/goal
    X, F = part.vertices, part.triangles
    tree = cKDTree(X[F].mean(axis=1))
    near = [tree.query_ball_point(x, 0.5*size) or [tree.query(x)[1]] for x in P]
    wall, air = (np.minimum(straight_through(X, F, air=outside), 1e6) for outside in (False, True))        # inf where nothing is in the way
    wall, across, narrow = (np.array([np.quantile(way[i], q) for i in near]) for way, q in ((wall, 0.5), (air, 0.5), (air, 0.1)))
    wall = np.minimum(wall, 3*size)                                                # beyond that it is no wall
    r = np.maximum(hollows(X, F, P, 0.7*size), 0.5*(wanted_gap(model.problem) or 0))
    small = narrow < 2*size
    most = np.minimum(np.where(small, np.inf, 0.4*across), 4.5*size)
    hollow = r < np.minimum.reduce([1.5*wall, 3*size*np.ones(len(P)), most/1.25])
    radius = np.where(hollow, np.minimum(np.maximum(r*np.clip(need**5, 1.5, 3), np.where(small, 2*narrow, 0)), most), 0)
    had = lambda x, q, what: np.linalg.norm(q.places[what > 0] - x, axis=1).min(initial=np.inf) < q.reach[0]
    filled = np.array([any(had(x, q, q.radius) for q in before) for x in P])
    times = np.array([sum(had(x, q, q.added) for q in before) for x in P])
    drawn = np.array([part.own[i].mean() > 0.25 for i in near])
    added = np.where(hollow & ~filled & ~drawn, 0, np.minimum(wall*np.maximum(need - 1, 0.03)*2.0**times, size))
    keep = []
    for k in range(len(P)):                                                    # a hotter place of the same kind next to it covers this one
        if all(hollow[i] != hollow[k] or np.linalg.norm(P[i] - P[k]) > size for i in keep):
            keep.append(k)
    return Repair(P[keep].round(3), radius[keep].round(3), added[keep].round(4), (1.5*size, 4.5*size))


def taught(model, lessons):
    """The model as the optimizer should see it: with the margin, and with the lessons applied. The problem's
    own limits stay what they are: the finished part is judged by those.

    The limits near joints are in model.weight, relative to max_stress, so the margin covers them too."""
    c = model.problem.constraints
    tight = replace(c, max_stress=c.max_stress and c.max_stress*(1 - c.margin), margin=0.0,
                    max_compliance={k: v*lessons.compliance.get(k, 1.0) for k, v in c.max_compliance.items()},
                    max_displacement=[replace(d, limit=d.limit*lessons.displacement.get(j, 1.0)) for j, d in enumerate(c.max_displacement)],
                    max_volume=c.max_volume and c.max_volume*lessons.volume, volume_fraction=c.volume_fraction and c.volume_fraction*lessons.volume,
                    max_overhang=c.max_overhang and c.max_overhang*lessons.overhang)
    if c.max_temperature is not None:
        heat = model.problem.heat                                                  # no design can be colder than the warmest surface that is held
        tight.max_temperature = max([heat.zero + (c.max_temperature - heat.zero)*lessons.temperature, *heat.held])
    new = replace(model, problem=replace(model.problem, constraints=tight), kappa=lessons.kappa if c.max_stress else None)
    new.__dict__.update({k: model.__dict__[k] for k in ("solver", "stress", "warmth") if k in model.__dict__})        # the mesh is the same
    return new


# ------------------------------------------------------------------------- judging a part
def may_go(problem):
    """The surfaces that a finished part need not have in full: they are only cooled, and `keep` says thickness 0, so the optimizer chose how much of them it uses."""
    if not problem.heat:
        return set()
    needed = {l.region for loads in problem.load_cases.values() for l in loads} | {q.region for q in (*problem.supports, *problem.constraints.max_displacement)}
    needed |= {s.region for s in problem.heat.surfaces if s.temperature is None}
    return {z.region for z in problem.keep if z.region and z.thickness == 0} & {s.region for s in problem.heat.surfaces} - needed


def printable(checks, min_wall=None, min_gap=None, free=()):
    """[(question, answer, passed)] for everything that has to be true of a part before it is printed. free: surfaces that may be incomplete, see may_go."""
    c, mm = checks, lambda v, what: f"{v:.2f} mm" if v is not None else f"no {what} found"
    rows = [("closed surface", "yes" if c["watertight"] else "no: it has open edges", bool(c["watertight"])),
            ("one piece", "yes" if c["bodies"] == 1 else f"no: {c['bodies']} separate bodies", c["bodies"] == 1),
            ("no closed cavities", f"{c['cavities']} found", c["cavities"] == 0),
            ("no triangles without area", f"{c['degenerate']} found", c["degenerate"] == 0),
            ("support and load surfaces complete", ", ".join(f"{k} {100*v:.1f}%" for k, v in c["regions"].items()),
             all(v > 0.98 for k, v in c["regions"].items() if k not in free))]
    if min_wall:
        rows.append((f"walls at least {min_wall:g} mm", "thinnest " + mm(c["thinnest_wall"], "wall") if c["thinnest_wall"] is not None
                     else f"none below {LOOK*min_wall:g} mm", c["thinnest_wall"] is None or c["thinnest_wall"] >= min_wall))
    if min_gap:
        rows.append((f"holes and gaps at least {min_gap:g} mm", "narrowest " + mm(c["narrowest_gap"], "gap") if c["narrowest_gap"] is not None
                     else f"none below {LOOK*min_gap:g} mm", c["narrowest_gap"] is None or c["narrowest_gap"] >= min_gap))
    return rows


def better(old, new):
    """Is round `new` better than round `old`? Meeting the limits comes first, then the objective;
    among rounds that miss them, the smaller miss wins."""
    if old["ok"] != new["ok"]:
        return new["ok"]
    return new["objective"] < old["objective"] if new["ok"] else new["over"] < old["over"]


def best_of(tries):
    best = tries[0]
    for t in tries:
        if best.row["ok"] and t.row["ok"] and best.printable != t.printable:        # with heat the loop can go on after a part that meets every limit
            best = t if t.printable else best
        else:
            best = t if better(best.row, t.row) else best
    return best


def drawn_corners(model, checked):
    """The sharp inside corners of the geometry file that decide the verdict on a part: [(the hottest check there, the edge)], the worst first.
    An edge is the points along it, (k, 3).

    The exact stress at such a corner is infinite. If the part has material there, no change of the design can meet a stress limit, and only
    the designer of the geometry can help. So a place counts if its stress does not settle and matters for the verdict (verify.unsettled)."""
    X = model.mesh.nodes
    edges = inside_corners(X, boundary_faces(model.mesh.tets)[0])
    found, a, way = [], X[edges[:, 0]], X[edges[:, 1]] - X[edges[:, 0]]
    for c in sorted(unsettled(checked.checks), key=lambda c: -c.finest/(c.limit or 1)) if len(edges) else ():
        along = np.clip(np.einsum("ij,ij->i", c.x - a, way)/np.einsum("ij,ij->i", way, way), 0, 1)
        off = np.linalg.norm(a + along[:, None]*way - c.x, axis=1)
        k = int(off.argmin())
        if off[k] < 1.5*checked.size and not any(k in pieces for _, pieces, _ in found):
            found.append((c, *_whole_edge(X, edges, k)))
    return [(c, X[line]) for c, _, line in found]


def _whole_edge(X, edges, k, bend=50.0):
    """The edge that its piece k belongs to: (its pieces, its nodes in order). It ends where it turns by more than `bend` degrees or meets
    nothing. The first node is the last one too if it is closed."""
    at = {}
    for i, pair in enumerate(edges.tolist()):
        for n in pair:
            at.setdefault(n, []).append((i, pair[0] if pair[1] == n else pair[1]))
    pieces, line = {k}, edges[k].tolist()
    for _ in range(2):                                                         # on from one end, then from the other
        while line[0] != line[-1]:
            here, d = X[line[-1]], X[line[-1]] - X[line[-2]]
            ahead = [(float(d @ (X[n] - here))/np.linalg.norm(d)/np.linalg.norm(X[n] - here), i, n) for i, n in at[line[-1]] if i not in pieces]
            straight, i, n = max(ahead, default=(-1.0, 0, 0))
            if straight < np.cos(np.radians(bend)):
                break
            pieces.add(i)
            line.append(n)
        line.reverse()
    return pieces, line


def round_them(model, corners):
    """What `drawn_corners` found, as a sentence that tells the designer which edges to round."""
    names, X = [], model.mesh.nodes
    rest = np.linalg.norm(np.diff(X[inside_corners(X, boundary_faces(model.mesh.tets)[0])], axis=1), axis=2).sum()
    for c, line in corners:
        long, point = np.linalg.norm(np.diff(line, axis=0), axis=1).sum(), lambda x: str(np.round(np.asarray(x, float), 1).tolist())
        rest -= long
        where = f"the closed edge around {point(line[:-1].mean(axis=0))}" if np.array_equal(line[0], line[-1]) else f"the edge from {point(line[0])} to {point(line[-1])}"
        names.append(f"{where}, {long:.3g} mm long (load case {c.case!r}: " + " -> ".join(f"{q:.0f}" for q in c.levels) + " MPa on finer and finer meshes"
                     + (f", limit {c.limit:g}" if c.limit else "") + ")")
    many = len(names) > 1
    return (f"{'sharp inside corners' if many else 'a sharp inside corner'} of the drawing {'decide' if many else 'decides'} the result. The exact stress there is infinite, so no design "
            f"can meet a stress limit. Round in {model.problem.geometry.file.name}, with a radius of at least {np.ceil(3*model.mesh.size)/2:g} mm (1.5 elements): " + "; ".join(names)
            + (f". The drawing has {rest:.0f} mm more of such corners. They did not decide this time" if rest > 0.5 else "") + ". Then run it again")


def used(heat, name, value, limit):
    """Which share of a limit is used. A temperature counts from the coldest one that is given (Heat.zero)."""
    zero = heat.zero if heat and name.startswith("max_temperature") else 0.0
    return (value - zero)/(limit - zero)


def verdict(value, limit, met, rising=False, name=""):
    """In words, whether a limit is met. rising: the stress does not settle on finer meshes. Then nobody knows where
    it ends, and by how much it misses its limit cannot be said."""
    missed = lambda: f"missed by {value - limit:.3g} °C" if name.startswith("max_temperature") else f"missed by {100*(value/limit - 1):.1f}%"
    return "met" if met else "not bounded" if rising or value <= limit else missed()


def _row(number, model, design, part, checked, kept=""):
    """One line for the table of rounds. kept: if this is the layout of an earlier round, what was added to it."""
    share = partial(used, model.problem.heat)
    over, says = max([(max(share(name, value, limit) - 1, 0.001), verdict(value, limit, met, name in checked.rising, name)) for name, value, limit, met in checked.limits if not met],
                     default=(0.0, "met"))
    mass = model.problem.objective == "mass"
    return dict(round=number, kept=kept, iterations=len(design.history), design_mass=design.info["mass"], mass=part.mass, peak=checked.peak, rising=max(checked.rising.values(), default=None),
                ok=not over, over=over, verdict=says, objective=part.mass if mass else float(np.mean(list(checked.compliance.values()))),
                worst=max(((n, v, l) for n, v, l, _ in checked.limits), key=lambda q: share(*q), default=None))


# --------------------------------------------------------------------------- everything
def run(source, out=None, preview=False, rounds=4, log=print, design=None, frames=False):
    """Take a problem file all the way to a verified part.

    Parameters
    ----------
    source : path
        The problem file (see problem.py).
    out : path, optional
        Results folder. Default: results/<name of the problem file>.
    preview : bool
        A coarse answer in a fraction of the time. Nothing about it is verified.
    rounds : int
        How many corrections may follow when the verifier finds a limit missed. The last two of them do not
        optimize again, they only add material to the best part (see correct).
    design : path, optional
        A density that exists already (.npy, see optimize.given). Its part is made, verified, and gets more
        material where it is too hot. Nothing is optimized.
    frames : bool
        Save every step of the optimizer in <out>/frames/round1 and so on (frames.py). The part stays the same.

    A run that was interrupted goes on where it stopped when it is started again. If a round after the first one
    breaks off, because its design is not connected for example, the best part so far is strengthened and delivered.
    """
    from . import report                    # needed at the end, but read now: a long run must not trip over a newer file
    problem = load_problem(source)
    if design and not Path(design).is_file():
        raise ProblemError(f"there is no density file {design}")
    out = Path(out) if out else Path("results")/(problem.source.stem + ("-preview" if preview else ""))
    (out/"work").mkdir(parents=True, exist_ok=True)
    say = Log(out/"log.txt", log)
    try:
        result = _run(problem, out, preview, rounds, say, design, frames)
        _deliver(result, report, say)
        return result
    except KNOWN as err:
        say(f"stopped: {err}")
        raise
    finally:
        say.file.close()


def check(source, log=print):
    """Everything that can be found out before the optimization. Raises an error that explains
    itself if the problem is incomplete or impossible."""
    problem = load_problem(source)
    model, notes = _begin(problem, 1.0, log)
    if problem.heat:
        _show_heat(model, log)
    return model, notes


def _without_heat(problem):
    """Refuse a problem with heat. To leave it out without a word would be the worst answer."""
    if problem.heat:
        raise ProblemError("the problem file has a heat block, and the verifier does not know heat. `caldera run` checks the parts that it designs on two meshes with their heat, and does "
                           "not call them verified. To judge this part by its loads alone, take the heat block and the states of the load cases out of the file")
    refuse_acceleration(problem, "the verifier does not know it")
    return problem


def _show_heat(model, say):
    """What the heat block does to the completely solid design space."""
    r, heat = heat_solid_part(model), model.problem.heat
    say("heat, with the design space completely solid:")
    for s, q in zip(heat.surfaces, r.field.flow):
        what = (f"held at {s.temperature:.4g} °C" if s.temperature is not None else f"a flux of {s.flux/10:.4g} W/cm^2" if s.flux is not None
                else f"convection, {1e3*s.convection:.4g} W/(m^2 K) and a fluid of {s.fluid:.4g} °C")
        say(f"  {s.region}: {what}, {abs(q)/1e3:.4g} W flow {'in' if q > 0 else 'out'}")
    T = r.field.T
    say(f"  temperatures from {T.min():.4g} to {T.max():.4g} °C, hottest near {as_written(np.round(model.nodes[T.argmax()], 1))}")
    say(f"  peak stress, with no thermal stress at {heat.reference:.4g} °C: heat alone {r.alone:.3g}"
        + (", with the loads: " + ", ".join(f"{k} {v:.3g}" for k, v in r.peak.items()) if r.peak else "") + " MPa")
    say("note: the verifier does not know heat. `caldera run` checks the finished part on two meshes instead, and does not call it verified")


def _begin(problem, coarsen, say):
    say(f"{problem.name}: reading {Path(problem.geometry.file).name}")
    model = build_model(problem, load_geometry(problem.geometry, problem.regions, coarsen))
    supports, X = {s.region: "ball joint" if s.joint == "ball" else "support" for s in problem.supports}, model.nodes
    warm = {s.region for s in problem.heat.surfaces} if problem.heat else ()
    for name, r in model.regions.items():
        used = ([supports[name]] if name in supports else []) + (["heat"] if name in warm else []) + [f"load in {c}" for c, ls in problem.load_cases.items() if name in {l.region for l in ls}]
        at = [as_written(np.round(p, 1)) for p in r.pieces(X)]
        where = f"{r.area(X):.4g} mm^2 around {at[0]}" if len(at) == 1 else (
            f"{len(at)} surfaces, {r.area(X):.4g} mm^2 in all, at {', '.join(at[:-1][:7])}{' ...' if len(at) > 8 else ''} and {at[-1]}")
        say(f"  {name}: {where}: " + (", ".join(used) or "not used"))
    state = {n: "hot, " if is_hot else "cold, " for n, is_hot in zip(model.cases, model.hot)} if problem.heat else {}
    for name, F in zip(model.cases, model.F.T.reshape(len(model.cases), -1, 3)):
        total = lambda f, unit: "[" + ", ".join(f"{round(v/unit, 2) + 0.0:.6g}" for v in f.sum(axis=0)) + "]"
        say(f"  {name}: {state.get(name, '')}force {total(F, 1)} N, moment about the origin {total(np.cross(X, F), 1000)} N m")
    solid = check_targets(model)
    say(f"{len(model.tets)} elements of about {model.mesh.size:.2g} mm, {len(model.cases)} load cases. Completely solid: "
        f"{solid.volume*problem.material.density:.4g} g, of which {100*model.V[model.keep].sum()/solid.volume:.0f}% must stay; peak stress "
        + ", ".join(f"{k} {v:.3g}" + (" (hot)" if state.get(k) == "hot, " else "") for k, v in solid.peak.items()) + " MPa")
    notes, thin = [*model.notes, *solid.notes], thin_cad_wall(model)
    if thin:
        notes.append(f"the geometry file has a wall of {thin[0]:.2f} mm near {np.round(thin[1], 1).tolist()}, thinner than min_wall = "
                     f"{problem.manufacturing.min_wall:g} mm. The optimizer cannot thicken it, only a change of that file can")
    c = problem.constraints
    if problem.heat and not any(model.hot) and c.max_temperature is None:
        notes.append("no load case is hot and nothing limits the temperature, so the heat block changes nothing. It only keeps the part from being verified: take it out")
    if c.margin:
        limits = [(c.max_stress, "")] + [(j.max_stress, f" near {j.region}") for j in problem.stress.joints]
        notes.append(f"margin of {100*c.margin:g}%: the design aims at " + " and ".join(f"{top*(1 - c.margin):.4g} of {top:.4g} MPa{where}" for top, where in limits)
                     + ". The finished part is judged by the full limits")
    large = coarsen == 1 and too_large_to_check(model)
    if large:
        notes.append(large)
    for n in notes:
        say("note: " + n)
    return model, notes


def too_large_to_check(model):
    """A note if the finished part will probably not fit into this computer's memory when its stress is checked, else None.
    The verifier refuses such a part, but only after the optimization, hours later. How much of the design space will be
    left is a guess (13 to 16% in the three examples), and so is the number of elements, to about 30%: with triangles
    small enough for every hollow (part.FLAT), a mean element had 0.039 to 0.057 size^3 in those examples."""
    c, V, size, have = model.problem.constraints, model.V.sum(), part_size(model), installed_memory_gb()
    share = min([v for v in (c.volume_fraction, c.max_volume and c.max_volume/V) if v] or [0.15])
    million = lambda s: share*V/(0.05*s**3)/1e6
    each = GB_PER_MILLION*(MORE if model.problem.heat else 1)                      # with heat there is a second mesh (heat_check)
    need = each*million(size)
    if need < 0.75*have:
        return None
    larger = size*(need/(0.5*have))**(1/3)
    digit = 10**(np.floor(np.log10(larger)) - 1)
    larger, most = np.ceil(larger/digit)*digit, 2*max(model.problem.manufacturing.min_wall or np.inf, 0.5*model.mesh.size)
    return (f"the finished part will have elements of {size:.2g} mm, about {million(size):.2g} million of them. Checking its stress then takes about "
            f"{need:.2g} GB of memory, and this computer has {have:.2g}. "
            + (f"With settings.part_mesh_size: {larger:.3g} it would take about {each*million(larger):.2g} GB" if larger <= most else "Choose a larger mesh_size"))


def _run(problem, out, preview, rounds, say, density=None, frames=False):
    refuse_acceleration(problem, NO_GRADIENT)
    model, notes = _begin(problem, COARSER if preview else 1.0, say)
    if not preview and any(EMPTY in n for n in model.notes):
        raise ProblemError("a heat flux acts on a surface whose solid layer may be empty, see the note above. A finished part only takes up heat where it has a surface, so it would be judged with "
                           "less heat than the file says. Give this surface a solid layer. `caldera preview` shows the layout without one")
    lessons, tries, histories, start, more, corners = Lessons.none(model), [], [], None, None, []
    if density:
        more = given(model, np.load(density)), ""
    for k in range(1 if preview else rounds + 1):
        m = taught(model, lessons)
        key, file = _key(m), out/"work"/f"result{k}.npz"
        if more:
            key += " stronger " + _variant(more[0])
        try:
            design, part, checked = _round(k, model, m, start, more, preview, file, key, say, Frames(out/"frames"/f"round{k + 1}", m) if frames else None)
        except KNOWN as err:
            if not tries:
                raise
            say(f"round {k + 1} broke off: {err}")                      # the parts that are there already are worth more than an error
            notes.append(f"round {k + 1} broke off: {err}")
            histories.append([])
            if k == rounds or density:
                break
            if more:                                                       # adding material went wrong, so another layout has to do it
                (lessons, start), more = next_try(model, tries), None
                continue
            more = stronger(model, tries)
            if more:
                continue
            break
        histories.append(design.history)
        if preview:
            break
        tries.append(Try(design, part, checked, lessons, _row(k + 1, model, design, part, checked, kept=more[1] if more else ""), _printable(problem, part)))
        say(f"round {k + 1}: {part.mass:.4g} g, " + "; ".join(
            f"{n} {checked.rising[n]:.4g} and rising, limit {l:.4g}" if n in checked.rising else f"{n} {v:.4g} of {l:.4g}{'' if ok else ', ' + verdict(v, l, ok, name=n)}"
            for n, v, l, ok in checked.limits))
        if tries[-1].row["ok"]:
            if k == rounds or density or not wasted(model, tries[-1]):
                break
            say("every limit is met, but the part is cooler than it has to be: the grey elements of its design conduct less than they weigh. Once more, with what the part taught")
            lessons, start = next_try(model, tries)
            continue
        corners = drawn_corners(model, best_of(tries).checked)
        if corners:
            notes.append(f"stopped after round {k + 1}: " + round_them(model, corners))
            say(notes[-1])
            break
        if k == rounds:
            break
        if density:
            more = stronger(model, tries)
            if not more:
                break
        else:
            lessons, start, more = correct(model, tries, left=rounds - k)
    if tries:
        best = best_of(tries)
        design, part, checked = best.design, best.part, best.checked
        if not best.row["ok"] and not corners:
            notes.append(f"no design met every limit after {len(tries)} rounds. This is the closest one, from round {best.row['round']}")
    notes += [n for n in [*design.notes, *part.notes, *(checked.notes if checked else [])] if n not in notes]
    ok = bool(tries and best.row["ok"] and _printable(problem, part))
    return Result(problem, model, design, part, checked, [t.row for t in tries], histories, ok, out, preview, time.time() - say.start, notes)


def _round(k, model, m, start, more, preview, file, key, say, frames=None):
    """One round: a design, its part, and what the verifier says about it. What is in the results folder already is not done again.

    m: the model as the optimizer should see it (taught). more: (design, what was added to it), if this round does not optimize."""
    problem = model.problem
    judge, today = (check_heat, heat_check.RULES) if problem.heat else (verify, RULES)
    design, part, checked, *rules = store.load(file, key) or (None, None, None)
    known = design.info.get("compliance") if design is not None else None
    if known is not None and set(known) != set(model.cases):                  # the load cases have other names now, and a saved round knows only the old ones
        design = part = checked = None
    if checked and rules != [today]:
        say(f"round {k + 1} was judged by an older {'check' if problem.heat else 'verifier'}, so its part is judged again")
        checked = None
    if part is not None:
        say(f"round {k + 1}: " + ("already done" if checked or preview else "the part is there, only its verification is missing")
            + ", taken from the results folder" + (", so nothing is recorded. For a recording, use a new folder" if frames else ""))
    else:
        if more:
            design, added = more
            say(f"round {k + 1}: " + (f"keeping the best layout so far, with {added}" if added else f"{design.reason}, {design.info['mass']:.4g} g"))
        else:
            say(f"round {k + 1}: optimizing" + (" again, with what the last part taught" if k else ""))
            design = optimize(m, start=start, beta_start=problem.settings.beta_max if k else 1.0, checkpoint=file.with_name(f"optimize{k}.npz"),
                              quick=preview, log=say, frames=frames)
            say(f"{design.reason}. Making the part")
        part = make_part(model, design)
        say(f"part: {part.mass:.4g} g (design {design.info['mass']:.4g} g), {len(part.triangles)} triangles")
        store.save(file, key, (design, part, None))
    if checked is None and not preview:
        checked = judge(problem, part.nodes, part.tets, part.regions, model.exclude, log=say)
        store.save(file, key, (design, part, checked, today))
    return design, part, checked


def verify_stl(source, stl, out=None, log=print):
    """Judge a part that was made elsewhere: the loads, supports and limits come from the problem
    file, the shape from an STL in the same coordinates."""
    from . import report
    problem = _without_heat(load_problem(source))
    out = Path(out) if out else Path("results")/(Path(stl).stem + "-verified")
    out.mkdir(parents=True, exist_ok=True)
    say = Log(out/"log.txt", log)
    try:
        say(f"{Path(stl).name}, judged by {problem.source.name}")
        model = build_model(problem, load_geometry(problem.geometry, problem.regions))
        part = adopt(model, *read_stl(stl))
        say(f"part: {part.mass:.4g} g, {len(part.triangles)} triangles")
        checked = verify(problem, part.nodes, part.tets, part.regions, model.exclude, log=say)
        ok = all(met for *_, met in checked.limits) and _printable(problem, part)
        result = Result(problem, model, None, part, checked, [], [], ok, out, False, time.time() - say.start, [*part.notes, *checked.notes])
        _deliver(result, report, say)
        return result
    except KNOWN as err:
        say(f"stopped: {err}")
        raise
    finally:
        say.file.close()


def fill(source, stl, out=None, log=print):
    """The finishing step before printing, by itself and never part of `run`: fill the flat pits of a finished part (pits.fill_pits), write filled.stl and fill.json.
    A part without pits is copied, byte for byte. Nothing is judged here: a filled part is another part, so `verify_stl` has to look at it."""
    problem = load_problem(source)
    out = Path(out) if out else Path("results")/(Path(stl).stem + "-filled")
    model = build_model(problem, load_geometry(problem.geometry, problem.regions))
    old = adopt(model, *read_stl(stl))
    new, places = fill_pits(model, old)
    out.mkdir(parents=True, exist_ok=True)
    if new is old:
        shutil.copyfile(stl, out/"filled.stl")
    else:
        write_stl(out/"filled.stl", new.vertices, new.triangles)
    left = [p for p in places if not p["filled"]]
    log(f"{Path(stl).name}: " + (f"{len(places)} flat pit{'s'*(len(places) != 1)}" if places else "no flat pits, so the file is copied as it is"))
    for p in places:
        log(f"  {as_written(p['x'])}: a cone of {p['cone']:.1f} degrees, " + (f"filled with {p['added']:.3g} mm^3, up to {p['raised']:.2g} mm thick, {p['left']:.1f} degrees left" if p["filled"]
            else "NOT filled: it cannot be cured without moving a drawn face, a hole or a sharp edge"))
    if new is not old:
        log(f"mass {old.mass:.5g} g before, {new.mass:.5g} g after. This is another part now, and it is not checked: caldera verify {out/'filled.stl'} {source}")
    (out/"fill.json").write_text(json.dumps(_plain(dict(stl=Path(stl).name, problem_file=problem.source.name, mass_before_g=old.mass, mass_after_g=new.mass, places=places)), indent=1), encoding="utf-8")
    return new, places, not left


def _printable(problem, part):
    return all(fine for *_, fine in printable(part.checks, problem.manufacturing.min_wall, wanted_gap(problem), may_go(problem)))


def _key(model):
    """Which problem a saved round belongs to: the optimizer's, and what the later steps use."""
    p = model.problem
    what = (fingerprint(model), p.manufacturing, p.stress, model.zones, __version__)
    if p.settings.part_mesh_size:                                                  # left out if it is not set, so older rounds are still found
        what += (p.settings.part_mesh_size,)
    return hashlib.sha256(repr(what).encode()).hexdigest()[:16]


def _variant(design):
    """Which layout this is, and what was added to it."""
    added = [a for q in design.repairs for a in (q.places, q.radius, q.added, np.array(q.reach))]
    return hashlib.sha256(b"".join([design.nodal.tobytes(), f"{design.info['volume']:.6g}".encode()] + [a.tobytes() for a in added])).hexdigest()[:16]


# ------------------------------------------------------------------------------ the output
def _deliver(r, report, say):
    write_stl(r.folder/"part.stl", r.part.vertices, r.part.triangles)
    if r.checked:
        write_fields(r.folder/"part.vtu", r.part, r.checked)
    (r.folder/"summary.json").write_text(json.dumps(summary(r), indent=1), encoding="utf-8")
    report.write_report(r, r.folder/"report.html")
    verdict = "preview only, nothing verified" if r.preview else "every limit is met" if r.ok else "NOT every check passes, see the report"
    if r.problem.heat and not r.preview:
        verdict += ". Checked on two meshes, not verified: the verifier does not know heat"
    say(f"{r.part.mass:.4g} g, {verdict}. Results in {r.folder}")


def write_fields(path, part, checked):
    """The finished part with its stress and displacement in every load case, for ParaView."""
    import pyvista as pv
    g = pv.UnstructuredGrid({pv.CellType.TETRA: part.tets}, part.nodes)
    for i, (case, s) in enumerate(checked.stress.items()):
        g.point_data[f"stress {case} (MPa)"] = s.astype(np.float32)
        g.point_data[f"displacement {case} (mm)"] = checked.U[:, :, i].astype(np.float32)
    if isinstance(checked, HeatCheck):
        g.point_data["temperature (°C)"] = checked.temperatures.astype(np.float32)
    g.save(str(path))


def summary(r):
    """The result as plain numbers, for other programs."""
    p, v, man = r.problem, r.checked, r.problem.manufacturing
    best, least = least_support(r.part.vertices, r.part.triangles)
    support = dict(flatter_than=STEEP, least_mm2=least, least_along=best, build_direction=man.build_direction,
                   area_mm2=None if man.build_direction is None else hanging(r.part.vertices, r.part.triangles, [man.build_direction])[0],
                   starts_in_air=islands(r.part.nodes, r.part.tets, best if man.build_direction is None else man.build_direction))
    out = dict(name=p.name, caldera=__version__, created=datetime.now().isoformat(timespec="seconds"), problem_file=p.source.name, ok=r.ok,
               preview=r.preview, verified=v is not None and not p.heat, mass_g=r.part.mass, volume_mm3=r.part.checks["volume"],
               design_space_g=float(r.model.V.sum()*p.material.density), seconds=round(r.seconds, 1),
               printing=[dict(check=a, found=b, ok=bool(c)) for a, b, c in printable(r.part.checks, man.min_wall, wanted_gap(p), may_go(p))],
               support=support, part=r.part.checks, rounds=r.rounds, notes=r.notes)
    if v:
        out.update(peak_stress=dict(at_most=v.peak, computed=v.finest, extrapolated=None if p.heat else v.estimate, whole_part=v.whole, bounded=v.bounded,
                                    places=v.places, rise=v.rise, needed=v.needed if np.isfinite(v.needed) else None, checks=[asdict(c) for c in v.checks]),
                   limits=[dict(name=n, value=a, limit=b, met=c) for n, a, b, c in v.limits], compliance=v.compliance,
                   displacement=v.displacement, stiffness_error=None if p.heat else v.stiffness_error, joint_forces=v.forces)
    else:
        out["coarse_estimate"] = dict(peak_stress=r.design.info["peak"], compliance=r.design.info["compliance"],
                                      displacement=r.design.info["displacement"])
        if p.heat:
            out["coarse_estimate"]["highest_temperature"] = r.design.info["temperature"]
    if v and p.heat:
        out["heat"] = dict(meshes=2, note="checked on two meshes, not verified: the verifier does not know heat", last_step_counts=v.often, watts_in={k: q/1e3 for k, q in v.flow.items()},
                           highest_temperature=dict(at_most=v.highest, readings=v.hottest, where=v.where))
    return _plain(out)


def _plain(x):
    """NumPy numbers and NaN are not JSON."""
    if isinstance(x, dict):
        return {str(k): _plain(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [_plain(v) for v in x]
    if isinstance(x, np.ndarray):
        return _plain(x.tolist())
    x = x.item() if isinstance(x, np.generic) else x
    return None if isinstance(x, float) and not np.isfinite(x) else x
