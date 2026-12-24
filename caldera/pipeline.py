"""
The whole way in one call: problem file -> results folder.

    check       can any design meet these limits? (seconds)
    optimize    the lightest or stiffest design on the design mesh
    part        that design as one clean, closed solid
    verify      its true peak stress and stiffness
    learn       where a limit is missed, tell the optimizer by how much, and go again
    thicken     if that is still not enough, keep the best layout, make its members a little thicker and its corners rounder
    report      the STL, and everything that can be said about it

The optimizer needs hundreds of solutions, so its elements are 1 to 3 mm. They read stress too
low, and by a different amount in every corner. Making the limit stricter by the worst of these
errors would cost weight all over the part. So the verifier measures the error at the hot
places, and the optimizer gets a stricter limit only there. (Phase 10's compute_kappa_spots.py
did this by hand, for one part.)
"""
import hashlib
import json
import time
from dataclasses import asdict, dataclass, field, replace
from datetime import datetime
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree

from . import __version__, store
from .geometry import load_geometry
from .mesh import MeshError
from .model import E_MIN, build_model, check_targets
from .optimize import fingerprint, optimize
from .overhang import STEEP, hanging, islands, least_support
from .part import LOOK, PartError, adopt, make_part, read_stl, thin_cad_wall, wanted_gap, write_stl
from .problem import ProblemError, load_problem
from .regions import RegionError
from .solver import SolveError
from .verify import verify

KNOWN = (ProblemError, MeshError, RegionError, PartError, SolveError)       # errors that explain themselves
COARSER = 1.6             # preview: element sizes times this, so a quarter of the elements
SPARE = 0.99              # aim this far below a limit that was missed, once more with every round, or the last one misses it by a hair
ROUNDER = 1.6             # in the last rounds, gaps this much wider than min_gap are closed: larger radii in inside corners, lower peaks
AIM = 0.97                # and this far when a part is only made thicker: the same design, made and verified twice, differs by 2 to 3%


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
    """Prints lines and keeps them in a file, with the time since the start."""

    def __init__(self, path, show=print):
        self.show, self.start = show, time.time()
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

    @classmethod
    def none(cls, model):
        return cls(np.full((len(model.cases), len(model.measured)), np.nan), np.ones(len(model.cases)))

    @property
    def kappa(self):
        return np.where(np.isnan(self.known), self.usual[:, None], self.known)


def computed_stress(model, design):
    """What the optimizer itself computes for its design: (cases, measured), scaled to the global limit."""
    s = model.problem.settings
    model.solver.factor(E_MIN + (1 - E_MIN)*design.rho_b**s.penalty)
    U = model.solver.solve(model.F)
    rho = np.maximum(design.rho_b[model.measured], 1e-6)
    return np.stack([model.stress.evaluate(rho, U[:, i], model.weight)[1] for i in range(len(model.cases))])


def hot_spots(X, checked, spacing, least=0.5):
    """Where the whole-part solution comes near a limit: [(place, load case, share of the limit)],
    the hottest node in every cube of size `spacing`."""
    out = []
    for case, stress in checked.stress.items():
        share = stress/checked.allowed
        j = np.where(share > least)[0]
        j = j[np.argsort(-share[j])]
        _, first = np.unique(np.floor(X[j]/spacing).astype(int), axis=0, return_index=True)
        out += [(X[n], case, float(share[n])) for n in j[first]]
    return out


def learn(model, design, checks, old, compliance=None, displacement=None, volume=None, overhang=None, whole=(), spare=SPARE):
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

    Compliance, displacement, volume, overhang: computed / true, as a factor on the limit."""
    c = model.problem.constraints
    new = Lessons(old.known.copy(), old.usual.copy(), dict(old.compliance), dict(old.displacement), old.volume, old.overhang)
    hot = [k for k in checks if k.limit and k.upper > 0.6*k.limit and len(k.levels) > 2]
    if c.max_stress and hot:
        s, reach = computed_stress(model, design), 1.5*model.mesh.size
        solid = np.where(design.rho_b[model.measured] > 0.5)[0]
        tree = cKDTree(model.mesh.centroids[model.measured[solid]])
        ratios = [[] for _ in model.cases]
        adds = max(1.0, np.median([k.upper/k.levels[0] for k in hot]))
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
        f = min(1.0, design.info["compliance"][case]/compliance[case])*spare
        new.compliance[case] = min(f, old.compliance.get(case, 1.0))
    for j, moved in enumerate(displacement or []):
        f = min(1.0, min(design.info["displacement"][j][case]/u for case, u in moved.items() if u > 0))*spare
        new.displacement[j] = min(f, old.displacement.get(j, 1.0))
    if volume and (c.max_volume or c.volume_fraction):
        new.volume = min(old.volume, design.info["volume"]/volume)
    if overhang and c.max_overhang:
        new.overhang = min(old.overhang, design.info["overhang"]/overhang*spare)
    return new


@dataclass
class Try:
    """One round: what the optimizer knew, what it made, and what the verifier says."""
    design: object
    part: object
    checked: object
    lessons: Lessons
    row: dict


def correct(model, tries, left):
    """What to do about a missed limit when `left` more rounds are allowed: (Lessons, rho to start from,
    None) to optimize again, or (Lessons, None, what thicker returns).

    What the last part taught is local, so the next layout can be a different one: a small hole closes,
    a new corner appears, and there is something new to learn. The last two rounds therefore keep the best
    layout so far and only make it thicker, unless that cannot help."""
    more = thicker(model, tries) if left <= 2 else None
    if more:
        return tries[-1].lessons, None, more
    return *next_try(model, tries), None


def next_try(model, tries):
    """What the next optimization should know, and the design it starts from: (Lessons, rho)."""
    t, v = tries[-1], tries[-1].checked
    hanging_over = next((found for name, found, _, met in v.limits if name.startswith("max_overhang") and not met), None)
    lessons = learn(model, t.design, v.checks, t.lessons, v.compliance, v.displacement, t.part.checks["volume"], hanging_over,
                    whole=hot_spots(t.part.nodes, v, model.mesh.size), spare=SPARE**len(tries))
    return lessons, t.design.rho


def thicker(model, tries):
    """The best layout so far with more material everywhere and rounder inside corners: (design, share that
    was added, gaps to close), or None if more material is no cure for what it missed, or the limit on
    material leaves no room.

    Another optimization moves material and makes new corners, and whether those hold is a gamble: an
    engine mount went from 1% over its limit to 4% over. The same layout with thicker members is
    predictable. The surface of a part is drawn so that it encloses the volume of its design
    (surface.design_field), so asking for more volume moves the whole surface outward.

    In a member with the cross-section A, stress goes with 1/A in tension and with 1/A^1.5 to 1/A^2 in
    bending. The exponent used here is a careful one: 3% more material lowered that engine mount's peak by
    8% and 6% by 16%, but 3.5% once lowered it by only 4.5% (see LEARNING.md, section 17).

    A peak in an inside corner depends more on the radius there. In the suspension upright, 4 mm instead of
    2.5 mm lowered the peak by 7% for 1% more weight, and 4% more weight in thickness by only 2%. So both
    are done together."""
    best, c = tries[0], model.problem.constraints
    for t in tries:
        best = t if better(best.row, t.row) else best
    best = max((t for t in tries if np.array_equal(t.design.nodal, best.design.nodal)), key=lambda t: t.design.info["volume"])
    d, own, free = best.design, best.design.info["volume"], best.design.info["volume"] - model.V[model.keep].sum()
    missed = {name: value/limit for name, value, limit, met in best.checked.limits if not met}
    if any(name.startswith(("max_mass", "max_overhang")) for name in missed):
        return None
    most = min([v for v in (c.max_volume, c.volume_fraction and c.volume_fraction*model.V.sum()) if v] or [np.inf])
    most /= max(1.0, best.part.checks["volume"]/own)             # closed gaps and thickened walls come on top
    share = min((max(1.0, *missed.values())/AIM - 1)/1.25, (most - own)/free)
    if share < 1e-3:
        return None
    volume = own + share*free
    d = replace(d, info={**d.info, "volume": volume, "mass": volume*model.problem.material.density}, history=[])
    return d, share, ROUNDER*(wanted_gap(model.problem) or model.mesh.size)


def taught(model, lessons):
    """The model as the optimizer should see it, with the lessons applied. The problem's own
    limits stay what they are: the finished part is judged by those."""
    c = model.problem.constraints
    tight = replace(c, max_compliance={k: v*lessons.compliance.get(k, 1.0) for k, v in c.max_compliance.items()},
                    max_displacement=[replace(d, limit=d.limit*lessons.displacement.get(j, 1.0)) for j, d in enumerate(c.max_displacement)],
                    max_volume=c.max_volume and c.max_volume*lessons.volume, volume_fraction=c.volume_fraction and c.volume_fraction*lessons.volume,
                    max_overhang=c.max_overhang and c.max_overhang*lessons.overhang)
    new = replace(model, problem=replace(model.problem, constraints=tight), kappa=lessons.kappa if c.max_stress else None)
    new.__dict__.update({k: model.__dict__[k] for k in ("solver", "stress") if k in model.__dict__})        # the mesh is the same
    return new


# ------------------------------------------------------------------------- judging a part
def printable(checks, min_wall=None, min_gap=None):
    """[(question, answer, passed)] for everything that has to be true of a part before it is printed."""
    c, mm = checks, lambda v, what: f"{v:.2f} mm" if v is not None else f"no {what} found"
    rows = [("closed surface", "yes" if c["watertight"] else "no: it has open edges", bool(c["watertight"])),
            ("one piece", "yes" if c["bodies"] == 1 else f"no: {c['bodies']} separate bodies", c["bodies"] == 1),
            ("no closed cavities", f"{c['cavities']} found", c["cavities"] == 0),
            ("no triangles without area", f"{c['degenerate']} found", c["degenerate"] == 0),
            ("support and load surfaces complete", ", ".join(f"{k} {100*v:.1f}%" for k, v in c["regions"].items()),
             all(v > 0.98 for v in c["regions"].values()))]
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


def verdict(value, limit, met):
    """In words, whether a limit is met. A peak that is below its limit but still speeds up on finer
    meshes is neither met nor missed: nobody knows where it ends."""
    return "met" if met else f"missed by {100*(value/limit - 1):.1f}%" if value > limit else "not bounded"


def _row(number, model, design, part, checked, final=False):
    """One line for the table of rounds."""
    over, says = max([(max(value/limit - 1, 0.001), verdict(value, limit, met)) for _, value, limit, met in checked.limits if not met],
                     default=(0.0, "met"))
    mass = model.problem.objective == "mass"
    return dict(round=number, final=final, iterations=len(design.history), design_mass=design.info["mass"], mass=part.mass, peak=checked.peak,
                ok=not over, over=over, verdict=says, objective=part.mass if mass else float(np.mean(list(checked.compliance.values()))),
                worst=max(((n, v, l) for n, v, l, _ in checked.limits), key=lambda q: q[1]/q[2], default=None))


# --------------------------------------------------------------------------- everything
def run(source, out=None, preview=False, rounds=4, log=print):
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
        optimize again, they only make the best part thicker and its inside corners rounder (see thicker).

    A run that was interrupted goes on where it stopped when it is started again. If a round after the first one
    breaks off, because its design is not connected for example, the best part so far is made thicker and delivered.
    """
    from . import report                    # needed at the end, but read now: a long run must not trip over a newer file
    problem = load_problem(source)
    out = Path(out) if out else Path("results")/(problem.source.stem + ("-preview" if preview else ""))
    (out/"work").mkdir(parents=True, exist_ok=True)
    say = Log(out/"log.txt", log)
    try:
        result = _run(problem, out, preview, rounds, say)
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
    return _begin(load_problem(source), 1.0, log)


def _begin(problem, coarsen, say):
    say(f"{problem.name}: reading {Path(problem.geometry.file).name}")
    model = build_model(problem, load_geometry(problem.geometry, problem.regions, coarsen))
    supports, X = {s.region: "ball joint" if s.joint == "ball" else "support" for s in problem.supports}, model.nodes
    for name, r in model.regions.items():
        used = ([supports[name]] if name in supports else []) + [f"load in {c}" for c, ls in problem.load_cases.items() if name in {l.region for l in ls}]
        say(f"  {name}: {len(r.faces)} triangles, {r.area(X):.4g} mm^2, around {np.round(X[r.nodes].mean(axis=0), 1).tolist()}: " + (", ".join(used) or "not used"))
    solid = check_targets(model)
    say(f"{len(model.tets)} elements of about {model.mesh.size:.2g} mm, {len(model.cases)} load cases. Completely solid: "
        f"{solid.volume*problem.material.density:.4g} g, of which {100*model.V[model.keep].sum()/solid.volume:.0f}% must stay; peak stress "
        + ", ".join(f"{k} {v:.3g}" for k, v in solid.peak.items()) + " MPa")
    notes, thin = [*model.notes, *solid.notes], thin_cad_wall(model)
    if thin:
        notes.append(f"the geometry file has a wall of {thin[0]:.2f} mm near {np.round(thin[1], 1).tolist()}, thinner than min_wall = "
                     f"{problem.manufacturing.min_wall:g} mm. The optimizer cannot thicken it, only a change of that file can")
    for n in notes:
        say("note: " + n)
    return model, notes


def _run(problem, out, preview, rounds, say):
    model, notes = _begin(problem, COARSER if preview else 1.0, say)
    lessons, tries, histories, start, more = Lessons.none(model), [], [], None, None
    for k in range(1 if preview else rounds + 1):
        m = taught(model, lessons)
        key, file = _key(m), out/"work"/f"result{k}.npz"
        if more:
            key += f" thicker {more[0].info['volume']:.6g} rounder {more[2]:.4g} " + hashlib.sha256(more[0].nodal.tobytes()).hexdigest()[:8]
        try:
            design, part, checked = _round(k, model, m, start, more, preview, file, key, say)
        except KNOWN as err:
            if not tries:
                raise
            say(f"round {k + 1} broke off: {err}")                      # the parts that are there already are worth more than an error
            notes.append(f"round {k + 1} broke off: {err}")
            histories.append([])
            more = None if more or k == rounds else thicker(model, tries)
            if more:
                continue
            break
        histories.append(design.history)
        if preview:
            break
        tries.append(Try(design, part, checked, lessons, _row(k + 1, model, design, part, checked, final=bool(more))))
        say(f"round {k + 1}: {part.mass:.4g} g, " + "; ".join(f"{n} {v:.4g} of {l:.4g}{'' if ok else ', ' + verdict(v, l, ok)}" for n, v, l, ok in checked.limits))
        if tries[-1].row["ok"] or k == rounds:
            break
        lessons, start, more = correct(model, tries, left=rounds - k)
    if tries:
        best = tries[0]
        for t in tries:
            best = t if better(best.row, t.row) else best
        design, part, checked = best.design, best.part, best.checked
        if not best.row["ok"]:
            notes.append(f"no design met every limit after {len(tries)} rounds. This is the closest one, from round {best.row['round']}")
    notes += [n for n in [*design.notes, *part.notes, *(checked.notes if checked else [])] if n not in notes]
    ok = bool(tries and best.row["ok"] and _printable(problem, part))
    return Result(problem, model, design, part, checked, [t.row for t in tries], histories, ok, out, preview, time.time() - say.start, notes)


def _round(k, model, m, start, more, preview, file, key, say):
    """One round: a design, its part, and what the verifier says about it. What is in the results folder already is not done again.

    m: the model as the optimizer should see it (taught). more: what thicker returned, if this round only makes the best part thicker."""
    problem = model.problem
    design, part, checked = store.load(file, key) or (None, None, None)
    if part is not None:
        say(f"round {k + 1}: " + ("already done" if checked or preview else "the part is there, only its verification is missing")
            + ", taken from the results folder")
    else:
        if more:
            design = more[0]
            say(f"round {k + 1}: keeping the best layout so far, with {100*more[1]:.1f}% more material in it, and at least "
                f"{more[2]/2:.2g} mm radius in its inside corners")
        else:
            say(f"round {k + 1}: optimizing" + (" again, with what the last part taught" if k else ""))
            design = optimize(m, start=start, beta_start=problem.settings.beta_max if k else 1.0, checkpoint=file.with_name(f"optimize{k}.npz"),
                              quick=preview, log=say)
            say(f"{design.reason}. Making the part")
        part = make_part(model, design, gap=more and more[2])
        say(f"part: {part.mass:.4g} g (design {design.info['mass']:.4g} g), {len(part.triangles)} triangles")
        store.save(file, key, (design, part, None))
    if checked is None and not preview:
        checked = verify(problem, part.nodes, part.tets, part.regions, model.exclude, log=say)
        store.save(file, key, (design, part, checked))
    return design, part, checked


def verify_stl(source, stl, out=None, log=print):
    """Judge a part that was made elsewhere: the loads, supports and limits come from the problem
    file, the shape from an STL in the same coordinates."""
    from . import report
    problem = load_problem(source)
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


def _printable(problem, part):
    return all(fine for *_, fine in printable(part.checks, problem.manufacturing.min_wall, wanted_gap(problem)))


def _key(model):
    """Which problem a saved round belongs to: the optimizer's, and what the later steps use."""
    p = model.problem
    return hashlib.sha256(repr((fingerprint(model), p.manufacturing, p.stress, model.zones, __version__)).encode()).hexdigest()[:16]


# ------------------------------------------------------------------------------ the output
def _deliver(r, report, say):
    write_stl(r.folder/"part.stl", r.part.vertices, r.part.triangles)
    if r.checked:
        write_fields(r.folder/"part.vtu", r.part, r.checked)
    (r.folder/"summary.json").write_text(json.dumps(summary(r), indent=1), encoding="utf-8")
    report.write_report(r, r.folder/"report.html")
    verdict = "preview only, nothing verified" if r.preview else "every limit is met" if r.ok else "NOT every check passes, see the report"
    say(f"{r.part.mass:.4g} g, {verdict}. Results in {r.folder}")


def write_fields(path, part, checked):
    """The finished part with its stress and displacement in every load case, for ParaView."""
    import pyvista as pv
    g = pv.UnstructuredGrid({pv.CellType.TETRA: part.tets}, part.nodes)
    for i, (case, s) in enumerate(checked.stress.items()):
        g.point_data[f"stress {case} (MPa)"] = s.astype(np.float32)
        g.point_data[f"displacement {case} (mm)"] = checked.U[:, :, i].astype(np.float32)
    g.save(str(path))


def summary(r):
    """The result as plain numbers, for other programs."""
    p, v, man = r.problem, r.checked, r.problem.manufacturing
    best, least = least_support(r.part.vertices, r.part.triangles)
    support = dict(flatter_than=STEEP, least_mm2=least, least_along=best, build_direction=man.build_direction,
                   area_mm2=None if man.build_direction is None else hanging(r.part.vertices, r.part.triangles, [man.build_direction])[0],
                   starts_in_air=islands(r.part.nodes, r.part.tets, best if man.build_direction is None else man.build_direction))
    out = dict(name=p.name, caldera=__version__, created=datetime.now().isoformat(timespec="seconds"), problem_file=p.source.name, ok=r.ok,
               preview=r.preview, verified=v is not None, mass_g=r.part.mass, volume_mm3=r.part.checks["volume"],
               design_space_g=float(r.model.V.sum()*p.material.density), seconds=round(r.seconds, 1),
               printing=[dict(check=a, found=b, ok=bool(c)) for a, b, c in printable(r.part.checks, man.min_wall, wanted_gap(p))],
               support=support, part=r.part.checks, rounds=r.rounds, notes=r.notes)
    if v:
        out.update(peak_stress=dict(at_most=v.peak, computed=v.finest, extrapolated=v.estimate, whole_part=v.whole, bounded=v.bounded,
                                    places=v.places, checks=[asdict(c) for c in v.checks]),
                   limits=[dict(name=n, value=a, limit=b, met=c) for n, a, b, c in v.limits], compliance=v.compliance,
                   displacement=v.displacement, stiffness_error=v.stiffness_error, joint_forces=v.forces)
    else:
        out["coarse_estimate"] = dict(peak_stress=r.design.info["peak"], compliance=r.design.info["compliance"],
                                      displacement=r.design.info["displacement"])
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
