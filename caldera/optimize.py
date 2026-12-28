"""
The optimization loop.

    design rho --filter, projection--> rho_b --FEA--> responses --adjoint--> gradients
         ^                                                                      |
         +-------- MMA step, redone if the real values disappoint <-------------+

The projection's sharpness beta doubles in stages, 1 -> 2 -> 4 -> 8. At beta = 1 the
problem is smooth and the layout is found; at 8 the design is nearly black and white.
Each stage gets a fresh optimizer, because the functions change when beta does, and its
step is divided by the projection's steepest slope, so that the physical density never
moves faster than `move` (finding 5; without it the 2D L-bracket collapsed at beta 8).
"""
import hashlib
import json
import os
import time
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from .filters import DesignChain, PDEFilter
from .mma import GCMMA
from .problem import ProblemError
from .responses import Responses

FEASIBLE = 0.02         # a constraint within 2% of its limit counts as met (Phase 10's rule)
GRAY = 0.35             # more half-dense material than this deserves a warning
MEMORY = "x1", "x2", "L", "U", "lam", "raa"                # what MMA carries from one step to the next
DECIMALS, DIGITS = 3, 4                                    # the design is rounded to so many decimals before every step, and lam and raa to so many digits
METHOD = 2                                                 # goes up when the same problem gets another design: a checkpoint or a round of an older method is not used


@dataclass
class Design:
    """The result of an optimization."""
    rho: np.ndarray                    # design variable
    rho_b: np.ndarray                  # physical density: 1 solid, 0 empty
    info: dict                         # mass, compliance, peak, ... of rho_b
    converged: bool
    reason: str
    history: list = field(default_factory=list)      # one dict per iteration
    notes: list = field(default_factory=list)        # things the user should know
    nodal: np.ndarray = None                         # filtered density at the nodes: smooth, 0.5 on the surface
    repairs: list = field(default_factory=list)      # [surface.Repair], added to the surface where a part of this design was too hot


def filter_radius(model):
    """In mm. Without a value of its own: about three elements, so that a member is wide enough for its stress to be seen."""
    return model.problem.settings.filter_radius or 3*model.mesh.size


def fingerprint(model):
    """A short code for the problem being solved, so that an old checkpoint is never mixed
    up with a new problem. Iteration limits and tolerances may change between runs."""
    p, s = model.problem, model.problem.settings
    text = repr((METHOD, p.objective, p.constraints, p.material, s.penalty, s.relaxation, s.p_norm, s.beta_max, filter_radius(model)))
    h = hashlib.sha256(text.encode())
    for a in (model.nodes, model.tets, model.F, model.fixed, model.means, model.keep, model.weight, model.measured, model.kappa):
        h.update(b"" if a is None else np.ascontiguousarray(a).tobytes())
    return h.hexdigest()[:16]


def start_design(model):
    """All solid when minimizing mass (Phase 9). When material is limited, spread evenly."""
    r_max = 1.0
    c, total = model.problem.constraints, model.V.sum()
    if model.problem.objective == "compliance":
        budget = min(v for v in (c.max_volume, c.volume_fraction and c.volume_fraction*total) if v)
        kept = model.V[model.keep].sum()
        r_max = (budget - kept)/(total - kept)
    return np.where(model.keep, 1.0, np.clip(r_max, 0.05, 1.0))


def even(rho, mma):
    """Take away what two computers do not agree on: the design rounded to 0.001, and with it the numbers that MMA carries on to 4 digits.

    Another processor, or another number of threads, adds the same numbers in another order, so every solution differs in its last digits. The
    optimizer amplified that. A small plate weighed 5.9 g on one computer and 8.3 g on another: at step 38 the last digit decided whether an
    element that hardly moved went up or down, and from there on they were two designs. Now a difference only survives where
    a value lies right between two rounded ones (break-testing/TWO_RUNS.md; LEARNING.md has how often that happens)."""
    for k in "lam", "raa":
        if getattr(mma, k, None) is not None:
            setattr(mma, k, np.array([float(f"{v:.{DIGITS}g}") for v in np.atleast_1d(getattr(mma, k))]))
    return np.round(rho, DECIMALS)


def optimize(model, start=None, checkpoint=None, quick=False, beta_start=1.0, log=print):
    """Find the best design of a model.

    Parameters
    ----------
    start : (ne,) array, optional
        Design to start from (a warm start), used with `beta_start`.
    checkpoint : path, optional
        Saved every few iterations. If the file exists and belongs to the same problem,
        the run continues from it.
    quick : bool
        Preview: shorter stages and a looser tolerance.
    """
    s, t0 = model.problem.settings, time.time()
    radius = filter_radius(model)
    chain = DesignChain(PDEFilter(model.nodes, model.tets, radius), model.keep, beta=beta_start)
    responses = Responses(model, chain)
    first, each, last, tol = (12, 6, 15, 3*s.tolerance) if quick else (40, 25, 30, s.tolerance)

    def new_mma():
        return GCMMA(len(model.V), move=s.move/max(1.0, chain.proj.max_slope()))

    mma = new_mma()
    rho = chain.lock(start_design(model) if start is None else np.array(start, float))
    history, in_stage, key = [], 0, fingerprint(model)
    if checkpoint and Path(checkpoint).exists():
        with np.load(checkpoint) as saved:                 # close the file, or Windows locks it
            state = {k: saved[k] for k in saved.files}
        if str(state["key"]) == key:
            rho, history, in_stage = state["rho"], json.loads(str(state["history"])), int(state["in_stage"])
            chain.proj.beta = float(state["beta"])
            responses.correction = state["correction"] if state["correction"].size else None
            mma = new_mma()
            for k in MEMORY:
                if k in state and state[k].size:
                    setattr(mma, k, state[k])
            log(f"continuing from iteration {len(history)} ({Path(checkpoint).name})")
        else:
            log(f"{Path(checkpoint).name} belongs to a different problem, so this run starts from the beginning")

    e, converged, reason = None, False, ""
    while len(history) < s.max_iterations:
        rho = even(rho, mma)
        e = responses.evaluate(rho)
        # MMA works best when slopes are of order 1; here they are about 1 / (number of
        # elements). Dividing a function and its slopes by one number changes nothing else.
        g0 = max(np.abs(e.df0).mean(), 1e-30)
        g = np.maximum(np.abs(e.df).mean(axis=1), 1e-30)

        def values(x):                                     # the real values at a trial design
            t = responses.evaluate(x, gradients=False)
            return t.f0/g0, t.f/g
        rho_new = mma.step(rho, e.f0/g0, e.df0/g0, e.f/g, e.df/g[:, None], values, locked=model.keep)
        change = float(np.abs(chain.forward(rho_new)[1] - e.rho_b).max())
        worst = int(np.argmax(e.f))
        in_stage += 1
        history.append(dict(iteration=len(history), beta=chain.proj.beta, objective=e.f0, change=change,
                            worst=e.names[worst], violation=float(e.f[worst]), tries=mma.tries, seconds=round(time.time() - t0, 1), **e.info))
        log(_line(history[-1]))
        rho = rho_new

        met = e.f[worst] <= FEASIBLE
        recent = [h["objective"] for h in history[-10:]]
        moved = np.ptp(recent)/recent[-1]
        steady = in_stage >= 10 and moved < 0.1*s.tolerance
        still = lambda limit: change < limit and moved < limit/3     # one step alone proves nothing: GCMMA may have cut it short
        if chain.proj.beta >= s.beta_max:
            if in_stage >= last and met and (still(tol) or steady):
                converged, reason = True, "the design stopped changing" if still(tol) else "the objective stopped improving"
                break
        elif in_stage >= (first if chain.proj.beta == 1 else each) or (in_stage >= 10 and met and (still(2*tol) or steady)):
            # A sharper projection takes material away wherever rho is below 1/2. So keep what rho stands for, not the number.
            meant = chain.proj.forward(rho)
            chain.proj.beta = min(2*chain.proj.beta, s.beta_max)
            mma, in_stage = new_mma(), 0
            rho = chain.lock(np.maximum(chain.proj.inverse(meant), mma.xmin))
            log(f"-> beta = {chain.proj.beta:g}")
        if checkpoint and (len(history) % 5 == 0 or len(history) == s.max_iterations):
            _save(checkpoint, key, rho, history, in_stage, chain, responses, mma)

    if checkpoint:
        _save(checkpoint, key, rho, history, in_stage, chain, responses, mma)
    responses.freeze = True
    rho = even(rho, mma)
    final = responses.evaluate(rho)                        # the design that is handed over, not the one before it
    if not converged:
        over = [f"{n} is {100*v:.1f}% over its limit" for n, v in zip(final.names, final.f) if v > FEASIBLE]
        reason = f"stopped after {len(history)} iterations; " + (", ".join(over) or "all limits are met but the design was still changing")
    notes = []
    if final.info["gray"] > GRAY:
        notes.append(f"{100*final.info['gray']:.0f}% of the design space is still half-dense, which is not a real part. The members it "
                     f"wants are thinner than the filter radius ({radius:.3g} mm) allows. Use a smaller mesh_size, or a smaller "
                     "settings.filter_radius if the mesh allows it (at least 2 elements)")
    return Design(rho, final.rho_b, final.info, converged, reason, history, notes, chain.filt.nodal(rho))


def given(model, rho):
    """The Design of a density that exists already, such as a *_rho.npy file of the phase folders.

    rho : (elements,) the optimizer's own variable, 0 to 1, before filter and projection. Both are applied
          here, as at the end of an optimization, so it must have been made with the same filter radius."""
    rho = np.asarray(rho, float)
    if rho.shape != (len(model.V),):
        raise ProblemError(f"this density has {rho.size} numbers, but the mesh has {len(model.V)} elements. It was made on another mesh")
    if not (rho.min() >= 0 and rho.max() <= 1):
        raise ProblemError(f"a density goes from 0 (empty) to 1 (solid). This one goes from {rho.min():.3g} to {rho.max():.3g}")
    chain = DesignChain(PDEFilter(model.nodes, model.tets, filter_radius(model)), model.keep, beta=model.problem.settings.beta_max)
    rho = chain.lock(rho)
    e = Responses(model, chain).evaluate(rho, gradients=False)
    return Design(rho, e.rho_b, e.info, True, "the design was given", nodal=chain.filt.nodal(rho))


def _line(h):
    peak = "  peak " + " ".join(f"{k} {v:.0f}" for k, v in h["peak"].items()) if h["peak"] else ""
    return (f"it {h['iteration']:3d}  beta {h['beta']:g}  mass {h['mass']:8.4g} g  gray {h['gray']:.2f}  "
            f"{h['worst']} {100*h['violation']:+.1f}%{peak}  change {h['change']:.3f}  tries {h['tries']}  ({h['seconds']:.0f}s)")


def _save(path, key, rho, history, in_stage, chain, responses, mma):
    """Write to a temporary file, then swap it in, so a crash cannot leave half a file."""
    none, tmp = np.zeros(0), Path(str(path) + ".tmp.npz")
    c = responses.correction
    np.savez(tmp, key=key, rho=rho, history=json.dumps(history), in_stage=in_stage, beta=chain.proj.beta,
             correction=none if c is None else c,
             **{k: none if getattr(mma, k, None) is None else getattr(mma, k) for k in MEMORY})
    os.replace(tmp, path)
