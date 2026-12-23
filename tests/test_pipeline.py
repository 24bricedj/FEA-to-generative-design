"""Problem file -> results folder: refusals, resuming, previews, and what one round learns from the last."""
import json
from dataclasses import replace

import numpy as np
import pytest
from test_end_to_end import write_problem
from test_optimize import model

from caldera.optimize import optimize
from caldera.pipeline import Lessons, better, learn, printable, run, taught
from caldera.problem import ProblemError
from caldera.verify import Check

quiet = lambda *a, **k: None


def test_impossible_problems_stop_before_the_optimization(tmp_path):
    f = write_problem(tmp_path, constraints={"max_displacement": [{"region": "tip", "limit": 1e-6}]})
    with pytest.raises(ProblemError, match="even the completely solid part"):
        run(f, tmp_path/"out", log=quiet)
    assert "even the completely solid part" in (tmp_path/"out"/"log.txt").read_text()


def test_a_part_is_kept_when_its_verification_breaks_off(tmp_path, monkeypatch):
    """Optimizing and making the part take most of the time. A power cut during the verification,
    or an error in it, must not cost them."""
    def breaks(*a, **k):
        raise RuntimeError("power cut")

    source = write_problem(tmp_path, constraints={"max_stress": 40})
    with monkeypatch.context() as m:
        m.setattr("caldera.pipeline.verify", breaks)
        with pytest.raises(RuntimeError, match="power cut"):
            run(source, tmp_path/"out", rounds=0, log=quiet)
    monkeypatch.setattr("caldera.pipeline.optimize", breaks)
    monkeypatch.setattr("caldera.pipeline.make_part", breaks)
    r = run(source, tmp_path/"out", rounds=0, log=quiet)
    assert r.checked.peak > 0 and np.isclose(r.part.mass, r.part.checks["volume"]*2.7e-3)


def test_a_preview_is_labelled_as_one(tmp_path):
    r = run(write_problem(tmp_path), tmp_path/"out", preview=True, log=quiet)
    s = json.loads((tmp_path/"out"/"summary.json").read_text())
    assert r.checked is None and not r.ok and not s["verified"] and s["preview"]
    assert "not verified" in (tmp_path/"out"/"report.html").read_text(encoding="utf-8").lower()


# ----------------------------------------------------- learning from the verified stress
@pytest.fixture(scope="module")
def designed():
    m = model(constraints={"max_stress": 14}, stress={"exclude": 4}, keep=[{"around": "wall", "thickness": 4}, {"around": "tip", "thickness": 4}])
    return m, optimize(m, log=quiet)


def seen(m, d):
    """What the optimizer thinks the stress is."""
    U = m.solver.solve(m.F) if m.solver.factor(1e-9 + (1 - 1e-9)*d.rho_b**3) is None else None
    return m.stress.evaluate(np.maximum(d.rho_b[m.measured], 1e-6), U[:, 0], m.weight)[1]


def check(x, upper, case="down"):
    return Check(x=list(x), why="", case=case, zone="", limit=14.0, levels=[upper]*3, h=0.1, finest=upper, estimate=upper, upper=upper,
                 rate=1.0, growing=False)


def test_places_that_were_read_too_low_get_a_correction(designed):
    m, d = designed
    s = seen(m, d)
    P = m.mesh.centroids[m.measured]
    hot = P[s.argmax()]
    other = P[np.where(np.linalg.norm(P - hot, axis=1) > 10, s, 0).argmax()]
    near = lambda x: s[np.linalg.norm(P - x, axis=1) < 1.5*m.mesh.size].max()
    k = learn(m, d, [check(hot, 1.3*near(hot)), check(other, 0.9*near(other))], Lessons.none(m)).kappa
    assert k.shape == (1, len(m.measured)) and (k >= 1).all()
    assert np.isclose(k[0, s.argmax()], 1.3/0.99, rtol=1e-6)                     # 1% to spare
    assert np.isclose(k[0, np.linalg.norm(P - other, axis=1).argmin()], 1.0)     # never below what the optimizer computes
    far = (np.linalg.norm(P - hot, axis=1) > 8) & (np.linalg.norm(P - other, axis=1) > 8)
    assert np.allclose(k[0, far], np.median([1.3/0.99, 1.0]))                    # never checked: the usual error


def test_a_correction_is_remembered_and_never_shrinks(designed):
    m, d = designed
    P = m.mesh.centroids[m.measured]
    s = seen(m, d)
    hot = P[s.argmax()]
    first = learn(m, d, [check(hot, 1.3*s.max())], Lessons.none(m))
    again = learn(m, d, [check(hot, 1.1*s.max())], first)
    assert np.isclose(again.kappa[0, s.argmax()], 1.3/0.99) and again.kappa.max() <= first.kappa.max() + 1e-12


def test_other_limits_are_tightened_by_what_was_missed(designed):
    """The optimizer's elements are a few percent too stiff, so a part that just meets its limit
    there misses it in truth."""
    m, d = designed
    pr = replace(m.problem, constraints=replace(m.problem.constraints, max_compliance={"down": 5.0}))
    m = replace(m, problem=pr)
    new = learn(m, d, [], Lessons.none(m), compliance={"down": 1.05*d.info["compliance"]["down"]})
    t = taught(m, new)
    assert np.isclose(t.problem.constraints.max_compliance["down"], 5.0/1.05*0.99)
    assert m.problem.constraints.max_compliance["down"] == 5.0                   # the user's own limit stays what it was


# ------------------------------------------------------------------- judging the result
def test_which_of_two_rounds_is_better():
    row = lambda ok, over, objective: dict(ok=ok, over=over, objective=objective)
    assert better(row(True, 0, 90), row(True, 0, 80)) and not better(row(True, 0, 80), row(True, 0, 90))
    assert better(row(False, 0.02, 70), row(True, 0, 90)) and not better(row(True, 0, 90), row(False, 0.02, 70))
    assert better(row(False, 0.10, 70), row(False, 0.02, 90))


def test_printable_means_every_single_check():
    good = dict(watertight=True, bodies=1, cavities=0, degenerate=0, holes=3, cad_holes=1, thinnest_wall=1.6, narrowest_gap=3.2,
                thinnest_cad_wall=None, regions={"bolts": 1.0, "pin": 0.995})
    limits = dict(min_wall=1.5, min_gap=3.0)
    assert all(ok for _, _, ok in printable(good, **limits))
    for change in (dict(watertight=False), dict(bodies=2), dict(cavities=1), dict(degenerate=3), dict(thinnest_wall=1.4), dict(narrowest_gap=0.4),
                   dict(regions={"bolts": 1.0, "pin": 0.8})):
        assert not all(ok for _, _, ok in printable({**good, **change}, **limits)), change
    assert all(ok for _, _, ok in printable({**good, "thinnest_wall": None, "narrowest_gap": None}, **limits))
