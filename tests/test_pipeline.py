"""Problem file -> results folder: refusals, resuming, previews, and what one round learns from the last."""
import json
from dataclasses import replace
from types import SimpleNamespace

import numpy as np
import pytest
from test_end_to_end import write_problem
from test_optimize import model

from caldera.optimize import optimize
from caldera.pipeline import SPARE, Lessons, Try, better, hot_spots, learn, next_try, printable, run, taught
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
    assert np.isclose(k[0, s.argmax()], 1.3/SPARE, rtol=1e-6)                     # a little to spare
    assert np.isclose(k[0, np.linalg.norm(P - other, axis=1).argmin()], 1.0)     # never below what the optimizer computes
    far = (np.linalg.norm(P - hot, axis=1) > 8) & (np.linalg.norm(P - other, axis=1) > 8)
    assert np.allclose(k[0, far], np.median([1.3/SPARE, 1.0]))                    # never checked: the usual error


def test_corners_nobody_checked_are_learned_from_the_whole_part(designed):
    """The whole-part solution shows most of the error everywhere at once. With the checked
    places alone, every round fixed one corner and the next round failed at another."""
    m, d = designed
    s, P = seen(m, d), m.mesh.centroids[m.measured]
    hot = P[s.argmax()]
    corner = P[np.where(np.linalg.norm(P - hot, axis=1) > 10, s, 0).argmax()]
    near = lambda x: s[np.linalg.norm(P - x, axis=1) < 1.5*m.mesh.size].max()
    refined = replace(check(hot, 1.1*near(hot)), levels=[near(hot), 1.05*near(hot), 1.08*near(hot)])       # refining adds 10%
    k = learn(m, d, [refined], Lessons.none(m), whole=[(corner, "down", 1.2*near(corner)/14)]).kappa
    assert np.isclose(k[0, np.linalg.norm(P - corner, axis=1).argmin()], 1.2*1.1/SPARE)


def test_an_interrupted_run_recognizes_its_later_rounds(designed, monkeypatch):
    """The lessons are computed again when a run goes on, and the last digits of a solution depend
    on how many processors share the work. The later rounds must still be found."""
    from caldera import pipeline
    m, d = designed
    s, P = seen(m, d), m.mesh.centroids[m.measured]
    checks = [check(P[j], f*s[j]) for j, f in zip(np.argsort(-s)[:200:20], np.linspace(1.05, 1.5, 10))]
    keys, noise = set(), np.random.default_rng(0)
    for size in (0, 1e-12, 1e-12):
        with monkeypatch.context() as mp:
            mp.setattr(pipeline, "computed_stress", lambda *a: s[None]*(1 + size*noise.standard_normal(len(s))))
            keys.add(pipeline._key(taught(m, learn(m, d, checks, Lessons.none(m)))))
    assert len(keys) == 1


def test_a_bound_from_two_meshes_teaches_nothing(designed):
    """It lies up to 40% above the truth, because it only has to rule a place out."""
    m, d = designed
    s, P = seen(m, d), m.mesh.centroids[m.measured]
    rough = replace(check(P[s.argmax()], 1.3*s.max()), levels=[s.max(), 1.02*s.max()])
    assert np.allclose(learn(m, d, [rough], Lessons.none(m)).kappa, 1.0)


def test_hot_spots_are_the_hottest_node_of_every_cube():
    X = np.array([[0.1, 0.1, 0.1], [0.9, 0.9, 0.9], [5.5, 0, 0], [5.6, 0, 0], [9.5, 0, 0], [20.5, 0, 0]])
    v = SimpleNamespace(stress={"a": np.array([90, 95, 80, 70, 200, 30.0]), "b": np.zeros(6)}, allowed=np.array([100, 100, 100, 50, np.nan, 100]))
    spots = hot_spots(X, v, spacing=1.0)
    assert sorted((x.tolist(), case, share) for x, case, share in spots) == [([0.9, 0.9, 0.9], "a", 0.95), ([5.6, 0, 0], "a", 1.4)]


def test_the_last_round_finishes_the_best_design_instead_of_learning(designed):
    """A local correction can open or close a hole, and then there is something new to learn. With
    no round left for that, the best design so far gets a lower limit everywhere instead."""
    m, d = designed
    s, P = seen(m, d), m.mesh.centroids[m.measured]
    hot, other = P[s.argmax()], replace(d, rho=0.9*d.rho)

    def tried(design, peak, lessons):
        v = SimpleNamespace(checks=[check(hot, peak)], limits=[("max_stress (MPa)", peak, 14.0, False)], compliance={}, displacement=[], stress={},
                            allowed=None)
        return Try(design, SimpleNamespace(nodes=np.zeros((0, 3)), checks={"volume": 1.0}), v, lessons, dict(ok=False, over=peak/14 - 1))

    first = Lessons.none(m)
    second = learn(m, d, [check(hot, 1.2*s.max())], first)
    tries = [tried(d, 16.3, first), tried(other, 14.1, second), tried(d, 1.4*s.max(), second)]
    lessons, start = next_try(m, tries, final=False)
    assert start is d.rho and lessons.kappa.max() > second.kappa.max()
    lessons, start = next_try(m, tries, final=True)
    assert start is other.rho and np.allclose(lessons.kappa, second.kappa*14.1/14/SPARE**2)


def test_the_last_round_never_makes_a_design_weaker(designed):
    """The peak is below the limit, but at one place it is not bounded: that counts as missed too."""
    m, d = designed
    v = SimpleNamespace(checks=[], limits=[("max_stress (MPa)", 13.0, 14.0, False)], compliance={}, displacement=[], stress={}, allowed=None)
    t = Try(d, SimpleNamespace(nodes=np.zeros((0, 3)), checks={"volume": 1.0}), v, Lessons.none(m), dict(ok=False, over=0.001))
    lessons, _ = next_try(m, [t], final=True)
    assert np.allclose(lessons.kappa, 1/SPARE**2)


def test_later_rounds_aim_lower(designed):
    m, d = designed
    s, P = seen(m, d), m.mesh.centroids[m.measured]
    k = [learn(m, d, [check(P[s.argmax()], 1.3*s.max())], Lessons.none(m), spare=q).kappa[0, s.argmax()] for q in (0.99, 0.96)]
    assert np.allclose(k, [1.3/0.99, 1.3/0.96])


def test_a_corner_that_was_corrected_and_still_misses_gets_the_shortfall_twice(designed):
    """An inside corner gets sharper while the optimizer reacts to its correction, so the error found
    in the last round is too small for the next one."""
    m, d = designed
    s, P = seen(m, d), m.mesh.centroids[m.measured]
    hot, top = P[s.argmax()], s.max()
    first = learn(m, d, [check(hot, 1.10*top)], Lessons.none(m), spare=1.0)
    again = learn(m, d, [check(hot, 1.32*top)], first, spare=1.0)
    assert 1.32*top > 14 and np.isclose(again.kappa[0, s.argmax()], 1.32*1.32/1.10)
    enough = learn(m, d, [check(hot, 0.99*14)], first, spare=1.0)              # corrected and fine now: nothing to add
    assert np.isclose(enough.kappa[0, s.argmax()], 1.10)


def test_a_correction_is_remembered_and_never_shrinks(designed):
    m, d = designed
    P = m.mesh.centroids[m.measured]
    s = seen(m, d)
    hot = P[s.argmax()]
    first = learn(m, d, [check(hot, 1.3*s.max())], Lessons.none(m))
    again = learn(m, d, [check(hot, 1.1*s.max())], first)
    assert np.isclose(again.kappa[0, s.argmax()], 1.3/SPARE) and again.kappa.max() <= first.kappa.max() + 1e-12


def test_other_limits_are_tightened_by_what_was_missed(designed):
    """The optimizer's elements are a few percent too stiff, so a part that just meets its limit
    there misses it in truth."""
    m, d = designed
    pr = replace(m.problem, constraints=replace(m.problem.constraints, max_compliance={"down": 5.0}))
    m = replace(m, problem=pr)
    new = learn(m, d, [], Lessons.none(m), compliance={"down": 1.05*d.info["compliance"]["down"]})
    t = taught(m, new)
    assert np.isclose(t.problem.constraints.max_compliance["down"], 5.0/1.05*SPARE)
    assert m.problem.constraints.max_compliance["down"] == 5.0                   # the user's own limit stays what it was


# ------------------------------------------------------------------- judging the result
def test_which_of_two_rounds_is_better():
    row = lambda ok, over, objective: dict(ok=ok, over=over, objective=objective)
    assert better(row(True, 0, 90), row(True, 0, 80)) and not better(row(True, 0, 80), row(True, 0, 90))
    assert better(row(False, 0.02, 70), row(True, 0, 90)) and not better(row(True, 0, 90), row(False, 0.02, 70))
    assert better(row(False, 0.10, 70), row(False, 0.02, 90))


def test_a_missed_overhang_limit_is_tightened_for_the_next_round():
    """The coarse field promised 100 mm^2 and the finished part has 125. So next time it aims for 80 of 100."""
    m = model(constraints={"max_stress": 14, "max_overhang": 100}, manufacturing={"build_direction": "z"})
    design = SimpleNamespace(info=dict(overhang=100.0))
    lessons = learn(m, design, [], Lessons.none(m), overhang=125.0)
    assert np.isclose(taught(m, lessons).problem.constraints.max_overhang, 80*SPARE)
    assert np.isclose(learn(m, design, [], lessons, overhang=90.0).overhang, lessons.overhang)       # never taken back
    assert m.problem.constraints.max_overhang == 100


def test_printable_means_every_single_check():
    good = dict(watertight=True, bodies=1, cavities=0, degenerate=0, holes=3, cad_holes=1, thinnest_wall=1.6, narrowest_gap=3.2,
                thinnest_cad_wall=None, regions={"bolts": 1.0, "pin": 0.995})
    limits = dict(min_wall=1.5, min_gap=3.0)
    assert all(ok for _, _, ok in printable(good, **limits))
    for change in (dict(watertight=False), dict(bodies=2), dict(cavities=1), dict(degenerate=3), dict(thinnest_wall=1.4), dict(narrowest_gap=0.4),
                   dict(regions={"bolts": 1.0, "pin": 0.8})):
        assert not all(ok for _, _, ok in printable({**good, **change}, **limits)), change
    rows = printable({**good, "thinnest_wall": None, "narrowest_gap": None}, **limits)
    assert all(ok for _, _, ok in rows) and [found for _, found, _ in rows][-2:] == ["none below 4.5 mm", "none below 9 mm"]
