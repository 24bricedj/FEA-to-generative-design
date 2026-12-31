"""Problem file -> results folder: refusals, resuming, previews, and what one round learns from the last."""
import hashlib
import json
import time
from dataclasses import replace
from types import SimpleNamespace

import numpy as np
import pytest
from test_design_field import design, hole
from test_end_to_end import write_problem
from test_optimize import model

from caldera import __version__, pipeline, store
from caldera.geometry import load_geometry
from caldera.optimize import fingerprint, optimize
from caldera.part import PartError
from caldera.pipeline import AIM, SPARE, Lessons, Try, better, correct, hot_spots, learn, next_try, printable, repair, run, stronger, taught
from caldera.problem import Constraints, ProblemError, load_problem
from caldera.surface import Field, reinforce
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


def test_a_run_that_is_started_again_gives_the_same_part(tmp_path, monkeypatch):
    """Finding 57, through the whole pipeline: cut off after the design was finished but before its part was saved, and later in the check of round 1. The same file comes out, byte for byte."""
    class PowerCut(Exception):
        pass

    def breaks(*a, **k):
        raise PowerCut

    limits, stl = {"max_stress": 14}, []
    monkeypatch.setattr("caldera.pipeline._deliver", lambda r, *a: stl.append((r.part.vertices.tobytes(), r.part.triangles.tobytes(), r.part.nodes.tobytes(), r.part.tets.tobytes())))
    real = pipeline.optimize
    monkeypatch.setattr("caldera.pipeline.optimize", lambda *a, **k: real(*a, **{**k, "quick": True}))         # shorter stages, the same code
    judged = lambda problem, nodes, tets, regions, *a, **k: SimpleNamespace(rising={}, limits=[("max_stress", 10.0, 14.0, True)], peak=10.0, compliance={}, notes=[])
    monkeypatch.setattr("caldera.pipeline.verify", judged)
    save = store.save
    monkeypatch.setattr("caldera.pipeline.store.save", lambda f, key, what: save(f, key, (*what[:2], None)))       # the stand-in for the verdict is no class that can be saved
    (tmp_path/"a").mkdir()
    (tmp_path/"b").mkdir()
    run(write_problem(tmp_path/"a", constraints=limits), tmp_path/"a"/"out", rounds=0, log=quiet)
    source = write_problem(tmp_path/"b", constraints=limits)
    for step in ("make_part", "make_part", "verify"):
        with monkeypatch.context() as m:
            m.setattr(f"caldera.pipeline.{step}", breaks)
            with pytest.raises(PowerCut):
                run(source, tmp_path/"b"/"out", rounds=0, log=quiet)
    run(source, tmp_path/"b"/"out", rounds=0, log=quiet)
    assert len(stl) == 2 and stl[0] == stl[1]


def plate_with_a_hole(m, **k):
    """In place of the optimizer: always the same design, a round hole of 6 mm radius."""
    d = design(m, hole)
    d.info["mass"] = d.info["volume"]*m.problem.material.density
    return d


def test_the_word_of_an_older_verifier_is_not_taken(tmp_path, monkeypatch):
    """After a change of its rules the design and the part stay, and only the part is judged again. A file from before the rules had a number is older."""
    monkeypatch.setattr("caldera.pipeline.optimize", plate_with_a_hole)
    source, file, judge, judged = write_problem(tmp_path), tmp_path/"out"/"work"/"result0.npz", pipeline.verify, []
    monkeypatch.setattr("caldera.pipeline._deliver", quiet)                             # pictures and a report take most of the time
    run(source, tmp_path/"out", rounds=0, log=quiet)

    def never(*a, **k):
        raise AssertionError("the design and its part are there")
    monkeypatch.setattr("caldera.pipeline.optimize", never)
    monkeypatch.setattr("caldera.pipeline.make_part", never)
    monkeypatch.setattr("caldera.pipeline.verify", lambda *a, **k: judged.append(1) or judge(*a, **k))
    run(source, tmp_path/"out", rounds=0, log=quiet)
    assert not judged
    with np.load(file) as f:
        key = str(f["key"])
    store.save(file, key, store.load(file, key)[:3])
    for _ in range(2):
        run(source, tmp_path/"out", rounds=0, log=quiet)
        assert len(judged) == 1


def test_a_round_that_breaks_off_does_not_cost_the_ones_before_it(tmp_path, monkeypatch):
    """The second design falls into two pieces, so no part can be made from it. The first part missed its limit, but it is a part. It gets more
    material where it was too hot instead, and the report says what happened."""
    real, calls = pipeline.make_part, []

    def second_fails(*a, **k):
        calls.append(k)
        if len(calls) == 2:
            raise PartError("the design is not connected")
        return real(*a, **k)

    monkeypatch.setattr("caldera.pipeline.optimize", plate_with_a_hole)
    monkeypatch.setattr("caldera.pipeline.make_part", second_fails)
    r = run(write_problem(tmp_path, constraints={"max_stress": 10.8}), tmp_path/"out", rounds=3, log=quiet)
    first, *later = r.rounds
    assert first["round"] == 1 and later[0]["round"] == 3 and not first["ok"] and all(t["kept"] for t in later)
    assert r.checked.peak < 0.95*first["peak"]             # test_a_design_that_exists_already... asks for repairs that end up below the limit
    assert r.part.mass > first["mass"] and any("round 2 broke off: the design is not connected" in n for n in r.notes)
    assert (tmp_path/"out"/"part.stl").exists()


def test_a_repair_that_breaks_off_goes_back_to_the_optimizer(tmp_path, monkeypatch):
    real, calls = pipeline.make_part, []

    def repairs_fail(m, d, **k):
        calls.append(len(d.repairs))
        if d.repairs:
            raise PartError("the repaired surface crosses itself")
        return real(m, d, **k)

    monkeypatch.setattr("caldera.pipeline.optimize", plate_with_a_hole)
    monkeypatch.setattr("caldera.pipeline.make_part", repairs_fail)
    r = run(write_problem(tmp_path, constraints={"max_stress": 11.2}), tmp_path/"out", rounds=2, log=quiet)
    assert calls == [0, 1, 0] and [t["round"] for t in r.rounds] == [1, 3] and not any(t["kept"] for t in r.rounds)
    assert any("round 2 broke off: the repaired surface crosses itself" in n for n in r.notes)


def test_a_first_round_that_breaks_off_is_an_error(tmp_path, monkeypatch):
    def fails(*a, **k):
        raise PartError("the design is not connected")
    monkeypatch.setattr("caldera.pipeline.make_part", fails)
    monkeypatch.setattr("caldera.pipeline.optimize", plate_with_a_hole)
    with pytest.raises(PartError, match="not connected"):
        run(write_problem(tmp_path), tmp_path/"out", log=quiet)


def stored_plate(tmp_path, **changes):
    """The problem of the small plate, and a density for it from "somewhere else": 0 in a hole of 6 mm radius, 1 outside."""
    source = write_problem(tmp_path, **changes)
    p = load_problem(source)
    x, _, z = load_geometry(p.geometry, p.regions).centroids.T
    np.save(tmp_path/"rho.npy", (np.hypot(x - 20, z - 12) > 6).astype(float))
    return source, tmp_path/"rho.npy"


def test_a_design_that_exists_already_is_not_optimized_again(tmp_path, monkeypatch):
    """Its part is made, verified, and gets more material where it is too hot."""
    def never(*a, **k):
        raise AssertionError("this design was given")
    monkeypatch.setattr("caldera.pipeline.optimize", never)
    source, rho = stored_plate(tmp_path, constraints={"max_stress": 10.8})
    r = run(source, tmp_path/"out", design=rho, log=quiet)
    first, *later = r.rounds
    assert r.ok and not first["ok"] and first["kept"] == "" and later and all(t["kept"] for t in later)
    text = (tmp_path/"out"/"report.html").read_text(encoding="utf-8")
    assert "was given" in text and "the optimizer was told" not in text


def test_a_given_design_that_cannot_be_helped_stays_what_it_is(tmp_path, monkeypatch):
    """No room for more material: the part is delivered with its verdict. Nothing starts to optimize."""
    def never(*a, **k):
        raise AssertionError("this design was given")
    monkeypatch.setattr("caldera.pipeline.optimize", never)
    monkeypatch.setattr("caldera.pipeline.stronger", lambda *a: None)
    source, rho = stored_plate(tmp_path, constraints={"max_stress": 10.8})
    r = run(source, tmp_path/"out", design=rho, log=quiet)
    assert len(r.rounds) == 1 and not r.ok and (tmp_path/"out"/"part.stl").exists()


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


def test_the_time_of_an_interrupted_run_goes_on(tmp_path):
    """The report gives the computing time. After an interruption it was only that since the last start."""
    def start(last):
        say = pipeline.Log(tmp_path/"log.txt", quiet)
        so_far = time.time() - say.start
        say.start -= 100
        say(last)
        say.file.close()
        return so_far
    assert start("round 1: optimizing") < 1                                     # and here the computer was switched off
    assert 99 < start("whole part: 251508 quadratic tets") < 101
    assert 199 < start("95 g, every limit is met. Results in results/mount") < 201
    assert start("stopped: the design is not connected") < 1                     # the run before had come to its end
    assert start("round 1: optimizing") < 1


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


def test_a_round_with_another_mesh_of_the_part_is_another_round(designed):
    """But rounds stored before there was such a setting are still found."""
    from caldera import pipeline
    m, _ = designed
    p, s = m.problem, m.problem.settings
    key = lambda size: pipeline._key(replace(m, problem=replace(p, settings=replace(s, part_mesh_size=size))))
    before = hashlib.sha256(repr((fingerprint(m), p.manufacturing, p.stress, m.zones, __version__)).encode()).hexdigest()[:16]
    assert key(None) == before and len({key(None), key(1.0), key(1.5)}) == 3


def test_a_bound_from_two_meshes_teaches_nothing(designed):
    """It lies up to 40% above the truth, because it only has to rule a place out."""
    m, d = designed
    s, P = seen(m, d), m.mesh.centroids[m.measured]
    rough = replace(check(P[s.argmax()], 1.3*s.max()), levels=[s.max(), 1.02*s.max()])
    assert np.allclose(learn(m, d, [rough], Lessons.none(m)).kappa, 1.0)


def test_hot_spots_are_the_hottest_node_of_every_cube():
    X = np.array([[0.1, 0.1, 0.1], [0.9, 0.9, 0.9], [5.5, 0, 0], [5.6, 0, 0], [9.5, 0, 0], [20.5, 0, 0]])
    v = SimpleNamespace(stress={"a": np.array([90, 95, 80, 70, 200, 30.0]), "b": np.zeros(6)}, allowed=np.array([[100, 100, 100, 50, np.nan, 100]]*2).T)
    spots = hot_spots(X, v, spacing=1.0)
    assert sorted((x.tolist(), case, share) for x, case, share in spots) == [([0.9, 0.9, 0.9], "a", 0.95), ([5.6, 0, 0], "a", 1.4)]


def test_a_place_next_to_a_load_is_no_hot_spot_of_that_load_case():
    """Another load case does not use that surface, so its stress is read there. Both have 90 of 100 MPa, but only one of them means it."""
    v = SimpleNamespace(stress={"braking": np.array([90.0]), "cornering": np.array([90.0])}, allowed=np.array([[np.nan, 100.0]]))
    assert [case for _, case, _ in hot_spots(np.zeros((1, 3)), v, spacing=1.0)] == ["cornering"]


def tried(design, peak, lessons=None, limit=14.0):
    v = SimpleNamespace(checks=[], limits=[("max_stress (MPa)", peak, limit, False)], compliance={}, displacement=[], stress={}, allowed=np.empty((0, 0)))
    return Try(design, SimpleNamespace(nodes=np.zeros((0, 3)), checks={"volume": 1.0}), v, lessons, dict(ok=False, over=max(peak/limit - 1, 0.001)))


def test_a_round_starts_from_the_last_design_and_knows_more(designed):
    m, d = designed
    s, P = seen(m, d), m.mesh.centroids[m.measured]
    t = tried(d, 1.4*s.max(), learn(m, d, [check(P[s.argmax()], 1.2*s.max())], Lessons.none(m)))
    t.checked.checks = [check(P[s.argmax()], 1.4*s.max())]
    lessons, start = next_try(m, [t])
    assert start is d.rho and lessons.kappa.max() > t.lessons.kappa.max()


def bracket():
    """An angle of 6 mm thick legs, 20 mm wide, with a radius of 2 mm in its inside corner at (6, y, 6)."""
    import manifold3d as mf
    from test_part import solid
    corner = mf.Manifold.cube((2, 20, 2)).translate((6, 0, 6)) - mf.Manifold.cylinder(20, 2, 2, 64).rotate((-90, 0, 0)).translate((8, 0, 8))
    X, F = solid(mf.Manifold.cube((40, 20, 6)) + mf.Manifold.cube((6, 20, 40)) + corner, 0.6)
    return SimpleNamespace(vertices=X, triangles=F, nodes=X, mass=1.0, checks={"volume": 1.0}, own=np.zeros(len(F), bool))


CORNER, LEG = [6.59, 10, 6.59], [26, 9, 6.0]             # in the hollow, and on the flat side of a leg

def coarse(margin=0.0):
    """All that `repair` wants to know of a model."""
    return SimpleNamespace(mesh=SimpleNamespace(size=2.5), problem=SimpleNamespace(
        constraints=Constraints(max_stress=14.0, margin=margin), manufacturing=SimpleNamespace(min_wall=None, min_gap=None)))


COARSE = coarse()


def verified(part, checks, stress=0.0, limit=14.0, met=False):
    top = max([k.upper for k in checks], default=1.0)
    return SimpleNamespace(peak=top, checks=checks, limits=[("max_stress (MPa)", top, limit, met)], compliance={}, displacement=[],
                           stress={"down": np.full(len(part.nodes), stress)}, allowed=np.full((len(part.nodes), 1), limit))


def test_a_hot_hollow_gets_rounder_and_a_hot_wall_thicker():
    m, part = COARSE, bracket()
    need = np.array([1.10, 1.02])/AIM
    q = repair(m, part, verified(part, [check(CORNER, 1.10*14), check(LEG, 1.02*14)]))
    assert np.allclose(q.places, [CORNER, LEG]) and q.reach == (3.75, 11.25)
    assert np.allclose(q.radius, [2*need[0]**5, 0], rtol=0.08) and np.allclose(q.added, [0, 6*(need[1] - 1)], rtol=0.01)


def test_a_hollow_that_hardly_misses_still_gets_a_radius_that_makes_a_difference():
    """1.3 times the radius lowered some peaks by 7% and others by 1%. Half as much again costs a tenth of a gram and lowers all of them."""
    m, part = COARSE, bracket()
    for miss, factor in (0.98, 1.5), (1.0, 1.5), (1.6, 3.0):
        q = repair(m, part, verified(part, [check(CORNER, miss*14)]))
        assert np.isclose(q.radius[0], 2*factor, rtol=0.08) and q.added[0] == 0


def test_a_hole_is_not_plugged():
    """The side of a round hole is a hollow too, but no larger ball fits into the hole: filling it until one does would close it. So the wall
    beside it gets thicker. In a wider opening the radius can grow, but only as far as there is room."""
    import manifold3d as mf
    from test_part import solid
    for slot, radius in (0, 0), (5, 0.4*11), (20, 4.5):                        # mm between the two half circles of radius 3
        hole = mf.Manifold.batch_hull([mf.Manifold.cylinder(30, 3, 3, 64).translate((x, 10, -5)) for x in (15, 15 + slot)])
        X, F = solid(mf.Manifold.cube((60, 20, 6)) - hole, 0.8)
        part = SimpleNamespace(vertices=X, triangles=F, nodes=X, own=np.zeros(len(F), bool))
        q = repair(COARSE, part, verified(part, [check([12, 10, 3], 1.0*14)]))
        assert np.isclose(q.radius[0], radius if radius >= 4.5*0.95 else 0, atol=0.15) and (q.added[0] > 0) == (q.radius[0] == 0)


def test_a_hole_that_the_optimizer_did_not_mean_is_closed():
    """The 254 g GE bracket had a window of 2.7 mm in a thin web, where the elements are 2.3 mm: a dip of the density just below one half. The stress at
    its rim had no bound. A hole that is smaller than two elements is closed when its rim is too hot, a larger one is not."""
    import manifold3d as mf
    from test_part import solid
    for r, closed in (2.0, True), (3.0, False):                                # elements of 2.5 mm
        X, F = solid(mf.Manifold.cube((40, 20, 4)) - mf.Manifold.cylinder(30, r, r, 64).translate((15, 10, -5)), 0.6)
        part = SimpleNamespace(vertices=X, triangles=F, nodes=X, own=np.zeros(len(F), bool))
        q = repair(COARSE, part, verified(part, [check([15 - r, 10, 2], 1.02*14)]))
        assert (q.radius[0] > 1.3*r) == closed and (q.added[0] == 0) == closed


@pytest.mark.parametrize("length", [0, 2.5])
def test_a_window_in_a_thin_web_is_really_closed(length):
    """A ball that is only a little larger than the window reaches into it from both sides, and leaves the middle open. The window of the
    254 g bracket was 2.7 mm wide and 3 to 5 mm long."""
    import manifold3d as mf
    from test_part import solid
    from test_surface import H, grid
    r, t = 1.35, 1.3
    X, F = solid(mf.Manifold.cube((24, 24, t), True) - mf.Manifold.batch_hull([mf.Manifold.cylinder(9, r, r, 64, True).translate((k*length/2, 0, 0)) for k in (-1, 1)]), 0.5)
    part = SimpleNamespace(vertices=X, triangles=F, nodes=X, own=np.zeros(len(F), bool))
    (x, y, z), lo = grid((22, 22, 9))
    phi = np.maximum(np.abs(z) - t/2, r - np.hypot(np.maximum(np.abs(x) - length/2, 0), y)).astype(np.float32)
    for place in [-length/2 - r, 0, 0], [length/2 + 0.707*r, 0.707*r, 0]:
        new = reinforce(phi, H, lo, repair(COARSE, part, verified(part, [check(place, 1.02*14)])), least=0.75)
        assert Field(phi, lo, H)(np.zeros((1, 3)))[0] > 1 and Field(new, lo, H)(np.zeros((1, 3)))[0] < -0.2


def test_a_hollow_of_the_geometry_file_gets_a_thicker_wall_at_once():
    """Filling it would take material outside the design space. Before, that was only noticed in the next round, by the peak that was still there."""
    m, part = COARSE, bracket()
    v = verified(part, [check(CORNER, 1.05*14)])
    part.own = np.linalg.norm(part.vertices[part.triangles].mean(axis=1) - CORNER, axis=1) < 3
    q = repair(m, part, v)
    assert q.radius[0] > 0 and q.added[0] > 0.05*6


def test_a_place_that_stays_too_hot_gets_twice_as_much_each_time():
    """Four times in a row a free edge of the GE bracket got the 0.1 to 0.2 mm that the thickness of its wall suggests, and was too hot again
    each time. What did not help enough the first time needs more, and not the same again. That goes for this place only."""
    m, part = COARSE, bracket()
    v = verified(part, [check(LEG, 1.02*14)])
    once = repair(m, part, v)
    twice = repair(m, part, v, before=[once])
    assert np.isclose(twice.added[0], 2*once.added[0], rtol=1e-3) and twice.radius[0] == 0
    assert np.isclose(repair(m, part, v, before=[once, twice]).added[0], 4*once.added[0], rtol=1e-3)
    elsewhere = replace(once, places=once.places + 3*once.reach[0])
    assert np.isclose(repair(m, part, v, before=[elsewhere]).added[0], once.added[0], rtol=1e-3)


def test_no_wall_grows_by_more_than_one_element_at_once():
    """A peak without a bound can read four times the limit. That does not make a wall of four times the thickness right."""
    m, part = COARSE, bracket()
    q = repair(m, part, verified(part, [check(LEG, 4*14)]))
    assert q.added[0] == 2.5


def test_places_that_only_the_whole_part_shows_are_repaired_too():
    """The verifier looks closely where the peak could be. Repairing only that place would make the next one the peak. What refining added at the
    checked places, 10% here, is added at the others."""
    m, part = COARSE, bracket()
    v = verified(part, [replace(check(CORNER, 1.05*14), levels=[1.05*14/1.10, 14, 14.5])], met=False)
    leg = np.linalg.norm(part.nodes - LEG, axis=1) < 0.5
    for share, found in (0.90, 2), (0.86, 1):                                  # times 1.10: 0.99 and 0.95 of the limit, and it aims for 0.97
        v.stress = {"down": np.where(leg, share*14, 0.0)}
        assert len(repair(m, part, v).places) == found
    v.checks = [check(CORNER, 0.9*14)]
    v.stress = {"down": np.zeros(len(part.nodes))}
    assert repair(m, part, v) is None                                          # nothing is too hot


def test_a_place_that_is_still_too_hot_after_filling_gets_thicker_as_well():
    """If the hollow is a wall of the geometry file it cannot be filled. Or the member is simply too thin."""
    m, part = COARSE, bracket()
    v = verified(part, [check(CORNER, 1.05*14)])
    first = repair(m, part, v)
    again = repair(m, part, v, before=[first])
    assert first.added[0] == 0 and again.added[0] > 0.05*6 and again.radius[0] > 0


def test_a_place_without_a_bound_is_repaired_although_it_is_below_the_limit():
    m, part = COARSE, bracket()
    q = repair(m, part, verified(part, [replace(check(CORNER, 0.8*14), growing=True)]))
    assert len(q.places) == 1 and q.radius[0] > 2.7


def test_a_false_peak_does_not_hide_a_place_that_needs_a_repair():
    """The readings at a slit never settle, so their bound means nothing. It must not decide which other places matter."""
    m, part = COARSE, bracket()
    slit, corner, calm = replace(check([20, 1, 1], 15*14), growing=True), replace(check(CORNER, 0.8*14), growing=True), check(LEG, 0.7*14)
    assert CORNER in repair(m, part, verified(part, [slit, corner, calm])).places.tolist()


def strained(design, peak=None, moved=None, lessons=None):
    """A round whose part misses the stress limit at the corner of a bracket (peak), a limit of 1 mm on its movement (moved), or both."""
    part = bracket()
    v = verified(part, [check(CORNER, peak)] if peak else [])
    v.limits = [("max_stress (MPa)", peak or 1.0, 14.0, not peak), ("max_displacement tip (mm)", moved or 0.5, 1.0, not moved)]
    over = max([0.001] + [value/limit - 1 for _, value, limit, met in v.limits if not met])
    return Try(design, part, v, lessons, dict(ok=False, over=over))


def test_a_part_that_is_too_hot_gets_material_at_the_hot_places_only(designed):
    """Another optimization would move material, and every new corner is a new risk. So the best design keeps its layout."""
    m, d = designed
    other = replace(d, nodal=1.01*d.nodal)
    new, did = stronger(m, [strained(d, 16.3), strained(other, 14.1), strained(d, 15.0)])
    assert np.array_equal(new.nodal, other.nodal) and new.history == [] and new.info["volume"] == other.info["volume"]
    assert len(new.repairs) == 1 and new.repairs[0].radius[0] > 2.7 and "1 place" in did
    # that was not enough, so the next one starts from the repaired part of the same layout, even if the first was luckier
    again, _ = stronger(m, [strained(other, 14.1), strained(new, 14.3)])
    assert again.repairs[0] is new.repairs[0] and len(again.repairs) == 2


def test_a_part_that_moves_too_much_gets_thicker_everywhere(designed):
    """Where a part bends is no single place. In a member with the cross-section A stiffness goes with A in tension and with A^2 in bending."""
    m, d = designed
    free = lambda q: q.info["volume"] - m.V[m.keep].sum()
    new, did = stronger(m, [strained(d, moved=1.05)])
    assert np.isclose(free(new), (1 + (1.05/AIM - 1)/1.25)*free(d)) and new.repairs == [] and "everywhere" in did
    assert np.isclose(new.info["mass"]/new.info["volume"], d.info["mass"]/d.info["volume"])
    both, did = stronger(m, [strained(d, 15.0, moved=1.05)])
    assert np.isclose(free(both), free(new)) and len(both.repairs) == 1 and "everywhere" in did and "1 place" in did


def test_a_stronger_part_stays_within_the_material_that_is_allowed(designed):
    m, d = designed
    most = 1.01*d.info["volume"]
    m = replace(m, problem=replace(m.problem, constraints=replace(m.problem.constraints, max_volume=most)))
    t = strained(d, moved=1.3)
    t.part.checks["volume"] = d.info["volume"]
    new, _ = stronger(m, [t])
    assert np.isclose(new.info["volume"], most)
    t = strained(new, moved=1.3)
    t.part.checks["volume"] = most
    assert stronger(m, [t]) is None                                            # nothing left to add
    t = strained(new, 16.0)
    t.part.checks["volume"] = most
    assert stronger(m, [t]) is None                                            # not even at single places


def test_a_small_miss_is_repaired_and_a_large_one_optimized_again(designed):
    """The optimizer can use what a round has taught to find a better layout, so it gets three rounds for that. But when the stress is less than 10%
    too high, a tenth of a gram at the right places cures it, in a few minutes. The last two rounds always keep the layout."""
    m, d = designed
    kept = lambda t, left: correct(m, [t], left)[2] is not None
    assert [kept(strained(d, 1.3*14, lessons=Lessons.none(m)), left) for left in (4, 3, 2, 1)] == [False, False, True, True]
    assert [kept(strained(d, 1.08*14, lessons=Lessons.none(m)), left) for left in (4, 3, 2, 1)] == [True]*4
    assert not kept(strained(d, moved=1.05, lessons=Lessons.none(m)), 3)       # one more optimization meets this one exactly


def test_a_miss_that_more_material_cannot_cure_goes_back_to_the_optimizer(designed):
    """Thicker members are heavier, and they need no less support when they are printed. So the last rounds
    optimize again when the mass or the overhangs are too large, and when there is no material left to add."""
    m, d = designed
    m, d = replace(m, problem=replace(m.problem, constraints=replace(m.problem.constraints, max_overhang=1.0))), replace(d, info={**d.info, "overhang": 1.0})
    for name in ("max_mass (g)", "max_overhang (mm²)"):
        t = strained(d, 16.0, lessons=Lessons.none(m))
        t.checked.limits.append((name, 1.1, 1.0, False))
        lessons, start, more = correct(m, [t], left=1)
        assert more is None and start is d.rho
    full, t = replace(m, problem=replace(m.problem, constraints=replace(m.problem.constraints, max_volume=d.info["volume"]))), strained(d, 16.0, lessons=Lessons.none(m))
    t.part.checks["volume"] = d.info["volume"]
    lessons, start, more = correct(full, [t], left=1)
    assert more is None and start is d.rho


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


def test_the_optimizer_keeps_a_margin_and_the_part_is_judged_without_it(designed):
    """Without a margin the parts ended within 1% of their limit, and the next small correction of the verifier threw them over it."""
    m, d = designed
    limit = m.problem.constraints.max_stress
    safe = replace(m, problem=replace(m.problem, constraints=replace(m.problem.constraints, margin=0.05)))
    checks = [check(LEG, 1.2*limit)]
    for lessons in Lessons.none(m), learn(m, d, checks, Lessons.none(m)):                         # in the first round and in all others
        assert taught(m, lessons).problem.constraints.max_stress == limit
        assert np.isclose(taught(safe, lessons).problem.constraints.max_stress, 0.95*limit)
    assert np.array_equal(learn(safe, d, checks, Lessons.none(m)).known, learn(m, d, checks, Lessons.none(m)).known, equal_nan=True)
    assert safe.problem.constraints.max_stress == limit                           # what the finished part is judged by


def test_the_margin_is_named_in_the_log_and_in_the_report(tmp_path):
    """Notes are in both. Without this one nobody can tell why a part ends 5% below its limit."""
    said = []
    _, notes = pipeline.check(write_problem(tmp_path, constraints={"max_stress": 40, "margin": "5%"}), log=said.append)
    assert any("margin of 5%" in n and "38 of 40 MPa" in n and "judged by the full" in n for n in notes) and "margin of 5%" in " ".join(said)


def test_repairs_go_down_to_the_margin():
    m, safe, part = COARSE, coarse(margin=0.05), bracket()
    v = verified(part, [check(LEG, 0.96*14)])
    assert repair(m, part, v) is None and len(repair(safe, part, v).places) == 1            # 96% of the limit is above 95%, not above 97%
    v = verified(part, [check(LEG, 1.05*14)])
    assert np.isclose(repair(safe, part, v).added[0]/repair(m, part, v).added[0], (1.05/0.95 - 1)/(1.05/AIM - 1), rtol=1e-3)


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


def test_a_wall_that_is_too_thin_in_the_geometry_file_is_reported_at_once(tmp_path):
    """The bore for the upright's steering link once ended 0.2 mm below a sloped surface. Only the CAD file can change that, so
    it should not take a finished part to find out."""
    from conftest import write_plate_step
    from caldera.pipeline import check as look
    said = []
    for depth in (9.4, None):                                            # 0.6 mm of material above the hole, or none
        write_plate_step(tmp_path/"plate.step", depth=depth)
        job = {"geometry": {"file": str(tmp_path/"plate.step"), "mesh_size": 4}, "material": "6061-T6",
               "regions": {"left": {"plane": {"normal": "x", "offset": 0}}, "right": {"plane": {"normal": "x", "offset": 40}}},
               "supports": [{"region": "left"}], "load_cases": {"pull": [{"region": "right", "force": [100, 0, 0]}]},
               "objective": "compliance", "constraints": {"volume_fraction": 0.5}, "manufacturing": {"min_wall": 2}}
        said.append([n for n in look(job, log=quiet)[1] if "wall of" in n])
    assert len(said[0]) == 1 and "0.60 mm" in said[0][0] and "min_wall" in said[0][0] and said[1] == []


def test_a_run_with_an_acceleration_stops_before_the_work(tmp_path):
    p = load_problem(write_problem(tmp_path))
    p.acceleration[next(iter(p.load_cases))] = np.array([0, 0, 1000.0])
    with pytest.raises(ProblemError, match="acceleration.*optimizer"):
        pipeline._run(p, tmp_path, True, 1, lambda *a: None)
