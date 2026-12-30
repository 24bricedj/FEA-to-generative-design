"""The verifier against exact solutions, and against Phase 10's own judgement."""
import copy
from itertools import combinations
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest
from conftest import box_mesh

from caldera.element import add_midpoints, signed_volumes
from caldera.geometry import fill_surface
from caldera.mesh import Mesh, boundary_faces
from caldera.model import build_model
from caldera.part import even_out
from caldera.problem import ProblemError, load_problem
from caldera.verify import Ball, WholePart, children, judge, look_closer, onto, split, unclear, verify

BAR = {"geometry": {"file": "none.vtk"},
       "material": {"name": "steel", "E": 200000, "nu": 0.3, "density": 7.8e-3},
       "regions": {"bottom": {"plane": {"normal": "z", "offset": 0}}, "top": {"plane": {"normal": "z", "offset": 40}}},
       "supports": [{"region": "bottom"}],
       "load_cases": {"pull": [{"region": "top", "pressure": -100}]},           # 100 MPa of tension
       "objective": "mass", "constraints": {"max_stress": 300}}


def bar(X, T, **changes):
    d = copy.deepcopy(BAR)
    d.update(changes)
    m = build_model(load_problem(d), Mesh(X, T))
    return m, verify(m.problem, m.nodes, m.tets, m.regions, exclude=m.exclude, log=lambda *a: None)


def inside(ball, P):
    """What a stand-in for a ball has to know besides its readings: which nodes it reads, that its highest value lies inside, and that flat faces hide nothing."""
    ball.stiff, ball.seen, ball.edge = np.zeros(len(ball.where)), np.where(np.linalg.norm(ball.part.X - P, axis=1) < 3.5*ball.part.size)[0], np.zeros(ball.where.shape[:2], bool)


def test_judge_is_the_original_rule():
    from summarize_verification import judge as original
    rng = np.random.default_rng(0)
    for _ in range(200):
        levels = np.cumsum(np.r_[300, rng.normal(10, 15, 2)])
        ours, theirs = judge(levels), original(levels)
        assert np.isclose(ours["upper"], theirs["upper"]) and np.isclose(ours["estimate"], theirs["s_star"])


def test_refinement_is_nested_and_exact():
    X, T = box_mesh((2, 2, 2), (2, 2, 2), jitter=0.3)
    F, _ = boundary_faces(T)
    X2, T2, F2, ends = split(X, T, F)
    assert len(T2) == 8*len(T) and len(F2) == 4*len(F)
    assert np.array_equal(X2[:len(X)], X) and np.allclose(X2[len(X):], X[ends].mean(axis=1))
    V = signed_volumes(X2, T2)
    assert V.min() > 0 and np.isclose(V.sum(), 8)
    assert sorted(map(tuple, np.sort(F2, axis=1).tolist())) == sorted(map(tuple, np.sort(boundary_faces(T2)[0], axis=1).tolist()))


def test_refining_never_turns_a_tet_inside_out():
    """Under a hollow surface the new nodes move into the part. Here they move 0.05, and one of the
    two tets below is only 0.03 high. Nodes that have room arrive exactly where they should."""
    X = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [0.3, 0.3, -0.03], [5, 0, 0], [6, 0, 0], [5, 1, 0], [5.3, 0.3, -0.8]], float)
    T = np.array([[0, 2, 1, 3], [4, 6, 5, 7]])
    X2, T10, ends = add_midpoints(X, T)
    T2, new = children(X2, T10), np.where(np.abs(X2[:, 2]) < 1e-12)[0]
    new = new[new >= len(X)]
    target = X2[new] - [0, 0, 0.05]
    before, moved = signed_volumes(X2, T2), X2.copy()
    moved[new] = target
    assert before.min() > 0 and signed_volumes(moved, T2).min() < 0            # what used to happen
    Y = onto(X2, T2, new, target)
    assert (signed_volumes(Y, T2) >= 0.2*before*(1 - 1e-9)).all()
    free = X2[new][:, 0] > 4
    assert free.sum() == 3 and np.allclose(Y[new[free]], target[free])
    assert (Y[new[~free], 2] < 0).all() and np.array_equal(Y[:len(X)], X)      # the others go as far as they can


def test_uniform_tension_is_exact():
    X, T = box_mesh((4, 4, 16), (10, 10, 40))
    m, v = bar(X, T, supports=[{"region": "bottom", "fix": "z"}, {"region": "edge", "fix": "x"}, {"region": "side", "fix": "y"}],
               regions={**BAR["regions"], "edge": {"plane": {"normal": "x", "offset": 0}}, "side": {"plane": {"normal": "y", "offset": 0}}})
    assert np.isclose(v.peak, 100, rtol=1e-6) and np.isclose(v.finest, 100, rtol=1e-6)
    assert not any(c.growing for c in v.checks)


def test_a_part_that_does_not_fit_into_memory_is_refused(monkeypatch):
    """A part of 4.1 million tets once took 48 GB on a computer with 32. Windows then moves memory to the disk and back for hours,
    and every other program stands still. Here 6000 tets, which need 0.072 GB, meet a computer with 0.05 GB to spare."""
    monkeypatch.setattr("caldera.verify.free_memory_gb", lambda: 0.05)
    with pytest.raises(ProblemError, match="6000 elements.* 0.072 GB of memory, and only 0.05 GB.*part_mesh_size"):
        bar(*box_mesh((5, 5, 40), (5, 5, 40)))


def test_a_crowd_of_tiny_elements_does_not_shrink_the_balls():
    """One spot on the surface of a plate, with two corners 0.000015 mm apart, once got 48,000 of the 68,000 elements of the part. The
    typical size became 0.0001 mm, and a ball of 4.5 such sizes held not a single element."""
    X, T = box_mesh((13, 13, 13), (13.0, 13.0, 13.0))
    step = np.r_[np.arange(9)*0.05, 0.4 + np.arange(1, 6)]                 # 8 fine steps, then 5 of 1 mm: most elements are tiny
    X = step[np.rint(X).astype(int)]
    m = build_model(load_problem(copy.deepcopy(BAR)), Mesh(X*[1, 1, 40/5.4], T))
    even = Mesh(*box_mesh((5, 5, 5), (5, 5, 5*40/5.4)))
    assert np.isclose(WholePart(m.problem, m.nodes, m.tets, m.regions, 4.0).size, even.size, rtol=0.01)


def test_a_surface_right_at_the_edge_of_the_zone_is_read():
    """A solid layer is often as thick as the zone where stress is not read. Then a whole surface lies
    at that distance, and rounding would decide for each of its nodes."""
    m, _ = bar(*box_mesh((3, 3, 8), (10, 10, 40)))
    part = WholePart(m.problem, m.nodes, m.tets, m.regions, 4.0)
    z = np.array([3.0, 3.8, 3.98, 4.0, 4.02])
    ok, _ = part.zones(np.c_[np.full(5, 5.0), np.full(5, 5.0), z])
    assert part.size > 1 and ok.tolist() == [False, False, True, True, True]


def test_a_wide_band_close_to_the_limit_is_not_good_enough():
    """275 MPa computed and "at most 299" is not a clear answer to a limit of 300. Far from the limit, or with a
    narrow band, it is."""
    clear = lambda levels, limit: not unclear(dict(judge(levels), levels=levels), 1.0, limit)
    assert not clear([259.0, 268.0, 275.0], 300) and not clear([259.0, 268.0, 275.0], 320)
    assert clear([259.0, 268.0, 275.0], 400) and clear([262.0, 261.0, 261.0], 262)
    assert clear([259.0, 268.0], 300)                       # two meshes: see the next test


def test_a_reading_below_the_limit_with_its_bound_above_it_is_no_answer():
    """701 MPa computed, "at most 710", and a limit of 706: is that a miss? Another mesh takes seconds and can tell. Another
    round of the optimizer takes half an hour."""
    clear = lambda limit: not unclear(dict(judge([680.0, 694.0, 701.0]), levels=[680.0, 694.0, 701.0]), 1.0, limit)
    assert np.isclose(judge([680, 694, 701])["upper"], 709.75)
    assert not clear(706) and clear(712) and clear(700)


def test_two_meshes_only_serve_to_rule_a_place_out():
    j = judge([100, 110])
    assert np.isclose(j["upper"], 1.2*110 + 1.25*10/(2**0.5 - 1)) and not j["growing"]
    assert judge([100, 110, 125])["growing"] and not judge([100, 110, 112])["growing"]
    assert judge([481, 495, 501, 511])["growing"] and not judge([481, 495, 501, 511, 515])["growing"]       # irregular: it takes a fifth mesh to show that it settles


def test_a_thin_wall_in_bending():
    """Two layers of elements. With linear tets for the whole part, as in Phases 8 and 10, the
    ball settles neatly on a value that is far too low: the wall is held too stiff, so it bends
    too little. Quadratic tets get it right. Exact: M c/I where the zone that is read begins."""
    X, T = box_mesh((40, 6, 2), (40, 6, 2), jitter=0.0)
    X[:, 1] += 0.15*np.sin(3*X[:, 0])*(X[:, 1] > 0.5)*(X[:, 1] < 5.5)      # not a perfectly regular mesh
    m, v = bar(X, T, regions={"bottom": {"plane": {"normal": "x", "offset": 0}}, "top": {"plane": {"normal": "x", "offset": 40}}},
               load_cases={"bend": [{"region": "top", "force": [0, 0, 20]}]}, stress={"exclude": 7.5})
    exact = 6*20*(40 - 8)/(6*2**2)                                        # the first nodes outside are at x = 8
    assert v.linear_error > 0.3 and v.stiffness_error < 0.03
    assert np.isclose(v.finest, exact, rtol=0.02) and np.isclose(v.estimate, exact, rtol=0.02)
    assert 0.999*exact < v.peak < 1.04*exact
    assert np.isclose(v.compliance["bend"], 20**2*40**3/(3*200000*6*2**3/12), rtol=0.03)           # F^2 L^3/(3 E I)


@pytest.fixture(scope="module")
def cavity():
    """A 12 x 12 x 40 bar with a spherical cavity of radius 2 in it, pulled by 100 MPa."""
    import manifold3d as mf
    solid = mf.Manifold.cube((12, 12, 40)) - mf.Manifold.sphere(2.0, 64).translate((6, 6, 22))
    g = solid.to_mesh64()
    X, F, ref = even_out(np.asarray(g.vert_properties)[:, :3].copy(), np.asarray(g.tri_verts).astype(np.int64),
                         np.ones(solid.num_tri(), np.int64), 1.5, 0.05)
    return bar(*fill_surface(X, F, 1.5))


def test_stress_at_a_spherical_cavity(cavity):
    """Exact, in an infinite body (Southwell and Gough, 1926): axial stress (27 - 15 nu)/(14 - 10 nu)
    and hoop stress (15 nu - 3)/(14 - 10 nu) at the equator, so von Mises = 198.1 MPa. The bar's
    finite width raises that by a few percent (its section is 9% smaller at the cavity)."""
    m, v = cavity
    a, b = (27 - 4.5)/11, (4.5 - 3)/11
    exact = 100*np.sqrt(a*a + b*b - a*b)
    top = max(v.checks, key=lambda c: c.upper)
    assert abs(np.linalg.norm(np.array(top.x) - [6, 6, 22]) - 2) < 0.1                    # found at the cavity
    assert exact < v.estimate < 1.05*exact and v.estimate <= v.peak < 1.06*exact
    assert v.bounded and v.places < 8 and 1 < v.rise < 1.2
    assert v.needed > 1.4                                                                 # the far bar has half the stress of the cavity


def test_new_nodes_in_a_ball_lie_on_the_cavity_and_follow_the_whole_part(cavity):
    m, v = cavity
    part = WholePart(m.problem, m.nodes, m.tets, m.regions, m.exclude)
    b = Ball(part, np.array([6, 6, 24.0]), 4.0)
    n = (b.T.max() + 1)
    before = b.U[:n].copy()
    b.refine()
    r = np.linalg.norm(b.X[:b.T.max() + 1] - [6, 6, 22], axis=1)
    wall = np.unique(b.faces[b.skin[b.first]])
    wall = wall[wall <= b.T.max()]
    assert np.abs(r[wall][r[wall] < 3] - 2).max() < 0.02
    size = np.ptp(before, axis=0).max()
    assert np.abs(b.U[:n] - before).max() < 0.01*size                                     # and the displacements agree


def test_a_sharp_inside_corner_is_reported_as_unbounded():
    X, T = box_mesh((10, 3, 20), (20, 6, 40))
    c = X[T].mean(axis=1)
    T = T[~((c[:, 0] > 10) & (c[:, 2] > 20))]
    used, inv = np.unique(T, return_inverse=True)
    regions = {**BAR["regions"], "top": {"all_of": [{"plane": {"normal": "z", "offset": 40}}]}}
    m, v = bar(X[used], inv.reshape(-1, 4), regions=regions, constraints={"max_stress": 5000})
    worst = max(v.checks, key=lambda c: c.finest)
    assert np.allclose(np.array(worst.x)[[0, 2]], [10, 20], atol=1.0)
    assert worst.growing and len(worst.levels) == 4 and not v.bounded and any("sharp inside corner" in n for n in v.notes)
    assert v.rising == {"max_stress (MPa)": worst.finest}                    # the value to show; worst.upper is no bound


@pytest.mark.parametrize("series, limit, meshes, bounded, met", [
    ([238.0, 238.8, 240.7, 244.0, 246.3], 300, 5, True, True),       # at a tight fillet of the engine mount: settles late
    ([238.0, 239.0, 240.6, 243.2, 247.4], 300, 5, False, False),     # speeds up for good
    ([256.4, 270.9, 282.8, 288.0, 290.2], 300, 4, True, True),       # three meshes leave 283 to 319, so the limit lies in between
    ([256.4, 270.9, 282.8, 288.0, 290.2], 400, 3, True, True)])      # far from the limit, three are enough
def test_a_place_gets_more_meshes_until_the_answer_is_clear(monkeypatch, series, limit, meshes, bounded, met):
    """Measured readings instead of solutions, so this only tests which meshes are asked for."""
    class Readings:
        verdicts = Ball.verdicts

        def __init__(self, part, P, radius):
            self.part, self.peaks, self.where = part, [], np.zeros((1, 1, 3)) + P
            inside(self, P)
            self.refine()

        def refine(self):
            self.peaks.append(np.array([[series[len(self.peaks)]]]))

    monkeypatch.setattr("caldera.verify.Ball", Readings)
    m, v = bar(*box_mesh((3, 3, 8), (10, 10, 40)), constraints={"max_stress": limit})
    assert all(np.allclose(c.levels, series[:meshes]) for c in v.checks)
    assert v.bounded == bounded and v.limits[0][3] == met


def bar_with_two_slots():
    """A bar with a slot in each side, at z = 14 and at z = 28. The four edges at the bottom of the slots are sharp inside corners."""
    X, T = box_mesh((10, 3, 20), (20, 6, 40))
    x, _, z = X[T].mean(axis=1).T
    T = T[~((x > 14) & (abs(z - 14) < 2) | (x < 6) & (abs(z - 28) < 2))]
    used, inv = np.unique(T, return_inverse=True)
    return X[used], inv.reshape(-1, 4)


def readings(series):
    """In place of a ball: series(place) gives the readings on finer and finer meshes there, so a test can use ones that were measured on a real part."""
    class Readings:
        verdicts = Ball.verdicts

        def __init__(self, part, P, radius):
            self.part, self.peaks, self.where, self.levels = part, [], np.zeros((1, 1, 3)) + P, series(P)
            inside(self, P)
            self.refine()

        def refine(self):
            self.peaks.append(np.array([[self.levels[len(self.peaks)]]]))
    return Readings


SLIT = [792.0, 7725.0, 7261.0, 8134.0, 9100.0]                  # SimJEB's design 454, at a slit of 0.1 mm in its surface (the last one is made up)
CORNER = [719.0, 1100.0, 1330.0, 1608.0, 1960.0]                # the same design, at a real sharp corner
CALM = [500.0, 520.0, 527.0, 530.0, 531.0]
at_slit, at_corner = (lambda P: P[0] > 9 and abs(P[2] - 14) < 5), (lambda P: P[0] < 11 and abs(P[2] - 28) < 5)          # one at each slot


def test_a_slit_is_not_called_settled(monkeypatch):
    """The first step there is the largest of all, so the last one looked harmless: "at most 10,828 MPa", settled, without a remark.
    But the steps do not shrink, and the surface has a sharp inside fold there, where the exact stress is infinite."""
    monkeypatch.setattr("caldera.verify.Ball", readings(lambda P: SLIT if at_slit(P) else CALM))
    lines = []
    m = build_model(load_problem({**copy.deepcopy(BAR), "constraints": {"max_stress": 706}}), Mesh(*bar_with_two_slots()))
    v = verify(m.problem, m.nodes, m.tets, m.regions, exclude=m.exclude, log=lines.append)
    assert any("8134 and not settled after 4 meshes" in s for s in lines) and not any("at most 8" in s or "at most 1" in s for s in lines)
    assert any(at_slit(c.x) for c in v.checks) and not v.bounded
    assert v.rising == {"max_stress (MPa)": 8134.0} and any("sharp inside corner" in n and "8134" in n for n in v.notes)


def test_steps_that_shrink_settle_beside_a_sharp_corner_too(monkeypatch):
    """A fold alone proves nothing: stress that runs along it does not see it."""
    monkeypatch.setattr("caldera.verify.Ball", readings(lambda P: CALM))
    m, v = bar(*bar_with_two_slots(), constraints={"max_stress": 706})
    assert v.bounded and not v.notes and v.limits[0][3]


@pytest.mark.parametrize("limit", [706, 5000])
def test_a_false_peak_does_not_hide_other_corners(monkeypatch, limit):
    """Only what rose above 60% of the highest value was reported. The slit's 10,828 MPa hid real corners at 1,608 MPa that were still rising."""
    monkeypatch.setattr("caldera.verify.Ball", readings(lambda P: SLIT if at_slit(P) else CORNER if at_corner(P) else CALM))
    m, v = bar(*bar_with_two_slots(), constraints={"max_stress": limit})
    assert any(at_corner(c.x) for c in v.checks) and any("1608" in n for n in v.notes)


@pytest.mark.parametrize("zone, hottest", [("bottom", 116.4), ("top", 191.9)])                      # at z = 20 and at z = 76
def test_every_limit_gets_a_search_of_its_own(zone, hottest):
    """A tapered bar: 100 MPa at the thick end, 200 at the thin one. It misses its limit of 135 MPa. Close to one of its ends another limit
    holds. When one limit was missed, the search was over, and nobody had looked at the other: near the thick end there was no
    line for it at all, and near the thin end a number that is too low, from a ball that happened to reach into that zone."""
    X, T = box_mesh((2, 2, 32), (5, 5, 80), jitter=0.0)
    X[:, :2] = 2.5 + (X[:, :2] - 2.5)*(1 - 0.293*X[:, 2:]/80)
    m, v = bar(X, T, regions={**BAR["regions"], "top": {"plane": {"normal": "z", "offset": 80}}}, constraints={"max_stress": 135},
               load_cases={"pull": [{"region": "top", "pressure": -200}]}, stress={"exclude": 4, "joints": [{"region": zone, "within": 20, "max_stress": 2000}]})
    found = {name: value for name, value, *_ in v.limits}
    assert hottest <= found.get(f"max_stress near {zone} (MPa)", 0) < 1.1*hottest


def test_a_limit_that_nothing_is_read_for_is_named():
    """All that is close to this joint is also so close to the load that stress is not read there. The limit just did not appear."""
    m, v = bar(*box_mesh((2, 2, 8), (10, 10, 40)), stress={"exclude": 6, "joints": [{"region": "top", "within": 5, "max_stress": 200}]})
    assert [name for name, *_ in v.limits] == ["max_stress (MPa)"]
    assert any("near top" in n and "200" in n and "not checked" in n for n in v.notes)


def test_smaller_balls_agree_with_the_larger_one(cavity):
    """The closer the cut comes to the peak, the lower a ball reads, but the step from one mesh to
    the next is the same. So a smaller ball may add its last step to what the larger one has read."""
    m, v = cavity
    part = WholePart(m.problem, m.nodes, m.tets, m.regions, m.exclude)
    x, key = np.array(max(v.checks, key=lambda c: c.upper).x), (0, 0)
    ball = Ball(part, x, 4.5)
    ball.refine()
    found = {key: ball.verdicts()[key]}
    look_closer(part, found, lambda key, v: len(v["levels"]) < 3)
    ball.refine()
    assert len(found[key]["levels"]) == 3 and np.allclose(found[key]["levels"], ball.verdicts()[key]["levels"], rtol=2e-3)


def test_load_cases_with_their_peaks_side_by_side_share_one_ball(monkeypatch):
    """A GE bracket with ten load cases got up to six balls for the fourth mesh of one place, all around nearly the same point, a minute for each place.
    One around the hottest peak does for all that lie in the inner half of the zone that it reads."""
    made = []

    class Counted:
        def __init__(self, part, x, radius):
            made.append((radius, x.tolist()))
            self.peaks, self.where = [np.zeros((3, 1))], np.zeros((3, 1, 3))

        def refine(self):
            self.peaks.append(self.peaks[-1] + 1)
    monkeypatch.setattr("caldera.verify.Ball", Counted)
    monkeypatch.setattr("caldera.verify._sharp_inside_corner", lambda part, x: False)
    place = lambda top, x: dict(judge([top - 9, top - 4, top]), levels=[top - 9.0, top - 4.0, top], x=x, h=0.5, stiff=0.0)
    found = {(0, 0): place(90.0, [1.4, 0, 0]), (1, 0): place(100.0, [0, 0, 0]), (2, 0): place(80.0, [6.0, 0, 0])}
    look_closer(SimpleNamespace(size=2.0), found, lambda key, v: len(v["levels"]) < 4)
    assert made == [(2.5, [0, 0, 0]), (2.5, [6.0, 0, 0])]                      # 1.4 mm are 0.7 elements, 6 mm are three
    assert [v["levels"][-1] for v in found.values()] == [91, 101, 81]


def test_a_ball_beside_the_peak_reads_the_same_step(cavity):
    m, v = cavity
    part = WholePart(m.problem, m.nodes, m.tets, m.regions, m.exclude)
    x, steps = np.array(max(v.checks, key=lambda c: c.upper).x), []
    for beside in ([0, 0, 0], [0, 0, 0.75], [0, 0, -0.75]):
        ball = Ball(part, x + np.array(beside)*part.size, 2.5)
        ball.refine()
        ball.refine()
        steps.append(ball.peaks[-1][0, 0] - ball.peaks[-2][0, 0])
    assert np.allclose(steps, steps[0], atol=0.003*200)                        # 0.3% of the stress


def test_nothing_counts_as_over_its_limit_on_the_word_of_two_meshes():
    """A tapered bar: 100 MPa at the thick end, 200 at the thin one. The bound from two meshes lies
    20% and more above the truth. That is good enough to see that the peak is elsewhere, but not
    to say that a place with 120 MPa misses a limit of 135."""
    X, T = box_mesh((2, 2, 32), (5, 5, 80), jitter=0.0)
    X[:, :2] = 2.5 + (X[:, :2] - 2.5)*(1 - 0.293*X[:, 2:]/80)
    d = copy.deepcopy(BAR)
    d.update(regions={**BAR["regions"], "top": {"plane": {"normal": "z", "offset": 80}}}, constraints={"max_stress": 135},
             load_cases={"pull": [{"region": "top", "pressure": -200}]})
    m = build_model(load_problem(d), Mesh(X, T))
    v = verify(m.problem, m.nodes, m.tets, m.regions, exclude=m.exclude, per_case=8, log=lambda *a: None)
    exact = lambda c: 200*(1 - 0.293)**2/(1 - 0.293*c.x[2]/80)**2
    fine = [c for c in v.checks if exact(c) < 0.95*135]
    assert v.peak > 180 and fine and all(c.upper < 135 for c in fine)
    assert all(len(c.levels) > 2 for c in v.checks if c.upper > c.limit)


def test_a_place_that_the_whole_part_reads_far_too_low_is_found():
    """A long smooth cavity with 144 MPa beside it, and a tiny one that the mesh of the whole part hardly sees: it reads
    117 MPa there, and finer meshes find more than 230. The other places are read right to 1%, so nothing warns of it.

    The mesh is stored, because MMG and TetGen make another one on Linux. This tests how the verifier searches on this mesh. It does
    not find the tiny cavity on every mesh when it starts from one place only: break-testing/tiny_cavity.py counts how often."""
    with np.load(Path(__file__).with_name("data")/"tiny_cavity.npz") as f:
        X, T = f["nodes"], f["tets"].astype(np.int64)
    m = build_model(load_problem(copy.deepcopy(BAR)), Mesh(X, T))
    v = verify(m.problem, m.nodes, m.tets, m.regions, exclude=m.exclude, per_case=1, log=lambda *a: None)
    worst = max(v.checks, key=lambda c: c.upper)
    assert np.linalg.norm(np.array(worst.x) - [6, 6, 28]) < 1 and worst.finest > 198               # a round one would have 198
    assert v.rise > 2 and v.places == 3                                                              # it misses the limit, so the search ends here


def test_a_reading_is_not_trusted_where_the_stress_jumps_from_element_to_element():
    """The same bar on another mesh. It reads 117 MPa at the tiny cavity. Even 1.4 times that is less than the 188 MPa that the long cavity has at
    most, so the search was over after one place: "at most 188 MPa". Finer meshes find 269 at the tiny one, and still more after that. The whole
    part's own solution gives it away: the stress jumps there from one element to the next by more than it is itself."""
    with np.load(Path(__file__).with_name("data")/"tiny_cavity_missed.npz") as f:
        X, T = f["nodes"], f["tets"].astype(np.int64)
    m = build_model(load_problem(copy.deepcopy(BAR)), Mesh(X, T))
    v = verify(m.problem, m.nodes, m.tets, m.regions, exclude=m.exclude, per_case=1, log=lambda *a: None)
    tiny = [c for c in v.checks if np.linalg.norm(np.array(c.x) - [6, 6, 28]) < 1]
    assert tiny and tiny[0].levels[2] > 250


def test_a_plain_miss_is_not_hidden_behind_a_lower_stress_that_still_rises():
    """A GE bracket had 760 of 706 MPa at one place, and at another 473 MPa that were still rising. The log said "473 and rising"."""
    from caldera.verify import Check, _limits
    problem, name = load_problem({**copy.deepcopy(BAR), "constraints": {"max_stress": 706}}), "max_stress (MPa)"

    def judged(*places):
        checks = [Check(x=[0, 0, 0], why="", case="pull", zone="", limit=706.0, levels=[], h=0.1, finest=finest, estimate=finest, upper=upper, rate=0.5, growing=growing)
                  for finest, upper, growing in places]
        v = SimpleNamespace(checks=checks, peak=max(k.upper for k in checks), rising={}, displacement=[], compliance={})
        return _limits(problem, v, 1.0, 1.0, None, None)[0], v.rising

    miss = (name, 760.0, 706.0, False)
    assert judged((750.0, 760.0, False), (473.0, 640.0, True)) == (miss, {})
    assert judged((750.0, 760.0, False), (473.0, 900.0, True)) == (miss, {})                      # 900 is an extrapolation that means nothing
    assert judged((750.0, 760.0, False), (1590.0, 2513.0, True))[1] == {name: 1590.0}
    row, rising = judged((600.0, 650.0, False), (473.0, 640.0, True))                             # nothing else is wrong
    assert not row[3] and rising == {name: 473.0}


def test_limits_are_judged_with_the_verified_number(cavity):
    m, v = cavity
    (name, value, limit, ok), = [r for r in v.limits if r[0].startswith("max_stress")]
    assert np.isclose(value, v.peak) and limit == 300 and ok
    z = m.nodes[:, 2]                                                          # stress is not read next to the support and the load
    assert np.isnan(v.allowed[(z < 1) | (z > 39)]).all() and (v.allowed[(z > 15) & (z < 25)] == 300).all() and v.allowed.shape == (len(z), 1)


# ------------------------------------------------------------------ fewer load cases, or more
def tapered(jitter=0.0, **changes):
    """A bar that gets thinner towards its top at z = 80: 100 MPa at the bottom and 200 at the top under a pull of 200 MPa."""
    X, T = box_mesh((2, 2, 32), (5, 5, 80), jitter=jitter)
    X[:, :2] = 2.5 + (X[:, :2] - 2.5)*(1 - 0.293*X[:, 2:]/80)
    d = {**copy.deepcopy(BAR), "regions": {**BAR["regions"], "top": {"plane": {"normal": "z", "offset": 80}}, "tip": {"all_of": [{"box": [[-1, -1, 62], [6, 6, 79.9]]}]}}, **changes}
    return d, X, T


def with_cases(d, X, T, names, **how):
    """What the verifier says about the same part when only these load cases exist."""
    m = build_model(load_problem({**copy.deepcopy(d), "load_cases": {n: copy.deepcopy(d["load_cases"][n]) for n in names}}), Mesh(X, T))
    return verify(m.problem, m.nodes, m.tets, m.regions, exclude=m.exclude, log=lambda *a: None, **how)


def readings_per_case(series):
    """Like `readings`, but every load case has its own: series(case, place)."""
    class Readings:
        verdicts = Ball.verdicts

        def __init__(self, part, P, radius):
            self.part, self.peaks, self.where = part, [], np.zeros((len(part.cases), 1, 3)) + P
            inside(self, P)
            self.levels = [series(case, P) for case in part.cases]
            self.refine()

        def refine(self):
            self.peaks.append(np.array([[q[len(self.peaks)]] for q in self.levels]))
    return Readings


PULL, BEND, TWIST = [{"region": "top", "pressure": -200}], [{"region": "top", "force": [40, 0, 0]}], [{"region": "top", "moment": [0, 0, 2000]}]
missed = lambda v: {name for name, _, _, met in v.limits if not met}


def test_fewer_load_cases_never_give_a_worse_verdict(monkeypatch):
    """Two GE brackets met every limit under ten load cases and missed one under four of the same ten (27 December 2026). Taking loads away cannot
    make a part worse. Here the readings are random, some settle and some do not, and every part of the three load cases is asked."""
    def series(case, P):
        """At one place in seven the steps grow and at the others they shrink. Every load case has a strength of its own."""
        strength = np.random.default_rng([seed, *case.encode()]).uniform(0.4, 0.92)*706
        r = np.random.default_rng([seed, *case.encode(), *np.round(100*P).astype(int).tolist()])
        first = strength*r.uniform(0.6, 1)
        grows = r.uniform(1.1, 1.5) if r.random() < 1/7 else r.uniform(0.2, 0.6)
        return np.cumsum(np.r_[first, first*r.uniform(0.006, 0.012)*grows**np.arange(4)]).tolist()

    monkeypatch.setattr("caldera.verify.Ball", readings_per_case(series))
    d, X, T = tapered(load_cases={"pull": PULL, "bend": BEND, "twist": TWIST}, constraints={"max_stress": 706})
    wrong, verdicts = [], []
    for seed in range(8):
        says = {names: missed(with_cases(d, X, T, names)) for n in (1, 2, 3) for names in combinations(d["load_cases"], n)}
        verdicts += says.values()
        wrong += [f"seed {seed}: {few} alone miss a limit, {more} meet it" for few in says for more in says if set(few) < set(more) and not says[few] <= says[more]]
    assert 0.2 < np.mean([bool(v) for v in verdicts]) < 0.8                    # both answers are common, so this tests something
    assert not wrong, f"{len(wrong)} times, first: {wrong[0]}"


def test_a_load_case_does_not_hide_a_stress_that_rises_in_another(monkeypatch):
    """The readings that did it, from the bracket for pulls tilted by 5 degrees. `diagonal left` has 671 MPa at one place. At another one `vertical` reads
    525, 527, 532, 537 MPa and does not settle. But after two meshes it had a bound of 638, less than 671, so nobody looked any further."""
    high, rises, low = [644.7, 647.3, 652.7, 661.7, 665.6], [524.6, 526.7, 531.9, 537.1, 542.7], [200.0, 201.0, 201.2, 201.2, 201.2]
    monkeypatch.setattr("caldera.verify.Ball", readings_per_case(lambda case, P: (high if P[2] > 40 else low) if case == "diagonal left" else rises if P[2] < 40 else low))
    d, X, T = tapered(load_cases={"diagonal left": PULL, "vertical": BEND}, constraints={"max_stress": 706})
    alone, both = with_cases(d, X, T, ["vertical"]), with_cases(d, X, T, ["diagonal left", "vertical"])
    assert missed(alone) == {"max_stress (MPa)"} and alone.rising == {"max_stress (MPa)": 542.7}
    assert missed(both) == {"max_stress (MPa)"} and both.rising == alone.rising and any("'vertical'" in n for n in both.notes)


def test_a_stress_without_a_bound_is_held_against_its_own_load_case():
    """It counts from 60% of the highest stress that settles. That was the highest of all load cases, so a hotter one silenced it."""
    from caldera.verify import Check, unsettled
    check = lambda case, upper, growing: Check(x=[0, 0, 0], why="", case=case, zone="", limit=706.0, levels=[], h=0.1, finest=upper, estimate=upper, upper=upper, rate=0.5, growing=growing)
    calm, rises, hotter = check("a", 500.0, False), check("a", 400.0, True), check("b", 690.0, False)
    assert unsettled([calm, rises]) == [rises]
    assert unsettled([calm, rises, hotter]) == [rises]                          # 60% of 690 is 414


def test_a_weak_load_at_a_sharp_corner_next_to_a_strong_one_elsewhere():
    """Real solutions. A bar with a slot is pulled gently, and in another load case its upper end is pressed together hard. The pull does not settle at the slot."""
    X, T = box_mesh((10, 2, 20), (20, 4, 40))
    x, _, z = X[T].mean(axis=1).T
    used, inv = np.unique(T[~((x > 14) & (abs(z - 10) < 2))], return_inverse=True)
    side = lambda at: {"all_of": [{"plane": {"normal": "x", "offset": at}}, {"box": [[-1, -1, 29.9], [21, 7, 36.1]]}]}
    d = {**copy.deepcopy(BAR), "regions": {**BAR["regions"], "left": side(0), "right": side(20)}, "stress": {"exclude": 4}, "constraints": {"max_stress": 300},
         "load_cases": {"pull": [{"region": "top", "pressure": -8}], "press": [{"region": "left", "pressure": 230}, {"region": "right", "pressure": 230}]}}
    alone, other, both = (with_cases(d, X[used], inv.reshape(-1, 4), names) for names in (["pull"], ["press"], ["pull", "press"]))
    assert missed(alone) and alone.rising["max_stress (MPa)"] < 100 and not missed(other)
    assert missed(both) == missed(alone) and both.rising == alone.rising


def test_stress_is_read_near_a_surface_that_only_another_load_case_uses():
    """No stress is read next to a load, because there it depends on how the load was idealized. But a surface without a load is like any other. Close to
    the thin end the pull makes 192 MPa, too much. A second load case that touches the same end lightly made that invisible, and the bar passed."""
    d, X, T = tapered(constraints={"max_stress": 175}, stress={"exclude": 4}, load_cases={"pull": PULL, "touch": [{"region": "tip", "pressure": 0.01}]})
    assert missed(with_cases(d, X, T, ["pull"])) == {"max_stress (MPa)"}
    both = with_cases(d, X, T, ["pull", "touch"])
    assert missed(both) == {"max_stress (MPa)"} and (np.isnan(both.allowed).sum(axis=0) > 0).all() and np.isnan(both.allowed[:, 1]).sum() > np.isnan(both.allowed[:, 0]).sum()


def test_the_cap_on_the_places_holds_for_each_load_case_by_itself(monkeypatch):
    """A search ends after 150 places. One cap for all load cases together would leave fewer places to a later load case than it gets alone, and the place that
    misses the limit could be one of those that are left out. No test noticed that, until the review of 27 December 2026 asked for it."""
    monkeypatch.setattr("caldera.verify.Ball", readings_per_case(lambda case, P: [50.0, 50.5, 50.6, 50.6, 50.6]))       # so low that every other place could still be higher
    d, X, T = tapered(load_cases={"pull": PULL, "bend": BEND}, constraints={"max_stress": 706})
    together = with_cases(d, X, T, ["pull", "bend"], most=4)
    for case in d["load_cases"]:
        alone = with_cases(d, X, T, [case], most=4)
        assert any("stopped after 4 places" in n for n in alone.notes)
        assert [c.x for c in together.checks if c.case == case] == [c.x for c in alone.checks]


@pytest.mark.parametrize("supports", ["rigid", "ball joints"])
def test_each_load_case_is_judged_as_if_it_were_the_only_one(supports):
    """The same places, meshes and readings, whatever other load cases there are. That is why fewer of them can never be worse."""
    from test_joints import PLATE, UPRIGHT
    if supports == "rigid":
        d, X, T = tapered(jitter=0.2, load_cases={"pull": PULL, "bend": BEND, "twist": TWIST}, constraints={"max_stress": 300})
    else:
        d, (X, T) = {**copy.deepcopy(PLATE), "supports": UPRIGHT}, box_mesh((10, 2, 6), (40, 4, 24), jitter=0.2)
    together = with_cases(d, X, T, list(d["load_cases"]))
    for case in d["load_cases"]:
        alone = with_cases(d, X, T, [case])
        mine, same = [c for c in together.checks if c.case == case], lambda a, b: np.allclose(a, b, rtol=1e-9, atol=1e-9)
        assert [(c.why, c.zone, len(c.levels), c.growing) for c in mine] == [(c.why, c.zone, len(c.levels), c.growing) for c in alone.checks]
        assert all(same(a.x, b.x) and same(a.levels, b.levels) and a.upper >= b.upper*(1 - 1e-9) for a, b in zip(mine, alone.checks))
        assert same(together.compliance[case], alone.compliance[case]) and same(together.stress[case], alone.stress[case])
