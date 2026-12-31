"""
When does a stress count as rising, and is the bound one? The verifier against shapes whose exact stress is known (known_answers.py), and never against a part of this project.

The four rules, written down before the code of the third verifier (break-testing/VERIFIER_FLAWS.md):
1. a true sharp inside corner and a slit count as rising, also in the shadow of a hotter smooth place
2. a smooth fillet or cavity settles, also when its ball ends on the way up to a hotter place
3. fewer load cases never give a worse verdict
4. the bound contains the exact stress
"""
import copy
from types import SimpleNamespace

import known_answers as known
import numpy as np
import pytest
from conftest import box_mesh
from test_verify import BAR, inside

from caldera.element import mises
from caldera.mesh import Mesh, boundary_faces
from caldera.model import build_model
from caldera.problem import load_problem
from caldera.verify import FOLD, SHARP, SURFACE, Ball, WholePart, judge, look_closer, sharp, unsettled, verdict, verify

UNIT = {"load": 1.0}


def scaled(field, to=100.0, at=None, exact=None):
    """The exact solution made so strong that the stress is `to` MPa at a point, or that its highest value is."""
    k = to/(exact or float(mises(field(np.array([at], float)))[0]))
    return lambda X: k*field(X)


def rising_at(v, shape, within=0.75):
    """The places without a bound that matter and lie at the sharp corner of the shape."""
    return [c for c in unsettled(v.checks) if np.hypot(c.x[0] - shape.at[0], c.x[1] - shape.at[1]) < within]


# ------------------------------------------------------------------------------ the answers themselves
def test_the_exact_solutions_are_exact():
    """Free surfaces, balance of forces inside, and the values of the textbooks."""
    y, free = np.linspace(-6, 6, 41), lambda s, n: np.abs(np.c_[s[:, 0]*n[:, 0] + s[:, 3]*n[:, 1], s[:, 3]*n[:, 0] + s[:, 1]*n[:, 1]]).max()

    def balance(stress, X, h=1e-4):
        return np.abs(sum((stress(X + h*e)[:, k] - stress(X - h*e)[:, k])/(2*h) for e, k in zip(np.eye(3), ([0, 3, 5], [3, 1, 4], [5, 4, 2])))).max()
    inside = np.random.default_rng(0).uniform([4, -4, 0], [8, 4, 1], (40, 3))
    for a in ([1.0], [0.6 - 0.5j], [1.0, 0.12, -0.02]):
        s = known.fillet_stress(5.0, a)
        assert free(s(np.c_[2.5 - y**2/10, y, 0*y]), np.c_[np.ones(41), y/5]) < 1e-12 and balance(s, inside) < 1e-7
    assert np.isclose(known.fillet_stress(2.0, [1.0])(np.array([[1.0, 0, 0]]))[0, 1], 2.0)                 # 2 K/sqrt(pi radius), K = sqrt(2 pi) (Creager and Paris)
    for degrees in (225, 270, 330, 356):
        s, b, r = known.corner_stress(degrees, [1.0, 0.7 if degrees > 257.5 else 0]), np.radians(degrees/2), np.linspace(0.1, 5, 20)
        for side in (1, -1):
            assert free(s(np.c_[r*np.cos(b), side*r*np.sin(b), 0*r]), np.tile([-np.sin(b), side*np.cos(b)], (20, 1))) < 1e-10
        assert balance(s, inside) < 1e-7
    assert np.isclose(known.exponent(270), 0.5445, atol=1e-4) and np.isclose(known.exponent(270, True), 0.9085, atol=1e-4) and np.isclose(known.exponent(359.99), 0.5, atol=1e-4)
    s = known.cavity_stress(2.0, np.diag([0, 0, 100.0]))
    assert np.allclose(s(np.array([[2.0, 0, 0]]))[0, 1:3], [100*(15*0.3 - 3)/11, 100*(27 - 15*0.3)/11]) and balance(s, inside) < 1e-5           # Southwell and Gough


# ------------------------------------------------------------------------------ 1. true corners
SLOW = pytest.mark.slow                                                      # minutes each. break-testing/known_shapes.py has many more meshes of each


def test_steps_that_do_not_get_smaller_have_no_bound():
    """At the point of a pit the last step was not the largest, by 0.2 MPa, and that was enough for "at most 255"."""
    for levels in ([105.6, 126.6, 152.0, 177.2], [80.0, 100.0, 104.0, 107.9], [96.0, 98.0, 99.8]):
        assert judge(levels)["growing"], levels
    for levels in ([92.0, 98.0, 100.0, 100.6], [100.0, 99.0, 99.8, 100.1], [96.0, 98.0, 99.2]):
        assert not judge(levels)["growing"], levels


def test_a_place_that_settles_slowly_gets_a_wider_bound():
    """Readings that go to 100 MPa, with steps that get smaller by the same factor every time. The band takes for granted that this factor is at most 0.71. With 0.85 it ended at 97.7 MPa."""
    smooth, stress = SimpleNamespace(folds=None), lambda factor: [100 - 8*factor**k for k in range(4)]
    for factor in (0.5, 0.6, 0.7, 0.75, 0.8, 0.85):
        v = verdict(smooth, stress(factor), [0.0, 0, 0], 0.1, 0.0)
        assert not v["growing"] and v["upper"] >= 100, (factor, v["upper"])
        assert factor > 0.71 or v["upper"] == judge(stress(factor))["upper"]                                 # nothing changes where the band was right
    assert judge(stress(0.85))["upper"] < 98
    for factor in (0.9, 0.99, 1.1, 1.4):                                                                     # that slow, or faster and faster: no bound
        assert verdict(smooth, np.cumsum([92, 1, factor, factor**2, factor**3]).tolist(), [0.0, 0, 0], 0.1, 0.0)["growing"], factor


def test_at_a_sharp_fold_nothing_settles():
    """The readings of a corner that is pulled along its edge, and only a little across it: the exact stress is infinite, and four meshes looked settled."""
    part = whole(shape := known.corner(270), scaled(shape.stress([1.0, 0]), at=[1, 0, 0]))
    for levels in ([97.5, 96.8, 99.6, 99.9], [100.0, 100.0, 100.0, 100.0]):
        assert verdict(part, levels, [0.0, 0, 3.0], 0.1, 0.0, fold=True)["growing"] and not verdict(part, levels, [0.0, 0, 3.0], 0.1, 0.0)["growing"]


@pytest.mark.parametrize("shape, degrees", [pytest.param(("corner", 213), 33, id="taper without a fillet"), pytest.param(("corner", 200), 20, marks=SLOW, id="flat taper"), pytest.param(("corner", 270), 90, id="corner of an L"),
                                            pytest.param(("pit", 8), 62, id="point of a pit"), pytest.param(("pit", 10, 140, 1.5), 40, marks=SLOW, id="point of a flat pit")])
def test_where_the_exact_stress_has_no_end_is_seen_in_the_surface(shape, degrees):
    """A fold counts if it is sharp, or if all of it happens at one edge between flat faces. The point of a pit counts too: the surface rises steeply around it in every direction, and no edge there has to fold much."""
    shape = getattr(known, shape[0])(*shape[1:])
    at, turn = sharp(shape.X, boundary_faces(shape.T)[0])
    here = np.hypot(at[:, 0] - shape.at[0], at[:, 1] - shape.at[1]) < 1e-3
    assert here.any() and here.all() and np.allclose(turn[here], degrees, atol=0.15*degrees)


@pytest.mark.parametrize("shape", [("fillet", 2.0), ("cavity", 2.0), pytest.param(("neck", 0.6, 2.0), marks=SLOW), pytest.param(("neck", 2.0, 2.0), marks=SLOW), pytest.param(("fillet", 3.0), marks=SLOW), pytest.param(("fillet", 18.0), marks=SLOW)])
def test_a_round_hollow_has_no_sharp_fold(shape):
    """With elements of 1 mm. It folds a little at every edge, and that is only the mesh."""
    shape = getattr(known, shape[0])(*shape[1:])
    assert len(sharp(shape.X, boundary_faces(shape.T)[0])[0]) == 0


@SLOW
def test_a_corner_that_is_pulled_along_its_edge_rises():
    shape = known.edge(270)
    across = scaled(shape.stress([1.0, 0]), to=2.0, at=[1.0, 0, 0])
    v = known.judged(shape, {"load": lambda X: across(X) + np.array([0, 0, 100.0, 0, 0, 0])}, limit=105.0)
    assert not v.bounded and rising_at(v, shape)


@SLOW
def test_the_point_of_a_pit_rises():
    """It is sharp without being a fold: none of the 8 facets around it meets the next one at more than 25 degrees."""
    shape = known.pit()
    v = known.judged(shape, {"load": lambda X: np.tile([50.0, 50, 0, 0, 0, 0], (len(X), 1))}, limit=300.0)
    assert not v.bounded and any(np.linalg.norm(c.x - shape.at) < 0.75 for c in unsettled(v.checks))


def test_the_search_goes_on_at_folds_that_look_cold(monkeypatch):
    """A hole with 8 sharp corners, 5 mm behind a groove and outside of every ball there. Its corners read 43 MPa on the whole part, and the search only asked for places that can beat the 100 MPa of the groove.
    Finer meshes read 41, 54, 66, 82 MPa, without an end. Stand-ins for the balls: here only the places count that they are asked for."""
    shape = known.shadow(1.0, 5.3, 1.85, corners=8)
    double, made = staged(lambda P: ([100.0, 100.1, 100.1, 100.1, 100.1], None))
    m, loads = known.part(shape, {"load": scaled(shape.stress([1.0]), at=[0.5, 0, 0])}, limit=110.0)
    monkeypatch.setattr("caldera.verify.supports_and_loads", loads)
    monkeypatch.setattr("caldera.verify.Ball", double)
    verify(m.problem, m.nodes, m.tets, m.regions, exclude=m.exclude, log=lambda *a: None)
    assert any(np.hypot(p[0] - shape.at[0], p[1]) < 1.5 for _, p, _ in made)


@SLOW
def test_a_corner_far_behind_a_hotter_groove_rises():
    shape = known.shadow(1.0, 5.3, 1.85, corners=8)
    v = known.judged(shape, {"load": scaled(shape.stress([1.0]), at=[0.5, 0, 0])}, limit=110.0)
    assert not v.bounded and rising_at(v, shape, 1.5)


@pytest.mark.parametrize("degrees, load", [pytest.param(213, [1.0, 0], marks=SLOW, id="taper without a fillet"), pytest.param(225, [1.0, 0], marks=SLOW, id="obtuse corner"), pytest.param(270, [0.4, 1.0], id="corner of an L, sheared"), pytest.param(356, [1.0, 0], id="slit")])
def test_a_true_sharp_corner_rises(degrees, load):
    shape = known.corner(degrees, half=6.0, thick=4.0)
    v = known.judged(shape, {"load": scaled(shape.stress(load), at=[1, 0, 0])}, limit=5000)
    assert not v.bounded and rising_at(v, shape) and not v.limits[0][3]


@SLOW
def test_a_slit_with_a_square_end_rises():
    shape = known.slot(0.3, half=6.0, thick=4.0)
    v = known.judged(shape, {"load": scaled(shape.stress([1.0, 0]), at=[1, 0, 0])}, limit=5000)
    assert not v.bounded and rising_at(v, shape)


@SLOW
def test_a_sharp_corner_in_the_shadow_of_a_hotter_smooth_place_rises():
    """A groove with 100 MPa at its bottom, and 2 mm behind it a square hole of 0.8 mm. On the first meshes the four sharp corners of the hole read less than the
    groove. The ball around the groove covers them, and its highest value settles: "at most 101 MPa". But the exact stress at the corners is infinite."""
    shape = known.shadow(2.0, 2.5, 0.6)
    v = known.judged(shape, {"load": scaled(shape.stress([1.0]), at=[1, 0, 0])}, limit=5000)
    assert not v.bounded and rising_at(v, shape)


def test_a_ball_around_a_hot_smooth_place_does_not_hide_a_corner():
    """The same shape as above, and only the ball that hid the corners. By itself its highest value settles, and that was all the verifier looked at. Beside it now stands what the ball reads
    at the corners, and the verdict there: it rises, because the surface folds sharply. The readings alone would not say so on every mesh. On that of Linux, and on 4 of 6 made on
    Windows, they look settled at this same corner (flaw 15 in break-testing/VERIFIER_FLAWS.md)."""
    shape = known.shadow(2.0, 2.5, 0.6)
    part = whole(shape, scaled(shape.stress([1.0]), at=[1, 0, 0]))
    ball = Ball(part, np.array([1.0, 0, 3.0]), 4.5)
    ball.refine()
    ball.refine()
    smooth, corner = (ball.verdicts()[0, z] for z in (0, 1))
    assert not judge(smooth["levels"])["growing"] and corner["growing"] and part.fold(corner["x"]) > SHARP
    assert np.hypot(corner["x"][0] - shape.at[0], corner["x"][1]) < 0.75 and np.hypot(smooth["x"][0] - 1, smooth["x"][1]) < 0.75


def test_a_sharp_fold_has_a_reading_of_its_own():
    """Next to the highest value of everything else in the ball."""
    shape = known.corner(270, half=6.0, thick=4.0)
    part = whole(shape, scaled(shape.stress([1.0, 0]), at=[1, 0, 0]))
    ball = Ball(part, np.array([2.5, 0, 2.0]), 4.5)
    ball.refine()
    away, fold = ball.peaks[-1][0]
    x_away, x_fold = ball.where[0]
    assert np.hypot(*x_fold[:2]) < 1e-6 and fold > away and np.hypot(*x_away[:2]) > FOLD*part.size
    smooth = known.fillet(3.0, half=6.0, thick=4.0)
    assert np.isnan(Ball(whole(smooth, scaled(smooth.stress([1.0]), at=[1.5, 0, 0])), np.array([1.5, 0, 2.0]), 4.5).peaks[0][0, 1])                              # no fold, no reading


# ------------------------------------------------------------------------------ 2. and 4. smooth places
@pytest.mark.parametrize("shape, load", [pytest.param(("fillet", 2.0), [1.0], marks=SLOW, id="tight fillet"), pytest.param(("fillet", 3.0), [1.0], id="fillet"),
                                         pytest.param(("fillet", 7.0), [0.6 - 0.5j], id="sheared fillet"), pytest.param(("fillet", 12.0), [1.0, 0.12, -0.02], marks=SLOW, id="wide fillet"),
                                         pytest.param(("fillet", 18.0), [0.6 - 0.5j], marks=SLOW, id="a long way up"), pytest.param(("cavity", 2.0), [[0, 0, 0], [0, 0, 0], [0, 0, 1.0]], marks=SLOW, id="cavity pulled"),
                                         pytest.param(("cavity", 2.0), [[1.0, 0.3, 0], [0.3, -0.7, 0.2], [0, 0.2, 0.1]], marks=SLOW, id="cavity sheared")])
def test_a_smooth_place_settles_and_the_bound_contains_the_exact_stress(shape, load):
    """At every place that is named, and for the whole part. The limit lies 5% above the exact highest stress, so the part has to pass."""
    kind, radius = shape
    shape = getattr(known, kind)(radius)
    field = shape.stress(np.array(load) if kind == "cavity" else load)
    if kind == "cavity":
        n = np.random.default_rng(1).normal(size=(100_000, 3))
        exact = float(mises(field(radius*n/np.linalg.norm(n, axis=1)[:, None])).max())
    else:
        exact = known.highest(shape, field)
    field = scaled(field, exact=exact)
    v = known.judged(shape, {"load": field}, limit=105.0)
    assert v.bounded and v.limits[0][3] and 100 <= v.peak
    there = mises(field(np.array([c.x for c in v.checks])))
    low = [(c.x, c.levels, round(c.upper, 2), round(float(s), 2)) for c, s in zip(v.checks, there) if s > c.upper]
    assert not low, f"at {len(low)} of {len(v.checks)} places the exact stress lies above the bound, first: {low[0]}"


def whole(shape, field):
    """The whole part of the verifier, for one load case."""
    m, loads = known.part(shape, {"load": field})
    with known.mock.patch("caldera.verify.supports_and_loads", loads):
        return WholePart(m.problem, m.nodes, m.tets, m.regions, m.exclude)


@pytest.mark.parametrize("thick, radius", [(2.0, 6.0), (3.0, 12.0)])
def test_a_thin_neck_is_not_read_too_low(thick, radius):
    """The whole part has flat faces, so a hollow surface is a little too thick there, and in a thin wall that counts. Its displacements, on which every ball hangs, are too small.
    Bent, such a neck read 0.4 to 1.0% too little, on four meshes too. The bound has to pay for it."""
    shape = known.neck(thick, radius)
    field = shape.stress([0, 1.0])
    exact = known.highest(shape, field)
    v = known.judged(shape, {"load": scaled(field, exact=exact)}, limit=105.0)
    there = mises(100/exact*field(np.array([c.x for c in v.checks])))
    assert v.bounded and v.limits[0][3] and v.peak >= 100 and max(c.finest for c in v.checks) < 100
    assert all(s <= c.upper for c, s in zip(v.checks, there))


def test_a_ball_measures_how_much_too_stiff_the_whole_part_is():
    """The energy on its first mesh is that of the whole part. On finer ones it is lower, and the share that is lost is missing in the stress of a wall that carries a given load."""
    m = build_model(load_problem(copy.deepcopy(BAR)), Mesh(*box_mesh((3, 3, 8), (10, 10, 40))))
    part = WholePart(m.problem, m.nodes, m.tets, m.regions, m.exclude)
    assert np.allclose(part.energy.sum(axis=0), list(part.compliance.values()), rtol=1e-5)
    ball = Ball(part, np.array([5.0, 5.0, 20.0]), 4.5)
    assert ball.stiff[0] == 0
    ball.refine()
    assert ball.stiff[0] < 0.002                                             # a plain bar, all surfaces are flat. The little that is left comes from its clamped end
    neck = known.neck(3.0, 6.0)
    part = whole(neck, scaled(neck.stress([0, 1.0]), at=[0, 1.5, 0]))
    ball = Ball(part, np.array([0, 1.5, 3.0]), 4.5)
    ball.refine()
    ball.refine()
    assert 0.004 < ball.stiff[0] - SURFACE < 0.015                           # 0.4 and 0.6% were missing on two meshes


@pytest.mark.parametrize("thick, radius", [(0.6, 2.0), (1.0, 3.0), (2.0, 6.0)])
def test_the_bound_of_a_thin_wall_needs_no_help_from_the_rest_of_the_part(thick, radius):
    """The error of the whole part's stiffness is an average over the whole part. As the arm of a heavy block, such a bent neck got nothing from it: "at most 96.1 MPa" where the exact stress is 100.
    So the ball alone has to pay for what is missing."""
    neck = known.neck(thick, radius)
    field = neck.stress([0, 1.0])
    part = whole(neck, scaled(field, exact=known.highest(neck, field)))
    ball = Ball(part, np.array([0, thick/2, 3.0]), 4.5)
    ball.refine()
    ball.refine()
    v = ball.verdicts()[0, 0]
    assert v["finest"] < 100 <= v["upper"] < 125, (v["levels"], v["upper"], v["stiff"])


def test_a_ball_knows_that_its_highest_value_lies_at_its_edge():
    """Centred at the bottom of a groove, the hottest line of it, a ball has its highest value inside. Centred 4.5 mm up the flank it ends 1 mm from the bottom, and the stress climbs until there."""
    shape = known.fillet(4.5, half=8.0)
    part = whole(shape, scaled(shape.stress([1.0]), at=[2.25, 0, 0]))
    at = lambda y: part.X[np.linalg.norm(part.X - [2.25 - y*y/9, y, 3.0], axis=1).argmin()]
    for y, edge in ((0.0, False), (4.6, True)):
        ball = Ball(part, at(y), 4.5)
        ball.refine()
        ball.refine()
        assert ball.edge[0, 0] == edge, f"centred at y = {y}, highest value at {ball.where[0, 0].round(2)}"


# ------------------------------------------------------------------------------ which balls are asked for
def staged(answers):
    """In place of a ball: answers(place) gives its readings mesh by mesh, and where its highest value lies if that is at the edge (else None)."""
    made = []

    class Staged:
        verdicts = Ball.verdicts

        def __init__(self, part, P, radius):
            self.levels, edge = answers(P)
            self.part, self.peaks, self.where, self.T = part, [], np.zeros((1, 1, 3)) + (P if edge is None else edge), np.zeros((400, 4), int)
            inside(self, P)
            self.edge = np.array([[edge is not None]])
            made.append((radius, tuple(np.round(P, 2).tolist()), self))
            self.refine()

        def refine(self):
            self.peaks.append(np.array([[self.levels[len(self.peaks)]]]))
            self.T = np.repeat(self.T, 8, axis=0) if len(self.T) < 1e6 else self.T
    return Staged, made


CALM, CLIMBS, HOTTER = [300.0, 301.0, 301.2, 301.2, 301.2], [624.0, 628.0, 634.0, 641.0, 649.0], [640.0, 655.0, 660.0, 661.0, 661.2]


def judged_bar(monkeypatch, answers, limit=706.0, most=3):
    double, made = staged(answers)
    monkeypatch.setattr("caldera.verify.Ball", double)
    m = build_model(load_problem({**copy.deepcopy(BAR), "constraints": {"max_stress": limit}}), Mesh(*box_mesh((3, 3, 8), (10, 10, 40))))
    return verify(m.problem, m.nodes, m.tets, m.regions, exclude=m.exclude, per_case=1, most=most, log=lambda *a: None), made


def test_a_ball_that_ends_on_the_way_up_gives_way_to_one_around_its_highest_value(monkeypatch):
    """Its readings rise only because every finer mesh has nodes closer to its edge."""
    first, top = [], np.array([5.0, 5.0, 21.7])

    def answers(P):
        first.append(P) if not first else None
        return (CLIMBS, top) if np.allclose(P, first[0]) else (HOTTER, None) if np.allclose(P, top) else (CALM, None)
    v, made = judged_bar(monkeypatch, answers)
    assert [p for r, p, _ in made if r == 4.5][:2] == [tuple(np.round(first[0], 2).tolist()), (5.0, 5.0, 21.7)]
    worst = max(v.checks, key=lambda c: c.upper)
    assert v.bounded and np.allclose(worst.x, top) and np.allclose(worst.levels[:3], HOTTER[:3])
    assert not any(np.allclose(c.levels[:3], CLIMBS[:3]) for c in v.checks)                                # the first ball no longer speaks for the place


def test_a_long_way_up_is_followed_to_its_top(monkeypatch):
    """On a groove of 18 mm radius the stress climbs over 10 mm. Three balls did not reach the top, and "87, 86, 87 MPa" stood as rising, where the exact stress is 86.8."""
    v, made = judged_bar(monkeypatch, lambda P: (HOTTER, None) if P[2] > 30 else (CLIMBS, P + [0, 0, 3.4]))
    assert v.bounded and max(v.checks, key=lambda c: c.upper).x[2] > 30 and len(made) > 4


def test_a_way_up_ends_where_another_ball_has_answered(monkeypatch):
    """The hottest place is studied first, with its highest value inside. When a later ball ends in what that one has read, its answer counts, and no new ball is needed."""
    first = []

    def answers(P):
        first.append(P) if not first else None
        near = np.linalg.norm(P - first[0]) < 1
        return (HOTTER, None) if near else (CLIMBS, first[0] + [0, 0, 0.5])
    double, made = staged(answers)
    monkeypatch.setattr("caldera.verify.Ball", double)
    m = build_model(load_problem({**copy.deepcopy(BAR), "constraints": {"max_stress": 706}}), Mesh(*box_mesh((3, 3, 8), (10, 10, 40))))
    v = verify(m.problem, m.nodes, m.tets, m.regions, exclude=m.exclude, per_case=3, log=lambda *a: None)
    assert v.bounded and v.places > 1 and len(made) == v.places                                            # one ball for each place, none on the way
    assert all(np.allclose(c.levels[:3], HOTTER[:3]) for c in v.checks)


def test_an_answer_from_another_ball_is_not_looked_at_again(monkeypatch):
    """That ball has had its fourth and fifth mesh already. A closer look would start from there, with a sixth and a seventh: 8 and 64 times as many tets, more than any memory holds."""
    first = []

    def answers(P):
        first.append(P) if not first else None
        near = np.linalg.norm(P - first[0]) < 1
        return ([640.0, 655.0, 671.0, 688.0, 706.0, 725.0, 745.0], None) if near else ([624.0, 628.0, 634.0, 641.0, 649.0, 658.0, 668.0], first[0] + [0, 0, 0.5])
    double, made = staged(answers)
    monkeypatch.setattr("caldera.verify.Ball", double)
    m = build_model(load_problem({**copy.deepcopy(BAR), "constraints": {"max_stress": 706}}), Mesh(*box_mesh((3, 3, 8), (10, 10, 40))))
    v = verify(m.problem, m.nodes, m.tets, m.regions, exclude=m.exclude, per_case=3, log=lambda *a: None)
    assert v.places > 1 and not v.bounded and max(len(b.peaks) for *_, b in made) == 5


def test_only_a_ball_with_its_highest_value_inside_clears_a_place(monkeypatch):
    """Every ball ends on the way up. Then nobody has seen the top, the first answer stands, and no smaller ball is asked: it would read the neighbour."""
    seen = []

    def answers(P):
        seen.append(P)
        return (CLIMBS if len(seen) == 1 else [650.0, 651.0, 651.1, 651.1, 651.1]), P + [0, 0, 3.0]
    v, made = judged_bar(monkeypatch, answers)
    assert not v.bounded and v.rising == {"max_stress (MPa)": 634.0}
    assert len(made) > 4 and all(r == 4.5 for r, *_ in made)


def test_a_search_that_was_broken_off_meets_no_limit(monkeypatch):
    """It said "101.5 MPa, the limit of 110 is met", and in a note that 135 MPa are possible at a place that nobody has looked at."""
    v, _ = judged_bar(monkeypatch, lambda P: ([50.0, 50.5, 50.6, 50.6, 50.6], None), most=1)                 # so low that every other place could still be higher
    assert any("stopped after 1 places" in n for n in v.notes) and v.peak < 706
    assert not v.limits[0][3]


def test_the_fifth_mesh_comes_from_the_ball_of_the_fourth(monkeypatch):
    """One of 1.6 elements often had nothing left to read, and then the verdict stopped after four meshes: 545, 548, 554, 559 MPa, "rises"."""
    late = [524.6, 526.1, 530.9, 536.1, 537.5]
    v, made = judged_bar(monkeypatch, lambda P: (late, None))
    assert v.bounded and all(np.allclose(c.levels, late) for c in v.checks)
    assert {r for r, *_ in made} == {4.5, 2.5} and all(len(b.peaks) == 5 for r, _, b in made if r == 2.5)


def test_a_ball_gets_no_more_tets_than_fit_into_the_memory(monkeypatch):
    """Where the elements are small, 2.5 typical elements hold many of them. The fifth mesh then comes from a smaller ball, as before, or not at all."""
    double, made = staged(lambda P: ([524.6, 526.1, 530.9, 536.1, 537.5], None))
    monkeypatch.setattr("caldera.verify.Ball", double)
    monkeypatch.setattr("caldera.verify._sharp_inside_corner", lambda part, x: False)
    place = lambda: {(0, 0): dict(judge([524.6, 526.1, 530.9]), levels=[524.6, 526.1, 530.9], x=[0.0, 0, 0], h=0.25, stiff=0.0)}
    for crowd, far, radii, meshes in ((400, 400, [2.5], 5), (400, 5000, [2.5, 1.6], 5), (5000, 5000, [2.5], 4)):          # tets within 1.6 and within 2.5 elements
        made.clear()
        centre = np.r_[np.full(crowd, 1.0), np.full(far - crowd, 2.0)][:, None]*[1.0, 0, 0]
        found = place()
        look_closer(SimpleNamespace(size=1.0, centre=centre, X=centre), found, lambda key, v: v["growing"] or len(v["levels"]) < 4)
        assert [r for r, *_ in made] == radii and len(found[0, 0]["levels"]) == meshes


# ------------------------------------------------------------------------------ 3. fewer load cases
@SLOW
def test_fewer_load_cases_are_never_worse_on_a_known_shape():
    """Real solutions: a groove that is pulled open, sheared, and pulled the other way at half the strength. Each load case gets the same places, balls and readings alone and with the others."""
    shape = known.fillet(4.5, half=8.0, thick=5.0)
    fields = {"pull": scaled(shape.stress([1.0]), at=[2.25, 0, 0]), "shear": scaled(shape.stress([0.3 - 0.8j]), 80.0, at=[2.25, 0, 0]), "press": scaled(shape.stress([-1.0, 0.1]), 50.0, at=[2.25, 0, 0])}
    together = known.judged(shape, fields, limit=110)
    for case, field in fields.items():
        alone, mine = known.judged(shape, {case: field}, limit=110), [c for c in together.checks if c.case == case]
        assert [(len(c.levels), c.growing) for c in mine] == [(len(c.levels), c.growing) for c in alone.checks]
        assert all(np.allclose(a.levels, b.levels, rtol=1e-9) and a.upper >= b.upper*(1 - 1e-9) for a, b in zip(mine, alone.checks))
        assert {n for n, *_, met in alone.limits if not met} <= {n for n, *_, met in together.limits if not met}
