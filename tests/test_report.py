"""What the report says. How it looks can only be judged by opening it (test_end_to_end.py writes one)."""
from types import SimpleNamespace

import numpy as np
import pytest
from conftest import box_mesh

from caldera.report import _history


def test_the_table_of_rounds_says_what_the_last_round_did():
    step = dict(mass=1.0, violation=0.0, objective=1.0)
    row = dict(round=1, iterations=2, design_mass=1.0, mass=1.0, peak=1.0, ok=False, verdict="missed by 10.0%", worst=None, kept="")
    r = SimpleNamespace(problem=SimpleNamespace(objective="mass"), histories=[[step, step], [step]], rounds=[row, {**row, "round": 2}])
    assert "went on from its last design" in _history(r) and "layout" not in _history(r)
    r.rounds, r.histories = [row, {**row, "round": 2, "iterations": 0, "kept": "a larger radius at 5 places"}], [[step, step], []]
    assert "Round 2 kept the best layout so far, with a larger radius at 5 places." in _history(r)
    r.rounds, r.histories = r.rounds + [{**row, "round": 3, "iterations": 0, "kept": "a thicker wall at 1 place"}], r.histories + [[]]
    assert "Round 2 kept" in _history(r) and "Round 3 kept the best layout so far, with a thicker wall at 1 place." in _history(r)
    assert ">round 2<" not in _history(r)                                   # no iterations, so no place in the chart


def test_the_table_of_rounds_without_a_second_optimization():
    """A small miss is repaired at once, and a design that was given is never optimized. In both cases the optimizer was not told anything."""
    step = dict(mass=1.0, violation=0.0, objective=1.0)
    row = dict(round=1, iterations=2, design_mass=1.0, mass=1.0, peak=1.0, ok=False, verdict="missed by 3.0%", worst=None, kept="")
    fixed = {**row, "round": 2, "iterations": 0, "kept": "a larger radius at 5 places"}
    r = SimpleNamespace(problem=SimpleNamespace(objective="mass"), histories=[[step, step], []], rounds=[row, fixed])
    assert "was told" not in _history(r) and "Round 2 kept" in _history(r) and "Mass" in _history(r)
    r.rounds, r.histories = [{**row, "iterations": 0}, fixed], [[], []]
    text = _history(r)
    assert "was given" in text and "was told" not in text and "Round 2 kept" in text and "coarse mesh" not in text and "<h3>Mass" not in text


def test_a_peak_without_a_bound_is_not_called_a_missed_limit():
    """290 of 300 MPa "missed by 0.1%" makes no sense. What is wrong is that nobody knows the peak."""
    from caldera.pipeline import verdict
    from caldera.report import _limits
    assert [verdict(310, 300, False), verdict(290, 300, False), verdict(290, 300, True)] == ["missed by 3.3%", "not bounded", "met"]
    r = SimpleNamespace(checked=SimpleNamespace(limits=[("max_stress (MPa)", 290.0, 300.0, False)], stiffness_error=0.001, rising={"max_stress (MPa)": 285.0}))
    assert "not bounded" in _limits(r)
    step, row = dict(mass=1.0, violation=0.0, objective=1.0), dict(round=1, iterations=1, design_mass=1.0, mass=1.0, peak=290.0, ok=False,
                                                                   verdict="not bounded", worst=["max_stress (MPa)", 290.0, 300.0], kept="")
    r = SimpleNamespace(problem=SimpleNamespace(objective="mass"), histories=[[step], [step]], rounds=[row, {**row, "ok": True, "verdict": "met"}])
    assert "not bounded" in _history(r) and "missed by" not in _history(r)


def test_a_rising_peak_is_shown_with_the_highest_value_so_far():
    """2,513 of 706 MPa, "missed by 255.9%": that number is only what an extrapolation makes of 857, 1045, 1288, 1590 MPa.
    It says nothing. The 1,590 MPa and the fact that they rise do."""
    from caldera.pipeline import verdict
    from caldera.report import _limits
    name = "max_stress (MPa)"
    assert verdict(2513, 706, False, rising=True) == "not bounded"
    r = SimpleNamespace(checked=SimpleNamespace(limits=[(name, 2513.0, 706.0, False), ("max_mass (g)", 330.0, 300.0, False)], stiffness_error=0.001, rising={name: 1590.0}))
    text = _limits(r)
    assert "1,590 and rising" in text and "2,513" not in text and "355.9" not in text and "110.0%" in text
    step, row = dict(mass=1.0, violation=0.0, objective=1.0), dict(round=1, iterations=1, design_mass=1.0, mass=1.0, peak=2513.0, rising=1590.0, ok=False,
                                                                   verdict="not bounded", worst=[name, 2513.0, 706.0], kept="")
    r = SimpleNamespace(problem=SimpleNamespace(objective="mass"), histories=[[step], [step]], rounds=[row, {**row, "peak": 688.0, "rising": None, "ok": True, "verdict": "met"}])
    assert "1,590 and rising" in _history(r) and "2,513" not in _history(r) and "688.0" in _history(r)


def test_the_report_says_what_the_printer_has_to_support():
    """A slab on a post: 800 mm^2 of underside if it is printed upright, none if it is printed upside down."""
    from conftest import box_mesh
    from caldera.mesh import boundary_faces
    from caldera.report import _support
    X, T = box_mesh((6, 6, 5), (30, 30, 25))
    c = X[T].mean(axis=1)
    T = T[(c[:, 2] > 20) | (np.abs(c[:, :2] - 15) < 5).all(axis=1)]
    part = SimpleNamespace(vertices=X, triangles=boundary_faces(T)[0], nodes=X, tets=T)
    row = lambda way: _support(SimpleNamespace(part=part, problem=SimpleNamespace(manufacturing=SimpleNamespace(build_direction=way))))
    (name, found), (air, places) = row(np.array([0.0, 0, 1]))
    assert "45" in name and "along z" in name and found.startswith("8.00 cm") and "none along -z" in found
    assert "mid-air" in air and "along z" in air and places == "none"
    (name, found), (air, places) = row(None)
    assert "along" not in name and "none, printed along -z" in found and "along -z" in air


def test_the_report_only_calls_overhangs_unlimited_when_they_are():
    from caldera.report import _overhang_note
    note = lambda limit: _overhang_note(SimpleNamespace(problem=SimpleNamespace(constraints=SimpleNamespace(max_overhang=limit))))
    assert "max_overhang" in note(None) and "no limit" in note(None) and note(500.0) == ""


def test_the_report_lists_what_the_ball_joints_carry():
    """These forces choose the rod ends and their bolts."""
    from caldera.report import _joints
    found = _joints(SimpleNamespace(checked=SimpleNamespace(forces={"link": {"braking": [0.0, -1234.6, 0.0], "bump": [0.0, 5.0, 0.0]}})))
    assert "ball joint" in found and "link" in found and "braking" in found and "-1,235" in found
    assert _joints(SimpleNamespace(checked=SimpleNamespace(forces={}))) == "" and _joints(SimpleNamespace(checked=None)) == ""


def test_the_report_says_how_far_off_an_unchecked_place_would_have_to_be():
    from caldera.report import _stress
    from caldera.verify import Check
    check = Check(x=[0, 0, 0], why="pull #1", case="pull", zone="", limit=300.0, levels=[90.0, 95.0, 97.0], h=0.25, finest=97.0, estimate=98.0, upper=99.5, rate=1.3, growing=False)
    v = SimpleNamespace(size=1.0, places=12, peak=99.5, checks=[check], rise=1.254, needed=1.418)
    text = _stress(SimpleNamespace(checked=v, part=SimpleNamespace(tets=np.zeros((1000, 4)))))
    assert "12 hot places" in text and "at least 1.41 times" in text and "factor was 1.26" in text        # both rounded to the safe side
    v.needed = np.inf
    assert "inf" not in _stress(SimpleNamespace(checked=v, part=SimpleNamespace(tets=np.zeros((1000, 4)))))


def test_the_table_of_hot_places_is_not_emptied_by_a_false_peak():
    """At a slit, "at most 10,828 MPa" means nothing. Only places above half of that were shown, so the real corners were missing."""
    from caldera.report import _stress
    from caldera.verify import Check
    place = lambda upper, growing: Check(x=[0, 0, 0], why="", case="pull", zone="", limit=706.0, levels=[upper]*3, h=0.25, finest=upper, estimate=upper, upper=upper,
                                         rate=1.0, growing=growing)
    v = SimpleNamespace(size=1.0, places=3, peak=10828.0, checks=[place(10828.0, True), place(2235.0, True), place(120.0, False)], rise=1.0, needed=np.inf)
    text = _stress(SimpleNamespace(checked=v, part=SimpleNamespace(tets=np.zeros((1000, 4)))))
    assert "10,828" in text and "2,235" in text and "120" not in text


def test_an_upper_bound_is_never_rounded_down():
    """A bound of 114.5 MPa was shown as "at most 114 MPa"."""
    from caldera.report import num
    assert [num(v, up=True) for v in (114.02, 114.0, 9.991, 0.06751, 1234.5)] == ["115", "114", "10.00", "0.0676", "1,235"]
    assert num(114.02) == "114"


def test_the_pictures_show_the_part_upright():
    """Loads are mostly vertical. An upright whose wheel loads act along z was shown lying on its side, because it is flat."""
    from caldera.report import _upward
    size, F = np.array([169, 50, 212.0]), np.zeros((4, 3, 2))
    way = lambda build=None: _upward(SimpleNamespace(model=SimpleNamespace(F=F.reshape(12, 2)), problem=SimpleNamespace(
        manufacturing=SimpleNamespace(build_direction=build))), size).tolist()
    assert way() == [0, 1, 0]                                               # no force at all: it lies flat
    F[0, 2, 0], F[1, 0, 0], F[2, 2, 1] = 500, 600, -300
    assert way() == [0, 0, 1] and way(np.array([1.0, 0, 0])) == [1, 0, 0]


def test_the_picture_shows_the_stress_that_decided():
    """No stress is read next to a load, but only in the load case that has it. The picture left out the places next to every load for all load cases. Here the
    pull makes 192 MPa where another load case touches the bar, which misses the limit of 175. That place was grey, and the highest colour said 160 MPa."""
    from test_verify import PULL, tapered

    from caldera.geometry import Mesh
    from caldera.model import build_model
    from caldera.problem import load_problem
    from caldera.report import highest_stress
    from caldera.verify import verify
    d, X, T = tapered(constraints={"max_stress": 175}, stress={"exclude": 4}, load_cases={"pull": PULL, "touch": [{"region": "tip", "pressure": 0.01}]})
    m = build_model(load_problem(d), Mesh(X, T))
    v = verify(m.problem, m.nodes, m.tets, m.regions, exclude=m.exclude, log=lambda *a: None)
    r = SimpleNamespace(problem=m.problem, part=SimpleNamespace(nodes=m.nodes, regions=m.regions), model=m, checked=v)
    shown = highest_stress(r, np.arange(len(m.nodes)))
    assert np.nanmax(shown) == pytest.approx(v.whole) and v.whole > 175
    assert np.isnan(shown[m.regions["top"].nodes]).all()                        # next to both loads nothing is read, as before


@pytest.mark.parametrize("size", [(3, 3, 3), (12, 2, 1), (1, 2, 12)])
def test_the_pictures_show_all_of_the_design_space(size):
    """The zoom was a fixed number. A cube lost its corners at the edge of the picture, and a flat part filled half of it."""
    from io import BytesIO
    from PIL import Image
    from caldera.mesh import boundary_faces
    from caldera.report import _draw
    X, T = box_mesh((2, 2, 2), size)
    r = SimpleNamespace(model=SimpleNamespace(nodes=X, tets=T, F=np.zeros((3*len(X), 1))), checked=None,
                        part=SimpleNamespace(vertices=0.5*X, triangles=boundary_faces(T)[0]),
                        problem=SimpleNamespace(manufacturing=SimpleNamespace(build_direction=np.array([0, 0, 1.0]))))
    for title, png in _draw(r):
        ink = np.asarray(Image.open(BytesIO(png)).convert("L")) < 240
        y, x = np.where(ink.any(axis=1))[0], np.where(ink.any(axis=0))[0]
        h, w = ink.shape
        assert min(y[0], x[0], h - 1 - y[-1], w - 1 - x[-1]) >= 10, title
        assert max(np.ptp(y)/h, np.ptp(x)/w) > 0.8, title
