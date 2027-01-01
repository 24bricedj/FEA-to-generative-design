"""The numbers that break-testing/piston_study.py prints. The piston itself is too large for a fast test, so this one has five nodes."""
import importlib
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest


def test_the_stress_is_compared_with_the_yield_stress_of_the_hot_piston(monkeypatch):
    """The pressure alone was held against the yield stress at 20 °C. But the engine runs when the gas presses. The solid piston showed 33% instead of 50%.
    And the pin bores, where a verifier reads no stress, were left out of the share without a word."""
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1]/"break-testing"))
    study = importlib.import_module("piston_study")
    region = lambda *nodes: SimpleNamespace(nodes=np.array(nodes), area=lambda X: 1.0)
    #                    crown 240 °C, gallery 150 °C, pin bore 180 °C, wall and inside
    a = dict(X=np.array([[43.0, 0, 45], [30, 0, 30], [0, 10, 0], [43, 0, 0], [0, 0, 20]]), T=np.array([[0, 1, 2, 3], [1, 2, 3, 4]]), V=np.ones(2), size=2.0, grow=np.zeros((5, 3)), flow=[1000.0],
             temperature=np.array([240.0, 150, 180, 120, 100]), read=np.array([True, True, False, True, True]), stress={"pressure": np.array([40.0, 60, 80, 10, 10])})
    regions = dict(crown=region(0), gallery=region(1), bosses=region(2), wall=region(3), inside=region(4))
    s = study.summary(SimpleNamespace(material=SimpleNamespace(density=2.7e-3)), a, regions, [SimpleNamespace(region="crown")])["share_of_yield"]["pressure"]
    at = lambda T: np.interp(T, [150, 250], [201, 90])                         # the table of the source, between 150 and 250 °C
    assert (s["highest"], s["temperature"]) == (pytest.approx(40/at(240)), 240)
    assert s["at_200"] == pytest.approx(60/at(200))
    assert s["places"]["pin bores"] == pytest.approx(80/at(180)) and s["places"]["gallery surface"] == pytest.approx(60/201)


def test_the_comparison_without_oil_finds_places_that_got_cooler_or_read_lower(monkeypatch):
    """Three nodes by hand. The highest stress goes up, 60 to 65 MPa, and still the first place reads 10 MPa lower than it should."""
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1]/"break-testing"))
    study = importlib.import_module("piston_study")
    c = study.compare(dict(both=np.array([60.0, 40, 10])), dict(both=np.array([50.0, 65, 10])), np.array([210.0, 190, 99]), np.array([200.0, 170, 100]))
    assert c["warmer_by"] == [-1, 20] and c["places_that_got_cooler"] == 1
    s = c["stress"]["both"]
    assert (s["highest_with"], s["highest_without"], s["reads_lower_by_up_to"], s["reads_higher_by_up_to"]) == (60, 65, 10, 25)
    assert s["share_of_places_that_read_lower"] == pytest.approx(1/3) and s["among_the_highest_lower_by_up_to"] == 10


def test_without_the_oil_on_one_surface_every_place_gets_warmer():
    """A cube with a hot gas on its top and oil on its bottom and one side, all of the oil colder than the cube. Without the oil on the side no node may get cooler, and one gets much warmer."""
    from caldera import heat
    from caldera.problem import HeatSurface
    from caldera.regions import Region
    g = np.arange(4)*10.0
    X = np.array([[x, y, z] for x in g for y in g for z in g])
    n = lambda i, j, k: 16*i + 4*j + k
    T = []
    for i in range(3):
        for j in range(3):
            for k in range(3):
                for p in ((0, 1, 2), (0, 2, 1), (1, 0, 2), (1, 2, 0), (2, 0, 1), (2, 1, 0)):            # the six tets of a cell, along its diagonal
                    c = [np.array([i, j, k])]
                    for axis in p:
                        c.append(c[-1] + np.eye(3, dtype=int)[axis])
                    T.append([n(*q) for q in c])
    from caldera.element import fix_orientation
    from caldera.mesh import boundary_faces
    T = fix_orientation(X, np.array(T))
    faces = boundary_faces(T)[0]
    side = lambda axis, at: Region("", faces[(X[faces][:, :, axis] == at).all(axis=1)], np.where(X[:, axis] == at)[0], None)
    regions = dict(top=side(2, 30.0), bottom=side(2, 0.0), side=side(0, 0.0))
    s = [HeatSurface("top", convection=0.7, fluid=741.0), HeatSurface("bottom", convection=1.5, fluid=110.0), HeatSurface("side", convection=1.5, fluid=110.0)]
    rise = heat.steady_heat(X, T, regions, 157.3, s[:2]).T - heat.steady_heat(X, T, regions, 157.3, s).T
    assert rise.min() > 0 and rise.max() > 20


def test_the_three_load_cases_balance_themselves(monkeypatch):
    """Gas, pin, cylinder and inertia add up to nothing in every case, so the supports carry nothing. With the 506 g of Dexter's test the bosses see 6.1 kN in the pull."""
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1]/"break-testing"))
    study = importlib.import_module("piston_study")
    kg, area = 0.506, np.pi*43**2
    cases = study.three_cases(kg*1000, area)
    assert list(cases) == ["gas alone", "firing at the top", "pull at the top", "side force at 15 degrees"]
    for name, c in cases.items():
        total = np.array(c["pin"]) + c["cylinder"] - np.array([0, 0, c["pressure"]*area]) - kg*np.array(c["acceleration"])
        assert np.abs(total).max() < 1e-6, name
    assert np.allclose(cases["pull at the top"]["pin"], [0, 0, -6101], atol=1)
    assert np.isclose(cases["firing at the top"]["pin"][2], 87132 - 6101, atol=5)
    side = cases["side force at 15 degrees"]
    assert np.allclose(side["cylinder"], [0, -5200, 0], atol=10) and np.isclose(side["pin"][2], 69705 - 0.506*11353, atol=20)
