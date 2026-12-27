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
