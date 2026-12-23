"""What is saved comes back exactly."""
import numpy as np

from caldera.optimize import Design
from caldera.part import Part
from caldera.regions import Region
from caldera.store import load, save


def test_results_survive_the_round_trip(tmp_path):
    tri = np.arange(9).reshape(3, 3)
    part = Part(vertices=np.eye(3), triangles=tri, nodes=np.eye(3), tets=np.zeros((0, 4), int), mass=12.5,
                regions={"pin": Region("pin", tri, np.arange(9), np.zeros((3, 3, 3)))}, shape=object(),
                checks={"watertight": True, "thinnest_wall": None, "share": np.float64(0.5)}, notes=["a note"])
    design = Design(np.ones(4), np.zeros(4), {"peak": {"up": 3.0}, "displacement": [{"up": 1.0}]}, True, "done", history=[{"beta": 1.0}])
    save(tmp_path/"r.npz", "key", (design, part, {("a", 1): [np.nan, np.inf, None]}))
    d, p, other = load(tmp_path/"r.npz", "key")
    assert np.array_equal(p.triangles, tri) and p.triangles.dtype == tri.dtype and p.mass == 12.5 and p.shape is None
    assert np.array_equal(p.regions["pin"].nodes, np.arange(9)) and p.checks == {"watertight": True, "thinnest_wall": None, "share": 0.5}
    assert d.info == design.info and d.history == [{"beta": 1.0}] and d.nodal is None
    a, b, c = other["a", 1]
    assert np.isnan(a) and np.isinf(b) and c is None


def test_results_of_another_problem_are_not_used(tmp_path):
    save(tmp_path/"r.npz", "key", [1, 2])
    assert load(tmp_path/"r.npz", "key") == [1, 2]
    assert load(tmp_path/"r.npz", "another key") is None and load(tmp_path/"none.npz", "key") is None
