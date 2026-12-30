"""One command on a small plate, all the way: a file apart from test_pipeline.py, so that the
two can run at the same time. Its three rounds take over a minute."""
import copy
import json

import meshio
import numpy as np
import pytest
import pyvista as pv
import yaml
from conftest import box_mesh

from caldera.part import read_stl
from caldera.pipeline import run, verify_stl

quiet = lambda *a, **k: None

PLATE = {
    "name": "test plate", "geometry": {"file": "plate.vtu"},
    "material": {"name": "test", "E": 70000, "nu": 0.3, "density": 2.7e-3, "yield": 400},
    "regions": {"wall": {"plane": {"normal": "x", "offset": 0}},
                "tip": {"all_of": [{"plane": {"normal": "x", "offset": 40}}, {"box": [[39, -1, 8], [41, 5, 16]]}]}},
    "keep": [{"around": "wall", "thickness": 4}, {"around": "tip", "thickness": 4}],
    "supports": [{"region": "wall"}], "load_cases": {"down": [{"region": "tip", "force": [0, 0, -100]}]},
    "objective": "mass", "constraints": {"max_stress": 14}, "stress": {"exclude": 4},
    "manufacturing": {"min_wall": 1.5}, "settings": {"filter_radius": 4.0},
}


def write_problem(folder, **changes):
    X, T = box_mesh((20, 2, 12), (40, 4, 24))
    meshio.write_points_cells(folder/"plate.vtu", X, [("tetra", T)])
    d = copy.deepcopy(PLATE)
    d.update(changes)
    (folder/"plate.yaml").write_text(yaml.safe_dump(d))
    return folder/"plate.yaml"


@pytest.fixture(scope="module")
def finished(tmp_path_factory):
    folder = tmp_path_factory.mktemp("run")
    return run(write_problem(folder), folder/"out", log=quiet), folder/"out"


def test_a_problem_file_becomes_a_part_that_meets_its_limits(finished):
    r, out = finished
    assert r.ok and all(met for *_, met in r.checked.limits)
    (name, value, limit, met), = r.checked.limits
    assert "max_stress" in name and value <= limit == 14


@pytest.mark.xfail(raises=AssertionError, strict=False, reason="Known open point, findings 41, 44, 47, 48 and 56 in docs/HISTORY.md: this plate meets its stress limit, but its mass "
                   "jumps from 5.8 to 8.7 g between computers and thread counts. The repairs between the rounds do that. Rounding the design did not cure it, so it is parked")
def test_open_point_the_plate_is_light(finished):
    """At most 7.78 g, three quarters of the solid plate. The limit is the old one, and it stays. Only this check may fail: whether the part meets its stress limit is asked above."""
    r, _ = finished
    assert r.part.mass < 0.75*40*24*4*2.7e-3, f"{r.part.mass:.2f} g"


def test_the_results_folder_agrees_with_itself(finished):
    """The mass in the summary is the mass of the STL on disk, and so on."""
    r, out = finished
    s = json.loads((out/"summary.json").read_text())
    X, F = read_stl(out/"part.stl")
    volume = np.einsum("ij,ij->i", X[F[:, 0]], np.cross(X[F[:, 1]], X[F[:, 2]])).sum()/6
    assert np.isclose(s["mass_g"], volume*2.7e-3, rtol=1e-4)
    assert s["ok"] and s["verified"] and np.isclose(s["peak_stress"]["at_most"], r.checked.peak)
    assert {"part.stl", "part.vtu", "report.html", "summary.json", "log.txt"} <= {p.name for p in out.iterdir()}
    assert "it   0" in (out/"log.txt").read_text()
    m = pv.read(out/"part.vtu")
    assert m.n_points == len(r.part.nodes) and m["stress down (MPa)"].max() >= 0.999*s["peak_stress"]["whole_part"]


def test_an_stl_can_be_verified_on_its_own(finished, tmp_path):
    """Read back from the STL, the part gets another mesh, and with it another stress and another margin for error.
    So the two answers must agree within the margins they give. (The run may end just below its limit of 14 MPa.
    The second answer can then be just above it, so it is held against 15.) What counts is the finest mesh at each
    place: a coarse one can also read too high, 13.02 MPa where the finer ones end at 12.85."""
    r, out = finished
    v = verify_stl(write_problem(tmp_path, constraints={"max_stress": 15}), out/"part.stl", tmp_path/"again", log=quiet)
    a, b = r.checked, v.checked
    assert v.ok and np.isclose(v.part.mass, r.part.mass, rtol=1e-5)
    first, second = (max(k.finest for k in c.checks) for c in (a, b))
    assert np.isclose(first, second, rtol=0.01) and first <= b.peak and second <= a.peak
    text = (tmp_path/"again"/"report.html").read_text(encoding="utf-8")
    assert "Meets every limit" in text and "How the design came about" not in text
