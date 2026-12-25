"""A run stops when sharp inside corners of the drawing decide the result, and names them. No design can win against one:
a bell crank went through five rounds around two such corners, and the last two rounds nearly doubled its mass."""
from pathlib import Path
from types import SimpleNamespace

import meshio
import numpy as np
import pytest
from conftest import box_mesh
from test_design_field import design
from test_end_to_end import write_problem

from caldera.mesh import Mesh
from caldera.pipeline import drawn_corners, round_them, run
from caldera.verify import Check

quiet = lambda *a, **k: None


def step_plate():
    """A plate, 40 x 4 x 24 mm, without its upper right quarter: a sharp inside corner from (20, 0, 12) to (20, 4, 12)."""
    X, T = box_mesh((20, 2, 12), (40, 4, 24))
    x, _, z = X[T].mean(axis=1).T
    used, inv = np.unique(T[~((x > 20) & (z > 12))], return_inverse=True)
    return X[used], inv.reshape(-1, 4)


def pocket_plate():
    """A block with a square pocket in its top, 8 x 8 mm and 4 deep: four edges at its bottom, and four upright ones, that all meet."""
    X, T = box_mesh((10, 10, 6), (20, 20, 12))
    x, y, z = X[T].mean(axis=1).T
    used, inv = np.unique(T[~((abs(x - 10) < 4) & (abs(y - 10) < 4) & (z > 8))], return_inverse=True)
    return X[used], inv.reshape(-1, 4)


def judged(*places, limit=14.0):
    checks = [Check(x=list(x), why="", case="down", zone="", limit=limit, levels=[0.6*q, 0.8*q, q], h=0.25, finest=q, estimate=q, upper=1.2*q, rate=0.5, growing=growing)
              for x, q, growing in places]
    return SimpleNamespace(checks=checks, size=1.0)


def drawing(X, T):
    return SimpleNamespace(mesh=Mesh(X, T))


def test_the_whole_edge_is_found_from_a_place_beside_it():
    (check, line), = drawn_corners(drawing(*step_plate()), judged(([20.3, 1.2, 12.2], 40, True), ([20, 3.1, 12], 38, True), ([1, 2, 1], 9, False)))
    assert check.finest == 40 and len(line) == 3                                        # both places lie on the same edge, and it is named once
    assert sorted(line[[0, -1]].tolist()) == [[20, 0, 12], [20, 4, 12]]


def test_an_edge_ends_where_it_turns():
    found = drawn_corners(drawing(*pocket_plate()), judged(([10, 6, 8], 40, True), ([14, 14, 10.5], 30, True)))
    ends = [sorted(line[[0, -1]].tolist()) for _, line in found]
    assert ends == [[[6, 6, 8], [14, 6, 8]], [[14, 14, 8], [14, 14, 12]]]                # one at the bottom, one upright, the hottest first


def test_the_other_sharp_corners_are_mentioned_too():
    """Else the next run would stop at the next one."""
    m = drawing(*pocket_plate())
    m.problem = SimpleNamespace(geometry=SimpleNamespace(file=Path("block.step")))
    text = round_them(m, drawn_corners(m, judged(([10, 6, 8], 40, True))))
    assert "[6.0, 6.0, 8.0]" in text and "[14.0, 6.0, 8.0]" in text and ", 8 mm long" in text and "at least 3.5 mm (1.5 elements)" in text and "40 mm more" in text       # 4 x 8 mm at the bottom, 4 x 4 upright
    m.mesh = Mesh(*step_plate())
    assert "more" not in round_them(m, drawn_corners(m, judged(([20, 2, 12], 40, True))))


@pytest.mark.parametrize("places", [
    [([20, 2, 12], 40, False)],                                    # at the corner, but it settles
    [([8, 2, 24], 40, True)],                                      # it rises, but not at a corner of the drawing
    [([20, 2, 12], 3, True), ([1, 2, 1], 13, False)]])             # at the corner, and far too low to matter
def test_other_places_do_not_stop_a_run(places):
    assert drawn_corners(drawing(*step_plate()), judged(*places)) == []


def solid(m, **k):
    """In place of the optimizer: everything stays."""
    d = design(m, lambda x, y, z: np.ones(len(x)))
    d.info["mass"] = d.info["volume"]*m.problem.material.density
    return d


def test_a_run_stops_at_a_sharp_corner_of_the_drawing_and_names_it(tmp_path, monkeypatch):
    X, T = step_plate()
    regions = {"wall": {"plane": {"normal": "x", "offset": 0}}, "tip": {"plane": {"normal": "x", "offset": 40}}}
    source = write_problem(tmp_path, regions=regions, constraints={"max_stress": 30})
    meshio.write_points_cells(tmp_path/"plate.vtu", X, [("tetra", T)])
    monkeypatch.setattr("caldera.pipeline.optimize", solid)
    lines = []
    r = run(source, tmp_path/"out", rounds=3, log=lambda s: lines.append(str(s)))
    assert len(r.rounds) == 1 and not r.ok
    note, = [n for n in r.notes if "of the drawing" in n]
    assert "[20.0, 0.0, 12.0]" in note and "[20.0, 4.0, 12.0]" in note and "4 mm long" in note and "plate.vtu" in note and "'down'" in note
    assert any("stopped after round 1" in s for s in lines)
    assert "[20.0, 4.0, 12.0]" in (tmp_path/"out"/"report.html").read_text(encoding="utf-8")


def test_a_run_goes_on_when_the_corner_is_empty(tmp_path, monkeypatch):
    """The same drawing, but the design leaves the corner out. What it misses is another round's business."""
    X, T = step_plate()
    regions = {"wall": {"plane": {"normal": "x", "offset": 0}}, "tip": {"plane": {"normal": "x", "offset": 40}}}
    source = write_problem(tmp_path, regions=regions, constraints={"max_stress": 30})
    meshio.write_points_cells(tmp_path/"plate.vtu", X, [("tetra", T)])

    def low(m, **k):
        d = design(m, lambda x, y, z: 0.5 + (8 - z)/8)                                  # solid up to z = 8
        d.info["mass"] = d.info["volume"]*m.problem.material.density
        return d
    monkeypatch.setattr("caldera.pipeline.optimize", low)
    r = run(source, tmp_path/"out", rounds=1, log=quiet)
    assert len(r.rounds) == 2 and not any("of the drawing" in n for n in r.notes)
