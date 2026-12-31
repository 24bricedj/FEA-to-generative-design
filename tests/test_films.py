"""The surfaces for the films: they weigh what the caption says, stay in one piece, and are closed."""
import sys
from pathlib import Path

import numpy as np
import pytest
import trimesh
from test_optimize import model

from caldera.frames import Frames
from caldera.optimize import optimize

sys.path.insert(0, str(Path(__file__).parents[1]/"films"))
from surfaces import Shapes, pace, part_inside  # noqa: E402


def test_the_share_of_a_tet_above_a_level():
    rng = np.random.default_rng(1)
    P = rng.dirichlet(np.ones(4), 400_000)                                     # points spread evenly in a tet
    same = np.array([[-1, -0.5, 0.8, 0.8], [-1, -1, 0.8, 0.8], [0.5, 0.5, 0.5, 0.5], [-1, -1, -1, 0.7], [-1, 0.6, 0.6, 0.6]])       # corners with the same value, as in a solid zone
    for f in [*rng.normal(size=(12, 4)), *same]:
        assert abs(part_inside(f[None], 0.1)[0] - (P @ f >= 0.1).mean()) < 4e-3


@pytest.fixture(scope="module")
def shapes(tmp_path_factory):
    folder = tmp_path_factory.mktemp("film")
    m = model(constraints={"max_stress": 14})
    optimize(m, quick=True, log=lambda *a: None, frames=Frames(folder, m))
    return Shapes(folder), Shapes(folder, fine=True)


@pytest.mark.parametrize("fine", [0, 1])
def test_every_picture_is_one_closed_piece_with_the_mass_of_its_step(shapes, fine):
    shapes = shapes[fine]
    for t in np.linspace(0, len(shapes.steps) - 1, 9):
        X, F, _, mass = shapes.at(t)
        part = trimesh.Trimesh(X, F, process=False)
        assert part.is_watertight and part.body_count == 1, t
        weight = part.volume*shapes.density
        assert weight > 0.97*mass and weight < (1.03 + shapes.heavier[round(float(t), 3)])*mass, (t, weight, mass)


def test_the_film_starts_with_the_block_and_ends_with_the_design(shapes):
    shapes = shapes[1]
    t = pace(shapes, 50)
    assert t[0] == 0 and np.isclose(t[-1], len(shapes.steps) - 1) and (np.diff(t) > 0).all()
    X, F, _, _ = shapes.at(0)
    assert np.isclose(trimesh.Trimesh(X, F, process=False).volume, 40*24*4, rtol=1e-3)


def test_what_has_gone_does_not_come_back(shapes):
    """Otherwise the part flickers. Early on whole regions have nearly the same density, and a small change moves the surface far."""
    shapes, seen, back = shapes[1], None, []
    for t in pace(shapes, 60):
        f, mass = shapes.between(t)
        on = shapes.pieces(f, shapes.level(f, mass)[0])[0]
        if seen is not None:
            back.append((on & ~seen).mean())
        seen = on
    assert max(back) < 0.01, np.round(back, 3)


def test_the_recording_for_the_page_keeps_the_ends_and_more_of_the_start():
    from web import chosen
    k = chosen(170)
    assert k[0] == 0 and k[-1] == 169 and 30 <= len(k) <= 40 and (k < 85).sum() > 1.5*(k >= 85).sum()
    assert chosen(5).tolist() == [0, 1, 2, 3, 4] or chosen(5)[-1] == 4
