"""The search for flat pits and for walls of one element (break-testing/pits_and_walls.py). It has to find the two shapes that the verifier misses, and nothing on round ones."""
import sys
from pathlib import Path

import known_answers as known
import numpy as np
import pytest

from caldera.mesh import boundary_faces
from caldera.verify import sharp, turns

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"break-testing"))
import pits_and_walls as search  # noqa: E402


def skin(shape):
    return boundary_faces(shape.T)[0]


@pytest.mark.parametrize("degrees", [17, 10, 5.5])
def test_the_point_of_a_flat_pit_is_found(degrees):
    """The verifier marks a point only where the surface rises by 18 degrees or more. The search names this one, says how steep it is, and names nothing else."""
    s = known.pit(8, 180 - 2*degrees, 4*np.tan(np.radians(degrees)))
    found, _, _, seen = search.pits(s.X, skin(s), 1.0)
    assert not seen.any() and len(found) == 1
    v, _, cone = found[0]
    assert np.allclose(s.X[v], s.at) and cone == pytest.approx(degrees, abs=0.1)


@pytest.mark.parametrize("make", [lambda: known.cavity(1.5, 0), lambda: known.fillet(2.0, 0)], ids=["round cavity", "fillet"])
def test_a_round_hollow_is_no_pit(make):
    s = make()
    found, _, cone, _ = search.pits(s.X, skin(s), 1.0)
    assert not found and cone.max() < 1


def test_pits_are_found_on_a_round_surface():
    """Pits of 10 degrees, pressed into a curved surface at random places. Next to an outside edge a dent does not go up on all sides, so those do not count here."""
    s = known.fillet(12.0, 0)
    F = skin(s)
    X, at = search.plant(s.X, F, 10, wide=3, spacing=10)
    inside = at[turns(s.X, F, search.triangle_normals(s.X, F))[0][at] < 10]
    found = [v for v, *_ in search.pits(X, F, 1.0)[0]]
    assert len(inside) >= 3 and np.isin(inside, found).all()


def test_a_wall_of_one_element_is_found():
    """The sheet of the reviewer. Its taper is a sharp corner of 33 degrees, but it is a single edge long, so the verifier drops it. On a thicker one it does not."""
    s = known.corner(213, 0, half=6.0, thick=1.0)
    through, way, edges = search.walls(s.X, s.T, skin(s))
    assert len(through) > 100 and way.min() == pytest.approx(1, rel=1e-3) and edges.min() < search.THIN
    assert search.lonely(s.X, skin(s))[1] == pytest.approx([33], abs=0.1) and not len(sharp(s.X, skin(s))[1])

    s = known.corner(213, 0, half=6.0, thick=3.0)
    through, way, edges = search.walls(s.X, s.T, skin(s))
    assert not len(through) and way.min() == pytest.approx(3, rel=1e-3) and edges.min() > search.THIN
    assert not len(search.lonely(s.X, skin(s))[1]) and len(sharp(s.X, skin(s))[1])
