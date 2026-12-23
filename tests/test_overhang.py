"""What a printer has to support: undersides that are flatter than 45 degrees."""
import numpy as np
import pytest
from conftest import box_mesh

from caldera.mesh import boundary_faces
from caldera.overhang import LAYERS, hanging, least_support

UP, DOWN = np.array([0.0, 0, 1]), np.array([0.0, 0, -1])


@pytest.fixture(scope="module")
def table():
    """A post of 10 x 10 x 20 mm that carries a slab of 30 x 30 x 5 mm."""
    X, T = box_mesh((6, 6, 5), (30, 30, 25))
    c = X[T].mean(axis=1)
    keep = (c[:, 2] > 20) | (np.abs(c[:, :2] - 15) < 5).all(axis=1)
    return X, boundary_faces(T[keep])[0]


def test_what_stands_on_the_plate_needs_no_support():
    X, T = box_mesh((2, 2, 2), (10, 10, 10))
    F = boundary_faces(T)[0]
    assert np.allclose(hanging(X, F, np.r_[np.eye(3), -np.eye(3)]), 0)


def test_an_underside_flatter_than_45_degrees_needs_support():
    X, T = box_mesh((2, 2, 2), (10, 10, 10))
    F = boundary_faces(T)[0]
    tilted = lambda a: np.array([np.sin(np.radians(a)), 0, np.cos(np.radians(a))])
    assert np.allclose(hanging(X, F, [tilted(30), tilted(60)]), 100)     # the bottom at 30 degrees; at 60 the side takes its place
    assert np.allclose(hanging(X, F, [tilted(30)], steep=25), 0)


def test_a_slab_on_a_post_is_printed_upside_down(table):
    X, F = table
    assert np.allclose(hanging(X, F, [UP, DOWN]), [30*30 - 10*10, 0])
    way, area = least_support(X, F)
    assert np.allclose(way, DOWN) and np.isclose(area, 0)


def test_a_sphere_needs_the_same_support_in_every_direction():
    import pyvista as pv
    ball = pv.Sphere(radius=10, theta_resolution=200, phi_resolution=101)
    X, F = np.asarray(ball.points, float), ball.regular_faces
    cap = 2*np.pi*10*(10 - 10*np.cos(np.pi/4) - LAYERS)          # its tip rests on the plate
    assert np.allclose(hanging(X, F, [UP, DOWN, [0.6, 0.8, 0]]), cap, rtol=0.01)
