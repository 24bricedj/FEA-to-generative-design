"""What a printer has to support: undersides that are flatter than 45 degrees."""
import numpy as np
import pytest
from conftest import box_mesh

from caldera.mesh import boundary_faces
from caldera.overhang import LAYERS, Undersides, hanging, islands, least_support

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


# ----------------------------------------------------------- the same area, from a density field
def ramp(d, wide=6.0):
    """Density from the distance d to a surface, positive inside: 0 to 1 over `wide` mm."""
    return np.clip(0.5 + d/wide, 0, 1)


@pytest.fixture(scope="module")
def block():
    X, T = box_mesh((20, 20, 20), (30, 30, 30), jitter=0.15)
    return X, T, Undersides(X, T, UP)


def test_a_tilted_underside_counts_below_45_degrees(block):
    """Solid above a plane that is tilted by 0, 30, 60 degrees. In the block the plane has an area of 900/cos."""
    X, T, under = block
    for degrees, full in ((0, 1), (30, 1), (60, 0)):
        a = np.radians(degrees)
        d = (X - 15) @ [np.sin(a), 0, np.cos(a)]
        inner, outer, _ = under.areas(ramp(d))
        assert np.isclose(inner, full*900/np.cos(a), atol=40)          # the step at 45 degrees is a smooth one
        assert Undersides(X, T, DOWN).areas(ramp(d))[0] < 25          # seen the other way round it is a top side


def test_a_ball_of_density_has_the_cap_of_a_sphere(block):
    X, T, under = block
    inner, outer, _ = under.areas(ramp(11 - np.linalg.norm(X - 15, axis=1)))
    assert np.isclose(inner, 2*np.pi*11**2*(1 - np.cos(np.pi/4)), rtol=0.06) and outer == 0


def test_undersides_of_the_design_space_count_unless_they_rest_on_the_plate():
    """An L upside down: its arm ends in the air, its leg stands on the plate."""
    X, T = box_mesh((8, 2, 8), (40, 10, 40))
    c = X[T].mean(axis=1)
    T = T[(c[:, 0] < 10) | (c[:, 2] > 30)]
    used, inv = np.unique(T, return_inverse=True)
    under = Undersides(X[used], inv.reshape(-1, 4), UP)
    inner, outer, _ = under.areas(np.ones(len(used)))
    assert np.isclose(inner, 0, atol=1e-6) and np.isclose(outer, 30*10)


def test_gradient_of_the_area(block):
    X, T, under = block
    rng = np.random.default_rng(1)
    phi = np.clip(ramp(9 - np.linalg.norm(X - 15, axis=1), 12) + 0.05*rng.standard_normal(len(X)), 0.02, 0.98)
    way, h = rng.standard_normal(len(X)), 1e-6
    total = lambda q: sum(under.areas(q)[:2])
    slope = under.areas(phi)[2] @ way
    assert np.isclose((total(phi + h*way) - total(phi - h*way))/(2*h), slope, rtol=1e-6)


def test_the_finished_part_is_judged_by_its_own_overhangs(table):
    """The slab on its post hangs over by 800 mm^2 if it is printed upright."""
    import copy
    from caldera.mesh import Mesh
    from caldera.model import build_model
    from caldera.problem import load_problem
    from caldera.verify import verify
    from test_verify import BAR
    X, T = box_mesh((6, 6, 5), (30, 30, 25))
    c = X[T].mean(axis=1)
    used, inv = np.unique(T[(c[:, 2] > 20) | (np.abs(c[:, :2] - 15) < 5).all(axis=1)], return_inverse=True)
    for way, area, met in (("z", 800, False), ("-z", 0, True)):
        d = copy.deepcopy(BAR)
        d.update(regions={**BAR["regions"], "top": {"plane": {"normal": "z", "offset": 25}}}, manufacturing={"build_direction": way},
                 load_cases={"pull": [{"region": "top", "pressure": 1}]}, constraints={"max_stress": 500, "max_overhang": 100}, stress={"exclude": 4})
        m = build_model(load_problem(d), Mesh(X[used], inv.reshape(-1, 4)))
        v = verify(m.problem, m.nodes, m.tets, m.regions, m.exclude, log=lambda *a: None)
        name, found, limit, ok = next(q for q in v.limits if "overhang" in q[0])
        assert np.isclose(found, area) and limit == 100 and ok == met


def test_a_leg_that_ends_in_the_air_is_found():
    """An upside-down U whose second leg stops 15 mm above the plate: a printer would start that leg on nothing.
    Printed the other way up, everything grows out of the bar."""
    X, T = box_mesh((8, 2, 8), (40, 10, 40))
    c = X[T].mean(axis=1)
    both = T[(c[:, 0] < 10) | (c[:, 2] > 30) | (c[:, 0] > 30)]
    short = T[(c[:, 0] < 10) | (c[:, 2] > 30) | (c[:, 0] > 30) & (c[:, 2] > 15)]
    assert islands(X, short, UP) == 1 and islands(X, short, DOWN) == 0
    assert islands(X, both, UP) == 0                                       # both legs stand on the plate


def test_a_rough_underside_is_not_a_row_of_islands():
    """Bumps of 0.2 mm under an arm are noise of the triangles, not tips."""
    X, T = box_mesh((16, 2, 8), (40, 10, 40))
    c = X[T].mean(axis=1)
    T = T[(c[:, 0] < 10) | (c[:, 2] > 30)]
    X[(X[:, 0] > 11) & np.isclose(X[:, 2], 30), 2] += 0.2*np.random.default_rng(0).uniform(-1, 1, ((X[:, 0] > 11) & np.isclose(X[:, 2], 30)).sum())
    assert islands(X, T, UP) == 0 and islands(X, T, UP, least=0.0) > 1
