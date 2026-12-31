"""Loads add up to what was asked for, and supports are checked for loose motions."""
import numpy as np
import pytest
from conftest import box_mesh, tube_faces

from caldera import loads
from caldera.mesh import boundary_faces


def resultant(X, F, about):
    f = F.reshape(-1, 3)
    return f.sum(axis=0), np.cross(X - about, f).sum(axis=0)


def test_originals_are_unchanged():
    from fem3d_solve import surface_load
    from validate_566 import rbe3_force, rbe3_moment_z
    X, T = box_mesh(jitter=0.1)
    faces, _ = boundary_faces(T)
    n, ids = 3*len(X), np.array([3, 8, 21, 40, 41])
    assert np.allclose(loads.surface_load(X, faces, n, 1, 5.0), surface_load(X, faces, n, 1, 5.0))
    assert np.allclose(loads.rbe3_force(X, ids, n, (1, 2, 3)), rbe3_force(X, ids, n, (1, 2, 3)))
    assert np.allclose(loads.rbe3_moment_z(X, ids, n, 7.0), rbe3_moment_z(X, ids, n, 7.0))


@pytest.mark.parametrize("weighted", [False, True])
def test_spread_load_delivers_exactly_the_force_and_moment_asked_for(weighted):
    rng = np.random.default_rng(0)
    X = rng.normal(size=(40, 3))*[5, 2, 1] + [100, -30, 7]
    ids = np.arange(5, 31)
    w = rng.uniform(0.1, 2, len(ids)) if weighted else None
    centre = X[ids].mean(axis=0) if w is None else (w[:, None]*X[ids]).sum(axis=0)/w.sum()
    want_F, want_M = np.array([3.0, -8.0, 2.0]), np.array([40.0, 7.0, -25.0])
    got_F, got_M = resultant(X, loads.spread_load(X, ids, 120, want_F, want_M, w), centre)
    assert np.allclose(got_F, want_F) and np.allclose(got_M, want_M)


def test_spread_load_contains_the_phase8_formulas():
    X, F = tube_faces(radius=9.55, length=8.0)                # a round, symmetric group
    ids, n = np.unique(F), 3*len(X)
    assert np.allclose(loads.spread_load(X, ids, n, (1, 2, 3)), loads.rbe3_force(X, ids, n, (1, 2, 3)))
    assert np.allclose(loads.spread_load(X, ids, n, moment=(0, 0, 9)), loads.rbe3_moment_z(X, ids, n, 9.0))


def test_phase8_moment_formula_adds_a_stray_moment_on_a_lopsided_group():
    """Why spread_load exists. On the GE winner this was the 1.93% torsion mismatch."""
    X = np.random.default_rng(3).normal(size=(30, 3))*[5, 2, 4]
    ids, n = np.arange(30), 90
    _, M_old = resultant(X, loads.rbe3_moment_z(X, ids, n, 1.0), X.mean(axis=0))
    _, M_new = resultant(X, loads.spread_load(X, ids, n, moment=(0, 0, 1.0)), X.mean(axis=0))
    assert np.abs(M_old[:2]).max() > 1e-3
    assert np.allclose(M_new, [0, 0, 1])


def test_a_moment_about_a_line_of_nodes_is_refused():
    X = np.column_stack([np.linspace(0, 5, 9), np.zeros(9), np.zeros(9)])
    with pytest.raises(ValueError, match="lever arm"):
        loads.spread_load(X, np.arange(9), 27, moment=(1.0, 0, 0))


def test_area_weights_make_the_load_independent_of_mesh_grading():
    X, T = box_mesh((6, 3, 3), (6, 3, 3))
    X[:, 1] = 3*(X[:, 1]/3)**2                                 # crowd nodes toward y = 0
    faces, _ = boundary_faces(T)
    top = faces[(X[faces][:, :, 2] > 3 - 1e-9).all(axis=1)]
    ids = np.unique(top)
    even = loads.spread_load(X, ids, 3*len(X), (0, 0, 1.0), weights=loads.nodal_areas(X, top)[ids])
    _, M = resultant(X, even, np.array([3.0, 1.5, 3.0]))
    assert np.allclose(M, 0, atol=1e-12)                       # acts at the face's centre
    _, M = resultant(X, loads.spread_load(X, ids, 3*len(X), (0, 0, 1.0)), np.array([3.0, 1.5, 3.0]))
    assert abs(M[0]) > 0.1                                     # equal shares do not


def test_fit_cylinder_in_any_direction():
    axis, centre = np.array([1.0, 2.0, -0.5]), np.array([10.0, -4.0, 3.0])
    X, F = tube_faces(radius=2.5, length=7.0, axis=axis, centre=centre, n=96)
    a, c, r = loads.fit_cylinder(X, F)
    assert np.isclose(abs(a @ axis)/np.linalg.norm(axis), 1, atol=1e-10)
    assert np.linalg.norm(np.cross(c - centre, a)) < 1e-8       # c is on the axis
    assert np.isclose(r, 2.5, rtol=1e-3)                        # flat facets sit slightly inside


def test_bearing_load_matches_phase7_pin_load():
    from optimize_bracket import pin_load
    X, F = tube_faces(radius=0.15, length=2.0, centre=(2.0, 1.1, 1.0), n=40)
    for d in [(0, 1, 0), (0.6, -0.8, 0)]:
        ours = loads.bearing_load(X, F, 3*len(X), 7.0*np.array(d))
        theirs = pin_load(X, F, 3*len(X), d, 7.0, np.array([2.0, 1.1, 0.0]))
        assert np.allclose(ours, theirs, atol=1e-12)


def test_bearing_load_along_the_hole_is_refused():
    X, F = tube_faces()
    with pytest.raises(ValueError, match="perpendicular"):
        loads.bearing_load(X, F, 3*len(X), (0, 0, 1.0))


def test_pressure_pushes_into_the_part():
    X, T = box_mesh()
    faces, _ = boundary_faces(T)
    top = faces[(X[faces][:, :, 2] > 3 - 1e-9).all(axis=1)]
    F, _ = resultant(X, loads.pressure_load(X, top, 3*len(X), 2.0), 0)
    assert np.allclose(F, [0, 0, -2.0*12.0])                    # 4 x 3 mm face, pushed down
    F, M = resultant(X, loads.pressure_load(X, faces, 3*len(X), 2.0), X.mean(axis=0))
    assert np.allclose(F, 0, atol=1e-10) and np.allclose(M, 0, atol=1e-10)


def test_free_motions_are_named():
    X, _ = box_mesh()
    base = np.where(X[:, 2] < 1e-9)[0]
    xyz = (3*base[:, None] + np.arange(3)).ravel()
    assert loads.free_motions(X, xyz) == []
    assert len(loads.free_motions(X, np.array([], int))) == 6
    assert sorted(loads.free_motions(X, 3*base + 2)) == ["rotating about z", "sliding along x", "sliding along y"]
    one_node = loads.free_motions(X, np.array([0, 1, 2]))
    assert sorted(one_node) == ["rotating about x", "rotating about y", "rotating about z"]
    edge = np.where((X[:, 0] < 1e-9) & (X[:, 2] < 1e-9))[0]      # a hinge along y
    assert loads.free_motions(X, (3*edge[:, None] + np.arange(3)).ravel()) == ["rotating about y"]


def test_free_motions_needs_little_memory():
    """The finished GE part has 45,000 held DOFs. A full SVD makes a square matrix of that size."""
    import tracemalloc
    X = np.random.default_rng(0).normal(size=(4000, 3))
    tracemalloc.start()
    found = loads.free_motions(X, np.arange(9000))
    peak = tracemalloc.get_traced_memory()[1]
    tracemalloc.stop()
    assert found == [] and peak < 20e6


# ---------------------------------------------------- the loads of a piston and of an upright, derived by Dexter by hand
GT3 = dict(crank_radius=0.045, rod_length=0.140, rpm=4300, mass=0.656, bore=0.086)


def test_the_piston_is_pulled_back_at_the_top_and_pushed_up_at_the_bottom():
    assert loads.piston_loads(0, 0, **GT3)["acceleration"] == pytest.approx(-12057, abs=1)
    assert loads.piston_loads(180, 0, **GT3)["acceleration"] == pytest.approx(6192, abs=1)


def test_firing_at_the_top():
    p = loads.piston_loads(0, 150, **GT3)
    assert p["gas"] == pytest.approx(87.1e3, abs=50) and p["rod"] == pytest.approx(79.2e3, abs=50) and p["side"] == 0


def test_the_side_force_at_15_degrees():
    p = loads.piston_loads(15, 120, **GT3)
    assert p["rod_angle"] == pytest.approx(4.77, abs=0.005) and p["side"] == pytest.approx(5.20e3, abs=5)


def test_without_gas_the_piston_pulls_on_the_rod():
    assert loads.piston_loads(0, 0, **GT3)["rod"] == pytest.approx(-7.91e3, abs=5)


CAR = dict(mass=1250, wheelbase=2.507, track=1.70, height=0.45, front_share=0.42, wheel_radius=0.34, caliper_radius=0.165, grip=1.5)


@pytest.mark.parametrize("downforce, g, Fy, Fz, M, Fx, Fz_brake, Fc", [
    (0, 1.5, 6930, 4620, 2356, 6339, 4226, 13062), (5300, 2.15, 9925, 6617, None, 9079, 6052, 18708)])
def test_the_loads_of_a_front_upright(downforce, g, Fy, Fz, M, Fx, Fz_brake, Fc):
    u = loads.upright_loads(**CAR, downforce=downforce)
    assert u["acceleration"]/9.81 == pytest.approx(g, abs=0.005)
    c, b = u["cornering"], u["braking"]
    assert (c["side"], c["wheel"]) == pytest.approx((Fy, Fz), abs=1)
    assert M is None or c["moment"] == pytest.approx(M, abs=1)
    assert (b["brake"], b["wheel"], b["caliper"]) == pytest.approx((Fx, Fz_brake, Fc), abs=1)


def test_without_a_word_there_is_no_downforce():
    assert loads.upright_loads(**CAR) == loads.upright_loads(**CAR, downforce=0)
