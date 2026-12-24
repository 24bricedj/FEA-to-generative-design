"""From an optimized density to one clean solid."""
import numpy as np
from scipy.optimize import brentq
from test_optimize import model
from test_surface import bend

from caldera.optimize import Design
from caldera.surface import design_field


def design(m, nodal):
    """A design whose filtered density at the nodes is the given function of (x, y, z)."""
    n = np.clip(nodal(*m.nodes.T), 0, 1)
    rho_b = np.where(m.keep, 1.0, (n[m.tets].mean(axis=1) > 0.5).astype(float))
    return Design(rho_b, rho_b, {"volume": rho_b @ m.V}, True, "", nodal=n)


def hole(x, y, z, r=6.0, at=(20, 12)):
    """Density with a round hole through the plate; the 0.5 contour is at radius r."""
    return 0.5 + (np.hypot(x - at[0], z - at[1]) - r)/8


def plate(**changes):
    changes.setdefault("keep", [{"around": "wall", "thickness": 3}, {"around": "tip", "thickness": 3}])
    return model(constraints={"max_stress": 14}, stress={"exclude": 3}, **changes)


def test_the_solid_has_the_volume_of_the_design():
    m = plate()
    d = design(m, hole)
    f = design_field(m, d, h=0.25).field
    P = np.random.default_rng(0).uniform([0, 0, 0], [40, 4, 24], (200_000, 3))
    assert np.isclose((f(P) < 0).mean()*m.V.sum(), d.info["volume"], rtol=0.01)


def test_the_surface_is_smooth_although_the_mesh_is_coarse():
    """2 mm elements, yet the hole is round to within 0.15 mm."""
    f = design_field(plate(), design(plate(), hole), h=0.25).field
    th, r = np.linspace(0, 2*np.pi, 60, endpoint=False), np.linspace(3, 9, 241)
    edge = [r[np.argmax(f(np.stack([20 + r*np.cos(t), 2 + 0*r, 12 + r*np.sin(t)], axis=1)) < 0)] for t in th]
    assert np.ptp(edge) < 0.3 and np.isclose(np.mean(edge), 6, atol=0.3)


def test_solid_zones_keep_their_exact_shape():
    f = design_field(plate(), design(plate(), lambda x, y, z: 0*x), h=0.25)       # the optimizer wants nothing at all
    x = np.linspace(0, 6, 241)
    line = f.field(np.stack([x, 0*x + 2, 0*x + 12], axis=1))
    assert (line[x < 2.9] < 0).all() and np.isclose(x[np.argmax(line > 0)], 3.0, atol=0.05)


def test_a_solid_zone_joins_the_surface_without_a_crease():
    """The end face of a zone at x = 3 and a surface that leaves it at 20 degrees. The ball that rounds all hollows fills only 0.015 mm there,
    less than the closing notices (a tenth of a grid step). So the crease stayed as it was, and at such a one the stress kept rising."""
    def leaning(x, y, z):
        return 0.5 + (3 + np.tan(np.radians(20))*(z - 12) - x)/8
    f = design_field(plate(), design(plate(), leaning), h=0.25).field
    z = np.linspace(4, 20, 100)
    edge = [brentq(lambda s: f([[s, 2, t]])[0], 2, 8) for t in z]
    assert np.isclose(edge[0], 3, atol=0.05) and edge[-1] > 5                                    # the zone below, the surface above
    assert bend(f, np.c_[edge, 0*z + 2, z], within=0.25) < 12


def test_the_surface_runs_straight_out_through_the_wall_of_the_design_space():
    f = design_field(plate(), design(plate(), hole), h=0.25).field
    P = np.random.default_rng(0).uniform([14, 0, 4], [26, 0, 20], (300, 3))
    assert np.abs(f(P + [0, -0.4, 0]) - f(P + [0, 0.4, 0])).max() < 0.1


def test_pinholes_are_closed_and_wanted_holes_stay():
    def two(x, y, z):
        return np.minimum(hole(x, y, z), 0.5 + (np.hypot(x - 32, z - 5) - 1.0)/2)
    m = plate(manufacturing={"min_wall": 1.5, "min_gap": 4})
    f = design_field(m, design(m, two), h=0.3).field
    assert f([[32, 2, 5]])[0] < 0 < f([[20, 2, 12]])[0]


def test_loose_bits_and_closed_cavities_are_removed():
    def blobs(x, y, z):
        return np.maximum(hole(x, y, z, 9), 0.5 + (3 - np.hypot(x - 20, z - 12))/6)       # an island in the hole
    f = design_field(plate(), design(plate(), blobs), h=0.25)
    assert f.field([[20, 2, 12]])[0] > 0 and any("loose" in n for n in f.notes)

    m = model(constraints={"max_stress": 14}, geometry={"file": "none.vtk"})
    big = design(m, lambda x, y, z: 0*x + 1)
    f = design_field(m, big, h=0.25)
    assert (f.field.values[f.inside] < 0).all()


def test_thin_walls_are_brought_up_to_the_minimum():
    """Two holes with 2 mm between them, and a minimum wall of 3 mm."""
    def pair(x, y, z):
        return np.minimum(hole(x, y, z, 5, (14, 12)), hole(x, y, z, 5, (26, 12)))

    def width(**limits):
        m = plate(manufacturing=limits)
        x = np.linspace(16, 24, 801)
        solid = design_field(m, design(m, pair), h=0.25).field(np.stack([x, 0*x + 2, 0*x + 12], axis=1)) < 0
        return solid.sum()*(x[1] - x[0])
    assert 1.5 < width(min_gap=0.6) < 2.5
    assert 2.95 < width(min_gap=0.6, min_wall=3.0) < 3.3
