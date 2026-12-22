"""Shapes with known answers for every clean-up step: distances, holes, gaps, walls."""
import numpy as np
import pytest

from caldera.surface import (Field, close_gaps, contour, distance, find_walls, surface_distance, thicken,
                             vertex_normals)

H = 0.25


def grid(size=(12, 12, 12), h=H):
    """Coordinates of a grid centred on the origin, as (x, y, z) arrays, and its origin."""
    n = [int(round(s/h)) + 1 for s in size]
    lo = -h*(np.array(n) - 1)/2
    return np.meshgrid(*(lo[k] + h*np.arange(n[k]) for k in range(3)), indexing="ij"), lo


def tilt(x, y, z):
    """Rotated coordinates, so that no wall lines up with the grid."""
    a = np.array([[2, 1, 2], [-2, 2, 1], [-1, -2, 2]])/3.0
    return [a[k, 0]*x + a[k, 1]*y + a[k, 2]*z for k in range(3)]


def inner(P, limit=4.5):
    """Points away from the edge of the grid. The test walls run out of the grid there; a
    real part never does, because its grid has a margin."""
    return np.abs(P).max(axis=1) < limit


def volume(phi, h=H):
    """Volume of the material, with the cut grid cells counted in part."""
    return np.clip(0.5 - phi/h, 0, 1).sum()*h**3


def test_distance_repairs_a_distorted_field():
    (x, y, z), lo = grid()
    r = np.sqrt(x*x + y*y + z*z)
    d = distance(r**2 - 16, H, band=2.0)                # zero at r = 4, but its slope is 8, not 1
    near = np.abs(r - 4) < 1.5
    assert np.abs(d - (r - 4))[near].max() < 0.08*H
    assert (d[r < 1.5] == -2).all() and (d[r > 6.5] == 2).all()


def test_contour_is_closed_and_faces_outward():
    (x, y, z), lo = grid()
    v, f, n = contour(np.sqrt(x*x + y*y + z*z) - 4, H, lo)
    a, b, c = v[f[:, 0]], v[f[:, 1]], v[f[:, 2]]
    assert np.isclose(np.einsum("ij,ij->", a, np.cross(b, c))/6, 4/3*np.pi*4**3, rtol=0.005)
    assert (np.einsum("ij,ij->i", vertex_normals(v, f), v)/4 > 0.99).all()


def test_field_is_evaluated_between_grid_points():
    (x, y, z), lo = grid()
    f = Field(np.sqrt(x*x + y*y + z*z) - 4, lo, H)
    P = np.random.default_rng(0).normal(size=(200, 3))
    P *= (np.random.default_rng(1).uniform(2, 5, 200)/np.linalg.norm(P, axis=1))[:, None]
    assert np.abs(f(P) - (np.linalg.norm(P, axis=1) - 4)).max() < 0.02*H


def test_surface_distance_is_negative_inside():
    from conftest import box_mesh
    from caldera.mesh import boundary_faces
    X, T = box_mesh((2, 2, 2), (4, 4, 4))
    d = surface_distance(np.array([[2, 2, 1.0], [2, 2, -1], [0.5, 2, 2], [5, 5, 4]]), X, boundary_faces(T)[0])
    assert np.allclose(d, [-1, 1, -0.5, np.sqrt(2)])


def test_closing_fills_a_pinhole_and_leaves_everything_else_alone():
    (x, y, z), lo = grid((20, 12, 6))
    slab = np.abs(z) - 2.0
    pin, bolt = 0.8 - np.hypot(x + 5, y), 3.0 - np.hypot(x - 4, y)       # holes of radius 0.8 and 3
    phi = distance(np.maximum(slab, np.maximum(pin, bolt)), H, 3.0)
    new = close_gaps(phi, H, r=1.2)
    mid = np.abs(z) < 1.0
    assert (new[mid & (np.hypot(x + 5, y) < 0.8)] < 0).all()             # filled
    ring = mid & (np.abs(np.hypot(x - 4, y) - 3) < 1)
    assert np.abs(new - phi)[ring].max() < 0.1*H                         # the large hole keeps its size
    far = np.hypot(x + 5, y) > 2.5
    assert np.isclose(volume(new[far]), volume(phi[far]), rtol=1e-3)


def test_closing_rounds_an_inside_corner_with_its_radius():
    (x, y, z), lo = grid((14, 14, 4))
    phi = distance(np.minimum(x, y), H, 4.0)                             # material where x < 0 or y < 0
    f = Field(close_gaps(phi, H, r=2.0), lo, H)
    s = np.linspace(0, 2, 200)
    on_diagonal = f(np.stack([s, s, 0*s], axis=1))
    depth = s[np.argmax(on_diagonal > 0)]*np.sqrt(2)
    assert np.isclose(depth, 2*(np.sqrt(2) - 1), atol=0.6*H)             # fillet of radius 2


@pytest.mark.parametrize("w", [0.8, 1.6, 2.2])
def test_wall_thickness_is_measured_between_grid_points(w):
    (x, y, z), lo = grid()
    u, v, n = tilt(x, y, z)
    walls = find_walls(np.abs(n) - w/2, H, lo, t=3.0)
    walls = walls[inner(walls.middle)]
    assert len(walls) > 1000
    assert np.abs(walls.thickness - w).max() < 0.1*H
    assert np.allclose(np.abs(walls.side_a @ np.array([-1, -2, 2])/3), w/2, atol=0.1*H)      # points on the surfaces


def test_corners_are_not_walls():
    (x, y, z), lo = grid()
    u, v, n = tilt(x, y, z)
    box = np.maximum(np.maximum(np.abs(u), np.abs(v)), np.abs(n)) - 3.0
    assert len(find_walls(box, H, lo, t=2.0).thickness) == 0             # 90 degree edges stay sharp
    wedge = np.maximum(np.abs(n) - np.tan(np.radians(12))*u, u - 5)      # a 24 degree feather edge
    assert len(find_walls(wedge, H, lo, t=2.0).thickness) > 0


@pytest.mark.parametrize("w", [0.6, 1.0, 1.4])
def test_a_thin_wall_gets_the_thickness_asked_for_and_no_more(w):
    """Phase 10 grew every thin wall by t/2 on each side, so a wall of 1.4 became 3.0."""
    (x, y, z), lo = grid()
    u, v, n = tilt(x, y, z)
    new, stuck = thicken(np.abs(n) - w/2, H, lo, t=1.5)
    middle = np.abs(np.stack([x, y, z])).max(axis=0) < 4
    T = 2*(np.abs(n) - new)[middle & (np.abs(new) < 0.5)]
    assert T.min() > 1.5 - 0.1*H and T.max() < 1.5 + 0.6*H
    assert len(stuck) == 0


def test_thick_parts_do_not_change():
    (x, y, z), lo = grid()
    u, v, n = tilt(x, y, z)
    phi = np.maximum(np.maximum(np.abs(u), np.abs(v)), np.abs(n)) - 3.0
    new, _ = thicken(phi, H, lo, t=1.5)
    assert np.array_equal(new, phi)


def test_a_thin_rod_becomes_a_rod_of_the_right_diameter():
    (x, y, z), lo = grid()
    u, v, n = tilt(x, y, z)
    new, _ = thicken(np.hypot(u, v) - 0.5, H, lo, t=1.8)
    f = Field(new, lo, H)
    a = np.array([[2, 1, 2], [-2, 2, 1], [-1, -2, 2]])/3.0
    th = np.linspace(0, 2*np.pi, 40)
    for r, inside in ((0.9 - 0.15*H, True), (0.9 + 0.7*H, False)):
        ring = r*(np.outer(np.cos(th), a[0]) + np.outer(np.sin(th), a[1]))
        assert ((f(ring) < 0) == inside).all()


def test_a_wall_against_the_design_space_grows_inward_only():
    (x, y, z), lo = grid()
    envelope = z - 3.0                                                    # the design space ends at z = 3
    skin = np.maximum(z - 9, 2.3 - z)                                     # material above z = 2.3: 0.7 thick in the space
    new, stuck = thicken(skin, H, lo, t=1.5, envelope=envelope)
    f = Field(new, lo, H)
    line = np.stack([0*np.arange(100), 0*np.arange(100), np.linspace(0, 3, 100)], axis=1)
    bottom = line[np.argmax(f(line) < 0), 2]
    assert np.isclose(bottom, 1.5, atol=0.4*H) and bottom <= 1.5 + 0.1*H
    assert len(stuck) == 0


def test_a_design_space_that_is_itself_too_thin_is_reported():
    (x, y, z), lo = grid()
    phi = np.full(x.shape, -3.0)                                          # material everywhere
    new, stuck = thicken(phi, H, lo, t=1.5, envelope=np.abs(z) - 0.5)
    assert len(stuck) > 0 and np.isclose(stuck.thickness.min(), 1.0, atol=0.1*H)
