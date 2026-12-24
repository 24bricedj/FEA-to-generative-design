"""Shapes with known answers for every clean-up step: distances, holes, gaps, walls."""
import numpy as np
import pytest
from scipy import ndimage
from scipy.optimize import brentq
from scipy.spatial import cKDTree

from caldera.part import hollows
from caldera.surface import (DesignField, Field, Repair, clean, close_gaps, contour, distance, find_walls, near_change, reinforce, run_on, smooth_where,
                             thicken, touch_up, trim, vertex_normals, widen)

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


def bend(f, X, within):
    """By how many degrees the surface f = 0 turns inward near the points X, at most, within so many mm. A fillet of radius r turns by within/r."""
    slope = lambda P, e=0.02: np.stack([f(P + d) - f(P - d) for d in e*np.eye(3)], axis=1)/(2*e)
    P = np.concatenate([X + np.random.default_rng(k).normal(0, 0.3*f.h, X.shape) for k in range(12)])
    for _ in range(6):                                                              # onto the surface
        g = slope(P)
        P = P - (f(P)/(g*g).sum(axis=1))[:, None]*g
    n, tree, most = slope(P), cKDTree(P), 0.0
    n /= np.linalg.norm(n, axis=1)[:, None]
    for i in range(0, len(P), 5):
        k = np.array(tree.query_ball_point(P[i], within))
        inward = np.einsum("ij,ij->i", P[k] - P[i], n[k] - n[i]) < 0
        most = max(most, (np.degrees(np.arccos(np.clip(n[k] @ n[i], -1, 1)))*inward).max())
    return most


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


def angle(r, size=(20, 20, 40)):
    """Two walls that meet along z in an inside edge of radius r at the origin (material where x < 0 or y < 0)."""
    (x, y, z), lo = grid(size)
    phi = np.where((x < r) & (y < r), r - np.hypot(np.minimum(x - r, 0), np.minimum(y - r, 0)), np.minimum(x, y))
    return x, y, z, lo, phi


def fillet(phi, lo, z, h=H):
    """Radius of the inside edge at the height z, from where the surface crosses the diagonal x = y."""
    f, t = Field(phi, lo, h), np.linspace(-1, 6, 2801)
    on = t[np.flatnonzero(f(np.c_[t, t, np.full(len(t), z)]) > 0)[0]]          # r - r/sqrt(2) in each direction
    return on/(1 - np.sqrt(0.5))


def repair(place, radius=0.0, added=0.0, reach=(3.0, 10.0)):
    return Repair(np.array([place], float), np.array([radius]), np.array([added]), reach)


def test_only_the_hollow_at_a_hot_place_gets_rounder():
    """The rest of the surface stays exactly as it was, and in between the radius changes gradually."""
    x, y, z, lo, phi = angle(2.0)
    new = reinforce(phi, H, lo, repair((0.6, 0.6, 0), radius=4.0), least=1.0)
    assert np.isclose(fillet(phi, lo, 0), 2.0, atol=0.1)
    assert 4.0 <= fillet(new, lo, 0) < 4.9 and 4.0 <= fillet(new, lo, 2.5) < 4.9                 # radii come in steps of 19%
    along = np.array([fillet(new, lo, h) for h in np.arange(2.5, 12, 0.5)])
    assert (np.diff(along) < 0.06).all() and np.diff(along).min() > -0.45 and np.isclose(along[-3:], 2.0, atol=0.1).all()
    beyond = (np.abs(z) > 10.5) & (phi < 1)                              # deeper in the air, the values are cut off
    assert np.abs(new - phi)[beyond].max() < 1e-6 and (new <= phi + 1e-6).all()


def test_filling_does_nothing_where_the_ball_fits_already():
    x, y, z, lo, phi = angle(4.0)
    for place, r in ((0.0, 8.0, 0.0), 4.0), ((1.2, 1.2, 0), 3.0):              # a flat wall, and a hollow that is rounder than asked for
        assert np.abs(reinforce(phi, H, lo, repair(place, radius=r, reach=(1.0, 2.0)), least=1.0) - phi).max() < 0.1*H


def test_a_filled_slot_does_not_end_in_a_point():
    """A plate of 4 mm with a slot of 3 mm. The filling at a hot place in the slot gets thinner and thinner on the way out, on both sides of
    the slot. Where the two sides met, they left a point: at such a one a small plate went from 14 to 36 MPa."""
    (x, y, z), lo = grid((40, 20, 10))
    phi = distance(np.maximum(np.abs(z) - 2, 1.5 - np.abs(y)), H, 4.0)
    new = reinforce(phi, H, lo, repair((-12, 1.5, 0), radius=4.0), least=1.0)
    X, F, _ = contour(new, H, lo)
    slot = X[(np.abs(X[:, 2]) < 1.7) & (np.abs(X[:, 1]) < 2.5) & (np.abs(X[:, 0]) < 17)]
    end = slot[(np.abs(slot[:, 1]) < 0.2) & (slot[:, 0] > -12), 0].min()
    assert -9 < end < -3                                                                    # the slot is closed up to here
    assert hollows(X, F, slot, 0.5).min() > 0.7                                             # measured on a grid of 0.25 mm


def test_a_wall_gets_thicker_at_a_hot_place_only():
    """A plate of 4 mm: 0.3 mm more at the place, half of that on the way out, nothing further away. The other side of the plate is 4 mm further
    away from the place, and gets that much less."""
    (x, y, z), lo = grid((30, 30, 8))
    new = reinforce(np.abs(z) - 2, H, lo, repair((0, 0, 2), added=0.3), least=1.0)
    f, r = Field(new, lo, H), np.linspace(0, 14, 57)
    up = lambda side: -f(np.c_[r, 0*r, np.full(len(r), 2.0*side)])              # how far the surface has moved
    fade = lambda d: 0.3*(lambda t: t*t*(3 - 2*t))(np.clip((10 - d)/7, 0, 1))
    assert np.allclose(up(1), fade(r), atol=0.01) and np.allclose(up(-1), fade(np.hypot(r, 4)), atol=0.01)
    assert np.allclose(up(1)[r < 2.5], 0.3, atol=0.01) and 0.27 < up(-1)[0] < 0.3 and np.allclose(up(1)[r > 10], 0, atol=1e-6)


def test_a_thicker_wall_does_not_make_the_hollow_beside_it_sharper():
    """Both walls of an inside corner of 2 mm radius move outward by 1 mm. That alone would leave a radius of 1 mm."""
    x, y, z, lo, phi = angle(2.0)
    new = reinforce(phi, H, lo, repair((0.6, 0.6, 0), added=1.0), least=1.6)
    X, F, _ = contour(new, H, lo)
    corner = X[(np.abs(X[:, 2]) < 0.5) & (np.hypot(X[:, 0] - 1, X[:, 1] - 1) < 2.5)]
    assert hollows(X, F, corner, 1.0).min() > 0.9*1.6


def test_a_repair_near_the_edge_of_the_grid_is_cut_off_there():
    x, y, z, lo, phi = angle(2.0, size=(20, 20, 10))
    new = reinforce(phi, H, lo, repair((0.6, 0.6, 5), radius=4.0, added=0.1), least=1.0)
    assert new.shape == phi.shape and fillet(new, lo, 4.0) > 3.9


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


@pytest.mark.parametrize("lean", [0, 25])                  # leaning by 30 or more, its edge is so sharp that it gets blunted
def test_a_wall_keeps_its_thickness_up_to_the_face_that_cuts_it(lean):
    """The design space ends at z = 0 and cuts through a wall of 1 mm, straight or at an angle.
    Brought up to 2 mm, the wall must be that thick right up to the cut, not end in a round tip."""
    (x, y, z), lo = grid((10, 6, 10))
    a = np.radians(lean)
    new, stuck = thicken(np.abs(x*np.cos(a) + z*np.sin(a)) - 0.5, H, lo, t=2.0, envelope=z)
    f, across = Field(new, lo, H), np.arange(-2, 2, 0.01)
    for depth in (0.02, 0.2, 0.5, 1.5):
        line = np.c_[(across + depth*np.sin(a))/np.cos(a), np.zeros(len(across)), np.full(len(across), -depth)]
        assert 1.95 < 0.01*(f(line) < 0).sum() < 2.3, depth
    assert len(stuck) == 0


def test_a_layer_on_the_design_space_keeps_its_thickness_up_to_the_next_face():
    """The same for a layer that lies on one face (x = 0) and is cut by another one (z = 0)."""
    h = 0.25
    x, y, z = np.meshgrid(np.arange(-3, 6, h), np.arange(-3, 3, h), np.arange(-8, 3, h), indexing="ij")
    new, stuck = thicken(x - 1.0, h, np.array([-3.0, -3, -8]), 2.0, envelope=np.maximum(-x, z))
    f, line = Field(new, [-3.0, -3, -8], h), np.arange(0, 5, 0.01)
    for depth in (0.02, 0.2, 0.5, 1.5, 4):
        top = line[f(np.c_[line, 0*line, np.full(len(line), -depth)]) < 0].max()
        assert 1.93 < top < 2.2, depth
    assert len(stuck) == 0


def test_a_wall_runs_on_only_through_another_face_than_its_own():
    """The design space ends at z = 0. A wall that stands on that face, or a layer that lies on another
    one (x = 0), goes on beyond it. A lip that lies on the face itself does not, even if its two
    sides are 60 degrees apart: on the GE bracket such lips grew 2 mm up the bolt recesses."""
    (x, y, z), lo = grid((8, 8, 8))
    edge, centre, r = Field(z, lo, H), np.array([[0, 0, -0.8]]), 0.8
    go = lambda across, own: run_on(edge, centre, np.array([across], float), np.array([own], float), r, H)
    for own in ((0, 0, 0), (1, 0, 0)):
        beyond, of = go((2, 0, 0), own)
        assert np.allclose(beyond[:, :2], 0) and 1.9*H < beyond[:, 2].max() < 3.1*H and (of == 0).all()
    half = np.radians(31)                                                         # 60 degrees and a little noise
    assert len(go((1.7*np.sin(half), 0, 1.7*np.cos(half)), (0, 0, 1))[0]) == 0


@pytest.mark.parametrize("angle", [30, 45, 55])
def test_the_blunt_end_of_a_wedge_gets_a_little_more(angle):
    """A triangle on the round end of a wedge spans up to 40 degrees of it and cuts off more than one on a
    flat wall does: 0.2 mm instead of 0.1 on the GE bracket. `ends` makes up for that, and only there."""
    (x, y, z), lo = grid((10, 6, 14))
    a, t, ends = np.radians(angle), 2.0, 0.3
    def thinnest(phi, **more):
        new = np.maximum(thicken(phi, H, lo, t, envelope=-x, **more)[0], -x)            # the design space ends at x = 0
        walls = find_walls(new, H, lo, 1.3*t)
        return walls[np.abs(walls.middle[:, 2]) < 4].thickness.min()
    wedge, flat = np.maximum(x*np.cos(a) + z*np.sin(a), -9 - x), np.maximum(x - 1, -9 - x)
    assert thinnest(wedge) < t + 0.3*H and thinnest(wedge, ends=ends) > t + ends - 0.2*H         # a slanted end is only accurate to that
    assert np.isclose(thinnest(flat, ends=ends), thinnest(flat))


def test_mending_stays_where_it_is_needed():
    """One spot of a large wall of 1.5 mm is to become 1.8 mm thick. The rest of the wall is thinner than
    that too, but nobody asked for it to grow."""
    (x, y, z), lo = grid((8, 16, 16))
    wall = DesignField(Field(np.abs(x) - 0.75, lo, H), np.ones(x.shape, bool), 0.5, wall=1.5, gap=3.0, envelope=np.full(x.shape, -9.0))
    new = touch_up(wall, [[0, 0, 0]], [], 0.3).field
    grown = new.values < wall.field.values - 0.02
    assert 1.75 < 2*np.interp(0, new(np.c_[np.linspace(0, 2, 200), np.zeros((200, 2))]), np.linspace(0, 2, 200)) < 2.0
    assert 1.0 < np.hypot(y, z)[grown].max() < 4.0


def test_near_change_misses_nothing():
    from scipy.ndimage import distance_transform_edt
    rng = np.random.default_rng(0)
    for shape in ((40, 33, 27), (16, 16, 16)):
        x = np.stack(np.meshgrid(*(np.arange(n) for n in shape), indexing="ij"), -1)
        inside = np.linalg.norm(x - rng.uniform(8, 14, 3), axis=-1) < 7.3
        inside[8:12] |= x[8:12, :, :, 1] < 4                       # a change exactly between two blocks
        exact = np.maximum(distance_transform_edt(inside), distance_transform_edt(~inside)) <= 5
        near = near_change(inside, 5)
        assert (near | ~exact).all() and (shape[0] == 16 or near.mean() < 0.95)


def test_widen_keeps_the_inside_of_a_large_region():
    m = np.zeros((90, 90, 90), bool)
    m[25:65, 25:65, 25:65] = True
    w = widen(m, 3)
    exact = ndimage.distance_transform_edt(~m) <= 3
    assert w[exact].all() and w.sum() < 64**3                    # it works in blocks of 4, so up to 11 cells more


def test_material_added_at_the_design_space_runs_straight_out_through_its_wall():
    """A slab 1 mm thick lies on the wall x = 0 of the design space and ends at z = 6. Brought up
    to 2 mm, its end must meet the wall squarely, not with a feathered or undercut edge."""
    h = 0.25
    x, y, z = np.meshgrid(np.arange(-3, 6, h), np.arange(0, 8, h), np.arange(0, 12, h), indexing="ij")
    origin = np.array([-3.0, 0, 0])
    phi = np.maximum(x - 1, z - 6)                              # it continues beyond the wall, as in design_field
    new, stuck = thicken(phi, h, origin, 2.0, envelope=-x)
    new = close_gaps(new, h, 1.0)
    f = Field(new, origin, h)
    heights = []
    for at in (0.05, 0.4, 0.8, 1.2):
        line = np.arange(4, 9, 0.01)
        heights.append(line[f(np.c_[np.full(len(line), at), np.full(len(line), 4.0), line]) < 0].max())
    assert np.ptp(heights) < 0.12 and len(stuck) == 0
    middle = f(np.array([[1.9, 4, 3], [2.2, 4, 3]]))
    assert middle[0] < 0 < middle[1]


@pytest.mark.parametrize("seed", range(4))
def test_clean_leaves_no_thin_walls_and_no_narrow_gaps(seed):
    """Random blobs, cut off by a design space with a flat wall and a round hole."""
    from scipy.ndimage import gaussian_filter
    h, t, gap = 0.4, 1.6, 2.4
    noise = gaussian_filter(np.random.default_rng(seed).normal(size=(56, 48, 44)), 3.2)
    x, y, z = np.meshgrid(*(h*np.arange(n) for n in noise.shape), indexing="ij")
    envelope = np.maximum(np.maximum(2 - x, 3 - np.hypot(y - 9, z - 9)), np.maximum(x - 20, np.maximum(2 - z, np.maximum(2 - y, np.maximum(y - 17, z - 15)))))
    phi = distance(noise.std()*0.1 - noise, h, 4.0)
    origin = np.zeros(3)
    before = find_walls(np.maximum(phi, envelope), h, origin, t)
    new, stuck = clean(phi, h, origin, t, gap, envelope)
    walls = find_walls(np.maximum(new, envelope), h, origin, t)
    edge = Field(envelope, origin, h)
    free = (edge(walls.side_a) < -0.4*h) | (edge(walls.side_b) < -0.4*h)
    assert before.thickness.min() < 0.5*t                                        # there was something to do
    assert (walls.thickness[free] < 0.9*t).sum() < 0.005*len(before)
    assert np.all(new <= phi + 1e-9)                                             # material is only added
    again = close_gaps(new, h, gap/2)
    assert ((again < -0.3*h) & (new > 0.3*h) & (envelope < 0)).sum() < 1e-4*new.size


def test_a_feather_edge_of_the_design_space_is_cut_off():
    """Where the design space comes to a point of 25 degrees, nothing can be added. The tip goes
    up to where a ball of diameter t fits: per mm of edge, r^2 2/sin(25)."""
    h, t, a = 0.125, 2.0, np.radians(25)
    x, y, z = np.meshgrid(np.arange(-24, 72)*h, np.arange(48)*h, np.arange(-16, 40)*h, indexing="ij")
    lo, wedge = np.array([-24*h, 0, -16*h]), np.maximum(-z, z*np.cos(a) - x*np.sin(a))
    phi, free = np.full(x.shape, -4.0), np.full(x.shape, 4.0)                     # everything is solid
    _, stuck = clean(phi, h, lo, t, 2*t, wedge)
    new = trim(phi, h, lo, t, stuck, wedge, free)
    walls = find_walls(np.maximum(new, wedge), h, lo, t)
    assert len(stuck) and (walls.thickness > 0.95*t).all()
    gone = (volume(wedge, h) - volume(np.maximum(new, wedge), h))/(47*h)
    assert np.isclose(gone, 2/np.sin(a), rtol=0.05)
    assert np.array_equal(new[x > 7] < 0, phi[x > 7] < 0)                         # nothing else moved
    held = trim(phi, h, lo, t, stuck, wedge, np.where(y < 3, -1.0, 1.0))
    assert (held[y < 2.9] < 0).all() and (held[(wedge < 0) & (y > 3.1) & (x < 1)] > 0).all()        # a solid zone keeps its tip


def test_trimming_leaves_a_wall_that_is_only_just_thick_enough():
    """A plate that comes to a point at one end. It is 0.04 grid steps thinner than asked, which
    counts as thick enough everywhere else, so only the point may go."""
    h, t, a = 0.25, 1.5, np.radians(25)
    (x, y, z), lo = grid((14, 6, 6), h)
    w = t - 0.04*h
    plate = np.maximum(np.abs(z) - w/2, (z + w/2)*np.cos(a) - (x + 5)*np.sin(a))
    phi = np.full(x.shape, -4.0)
    _, stuck = clean(phi, h, lo, t, 2*t, plate)
    new = trim(phi, h, lo, t, stuck, plate, np.full(x.shape, 4.0))
    full = -5 + w/np.tan(a)                                       # from here on the plate has its whole thickness
    middle = (np.abs(z) < h/2) & (plate < 0)
    assert len(stuck) and (new[middle & (x > full + 0.5)] < 0).all() and (new[middle & (x < full - 0.7)] > 0).all()


def test_a_web_between_two_bores_of_the_design_space_is_not_cut_open():
    """A pocket with a round bottom ends 1.2 mm above a cross bore. Its web is thinner than asked for and its sides lean, but it is
    no edge: it is thinnest in its middle. Cutting it would join the two and open a hole that nobody drew."""
    h, t = 0.25, 1.5
    (x, y, z), lo = grid((14, 14, 14), h)
    space = np.maximum(3 - np.hypot(y, z + 4), 3 - np.sqrt(x**2 + y**2 + (z - 3.2)**2))
    phi = np.full(x.shape, -4.0)
    _, stuck = clean(phi, h, lo, t, 2*t, space)
    assert stuck.wedge.any() and 1.1 < stuck.thickness.min() < 1.3
    assert trim(phi, h, lo, t, stuck, space, np.full(x.shape, 4.0)) is phi


def test_one_thin_place_is_enough_to_trim(monkeypatch):
    """A search for one neighbour returns a flat array, and the code broke on it."""
    from caldera import surface
    h, t, a = 0.25, 2.0, np.radians(25)
    x, y, z = np.meshgrid(np.arange(-12, 36)*h, np.arange(8)*h, np.arange(-8, 20)*h, indexing="ij")
    lo, wedge = np.array([-12*h, 0, -8*h]), np.maximum(-z, z*np.cos(a) - x*np.sin(a))
    phi = np.full(x.shape, -4.0)
    _, stuck = clean(phi, h, lo, t, 2*t, wedge)
    thinnest = stuck.thickness.argmin()
    find = surface.find_walls
    monkeypatch.setattr(surface, "find_walls", lambda *a, **k: (lambda w: w[[w.thickness.argmin()]])(find(*a, **k)))
    new = trim(phi, h, lo, t, stuck[[thinnest]], wedge, np.full(x.shape, 4.0))
    assert Field(new, lo, h)(stuck.middle[[thinnest]])[0] > 0 and (new[x > 7] < 0).all()


def test_a_thin_plate_of_the_design_space_is_not_cut():
    (x, y, z), lo = grid((10, 10, 4))
    phi, plate = np.full(x.shape, -4.0), np.abs(z) - 0.5
    new, stuck = clean(phi, H, lo, 2.0, 4.0, plate)
    assert len(stuck) and trim(phi, H, lo, 2.0, stuck, plate, np.full(x.shape, 4.0)) is phi


@pytest.mark.parametrize("shift", [0.0, 0.09])
def test_a_filled_valley_is_as_round_as_asked_for(shift):
    """The closing works on a grid, so its fillets are a little bumpy, and they begin with a kink. A fillet of 1.1 mm had places of 0.7 mm."""
    (x, y, z), lo = grid((9, 9, 4))
    valley = np.clip(np.minimum(x + y - shift, y - x - shift)*np.sqrt(0.5), -2.2, 2.2)                # two walls at right angles
    closed = close_gaps(valley, H, 1.1)
    f = Field(smooth_where(closed, np.abs(closed - valley) > 0.05*H), lo, H)
    X = contour(f.values, H, lo)[0]
    assert bend(f, X[(np.abs(X[:, 0]) < 2.5) & (np.abs(X[:, 2]) < 0.7)], within=0.33) < 1.3*np.degrees(0.33/1.1)


def test_smoothing_removes_a_step_and_leaves_a_thin_rod_alone():
    """Where the closing starts to fill a corner it leaves a small step, and a step is a notch."""
    (x, y, z), lo = grid((14, 8, 14))
    floor = z + 3 - 0.8*H*(x > -3)                                                # a step of 0.2 mm at x = -3
    rod = np.hypot(x - 3, z - 3) - 0.6
    phi = np.minimum(floor, rod)
    new = smooth_where(phi, np.abs(x + 3) < 1.5*H)
    v, f, n = contour(new, H, lo)
    near = (np.abs(v[:, 0] + 3) < 1.0) & (np.abs(v[:, 2] + 3) < 1) & (np.abs(v[:, 1]) < 3)
    slope = lambda f: np.abs(np.diff([brentq(lambda s: Field(f, lo, H)([[a, 0, s]])[0], -4, -2) for a in np.arange(-5, -1, 0.05)])).max()/0.05
    assert near.any() and slope(new) < 0.5*slope(phi)
    assert np.array_equal(new[x > 0], phi[x > 0])                                 # the rod is far from the step
    all_over = smooth_where(phi, np.ones(phi.shape, bool))
    walls = find_walls(distance(all_over, H, 2.0), H, lo, 2.0)
    rod_only = walls.thickness[walls.middle[:, 2] > 1]
    assert np.isclose(np.median(rod_only), 1.2, atol=0.06)
