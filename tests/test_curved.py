"""Smooth surfaces through the nodes of a triangle mesh."""
import numpy as np
from conftest import box_mesh, tube_faces

from caldera.curved import inside_corners, Curved, corner_normals, rounded
from caldera.mesh import boundary_faces, shells


def ball_surface(n=3, r=5.0):
    import trimesh
    s = trimesh.creation.icosphere(subdivisions=n, radius=r)
    return np.asarray(s.vertices), np.asarray(s.faces)


def test_new_surface_nodes_land_on_the_curved_surface():
    """A sphere of 320 flat triangles: their midpoints are 0.07 mm too deep. Curved patches
    put them back to within a few micrometres."""
    X, F = ball_surface(2)
    c = Curved(X, F)
    mid = c(np.arange(len(F)), np.tile([0.5, 0.5, 0], (len(F), 1)))
    centre = c(np.arange(len(F)), np.full((len(F), 3), 1/3))
    assert 5 - np.linalg.norm(X[F[:, :2]].mean(axis=1), axis=1).min() > 0.06
    assert np.abs(np.linalg.norm(mid, axis=1) - 5).max() < 0.004
    assert np.abs(np.linalg.norm(centre, axis=1) - 5).max() < 0.004


def test_flat_faces_and_sharp_edges_stay_as_they_are():
    X, T = box_mesh((3, 3, 3), (3, 3, 3))
    F, _ = boundary_faces(T)
    c, w = Curved(X, F), np.random.default_rng(0).dirichlet([1, 1, 1], len(F))
    assert np.allclose(c(np.arange(len(F)), w), np.einsum("ij,ijk->ik", w, X[F]))
    n = corner_normals(X, F)
    assert np.allclose(np.abs(n).max(axis=2), 1)                          # every corner has a pure x, y or z normal


def test_a_faceted_hole_becomes_round():
    """16 facets around a hole of radius 5 are 0.1 mm off in the middle; after rounding a few
    micrometres. The surface stays closed, and each new triangle knows its old one."""
    X, F = tube_faces(radius=5.0, length=8.0, n=16, m=4)
    X2, F2, old = rounded(X, F, 2)
    assert len(F2) == 16*len(F) and np.array_equal(X2[:len(X)], X)
    r = np.hypot(X2[:, 0], X2[:, 1])
    inner = np.abs(X2[:, 2]) < 2.5                                        # the open ends have no neighbours to learn from
    assert 5 - np.hypot(*X[F].mean(axis=1)[:, :2].T).min() > 0.08 and np.abs(r - 5)[inner].max() < 0.004
    away = np.linalg.norm(X2[F2].mean(axis=1) - X[F[old]].mean(axis=1), axis=1)
    assert away.max() < 1.5 and (np.bincount(old) == 16).all()
    B, T = box_mesh((2, 2, 2), (2, 2, 2))
    B2, G2, _ = rounded(B, boundary_faces(T)[0], 1)
    label, volume = shells(B2, G2)
    assert len(volume) == 1 and np.isclose(volume[0], 8)


def test_the_rim_of_a_round_bar_follows_the_circle():
    """At a sharp edge a flat face meets a round one. Each side alone would draw the edge
    differently: straight, or curved. It runs along both surfaces, so its direction is at right
    angles to both normals."""
    n, r = 16, 5.0
    X, F = tube_faces(radius=r, length=8.0, n=n, m=4, inward=False)
    ring = np.arange(n)
    caps = [np.c_[np.full(n, len(X)), (ring + 1) % n, ring], np.c_[np.full(n, len(X) + 1), 4*n + ring, 4*n + (ring + 1) % n]]
    X, F = np.vstack([X, [0, 0, -4], [0, 0, 4]]), np.vstack([F, *caps])
    X2, F2, old = rounded(X, F, 2)
    side = np.unique(F2[old < len(F) - 2*n])
    end = np.unique(F2[old >= len(F) - 2*n])
    assert np.abs(np.hypot(*X2[side, :2].T) - r).max() < 0.004                        # flat sides are 0.096 off
    assert np.allclose(np.abs(X2[end, 2]), 4, atol=1e-12) and np.hypot(*X2[end, :2].T).max() < r + 0.004
    label, volume = shells(X2, F2)
    assert np.isclose(volume.sum(), 0.5*64*r*r*np.sin(2*np.pi/64)*8, rtol=0.001)      # a bar with 64 flat sides now


def test_inside_corners_are_found_and_outside_ones_are_not():
    """An L with one inside corner of 90 degrees, 4 mm long, at x = y = 4."""
    X, T = box_mesh((8, 8, 4), (8, 8, 4), jitter=0.0)
    c = X[T].mean(axis=1)
    F, _ = boundary_faces(T[~((c[:, 0] > 4) & (c[:, 1] > 4))])
    a, b = inside_corners(X, F).T
    assert np.allclose(X[np.r_[a, b]][:, :2], 4) and np.isclose(np.linalg.norm(X[a] - X[b], axis=1).sum(), 4)
    whole, _ = boundary_faces(T)
    assert len(inside_corners(X, whole)) == 0
    assert len(inside_corners(X, whole[:, ::-1])) > 0                     # the same box as a hole: every edge is an inside corner
