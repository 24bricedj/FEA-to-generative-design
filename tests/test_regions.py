"""Regions are found on the input, and found again on a completely different mesh."""
import numpy as np
import pytest
from conftest import box_mesh, tube_faces

from caldera.mesh import boundary_faces, read_mesh_3d
from caldera.regions import Patch, Region, RegionError, closest_on_triangles, direction, find_on, select


@pytest.fixture(scope="module")
def bracket(bracket_file):
    m = read_mesh_3d(bracket_file)
    return m, boundary_faces(m.tets)[0]


def test_closest_point_on_a_triangle_matches_trimesh():
    from trimesh.triangles import closest_point
    rng = np.random.default_rng(0)
    tri, P = rng.normal(size=(20000, 3, 3)), 2*rng.normal(size=(20000, 3))
    assert np.allclose(closest_on_triangles(P, *tri.transpose(1, 0, 2)), closest_point(tri, P), atol=1e-9)


def test_patch_distance_is_exact_on_a_curved_patch():
    X, F = tube_faces(radius=5.0, length=20.0, n=60)
    rng = np.random.default_rng(1)
    P = np.column_stack([rng.uniform(-8, 8, (400, 2)), rng.uniform(-9, 9, 400)])
    d, Q, which = Patch(X[F]).closest(P)
    every = np.stack([np.linalg.norm(closest_on_triangles(P, *np.broadcast_to(t[:, None], (3, len(P), 3))) - P, axis=1)
                      for t in X[F]])
    assert np.allclose(d, every.min(axis=0), atol=1e-9)
    assert np.allclose(np.linalg.norm(Q - P, axis=1), d)
    near, _, _ = Patch(X[F]).closest(P, within=1.0)
    assert np.array_equal(np.isfinite(near), d <= 1.0)


def test_cylinders_select_the_same_faces_as_the_mesh_groups(bracket):
    m, faces = bracket
    bolts = select("bolts", {"cylinder": dict(axis="y", radius=0.15, centers=[[0.4, 0, 0.4], [3.6, 0, 0.4],
                                                                              [0.4, 0, 1.6], [3.6, 0, 1.6]])}, m, faces)
    pin = select("pin", {"cylinder": dict(axis="z", radius=0.15, center=[2.0, 1.1])}, m, faces)
    for region, group in ((bolts, "bolt"), (pin, "pin")):
        by_group = select(group, {"group": group}, m, faces)
        assert np.array_equal(region.nodes, by_group.nodes)
        assert np.array_equal(np.sort(region.faces, axis=0), np.sort(by_group.faces, axis=0))


def test_plane_box_sphere_and_combinations(bracket):
    m, faces = bracket
    bottom = select("b", {"plane": dict(normal="-y", offset=0.0)}, m, faces)
    assert np.isclose(bottom.area(m.nodes), 4*2 - 4*np.pi*0.15**2, rtol=0.02)
    half = select("h", {"all_of": [{"plane": dict(normal="y", point=[0, 0, 0])},
                                   {"box": [[-1, -1, -1], [2.0, 1, 3]]}]}, m, faces)
    assert 0 < len(half.faces) < len(bottom.faces)
    assert m.nodes[half.nodes][:, 0].max() <= 2.0 + 1e-2
    ball = select("s", [{"sphere": dict(center=[0, 0, 0], radius=0.6)}, {"group": "pin"}], m, faces)
    assert set(select("p", {"group": "pin"}, m, faces).nodes) < set(ball.nodes)


def test_mistakes_get_helpful_messages(bracket):
    m, faces = bracket
    with pytest.raises(RegionError, match="'corner' is empty.*box: .*spans"):
        select("corner", {"box": [[9, 9, 9], [10, 10, 10]]}, m, faces)
    with pytest.raises(RegionError, match="no surface group 'pins'.*bolt.*pin"):
        select("r", {"group": "pins"}, m, faces)
    with pytest.raises(RegionError, match="needs 'radius'"):
        select("r", {"cylinder": dict(axis="y", center=[0, 0, 0])}, m, faces)
    with pytest.raises(RegionError, match="unknown direction"):
        direction("w")
    with pytest.raises(RegionError, match="unknown selector"):
        select("r", {"cone": {}}, m, faces)


def test_a_wrong_radius_or_centre_is_answered_with_the_holes_that_are_there(bracket):
    """Whoever types in the measures of a CAD file gets one of them wrong some day."""
    m, faces = bracket
    with pytest.raises(RegionError, match=r"'bolts': .*radius 0\.2 around \[0\.4, 0\.4\].*along y: radius 0\.15 at \[0\.4, 0\.4\]"):
        select("bolts", {"cylinder": dict(axis="y", radius=0.2, centers=[[0.4, 0.4]])}, m, faces)
    with pytest.raises(RegionError, match=r"radius 0\.15 at \[0\.4, 0\.4\]"):
        select("bolts", {"cylinder": dict(axis="y", radius=0.2)}, m, faces)
    with pytest.raises(RegionError, match=r"between 3 and 4 .*radius 0\.15 at \[0\.4, 0\.4\]"):
        select("bolts", {"cylinder": dict(axis="y", radius=0.15, centers=[[0.4, 0.4]], range=[3, 4])}, m, faces)
    with pytest.raises(RegionError, match=r"along \[0\.6, 0\.8, 0\].*none"):
        select("bolts", {"cylinder": dict(axis=[0.6, 0.8, 0], radius=0.15, center=[0, 0, 0])}, m, faces)


def test_a_hole_in_two_pieces_is_listed_once():
    """The two ears of a clevis share one axis. Fitted to their triangles, it came out at 95 and at 94.99."""
    from types import SimpleNamespace
    ears = [tube_faces(radius=5.0, length=20.0, n=n) for n in (24, 31)]
    X = np.concatenate([x + [off, 95, 30*k] for k, (off, (x, _)) in enumerate(zip((0, 0.008), ears))])
    F = np.concatenate([ears[0][1], ears[1][1] + len(ears[0][0])])
    with pytest.raises(RegionError, match=r"along z: radius 5 at \[0(\.01)?, 95\]$"):
        select("clevis", {"cylinder": dict(axis="z", radius=6, centers=[[0, 95]])}, SimpleNamespace(nodes=X), F)


def test_one_wrong_centre_among_right_ones_is_no_small_matter(bracket):
    """Three of four bolts were found and held, and nothing was said about the fourth."""
    m, faces = bracket
    with pytest.raises(RegionError, match=r"around \[3\.6, 1\.5\].*along y: radius 0\.15 at \[3\.6, 1\.6\]"):
        select("bolts", {"cylinder": dict(axis="y", radius=0.15, centers=[[0.4, 0.4], [3.6, 0.4], [0.4, 1.6], [3.6, 1.5]])}, m, faces)
    with pytest.raises(RegionError, match=r"'ends': .*plane: .*offset: 4\.1.* one of its 2 entries"):
        select("ends", [{"plane": dict(normal="x", offset=0.0)}, {"plane": dict(normal="x", offset=4.1)}], m, faces)


def test_a_region_is_found_again_on_another_mesh(bracket, tmp_path):
    """The heart of the pipeline: nothing about node numbers survives a re-mesh."""
    from contextlib import redirect_stdout
    from io import StringIO
    from mesh_bracket3D import make_bracket
    m, faces = bracket
    with redirect_stdout(StringIO()):
        make_bracket(h=0.16, fname=str(tmp_path/"finer.msh"))
    new = read_mesh_3d(tmp_path/"finer.msh")
    new_faces = boundary_faces(new.tets)[0]
    for g in ("bolt", "pin"):
        old = select(g, {"group": g}, m, faces)
        found, ratio = find_on(old, new.nodes, new_faces, tol=0.02)
        assert np.array_equal(found.nodes, np.unique(new.face_groups[g]))
        assert 0.97 < ratio < 1.03


def test_the_back_side_of_a_thin_wall_is_not_the_region():
    """A plate 0.1 thick: both faces lie within tol of the patch, but only one faces the same way."""
    X, T = box_mesh((6, 6, 1), (6, 6, 0.1))
    F, _ = boundary_faces(T)
    top = F[(X[F][:, :, 2] > 0.1 - 1e-9).all(axis=1)]
    found, ratio = find_on(Region("top", top, np.unique(top), X[top]), X, F, tol=0.3)
    assert np.isclose(ratio, 1.0) and (X[found.nodes][:, 2] > 0.05).all()


def test_a_region_that_was_cut_away_is_reported():
    X, T = box_mesh()
    F, _ = boundary_faces(T)
    top = F[(X[F][:, :, 2] > 3 - 1e-9).all(axis=1)]
    region = Region("top", top, np.unique(top), X[top])
    with pytest.raises(RegionError, match="'top'.*can be found"):
        find_on(region, X*[1, 1, 0.8], F, tol=0.1)


def test_a_hexagonal_hole_is_not_round():
    from caldera.regions import find_cylinders
    z = np.array([0.0, 0, 1])
    round_hole, hexagon = tube_faces(radius=3.0, n=8, m=4), tube_faces(radius=3.0, n=6, m=4)
    assert [round(r, 6) for _, r, _ in find_cylinders(*round_hole, z)] == [3.0]
    assert find_cylinders(*hexagon, z) == []
