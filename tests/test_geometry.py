"""CAD, surface and mesh files all become the same kind of tet mesh."""
import meshio
import numpy as np
import pytest
from conftest import box_mesh, write_plate_step

from caldera.geometry import load_geometry
from caldera.mesh import MeshError, boundary_faces, check_mesh
from caldera.problem import Geometry, Refine
from caldera.regions import RegionError, select

PLATE = 40*20*10 - np.pi*25*10
HOLE = {"cylinder": dict(axis="z", radius=5, centers=[[20, 10]])}


@pytest.fixture(scope="module")
def step(tmp_path_factory):
    f = tmp_path_factory.mktemp("cad")/"plate.step"
    write_plate_step(f, colour_hole=(255, 0, 0))
    return f


def test_step_is_meshed_at_the_requested_size(step):
    m = load_geometry(Geometry(step, mesh_size=3.0), {})
    assert check_mesh(m) == []
    assert np.isclose(m.volumes.sum(), PLATE, rtol=0.01)
    assert 1.8 < m.size < 3.3


def test_a_coloured_face_can_be_selected(step):
    m = load_geometry(Geometry(step, mesh_size=3.0), {})
    faces, _ = boundary_faces(m.tets)
    red, hole = select("a", {"color": "red"}, m, faces), select("b", HOLE, m, faces)
    assert np.array_equal(red.nodes, hole.nodes)
    assert np.array_equal(select("c", {"color": [255, 0, 0]}, m, faces).nodes, hole.nodes)
    with pytest.raises(RegionError, match="'d'.*no face.*blue.*red"):
        select("d", {"color": "blue"}, m, faces)


def test_refinement_follows_a_region(step):
    regions = {"hole": HOLE}
    coarse = load_geometry(Geometry(step, mesh_size=4.0), regions)
    fine = load_geometry(Geometry(step, mesh_size=4.0, refine=[Refine("hole", 1.0, 2.0, 8.0)]), regions)
    r = np.linalg.norm(fine.centroids[:, :2] - [20, 10], axis=1)
    edge = (fine.volumes*6*np.sqrt(2))**(1/3)
    assert 0.6 < np.median(edge[r < 6.5]) < 1.2 and np.median(edge[r > 15]) > 2.0
    assert len(fine.tets) > 3*len(coarse.tets)


def test_preview_coarsens_the_mesh(step):
    g = Geometry(step, mesh_size=2.5)
    assert len(load_geometry(g, {}, coarsen=1.6).tets) < 0.5*len(load_geometry(g, {}).tets)


def test_cad_needs_a_mesh_size(step):
    with pytest.raises(MeshError, match="mesh_size"):
        load_geometry(Geometry(step), {})


def test_a_closed_stl_is_filled(tmp_path):
    import pyvista as pv
    pv.Box((0, 4, 0, 2, 0, 1)).triangulate().save(tmp_path/"b.stl")       # drawn in cm
    m = load_geometry(Geometry(tmp_path/"b.stl", mesh_size=3.0, scale=10.0), {})
    assert np.isclose(m.volumes.sum(), 8000) and check_mesh(m) == []
    assert 1.5 < m.size < 3.3


def test_an_open_stl_is_refused(tmp_path):
    import pyvista as pv
    s = pv.Box((0, 40, 0, 20, 0, 10)).triangulate()
    s.extract_cells(range(1, s.n_cells)).extract_surface(algorithm="dataset_surface").save(tmp_path/"open.stl")
    with pytest.raises(MeshError, match="not closed.*3 open edges"):
        load_geometry(Geometry(tmp_path/"open.stl", mesh_size=3.0), {})


def test_an_existing_mesh_is_used_as_it_is(tmp_path):
    X, T = box_mesh((4, 3, 3), (40, 30, 30))
    meshio.write(tmp_path/"m.vtk", meshio.Mesh(X, [("tetra", T)]), binary=True)
    m = load_geometry(Geometry(tmp_path/"m.vtk"), {})
    assert len(m.tets) == len(T) and np.isclose(m.volumes.sum(), 36000)


def test_holes_are_found_by_radius_and_axis_alone(bracket_file):
    from caldera.mesh import read_mesh_3d
    m = read_mesh_3d(bracket_file)
    faces, _ = boundary_faces(m.tets)
    for group, axis in (("bolt", "y"), ("pin", "z")):
        found = select(group, {"cylinder": dict(axis=axis, radius=0.15)}, m, faces)
        assert np.array_equal(found.nodes, select(group, {"group": group}, m, faces).nodes)
    with pytest.raises(RegionError, match="radius 0.2.*radii found.*0.15"):
        select("x", {"cylinder": dict(axis="y", radius=0.2)}, m, faces)
