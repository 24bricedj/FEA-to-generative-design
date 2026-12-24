"""CAD, surface and mesh files all become the same kind of tet mesh."""
import meshio
import numpy as np
import pytest
from conftest import box_mesh, write_plate_step

from caldera.element import signed_volumes
from caldera.geometry import cad_surface, fill_surface, load_geometry
from caldera.loads import triangle_areas
from caldera.mesh import MeshError, boundary_faces, check_mesh, shells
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


@pytest.mark.parametrize("unit, mm", [("in", 25.4), ("m", 1000)])
@pytest.mark.parametrize("scale", [1.0, 25.4])
def test_a_step_file_keeps_its_own_unit(unit, mm, scale, tmp_path):
    """A STEP file says which unit it was drawn in. `units: {length: in}` in the problem file (scale 25.4) must not enlarge it once more."""
    size = np.array([40, 20, 10])/mm
    write_plate_step(tmp_path/"p.step", size=size, hole=np.array([20, 10, 5])/mm, unit=unit)
    g = Geometry(tmp_path/"p.step", mesh_size=4.0, scale=scale)
    assert np.allclose(np.ptp(load_geometry(g, {}).nodes, axis=0), [40, 20, 10], atol=1e-6)
    assert np.allclose(np.ptp(cad_surface(g, {}, 4.0)[0], axis=0), [40, 20, 10], atol=1e-6)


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
    with pytest.raises(RegionError, match="radius 0.2.*along y: radius 0.15 at"):
        select("x", {"cylinder": dict(axis="y", radius=0.2)}, m, faces)


def test_a_closed_cavity_stays_empty():
    """TetGen fills everything inside the outer surface unless it is told where the cavities are."""
    X, T = box_mesh((4, 4, 4), (4, 4, 4))
    Xi, Ti = box_mesh((2, 2, 2), (2, 2, 2))
    F, Fi = boundary_faces(T)[0], boundary_faces(Ti)[0]
    S, G = np.vstack([X, Xi + 1]), np.vstack([F, Fi[:, ::-1] + len(X)])
    marks = np.r_[np.full(len(F), 5), np.full(len(Fi), 7)]
    nodes, tets, tri, on = fill_surface(S, G, 0.7, marks)
    assert np.isclose(signed_volumes(nodes, tets).sum(), 64 - 8)
    assert np.isclose(triangle_areas(nodes, tri[on == 7]).sum(), 24) and np.isclose(triangle_areas(nodes, tri[on == 5]).sum(), 96)


def test_tetgen_gets_a_limited_time():
    """On some surfaces it never returns. The caller must get an answer all the same."""
    X, T = box_mesh((4, 4, 4), (10, 10, 10))
    with pytest.raises(MeshError, match="no answer within"):
        fill_surface(X, boundary_faces(T)[0], 0.3, patience=0.01)


def test_a_surface_that_crosses_itself_is_an_error_and_leaves_no_files(tmp_path, monkeypatch):
    """TetGen writes what it could not use into the current folder, which is the user's."""
    monkeypatch.chdir(tmp_path)
    X, T = box_mesh((2, 2, 2), (2, 2, 2))
    F, _ = boundary_faces(T)
    with pytest.raises(MeshError, match="crosses itself"):
        fill_surface(np.vstack([X, X + [1.1, 0.9, 1.3]]), np.vstack([F, F + len(X)]), 0.5)
    assert list(tmp_path.iterdir()) == []


def bends(X, F):
    """Angle in degrees between the two triangles at every edge."""
    n = np.cross(X[F[:, 1]] - X[F[:, 0]], X[F[:, 2]] - X[F[:, 0]])
    n /= np.linalg.norm(n, axis=1)[:, None]
    e = np.sort(F[:, [0, 1, 1, 2, 2, 0]].reshape(-1, 2), axis=1)
    order = np.lexsort(e.T)
    a, b = np.repeat(np.arange(len(F)), 3)[order].reshape(-1, 2).T            # closed surface: edges come in pairs
    return np.degrees(np.arccos(np.clip(np.einsum("ij,ij->i", n[a], n[b]), -1, 1)))


def test_the_fine_surface_of_a_cad_file(step):
    """For cutting out the finished part: closed, outward, round, with the same regions."""
    X, F, regions = cad_surface(Geometry(step, 4.0), {"hole": HOLE, "left": {"plane": dict(normal="x", offset=0)}}, 2.0)
    label, volume = shells(X, F)
    assert len(volume) == 1 and np.isclose(volume[0], PLATE, rtol=5e-4)
    r = np.hypot(*(X[regions["hole"].nodes][:, :2] - [20, 10]).T)
    assert np.allclose(r, 5, atol=1e-6) and regions["left"].area(X) == pytest.approx(200)
    b = bends(X, F)
    assert b[(b > 0.1) & (b < 60)].max() < 10                                 # the design mesh has 30 degrees there


def write_blocks(path, *shapes):
    """A STEP file of blocks 40 x 20 x 10 mm. Each one has a blind hole at (x, y), `depth` deep from below, a ball of
    radius 2 missing inside at (8, 8, 5) if `cavity`, and lies `shift` mm further along y."""
    import contextlib, io
    import gmsh
    gmsh.initialize()
    gmsh.option.setNumber("General.Terminal", 0)
    occ, volume = gmsh.model.occ, 0.0
    for x, y, radius, depth, cavity, shift in shapes:
        tools = [(3, occ.addCylinder(x, y + shift, 0, 0, 0, depth, radius))] + ([(3, occ.addSphere(8, 8 + shift, 5, 2))] if cavity else [])
        occ.cut([(3, occ.addBox(0, shift, 0, 40, 20, 10))], tools)
        volume += 8000 - np.pi*radius**2*depth - (32/3*np.pi if cavity else 0)
    occ.synchronize()
    with contextlib.redirect_stdout(io.StringIO()):
        gmsh.write(str(path))
    gmsh.finalize()
    return volume


def test_a_web_thinner_than_the_roundness_of_the_mesh_is_meshed_finer(tmp_path):
    """An off-centre bore leaves 0.05 mm at one side of a round bar. With few flat sides around, the two surfaces cross each
    other there, and Gmsh gives up. A finer mesh works."""
    import contextlib, io
    import gmsh
    gmsh.initialize()
    gmsh.option.setNumber("General.Terminal", 0)
    occ = gmsh.model.occ
    occ.cut([(3, occ.addCylinder(0, 0, 0, 0, 0, 10, 10))], [(3, occ.addCylinder(6.95*np.cos(0.3), 6.95*np.sin(0.3), 0, 0, 0, 10, 3))])
    occ.synchronize()
    with contextlib.redirect_stdout(io.StringIO()):
        gmsh.write(str(tmp_path/"bar.step"))
    gmsh.finalize()
    m = load_geometry(Geometry(tmp_path/"bar.step", 4.0), {})
    assert np.isclose(m.volumes.sum(), np.pi*(100 - 9)*10, rtol=0.03) and len(m.tets) < 40000


@pytest.mark.parametrize("shapes, bodies", [
    ([(20, 10, 5, 9.4, False, 0)], 1), ([(21.2, 8.2, 4.5, 5, False, 0)], 1), ([(20, 10, 3, 5, False, 0)], 1),
    ([(20, 10, 5, 5, True, 0)], 2),                                                                     # and a cavity
    ([(20, 10, 5, 5, True, 0), (20, 10, 4, 7, True, 30)], 4)],                                          # two blocks side by side
    ids=["deep", "aside", "narrow", "cavity", "two solids"])
def test_every_face_of_a_cad_file_looks_outward(tmp_path, shapes, bodies):
    """Gmsh's setOutwardOrientation turned the bottom of 16 out of 40 random blind holes the wrong way round. The run then
    broke off with "Not manifold", after the whole optimization."""
    exact = write_blocks(tmp_path/"blocks.step", *shapes)
    X, F, _ = cad_surface(Geometry(tmp_path/"blocks.step", 4.0), {}, 2.0)
    e = F[:, [0, 1, 1, 2, 2, 0]].reshape(-1, 2)
    there, back = ({tuple(q) for q in s.tolist()} for s in (e, e[:, ::-1]))
    assert len(there) == len(e) and there == back                            # every edge is used once each way
    label, volume = shells(X, F)
    assert len(volume) == bodies and np.isclose(volume.sum(), exact, rtol=2e-3)
    assert (volume < 0).sum() == sum(s[4] for s in shapes)                   # cavities count negative


def test_colours_and_several_solids_survive_on_the_fine_surface(tmp_path):
    write_plate_step(tmp_path/"red.step", colour_hole=(255, 0, 0))
    X, F, regions = cad_surface(Geometry(tmp_path/"red.step", 4.0), {"hole": {"color": "red"}}, 2.0)
    assert np.allclose(np.hypot(*(X[regions["hole"].nodes][:, :2] - [20, 10]).T), 5, atol=1e-6)


def test_a_filled_surface_has_no_nearly_flat_tets():
    """Four nodes almost in one plane, seen as an angle of nearly 180 degrees between two faces.
    TetGen's usual quality switches allow up to 177. Refining for the verifier pushed nodes
    right through such tets."""
    import trimesh
    ball = trimesh.creation.icosphere(subdivisions=3, radius=5.0)
    X, T = fill_surface(np.asarray(ball.vertices), np.asarray(ball.faces), 1.2)
    P, largest = X[T], 0.0
    for a, b, c, d in ((0, 1, 2, 3), (0, 2, 1, 3), (0, 3, 1, 2), (1, 2, 0, 3), (1, 3, 0, 2), (2, 3, 0, 1)):
        n = np.cross(P[:, b] - P[:, a], P[:, c] - P[:, a]), np.cross(P[:, b] - P[:, a], P[:, d] - P[:, a])
        cos = np.einsum("ij,ij->i", *n)/np.linalg.norm(n[0], axis=1)/np.linalg.norm(n[1], axis=1)
        largest = max(largest, np.degrees(np.arccos(cos.min())))
    assert largest < 173


# ------------------------------------------------------------------------- space to keep free
def plate_with(tmp_path, void):
    from caldera.problem import load_problem
    write_plate_step(tmp_path/"plate.step")
    return load_problem({"geometry": {"file": str(tmp_path/"plate.step"), "mesh_size": 2.5}, "material": "6061-T6",
                         "regions": {"left": {"plane": {"normal": "x", "offset": 0}}, "right": {"plane": {"normal": "x", "offset": 40}}},
                         "supports": [{"region": "left"}], "load_cases": {"a": [{"region": "right", "force": [0, 0, -100]}]},
                         "void": void, "objective": "compliance", "constraints": {"volume_fraction": 0.5}})


def test_void_shapes_are_cut_out_of_a_cad_file_exactly(tmp_path):
    """Removing whole tets would leave a staircase, and every step is a sharp inside corner."""
    from caldera.model import build_model
    p = plate_with(tmp_path, [{"cylinder": {"axis": "z", "radius": 3, "centers": [[33, 10]]}}, {"box": [[0, 0, 8], [6, 20, 20]]},
                              {"all_of": [{"sphere": {"center": [8, 0, 0], "radius": 4}}, {"box": [[0, 0, 0], [8, 9, 9]]}]}])
    m = build_model(p, load_geometry(p.geometry, p.regions))
    X, F, _ = cad_surface(p.geometry, p.regions, 1.0)
    volume = np.einsum("ij,ij->i", X[F[:, 0]], np.cross(X[F[:, 1]], X[F[:, 2]])).sum()/6
    exact = 40*20*10 - np.pi*25*10 - np.pi*9*10 - 6*20*2 - 4/3*np.pi*64/8
    assert np.isclose(volume, exact, rtol=1e-3) and np.isclose(m.V.sum(), exact, rtol=0.01)
    r = np.linalg.norm(m.nodes[:, :2] - [33, 10], axis=1)
    assert r.min() > 2.999 and (np.abs(r - 3) < 1e-6).sum() > 40


def test_a_void_shape_beside_the_part_is_a_mistake(tmp_path):
    p = plate_with(tmp_path, [{"box": [[0, 0, 8], [6, 20, 20]]}, {"sphere": {"center": [100, 0, 0], "radius": 4}}])
    with pytest.raises(MeshError, match=r"void\[1\].*does not touch"):
        load_geometry(p.geometry, p.regions)
