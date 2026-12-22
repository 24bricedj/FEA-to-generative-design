"""The finished part: closed, in one piece, exact where it touches the design space."""
import numpy as np
import pytest
from conftest import box_mesh, write_plate_step
from test_design_field import design, hole, plate
from test_optimize import model

from caldera.element import signed_volumes
from caldera.loads import fit_cylinder, triangle_areas
from caldera.mesh import MeshError, boundary_faces
from caldera.model import build_model
from caldera.part import PartError, check_surface, make_part, read_stl, write_stl
from caldera.problem import load_problem
from caldera.geometry import load_geometry


@pytest.fixture(scope="module")
def drilled():
    m = plate()
    return m, make_part(m, design(m, hole), h=0.3)


def test_the_part_is_one_closed_solid(drilled):
    m, p = drilled
    c = p.checks
    assert c["watertight"] and c["bodies"] == 1 and c["holes"] == 1 and c["degenerate"] == 0
    assert np.isclose(c["volume"], 40*24*4 - np.pi*36*4, rtol=0.03)
    assert np.isclose(p.mass, c["volume"]*2.7e-3)


def test_the_mesh_fills_exactly_that_solid(drilled):
    m, p = drilled
    V = signed_volumes(p.nodes, p.tets)
    assert V.min() > 0 and np.isclose(V.sum(), p.checks["volume"], rtol=1e-6)


def test_surfaces_of_the_design_space_stay_exact_and_keep_their_names(drilled):
    m, p = drilled
    wall, tip = p.regions["wall"], p.regions["tip"]
    assert np.abs(p.nodes[wall.nodes][:, 0]).max() < 1e-9
    assert np.isclose(triangle_areas(p.nodes, wall.faces).sum(), 24*4, rtol=1e-6)
    assert np.isclose(triangle_areas(p.nodes, tip.faces).sum(), m.regions["tip"].area(m.nodes), rtol=1e-6)
    assert np.allclose(p.nodes.min(axis=0), 0, atol=1e-9) and np.allclose(p.nodes.max(axis=0), [40, 4, 24], atol=1e-9)


def test_the_stl_is_the_same_solid(drilled, tmp_path):
    m, p = drilled
    write_stl(tmp_path/"part.stl", p.vertices, p.triangles)
    X, F = read_stl(tmp_path/"part.stl")
    c = check_surface(X, F)
    assert c["watertight"] and np.isclose(c["volume"], p.checks["volume"], rtol=1e-5) and c["holes"] == 1


def test_a_hole_in_the_cad_file_comes_out_round(tmp_path):
    """The design mesh has a coarse polygon there. The part must not."""
    write_plate_step(tmp_path/"plate.step")                               # 40 x 20 x 10 with a hole of radius 5
    pr = load_problem({
        "geometry": {"file": str(tmp_path/"plate.step"), "mesh_size": 4},
        "material": "6061-T6",
        "regions": {"left": {"plane": {"normal": "x", "offset": 0}}, "hole": {"cylinder": {"axis": "z", "radius": 5}}},
        "supports": [{"region": "left"}], "load_cases": {"pull": [{"region": "hole", "force": [100, 0, 0]}]},
        "objective": "compliance", "constraints": {"volume_fraction": 0.9}})
    m = build_model(pr, load_geometry(pr.geometry, pr.regions))
    p = make_part(m, design(m, lambda x, y, z: 0*x + 1), h=0.5)
    assert p.checks["holes"] == 1
    centre, axis, r = fit_cylinder(p.nodes, p.regions["hole"].faces)
    assert np.isclose(r, 5, atol=0.03)
    off = np.hypot(*(p.nodes[p.regions["hole"].nodes] - [20, 10, 0])[:, :2].T) - 5
    assert np.abs(off).max() < 0.12


def test_material_that_is_not_attached_is_dropped_with_a_note():
    m = plate()
    p = make_part(m, design(m, lambda x, y, z: np.maximum(hole(x, y, z, 9), 0.5 + (3 - np.hypot(x - 20, z - 12))/6)), h=0.3)
    assert p.checks["bodies"] == 1 and p.checks["holes"] == 1 and any("loose" in n for n in p.notes)


def test_a_design_that_falls_apart_is_an_error():
    m = plate()
    with pytest.raises(PartError, match="(?s)not connected.*'tip'"):
        make_part(m, design(m, lambda x, y, z: 0*x), h=0.3)               # only the two solid zones are left


def test_check_surface_finds_what_a_slicer_would_trip_over():
    X, T = box_mesh((6, 6, 1), (12, 12, 1.0))
    F, _ = boundary_faces(T)
    c = check_surface(X, F)
    assert c["watertight"] and c["bodies"] == 1 and c["holes"] == 0
    assert np.isclose(c["thinnest_wall"], 1.0, atol=0.01) and np.isclose(c["volume"], 144)
    assert np.isclose(check_surface(X, F, min_wall=1.5)["thin_share"], 1.0, atol=0.35)     # nearly all of it is top or bottom
    assert not check_surface(X, F[:-1])["watertight"]
    two = check_surface(np.vstack([X, X + [0, 0, 5]]), np.vstack([F, F + len(X)]))
    assert two["bodies"] == 2


def test_a_sharp_edge_is_not_a_thin_wall():
    """Near the edge of a cube a ray meets the next face after a short way, but that is no wall."""
    X, T = box_mesh((3, 3, 3), (9, 9, 9))
    X = X @ np.linalg.qr(np.random.default_rng(1).normal(size=(3, 3)))[0]
    c = check_surface(X, boundary_faces(T)[0])
    assert c["thinnest_wall"] > 8.9
