"""The finishing step that fills flat pits (caldera/pits.py, `caldera fill`), on a plate with a drawn hole and pits of known size."""
from dataclasses import replace
from types import SimpleNamespace

import numpy as np
import pytest
from conftest import write_plate_step

from caldera.__main__ import main
from caldera.geometry import load_geometry
from caldera.loads import triangle_normals
from caldera.mesh import boundary_faces
from caldera.model import build_model
from caldera.part import _manifold, adopt, read_stl, write_stl
from caldera.pits import fill_pits, pits
from caldera.problem import load_problem

PLATE = """
name: plate
units: {length: mm, force: N, stress: MPa}
geometry: {file: plate.step, mesh_size: 2.0}
material: {name: Al, E: 70 GPa, nu: 0.33, density: 2.7 g/cm^3, yield: 270}
regions:
  bolt: {cylinder: {axis: z, radius: 5, centers: [[20, 10]]}}
  base: {plane: {normal: z, offset: 0}}
  tip: {plane: {normal: x, offset: 40}}
supports: [{region: bolt, fix: xyz}, {region: base, fix: z}]
load_cases: {pull: [{region: tip, force: [100, 0, 0]}]}
objective: mass
constraints: {max_stress: 200}
"""
TOP = 7.0


@pytest.fixture(scope="module")
def plate(tmp_path_factory):
    """A part 7 mm high in a design space of 10 mm: its top is not drawn, but the base, the sides and the hole of 5 mm radius are."""
    folder = tmp_path_factory.mktemp("plate")
    write_plate_step(folder/"plate.step")
    write_plate_step(folder/"low.step", size=(40, 20, TOP))
    (folder/"plate.yaml").write_text(PLATE)
    problem = load_problem(folder/"plate.yaml")
    model = build_model(problem, load_geometry(problem.geometry, problem.regions))
    low = load_geometry(replace(problem.geometry, file=folder/"low.step", mesh_size=1.0), {})
    X, F = compact(low.nodes, boundary_faces(low.tets)[0])
    part = adopt(model, X, F)
    return SimpleNamespace(folder=folder, model=model, part=part, X=part.vertices, F=part.triangles, size=0.5*model.mesh.size)


def compact(X, F):
    used, F = np.unique(F, return_inverse=True)
    return X[used], F.reshape(-1, 3)


def pressed(X, F, at, degrees, wide=4.0, side=(0, 0, 1)):
    """A conical pit in a flat face: the node nearest to `at` goes in, and the surface rises from there by `degrees` until `wide` mm away. (new X, the node)"""
    side, on = np.asarray(side, float), np.zeros(len(X), bool)
    on[F[triangle_normals(X, F) @ side > 0.99].ravel()] = True
    r = np.where(on, np.linalg.norm(X - at, axis=1), np.inf)
    v = int(r.argmin())
    r = np.where(on, np.linalg.norm(X - X[v], axis=1), np.inf)
    new = X.copy()
    new[r < wide] -= np.tan(np.radians(degrees))*(wide - r[r < wide])[:, None]*side
    return new, v


def taken_away(old, new):
    """mm^3 of the old solid that are missing in the new one."""
    (a, _), (b, _) = (_manifold(p.vertices, p.triangles, 0) for p in (old, new))
    return (a - b).volume()


def test_the_plate_has_no_pits(plate):
    assert pits(plate.X, plate.F, plate.size)[0] == []


@pytest.mark.parametrize("degrees", [17, 10, 6])
def test_a_known_pit_is_filled(plate, degrees):
    X, v = pressed(plate.X, plate.F, [8, 10, TOP], degrees)
    old = adopt(plate.model, X, plate.F)
    assert [i for i, *_ in pits(X, plate.F, plate.size)[0]] == [v]
    new, places = fill_pits(plate.model, old)
    assert pits(new.vertices, new.triangles, plate.size)[0] == [] and [p["filled"] for p in places] == [True]
    assert taken_away(old, new) < 1e-6*old.checks["volume"]                                         # only more material
    cone = np.pi*4**3*np.tan(np.radians(degrees))/3                                                 # mm^3 that were pressed out
    gained = new.checks["volume"] - old.checks["volume"]
    assert 0 < gained < cone and np.isclose(places[0]["added"], gained, rtol=1e-3)
    assert np.isclose(new.mass - old.mass, gained*2.7e-3)
    assert new.vertices[:, 2].max() <= X[:, 2].max() + 1e-3                                         # no bump above the face around it
    assert new.checks["watertight"] and new.checks["bodies"] == 1 and new.checks["degenerate"] == 0
    assert np.isclose(np.abs(np.linalg.det(np.diff(new.nodes[new.tets], axis=1))).sum()/6, new.checks["volume"], rtol=1e-6)      # the elements fill the new shape


def test_holes_and_mating_faces_do_not_move(plate):
    """One pit in the open, one right beside the hole: its cone would reach the rim, 1.5 mm away."""
    X, a = pressed(plate.X, plate.F, [8, 10, TOP], 12)
    X, b = pressed(X, plate.F, [26.6, 10, TOP], 12, wide=1.6)
    old = adopt(plate.model, X, plate.F)
    new, places = fill_pits(plate.model, old)
    assert len(places) >= 1 and any(p["filled"] for p in places)
    assert np.array_equal(new.triangles, old.triangles) and np.array_equal(new.own, old.own)
    drawn = np.unique(old.triangles[old.own])
    assert np.array_equal(new.vertices[drawn], old.vertices[drawn])                                 # to the last bit
    assert (new.vertices != old.vertices).any()
    for name, r in old.regions.items():
        q = new.regions[name]
        assert np.isclose(q.area(new.nodes), r.area(old.nodes), rtol=1e-9) and new.checks["regions"][name] == pytest.approx(old.checks["regions"][name], abs=1e-9)
        order = lambda p, g: np.sort(p.nodes[g.faces].mean(axis=1).round(6).view("f8,f8,f8"), axis=0)
        assert (order(new, q) == order(old, r)).all()
    assert new.checks["holes"] == old.checks["holes"] == 1 and taken_away(old, new) < 1e-6*old.checks["volume"]


def test_a_pit_in_a_drawn_face_stays_and_is_named(plate):
    """What the designer drew is not the optimizer's to change. A dent of 0.05 mm still counts as lying on the drawn face."""
    X, v = pressed(plate.X, plate.F, [8, 10, 0], 6, wide=0.5*plate.size + 0.8, side=(0, 0, -1))
    old = adopt(plate.model, X, plate.F)
    if not len(pits(X, plate.F, plate.size)[0]):
        pytest.fail("the test has no pit")
    new, places = fill_pits(plate.model, old)
    assert new is old and [p["filled"] for p in places] == [False]


def test_the_filled_part_stays_inside_the_design_space(plate):
    """A pit in a face just below the drawn top: there is not room for more than the drawing allows."""
    X, F = plate.X.copy(), plate.F
    n = np.zeros(len(X), bool)
    n[F[triangle_normals(X, F)[:, 2] > 0.99].ravel()] = True
    X[n, 2] = 9.7
    X, v = pressed(X, F, [8, 10, 9.7], 15)
    new, _ = fill_pits(plate.model, adopt(plate.model, X, F))
    assert new.vertices[:, 2].max() < 10 and pits(new.vertices, new.triangles, plate.size)[0] == []


def test_a_part_without_pits_is_the_same_part(plate):
    new, places = fill_pits(plate.model, plate.part)
    assert new is plate.part and places == []


def test_the_command_fills_and_leaves_the_old_file_alone(plate, tmp_path, capsys):
    X, _ = pressed(plate.X, plate.F, [8, 10, TOP], 12)
    write_stl(tmp_path/"part.stl", X, plate.F)
    before = (tmp_path/"part.stl").read_bytes()
    assert main(["fill", str(tmp_path/"part.stl"), str(plate.folder/"plate.yaml"), "-o", str(tmp_path/"out")]) == 0
    said = capsys.readouterr().out
    assert "1 flat pit" in said and "not checked" in said                                           # a filled part is another part
    assert (tmp_path/"part.stl").read_bytes() == before
    new, F = read_stl(tmp_path/"out"/"filled.stl")
    assert len(F) == len(plate.F) and pits(new, F, plate.size)[0] == []


def test_the_command_copies_a_part_without_pits(plate, tmp_path, capsys):
    """Byte for byte, also the header that another program wrote."""
    write_stl(tmp_path/"part.stl", plate.X, plate.F)
    data = b"made by somebody else".ljust(80) + (tmp_path/"part.stl").read_bytes()[80:]
    (tmp_path/"part.stl").write_bytes(data)
    assert main(["fill", str(tmp_path/"part.stl"), str(plate.folder/"plate.yaml"), "-o", str(tmp_path/"out")]) == 0
    assert "no flat pits" in capsys.readouterr().out and (tmp_path/"out"/"filled.stl").read_bytes() == data
