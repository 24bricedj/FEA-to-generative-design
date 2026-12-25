"""The finished part: closed, in one piece, exact where it touches the design space."""
from dataclasses import replace

import numpy as np
import pytest
from conftest import box_mesh, write_plate_step
from scipy.spatial import cKDTree
from test_design_field import design, hole, plate

from caldera.element import signed_volumes
from caldera.loads import triangle_areas, triangle_normals
from caldera.mesh import boundary_faces, shells
from caldera.model import build_model
from caldera.part import (PartError, adopt, beside, check_surface, even_and_fill, even_out, fair, hollows, make_part, merge_close, part_size, read_stl, room,
                          split_long, thin_walls, without_flat, write_stl)
from caldera.problem import load_problem
from caldera.surface import Field, Repair, design_field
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


def test_the_part_knows_which_of_its_surface_was_drawn(drilled):
    """The outside of the plate is the design space, the hole is the optimizer's."""
    m, p = drilled
    x, _, z = p.vertices[p.triangles].mean(axis=1).T
    hole = np.hypot(x - 20, z - 12) < 6.5
    side = np.abs(triangle_normals(p.vertices, p.triangles)[:, 1]) < 0.5                # not the two large faces
    assert p.own.shape == (len(p.triangles),) and p.own[~hole].all() and not p.own[hole & side].any()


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
    assert np.allclose(list(p.checks["regions"].values()), 1, rtol=1e-6)
    assert np.allclose(p.nodes.min(axis=0), 0, atol=1e-9) and np.allclose(p.nodes.max(axis=0), [40, 4, 24], atol=1e-9)


def test_the_stl_is_the_same_solid(drilled, tmp_path):
    m, p = drilled
    write_stl(tmp_path/"part.stl", p.vertices, p.triangles)
    X, F = read_stl(tmp_path/"part.stl")
    c = check_surface(X, F)
    assert c["watertight"] and np.isclose(c["volume"], p.checks["volume"], rtol=1e-5) and c["holes"] == 1


def closed(F):
    """Every edge is used exactly twice, once in each direction."""
    e = F[:, [0, 1, 1, 2, 2, 0]].reshape(-1, 2)
    one, back = (np.unique(d, axis=0) for d in (e, e[:, ::-1]))
    return len(one) == len(e) and np.array_equal(one, back)


def test_corners_that_almost_coincide_are_merged():
    """The boolean cut can put two corners 1e-7 mm apart. MMG keeps such an edge, and TetGen then
    fails or never returns."""
    X, T = box_mesh((3, 3, 3), (10, 10, 10))
    F, _ = boundary_faces(T)
    u, v = F[7, :2]
    X2 = np.vstack([X, X[u] + 1e-8*(X[v] - X[u])])                     # a new corner on an edge, right beside one end
    two = [t for t in range(len(F)) if {u, v} <= set(F[t])]
    split = [np.where(F[two] == a, len(X), F[two]) for a in (u, v)]
    F2 = np.vstack([np.delete(F, two, axis=0), *split])
    ref = np.arange(len(F2))
    assert closed(F2)
    X3, F3, ref3 = merge_close(X2, F2, ref, 1e-5)
    assert closed(F3) and len(F3) == len(F) == len(ref3) and len(X3) == len(X2) - 1 - (len(X) - len(np.unique(F)))
    assert np.isclose(shells(X3, F3)[1].sum(), 1000) and triangle_areas(X3, F3).min() > 1


@pytest.mark.parametrize("apart", [1e-8, 1.5e-5, 8e-4, 0.02])
def test_a_tiny_jog_in_a_sharp_edge_disappears(apart):
    """Two corners 1.5e-5 mm apart on a sharp edge, with a step sideways between them. MMG took both for corners of the shape and kept
    them, and TetGen put 48,000 tiny elements around them, in a part that needs 20,000."""
    X, T = box_mesh((10, 10, 10), (10, 10, 10))
    F, _ = boundary_faces(T)
    a, b = (int(np.linalg.norm(X - [0, 0, z], axis=1).argmin()) for z in (4, 5))
    two = [t for t in range(len(F)) if {a, b} <= set(F[t])]
    X = np.vstack([X, X[a] + apart*np.array([1.0, 0, 1])])
    F = np.vstack([np.delete(F, two, axis=0), *[np.where(F[two] == q, len(X) - 1, F[two]) for q in (a, b)]])
    assert closed(F)
    P, tets = even_and_fill(X, F, np.where(X[F][:, :, 0].max(axis=1) < 1e-3, 1, 2), 1.0)[3:5]
    v = signed_volumes(P, tets)
    assert np.isclose(v.sum(), 1000, rtol=1e-4) and np.quantile(v, 0.02) > 1e-3


def test_merging_never_folds_the_surface():
    """Three corners close to each other. If v moves onto u first, the triangle v b1 a turns over, because a is in the way:

            b1                      The order has to be a different one: first a onto u, then v.
          b2
               a
             u     v
    """
    ring = [(-4, 5), (-5, 4), (-5, -5), (5, -5), (5, 5)]
    X = np.array([(0, 0, 0), (0.9, 0, 0), (0.45, 0.1, 0), *((x, y, 0) for x, y in ring), (0, 0, -5)], float)
    u, v, a, b1, b2, e, d, c, below = range(9)
    top = [(u, v, a), (v, b1, a), (a, b1, b2), (a, b2, u), (u, b2, e), (e, v, u), (e, d, v), (d, c, v), (c, b1, v)]
    F = np.array(top + [(below, q, p) for p, q in ((b1, b2), (b2, e), (e, d), (d, c), (c, b1))])
    assert closed(F) and (np.cross(X[F[:9, 1]] - X[F[:9, 0]], X[F[:9, 2]] - X[F[:9, 0]])[:, 2] > 0).all()
    X2, F2, _ = merge_close(X, F, np.ones(len(F), int), 1.0, fold=False)
    flat = (X2[F2][:, :, 2] == 0).all(axis=1)
    normal = np.cross(X2[F2[:, 1]] - X2[F2[:, 0]], X2[F2[:, 2]] - X2[F2[:, 0]])[flat]
    assert closed(F2) and flat.sum() == 5 and (normal[:, 2] > 0).all()


def with_a_flat_triangle(shift):
    """A block whose surface has a triangle without height: its third corner lies on its longest side, up to `shift` mm."""
    X, T = box_mesh((3, 3, 3), (10, 10, 10))
    F, _ = boundary_faces(T)
    u, v = F[7, :2]
    m = len(X)
    X = np.vstack([X, 0.3*X[u] + 0.7*X[v] + shift*np.array([1.0, 1, 1])])
    one, flat = np.vstack([np.where(F[7] == a, m, F[7]) for a in (u, v)]), [[u, v, m]]
    return X, np.vstack([np.delete(F, 7, axis=0), one, flat]), np.r_[np.ones(len(F) - 1, int), 2, 2, 1]


@pytest.mark.parametrize("shift, size", [(0.0, 2.0), (1e-9, 0.5), (1e-5, 0.5)])
def test_a_triangle_without_height_is_taken_out(shift, size):
    """The boolean cut leaves such triangles where the optimizer's surface runs along a line of the CAD surface. If all three
    sides are borders between two regions, MMG has to keep it, however fine the triangles, and TetGen cannot fill the surface."""
    X, F, ref = with_a_flat_triangle(shift)
    assert closed(F) and triangle_areas(X, F).min() < 1e-4
    X2, F2, ref2 = without_flat(X, F, ref, 1e-3*size)
    assert closed(F2) and len(F2) == len(F) == len(ref2) and np.array_equal(X2, X) and triangle_areas(X2, F2).min() > 0.1
    assert np.isclose(shells(X2, F2)[1].sum(), 1000)
    area = lambda F, ref: triangle_areas(X, F)[ref == 2].sum()
    assert np.isclose(area(F2, ref2), area(F, ref), rtol=1e-4)             # the region has not grown or shrunk
    P, tets = even_and_fill(X, F, ref, size)[3:5]
    assert np.isclose(signed_volumes(P, tets).sum(), 1000)


def test_a_thin_triangle_that_has_a_height_stays():
    X, F, ref = with_a_flat_triangle(1e-2)
    assert np.array_equal(without_flat(X, F, ref, 1e-3)[1], F)


def test_merging_never_pinches_the_surface():
    """A three-sided tube that is thinner than the tolerance all the way: its corners may not be
    merged across it, or the surface would touch itself in a line."""
    ring = 1e-6*np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0]])
    X = np.vstack([ring + [0, 0, z] for z in range(5)])
    side = [f for k in range(0, 12, 3) for a, b in ((0, 1), (1, 2), (2, 0)) for f in ((k + a, k + b, k + b + 3), (k + a, k + b + 3, k + a + 3))]
    F = np.array(side + [(0, 2, 1), (12, 13, 14)])
    assert closed(F)
    _, F2, _ = merge_close(X, F, np.ones(len(F), int), 1e-5)
    assert closed(F2) and len(F2) >= 12 and len(shells(X, F2)[1]) == 1


def test_an_stl_from_elsewhere_is_recognised(drilled, tmp_path):
    """Nothing but triangles comes in. Supports and loads are found by where they are."""
    m, p = drilled
    write_stl(tmp_path/"part.stl", p.vertices, p.triangles)
    q = adopt(m, *read_stl(tmp_path/"part.stl"))
    assert np.isclose(q.mass, p.mass, rtol=1e-3) and q.checks["holes"] == 1 and q.shape is None
    for name, r in p.regions.items():
        assert np.isclose(triangle_areas(q.nodes, q.regions[name].faces).sum(), triangle_areas(p.nodes, r.faces).sum(), rtol=0.02)
        assert np.isclose(q.checks["regions"][name], 1, atol=0.02)


def test_a_part_with_good_triangles_is_judged_as_it_is(drilled, tmp_path):
    """New triangles move the surface by some hundredths of a millimetre. In a small hollow that changed the stress by 4%."""
    m, p = drilled
    write_stl(tmp_path/"part.stl", p.vertices, p.triangles)
    q = adopt(m, *read_stl(tmp_path/"part.stl"))
    assert len(q.triangles) == len(p.triangles) and cKDTree(p.vertices).query(q.vertices)[0].max() < 1e-4


def test_the_mesh_size_of_the_finished_part_can_be_chosen():
    """GE's winner comes with a mesh of 0.9 mm. Half of that would make 8 million elements, which need 100 GB."""
    m = plate()
    size = lambda chosen, wall=None: part_size(replace(m, problem=replace(m.problem, settings=replace(m.problem.settings, part_mesh_size=chosen),
                                                                          manufacturing=replace(m.problem.manufacturing, min_wall=wall))))
    assert np.isclose(size(None), 0.5*m.mesh.size) and size(1.7) == 1.7
    assert size(1.7, wall=1.2) == 1.7 and size(2.7, wall=1.2) == 2.4                       # at most twice as long as a wall is thick
    # Walls much thinner than an element of the design never come out of a density. Tiny elements for a tiny min_wall would only cost memory: a
    # suspension upright with walls of 0.8 instead of 3 mm would have got over 3 million elements, and 0.3 mm kept `caldera check` busy for minutes.
    assert np.isclose(size(None, wall=0.1), 0.5*m.mesh.size) and np.isclose(size(9, wall=0.1), m.mesh.size)
    coarse = replace(m, problem=replace(m.problem, settings=replace(m.problem.settings, part_mesh_size=2.0)))
    X, T = box_mesh((10, 1, 6), (40, 4, 24))
    n = [len(adopt(q, X, boundary_faces(T)[0]).tets) for q in (m, coarse)]
    assert 5 < n[0]/n[1] < 11                                                              # 1 against 2 mm: about 8 times as many


def test_which_triangles_are_fit_for_the_verifier(drilled):
    m, p = drilled
    X, F, size = p.vertices, p.triangles, 0.5*m.mesh.size
    assert fair(X, F, size)
    assert not fair(X, F, size/3)                                   # too large: a curved patch over one would bend flat faces
    assert not fair(X, F, 4*size)                                   # too small: the part would not fit into memory
    assert not fair(X*[1, 1, 0.1], F, size)                         # needles


def test_what_the_mesher_may_leave_is_fair():
    """MMG is asked for sides of at most 1.5 sizes and accepts 1.41 times as much. One finished part had a side of 2.005 sizes, just over
    the limit of 2. Read back from its STL it was drawn again, and its mass changed by 0.01%."""
    X, F = np.array([[0, 0, 0], [1, 0, 0], [0.5, 0.75**0.5, 0]]), np.array([[0, 1, 2]])
    assert fair(1.5*1.41*X, F, 1.0) and not fair(2.3*X, F, 1.0)


def test_a_region_ends_where_the_problem_says(drilled, tmp_path):
    """The tip is the middle third of an end face. Triangles of that face just outside the tip are not part of it."""
    m, p = drilled
    write_stl(tmp_path/"part.stl", p.vertices, p.triangles)
    q = adopt(m, *read_stl(tmp_path/"part.stl"))
    assert set(q.checks["regions"]) == {"wall", "tip"}
    for name, share in q.checks["regions"].items():
        assert np.isclose(share, 1, atol=2e-3), name


def test_an_stl_of_another_part_is_refused(drilled):
    m, _ = drilled
    X, T = box_mesh((3, 3, 3), (10, 10, 10))
    with pytest.raises(PartError, match="(?s)region '(wall|tip)'.*same coordinates"):
        adopt(m, X + 5, boundary_faces(T)[0])


@pytest.mark.parametrize("kind", ["cad", "mesh"])
def test_a_hole_in_the_design_space_comes_out_round(tmp_path, kind):
    """The design mesh has a polygon with 12 sides there: 0.17 mm off in the middle of a side, and
    a bend of 30 degrees at every corner. The part must have neither."""
    write_plate_step(tmp_path/"plate.step")                               # 40 x 20 x 10 with a hole of radius 5
    raw = {"geometry": {"file": str(tmp_path/"plate.step"), "mesh_size": 4},
           "material": "6061-T6",
           "regions": {"left": {"plane": {"normal": "x", "offset": 0}}, "hole": {"cylinder": {"axis": "z", "radius": 5}}},
           "supports": [{"region": "left"}], "load_cases": {"pull": [{"region": "hole", "force": [100, 0, 0]}]},
           "objective": "compliance", "constraints": {"volume_fraction": 0.9}}
    pr = load_problem(raw)
    mesh = load_geometry(pr.geometry, pr.regions)
    if kind == "mesh":                                                    # now there is no CAD file to ask
        pr = load_problem({**raw, "geometry": {"file": "plate.msh"}})
    m = build_model(pr, mesh)
    p = make_part(m, design(m, lambda x, y, z: 0*x + 1), h=0.5)
    assert p.checks["holes"] == p.checks["cad_holes"] == 1
    off = lambda X: np.hypot(X[..., 0] - 20, X[..., 1] - 10) - 5
    corners = off(p.vertices[np.abs(off(p.vertices)) < 0.5])
    # MMG gets the CAD surface as flat triangles with 48 sides around the hole, whose middles are 0.011 mm off, and puts its
    # corners on smooth patches that it estimates from them. How well that works depends on nothing but the order in which the
    # triangles come: 0.0015 to 0.0036 mm in 40 orders. (The first limit here was 0.002. It held on Windows and not on Linux.)
    side = 5*(1 - np.cos(np.pi/48))
    assert len(corners) > 100 and np.abs(corners).max() < (side/2 if kind == "cad" else 0.03)
    F = p.regions["hole"].faces
    assert np.abs(off(p.nodes[F].mean(axis=1))).max() < 0.12              # flat triangles of 2 mm: FLAT times their size
    assert np.isclose(triangle_areas(p.nodes, F).sum(), 2*np.pi*5*10, rtol=0.01)


def test_a_design_space_that_is_not_a_solid_is_explained():
    """manifold3d used to return a status, and raises an error of its own since version 4."""
    from caldera.part import cut_out
    X, T = box_mesh((3, 3, 3), (10, 10, 10))
    F = boundary_faces(T)[0]
    m = plate()
    shape = design_field(m, design(m, lambda x, y, z: 0*x + 1), 1.0)
    with pytest.raises(PartError, match="surface of the design space is not a closed solid"):
        cut_out(shape, X, F[:-1])


def test_material_that_is_not_attached_is_dropped_with_a_note():
    m = plate()
    p = make_part(m, design(m, lambda x, y, z: np.maximum(hole(x, y, z, 9), 0.5 + (3 - np.hypot(x - 20, z - 12))/6)), h=0.3)
    assert p.checks["bodies"] == 1 and p.checks["holes"] == 1 and any("loose" in n for n in p.notes)


@pytest.fixture
def web(monkeypatch):
    """Two round holes with a web of 1.2 mm between them, and walls of at least 2 mm asked for. The
    clean solid is made 0.2 mm too thin on purpose, so the first attempt falls short."""
    monkeypatch.setattr("caldera.part.SPARE", -0.2)
    m = plate(manufacturing={"min_wall": 2.0, "min_gap": 1.0})
    return m, design(m, lambda x, y, z: np.minimum(hole(x, y, z, 5, (14.4, 12)), hole(x, y, z, 5, (25.6, 12))))


def test_a_wall_that_comes_out_too_thin_is_mended(web, monkeypatch):
    """Only the finished surface shows that, so it is measured, and mended where it falls short."""
    mended = make_part(*web, h=0.3).checks
    monkeypatch.setattr("caldera.part.TURNS", 1)
    first = make_part(*web, h=0.3).checks
    assert first["thinnest_wall"] < 1.9 and len(first["thin_places"]) > 10
    assert 2.0 <= mended["thinnest_wall"] < 2.2 and not mended["thin_places"] and mended["holes"] == 2
    assert mended["volume"] < 1.01*first["volume"]                     # only the web has grown


def slotted(m):
    """The plate with a slot of 8 mm x 20 mm, as a CAD program writes it: two triangles for each flat side, which runs smoothly into the round ends."""
    import manifold3d as mf
    ends = [mf.Manifold.cylinder(30, 4, 4, 96).rotate((-90, 0, 0)).translate((x, -5, 12)) for x in (14, 26)]
    s = mf.Manifold.cube(tuple(np.ptp(m.nodes, axis=0))) - mf.Manifold.batch_hull(ends)
    g = s.to_mesh64()
    return np.asarray(g.vert_properties)[:, :3].copy(), np.asarray(g.tri_verts).astype(np.int64), s.volume()


def test_a_ready_made_part_with_large_triangles_keeps_its_shape():
    """The remesher draws a curved patch over every triangle, from the normals at its corners. On a large flat triangle beside a fillet
    one of them is tilted, and an angle with fillets lost 0.8% of its volume."""
    m = plate()
    X, F, volume = slotted(m)
    part = adopt(m, X, F)
    assert np.isclose(part.checks["volume"], volume, rtol=5e-4) and part.checks["holes"] == 1
    x, y, z = part.vertices.T
    side = z[(np.abs(x - 20) < 5.5) & (np.abs(z - 12) < 6) & (np.abs(y - 2) < 1.9)]                  # the flat sides of the slot
    assert len(side) > 20 and np.abs(np.abs(side - 12) - 4).max() < 0.03


def test_long_edges_are_split_and_nothing_moves():
    m = plate()
    X, F, volume = slotted(m)
    ref = np.arange(len(F))
    P, G, new = split_long(X, F, ref, 1.5)
    corners, edge = P[G], lambda q: np.linalg.norm(q - np.roll(q, 1, axis=1), axis=2)
    assert edge(corners).max() <= 1.5 and np.array_equal(P[:len(X)], X) and check_surface(P, G)["watertight"]
    assert np.isclose(np.einsum("ij,ij->", corners[:, 0], np.cross(corners[:, 1], corners[:, 2]))/6, volume, rtol=1e-12)
    assert np.allclose(np.bincount(new, triangle_areas(P, G)), triangle_areas(X, F))              # every piece knows where it came from


def test_a_repair_ends_up_in_the_part():
    """A plate with a square hole whose corners have a radius of 1.5 mm or a little more. One of them is repaired: 4 mm there, and nothing changes anywhere else."""
    m = plate(manufacturing={"min_wall": 2.0, "min_gap": 3.0})
    d = design(m, lambda x, y, z: 0.5 + (np.maximum(np.abs(x - 20), np.abs(z - 12)) - 6)/8)
    before = make_part(m, d, h=0.3)
    X, thick = before.vertices, np.ptp(m.nodes[:, 1])
    corner = X[np.linalg.norm(X - [25.5, thick/2, 17.5], axis=1).argmin()]
    r = hollows(X, before.triangles, corner[None], 2.0)[0]
    after = make_part(m, replace(d, repairs=[Repair(corner[None], np.array([4.0]), np.zeros(1), (3.0, 9.0))]), h=0.3)
    filled = after.checks["volume"] - before.checks["volume"]
    assert 1.5 < r < 3 and 0.7 < filled/((1 - np.pi/4)*(4**2 - r**2)*thick) < 1.5 and after.checks["holes"] == 1
    assert 3.6 < hollows(after.vertices, after.triangles, corner[None], 2.0)[0] < 4.9
    inner = after.vertices[(np.abs(after.vertices - m.nodes.max(axis=0)/2) < m.nodes.max(axis=0)/2 - 0.3).all(axis=1)]          # not on the plate's own surface
    moved = np.abs(before.shape.field(inner)) > 0.15
    assert moved.any() and (np.linalg.norm(inner[moved] - corner, axis=1) < 6).all()


def test_a_failed_attempt_at_mending_does_not_cost_the_part(web, monkeypatch):
    """On the GE bracket the fourth attempt had a surface that TetGen could not fill. The part from
    the attempt before was fine but for one thin spot, and that is what the caller should get."""
    nothing = lambda shape, *a: replace(shape, field=Field(np.abs(shape.field.values) + 1, shape.field.origin, shape.field.h))
    monkeypatch.setattr("caldera.part.touch_up", nothing)
    c = make_part(*web, h=0.3).checks
    assert c["watertight"] and c["holes"] == 2 and 1.6 < c["thinnest_wall"] < 1.9 and c["thin_places"]


def test_a_design_that_falls_apart_is_an_error():
    m = plate()
    with pytest.raises(PartError, match="(?s)not connected.*'tip'.*no load case needs them"):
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
    c = check_surface(X, boundary_faces(T)[0], min_wall=4)
    assert c["thinnest_wall"] > 8.9


def test_the_elements_keep_the_triangles_of_the_surface():
    """TetGen likes to put nodes of its own in the middle of flat triangles. The verifier takes the surface to be smooth and to go through all of
    its nodes, so each of these was a tiny dent to it. One place of a suspension upright read 93, 97, 105, 111 and 115 MPa on finer and finer
    meshes. Without the dent it is 93 on all of them."""
    import pyvista as pv
    ball = pv.Icosphere(radius=10.0, nsub=3)                                          # edges of 1.4 to 1.7 mm for elements of 0.8 mm
    X, F = np.asarray(ball.points, float), ball.faces.reshape(-1, 4)[:, 1:]
    X, F, _, P, tets, tri, _ = even_and_fill(X, F, np.ones(len(F), int), 0.8, as_it_is=True)
    assert np.array_equal(P[:len(X)], X) and signed_volumes(P, tets).min() > 0
    assert {tuple(sorted(f)) for f in tri.tolist()} == {tuple(sorted(f)) for f in F.tolist()}


def solid(m, size=0.4):
    """Even triangles on a shape made with manifold3d."""
    g = m.to_mesh64()
    X, F, _ = even_out(*split_long(np.asarray(g.vert_properties)[:, :3].copy(), np.asarray(g.tri_verts).astype(np.int64),
                                   np.ones(m.num_tri(), np.int64), 2*size), size, 0.01)
    return X, F


def test_triangles_are_small_where_the_surface_bends():
    """The stress in a hollow depends on its radius, and the verifier only knows the corners of the triangles. The same engine mount, drawn with
    triangles of 1.4 and of 1.1 mm that were up to 0.07 mm off in the middle, had 276 and 294 MPa. With 0.03 mm it is 281 and 282."""
    import manifold3d as m3
    groove = m3.Manifold.cube((24, 16, 10)) - m3.Manifold.cylinder(24, 2.0, 2.0, 180).rotate((0, 90, 0)).translate((0, 8, 10))          # radius 2 mm
    g = groove.to_mesh()
    X, F, *_ = even_and_fill(np.asarray(g.vert_properties)[:, :3].astype(float), np.asarray(g.tri_verts).astype(np.int64), np.ones(groove.num_tri(), int), 1.4)
    off = lambda P: 2 - np.hypot(P[..., 1] - 8, P[..., 2] - 10)
    hollow = F[(np.abs(off(X)) < 0.05)[F].all(axis=1)]
    middles = 0.5*(X[hollow] + X[np.roll(hollow, 1, axis=1)])
    assert len(hollow) > 500 and off(middles).max() < 0.02*1.4 and len(F) < 5000              # and not everywhere


def test_the_rounded_end_of_a_wall_is_as_thick_as_the_wall():
    """Flat triangles of 0.25 mm cut 0.25^2/8 = 0.008 mm off a round end of radius 1, on both sides."""
    import manifold3d as mf
    lip = mf.Manifold.cube((6, 2, 6)) + mf.Manifold.cylinder(6, 1, 1, 128).rotate((0, 90, 0)).translate((0, 1, 6))
    c = check_surface(*solid(lip, 0.25), min_wall=1.9)
    assert np.isclose(c["thinnest_wall"], 2.0, atol=0.04) and c["thin_share"] == 0


def test_a_feather_edge_counts_as_thin_but_a_blunt_one_does_not():
    import manifold3d as mf
    wedge = lambda angle, *more: mf.CrossSection([[(0, 0), (12, 0), (12, min(10, 12*np.tan(np.radians(angle)))), *more]]).extrude(8)
    sharp = check_surface(*solid(wedge(25)), min_wall=1.0)
    blunt = check_surface(*solid(wedge(80, (10/np.tan(np.radians(80)), 10))), min_wall=1.0)
    assert sharp["thinnest_wall"] < 0.3 and blunt["thinnest_wall"] is None              # nothing below 3 mm there
    edge = 0.5/np.tan(np.radians(12.5))                   # a ball of 1 mm touches both faces that far from the tip
    assert np.isclose(sharp["thin_share"]*sharp["area"], 2*8*edge, rtol=0.15)


def test_a_rod_and_a_gap_beside_it():
    """The rod is 1.2 mm thick. The slot beside it is thinner, but a slot is not a wall."""
    import manifold3d as mf
    rod = mf.Manifold.cylinder(10, 0.6, 0.6, 64)
    block = mf.Manifold.cube((6, 6, 10)).translate((1.0, -3, 0))
    both = rod + block + mf.Manifold.cube((8, 6, 3)).translate((-1, -3, -3))
    c = check_surface(*solid(both, 0.25), min_wall=1.0)
    assert np.isclose(c["thinnest_wall"], 1.2, atol=0.04) and c["thin_share"] == 0


def test_walls_of_the_cad_file_are_reported_separately():
    """Nobody but the designer can change them, so they must not hide what the optimizer did."""
    import manifold3d as mf
    thin = mf.Manifold.cube((10, 10, 0.8)) + mf.Manifold.cube((3, 10, 6)) + mf.Manifold.cube((1.4, 10, 6)).translate((8, 0, 0))
    X, F = solid(thin)
    own = X[F].mean(axis=1)[:, 2] < 0.81
    c = check_surface(X, F, min_wall=1.0, own=own)
    assert np.isclose(c["thinnest_wall"], 1.4, atol=0.04) and np.isclose(c["thinnest_cad_wall"], 0.8, atol=0.03)
    assert c["thin_share"] == 0 and np.isclose(check_surface(X, F, min_wall=1.0)["thinnest_wall"], 0.8, atol=0.03)


def test_a_surface_that_hugs_the_design_space_counts_as_the_designers():
    """The optimizer's surface may run 0.05 mm inside a wall of the CAD file. Whatever thickness it
    has there was drawn by the designer."""
    X, T = box_mesh((10, 10, 1), (10, 10, 0.8))
    F, _ = boundary_faces(T)
    space, _ = box_mesh((10, 10, 1), (10, 10, 0.9))
    assert beside(X, F, space, F, 0.15).all()
    top = X[F].mean(axis=1)[:, 2] > 0.79
    assert np.array_equal(beside(X, F, space, F, 0.05), ~top)


def test_walls_and_gaps_far_above_their_minimum_are_not_measured():
    """A slot of 6 mm between two walls of 5 mm. Finding out that the narrowest gap of a part is 25 mm
    took a third of the time it takes to make the part, and nobody needs to know."""
    import manifold3d as mf
    X, F = solid(mf.Manifold.cube((16, 10, 20)) - mf.Manifold.cube((6, 10, 15)).translate((5, 0, 5)))
    near = check_surface(X, F, min_wall=2, min_gap=2.5)
    assert np.isclose(near["narrowest_gap"], 6, atol=0.01) and np.isclose(near["thinnest_wall"], 5, atol=0.01)
    far = check_surface(X, F, min_wall=1.5, min_gap=1.9)
    assert far["narrowest_gap"] is None and far["thinnest_wall"] is None


def test_without_a_minimum_the_search_for_thin_walls_stays_small(monkeypatch):
    """The work grows with the cube of the thickness that is looked for. When a finished part was judged in its own geometry, every wall in it was
    the designer's, nothing was left to find, and the search went on up to 250 mm: it had not ended after 20 minutes."""
    import manifold3d as mf
    X, F = solid(mf.Manifold.cube((40, 30, 20)) - mf.Manifold.cube((30, 30, 14)).translate((5, 0, 3)), 2.0)
    seen, real = [], thin_walls
    monkeypatch.setattr("caldera.part.thin_walls", lambda X, F, upto, *a: seen.append(upto) or real(X, F, upto, *a))
    c = check_surface(X, F, own=np.ones(len(F), bool))                         # everything is the designer's
    assert c["thinnest_wall"] is None and c["narrowest_gap"] is None and len(seen) <= 2          # at most one look for walls and one for gaps
    seen.clear()
    assert np.isclose(check_surface(X, F)["thinnest_wall"], 3, atol=0.05) and max(seen) <= 4.0   # a tenth of the part
    seen.clear()
    X, F = solid(mf.CrossSection([[(0, 0), (20, 0), (10, 17.3)]]).extrude(300), 2.0)             # short ways at its edges, but no wall
    assert check_surface(X, F)["thinnest_wall"] is None and 10 < max(seen) < 20    # 8 triangles, not a tenth of the part, 30 mm


def test_every_wall_counts_if_the_part_is_its_own_geometry():
    """GE's winner is judged in a problem file that has the winner itself as its geometry. So every wall was in that file, and the
    report had no thinnest wall."""
    m = plate(manufacturing={"min_wall": 2})
    X, T = box_mesh((10, 1, 6), (40, 4, 24))
    q = adopt(m, X, boundary_faces(T)[0])
    assert q.own.mean() > 0.99 and np.isclose(q.checks["thinnest_wall"], 4.0, atol=0.05)


def test_the_radius_of_a_hollow_is_measured():
    """A block with a round hole through it, a round groove along one edge, and a ball that sits on top. Only what curves inward counts, and at a
    saddle such as the foot of the ball the sharper direction does."""
    import manifold3d as mf
    block = mf.Manifold.cube((20, 20, 8)) - mf.Manifold.cylinder(20, 3, 3, 128).translate((10, 10, -5))
    block -= mf.Manifold.cylinder(30, 5, 5, 160).rotate((90, 0, 0)).translate((0, 25, 8))
    X, F = solid(block + mf.Manifold.sphere(4, 160).translate((16, 16, 8)), 0.5)
    s = 5*np.sqrt(0.5)
    r = hollows(X, F, np.array([[13, 10, 4], [s, 10, 8 - s], [10, 3, 8], [16, 16, 12], [20, 10, 4.0]]), 1.5)
    assert np.allclose(r[:2], [3, 5], rtol=0.03) and (r[2:] > 60).all()        # hole, groove; flat, ball, flat


def test_the_narrowest_gap_is_measured_too():
    """The same ball, on the air side: a stray pinhole cannot hide behind a count of holes."""
    import manifold3d as mf
    pin = mf.Manifold.cylinder(6, 0.75, 0.75, 96).translate((3, 3, -1))
    slot = mf.Manifold.cube((8, 2.4, 10)).translate((8, 2, -1))
    X, F = solid(mf.Manifold.cube((14, 8, 4)) - pin - slot, 0.3)
    c = check_surface(X, F, min_wall=1.0)
    assert np.isclose(c["narrowest_gap"], 1.5, atol=0.03) and np.hypot(*(np.array(c["narrowest_gap_at"])[:2] - 3)) < 0.8
    own = np.hypot(X[F].mean(axis=1)[:, 0] - 3, X[F].mean(axis=1)[:, 1] - 3) < 0.8       # say the designer drilled it
    assert np.isclose(check_surface(X, F, min_wall=1.0, own=own)["narrowest_gap"], 2.4, atol=0.03)
    assert check_surface(*solid(mf.Manifold.cube((5, 5, 5))))["narrowest_gap"] is None


def test_the_room_between_two_tips_is_wider_than_their_distance():
    """Two balls of radius 0.5 come within 1 mm of each other. A third ball that covers the middle
    may sit beside it: by Pythagoras it touches both when its radius is 0.75. Between two plates
    there is no way to the side."""
    import manifold3d as mf
    ball = mf.Manifold.sphere(0.5, 64)
    middle = np.zeros((1, 3))
    assert np.isclose(room(middle, *solid(ball.translate((0, 0, 1)) + ball.translate((0, 0, -1)), 0.1), 3.0)[0], 1.5, atol=0.03)
    plate = mf.Manifold.cube((5, 5, 1), True)
    assert np.isclose(room(middle, *solid(plate.translate((0, 0, 1)) + plate.translate((0, 0, -1)), 0.4), 3.0)[0], 1.0, atol=0.01)


def test_a_pointed_design_space_gives_a_part_without_a_feather_edge():
    import manifold3d as mf
    from caldera.geometry import fill_surface
    from caldera.mesh import Mesh
    g = mf.CrossSection([[(0, 0), (30, 0), (30, 30*np.tan(np.radians(25)))]]).extrude(12).to_mesh64()
    X, T = fill_surface(np.asarray(g.vert_properties)[:, :3], np.asarray(g.tri_verts).astype(np.int64), 2.0)
    m = build_model(load_problem({
        "geometry": {"file": "none.vtk"}, "material": "6061-T6",
        "regions": {"wall": {"plane": {"normal": "x", "offset": 30}},
                    "foot": {"all_of": [{"plane": {"normal": "y", "offset": 0}}, {"box": [[15, -1, 0], [24, 1, 12]]}]}},
        "supports": [{"region": "wall"}], "load_cases": {"push": [{"region": "foot", "force": [0, 100, 0]}]},
        "objective": "compliance", "constraints": {"volume_fraction": 0.9}, "manufacturing": {"min_wall": 2.0}}), Mesh(X, T))
    p = make_part(m, design(m, lambda x, y, z: 0*x + 1))
    c = p.checks
    assert c["watertight"] and c["bodies"] == 1 and c["holes"] == c["cad_holes"] == 0
    assert c["thinnest_wall"] is None or c["thinnest_wall"] > 1.96
    assert np.isclose(X[:, 0].min(), 0, atol=1e-6) and 2.5 < p.vertices[:, 0].min() < 5
    assert np.isclose(triangle_areas(p.nodes, p.regions["wall"].faces).sum(), 12*30*np.tan(np.radians(25)), rtol=1e-6)
