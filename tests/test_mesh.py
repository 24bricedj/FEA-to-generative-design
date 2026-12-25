"""Reading meshes, finding the surface, and refusing meshes that would waste an hour."""
import meshio
import numpy as np
import pytest
from conftest import box_mesh

from caldera.loads import triangle_areas, triangle_normals
from caldera.mesh import Mesh, MeshError, boundary_faces, check_mesh, pieces, read_mesh_3d


def test_reads_the_phase7_bracket_with_its_groups(bracket_file):
    import mesh_io
    m = read_mesh_3d(bracket_file)
    nodes, tets, sets, faces = mesh_io.read_mesh_3d(str(bracket_file))
    esets = mesh_io.read_element_sets(str(bracket_file))
    assert m.volumes.min() > 0 and len(m.tets) == len(tets)
    centre = lambda X, c: np.sort(X[c].mean(axis=1).round(9), axis=0)
    assert np.allclose(centre(m.nodes, m.tets), centre(nodes, tets))
    for g in ("bolt", "pin"):
        assert np.allclose(centre(m.nodes, m.face_groups[g]), centre(nodes, faces[g]))
        assert np.allclose(np.sort(m.nodes[m.node_groups[g]], axis=0), np.sort(nodes[sets[g]], axis=0))
    for g in ("keep", "void"):
        assert np.array_equal(np.sort(m.tet_groups[g]), np.sort(esets[g]))


def test_groups_survive_gmshs_older_file_format(tmp_path):
    """Many programs still write version 2.2, where every element carries the number of its group and the names
    stand in a table. An element without a group has number 0, and numbers may repeat between surfaces and volumes."""
    import gmsh
    gmsh.initialize()
    try:
        gmsh.option.setNumber("General.Verbosity", 1)
        block = gmsh.model.occ.addBox(0, 0, 0, 2, 1, 1)
        gmsh.model.occ.synchronize()
        gmsh.model.addPhysicalGroup(3, [block], 1, "metal")
        gmsh.model.addPhysicalGroup(2, [1, 2], 1, "ends")               # x = 0 and x = 2
        gmsh.model.addPhysicalGroup(2, [3], 7, "side")                  # y = 0
        gmsh.model.mesh.generate(3)
        for version in (2.2, 4.1):
            gmsh.option.setNumber("Mesh.MshFileVersion", version)
            gmsh.write(str(tmp_path/f"v{version}.msh"))
    finally:
        gmsh.finalize()
    old, new = (read_mesh_3d(tmp_path/f"v{version}.msh") for version in (2.2, 4.1))
    for m in (old, new):
        assert set(m.face_groups) == {"ends", "side"} and set(m.tet_groups) == {"metal"} and len(m.tet_groups["metal"]) == len(m.tets)
        assert set(np.round(m.nodes[m.node_groups["ends"], 0], 9)) == {0, 2} and np.allclose(m.nodes[m.node_groups["side"], 1], 0)
    assert {k: len(v) for k, v in old.face_groups.items()} == {k: len(v) for k, v in new.face_groups.items()}


def test_reading_converts_units_and_drops_unused_nodes(tmp_path):
    X, T = box_mesh((2, 2, 2), (2, 2, 2))
    X = np.vstack([X, [[99.0, 99, 99]]])                         # belongs to no element
    meshio.write(tmp_path/"m.vtk", meshio.Mesh(X/1000, [("tetra", T)]), binary=True)
    m = read_mesh_3d(tmp_path/"m.vtk", scale=1000.0)
    assert len(m.nodes) == 27 and np.isclose(m.volumes.sum(), 8.0)


def test_a_file_without_tets_says_what_it_has(tmp_path):
    meshio.write(tmp_path/"s.stl", meshio.Mesh(np.eye(3), [("triangle", np.array([[0, 1, 2]]))]))
    with pytest.raises(MeshError, match="no tetrahedra.*triangle"):
        read_mesh_3d(tmp_path/"s.stl")


def test_a_gmsh_5_file_gets_a_useful_message(tmp_path):
    (tmp_path/"new.msh").write_text("$MeshFormat\n4.2 0 8\n$EndMeshFormat\n$Entities\n1 0 0 0\n1 0 0\n")
    with pytest.raises(MeshError, match="format 4.2.*Version 4.1"):
        read_mesh_3d(tmp_path/"new.msh")


def test_boundary_is_closed_and_faces_outward():
    X, T = box_mesh(jitter=0.2)
    F, owner = boundary_faces(T)
    A, n = triangle_areas(X, F), triangle_normals(X, F)
    assert np.isclose(A.sum(), 2*(12 + 12 + 9))
    assert np.allclose((A[:, None]*n).sum(axis=0), 0, atol=1e-12)
    centre = X[F].mean(axis=1)
    assert np.isclose((A*np.einsum("ij,ij->i", centre, n)).sum()/3, 36.0)      # divergence theorem
    assert (np.einsum("ij,ij->i", centre - X[T[owner]].mean(axis=1), n) > 0).all()


def two_boxes(gap):
    X, T = box_mesh((2, 2, 2), (2, 2, 2))
    return np.vstack([X, X + [2 + gap, 0, 0]]), np.vstack([T, T + len(X)])


def test_pieces_are_counted():
    X, T = two_boxes(1.0)
    n, label = pieces(len(X), T)
    assert n == 2 and np.array_equal(np.bincount(label), [48, 48])


def test_check_mesh_accepts_a_good_mesh():
    assert check_mesh(Mesh(*box_mesh((4, 3, 3), (40, 30, 30)))) == []


def test_check_mesh_refuses_bad_ones():
    with pytest.raises(MeshError, match="2 separate pieces"):
        check_mesh(Mesh(*two_boxes(1.0)))
    X, T = box_mesh()
    flat = T.copy()
    flat[0, 3] = flat[0, 2]
    with pytest.raises(MeshError, match="no volume"):
        check_mesh(Mesh(X, flat))
    bad = X.copy()
    bad[0, 0] = np.nan
    with pytest.raises(MeshError, match="not numbers"):
        check_mesh(Mesh(bad, T))


def test_check_mesh_finds_a_crack():
    """One interior face whose two sides have their own copies of the nodes, except
    along the rim: still one piece, but it would open up under load."""
    X, T = box_mesh((2, 2, 2), (2, 2, 2))
    middle = np.where(np.all(np.isclose(X, 1.0), axis=1))[0][0]
    right = (X[T].mean(axis=1)[:, 0] > 1)
    X2, T2 = np.vstack([X, X[middle]]), T.copy()
    T2[right] = np.where(T2[right] == middle, len(X), T2[right])
    with pytest.raises(MeshError, match="cracked"):
        check_mesh(Mesh(X2, T2))


def test_check_mesh_questions_the_unit():
    X, T = box_mesh((4, 3, 3), (0.12, 0.09, 0.09))               # a part given in metres
    assert any("length unit" in note for note in check_mesh(Mesh(X, T)))


def test_a_crowd_of_tiny_elements_does_not_set_the_typical_size():
    """A wall of 0.1 mm in one corner of a CAD file gave thousands of tiny elements there. They used to set the typical size of the whole mesh,
    and with it the filter radius and the triangles of the finished part, which came out with 4.1 million elements and needed 48 GB."""
    X, T = box_mesh((10, 10, 10), (20.0, 20.0, 20.0))
    x, t = box_mesh((12, 12, 12), (1.0, 1.0, 1.0))
    both = Mesh(np.vstack([X, x + [20, 0, 0]]), np.vstack([T, t + len(X)]), {})
    assert len(t) > len(T) and np.isclose(both.size, Mesh(X, T, {}).size)
