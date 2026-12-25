"""
Tetrahedral meshes: reading, the outer surface, and the health checks that should fail
in seconds instead of after an hour.

read_mesh_3d comes from Phase 7 (mesh_io.py). It now also accepts files with several
blocks of tets, quadratic tets (it keeps the corners), and meshes without any groups.
"""
from dataclasses import dataclass, field

import numpy as np

from .element import fix_orientation, signed_volumes


class MeshError(ValueError):
    """The mesh cannot be used; the message says why and what to do."""


@dataclass
class Mesh:
    """A tet mesh and its named groups.

    nodes        (nn, 3) coordinates in mm
    tets         (ne, 4) corner node numbers, all with positive volume
    face_groups  name -> (k, 3) surface triangles
    node_groups  name -> node numbers
    tet_groups   name -> element numbers
    """
    nodes: np.ndarray
    tets: np.ndarray
    face_groups: dict = field(default_factory=dict)
    node_groups: dict = field(default_factory=dict)
    tet_groups: dict = field(default_factory=dict)

    @property
    def volumes(self):
        return signed_volumes(self.nodes, self.tets)

    @property
    def centroids(self):
        return self.nodes[self.tets].mean(axis=1)

    @property
    def size(self):
        """Typical element edge length, see typical_size."""
        return typical_size(self.volumes)


def typical_size(volumes):
    """The edge length that stands for a whole mesh: a quarter of its volume is filled with smaller elements.

    In an ordinary mesh that is the median element, within 5%. But the median itself counts elements, so a crowd of tiny
    ones around one small feature would decide for the whole part."""
    v = np.sort(volumes)
    return float((v[np.searchsorted(np.cumsum(v), 0.25*v.sum())]*6*np.sqrt(2))**(1/3))               # the edge of a regular tet of that volume


# --------------------------------------------------------------------------- reading
def gmsh_format(fname):
    """Version number of a Gmsh .msh file, or 0.0 if it is not one."""
    try:
        with open(fname, "rb") as f:
            first, second = f.readline(), f.readline()
        return float(second.split()[0]) if first.startswith(b"$MeshFormat") else 0.0
    except (OSError, ValueError, IndexError):
        return 0.0


def read_mesh_3d(fname, scale=1.0):
    """Read any tet mesh meshio understands (Gmsh, Abaqus, VTK, ...).

    `scale` converts the file's length unit to mm. Groups come from the file's named
    physical groups or sets."""
    import contextlib
    import io
    import meshio
    with contextlib.redirect_stdout(io.StringIO()):          # meshio prints blank lines
        try:
            m = meshio.read(fname)
        except (Exception, SystemExit) as err:               # meshio exits on bad files
            if gmsh_format(fname) > 4.1:
                raise MeshError(f"{fname} is in Gmsh's file format {gmsh_format(fname)} (Gmsh 5 and "
                                "later), which cannot be read here yet. In Gmsh use File > Export and "
                                "pick 'Version 4.1 ASCII', or set Mesh.MshFileVersion = 4.1.") from err
            raise MeshError(f"cannot read the mesh {fname}: {err or 'unknown format'}") from err
    corners = {"tetra": 4, "tetra10": 4, "triangle": 3, "triangle6": 3, "line": 2,
               "line3": 2, "vertex": 1}
    sets = {k: v for k, v in m.cell_sets_dict.items() if not k.startswith("gmsh:")} or _numbered_groups(m)
    cells = m.cells_dict

    tets, tet_groups, start = [], {}, {}
    for kind in ("tetra", "tetra10"):
        if kind in cells:
            start[kind] = sum(len(t) for t in tets)
            tets.append(np.asarray(cells[kind])[:, :4])
    if not tets:
        raise MeshError(f"{fname} has no tetrahedra (it holds {sorted(cells) or 'nothing'}). "
                        "A surface mesh must be given as an STL or CAD file, to be filled here.")
    tets = np.vstack(tets).astype(np.int64)

    faces, points = {}, {}
    for name, by_type in sets.items():
        tri, ids = [], []
        for kind, idx in by_type.items():
            if kind in ("tetra", "tetra10"):
                tet_groups.setdefault(name, []).append(np.asarray(idx, dtype=np.int64) + start[kind])
            elif kind in corners:
                c = np.asarray(cells[kind])[idx][:, :corners[kind]]
                ids.append(c.ravel())
                if corners[kind] == 3:
                    tri.append(c)
        if ids:
            points[name] = np.unique(np.concatenate(ids))
        if tri:
            faces[name] = np.vstack(tri)
    for name, ids in m.point_sets.items():
        points.setdefault(name, np.asarray(ids, dtype=np.int64))

    # drop nodes that no tet uses: they would make K singular
    used = np.unique(tets)
    remap = np.full(len(m.points), -1, dtype=np.int64)
    remap[used] = np.arange(len(used))
    nodes, tets = np.asarray(m.points, float)[used]*scale, remap[tets]
    keep_face = {k: remap[v][(remap[v] >= 0).all(axis=1)] for k, v in faces.items()}
    keep_node = {k: remap[v][remap[v] >= 0] for k, v in points.items()}
    return Mesh(nodes, fix_orientation(nodes, tets), keep_face, keep_node,
                {k: np.concatenate(v) for k, v in tet_groups.items()})


def _numbered_groups(m):
    """The groups of a file in Gmsh's older format 2.2: every element carries the number of its group,
    and a table gives a name to each pair (number, dimension)."""
    dimension = {"vertex": 0, "line": 1, "line3": 1, "triangle": 2, "triangle6": 2, "tetra": 3, "tetra10": 3}
    numbers, sets = m.cell_data_dict.get("gmsh:physical", {}), {}
    for name, (number, dim) in m.field_data.items():
        members = {kind: np.where(n == number)[0] for kind, n in numbers.items() if dimension.get(kind) == dim}
        if any(len(i) for i in members.values()):
            sets[name] = members
    return sets


# --------------------------------------------------------------------------- surface
def boundary_faces(tets):
    """Triangles that belong to exactly one tet: the outside of the part.

    Returns
    -------
    faces : (k, 3) array
        Corners ordered so that the normal points out of the part.
    owner : (k,) array
        The tet behind each triangle.
    """
    # for a positive tet (0, 1, 2, 3) these orders point away from the opposite corner
    f = np.concatenate([tets[:, [0, 2, 1]], tets[:, [0, 1, 3]],
                        tets[:, [0, 3, 2]], tets[:, [1, 2, 3]]])
    owner = np.tile(np.arange(len(tets)), 4)
    key = np.sort(f, axis=1)
    n = int(tets.max()) + 1
    code = (key[:, 0]*n + key[:, 1])*n + key[:, 2] if n < 2_000_000 else None
    if code is None:
        _, first, count = np.unique(key, axis=0, return_index=True, return_counts=True)
    else:
        _, first, count = np.unique(code, return_index=True, return_counts=True)
    once = np.sort(first[count == 1])
    return f[once], owner[once]


def pieces(n_nodes, cells):
    """Label the connected pieces of a mesh; returns (number, label of each cell)."""
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components
    k = cells.shape[1]
    a = np.repeat(cells[:, 0], k - 1)
    b = cells[:, 1:].ravel()
    g = coo_matrix((np.ones(len(a)), (a, b)), shape=(n_nodes, n_nodes))
    _, label = connected_components(g, directed=False)
    _, cell_label = np.unique(label[cells[:, 0]], return_inverse=True)
    return int(cell_label.max()) + 1, cell_label


def shells(X, F):
    """The separate closed surfaces of a triangulated solid: (label of each triangle, volume
    each one encloses). A body counts as positive. A cavity has normals that point into it,
    so it counts as negative."""
    _, label = pieces(int(F.max()) + 1, F)
    X = X - X[F[0, 0]]                                          # near the origin the sum loses fewer digits
    cone = np.einsum("ij,ij->i", X[F[:, 0]], np.cross(X[F[:, 1]], X[F[:, 2]]))/6
    return label, np.bincount(label, cone)


# ---------------------------------------------------------------------------- checks
def check_mesh(mesh):
    """Raise MeshError for anything that would ruin the analysis; return warnings."""
    notes = []
    X, T, V = mesh.nodes, mesh.tets, mesh.volumes
    if not np.all(np.isfinite(X)):
        raise MeshError("the mesh has nodes with coordinates that are not numbers")
    extent = np.ptp(X, axis=0)
    if extent.min() <= 0:
        raise MeshError(f"the mesh is flat: it measures {np.round(extent, 6)} mm")
    flat = V < 1e-9*np.median(V)
    if flat.any():
        raise MeshError(f"{flat.sum()} of {len(T)} tets have no volume (four corners in one "
                        "plane). Re-mesh the part; a coarser size or a cleaner CAD file helps.")

    n, label = pieces(len(X), T)
    if n > 1:
        size = np.bincount(label, V)
        raise MeshError(f"the mesh is {n} separate pieces (volumes {np.round(np.sort(size)[::-1][:5], 2)} "
                        "mm^3). Parts that touch must share nodes: fuse them in CAD first.")

    # two nodes at the same place are a crack: the two sides are not connected there
    from scipy.spatial import cKDTree
    close = cKDTree(X).query_pairs(1e-7*extent.max(), output_type="ndarray")
    if len(close):
        raise MeshError(f"{len(close)} pairs of nodes sit at the same point, so the mesh is cracked "
                        "there. Merge duplicate nodes before using it.")

    e = np.stack([np.linalg.norm(X[T[:, a]] - X[T[:, b]], axis=1)
                  for a, b in [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]])
    quality = 6*np.sqrt(2)*V/np.sqrt((e**2).mean(axis=0))**3       # 1 = regular tet
    if (quality < 0.02).any():
        notes.append(f"{(quality < 0.02).sum()} of the {len(T)} tets of the design space are badly shaped (worst quality {quality.min():.3f}; 1 is "
                     "perfect), and the optimizer's stress next to them is not reliable. The finished part gets a mesh of its own.")
    if extent.max() < 2 or extent.max() > 20_000:
        notes.append(f"the part measures {np.round(extent, 3)} mm. Is the length unit right?")
    return notes
