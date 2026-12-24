"""
From a file to a tet mesh, whatever the file is:

    .step .stp .iges .igs .brep     CAD: meshed by Gmsh, finer near chosen regions
    .stl .ply .obj                  a closed surface: filled with tets by TetGen
    .msh .vtk .vtu .inp ...         a tet mesh: used as it is

CAD meshing follows Phase 8's mesh_ge.py, without anything specific to one part.
"""
import subprocess
import sys
from contextlib import contextmanager
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from .mesh import Mesh, MeshError, boundary_faces, read_mesh_3d, shells
from .element import fix_orientation

CAD = (".step", ".stp", ".iges", ".igs", ".brep")
SURFACE = (".stl", ".ply", ".obj")


def load_geometry(geometry, regions, coarsen=1.0):
    """Read or make the tet mesh of the design space.

    Parameters
    ----------
    geometry : problem.Geometry
    regions : dict
        Region selectors; only needed to know where to refine.
    coarsen : float
        Multiplies every element size (preview mode).
    """
    kind = Path(geometry.file).suffix.lower()
    if kind in CAD + SURFACE and geometry.mesh_size is None:
        raise MeshError(f"{Path(geometry.file).name} is a {'CAD' if kind in CAD else 'surface'} file, so geometry.mesh_size "
                        "is needed: the element size in mm. A good start is a third of the thinnest member you expect.")
    if kind in CAD:
        return mesh_cad(geometry, regions, coarsen)
    if kind in SURFACE:
        return mesh_surface(geometry, coarsen)
    return read_mesh_3d(geometry.file, geometry.scale)


# ------------------------------------------------------------------------- surfaces
TETGEN = """
import sys
import numpy as np
import tetgen
d = np.load("in.npz")
t = tetgen.TetGen(d["X"], d["F"], d["marks"])
for point in d["cavities"]:
    t.add_hole(point)
try:
    t.tetrahedralize(switches=sys.argv[1])
except RuntimeError as err:
    sys.exit(str(err))
np.savez("out.npz", nodes=t.node, tets=t.elem, faces=t.trifaces, marks=t.triface_markers)
"""


def fill_surface(X, F, h, marks=None, patience=None, keep=False):
    """Fill a closed surface with good tets of size about h. (Phase 8's remesh.)

    TetGen switches: p = mesh a closed surface, q1.5/10 = radius-edge ratio at most 1.5
    and dihedral angles of at least 10 degrees, o/150 = none above 150 degrees where that can
    be avoided (or nearly flat tets stay in, up to 177), a = largest tet volume, Q = quiet.
    With `keep` also Y: no nodes of its own on the surface, so the triangles have to be good already.

    With `marks`, one number per triangle, it also returns the boundary triangles of the
    tet mesh (outward normals) and the number of the surface triangle each one lies on.

    TetGen runs in a process of its own. On a bad surface it can crash, or never return, and
    then only that process is lost. `patience` is the time it gets, in seconds. The default is
    some 25 times what it needs (0.02 s per 1000 tets)."""
    X, marks_in = np.asarray(X, float), np.ones(len(F)) if marks is None else marks
    if patience is None:
        patience = 60 + 5e-4*(len(F) + abs(shells(X, F)[1].sum())/(h**3/5))
    with TemporaryDirectory() as away:                       # it also leaves files in its folder when something is wrong
        np.savez(Path(away)/"in.npz", X=X, F=F.astype(np.int32), marks=np.asarray(marks_in, np.int32),
                 cavities=np.reshape(cavity_points(X, F), (-1, 3)))
        try:
            done = subprocess.run([sys.executable, "-c", TETGEN, f"p{'Y' if keep else ''}q1.5/10o/150a{h**3/5:.6f}Q"], cwd=away, capture_output=True, text=True,
                                  timeout=patience)
        except subprocess.TimeoutExpired as err:
            raise MeshError(f"TetGen gave no answer within {patience:.0f} s. The surface probably crosses or touches itself.") from err
        if done.returncode or not (Path(away)/"out.npz").exists():
            why = (done.stderr.strip().splitlines() or [f"it stopped with code {done.returncode}"])[-1]
            raise MeshError(f"TetGen could not fill the surface ({why}). It probably crosses itself.")
        with np.load(Path(away)/"out.npz") as out:
            nodes, tets, known_faces, known_marks = (out[k] for k in ("nodes", "tets", "faces", "marks"))
    nodes = nodes.astype(float)
    tets = fix_orientation(nodes, tets.astype(np.int64))
    if marks is None:
        return nodes, tets
    faces, _ = boundary_faces(tets)
    n = len(nodes)
    code = lambda f: np.sort(f, axis=1).astype(np.int64) @ np.array([n*n, n, 1])
    known = code(known_faces)
    order = np.argsort(known)
    return nodes, tets, faces, known_marks[order[np.searchsorted(known, code(faces), sorter=order)]]


def cavity_points(X, F):
    """One point inside every closed cavity. A cavity is a closed surface of its own whose
    normals point inward, so its enclosed volume counts as negative. TetGen has to be told
    where they are, or it fills them."""
    label, volume = shells(X, F)
    out = []
    for k in np.where(volume < 0)[0]:
        f = F[label == k]
        n = np.cross(X[f[:, 1]] - X[f[:, 0]], X[f[:, 2]] - X[f[:, 0]])
        i = np.linalg.norm(n, axis=1).argmax()                       # just behind the middle of its largest triangle
        out.append(X[f[i]].mean(axis=0) + 1e-3*n[i]/np.linalg.norm(n[i])**0.5)
    return out


def mesh_surface(geometry, coarsen):
    """Tet mesh of a surface file (STL, PLY, OBJ). It has to be closed."""
    import pyvista as pv
    surf = pv.read(geometry.file).extract_surface(algorithm="dataset_surface").triangulate().clean()
    if surf.n_open_edges:
        raise MeshError(f"{Path(geometry.file).name} is not closed: it has {surf.n_open_edges} open edges, so inside and "
                        "outside are not defined. Repair it in CAD or in a mesh tool first.")
    if geometry.refine:
        raise MeshError("geometry.refine works with CAD files (STEP); a surface file gets one uniform mesh_size")
    surf.points = np.asarray(surf.points, float)*geometry.scale
    return Mesh(*fill_surface(np.asarray(surf.points), surf.faces.reshape(-1, 4)[:, 1:], geometry.mesh_size*coarsen))


# ------------------------------------------------------------------------------ CAD
def _triangles_by_face(gmsh):
    """{CAD face: its triangles}, for faces with material on one side only."""
    out = {}
    for _, tag in gmsh.model.getEntities(2):
        if len(gmsh.model.getAdjacencies(2, tag)[0]) == 1:
            _, nodes = gmsh.model.mesh.getElementsByType(2, tag)
            out[tag] = nodes.reshape(-1, 3).astype(np.int64)
    return out


def _nodes(gmsh):
    """Coordinates, and the table from Gmsh node tag to row number."""
    tags, xyz, _ = gmsh.model.mesh.getNodes()
    row = np.full(int(tags.max()) + 1, -1, dtype=np.int64)
    row[tags.astype(np.int64)] = np.arange(len(tags))
    return xyz.reshape(-1, 3), row


def _hex(colour):
    return "#{:02x}{:02x}{:02x}".format(*colour[:3])


def _solids(occ, selector, lo, hi):
    """A shape from the problem file (the same ones as in model.shape_distance) as CAD solids. A cylinder
    without a range gets as long as the box from lo to hi asks for."""
    from .regions import direction
    if isinstance(selector, list):
        return [s for q in selector for s in _solids(occ, q, lo, hi)]
    (kind, a), = selector.items()
    if kind == "all_of":
        out = _solids(occ, a[0], lo, hi)
        for q in a[1:]:
            out, _ = occ.intersect(out, _solids(occ, q, lo, hi))
        return out
    if kind == "box":
        p, q = np.asarray(a, float)
        return [(3, occ.addBox(*p, *(q - p)))]
    if kind == "sphere":
        return [(3, occ.addSphere(*a["center"], a["radius"]))]
    axis = direction(a["axis"])
    corners = np.array([[x, y, z] for x in (lo[0], hi[0]) for y in (lo[1], hi[1]) for z in (lo[2], hi[2])]) @ axis
    start, end = a.get("range") or (corners.min() - 1, corners.max() + 1)
    out = []
    for p in a.get("centers") or []:
        p = np.asarray(p, float)
        if len(p) == 2:                                    # two numbers: skip the axis coordinate
            p = np.insert(p, int(np.argmax(np.abs(axis))), 0.0)
        out.append((3, occ.addCylinder(*(p + (start - p @ axis)*axis), *((end - start)*axis), a["radius"])))
    return out


def _cut(gmsh, shapes):
    """Take the void zones out of the open CAD model. Without this, whole tets would be removed later,
    and the finished part would have a staircase there: one sharp inside corner beside the other."""
    occ, model = gmsh.model.occ, gmsh.model
    volume = lambda: sum(occ.getMass(3, t) for _, t in model.getEntities(3))
    box = np.array(model.getBoundingBox(-1, -1))
    for name, selector in shapes:
        before, solids = volume(), model.getEntities(3)
        tools = _solids(occ, selector, box[:3], box[3:])
        if tools:
            occ.cut(solids, tools)
            occ.synchronize()
        if not model.getEntities(3):
            raise MeshError(f"{name}: nothing of the part is left after this shape is cut out")
        if not tools or volume() > before*(1 - 1e-9):
            raise MeshError(f"{name}: this shape does not touch the part, so it cuts nothing out")


@contextmanager
def _open_cad(geometry):
    """Gmsh with the CAD file loaded. Several solids that touch are joined, so that their meshes
    fit together. Yields gmsh, and a function that finds the colours of faces."""
    import gmsh
    gmsh.initialize(interruptible=False)
    try:
        gmsh.option.setNumber("General.Terminal", 0)
        gmsh.option.setNumber("Geometry.OCCImportLabels", 1)
        try:
            gmsh.open(str(geometry.file))
        except Exception as err:
            raise MeshError(f"Gmsh cannot read {Path(geometry.file).name}: {err}") from err
        occ, model = gmsh.model.occ, gmsh.model
        occ.synchronize()
        solids = model.getEntities(3)
        if not solids:
            raise MeshError(f"{Path(geometry.file).name} contains no solid body, only surfaces or curves. "
                            "Export the part as a solid.")
        # colours are tied to face numbers, which change when solids are joined, so
        # remember each coloured face by its centre and area
        painted = []
        for d, t in model.getEntities(2):
            r, g, b, a = model.getColor(d, t)
            if a > 0:
                painted.append((np.array([*occ.getCenterOfMass(d, t), occ.getMass(d, t)]), _hex((r, g, b))))
        if len(solids) > 1:
            occ.fragment(solids, [])
            occ.synchronize()
        if geometry.cut:
            _cut(gmsh, geometry.cut)

        def colours(tags):
            """{colour: face numbers}"""
            out = {}
            for t in tags:
                here = np.array([*occ.getCenterOfMass(2, t), occ.getMass(2, t)])
                c = next((c for there, c in painted if np.allclose(here, there, atol=1e-3, rtol=1e-6)), None)
                if c:
                    out.setdefault(c, []).append(t)
            return out
        yield gmsh, colours
    finally:
        gmsh.finalize()


def mesh_cad(geometry, regions, coarsen=1.0):
    """Mesh a CAD file with Gmsh. Coloured faces become groups named like "#ff0000"; several
    solids that touch are joined into one conforming mesh, and each becomes a tet group.

    Where two round surfaces almost touch, coarse triangles on them can cross each other, and Gmsh gives up.
    Then it gets another try with finer ones. Each try opens the file again: after an error Gmsh makes no more meshes."""
    for finer in (1, 2, 4):
        try:
            return _mesh_cad(geometry, regions, coarsen, finer)
        except _Crossed as err:
            problem = err.__cause__
    raise MeshError(f"Gmsh could not mesh {Path(geometry.file).name} at {geometry.mesh_size*coarsen:g} mm: {problem}. Look for two surfaces that "
                    "touch or almost touch, such as a bore that just reaches the outside") from problem


class _Crossed(Exception):
    """Gmsh found triangles that cross each other."""


def _mesh_cad(geometry, regions, coarsen, finer):
    from .regions import select
    h = geometry.mesh_size*coarsen
    with _open_cad(geometry) as (gmsh, colours):
        model, set_ = gmsh.model, gmsh.option.setNumber
        set_("Mesh.MeshSizeMax", h)
        set_("Mesh.MeshSizeMin", min([h/3] + [r.size*coarsen for r in geometry.refine])/finer)
        set_("Mesh.MeshSizeFromCurvature", 12*finer)       # keep small holes round
        model.mesh.generate(2)

        X, row = _nodes(gmsh)
        by_face = _triangles_by_face(gmsh)
        colour = colours(by_face)

        def groups(by_face, row):
            return {c: np.vstack([row[by_face[t]] for t in tags]) for c, tags in colour.items()}

        if geometry.refine:                                # pick triangles by shape, then look up their CAD face
            tags = np.concatenate([np.full(len(f), t) for t, f in by_face.items()])
            tri = row[np.vstack(list(by_face.values()))]
            skin = Mesh(X, np.zeros((0, 4), int), groups(by_face, row))
            key = {tuple(sorted(f)): t for f, t in zip(tri.tolist(), tags.tolist())}
            thresholds, field = [], model.mesh.field
            for r in geometry.refine:
                found = select(r.region, regions[r.region], skin, tri)
                surfaces = sorted({key[tuple(sorted(f))] for f in found.faces.tolist()})
                d = field.add("Distance")
                field.setNumbers(d, "SurfacesList", surfaces)
                field.setNumber(d, "Sampling", 40)
                t = field.add("Threshold")
                for name, value in dict(InField=d, SizeMin=r.size*coarsen, SizeMax=h,
                                        DistMin=r.distance, DistMax=r.until).items():
                    field.setNumber(t, name, value)
                thresholds.append(t)
            m = field.add("Min")
            field.setNumbers(m, "FieldsList", thresholds)
            field.setAsBackgroundMesh(m)
            model.mesh.clear()
        try:
            model.mesh.generate(3)
        except Exception as err:
            raise _Crossed from err

        X, row = _nodes(gmsh)
        tets, solid = [], {}
        for _, v in model.getEntities(3):
            n = row[model.mesh.getElementsByType(4, v)[1].astype(np.int64)].reshape(-1, 4)
            solid[f"solid {v}"] = np.arange(len(n)) + sum(map(len, tets))
            tets.append(n)
        tets, faces = np.vstack(tets), groups(_triangles_by_face(gmsh), row)

    used, inverse = np.unique(tets, return_inverse=True)       # drop nodes on curves and points only
    new = np.full(len(X), -1, dtype=np.int64)
    new[used] = np.arange(len(used))
    tets = inverse.reshape(-1, 4)
    return Mesh(X[used], fix_orientation(X[used], tets), {k: new[f] for k, f in faces.items()}, {},
                solid if len(solid) > 1 else {})


def outward(X, F, face):
    """Turn whole CAD faces round until the normals of all triangles point out of the material.

    face says which CAD face each triangle lies on. Within one face the triangles agree. Two triangles
    that share an edge run through it in opposite directions if their normals point to the same side, and
    this settles each face from its neighbours. What is left is one choice for every closed shell: the
    outermost encloses a positive volume, a cavity inside it a negative one.

    Gmsh can do this too (setOutwardOrientation), but it got the bottom of 16 of 40 random blind holes wrong."""
    e = F[:, [0, 1, 1, 2, 2, 0]].reshape(-1, 2)
    key = np.sort(e, axis=1) @ np.array([len(X), 1])
    order, count = np.argsort(key, kind="stable"), np.unique(key, return_counts=True)[1]
    first = (np.cumsum(count) - count)[count == 2]
    a, b = order[first], order[first + 1]
    pairs = np.unique(np.column_stack([face[a//3], face[b//3], e[a, 0] == e[b, 0]]), axis=0)      # (one face, the other, do they disagree?)
    beside = [[] for _ in range(face.max() + 1)]
    for i, j, odd in pairs.tolist():
        beside[i].append((j, odd))
        beside[j].append((i, odd))
    shell, turn = np.full(len(beside), -1), np.zeros(len(beside), bool)
    for k in range(len(beside)):
        if shell[k] < 0:
            shell[k], todo = k, [k]
            while todo:
                i = todo.pop()
                for j, odd in beside[i]:
                    if shell[j] < 0:
                        shell[j], turn[j] = k, turn[i] ^ bool(odd)
                        todo.append(j)
    F = np.where(turn[face][:, None], F[:, ::-1], F)
    shell, corners = shell[face], X[F]
    volume = np.bincount(shell, np.einsum("ij,ij->i", corners[:, 0], np.cross(corners[:, 1], corners[:, 2])))/6
    names = np.unique(shell)
    for k in names:
        p = X[F[shell == k][0, 0]]
        around = sum(_encloses(corners[shell == j], p) for j in names if j != k)
        if (volume[k] > 0) == bool(around % 2):
            F[shell == k] = F[shell == k][:, ::-1]
    return F


def _encloses(corners, p):
    """Does a closed shell go round the point p? Seen from inside, its triangles fill the whole sky, 4 pi."""
    a, b, c = (corners - p).transpose(1, 0, 2)
    la, lb, lc = (np.linalg.norm(q, axis=1) for q in (a, b, c))
    dot = lambda q, r: np.einsum("ij,ij->i", q, r)
    sky = 2*np.arctan2(dot(a, np.cross(b, c)), la*lb*lc + dot(a, b)*lc + dot(b, c)*la + dot(c, a)*lb)       # van Oosterom and Strackee, 1983
    return abs(sky.sum()) > 2*np.pi


def cad_surface(geometry, regions, size, around=48):
    """The outer surface of a CAD file in fine triangles: `around` of them around a full circle,
    at most `size` mm where it is flat. The optimizer's mesh is too coarse to cut out the
    finished part: a fillet of 2.5 mm radius on the GE bracket came out with bends of 18
    degrees, and stress peaks at every one of them.

    Returns the nodes, the triangles (normals outward) and the regions on them."""
    from .regions import select
    with _open_cad(geometry) as (gmsh, colours):
        set_ = gmsh.option.setNumber
        set_("Mesh.MeshSizeMax", size)
        set_("Mesh.MeshSizeMin", 0.02*size)
        set_("Mesh.MeshSizeFromCurvature", around)
        try:
            gmsh.model.mesh.generate(2)
        except Exception as err:
            raise MeshError(f"Gmsh could not mesh the surface of {Path(geometry.file).name}: {err}") from err
        X, row = _nodes(gmsh)
        by_face = _triangles_by_face(gmsh)
        groups = {c: np.vstack([by_face[t] for t in tags]) for c, tags in colours(by_face).items()}
    F = outward(X, row[np.vstack(list(by_face.values()))], np.repeat(np.arange(len(by_face)), [len(f) for f in by_face.values()]))
    used, inverse = np.unique(F, return_inverse=True)
    new = np.full(len(X), -1, dtype=np.int64)
    new[used] = np.arange(len(used))
    X, F = X[used], inverse.reshape(-1, 3)
    skin = Mesh(X, np.zeros((0, 4), int), {c: new[row[f]] for c, f in groups.items()})
    return X, F, {name: select(name, s, skin, F) for name, s in regions.items()}
