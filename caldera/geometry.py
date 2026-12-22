"""
From a file to a tet mesh, whatever the file is:

    .step .stp .iges .igs .brep     CAD: meshed by Gmsh, finer near chosen regions
    .stl .ply .obj                  a closed surface: filled with tets by TetGen
    .msh .vtk .vtu .inp ...         a tet mesh: used as it is

CAD meshing follows Phase 8's mesh_ge.py, without anything specific to one part.
"""
from pathlib import Path

import numpy as np

from .mesh import Mesh, MeshError, read_mesh_3d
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
def fill_surface(surf, h):
    """Fill a closed surface with good tets of size about h. (Phase 8's remesh.)

    TetGen switches: p = mesh a closed surface, q1.5/10 = radius-edge ratio at most 1.5
    and dihedral angles of at least 10 degrees, a = largest tet volume, Q = quiet."""
    import pyvista as pv
    import tetgen
    tg = tetgen.TetGen(surf.triangulate())
    try:
        tg.tetrahedralize(switches=f"pq1.5/10a{h**3/5:.6f}Q")
    except RuntimeError as err:
        raise MeshError(f"TetGen could not fill the surface ({err}). It probably crosses itself.") from err
    return np.asarray(tg.grid.points, float), tg.grid.cells_dict[pv.CellType.TETRA].astype(np.int64)


def mesh_surface(geometry, coarsen):
    import pyvista as pv
    surf = pv.read(geometry.file).extract_surface(algorithm="dataset_surface").triangulate().clean()
    if surf.n_open_edges:
        raise MeshError(f"{Path(geometry.file).name} is not closed: it has {surf.n_open_edges} open edges, so inside and "
                        "outside are not defined. Repair it in CAD or in a mesh tool first.")
    if geometry.refine:
        raise MeshError("geometry.refine works with CAD files (STEP); a surface file gets one uniform mesh_size")
    surf.points = np.asarray(surf.points, float)*geometry.scale
    nodes, tets = fill_surface(surf, geometry.mesh_size*coarsen)
    return Mesh(nodes, fix_orientation(nodes, tets))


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


def mesh_cad(geometry, regions, coarsen=1.0):
    """Mesh a CAD file with Gmsh. Coloured faces become groups named like "#ff0000"; several
    solids that touch are joined into one conforming mesh, and each becomes a tet group."""
    import gmsh
    from .regions import select
    h = geometry.mesh_size*coarsen
    gmsh.initialize(interruptible=False)
    try:
        set_ = gmsh.option.setNumber
        set_("General.Terminal", 0)
        set_("Geometry.OCCImportLabels", 1)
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

        set_("Mesh.MeshSizeMax", h)
        set_("Mesh.MeshSizeMin", min([h/3] + [r.size*coarsen for r in geometry.refine]))
        set_("Mesh.MeshSizeFromCurvature", 12)             # keep small holes round
        model.mesh.generate(2)

        # which CAD faces carry each region: pick triangles by shape, look up their face
        X, row = _nodes(gmsh)
        by_face = _triangles_by_face(gmsh)
        colour = {}
        for t in by_face:
            here = np.array([*occ.getCenterOfMass(2, t), occ.getMass(2, t)])
            colour[t] = next((c for there, c in painted if np.allclose(here, there, atol=1e-3, rtol=1e-6)), None)

        def groups(faces_of):
            out = {}
            for t, c in colour.items():
                if c:
                    out.setdefault(c, []).append(row_of(faces_of[t]))
            return {c: np.vstack(f) for c, f in out.items()}

        def row_of(tags):
            return row[tags]

        if geometry.refine:
            tags = np.concatenate([np.full(len(f), t) for t, f in by_face.items()])
            tri = row[np.vstack(list(by_face.values()))]
            skin = Mesh(X, np.zeros((0, 4), int), groups(by_face))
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
            raise MeshError(f"Gmsh could not mesh {Path(geometry.file).name} at {h:g} mm: {err}") from err

        X, row = _nodes(gmsh)
        tets, solid = [], {}
        for _, v in model.getEntities(3):
            n = row[gmsh.model.mesh.getElementsByType(4, v)[1].astype(np.int64)].reshape(-1, 4)
            solid[f"solid {v}"] = np.arange(len(n)) + sum(map(len, tets))
            tets.append(n)
        tets, faces = np.vstack(tets), groups(_triangles_by_face(gmsh))
    finally:
        gmsh.finalize()

    used, inverse = np.unique(tets, return_inverse=True)       # drop nodes on curves and points only
    new = np.full(len(X), -1, dtype=np.int64)
    new[used] = np.arange(len(used))
    tets = inverse.reshape(-1, 4)
    return Mesh(X[used], fix_orientation(X[used], tets), {k: new[f] for k, f in faces.items()}, {},
                solid if len(solid) > 1 else {})
