"""
The finished part: a closed surface to print, and the same solid filled with elements.

    clean solid (surface.py)  --marching cubes-->  smooth surface, a little too large
    cut by the design space   --boolean-->         exact holes, faces and edges of the CAD file
    even triangles            --MMG-->             good for printing and for analysis
    tets                      --TetGen-->          the mesh the verifier works on

Every triangle remembers which face of the design space it came from, through all four
steps, so bolt holes and load surfaces are known on the finished part without searching.

The printed part and the verified part are the same solid. MeshFix, which Phase 8 needed
to repair its surfaces, is not used: the boolean library only produces closed surfaces.
"""
from dataclasses import dataclass, field, replace
from pathlib import Path

import numpy as np
from scipy import ndimage
from scipy.spatial import cKDTree

from .curved import corner_normals, rounded
from .geometry import CAD, cad_surface, fill_surface
from .loads import triangle_areas, triangle_normals
from .mesh import MeshError, boundary_faces, pieces, shells
from .regions import Patch, Region
from .surface import DesignField, contour, design_field, touch_up


FLAT = 0.02            # flat triangles may miss the smooth surface by this share of the element size
SPARE = 0.15           # walls and gaps are made wider by this share of it than asked for, because triangles cut off corners
TURNS = 4              # attempts to get the thickness of the finished walls right
LOOK = 3               # walls and gaps wider than this many times their minimum are not measured (it takes long)


class PartError(ValueError):
    """The design cannot be turned into one sound part."""


@dataclass
class Part:
    """A finished part: one closed surface, the same solid as a tet mesh, and what was measured on it."""
    vertices: np.ndarray               # the surface that gets printed
    triangles: np.ndarray
    nodes: np.ndarray                  # the same solid, filled with tets
    tets: np.ndarray
    regions: dict                      # name -> Region, on the tet mesh
    checks: dict                       # see check_surface; also cad_holes: openings through the design space,
                                       # and regions: name -> share of its area that is left
    mass: float                        # g
    shape: DesignField = None          # the smooth solid it was made from
    notes: list = field(default_factory=list)
    own: np.ndarray = None             # which triangles lie on the surface of the design space: nothing can be added there


def part_size(model):
    """Edge length in mm of the finished part's triangles and elements: half an element of the design mesh, or
    settings.part_mesh_size. That is taken up to twice the thickness of the thinnest wall, because quadratic elements
    can still tell there how a wall bends. Walls below half an element of the design never come out of a density."""
    half, chosen, wall = 0.5*model.mesh.size, model.problem.settings.part_mesh_size, model.problem.manufacturing.min_wall
    return min(chosen, 2*max(wall, half)) if chosen and wall else chosen or half


def make_part(model, design, h=None, size=None):
    """Optimized density -> finished part.

    Parameters
    ----------
    h : float, optional
        Grid step of the clean solid, see surface.cell_size.
    size : float, optional
        Edge length of the triangles in mm. Default: see part_size.
    """
    t = model.problem.manufacturing.min_wall
    size = size or part_size(model)
    nodes, faces, regions = outer_surface(model, size)
    shape = design_field(replace(model, regions=regions), design, h, spare=SPARE*size, skin=(nodes, faces))
    mark, names = mark_regions(faces, regions)
    best, least, more = None, np.inf, 0.0
    for turn in range(TURNS):
        try:
            notes = list(shape.notes)
            X, F, source = cut_out(shape, nodes, faces)
            X, F, ref = one_piece(X, F, np.where(source >= 0, mark[source], 1), names, notes)
            part = _finish(model, X, F, ref, names, (nodes, faces, regions), size, notes, shape)
        except PartError:
            if best is None:
                raise
            break                                        # mending went wrong: what was there before is still good
        c = part.checks
        short = max(t - c["thinnest_wall"] if c["thin_places"] else 0,
                    wanted_gap(model.problem) - c["narrowest_gap"] if c["narrow_places"] else 0)
        if short < least:
            best, least = part, short
        if short == 0:
            break
        # The triangles took off more than there was to spare, mostly at the edge of a wedge. Add
        # what is missing, there only, and measure again.
        more += short + 0.1*shape.field.h
        shape = touch_up(shape, c["thin_places"], c["narrow_places"], more)
    return best


def adopt(model, X, F, size=None, tol=0.3):
    """A part that was made elsewhere, given by its triangles, made ready for the verifier.

    Triangles that are fit for it stay as they are (see fair). Drawing the surface again would move it by some
    hundredths of a millimetre, and in a small hollow that changed the stress by 4%.

    Supports and loads are found by place: a triangle belongs to a region if it lies within
    `tol` mm of it and faces the same way, unless the surface next to the region is nearer."""
    size = size or part_size(model)
    nodes, faces, regions = outer_surface(model, size)
    as_it_is = fair(X, F, size)
    if not as_it_is:
        X, F, _ = split_long(X, F, np.zeros(len(F)), 2*size)                   # CAD programs draw a flat face with two triangles
    member = np.zeros((len(F), len(regions)), bool)
    for k, on in enumerate(membership(faces, regions).T):
        far = along(X, F, nodes, faces[on], tol)
        member[:, k] = np.isfinite(far) & (far <= (np.inf if on.all() else along(X, F, nodes, faces[~on], tol)))
    area, notes = triangle_areas(X, F), []
    for (name, r), on in zip(regions.items(), member.T):
        share = area[on].sum()/r.area(nodes)
        if share < 0.5:
            raise PartError(f"only {100*share:.0f}% of region {name!r} can be found on this part. Is it in the same coordinates as "
                            f"{Path(model.problem.geometry.file).name}, and in mm?")
    combo, names = _number(member, list(regions))
    ref = np.where((combo > 2) | beside(X, F, nodes, faces, tol), combo, 1)
    return _finish(model, X, F, ref, names, (nodes, faces, regions), size, notes, as_it_is=as_it_is)


def _finish(model, X, F, ref, names, space, size, notes, shape=None, as_it_is=False):
    """Even triangles, elements, regions and checks for a closed surface whose triangles are marked."""
    (nodes, faces, regions), t = space, model.problem.manufacturing.min_wall
    X, F, ref, P, tets, tri, tri_ref = even_and_fill(X, F, ref, size, as_it_is)
    found, left = {}, {}
    for name, r in regions.items():
        mine = tri[np.isin(tri_ref, [k for k, s in names.items() if name in s])]
        left[name] = float(triangle_areas(P, mine).sum()/r.area(nodes)) if len(mine) else 0.0
        if len(mine) == 0:
            notes.append(f"nothing is left of region {name!r} on the finished part")
        found[name] = Region(name, mine, np.unique(mine), r.patch)
    own = (ref > 1) | beside(X, F, nodes, faces, 0.1*(t or size))
    itself = shape is None and own.mean() > 0.99                                   # a ready-made part, and the geometry file holds that same part
    checks = check_surface(X, F, t, own=None if itself else own, min_gap=wanted_gap(model.problem))
    checks.update(cad_holes=genus(faces), regions=left)
    if checks["thinnest_cad_wall"] and t and checks["thinnest_cad_wall"] < 0.95*t:
        notes.append(f"the geometry file itself has a wall of {checks['thinnest_cad_wall']:.2f} mm, thinner than min_wall = {t:g} mm. "
                     "Only a change of that file can fix it")
    return Part(X, F, P, tets, found, checks, checks["volume"]*model.problem.material.density, shape, notes, own)


# ---------------------------------------------------------------------------- the steps
def outer_surface(model, size):
    """The surface of the design space, in triangles fine enough to cut out the finished part.

    The optimizer's own mesh is too coarse for that. At a fillet of 2.5 mm radius on the GE
    bracket it bends by 18 degrees from one triangle to the next, and the stress peaks at every
    bend. So a CAD file is meshed again, finer. Where there is only a mesh, its triangles are
    split and the new nodes moved onto the smooth surface through the old ones.

    Returns nodes, triangles, and the regions on them."""
    problem, mesh = model.problem, model.mesh
    if Path(problem.geometry.file).suffix.lower() in CAD and not problem.void:
        return cad_surface(problem.geometry, problem.regions, size)
    faces, _ = boundary_faces(mesh.tets)
    row = {tuple(f): i for i, f in enumerate(np.sort(faces, axis=1).tolist())}
    X, F, old = rounded(mesh.nodes, faces)
    regions = {}
    for name, r in model.regions.items():
        member = np.zeros(len(faces), bool)
        member[[row[tuple(f)] for f in np.sort(r.faces, axis=1).tolist()]] = True
        f = F[member[old]]
        regions[name] = Region(name, f, np.unique(f), X[f])
    return X, F, regions


def thin_cad_wall(model):
    """The thinnest wall of the geometry itself, if it is thinner than min_wall: (mm, where), or None."""
    t = model.problem.manufacturing.min_wall
    if not t:
        return None
    X, F, _ = outer_surface(model, part_size(model))
    i, _, thick = thin_walls(X, F, 0.95*t)
    return (float(thick.min()), X[F[i[thick.argmin()]]].mean(axis=0)) if len(i) else None


def membership(faces, regions):
    """Which boundary triangle of the design space belongs to which region: an array (triangles, regions)."""
    row = {tuple(f): i for i, f in enumerate(np.sort(faces, axis=1).tolist())}
    member = np.zeros((len(faces), len(regions)), bool)
    for k, r in enumerate(regions.values()):
        member[[row[tuple(f)] for f in np.sort(r.faces, axis=1).tolist()], k] = True
    return member


def mark_regions(faces, regions):
    """One number per boundary triangle of the design space, see _number."""
    return _number(membership(faces, regions), list(regions))


def _number(member, regions):
    """Which regions does a triangle belong to? One number per triangle: 2 for none, 3, 4, ... for
    each combination that occurs (regions may overlap). 1 is left for the surfaces that the
    optimizer makes. Returns the numbers and what they stand for."""
    combos, which = np.unique(member, axis=0, return_inverse=True)
    names, mark = {}, np.full(len(member), 2, dtype=np.int64)
    for c, combo in enumerate(combos):
        if combo.any():
            names[len(names) + 3] = {n for n, on in zip(regions, combo) if on}
            mark[which.ravel() == c] = len(names) + 2
    return mark, names


def _manifold(X, F, tag):
    import manifold3d
    used, inv = np.unique(F, return_inverse=True)
    try:
        m = manifold3d.Manifold(manifold3d.Mesh64(
            vert_properties=np.ascontiguousarray(X[used], np.float64), tri_verts=inv.reshape(-1, 3).astype(np.uint64),
            run_index=np.array([0, 3*len(F)], np.uint64), run_original_id=np.array([tag], np.uint32),
            face_id=np.arange(len(F), dtype=np.uint64)))
    except getattr(manifold3d, "ManifoldError", ()) as err:                    # version 4 raises, version 3 returned a status
        return None, str(err)
    return m, m.status().name if hasattr(m.status(), "name") else str(m.status())


def cut_out(shape, nodes, faces):
    """The smooth solid, cut by the exact surface of the design space.

    Returns vertices, triangles, and for each triangle the boundary face of the design mesh
    it lies on (-1: the optimizer's surface)."""
    import manifold3d
    f, inside = shape.field, shape.inside
    if not (inside & (f.values < 0)).any():
        raise PartError("there is no material left in this design")
    beyond = ndimage.distance_transform_edt(~inside)*f.h            # let it stick out 2 to 3 cells, so that
    X, F, _ = contour(np.maximum(f.values, beyond - 2.5*f.h), f.h, f.origin)      # only the exact wall cuts it
    a = manifold3d.Manifold.reserve_ids(2)
    design, ok = _manifold(X, F, a)
    space, ok2 = _manifold(nodes, faces, a + 1)
    if "NoError" not in ok:
        raise PartError(f"the optimized surface is not a closed solid ({ok})")
    if "NoError" not in ok2:
        raise PartError(f"the surface of the design space is not a closed solid ({ok2}): it touches itself along an edge or "
                        "in a point. Separate those places in the geometry file")
    m = (design ^ space).to_mesh64()
    X, F = np.asarray(m.vert_properties)[:, :3].copy(), np.asarray(m.tri_verts).astype(np.int64)
    same = np.arange(len(X))
    same[np.asarray(m.merge_from_vert).astype(np.int64)] = np.asarray(m.merge_to_vert).astype(np.int64)
    origin = np.repeat(np.asarray(m.run_original_id), np.diff(np.asarray(m.run_index).astype(np.int64))//3)
    return X, same[F], np.where(origin == a + 1, np.asarray(m.face_id).astype(np.int64), -1)


def one_piece(X, F, ref, names, notes):
    """Keep the main body. Crumbs are dropped and cavities filled, but a design whose
    supports and loads ended up on different bodies is refused."""
    label, volume = shells(X, F)
    main = volume.argmax()
    on = [set().union(*(names.get(r, set()) for r in np.unique(ref[label == k]))) for k in range(len(volume))]
    split = [k for k in range(len(volume)) if k != main and volume[k] > 0 and on[k]]
    if split:
        rest = set().union(*(on[k] for k in split))
        raise PartError(f"the design is not connected: {', '.join(map(repr, sorted(rest)))} sits on a piece of its own, apart from "
                        f"{', '.join(map(repr, sorted(on[main]))) or 'the largest piece'}. Either the members in between are too thin for this "
                        "mesh (use a smaller mesh_size, or check that the limits ask for a part at all), or no load case needs them. "
                        "Then add a load case that does. If it is a support that can turn, like a ball joint, say so with joint: ball")
    keep = [main]
    for k in range(len(volume)):
        if k != main and volume[k] < 0 and (ref[label == k] != 1).any():
            keep.append(k)                                      # a cavity of the geometry file was put there on purpose
    crumbs = sum(volume[k] for k in range(len(volume)) if k not in keep and volume[k] > 0)
    if crumbs > 1.0:
        notes.append(f"dropped loose pieces of {crumbs:.0f} mm^3 in total")
    pick = np.isin(label, keep)
    used, inv = np.unique(F[pick], return_inverse=True)
    return X[used], inv.reshape(-1, 3), ref[pick]


def merge_close(X, F, ref, tol, fold=True):
    """Merge corners of a closed surface that are closer than `tol`, with the triangles between them.

    Where the optimizer's surface meets the design space, the boolean cut now and then puts two
    corners 1e-7 mm apart. The sliver between them can face anywhere, so MMG takes its sides for
    sharp edges and leaves them alone, and TetGen then fails on them, never returns, or packs tens
    of thousands of tiny elements around them. Such accidents have to be merged in any case.

    Corners that are farther apart belong to triangles that mean something. With fold=False two of
    them are only merged if no triangle around them turns by more than 60 degrees. (Without that, neighbours
    of the GE part folded over at a tolerance of 1e-3 triangle sizes.) The corner that stays is the one
    on more borders between regions, so these keep their place.

    Two corners may only be merged if they have no more than two neighbours in common, the third
    corners of the two triangles between them (link condition). Otherwise the surface would touch
    itself afterwards."""
    F, merged = F.copy(), True

    def folds(old, new):
        n, m = (np.cross(X[f[:, 1]] - X[f[:, 0]], X[f[:, 2]] - X[f[:, 0]]) for f in (old, new))
        return ((n*m).sum(axis=1) <= 0.5*np.linalg.norm(n, axis=1)*np.linalg.norm(m, axis=1)).any()

    while merged:
        e = F[:, [0, 1, 1, 2, 2, 0]].reshape(-1, 2)
        length = np.linalg.norm(X[e[:, 0]] - X[e[:, 1]], axis=1)
        e = np.sort(e[length < tol], axis=1)
        e = e[np.lexsort((e[:, 1], e[:, 0], length[length < tol]))]                 # the shortest first
        around = {p: set() for p in np.unique(e).tolist()}                          # corner -> its triangles
        for t in np.flatnonzero(np.isin(F, e).any(axis=1)).tolist():
            for p in F[t].tolist():
                if p in around:
                    around[p].add(t)
        gone, busy, merged = [], set(), False
        for u, v in e.tolist():
            a, b = (set(F[list(around[p])].ravel().tolist()) for p in (u, v))
            if busy & (a | b) or len(a & b) != 4:                                   # u, v and the two third corners
                continue
            both = around[u] & around[v]
            borders = lambda p: len(np.unique(ref[list(around[p])]))
            for stays, goes in ((u, v), (v, u)) if borders(u) >= borders(v) else ((v, u), (u, v)):
                rest = list(around[goes] - both)
                new = np.where(F[rest] == goes, stays, F[rest])
                if fold or not folds(F[rest], new):
                    F[rest] = new
                    gone += both
                    busy |= a | b                                                   # its surroundings have to wait for the next pass
                    merged = True
                    break
        F, ref = np.delete(F, gone, axis=0), np.delete(ref, gone)
    used, inv = np.unique(F, return_inverse=True)
    return X[used], inv.reshape(-1, 3), ref


def without_flat(X, F, ref, tol):
    r"""Take out triangles without height: those with a corner b less than `tol` away from their longest side, from a to c.

              d                    d
            /   \                / | \            The neighbour beyond that side is split at b instead. No corner
          /       \      ->     /  |  \           moves and no area changes hands, because the flat triangle has none.
         a --- b --- c         a -- b -- c

    The boolean cut leaves them where the optimizer's surface runs along a line of the CAD surface. MMG removes most of them,
    but not where all three sides are borders between two regions, and TetGen fails on them or never returns."""
    F, ref, n = F.copy(), ref.copy(), len(X)
    for _ in range(20):                                                         # several in a row have to wait for each other
        p = X[F]
        side = np.linalg.norm(p[:, [1, 2, 0]] - p, axis=2)
        normal = np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0])
        low = np.linalg.norm(normal, axis=1) < tol*side.max(axis=1)
        if not low.any():
            break
        code = (F[:, [0, 1, 2]]*n + F[:, [1, 2, 0]]).ravel()                    # every side with its direction, as one number
        order = np.argsort(code)
        code, busy = code[order], set()

        def owner(i, j):
            """The triangle that has the side from i to j."""
            k = np.searchsorted(code, i*n + j)
            return order[k]//3 if k < len(code) and code[k] == i*n + j else None

        for t in np.flatnonzero(low).tolist():
            k = side[t].argmax()
            a, c, b = np.roll(F[t], -k).tolist()
            other = owner(c, a)
            if other is None or low[other] or busy & {t, other} or min(np.linalg.norm(X[b] - X[a]), np.linalg.norm(X[b] - X[c])) < tol:
                continue
            d = (set(F[other].tolist()) - {a, c}).pop()
            if d == b or owner(b, d) is not None or owner(d, b) is not None:
                continue
            new = np.array([(b, a, d), (c, b, d)])
            facing = np.cross(X[new[:, 1]] - X[new[:, 0]], X[new[:, 2]] - X[new[:, 0]]) @ normal[other]
            if (facing > 0).all():                                              # neither of the two may be turned over
                F[[t, other]], ref[t] = new, ref[other]
                busy |= {t, other}
        if not busy:
            break
    return X, F, ref


def split_long(X, F, ref, most):
    """Split triangles until no edge is longer than `most`. Nothing moves, and the pieces keep the mark (ref) of their triangle.

    In every round each triangle is cut through the middle of its longest edge, if that is too long for it or for the
    triangle on the other side. A corner that then sits in the middle of a neighbour's edge makes that one split as well."""
    X, F, ref = X.copy(), F.copy(), ref.copy()
    while True:
        ends = np.sort(np.stack([F[:, [0, 1]], F[:, [1, 2]], F[:, [2, 0]]], axis=1), axis=2)                      # (triangles, 3 edges, 2)
        length = np.linalg.norm(X[ends[..., 0]] - X[ends[..., 1]], axis=2)
        code = ends[..., 0]*len(X) + ends[..., 1]
        longest = code[np.arange(len(F)), length.argmax(axis=1)]
        cut = np.unique(longest[length.max(axis=1) > most])
        if len(cut) == 0:
            return X, np.ascontiguousarray(F), ref
        X, n = np.vstack([X, 0.5*(X[cut//len(X)] + X[cut % len(X)])]), len(X)
        for k in range(3):                                                     # a triangle can have up to three of these edges
            a, b, c = F[:, 0], F[:, 1], F[:, 2]
            code = np.minimum(a, b)*n + np.maximum(a, b)
            at = np.minimum(np.searchsorted(cut, code), len(cut) - 1)
            hit = (cut[at] == code) & (np.maximum(a, b) < n)
            middle = n + at[hit]
            new = np.stack([middle, b[hit], c[hit]], axis=1)
            F[hit, 1] = middle
            F, ref = np.vstack([F, new])[:, [1, 2, 0]], np.concatenate([ref, ref[hit]])


def even_out(X, F, ref, size, tol):
    """Replace the triangles by even ones with edges of about `size`, nowhere farther than
    `tol` from the smooth surface through the old ones. Sharp edges stay sharp, borders
    between differently marked triangles stay where they are, and the flat facets of a round
    hole become round. (MMG; Dapogny, Dobrzynski and Frey, 2014.)"""
    import mmgpy
    m = mmgpy.MmgMeshS()
    m.set_mesh_size(vertices=len(X), triangles=len(F))
    m.set_vertices(X)
    m.set_triangles(F.astype(np.int32), ref.astype(np.int64))
    m.remesh(hmin=0.3*size, hmax=1.5*size, hausd=tol, hgrad=1.3, verbose=-1)
    F, ref = m.get_triangles_with_refs()
    return np.asarray(m.get_vertices(), float), np.asarray(F).astype(np.int64), np.asarray(ref).astype(np.int64)


def fair(X, F, size):
    """Are these triangles fit for the verifier as they are: about the right size, and no needles? What make_part returns always is."""
    edge = np.linalg.norm(X[F] - X[np.roll(F, 1, axis=1)], axis=2)
    quality = 4*np.sqrt(3)*triangle_areas(X, F)/np.maximum((edge**2).sum(axis=1), 1e-300)                  # 1: all sides equal, 0: no area
    return edge.max() <= 2.2*size and np.median(edge) >= 0.3*size and np.quantile(quality, 0.001) >= 0.3


def even_and_fill(X, F, ref, size, as_it_is=False):
    """even_out, then fill the result with tets. Now and then moving the corners of triangles by
    a few hundredths of a millimetre makes the surface cross itself where it is strongly
    curved. TetGen notices, and a finer surface cures it. With `as_it_is` the given triangles come first.

    MMG makes no edges below 0.3 triangle sizes, but it leaves short ones between corners that it has to keep, such as the two
    ends of a tiny jog in a sharp edge. The needles there would get tens of thousands of tiny elements, so they are merged.

    The elements keep the triangles of the surface (keep=True). Where TetGen may add nodes, it puts them in the middle of flat triangles.
    In a hollow of 3 mm radius, those between two corners 1 mm apart are 0.04 mm off the smooth surface. The verifier, which
    takes that surface to go through all nodes, saw a dent at each, and the stress beside a dent rises with every finer mesh."""
    X, F, ref = without_flat(*merge_close(X, F, ref, 1e-5*size), 1e-5*size)
    for finer in (*([None] if as_it_is else []), 1.0, 0.8, 0.64, 0.5):
        off = FLAT*(finer or 1)*size                                               # how far the surface may move
        X2, F2, ref2 = even_out(X, F, ref, finer*size, tol=off) if finer else (X, F, ref)
        X2, F2, ref2 = without_flat(*merge_close(X2, F2, ref2, off, fold=False), 1e-3*size)
        try:
            return X2, F2, ref2, *fill_surface(X2, F2, size, ref2, keep=True)
        except MeshError as err:
            problem = err
    raise PartError(f"the finished surface could not be filled with elements ({problem}). A smaller mesh_size usually helps") from problem


# --------------------------------------------------------------------------- the checks
def wanted_gap(problem):
    """Narrower holes and gaps get closed. Without a value of its own: twice the wall."""
    man = problem.manufacturing
    return man.min_gap or (man.min_wall and 2*man.min_wall)


def check_surface(X, F, min_wall=None, own=None, min_gap=None):
    """Is this a printable solid? The questions a slicer or CAD import would trip over,
    after Phase 8's check_stl.py:

      watertight      every edge is shared by exactly two triangles, facing the same way
      bodies          separate solids (1 = in one piece), cavities: closed holes inside
      holes           openings that go all the way through
      degenerate      triangles without area
      thinnest_wall   mm, and where (see thin_walls), or None if nothing is a wall, or none is thinner than LOOK minimums
                      (without a minimum: than a tenth of the part, or 8 triangles)
      thin_share      share of the surface that belongs to walls below min_wall
      narrowest_gap   mm, and where: the tightest place in the air, such as a pinhole (see room), or None in the same way
      thin_places, narrow_places   points in walls below min_wall, and in gaps below min_gap

    `own` marks triangles on the surface of the design space (see beside). Walls and gaps with
    both sides there were drawn by the designer, not made by the optimizer. Such walls are
    reported as thinnest_cad_wall, and both are left out of the other numbers."""
    e = F[:, [0, 1, 1, 2, 2, 0]].reshape(-1, 2)
    code = e[:, 0]*(F.max() + 1) + e[:, 1]
    back = e[:, 1]*(F.max() + 1) + e[:, 0]
    watertight = len(np.unique(code)) == len(code) and bool(np.isin(code, back).all())
    (label, volume), area = shells(X, F), triangle_areas(X, F)
    out = dict(triangles=len(F), watertight=watertight, bodies=int((volume > 0).sum()), cavities=int((volume < 0).sum()),
               holes=genus(F, label) if watertight else None, degenerate=int((area < 1e-8).sum()), volume=float(volume.sum()),
               area=float(area.sum()), size=np.ptp(X, axis=0).tolist(), thinnest_wall=None, thinnest_at=None, thinnest_cad_wall=None,
               thin_share=None, narrowest_gap=None, narrowest_gap_at=None, thin_places=[], narrow_places=[])
    if not watertight:
        return out
    own = np.zeros(len(F), bool) if own is None else own
    way = straight_through(X, F)
    if min_wall:
        a, b, _ = thin_walls(X, F, min_wall, way)
        out["thin_share"] = float(area[a[~(own[a] & own[b])]].sum()/area.sum())
    out["thinnest_wall"], out["thinnest_at"], out["thinnest_cad_wall"], out["thin_places"] = _narrowest(X, F, own, way, min_wall)
    out["narrowest_gap"], out["narrowest_gap_at"], _, out["narrow_places"] = _narrowest(X, F, own, straight_through(X, F, air=True), min_gap or min_wall, air=True)
    return out


def beside(X, F, nodes, faces, tol):
    """Which triangles run along the surface of the design space (nodes, faces): at most `tol` mm
    away from it, and facing the same way."""
    return np.isfinite(along(X, F, nodes, faces, tol))


def along(X, F, nodes, faces, tol):
    """How far from the surface (nodes, faces) each triangle runs along it: inf if that is more than `tol` mm, or if it faces another way."""
    space = Patch(nodes[faces])
    far, _, which = space.closest(X[F].mean(axis=1), within=tol)
    return np.where(np.einsum("ij,ij->i", triangle_normals(X, F), space.normal[which]) > np.sqrt(0.5), far, np.inf)


def genus(F, label=None):
    """Number of openings that go through a closed surface, by Euler: V - E + F = 2 - 2 genus for
    each separate surface."""
    label = pieces(int(F.max()) + 1, F)[1] if label is None else label
    return int(sum(round(1 - (len(np.unique(f)) - 0.5*len(f))/2) for f in (F[label == k] for k in range(label.max() + 1))))


def _narrowest(X, F, own, way, start, air=False):
    """The thinnest wall (or gap) that the optimizer made, its place, the thinnest one in the
    geometry file, and all places below `start`. Looks for thicker and thicker ones until there
    is one, or until all are known to be thicker than LOOK times `start` (without `start`: than a tenth of
    the part, or 8 triangles). The work grows with the cube of `limit`."""
    edge = np.median(np.linalg.norm(X[F[:, 1]] - X[F[:, 0]], axis=1))
    cad, limit, most = None, start or 1.05*way.min(), LOOK*start if start else min(0.1*np.ptp(X, axis=0).max(), 8*edge)
    while limit <= most:
        a, b, t = thin_walls(X, F, limit, way, air)
        mine = own[a] & own[b]
        if mine.any() and cad is None:
            cad = float(t[mine].min())
        a, b, t = a[~mine], b[~mine], t[~mine]
        middle = 0.5*(X[F[a]] + X[F[b]]).mean(axis=1)
        if air and len(t):
            t = room(middle, X, F, 1.5*limit, t)
        if len(t) and t.min() < limit:
            return float(t.min()), middle[t.argmin()].tolist(), cad, middle.tolist() if t.min() < (start or 0) else []
        limit = min(1.4*limit, most) if limit < most and not own.all() else np.inf           # a ready-made part: no wall in it is the optimizer's
    return None, None, cad, []


def room(P, X, F, most, least=None):
    """Diameter of the widest ball of air that covers each of the points P, looking up to `most`.

    That is the usual measure of how wide a gap is at a point (local thickness; Hildebrand and
    Rueegsegger, 1997). It is not the distance between the two sides: where two rounded tips
    face each other, a wider ball covers the middle from the side, and powder gets out.

    A ball covers P if its centre c is no farther from P than its radius. So the answer is the
    largest 2 d(c) with d(c) >= |c - P|, d being the distance to the surface. It is searched on a
    grid of centres, then on two finer ones around the best.

    `least`, the distance between the sides, saves work when only the smallest answer matters:
    points in a ball that is already known to be wider than that get the ball's diameter."""
    space, g = Patch(X[F]), np.linspace(-1, 1, 11)
    G = np.stack(np.meshgrid(g, g, g, indexing="ij"), axis=-1).reshape(-1, 3)
    G = G[np.linalg.norm(G, axis=1) <= 1]
    out, smallest = np.zeros(len(P)), np.inf
    centres, radii = np.zeros((len(P), 3)), np.zeros(len(P))
    for n, i in enumerate(np.argsort(least) if least is not None else range(len(P))):
        if least is not None:
            covers = radii[:n]*(np.linalg.norm(centres[:n] - P[i], axis=1) <= radii[:n])
            if n and max(2*covers.max(), least[i]) >= smallest:
                out[i] = max(2*covers.max(), least[i])
                continue
        c, r, step = P[i], 0.0, 0.5*most
        for _ in range(3):
            at = c + step*G
            d, _, _ = space.closest(at)
            d = np.where(d >= np.linalg.norm(at - P[i], axis=1), d, 0)
            if d.max() > r:
                c, r = at[d.argmax()], d.max()
            step *= 0.25
        centres[n], radii[n], out[i] = c, r, min(2*r, most)
        smallest = min(smallest, out[i])
    return out


def hollows(X, F, P, r):
    """Radius in mm of the hollow at each of the points P on the surface, inf where it is flat or bulges out.

    Seen along its outward normal w, a smooth surface near a point is w = (a u^2 + 2 b u v + c v^2)/2 + d u + e v + f.
    The six numbers are fitted to the corners of the triangles within r mm. The larger eigenvalue of
    [[a, b], [b, c]] is how fast the surface turns upward in its sharpest direction: one over the radius.

    A circle of radius R rises faster than that parabola, by an eighth at 0.7 R. But w = s^2/(2R) holds on all of it
    if s is the straight distance from the point, not its projection. So u and v are stretched to that length."""
    mid, n, out = X[F].mean(axis=1), triangle_normals(X, F), np.full(len(P), np.inf)
    tree = cKDTree(mid)
    for k, i in enumerate(tree.query(P)[1]):
        near = np.array(tree.query_ball_point(mid[i], r))
        near = near[n[near] @ n[i] > 0.3]                                      # not the other side of a thin wall
        up = n[near[np.linalg.norm(mid[near] - mid[i], axis=1) < 0.5*r]].sum(axis=0)
        up /= np.linalg.norm(up)
        side = np.linalg.svd(up[None])[2][1:]                                  # two directions along the surface
        q = X[np.unique(F[near])] - mid[i]
        (u, v), w = side @ q.T, q @ up
        u, v = np.array([u, v])*np.linalg.norm(q, axis=1)/np.maximum(np.hypot(u, v), 1e-9)
        fit = np.linalg.lstsq(np.stack([u*u/2, u*v, v*v/2, u, v, np.ones(len(u))], axis=1), w, rcond=None)[0]
        bend = np.linalg.eigvalsh([[fit[0], fit[1]], [fit[1], fit[2]]])[-1]
        if len(u) >= 6 and bend > 0:
            out[k] = 1/bend
    return out


def straight_through(X, F, air=False):
    """Length of the way from every triangle straight into the material until it ends, or with
    `air` straight out until the next surface. Infinite where nothing comes."""
    solid, ok = _manifold(X, F, 0)
    n, c = triangle_normals(X, F)*(1 if air else -1), X[F].mean(axis=1)
    reach, skin = 1.1*np.linalg.norm(np.ptp(X, axis=0)), 1e-3
    out = np.full(len(F), np.inf)
    if "NoError" in ok:
        for i, (a, b) in enumerate(zip((c + skin*n).tolist(), (c + reach*n).tolist())):
            hit = solid.ray_cast(a, b)
            if hit:
                out[i] = skin + hit[0].distance*(reach - skin)
    return out


def thin_walls(X, F, upto, way=None, air=False):
    """Triangles on walls thinner than `upto`, the triangle facing each of them, and the
    thickness. With `air`, gaps narrower than `upto` instead.

    The thickness is measured as in surface.find_walls, by a ball that touches two surfaces
    facing each other. Two faces that meet at less than 45 degrees count as a wall, a thin one;
    blunter edges are edges. (find_walls draws the line at 60 degrees, so that edges near the
    line do not keep failing the check after they were treated.) If the ball touches the first
    triangle at p and the plane of the second one, which contains q, its radius is

        r = (q - p) . n_q / (1 - n_p . n_q)

    The ball counts if it touches the second triangle itself and fits into the material, so it
    is no wider than the way straight through. That way alone would not do: beside a sharp
    edge it is short although there is no wall.

    The points are those of the flat triangles, because these get printed. The normals are those
    of the smooth surface: on the round end of a wall, 2 degrees of error in a normal cost 1% of
    the thickness."""
    n, c = corner_normals(X, F).sum(axis=1), X[F].mean(axis=1)
    n /= np.maximum(np.linalg.norm(n, axis=1, keepdims=True), 1e-300)*(-1 if air else 1)
    way = straight_through(X, F, air) if way is None else way
    size = np.linalg.norm(X[F] - c[:, None], axis=2).max(axis=1)
    near = np.where(way < 1.6*upto)[0]                           # between faces up to 60 degrees apart, the way is at most 1.5 balls
    none = np.zeros(0, dtype=np.int64), np.zeros(0, dtype=np.int64), np.zeros(0)
    if not len(near):
        return none
    everything, found = cKDTree(c), []
    for part in np.array_split(near, len(near)//5000 + 1):
        m = cKDTree(c[part]).sparse_distance_matrix(everything, upto + size.max(), output_type="coo_matrix")
        i, j = part[m.row], m.col
        turn = np.einsum("ij,ij->i", n[i], n[j])
        i, j, turn = (q[turn < -np.sqrt(0.5)] for q in (i, j, turn))
        r = np.einsum("ij,ij->i", c[j] - c[i], n[j])/(1 - turn)
        on = (r > 0) & (2*r < upto) & (2*r < 1.02*way[i])
        i, j, r = i[on], j[on], r[on]
        touch = c[i] + r[:, None]*(n[j] - n[i])
        A, B, C = X[F[j]].transpose(1, 0, 2)
        full = np.einsum("ij,ij->i", np.cross(B - A, C - A), n[j])
        parts = [np.einsum("ij,ij->i", np.cross(v - u, touch - u), n[j])/full for u, v in ((A, B), (B, C), (C, A))]
        on = np.min(parts, axis=0) > -0.1
        found.append((i[on], j[on], 2*r[on]))
    i, j, t = (np.concatenate(q) for q in zip(*found))
    if not len(i):
        return none
    order = np.lexsort((t, i))
    i, j, t = i[order], j[order], t[order]
    first = np.r_[True, i[1:] != i[:-1]]                         # the thinnest one for each triangle
    return i[first], j[first], t[first]


# ------------------------------------------------------------------------------- files
_STL = np.dtype([("normal", "<f4", 3), ("corners", "<f4", (3, 3)), ("spare", "<u2")])


def write_stl(path, X, F):
    """Binary STL."""
    t = np.zeros(len(F), _STL)
    t["normal"], t["corners"] = triangle_normals(X, F), X[F]
    with open(path, "wb") as fh:
        fh.write(b"caldera part, units: mm".ljust(80) + np.uint32(len(F)).tobytes() + t.tobytes())


def read_stl(path):
    """Vertices and triangles of an STL file, with equal corners joined."""
    import pyvista as pv
    if not Path(path).exists():
        raise PartError(f"{path} does not exist")
    s = pv.read(str(path)).triangulate().clean(tolerance=0.0, absolute=True)
    return np.asarray(s.points, float), s.faces.reshape(-1, 4)[:, 1:].astype(np.int64)
