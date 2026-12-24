"""
Regions: "the bolts", "the pin", carried from the input to the finished part.

A region is a patch of surface. It is chosen once on the input mesh, by a named group or
by a shape (cylinder, plane, box, sphere). The optimizer then changes the part and the
part gets a new surface and a new mesh, so node numbers mean nothing any more. What does
survive is where the patch IS: interfaces are kept solid, so the finished part has the
same surface there. find_on() uses that. A triangle of the new surface belongs to the
region if it lies on the original patch and faces the same way.

The phase scripts did this with GE's bolt centres and pin radius typed into the code.
Here nothing about the part is known in advance, and any shape of patch works.
"""
from dataclasses import dataclass

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from scipy.spatial import cKDTree

from .loads import fit_cylinder, triangle_areas, triangle_normals

AXES = {"x": (1.0, 0, 0), "y": (0, 1.0, 0), "z": (0, 0, 1.0)}
COLOURS = {"red": "#ff0000", "green": "#00ff00", "blue": "#0000ff", "yellow": "#ffff00", "cyan": "#00ffff",
           "magenta": "#ff00ff", "white": "#ffffff", "black": "#000000", "orange": "#ff8000"}


class RegionError(ValueError):
    """A region is empty or badly described; the message says which and why."""


def direction(d):
    """"z", "-z" or [0, 0, 1] -> unit vector."""
    if isinstance(d, str):
        sign, name = (-1.0, d[1:]) if d.startswith("-") else (1.0, d.lstrip("+"))
        if name not in AXES:
            raise RegionError(f"unknown direction {d!r}: use x, y, z, -x, -y, -z or three numbers")
        return sign*np.array(AXES[name])
    v = np.asarray(d, float)
    if v.shape != (3,) or np.linalg.norm(v) == 0:
        raise RegionError(f"a direction needs three numbers that are not all zero, got {d!r}")
    return v/np.linalg.norm(v)


@dataclass
class Region:
    """A named patch of surface.

    faces    (k, 3) triangles of the mesh it was found on (outward normals)
    nodes    the nodes of that mesh in the region
    patch    (k, 3, 3) corner coordinates of the ORIGINAL triangles: where the region is
    """
    name: str
    faces: np.ndarray
    nodes: np.ndarray
    patch: np.ndarray

    def area(self, X):
        return float(triangle_areas(X, self.faces).sum()) if len(self.faces) else 0.0

    def pieces(self, X):
        """The middle of each connected piece of the surface: one for every bolt hole, for example. Shape (pieces, 3)."""
        node = np.unique(self.faces, return_inverse=True)[1].reshape(-1, 3)
        links = coo_matrix((np.ones(2*len(node)), (node[:, [0, 1]].ravel(), node[:, [1, 2]].ravel())), shape=(node.max() + 1,)*2)
        count, label = connected_components(links, directed=False)
        A = triangle_areas(X, self.faces)
        total = np.bincount(label[node[:, 0]], A, count)
        middle = X[self.faces].mean(axis=1)*A[:, None]
        at = np.stack([np.bincount(label[node[:, 0]], middle[:, i], count) for i in range(3)], axis=1)/total[:, None]
        return at[np.lexsort(np.round(at, 1).T[::-1])]


# ------------------------------------------------------------ distance to a patch
def closest_on_triangles(P, A, B, C):
    """Closest point to P[i] on triangle (A[i], B[i], C[i]). (Ericson, Real-Time
    Collision Detection, section 5.1.5.)"""
    ab, ac, ap = B - A, C - A, P - A
    d1, d2 = np.einsum("ij,ij->i", ab, ap), np.einsum("ij,ij->i", ac, ap)
    bp = P - B
    d3, d4 = np.einsum("ij,ij->i", ab, bp), np.einsum("ij,ij->i", ac, bp)
    cp = P - C
    d5, d6 = np.einsum("ij,ij->i", ab, cp), np.einsum("ij,ij->i", ac, cp)
    va, vb, vc = d3*d6 - d5*d4, d5*d2 - d1*d6, d1*d4 - d3*d2
    tiny = 1e-300
    denom = va + vb + vc
    v = vb/np.where(np.abs(denom) > tiny, denom, 1.0)
    w = vc/np.where(np.abs(denom) > tiny, denom, 1.0)
    Q = A + v[:, None]*ab + w[:, None]*ac                                  # inside the triangle
    edge = (va <= 0) & (d4 - d3 >= 0) & (d5 - d6 >= 0)                     # edge BC
    t = (d4 - d3)/np.maximum((d4 - d3) + (d5 - d6), tiny)
    Q = np.where(edge[:, None], B + t[:, None]*(C - B), Q)
    edge = (vb <= 0) & (d2 >= 0) & (d6 <= 0)                               # edge AC
    t = d2/np.maximum(d2 - d6, tiny)
    Q = np.where(edge[:, None], A + t[:, None]*ac, Q)
    edge = (vc <= 0) & (d1 >= 0) & (d3 <= 0)                               # edge AB
    t = d1/np.maximum(d1 - d3, tiny)
    Q = np.where(edge[:, None], A + t[:, None]*ab, Q)
    Q = np.where(((d6 >= 0) & (d5 <= d6))[:, None], C, Q)                  # corners
    Q = np.where(((d3 >= 0) & (d4 <= d3))[:, None], B, Q)
    Q = np.where(((d1 <= 0) & (d2 <= 0))[:, None], A, Q)
    return Q


class Patch:
    """Exact closest-point queries on a set of triangles.

    A KD-tree on the triangle centres suggests the k nearest triangles. No point of a
    triangle is farther from its centre than `reach`, so once the k-th centre is farther
    away than (best distance so far + reach), no triangle left out of the list can win and
    the answer is proven. Points where that fails get a longer list. (CAD programs mesh a
    hole with long thin triangles, where the nearest centre is often the wrong triangle.)"""

    def __init__(self, triangles):
        self.tri = np.asarray(triangles, float)
        self.centre = self.tri.mean(axis=1)
        self.reach = float(np.linalg.norm(self.tri - self.centre[:, None], axis=2).max())
        n = np.cross(self.tri[:, 1] - self.tri[:, 0], self.tri[:, 2] - self.tri[:, 0])
        self.normal = n/np.maximum(np.linalg.norm(n, axis=1, keepdims=True), 1e-300)
        self.tree = cKDTree(self.centre)

    def closest(self, P, within=np.inf):
        """Returns the distance (inf where farther than `within`), the closest point and
        the number of the triangle it is on."""
        P = np.asarray(P, float)
        dist = np.full(len(P), np.inf)
        point, which = P.copy(), np.zeros(len(P), dtype=np.int64)
        todo = np.arange(len(P))
        if np.isfinite(within):                        # most points are nowhere near: drop them
            near, _ = self.tree.query(P, distance_upper_bound=within + self.reach, workers=4)
            todo = todo[np.isfinite(near)]
        k, n = 8, len(self.tri)
        while len(todo):
            k = min(k, n)
            left = []
            for part in np.array_split(todo, len(todo)*k//2_000_000 + 1):
                far, idx = self.tree.query(P[part], k=k, workers=4)
                far, idx = far.reshape(len(part), k), idx.reshape(len(part), k)
                t = self.tri[idx.ravel()]
                Q = closest_on_triangles(np.repeat(P[part], k, axis=0), t[:, 0], t[:, 1], t[:, 2])
                d = np.linalg.norm(Q - np.repeat(P[part], k, axis=0), axis=1).reshape(len(part), k)
                best = d.argmin(axis=1)
                row = np.arange(len(part))
                dist[part], which[part] = d[row, best], idx[row, best]
                point[part] = Q.reshape(len(part), k, 3)[row, best]
                proven = far[:, -1] - self.reach >= np.minimum(dist[part], within)
                left.append(part[~proven])
            todo = np.concatenate(left) if k < n else []
            k *= 4
        dist[dist > within] = np.inf
        return dist, point, which


def find_on(region, nodes, faces, tol, max_angle=45.0):
    """The same region on a different mesh.

    Parameters
    ----------
    region : Region
        Found earlier on the input mesh; only its `patch` is used.
    nodes, faces : arrays
        The new mesh and its outer triangles (outward normals).
    tol : float
        How far, in mm, the new surface may lie from the original one.
    """
    patch = Patch(region.patch)
    centre = nodes[faces].mean(axis=1)
    d, _, which = patch.closest(centre, within=tol)
    same_way = np.einsum("ij,ij->i", triangle_normals(nodes, faces), patch.normal[which])
    hit = np.isfinite(d) & (same_way > np.cos(np.radians(max_angle)))
    found = faces[hit]
    old = 0.5*np.linalg.norm(np.cross(region.patch[:, 1] - region.patch[:, 0],
                                      region.patch[:, 2] - region.patch[:, 0]), axis=1).sum()
    new = triangle_areas(nodes, found).sum() if len(found) else 0.0
    if new < 0.7*old:
        raise RegionError(f"region {region.name!r}: only {new:.1f} of its {old:.1f} mm^2 can be found on "
                          "the finished part. Its surface was cut away or moved: keep more material "
                          "solid around it, or use a finer mesh.")
    return Region(region.name, found, np.unique(found), region.patch), new/old


# --------------------------------------------------------------------- choosing them
def find_cylinders(X, faces, axis, max_bend=50.0):
    """Every round patch whose axis is parallel to `axis`: [(centre, radius, face numbers)].

    Its triangles face roughly away from or toward the axis and turn only a little from one
    to the next, so: keep those, join neighbours that meet at less than `max_bend` degrees,
    and fit a cylinder to each connected patch. 50 degrees accepts a hole meshed with as
    few as 8 facets (45 degrees each) and rejects a hexagon (60)."""
    n = triangle_normals(X, faces)
    side = np.where(np.abs(n @ axis) < 0.35)[0]
    f = faces[side]
    edges = np.sort(np.concatenate([f[:, [0, 1]], f[:, [1, 2]], f[:, [2, 0]]]), axis=1)
    owner = np.tile(np.arange(len(f)), 3)
    order = np.lexsort((edges[:, 1], edges[:, 0]))
    same = (edges[order][1:] == edges[order][:-1]).all(axis=1)
    a, b = owner[order][:-1][same], owner[order][1:][same]
    smooth = np.einsum("ij,ij->i", n[side][a], n[side][b]) > np.cos(np.radians(max_bend))
    g = coo_matrix((np.ones(smooth.sum()), (a[smooth], b[smooth])), shape=(len(f), len(f)))
    count, label = connected_components(g, directed=False)
    found = []
    for k in range(count):
        member = side[label == k]
        turn = n[member] - n[member].mean(axis=0)
        if len(member) < 6 or np.abs(turn).max() < 0.05:              # a flat patch is not a cylinder
            continue
        fit_axis, centre, _ = fit_cylinder(X, faces[member])
        r = X[np.unique(faces[member])] - centre
        r = np.linalg.norm(r - np.outer(r @ fit_axis, fit_axis), axis=1)
        if abs(fit_axis @ axis) > 0.999 and np.ptp(r) < 0.05*r.max():
            found.append((centre - (centre @ axis)*axis, float(np.median(r)), member))
    return found


def as_written(v):
    """A selector the way it stands in a problem file, for messages."""
    if isinstance(v, dict):
        return "{" + ", ".join(f"{k}: {as_written(x)}" for k, x in v.items()) + "}"
    if isinstance(v, (list, tuple, np.ndarray)):
        return "[" + ", ".join(as_written(x) for x in v) + "]"
    return f"{round(float(v), 2) + 0.0:g}" if isinstance(v, (int, float, np.number)) else str(v)


def round_surfaces(X, faces, axis, radius, tol, near=None, most=8):
    """The holes and shafts along an axis in words, for whoever got a measure wrong: those that come closest to the
    wanted centre first, then those with the closest radius. What differs by less than `tol` is one hole in pieces."""
    k = int(np.argmax(np.abs(axis)))
    name = "xyz"[k] if abs(axis[k]) > 0.999 else as_written(axis)
    digits = min(2, max(0, int(np.ceil(-np.log10(tol)))))                          # good enough to be copied
    seen = []
    for c, r, _ in find_cylinders(X, faces, axis):
        if not any(np.linalg.norm(c - d) < tol and abs(r - q) < tol for d, q, *_ in seen):
            off = 0.0 if near is None else np.linalg.norm((c - near) - ((c - near) @ axis)*axis)
            seen.append((c, r, off, abs(r - radius)))
    seen.sort(key=lambda v: (round(v[2], digits), v[3]))
    where = lambda c: as_written(np.round(np.delete(c, k) if name in "xyz" else c, digits))    # as `centers` takes them
    words = [f"radius {as_written(round(r, digits))} at {where(c)}" for c, r, *_ in seen]
    more = f" and {len(words) - most} more" if len(words) > most else ""
    return f"Round surfaces along {name}: {', '.join(words[:most]) or 'none'}{more}"


def _select_shape(kind, spec, X, faces, tol):
    """Boolean mask over `faces` for one geometric selector."""
    tri = X[faces]
    centre, normal = tri.mean(axis=1), triangle_normals(X, faces)
    if kind == "cylinder":
        axis = direction(spec.get("axis", "z"))
        centres = spec.get("centers", [spec["center"]] if "center" in spec else None)
        lo, hi = spec.get("range", (-np.inf, np.inf))
        along = centre @ axis
        mask = np.zeros(len(faces), bool)
        fits = (np.abs(normal @ axis) < 0.5) & (along >= lo) & (along <= hi)
        part = f" between {lo:g} and {hi:g} along the axis" if "range" in spec else ""
        if centres is None:                             # only the radius is known: look for it
            for _, r, member in find_cylinders(X, faces, axis):
                mask[member] |= abs(r - spec["radius"]) < max(0.01*spec["radius"], tol)
            if not (mask & fits).any():
                raise RegionError(f"there is no round surface of radius {spec['radius']:g}{part}. "
                                  f"{round_surfaces(X, faces, axis, spec['radius'], tol)}")
        for given in centres or []:
            c = np.asarray(given, float)
            if c.shape == (2,):                         # two numbers: skip the axis coordinate
                c = np.insert(c, int(np.argmax(np.abs(axis))), 0.0)
            r = tri - c
            r = np.linalg.norm(r - (r @ axis)[..., None]*axis, axis=2)       # corner radii
            hit = (np.abs(r - spec["radius"]) < tol).all(axis=1)
            if not (hit & fits).any():
                raise RegionError(f"there is no round surface of radius {spec['radius']:g} around {as_written(given)}{part}. "
                                  f"{round_surfaces(X, faces, axis, spec['radius'], tol, c)}")
            mask |= hit
        return mask & fits
    if kind == "plane":
        n = direction(spec["normal"])
        offset = spec["offset"] if "offset" in spec else np.asarray(spec["point"], float) @ n
        return (np.abs(tri @ n - offset) < tol).all(axis=1) & (np.abs(normal @ n) > 0.9)
    if kind == "box":
        lo, hi = np.asarray(spec[0], float), np.asarray(spec[1], float)
        return ((tri >= lo - tol) & (tri <= hi + tol)).all(axis=(1, 2))
    if kind == "sphere":
        return (np.linalg.norm(tri - np.asarray(spec["center"], float), axis=2)
                <= spec["radius"] + tol).all(axis=1)
    raise RegionError(f"unknown selector {kind!r}: use group, color, cylinder, plane, box, sphere or all_of")


def select(name, spec, mesh, faces, tol=None):
    """Find a region on the input mesh.

    Parameters
    ----------
    spec : dict or list
        One selector, e.g. {"group": "pin"} or {"cylinder": {...}}; a list means "any of
        these"; {"all_of": [...]} means "inside all of these at once".
    faces : (k, 3) array
        The outer triangles of the mesh, from boundary_faces.
    tol : float, optional
        How far off the ideal shape a node may be. CAD meshes put nodes exactly on the
        surface, so the default is tiny: 1/2000 of the part's size.
    """
    X = mesh.nodes
    tol = np.ptp(X, axis=0).max()/2000 if tol is None else tol
    spans = f"The part spans {as_written(X.min(axis=0))} to {as_written(X.max(axis=0))} mm."

    def mask_of(s):
        """Which triangles does this selector mean? A list means any of its items, all_of all of them."""
        if isinstance(s, list):
            masks = [mask_of(k) for k in s]
            for k, m in zip(s, masks):
                if not m.any() and len(s) > 1:          # the others would hide that this one is wrong
                    raise RegionError(f"region {name!r}: nothing on the part's surface matches {as_written(k)}, one of its {len(s)} entries. {spans}")
            return np.logical_or.reduce(masks)
        if not isinstance(s, dict) or len(s) != 1:
            raise RegionError(f"region {name!r}: expected one selector such as cylinder: {{...}}, got {s!r}")
        (kind, arg), = s.items()
        if kind == "all_of":
            return np.logical_and.reduce([mask_of(k) for k in arg])
        if kind == "color":
            code = ("#{:02x}{:02x}{:02x}".format(*arg) if isinstance(arg, (list, tuple))
                    else COLOURS.get(str(arg).lower(), str(arg).lower()))
            if code not in mesh.face_groups:
                have = [k for k in mesh.face_groups if k.startswith("#")]
                names = [next((n for n, c in COLOURS.items() if c == k), k) for k in have]
                raise RegionError(f"region {name!r}: no face of the part has the color {arg!r}. "
                                  f"Colors in the file: {', '.join(names) or 'none'}")
            kind, arg = "group", code
        if kind == "group":
            if arg in mesh.face_groups:
                key = {tuple(f) for f in np.sort(mesh.face_groups[arg], axis=1).tolist()}
                return np.fromiter((tuple(f) in key for f in np.sort(faces, axis=1).tolist()),
                                   bool, len(faces))
            if arg in mesh.node_groups:
                inside = np.zeros(len(X), bool)
                inside[mesh.node_groups[arg]] = True
                return inside[faces].all(axis=1)
            have = sorted(k for k in set(mesh.face_groups) | set(mesh.node_groups) if not k.startswith("#"))
            raise RegionError(f"region {name!r}: the mesh has no surface group {arg!r}. It has: "
                              f"{', '.join(have) or 'none'}")
        try:
            return _select_shape(kind, arg, X, faces, tol)
        except KeyError as err:
            raise RegionError(f"region {name!r}: the {kind} selector needs {err}") from err
        except RegionError as err:
            raise RegionError(f"region {name!r}: {err}") from err

    found = faces[mask_of(spec)]
    if len(found) == 0:
        raise RegionError(f"region {name!r} is empty: nothing on the part's surface matches {as_written(spec)}. {spans}")
    return Region(name, found, np.unique(found), X[found])
