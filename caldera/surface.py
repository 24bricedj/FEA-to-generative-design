"""
From densities to a clean solid.

The optimizer's result is a cloud of densities on a coarse mesh. Here it becomes one
function f on a fine regular grid: the signed distance to the part's surface in mm,
negative inside the material. Steps that are awkward on triangles are short on f:

    grow by r             f - r
    the part in its space max(f, envelope)
    join two solids       min(f, g)
    close gaps            grow by r, then shrink by r

The order (design_field): density -> distance -> join the solid zones -> close pinholes
and gaps -> remove loose bits -> thicken thin walls -> smooth. Phase 8's rescore_smooth.py
worked on a 0/1 image of the solid instead, so its surface was never more accurate than a
grid cell. A distance keeps the surface where it is between the grid points.
"""
from dataclasses import dataclass, field, fields

import numpy as np
from scipy import ndimage
from scipy.spatial import cKDTree

from .mesh import boundary_faces
from .model import shape_distance
from .regions import Patch


class Field:
    """A function on a regular grid: values[i, j, k] at origin + h*(i, j, k)."""

    def __init__(self, values, origin, h):
        self.values, self.origin, self.h = values, np.asarray(origin, float), float(h)
        self._spline = None

    def points(self, mask):
        """Coordinates of the grid points in a mask."""
        return self.origin + self.h*np.argwhere(mask)

    def __call__(self, X):
        """The function between the grid points, by cubic splines (smooth, like Phase 8's
        SmoothSurface)."""
        if self._spline is None:
            self._spline = ndimage.spline_filter(self.values, order=3, output=np.float32)
        return ndimage.map_coordinates(self._spline, ((np.atleast_2d(X) - self.origin)/self.h).T, order=3,
                                       prefilter=False, mode="nearest", output=float)


# ------------------------------------------------------------------------- distances
def contour(values, h, origin=(0.0, 0.0, 0.0)):
    """Marching cubes: vertices and triangles of the surface values = 0, normals pointing
    out of the negative side. (Lewiner's version, whose surfaces never cross themselves.)"""
    from skimage.measure import marching_cubes
    v, f, n, _ = marching_cubes(np.asarray(values, np.float32), 0.0, method="lewiner", allow_degenerate=False,
                                gradient_direction="descent")
    return h*v.astype(float) + np.asarray(origin, float), f.astype(np.int64), n


def distance(values, h, band):
    """Turn any function that is zero on the surface and negative inside into the signed
    distance to that surface. Beyond `band` mm it is cut off at +-band.

    The surface is contoured, and each grid point looks up its nearest vertex. The vertices
    are half a cell apart, so the distance to the plane through the vertex is used instead of
    the distance to the vertex itself. (Fast marching was tried first: its error grows with
    the distance, to a quarter of a cell at 6 cells.)"""
    band = float(band)
    out = np.where(values < 0, -band, band)
    if (values < 0).all() or (values >= 0).all():
        return out                                          # all solid or all empty: no surface
    v, f, _ = contour(values, h)
    inside = values < 0
    flat = np.ones(values.shape, bool)                      # False next to the surface
    for k in range(3):
        change = np.moveaxis(inside, k, 0)[1:] != np.moveaxis(inside, k, 0)[:-1]
        np.moveaxis(flat, k, 0)[:-1][change] = False
    near = ndimage.distance_transform_edt(flat)*h < band + 2*h
    d = distance_to_samples(h*np.argwhere(near), v, vertex_normals(v, f), h)
    out[near] = np.clip(np.where(inside[near], -d, d), -band, band)
    return out


def distance_to_samples(P, S, normals, spacing):
    """Distance from points P to a surface known by samples S less than `spacing` apart, with
    normals. Off to the side of the nearest sample by more than the spacing means that the
    surface ends or bends there, and then the sideways part counts too."""
    far, i = cKDTree(S).query(P, workers=-1)
    up = np.einsum("ij,ij->i", P - S[i], normals[i])
    aside = np.sqrt(np.maximum(far**2 - up**2, 0))
    return np.hypot(up, np.maximum(aside - 0.75*spacing, 0))


def vertex_normals(X, faces):
    """Outward unit normal at every vertex: the mean of its triangles' normals, weighted by
    their area."""
    n = np.cross(X[faces[:, 1]] - X[faces[:, 0]], X[faces[:, 2]] - X[faces[:, 0]])
    out = np.stack([np.bincount(faces.ravel(), np.repeat(n[:, k], 3), len(X)) for k in range(3)], axis=1)
    return out/np.maximum(np.linalg.norm(out, axis=1, keepdims=True), 1e-30)


def surface_distance(P, X, faces):
    """Exact signed distance of points to a closed triangulated surface, negative inside."""
    import pyvista as pv
    surf = pv.PolyData(np.asarray(X, float), np.c_[np.full(len(faces), 3), faces].ravel())
    return np.asarray(pv.PolyData(np.asarray(P, float)).compute_implicit_distance(surf)["implicit_distance"])


# ------------------------------------------------------------------- pinholes and gaps
def close_gaps(phi, h, r):
    """Fill every hole and gap narrower than 2r, and give inside corners a fillet of
    radius r: grow the solid by r, then shrink it by r. What a ball of radius r can
    reach from outside comes back exactly; what it cannot reach stays filled.

    Growing and shrinking also shift the whole surface by a few hundredths of a cell, which
    adds up to grams on a large part. So the result only counts where it adds more than a
    tenth of a cell; everywhere else the surface is left alone."""
    band, m = r + 4*h, int(np.ceil(r/h)) + 3
    solid = np.pad(phi, m, mode="edge")                                    # room to grow
    grown = distance(distance(solid, h, band) - r, h, band)
    closed = distance(grown + r, h, band)[m:-m, m:-m, m:-m]
    return np.minimum(phi, closed + 0.1*h)


# ------------------------------------------------------------------------ thin walls
@dataclass
class Walls:
    """Places where two surfaces face each other through thin material."""
    side_a: np.ndarray            # a point on one surface
    side_b: np.ndarray            # a point on the surface facing it
    out_a: np.ndarray             # the directions out of the material there
    out_b: np.ndarray
    thickness: np.ndarray         # mm: diameter of the largest ball that fits in between

    @classmethod
    def none(cls):
        return cls(*(np.zeros((0, 3)) for _ in range(4)), np.zeros(0))

    def __len__(self):
        return len(self.thickness)

    def __getitem__(self, pick):
        return Walls(*(getattr(self, f.name)[pick] for f in fields(self)))

    @property
    def middle(self):
        """The centre of that ball: half a thickness inward from either side."""
        r = 0.5*self.thickness[:, None]
        return 0.5*(self.side_a - r*self.out_a + self.side_b - r*self.out_b)


def find_walls(phi, h, origin, t):
    """Every place where the material is less than t thick. phi must be a distance.

    Give each grid point inside the material a "foot": the nearest point of the surface.
    Step across the middle of a wall and the foot jumps to the other side. Step around a
    corner and it only slides along. So two neighbours whose feet face directions more than
    120 degrees apart straddle the middle of a wall or a rod, while the two faces of a
    square edge (90 degrees) do not count.

    A ball of radius r that touches both feet has its centre at foot - r out on either side.
    Setting the two equal gives r = |foot_b - foot_a| / |out_b - out_a|, which holds for flat
    walls (where the difference of the normals is 2) and for round rods."""
    inside = (phi < 0) & (phi > -(t/2 + h))
    if not inside.any() or (phi < 0).all():
        return Walls.none()
    v, f, _ = contour(phi, h)
    P = h*np.argwhere(inside)
    _, i = cKDTree(v).query(P, workers=-1)
    out = vertex_normals(v, f)[i]
    foot = P + np.einsum("ij,ij->i", v[i] - P, out)[:, None]*out
    number = np.full(phi.shape, -1)
    number[inside] = np.arange(len(P))
    found = []
    for k in range(3):
        a, b = np.moveaxis(number, k, 0)[:-1].ravel(), np.moveaxis(number, k, 0)[1:].ravel()
        pair = (a >= 0) & (b >= 0)
        a, b = a[pair], b[pair]
        facing = np.einsum("ij,ij->i", out[a], out[b]) < -0.5
        a, b = a[facing], b[facing]
        across = out[b] - out[a]
        size = np.linalg.norm(across, axis=1)
        r = np.einsum("ij,ij->i", foot[b] - foot[a], across)/size**2    # measured straight across
        found.append(Walls(foot[a] + origin, foot[b] + origin, out[a], out[b], 2*r))
    w = Walls(*(np.concatenate([getattr(q, f.name) for q in found]) for f in fields(Walls)))
    return w[w.thickness < t]


def thicken(phi, h, origin, t, envelope=None):
    """Bring every wall up to a thickness of t, and change nothing else.

    A ball of diameter t is added at the middle of each thin spot, so a wall of thickness w
    gains t - w. (Phase 10 grew thin walls by t/2 on both sides: a wall of 1.4 mm became
    3 mm.) Where one side of the wall is the surface of the design space itself, the ball
    touches that side from within and the wall grows inward.

    Returns the new field, and the walls that cannot be helped because both of their sides
    belong to the design space."""
    new, r = phi, t/2 + 0.1*h                               # balls a cell apart leave ripples; this covers them
    stuck = Walls.none()
    edge = None if envelope is None else Field(envelope, origin, h)
    for _ in range(4):
        walls = find_walls(new if envelope is None else np.maximum(new, envelope), h, origin, t)
        walls = walls[walls.thickness < t - 0.05*h]
        if edge is not None and len(walls):
            on_a, on_b = edge(walls.side_a) > -0.3*h, edge(walls.side_b) > -0.3*h
            stuck, free = walls[on_a & on_b], ~(on_a & on_b)
            walls, on_a, on_b = walls[free], on_a[free, None], on_b[free, None]
        else:
            on_a = on_b = np.zeros((len(walls), 1), bool)
        if not len(walls):
            break
        centre = np.where(on_a, walls.side_a - r*walls.out_a, np.where(on_b, walls.side_b - r*walls.out_b, walls.middle))
        near = (new > -r) & (new < r + 3*h)
        d, _ = cKDTree(centre).query(origin + h*np.argwhere(near), distance_upper_bound=r + 2*h, workers=-1)
        if new is phi:
            new = phi.copy()
        new[near] = np.minimum(new[near], d - r)
    return new, stuck


# ---------------------------------------------------------------- the whole chain
@dataclass
class DesignField:
    """A clean solid. The part is where `field` is negative, inside the design space."""
    field: Field
    inside: np.ndarray                 # mask: grid points inside the design space
    level: float                       # density on the surface
    notes: list = field(default_factory=list)
    volumes: dict = field(default_factory=dict)          # mm^3 after each step


def cell_size(mesh, min_wall=None, most=5e7):
    """Grid step: a quarter of an element, or of the thinnest wall if that is less, but never
    more than `most` grid points (memory)."""
    fine = min(mesh.size, min_wall or np.inf)/4
    return max(fine, float(np.prod(np.ptp(mesh.nodes, axis=0) + 6*mesh.size)/most)**(1/3))


def sample(mesh, nodal, masks, lo, shape, h):
    """Values at the grid points inside the mesh: the nodal field, and one 0/1 image per
    element mask. Returns field, inside, images."""
    import pyvista as pv
    g = pv.UnstructuredGrid({pv.CellType.TETRA: mesh.tets}, mesh.nodes)
    g.point_data["f"] = nodal
    for k, m in enumerate(masks):
        g.cell_data[f"m{k}"] = m.astype(np.uint8)
    s = pv.ImageData(dimensions=shape, spacing=(h,)*3, origin=lo).sample(g)
    image = lambda name: np.ascontiguousarray(np.asarray(s[name]).reshape(shape, order="F"))
    return image("f"), image("vtkValidPointMask") > 0, [image(f"m{k}") > 0 for k in range(len(masks))]


def spread_points(X, faces, spacing):
    """Points all over a triangulated surface, less than `spacing` apart, with normals."""
    tri = X[faces]
    normal = np.cross(tri[:, 1] - tri[:, 0], tri[:, 2] - tri[:, 0])
    normal /= np.maximum(np.linalg.norm(normal, axis=1, keepdims=True), 1e-300)
    n = np.ceil(np.linalg.norm(tri - np.roll(tri, 1, axis=1), axis=2).max(axis=1)/spacing).astype(int)
    P, N = [], []
    for k in np.unique(n):
        i, j = np.meshgrid(np.arange(k + 1), np.arange(k + 1), indexing="ij")
        w = np.stack([i, j, k - i - j], axis=-1)[i + j <= k]/k               # corners, edges and inside
        P.append(np.einsum("wc,tcx->twx", w, tri[n == k]).reshape(-1, 3))
        N.append(np.repeat(normal[n == k], len(w), axis=0))
    return np.vstack(P), np.vstack(N)


def zone_field(model, lo, shape, h, band, images):
    """Signed distance to the union of the solid zones, cut off at +-band."""
    out = np.full(shape, band)

    def lower(where, d):
        out[where] = np.minimum(out[where], np.clip(d, -band, band))

    for z in model.zones:
        if z.region:                                       # everything within a distance of a surface
            tri = model.regions[z.region].patch
            i = np.clip(np.floor((tri.min(axis=(0, 1)) - lo - z.thickness - band)/h).astype(int), 0, shape)
            j = np.clip(np.ceil((tri.max(axis=(0, 1)) - lo + z.thickness + band)/h).astype(int) + 1, 0, shape)
            block = tuple(slice(a, b) for a, b in zip(i, j))
            axes = [lo[k] + h*np.arange(i[k], j[k]) for k in range(3)]
            P = np.stack(np.meshgrid(*axes, indexing="ij"), axis=-1).reshape(-1, 3)
            d = Patch(tri).closest(P, within=z.thickness + band)[0] - z.thickness
            lower(block, d.reshape(out[block].shape))
        else:                                              # a shape or a mesh group, one slice at a time
            group = {name: distance(ndimage.gaussian_filter(0.5 - im.astype(float), 1.0), h, band) for name, im in images.items()}
            Y = np.stack(np.meshgrid(lo[1] + h*np.arange(shape[1]), lo[2] + h*np.arange(shape[2]), indexing="ij"), -1).reshape(-1, 2)
            for a in range(shape[0]):
                P = np.c_[np.full(len(Y), lo[0] + a*h), Y]
                d = shape_distance(z.selector, P, lambda name: group[name][a].ravel())
                lower((a,), d.reshape(shape[1:]))
    return out


def _groups(selector):
    """The mesh groups that a zone selector mentions."""
    if isinstance(selector, list):
        return set().union(*(_groups(s) for s in selector))
    (kind, a), = selector.items()
    return _groups(a) if kind == "all_of" else {a} if kind == "group" else set()


def design_field(model, design, h=None):
    """Turn an optimized density into one clean solid.

    Parameters
    ----------
    h : float, optional
        Grid step in mm; see cell_size.
    """
    mesh, man, notes = model.mesh, model.problem.manufacturing, []
    t, gap = man.min_wall, man.min_gap or (2*man.min_wall if man.min_wall else mesh.size)
    h = h or cell_size(mesh, t)
    if t and h > 0.4*t:
        notes.append(f"the part is large compared with min_wall = {t:g} mm: walls are found on a grid of {h:.2g} mm, so "
                     "they are only accurate to about that much")
    band = max(gap, t or 0)/2 + 4*h
    lo = mesh.nodes.min(axis=0) - 6*h
    shape = tuple(np.ceil((mesh.nodes.max(axis=0) + 6*h - lo)/h).astype(int) + 1)

    # Density on the grid. Beyond the design space, copy the nearest value inside: the surface
    # then runs straight out through the wall, and the exact wall cuts it later (part.py).
    names = sorted(set().union(*(_groups(z.selector) for z in model.zones if z.selector)))
    masks = [np.isin(np.arange(len(mesh.tets)), mesh.tet_groups[n]) for n in names]
    rho, inside, images = sample(mesh, design.nodal, masks, lo, shape, h)
    nearest = tuple(ndimage.distance_transform_edt(~inside, return_distances=False, return_indices=True))
    # The field is linear inside each element, so its contours have facets. A blur G of half
    # an element removes them, but it also flattens slim members. 2G - GG removes them just as
    # well and leaves a member 3 elements wide at its width.
    blur = lambda f: ndimage.gaussian_filter(f, 0.5*mesh.size/h)
    rho = blur(rho[nearest].astype(np.float32))
    rho = 2*rho - blur(rho)
    zone = zone_field(model, lo, shape, h, band, dict(zip(names, images)))

    # Phase 8's rule: the solid encloses the design's own volume, half-dense material included
    want = int(design.info["volume"]/model.V.sum()*inside.sum()) - int((inside & (zone < 0)).sum())
    free = rho[inside & (zone >= 0)]
    level = 0.75 if want <= 0 else 0.25 if want >= len(free) else float(np.partition(free, len(free) - want)[len(free) - want])
    if not 0.35 < level < 0.65:
        notes.append(f"the surface was drawn at a density of {np.clip(level, 0.25, 0.75):.2f} instead of about 0.5, because much of "
                     "the design is half-dense. The part may differ from what was optimized; trust the verified numbers")
    level = float(np.clip(level, 0.25, 0.75))
    phi = np.minimum(distance(level - rho, h, band), zone)
    del rho, free
    volumes = {"design": float(design.info["volume"])}

    def count(name):
        volumes[name] = float((inside & (phi < 0)).sum()/inside.sum()*model.V.sum())

    count("surface")
    phi = close_gaps(phi, h, gap/2)
    count("gaps closed")
    phi = _one_solid(phi, inside, nearest, h, notes)
    if t:
        S, N = spread_points(mesh.nodes, boundary_faces(mesh.tets)[0], 0.75*h)
        envelope = np.where(inside, -band, band)
        rim = inside & (ndimage.distance_transform_edt(inside)*h < band) | ~inside & (ndimage.distance_transform_edt(~inside)*h < band)
        d = distance_to_samples(lo + h*np.argwhere(rim), S, N, 0.75*h)
        envelope[rim] = np.clip(np.where(inside[rim], -d, d), -band, band)
        new, stuck = thicken(phi, h, lo, t, envelope)
        if new is not phi:
            phi = close_gaps(new, h, gap/2)                # rounds the creases beside the added material
            count("walls thickened")
        if len(stuck):
            at = np.round(stuck.middle[stuck.thickness.argmin()], 1).tolist()
            notes.append(f"the design space itself is only {stuck.thickness.min():.2f} mm thick near {at}, less than min_wall = "
                         f"{t:g} mm. Only a change of the geometry file can fix that")
    return DesignField(Field(phi, lo, h), inside, level, notes, volumes)


def _one_solid(phi, inside, nearest, h, notes):
    """Remove material that is not attached to the part, and fill closed cavities, which
    would trap powder."""
    part = inside & (phi < 0)
    label, n = ndimage.label(part)
    if n > 1:
        size = np.bincount(label.ravel())[1:]
        loose = part & (label != size.argmax() + 1)
        phi = np.where(loose[nearest], np.maximum(np.abs(phi), 0.01*h), phi)
        lost = loose.sum()*h**3
        if lost > 1.0:
            notes.append(f"removed {n - 1} loose bits of material ({lost:.0f} mm^3) that were not attached to the part")
    label, n = ndimage.label(~(inside & (phi < 0)))
    if n > 1:
        open_air = np.unique(np.r_[label[0, 0, 0], label[~inside]])
        cavity = (label > 0) & ~np.isin(label, open_air)
        if cavity.any():
            phi = np.where(cavity, -np.maximum(np.abs(phi), 0.01*h), phi)
            notes.append(f"filled closed cavities ({cavity.sum()*h**3:.0f} mm^3): powder could not get out of them")
    return phi
