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
and gaps -> remove loose bits -> thicken thin walls -> smooth the kinks. Phase 8's rescore_smooth.py
worked on a 0/1 image of the solid instead, so its surface was never more accurate than a
grid cell. A distance keeps the surface where it is between the grid points.
"""
from dataclasses import dataclass, field, fields, replace

import numpy as np
from scipy import ndimage
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from scipy.spatial import cKDTree

from .mesh import boundary_faces
from .model import shape_distance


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
    near = near_change(inside, band/h + 2)
    d = distance_to_samples(h*np.argwhere(near), v, vertex_normals(v, f), h)
    out[near] = np.clip(np.where(inside[near], -d, d), -band, band)
    return out


def near_change(inside, cells):
    """Mask of the grid points within `cells` steps of a place where the mask `inside`
    changes, plus a few more. Working on blocks of 4 x 4 x 4 points makes this many times
    faster than an exact distance, and it only has to say where to look."""
    b = 4
    shape = [-(-n//b) for n in inside.shape]
    padded = np.pad(inside, [(0, b*m - n) for m, n in zip(shape, inside.shape)], mode="edge")
    blocks = padded.reshape(shape[0], b, shape[1], b, shape[2], b)
    some, every = blocks.any(axis=(1, 3, 5)), blocks.all(axis=(1, 3, 5))
    wide = lambda m, n: ndimage.maximum_filter(m, size=2*n + 1)
    mixed = wide(some, 1) & wide(~every, 1)                 # the change may lie between two blocks
    near = wide(mixed, int(np.ceil(cells/b)))
    for k in range(3):
        near = np.repeat(near, b, axis=k)
    return near[tuple(slice(n) for n in inside.shape)]


def widen(mask, cells):
    """The mask and everything within `cells` steps of it."""
    return mask | near_change(mask, cells)


def mark(P, origin, h, shape):
    """Mask of the grid points nearest to the points P."""
    out = np.zeros(shape, bool)
    out[tuple(np.clip(np.round((P - origin)/h).astype(int), 0, np.array(shape) - 1).T)] = True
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


@dataclass
class Repair:
    """More material at single places of a layout that stays as it is otherwise (pipeline.repair finds them)."""
    places: np.ndarray            # (k, 3) points on the surface
    radius: np.ndarray            # (k,) mm: the hollow there is filled until it is this round. 0: it is left alone
    added: np.ndarray             # (k,) mm by which the surface moves outward there
    reach: tuple                  # mm from a place: all of it up to the first, nothing beyond the second


def reinforce(phi, h, origin, repair, least):
    """Give the hollows at single places a larger radius, and the walls at others more thickness.

    The stress in a hollow depends on its radius more than on anything else nearby. Closing with a ball of
    radius R (close_gaps) fills it until that ball fits. Doing that everywhere costs weight in every corner of
    a part: 24 g of 407 on a suspension upright with five hot places. Around the places alone it cost 1 g.

    Both changes fade out over some distance, because a step would be the next notch. That can still leave
    hollows sharper than all others: where a filling ends inside a hole it comes to a point, and a wall that moves
    outward takes away from the radius beside it. (A small plate went from 14 to 36 MPa at such a point.) So
    in the end every hollow gets the radius that they all had before, `least`."""
    lo, shape, first = np.asarray(origin), phi.shape, phi
    near, far = repair.reach

    def around(chosen, most):
        """most[k] at the place k, 0 far from all of them, and smooth in between."""
        out, cells = np.zeros(shape, np.float32), int(far/h) + 1
        for x, top in zip(repair.places[chosen], most):
            at = np.round((x - lo)/h).astype(int)
            box = tuple(slice(min(max(a - cells, 0), n), max(min(a + cells + 1, n), 0)) for a, n in zip(at, shape))
            sides = np.meshgrid(*((lo[k] + h*np.arange(q.start, q.stop) - x[k])**2 for k, q in enumerate(box)), indexing="ij", sparse=True)
            t = np.clip((far - np.sqrt(sum(sides)))/(far - near), 0, 1)
            out[box] = np.maximum(out[box], top*t*t*(3 - 2*t))                   # no kink at either end
        return out

    thick = repair.added > 0
    if thick.any():
        phi = phi - around(thick, repair.added[thick])
    out = phi.copy()
    steps = np.where(repair.radius > 0, np.ceil(4*np.log2(np.maximum(repair.radius, 1e-3))), -np.inf)          # a fourth of an octave each
    for step in np.unique(steps[np.isfinite(steps)]):
        r, share = 2**(step/4), around(steps == step, np.ones((steps == step).sum()))
        for box, core, mine in boxes_around(share > 0, int(np.ceil(2*r/h)) + 5):
            filled = close_gaps(phi[box], h, r)[core] - phi[box][core]           # never above 0
            out[box][core] = np.where(mine, np.minimum(out[box][core], phi[box][core] + share[box][core]*filled), out[box][core])
    return locally(lambda f: close_gaps(f, h, least), out, out < first - 0.05*h, int(np.ceil(2*least/h)) + 5)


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

    @property
    def wedge(self):
        """Are the two sides at least 15 degrees from parallel?"""
        return np.einsum("ij,ij->i", self.out_a, self.out_b) > -np.cos(np.radians(15))


def find_walls(phi, h, origin, t, look=None):
    """Every place where the material is less than t thick. phi must be a distance. `look`, a mask
    of grid points, limits the search.

    Give each grid point inside the material a "foot": the nearest point of the surface.
    Step across the middle of a wall and the foot jumps to the other side. Step around a
    corner and it only slides along. So two neighbours whose feet face directions more than
    120 degrees apart straddle the middle of a wall or a rod, while the two faces of a
    square edge (90 degrees) do not count.

    A ball of radius r that touches both feet has its centre at foot - r out on either side.
    Setting the two equal gives r = |foot_b - foot_a| / |out_b - out_a|, which holds for flat
    walls (where the difference of the normals is 2) and for round rods."""
    if look is not None:
        found = [Walls.none()]
        for box, core, mine in boxes_around(look, int(np.ceil(t/h)) + 3):
            corner = np.array([q.start for q in box])
            w = find_walls(phi[box], h, origin + h*corner, t)
            at = np.round((w.middle - origin)/h).astype(int) - corner - [q.start for q in core]
            ok = ((at >= 0) & (at < mine.shape)).all(axis=1)
            ok[ok] = mine[tuple(at[ok].T)]
            found.append(w[ok])
        return Walls(*(np.concatenate([getattr(q, f.name) for q in found]) for f in fields(Walls)))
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


def thicken(phi, h, origin, t, envelope=None, look=None, only=None, ends=0.0):
    """Bring every wall up to a thickness of t, and change nothing else.

    A ball of diameter t is added at the middle of each thin spot, so a wall of thickness w
    gains t - w. (Phase 10 grew thin walls by t/2 on both sides: a wall of 1.4 mm became
    3 mm.) Where one side of the wall is the surface of the design space itself, the wall can
    only grow inward: the ball touches that side from within. It is also drawn out into a
    capsule that goes straight through the design space's surface. The part gets cut off
    there, and so its edge comes out square instead of feathered. A wall that ends at the
    design space's surface runs on through it for the same reason (see run_on).

    ends : mm by which the round end of a wedge is made thicker than t. One triangle of the
    finished part spans up to 40 degrees of it, and cuts off more there than on a flat wall.

    `look` limits the search, as in find_walls. The next passes follow the changes, also out of
    that area, unless the mask `only` forbids it. Returns the new field, and the walls that
    cannot be helped because both of their sides belong to the design space."""
    new, stuck = phi, Walls.none()
    edge = None if envelope is None else Field(envelope, origin, h)
    for turn in range(4):
        walls = find_walls(new if envelope is None else np.maximum(new, envelope), h, origin, t + ends, look)
        walls = walls[walls.thickness < t + ends*walls.wedge - 0.05*h]
        if edge is not None and len(walls):
            on_a, on_b = edge(walls.side_a) > -0.3*h, edge(walls.side_b) > -0.3*h
            stuck, free = walls[on_a & on_b & (walls.thickness < t - 0.05*h)] if turn == 0 else stuck, ~(on_a & on_b)
            walls, on_a, on_b = walls[free], on_a[free, None], on_b[free, None]
        else:
            on_a = on_b = np.zeros((len(walls), 1), bool)
        if not len(walls):
            break
        r = (t + ends*walls.wedge[:, None])/2 + 0.1*h       # balls a cell apart leave ripples; the 0.1 h covers them
        centre = np.where(on_a, walls.side_a - r*walls.out_a, np.where(on_b, walls.side_b - r*walls.out_b, walls.middle))
        one_sided, through = (on_a | on_b)[:, 0], np.where(on_a, walls.out_a, walls.out_b)
        most = r.max()
        if edge is not None:
            beyond, of = run_on(edge, centre, walls.out_a - walls.out_b, np.where(one_sided[:, None], through, 0), most, h)
            centre, r, one_sided, through = (np.concatenate([q, w]) for q, w in ((centre, beyond), (r, r[of]), (one_sided, one_sided[of]), (through, through[of])))
        steps = np.arange(h, 2*most + 3*h, h)
        centre = np.concatenate([centre] + [centre[one_sided] + s*through[one_sided] for s in steps])
        r = np.concatenate([r] + [r[one_sided]]*len(steps))[:, 0]
        at = mark(centre, origin, h, phi.shape)
        near = widen(at, most/h + 2) & (new > -most) & (new < most + 3*h)
        P = origin + h*np.argwhere(near)
        if new is phi:
            new = phi.copy()
        for size in np.unique(r):
            d, _ = cKDTree(centre[r == size]).query(P, distance_upper_bound=size + 2*h, workers=-1)
            new[near] = np.minimum(new[near], d - size)
        look = widen(at, 2*t/h)                       # the next turn checks what this one did
        look = look if only is None else look & only
    return new, stuck


def run_on(edge, centre, across, own, r, h):
    """Where the surface of the design space cuts through a wall, let the wall run on beyond it.

    The middle of a wall can only be found down to half its thickness from the cut. Closer to it,
    the cut face is nearer than either side. Without more balls the wall would end in a round
    tip there, 0.2 mm thinner than asked for. They follow the middle of the wall, straight out of
    the design space, until they are 2 grid steps outside.

    edge : signed distance to the surface of the design space. centre, across : middle of the wall
    at each spot, and the direction from one side of it to the other. own : the direction out of
    the design space where the wall lies on its surface, else 0. That face does not cut the wall.
    Returns the additional centres and the spot that each one belongs to."""
    depth = -edge(centre)
    near = np.where(depth < r + h)[0]
    c, n = centre[near], across[near]/np.linalg.norm(across[near], axis=1, keepdims=True)
    out = np.stack([edge(c + e) - edge(c - e) for e in 0.5*h*np.eye(3)], axis=1)/h
    other = np.einsum("ij,ij->i", out, own[near]) < np.sqrt(0.5)
    out -= np.einsum("ij,ij->i", out, n)[:, None]*n                       # stay in the middle of the wall
    slope = np.linalg.norm(out, axis=1)                                   # how fast that leads out: 1 = straight
    cut = other & (slope > 0.5)                                           # else the wall runs along the surface, not through it
    near, c, out, slope = near[cut], c[cut], out[cut]/slope[cut, None], slope[cut]
    s = h*np.arange(1, int(np.ceil(2*(r + 3*h)/h)) + 1)
    use = s < ((depth[near] + 2*h)/slope)[:, None] + h
    return (c[:, None] + s[None, :, None]*out[:, None])[use], np.repeat(near, use.sum(axis=1))


def boxes_around(where, margin):
    """The marked grid points, one connected group at a time, each in a box with `margin` grid
    points to spare on every side. Yields (box, core, mine): slices of the box, slices of the
    group's own extent inside the box, and the mask of its points there."""
    label, _ = ndimage.label(where)
    for k, own in enumerate(ndimage.find_objects(label)):
        box = tuple(slice(max(q.start - margin, 0), min(q.stop + margin, n)) for q, n in zip(own, where.shape))
        yield box, tuple(slice(q.start - b.start, q.stop - b.start) for q, b in zip(own, box)), label[own] == k + 1


def locally(change, phi, where, margin):
    """change(phi), worked out only near the marked grid points. `margin` is how many grid steps
    away a marked point can have an effect."""
    out = phi.copy()
    for box, core, mine in boxes_around(widen(where, margin), margin):
        out[box][core][mine] = change(phi[box])[core][mine]
    return out


def clean(phi, h, origin, t, gap, envelope=None, ends=0.0):
    """Bring walls up to t and close gaps narrower than `gap`, until both rules hold.

    One can undo the other: thicker walls make new narrow gaps beside them, and closing a gap
    between two pockets can leave a thin web there. Each round only adds material, so this
    ends: after 1 or 2 rounds on the GE bracket, after about 10 on random blobs. Returns the
    new field and the walls that cannot be helped (see thicken, also for `ends`)."""
    look = stuck = None
    for _ in range(20):
        new, cannot = thicken(phi, h, origin, t, envelope, look, ends=ends)
        stuck = cannot if stuck is None else stuck
        added = new < phi - 0.05*h
        if not added.any():
            break
        phi = locally(lambda f: close_gaps(f, h, gap/2), new, added, int(np.ceil(gap/h)) + 5)
        look = widen(added, (gap + 2*t)/h)
    return phi, stuck


def trim(phi, h, origin, t, stuck, envelope, zone):
    """Cut off the feather edges that cannot be thickened because the design space comes to a
    point there. `stuck` are the walls that thicken gave up on.

    Every point near such an edge takes the thickness of the wall it belongs to, that of the
    nearest places on the wall's middle surface. Where it is less than t, the point goes. The
    cut runs straight through the wall and leaves a blunt end of width t. Only wedges are cut,
    where the two sides are at least 15 degrees apart: a thin plate in the geometry file is the
    designer's business. So is a web between two bores. It is thinnest in its middle, and cutting it
    would open a hole that nobody drew, whereas the thickness of an edge goes down to nothing.
    Solid zones stay whole."""
    wedge = stuck[stuck.wedge]
    if len(wedge):                                           # groups of neighbours, and how thin each group gets
        i, j = cKDTree(wedge.middle).query_pairs(3*h, output_type="ndarray").T
        _, group = connected_components(coo_matrix((np.ones(len(i)), (i, j)), shape=(len(wedge), len(wedge))), directed=False)
        least = np.full(group.max() + 1, np.inf)
        np.minimum.at(least, group, wedge.thickness)
        wedge = wedge[least[group] < 0.5*t]
    if not len(wedge):
        return phi
    near = widen(mark(wedge.middle, origin, h, phi.shape), t/h + 2)
    walls = find_walls(np.maximum(phi, envelope), h, origin, 2*t, widen(near, t/h))
    if not len(walls):
        return phi
    d, i = cKDTree(walls.middle).query(origin + h*np.argwhere(near), k=np.arange(1, min(12, len(walls)) + 1), workers=-1)
    share = 1/(d + 0.5*h)
    missing = t - 0.15*h - (share*walls.thickness[i]).sum(axis=1)/share.sum(axis=1)       # thicken leaves up to 0.05 h undone
    missing[d[:, 0] > t/2 + 4*h] = -t                        # too far from any thin wall to be part of one
    new = phi.copy()
    new[near] = np.minimum(np.maximum(phi[near], missing), zone[near])
    return new


def smooth(f, cells):
    """Remove wiggles shorter than about `cells` grid steps. A plain blur G also shrinks everything
    that is convex. 2 G - G G removes the same wiggles and leaves a rod at its thickness."""
    blur = lambda q: ndimage.gaussian_filter(q, cells)
    f = blur(f)
    return 2*f - blur(f)


def smooth_where(phi, changed, cells=1.5):
    """Smooth the field, but only around the marked grid points, fading out over a few steps.

    A fillet from close_gaps is a little bumpy, because the grid cuts off the bottom of the valley that the ball rolls
    in. With 1 cell its sharpest places kept 2/3 of the radius asked for, with 1.5 cells 5/6 or more."""
    share = np.clip(2*ndimage.gaussian_filter(ndimage.binary_dilation(changed, iterations=3).astype(np.float32), 1.5), 0, 1)
    return locally(lambda f: smooth(f, cells), phi, share > 0.01, int(np.ceil(6*cells)))*share + phi*(1 - share)


# ---------------------------------------------------------------- the whole chain
@dataclass
class DesignField:
    """A clean solid. The part is where `field` is negative, inside the design space."""
    field: Field
    inside: np.ndarray                 # mask: grid points inside the design space
    level: float                       # density on the surface
    wall: float = None                 # walls and gaps were brought up to this many mm
    gap: float = None
    envelope: np.ndarray = None        # signed distance to the surface of the design space
    notes: list = field(default_factory=list)
    volumes: dict = field(default_factory=dict)          # mm^3 after each step
    ends: float = 0.0                  # mm more than `wall` at the round end of a wedge (see thicken)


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
            S, N = spread_points(tri.reshape(-1, 3), np.arange(3*len(tri)).reshape(-1, 3), 0.3*h)
            close = widen(mark(S, lo, h, shape), (z.thickness + band)/h + 1)
            lower(close, distance_to_samples(lo + h*np.argwhere(close), S, N, 0.3*h) - z.thickness)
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


def design_field(model, design, h=None, spare=0.0, skin=None):
    """Turn an optimized density into one clean solid, and add its repairs, if it has any.

    Parameters
    ----------
    h : float, optional
        Grid step in mm; see cell_size.
    spare : float
        mm added to min_wall and min_gap, for what the triangles of the finished part cut off.
    skin : (nodes, triangles), optional
        The surface of the design space, if there is a better one than that of the mesh.
    """
    mesh, man, notes = model.mesh, model.problem.manufacturing, []
    t, gap = man.min_wall, man.min_gap or (2*man.min_wall if man.min_wall else mesh.size)
    h = h or cell_size(mesh, t)
    if t and h > 0.4*t:
        notes.append(f"the part is large compared with min_wall = {t:g} mm: walls are found on a grid of {h:.2g} mm, so "
                     "they are only accurate to about that much")
    wall = t and t + spare
    band = max(gap, wall or 0)/2 + 4*h
    lo = mesh.nodes.min(axis=0) - 6*h
    shape = tuple(np.ceil((mesh.nodes.max(axis=0) + 6*h - lo)/h).astype(int) + 1)

    # Density on the grid. Beyond the design space, copy the nearest value inside: the surface
    # then runs straight out through the wall, and the exact wall cuts it later (part.py).
    names = sorted(set().union(*(_groups(z.selector) for z in model.zones if z.selector)))
    masks = [np.isin(np.arange(len(mesh.tets)), mesh.tet_groups[n]) for n in names]
    rho, inside, images = sample(mesh, design.nodal, masks, lo, shape, h)
    nearest = tuple(ndimage.distance_transform_edt(~inside, return_distances=False, return_indices=True))
    # the field is linear inside each element, so its contours have facets: smooth them away
    rho = smooth(rho[nearest].astype(np.float32), 0.5*mesh.size/h)
    zone = zone_field(model, lo, shape, h, band, dict(zip(names, images)))

    # Phase 8's rule: the solid encloses the design's own volume, half-dense material included
    want = int(design.info["volume"]/model.V.sum()*inside.sum()) - int((inside & (zone < 0)).sum())
    free = rho[inside & (zone >= 0)]
    level = 0.75 if want <= 0 else 0.25 if want >= len(free) else float(np.partition(free, len(free) - want)[len(free) - want])
    if not 0.35 < level < 0.65:
        notes.append(f"the surface was drawn at a density of {np.clip(level, 0.25, 0.75):.2f} instead of about 0.5, because much of "
                     "the design is half-dense. The part may differ from what was optimized; trust the verified numbers")
    level = float(np.clip(level, 0.25, 0.75))
    first = distance(level - rho, h, band)            # smooth everywhere: whatever changes from here on may leave a kink
    phi = np.minimum(first, zone)
    del rho, free
    volumes = {"design": float(design.info["volume"])}

    def count(name):
        volumes[name] = float((inside & (phi < 0)).sum()/inside.sum()*model.V.sum())

    count("surface")
    gap += spare                                      # the triangles also cut the corners inside a gap
    phi = close_gaps(phi, h, gap/2)
    count("gaps closed")
    for repair in design.repairs:                     # one after the other: the second was measured on what the first had made
        phi = reinforce(phi, h, lo, repair, gap/2)
    if design.repairs:
        count("hot places")
    phi = _one_solid(phi, inside, nearest, h, zone, notes)
    envelope = None
    if t:
        S, N = spread_points(*(skin or (mesh.nodes, boundary_faces(mesh.tets)[0])), 0.75*h)
        envelope = np.where(inside, -band, band)
        rim = near_change(inside, band/h)
        d = distance_to_samples(lo + h*np.argwhere(rim), S, N, 0.75*h)
        envelope[rim] = np.clip(np.where(inside[rim], -d, d), -band, band)
        phi, stuck = clean(phi, h, lo, wall, gap, envelope, ends=spare)
        count("walls thickened")
        if len(stuck):
            phi = trim(phi, h, lo, wall, stuck, envelope, zone)
            count("feather edges cut")
            facing = np.einsum("ij,ij->i", stuck.out_a, stuck.out_b) < -np.sqrt(0.5)          # blunter edges are edges (part.thin_walls)
            stuck = stuck[facing & (stuck.thickness < 0.95*t) & (Field(phi, lo, h)(stuck.middle) < 0)]
        if len(stuck):
            at = np.round(stuck.middle[stuck.thickness.argmin()], 1).tolist()
            notes.append(f"the design space itself is only {stuck.thickness.min():.2f} mm thick near {at}, less than min_wall = "
                         f"{t:g} mm. Only a change of the geometry file can fix that")
    # Where one of these steps begins or ends it leaves a small kink, and a kink is a notch. So is the seam where a solid
    # zone comes out of the surface. If they meet at less than 25 degrees, close_gaps finds nothing worth filling there
    phi = np.minimum(smooth_where(phi, np.abs(phi - first) > 0.05*h), zone)
    return DesignField(Field(phi, lo, h), inside, level, wall, gap, envelope, notes, volumes, ends=spare)


def touch_up(shape, thin, narrow, more):
    """A little more material where the finished surface turned out thinner than asked for (at the
    points `thin`), or a gap in it narrower (`narrow`). The rest stays as it is.

    more : mm by which walls and gaps are made wider there than in the first attempt."""
    f = shape.field
    phi, h = f.values, f.h

    def look(P, r):
        """The grid points within r of the points P."""
        near = widen(mark(np.asarray(P), f.origin, h, phi.shape), r/h)
        near[near] = cKDTree(P).query(f.origin + h*np.argwhere(near), distance_upper_bound=r)[0] <= r
        return near

    if len(thin):
        here = look(thin, shape.wall)
        phi, _ = thicken(phi, h, f.origin, shape.wall + more, shape.envelope, here, only=here, ends=shape.ends)
    if len(narrow):
        gap = shape.gap + more
        phi = locally(lambda q: close_gaps(q, h, gap/2), phi, look(narrow, gap), int(np.ceil(gap/h)) + 5)
    phi = np.minimum(smooth_where(phi, phi < f.values - 0.05*h), f.values)
    return replace(shape, field=Field(phi, f.origin, h))


def _one_solid(phi, inside, nearest, h, zone, notes):
    """Remove material that is not attached to the part, and fill closed cavities, which
    would trap powder. A piece that holds a solid zone is never loose: if there are two of
    those, the design fell apart, and part.py says so."""
    part = inside & (phi < 0)
    label, n = ndimage.label(part)
    if n > 1:
        size = np.bincount(label.ravel(), minlength=n + 1)
        needed = np.bincount(label[part & (zone < 0)], minlength=n + 1) > 0
        needed[size[1:].argmax() + 1] = needed[0] = True
        loose = ~needed[label]
        phi = np.where(loose[nearest], np.maximum(np.abs(phi), 0.01*h), phi)
        lost = loose.sum()*h**3
        if lost > 1.0:
            notes.append(f"removed {(~needed).sum()} loose bits of material ({lost:.0f} mm^3) that were not attached to the part")
    label, n = ndimage.label(~(inside & (phi < 0)))
    if n > 1:
        open_air = np.unique(np.r_[label[0, 0, 0], label[~inside]])
        cavity = (label > 0) & ~np.isin(label, open_air)
        if cavity.any():
            phi = np.where(cavity, -np.maximum(np.abs(phi), 0.01*h), phi)
            notes.append(f"filled closed cavities ({cavity.sum()*h**3:.0f} mm^3): powder could not get out of them")
    return phi
