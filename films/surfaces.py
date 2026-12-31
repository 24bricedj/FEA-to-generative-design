"""
From a recording (caldera run --frames) to one closed surface per picture of a film.

The densities live on the nodes of the design mesh. The surface is where they pass a level, together with the outside of the design space.
Early steps are grey everywhere, so a fixed level of 0.5 would show a block that is suddenly gone. Here the level follows two rules:

    1. What is inside the surface weighs what the optimizer counts. So the grams in the picture belong to the shape in the picture.
    2. All zones that have to stay solid hang together. If they do not at the level of rule 1, the level goes down until they do, and the shape is then
       heavier than the number. `Shapes.heavier` says by how much.

Bits that touch no solid zone are left out. Between two steps the densities are blended, so there is one surface for every picture.
"""
import json
from pathlib import Path

import numpy as np
import pyvista as pv
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

from caldera.curved import Curved, split_faces
from caldera.element import add_midpoints
from caldera.geometry import load_geometry
from caldera.mesh import boundary_faces
from caldera.model import build_model, shape_distance
from caldera.problem import load_problem
from caldera.surface import distance_to_samples, spread_points
from caldera.verify import children


def part_inside(f, level):
    """The share of every tet where a linear function is at least `level`. f: (ne, 4), its values at the corners."""
    g = np.sort(f - level, axis=1)
    a, b, c, d = g.T
    with np.errstate(divide="ignore", invalid="ignore"):
        one = d**3/((d - a)*(d - b)*(d - c))                                     # only the highest corner is inside
        three = 1 - (-a)**3/((b - a)*(c - a)*(d - a))                            # only the lowest one is outside
        two = _two(a, b, c, d)
    return np.where(a >= 0, 1.0, np.where(d < 0, 0.0, np.where(b >= 0, three, np.where(c < 0, one, two))))


def _two(a, b, c, d):
    """Two corners inside: the volume above 0 is the difference of the two cut-off corners (divided differences of x^3)."""
    d = np.maximum(d, c + 1e-5*(c - a))                                          # with d = c both are infinite and their difference is not
    return d**3/((d - a)*(d - b)*(d - c)) + c**3/((c - a)*(c - b)*(c - d))


class Shapes:
    """The surfaces of the steps of one or more rounds, which share a mesh."""

    def __init__(self, *rounds, zone=None, fine=False):
        """zone: a function of points, how deep they lie inside the solid zones, in mm, negative outside. With it their edges are round. Without it they follow the elements.
        fine: split every tet into 8, with the new points of the outside on its round surface. Otherwise a small hole has six sides."""
        self.files = [f for r in rounds for f in sorted(Path(r).glob("step_*.npz"))]
        with np.load(Path(rounds[0])/"mesh.npz") as z:
            self.X, self.T, self.keep = z["nodes"], z["tets"], z["keep"]
        E = self.X[self.T]
        self.V = np.abs(np.einsum("ei,ei->e", np.cross(E[:, 1] - E[:, 0], E[:, 2] - E[:, 0]), E[:, 3] - E[:, 0]))/6
        with np.load(self.files[0]) as z:                                        # g/mm^3: in the files, every element is known
            self.density = float(z["mass"])/(z["density"].astype(float) @ self.V)
        self.ends = None
        if fine:
            self.keep, self.V = np.tile(self.keep, 8), None
            self._split()
            E = self.X[self.T]
            self.V = np.abs(np.einsum("ei,ei->e", np.cross(E[:, 1] - E[:, 0], E[:, 2] - E[:, 0]), E[:, 3] - E[:, 0]))/6
        self.must = np.unique(self.T[self.keep]) if zone is None else None
        self.edges = np.unique(np.sort(self.T[:, [[0, 1], [0, 2], [0, 3], [1, 2], [1, 3], [2, 3]]].reshape(-1, 2), axis=1), axis=0)
        self.grid = pv.UnstructuredGrid({pv.CellType.TETRA: self.T}, self.X)
        self.steps, self.lift = [], np.full(len(self.X), -np.inf)               # a node of a solid zone counts as inside by this much, whatever its density
        if zone is None:
            self.lift[self.must] = EDGE
        else:
            deep = zone(self.X)
            self.must, self.lift = np.where(deep > 0)[0], np.clip(0.15*deep, -0.5, 0.5)
        for f in self.files:
            with np.load(f) as z:
                self.steps.append(dict(nodal=self.finer(z["nodal"].astype(float)), mass=float(z["mass"]), beta=float(z["beta"]),
                                       temperature=self.finer(z["temperature"].astype(float)) if "temperature" in z.files else None))
        for one, after in zip(self.steps[-2::-1], self.steps[:0:-1]):            # from the last step back
            one["nodal"] = (1 - AHEAD)*one["nodal"] + AHEAD*after["nodal"]
        self.solid = self.V.sum()
        self.heavier = {}

    def _split(self):
        n, faces = len(self.X), boundary_faces(self.T)[0]
        X, T10, self.ends = add_midpoints(self.X, self.T)
        curved, small = Curved(self.X, faces), split_faces(faces, self.ends, n)
        k = len(faces)
        for new, w in ((small[:k, 1], (0.5, 0.5, 0)), (small[k:2*k, 1], (0, 0.5, 0.5)), (small[2*k:3*k, 1], (0.5, 0, 0.5))):       # the middles of ab, bc, ca
            X[new] = curved(np.arange(k), np.tile(w, (k, 1)))
        self.X, self.T = X, children(X, T10)

    def finer(self, f):
        """Values at the nodes, on the split mesh."""
        return f if self.ends is None else np.r_[f, f[self.ends].mean(axis=1)]

    def pieces(self, f, level):
        """The solid nodes that hang together with the solid zones, and whether these are all in one piece."""
        on = f >= level
        on[self.must] = True
        E = self.edges[on[self.edges].all(axis=1)]
        _, label = connected_components(coo_matrix((np.ones(len(E)), E.T), shape=(len(f),)*2), directed=False)
        with_zone = np.unique(label[self.must])
        return on & np.isin(label, with_zone), len(with_zone) == 1

    def volume(self, f, level):
        return part_inside(np.maximum(f, level + self.lift)[self.T], level) @ self.V

    def level(self, f, mass):
        """(level, how much heavier the shape is than `mass`, as a share)."""
        want, lo, hi = mass/self.density, 0.0, 1.0
        for _ in range(16):
            mid = (lo + hi)/2
            lo, hi = (mid, hi) if self.volume(f, mid) > want else (lo, mid)
        level = lo
        if not self.pieces(f, level)[1]:
            lo, hi = 0.0, level
            for _ in range(12):
                mid = (lo + hi)/2
                lo, hi = (mid, hi) if self.pieces(f, mid)[1] else (lo, mid)
            level = lo
        return level, self.volume(f, level)/want - 1

    def between(self, t, key="nodal"):
        """The values at the nodes and the mass at step t, a number between two steps too."""
        i = min(int(t), len(self.steps) - 1)
        a, b, s = self.steps[i], self.steps[min(i + 1, len(self.steps) - 1)], t - i
        return (1 - s)*a[key] + s*b[key], (1 - s)*a["mass"] + s*b["mass"]

    def at(self, t, field=None):
        """The surface at step t (a number between two steps too): vertices, triangles, the field at the vertices, mass."""
        f, mass = self.between(t)
        level, more = self.level(f, mass)
        self.heavier[round(float(t), 3)] = more
        on, _ = self.pieces(f, level)
        g = np.maximum(np.where(on, f, np.minimum(f, level - EDGE)), level + self.lift)
        self.grid.point_data["f"] = g - level
        self.grid.point_data["field"] = np.zeros(len(g)) if field is None else self.between(t, field)[0]
        solid = self.grid.clip_scalar(scalars="f", invert=False, value=0.0)
        skin = solid.extract_surface(algorithm="dataset_surface").triangulate().clean(tolerance=1e-7)
        skin = skin.compute_normals(cell_normals=True, point_normals=False, split_vertices=False, consistent_normals=True, auto_orient_normals=True)      # the cut leaves triangles that face inward
        X, F = np.asarray(skin.points, float), skin.faces.reshape(-1, 4)[:, 1:]
        cut = np.abs(np.asarray(skin.point_data["f"])) < 1e-9                    # on the level: may be smoothed. The outside of the design space stays
        out, rounds = on_the_outside(X, F, np.asarray(skin.point_data["f"])), 12 if self.ends is None else 220
        X = smoothed(X, F, cut & out, rounds, along=True)                        # the rim first, inside the face that it runs along
        return smoothed(X, F, cut & ~out, rounds), F, np.asarray(skin.point_data["field"]), mass


AHEAD = 0.8                 # how much of a picture comes from the steps after it. Early on whole regions have nearly the same density: without this, parts go and come back
EDGE = 0.02                 # by how much a node of a solid zone counts as inside: little, so that the surface runs along the edge of the zone


def on_the_outside(X, F, f):
    """Vertices with a triangle that is part of the outside of the design space: such a triangle has a corner off the level."""
    out = np.zeros(len(X), bool)
    out[F[(np.abs(f[F]) > 1e-9).any(axis=1)].ravel()] = True
    return out


def smoothed(X, F, free, rounds=12, along=False):
    """Take out the facets of the design mesh (Taubin: a step in, a slightly larger one out, so nothing shrinks). Only `free` vertices move.
    along: they only look at each other, so a line in a flat face stays in this face."""
    n = len(X)
    e = np.vstack([F[:, [0, 1]], F[:, [1, 2]], F[:, [2, 0]]])
    if along:
        e = e[free[e].all(axis=1)]
    A = coo_matrix((np.ones(2*len(e)), np.vstack([e, e[:, ::-1]]).T), shape=(n, n)).tocsr()
    A.data[:] = 1
    if along:                                                                    # a line goes on in two directions. Where lines meet or end, nothing moves
        free = free & (np.asarray(A.sum(axis=1)).ravel() == 2)
    each, X = np.maximum(np.asarray(A.sum(axis=1)).ravel(), 1)[:, None], X.copy()
    for k in range(2*rounds):
        X[free] += (0.5 if k % 2 == 0 else -0.508)*((A @ X)/each - X)[free]
    return X


def pace(shapes, pictures):
    """Which step every picture shows. Half of the time goes evenly over the steps, half of it to where the design moves most, so nothing rushes and nothing stands still."""
    F = [s["nodal"] for s in shapes.steps]
    moved = np.array([np.abs(b - a) @ np.ones(len(a)) for a, b in zip(F, F[1:])])
    clock = np.r_[0, np.cumsum(0.5*moved/moved.sum() + 0.5/len(moved))]
    return np.interp(np.linspace(0, 1, pictures), clock, np.arange(len(F)))


def write(folder, name, X, F, color=None):
    more = {} if color is None else {"color": np.asarray(color, np.float32)}
    np.savez(Path(folder)/f"{name}.npz", X=X.astype(np.float32), F=F.astype(np.int32), **more)


def note(folder, **what):
    (Path(folder)/"film.json").write_text(json.dumps(what, indent=1), encoding="utf-8")


def zone_of(problem_file):
    """A function: how deep points lie inside the zones that stay solid (mm). And the model of the problem."""
    problem = load_problem(problem_file)
    m, step = build_model(problem, load_geometry(problem.geometry, problem.regions)), 0.25
    samples = [(z, *spread_points(m.regions[z.region].patch.reshape(-1, 3), np.arange(3*len(m.regions[z.region].patch)).reshape(-1, 3), step)) for z in m.zones if z.region]

    def deep(X):
        near = [z.thickness - distance_to_samples(X, S, N, step) for z, S, N in samples]
        return np.maximum.reduce(near + [-shape_distance(z.selector, X) for z in m.zones if not z.region])
    return deep, m
