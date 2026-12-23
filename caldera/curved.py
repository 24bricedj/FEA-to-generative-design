"""
A smooth surface through the corners of flat triangles.

A mesh knows a curved surface only at its nodes. When triangles are split, for a finer mesh
or for a finished part that should not show the facets of the design mesh, the new nodes
have to go where the real surface is. With a CAD file one could ask the file. This works for
any surface, also for one that only exists as an STL.
"""
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

from .loads import triangle_normals


def corner_normals(X, F, sharp=35.0):
    """Surface normal at every corner of every triangle, (nf, 3, 3): the average over the
    triangles around that node, but not across an edge that bends by more than `sharp`
    degrees. So a node on the rim of a hole has two normals, one for each side.

    Each triangle counts with (e1 x e2)/(|e1|^2 |e2|^2), e1 and e2 being its edges at the
    node. That gives the exact normal for nodes on a sphere, however uneven the triangles
    are (Max, 1999). Weighting by area was off by 1.4 degrees on 320 triangles."""
    n, N = triangle_normals(X, F), int(F.max()) + 1
    a, b = F.ravel(), F[:, [1, 2, 0]].ravel()                  # half-edge h runs from corner h to the next one
    key = a*N + b
    order = np.argsort(key)
    at = np.minimum(np.searchsorted(key[order], b*N + a), len(key) - 1)
    twin = order[at]
    h = np.arange(len(key))
    smooth = (key[twin] == b*N + a) & (np.einsum("ij,ij->i", n[h//3], n[twin//3]) > np.cos(np.radians(sharp)))
    following = 3*(h//3) + (h + 1) % 3
    i = np.concatenate([h[smooth], following[smooth]])
    j = np.concatenate([following[twin[smooth]], twin[smooth]])
    _, label = connected_components(coo_matrix((np.ones(len(i)), (i, j)), shape=(len(h), len(h))), directed=False)
    e1, e2 = X[b] - X[a], X[F[:, [2, 0, 1]].ravel()] - X[a]
    part = np.cross(e1, e2)/(np.einsum("ij,ij->i", e1, e1)*np.einsum("ij,ij->i", e2, e2))[:, None]
    total = np.stack([np.bincount(label, part[:, k]) for k in range(3)], axis=1)[label]
    return (total/np.maximum(np.linalg.norm(total, axis=1, keepdims=True), 1e-300)).reshape(-1, 3, 3)


class Curved:
    """A smooth surface through the nodes of a triangulated one.

    Each triangle becomes a cubic patch that leaves its corners at right angles to the
    normals there (point-normal triangles; Vlachos and others, 2001). On a sphere of radius
    R the middle of an edge of length c is c^2/(8 R) too deep with flat triangles; curved ones
    leave 3/16 (c/R)^2 of that, 2% for c = R/3. Flat faces stay flat, sharp edges stay sharp.

    A sharp edge lies in two surfaces, so it leaves a corner at right angles to both normals.
    That way the rim of a hole follows the circle, seen from the wall and from the flat face."""

    def __init__(self, X, F):
        P, n, N = X[F], corner_normals(X, F), int(F.max()) + 1
        way = [(i, j) for i in range(3) for j in range(3) if i != j]             # from corner i to corner j
        key = np.concatenate([F[:, i]*N + F[:, j] for i, j in way])
        start, normal = (np.concatenate([q[:, i] for i, _ in way]) for q in (P, n))
        d = np.concatenate([P[:, j] - P[:, i] for i, j in way])
        # the other triangle beside the same edge, and its normal at the same corner
        order = np.argsort(key, kind="stable")
        k = key[order]
        twin = np.arange(len(key))
        pair = np.where(k[1:] == k[:-1])[0]
        twin[order[pair]], twin[order[pair + 1]] = order[pair + 1], order[pair]
        other = normal[twin]
        along = np.cross(normal, other)
        bend = np.linalg.norm(along, axis=1, keepdims=True)
        mean = normal + other
        mean /= np.maximum(np.linalg.norm(mean, axis=1, keepdims=True), 1e-300)
        dot = lambda a, b: np.einsum("ij,ij->i", a, b)[:, None]
        sharp = along/np.maximum(bend, 1e-300)
        step = np.where(bend > 0.17, dot(d, sharp)*sharp, d - dot(d, mean)*mean)               # more than 10 degrees apart
        c = start + step/3                                                       # the control point near corner i
        self.P, self.c = P, {w: c[m*len(F):(m + 1)*len(F)] for m, w in enumerate(way)}
        e = sum(self.c.values())/6
        self.inner = e + 0.5*(e - P.mean(axis=1))

    def __call__(self, patch, w):
        """Points on the patches with the given numbers, at barycentric coordinates w (n, 3)."""
        x = 6*(w[:, 0]*w[:, 1]*w[:, 2])[:, None]*self.inner[patch]
        for i in range(3):
            x += w[:, i, None]**3*self.P[patch, i]
        for (i, j), c in self.c.items():
            x += 3*(w[:, i]**2*w[:, j])[:, None]*c[patch]
        return x


# ------------------------------------------------------------------- splitting triangles
def split_faces(F, ends, n):
    """Every triangle into 4 at the midpoints of its edges. `ends` lists the two old nodes
    beside each new one (element.add_midpoints), n is the number of old nodes. The result has
    the first children of all faces, then all second ones, and so on."""
    code = ends[:, 0]*n + ends[:, 1]

    def mid(a, b):
        return n + np.searchsorted(code, np.minimum(a, b)*n + np.maximum(a, b))
    a, b, c = F.T
    ab, bc, ca = mid(a, b), mid(b, c), mid(c, a)
    return np.vstack([np.c_[a, ab, ca], np.c_[b, bc, ab], np.c_[c, ca, bc], np.c_[ab, bc, ca]])


def rounded(X, F, times=2):
    """The same surface with every triangle split into 4, `times` times over, and the new nodes
    on the smooth surface instead of on the facets. Returns nodes, triangles, and for each
    triangle the number of the old one it came from."""
    smooth, patch, n = Curved(X, F), np.arange(len(F)), len(X)
    w = np.tile(np.eye(3), (len(F), 1, 1))                  # corners of every triangle, in coordinates of its patch
    for _ in range(times):
        a, b = F.ravel(), F[:, [1, 2, 0]].ravel()           # edges ab, bc, ca of every triangle
        code, first, number = np.unique(np.minimum(a, b)*n + np.maximum(a, b), return_index=True, return_inverse=True)
        mid = 0.5*(w + w[:, [1, 2, 0]])
        X = np.vstack([X, smooth(patch[first//3], mid.reshape(-1, 3)[first])])
        F = split_faces(F, np.stack([code//n, code % n], axis=1), n)
        w = np.concatenate([np.stack([w[:, 0], mid[:, 0], mid[:, 2]], axis=1), np.stack([w[:, 1], mid[:, 1], mid[:, 0]], axis=1),
                            np.stack([w[:, 2], mid[:, 2], mid[:, 1]], axis=1), mid])
        patch, n = np.tile(patch, 4), len(X)
    return X, F, patch
