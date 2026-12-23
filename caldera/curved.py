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


def twins(F):
    """Half-edge h runs from corner h of F.ravel() to the next corner of the same triangle. Returns
    for each one the number of its twin, which runs the other way in the triangle next door, or
    -1 where there is none."""
    N, a, b = int(F.max()) + 1, F.ravel(), F[:, [1, 2, 0]].ravel()
    key = a*N + b
    order = np.argsort(key)
    twin = order[np.minimum(np.searchsorted(key[order], b*N + a), len(key) - 1)]
    return np.where(key[twin] == b*N + a, twin, -1)


def inside_corners(X, F, sharp=35.0):
    """Edges where the surface folds inward by more than `sharp` degrees, as pairs of nodes (k, 2).

    At such an edge the exact stress is infinite. A finer mesh only gives a higher number there."""
    n, twin = triangle_normals(X, F), twins(F)
    h = np.where(twin > np.arange(len(twin)))[0]                                   # each edge once
    f, g = h//3, twin[h]//3
    h, f, g = (q[np.einsum("ij,ij->i", n[f], n[g]) < np.cos(np.radians(sharp))] for q in (h, f, g))
    a, b = F.ravel()[h], F[:, [1, 2, 0]].ravel()[h]
    valley = np.einsum("ij,ij->i", n[f], X[F[g]].mean(axis=1) - X[a]) > 0          # the other face rises above this one
    return np.stack([a, b], axis=1)[valley]


def corner_normals(X, F, sharp=35.0):
    """Surface normal at every corner of every triangle, (nf, 3, 3): the average over the
    triangles around that node, but not across an edge that bends by more than `sharp`
    degrees. So a node on the rim of a hole has two normals, one for each side.

    Each triangle counts with (e1 x e2)/(|e1|^2 |e2|^2), e1 and e2 being its edges at the
    node. That gives the exact normal for nodes on a sphere, however uneven the triangles
    are (Max, 1999). Weighting by area was off by 1.4 degrees on 320 triangles."""
    n, twin = triangle_normals(X, F), twins(F)
    a, b, h = F.ravel(), F[:, [1, 2, 0]].ravel(), np.arange(F.size)
    smooth = (twin >= 0) & (np.einsum("ij,ij->i", n[h//3], n[twin//3]) > np.cos(np.radians(sharp)))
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

    The edges become cubic curves that leave the corners at right angles to the normals there
    (as in point-normal triangles; Vlachos and others, 2001). On a sphere of radius R the middle
    of an edge of length c is c^2/(8 R) too deep with flat triangles; curved ones leave
    3/16 (c/R)^2 of that, 2% for c = R/3. Flat faces stay flat, sharp edges stay sharp.

    A sharp edge lies in two surfaces, so it leaves a corner at right angles to both normals.
    That way the rim of a hole follows the circle, seen from the wall and from the flat face.

    Between the edges, neighbouring patches must also share their tangent planes. If they do not,
    they meet in a kink of a degree or two, and at an inside kink the exact stress is infinite:
    the verifier read 2% more with every mesh, without an end. So the inside of each patch follows
    Walton and Meek (1996). Along an edge, W is its direction and A the direction across it, at
    right angles to the normals. Both come from the two ends alone, so they are the same for both
    patches. If each patch leaves the edge in a direction lam W + mu A, both have the tangent plane
    (W, A). lam and mu are known at the ends and run straight in between."""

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
        c = {w: c[m*len(F):(m + 1)*len(F)] for m, w in enumerate(way)}

        # the same edges as curves of degree 4: control points P, near, middle, near, P
        self.P = P.transpose(1, 0, 2)
        self.near = {(i, j): (self.P[i] + 3*c[i, j])/4 for i, j in way}
        self.middle = {(i, j): (c[i, j] + c[j, i])/2 for i, j in way}
        self.inner = {(i, j): self._inside(i, j, c, n) for i, j in way}

    def _inside(self, i, j, c, n):
        """The control point inside the patch near corner i, as the edge from i to j wants it."""
        P, near, dot = self.P, self.near, lambda a, b: np.einsum("ij,ij->i", a, b)[:, None]
        unit = lambda a: a/np.maximum(np.linalg.norm(a, axis=1, keepdims=True), 1e-300)
        k = 3 - i - j
        W0, W1, W2 = c[i, j] - P[i], c[j, i] - c[i, j], P[j] - c[j, i]           # along the edge: near i, in the middle, near j
        A0, A2 = unit(np.cross(n[:, i], W0)), unit(np.cross(n[:, j], W2))        # across it
        A1 = unit(A0 + A2)
        D0, D2 = near[i, k] - (P[i] + near[i, j])/2, near[j, k] - (P[j] + near[j, i])/2        # how the patch leaves it at the ends
        lam0, lam1 = (dot(D, W)/np.maximum(dot(W, W), 1e-300) for D, W in ((D0, W0), (D2, W2)))
        mu0, mu1 = dot(D0, A0), dot(D2, A2)
        return (near[i, j] + self.middle[i, j])/2 + (lam1*W0 + 2*lam0*W1 + mu1*A0 + 2*mu0*A1)/3

    def __call__(self, patch, w):
        """Points on the patches with the given numbers, at barycentric coordinates w (n, 3)."""
        x = np.zeros((len(w), 3))
        for i in range(3):
            j, k = (i + 1) % 3, (i + 2) % 3
            u, v, t = w[:, i, None], w[:, j, None], w[:, k, None]
            # near an edge the control point inside is the one that this edge asks for
            inner = (v*self.inner[i, j][patch] + t*self.inner[i, k][patch])/np.maximum(v + t, 1e-300)
            x += u**4*self.P[i][patch] + 4*u**3*(v*self.near[i, j][patch] + t*self.near[i, k][patch])
            x += 6*u**2*v**2*self.middle[i, j][patch] + 12*u**2*v*t*inner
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
