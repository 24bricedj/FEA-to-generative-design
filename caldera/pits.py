"""
Flat pits in the surface of a finished part, and the finishing step that fills them (`caldera fill`, off by default).

The exact stress at the point of a pit has no end, however flat the pit is. The verifier marks a point from 18 degrees on, so a flatter one can pass
as settled (flaw 16 in break-testing/VERIFIER_FLAWS.md). It is a place where a print starts to crack, so it gets filled before the part is printed.

Around a pit every node may move outward by u >= 0 along its normal. Of all these surfaces the roundest one is taken:

    minimize    sum over neighbouring nodes i, j  (H_i - H_j)^2         H_i = n_i . (L (X + u n))_i
    subject to  0 <= u <= the way to the surface of the design space,   and no node keeps a cone

L is the Laplacian of the surface (cotangent weights over the area around a node), so H is twice the mean curvature. It is the same everywhere in a round
hollow, so that one stays as it is, and it jumps at a point. The cone at a node (see points) is a weighted mean of the sines of the angles at which its neighbours
stand, so for small u it is linear in u. All of it is a least-squares problem with bounds. (The bending energy, the sum of H^2, was tried first. It wants to
flatten a round hollow as well, and made new points at the border of what it moved.)

A node may only move if the surface around it is smooth and none of its triangles was drawn. So holes, mating faces and sharp outside edges stay where they
are, to the last bit. The triangles stay the same ones, too: each moves outward or not at all, so material is only added. The smallest neighbourhood
that cures a pit is taken.

A filled part is another part. What the verifier has said about the old one does not count for it.
"""
from dataclasses import replace

import numpy as np
from scipy.optimize import lsq_linear
from scipy.sparse import coo_matrix, identity
from scipy.spatial import cKDTree

from .loads import triangle_areas, triangle_normals
from .part import PartError, _finish, _manifold, _number, outer_surface, part_size
from .verify import FOLD, sharp, turns

CONE = 5.0              # degrees: how steeply the surface has to rise from a point to be a pit, on the average of all sides. The verifier marks a point from 18 on, on its flattest side
FLAT = 0.5*CONE         # and this much may be left of it after filling
RINGS = range(2, 9)     # how many rings of nodes around a pit may move: the first number that cures it
AIM = np.sin(np.radians(0.5*FLAT))      # what the filled surface aims at, because the cones are only nearly linear in the way the nodes go
SMOOTH = 0.5            # a node may move if all its triangles look within 60 degrees (the cosine) of its own normal


# ---------------------------------------------------------------------------- finding them
def normals_at(X, F):
    """The outward direction at every node, as the verifier takes it: the mean of the normals of its triangles."""
    n = np.zeros((len(X), 3))
    np.add.at(n, F.ravel(), np.repeat(triangle_normals(X, F), 3, axis=0))
    return n/np.maximum(np.linalg.norm(n, axis=1, keepdims=True), 1e-300)


def _cone(X, up, v, near):
    """The fit of `points` at the node v: (the nodes it uses, their weights, the sines of the angles at which they stand). Weights times sines is the sine of the cone."""
    near = near[(near != v) & (up[near] @ up[v] > 0.5)]
    d = X[near] - X[v]
    r, z = np.linalg.norm(d, axis=1), up[v]
    if len(near) < 12:
        return near, np.full(len(near), 1/max(len(near), 1)), d @ z/r
    e = np.cross(z, np.eye(3)[np.abs(z).argmin()])
    e /= np.linalg.norm(e)
    x, one = np.arctan2(d @ np.cross(z, e), d @ e), np.ones(len(r))
    M = np.stack([one, np.cos(2*x), np.sin(2*x), np.cos(x), np.sin(x), r, r*np.cos(2*x), r*np.sin(2*x)], axis=1)
    return near, np.linalg.pinv(M)[0], d @ z/r


def points(X, F):
    """How much of a point every node of a surface is: (rise, cone), both in degrees.

    rise: how steeply the surface goes up from the node along the flattest of its edges. That is what the verifier looks at.
    cone: how much of its hollow is a point and not a round one, on the average of all sides. At the distance r from the bottom of a round hollow the surface stands at sin(angle) = r/2R:
          nothing at the bottom itself, and more with the distance. On the flank of a cone the angle is the same everywhere. So over three rings of nodes around each one

              sin(angle) = sin(cone) (1, cos 2x, sin 2x) + a tilt of the normal (cos x, sin x) + r (curvature: 1, cos 2x, sin 2x)        x: the direction

          is fitted by least squares, and what is left at r = 0 is the cone. Only for nodes that rise by at least 2 degrees on all sides, else 0. Nodes whose surface looks more than 60 degrees another
          way belong to another face, behind an outside edge, and do not count."""
    n = triangle_normals(X, F)
    rise, up, cone = turns(X, F, n)[1], normals_at(X, F), np.zeros(len(X))
    E = np.vstack([F[:, [0, 1]], F[:, [1, 2]], F[:, [2, 0]]])
    A = coo_matrix((np.ones(2*len(E)), (np.r_[E[:, 0], E[:, 1]], np.r_[E[:, 1], E[:, 0]])), (len(X), len(X))).tocsr() + identity(len(X), format="csr")
    low = np.where(rise > 2)[0]
    around = (A[low] @ A @ A).tocsr()
    for k, v in enumerate(low):
        near, weight, sine = _cone(X, up, v, around.indices[around.indptr[k]:around.indptr[k + 1]])
        cone[v] = np.degrees(np.arcsin(np.clip(weight @ sine, -1, 1))) if len(near) else rise[v]
    return np.where(rise > -90, rise, 0), cone


def pits(X, F, size):
    """The flat pits: nodes from which the surface goes up like a cone by at least CONE degrees, and that the verifier does not mark as sharp. [(node, rise, cone)]"""
    rise, cone = points(X, F)
    at, _ = sharp(X, F)
    seen = cKDTree(at).query(X, distance_upper_bound=FOLD*size)[0] < np.inf if len(at) else np.zeros(len(X), bool)
    return [(int(v), float(rise[v]), float(cone[v])) for v in np.where((cone >= CONE) & ~seen)[0]], rise, cone, seen


# ---------------------------------------------------------------------------- filling them
def _neighbours(n, F):
    """The nodes next to every node, itself included: a sparse (n, n) matrix."""
    a, b = F.ravel(), np.roll(F, -1, axis=1).ravel()
    A = coo_matrix((np.ones(2*len(a)), (np.r_[a, b], np.r_[b, a])), (n, n)).tocsr() + identity(n, format="csr")
    A.data[:] = 1
    return A


def roundest(X, F, move, n, rows, most, cones=None):
    """How far each node in `move` goes along its direction n so that the curvature changes least between neighbouring nodes of `rows`, between 0 and `most`.

    cones : (A, b), optional. Conditions A u <= b that hold the cones down (see _fill). They are met to a small rest: a missed one weighs a thousand times as much as the rest."""
    f = F[np.isin(F, rows).any(axis=1)]
    local, G = np.unique(f, return_inverse=True)
    G, P = G.reshape(-1, 3), X[local]
    W, area = np.zeros((len(local), len(local))), np.zeros(len(local))
    twice = 2*triangle_areas(P, G)
    for k in range(3):                                                         # the angle at corner a weighs the edge from b to c
        a, b, c = G[:, k], G[:, (k + 1) % 3], G[:, (k + 2) % 3]
        half = 0.5*np.einsum("ij,ij->i", P[b] - P[a], P[c] - P[a])/twice
        np.add.at(W, (b, c), half)
        np.add.at(W, (c, b), half)
        np.add.at(area, a, twice/6)
    at = np.searchsorted(local, rows)
    L = (W[at] - np.eye(len(local))[at]*W[at].sum(axis=1, keepdims=True))/area[at][:, None]
    old = np.einsum("ij,ij->i", n[rows], L @ P)
    J = (L*(n[rows] @ n[local].T))[:, np.searchsorted(local, move)]
    e = np.unique(np.sort(np.vstack([f[:, [0, 1]], f[:, [1, 2]], f[:, [2, 0]]]), axis=1), axis=0)
    e = np.searchsorted(rows, e[np.isin(e, rows).all(axis=1)])
    M, y = J[e[:, 1]] - J[e[:, 0]], old[e[:, 0]] - old[e[:, 1]]
    u, held = np.clip(lsq_linear(M, y, bounds=(0, most)).x, 0, most), np.zeros(0, int)
    for _ in range(30 if cones else 0):                                        # hold down what is missed, until nothing new is
        missed = np.setdiff1d(np.where(cones[0] @ u > cones[1] + 1e-4)[0], held)
        if not len(missed):
            break
        held = np.r_[held, missed]
        u = np.clip(lsq_linear(np.vstack([M, 1e3*cones[0][held]]), np.r_[y, 1e3*cones[1][held]], bounds=(0, most)).x, 0, most)
    return u


def _room(space, X, n, most):
    """How far every node can go along n before it meets the surface of the design space (a manifold3d solid), at most `most`."""
    back, out = 1e-3, np.zeros(len(X))
    for i, (a, b) in enumerate(zip((X - back*n).tolist(), (X + most*n).tolist())):
        hit = space.ray_cast(a, b)
        out[i] = hit[0].distance*(most + back) - 2*back if hit else most
    return np.maximum(out, 0)


def fill_pits(model, part):
    """Fill the flat pits of a finished part: (the new part, what was done at each place).

    A part without pits comes back as it is, the same object. A place that cannot be filled without moving something that has to stay is left alone, and says so.

    Each place is a dict: x (mm), nodes, cone (degrees, before), left (degrees, after), filled, raised (mm, the most any node moved), added (mm^3), rings."""
    size, F, X = part_size(model), part.triangles, part.vertices.copy()
    if not pits(X, F, size)[0]:
        return part, []
    nodes, faces, regions = outer_surface(model, size)
    space, ok = _manifold(nodes, faces, 0)
    if "NoError" not in ok:
        raise PartError(f"the surface of the design space is not a closed solid ({ok})")
    A, places, given_up = _neighbours(len(X), F), [], np.zeros(len(X), bool)
    for _ in range(100):
        found = [q for q in pits(X, F, size)[0] if not given_up[q[0]]]
        if not found:
            break
        v, _, cone = max(found, key=lambda q: q[2])                              # the steepest first, with its neighbours
        near = [i for i, *_ in found if np.linalg.norm(X[i] - X[v]) < 3*size]
        x = X[v].copy()
        new, left, rings = _fill(X, F, A, near, part.own, space, size)
        place = dict(x=np.round(x, 2).tolist(), nodes=len(near), cone=cone, left=left, filled=new is not None, raised=0.0, added=0.0, rings=rings)
        if new is None:
            given_up[near] = True
        else:
            place.update(raised=float(np.linalg.norm(new - X, axis=1).max()), added=_volume(new, F) - _volume(X, F))
            X = new
        places.append(place)
    else:
        raise PartError("filling the flat pits comes to no end. Is this the surface of a finished part, with even triangles?")
    if not any(p["filled"] for p in places):
        return part, places
    return _again(model, part, X, (nodes, faces, regions), size, places), places


def _slopes(X, n, A, here, move):
    """How the sine of the cone at every node of `here` depends on how far the nodes in `move` go: (its slopes, its value now)."""
    A2 = (A[here] @ A @ A).tocsr()
    slope, now, column = np.zeros((len(here), len(move))), np.zeros(len(here)), np.full(len(X), -1)
    column[move] = np.arange(len(move))
    for k, v in enumerate(here):
        near, weight, sine = _cone(X, n, v, A2.indices[A2.indptr[k]:A2.indptr[k + 1]])
        now[k], weight = weight @ sine, weight/np.linalg.norm(X[near] - X[v], axis=1)
        on = column[near] >= 0
        slope[k, column[near[on]]] = weight[on]*(n[near[on]] @ n[v])
        if column[v] >= 0:
            slope[k, column[v]] = -weight.sum()
    return slope, now


def _volume(X, F):
    return float(np.einsum("ij,ij->i", X[F[:, 0]], np.cross(X[F[:, 1]], X[F[:, 2]])).sum()/6)


def _fill(X, F, A, near, own, space, size):
    """One place: (new X or None, the steepest cone that is left there, how many rings moved)."""
    n, normal, marked = normals_at(X, F), triangle_normals(X, F), pits(X, F, size)[3]
    smooth, drawn = np.ones(len(X), bool), np.zeros(len(X), bool)
    smooth[F[np.einsum("ijk,ik->ij", n[F], normal) < SMOOTH]] = False
    drawn[F[own].ravel()] = True
    patch, left = np.zeros(len(X), bool), None
    patch[near] = True
    for rings in range(1, max(RINGS) + 1):
        patch = (A @ patch > 0) & smooth & ~drawn
        if rings not in RINGS or not patch.any():
            continue
        move = np.where(patch)[0]
        most = _room(space, X[move], n[move], size)
        move, most = move[most > 1e-6], most[most > 1e-6]
        if not len(move):
            break
        around = A @ patch > 0
        here = np.where(around & smooth)[0]
        slopes = _slopes(X, n, A, here, move)
        limit = np.maximum(slopes[1], AIM)                                    # no cone may grow, and those of the pit have to go
        limit[np.isin(here, near)] = AIM
        for _ in range(5):
            new = X.copy()
            new[move] += roundest(X, F, move, n, here, most, (slopes[0], limit - slopes[1]))[:, None]*n[move]
            _, _, cone, seen = pits(new, F, size)
            around[near] = True
            left = float(cone[around].max())
            if left < FLAT and not (seen & ~marked)[around].any():
                return new, left, rings
            again = (cone[here] >= FLAT) & (limit > AIM)                       # it was no hollow before, so its cone did not count
            if not again.any():
                break
            limit[again] = AIM
    return None, left, None


def _again(model, part, X, space, size, places):
    """The part with its corners moved to X. Every triangle keeps its regions, because none that belongs to one has moved."""
    F, middle = part.triangles, part.vertices[part.triangles].mean(axis=1)
    member = np.stack([cKDTree(part.nodes[r.faces].mean(axis=1)).query(middle)[0] < 1e-6 if len(r.faces) else np.zeros(len(F), bool)
                       for r in part.regions.values()], axis=1)
    combo, names = _number(member, list(part.regions))
    ref = np.where((combo > 2) | part.own, combo, 1)
    done = [p for p in places if p["filled"]]
    note = f"{len(done)} flat pit{'s' * (len(done) != 1)} filled with {sum(p['added'] for p in done):.3g} mm^3 in all"
    new = _finish(model, X, F, ref, names, space, size, [*part.notes, note], as_it_is=True)
    if not np.array_equal(new.triangles, F) or not np.array_equal(new.vertices, X):
        raise PartError("the part with its pits filled could not be filled with elements as it is, and another surface would be another part")
    return replace(new, own=part.own)
