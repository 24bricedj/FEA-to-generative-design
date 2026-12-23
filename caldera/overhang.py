"""
What a printer has to support.

Every printed layer rests on the one below it. An underside that lies flatter than about 45 degrees
reaches too far beyond that layer: metal powder sags there or curls up, so the slicer puts supports
under it, which have to be cut off later. The build direction decides which surfaces those are.
"""
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import minimum_spanning_tree

from .element import all_gradients
from .filters import Projection
from .mesh import boundary_faces

STEEP = 45.0            # degrees from the plate: the usual rule for laser melting
LAYERS = 0.1            # mm: what lies this close to the lowest point rests on the plate


def hanging(X, F, ups, steep=STEEP):
    """Area (mm^2) of the surface that needs support, for each of the build directions `ups`.

    With n the outward normal of a triangle and u the build direction, -n.u is the cosine of the angle
    between an underside and the plate. So it needs support where -n.u > cos(steep).

    Parameters
    ----------
    X, F : (n, 3) corners and (m, 3) triangles of a closed surface, seen from outside counterclockwise.
    ups : (k, 3) build directions, pointing away from the plate.
    """
    ups = np.atleast_2d(np.asarray(ups, float))
    ups = ups/np.linalg.norm(ups, axis=1, keepdims=True)
    normal = 0.5*np.cross(X[F[:, 1]] - X[F[:, 0]], X[F[:, 2]] - X[F[:, 0]])     # its length is the area
    area, out = np.linalg.norm(normal, axis=1), np.empty(len(ups))
    for k, u in enumerate(ups):
        height = X @ u
        under = -(normal @ u) > np.cos(np.radians(steep))*area*(1 + 1e-9)
        out[k] = area[under & (height[F].max(axis=1) > height.min() + LAYERS)].sum()
    return out


def least_support(X, F, tries=500, steep=STEEP):
    """The build direction with the smallest area to support, and that area.

    The axes come first, so an axis wins a tie. The other directions are spread evenly over a
    sphere (a Fibonacci spiral), about 9 degrees apart for 500."""
    k = np.arange(tries) + 0.5
    z, turn = 1 - 2*k/tries, np.pi*(1 + 5**0.5)*k
    r = np.sqrt(1 - z**2)
    ups = np.r_[np.eye(3), -np.eye(3), np.c_[r*np.cos(turn), r*np.sin(turn), z]]
    area = hanging(X, F, ups, steep)
    return ups[area.argmin()], float(area.min())


def islands(X, T, up, least=0.5):
    """How many times does a layer start on nothing? A tip that points down is steep, so `hanging` misses
    it, but its first layer still needs a support.

    Raise a plane from the plate. The solid below it falls into pieces: each is born at a lowest point
    and ends where it grows together with an older one. Pieces that are born above the plate and
    stay alone for more than `least` mm are counted; shorter ones are the roughness of the triangles.

    Two pieces meet where the path between their lowest points climbs least, and a minimum spanning tree
    (edge weight: the height of its upper end) holds all of those paths.

    X, T : nodes and tets of the solid."""
    used, inv = np.unique(T, return_inverse=True)
    height, T = X[used] @ np.asarray(up, float), inv.reshape(-1, 4)
    height = height - height.min()
    pairs = np.unique(np.sort(np.concatenate([T[:, [i, j]] for i in range(4) for j in range(i)]), axis=1), axis=0)
    n, top = len(used), height[pairs].max(axis=1)
    tree = minimum_spanning_tree(coo_matrix((top + 1.0, pairs.T), shape=(n, n))).tocoo()          # + 1: a weight of 0 means no edge
    owner, count = np.arange(n), 0

    def root(i):
        while owner[i] != i:
            owner[i] = i = owner[owner[i]]
        return i
    for k in np.argsort(tree.data):
        a, b = sorted((root(tree.row[k]), root(tree.col[k])), key=lambda i: height[i])                # a is the older one
        count += height[b] > LAYERS and tree.data[k] - 1 - height[b] > least
        owner[b] = a
    return int(count)


class Undersides:
    """The same area for a design that is still a density field, with its gradient.

    The surface of the finished part is the contour phi = 1/2 of the filtered density phi. For any
    property chi of a surface, the coarea formula turns the integral over that contour into one over
    the volume, where the slope H' of a projection picks the layer around it:

        integral of chi over the contour  =  integral of  chi(n) H'(phi) |grad phi| dV

    Material lies above an underside, so there grad phi points up: with n = grad phi/|grad phi| and
    the build direction b, n.b is the cosine of the angle between underside and plate. chi is a
    smooth step from 0 to 1 at n.b = cos(45 degrees). The projection here is wider than the design's own
    (beta 4 instead of 8): the layer has to be a few elements thick for the sum over elements to be right,
    and both have their middle at phi = 1/2.

    Added to that are the outer faces of the design space, where a part can also end (a sum over
    triangles). Faces at the lowest point rest on the plate and are free.

    Parameters
    ----------
    up : (3,) unit vector, the build direction.
    soft : width of the step chi, as a change of the cosine.
    """

    def __init__(self, nodes, tets, up, steep=STEEP, soft=0.04):
        self.tets, self.up, self.cos, self.soft = tets, np.asarray(up, float), np.cos(np.radians(steep)), soft
        V, self.G = all_gradients(nodes, tets)
        self.V, self.proj = np.abs(V), Projection(4.0)
        self.flat = 0.01/np.median(self.V*6*np.sqrt(2))**(1/3)      # slopes far below 1/element count as none
        F = boundary_faces(tets)[0]
        normal = 0.5*np.cross(nodes[F[:, 1]] - nodes[F[:, 0]], nodes[F[:, 2]] - nodes[F[:, 0]])
        area, height = np.linalg.norm(normal, axis=1), nodes @ self.up
        under = (-(normal @ self.up) > self.cos*area*(1 + 1e-9)) & (height[F].max(axis=1) > height.min() + LAYERS)
        self.faces, self.area = F[under], area[under]

    def areas(self, phi):
        """(area inside the design space, area on its outer faces, d(sum)/d phi) for a nodal density phi."""
        proj, n = self.proj, len(phi)
        g = np.einsum("eja,ea->ej", self.G, phi[self.tets])
        size = np.sqrt((g*g).sum(axis=1) + self.flat**2)
        c = (g @ self.up)/size
        chi = 1/(1 + np.exp(-np.clip((c - self.cos)/self.soft, -50, 50)))
        mean = phi[self.tets].mean(axis=1)
        layer = self.V*proj.grad(mean)
        # d(size chi)/dg = chi n + chi' (b - c n)
        turn = chi*(1 - chi)/self.soft
        ds = ((chi - turn*c)/size)[:, None]*g + turn[:, None]*self.up
        at = layer[:, None]*np.einsum("eja,ej->ea", self.G, ds) + (self.V*proj.curvature(mean)*size*chi/4)[:, None]
        d = np.bincount(self.tets.ravel(), at.ravel(), n)
        mean = phi[self.faces].mean(axis=1)
        d += np.bincount(self.faces.ravel(), np.repeat(self.area*proj.grad(mean)/3, 3), n)
        return float(layer @ (size*chi)), float(self.area @ proj.forward(mean)), d
