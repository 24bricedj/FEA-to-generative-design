"""
What a printer has to support.

Every printed layer rests on the one below it. An underside that lies flatter than about 45 degrees
reaches too far beyond that layer: metal powder sags there or curls up, so the slicer puts supports
under it, which have to be cut off later. The build direction decides which surfaces those are.
"""
import numpy as np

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
