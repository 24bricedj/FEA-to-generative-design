"""
Shapes with an exact answer, to judge the verifier by. None of them comes from a real part.

Every shape is a block of steel with something cut out of it. Its outer faces carry the tractions of an exact solution of the equations of elasticity
in which the surface of the cut is free of load. So the exact stress is known at every point, and the block is an ordinary part for the verifier.

    fillet(radius)     a smooth inside curve: a groove with the cross-section of a parabola. The stress at its bottom is finite, however tight it is
    cavity(radius)     a smooth round hole inside the block
    neck(thick, radius) a thin strut with a groove on both sides, so its whole cross-section is hot (Neuber's deep notch)
    corner(degrees)    a true sharp inside corner. `degrees` is the solid angle: 270 is the inside corner of an L, 356 a slit. The exact stress is infinite
    slot(width)        a slit with a square end, so with two sharp corners. Infinite too
    shadow(radius)     the smooth groove of `fillet` with a small square hole behind it. Its four corners are sharp and lie in the shadow of the hotter groove

In the last two the tractions are those of the shape without the square cut. That moves the finite stresses a little, but not the answer: infinite at the corners.

Lengths are in mm, and the elements are about 1 mm, so a length is also a number of elements.

The plane solutions (nothing moves along z) are written with two functions of z = x + iy (Kolosov and Muskhelishvili):
sigma_x + sigma_y = 4 Re f'(z) and sigma_y - sigma_x + 2i tau_xy = 2 (conj(z) f''(z) + g'(z)). A line is free of load where f + z conj(f') + conj(g) does not change along it.
"""
import copy
from types import SimpleNamespace
from unittest import mock

import numpy as np
from scipy.optimize import brentq

from caldera.element import add_midpoints, fix_orientation, mises
from caldera.geometry import fill_surface
from caldera.mesh import Mesh, boundary_faces
from caldera.model import build_model
from caldera.part import even_out
from caldera.problem import load_problem
from caldera.verify import split_faces, verify

E, NU = 200000.0, 0.3


# ------------------------------------------------------------------------------ exact solutions
def _plane(df, ddf, dg, z):
    """The six stresses (x, y, z, xy, yz, xz) of a plane solution."""
    mean, rest = 2*df.real, np.conj(z)*ddf + dg                              # (sx + sy)/2 and (sy - sx)/2 + i txy
    sx, sy, zero = mean - rest.real, mean + rest.real, 0*mean
    return np.stack([sx, sy, NU*(sx + sy), rest.imag, zero, zero], axis=1)


def fillet_stress(radius, a):
    """Outside the parabola x = radius/2 - y^2/(2 radius). With z = w^2 it is the line Re w = c, c^2 = radius/2, and there conj(w) = 2c - w. That gives g for
    every f = a[0] w + a[1] w^2 + ...: a[0] alone is the notch of Creager and Paris (1967), real: pulled open, imaginary: sheared. a[1] pulls along x."""
    c, a = np.sqrt(radius/2), [complex(q) for q in a]

    def stress(X):
        z = X[:, 0] + 1j*X[:, 1]
        w = np.sqrt(z)
        v, df, ddf, dg = 2*c - w, 0, 0, 0
        for k, A in enumerate(a, 1):
            df = df + k/2*A*w**(k - 2)
            ddf = ddf + k*(k - 2)/4*A*w**(k - 4)
            dg = dg + (k*np.conj(A)*v**(k - 1) + k*A*v*w**(k - 2) - k*(k - 2)/2*A*v**2*w**(k - 3))/(2*w)
        return _plane(df, ddf, dg, z)
    return stress


def neck_stress(half, radius, a):
    """Between the hyperbolas y = +-half*sqrt(1 + x^2/(half*radius)): the deep notch of Neuber (1937). With z = c sinh w they are the lines Im w = +-v, and there
    conj(w) = w -+ 2iv. That gives g for f = w (pulled) and for f = i cosh w (bent). a: how much it is pulled, and how much bent."""
    c = np.sqrt(half*(half + radius))
    k = np.cos(2*np.arcsin(half/c))

    def stress(X):
        z = X[:, 0] + 1j*X[:, 1]
        sh, ch = z/c, np.sqrt(1 + (z/c)**2)
        d = 1/(c*ch)                                                         # dw/dz
        return _plane(a[0]*d + 1j*a[1]*sh*d, -a[0]*sh/ch*d*d + 1j*a[1]*d/(c*ch**2), -a[0]*(1 + k/ch**2)*d - 1j*a[1]*k*sh/ch**2*d, z)
    return stress


def exponent(degrees, shear=False):
    """The stress at a sharp inside corner grows like r^(p - 1), p < 1 (Williams, 1952). Here is p, for a corner that is pulled open or sheared."""
    a, s = np.radians(degrees), -1 if shear else 1
    grid = np.linspace(0.3, 0.999, 1400)
    q = np.sin(grid*a) + s*grid*np.sin(a)
    k = np.where(q[:-1]*q[1:] <= 0)[0][0]
    return brentq(lambda p: np.sin(p*a) + s*p*np.sin(a), grid[k], grid[k + 1])


def corner_stress(degrees, a):
    """Around a sharp inside corner at the origin that opens towards -x. `a`: how much it is pulled open, and how much sheared (none below 257 degrees, where that is finite)."""
    parts = []
    for A, shear in zip(a, (False, True)):
        if A:
            p, t = exponent(degrees, shear), np.radians(degrees)
            f = 1j*A if shear else complex(A)
            parts.append((p, f, f*(np.cos(p*t) - p*np.cos(t)) if shear else -f*(np.cos(p*t) + p*np.cos(t))))

    def stress(X):
        z = X[:, 0] + 1j*X[:, 1]
        z = np.where(np.abs(z) < 1e-9, 1e-9, z)
        return _plane(sum(p*f*z**(p - 1) for p, f, _ in parts), sum(p*(p - 1)*f*z**(p - 2) for p, f, _ in parts), sum(p*g*z**(p - 1) for p, _, g in parts), z)
    return stress


def cavity_stress(radius, far):
    """Around a round cavity at the origin, when the stress far away is `far` (3, 3). (Southwell and Gough, 1926, for a pull along one axis.)

    The displacements are a sum of solutions of the equations: x/r^3, and with phi = x.D.x/r^5, D being the part of `far` without its mean, grad phi and
    r^2 grad phi + k x phi. How much there is of each follows from the surface of the cavity being free of load."""
    lam, mu = E*NU/(1 + NU)/(1 - 2*NU), E/2/(1 + NU)
    far, D, k = np.asarray(far, float), far - np.trace(far)/3*np.eye(3), (3*lam + 8*mu)/mu
    strain = far/(2*mu) - lam/(2*mu*(3*lam + 2*mu))*np.trace(far)*np.eye(3)

    def displacements(X):
        r2 = (X*X).sum(axis=1)[:, None]
        phi, grad = ((X @ D)*X).sum(axis=1)[:, None]/r2**2.5, 0
        grad = 2*(X @ D)/r2**2.5 - 5*phi/r2*X
        return [X @ strain, X/r2**1.5, grad, r2*grad + k*X*phi]

    def stresses(X):
        """Exact derivatives by a step along the imaginary axis."""
        H = np.stack([np.stack([u.imag for u in displacements(X + 1e-30j*np.eye(3)[j])])/1e-30 for j in range(3)], axis=3)              # (solution, point, component, d/dx_j)
        sym = H + H.transpose(0, 1, 3, 2)
        return mu*sym + lam*np.trace(H, axis1=2, axis2=3)[..., None, None]*np.eye(3)

    n = np.random.default_rng(0).normal(size=(60, 3))
    n /= np.linalg.norm(n, axis=1, keepdims=True)
    t = np.einsum("spij,pj->spi", stresses(radius*n), n).reshape(4, -1)
    share = np.r_[1, np.linalg.lstsq(t[1:].T, -t[0], rcond=None)[0]]

    def stress(X):
        s = np.einsum("s,spij->pij", share, stresses(np.asarray(X, float)))
        return np.stack([s[:, 0, 0], s[:, 1, 1], s[:, 2, 2], s[:, 0, 1], s[:, 1, 2], s[:, 0, 2]], axis=1)
    return stress


# -------------------------------------------------------------------------------------- shapes
def _mesh(solid, seed, onto=None):
    """Tets of about 1 mm. Every seed shuffles the triangles before MMG and TetGen see them, so the shape is the same and the mesh is another one.
    `onto` puts nodes back on the exact surface: the solid is made of flat facets."""
    g, rng = solid.to_mesh64(), np.random.default_rng(seed)
    X, F = np.asarray(g.vert_properties)[:, :3].copy(), np.asarray(g.tri_verts).astype(np.int64)
    new = rng.permutation(len(X))
    Y = np.empty_like(X)
    Y[new] = X
    X, F, _ = even_out(Y, new[F][rng.permutation(len(F))], np.ones(len(F), np.int64), 1.0, 0.02)
    X, T = fill_surface(X, F, 1.0, keep=True)
    return (X if onto is None else onto(X)), T


def _flat(points, faces, size, seed):
    """Tets inside flat faces, each a list of loops of corners (the second one is a hole). gmsh keeps every edge between them. MMG keeps only those that fold by more than 45 degrees: it
    rounds the others, with a radius of some 3 mm, and the shape has no sharp corner any more."""
    import gmsh
    gmsh.initialize(interruptible=False)
    try:
        gmsh.option.setNumber("General.Terminal", 0)
        g, lines = gmsh.model.geo, {}
        points = [g.addPoint(*map(float, q)) for q in points]

        def line(a, b):
            if (b, a) in lines:
                return -lines[b, a]
            lines[a, b] = lines.get((a, b)) or g.addLine(points[a], points[b])
            return lines[a, b]
        sides = [g.addPlaneSurface([g.addCurveLoop([line(a, b) for a, b in zip(q, q[1:] + q[:1])]) for q in loops]) for loops in faces]
        g.addVolume([g.addSurfaceLoop(sides)])
        g.synchronize()
        for name, value in (("Mesh.MeshSizeMax", size), ("Mesh.MeshSizeMin", size), ("Mesh.RandomSeed", seed + 1)):
            gmsh.option.setNumber(name, value)
        gmsh.model.mesh.generate(3)
        gmsh.model.mesh.optimize("Netgen")
        tags, X, _ = gmsh.model.mesh.getNodes()
        _, _, q = gmsh.model.mesh.getElements(3)
    finally:
        gmsh.finalize()
    number = np.zeros(int(tags.max()) + 1, int)
    number[tags.astype(int)] = np.arange(len(tags))
    used, T = np.unique(number[q[0].astype(int)], return_inverse=True)
    X, T = X.reshape(-1, 3)[used], T.reshape(-1, 4)
    return X, fix_orientation(X, T)


def _prism(outline, thick):
    import manifold3d as mf
    return mf.CrossSection([np.asarray(outline, float)]).extrude(thick)


def fillet(radius, seed=0, half=None, thick=6.0, hole=None):
    """A block of 2 half x 2 half x thick with a groove along z. Its bottom is at (radius/2, 0) and curved with this radius. `hole`: (depth below it, width, number of corners) of a hole with straight sides."""
    half = half or max(9.0, radius + 2)
    wall = lambda y: radius/2 - y**2/(2*radius)
    top = min(half, np.sqrt(2*radius*(half + radius/2)))                     # where the groove leaves the block
    y = np.linspace(top, -top, 2*int(np.ceil(6*top)) + 1)
    outline = [[wall(q), q] for q in y] + ([[-half, -half]] if top < half else []) + [[half, -half], [half, half]] + ([[-half, half]] if top < half else [])

    def onto(X):
        flat = (np.abs(np.abs(X[:, :2]) - half) < 1e-6).any(axis=1)
        on = (np.abs(X[:, 0] - wall(X[:, 1]))/np.hypot(1, X[:, 1]/radius) < 0.03) & ~flat
        X = X.copy()
        X[on, 0] = wall(X[on, 1])
        return X
    solid = _prism(outline, thick)
    if hole:
        depth, a, n = hole
        q = 2*np.pi*(np.arange(n) + 0.5)/n
        solid -= _prism((np.c_[np.cos(q), np.sin(q)]*a/2/np.cos(np.pi/n) + [radius/2 + depth + a/2, 0]).tolist(), thick)
    X, T = _mesh(solid, seed, onto)
    return SimpleNamespace(X=X, T=T, half=half, thick=thick, flat=True, stress=lambda a: fillet_stress(radius, a), at=np.array([radius/2, 0, thick/2]),
                           surface=lambda n=4001: np.c_[wall(q := np.linspace(-top, top, n)), q])


def corner(degrees, seed=0, half=9.0, thick=6.0):
    """The same block with a sharp inside corner along the line x = y = 0. The two faces that meet there enclose `degrees` of steel."""
    b, h = np.radians(180 - degrees/2), half
    p = np.array([-h, h*np.tan(b)]) if np.tan(b) <= 1 else np.array([-h/np.tan(b), h])
    side = [[-h, h]] if np.tan(b) <= 1 else []
    outline = [[0, 0], [p[0], -p[1]]] + [[q[0], -q[1]] for q in side] + [[h, -h], [h, h]] + side + [p.tolist()]
    if degrees < 225:
        n = len(outline)
        ring = list(range(n))
        X, T = _flat([[*q, z] for z in (0, thick) for q in outline], [[ring[::-1]], [[q + n for q in ring]]] + [[[a, b, b + n, a + n]] for a, b in zip(ring, ring[1:] + ring[:1])], 1.0, seed)
    else:
        X, T = _mesh(_prism(outline, thick), seed)
    return SimpleNamespace(X=X, T=T, half=half, thick=thick, flat=True, stress=lambda a: corner_stress(degrees, a), at=np.array([0, 0, thick/2]))


def shadow(radius, depth, side, seed=0, corners=4):
    """`at`: the middle of the hole."""
    shape = fillet(radius, seed, hole=(depth, side, corners))
    shape.at = np.array([radius/2 + depth + side/2, 0, shape.thick/2])
    return shape


def edge(degrees, seed=0, half=6.0):
    """The block with a sharp corner again, with exact loads on all six faces. So it can also be pulled along its edge."""
    shape = corner(degrees, seed, half=half, thick=2*half)
    shape.X, shape.flat, shape.thick, shape.at = shape.X - [0, 0, half], False, None, np.zeros(3)
    return shape


def pit(facets=8, degrees=118, depth=2.5, half=6.0, size=1.0, seed=0):
    """A cube with a conical pit, as a drill leaves it. The stress at its point is infinite. With 8 facets around it no edge there folds by more than 25 degrees."""
    t, h = np.tan(np.radians(degrees/2)), half
    rim = [[depth*t*np.cos(q), depth*t*np.sin(q), h] for q in 2*np.pi*(np.arange(facets) + 0.5)/facets]
    square, low, up, ring = [(-h, -h), (h, -h), (h, h), (-h, h)], [0, 1, 2, 3], [4, 5, 6, 7], list(range(8, 8 + facets))
    X, T = _flat([[*q, z] for z in (-h, h) for q in square] + rim + [[0, 0, h - depth]],
                 [[low[::-1]], [up, ring[::-1]]] + [[[a, b, b + 4, a + 4]] for a, b in zip(low, low[1:] + low[:1])] + [[[a, b, 8 + facets]] for a, b in zip(ring, ring[1:] + ring[:1])], size, seed)
    F = np.unique(boundary_faces(T)[0])
    r, z = np.hypot(X[F, 0], X[F, 1]), X[F, 2] - (h - depth)
    on = (r > 1e-9) & (z > 1e-9) & (np.abs(r - z*t) < 0.1*np.maximum(r, 0.1))
    X[F[on], :2] *= (z[on]*t/r[on])[:, None]                                   # onto the cone
    return SimpleNamespace(X=X, T=fix_orientation(X, T), half=h, thick=None, flat=False, at=np.array([0, 0, h - depth]))


def slot(width, seed=0, half=9.0, thick=6.0):
    """The block of `corner` with a slit of this width that ends square at x = 0. Pulled open like a crack."""
    h, w = half, width/2
    X, T = _mesh(_prism([[0, w], [-h, w], [-h, h], [h, h], [h, -h], [-h, -h], [-h, -w], [0, -w]][::-1], thick), seed)
    return SimpleNamespace(X=X, T=T, half=half, thick=thick, flat=True, stress=lambda a: corner_stress(360, a), at=np.array([0, 0, thick/2]))


def neck(thick, radius, seed=0, half=8.0, deep=6.0):
    """A strut along x, `thick` mm at its thinnest place, with a groove of this radius on both sides. It is loaded only at its two ends x = +-half."""
    b = thick/2
    line = lambda x: b*np.sqrt(1 + x**2/(b*radius))
    x = np.linspace(-half, half, 12*int(half) + 1)
    X, T = _mesh(_prism([[q, -line(q)] for q in x] + [[q, line(q)] for q in x[::-1]], deep), seed,
                 lambda X: np.where(((np.abs(np.abs(X[:, 1]) - line(X[:, 0])) < 0.03)[:, None]) & [False, True, False], np.sign(X)*line(X[:, 0])[:, None], X))
    fine = np.linspace(-half, half, 8001)
    return SimpleNamespace(X=X, T=T, half=half, thick=deep, flat=True, stress=lambda a: neck_stress(b, radius, a), at=None,
                           surface=lambda: np.vstack([np.c_[fine, line(fine)], np.c_[fine, -line(fine)]]))


def cavity(radius, seed=0, half=None):
    """A cube with a round cavity in its middle."""
    import manifold3d as mf
    half = half or radius + 4.0
    solid = mf.Manifold.cube((2*half,)*3, True) - mf.Manifold.sphere(radius, 4*int(np.ceil(8*radius)))

    def onto(X):
        r = np.linalg.norm(X, axis=1)
        on, X = r < radius + 0.05, X.copy()
        X[on] *= (radius/r[on])[:, None]
        return X
    X, T = _mesh(solid, seed, onto)
    return SimpleNamespace(X=X, T=T, half=half, thick=None, flat=False, stress=lambda far: cavity_stress(radius, far), at=None)


# -------------------------------------------------------------------- the part, and what the verifier says
RULE = np.array([[1/3, 1/3, 1/3], *(np.roll([a, b, b], k) for a, b in ((0.0597158717897698, 0.4701420641051151), (0.7974269853530873, 0.1012865073234563)) for k in range(3))])
WEIGHT = np.array([0.225] + 3*[0.1323941527885062] + 3*[0.1259391805448272])


def tractions(X2, six, normal, area, stress):
    """The nodal forces of the tractions on flat faces with six nodes: three corners a, b, c, then the middles of ab, bc, ca."""
    a, b, c = RULE.T
    N = np.stack([a*(2*a - 1), b*(2*b - 1), c*(2*c - 1), 4*a*b, 4*b*c, 4*c*a], axis=1)
    F = np.zeros((len(X2), 3))
    for n, w, corners in zip(N, WEIGHT, RULE):
        s = stress(np.einsum("i,fik->fk", corners, X2[six[:, :3]]))
        S = s[:, [0, 3, 5, 3, 1, 4, 5, 4, 2]].reshape(-1, 3, 3)
        t = np.einsum("fij,fj->fi", S, normal)*(w*area)[:, None]
        for i in range(6):
            np.add.at(F, six[:, i], n[i]*t)
    return F.ravel()


def part(shape, fields, limit=1e6, exclude=1.0, joints=None):
    """The model of the shape, and what stands in for the loads of its problem file. fields: load case -> stress(x)."""
    h, t = shape.half, shape.thick or 2*shape.half
    low = 0 if shape.flat else -h
    face = lambda axis, at: {"plane": {"normal": axis, "offset": at}}
    sides = [face(axis, at) for k, axis in enumerate("xy") for at in (-h, h) if (np.abs(shape.X[boundary_faces(shape.T)[0], k] - at) < 1e-6).all(axis=1).any()]        # a wide groove leaves nothing of the face at x = -h
    d = {"geometry": {"file": "none.vtk"}, "material": {"name": "steel", "E": E, "nu": NU, "density": 7.8e-3},
         "regions": {"ends": [face("z", low), face("z", low + t)], "sides": sides}, "supports": [{"region": "ends", "fix": "z"}, {"region": "ends", "fix": "xy"}],
         "load_cases": {name: [{"region": "sides", "pressure": 1.0}] for name in fields}, "objective": "mass",
         "stress": {"exclude": exclude, **({"joints": joints} if joints else {})}, "constraints": {"max_stress": limit}}
    X, T = shape.X, shape.T
    m = build_model(load_problem(copy.deepcopy(d)), Mesh(X, T))

    def loads(X2, regions, problem, area=1.0):
        """Exact tractions on the outer faces. The supports only stop the block from moving as a whole (and along z, in the plane solutions)."""
        _, _, ends = add_midpoints(X, T)
        faces = m.regions["sides"].faces if shape.flat else np.vstack([m.regions["sides"].faces, m.regions["ends"].faces])
        six = np.stack(np.split(split_faces(faces, ends, len(X)), 4))
        six = np.c_[six[0, :, 0], six[1, :, 0], six[2, :, 0], six[3]]
        n = np.cross(X[faces[:, 1]] - X[faces[:, 0]], X[faces[:, 2]] - X[faces[:, 0]])
        size = np.linalg.norm(n, axis=1)
        F = np.stack([tractions(X2, six, n/size[:, None], size/2, fields[c]) for c in problem.load_cases], axis=1)
        at = lambda *p: 3*int(np.linalg.norm(X - np.array(p, float), axis=1).argmin())
        o, x, y = at(h, -h, low), at(h, h, low), at(h, -h, low + t)
        if shape.flat:
            fixed = np.union1d([o, o + 1, x], 3*np.unique(split_faces(m.regions["ends"].faces, ends, len(X))) + 2)
        else:
            fixed = np.array(sorted([o, o + 1, o + 2, x, x + 2, y]))
        return fixed, np.zeros((0, 3*len(X2))), F
    return m, loads


def judged(shape, fields, limit=1e6, exclude=1.0, joints=None, log=lambda *a: None, **how):
    """What the verifier says about this shape."""
    m, loads = part(shape, fields, limit, exclude, joints)
    with mock.patch("caldera.verify.supports_and_loads", loads):
        return verify(m.problem, m.nodes, m.tets, m.regions, exclude=m.exclude, log=log, **how)


def highest(shape, field, exclude=1.0):
    """The exact highest von Mises stress where it is read, in the plane shapes. It lies on the surface, or at the edge of the zone next to the outer faces."""
    p = shape.surface()
    p = p[(np.abs(p) <= shape.half - exclude).all(axis=1)]
    return float(mises(field(np.c_[p, np.zeros(len(p))])).max())
