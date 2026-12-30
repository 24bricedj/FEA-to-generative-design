"""Thermal stress on quadratic tets, against exact solutions.

A linear tet has one strain for its whole volume. A temperature that changes inside it wants another strain at every point, and what the tet
cannot follow comes out as stress that is not there. The tests named "gate" were written down, with their limits, before there was any code to pass them."""
from fractions import Fraction

import numpy as np
import pytest
from conftest import box_mesh
from scipy import sparse
from test_heat import ALPHA, E, K, LONG, NU, R1, R2, block, ring, steady, thick_cylinder, warmed

from caldera import element as el
from caldera import heat_quadratic as hq
from caldera.loads import hang
from caldera.mesh import boundary_faces

GAUSS = [np.where(np.arange(4) == k, 0.5854101966249685, 0.1381966011250105) for k in range(4)]


# ------------------------------------------------------------------------------ helpers
def warmed_quadratic(X, T, t, t_ref, held, at=np.eye(4)):
    """Displacement and stress of a part with the corner temperatures t and no other load. held(all nodes, number of corners) gives the fixed DOFs."""
    X2, T2, ends = el.add_midpoints(X, T)
    F = hq.thermal_load(X, T, T2, t, t_ref, E, NU, ALPHA)
    u = hq.displacements(X, T, T2, ends, held(X2, len(X)), F, E, NU)
    return X2, u.reshape(-1, 3), hq.stress(X, T, T2, u, E, NU, t, t_ref, ALPHA, at)


def free(X2, n):
    """Six single DOFs at corners, just enough that a part cannot float away."""
    return hang(X2, np.zeros(0, int), np.arange(n))[1]


def on_planes(*planes):
    """Rollers: (axis, value) holds every node with that coordinate along that axis."""
    return lambda X2, n=0: np.unique(np.concatenate([3*np.where(np.abs(X2[:, k] - v) < 1e-9)[0] + k for k, v in planes]))


def shell(n):
    """An eighth of a hollow sphere with n cells through the wall. Its surface is one face of an octahedron, cut into triangles and blown up to a sphere.
    Every prism between two layers becomes three tets, and their corners are sorted by number, so that neighbours fit. Inner nodes are off
    the regular grid by up to 15% of a cell."""
    m, rng = 2*n, np.random.default_rng(n)
    i, j = (q.ravel() for q in np.meshgrid(range(m + 1), range(m + 1), indexing="ij"))
    i, j = i[i + j <= m], j[i + j <= m]
    number = np.full((m + 2, m + 2), -1)
    number[i, j] = np.arange(len(i))
    up, down = i + j < m, i + j < m - 1
    flat = np.sort(np.vstack([np.c_[number[i, j], number[i + 1, j], number[i, j + 1]][up], np.c_[number[i + 1, j], number[i + 1, j + 1], number[i, j + 1]][down]]), axis=1)
    X = []
    for k in range(n + 1):
        P = np.stack([i, j, m - i - j], axis=1)/m
        P = P + np.where((P < 1e-9).any(axis=1)[:, None], 0, 0.15/m*rng.uniform(-1, 1, P.shape))
        r = k + (0 < k < n)*0.15*rng.uniform(-1, 1, len(P))
        X.append(P/np.linalg.norm(P, axis=1)[:, None]*(R1 + (R2 - R1)*r/n)[:, None])
    a, b, c = (np.concatenate([flat[:, q] + k*len(i) for k in range(n)]) for q in range(3))
    N = len(i)
    X, T = np.vstack(X), np.vstack([np.c_[a, b, c, c + N], np.c_[a, b, b + N, c + N], np.c_[a, a + N, b + N, c + N]])
    T = el.fix_orientation(X, T)
    F, r = boundary_faces(T)[0], np.linalg.norm(X, axis=1)
    assert el.signed_volumes(X, T).min() > 0 and abs(el.signed_volumes(X, T).sum()/(np.pi/6*(R2**3 - R1**3)) - 1) < 0.12/n
    return X, T, lambda R: F[np.isclose(r[F], R, atol=1e-9).all(axis=1)]


def hollow_sphere(r, inside=80.0):
    """Radial and tangential stress and the radial displacement of a free hollow sphere, `inside` degrees warmer at R1 than at R2, where
    it is as warm as it is without stress (Timoshenko and Goodier, Theory of Elasticity, thermal stresses in a sphere)."""
    a3, b3, c = R1**3, R2**3, inside*R1/(R2 - R1)
    warm, integral = c*(R2/r - 1), lambda r: c*(R2*(r**2 - R1**2)/2 - (r**3 - a3)/3)       # of (T - T_ref) r^2 dr, from R1 to r
    I, J, e = integral(r), integral(R2), 2*E*ALPHA/(1 - NU)
    return (e*((r**3 - a3)/((b3 - a3)*r**3)*J - I/r**3), e*((2*r**3 + a3)/(2*(b3 - a3)*r**3)*J + I/(2*r**3) - warm/2),
            ALPHA/(1 - NU)*((1 + NU)*I/r**2 + (2*(1 - 2*NU)*r + (1 + NU)*a3/r**2)/(b3 - a3)*J), warm)


def off_by(X, T, s, exact):
    """Error of the stress at the 4 Gauss points of every tet, as a share of the exact stress (root mean square over the volume)."""
    size = lambda q: np.sqrt((el.signed_volumes(X, T)[:, None]*(q**2 @ [1, 1, 1, 2, 2, 2])).sum())       # every shear stress acts twice
    right = exact(np.einsum("ga,eak->egk", np.array(GAUSS), X[T]))
    return size(s - right)/size(right)


def in_cylinder(x):
    r = np.hypot(x[..., 0], x[..., 1])
    radial, around, along, _ = thick_cylinder(r)
    cos, sin = x[..., 0]/r, x[..., 1]/r
    return np.stack([radial*cos**2 + around*sin**2, radial*sin**2 + around*cos**2, along, (radial - around)*sin*cos, 0*r, 0*r], axis=-1)


def in_sphere(x):
    r = np.linalg.norm(x, axis=-1)
    radial, around, *_ = hollow_sphere(r)
    n = x/r[..., None]
    part = lambda i, j: (radial - around)*n[..., i]*n[..., j] + (around if i == j else 0)
    return np.stack([part(0, 0), part(1, 1), part(2, 2), part(0, 1), part(1, 2), part(0, 2)], axis=-1)


def order(e):
    return np.log2(np.divide(e[:-1], e[1:]))


# ------------------------------------------------------------------------------ the pieces
def test_the_closed_form_of_the_sphere_itself():
    """No pressure on its two walls, equilibrium, and Hooke's law with the thermal strain."""
    assert np.allclose(np.array(hollow_sphere(np.array([R1, R2])))[0], 0, atol=1e-10)
    r, h = np.linspace(R1 + 0.1, R2 - 0.1, 50), 1e-4
    radial, around, u, warm = hollow_sphere(r)
    slope = lambda k: (hollow_sphere(r + h)[k] - hollow_sphere(r - h)[k])/(2*h)
    assert np.allclose(slope(0) + 2*(radial - around)/r, 0, atol=1e-5)
    assert np.allclose(slope(2), (radial - 2*NU*around)/E + ALPHA*warm, atol=1e-9)
    assert np.allclose(u/r, (around - NU*(radial + around))/E + ALPHA*warm, atol=1e-12)


def test_the_thermal_load_is_the_integral_over_every_tet():
    """f_th = integral of B^T D eps_th dV. Here it is added up with many random points instead of the closed table, and it is in balance."""
    X, T, *_ = block((1, 1, 1), jitter=0.0)
    X2, T2, _ = el.add_midpoints(X, T)
    t, rng = np.random.default_rng(5).uniform(0, 100, len(X)), np.random.default_rng(1)
    F, D, m = np.zeros((len(X2), 3)), el.iso_D_3d(E, NU), np.array([1, 1, 1, 0, 0, 0])
    V, G = el.all_gradients(X, T)
    for lam, w in [(np.array(p), 0.25) for p in GAUSS]:                                     # exact for quadratic functions, and this one is quadratic
        for e, tet in enumerate(T):
            pressure = (D @ (ALPHA*(lam @ t[tet] - 20)*m))[0]
            F[T2[e]] += w*V[e]*pressure*(el.quadratic_slopes(lam) @ np.reshape(G[e], (3, 4)).T)
    f = hq.thermal_load(X, T, T2, t, 20.0, E, NU, ALPHA).reshape(-1, 3)
    assert np.allclose(f, F, atol=1e-10*np.abs(F).max())
    assert np.abs(f.sum(axis=0)).max() < 1e-11*np.abs(f).max() and np.abs(np.cross(X2, f).sum(axis=0)).max() < 1e-9*np.abs(f).max()


# ------------------------------------------------------------------------------ the gates
@pytest.mark.parametrize("cells", [1, 2, 4])
def test_gate_a_free_block_with_a_linear_temperature_has_no_stress(cells):
    """10 mm thick, 20 C on one side and 120 C on the other. It bends into a bowl, and nothing holds it back. Linear tets show up to 90, 78 and 51 MPa."""
    X, T = box_mesh((3*cells, 3*cells, cells), (30.0, 30.0, 10.0))
    t = 20 + 10*X[:, 2]
    _, _, s = warmed_quadratic(X, T, t, 20.0, free)
    linear = el.mises(warmed(X, T, t, 20.0, free(X, len(X)))[1]).max()
    print(f"\nfree block, {cells} cells through the thickness: up to {np.abs(s).max():.1e} MPa, with linear tets {linear:.1f} MPa")
    assert np.abs(s).max() < 1e-10*E*ALPHA*100 and linear > 50


def test_gate_the_same_in_any_direction_on_an_irregular_mesh():
    X, T, *_ = block()
    way = np.array([1.0, -2.0, 0.5])
    _, u, s = warmed_quadratic(X, T, 20 + X @ way, 20.0, free)
    assert np.abs(s).max() < 1e-10*E*ALPHA*np.ptp(X @ way) and np.abs(u).max() > 0.01


def test_gate_a_thick_cylinder_converges_faster_than_with_linear_tets():
    """The temperatures come from H1 on the same mesh. The nodes lie on the round walls and the sides of the tets are straight, so near the walls the shape
    itself is a little wrong. That costs quadratic tets half an order in theory: 1.5 instead of 2. Linear ones have 1 at best."""
    found = []
    for n in (4, 8, 16):
        X, T, side = ring(n)
        t = steady(X, T, K, (side(0, 0), dict(temperature=100.0)), (side(0, 1), dict(temperature=20.0))).T
        held = on_planes((0, 0.0), (1, 0.0), (2, 0.0), (2, LONG))
        one = warmed(X, T, t, 20.0, held(X))[1]
        found.append((off_by(X, T, np.repeat(one[:, None], 4, axis=1), in_cylinder), off_by(X, T, warmed_quadratic(X, T, t, 20.0, held, GAUSS)[2], in_cylinder)))
    linear, quadratic = np.array(found).T
    print(f"\nthick cylinder, 4, 8, 16 cells: linear {(100*linear).round(2)}% off, order {order(linear).round(2)}; quadratic {(100*quadratic).round(3)}%, order {order(quadratic).round(2)}")
    assert (quadratic < linear).all() and (order(quadratic) > order(linear) + 0.25).all() and quadratic[-1] < 0.25*linear[-1]


def test_gate_a_hollow_sphere_converges_faster_than_with_linear_tets():
    found, moved = [], []
    for n in (4, 8, 12):
        X, T, wall = shell(n)
        t = steady(X, T, K, (wall(R1), dict(temperature=100.0)), (wall(R2), dict(temperature=20.0))).T
        held = on_planes((0, 0.0), (1, 0.0), (2, 0.0))
        one = warmed(X, T, t, 20.0, held(X))[1]
        X2, u, s = warmed_quadratic(X, T, t, 20.0, held, GAUSS)
        found.append((off_by(X, T, np.repeat(one[:, None], 4, axis=1), in_sphere), off_by(X, T, s, in_sphere)))
        r = np.linalg.norm(X, axis=1)
        moved.append(np.abs(np.einsum("ij,ij->i", u[:len(X)], X)/r - hollow_sphere(r)[2]).max()/hollow_sphere(r)[2].max())
    steps = np.log([8/4, 12/8])
    linear, quadratic = np.array(found).T
    slopes = [np.log(e[:-1]/e[1:])/steps for e in (linear, quadratic)]
    print(f"\nhollow sphere, 4, 8, 12 cells: linear {(100*linear).round(2)}% off, order {slopes[0].round(2)}; quadratic {(100*quadratic).round(3)}%, order {slopes[1].round(2)}; "
          f"displacement {(100*np.array(moved)).round(3)}%")
    assert (quadratic < linear).all() and (slopes[1] > slopes[0] + 0.25).all() and quadratic[-1] < 0.3*linear[-1] and moved[-1] < 0.01


def test_gate_even_heating_agrees_with_h2():
    """A free block has no stress, and one that is held on all sides has -E alpha dT/(1 - 2 nu) in every direction, as with linear tets."""
    X, T, *_ = block()
    warm = np.full(len(X), 100.0)
    _, _, s = warmed_quadratic(X, T, warm, 20.0, free)
    assert np.abs(s).max() < 1e-10*E*ALPHA*80
    skin = lambda X2, n=0: (3*np.unique(boundary_faces(T)[0])[:, None] + np.arange(3)).ravel()
    edges = lambda X2, n: np.union1d(skin(X2), _on_the_skin(X, T))
    _, _, s = warmed_quadratic(X, T, warm, 20.0, edges)
    linear = warmed(X, T, warm, 20.0, skin(X))[1]
    assert np.abs(s + 480*np.array([1, 1, 1, 0, 0, 0])).max() < 1e-10*480 and np.abs(s - linear[:, None]).max() < 1e-10*480


def _on_the_skin(X, T):
    """The DOFs of the midpoints on the surface."""
    from caldera.curved import split_faces
    F, (_, _, ends) = boundary_faces(T)[0], el.add_midpoints(X, T)
    nodes = np.unique(split_faces(F, ends, len(X)))
    return (3*nodes[nodes >= len(X)][:, None] + np.arange(3)).ravel()


# --------------------------------------------------------------------- more digits (found while the review was repaired)
def test_what_is_left_over_is_right_where_a_double_has_no_digits_left():
    """b is K x as a double gives it. So its rounding error is left over, and K times a very small rest. Exact fractions say how much that is."""
    rng = np.random.default_rng(0)
    K = sparse.random(60, 60, 0.5, "csr", random_state=1, data_rvs=lambda n: 1e6*rng.normal(size=n))
    x, rest = (rng.normal(size=(60, 2))*[1.0, 1e-3]*[[q]] for q in (1.0, 1e-12))
    x = hq.cut(x, np.abs(x).max(axis=0))
    b = K @ x
    exact = np.array([[float(Fraction(b[i, c]) - sum(Fraction(K[i, j])*(Fraction(x[j, c]) + Fraction(rest[j, c])) for j in K[i].indices)) for c in range(2)] for i in range(60)])
    wrong = lambda r: np.abs(r - exact).max(axis=0)/np.abs(exact).max(axis=0)
    for slabs in ([K[:24], K[24:]], [K[:24].tobsr((3, 3)), K[24:].tobsr((3, 3))]):
        assert (wrong(hq.left_over(slabs, b, x, rest)) < 1e-9).all()
    assert (wrong(b - K @ (x + rest)) > 1e-6).all()                                                       # what the solver does


def test_the_unit_load_of_a_ball_joint_reaches_the_tolerance():
    """The part hangs from single points then, so a small load turns all of it, and the forces are differences of large numbers. The solver stopped at 7e-12 and said "did not converge". With the
    tolerance of the check, 1e-10, that happened above 100,000 elements. The work of either load on the way of the other one has to be the same (Betti)."""
    X, T = box_mesh((10, 10, 4), (20.0, 20.0, 8.0))
    X2, T2, ends = el.add_midpoints(X, T)
    side = np.where(X2[:, 0] == 20)[0]
    F = np.zeros((3*len(X2), 2))
    F[:, 0] = hq.thermal_load(X, T, T2, 20 + 3*X[:, 2]**2, 20.0, E, NU, ALPHA)
    F[3*side + 2, 1] = 1/len(side)
    U = hq.displacements(X, T, T2, ends, free(X2, len(X)), F, E, NU, tol=1e-12)
    assert F[:, 0] @ U[:, 1] == pytest.approx(F[:, 1] @ U[:, 0], rel=1e-9) and abs(F[:, 1] @ U[:, 0]) > 1e-3
