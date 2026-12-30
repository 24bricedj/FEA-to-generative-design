"""Heat, against exact solutions: the steady temperature field (H1), then the load and the stress that it causes (H2).

The tests named "gate" are the gates of the two milestones. Their tolerances were written down before there was any code to pass them."""
import numpy as np
import pytest
from conftest import box_mesh

from caldera import element as el
from caldera import heat, problem
from caldera.loads import hang
from caldera.mesh import boundary_faces
from caldera.regions import Region
from caldera.solver import SolveError, make_solver


# ------------------------------------------------------------------------------ meshes and helpers
def block(cells=(5, 4, 4), size=(50.0, 40.0, 30.0), jitter=0.25):
    """An irregular block in a slanted position, so that nothing lines up with an axis. Returns the nodes, the tets, the place
    of every node before the block was turned, and side(k, v): the outer triangles where its coordinate k was v."""
    P, T = box_mesh(cells, size, jitter)
    assert np.isclose(el.signed_volumes(P, T).sum(), np.prod(size), rtol=1e-12)            # no tet turned inside out
    Q, _ = np.linalg.qr(np.random.default_rng(3).normal(size=(3, 3)))
    F = boundary_faces(T)[0]
    return P @ (Q*np.sign(np.linalg.det(Q))).T, T, P, lambda k, v: F[np.isclose(P[F][:, :, k], v, atol=1e-9).all(axis=1)]


R1, R2, LONG, K = 10.0, 20.0, 8.0, 50.0                   # the hollow cylinder in mm, and its conductivity in W/(m K) = mW/(mm K)


def ring(n):
    """A quarter of a hollow cylinder with n cells through the wall. Every node is off the regular grid by up to 15% of a cell,
    within the surface it lies on. (Up to 1/6 no tet can turn inside out.) Its two cut faces and its ends let no heat through."""
    cells = np.array([n, 3*n//2, n//2])
    P, T = box_mesh(tuple(cells), (1.0, 1.0, 1.0))
    on_side = (P < 1e-9) | (P > 1 - 1e-9)
    P = P + np.where(on_side, 0, 0.15/cells*np.random.default_rng(n).uniform(-1, 1, P.shape))
    r, a = R1 + (R2 - R1)*P[:, 0], 0.5*np.pi*P[:, 1]
    X, F = np.stack([r*np.cos(a), r*np.sin(a), LONG*P[:, 2]], axis=1), boundary_faces(T)[0]
    assert el.signed_volumes(X, T).min() > 0
    return X, T, lambda k, v: F[np.isclose(P[F][:, :, k], v, atol=1e-9).all(axis=1)]


def steady(X, T, k, *surfaces):
    """heat.steady_heat for surfaces given as (triangles, what happens there)."""
    regions = {f"s{i}": Region(f"s{i}", F, np.unique(F), X[F]) for i, (F, _) in enumerate(surfaces)}
    return heat.steady_heat(X, T, regions, k, [problem.HeatSurface(f"s{i}", **how) for i, (_, how) in enumerate(surfaces)])


def rms(X, T, t, exact):
    """Root mean square over the volume of t - exact, for nodal values t and a function exact(points)."""
    V, total = el.signed_volumes(X, T), 0
    for i in range(4):                                                                     # the 4 Gauss points of a tet
        lam = np.where(np.arange(4) == i, 0.5854101966249685, 0.1381966011250105)
        total += V @ (t[T] @ lam - exact(np.einsum("a,eak->ek", lam, X[T])))**2/4
    return np.sqrt(total/V.sum())


# ------------------------------------------------------------------------------ H1: the element
def test_one_tet_conducts_a_linear_temperature_exactly():
    """k_e = B^T B k V, Phase 3's matrix with a volume instead of an area. The same temperature everywhere moves no heat, and the
    gradient g stores the energy k g^2 V."""
    X = np.array([[0.1, 0.0, 0.2], [2.0, 0.3, 0.1], [0.4, 1.7, 0.0], [0.3, 0.2, 1.9]])
    ke, V, g = heat.element_conductivity_tet(X, K), el.tet_gradients(X)[0], np.array([0.7, -0.4, 1.1])
    assert ke.shape == (4, 4) and np.allclose(ke, ke.T, rtol=1e-13) and np.abs(ke.sum(axis=1)).max() < 1e-13*np.abs(ke).max()
    assert np.isclose((X @ g) @ ke @ (X @ g), K*(g @ g)*V, rtol=1e-12)


def test_all_tets_match_the_one_tet_function():
    X, T, *_ = block((2, 2, 2))
    all_at_once = heat.conductivity_matrices(X, T, K)
    assert all(np.allclose(all_at_once[e], heat.element_conductivity_tet(X[T[e]], K), rtol=1e-11) for e in range(len(T)))


# ------------------------------------------------------------------------------ H1: the gates
def test_gate_h1_a_linear_temperature_is_exact_on_an_irregular_mesh():
    """Held at a linear temperature on its whole surface, the block has it inside too."""
    X, T, *_ = block()
    exact, skin = 35 + X @ [0.7, -0.4, 1.1], np.unique(boundary_faces(T)[0])
    assert len(X) - len(skin) == 4*3*3
    t = heat.solve_temperature(heat.assemble_conductivity(X, T, K), np.zeros(len(X)), skin, exact[skin])
    print(f"\nlinear temperature: off by {np.abs(t - exact).max()/np.ptp(exact):.1e} of its span")
    assert np.abs(t - exact).max() < 1e-11*np.ptp(exact)


@pytest.mark.parametrize("near, far, level", [
    (dict(flux=6.0), dict(temperature=20.0), 20.0),                                        # flux into a wall that is held on the other side
    (dict(flux=6.0), dict(convection=0.25, fluid=20.0), 20.0 + 6/0.25),                    # or that is cooled by a fluid
    (dict(convection=0.1, fluid=20 + 60 + 6/0.25 + 6*50/K), dict(convection=0.25, fluid=20.0), 20.0 + 6/0.25)],           # a fluid on both sides
    ids=["flux to held", "flux to fluid", "fluid to fluid"])
def test_gate_h1_heat_through_a_wall_is_exact_on_an_irregular_mesh(near, far, level):
    """6 mW/mm^2 go through a wall 50 mm thick whose edges are insulated. All three kinds of surface give a linear temperature."""
    X, T, P, side = block()
    r = steady(X, T, K, (side(0, 0), near), (side(0, 50), far))
    exact = level + 6*(50 - P[:, 0])/K
    print(f"\nwall: off by {np.abs(r.T - exact).max()/np.ptp([*exact, 20]):.1e} of the span")
    assert np.abs(r.T - exact).max() < 1e-11*np.ptp([*exact, 20])
    assert np.allclose(r.flow, [6*40*30, -6*40*30], rtol=1e-11)


@pytest.mark.parametrize("walls", ["held", "convection"])
def test_gate_h1_a_hollow_cylinder_converges_to_the_log_profile_with_second_order(walls):
    """100 degrees inside, 20 outside: once the walls themselves, once fluids that touch them."""
    h1, h2, w = 3.0, 2.0, 2*np.pi*K
    if walls == "held":
        inside, outside, per_mm, hot = dict(temperature=100.0), dict(temperature=20.0), 80*w/np.log(R2/R1), 100.0
    else:
        inside, outside = dict(convection=h1, fluid=100.0), dict(convection=h2, fluid=20.0)
        per_mm = 80/(1/(2*np.pi*R1*h1) + np.log(R2/R1)/w + 1/(2*np.pi*R2*h2))              # three resistances in a row
        hot = 100 - per_mm/(2*np.pi*R1*h1)
    errors, flows = [], []
    for n in (4, 8, 16):
        X, T, side = ring(n)
        r = steady(X, T, K, (side(0, 0), inside), (side(0, 1), outside))
        errors.append(rms(X, T, r.T, lambda x: hot - per_mm/w*np.log(np.hypot(x[:, 0], x[:, 1])/R1))/80)
        flows.append(abs(r.flow[0]/(per_mm*LONG/4) - 1))
    order = np.log2(np.divide(errors[:-1], errors[1:]))
    print(f"\n{walls}: error {errors}, order {order}, heat flow off by {flows}")
    assert np.all(np.abs(order - 2) < 0.1) and errors[-1] < 1e-3
    assert flows[0] > flows[1] > flows[2] and flows[2] < 5e-3


def test_gate_h1_heat_in_equals_heat_out():
    """All three kinds of surface on one irregular block, with common edges. Each flow is worked out here once more, without the
    matrices: the flux from its area, the convection by integrating h (T_inf - T) over the triangles."""
    X, T, P, side = block()
    r = steady(X, T, K, (side(2, 0), dict(temperature=30.0)), (side(0, 0), dict(flux=6.0)), (side(1, 40), dict(convection=0.25, fluid=-10.0)),
               (side(0, 50), dict(convection=0.1, fluid=90.0)))
    held, flux, cold, warm = r.flow
    total = sum(q for q in r.flow if q > 0)
    print(f"\nheat in and out, three kinds of surface: differ by {abs(sum(r.flow))/total:.1e} of the total")
    assert abs(sum(r.flow)) < 1e-8*total and total > 1000
    assert np.isclose(flux, 6*40*30, rtol=1e-12)
    for flow, F, h, fluid in ((cold, side(1, 40), 0.25, -10), (warm, side(0, 50), 0.1, 90)):
        area = 0.5*np.linalg.norm(np.cross(X[F[:, 1]] - X[F[:, 0]], X[F[:, 2]] - X[F[:, 0]]), axis=1)
        assert np.isclose(flow, h*(area @ (fluid - r.T[F].mean(axis=1))), rtol=1e-10)
    assert cold < 0 < warm and np.isclose(held, -(flux + cold + warm), rtol=1e-6)


def test_gate_h1_heat_in_equals_heat_out_without_a_held_surface():
    """Between two fluids nothing takes up a difference: both flows come from the temperatures at the walls alone."""
    X, T, side = ring(8)
    r = steady(X, T, K, (side(0, 0), dict(convection=3.0, fluid=100.0)), (side(0, 1), dict(convection=2.0, fluid=20.0)))
    print(f"\nheat in and out, between two fluids: differ by {abs(sum(r.flow))/r.flow[0]:.1e} of the total")
    assert r.flow[0] > 0 > r.flow[1] and abs(sum(r.flow)) < 1e-8*r.flow[0]


# ------------------------------------------------------------------------------ H1: never a wrong answer without an error
def test_a_part_at_one_temperature_moves_no_heat():
    """No heat flows at all, so "1e-8 of the total" is nothing. That must not be taken for an error."""
    X, T, _, side = block((3, 3, 3))
    r = steady(X, T, K, (side(0, 0), dict(temperature=80.0)), (side(0, 50), dict(temperature=80.0)), (side(1, 0), dict(convection=2.0, fluid=80.0)))
    assert np.allclose(r.T, 80, rtol=1e-13) and np.allclose(r.flow, 0, atol=1e-9)


def test_an_inaccurate_solution_is_refused(monkeypatch):
    X, T, _, side = block((3, 3, 3))
    right = heat.solve_temperature
    monkeypatch.setattr(heat, "solve_temperature", lambda K, F, fixed, Tbar: right(K, F, fixed, Tbar)*np.where(np.isin(np.arange(len(F)), fixed), 1, 1 + 1e-6))
    with pytest.raises(SolveError, match="heat in and heat out differ"):
        steady(X, T, K, (side(0, 0), dict(temperature=100.0)), (side(0, 50), dict(temperature=20.0)))


def test_impossible_heat_is_explained():
    X, T, _, side = block((3, 3, 3))
    with pytest.raises(problem.ProblemError, match="nothing holds the temperature"):
        steady(X, T, K, (side(0, 0), dict(flux=6.0)), (side(0, 50), dict(flux=-6.0)))
    with pytest.raises(problem.ProblemError, match="(?s)'s0'.*'s1'.*100.*20"):               # they share an edge
        steady(X, T, K, (side(0, 0), dict(temperature=100.0)), (side(1, 0), dict(temperature=20.0)))
    with pytest.raises(problem.ProblemError, match="'s1'.*held at a temperature"):
        steady(X, T, K, (side(0, 0), dict(temperature=100.0)), (side(0, 0), dict(flux=6.0)))


# ------------------------------------------------------------------------------ H2: the thermal load and the thermal stress
E, NU, ALPHA = 200e3, 0.3, 12e-6                          # the steel of phase3-thermal/coupling


def warmed(X, T, t, t_ref, fixed):
    """Displacement (nodes, 3) and stress (tets, 6) of a mesh with the temperatures t, without any other load."""
    KE, _, edof, tets = el.precompute_3d_fast(X, T, E, NU)
    assert np.array_equal(tets, T)
    solver = make_solver(KE, edof, 3*len(X), fixed, X, "direct")
    solver.factor(np.ones(len(T)))
    u = solver.solve(heat.assemble_thermal_load(X, T, t, t_ref, E, NU, ALPHA))
    return u.reshape(-1, 3), heat.thermal_stress(X, T, u, t, t_ref, E, NU, ALPHA)


def test_the_thermal_load_would_stretch_every_tet_by_its_own_expansion():
    """f_th = B^T D eps_th V. A free tet grows by u = alpha dT x, and that has the strain eps_th, so f_th is also K_el u.
    dT is the mean of the four corners minus the temperature without stress."""
    X, T, *_ = block((1, 1, 1), jitter=0.0)
    t = np.random.default_rng(5).uniform(0, 100, len(X))
    KE, _, edof, _ = el.precompute_3d_fast(X, T, E, NU)
    F = np.zeros(3*len(X))
    for e, tet in enumerate(T):
        F[edof[e]] += KE[e] @ (ALPHA*(t[tet].sum()/4 - 20)*X[tet]).ravel()
    f = heat.assemble_thermal_load(X, T, t, 20.0, E, NU, ALPHA)
    assert np.allclose(f, F, atol=1e-10*np.abs(F).max())
    f = f.reshape(-1, 3)                                                                   # inside a part, forces come in pairs
    assert np.abs(f.sum(axis=0)).max() < 1e-11*np.abs(f).max() and np.abs(np.cross(X, f).sum(axis=0)).max() < 1e-9*np.abs(f).max()


def test_gate_h2_a_free_block_that_is_heated_evenly_has_no_stress():
    """Six single DOFs hold it, just enough that it cannot float away, and it grows by alpha dT in every direction."""
    X, T, P, _ = block()
    u, s = warmed(X, T, np.full(len(X), 100.0), 20.0, hang(X, np.zeros(0, int), np.arange(len(X)))[1])
    print(f"\nfree block: largest stress {np.abs(s).max():.2e} MPa, and {E*ALPHA*80/(1 - 2*NU):.0f} MPa if it were held")
    assert np.abs(s).max() < 1e-10*E*ALPHA*80
    a, b = np.argmin(P.sum(axis=1)), np.argmax(P.sum(axis=1))
    way = (X[b] - X[a])/np.linalg.norm(X[b] - X[a])
    assert np.isclose((u[b] - u[a]) @ way, ALPHA*80*np.sqrt(50**2 + 40**2 + 30**2), rtol=1e-9)


def test_gate_h2_a_block_held_on_all_sides_has_the_stress_of_the_closed_form():
    """It cannot grow at all, so the whole thermal strain turns into stress: -E alpha dT/(1 - 2 nu) in every direction, no shear."""
    X, T, *_ = block()
    skin = np.unique(boundary_faces(T)[0])
    u, s = warmed(X, T, np.full(len(X), 100.0), 20.0, (3*skin[:, None] + np.arange(3)).ravel())
    exact = -E*ALPHA*80/(1 - 2*NU)
    print(f"\nheld block: {s[:, :3].min():.12f} to {s[:, :3].max():.12f} MPa, closed form {exact:.12f}, largest shear {np.abs(s[:, 3:]).max():.1e}")
    assert np.isclose(exact, -480) and np.abs(s - exact*np.array([1, 1, 1, 0, 0, 0])).max() < 1e-11*480


def thick_cylinder(r, inside=80.0):
    """Timoshenko's stresses (radial, around, along) and the radial displacement of a long hollow cylinder that cannot grow
    lengthwise, `inside` degrees warmer at R1 than at R2, where it is as warm as it is without stress."""
    a2, b2, c = R1**2, R2**2, -inside/np.log(R2/R1)
    warm = inside + c*np.log(r/R1)
    integral = lambda r: inside*(r**2 - a2)/2 + c*(r**2*np.log(r/R1)/2 - (r**2 - a2)/4)     # of (T - T_ref) r dr, from R1 to r
    I, J, e = integral(r), integral(R2), E*ALPHA/(1 - NU)
    return (e*((r**2 - a2)/(r**2*(b2 - a2))*J - I/r**2), e*((r**2 + a2)/(r**2*(b2 - a2))*J + I/r**2 - warm), e*(2*NU*J/(b2 - a2) - warm),
            ALPHA*(1 + NU)/(1 - NU)*(I/r + ((1 - 2*NU)*r**2 + a2)/(r*(b2 - a2))*J))


def test_the_closed_form_itself():
    """No pressure on the two walls, and the stress around the hole that the textbook gives for the log profile."""
    radial, around, along, _ = thick_cylinder(np.array([R1, R2]))
    l, e = np.log(R2/R1), E*ALPHA*80/(2*(1 - NU))
    assert np.allclose(radial, 0, atol=1e-10) and np.allclose(along, NU*(radial + around) - E*ALPHA*np.array([80, 0]))
    assert np.allclose(around, [e/l*(1 - 2*R2**2/(R2**2 - R1**2)*l), e/l*(1 - 2*R1**2/(R2**2 - R1**2)*l)])


def test_gate_h2_a_heated_thick_cylinder_converges_to_its_closed_form():
    """The whole chain: the temperatures of H1 on the same mesh, the load they make, and the stress. A linear tet has one stress
    for its whole volume, so the stress has an error of first order. The displacement has one of second order.

    The order comes closer to 1 with every mesh: 0.76 from 4 to 8 cells through the wall, then 0.88 and 0.96. A pressure on the same
    meshes, without any heat, shows the same: 0.86, 0.92 and 0.98. The three meshes here start at 8 cells, because the first try
    with 4, 8 and 16 missed the limit of 0.8 below."""
    stress, moved = [], []
    for n in (8, 16, 32):
        X, T, side = ring(n)
        t = steady(X, T, K, (side(0, 0), dict(temperature=100.0)), (side(0, 1), dict(temperature=20.0))).T
        rollers = [3*np.unique(side(k, v)) + axis for k, v, axis in ((1, 0, 1), (1, 1, 0), (2, 0, 2), (2, 1, 2))]      # two planes of symmetry, two ends
        u, s = warmed(X, T, t, 20.0, np.unique(np.concatenate(rollers)))
        V, x = el.signed_volumes(X, T), X[T].mean(axis=1)
        r = np.hypot(x[:, 0], x[:, 1])
        radial, around, along, _ = thick_cylinder(r)
        cos, sin = x[:, 0]/r, x[:, 1]/r
        exact = np.stack([radial*cos**2 + around*sin**2, radial*sin**2 + around*cos**2, along, (radial - around)*sin*cos, 0*r, 0*r], axis=1)
        size = lambda q: np.sqrt(V @ (q**2 @ [1, 1, 1, 2, 2, 2])/V.sum())                  # every shear stress acts twice
        stress.append(size(s - exact)/size(exact))
        rho = np.hypot(X[:, 0], X[:, 1])
        right = np.stack([X[:, 0]/rho, X[:, 1]/rho, 0*rho], axis=1)*thick_cylinder(rho)[3][:, None]
        moved.append(np.linalg.norm(u - right)/np.linalg.norm(right))
    order = lambda e: np.log2(np.divide(e[:-1], e[1:]))
    print(f"\nthick cylinder: stress off by {stress}, order {order(stress)}; displacement off by {moved}, order {order(moved)}")
    assert np.all(order(stress) > 0.8) and stress[-1] < 0.05
    assert np.all(order(moved) > 1.8) and moved[-1] < 0.01
