"""Both solvers give the right answer, and refuse to return a wrong one."""
import numpy as np
import pytest
from conftest import box_mesh
from scipy.sparse.linalg import spsolve

from caldera import solver as sv
from caldera.element import precompute_3d_fast


@pytest.fixture(scope="module")
def beam():
    """A cantilever with random densities from solid to almost empty, two load cases.
    Large enough (1728 DOFs) that multigrid really uses coarser levels: below 500 DOFs
    it just factorizes, and a test of it would prove nothing."""
    X, T = box_mesh((15, 5, 5), (15, 5, 5), jitter=0.2)
    KE, V, edof, T = precompute_3d_fast(X, T, 1.0, 0.3)
    fixed = (3*np.where(X[:, 0] < 1e-9)[0][:, None] + np.arange(3)).ravel()
    F = np.zeros((3*len(X), 2))
    tip = np.where(X[:, 0] > 15 - 1e-9)[0]
    F[3*tip + 2, 0] = 1.0
    F[3*tip + 1, 1] = -2.0
    E = 1e-9 + (1 - 1e-9)*np.random.default_rng(0).uniform(0, 1, len(T))**3
    return dict(X=X, KE=KE, edof=edof, ndof=3*len(X), fixed=fixed, F=F, E=E)


def reference(b):
    ed, n = b["edof"], b["ndof"]
    K = np.zeros((n, n))
    for e in range(len(ed)):
        K[np.ix_(ed[e], ed[e])] += b["E"][e]*b["KE"][e]
    free = np.setdiff1d(np.arange(n), b["fixed"])
    U = np.zeros_like(b["F"])
    U[free] = np.linalg.solve(K[np.ix_(free, free)], b["F"][free])
    return U


def test_direct_solver_matches_a_dense_solve(beam):
    s = sv.DirectSolver(beam["KE"], beam["edof"], beam["ndof"], beam["fixed"])
    s.factor(np.ones(len(beam["KE"])))                       # a first design, then the real one
    s.factor(beam["E"])
    U, ref = s.solve(beam["F"]), reference(beam)
    assert np.allclose(U, ref, rtol=1e-6, atol=1e-7*np.abs(ref).max())
    assert np.allclose(s.solve(beam["F"][:, 1]), U[:, 1], rtol=1e-10)
    assert s.residual < 1e-10


def test_multigrid_matches_the_direct_solver(beam):
    m = sv.MultigridSolver(beam["KE"], beam["edof"], beam["ndof"], beam["fixed"], beam["X"], tol=1e-10)
    m.factor(beam["E"])
    ref = reference(beam)
    assert np.allclose(m.solve(beam["F"]), ref, atol=1e-6*np.abs(ref).max())


@pytest.mark.parametrize("kind", ["direct", "multigrid"])
def test_a_loose_part_raises_instead_of_returning_numbers(beam, kind):
    one_dof = np.array([0])                                    # 5 rigid motions left free
    s = sv.make_solver(beam["KE"], beam["edof"], beam["ndof"], one_dof, beam["X"], kind)
    with pytest.raises(sv.SolveError):
        s.factor(np.ones(len(beam["KE"])))
        s.solve(beam["F"])


def test_unconverged_cg_raises_instead_of_warning(beam):
    m = sv.MultigridSolver(beam["KE"], beam["edof"], beam["ndof"], beam["fixed"], beam["X"], maxiter=2)
    m.factor(beam["E"])
    with pytest.raises(sv.SolveError, match="did not converge"):
        m.solve(beam["F"])


def test_auto_picks_direct_when_it_fits(beam):
    s = sv.make_solver(beam["KE"], beam["edof"], beam["ndof"], beam["fixed"], beam["X"])
    assert isinstance(s, sv.DirectSolver) == sv.have_pardiso()


def test_without_pardiso_the_filter_still_works(beam, monkeypatch):
    from scipy.sparse import random as sprandom, eye, triu
    A = sprandom(60, 60, 0.05, random_state=0)
    A = (A @ A.T + eye(60)).tocsr()
    b = np.arange(60.0)
    fast = sv.Factorization(triu(A)).factor().solve(b)
    monkeypatch.setattr(sv, "_new_pardiso", lambda: None)
    slow = sv.Factorization(triu(A)).factor().solve(b)
    assert np.allclose(fast, spsolve(A.tocsc(), b)) and np.allclose(slow, fast)


@pytest.mark.parametrize("kind", ["direct", "multigrid"])
def test_a_slightly_wrong_answer_is_caught_by_the_residual_check(beam, kind, monkeypatch):
    """Stand-in for a solver that fails quietly: the answer is off by 0.1%."""
    s = sv.make_solver(beam["KE"], beam["edof"], beam["ndof"], beam["fixed"], beam["X"], kind)
    s.factor(beam["E"])
    if kind == "direct":
        good = s.F.solve
        monkeypatch.setattr(s.F, "solve", lambda b: 1.001*good(b))
    else:
        good = sv._cg
        monkeypatch.setattr(sv, "_cg", lambda *a: (1.001*good(*a)[0], 0, 5))
    with pytest.raises(sv.SolveError, match="residual"):
        s.solve(beam["F"])


# ------------------------------------------------- multigrid on meshes that contain each other
def nested(levels, quadratic=False):
    """A block on rollers, split `levels` times; returns the solver and the last mesh."""
    from caldera.element import add_midpoints
    from caldera.mesh import boundary_faces
    from caldera.verify import split
    X, T = box_mesh((4, 4, 4), (4, 4, 4), jitter=0.25)
    faces, solver, ends = boundary_faces(T)[0], None, None
    for level in range(levels + 1):
        if level:
            X, T, faces, ends = split(X, T, faces)
        KE = precompute_3d_fast(X, T, 200000.0, 0.3)[0]
        solver = sv.NestedSolver(KE, T, 3*len(X), rollers(X), solver, ends)
    if quadratic:
        X, T, ends = add_midpoints(X, T)
        solver = sv.NestedSolver(KE, T, 3*len(X), rollers(X), solver, ends)
    return solver, X, T, KE


def rollers(X):
    """Some nodes are held in one direction only."""
    return np.concatenate([3*np.where(X[:, k] < 1e-9)[0] + k for k in range(3)])


def pull(X):
    F = np.zeros((len(X), 3, 2))
    F[X[:, 2] > 4 - 1e-9] = [[0, 100], [30, 0], [0, -50]]
    return F.reshape(-1, 2)


@pytest.mark.parametrize("levels, quadratic", [(2, False), (1, True)])
def test_nested_multigrid_matches_the_direct_solver(levels, quadratic):
    from caldera.element import quadratic_stiffness
    s, X, T, KE = nested(levels, quadratic)
    U = s.solve(pull(X))
    edof = (3*T[:, :, None] + np.arange(3)).reshape(len(T), -1)
    d = sv.DirectSolver(quadratic_stiffness(KE) if quadratic else KE, edof, 3*len(X), rollers(X))
    d.factor(np.ones(len(T)))
    ref = d.solve(pull(X))
    assert np.abs(U - ref).max() < 1e-5*np.abs(ref).max()
    assert np.all(U[rollers(X)] == 0) and s.residual <= s.tol
    u = np.random.default_rng(0).normal(size=U.shape)
    K = quadratic_stiffness(KE) if quadratic else KE                  # force() against element by element
    f = np.zeros_like(u)
    np.add.at(f, edof, np.einsum("eij,ejc->eic", K, u[edof]))
    assert np.allclose(s.force(u), f, atol=1e-9*np.abs(f).max())


def test_nested_multigrid_needs_no_more_steps_on_a_finer_mesh():
    """That is the point of multigrid. Plain conjugate gradients need twice as many per level."""
    steps = []
    for levels in (1, 2):
        s, X, *_ = nested(levels)
        s.solve(pull(X))
        steps.append(s.steps)
    assert steps[1] <= steps[0] + 5 and steps[1] < 25


def test_nested_multigrid_can_stand_on_either_of_the_other_solvers():
    from caldera.element import add_midpoints
    X, T = box_mesh((4, 4, 4), (4, 4, 4), jitter=0.25)
    KE, _, edof, T = precompute_3d_fast(X, T, 200000.0, 0.3)
    X10, T10, ends = add_midpoints(X, T)
    U = []
    for kind in ("direct", "multigrid"):
        c = sv.make_solver(KE, edof, 3*len(X), rollers(X), X, kind)
        c.factor(np.ones(len(T)))
        U.append(sv.NestedSolver(KE, T10, 3*len(X10), rollers(X10), c, ends).solve(pull(X10)))
    assert np.allclose(U[0], U[1], atol=1e-5*np.abs(U[0]).max())


def test_nested_multigrid_reports_failure():
    s, X, *_ = nested(1)
    s.maxiter = 2
    with pytest.raises(sv.SolveError, match="did not converge"):
        s.solve(np.random.default_rng(0).normal(size=(3*len(X), 1)))


def test_one_flat_tet_does_not_derail_nested_multigrid():
    """The smoother needs the largest eigenvalue. A flat tet raises it, but only at its own few
    nodes, where twelve plain multiplications hardly see it. Too low, and the smoother blows
    errors up instead of removing them: this case used to end with a residual of nan."""
    from caldera.element import add_midpoints
    X, T = box_mesh((16, 16, 16), (16, 16, 16))
    square = [int(np.linalg.norm(X - p, axis=1).argmin()) for p in ((5, 5, 5), (6, 5, 5), (6, 6, 5), (5, 6, 5))]
    X[square[0], 2] += 0.02
    KE, _, _, T = precompute_3d_fast(X, np.vstack([T, square]), 200000.0, 0.3)
    coarse = sv.NestedSolver(KE, T, 3*len(X), rollers(X))
    X2, T10, ends = add_midpoints(X, T)
    s = sv.NestedSolver(KE, T10, 3*len(X2), rollers(X2), coarse, ends)
    F = np.zeros((len(X2), 3, 1))
    F[X2[:, 2] > 16 - 1e-9, 2] = 1.0
    s.solve(F.reshape(-1, 1))
    assert s.residual <= s.tol and s.steps < 30


def test_nested_multigrid_recovers_from_a_wrong_eigenvalue():
    s, X, *_ = nested(1, quadratic=True)
    right = s.solve(pull(X))
    s.top *= 0.5
    assert np.allclose(s.solve(pull(X)), right, atol=1e-5*np.abs(right).max())
