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
