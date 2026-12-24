"""MMA: unchanged where it came from Phase 9, exact where it is new."""
import numpy as np
import pytest
from scipy.optimize import minimize

from caldera.mma import GCMMA, MMA, MMAConstrained, MMAMulti


def test_update_matches_phase9():
    import mma as old
    rng = np.random.default_rng(0)
    n, V = 200, rng.uniform(0.5, 1.5, 200)
    x = np.full(n, 0.4)
    a, b = MMA(n), old.MMA(n)
    for _ in range(6):                                        # long enough to move the walls
        dc = -rng.uniform(0.01, 5, n)
        xa, xb = a.update(x, dc, V, 0.4*V.sum()), b.update(x, dc, V, 0.4*V.sum())
        assert np.allclose(xa, xb, rtol=1e-12)
        x = xa


def test_update_c_matches_phase9():
    from mma_constrained import MMAConstrained as Old
    rng = np.random.default_rng(1)
    n, x, keep = 200, np.full(200, 0.5), np.arange(5)
    a, b = MMAConstrained(n, move=0.1), Old(n, move=0.1)
    for _ in range(6):
        df0, df1, f1 = rng.uniform(0, 1, n)/n, rng.normal(size=n)/n, rng.uniform(-0.05, 0.05)
        xa, xb = a.update_c(x, df0, f1, df1, keep=keep), b.update_c(x, df0, f1, df1, keep=keep)
        assert np.allclose(xa, xb, rtol=1e-12)
        x = xa


def test_one_constraint_gives_the_same_step_as_bisection():
    rng = np.random.default_rng(2)
    n, x = 500, np.full(500, 0.5)
    a, b = MMAMulti(n, move=0.1), MMAConstrained(n, move=0.1)
    for _ in range(10):
        df0, df1, f1 = rng.uniform(0, 1, n)/n, rng.normal(size=n)/n, rng.uniform(-0.03, 0.03)
        xa, xb = a.update_m(x, df0, [f1], [df1]), b.update_c(x, df0, f1, df1)
        assert np.allclose(xa, xb, atol=1e-6)
        x = xb
        a.x1, a.x2, a.L, a.U = b.x1, b.x2, b.L, b.U           # keep both on the same path


def test_several_constraints_solve_the_subproblem_exactly():
    """Compare with a general-purpose optimizer on the same approximate problem."""
    rng = np.random.default_rng(3)
    n, m = 30, 3
    x = rng.uniform(0.3, 0.7, n)
    df0, df = rng.uniform(0.1, 1, n), rng.normal(size=(m, n))
    f = np.array([0.6, 0.4, -5.0])                             # two active, one slack
    opt = MMAMulti(n, move=0.2)
    xn = opt.update_m(x, df0, f, df)
    L, U = opt.L, opt.U
    p0, q0 = opt.objective_terms(x, df0)
    p, q = (U - x)**2*np.maximum(df, 0), (x - L)**2*np.maximum(-df, 0)
    r = f - (p/(U - x) + q/(x - L)).sum(axis=1)
    obj = lambda z: np.sum(p0/(U - z) + q0/(z - L))
    con = lambda z: r + np.sum(p/(U - z) + q/(z - L), axis=1)
    lo, hi = opt.box(x)
    ref = minimize(obj, x, bounds=list(zip(lo, hi)), method="SLSQP", options=dict(ftol=1e-14, maxiter=1000),
                   constraints=dict(type="ineq", fun=lambda z: -con(z)))
    assert ref.success
    assert (con(xn) < 1e-7).all()
    assert np.isclose(obj(xn), obj(ref.x), rtol=1e-8)
    assert (opt.lam[:2] > 1e-6).all() and opt.lam[2] == 0


def svanberg_beam(opt_step):
    """Svanberg (1987), problem 1: the lightest 5-segment cantilever with a tip
    deflection limit. Known answer: 1.340 with x = 6.016, 5.309, 4.494, 3.502, 2.153."""
    a, scale = np.array([61.0, 37, 19, 7, 1]), 10.0
    x = np.full(5, 0.5)
    for _ in range(60):
        X = scale*x
        x = opt_step(x, 0.0624*scale*np.ones(5), np.sum(a/X**3) - 1, -3*a/X**4*scale)
    return scale*x


def test_reaches_svanbergs_published_beam():
    opt = MMAMulti(5, xmin=0.1, xmax=1.0, move=0.3)
    x = svanberg_beam(lambda x, df0, f, df: opt.update_m(x, df0, [f], [df]))
    assert np.isclose(0.0624*x.sum(), 1.340, atol=5e-4)
    assert np.allclose(x, [6.016, 5.309, 4.494, 3.502, 2.153], atol=0.02)


def test_reaches_svanbergs_published_two_bar_truss():
    """Svanberg (1987), problem 2: two stress constraints. Known answer: 1.51 at
    x = (1.41, 0.38), with only the first constraint active."""
    lo, hi = np.array([0.2, 0.1]), np.array([4.0, 1.6])

    def fun(z):
        a, b = lo + (hi - lo)*z
        r = np.sqrt(1 + b*b)
        return np.array([a*r, 0.124*r*(8/a + 1/(a*b)) - 1, 0.124*r*(8/a - 1/(a*b)) - 1])

    opt, z = MMAMulti(2, xmin=0.0, xmax=1.0, move=0.2), np.array([0.34, 0.27])
    for _ in range(80):
        J = np.stack([(fun(z + h) - fun(z - h))/2e-6 for h in 1e-6*np.eye(2)], axis=1)
        f = fun(z)
        z = opt.update_m(z, J[0], f[1:], J[1:])
    assert np.isclose(fun(z)[0], 1.51, atol=0.01)
    assert np.allclose(lo + (hi - lo)*z, [1.41, 0.38], atol=0.02)
    assert fun(z)[1] < 1e-4


def test_an_impossible_step_reduces_the_violation_and_stays_finite():
    n = 50
    x = np.full(n, 0.5)
    opt = MMAMulti(n, move=0.05)
    df = np.stack([-np.ones(n)/n, np.ones(n)/n])               # one wants more, one wants less
    xn = opt.update_m(x, np.ones(n)/n, [0.9, -0.01], df)       # 0.9 cannot be met in one step
    assert np.isfinite(xn).all()
    assert df[0] @ (xn - x) < 0                                # but it moves the right way
    assert (np.abs(xn - x) <= 0.05 + 1e-12).all()


def test_locked_variables_do_not_move():
    x = np.linspace(0.1, 0.9, 20)
    locked = np.arange(20) % 3 == 0
    xn = MMAMulti(20).update_m(x, np.ones(20), [0.1], [-np.ones(20)], locked)
    assert np.allclose(xn[locked], x[locked]) and not np.allclose(xn[~locked], x[~locked])


def wavy(z):
    """A problem whose constraint bends so sharply that its approximation is far too
    optimistic: lightest z with a steep, rippled 'stress' below 1."""
    n = len(z)
    g = (0.15/z)**4 + 0.15*np.sin(25*z)
    dg = -4*0.15**4/z**5 + 0.15*25*np.cos(25*z)
    return z.mean(), np.ones(n)/n, np.array([g.mean() - 1.0]), (dg/n)[None]


def run_gcmma(steps=60):
    x, opt = np.full(40, 0.8), GCMMA(40, xmin=0.05, move=0.3)
    track = []
    for _ in range(steps):
        f0, df0, f, df = wavy(x)
        track.append((f0, f[0]))
        x = opt.step(x, f0, df0, f, df, lambda z: (wavy(z)[0], wavy(z)[2]))
    return x, np.array(track)


def test_gcmma_only_ever_improves_a_feasible_design():
    x, track = run_gcmma()
    first = np.argmax(track[:, 1] <= 0)
    assert (np.diff(track[first:, 0]) <= 1e-9).all()              # the objective never rises
    assert track[first:, 1].max() <= 1e-6                         # and the limit is never broken again
    assert track[-1, 0] < 0.6*track[0, 0] and np.ptp(track[-10:, 0]) < 1e-4


def test_plain_mma_breaks_the_limit_on_the_same_problem():
    """Without the check, the same problem jumps over its limit: the reason GCMMA is used."""
    x, opt, worst = np.full(40, 0.8), MMAMulti(40, xmin=0.05, move=0.3), []
    for _ in range(60):
        f0, df0, f, df = wavy(x)
        worst.append(f[0])
        x = opt.update_m(x, df0, f, df)
    assert max(worst[5:]) > 0.05


def test_gcmma_reaches_svanbergs_published_beam():
    a, scale, x, opt = np.array([61.0, 37, 19, 7, 1]), 10.0, np.full(5, 0.5), GCMMA(5, xmin=0.1, move=0.3)
    g = lambda z: np.array([np.sum(a/(scale*z)**3) - 1])
    for _ in range(60):
        x = opt.step(x, 0.0624*scale*x.sum(), 0.0624*scale*np.ones(5), g(x), (-3*a/(scale*x)**4*scale)[None],
                     lambda z: (0.0624*scale*z.sum(), g(z)))
    assert np.isclose(0.0624*scale*x.sum(), 1.340, atol=5e-4)


def test_gcmma_remembers_how_strongly_the_limit_curves():
    """The design slides along a curved limit, an ellipsoid in 40 dimensions, in short steps. Every step needs about as much added curvature
    as the last one. Starting again from nothing took 3.3 solves per step, and in a real run each of them costs seconds."""
    w, c, steps, tries = 1 + 0.5*np.sin(np.arange(40)), 0.5, 60, 0
    g = lambda z: np.array([(w*(z - c)**2).sum() - 1])
    x = c + 0.99*np.where(np.arange(40) % 2, 1, -1)/np.sqrt(40*w)
    opt = GCMMA(40, xmin=0.0, move=0.01)
    for _ in range(steps):
        x = opt.step(x, x.sum(), np.ones(40), g(x), 2*(w*(x - c))[None], lambda z: (z.sum(), g(z)))
        assert g(x)[0] < 1e-6
        tries += opt.tries
    assert np.isclose(x.sum(), 40*c - np.sqrt((1/w).sum()), atol=1e-6)          # the lowest point of the ellipsoid
    assert tries <= 2*steps
