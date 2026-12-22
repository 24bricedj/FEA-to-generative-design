"""The stress measure: against Phase 9 and 10, and its gradient against finite differences."""
import numpy as np
import pytest
from conftest import box_mesh, directional_fd

from caldera import stress as st
from caldera.element import iso_D_3d, precompute_3d_fast, tet_B, von_mises
from caldera.solver import DirectSolver

E, NU = 1000.0, 0.3


@pytest.fixture(scope="module")
def beam():
    X, T = box_mesh((8, 3, 3), (8, 3, 3), jitter=0.2)
    KE, V, edof, T = precompute_3d_fast(X, T, E, NU)
    fixed = (3*np.where(X[:, 0] < 1e-9)[0][:, None] + np.arange(3)).ravel()
    F = np.zeros(3*len(X))
    F[3*np.where(X[:, 0] > 8 - 1e-9)[0] + 2] = 0.1
    sm = st.StressMeasure(tet_B(X, T), iso_D_3d(E, NU), edof, 3*len(X))
    return dict(X=X, T=T, KE=KE, edof=edof, F=F, sm=sm, solver=DirectSolver(KE, edof, 3*len(X), fixed))


def test_matches_phase9_and_phase10(beam):
    from ge_joint import KappaStressMeasure
    rng = np.random.default_rng(0)
    rho, u = rng.uniform(0.1, 1, len(beam["T"])), rng.normal(size=3*len(beam["X"]))*1e-3
    k = rng.uniform(1, 1.6, len(rho))
    old = KappaStressMeasure(tet_B(beam["X"], beam["T"]), iso_D_3d(E, NU), beam["edof"], len(u), M=st.M3)
    for kappa in (None, k):
        old.kappa = None if kappa is None else [kappa]
        for new_value, old_value in zip(beam["sm"].evaluate(rho, u, kappa), old.evaluate(rho, u)):
            assert np.allclose(new_value, old_value, rtol=1e-10)


def test_element_stress_agrees_with_the_postprocessor(beam):
    u = np.random.default_rng(1).normal(size=3*len(beam["X"]))*1e-3
    _, _, vm, _, _ = beam["sm"].evaluate(np.ones(len(beam["T"])), u)
    assert np.allclose(vm, von_mises(beam["X"], beam["T"], u, E, NU), rtol=1e-9)


@pytest.mark.parametrize("Emin", [0.0, 1e-9])
def test_gradient_matches_finite_differences(beam, Emin):
    """d sig_PN / d rho through both paths: rho^q directly, and u through the adjoint."""
    KE, edof, sm, s = beam["KE"], beam["edof"], beam["sm"], beam["solver"]
    rng = np.random.default_rng(2)
    rho, k = rng.uniform(0.2, 1, len(KE)), rng.uniform(1, 1.5, len(KE))
    d = rng.normal(size=len(KE))

    def pnorm(r, full=False):
        s.factor(Emin + (1 - Emin)*r**3)
        u = s.solve(beam["F"])
        out = sm.evaluate(r, u, k)
        return (out, u) if full else out[0]

    (_, _, _, dpn_du, direct), u = pnorm(rho, full=True)
    lam = s.solve(dpn_du)
    grad = direct + st.adjoint_term(rho, 3.0, KE, edof, u, lam, Emin)
    fd = directional_fd(pnorm, rho, d, 1e-5)
    assert np.isclose(grad @ d, fd, rtol=1e-6)


def test_pnorm_is_an_upper_bound_that_tightens(beam):
    u = np.random.default_rng(3).normal(size=3*len(beam["X"]))*1e-3
    rho = np.ones(len(beam["T"]))
    B, D = tet_B(beam["X"], beam["T"]), iso_D_3d(E, NU)
    pn = [st.StressMeasure(B, D, beam["edof"], len(u), P=P).evaluate(rho, u)[0] for P in (4, 8, 32)]
    peak = beam["sm"].evaluate(rho, u)[1].max()
    assert pn[0] > pn[1] > pn[2] > peak and pn[2] < 1.3*peak
