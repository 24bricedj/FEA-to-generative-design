"""The filter, the projection, and the chain that joins them."""
import numpy as np
import pytest
from conftest import box_mesh, directional_fd

from caldera.element import signed_volumes
from caldera.filters import DesignChain, PDEFilter, Projection


@pytest.fixture(scope="module")
def block():
    X, T = box_mesh((8, 4, 4), (8, 4, 4), jitter=0.2)
    return X, T, signed_volumes(X, T), PDEFilter(X, T, rmin=2.5)


def test_filter_matches_phase9(block):
    from pde_density_filter import PDEDensityFilter
    X, T, V, filt = block
    old = PDEDensityFilter(X, T, V, 2.5)
    rho = np.random.default_rng(0).uniform(size=len(T))
    assert np.allclose(filt.forward(rho), old.forward(rho), rtol=1e-10)
    assert np.allclose(filt.backward(rho), old.backward(rho), rtol=1e-10)


def test_filter_keeps_a_constant_and_the_total_mass(block):
    _, T, V, filt = block
    assert np.allclose(filt.forward(np.full(len(T), 0.37)), 0.37)
    rho = np.random.default_rng(1).uniform(size=len(T))
    assert np.isclose(filt.forward(rho) @ V, rho @ V, rtol=1e-12)


def test_backward_is_the_transpose_of_forward(block):
    _, T, _, filt = block
    a, b = np.random.default_rng(2).normal(size=(2, len(T)))
    assert np.isclose(filt.forward(a) @ b, a @ filt.backward(b), rtol=1e-10)


def test_projection_matches_phase10():
    import heaviside
    rt = np.linspace(0, 1, 101)
    for beta in (1.0, 8.0, 32.0):
        new, old = Projection(beta), heaviside.Projection(beta)
        assert np.allclose(new.forward(rt), old.forward(rt), rtol=1e-14)
        assert np.allclose(new.backward(rt, rt), old.backward(rt, rt), rtol=1e-14)


def test_max_slope_is_the_steepest_slope_there_is():
    rt = np.linspace(0, 1, 100001)
    for beta in (1.0, 8.0, 16.0):
        p = Projection(beta)
        assert np.isclose(p.max_slope(), np.gradient(p.forward(rt), rt).max(), rtol=1e-4)
        assert np.isclose(p.max_slope(), beta/2/np.tanh(beta/2))          # finding 5


@pytest.mark.parametrize("lock_physical", [True, False])
def test_chain_gradient_matches_finite_differences(block, lock_physical):
    X, T, V, filt = block
    c = X[T].mean(axis=1)
    keep, void = c[:, 0] < 1.0, c[:, 0] > 7.0
    chain = DesignChain(filt, keep, void, lock_physical=lock_physical)
    chain.proj.beta = 8.0
    rng = np.random.default_rng(3)
    rho = chain.lock(rng.uniform(0.2, 0.8, len(T)))
    d = np.where(keep | void, 0, rng.normal(size=len(T)))
    a = rng.normal(size=len(T))
    fun = lambda r: a @ chain.forward(r)[1]**2
    rt, rb = chain.forward(rho)
    ad = chain.backward(rt, 2*a*rb) @ d
    assert np.isclose(ad, directional_fd(fun, rho, d, 1e-5), rtol=1e-7)


def test_locked_elements_are_exactly_solid_or_empty(block):
    X, T, _, filt = block
    c = X[T].mean(axis=1)
    keep, void = c[:, 0] < 1.0, c[:, 0] > 7.0
    chain = DesignChain(filt, keep, void)
    _, rb = chain.forward(chain.lock(np.full(len(T), 0.5)))
    assert (rb[keep] == 1).all() and (rb[void] == 0).all()
