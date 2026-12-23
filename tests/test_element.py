"""The tetrahedron: against the phase originals, and against exact elasticity."""
import numpy as np
from conftest import box_mesh

from caldera import element as el

E, NU = 113.8e3, 0.342


def test_one_tet_matches_phase7():
    import fem3d
    X = np.array([[0.1, 0.0, 0.2], [2.0, 0.3, 0.1], [0.4, 1.7, 0.0], [0.3, 0.2, 1.9]])
    V, G = el.tet_gradients(X)
    V0, G0 = fem3d.tet_gradients(X)
    assert np.isclose(V, V0, rtol=1e-14) and np.allclose(G, G0, atol=1e-14)
    assert np.allclose(el.element_stiffness_tet(X, E, NU), fem3d.element_stiffness_tet(X, E, NU), rtol=1e-12)


def test_all_elements_match_phase8_even_when_some_are_inside_out():
    import fem_fast
    X, T = box_mesh(jitter=0.2)
    T = T.copy()
    T[::7] = T[::7][:, [1, 0, 2, 3]]                       # turn some inside out
    ours, theirs = el.precompute_3d_fast(X, T, E, NU), fem_fast.precompute_3d_fast(X, T, E, NU)
    for a, b in zip(ours, theirs):
        assert np.allclose(a, b, rtol=1e-11, atol=1e-9)
    assert (ours[1] > 0).all()


def test_all_elements_match_the_one_element_function():
    X, T = box_mesh((2, 2, 2), (2, 2, 2), jitter=0.2)
    KE, V, _, T = el.precompute_3d_fast(X, T, E, NU)
    for e in (0, 5, 17):
        assert np.allclose(KE[e], el.element_stiffness_tet(X[T[e]], E, NU), rtol=1e-10)


def test_rigid_motions_store_no_energy_and_nothing_else_is_free():
    from caldera.loads import rigid_body_modes
    X, T = box_mesh((1, 1, 1), (1, 1, 1))
    KE, _, edof, _ = el.precompute_3d_fast(X, T, E, NU)
    R = rigid_body_modes(X)
    assert np.abs(KE[0] @ R[edof[0]]).max() < 1e-9*np.abs(KE[0]).max()
    assert np.linalg.matrix_rank(KE[0], tol=1e-9*np.abs(KE[0]).max()) == 6


def test_a_linear_displacement_gives_the_exact_stress():
    X, T = box_mesh(jitter=0.25)
    H = np.array([[1.0, 0.4, -0.2], [0.1, -0.5, 0.3], [0.2, 0.6, 0.7]])*1e-3   # du_i/dx_j
    eps = np.array([H[0, 0], H[1, 1], H[2, 2], H[0, 1] + H[1, 0], H[1, 2] + H[2, 1], H[0, 2] + H[2, 0]])
    s = el.element_stress(X, T, (X @ H.T).ravel(), E, NU)
    assert np.allclose(s, el.iso_D_3d(E, NU) @ eps, rtol=1e-10, atol=1e-8)


def test_von_mises_matches_phase8():
    from optimize_ge import von_mises
    X, T = box_mesh(jitter=0.2)
    u = np.random.default_rng(1).normal(size=3*len(X))
    assert np.allclose(el.von_mises(X, T, u, E, NU), von_mises(X, T, u, E, NU), rtol=1e-10)


def test_nodal_average_matches_phase8():
    from rescore_smooth import nodal_average
    X, T = box_mesh(jitter=0.2)
    V = el.signed_volumes(X, T)
    f = np.random.default_rng(2).uniform(size=len(T))
    assert np.allclose(el.nodal_average(X, T, V, f), nodal_average(X, T, V, f), rtol=1e-12)


# --------------------------------------------------------------------- quadratic tets
def pure_bending(X, k=1e-3):
    """Exact displacement of a bar bent about the y axis: sigma_x = E k z and no other stress."""
    x, y, z = X.T
    return np.stack([k*x*z, -NU*k*y*z, -0.5*k*(x**2 + NU*(z**2 - y**2))], axis=1)


def test_quadratic_tets_bend_exactly_and_linear_ones_do_not():
    """One layer of elements through the thickness, z from -1 to 1. This is why thin walls need
    them: the linear tet cannot change its strain from top to bottom, so it resists."""
    X, T = box_mesh((6, 3, 1), (12, 6, 2), jitter=0.0)
    X = X - [0, 0, 1]
    KE, V, edof, T = el.precompute_3d_fast(X, T, E, NU)
    X10, T10, _ = el.add_midpoints(X, T)
    exact = 0.5*E*1e-6*12*6*2/3                                          # 1/2 E k^2 times the integral of z^2
    u = pure_bending(X10)[T10].reshape(len(T), 30)
    K10 = el.quadratic_stiffness(KE)
    assert np.isclose(0.5*np.einsum("ei,eij,ej->", u, K10, u), exact, rtol=1e-9)
    u4 = pure_bending(X)[T].reshape(len(T), 12)
    assert 0.5*np.einsum("ei,eij,ej->", u4, KE, u4) > 1.5*exact
    s = el.quadratic_corner_stress(X, T, T10, pure_bending(X10), E, NU)
    assert np.allclose(s[..., 0], E*1e-3*X[T][..., 2], atol=1e-8*E) and np.allclose(s[..., 1:], 0, atol=1e-8*E)


def test_quadratic_stiffness_has_exactly_six_free_motions():
    from caldera.loads import rigid_body_modes
    X, T = box_mesh((1, 1, 1), (1, 1, 1), jitter=0.2)
    KE, _, _, T = el.precompute_3d_fast(X, T, E, NU)
    X10, T10, _ = el.add_midpoints(X, T)
    K, R = el.quadratic_stiffness(KE)[0], rigid_body_modes(X10)
    dof = (3*T10[0][:, None] + np.arange(3)).ravel()
    assert np.allclose(K, K.T) and np.abs(K @ R[dof]).max() < 1e-9*np.abs(K).max()
    assert np.linalg.matrix_rank(K, tol=1e-9*np.abs(K).max()) == 24


def test_midpoints_are_shared_and_lie_in_the_middle():
    X, T = box_mesh((2, 2, 2), (2, 2, 2), jitter=0.2)
    X10, T10, ends = el.add_midpoints(X, T)
    assert np.array_equal(T10[:, :4], T) and np.array_equal(X10[:len(X)], X)
    assert np.allclose(X10[len(X):], X[ends].mean(axis=1)) and len(ends) == len(np.unique(ends, axis=0))
    for k, (a, b) in enumerate(el.EDGES):
        assert np.allclose(X10[T10[:, 4 + k]], 0.5*(X[T[:, a]] + X[T[:, b]]))
