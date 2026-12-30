"""
Thermal load and thermal stress on quadratic tets, with a temperature that changes inside every tet.

heat.py gives a linear tet one strain and one temperature, the mean of its corners. Where the temperature runs through a wall, every
point of the tet wants to grow by another amount. The tet cannot follow, and what it cannot follow comes out as stress. In a free
block of steel, 10 mm thick and 100 degrees warmer on one side, linear tets show up to 90 MPa. The right answer is zero.

A quadratic tet has a strain that is linear in the position, and so is the temperature between its four corners. They fit:

    u = sum of N_a u_a    (10 nodes)        T = sum of L_k T_k    (4 corners; L_1..L_4 are the shape functions of the linear tet)

    K_el u = F_ext + F_th                   F_th = integral of B^T D eps_th        eps_th = alpha (T - T_ref) [1, 1, 1, 0, 0, 0]
    sigma  = D (B u - eps_th)               at every point by itself

A thermal strain pushes the same in all directions, D eps_th = E alpha/(1 - 2 nu) (T - T_ref) [1, 1, 1, 0, 0, 0], so B^T picks out the gradient of N_a:

    f_th[a, i] = E alpha/(1 - 2 nu)  integral of (T - T_ref) dN_a/dx_i

Both factors are made of L_1..L_4, so the integral is a table of pure numbers times the volume (thermal_table). LEARNING.md, section 24.

Units: mm, N, MPa and degrees C.
"""
import numpy as np

from .element import EDGES, all_gradients, iso_D_3d, precompute_3d_fast, quadratic_slopes
from .solver import NestedSolver, SolveError, have_pardiso, make_solver

CORNERS = np.eye(4)                         # positions inside a tet are given by L_1..L_4


def thermal_table():
    """M[a, j, k]: the mean over a tet of dN_a/dL_j times L_k.

    By quadratic_slopes, dN_a/dL_a = 4 L_a - 1 at a corner, and dN/dL_i = 4 L_j for the edge between i and j. The mean of L_j L_k
    is 1/20, or 1/10 for j = k, and the mean of L_k is 1/4."""
    mean, M = (np.ones((4, 4)) + np.eye(4))/20, np.zeros((10, 4, 4))
    M[range(4), range(4)] = 4*mean - 1/4
    for e, (i, j) in enumerate(EDGES):
        M[4 + e, i], M[4 + e, j] = 4*mean[j], 4*mean[i]
    return M


def thermal_load(nodes, tets, tets10, T, T_ref, E, nu, alpha):
    """The thermal load F_th on the quadratic mesh, (3 nodes,). `nodes` and `T` are those of the corners, tets10 comes from element.add_midpoints."""
    V, G = all_gradients(nodes, tets)
    f_th = np.einsum("ajk,eij,ek,e->eai", thermal_table(), G, T[tets] - T_ref, E*alpha/(1 - 2*nu)*V, optimize=True)
    return np.bincount((3*tets10[:, :, None] + np.arange(3)).ravel(), f_th.ravel())


def cut(a, top):
    """`a`, rounded to 26 binary digits, counted from `top` (one for each column, at least as large as every |a| in it). What is cut off, a - cut(a, top), is exact."""
    step = 2.0**(np.ceil(np.log2(np.maximum(top, 1e-300))) - 26)
    return np.round(a/step)*step


def left_over(slabs, b, x, rest):
    """b - K (x + rest), with 26 more binary digits than a double has. slabs: the rows of K. x comes from `cut`, and rest is small.

    Where a part turns or moves as a whole, the forces K x are differences of large numbers, and a double rounds them away. So K is cut into a head and a tail too. A head times
    a head is a whole number of steps with at most 52 digits, and so is every sum over a row of K, because the digits of K are counted from its largest sum over a row. A double holds
    53, so K_head x has no rounding error at all. Everything that is rounded is smaller by 2^-26."""
    out, at = [], 0
    for A in slabs:
        head, n = cut(A.data, abs(A).sum(axis=1).max()), A.shape[0]
        times = lambda values, v, A=A: type(A)((values, A.indices, A.indptr), shape=A.shape) @ v                  # single numbers or 3 x 3 blocks
        out.append(b[at:at + n] - times(head, x) - times(A.data - head, x) - A @ rest)
        at += n
    return np.vstack(out)


def displacements(nodes, tets, tets10, ends, fixed, F, E, nu, tol=1e-12, goes=6):
    """Solve K u = F on the quadratic mesh, for one load or several (as columns). The linear mesh is the coarse one of the multigrid, so the fixed DOFs
    at its corners have to hold it too. The verifier stops at 1e-6. Here large displacements without stress cancel, which costs some digits.

    So it goes in steps: solve, look at what is left over with more digits than a double has, and solve for that. One go alone ends where a double does. For the unit load of a ball joint, where the
    part hangs from single points, that was 2e-10 of the load with 150,000 tets, and 6 times more with every mesh of half the size."""
    n, F = len(nodes), F.reshape(len(F), -1)
    KE, _, edof, right = precompute_3d_fast(nodes, tets, E, nu)
    if not np.array_equal(right, tets):
        raise ValueError("some tets are inside out: use element.fix_orientation before add_midpoints")
    if have_pardiso():
        linear = NestedSolver(KE, tets, 3*n, fixed[fixed < 3*n])
    else:
        linear = make_solver(KE, edof, 3*n, fixed[fixed < 3*n], nodes, "multigrid")
        linear.factor(np.ones(len(tets)))
    solver = NestedSolver(KE, tets10, 3*(n + len(ends)), fixed, linear, ends, np.sqrt(tol))
    b = solver.free*F
    size, x, rest, r = np.maximum(np.linalg.norm(b, axis=0), 1e-300), np.zeros_like(b), np.zeros_like(b), b
    for _ in range(goes):
        rest = rest + solver.solve(r, solver.carry(solver.up, linear.solve(solver.carry(solver.down, r))))
        new = cut(x + rest, np.abs(x + rest).max(axis=0))
        x, rest = new, rest - (new - x)
        r = solver.free*left_over(solver.rows, b, x, rest)
        off = float((np.linalg.norm(r, axis=0)/size).max())
        if off <= tol:
            return x + rest
    raise SolveError(f"the displacements with heat did not converge: relative residual {off:.1e} after {goes} goes, and {tol:g} is needed")


def stress(nodes, tets, tets10, u, E, nu, T=None, T_ref=0.0, alpha=0.0, at=CORNERS):
    """sigma = D (B u - eps_th) at the positions `at` of every tet, (ne, positions, 6). Without T it is the stress of u alone."""
    _, G = all_gradients(nodes, tets)
    ue, D, out = u.reshape(-1, 3)[tets10], iso_D_3d(E, nu), np.empty((len(tets), len(at), 6))
    for k, lam in enumerate(at):
        grad = np.einsum("eai,eib->eab", G, np.einsum("ci,ecb->eib", quadratic_slopes(lam), ue))         # d u_b / d x_a
        eps = np.stack([grad[:, 0, 0], grad[:, 1, 1], grad[:, 2, 2], grad[:, 0, 1] + grad[:, 1, 0], grad[:, 1, 2] + grad[:, 2, 1], grad[:, 0, 2] + grad[:, 2, 0]], axis=1)
        if T is not None:
            eps[:, :3] -= alpha*(T[tets] @ lam - T_ref)[:, None]
        out[:, k] = eps @ D.T
    return out
