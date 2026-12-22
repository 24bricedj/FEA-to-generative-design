"""
Solve K(rho) u = F: fast, and never a wrong answer without an error.

Both solvers are used the same way, once per design:

    solver.factor(E)      E[e] = stiffness multiplier of element e (1 solid, ~0 void)
    U = solver.solve(F)   one column of F per load case, and one of U

DirectSolver      Cholesky factorization by PARDISO (Intel MKL). At 392k tets it
                  factorizes in about 1 s and each further load case costs about 0.15 s,
                  because the adjoint solves reuse the same factorization.
MultigridSolver   Phase 7's FastSolver with Phase 9's AdjointSolver: conjugate gradients
                  preconditioned by algebraic multigrid. Slower, but needs little memory
                  and no Intel library. Used when PARDISO is missing or would not fit.

Every solve is checked: if |K u - F| is not small compared with |F|, SolveError is
raised. The phase scripts got CG's "did not converge" flag and dropped it, so a failed
solve would have fed a wrong gradient to the optimizer without a word.
"""
import os
import warnings

import numpy as np
import scipy.sparse as sp

from .loads import rigid_body_modes


class SolveError(RuntimeError):
    """The linear system could not be solved to the requested accuracy."""


# --------------------------------------------------------------------- PARDISO access
def _new_pardiso():
    """A PARDISO handle for symmetric positive-definite matrices, or None."""
    try:
        from pypardiso import PyPardisoSolver
        handle = PyPardisoSolver(mtype=2)          # 2 = real, symmetric positive definite
    except Exception:                              # not installed, or no MKL on this CPU
        return None
    threads = int(os.environ.get("CALDERA_THREADS", min(16, max(1, (os.cpu_count() or 4) - 2))))
    handle.libmkl.MKL_Set_Num_Threads(threads)
    handle.iparm[0] = 1        # use the settings below, not PARDISO's defaults
    handle.iparm[1] = 3        # ordering: parallel nested dissection
    handle.iparm[7] = 2        # up to 2 steps of iterative refinement
    handle.iparm[17] = -1      # report the size of the factor
    handle.iparm[23] = 1       # factorization that scales past 8 threads
    return handle


def have_pardiso():
    return _new_pardiso() is not None


class Factorization:
    """Cholesky factorization of a symmetric positive-definite matrix.

    PARDISO works in three steps: analysis (find a good ordering, needs only the
    pattern of nonzeros), factorization (needs the numbers) and solution. The pattern
    never changes during an optimization, so analysis is done once, here.

    Parameters
    ----------
    upper : scipy csr matrix
        The upper triangle, diagonal included.
    """

    def __init__(self, upper):
        self.K = sp.csr_matrix(upper)
        self.K.sort_indices()
        self.n = self.K.shape[0]
        self.handle = _new_pardiso()
        self.lu = None
        self.memory_gb = np.nan
        if self.handle is not None:
            self._call(11)
            ip = self.handle.iparm
            self.memory_gb = max(ip[14], ip[15] + ip[16])/1e6

    def _call(self, phase, b=None):
        b = np.zeros((self.n, 1), order="F") if b is None else np.asfortranarray(b)
        self.handle.set_phase(phase)
        try:
            return self.handle._call_pardiso(self.K, b)
        except Exception as err:
            if getattr(err, "value", None) == -4:
                raise SolveError("the matrix is not positive definite: some part of the model "
                                 "is loose (not held by any support, or not connected)") from err
            if getattr(err, "value", None) == -2:
                raise SolveError("not enough memory for the direct factorization "
                                 f"(it needs {self.memory_gb:.1f} GB)") from err
            raise SolveError(f"PARDISO failed: {err}") from err

    def factor(self, data=None):
        """Factorize, optionally with new numbers in the same pattern."""
        if data is not None:
            self.K.data = np.asarray(data, float)
        if self.handle is not None:
            self._call(22)
        else:
            from scipy.sparse.linalg import splu
            self.lu = splu(symmetric(self.K).tocsc(), diag_pivot_thresh=0.0,
                           permc_spec="MMD_AT_PLUS_A", options=dict(SymmetricMode=True))
        return self

    def solve(self, b):
        """Solve for one right-hand side (n,) or several (n, k)."""
        if self.handle is None:
            return self.lu.solve(np.asarray(b, float))
        x = self._call(33, b.reshape(self.n, -1))
        return x.reshape(b.shape)

    def times(self, x):
        """K @ x from the upper triangle alone."""
        return self.K @ x + self.K.T @ x - (self.K.diagonal()*x.T).T

    def __del__(self):
        if getattr(self, "handle", None) is not None:
            try:                                   # give PARDISO's memory back
                self.handle.free_memory(everything=True)
            except Exception:
                pass


def symmetric(upper):
    """Full matrix from its upper triangle."""
    return (upper + sp.triu(upper, 1).T).tocsr()


# -------------------------------------------------------------------------- assembly
class Assembler:
    """K(rho) for the free DOFs, assembled by one sparse matrix-vector product.

    Every entry of K is a sum over elements, K_ij = sum_e E_e (KE_e)_ij, so the list of
    all nonzeros of K is a fixed matrix times the vector E. That matrix is built once;
    after that, assembling K for a new design takes a few hundredths of a second."""

    def __init__(self, KE, edof, ndof, fixed):
        ne = len(KE)
        self.ndof = ndof
        self.free = np.setdiff1d(np.arange(ndof), fixed)
        n = len(self.free)
        new = np.full(ndof, -1, dtype=np.int64)            # full DOF number -> free one
        new[self.free] = np.arange(n)
        i, j = np.triu_indices(KE.shape[1])
        a, b = new[edof[:, i]], new[edof[:, j]]
        lo, hi = np.minimum(a, b), np.maximum(a, b)
        used = lo >= 0                                      # both DOFs are free
        entry = lo[used]*n + hi[used]                       # one number per (row, column)
        entries, where = np.unique(entry, return_inverse=True)
        element = np.broadcast_to(np.arange(ne)[:, None], lo.shape)[used]
        self.map = sp.csr_matrix((KE[:, i, j][used], (where, element)), shape=(len(entries), ne))
        rows = entries//n
        self.indptr = np.r_[0, np.cumsum(np.bincount(rows, minlength=n))].astype(np.int32)
        self.indices = (entries % n).astype(np.int32)
        self.n = n

    def data(self, E):
        return self.map @ E

    def upper(self, E):
        K = sp.csr_matrix((self.data(E), self.indices, self.indptr), shape=(self.n, self.n))
        K.has_sorted_indices = True
        return K


class _Solver:
    """What the two solvers share: free/fixed bookkeeping and the residual check."""

    def __init__(self, KE, edof, ndof, fixed, tol):
        self.assembler = Assembler(KE, edof, ndof, fixed)
        self.free, self.ndof, self.tol = self.assembler.free, ndof, tol

    def _check(self, residual, b):
        size = np.linalg.norm(b, axis=0)
        rel = np.linalg.norm(residual, axis=0)/np.where(size > 0, size, 1.0)
        self.residual = float(np.max(rel)) if rel.size else 0.0
        if not np.all(np.isfinite(rel)) or self.residual > self.tol:
            raise SolveError(f"{type(self).__name__}: the solution leaves a relative residual of "
                             f"{self.residual:.1e}, above the limit of {self.tol:.0e}")

    def _expand(self, x, single):
        U = np.zeros((self.ndof, x.shape[1]))
        U[self.free] = x
        return U[:, 0] if single else U


class DirectSolver(_Solver):
    def __init__(self, KE, edof, ndof, fixed, nodes=None, tol=1e-6):
        super().__init__(KE, edof, ndof, fixed, tol)
        if not have_pardiso():
            raise SolveError("the direct solver needs PARDISO: pip install pypardiso")
        self.F = Factorization(self.assembler.upper(np.ones(len(KE))))
        self.memory_gb = self.F.memory_gb

    def factor(self, E):
        self.F.factor(self.assembler.data(E))

    def solve(self, F):
        single = F.ndim == 1
        b = (F[:, None] if single else F)[self.free]
        x = self.F.solve(b)
        self._check(self.F.times(x) - b, b)
        return self._expand(x, single)


def _cg(A, b, x0, M, tol, maxiter):
    """scipy's conjugate gradients, plus a count of the steps (Phase 7)."""
    from scipy.sparse.linalg import cg
    steps = [0]

    def count(_):
        steps[0] += 1
    x, info = cg(A, b, x0=x0, rtol=tol, M=M, maxiter=maxiter, callback=count)
    return x, info, steps[0]


class MultigridSolver(_Solver):
    """FastSolver (Phase 7) and AdjointSolver (Phase 9) in one class: the multigrid
    hierarchy depends only on K, so it is built once per design and reused for every
    load case and every adjoint. Each solve starts from the last answer for the same
    column (a warm start)."""

    def __init__(self, KE, edof, ndof, fixed, nodes, tol=1e-8, maxiter=1000):
        super().__init__(KE, edof, ndof, fixed, tol=100*tol)
        self.cg_tol, self.maxiter = tol, maxiter
        self.B = rigid_body_modes(nodes)[self.free]        # what the coarse levels must keep
        self.warm, self.iters = {}, []

    def factor(self, E):
        import pyamg
        self.K = symmetric(self.assembler.upper(E))
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            levels = pyamg.smoothed_aggregation_solver(self.K, B=self.B, max_coarse=500,
                                                       coarse_solver="splu")
        self.M = levels.aspreconditioner(cycle="V")

    def solve(self, F, key="forward"):
        single = F.ndim == 1
        b = (F[:, None] if single else F)[self.free]
        x0 = self.warm.get((key, b.shape[1]))
        x, self.iters = np.zeros_like(b), []
        for i in range(b.shape[1]):
            if not np.any(b[:, i]):
                continue
            x[:, i], info, steps = _cg(self.K, b[:, i], None if x0 is None else x0[:, i],
                                       self.M, self.cg_tol, self.maxiter)
            self.iters.append(steps)
            if info != 0:
                raise SolveError(f"conjugate gradients did not converge for column {i} "
                                 f"in {steps} steps")
        self._check(self.K @ x - b, b)
        self.warm[(key, b.shape[1])] = x
        return self._expand(x, single)


def free_memory_gb():
    import psutil
    return psutil.virtual_memory().available/1e9


def make_solver(KE, edof, ndof, fixed, nodes, kind="auto"):
    """The direct solver if it is available and fits in 60% of the free memory,
    otherwise multigrid. `kind` can force "direct" or "multigrid"."""
    if kind != "multigrid" and have_pardiso():
        solver = DirectSolver(KE, edof, ndof, fixed, nodes)
        if kind == "direct" or solver.memory_gb < 0.6*free_memory_gb():
            return solver
        del solver
    elif kind == "direct":
        raise SolveError("the direct solver needs PARDISO: pip install pypardiso")
    return MultigridSolver(KE, edof, ndof, fixed, nodes)
