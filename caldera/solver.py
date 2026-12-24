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

A third one, NestedSolver, is for the verifier, whose meshes contain each other. OnJoints goes
around any of them when the part stands on ball joints.

Every solve is checked: if |K u - F| is not small compared with |F|, SolveError is
raised. The phase scripts got CG's "did not converge" flag and dropped it, so a failed
solve would have fed a wrong gradient to the optimizer without a word.
"""
import os
import warnings
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import scipy.sparse as sp

from .element import gauss_slopes, quadratic_table
from .loads import hang, rigid_body_modes


class SolveError(RuntimeError):
    """The linear system could not be solved to the requested accuracy."""


def threads():
    """How many cores to use: all but two, at most 16, or what CALDERA_THREADS says."""
    return int(os.environ.get("CALDERA_THREADS", min(16, max(1, (os.cpu_count() or 4) - 2))))


# --------------------------------------------------------------------- PARDISO access
def _new_pardiso():
    """A PARDISO handle for symmetric positive-definite matrices, or None."""
    try:
        from pypardiso import PyPardisoSolver
        handle = PyPardisoSolver(mtype=2)          # 2 = real, symmetric positive definite
    except Exception:                              # not installed, or no MKL on this CPU
        return None
    os.environ.setdefault("PYPARDISO_MKL_RT", handle.libmkl._name)       # saves a search of 0.3 s next time
    handle.libmkl.MKL_Set_Num_Threads(threads())
    handle.iparm[0] = 1        # use the settings below, not PARDISO's defaults
    handle.iparm[1] = 3        # ordering: parallel nested dissection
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

    def solve(self, b, refine=2):
        """Solve for one right-hand side (n,) or several (n, k), with up to `refine` steps of
        iterative refinement."""
        if self.handle is None:
            return self.lu.solve(np.asarray(b, float))
        self.handle.iparm[7] = refine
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
    """Cholesky with PARDISO: one factorization per density, then every load case and every adjoint costs only a substitution."""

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
        """Build the matrix for the stiffnesses E, and a multigrid cycle that is nearly its inverse."""
        import pyamg
        self.K = symmetric(self.assembler.upper(E))
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            levels = pyamg.smoothed_aggregation_solver(self.K, B=self.B, max_coarse=500,
                                                       coarse_solver="splu")
        self.M = levels.aspreconditioner(cycle="V")

    def solve(self, F, key="forward"):
        """Displacements for the loads F (one column per load case). `key` names a family of similar loads, so
        that each solution starts from the last one of its family."""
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


# ------------------------------------------------------- meshes that contain each other
class NestedSolver:
    """K u = F on a mesh that contains a coarser one, by geometric multigrid.

    A direct solver is hard to beat on a thin-walled part, but a solid lump makes it slow:
    28 s for a ball of 660k tets that takes multigrid 3 s. Two facts make this work:

      * A few cheap smoothing steps remove the rough part of the error, the part that
        changes from node to node.
      * What is left is smooth, so the coarser mesh can represent it. And because the
        meshes contain each other, going from coarse to fine is exact: a new node lies in
        the middle of an old edge and gets the mean of its two ends.

    The coarsest mesh is solved directly. Conjugate gradients around the whole cycle make
    sure the answer is right, and the number of steps does not grow with the mesh.

    The finer mesh can be the split one (verify.split) or the same mesh with quadratic tets
    (element.add_midpoints): the nodes are the same.

    Parameters
    ----------
    KE : (ne, 12, 12) array
        Element stiffness of the linear tets, also for a quadratic mesh.
    tets : (ne, 4) or (ne, 10) array
    ndof, fixed
        As for the other solvers.
    coarse, ends
        The solver of the coarser mesh (any of the three classes), and the two old nodes
        beside each new one. Leave them out for the coarsest mesh.
    """
    SMOOTH = 2                                             # smoothing steps before and after

    def __init__(self, KE, tets, ndof, fixed, coarse=None, ends=None, tol=1e-6, maxiter=300):
        self.coarse, self.tol, self.maxiter, self.n = coarse, tol, maxiter, ndof//3
        self.free = np.ones((ndof, 1))
        self.free[fixed] = 0
        self.KE, self.tets = KE, tets
        # Slabs of rows with equal work: a corner node has 4 times the neighbours of a midpoint. The
        # size keeps 8 of them at a time below 2 GB.
        parts = max(8, tets.size*tets.shape[1]//500_000)
        work = np.cumsum(np.bincount(tets.ravel(), minlength=self.n))
        cut = np.r_[0, np.searchsorted(work, np.linspace(0, work[-1], parts + 1)[1:-1]) + 1, self.n]
        slabs, diagonal = zip(*_POOL.map(lambda k: self._slab(KE, tets, cut[k], cut[k + 1]), range(parts)))
        if coarse is None:
            K = sp.triu(sp.vstack(slabs, format="csr"), format="csr")
            K.eliminate_zeros()
            self.direct = Factorization(K).factor()
            return
        old = self.n - len(ends)
        new = np.arange(old, self.n)
        self.up = sp.csr_matrix((np.r_[np.ones(old), np.full(2*len(new), 0.5)],
                                 (np.r_[np.arange(old), new, new], np.r_[np.arange(old), ends[:, 0], ends[:, 1]])), shape=(self.n, old))
        self.down = self.up.T.tocsr()
        self.rows = slabs
        self.inverse = [sp.bsr_matrix((np.linalg.inv(D), np.arange(len(D)), np.arange(len(D) + 1))) for D in diagonal]
        self.cut = 3*cut
        self.top = min(1.1*self._largest_eigenvalue(), tets.shape[1])

    def _slab(self, KE, tets, lo, hi):
        """Rows lo to hi (node numbers) of K in 3 x 3 blocks, and the diagonal blocks. Fixed DOFs
        keep a 1 on the diagonal and zeros elsewhere, so they never move."""
        k, n = tets.shape[1], self.n
        table = quadratic_table() if k == 10 else None
        code, data = [], []
        for a in range(k):
            e = np.where((tets[:, a] >= lo) & (tets[:, a] < hi))[0]
            if table is None:
                B = KE[e, 3*a:3*a + 3].reshape(-1, 3, 4, 3).transpose(0, 2, 1, 3)
            else:                                          # see element.quadratic_table
                K4 = KE[e].reshape(-1, 4, 3, 4, 3).transpose(0, 2, 4, 1, 3).reshape(-1, 16)
                B = (K4 @ table[a].transpose(0, 2, 1).reshape(16, 10)).reshape(-1, 3, 3, 10).transpose(0, 3, 1, 2)
            code.append(((tets[e, a] - lo)[:, None]*n + tets[e]).ravel())
            data.append(B.reshape(-1, 9))
        code, data = np.concatenate(code), np.concatenate(data)
        code, where = np.unique(code, return_inverse=True)
        i, j = code//n, code % n
        K = np.stack([np.bincount(where, data[:, q]) for q in range(9)], axis=1).reshape(-1, 3, 3)
        free = self.free.reshape(-1, 3)
        K *= free[i + lo][:, :, None]*free[j][:, None, :]
        on = i + lo == j
        K[on] += np.einsum("ni,ij->nij", 1 - free[lo:hi], np.eye(3))
        start = np.r_[0, np.cumsum(np.bincount(i, minlength=hi - lo))]
        return sp.bsr_matrix((K, j.astype(np.int32), start.astype(np.int32)), shape=(3*(hi - lo), 3*n)), K[on]

    def force(self, u):
        """The nodal forces that belong to displacements u, fixed DOFs included. Goes element by
        element, but only through those where u is not zero."""
        u = u.reshape(self.n, 3, -1)
        nc = u.shape[2]
        e = np.where(np.abs(u).max(axis=(1, 2))[self.tets].any(axis=1))[0]
        out = np.zeros_like(u)
        # At a Gauss point the quadratic tet is a linear one with other displacements at its corners
        slopes = [np.eye(4)] if self.tets.shape[1] == 4 else gauss_slopes()
        for part in np.array_split(e, len(e)//50_000 + 1):
            K, v = self.KE[part], u[self.tets[part]].transpose(0, 2, 3, 1)
            f = 0
            for C in slopes:
                corner = np.matmul(K, (v @ C).transpose(0, 3, 1, 2).reshape(-1, 12, nc))
                f = f + corner.reshape(-1, 4, 3, nc).transpose(0, 2, 3, 1) @ C.T/len(slopes)
            nodes = self.tets[part].ravel()
            for m in range(3):
                for c in range(nc):
                    out[:, m, c] += np.bincount(nodes, f[:, m, c].ravel(), self.n)
        return out.reshape(3*self.n, -1)

    def times(self, x):
        """K x, one slab of rows per thread."""
        return np.vstack(list(_POOL.map(lambda rows: rows @ x, self.rows)))

    def _jacobi(self, r):
        """r times the inverse of every diagonal block."""
        return np.vstack(list(_POOL.map(lambda k: self.inverse[k] @ r[self.cut[k]:self.cut[k + 1]], range(len(self.inverse)))))

    def _largest_eigenvalue(self, steps=12):
        """Largest eigenvalue of K scaled by its diagonal blocks, a little low, by Lanczos' method.

        Multiplying a random vector over and over costs the same, but in 12 steps it does not
        find an eigenvalue that belongs to a few flat tets out of 100,000."""
        r = self.free*np.random.default_rng(0).normal(size=(3*self.n, 1))
        z, old, a, b = self._jacobi(r), 0*r, [], []
        size = np.sqrt((r*z).sum())
        for _ in range(steps):
            r, z = r/size, z/size
            w = self.times(z)
            a.append((w*z).sum())
            w, old = w - a[-1]*r - size*old*(len(a) > 1), r
            r, z = w, self._jacobi(w)
            size = np.sqrt(max((r*z).sum(), 0.0))
            b.append(size)
            if size < 1e-12*a[0]:                          # the vectors already span everything there is
                break
        return float(np.linalg.eigvalsh(np.diag(a) + np.diag(b[:-1], 1) + np.diag(b[:-1], -1))[-1])

    def _widen(self):
        """Let the smoothers of all meshes use a bound that holds for certain instead of an estimate:
        no eigenvalue exceeds the number of nodes of an element. Slower, but it cannot fail."""
        s = self
        while s.coarse is not None:
            s.top, s = s.tets.shape[1], s.coarse
            if not isinstance(s, NestedSolver):
                break

    def _smooth(self, x, r):
        """Chebyshev's polynomial for the upper 5/6 of the spectrum: the rough part."""
        middle, half = self.top*7/12, self.top*5/12
        ratio = half/middle
        d = self._jacobi(r)/middle
        for k in range(self.SMOOTH):
            x, r = x + d, r - self.times(d)
            if k < self.SMOOTH - 1:
                new = 1/(2*middle/half - ratio)
                d, ratio = new*ratio*d + 2*new/half*self._jacobi(r), new
        return x, r

    @staticmethod
    def carry(P, x):
        """Interpolate to the finer mesh (P = up), or add its forces up on the coarser one (P = down)."""
        return (P @ x.reshape(P.shape[1], -1)).reshape(3*P.shape[0], -1)

    def cycle(self, r):
        """One pass down to the coarsest mesh and back: an approximate solution of K x = r."""
        r = self.free*r                                    # held nodes get a share of their neighbours' residual
        if self.coarse is None:
            return self.direct.solve(r, refine=0)
        x, rest = self._smooth(np.zeros_like(r), r)
        coarse = getattr(self.coarse, "cycle", self.coarse.solve)
        e = self.free*self.carry(self.up, coarse(self.carry(self.down, rest)))
        return self._smooth(x + e, rest - self.times(e))[0]

    def solve(self, F, guess=None):
        """Displacements (ndof, load cases), starting from `guess` if there is one."""
        b = self.free*F
        if self.coarse is None:
            return self.free*self.direct.solve(b)
        x = np.zeros_like(b) if guess is None else self.free*guess
        r = b - self.times(x)
        size = np.maximum(np.linalg.norm(b, axis=0), 1e-300)
        z = p = self.cycle(r)
        rz = (r*z).sum(axis=0)
        for self.steps in range(1, self.maxiter + 1):
            if (rz < 0).any() and self.top < self.tets.shape[1]:
                self._widen()                              # never negative unless an eigenvalue was estimated too low
                return self.solve(F, guess)
            q = self.times(p)
            alpha = rz/np.maximum((p*q).sum(axis=0), 1e-300)
            x, r = x + alpha*p, r - alpha*q
            if (np.linalg.norm(r, axis=0) <= 0.5*self.tol*size).all():
                break
            z = self.cycle(r)
            rz, old = (r*z).sum(axis=0), rz
            p = z + rz/np.maximum(old, 1e-300)*p
        self.residual = float((np.linalg.norm(b - self.times(x), axis=0)/size).max())
        if not self.residual <= self.tol:
            raise SolveError(f"nested multigrid did not converge: relative residual {self.residual:.1e} after {self.steps} steps")
        return x


_POOL = ThreadPoolExecutor(8)


# ------------------------------------------------------------------------ ball joints
def settle(F, x, L, Z, R):
    """Move a part that hangs on a few single DOFs over to its ball joints.

    A ball joint holds the average displacement of a surface: one equation L^T u = 0 per held
    direction, with a force of its own that is spread like the columns of L. Without the joints
    nothing stops the part, so K cannot be factorized. Therefore the solver first holds a few single DOFs,
    just enough to stop every rigid motion (loads.hang), and gives

        x    the displacements under the loads F
        Z    the displacements under a unit force in every joint, L

    With the joint forces f and a rigid motion R a on top, u = x + Z f + R a. Two conditions fix them:

        L^T u = 0                  the joints hold
        R^T (F + L f) = 0          loads and joint forces are in balance

    The second one leaves nothing for the single DOFs to carry, so it does not matter which ones were
    chosen. (LEARNING.md, section 18.)

    Returns
    -------
    u : (ndof, cases) displacements,  f : (held directions, cases) forces of the joints on the part
    """
    n, r = L.shape[1], R.shape[1]
    s = np.abs(np.einsum("ij,ij->j", L, Z)).mean()               # mm per N. Dividing by it makes all numbers of order 1
    LR = L.T @ R
    A = np.block([[L.T @ Z/s, LR], [LR.T, np.zeros((r, r))]])
    b = -np.vstack([L.T @ x/s, R.T @ F])
    y = np.linalg.lstsq(A, b, rcond=1e-12)[0]                    # not solve: two joints may hold the same surface
    if not np.abs(A @ y - b).max() <= 1e-6*np.abs(b).max():
        raise SolveError("the ball joints cannot hold these loads: joint forces and loads are out of balance")
    return x + Z @ y[:n] + R @ (s*y[n:]), y[:n]


class OnJoints:
    """Any of the solvers, for a part that stands on ball joints. Used in the same way.

    make(fixed) returns the solver to wrap, means holds one row per held direction. After each solve,
    `forces` holds what the joints push the part with."""

    def __init__(self, make, nodes, fixed, means):
        self.L = means.T
        self.R, pins = hang(nodes, fixed, np.unique(np.nonzero(means)[1]//3))
        self.inner = make(np.union1d(fixed, pins))

    def factor(self, E):
        self.inner.factor(E)
        self.Z = self.inner.solve(self.L)

    def solve(self, F):
        b = F[:, None] if F.ndim == 1 else F
        u, self.forces = settle(b, self.inner.solve(b), self.L, self.Z, self.R)
        return u[:, 0] if F.ndim == 1 else u


def free_memory_gb():
    import psutil
    return psutil.virtual_memory().available/1e9


def installed_memory_gb():
    import psutil
    return psutil.virtual_memory().total/2**30                # as Windows counts it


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
