"""
The design chain:   rho  --filter-->  rho_t  --projection-->  rho_b  -->  physics

    PDEFilter, PDEDensityFilter    Phases 7 and 9   (pde_filter.py, pde_density_filter.py)
    Projection                     Phase 10         (heaviside.py)
    DesignChain                    new: the whole chain with its backward pass, plus the
                                   elements that are not the optimizer's to decide

The filter's matrices used to be built one element at a time in a Python loop and then
factorized with a general LU: over a minute at GE size. Built as arrays and factorized
with the same Cholesky solver as the stiffness matrix, setup takes about two seconds.
"""
import numpy as np
from scipy.sparse import coo_matrix, triu

from .element import all_gradients
from .solver import Factorization


def element_conduction_tet(V, G):
    """4x4 conduction matrices with conductivity 1, k = G^T G V, for every tet.
    G (ne, 3, 4) holds the shape-function gradients."""
    return np.matmul(G.transpose(0, 2, 1), G)*V[:, None, None]


def element_mass_tet(V):
    """Integrals of N_i N_j over every tet: V/20 off the diagonal, 2V/20 on it."""
    return V[:, None, None]/20.0*(np.ones((4, 4)) + np.eye(4))


class PDEFilter:
    """Helmholtz filter:  -r^2 lap(rho_t) + rho_t = rho,  insulated boundaries.

    Steady heat conduction with a loss term, so rho_t is an average of rho over a
    distance of about r. With linear tets it becomes

        (r^2 Kd + M) nodes = T rho,       rho_t = P nodes

    T hands V_e/4 of each element to its corners; P averages the corners back. The
    matrix depends only on the mesh, so it is factorized once per run. (Lazarov and
    Sigmund, 2011.)

    Parameters
    ----------
    rmin : float
        Filter radius in mm. It sets the smallest feature the design can have.
    """

    def __init__(self, nodes, tets, rmin):
        nn, ne = len(nodes), len(tets)
        V, G = all_gradients(nodes, tets)
        V = np.abs(V)
        r = rmin/(2*np.sqrt(3))                      # matches the cone filter's radius
        A = r**2*element_conduction_tet(V, G) + element_mass_tet(V)
        i = np.repeat(tets, 4, axis=1).ravel()
        j = np.tile(tets, (1, 4)).ravel()
        A = coo_matrix((A.ravel(), (i, j)), shape=(nn, nn)).tocsr()
        self.A = Factorization(triu(A, format="csr")).factor()
        corner, element = tets.ravel(), np.repeat(np.arange(ne), 4)
        self.T = coo_matrix((np.repeat(V/4, 4), (corner, element)), shape=(nn, ne)).tocsr()
        self.P = coo_matrix((np.full(4*ne, 0.25), (element, corner)), shape=(ne, nn)).tocsr()

    def forward(self, rho):
        """Design densities -> filtered densities:  P A^-1 T rho."""
        return self.P @ self.A.solve(self.T @ rho)

    def backward(self, g):
        """Gradient with respect to rho_t -> gradient with respect to rho. The same
        chain read backwards, each matrix transposed:  T^T A^-1 P^T g."""
        return self.T.T @ self.A.solve(self.P.T @ g)


class Projection:
    """Heaviside (tanh) projection: push filtered densities toward 0 or 1.

                tanh(beta eta) + tanh(beta (rho_t - eta))
        rho_b = ------------------------------------------
                tanh(beta eta) + tanh(beta (1 - eta))

    beta is the sharpness (1 changes almost nothing, 32 is nearly a step) and eta the
    density that maps to one half."""

    def __init__(self, beta=1.0, eta=0.5):
        self.beta, self.eta = beta, eta

    def forward(self, rt):
        b, n = self.beta, self.eta
        denom = np.tanh(b*n) + np.tanh(b*(1 - n))
        return (np.tanh(b*n) + np.tanh(b*(rt - n)))/denom

    def grad(self, rt):
        """d rho_b / d rho_t, element by element."""
        b, n = self.beta, self.eta
        denom = np.tanh(b*n) + np.tanh(b*(1 - n))
        return b*(1 - np.tanh(b*(rt - n))**2)/denom

    def backward(self, rt, g):
        """Chain d(.)/d rho_b back to d(.)/d rho_t."""
        return g*self.grad(rt)

    def max_slope(self):
        """Steepest slope of the curve, reached at rho_t = eta. MMA's move limit is
        divided by it, so the physical density never moves faster than intended."""
        return float(self.grad(np.array([self.eta]))[0])


class DesignChain:
    """rho -> rho_t -> rho_b, with the locked elements, and the way back.

    Parameters
    ----------
    filt : PDEFilter
    keep, void : (ne,) bool arrays
        Elements that must stay solid or empty.
    lock_physical : bool
        True (default): locked elements are exactly solid or empty in rho_b, the field
        the physics sees and the part that gets printed. False: only the design variable
        is locked, and the filter then blurs the edge of the locked zone. That is what
        Phases 9 and 10 did; it is needed to reproduce their numbers.
    """
    RHO_MIN = 1e-3

    def __init__(self, filt, keep, void, lock_physical=True, project=True):
        self.filt, self.keep, self.void = filt, keep, void
        self.locked = keep | void
        self.lock_physical = lock_physical
        self.proj = Projection(1.0) if project else None

    def lock(self, rho):
        """Put the locked elements of a design back where they belong."""
        rho = rho.copy()
        rho[self.keep] = 1.0
        rho[self.void] = self.RHO_MIN
        return rho

    def forward(self, rho):
        """Returns rho_t (filtered) and rho_b (what the physics sees)."""
        rt = self.filt.forward(rho)
        rb = self.proj.forward(rt) if self.proj else rt.copy()
        if self.lock_physical:
            rb[self.keep] = 1.0
            rb[self.void] = 0.0
        return rt, rb

    def backward(self, rt, g):
        """d(.)/d rho_b -> d(.)/d rho."""
        if self.lock_physical:
            g = np.where(self.locked, 0.0, g)        # a locked element cannot move
        if self.proj:
            g = self.proj.backward(rt, g)
        return self.filt.backward(g)
