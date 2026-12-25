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

    def nodal(self, rho):
        """The filtered density at the nodes:  A^-1 T rho. It is continuous and smooth, so
        the finished part's surface is drawn from it (see surface.py)."""
        return self.A.solve(self.T @ rho)

    def forward(self, rho):
        """Design densities -> filtered densities:  P A^-1 T rho."""
        return self.P @ self.nodal(rho)

    def backward(self, g):
        """Gradient with respect to rho_t -> gradient with respect to rho. The same
        chain read backwards, each matrix transposed:  T^T A^-1 P^T g."""
        return self.backward_nodal(self.P.T @ g)

    def backward_nodal(self, g):
        """Gradient with respect to the nodal values -> gradient with respect to rho."""
        return self.T.T @ self.A.solve(g)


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

    def inverse(self, rb):
        """The rho_t that gives this rho_b."""
        b, n = self.beta, self.eta
        t = rb*(np.tanh(b*n) + np.tanh(b*(1 - n))) - np.tanh(b*n)
        rt = n + np.arctanh(np.clip(t, -1 + 1e-15, 1 - 1e-15))/b
        return np.where(rb >= 1, 1.0, np.where(rb <= 0, 0.0, np.clip(rt, 0, 1)))

    def curvature(self, rt):
        """d^2 rho_b / d rho_t^2."""
        t = np.tanh(self.beta*(rt - self.eta))
        return -2*self.beta*t*self.grad(rt)

    def backward(self, rt, g):
        """Chain d(.)/d rho_b back to d(.)/d rho_t."""
        return g*self.grad(rt)

    def max_slope(self):
        """Steepest slope of the curve, reached at rho_t = eta. MMA's move limit is
        divided by it, so the physical density never moves faster than intended."""
        return float(self.grad(np.array([self.eta]))[0])


class DesignChain:
    """rho -> rho_t -> rho_b, with the elements that must stay solid, and the way back.

    Parameters
    ----------
    filt : PDEFilter
    keep : (ne,) bool array
        Elements that must stay solid.
    lock_physical : bool
        True (default): keep elements are exactly solid in rho_b, the field the physics
        sees and the part that gets printed. False: only the design variable is locked, and
        the filter then blurs the edge of the solid zone. Phases 9 and 10 did that, so it is
        needed to reproduce their numbers.
    """
    RHO_MIN = 1e-3

    def __init__(self, filt, keep, lock_physical=True, beta=1.0):
        self.filt, self.keep, self.lock_physical = filt, keep, lock_physical
        self.proj = Projection(beta)

    def lock(self, rho):
        """Put the solid zones of a design back."""
        return np.where(self.keep, 1.0, rho)

    def forward(self, rho):
        """Returns rho_t (filtered) and rho_b (what the physics sees).

        Where the design jumps from empty to solid within an element or two, the filter
        overshoots slightly past 0 and 1. A negative density is a negative stiffness, so the
        overshoot is cut off before the projection."""
        rt = self.filt.forward(rho)
        cut = np.clip(rt, 0.0, 1.0)
        rb = self.proj.forward(cut) if self.proj else cut
        if self.lock_physical:
            rb[self.keep] = 1.0
        return rt, rb

    def backward(self, rt, g):
        """d(.)/d rho_b -> d(.)/d rho, for one gradient (ne,) or several (ne, k)."""
        each = (slice(None),) + (None,)*(g.ndim - 1)          # match (ne,) arrays to (ne, k)
        if self.lock_physical:
            g = np.where(self.keep[each], 0.0, g)             # a locked element cannot move
        g = g*((rt > -1e-9) & (rt < 1 + 1e-9))[each]         # no slope where the overshoot is cut
        if self.proj:
            g = g*self.proj.grad(rt)[each]
        return self.filt.backward(g)
