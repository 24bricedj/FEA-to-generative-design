"""
Heat inside the optimizer: a density changes the temperatures, the temperatures push, and the push changes every response.

In the notation of heat.py, with one temperature per tet, the mean of its corners:

    K_T T = Q               K_T = sum k(rho_e) k_e0 + convection        k(rho) = k_min + (1 - k_min) rho^p
    K u = F + F_th          F_th = sum E(rho_e) (A_e T_e - a_e)         E(rho) = E_min + (1 - E_min) rho^p

A_e T_e - a_e is what a solid tet pushes with when it is warmer than the reference temperature; a_e is A_e T_e at the reference. Empty
elements need a conductivity of their own (settings.void_conductivity), or the heat equation has no solution inside them.

Dexter derived the gradient by hand. A response J(rho, u, T) needs two adjoints. The first is the one of responses.py. The second goes
the opposite way to the physics, from the displacements back to the temperatures:

    K lam = dJ/du               lam = 0 where a displacement is held
    K_T mu = dJ/dT + A^T lam    mu = 0 where a temperature is held      A^T lam = sum E(rho_e) A_e^T lam_e

    dJ/drho_e = direct part + E'(rho_e) [lam_e.(A_e T_e - a_e) - lam_e.K_e0 u_e] - k'(rho_e) mu_e.k_e0 T_e

lam_e.K_e0 u_e and the direct part are in responses.py, the rest is here. Convection has no density in it, so the surfaces that a fluid
touches must stay solid (model.build_model). LEARNING.md, sections 28 and 29.
"""
import numpy as np

from .element import iso_D_3d, tet_B
from .heat import conductivity_matrices, film_matrices, flux_load, held_nodes
from .model import E_MIN
from .solver import DirectSolver, Factorization, _Solver


class HeatSolver(DirectSolver):
    """The direct solver for one unknown per node. A third of the unknowns is so little that this also works without PARDISO, with SuperLU."""

    def __init__(self, KE, cells, n, fixed, tol=1e-6):
        _Solver.__init__(self, KE, cells, n, fixed, tol)
        self.F = Factorization(self.assembler.upper(np.ones(len(KE))))


class Warmth:
    """The temperatures of a design, the force that they push with, and both of them backwards.

    Nothing in here knows a tet, so the problem that was solved by hand runs through the same lines (tests/test_coupled.py).

    Parameters
    ----------
    cells : (ne, nt) int array
        The nodes of each element.
    k_e : (ne, nt, nt) array
        Its conductivity matrix when it is solid.
    push : (ne, nd) array
        What it pushes with when it is solid and one degree warmer than the reference, so A_e T_e - a_e = push * (mean of T_e - offset).
    edof, ndof
        As for the stiffness.
    heat : (n,) array
        The heat that comes into every node from outside: fluxes, and h T_inf of the fluids.
    k_min, penalty : float
        k(rho) = k_min + (1 - k_min) rho^penalty, as a share of the conductivity of the material.
    offset : float
        The temperature without thermal stress.
    fixed, held : arrays
        The nodes with a given temperature, and these temperatures.
    film : (faces, matrices), optional
        What the fluids add to K_T, whatever the density is.
    zero : float
        °C. All temperatures in here are counted from it.
    """

    def __init__(self, cells, k_e, push, edof, ndof, heat, k_min, penalty, offset=0.0, fixed=(), held=(), film=None, zero=0.0):
        self.cells, self.k_e, self.push, self.edof = np.asarray(cells), np.asarray(k_e, float), np.asarray(push, float), np.asarray(edof)
        self.heat, self.ndof, self.k_min, self.penalty, self.offset, self.zero = np.asarray(heat, float), ndof, k_min, penalty, offset, zero
        self.fixed, self.given = np.asarray(fixed, dtype=np.int64), np.zeros(len(self.heat))
        self.given[self.fixed] = held
        cells, k_e, corners = self.cells, self.k_e, self.cells.shape[1]
        self.films = len(film[0]) if film else 0
        if self.films:                                    # a triangle is an element whose last corners conduct nothing
            faces, H = film
            wide = np.zeros((len(H), corners, corners))
            wide[:, :3, :3] = H
            cells, k_e = np.vstack([cells, faces[:, [0, 1, 2] + [0]*(corners - 3)]]), np.concatenate([k_e, wide])
        self.solver = HeatSolver(k_e, cells, len(self.heat), self.fixed)
        # Given temperatures go to the right side, as in Phase 3: what every element would lead away with only them
        self.led = np.einsum("eij,ej->ei", k_e, self.given[cells]) if self.given.any() else None
        self.all_cells = cells

    # -- forwards
    def temperatures(self, rho):
        """The temperature of every node, counted from `zero`. The factorization stays loaded for the adjoints."""
        k = np.r_[self.k_min + (1 - self.k_min)*rho**self.penalty, np.ones(self.films)]
        self.solver.factor(k)
        b = self.heat
        if self.led is not None:
            b = b - np.bincount(self.all_cells.ravel(), (k[:, None]*self.led).ravel(), minlength=len(b))
        return self.given + self.solver.solve(b)

    def warmer(self, T):
        """How much warmer every element is than the temperature without thermal stress."""
        return T[self.cells].mean(axis=1) - self.offset

    def load(self, E, T):
        """F_th, (ndof,), of elements with the stiffnesses E."""
        return np.bincount(self.edof.ravel(), ((E*self.warmer(T))[:, None]*self.push).ravel(), minlength=self.ndof)

    # -- backwards
    def work(self, lam):
        """lam_e . push for every element and every column of lam."""
        return np.einsum("eim,ei->em", lam[self.edof], self.push)

    def back(self, E, lam):
        """A^T lam, (n, columns). Every corner has the same share in the mean temperature of its element."""
        share, corners = E[:, None]*self.work(lam)/self.cells.shape[1], self.cells.shape[1]
        return np.column_stack([np.bincount(self.cells.ravel(), np.repeat(s, corners), minlength=len(self.heat)) for s in share.T])

    def adjoint(self, E, dJ_dT, lam):
        """mu for every column of lam, with the factorization of the last temperatures."""
        b = dJ_dT + self.back(E, lam)
        return self.solver.solve(b)

    def slope(self, dE, rho, T, lam, mu):
        """What heat adds to dJ/drho of every element, (ne, columns): its push follows E(rho), and the heat it leads away follows k(rho)."""
        dk = self.penalty*(1 - self.k_min)*rho**(self.penalty - 1)
        pushed = dE[:, None]*self.work(lam)*self.warmer(T)[:, None]
        led = dk[:, None]*np.einsum("eim,ei->em", mu[self.cells], np.einsum("eij,ej->ei", self.k_e, T[self.cells]))
        return pushed - led


def of_model(model):
    """The heat of a problem file on the mesh of its design space. Temperatures are counted from the coldest one that is given."""
    p, m, X = model.problem, model.problem.material, model.nodes
    surfaces = p.heat.surfaces
    held = held_nodes(len(X), model.regions, surfaces)
    fixed, zero = np.where(held >= 0)[0], min(p.heat.given)
    heat, films = np.zeros(len(X)), []
    for s in surfaces:
        faces = model.regions[s.region].faces
        if s.flux is not None:
            heat += flux_load(X, faces, s.flux)
        elif s.convection is not None:
            heat += flux_load(X, faces, s.convection*(s.fluid - zero))
            films.append((faces, film_matrices(X, faces, s.convection)))
    push = tet_B(X, model.tets).transpose(0, 2, 1) @ (iso_D_3d(m.E, m.nu) @ [1.0, 1, 1, 0, 0, 0])*(m.expansion*model.V)[:, None]
    return Warmth(model.tets, conductivity_matrices(X, model.tets, m.conductivity), push, model.edof, model.ndof, heat,
                  p.settings.void_conductivity, p.settings.penalty, p.heat.reference - zero, fixed,
                  np.array([surfaces[i].temperature - zero for i in held[fixed]]), tuple(map(np.concatenate, zip(*films))) if films else None, zero)


def fields(model, rho):
    """What a design does under its loads and its heat: (U, V, T).

    U : (ndof, cases) the displacements.
    V : (ndof, cases) those that the forces alone cause. They are the adjoints of the compliance F.u. Without heat V is U.
    T : (nodes,) the temperatures, counted from model.warmth.zero, or None without heat.

    Both factorizations stay loaded for the adjoints."""
    E, w = E_MIN + (1 - E_MIN)*rho**model.problem.settings.penalty, model.warmth
    model.solver.factor(E)
    if w is None:
        U = model.solver.solve(model.F)
        return U, U, None
    T = w.temperatures(rho)
    both = model.solver.solve(np.column_stack([model.F, w.load(E, T)]))
    V, grown = both[:, :-1], both[:, -1:]
    return np.where(model.hot, V + grown, V), V, T
