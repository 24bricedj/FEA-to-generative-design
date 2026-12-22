"""
Peak stress as one smooth number, and its gradient by the adjoint method.

From the phase folders:
    StressMeasure, adjoint_term     Phase 9    stress2d.py
    M3                              Phase 9    stress3d.py
    the per-element factor k        Phase 10   ge_joint.py (KappaStressMeasure)

    element stress     s_e     = k_e D B_e u_e
    von Mises          vm_e    = sqrt(s_e^T M s_e)
    relaxed stress     sig_e   = rho_e^q vm_e           q < 1: gray cannot hide stress
    p-norm             sig_PN  = (sum_e sig_e^P)^(1/P)  a smooth maximum
    weight             w_e     = (sig_e/sig_PN)^(P-1)   = d sig_PN / d sig_e
    adjoint load       d sig_PN/du  <-  sum_e k_e w_e rho_e^q B_e^T D M s_e / vm_e
    adjoint solve      K lam = d sig_PN/du
    gradient           w_e q rho_e^(q-1) vm_e  -  E'(rho_e) lam_e^T K_e u_e
                       (direct)                   (through u)

The factor k_e does two jobs that Phase 10 kept apart. Next to a joint it is
limit/allowable, so one limit covers zones with different allowables. Where the coarse
mesh is known to read low it is the correction kappa. Both just multiply the element's
stress, so one factor is enough, and a p-norm of p-norms with the same P is the same
as a single p-norm over everything.
"""
import numpy as np

# von Mises as a matrix: vm^2 = s^T M s
M2 = np.array([[1.0, -0.5, 0.0],
               [-0.5, 1.0, 0.0],
               [0.0, 0.0, 3.0]])                                  # plane stress
M3 = np.array([[1.0, -0.5, -0.5, 0.0, 0.0, 0.0],
               [-0.5, 1.0, -0.5, 0.0, 0.0, 0.0],
               [-0.5, -0.5, 1.0, 0.0, 0.0, 0.0],
               [0.0, 0.0, 0.0, 3.0, 0.0, 0.0],
               [0.0, 0.0, 0.0, 0.0, 3.0, 0.0],
               [0.0, 0.0, 0.0, 0.0, 0.0, 3.0]])                   # 3D


class StressMeasure:
    """p-norm of the relaxed von Mises stress over a set of elements.

    Parameters
    ----------
    B, D : (ne, ns, nd) and (ns, ns) arrays
        Strain-displacement matrices of the measured elements, and the material law.
    edof : (ne, nd) int array
    q, P : float
        Relaxation exponent and p-norm exponent.
    """

    def __init__(self, B, D, edof, ndof, q=0.5, P=8.0, M=M3):
        self.edof, self.ndof, self.q, self.P, self.M = edof, ndof, q, P, M
        self.DB = np.matmul(D, B)

    def evaluate(self, rho, u, k=None):
        """Returns sig_PN, sig_e, vm_e, d sig_PN/du (ndof,) and the direct part of
        d sig_PN/d rho (ne,)."""
        q, P = self.q, self.P
        k = np.ones(len(rho)) if k is None else k
        s = k[:, None]*np.matmul(self.DB, u[self.edof][:, :, None])[:, :, 0]
        Ms = s @ self.M
        vm = np.sqrt(np.einsum("ei,ei->e", s, Ms) + 1e-12)
        sig = rho**q*vm                                           # relaxed stress
        pn = np.sum(sig**P)**(1/P)                                # p-norm

        w = (sig/pn)**(P - 1)
        DMs = k[:, None]*np.matmul(Ms[:, None, :], self.DB)[:, 0, :]
        g = DMs*(w*rho**q/vm)[:, None]
        dpn_du = np.bincount(self.edof.ravel(), g.ravel(), minlength=self.ndof)
        direct = w*q*rho**(q - 1)*vm                              # the rho^q factor's own slope
        return pn, sig, vm, dpn_du, direct


def element_energy(KE, edof, a, b):
    """a_e^T K_e b_e for every element (strain energy when a = b = u)."""
    Kb = np.matmul(KE, b[edof][:, :, None])[:, :, 0]
    return np.einsum("ei,ei->e", a[edof], Kb)


def adjoint_term(rho, penal, KE, edof, u, lam, Emin=0.0):
    """Gradient through the displacements: -E'(rho) lam_e^T K_e u_e, with
    E(rho) = Emin + (1 - Emin) rho^penal."""
    return -penal*(1 - Emin)*rho**(penal - 1)*element_energy(KE, edof, lam, u)
