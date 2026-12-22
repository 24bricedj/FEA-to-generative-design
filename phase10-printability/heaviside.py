"""
Heaviside (tanh) projection: push filtered densities toward 0 or 1 while
keeping a usable gradient, so the part the optimizer measures is the part
you can print.

Chain (each arrow is one stage, each has a forward and a backward):

    rho  --filter-->  rho_t  --project-->  rho_b  --physics-->  c, sigma, mass

Forward  (Wang, Lazarov & Sigmund 2011):

             tanh(beta*eta) + tanh(beta*(rho_t - eta))
    rho_b = -------------------------------------------
             tanh(beta*eta) + tanh(beta*(1 - eta))

Backward (chain rule, element by element -- the projection is local, so its
Jacobian is diagonal and "backward" is just a multiply):

    d(.)/d rho_t = d(.)/d rho_b * d rho_b/d rho_t

beta = sharpness (1 ~ no change, 32+ ~ nearly a hard step)
eta  = threshold (0.5 = the curve passes through (0.5, 0.5))
"""
import numpy as np


class Projection:
    def __init__(self, beta=1.0, eta=0.5):
        self.beta, self.eta = beta, eta

    def forward(self, rt):
        """Filtered densities rho_t -> projected densities rho_b (same shape)."""
        b, n = self.beta, self.eta
        denom = np.tanh(b*n) + np.tanh(b*(1 - n))
        rb = (np.tanh(b*n) + np.tanh(b*(rt - n)))/denom
        return rb

    def grad(self, rt):
        """d rho_b / d rho_t, element by element (same shape as rt)."""
        b, n = self.beta, self.eta
        denom = np.tanh(b*n) + np.tanh(b*(1 - n))
        # your hand derivation: d/dx tanh(u) = (1 - tanh^2 u) du/dx, du/drho_t = beta
        drb = b*(1 - np.tanh(b*(rt - n))**2)/denom
        return drb

    def backward(self, rt, g):
        """Chain a sensitivity g = d(.)/d rho_b back to d(.)/d rho_t."""
        return g*self.grad(rt)
