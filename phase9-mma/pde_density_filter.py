"""
The PDE (Helmholtz) filter from Phase 7, used as a DENSITY filter.

At the GE mesh's size the KD-tree density filter would need ~150 million
neighbour weights (the Phase 7 memory blow-up). The PDE filter needs none,
and it is linear too, so it splits into forward and backward exactly like
your DensityFilter:

    forward    rho_t = P A^-1 T rho        T: element -> nodes (V_e/4 each)
                                           A: (r^2 Kd + M), factored once
                                           P: nodes -> element (average of 4)
    backward   W^T g = T^T A^-1 P^T g      A is symmetric, so A^-T = A^-1

Same idea as your Wt: read the forward chain backwards, transposing each step.
A uniform field stays uniform (each row of M sums to V/4, the same as T).
"""
import numpy as np
from scipy.sparse import coo_matrix
from pde_filter import PDEFilter                     # Phase 7 (yours)


class PDEDensityFilter(PDEFilter):
    def __init__(self, nodes, tets, V, rmin):
        super().__init__(nodes, tets, V, rmin)
        nn, ne = len(nodes), len(tets)
        self.P = coo_matrix((np.full(4*ne, 0.25), (np.repeat(np.arange(ne), 4), tets.ravel())),
                            shape=(ne, nn)).tocsr()

    def forward(self, rho):
        return self.P @ self.lu.solve(self.T @ rho)

    def backward(self, g):
        return self.T.T @ self.lu.solve(self.P.T @ g)