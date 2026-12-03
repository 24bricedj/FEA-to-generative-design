"""
3D (tet) pieces for the stress constraint.

The point of this file is how LITTLE it contains. Your 2D StressMeasure never
assumed 2D: every einsum in it works for any size of s, M and B. Going to 3D
only changes the two matrices that describe the element:

        2D (triangle, plane stress)      3D (tet)
  s     [sx, sy, txy]          3         [sx, sy, sz, txy, tyz, tzx]     6
  M     3 x 3                            6 x 6   (the one you just derived)
  B     3 x 6                            6 x 12
  dvm/du_e = (DB)^T M s / vm             same formula -> 12 numbers per element

So 3D = your stress2d.StressMeasure + M3 + tet B. The adjoint, the p-norm,
the relaxation and MMA carry over untouched.
"""
import numpy as np

M3 = np.array([[ 1.0, -0.5, -0.5, 0.0, 0.0, 0.0],
               [-0.5,  1.0, -0.5, 0.0, 0.0, 0.0],
               [-0.5, -0.5,  1.0, 0.0, 0.0, 0.0],
               [ 0.0,  0.0,  0.0, 3.0, 0.0, 0.0],
               [ 0.0,  0.0,  0.0, 0.0, 3.0, 0.0],
               [ 0.0,  0.0,  0.0, 0.0, 0.0, 3.0]])


def tet_B(nodes, tets):
    """B (ne, 6, 12) for every tet: your Phase 7 B, all elements at once.
    Same rows as fem_fast: eps_x, eps_y, eps_z, gamma_xy, gamma_yz, gamma_xz.
    Pass the tets that precompute_3d_fast RETURNS (it fixes inverted ones)."""
    C = np.concatenate([np.ones((len(tets), 4, 1)), nodes[tets]], axis=2)
    G = np.linalg.inv(C)[:, 1:, :]                    # dN_i/dx, dN_i/dy, dN_i/dz
    B = np.zeros((len(tets), 6, 12))
    for i in range(4):
        bx, by, bz = G[:, 0, i], G[:, 1, i], G[:, 2, i]
        B[:, 0, 3*i] = bx
        B[:, 1, 3*i + 1] = by
        B[:, 2, 3*i + 2] = bz
        B[:, 3, 3*i], B[:, 3, 3*i + 1] = by, bx
        B[:, 4, 3*i + 1], B[:, 4, 3*i + 2] = bz, by
        B[:, 5, 3*i], B[:, 5, 3*i + 2] = bz, bx
    return B