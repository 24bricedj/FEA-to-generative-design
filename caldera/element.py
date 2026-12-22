"""
The linear tetrahedron: 4 nodes, 3 displacements each, constant strain inside.

These functions come from the phase folders. The names and the math are unchanged;
only the Python loops became array operations, so they work on every element at once.

    iso_D_3d, tet_gradients, element_stiffness_tet    Phase 7   fem3d.py
    precompute_3d_fast                                Phase 8   fem_fast.py
    tet_B                                             Phase 9   stress3d.py
    von_mises                                         Phase 8   optimize_ge.py
    nodal_average                                     Phase 8   rescore_smooth.py

tests/test_element.py checks each one against the original in its phase folder.

Conventions used everywhere in caldera
    units      mm, N, MPa (so E is in MPa and energy is in N mm)
    strain     [eps_x, eps_y, eps_z, gamma_xy, gamma_yz, gamma_xz]
    DOFs       node n owns DOFs 3n, 3n+1, 3n+2 (its x, y, z displacement)
"""
import numpy as np


# ------------------------------------------------------------------ material law
def iso_D_3d(E, nu):
    """6x6 isotropic constitutive matrix: stress = D @ strain."""
    c = E/((1 + nu)*(1 - 2*nu))
    D = np.zeros((6, 6))
    D[:3, :3] = nu
    np.fill_diagonal(D[:3, :3], 1 - nu)
    D[3:, 3:] = np.eye(3)*(1 - 2*nu)/2
    return c*D


# -------------------------------------------------------- one element, for reading
def tet_gradients(coords):
    """Volume and shape-function gradients of one tet.

    The shape functions N_i = a_i + b_i x + c_i y + d_i z equal 1 at node i and 0 at
    the other three. Stacking those conditions gives C @ coefficients = I with
    C = [1 x y z], so the coefficients are the columns of inv(C), and det(C) = 6V.

    Parameters
    ----------
    coords : (4, 3) array
        Corner coordinates.

    Returns
    -------
    V : float
        Volume (negative if the corners are ordered inside out).
    G : (3, 4) array
        G[:, i] = [dN_i/dx, dN_i/dy, dN_i/dz].
    """
    C = np.hstack([np.ones((4, 1)), coords])
    V = np.linalg.det(C)/6.0
    G = np.linalg.inv(C)[1:, :]
    return V, G


def element_stiffness_tet(coords, E, nu):
    """12x12 stiffness of one tet, k = B^T D B V. Kept as the readable reference;
    precompute_3d_fast does the same thing for all elements at once."""
    V, G = tet_gradients(coords)
    B = np.zeros((6, 12))
    for i in range(4):
        bx, by, bz = G[:, i]
        B[:, 3*i:3*i+3] = np.array([
            [bx, 0, 0],
            [0, by, 0],
            [0, 0, bz],
            [by, bx, 0],
            [0, bz, by],
            [bz, 0, bx],
        ])
    return B.T @ iso_D_3d(E, nu) @ B * V


# ------------------------------------------------------------ all elements at once
def signed_volumes(nodes, tets):
    """Volume of every tet; negative where the corner order is inside out."""
    a, b, c, d = (nodes[tets[:, k]] for k in range(4))
    return np.einsum("ij,ij->i", b - a, np.cross(c - a, d - a))/6.0


def fix_orientation(nodes, tets):
    """Swap two corners of every inside-out tet so that all volumes are positive."""
    tets = np.asarray(tets, dtype=np.int64).copy()
    flip = signed_volumes(nodes, tets) < 0
    tets[flip] = tets[flip][:, [0, 2, 1, 3]]
    return tets


def all_gradients(nodes, tets):
    """tet_gradients for every element: V (ne,) and G (ne, 3, 4)."""
    C = np.concatenate([np.ones((len(tets), 4, 1)), nodes[tets]], axis=2)
    return np.linalg.det(C)/6.0, np.linalg.inv(C)[:, 1:, :]


def tet_B(nodes, tets):
    """Strain-displacement matrix B (ne, 6, 12) of every tet: strain = B @ u_e."""
    _, G = all_gradients(nodes, tets)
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


def element_dofs(tets):
    """The 12 DOF numbers of every tet, in the order B and KE use them."""
    return np.repeat(3*tets, 3, axis=1) + np.tile([0, 1, 2], 4)


def precompute_3d_fast(nodes, tets, E, nu):
    """Everything about the mesh that does not change while the density does.

    Returns
    -------
    KE : (ne, 12, 12) array
        Stiffness of each element at full density.
    V : (ne,) array
        Element volumes, all positive.
    edof : (ne, 12) int32 array
        DOF numbers of each element.
    tets : (ne, 4) array
        The input tets with any inside-out ones re-ordered. Use these from here on.
    """
    tets = fix_orientation(nodes, tets)
    V = signed_volumes(nodes, tets)
    B = tet_B(nodes, tets)
    # k = B^T D B V, done as two batched matrix products
    DB = np.matmul(iso_D_3d(E, nu), B)
    KE = np.matmul(B.transpose(0, 2, 1), DB)*V[:, None, None]
    return KE, V, element_dofs(tets).astype(np.int32), tets


# ------------------------------------------------------------------------- stress
def element_stress(nodes, tets, u, E, nu):
    """The 6 stresses of every element, sigma = D B u_e. Returns (ne, 6)."""
    _, G = all_gradients(nodes, tets)
    ue = u.reshape(-1, 3)[tets]                         # (ne, 4 nodes, 3 directions)
    grad = np.einsum("eai,eib->eab", G, ue)             # grad[e, a, b] = d u_b / d x_a
    eps = np.stack([grad[:, 0, 0], grad[:, 1, 1], grad[:, 2, 2],
                    grad[:, 0, 1] + grad[:, 1, 0],
                    grad[:, 1, 2] + grad[:, 2, 1],
                    grad[:, 0, 2] + grad[:, 2, 0]], axis=1)
    return eps @ iso_D_3d(E, nu).T


def von_mises(nodes, tets, u, E, nu):
    """Von Mises stress of every element from the displacement vector u."""
    s = element_stress(nodes, tets, u, E, nu)
    return np.sqrt(0.5*((s[:, 0] - s[:, 1])**2 + (s[:, 1] - s[:, 2])**2 + (s[:, 2] - s[:, 0])**2)
                   + 3*(s[:, 3]**2 + s[:, 4]**2 + s[:, 5]**2))


def nodal_average(nodes, tets, V, field):
    """Element values -> node values: the volume-weighted mean of the elements
    around each node. This is how SimJEB (and most FEA programs) report stress."""
    w = np.repeat(V, 4)
    num = np.bincount(tets.ravel(), np.repeat(field, 4)*w, minlength=len(nodes))
    den = np.bincount(tets.ravel(), w, minlength=len(nodes))
    return num/np.maximum(den, 1e-30)
