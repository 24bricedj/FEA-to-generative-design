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


def mises(s):
    """Von Mises stress from the 6 stress components in the last axis."""
    x, y, z, xy, yz, xz = np.moveaxis(s, -1, 0)
    return np.sqrt(0.5*((x - y)**2 + (y - z)**2 + (z - x)**2) + 3*(xy**2 + yz**2 + xz**2))


def von_mises(nodes, tets, u, E, nu):
    """Von Mises stress of every element from the displacement vector u."""
    return mises(element_stress(nodes, tets, u, E, nu))


def nodal_average(nodes, tets, V, field):
    """Element values -> node values: the volume-weighted mean of the elements
    around each node. This is how SimJEB (and most FEA programs) report stress."""
    w = np.repeat(V, 4)
    num = np.bincount(tets.ravel(), np.repeat(field, 4)*w, minlength=len(nodes))
    den = np.bincount(tets.ravel(), w, minlength=len(nodes))
    return num/np.maximum(den, 1e-30)


# ---------------------------------------------------------------------- quadratic tets
# A linear tet has one strain for its whole volume. When a thin wall bends, the strain must
# change from tension to compression across the thickness, and the linear tet resists that:
# two layers of them make a wall 50% too stiff. A quadratic tet has six more nodes, one in
# the middle of each edge, and its strain can vary linearly. The optimizer keeps linear tets
# (they are cheap, and its answer gets checked anyway); the verifier uses quadratic ones.
EDGES = np.array([[0, 1], [0, 2], [0, 3], [1, 2], [1, 3], [2, 3]])


def add_midpoints(nodes, tets):
    """Nodes and connectivity of the quadratic mesh.

    Returns the nodes (old ones first, then one per edge), the tets with 10 columns (corners,
    then the edges in the order of EDGES) and, for each new node, the two old ones beside it."""
    n = len(nodes)
    e = np.sort(tets[:, EDGES].reshape(-1, 2), axis=1)
    code, number = np.unique(e[:, 0]*n + e[:, 1], return_inverse=True)
    ends = np.stack([code//n, code % n], axis=1)
    return np.vstack([nodes, nodes[ends].mean(axis=1)]), np.hstack([tets, n + number.reshape(-1, 6)]), ends


def quadratic_slopes(lam):
    """How the quadratic shape functions change, written with the linear ones.

    In terms of the linear functions L_1..L_4 (which are also the position inside the tet),
    the corner function is L_a(2 L_a - 1) and the one of edge ij is 4 L_i L_j. By the chain
    rule, each gradient is a combination of the four constant gradients of the linear tet:

        grad N_a = (4 L_a - 1) grad L_a,        grad N_ij = 4 L_j grad L_i + 4 L_i grad L_j

    Returns those factors, (10, 4), at the position `lam`."""
    C = np.zeros((10, 4))
    C[range(4), range(4)] = 4*np.asarray(lam) - 1
    for k, (i, j) in enumerate(EDGES):
        C[4 + k, i], C[4 + k, j] = 4*lam[j], 4*lam[i]
    return C


def gauss_slopes():
    """quadratic_slopes at the 4 Gauss points of a tet. Each point counts for a quarter of the
    volume, and the sum is exact for quadratic functions such as B^T D B."""
    p, q = 0.5854101966249685, 0.1381966011250105
    return [quadratic_slopes(np.where(np.arange(4) == k, p, q)) for k in range(4)]


def quadratic_table():
    """T[a, i, b, j]: how much of the linear tet's 3x3 block (i, j) goes into block (a, b) of
    the quadratic tet.

    The stiffness is the integral of B^T D B, and by quadratic_slopes B is a combination of the
    linear tet's B with factors that depend on the position only. So those factors can be
    integrated once and for all:

        K10[a, b] = sum over i, j of T[a, i, b, j] K4[i, j]"""
    return sum(np.einsum("ai,bj->aibj", C, C) for C in gauss_slopes())/4


def quadratic_stiffness(KE):
    """30x30 stiffness of every quadratic tet from the 12x12 one of the linear tet."""
    K4 = KE.reshape(len(KE), 4, 3, 4, 3)
    return np.einsum("aibj,eimjn->eambn", quadratic_table(), K4, optimize=True).reshape(len(KE), 30, 30)


def quadratic_corner_stress(nodes, tets, tets10, u, E, nu):
    """Stress at the 4 corners of every quadratic tet, (ne, 4, 6)."""
    _, G = all_gradients(nodes, tets)
    ue, D = u.reshape(-1, 3)[tets10], iso_D_3d(E, nu)
    out = np.empty((len(tets), 4, 6))
    for k in range(4):
        slope = quadratic_slopes(np.eye(4)[k])
        grad = np.einsum("eai,eib->eab", G, np.einsum("ci,ecb->eib", slope, ue))    # d u_b / d x_a
        eps = np.stack([grad[:, 0, 0], grad[:, 1, 1], grad[:, 2, 2], grad[:, 0, 1] + grad[:, 1, 0],
                        grad[:, 1, 2] + grad[:, 2, 1], grad[:, 0, 2] + grad[:, 2, 0]], axis=1)
        out[:, k] = eps @ D.T
    return out
