"""
Loads and supports: turn "35 kN on the pin" into a force on every node.

From the phase folders, unchanged:
    surface_load                    Phase 7   fem3d_solve.py
    rbe3_force, rbe3_moment_z       Phase 8   validate_566.py

New here:
    spread_load     any force AND any moment on any set of nodes. rbe3_force and
                    rbe3_moment_z are special cases of it (see LEARNING.md, section 1).
    bearing_load    pin_load from Phase 7 for a hole in any direction
    pressure_load   constant pressure on a surface
    free_motions    which rigid motions the supports leave free
    hang            a few single DOFs that stop those motions (for ball joints)
    piston_loads    what a crank drive does to its piston, from Dexter's hand derivation
    upright_loads   what a car does to its front upright, from Dexter's hand derivation
"""
import numpy as np


# ------------------------------------------------------------- the Phase 7 and 8 originals
def rbe3_force(nodes, pin, ndof, vec):
    """A force vec = (Fx, Fy, Fz) shared equally by the nodes in `pin`."""
    F = np.zeros(ndof)
    for k in range(3):
        F[3*pin + k] += vec[k]/len(pin)
    return F


def rbe3_moment_z(nodes, pin, ndof, Mz):
    """A torque Mz about z on the nodes in `pin`, by the bolt-group formula
    f_i = Mz (z_hat x r_i) / sum |r_j|^2, with r measured in the x-y plane."""
    F = np.zeros(ndof)
    center = nodes[pin].mean(axis=0)
    r = nodes[pin] - center
    den = np.sum(r[:, 0]**2 + r[:, 1]**2)
    F[3*pin] += -Mz*r[:, 1]/den
    F[3*pin + 1] += Mz*r[:, 0]/den
    return F


def surface_load(nodes, faces, ndof, direction, total):
    """A total force spread evenly over triangles, along one axis (0 x, 1 y, 2 z).
    Each triangle hands a third of its share to each of its corners."""
    F = np.zeros(ndof)
    p = total/triangle_areas(nodes, faces).sum()
    share = p*triangle_areas(nodes, faces)/3
    for corner in range(3):
        np.add.at(F, 3*faces[:, corner] + direction, share)
    return F


# ---------------------------------------------------------------- small geometry help
def triangle_areas(nodes, faces):
    a, b, c = (nodes[faces[:, k]] for k in range(3))
    return 0.5*np.linalg.norm(np.cross(b - a, c - a), axis=1)


def triangle_normals(nodes, faces):
    """Unit normals; they point out of the part when `faces` came from
    mesh.boundary_faces, which orders the corners that way."""
    a, b, c = (nodes[faces[:, k]] for k in range(3))
    n = np.cross(b - a, c - a)
    return n/np.maximum(np.linalg.norm(n, axis=1, keepdims=True), 1e-300)


def nodal_areas(nodes, faces):
    """Each node's share of the surface: a third of every triangle it touches."""
    return np.bincount(faces.ravel(), np.repeat(triangle_areas(nodes, faces)/3, 3),
                       minlength=len(nodes))


# ------------------------------------------------------------------------ new loads
def spread_load(nodes, ids, ndof, force=(0, 0, 0), moment=(0, 0, 0), weights=None):
    """Share a force and a moment out over a group of nodes (an RBE3 connector).

        f_i = w_i ( F/W  +  omega x r_i ),        omega = J^-1 M

    r_i is measured from the weighted centre of the group, W = sum w_i, and
    J = sum w_i (|r_i|^2 I - r_i r_i^T) is the group's inertia matrix. The first term
    adds up to F and has no moment; the second adds up to no force and exactly M.

    Parameters
    ----------
    ids : (m,) int array
        The nodes that carry the load.
    weights : (m,) array, optional
        1 for every node if omitted (what SimJEB and Phase 8 did). With nodal_areas
        the result no longer depends on where the mesh happens to be fine.

    Returns
    -------
    (ndof,) array of nodal forces.
    """
    force, moment = np.asarray(force, float), np.asarray(moment, float)
    w = np.ones(len(ids)) if weights is None else np.asarray(weights, float)
    W = w.sum()
    r = nodes[ids] - (w[:, None]*nodes[ids]).sum(axis=0)/W
    f = np.outer(w, force/W)
    if np.any(moment != 0):
        J = np.einsum("i,ij,ij->", w, r, r)*np.eye(3) - (w[:, None]*r).T @ r
        omega = np.linalg.lstsq(J, moment, rcond=1e-10)[0]
        if np.linalg.norm(J @ omega - moment) > 1e-6*np.linalg.norm(moment):
            raise ValueError("this region cannot carry that moment: its nodes lie on a line "
                             "along the moment's axis, so there is no lever arm")
        f += w[:, None]*np.cross(omega, r)
    F = np.zeros(ndof)
    for k in range(3):
        np.add.at(F, 3*np.asarray(ids) + k, f[:, k])
    return F


def fit_cylinder(nodes, faces):
    """Axis direction, a point on the axis and the radius of a cylindrical surface.

    Every normal of a cylinder is perpendicular to its axis, so the axis is the
    direction in which the normals have (almost) no component. The centre and radius
    then follow from  x . n = c . n + s R  by least squares (s = -1 inside a hole)."""
    n = triangle_normals(nodes, faces)
    A = triangle_areas(nodes, faces)
    x = nodes[faces].mean(axis=1)
    axis = np.linalg.eigh((A[:, None]*n).T @ n)[1][:, 0]
    lhs = np.column_stack([n, np.ones(len(n))])
    sol = np.linalg.lstsq(np.vstack([lhs, np.r_[axis, 0]]),
                          np.r_[np.einsum("ij,ij->i", x, n), axis @ x.mean(axis=0)], rcond=None)[0]
    return axis, sol[:3], abs(sol[3])


def bearing_load(nodes, faces, ndof, force):
    """Phase 7's pin_load for a hole in any direction: a pin pulling along `force`
    presses only on the half of the hole that faces it (r . force > 0), and that half
    takes the load as a uniform push."""
    force = np.asarray(force, float)
    axis, centre, _ = fit_cylinder(nodes, faces)
    if abs(axis @ force) > 0.05*np.linalg.norm(force):
        raise ValueError("a bearing load must be perpendicular to the hole's axis; "
                         "use spread: area for the part of the load along the axis")
    r = nodes[faces].mean(axis=1) - centre
    r -= np.outer(r @ axis, axis)
    half = faces[r @ force > 0]
    return sum(surface_load(nodes, half, ndof, k, force[k]) for k in range(3))


def pressure_load(nodes, faces, ndof, p):
    """Constant pressure p (MPa) pushing into the surface."""
    push = -p*(triangle_areas(nodes, faces)/3)[:, None]*triangle_normals(nodes, faces)
    F = np.zeros(ndof)
    for corner in range(3):
        for k in range(3):
            np.add.at(F, 3*faces[:, corner] + k, push[:, k])
    return F


# -------------------------------------- the forces on two parts, as Dexter derived them by hand on 31 December 2026
def piston_loads(angle, pressure, crank_radius, rod_length, rpm, mass, bore):
    """The forces on a piston. SI units, but the angle of the crank in degrees after the top and the pressure in bar.

        a = -r w^2 (cos t + (r/L) cos 2t),   sin phi = r sin t/L,   F_net = F_gas - m |a|,   F_rod = F_net/cos phi,   N = F_net tan phi

    mass: piston, rings and pin. The acceleration is positive towards the head; the rod force is positive when it is pressed.
    F_net holds where a is negative, on the upper part of the stroke (at 0 and 15 degrees too). Near the bottom the piston is pushed up,
    and m |a| would have to be added. The formula is used as it was derived, so do not take the forces from there."""
    t, w = np.radians(angle), 2*np.pi*rpm/60
    a = -crank_radius*w**2*(np.cos(t) + crank_radius/rod_length*np.cos(2*t))
    phi = np.arcsin(crank_radius*np.sin(t)/rod_length)
    gas = pressure*1e5*np.pi/4*bore**2
    net = gas - mass*abs(a)
    return {k: float(v) for k, v in dict(acceleration=a, rod_angle=np.degrees(phi), gas=gas, net=net, rod=net/np.cos(phi), side=net*np.tan(phi)).items()}


def upright_loads(mass, wheelbase, track, height, front_share, wheel_radius, caliper_radius, grip, downforce=0.0, g=9.81):
    """The forces on the outer front upright of a car that corners or brakes as hard as its tires allow. SI units.

        a = mu (m g + D)/m
        cornering:  dF = m a h/t,   Fz = f ((m g + D)/2 + dF),    Fy = mu Fz,   M = Fy R
        braking:    dF = m a h/l,   Fz = (f (m g + D) + dF)/2,    Fx = mu Fz,   Fc = Fx R/r_c

    height: of the centre of mass. front_share: how much of the weight, and of the downforce, is on the front axle."""
    weight = mass*g + downforce
    a = grip*weight/mass
    corner = front_share*(weight/2 + mass*a*height/track)
    brake = (front_share*weight + mass*a*height/wheelbase)/2
    return dict(acceleration=a, cornering=dict(wheel=corner, side=grip*corner, moment=grip*corner*wheel_radius),
                braking=dict(wheel=brake, brake=grip*brake, caliper=grip*brake*wheel_radius/caliper_radius))


# ------------------------------------------------------------------------- supports
def rigid_body_modes(nodes):
    """The 6 motions that strain nothing: three translations, then rotations about
    z, x and y. (Phase 7, fast_solve.py.) Shape (ndof, 6)."""
    B = np.zeros((3*len(nodes), 6))
    x, y, z = nodes[:, 0], nodes[:, 1], nodes[:, 2]
    B[0::3, 0] = 1
    B[1::3, 1] = 1
    B[2::3, 2] = 1
    B[0::3, 3], B[1::3, 3] = -y, x
    B[1::3, 4], B[2::3, 4] = -z, y
    B[0::3, 5], B[2::3, 5] = z, -x
    return B


def _axis_name(v):
    """(0, 0, 1) -> "z", also if it is a degree off;  a slanted direction -> its three numbers."""
    v = v/np.abs(v).max()
    big = np.where(np.abs(v) > 0.03)[0]
    return "xyz"[big[0]] if len(big) == 1 else str((np.round(v/np.linalg.norm(v), 2) + 0.0).tolist())


def _motions(nodes):
    """The rigid motions with their centre in the middle of the part and rotations scaled to its
    size, so that all numbers are of order 1. Order: rotations about x, y, z, then x, y, z slides."""
    size = np.ptp(nodes, axis=0).max()
    return rigid_body_modes((nodes - nodes.mean(axis=0))/size)[:, [4, 5, 3, 0, 1, 2]]


def _null_space(rows):
    """The combinations of the six motions (one per row of the result) that are zero in every given row."""
    if not len(rows):
        return np.eye(6)
    _, s, Vt = np.linalg.svd(np.linalg.qr(rows, mode="r"), full_matrices=True)     # QR first: the rest is only 6 x 6
    s = np.r_[s, np.zeros(6 - len(s))]
    return Vt[s < 1e-6*max(s.max(), 1e-30)]


def hang(nodes, fixed, near):
    """The rigid motions that the fixed DOFs do not stop, as the columns of an (ndof, r) array, and r
    single DOFs that would stop them, picked among the nodes `near`."""
    from scipy.linalg import qr
    B = _motions(nodes)
    R = B @ _null_space(B[fixed]).T
    dofs = (3*np.asarray(near)[:, None] + np.arange(3)).ravel()
    order = qr(R[dofs].T, mode="economic", pivoting=True)[2]         # the first r columns are the most independent ones
    return R, dofs[order[:R.shape[1]]]


def free_motions(nodes, fixed, means=None):
    """Plain-language list of the rigid motions that the supports do not stop.

    A rigid motion is stopped when some fixed DOF would have to move, or a surface on a ball joint
    would have to move on average (means: one row per held average, see model.supports_and_loads).
    So the free ones are the combinations of the six modes that are zero in all of these rows. An empty
    list means the part is held."""
    B = _motions(nodes)
    free = _null_space(np.vstack([B[np.asarray(fixed, dtype=int)]] + ([means @ B] if means is not None and len(means) else [])))

    # any mixture of free motions is free too, so tidy them up: Gauss elimination leaves
    # one leading motion per row, rotations first (a rotation may carry a slide with it,
    # which only says where its axis passes)
    lead = 0
    for col in range(6):
        if lead == len(free):
            break
        best = lead + np.argmax(np.abs(free[lead:, col]))
        if abs(free[best, col]) < 1e-6:
            continue
        free[[lead, best]] = free[[best, lead]]
        free[lead] /= free[lead, col]
        for r in range(len(free)):
            if r != lead:
                free[r] -= free[r, col]*free[lead]
        lead += 1
    return ["rotating about " + _axis_name(v[:3]) if np.abs(v[:3]).max() > 1e-6
            else "sliding along " + _axis_name(v[3:]) for v in free]
