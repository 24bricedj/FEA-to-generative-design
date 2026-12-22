"""
Mesh convergence at the hot spots by SUBMODELING and NESTED refinement.

    python submodel_converge.py ge_bracket_252g.stl            (R = 6 mm ball, 3 levels)
    python submodel_converge.py ge_bracket_252g.stl 6 4        (radius, number of levels)
    python submodel_converge.py part.stl 6 3 part_field.vti    (snap refined surface nodes onto
                                                                the smooth surface: no facets)

Why: re-meshing the whole part from scratch at each size scatters the peak by ~5%
(different element layouts), which swamps the change we're trying to measure.
Instead, for each load case:

  1. solve the full part once on the 1 mm mesh (the global model)
  2. cut out the ball of elements within R mm of that case's hot spot
  3. hold the cut boundary at the global model's DISPLACEMENTS (they converge as
     h^2, so they are already accurate; stresses converge only as h^1)
  4. split every tet in the ball into 8 at its edge midpoints, again and again.
     Each mesh contains the previous one exactly (nested), so the only thing that
     changes between levels is h, and Richardson extrapolation applies:

        p      = ln( (s0 - s1) / (s1 - s2) ) / ln 2
        s_star = s2 - (s1 - s2) / (2^p - 1)

Level 0 is the global mesh itself inside the ball, so its solution must equal the
global solution there: that is checked first (a free test of the whole setup).

Four measures per level, because a raw peak on a faceted STL can keep climbing at
concave facet edges even when everything else has converged:
  peak node    max nodal-averaged von Mises (what the verifier reports)
  peak elem    max element (centroid) von Mises
  at point     nodal-averaged von Mises interpolated at the hot spot itself
  avg 1 mm     volume-weighted mean von Mises over a 1 mm ball around the hot spot
All measured more than B_GAP mm from the cut boundary (the boundary values are
interpolated from the coarse model, so stresses right next to it are not trusted).
"""
import sys
import time
import numpy as np
import pyamg
import pyvista as pv
from scipy.sparse import coo_matrix
from scipy.spatial import cKDTree

from fem_fast import precompute_3d_fast
from fast_solve import rigid_body_modes
from optimize_ge import von_mises
from rescore_smooth import score, nodal_average, E, NU

B_GAP = 2.0       # mm: ignore stresses this close to the cut boundary


class SmoothSurface:
    """The part's true surface {f = t}, with f the smoothed density saved by
    rescore_smooth.make_part (a .vti grid), interpolated by cubic splines so f and
    its gradient are smooth between voxels.

    project(X): Newton steps along the gradient (Dexter's derivation, Dec 21)
        s = (t - f(x)) / |grad f(x)|^2,   x <- x + s * grad f(x)
    repeated 3 times."""

    def __init__(self, vti):
        from scipy.ndimage import spline_filter
        img = pv.read(vti)
        self.t = float(img.field_data["iso"][0])
        self.o = np.array(img.origin)
        self.h = np.array(img.spacing)
        d = img.dimensions
        self.c = spline_filter(img["rho"].reshape(d[::-1]).astype(float), order=3)

    def f(self, X):
        from scipy.ndimage import map_coordinates
        idx = ((X - self.o)/self.h)[:, ::-1].T            # (z, y, x) index order
        return map_coordinates(self.c, idx, order=3, prefilter=False, mode="nearest")

    def grad(self, X, d=0.02):
        return np.stack([(self.f(X + d*e) - self.f(X - d*e))/(2*d) for e in np.eye(3)], axis=1)

    def project(self, X, iters=5, cap=0.3):
        X = X.copy()
        for _ in range(iters):
            g = self.grad(X)
            step = ((self.t - self.f(X))/np.maximum((g*g).sum(1), 1e-12))[:, None]*g
            n = np.linalg.norm(step, axis=1, keepdims=True)
            X += step*np.minimum(1.0, cap/np.maximum(n, 1e-12))
        return X


def signed_volume(nodes, tets):
    a, b, c, d = (nodes[tets[:, k]] for k in range(4))
    return np.einsum("ij,ij->i", b - a, np.cross(c - a, d - a))/6


def snap_surface(nodes, tets, surf_faces, fixed, smooth):
    """Move free-surface nodes (not on the cut) onto the smooth surface; undo any
    move that would flip or crush a tet."""
    sn = np.setdiff1d(np.unique(np.array(surf_faces)), np.array(sorted(fixed)))
    v0 = signed_volume(nodes, tets)
    new = nodes.copy()
    new[sn] = smooth.project(nodes[sn])
    for _ in range(10):
        v1 = signed_volume(new, tets)
        bad = np.where((np.sign(v1) != np.sign(v0)) | (np.abs(v1) < 0.05*np.abs(v0)))[0]
        if len(bad) == 0:
            break
        back = np.intersect1d(np.unique(tets[bad]), sn)
        new[back] = nodes[back]
    moved = np.linalg.norm(new[sn] - nodes[sn], axis=1)
    return new, moved
R_AVG = 1.0       # mm: radius of the fixed averaging ball
TOP_K = int(__import__("os").environ.get("TOP_K", 1))   # hot spots per load case
SEP = 6.0         # mm: minimum spacing between screened hot spots


def red_refine(nodes, tets, cut_faces, ubc, surf_faces=()):
    """Split every tet into 8 at its edge midpoints (shortest interior diagonal).
    Cut-boundary faces split into 4; new boundary nodes get the average of their
    edge's end values, which is exactly the coarse (linear) field there."""
    e = np.sort(np.concatenate([tets[:, [a, b]] for a, b in
                                [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]]), axis=1)
    edges, inv = np.unique(e, axis=0, return_inverse=True)
    mid = len(nodes) + np.arange(len(edges))
    new_nodes = np.vstack([nodes, 0.5*(nodes[edges[:, 0]] + nodes[edges[:, 1]])])
    ne = len(tets)
    m01, m02, m03, m12, m13, m23 = [mid[inv[k*ne:(k + 1)*ne]] for k in range(6)]
    v0, v1, v2, v3 = tets.T
    kids = [np.c_[v0, m01, m02, m03], np.c_[v1, m01, m12, m13],
            np.c_[v2, m02, m12, m23], np.c_[v3, m03, m13, m23]]
    # interior octahedron: 4 tets around the shortest of its 3 diagonals
    P = new_nodes
    L = np.c_[np.linalg.norm(P[m01] - P[m23], axis=1),
              np.linalg.norm(P[m02] - P[m13], axis=1),
              np.linalg.norm(P[m03] - P[m12], axis=1)]
    pick = L.argmin(axis=1)
    diag = [(m01, m23, [m02, m03, m13, m12]),
            (m02, m13, [m01, m03, m23, m12]),
            (m03, m12, [m01, m02, m23, m13])]
    oct_tets = np.zeros((ne, 4, 4), dtype=np.int64)
    for k, (a, b, ring) in enumerate(diag):
        sel = pick == k
        for j in range(4):
            oct_tets[sel, j] = np.c_[a[sel], b[sel], ring[j][sel], ring[(j + 1) % 4][sel]]
    new_tets = np.vstack(kids + [oct_tets.reshape(-1, 4)])

    # boundary: split each cut face into 4, interpolate boundary displacements
    lookup = {tuple(edges[i]): mid[i] for i in range(len(edges))}
    def m(a, b):
        return lookup[(a, b) if a < b else (b, a)]
    new_faces = []
    new_ubc = dict(ubc)
    for a, b, c in cut_faces:
        ab, bc, ca = m(a, b), m(b, c), m(c, a)
        for (p, q), r in [((a, b), ab), ((b, c), bc), ((c, a), ca)]:
            new_ubc[r] = 0.5*(ubc[p] + ubc[q])
        new_faces += [(a, ab, ca), (b, bc, ab), (c, ca, bc), (ab, bc, ca)]
    new_surf = []
    for a, b, c in surf_faces:
        ab, bc, ca = m(a, b), m(b, c), m(c, a)
        new_surf += [(a, ab, ca), (b, bc, ab), (c, ca, bc), (ab, bc, ca)]
    return new_nodes, new_tets, new_faces, new_ubc, new_surf


def solve_ball(nodes, tets, ubc):
    """K u = 0 inside the ball, u fixed on the cut boundary."""
    KE, V, edof, tets = precompute_3d_fast(nodes, tets, E, NU)
    nd = 3*len(nodes)
    iK = np.repeat(edof, 12, axis=1).ravel()
    jK = np.tile(edof, (1, 12)).ravel()
    K = coo_matrix((KE.ravel(), (iK, jK)), shape=(nd, nd)).tocsr()
    bn = np.array(sorted(ubc))
    fixed = (3*bn[:, None] + np.arange(3)).ravel()
    u = np.zeros(nd)
    u[fixed] = np.array([ubc[n] for n in bn]).ravel()
    free = np.setdiff1d(np.arange(nd), fixed)
    Kf = K[free][:, free]
    rhs = -K[free][:, fixed] @ u[fixed]
    ml = pyamg.smoothed_aggregation_solver(Kf, B=rigid_body_modes(nodes)[free], max_coarse=500)
    u[free] = ml.solve(rhs, tol=1e-11, accel="cg", maxiter=2000)
    return u, tets, V


def measures(nodes, tets, V, u, P, d_cut):
    vm_e = von_mises(nodes, tets, u, E, NU)
    vm_n = nodal_average(nodes, tets, V, vm_e)
    cen = nodes[tets].mean(axis=1)
    ok_n = d_cut(nodes) > B_GAP
    ok_e = d_cut(cen) > B_GAP
    # nodal field at the point: barycentric interpolation in the tet that contains P
    C = np.concatenate([np.ones((len(tets), 4, 1)), nodes[tets]], axis=2)
    near = np.argsort(np.linalg.norm(cen - P, axis=1))[:200]
    at_pt = np.nan
    for t in near:
        lam = np.linalg.solve(C[t].T, np.r_[1.0, P])
        if lam.min() > -1e-9:
            at_pt = lam @ vm_n[tets[t]]
            break
    ball = np.linalg.norm(cen - P, axis=1) < R_AVG
    avg = (vm_e[ball]*V[ball]).sum()/V[ball].sum() if ball.any() else np.nan
    return [vm_n[ok_n].max(), vm_e[ok_e].max(), at_pt, avg]


def richardson(s):
    s0, s1, s2 = s[-3:]
    d1, d2 = s0 - s1, s1 - s2
    if d2 == 0 or d1/d2 <= 0:
        return np.nan, np.nan            # not converging monotonically: no extrapolation
    p = np.log(d1/d2)/np.log(2)
    return p, s2 - (s1 - s2)/(2**p - 1)


def solve_ball_multi(nodes, tets, ubc):
    """K u = 0 in the ball for every load case at once; ubc[n] has shape (n_cases, 3)."""
    KE, V, edof, tets = precompute_3d_fast(nodes, tets, E, NU)
    nd = 3*len(nodes)
    iK = np.repeat(edof, 12, axis=1).ravel()
    jK = np.tile(edof, (1, 12)).ravel()
    K = coo_matrix((KE.ravel(), (iK, jK)), shape=(nd, nd)).tocsr()
    bn = np.array(sorted(ubc))
    nc = next(iter(ubc.values())).shape[0]
    fixed = (3*bn[:, None] + np.arange(3)).ravel()
    free = np.setdiff1d(np.arange(nd), fixed)
    Kf = K[free][:, free]
    Kfb = K[free][:, fixed]
    ml = pyamg.smoothed_aggregation_solver(Kf, B=rigid_body_modes(nodes)[free], max_coarse=500)
    U = np.zeros((nd, nc))
    for c in range(nc):
        U[fixed, c] = np.array([ubc[n][c] for n in bn]).ravel()
        U[free, c] = ml.solve(-Kfb @ U[fixed, c], tol=1e-11, accel="cg", maxiter=2000)
    return U, tets, V


def main(stl, R=6.0, nlev=3, field=None, watch=None):
    """Screen locations (top TOP_K per case on the 1 mm mesh, plus any WATCH points
    from earlier rounds), then at each location run the nested study for ALL load
    cases: a stress concentration is geometric, so a spot found in one case is
    checked in every case."""
    import json, os
    t0 = time.time()
    smooth = SmoothSurface(field) if field else None
    g = score(pv.read(stl), 1.0, "sub", write=False)
    nodes, tets, U, d_if = g["nodes"], g["tets"], g["U"], g["d_if"]
    cases = g["names"]
    nc = len(cases)
    cen = nodes[tets].mean(axis=1)
    kt_nodes = cKDTree(nodes)
    locs = []                                        # (node index, why)
    def add(n, why):
        if all(np.linalg.norm(nodes[n] - nodes[m]) > SEP for m, _ in locs):
            locs.append((n, why))
    for case in (cases if TOP_K > 0 else []):
        vm = np.where(d_if > 3.0, g["stress"][case], 0.0)
        picked = []
        for n in np.argsort(vm)[::-1]:
            if all(np.linalg.norm(nodes[n] - nodes[m]) > SEP for m in picked):
                picked.append(n)
            if len(picked) == TOP_K:
                break
        for r, n in enumerate(picked):
            add(n, f"{case} #{r + 1}")
    if watch:
        for w in json.load(open(watch)):
            add(int(kt_nodes.query(w["x"])[1]), f"watch {w['case']} #{w['rank']}")
    print(f"{len(locs)} locations to check ({TOP_K} per case on the 1 mm mesh"
          + (f" + watch list {os.path.basename(watch)}" if watch else "") + ")", flush=True)

    U3 = U.reshape(-1, 3, nc)                        # (node, xyz, case)
    records = []
    for li, (hot, why) in enumerate(locs):
        P = nodes[hot]
        inball = np.linalg.norm(cen - P, axis=1) < R
        faces = {}
        for t, ins in zip(tets, inball):
            for f in (t[[0, 1, 2]], t[[0, 1, 3]], t[[0, 2, 3]], t[[1, 2, 3]]):
                k = tuple(sorted(f))
                faces.setdefault(k, [0, 0])[0 if ins else 1] += 1
        cut = [k for k, (a, b) in faces.items() if a == 1 and b == 1]
        outer = [k for k, (a, b) in faces.items() if a == 1 and b == 0]
        # a ball that reaches a bolt seat or the pin bore: hold those faces at the
        # global displacements too (exactly zero on a fixed bolt seat), and keep
        # measuring only > 3 mm from them, as the design rule does
        iface = [k for k in outer if (d_if[list(k)] < 1e-9).all()]
        outer = [k for k in outer if not (d_if[list(k)] < 1e-9).all()]
        if iface:
            print(f"[{li}] {why}: ball reaches a bolt or pin; holding {len(iface)} "
                  f"interface faces at the global displacements", flush=True)
        keep = np.unique(tets[inball])
        remap = -np.ones(len(nodes), dtype=np.int64)
        remap[keep] = np.arange(len(keep))
        sn, st = nodes[keep], remap[tets[inball]]
        sf = [tuple(remap[list(f)]) for f in cut]
        sfi = [tuple(remap[list(f)]) for f in iface]
        so = [tuple(remap[list(f)]) for f in outer]
        ubc = {remap[n]: U3[n].T.copy() for f in cut + iface for n in f}   # (case, xyz)
        for n in keep[d_if[keep] < 1e-9]:            # loose bolt/pin nodes (RBE3-loaded)
            ubc[remap[n]] = U3[n].T.copy()
        Pp = P.copy()
        rows = np.zeros((nlev, nc, 4))
        for lev in range(nlev):
            if lev > 0:
                nf = len(sf)
                sn, st, both, ubc, so = red_refine(sn, st, sf + sfi, ubc, so)
                sf, sfi = both[:4*nf], both[4*nf:]
            cut_pts = cKDTree(sn[np.unique(np.array(sf))])
            if sfi:
                if_pts = cKDTree(sn[np.unique(np.array(sfi))])
                # "> B_GAP" then means > 2 mm from the cut AND > 3 mm from the interface
                d_cut = lambda X: np.minimum(cut_pts.query(X)[0],
                                             if_pts.query(X)[0] - (3.0 - B_GAP))
            else:
                d_cut = lambda X: cut_pts.query(X)[0]
            if smooth is not None:
                sn, moved = snap_surface(sn, st, so, set(ubc), smooth)
                if lev == 0:
                    g0 = smooth.grad(P[None])[0]
                    Pp = smooth.project(P[None])[0] + 0.01*g0/np.linalg.norm(g0)
            Uc, st, V = solve_ball_multi(sn, st, ubc)
            if lev == 0 and smooth is None:              # unrefined ball must reproduce
                ref = U3[keep].transpose(0, 1, 2).reshape(-1, nc)   # the global solution
                print(f"    level-0 check: max |u_ball - u_global| = "
                      f"{np.abs(Uc - ref).max():.2e} mm (max |u| {np.abs(ref).max():.2e})")
            for c in range(nc):
                rows[lev, c] = measures(sn, st, V, Uc[:, c], Pp, d_cut)
        line = []
        for c, case in enumerate(cases):
            lv = rows[:, c, 0]
            p_, s_ = richardson(lv) if nlev >= 3 else (np.nan, np.nan)
            design = max(lv[-1], s_) if np.isfinite(s_) else lv[-1]
            records.append(dict(case=case, rank=li, why=why, x=[float(v) for v in P],
                                levels=[float(v) for v in lv], p=float(p_),
                                sigma_star=float(s_), design=float(design)))
            line.append(f"{case} {lv[0]:4.0f}>{lv[-1]:4.0f} p {p_:5.2f} -> {design:4.0f}")
        print(f"[{li:2d}] {why:16s} at {np.round(P, 1)}:  " + "   ".join(line) + f"   ({time.time()-t0:.0f}s)",
              flush=True)

    with open(os.path.splitext(stl)[0] + "_spots.json", "w") as fh:
        json.dump(records, fh, indent=1)
    print(f"\n{len(records)} location-case checks saved to {os.path.splitext(stl)[0]}_spots.json")
    print("verified peak (p clamped to [0.5, 1], 25% safety factor):")
    from summarize_verification import main as summarize
    summarize([os.path.splitext(stl)[0] + "_spots.json"])
    print(f"\ndone ({time.time()-t0:.0f}s)")


if __name__ == "__main__":
    a = sys.argv
    main(a[1], float(a[2]) if len(a) > 2 else 6.0, int(a[3]) if len(a) > 3 else 3,
         a[4] if len(a) > 4 else None, __import__("os").environ.get("WATCH"))
