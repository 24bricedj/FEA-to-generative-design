"""
The finite-difference check again, now on a small 3D tet block.

    python check_stress_grad_3d.py

Before this runs, stress2d.StressMeasure must take M as an argument (the
3-edit change) and stress3d.M3 must be filled in. Nothing else is new: if
your 2D code is general, this passes with zero changes to JOBs 1-4.

The block: 30 x 10 x 10 mm cantilever, fixed at x = 0, pushed down at x = 30.
"""
import os
import sys
import numpy as np
import gmsh

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [os.path.join(HERE, "..", "phase8-ge-benchmark"),
                os.path.join(HERE, "..", "phase7-mesh-input")]
from fem_fast import precompute_3d_fast                           # noqa: E402
from fem3d import iso_D_3d                                        # noqa: E402
from density_filter import DensityFilter                          # noqa: E402
from fem2d_solve import SolverDirect                              # noqa: E402
from stress2d import StressMeasure, adjoint_term                  # noqa: E402
from stress3d import M3, tet_B                                    # noqa: E402

E, NU, PENAL = 70e3, 0.3, 3.0


def block_mesh(h=3.0):
    gmsh.initialize()
    gmsh.option.setNumber("General.Terminal", 0)
    gmsh.model.occ.addBox(0, 0, 0, 30, 10, 10)
    gmsh.model.occ.synchronize()
    gmsh.option.setNumber("Mesh.MeshSizeMax", h)
    gmsh.model.mesh.generate(3)
    tags, xyz, _ = gmsh.model.mesh.getNodes()
    _, _, en = gmsh.model.mesh.getElements(3)
    gmsh.finalize()
    idx = np.zeros(int(tags.max()) + 1, int)
    idx[tags.astype(int)] = np.arange(len(tags))
    return xyz.reshape(-1, 3), idx[en[0].astype(int)].reshape(-1, 4)


def main():
    if M3 is None:
        sys.exit("Fill in M3 in stress3d.py first.")
    nodes, tets = block_mesh()
    KE, V, edof, tets = precompute_3d_fast(nodes, tets, E, NU)
    ndof = 3*len(nodes)
    x, z = nodes[:, 0], nodes[:, 2]
    fixed = np.concatenate([3*np.where(x < 1e-6)[0] + k for k in range(3)])
    tip = np.where((x > 30 - 1e-6) & (z > 10 - 1e-6))[0]
    F = np.zeros(ndof)
    F[3*tip + 2] = -100.0/len(tip)

    sm = StressMeasure(tet_B(nodes, tets), iso_D_3d(E, NU), edof, ndof, M=M3)
    cent = nodes[tets].mean(axis=1)
    df = DensityFilter(cent, V, 6.0)
    solver = SolverDirect(KE, edof, ndof, fixed)
    rng = np.random.default_rng(0)
    rho = rng.uniform(0.3, 1.0, len(tets))
    print(f"{len(tets)} tets, {ndof} DOFs, element gradient has {edof.shape[1]} entries\n")

    def pn_of(r):
        rt = df.forward(r)
        solver.factor(rt, PENAL)
        return sm.evaluate(rt, solver.solve(F))[0]

    rho_t = df.forward(rho)
    solver.factor(rho_t, PENAL)
    u = solver.solve(F)
    pn, sig, vm, dpn_du, direct = sm.evaluate(rho_t, u)
    lam = solver.solve(dpn_du)
    dpn = df.backward(direct + adjoint_term(rho_t, PENAL, KE, edof, u, lam))
    print(f"sig_PN = {pn:.3f} MPa, max element sig = {sig.max():.3f} MPa  (max/PN = {sig.max()/pn:.3f})\n")

    # von Mises itself: compare your M3 against the textbook formula
    s = np.einsum('kl,elj,ej->ek', iso_D_3d(E, NU), tet_B(nodes, tets), u[edof])
    vm_book = np.sqrt(0.5*((s[:, 0]-s[:, 1])**2 + (s[:, 1]-s[:, 2])**2 + (s[:, 2]-s[:, 0])**2)
                      + 3*(s[:, 3]**2 + s[:, 4]**2 + s[:, 5]**2))
    err0 = np.abs(vm - vm_book).max()/vm_book.max()
    print(f"check 0: your M3 vs the von Mises formula     max rel diff {err0:.1e}")

    free = np.setdiff1d(np.arange(ndof), fixed)
    worst1 = 0.0
    for i in free[np.argsort(-np.abs(dpn_du[free]))[:4]]:
        h = 1e-6*np.abs(u).max()
        up, um = u.copy(), u.copy()
        up[i] += h
        um[i] -= h
        fd = (sm.evaluate(rho_t, up)[0] - sm.evaluate(rho_t, um)[0])/(2*h)
        worst1 = max(worst1, abs(fd - dpn_du[i])/abs(fd))
    print(f"check 1: d sig_PN/du  (4 DOFs)               worst rel err {worst1:.1e}")

    worst2 = 0.0
    for j in np.concatenate([np.argsort(-np.abs(dpn))[:3], rng.choice(len(tets), 3, replace=False)]):
        rp, rm = rho.copy(), rho.copy()
        rp[j] += 1e-5
        rm[j] -= 1e-5
        fd = (pn_of(rp) - pn_of(rm))/2e-5
        # tiny gradients are swamped by round-off, so judge each error against
        # at least 0.1% of the largest gradient
        worst2 = max(worst2, abs(fd - dpn[j])/max(abs(fd), 1e-3*np.abs(dpn).max()))
    print(f"check 2: d sig_PN/d rho (6 elements, full chain) worst rel err {worst2:.1e}")

    ok = err0 < 1e-8 and worst1 < 1e-4 and worst2 < 1e-4
    print(f"\n{'PASS' if ok else 'FAIL'}" + ("" if ok else
          "  -- check 0 failing means M3; 1 or 2 failing means the M argument isn't being used"))


if __name__ == "__main__":
    main()