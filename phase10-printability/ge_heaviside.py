"""
Phase 10: the GE bracket WITH Heaviside projection (crisp 0/1 design).

    chain     rho -> PDE filter -> rho_t -> Projection -> rho_b -> FEA, stress, mass
    backward  d/d rho = filt.backward( proj.backward(rho_t, d/d rho_b) )

Warm-started from the Phase 9 ref2 design (387 g, gray edges), then beta
continuation 1 -> 2 -> 4 -> 8. MMA history is reset at every beta jump and the
move limit is divided by the projection's max slope, so the PHYSICAL density
moves at most MOVE per iteration (without this the 2D L-bracket collapsed at beta 8).
Mesh, supports, loads, stress set (3 mm from bolts and pin) and SIG_LIM are
identical to ref2, so the only change is the projection.

Original Phase 9 header follows.

The GE bracket the way GE posed it:

    minimize   mass
    subject to peak von Mises <= SIG_LIM   in all four load cases

    python optimize_ge_stress.py          (needs ../phase8-ge-benchmark/ge_envelope.msh)

Everything here is a piece you built and verified:
  loads + supports       rbe3_force / rbe3_moment_z, bolts fixed   (Phase 8, validated vs OptiStruct)
  FEA                    tets + multigrid solver                   (Phase 7)
  stress + gradient      StressMeasure with M3, adjoint_term       (Phase 9, FD-checked in 3D)
  optimizer              MMAConstrained                            (Phase 9)
  filter                 PDE filter, now as a density filter       (Phase 7 -> 9)

Stress is measured only on DESIGN elements more than EXCLUDE mm from any
bolt or pin node. Fully fixed bolt seats and a pin load shared out as nodal
forces are both idealizations that make artificial peaks right at the
interface. On the solid envelope, design elements within 3 mm of the pin
nodes read up to 1,188 MPa; beyond 5 mm the real body stress is 160-330 MPa.
A constraint on an artifact can never be satisfied, so those elements are
left out -- the same rule used when scoring the winner.
"""
import os
import sys
import time
import numpy as np
import meshio

HERE = os.path.dirname(os.path.abspath(__file__))
GE = os.path.join(HERE, "..", "phase8-ge-benchmark")
P9 = os.path.join(HERE, "..", "phase9-mma")
sys.path[:0] = [GE, P9, os.path.join(HERE, "..", "phase7-mesh-input")]
from fem_fast import precompute_3d_fast                           # noqa: E402
from mesh_io import read_mesh_3d, read_element_sets               # noqa: E402
from fast_solve import FastSolver, _cg                            # noqa: E402
from fem3d import iso_D_3d                                        # noqa: E402
from validate_566 import rbe3_force, rbe3_moment_z, LBF, INCH, E, NU   # noqa: E402
from pde_density_filter import PDEDensityFilter                   # noqa: E402
from stress2d import StressMeasure, adjoint_term                  # noqa: E402
from stress3d import M3, tet_B                                    # noqa: E402
from mma_constrained import MMAConstrained                        # noqa: E402
from scipy.spatial import cKDTree                                 # noqa: E402
from heaviside import Projection                                  # noqa: E402

YIELD = 903.0                  # MPa, Ti-6Al-4V
SIG_LIM = 706.0
WINNER_VOLUME = 77102.1        # mm^3 (345 g)
PENAL, Q, P_NORM, RMIN = 3.0, 0.5, 8.0, 7.5
MOVE, NIT = 0.05, 300
BETA_MAX, BETA_FIRST, BETA_EVERY = 8, 15, 25    # beta 1 for 15 its, then double every 25 (16 oscillates in 2D)
WARM = os.path.join(P9, "ge_ref2_ckpt.npz")   # start from the Phase 9 ref2 design
EXCLUDE = 5.0                  # mm from bolt / pin nodes


class AdjointSolver(FastSolver):
    """FastSolver that keeps this iteration's K and multigrid hierarchy, so
    the adjoint solves reuse them (same K, new right-hand sides)."""

    def solve(self, rho, penal, F):
        import pyamg
        from scipy.sparse import coo_matrix
        sK = (self.KE*(rho**penal)[:, None, None]).ravel()
        K = coo_matrix((sK, (self.iK, self.jK)), shape=(self.ndof, self.ndof)).tocsr()
        self.Kf = K[self.free][:, self.free]
        ml = pyamg.smoothed_aggregation_solver(self.Kf, B=self.B, max_coarse=500,
                                               coarse_solver="splu")
        self.Mp = ml.aspreconditioner(cycle="V")
        U, self.U_prev = self._cg_all(F, self.U_prev)
        return U

    def solve_adjoint(self, R):
        L, self.L_prev = self._cg_all(R, getattr(self, "L_prev", None))
        return L

    def _cg_all(self, F, X0):
        U = np.zeros_like(F)
        self.iters = []
        for i in range(F.shape[1]):
            x0 = None if X0 is None else X0[self.free, i]
            x, info, nit = _cg(self.Kf, F[self.free, i], x0, self.Mp, self.tol, self.maxiter)
            U[self.free, i] = x
            self.iters.append(nit)
        return U, U.copy()


def main(fname=os.path.join(GE, "ge_envelope_ref1.msh")):
    t0 = time.time()
    nodes, tets, sets, faces = read_mesh_3d(fname)
    keep = read_element_sets(fname)["keep"]
    KE, V, edof, tets = precompute_3d_fast(nodes, tets, E, NU)
    ndof, ne = 3*len(nodes), len(tets)
    bolt, pin = sets["bolt"], sets["pin"]
    fixed = np.concatenate([3*bolt, 3*bolt + 1, 3*bolt + 2])
    th = np.radians(42)
    cases = {
        "ver": rbe3_force(nodes, pin, ndof, (0, 0, 8000*LBF)),
        "hor": rbe3_force(nodes, pin, ndof, (0, -8500*LBF, 0)),
        "dia": rbe3_force(nodes, pin, ndof, (0, -9500*LBF*np.sin(th), 9500*LBF*np.cos(th))),
        "tor": rbe3_moment_z(nodes, pin, ndof, 5000*LBF*INCH),
    }
    names = list(cases)
    Fs = np.column_stack([cases[n] for n in names])

    is_keep = np.zeros(ne, bool)
    is_keep[keep] = True
    cen = nodes[tets].mean(axis=1)
    d_b = cKDTree(nodes[bolt]).query(cen)[0]
    d_p = cKDTree(nodes[pin]).query(cen)[0]
    S = np.where(~is_keep & (d_b > 3.0) & (d_p > 3.0))[0]
    sm = StressMeasure(tet_B(nodes, tets)[S], iso_D_3d(E, NU), edof[S], ndof, q=Q, P=P_NORM, M=M3)
    solver = AdjointSolver(KE, edof, ndof, fixed, nodes)
    filt = PDEDensityFilter(nodes, tets, V, RMIN)
    x, g = np.random.default_rng(1).random((2, ne))
    dot = abs(filt.forward(x) @ g - x @ filt.backward(g))/abs(x @ filt.backward(g))
    print(f"{ne} tets ({len(S)} stress-measured), envelope {V.sum():.0f} mm^3; "
          f"filter dot-product test {dot:.1e}  ({time.time()-t0:.0f}s)")

    if os.path.exists(WARM):                                      # warm start: Phase 9 ref2 design
        rho = np.load(WARM)["rho"]
        print(f"warm start from {os.path.basename(WARM)}", flush=True)
    else:                                                         # no ref2 run on this machine
        rho = np.ones(ne)
        print("no ref2 checkpoint found: starting from the full envelope", flush=True)
    proj = Projection(beta=1.0)
    opt = MMAConstrained(ne, move=MOVE)
    ck = 1.0
    it0, it_beta = 0, 0
    if os.path.exists("ge_hv_ckpt.npz"):                          # resume after a kill
        c = np.load("ge_hv_ckpt.npz")
        rho, ck, it0 = c["rho"], float(c["ck"]), int(c["it"]) + 1
        proj.beta, it_beta = float(c["beta"]), int(c["it_beta"]) + 1
        slope = proj.beta/(np.tanh(proj.beta*proj.eta) + np.tanh(proj.beta*(1 - proj.eta)))
        opt = MMAConstrained(ne, move=MOVE/max(1.0, slope))
        if c["x2"].size > 1:
            opt.x1, opt.x2, opt.L, opt.U = c["x1"], c["x2"], c["L"], c["U"]
        print(f"resumed from checkpoint at it={it0}, beta={proj.beta:.0f}", flush=True)
    for it in range(it0, NIT):
        rt = filt.forward(rho)
        rb = proj.forward(rt)
        U = solver.solve(rb, PENAL, Fs)

        # per-case p-norms, then ONE p-norm over the cases (option b)
        res = [sm.evaluate(np.maximum(rb[S], 1e-6), U[:, i]) for i in range(len(names))]
        pn_i = np.array([r[0] for r in res])
        pn = np.sum(pn_i**P_NORM)**(1/P_NORM)

        wc = (pn_i/pn)**(P_NORM - 1)

        # each case's adjoint right-hand side, scaled by its case weight
        R = np.column_stack([wc[i]*res[i][3] for i in range(len(names))])
        Lam = solver.solve_adjoint(R)
        dpn_t = np.zeros(ne)
        for i in range(len(names)):
            dpn_t[S] += wc[i]*res[i][4]                                 # direct (rho^q) part
            dpn_t += adjoint_term(rb, PENAL, KE, edof, U[:, i], Lam[:, i])
        dpn = filt.backward(proj.backward(rt, dpn_t))
        dv = filt.backward(proj.backward(rt, V))/V.sum()    # volume of rho_b, through the chain

        peaks = np.array([r[1].max() for r in res])                  # max relaxed stress per case
        ck_new = peaks.max()/pn
        ck = ck_new if it == 0 else 0.5*ck + 0.5*ck_new
        f1 = ck*pn/SIG_LIM - 1
        df1 = ck*dpn/SIG_LIM

        rho_new = opt.update_c(rho, dv, f1, df1, keep=keep)
        change = np.abs(proj.forward(filt.forward(rho_new)) - rb).max()
        rho = rho_new
        it_beta += 1
        vol = (rb*V).sum()
        gray = ((rb > 0.1) & (rb < 0.9)) @ V/V.sum()
        print(f"it {it:3d}  b={proj.beta:2.0f}  gray {gray:.3f}  vol {vol:7.0f} mm^3 ({vol*4.47e-3:4.0f} g)  peaks "
              + " ".join(f"{n}={p:4.0f}" for n, p in zip(names, peaks))
              + f"  ck={ck:.2f} change={change:.3f}  CG={solver.iters}  ({time.time()-t0:.0f}s)",
              flush=True)
        at_top = proj.beta >= BETA_MAX
        if not at_top and it_beta >= (BETA_FIRST if proj.beta == 1 else BETA_EVERY):
            proj.beta *= 2
            slope = proj.beta/(np.tanh(proj.beta*proj.eta) + np.tanh(proj.beta*(1 - proj.eta)))
            opt = MMAConstrained(ne, move=MOVE/max(1.0, slope))   # new curve: reset asymptotes, scaled step
            it_beta = 0
            print(f"-> beta = {proj.beta:.0f}", flush=True)
        if it % 5 == 0:
            none = np.zeros(1)
            np.savez("ge_hv_ckpt.npz", rho=rho, ck=ck, it=it, beta=proj.beta, it_beta=it_beta,
                     x1=opt.x1 if opt.x2 is not None else none, x2=opt.x2 if opt.x2 is not None else none,
                     L=opt.L if opt.x2 is not None else none, U=opt.U if opt.x2 is not None else none)
        if at_top and it_beta >= 30 and change < 0.01 and peaks.max() < 1.02*SIG_LIM:
            print(f"converged at it={it}")
            break

    rb = proj.forward(filt.forward(rho))
    np.save("ge_hv_rho.npy", rho)
    meshio.write("ge_hv_result.vtu", meshio.Mesh(nodes, [("tetra", tets)],
                 cell_data={"rho": [rb], "keep": [is_keep.astype(float)]}))
    vol = (rb*V).sum()
    print(f"\nfinal volume {vol:.0f} mm^3 = {vol*4.47e-3:.0f} g   "
          f"(winner {WINNER_VOLUME:.0f} mm^3 = 345 g)   saved ge_hv_result.vtu")


if __name__ == "__main__":
    main()