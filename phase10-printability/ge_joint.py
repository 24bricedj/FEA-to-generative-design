"""
Phase 10b: the GE bracket with protected bolt joints.

Same problem as ge_heaviside.py (min mass s.t. peak von Mises, Heaviside beta 8),
plus two joint rules, because the 233 g design put its peak stress right at the
3 mm line next to a bolt -- the classic fatigue-crack spot:

  A1  keep ring    every element within R_KEEP mm of a bolt node is solid
                   (rho = 1, "non-design space" around fasteners). That is the
                   zone the stress rule never looked at, so the optimizer can't
                   thin what it can't see.
  A2  joint limit  between R_KEEP and R_JOINT mm from a bolt, the allowable is
                   SIG_JOINT instead of SIG_LIM. The optimizer decides how much
                   material that costs.

How A2 enters the math. Divide each element's stress by its own allowable and
ask for max(sigma_e / allow_e) <= 1. Multiplying through by SIG_LIM, that is
the old constraint on a weighted stress  w_e * sigma_e  with
    w_e = SIG_LIM / allow_e        (1 far from the bolts, 706/SIG_JOINT near them)
Two stress sets (far, joint) x four load cases = 8 p-norms; scaled ones are
w * pn, and one more p-norm over all 8 combines them (same as "option b" over
the cases). w is a constant, so d(w*pn)/d rho = w * d pn/d rho.

    python ge_joint.py           # warm start from ge_hv_ckpt.npz (the 233 g design)
    python ge_joint.py check     # directional finite-difference check, then stop

Env: SIG_JOINT (default 600), R_KEEP (3), R_JOINT (10).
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
from fem3d import iso_D_3d                                        # noqa: E402
from validate_566 import rbe3_force, rbe3_moment_z, LBF, INCH, E, NU   # noqa: E402
from pde_density_filter import PDEDensityFilter                   # noqa: E402
from stress2d import StressMeasure, adjoint_term                  # noqa: E402
from stress3d import M3, tet_B                                    # noqa: E402
from mma_constrained import MMAConstrained                        # noqa: E402
from scipy.spatial import cKDTree                                 # noqa: E402
from heaviside import Projection                                  # noqa: E402
from ge_heaviside import AdjointSolver                            # noqa: E402

SIG_LIM = 706.0
SIG_JOINT = float(os.environ.get("SIG_JOINT", 600))
R_KEEP = float(os.environ.get("R_KEEP", 3.0))
R_JOINT = float(os.environ.get("R_JOINT", 10.0))
WINNER_VOLUME = 77102.1
PENAL, Q, P_NORM, RMIN = 3.0, 0.5, 8.0, 7.5
MOVE, NIT, BETA = 0.05, 150, 8.0
WARM = os.environ.get("WARM", os.path.join(HERE, "ge_hv_ckpt.npz"))
KAPPA = os.environ.get("KAPPA")     # optional per-element coarse->fine correction (compute_kappa.py)
MIN_IT = int(os.environ.get("MIN_IT", 30))
TAG = os.environ.get("TAG", f"ge_joint{int(SIG_JOINT)}")


class KappaStressMeasure(StressMeasure):
    """StressMeasure with an optional per-load-case correction kappa_e:
    s_e -> kappa_e * s_e. Then vm and the relaxed stress scale by kappa_e, and
    d vm/d u = kappa_e^2 (DB)^T M (DB u) / vm, so the adjoint load picks up the
    same factor through s. kappa is a constant: no other change to the gradient."""
    kappa = None

    def evaluate(self, rho, u, case=0):
        if self.kappa is None:
            return super().evaluate(rho, u)
        k = self.kappa[case]
        q, P = self.q, self.P
        ue = u[self.edof]
        s = k[:, None]*np.einsum('eik,ek->ei', self.DB, ue)
        vm = np.sqrt(np.einsum('ei,ij,ej->e', s, self.M, s) + 1e-12)
        sig = rho**q*vm
        pn = np.sum(sig**P)**(1/P)
        w = (sig/pn)**(P - 1)
        DMs = k[:, None]*np.einsum('eik,ij,ej->ek', self.DB, self.M, s)
        g = DMs*(w*rho**q/vm)[:, None]
        dpn_du = np.zeros(self.ndof)
        np.add.at(dpn_du, self.edof, g)
        direct = w*q*rho**(q - 1)*vm
        return pn, sig, vm, dpn_du, direct


def setup(fname=os.path.join(GE, "ge_envelope_ref1.msh")):
    nodes, tets, sets, faces = read_mesh_3d(fname)
    keep0 = read_element_sets(fname)["keep"]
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

    cen = nodes[tets].mean(axis=1)
    d_b = cKDTree(nodes[bolt]).query(cen)[0]
    d_p = cKDTree(nodes[pin]).query(cen)[0]
    is_keep = np.zeros(ne, bool)
    is_keep[keep0] = True
    ring = ~is_keep & (d_b <= R_KEEP)                          # A1: new solid ring
    is_keep |= ring
    free = ~is_keep & (d_p > 3.0)
    S_far = np.where(free & (d_b > R_JOINT))[0]
    S_joint = np.where(free & (d_b > R_KEEP) & (d_b <= R_JOINT))[0]
    B, D = tet_B(nodes, tets), iso_D_3d(E, NU)
    kappa_case = None
    if KAPPA:                          # sigma_e -> kappa_e * sigma_e
        kappa = np.load(KAPPA, allow_pickle=False)
        if kappa.ndim == 1:            # one factor for all cases: scale the stress matrix
            B = B*kappa[:, None, None]
            print(f"stress correction from {os.path.basename(KAPPA)}: kappa > 1 on "
                  f"{(kappa > 1).sum()} elements, max {kappa.max():.2f}", flush=True)
        else:                          # one factor per load case (rows = cases)
            kappa_case = kappa
            print(f"per-case stress correction from {os.path.basename(KAPPA)}: kappa > 1 on "
                  + ", ".join(f"{(k > 1).sum()}" for k in kappa) + f" elements; max {kappa.max():.2f}",
                  flush=True)
    groups = [  # (name, element set, stress measure, weight = SIG_LIM / allowable)
        ("far", S_far, KappaStressMeasure(B[S_far], D, edof[S_far], ndof, q=Q, P=P_NORM, M=M3), 1.0),
        ("joint", S_joint, KappaStressMeasure(B[S_joint], D, edof[S_joint], ndof, q=Q, P=P_NORM, M=M3),
         SIG_LIM/SIG_JOINT),
    ]
    if kappa_case is not None:
        for _, S, sm, _ in groups:
            sm.kappa = [k[S] for k in kappa_case]
    solver = AdjointSolver(KE, edof, ndof, fixed, nodes)
    filt = PDEDensityFilter(nodes, tets, V, RMIN)
    print(f"{ne} tets; keep ring adds {ring.sum()} tets ({(V*ring).sum():.0f} mm^3 = "
          f"{(V*ring).sum()*4.47e-3:.1f} g max); stress sets: far {len(S_far)}, "
          f"joint {len(S_joint)} at {SIG_JOINT:.0f} MPa (w = {SIG_LIM/SIG_JOINT:.3f})", flush=True)
    return dict(nodes=nodes, tets=tets, KE=KE, V=V, edof=edof, ne=ne, names=names, Fs=Fs,
                is_keep=is_keep, groups=groups, solver=solver, filt=filt)


def stress_pnorm(m, rho, proj):
    """Weighted p-norm over (2 sets x 4 cases) and its gradient w.r.t. rho."""
    rt = m["filt"].forward(rho)
    rb = proj.forward(rt)
    U = m["solver"].solve(rb, PENAL, m["Fs"])
    nc = len(m["names"])
    terms = []                                                  # (group, case, eval result)
    for gname, S, sm, w in m["groups"]:
        for i in range(nc):
            terms.append((S, w, i, sm.evaluate(np.maximum(rb[S], 1e-6), U[:, i], case=i)))
    pn_k = np.array([w*r[0] for S, w, i, r in terms])           # scaled p-norms
    pn = np.sum(pn_k**P_NORM)**(1/P_NORM)
    wk = (pn_k/pn)**(P_NORM - 1)                                # d pn / d pn_k

    R = np.zeros((3*len(m["nodes"]), nc))
    dpn_b = np.zeros(m["ne"])
    for k, (S, w, i, r) in enumerate(terms):
        R[:, i] += wk[k]*w*r[3]                                 # adjoint RHS: linear, so sum per case
        dpn_b[S] += wk[k]*w*r[4]                                # direct (rho^q) part
    Lam = m["solver"].solve_adjoint(R)
    for i in range(nc):
        dpn_b += adjoint_term(rb, PENAL, m["KE"], m["edof"], U[:, i], Lam[:, i])
    dpn = m["filt"].backward(proj.backward(rt, dpn_b))

    # effective (weighted) peak per case, and the raw joint peak per case
    eff = np.zeros(nc)
    joint_raw = np.zeros(nc)
    for S, w, i, r in terms:
        eff[i] = max(eff[i], w*r[1].max())
        if w != 1.0:
            joint_raw[i] = r[1].max()
    return pn, dpn, eff, joint_raw, rt, rb


def fd_check(m, rho, proj):
    rng = np.random.default_rng(3)
    d = rng.standard_normal(m["ne"])
    d[m["is_keep"]] = 0
    m["solver"].tol = 1e-12        # FD differences are tiny: CG noise at 1e-8 would swamp them
    pn, dpn, *_ = stress_pnorm(m, rho, proj)
    ad = dpn @ d
    for h in [1e-3, 1e-4]:
        fp = stress_pnorm(m, rho + h*d, proj)[0]
        fm = stress_pnorm(m, rho - h*d, proj)[0]
        fd = (fp - fm)/(2*h)
        err = abs(fd - ad)/abs(fd)
        print(f"h {h:.0e}: directional FD {fd:.6e}  adjoint {ad:.6e}  rel err {err:.1e}  "
              f"{'PASS' if err < 1e-4 else 'FAIL'}", flush=True)


def main():
    t0 = time.time()
    m = setup()
    ne, V, is_keep = m["ne"], m["V"], m["is_keep"]
    if WARM.endswith(".npy"):
        rho = np.load(WARM, allow_pickle=False)
    elif os.path.exists(WARM):
        rho = np.load(WARM)["rho"]
    else:                                     # the 233 g design's densities (sent Dec 13)
        rho = np.load(os.path.join(HERE, "ge_hv_rho.npy"))
    assert len(rho) == ne, f"warm start has {len(rho)} densities but the mesh has {ne} tets"
    rho[is_keep] = 1.0
    proj = Projection(beta=BETA)
    slope = BETA/(np.tanh(BETA*proj.eta) + np.tanh(BETA*(1 - proj.eta)))
    if len(sys.argv) > 1 and sys.argv[1] == "check":
        fd_check(m, rho, proj)
        return

    opt = MMAConstrained(ne, move=MOVE/max(1.0, slope))
    keep_idx = np.where(is_keep)[0]
    ck, it0 = 1.0, 0
    ckpt = TAG + "_ckpt.npz"
    if os.path.exists(ckpt):
        c = np.load(ckpt)
        rho, ck, it0 = c["rho"], float(c["ck"]), int(c["it"]) + 1
        if c["x2"].size > 1:
            opt.x1, opt.x2, opt.L, opt.U = c["x1"], c["x2"], c["L"], c["U"]
        print(f"resumed at it={it0}", flush=True)
    for it in range(it0, NIT):
        pn, dpn, eff, joint_raw, rt, rb = stress_pnorm(m, rho, proj)
        dv = m["filt"].backward(proj.backward(rt, V))/V.sum()
        ck_new = eff.max()/pn
        ck = ck_new if it == 0 else 0.5*ck + 0.5*ck_new
        f1 = ck*pn/SIG_LIM - 1
        df1 = ck*dpn/SIG_LIM
        rho_new = opt.update_c(rho, dv, f1, df1, keep=keep_idx)
        change = np.abs(proj.forward(m["filt"].forward(rho_new)) - rb).max()
        rho = rho_new
        vol = (rb*V).sum()
        gray = ((rb > 0.1) & (rb < 0.9)) @ V/V.sum()
        print(f"it {it:3d}  gray {gray:.3f}  vol {vol:7.0f} mm^3 ({vol*4.47e-3:4.0f} g)  eff peaks "
              + " ".join(f"{n}={p:4.0f}" for n, p in zip(m["names"], eff))
              + "  joint raw " + " ".join(f"{p:4.0f}" for p in joint_raw)
              + f"  ck={ck:.2f} change={change:.3f}  ({time.time()-t0:.0f}s)", flush=True)
        if it % 5 == 0:
            none = np.zeros(1)
            has = opt.x2 is not None
            np.savez(ckpt, rho=rho, ck=ck, it=it,
                     x1=opt.x1 if has else none, x2=opt.x2 if has else none,
                     L=opt.L if has else none, U=opt.U if has else none)
        if it - it0 >= MIN_IT and change < 0.01 and eff.max() < 1.02*SIG_LIM:
            print(f"converged at it={it}")
            break

    rb = proj.forward(m["filt"].forward(rho))
    np.save(TAG + "_rho.npy", rho)
    meshio.write(TAG + "_result.vtu", meshio.Mesh(m["nodes"], [("tetra", m["tets"])],
                 cell_data={"rho": [rb], "keep": [is_keep.astype(float)]}))
    vol = (rb*V).sum()
    print(f"\nfinal volume {vol:.0f} mm^3 = {vol*4.47e-3:.0f} g   (winner 345 g)   saved {TAG}_result.vtu")


if __name__ == "__main__":
    main()
