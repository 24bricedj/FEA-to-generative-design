"""
Phase 10, step 1: stress-constrained L-bracket WITH Heaviside projection.

    cd ../phase9-mma && python mesh_lbracket.py 1.0      (if lbracket.msh is missing)
    python optimize_stress_heaviside.py                   (runs both designs, ~5-10 min)
    python optimize_stress_heaviside.py check             (finite-difference check of the chain only)

The question this answers: does the part the optimizer MEASURES match the part
you would PRINT?

    design A0  Phase 9 chain        rho -> filter -> rho_t -> physics
    design A1  Phase 10 chain       rho -> filter -> rho_t -> project -> rho_b -> physics

Both are then thresholded at 0.5 (solid or void, nothing in between: what a
printer makes) and re-analyzed. The honest number is the thresholded one.

Backward pass for A1 (read it right to left, like the chain):
    d f/d rho = filt.backward( proj.backward(rho_t, d f/d rho_b) )

beta continuation: start at 1 (projection does almost nothing), double every
BETA_EVERY iterations up to BETA_MAX. Each jump changes the problem, so the
MMA history is reset (old asymptotes were built for a different curve).

Move limit: MMA limits the step in rho, but the projection multiplies every
step by its slope (max slope = beta/(2 tanh(beta/2)) ~ beta/2 at eta = 0.5).
Left alone, beta = 8 turns a 0.05 step in rho into a 0.2 step in rho_b, the
stress approximation overshoots, a member is cut and the design collapses
(first run: vol 0.009, peak 1e9 MPa). So the move limit is divided by the
max slope: the PHYSICAL density moves at most MOVE per iteration at any beta.
"""
import os
import sys
import time
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.tri as mtri

HERE = os.path.dirname(os.path.abspath(__file__))
P9 = os.path.join(HERE, "..", "phase9-mma")
sys.path.insert(0, P9)
sys.path.insert(0, os.path.join(HERE, "..", "phase7-mesh-input"))
from mesh_io import read_mesh                                     # noqa: E402
from fem_mesh import precompute                                   # noqa: E402
from density_filter import DensityFilter                          # noqa: E402
from fem2d_solve import Solver2D                                  # noqa: E402
from stress2d import StressMeasure, adjoint_term, cst_B, plane_stress_D   # noqa: E402
from mma_constrained import MMAConstrained                        # noqa: E402
from heaviside import Projection                                  # noqa: E402

E, NU, PENAL = 70e3, 0.3, 3.0
LOAD, SIG_LIM, RMIN = 200.0, 200.0, 3.0
BETA_MAX = int(os.environ.get("BETA_MAX", 8))    # 16 oscillates on stress (tested: see README notes)
BETA_EVERY = 40
MOVE = 0.05
MOVE_TOP = float(os.environ.get("MOVE_TOP", 0.05))   # physical step allowed once beta = BETA_MAX
CK_FREEZE = os.environ.get("CK_FREEZE", "0") == "1"   # hold ck fixed at the top beta
RHO_FLOOR = 1e-6          # keeps rho^(q-1) finite in the stress slope where rho_b -> 0


def setup(fname):
    nodes, tris, sets = read_mesh(fname)
    KE, V, edof, cent = precompute(nodes, tris, E, NU)
    ndof = 2*len(nodes)
    fixed = np.concatenate([2*sets["fixed"], 2*sets["fixed"] + 1])
    F = np.zeros(ndof)
    F[2*sets["load"] + 1] = -LOAD/len(sets["load"])
    keep = np.where((cent[:, 0] > 95) & (cent[:, 1] > 30))[0]
    return dict(nodes=nodes, tris=tris, KE=KE, V=V, edof=edof, cent=cent, ndof=ndof,
                fixed=fixed, F=F, keep=keep,
                df=DensityFilter(cent, V, RMIN),
                solver=Solver2D(KE, edof, ndof, fixed),
                sm=StressMeasure(cst_B(nodes, tris), plane_stress_D(E, NU), edof, ndof))


def physics(m, rp):
    """FEA + p-norm stress on the PHYSICAL densities rp, and d(p-norm)/d rp."""
    rp = np.maximum(rp, RHO_FLOOR)
    m["solver"].factor(rp, PENAL)
    u = m["solver"].solve(m["F"])
    pn, sig, vm, dpn_du, direct = m["sm"].evaluate(rp, u)
    lam = m["solver"].solve(dpn_du)
    dpn = direct + adjoint_term(rp, PENAL, m["KE"], m["edof"], u, lam)
    return u, m["F"] @ u, pn, sig, vm, dpn


def chain(m, rho, proj):
    """rho -> rho_t -> (rho_b) -> physics; returns everything plus the
    p-norm gradient carried all the way back to rho."""
    rt = m["df"].forward(rho)
    rp = proj.forward(rt) if proj else rt
    u, c, pn, sig, vm, dpn_p = physics(m, rp)
    g = proj.backward(rt, dpn_p) if proj else dpn_p
    return rt, rp, c, pn, sig, vm, m["df"].backward(g)


def max_slope(proj):
    b, n = proj.beta, proj.eta
    return b/(np.tanh(b*n) + np.tanh(b*(1 - n)))      # grad at rho_t = eta


def stress_design(m, use_proj, nit=600):
    V, keep, df = m["V"], m["keep"], m["df"]
    n = len(V)
    rho = np.ones(n)
    proj = Projection(beta=1.0) if use_proj else None
    opt = MMAConstrained(n, move=MOVE)
    ck, t0, it_beta = 1.0, time.time(), 0
    tag = "A1 (projected)" if use_proj else "A0 (filter only)"
    for it in range(nit):
        rt, rp, c, pn, sig, vm, dpn = chain(m, rho, proj)
        ck_new = sig.max()/pn
        frozen = CK_FREEZE and proj is not None and proj.beta >= BETA_MAX
        if not frozen:
            ck = ck_new if it == 0 else 0.5*ck + 0.5*ck_new
        f1, df1 = ck*pn/SIG_LIM - 1, ck*dpn/SIG_LIM
        # objective = volume of the PHYSICAL field, so its gradient goes through the chain too
        f0 = (rp*V).sum()/V.sum()
        dv = df.backward(proj.backward(rt, V) if proj else V)/V.sum()
        rho_new = opt.update_c(rho, dv, f1, df1, keep=keep)
        rp_new = proj.forward(df.forward(rho_new)) if proj else df.forward(rho_new)
        change = np.abs(rp_new - rp).max()
        rho = rho_new
        it_beta += 1
        gray = ((rp > 0.1) & (rp < 0.9)) @ V/V.sum()
        if it % 20 == 0:
            b = f"beta={proj.beta:4.0f}  " if proj else ""
            print(f"  {tag} it {it:3d}  {b}vol={f0:.3f}  gray={gray:.3f}  "
                  f"max sig={sig.max():6.1f}  change={change:.3f}  ({time.time()-t0:.0f}s)")
        at_top = (not proj) or proj.beta >= BETA_MAX
        if proj and not at_top and it_beta >= BETA_EVERY:
            proj.beta *= 2
            mv = MOVE_TOP if proj.beta >= BETA_MAX else MOVE
            opt = MMAConstrained(n, move=mv/max(1.0, max_slope(proj)))   # reset + scaled step
            it_beta = 0
            print(f"  -> beta = {proj.beta:.0f}")
        if at_top and it_beta >= 50 and change < 0.01 and sig.max() < 1.02*SIG_LIM:
            break
    rt, rp, *_ = chain(m, rho, proj)
    print(f"{tag}: vol {(rp*V).sum()/V.sum():.3f} after {it+1} iterations\n")
    return rp


def threshold_check(m, rp):
    """What a printer makes: solid where rp > 0.5, void elsewhere. Re-analyze."""
    solid = rp > 0.5
    rb = np.where(solid, 1.0, 0.0)
    u, c, pn, sig, vm, _ = physics(m, rb)
    away = solid.copy()
    away[m["keep"]] = False          # skip the load pad (point-load spike)
    return dict(vol=(rb*m["V"]).sum()/m["V"].sum(), c=c,
                peak=vm[solid].max(), peak_away=vm[away].max(), vm=np.where(solid, vm, np.nan))


def fd_check(m):
    """Directional derivative test of the projected p-norm at a random design.
    Single-element FD is round-off limited (slopes ~1e-3 on a p-norm ~100), so
    perturb ALL elements along a random direction d and compare with g.d."""
    rng = np.random.default_rng(0)
    rho = 0.3 + 0.6*rng.random(len(m["V"]))
    d = rng.standard_normal(len(rho))
    for beta in (1, 8, 32):
        proj = Projection(beta=beta)
        g = chain(m, rho, proj)[-1]
        h = 1e-6
        fd = (chain(m, rho + h*d, proj)[3] - chain(m, rho - h*d, proj)[3])/(2*h)
        err = abs(fd - g @ d)/abs(fd)
        print(f"beta {beta:2d}: FD {fd:.6e}  adjoint {g @ d:.6e}  rel err {err:.1e}  "
              f"{'PASS' if err < 1e-4 else 'FAIL'}")


def main():
    m = setup(os.path.join(P9, "lbracket.msh"))
    if len(sys.argv) > 1 and sys.argv[1] == "check":
        fd_check(m)
        return
    print(f"{len(m['tris'])} elements; limit {SIG_LIM} MPa\n")
    designs = {"A0 filter only": stress_design(m, False),
               "A1 filter + projection": stress_design(m, True)}

    tri = mtri.Triangulation(m["nodes"][:, 0], m["nodes"][:, 1], m["tris"])
    fig, ax = plt.subplots(2, 2, figsize=(11, 10))
    print(f"{'design':24s} {'vol(opt)':>8s} {'gray':>6s} {'vol(0/1)':>8s} "
          f"{'peak(0/1)':>9s} {'peak off pad':>12s}")
    for k, (name, rp) in enumerate(designs.items()):
        V = m["V"]
        gray = ((rp > 0.1) & (rp < 0.9)) @ V/V.sum()
        t = threshold_check(m, rp)
        print(f"{name:24s} {(rp*V).sum()/V.sum():8.3f} {gray:6.3f} {t['vol']:8.3f} "
              f"{t['peak']:7.0f} MPa {t['peak_away']:8.0f} MPa")
        ax[0, k].tripcolor(tri, facecolors=rp, cmap="gray_r", vmin=0, vmax=1)
        ax[0, k].set_title(f"{name}: what the optimizer sees\ngray fraction {gray:.3f}")
        h = ax[1, k].tripcolor(tri, facecolors=t["vm"], cmap="jet", vmin=0, vmax=1.5*SIG_LIM)
        ax[1, k].set_title(f"thresholded at 0.5 (printable)\npeak off pad {t['peak_away']:.0f} MPa "
                           f"(limit {SIG_LIM:.0f})")
        fig.colorbar(h, ax=ax[1, k], shrink=0.8, label="MPa")
        for a in ax[:, k]:
            a.set_aspect("equal")
            a.axis("off")
        np.save(f"lbracket_{name.split()[0]}{os.environ.get('TAG', '')}.npy", rp)
    fig.tight_layout()
    out = f"heaviside_lbracket{os.environ.get('TAG', '')}.png"
    fig.savefig(out, dpi=150)
    print(f"saved {out}")


if __name__ == "__main__":
    main()
