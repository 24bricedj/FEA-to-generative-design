"""
Close the gap between the optimizer's coarse mesh and the fine verification mesh.

    python compute_kappa.py <design_rho.npy> <fine_result.vtu> <kappa_out.npy>

The optimizer measures stress on 2-3 mm linear tets; the verifier on ~1 mm tets
of the smoothed part. Where the part is highly stressed the two disagree (the
coarse mesh reads 11-50% low in thin walls and at surface notches). This script
measures that disagreement element by element and turns it into a correction
factor kappa_e >= 1 that multiplies the optimizer's stress there:

  ratio_e = (max fine nodal stress within R_LOOK of element e) / (coarse stress of e)
            taken over the load cases where the fine stress is high (> FLOOR x limit)
  kappa_e = clip(ratio_e, 1, KMAX). Because ratio_e already uses the fine maximum
            over a 2 mm neighbourhood, kappa_e * sigma_e reproduces the local fine
            peak without overshooting. (Spreading the largest kappa to all
            neighbours over-corrected: corrected peaks of 936-1067 MPa against fine
            peaks of 620-770.)

Scaling an element's stress by a constant kappa_e is the same trick as the
joint weight: kappa_e * sigma_e <= limit  <=>  sigma_e <= limit / kappa_e, and the
gradient is just kappa_e times the old one. Implemented by scaling the element's
stress matrix B, so no gradient code changes.

kappa is a calibration of the current design; after the design moves, re-verify
and recompute it (a fixed-point loop: optimize -> verify -> recalibrate).
"""
import os
import sys
import numpy as np
import pyvista as pv
from scipy.spatial import cKDTree

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ge_joint as gj                                             # noqa: E402
from heaviside import Projection                                  # noqa: E402
from stress2d import StressMeasure                                # noqa: E402
from stress3d import M3, tet_B                                    # noqa: E402
from fem3d import iso_D_3d                                        # noqa: E402

R_LOOK, R_SPREAD = 2.0, 3.0     # mm
FLOOR, KMAX = 0.85, 1.6


def main(rho_file, fine_file, out_file, kappa_old=None):
    m = gj.setup()
    rho = np.load(rho_file, allow_pickle=False)
    rb = Projection(gj.BETA).forward(m["filt"].forward(rho))
    U = m["solver"].solve(rb, gj.PENAL, m["Fs"])
    B = tet_B(m["nodes"], m["tets"])
    sm = StressMeasure(B, iso_D_3d(gj.E, gj.NU), m["edof"], 3*len(m["nodes"]), q=gj.Q, P=gj.P_NORM, M=M3)
    cen = m["nodes"][m["tets"]].mean(axis=1)
    measured = np.zeros(m["ne"], bool)
    for _, S, _, _ in m["groups"]:
        measured[S] = True

    fine = pv.read(fine_file)
    kt = cKDTree(fine.points)
    near = kt.query_ball_point(cen, R_LOOK)
    has = np.array([len(n) > 0 for n in near])
    ratio = np.ones(m["ne"])
    for i, c in enumerate(m["names"]):
        sig_c = sm.evaluate(np.maximum(rb, 1e-6), U[:, i])[1]          # coarse relaxed stress
        vf = np.where(fine["dist_to_interface"] > 3.0, fine["vm_" + c], 0.0)   # same 3 mm rule
        f_max = np.zeros(m["ne"])
        f_max[has] = [vf[n].max() for n in np.array(near, dtype=object)[has]]
        use = measured & has & (rb > 0.5) & (f_max > FLOOR*gj.SIG_LIM)
        r = np.ones(m["ne"])
        r[use] = f_max[use]/np.maximum(sig_c[use], 1.0)
        ratio = np.maximum(ratio, r)
        print(f"{c}: {use.sum()} hot elements, fine/coarse ratio median {np.median(r[use]) if use.any() else 1:.2f}, "
              f"max {r[use].max() if use.any() else 1:.2f}")
    kspread = np.clip(ratio, 1.0, KMAX)
    # sanity: the corrected coarse peak should now match the fine peak, case by case
    for i, c in enumerate(m["names"]):
        sig_c = sm.evaluate(np.maximum(rb, 1e-6), U[:, i])[1]
        vf = np.where(fine["dist_to_interface"] > 3.0, fine["vm_" + c], 0.0)
        print(f"  {c}: coarse peak {sig_c[measured].max():5.0f}  corrected {(kspread*sig_c)[measured].max():5.0f}"
              f"  fine peak {vf.max():5.0f}")
    if kappa_old is not None:      # never relax a correction found on an earlier loop
        kspread = np.maximum(kspread, np.load(kappa_old))
    np.save(out_file, kspread)
    print(f"kappa > 1 on {(kspread > 1).sum()} elements ({(kspread > 1).mean():.1%}); "
          f"max {kspread.max():.2f}; saved {out_file}")


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4] if len(sys.argv) > 4 else None)
