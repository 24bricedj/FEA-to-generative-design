"""
Correction loop, round 2: calibrate the optimizer against CONVERGED hot-spot stresses.

    python compute_kappa_spots.py <design_rho.npy> <spots.json> <kappa_old.npy> <kappa_out.npy>

Round 1 (compute_kappa.py) used the 1 mm verification mesh as the truth. The nested
study (submodel_converge.py) showed that the 1 mm mesh itself reads up to ~30% low
at some spots (ver #2: 595 on the 1 mm mesh, converged 838). So round 2 uses the
converged value at each screened hot spot instead:

  for each spot (case c, point x, converged stress s_design):
      E   = measured elements within R mm of x with rho > 0.5
      top = elements of E whose coarse stress is within 15% of E's maximum
      kappa_e = clip(s_design / sigma_coarse_e, 1, KMAX)    for e in top
  kappa_new = max(kappa_old, kappa_spots)     (a correction is never relaxed)

Same trick as before: kappa scales the element's stress, so the optimizer's limit
sigma_e * kappa_e <= 706 means sigma_e <= 706 / kappa_e there, and the gradient
is kappa_e times the old one.
"""
import json
import os
import sys
import numpy as np
from scipy.spatial import cKDTree

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ge_joint as gj                                             # noqa: E402
from heaviside import Projection                                  # noqa: E402
from stress2d import StressMeasure                                # noqa: E402
from stress3d import M3, tet_B                                    # noqa: E402
from fem3d import iso_D_3d                                        # noqa: E402

R, TOP_FRAC, KMAX = 3.0, 0.85, 2.0
SIG_LIM_PRINT = 706.0


def main(rho_file, spots_file, kappa_old, out_file):
    m = gj.setup()
    rho = np.load(rho_file, allow_pickle=False)
    rb = Projection(gj.BETA).forward(m["filt"].forward(rho))
    U = m["solver"].solve(rb, gj.PENAL, m["Fs"])
    sm = StressMeasure(tet_B(m["nodes"], m["tets"]), iso_D_3d(gj.E, gj.NU), m["edof"],
                       3*len(m["nodes"]), q=gj.Q, P=gj.P_NORM, M=M3)
    sig = {c: sm.evaluate(np.maximum(rb, 1e-6), U[:, i])[1] for i, c in enumerate(m["names"])}
    measured = np.zeros(m["ne"], bool)
    for _, S, _, _ in m["groups"]:
        measured[S] = True
    k_old = np.load(kappa_old, allow_pickle=False)
    names = list(m["names"])
    if k_old.ndim == 1:                                  # one factor per case from here on
        k_old = np.tile(k_old, (len(names), 1))
    k_new = k_old.copy()
    cen = m["nodes"][m["tets"]].mean(axis=1)
    kt = cKDTree(cen)
    spots = json.load(open(spots_file))
    print(f"{'spot':8s} {'converged':>9s} {'coarse max':>10s} {'old corrected':>13s} {'kappa set':>9s} {'elements':>8s}")
    for s in spots:
        near = np.array(kt.query_ball_point(s["x"], R))
        near = near[measured[near] & (rb[near] > 0.5)] if len(near) else near
        if len(near) == 0:
            print(f"{s['case']} #{s['rank']}: no measured solid element within {R} mm")
            continue
        c = names.index(s["case"])
        sc = sig[s["case"]][near]
        if s["design"] < 0.8*SIG_LIM_PRINT:              # far below the limit: leave it alone
            continue
        top = near[sc >= TOP_FRAC*sc.max()]
        k = np.clip(s["design"]/np.maximum(sig[s["case"]][top], 1.0), 1.0, KMAX)
        k_new[c, top] = np.maximum(k_new[c, top], k)
        print(f"{s['case']} @{s['rank']:<3d} {s['design']:9.0f} {sc.max():10.0f} "
              f"{(k_old[c, near]*sc).max():13.0f} {k.max():9.2f} {len(top):8d}")
    np.save(out_file, k_new)
    print("kappa > 1 per case: " + ", ".join(f"{n} {(k_new[i] > 1).sum()} (was {(k_old[i] > 1).sum()})"
                                          for i, n in enumerate(names)) + f"; max {k_new.max():.2f}; saved {out_file}")


if __name__ == "__main__":
    main(*sys.argv[1:5])
