"""
Score the GE winner (SimJEB 566) by OUR rule, so the comparison is fair.

    cd phase8-ge-benchmark
    python score_566.py            (expects data/566.vtk and data/566.csv)

Same solver, loads and supports as validate_566.py. Then:
  1. von Mises per element, averaged to the nodes (exactly what rescore_smooth.py
     does to our designs)
  2. distance from every node to the nearest bolt or pin node
  3. peak von Mises beyond 0 / 3 / 4 / 5 mm, per case
If MIT's own stress columns are in 566.csv, their peaks get the same treatment,
so you can see whether the 865 MPa number sits near a support or not.
"""
import time
import numpy as np
import pandas as pd
import meshio
from scipy.spatial import cKDTree

from fem_fast import precompute_3d_fast
from fast_solve import FastSolver
from validate_566 import rbe3_force, rbe3_moment_z, LBF, INCH, E, NU
from optimize_ge import von_mises
from rescore_smooth import nodal_average

CUTOFFS = [0.0, 3.0, 4.0, 5.0]          # mm


def peaks_beyond(vm, d_if, cutoffs):
    """Peak of the nodal stress vm over the nodes farther than each cutoff.

    YOUR JOB (one line inside the loop): keep only the nodes with d_if > c,
    then take the max of vm over those nodes. A boolean mask does both.
    """
    out = []
    for c in cutoffs:
        peak = vm[d_if > c].max()        # only the stresses where d_if > 3                  # <- YOUR JOB
        out.append(peak)
    return out


def main():
    t0 = time.time()
    mesh = meshio.read("data/566.vtk")
    nodes, tets = mesh.points, mesh.cells_dict["tetra"]
    ref = pd.read_csv("data/566.csv")
    ndof = 3*len(nodes)
    KE, V, edof, tets = precompute_3d_fast(nodes, tets, E, NU)
    print(f"mesh: {len(nodes)} nodes, {len(tets)} tets  (setup {time.time()-t0:.0f}s)")

    bolt = np.where(ref.surf.values == 2)[0]
    pin = np.where(ref.surf.values == 3)[0]
    fixed = np.concatenate([3*bolt, 3*bolt + 1, 3*bolt + 2])
    th = np.radians(42)
    cases = {
        "ver": rbe3_force(nodes, pin, ndof, (0, 0, 8000*LBF)),
        "hor": rbe3_force(nodes, pin, ndof, (-8500*LBF, 0, 0)),
        "dia": rbe3_force(nodes, pin, ndof, (-9500*LBF*np.sin(th), 0, 9500*LBF*np.cos(th))),
        "tor": rbe3_moment_z(nodes, pin, ndof, 5000*LBF*INCH),
    }
    names = list(cases)
    Fs = np.column_stack([cases[n] for n in names])
    U = FastSolver(KE, edof, ndof, fixed, nodes).solve(np.ones(len(tets)), 1.0, Fs)
    print(f"solved 4 cases  ({time.time()-t0:.0f}s)")


    d_bolt = cKDTree(nodes[bolt]).query(nodes)[0]
    d_pin = cKDTree(nodes[pin]).query(nodes)[0]
    d_if = np.minimum(d_bolt, d_pin)                       # yours: same idea, pin nodes             # <- YOUR JOB
    assert d_if is not None and d_if.shape == (len(nodes),), "fill in d_if"
    # MIT's stresses, if the CSV has them (column names vary, so search)
    mit_cols = {n: [c for c in ref.columns if c.lower().startswith(n)
                    and any(k in c.lower() for k in ("vm", "mises", "stress"))]
                for n in names}

    head = "".join(f"{'>' + str(int(c)) + ' mm':>9s}" for c in CUTOFFS)
    print(f"\npeak von Mises (MPa), nodes farther than the cutoff from any bolt/pin node")
    print(f"{'case':5s} {'source':>7s} {head}")
    for i, n in enumerate(names):
        vm = nodal_average(nodes, tets, V, von_mises(nodes, tets, U[:, i], E, NU))
        print(f"{n:5s} {'ours':>7s} " + "".join(f"{p:9.0f}" for p in peaks_beyond(vm, d_if, CUTOFFS)))
        if mit_cols[n]:
            vm_mit = ref[mit_cols[n][0]].values
            print(f"{'':5s} {'MIT':>7s} " + "".join(f"{p:9.0f}" for p in peaks_beyond(vm_mit, d_if, CUTOFFS))
                  + f"   (column '{mit_cols[n][0]}')")
    if not any(mit_cols.values()):
        print("\n(no MIT stress columns found; columns are:", list(ref.columns), ")")
    print(f"\nreference: SimJEB's published peak 865 MPa; our 233 g design: 764 / 646 / 646 MPa at 3 / 4 / 5 mm")


if __name__ == "__main__":
    main()