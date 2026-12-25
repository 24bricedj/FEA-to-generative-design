"""
Predictions for a print of both brackets in Formlabs Clear Resin V5, loaded through the pin, straight up (GE's vertical case).

    python break-testing/resin_test.py        -> results/break/resin.json

Written and run before any test. A linear model: deflection scales with 1/E, stress does not depend on E at all.
The bolts hold the walls of their holes. Two ways to hold the bolts bracket the truth: every bolt hole clamped rigidly (as in all other runs), and every hole free to
tilt about its bolt (as with loose bolts and soft washers). Needs the parts in results/, like robustness.py.
"""
import dataclasses
import json
import sys

import numpy as np
from robustness import OUT, ROOT, the_part, walls_only
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from scipy.spatial.transform import Rotation

sys.path.insert(0, str(ROOT))
from caldera.element import add_midpoints                                      # noqa: E402
from caldera.loads import fit_cylinder                                         # noqa: E402
from caldera.overhang import hanging                                           # noqa: E402
from caldera.problem import Load, Material, Support                            # noqa: E402
from caldera.regions import Region                                             # noqa: E402
from caldera.verify import WholePart, mises, quadratic_corner_stress           # noqa: E402

E, NU, RHO = 2600.0, 0.38, 1.21e-3          # MPa, -, g/mm^3. NU is a typical value for such resins, not from the data sheet
LOAD = 1000.0                               # N, straight up at the pin
PRINTERS = {"Form 4": (200, 125, 210), "Form 3+": (145, 145, 185), "Form 4L": (353, 196, 350), "Form 3L": (335, 200, 300)}


def holes(region, n):
    """The bolt holes one by one."""
    F = region.faces
    a, b = F.ravel(), np.roll(F, 1, axis=1).ravel()
    label = connected_components(coo_matrix((np.ones(len(a)), (a, b)), (n, n)), directed=False)[1]
    return [Region(f"bolt{k}", F[label[F[:, 0]] == l], np.unique(F[label[F[:, 0]] == l]), region.patch) for k, l in enumerate(np.unique(label[F]))]


def principal(problem, w):
    """Largest tensile stress at the nodes (from averaged tensors), and von Mises."""
    T2, n, m = add_midpoints(w.X, w.T)[1], len(w.X), problem.material
    s = quadratic_corner_stress(w.X, w.T, T2, w.U2.reshape(-1, len(w.cases))[:, 0], m.E, m.nu)
    around = np.bincount(w.T.ravel(), np.repeat(w.V, 4), n)
    S = np.stack([np.bincount(w.T.ravel(), (w.V[:, None]*s[..., k]).ravel(), n)/np.maximum(around, 1e-30) for k in range(6)], axis=1)
    xx, yy, zz, xy, yz, xz = S.T
    M = np.stack([np.stack([xx, xy, xz], 1), np.stack([xy, yy, yz], 1), np.stack([xz, yz, zz], 1)], 1)
    return np.linalg.eigvalsh(M)[:, 2], mises(S)


def printing(part):
    """For each printer: orientations that fit, and among them the one with the least area that needs support."""
    X, F = part.vertices, part.triangles
    H = X[np.unique(F)]
    rows = {}
    rng = np.random.default_rng(0)
    turns = [Rotation.identity()] + list(Rotation.random(400, random_state=rng))
    boxes = np.array([np.ptp(H @ r.as_matrix().T, axis=0) for r in turns])
    for name, box in PRINTERS.items():
        fits = [k for k, b in enumerate(boxes) if (sorted(b[:2]) <= np.sort(box[:2]) - 2).all() and b[2] <= box[2] - 8]      # room for a raft
        if not fits:
            rows[name] = None
            continue
        up = np.array([turns[k].as_matrix()[2] for k in fits])
        area = hanging(X, F, up)
        k = int(area.argmin())
        rows[name] = dict(flat_fits=0 in fits, share_of_directions_that_fit=round(len(fits)/len(turns), 2), up=up[k].round(2).tolist(),
                          box=boxes[fits[k]].round(0).tolist(), support_cm2=round(float(area[k])/100, 1))
    return rows


def main():
    out = {}
    for name in ("ours", "winner"):
        problem, model, part = the_part(name)
        steel = problem.load_cases["vertical"][0]
        resin = dataclasses.replace(problem, material=Material("Clear V5", E, NU, RHO),
                                    load_cases={"up": [Load(steel.region, np.array([0, 0, LOAD]), np.zeros(3), 0.0, steel.spread)]})
        walls = walls_only(part)[0]                                                # both brackets are held the same way
        bolts, pin = walls["bolts"], walls["pin"]
        each = holes(bolts, len(part.nodes))
        assert len(each) == 4, len(each)
        rows = {}
        for hold in ("clamped", "tilting"):
            p, regions = resin, walls
            if hold == "tilting":
                p = dataclasses.replace(resin, supports=[Support(h.name, (0, 1, 2), "ball") for h in each],
                                        stress=dataclasses.replace(resin.stress, joints=[]))
                regions = {"pin": pin} | {h.name: h for h in each}
            w = WholePart(p, part.nodes, part.tets, regions, model.exclude)
            tension, vm = principal(p, w)
            ok = w.zones(w.X)[0]
            i = np.where(ok)[0][tension[ok].argmax()]
            rows[hold] = dict(deflection_mm=w.compliance["up"]/LOAD, stiffness_N_per_mm=LOAD**2/w.compliance["up"], tension_MPa=float(tension[i]),
                              von_mises_MPa=float(vm[ok].max()), at=w.X[i].round(1).tolist())
            print(name, hold, json.dumps(rows[hold]), flush=True)
        sizes = {}
        for h in each + [pin]:
            fit = fit_cylinder(part.nodes, h.faces)
            sizes[h.name] = [np.round(np.asarray(q, float), 2).tolist() for q in fit]
        out[name] = dict(volume_cm3=part.checks["volume"]/1000, resin_g=part.checks["volume"]*RHO, size=np.ptp(part.vertices, axis=0).round(1).tolist(),
                         holes=sizes, holds=rows, printing=printing(part))
        print(name, json.dumps({k: v for k, v in out[name].items() if k != "holds"}), flush=True)
    (OUT/"resin.json").write_text(json.dumps(out, indent=1), encoding="utf-8")


if __name__ == "__main__":
    main()
