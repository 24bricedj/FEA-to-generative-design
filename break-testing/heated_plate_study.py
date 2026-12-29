"""
The heated plate of the literature: does the optimizer find the same kind of layout, and is it as good?

    python break-testing/heated_plate_study.py          -> results/heated_plate_study/ (study.json, layouts.npz)

The problem. A square plate makes heat everywhere, evenly, and only a short piece in the middle of one edge is cold. Where should 30% of good
conductor go? The answer in the literature is a trunk at the cold spot that branches out over the plate:

  [1] K. Liu, A. Tovar: An efficient 3D topology optimization code written in Matlab. Struct Multidisc Optim 50, 2014, 1175-1196, doi:10.1007/s00158-014-1107-x,
      section 6.3 and figure 12: top3d(40,40,5,0.30,3.0,1.4), conductivity 1 and 0.001, 0.01 of heat into every node.
  [2] A. Gersborg-Hansen, M. P. Bendsoe, O. Sigmund: Topology optimization of heat conduction problems using the finite volume method.
      Struct Multidisc Optim 31, 2006, 251-259, doi:10.1007/s00158-005-0584-3.
  [3] S. Yan, F. Wang, O. Sigmund: On the non-optimality of tree structures for heat conduction. Int J Heat Mass Transfer 122, 2018, 660-680,
      doi:10.1016/j.ijheatmasstransfer.2018.01.114. The tree is only a local optimum. Thin needles side by side are better, if they may be fine enough.

`published` is the algorithm printed in [1], written again in Python: bricks with 8 nodes, a density filter, optimality criteria, the least mean temperature
for a given mass. Nothing of it is shared with caldera. Caldera gets the same plate the other way round: the least mass for the highest temperature
that the published design has. Caldera only knows heat that comes in through a surface, so its plate is 0.5 mm thin and takes up the same heat per volume through both sides.
(Through one side of a 5 mm plate it would not be the same problem: where the plate is empty the heat would need 150 degrees just to get from one side to the other.) So its
plate is flat, and what it is compared with is the algorithm of [1] on one layer. The call printed in [1] has 5 layers, and some of its branches fill only a few of them; it is here to
be compared with figure 12. Our bricks are cut into 6 tets each, so a flat density of [1] can be put into caldera's model as it is.

Every number is calculated. Nothing here is a part: the heat of empty places counts too (keep: thickness 0), as in [1].
"""
import json
import sys
import time
from itertools import product
from pathlib import Path

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import splu

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT), str(ROOT/"tests")]
from conftest import box_mesh                                      # noqa: E402

from caldera.mesh import Mesh                                      # noqa: E402
from caldera.model import build_model                              # noqa: E402
from caldera.optimize import optimize                              # noqa: E402
from caldera.problem import load_problem                           # noqa: E402

NX, NY, NZ, SHARE, PENALTY, RADIUS = 40, 40, 5, 0.30, 3.0, 1.4     # the call in [1]
POOR, HEAT = 1e-3, 0.01                                            # conductivity of empty places, heat into every node
THIN = 0.5                                                         # mm, our plate


PER_VOLUME = HEAT*(NX + 1)*(NY + 1)*(NZ + 1)/(NX*NY*NZ)            # mW/mm^3, the heat of [1] for the volume of [1]


def published(NZ=NZ, steps=200, log=print):
    """[1], sections 4 and 6.3: (density of every brick (NX, NY, NZ), mean and highest temperature). With another number of layers the heat per volume stays the same."""
    number = np.arange((NX + 1)*(NY + 1)*(NZ + 1)).reshape(NX + 1, NY + 1, NZ + 1)
    i, j, k = (q.ravel() for q in np.meshgrid(range(NX), range(NY), range(NZ), indexing="ij"))
    around = [(0, 0), (1, 0), (1, 1), (0, 1)]
    cells = np.stack([number[i + a, j + b, k + c] for c in (0, 1) for a, b in around], axis=1)
    A1, A2, A4 = 4*np.eye(2), -np.eye(2), -np.ones((2, 2))         # lines 99 to 104 of the listing
    A3 = np.fliplr(A2)
    K1, K2 = np.block([[A1, A2], [A2, A1]]), np.block([[A3, A4], [A4, A3]])
    KE, n = np.block([[K1, K2], [K2, K1]])/12, number.size
    sink = number[NX//2 - NX//20:NX//2 + NX//20 + 1, NY, :].ravel()
    free = np.setdiff1d(np.arange(n), sink)
    rows, cols, F = np.repeat(cells, 8, axis=1).ravel(), np.tile(cells, 8).ravel(), np.full(n, PER_VOLUME*NX*NY*NZ/n)
    reach, where, near = int(np.ceil(RADIUS)) - 1, np.stack([i, j, k], axis=1), []
    index = np.arange(len(i)).reshape(NX, NY, NZ)
    for d in product(range(-reach, reach + 1), repeat=3):
        q, w = where + d, RADIUS - np.linalg.norm(d)
        ok = ((q >= 0) & (q < [NX, NY, NZ])).all(axis=1) & (w > 0)
        near.append((np.where(ok)[0], index[tuple(q[ok].T)], np.full(ok.sum(), w)))
    H = coo_matrix((np.concatenate([w for *_, w in near]), tuple(np.concatenate([q[a] for q in near]) for a in (0, 1)))).tocsr()
    Hs, x = np.asarray(H.sum(axis=1)).ravel(), np.full(len(i), SHARE)
    phys = x.copy()
    for step in range(steps):
        K = coo_matrix(((KE.ravel()*(POOR + (1 - POOR)*phys**PENALTY)[:, None]).ravel(), (rows, cols)), shape=(n, n)).tocsc()[free][:, free]
        T = np.zeros(n)
        T[free] = splu(K).solve(F[free])
        ce = np.einsum("ei,ij,ej->e", T[cells], KE, T[cells])
        dc, dv = H @ (-PENALTY*(1 - POOR)*phys**(PENALTY - 1)*ce/Hs), H @ (np.ones(len(x))/Hs)
        low, high = 0.0, 1e9
        while (high - low)/(high + low) > 1e-3:
            mid = 0.5*(low + high)
            new = np.clip(x*np.sqrt(-dc/dv/mid), np.maximum(x - 0.2, 0), np.minimum(x + 0.2, 1))
            phys = H @ new/Hs
            low, high = (mid, high) if phys.sum() > SHARE*len(x) else (low, mid)
        change, x = np.abs(new - x).max(), new
        if change < 0.01:
            break
    log(f"published algorithm, {NZ} layers: {step + 1} steps, last change {change:.3f}, mean temperature {F @ T/F.sum():.3f}, highest {T.max():.3f}")
    return phys.reshape(NX, NY, NZ), float(F @ T/F.sum()), float(T.max())


def our_plate(limit):
    """The same plate for caldera, 1 mm per brick. The sink is the short piece of edge at y = 40, at 0 °C."""
    X, T = box_mesh((NX, NY, 1), (float(NX), float(NY), THIN))
    d = {"name": "the heated plate of the literature", "geometry": {"file": "none.vtk"},
         "material": {"name": "conductivity 1", "E": 70000, "nu": 0.3, "density": 1e-3, "yield": 300, "conductivity": 1, "expansion": 1e-6},
         "regions": {"heated": [{"plane": {"normal": "z", "offset": 0}}, {"plane": {"normal": "z", "offset": THIN}}], "cold": {"box": [[NX/2 - NX/20 - 0.01, NY - 0.01, -1], [NX/2 + NX/20 + 0.01, NY + 1, 1]]}},
         "supports": [{"region": "cold"}], "load_cases": {"warm": {"state": "hot"}}, "heat": {"reference": 0, "surfaces": [
             {"region": "cold", "temperature": 0}, {"region": "heated", "flux": f"{PER_VOLUME*THIN/2/10:.9g} W/cm^2"}]},
         "keep": [{"around": "heated", "thickness": 0}, {"around": "cold", "thickness": 0}], "objective": "mass", "constraints": {"max_temperature": limit},
         "settings": {"filter_radius": 2.0, "void_conductivity": POOR}}
    return build_model(load_problem(d), Mesh(X, T))


def crossings(solid, at=(NX/2, NY), radii=(6, 12, 18, 24, 30, 36)):
    """How many separate arms a circle around the cold spot cuts, for every radius. solid(x, y) -> bool. One pixel more or less is no arm."""
    out = []
    for r in radii:
        a = np.linspace(0, np.pi, int(40*r))
        x, y = at[0] + r*np.cos(a), at[1] - r*np.sin(a)
        inside = (x > 0) & (x < NX) & (y > 0) & (y < NY)
        hit = solid(np.clip(x, 1e-6, NX - 1e-6), np.clip(y, 1e-6, NY - 1e-6)) & inside
        out.append(int((np.diff(np.r_[False, hit, False].astype(int)) == 1).sum()))
    return out


def study(out=ROOT/"results"/"heated_plate_study", log=print):
    out.mkdir(parents=True, exist_ok=True)
    start = time.time()
    printed, *_ = published(log=log)
    theirs, mean, top = published(1, log=log)
    m = our_plate(1.0e6)
    cell, V = tuple(np.floor(m.mesh.centroids[:, :2]).astype(int).T), m.V
    theirs, printed = theirs[:, :, 0], printed.max(axis=2)                                       # from above one sees whatever layer has material

    def reads(rho):
        """Share of material, mean temperature (over the heat) and highest temperature in caldera's own model."""
        t = m.warmth.temperatures(rho)
        return dict(share=float(rho @ V/V.sum()), mean=float(m.warmth.heat @ t/m.warmth.heat.sum()), highest=float(t.max()))
    order = np.argsort(-theirs[cell], kind="stable")
    black = np.zeros(len(V))
    black[order[np.cumsum(V[order]) <= SHARE*V.sum()]] = 1.0                                     # the published layout without its greys, with the same mass
    result = {"published, by itself": dict(share=SHARE, mean=mean, highest=top), "published": reads(theirs[cell]), "published, black and white": reads(black)}
    limit = result["published"]["highest"]
    design = optimize(our_plate(limit), log=lambda *a: None)
    result["caldera"] = {**reads(design.rho_b), "steps": len(design.history), "reason": design.reason, "limit": limit}
    grid = np.zeros((NX, NY, 2))
    np.add.at(grid, cell, np.stack([V*design.rho_b, V], axis=1))
    ours = grid[..., 0]/grid[..., 1]
    result["published, as printed in [1]"] = {}
    for name, flat in (("published, as printed in [1]", printed), ("published", theirs), ("caldera", ours)):
        result[name]["arms cut by circles of 6, 12, 18, 24, 30, 36 mm"] = crossings(lambda x, y, flat=flat: flat[x.astype(int), y.astype(int)] > 0.5)
        result[name]["grey"] = float(((flat > 0.1) & (flat < 0.9)).mean())
    np.savez(out/"layouts.npz", printed=printed, published=theirs, caldera=ours)
    result["seconds"] = round(time.time() - start, 1)
    (out/"study.json").write_text(json.dumps(result, indent=1), encoding="utf-8")
    for name, q in result.items():
        log(f"{name}: {q}")
    return result


if __name__ == "__main__":
    study()
