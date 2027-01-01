"""
The recording of the GT3 upright in one small file, for the web page that plays it: results/content/web/gt3_recording.npz, below 25 MB.

    .venv/Scripts/python films/web.py                         the upright for grip 1.5
    .venv/Scripts/python films/web.py gt3_upright_grip18      the one for grip 1.8, in results/content/for_website_grip18/

    nodes (n, 3) float32 mm        tets (e, 4) int32          volume (e,) float32 mm^3        keep (e,) bool: always solid
    step (s,) int32                density (s, e) float16     mass (s,) float32 g             about 40 steps, more of the early ones, the block first and the design last
    cases (c,) text                stress (c, n) float16 MPa  von Mises at the nodes for each load case at the last step

The mass of a step is the sum of density times volume times `grams` (g/mm^3). All of it is the optimizer's own coarse mesh. The stress there is averaged and counts empty elements as the
optimizer does, so it is for looking at and no check: the numbers of the finished part are in its report. Calculated, not tested, and the loads rest on estimates.
"""
import sys

import numpy as np

from scenes import CONTENT, EXAMPLES, home, rounds

from caldera.coupled import fields
from caldera.element import iso_D_3d, tet_B
from caldera.geometry import load_geometry
from caldera.model import build_model
from caldera.problem import load_problem
from caldera.stress import M3

STEPS, TOP = 40, 25e6


def chosen(n, many=STEPS):
    """About `many` of n steps, the first ones all and the later ones thinner and thinner. The first and the last are always there."""
    return np.unique(np.round((n - 1)*np.linspace(0, 1, min(many, n))**1.6).astype(int))


def nodal_stress(model, density):
    """Von Mises stress at the nodes, (cases, nodes), the mean of the tets around, weighted with their metal."""
    s, U = model.problem.settings, fields(model, density)[0]
    DB = np.matmul(iso_D_3d(model.problem.material.E, model.problem.material.nu), tet_B(model.nodes, model.tets))
    q = np.einsum("eij,ejc->eci", DB, U[model.edof])
    vm = np.maximum(density, 1e-6)[:, None]**s.relaxation*np.sqrt(np.einsum("eci,ij,ecj->ec", q, M3, q))
    w, at, n = model.V*np.maximum(density, 1e-6), model.tets.ravel(), len(model.nodes)
    around = np.bincount(at, np.repeat(w, 4), n)
    return np.stack([np.bincount(at, np.repeat(w*vm[:, c], 4), n)/around for c in range(vm.shape[1])])


def main(run="gt3_upright", out=CONTENT/"web"/"gt3_recording.npz"):
    problem = load_problem(EXAMPLES/f"{run}.yaml")
    model = build_model(problem, load_geometry(problem.geometry, problem.regions))
    files = [f for r in rounds(run) for f in sorted(r.glob("step_*.npz"))]
    with np.load(rounds(run)[0]/"mesh.npz") as z:
        assert np.array_equal(z["tets"], model.tets) and np.allclose(z["nodes"], model.nodes), "the recording has another mesh"
    pick = chosen(len(files))
    density, mass = [], []
    for k in pick:
        with np.load(files[k]) as z:
            density.append(z["density"])
            mass.append(float(z["mass"]))
    out.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(out, nodes=model.nodes.astype(np.float32), tets=model.tets.astype(np.int32), volume=model.V.astype(np.float32), keep=model.keep, step=pick.astype(np.int32),
                        density=np.array(density).astype(np.float16), mass=np.array(mass, np.float32), grams=np.float32(problem.material.density), cases=np.array(list(model.cases)),
                        stress=nodal_stress(model, density[-1].astype(float)).astype(np.float16))
    with np.load(out) as z:                                                                      # read it again, as the page will
        again = z["density"].astype(float) @ z["volume"]*float(z["grams"])
        assert np.allclose(again, z["mass"], rtol=2e-3), "the masses do not come out again"
        assert np.isfinite(z["stress"]).all() and z["tets"].max() < len(z["nodes"]) and z["tets"].min() >= 0
        print({k: (z[k].shape, str(z[k].dtype)) for k in z.files})
        print(f"{home(run)}: {len(files)} steps, {len(pick)} of them kept, {z['mass'][0]:.0f} to {z['mass'][-1]:.0f} g, highest stress at a node "
              + ", ".join(f"{c} {s.max():.0f}" for c, s in zip(z["cases"], z["stress"])) + f" MPa. {out.stat().st_size/1e6:.1f} MB")
    assert out.stat().st_size < TOP, "above 25 MB"


if __name__ == "__main__":
    main(*([sys.argv[1], CONTENT/"for_website_grip18"/f"{sys.argv[1]}_recording.npz"] if sys.argv[1:] else []))
