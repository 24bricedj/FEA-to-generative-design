"""
How much do results with heat depend on what empty elements conduct?

    python break-testing/void_conductivity.py           # half a minute, writes results/void_conductivity.json

Empty elements need some conductivity, or the heat equation has no solution inside them (settings.void_conductivity, a share of the material's). Real empty space
conducts next to nothing here, because the free surfaces of a part are taken as insulated. So the smaller the better, as long as the equations stay solvable.

A plate of aluminium, 40 x 24 x 4 mm, on 2880 tets. Its left edge is held at 20 °C, 3.2 W go into the middle of its right edge, and 100 N pull down there. It is
designed for the lowest mass with at most 80 °C and 40 MPa, hot and cold. Two questions:

  one design    the design for 1e-6, read again with every other value. Only the reading changes
  new designs   a design for every value, each one read with its own value and with 1e-9, which is as good as nothing

All numbers are calculated on the optimizer's own coarse mesh, not verified and not tested.
"""
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT), str(ROOT/"tests")]
from conftest import box_mesh                                                      # noqa: E402

from caldera.coupled import fields                                                 # noqa: E402
from caldera.mesh import Mesh                                                      # noqa: E402
from caldera.model import build_model                                              # noqa: E402
from caldera.optimize import optimize                                              # noqa: E402
from caldera.problem import load_problem                                           # noqa: E402

VALUES = 1e-1, 1e-2, 1e-3, 1e-4, 1e-6, 1e-9
LOAD = [{"region": "tip", "force": [0, 0, -100]}]
PLATE = {
    "geometry": {"file": "none.vtk"}, "material": {"name": "aluminium", "E": 70000, "nu": 0.33, "density": 2.7e-3, "yield": 240, "conductivity": 50, "expansion": 23e-6},
    "regions": {"wall": {"plane": {"normal": "x", "offset": 0}}, "tip": {"all_of": [{"plane": {"normal": "x", "offset": 40}}, {"box": [[39, -1, 8], [41, 5, 16]]}]}},
    "supports": [{"region": "wall"}], "load_cases": {"hot": {"state": "hot", "loads": LOAD}, "cold": {"state": "cold", "loads": LOAD}},
    "heat": {"surfaces": [{"region": "wall", "temperature": 20}, {"region": "tip", "flux": "10 W/cm^2"}]},
    "objective": "mass", "constraints": {"max_temperature": 80, "max_stress": 40}, "stress": {"exclude": 4}, "settings": {"filter_radius": 4.0}}


def model(void):
    d = {**PLATE, "settings": {**PLATE["settings"], "void_conductivity": void}}
    return build_model(load_problem(d), Mesh(*box_mesh((20, 2, 12), (40, 4, 24))))


def read(design, void):
    """Highest temperature and highest stress of a design, if empty elements conduct `void`."""
    m = model(void)
    U, _, T = fields(m, design.rho_b)
    rho = np.maximum(design.rho_b[m.measured], 1e-6)
    peak = {c: float(m.stress.evaluate(rho, U[:, i], m.weight)[1].max()) for i, c in enumerate(m.cases)}
    return dict(temperature=float(m.warmth.zero + T.max()), **{f"stress {c}": s for c, s in peak.items()})


def main():
    out, designs = dict(plate=PLATE, one_design={}, new_designs={}), {}
    for void in VALUES:
        d = designs[void] = optimize(model(void), log=lambda *a: None)
        out["new_designs"][void] = dict(mass=d.info["mass"], gray=d.info["gray"], iterations=len(d.history), reason=d.reason, own=read(d, void), real=read(d, 1e-9))
        q = out["new_designs"][void]
        print(f"void {void:g}: {q['mass']:.3f} g after {q['iterations']} steps ({q['reason']}), {q['own']['temperature']:.2f} °C as designed, {q['real']['temperature']:.2f} °C if empty space "
              f"conducts nothing, stress hot {q['real']['stress hot']:.2f} and cold {q['real']['stress cold']:.2f} MPa", flush=True)
    for void in VALUES:
        out["one_design"][void] = read(designs[1e-6], void)
        print(f"the design for 1e-6, read with {void:g}: " + ", ".join(f"{k} {v:.4f}" for k, v in out["one_design"][void].items()), flush=True)
    (ROOT/"results").mkdir(exist_ok=True)
    (ROOT/"results"/"void_conductivity.json").write_text(json.dumps(out, indent=1), encoding="utf-8")


if __name__ == "__main__":
    main()
