"""
Does the frozen verifier always find a tiny cavity whose stress the mesh of the whole part reads far too low?

    python break-testing/tiny_cavity.py [first] [last]

The bar of tests/test_verify.py (test_a_place_that_the_whole_part_reads_far_too_low_is_found): 100 MPa of tension, a long smooth
cavity, and a cavity of 0.5 mm radius at z = 28. Each number shuffles the triangles before MMG and TetGen see them. The shape is
the same every time, only the mesh differs, as it does between Windows and Linux.
"""
import copy
import sys
from pathlib import Path

import manifold3d as mf
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT), str(ROOT/"tests")]
from test_verify import BAR                                                    # noqa: E402

from caldera.geometry import fill_surface                                      # noqa: E402
from caldera.mesh import Mesh                                                  # noqa: E402
from caldera.model import build_model                                          # noqa: E402
from caldera.part import even_out                                              # noqa: E402
from caldera.problem import load_problem                                       # noqa: E402
from caldera.verify import verify                                              # noqa: E402

TINY = np.array([6, 6, 28.0])


def surface(seed):
    solid = (mf.Manifold.cube((12, 12, 40)) - mf.Manifold.sphere(2.0, 64).scale((1, 1, 2.5)).translate((6, 6, 13))
             - mf.Manifold.sphere(0.5, 24).translate((6, 6, 28)))
    g = solid.to_mesh64()
    X, F = np.asarray(g.vert_properties)[:, :3].copy(), np.asarray(g.tri_verts).astype(np.int64)
    if seed:                                                                    # 0 is the test itself
        rng = np.random.default_rng(seed)
        new = rng.permutation(len(X))
        Y = np.empty_like(X)
        Y[new] = X
        X, F = Y, new[F][rng.permutation(len(F))]
    return X, F


if __name__ == "__main__":
    first, last = (int(q) for q in (sys.argv[1:] + ["0", "40"])[:2]) if len(sys.argv) > 2 else (0, 40)
    for seed in range(first, last):
        X, F = surface(seed)
        X, F, _ = even_out(X, F, np.ones(len(F), np.int64), 1.5, 0.2)
        m = build_model(load_problem(copy.deepcopy(BAR)), Mesh(*fill_surface(X, F, 1.5)))
        for per_case in (1, 3):                                                 # 1 is what the test uses, 3 what a run uses
            v = verify(m.problem, m.nodes, m.tets, m.regions, exclude=m.exclude, per_case=per_case, log=lambda *a: None)
            near = np.linalg.norm(m.nodes - TINY, axis=1) < 1
            found = any(np.linalg.norm(np.array(c.x) - TINY) < 1 for c in v.checks)
            print(f"{seed:3d} per_case {per_case}: whole part reads {v.stress['pull'][near].max():5.0f} at the tiny cavity, {'found ' if found else 'MISSED'}, "
                  f"reported peak {v.peak:5.0f}, {v.places} places", flush=True)
