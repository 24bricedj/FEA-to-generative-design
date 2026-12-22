"""
Shared by all tests: small meshes, and access to the original phase scripts.

    pytest                  the fast suite: small meshes, no licensed data
    pytest -m slow          the slow suite: GE results and full optimization runs
    pytest -n 8             either one, spread over 8 processes
"""
import os
import sys
from itertools import permutations
from pathlib import Path

import numpy as np
import pytest

os.environ.setdefault("CALDERA_THREADS", "2")       # tests run side by side
os.environ.setdefault("MPLBACKEND", "Agg")

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
# the originals import each other by bare names, so their folders go on the path
for folder in ("phase10-printability", "phase9-mma", "phase8-ge-benchmark", "phase7-mesh-input"):
    sys.path.append(str(ROOT/folder))
sys.path.remove(str(ROOT/"phase8-ge-benchmark"))    # ahead of phase 9: both may hold a
sys.path.insert(1, str(ROOT/"phase8-ge-benchmark"))  # rescore_smooth.py, and phase 8's is current


def box_mesh(cells=(4, 3, 3), size=(4.0, 3.0, 3.0), jitter=0.0, seed=0):
    """A block cut into bricks, each brick into 6 tets that share its long diagonal
    (so neighbouring bricks match). `jitter` moves the inner nodes by that fraction of
    a brick, which makes every element different."""
    from caldera.element import fix_orientation
    nx, ny, nz = cells
    axes = [np.linspace(0, s, n + 1) for s, n in zip(size, cells)]
    X = np.stack(np.meshgrid(*axes, indexing="ij"), axis=-1).reshape(-1, 3)
    number = np.arange(len(X)).reshape(nx + 1, ny + 1, nz + 1)

    def corner(a, b, c):
        return number[a:nx + a, b:ny + b, c:nz + c].ravel()

    tets = []
    for order in permutations(range(3)):             # 6 ways to walk from corner to corner
        p, path = [0, 0, 0], [corner(0, 0, 0)]
        for axis in order:
            p[axis] += 1
            path.append(corner(*p))
        tets.append(np.stack(path, axis=1))
    if jitter:
        inner = np.all([(X[:, k] > 1e-9) & (X[:, k] < size[k] - 1e-9) for k in range(3)], axis=0)
        step = np.array(size)/np.array(cells)
        X[inner] += jitter*step*np.random.default_rng(seed).uniform(-1, 1, (inner.sum(), 3))
    return X, fix_orientation(X, np.vstack(tets))


def tube_faces(radius=1.0, length=2.0, axis=(0, 0, 1), centre=(0, 0, 0), n=48, m=6, inward=True):
    """The wall of a round hole, as triangles. inward=True: normals point at the axis,
    as they do on the wall of a hole in a solid part."""
    a = np.asarray(axis, float)/np.linalg.norm(axis)
    e1 = np.cross(a, [1, 0, 0] if abs(a[0]) < 0.9 else [0, 1, 0])
    e1 /= np.linalg.norm(e1)
    e2 = np.cross(a, e1)
    th = 2*np.pi*np.arange(n)/n
    ring = radius*(np.outer(np.cos(th), e1) + np.outer(np.sin(th), e2))
    X = np.concatenate([ring + z*a for z in np.linspace(-length/2, length/2, m + 1)]) + centre
    i, j = np.meshgrid(np.arange(n), np.arange(m), indexing="ij")
    p, q = (j*n + i).ravel(), (j*n + (i + 1) % n).ravel()
    F = np.concatenate([np.stack([p, q, q + n], 1), np.stack([p, q + n, p + n], 1)])
    return X, F[:, ::-1] if inward else F


@pytest.fixture(scope="session")
def bracket_file(tmp_path_factory):
    """The Phase 7 bracket, coarse (h = 0.25), as a Gmsh file with named groups."""
    from contextlib import redirect_stdout
    from io import StringIO
    from mesh_bracket3D import make_bracket
    f = tmp_path_factory.mktemp("bracket")/"bracket.msh"
    with redirect_stdout(StringIO()):
        make_bracket(h=0.25, fname=str(f))
    return f


def directional_fd(fun, x, d, h):
    """Central difference of fun along d: the honest way to check a gradient, because
    one well-sized number is compared instead of thousands of tiny ones."""
    return (fun(x + h*d) - fun(x - h*d))/(2*h)
