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


def directional_fd(fun, x, d, h=1e-3):
    """Fourth-order central difference of fun along the direction d.

    One number of a healthy size is compared, instead of thousands of tiny ones that drown
    in round-off (that is why check_stress_grad.py in Phase 9 prints FAIL on fine meshes).
    The error is of order h^4, so h can be large enough to stay clear of round-off too: on
    the stress p-norm, h = 1e-3 agrees with the adjoint to 6e-9, and h = 1e-5 only to 4e-6."""
    return (8*(fun(x + h*d) - fun(x - h*d)) - (fun(x + 2*h*d) - fun(x - 2*h*d)))/(12*h)


def write_plate_step(path, size=(40, 20, 10), hole=(20, 10, 5), colour_hole=None, depth=None, unit=None):
    """A plate with a round hole along z, all the way through or `depth` deep, as a STEP file. Gmsh cannot write colours, so for
    `colour_hole` = (r, g, b) the STEP records for a coloured face are added by hand. It always writes mm: with `unit` "in" or
    "m" the record of the unit is exchanged, and the same numbers mean inches or metres."""
    import re
    import gmsh
    from contextlib import redirect_stdout
    from io import StringIO
    gmsh.initialize()
    gmsh.option.setNumber("General.Terminal", 0)
    occ = gmsh.model.occ
    plate = occ.addBox(0, 0, 0, *size)
    drill = occ.addCylinder(hole[0], hole[1], 0, 0, 0, depth or size[2], hole[2])
    occ.cut([(3, plate)], [(3, drill)])
    occ.synchronize()
    with redirect_stdout(StringIO()):
        gmsh.write(str(path))
    gmsh.finalize()
    if unit:
        text = Path(path).read_text()
        mm, record = re.search(r"(#\d+) = \( LENGTH_UNIT\(\) NAMED_UNIT\(\*\) SI_UNIT\(\.MILLI\.,\.METRE\.\) \);", text).group(0, 1)
        new = {"m": f"{record} = ( LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT($,.METRE.) );",
               "in": f"""#90021 = ( LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.) );
#90022 = LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(25.4),#90021);
#90023 = DIMENSIONAL_EXPONENTS(1.,0.,0.,0.,0.,0.,0.);
{record} = ( CONVERSION_BASED_UNIT('INCH',#90022) LENGTH_UNIT() NAMED_UNIT(#90023) );"""}[unit]
        Path(path).write_text(text.replace(mm, new))
    if colour_hole:
        text = Path(path).read_text()
        flat = re.sub(r"\n\s*", "", text.split("DATA;")[1])
        surface = re.search(r"(#\d+)\s*=\s*CYLINDRICAL_SURFACE", flat)[1]
        face = re.search(rf"(#\d+)\s*=\s*ADVANCED_FACE\([^;]*{surface}\s*,", flat)[1]
        context = re.search(r"(#\d+)\s*=\s*\(\s*GEOMETRIC_REPRESENTATION_CONTEXT", flat)[1]
        r, g, b = (c/255 for c in colour_hole)
        extra = f"""#90001 = COLOUR_RGB('',{r:.6f},{g:.6f},{b:.6f});
#90002 = FILL_AREA_STYLE_COLOUR('',#90001);
#90003 = FILL_AREA_STYLE('',(#90002));
#90004 = SURFACE_STYLE_FILL_AREA(#90003);
#90005 = SURFACE_SIDE_STYLE('',(#90004));
#90006 = SURFACE_STYLE_USAGE(.BOTH.,#90005);
#90007 = PRESENTATION_STYLE_ASSIGNMENT((#90006));
#90008 = STYLED_ITEM('color',(#90007),{face});
#90009 = MECHANICAL_DESIGN_GEOMETRIC_PRESENTATION_REPRESENTATION('',(#90008),{context});
"""
        head, tail = text.rsplit("ENDSEC;", 1)
        Path(path).write_text(head + extra + "ENDSEC;" + tail)
