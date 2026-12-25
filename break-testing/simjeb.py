"""
Ten of SimJEB's other designs under the frozen verifier, against the peak stresses SimJEB published.

    python break-testing/simjeb.py 21 295 ...     (no numbers: all ten of simjeb_choice.py)

The surface meshes come from the authors' own site (github.com/simjeb/simjeb.github.io, data/meshes) and stay in results/, outside git.
They have no labels for bolts and pin. All designs share one frame and the same interfaces, so both are found by place: what
lies on the bolt holes and pin bores of the winner (566), whose labels are here. Published numbers: all_bracket_metadata.csv.

Fixed beforehand: loads, material, limits and zones are those of examples/ge_winner.py. Elements are 1.7 mm (as for the winner in
robustness.py, because of the memory), and larger in proportion for parts with more volume, so that the number of elements stays about the same.
Every surface is smoothed first by the package's own step for this (part.even_and_fill), because SimJEB's flat facets fake a rising stress.
"""
import csv
import json
import sys
import time
import urllib.error
import urllib.request
from pathlib import Path

import meshio
import numpy as np
from robustness import OUT, ROOT, results
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from simjeb_choice import TABLE, chosen

sys.path[:0] = [str(ROOT), str(ROOT/"examples")]
from caldera.geometry import load_geometry                                  # noqa: E402
from caldera.loads import fit_cylinder, triangle_areas                               # noqa: E402
from caldera.model import build_model                                          # noqa: E402
from caldera.part import adopt, even_and_fill                      # noqa: E402
from caldera.problem import load_problem                                       # noqa: E402
from caldera.verify import verify                                              # noqa: E402
from ge_winner import PROBLEM                                                 # noqa: E402

SITE = "https://raw.githubusercontent.com/simjeb/simjeb.github.io/HEAD/data/meshes/"
FOLDER = OUT/"simjeb"
CASES = {"vertical": "ver", "horizontal": "hor", "diagonal": "dia", "torsion": "tor"}


def surface(number):
    """The triangles SimJEB published for a design. They are the surface of the mesh that was analysed."""
    FOLDER.mkdir(parents=True, exist_ok=True)
    file = FOLDER/f"{number}.obj"
    for wait in (5, 20, 60, 0):
        if file.exists():
            break
        try:
            with urllib.request.urlopen(SITE + file.name) as f:
                file.write_bytes(f.read())
        except urllib.error.HTTPError as err:                                   # the server is busy now and then
            if not wait or err.code != 503:
                raise
            time.sleep(wait)
    X, F = [], []
    for line in file.read_text().splitlines():
        if line.startswith("v "):
            X.append([float(q) for q in line.split()[1:4]])
        elif line.startswith("f "):
            F.append([int(q.split("/")[0]) - 1 for q in line.split()[1:4]])
    return np.array(X), np.array(F)


# where bolts and pin are, measured on SimJEB's own labels of designs 566 and 510 (they agree within 0.03 mm)
BOLTS = [((0, 0, 4), (0, 0, 1), 5.28), ((0, -148.13, 4), (0, 0, 1), 5.10), ((38.07, -146.97, 4), (0, 0, 1), 5.10), ((52.04, 1.59, 4), (0, 0, 1), 5.10)]
PINS = [((-20.49, -88.98, 44.73), (-0.031, 0.9995, 0), 9.545), ((-21.355, -60.42, 44.725), (-0.030, 0.9995, 0), 9.545)]


def labels(X, F):
    """2 for the triangles of a bolt hole, 3 for a pin bore, 4 for the rest. Some designers moved a hole by a few mm, so its
    cylinder is fitted: a connected hollow wall around the usual place, of the usual radius within 10%, parallel to the usual axis."""
    tag = np.full(len(F), 4)
    n = np.cross(X[F[:, 1]] - X[F[:, 0]], X[F[:, 2]] - X[F[:, 0]])
    n /= np.maximum(np.linalg.norm(n, axis=1), 1e-300)[:, None]
    n *= np.sign(np.einsum("ij,ij->", X[F[:, 0]], np.cross(X[F[:, 1]], X[F[:, 2]])))
    for number, places in ((2, BOLTS), (3, PINS)):
        for c, axis, r in places:
            a = np.asarray(axis, float)/np.linalg.norm(axis)
            d = X[F].mean(axis=1) - c
            t = d @ a
            radial = d - t[:, None]*a
            near = np.where((np.linalg.norm(radial, axis=1) < r + 7) & (np.abs(n @ a) < 0.1) & (np.einsum("ij,ij->i", n, radial) < 0) & (np.abs(t) < 25))[0]
            f = F[near]
            if not len(f):
                continue
            i, j = np.r_[f[:, 0], f[:, 1]], np.r_[f[:, 1], f[:, 2]]
            piece = connected_components(coo_matrix((np.ones(len(i)), (i, j)), (len(X), len(X))), directed=False)[1][f[:, 0]]
            for k in np.unique(piece):
                mine = near[piece == k]
                if len(mine) < 20:
                    continue
                way, centre, radius = fit_cylinder(X, F[mine])
                e = X[np.unique(F[mine])] - centre
                off = np.abs(np.linalg.norm(e - np.outer(e @ way, way), axis=1) - radius)
                here = np.abs((X[F[mine]].mean(axis=(0, 1)) - c) @ a) < 12
                if off.max() < 0.12 and abs(radius/r - 1) < 0.1 and abs(way @ a) > 0.995 and here:
                    tag[mine] = number
    return tag


def problem_for(number, X, F):
    """The same three files as examples/ge_winner.py makes for the winner."""
    folder = FOLDER/str(number)
    folder.mkdir(exist_ok=True)
    tag = labels(X, F)
    volume = abs(np.einsum("ij,ij->", X[F[:, 0]], np.cross(X[F[:, 1]], X[F[:, 2]]))/6)
    size = round(1.7*max(1.0, (volume/76798)**(1/3)), 2)
    before = [float(triangle_areas(X, F[tag == k]).sum()) for k in (2, 3)]
    X, F, tag, P, T, skin, mark = even_and_fill(X, F, tag, size)
    groups = [mark, np.ones(len(T), int)]
    meshio.write(folder/"part.msh", meshio.Mesh(P, [("triangle", skin), ("tetra", T)], cell_data={"gmsh:physical": groups, "gmsh:geometrical": groups},
                 field_data={"domain": np.array([1, 3]), "bolt": np.array([2, 2]), "pin": np.array([3, 2]), "rest": np.array([4, 2])}),
                 file_format="gmsh22", binary=True)
    text = PROBLEM.replace("GE challenge winner (SimJEB 566)", f"SimJEB {number}").replace("winner.msh", "part.msh").replace("part_mesh_size: 1.15 mm", f"part_mesh_size: {size} mm")
    assert f"{size} mm" in text and "part.msh" in text
    (folder/"part.yaml").write_text(text, encoding="utf-8")
    return X, F, folder/"part.yaml", dict(volume=volume, size=size, bolt_area=before[0], pin_area=before[1])


def judge(number):
    t, row = time.time(), next(r for r in csv.DictReader(open(TABLE, encoding="utf-8")) if r["id"] == str(number))
    X, F = surface(number)
    X, F, file, info = problem_for(number, X, F)
    print(number, json.dumps(info), flush=True)
    problem = load_problem(file)
    model = build_model(problem, load_geometry(problem.geometry, problem.regions))
    part = adopt(model, X, F)
    v = verify(problem, part.nodes, part.tets, part.regions, model.exclude, log=lambda s: None)
    anywhere = {c: float(s.max()) for c, s in v.stress.items()}                # also where the verifier does not read: SimJEB's peak has no such zones
    moved = {c: float(np.linalg.norm(v.U[:, :, k], axis=1).max()) for k, c in enumerate(CASES)}
    done = dict(id=number, category=row["category"], published={c: float(row[f"max_{k}_stress"]) for c, k in CASES.items()},
                published_moved={c: float(row[f"max_{k}_magdisp"]) for c, k in CASES.items()}, mass_published=1000*float(row["mass"]), mass=part.mass,
                cases=results(v), whole_part_anywhere=anywhere, moved=moved, limits=v.limits, bounded=v.bounded, tets=len(part.tets), places=v.places,
                stiffness_error=v.stiffness_error, linear_error=v.linear_error, notes=v.notes, info=info, seconds=time.time() - t)
    (FOLDER/f"{number}.json").write_text(json.dumps(done, indent=1), encoding="utf-8")
    print(f"{number} done: " + "; ".join(f"{c} {done['published'][c]:.0f} -> {done['cases'].get(c, {}).get('part', {}).get('at_most', 0):.0f}" for c in CASES)
          + f"; {len(part.tets)} tets, bounded {v.bounded}, {time.time() - t:.0f} s", flush=True)


if __name__ == "__main__":
    for number in sys.argv[1:] or [r["id"] for r in chosen()]:
        if (FOLDER/f"{number}.json").exists():
            continue
        try:
            judge(number)
        except Exception as err:                                               # a design that cannot be checked is a result too
            print(f"{number} FAILED: {type(err).__name__}: {err}", flush=True)
            (FOLDER/f"{number}.failed.txt").write_text(f"{type(err).__name__}: {err}", encoding="utf-8")
