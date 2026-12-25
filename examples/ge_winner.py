"""
The winner of GE's bracket challenge as a problem for `caldera verify`, so that it is judged exactly
like a part of our own.

    python examples/ge_winner.py               -> results/ge_winner/winner.stl, winner.msh, winner.yaml
    caldera verify results/ge_winner/winner.stl results/ge_winner/winner.yaml

It needs 566.vtk and 566.csv from the SimJEB dataset in phase8-ge-benchmark/data. They are licensed
and not in this repository. Design 566 is by M Arie Kurniawan. Everything stays in SimJEB's frame,
where the pin lies along y.
"""
import csv
import sys
from pathlib import Path

import meshio
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from caldera.mesh import boundary_faces               # noqa: E402
from caldera.part import write_stl                    # noqa: E402

BOLT, PIN = 2, 3                                      # SimJEB's numbers for the surfaces

PROBLEM = """name: GE challenge winner (SimJEB 566), checked like our own parts
geometry: {file: winner.msh}
material: {name: Ti-6Al-4V, E: 113.8 GPa, nu: 0.342, density: 4.47 g/cm^3, yield: 903}
regions: {bolts: {group: bolt}, pin: {group: pin}}
supports: [{region: bolts, fix: xyz}]
load_cases:                               # GE's loads
  vertical: [{region: pin, force: [0, 0, 8000 lbf], spread: equal}]
  horizontal: [{region: pin, force: [-8500 lbf, 0, 0], spread: equal}]
  diagonal: [{region: pin, force: {size: 9500 lbf, direction: [-0.6691306, 0, 0.7431448]}, spread: equal}]
  torsion: [{region: pin, moment: [0, 0, 5000 lbf*in], spread: equal}]
objective: mass
constraints: {max_stress: 706}
stress:
  exclude: 3
  joints: [{region: bolts, within: 10, max_stress: 600}]      # the same rule as in ge_bracket.yaml
settings: {part_mesh_size: 1.15 mm}                           # as for our part. The winner's own mesh is finer (0.92 mm)
"""


def make(data=ROOT/"phase8-ge-benchmark"/"data", out=ROOT/"results"/"ge_winner"):
    """Write the three files. Returns the path of the problem file."""
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    mesh = meshio.read(Path(data)/"566.vtk")
    X, T = mesh.points, mesh.cells_dict["tetra"].astype(np.int64)
    with open(Path(data)/"566.csv", newline="") as f:
        rows = csv.reader(f)
        column = next(rows).index("surf")
        surface = np.array([float(row[column] or "nan") for row in rows])
    faces = boundary_faces(T)[0]
    tag = np.full(len(faces), 4)
    for number in (BOLT, PIN):                        # a triangle belongs to a surface if all of its corners do
        tag[(surface[faces] == number).all(axis=1)] = number
    groups = [tag, np.ones(len(T), int)]
    meshio.write(out/"winner.msh", meshio.Mesh(X, [("triangle", faces), ("tetra", T)],
                                               cell_data={"gmsh:physical": groups, "gmsh:geometrical": groups},
                                               field_data={"domain": np.array([1, 3]), "bolt": np.array([BOLT, 2]),
                                                           "pin": np.array([PIN, 2]), "rest": np.array([4, 2])}),
                 file_format="gmsh22", binary=True)
    write_stl(out/"winner.stl", X, faces)
    (out/"winner.yaml").write_text(PROBLEM, encoding="utf-8")
    return out/"winner.yaml"


if __name__ == "__main__":
    print(make())
