"""
The engine mount as 20 small GLB files, for a page where scrolling moves through the steps of the optimizer.

    .venv/Scripts/python films/glb.py                results/content/glb/step_00.glb ... step_19.glb and steps.json

All files share one coordinate system (metres, y up, the middle of the design space at 0), so a page can swap one for the next. The last one is the finished part.
steps.json has the grams for every step. All of them are calculated.
"""
import json

import numpy as np
import pyvista as pv
import trimesh

from scenes import CONTENT, EXAMPLES, RUNS, rounds, skin, summary
from surfaces import Shapes, pace, zone_of

STEPS, TRIANGLES, MOST = 20, 20_000, 10e6                       # files, triangles in each, bytes in all


def small(X, F, middle):
    m = pv.PolyData.from_regular_faces(X, F)
    if len(F) > TRIANGLES:
        m = m.decimate(1 - TRIANGLES/len(F))
    m = m.compute_normals(split_vertices=True, feature_angle=32, consistent_normals=False)       # split at sharp edges, or a viewer shades them round
    steel = trimesh.visual.material.PBRMaterial(name="metal", baseColorFactor=[200, 204, 210, 255], metallicFactor=1.0, roughnessFactor=0.35)
    return trimesh.Trimesh((np.asarray(m.points) - middle)/1000, m.regular_faces, vertex_normals=np.asarray(m.point_data["Normals"]), process=False,
                           visual=trimesh.visual.TextureVisuals(material=steel))


def main(run="engine_mount"):
    zone, m = zone_of(EXAMPLES/f"{run}.yaml")
    S, out, steps = Shapes(*rounds(run), zone=zone, fine=True), CONTENT/"glb", []
    middle = (m.nodes.min(axis=0) + m.nodes.max(axis=0))/2
    out.mkdir(parents=True, exist_ok=True)
    for k, t in enumerate(pace(S, STEPS)):
        if k < STEPS - 1:
            X, F, _, mass = S.at(t)
        else:
            (X, F, _), mass = skin(RUNS/run/"part.vtu"), summary(run)["mass_g"]
        file = out/f"step_{k:02d}.glb"
        file.write_bytes(small(X, F, middle).export(file_type="glb"))
        steps.append(dict(file=file.name, grams=round(mass, 1), step=int(round(t)), finished=k == STEPS - 1))
        print(f"{file.name}: {mass:.1f} g, {file.stat().st_size/1e6:.2f} MB")
    total = sum((out/s["file"]).stat().st_size for s in steps)
    (out/"steps.json").write_text(json.dumps(dict(part=run, unit="m", up="y", note="Calculated, not printed yet", steps=steps), indent=1), encoding="utf-8")
    print(f"{total/1e6:.1f} MB in all, in {out}")
    if total > MOST:
        raise SystemExit("more than 10 MB: take fewer triangles")


if __name__ == "__main__":
    main()
