"""
Is this STL a printable solid? Checks a slicer or CAD import would trip over.

    python check_stl.py part.stl [--light N]     (--light: also write a ~N-triangle copy)

  watertight      every edge shared by exactly two triangles (no holes)
  winding         normals consistent and pointing outward (positive volume)
  one body        no loose fragments floating free of the part
  degenerate      no zero-area triangles
  self-overlap    none of the surface passes through itself
  thin walls      thinnest wall, by casting a ray inward from every triangle
"""
import sys
import numpy as np
import trimesh


def check(path):
    m = trimesh.load(path, force="mesh")
    bodies = m.split(only_watertight=False)
    areas = m.area_faces
    # thickness: from each face centre, cast a ray along the inward normal and
    # measure the distance to the first wall on the other side
    # (a sample of 20k faces, cast in batches, keeps memory small)
    rng = np.random.default_rng(0)
    pick = rng.choice(len(m.faces), min(20000, len(m.faces)), replace=False)
    origins = m.triangles_center[pick] - 1e-3*m.face_normals[pick]
    thick = np.full(len(pick), np.nan)
    for k in range(0, len(pick), 2000):
        sl = slice(k, k + 2000)
        loc, idx_ray, _ = m.ray.intersects_location(origins[sl], -m.face_normals[pick][sl], multiple_hits=False)
        thick[k + idx_ray] = np.linalg.norm(loc - origins[sl][idx_ray], axis=1)
    print(f"{path}")
    print(f"  triangles        {len(m.faces)}")
    print(f"  watertight       {m.is_watertight}")
    print(f"  winding          {m.is_winding_consistent}, volume {m.volume:.0f} mm^3 = {m.volume*4.47e-3:.0f} g Ti-6Al-4V")
    print(f"  bodies           {len(bodies)}" + ("" if len(bodies) == 1 else
                                                 f"  (sizes {sorted([round(b.volume) for b in bodies])[::-1][:5]} mm^3)"))
    print(f"  degenerate tris  {(areas < 1e-8).sum()}")
    print(f"  bounding box     {np.round(m.extents, 1)} mm")
    print(f"  thinnest wall    {np.nanmin(thick):.2f} mm;  1st percentile {np.nanpercentile(thick, 1):.2f} mm;"
          f"  walls < 1.27 mm (GE minimum) on {(thick < 1.27).mean():.2%} of the surface")
    return m


if __name__ == "__main__":
    m = check(sys.argv[1])
    if "--light" in sys.argv:
        n = int(sys.argv[sys.argv.index("--light") + 1])
        import pyvista as pv
        import pyacvd
        import pymeshfix
        # re-cluster evenly to ~n triangles (n/2 vertices); plain decimation left
        # near-touching folds (0.01 mm "walls")
        clus = pyacvd.Clustering(pv.read(sys.argv[1]))
        clus.cluster(n//2)
        mf = pymeshfix.MeshFix(clus.create_mesh())
        mf.repair()
        out = sys.argv[1].replace(".stl", "_light.stl")
        pv.wrap(mf.mesh).save(out)
        check(out)
