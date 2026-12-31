"""Ways to stand both brackets on the plate: size, area that needs support, and whether the first-crack spots end up on an underside.
    python break-testing/orientation.py       (after resin_test.py)"""
import json

import numpy as np
from resin_test import PRINTERS
from robustness import OUT, the_part
from scipy.spatial import cKDTree

from caldera.loads import triangle_normals
from caldera.overhang import hanging


def ways(name, part, spots):
    """The part turned about its long direction: one dict per angle. spots: the holds of resin_test.predict."""
    X, F, rows = part.vertices, part.triangles, []
    n, near = triangle_normals(X, F), cKDTree(X[F].mean(axis=1))
    across = 0 if np.ptp(X[:, 0]) > np.ptp(X[:, 1]) else 1                        # the long direction, along the feet
    for angle in (0, 15, 30, 45, 60, 75, 90):
        for sign in (1, -1):
            up = np.zeros(3)
            up[2], up[1 - across] = np.cos(np.radians(angle)), sign*np.sin(np.radians(angle))        # turned about its long direction
            a = np.eye(3)[across]
            b = np.cross(up, a)
            H = X @ np.stack([a, b, up], axis=1)
            box = np.ptp(H, axis=0)
            fits = [p for p, q in PRINTERS.items() if (np.sort(box[:2]) <= np.sort(q[:2])).all() and box[2] <= q[2] - 8]
            under = {h: round(float(-(n[near.query(r["at"])[1]] @ up)), 2) for h, r in spots.items()}     # over 0.71: needs support there
            area = hanging(X, F, [up])[0]/100
            print(f"{name:6s} {sign*angle:4d} deg  box {np.round(box).astype(int).tolist()}  support {area:5.1f} cm2  fits {fits}  underside {under}")
            rows.append(dict(degrees=sign*angle, box=np.round(box).tolist(), support_cm2=round(float(area), 1), fits=fits, underside=under))
            if angle == 0:
                break
    return rows


if __name__ == "__main__":
    spots = json.loads((OUT/"resin.json").read_text())
    for name in ("ours", "winner"):
        ways(name, the_part(name)[2], spots[name]["holds"])
