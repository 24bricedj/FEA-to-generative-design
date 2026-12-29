"""
The two pictures of HEAT_REPORT.md, from results that are there already:

    python break-testing/heated_plate_study.py       -> results/heated_plate_study/layouts.npz
    python -m caldera run examples/heated_plate.yaml -o results/heated_plate
    python break-testing/heat_bracket_study.py       -> results/heat_bracket_study/bracket.npz
    python break-testing/heat_pictures.py            -> images/heated_plate.png, images/heat_bracket.png

Everything in them is calculated and nothing is tested. The parts are our own.
"""
import json
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt                                      # noqa: E402
import numpy as np                                                   # noqa: E402
import pyvista as pv                                                 # noqa: E402
from matplotlib.colors import LinearSegmentedColormap                # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from caldera.mesh import boundary_faces                              # noqa: E402

INK, DIM, OVER, UNREAD = "#1f1f1f", "#5f5f5f", "#dc3c3d", "#dcdcdc"
WARM = LinearSegmentedColormap.from_list("warm", ["#fde6d3", "#f5ab72", "#e2711d", "#a84a08", "#5c2600"])          # one hue for the temperature
COOL = LinearSegmentedColormap.from_list("cool", ["#cce3fd", "#84b9f3", "#338ced", "#1b64be", "#0e3d7e"])          # and one for the stress
GREY = LinearSegmentedColormap.from_list("grey", ["#ffffff", "#8a8a8a", "#1f1f1f"])
plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Segoe UI", "DejaVu Sans"], "font.size": 10, "text.color": INK, "axes.edgecolor": DIM, "xtick.color": DIM, "ytick.color": DIM})


def seen(X, T, value, cmap, top, low, look, over=None):
    """The surface of a part from one side, coloured by a value at its nodes. Straight projection, so the picture has the shape of the part."""
    F = boundary_faces(np.asarray(T))[0]
    used, f = np.unique(F, return_inverse=True)
    q = pv.Plotter(off_screen=True, window_size=(1500, 1500))
    q.set_background("white")
    q.add_mesh(pv.PolyData(np.asarray(X)[used], np.c_[np.full(len(F), 3), f.reshape(-1, 3)].ravel()), scalars=np.asarray(value)[used], cmap=cmap, clim=(low, top), above_color=over, nan_color=UNREAD, show_scalar_bar=False,
               smooth_shading=True, ambient=0.45, diffuse=0.6, specular=0.0)
    q.enable_parallel_projection()
    q.camera_position = [(X.mean(axis=0) - 500*np.array(look)).tolist(), X.mean(axis=0).tolist(), (0, 1, 0) if look[2] else (0, 0, 1)]
    q.camera.parallel_scale = 0.52*np.ptp(X, axis=0).max()
    img = q.screenshot(return_img=True)
    q.close()
    there = np.argwhere((img < 250).any(axis=2))
    (a, b), (c, d) = there.min(axis=0), there.max(axis=0)
    return img[a:c + 1, b:d + 1]


def clean(ax):
    ax.set_xticks([]), ax.set_yticks([])
    for s in ax.spines.values():
        s.set_visible(False)


def plate():
    q, s = np.load(ROOT/"results/heated_plate_study/layouts.npz"), json.loads((ROOT/"results/heated_plate_study/study.json").read_text(encoding="utf-8"))
    v, r = pv.read(ROOT/"results/heated_plate/part.vtu"), json.loads((ROOT/"results/heated_plate/summary.json").read_text(encoding="utf-8"))
    fig, ax = plt.subplots(1, 3, figsize=(13.2, 5.0), gridspec_kw={"width_ratios": [1, 1, 1.2], "wspace": 0.08})
    for a, name, title in ((ax[0], "published", "Liu and Tovar 2014, their algorithm on one layer"), (ax[1], "caldera", "CALDERA, for the same highest temperature")):
        a.imshow(q[name][:, ::-1], cmap=GREY, vmin=0, vmax=1, interpolation="nearest", origin="lower", extent=(0, 40, 0, 40))
        a.plot([0, 0], [18, 22], color="#1b64be", lw=6, solid_capstyle="butt", clip_on=False)
        a.set_title(title, loc="left", fontsize=10.5, color=INK)
        a.set_xlabel(f"{100*s[name]['share']:.0f}% of the plate, cooled at the blue edge", loc="left", color=DIM)
        a.set_xticks([]), a.set_yticks([])
        for k in a.spines.values():
            k.set_color("#c8c8c8")
    T = v.cells_dict[10] if 10 in v.cells_dict else v.cells.reshape(-1, 5)[:, 1:]
    warm, hot = v.point_data["temperature (°C)"], r["heat"]["highest_temperature"]
    ax[2].imshow(seen(np.asarray(v.points, float), T, warm, WARM, 80, 20, (0, 0, -1)))
    clean(ax[2])
    ax[2].set_title("The finished plate with 25 hot pins", loc="left", fontsize=10.5)
    ax[2].set_xlabel(f"{r['mass_g']:.1f} g, at most {hot['at_most']:.1f} °C. The bolt on the left is held at 20 °C" if "mass_g" in r else "", loc="left", color=DIM)
    bar = fig.colorbar(plt.cm.ScalarMappable(plt.Normalize(20, 80), WARM), ax=ax[2], fraction=0.035, pad=0.03)
    bar.set_label("°C", color=DIM), bar.outline.set_visible(False)
    fig.text(0.125, 0.02, "Calculated, not tested. Left and middle: density of the optimizer, black is material. Right: finished part, checked on two meshes and not verified.", color=DIM, fontsize=9)
    fig.savefig(ROOT/"images"/"heated_plate.png", dpi=130, bbox_inches="tight", facecolor="white")


def bracket():
    q, s = np.load(ROOT/"results/heat_bracket_study/bracket.npz"), json.loads((ROOT/"results/heat_bracket_study/study.json").read_text(encoding="utf-8"))
    rows = (("heat_bracket_cold", "designed for the force alone", "Designed for the force alone"), ("heat_bracket", "designed for force and heat", "Designed for force and heat"))
    limit = {x["name"].split(" (")[0]: x["limit"] for x in s[rows[0][1]]["limits"]}
    top = 5*np.ceil(max(s[k]["highest_temperature"]["value"] for _, k, _ in rows)/5)
    fig, ax = plt.subplots(2, 2, figsize=(12.4, 7.4), gridspec_kw={"wspace": 0.12, "hspace": 0.2})
    for (name, key, title), line in zip(rows, ax):
        X, T, t, load = q[f"{name} X"], q[f"{name} T"], s[key]["highest_temperature"], s[key]["highest_stress"]["running"]
        line[0].imshow(seen(X, T, q[f"{name} temperature"], WARM, top, 20, (0, 1, 0)))
        line[1].imshow(seen(X, T, q[f"{name} stress running"], COOL, limit["max_stress"], 0, (0, 1, 0), over=OVER))
        for a, text in ((line[0], f"at most {t['value']:.1f} °C (limit {limit['max_temperature']:g})"), (line[1], f"at most {load['value']:.0f} MPa (limit {limit['max_stress']:g})")):
            clean(a)
            a.set_title(f"{title}, {s[key]['mass_g']:.1f} g", loc="left", fontsize=10.5)
            a.set_xlabel(text, loc="left", color=DIM)
    for a, cmap, low, high, unit in ((ax[:, 0], WARM, 20, top, "°C"), (ax[:, 1], COOL, 0, limit["max_stress"], "von Mises, MPa")):
        bar = fig.colorbar(plt.cm.ScalarMappable(plt.Normalize(low, high), cmap), ax=list(a), fraction=0.03, pad=0.02)
        bar.set_label(unit, color=DIM), bar.outline.set_visible(False)
    fig.text(0.125, 0.03, "Both under the same 8 kN and 40 W. Red: above the limit. Grey: not judged, within 3 mm of a surface that is held or loaded.\n"
             "Calculated, not tested. Checked on two meshes and not verified: the verifier does not know heat.", color=DIM, fontsize=9)
    fig.savefig(ROOT/"images"/"heat_bracket.png", dpi=130, bbox_inches="tight", facecolor="white")


if __name__ == "__main__":
    plate()
    bracket()
