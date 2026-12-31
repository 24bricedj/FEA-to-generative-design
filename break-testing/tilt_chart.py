"""
One table and one chart: the mass of every GE bracket against the tilt of its loads that it allows.

    python break-testing/tilt_chart.py [picture.png]        needs the numbers of tilt_study.py and final_numbers.py
"""
import json
import sys
from math import ceil

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt                                                                   # noqa: E402

from folders import NUMBERS, ours                                                                 # noqa: E402

TILT, FINAL = NUMBERS/"tilt", NUMBERS/"final"
BRACKETS = {                                                     # name in final_numbers.py -> (what to call it, held at the walls of the bolt holes only)
    "ge_bracket": ("Contest version", False),
    "ge_bracket_walls": ("Contest version", True),
    "ge_254g": ("Repaired 254 g design", False),
    "ge_254g_walls": ("Repaired 254 g design", True),
    "ge_side5": ("New: 5% side force", True),
    "ge_tilt5": ("New: 5° tilt", True),
    "ge_winner": ("GE's winner", True),
}
HELD = {False: ("#257de0", "Bolts hold the walls of the holes and the flat rings"), True: ("#f47230", "Bolts hold the walls of the holes only")}
INK, MUTED, GRID = "#191919", "#666666", "#e6e6e6"


def collect(tilt=TILT, final=FINAL):
    """One row per bracket whose numbers are there: name, mass, the angle that passes and the one that does not, and the verified stress at 0, 5 and 10 degrees.
    Numbers that any other verifier or other code has found are left out."""
    read = lambda file: json.loads(file.read_text(encoding="utf-8")) if file.exists() else {}
    numbers, rows = {n: v for n, v in read(final/"numbers.json").items() if ours(v)}, []
    for name, (title, walls) in BRACKETS.items():
        known, found, mass = numbers.get(name), read(tilt/f"allowed_{name}.json"), []
        if ours(found):
            mass.append(found["mass"])
        elif known and not all(q["met"] for q in known["limits"] if q["name"].startswith("max_stress")):
            found = dict(mass=known["mass"], passes=None, fails=0.0)          # it misses a limit with its loads as planned, so no tilt is allowed
        else:
            continue
        at = {}
        for angle in (0, 5, 10):
            one = read(tilt/f"{name}_{angle}.json")
            if ours(one):
                at[angle] = one["stress"]
                mass.append(one["mass"])
            elif angle == 0 and known:
                at[0] = [(q["name"], q["value"], q["limit"], q["met"]) for q in known["limits"] if q["name"].startswith("max_stress")]
        if known and name != "ge_winner":                                     # the tilt study fills GE's winner with larger elements, which adds 0.2 g
            mass.append(known["mass"])
        if mass and max(mass) - min(mass) > 1e-6*max(mass):
            raise SystemExit(f"{name}: its numbers belong to parts of {min(mass):.1f} and {max(mass):.1f} g")
        rows.append(dict(name=name, title=title, walls=walls, mass=found["mass"], passes=found["passes"], fails=found["fails"], at=at))
    return rows


def table(rows):
    lines = ["| Bracket | Bolts hold | Mass | Allowed tilt | As planned: part, bolts | Tilted by 5° | Tilted by 10° |", "|---|---|---|---|---|---|---|"]
    for r in rows:
        cells = []
        for angle in (0, 5, 10):
            stress = r["at"].get(angle)
            cells.append(", ".join(f"{ceil(v)}" if ok else f"**{ceil(v)}**" for _, v, _, ok in stress) if stress else "–")       # rounded up: they are upper bounds
        allowed = "none: it misses a limit without any tilt" if r["passes"] is None else f"**{r['passes']:.1f}°** (not {r['fails']:.1f}°)" if r["fails"] < 90 else f"more than {r['passes']:.0f}°"
        lines.append(f"| {r['title']} | {'walls' if r['walls'] else 'walls and rings'} | {r['mass']:.1f} g | {allowed} | " + " | ".join(cells) + " |")
    return "\n".join(lines)


def chart(rows, file, title):
    plt.rcParams.update({"font.family": ["Segoe UI", "DejaVu Sans"], "font.size": 11, "axes.edgecolor": GRID, "text.color": INK, "axes.labelcolor": MUTED, "xtick.color": MUTED, "ytick.color": MUTED})
    fig, ax = plt.subplots(figsize=(9, 5.4), dpi=160)
    masses, top = [r["mass"] for r in rows], max([r["passes"] or 0 for r in rows])
    ax.set_xlim(-0.03*max(top, 3), 1.32*max(top, 3))
    ax.set_ylim(min(masses) - 18, max(masses) + 18)
    ax.grid(color=GRID, lw=0.8)
    ax.set_axisbelow(True)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    ax.tick_params(length=0)
    for r in rows:
        color, x = HELD[r["walls"]][0], r["passes"] or 0.0
        fails = r["passes"] is None
        ax.plot(x, r["mass"], "o", ms=11, mfc="white" if fails else color, mec=color if fails else "white", mew=2, clip_on=False, zorder=3)
        beside = any(0 < (q["passes"] or 0.0) - x < 2 and abs(q["mass"] - r["mass"]) < 3 for q in rows)       # another point stands where the title ends
        ax.annotate(r["title"], (x, r["mass"]), xytext=(11, 7 if beside else 1), textcoords="offset points", va="bottom", color=INK, fontsize=11)
        ax.annotate(f"{r['mass']:.0f} g" + ("" if fails else f", {x:.1f}°"), (x, r["mass"]), xytext=(11, -2), textcoords="offset points", va="top", color=MUTED, fontsize=10)
    ax.set_xlabel("Largest tilt of the loads that the bracket still passes, towards any side (degrees)", labelpad=8)
    ax.set_ylabel("Mass (g)", labelpad=8)
    ax.set_title(title, loc="left", fontsize=14, fontweight="semibold", pad=46)
    keys = [plt.Line2D([], [], marker="o", ls="", ms=9, mfc=c, mec="white", label=t) for c, t in HELD.values()]
    keys.append(plt.Line2D([], [], marker="o", ls="", ms=8, mfc="white", mec=MUTED, mew=1.6, label="Hollow: misses a limit without any tilt"))
    ax.legend(handles=keys, loc="lower left", bbox_to_anchor=(-0.012, 1.0), ncols=3, frameon=False, fontsize=9.5, labelcolor=MUTED, handletextpad=0.2, columnspacing=1.4)
    fig.savefig(file, bbox_inches="tight", pad_inches=0.25, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    rows = collect()
    print(table(rows))
    if len(sys.argv) > 1:
        chart(rows, sys.argv[1], sys.argv[2] if len(sys.argv) > 2 else "Mass against the tilt of the loads that each GE bracket allows")
