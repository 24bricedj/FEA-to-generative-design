"""
What is in each film: from the recordings (results/content/recordings) to one folder per film with surfaces, colors, words and the timeline (results/content/shapes).

    .venv/Scripts/python films/scenes.py mount_grows plate_grows mount_loads brackets     prepare these films (a minute or two each)
    blender -b -P films/film.py -- results/content/shapes/plate_grows                     render one

Only our own examples are in here, and no shape of GE or SimJEB: their license is non-commercial.
Every number in a film is calculated. The grams are those of the design in the optimizer while it grows, and those of the finished part at the end.
"""
import json
import os
import sys
from multiprocessing import Pool
from pathlib import Path

import matplotlib
import numpy as np
import pyvista as pv
from PIL import Image
from scipy.spatial import cKDTree

HERE = Path(__file__).resolve()
sys.path[:0] = [str(HERE.parent), str(HERE.parents[1]), str(HERE.parents[1]/"break-testing")]
from folders import RESULTS                                     # noqa: E402
from surfaces import Shapes, note, pace, write, zone_of                   # noqa: E402

CONTENT = RESULTS/"content"
RUNS, OUT, EXAMPLES = CONTENT/"recordings", CONTENT/"shapes", HERE.parents[1]/"examples"
RATE, GROW, HOLD, FADE = 30, 285, 90, 16                                  # pictures per second, pictures for the growing and for the finished part: 12.5 s
LINE = "Calculated, not printed yet"
GREY, GOLD = (0.62, 0.66, 0.72), (1.0, 0.80, 0.45)
GT3 = {"gt3_upright": RESULTS/"gt3"/"run2", "gt3_upright_grip18": RESULTS/"gt3_grip18"/"run1"}
GRIP18 = "Tire grip 1.8 is an estimate. Surface shot peened", "Calculated, not printed yet"
UPRIGHT = {"y": [[1, 0, 0], [0, 0, -1], [0, 1, 0]],             # which axis of the drawing points up. Rows: x, y (away from the camera), z (up) of the film
           "z": [[1, 0, 0], [0, 1, 0], [0, 0, 1]],
           "plate": [[0, -1, 0], [0, 0, -1], [1, 0, 0]]}        # the heated plate: its long side up, the cold bolt at the bottom, its face to the camera


def color(value, low, high, name):
    """Colors as Blender wants them: linear, not sRGB."""
    c = matplotlib.colormaps[name](np.clip((np.asarray(value, float) - low)/(high - low), 0, 1))[:, :3]
    return np.where(c <= 0.04045, c/12.92, ((c + 0.055)/1.055)**2.4).astype(np.float32)


def words(text, at, size, first=0, last=GROW + HOLD, **more):
    return {"text": text, "at": at, "size": size, "from": int(first), "to": int(last), **more}


def counting(masses, last_mass, at, size, **more):
    """The grams, one text for as long as the number stays the same."""
    shown = [f"{m:.0f} g" for m in masses] + [f"{last_mass:.1f} g"]*HOLD
    starts = [k for k in range(len(shown)) if k == 0 or shown[k] != shown[k - 1]] + [len(shown)]
    return [words(shown[a], at, size, a, b, bold=True, **more) for a, b in zip(starts, starts[1:])]


def legend(folder, name, low, high, line=1545):
    """A bar with the colors of the field, as a picture in the size of the film. Its two numbers are words."""
    im = np.zeros((1920, 1080, 4), np.uint8)
    im[line - 9:line + 9, 290:790] = (255*matplotlib.colormaps[name](np.linspace(0, 1, 500))[None]).astype(np.uint8)
    Image.fromarray(im).save(folder/"bar.png")
    y = 1 - line/1920
    return [words(low, (0.20, y), 34, color=GREY, row=1), words(high, (0.82, y), 34, color=GREY, row=2)]


def fresh(name):
    folder = OUT/name
    if folder.exists():                                          # only what this script and film.py have made
        for f in [*folder.glob("*.npz"), *folder.glob("*.json"), *folder.glob("bar.png"), *folder.glob("pictures/*.png"), *folder.glob("test/*.png")]:
            f.unlink()
    folder.mkdir(parents=True, exist_ok=True)
    return folder


def skin(vtu, *fields):
    """The surface of a finished part and its fields there."""
    s = pv.read(vtu).extract_surface(algorithm="dataset_surface").triangulate()
    return np.asarray(s.points), s.faces.reshape(-1, 4)[:, 1:], [np.asarray(s.point_data[f]) for f in fields]


def home(run):
    """The results folder of a run. The upright of the race car was no run for a film, so it has its own place."""
    return GT3[run] if run in GT3 else RUNS/run


def summary(run):
    return json.loads((home(run)/"summary.json").read_text(encoding="utf-8"))


def rounds(run):
    """The recordings that led to the part that was delivered."""
    return sorted((home(run)/"frames").glob("round*"), key=lambda f: int(f.name[5:]))


def part(name, X, stand, place=(0, 0, 0)):
    lo, hi = X.min(axis=0), X.max(axis=0)
    return dict(name=name, centre=((lo + hi)/2).tolist(), stand=UPRIGHT[stand], place=list(place), shapes=[]), np.linalg.norm(hi - lo)/2


def swing(first, last, pictures):
    """A slow turn that starts and ends gently."""
    t = np.linspace(0, 1, pictures)
    return (first + (last - first)*(0.75*t + 0.25*t*t*(3 - 2*t))).tolist()


def closer(last):
    """The camera moves in while the block turns into a smaller part."""
    t = np.clip((np.arange(GROW + HOLD) - 90)/(GROW - 90), 0, 1)
    return (1 + (last - 1)*t*t*(3 - 2*t)).tolist()


def one(job):
    folder, tag, k, t, field, scale = job
    X, F, value, mass = SHAPES.at(t, field)
    write(folder, f"{tag}{k:04d}", X, F, color(value, *scale) if scale else None)
    return mass, SHAPES.heavier[round(float(t), 3)]


def begin(shapes):
    global SHAPES
    SHAPES = shapes
    if os.name == "nt":                                          # the computer may have something more important to do
        import ctypes
        ctypes.windll.kernel32.SetPriorityClass(ctypes.windll.kernel32.GetCurrentProcess(), 0x4000)


def grows(folder, run, tag, zone, field=None, scale=None, change=None):
    """The surfaces of a design that grows. Returns the file for every picture, and the grams.

    scale: (low, high, name) of the colors of `field`. change: a function that adds something to the steps first."""
    S = Shapes(*rounds(run), zone=zone, fine=True)
    if change:
        change(S)
    jobs = [(folder, tag, k, t, field, scale) for k, t in enumerate(pace(S, GROW))]
    with Pool(4, begin, (S,)) as pool:
        masses, more = np.array(pool.map(one, jobs, chunksize=4)).T
    print(f"{run}: {len(S.steps)} steps, {masses[0]:.1f} to {masses[-1]:.1f} g. To stay in one piece the shape is up to {100*more.max():.0f}% heavier than the number, "
          f"and in {100*(more > 0.02).mean():.0f}% of the pictures by more than 2%", flush=True)
    return [f"{tag}{k:04d}.npz" for k in range(GROW)], masses.tolist()


def finish(folder, tag, X, F, T, scale):
    """The finished part for the last pictures. The optimizer reads warmer than the check of the part, because its grey elements conduct badly. So the colors go over in half a second."""
    with np.load(folder/f"{tag}{GROW - 1:04d}.npz") as z:
        before = z["color"][cKDTree(z["X"]).query(X)[1]]
    after = color(T, *scale)
    for q in range(FADE + 1):
        write(folder, f"{tag}end{q:02d}", X, F, before + (after - before)*q/FADE)
    return [f"{tag}end{min(q, FADE):02d}.npz" for q in range(HOLD)]


def mount_grows():
    """The engine mount: from the solid block to the finished part."""
    folder, (zone, m) = fresh("mount_grows"), zone_of(EXAMPLES/"engine_mount.yaml")
    files, masses = grows(folder, "engine_mount", "a", zone)
    X, F, _ = skin(RUNS/"engine_mount"/"part.vtu")
    write(folder, "end", X, F)
    p, r = part("mount", m.nodes, "y")
    p["shapes"] = files + ["end.npz"]*HOLD
    note(folder, pictures=GROW + HOLD, scale=0.98/r, look_down=17, turn=swing(-58, 40, GROW + HOLD), zoom=closer(1.2), parts=[p],
         words=[*counting(masses, summary("engine_mount")["mass_g"], (0.5, 0.86), 130, row=3), words("engine mount, three loads", (0.5, 0.79), 44, color=GREY, row=4),
                words(LINE, (0.5, 0.155), 44, color=GOLD, row=5)])


def below(lines, size, last):
    """One line under the picture, or two."""
    lines = [lines] if isinstance(lines, str) else lines
    return [words(t, (0.5, 0.155 - 0.027*k), size, 0, last, color=GOLD, row=5 + k) for k, t in enumerate(lines)]


def gt3_grows(film="gt3_grows", run="gt3_upright", cases="five", line="Loads rest on estimates. Calculated, not printed yet"):
    """The front upright of a race car: from the solid block to the finished part. Its loads rest on estimates."""
    folder, (zone, m) = fresh(film), zone_of(EXAMPLES/f"{run}.yaml")
    files, masses = grows(folder, run, "a", zone)
    X, F, _ = skin(home(run)/"part.vtu")
    write(folder, "end", X, F)
    p, r = part("upright", m.nodes, "z")
    p["shapes"] = files + ["end.npz"]*HOLD
    note(folder, pictures=GROW + HOLD, scale=0.98/r, look_down=14, turn=swing(-68, 32, GROW + HOLD), zoom=closer(1.12), parts=[p],
         words=[*counting(masses, summary(run)["mass_g"], (0.5, 0.86), 130, row=3), words(f"race car upright, {cases} load cases", (0.5, 0.79), 44, color=GREY, row=4),
                *below(line, 38, GROW + HOLD)])


def plate_grows():
    """The heated plate: the branches grow, colored by temperature."""
    folder, (zone, m), scale = fresh("plate_grows"), zone_of(EXAMPLES/"heated_plate.yaml"), (20, 80, "plasma")
    files, masses = grows(folder, "heated_plate", "a", zone, "temperature", scale)
    X, F, (T,) = skin(RUNS/"heated_plate"/"part.vtu", "temperature (°C)")
    p, r = part("plate", m.nodes, "plate")
    p["shapes"] = files + finish(folder, "a", X, F, T, scale)
    note(folder, pictures=GROW + HOLD, scale=1.17/r, look_down=8, turn=swing(-34, 30, GROW + HOLD), parts=[p], bar=True,
         words=[*counting(masses, summary("heated_plate")["mass_g"], (0.5, 0.86), 130, row=3), words("25 hot pins, one cold bolt", (0.5, 0.79), 44, color=GREY, row=4),
                words(LINE, (0.5, 0.155), 44, color=GOLD, row=5), *legend(folder, "plasma", "20 °C", "80 °C")])


def mount_loads():
    """The finished engine mount with its three loads."""
    loads("mount_loads", "engine_mount", "pin", "y", 300, (13, 33/30e3, 1.7), LINE, scale=1.14, look_down=18, first=-50, last=40)


def gt3_loads():
    """The finished upright: cornering, braking, a kerb and steering. The load of the inner wheel is a tenth of that and not shown."""
    loads("gt3_loads", "gt3_upright", "bearing", "z", 160, (75, 150/20e3, 6.5), "Loads rest on estimates. Calculated, not printed yet", scale=1.08, look_down=14, first=-62, last=30, skip=("inner",), small=38, turning={"steering": 900})


def gt3_grip18_grows():
    """The same for the upright that is made for a grip of 1.8."""
    gt3_grows("gt3_grip18_grows", "gt3_upright_grip18", "six", GRIP18)


def gt3_grip18_loads():
    """Cornering, braking, both at 70% and steering. The kerb and the inner wheel are the small ones here."""
    loads("gt3_grip18_loads", "gt3_upright_grip18", "bearing", "z", 160, (75, 150/25e3, 6.5), GRIP18, scale=1.08, look_down=14, first=-62, last=30, skip=("inner", "kerb"), small=38, turning={"steering": 900})


def loads(film, run, where, stand, top, arrow, line, scale, look_down, first, last, skip=(), small=44, turning={}):          # noqa: B006
    """A finished part: its loads pull one after the other. The model is linear, so half the load means half the stress. The arrows are as long as the forces are large.
    arrow: how far from the middle of the region `where` it starts (mm), mm for every N, half its thickness. top: the stress limit, MPa.
    turning: {case: N m}, a moment that no arrow shows but that decides the case."""
    folder, (_, m) = fresh(film), zone_of(EXAMPLES/f"{run}.yaml")
    each, levels, gentle = 120, 40, lambda t: t*t*(3 - 2*t)
    share = np.r_[gentle(np.linspace(0, 1, 36)), np.ones(50), gentle(np.linspace(1, 0, 24)), np.zeros(10)]
    pin, shapes, arrows, text = m.regions[where], [], [], []
    middle = np.mean(pin.pieces(m.nodes), axis=0)
    shown = [c for c in m.cases if c not in skip]
    X, F, stress = skin(home(run)/"part.vtu", *(f"stress {c} (MPa)" for c in shown))
    for i, case in enumerate(shown):
        force = m.F[:, list(m.cases).index(case)].reshape(-1, 3).sum(axis=0)
        size, way = np.linalg.norm(force), force/np.linalg.norm(force)
        for q in range(levels + 1):
            write(folder, f"{case}{q:02d}", X, F, color(stress[i]*q/levels, 0, top, "turbo"))
        for a in share:
            shapes.append(f"{case}{round(a*levels):02d}.npz")
            arrows.append({"from": (middle + arrow[0]*way).tolist(), "way": way.tolist(), "length": arrow[1]*size*a} if a > 0.02 else None)
        text.append(words(f"{case}: {size/1e3:.0f} kN" + (f" and {turning[case]} N·m" if case in turning else ""), (0.5, 0.79), 54, i*each, (i + 1)*each, color=(1.0, 0.62, 0.35), row=4))
    p, r = part(run, m.nodes, stand)
    p["shapes"] = shapes
    n = len(shapes)
    note(folder, pictures=n, scale=scale/r, look_down=look_down, turn=swing(first, last, n), parts=[p], arrows=arrows, arrow_thick=arrow[2], bar=True,
         words=[words(f"{summary(run)['mass_g']:.1f} g", (0.5, 0.86), 130, 0, n, bold=True, row=3), *text, *below(line, small, n),
                *[{**w, "to": n} for w in legend(folder, "turbo", "0", f"{top} MPa")]])


def brackets():
    """The same bracket designed twice, for its force alone (above) and for force and heat (below), both colored by the temperature that they have with the heat."""
    folder, (zone, warm), scale = fresh("brackets"), zone_of(EXAMPLES/"heat_bracket.yaml"), (20, 52, "plasma")
    study = json.loads((RUNS/"heat_bracket_study"/"study.json").read_text(encoding="utf-8"))

    def heated(S):
        """Nobody told the first design about the heat. This is how warm it gets all the same."""
        for s, f in zip(S.steps, S.files):
            with np.load(f) as z:
                s["temperature"] = S.finer(warm.warmth.zero + warm.warmth.temperatures(z["density"].astype(float)))
    parts, text = [], []
    with np.load(RUNS/"heat_bracket_study"/"bracket.npz") as z:
        for tag, run, what, name, high, row in (("a", "heat_bracket_cold", "designed for the force alone", "designed for force alone", 0.74, 3), ("b", "heat_bracket", "designed for force and heat", "designed for force and heat", -0.74, 5)):
            files, masses = grows(folder, run, tag, zone, "temperature", scale, heated if tag == "a" else None)
            s = pv.UnstructuredGrid({pv.CellType.TETRA: z[f"{run} T"]}, z[f"{run} X"])
            s.point_data["T"] = z[f"{run} temperature"]
            s = s.extract_surface(algorithm="dataset_surface").triangulate()
            p, r = part(run, warm.nodes, "z", (0, 0, high))
            p["shapes"] = files + finish(folder, tag, np.asarray(s.points), s.faces.reshape(-1, 4)[:, 1:], np.asarray(s.point_data["T"]), scale)
            parts.append(p)
            q, y = study[what], 0.5 + high/3.75
            limits = {k["name"].split(" (")[0]: (k["value"], k["limit"], k["met"]) for k in q["limits"]}
            (T, Tmax, cool), (s_, smax, strong) = limits["max_temperature"], limits["max_stress"]
            text += [words(name, (0.5, y + 0.200), 44, color=GREY, row=row), *counting(masses, q["mass_g"], (0.5, y + 0.160), 84, row=row + 1),
                     words(f"{T:.1f} of {Tmax:.0f} °C, {s_:.0f} of {smax:.0f} MPa: " + ("meets both limits" if cool and strong else "misses both limits" if not cool and not strong else "misses a limit"), (0.5, y - 0.142), 38, GROW,
                           color=(0.55, 0.9, 0.6) if cool and strong else (1.0, 0.45, 0.4), row=row + 4)]
    note(folder, pictures=GROW + HOLD, scale=0.90/r, look_down=10, turn=swing(-38, 34, GROW + HOLD), parts=parts, bar=True,
         words=[*text, words(LINE, (0.5, 0.055), 44, color=GOLD, row=9), *legend(folder, "plasma", "20 °C", "52 °C", line=1745)])


FILMS = {f.__name__: f for f in (mount_grows, plate_grows, mount_loads, brackets, gt3_grows, gt3_loads, gt3_grip18_grows, gt3_grip18_loads)}

if __name__ == "__main__":
    for name in sys.argv[1:] or FILMS:
        FILMS[name]()
        print("prepared", OUT/name, flush=True)
