"""
The GT3 upright after its design: how much do the estimates of its loads matter, and what a resin print of it should do.

    python break-testing/gt3_study.py estimates          the finished part under other loads, judged by the frozen verifier -> results/gt3/estimates.json
    python break-testing/gt3_study.py fill               fills its flat pits (caldera fill) -> results/print-ready/gt3_upright/. `caldera verify` judges that file afterwards
    python break-testing/gt3_study.py resin              full size and for the Form 4: how it stands on the plate, and a resin print pulled at the bearing -> results/print-ready/resin_gt3.json

Nothing is designed here. All loads follow loads.upright_loads (Dexter's derivation of 31 December 2026) with ESTIMATES for track, height, front share, disc radius and grip. The moments from the
offsets of tire and disc are an extension that he has not derived yet. Calculated, not tested.
"""
import dataclasses
import json
import sys

import numpy as np
from folders import RESULTS, ROOT

sys.path.insert(0, str(ROOT))
from caldera import store          # noqa: E402
from caldera.loads import upright_loads          # noqa: E402
from caldera.overhang import hanging          # noqa: E402
from caldera.problem import Load, load_problem          # noqa: E402
from caldera.verify import unsettled, verify          # noqa: E402

FILE, RUN, READY = ROOT/"examples"/"gt3_upright.yaml", RESULTS/"gt3"/"run2", RESULTS/"print-ready"
VERSIONS = {"grip15": (FILE, RUN, READY/"gt3_upright"), "grip18": (ROOT/"examples"/"gt3_upright_grip18.yaml", RESULTS/"gt3_grip18"/"run1", READY/"gt3_upright_grip18")}
CAR = dict(mass=1250, wheelbase=2.507, track=1.70, height=0.45, front_share=0.42, wheel_radius=0.34, caliper_radius=0.165, grip=1.5, downforce=5300)
TIRE, DISC, TRAIL, PAD, BOLTS = 0.083, 0.073, 0.030, 0.053, 0.041         # m: tire and disc outboard of the middle of the bore, trail, and the pads in front of and outboard of the caliper bolts
CHANGES = {"no downforce": dict(downforce=0), "height 0.40 m": dict(height=0.40), "height 0.50 m": dict(height=0.50), "grip 1.3": dict(grip=1.3), "grip 1.7": dict(grip=1.7)}


def cases(**changes):
    """The load cases that depend on the estimates, as {case: [(region, force in N, moment in N m)]}. With no changes these are the numbers of examples/gt3_upright.yaml.
    The kerb case is 3 times the static wheel load, whatever these estimates are."""
    car = CAR | changes
    c, b = (upright_loads(**car)[k] for k in ("cornering", "braking"))
    inner = car["front_share"]*(car["mass"]*9.81 + car["downforce"]) - c["wheel"]                # what the outer wheel of the axle leaves for the inner one
    side = car["grip"]*inner
    return {"cornering": [("bearing", (0, -c["side"], c["wheel"]), (TIRE*c["wheel"] - car["wheel_radius"]*c["side"], 0, TRAIL*c["side"]))],
            "inner": [("bearing", (0, side, inner), (TIRE*inner + car["wheel_radius"]*side, 0, 0))],
            "braking": [("bearing", (-b["brake"], 0, b["wheel"] + b["caliper"]), (TIRE*b["wheel"] + DISC*b["caliper"], 0, TIRE*b["brake"])),
                        ("caliper", (0, 0, -b["caliper"]), (-BOLTS*b["caliper"], PAD*b["caliper"], 0))],
            "steering": [("bearing", (0, 0, c["wheel"]), (TIRE*c["wheel"], 0, -900))]}


def as_loads(rows, share=1.0):
    return [Load(r, share*np.array(f, float), 1000*share*np.array(m, float)) for r, f, m in rows]


def variants():
    out = {f"{name}: {case}": as_loads(rows) for name, change in CHANGES.items() for case, rows in cases(**change).items()}
    base = cases()
    return out | {"cornering and braking at 70% each": as_loads(base["cornering"], 0.7) + as_loads(base["braking"], 0.7)}


def finished(folder=RUN):
    """The part that this results folder reports."""
    best = json.loads((folder/"summary.json").read_text(encoding="utf-8"))
    for file in sorted((folder/"work").glob("result*.npz"), reverse=True):
        with np.load(file) as f:
            key = str(f["key"])
        part = store.load(file, key)[1]
        if abs(part.mass - best["mass_g"]) < 1e-6*part.mass:
            return part, best
    raise SystemExit(f"no round in {folder} has the {best['mass_g']:.1f} g of the summary")


def estimates():
    problem, (part, best) = load_problem(FILE), finished()
    from caldera.geometry import load_geometry
    from caldera.model import build_model
    exclude = build_model(problem, load_geometry(problem.geometry, problem.regions)).exclude
    every, done = variants(), {}
    names = list(every)
    for i in range(0, len(names), 7):                                                        # seven at a time, for the memory
        p = dataclasses.replace(problem, load_cases={n: every[n] for n in names[i:i + 7]})
        v = verify(p, part.nodes, part.tets, part.regions, exclude)
        for n in p.load_cases:
            mine = [c for c in v.checks if c.case == n]
            top = max(mine, key=lambda c: c.upper)
            done[n] = dict(at_most=top.upper, at=top.x, limit=top.limit, rising=bool(unsettled(mine)), passes=bool(top.upper <= top.limit and not unsettled(mine)))
            print(f"| {n} | {top.upper:.1f} | {'passes' if done[n]['passes'] else 'MISSES'} | {'no bound' if done[n]['rising'] else ''} {np.round(top.x).tolist()}", flush=True)
        (RESULTS/"gt3"/"estimates.json").write_text(json.dumps(dict(mass_g=part.mass, cases=done), indent=1), encoding="utf-8")


def fill_it(version="grip15"):
    file, run, ready = VERSIONS[version]
    from caldera.pipeline import fill
    new, places, clean = fill(file, run/"part.stl", ready)
    store.save(ready/"filled.npz", "filled", (None, new, None))
    print(json.dumps(dict(pits=len(places), all_filled=clean, mass_g=new.mass)))


SIDES = {f"{sign}{'xyz'[k]}": s*np.eye(3)[k] for k in range(3) for sign, s in (("+", 1), ("-", -1))}


def standing(X, F, scale=1.0, plate=None):
    """The 6 ways to stand on a side: box, area that needs support, and how large it may be on this plate."""
    rows = {}
    for name, up in SIDES.items():
        k = int(np.abs(up).argmax())
        flat, high = np.sort(np.delete(np.ptp(X, axis=0), k)), np.ptp(X[:, k])
        most = min(*((np.sort(plate[:2]) - 2)/flat), (plate[2] - 8)/high) if plate else None      # room for a raft, as in resin_test.py
        rows[name] = dict(up=name, box_mm=[*(scale*flat).round(1).tolist(), round(float(scale*high), 1)], support_cm2=float(hanging(X, F, [up])[0])*scale**2/100, largest_scale=most)
    return rows


def resin():
    """The same method and resin values as on 25 and 30 December: linear, so deflection goes with 1/E and stress does not depend on E at all."""
    from resin_test import LOAD, NU, PRINTERS, RHO, E, principal

    from caldera.part import write_stl
    from caldera.problem import Material, Support
    from caldera.verify import WholePart
    problem = load_problem(FILE)
    part = store.load(READY/"gt3_upright"/"filled.npz", "filled")[1]
    from caldera.geometry import load_geometry
    from caldera.model import build_model
    exclude = build_model(problem, load_geometry(problem.geometry, problem.regions)).exclude
    X, F, volume = part.vertices, part.triangles, part.checks["volume"]
    full = standing(X, F, 1.0, PRINTERS["Form 4"])
    scale = np.floor(1000*max(r["largest_scale"] for r in full.values()))/1000
    small = {k: r for k, r in standing(X, F, scale, PRINTERS["Form 4"]).items() if r["largest_scale"] >= scale}
    write_stl(READY/"gt3_upright_full.stl", X, F)
    write_stl(READY/"gt3_upright_form4.stl", scale*X, F)
    pull = {"pull": [Load("bearing", np.array([0, -LOAD, 0]), np.zeros(3))]}
    holds = {}
    for hold in ("clamped", "turning"):
        p = dataclasses.replace(problem, material=Material("Clear V5", E, NU, RHO), load_cases=pull)
        if hold == "clamped":
            p = dataclasses.replace(p, supports=[Support(s.region, (0, 1, 2)) for s in problem.supports])
        w = WholePart(p, part.nodes, part.tets, part.regions, exclude)
        tension, vm = principal(p, w)
        ok = w.zones(w.X)[0]
        i = np.where(ok)[0][tension[ok].argmax()]
        k = LOAD**2/w.compliance["pull"]                                                       # N/mm at full size. At the scale s: k s, and the stress of the same force is 1/s^2
        holds[hold] = dict(full=dict(stiffness_N_per_mm=k, tension_MPa_per_kN=float(tension[i])), at_full_size=w.X[i].round(1).tolist(), at_in_print=(scale*w.X[i]).round(1).tolist(),
                           form4=dict(stiffness_N_per_mm=k*scale, tension_MPa_per_kN=float(tension[i])/scale**2), von_mises_MPa_per_kN=float(vm[ok].max()))
        print(hold, json.dumps(holds[hold]), flush=True)
    wall = part.checks["thinnest_wall"]
    out = dict(modulus=E, scale=float(scale), full=dict(volume_cm3=volume/1000, resin_g=volume*RHO, metal_g=part.mass, thinnest_wall_mm=wall, ways=full),
               form4=dict(volume_cm3=volume*scale**3/1000, resin_g=volume*scale**3*RHO, thinnest_wall_mm=wall and wall*scale, ways=small), holds=holds)
    (READY/"resin_gt3.json").write_text(json.dumps(out, indent=1, default=float), encoding="utf-8")
    for size in ("full", "form4"):
        best = min(out[size]["ways"].values(), key=lambda r: r["support_cm2"])
        print(size, {k: round(v, 2) for k, v in out[size].items() if k != "ways" and v}, "best:", best, flush=True)


if __name__ == "__main__":
    dict(estimates=estimates, fill=fill_it, resin=resin)[sys.argv[1]](*sys.argv[2:])
