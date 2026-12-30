"""
A first piston: its temperature, and its stress from the gas pressure alone, from the heat alone, and from both.

    python break-testing/piston_study.py solid              the solid design space with and without the oil gallery, on three meshes
    python break-testing/piston_study.py dry [mm ...]       the solid piston with the gallery, with and without the oil on the region `inside`, on the same meshes
    python break-testing/piston_study.py crown [mm]         the solid piston with the gallery in the check with heat, with and without that oil: the crown, where the gas presses
    python break-testing/piston_study.py finished           the part that `caldera run examples/piston_pressure.yaml --out <results>/piston` has made
    python break-testing/piston_study.py finished <folder>  the same for another results folder
    python break-testing/piston_study.py finished-dry [folder]   the same part once with the oil on its inside and once without

Loads, heat and supports come from examples/piston_heat.yaml, with a source for every value or the word ASSUMPTION.
The temperature is calculated on linear tets (caldera/heat.py), the displacement and the stress on quadratic tets with a temperature that changes inside every
tet (caldera/heat_quadratic.py). The model is linear, so the two stresses are added component by component. Nothing is designed here, and no result is a proof:
this is no verifier. Stress is averaged at the nodes, as the verifier does on its first mesh, but no place is looked at on finer and finer meshes. All meshes are
listed so that the reader can see how much the numbers still move.

Writes results/piston_study/<name>.json and a picture. The numbers are calculated, not tested.
"""
import dataclasses
import json
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT.parents[1] if ROOT.parent.name == "worktrees" else ROOT/"results"      # a worktree uses the results of the main folder
sys.path.insert(0, str(ROOT))
from caldera import heat, store                                                                 # noqa: E402
from caldera import heat_quadratic as hq                                                        # noqa: E402
from caldera.element import add_midpoints, fix_orientation, mises, signed_volumes                # noqa: E402
from caldera.heat_check import check_heat, where_read                                                       # noqa: E402
from caldera.geometry import load_geometry                                                      # noqa: E402
from caldera.loads import hang, rigid_body_modes                                                # noqa: E402
from caldera.mesh import boundary_faces, typical_size                                                         # noqa: E402
from caldera.model import build_model                                                           # noqa: E402
from caldera.problem import load_problem                                                        # noqa: E402
from caldera.regions import Region                                                              # noqa: E402
from caldera.verify import WholePart                                                            # noqa: E402

OUT = RESULTS/"piston_study"
FILE = ROOT/"examples"/"piston_heat.yaml"
YIELD = np.array([[20, 211], [150, 201], [250, 90], [350, 25], [430, 20]], float)               # °C, MPa: AlSi12Cu3MgNi, Baldissera and Delprete 2019, table 2
SIZES = 4.0, 3.0, 2.0                                                                           # mm, the three meshes of the solid piston


def strength(T):
    """Yield stress at a temperature, straight lines between the rows of the table."""
    return np.interp(T, *YIELD.T)


def average(tets, V, q, n):
    """Values at the 4 corners of every tet -> mean at the nodes, weighted with the volume of the tets around them."""
    share = np.maximum(np.bincount(tets.ravel(), np.repeat(V, 4), n), 1e-30)
    return np.stack([np.bincount(tets.ravel(), (V[:, None]*q[..., k]).ravel(), n)/share for k in range(q.shape[-1])], axis=1)


def analyse(problem, X, T, regions, exclude, surfaces, heated=None, whole=None):
    """Temperature, displacement and stress of one part, as a dict of arrays at the nodes. `heated`: the surfaces of the heat, if they are not among the regions.
    `whole`: the solution for the pressure from an analysis of the same mesh, which does not depend on the heat."""
    m, T = problem.material, fix_orientation(X, T)
    field = heat.steady_heat(X, T, heated or regions, m.conductivity, surfaces)
    X2, T2, ends = add_midpoints(X, T)
    # Six single nodes hold the part here. Its real supports hold six averages, which is just enough too, so both leave the thermal stress alone
    F = hq.thermal_load(X, T, T2, field.T, problem.heat.reference, m.E, m.nu, m.expansion)
    grow = hq.displacements(X, T, T2, ends, hang(X2, np.zeros(0, int), np.arange(len(X)))[1], F, m.E, m.nu, tol=1e-10)
    whole = whole or WholePart(problem, X, T, regions, exclude)                                          # the gas pressure, with the supports of the problem file
    press = whole.U2[:, :, 0].ravel()
    V = signed_volumes(X, T)
    s_heat = average(T, V, hq.stress(X, T, T2, grow, m.E, m.nu, field.T, problem.heat.reference, m.expansion), len(X))
    s_gas = average(T, V, hq.stress(X, T, T2, press, m.E, m.nu), len(X))
    R = rigid_body_modes(X)                                                                     # the growth, without the motion as a whole
    u = grow.reshape(-1)[:3*len(X)]
    u = (u - R @ np.linalg.lstsq(R, u, rcond=None)[0]).reshape(-1, 3)
    ok, _ = whole.zones(X)
    return dict(X=X, T=T, V=V, temperature=field.T, flow=field.flow, stress={"pressure": mises(s_gas), "heat": mises(s_heat), "both": mises(s_gas + s_heat)}, grow=u,
                gas=press[:3*len(X)].reshape(-1, 3), read=ok, compliance=whole.compliance, size=whole.size, whole=whole)


def summary(problem, a, regions, surfaces):
    """The numbers of one analysis: by load and by place. Two shares of the yield stress: at the temperature of each node, and at 200 °C, the one temperature that
    the tool can use. The piston is hot in every load case, also with the pressure alone: the engine runs when the gas presses."""
    X, t, read = a["X"], a["temperature"], a["read"]
    of = lambda name: np.isin(np.arange(len(X)), regions[name].nodes) if name in regions else np.zeros(len(X), bool)
    places = {"crown surface": of("crown"), "gallery surface": of("gallery"), "opening and underside": of("inside") & ~of("bosses"), "pin bores": of("bosses"), "ring wall": of("rings"), "where a verifier reads": read}
    mass = float(a["V"].sum()*problem.material.density)
    out = dict(mass=mass, tets=len(a["T"]), size=a["size"], temperature=[float(t.min()), float(t.max())], hottest=X[t.argmax()].round(1).tolist(),
               temperatures={k: [float(t[m].min()), float(t[m].max())] for k, m in places.items() if m.any()},
               heat_in_W={s.region: q/1000 for s, q in zip(surfaces, a["flow"])},
               area_mm2={s.region: float(regions[s.region].area(X)) for s in surfaces}, stress={}, share_of_yield={},
               wider_mm=dict(crown=2*radial(a, regions["crown"].nodes), skirt=2*radial(a, regions["wall"].nodes)))
    for load, s in a["stress"].items():
        out["stress"][load] = {k: float(s[m].max()) for k, m in places.items() if m.any()}
        share = s/strength(t)
        i = np.where(read)[0][share[read].argmax()]
        out["share_of_yield"][load] = dict(highest=float(share[i]), at=X[i].round(1).tolist(), stress=float(s[i]), temperature=float(t[i]), at_200=float(s[read].max()/strength(200.0)),
                                           places={k: float(share[m].max()) for k, m in places.items() if m.any()})
    return out


def radial(a, nodes):
    """How far the outer edge of a surface moves out through the heat, on average, in mm."""
    X, u = a["X"][nodes], a["grow"][nodes]
    r = np.hypot(X[:, 0], X[:, 1])
    rim = r > r.max() - 0.5
    return float((u[rim, 0]*X[rim, 0] + u[rim, 1]*X[rim, 1]).sum()/r[rim].sum())


def show(name, s):
    print(f"\n{name}: {s['mass']:.1f} g, {s['tets']} quadratic tets of about {s['size']:.2g} mm")
    print(f"  temperature {s['temperature'][0]:.0f} to {s['temperature'][1]:.0f} °C, hottest at {s['hottest']}; " + "; ".join(f"{k} up to {v[1]:.0f}" for k, v in s["temperatures"].items() if "verifier" not in k))
    print("  heat in (W): " + ", ".join(f"{k} {v:.0f}" for k, v in s["heat_in_W"].items()))
    for load, places in s["stress"].items():
        y = s["share_of_yield"][load]
        print(f"  {load:8s} MPa: " + ", ".join(f"{k} {v:.0f} ({100*y['places'][k]:.0f}%)" for k, v in places.items()) + f"; {y['temperature']:.0f} °C at {y['at']}, "
              f"{100*y['at_200']:.0f}% if all of it had 200 °C")
    print("  in brackets: share of the yield stress at the temperature of each node. A verifier leaves out a zone around loads and supports, so also the crown surface and the pin bores")
    print(f"  the heat makes the crown {s['wider_mm']['crown']:.2f} mm and the skirt {s['wider_mm']['skirt']:.2f} mm wider")


def solid():
    problem, done = load_problem(FILE), {}
    for gallery in (True, False):
        for size in SIZES:
            t, p = time.time(), problem
            geometry = dataclasses.replace(problem.geometry, mesh_size=size)
            if not gallery:
                geometry = dataclasses.replace(geometry, file=Path(geometry.file).with_name("piston_no_gallery.step"))
            without = lambda d: {k: v for k, v in d.items() if gallery or k != "gallery"}
            p = dataclasses.replace(problem, geometry=geometry, regions=without(problem.regions), keep=[z for z in problem.keep if gallery or z.region != "gallery"],
                                    heat=dataclasses.replace(problem.heat, surfaces=[s for s in problem.heat.surfaces if gallery or s.region != "gallery"]))
            model = build_model(p, load_geometry(p.geometry, p.regions))
            a = analyse(p, model.nodes, model.tets, model.regions, model.exclude, p.heat.surfaces)
            name = f"solid, {'with' if gallery else 'without'} gallery, {size:g} mm"
            done[name] = summary(p, a, model.regions, p.heat.surfaces) | dict(seconds=time.time() - t)
            show(name, done[name])
            if size == SIZES[-1]:
                keep(f"solid_{'with' if gallery else 'without'}_gallery", a)
    write("solid", done)


def compare(wet, dry, warm, cold):
    """The piston without the oil on `inside` against the one with it, node by node: did a place get warmer, and does the stress there read lower than it should?
    `warm` and `cold` are the temperatures of all nodes, `dry` and `wet` the stresses of one load as a dict name -> MPa at the nodes where a verifier reads."""
    rise = warm - cold
    out = dict(warmer_by=[float(rise.min()), float(rise.max())], places_that_got_cooler=int((rise < 0).sum()), stress={})
    for load in wet:
        less = wet[load] - dry[load]
        top = wet[load] >= 0.5*wet[load].max()                                                  # the places that matter: at least half of the highest stress
        out["stress"][load] = dict(highest_with=float(wet[load].max()), highest_without=float(dry[load].max()), reads_lower_by_up_to=float(less.max()), reads_higher_by_up_to=float(-less.min()),
                                   share_of_places_that_read_lower=float((less > 1e-6).mean()), among_the_highest_lower_by_up_to=float(less[top].max()))
    return out


def dry(sizes):
    """The solid piston with the gallery, once with the oil on the opening and the underside and once without: there no heat goes through. Both on the same mesh."""
    problem, done = load_problem(FILE), {}
    oil = problem.heat.surfaces
    rest = [s for s in oil if s.region != "inside"]
    for size in sizes:
        p = dataclasses.replace(problem, geometry=dataclasses.replace(problem.geometry, mesh_size=size))
        model = build_model(p, load_geometry(p.geometry, p.regions))
        a = {}
        for name, surfaces in (("with", oil), ("without", rest)):
            a[name] = analyse(p, model.nodes, model.tets, model.regions, model.exclude, surfaces, whole=a["with"]["whole"] if a else None)
            done[f"{name} oil inside, {size:g} mm"] = s = summary(p, a[name], model.regions, surfaces)
            show(f"{name} oil inside, {size:g} mm", s)
        read = a["with"]["read"]
        at = lambda k: {load: v[read] for load, v in a[k]["stress"].items()}
        c = done[f"difference, {size:g} mm"] = compare(at("with"), at("without"), a["without"]["temperature"], a["with"]["temperature"])
        print(f"  difference, {size:g} mm: " + json.dumps(c))
        if size == SIZES[-1]:
            keep("solid_with_gallery_dry_inside", a["without"])
    if (RESULTS/"piston"/"summary.json").exists():                                             # the part that was designed for the pressure alone: only its temperature
        part = last_part(RESULTS/"piston")[0]
        X, T = part.nodes, fix_orientation(part.nodes, part.tets)
        heated = heated_surfaces(X, boundary_faces(T)[0], part.regions)
        t = {k: heat.steady_heat(X, T, heated, problem.material.conductivity, s).T for k, s in (("with", oil), ("without", rest))}
        done["temperature of the finished part"] = c = {k: dict(all=[float(v.min()), float(v.max())], pin_bores=float(v[heated["bosses"].nodes].max()), ring_wall=float(v[heated["rings"].nodes].max())) for k, v in t.items()}
        c["warmer_by"] = [float((t["without"] - t["with"]).min()), float((t["without"] - t["with"]).max())]
        if (OUT/"finished.npz").exists():                                                      # its stress from the pressure does not depend on the heat, but its yield stress does
            with np.load(OUT/"finished.npz") as f:
                if f["X"].shape == X.shape and np.allclose(f["X"], X):
                    crown = np.isin(np.arange(len(X)), heated["crown"].nodes)
                    for k, v in t.items():
                        share = f["stress_pressure"]/strength(v)
                        c[k]["pressure_as_share_of_yield"] = dict(where_a_verifier_reads=float(share[f["read"]].max()), crown_surface=float(share[crown].max()))
        print(f"  temperature of the finished part, {part.mass:.1f} g: " + json.dumps(c))
    write("dry_inside", done)


def crown(size):
    """The solid piston with the gallery in the check of caldera run, which reads the stress also where only a pressure acts. Its two meshes have elements of `size` and half of it.
    Two load cases: the pressure on the hot piston without the thermal stress, and with it."""
    problem, done = load_problem(FILE), {}
    loads = problem.load_cases["firing"]
    p = dataclasses.replace(problem, geometry=dataclasses.replace(problem.geometry, mesh_size=size), load_cases={"pressure": loads, "both": loads})
    model = build_model(p, load_geometry(p.geometry, p.regions))
    for name, surfaces in (("with", problem.heat.surfaces), ("without", [s for s in problem.heat.surfaces if s.region != "inside"])):
        q = dataclasses.replace(p, heat=dataclasses.replace(problem.heat, surfaces=surfaces, hot=["both"]))
        c = check_heat(q, model.nodes, model.tets, model.regions, model.exclude)
        done[f"{name} oil inside, {size:g} and {size/2:g} mm"] = out = dict(highest_temperature=c.highest, bounded=c.bounded, notes=c.notes)
        for i, load in enumerate(q.load_cases):
            for place, nodes in (("crown surface", model.regions["crown"].nodes), ("everywhere it is read", np.arange(len(model.nodes)))):
                s, t = c.most[nodes, i], c.temperatures[nodes]
                share = s/strength(t)
                k = np.nanargmax(share)
                out[f"{load}, {place}"] = dict(at_most=float(np.nanmax(s)), share_of_yield=float(share[k]), stress=float(s[k]), finest=float(c.stress[load][nodes][k]), temperature=float(t[k]),
                                               yield_stress=float(strength(t[k])), at=model.nodes[nodes[k]].round(1).tolist(), nodes_read=int(np.isfinite(s).sum()), nodes=len(nodes))
        print(f"{name} oil inside: " + json.dumps(out, ensure_ascii=False, indent=1))
    write("crown", done)


def last_part(folder):
    """The part that a results folder reports, its summary, and the file it is in."""
    best = json.loads((folder/"summary.json").read_text(encoding="utf-8"))
    for file in sorted((folder/"work").glob("result*.npz"), reverse=True):
        with np.load(file) as f:
            key = str(f["key"])
        part = store.load(file, key)[1]
        if abs(part.mass - best["mass_g"]) < 1e-6*part.mass:
            break
    else:
        raise SystemExit(f"no round in {folder} has the {best['mass_g']:.1f} g of the summary")
    return part, best, file


def finished(folder, both_ways=False):
    """The part that was designed for the pressure alone, now with the heat. The faces that the design has made are inside the piston, so they get the oil of `inside`."""
    problem = load_problem(FILE)
    part, best, file = last_part(folder)
    X, T = part.nodes, fix_orientation(part.nodes, part.tets)
    heated = heated_surfaces(X, boundary_faces(T)[0], part.regions)
    exclude = build_model(problem, load_geometry(problem.geometry, problem.regions)).exclude
    if both_ways:
        return finished_dry(problem, part, X, T, heated, exclude)
    a = analyse(problem, X, T, part.regions, exclude, problem.heat.surfaces, heated)
    s = summary(problem, a, heated, problem.heat.surfaces) | dict(met_every_check_without_heat=best["ok"], file=file.name)
    show("the finished part", s)
    print("  areas of the heat (mm^2): " + ", ".join(f"{k} {v:.0f}" for k, v in s["area_mm2"].items()))
    keep("finished", a)
    write("finished", {"the finished part": s})


def finished_dry(problem, part, X, T, heated, exclude):
    """The finished part with and without the oil on `inside`, on one mesh, so nothing says how far the numbers would still move. The crown and the top land carry only pressure,
    so their stress counts here too (heat_check.where_read), unlike in the study of 28 December."""
    oil, a, done = problem.heat.surfaces, {}, {}
    read = where_read(problem, part.regions, X, exclude, typical_size(signed_volumes(X, T)))
    for name, surfaces in (("with", oil), ("without", [s for s in oil if s.region != "inside"])):
        a[name] = analyse(problem, X, T, part.regions, exclude, surfaces, heated, whole=a["with"]["whole"] if a else None)
        a[name]["read"] = read
        done[f"{name} oil inside"] = s = summary(problem, a[name], heated, surfaces)
        show(f"the finished part {name} oil inside", s)
        keep(f"finished_{name}_oil", a[name])
    at = lambda k: {load: v[read] for load, v in a[k]["stress"].items()}
    done["difference"] = compare(at("with"), at("without"), a["without"]["temperature"], a["with"]["temperature"])
    print("  difference: " + json.dumps(done["difference"]))
    write("finished_dry", done)


def heated_surfaces(X, faces, have):
    """The surfaces of the heat on a finished part. Every outer triangle belongs to exactly one of them: the pin bores and the gallery are known from the drawing, the outside is
    told by its place, and all the rest gets the oil of `inside`, also the faces that the design has made."""
    c = X[faces].mean(axis=1)
    n = np.cross(X[faces[:, 1]] - X[faces[:, 0]], X[faces[:, 2]] - X[faces[:, 0]])
    r, up = np.hypot(c[:, 0], c[:, 1]), np.abs(n[:, 2])/np.linalg.norm(n, axis=1)
    codes = lambda f: {tuple(q) for q in np.sort(f, axis=1).tolist()}
    given = {k: codes(have[k].faces) for k in ("bosses", "gallery")}
    mine = np.array([next((k for k, s in given.items() if tuple(q) in s), "") for q in np.sort(faces, axis=1).tolist()], dtype=object)
    outer = (r > 42.6) & (up < 0.3)
    for name, mask in (("crown", (c[:, 2] > 44.9) & (up > 0.9)), ("land", outer & (c[:, 2] > 36)), ("rings", outer & (c[:, 2] > 16)), ("wall", outer), ("inside", np.ones(len(c), bool))):
        mine[(mine == "") & mask] = name
    return {k: Region(k, faces[mine == k], np.unique(faces[mine == k]), None) for k in dict.fromkeys(mine)}


def keep(name, a):
    OUT.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(OUT/f"{name}.npz", X=a["X"], T=a["T"], temperature=a["temperature"], read=a["read"], grow=a["grow"], **{f"stress_{k}": v for k, v in a["stress"].items()})


def write(name, done):
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT/f"{name}.json").write_text(json.dumps(done, indent=1), encoding="utf-8")


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8")
    if sys.argv[1:2] == ["solid"]:
        solid()
    elif sys.argv[1:2] == ["dry"]:
        dry([float(a) for a in sys.argv[2:]] or SIZES)
    elif sys.argv[1:2] == ["crown"]:
        crown(float(sys.argv[2]) if len(sys.argv) > 2 else 4.0)
    elif sys.argv[1:2] == ["finished"]:
        finished(Path(sys.argv[2]) if len(sys.argv) > 2 else RESULTS/"piston")
    elif sys.argv[1:2] == ["finished-dry"]:
        finished(Path(sys.argv[2]) if len(sys.argv) > 2 else RESULTS/"piston", both_ways=True)
    else:
        raise SystemExit(__doc__)
