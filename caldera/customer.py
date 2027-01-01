"""
What a customer sees: a blank problem file with the questions of docs/INTAKE.md, and the result on two sheets of paper.

    caldera new "rear bracket"          writes rear_bracket.yaml. `caldera check` names every blank that is left
    caldera report results/engine_mount writes results/engine_mount/customer.html

The report calculates nothing. Every number is read from summary.json, and the loads from the problem file that report.html
keeps, so it shows what was calculated even if somebody has changed the problem file since then.
"""
import html
import json
import re
from pathlib import Path

import numpy as np

from .problem import ProblemError, load_problem
from .report import esc, num, table

BLANK = """# {name}: the questions of docs/INTAKE.md. Put an answer in place of every ???, then run:  caldera check {file}
# Numbers without a unit are mm, N and MPa. Others can carry one: 12 kN, 0.5 in, 131 ksi, 200 N*m.

name: {name}

about:                                # who stands behind the numbers. All of this is printed in the report
  customer: ???                       # who is the part for?
  loads_from: ???                     # who gave the loads, how (measured, calculated, guessed), and when?
  estimates: ???                      # every number below that nobody has measured, as a list: [grip 1.5, weight of the car]. None at all: []
  load_cycles: ???                    # how often do the loads come and go in the life of the part? CALDERA does not check this, but the report says so
  made_by: ???                        # how will it be made? Laser printing in metal, milling, casting ...

geometry:
  file: ???                           # the space that the part may fill, as a STEP file. Leave out what has to stay free: bolts, tools, neighbours
  mesh_size: ???                      # mm. About a third of the thinnest member you want to see. Smaller takes longer

material:
  name: ???
  E: ???                              # stiffness (Young's modulus), such as 70 GPa
  nu: ???                             # Poisson's ratio, 0.33 for aluminium, 0.34 for titanium, 0.29 for steel
  density: ???                        # such as 2.67 g/cm^3
  yield: ???                          # MPa. The stress at which it stays bent, in the state in which it is used

regions:                              # the faces that something touches. Give each a name, and tell how to find it
  held: {{cylinder: {{axis: z, radius: "???"}}}}       # where is the part held? A hole: the direction of its axis and its radius
  loaded: {{cylinder: {{axis: z, radius: "???"}}}}     # where does the load come in? A flat face: {{plane: {{normal: z, offset: 20}}}}

supports:
  - {{region: held, fix: "???"}}          # in which directions can it not move? xyz, or fewer

load_cases:                           # one for every situation: braking, a curb, lifting, a crash. The part has to stand each of them
  first load:
    - {{region: loaded, force: "???"}}    # [x, y, z], such as [0, 0, -12 kN]. A twist: moment: [0, 0, 200 N*m]. A pressure: pressure: 2 MPa
#  second load:                       # loads also come from the other side, and at an angle. Think of assembly, transport and misuse
#    - {{region: loaded, force: [0, 0, 1 kN]}}

keep:                                 # faces that have to stay as they are, with this much solid metal behind them
  - {{around: held, thickness: "???"}}    # mm
  - {{around: loaded, thickness: "???"}}  # mm

objective: mass                       # as light as possible
constraints:
  max_stress: ???                     # MPa. The highest stress that is allowed. Yield divided by your safety factor
  margin: 5%                          # the design aims 5% lower, the finished part is judged by the full limit

manufacturing:
  min_wall: ???                       # mm. The thinnest wall that can be made
  min_gap: ???                        # mm. The narrowest gap that can be cleaned out

# Does the part get hot, or does heat flow through it? Then it needs a heat block, see examples/heated_plate.yaml.
"""

NOT_CHECKED = [("Fatigue", "Loads that come and go can break a part far below its yield stress."), ("Bolt preload", "The force of tightened bolts is not in the calculation."),
               ("Contact", "Faces are held or pushed as given. Whether they lift off, slip or press harder at one edge is not calculated."),
               ("Buckling", "Thin members under pressure can fold sideways before the metal yields."), ("Vibration", "Whether the engine or the road shakes the part at its own frequency is not calculated.")]

STYLE = """
@page{size:A4;margin:13mm}
*{box-sizing:border-box}body{margin:0;color:#191919;background:#fff;font:10.5pt/1.42 "Segoe UI",system-ui,sans-serif;-webkit-print-color-adjust:exact;print-color-adjust:exact}
main{max-width:184mm;margin:0 auto}h1{font-size:19pt;margin:0}h2{font-size:12.5pt;margin:5mm 0 1.5mm}p{margin:1mm 0}.dim{color:#555}
.verdict{border-radius:2mm;padding:4mm 5mm;margin:3mm 0;color:#fff;font-size:12pt}.verdict b{display:block;font-size:20pt;line-height:1.2}
.pass{background:#08701a}.miss{background:#b3191b}.none{background:#5b5b5b}
.tiles{display:grid;grid-template-columns:repeat(3,1fr);gap:4mm}.tiles div{border:1px solid #ccc;border-radius:2mm;padding:2.5mm 4mm}.tiles b{display:block;font-size:16pt}
.pictures{display:grid;grid-template-columns:1fr 1fr;gap:4mm;margin-top:3mm}img{width:100%}figure{margin:0}figcaption{font-size:9pt;color:#555}
table{border-collapse:collapse;width:100%}th{text-align:left;color:#555}th,td{padding:1.1mm 3mm 1.1mm 0;border-bottom:1px solid #ddd;vertical-align:top}td.n,th.n{text-align:right;font-variant-numeric:tabular-nums}
.bad{color:#b3191b;font-weight:700}ul{margin:1mm 0;padding-left:5mm}li{margin:.6mm 0}h2{break-after:avoid}tr,li{break-inside:avoid}
@media screen{body{padding:8mm}}
"""


def new(name, folder="."):
    """Write a blank problem file for a part of this name, and return its path."""
    slug = re.sub(r"[^\w-]+", "_", name.strip()).strip("_").lower()
    if not slug:
        raise ProblemError("give the part a name, such as: caldera new bracket")
    path = Path(folder)/f"{slug}.yaml"
    if path.exists():
        raise ProblemError(f"{path} exists already, and it is not overwritten")
    path.write_text(BLANK.format(name=json.dumps(name, ensure_ascii=False) if re.search(r"[^\w -]", name) else name.strip(), file=path.name), encoding="utf-8")
    return path


def read_result(folder):
    """(summary, pictures, problem) of a results folder, from the files that `caldera run` has written."""
    import yaml
    folder = Path(folder)
    for file in ("summary.json", "report.html"):
        if not (folder/file).exists():
            raise ProblemError(f"{folder} has no {file}. Give the results folder of a finished `caldera run`")
    text = (folder/"report.html").read_text(encoding="utf-8")
    kept = re.search(r"<summary>The problem file</summary><pre>(.*?)</pre>", text, re.S)
    if not kept:
        raise ProblemError(f"{folder/'report.html'} does not hold its problem file, so nobody can tell which loads were calculated")
    return json.loads((folder/"summary.json").read_text(encoding="utf-8")), re.findall(r"data:image/png;base64,[A-Za-z0-9+/=]+", text), load_problem(yaml.safe_load(html.unescape(kept[1])))


def _same_loads(a, b):
    flat = lambda p: {c: [(l.region, *l.force, *l.moment, l.pressure, l.spread) for l in ls] for c, ls in p.load_cases.items()}
    return flat(a) == flat(b)


def _why(s):
    """What is wrong with the part, in words. Empty if every check passes."""
    out = []
    for q in s.get("limits", []):
        if not q["met"]:
            name, unit = re.fullmatch(r"(.*?)(?: \((.*)\))?", q["name"]).groups()
            out.append(f"{name.replace('max_stress', 'highest stress').replace('max_', 'highest ').replace('_', ' ')} is {num(q['value'], 4, up=True)} and only {num(q['limit'], 4)} {unit or ''} are allowed".replace("  ", " "))
    if not s.get("peak_stress", {}).get("bounded", True):
        out.append("at one place the stress keeps rising with every finer calculation, so there is no upper bound for it")
    return out + [f"the check \"{q['check']}\" failed ({q['found']})" for q in s.get("printing", []) if not q["ok"]]


def _verdict(s):
    """(class, headline, one sentence)."""
    peak = s.get("peak_stress")
    if s.get("preview") or not peak:
        return "none", "NOT CHECKED", "This is a coarse preview. Its strength was not checked, so it is no result."
    why = _why(s)
    if why or not s["ok"]:
        return "miss", "DOES NOT PASS", "The part does not meet what was asked: " + ("; ".join(why) or "see the full report") + "."
    top = max(peak["checks"], key=lambda c: c["upper"]/c["limit"] if c["limit"] else 0) if peak["checks"] else None
    room = f": at the tightest place the stress is at most {num(top['upper'], 4, up=True)} of the {num(top['limit'], 4)} MPa that are allowed" if top and top["limit"] else ""
    return "pass", "PASSES", f"The part meets every limit that was given{room}." + ("" if s.get("verified") else " It was checked with its heat, by a simpler check than the verifier.")


def _loads(p):
    vec = lambda v, unit: "(" + ", ".join(num(q, 5) if abs(q) > 1e-9*np.abs(v).max() else "0" for q in v) + f") {unit}"
    rows = []
    for case, loads in p.load_cases.items():
        what = [f"{l.region}: " + ", ".join(t for t, on in ((f"force {vec(l.force, 'N')}", np.any(l.force)), (f"moment {vec(l.moment/1000, 'N·m')}", np.any(l.moment)), (f"pressure {num(l.pressure)} MPa", l.pressure)) if on)
                for l in loads] or ["heat alone"]
        rows.append((case, f"<span>{'<br>'.join(esc(w) for w in what)}</span>"))
    return table(["Load case", "Where and how much (x, y, z)"], rows)


def _stresses(s, p):
    rows, checks = [], s.get("peak_stress", {}).get("checks", [])
    for case in p.load_cases:
        mine = [c for c in checks if c["case"] == case]
        if not mine:
            rows.append((case, "not listed", "", ""))
            continue
        c = max(mine, key=lambda c: c["upper"]/c["limit"] if c["limit"] else c["upper"])
        met = c["limit"] is None or c["upper"] <= c["limit"]
        rows.append((case, num(c["upper"], 4, up=True), num(c["limit"], 4) if c["limit"] else "no limit", "yes" if met else '<span class="bad">NO</span>'))
    return table(["Load case", "Highest stress, at most (MPa)", "Allowed (MPa)", "Within the limit"], rows, numbers=(1, 2))


def write_customer_report(folder, about=None, out=None):
    """Write <folder>/customer.html from the result files, and return its path.

    about: a problem file with an `about` block, for a result that is older than this block. Its loads have to be the calculated ones."""
    s, pictures, p = read_result(folder)
    who = p.about
    if about:
        import yaml
        other = load_problem(yaml.safe_load(Path(about).read_text(encoding="utf-8")))            # its geometry file is not needed
        if not _same_loads(p, other):
            raise ProblemError(f"{about} has other loads than the result in {folder}, so its `about` block does not belong to it")
        who = other.about
    kind, head, sentence = _verdict(s)
    peak, wall, cycles = s.get("peak_stress"), s["part"]["thinnest_wall"], who.get("load_cycles")
    top = max((c for c in peak["checks"] if c["limit"]), key=lambda c: c["upper"]/c["limit"], default=None) if peak else None
    tiles = [(f"{num(s['mass_g'], 4)} g", "mass"), (f"{num(top['upper'], 4, up=True)} of {num(top['limit'], 4)} MPa" if top else "–", "highest stress, and what is allowed"), (f"{num(wall)} mm" if wall else "–", "thinnest wall")]
    estimates = who.get("estimates")
    listed = "<ul>" + "".join(f"<li>{esc(e)}</li>" for e in estimates) + "</ul>" if estimates else (
        "<p>The customer says that no number is an estimate.</p>" if estimates is not None else '<p class="bad">No list of estimates was given. Treat every load as an estimate.</p>')
    n = len(estimates or [])
    rests = f"This rests on {n} estimate{'s' if n > 1 else ''}, listed below." if n else "" if estimates is not None else "There is no list of estimates, so treat every load as one."
    shown = [(pictures[0], "The part in the space it may fill")] if pictures else []
    if peak and len(pictures) > 2:
        shown.append((pictures[2], "Stress in the worst load case, dark = high, red = above the limit, gray = not read"))
    m = p.material
    facts = [("For", who.get("customer") or "not stated"), ("Metal", f"{m.name}, yields at {num(m.yield_stress, 4)} MPa" if m.yield_stress else m.name), ("Made by", who.get("made_by") or "not stated"),
             ("Loads given by", who.get("loads_from") or '<span class="bad">Nobody is named</span>'), ("How often the loads come", cycles or "not stated")]
    also = [("Heat", "The temperature of the part was not calculated.")] if not p.heat else []
    skipped = [(a, b + (f" How often the loads come: {cycles}. Nothing here says that the part carries that." if a == "Fatigue" and cycles else "")) for a, b in NOT_CHECKED + also]
    body = (f'<header><h1>{esc(s["name"])}</h1><p class="dim">Result of {esc(s["created"][:10])}. Every number is calculated, not tested.</p>'
            f'<div class="verdict {kind}"><b>{"&#10003;" if kind == "pass" else "&#10007;" if kind == "miss" else "?"} {head}</b>{esc(sentence)}{"<br>" + rests if rests else ""}</div></header>'
            + '<div class="tiles">' + "".join(f"<div><b>{esc(a)}</b>{esc(b)}</div>" for a, b in tiles) + "</div>"
            + '<div class="pictures">' + "".join(f'<figure><img src="{d}" alt="{esc(c)}"><figcaption>{esc(c)}</figcaption></figure>' for d, c in shown) + "</div>"
            + table(["", ""], facts) + '<section><h2>The loads</h2>' + _loads(p) + ("<h2>What the part feels</h2>" + _stresses(s, p) if peak else "")
            + "<h2>Numbers that are estimates</h2>" + listed + "<h2>What was NOT checked</h2>" + table(["", ""], [(f"<b>{a}</b>", b) for a, b in skipped])
            + f'<p class="dim">Stress right beside a support or a load is not read, check those joints by hand. CALDERA {esc(s["caldera"])}, problem file {esc(s["problem_file"])}. The full report is report.html.</p></section>')
    path = Path(out) if out else Path(folder)/"customer.html"
    path.write_text(f'<!DOCTYPE html><html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>{esc(s["name"])}: {head}</title><style>{STYLE}</style></head>'
                    f"<body><main>{body}</main></body></html>", encoding="utf-8")
    return path
