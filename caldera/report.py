"""
The report: one HTML file that opens anywhere, with no links to the outside.

It answers, in this order: does the part meet its limits, what does it look like, can it be
printed, how sure is the stress, how did the design come about, and what was not checked.
Every number comes from the finished part. What only the optimizer computed is labelled so.
"""
import base64
import html
import json
import platform
from dataclasses import replace
from datetime import datetime
from importlib.metadata import PackageNotFoundError, version
from io import BytesIO

import numpy as np

from . import __version__
from .heat_check import where_read
from .loads import triangle_areas
from .model import may_read
from .overhang import STEEP, hanging, islands, least_support

# one blue for all quantities (dark = more); green, amber and red only for verdicts
RAMP = ["#cce3fd", "#9cc8fa", "#66a8f4", "#338ced", "#1a68c0", "#0e3d7e"]
UNREAD, ABOVE = "#c2c2c2", "#dc3c3d"

STYLE = """
:root{--page:#f6f6f6;--card:#fff;--ink:#191919;--dim:#666;--grid:#e7e7e7;--axis:#c2c2c2;--s1:#257de0;--good:#0aac23;--warn:#fbb315;--bad:#dc3c3d}
@media (prefers-color-scheme:dark){:root{--page:#111;--card:#191919;--ink:#efefef;--dim:#9c9c9c;--grid:#303030;--axis:#474747;--s1:#338ced}}
*{box-sizing:border-box}
body{margin:0;background:var(--page);color:var(--ink);font:15px/1.5 system-ui,sans-serif}
main{max-width:1040px;margin:0 auto;padding:28px 20px 60px}
h1{font-size:28px;margin:0 0 2px}h2{font-size:19px;margin:0 0 4px}
p{margin:4px 0 12px;max-width:75ch}.dim{color:var(--dim)}
section{background:var(--card);border-radius:10px;padding:20px 22px;margin:16px 0}
.verdict{display:flex;gap:10px;align-items:center;font-size:18px;font-weight:600;margin:14px 0 0}
.mark{display:inline-flex;width:1.35em;height:1.35em;border-radius:50%;align-items:center;justify-content:center;color:#fff;font-size:.8em;font-weight:700;flex:none}
.good{background:var(--good)}.bad{background:var(--bad)}.warn{background:var(--warn);color:#191919}
.tiles{display:grid;grid-template-columns:repeat(auto-fit,minmax(210px,1fr));gap:16px;margin:16px 0}
.tile{background:var(--card);border-radius:10px;padding:16px 20px}
.tile b{display:block;font-size:30px;font-weight:600;line-height:1.25}
.scroll{overflow-x:auto}table{border-collapse:collapse;width:100%;font-size:14px}
th{text-align:left;font-weight:600;color:var(--dim)}th,td{padding:7px 14px 7px 0;border-bottom:1px solid var(--grid);vertical-align:top}
td.n,th.n{text-align:right;font-variant-numeric:tabular-nums}tr:last-child td{border-bottom:0}
td .mark{font-size:.7em;margin-right:7px;vertical-align:-2px}
figure{margin:0}figcaption{color:var(--dim);font-size:13px;margin-top:6px}
.pictures{display:grid;grid-template-columns:repeat(auto-fit,minmax(420px,1fr));gap:14px;margin-top:10px}.pictures img{width:100%;border-radius:8px;background:#fff}
.key{display:flex;gap:26px;flex-wrap:wrap;align-items:flex-end;font-size:13px;color:var(--dim);margin-top:10px}
.key i{display:inline-block;width:14px;height:14px;border-radius:3px;vertical-align:-2px;margin-right:6px}
.bar{width:260px;height:10px;border-radius:5px}.ends{display:flex;justify-content:space-between;width:260px;font-variant-numeric:tabular-nums}
.chart{position:relative;margin-top:14px}.chart svg{width:100%;height:auto;display:block;overflow:visible}.chart text{font:12px system-ui,sans-serif;fill:var(--dim)}
.chart .end{fill:var(--ink);font-weight:600}.tip{position:absolute;pointer-events:none;background:var(--card);border:1px solid var(--axis);border-radius:6px;padding:6px 10px;font-size:13px;white-space:nowrap;display:none}
.tip b{font-size:15px}.tip span{color:var(--dim)}
details{margin-top:10px}summary{cursor:pointer;color:var(--dim)}pre{overflow-x:auto;font-size:13px;background:var(--page);padding:14px;border-radius:8px}
li{margin:5px 0;max-width:85ch}
"""

SCRIPT = """
for (const box of document.querySelectorAll('.chart')) {
  const d = JSON.parse(box.dataset.points), svg = box.querySelector('svg'), tip = box.querySelector('.tip');
  const hair = svg.querySelector('.hair'), dot = svg.querySelector('.dot');
  const show = k => {
    const [px, py, name, value] = d[k], s = svg.clientWidth/svg.viewBox.baseVal.width;
    hair.setAttribute('x1', px); hair.setAttribute('x2', px); dot.setAttribute('cx', px); dot.setAttribute('cy', py);
    hair.style.display = dot.style.display = tip.style.display = 'block';
    tip.replaceChildren(Object.assign(document.createElement('b'), {textContent: value}), document.createElement('br'),
                        Object.assign(document.createElement('span'), {textContent: name}));
    tip.style.left = Math.min(px*s + 12, svg.clientWidth - tip.offsetWidth) + 'px'; tip.style.top = (py*s - 58) + 'px';
    box.dataset.at = k;
  };
  const hide = () => { hair.style.display = dot.style.display = tip.style.display = 'none'; };
  svg.addEventListener('pointermove', e => {
    const r = svg.getBoundingClientRect(), x = (e.clientX - r.left)*svg.viewBox.baseVal.width/r.width;
    let k = 0; d.forEach((p, i) => { if (Math.abs(p[0] - x) < Math.abs(d[k][0] - x)) k = i; }); show(k);
  });
  svg.addEventListener('pointerleave', hide); svg.addEventListener('blur', hide);
  svg.addEventListener('focus', () => show(d.length - 1));
  svg.addEventListener('keydown', e => {
    const step = {ArrowLeft: -1, ArrowRight: 1}[e.key];
    if (step) { e.preventDefault(); show(Math.max(0, Math.min(d.length - 1, +box.dataset.at + step))); }
  });
}
"""


# --------------------------------------------------------------------------- small pieces
def esc(x):
    return html.escape(str(x))


def num(x, digits=3, up=False):
    """A number with about `digits` figures, but never in 1e+03 style. `up` is for upper bounds, which must not be rounded down."""
    if x is None or not np.isfinite(x):
        return "-"
    decimals = min(max(0, digits - 1 - int(np.floor(np.log10(abs(x))))), 6) if x else 0
    if up:
        x = np.ceil(x*10**decimals - 1e-6)/10**decimals
    return f"{x:,.{decimals}f}"


def mark(kind):
    """Verdicts are never told by colour alone."""
    return {"good": '<span class="mark good" role="img" aria-label="passed">&#10003;</span>',
            "bad": '<span class="mark bad" role="img" aria-label="failed">&#10007;</span>',
            "warn": '<span class="mark warn" role="img" aria-label="note">!</span>'}[kind]


def table(head, rows, numbers=()):
    """Cells that are already HTML start with a tag; everything else is escaped."""
    cell = lambda c: c if isinstance(c, str) and c.startswith("<") else esc(c)
    row = lambda cells, tag: "<tr>" + "".join(f'<{tag}{" class=n" if i in numbers else ""}>{cell(c)}</{tag}>' for i, c in enumerate(cells)) + "</tr>"
    return f'<div class="scroll"><table>{row(head, "th")}{"".join(row(r, "td") for r in rows)}</table></div>'


def ticks(lo, hi, n=4):
    """Round numbers that cover lo to hi."""
    raw = max(hi - lo, 1e-12)/n
    step = 10.0**np.floor(np.log10(raw))
    step *= next(s for s in (1, 2, 2.5, 5, 10) if s*step >= raw*0.999)
    return np.arange(np.floor(lo/step), np.ceil(hi/step - 1e-9) + 1)*step


def line_chart(x, y, unit, x_name, limit=None, breaks=(), from_zero=True, width=1000, height=250):
    """One quantity over the iterations, as inline SVG with a crosshair, plus the numbers in a table.

    limit : (value, name) of a reference line. breaks : [(x, text)] thin upright lines."""
    x, y = np.asarray(x, float), np.asarray(y, float)
    left, right, top, bottom = 56, 120, 14, 30
    marks = ticks(min(0, y.min()) if from_zero else min(y.min(), limit[0] if limit else np.inf), max(y.max(), limit[0] if limit else -np.inf, 0 if from_zero else -np.inf))
    lo, hi = marks[0], marks[-1]
    px = lambda v: left + (width - left - right)*(v - x[0])/max(x[-1] - x[0], 1e-12)
    py = lambda v: height - bottom - (height - top - bottom)*(v - lo)/(hi - lo)
    out = [f'<svg viewBox="0 0 {width} {height}" tabindex="0" role="img" aria-label="{esc(x_name)} chart, last value {num(y[-1])} {esc(unit)}">']
    for m in marks:
        out.append(f'<line x1="{left}" x2="{width - right}" y1="{py(m):.1f}" y2="{py(m):.1f}" stroke="var(--{"axis" if m == lo else "grid"})"/>'
                   f'<text x="{left - 8}" y="{py(m) + 4:.1f}" text-anchor="end">{m:,.10g}</text>')
    for m in ticks(x[0], x[-1], 6):
        if x[0] <= m <= x[-1]:
            out.append(f'<text x="{px(m):.1f}" y="{height - 10}" text-anchor="middle">{m:,.10g}</text>')
    out.append(f'<text x="{width - right + 8}" y="{height - 10}">{esc(x_name)}</text>')
    for at, text in breaks:
        out.append(f'<line x1="{px(at):.1f}" x2="{px(at):.1f}" y1="{top}" y2="{height - bottom}" stroke="var(--axis)"/>'
                   f'<text x="{px(at) + 5:.1f}" y="{top + 10}">{esc(text)}</text>')
    if limit:
        out.append(f'<line x1="{left}" x2="{width - right}" y1="{py(limit[0]):.1f}" y2="{py(limit[0]):.1f}" stroke="var(--dim)" stroke-width="1.5" '
                   f'stroke-dasharray="6 4"/>')
    points = [(round(px(a), 1), round(py(b), 1)) for a, b in zip(x, y)]
    out.append('<polyline fill="none" stroke="var(--s1)" stroke-width="2" stroke-linejoin="round" stroke-linecap="round" points="'
               + " ".join(f"{a},{b}" for a, b in points) + '"/>')
    out.append('<line class="hair" y1="%d" y2="%d" stroke="var(--axis)" style="display:none"/>' % (top, height - bottom))
    a, b = points[-1]
    out.append(f'<circle cx="{a}" cy="{b}" r="5" fill="var(--s1)" stroke="var(--card)" stroke-width="2"/>'
               '<circle class="dot" r="5" fill="var(--s1)" stroke="var(--card)" stroke-width="2" style="display:none"/>')
    end, ref = b + 4, py(limit[0]) + 4 if limit else None
    if limit and abs(end - ref) < 15:                        # the two labels would touch: the higher value goes above
        end, ref = (min(end, ref) - 8, min(end, ref) + 8) if y[-1] >= limit[0] else (max(end, ref) + 8, max(end, ref) - 8)
    out.append(f'<text class="end" x="{width - right + 12}" y="{end:.1f}">{num(y[-1])} {esc(unit)}</text>')
    if limit:
        out.append(f'<text x="{width - right + 12}" y="{ref:.1f}">{esc(limit[1])} {num(limit[0])} {esc(unit)}</text>')
    out.append("</svg>")
    data = [[*p, f"{x_name} {v:g}", f"{num(w)} {unit}"] for p, v, w in zip(points, x, y)]
    numbers = table([x_name, unit], [(f"{v:g}", num(w, 4)) for v, w in zip(x, y)], numbers=(0, 1))
    return (f'<div class="chart" data-points="{esc(json.dumps(data))}">{"".join(out)}<div class="tip"></div></div>'
            f"<details><summary>The numbers</summary>{numbers}</details>")


# ------------------------------------------------------------------------------- pictures
def pictures(r):
    """[(caption, PNG)] of the finished part: in its design space, and its stress from two sides.
    `None` instead of the list, with the reason, where no picture can be drawn."""
    try:
        return _draw(r), None
    except Exception as err:                                # no graphics driver, no display, ...: the numbers still count
        return [], f"{type(err).__name__}: {err}"


def _upward(r, size):
    """Which way is up in the pictures. That is the direction of printing, if there is one. Else it is the axis with the largest
    forces, because weight, wheel loads and lifts are vertical as a rule. Without any force the part lies flat."""
    build = r.problem.manufacturing.build_direction
    if build is not None:
        return np.asarray(build, float)
    F = np.asarray(r.model.F)
    force = np.abs(F.reshape(-1, 3, F.shape[1]).sum(axis=0)).sum(axis=1)                # along x, y and z, all load cases together
    return np.eye(3)[force.argmax() if force.max() > 0 else size.argmin()]


def _frame(camera, points, aspect):
    """Turn a camera to the middle of these points as it sees them, and zoom until they just fit into the picture, with a margin of 5%.
    aspect: width/height of the picture."""
    for _ in range(3):                                                                  # turning moves the edges a little, so once more
        ahead = np.subtract(camera.focal_point, camera.position)
        far = np.linalg.norm(ahead)
        ahead = ahead/far
        right = np.cross(ahead, camera.up)
        right /= np.linalg.norm(right)
        up = np.cross(right, ahead)
        d = np.asarray(points, float) - camera.position
        x, y = (d @ right)/(d @ ahead), (d @ up)/(d @ ahead)                            # where a picture at distance 1 shows them
        camera.focal_point = camera.position + far*(ahead + (x.min() + x.max())/2*right + (y.min() + y.max())/2*up)
    half = max(np.ptp(x)/2/aspect, np.ptp(y)/2)/0.95
    camera.view_angle = 2*np.degrees(np.arctan(half))


def _draw(r):
    import pyvista as pv
    from matplotlib.colors import LinearSegmentedColormap
    from .mesh import boundary_faces
    solid = lambda X, F: pv.PolyData(np.asarray(X, float), np.c_[np.full(len(F), 3), F].ravel())
    space = solid(r.model.nodes, boundary_faces(r.model.tets)[0])
    outline = space.extract_feature_edges(30, boundary_edges=False, non_manifold_edges=False, manifold_edges=False)
    size = np.ptp(r.model.nodes, axis=0)
    up = _upward(r, size)
    side = np.eye(3)[np.where(np.abs(up) < 0.9, size, 0).argmax()]
    side -= (side @ up)*up
    front = np.cross(up, side/np.linalg.norm(side))
    middle, far = r.model.nodes.mean(axis=0), 3*np.linalg.norm(size)

    def shot(add, points, way):
        """A PNG of what `add` puts into the scene, seen from the direction `way` (side, front, up). All `points` are in the picture."""
        p = pv.Plotter(off_screen=True, window_size=(1100, 800), lighting="three lights")
        p.set_background("white")
        add(p)
        p.camera_position = [middle + far*(way[0]*side + way[1]*front + way[2]*up), middle, up]
        p.reset_camera()
        _frame(p.camera, points, 1100/800)
        p.reset_camera_clipping_range()
        image = p.screenshot(None, return_img=True)
        p.close()
        png = BytesIO()
        from PIL import Image
        Image.fromarray(image).save(png, format="PNG", optimize=True)
        return png.getvalue()

    look = dict(smooth_shading=True, split_sharp_edges=True, feature_angle=40)
    part = solid(r.part.vertices, r.part.triangles)

    def in_space(p):
        p.add_mesh(part, color="#8db9ec", **look)
        if outline.n_points:
            p.add_mesh(outline, color="#666666", line_width=1.5)
    above, below = (0.9, -1.1, 0.8), (-0.9, 1.1, -0.5)
    X = r.model.nodes
    out = [("The part in its design space", shot(in_space, X, above)), ("From the other side", shot(in_space, X, below))]
    if r.checked:
        F = np.asarray(boundary_faces(r.part.tets)[0])
        used, inv = np.unique(F, return_inverse=True)
        skin = solid(r.part.nodes[used], inv.reshape(-1, 3))
        skin["stress"] = highest_stress(r, used)
        top = r.problem.constraints.max_stress or float(np.nanmax(skin["stress"]))
        colours = LinearSegmentedColormap.from_list("ramp", RAMP)

        def stress(p):
            p.add_mesh(skin, scalars="stress", cmap=colours, clim=(0, top), nan_color=UNREAD, above_color=ABOVE, show_scalar_bar=False,
                       ambient=0.55, diffuse=0.5, specular=0.0, **look)                   # little shading, so that the colours stay readable
        X = skin.points
        out += [("Highest stress in any load case", shot(stress, X, above)), ("Highest stress, from the other side", shot(stress, X, below))]
        if _heat(r):
            skin["temperature"] = r.checked.temperatures[used]

            def warm(p):
                p.add_mesh(skin, scalars="temperature", cmap=colours, show_scalar_bar=False, ambient=0.55, diffuse=0.5, specular=0.0, **look)
            out += [("Temperature", shot(warm, X, above)), ("Temperature, from the other side", shot(warm, X, below))]
    return out


def highest_stress(r, nodes):
    """The highest stress in any load case at these nodes of the part. nan where it is read in none. Next to a load it is not read, but only in the load case
    that has this load: the verifier judges every load case as if it were the only one."""
    out = np.full(len(nodes), np.nan)
    for case, stress in r.checked.stress.items():
        alone = replace(r.problem, load_cases={case: r.problem.load_cases[case]})
        read = (where_read if _heat(r) else may_read)(alone, r.part.regions, r.part.nodes[nodes], r.model.exclude, r.checked.size)
        out[read] = np.fmax(out[read], stress[nodes[read]])
    return out


# --------------------------------------------------------------------------------- the page
def write_report(r, path):
    """Write the report of one result (pipeline.Result)."""
    parts = [_head(r), _tiles(r), _looks(r), _limits(r), _printing(r), _stress(r), _joints(r), _history(r), _notes(r), _scope(r), _inputs(r)]
    path.write_text('<!DOCTYPE html><html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">'
                    f"<title>{esc(r.problem.name)}</title><style>{STYLE}</style></head><body><main>{''.join(p for p in parts if p)}</main>"
                    f"<script>{SCRIPT}</script></body></html>", encoding="utf-8")


def _failed(r):
    from .part import wanted_gap
    from .pipeline import may_go, printable
    man = r.problem.manufacturing
    out = [n for n, _, _, met in r.checked.limits if not met] if r.checked else []
    return out + [n for n, _, ok in printable(r.part.checks, man.min_wall, wanted_gap(r.problem), may_go(r.problem)) if not ok]


def _head(r):
    failed, only = _failed(r), "Checked, not verified: the verifier does not know heat" if _heat(r) else ""
    if r.preview:
        verdict = mark("warn") + "Preview: from a coarse mesh, not verified"
    elif failed:
        verdict = mark("bad") + f"Fails {len(failed)} check{'s' if len(failed) > 1 else ''}: {esc(', '.join(failed))}" + (f". {only}" if only else "")
    elif only:
        verdict = mark("warn") + f"Meets every limit on two meshes and passes every printing check. {only}"
    else:
        verdict = mark("good") + "Meets every limit and passes every printing check"
    return (f"<header><h1>{esc(r.problem.name)}</h1><div class=dim>{datetime.now():%d %B %Y}, "
            f'{esc(r.problem.source.name if r.problem.source else "")}, caldera {__version__}</div><div class="verdict">{verdict}</div></header>')


def _tiles(r):
    p, v, c = r.problem, r.checked, r.part.checks
    space = r.model.V.sum()*p.material.density
    tiles = [("Mass", f"{num(r.part.mass)} g", f"{100*r.part.mass/space:.1f}% of the design space ({num(space)} g)")]
    limit, sy = p.constraints.max_stress, p.material.yield_stress
    if v:
        what = f"limit {num(limit)} MPa" if limit else f"{num(sy/v.peak)} times below yield ({num(sy)} MPa)" if sy else "no limit was set"
        if p.heat:
            tiles.append(("Highest temperature", f"{num(_hottest(v), 4, up=True)} °C", f"limit {num(p.constraints.max_temperature, 4)} °C" if p.constraints.max_temperature is not None else "no limit was set"))
        tiles.append(("Peak stress, checked on two meshes", f"{num(v.peak, up=True)} MPa" if v.bounded else "not bounded", what) if p.heat else
                     ("Peak stress, verified", f"≤ {num(v.peak, up=True)} MPa" if v.bounded else "not bounded", what))
        tiles += [(f"Movement of {d.region}", f"{num(max(u.values())*(1 + v.stiffness_error))} mm", f"limit {num(d.limit)} mm")
                  for d, u in zip(p.constraints.max_displacement, v.displacement)]
    elif r.design.info["peak"]:
        tiles.append(("Peak stress, coarse mesh", f"{num(max(r.design.info['peak'].values()))} MPa", "on the finished part it was 8 to 61% higher in the three examples"))
    if c["thinnest_wall"]:
        man = p.manufacturing.min_wall
        tiles.append(("Thinnest wall", f"{c['thinnest_wall']:.2f} mm", f"asked for {man:g} mm" if man else "no minimum was given"))
    return '<div class="tiles">' + "".join(f'<div class="tile"><span class=dim>{esc(a)}</span><b>{esc(b)}</b><span class=dim>{esc(t)}</span></div>'
                                           for a, b, t in tiles) + "</div>"


def _hottest(v):
    """The highest temperature with the last step in it, as it is compared with a limit (heat_check)."""
    return v.highest


def _looks(r):
    shots, why = pictures(r)
    if not shots:
        return f"<section><h2>Pictures</h2><p class=dim>None could be drawn on this computer ({esc(why)}). part.vtu holds the same fields.</p></section>"
    figures = "".join(f'<figure><img alt="{esc(t)}" src="data:image/png;base64,{base64.b64encode(png).decode()}"><figcaption>{esc(t)}</figcaption></figure>'
                      for t, png in shots)
    key = ""
    if r.checked:
        limit = r.problem.constraints.max_stress
        read = max(v for v in [limit or r.checked.whole])
        key = (f'<div class="key"><div><div class="bar" style="background:linear-gradient(90deg,{",".join(RAMP)})"></div>'
               f'<div class="ends"><span>0</span><span>{num(read)} MPa{" (limit)" if limit else ""}</span></div></div>'
               + (f'<div><i style="background:{ABOVE}"></i>above the limit</div>' if limit else "")
               + f'<div><i style="background:{UNREAD}"></i>not read: closer than {num(r.model.exclude)} mm to a support or {"a force" if _heat(r) else "load"}</div></div>'
               + ("<p class=dim>Colours show the finest reading. The values in the tables below are higher, because they contain the change from mesh to mesh. "
                  f"Temperature: from {num(float(r.checked.temperatures.min()), 4)} °C (light) to {num(float(r.checked.temperatures.max()), 4)} °C (dark).</p>" if _heat(r) else
                  "<p class=dim>Colours show the whole-part model. The verified peak in the table below is higher, because it is computed on finer meshes.</p>"))
    return f'<section><h2>The part</h2><div class="pictures">{figures}</div>{key}</section>'


def _limits(r):
    from .pipeline import used
    if not r.checked:
        return ""
    up = r.checked.rising
    rows = [(f"<span>{mark('good' if met else 'bad')}{esc(n)}</span>", num(limit, 4), f"{num(up[n], 4)} and rising" if n in up else num(value, 4),
             "not bounded" if n in up else f"{100*used(_heat(r), n, value, limit):.1f}%") for n, value, limit, met in r.checked.limits]
    if not rows:
        return ""
    what = (f"Every value is the finest of two readings plus {_often(r.checked)} its change from one mesh to the next. The used share of a temperature counts from {_heat(r).zero:g} °C." if _heat(r) else
            f"Stress is an upper estimate; compliance and displacement include the estimated error of the mesh ({100*r.checked.stiffness_error:.1f}%).")
    return (f"<section><h2>Limits</h2><p class=dim>Values of the finished part. {what}</p>" + table(["Limit", "Allowed", "Found", "Used"], rows, (1, 2, 3)) + "</section>")


def _overhang_note(r):
    if r.problem.constraints.max_overhang:
        return ""
    return " The problem file sets no limit on overhangs (constraints.max_overhang), so they are only measured."


def _support(r):
    """What a printer has to support, as rows (question, answer)."""
    X, F, way = r.part.vertices, r.part.triangles, r.problem.manufacturing.build_direction
    whole = triangle_areas(X, F).sum()

    def size(area):
        return f"{num(area/100)} cm² ({100*area/whole:.0f}% of the surface)" if area > 1e-4*whole else "none"

    def along(u):
        axis = np.abs(u).argmax()
        name = ("-" if u[axis] < 0 else "") + "xyz"[axis]
        return "along " + (name if np.abs(u[axis]) > 1 - 1e-6 else "(" + ", ".join(f"{q:.2f}" for q in u) + ")")
    best, least = least_support(X, F)
    name = f"undersides flatter than {STEEP:g}°, which need support"
    tips = islands(r.part.nodes, r.part.tets, best if way is None else way)
    row = (f"places that start in mid-air, printed {along(best if way is None else way)}", f"{tips}, which need support too" if tips else "none")
    if way is None:
        return [(name, f"{size(least)}, printed {along(best)}, the best of 500 directions"), row]
    return [(f"{name}, printed {along(way)}", f"{size(hanging(X, F, [way])[0])}. Least: {size(least)} {along(best)}"), row]


def _printing(r):
    from .part import wanted_gap
    from .pipeline import may_go, printable
    man, c = r.problem.manufacturing, r.part.checks
    rows = [(f"<span>{mark('good' if ok else 'bad')}{esc(a)}</span>", b) for a, b, ok in printable(c, man.min_wall, wanted_gap(r.problem), may_go(r.problem))]
    if c["holes"] is not None:
        made = c["holes"] - c["cad_holes"]
        rows.append((f"{c['holes']} openings go all the way through", f"the design space has {c['cad_holes']}"
                     + (f", the optimizer opened {made} more" if made > 0 else f", {-made} of them lost the material around them" if made < 0 else "")))
    if c["thinnest_cad_wall"] and man.min_wall and c["thinnest_cad_wall"] < man.min_wall:
        rows.append((f"<span>{mark('warn')}the geometry file has a thinner wall</span>", f"{c['thinnest_cad_wall']:.2f} mm, both sides given"))
    rows += _support(r)
    rows.append(("size", " x ".join(num(s) for s in c["size"]) + f" mm, {c['triangles']:,} triangles"))
    return ("<section><h2>Can it be printed?</h2><p class=dim>Measured on the triangles in part.stl." + _overhang_note(r) + "</p>"
            + table(["Check", "Found"], rows) + "</section>")


def _stress(r):
    v = r.checked
    if not v:
        return ""
    shown = [k for k in v.checks if k.upper > 0.5*min(v.peak, k.limit or np.inf)] or v.checks
    row = lambda k: (", ".join(f"{q:.1f}" for q in k.x), k.case + (f" (near {k.zone})" if k.zone else ""), " → ".join(num(q) for q in k.levels), num(k.estimate),
                     num(k.upper, up=True), num(k.limit) if k.limit else "-", "does not settle" if k.growing else "settles" if len(k.levels) > 2 else "two meshes" if _heat(r) else "ruled out early")
    head = ["Place (mm)", "Load case", "MPa on finer and finer meshes", "Extrapolated", "At most", "Limit", "Trend"]
    far = (f" At the hottest place left out, the stress would have to be at least {np.floor(100*v.needed)/100:.2f} times what the whole part reads there. "
           f"Among the places checked, the largest such factor was {np.ceil(100*v.rise)/100:.2f}.") if np.isfinite(v.needed) else ""
    columns = [i for i in range(len(head)) if i != 3 or not _heat(r)]                       # two meshes are not enough to extrapolate
    show = lambda checks: table([head[i] for i in columns], ([q[i] for i in columns] for q in map(row, checks)), range(3, len(columns) - 1))
    more = f"<details><summary>All {len(v.checks)} readings</summary>{show(v.checks)}</details>" if len(v.checks) > 12 else ""
    if _heat(r):
        return (f"<section><h2>How sure are stress and temperature?</h2><p>Less sure than without heat. The verifier does not know heat, so this part was only solved twice: with {len(r.part.tets):,} "
                f"quadratic elements of about {num(v.size, 2)} mm, and with 8 times as many of half that size. “At most” is the finest reading plus {_often(v)} its change from the first mesh to the second. That is "
                f"enough if every finer mesh {'takes away what is expected at such an edge (see the notes)' if v.often >= 1.05 else 'at least halves the error'}. Two meshes cannot show that it does, so it is an assumption, and this is a check and not a verification.</p><p>"
                f"Highest temperature: {num(v.hottest[0], 4)} °C on the first mesh, {num(v.hottest[1], 4)} °C on the second, at {', '.join(f'{q:.1f}' for q in v.where)} mm.</p>"
                f"{show(shown[:12])}{more}</section>")
    return (f"<section><h2>How sure is the stress?</h2><p>One mesh reads peaks too low. So the whole part was solved with {len(r.part.tets):,} quadratic elements of about "
            f"{num(v.size, 2)} mm, and {v.places} hot places were cut out and solved again with elements half and a quarter that size, and finer still where that left a doubt. “At most” is the finest reading "
            "plus 1.25 times the change still expected (grid convergence index). It is an estimate with a safety factor, not a proof. Places were added until no "
            f"other one was likely to exceed the highest one, separately for every stress limit.{far}</p>{table(head, map(row, shown[:12]), (3, 4, 5))}{more}</section>")


def _joints(r):
    """What the ball joints carry: the numbers for choosing rod ends and bolts."""
    if not r.checked or not r.checked.forces:
        return ""
    rows = [(name, case, *(num(q, 4) if abs(q) >= 0.5 else "0" for q in f), num(float(np.linalg.norm(f)), 4))
            for name, cases in r.checked.forces.items() for case, f in cases.items()]
    return ("<section><h2>What do the joints carry?</h2><p>The force of each ball joint on the part, in N. A ball joint carries no moment. "
            f"Use these forces to choose the rod ends and bolts.</p>{table(['Joint', 'Load case', 'x', 'y', 'z', 'Total'], rows, (2, 3, 4, 5))}</section>")


def _history(r):
    steps = [h for one in r.histories for h in one]
    if len(steps) < 2 and len(r.rounds) < 2:
        return ""
    return "<section><h2>How the design came about</h2>" + (_iterations(r, steps) if len(steps) > 1 else "<p class=dim>The density was given, not optimized here.</p>") + _rounds(r) + "</section>"


def _iterations(r, steps):
    starts = np.cumsum([0] + [len(one) for one in r.histories])[1:-1]
    breaks = [(int(s) + 1, f"round {k + 2}") for k, s in enumerate(starts) if r.histories[k + 1]]
    x = np.arange(1, len(steps) + 1)
    out = ["<p class=dim>The optimizer’s own numbers, from its coarse mesh.</p>"]
    if r.problem.objective == "mass":
        out.append("<h3>Mass</h3>" + line_chart(x, [h["mass"] for h in steps], "g", "iteration", breaks=breaks))
    else:
        out.append("<h3>Compliance, compared with a solid block</h3>" + line_chart(x, [h["objective"] for h in steps], "x", "iteration", breaks=breaks))
    out.append("<h3>The tightest limit</h3>" + line_chart(x, [100*(1 + h["violation"]) for h in steps], "%", "iteration", (100, "limit"), breaks))
    return "".join(out)


def _heat(r):
    """The heat block of the problem, if it has one."""
    return getattr(getattr(r, "problem", None), "heat", None)


def _often(v):
    """How much of the last step from mesh to mesh is added to a reading, in words (heat_check.slowest)."""
    return "all of" if v.often < 1.05 else f"{v.often:.1f} times"


def _rounds(r):
    if len(r.rounds) < 2:
        return ""
    rows = [(k["round"], k["iterations"] or "-", num(k["design_mass"], 4), num(k["mass"], 4), f"{num(k['rising'], 4)} and rising" if k.get("rising") else num(k["peak"], 4), k["worst"][0] if k["worst"] else "-",
             f"<span>{mark('good' if k['ok'] else 'bad')}{k['verdict']}</span>") for k in r.rounds]
    did = [f"When the {'checked' if _heat(r) else 'verified'} part missed a limit, the optimizer was told where its own numbers were off and by how much, and went on from its last design."
           ] if any(not now["kept"] and not before["ok"] for before, now in zip(r.rounds, r.rounds[1:])) else []
    did += ["A part that met every limit but was cooler than it had to be was optimized once more, and the best part that meets every limit is the result."
            ] if _heat(r) and any(k["ok"] for k in r.rounds[:-1]) else []
    did += [f"Round {k['round']} kept the best layout so far, with {k['kept']}." for k in r.rounds if k["kept"]]
    return ("<h3>Rounds</h3><p class=dim>" + " ".join(did) + "</p>"
            + table(["Round", "Iterations", "Design (g)", "Part (g)", "Checked peak (MPa)" if _heat(r) else "Verified peak (MPa)", "Tightest limit", "Limits"], rows, (1, 2, 3, 4)))


def _notes(r):
    if not r.notes:
        return ""
    return "<section><h2>Notes</h2><ul>" + "".join(f"<li>{esc(n[:1].upper() + n[1:])}</li>" for n in r.notes) + "</ul></section>"


def _scope(r):
    warm = ["The analysis is linear and static, and the temperatures are the ones that stay when nothing changes any more. Warming up and cooling down can stress a part more than that.",
            "Stiffness, strength, conductivity and expansion are the same at every temperature. Creep, fatigue, buckling, vibration and impact are not covered.",
            "Every surface that is not in the heat block is insulated, also the ones that the optimizer made. No air and no radiation cools them."]
    items = [*(warm if _heat(r) else ["The analysis is linear and static. Fatigue, buckling, vibration, impact and temperature are not covered."]),
             "The material is the same everywhere and in every direction. Printed metal has pores, a rough skin, residual stress, and depends on the build direction.",
             "Supports are perfectly rigid" + (" (ball joints turn without friction)" if any(s.joint == "ball" for s in r.problem.supports) else "")
             + " and loads are spread as the problem file says. Bolt preload and contact are not modelled.",
             f"Stress closer than {num(r.model.exclude)} mm to a support or a {'force' if _heat(r) else 'load'} is not read: at a rigid edge the model’s stress is not real. Check those joints by hand."]
    return "<section><h2>What this does not tell you</h2><ul>" + "".join(f"<li>{esc(t)}</li>" for t in items) + "</ul></section>"


def _inputs(r):
    p, m = r.problem, r.problem.material
    vec = lambda v: "[" + ", ".join(num(q, 4) if q else "0" for q in v) + "]"
    rows = [("material", f"{m.name}: E {num(m.E, 4)} MPa, Poisson {m.nu:g}, {num(m.density*1e3)} g/cm³" + (f", yield {num(m.yield_stress)} MPa" if m.yield_stress else "")),
            ("supports", "; ".join(f"{s.region} {'on a ball joint, ' if s.joint == 'ball' else ''}held in {', '.join('xyz'[k] for k in s.axes)}" for s in p.supports))]
    if p.heat:
        rows += [("heat", f"conductivity {m.conductivity:.4g} W/(m K), expansion {1e6*m.expansion:.4g} um/(m K), no thermal stress at {p.heat.reference:.4g} °C")]
        rows += [(f"heat at {s.region}", f"held at {s.temperature:.4g} °C" if s.temperature is not None else f"flux of {s.flux/10:.4g} W/cm²" if s.flux is not None else
                  f"convection, {1e3*s.convection:.4g} W/(m² K) and a fluid of {s.fluid:.4g} °C") for s in p.heat.surfaces]
    for case, loads in p.load_cases.items():
        text = [] if loads else ["the heat alone"]
        for l in loads:
            text.append(f"{l.region}: " + ", ".join(t for t, on in ((f"force {vec(l.force)} N", np.any(l.force)), (f"moment {vec(l.moment)} N mm", np.any(l.moment)),
                                                                    (f"pressure {num(l.pressure)} MPa", l.pressure)) if on) + f", spread: {l.spread}")
        rows.append((f"load case {case}" + (f" ({'hot' if case in p.heat.hot else 'cold'})" if p.heat else ""), "; ".join(text)))
    rows.append(("design mesh", f"{len(r.model.tets):,} linear tets of about {num(r.model.mesh.size, 2)} mm"))
    if r.checked:
        rows.append(("mesh of the finished part", f"{len(r.part.tets):,} quadratic tets of about {num(r.checked.size, 2)} mm"))
    rows.append(("computing time" + (" since the last start" if _heat(r) else ""), f"{r.seconds/60:.1f} minutes"))
    rows.append(("software", f"caldera {__version__}, Python {platform.python_version()}, " + ", ".join(f"{n} {_version(n)}" for n in ("numpy", "scipy", "gmsh", "tetgen", "mmgpy", "manifold3d"))))
    text = p.source.read_text(encoding="utf-8") if p.source and p.source.exists() else None
    return ("<section><h2>Inputs</h2>" + table(["", ""], rows) + (f"<details><summary>The problem file</summary><pre>{esc(text)}</pre></details>" if text else "") + "</section>")


def _version(name):
    try:
        return version(name)
    except PackageNotFoundError:
        return "(not installed)"
