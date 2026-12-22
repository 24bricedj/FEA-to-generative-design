"""Turn the nested-mesh checks of one part into one verified peak stress.

Reads the *_spots.json files that submodel_converge.py writes (one file per run;
different ball radii or level counts go in different runs). For every
location-and-load-case check it takes the last three levels s(h), s(h/2), s(h/4)
and reports

  finest   s(h/4), the stress computed on the finest mesh
  p        observed rate:  2^p = [s(h) - s(h/2)] / [s(h/2) - s(h/4)]
  s*       Richardson:     s* = s(h/4) + [s(h/4) - s(h/2)] / (2^p - 1)
  upper    s(h/4) + Fs |s(h/4) - s(h/2)| / (2^p - 1)

For s* and upper, p is clamped to [0.5, 1]:
  * below 0.5, 1/(2^p - 1) explodes (p = 0.01 turned a 359 MPa spot into 2110),
    and a spot creeping up by a few MPa per level is converging slowly, not diverging;
  * above 1 is faster than stress can converge in linear tets (the derived rate is
    1), so it is noise and would make the band too small.
upper is Roache's grid convergence index (GCI) for three or more meshes, Fs = 1.25:
the extrapolated error plus a 25% safety factor. The verified peak of the part is the
largest 'upper' over every check, so it already carries the uncertainty.

    python summarize_verification.py ge_jk3_R6_spots.json ge_jk3_R3p5_4lev_spots.json ...
"""
import json
import sys

import numpy as np

FS = 1.25
P_MIN, P_MAX = 0.5, 1.0
LIMIT = 706.0


def judge(levels):
    s0, s1, s2 = levels[-3:]
    d1, d2 = s1 - s0, s2 - s1
    p_obs = np.log2(d1/d2) if d1*d2 > 0 else np.nan
    p = P_MIN if not np.isfinite(p_obs) else float(np.clip(p_obs, P_MIN, P_MAX))
    k = 1.0/(2**p - 1)
    return dict(finest=s2, p_obs=p_obs, p=p,
                s_star=max(s2, s2 + d2*k), upper=s2 + FS*abs(d2)*k)


def main(files):
    rows = []
    for f in files:
        for r in json.load(open(f)):
            j = judge(r["levels"])
            rows.append(dict(run=f.replace("_spots.json", ""), case=r["case"],
                             why=r["why"], x=r["x"], levels=r["levels"], **j))
    rows.sort(key=lambda r: -r["upper"])
    print(f"{len(rows)} location-and-load-case checks from {len(files)} runs\n")
    print("| case | location | run | stress by level (MPa) | p obs | s* | upper (GCI) |")
    print("|:---|:---|:---|:---|:---:|:---:|:---:|")
    for r in rows[:12]:
        lv = " → ".join(f"{v:.0f}" for v in r["levels"])
        po = f"{r['p_obs']:.2f}" if np.isfinite(r["p_obs"]) else "—"
        print(f"| {r['case']} | {r['why']} ({r['x'][0]:.0f}, {r['x'][1]:.0f}, {r['x'][2]:.0f})"
              f" | {r['run']} | {lv} | {po} | {r['s_star']:.0f} | {r['upper']:.0f} |")
    print("\nworst per load case:")
    for case in ("ver", "hor", "dia", "tor"):
        c = [r for r in rows if r["case"] == case]
        if c:
            w = c[0]
            print(f"  {case}: finest {max(r['finest'] for r in c):.0f}, "
                  f"s* {max(r['s_star'] for r in c):.0f}, upper {w['upper']:.0f} MPa  ({w['why']}, {w['run']})")
    top = rows[0]
    print(f"\nlargest stress computed on any finest mesh: {max(r['finest'] for r in rows):.0f} MPa")
    print(f"largest Richardson estimate s*:              {max(r['s_star'] for r in rows):.0f} MPa")
    print(f"VERIFIED PEAK (largest upper bound):         {top['upper']:.0f} MPa "
          f"= {100*(1 - top['upper']/LIMIT):.1f}% under the {LIMIT:.0f} MPa limit")


if __name__ == "__main__":
    main(sys.argv[1:])
