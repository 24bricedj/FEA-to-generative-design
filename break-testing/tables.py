"""Prints the tables of the reports.   python break-testing/tables.py robustness|simjeb

robustness: from what this verifier has found, in results/verifier-2/break. simjeb: from results/break, still judged by the first one."""
import json
import sys

from robustness import NEW, OUT

LONG = {"as_made": "as planned", "tilt5": "each load tilted 5°, worst side", "tilt10": "each load tilted 10°, worst side", "load10": "all loads +10%", "thin": "all walls 0.1 mm thinner"}
CASES = ("vertical", "horizontal", "diagonal", "torsion")


def highest(d, case, zone):
    """(at most, highest computed) of a load case, over the directions that were tried for it, from places that settle; and what rises."""
    rows = [z[zone] for c, z in d["cases"].items() if c.split(" ")[0] == case and zone in z]
    best = max(rows, key=lambda r: r["computed"])
    return max(r["at_most"] for r in rows), best["computed"], sum(len(r["rising"]) for r in rows), max([q["levels"][-1] for r in rows for q in r["rising"]], default=0)


def robustness():
    for name in ("ours", "winner"):
        for zone, limit in (("part", 706), ("bolts", 600)):
            print(f"\n{name}, {zone}, limit {limit}: at most (computed)\n| Change | " + " | ".join(CASES) + " | Verdict |")
            for s, text in LONG.items():
                d = json.loads((NEW/f"{name}_{s}.json").read_text())
                h = [highest(d, c, zone) for c in CASES]
                top = max(q[0] for q in h)
                print(f"| {text} | " + " | ".join(f"{a:.0f} ({b:.0f}){' ^%.0f' % r if n and r > b else ''}" for a, b, n, r in h) + f" | {'meets' if top <= limit else 'MISSES'} |")
        for s in LONG:
            d = json.loads((NEW/f"{name}_{s}.json").read_text())
            print(name, s, "stiffness", {n.split()[1]: f"{a/b:.2f}" for n, a, b, k in d["limits"] if "compliance" in n}, "C", {c: round(v) for c, v in d["compliance"].items()}, "bounded", d["bounded"], "needed", d["needed"])


def simjeb():
    for f in sorted((OUT/"simjeb").glob("*.json"), key=lambda f: json.loads(f.read_text())["mass"]):
        d = json.loads(f.read_text())
        print(f"\n{d['id']} {d['category']} {d['mass']:.0f} g (published {d['mass_published']:.0f}), bounded {d['bounded']}, {d['tets']} tets, {d['places']} places, {d['seconds']:.0f} s")
        for c in CASES:
            zones = [z for z in ("part", "bolts") if z in d["cases"].get(c, {})]
            h = [highest(d, c, z) for z in zones]
            print(f"   {c:10s} published {d['published'][c]:6.0f}  verified {max((q[1] for q in h), default=0):6.0f} at most {max((q[0] for q in h), default=0):6.0f}  rising up to {max((q[3] for q in h), default=0):6.0f}"
                  f"  anywhere, one mesh {d['whole_part_anywhere'][c]:6.0f}  moved {d['moved'][c]:.3f} / {d['published_moved'][c]:.3f}")


if __name__ == "__main__":
    {"robustness": robustness, "simjeb": simjeb}[sys.argv[1]]()
