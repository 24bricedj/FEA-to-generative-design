"""
The numbers of the first and of the second frozen verifier, side by side.

    python break-testing/old_and_new.py         prints the tables and writes them to results/verifier-2/old_and_new.md

The parts are the same to the last node, only the judge has changed (VERIFIER_FLAWS.md, flaw 5). A number is an upper bound in MPa, calculated and not
tested, rounded up. Bold: the limit is missed. "x rises": the stress at one place still grew on the finest mesh, x is what was read there, and there is no bound.
A verdict that is better than the old one is marked, because the new verifier must never be the friendlier one. Look closer there before you use it.
"""
import json
import sys
from math import ceil

from folders import NUMBERS, RESULTS

sys.stdout.reconfigure(encoding="utf-8")
SAME, WORSE, BETTER, OPEN = "same", "**now it misses**", "**FRIENDLIER than before: look closer**", "not calculated yet"


def cell(q):
    """(value, met, what rises) as text."""
    if q is None:
        return "–"
    value, met, rises = q
    text = f"{ceil(value - 1e-9)}" + (f", {ceil(rises)} rises" if rises is not None else "")
    return text if met else f"**{text}**"


def verdict(old, new):
    if old is None or new is None:
        return OPEN if new is None else "new"
    return SAME if old[1] == new[1] else WORSE if old[1] else BETTER


def final(folder):
    """(part, limit) -> (value, met, what rises), and the mass of every part."""
    file, out, mass = folder/"final"/"numbers.json", {}, {}
    for name, v in (json.loads(file.read_text(encoding="utf-8")) if file.exists() else {}).items():
        mass[name] = v["mass"]
        for q in v["limits"]:
            if q["name"].startswith("max_stress"):
                out[name, q["name"], q["limit"]] = q["value"], q["met"], v["rising"].get(q["name"])
    return out, mass


def tilt(folder):
    """(part, angle, limit) -> (value, met, what rises), and the largest angle that passes."""
    out, allowed = {}, {}
    for file in sorted((folder/"tilt").glob("*.json")):
        v = json.loads(file.read_text(encoding="utf-8"))
        if "angle" in v:
            for name, value, limit, met in v["stress"]:
                out[v["part"], v["angle"], name, limit] = value, met, v["rising"].get(name)
        else:
            allowed[v["part"]] = "none: misses a limit without any tilt" if v["passes"] is None else f"{v['passes']:g}° (not {v['fails']:g}°)"
    return out, allowed


def tables():
    where = lambda name: "near the bolts" if "bolts" in name else "part"
    (old, m1), (new, m2) = final(RESULTS), final(NUMBERS)
    moved = [n for n in m2 if n in m1 and abs(m1[n] - m2[n]) > 1e-6*m1[n]]
    if moved:
        raise SystemExit(f"not the same part in both runs: {', '.join(moved)}")
    lines = ["## Final numbers (MPa, upper bounds, calculated)", "", "| Part | Mass | Where | Limit | First verifier | Second verifier | Verdict |", "|---|---|---|---|---|---|---|"]
    for key in list(old) + [k for k in new if k not in old]:
        a, b = old.get(key), new.get(key)
        lines.append(f"| {key[0]} | {(m1 | m2)[key[0]]:.1f} g | {where(key[1])} | {key[2]:g} | {cell(a)} | {cell(b)} | {verdict(a, b)} |")
    (old, a1), (new, a2) = tilt(RESULTS), tilt(NUMBERS)
    lines += ["", "## Loads tilted towards the worst side (MPa, upper bounds, calculated)", "", "| Part | Tilt | Where | Limit | First verifier | Second verifier | Verdict |", "|---|---|---|---|---|---|---|"]
    for key in sorted(set(old) | set(new)):
        a, b = old.get(key), new.get(key)
        lines.append(f"| {key[0]} | {key[1]:g}° | {where(key[2])} | {key[3]:g} | {cell(a)} | {cell(b)} | {verdict(a, b)} |")
    lines += ["", "## Largest tilt that passes", "", "| Part | First verifier | Second verifier |", "|---|---|---|"]
    lines += [f"| {n} | {a1.get(n, '–')} | {a2.get(n, OPEN)} |" for n in sorted(set(a1) | set(a2))]
    return "\n".join(lines) + "\n"


if __name__ == "__main__":
    text = tables()
    NUMBERS.mkdir(parents=True, exist_ok=True)
    (NUMBERS/"old_and_new.md").write_text(text, encoding="utf-8")
    print(text)
