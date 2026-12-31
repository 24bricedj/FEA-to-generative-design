"""
The numbers of the second and of the third frozen verifier, side by side.

    python break-testing/old_and_new.py         prints the tables and writes them to results/verifier-3/old_and_new.md

The parts are the same to the last node, only the judge has changed (VERIFIER_FLAWS.md). A number is an upper bound in MPa, calculated and not
tested, rounded up. "x rises": the stress at one place still grew on the finest mesh, x is what was read there, and there is no bound.

passes: every limit is met with 1% to spare or more. marginal: every limit is met, but one with less than 1% to spare. misses: a limit is missed, or a stress has no bound.
A verdict that has changed is bold, in whichever direction. Look closer before you use a row that is marked: the new verifier is friendlier, or it sees much less than the old one did.
Numbers that any other verifier or other code has found are left out.
"""
import json
import sys
from math import ceil

from folders import JUDGE, NUMBERS, OLD, SECOND, ours

sys.stdout.reconfigure(encoding="utf-8")
STATES, SPARE = ("passes", "marginal", "misses"), 0.01                       # from good to bad
LESS, GONE, OPEN = ", **but it sees much less: look closer**", "**no longer checked: look closer**", "not calculated yet"
DENSITY = 2.796/2.81                                                         # 7075-T6 since 27 December 2026: the same part, 0.5% lighter on paper


def state(q, limit):
    """q: (value, met, what rises)."""
    return "misses" if not q[1] else "marginal" if q[0] > (1 - SPARE)*limit else "passes"


def cell(q, limit):
    if q is None:
        return "–"
    value, _, rises = q
    return (f"{ceil(value - 1e-9)}" if value > 100 else f"{value:.4g}") + (f", {ceil(rises)} rises" if rises is not None else "") + f" ({state(q, limit)})"


def verdict(old, new, judged, limit):
    """`judged`: the new verifier has answered for this part, so a limit without an answer is missing and not just open."""
    if old is None or new is None:
        return "new" if new else GONE if judged else OPEN
    a, b = (state(q, limit) for q in (old, new))
    if a != b:
        return f"**{a} -> {b}**" + (", **friendlier than before: look closer**" if STATES.index(b) < STATES.index(a) else "")
    return "same" + (LESS if new[0] < 0.95*old[0] or (old[2] is not None and new[2] is None) else "")


def same_parts(old, new):
    """Stop if a part does not have one and the same mass in both runs. old, new: part -> its masses."""
    equal = lambda a, b: any(abs(q*a - b) <= 1e-6*b for q in (1, DENSITY))
    moved = [n for n in new if not all(equal(a, b) for a in old.get(n, []) + new[n] for b in new[n])]
    if moved:
        raise SystemExit(f"not the same part in both runs: {', '.join(moved)}")


def final(folder, mine):
    """(part, limit) -> (value, met, what rises), and the mass of every part."""
    file, out, mass = folder/"final"/"numbers.json", {}, {}
    for name, v in (json.loads(file.read_text(encoding="utf-8")) if file.exists() else {}).items():
        if not mine(v):
            continue
        mass[name] = [v["mass"]]
        for q in v["limits"]:
            out[name, q["name"], q["limit"]] = q["value"], q["met"], v["rising"].get(q["name"])
    return out, mass


def tilt(folder, mine):
    """(part, angle, limit) -> (value, met, what rises), the largest angle that passes, and all masses of every part."""
    out, allowed, mass = {}, {}, {}
    for file in sorted((folder/"tilt").glob("*.json")):
        v = json.loads(file.read_text(encoding="utf-8"))
        if not mine(v):
            continue
        mass.setdefault(v["part"], []).append(v["mass"])
        if "angle" in v:
            for name, value, limit, met in v["stress"]:
                out[v["part"], v["angle"], name, limit] = value, met, v["rising"].get(name)
        else:
            allowed[v["part"]] = "none: misses a limit without any tilt" if v["passes"] is None else f"{v['passes']:g}° (not {v['fails']:g}°)"
    return out, allowed, mass


def whole(found, name):
    """A part is as good as the worst of its limits. Returns that state, and the limit it comes from."""
    mine = [(STATES.index(state(q, k[-1])), q[0]/k[-1], k) for k, q in found.items() if k[0] == name]
    if not mine:
        return None, ""
    worst, share, key = max(mine)
    return STATES[worst], f"{key[1]}: " + (f"{found[key][2]:.0f} and rising" if found[key][2] is not None else f"{100*abs(1 - share):.1f}% {'to spare' if share <= 1 else 'over'}")


def tables():
    where = lambda name: "near the bolts" if "bolts" in name else "part" if name.startswith("max_stress") else name
    second = lambda v: v.get("verifier") == SECOND
    (old, m1), (new, m2) = final(OLD, second), final(NUMBERS, ours)
    same_parts(m1, m2)
    names = list(dict.fromkeys(k[0] for k in [*old, *new]))
    lines = [f"Second verifier: {SECOND}. Third verifier: {JUDGE}. Calculated, not tested.", "", "## Verdict of every part", "", "| Part | Second verifier | Third verifier | What decides now |", "|---|---|---|---|"]
    for name in names:
        (a, _), (b, why) = whole(old, name), whole(new, name)
        lines.append(f"| {name} | {a or '–'} | " + ((b if a in (None, b) else f"**{b}** ({'worse' if STATES.index(b) > STATES.index(a) else 'BETTER: look closer'})") if b else OPEN) + f" | {why} |")
    lines += ["", "## Final numbers (stress in MPa, upper bounds)", "", "Limits on stiffness, displacement and overhang are only listed if one of the two verdicts is not `passes`.", "",
              "| Part | Mass | Where | Limit | Second verifier | Third verifier | Verdict |", "|---|---|---|---|---|---|---|"]
    for key in list(old) + [k for k in new if k not in old]:
        a, b = old.get(key), new.get(key)
        if key[1].startswith("max_stress") or any(q and state(q, key[2]) != "passes" for q in (a, b)):
            lines.append(f"| {key[0]} | {(m1 | m2)[key[0]][0]:.1f} g | {where(key[1])} | {key[2]:g} | {cell(a, key[2])} | {cell(b, key[2])} | {verdict(a, b, key[0] in m2, key[2])} |")
    (old, a1, m1), (new, a2, m2) = tilt(OLD, second), tilt(NUMBERS, ours)
    same_parts(m1, m2)
    judged = {key[:2] for key in new}
    lines += ["", "## Loads tilted towards the worst side (MPa, upper bounds)", "", "| Part | Tilt | Where | Limit | Second verifier | Third verifier | Verdict |", "|---|---|---|---|---|---|---|"]
    for key in sorted(set(old) | set(new)):
        a, b = old.get(key), new.get(key)
        lines.append(f"| {key[0]} | {key[1]:g}° | {where(key[2])} | {key[3]:g} | {cell(a, key[3])} | {cell(b, key[3])} | {verdict(a, b, key[:2] in judged, key[3])} |")
    lines += ["", "## Largest tilt that passes", "", "| Part | Second verifier | Third verifier |", "|---|---|---|"]
    lines += [f"| {n} | {a1.get(n, '–')} | {a2.get(n, OPEN)} |" for n in sorted(set(a1) | set(a2))]
    return "\n".join(lines) + "\n"


if __name__ == "__main__":
    text = tables()
    NUMBERS.mkdir(parents=True, exist_ok=True)
    (NUMBERS/"old_and_new.md").write_text(text, encoding="utf-8")
    print(text)
