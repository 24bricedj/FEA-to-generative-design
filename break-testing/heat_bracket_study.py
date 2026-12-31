"""
One small bracket, designed twice: for its force alone, and for its force and its heat. What does each of them do under both?

    python -m caldera run examples/heat_bracket_cold.yaml -o results/heat_bracket_cold
    python -m caldera run examples/heat_bracket.yaml -o results/heat_bracket
    python break-testing/heat_bracket_study.py          -> results/heat_bracket_study/ (study.json, bracket.npz)
    python break-testing/heat_bracket_study.py FOLDER   both runs are in FOLDER, and so is the study

If one of the two results is missing, it is made first. That takes some minutes.

Both parts get the force and the heat of examples/heat_bracket.yaml. Each is checked with quadratic tets on its own mesh and on one that is twice as fine
(caldera/heat_check.py), because linear tets show stress that is not there when the temperature changes inside a wall.
Every number is calculated and none is tested. These are checks and no verifications: the verifier does not know heat.
"""
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from caldera.geometry import load_geometry                         # noqa: E402
from caldera.heat_check import check_heat                          # noqa: E402
from caldera.model import build_model                              # noqa: E402
from caldera.pipeline import run                                   # noqa: E402
from caldera.problem import load_problem                           # noqa: E402

NAMES = {"heat_bracket_cold": "designed for the force alone", "heat_bracket": "designed for force and heat"}


def numbers(part, c):
    """What the check says about one part, for every load case: the highest stress on both meshes and with the last step in it. Next to a surface that is held or loaded the stress is
    not judged (stress.exclude, 3 mm here), just as in the verifier: a rigid support and a pressure that is only assumed make peaks of their own. What is read there is said too."""
    worst = {case: max((k for k in c.checks if k.case == case), key=lambda k: k.upper) for case in c.stress}
    return dict(mass_g=part.mass, highest_temperature=dict(readings=c.hottest, value=c.highest, where=c.where),
                highest_stress={case: dict(readings=k.levels, value=k.upper, where=k.x, bounded=not k.growing) for case, k in worst.items()},
                not_judged={case: float(c.stress[case][np.isnan(c.allowed[:, i])].max()) for i, case in enumerate(c.stress)},
                limits=[dict(name=n, value=v, limit=l, met=m) for n, v, l, m in c.limits], elements=[len(part.tets), 8*len(part.tets)], element_size=[c.size, c.size/2])


def study(folder=ROOT/"results", log=print):
    out = Path(folder)/"heat_bracket_study"
    out.mkdir(parents=True, exist_ok=True)
    warm = load_problem(ROOT/"examples"/"heat_bracket.yaml")
    exclude = build_model(warm, load_geometry(warm.geometry, warm.regions)).exclude
    result, fields = {}, {}
    for name, what in NAMES.items():
        r = run(ROOT/"examples"/f"{name}.yaml", Path(folder)/name, log=lambda *a: None)
        c = check_heat(warm, r.part.nodes, r.part.tets, r.part.regions, exclude, log=log)
        result[what] = {**numbers(r.part, c), "its own limits are met": bool(r.ok), "rounds": len(r.rounds)}
        fields.update({f"{name} {k}": v for k, v in dict(X=r.part.nodes, T=r.part.tets, temperature=c.temperatures, **{f"stress {s}": np.where(np.isnan(c.allowed[:, i]), np.nan, q) for i, (s, q) in enumerate(c.stress.items())}).items()})
        t = result[what]["highest_temperature"]
        log(f"{what}: {r.part.mass:.2f} g, {t['value']:.1f} °C ({t['readings'][0]:.2f}, {t['readings'][1]:.2f}), "
            + ", ".join(f"{s}: {q['value']:.1f} MPa ({q['readings'][0]:.1f}, {q['readings'][1]:.1f})" for s, q in result[what]["highest_stress"].items()))
    np.savez(out/"bracket.npz", **fields)
    (out/"study.json").write_text(json.dumps(result, indent=1), encoding="utf-8")
    return result


if __name__ == "__main__":
    study(*sys.argv[1:2])
