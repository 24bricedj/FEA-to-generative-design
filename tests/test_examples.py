"""The examples and the guide to the problem file must not drift away from the code."""
import re
from pathlib import Path

import pytest
import yaml

from caldera.geometry import load_geometry
from caldera.model import build_model
from caldera.problem import MATERIALS, Settings, load_problem

EXAMPLES = Path(__file__).parents[1]/"examples"
GUIDE = (EXAMPLES/"README.md").read_text(encoding="utf-8")
SNIPPETS = [yaml.safe_load(s) for s in re.findall(r"```yaml\n(.*?)```", GUIDE, re.S)]


@pytest.mark.parametrize("snippet", SNIPPETS, ids=lambda s: "+".join(s))
def test_every_snippet_of_the_guide_is_valid(snippet):
    named = next(s["regions"] for s in SNIPPETS if "regions" in s)
    job = dict(geometry=dict(file="part.step", mesh_size=2), material="Ti-6Al-4V", supports=[dict(region="bolts")], objective="mass",
               load_cases={c: [dict(region="pin", force=[0, 0, 100])] for c in ("lift", "cornering")}, constraints=dict(max_stress="200 MPa"))
    p = load_problem({**job, **snippet, "regions": {**named, "hub": {"cylinder": {"axis": "y", "radius": 32}}}})
    assert p.regions and p.load_cases


def test_the_guide_names_the_real_defaults():
    for k in ("max_iterations", "move", "tolerance", "beta_max"):
        assert f"| `{k}` | {getattr(Settings(), k):g} |" in GUIDE, k
    assert all(f"`{name}`" in GUIDE for name in MATERIALS)


@pytest.mark.parametrize("name", ["engine_mount", "upright"])
def test_the_examples_can_be_set_up(name):
    """On a coarse mesh: every region is found, the part is held, and nothing needs a remark."""
    p = load_problem(EXAMPLES/f"{name}.yaml")
    m = build_model(p, load_geometry(p.geometry, p.regions, 2.0))
    assert set(m.regions) == set(p.regions) and len(m.cases) == 3
    assert not [n for n in m.notes if "corner" in n or "added" in n]
