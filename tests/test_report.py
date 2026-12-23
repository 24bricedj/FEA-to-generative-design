"""What the report says. How it looks can only be judged by opening it (test_end_to_end.py writes one)."""
from types import SimpleNamespace

from caldera.report import _history


def test_the_table_of_rounds_says_what_the_last_round_did():
    step = dict(mass=1.0, violation=0.0, objective=1.0)
    row = dict(round=1, iterations=2, design_mass=1.0, mass=1.0, peak=1.0, ok=False, over=0.1, worst=None, final=False)
    r = SimpleNamespace(problem=SimpleNamespace(objective="mass"), histories=[[step, step], [step]], rounds=[row, {**row, "round": 2}])
    assert "went on from its last design" in _history(r) and "stronger" not in _history(r)
    r.rounds[-1]["final"] = True
    assert "Round 2, the last one, made the best design so far stronger everywhere" in _history(r)
