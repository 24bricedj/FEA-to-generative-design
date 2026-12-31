"""The material data in materials/: every value has its source, and the values built into the program agree with them."""
import csv
import re
from pathlib import Path

import pytest

from caldera.problem import MATERIALS

FOLDER = Path(__file__).resolve().parents[1]/"materials"
ALLOYS = "ti-6al-4v", "alsi10mg", "6061-t6", "7075-t6", "inconel-718", "scalmalloy"


def rows(name):
    with open(FOLDER/f"{name}.csv", encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def test_every_value_has_a_source_a_place_in_it_and_the_unit_of_its_property():
    sources, units = {r["id"] for r in rows("sources")}, {}
    for r in (r for alloy in ALLOYS for r in rows(alloy)):
        assert r["source"] in sources and (r["page_pdf"] or r["page_printed"] or r["table_or_figure"]), r
        assert float(r["value"]) > 0 and r["temperature_C"], r
        units.setdefault(r["property"], set()).add(r["unit"])
    assert all(len(u) == 1 for u in units.values()), units


@pytest.mark.parametrize("name", MATERIALS)
def test_the_built_in_values_come_from_the_sources(name):
    """At room temperature, for wrought material. The yield stress is the lowest minimum (A or S basis) of
    plate up to 2 in thick, in any direction, and not a typical value. The others lie between the lowest and the highest source."""
    m = MATERIALS[name]

    def found(prop, hottest, basis=""):
        return [float(r["value"]) for r in rows(name.lower()) if r["property"] == prop and float(r["temperature_C"]) <= hottest
                and "printed" not in r["condition"] and r["basis"].startswith(basis)]
    for prop, value, hottest in (("E", m.E/1000, 30), ("conductivity", m.conductivity, 30), ("expansion_mean", 1e6*m.expansion, 105)):
        q = found(prop, hottest)
        assert min(q) - 1e-9 <= value <= max(q) + 1e-9, (prop, value, q)
    plate = [float(r["value"]) for r in rows(name.lower()) if r["property"] == "yield" and float(r["temperature_C"]) <= 30 and r["basis"][:2] in ("A ", "S ")
             and "plate" in r["condition"] and float(re.search(r"-(\d\.\d+) in", r["condition"])[1]) <= 2]
    assert plate and abs(min(plate) - m.yield_stress) < 0.5, (min(plate), m.yield_stress)
