"""The heat block of a problem file: what it says, what `check` makes of it, and that nothing changes without it."""
import copy
import re

import numpy as np
import pytest
from test_model import BEAM, beam, beam_mesh
from test_pipeline import write_problem

from caldera.__main__ import main
from caldera import heat as heat_module
from caldera.model import build_model, check_targets
from caldera.problem import MATERIALS, ProblemError, load_problem

STEEL = {"name": "test", "E": 70000, "nu": 0.3, "density": 2.7e-3, "yield": 400, "conductivity": 50, "expansion": 23e-6}
WARM = {"surfaces": [{"region": "wall", "temperature": 20}, {"region": "tip", "flux": "5 W/cm^2"}]}


def hot(cases, state="hot"):
    """The same load cases, each one saying that the part is hot in it."""
    return {name: {"state": state, "loads": loads} for name, loads in cases.items()}


def with_heat(heat=WARM, material=STEEL, load_cases=None, **changes):
    return load_problem({**copy.deepcopy(BEAM), "material": material, "heat": heat, "load_cases": hot(load_cases or BEAM["load_cases"]), **changes})


# ------------------------------------------------------------------------------ reading it
def test_the_heat_block_becomes_mm_mW_and_degrees_C():
    p = with_heat({"reference": "68 °F", "surfaces": [{"region": "wall", "temperature": "300 K"}, {"region": "tip", "flux": "5 W/cm^2"},
                                                      {"region": "tip", "convection": "50 W/(m^2 K)", "fluid": 25}]})
    held, flux, air = p.heat.surfaces
    assert np.isclose(p.heat.reference, 20) and np.isclose(held.temperature, 26.85) and held.flux is None and held.convection is None
    assert np.isclose(flux.flux, 50) and np.isclose(air.convection, 0.05) and air.fluid == 25 and air.region == "tip"
    assert (p.material.conductivity, p.material.expansion) == (50, 23e-6)
    assert with_heat().heat.reference == 20 and load_problem(BEAM).heat is None


@pytest.mark.parametrize("units", [None, {"length": "in", "force": "lbf"}])
def test_bare_numbers_of_heat_are_always_si(units):
    """W/(m K), W/(m^2 K), W/m^2 and degrees C are what tables and data sheets give, whatever the units block says."""
    d = {**copy.deepcopy(BEAM), "material": STEEL, "load_cases": hot(BEAM["load_cases"]),
         "heat": {"surfaces": [{"region": "wall", "convection": 50, "fluid": 25}, {"region": "tip", "flux": 40000}]}}
    p = load_problem({**d, "units": units} if units else d)
    assert np.isclose(p.heat.surfaces[0].convection, 0.05) and np.isclose(p.heat.surfaces[1].flux, 40) and p.material.conductivity == 50


@pytest.mark.parametrize("key, text, value", [("conductivity", "0.167 W/(mm K)", 167), ("conductivity", "167 W/m-K", 167), ("conductivity", "167 W/m/K", 167),
                                              ("expansion", "23.6 um/(m K)", 23.6e-6), ("expansion", "23.6e-6/K", 23.6e-6), ("expansion", "13.1e-6 1/°F", 23.58e-6),
                                              ("expansion", "23.6 µm/m-°C", 23.6e-6), ("expansion", "23.6 \u03bcm/m-K", 23.6e-6), ("conductivity", "167 W/m-°C", 167)])
def test_units_of_the_material(key, text, value):
    """Among them the spellings of the usual data sheets. The two signs for micro look the same and are different characters."""
    assert np.isclose(getattr(with_heat(material={**STEEL, key: text}).material, key), value, rtol=1e-9)


def test_the_built_in_materials_know_how_they_conduct_and_expand():
    assert all(m.conductivity and 5e-6 < m.expansion < 30e-6 for m in MATERIALS.values())
    p = with_heat(material="6061-T6")
    assert (p.material.conductivity, p.material.expansion) == (167, 23.4e-6)


@pytest.mark.parametrize("heat, message", [
    (None, "heat: expected"),
    ({"reference": 20}, "heat: surfaces is missing"),
    ({"surfaces": []}, "heat.surfaces is empty"),
    ({"surfaces": [{"region": "wal", "temperature": 20}]}, r"heat.surfaces\[0\].*'wal'.*'wall'"),
    ({"surfaces": [{"region": "wall", "temprature": 20}]}, "'temprature'.*did you mean 'temperature'"),
    ({"surfaces": [{"region": "wall"}]}, "one of temperature, flux and convection"),
    ({"surfaces": [{"region": "wall", "temperature": 20, "flux": 5}]}, "one of temperature, flux and convection.*list it twice"),
    ({"surfaces": [{"region": "wall", "convection": 50}]}, "fluid.*missing"),
    ({"surfaces": [{"region": "wall", "temperature": 20, "fluid": 20}]}, "fluid belongs to convection"),
    ({"surfaces": [{"region": "wall", "convection": -50, "fluid": 20}]}, "convection must be positive"),
    ({"surfaces": [{"region": "wall", "flux": 0}]}, "flux is zero"),
    ({"surfaces": [{"region": "wall", "temperature": -300}]}, "absolute zero"),
    ({"surfaces": [{"region": "wall", "flux": "5 W"}]}, "'W' is not a unit of heat flux"),
])
def test_mistakes_in_the_heat_block_are_explained(heat, message):
    with pytest.raises(ProblemError, match="(?s)" + message):
        with_heat(heat)


def test_every_load_case_says_whether_it_is_hot_or_cold():
    """A part that starts cold carries its loads without the stress of the heat, and that can be the worse case. A default would hide the choice."""
    loads = BEAM["load_cases"]
    p = with_heat()
    assert p.heat.hot == ["down", "side"] and list(p.load_cases) == ["down", "side"] and p.load_cases["down"][0].region == "tip"
    mixed = {"start": {"state": "cold", "loads": loads["down"]}, "running": {"state": "hot", "loads": loads["down"]}, "idle": {"state": "hot"}}
    d = {**copy.deepcopy(BEAM), "material": STEEL, "heat": WARM, "load_cases": mixed}
    p = load_problem(d)
    assert p.heat.hot == ["running", "idle"] and p.load_cases["idle"] == [] and len(p.load_cases["start"]) == 1
    for cases, message in ((loads, "load_cases.down.*heat block.*hot or cold.*state: hot"), ({"a": {"state": "warm", "loads": loads["down"]}}, "'warm' is not an option"),
                           ({"a": {"state": "cold"}}, "load_cases.a is empty"), ({"a": {"loads": loads["down"]}}, "state is missing"),
                           ({"a": {"state": "hot", "loads": loads["down"], "load": 1}}, "unknown key 'load'")):
        with pytest.raises(ProblemError, match="(?s)" + message):
            load_problem({**d, "load_cases": cases})
    plain = {**copy.deepcopy(BEAM), "load_cases": {"a": {"state": "cold", "loads": loads["down"]}}}
    assert load_problem(plain).heat is None and len(load_problem(plain).load_cases["a"]) == 1             # without heat every part is cold anyway
    with pytest.raises(ProblemError, match="load_cases.a.*hot.*no heat block"):
        load_problem({**plain, "load_cases": {"a": {"state": "hot", "loads": loads["down"]}}})


def test_a_limit_on_the_temperature():
    p = with_heat(constraints={"max_temperature": "176 °F"})
    assert np.isclose(p.constraints.max_temperature, 80) and p.constraints.max_stress is None                  # it is a limit to work against
    assert repr(p.constraints) == repr(with_heat(constraints={"max_stress": 5}).constraints).replace("max_stress=5.0", "max_stress=None")
    with pytest.raises(ProblemError, match="max_temperature needs a heat block"):
        load_problem({**copy.deepcopy(BEAM), "constraints": {"max_temperature": 80}})
    with pytest.raises(ProblemError, match="(?s)max_temperature = 20 °C.*nothing.*colder than 20 °C"):
        with_heat(constraints={"max_temperature": 20})
    with pytest.raises(ProblemError, match="(?s)compliance.*'idle'.*no load"):
        load_problem({**copy.deepcopy(BEAM), "material": STEEL, "heat": WARM, "load_cases": {"idle": {"state": "hot"}}, "objective": "compliance", "constraints": {"volume_fraction": 0.5}})


def test_a_material_without_the_numbers_for_heat_is_named():
    for key in ("conductivity", "expansion"):
        with pytest.raises(ProblemError, match=f"heat needs material.{key}"):
            with_heat(material={k: v for k, v in STEEL.items() if k != key})
    for given in (23.6, "23.6 1/K"):
        with pytest.raises(ProblemError, match=r"expansion = 23.6 per degree.*Did you mean '23.6 um/\(m K\)'"):
            with_heat(material={**STEEL, "expansion": given})


# ------------------------------------------------------------------------------ the completely solid part
def test_a_bar_between_two_rigid_walls_has_the_stress_of_the_textbook():
    """Heated evenly by 80 degrees and held only lengthwise, a bar is pressed with E alpha dT, whatever its shape."""
    faces = {n: {"plane": {"normal": axis, "offset": at}} for n, axis, at in (("wall", "x", 0), ("tip", "x", 40), ("front", "y", 0), ("base", "z", 0))}
    p = with_heat({"surfaces": [{"region": "wall", "temperature": 100}]}, regions=faces, load_cases={"pull": [{"region": "front", "force": [0, 0, 1e-9]}]},
                  supports=[{"region": "wall", "fix": "x"}, {"region": "tip", "fix": "x"}, {"region": "front", "fix": "y"}, {"region": "base", "fix": "z"}])
    r = heat_module.heat_solid_part(build_model(p, beam_mesh()))
    assert np.allclose(r.field.T, 100, rtol=1e-12) and np.isclose(r.alone, 70000*23e-6*80, rtol=1e-9) and np.isclose(r.peak["pull"], r.alone, rtol=1e-6)


def test_heat_and_loads_act_together():
    """The stresses add up before the von Mises stress is taken, so a load case with heat is not the sum of the two peaks."""
    m = build_model(with_heat(), beam_mesh())
    r = heat_module.heat_solid_part(m)
    assert np.isclose(r.field.T.max(), 20 + 50*40/50, rtol=1e-9) and np.allclose(r.field.flow, [-50*144, 50*144], rtol=1e-9)
    cold = heat_module.heat_solid_part(build_model(with_heat(heat={"surfaces": [{"region": "wall", "temperature": 20}]}), beam_mesh()))
    loads, together = check_targets(beam(material=STEEL)).peak, check_targets(m).peak
    assert all(np.isclose(together[c], r.peak[c], rtol=1e-9) for c in m.cases)                        # the optimizer's own solid part (coupled.py) is the same
    assert cold.alone < 1e-9 and all(np.isclose(cold.peak[c], loads[c], rtol=1e-9) for c in m.cases)
    assert all(abs(r.alone - loads[c]) < r.peak[c] < r.alone + loads[c] for c in m.cases)


def test_heat_changes_nothing_in_the_model():
    warm, plain = build_model(with_heat(), beam_mesh()), beam(material=STEEL)
    for a in ("F", "KE", "V", "edof", "fixed", "means", "keep", "measured", "weight"):
        assert np.array_equal(getattr(warm, a), getattr(plain, a)), a


# ------------------------------------------------------------------------------ the command line
def test_check_shows_the_heat(tmp_path, capsys):
    """40 mm of the plate between a wall at 20 degrees and an end face of 96 mm^2 that takes up 5 W/cm^2."""
    regions = {"wall": {"plane": {"normal": "x", "offset": 0}}, "end": {"plane": {"normal": "x", "offset": 40}}, "tip": {"box": [[39, -1, 8], [41, 5, 16]]}}
    changes = dict(regions=regions, material=STEEL, heat={"surfaces": [{"region": "wall", "temperature": 20}, {"region": "end", "flux": "5 W/cm^2"}]},
                   load_cases=hot({"down": [{"region": "tip", "force": [0, 0, -100]}]}))
    assert main(["check", str(write_problem(tmp_path, **changes))]) == 0
    out = capsys.readouterr().out
    assert "end: 96 mm^2 around [40, 2, 12]: heat" in out and "wall: 96 mm^2 around [0, 2, 12]: support, heat" in out
    assert "wall: held at 20 °C, 4.8 W flow out" in out and "end: a flux of 5 W/cm^2, 4.8 W flow in" in out
    assert "from 20 to 60 °C" in out and "no thermal stress at 20 °C" in out and re.search(r"heat alone [\d.]+, with the loads: down [\d.]+ MPa", out)
    assert "  down: hot, force [0, 0, -100] N" in out and re.search(r"peak stress down [\d.]+ \(hot\) MPa", out)
    assert "note: `run`, `preview` and `verify` refuse a file with a heat block so far" in out
    changes.pop("heat")
    changes.pop("load_cases")
    assert main(["check", str(write_problem(tmp_path, **changes))]) == 0
    plain = capsys.readouterr().out
    assert "heat" not in plain and "°C" not in plain
    assert "hot" not in plain and [l.split(": ")[0].split(";")[0] for l in plain.splitlines() if l not in out.splitlines()] == [
        "  end", "  wall", "  down", "2880 elements of about 2.2 mm, 1 load cases. Completely solid"]


@pytest.mark.parametrize("command", ["run", "preview", "verify"])
def test_a_part_that_would_ignore_the_heat_is_refused(tmp_path, capsys, command):
    """The optimizer and the verifier do not know heat. To leave it out without a word would be the worst answer."""
    f = write_problem(tmp_path, material=STEEL, heat=WARM, load_cases=hot({"down": [{"region": "tip", "force": [0, 0, -100]}]}))
    (tmp_path/"part.stl").write_text("")
    assert main([command, *([str(tmp_path/"part.stl")] if command == "verify" else []), str(f), "-o", str(tmp_path/"out")]) == 2
    err = capsys.readouterr().err
    assert "heat" in err and "`caldera check`" in err and "Traceback" not in err and not (tmp_path/"out").exists()


# ------------------------------------------------------------------------------ without heat
def test_saved_steps_and_rounds_from_before_heat_are_still_found():
    """They are found by a code that contains the text of the material (optimize.fingerprint). If that text changed, hours of work
    would be done again. These are the texts of the version without heat."""
    assert repr(load_problem(BEAM).material) == "Material(name='test', E=70000.0, nu=0.3, density=0.0027, yield_stress=400.0)"
    assert repr(MATERIALS["7075-T6"]) == "Material(name='7075-T6', E=71700, nu=0.33, density=0.002796, yield_stress=462)"
