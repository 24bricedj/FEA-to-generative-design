"""`caldera run` with heat: what the optimizer learns from a finished part, and what the result is called. The verifier does not know heat, so nothing here is ever "verified"."""
import copy
import json
from dataclasses import replace

import numpy as np
import pytest
import pyvista as pv
from test_coupled import METAL, warm_plate
from test_end_to_end import write_problem

from caldera import heat_check, pipeline
from caldera.__main__ import main
from caldera.heat_check import HeatCheck
from caldera.optimize import optimize
from caldera.pipeline import SPARE, Lessons, Try, _row, best_of, check, computed_stress, correct, learn, may_go, next_try, printable, run, stronger, taught, telling, wasted
from caldera.problem import HeatSurface, ProblemError, load_problem
from caldera.report import _limits, line_chart
from caldera.verify import Check

quiet = lambda *a, **k: None
PULL = [{"region": "tip", "force": [0, 0, -100]}]
WARM = {"surfaces": [{"region": "wall", "temperature": 20}, {"region": "tip", "flux": "10 W/cm^2"}]}


def warm_file(folder, limits, **changes):
    """The plate of test_end_to_end, 40 x 24 x 4 mm: held and cooled at its left edge, pulled down and heated with 3.2 W at its right one. Solid it reaches 52 °C there."""
    d = {"material": METAL, "heat": WARM, "load_cases": {"down": {"state": "hot", "loads": PULL}, "start": {"state": "cold", "loads": PULL}}, "constraints": limits,
         "settings": {"filter_radius": 4.0, "part_mesh_size": 1.6, "max_iterations": 60}, **changes}
    return write_problem(folder, **copy.deepcopy(d))


# ------------------------------------------------------------------------------ all the way
@pytest.fixture(scope="module")
def finished(tmp_path_factory):
    folder = tmp_path_factory.mktemp("warm")
    lines = []
    # With as many rounds as the tool takes by itself. Two fewer were enough with 4 threads and not with 2: a sum that is added up in another order gives another layout.
    return run(warm_file(folder, {"max_temperature": 85, "max_stress": 25}), folder/"out", log=lines.append), folder, "\n".join(lines)


def test_a_heated_plate_meets_its_limits_on_two_meshes(finished):
    r, folder, log = finished
    limits = {name.split(" (")[0]: (value, limit, met) for name, value, limit, met in r.checked.limits}
    assert type(r.checked) is HeatCheck and r.ok and set(limits) == {"max_temperature", "max_stress"} and all(met for *_, met in limits.values())
    assert 60 < limits["max_temperature"][0] <= 85 and limits["max_stress"][0] <= 25 and r.part.mass < 0.8*40*24*4*2.7e-3
    assert set(r.checked.stress) == {"down", "start"} and "heat check, mesh 2" in log


def test_it_is_called_checked_and_never_verified(finished):
    """In the log, in summary.json and in the report."""
    r, folder, log = finished
    s, page = json.loads((folder/"out"/"summary.json").read_text(encoding="utf-8")), (folder/"out"/"report.html").read_text(encoding="utf-8")
    assert s["verified"] is False and s["ok"] and s["heat"]["meshes"] == 2 and "does not know heat" in s["heat"]["note"]
    assert np.isclose(s["heat"]["highest_temperature"]["at_most"], r.checked.limits[0][1]) and len(s["heat"]["highest_temperature"]["readings"]) == 2
    assert s["peak_stress"]["extrapolated"] is None and s["stiffness_error"] is None and 1 <= s["heat"]["last_step_counts"] < 1.05       # two meshes tell neither
    assert "not verified" in log.splitlines()[-1] and "does not know heat" in page and "Checked, not verified" in page
    for text in ("Peak stress, verified", "Verified peak", "The verified peak", "and temperature are not covered", "grid convergence index", "Extrapolated", "the lightest part"):
        assert text not in page, text
    assert "Highest temperature" in page and "down (hot)" in page and "start (cold)" in page and "held at 20 °C" in page and "insulated" in page


def test_the_temperature_is_in_the_file_for_paraview(finished):
    r, folder, _ = finished
    g = pv.read(folder/"out"/"part.vtu")
    assert np.allclose(g.point_data["temperature (°C)"], r.checked.temperatures, atol=1e-3) and g.point_data["temperature (°C)"].min() > 19.999


def test_what_is_there_already_is_not_done_again(finished, monkeypatch):
    r, folder, _ = finished

    def never(*a, **k):
        raise AssertionError("it is in the results folder")
    for name in ("optimize", "make_part", "check_heat", "verify"):
        monkeypatch.setattr(pipeline, name, never)
    monkeypatch.setattr(pipeline, "_deliver", quiet)
    again = run(folder/"plate.yaml", folder/"out", log=quiet)
    assert again.checked.limits == r.checked.limits and type(again.checked) is HeatCheck
    monkeypatch.setattr(heat_check, "RULES", "heat 0")                                         # the word of an older check is not taken
    with pytest.raises(AssertionError, match="results folder"):
        run(folder/"plate.yaml", folder/"out", log=quiet)


def test_the_verifier_still_refuses_heat(tmp_path, capsys):
    f = warm_file(tmp_path, {"max_stress": 40})
    (tmp_path/"part.stl").write_text("")
    assert main(["verify", str(tmp_path/"part.stl"), str(f), "-o", str(tmp_path/"out")]) == 2
    err = capsys.readouterr().err
    assert "verifier does not know heat" in err and "`caldera run`" in err and "Traceback" not in err and not (tmp_path/"out").exists()


# ------------------------------------------------------------------------------ what one round learns from the last
@pytest.fixture(scope="module")
def designed():
    m = warm_plate({"max_temperature": 80, "max_stress": 25})
    return m, optimize(m, quick=True, log=quiet)


def reading(x, levels, limit=25.0):
    return Check(x=list(x), why="two meshes", case="down", zone="", limit=limit, levels=levels, h=0.1, finest=levels[-1], estimate=levels[-1], upper=levels[-1] + abs(levels[-1] - levels[0]),
                 rate=np.nan, growing=False)


def test_the_optimizer_and_its_teacher_see_the_same_stress(designed):
    """With the heat. Without it the stress would be compared with another one, and every lesson would be wrong."""
    m, d = designed
    assert np.isclose(computed_stress(m, d)[0].max(), d.info["peak"]["down"], rtol=1e-6)


def test_the_limit_on_the_temperature_is_tightened_at_any_time_but_eased_only_after_a_part_that_met_everything(designed):
    """Counted from the coldest given temperature, 20 °C. Grey elements conduct with rho^3, so a design is warmer than the part that is made of it: the first bracket had 60 °C as
    a design and 50 °C as a part. If the limit were only ever tightened, every part would be heavier than it has to be. If it were eased while another limit is still missed,
    every round would get a new layout, and what the last one taught about stress would no longer fit: a small plate then missed its stress limit three times in a row."""
    m, d = designed
    rise, none = d.info["temperature"] - 20, Lessons.none(m)
    warmer, cooler = 20 + 1.25*rise, 20 + 0.8*rise
    tight = learn(m, d, [], none, temperature=warmer)
    assert np.isclose(tight.temperature, SPARE/1.25) and np.isclose(taught(m, tight).problem.constraints.max_temperature, 20 + 60*SPARE/1.25)
    assert learn(m, d, [], none, temperature=cooler).temperature == 1 and learn(m, d, [], tight, temperature=cooler).temperature == tight.temperature
    eased = learn(m, d, [], tight, temperature=cooler, ease=True)
    assert np.isclose(eased.temperature, SPARE/0.8) and np.isclose(taught(m, eased).problem.constraints.max_temperature, 20 + 60*SPARE/0.8)
    assert np.isclose(learn(m, d, [], eased, temperature=warmer).temperature, SPARE/1.25)       # what was eased can be tightened again
    assert learn(m, d, [], none, temperature=20.0, ease=True).temperature == 2.0                # and no part teaches more than a factor of 2
    assert taught(m, none).problem.constraints.max_temperature == 80 and m.problem.constraints.max_temperature == 80


def test_only_a_part_that_met_every_limit_eases_it(designed):
    m, d = designed
    cool = tried(m, d, 65.0)
    assert next_try(m, [cool])[0].temperature > 1.2
    cool.row["ok"] = False                                                                      # its stress was too high, say
    assert next_try(m, [cool])[0].temperature == 1


def test_a_tightened_limit_stays_above_the_warmest_surface_that_is_held(designed):
    """No design can be colder than a surface whose temperature is given."""
    m, _ = designed
    warm = replace(m, problem=replace(m.problem, heat=replace(m.problem.heat, surfaces=[*m.problem.heat.surfaces, HeatSurface("tip", temperature=75.0)])))
    assert taught(warm, replace(Lessons.none(m), temperature=0.8)).problem.constraints.max_temperature == 75


def tried(m, d, found, seen=80.0, factor=1.0):
    """A round whose part has the highest temperature `found`, and whose design had `seen`."""
    v = HeatCheck(peak=10.0, finest=10.0, estimate=10.0, whole=10.0, bounded=True, checks=[], limits=[("max_temperature (°C)", found, 80.0, found <= 80)], compliance={}, displacement=[],
                  stiffness_error=0.0, linear_error=np.nan, size=1.0, stress={}, allowed=np.zeros((0, 1)), U=np.zeros((0, 3, 1)))
    part = type("Part", (), dict(checks={"volume": d.info["volume"]}, nodes=np.zeros((0, 3))))
    return Try(replace(d, info={**d.info, "temperature": seen}), part, v, replace(Lessons.none(m), temperature=factor), dict(ok=found <= 80, over=max(found/80 - 1, 0), objective=1.0))


def test_a_part_that_is_cooler_than_it_has_to_be_is_noticed(designed):
    m, d = designed
    assert wasted(m, tried(m, d, 65.0))                                                         # the design was at its limit of 80 °C, and its part is 15 degrees below
    assert not wasted(m, tried(m, d, 79.0))                                                     # the limit is used
    assert not wasted(m, tried(m, d, 65.0, seen=70.0))                                          # the temperature did not cost anything: another limit decided
    assert wasted(m, tried(m, d, 65.0, seen=20 + 60*1.2, factor=1.2)) and not wasted(m, tried(m, d, 65.0, factor=1.2))        # against what this round was allowed


def test_a_heated_plate_uses_the_temperature_that_it_is_allowed(tmp_path):
    """The finished part and not only its design. The first one meets the limit with a lot to spare, and the lighter one is delivered."""
    lines = []
    r = run(warm_file(tmp_path, {"max_temperature": 80}), tmp_path/"out", rounds=2, log=lines.append)
    first, rise = r.rounds[0], r.checked.limits[0][1] - 20
    assert r.ok and first["ok"] and "cooler than it has to be" in "\n".join(lines) and r.part.mass < 0.99*first["mass"] and 0.93*60 < rise <= 60


def test_two_meshes_teach_something_when_there_is_heat(designed):
    """The verifier's bound from two meshes is rough, so nothing is learned from it (telling). Here two meshes are all there is, and the value contains the last step."""
    m, d = designed
    s, where = computed_stress(m, d)[0], m.mesh.centroids[m.measured]
    k = reading(where[s.argmax()], [1.2*s.max(), 1.3*s.max()])
    assert telling([k]) == [] and telling([k], meshes=2) == [k]
    new = learn(m, d, [k], Lessons.none(m))
    assert np.isclose(np.nanmax(new.known[0]), 1.4/SPARE, rtol=1e-3)


def test_a_heated_part_is_optimized_again_and_does_not_just_get_more_material(designed):
    """A thicker wall leads more heat away and carries more, but it also holds more of the growth back. What that does to the stress is not predictable."""
    m, d = designed
    tries = [tried(m, d, 90.0)]
    assert stronger(m, tries) is None
    lessons, start, more = correct(m, tries, left=1)
    assert more is None and np.array_equal(start, d.rho) and lessons.temperature < 0.9


def test_the_second_mesh_counts_when_the_memory_is_estimated(designed, monkeypatch):
    m, _ = designed
    million = 0.15*m.V.sum()/(0.05*(0.5*m.mesh.size)**3)/1e6
    monkeypatch.setattr(pipeline, "installed_memory_gb", lambda: 12*million*4)
    note = pipeline.too_large_to_check(m)
    assert f"{12*8*million:.2g} GB" in note and "part_mesh_size" in note
    cold = replace(m, problem=replace(m.problem, heat=None))
    assert pipeline.too_large_to_check(cold) is None


# ------------------------------------------------------------------------------ what the review found
def heat_with(m, *surfaces, limit=80.0):
    """The same model with other surfaces in its heat block, and another limit on the temperature."""
    p = m.problem
    return replace(m, problem=replace(p, heat=replace(p.heat, surfaces=list(surfaces)), constraints=replace(p.constraints, max_temperature=limit)))


def test_a_gas_that_is_hotter_than_the_limit_does_not_switch_the_limit_off(designed):
    """The optimizer got the temperature of the gas as its limit. Only a surface that is held at a temperature is a floor for it."""
    m, _ = designed
    gas = heat_with(m, HeatSurface("wall", temperature=20.0), HeatSurface("tip", convection=0.185, fluid=600.0))
    for f in (1.0, 0.9, 0.5):
        assert np.isclose(taught(gas, replace(Lessons.none(m), temperature=f)).problem.constraints.max_temperature, 20 + 60*f)


def test_a_plate_that_a_hot_gas_heats_meets_its_limit(tmp_path):
    f = warm_file(tmp_path, {"max_temperature": 80, "max_stress": 60}, heat={"surfaces": [{"region": "wall", "temperature": 20}, {"region": "tip", "convection": "185 W/(m^2 K)", "fluid": 600}]})
    r = run(f, tmp_path/"out", log=quiet)
    assert r.ok and r.checked.limits[0][1] <= 80 and r.part.mass < 0.8*40*24*4*2.7e-3


def test_a_load_case_without_loads_has_no_compliance_to_learn_from(designed):
    """One number for all load cases and a case with the heat alone, both from the guide: 0/0 after the first round. And a force that the heat pushes back does negative work."""
    m, d = designed
    limited = replace(m, problem=replace(m.problem, constraints=replace(m.problem.constraints, max_compliance={k: 40.0 for k in ("a", "b", "c")})))
    seen = replace(d, info={**d.info, "compliance": {"a": 8.0, "b": 0.0, "c": -3.0}})
    new = learn(limited, seen, [], Lessons.none(m), compliance={"a": 10.0, "b": 0.0, "c": 2.0})
    assert np.isclose(new.compliance["a"], 0.8*SPARE) and new.compliance.get("b", 1.0) == 1 and new.compliance.get("c", 1.0) == 1


def test_a_force_against_the_expansion_does_not_stop_the_optimizer_early(tmp_path):
    """Its work is negative. So "the objective hardly moves" was always true, and the chart of the objective had no marks."""
    f = warm_file(tmp_path, {"volume_fraction": 0.5, "max_temperature": 90}, objective="compliance", load_cases={"press": {"state": "hot", "loads": [{"region": "tip", "force": [-100, 0, 0]}]}})
    r = run(f, tmp_path/"out", preview=True, log=quiet)
    steps = [h["objective"] for h in r.histories[0]]
    small = {"the objective stopped improving": 0.001, "the design stopped changing": 0.01}            # what optimize promises about the last ten steps of a preview, as a share of the objective
    assert steps[-1] < 0 and (tmp_path/"out"/"report.html").exists() and np.ptp(steps[-10:])/abs(steps[-1]) < small.get(r.design.reason, np.inf)


def test_a_chart_can_show_negative_numbers():
    chart = line_chart([0, 1, 2], [-3.0, -2.0, -4.0], "x", "iteration", height=250)
    heights = [float(p.split(",")[1]) for p in chart.split("<polyline ")[1].split(' points="')[1].split('"')[0].split()]
    assert 14 <= heights[1] < heights[0] < heights[2] <= 250 - 30                                      # inside the frame, and the lowest number at the bottom


def test_a_lighter_part_that_cannot_be_printed_is_no_better_one(designed):
    """The loop goes on after a part that meets everything, so the next one can be lighter and have a closed cavity."""
    m, d = designed
    good, light = tried(m, d, 70.0), tried(m, d, 78.0)
    good.row["objective"], light.row["objective"], light.printable = 8.0, 7.9, False
    assert best_of([good, light]) is good and best_of([light, good]) is good
    light.printable = True
    assert best_of([good, light]) is light


def test_a_limit_below_zero_degrees_is_a_limit_like_any_other(designed):
    """0 °C is no zero. A temperature counts from the coldest one that is given."""
    m, d = designed
    frozen = lambda limit: heat_with(m, HeatSurface("wall", temperature=-60.0), HeatSurface("tip", flux=100.0), limit=limit)
    found = tried(m, d, 0.0)
    found.checked.limits = [("max_temperature (°C)", -5.4, 0.0, True)]
    line = _row(1, frozen(0.0), d, type("Part", (), dict(mass=5.0)), found.checked)
    assert line["ok"] and line["verdict"] == "met" and "91.0%" in _limits(type("R", (), dict(checked=found.checked, problem=frozen(0.0).problem)))
    found.checked.limits = [("max_temperature (°C)", -3.0, -5.0, False)]
    line = _row(1, frozen(-5.0), d, type("Part", (), dict(mass=5.0)), found.checked)
    assert not line["ok"] and np.isclose(line["over"], 57/55 - 1) and line["verdict"] == "missed by 2 °C"


def test_a_cooling_flux_makes_a_part_colder_than_its_fluid(tmp_path):
    """Refused before with "no part can be". And one that takes out more heat than can come in was accepted without a word: -610 °C."""
    cool = lambda flux: {"surfaces": [{"region": "wall", "convection": "1000 W/(m^2 K)", "fluid": 60}, {"region": "tip", "flux": flux}]}
    model, _ = check(warm_file(tmp_path, {"max_temperature": 55}, heat=cool("-5 W/cm^2")), log=quiet)
    assert model.problem.heat.zero == -273.15
    with pytest.raises(ProblemError, match="absolute zero"):
        check(warm_file(tmp_path, {"max_temperature": 55}, heat=cool("-200 W/cm^2")), log=quiet)
    with pytest.raises(ProblemError, match="nothing in the heat block is colder"):
        load_problem(warm_file(tmp_path, {"max_temperature": 55}, heat={"surfaces": [{"region": "wall", "convection": "1000 W/(m^2 K)", "fluid": 60}, {"region": "tip", "flux": "5 W/cm^2"}]}))


def partly(folder, **surfaces):
    """The plate, held at the lower half of its wall. All of the wall is cooled or heated, and `keep` leaves it to the optimizer how much of it stays."""
    tip = {"all_of": [{"plane": {"normal": "x", "offset": 40}}, {"box": [[39, -1, 8], [41, 5, 16]]}]}
    foot = {"all_of": [{"plane": {"normal": "x", "offset": 0}}, {"box": [[-1, -1, 8], [1, 5, 16]]}]}
    return warm_file(folder, {"max_temperature": 80}, regions={"wall": {"plane": {"normal": "x", "offset": 0}}, "tip": tip, "foot": foot}, supports=[{"region": "foot"}],
                     keep=[{"around": "foot", "thickness": 3}, {"around": "tip", "thickness": 4 if "tip" not in surfaces else 0}, {"around": "wall", "thickness": 0 if "tip" not in surfaces else 3}],
                     **({"load_cases": {"idle": {"state": "hot"}}} if "tip" in surfaces else {}))


def test_a_cooled_surface_that_the_optimizer_may_leave_does_not_have_to_be_complete(tmp_path):
    p = load_problem(partly(tmp_path))
    c = dict(watertight=True, bodies=1, cavities=0, degenerate=0, regions={"wall": 0.6, "tip": 1.0, "foot": 1.0})
    assert may_go(p) == {"wall"} and all(ok for *_, ok in printable(c, free=may_go(p))) and not all(ok for *_, ok in printable(c))
    c["regions"]["foot"] = 0.9
    assert not all(ok for *_, ok in printable(c, free=may_go(p)))


def test_a_flux_on_a_surface_that_may_go_is_refused_for_a_part(tmp_path):
    """The finished part only takes up heat where it is, so it was judged with 2.6 W where the file says 3.2 W."""
    f = partly(tmp_path, tip=0)
    with pytest.raises(ProblemError, match="only takes up heat where it has a surface"):
        run(f, tmp_path/"out", log=quiet)


def test_a_saved_round_with_other_names_of_load_cases_is_not_used(designed, tmp_path, monkeypatch):
    m, d = designed
    def again(*a, **k):
        raise KeyError("optimized again")
    monkeypatch.setattr(pipeline, "optimize", again)
    call = lambda design: monkeypatch.setattr(pipeline.store, "load", lambda file, key: (design, "part", None)) or pipeline._round(0, m, m, None, None, True, tmp_path/"x.npz", "key", quiet)
    assert call(d)[1] == "part"
    with pytest.raises(KeyError, match="optimized again"):
        call(replace(d, info={**d.info, "compliance": {"another name": 1.0}}))


def test_a_heat_block_that_changes_nothing_is_named(tmp_path):
    _, notes = check(warm_file(tmp_path, {"max_stress": 60}, load_cases={"start": {"state": "cold", "loads": PULL}}), log=quiet)
    assert any("changes nothing" in n for n in notes)
