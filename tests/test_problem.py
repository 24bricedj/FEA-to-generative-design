"""The problem file: units are converted, and mistakes are explained in a sentence."""
import copy

import numpy as np
import pytest
import yaml

from caldera.problem import ProblemError, load_problem, quantity

GOOD = yaml.safe_load("""
name: test bracket
geometry: {file: part.msh}
material: {name: Ti-6Al-4V, E: 113.8 GPa, nu: 0.342, density: 4.47 g/cm^3, yield: 903}
regions:
  bolts: {group: bolt}
  pin: {cylinder: {axis: z, radius: 5, center: [20, 11]}}
keep: [bolts, {around: pin, thickness: 4}]
void: [{group: void}]
supports: [{region: bolts, fix: xyz}]
load_cases:
  up:    [{region: pin, force: [0, 8000 lbf, 0], spread: equal}]
  twist: [{region: pin, moment: [0, 0, 5000 lbf*in]}]
objective: mass
constraints: {max_stress: 100 ksi}
manufacturing: {min_wall: 0.05 in}
""")


def variant(**changes):
    d = copy.deepcopy(GOOD)
    for path, value in changes.items():
        *where, last = path.split("__")
        node = d
        for k in where:
            node = node[k]
        if value is None:
            node.pop(last)
        else:
            node[last] = value
    return d


def test_a_good_file_becomes_mm_N_MPa_g(tmp_path):
    (tmp_path/"part.msh").write_text("")
    (tmp_path/"p.yaml").write_text(yaml.safe_dump(GOOD))
    p = load_problem(tmp_path/"p.yaml")
    assert p.geometry.file == tmp_path/"part.msh"             # relative to the problem file
    assert p.material.E == pytest.approx(113800) and p.material.density == pytest.approx(4.47e-3)
    assert p.material.yield_stress == 903
    assert np.allclose(p.load_cases["up"][0].force, [0, 35585.77, 0])
    assert np.allclose(p.load_cases["twist"][0].moment, [0, 0, 5000*4.4482216*25.4])
    assert p.constraints.max_stress == pytest.approx(689.476, rel=1e-5)
    assert p.manufacturing.min_wall == pytest.approx(1.27)
    assert p.supports[0].axes == (0, 1, 2)
    assert (p.keep[0].region, p.keep[1].region, p.keep[1].thickness) == ("bolts", "pin", 4)


@pytest.mark.parametrize("text, kind, value", [
    (3, "length", 3), ("3", "length", 3), ("1e5", "force", 1e5), ("0.5 in", "length", 12.7),
    ("2 kN", "force", 2000), ("131 ksi", "stress", 903.213), ("0.161 lb/in^3", "density", 4.4565e-3),
    ("4430 kg/m^3", "density", 4.43e-3), ("5000 in-lbf", "moment", 564924.1), ("12 N·m", "moment", 12000),
    ("3 J", "energy", 3000), ("0.3 kg", "mass", 300), ("20 cm³", "volume", 20000)])
def test_units(text, kind, value):
    assert quantity(text, kind, "here") == pytest.approx(value, rel=1e-4)


def test_the_units_block_sets_what_bare_numbers_mean():
    d = variant(units={"length": "in", "force": "lbf", "stress": "ksi"}, constraints__max_stress=100,
                material__E=16500, **{"material__yield": 131, "manufacturing__min_wall": 0.05})
    d["load_cases"]["up"][0]["force"] = [0, 8000, 0]
    d["load_cases"]["twist"][0]["moment"] = [0, 0, 5000]
    p = load_problem(d)
    assert p.material.E == pytest.approx(113763.6, rel=1e-4)
    assert p.constraints.max_stress == pytest.approx(689.476, rel=1e-5)
    assert p.load_cases["up"][0].force[1] == pytest.approx(35585.77)
    assert p.load_cases["twist"][0].moment[2] == pytest.approx(564924.1, rel=1e-6)
    assert p.manufacturing.min_wall == pytest.approx(1.27) and p.geometry.scale == 25.4


def test_the_mesh_size_of_the_finished_part_is_a_length():
    assert load_problem(GOOD).settings.part_mesh_size is None
    assert np.isclose(load_problem({**GOOD, "settings": {"part_mesh_size": "0.05 in"}}).settings.part_mesh_size, 1.27)
    with pytest.raises(ProblemError, match="settings.part_mesh_size"):
        load_problem({**GOOD, "settings": {"part_mesh_size": -1}})


def test_a_known_material_needs_only_its_name():
    p = load_problem(variant(material="7075-T6", constraints__max_stress=400))
    assert (p.material.E, p.material.yield_stress) == (71700, 462)


@pytest.mark.parametrize("changes, message", [
    (dict(objective=None), "objective.*missing"),
    (dict(objective="mas"), "objective.*'mas'.*did you mean 'mass'"),
    (dict(load_case={}), "unknown key 'load_case'.*did you mean 'load_cases'"),
    (dict(load_cases__up=[{"region": "pin", "forse": [0, 1, 0]}]), "load_cases.up.*'forse'.*'force'"),
    (dict(load_cases__up=[{"region": "pinn", "force": [0, 1, 0]}]), "'pinn'.*not defined.*'pin'"),
    (dict(load_cases__up=[{"region": "pin", "force": [0, 0, 0]}]), "load_cases.up.*zero"),
    (dict(load_cases__up=[{"region": "pin", "force": [0, 1]}]), "three numbers"),
    (dict(load_cases={}), "load_cases.*empty"),
    (dict(supports=[]), "supports.*empty"),
    (dict(supports=[{"region": "bolts", "fix": "xq"}]), "fix.*x, y and z"),
    (dict(material__E=113.8), "E = 113.8 MPa.*yield.*GPa"),
    (dict(material__density=4.47), "density.*4.47 g/mm.*g/cm"),
    (dict(material__nu=0.5), "nu.*0.5"),
    (dict(material__E="113.8 lbf"), "material.E.*'lbf' is not a unit of stress"),
    (dict(material__E="stiff"), "material.E.*'stiff'"),
    (dict(material__E=-5), "material.E.*positive"),
    (dict(material="unobtainium"), "material.*unobtainium.*7075-T6"),
    (dict(constraints={}), "objective 'mass' needs"),
    (dict(objective="compliance"), "objective 'compliance' needs.*max_mass"),
    (dict(constraints__volume_fraction=1.4), "volume_fraction.*between 0 and 1"),
    (dict(constraints__max_stress=950), "max_stress.*950.*yield.*903"),
    (dict(constraints__margin=5), "margin.*between 0 and 0.5.*5%"),
    (dict(constraints__margin="5 MPa"), "margin.*'5 MPa'.*5%"),
    (dict(constraints={"max_mass": 300, "margin": 0.05}), "margin.*max_stress"),
    (dict(units={"length": "furlong"}), "units.length.*'furlong'"),
    (dict(geometry__file="part.sldprt"), "sldprt.*STEP"),
])
def test_mistakes_are_explained(changes, message):
    with pytest.raises(ProblemError, match="(?s)" + message):
        load_problem(variant(**changes))


def test_a_missing_file_and_broken_yaml_are_explained(tmp_path):
    with pytest.raises(ProblemError, match="nothing.yaml.*not exist"):
        load_problem(tmp_path/"nothing.yaml")
    (tmp_path/"p.yaml").write_text("objective: mass\n  bad: [1, 2")
    with pytest.raises(ProblemError, match="line 2"):
        load_problem(tmp_path/"p.yaml")
    (tmp_path/"q.yaml").write_text(yaml.safe_dump(GOOD))
    with pytest.raises(ProblemError, match="part.msh.*not exist"):
        load_problem(tmp_path/"q.yaml")


def test_displacement_and_combined_limits():
    p = load_problem(variant(constraints={
        "max_stress": 600, "max_mass": "0.4 kg", "max_compliance": {"up": "2 J"},
        "max_displacement": [{"region": "pin", "direction": "y", "case": "up", "limit": "0.02 in"}]}))
    c = p.constraints
    assert c.max_volume == pytest.approx(400/4.47e-3)
    assert c.max_compliance == {"up": 2000}
    d = c.max_displacement[0]
    assert (d.region, d.case, d.limit) == ("pin", "up", pytest.approx(0.508)) and np.allclose(d.direction, [0, 1, 0])


def test_a_margin_is_a_share_of_the_stress_limits():
    assert load_problem(variant()).constraints.margin == 0
    for text in (0.05, "5%", "5 %"):
        assert load_problem(variant(constraints__margin=text)).constraints.margin == pytest.approx(0.05)


def test_a_limit_on_overhangs_needs_a_build_direction():
    limits = {"max_stress": 600, "max_overhang": "5 cm^2"}
    p = load_problem(variant(constraints=limits, manufacturing={"build_direction": "-z"}))
    assert p.constraints.max_overhang == pytest.approx(500) and np.allclose(p.manufacturing.build_direction, [0, 0, -1])
    with pytest.raises(ProblemError, match="max_overhang.*build_direction"):
        load_problem(variant(constraints=limits, manufacturing={}))


def test_a_load_case_can_accelerate_the_part():
    p = load_problem(variant(load_cases={"top": {"acceleration": [0, 0, "-12.057 km/s^2"]}, "both": {"acceleration": ["2 g", 0, 0], "loads": GOOD["load_cases"][next(iter(GOOD["load_cases"]))]}}))
    assert np.allclose(p.acceleration["top"], [0, 0, -12057]) and p.load_cases["top"] == [] and np.allclose(p.acceleration["both"], [19.6133, 0, 0]) and len(p.load_cases["both"]) >= 1
    with pytest.raises(ProblemError, match="acceleration is zero"):
        load_problem(variant(load_cases={"top": {"acceleration": [0, 0, 0]}}))
