"""Problem + mesh -> model, and the checks that must fail in seconds, not after an hour."""
import copy

import numpy as np
import pytest
from conftest import box_mesh

from caldera.mesh import Mesh
from caldera.model import build_model, check_targets, cut_mesh, shape_distance
from caldera.problem import ProblemError, load_problem

# a 40 x 12 x 12 mm cantilever: held at x = 0, pulled down on a patch at the far end
BEAM = {
    "geometry": {"file": "none.vtk"},
    "material": {"name": "test", "E": 70000, "nu": 0.3, "density": 2.7e-3, "yield": 400},
    "regions": {"wall": {"plane": {"normal": "x", "offset": 0}},
                "tip": {"plane": {"normal": "x", "offset": 40}}},
    "supports": [{"region": "wall"}],
    "load_cases": {"down": [{"region": "tip", "force": [0, 0, -100]}],
                   "side": [{"region": "tip", "force": [0, 50, 0]}]},
    "objective": "mass", "constraints": {"max_stress": 200},
}


def beam_mesh(cells=(20, 6, 6)):
    return Mesh(*box_mesh(cells, (40, 12, 12)))


def beam(mesh=None, **changes):
    d = copy.deepcopy(BEAM)
    d.update(changes)
    return build_model(load_problem(d), mesh or beam_mesh())


def test_loads_and_supports_arrive_on_the_mesh():
    m = beam()
    assert m.cases == ["down", "side"]
    assert np.allclose(m.F.reshape(-1, 3, 2).sum(axis=0), [[0, 0], [0, 50], [-100, 0]])
    held = np.where(m.nodes[:, 0] < 1e-9)[0]
    assert np.array_equal(m.fixed, np.sort((3*held[:, None] + np.arange(3)).ravel()))


def test_solid_beam_agrees_with_beam_theory():
    m = beam(beam_mesh((60, 14, 14)))
    solid = check_targets(m)
    L, b, E, P = 40.0, 12.0, 70000.0, 100.0
    I, G = b**4/12, E/2.6
    tip = P*L**3/(3*E*I) + P*L/(5/6*b*b*G)                      # bending plus shear
    assert np.isclose(solid.compliance["down"], P*tip, rtol=0.05)   # linear tets are a little stiff
    assert 80 < solid.peak["down"]/(P*(L - 2*m.exclude)*b/2/I)*100 < 110


def test_a_loaded_region_always_gets_a_solid_layer():
    m = beam()
    x = m.nodes[m.tets].mean(axis=1)[:, 0]
    assert m.keep[x > 38].all() and not m.keep[(x > 8) & (x < 30)].any()
    assert any("tip" in note and "solid layer" in note for note in m.notes)
    thick = beam(keep=[{"around": "tip", "thickness": 10}])
    assert thick.keep[x > 30.5].all() and not thick.keep[(x > 8) & (x < 29)].any()


@pytest.mark.parametrize("shape, point, expected", [
    ({"box": [[0, 0, 0], [4, 4, 4]]}, [2, 2, 1], -1),
    ({"box": [[0, 0, 0], [4, 4, 4]]}, [7, 8, 2], 5),                                       # nearest is an edge
    ({"sphere": {"center": [1, 0, 0], "radius": 2}}, [4, 0, 0], 1),
    ({"cylinder": {"axis": "z", "radius": 2, "centers": [[0, 0], [9, 0]]}}, [6, 0, 50], 1),
    ({"cylinder": {"axis": "z", "radius": 2, "centers": [[0, 0]], "range": [0, 10]}}, [5, 0, 14], 5),
    ({"cylinder": {"axis": "z", "radius": 2, "centers": [[0, 0]], "range": [0, 10]}}, [0, 0, 9], -1),
    ([{"sphere": {"center": [0, 0, 0], "radius": 1}}, {"sphere": {"center": [5, 0, 0], "radius": 1}}], [4.5, 0, 0], -0.5),
    ({"all_of": [{"box": [[0, 0, 0], [4, 4, 4]]}, {"sphere": {"center": [0, 0, 0], "radius": 3}}]}, [2, 1, 1], 6**0.5 - 3),
])
def test_shapes_are_signed_distances(shape, point, expected):
    assert np.isclose(shape_distance(shape, np.array([point], float))[0], expected)


def test_the_model_remembers_the_exact_shape_of_its_solid_zones():
    m = beam(keep=[{"around": "wall", "thickness": 6}, {"sphere": {"center": [20, 6, 6], "radius": 5}}])
    kinds = [(z.region, z.thickness) for z in m.zones]
    assert ("wall", 6) in kinds and ("tip", 2*m.mesh.size) in kinds and any(z.selector for z in m.zones)


def test_void_zones_are_cut_out_of_the_design_space():
    m = beam(void=[{"box": [[10, 0, 6], [30, 12, 12]]}])
    assert np.isclose(m.V.sum(), 40*144 - 20*12*6)
    x = m.nodes[m.tets].mean(axis=1)
    assert not ((x[:, 0] > 10) & (x[:, 0] < 30) & (x[:, 2] > 6)).any()


def test_stress_is_measured_away_from_supports_and_loads():
    m = beam(stress={"exclude": 5, "joints": [{"region": "wall", "within": 12, "max_stress": 100}]})
    x = m.nodes[m.tets].mean(axis=1)[:, 0]
    assert m.exclude == 5
    assert x[m.measured].min() > 5 and x[m.measured].max() < 35
    w = m.weight
    assert np.allclose(w[x[m.measured] < 12], 2.0) and np.allclose(w[x[m.measured] > 12], 1.0)


@pytest.mark.parametrize("changes", [
    {}, dict(stress={"exclude": 7}), dict(keep=[{"around": "wall", "thickness": 3}], stress={"exclude": 7}),
    dict(keep=[{"around": "wall", "thickness": 0}]), dict(manufacturing={"min_wall": 6}),
])
def test_stress_is_only_ignored_where_material_cannot_be_removed(changes):
    """Otherwise the optimizer empties that zone and hides high stress in it: a plate was
    left 8% solid at its clamp, with 39 MPa against a limit of 14."""
    m = beam(**changes)
    ignored = np.ones(len(m.tets), bool)
    ignored[m.measured] = False
    assert ignored.any() and not (ignored & ~m.keep).any()


def test_supports_get_a_solid_layer_when_stress_is_limited():
    x = beam_mesh().centroids[:, 0]
    m = beam()
    assert m.keep[x < 3].all() and any("'wall'" in n and "solid layer" in n for n in m.notes)
    m = beam(objective="compliance", constraints={"volume_fraction": 0.5})        # stiffness feels a starved support
    assert not m.keep[x < 30].any() and not any("'wall'" in n for n in m.notes)
    m = beam(keep=[{"around": "wall", "thickness": 0}])                            # the user may refuse it
    assert not m.keep[x < 30].any() and x[m.measured].min() < 1
    with pytest.raises(ProblemError, match="'tip'.*load"):
        beam(keep=[{"around": "tip", "thickness": 0}])


def test_default_exclusion_is_two_elements():
    m = beam()
    assert np.isclose(m.exclude, 2*m.mesh.size)


@pytest.mark.parametrize("changes, message", [
    (dict(supports=[{"region": "wall", "fix": "x"}]), "not held.*rotating about x, sliding along y, sliding along z"),
    (dict(regions={"wall": {"plane": {"normal": "x", "offset": 0}}, "tip": {"plane": {"normal": "x", "offset": 41}}}),
     "'tip' is empty.*40"),
    (dict(void=[{"box": [[18, 0, 0], [22, 12, 12]]}]), "2 separate pieces.*void"),
    (dict(void=[{"box": [[100, 0, 0], [120, 12, 12]]}]), "void\\[0\\].*no elements"),
    (dict(void=[{"box": [[34, 0, 0], [40, 12, 12]]}]), "'tip'.*empty"),
    (dict(load_cases={"twist": [{"region": "tip", "moment": [0, 0, 5], "spread": "bearing"}]}), "load_cases.twist.*bearing"),
    (dict(load_cases={"both": [{"region": "wall", "force": [0, 0, 5]}]}), "load_cases.both.*held by a support"),
])
def test_impossible_setups_are_refused(changes, message):
    with pytest.raises((ProblemError, ValueError), match="(?s)" + message):
        beam(**changes)


@pytest.mark.parametrize("changes, message", [
    (dict(constraints={"max_stress": 1}), "max_stress.*1 MPa.*completely solid"),
    (dict(constraints={"max_compliance": {"down": 0.1}}), "max_compliance.*'down'.*0.1.*completely solid"),
    (dict(constraints={"max_displacement": [{"region": "tip", "limit": 1e-4}]}), "max_displacement.*'tip'.*completely solid"),
    (dict(objective="compliance", constraints={"max_mass": 0.5}), "solid zones alone"),
])
def test_impossible_targets_are_refused(changes, message):
    m = beam(**changes)
    with pytest.raises(ProblemError, match="(?s)" + message):
        check_targets(m)


def test_a_stress_limit_broken_only_in_one_corner_is_a_warning():
    """An L-shaped space has infinite stress at its inner corner, yet a rounded design meets the limit."""
    X, T = box_mesh((16, 4, 16), (40, 10, 40))
    c = X[T].mean(axis=1)
    T = T[~((c[:, 0] > 15) & (c[:, 2] > 15))]
    used, inv = np.unique(T, return_inverse=True)
    d = copy.deepcopy(BEAM)
    d["regions"] = {"wall": {"plane": {"normal": "z", "offset": 40}}, "tip": {"plane": {"normal": "x", "offset": 40}}}

    def solid(limit):
        d["constraints"] = {"max_stress": limit}
        return check_targets(build_model(load_problem(d), Mesh(X[used], inv.reshape(-1, 4))))
    peak = solid(400).peak["down"]
    assert any("max_stress" in n and "warning" in n for n in solid(0.9*peak).notes)
    with pytest.raises(ProblemError, match="max_stress"):       # half the peak: a large part is above it
        solid(0.5*peak)


def test_a_sharp_inside_corner_is_pointed_out_before_anything_is_optimized():
    """Stress has no finite value there. Without this note, that only comes out when the finished
    part is verified, a whole optimization later."""
    X, T = box_mesh((20, 6, 6), (40, 12, 12), jitter=0.0)
    c = X[T].mean(axis=1)
    step = cut_mesh(Mesh(X, T), ~((c[:, 0] > 20) & (c[:, 2] > 6)))
    note = [n for n in beam(step).notes if "sharp inside corner" in n]
    assert len(note) == 1 and "near [20.0, " in note[0] and ", 6.0]" in note[0] and "12 mm" in note[0]
    assert not any("sharp inside corner" in n for n in beam().notes)
    stiff = beam(step, objective="compliance", constraints={"volume_fraction": 0.4})
    assert not any("sharp inside corner" in n for n in stiff.notes)       # no stress limit, no problem


def test_a_large_zone_without_stress_is_pointed_out():
    """With `exclude: 60` instead of 6 the finished part is hardly checked at all, and still "meets its limit". (The optimizer
    is not fooled: it leaves stress out only where the material has to stay.)"""
    from test_optimize import model
    zone = {"keep": [{"around": "wall", "thickness": 4}, {"around": "tip", "thickness": 4}], "constraints": {"max_stress": 14}}
    note = next(n for n in model(stress={"exclude": 18}, **zone).notes if "stress.exclude" in n)
    assert "18 mm" in note and "8" in note.split("%")[0]                           # 18 of 40 mm at both ends: about 80 to 90%
    assert not any("stress.exclude = " in n for n in model(stress={"exclude": 4}, **zone).notes)
