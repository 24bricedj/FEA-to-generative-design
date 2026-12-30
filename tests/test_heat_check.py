"""The check of a finished part with heat, on two meshes: against closed forms, and against the verifier where the part is cold.

Written before there was any code to pass it. What comes out of heat_check is checked and not verified, because the verifier does not know heat."""
import copy
from types import SimpleNamespace

import numpy as np
import pytest
from conftest import box_mesh
from test_heat import ALPHA, E, K, NU, R1, R2, ring, thick_cylinder, warmed
from test_heat_quadratic import free

from caldera import heat_check, store
from caldera.element import mises, signed_volumes
from caldera.heat_check import HeatCheck, check_heat, finer
from caldera.mesh import Mesh, boundary_faces
from caldera.problem import ProblemError, load_problem
from caldera.regions import select
from caldera.verify import WholePart

quiet = lambda *a, **k: None
METAL = {"name": "test", "E": 70000, "nu": 0.3, "density": 2.7e-3, "yield": 400, "conductivity": 50, "expansion": 23e-6}
plane = lambda axis, at: {"plane": {"normal": axis, "offset": at}}


def heated(X, T, regions, supports, cases, surfaces, limits, material=METAL, **changes):
    """A part by itself, without the design space that it would come from: its problem, its mesh and its surfaces."""
    p = load_problem(copy.deepcopy({"geometry": {"file": "none.vtk"}, "material": material, "regions": regions, "supports": supports, "load_cases": cases,
                                    "heat": {"reference": 20, "surfaces": surfaces}, "objective": "mass", "constraints": limits, "stress": {"exclude": 2}, **changes}))
    mesh, F = Mesh(X, T), boundary_faces(T)[0]
    return SimpleNamespace(problem=p, nodes=X, tets=T, regions={name: select(name, how, mesh, F) for name, how in p.regions.items()}, exclude=p.stress.exclude)


def judged(m):
    return check_heat(m.problem, m.nodes, m.tets, m.regions, m.exclude, log=quiet)


def row(c, name):
    return next(r for r in c.limits if r[0].startswith(name))


def between_walls(cells=(4, 4, 4), jitter=0.2, limits=None, warm=120, **changes):
    """A block of 12 mm between two rigid walls, z = 0 and z = 12, that slides on two others. It is 100 degrees warmer than without stress, and pulled sideways with 50 MPa."""
    pull = [{"region": "x1", "pressure": -50}]
    return heated(*box_mesh(cells, (12.0, 12.0, 12.0), jitter),
                  {"x0": plane("x", 0), "x1": plane("x", 12), "y0": plane("y", 0), "z0": plane("z", 0), "z1": plane("z", 12)},
                  [{"region": "x0", "fix": "x"}, {"region": "y0", "fix": "y"}, {"region": "z0", "fix": "z"}, {"region": "z1", "fix": "z"}],
                  {"warm": {"state": "hot"}, "both": {"state": "hot", "loads": pull}, "cold": {"state": "cold", "loads": pull}},
                  [{"region": "z0", "temperature": warm}, {"region": "z1", "temperature": warm}], limits or {"max_stress": 200, "max_temperature": 150}, **changes)


# ------------------------------------------------------------------------------ closed forms
def test_gate_a_part_between_rigid_walls_has_the_stress_of_the_closed_form():
    """Heat alone: E alpha dT along z. With the pull s: sigma_x = s and sigma_z = nu s - E alpha dT. Cold: the pull alone, sigma_z = nu s."""
    c, push, pull = judged(between_walls()), 70000*23e-6*100, 50.0
    two = lambda x, z: np.sqrt(x*x + z*z - x*z)
    exact = {"warm": push, "both": two(pull, 0.3*pull - push), "cold": two(pull, 0.3*pull)}
    for case, s in exact.items():
        k = max((k for k in c.checks if k.case == case), key=lambda k: k.upper)
        assert np.allclose([*k.levels, k.upper], s, rtol=1e-6) and np.nanmax(np.abs(c.stress[case]/s - 1)) < 1e-6
    assert np.isclose(c.peak, max(exact.values()), rtol=1e-6) and c.bounded and np.allclose(c.temperatures, 120)


def test_gate_a_free_part_with_a_temperature_that_changes_inside_the_wall_has_no_stress():
    """10 mm thick, 20 °C below and 120 °C above. It bends into a bowl, and three ball joints hold six averages, so nothing holds it back.
    The linear tets of the optimizer see stress in it that is not there."""
    patch = lambda x, y: {"all_of": [plane("z", 0), {"box": [[x - 1, y - 1, -1], [x + 11, y + 11, 1]]}]}
    X, T = box_mesh((9, 9, 3), (30.0, 30.0, 10.0), 0.2)
    m = heated(X, T, {"a": patch(0, 0), "b": patch(20, 0), "c": patch(0, 20), "under": plane("z", 0), "over": plane("z", 10)},
               [{"region": "a", "joint": "ball"}, {"region": "b", "fix": "yz", "joint": "ball"}, {"region": "c", "fix": "z", "joint": "ball"}], {"warm": {"state": "hot"}},
               [{"region": "under", "temperature": 20}, {"region": "over", "temperature": 120}], {"max_stress": 100, "max_temperature": 121},
               material={**METAL, "E": E, "nu": NU, "expansion": ALPHA})
    c, scale, linear = judged(m), E*ALPHA*100, mises(warmed(X, T, 20 + 10*X[:, 2], 20.0, free(X, len(X)))[1]).max()
    print(f"\nfree plate: at most {c.peak:.1e} MPa on two meshes, linear tets {linear:.1f} MPa")
    assert c.peak < 1e-5*scale < 0.05*scale < linear
    assert np.isclose(row(c, "max_temperature")[1], 120) and all(met for *_, met in c.limits)
    assert max(abs(f) for q in c.forces.values() for f in q["warm"]) < 1e-4*scale


def test_gate_a_heated_tube_under_pressure():
    """The hollow cylinder of H2, 100 °C inside and 20 °C outside, with and without 60 MPa in its bore. Its surface is curved, and its temperature has a curved profile.
    What is compared with the limit must not lie below the exact stress at that place, and not far above it."""
    X, T, _ = ring(8)
    steel = {"name": "steel", "E": E, "nu": NU, "density": 7.8e-3, "conductivity": K, "expansion": ALPHA}
    bore, p = {"cylinder": {"axis": "z", "radius": R1}}, 60.0
    m = heated(X, T, {"bore": bore, "outside": {"cylinder": {"axis": "z", "radius": R2}}, "x0": plane("x", 0), "y0": plane("y", 0), "z0": plane("z", 0), "z1": plane("z", 8)},
               [{"region": "x0", "fix": "x"}, {"region": "y0", "fix": "y"}, {"region": "z0", "fix": "z"}, {"region": "z1", "fix": "z"}],
               {"warm": {"state": "hot"}, "both": {"state": "hot", "loads": [{"region": "bore", "pressure": p}]}},
               [{"region": "bore", "temperature": 100}, {"region": "outside", "temperature": 20}], {"max_stress": 400, "max_temperature": 101}, material=steel, stress={"exclude": 1.5})
    c, a2, b2 = judged(m), R1**2, R2**2

    def exact(r, load):
        radial, around, along, _ = thick_cylinder(r)
        lame = load*a2/(b2 - a2)
        s = np.stack([radial + lame*(1 - b2/r**2), around + lame*(1 + b2/r**2), along + 2*NU*lame])
        return np.sqrt(((s - np.roll(s, 1, axis=0))**2).sum(axis=0)/2)
    for case, load in (("warm", 0.0), ("both", p)):                                             # stress is not read near the bore where the pressure acts
        for k in [k for k in c.checks if k.case == case][:3]:
            right = float(exact(np.hypot(*k.x[:2]), load))
            print(f"\ntube, {case}, r = {np.hypot(*k.x[:2]):.2f} mm: exact {right:.1f} MPa, two meshes {k.levels[0]:.1f} and {k.levels[1]:.1f}, compared with the limit {k.upper:.1f}")
            assert right < k.upper < 1.08*right and abs(k.finest/right - 1) < 0.02
    assert max(k.upper for k in c.checks if k.case == "warm") > exact(np.linspace(R1, R2, 400), 0.0).max()


def test_gate_the_highest_temperature_is_not_estimated_too_low():
    """The same tube with a flux into its bore: T = 20 + q R1/k ln(R2/R1) there."""
    X, T, _ = ring(4)
    m = heated(X, T, {"bore": {"cylinder": {"axis": "z", "radius": R1}}, "outside": {"cylinder": {"axis": "z", "radius": R2}}, "z0": plane("z", 0)}, [{"region": "z0"}],
               {"warm": {"state": "hot"}}, [{"region": "bore", "flux": "50 W/cm^2"}, {"region": "outside", "temperature": 20}], {"max_temperature": 200}, stress={"exclude": 2})
    c, exact = judged(m), 20 + 500*R1/50*np.log(R2/R1)
    first, second, value = *c.hottest, row(c, "max_temperature")[1]
    print(f"\nbore: exact {exact:.2f} °C, two meshes {first:.2f} and {second:.2f}, compared with the limit {value:.2f}")
    assert abs(second - exact) < 0.5*abs(first - exact) and exact - 1e-6 < value < exact + 3*abs(first - exact) and np.isclose(np.hypot(*c.where[:2]), R1, atol=0.1)


# ------------------------------------------------------------------------------ against the verifier
def test_a_cold_load_case_is_what_the_verifier_finds_on_the_same_mesh():
    """Everything except the heat is the same calculation as WholePart, which is frozen. On rigid supports and on ball joints."""
    X, T = box_mesh((8, 4, 4), (40.0, 12.0, 12.0), 0.2)
    regions = {"wall": plane("x", 0), "tip": plane("x", 40), "end": {"all_of": [plane("x", 0), {"box": [[-1, -1, 6], [1, 13, 13]]}]}}
    pull = {"down": {"state": "cold", "loads": [{"region": "tip", "force": [30, 0, -100]}]}, "warm": {"state": "hot"}}
    for supports in ([{"region": "wall"}], [{"region": "wall", "joint": "ball"}, {"region": "tip", "fix": "yz", "joint": "ball"}, {"region": "end", "fix": "y", "joint": "ball"}]):
        cases = pull if len(supports) == 1 else {**pull, "down": {"state": "cold", "loads": [{"region": "tip", "force": [30, 0, 0], "moment": [0, 500, 0]}]}}
        m = heated(X, T, regions, supports, cases, [{"region": "wall", "temperature": 20}, {"region": "tip", "flux": "1 W/cm^2"}], {"max_stress": 100})
        ours, theirs = heat_check.solve(m.problem, m.nodes, m.tets, m.regions), WholePart(m.problem, m.nodes, m.tets, m.regions, m.exclude)
        s, t = ours.stress[:, 0], theirs.stress[:, 0]
        assert np.abs(s - t).max() < 1e-4*t.max() and np.isclose(ours.compliance[0], theirs.compliance["down"], rtol=1e-5)
        assert np.abs(ours.U[:, :, 0] - theirs.U[:, :, 0]).max() < 1e-4*np.abs(theirs.U).max()
        assert np.allclose([f["down"] for f in ours.forces.values()] or 0, [f["down"] for f in theirs.forces.values()] or 0, atol=1e-2)


# ------------------------------------------------------------------------------ the second mesh
def test_the_second_mesh_lies_on_the_smooth_surface_and_has_the_same_regions():
    X, T, _ = ring(8)
    m = heated(X, T, {"bore": {"cylinder": {"axis": "z", "radius": R1}}, "outside": {"cylinder": {"axis": "z", "radius": R2}}, "z0": plane("z", 0)}, [{"region": "z0"}],
               {"warm": {"state": "hot"}}, [{"region": "bore", "temperature": 100}, {"region": "outside", "temperature": 20}], {"max_temperature": 200})
    P, T2, ends, on = finer(m.nodes, m.tets, m.regions)
    exact = np.pi/4*(R2**2 - R1**2)*8
    off = [abs(signed_volumes(x, t).sum() - exact) for x, t in ((X, T), (P, T2))]
    assert len(T2) == 8*len(T) and np.array_equal(P[:len(X)], m.nodes) and signed_volumes(P, T2).min() > 0 and 0.25*off[0] < off[1] < 0.35*off[0]              # with every node on the cylinder it would be a quarter
    for name, R in (("bore", R1), ("outside", R2)):
        r, a = np.hypot(*P[on[name].nodes][:, :2].T), np.degrees(np.arctan2(*P[on[name].nodes][:, 1::-1].T))
        off, flat, inner = np.abs(r - R), R*(1 - np.cos(np.pi/48)), (a > 8) & (a < 82)              # `flat`: how far the middle of a straight edge would lie off
        print(f"\n{name}: new nodes off by {off[inner].max():.4f} mm inside and {off.max():.4f} mm at its edges, on flat faces it would be {flat:.4f}")
        assert len(on[name].faces) == 4*len(m.regions[name].faces) and off[inner].max() < flat/4 and off.max() < flat and np.array_equal(on[name].patch, m.regions[name].patch)


def test_what_is_compared_with_a_limit_is_the_finest_reading_plus_the_last_step():
    c = judged(heated(*box_mesh((6, 3, 3), (40.0, 12.0, 12.0), 0.2), {"wall": plane("x", 0), "tip": plane("x", 40)}, [{"region": "wall"}],
                      {"down": {"state": "hot", "loads": [{"region": "tip", "force": [0, 0, -100]}]}}, [{"region": "wall", "temperature": 20}, {"region": "tip", "flux": "10 W/cm^2"}],
                      {"max_stress": 25, "max_temperature": 100.01, "max_compliance": 40, "max_displacement": [{"region": "tip", "limit": 0.2}], "max_mass": 20}))
    for k in c.checks:
        assert np.isclose(k.upper, k.levels[1] + abs(k.levels[1] - k.levels[0])) and len(k.levels) == 2 and k.finest == k.levels[1]
    assert np.isclose(row(c, "max_temperature")[1], 20 + 100*40/50) and row(c, "max_temperature")[3]                # a linear temperature is exact on every mesh
    assert row(c, "max_stress")[1] == c.peak == max(k.upper for k in c.checks) and np.isclose(row(c, "max_mass")[1], 40*12*12*2.7e-3)
    assert np.isclose(row(c, "max_compliance")[1], c.compliance["down"]) and np.isclose(row(c, "max_displacement")[1], c.displacement[0]["down"])
    assert all(met == (value <= limit) for name, value, limit, met in c.limits) and len(c.limits) == 5
    assert any("not verified" in n and "two meshes" in n for n in c.notes)


@pytest.mark.parametrize("limit, met", [(120.5, True), (119.5, False)])
def test_a_temperature_limit_is_judged(limit, met):
    m = between_walls((2, 2, 2))
    m.problem.constraints.max_temperature = limit                                              # the file itself would be refused with the second one: a surface is warmer than that
    assert row(judged(m), "max_temperature")[1:] == (pytest.approx(120), limit, met)


def test_a_sharp_inside_corner_has_no_bound():
    """An L from the drawing board. The stress in its corner grows with every mesh, and two readings below the limit say nothing."""
    X, T = box_mesh((10, 4, 10), (40.0, 12.0, 40.0))
    x, _, z = X[T].mean(axis=1).T
    used, T = np.unique(T[(x < 16) | (z < 16)], return_inverse=True)
    m = heated(X[used], T.reshape(-1, 4), {"top": plane("z", 40), "tip": plane("x", 40)}, [{"region": "top"}], {"down": {"state": "hot", "loads": [{"region": "tip", "force": [0, 0, -200]}]}},
               [{"region": "top", "temperature": 20}, {"region": "tip", "flux": "1 W/cm^2"}], {"max_stress": 390})
    c = judged(m)
    name, value, limit, met = row(c, "max_stress")
    assert value < limit and not met and not c.bounded and name in c.rising and any("sharp inside corner" in n for n in c.notes)
    worst = max(c.checks, key=lambda k: k.upper)
    assert worst.growing and np.hypot(worst.x[0] - 16, worst.x[2] - 16) < 4


# ------------------------------------------------------------------------------ what it refuses, and what is saved
def test_a_part_that_does_not_fit_into_memory_is_refused(monkeypatch):
    monkeypatch.setattr(heat_check, "free_memory_gb", lambda: 0.01)
    with pytest.raises(ProblemError, match=r"8 times.*part_mesh_size"):
        judged(between_walls())


def test_a_part_without_its_cooled_surface_is_refused():
    m = between_walls((2, 2, 2))
    m.regions["z1"].faces = m.regions["z1"].faces[:0]
    with pytest.raises(ProblemError, match="nothing is left of region 'z1'"):
        judged(m)


def test_a_check_can_be_saved_and_read_again(tmp_path):
    c = judged(between_walls((2, 2, 2)))
    store.save(tmp_path/"c.npz", "key", (c, heat_check.RULES))
    d, rules = store.load(tmp_path/"c.npz", "key")
    assert type(d) is HeatCheck and rules == heat_check.RULES and d.limits == c.limits and np.array_equal(d.temperatures, c.temperatures) and d.hottest == c.hottest


# ------------------------------------------------------------ where a given temperature ends (found by the review)
STEEL = {"name": "304", "E": 193000, "nu": 0.29, "density": 8e-3, "yield": 215, "conductivity": 16.2, "expansion": 17.3e-6}


def cooled_pad(n, cold=None, **changes):
    """A quarter of a free plate of 40 x 40 x 8 mm, heated evenly from below. A pad of 16 x 16 mm in the middle of its upper side is held at 20 °C."""
    return heated(*box_mesh((n, n, 2*n//5), (20.0, 20.0, 8.0)),
                  {"x0": plane("x", 0), "y0": plane("y", 0), "side": plane("x", 20), "under": plane("z", 0), "pad": {"all_of": [plane("z", 8), {"box": [[0, 0, 7.9], [8, 8, 8.1]]}]}},
                  [{"region": "x0", "fix": "x"}, {"region": "y0", "fix": "y"}, {"region": "side", "fix": "z", "joint": "ball"}], {"hot": {"state": "hot"}},
                  [{"region": "pad", **(cold or {"temperature": 20})}, {"region": "under", "flux": "4 W/cm^2"}], {"max_stress": 215, "max_temperature": 500}, STEEL, **{"stress": {"exclude": 1.5}, **changes})


def test_where_a_cooled_pad_ends_on_a_flat_face_the_last_step_counts_more():
    """T goes with the square root of the distance there, so a mesh with half the element size leaves 1/sqrt(2) of the error and not half of it. A graded mesh with elements of 0.025 mm
    reads 161.8 MPa at the corner of the pad, still rising. "Finest reading + last step" said at most 141 and 150 MPa, and called limits of 143 and 151 MPa met."""
    coarse, fine = judged(cooled_pad(5)), judged(cooled_pad(10))
    for c in (coarse, fine):
        assert np.isclose(c.often, 1/(2**0.5 - 1), rtol=1e-6) and c.peak > 161.8 and any("'pad'" in n and "2.4 times" in n for n in c.notes)
    assert abs(coarse.peak - fine.peak) < 0.03*fine.peak                                       # with the right power both meshes end at the same place
    assert np.isclose(coarse.highest, row(coarse, "max_temperature")[1]) and np.isclose(coarse.highest, coarse.hottest[1] + coarse.often*(coarse.hottest[1] - coarse.hottest[0]))


def test_where_a_cooled_surface_ends_in_a_hollow_it_counts_even_more():
    """A boss on a plate, cooled at its sides. The material fills 270 degrees at its foot, so T goes with the third root of the distance. A graded mesh ends at 77.75 °C, and the simple rule
    says at most 57.7 °C here, 73.2 °C with half and 75.5 °C with a quarter of the element size."""
    X, T = box_mesh((5, 5, 4), (20.0, 20.0, 16.0))
    mid = X[T].mean(axis=1)
    used, T = np.unique(T[(mid[:, 2] < 8) | (mid[:, 0] < 4) & (mid[:, 1] < 4)], return_inverse=True)
    sides = [{"all_of": [plane(axis, 4), {"box": [[0, 0, 8], [4, 4, 16]]}]} for axis in "xy"]
    c = judged(heated(X[used], T.reshape(-1, 4), {"x0": plane("x", 0), "y0": plane("y", 0), "end": plane("x", 20), "under": plane("z", 0), "boss": sides},
                      [{"region": "x0", "fix": "x"}, {"region": "y0", "fix": "y"}, {"region": "end", "fix": "z", "joint": "ball"}], {"hot": {"state": "hot"}},
                      [{"region": "boss", "temperature": 20}, {"region": "under", "flux": "10 W/cm^2"}], {"max_temperature": 200},
                      {"name": "6061", "E": 68900, "nu": 0.33, "density": 2.7e-3, "yield": 241, "conductivity": 167, "expansion": 23.4e-6}, stress={"exclude": 1.5}))
    assert np.isclose(c.often, 1/(2**(1/3) - 1), rtol=1e-6) and c.highest > 77.75


def beside_a_fluid(n, fluid, convection, limit=5000):
    """The same pad, but a fluid warms or cools the rest of the upper side, right up to the pad."""
    top = lambda x, X, y, Y: {"all_of": [plane("z", 8), {"box": [[x, y, 7.9], [X, Y, 8.1]]}]}
    return heated(*box_mesh((n, n, 2*n//5), (20.0, 20.0, 8.0)),
                  {"x0": plane("x", 0), "y0": plane("y", 0), "side": plane("x", 20), "under": plane("z", 0), "pad": top(0, 8, 0, 8), "rest": [top(8, 20, 0, 20), top(0, 8, 8, 20)]},
                  [{"region": "x0", "fix": "x"}, {"region": "y0", "fix": "y"}, {"region": "side", "fix": "z", "joint": "ball"}], {"hot": {"state": "hot"}},
                  [{"region": "pad", "temperature": 20}, {"region": "rest", "convection": f"{convection} W/(m^2 K)", "fluid": fluid}, {"region": "under", "flux": "4 W/cm^2"}],
                  {"max_stress": limit, "max_temperature": 900}, {**STEEL, "yield": 9000}, stress={"exclude": 1.5})


def test_where_the_temperature_jumps_the_stress_has_no_bound():
    """A cooled pad beside a hot fluid that heats hard. From 20 to 300 °C it is less than an element there, so no mesh shows it, and every one reads more stress than the one before: 689, 766 and
    847 MPa with elements of 2, 1 and 0.5 mm. Both surfaces have a given temperature, so the edge between them did not count, and the check said "at most 777 MPa"."""
    c = judged(beside_a_fluid(5, 300, 20000))
    assert not c.bounded and not row(c, "max_stress")[3] and "max_stress (MPa)" in c.rising
    assert any("'pad'" in n and "'rest'" in n and "jumps" in n for n in c.notes) and any("no bound" in n and "'pad'" in n for n in c.notes) and not any("sharp inside corner" in n for n in c.notes)


def test_beside_a_fluid_of_the_same_temperature_it_only_counts_more():
    """Nothing jumps there, but the heat flux still has no limit at the edge."""
    c = judged(beside_a_fluid(5, 20, 5000))
    assert c.bounded and row(c, "max_stress")[3] and np.isclose(c.often, 1/(2**0.5 - 1), rtol=1e-6) and not any("jumps" in n for n in c.notes)


def test_at_an_outside_edge_the_last_step_counts_once():
    """The holes of a bracket end there. And a fluid that cools slowly has no such edge, but one that cools hard has."""
    c = judged(between_walls())
    assert c.often == pytest.approx(1) and not any("is given" in n for n in c.notes)
    assert judged(cooled_pad(5, {"convection": "100 W/(m^2 K)", "fluid": 20})).often == 1
    assert judged(cooled_pad(5, {"convection": "20000 W/(m^2 K)", "fluid": 20})).often > 2.4


def test_a_joint_whose_limit_is_read_nowhere_is_named():
    """As in the verifier. Its limit of 5 MPa was missing without a word."""
    c = judged(cooled_pad(5, stress={"exclude": 5, "joints": [{"region": "side", "within": 4, "max_stress": 5}]}))
    assert any("5 MPa near side is not checked" in n for n in c.notes)
