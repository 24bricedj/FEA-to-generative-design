"""The coupled gradient (H3): a density changes the temperatures, the temperatures push, and the push changes every response.

Dexter derived it by hand. With K_T = sum k(rho) k_e0 + convection, K = sum E(rho) K_e0, F_th = sum E(rho) (A_e T_e - a_e) and one
temperature per tet, the mean of its corners:

    K lam = dJ/du            K_T mu = dJ/dT + A^T lam
    dJ/drho_e = direct part + E'(rho) [lam_e.(A_e T_e - a_e) - lam_e.K_e0 u_e] - k'(rho) mu_e.k_e0 T_e

The tests named "gate" and their limits were written down before there was any code to pass them."""
import copy
import hashlib
import io
import json
import os
import subprocess
import sys
import tarfile
import types
from pathlib import Path

import numpy as np
import pytest
from conftest import ROOT, box_mesh, directional_fd
from test_end_to_end import write_problem
from test_model import BEAM

from caldera import coupled, heat, responses
from caldera import element as el
from caldera.coupled import Warmth
from caldera.filters import DesignChain, PDEFilter
from caldera.mesh import Mesh
from caldera.model import build_model, check_targets
from caldera.optimize import fingerprint, optimize
from caldera.problem import ProblemError, load_problem

quiet = lambda *a, **k: None
BASE = "2a16fb1"                                 # the last commit of piston-1, before the optimizer knew any heat

METAL = {"name": "test", "E": 70000, "nu": 0.3, "density": 2.7e-3, "yield": 400, "conductivity": 50, "expansion": 23e-6}
PULL = [{"region": "tip", "force": [30, 0, -100]}]
CASES = {"force only": {"state": "cold", "loads": PULL}, "heat only": {"state": "hot"}, "both": {"state": "hot", "loads": PULL}}
FILM = {"all_of": [{"plane": {"normal": "z", "offset": 12}}, {"box": [[13, -1, 11], [27, 13, 13]]}]}
# All three kinds of surface. The clamped wall is 15 degrees colder than the part is without stress, so a_e counts as well
HEAT = {"reference": 35, "surfaces": [{"region": "wall", "temperature": 20}, {"region": "tip", "flux": "1 W/cm^2"},
                                      {"region": "film", "convection": "400 W/(m^2 K)", "fluid": 60}]}
NO_FLOW = {"surfaces": [{"region": "wall", "temperature": 20}, {"region": "film", "convection": "400 W/(m^2 K)", "fluid": 20}]}
LIMITS = {"max_stress": 30, "max_mass": 9, "max_compliance": 5, "max_temperature": 90,
          "max_displacement": [{"region": "tip", "direction": "z", "limit": 0.1}, {"region": "tip", "limit": 0.1}]}


def warm_model(heat=HEAT, cases=CASES, limits=LIMITS, film=FILM, material=METAL, mesh=None, **changes):
    """The 40 x 12 x 12 mm beam of test_model with its wall held at 20 °C, a flux into its tip and a fluid on a patch of its upper side."""
    d = copy.deepcopy({**BEAM, "material": material, "heat": heat, "load_cases": cases, "constraints": limits, "keep": [{"around": "film", "thickness": 3}],
                       "stress": {"exclude": 4, "joints": [{"region": "wall", "within": 12, "max_stress": 20}]}, **changes})
    d["regions"] = {**d["regions"], "film": film}
    return build_model(load_problem(d), mesh or Mesh(*box_mesh((12, 4, 4), (40, 12, 12), jitter=0.15)))


def of(model, kind=None):
    """The responses of a model, half way through an optimization."""
    chain = DesignChain(PDEFilter(model.nodes, model.tets, 7.0), model.keep)
    chain.proj.beta = 4.0
    if model.problem.constraints.max_stress:
        model.kappa = np.random.default_rng(5).uniform(1, 1.4, (len(model.cases), len(model.measured)))
    return (kind or responses.Responses)(model, chain)


def some_design(r, seed=0):
    return r.chain.lock(np.random.default_rng(seed).uniform(0.3, 0.9, len(r.model.V)))


def compare(r, ways=3):
    """{name: [(adjoint, finite difference) along each of some random directions]} for the objective and every limit."""
    rho = some_design(r)
    e = r.evaluate(rho)
    r.freeze = True                              # hold the corrections of the smooth maxima while differencing
    out = {}
    for seed in range(ways):
        d = np.where(r.chain.keep, 0, np.random.default_rng(100 + seed).normal(size=len(rho)))

        def values(x):
            t = r.evaluate(x, gradients=False)
            return np.r_[t.f0, t.f]
        for name, a, b in zip(["objective", *e.names], np.r_[e.df0 @ d, e.df @ d], directional_fd(values, rho, d)):
            out.setdefault(name, []).append((a, b))
    return out


def off(pairs):
    """The largest relative difference between adjoint and finite difference."""
    return max(abs(a - b)/max(abs(b), 1e-300) for a, b in pairs)


# ------------------------------------------------------------------------------ the gate that Dexter solved by hand
def test_gate_h3_the_problem_solved_by_hand():
    """One element with one displacement and one temperature: p = 3, rho = 0.5, k0 = 4, K0 = 8, A0 = 3, F = Q = 1 and the stress s = K0 u - A0 T.

    S = 1 is read as a spring beside the element, whose stiffness has no density: K = rho^3 K0 + S = 2. With that all seven numbers of the
    derivation come out. Without a spring u would be 1.75 and not 0.875.

    The two terms that heat adds are equal here, 18 each. So "-3 without the heat term" is what is left without either of them, and
    this problem cannot tell which one is missing. The finite differences below can."""
    k0, K0, A0, S, F, Q, p, rho = 4.0, 8.0, 3.0, 1.0, 1.0, 1.0, 3, np.array([0.5])
    w = Warmth(cells=[[0]], k_e=[[[k0]]], push=[[A0]], edof=[[0]], ndof=1, heat=[Q], k_min=0.0, penalty=p)
    E, dE = rho**p, p*rho**(p - 1)
    T = w.temperatures(rho)
    K = E*K0 + S
    u = (F + w.load(E, T))/K
    s = K0*u - A0*T
    lam = (K0/K).reshape(1, 1)                                                     # K lam = ds/du
    mu = w.adjoint(E, np.array([[-A0]]), lam)                                      # K_T mu = ds/dT + A^T lam
    through_u = -dE*lam[0]*K0*u                                                    # nothing here depends on rho directly
    whole, without = (through_u + w.slope(dE, rho, T, lam, m)[:, 0] for m in (mu, 0*mu))
    print(f"\nby hand: T {T[0]}, u {u[0]}, s {s[0]}, lam {lam[0, 0]}, mu {mu[0, 0]}, ds/drho {whole[0]}, without the heat term {without[0]}")
    assert np.allclose([T[0], u[0], s[0], lam[0, 0], mu[0, 0]], [2, 0.875, 1, 4, -3], rtol=1e-14)
    assert np.isclose(whole[0], 15, rtol=1e-14) and np.isclose(without[0], -3, rtol=1e-14)
    by_rho = lambda r: 14/(8*r**3 + 1) - 3/(4*r**3)                                # s with T and u put in
    assert np.isclose(by_rho(0.5), 1) and np.isclose(directional_fd(by_rho, 0.5, 1.0, h=1e-3), 15, rtol=1e-8)


# ------------------------------------------------------------------------------ the gate of finite differences
RESPONSES = "mass", "highest temperature", "displacement", "compliance", "stress p-norm"
# Two of the fifteen are zero by definition: forces do not warm a part, and without a force there is no work of forces
ZERO = {("highest temperature", "force only"), ("compliance", "heat only")}


def names_of(response, state):
    return {"mass": ["objective", "mass limit"], "highest temperature": ["temperature"], "displacement": [f"displacement tip {state}"],
            "compliance": [f"compliance {state}"], "stress p-norm": [f"stress {state}"]}[response]


@pytest.fixture(scope="module", params=[None, 0.05], ids=["empty elements conduct 1e-6", "empty elements conduct 0.05"])
def slopes(request):
    """With 1e-6 a wrong factor for the conductivity of empty elements would not show, with 0.05 it does."""
    settings = {"settings": {"void_conductivity": request.param}} if request.param else {}
    return compare(of(warm_model(**settings))), compare(of(warm_model(heat=NO_FLOW, **settings)))


@pytest.mark.parametrize("state", CASES)
@pytest.mark.parametrize("response", RESPONSES)
def test_gate_h3_gradients_match_finite_differences(slopes, response, state):
    """To 1e-6 or better, along three random directions in the space of all densities."""
    flowing, no_flow = slopes
    found = no_flow if (response, state) == ("highest temperature", "force only") else flowing
    for name in names_of(response, state):
        pairs = found[name]
        if (response, state) in ZERO:
            assert all(a == 0 and b == 0 for a, b in pairs), pairs
        else:
            print(f"\n{response}, {state}: {name} off by {off(pairs):.1e}, slope {pairs[0][0]:.4e}")
            assert off(pairs) < 1e-6 and min(abs(b) for _, b in pairs) > 1e-7


def test_gate_h3_the_stiffest_part_with_heat():
    """The compliance as the objective, over a hot and a cold load case."""
    cases = {"cold": CASES["force only"], "hot": CASES["both"]}
    found = compare(of(warm_model(cases=cases, objective="compliance", limits={"volume_fraction": 0.6, "max_temperature": 90}, stress={})))
    assert off(found["objective"]) < 1e-6 and off(found["temperature"]) < 1e-6


def test_gate_h3_two_given_temperatures():
    """The wall at 20 and the tip at 80 °C, and a fluid that touches the wall as well. What the given temperatures push through every element then goes to the right
    side, where it depends on the densities too."""
    film = {"all_of": [{"plane": {"normal": "z", "offset": 12}}, {"box": [[-1, -1, 11], [27, 13, 13]]}]}
    warm = {"reference": 35, "surfaces": [{"region": "wall", "temperature": 20}, {"region": "tip", "temperature": 80}, {"region": "film", "convection": "4000 W/(m^2 K)", "fluid": 300}]}
    r = of(warm_model(heat=warm, film=film, limits={**LIMITS, "max_temperature": 200}))
    m = r.model
    field = heat.steady_heat(m.nodes, m.tets, m.regions, 50, m.problem.heat.surfaces)
    assert np.allclose(m.warmth.zero + m.warmth.temperatures(np.ones(len(m.V))), field.T, rtol=1e-10) and field.T.max() > 85
    found = compare(r)
    print({name: f"{off(pairs):.1e}" for name, pairs in found.items() if name != "compliance heat only"})
    assert all(off(pairs) < 1e-6 for name, pairs in found.items() if name != "compliance heat only")


def test_gate_h3_on_ball_joints():
    """Supports that hold only averages. lam then meets the same averages as u."""
    half = lambda lo, hi: {"all_of": [{"plane": {"normal": "x", "offset": 0}}, {"box": [[-1, -1, lo], [1, 13, hi]]}]}
    regions = {**BEAM["regions"], "low": half(-1, 6.1), "high": half(5.9, 13)}
    ball = lambda region, fix: {"region": region, "fix": fix, "joint": "ball"}
    found = compare(of(warm_model(regions=regions, supports=[ball("low", "xyz"), ball("high", "xy"), ball("tip", "y")])))
    print({name: f"{off(pairs):.1e}" for name, pairs in found.items() if name != "compliance heat only"})
    assert all(off(pairs) < 1e-6 for name, pairs in found.items() if name != "compliance heat only")


# ------------------------------------------------------------------------------ the gate of the missing terms
MISSING = {
    "dJ/du": (responses, "loads.append((len(f) - 1, i, scale, dpn_du))", "loads.append((len(f) - 1, i, scale, 0*dpn_du))"),
    "dJ/dT": (coupled, "b = dJ_dT + self.back(E, lam)", "b = 0*dJ_dT + self.back(E, lam)"),
    "A^T lam": (coupled, "b = dJ_dT + self.back(E, lam)", "b = dJ_dT + 0*self.back(E, lam)"),
    "direct part": (responses, "g[S] = scale*part", "g[S] = 0*part"),
    "lam.A T": (coupled, "pushed = dE[:, None]*self.work(lam)*self.warmer(T)[:, None]", "pushed = dE[:, None]*self.work(lam)*-self.offset"),
    "lam.a": (coupled, "pushed = dE[:, None]*self.work(lam)*self.warmer(T)[:, None]", "pushed = dE[:, None]*self.work(lam)*(self.warmer(T) + self.offset)[:, None]"),
    "lam.K u": (responses, "direct[j] = direct[j] - factor*slope*energy(Lam[:, k], i)", "direct[j] = direct[j] - 0*factor*slope*energy(Lam[:, k], i)"),
    "mu.k T": (coupled, "return pushed - led", "return pushed"),
}


def mutant(module, old, new):
    """The module with one piece of its source exchanged: the term is really missing in the code that runs."""
    source = Path(module.__file__).read_text(encoding="utf-8")
    assert source.count(old) == 1, f"{module.__name__} has {source.count(old)} places like this: {old}"
    out = types.ModuleType(module.__name__)
    out.__file__, out.__package__ = module.__file__, "caldera"
    exec(compile(source.replace(old, new), module.__file__, "exec"), out.__dict__)
    return out


@pytest.fixture(scope="module")
def right():
    return compare(of(warm_model()))


@pytest.mark.parametrize("term", MISSING)
def test_gate_h3_every_term_is_needed(monkeypatch, right, term):
    """Leave one term out, and the gate of finite differences fails: some limit is off by a thousand times what it allows."""
    module, *change = MISSING[term]
    wrong = mutant(module, *change)
    if module is coupled:
        monkeypatch.setattr(coupled, "Warmth", wrong.Warmth)
    found = compare(of(warm_model(), wrong.Responses if module is responses else None))
    far = {name: off(pairs) for name, pairs in found.items() if name != "compliance heat only" and off(pairs) > 1e-3}
    print(f"\nwithout {term}: " + ", ".join(f"{k} off by {v:.0%}" for k, v in far.items()))
    assert far
    for name, pairs in found.items():                                              # only the gradient is wrong, the values are not
        assert np.allclose([b for _, b in pairs], [b for _, b in right[name]], rtol=1e-6, atol=1e-12), name


# ------------------------------------------------------------------------------ the gate without heat
SCRIPT = """
import hashlib, json, sys
from pathlib import Path
import numpy as np
code, source, out = map(Path, sys.argv[1:])
sys.path.insert(0, str(code))
import caldera
from caldera.filters import DesignChain, PDEFilter
from caldera.geometry import load_geometry
from caldera.model import build_model, check_targets
from caldera.optimize import fingerprint
from caldera.pipeline import _key, run
from caldera.problem import load_problem
from caldera.responses import Responses
assert Path(caldera.__file__).resolve().parents[1] == code.resolve()
h = lambda *a: hashlib.sha256(b"".join(np.ascontiguousarray(q).tobytes() for q in a)).hexdigest()
quiet = lambda *a: None
p = load_problem(source)
m = build_model(p, load_geometry(p.geometry, p.regions))
s = check_targets(m)
r = Responses(m, DesignChain(PDEFilter(m.nodes, m.tets, 4.0), m.keep, beta=4.0))
e = r.evaluate(r.chain.lock(np.random.default_rng(0).uniform(0.3, 0.9, len(m.V))))
found = dict(fingerprint=fingerprint(m), key=_key(m), notes=m.notes + s.notes, model=h(m.F, m.fixed, m.keep, m.measured, m.weight), solid=h(s.U), names=e.names,
             values=h(e.f0, e.f), slopes=h(e.df0, e.df), info=e.info)
q = run(source, out, preview=True, log=quiet)
found |= dict(design=h(q.design.rho, q.design.rho_b, q.design.nodal), info2=q.design.info, stl=hashlib.sha256((out/"part.stl").read_bytes()).hexdigest(),
              history=[{k: v for k, v in x.items() if k != "seconds"} for x in q.design.history],
              summary={k: v for k, v in json.loads((out/"summary.json").read_text()).items() if k not in ("created", "seconds")})
print(json.dumps(found))
"""


def test_gate_h3_without_heat_every_result_is_the_same_to_the_last_digit(tmp_path):
    """The package as it was before heat and the package as it is now, on one small plate with every kind of limit: setup, solid part, all values and
    slopes, a whole preview with its history, its STL file and its summary, and the codes by which saved steps are found."""
    old = subprocess.run(["git", "-C", str(ROOT), "archive", "--format=tar", BASE, "caldera"], capture_output=True)
    if old.returncode:
        pytest.skip(f"commit {BASE} is not in this copy of the repository (GitHub fetches only the last one)")
    tarfile.open(fileobj=io.BytesIO(old.stdout)).extractall(tmp_path/"old", filter="data")
    source = write_problem(tmp_path, constraints={"max_stress": 14, "margin": "5%", "max_mass": 9, "max_compliance": 3, "max_overhang": 800,
                                                  "max_displacement": [{"region": "tip", "limit": 0.05}]}, manufacturing={"min_wall": 1.5, "build_direction": "z"})
    (tmp_path/"script.py").write_text(SCRIPT)
    found = []
    for name, code in (("old", tmp_path/"old"), ("new", ROOT)):
        done = subprocess.run([sys.executable, str(tmp_path/"script.py"), str(code), str(source), str(tmp_path/f"out-{name}")], capture_output=True, text=True, cwd=tmp_path,
                              env={**os.environ, "CALDERA_THREADS": "2"})
        assert done.returncode == 0, done.stderr[-3000:]
        found.append(json.loads(done.stdout.splitlines()[-1]))
    before, now = found
    assert before.keys() == now.keys() and len(now["history"]) > 20
    different = [k for k in now if now[k] != before[k]]
    assert not different, different


# ------------------------------------------------------------------------------ hot and cold load cases
def test_a_cold_load_case_is_the_same_as_without_any_heat():
    limits = {k: v for k, v in LIMITS.items() if k != "max_temperature"}
    warm = of(warm_model())
    m = warm.model
    d = copy.deepcopy({**BEAM, "material": METAL, "load_cases": {"force only": PULL}, "constraints": limits, "keep": [{"around": "film", "thickness": 3}],
                       "stress": {"exclude": 4, "joints": [{"region": "wall", "within": 12, "max_stress": 20}]}})
    d["regions"]["film"] = FILM
    plain = build_model(load_problem(d), Mesh(*box_mesh((12, 4, 4), (40, 12, 12), jitter=0.15)))
    cold = of(plain)
    assert np.array_equal(plain.keep, m.keep) and np.array_equal(plain.measured, m.measured) and np.array_equal(plain.kappa, m.kappa[:1])
    a, b = warm.evaluate(some_design(warm)), cold.evaluate(some_design(warm))
    for name in b.names:
        i, j = a.names.index(name), b.names.index(name)
        assert np.isclose(a.f[i], b.f[j], rtol=1e-10) and np.allclose(a.df[i], b.df[j], rtol=1e-7, atol=1e-10*np.abs(b.df[j]).max()), name
    assert a.info["peak"]["heat only"] > 1 and a.info["peak"]["both"] != a.info["peak"]["force only"]


def test_von_mises_does_not_see_the_thermal_strain_itself():
    """D eps_th is the same in all three directions, and von Mises measures only differences between them. So in a hot load case the stress of B u alone has the
    right von Mises stress, dJ/dT of the stress limit is zero, and heat reaches it only through the displacements."""
    m, rng = warm_model(), np.random.default_rng(1)
    u, T = rng.normal(size=m.ndof)*1e-3, rng.uniform(20, 300, len(m.nodes))
    whole = heat.thermal_stress(m.nodes, m.tets, u, T, 20.0, 70000, 0.3, 23e-6)
    assert np.allclose(el.mises(whole), el.von_mises(m.nodes, m.tets, u, 70000, 0.3), rtol=1e-10) and np.abs(whole[:, 0]).max() > 100


def test_the_solid_part_agrees_with_h1_and_h2():
    """With every density at 1 this is the solid part of heat.py: the same temperatures, displacements and stress."""
    m = warm_model()
    solid, field = heat.heat_solid_part(m), heat.steady_heat(m.nodes, m.tets, m.regions, 50, m.problem.heat.surfaces)
    U, V, T = coupled.fields(m, np.ones(len(m.V)))
    assert np.allclose(m.warmth.zero + T, field.T, rtol=1e-10)
    for i, case in enumerate(m.cases):
        peak = (m.weight*el.von_mises(m.nodes, m.tets[m.measured], U[:, i], 70000, 0.3)).max()
        if m.problem.heat.hot.count(case):
            assert np.isclose(peak, solid.peak[case], rtol=1e-9)
        else:
            assert case not in solid.peak and np.array_equal(U[:, i], V[:, i])


# ------------------------------------------------------------------------------ surfaces and empty elements
def test_a_surface_with_a_fluid_stays_solid():
    """Its heat has no density in it, so the optimizer could empty the elements behind it and still be cooled."""
    m = warm_model(keep=[])
    on = np.isin(m.tets, m.regions["film"].nodes).sum(axis=1) == 3
    assert on.any() and m.keep[on].all() and any("'film'" in n and "solid layer" in n for n in m.notes)
    with pytest.raises(ProblemError, match="(?s)'film'.*fluid.*cannot be empty"):
        warm_model(keep=[{"around": "film", "thickness": 0}])


def test_a_flux_may_go_into_empty_places_only_if_the_file_says_so():
    """That is the plate of the textbooks that makes heat itself, everywhere. It is no part with a heated surface, so there is a note."""
    regions = {**BEAM["regions"], "top": {"all_of": [{"plane": {"normal": "z", "offset": 12}}, {"box": [[13, -1, 11], [27, 13, 13]]}]}}
    warm = {"surfaces": [{"region": "wall", "temperature": 20}, {"region": "top", "flux": "1 W/cm^2"}]}
    on = lambda m: np.isin(m.tets, m.regions["top"].nodes).sum(axis=1) == 3
    m = warm_model(heat=warm, regions=regions, keep=[])
    assert m.keep[on(m)].all()
    m = warm_model(heat=warm, regions=regions, keep=[{"around": "top", "thickness": 0}])
    assert not m.keep[on(m)].any() and any("'top'" in n and "leaves empty" in n for n in m.notes)


def test_a_surface_that_is_cooled_stays_on_the_part():
    """Nothing in the gradient asks for it, but a part without the surface that it is held cool by is no part. Whoever wants to let the optimizer choose can say so."""
    regions = {**BEAM["regions"], "top": {"all_of": [{"plane": {"normal": "z", "offset": 12}}, {"box": [[13, -1, 11], [27, 13, 13]]}]}}
    warm = {"surfaces": [{"region": "top", "temperature": 20}, {"region": "tip", "flux": "1 W/cm^2"}]}
    on = lambda m: np.isin(m.tets, m.regions["top"].nodes).sum(axis=1) == 3
    m = warm_model(heat=warm, regions=regions, keep=[])
    assert m.keep[on(m)].all() and any("'top'" in n and "a given temperature needs a surface" in n and "0 leaves it out" in n for n in m.notes)
    m = warm_model(heat=warm, regions=regions, keep=[{"around": "top", "thickness": 0}])
    assert not m.keep[on(m)].any() and not any("'top'" in n for n in m.notes)


def test_empty_elements_conduct_a_little():
    """A slot across the beam, with a bridge of 3 mm at the bottom. How warm the tip gets hardly depends on what is chosen for the slot, as long as it is small."""
    def highest(void):
        m = warm_model(settings={"void_conductivity": void})
        x = m.mesh.centroids
        rho = np.where((np.abs(x[:, 0] - 10) < 2) & (x[:, 2] > 3), 0.0, 1.0)
        return m.warmth.zero + m.warmth.temperatures(rho).max()
    small, tiny, large = highest(1e-6), highest(1e-9), highest(1e-2)
    assert np.isclose(small, tiny, rtol=1e-4) and large < small - 0.1
    with pytest.raises(ProblemError, match="void_conductivity"):
        warm_model(settings={"void_conductivity": 1.5})


# ------------------------------------------------------------------------------ saved steps
def test_the_code_of_saved_steps_contains_the_heat():
    """A step that was saved with other heat must not be taken for this one."""
    surfaces = lambda k, **new: {**HEAT, "surfaces": [{**s, **(new if i == k else {})} for i, s in enumerate(HEAT["surfaces"])]}
    cases = {**CASES, "both": {**CASES["both"], "state": "cold"}}
    other = dict(
        flux=dict(heat=surfaces(1, flux="1.01 W/cm^2")), film=dict(heat=surfaces(2, convection="401 W/(m^2 K)")), fluid=dict(heat=surfaces(2, fluid=61)),
        wall=dict(heat=surfaces(0, temperature=21)), reference=dict(heat={**HEAT, "reference": 36}), state=dict(cases=cases),
        conductivity=dict(material={**METAL, "conductivity": 51}), expansion=dict(material={**METAL, "expansion": 24e-6}),
        limit=dict(limits={**LIMITS, "max_temperature": 91}), void=dict(settings={"void_conductivity": 1e-5}),
        place=dict(film={"all_of": [FILM["all_of"][0], {"box": [[13, -1, 11], [24, 13, 13]]}]}))
    codes = {name: fingerprint(warm_model(**change)) for name, change in other.items()} | {"as it is": fingerprint(warm_model())}
    assert len(set(codes.values())) == len(codes), codes
    assert fingerprint(warm_model()) == codes["as it is"]


# ------------------------------------------------------------------------------ the optimizer
def warm_plate(limits, state="hot", force=100, **settings):
    """The plate of test_optimize, 40 x 24 x 4 mm: cooled at its left edge, heated and pulled down in the middle of its right edge."""
    d = {**copy.deepcopy(BEAM), "material": METAL, "constraints": limits, "settings": {"filter_radius": 4.0, **settings},
         "load_cases": {"down": {"state": state, "loads": [{"region": "tip", "force": [0, 0, -force]}]}},
         "heat": {"surfaces": [{"region": "wall", "temperature": 20}, {"region": "tip", "flux": "10 W/cm^2"}]}}
    d["regions"]["tip"] = {"all_of": [{"plane": {"normal": "x", "offset": 40}}, {"box": [[39, -1, 8], [41, 5, 16]]}]}
    return build_model(load_problem(d), Mesh(*box_mesh((20, 2, 12), (40, 4, 24))))


def test_the_lightest_plate_that_stays_cool_and_does_not_yield():
    """The solid plate has 52 °C at its tip. With a limit of 80 °C and of 14 MPa both limits are used, and the plate is heavier than with either of them alone."""
    mass = {}
    for name, limits in (("both", {"max_temperature": 80, "max_stress": 14}), ("cool", {"max_temperature": 80}), ("strong", {"max_stress": 14})):
        d = optimize(warm_plate(limits, state="cold"), quick=True, log=quiet)
        mass[name] = d.info["mass"]
        assert name == "strong" or d.info["temperature"] <= 20 + 1.02*60
        assert name == "cool" or d.info["peak"]["down"] <= 1.02*14
    assert mass["both"] > 0.99*max(mass["cool"], mass["strong"]) and mass["both"] < 0.8*40*24*4*2.7e-3


def test_a_restart_with_heat_continues_exactly(tmp_path):
    limits, f = {"max_temperature": 80, "max_stress": 40}, tmp_path/"run.npz"
    straight = optimize(warm_plate(limits, max_iterations=14), log=quiet)
    optimize(warm_plate(limits, max_iterations=7), checkpoint=f, log=quiet)
    resumed = optimize(warm_plate(limits, max_iterations=14), checkpoint=f, log=quiet)
    assert len(resumed.history) == 14 and np.allclose(resumed.rho, straight.rho, atol=1e-9)


def test_a_part_that_is_too_hot_even_when_it_is_solid_is_refused():
    """Only if there is a proof. Between the average where the heat comes in, 50.3 °C, and the hottest place, 51.5 °C, a cleverer design might still do it."""
    with pytest.raises(ProblemError, match="max_temperature is 40 °C.*completely solid.* 51.5.* °C .* 50.3 °C on average where the heat comes in"):
        check_targets(warm_plate({"max_temperature": 40}))
    solid = check_targets(warm_plate({"max_temperature": 51}))
    assert 51.5 < solid.temperature < 51.6 and any("max_temperature is 51 °C" in n and "warning" in n for n in solid.notes)


def test_a_hot_case_that_the_solid_part_misses_is_only_a_warning():
    """Less material can be cooler, softer and so less stressed by its own heat. So the solid part proves nothing about the stress in a hot load case."""
    solid = check_targets(warm_plate({"max_stress": 5}, force=1))
    assert solid.peak["down"] > 5 and any("hot" in n and "warning" in n for n in solid.notes)
