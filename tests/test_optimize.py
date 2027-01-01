"""The loop: designs that meet their limits, honest reports when they do not, safe restarts."""
import copy

import numpy as np
import pytest
from conftest import box_mesh

from caldera.mesh import Mesh
from caldera.element import von_mises
from caldera.filters import DesignChain, PDEFilter
from caldera.model import build_model
from caldera.optimize import given, optimize, start_design
from caldera.overhang import Undersides
from caldera.problem import ProblemError, load_problem
from caldera.responses import Responses
from test_model import BEAM

quiet = lambda *a, **k: None


def model(**changes):
    """A 40 x 24 x 4 mm plate, held along its left edge, pulled down in the middle of its
    right edge. The filter radius is 4 mm, and the loads need members about that wide."""
    d = copy.deepcopy(BEAM)
    d["regions"] = {"wall": {"plane": {"normal": "x", "offset": 0}},
                    "tip": {"all_of": [{"plane": {"normal": "x", "offset": 40}}, {"box": [[39, -1, 8], [41, 5, 16]]}]}}
    d["load_cases"] = {"down": [{"region": "tip", "force": [0, 0, -100]}]}
    settings = {"filter_radius": 4.0, **changes.pop("settings", {})}
    d.update(changes, settings=settings)
    return build_model(load_problem(d), Mesh(*box_mesh((20, 2, 12), (40, 4, 24))))


def test_lightest_plate_that_does_not_yield():
    m = model(constraints={"max_stress": 14})
    d = optimize(m, log=quiet)
    assert d.converged, d.reason
    assert d.info["peak"]["down"] <= 1.02*14
    assert d.info["mass"] < 0.6*m.V.sum()*2.7e-3
    assert d.info["gray"] < 0.35 and d.notes == [] and (d.rho_b[m.keep] == 1).all()


def test_one_short_step_does_not_end_the_run(monkeypatch):
    """GCMMA repeats a step, shorter, until it keeps its promise. One such step used to look like a design that had stopped changing:
    a variant of GCMMA with shorter steps ended the upright's preview at 572 g instead of 419 g."""
    from caldera.mma import GCMMA
    m, whole = model(constraints={"max_stress": 14}), GCMMA.step
    normal = optimize(m, quick=True, log=quiet)

    def step(self, x, *a, **k):
        self.taken = getattr(self, "taken", 0) + 1
        new = whole(self, x, *a, **k)
        return x + 0.01*(new - x) if self.taken == 15 else new          # only the last stage gets that far

    monkeypatch.setattr(GCMMA, "step", step)
    d = optimize(m, quick=True, log=quiet)
    assert d.info["mass"] < 1.01*normal.info["mass"], (len(d.history), len(normal.history), d.info["mass"], normal.info["mass"])


def test_a_sharper_projection_does_not_throw_the_design():
    """When beta doubles, the same design variable suddenly means less material wherever it is below one half. The coarse design of the
    suspension upright lost 30% of its mass that way, was 16 times over its stress limit, and never got all of its thin members back."""
    h = optimize(model(constraints={"max_stress": 14}), quick=True, log=quiet).history
    doubled = [k for k in range(1, len(h)) if h[k]["beta"] > h[k - 1]["beta"]]
    assert len(doubled) == 3 and all(abs(h[k]["mass"]/h[k - 1]["mass"] - 1) < 0.01 for k in doubled)


def test_the_optimizer_cannot_hide_stress_next_to_the_support():
    m = model(constraints={"max_stress": 14})
    d = optimize(m, log=quiet)
    c = m.mesh.centroids[:, 0]
    assert (d.rho_b*m.V)[c < 4].sum()/m.V[c < 4].sum() > 0.99
    u = m.solver.solve(m.F)[:, 0]                                   # the last factorization is the final design's
    vm = von_mises(m.nodes, m.tets, u, m.problem.material.E, m.problem.material.nu)
    free = ~m.keep & (d.rho_b > 0.8)
    assert vm[free].max() < 1.03*14


def test_stiffest_plate_agrees_with_the_optimality_criteria_method():
    """The same problem solved by the update from Phases 4 to 7: x <- x sqrt(-dc / (lam dv)),
    with lam from bisection on the volume. Two unrelated methods, one answer. (Gray designs
    creep for hundreds of iterations, so both get the same number.)"""
    n = 80
    m = model(objective="compliance", constraints={"volume_fraction": 0.4},
              settings={"beta_max": 1.0, "move": 0.2, "tolerance": 1e-9, "max_iterations": n})
    d = optimize(m, log=quiet)
    assert np.isclose(d.info["volume"], 0.4*m.V.sum(), rtol=0.005)

    chain = DesignChain(PDEFilter(m.nodes, m.tets, 4.0), m.keep)
    r = Responses(m, chain)
    x = start_design(m)
    for _ in range(n):
        e = r.evaluate(x)
        dv = chain.backward(chain.forward(x)[0], m.V)
        lo, hi = 1e-9, 1e9
        while hi/lo > 1 + 1e-8:
            lam = np.sqrt(lo*hi)
            step = x*np.sqrt(np.maximum(-e.df0, 0)/(lam*np.maximum(dv, 1e-30)))
            new = chain.lock(np.clip(step, np.maximum(x - 0.2, 1e-3), np.minimum(x + 0.2, 1)))
            lo, hi = (lam, hi) if chain.forward(new)[1] @ m.V > 0.4*m.V.sum() else (lo, lam)
        x = new
    oc = r.evaluate(x).info["compliance"]["down"]
    assert 0.97*oc < d.info["compliance"]["down"] < 1.005*oc


def test_lightest_plate_that_is_stiff_enough():
    m = model(constraints={"max_displacement": [{"region": "tip", "direction": "z", "limit": 0.008}]})
    d = optimize(m, log=quiet)
    assert d.converged, d.reason
    assert 0.97*0.008 < d.info["displacement"][0]["down"] <= 1.02*0.008          # the limit is used, not wasted


def test_several_limits_at_once():
    limits = {"max_stress": 14, "max_displacement": [{"region": "tip", "limit": 0.009}], "max_compliance": {"down": 0.8}}
    m = model(constraints=limits)
    d = optimize(m, log=quiet)
    assert d.converged, d.reason
    assert max(d.info["peak"].values()) <= 1.02*14
    assert d.info["displacement"][0]["down"] <= 1.02*0.009 and d.info["compliance"]["down"] <= 1.02*0.8


def test_a_mesh_too_coarse_for_its_members_gets_a_warning():
    d = optimize(model(constraints={"max_stress": 100}, settings={"filter_radius": 12.0, "max_iterations": 60}), quick=True, log=quiet)
    assert any("half-dense" in n and "filter radius (12 mm)" in n for n in d.notes)


def test_a_limit_that_cannot_be_met_is_reported_not_hidden():
    m = model(constraints={"max_stress": 14, "max_mass": 1.5}, settings={"max_iterations": 60})
    d = optimize(m, log=quiet)
    assert not d.converged
    assert "stress down" in d.reason or "mass limit" in d.reason


def test_a_restart_continues_exactly(tmp_path):
    settings = {"max_iterations": 14}
    limits = {"max_stress": 14}
    straight = optimize(model(constraints=limits, settings=settings), log=quiet)
    f = tmp_path/"run.npz"
    optimize(model(constraints=limits, settings={"max_iterations": 7}), checkpoint=f, log=quiet)
    resumed = optimize(model(constraints=limits, settings=settings), checkpoint=f, log=quiet)
    assert len(resumed.history) == 14
    assert np.allclose(resumed.rho, straight.rho, atol=1e-9)


class PowerCut(Exception):
    pass


def cut_at(iteration):
    """A log that ends the program when it hears of this iteration."""
    def log(text=""):
        if str(text).startswith(f"it {iteration:3d} "):
            raise PowerCut
    return log


def test_a_finished_design_does_not_change_when_it_is_started_again(tmp_path):
    """Finding 57. The saved step did not say that it was the last one, so every new start did one more iteration, and the part came out different."""
    f, m = tmp_path/"run.npz", model(constraints={"max_stress": 14})
    whole = optimize(m, quick=True, checkpoint=f, log=quiet)
    for _ in range(2):
        again = optimize(m, quick=True, checkpoint=f, log=quiet)
        assert len(again.history) == len(whole.history)
        assert np.array_equal(again.rho, whole.rho) and np.array_equal(again.nodal, whole.nodal) and np.array_equal(again.rho_b, whole.rho_b)
        assert whole.converged and again.converged and again.reason == whole.reason and again.info == whole.info


def test_a_finished_design_goes_on_if_it_is_asked_for_more(tmp_path):
    """The tolerance may change between runs. A design that is finished for a loose one is not for a strict one."""
    f = tmp_path/"run.npz"
    loose, strict = (model(constraints={"max_stress": 14}, settings={"tolerance": t}) for t in (0.05, 0.003))
    first = optimize(loose, quick=True, checkpoint=f, log=quiet)
    more = optimize(strict, quick=True, checkpoint=f, log=quiet)
    assert first.converged and len(more.history) > len(first.history)
    straight = optimize(strict, quick=True, log=quiet)
    assert straight.converged and more.converged


def test_a_run_that_was_cut_off_ends_with_the_same_design(tmp_path):
    """Cut off in the first stage, right after a stage began, and at the last iteration: the same numbers to the last bit."""
    whole = optimize(model(constraints={"max_stress": 14}), quick=True, log=quiet)
    began = next(h["iteration"] for h in whole.history if h["beta"] == 2)
    for cut in (7, began, began + 6, len(whole.history) - 1):
        f = tmp_path/f"run{cut}.npz"
        with pytest.raises(PowerCut):
            optimize(model(constraints={"max_stress": 14}), quick=True, checkpoint=f, log=cut_at(cut))
        again = optimize(model(constraints={"max_stress": 14}), quick=True, checkpoint=f, log=quiet)
        assert len(again.history) == len(whole.history), cut
        assert np.array_equal(again.rho, whole.rho) and np.array_equal(again.nodal, whole.nodal), cut


def test_a_checkpoint_of_another_problem_is_not_used(tmp_path):
    f = tmp_path/"run.npz"
    optimize(model(constraints={"max_stress": 14}, settings={"max_iterations": 3}), checkpoint=f, log=quiet)
    said = []
    optimize(model(constraints={"max_stress": 20}, settings={"max_iterations": 3}), checkpoint=f, log=said.append)
    assert any("different problem" in str(s) for s in said)


def test_a_stored_density_gives_the_same_design_again():
    """The phases stored the optimizer's own variable (*_rho.npy), before filter and projection."""
    m = model(constraints={"max_stress": 14}, stress={"exclude": 4})
    d = optimize(m, quick=True, log=quiet)
    again = given(m, d.rho)
    assert np.allclose(again.rho_b, d.rho_b) and np.allclose(again.nodal, d.nodal) and np.isclose(again.info["mass"], d.info["mass"])
    assert again.info["peak"].keys() == d.info["peak"].keys() and again.history == [] and again.converged


def test_a_density_that_does_not_fit_is_refused():
    m = model(constraints={"max_stress": 14}, stress={"exclude": 4})
    with pytest.raises(ProblemError, match=f"(?s)99 numbers.*{len(m.V)} elements"):
        given(m, np.ones(99))
    for wrong in (1.2, -0.2, np.nan):
        with pytest.raises(ProblemError, match="from 0 .*to 1"):
            given(m, np.full(len(m.V), wrong))


def test_quick_mode_is_shorter():
    full, quick = (optimize(model(constraints={"max_stress": 14}), quick=q, log=quiet) for q in (False, True))
    assert len(quick.history) < 0.7*len(full.history)
    assert np.isclose(quick.info["mass"], full.info["mass"], rtol=0.15)


def test_a_limit_on_overhangs_is_kept():
    """The stiffest plate, printed standing up. Half of the undersides that need support go away
    for a few percent of its stiffness."""
    free = model(objective="compliance", constraints={"volume_fraction": 0.4})
    a = optimize(free, log=quiet)
    area = sum(Undersides(free.nodes, free.tets, np.array([0, 0, 1.0])).areas(a.nodal)[:2])
    b = optimize(model(objective="compliance", constraints={"volume_fraction": 0.4, "max_overhang": 0.5*area},
                       manufacturing={"build_direction": "z"}), log=quiet)
    assert area > 40 and b.info["overhang"] <= 1.01*0.5*area
    assert a.info["compliance"]["down"] < b.info["compliance"]["down"] < 1.25*a.info["compliance"]["down"]


def test_an_acceleration_is_refused_by_the_optimizer_and_shown_by_the_model():
    """The load depends on the density then, and its gradient is Dexter's to derive. The whole force is known: mass times acceleration, the other way."""
    m = model(constraints={"max_stress": 14}, load_cases={"jolt": {"acceleration": [0, 0, "5000 m/s^2"]}})
    assert np.allclose(m.F.reshape(-1, 3).sum(axis=0), [0, 0, -40*24*4*2.7e-6*5000])
    with pytest.raises(ProblemError, match="jolt.*acceleration.*derived"):
        optimize(m, log=quiet)
