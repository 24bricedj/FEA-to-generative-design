"""Every objective and constraint: its value, and its gradient against finite differences."""
import copy

import numpy as np
import pytest
from conftest import box_mesh, directional_fd

from caldera.filters import DesignChain, PDEFilter
from caldera.mesh import Mesh
from caldera.model import build_model
from caldera.problem import load_problem
from caldera.responses import Responses
from test_model import BEAM


def responses(objective="mass", constraints=None, **changes):
    d = copy.deepcopy(BEAM)
    d.update(objective=objective, constraints=constraints or {"max_stress": 200}, **changes)
    m = build_model(load_problem(d), Mesh(*box_mesh((12, 4, 4), (40, 12, 12), jitter=0.15)))
    chain = DesignChain(PDEFilter(m.nodes, m.tets, 7.0), m.keep)
    chain.proj.beta = 4.0
    return Responses(m, chain)


def design(r, seed=0):
    rng = np.random.default_rng(seed)
    rho = r.chain.lock(rng.uniform(0.3, 0.9, len(r.model.V)))
    return rho, np.where(r.chain.keep, 0, rng.normal(size=len(rho)))


ALL = {"max_stress": 30, "max_mass": 9, "max_compliance": {"down": 50},
       "max_displacement": [{"region": "tip", "direction": "z", "case": "down", "limit": 0.3},
                            {"region": "tip", "limit": 0.3}]}


def test_every_gradient_matches_finite_differences():
    r = responses("mass", ALL, stress={"exclude": 4, "joints": [{"region": "wall", "within": 12, "max_stress": 20}]})
    r.model.kappa = np.random.default_rng(5).uniform(1, 1.4, (2, len(r.model.measured)))
    rho, d = design(r)
    e = r.evaluate(rho)
    assert e.names == ["mass limit", "stress down", "stress side", "compliance down",
                       "displacement tip down", "displacement tip down", "displacement tip side"]
    r.freeze = True                                     # hold the peak correction while differencing
    for i, name in enumerate(["objective"] + e.names):
        value = (lambda x: r.evaluate(x).f0) if i == 0 else (lambda x, i=i: r.evaluate(x).f[i - 1])
        ad = (e.df0 if i == 0 else e.df[i - 1]) @ d
        fd = directional_fd(value, rho, d)
        assert np.isclose(ad, fd, rtol=1e-7), f"{name}: adjoint {ad:.8e}, finite difference {fd:.8e}"


def test_compliance_objective_gradient_matches_finite_differences():
    r = responses("compliance", {"volume_fraction": 0.4})
    rho, d = design(r, 1)
    e = r.evaluate(rho)
    assert e.names == ["mass limit"]
    assert np.isclose(e.df0 @ d, directional_fd(lambda x: r.evaluate(x).f0, rho, d), rtol=1e-7)


def test_values_mean_what_their_names_say():
    r = responses("mass", ALL)
    solid = np.ones(len(r.model.V))
    r.chain.proj = None                                 # physical density = 1 everywhere
    e = r.evaluate(solid)
    i = e.info
    assert np.isclose(e.f0, 1.0) and np.isclose(i["mass"], 40*144*2.7e-3)
    assert np.isclose(e.f[0], i["mass"]/9 - 1)
    u = r.model.solver.solve(r.model.F)
    assert np.isclose(i["compliance"]["down"], r.model.F[:, 0] @ u[:, 0])
    assert np.isclose(e.f[1], i["peak"]["down"]/30 - 1)  # the correction makes the p-norm equal the peak
    assert np.isclose(e.f[4], abs(i["displacement"][0]["down"])/0.3 - 1)


def test_adds_up_to_phase10s_combined_stress_measure():
    """Phase 10 used one p-norm over all cases and both stress zones. Same exponent, so
    combining our per-case values must give its number and its gradient."""
    r = responses("mass", {"max_stress": 30}, stress={"exclude": 4, "joints": [{"region": "wall", "within": 12, "max_stress": 20}]})
    rho, _ = design(r, 2)
    e = r.evaluate(rho)
    P = 8.0
    pn = np.array([30*(f + 1)/c for f, c in zip(e.f, r.correction)])          # undo the scaling
    dpn = np.stack([30*g/c for g, c in zip(e.df, r.correction)])
    total = (pn**P).sum()**(1/P)
    combined = ((pn/total)**(P - 1)) @ dpn

    from ge_joint import stress_pnorm
    from heaviside import Projection
    from stress2d import StressMeasure
    from caldera.element import iso_D_3d, tet_B
    from caldera.stress import M3
    m = r.model

    class Solver:                                       # Phase 10's interface around our solver
        def solve(self, rb, penal, F):
            m.solver.factor(1e-9 + (1 - 1e-9)*rb**penal)
            return m.solver.solve(F)
        solve_adjoint = staticmethod(lambda R: m.solver.solve(R))

    class Filter:
        forward, backward = staticmethod(r.chain.filt.forward), staticmethod(r.chain.filt.backward)

    class Locked(Projection):                           # our chain holds keep elements exactly solid
        def forward(self, rt):
            return np.where(m.keep, 1.0, super().forward(rt))

        def backward(self, rt, g):
            return super().backward(rt, np.where(m.keep, 0.0, g))

    class Measure(StressMeasure):
        def evaluate(self, rho, u, case=0):
            return super().evaluate(rho, u)

    B, D = tet_B(m.nodes, m.tets), iso_D_3d(70000, 0.3)
    groups = []
    for w in (1.0, 1.5):
        S = m.measured[np.isclose(m.weight, w)]
        groups.append(("", S, Measure(B[S], D, m.edof[S], m.ndof, M=M3), w))
    old = dict(nodes=m.nodes, KE=m.KE, edof=m.edof, ne=len(m.V), names=m.cases, Fs=m.F, groups=groups,
               solver=Solver(), filt=Filter())
    pn_old, dpn_old, *_ = stress_pnorm(old, rho, Locked(4.0))
    assert np.isclose(total, pn_old, rtol=1e-9)
    assert np.allclose(combined, dpn_old, rtol=1e-6, atol=1e-9*np.abs(dpn_old).max())


def test_the_overhang_limit_and_its_gradient():
    """The only response that sees the filtered density itself, and not the projected one."""
    r = responses("mass", {"max_stress": 200, "max_overhang": 100}, manufacturing={"build_direction": "z"})
    rho, d = design(r, 2)
    e = r.evaluate(rho)
    i = e.names.index("overhang")
    assert np.isclose(e.f[i], e.info["overhang"]/100 - 1) and e.info["overhang"] > 0
    # a random density is nearly flat, and there |grad phi| bends within a small step
    assert np.isclose(e.df[i] @ d, directional_fd(lambda x: r.evaluate(x, gradients=False).f[i], rho, d, h=1e-5), rtol=1e-6)
