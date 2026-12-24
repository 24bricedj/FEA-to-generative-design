"""Ball joints: supports that hold the mean displacement of a surface but let it turn."""
import copy

import numpy as np
import pytest
from conftest import box_mesh, directional_fd

from caldera.filters import DesignChain, PDEFilter
from caldera.mesh import Mesh
from caldera.model import average_displacement, build_model, check_targets
from caldera.problem import ProblemError, load_problem
from caldera.responses import Responses
from caldera.solver import SolveError, settle
from caldera.verify import WholePart
from test_model import BEAM

E, NU = 70000.0, 0.3
PLATE = {**BEAM, "regions": {"low": {"box": [[-1, -1, -1], [6, 5, 0.01]]}, "high": {"box": [[-1, -1, 23.99], [6, 5, 25]]},
                             "link": {"box": [[34, -1, -1], [41, 5, 0.01]]}, "hub": {"box": [[14, -0.01, 8], [26, 0.01, 16]]}},
         "load_cases": {"push": [{"region": "hub", "force": [30, -80, 20]}], "twist": [{"region": "hub", "moment": [200, 300, 400]}]},
         "constraints": {"max_stress": 200}}
UPRIGHT = [{"region": "low", "fix": "xyz", "joint": "ball"}, {"region": "high", "fix": "xy", "joint": "ball"}, {"region": "link", "fix": "y", "joint": "ball"}]


def plate(supports=UPRIGHT, cells=(10, 2, 6), jitter=0.2, **changes):
    """A 40 x 4 x 24 mm plate that hangs like a suspension upright: two ball joints on its left side, one above the
    other, a steering link at the lower right, and the loads on a hub in the middle."""
    d = {**copy.deepcopy(PLATE), "supports": supports, **changes}
    return build_model(load_problem(d), Mesh(*box_mesh(cells, (40, 4, 24), jitter=jitter)))


def reference(m, stiffness):
    """All equations at once: K u + C^T lambda = F and C u = 0, solved as one dense system."""
    n, c = m.ndof, len(m.means)
    A = np.zeros((n + c, n + c))
    for e, dofs in enumerate(m.edof):
        A[np.ix_(dofs, dofs)] += stiffness[e]*m.KE[e]
    A[n:, :n], A[:n, n:] = m.means, m.means.T
    use = np.setdiff1d(np.arange(n + c), m.fixed)
    x = np.zeros((n + c, m.F.shape[1]))
    x[use] = np.linalg.solve(A[np.ix_(use, use)], np.vstack([m.F, np.zeros((c, m.F.shape[1]))])[use])
    return x[:n], x[n:]


SETS = {"just enough": UPRIGHT,
        "one too many": [UPRIGHT[0], {**UPRIGHT[1], "fix": "xyz"}, UPRIGHT[2]],
        "with a rigid support": [{"region": "low", "fix": "z"}, {"region": "low", "fix": "xy", "joint": "ball"}, UPRIGHT[1], UPRIGHT[2]],
        "held without them": [{"region": "low"}, UPRIGHT[1]]}


@pytest.mark.parametrize("kind", ["direct", "multigrid"])
@pytest.mark.parametrize("supports", SETS.values(), ids=SETS.keys())
def test_the_solution_fits_the_full_system_of_equations(supports, kind):
    m = plate(supports, settings={"solver": kind})
    stiffness = np.random.default_rng(1).uniform(0.05, 1, len(m.tets))
    stiffness[m.keep] = 1
    u, _ = reference(m, stiffness)
    m.solver.factor(np.ones(len(m.tets)))                    # a first design, then the real one
    m.solver.factor(stiffness)
    found = m.solver.solve(m.F)
    assert np.allclose(found, u, rtol=0, atol=2e-6*np.abs(u).max())
    assert np.allclose(m.solver.solve(m.F[:, 1]), u[:, 1], rtol=0, atol=2e-6*np.abs(u).max())
    for s in m.problem.supports:
        assert np.abs(average_displacement(m.nodes, m.regions[s.region], found)[list(s.axes)]).max() < 1e-9*np.abs(u).max()


def test_joint_forces_follow_from_statics_whatever_the_design():
    """Six held directions, six equations of balance: the forces do not depend on where the material is."""
    m = plate()
    middle = {name: average_displacement(m.nodes, r, m.nodes.reshape(-1, 1))[:, 0] for name, r in m.regions.items()}      # their centres
    arms = [(middle[s.region], np.eye(3)[k]) for s in m.problem.supports for k in s.axes]
    A = np.array([np.r_[e, np.cross(x, e)] for x, e in arms]).T
    loads = np.array([np.r_[f, np.cross(middle["hub"], f)] for f in ([30, -80, 20], [0, 0, 0])]).T
    loads[3:, 1] += [200, 300, 400]
    by_hand = np.linalg.solve(A, -loads)
    for seed in (0, 1):
        m.solver.factor(np.random.default_rng(seed).uniform(0.05, 1, len(m.tets)))
        m.solver.solve(m.F)
        assert np.allclose(m.solver.forces, by_hand, atol=1e-6*np.abs(by_hand).max())
    whole = WholePart(m.problem, m.nodes, m.tets, m.regions, m.exclude)
    assert list(whole.forces) == ["low", "high", "link"]
    for i, case in enumerate(["push", "twist"]):                     # x, y and z of low, x and y of high, y of link
        found = np.array([whole.forces[name][case] for name in whole.forces])
        assert np.allclose(found, [by_hand[:3, i], [*by_hand[3:5, i], 0], [0, by_hand[5, i], 0]], atol=1e-6*np.abs(by_hand).max())


def test_two_joints_on_one_surface_share_its_force():
    one, two = plate(), plate([*UPRIGHT, UPRIGHT[2]])
    for m in (one, two):
        m.solver.factor(np.ones(len(m.tets)))
    assert np.allclose(two.solver.solve(two.F), one.solver.solve(one.F), rtol=0, atol=1e-9)
    assert np.allclose(two.solver.forces[-2:], one.solver.forces[-1]/2) and np.abs(one.solver.forces[-1]).min() > 1


def test_joints_that_cannot_hold_the_loads_raise():
    """One joint that only holds x, and a load along y: no force of the joint can balance it."""
    along = lambda k: np.tile(np.eye(3)[k], 4)[:, None]/4
    move = np.linalg.qr(np.hstack([along(k) for k in range(3)]))[0]
    with pytest.raises(SolveError, match="cannot hold"):
        settle(along(1), np.zeros((12, 1)), along(0), along(0), move)


def test_a_beam_on_ball_joints_bends_like_one_that_is_simply_supported():
    """5 P L^3/(384 E I) and the like need ends that can turn. Clamped ends would bend 4 times less."""
    L, b, P = 60.0, 6.0, 100.0
    d = {**copy.deepcopy(BEAM), "supports": [{"region": "left", "joint": "ball"}, {"region": "right", "fix": "yz", "joint": "ball"},
                                             {"region": "roof", "fix": "y", "joint": "ball"}],
         "regions": {"left": {"plane": {"normal": "x", "offset": 0}}, "right": {"plane": {"normal": "x", "offset": L}},
                     "roof": {"box": [[27, -1, b - 0.01], [33, b + 1, b + 1]]}, "ring": {"box": [[27, -1, 0.5], [33, b + 1, b - 0.5]]}},
         "load_cases": {"down": [{"region": "ring", "force": [0, 0, -P]}]}, "constraints": {"max_stress": 300}}
    m = build_model(load_problem(d), Mesh(*box_mesh((40, 4, 4), (L, b, b))))
    whole = WholePart(m.problem, m.nodes, m.tets, m.regions, m.exclude)
    I, G = b**4/12, E/2/(1 + NU)
    theory = P*L**3/(48*E*I) + P*L/(4*5/6*b*b*G)
    down = -average_displacement(m.nodes, m.regions["ring"], whole.U[:, :, 0].reshape(-1, 1))[2, 0]
    assert np.isclose(down, theory, rtol=0.03) and np.isclose(whole.compliance["down"], P*down, rtol=1e-3)
    solid = check_targets(m)
    assert 0.6*theory < solid.compliance["down"]/P < theory          # the design mesh: linear tets are too stiff
    assert np.isclose(whole.linear_error, 1 - solid.compliance["down"]/whole.compliance["down"], atol=0.005)
    assert np.isclose(whole.stress[:, 0].max(), P*L/4*(b/2)/I, rtol=0.15)                # the largest bending stress, under the load


def test_every_gradient_is_right_on_ball_joints():
    limits = {"max_stress": 30, "max_compliance": {"push": 50},
              "max_displacement": [{"region": "hub", "direction": "y", "case": "twist", "limit": 0.3}, {"region": "hub", "limit": 0.3}]}
    m = plate(constraints=limits)
    chain = DesignChain(PDEFilter(m.nodes, m.tets, 6.0), m.keep)
    r, rng = Responses(m, chain), np.random.default_rng(0)
    rho = chain.lock(rng.uniform(0.3, 0.9, len(m.V)))
    d = np.where(chain.keep, 0, rng.normal(size=len(rho)))
    e = r.evaluate(rho)
    r.freeze = True
    for i, name in enumerate(e.names):
        fd = directional_fd(lambda x, i=i: r.evaluate(x).f[i], rho, d)
        assert np.isclose(e.df[i] @ d, fd, rtol=1e-6), name


def test_a_part_that_can_still_turn_is_refused():
    with pytest.raises(ProblemError, match="can still move: rotating about z"):
        plate(UPRIGHT[:2])
    with pytest.raises(ProblemError, match="can still move: .*, .*, "):
        plate(UPRIGHT[:1])


def test_a_joint_that_carries_nothing_is_pointed_out():
    """The first upright had all its loads on the steering axis. The optimizer left the steering link unconnected,
    and that only showed after 16 minutes. Statics tells it at once."""
    said = lambda **loads: [n for n in check_targets(plate(jitter=0, **loads)).notes if "carries almost nothing" in n]
    idle = said(load_cases={"up": [{"region": "hub", "force": [0, 0, 50]}], "tilt": [{"region": "hub", "moment": [0, 300, 0]}]})
    assert len(idle) == 1 and "'link'" in idle[0]
    assert said() == []


def test_a_ball_joint_always_gets_solid_material():
    """It pulls on its whole surface, so that surface must not be thinned away, with or without a limit on stress."""
    m = plate(objective="compliance", constraints={"volume_fraction": 0.4})
    for name in ("low", "high", "link"):
        face = {tuple(sorted(f)) for f in m.regions[name].faces.tolist()}
        behind = [any(tuple(sorted(np.delete(t, k))) in face for k in range(4)) for t in m.tets.tolist()]
        assert m.keep[behind].all() and any(behind), name


def test_a_force_on_a_held_ball_joint_is_refused_but_a_moment_is_not():
    with pytest.raises(ProblemError, match="goes straight into the support"):
        plate(load_cases={"useless": [{"region": "low", "force": [0, 0, 5]}]})
    m = plate(load_cases={"twist": [{"region": "low", "moment": [0, 0, 500]}]})
    m.solver.factor(np.ones(len(m.tets)))
    assert np.abs(m.solver.solve(m.F)).max() > 0


def test_only_ball_is_a_joint():
    with pytest.raises(ProblemError, match="supports.0..joint.*hinge.*ball"):
        plate([{"region": "low", "joint": "hinge"}])
