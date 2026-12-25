"""
The GE bracket through the package, against Phase 10's own code on the same mesh and design.

The geometry is licensed and not in the repository, so these tests only run on a computer that has it:

    pytest -m slow tests/test_ge.py          (4 minutes, 7 GB)

The reference numbers were computed with phase10-printability/ge_joint.py (setup and stress_pnorm, its
solver at a tolerance of 1e-10) for the stored design ge_jk1_rho.npy. For the 254 g design they are the
last lines of its own log, ge_jk3.log.
"""
import csv
from dataclasses import replace
from pathlib import Path

import meshio
import numpy as np
import pytest
from scipy.spatial import cKDTree
from validate_566 import rbe3_moment_z

from caldera.element import precompute_3d_fast
from caldera.filters import DesignChain, PDEFilter
from caldera.geometry import load_geometry
from caldera.loads import spread_load
from caldera.model import build_model, may_read
from caldera.problem import load_problem
from caldera.responses import Responses
from caldera.solver import make_solver
from caldera.verify import WholePart

ROOT = Path(__file__).parents[1]
MESH, DESIGN = ROOT/"phase8-ge-benchmark"/"ge_envelope_ref1.msh", ROOT/"phase10-printability"/"ge_jk1_rho.npy"
LIGHTEST, KAPPA = (ROOT/"phase10-printability"/name for name in ("ge_jk3_rho.npy", "kappa3.npy"))
WINNER = ROOT/"phase8-ge-benchmark"/"data"/"566.vtk"
pytestmark = [pytest.mark.slow, pytest.mark.skipif(not (MESH.exists() and DESIGN.exists() and WINNER.exists()), reason="needs the licensed GE data")]
LBF = 4.4482216152605


@pytest.fixture(scope="module")
def ge():
    p = load_problem(ROOT/"examples"/"ge_bracket.yaml")
    m = build_model(p, load_geometry(p.geometry, p.regions))
    return m, PDEFilter(m.nodes, m.tets, 7.5)


def phase_10(m):
    """The model as ge_joint.py sets it up: the same supports, loads, solid zones and stress zones."""
    X, c, bolt, pin = m.nodes, m.mesh.centroids, m.mesh.node_groups["bolt"], m.regions["pin"].nodes
    d_bolt, d_pin = cKDTree(X[bolt]).query(c)[0], cKDTree(X[pin]).query(c)[0]
    keep = np.zeros(len(m.tets), bool)
    keep[m.mesh.tet_groups["keep"]] = True
    keep |= d_bolt <= 3
    free = ~keep & (d_pin > 3)
    far, joint = np.where(free & (d_bolt > 10))[0], np.where(free & (d_bolt <= 10))[0]
    assert (len(far), len(joint), keep.sum()) == (222558, 101343, 66767)
    F = m.F.copy()
    F[:, 3] = rbe3_moment_z(X, pin, 3*len(X), 5000*LBF*25.4)
    return replace(m, F=F, keep=keep, fixed=np.unique(3*bolt[:, None] + np.arange(3)), measured=np.r_[far, joint],
                   weight=np.r_[np.ones(len(far)), np.full(len(joint), 706/600)])


def evaluate(m, pde, lock, gradients=False, design=DESIGN):
    rho = np.load(design)
    rho[m.keep] = 1.0
    r = Responses(m, DesignChain(pde, m.keep, lock_physical=lock, beta=8.0))
    return r.evaluate(rho, gradients=gradients), r


def test_phase_10s_inputs_give_phase_10s_numbers(ge):
    """The combined p-norm of all cases, its gradient, every peak and the mass."""
    m, pde = ge
    theirs = phase_10(m)
    e, r = evaluate(theirs, pde, lock=False, gradients=True)
    norm = np.array([706*(f + 1)/k for f, k in zip(e.f, r.correction)])            # one per load case
    total = (norm**8).sum()**(1/8)
    slope = np.array([706*g/k for g, k in zip(e.df, r.correction)])
    way = np.random.default_rng(0).standard_normal(len(m.tets))
    way[theirs.keep] = 0
    assert np.isclose(total, 1592.1701439, rtol=1e-6)
    assert np.isclose((norm/total)**7 @ slope @ way, -22.1146149, rtol=1e-5)
    assert np.allclose(list(e.info["peak"].values()), [706.30, 701.64, 657.28, 678.45], atol=0.05)
    assert np.isclose(e.info["mass"], 252.99, atol=0.01)


@pytest.mark.skipif(not (LIGHTEST.exists() and KAPPA.exists()), reason="needs the stored 254 g design")
def test_the_254_g_design_has_the_numbers_of_its_own_log(ge):
    """The last iteration in ge_jk3.log: 56,900 mm^3. "eff peaks" 706, 697, 653 and 680 MPa are the highest of all measured
    elements, where stress near a bolt counts 706/600 times. "joint raw" 573, 592, 460 and 299 MPa is only near the
    bolts, without that factor. Both include the correction kappa3 for the coarse mesh."""
    m, pde = ge
    theirs = phase_10(m)
    theirs = replace(theirs, kappa=np.load(KAPPA)[:, theirs.measured])
    near = theirs.weight > 1
    joints = replace(theirs, measured=theirs.measured[near], weight=np.ones(near.sum()), kappa=theirs.kappa[:, near])
    e, _ = evaluate(theirs, pde, lock=False, design=LIGHTEST)
    j, _ = evaluate(joints, pde, lock=False, design=LIGHTEST)
    assert [round(q) for q in e.info["peak"].values()] == [706, 697, 653, 680]
    assert [round(q) for q in j.info["peak"].values()] == [573, 592, 460, 299]
    assert np.isclose(e.info["mass"], 56903*m.problem.material.density, rtol=2e-4)


def test_the_problem_file_differs_in_ways_that_are_known(ge):
    """examples/ge_bracket.yaml is not a copy of ge_joint.py. For the same design it gives 257.9 g instead
    of 253.0 and lower peaks, because the solid zones are really solid here (Phase 10 filtered them, so
    their rims were half-dense). Three more differences change the peaks by less than 1%:

      - the torque has no stray moment (1.7% in Phase 8's formula)
      - bolts are held on the outside surface only. In Phase 8's mesh, two of the four are also held on
        an inner wall 8 mm from the axis, which the match by colour picked up
      - stress is also read in the parts of the solid rings that are more than 3 mm from bolts and pin
    """
    m, pde = ge
    bolt, pin = m.mesh.node_groups["bolt"], m.regions["pin"].nodes
    assert len(m.regions["bolts"].nodes) == 2741 and len(bolt) == 3605
    torque = np.cross(m.nodes[pin] - m.nodes[pin].mean(axis=0), m.F[:, 3].reshape(-1, 3)[pin]).sum(axis=0)
    assert np.allclose(torque, [0, 0, 564924], atol=1)
    e, _ = evaluate(m, pde, lock=True)
    assert np.isclose(e.info["mass"], 257.87, atol=0.02)
    assert np.allclose(list(e.info["peak"].values()), [680.2, 687.3, 655.8, 650.9], atol=0.5)


def optistruct():
    """What SimJEB publishes for every node of the winner: {column: values}."""
    with open(WINNER.with_suffix(".csv"), newline="") as f:
        rows = csv.reader(f)
        head = next(rows)
        table = np.array([[float(q or "nan") for q in row] for row in rows])
    return dict(zip(head, table.T))


def test_the_winning_bracket_moves_as_in_optistruct():
    """SimJEB publishes OptiStruct's displacements for the winner of the GE challenge (design 566). Phase 8
    matched three load cases and missed the torsion by 1.93%, because of the stray moment in its load."""
    mesh, column = meshio.read(WINNER), optistruct()
    X = mesh.points
    KE, V, edof, T = precompute_3d_fast(X, mesh.cells_dict["tetra"], 113.8e3, 0.342)
    bolt, pin, n = np.where(column["surf"] == 2)[0], np.where(column["surf"] == 3)[0], 3*len(X)
    a = np.radians(42)
    loads = dict(ver=dict(force=(0, 0, 8000*LBF)), hor=dict(force=(-8500*LBF, 0, 0)),
                 dia=dict(force=(-9500*LBF*np.sin(a), 0, 9500*LBF*np.cos(a))), tor=dict(moment=(0, 0, 5000*LBF*25.4)))
    solver = make_solver(KE, edof, n, (3*bolt[:, None] + np.arange(3)).ravel(), X)
    solver.factor(np.ones(len(T)))
    U = solver.solve(np.column_stack([spread_load(X, pin, n, **q) for q in loads.values()]))
    for name, u in zip(loads, U.T):
        theirs = np.stack([column[f"{name}_{k}disp"] for k in "xyz"], axis=1).ravel()
        error = np.linalg.norm(u - theirs)/np.linalg.norm(theirs)
        print(f"{name}: {100*error:.5f}%")
        assert error < 5e-6


def test_linear_elements_read_the_winners_peak_too_low(tmp_path, monkeypatch):
    """OptiStruct's peak in torsion is 865 MPa, from linear elements in a wall that is 2.4 mm thick. Quadratic
    ones on the very same mesh read 1077 MPa at the same spot. The nested meshes of `caldera verify` end at
    1189 MPa (README, Phase 10)."""
    monkeypatch.syspath_prepend(ROOT/"examples")
    from ge_winner import make
    column = optistruct()
    spot = np.array([column[k][np.nanargmax(column["tor_stress"])] for k in "xyz"])
    assert np.isclose(np.nanmax(column["tor_stress"]), 865.4, atol=0.1)
    p = load_problem(make(out=tmp_path))
    m = build_model(p, load_geometry(p.geometry, p.regions))
    X, T, regions = m.nodes, m.tets, m.regions
    del m
    part = WholePart(p, X, T, regions, 3.0)
    stress = np.where(may_read(p, regions, X, 3.0, part.size)[:, None], part.stress, 0)
    assert np.allclose(stress.max(axis=0), [803, 858, 641, 1077], rtol=0.005)
    assert np.linalg.norm(X[stress[:, 3].argmax()] - spot) < 1.5
