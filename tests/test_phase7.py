"""
Phase 7's fine bracket on the package's elements, filter and solver. The reference is c = 4.954.

    pytest -m slow tests/test_phase7.py

The mesh, the load and the update are Phase 7's own (mesh_bracket3D.py, optimize_bracket.py,
optimize_mesh.py). Only the parts that Phase 7 found slow are replaced.
"""
import numpy as np
import pytest
from fem_mesh import compliance_and_sensitivity
from mesh_bracket3D import make_bracket
from mesh_io import read_element_sets, read_mesh_3d
from optimize_bracket import YP, pin_load
from optimize_mesh import move_schedule, oc_update

from caldera.element import precompute_3d_fast
from caldera.filters import PDEFilter
from caldera.solver import make_solver


@pytest.mark.slow
def test_phase_7s_fine_bracket_keeps_its_compliance(tmp_path):
    mesh, volfrac, penal = str(tmp_path/"bracket.msh"), 0.25, 3.0
    make_bracket(h=0.06, fname=mesh)
    nodes, tets, sets, faces = read_mesh_3d(mesh)
    groups, ndof = read_element_sets(mesh), 3*len(nodes)
    keep, void = groups["keep"], groups["void"]
    assert np.isclose(len(tets), 263931, rtol=0.02)           # another version of Gmsh may differ a little

    KE, V, edof, tets = precompute_3d_fast(nodes, tets, 1.0, 0.3)
    fixed = (3*sets["bolt"][:, None] + np.arange(3)).ravel()
    F = pin_load(nodes, faces["pin"], ndof, (0, 1, 0), 1.0, np.array([2.0, YP, 0.0]))
    solver, pde = make_solver(KE, edof, ndof, fixed, nodes), PDEFilter(nodes, tets, 0.25)

    rho = np.full(len(tets), volfrac)
    rho[keep], rho[void] = 1.0, 0.001
    seen = []
    for it in range(200):                                     # the loop of optimize_bracket_fine.py
        solver.factor(rho**penal)
        c, dc = compliance_and_sensitivity(rho, penal, KE, edof, solver.solve(F))
        dc = V*pde.forward(rho*dc/V)/np.maximum(1e-3, rho)    # Phase 7 smooths the sensitivities
        new = oc_update(rho, V, volfrac, dc, move_schedule(it), keep=keep, void=void)
        change, rho = np.abs(new - rho).max(), new
        seen.append(c)
        if it >= 30 and change < 0.01 or it >= 60 and np.ptp(seen[-15:])/c < 5e-4:
            break
    print(f"c = {c:.4f} after {it} updates on {len(tets)} tets")
    assert np.isclose(c, 4.954, atol=0.005)
