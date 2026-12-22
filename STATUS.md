# Status of the `caldera/` package

Branch `caldera-package`. Updated 2026-12-22.

## Where it stands

| Piece | State |
|---|---|
| Element, loads, supports | done, tested against the phase originals and exact elasticity |
| Solver (direct, multigrid fallback, no silent failures) | done, tested |
| Filter, projection, stress measure and adjoint | done, tested against finite differences |
| MMA with several constraints | done, tested against published optima |
| Mesh reading and health checks | done, tested |
| Regions that survive a re-mesh | done, tested |
| Problem file and validation | next |
| Optimization loop with checkpoints | next |
| Density to clean STL (holes, minimum wall) | to do |
| Nested-mesh stress verifier | to do |
| Report and one-command pipeline | to do |
| GE bracket from a problem file | to do |
| 254 g part cleaned up and re-verified | to do |

Run the tests: `pip install -e .[dev]`, then `pytest -n 8` (6 seconds).

## Baseline: the phase scripts before anything was changed

Run on copies of the phase folders, 2026-12-22.

| Check | Expected | Got |
|---|---|---|
| 2D MBB, MMA vs OC | 202.41 vs 202.77 | 202.41 vs 202.77 |
| 2D L-bracket, minimum volume at 200 MPa | 0.311 | 0.311 |
| Phase 7 fine bracket | c = 4.954 on ~264k tets | c = 4.9540 on 263,931 tets |
| Solver vs OptiStruct on the GE winner | 0.00% x 3, 1.93% torsion | 0.00% x 3, 1.93% torsion |
| 254 g part, stored nested checks | 682 MPa | 682 MPa over 136 checks |
| `check_*.py` in phases 6 to 10 | pass | pass, except `check_stress_grad.py` (below) |

`phase9-mma/check_stress_grad.py` passes on the mesh its docstring names (h = 4) and fails
at h = 2 and h = 1. The failing elements have gradients about 1000 times smaller than the
largest, so their single-element differences are round-off. The gradient itself is right:
`tests/test_stress.py` checks it along a random direction to 1e-6.

## Findings so far

1. **The 1.93% torsion mismatch was a load error, and it is solved.** `rbe3_moment_z` assumes the
   loaded nodes are balanced around the axis. The winner's pin nodes are not, so the formula adds
   a stray moment (1.7% of the torque, about y). With the full inertia matrix of the node
   group (`caldera.loads.spread_load`) the displacement field matches OptiStruct to 0.0000%.
   The winner's torsion peak on the 1 mm mesh becomes 855 MPa instead of 847.
2. **The linear solver was the bottleneck.** On the 392k-tet GE mesh a direct solver (PARDISO)
   factorizes in 1.1 s and solves four load cases in 0.6 s with residuals near 1e-11.
   One multigrid iteration took about 89 s.
3. **682 MPa is an estimate, not a strict bound.** The GCI rule assumes that the change from level
   to level shrinks. In 10 of the 52 checks above 450 MPa it grows, including the two that set
   682 and 678. The new verifier has to refine further there or say that it cannot bound them.
4. **The "3 stray holes" in the 254 g part look like 2 pinholes and 1 window.** The pinholes
   are about 0.6 and 1.1 mm in radius. The third opening is still open at 4.5 mm radius.
5. **Gmsh 5 changes the default file format** to 4.2, which meshio cannot read. The package
   pins Gmsh below 5 and explains the problem if someone brings such a file.
