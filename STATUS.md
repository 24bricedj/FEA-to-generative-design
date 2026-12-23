# Status of the `caldera/` package

Branch `caldera-package`. Updated 2026-12-23.

**In short:** one command now goes from a problem file to a finished part, its verified peak
stress and a report. So far that is proven on a small test plate (80 seconds, 3 rounds, 13.98 MPa
verified against a limit of 14). Next come the engine mount example and then the GE bracket
through the same command.

**The 682 MPa claim for the 254 g part is withdrawn** (23 December). With force-loaded cuts the highest
computed stress is 696 MPa and the upper bound 760 MPa; 4 of 88 checks are over the 706 MPa limit.
The README on this branch says so. `main` still shows the old number until this branch is merged.

```
python -m caldera check   problem.yaml            # complete? possible at all? (seconds)
python -m caldera preview problem.yaml            # a coarse design, not verified
python -m caldera run     problem.yaml            # -> results/<name>/ with report.html, part.stl, part.vtu, summary.json
python -m caldera verify  part.stl problem.yaml   # judge a part that was made elsewhere
```

## Where it stands

| Piece | State |
|---|---|
| Element, loads, supports, regions, mesh checks | done, tested |
| Solver (direct, multigrid fallback, no silent failures) | done, tested |
| Filter, projection, stress measure, all gradients | done, tested against finite differences |
| Optimizer: GCMMA with several limits, checkpoints | done, tested |
| Problem file, early checks with clear messages | done, tested |
| Density to a clean, closed part with minimum walls and gaps | done, tested. A GE design from Phase 10 (jk1) comes out with 1.33 mm walls (1.27 needed), 2.97 mm gaps (2.54 needed), 1 body, 6 + 2 holes, 259.8 g |
| Stress verifier on nested meshes | done, tested against exact solutions |
| Pipeline, report, command line | done, tested on a small plate |
| Example that is not GE (engine mount, STEP file) | problem file written, preview runs, full run next |
| GE bracket from a problem file, compared with Phase 10 | to do |
| 254 g part checked with the new verifier, compared with the force-loaded cuts | done: the two methods agree at the 23 old spots, and three flaws of the STL turned up (finding 1) |
| 254 g part cleaned up from its density field | waits for `ge_254g_inputs.zip` and `ge_254g_field.zip` |
| Second demo (suspension upright, STEP file) | geometry and problem file written, checked, not optimized yet |
| Learning notes (`LEARNING.md`, `LEARNING_SOLUTIONS.md`) | done for everything built so far |
| README section, install from a fresh clone | to do |

Run the tests: `pip install -e .[dev]`, then `pytest -n 8` (277 tests, 2 minutes).

## Baseline: the phase scripts before anything was changed

Run on copies of the phase folders, 2026-12-22.

| Check | Expected | Got |
|---|---|---|
| 2D MBB, MMA vs OC | 202.41 vs 202.77 | 202.41 vs 202.77 |
| 2D L-bracket, minimum volume at 200 MPa | 0.311 | 0.311 |
| Phase 7 fine bracket | c = 4.954 on ~264k tets | c = 4.9540 on 263,931 tets |
| Solver vs OptiStruct on the GE winner | 0.00% x 3, 1.93% torsion | 0.00% x 3, 1.93% torsion |
| 254 g part, stored nested checks (since withdrawn, finding 1) | 682 MPa | 682 MPa over 136 checks |
| `check_*.py` in phases 6 to 10 | pass | pass, except `check_stress_grad.py` (below) |

`phase9-mma/check_stress_grad.py` passes on the mesh its docstring names (h = 4) and fails
at h = 2 and h = 1. The failing elements have gradients about 1000 times smaller than the
largest, so their single-element differences are round-off. The gradient itself is right:
`tests/test_stress.py` checks it along a random direction to 1e-6.

## Findings so far

1. **The 682 MPa of the 254 g part is withdrawn.** The verifier of Phases 8 and 10 solves the whole
   part with linear tets and holds each ball at those displacements. Where a thin wall bends,
   that solution is too stiff, bends the ball too little, and the stress settles on a value that is
   too low. In a test case (a plate with a hole, two elements through the thickness) it levels off
   near 180 MPa, and the right answer is about 286. Nothing in the ball shows it. In a wall with
   four elements the error is 7%, in pure tension 2%. Two independent remedies:
   - Load the cut with forces instead of displacements (`cut_bias.py`, run on 23 December): highest
     computed stress 696 MPa, upper bound 760 MPa, 4 of 88 checks over 706.
   - Solve the whole part with quadratic tets, which can bend (`caldera/verify.py`). At the 23 old spots
     (92 checks): highest computed stress 706 MPa, upper bound 747 MPa, 1 check over 706. The two
     remedies agree. The same balls held at linear displacements give 647 and 677 MPa, so the
     withdrawn number can be reproduced on another mesh: the method was wrong, not the mesh.
   Left to choose its own spots, the new verifier found three that the old list missed, all of them flaws of
   the STL: a pinhole at (-60, -47, 26) and sharp dents at (-86, -29, 37) and (-125, -37, 18). Stress there
   passes 1200 MPa and keeps rising with refinement, because the surface has sharp inside edges (23 of
   them, 18.5 mm in all). So for this STL no peak stress can be stated. The cure is a new surface made from
   the density field, once `ge_254g_field.zip` is here.
   The 481 MPa of the 387 g part was read from a single 1 mm mesh and has not been rechecked either.
2. **Such a number is an estimate, not a strict bound.** The error band assumes that the change from level
   to level shrinks. In 10 of the 52 old checks above 450 MPa it grows, including the two that set
   682 and 678. The new verifier refines further there, or says that it cannot bound them.
3. **The 1.93% torsion mismatch was a load error, and it is solved.** `rbe3_moment_z` assumes the
   loaded nodes are balanced around the axis. The winner's pin nodes are not, so the formula adds
   a stray moment (1.7% of the torque, about y). With the full inertia matrix of the node
   group (`caldera.loads.spread_load`) the displacement field matches OptiStruct to 0.0000%.
   The winner's torsion peak on the 1 mm mesh becomes 855 MPa instead of 847.
4. **The linear solver was the bottleneck.** On the 392k-tet GE mesh a direct solver (PARDISO)
   factorizes in 1.1 s and solves four load cases in 0.6 s with residuals near 1e-11.
   One multigrid iteration took about 89 s.
5. **An optimizer hides stress where nobody looks.** Next to a support the stress is not read, so
   material was thinned exactly there. The package keeps a solid layer behind every support and
   load, as Phase 10 did by hand for the bolts.
6. **A faceted fillet gives false stress peaks.** The design mesh bends by up to 18 degrees from
   one triangle to the next at the 2.5 mm fillets of the GE bracket. The finished part gets its
   surface from the CAD file, meshed finer. Where there is only a mesh, as for GE, a smooth surface
   is laid through its nodes. At the hottest joint of the jk1 design,
   three nested meshes read 916, 1009 and 1121 MPa with the facets, and 872, 907 and 916 without
   them: the growth came from the facets.
7. **The "3 stray holes" in the 254 g part look like 2 pinholes and 1 window.** The pinholes
   are about 0.6 and 1.1 mm in radius. The third opening is still open at 4.5 mm radius.
8. **Two corners that almost coincide can hang TetGen forever.** They come from the exact cut and are
   merged now. TetGen also runs in a process of its own with a time limit.
9. **Gmsh 5 changes the default file format** to 4.2, which meshio cannot read. The package
   pins Gmsh below 5 and explains the problem if someone brings such a file.
