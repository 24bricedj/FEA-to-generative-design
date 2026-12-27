# What happened to the functions from the phases

The phase folders are untouched, with one exception (at the end). The package has its own copies. Names and math stayed the same, only the
Python loops became array operations, and tests compare them with the originals: `iso_D_3d`, `tet_gradients`, `element_stiffness_tet`,
`precompute_3d_fast`, `tet_B`, `von_mises`, `nodal_average`, `surface_load`, `rbe3_force`, `rbe3_moment_z`, `MMA`, `MMAConstrained`, `StressMeasure`,
`adjoint_term`.

These had to change:

| Function | Change | Evidence |
|---|---|---|
| `rbe3_moment_z` | Kept, but `spread_load` is used instead. It takes any force and moment, with the full inertia matrix of the node group. | The old formula is exact only when the nodes are balanced around the axis. The pin nodes of GE's winner are not, so it adds a stray moment of 1.7% of the torque. That was the 1.93% torsion mismatch. Now all four cases match OptiStruct to better than 0.001%. |
| `MMAConstrained.update_c` | New classes `MMAMulti` and `GCMMA`: the same closed-form step, but Newton's method for several multipliers instead of bisection for one, and every step is checked before it is accepted. | With one limit `MMAMulti` returns the same design as `MMAConstrained` (`tests/test_mma.py`). |
| `AdjointSolver`, `FastSolver` | One class, with a direct solver beside multigrid. A solve that did not converge raises an error. | The flag of the CG solver was received and dropped, so a failed adjoint would have fed a wrong gradient to the optimizer. |
| `PDEFilter` | Built with arrays, factorized with Cholesky. | Same matrix. It is ready in 2 s instead of over a minute at the size of the GE bracket. |
| `KappaStressMeasure` | Merged into `StressMeasure`: the weight of a joint and the correction for the coarse mesh are both one factor per element and load case. | Same p-norm as Phase 10 to 3e-8 (`tests/test_ge.py`). |
| Nested-mesh verifier | The whole part is solved with quadratic elements before the balls are cut out. | With linear ones a thin wall bends too little, and the stress settles on a value that is too low, without any sign of it. This is why the 682 MPa for the 254 g part is withdrawn. Force-loaded cuts give the same answer. |
| Raising beta | When the projection gets sharper, the design variable is converted so that the density stays what it was. | With the old number kept, the coarse upright lost 30% of its mass in one step and was 16 times over its stress limit. Now the step costs 11%. |
| `assemble_conductivity`, `apply_dirichlet_bc`, `assemble_thermal_load`, `recover_element_stress` of Phase 3 | The same formulas in `heat.py`, for tets instead of triangles and a volume instead of an area. New are heat flux, convection and the balance of the heat. | Exact solutions: a linear temperature, a pipe, a free block, a block held on all sides, a heated thick cylinder (`tests/test_heat.py`). |
| Growing thin walls | A wall of thickness w grows by (t - w)/2 on each side, not by t/2. | A 1.4 mm wall became 2.6 mm. |

In `phase9-mma/check_stress_grad.py` the second check now takes the three largest elements and three random directions. The old one failed on fine
meshes because it tested elements whose gradient is 1000 times smaller than the largest, where a finite difference is only round-off. A 1% error in the
adjoint still makes it fail.

## Found in the inputs of Phases 8 and 10

- The GE mesh of Phase 8 holds two of the four bolts on one wall too many (864 nodes on an inner wall 8 mm from the axis). Effect on the peaks: at most 0.5%.
- Phase 10 filtered its solid zones, so their rims were half-dense and the mass of a design came out about 5 g low on 254.
- The 254 g STL has a pinhole and two sharp dents where the stress keeps rising with refinement. No peak stress can be stated for that file. `STATUS.md`
  has the numbers of a new surface made from the same density.
