# Learning notes: the new math in `caldera/`

In the phase folders the math came first and the code second. For the package it was the other
way round. This file lists every piece of math that is new, so it can still be derived by hand:
what it does, what to derive, a hint or two, and where it lives. The full derivations are in
`LEARNING_SOLUTIONS.md`. Try first, then compare.

What was moved over from the phases without a change (element stiffness, stress measure and its
adjoint, Heaviside projection, PDE filter, asymptotes) is not repeated here. The header of each
module says which function comes from which phase.

| | Topic | Worth doing first because |
|---|---|---|
| 1 | A force and a moment on any set of nodes | it explains the 1.93% torsion mismatch of Phase 8 |
| 2 | Several constraints at once | it is the step from Phase 9's bisection to a general optimizer |
| 3 | Checked steps (GCMMA) | it explains why the design no longer jumps over the stress limit |
| 4 | A limit on a displacement | it is the adjoint method in its simplest form |
| 5 | Which rigid motions are still free | |
| 6 | Why linear tets are too stiff in a thin wall | it is the reason the verifier of Phases 8 and 10 can read low |
| 7 | A quadratic tet from the linear one | |
| 8 | Multigrid on meshes that contain each other | |
| 9 | How much energy a mesh misses | |
| 10 | Closing a gap | |
| 11 | How thick is a wall? | it is the check behind "printable" |
| 12 | How wide is a gap? | |
| 13 | A normal at a node | |
| 14 | Curved triangles | |
| 15 | Learning from the finished part | it decides how many rounds a design needs |
| 16 | Overhangs of a density field | it is how a property of a surface becomes a constraint before there is a surface |
| 17 | More material, but where? | it is the notch theory of a textbook, used on a part that has no simple shape |
| 18 | Ball joints | it is where statics by hand and finite elements meet |
| 19 | A sharper projection without a jump | it is short, and it shows what the optimizer's variable really means |
| 20 | One needle, 48,000 elements | |
| 21 | Which places may be left out? | it is short, and it decides what "at most" is worth |
| 22 | Heat through a surface | it is Phase 3 in 3D, plus the one term that Phase 3 did not have |
| 23 | Stress from heat | it is short, and it shows what one temperature per tet leaves out |
| 24 | A temperature that changes inside a tet | it explains stress that is not there, and why quadratic tets do not show it |
| 25 | Pressure and heat together | |
| 26 | The edge of a ball, and the slivers behind it | |
| 27 | Where the stress has no end | |
| 28 | Heat in the gradient | it is short after your own derivation, and it shows what the hand problem cannot find |
| 29 | The coolest part | the solid part is the stiffest one, but not always the coolest |
| 30 | Two meshes and a grey edge | it says what "checked, not verified" is worth, and why a design is warmer than its part |
| 31 | More digits than a double has | |
| 32 | Leaving out a cooled surface | it says which simplification of the heat is safe, and why the same one is not safe for the stress |
| 33 | Where a pressure ends | it says why the stress under a pressure may be read, and under a bolt not |

---

## 1. A force and a moment on any set of nodes

**What it does.** Phase 8 shares a force equally over the pin's nodes and a torque about z by the
bolt-group formula. `spread_load` does the same for any force and any moment on any nodes, also
when they are not balanced around the axis.

**Derive.** Find nodal forces f_i with `sum f_i = F` and `sum r_i x f_i = M` that keep
`sum |f_i|^2 / w_i` as small as possible. Then show that `rbe3_moment_z` is the special case in
which the group's products of inertia are zero, and work out which stray moment it adds when they
are not.

**Hints.**
- Use one Lagrange multiplier for the force (a vector) and one for the moment (a vector).
- `omega . (r x f) = f . (omega x r)`, and `r x (omega x r) = |r|^2 omega - r (r . omega)`.

**Where.** `caldera/loads.py`: `spread_load`. Tests: `test_spread_load_contains_the_phase8_formulas`,
`test_phase8_moment_formula_adds_a_stray_moment_on_a_lopsided_group`.

## 2. Several constraints at once

**What it does.** With one constraint, Phase 9 finds the multiplier by bisection. With several, one
multiplier changes what the others should be, so they have to be found together. `MMAMulti`
maximizes the dual function W(lam) with Newton's method. The closed form for x stays the same.

**Derive.**
1. The minimizer x(lam) of the approximate Lagrangian (this is Phase 9's formula again).
2. The slope of W: `dW/dlam_i = f_i~(x(lam))`. Why does the change of x with lam not appear?
3. The second derivatives of W, and why variables at a bound do not contribute.
4. Why a slack `y_i` with the price `c y_i + y_i^2/2` keeps lam_i near c when no design in reach
   can satisfy the constraint.

**Hints.**
- For 2: x(lam) is a minimizer. What is the derivative of the Lagrangian with respect to x there?
- For 3: differentiate the condition `dL/dx_j = 0` with respect to lam_k.
- Count the unknowns: 390,000 densities, but only one multiplier per constraint.

**Where.** `caldera/mma.py`: `MMAMulti.solve_subproblem`. Tests:
`test_one_constraint_gives_the_same_step_as_bisection`, `test_several_constraints_solve_the_subproblem_exactly`.

## 3. Checked steps (GCMMA)

**What it does.** An MMA step only trusts an approximation. For stress it is often too optimistic:
the step lands over the limit, the next one repairs that with extra material, and the design
wanders. `GCMMA` compares the promise with the real values. Where the promise was too good, it adds
curvature to that approximation and takes the step again.

**Derive.**
1. If every approximation lies above the real function at the new design, and the old design is
   feasible, then the new design is feasible and no heavier. (Three lines.)
2. Adding `raa/R` to both slopes in p and q changes neither value nor slope at x, and raises the
   approximation elsewhere by `raa d`, with
   `d = sum (U - L)(x_new - x)^2 / ((U - x_new)(x_new - L) R)`.
3. How large raa must be for the approximation to reach the real value.
4. Every repeated step costs one more solve. Which `raa` should the next step start with: Svanberg's small
   starting value, all of what this step ended with, or something in between? What does each choice cost?

**Hint.** For 2, write `a = U - x`, `b = x - L`, `e = x_new - x` and bring
`a^2/(a - e) + b^2/(b + e) - a - b` over one denominator. Almost everything cancels.

**Where.** `caldera/mma.py`: `GCMMA.step`. Tests: `test_gcmma_only_ever_improves_a_feasible_design`,
`test_plain_mma_breaks_the_limit_on_the_same_problem`, `test_gcmma_remembers_how_strongly_the_limit_curves`.

## 4. A limit on a displacement

**What it does.** "The pin may move by at most 0.5 mm" becomes a constraint with a gradient for
every element, for one extra solve per load case.

**Derive.** The displacement of a region is `g = L^T u`, where L averages over its nodes. Show that
`dg/drho_e = -E'(rho_e) lam_e^T K_e u_e` with `K lam = L`. Then show that compliance is the case in
which lam is u itself, so that it needs no extra solve.

**Hints.**
- Add `lam^T (F - K u)`, which is zero, and choose lam so that `du/drho` drops out.
- lam has a meaning you can picture: the displacements under a unit force on that region.

**Where.** `caldera/responses.py`: `Responses.evaluate`. Test: `test_every_gradient_matches_finite_differences`.

## 5. Which rigid motions are still free

**What it does.** A part that is not held gives a singular stiffness matrix, and an error message
nobody understands. `free_motions` says "free to rotate about y" before anything is solved.

**Derive.** Write the six rigid motions as columns of a matrix B (3n x 6). Show that a combination v
is free exactly when `B_held v = 0`, B_held being the rows of the held degrees of freedom. Then show
that `B_held = Q R` has the same null space as the 6 x 6 matrix R.

**Hint.** The full singular value decomposition of B_held also returns a square matrix with one row
per held degree of freedom. How many GB is that for 45,000 of them?

**Where.** `caldera/loads.py`: `free_motions`. Tests: `test_free_motions_are_named`,
`test_free_motions_needs_little_memory`.

## 6. Why linear tets are too stiff in a thin wall

**What it does.** This is the reason the verifier now solves the whole part with quadratic tets. In a
wall that is two elements thick, linear ones bend too little. The ball that is cut out for the fine
meshes is then held at displacements that are too small, and its stress settles on a value that is
far too low.

**Derive.** Take a strip of thickness t in pure bending with zero Poisson's ratio,
`u = k x z`, `w = -k x^2/2`. Cut it into n layers of right triangles with legs a (along x) and
b = t/n (through the thickness), and interpolate the exact displacements linearly on each triangle.
1. Which strains does one triangle report, compared with the exact ones?
2. Show that the energy is too large by the factor `1 + 2/n^2 + 3 (G/E) (a/t)^2`.
3. Why can the finite element solution not be stiffer than that, and why is it a little softer?
4. Why is a quadratic element exact here?
5. Programs report the stress at a node as the average over the elements around it. Show that a node on the surface gets
   `1 - 2/(3n)` of the exact stress, if the curvature k is right.
6. Where GE's winner has its highest stress, the wall is 2.4 mm thick and the elements of SimJEB's mesh are 0.92 mm. OptiStruct lists
   865 MPa there. If the wall only bends, which range do 2 and 5 give for the exact stress?

**Hints.**
- On the triangle (0, z0), (a, z0), (0, z0 + b), work out the three corner values first.
- The layers sample z^2 like the trapezoidal rule.
- Three triangles meet at a node on the surface. Two of them have their horizontal edge on it, the third one layer deeper.
- For the range: once the wall is held at a curvature, once it carries a given moment.

**Check yourself.** For square cells and G/E = 1/2 the formula gives 1.88, 1.22 and 1.05 for 2, 4
and 8 layers. The error falls with 1/n^2. On a plate with a hole the package measured 1.53, 1.13
and 1.034, the same 1/n^2. The nested meshes read 1,172 MPa at that spot of the winner.

**Where.** `caldera/element.py`: `quadratic_stiffness`; `caldera/verify.py`: `WholePart`. Tests:
`test_quadratic_tets_bend_exactly_and_linear_ones_do_not`, `test_a_thin_wall_in_bending`.

## 7. A quadratic tet from the linear one

**What it does.** The 30 x 30 stiffness of a quadratic tet is put together from the 3 x 3 blocks of the
linear one that Phase 7 already computes. No new B matrix is needed.

**Derive.** With the linear shape functions L_1..L_4, the quadratic ones are `L_a (2 L_a - 1)` at the
corners and `4 L_i L_j` on the edges.
1. Their gradients, as combinations of the four constant gradients of the linear tet.
2. The stiffness block between nodes a and b as a sum over blocks of the linear stiffness.
3. The factors in closed form.

**Hints.**
- The integral of `L_i L_j` over a tet is V/20 for i != j and V/10 for i = j. That of L_i is V/4.
- Check: two corners a and b get 0.6 K_aa if they are the same, and -0.2 K_ab if not.

**Where.** `caldera/element.py`: `quadratic_slopes`, `quadratic_table`, `quadratic_stiffness`. Test:
`test_quadratic_stiffness_has_exactly_six_free_motions`.

## 8. Multigrid on meshes that contain each other

**What it does.** Splitting every tet into 8 makes 8 times the elements. A direct solver takes far more
than 8 times as long on a solid lump. `NestedSolver` uses the coarser mesh, which is already solved,
as the main step for the finer one.

**Derive.**
1. For a chain of n linear bar elements, the eigenvalues of `D^-1 K` (D = diagonal of K). Which errors does
   a damped Jacobi step remove quickly, and which does it hardly touch?
2. Let P give each new node the mean of its two ends. Show that `P^T K_fine P = K_coarse` exactly.
3. Of all corrections `P d`, show that the one with `K_coarse d = P^T r` leaves the least energy in the error.
4. The smoother needs the largest eigenvalue of `D^-1 K` (D = the 3 x 3 diagonal blocks). Show that it is never
   more than the number of nodes of an element.
5. One flat tet gave an eigenvalue of 3.33, and the smoother believed 2.75. By how much does a smoothing step
   multiply that part of the error? What does conjugate gradients make of it?
6. Twelve products `D^-1 K x` can be used in two ways: keep only the last vector, or keep all of them and take the best
   combination (Lanczos). How much does each amplify the eigenvalue 3.33 over all those below 2.70?

**Hints.**
- For 1, try `u_j = sin(j theta)`.
- For 2, no algebra is needed: a function that is linear on the big tet is also one on the 8 small ones.
  What does that say about its energy?
- For 4, look at one element, and at the squared length of a sum of n vectors.
- For 6, "the best combination" is a polynomial. Which one stays below 1 on an interval and grows fastest outside?

**Where.** `caldera/solver.py`: `NestedSolver`, for 4 to 6 `_widen` and `_largest_eigenvalue`. Tests:
`test_nested_multigrid_matches_the_direct_solver`, `test_nested_multigrid_needs_no_more_steps_on_a_finer_mesh`,
`test_one_flat_tet_does_not_derail_nested_multigrid`.

## 9. How much energy a mesh misses

**What it does.** The report says by how much the model of the whole part is too stiff. The true answer is
not known, so it has to be estimated from the solution itself.

**Derive.** For given loads and exact displacements u, let u_h be the finite element solution. Show that
the compliance is too low by exactly the energy of the error: `C - C_h = a(u - u_h, u - u_h)`, where
`a(v, w)` is the integral of `eps(v) . D eps(w)`. Then replace the unknown stress by the one
averaged at the nodes, and integrate the difference over a tet in which it is linear.

**Hint.** `a(u, v) = F . v` and `a(u_h, v) = F . v` for every v in the finite element space. Subtract.

**Where.** `caldera/verify.py`: `WholePart._error_energy`. The idea is by Zienkiewicz and Zhu (1987).

## 10. Closing a gap

**What it does.** A gap that is too narrow to get powder out of, or a pinhole, is filled. Everything else
stays as it is. With a signed distance field this takes two steps: grow the solid by r, then shrink
it by r.

**Derive.** Show that a point is filled exactly when no ball of radius r that covers it is free of solid. What
happens to a slot of width 2.1 r, to one of width 1.9 r, and to an inside corner?

**Hint.** After growing, the centre of a free ball lies outside the grown solid. How far from there does
shrinking reach?

**Where.** `caldera/surface.py`: `close_gaps`. Tests: `test_closing_fills_a_pinhole_and_leaves_everything_else_alone`,
`test_closing_rounds_an_inside_corner_with_its_radius`.

## 11. How thick is a wall?

**What it does.** The thickness at a place is the diameter of the ball that touches both sides there. That works
for flat walls, wedges and rods alike.

**Derive.**
1. A ball touches one surface at a (direction out of the material: n_a) and another at b (n_b). Show that its
   radius is `r = |b - a| / |n_b - n_a|`. Check it for a flat wall and for a round rod.
2. The ball touches a triangle at p and the plane of another triangle, which contains q. Show that
   `r = (q - p) . n_q / (1 - n_p . n_q)`.

**Hints.**
- Write the centre of the ball twice, once from each side.
- Why is the straight way through the material not good enough? Look at a point near a sharp edge.

**Where.** `caldera/surface.py`: `find_walls` (on a grid, to repair walls); `caldera/part.py`: `thin_walls` (on the
finished triangles, to check them). Tests: `test_a_thin_rod_becomes_a_rod_of_the_right_diameter`,
`test_the_rounded_end_of_a_wall_is_as_thick_as_the_wall`.

## 12. How wide is a gap?

**What it does.** The width of a gap at a point is the diameter of the widest free ball that covers the point. It is not
the distance between the two sides.

**Derive.** Two round tips of radius R face each other at a distance g. Show that the widest free ball that covers
the point in the middle has the diameter `g + g^2/(4R)`. What does that mean for blunt tips, and for sharp ones?

**Hint.** Move the ball sideways, away from the middle. It gets larger, but it must still cover the point.

**Where.** `caldera/part.py`: `room`. Test: `test_the_room_between_two_tips_is_wider_than_their_distance`.

## 13. A normal at a node

**What it does.** A node of a triangulated surface belongs to several flat triangles with different normals. `corner_normals`
averages them with weights that give the exact normal on a sphere, however uneven the triangles are.

**Derive.** Put the node at the origin and let v_1, v_2, ... be its neighbours, all on a sphere. Show that
`sum (v_i x v_i+1) / (|v_i|^2 |v_i+1|^2)` points along the sphere's normal at the node.

**Hints.**
- Show first that `v . n = -|v|^2/(2R)` for every point v on the sphere.
- Then look at the points `v/|v|^2`. In which surface do they all lie?

**Where.** `caldera/curved.py`: `corner_normals`. The formula is by Max (1999).

## 14. Curved triangles

**What it does.** When triangles are split, the new nodes should lie on the real, curved surface. There may be no
CAD file to ask, so the surface is rebuilt from the corners and their normals.

**Derive.** An edge of length c runs between two points of a circle with radius R. (3 and 4 are about neighbouring patches.)
1. The middle of the straight edge is about `c^2/(8R)` too deep.
2. Make the edge a cubic curve whose control points are moved into the tangent planes at its two ends. Show that
   it is still too deep, but only by the share `3/16 (c/R)^2` of that.
3. Two patches with the same edge curve still meet in a kink unless they share their tangent planes along the whole edge. What does a kink
   cost? Beside an inside corner of a solid whose angle is `pi + delta`, stress grows like `r^(lambda - 1)`, with
   `sin((pi + delta) lambda) = -lambda sin(pi + delta)`. Show that for a small delta `1 - lambda` is about `2 delta/pi`. By how
   much does a peak rise every time the elements are halved, if the kink is 2 degrees?
4. Along an edge, let W(t) be its direction and A(t) a direction across it that depends on the two ends alone. Show that two patches that
   leave the edge in the directions `lam W + mu A` have the same tangent plane there, whatever their lam(t) and mu(t) are.

**Hint.** For 2, use the half angle `alpha` with `c = 2 R sin(alpha)`, find the height of the middle in closed form, and only
then expand in alpha. The terms with alpha^2 cancel. For 3, set `lambda = 1 - eps` and keep only what is linear in eps and delta.

**Where.** `caldera/curved.py`: `Curved`. Tests: `test_new_surface_nodes_land_on_the_curved_surface`,
`test_neighbouring_patches_do_not_meet_in_a_kink`, `test_the_rim_of_a_round_bar_follows_the_circle`. The edges are those of Vlachos and
others (2001), the inside is by Walton and Meek (1996).

## 15. Learning from the finished part

**What it does.** The optimizer reads stress on a coarse mesh. The verifier finds the true stress of the finished part. Their ratio
at a place, r, becomes that place's `kappa` in the next round, and the optimizer keeps `kappa s` below the limit. But the design
answers: material moves, a corner gets sharper, and r is not what it was.

**Derive.** Look at one corner. Let `k = ln(kappa)` be the correction it had and `rho(k)` the logarithm of the ratio that is found afterwards.
1. Which k is the right one? What happens in the first round if r does not depend on the design?
2. Near the right value k\* let `rho(k) = k* + a (k - k*)`. By what factor does the error `k - k*` shrink per round if the new correction
   is simply the ratio that was found?
3. `learn` gives a corner that was corrected and still misses its shortfall twice: `kappa_new = r^2/kappa`. Find the factor for that, and
   the range of a in which it is better.
4. Why must this rule not be used for a = 0, and why does that case never reach it?
5. A corner had r = 1.20 and got kappa = 1.20. In the next round r = 1.26. What is a, and which kappa does it ask for?

**Hint.** Write every rule as `k_new = k + w (rho(k) - k)`. Only w differs.

**Think about.** Corrections are never taken back. Imagine two layouts, each with one bad corner. What would the rounds do if a correction
were dropped as soon as its corner is gone?

**Where.** `caldera/pipeline.py`: `learn`, `next_try`. Tests: `test_a_corner_that_was_corrected_and_still_misses_gets_the_shortfall_twice`,
`test_a_correction_is_remembered_and_never_shrinks`.

## 16. Overhangs of a density field

**What it does.** A printer has to support every underside that lies flatter than 45 degrees. On the finished part that is a sum over
triangles (`hanging`). The optimizer has no triangles, only the filtered density phi, and its surface is the contour phi = 1/2. The area
of the undersides is then an integral over the volume, which has a gradient like any other response.

**Derive.**
1. In one dimension phi(x) rises from 0 to 1 somewhere. Show that the integral of `H'(phi) |phi'| dx` is 1, no matter how phi rises. What
   does that give for a flat layer in 3D?
2. The coarea formula says: the integral of `f |grad phi|` over a volume is the integral over t of the integral of f over the contour
   phi = t. Use it to say what the integral of `chi H'(phi) |grad phi|` over the volume really is.
3. b is the build direction and `n = grad phi/|grad phi|`. Why is n.b the cosine of the angle between an underside and the plate, and
   why does a top side never count?
4. The gradient needs the derivative of `s(g) = |g| chi(c)` with `g = grad phi` and `c = g.b/|g|`. Derive it.
5. Which share of a ball's surface needs support?

**Hint.** For 1, substitute t = phi(x). For 4, check the result with Euler's rule: s(2g) = 2 s(g), so `g . ds/dg = s`.

**Think about.** The optimizer could turn a flat underside into a row of teeth that point down. What would this integral say about it, and
what would a printer say? `islands` counts such places. How would you find them if you raise a plane through the part?

**Where.** `caldera/overhang.py`: `Undersides`, `hanging`, `islands`. Tests: `test_a_ball_of_density_has_the_cap_of_a_sphere`,
`test_gradient_of_the_area`, `test_a_leg_that_ends_in_the_air_is_found`.

## 17. More material, but where?

**What it does.** When a finished part misses its stress limit by less than 10%, or when only two rounds are left, its layout is kept and it gets more material (`stronger`). A missed limit
on stiffness belongs to the whole part, so all its members get thicker. Stress is too high at single places, and only they get more (`repair`): a larger radius in a hollow, a thicker
wall elsewhere.

**Derive.**
1. How does the stress of a bar in tension change with its cross-section A? Now take a beam in bending whose cross-section grows but keeps its shape.
   Show that its stress goes with A^(-3/2).
2. A wall can only grow in thickness. Which exponent does bending give then?
3. The whole part grows by moving its surface outward by the same distance d. Show that its volume V grows by about S d (S: the area of its surface),
   and that a wall thinner than 2V/S gains more than the average.
4. Inglis (1913): next to an elliptical hole with the half-length a across the pull and the radius r at its ends, the stress is `K = 1 + 2 sqrt(a/r)` times as high as far
   away. What does that give for a round hole? How much does the peak fall if only r grows by half, for a = r and for a much larger than r?
5. Near one value of r, K goes with a power of r. Show that the exponent is `-sqrt(a/r)/K`. On the engine mount I measured exponents from -0.2 to -0.4. How deep are such
   notches, compared with their radius?
6. The code makes a radius need^5 times as large, where need is how many times too high the stress is. Which exponent does that assume? Is it a careful choice?
7. The radius has to be read from triangles first. A parabola `w = u^2/(2R)` is only right near the bottom of a circular hollow. Show that `w = s^2/(2R)` holds on the whole circle, if s is
   the straight distance from the bottom and not its projection u.
8. An inside corner of 90 degrees gets a fillet of radius R. How much material is that per mm of its length? What do 300 mm of such corners cost in aluminium when R goes from 2.5 to 4 mm?
9. A hollow is filled by rolling a ball over the surface from outside: whatever the ball cannot reach becomes material. A small hole of radius a in a thin web of thickness t is to be closed that way. How deep does a
   ball of radius R reach into it? Which is the smallest ball that closes a hole of 2.7 mm in a web of 1.3 mm, and how thick is the plug with a ball of twice the hole's width?

**Hint.** For 1, use `sigma = M c/I`. If every length of a cross-section grows by a factor q, how do A, c and I grow? For 7, write down the circle that touches the line w = 0 at the origin.

**Think about.** In the engine mount 3% more material in the whole part lowered the peak by 8% and 6% by 16%, but in another try 3.5% lowered it by only 4.5%. Which exponents
are these? What do they say about how well a verified peak can be repeated?
In the hottest corner of the upright, 4 instead of 2.5 mm lowered the stress from 134 to 114 MPa. How deep is the notch it acts like (4)? And why did the peak of the whole part
only fall to 124 MPa?
The worst place of a later upright had a radius of 9.4 mm in a wall of 3.6 mm. Why would a larger radius do nothing there?

**Where.** `caldera/pipeline.py`: `correct`, `stronger`, `repair`. `caldera/part.py`: `hollows` reads the radius. `caldera/surface.py`: `reinforce` fills and thickens, and both fade out with
the distance, because a step would be the next notch. Tests: `test_a_hot_hollow_gets_rounder_and_a_hot_wall_thicker`, `test_the_radius_of_a_hollow_is_measured`,
`test_only_the_hollow_at_a_hot_place_gets_rounder`, `test_a_window_in_a_thin_web_is_really_closed`.

## 18. Ball joints

**What it does.** A rigid support sets single DOFs to zero: you strike out their rows and columns of K. A ball joint lets its surface turn and holds only the
average displacement. That is one equation `c . u = 0` per held direction, and it ties hundreds of DOFs together. The rows c are collected in C.

**Derive.**
1. Minimise the energy `u.K u/2 - u.F` under the condition `C u = 0`, with one Lagrange multiplier per row, f. Which two equations come out, and what are
   the multipliers in the real part?
2. Take away the joints, and nothing holds the part. K is then singular. Which displacements does it map to zero, and which right-hand sides can
   `K u = F + C^T f` have at all?
3. The code holds r single DOFs for a moment, just enough to stop the part (`hang`). Show that they carry no force once loads and joint forces are in balance,
   whichever ones were picked.
4. x is the solution for the loads and Z the one for a unit force in every joint, both with the temporary DOFs held. R contains the rigid motions.
   Show that `u = x + Z f + R a` solves everything, and find the small system for f and a. How many equations has it for the upright?
5. The upright is held by six forces: three in the lower joint, two in the upper one, one in the steering link. Why do they not depend on the design?
   What changes with a seventh?
6. The adjoint method needs the same solve with another right-hand side. Why is that allowed here? Show that `F2 . u1 = F1 . u2`.

**Hint.** For 3, multiply `K u = F + C^T f + P p` by a rigid motion. p are the forces in the temporary supports, P puts them on their DOFs.

**Think about.** The first upright held its three joints rigidly, and every load acted on the steering axis. After 16 minutes the optimizer had cut off the
steering link. Which two things were wrong with the model? Which of them could you have found with a pencil?

**Where.** `caldera/solver.py`: `settle`, `OnJoints`. `caldera/loads.py`: `hang`, `free_motions`. Tests: `test_the_solution_fits_the_full_system_of_equations`,
`test_joint_forces_follow_from_statics_whatever_the_design`, `test_a_joint_that_carries_nothing_is_pointed_out`.

## 19. A sharper projection without a jump

**What it does.** The projection gets sharper in steps: beta = 1, 2, 4, 8. The phases kept the design variable rho when beta doubled. But the same rho
then stands for less material wherever it is below 1/2. The coarse design of the upright lost 30% of its mass in one step, and its peak stress rose to 16 times
the limit. `optimize` now keeps what rho *stands for*: it takes the rho that gives the same density with the new beta.

**Derive.**
1. The inverse of the tanh projection: rho_t as a function of rho_b.
2. rho = 0.35 everywhere, and beta goes from 4 to 8. By how much does the density drop, and by how much the stiffness (penalty 3)? Which rho would have kept both?
3. The projection acts on the filtered density, but the code corrects the design variable. Where is that exact? What happens at the surface of a member,
   where rho jumps from 0 to 1? Does the surface move?

**Hint.** For 3: which value is the same for every beta when eta = 1/2?

**Where.** `caldera/filters.py`: `Projection.inverse`. `caldera/optimize.py`: `optimize`. Tests: `test_inverse_undoes_the_projection`,
`test_a_sharper_projection_does_not_throw_the_design`.

## 20. One needle, 48,000 elements

**What it does.** Before TetGen fills the finished surface, `merge_close` and `without_flat` take out triangles that are far narrower than the others. One such triangle, 0.5 mm long and
0.000015 mm wide, once got 48,000 elements in a part that needs 20,000. And because the typical element size of a mesh was its median, it fell from 1 mm to 0.0001 mm.

**Derive.**
1. Two long sides of a triangle meet at a small angle theta. At the distance s from that corner the triangle is `theta s` wide. An element next to it has to be about as small as
   that width, or it gets a bad shape. How many elements lie along the triangle, from s0 to its full length L? Put in the numbers above.
2. A mesh of N elements of 1 mm gets M more of 0.0001 mm. For which M does the median element jump to the small size? By how much does the size change below which a quarter of the
   *volume* lies?
3. Two corners may be merged if they have exactly two neighbours in common. Draw a thin three-sided tube, merge two corners across it, and see what goes wrong when there are three.

**Hint.** For 1: a stretch ds holds ds/(theta s) elements.

**Where.** `caldera/part.py`: `merge_close`, `without_flat`, `even_and_fill`. `caldera/mesh.py`: `typical_size`. Tests: `test_a_tiny_jog_in_a_sharp_edge_disappears`,
`test_merging_never_folds_the_surface`, `test_a_triangle_without_height_is_taken_out`.

## 21. Which places may be left out?

**What it does.** The verifier solves the whole part once and then looks at single places with finer meshes. It cannot do that everywhere, so it leaves out the places whose stress is too low
to hold the peak. For that it has to guess how much finer meshes would add there. The first rule took the largest rise at the places tried so far, and it was wrong: the hottest places
of a finished part are easy ones. In the engine mount they rose by 11% at most, so the search ended after 9 places. One that was left out would have risen from 238 to 279 MPa, past the peak of 274.

**Derive.**
1. Of 329 places in three finished parts, 6 rose by more than 25%. A search leaves out 30 places that would beat the peak with such a rise. How likely is it that none of them does?
2. The peak has 92% of the limit. Which readings may be left out if the stress can be 1.11 times the reading? And with 1.4 times?
3. A place is dropped as soon as its bound lies below the highest bound so far. v(c) is the answer for load case c alone, and the answer for several load cases is the worst v(c) among them. Show that fewer load
   cases can then never give a worse answer. The first frozen verifier compared every place with one highest bound for all load cases together. Find two places and two load cases for which it calls a part safe,
   but unsafe as soon as one load case is taken away.
4. A round cavity in a pulled bar has about twice the stress of the bar beside it, however small it is. The elements of the whole part are larger than the cavity and hardly see it. Up to which peak
   elsewhere does a rule with 1.4 find it? Which other information would you use, so that no factor is needed?

**Hint.** For 1: multiply the chances. For 3: a place without a bound, because its stress rises with every mesh, makes a part unsafe. How many meshes does it take to see that? For 4: the package knows the smallest radius that it gave to the surface itself (`min_gap`), but not that of a part from somewhere else.

**Where.** `caldera/verify.py`: `verify`, `RISE`. Test: `test_a_place_that_the_whole_part_reads_far_too_low_is_found`.

## 22. Heat through a surface

**What it does.** `caldera/heat.py` is Phase 3 in 3D: `k_e = B^T B k V`, and known temperatures move to the right side. New is a surface that a fluid touches. It brings in `h (T_inf - T)` per area,
so the unknown temperature stands in the load.

**Derive.**
1. Put `q = h (T_inf - T)` into the surface term `integral of N_i q dA` of the weak form, with a T that is linear on a triangle. What stays on the right side, and which 3x3 matrix moves to the left?
2. A steel pipe (k = 50 W/(m K)) has an inner radius of 10 mm and an outer radius of 20 mm. Inside runs a fluid of 100 °C with h = 3000 W/(m^2 K), outside one of 20 °C with h = 2000 W/(m^2 K).
   How much heat goes through one metre of pipe, and how warm are its two walls?

**Hints.** For 1: over a triangle, the integral of `N_i N_j` is A/12, and A/6 if i = j. For 2: the same heat passes every radius. Write each of the three temperature drops as that heat times a resistance.

**Where.** `caldera/heat.py`: `convection`, `steady_heat`. Test: `test_gate_h1_a_hollow_cylinder_converges_to_the_log_profile_with_second_order` has the pipe of question 2, in mm and mW.

## 23. Stress from heat

**What it does.** Every tet gets one temperature, the average of its four corners, and wants to grow by `eps_th = alpha dT [1, 1, 1, 0, 0, 0]`. `F_th` is the load that would stretch it by just that.
What it cannot grow is stress: `sigma = D (B u - eps_th)`.

**Derive.**
1. Inside a tet the temperature is linear, not constant. Show that the average of the corners still gives exactly the same `F_th`. What does the average leave out, then?
2. A block that is held on all sides gets dT warmer. Show that its stress is `-E alpha dT/(1 - 2 nu)`. A bar between two walls has only `-E alpha dT`. How much is that per degree for 6061-T6, and how large is
   the von Mises stress of the block, which is what `caldera check` prints?

**Hints.** For 1: which factors of `B^T D eps_th` change inside a linear tet? For 2: Hooke's law with the thermal strain. In the block all three strains are zero, in the bar one strain and two stresses.

**Where.** `caldera/heat.py`: `assemble_thermal_load`, `thermal_stress`. Tests: `test_the_thermal_load_would_stretch_every_tet_by_its_own_expansion`,
`test_gate_h2_a_block_held_on_all_sides_has_the_stress_of_the_closed_form`, `test_a_bar_between_two_rigid_walls_has_the_stress_of_the_textbook`.

## 24. A temperature that changes inside a tet

**What it does.** A free block, 10 mm thick, is 20 °C on one side and 120 °C on the other. It has no stress. Linear tets show up to 90 MPa with one cell through the thickness and still 51 MPa with four.
`caldera/heat_quadratic.py` uses quadratic tets and the temperature as it runs between the four corners, `T = sum of L_k T_k`, for the load and for the stress. Then the block has zero stress with one cell.

**Derive.**
1. A free body has the temperature `T = T_ref + g . x`, with a constant vector g. Find a displacement u whose strain is `alpha (T - T_ref)` in all three normal directions, without any shear. Which polynomial is it, and what
   does that say about linear and quadratic tets? What does the block look like when it is warm, and which radius does it bend to (alpha = 12e-6)?
2. Show that `f_th[a, i] = E alpha/(1 - 2 nu) * integral of (T - T_ref) dN_a/dx_i dV`, and that the integral is the volume times `sum over j, k of M[a, j, k] dL_j/dx_i (T_k - T_ref)` with a table M of pure numbers. Work out M for a
   corner and for an edge. How much of the load goes to the corners when all four temperatures are the same?
3. The stress has to be calculated with the temperature of the same point, not with the average of the tet. What would the free block show with the right displacement and the average? Compare with question 1 of section 23.

**Hints.** For 1: try `u = alpha ((g . x) x - g |x|^2/2)`. For 2: `dN_a/dL_a = 4 L_a - 1` at a corner and `dN/dL_i = 4 L_j` on the edge ij. Over a tet the mean of `L_j L_k` is 1/20, or 1/10 for j = k.

**Where.** `caldera/heat_quadratic.py`: `thermal_table`, `thermal_load`, `stress`. Tests: `test_gate_a_free_block_with_a_linear_temperature_has_no_stress`, `test_the_thermal_load_is_the_integral_over_every_tet`.

## 25. Pressure and heat together

The first piston (`docs/PISTON.md`) has a highest stress of 69 MPa from the pressure alone, 25 MPa from the heat alone, and 65 MPa from both. `break-testing/piston_study.py` adds the six stress components of both solutions
and only then takes the von Mises stress.

a) Why may the components be added, but not the two von Mises stresses?
b) At one point the pressure gives (-60, 0, 0) MPa in x, y and z, and the heat (20, 0, 0). What is the von Mises stress of each, and of both together? And with (-20, 0, 0) from the heat?
c) Show that the von Mises stress of a sum is never higher than the sum of the two von Mises stresses.
d) The yield stress falls with the temperature. Why can the place with the highest stress be another one than the place that is closest to yielding?

## 26. The edge of a ball, and the slivers behind it

**What it does.** The verifier cuts a ball out of the finished part, reads the highest stress in it on finer and finer meshes, and asks whether it settles. Its cut surface is held at the displacements of the whole part. Two things
went wrong with that. Where the stress climbs towards a hotter place outside the ball, the highest value lies at the edge of what is read, and it "rose" on every mesh although the stress is finite. And in a thin curved
wall every reading was up to 1% too low, however fine the ball was.

**Derive.**
1. Towards the edge of what is read, the stress climbs by g MPa per mm. On mesh k the node next to the edge lies d_k before it, anywhere between 0 and h/2^k with equal chance. What does the ball read on each mesh, and to which
   value does it settle? How likely is it that the second step is larger than the first, so that "it rises" is said of a finite stress? (Take meshes 0, 1 and 2, so two steps.)
2. The old repair was a smaller ball around that highest value. Whose stress does its last step belong to? Why may only a ball with its highest value inside answer?
3. A hollow surface of radius R is cut into flat faces of length h. How thick is the sliver of material between the face and the true surface, at its thickest and on average? A wall of thickness t gets that much
   thicker. By which share is it too stiff when it is pulled, and when it is bent? The ball has the right thickness, but its cut follows the wall that is too thick. By which share is its stress too low?
4. Write the answer to 3 as one fraction of two energies that holds for both. Why is it too much in a thick part?
5. The verifier does not calculate the slivers. It takes the energy of the ball on its first mesh over that on its finest one, minus 1. The cut is held at given displacements. Why does this energy only go down from mesh to mesh? Show that a wall that has to carry a given
   force reads too little stress by exactly this share, whatever made the first mesh too stiff.

**Hint.** For 1: which condition on d_0, d_1 and d_2 makes the second step the larger one? First keep d_2 fixed. For 3: a given moment bends a wall like 1/t^3, a given curvature gives a stress like t.

**Where.** `caldera/verify.py`: `Ball._read`, `move`, `Ball.refine`. Tests: `tests/test_rising.py`, with the exact solutions in `tests/known_answers.py`.

## 27. Where the stress has no end

**What it does.** At a sharp inside corner the exact stress is infinite, so no finite reading is a bound. The verifier has to know such a place by its readings, or by its shape. Every number in the rules for that follows from a short calculation.

**Derive.**
1. Near a corner the stress goes like r^-a, and a mesh with elements of size h reads about c h^-a. What is the ratio of two steps in a row when h is halved each time? And at a smooth place, where the error goes with h or with h^2? So between which two numbers has the
   border to lie? Which rates p do 0.71 and 0.87 stand for? The last step is d, and each further one is r times the one before. How much is still missing, and for which r is the band of 1.25 d/(2^0.5 - 1) too small?
2. At a slit a = 1/2. By how much can three finer meshes raise the reading at most? (That is `FOLDED`.)
3. Two flat faces meet at an inside fold of 33 degrees, so there are 213 degrees of steel. Free faces ask for sin(p w) = -p sin(w), with w the angle of steel and a = 1 - p. Find a. The stress is 100 MPa at 1 mm. What is it at 0.01 mm?
4. A drill leaves a pit with an angle of 118 degrees. How steeply does its wall rise around the point? In a round cavity of radius R, how steeply does the line to a neighbour at the distance h rise? Below which R would the rule of 18 degrees take the cavity for a pit?

**Hint.** For 1: write down three readings and subtract. For 3: start at p = 0.7 and try. For 4: a chord of a circle.

**Where.** `caldera/verify.py`: `judge`, `sharp`, `turns`, `FOLDED`. Tests: `tests/test_rising.py`, the first part.

## 28. Heat in the gradient

**What it does.** A density changes the temperatures, the temperatures push, and the push changes every response. Dexter derived this gradient by hand before a line of it was built: the three equations are at the top of `caldera/coupled.py`. These are the questions that came up while it was built.

**Derive.**
1. One element with one displacement and one temperature: p = 3, rho = 0.5, k0 = 4, K0 = 8, A0 = 3, F = Q = 1, and beside it a spring S = 1 that has no density. Find T, u, the stress s = K0 u - A0 T, lam, mu and ds/drho. Which numbers change without the spring? Two of the three terms of the slope
   are equal here. Which mistakes can this problem therefore not find?
2. The thermal stress is D (B u - eps_th), so it depends on T directly. Why is dJ/dT of the von Mises stress zero all the same?
3. The compliance is F.u, and now u also contains what the part grows. What is lam? When is it u? Can F.u become negative?
4. Some temperatures are given. Then -K_fc T_c stands on the right side, and it depends on the densities too. Why does the gradient need no extra term for it?
5. Two of the fifteen combinations of a response with force, heat or both have the gradient zero. Which ones?

**Hint.** For 1: K = rho^3 K0 + S. For 2: what do three equal normal stresses do to a von Mises stress? For 4: write K_T T with the whole T, given values included, and take only the rows of the free nodes.

**Where.** `caldera/coupled.py`, `caldera/responses.py`. Tests: `tests/test_coupled.py`, the ones named "gate".

## 29. The coolest part

**What it does.** Before the optimizer starts, `check_targets` refuses limits that no design can meet. For the stiffness that is easy: nothing is stiffer than the solid part. For the highest temperature it is not true, and the code may only refuse what it can prove.

**Derive.**
1. The part has one given temperature, 0, and heat Q comes in. Show that Q.T can only grow when an element conducts less.
2. So which temperature of the solid part is a lower bound for the hottest place of every design?
3. Three nodes and a sink at 0. Node 1 gets the heat 1 and is joined to node 2, node 2 to the sink, node 3 gets the heat 1.5 and is joined to the sink. All conductances are 1. Now add a fourth one between 2 and 3. What happens to the hottest node, and to Q.T?

**Hint.** For 1: Q.T = max over all fields v of (2 Q.v - v.K v).

**Where.** `caldera/model.py`: `_too_hot`. Test: `test_a_part_that_is_too_hot_even_when_it_is_solid_is_refused`.

## 30. Two meshes and a grey edge

**What it does.** The verifier does not know heat. So a heated part is solved on two meshes, with elements of the size h and h/2, and the value that is compared with a limit is `b + |b - a|`: the second reading plus the whole last step. Where a cooled surface ends on a flat face or in a hollow, the last step counts 2.4 or 3.8 times, and at the corner of a square pad 4.4 times. And a design is warmer than the part that is made of it, because a grey element weighs `rho` but conducts `rho^3`. `caldera run` learns that difference from its last part.

**Derive.**
1. A reading on elements of the size h is `v + c h^p`, where v is the exact value. How far is b from v, in terms of a, b and p?
2. For which p is `b + |b - a|` enough? How much too high is it for p = 2, and how much too low for p = 1/2? What happens at a sharp inside corner?
3. The heated tube of the tests has 214.9 MPa exactly, and its two readings are 214.3 and 216.2 MPa. Which p is that?
4. A bar carries heat along its length. A share g of its mass is grey, with the density rho. How much warmer does it get than a solid bar with the same mass and the same length, if the grey elements (a) lie along its sides, (b) are a slice that all the heat has to cross? Take g = 0.16 and rho = 0.5. A small bracket got 40 K warmer than its bolts as a design and 30 K as a part. Which of the two is that closer to?
5. Look at an edge where a surface with a given temperature (T = 0) ends and an insulated one begins. The material fills the angle w between them. Which powers `T = r^a sin(a angle)` solve the heat equation and both conditions? What is the smallest a for w = 90, 180 and 270 degrees? Where is the heat flux infinite? The first element at the edge sees the function r^a between 0 and h, so its error goes with h^a. How many last steps are left in each of the three cases? And what is T near the edge if the second surface is not insulated but held too, at another temperature?
6. At the corner of a square pad the end of the cooled surface has a bend. Write `T = r^a f(direction)`, with r the distance from the corner. Which equation is left for f on the unit sphere, and what is its eigenvalue? Check it at the corner of a block, where T is easy: z with one cold face, x z with two, x y z with three. For the corner of a square pad on a flat face, a computer finds the eigenvalue 0.3845. What is a, and how many last steps are left?

**Hint.** For 1: write down a and b and get rid of c. For 4: conductances add up in (a), resistances in (b). For 5: the angle runs from the cooled surface (0) to the insulated one (w), and no heat crosses that one. For 6: in spherical coordinates the part of the Laplace operator with r is `T'' + 2 T'/r`.

**Where.** `caldera/heat_check.py`: `check_heat`, `slowest`, `power`. `caldera/pipeline.py`: `learn`, `wasted`. Tests: `tests/test_heat_check.py`, `tests/test_heat_run.py`.

## 31. More digits than a double has

**What it does.** The solver finds displacements x with K x = b and stops when b - K x is small, here 1e-10 of b. For the unit load of a ball joint it did not get there on a fine mesh. The part hangs from single points then and turns as a whole, so the forces K x are small differences of large numbers. Now what is left over, b - K x, is calculated with 26 more binary digits, and the solver goes once more for that.

**Derive.**
1. A double keeps 53 binary digits, so one rounding costs up to 1.1e-16 of a number. On a mesh with 86,000 rows, the largest products K_ij x_j are 39 N, and the length of the load vector b is 0.045 N. How accurate can K x be, compared with b, if every row is wrong by about one rounding of 39 N and the errors of the rows are independent? The solver got stuck at 4e-11.
2. Half as large elements: 8 times as many rows, products about as large, and a load vector half as long. By which factor does the error grow? When does it pass 1e-10?
3. Write K and x as a head with 26 binary digits plus a tail. Why has the product of two heads no rounding error in a double?
4. A row adds up to 600 of these products. Why has the sum no rounding error either, if the digits of K are counted from the largest sum of |K_ij| over a row and not from the largest K_ij?
5. How large are the rounding errors that are left?

**Hint.** For 1: independent errors add up like the sides of a right angle. For 3 and 4: count in steps of 2^-26 of the largest number. Then everything is a whole number, and a double holds every whole number up to 2^53.

**Where.** `caldera/heat_quadratic.py`: `cut`, `left_over`, `displacements`. Tests: `tests/test_heat_quadratic.py`.

## 32. Leaving out a cooled surface

**What it does.** A surface with convection has to stay solid in a design, because convection has no density in the gradient. If the convection on it is left out, the design may change it. The study of the solid piston asks what that does to the temperature and to the stress.

**Derive.**
1. One shape, calculated twice: T with the oil on a surface S, T' without it (no heat goes through S then). All other surfaces with a fluid stay as they are. Let w = T' - T. Which equation holds for w inside, which condition on the other surfaces, and which one on S?
2. Show that w >= 0 everywhere if T is nowhere on S below the temperature of its oil. Where can the smallest w lie?
3. When is that condition not met, although every fluid but the gas is an oil? In the piston the oil at S has 110 °C and the pin bores have 90 °C.
4. A wall of thickness t is held flat but may get longer and wider. The heat flux q goes in on one side and out into the oil on the other. How large is the highest thermal stress? Take q = 0.3 W/mm^2, t = 5 mm, k = 157.3 W/(m K), E = 74.9 GPa, nu = 0.33 and alpha = 22.8e-6 per K. What is left of it if the oil is taken away and the heat has to leave through the edges far away?
5. Two equal bars with the temperatures T1 and T2 are joined at both ends and stay straight. How large is the stress? Find a case where leaving out the cooling of one bar makes it larger, and one where it makes it smaller. What follows for the question whether the simplification is safe?

**Hint.** For 2: at the place of a smallest value on the surface, the slope outwards cannot be positive.

**Where.** `break-testing/piston_study.py`: `dry`, `compare`. Tests: `tests/test_piston_study.py`.

## 33. Where a pressure ends

**What it does.** The verifier reads no stress near a load, because at the edge of a rigid pin it has no end. The heat check reads it on surfaces that carry nothing but pressure. That is only right if the stress stays finite where the pressure stops.

**Derive.**
1. A thick tube with the radii 10 and 20 mm has 60 MPa inside and may not get longer. Where is the von Mises stress highest, and how large is it (nu = 0.3)?
2. Two flat faces meet in an edge, and the material fills the angle w between them. The first one (angle 0) carries the pressure p, the second one nothing. Try the Airy function `phi = r^2 f(angle)` with `f = a + b angle + c cos(2 angle) + d sin(2 angle)`. How do the stresses depend on r? Write down the four conditions on f.
3. Solve them for an outside edge, w = 90 degrees. How large is the von Mises stress with p = 10 MPa and nu = 0.3, if the part cannot get thicker?
4. Now a flat face, w = 180 degrees. Which number stays free, and what does it mean? How large is the shear stress straight below the end of the pressure? Why does the value at that point depend on the direction?
5. For which other angle do the four equations have no solution, and what happens there? Why does the check not depend on this formula at an inside corner?

**Hint.** `s_angle = 2 f`, `s_r = 2 f + f''`, `shear = -f'`.

**Where.** `caldera/heat_check.py`: `where_read`, `only_pressure`. Tests: `test_gate_the_stress_at_the_inner_wall_of_a_tube_under_pressure`, `test_where_a_pressure_ends_the_stress_does_not_rise`.

## 34. Filling a flat pit

**What it does.** The stress at the point of a pit has no end, however flat the pit is. Before a part is printed, `caldera fill` moves the nodes around the point outward until the bottom is round. It looks for the surface whose curvature changes least from node to node, and it may only add material.

**Derive.** Let w(r) be the height of the surface over the plane through the bottom, and small slopes, so that the curvature is H = w'' + w'/r (twice the mean curvature).
1. H of a round hollow with the radius R, `w = r^2/(2R)`, and of a cone that rises by the angle a, `w = r tan a`. What happens to each at r = 0?
2. A cone that rises by 15 degrees gets a round bottom that touches it at the distance c = 2.34 mm from the middle (two mesh edges). How large is the radius R of the ball, and how thick is the filling in the middle? No small slopes here.
3. One method makes the integral of H^2 as small as possible, another one the integral of |grad H|^2. A round hollow ends at a sharp outside edge that must not move, while the slope there is free. Which of the two leaves the hollow as it is? (What does each demand at a free end?)
4. Every corner of a triangle with the normal N goes by u_i >= 0 along its own direction n_i. When is it certain that no material is taken away? Which nodes may therefore not move?
5. The finder calls a node a pit by the angles at which its neighbours stand: `sin(angle_j) = (x_j - x_v) . n_v/r_j`. How does this sine change if v goes by u_v and j by u_j? Why does it help that the answer is linear?

**Hint.** For 2: ball and cone have the same slope where they touch. For 3: vary the surface by a small v with v = 0 at the edge but a free slope, and integrate by parts.

**Where.** `caldera/pits.py`: `points`, `roundest`, `_slopes`, `_fill`. Tests: `tests/test_pits.py`.

## 35. The loads of a piston and of an upright

**What it does.** Two functions turn the numbers of an engine and of a car into forces. The formulas are Dexter's own derivation of 31 December 2026, used as they are.

**Derive.**
1. A piston hangs on a rod of length L and a crank of radius r. Write its position over the crank angle t, keep the first term in r/L, and derive `a = -r w^2 (cos t + (r/L) cos 2t)`.
2. At which angles does the acceleration point down, and at which up? Draw the free body of the piston for both. In which of them is the force in the rod `F_gas - m |a|`, and what is it in the other?
3. A car corners with a = mu (m g + D)/m. Take the moments about the wheels on the inside and find the load on the outer front wheel. Which assumption hides in the factor f?
4. Not derived yet: the tire touches the road 45 mm outside the bearing, and the brake disc sits 35 mm off its middle. Which moments about x and z does each of them add to the bearing and to the caliper? Compare with `examples/gt3_upright.yaml`.

**Hint.** For 1: `cos phi = sqrt(1 - (r/L)^2 sin^2 t)`, about `1 - (r/L)^2 sin^2 t/2`. For 3: half of the transfer of a whole axle would need the roll stiffness.

**Where.** `caldera/loads.py`: `piston_loads`, `upright_loads`. Tests: `tests/test_loads.py`.

## 36. A part that is accelerated

**What it does.** A load case can have an `acceleration`. Then every gram of the part pulls the other way, and a piston needs that at the top of its way. The check of a finished part with heat knows this load. The optimizer refuses it, because the load changes with the density.

**Derive.**
1. A bar with the length l and the density d is held at its top and accelerated upwards with a. How large is the stress at the height z above its lower end? Take 200 mm, 2.7 g/cm^3 and 12,057 m/s^2. What is it at the top, and how long would the bar have to be to reach 145 MPa?
2. The load of one tet on node i is the integral of `-d a N_i`. How much of the force does each of the 4 corners of a linear tet get? Now the 10 nodes of a quadratic one: `N = L (2L - 1)` at a corner and `4 L_i L_j` at an edge. The mean of `L^2` over a tet is 1/10, and that of `L_i L_j` is 1/20.
3. Why do the corners get a negative share, and why is that no mistake?
4. The units: g/mm^3 times mm^3 times m/s^2. By what do you divide to get N?
5. **For the optimizer, by hand, before anything is built:** the density of an element is `x_e`, its stiffness is `x_e^p K_e`, its load is `x_e` times the full one. Write down the derivative of the compliance `F . u` with respect to `x_e`. Which term is new, and which sign can it have? What happens to `u` in an element with a tiny density, where the load falls like x and the stiffness like x^3?
6. The pin holds the piston in the pull, so its force is the mass times a. What does that add to the derivative if the pin is a load, and what if it is a support?

**Hint.** For 2: the ten shares add up to 1.

**Where.** `caldera/model.py`: `inertia`. `caldera/problem.py`: `refuse_acceleration`. Tests: `test_gate_a_hanging_bar_carries_its_own_weight`, `test_an_acceleration_and_a_force_that_holds_it_balance`.
