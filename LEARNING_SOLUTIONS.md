# Solutions to `LEARNING.md`

Try each one first. The numbers match the sections of `LEARNING.md`.

---

## 1. A force and a moment on any set of nodes

Minimize `1/2 sum |f_i|^2/w_i` subject to `sum f_i = F` and `sum r_i x f_i = M`. With a multiplier
a for the force and omega for the moment, the Lagrangian is

```
1/2 sum |f_i|^2/w_i  -  a . (sum f_i - F)  -  omega . (sum r_i x f_i - M)
```

Use `omega . (r x f) = f . (omega x r)` and set the derivative with respect to f_i to zero:

```
f_i = w_i (a + omega x r_i)
```

Put this into the two conditions. The r_i are measured from the weighted centre, so
`sum w_i r_i = 0` and the mixed terms vanish:

```
force:    sum f_i       = W a                                         = F    ->  a = F/W
moment:   sum r_i x f_i = sum w_i r_i x (omega x r_i)
                        = sum w_i (|r_i|^2 omega - r_i (r_i . omega)) = J omega = M
```

J is the inertia matrix of the group, exactly as for point masses w_i.

**The special case.** `rbe3_moment_z` uses `omega = (0, 0, Mz/J_zz)`. The moment this really produces is

```
J omega = Mz (J_xz/J_zz,  J_yz/J_zz,  1),      J_xz = - sum w x z,   J_yz = - sum w y z
```

The first two entries are zero if the nodes are balanced, for example mirrored about a plane
z = constant. On the pin of the GE winner they are not: 1.7% of the torque appears as an extra moment
about y. That stray moment is the whole 1.93% difference in the displacement field.

## 2. Several constraints at once

**The minimizer.** For given multipliers the approximate Lagrangian is a sum over the variables,

```
L(x, lam) = sum_j [ P_j/(U_j - x_j) + Q_j/(x_j - L_j) ] + lam . r,      P = p0 + sum lam_i p_i,  Q = q0 + sum lam_i q_i
```

so each variable can be treated on its own. Setting the derivative to zero gives

```
P/(U - x)^2 = Q/(x - L)^2   ->   sqrt(P) (x - L) = sqrt(Q) (U - x)   ->   x = (U + s L)/(1 + s),   s = sqrt(P/Q)
```

clipped to the box that the move limit allows. This is Phase 9's formula.

**The slope of W.** `W(lam) = L(x(lam), lam)`. By the chain rule

```
dW/dlam_i = dL/dlam_i + sum_j (dL/dx_j)(dx_j/dlam_i)
```

The second part is zero: either `dL/dx_j = 0` because x_j is a minimizer, or x_j sits at a bound and does not
move, so `dx_j/dlam_i = 0`. What remains is `dL/dlam_i = f_i~(x(lam))`, the approximated constraint value. A violated
constraint has a positive slope, so its multiplier goes up.

W is concave, because it is the minimum over x of functions that are linear in lam.

**The second derivatives.** For a variable that is free to move, `dL/dx_j = 0` stays true when lam_k changes:

```
L_xx dx_j/dlam_k + G_kj = 0,      L_xx = 2P/(U - x)^3 + 2Q/(x - L)^3,      G_kj = p_kj/(U - x)^2 - q_kj/(x - L)^2
```

G_kj is the slope of constraint k in x_j. So

```
d2W/dlam_i dlam_k = sum_j G_ij dx_j/dlam_k = - sum_j G_ij G_kj / L_xx       (over the free variables only)
```

A Newton step solves an m x m system, with m the number of constraints. That is 5 x 5 on the GE bracket, although there
are 390,000 densities. Multipliers must stay >= 0. One that is zero and has a negative slope stays where it is.

**The slack.** Allow `f_i~ <= y_i` at the price `c y_i + y_i^2/2`. The Lagrangian gains `c y_i + y_i^2/2 - lam_i y_i`, which is
smallest at `y_i = max(lam_i - c, 0)`. Below c nothing changes. Above c, W gains `-y_i^2/2` and its slope `-y_i`, so it bends
down, and lam_i stops a little above c instead of running off to infinity. The step then makes the violation as small as it can.

## 3. Checked steps (GCMMA)

**1.** Let every approximation f~ lie above f at the new design x', and let the old design x be feasible. x' solves
the approximate problem, and x is allowed in it, because f~(x) = f(x). So

```
f_i(x') <= f_i~(x') <= 0                     feasible
f_0(x') <= f_0~(x') <= f_0~(x) = f_0(x)      no heavier
```

**2.** The added part of the approximation, in one variable and without the factor raa/R, is

```
(U - x)^2/(U - x') + (x - L)^2/(x' - L)
```

minus its value at x' = x. With `a = U - x`, `b = x - L`, `e = x' - x`:

```
a^2/(a - e) + b^2/(b + e) - a - b
   = [ a^2 (b + e) + b^2 (a - e) - (a + b)(a - e)(b + e) ] / ((a - e)(b + e))
   = [ a^2 b + a^2 e + a b^2 - b^2 e - (a^2 b + a^2 e - a e^2 + a b^2 - b^2 e - b e^2) ] / (...)
   = (a + b) e^2 / ((a - e)(b + e))
   = (U - L)(x' - x)^2 / ((U - x')(x' - L))
```

It is zero at x' = x, and so is its slope, because e appears squared. Everywhere else it is positive. Times raa/R and
summed over the variables, that is `raa d`.

**3.** If the approximation fell short by `f(x') - f~(x') = short > 0`, it reaches the real value at x' once
`(raa_new - raa) d = short`, so `raa_new = raa + short/d`. The code takes 1.1 times that, and at most 10 times the old value.

**4.** From the small starting value, a limit that curves strongly needs several repeats at every step, to find the same
curvature again. Starting with all of it, raa could only ever grow. Where the limit is flat again, the steps would stay
short for nothing. A share below 1 lets it fall from step to step until the approximation is too optimistic once more. With
one half, that costs about one repeat per step. Measured in the test with the ellipsoid: 3.3 solves per step without memory,
2.3 with a tenth, 1.9 with a half, for the same path. On the coarse design of the suspension upright, 5.4 became 3.2.

## 4. A limit on a displacement

`g = L^T u` with `K(rho) u = F`. For any lam, `g = L^T u + lam^T (F - K u)`. Differentiate:

```
dg/drho_e = L^T du/drho_e - lam^T (dK/drho_e) u - lam^T K du/drho_e
          = (L - K lam)^T du/drho_e - lam^T (dK/drho_e) u              (K is symmetric)
```

Choose `K lam = L` and the unknown du/drho_e is gone. With `K = sum E(rho_e) K_e` the rest is

```
dg/drho_e = - E'(rho_e) lam_e^T K_e u_e
```

lam is the displacement field under a unit force spread over the region. An element matters if it is strained both by the real
load and by that unit force. For the compliance L = F, so lam = u, and the formula becomes `- E' u_e^T K_e u_e`.

## 5. Which rigid motions are still free

A small rigid motion is `u(x) = t + omega x x`, a combination `u = B v` of six columns. It costs no strain energy, so only the
supports can stop it. A held degree of freedom must have `u = 0`. So the motion is free exactly when all those rows of `B v`
are zero: `B_held v = 0`.

Let `B_held = Q R` with orthonormal columns in Q. Then `|B_held v| = |Q (R v)| = |R v|`, so the two matrices have the same null space
(and the same singular values). R is 6 x 6. The rows of V^T that belong to singular values of zero span the free motions.

The full decomposition of B_held also builds a 45,000 x 45,000 matrix: 45,000^2 numbers of 8 bytes are 16 GB.

## 6. Why linear tets are too stiff in a thin wall

The exact field `u = k x z`, `w = -k x^2/2` has the strains `eps_x = k z`, `eps_z = 0`, `gamma = du/dz + dw/dx = k x - k x = 0`.

Take the triangle (0, z0), (a, z0), (0, z0 + b). At its corners `u = 0, k a z0, 0` and `w = 0, -k a^2/2, 0`. Linear interpolation gives

```
eps_x = k z0        eps_z = 0        gamma = du/dz + dw/dx = 0 - k a/2
```

The other half of the cell has `eps_x = k (z0 + b)` and `gamma = +k a/2`. So every triangle reports the strain of its horizontal
edge, and a shear strain that does not exist.

**The energy** per volume, with E for the normal strain and G for the shear:

```
1/2 E k^2 <z_edge^2>  +  1/2 G k^2 a^2/4
```

Half of the triangles take z^2 from the lower side of their layer and half from the upper side. That is the trapezoidal rule for the mean
of z^2, whose error is b^2/6:

```
<z_edge^2> = t^2/12 + b^2/6 = t^2/12 (1 + 2/n^2)
```

The exact energy is `1/2 E k^2 t^2/12`. The ratio is

```
1 + 2/n^2 + 3 (G/E)(a/t)^2
```

**Why this is a bound, and why the solution is softer.** Under given end rotations the finite element solution is the field with the
least energy among all fields it can represent. The interpolated field is one of them, so the solution has at most its energy. It
moves its nodes a little to get rid of part of the false shear, so it has less.

**Why quadratic elements are exact here.** `x z` and `x^2` are quadratic polynomials, so the element contains the exact field, and
nothing has less energy than that. (With a Poisson's ratio the terms y^2, z^2 and y z are added, all quadratic as well.)

**What a node on the surface reads.** Two of the three triangles there have their horizontal edge on the surface and report `k t/2`. The third
reports the strain one layer deeper, `k (t/2 - t/n) = k t/2 (1 - 2/n)`. The mean is

```
k t/2 (2 + 1 - 2/n)/3 = k t/2 (1 - 2/(3n))
```

**GE's winner.** With n = 2.4/0.92 = 2.6 layers a surface node reads `1 - 2/(3 x 2.6) = 0.75` of the stress, if the curvature is right. That makes
865 MPa stand for 1,160 MPa. If the wall carries a given moment instead, its curvature is too small as well, by the factor of question 2:
`1 + 2/2.6^2 + 3 x 0.37/2.6^2 = 1.45`. Then 865 MPa stands for 1,690 MPa. A real wall lies in between, and whatever part of its stress is plain
tension is read correctly, which brings the answer down. The nested meshes end at 1,172 MPa at this spot. This is only an estimate for triangles in a row, but it
shows from the published numbers alone that 865 MPa cannot be the last word.

**What it does to the verifier.** The ball is held at the displacements of the whole part. If those bend too little by a third, the fine meshes in
the ball converge neatly to the stress of a wall that bends too little by a third.

## 7. A quadratic tet from the linear one

By the chain rule, and with `grad L_i` constant in the tet:

```
corner a:   N = L_a (2 L_a - 1)     grad N = (4 L_a - 1) grad L_a
edge ij:    N = 4 L_i L_j           grad N = 4 L_j grad L_i + 4 L_i grad L_j
```

So `grad N_a = sum_i c_ai(L) grad L_i`. B is linear in the gradients, so `B_a = sum_i c_ai B_i`, where B_i is the block of the linear tet. The stiffness is

```
K_ab = integral of B_a^T D B_b = sum_ij (1/V integral of c_ai c_bj) (V B_i^T D B_j) = sum_ij T_aibj K4_ij
```

T is the same for every tet. With `1/V integral L_i L_j = (1 + d_ij)/20` and `1/V integral L_i = 1/4`:

```
corner a, corner b:     (4 L_a - 1)(4 L_b - 1)  ->  16 (1 + d_ab)/20 - 1 - 1 + 1  =  0.6 if a = b,  else -0.2
corner a, edge ij:      (4 L_a - 1) 4 L_j  (goes with K4_ai)   ->  0.6 if a = j, else -0.2
                        (4 L_a - 1) 4 L_i  (goes with K4_aj)   ->  0.6 if a = i, else -0.2
edge ij, edge kl:       16 L_j L_l         (goes with K4_ik)   ->  1.6 if j = l, else 0.8        and so on for the other three
```

The code integrates T with the 4-point Gauss rule, which is exact for these products.

## 8. Multigrid on meshes that contain each other

**1. The chain.** Its stiffness rows are `EA/h (-1, 2, -1)` and the diagonal is `2 EA/h`. For `u_j = sin(j theta)`:

```
(D^-1 K u)_j = u_j - (u_j-1 + u_j+1)/2 = (1 - cos theta) u_j
```

so the eigenvalues run from about 0 (smooth, theta small) to 2 (from node to node, theta = pi). A damped Jacobi step multiplies each part of the
error by `1 - w (1 - cos theta)`. With w = 2/3 every part with theta > pi/2 shrinks to a third or less. A smooth part with theta near zero
keeps nearly all of its error. But theta < pi/2 means a wave of more than 4 elements, and the coarser mesh can represent that.

The code uses Chebyshev's polynomial instead of equal steps. Over the upper 5/6 of the spectrum, two steps leave at most
`1/T_2(7/5) = 1/2.92 = 0.34` of the error.

**2. The coarse matrix.** Take any displacement d on the coarse nodes. `P d` gives the new nodes the mean of their two ends. That is exactly the function
that is linear on each big tet, now described on the small ones. The same function has the same energy:

```
1/2 (P d)^T K_fine (P d) = 1/2 d^T K_coarse d       for every d
```

Both matrices are symmetric, so `P^T K_fine P = K_coarse`. (Once new nodes are moved onto a curved surface this is only nearly true. The
conjugate gradients around the cycle take care of the rest.)

**3. The best correction.** The error e satisfies `K e = r`. The energy of what is left after a correction P d is

```
1/2 (e - P d)^T K (e - P d) = 1/2 e^T K e - d^T P^T r + 1/2 d^T (P^T K P) d
```

It is smallest where `P^T K P d = P^T r`, which is the coarse problem.

**4. A bound for the largest eigenvalue.** The energy of one element is the squared length of a sum, `u_e^T K_e u_e = |sum_i A_i u_i|^2`, with one
term per node, and `|A_i u_i|^2 = u_i^T K_ii u_i`. A sum of n vectors is at most as long as n equal ones in the same direction:

```
|a_1 + ... + a_n|^2 <= n (|a_1|^2 + ... + |a_n|^2)      so      u^T K u <= n u^T D u
```

Adding up all elements keeps the inequality. So no eigenvalue of `D^-1 K` exceeds 4 for linear tets and 10 for quadratic ones. A completely flat
linear tet does reach 4: its four nodes pull at one and the same motion. Good meshes stay near 2.3 and 2.7.

**5. An eigenvalue that is too low.** The two steps multiply the part with eigenvalue x by `T_2((7/12 L - x)/(5/12 L)) / T_2(7/5)`, where L is the largest
eigenvalue the smoother believes in. For L = 2.75 and x = 3.33 that is 1.21. Before and after the coarse correction makes 1.21^2 = 1.47: the error in this
part grows by half in every cycle. To conjugate gradients the cycle must be a positive matrix, but here it acts like 1 - 1.47 = -0.47. Then `r^T z` turns
negative, and nothing in the method holds any more. The limit is reached at x = 7/6 L. That sign is what the code watches for. If it appears, the solver
starts again with the bound from 4.

**6. Two ways to use twelve products.** Keeping the last vector amplifies by `(3.33/2.70)^12 = 12`. In a mesh with a million unknowns, a random start has about
a thousandth of its length in the wanted direction, so after twelve steps there is still nothing to see. The best combination of all twelve is
Chebyshev's polynomial of degree 11, which stays below 1 between 0 and 2.70:

```
T_11(1 + 2 (3.33 - 2.70)/2.70) = cosh(11 arccosh 1.467) = 14,000
```

Same cost, a thousand times more.

## 9. How much energy a mesh misses

Both `a(u, v) = F . v` and `a(u_h, v) = F . v` hold for every v in the finite element space, so `a(u - u_h, v) = 0`. The error is orthogonal to
the space. Then

```
C - C_h = F . u - F . u_h = a(u, u) - a(u_h, u_h)
        = a(u - u_h, u - u_h) + 2 a(u - u_h, u_h)
        = a(u - u_h, u - u_h)                                 (the last term is zero)
```

This is never negative: a finite element model with given loads is always too stiff.

In terms of stress, `a(e, e)` is the integral of `ds . D^-1 ds`, where ds is the error of the stress. Zienkiewicz and Zhu replace the
unknown exact stress by the one averaged at the nodes. In a quadratic tet the stress is linear, `ds = sum_i L_i ds_i`, so

```
integral over one tet = V sum_ij (1 + d_ij)/20  ds_i . D^-1 ds_j
```

## 10. Closing a gap

Growing by r gives all points closer than r to the solid. Shrinking by r then removes every point closer than r to the outside of the grown
solid. So a point p of the gap stays empty exactly when some c outside the grown solid lies closer than r to it. That c is at least r away from the
solid. In other words, a ball of radius r around c is free of solid and covers p.

- A slot of width 2.1 r: such balls fit anywhere along it, and nothing changes except the inside corners.
- A slot of width 1.9 r: no ball fits, and it is filled.
- An inside corner: the ball rolls along both sides and cannot reach the corner. What stays filled is a fillet of radius r.

## 11. How thick is a wall?

**1.** The centre of the ball is r inward from both surfaces: `c = a - r n_a = b - r n_b`. So

```
b - a = r (n_b - n_a)     ->     r = |b - a| / |n_b - n_a|
```

Measured points never fit perfectly, so the code uses the least squares value `r = (b - a) . (n_b - n_a) / |n_b - n_a|^2`.

- Flat wall of thickness t: `n_b = -n_a`, `|b - a| = t`, so r = t/2.
- Round rod of radius R: `a = R n_a`, `b = R n_b`, so r = R for any two points.

**2.** The centre is `c = p - r n_p`. Its distance to the plane through q must be r:

```
(q - c) . n_q = r     ->     (q - p) . n_q + r n_p . n_q = r     ->     r = (q - p) . n_q / (1 - n_p . n_q)
```

**Straight through is not enough.** Next to a sharp edge the way straight through the material is as short as you like, although nothing there is a
wall. The ball does not have this problem: around a square edge the two normals are 90 degrees apart, and only faces that nearly face each other count.

## 12. How wide is a gap?

Put the point at the origin and the centres of the two tips at `(0, +-A)` with `A = R + g/2`. A ball centred at (s, 0) can have the radius
`sqrt(s^2 + A^2) - R` before it touches the tips. It covers the origin if this is at least s:

```
s^2 + A^2 >= (R + s)^2     ->     s <= (A^2 - R^2)/(2R) = g/2 + g^2/(8R)
```

The radius grows with s, so the largest s is the best one, and there the radius equals s. The width is `2 s = g + g^2/(4R)`.

Blunt tips (R much larger than g) leave no way around: the width is the distance g. Between sharp tips (R small) the ball goes around them, and the gap is as
wide as the space beside it.

## 13. A normal at a node

Let n be the outward normal at the node, which is the origin. The centre of the sphere is at -R n. A point v on the sphere satisfies

```
|v + R n|^2 = R^2     ->     |v|^2 + 2 R n . v = 0     ->     n . v = -|v|^2/(2R)
```

Divide by |v|^2: the points `w = v/|v|^2` all satisfy `n . w = -1/(2R)`. They lie in one plane, and n is its normal.

Each term of the sum is `v_i x v_i+1 / (|v_i|^2 |v_i+1|^2) = w_i x w_i+1`. The sum of `w_i x w_i+1` around a closed polygon is twice its area vector,
wherever the origin is. The polygon lies in that plane, so its area vector is parallel to n.

## 14. Curved triangles

**1.** With the half angle alpha, `c = 2 R sin(alpha)`. The middle of the straight edge is `R (1 - cos(alpha))` too deep, about `R alpha^2/2 = c^2/(8R)`.

**2.** The ends are `P = R (-+sin alpha, cos alpha)` with the normals `n = P/R`. The control point beside the left end is a third of the edge vector
d, with its normal component removed:

```
d . n0 = -2 R sin^2(alpha)
c0 = P0 + 1/3 (d - (d . n0) n0),     height of c0 = R cos(alpha) + 2/3 R sin^2(alpha) cos(alpha)
```

The other one is its mirror image. The middle of a cubic Bezier curve is `(P0 + 3 c0 + 3 c1 + P1)/8`, so its height is

```
R cos(alpha) (1 + 1/2 sin^2(alpha))  =  R (1 - 3/8 alpha^4 + ...)
```

The terms with alpha^2 cancel: -1/2 from the cosine and +1/2 from the sine. What is left is `3/8 R alpha^4`, or with alpha about c/(2R), `3 c^4/(128 R^3)`.
Divided by `c^2/(8R)` that is `3/16 (c/R)^2`: 2% for c = R/3.

**3.** With `lambda = 1 - eps` the left side is `sin(pi + delta - eps (pi + delta))`, about `-(delta - eps pi)`. The right side is
`+lambda sin(delta)`, about `delta`. So `eps pi - delta = delta`, and `eps = 2 delta/pi`. A peak read at a distance that shrinks with the
element size h grows like `h^(-eps)`, so halving h multiplies it by `2^eps`. For 2 degrees (0.035) eps is 0.022, and that is 1.5% every time,
without an end. It looks harmless on two or three meshes. On five it has added 6%, and the extrapolation adds more on top. (Measured
on the engine mount: 316, 317, 323, 330, 336 MPa with kinks, 316, 317, 323, 326, 328 without them.)

**4.** The tangent plane of a patch at a point of the edge contains the direction of the edge, W, and the direction in which the patch
leaves it, `lam W + mu A`. Together they span the same plane as W and A as long as mu is not 0. Neither W nor A knows which of the two
patches is asking, so the plane is the same for both. At the two ends the patches are already fixed by their other edges. There
lam and mu are read off, and in between they may run in any way, for example straight.

## 15. Learning from the finished part

**1.** The right one is the fixed point `rho(k*) = k*`: what the optimizer was told is what the verifier finds. If r does not depend on the
design, `rho` is constant, and the ratio of round 1 is already the answer.

**2.** With `k_new = rho(k)` the error is `k_new - k* = a (k - k*)`: the factor is a. It converges for `|a| < 1`, slowly if a is near 1.

**3.** In logarithms `k_new = 2 rho(k) - k`, so the error becomes `(2a - 1)(k - k*)`. For a between 0 and 1 this always converges. It is better
than the plain rule when `|2a - 1| < a`, which means `a > 1/3`, and exact for a = 1/2. In general `k_new = k + w (rho(k) - k)` has the factor
`1 - w (1 - a)`: w = 1 is the plain rule, w = 2 is this one, and `w = 1/(1 - a)` would be exact.

**4.** For a = 0 the factor is -1. The error changes its sign and never gets smaller. But for a = 0 the plain correction of round 1 is already right,
so the corner does not miss again, and the rule is only used for corners that do.

**5.** Before its first correction the corner had k = 0, so there are two points of the line: `rho(0) = ln 1.20 = 0.182` and
`rho(0.182) = ln 1.26 = 0.231`. The slope is `a = (0.231 - 0.182)/0.182 = 0.27`. The fixed point is `0.182/(1 - 0.27) = 0.249`, or kappa = 1.28.
The plain rule gives 1.26, the double one `1.26^2/1.20 = 1.32`. Too much costs a little weight, too little costs another round.

**Think about.** In layout A the bad corner is corrected, so layout B looks lighter and wins. There the other corner is bad and gets its correction.
If the first one were dropped now, A would look lighter again, and the rounds would go to and fro forever. With both remembered, the optimizer
compares the two layouts with their true stresses.

## 16. Overhangs of a density field

**1.** With t = phi(x), `dt = phi' dx`, the integral becomes the integral of H'(t) from 0 to 1, which is H(1) - H(0) = 1. (If phi falls instead,
`|phi'|` takes care of the sign.) A flat layer of area A in 3D is A such lines side by side, so the volume integral is A.

**2.** With `f = chi H'(phi)`: H'(phi) = H'(t) is constant on a contour, so the volume integral is the integral over t of `H'(t) A(t)`, where A(t)
is the area with property chi on the contour phi = t. H' integrates to 1, so this is a mean of A(t) over the contours, with most of the weight
near t = 1/2. It is not exactly the area of the contour 1/2, but close to it as long as the contours next to it look alike.

**3.** phi grows into the material. At an underside the material is above, so grad phi points up. n is the normal of the surface and b that of
the plate, and the angle between two planes is the angle between their normals. A ceiling has n.b = 1 (0 degrees), a wall n.b = 0 (90 degrees). At a
top side the material is below, n.b < 0, and chi is 0 there.

**4.** `d|g|/dg = n` and `dc/dg = (b - c n)/|g|`. So `ds/dg = chi n + |g| chi' (b - c n)/|g| = chi n + chi' (b - c n)`. Check:
`g . ds/dg = |g| (chi + chi' (c - c)) = |g| chi = s`. The first term makes the surface smaller, the second one turns it. At g = 0 the function has a
kink like |g| itself, so the code uses `sqrt(|g|^2 + small^2)`.

**5.** The surface of a slice of a ball depends only on its height h: 2 pi R h. The part that lies flatter than 45 degrees and faces down has
`h = R (1 - cos 45)`, so its share is `(1 - cos 45)/2 = 14.6%`, whichever way the ball lies.

**Think about.** The sides of the teeth are steep, so the integral hardly sees them; only their round tips count a little. A printer has to start
every tooth on nothing. Raise a plane from the plate and look at the solid below it: each piece is born at a lowest point and ends where it grows
together with an older piece. A piece that is born above the plate is a start in mid-air. How long it stays alone says whether it is a tooth or just a
rough triangle. (In topology this is called persistence.)

## 17. More material, but where?

**1.** Tension: `sigma = F/A`, so A^(-1). Bending: with every length times q, A grows with q^2, c with q and I with q^4. So `sigma = M c/I` goes with
`q/q^4 = q^(-3)`, and with `q = A^(1/2)` that is A^(-3/2).

**2.** For a wall of width b and thickness t, `sigma = 6 M/(b t^2)` and `A = b t` with b fixed. So the stress goes with A^(-2).

**3.** A thin layer of thickness d on a surface of area S has the volume S d (curvature only matters in the next order, d^2). So V grows by the share `S d/V`.
A wall grows from t to t + 2d, by the share `2d/t`. That is more than `S d/V` when `t < 2V/S`. For a part that is one flat wall both sides are equal,
because then `V/S = t/2`.

**4.** A round hole has a = r, so 3. With 1.5 r: `1 + 2/sqrt(1.5) = 2.63`, which is 12% less. For a much larger than r the 1 does not matter, and the peak goes with
`1/sqrt(r)`: `1/sqrt(1.5) = 0.82`, 18% less.

**5.** `dK/dr = -sqrt(a) r^(-3/2)`, and the exponent is `(dK/dr) r/K = -sqrt(a/r)/K`. With `x = sqrt(a/r)` an exponent of -n means `x/(1 + 2x) = n`, so `x = n/(1 - 2n)`. For 0.2 that is
`x = 1/3`, `a = r/9`. For 0.4 it is `x = 2`, `a = 4r`. No notch in this family has an exponent beyond -0.5.

**6.** The stress has to fall by the factor 1/need. With `sigma ~ r^(-n)` the radius has to grow by `need^(1/n)`, so 5 means n = 0.2. That is the weakest effect that was measured, so
it is careful: most places get more radius than they need. At a place it costs almost nothing. A radius that is too small costs another round.

**7.** The circle is `u^2 + (w - R)^2 = R^2`. Multiplied out: `u^2 + w^2 = 2 R w`. The left side is s^2.

**8.** The square of side R minus a quarter of the circle: `(1 - pi/4) R^2 = 0.215 R^2`. From 2.5 to 4 mm that is `0.215 (16 - 6.25) = 2.1 mm^2`. 300 mm of it are 630 mm^3 or 1.7 g.
At five hot places it is a few cm, so a tenth of that.

**9.** The ball touches the rim. Its lowest point lies `R - sqrt(R^2 - a^2)` below the rim, about `a^2/(2R)`. Balls come from both sides, so the hole is closed if twice that is less than t. At the limit
`R - sqrt(R^2 - a^2) = t/2` gives `R = (a^2 + t^2/4)/t`, 1.73 mm for a = 1.35 and t = 1.3. The plug has no thickness then. A ball of 5.4 mm radius reaches 0.17 mm deep from each side, and the plug
is 0.96 mm thick. (After that the part maker brings it up to the smallest wall.)

**Think about.** `-ln(0.92)/ln(1.03) = 2.8`, `-ln(0.84)/ln(1.06) = 3.0` and `-ln(0.955)/ln(1.035) = 1.3`. The peak sits in a thin member that gains more than the average
(3) and is bent (2), so an exponent of 2 or more is no surprise. But making the same part twice, with slightly different triangles, already moves the verified peak
by 2 to 3%. With 3% more material that is an error of about 1 in the exponent, so three tries cannot settle it.

The corner of the upright: `(1 + 2 sqrt(x/1.6))/(1 + 2 sqrt(x)) = 114/134` gives `x = a/r = 1.5`, so it acts like a notch 3.8 mm deep. The peak of the whole part fell less, because it moved: with
114 MPa in this corner, another place with 124 MPa was the hottest one.

The hollow of 9.4 mm is much wider than the wall is thick. The stress lines hardly have to turn, so there is no notch to soften: K is about 1 already. What is left is the average stress of
the wall, and that only falls with its thickness.

## 18. Ball joints

**1.** `L = u.K u/2 - u.F - f.C u`. Its derivatives give `K u = F + C^T f` and `C u = 0`. The multipliers are the forces with which the joints push the part,
spread over their surfaces the way c spreads a unit force.

**2.** The rigid motions R: three slides and three small rotations. They strain nothing, so K R = 0. K is symmetric, so everything it can produce is
perpendicular to its null space: `R^T (F + C^T f) = 0`. In words, loads and joint forces have to be in balance, three forces and three moments.

**3.** Multiply `K u = F + C^T f + P p` by R^T. The left side is zero and so is `R^T (F + C^T f)`, which leaves `R^T P p = 0`. `R^T P` is a square matrix with r rows, and
it is invertible because the r DOFs stop every motion (that is how they were picked). So p = 0.

**4.** `x + Z f` solves `K u = F + C^T f + P p`, and R a adds nothing to K u. What is left to fulfil is

```
C Z f + C R a = -C x        the joints hold
(C R)^T f     = -R^T F      balance, so p = 0
```

For the upright these are 6 + 6 = 12 equations. The price is six more right-hand sides per design, with the same factorization.

**5.** `(C R)^T f = -R^T F` is then a square system of six equations for six forces, and there is no stiffness in it. This is the statics you do by hand. With a
seventh force there are more unknowns than equations of balance, the first row is needed as well, and the stiffer path carries more.

**6.** `F2.u1 = (K u2 - C^T f2).u1 = u2.K u1 - f2.(C u1) = u2.K u1`, because C u1 = 0. Swap 1 and 2, and use that K is symmetric. So the map from F to u is a
symmetric matrix, and the adjoint solve is the same routine.

**Think about.** A rigidly held hole of 5 mm radius resists turning with a pair of forces a few millimetres apart. A ball joint does not, and a design that relies on it is
wrong. Second, a force that acts on the steering axis has no moment about it, so the link had nothing to carry: `-80 mm * f = 0`. That one is found with a pencil, and
`caldera check` now finds it too, because it knows the joint forces of the solid block, which by question 5 are those of every design.

## 19. A sharper projection without a jump

**1.** With `D = tanh(beta eta) + tanh(beta (1 - eta))`, `rho_b = (tanh(beta eta) + tanh(beta (rho_t - eta)))/D`, so

```
rho_t = eta + atanh(rho_b D - tanh(beta eta))/beta
```

**2.** At beta = 4, `rho_b = (0.964 - tanh 0.6)/1.928 = 0.221`. At beta = 8 it is `(0.9993 - tanh 1.2)/1.9987 = 0.083`. That is 2.7 times less material and
`2.67^3 = 19` times less stiffness. The rho that keeps both is `0.5 + atanh(0.221 * 1.9987 - 0.9993)/8 = 0.42`.

**3.** Where rho is the same over a few filter radii, filtering changes nothing, rho_t = rho, and the correction is exact. The half-dense regions that used to collapse are
of that kind. At a surface, rho is 0 on one side and 1 on the other. Both values map to themselves, so nothing is corrected there, and rho_t runs from 0 to 1
as before. It passes 1/2 at the same place, and 1/2 projects to 1/2 for every beta. So the surface stays where it is and only gets sharper.

## 20. One needle, 48,000 elements

**1.** `integral of ds/(theta s) = ln(L/s0)/theta`. With `theta = 1.5e-5/0.5 = 3e-5`, `1/theta` alone is 33,000. The logarithm is a small number (3 if the elements stop getting smaller at L/20), and not every
element is as small as the width allows. So tens of thousands is what one needle costs.

**2.** For M larger than N. The small ones have `(1e-4)^3 = 1e-12` of the volume of the others each. For M = N the quarter of the volume shifts by that share, which is nothing.

**3.** Merging two corners of the tube leaves the third corner of the ring joined to them by one edge. This edge has four triangles, two from each side of the ring. The surface touches itself there,
and it has no inside any more that a mesher could fill. The third common neighbour is this third corner.

## 21. Which places may be left out?

**1.** `(1 - 6/329)^30 = 0.58`. So the old rule was hardly better than a coin. (The 329 places are not a fair sample, but the order of magnitude is what counts.)

**2.** Everything below `0.92/1.11 = 83%` of the limit, or below `0.92/1.4 = 66%`. In the engine mount that is the difference between 9 places and about 80. Most of them take two or three small meshes each,
so the longer search costs minutes, and only a part that meets its limits gets it.

**3.** The highest number of a smaller set is never higher than that of the whole set. So with fewer load cases the worst v(c) stays the same or gets better, whatever v does. It would even hold if v itself made mistakes.

With one highest bound for all load cases, the answer for c depends on the others. Take a limit of 706 MPa. In load case a, one place has a bound of 668 MPa after two meshes, but its stress would keep rising on the third
and fourth. In load case b, another place has settled at 671. Together, 668 lies below 671, so the first place is dropped after two meshes, nothing rises, and the part passes. Without b the first place is the hottest one. The
search goes on, sees it rise, finds no bound, and the part fails. Fewer loads, a worse answer. These are the numbers of the bracket `ge_tilt5` (`test_fewer_load_cases_never_give_a_worse_verdict`).

**4.** If the elements do not see the cavity at all, the whole part reads the stress of the bar, S, and the truth is 2 S. The rule looks there as long as `1.4 S` is above the peak, so for every
peak up to 1.4 S. Between 1.4 S and 2 S it is missed. No factor is safe for a detail that the elements do not see. Its size is: where the surface has a radius smaller than about one element, the reading is not to be
trusted, whatever it says. In a part of this package no hollow is sharper than half of `min_gap`, unless the geometry file has one.

## 22. Heat through a surface

**1.** With `T = sum of N_j T_j` the term becomes

    integral of N_i h (T_inf - T) dA = h T_inf A/3 - sum over j of (h * integral of N_i N_j dA) T_j

The first part is known and stays on the right side, a third on each corner, like a flux of `h T_inf`. The second part contains the unknown T_j, so it moves to the left side and adds to K:

    h A/12 [[2, 1, 1], [1, 2, 1], [1, 1, 2]]

Its rows add up to `h A/3`. So with T = T_inf everywhere both sides are equal, and no heat flows. The rows of `B^T B k V` add up to zero instead: without this matrix and without a known temperature, any constant could be
added to T. One surface with convection is enough to hold the temperature.

**2.** Through the ring at radius r goes `Q' = -k 2 pi r dT/dr` per metre, so the metal has a drop of `Q' ln(b/a)/(2 pi k)`. At a wall `Q' = 2 pi r h (T_fluid - T_wall)`. The three resistances are

    inside    1/(2 pi 0.01 3000)   = 0.005305 m K/W
    metal     ln(2)/(2 pi 50)      = 0.002206
    outside   1/(2 pi 0.02 2000)   = 0.003979        together 0.011490

So `Q' = 80/0.011490 = 6962 W` per metre. The inner wall has `100 - 6962*0.005305 = 63.1 °C`, the outer one `20 + 6962*0.003979 = 47.7 °C`. Only 15 of the 80 degrees are in the metal: a metal that conducts better would
change little.

## 23. Stress from heat

**1.** The strains of a linear tet are constant, so B is, and D too. Only the temperature changes inside, and it stands there as a factor:

    f_th = B^T D [1, 1, 1, 0, 0, 0] alpha * integral of (T - T_ref) dV

Every shape function has the integral V/4, so that integral is `V ((T1 + T2 + T3 + T4)/4 - T_ref) = V dT`. The load is the same, and so is the displacement. Only the stress differs: `D [1, 1, 1, 0, 0, 0]` is
`E/(1 - 2 nu)` in the three normal directions, so with the linear T it would change inside the tet by `-E alpha (T - average)/(1 - 2 nu)`. But `B u` is constant there and cannot follow. The average is the stress in the middle
of the tet, and the rest gets smaller with the elements.

**2.** All three stresses are the same, and no direction may stretch: `0 = (sigma - 2 nu sigma)/E + alpha dT`, so `sigma = -E alpha dT/(1 - 2 nu)`. The bar is free at its sides, so its two other stresses are zero and
`0 = sigma/E + alpha dT`. In the block the walls at the sides press too, and that pushes along the bar as well. For 6061-T6 (nu = 0.33) the factor is 1/0.34 = 2.94: 4.78 MPa per degree instead of 1.63.

The von Mises stress of the block is zero, because it is pressed the same from all sides and does not change its shape. For the yielding of a metal that is right, but `check` does not show such a pressure. The bar has the full
`E alpha dT`, and 6061-T6 reaches its 276 MPa after 170 degrees.

## 24. A temperature that changes inside a tet

**1.** With `u_i = alpha ((g . x) x_i - g_i |x|^2/2)`:

    du_i/dx_j = alpha (g_j x_i + (g . x) delta_ij - g_i x_j)

The first and the last term change their sign when i and j are swapped, so they are a rotation and drop out of the strain. What is left is `eps_ij = alpha (g . x) delta_ij`, which is the thermal strain. So `sigma = D (eps - eps_th) = 0`
everywhere, and a free body with a linear temperature has no stress. The displacement is quadratic. A quadratic tet can follow it exactly on any mesh, a linear one cannot on any.

For g along the thickness, the middle surface moves by `-alpha |g| (x^2 + y^2)/2` in that direction: a bowl with the radius `1/(alpha |g|) = 1/(12e-6 * 10) = 8333 mm`. A block that something keeps flat does get stress.

**2.** `D eps_th = E alpha/(1 - 2 nu) (T - T_ref) [1, 1, 1, 0, 0, 0]`: the same push in all directions. The row of B^T for node a and direction i has `dN_a/dx_i` in the column of the normal strain i, and its other entries meet the zeros.
By the chain rule `dN_a/dx_i = sum over j of dN_a/dL_j dL_j/dx_i`, and dL_j/dx_i is constant in a tet. So only `dN_a/dL_j` times `L_k` has to be averaged:

    corner a:    M[a, a, k] = mean of (4 L_a - 1) L_k = 4/10 - 1/4 =  0.15 for k = a,  4/20 - 1/4 = -0.05 for the others
    edge ij:     M[a, i, k] = mean of 4 L_j L_k       = 0.4 for k = j, 0.2 for the others        (and the same with i and j swapped)

With the same temperature at all corners the numbers of a corner add up to `0.15 - 3 * 0.05 = 0`. A quadratic tet that is heated evenly gets no load at its corners at all. The midpoints of the edges carry everything.

**3.** `B u` is then right at every point, `alpha (T - T_ref)`, and the average leaves `-E alpha/(1 - 2 nu) (average - T)` too much in all three directions. In a tet whose corners are 100 degrees apart that is up to
`+-600 * 0.75 = 450 MPa` of pure pressure or pull with E = 200 GPa and nu = 0.3. The von Mises stress does not see it, because it is the same in all directions. So the displacement alone would not have been enough. In section 23 it was the
other way round: there the strain is constant, so the average is the best temperature that fits it.

## 25. Pressure and heat together

a) K u = F is linear, so the displacements of two loads add, and with them the strains and the stresses. The von Mises stress is a root of squares of the components. It is not linear, like the length of a vector: the lengths of two
vectors do not add either.

b) 60 and 20 MPa. Together (-40, 0, 0), so 40 MPa: less than the pressure alone, because the heat pulls where the pressure pushes. With (-20, 0, 0) it is (-80, 0, 0), so 80 MPa, the sum of both.

c) Take the mean stress away from each state: s = sigma - mean. Then the von Mises stress is sqrt(3/2) times the length of s, and the s of a sum is the sum of the s. For lengths |s1 + s2| <= |s1| + |s2|, which gives the claim. They are equal
only if both states point the same way, as in the second case of b).

d) What counts is stress divided by yield stress at the temperature of that place. 50 MPa at 250 °C, where 90 MPa are allowed, is 56%. 80 MPa at 150 °C, where it is 201 MPa, is only 40%.

## 26. The edge of a ball, and the slivers behind it

**1.** Mesh k reads `s_edge - g d_k`. All `d_k` go to 0, so it settles to the stress at the edge, which is finite. The steps are `g (d_0 - d_1)` and `g (d_1 - d_2)`. The second one is larger if `d_0 + d_2 < 2 d_1`. In units of h, `d_0` and
`u = 2 d_1` lie between 0 and 1, and `d_2` between 0 and 1/4. For a fixed `d_2` the chance of `d_0 + d_2 < u` is `(1 - d_2)^2/2`. The average over `d_2` is `4 (1 - (3/4)^3)/6 = 37/96 = 39%`. So at the edge of a ball the question
"is the last step the largest?" is hardly better than a coin. (Nested meshes keep their nodes, so there `d_k` never grows, but the order of magnitude stays.) A corner is different: there the reading itself goes to infinity.

**2.** To the hotter place outside. The smaller ball sits on the old edge and reads what comes behind it. If that settles, the first place was cleared by its neighbour. This happened: at a round cavity a place was given "at most 92.7 MPa" where the exact
stress is 100. A ball with its highest value inside has read everything around it, and every other value in it is lower.

**3.** `h^2/(8R)` in the middle of the face, and two thirds of that on average, call it e. Pulled: `e/t`. Bent: `3e/t`, because the stiffness goes with `t^3`. Pulled, the strain of the cut is too small by `e/t`, and so is the stress. Bent, the curvature is too small by
`3e/t`. The stress of the ball is `E t/2` times that curvature, with the right t, so it is too low by `3e/t` as well.

**4.** (energy in the sliver) / (energy in the wall). Pulled, both have the same energy density, which gives `e/t`. Bent, the energy density at the surface is three times its average over the thickness, because the average of `y^2` is `t^2/12` and at the surface it is
`t^2/4`. That gives `3e/t`. All this holds if the wall has to carry a given force or moment. In a thick part the material around the hollow is hardly changed by the sliver and keeps the cut where it is, so less is missing. Measured: bent necks of 2 to 3 elements miss 0.4 to
1.0% (the fraction says 0.6 to 0.75%, and the error of the stiffness is added anyway), grooves in thick blocks 0 to 0.2% (the fraction says 0.2 to 0.3%).

**5.** With given displacements at the cut and no other load, the solution is the one with the least energy among all fields that a mesh can describe. Every finer mesh contains the one before, so it can only find less (the better surface makes no difference to this, as long as it takes
steel away). The energy is half of force times displacement, and the displacement is given, so the force through the ball goes down by the same share: `F_1/F_k = E_1/E_k`. But the wall has to carry the force of the whole part, not the smaller one. So everything in the ball has to grow by `E_1/E_k`, and
the stress that it reads is too low by `E_1/E_k - 1`. For a wall in bending read moment and rotation instead of force and displacement. The energy on the finest mesh is still a little too high itself, so the verifier multiplies the share by 1.25. Measured in the arm of a block: 97.7 MPa without it, 100.6 with it, 99.7 exact.

## 27. Where the stress has no end

**1.** The readings are `c h^-a (1, 2^a, 4^a)`, and the steps `c h^-a (2^a - 1)` and `2^a` times that. So each step is larger than the one before, by `2^a`, between 1 and 1.41. At a smooth place the error `e h^q` gives steps with the ratio `2^-q`: 1/2 for q = 1 and 1/4 for q = 2. The border has to lie
between 0.5 and 1. 0.71 is `2^-0.5`, the rate p = 0.5, and 0.87 is `2^-0.2`. What is missing is `d (r + r^2 + ...) = d r/(1 - r)`. The band is `3.02 d`, so it is too small as soon as `r/(1 - r) > 3.02`, from r = 0.75 on. So between 0.71 and 0.87 the verifier takes
`1.25 d r/(1 - r)` instead, which is the same formula with the rate that was read. Closer to 1 a small error in r changes the result without limit, and there it gives no bound.

**2.** `2^(3/2) = 2.83`.

**3.** `w = 213 degrees = 3.718`. At p = 0.734: `sin(2.729) = 0.401` and `-0.734 sin(3.718) = 0.400`. So a = 0.266, and at 0.01 mm the stress is `100 * 100^0.266 = 340 MPa`. The verifier had said "at most 215".

**4.** The wall and the axis enclose 59 degrees, so it rises by 31 degrees around the point. A chord of length h in a circle of radius R rises by `asin(h/(2R))` against the tangent. That is 18 degrees at `R = h/(2 sin 18) = 1.6 h`. But every neighbour has to lie that high, so
the nearest one decides, at about 0.7 h, and that gives `R = 1.1 h`. A cavity with a radius of one element is not resolved by the mesh anyway. A round groove never counts as a pit, because along the groove its surface does not rise at all.

## 28. Heat in the gradient

**1.** `rho^3 = 1/8`. `T = Q/(rho^3 k0) = 2`. `F_th = rho^3 A0 T = 0.75` and `K = rho^3 K0 + S = 2`, so `u = 1.75/2 = 0.875` and `s = 7 - 6 = 1`. `lam = K0/K = 4`. `A^T lam = rho^3 A0 lam = 1.5`, so `mu = (-A0 + 1.5)/(rho^3 k0) = -3`.
With `p rho^2 = 0.75` the slope is `0.75 (lam A0 T - lam K0 u - mu k0 T) = 0.75 (24 - 28 + 24) = 15`. Without the spring K = 1, and then u = 1.75, s = 8, lam = 8, mu = 0 and the slope is -48. The first and the third term are both 18, so a code that leaves out one of them gives the same wrong -3, whichever it is.
The check is short: `s(rho) = 14/(8 rho^3 + 1) - 3/(4 rho^3)`, and its derivative at 1/2 is `-21 + 36 = 15`.

**2.** `D eps_th` is the same number in x, y and z, and no shear. The von Mises stress contains only differences of normal stresses, so it does not see it. Heat reaches it through u alone. For the largest principal stress it would be different.

**3.** `K lam = F`, so lam is the displacement under the forces alone. It is u only in a cold case. Yes: a bar that is pushed from both ends and grows more than it is pressed together moves against its forces, and F.u < 0. So the objective is scaled with the compliance of the forces alone, which is never zero.

**4.** The free rows are `(K_T T)_f = Q_f` with the whole T. Their derivative by rho_e is `K_ff dT_f/drho_e + (dK_T/drho_e T)_f = 0`, and the second part contains the given temperatures already. Multiplied by mu, which is zero at the given nodes, it is `k'(rho_e) mu_e.k_e0 T_e`, with all four corners in T_e.

**5.** The highest temperature with the force only, because forces do not warm a part here. And the compliance with heat only, because it is the work of the forces, and there are none.

## 29. The coolest part

**1.** `2 Q.v - v.K v` is largest at `v = T`, where it is `Q.T`. If an element conducts less, `v.K v` gets smaller for every v, or stays. So the expression grows for every v, and so does its maximum.

**2.** `Q.T/sum(Q)`, the average where the heat comes in, each place counted with its heat. For any design it is at least as high as for the solid part, and the hottest place is at least as hot as an average. All Q must be positive for that.

**3.** Before: `T2 = 1`, `T1 = 2`, `T3 = 1.5`. After: `3 T2 - T1 - T3 = 0`, `T1 = T2 + 1` and `2 T3 - T2 = 1.5`, so `T2 = 1.167`, `T3 = 1.333` and `T1 = 2.167`. The hottest node got hotter, although something conducts more: the heat of node 3 now also goes through node 2.
`Q.T` went from 4.25 to 4.17. So a solid part that is a little too hot is no proof, and there the code only warns.

## 30. Two meshes and a grey edge

**1.** `a = v + c h^p` and `b = v + c h^p/2^p`. So `a - b = c h^p (1 - 1/2^p)`, and `b - v = (a - b)/(2^p - 1)`.

**2.** What is left is `|b - a|/(2^p - 1)`. One more step is enough if `2^p - 1 >= 1`, so for `p >= 1`: every mesh has to halve the error at least.
For p = 2 a third of the step is left, and the bound is two thirds of a step too high. For p = 1/2 there are 2.41 steps left, and 1.41 of them are missing. At a sharp inside corner p is negative (section 27): every mesh adds more than the one before, and no number of steps is enough. That is why such a place gets no bound.

**3.** None. The errors are -0.6 and +1.3 MPa: they change their sign and grow. The two meshes are not the same shape. The first one has flat triangles between its nodes, the second one has its new nodes on the smooth surface. The bound, 218.1 MPa, lies above the exact value all the same, but two readings cannot show that it always does. So the part is checked and not verified.

**4.** Let the mass be 1 and the conductivity 1.
(a) Solid area `1 - g`, grey area `g/rho`, which conducts `rho^3 g/rho = rho^2 g`. Together `1 - g (1 - rho^2) = 0.88`, so the bar gets 1/0.88 = 1.14 times as warm.
(b) The solid piece has the length `1 - g` and the grey one `g/rho`, both with the area 1. Their resistances add up to `1 - g + g/rho^4 = 0.84 + 2.56 = 3.4`. The solid bar has the length `1 - g + g/rho = 1.16` and the area 1/1.16, so it resists 1.16^2 = 1.35. The bar with the slice gets 2.5 times as warm.
The bracket has 40/30 = 1.33. That is closer to (a): most of its grey elements lie along the sides of its members, but some of its thin places are grey all the way through.

**5.** In polar coordinates the heat equation is `T'' + T'/r + (d^2T/d angle^2)/r^2 = 0`. For `r^a sin(a angle)` the three terms are `a(a - 1)`, `a` and `-a^2` times `r^(a-2) sin(a angle)`, and they add up to 0 for every a. T is 0 at the angle 0. No heat crosses the surface at w if `cos(a w) = 0`, so `a w` is 90 degrees, or 270, 450 and so on. The smallest is `a = 90/w`: 1, 1/2 and 1/3.
The flux goes with `r^(a-1)`. It is infinite at the edge for a < 1, so everywhere but at an outside edge of 90 degrees or less.
With p = a in question 2, `1/(2^a - 1)` steps are left: 1, 2.41 and 3.85. Why that matters: a heated steel plate with a cooled strip gets 71.25 °C (very fine mesh in the plane). `b + |b - a|` said at most 70.96 °C with elements of 4 and 2 mm. With 2.41 steps it says 76.3 °C.
Farther away from the edge the error goes with h^(2a), if the mesh is fine enough. Real meshes lie between the two: the boss of the tests (a = 1/3) has p = 0.47, 0.61 and 0.69 with elements of 4, 2 and 1 mm. Counting with a is on the safe side, and it has to be: with 2a the bound on the mesh of 2 mm would be 76.7 °C, and finer meshes reach 77.75 °C.
If the second surface is held too, at T1, then `T = T1 angle/w`. That is r^0, so a = 0, and `1/(2^0 - 1)` steps are infinitely many: the temperature jumps, and no mesh is fine enough. The check says "no bound" there. A fluid that heats hard does nearly the same.

**6.** For `T = r^a f` the part with r gives `(a(a - 1) + 2a) r^(a-2) f = a(a + 1) r^(a-2) f`, and the part with the direction gives `r^(a-2)` times the Laplace operator of f on the sphere. Both add up to 0, so f is an eigenfunction with the eigenvalue `a(a + 1)`. It is zero on the cold faces, and nothing flows through the insulated ones.
The corner of a block: z is zero on the cold face and does not change along x or y, so no heat crosses the other two faces. a is 1, 2 and 3, and the eigenvalues are 2, 6 and 12.
The corner of the pad: `a = -1/2 + sqrt(1/4 + 0.3845) = 0.297`. Morrison and Lewis found this number in 1976 for the electric charge at the corner of a square plate, which is the same problem. `1/(2^0.297 - 1) = 4.38` steps are left.
On graded meshes every step at such a corner is 0.80 times the one before, down to elements of 0.0125 mm, and 2^-0.297 is 0.81. The stress ends at about 186 MPa. With 2.41 steps the check said at most 178 and 177 MPa on two different meshes. They agreed with each other, and both were wrong. With 4.38 steps it says 230 and 216 MPa.

## 31. More digits than a double has

**1.** One rounding of 39 N is `39 x 1.1e-16 = 4.3e-15 N`. 86,000 independent ones have the length `4.3e-15 x sqrt(86,000) = 1.3e-12 N`. That is `1.3e-12/0.045 = 2.8e-11` of the load. The solver got stuck at 4.1e-11.

**2.** `sqrt(8) x 1/(1/2) = 5.7`. The next mesh has 1.6e-10, so it already misses 1e-10. The solver got stuck at 2.3e-10 there.

**3.** Both heads are whole numbers of steps, with at most 26 digits each. Their product is a whole number with at most 52 digits, and a double holds 53.

**4.** Count K in steps of `2^-26` of the largest row sum R, and x in steps of `2^-26` of its largest number X. Then the numbers |K_ij| of one row add up to at most 2^26 steps (rounding adds at most half a step for each of them), and every |x_j| is at most 2^26 steps. So every sum on the way, in any order, is a whole number below about 2^52. If the digits were counted from the largest K_ij alone, a row with many large numbers could pass 2^53.

**5.** What is rounded is the tail of K times x, about `2^-26` of K x, and K times the small rest of x. The errors are smaller by about 2^26, or 7e7. Then the limit is no longer the digits but how often the solver goes: after two goes 6e-12 is left on the mesh that was stuck at 2.3e-10.

## 32. Leaving out a cooled surface

**1.** Inside `div(k grad w) = 0`. With n pointing outwards, convection says `-k dT/dn = h (T - T_f)`. On the other surfaces both temperatures obey it, so `-k dw/dn = h w`. Where nothing touches the part `dw/dn = 0`. On S `dT'/dn = 0`, so `k dw/dn = -k dT/dn = h (T - T_f)`.

**2.** A solution of 1 has its smallest value on the surface, and there `dw/dn <= 0`. More exactly, `dw/dn < 0`, or w is constant. If that place lies on a surface with convection, `w = -(k/h) dw/dn >= 0`. It cannot lie on an insulated surface, where the slope is zero, and not on S, where the slope is `h (T - T_f)/k >= 0`.
If w is constant, `h w = 0` on the other surfaces, so w = 0. So w >= 0 everywhere. The proof is for the exact temperatures. Linear tets with bad angles can miss it a little, so the study also counts the nodes that got cooler. There are none.

**3.** If S has a place that is colder than its own oil. Then the oil heats the part there, and without it that place may get cooler. The pin bores with their 90 °C could do that to a part of S near them. In the solid piston the coldest place of S has 120 °C and in the 505.5 g one 110.6 °C, both above the 110 °C of the oil.
For another shape it has to be looked at again.

**4.** The difference across the wall is `q t/k = 0.3 x 5/0.1573 = 9.5 °C`. The wall is held flat, so half of the difference is held back on each side, in both directions: `E alpha dT/(2 (1 - nu)) = 74,900 x 22.8e-6 x 9.54/(2 x 0.67) = 12.2 MPa`, tension on the cooler side. Without the oil no heat crosses the wall any more. The difference is gone, and so is this stress.

**5.** Both bars get the same length. The forces add up to zero, so the stresses are `-E alpha (T1 - T2)/2` and `+E alpha (T1 - T2)/2`. If the cooling is taken from the hotter bar, T1 - T2 grows and with it the stress. If it is taken from the cooler one, the difference shrinks and the stress too.
So every place gets warmer, but the stress comes from differences, and they may go either way. For the temperature the simplification is safe, for the stress it has to be calculated both ways.

## 33. Where a pressure ends

**1.** At the inner wall. With `p a^2/(b^2 - a^2) = 20 MPa` the stresses there are -60 (radial), `20 (1 + 4) = 100` (around) and `2 nu 20 = 12` (along). Von Mises: `sqrt((160^2 + 88^2 + 72^2)/2) = 138.8 MPa`. The check reads 138.6 and 139.9 MPa on its two meshes and compares 141.2 with the limit. Before, the first place it read was 1.7 mm deeper.

**2.** Second derivatives of `r^2 f` do not depend on r, so the stress is the same all the way to the edge: it does not rise. At 0: `2 f = -p` and `f' = 0`, so `a + c = -p/2` and `b + 2d = 0`. At w: `f = 0` and `f' = 0`.

**3.** `f'(90) = b - 2d = 0`, so b = d = 0. `f(90) = a - c = 0`, so a = c = -p/4. Then `s_angle = -p cos^2`, `s_r = -p sin^2` and the shear is `-(p/2) sin(2 angle)`: that is the pressure p in one direction, everywhere. With the thickness held the third stress is `-nu p`, and von Mises is `p sqrt(1 - nu + nu^2) = 8.89 MPa`. The test reads 8.888 on every mesh.

**4.** `f'(180) = b + 2d = 0` is the same equation as at 0, so one number stays free: c, a uniform stress along the surface that comes from the rest of the part. `f(180) = a + 180 b + c = 0` gives `b = p/(2 pi)` (angle in radians) and `d = -p/(4 pi)`.
At 90 degrees the shear is `-f' = -(b - 2d) = -p/pi`. Along the loaded side `s_angle` is -p and along the free side 0, and r does not matter. So all values between them meet in one point. A finer mesh gives the node there the same average again: the test reads 8.58, 8.48 and 8.44 MPa beside it.

**5.** The four equations have the determinant `8 sin w (sin w - w cos w)`. It is zero at 180 degrees, where the pressure happens to fit, and at `tan w = w`, 257.5 degrees. There a term with `r^2 ln r` is needed, and the stress grows with ln r. But for every w above 180 degrees the corner has an infinite stress anyway, with or without a pressure (section 27).
The check finds sharp inside corners by their fold, reads them by themselves, and gives them no bound if they rise.

## 34. Filling a flat pit

**1.** Round hollow: `1/R + 1/R = 2/R`, the same everywhere, also at the bottom. Cone: `0 + tan a/r`, without end at r = 0. So the change of H between neighbours is zero in the hollow and large at the point.

**2.** The ball has the slope a at the distance `R sin a` from its axis, so `R = c/sin a = 2.34/0.2588 = 9.0 mm`. There the cone is `c tan a` high, and the bottom of the ball lies `R (1 - cos a)` lower: `R (sin a tan a - 1 + cos a) = R (1/cos a - 1) = 9.0 x 0.0353 = 0.32 mm`.
The pit of 15 degrees in `ge_tilt5` got 0.18 mm. It is no cone on a flat face, and up to 2.5 degrees may be left.

**3.** The second one. For the first, integration by parts leaves the term `H dv/dn` at the edge. It has to vanish for every slope `dv/dn`, so H = 0 there: the hollow gets flattened from the edge inward. For the second one the free slope demands `dH/dn = 0`, and a round hollow has that. Its `|grad H|^2` is zero
as well, so it is already the best surface. (The first method was tried on `ge_tilt5` and made new points at the border of what it moved.)

**4.** If `n_i . N > 0` at all three corners: then every point of the triangle moves by a mix of the three ways, each with a part along +N. So a node may only move if all its triangles look less than 90 degrees away from its direction (the code takes 60). Nodes at sharp outside edges fail that. Nodes of drawn faces stay for another reason: something has to fit there.

**5.** To first order by `(u_j n_j . n_v - u_v)/r_j`. The cone is a fixed weighted mean of these sines, so "no cone above 1.25 degrees" becomes one linear condition per node. Linear conditions, a sum of squares and bounds on u: such a problem has no second-best minimum to get stuck in.

## 35. The loads of a piston and of an upright

1. The pin is at `s = r cos t + L cos phi` above the crank, with `sin phi = r sin t/L`. With the root replaced by its first two terms, `s = r cos t + L - r^2 sin^2 t/(2L)`. Two derivatives at a steady w: `a = -r w^2 (cos t + (r/L) cos 2t)`.
2. Down (a < 0) around the top, up around the bottom. With r/L = 0.321 the sign turns at t = 74 degrees (`cos t + 0.321 cos 2t = 0`). Up is positive: the gas pushes down, the rod pushes up, so `F_rod cos phi - F_gas = m a`, and `F_rod cos phi = F_gas + m a`. For a < 0 that is `F_gas - m |a|`. For a > 0 it is `F_gas + m |a|`: the formula with the minus sign must not be used there.
3. Moments about the inner wheels: the load that moves to the outside is `m a h/t` for the whole car. The factor f gives the front axle its share of the weight and the same share of that transfer. In a real car the springs and bars decide this share, so it is an assumption.
4. Open. It is Dexter's to derive. The numbers in the problem file are an extension and are marked so.

## 36. A part that is accelerated

**1.** Every slice carries what is below it: `s(z) = d a z`. At the top `2700 x 12057 x 0.200 = 6.51e6 Pa = 6.51 MPa`. For 145 MPa the bar would be `145e6/(2700 x 12057) = 4.45 m` long. So a small part feels its own acceleration little. What counts in a piston is the pin, through which all of the mass pulls.

**2.** Linear: 1/4 each. Quadratic corner: `2 x 1/10 - 1/4 = -1/20`. Edge: `4 x 1/20 = 1/5`. Sum: `-4/20 + 6/5 = 1`.

**3.** The shares are no forces that somebody could measure, they are the work of the load for the movement of one node alone. A corner function is negative in most of the tet, so its movement alone lifts more mass the wrong way. Together the ten do exactly the right work for every movement that the tet knows.

**4.** `g m/s^2 = 0.001 kg m/s^2 = 0.001 N`, so divide by 1000.

**5. and 6. are open on purpose.** They wait for Dexter's own derivation, like the coupled heat gradient did. The optimizer refuses the load until then.
