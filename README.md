# CALDERA: from FEA to generative design

You give CALDERA a text file: the space a part may use, where it is held, the loads and the material. It gives back a light part as a closed solid, and a report on its highest stress. The finite elements, the optimizer and the checks are written in Python, on math derived by hand first.

![Engine mount: the part inside its design space, and its highest stress in any load case](images/caldera_engine_mount.png)

*Engine mount: a block of 744 g becomes a part of 97.7 g. Right: its stress.*

## Main results

**Calculated, not tested.** Nothing has been printed or loaded yet.

| Part | Mass | Highest stress, at most (limit) | Verdict |
|:---|:---:|:---:|:---|
| Engine mount | 97.7 g | 271.9 MPa (300) | passes |
| [GE bracket](#two-sound-parts), contest version | 284.5 g, 17% less than GE's winner | 650.6 MPa (706) | passes if the bolts hold the hole walls and the rings around them. Walls only: misses by 5% near the bolts |
| [GE bracket for real loads](#brackets-for-pulls-that-are-not-quite-straight), `ge_tilt5` | 297.9 g, 13% less than the winner | 679.2 MPa (706) | passes, also with its loads tilted by up to 6°. The filled version for printing is [not shown to pass](break-testing/PRINT_TEST_2026-12-30.md) |
| GE bracket for a side force, `ge_side5` | 296.9 g | **711.3 MPa** (706) | **misses by 0.7%**, and stays a miss |
| [GT3 upright](docs/GT3_UPRIGHT.md), designed for a tire grip of 1.5 (estimate), surface to be shot peened | 2547 g | 149.1 (160) | passes for grip 1.5 only. Misses with 1.7: 174.7 MPa. For grip 1.8 see the next row |
| [GT3 upright](docs/GT3_UPRIGHT_GRIP18.md), designed for a tire grip of 1.8 (estimate), surface to be shot peened | 2642 g | 156.7 (160) | passes |
| Suspension upright | 428.4 g | no bound at one sharp corner (120) | **does not pass** |
| [Small bracket](HEAT_REPORT.md) for force and heat | 40.4 g | 127.3 MPa (140), 46.7 °C (50) | meets its limits. Checked on two meshes, not verified |

## What it cannot do yet

- No fatigue, contact, bolt preload, buckling or plastic flow. Everything is linear and static.
- The verifier does not know heat. Heated parts are checked on two meshes, not verified.
- [It misses some sharp inside corners](#what-the-verifier-does-not-see). So round every inside corner in the drawing.

## Try it

```bash
pip install -e .                              # Python 3.11 or newer
caldera check examples/engine_mount.yaml      # is the file complete, is the job possible? Seconds
caldera run   examples/engine_mount.yaml      # results/engine_mount/report.html and part.stl. 38 minutes on a laptop
```

**More:** [how the package works](#the-caldera-package-from-a-problem-file-to-a-checked-part) · [write your own problem file](examples/README.md) · [why this project exists](#motivation) · [the ten phases behind it](#roadmap) · [what is open](STATUS.md)

---

## The `caldera` package: from a problem file to a checked part

The phases below are research scripts, each written for one part. The `caldera/` package turns them into one tool. A text file describes the job: the space the part may use, where it is held, the loads, the material and the goal. One command returns the finished part as a closed solid, and a report whose peak stress was checked on finer and finer meshes.

```bash
pip install -e .                                 # Python 3.11 or newer
caldera check   examples/engine_mount.yaml       # complete? possible at all? (seconds)
caldera preview examples/engine_mount.yaml       # a coarse design in a minute or two, not verified
caldera run     examples/engine_mount.yaml       # the real thing: results/engine_mount/report.html, part.stl
caldera run     problem.yaml --frames            # the same part, and every step of the optimizer on disk, for a film (films/README.md)
caldera verify  part.stl problem.yaml            # judge a part that was made elsewhere
caldera new     "rear bracket"                   # a blank problem file with the questions of docs/INTAKE.md
caldera report  results/part                     # the result on two sheets, for the customer
caldera fill    part.stl problem.yaml            # before printing: fill its flat pits, then verify it again
caldera run     problem.yaml --design rho.npy    # make a verified part from a density that exists already
```

The picture at the top of this page shows the first example.

*The first example, made with the third command. A CAD block of 744 g becomes a mount of **97.7 g** (7075-T6, three load cases of 18 to 30 kN, limit 300 MPa, designed with a margin of 5%). Verified peak stress: at most **271.9 MPa**. Thinnest wall 1.65 mm (1.5 asked), no gap below 9 mm (3 asked), closed, in one piece, with the 5 holes of the CAD file and no others. Three rounds, 38 minutes on a laptop that did other jobs at the same time. Grey: closer than 4 mm to a bolt or the pin, where stress is not read.*

<img src="images/caldera_upright.png" width="650" alt="Suspension upright: the part inside its design space, and its highest stress in any load case">

*The second example, `examples/upright.yaml`: a suspension upright with placeholder loads (printed AlSi10Mg; cornering, braking and a kerb). It hangs on three ball joints that can turn, as in a car. A block of 2.5 kg becomes a part of **428 g**. The hub moves 0.08 of 0.15 mm, and the thinnest wall is 3.24 mm (3 asked). Four rounds, 116 minutes, also next to other jobs.*

> **This upright does not pass any more.** This page used to say "at most 114 of 120 MPa". On 25 December 2026 the verifier was improved, and it judged every finished part again. The third version, from 27 December, says the same: at one sharp inside corner of the upright, near (9, −21, −45), the stress in cornering keeps rising with every finer mesh: 52, 64, 79, 99 MPa. A stress that does not settle has no upper bound. So it is not shown that the part stays below 120 MPa, although the highest stress computed anywhere in it is 111 MPa. The part is not repaired: its loads are placeholders, and my own upright design will replace it.

The peak stresses here and in [Two sound parts](#two-sound-parts) are from 28 to 30 December 2026, all from the third and newest frozen version of the verifier (`caldera/verify.py`, fingerprint `c64a0c045416`). They are calculated: nothing has been printed or tested yet. The parts are the same as before, only the judge has changed. (The mounts of 7075-T6 weigh 0.5% less on paper, because its density was corrected to 2.796 g/cm³.)

**What `run` does**

1. **Check** the input. Wrong units, empty regions, a part that can still move, a joint that carries nothing, impossible limits, sharp inside corners and walls that are too thin in the CAD file are reported within seconds, in plain words.
2. **Optimize** the density (SIMP, PDE filter, projection). Every step is checked against the real stress before it is accepted (GCMMA), and one direct factorization serves all load cases.
3. **Make the part.** The density becomes one closed solid. Its interfaces come from the CAD file, walls and gaps are brought up to their minimum, and both are measured again on the finished triangles.
4. **Verify** the finished part, not the density: quadratic elements for the whole part, then nested meshes around every place that could hold the peak.
5. **Learn.** If the part misses a limit, the optimizer is told how much its own numbers were off, and goes on from its last design. When only the stress is a little too high, or after three designs, the best one keeps its layout and gets more material just where it is too hot: a larger radius in a hollow, a thicker wall elsewhere. If the stress has no bound at a sharp inside corner of the CAD file, no design can win. Then the run stops and names the edge to round.

**What goes into the file.** Lengths in mm, forces in N and stresses in MPa, or any number with its own unit:

```yaml
geometry: {file: engine_mount.step, mesh_size: 2.5}     # a CAD file or a mesh
material: 7075-T6
regions:                                                # surfaces, found by their shape
  bolts: {cylinder: {axis: y, radius: 4.5}}
  pin: {cylinder: {axis: z, radius: 6}}
supports: [{region: bolts, fix: xyz}]
load_cases:
  lift: [{region: pin, force: [0, 30 kN, 0], spread: bearing}]
objective: mass                                         # or compliance
constraints: {max_stress: 300, margin: 5%}              # also mass, compliance, displacement, overhangs, in any combination
manufacturing: {min_wall: 1.5, min_gap: 3}
```

[examples/README.md](examples/README.md) explains every entry. To use your own part, put its STEP file there.

**How far the numbers can be trusted.** The peak stress is an estimate with a safety factor (grid convergence index), not a proof, and it holds for the model: linear, static, supports that are perfectly rigid or turn without friction, the same material everywhere. The bound covers the mesh inside the part, not how exactly the triangles follow its surface. That can add another 1 to 3%, so give a part that will be made a margin (`margin: 5%` in the problem file). Given Phase 10's inputs, the package returns Phase 10's numbers for the GE bracket (p-norm to 3e-8, gradient to 4e-7), and it matches OptiStruct's displacement field of the winning bracket to better than 0.001% in all four load cases. The same file gives the same part again on the same computer. With another number of cores the optimizer can end at a different part, which is then checked in the same way.

**What it does not do yet:** fatigue, buckling, contact, large deformations, a verified part with heat (`run` designs for loads and heat together and checks the part on two meshes, but the verifier does not know heat), and support structures for printing (undersides that need them can be limited, but tips that start in mid-air are only counted). Earlier versions of three parts made with it were checked for buckling once, with a separate script: it starts at 18 times their loads or more.

The math that is new in the package is in [LEARNING.md](LEARNING.md), with exercises. The state of the work and everything that is not proven yet is in [STATUS.md](STATUS.md), and how it got there in [docs/HISTORY.md](docs/HISTORY.md).

### What the verifier does not see

At a sharp inside corner the calculated stress has no end: every finer mesh reads more. A real part has some radius there, and its stress depends on that radius, which a sharp drawing does not give. The verifier looks for such corners and gives no upper bound there. It does not find all of them. Where it misses one, it says "passes" without a reason.

These are the known kinds, for the third and newest version. The second one misses them too, and five more. The numbers on this page come from the third one, so what it misses, they miss.

| It misses | What it says, and the stress with a real radius in the corner (all calculated, not tested) |
|:---|:---|
| A round shaft that gets thicker through a cone, without a fillet | "at most 201 MPa". With a radius of 0.2 mm it is 251 MPa, with 0.01 mm 521 MPa |
| A sharp corner in a wall about one element thick | "at most 403 MPa". With 0.2 mm 370 MPa, with 0.01 mm 820 MPa |
| The point of a flat pit whose sides rise by less than 18° | "at most 188 MPa". With 0.2 mm 197 MPa, with 0.01 mm 388 MPa |
| An inside edge that folds by less than 15° | The stress there grows slowly: at 10° by 1.6 times from a mesh of 1 mm to one of 0.01 mm |
| An inside edge that folds by less than 45° in an STL file from elsewhere | Meshing the file again can round it. Then the checked shape has a radius that the real one does not have |
| A sharp corner with less than 60% of the highest stress, or of the limit | It is left out on purpose |

**So the rule is: round every inside corner in the drawing.** Also the flat ones, and also where the load seems small. Take a radius of at least 1.5 times the `mesh_size` of the problem file. `caldera check` does not replace that look at the drawing: it warns only of inside edges that fold by 35° or more.

---

## About the project

A from-scratch computational mechanics stack: finite element analysis -> topology optimization -> ML-accelerated generative design. Each phase is derived by hand, implemented in Python, and validated against analytical solutions before any complexity is added.

## Motivation
 
My motivation for this project comes from a deep love for motorsports and the engineering behind arguably the most complex machines in the world: F1 cars and hypercars. I've been an F1 fan since 2016, after attending my first race at age 10, and ever since I've been infatuated with cars and motorsports. The more I learned about the complexity of high-performance vehicle engineering, the more certain I became that I wanted to build a career in those fields.
 
Over the last few years I've grown increasingly interested in AI's role in the engineering and design of complex automotive systems. Czinger and their 21C hypercar -- built using additive manufacturing combined with AI-driven generative design -- especially captured my interest. I wanted to understand how they built what they built: they went from nothing to producing one of the fastest hypercars in the world in roughly six years. That manufacturing capability extends well beyond cars. Divergent, the parent company, and their DAPS platform are a major inspiration for this project -- I want to understand how they design the optimized parts now being adopted by top automotive brands.
 
Nuclear engineering is the other half of my motivation. My dad has spent his career in the nuclear sector, so I grew up immersed in that world, and it's become a real passion of mine -- the audacity of the concept and the elegance of the designs. Many of the same simulation, optimization, and ML strategies I'll explore here (FEA, topology optimization, surrogate modeling) are directly relevant to that field, which is part of why this project is built to serve both.
 
---
 
## Project Philosophy
 
This project is built on three principles:
 
1. **Derive before coding.** Every method is worked out by hand -- weak forms, shape functions, sensitivity analysis -- before a line of code is written. The math is the point; the code is the translation.
2. **Validate relentlessly.** Each phase is checked against an analytical solution or a published benchmark. Nothing is trusted until it is verified.
3. **Build in layers.** 1D before 2D, linear before nonlinear, direct solvers before ML acceleration. Each layer rests on a foundation that has already been proven correct.
 
---
 
## Capstone Target
 
The project builds toward a concrete deliverable: a **topology-optimized, internally-cooled, additively-manufactured piston** for a high-output engine. This part unifies every layer of the stack — structural loading (combustion gas pressure and reciprocating inertia), thermal loading (combustion heat flux and internal oil-cooling galleries), and a geometry that can only be produced by additive manufacturing. It's the reason the roadmap includes a from-scratch thermal solver: a piston is a coupled thermal-structural problem, and optimizing one honestly requires capturing both fields.
 
The broader thesis is unchanged — build every layer from first principles to understand what commercial generative-design and AM tools do internally — with the application target sharpened toward propulsion and powertrain performance.
 
---
 
## Roadmap
 
| Phase | Topic | Status |
|:-----:|:------|:------:|
| 1 | 1D linear FEA (bar) | Complete |
| 2 | 2D linear elastic FEA (CST) | Complete |
| 3 | Thermal FEA (1D → 2D conduction → thermal-structural coupling) | Complete |
| 4 | Sensitivity analysis (adjoint method) | Complete |
| 5 | SIMP topology optimization | Complete |
| 6 | Manufacturing-constrained generative design (AM overhang, feature size) | Complete |
| 7 | Arbitrary meshes and 3D topology optimization (Gmsh input, tetrahedra, multigrid, multi-load) | Complete |
| 8 | GE jet-engine bracket benchmark (validation against OptiStruct and the competition winner) | Complete |
| 9 | General optimizer (MMA), density filter, stress constraints (GE bracket, min mass s.t. stress) | Complete |
| 10 | Printable output (Heaviside projection, protected joints, nested stress checks; confirmed peak stress, minimum walls and holes with the `caldera` package) | Complete, not printed yet |
| 11 | ML acceleration (neural reparameterization / PINN surrogates) | Planned |
 
---
 
## Phase 1: 1D Bar FEA
 
A complete linear finite element solver for the 1D bar, built entirely from first principles.
 
### What it does
 
Solves the governing equation for axial deformation of a bar:
```
d/dx(EA * du/dx) + b(x) = 0,    u(0) = 0,    EA * du/dx|_{x=L} = P
```
 
The pipeline: build mesh -> element stiffness matrices -> global assembly -> consistent load vector -> apply boundary conditions -> solve `Ku = F` -> post-process.
 
### Implemented from scratch
 
- **Element stiffness matrix** -- derived from the weak form and Galerkin discretization with linear (tent) shape functions.
- **Global assembly** -- scattering element matrices into the global stiffness matrix via a connectivity table.
- **Consistent load vector** -- distributed body loads and point loads, derived from the shape-function projection.
- **Dirichlet boundary conditions** -- applied by direct elimination of constrained degrees of freedom.
 
### Validation
 
The solver is checked against the closed-form analytical solution. At the nodes, the FEA result matches to **machine precision** (~1e-15) -- a consequence of the nodal superconvergence property of linear elements for this problem.
 
![Displacement: FEA vs analytical](phase1-1d-bar/displacement.png)
 
### Convergence study
 
A mesh-refinement study confirms the method converges at the theoretically predicted rate. For linear elements, the interpolation error scales as **O(h^2)** -- halving the element size quarters the error. On a log-log plot this appears as a straight line of slope 2, and the measured slope is **2.00**.
 
![Mesh convergence](phase1-1d-bar/convergence.png)
 
### Running Phase 1
 
```bash
cd phase1-1d-bar
python run_example.py     # solve the example problem and validate against analytical
python convergence.py     # run the mesh convergence study
```
 
---
 
## Phase 2: 2D Linear Elastic FEA (Constant-Strain Triangle)
 
A from-scratch 2D plane-stress finite element solver using constant-strain triangle (CST) elements. Generalizes the Phase 1 bar solver from a scalar 1-DOF-per-node problem to a vector 2-DOF-per-node elasticity problem.
 
### What it does
 
Solves 2D linear elasticity under plane-stress assumptions on a triangulated domain. The element stiffness is the standard
```
k = Bᵀ D B · t · A
```
where B is the 3×6 strain-displacement matrix (built from the CST shape-function gradients), D is the 3×3 plane-stress constitutive matrix, t is thickness, and A is the triangle area. The pipeline mirrors Phase 1: mesh -> element stiffness -> global assembly (2 DOFs/node) -> load vector -> boundary conditions -> solve -> post-process.
 
### Implemented from scratch
 
- **Plane-stress constitutive matrix D** -- relating the three stresses to the three strains, including Poisson coupling.
- **CST element stiffness** -- derived from the linear shape functions over a triangle; validated against four physical properties (symmetry, rank-3 deficiency for the three rigid-body modes, zero-energy rigid translation, positive semi-definiteness).
- **Global assembly** -- 2-DOF-per-node scatter via a connectivity table, generalizing the Phase 1 assembly. Validated by confirming the assembled global matrix retains exactly 3 rigid-body modes.
- **Boundary conditions and loads** -- DOF-level Dirichlet constraints (allowing per-direction fixing) and distributed edge loads.
 
### Validation: cantilever benchmark
 
The solver is tested on a clamped cantilever (length = 5× depth) under a distributed tip load, compared against Euler-Bernoulli beam theory (δ = PL³/3EI).
 
![Deformed cantilever](phase2-2d-elasticity/deformed.png)
 
Constant strain cannot represent the linear bending-strain gradient through the depth of the beam, so when the element bends, it is forced to develop a spurious shear strain that shouldn't be there. That fake shear soaks up energy, and absorbing energy is what makes the element artificially stiff. The result is a coarse mesh that under-predicts deflection — it reports the beam as stiffer than it really is.
 
Refinement fixes this. A staircase of many small constant-strain triangles, each holding a slightly different constant value, approximates the smooth linear gradient — and the finer the mesh, the finer the staircase, so less spurious shear is generated and the deflection climbs toward the true value.
 
The converged value lands slightly above the Euler-Bernoulli line because beam theory assumes cross-sections stay perpendicular to the beam axis and ignores shear deformation entirely. Our 2D elasticity model includes it, which makes the true beam slightly more flexible. So the converged FEA settling a few percent above the beam-theory reference isn't error — it's real physics that beam theory leaves out.
 
### Convergence study
 
Unlike Phase 1, there is no exact answer to validate against, because Euler-Bernoulli is an idealization, not the true 2D solution. So we use two complementary views to show convergence.
 
**Plateau view:** This plots tip deflection against mesh refinement. The deflection climbs from ~0.28 (coarsest mesh, heavily shear-locked) to ~0.512 (converged), rising through and just past the Euler-Bernoulli reference of 0.500. That rise-and-cross shape is precisely the shear-locking-then-shear-deformation story: a coarse mesh is artificially stiff, refinement relieves the locking, and the converged value settles slightly above beam theory because 2D elasticity captures shear deformation that Euler-Bernoulli ignores.
 
| Mesh (nx×ny) | Elements | Tip deflection |
|:---:|:---:|:---:|
| 10×2 | 40 | 0.280 |
| 20×4 | 160 | 0.423 |
| 40×8 | 640 | 0.487 |
| 80×16 | 2560 | 0.507 |
| 160×32 | 10240 | 0.512 |
 
Euler-Bernoulli reference: **0.500**
 
**Self-convergence view:** With no analytical truth available, the finest mesh is used as a stand-in reference, and the error of each coarser mesh is measured against it. On a log-log plot the error falls along a clean line, running roughly parallel to the slope-2 reference — a touch shallower, measured at 1.82. It isn't exactly 2.00 because the finest mesh is itself still slightly converging, so it's an imperfect reference, and that contamination pulls the slope down a little. Even so, it confirms the second-order-ish convergence expected for CST displacement.
 
**Together:** the plateau confirms *what* the solver converges to (the physics), and the self-convergence confirms *how fast* (the numerics). Together they validate the solver without an exact answer — the kind of verification you'd use on any real part where no closed-form solution exists.
 
![Plateau convergence](phase2-2d-elasticity/convergence_plateau.png)
![Self-convergence](phase2-2d-elasticity/convergence_selfconv.png)
 
### Running Phase 2
 
```bash
cd phase2-2d-elasticity
python run_example.py     # solve the cantilever, save deformed mesh
python convergence.py     # plateau + self-convergence study
```
 
---
 
## Phase 3: Thermal FEA & Thermal-Structural Coupling
 
A from-scratch steady-state heat-conduction solver -- 1D, then 2D on the CST mesh -- culminating in **thermal-structural coupling**: joining the thermal and elasticity solvers so a temperature field produces real thermal stress and deformation. This is the multiphysics capability the piston capstone is built on.
 
### The core insight: thermal conduction ≡ elasticity
 
1D steady-state heat conduction is a direct isomorphism with the Phase 1 elasticity bar. Starting from the same weak form, you simply substitute each elasticity quantity for its thermal counterpart -- displacement → temperature, Young's modulus → conductivity, body load → heat source, internal force → heat flow rate (Fourier's law) -- and the derivation follows the identical path. The problem becomes almost exactly the one already solved in Phase 1, so the existing solver *became* the 1D thermal solver by recognizing the structure rather than rewriting it. With constant coefficients and no spatial variation in the weak-form terms, the derivation stays simple.
 
The one genuinely new piece versus Phase 1 is **nonzero Dirichlet BCs**. Phase 1 only ever fixed values to zero, where the constrained term contributes nothing and drops out of the system. Here, a prescribed nonzero end temperature *does* contribute: its known value, scaled by the coupling stiffness, injects a load into every neighboring equation (`F_i -= K_ij · T_j`) before the fixed row and column are eliminated. Phase 1 is the special case of this where the prescribed value is zero, so the injected load vanishes.
 
### Step 1: 1D heat conduction
 
Solves steady-state conduction in a bar:
```
d/dx(kA dT/dx) + Q = 0
```
 
- **Element conductivity matrix** -- `(kA/h)[[1,-1],[-1,1]]`, the Phase 1 stiffness matrix under the isomorphism (E → k).
- **Nonzero Dirichlet BCs** -- the one genuinely new piece vs. Phase 1, derived by hand and validated.
- **Validation** -- against two hand-derived analytical profiles: a linear profile (no source) and a quadratic profile (uniform source), both matching to machine precision (~1e-15) at the nodes. Convergence confirmed at **O(h²)**, slope 2.00.
 
![1D thermal: source-driven quadratic profile](phase3-thermal/1d-conduction/profile_caseB.png)
 
### Step 2: 2D heat conduction (CST)
 
Generalizes to 2D on the same triangular mesh as Phase 2. Because temperature is a **scalar** (1 DOF/node) where displacement was a vector (2 DOF/node), the element is simpler than Phase 2: a **3×3** conductivity matrix built from a **2×3** temperature-gradient matrix, with scalar conductivity replacing the 3×3 constitutive matrix.
 
```
k_e = Bᵀ B · k · A,    B = (1/2A) [[b1,b2,b3],[c1,c2,c3]]
```
 
- **Insulated boundaries for free** -- a zero-flux edge is a natural (Neumann) BC that falls out of the weak form automatically. Insulated edges require *no code*: doing nothing to a boundary enforces zero heat flux through it.
- **Validation** -- a linear-profile benchmark (insulated top/bottom, fixed sides) matches to machine precision, confirming the insulated-edge behavior. A curved **sinusoidal-edge benchmark** (exact sin·sinh solution) gives **O(h²)** convergence, slope 1.975.
 
![2D temperature field](phase3-thermal/2d-conduction/temperature_field.png)
 
### Step 3: Thermal-structural coupling
 
A heated material wants to expand, which creates thermal strain. If the material is free, it expands as much as it wants and develops no stress. But if it is constrained -- physically pinned, bolted, or held back by cooler neighboring material -- that frustrated expansion produces stress. The same holds in reverse for thermal contraction under cooling. The key is that total strain splits into a mechanical part and a thermal part, and only the mechanical part -- the gap between what the material actually does and what it freely wanted to do -- produces stress: σ = D(ε_total − ε_thermal).
 
The bridge between the solvers is that this thermal strain enters the elasticity system as an equivalent load: Ku = F_ext + F_thermal. The temperature field computed by the thermal solver becomes a force driving the structural solver. This is exactly what the piston capstone needs -- a part that heats unevenly, is constrained, and so develops thermal stress on top of the mechanical stress from gas pressure and inertia. In a mission-critical part like a piston, both must be accounted for; thermal stress alone can cause failure.
 
The coupling is validated against a closed-form case -- a fully-constrained uniformly-heated block, whose exact thermal stress is `σ = -EαΔT/(1-ν)` -- matching to machine precision.
 
The demo below shows the pure thermal effect isolated: a cantilever with a hot-bottom/cool-top gradient and **no mechanical load** curls upward like a bimetallic strip, driven entirely by differential thermal expansion. (Shown at true scale -- thermal deformation is a large, real effect.)
 
![Thermal curling under a gradient](phase3-thermal/coupling/thermal_curl.png)
 
### Running Phase 3
 
```bash
cd phase3-thermal/1d-conduction
python run_example.py     # 1D validation (linear + quadratic profiles)
python convergence.py     # O(h²) convergence
 
cd ../2d-conduction
python run_example.py     # 2D sinusoidal benchmark + temperature field
python convergence.py     # O(h²) convergence
 
cd ../coupling
python run_example.py            # constrained-block thermal stress (validation)
python thermal_curl_demo.py      # thermal curling visualization
```
 
---
 
## Phase 4: Sensitivity Analysis (Adjoint Method)
 
The turning point of the project: everything before this **analyzes** a design. Sensitivity analysis is what lets an optimizer **change** one. It answers "if I nudge this design variable, how much does my objective change?" -- the gradient that topology optimization steers by.
 
### The problem: why the obvious approach fails
 
The direct method derives the sensitivity by differentiating the FEA system, giving du/dρ = -K⁻¹(dK/dρ)u, which costs an entire linear solve per design variable. If the part contains 10,000 elements, that is 10,000 solves per optimization step -- far too many, too time consuming, and downright intractable.
 
The thing is, we don't need du/dρ for each element. We don't need a whole displacement field per variable; we only need dc/dρ, one scalar per variable. The direct method does an enormous amount of unnecessary work, computing a full field only to crush it down to a single number at the end.
 
The trick is that matrix multiplication is associative. In the expression -Fᵀ K⁻¹ (dK/dρ) u, we regroup and take the left chunk (Fᵀ K⁻¹) instead of the right. That chunk has no ρ in it at all, so it can be computed once and reused for every design variable. This gives a tremendous computational payoff: the entire gradient -- all 10,000 sensitivities -- costs one extra solve instead of 10,000.
 
### The derivation
 
Differentiating the FEA system (with fixed loads, so dF/drho = 0):
```
dK/drho · u + K · du/drho = 0
```
 
Defining the adjoint vector λ from the reusable left chunk gives the **adjoint equation**:
```
Kᵀ λ = F
```
 
Because the FEA stiffness matrix is **symmetric**, this reduces to `Kλ = F` -- identical to the analysis solve `Ku = F`. So for the compliance objective, **λ = u**: the problem is *self-adjoint*, and the adjoint solution is already in hand from the analysis. The sensitivity costs *zero* extra solves.
 
With the SIMP-style stiffness model `K = Σ ρᵢ Kᵢ⁽⁰⁾`, the sensitivity collapses to a strikingly simple form:
 
```
dc/dρⱼ = -uⱼᵀ Kⱼ⁽⁰⁾ uⱼ
```
 
which is the negative of twice the **strain energy stored in element j** (strain energy is ½uᵀKu). Physically: the elements storing the most strain energy are where adding material helps stiffness most. That ranking is the signal topology optimization follows.
 
### Validation against finite differences
 
The analytical gradient is checked element-by-element against a brute-force finite-difference gradient (nudge each density by ε, re-solve, measure the actual change in compliance). On a 16-element cantilever with randomized densities, all elements agree to a **maximum relative error of 3.15e-06**.
 
That residual is *not* error in the analytical gradient -- it is the finite-difference approximation's own truncation error, which is of order ε (here ε = 1e-6). The adjoint result is the more accurate of the two; the brute-force check is the rougher reference.
 
### The sensitivity field
 
Plotting |dc/dρ| across a solid cantilever reveals the **load path**: sensitivity concentrates near the clamped edge (top and bottom fibers, which carry the bending stress) and at the load point, and falls to near zero through the lightly-loaded interior.
 
![Compliance sensitivity field](phase4-sensitivity/sensitivity_field.png)
 
This is the map topology optimization follows -- keep material where the field is bright, remove it where it is dark.
 
### Running Phase 4
 
```bash
cd phase4-sensitivity
python sensitivity.py       # adjoint gradient vs finite differences
python plot_sensitivity.py  # sensitivity field visualization
```
 
---
 
## Phase 5: SIMP Topology Optimization
 
The payoff of the whole stack. Everything before this **analyzes or differentiates** a design; this phase **invents** one. Given a design domain, loads, supports, and a material budget, the optimizer decides where material should go to make the stiffest possible structure. This is generative design, built from first principles on the solvers and sensitivities of Phases 1-4.
 
### The problem
 
```
minimize    c(ρ)                    compliance (= maximize stiffness)
subject to  Σ ρᵢVᵢ = V*             material budget
            0 ≤ ρᵢ ≤ 1              densities stay physical
```
 
Each element gets a design variable ρᵢ (1 = solid, 0 = void). Thousands of them, driven by the adjoint gradient from Phase 4.
 
### Why intermediate densities must be penalized
 
If we let the densities be continuous, we get gradient solvability, but the optimizer then settles on intermediate densities, which are physically meaningless — you cannot have half material. The fix comes from the fact that cost scales linearly with density, while stiffness scales as ρᵖ. That divergence is the penalization.
 
The two-element experiment shows it directly. Fix a budget of one unit and compare gray (ρ₁ = ρ₂ = 0.5) against solid-plus-void (ρ₁ = 1, ρ₂ = 0). At p = 1 both give a total stiffness of 1 — tied, so there is no reason for the optimizer to avoid gray. At p = 3, gray gives 0.25 and solid-plus-void gives 1, so solid-plus-void is four times stiffer for the same material budget.
 
The mechanism is that raising a fraction to a power shrinks it disproportionately. A half-dense element costs half the budget but delivers only one eighth of the stiffness. Gray material is overpriced, so the optimizer abandons it.
 
### Why p = 3
 
A larger p penalizes harder, so why not use p = 50? Because the optimizer steers by gradients. At p = 50, 0.5⁵⁰ is a vanishingly small number and even 0.9⁵⁰ is only about 0.005. The curve is flat and pinned near zero across almost the entire range, then rises in a near-vertical cliff at ρ ≈ 1.
 
In the flat region the slope is essentially zero, so there is no gradient signal and the optimizer is stuck in the dark — it cannot tell which way to move an element. At the cliff the slope is nearly infinite, which is unstable and produces oscillating steps.
 
p = 3 is the compromise: strong enough penalization to kill gray material, and a smooth enough curve to keep the gradient informative everywhere.
 
### The sensitivity
 
Extending the Phase 4 adjoint result to the penalized stiffness model `K = Σ ρᵢᵖ Kᵢ⁽⁰⁾`:
 
```
dK/dρⱼ = p ρⱼᵖ⁻¹ Kⱼ⁽⁰⁾        →        dc/dρⱼ = -p ρⱼᵖ⁻¹ uⱼᵀ Kⱼ⁽⁰⁾ uⱼ
```
 
Setting p = 1 recovers the Phase 4 sensitivity exactly. The extra factor `p ρⱼᵖ⁻¹` scales the gradient up for already-dense elements and down for sparse ones -- the penalization is baked into the signal the optimizer steers by, not just the physics.
 
### The optimality criteria update
 
The gradient alone would drive every element to a density of 1, because adding material always helps. The material budget is what makes it a design problem: given limited material, where does it help most?
 
Differentiating the Lagrangian L = c(ρ) + λ(Σ ρᵢVᵢ − V*) and setting it to zero gives (1/Vⱼ)(∂c/∂ρⱼ) = −λ, with the same λ for every element. Since the right side carries no element index, every element is driven to the same benefit per unit material.
 
The intuition: if element A produces more stiffness per unit material than element B, you can move material from B to A and gain stiffness for free — so you were not at the optimum. Unequal benefit always leaves a profitable shuffle on the table. Only when all elements are equal does it stop. It is water finding its level.
 
The update uses a deal ratio Bⱼ = −(∂c/∂ρⱼ)/(λVⱼ) that measures how good a deal each element is: ρⱼ(new) = ρⱼ · √Bⱼ, where the square root damps the step. Bargains (B > 1) grow, duds (B < 1) shrink, and elements at balance (B = 1) hold. λ is not known in advance; it is found each iteration by binary search, since total volume decreases monotonically with λ. Two guardrails keep it stable: a move limit of 0.2, which caps how far a density can shift per step, and clamping ρ between 0.001 and 1 — the small floor keeps the stiffness matrix invertible.
 
### Filtering: checkerboards and mesh independence
 
Raw SIMP produces checkerboard patterns of alternating solid and void elements. These are artifacts: the FEA formulation over-estimates the stiffness of that pattern, so the optimizer is exploiting a discretization bug rather than finding real structure.
 
The cause is that each element's sensitivity is purely local — it depends only on that element's own displacement and stiffness. Nothing makes an element consistent with its neighbors, so wild element-to-element alternation is possible.
 
The fix is to average the sensitivities over a neighborhood of radius rmin. In a checkerboard, neighbors have opposite values, so averaging washes the pattern out. In a real strut, neighbors agree, and the feature passes through the filter intact. Agreement survives smoothing; alternation does not.
 
The bonus is that rmin imposes a physical length scale, so the minimum feature size is set by a chosen parameter rather than by the mesh. Refining the mesh with rmin scaled accordingly converges to the same design instead of inventing ever-finer members. This also connects directly to Phase 6: "no features thinner than rmin" is essentially a manufacturing constraint — minimum printable wall thickness.
 
### Results: MBB beam benchmark
 
The MBB beam is the standard topology-optimization benchmark: a simply-supported beam with a central load, modelled as a half-domain with a symmetry plane. Starting from a uniform 50% density field on a 180×60 mesh:
 
| | Compliance |
|:---|:---:|
| Initial (uniform gray) | 1038.1 |
| Converged (iteration 95) | 208.6 |
 
**A 5× stiffness improvement using exactly the same amount of material** -- the volume constraint held at 0.500 for every iteration, so the gain comes entirely from redistribution, not addition.
 
![MBB beam density field](phase5-simp/mbb_full_180.png)
 
The optimizer rediscovers structural engineering unprompted: a compression chord along the top under the load, a tension chord along the bottom spanning to the supports, and triangulated diagonal web members between them. Nothing in the code knows what a truss is.
 
### Stress verification
 
Thresholding the density field to solid/void and re-solving gives the stress in the structure that would actually be manufactured (intermediate densities are a mathematical device, not a real material, so stress is only meaningful once the shape is committed).
 
![MBB von Mises stress](phase5-simp/mbb_stress.png)
 
Two honest caveats:
 
- **The 1337 MPa peak is a point-load singularity**, not a real stress. Applying the entire load at a single node produces a theoretically infinite stress that gets *worse* with refinement. The colour scale is capped at the 98th percentile (319 MPa) so the structure remains readable; the median stress of 164 MPa is representative.
- **Thresholding changed compliance by -8.7%** (208.6 → 190.4). The thresholded structure is stiffer, because borderline elements snap to fully solid. This is an honest measure of how much the residual gray zones were contributing.
 
### Mesh independence in practice
 
Running the same problem at 60×20 with rmin = 1.5 and at 180×60 with rmin = 4.5 (the filter radius scaled with the mesh) converges to the same physical design -- c = 203.3 and c = 208.6 respectively -- rather than the finer mesh inventing thinner members. This is the mesh-independence the filter was derived to guarantee, confirmed empirically.
 
### Running Phase 5
 
```bash
cd phase5-simp
python optimize.py        # 60x20 MBB beam, fast
python optimize_fine.py   # 180x60 + von Mises stress (~40 s)
```
 
---
 
## Phase 6: Manufacturing-Constrained Generative Design
 
Phase 5 produces the stiffest structure for a material budget. It does not produce a structure you can *build*. In laser powder-bed fusion, a downward-facing surface angled too shallowly has no solid material beneath it to conduct heat away or support the melt pool, so it sags or fails outright. This phase adds a self-support constraint directly into the optimization, so the design that comes out is printable by construction rather than fixed up afterward.
 
### The 45° rule is geometry, not superstition
 
The 45° limit isn't an arbitrary number — it falls out of the element grid. An element on layer n can only be supported by elements on layer n-1, and if every element is a uniform square, the only elements in contact with it are the one directly below, the one below-left, and the one below-right. That reach is one unit down and one unit over, which is exactly 45°. Anything further out — two columns over for one layer up — is 26.6°, too shallow to support itself.
 
So the support condition is: element (i, n) is printable if any of (i-1, n-1), (i, n-1), (i+1, n-1) is solid. Three elements, and the 45° rule is enforced by construction rather than imposed as a separate check.
 
### Printability is not local
 
Unlike Phase 4, where each element's sensitivity depended only on that element's own displacement and stiffness, printability cannot be evaluated element by element, because **order matters**. Each layer depends on the layer below it, which depends on the layer below that, all the way down. An element's supporters are only actually present if *they* were supported in turn.
 
So the constraint has to be built from the build plate upward: evaluate what exists on the plate, use that to determine what can be printed above it, and propagate up layer by layer. Printability is a property of an unbroken support chain, not of an element.
 
### The filter
 
Hard logic ("is any of my three supporters solid?") has zero gradient everywhere and is undefined at the switch — useless to a gradient-driven optimizer, for the same reason SIMP uses continuous densities rather than binary ones. Both operations are therefore smoothed:
 
```
Support factor from the three elements below:
 
    S = ( a^q + b^q + c^q )^(1/q)          smooth max (q-norm), q = 8
 
where a, b, c are the printable densities of the elements below-left,
directly below, and below-right.
 
Printable density:
 
    rho_hat = smin( rho, S )
 
    smin(a,b) = ( a + b - sqrt((a-b)^2 + eps) ) / 2
```
 
**The smooth max.** Raising each supporter to a high power makes the largest one dominate the sum — the same "big values dominate when raised to a power" mechanism as SIMP penalization, used here for a different purpose. Taking the q-th root then recovers that largest value. It is the familiar root-sum-of-squares generalized past q = 2: at q = 2 the smaller values still contribute and the result overshoots the true maximum, but by q = 8 they are crushed to nothing and the approximation is tight.
 
**Why min and not a product.** The printable density is capped by two separate things: what the designer asked for, and how much support is available. You get the smaller of the two — that is a minimum, not a product. Using a product instead compounds partial support at every layer: starting from a uniform 0.5 field, the support factor is 0.574, so ρ̂ becomes 0.287, then 0.165 on the next layer, decaying geometrically up the build until the top of the part is annihilated and the stiffness matrix goes singular. The min form has no such decay, because a fully supported column passes ρ through untouched.
 
The physics runs on ρ̂ (what can actually be printed), never on the raw design variable ρ.
 
### Chaining the gradient back: a backward sweep
 
The optimizer controls ρ, but the physics sees ρ̂, so the sensitivity has to be chained back through the filter.
 
Support propagates upward, which means influence does too: nudging one element near the build plate changes the printable density of everything in an upward-widening 45° cone above it. Summing over that cone separately for each design variable would be enormously redundant, since the cones overlap heavily.
 
The sweep therefore runs **top-down**, and the direction is forced rather than chosen. Element (i, n) affects the elements above it, so computing its total influence requires already knowing the accumulated influence of everything above. Sweeping from the top means each layer's accumulator is complete by the time the next layer needs it; sweeping from the bottom, you would reach an element without yet knowing what its effects above amount to. Support flows up, so sensitivity flows down.
 
One sweep produces the gradient for every design variable. This is the same "reorganize the computation so shared work happens once" insight as the adjoint method in Phase 4 — and structurally it is backpropagation, arrived at from additive manufacturing physics rather than from machine learning.
 
### Validation
 
With no analytical reference, the gradient is checked against finite differences on a toy objective, decoupled from the FEA:
 
```
max relative error:  8.9e-05
mean relative error: 5.3e-06
```
 
One finding worth recording: with the smin smoothing set too tight (ε = 1e-8) the finite-difference check failed at roughly 40% error, while the analytical gradient was correct. The function was so nearly kinked that finite differences could not resolve it. Loosening to ε = 1e-4 dropped the error to 1e-4. The check, not the derivation, was the thing that needed fixing.
 
### Results: MBB beam
 
| | Unconstrained | AM-constrained (45°) |
|:---|:---:|:---:|
| Compliance | 205.8 | 225.2 (**+9.4%**) |
| Overhang violations | 60 / 2414 solid | 26 / 2419 solid |
| Greyness | 0.176 | 0.283 |
 
![AM comparison](phase6-AM/am_comparison.png)
 
The constrained design restructures visibly: long shallow diagonals are replaced by branching members that trace support back down to the build plate. The ~9% compliance cost sits inside the published range for this benchmark, where reported values run from about 6% to 19% depending on formulation and build orientation.
 
![AM stress comparison](phase6-AM/am_stress.png)
 
Colouring both designs by von Mises stress on a shared scale shows where the extra material goes: the AM design's added branches carry almost no load (dark blue). They exist to satisfy printability, not to carry force — the cost of self-support made visible.
 
Thresholded to solid/void at comparable volume (0.5029 vs 0.5040), both designs land at essentially the same compliance (189.6 vs 189.4), with peak von Mises of 1419 vs 1392 MPa under a 10 kN load. The near-identical thresholded performance suggests a substantial share of the +9.4% SIMP-level penalty is intermediate-density penalization rather than structural cost — though this is suggestive rather than rigorous, since thresholding is a non-optimal post-process that improved both designs materially.
 
The ~1400 MPa peak is a point-load singularity, not a real stress: applying the entire load at a single node produces a theoretically infinite stress that worsens with mesh refinement. The colour scale is capped at the 98th percentile (478 MPa); the median of ~245 MPa is representative.
 
### Multiple load cases
 
The objective generalizes to a weighted sum over load cases, `c = Σ w_k c_k`. Because every case shares the same stiffness matrix, the `−p ρ^(p−1)` factor is common to all of them, and the sensitivity becomes an accumulation of weighted strain energy:
 
```
dc/dρⱼ = −p ρⱼ^(p−1) Σ_k w_k uₖⱼᵀ Kⱼ⁽⁰⁾ uₖⱼ
```
 
Weighting matters more than it appears. With a vertical and a horizontal load applied at equal weight, the vertical case contributed 206 and the horizontal 3.7 — a 56× imbalance that made the second case effectively invisible to the optimizer. Normalizing by each case's standalone compliance produces a genuinely braced design, at a cost of roughly 14% on the primary load case.
 
### Feature size
 
Minimum feature size is enforced by the Phase 5 sensitivity filter radius `rmin`, which imposes a physical length scale independent of the mesh — "no features thinner than rmin" is directly a minimum printable wall thickness. This is inherited from Phase 5 rather than added here; no separate parameter study was run.
 
### Honest limitations
 
- **Residual intermediate density.** The AM design is greyer than the unconstrained one (0.283 vs 0.176). This is a documented characteristic of the method: the optimizer exploits the smooth approximations to build regions of constant intermediate density that satisfy the filter without committing to solid material. Heaviside projection is the standard remedy; an attempt here either violated the volume constraint (when the constraint was enforced on ρ while the physics used the projected field) or degraded the design (when enforced correctly on the projected field), and was not pursued further.
- **No stress constraint.** The objective is compliance, so the optimizer is blind to local stress. Thin members that are efficient load paths but locally overstressed are not penalized — a limitation visible by eye in some results.
- **Build orientation is fixed.** Printability depends strongly on build direction; published studies show the same MBB problem costing anywhere from 0% to 11% compliance depending on orientation. This implementation prints bottom-up only.
### Running Phase 6
 
```bash
cd phase6-AM
python validate_gradient.py   # adjoint sweep vs finite differences
python optimize_am.py         # MBB with and without the overhang constraint
python stress_compare.py      # von Mises comparison
```
 
---
 
## Phase 7: Arbitrary Meshes and 3D Topology Optimization
 
Phases 1–6 all ran on structured grids I generated myself: rows of identical squares or triangles, with loads and supports placed by node number. A real part doesn't arrive that way. It arrives as CAD, meshed by someone else, with elements of every size, and its loads live on surfaces rather than on numbered nodes. This phase turns the stack into a tool that accepts **any tetrahedral mesh** with named surfaces, optimizes it in 3D, and scales to hundreds of thousands of elements on a laptop. It ends with a bracket carrying four simultaneous load cases at 264,000 elements in about ten minutes.
 
### Meshes from Gmsh, boundary conditions by name
 
Geometry is built in [Gmsh](https://gmsh.info), and every surface that matters is tagged as a *physical group*: `"bolt"`, `"pin"`, `"symmetry"`, `"load"`. The solver never needs to know where anything is; it looks the groups up by name. Supports, loads, and locked regions all become "apply this to the nodes or elements of that group", which is what makes the same code work on a beam, a bracket, or a competition part.
 
Unstructured meshes break one hidden assumption of Phase 5: that every element is the same size. Two places had to change.
 
- **The optimality-criteria update.** The deal ratio becomes Bⱼ = −(∂c/∂ρⱼ) / (λVⱼ): benefit per unit of *material*, not per element. The volume check becomes Σ ρⱼVⱼ against V* · ΣVⱼ.
- **The filter.** Averaging raw sensitivities over neighbors lets big elements outvote small ones. Filtering the per-unit-volume quantity ρⱼ(∂c/∂ρⱼ)/Vⱼ and scaling back by Vⱼ fixes it.
Validation on the 2D MBB beam, meshed with unstructured triangles:
 
| Mesh | Compliance |
|:---|:---:|
| Structured grid (Phase 5) | 203.3 |
| Unstructured, uniform size (2788 triangles) | 202.81 (0.25%) |
| Unstructured, graded (20× element-area range) | 203.1 |
 
The graded mesh is the real test. Without the volume weighting it gives a different design. With it, a 20× spread in element size changes nothing.
 
![2D unstructured MBB](phase7-mesh-input/mbb_result.png)
 
### The linear tetrahedron
 
The 3D element is the direct descendant of the Phase 2 constant-strain triangle. Four nodes, three displacements each, so 12 DOFs. Linear shape functions make the strain constant, so the element integral collapses to a single product:
 
```
k = Bᵀ D B · V          B: 6×12    D: 6×6    V: tet volume
```
 
The six strains are εx, εy, εz, γxy, γyz, γxz. B is four 6×3 blocks, one per node, built from that node's shape-function gradients (b, c, d). The shape-function coefficients come straight from inverting the 4×4 matrix [1 x y z] of the corner coordinates, and its determinant is 6V. D is the isotropic 3D law: normal and shear strains decouple, normal strains couple through Poisson's ratio, and D becomes singular at ν = 0.5, the incompressible limit.
 
Validation is about what the element *must not* do. The 12×12 matrix should have rank 6 and **exactly six zero eigenvalues**: three rigid translations and three rigid rotations, the motions that cost no energy. On a unit tet and on a rotated, scaled, shifted tet:
 
```
shape (12, 12), symmetric, rank 6, zero eigenvalues: 6
energy of a rigid z-rotation: ~1e-16
```
 
As a system-level check, a thin 3D slab of the MBB beam, modeled as a quarter with symmetry planes, reproduces the 2D answer: **c/T = 199.9 against 202.8** (1.4%). The 3D result is slightly stiffer, as it should be: a plane-stress model lets the slab contract freely through its thickness, while the full 3D solid partially restrains that.
 
![3D MBB, thin slab](phase7-mesh-input/mbb3d_result.png)
 
### A real bracket: loads on surfaces, bolts, and locked regions
 
The test part is a block bolted down at four corners and loaded through a pin hole at the top. Three new ideas were needed.
 
**Loads on surfaces.** A force spread uniformly over a face of many triangles of different sizes is a pressure, p = F / A_face. Each triangle carries p·A_tri, and each of its three nodes gets a third of that. The third comes from integrating a linear shape function over the triangle, the same reason a line segment gives half its load to each end. The pattern runs through every dimension: **l/2 → A/3 → V/4**. Shared nodes collect a share from every triangle they touch, which is the same accumulation as assembling K. A two-triangle hand calculation (areas 3 and 1, F = 8) gives nodal forces of 2, 2.667, 2.667, and 0.667, which the code reproduces exactly.
 
**Bolts and pins.** A bolt is modeled as a rigid pin: every node on the hole wall is fixed in all three directions. That's too stiff compared with a real bolt, which bends and lets the hole wall give. By Saint-Venant's principle, though, the error is local, dying out within a hole diameter or two. A pin pulling in direction **d** presses only on the half of the hole facing **d**, so the loaded triangles are the ones with **r · d > 0**, where r runs from the pin axis to the triangle's centroid. One dot product handles up, down, sideways, and every angle in between.
 
**Keep and void regions.** Some material is not the optimizer's to decide. A ring around every hole is **keep**, locked at ρ = 1, which also places the design region outside the zone where the rigid-bolt model is wrong. The column above each bolt is **void**, locked at the minimum density, because a bolt needs room for its head and a wrench. Both are enforced inside the OC binary search, not after it, so the volume check sees them at their true values and the budget stays honest. Each lock gets its own `if ... is not None` guard. Without it, `rho[None] = 1.0` silently sets *every* element to 1 in NumPy.
 
| Bracket | Compliance |
|:---|:---:|
| Bolts in blind holes, pin pulling up | 4.691 |
| Through-bolts + wrench-clearance void columns | 4.853 (+3.4%) |
 
The first design is a four-legged pyramid: straight members from each bolt to the pin, all in tension. The second is forced to grab each bolt from the side, which grows an eyelet around every hole. The 3.4% is the **price of wrench access**. It had to be positive: adding a constraint only removes designs from the allowed set, so the best of what remains can't beat the best of the original.
 
### Making it fast
 
The coarse bracket (39k tets) took about 13 minutes. Refining it hit two walls.
 
**The direct solver.** `spsolve` factorizes K, and in 3D the fill-in during factorization grows much faster than the matrix itself. Measured on the bracket: 4.2 s at 23.5k DOFs, 44 s at 64.7k DOFs. On a log-log plot that's a slope of **k ≈ 2.3**, which predicts about 280 s per solve at 144k DOFs, or around six hours for one optimization.
 
The replacement is **conjugate gradient** preconditioned with **algebraic multigrid** (pyamg). CG never factorizes K; each step just multiplies K by a vector, which costs about N. Multigrid keeps the number of steps small even though void elements are a billion times softer than solid ones (0.001³). Smooth error components that would take a local solver thousands of steps are removed on coarser levels instead. For elasticity, the coarse levels have to be told about the **six rigid-body modes**, the same six zero eigenvalues the tet validation found. Each solve starts from the previous iteration's displacement (a warm start). Same answer as `spsolve` to 5×10⁻¹¹, and 8× faster on the *coarse* mesh. The CG step count stayed around 30–40 as the mesh grew 7×, which is the whole reason multigrid scales.
 
**The filter.** The neighbor-list filter compares each element with every element within rmin, and that count grows like (rmin/h)³: 187 neighbors per element at h = 0.12, 1,224 at h = 0.06, about 6.5 GB just to build. The replacement is a **PDE (Helmholtz) filter**:
 
```
−r² ∇²ρ̃ + ρ̃ = ρ            r = rmin / (2√3)
```
 
This is the Phase 3 heat-conduction equation with a loss term. The raw density is the heat source, the filtered density is the temperature, and the loss term (like convection off a fin) limits how far each element's influence spreads. The conduction matrix is the Phase 3 element in 3D, k = V·GᵀG, and the whole system is factorized **once** for the entire optimization. It matches the neighbor-list filter at a correlation of 0.9993. One caveat I found: it only behaves as intended when the mesh resolves r (h ≲ r). On the coarse mesh, where r was smaller than an element, it gave 3.4% higher compliance than the neighbor-list filter; one refinement later, only 1.2%.
 
| | Before | After |
|:---|:---:|:---:|
| 39k tets | ~13 min | **30 s** |
| 264k tets (7× more elements) | ~6 h of solves, ~6.5 GB filter | **~12 min** on a laptop |
 
Optimizations also now stop when the **design** stops moving (max |Δρ| < 0.01), not just the compliance. That ends most runs in 30–40 iterations instead of a fixed 80.
 
Keeping rmin fixed while refining gives the same design with smoother surfaces. That's mesh independence from Phase 5, now visible in 3D. Compliance rises slightly with refinement (4.85 → 4.91 → 4.95) because coarse linear tets are too stiff, the same family of error as the shear locking documented in Phase 2. The fine-mesh number is the trustworthy one.
 
| 39k tets, direct solver | 264k tets, multigrid + PDE filter |
|:---:|:---:|
| ![coarse](images/Bracket_full_coarse_mesh.png) | ![fine](images/Bracket_full_fine_mesh.png) |
 
### Multiple load cases and torsion
 
A real bracket sees more than one load. The GE jet-engine bracket challenge specifies four: vertical, horizontal, 42° from vertical, and a torsion. The 3D version uses the Phase 6 weighted sum, with one change that matters a lot:
 
```
c = Σᵢ wᵢ · cᵢ / cᵢ⁽⁰⁾            cᵢ⁽⁰⁾ = case i's compliance at iteration 0
```
 
Dividing by each case's starting compliance makes every term begin at exactly 1, so w = 1 really means equal importance. Because compliance is quadratic in the load (c = FᵀK⁻¹F), the load *magnitude* cancels out of cᵢ/cᵢ⁽⁰⁾ entirely. A torque of 5,000 lb·in and one of 1.0 give the same design, and only the weights set importance. All four cases share one K per iteration, so they share one multigrid setup, the iterative version of factorizing once. Four load cases cost barely more than one.
 
**Angled loads.** `surface_load` pushes along one axis, so a 42° pull is applied by superposition: T·sin 42° in x plus T·cos 42° in y, both on the half of the hole facing the full pull direction.
 
**Torsion.** A smooth pin is a hinge, so it cannot carry torque about its own axis. A torque about a perpendicular axis rotates the pin rigidly, which pushes one end of the hole up and the other down: a **force couple** with zero net force. The rigid rotation makes the bearing load linear along the pin, and setting its moment equal to the applied torque gives
 
```
q(z) = 12M(z − z_c) / W³ = M(z − z_c) / I,      I = W³/12
```
 
which is σ = My/I from beam bending, turned sideways. Each half of the couple should push with 1.5M/W = 0.750; the code gives 0.752. On the first attempt, the discrete couple carried a stray net force of about 4% of each half's push on the fine mesh, because the triangles aren't mirror images front to back. One scale factor cannot satisfy two conditions (zero net force *and* moment = M), so each half gets its own, found from a 2×2 linear system. After that the net force is exactly zero.
 
| Compliance | Up only | 3 cases | 4 cases (+ torsion) |
|:---|:---:|:---:|:---:|
| Up | **4.954** | 5.580 | 5.571 |
| Horizontal | — | 3.112 | 3.260 |
| 42° | — | 4.377 | 4.509 |
| Torsion | — | — | 12.135 |
 
Every case improved about 11–13× from its starting value, and none was ignored. "Up" costs about 12.6% when the bracket also has to handle the others. That's unavoidable: the single-load run already found the best possible design for "up", and the multi-load design is just another allowed layout. The 3-case design came out lopsided, and superposition explains it: the 42° load is "up" plus "+x", which *adds* tension in the legs behind the pin and partly *cancels* it in the legs in front. Compliance itself can't tell left from right, since c(−F) = c(F). Torsion then pulled material out along the full length of the pin, building a **torsion box**, because resistance to a couple grows with the cube of the spread.
 
![4 load cases](images/Bracket_full_4loads.png)
 
### Honest limitations
 
- **Compliance can't see buckling or stress.** The single-load bracket's legs are all in tension, which is fine. Under the sideways and angled loads, some legs go into compression, and the optimizer made those the *thinner* ones. Slender compression members are exactly where real parts buckle. Stress and buckling constraints need a more general optimizer than OC (MMA, planned).
- **The sensitivity filter is a heuristic.** It smooths dc, so OC isn't following the exact gradient. On the fine single-load bracket, compliance bottomed out at 4.9456 and crept back up to 4.954 while the design sharpened. A density filter, with the chain rule carried through, gives consistent gradients, which MMA requires.
- **Rigid supports.** Fixed hole walls are stiffer than real bolts and create stress singularities at their edges. Keep rings keep the design region away from them, but stress values right at a support aren't meaningful.
- **No overhang constraint in 3D yet.** The Phase 6 printability filter is 2D and layer-by-layer; the 3D designs here aren't checked for self-support.
### Running Phase 7
 
```bash
cd phase7-mesh-input
 
# 2D, any triangle mesh
python mesh_mbb.py 0.05             # unstructured MBB -> mbb.msh
python optimize_mesh.py mbb.msh
 
# 3D tetrahedron
python check_tet.py                 # rank 6, six rigid-body modes
python mesh_mbb3d.py 0.05           # thin-slab MBB, quarter model
python optimize3d.py mbb3d.msh
 
# bracket: checks on the coarse mesh first
python check_surface_load.py        # hand calc: 2, 2.667, 2.667, 0.667
python mesh_bracket3D.py 0.12       # ~39k tets -> bracket.msh
python optimize_bracket.py bracket.msh          # single load, direct solver
python check_fast_solve.py bracket.msh          # multigrid vs spsolve
python check_pde_filter.py bracket.msh          # PDE vs neighbor-list filter
python check_torsion.py bracket.msh             # pure couple: zero net force, moment M
 
# then the fine mesh
python mesh_bracket3D.py 0.06       # ~264k tets
python optimize_bracket_fine.py bracket.msh     # single load
python optimize_bracket_multi.py bracket.msh    # 4 load cases
```
 
Requires `gmsh`, `meshio`, and `pyamg` (`pip install gmsh meshio pyamg`).
 
---
 
## Phase 8: Benchmark — the GE Jet-Engine Bracket Challenge
 
In 2013 GE posted a jet-engine mounting bracket online and challenged anyone to make it lighter. Roughly 700 entries came in; the top designs were printed in titanium and load-tested, and the winner (M Arie Kurniawan) cut the mass by more than 80%. Researchers at MIT later cleaned 381 of the entries and simulated every one under GE's four load cases in Altair OptiStruct, publishing the meshes and full results as the **SimJEB** dataset.
 
That makes it the hardest honest test available for this project: a real aerospace part, real loads, a commercial solver's answers to check against, and a field of human designs to compare with. This phase uses it twice — first to validate the solver, then to score my optimizer against the winner.
 
**Headline:** my solver reproduces OptiStruct on the winning bracket to 0.00% across 139,330 nodes, and at exactly the winner's mass my optimized design is **1.5–2.3× stiffer in all four load cases**. Its peak stress is not yet proven under yield (see below), which is what the stress constraints in Phase 9 are for.
 
![GE bracket, optimized](images/ge_hero.png)
 
### The problem
 
| | |
|:---|:---|
| Material | Ti-6Al-4V (E = 113.8 GPa, ν = 0.342), yield 903 MPa (131 ksi) |
| Supports | four bolts, modeled as rigid (fixed) |
| Load cases (applied separately, at the clevis pin) | 8,000 lbf vertical · 8,500 lbf horizontal · 9,500 lbf at 42° from vertical · 5,000 lb·in torsion |
| GE's criterion | lightest design with no yielding in any load case |
 
Under that criterion, the SimJEB data reproduces the competition result: of the 381 designs, 147 stay under yield in all four cases, and the lightest of those is the winner (design 566, 345 g, peak 865 MPa). (These stresses come from linear elements, which [read low in thin walls](#the-winner-under-the-same-check).)
 
### Validation against OptiStruct
 
The SimJEB paper doesn't list the load magnitudes or directions, so I recovered them from the published results. Superposition gives a clean test: if the 42° load is GE's 9,500 lbf split into vertical and horizontal parts, the 42° displacements must equal a·(vertical) + b·(horizontal) with a = 9500 cos 42° / 8000 = 0.8825 and b = 9500 sin 42° / 8500 = 0.7478. Using the average pin displacements from the dataset, that combination reproduces the 42° case to three digits in both directions — confirming GE's magnitudes, the direction of the horizontal load, and that the reference model is linear.
 
The interfaces are modeled the way SimJEB modeled them: every bolt-hole node fully fixed, and each pin load shared equally among all pin-hole nodes (an RBE3-style connector). Torsion is spread with the bolt-group formula, fᵢ = M (ẑ × rᵢ) / Σ|rⱼ|² — each node pushes perpendicular to its arm, in proportion to its distance from the center.
 
Running my tetrahedral element and multigrid solver on the winner's own mesh (645,498 tets) and comparing with OptiStruct at **every one of its 139,330 nodes**:
 
| Load case | Max \|u\|, mine | Max \|u\|, OptiStruct | Whole-field difference |
|:---|:---:|:---:|:---:|
| Vertical | 1.5040 mm | 1.5040 mm | 0.00% |
| Horizontal | 1.0642 mm | 1.0642 mm | 0.00% |
| 42° | 0.7140 mm | 0.7140 mm | 0.00% |
| Torsion | 0.6185 mm | 0.6195 mm | 1.93% |
 
All four cases solve in about two minutes on a laptop. The three force cases match exactly; the remaining 1.9% on torsion comes from how the moment is distributed over the pin nodes (the exact weighting inside the commercial connector), not from the element or the solver. The winner's compliance from this validated model sets the scores to beat: **38,062 / 22,041 / 18,838 / 8,741 N·mm**.
 
### Optimizing GE's design envelope
 
GE also published the allowed design space, which is simply the original 2 kg bracket. Its geometry (a STEP file, via the open-source Dolfiny project) is meshed in Gmsh at 2.5 mm, about 199k tets. The envelope already excludes the clevis gap and the bolt-head clearance pockets, so no void regions are needed: space that isn't meshed can never receive material. The four bolt bosses and a 4 mm ring around each pin hole are locked solid (keep), so the interfaces survive.
 
The optimizer is the Phase 7 pipeline unchanged: four normalized load cases, multigrid solver, PDE filter (rmin = 7.5 mm — three elements, well above GE's 1.27 mm minimum wall), and the same loads used in the validation. The volume fraction is set so the part has **exactly the winner's volume**, 77,102 mm³ (16.6% of the envelope). It converges in 52 iterations (about 23 minutes) to an **arch**: a solid block around the clevis lugs at the crown, with curved legs sweeping down to each pair of bolts and triangular openings between them.
 
### Scoring it like a real part
 
A density field is not a part. To compare fairly, the result is turned into geometry and re-analyzed the way MIT analyzed the human designs:
 
1. density sampled onto a 0.75 mm voxel grid, zero outside the envelope (so the surface always closes)
2. marching cubes at the iso-level that encloses **exactly 77,102 mm³** — equal mass by construction
3. Taubin smoothing (alternating shrink and inflate steps, so the surface smooths without losing volume)
4. a watertight STL — a printable file. It follows GE's design space, so it is no longer in this repository; `rescore_smooth.py` makes it again from GE's data
5. re-meshed with 411k quality tets (TetGen, ~1 mm) and re-solved with the validated loads and supports
![From envelope to printable part](images/ge_pipeline.png)
 
| Load case | Mine (N·mm) | Winner (N·mm) | Ratio | Compliance reduction |
|:---|:---:|:---:|:---:|:---:|
| Vertical | 20,009 | 38,062 | 0.53 | 47% |
| Horizontal | 14,306 | 22,041 | 0.65 | 35% |
| 42° | 11,569 | 18,838 | 0.61 | 39% |
| Torsion | 3,883 | 8,741 | 0.44 | 56% |
 
At 345 g, the same mass as the winner, the optimized bracket is **1.5–2.3× stiffer in every load case**. The ratios on the coarse optimization mesh were slightly better (0.41–0.57); re-meshing finely removed the over-stiffness of coarse linear tets, and the advantage held.
 
![Winner vs optimized, same mass](images/ge_vs_winner.png)
 
The two designs answer different questions. The winner keeps a broad, plate-like base that spreads material over the whole footprint; the optimized part concentrates the same 345 g into a few direct load paths — a solid block where all four loads enter at the clevis, and legs running straight to the bolts.
 
**Stress tells a more careful story.** Measured away from the supports and the pin (more than 3 mm from any interface node — the winner's peaks also all sit in the body of the part), the peak von Mises stress came out at 832 MPa in one run and 940 MPa in another, both in the horizontal case, against a yield of 903 MPa and the winner's 865 MPa. Compliance reproduced to about 1% between those runs; the peak did not.
 
Zooming in on the peak (in the 940 MPa run) explains why. It sits on the edge of a **1–2 mm pinhole** through a thin wall at the lug–body junction — an artifact of thresholding, where the optimized density dipped just below the cut level. A small hole in a loaded plate concentrates stress roughly threefold, and its exact size and shape change from run to run, which is why the peak moved while compliance didn't. More than 5 mm from that spot, the highest stress in the same load case is about **650 MPa**, roughly 28% under yield; in the other cases the remaining peaks sit at the edge of a bolt seat (up to about 750 MPa), the zone where the rigid-support model is least trustworthy.
 
![Stress, with the pinhole hot spot](images/ge_stress.png)
 
That 650 MPa is a diagnosis, not a result: masking a hot spot is not the same as removing it, and a printed part would keep the pinhole. Two fixes follow. The geometry pipeline should remove sub-millimeter holes and slivers before scoring (a minimum-feature cleanup), and the optimizer itself should be told about stress, so the design never relies on luck at a thin junction. The second is Phase 9.
 
Compliance minimization makes a part stiff, but it never looks at peak stress. The winner was designed for the opposite goal — minimum mass under a stress limit — which is why it leaves stiffness on the table. So the defensible claim today is the stiffness one; beating the winner on GE's own criterion is the Phase 9 target.
 
### Honest limitations
 
- **Geometry cleanup.** Thresholding can leave small pinholes and thin slivers that act as stress concentrators; they should be removed before stress is scored.
- **Stiffness, not GE's criterion.** The comparison above is at equal mass on compliance. Beating the winner on GE's own terms means a lighter part with a guaranteed margin under yield — the goal of Phase 9.
- **Support singularities.** The raw peak stress (about 1,900 MPa) sits exactly on the edge of the fully fixed bolt seats. A perfectly rigid support creates a theoretical stress singularity there, which grows with refinement rather than converging, so stress is reported away from the interfaces.
- **Manufacturability isn't checked.** No overhang constraint in 3D yet, and the 1.27 mm minimum wall is satisfied only because rmin is much larger.
- **Data licensing.** SimJEB data (ODC-By) and the GE geometry (GrabCAD, non-commercial) are not redistributed here; the scripts expect them in `phase8-ge-benchmark/data/`.
### Running Phase 8
 
```bash
cd phase8-ge-benchmark
# data/: 566.vtk, 566.csv (SimJEB, Harvard Dataverse); ge_bracket_rotated_nonds.step (Dolfiny)
python validate_566.py        # solver vs OptiStruct on the winning design
python mesh_ge.py 2.5         # GE envelope -> ge_envelope.msh
python optimize_ge.py         # 4-case TO at the winner's mass (~25 min)
python rescore_smooth.py      # smooth STL -> fine re-mesh -> compliance + stress vs the winner
```
 
Requires `pyvista` and `tetgen` in addition to the Phase 7 packages.
 
---
 
## Phase 9: General Optimizer and Stress Constraints
 
The OC update used through Phase 8 solves one problem: minimize compliance with the volume fixed. It redistributes a set amount of material and relies on two facts about that problem: there is a single volume constraint, met by bisecting one multiplier, and adding material never increases compliance, so the gradient is never positive. GE's real question, the lightest part that doesn't yield, breaks both. Mass becomes the objective, peak stress becomes the constraint, and adding material in one place can raise the stress somewhere else. This phase replaces OC with the **Method of Moving Asymptotes** (Svanberg, 1987), adds a consistent density filter, and builds a stress constraint whose gradient is verified against finite differences. Then it poses the GE bracket the way GE did.
 
**Headline:** under the same solver and the same scoring rule, the stress-constrained GE bracket is **387 g with a 481 MPa peak**, against the winner's **345 g and 847 MPa**: 12% heavier, 43% lower peak stress, and about twice as stiff in every load case.
 
### MMA
 
A plain tangent-line model of compliance is useless to minimize: it falls forever, so the minimizer jumps as far as it can, into the region where the line is most wrong. MMA instead approximates each function with reciprocal terms, q/(ρ − L) for decreasing functions like compliance and p/(U − ρ) for increasing ones like volume, matched to the true value and slope at the current design. With L = 0 the approximation of a 1/ρ function is exact, which is why this form suits structures. The asymptotes L and U bracket every variable and act as a built-in, per-element move limit: they pull in (×0.7) for elements that oscillate and push out (×1.2) for elements moving steadily.
 
Because the approximation is separable, each element's update is closed-form, ρ = (U + sL)/(1 + s) with s = √(λp/q), and the multiplier λ is found by bisection on the volume. That is the same structure as OC, which turns out to be a special case of this family. The general version (`mma_constrained.py`) splits every gradient into its positive part (into p) and negative part (into q), so the objective and the constraint can each have slopes of either sign. That is what lets the optimizer add or remove material as needed, and removing mass is exactly what drives the stress up to the limit.
 
**Validation:** on the 2D MBB beam with identical sensitivities, MMA reaches **c = 202.41 against OC's 202.77** (0.18%) with the same topology.
 
### Density filter
 
MMA takes gradients literally, and the Phase 5 sensitivity filter is a heuristic: its smoothed gradient isn't the derivative of anything, which showed up as elements bouncing at the move limit long after compliance had settled. The density filter instead runs the physics on filtered densities, ρ̃ = Wρ, and chains the gradient back exactly with the transpose, ∂c/∂ρ = Wᵀ ∂c/∂ρ̃. Forward with W, backward with Wᵀ: the same structure as backpropagation. Because the filter is linear, the filtered volume is exactly (WᵀV)·ρ, so MMA needs no changes. A dot-product test, (Wx)·g = x·(Wᵀg) for random vectors, confirms the transpose to machine precision.
 
Averaging over the radius r_min is what prevents checkerboards and mesh dependence: it sets a minimum feature size in millimeters, independent of the mesh. The price is gray edges. MMA with the density filter gives c = 212.3 on the same problem, about 5% higher and grayer, because member edges are blurred over the filter radius. Removing that gray band is the first job of Phase 10.
 
### Stress constraints
 
The requirement is "every element's von Mises stress ≤ σ_lim". Three ideas turn that into something an optimizer can use:
 
1. **Relaxation.** An almost-empty element still reports the stress of solid material at its strain, so a void element could block the whole design (the "singular optimum" problem). The constraint uses σ_e = ρ̃_e^q σ_vm,e with q = 0.5, so stress fades with density and gray material can't hide or invent stress.
2. **Aggregation.** Hundreds of thousands of separate constraints would each need their own adjoint solve. A p-norm, σ_PN = (Σ σ_e^P)^(1/P) with P = 8, folds them into one smooth function that approaches the max as P grows. For several load cases the per-case p-norms are combined with one more p-norm.
3. **Correction.** A p-norm with P = 8 is not the true max, so each iteration rescales it by c_k = max σ_e / σ_PN (damped between iterations) so that the constraint the optimizer sees tracks the real peak.
 
The gradient needs one adjoint solve per load case, K λ = ∂σ_PN/∂u, reusing the stiffness matrix and multigrid preconditioner from the forward solve. Verified against central finite differences:
 
| Check | Worst relative error |
|:---|:---:|
| 3D von Mises matrix M3 vs the formula | 1.0e-14 |
| 3D: ∂σ_PN/∂u | 2.8e-9 |
| 3D: ∂σ_PN/∂ρ, full chain (filter, relaxation, adjoint) | 2.7e-5 |
| 2D: ∂σ_PN/∂ρ, elements with large slopes | ~1e-7 |
 
In 2D, elements with tiny slopes (around 1e-3, against a p-norm around 100) disagree by up to about 1e-2. That disagreement is round-off in the finite difference, not the adjoint: perturbing all elements along a random direction instead of one element at a time gives agreement to about 1e-6.
 
### 2D benchmark: the L-bracket
 
The L-bracket is the classic stress test because its re-entrant corner concentrates stress, and a stiffness-optimized design keeps material right up to that corner. Aluminum (E = 70 GPa), 200 N on the free arm, limit 200 MPa (a 1.4 safety factor on 6061-T6's ~275 MPa yield), 14,856 triangles.
 
| Design | Volume | Compliance | Peak von Mises |
|:---|:---:|:---:|:---:|
| A: minimize volume s.t. peak stress ≤ 200 MPa | 0.311 | 206.7 | **200 MPa** |
| B: minimize compliance at A's volume | 0.311 | 187.3 | 350 MPa |
 
At the same volume, the stiffness design is 10% stiffer but 75% over the stress limit. It runs a straight member along the top edge right into the re-entrant corner, and the peak sits exactly there. The stress design drops that member and leaves the corner with angled members instead, so no load path turns sharply at the corner. It gives up a little stiffness for a part that meets the limit everywhere.
 
![Stress-constrained vs stiffness-optimized L-bracket](images/stress_vs_compliance.png)
 
### The GE bracket, posed as GE posed it
 
```
minimize   mass
subject to peak von Mises ≤ σ_lim   in all four load cases
```
 
Same envelope, loads, supports and validated solver as Phase 8. The limit is σ_lim = 706 MPa, a 1.28 safety factor on the 903 MPa yield. Stress is measured on design elements more than a set distance from any bolt or pin node. Fully fixed bolt seats and a pin load shared out as nodal forces are idealizations that create artificial stress singularities right at the interfaces. A constraint on an artifact can never be satisfied, so those elements are left out. Every result is re-scored on a smooth, re-meshed part (h = 1 mm), with the peak reported more than 3 mm from any interface.
 
| Run | Optimizer mesh | Mass | Peak >3 mm (fine mesh) | Compliance vs winner (ver/hor/dia/tor) |
|:---|:---|:---:|:---:|:---:|
| 650 MPa, 5 mm exclusion | uniform 2.5 mm | 390 g | 782 MPa | 0.44–0.61× |
| 706 MPa, 5 mm exclusion | uniform 2.5 mm | 368 g | 1,020 MPa | 0.46–0.66× |
| 650 MPa, mirror-symmetric | uniform 2.5 mm | 405 g | 966 MPa | 0.43–0.60× |
| 706 MPa, bolts 3 mm / pin 5 mm | uniform 2.5 mm | 400 g | 547 MPa | 0.42/0.58/0.51/0.50 |
| 706 MPa, bolts 3 / pin 5 | 1 mm near bolts (347k tets) | 401 g | 511 MPa | 0.42/0.58/0.50/0.54 |
| **706 MPa, bolts 3 / pin 3 (final)** | **1 mm near bolts and pin (392k tets)** | **387 g** | **481 MPa** | **0.43/0.60/0.53/0.52** |
 
The final run converged in 127 iterations (about 4.2 hours, with checkpoint and resume). At the end, the optimizer's own peaks are 614 / 706 / 545 / 627 MPa, so the horizontal case is the one holding the design.
 
![Final GE bracket, peak von Mises over the four load cases](images/ge_ref2_stress.png)
 
The red rings at the bolt bosses are the support singularity, inside the 3 mm exclusion. Everywhere else the part sits under about 480 MPa.
 
### What the runs taught
 
1. **Set the exclusion distance in element sizes, not millimeters.** A singular spike smears over one or two elements. On the uniform 2.5 mm mesh, a single element in the 3–5 mm band next to a fixed bolt read about 30% high (706 MPa coarse against about 550 MPa fine). Refining the mesh near the interfaces is what made the optimizer's stresses agree with the fine re-score.
2. **One element can hold the whole design hostage.** The p-norm with its correction factor enforces the single largest element. In one run, every element read 572 MPa or less except one gray sliver near the pin (ρ = 0.86, 5.2 mm from the pin) at 706 MPa, and the whole design stopped there.
3. **With a singularity, the maximum sits on the edge of the exclusion zone.** Stress keeps rising toward the bolt, so the largest measured stress is always the one closest to the cutoff. In the final run, all ten highest-stress elements have centroids 3.0–3.2 mm from a bolt, just above the washer face. The optimizer thins material right up to the line it was told to measure from. The reported peak therefore depends on where that line is drawn, which is a modeling choice. The real fix is better joint modeling (washer contact, bolt preload), not a cleverer cutoff.
 
### Scoring the winner by the same rule
 
Phase 8 compared against the winner's published 865 MPa, which comes from OptiStruct on MIT's mesh. For a fair comparison the winner is scored here with the exact rule used for my designs (`score_566.py`): the same solver, nodal averaging, and distance from the bolt and pin nodes.
 
| Case | Peak, my solver | Peak, OptiStruct | Difference | Peak at >0 / 3 / 4 / 5 mm (mine) |
|:---|:---:|:---:|:---:|:---:|
| Vertical | 717 | 680 | +5% | 717 / 717 / 717 / 717 |
| Horizontal | 684 | 686 | −0.3% | 684 / 684 / 684 / 684 |
| 42° | 510 | 510 | 0% | 510 / 510 / 510 / 501 |
| Torsion | 847 | 865 | −2% | 847 / 847 / 847 / 847 |
 
> Both columns are too low. With quadratic elements and nested meshes the winner's peak is 1,229 MPa: see [Phase 10](#the-winner-under-the-same-check).

Two results come out of this. First, the stresses now match OptiStruct too, not just the displacements (Phase 8); the remaining few percent come from element type and stress averaging. Second, the winner's peaks do not depend on the cutoff at all. Its thick bolt bosses keep the stress at the joints low, so its 865 MPa is a real member stress, not a support artifact.
 
| | Mass | Peak, same solver and rule | Stiffness |
|:---|:---:|:---:|:---:|
| Winner (design 566) | 345 g | 847 MPa | 1× |
| Phase 9 final | 387 g | 481 MPa | 1.7–2.3× stiffer |
 
The Phase 9 design trades 12% more mass for a 43% lower peak and roughly double the stiffness. A fair mass-for-mass verdict would need equal peak stress, which means sweeping σ_lim.
 
### Honest limitations
 
- **Gray material.** The density filter leaves a gray band where intermediate densities count fully toward mass but carry little load (stiffness goes as ρ³). It hides a large share of the margin; Phase 10 removes it with projection.
- **The cutoff decides where the peak goes.** See finding 3. The optimizer measures element-centroid stress and the re-score measures nodal stress on smoothed geometry. On the steep curve next to a singularity those differ, so the two agree well in the body of the part and less well at the cutoff.
- **Joint modeling.** Bolts are modeled as fully fixed seats. Real joints have washers, friction, contact and preload, which spread the load and make the stress at the joint finite.
- **Run time.** The final GE run takes about four hours on a laptop.
 
### Running Phase 9
 
```bash
cd phase9-mma
python check_density_filter.py           # dot-product test for the transpose
python optimize_mma.py                   # OC vs MMA vs MMA + density filter on the MBB beam
python check_stress_grad.py              # 2D stress gradient vs finite differences
python check_stress_grad_3d.py           # 3D: M3, d/du and the full d/drho chain
python mesh_lbracket.py 1.0
python optimize_stress.py lbracket.msh   # stress-constrained vs stiffness-optimized L-bracket
 
cd ../phase8-ge-benchmark
python mesh_ge.py 2.5 1.0                # GE envelope, refined to 1 mm at bolts and pin
python score_566.py                      # the winner scored by our rule
cd ../phase9-mma
python optimize_ge_stress.py             # GE: min mass s.t. 706 MPa (~4 h)
cd ../phase8-ge-benchmark
python rescore_smooth.py 1.0 ../phase9-mma/ge_stress_result.vtu   # smooth STL, fine re-mesh, re-score
```
 
---
 
## Phase 10: Crisp Designs and Nested Stress Checks

Phase 9's bracket was 387 g with a 481 MPa peak, but much of it was gray material: intermediate densities that can't be printed, cost mass in proportion to their density, and carry little load (stiffness goes as ρ³). This phase makes the design crisp (Heaviside projection), protects the bolted joints, and then asks a harder question than any earlier phase: **is the reported peak stress actually converged?** Answering it took a new check: a nested mesh-convergence study at every hot spot, run on the part's true smooth surface. That check turned out to have a blind spot of its own.

**Headline:** the optimizer's design weighs **254 g, 26% less than the winning entry (345 g)**. The STL made from it here is **not shown to stay below the 706 MPa design limit**: the best check computes up to 696 MPa, with an upper bound of 760 MPa. The `caldera` package has since made a part from the problem file alone: **284.5 g, 17% less than the winner, with a verified peak stress of at most 650.6 MPa**. It meets every limit when its bolts are held as in GE's design space, at the walls of the holes and at the flat rings around them. Held at the walls only, like the winner, it misses its limit at one bolt by 5% (630.4 of 600 MPa): see [Two ways to hold the bolts](#two-ways-to-hold-the-bolts). The 254 g design passes too, once its surface is drawn anew and repaired: 268.4 g, at most 660.8 MPa. But it needs the rings more: held at the walls only, it misses the limit near the bolts by 14% (686.2 of 600 MPa). See [Two sound parts](#two-sound-parts). The same check gives the winner 1,229 MPa: see [The winner under the same check](#the-winner-under-the-same-check).

> **Correction, 23 December 2026.** This page used to claim a verified peak stress of at most 682 MPa. That claim is withdrawn. The check behind it reads too low in thin walls: see [Why the 682 MPa claim is withdrawn](#why-the-682-mpa-claim-is-withdrawn).

> **Correction, 25 December 2026.** This page used to say that the winner was checked with the same supports as my own parts. It was not. My parts are held at the walls of their bolt holes **and** at the flat rings around them, the winner at the walls only. The comparisons with the winner in Phases 8 and 9 have the same difference.

![Phase 10 GE bracket, peak von Mises over the four load cases](images/ge_phase10_stress.png)

### Heaviside projection

The density filter blurs every edge. Projection sharpens the filtered density back toward 0 or 1:

```
ρ̄ = [tanh(βη) + tanh(β(ρ̃ − η))] / [tanh(βη) + tanh(β(1 − η))]
dρ̄/dρ̃ = β [1 − tanh²(β(ρ̃ − η))] / [tanh(βη) + tanh(β(1 − η))]
```

The chain is ρ → filter → ρ̃ → projection → ρ̄ → physics, and the gradient flows back through both steps. `check_heaviside.py` checks the endpoints, the midpoint and the derivative against finite differences (errors 1e-10 to 1e-9 for β = 1 to 64). The full stress chain matches finite differences to within 5e-7.

Three things had to be learned the hard way:

1. **Projection multiplies MMA's step.** MMA limits the step in ρ, but the projection's steepest slope, (β/2)·coth(β/2) ≈ β/2, amplifies it. At β = 32 a 0.05 step in ρ becomes about 0.8 in ρ̄, across a steep band only 4/β = 0.125 wide, so MMA's local model is useless. Without a fix, the L-bracket collapsed to 0.9% volume. Dividing the move limit by the steepest slope brings the largest step in ρ̄ back to 0.05.
2. **β above 8 oscillates on stress problems.** At β = 16 the L-bracket's volume swung between 0.19 and 0.23 for hundreds of iterations, so continuation stops at β = 8.
3. **Gray material was hiding the margin.** On the L-bracket, projection cut the printable volume by 25% (0.316 → 0.237) at the same thresholded peak (188 → 190 MPa). On the GE bracket it cut mass by 40% (387 → 233 g).

### Protecting the joints

With projection, the optimizer thinned material right up to the 3 mm line around each bolt where stress stops being measured, and the fine-mesh peak sat exactly there. Rather than move the cutoff, which only changes the measurement, two rules protect the joints:

- **A solid ring** in the 3 mm zone the stress rule can't see (industry calls this "non-design space").
- **A lower allowable, 600 MPa, from 3 to 10 mm around each bolt.** It's applied as a weight w = 706/600 on those elements' stress, so the single 706 MPa limit becomes w·σ ≤ 706 there. Because w is a constant, the gradient is just w times the old one.

Bolted joints are where fatigue cracks usually start, so this is where the margin belongs. Protecting them cost 19 g (233 → 252 g).

### A better stress check

The fine-mesh re-score from Phase 9 turned out to have four problems. Each was found by a check and fixed:

| Problem | How it showed | Fix |
|:---|:---|:---|
| Decimation left sliver triangles | Nodal peaks of millions of MPa on the pin bore | Even re-triangulation (ACVD) plus MeshFix; worst triangle quality 0.007 → 0.34 |
| The mesh-size setting was ignored | h = 0.7 and h = 1.0 gave the same mesh | Explicit TetGen switches |
| Fresh re-meshes scatter about ±5% | Four meshes of one STL gave hor 783–851 MPa | Nested refinement (below) |
| A faceted surface has no converged peak | The raw peak climbed at every refinement (p < 0) | Refine onto the true smooth surface (below) |

**Nested refinement by submodeling.** For each hot spot, a 6 mm ball of elements is cut out, its boundary held at the full part's displacements, and every tet split into eight at its edge midpoints, three times (h ≈ 0.94 → 0.47 → 0.23 mm). Displacements converge as h², stress only as h¹ (derived by Taylor expansion; second order at an element's center). So the boundary was taken to carry almost no error, which is [wrong in thin walls](#why-the-682-mpa-claim-is-withdrawn). Each level contains the previous one exactly, which is what Richardson extrapolation needs:

```
2ᵖ = [σ(h) − σ(h/2)] / [σ(h/2) − σ(h/4)]
σ* = σ(h/4) − [σ(h/2) − σ(h/4)] / (2ᵖ − 1)
```

On the unrefined ball the study reproduces the full solution to 1e-11.

**Refining onto the true surface.** The STL is about 95,000 flat triangles, and every inward crease between two of them is a tiny re-entrant corner, a weak stress singularity. Splitting tets keeps those creases, so the raw peak kept climbing at every level, and convergence tracked the sharpest crease near each hot spot. The fix: the part's real surface is the level set f = t of the smoothed density (blurred over 1 mm). Every surface node, of the STL and of each refinement level, is moved onto it by Newton steps along the gradient:

```
s = (t − f(x)) / |∇f(x)|²,     x ← x + s·∇f(x)
```

With that, the raw peak converges at the derived rate. Same hot spot, same refinement (horizontal case):

| Refinement | Stress by level (MPa) | Increments | p |
|:---|:---|:---|:---:|
| Split tets only (flat facets kept) | 522 → 558 → 592 | +36, +34 | 0.08: no converged value |
| Split, then snap onto the true surface | 522 → 558 → 576 | +36, +18 | **1.00**, σ* = 594 |

### Calibrating the optimizer against converged stresses

The optimizer works on a mesh with 2–3 mm elements, which under-reads stress in thin walls and at tight curvature. It's corrected by a per-element factor κ_e = (converged stress nearby) / (coarse stress), applied the same way as the joint weight and checked against finite differences (error 4.7e-7).

- **Round 1** calibrated against the 1 mm mesh. But the nested study then found a spot the 1 mm mesh had ranked only second, at 595 MPa, that converges to 838 MPa: the 1 mm mesh itself reads up to 30% low.
- **Round 2** calibrates against the **converged** values, separately for each load case. A single factor shared across cases had over-corrected: it would have pushed torsion to 967 MPa at a spot where torsion really converges to 569.

These converged values come from the same kind of check, so in thin walls they are too low as well.

The re-optimization reached 254 g after 30 iterations, with the design changing 0.011 per step, just above the 0.01 tolerance.

### Result of the nested checks

**These numbers are kept as a record. They no longer support a claim about the peak**, because the balls were held at displacements, which reads low in thin walls. The next section has the corrected values.

**Which spots.** The 5 highest spots per load case on the 1 mm mesh, plus every spot flagged in earlier rounds: 23 locations. Each one is checked in all four load cases, because a stress concentration is geometric and a spot found in one case can matter in another: 92 checks with a 6 mm ball. The slowest spots were rerun with a 3.5 mm ball and a fourth level (h ≈ 0.12 mm), and the top 2 per case with a 3 mm ball as a cross-check (a smaller ball measures a smaller region, so its peaks come out the same or lower): 136 checks in all. A ball that reaches a bolt seat holds the seat at the global displacements (exactly zero on a fixed bolt), and still reproduces the global solution to 1e-12.

**How each check becomes a number.** Each check gets an error band, Roache's grid convergence index (GCI), the standard way to report a mesh-convergence study:

```
upper = σ(h/4) + Fs·|σ(h/4) − σ(h/2)| / (2ᵖ − 1),     Fs = 1.25
```

It's the Richardson extrapolation plus a 25% safety factor on the extrapolated error. p is clamped to [0.5, 1]. Below 0.5, 1/(2ᵖ − 1) explodes: p = 0.01 turned one 359 MPa spot into 2110 MPa. Above 1 is faster than the derived rate, so it's noise. The peak is then the largest upper bound over all 136 checks.

| Worst checks | Ball | Stress by level (MPa) | p observed | σ* | Upper bound |
|:---|:---:|:---|:---:|:---:|:---:|
| Torsion, crown | 6 mm | 588 → 603 → 622 | irregular | 670 | 682 |
| 42°, near the pin lug | 6 mm | 578 → 593 → 615 | irregular | 665 | 678 |
| Vertical, near the pin lug | 6 mm | 522 → 563 → 591 | 0.55 | 651 | 666 |
| Torsion, crown (same spot) | 3.5 mm | 588 → 602 → 621 → 633 | 0.68 | 653 | 658 |
| Torsion, lower web | 6 mm | 564 → 616 → 631 | 1.83 | 645 | 649 |
| Horizontal, crown | 6 mm | 519 → 555 → 580 | 0.55 | 633 | 646 |

| | Mass | Peak stress | Compliance vs winner (ver / hor / dia / tor) |
|:---|:---:|:---:|:---:|
| Winner (design 566) | 345 g | 847 MPa on one 1 mm mesh ([nested: 1,229 MPa](#the-winner-under-the-same-check)) | 1 |
| **Phase 10** | **254 g** | 696 MPa computed, upper bound 760 MPa (force-loaded cuts; limit 706) | 0.71 / 1.02 / 0.85 / 1.13 |

The part is watertight, a single body with no degenerate triangles: [ge_bracket_254g.stl](phase8-ge-benchmark/ge_bracket_254g.stl). `check_stl.py` makes a 30,000-triangle copy of it for CAD (`--light 30000`).

![Phase 10 GE bracket](images/ge_phase10_part.png)

### Why the 682 MPa claim is withdrawn

Each ball was held at the displacements of the whole part, solved with linear tets of about 1 mm. A linear tet has one constant strain, so it cannot follow a wall that bends, where the strain changes from tension on one side to compression on the other. A wall only one or two elements thick comes out too stiff and bends too little. The ball is then held at a bend that is too small, and refining inside it converges neatly to the stress of that small bend. Nothing in the ball shows the mistake.

A test case makes it visible: a plate with a hole, bent, two elements through its thickness. Held at displacements, the ball reads 192 → 175 → 180 MPa and looks settled. The right answer is about 286 MPa.

There are two independent remedies. One loads the cut with forces instead of holding its displacements. The other keeps the displacements, but takes them from a model of the whole part with quadratic elements, which can bend (`caldera/verify.py`). Both were run on the 254 g part:

| | Checks | Highest stress computed | Largest upper bound | Checks over 706 MPa |
|:---|:---:|:---:|:---:|:---:|
| Displacements of linear elements (withdrawn) | 136 | 633 MPa | 682 MPa | 0 |
| The same on a second, independent mesh | 92 | 647 MPa | 677 MPa | 0 |
| **Cuts loaded with forces** | 88 | **696 MPa** | **760 MPa** | 4 |
| **Displacements of quadratic elements** | 92 | **706 MPa** | **747 MPa** | 1 |

The withdrawn number can be reproduced on another mesh, so the method was wrong, not the mesh. The two corrected ones agree: at these spots the part sits at the limit, not safely below it.

The second and the last row use the 23 spots of the earlier check. Left to pick its own on a finer mesh, the new checker found three more:

| Place | What is there | Stress on finer and finer meshes |
|:---|:---|:---|
| (−60, −47, 26) | a stray pinhole, about 1.5 mm wide | 961, 1273, 1630, 2085 MPa (vertical) |
| (−86, −29, 37) | a sharp dent | 583, 946, 1266 MPa (torsion) |
| (−125, −37, 18) | a sharp dent | 843, 1009, 1251 MPa (vertical) |

These values never settle, because the STL has a sharp inside edge at each of the three, and stress at such an edge has no finite value. So for the STL as published, **no peak stress can be stated at all**. The table above says what the part does away from these flaws. They are flaws of the surface, about a millimetre in size, and the next version of the part has to be made without them.

### Two sound parts

The `caldera/` package made two parts for the same problem. The first starts from the stored density of the 254 g design, without optimizing again. The second starts from the problem file alone. Both are designed with a margin of 5%: the optimizer and the repairs aim at 670 MPa, and at 570 near the bolts. The finished parts are judged by the full limits. The verifier chose the hot places itself.

| | Mass | Verified peak stress (limit 706 MPa) | Near the bolts (limit 600 MPa) | Near the bolts, held at the hole walls only | Thinnest wall (1.27 mm needed) | Openings |
|:---|:---:|:---:|:---:|:---:|:---:|:---:|
| 254 g design, new surface, repaired in two rounds | 268.4 g | at most 660.8 MPa | at most 540.5 MPa | **at most 686.2 MPa: misses by 14%** | 1.39 mm | 6 + 1 |
| **New design** | **284.5 g** | **at most 650.6 MPa** | **at most 511.2 MPa** | **at most 630.4 MPa: misses by 5%** | **1.40 mm** | 6 + 3 |

Six openings belong to the design space, the others are the optimizer's. Held as in GE's design space, both parts meet every limit. Held at the hole walls only, both miss the limit near the bolts. The 254 g design is the lighter one. It went through this phase's long chain of optimizations, and here it only got more material where it was too hot. The new design comes from one command. It is stiffer and has more room near the bolts. Its first finished part (281.1 g) missed its limits by 12%, at a bolt. The optimizer was told the measured stress and went on for 56 steps, and the second part passes.

Why the margin? An earlier new design without one had 265.3 g and ended right at its limit. The check first gave it at most 676 MPa and, after four corrections of the surface and the check, 712 of 706.

The 254 g design weighs 268.4 g as a sound part, for three reasons. The solid zones around bolts and pin were blurred by the filter, and really solid they weigh 4.8 g more. Bringing thin walls and narrow gaps up to their minimum takes 2.0 g, and the repairs 7.2 g.

```bash
caldera run examples/ge_bracket.yaml                                                      # the new design: an hour and a half
caldera run examples/ge_bracket.yaml --design phase10-printability/ge_jk3_rho.npy         # the 254 g design: an hour and a half
```

### Two ways to hold the bolts

In GE's design space the bolt faces are the walls of the four holes **and the flat rings around them**, up to 8 mm from the axis. On the winner, SimJEB marks the walls only. So my parts are held on 488 mm² per bolt and the winner on 255 mm². Stress is not read closer than 3 mm to a support, so on my parts this unread zone also reaches 3 mm farther out. The same new part, checked both ways:

| New design, 284.5 g | Held at the walls and the rings | Held at the walls only, like the winner |
|:---|:---:|:---:|
| Highest stress (limit 706 MPa) | at most 650.6 MPa | at most 682.4 MPa |
| Near the bolts (limit 600 MPa) | at most 511.2 MPa | **at most 630.4 MPa: misses by 5%** |

Which column is right depends on the washers. One that is stiff, 16 mm wide and pressed on hard holds the ring as well, a loose one does not. So "meets every limit" is true for the first column only.

### Brackets for pulls that are not quite straight

None of GE's four load cases pushes along the pin, so the optimizer leaves nothing there to carry such a force. If each load tilts by 5°, that is a side force of only 9% of it, and the 284.5 g bracket misses its limit by 20%. GE's winner has the same weakness. So I designed two more brackets from the problem file alone. They keep GE's four loads and the stiffness limits, get every pull twice more, and are held at the walls of the bolt holes only, like the winner:

- `examples/ge_bracket_side5.yaml`: with a side force of 5% of the pull, towards one end of the pin and towards the other. **It misses its limit by 0.7%, without any tilt**: at most 711.3 of 706 MPa. Until 27 December this page said that it meets every limit (at most 699.5 MPa). The verifier that said so was wrong. It has 296.9 g. It stays a miss, decided on 30 December 2026: the next one weighs 1.1 g more and does its job better.
- `examples/ge_bracket_tilt5.yaml`: with the pull tilted by 5°, towards one end and towards the other. **It meets every limit**: at most 679.2 of 706 MPa, near the bolts at most 550.3 of 600 MPa. It has 297.9 g, 13% less than the winner. **This is the bracket for real loads** (decided on 30 December 2026). Before it is printed, its three flat pits have to be filled and the part checked again.

| Bracket | Bolts hold | Mass | Allowed tilt | As planned: part, bolts | Tilted by 5° | Tilted by 10° |
|---|---|---|---|---|---|---|
| Contest version | walls and rings | 284.5 g | **1.4°** (not 1.7°) | 651, 512 | **844**, 527 | **1122**, 539 |
| Contest version | walls | 284.5 g | none: it misses a limit without any tilt | 683, **631** | – | – |
| Repaired 254 g design | walls | 268.4 g | none: it misses a limit without any tilt | 691, **687** | – | – |
| New: 5% side force | walls | 296.9 g | none: it misses a limit without any tilt | **712**, 546 | **847**, 558 | **963**, 567 |
| New: 5° tilt | walls | 297.9 g | **6.0°** (not 6.3°) | 663, 547 | 687, 560 | **808**, 577 |
| GE's winner | walls | 343.3 g | none: it misses a limit without any tilt | **1234**, **759** | **2267**, **790** | **2005**, **822** |

Highest stress, at most, in MPa: in the part (limit 706) and closer than 10 mm to a bolt (limit 600). This table takes GE's four loads only. The two new brackets were designed for more, and under all of those they read 712, 549 (side force) and 680, 551 (5° tilt). **Bold**: over the limit. "Allowed tilt" is the largest angle at which the part passes both stress limits when every load may tilt towards *any* side, for torsion the axis of the moment. The verifier checked that angle, and the next one that fails.

![Mass against the tilt of the loads that each GE bracket allows](images/ge_tilt.png)

**For 13.4 g more, the loads may tilt by 6° instead of 1.4°**, and the bolts need to hold the walls of the holes only. Details: [ROBUSTNESS.md](break-testing/ROBUSTNESS.md).

### The winner under the same check

Phases 8 and 9 took the winner's peak from a mesh of 0.9 mm with linear elements. The next check gives the winner the same study as my own parts: the same loads, the same rule for the bolts and the same verifier. Its supports are the walls of its bolt holes, without the rings (see above). Highest stress in MPa, more than 3 mm from bolts and pin:

| Load case | Linear elements (OptiStruct, SimJEB's mesh) | Quadratic elements, the same mesh | Nested meshes |
|:---|:---:|:---:|:---:|
| Vertical | 680 | 803 | 960 |
| Horizontal | 686 | 858 | 998 |
| 42° | 510 | 641 | 748 |
| Torsion | 865 | 1,077 | **1,229** |

The published 865 MPa is too low, for the same reason as my own 682 MPa. The wall at that spot is 2.4 mm thick, less than three elements, and so few linear elements cannot follow it when it bends. Quadratic elements can: they read 1,077 MPa there on the very same mesh, and the nested meshes 1,172 MPa. The highest value, 1,229 MPa, sits at another spot in the same load case. The published stress there is 719 MPa.

The last column leaves out 61 spots where SimJEB's triangles form a sharp inside corner. The calculated stress there still grows by up to 24% from the third mesh to the fourth and does not settle. Leaving them out favors the winner. It also means that its 1,229 MPa is the highest stress computed at the other spots and not an upper bound. (The first frozen verifier, of 25 December, named only 12 of them, and the one before it 3.)

| | Mass | Peak stress | Compliance vs winner (ver / hor / dia / tor) |
|:---|:---:|:---:|:---:|
| Winner, SimJEB's model | 343.3 g | 1,229 MPa computed, no upper bound | 1 |
| 254 g design, new surface, repaired in two rounds | 268.4 g | at most 660.8 MPa | 0.62 / 0.88 / 0.74 / 0.92 |
| **New design** | **284.5 g** | **at most 650.6 MPa** | 0.58 / 0.79 / 0.70 / 0.82 |
| **New design, held at the hole walls only, like the winner** | **284.5 g** | **at most 682.4 MPa** | 0.62 / 0.87 / 0.74 / 0.87 |

The last row is the fair comparison. Held in the same way, the new design has 17% less mass than the winner and a little over half its peak stress, and it is stiffer in all four load cases. Near the bolts, both miss my limit of 600 MPa: the new design with at most 630.4 MPa, the winner with at most 737.0.

Three things this does **not** say:

- **That the winner would break.** 1,229 MPa is above the yield strength of 903 MPa, but only in a linear model. In a real part the metal yields at such a spot and hands the load to its surroundings. GE printed ten finalists and loaded them with 8,000 to 9,500 lbf: [one of them failed, the others went on to the torsion test](https://www.ge.com/news/reports/jet-engine-bracket-from-indonesia-wins-3d-printing). Mine have not been printed or tested.
- **That GE's judges would agree.** They chose by stiffness, weight and tests, not by this check.
- **That the winner weighs 345 g.** That is SimJEB's cleaned model at 4.47 g/cm³ (343.3 g as the verifier meshes its surface). GE's article gives 327 g, and the new design is 13% lighter than that.

```bash
python examples/ge_winner.py                 # makes the three files below from SimJEB's design 566, which is not in this repository
caldera verify results/ge_winner/winner.stl results/ge_winner/winner.yaml          # half an hour, 14 GB of memory
```

### Honest limitations

These are about the STL as published, `ge_bracket_254g.stl`.

- **The peak stress is not confirmed.** The upper bound of 760 MPa is above the 706 MPa limit (see above).
- **Some spots converge slowly or irregularly** (observed p from −0.4 to 0.7). The GCI band with p ≥ 0.5 covers slow convergence, not divergence. One torsion spot at 475 MPa still gains about 30 MPa per level; at that rate it would reach 706 only after 8 more halvings, with elements under a micron, far below the scale of a printed surface.
- **Screening missed three spots.** Hot spots were picked from the 1 mm mesh's ranking plus earlier rounds' spots. That mesh is too coarse to show the pinhole and the two sharp dents listed above. Closing the pinholes is therefore a matter of strength, not only of looks.
- **Not yet printable to GE's rules.** The thinnest wall is 1.03 mm on 0.03% of the surface (GE's minimum is 1.27 mm), and 3 small stray holes remain. The two parts above have neither problem.
- **The model:** bolts as fully fixed seats, the pin load shared equally across its nodes, linear elastic, static loads only. No fatigue yet.

### Running Phase 10

```bash
cd phase10-printability
python check_heaviside.py                     # projection: endpoints, midpoint, derivative
python optimize_stress_heaviside.py check     # full chain vs finite differences
python optimize_stress_heaviside.py           # L-bracket: filter only vs projected
python ge_joint.py                            # GE, protected joints (warm start: the Heaviside run)
# correction from the converged hot-spot stresses, then re-optimize
python compute_kappa_spots.py ge_jk1_rho.npy ../phase8-ge-benchmark/watch_round1.json kappa1.npy kappa3.npy
KAPPA=kappa3.npy WARM=ge_jk1_rho.npy TAG=ge_jk3 python ge_joint.py

cd ../phase8-ge-benchmark
python -c "from rescore_smooth import make_part; make_part('../phase10-printability/ge_jk3_result.vtu', h_vox=0.4, blur=1.0)"
TOP_K=5 WATCH=watch_round1.json python submodel_converge.py ge_jk3_smooth_b1.stl 6 3 ge_jk3_smooth_b1_field.vti
python summarize_verification.py ge_bracket_254g_spots_R6.json ge_bracket_254g_spots_R3p5_4lev.json ge_bracket_254g_spots_R3.json
python check_stl.py ge_bracket_254g.stl --light 30000
```

In PowerShell, set the options first, e.g. `$env:TOP_K=5; $env:WATCH="watch_round1.json"`.

## Tech Stack
 
- **Python 3.11**
- **NumPy** -- array math, linear algebra
- **SciPy** -- sparse matrices, sparse direct solvers, KD-trees
- **Matplotlib** -- visualization
- **Gmsh** + **meshio** -- geometry, meshing, and mesh I/O (Phase 7+)
- **pyamg** -- algebraic multigrid preconditioning (Phase 7+)
- **PyVista** + **TetGen** -- isosurfaces, smoothing, and re-meshing for STL export (Phase 8+)
- **ParaView** -- 3D visualization of results
(Later phases will add PyTorch and further optimization libraries.)
 
---
 
## License
 
MIT -- see [LICENSE](LICENSE).