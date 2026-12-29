# Heat report, 29 December 2026

The optimizer can now design a part for force and heat together. Everything here is calculated, nothing is tested. Pull requests: #12 (gradient, H3) and #13 (parts, H4), both open.

## What does not work, or is not proven

1. **No part with heat is verified.** The verifier does not know heat and stays frozen. A heated part is solved on two meshes instead and called "checked, not verified" in the log, the report and `summary.json`. What is compared
   with a limit is the finer reading plus all of its change from the coarser one. That is enough if every mesh at least halves the error, and two meshes cannot show that.
2. **Task 0 is not done.** The queue was still running (29 December, 14:45, `tilt_study.py ge_tilt5 pin allowed`), so its folders were left alone, and steps 2 and 3 of "Left, in this order" are open.
3. **A design is warmer than its part**, because grey elements conduct less than they weigh: 60 °C as a design, 49 °C as a part. `caldera run` learns that from round to round. Without it the part would be heavier than it has to be.
4. **Stress is not judged within 3 mm of a surface that is held or loaded**, as in the verifier. The readings there are above the limit of 140 MPa: 185 MPa for the bracket for force and heat, 211 MPa for the one for the force alone. The supports are
   rigid and the bearing pressure is an assumption, so neither number says much about a real bolt or bearing.
5. **One known test fails here with 2 threads:** `test_a_problem_file_becomes_a_part_that_meets_its_limits`, 8.25 g instead of 7.78 g. The code from before the heat work gives the same 8.247590292608594 g.
6. **The hand problem cannot tell which heat term is missing.** Both are 18 there. The finite differences can. I read its S = 1 as a spring of 1 beside the element, please confirm.

## Task 1: the gradient (H3)

| Gate | Asked | Found |
|---|---|---|
| Your hand problem | T 2, u 0.875, s 1, lam 4, mu −3, slope 15, and −3 without the heat term | all of them |
| Finite differences: 5 responses, each with force, heat and both | 1e-6 | 1.6e-8 at worst. Two cells are zero by definition and exactly zero |
| Each of 8 terms left out | a test fails | each time, the gradient is 20% to 15,000% off |
| Without heat, against commit `2a16fb1` | the same to the last digit | the same bits: values, slopes, a whole preview, 6 steps on three parts |
| Hot and cold load cases, heat in the fingerprint of saved steps, `verify.py` | yes, yes, frozen | yes, yes, 0 lines changed |

**Conductivity of empty elements** (default 1e-6 of the material, plate with a limit of 80 °C). Too large a value makes the part look cooler than it is:

| Empty elements | 0.1 | 0.01 | 0.001 | 1e-4 | 1e-6 | 1e-9 |
|---|---|---|---|---|---|---|
| Mass | 5.10 g | 5.55 g | 5.59 g | 5.60 g | 5.60 g | 5.60 g |
| Real highest temperature | **89.8 °C** | 80.8 °C | 80.1 °C | 80.0 °C | 80.0 °C | 80.0 °C |

## Task 2: parts (H4)

**One small bracket, designed twice**, 6061-T6, four bolts at 20 °C. Both parts under the same 8 kN and 40 W, on meshes of about 60,000 and 480,000 quadratic tets. All values contain the last step from mesh to mesh:

| Designed for | Mass | Highest temperature (limit 50 °C) | Highest stress, warm (limit 140 MPa) | Highest stress, cold |
|---|---|---|---|---|
| the force alone | 37.1 g | **51.4 °C** (50.9, 51.1) | **198.5 MPa** (172, 185) | **141.0 MPa** (119, 130) |
| force and heat | 40.1 g | 48.2 °C (47.6, 47.9) | 135.7 MPa (134, 135) | 131.7 MPa (115, 123) |

3 g more for a third less stress. The temperature differs by only 3 °C: what the heat changes here is the stress. The limits are our own and were chosen so that both matter. For the cold case of the first part the verifier says 133.1 MPa,
so the simpler check is on the safe side there, by 6%.

![Both brackets under the same force and heat](images/heat_bracket.png)

**The heated plate with one cold spot.** The algorithm of [Liu and Tovar 2014](https://link.springer.com/article/10.1007/s00158-014-1107-x), section 6.3, and CALDERA on the same plate both give a trunk that branches out. At the same highest
temperature CALDERA needs 23% of the plate and theirs has 30%, but theirs minimizes the average temperature, so this is no contest. [Yan, Wang and Sigmund 2018](https://orbit.dtu.dk/en/publications/on-the-non-optimality-of-tree-structures-for-heat-conduction/)
show that such trees are not the best possible layout (only their abstract was read). As a part, with 25 hot pins and one cold bolt: 20.2 g, at most 77.2 °C
(limit 80) and 8 MPa.

![Published layout, ours, and the finished plate](images/heated_plate.png)

## Task 3: the review

The review was still running when this version was written.

## The piston

Not designed. [docs/PISTON.md](docs/PISTON.md) has the problem file that it will need. Missing are the inertia and the side force (yours), their load cases, a limit for the temperature, a stress limit that falls with the temperature, and
heat on the surfaces that the design itself makes. Without the last one no useful piston can come out: convection has no density in the gradient, so every surface that a fluid touches stays solid, and on this piston that is every surface.
