# Heat report, 29 December 2026

The optimizer can design a part for force and heat together. Every number is calculated, none is tested. Pull requests, both open: #12 (gradient, H3) and #13 (parts, H4).

> **30 December: the numbers of the parts below are out of date.** They are from 29 December. All three parts were designed again with the final code, and the numbers moved, but no verdict did. Old and new follow here once the cause is known. See "Continue here" in [STATUS.md](STATUS.md).

## What does not work, or is not proven

1. **No part with heat is verified.** The verifier does not know heat and stays frozen. A heated part is solved on two meshes and called "checked, not verified". What is compared with a limit is the finer reading plus all of its
   change from the coarser one. Two meshes cannot show that this is enough.
2. **Task 0 is not done.** The queue still runs (at 19:33 it was at `final_numbers.py ge_side5`), so its folders were left alone. Steps 2 and 3 of "Left, in this order" are open.
3. **Stress within 3 mm of a held or loaded surface is not judged**, as in the verifier. (Since 30 December it is on surfaces that carry nothing but pressure, branch `pressure-read`. The bracket has a force, so its numbers stay.) Readings there pass the limit of 140 MPa: 186 MPa in the bracket for force and heat, 211 MPa in the one for the force alone.
4. **Two known tests fail, both already before the heat work.** On this computer `test_a_problem_file_becomes_a_part_that_meets_its_limits` with 2 threads (8.25 g instead of 7.78 g, the same to the last digit with the old code), and on GitHub's Linux computer
   `test_a_ball_around_a_hot_smooth_place_does_not_hide_a_corner` (its repair is PR #8). On GitHub's Windows computer all 728 fast tests pass. The gate that compares with the old commit is skipped there, and it passes here. On this computer `test_pipeline` was not finished: one of its tests takes 10 GB, and the queue needs them.
5. **My mistakes.** The first version of #13 had two tests that fail with the suite's normal 2 threads; I had only run them with 4. They pass now with 1, 2 and 4, and the limits are the same.
   My first repair of the check said at most 177 MPa at the corner of a cooled pad, and I believed it because three meshes agreed. Very fine meshes end at about 186. And at 15:01 a test of mine took 10.8 GB beside the queue for four minutes. The queue survived it.
6. **Confirmed by Dexter on 30 December:** S = 1 in the hand problem is a spring of 1 beside the element, as it was read here.

## Task 1: the gradient (H3)

| Gate | Asked | Found |
|---|---|---|
| Your hand problem | T 2, u 0.875, s 1, lam 4, mu −3, slope 15, and −3 without the heat term | all of them |
| Finite differences: 5 responses, each with force, heat and both | 1e-6 | 1.6e-8 at worst |
| Each of 8 terms left out | a test fails | each time, the gradient is 20% to 15,000% off |
| Without heat, against commit `2a16fb1` | the same to the last digit | the same bits, up to a whole run with the frozen verifier |
| Hot and cold load cases, heat in the fingerprint of saved steps, `verify.py` | yes, yes, frozen | yes, yes, 0 lines changed |

**Empty elements** conduct a millionth of the material. From 1e-4 downwards that choice changes nothing (5.60 g, 80.0 °C). With 0.01 the part really gets 80.7 °C instead of 80, and with 0.1 it gets 89.8 °C.

## Task 2: parts (H4)

**One small bracket, designed twice**, both under the same 8 kN and 40 W, bolts at 20 °C, on about 60,000 and 480,000 quadratic tets. In brackets: the two readings.

| Designed for | Mass | Highest temperature (limit 50 °C) | Highest stress, warm (limit 140 MPa) | Highest stress, cold |
|---|---|---|---|---|
| the force alone | 37.1 g | **51.4 °C** (50.9, 51.1) | **198.8 MPa** (172, 185) | **141.3 MPa** (119, 130) |
| force and heat | 39.9 g | 48.2 °C (47.7, 47.9) | 136.2 MPa (134, 135) | 119.7 MPa (110, 115) |

2.8 g more for almost a third less stress. The temperature differs by only 3 °C. The limits are our own, chosen so that both matter. The verifier says 133.1 MPa where the check says 141.3 MPa, so the check is stricter by 6%.

![Both brackets under the same force and heat](images/heat_bracket.png)

**The heated plate with one cold spot.** The algorithm of [Liu and Tovar 2014](https://link.springer.com/article/10.1007/s00158-014-1107-x), section 6.3, and CALDERA both give a trunk that branches out. At the same highest temperature CALDERA
needs 23% of the plate and theirs 30%, but theirs minimizes the average temperature, so this is no contest. Such trees are not the best possible layout
([Yan, Wang and Sigmund 2018](https://orbit.dtu.dk/en/publications/on-the-non-optimality-of-tree-structures-for-heat-conduction/), only the abstract was read). As a part with 25 hot pins: 20.2 g, at most 77.2 °C (limit 80) and 8 MPa.

![Published layout, ours, and the finished plate](images/heated_plate.png)

## Task 3: the review

The subagent could not break the gradient, its gates, the results without heat or the closed forms. In task 2 it found 13 points, and I found four more during the repairs. All are repaired ([the list](docs/HISTORY.md#the-review-of-the-heat-work-29-december-2026)). The worst:

| Found | Before | Now |
|---|---|---|
| A gas hotter than the temperature limit switched that limit off | 117 to 140 °C, limit 80 °C | 79.7 °C |
| The check was too low where a cooled surface ends on a flat face or in a hollow. The heat flux is infinite there | "at most" 150 MPa and 73 °C. Very fine meshes end at about 186 MPa and 78 °C | at most 216 MPa and 88 °C: the change counts 2.4 or 3.8 times, and 4.4 times at the corner of a pad. Where two given temperatures meet, the check says "no bound" |
| A ball joint on more than 100,000 elements | the check broke off at 2.3e-10, needed is 1e-10 | 6e-12, needed is still 1e-10 |

## The piston

Not designed. [docs/PISTON.md](docs/PISTON.md) has the problem file that it will need and what is missing: the inertia and the side force (yours), their load cases, a temperature limit, a stress limit that falls with the temperature, and cooling on surfaces
that the design itself makes. Without that last one, every surface that a fluid touches stays solid, and on this piston that is every surface.
