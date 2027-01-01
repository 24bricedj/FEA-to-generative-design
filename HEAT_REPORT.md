# Heat report, 29 December 2026, parts made again on 30 December

The optimizer can design a part for force and heat together. Every number is calculated, none is tested. The work is in the pull requests #12 (gradient, H3) and #13 (parts, H4), and `release-1` contains both.

## What does not work, or is not proven

1. **No part with heat is verified.** The verifier does not know heat and stays frozen. A heated part is solved on two meshes and called "checked, not verified". What is compared with a limit is the finer reading plus all of its
   change from the coarser one. Two meshes cannot show that this is enough.
2. **The same problem file does not always give the same part.** Another number of threads gives another part, and so does a run that was stopped and started again. The bracket for force and heat came out between 39.9 and 40.4 g, always within its limits. See "Old and new" below.
3. **Stress within 3 mm of a held or loaded surface is not judged**, as in the verifier. (Since 30 December it is on surfaces that carry nothing but pressure. The bracket has a force, so this changes nothing for it.) Readings there pass the limit of 140 MPa: 174 MPa in the bracket for force and heat, 216 MPa in the one for the force alone.
4. **Two tests failed before the heat work already.** `test_a_problem_file_becomes_a_part_that_meets_its_limits` failed on the mass of the small plate (8.25 g with 2 threads, the limit is 7.78 g). The limit stays, and that one check is now marked as a known open point (finding 56).
   `test_a_ball_around_a_hot_smooth_place_does_not_hide_a_corner` failed on GitHub's Linux computer only. PR #8 repairs it.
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
| the force alone | 37.0 g | **51.6 °C** (51.0, 51.3) | **204.1 MPa** (175, 189) | 138.3 MPa (123, 131) |
| force and heat | 40.4 g | 46.7 °C (46.2, 46.4) | 127.3 MPa (124, 126) | 116.5 MPa (113, 114) |

The bracket for the force alone misses both limits as soon as it gets warm. 3.4 g more give more than a third less stress. The temperature differs by only 5 °C. The limits are our own, chosen so that both matter. For the force alone the verifier says 135.0 MPa where the check says 138.3 MPa.

![Both brackets under the same force and heat](images/heat_bracket.png)

**The heated plate with one cold spot.** The algorithm of [Liu and Tovar 2014](https://link.springer.com/article/10.1007/s00158-014-1107-x), section 6.3, and CALDERA both give a trunk that branches out. At the same highest temperature CALDERA
needs 23% of the plate and theirs 30%, but theirs minimizes the average temperature, so this is no contest. Such trees are not the best possible layout
([Yan, Wang and Sigmund 2018](https://orbit.dtu.dk/en/publications/on-the-non-optimality-of-tree-structures-for-heat-conduction/), only the abstract was read). As a part with 25 hot pins: 20.2 g, at most 77.2 °C (limit 80) and 9 MPa (limit 140).

![Published layout, ours, and the finished plate](images/heated_plate.png)

## Old and new

All three parts were designed and checked again from nothing on 30 December, with the final code (`release-1`, 16 threads). No verdict changed, and no limit or setting did.

| Part | | Mass | Highest temperature | Highest stress | Verdict |
|---|---|---|---|---|---|
| Bracket for the force alone, under force and heat | old | 37.11 g | 51.4 °C (limit 50) | 198.8 MPa (limit 140) | misses both limits |
| | **new** | 37.02 g | 51.6 °C | 204.1 MPa | **misses both limits** |
| Bracket for force and heat | old | 39.93 g | 48.2 °C (limit 50) | 136.2 MPa (limit 140) | meets its limits |
| | **new** | 40.43 g | 46.7 °C | 127.3 MPa | meets its limits |
| Heated plate | old | 20.24 g | 77.2 °C (limit 80) | 8.4 MPa (limit 140) | meets its limits |
| | **new** | 20.24 g | 77.2 °C | 8.6 MPa | meets its limits |

**No commit changed them.** The final check gives the three old parts exactly their old numbers. The parts themselves are different ones, for two reasons:

1. **The number of threads** (finding 41). The old parts were made with 4 threads, the new ones with 16. Sums in another order have another last digit, and after 95 iterations that is another part.
2. **Restarts** (finding 57). A round that had already finished did one more iteration each time its run was started again. That happened twice to the old bracket for force and heat, and once to the old plate.

With 4 threads and the same restarts, today's code makes all three old files again, byte for byte. In one go, 4 threads give 40.31 g for the bracket for force and heat, and 20.25 g for the plate. Both meet their limits. The restart is not repaired, because that changes the optimizer. A published part is made in one go, in an empty folder.

The layouts of Liu and Tovar's plate above and the study on empty elements are not made again. They come from the optimizer alone, and the check has no part in them.

## Task 3: the review

The subagent could not break the gradient, its gates, the results without heat or the closed forms. In task 2 it found 13 points, and I found four more during the repairs. All are repaired ([the list](docs/HISTORY.md#the-review-of-the-heat-work-29-december-2026)). The worst:

| Found | Before | Now |
|---|---|---|
| A gas hotter than the temperature limit switched that limit off | 117 to 140 °C, limit 80 °C | 79.7 °C |
| The check was too low where a cooled surface ends on a flat face or in a hollow. The heat flux is infinite there | "at most" 150 MPa and 73 °C. Very fine meshes end at about 186 MPa and 78 °C | at most 216 MPa and 88 °C: the change counts 2.4 or 3.8 times, and 4.4 times at the corner of a pad. Where two given temperatures meet, the check says "no bound" |
| A ball joint on more than 100,000 elements | the check broke off at 2.3e-10, needed is 1e-10 | 6e-12, needed is still 1e-10 |

## The piston

Not designed. [docs/PISTON.md](docs/PISTON.md) has the problem file that it will need and what is missing: the gradient of the acceleration load (inertia and side force are derived since 31 December), a temperature limit, a stress limit that falls with the temperature, and cooling on surfaces
that the design itself makes. Without that last one, every surface that a fluid touches stays solid, and on this piston that is every surface.
