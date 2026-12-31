# Flaws found in the verifier

Found on 24 December 2026 while `caldera/verify.py` was frozen. **Flaws 1, 2 and 3 were fixed on 25 December**, each with tests that failed before the fix
(`tests/test_verify.py`, `tests/test_pipeline.py`, `tests/test_report.py`). Flaw 4 is as it was. Below each flaw: what it was, then what was changed.
**Flaw 5 was found on 27 December and is fixed on the branch `verifier-2`, flaws 6 to 14 are fixed on the branch `verifier-3`.** Flaws 8 and 9 came out when the rules for the third verifier were tested on shapes with a known answer, flaws 10 to 14 when a second reader tried to break it. **Open are flaws 15 to 20.** Flaw 19 has a case on a real part since 30 December. Flaws 16 to 19 come from a second attack on the frozen file. Among them are sharp corners that are called settled, and for that case Dexter's rule is to stop and report. So none of them is repaired.

**The third frozen verifier, 27 December: commit `3209b09`, fingerprint `c64a0c045416`.** Its numbers go to `results/verifier-3/`, and `old_and_new.py` puts them beside those of the second one. All numbers here are calculated, not tested.
On shapes whose exact stress is known (`known_shapes.py`, 53 shapes on two random meshes each). GitHub's Linux computers made other meshes of the same shapes, two of each sharp one and one of each smooth one:

| | Third verifier | The same on Linux's meshes | Second verifier, on part of the shapes |
|---|---|---|---|
| Sharp corners, slits, pits and tapers called settled | 0 of 46 | 0 of 46 | 3 of 30, and in the reviewer's runs the shapes of flaws 10 to 13 |
| Smooth fillets, necks and cavities called rising | 0 of 60 | 0 of 30 | 0 of 49 |
| Highest bound below the exact highest stress | 0 of 60 | 0 of 30 | 4 of 49 |
| Bound of a named place below its exact stress | 0 of 341 | 0 of 170 | 121 of 324, by up to 14% |
| Highest bound over the exact stress | 1.005 to 1.042 | 1.003 to 1.061 | 0.999 to 1.065 |

**The second frozen verifier, 27 December: commit `1f65532`, fingerprint `4dac341a20e0`.** Its numbers are in `results/verifier-2/`, those of the first one in `results/final/` and `results/tilt/`.

**The first frozen verifier, 25 December: commit `2f7c1dd`.** The fingerprint of this `caldera/verify.py` is `9ca5e5a6d5b5` (the first 12 digits of its SHA-256, with LF line ends). Every final number is
stored with it (`final_numbers.py`). Besides the three fixes there is one change that only saves time: load cases that peak side by side share the ball for their fourth mesh. With ten load cases
one place needed up to six of them. Beside the peak, the last step changes by at most 0.3% of the stress (measured on a round cavity, with a test).

## The rules for the third verifier

Written on 27 December 2026 **before its code**, after Dexter's yes to both repairs of flaw 6. They were tested on shapes whose exact stress is known (`tests/known_answers.py`: a groove with the cross-section of a
parabola, a round cavity, sharp corners from 225° of steel to a slit), and never on a bracket of this project before the file was frozen.

What has to come out:

1. **A true sharp inside corner and a slit count as rising.** The exact stress is infinite there. That also holds when a smooth place next to it is hotter. If one is ever called settled, the work stops.
2. **A smooth fillet or cavity settles,** also when its ball ends on the way up to a hotter place.
3. **Fewer load cases never give a worse verdict.** So nothing that one load case has found may help or harm another one.
4. **The bound contains the exact stress,** at the place that is named and for the whole part.

How:

- **A ball has to have its highest value inside.** If a node next to the highest value is not read because it is too close to the cut, the stress may still climb outside. A place in doubt then gets a new ball around this value, with as many
  meshes, up to twelve times. Only a ball with its highest value inside may answer for the place. If the way up leads to where such a ball has read the stress already, its answer counts. If there is none, the first answer stands, and no
  smaller ball is asked: it would read the neighbour. (First it was three times. That was too few for a groove of 18 mm radius: a smooth place was called rising.)
- **The fifth mesh comes from the ball of the fourth** (2.5 elements), not from one of 1.6 elements, where often nothing is left to read. If it would get more than three million tets (15 GB), the smaller ball is taken as before.
- **A sharp inside fold gets a reading of its own:** the highest value within a quarter of an element of it, besides the highest value of everything else in the ball. A ball may now move away from a corner, so the corner must not depend on where the
  highest value lies. This was not in the proposal. Rule 1 needs it.
- **Every bound pays for the stiffness of the whole part.** Its elements are coarse, and across a hollow surface its flat faces leave slivers of steel that the part does not have. So it moves too little, and every ball hangs on its displacements. The
  ball measures how much that is: the energy that it holds on its first mesh over that on its third one, times the safety factor of 1.25. The curved surface is also only known at the nodes, so a ball with a curved surface gets another 0.3%. The first part is
  derived, the second is measured. Neither was in the proposal. Rule 4 needs them.

Added after the review of the first candidate (`912972785073`, never used for a number), each with a test that failed before:

- **At a sharp fold nothing settles,** whatever the meshes show (flaw 12). A fourth mesh is still calculated, to say how high the stress is at least.
- **What is sharp shows in the surface:** an inside fold of more than 35°, as before. One of 15 to 35° if both sides are flat (flaw 13). And the point of a pit, where the surface rises by more than 18° on all sides (flaw 11).
- **The search goes on at cool folds** until none is left whose stress could reach 60% of the highest one or of the limit. At a fold three finer meshes can add a factor of 2.8, not only 1.4 (flaw 10). As soon as one such place without a bound is known, more of them change nothing.
- **A bound needs steps that get smaller** (flaw 11). The band takes for granted that each step is at most 0.71 of the one before. If the readings are slower than that, the band is now as wide as they say. If a step is more than 0.87 of the one before, and more
  than half a percent, there is no bound. Before, only a last step that was the largest of all was called rising.
  (The second candidate, `aa0313ee697e`, gave no bound from 0.71 on. Then a smooth place on the small plate of the tests counted as rising, with 10.83, 11.00, 11.12, 11.23, 11.33 MPa and steps of 0.8 times the one before. That breaks rule 2, so it was changed before the file was
  frozen. None of the shapes with a known answer had shown it.)
- **A search that was broken off meets no limit** (flaw 14).

All of this looks harder at a place. Nothing lowers the bar. The price: a part with a sharp inside corner above 60% now always misses, also if it is only pulled along the corner. A round inside corner with a radius below about one element counts as sharp, as before. More places need a
fourth or fifth mesh, and the bounds are a little higher.

**One fast test fails with the frozen file, and a second one failed on Linux until 28 December.** No limit was changed.

- The small plate of `tests/test_end_to_end.py` meets its limit but is often too heavy. The test allows 7.78 g, and on my computer it weighs 8.25 g. On GitHub the same code failed in 3 of 5 runs: with 8.25 g in two of three on Windows, with 8.68 g in one of two on Linux. All of them
  had the settings that should give every computer the same arithmetic. With the first verifier and these settings the plate passed 12 of 12 times. The wider bounds changed the repairs between the rounds, and those jump: with 3 threads and not 2 the same plate weighs 6.42 g here, and with
  the cure that `TWO_RUNS.md` proposes 6.27 g.
- `test_a_ball_around_a_hot_smooth_place_does_not_hide_a_corner` failed on Linux only. It demanded that the readings of a sharp corner rise by themselves, on one mesh. On Linux's mesh they read 40, 69, 91 MPa, and these steps look as if they get smaller. The verifier says "rises" because of the
  fold, on this mesh and on the seven others that I tried (first point of flaw 15).
  **Since 28 December the test demands the verdict,** as Dexter decided, and that the verifier sees the fold there. On six meshes made on Windows the readings alone look settled on four, for example 36.6, 64.6, 84.8 MPa, and the verdict is "rises" on all six. The test still fails if the verifier
  gives the folds no reading of their own, as the second one did, if it does not see them, or if it calls the place settled. What it no longer shows is a corner that rises by its readings alone.
  One more thing depends on the mesh and was not changed: the test also demands that the smooth place settles by its readings alone. On three of the six meshes a last step of 0.5 to 0.7 MPa in 102 counts as rising there. That errs on the safe side, but another version of the mesher could make this
  test fail again.

**The reviewer attacked the frozen file again and broke it** (flaws 16 to 19). Nothing has been changed since.

## 1. A very small hot place can be missed (the dangerous kind: it reads too low)

*Test:* a block with a hidden hole of 0.5 mm radius, where the whole part's mesh reads only 103 to 150 MPa and the true stress is above 230 (`tiny_cavity.py`, same shape, other random meshes).

| Places to start with, per load case | Missed on 24 December |
|---|---|
| 1 (the setting in the test) | 9 of 23 meshes |
| 3 (the setting in all real runs) | 0 of 21 meshes |

*Why:* the search ends when no unchecked place, times 1.4, can beat the worst one so far. Here the mesh reads 2 to 3.5 times too low, so 1.4 is not enough. And if the first
place gets a wide bound (176 to 247 MPa), the search ends early. This is why the test failed on Linux: another mesh, same flaw. The test now loads its original mesh from a file. Its checks are unchanged.

**Fixed.** The whole part's own solution shows where it says little: at the tiny hole the stress jumps from one element to the next by 18 to 129% of its value, elsewhere on the hot part by 2 to 18%.
So a place is only left out if its reading *plus twice that jump* stays below the worst one, and 1.4 times its reading as before. A place whose stress does not settle now counts with what was really read there, and no longer with its meaningless bound.

| 23 meshes, 1 place to start with | Old rule | New rule |
|---|---|---|
| Tiny hole missed | 7 | **0** |
| Places checked | 1 to 4 | 1 to 3 |

It is still an estimate. A hot place so small that the mesh does not even have a node there stays invisible.

## 2. A slit is called "settled", and it hides other corners

*Test:* SimJEB design 454 has a slit about 0.1 mm wide in its own surface (an inside edge of 160°). Four nested meshes read **792, 7,725, 7,261, 8,134 MPa**. The verifier reports "at most 10,828",
settled, `bounded = True`, without a note. The exact stress there has no bound. A second run gave the same.

*Why:* a place counts as rising only if its **last** step is the largest. Here the first was. It also ignores rising places below 60% of the highest value, so this false peak silenced real corners elsewhere in 454 that had reached 1,608 MPa and were still rising.

*Effect:* the part still fails, so nothing bad passes. But the number is meaningless and the true cause is not named. `_sharp_inside_corner` could see the fold; its answer is used only for places that already count as rising.

**Fixed.** Beside a sharp inside fold the burden of proof is turned around: a place only counts as settled if its readings show it, on at least four meshes, with a last step at most 0.71 times the one before.
Places without a bound are no longer held against each other, only against places that settle and against the limit. The repairs between two rounds and the table in the report follow the same rule.

## 3. "0 or low" can mean "not looked at"

When a part misses a limit, the search stops early. The other zone is then not fully searched, and the result does not say so. Our bracket at 10° shows 528 MPa near the bolts, less than the 589 at 5°. That is a gap in the search and not an improvement.

**Fixed.** Every limit has a search of its own: a place near the bolts is only held against other places near the bolts, and the search goes on until no unchecked one can beat them, also when another limit is missed.
A zone in which stress is read nowhere is named in the notes. If the search reaches its cap of 150 places, the note says where it is not complete.

## 4. Bounds beside sharp corners are very wide

On the winner, "at most 1,389" stands where 957 is computed. That errs on the safe side but makes comparisons between two designs hard. *Not changed.*

## 5. The verdict on one load case depended on the others

*Seen:* under ten load cases `ge_tilt5` and `ge_side5` met every limit. Under GE's four, which are among the ten, both missed one. Removing loads cannot make a part worse. It was the same part, the same mesh and the same
verifier, and the stiffness was the same to the last digit. So the script (`tilt_study.py`) was right and the verifier was wrong.

| Bracket | Place, load case | Judged under ten load cases | Judged under four of them |
|---|---|---|---|
| `ge_tilt5` | (-82, -23, 38), `vertical` | two meshes, then dropped: its bound of 668 MPa lay below the 671 of `diagonal left` at another place | 525, 527, 532, 537 MPa: rises, no bound |
| `ge_side5` | (-140, -32, 1), `diagonal` | 339, 344, 348 MPa in a ball around a hot place of `vertical right`: settles | 339, 337, 339, 342, 345 MPa in a ball around a hot place of `vertical`: rises, no bound |

*Why:* the search drops a place as soon as it cannot matter any more, and it held every place against the highest stress of all load cases together. A hotter load case ended the search early in the others. Load cases also shared their balls,
the stop of the equation solver, and the surfaces near which no stress is read.

**Fixed.** Every load case is judged as if it were the only one, and the part gets the worst of the answers. So the answer for one load case is the same whatever others there are, and fewer of them can never give a worse verdict. Six tests failed before
the fix (`tests/test_verify.py`, the first one is `test_fewer_load_cases_never_give_a_worse_verdict`). With one load case the new verifier gives the same numbers as the old one, to the last digit, on four small problems.

*What it costs:* time, because every load case has a search of its own (about ten minutes per load case on a GE bracket). And a place is no longer read by chance from the ball of another load case. So a rise that only such a ball had seen can be gone.
`old_and_new.py` marks every verdict that got better, and such a place needs a second look (`second_look.py`) before anybody uses the better answer.

*What came of it* (27 December, calculated): `ge_tilt5` misses under its ten load cases and under GE's four, both times at the place in the table: 545, 548, 554, 559 MPa under `vertical left`, and 525, 527, 532, 537 MPa under `vertical`.
`ge_side5` misses under its ten as well, but at another place and for another reason: see "One MPa decides" in flaw 6.

*The review:* a second reader who had not seen the work tried to break this. In 57 random parts with all 15 combinations of four load cases there was no contradiction with the new verifier, and 21 with the old one. One gap in the tests came out and is closed:
no test had noticed if all load cases together shared the cap of 150 places.

## 6. A rise that is none

`second_look.py` follows the stress at fixed points instead of taking the highest value in a ball. At both places of flaw 5, and at one more on `ge_side5`, the stress settles:

| Bracket, place | Highest value in the ball, mesh by mesh (1 to 0.06 mm) | At the hottest fixed point | Limit |
|---|---|---|---|
| `ge_side5`, `diagonal`, (-140, -32, 1) | 354.8, 357.1, 359.9, 362.3, 364.7 | 338.8, 338.0, 337.8, 337.7, 337.7 | 600 |
| `ge_tilt5`, `vertical`, (-82, -23, 38) | 524.6, 526.1, 530.9, 536.1, 537.5 | 512.5, 522.6, 527.4, 528.8, 529.1 | 706 |
| `ge_side5`, `diagonal left`, (-82, -52, 25) | 647.7, 647.4, 653.0, 657.5, 661.7 | 624.4, 643.4, 651.6, 654.3, 655.5 | 706 |

- **`ge_side5`: the edge of the ball.** The stress climbs towards a hotter place 3 mm away (364 MPa, it settles). So the highest value lies at the edge of what the ball reads, 0.04 to 0.4 mm from it, and every finer mesh has nodes closer to that edge.
- **`ge_tilt5`: it settles late.** The place is a smooth inside curve. The step from the fourth to the fifth mesh is only 1.4 MPa, in a ball of 2.5 elements. The verifier takes a ball of 1.6 elements for its fifth mesh, or stops after four.

**One MPa decides.** Both verifiers looked at (-82, -52, 25) on `ge_side5` under `diagonal left`, with four meshes. The first one read 640, 643, 647, 651 MPa and said that it settles. The second one reads 640, 643, 646, 650 MPa and says that it does
not. A place counts as rising when its last step is the largest, and here all steps are 3 to 4 MPa. It is the edge of the ball once more: a hotter place, which settles at 666 MPa (at most 671 of 706), is 2 mm away, and on the third and
the fifth mesh the highest value lies within 0.01 mm of the edge. At the hottest fixed point the steps shrink from 19 to 1.2 MPa. The bracket still counts as missing its limit, for the reason below.

These errors are on the safe side: a part is called unsafe although it may be fine. They were not changed at first, because a verifier that is repaired until a part passes is worth nothing. Two repairs were proposed:
a new ball around a highest value that lies at the edge, and a fifth mesh in the ball of 2.5 elements (1.9 million tets, 90 seconds and about 10 GB for each such place).

**Fixed on 27 December (`verifier-3`), after Dexter's yes to both.** The rules were written and tested first, see the top.

**The edge also did harm the other way.** The smaller ball for the fourth mesh sits on the highest value, so on the edge of the first ball, and reads what lies behind it. If that settles, the first place counted as settled too: it was cleared by its neighbour. At a round
cavity one place was given "at most 92.7 MPa" where the exact stress is 100. The highest place of the part was always looked at on its own, so no verdict on these shapes was wrong because of it. Now only a ball with its highest value inside may answer.

**The bounds are estimates, not proofs.** At (-82, -26, 37) on `ge_tilt5` the verifier says "at most 535 MPa" after three meshes. A fifth mesh reads 539, 0.7% more. A part that meets its limit by less than about 1% has not really shown that it does.

## 7. The largest error of the mesh counts for every load case

The verdict makes every stress larger by the error of the stiffness, and it takes the largest error of all load cases. So "the worst of the answers", as the first lines of `verify.py` say, is not exact. The review found 4 of 531 random parts that miss under
four load cases although they pass under each of them alone (limit 90.3 MPa, alone at most 90.2, together 91.9). This is on the safe side, and fewer load cases still never give a worse verdict. On `ge_side5` the largest error is 0.05%.

**Corrected on 27 December (`verifier-3`):** the sentence, not the rule. The first lines of `verify.py` now say that this one thing is shared.

## 8. A sharp corner in the shadow of a hotter smooth place (the dangerous kind)

*Test:* a smooth groove with 100 MPa at its bottom, and 2.5 mm behind it a square hole of 0.6 mm (`shadow` in `tests/known_answers.py`). The exact stress at the corners of the hole is infinite. The first two verifiers said "at most 103 MPa" on both meshes tried. With a
hole of 0.8 mm, 2 mm behind the groove, they said "at most 106 MPa" on one of two.

*Why:* a ball only gave its highest value. That lies in the groove, reads 102, 102, 102 MPa and settles. The corners in the same ball read 38, 64, 90 MPa. Nobody looked, and the whole ball counted as done.

**Fixed (`verifier-3`):** what lies at a sharp inside fold has a reading of its own in every ball. As before, such a corner counts from 60% of the highest stress or of the limit on.

## 9. Thin curved walls read too low

*Test:* a strut of 2 or 3 mm with a groove on both sides, bent (Neuber's deep notch), with elements of about 1 mm. Every ball reads 0.4 to 1.0% too little, however fine it is. On grooves in thick blocks up to 0.4%, and 4 of 45 such parts had a highest bound below the exact stress, by up to 0.1%.

*Why:* the whole part has flat faces. Across a hollow surface each of them leaves a sliver of steel that the part does not have, so the wall is too thick, and the cut of every ball moves too little.

The first candidate added the energy in these slivers, over the energy in the ball, and still leaned on the error of the whole part's stiffness. That is an average over the whole part. The reviewer made the same strut the arm of a heavy block, and the average fell from 1.2 to 0.05%:

| Wall, radius (mm), elements of 0.94 mm | Exact | Second verifier | First candidate | Third verifier |
|---|---|---|---|---|
| 0.6, 2 | 99.1 | 89.0 | 96.1, a limit of 98 "met" | no bound |
| 1.0, 3 | 99.7 | 96.4 | 97.7 | 100.6 |
| 1.5, 4 | 99.8 | – | 99.2 | 100.7 |

**Fixed (`verifier-3`):** every ball measures the energy that is lost from its first to its third mesh, see the rules at the top and question 26 in LEARNING.md.

## 10. A sharp corner far behind a hotter place is never looked at (the dangerous kind)

*Test:* a groove of 1 mm radius with 100 MPa, and 6 mm behind it a hole with 8 sharp corners. "At most 102.5 MPa, the limit of 110 is met", and none of the three places studied was at the hole. A ball there reads 41, 54, 66, 82 MPa, without an end. With a real radius of
0.02 mm at the corners the stress is 120 MPa, with 0.01 mm 150 (2D reference).

*Why:* the search only asked which places can beat the highest stress so far. But a place without a bound counts from 60% of it on. The second verifier did the same. **Fixed.**

## 11. The point of a drilled pit is called settled (the dangerous kind)

*Test:* a pit of 118° in a cube that is pulled both ways. On its point: 106, 127, 152, 177 MPa, "at most 255, the limit of 300 is met". The exact stress is infinite, about r^-0.25. With a radius of 0.02 mm it is 360 MPa. On 3 of 4 meshes this was called settled.

*Why:* the 8 facets around the point meet at 25°, so no edge there folds sharply. And the last step, 25.2, was smaller than the one before, 25.4. **Fixed twice:** by the shape, and by the steps.

## 12. A corner that is pulled along its edge is called settled

*Test:* an inside corner of 90° with 100 MPa along its edge and 2 MPa across: 97.5, 96.8, 99.6, 99.9, "at most 100.2". The exact stress is infinite, but the part of it that grows is small: 98 MPa at 0.01 mm, 124 at 0.001 mm. **Fixed,** although it hardly matters in practice. "Sharp" is now a
question of the shape alone.

## 13. A taper without a fillet passes for a smooth curve (the dangerous kind)

*Test:* two flat faces that meet at an inside fold of 33°, with 100 MPa 1 mm before the corner: 205, 208, 210, "at most 215", without a note. The exact stress is infinite, r^-0.27. With a radius of 0.2 mm it is 417 MPa, with 0.01 mm 925.

*Why:* every fold below 35° was taken for the facets of a round surface, and rounded over one element. This convention is as old as the verifier. **Fixed** for folds from 15° on, if both sides are flat. The same corner now reads 261, 291, 302, 308 MPa and has no bound.

## 14. A search that was broken off still said "met"

With a cap of one place it said "101.5 of 110 MPa, met", and in a note that 135 MPa are possible at a place that nobody has looked at. In real runs the cap is 150 places in each load case. **Fixed:** such a limit is not met.

## 15. What is still open

- **By its readings alone a sharp corner often looks settled.** Of 301 series of three to five meshes, all read less than 0.75 mm from a true sharp corner, 120 do. With the border at 0.71 and not 0.87 it is 104, with the rule of the second verifier 164. (At smooth places 12 of 1288 look
  rising with 0.87, 30 with 0.71.) So the verdict on a sharp corner rests on the fold that the verifier sees in the surface, and the next two points are the ways past it.
- **A fold of less than 15° is not seen.** Its stress has no end either, but it grows slowly: at 10° by 1.6 times from 1 mm to 0.01 mm, at 15° by 1.9 times.
- **MMG rounds folds of less than 45° before the verifier sees them,** with a radius of about 3 elements. For a part of our own that is right, because the STL file has the same triangles. A part from somewhere else (`verify_stl`) is meshed again if its triangles are not fit, and
  then the checked shape has a radius that the real one does not have. Not repaired: it is in `part.py`, not in the verifier.
- **Rough facets make a bound far too high.** A fillet with 3 facets of 30° gets "at most 171" where 100 is exact, with facets of 12° 103. That is on the safe side.
- **A wall of less than one element** has no bound (0.6 mm above). In one of about one element, one place that was not the highest had a bound 0.04% below its exact stress.
- **60% stays a convention.** A sharp corner with less than 60% of the highest stress, or of the limit, does not count, although its exact stress is infinite as well.

## 16. Sharp corners that the third verifier still calls settled (the dangerous kind, open)

The exact stress is infinite in all three. The reviewer found them, I repeated them with the same numbers, and the second verifier says the same:

| Shape | Readings (MPa) | It says | With a real radius of 0.2 mm, 0.01 mm |
|---|---|---|---|
| Round shaft, radius 4 to 6 mm through a cone of 30° without a fillet, elements of 1.1 mm | 140, 160, 173 | at most 201, limit 250 met (on 1 of 3 meshes) | 251, 521 MPa |
| Sheet of 1 mm, one element thick, with a taper of 33° | 198, 242, 282, 316, 339 | at most 403, limit 450 met | 370, 820 MPa |
| Point of a flat pit of 146°, 1.5 mm deep | 97, 114, 135, 149 | at most 188, limit 200 met | 197, 388 MPa |

*Why:* by its readings alone a sharp corner often looks settled (flaw 15), so the verifier looks for folds in the surface. That search has borders, and right beside each of them something slips through. A shaft turns around its own axis, so its faces do not count as flat. In a sheet of one element the
fold is a single mesh edge, and the search wants it to go on. The point of a pit counts from a rise of 18° on, and this one rises by 17°.

*Do our own parts have such corners?* In the STEP drawings of the engine mount, the upright, the bell crank and the piston no inside edge between two faces folds by 8 to 35°, and no face is a cone. A separate search that finds the fold of the shaft on three meshes finds no such line in nine finished
parts, only single mesh edges of 15 to 16° (one of them on the engine mount with the overhang limit, where the whole part reads 251 of 300 MPa) and on the upright pieces of up to 4 edges below 19°. This search does not see the other two kinds. For those there is a second
one, see below. `check` does warn of sharp corners in a drawing, but it looks at the triangles too, and only from 35° on. (Scripts of both attacks and of this search:
`results/verifier-3/review/`, on my computer only.)

*Flat pits and thin walls: five flat pits in the two newest parts* (28 December, `pits_and_walls.py`, geometry only). `ge_tilt5` has three, the designed piston two. The verifier has looked at none of them closely. "Reading" is the highest stress of the whole part within one element of the place,
over all load cases. It is not the stress at the point, because that one has no end. So the last two columns estimate what a real radius there would give.

| Part | Place (mm) | Its sides rise by, on average / on the flattest side | Reading | Below the limit | Radius of 0.2 mm | Radius of 0.05 mm |
|---|---|---|---|---|---|---|
| `ge_tilt5` | (−91.8, −46.7, 59.8) | 11.5° / 2.7° | 306 of 706 MPa | 57% | about 550 MPa | about 710 MPa |
| `ge_tilt5` | (−130.8, −29.1, 0.3) | 15.0° / 4.9° | 289 of 706 MPa | 59% | about 580 MPa | about 780 MPa |
| `ge_tilt5` | (−19.1, −23.6, 0.6) | 5.3° / 2.5° | 208 of 706 MPa | 71% | about 300 MPa | about 350 MPa |
| piston, pressure only | (15.4, 16.9, −13.8) | 11.0° / 3.3° | 47 of 96 MPa | 51% | about 90 MPa | about 115 MPa |
| piston, pressure only | (−15.3, 17.0, −14.8) | 12.4° / 3.9° | 40 of 96 MPa | 58% | about 78 MPa | about 100 MPa |

With a radius of 0.2 mm all five stay below their limits, the first one of the piston by only 7%. With 0.05 mm four of the five reach the limit or pass it. How round such a point comes out of a printer I do not know. The estimate is the reading times a ratio. The ratio comes from a cube with a round pit that
is pulled from all sides: 1.8 and 2.3 times at 11°, 2.0 and 2.7 at 15°, 1.5 and 1.7 at 5.3°, and 7% more for the piston, because its elements are larger. The real pits are flatter on one side, so the estimate is probably too high.

*Thin walls: no sharp corner.* No mesh edge in either part leads straight from one side of a wall to the other. But the verifier looks for folds along the triangles of the surface, and on flat walls these are larger than the elements inside. On `ge_tilt5` eight places are thinner than 1.5 edges of their own
triangles. No inside edge there folds by more than 9°, so there is no corner that it could have missed. The piston has no such place, its thinnest is 1.7 edges. Neither part has a single fold of 15 to 35°, the kind that the verifier drops because it does not go on.

| Place on `ge_tilt5` (mm) | Thickness | In triangle edges | Sharpest inside fold | Reading | Below the limit |
|---|---|---|---|---|---|
| (−92.1, −30.9, 44.5) | 1.89 mm | 1.18 | 3° | 300 of 706 MPa | 58% |
| (−92.1, −30.3, 46) | 1.88 mm | 1.31 | 0° | 293 of 706 MPa | 59% |
| (−55.9, −41.8, 43.1) | 1.60 mm | 0.91 | 0° | 287 of 706 MPa | 59% |
| (−92.1, −31.8, 45.7) | 1.66 mm | 1.13 | 3° | 287 of 706 MPa | 59% |
| (−90.5, −35.6, 48.4) | 1.64 mm | 0.96 | 5° | 276 of 706 MPa | 61% |
| (−92.1, −42.4, 51.3) | 1.96 mm | 1.29 | 0° | 265 of 706 MPa | 62% |
| (−92.1, −37.6, 45) | 1.92 mm | 1.22 | 0° | 240 of 706 MPa | 66% |
| (−111.1, −17.9, 40.5) | 1.57 mm | 1.48 | 9° | 234 of 706 MPa | 67% |

*How sure is that?* The search finds the pit and the sheet of the reviewer, and nothing on round cavities and fillets (`tests/test_pits_and_walls.py`). Of 200 pits of 10° that I pressed into the surface of `ge_tilt5` at random places it found 183, of 175 in the piston 162. Every one that it missed sat where the
surface already turned by 18° or more. So a pit right at an outside edge can be overlooked. The borders are conventions as well: a pit counts from 5° on, a wall up to 1.5 edges.

*The other finished parts,* same search: the 284.5 g bracket has 2 flat pits (at most 341 of 706 MPa read there), the bell crank 16 (102 of 280 MPa), the upright 2 (21 of 120 MPa), both engine mounts and the repaired 254 g design none. GE's winner has 164, with up to 803 MPa, and misses its limits anyway.
Single folds of 15 to 35° are on none of them. *Corrected:* a sentence here said that the thinnest walls of our parts are 2.4 to 4.6 mesh edges thick. I cannot repeat that number. Measured against the median edge of each mesh they are 1.6 to 3.3 edges thick.

*What now?* Each kind can be repaired by itself, as flaws 10 to 14 were. But the second attack found new ones right beside the borders that the first repairs had drawn. The drawing knows its edges and their angles exactly, the facets do not. Taking the folds from the drawing would find the first two
kinds on every mesh. That is an idea, not tried, and it does not help with STL files from elsewhere.

## 17. Of two joint limits for one region only one is checked (open)

*Test:* `stress.joints` with 200 MPa within 8 mm and 30 MPa within 3 mm of the same region. In the inner zone there are 51 MPa, and the search finds them. But the only line is "100.9 of 200 MPa, met". *Why:* both rules have the name of the region, and `_limits` throws them together. No problem file here
has two rules for one region.

## 18. A thin wall beside a loaded block gets a bound that is too low (open)

*Test:* a bent wall of 1 mm, 2.5 mm beside a block that is pulled with 70 MPa: at most 99.4 MPa, and 100.0 is exact. At a place on the same wall at most 97.7, exact 100.0. A second case: 101.8 for 102.8. *Why:* a ball pays for the share of energy that it has lost. The block holds most of the energy in
the ball and loses none, so the wall pays too little. So a bound can be about 1% too low, and 2.3% at a place that is not the highest.

## 19. Smooth places that count as rising (open, on the safe side)

- A fillet of 1.4 mm, and 2.5 mm beside it a step without a fillet that carries hardly any stress: 86, 94, 98, 101 MPa, "rises", exact 100. Near a sharp fold the steps have to get smaller by 0.71, and there is no fifth mesh.
- A round hole of 1.5 mm with 10 facets. They fold by 36°, and from 35° on a fold counts as sharp.
- **On a real part, 30 December: the filled `ge_tilt5`,** diagonal load, at (−82.3, −43.6, 28.6). The highest value in the ball reads 500, 503, 506, 508, 512 MPa and counts as rising, so the part does not pass. At fixed points in a smaller ball (`second_look.py`) the stress settles at 525.5 MPa, and at 525.8 in the unfilled part.
  That one passes, although its surface is the same within 4 mm. No inside edge within 2.5 mm folds by more than 11.2°. So this is probably a false alarm, and which places and meshes the search happens to take decides whether it comes. *Why* the readings in the large ball do not get closer together is not shown.

**For a later version** (Dexter, 30 December): the verifier stays frozen, and the filled `ge_tilt5` stays "not shown to pass". A later verifier should hold such a place against the stress at fixed points before it calls it rising, and has to keep every sharp corner of the known shapes rising.

What held in the second attack: fewer load cases never gave a worse verdict, and thin plates held on both faces, graded meshes and drilled pits of 118 to 140° were judged rightly.

## 20. The log gives stresses near a joint on another scale (open, only in the log)

While it searches, the verifier multiplies a stress near a joint by the limit of the part over the limit of the joint, so that all places can be compared. At GE's bolts that is 706/600. The lines of the log print these numbers as MPa and do not say so: a place with 332 MPa has "391 MPa on the whole
part" there. The verdicts, the reports and the stored numbers are right. Only the log misleads, and it misled me: two bounds near the bolts in the night report were too high for that reason.

## Outside the verifier

- **The picture in the report could hide the place that decided.** Next to a load no stress is read, but only in the load case that has this load. The picture left out the surroundings of every load for all load cases, so the place that missed the limit could
  be grey. The verdict in the text was right. *Fixed on 27 December.* Only parts whose load cases use different surfaces are affected, like the upright.

- **Without a graphics driver the program dies while drawing the report.** VTK ends the whole process, although `report.pictures` means to catch this. The part and its numbers are saved before that. Seen on both GitHub systems; there the tests now get a virtual display.
- **`check` finds sharp corners in the drawing, but `run` did not act on it** and fought them for five rounds (`blind/BLIND.md`). *Fixed on 25 December:* it stops after the
  first round that such a corner decides, and names every edge to round.
- **The two GE brackets are held differently** (`ROBUSTNESS.md`, last section).
