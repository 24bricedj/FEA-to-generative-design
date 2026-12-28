# Flaws found in the verifier

Found on 24 December 2026 while `caldera/verify.py` was frozen. **Flaws 1, 2 and 3 were fixed on 25 December**, each with tests that failed before the fix
(`tests/test_verify.py`, `tests/test_pipeline.py`, `tests/test_report.py`). Flaw 4 is as it was. Below each flaw: what it was, then what was changed.
**Flaw 5 was found on 27 December and is fixed on the branch `verifier-2`, flaws 6 to 9 are fixed on the branch `verifier-3`.** Flaws 8 and 9 came out when the rules for the third verifier were tested on shapes with a known answer.

**The second frozen verifier, 27 December: commit `1f65532`, fingerprint `4dac341a20e0`.** Its numbers go to `results/verifier-2/`. Those of the first one stay in `results/final/` and `results/tilt/`, and
`old_and_new.py` puts both side by side. All numbers here are calculated, not tested.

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
- **Every bound pays for the flat faces of the whole part.** Across a hollow surface they leave slivers of steel that the part does not have, so the whole part is a little too stiff there, and every ball hangs on its displacements. A thin wall
  read up to 1% too little. The bound gets the energy in these slivers over the energy in the ball on top: 0.6 to 0.75% in bent necks of 2 to 3 elements (0.4 to 1.0% were missing), 0.2 to 0.3% in thick blocks (up to 0.2% missing), nothing on
  flat surfaces. The curved surface is also only known at the nodes. With the slivers alone 4 of 83 places on smooth grooves were still up to 0.13% too low, so every ball with a curved surface gets another 0.3%. The first part is derived,
  the second is measured. Neither was in the proposal. Rule 4 needs them.
- When a stress counts as rising does not change: its last step is the largest, or it lies at a sharp fold and four meshes do not show that it settles.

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

**Fixed (`verifier-3`):** what lies at a sharp inside fold has a reading of its own in every ball. Two limits are as before: such a corner counts from 60% of the highest stress or of the limit on, and a fold of less than 35° is taken for a smooth curve.

## 9. Thin curved walls read too low

*Test:* a strut of 2 or 3 mm with a groove on both sides, bent (Neuber's deep notch), with elements of about 1 mm. Every ball reads 0.4 to 1.0% too little, however fine it is. On grooves in thick blocks up to 0.4%, and 4 of 45 such parts had a highest bound below the exact stress, by up to 0.1%.

*Why:* the whole part has flat faces. Across a hollow surface each of them leaves a sliver of steel that the part does not have, so the wall is too thick, and the cut of every ball moves too little.

**Fixed (`verifier-3`):** every bound gets the energy in these slivers over the energy in the ball on top, and 0.3% for a curved surface that is only known at its nodes. See the rules at the top, and question 26 in LEARNING.md.

## Outside the verifier

- **The picture in the report could hide the place that decided.** Next to a load no stress is read, but only in the load case that has this load. The picture left out the surroundings of every load for all load cases, so the place that missed the limit could
  be grey. The verdict in the text was right. *Fixed on 27 December.* Only parts whose load cases use different surfaces are affected, like the upright.

- **Without a graphics driver the program dies while drawing the report.** VTK ends the whole process, although `report.pictures` means to catch this. The part and its numbers are saved before that. Seen on both GitHub systems; there the tests now get a virtual display.
- **`check` finds sharp corners in the drawing, but `run` did not act on it** and fought them for five rounds (`blind/BLIND.md`). *Fixed on 25 December:* it stops after the
  first round that such a corner decides, and names every edge to round.
- **The two GE brackets are held differently** (`ROBUSTNESS.md`, last section).
