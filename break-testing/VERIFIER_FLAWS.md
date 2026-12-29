# Flaws found in the verifier

Found on 24 December 2026 while `caldera/verify.py` was frozen. **Flaws 1, 2 and 3 were fixed on 25 December**, each with tests that failed before the fix
(`tests/test_verify.py`, `tests/test_pipeline.py`, `tests/test_report.py`). Flaw 4 is as it was. Below each flaw: what it was, then what was changed.

**Frozen again on 25 December, with commit `2f7c1dd`.** The fingerprint of this `caldera/verify.py` is `9ca5e5a6d5b5` (the first 12 digits of its SHA-256, with LF line ends). Every final number is
stored with it (`final_numbers.py`). Besides the three fixes there is one change that only saves time: load cases that peak side by side share the ball for their fourth mesh. With ten load cases
one place needed up to six of them. Beside the peak, the last step changes by at most 0.3% of the stress (measured on a round cavity, with a test).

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

## Outside the verifier

- **Without a graphics driver the program dies while drawing the report.** VTK ends the whole process, although `report.pictures` means to catch this. The part and its numbers are saved before that. Seen on both GitHub systems; there the tests now get a virtual display.
- **`check` finds sharp corners in the drawing, but `run` did not act on it** and fought them for five rounds (`blind/BLIND.md`). *Fixed on 25 December:* it stops after the
  first round that such a corner decides, and names every edge to round.
- **The two GE brackets are held differently** (`ROBUSTNESS.md`, last section).
