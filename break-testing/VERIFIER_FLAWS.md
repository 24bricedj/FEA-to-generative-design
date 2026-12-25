# Flaws found in the verifier

`caldera/verify.py` is frozen. **Nothing was changed**; this is the evidence.

## 1. A very small hot place can be missed (the dangerous kind: it reads too low)

*Test:* a block with a hidden hole of 0.5 mm radius, where the whole part's mesh reads only 103 to 150 MPa and the true stress is above 230 (`tiny_cavity.py`, same shape, other random meshes).

| Places to start with, per load case | Missed |
|---|---|
| 1 (the setting in the test) | 9 of 23 meshes |
| 3 (the setting in all real runs) | 0 of 21 meshes |

*Why:* the search ends when no unchecked place, times 1.4, can beat the worst one so far. Here the mesh reads 2 to 3.5 times too low, so 1.4 is not enough. And if the first
place gets a wide bound (176 to 247 MPa), the search ends early. This is why the test failed on Linux: another mesh, same flaw. The test now loads its original mesh from a file. Its checks are unchanged, and so is the flaw.

*For our three parts:* they were judged with 3 places, and no miss was seen with that. 21 meshes of one shape are no proof.

## 2. A slit is called "settled", and it hides other corners

*Test:* SimJEB design 454 has a slit about 0.1 mm wide in its own surface (an inside edge of 160°). Four nested meshes read **792, 7,725, 7,261, 8,134 MPa**. The verifier reports "at most 10,828",
settled, `bounded = True`, without a note. The exact stress there has no bound. A second run gave the same.

*Why:* a place counts as rising only if its **last** step is the largest. Here the first was. It also ignores rising places below 60% of the highest value, so this false peak silenced real corners elsewhere in 454 that had reached 1,608 MPa and were still rising.

*Effect:* the part still fails, so nothing bad passes. But the number is meaningless and the true cause is not named. `_sharp_inside_corner` could see the fold; its answer is used only for places that already count as rising.

## 3. "0 or low" can mean "not looked at"

When a part misses a limit, the search stops early. The other zone is then not fully searched, and the result does not say so. Our bracket at 10° shows 528 MPa near the bolts, less than the 589 at 5°. That is a gap in the search and not an improvement.

## 4. Bounds beside sharp corners are very wide

On the winner, "at most 1,389" stands where 957 is computed. That errs on the safe side but makes comparisons between two designs hard.

## Outside the verifier

- **Without a graphics driver the program dies while drawing the report.** VTK ends the whole process, although `report.pictures` means to catch this. The part and its numbers are saved before that. Seen on both GitHub systems; there the tests now get a virtual display.
- **`check` finds sharp corners in the drawing, but `run` does not act on it** and fights them for five rounds (`blind/BLIND.md`).
- **The two GE brackets are held differently** (`ROBUSTNESS.md`, last section).
