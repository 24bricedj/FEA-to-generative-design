# How robust are the GE brackets?

## How far may the loads tilt? (30 December 2026)

Made by `tilt_study.py` and `tilt_chart.py` with the third frozen verifier (fingerprint `c64a0c045416`). Calculated, not tested. It replaces the tilt rows of the study of 24 December further down and adds the two new brackets.

| Bracket | Bolts hold | Mass | Allowed tilt | As planned: part, bolts | Tilted by 5° | Tilted by 10° |
|---|---|---|---|---|---|---|
| Contest version | walls and rings | 284.5 g | **1.4°** (not 1.7°) | 651, 512 | **844**, 527 | **1122**, 539 |
| Contest version | walls | 284.5 g | none: it misses a limit without any tilt | 683, **631** | – | – |
| Repaired 254 g design | walls | 268.4 g | none: it misses a limit without any tilt | 691, **687** | – | – |
| New: 5% side force | walls | 296.9 g | none: it misses a limit without any tilt | **712**, 546 | **847**, 558 | **963**, 567 |
| New: 5° tilt | walls | 297.9 g | **6.0°** (not 6.3°) | 663, 547 | 687, 560 | **808**, 577 |
| GE's winner | walls | 343.3 g | none: it misses a limit without any tilt | **1234**, **759** | **2267**, **790** | **2005**, **822** |

Highest stress, at most, in MPa: in the part (limit 706) and closer than 10 mm to a bolt (limit 600). This table takes GE's four loads only. The two new brackets were designed for more, and under all of those they read 712, 549 (side force) and 680, 551 (5° tilt). **Bold**: over the limit. A stress that still rises has no bound, and then the number is no upper bound either: GE's winner at 5°. The winner reads 1,234 and 759 MPa here and at most 1,260 and 737 in its own check, because this study fills its surface with larger elements.

![Mass against allowed tilt](../images/ge_tilt.png)

### What it says

1. **`ge_side5` misses its limit as planned already**, by 0.7% (711.3 of 706 MPa, in torsion at (-65, -59, 22)), so no tilt is allowed. A side force of 5% in the design was not enough.
2. **`ge_tilt5` passes up to 6°**, although it was designed for 5° along the pin only. At 6.3° it misses.
3. **The contest version passes up to 1.4°**, held at the walls and the rings. Held at the walls only it misses near the bolts without any tilt.
4. **The stress decides in the part and not at the bolts**: near the bolts both new brackets stay below 600 MPa even at 10°.
5. **GE's winner misses at every angle.** At 5° its stress still rises at one place, so there is no bound.

### Two ways to tilt

*Any side* is the question of the table: every load, one at a time, may tilt towards any side; for torsion it is the axis of the moment. 72 directions are tried on the mesh of the whole part, and for every load the worst one for the part and
the worst one near the bolts go to the verifier. The size of a load never changes.

*Along the pin* is what the two new brackets were designed for: every pull tilts towards one end of the pin and towards the other, and torsion stays. `ge_tilt5` passes 6.0° that way and not 6.1°. So the other directions cost it almost nothing.

### How the allowed angle was found

A scan over all angles on one mesh, corrected so that it agrees with the angles that the verifier has judged, says where a limit is reached. That angle went to the verifier, and then the next one, until one angle passes and one at most 0.3° above it does not.
So the angles were checked, not interpolated. They are good to about 0.3°, and the stress behind them to about 3%. For `ge_tilt5` 3% of stress is worth about 1°, so read the 6° as 5 to 7°.

### The verdicts that got friendlier

The second verifier failed `ge_tilt5`, because it saw the stress rise at one place that the third verifier says settles. A verdict that gets friendlier is suspicious, so each such place got a second look (`second_look.py`): the stress at *fixed points* on five meshes, each twice as fine as the one before. Beside a sharp corner the steps do not get smaller. Here they do:

| Part, load | Place | Stress at the hottest fixed point, MPa | It |
|---|---|---|---|
| `ge_tilt5`, `vertical left` | (-82, -23, 38) | 533.3, 543.7, 548.7, 550.2, 550.4 | settles |
| `ge_tilt5`, `vertical` | (-82, -23, 38) | 512.5, 522.6, 527.4, 528.8, 529.1 | settles |
| `ge_tilt5`, `vertical` tilted by 5° | (-82, -23, 38) | 532.0, 542.4, 547.3, 548.8, 549.1 | settles |
| `ge_tilt5`, `diagonal` tilted by 5°, worst for the bolts | (-66, -46, 28) | 496.7, 505.8, 510.0, 511.1, 511.5 | settles |
| `ge_side5`, `diagonal left` | (-82, -52, 25) | 624.4, 643.4, 651.6, 654.3, 655.5 | settles, but the part misses its limit elsewhere |

So `ge_tilt5` passes, as planned and tilted by 5°. All these places are far below 706 MPa. The highest value *anywhere* in the ball climbs a little longer than at the fixed points, because a finer mesh has more points to find it with: that misled the second verifier. The five looks used a small ball (2.5 elements, the verifier takes 4.5), because five meshes in the large one do not fit into the memory.

**The filled `ge_tilt5` (30 December):** with its three flat pits filled it stays below both limits when tilted by 5° to any side (696.6 of 706 and 548.1 of 600 MPa, nothing rises). But as planned it misses, because of one place that counts as rising and settles on a second look. Finding 58 in `docs/HISTORY.md`.

---

# The study of 24 December

**Calculated with the verifier of that day, which was replaced three times since.** Its rows for 5° and 10° are out of date, see above. The rows for 10% more load and thinner walls were not calculated again: with the third verifier the bracket reads about 1% higher as planned
(650.6 instead of 645), so its miss with 10% more load gets larger and not smaller.

24 December 2026. Calculated with the frozen verifier; nothing was designed again. Made by `robustness.py`, tables by `tables.py`.
"At most" is the verifier's upper bound, "computed" the highest value it calculated at a place that settles. All in MPa, linear model.

## Our final bracket, 284.5 g

Limits: 706 in the part, 600 closer than 10 mm to a bolt. Cells: at most (computed).

| Change | Vertical | Horizontal | Diagonal | Torsion | Highest near a bolt | Result |
|---|---|---|---|---|---|---|
| as planned | 628 (504) | 622 (597) | **645** (640) | 637 (624) | 523 | meets both limits |
| each load tilted by 5° | 721 (706) | 704 (689) | **837** (826) | 663 (652) | 589 | **misses by 19%** |
| each load tilted by 10° | 983 (943) | 1005 (979) | **1109** (1092) | 769 (745) | 528, not fully searched | **misses by 57%** |
| all loads 10% larger | 616 (595) | 666 (660) | **709** (703) | 700 (686) | 552 | **misses by 0.4%** |
| all walls 0.1 mm thinner (277.7 g) | 643 (519) | 638 (614) | **659** (653) | 648 (636) | 534 | meets both limits |

The first row repeats the final numbers of the bracket exactly (645 and 523), so this study measures the same thing.

## GE's winner, 344 g

It misses these limits as planned already, so what counts is how much worse it gets. Three sharp inside corners have no bound at all. Beside
them the bounds are very wide (1,389 where 957 is computed), so the computed values are the ones to compare.

| Change | Vertical | Horizontal | Diagonal | Torsion | Result |
|---|---|---|---|---|---|
| as planned | 928 | 976 | 957 | **1203** | misses, 3 places without a bound |
| each load tilted by 5° | 1207 | **1318** | 1305 | 1210 | misses |
| each load tilted by 10° | 1531 | **1965** | 1956 | 1250 | misses |
| all loads 10% larger | 1021 | 1074 | 1052 | **1323** | misses |
| all walls 0.1 mm thinner | 995 | 1037 | 813 | **1276** | misses |

Near the bolts at most 753 as planned, 784 at 5°, 828 with 10% more load and 780 with thinner walls. At 10° the verifier did not search near the
bolts: it stops looking once a part has clearly missed a limit elsewhere. One mesh reads up to 802 there.

## What it means

1. **Sideways is the weak direction.** For every load the worst tilt points along the axis of the pin. GE's four load cases have no force in that
   direction, so the optimizer put nothing there to carry one. 5° of tilt is a side force of only 9% of the load.
2. **The winner has the same weakness.** At 10° the highest computed stress grows by 71% in ours and by 63% in the winner. Ours stays lower in every case.
3. **The 9% to spare is all there is.** The stress grows in step with the load, so our bracket reaches its limit at 9.5% more load (8.5% with the third verifier).
4. **0.1 mm less wall costs 2%.** The print's accuracy matters much less than the direction of the load.
5. A miss here means that the calculated stress passes the chosen limit of 706 MPa. It does not say that the part breaks.

## How it was done

- *Tilt.* A load can tilt towards any side. 72 directions were tried on the mesh of the whole part, and the worst one for the part and the
  worst one near the bolts went to the verifier. For torsion the axis of the moment is tilted. The size of the load stays the same.
- *Thinner walls.* Every surface moves 0.05 mm inward, holes included, so a wall loses 0.1 mm.
- *The winner's mesh is coarser than in the final numbers* (1.7 instead of 1.15 mm), because that one needs 15 GB of memory. As planned it reads 1,203
  instead of 1,229 MPa. Its row for +10% is the first row times 1.1. On our bracket that rule gave 709.0, and the full calculation 709.0.
- *Two values fall where they should rise* (vertical with +10%: 616 after 628; winner, diagonal, with thinner walls: 813 after 957). In the first case the
  computed value does rise, from 504 to 595, and only the bound got narrower, because the place got more meshes. In the second, the hottest place lies beside a
  sharp corner, and in one run it settled and in the other it did not. Values that are not the highest of their row are less certain than the highest.

## Found on the way: the two brackets are not held in the same way

The README says that the winner got "the same loads, supports, rule for the bolts and verifier". The supports differ. In GE's design space the bolt faces are
the walls of the holes **and the flat rings around them**, up to 8 mm from the axis (`mesh_ge.py` says "hole walls, washer face, seat"). In SimJEB's winner they are the
walls only. So our bracket is held on 488 mm² per bolt and the winner on 255 mm². The zone where stress is not read starts at the edge of
the support, so on our part it also reaches 3 mm farther out.

Our bracket once more, held only at the walls of its holes like the winner (`robustness.py ours walls`):

| | Ours, as published | Ours, held like the winner | Winner |
|---|---|---|---|
| Highest stress, at most (computed) | 645 (640) of 706 MPa | 691 (658) of 706 MPa | 1,249 (1,229) |
| Near the bolts, at most | 523 of 600 MPa | **626 of 600 MPa: misses by 4%** | 741 |
| Compliance against the winner (vertical, horizontal, diagonal, torsion) | 0.58, 0.79, 0.70, 0.82 | 0.62, 0.87, 0.74, 0.87 | 1 |

**The comparison keeps its result**: 17% lighter, a little over half the peak stress, stiffer in all four cases. But the sentence in the README is wrong as it stands,
and "at the bolts 523 of 600" depends on washers that really clamp a ring of 8 mm radius. The hot place, at (-140, -27, 10), lies 2.5 mm outside that ring, where the published check does not read.
