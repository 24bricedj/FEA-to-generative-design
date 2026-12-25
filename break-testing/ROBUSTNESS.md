# How robust are the two GE brackets?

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
3. **The 9% to spare is all there is.** The stress grows in step with the load, so our bracket reaches its limit at 9.5% more load.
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
