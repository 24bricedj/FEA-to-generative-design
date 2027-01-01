# The GT3 upright

A race car front upright in Scalmalloy, 31 December 2026. **Calculated, not tested, and not for use:** the loads come from Dexter's hand derivation, but many of their inputs are estimates.

**This page is about the part for a tire grip of 1.5 (estimate).** On 31 December, after this result, Dexter set the grip to **1.8 (estimate)** and the surface to **shot peened**, so the limit of 160 MPa stays. This part does not carry a grip of 1.8: it misses with 1.7 already, and a straight line through the numbers below gives about 188 MPa. The design for 1.8 weighs 2642 g and passes with at most 156.7 MPa: [GT3_UPRIGHT_GRIP18.md](GT3_UPRIGHT_GRIP18.md).

## What failed or is not known

- **The first run missed.** Its part (2503 g) had a sharp tip in the middle of the bottom of the lower cup. The stress there has no end: 189 MPa on the whole part, 934 MPa on the fifth mesh and still rising. I stopped the check there.
  The drawing asked for solid metal around the wall of the cup, and that layer did not reach the middle of its bottom. Try 2 keeps 10 mm behind the bottom too (`cup_bottom` in the problem file). Nothing else was changed, no limit and no load.
- **The first two rounds of the second run missed as well:** 205.9 and 178.4 of 160 MPa. The third one passes. That is how the program works: it designs again with what the last check taught.
- **Fatigue is not calculated.** In the source for the metal, printed Scalmalloy lasts 10 million cycles (from 0.1 of the load to the full load) at about 90 MPa as built, 193 MPa turned and 209 MPa shot peened. The surface is to be **shot peened** (Dexter, 31 December), so 160 MPa stays as the limit. Those tests pulled in one direction only. Steering and driving over kerbs turn loads around, and that is harder on the metal.
- **The bolts, the bearing and the joints are ideal:** no preload, no contact, no play. No buckling, no vibration, no heat from the brake.
- **The moments from the offsets of tire (45 mm) and disc (35 mm) are not derived yet.** They are in the loads all the same.

## The result

The frozen verifier passes it: **2547 g, at most 149.1 of 160 MPa.** The design space weighs 17.8 kg. One run took 83 minutes.

| Load case | Force on the wheel | Highest stress, at most | Computed | Where |
|---|---|---|---|---|
| Cornering, outer wheel | 11.9 kN | **149.1 MPa** | 148.1 | front of the leg to the lower ball joint, (18, −72, −63) |
| Cornering, inner wheel | 1.4 kN | 30.6 MPa | 28.4 | under the bearing |
| Braking | 10.9 kN | **147.4 MPa** | 141.0 | under the bearing, (−23, 2, −66) |
| Kerb, 3 times the static wheel load (assumed) | 8.3 kN | 108.1 MPa | 106.5 | at the lower cup |
| Steering, 900 N·m (assumed) | 6.6 kN | 137.1 MPa | 135.2 | near the lower bolt of the bearing, (−29, −93, −59) |

The limit is 160 MPa, and the design aimed at 152 (margin of 5%). The yield stress is 475 MPa. The thinnest wall is 2.15 mm, near the steering arm at (−108, −56, −74). One piece, no closed cavities.

## How much do the estimates matter?

The finished part, checked again with other inputs, without a new design. The kerb case does not depend on them.

| Changed input | Cornering | Inner wheel | Braking | Steering | Verdict |
|---|---|---|---|---|---|
| *As designed* | 149.1 | 30.6 | 147.4 | 137.1 | passes |
| No downforce | 104.1 | 21.4 | 102.9 | 135.0 | passes |
| Center of mass at 0.40 m | 141.8 | 43.7 | 140.9 | 136.8 | passes |
| Center of mass at 0.50 m | 156.5 | 17.5 | 153.7 | 137.5 | passes |
| Grip 1.3 | 126.9 | 39.5 | 121.2 | 136.7 | passes |
| **Grip 1.7** | **174.7** | 16.0 | **173.3** | 137.5 | **misses by 9%** |
| Cornering and braking together, 70% each | 134.9 | | | | passes |

**The grip of the tires matters most.** With 1.7 instead of 1.5 the part misses in cornering and in braking. On a straight line between the two, cornering reaches 160 MPa at a grip of about 1.59. So a real number for the grip is worth more than anything else on the list.
The height of the center of mass moves the stress by about 5% for every 5 cm. Without downforce the stress falls by a third in cornering and braking, and then steering decides, which is a plain assumption.
The track, the share of the weight in front and the radius of the brake disc are estimates too. They were not varied.

## What downforce costs

The same drawing, designed again without downforce (grip 1.5, estimate): **2467 g, at most 146.0 of 160 MPa**, passed by the frozen verifier after four rounds (116 minutes). The first three missed: 200.2 and 168.1 MPa, then one place without a bound.
So 5.3 kN of downforce costs **81 g, 3%**. It is that little because steering (900 N·m) and the kerb stay the same, and because the solid layers around the joints and the bearing stay too. Highest stress: cornering 117.4, inner wheel 20.4, braking 146.0, kerb 118.8, steering 143.8 MPa.

## Filled, and ready to print

`caldera fill` found two flat pits and filled them with 4.1 mm³. The frozen verifier judged that part again. **Both pass:**

| At most, MPa | Cornering | Inner wheel | Braking | Kerb | Steering | Mass | Verdict |
|---|---|---|---|---|---|---|---|
| As designed | 149.1 | 30.6 | 147.4 | 108.1 | 137.1 | 2547.1 g | passes |
| Filled, the version to print | 149.2 | 31.2 | 147.9 | 108.9 | 138.2 | 2547.1 g | passes |

The estimates above were checked on the unfilled part. For a print in resin the largest size on a Form 4 is 60.7%.

## Files

`examples/make_gt3_upright.py` draws the space, `examples/gt3_upright.yaml` is the problem, `caldera/loads.py` has the formulas (LEARNING.md, section 35). `break-testing/gt3_study.py` repeats the estimates, the filling and the print prediction ([PRINT_TEST_GT3.md](../break-testing/PRINT_TEST_GT3.md)).
Results: `results/gt3/run2/` and `results/print-ready/`, on this computer only.
