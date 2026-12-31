# Print test of the GT3 upright in Clear Resin V5

**Calculated and saved on 31 December 2026, before anything was printed or loaded.** The commit of this file proves the date. Do not change the predictions after the test; write the measurements beside them.
Method, resin values and safety rules are those of [PRINT_TEST.md](PRINT_TEST.md) and [PRINT_TEST_2026-12-30.md](PRINT_TEST_2026-12-30.md). Repeat it with `gt3_study.py resin`.

## What this test can and cannot show

- It tests the calculation: how stiff the shape is and where it breaks. It says nothing about the race car, because the loads there rest on estimates.
- It pulls in one direction only, and without the moment of the tire. So it is **not** the load case "cornering", and it breaks at another place.
- Clear Resin breaks suddenly. Scalmalloy yields first.

## The test

The filled upright, scaled to **60.7%**, the largest size that fits a Form 4. Held at its three joints: the lower cup, the upper clevis, the clevis of the steering link. A round bar fills the bearing (63.1 mm at this size) and is pulled inwards along its axle (−y), the direction of the tire force in cornering.

## The predictions

| At 60.7%, pulled along −y | Joints clamped | Joints turn freely |
|---|---|---|
| **Stiffness at the bearing** | **1,040 to 1,820 N/mm** | 610 to 810 N/mm |
| Movement at 400 N | 0.22 to 0.38 mm | 0.50 to 0.65 mm |
| **First crack** | **1.3 to 4.2 kN**, most likely near 1.85 kN | 1.25 to 4.1 kN, most likely near 1.8 kN |
| Where it cracks (at the size of the print, from the middle of the bearing) | above the lower cup, at (7, −28, −58) mm | inner edge of the bearing, at the foot of the leg to the upper joint, at (3, −58, 42) mm |

The crack load is nearly the same for both, **but the place is not**. So the place, together with the stiffness, tells how well the joints were held. The two ranges for the stiffness do not overlap: below 1,040 N/mm the joints turn or slip.

**The prediction is wrong if** the stiffness lies outside both ranges (below 610 or above 1,820 N/mm), if it cracks outside of 1.25 to 4.2 kN, or if the first crack is at a caliper mount or in the steering arm.

At full size: 1,710 to 2,990 N/mm clamped and 1,010 to 1,330 N/mm turning. First crack at 3.4 to 11.3 kN, most likely near 5 kN.

*Where the ranges come from:* at 60.7% the model gives 0.661 N/mm for every MPa of modulus when clamped, and 0.293 when the joints turn. High end 2,750 MPa, low end 2,100 MPa, and clamped 25% less because the fixture gives way. A pull of 1 kN gives a largest tensile stress of 27.6 MPa (clamped) and 28.0 MPa (turning), away from the holes. It cracks at 35 (low), 51 (likely) or 115 MPa (high).
The 25% and Poisson's ratio of 0.38 are assumed. Stiffness grows with the scale, and the stress of the same force falls with its square.

## Size, orientation and resin

| | For the Form 4 | Full size |
|---|---|---|
| File in `results/print-ready/` (this computer only) | `gt3_upright_form4.stl` | `gt3_upright_full.stl` |
| Scale | 60.7% | 100% |
| Box | 70 × 169 × 202 mm | 116 × 279 × 332 mm |
| Best of the 6 orientations | upright, z up: 144 cm² flatter than 45° (z down: 158) | y up: 194 cm² (y down 197, z up 390, x up 405, x down 392, z down 428) |
| Thinnest wall | 1.30 mm | 2.15 mm |
| Volume | 213 cm³ | 954 cm³ |
| Resin, without supports | 258 g | 1,154 g |
| Mass in Scalmalloy | – | 2,547 g |

- On the Form 4 only the two upright orientations fit at this size. Lying flat (y up) the largest scale is 44%.
- The full size does not fit a Form 4. By its box it fits a Form 4L standing up (353 × 196 × 350 mm).
- 144 cm² of supported surface is a lot. Keep supports away from the two predicted crack places.
- Fill a bore with a bar that touches all around. A bar that only pushes on one side loads another shape.

| Measured (fill in) | |
|---|---|
| Date, resin batch, printer, cure | |
| Tensile bars: strength, modulus | |
| Stiffness, N/mm | |
| First crack, N, and where | |
