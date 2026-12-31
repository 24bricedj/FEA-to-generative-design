# Print test, second part: the filled `ge_tilt5` in Clear Resin V5

**Calculated and saved on 30 December 2026, before anything was printed or loaded.** The commit of this file proves the date. Do not change the predictions after the test; write the measurements beside them.
[PRINT_TEST.md](PRINT_TEST.md) of 25 December stays as it is: its predictions for the 284.5 g bracket and for GE's winner, the resin values, the fixture and the safety rules all still hold. This file adds one bracket, with the same method and the same resin values.
(`print_ready.py`, `resin_test.py`, `orientation.py`, numbers in `predictions_2026-12-30.json`. The same formulas give the saved numbers of 25 December again.)

## First: this part misses its check in titanium

The frozen verifier does **not** pass the filled part. With the diagonal load the stress near (−82.3, −43.6, 28.6) rises with every finer mesh: 500, 503, 506, 508, 512 MPa. So it gets no upper bound there, although every computed stress is below its limit (at most 673.3 of 706 MPa, and 562.9 of 600 near the bolts).
A second look at fixed points says that the stress settles there, at 525.5 MPa, and at 525.8 in the unfilled part, whose surface is the same at that place. So it is probably a false alarm. The verdict stays a miss all the same.
**It does not touch the resin test.** That one pulls straight up, and its predictions come from another calculation, at another place.

| Titanium, "at most" in MPa | Before filling | After filling | Limit |
|---|---|---|---|
| Mass | 297.927 g | 297.930 g | – |
| Problem file (planned, and 5° along the pin): highest stress | 679.2 | 673.3, **one place without a bound: missed** | 706 |
| near the bolts | 550.3 | 562.9 | 600 |
| Planned loads only: highest stress | 662.3 | 668.6, **the same place: missed** | 706 |
| near the bolts | 546.8 | 560.0 | 600 |
| Tilted by 5° to any side: highest stress | 686.7 | 696.6 | 706 |
| near the bolts | 559.6 | 548.1 | 600 |

The filling is 0.7 mm³ in three places, at most 0.18 mm thick. It is too small to explain the changes of up to 2.5%: the two parts have different meshes inside, and a reading is good to about 3%.

## Which two to print: the filled `ge_tilt5` and GE's winner

1. **The filled `ge_tilt5`**, because it is the bracket for real loads. It stands 5° of tilt where the 284.5 g bracket stands 1.4°, and it has no flat pit left, where a crack could start too early.
2. **GE's winner**, because it is the part to compare with, and its prediction is saved since 25 December. Both prints share the resin, so the uncertainty of the resin cancels in the ratio. That makes the ratio the sharpest prediction.

**Not the 284.5 g bracket as the second one.** Clamped, it differs from `ge_tilt5` by 6% in stiffness and 2% in the crack load. No print test can tell these apart. It also still has two flat pits. If there is resin for a third print, it is that one.

## The predictions

Full size, pulled straight up at the pin, resin cured for 5 minutes at room temperature:

| Feet clamped flat | Filled `ge_tilt5` | GE's winner (saved on 25 December) |
|---|---|---|
| **Stiffness at the pin** | **730 to 1,280 N/mm** | 430 to 750 N/mm |
| Movement at 400 N | 0.31 to 0.54 mm | 0.54 to 0.94 mm |
| **First crack** | **2.1 to 6.8 kN**, most likely near 3.0 kN | 1.3 to 4.4 kN, most likely near 1.9 kN |
| Where it cracks | upper side of the web, 32 mm from the axis of the pin, at (−82, −26, 37) | underside of the web, 33 mm from the axis of the pin |
| **`ge_tilt5` against the winner** | **1.7 times stiffer, cracks at 1.6 times the load** | |

| Loose feet, every hole tilts freely | Filled `ge_tilt5` | GE's winner (saved on 25 December) |
|---|---|---|
| Stiffness at the pin | 460 to 600 N/mm | 440 to 580 N/mm |
| First crack | 0.45 to 1.5 kN, most likely near 0.66 kN | 0.74 to 2.45 kN, most likely near 1.1 kN |
| Where it cracks | at a foot, 9 mm from the axis of its bolt, at (−6, −31, 8) | above a foot, 25 mm from the axis of its bolt and 15 mm high (`results/break/resin.json`) |
| `ge_tilt5` against the winner | about as stiff, **but cracks at 0.6 times the load** | |

**So loose feet turn the order of the cracks around.** That is still the largest risk of this test.

**The prediction is wrong if** a well-clamped print lies outside its range, if the winner turns out as stiff or stiffer, or if the crack starts at a foot.

*Where the ranges come from* (as on 25 December): the model gives 0.466 N/mm for every MPa of modulus when clamped, and 0.218 with loose feet. High end 2,750 MPa, low end 2,100 MPa, and clamped 25% less because feet and plate give way. A pull of 1 kN gives a largest tensile stress of 16.8 MPa (clamped) and 77.8 MPa
(loose), more than 3 mm from bolts and pin. It cracks at 35 (low), 51 (likely) or 115 MPa (high). The two 25% and Poisson's ratio of 0.38 are assumed.

## Check the feet before you pull hard

With `ge_tilt5` the ranges for clamped and loose feet do not overlap. So the stiffness says whether the feet hold:

- **Read the stiffness of `ge_tilt5` up to 300 N first.** Below 730 N/mm: stop, and tighten the feet. Only then go on to 400 N.
- The 400 N of PRINT_TEST.md lie only 11% below the lowest crack load with loose feet (450 N). With clamped feet they are a fifth of the lowest one.
- For the winner the two ranges overlap, so there the stiffness cannot tell.

## Size, orientation and printer

| | Filled `ge_tilt5` | GE's winner |
|---|---|---|
| Lying on its feet | 165 × 98 × 61 mm | 180 × 106 × 63 mm |
| Resin, without supports | 67 ml, 81 g | 77 ml, 93 g |
| **Rolled 45° about its long side (use this)** | 165 × 104 × 64 mm, 44 cm² to support | 180 × 112 × 75 mm, 35 cm² to support |
| Lying flat | 46 cm² to support | 107 cm² to support |

- Print at **full size (100%)**, both in the same orientation, from the same resin, with the same cure. Roll to the side on which the predicted crack spot needs no support (+45° in `orientation.py`). For `ge_tilt5` both crack spots, clamped and loose, are free of supports that way.
- **Form 4** (200 × 125 × 210 mm): both, one at a time. Form 4L and Form 3L: both. Form 3+: `ge_tilt5` only stood up at an angle, 126 × 103 × 128 mm.
- The part cannot be told from its unfilled version by eye. Print the file `ge_tilt5_filled.stl`.

## The files

`results/print-ready/ge_tilt5_filled.stl` and `results/print-ready/ge_winner.stl`, on this computer only. Shapes from GE's design space never go into git.

| Measured (fill in) | Filled `ge_tilt5` | Winner |
|---|---|---|
| Date, resin batch, printer, cure | | |
| Tensile bars: strength, modulus | | |
| Stiffness, N/mm | | |
| First crack, N, and where | | |
