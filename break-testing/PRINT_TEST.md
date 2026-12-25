# Print test pack: both brackets in Clear Resin V5

**The predictions below were calculated and saved on 25 December 2026, before anything was printed or loaded.** The commit of this file proves the date. Do not change
them after the test; write the measurements beside them. (`resin_test.py`, `orientation.py`, numbers in `predictions_2026-12-25.json`.)

The test: hold the four feet, pull the pin **straight up**, away from the plate (GE's vertical case). First measure the stiffness at small loads, then pull until it cracks.

## The predictions

Full size, clamped as described below, resin cured for 5 minutes at room temperature:

| | Our bracket, 284.5 g in titanium | GE's winner |
|---|---|---|
| **Stiffness at the pin** | **690 to 1,210 N/mm** | **430 to 750 N/mm** |
| Movement at 400 N | 0.33 to 0.58 mm | 0.54 to 0.94 mm |
| **First crack** | **2.1 to 7.0 kN**, most likely near 3 kN | **1.3 to 4.4 kN**, most likely near 1.9 kN |
| Where it cracks | upper side of the web, 32 mm from the axis of the pin | underside of the web, 33 mm from the axis of the pin |
| **Ours against the winner** | about 1.6 times stiffer | |
| | cracks at about 1.6 times the load | |

The ratio is the sharpest prediction: both prints share the resin, so its uncertainty cancels.

**If the feet can tilt, the order turns around.** With loose bolts that let every hole tilt freely, ours has 320 to 420 N/mm and the winner 440 to 580, and ours
cracks first (near 0.7 instead of 1.1 kN, at a foot). So a badly clamped test would show the opposite. That is the largest risk of this test.

**The prediction is wrong if** a well-clamped print lies outside its range, if the winner turns out stiffer, or if the crack starts at a foot.

### Where the ranges come from

- *Stiffness.* The model gives 0.440 N/mm (ours) and 0.271 N/mm (winner) for every MPa of modulus. High end: 2,750 MPa, rigid feet. Low end: 2,100 MPa, and 25% less because feet and plate give way. The 25% are my estimate.
- *First crack.* A pull of 1 kN gives a largest tensile stress of 16.4 MPa (ours) and 26.3 MPa (winner), more than 3 mm from bolts and pin. The resin does not enter that.
  - Low end: cracks at 35 MPa. That is the 46 MPa of uncured resin less 25% for layers, scratches and support marks. The 25% are my estimate.
  - Most likely: cracks at the tensile strength, 51 MPa.
  - High end: 115 MPa. A hot spot can stretch before it tears. Neuber's rule turns 51 MPa at 10% strain into √(51 × 0.10 × 2,575) = 115 MPa of calculated stress.
- *Not in the range:* cracks closer than 3 mm to bolts and pin, where the model cannot read stress, and prints with flaws. A sharp scratch 0.04 mm deep is about where this resin starts to be
  weaker than its tensile strength (from Kmax below), so handle the hot spots with care.

## Material values

| Value | Number | Source |
|---|---|---|
| Tensile strength, 5 min cure | 51 MPa | Formlabs, Clear Resin V5 Technical Data Sheet, ASTM D638-14 |
| Tensile modulus, 5 min cure | 2,575 MPa | same |
| Elongation at break, 5 min cure | 10% | same |
| Uncured ("green") | 46 MPa, tensile modulus 2,200 MPa, flexural modulus 2,100 MPa | same, D638-14 and D790-15 |
| Cured 15 min at 60 °C | 60 MPa, 2,750 MPa, 8% | same |
| Fracture toughness Kmax, 5 min cure | 0.63 MPa√m | same, D5045-14 |
| Density | 1.21 g/cm³ | same, D792 |
| Poisson's ratio | 0.38 | **not in the data sheet**; an assumed typical value for such resins |
| Creep, fatigue, strength between layers | unknown | not in the data sheet. Its samples were printed at 100 µm on a Form 4 |

Data sheet: [clear_resin_v5_tds___formlabs.pdf](https://formlabs-media.formlabs.com/filer_public/dd/7f/dd7f3de9-55ae-4c82-ac52-408a4b5df64d/clear_resin_v5_tds___formlabs.pdf).
Formlabs has published several versions with slightly different numbers. Best is to print two tensile bars (ASTM D638) beside the brackets, from the same tank, and to test those first.

## Size, orientation and printers

Print both at **full size (100%)**. Half size would thin the walls to 0.7 mm and cut the loads to a quarter.

| | Our bracket | GE's winner |
|---|---|---|
| Lying on its feet | 172 × 101 × 61 mm | 180 × 106 × 63 mm |
| Resin, without supports | 64 ml, 77 g | 77 ml, 93 g |
| **Rolled 45° about its long side (use this)** | 172 × 106 × 64 mm, 41 cm² to support | 180 × 112 × 75 mm, 35 cm² to support |
| Lying flat | 47 cm² to support | 107 cm² to support |

Roll both to the side on which the predicted crack spot needs no support (+45° in `orientation.py`). Same orientation, same resin batch, same cure.

| Printer | Build volume | Fits? |
|---|---|---|
| **Form 4** | 200 × 125 × 210 mm ([Formlabs](https://formlabs.com/3d-printers/resin/tech-specs/)) | both, one at a time |
| Form 4L | 353 × 196 × 350 mm ([Formlabs](https://formlabs.com/uk/3d-printers/form-4l)) | both, probably in one print |
| Form 3L | 335 × 200 × 300 mm ([Formlabs](https://formlabs.com/uk/compare/form-4l-vs-form-3l/)) | both |
| Form 3+ | 145 × 145 × 185 to 193 mm (sellers disagree on the height) | only stood up at an angle: 132 × 105 × 134 mm (ours), 138 × 115 × 164 mm (winner). Tight, more supports |

Check both in PreForm first. It has the last word on supports and thin places. Do not sand the crack spots. Remove supports from the feet and make them flat, or the bolts will bend them.

## Fixture

```
             pull straight up (hook or load cell)
                      |
                 [ shackle ]          a swivel, so that the pull stays straight
                  |       |
              ----O=======O----       19 mm steel rod through both lugs (bores are 19.1 mm)
                   bracket            dial gauge on the rod, standing on the plate
     washer  ==[]==       ==[]==      M10 bolts, washers at least 16 mm wide, all four feet
   ______________________________
   |  flat steel plate, 15 mm    |    screwed to the frame of the machine or a heavy bench
```

- **Clamp all four feet flat, with washers.** This decides the test (see above). Tighten by hand and a quarter turn, all four alike: this is plastic. Check again before every pull.
- **Pull within 2° of vertical.** 5° to the side raises the highest stress by about 30% in both brackets. Use a swivel and a plumb line.
- The first-crack loads are those of 130 to 710 kg. Use a **tensile testing machine** for them, as university labs have. Dead weights are only for the stiffness test.
- Goggles and a clear shield. Resin breaks suddenly and throws splinters.

## Loads

| Step | Load | For |
|---|---|---|
| Settle | 0 to 100 N, three times | removes play. Then set the gauge to zero |
| **Safe range** | **up to 400 N (40 kg)**, both brackets | stiffness: read at 100, 200, 300, 400 N, up and down, three times, less than a minute each because resin creeps |
| Watch | 400 N to the low end of the range (2.1 kN ours, 1.3 kN winner) | shield closed. A crack here means a flaw, or feet that tilt |
| Break | beyond that, 1 to 2 mm per minute | note the load at the first crack or the first drop, and film it |

400 N is less than a third of the lowest predicted crack load when clamped (2.1 and 1.3 kN), and also below it if the feet should tilt (0.5 and 0.7 kN).

## What this test can and cannot show

It checks the *calculation*: stiffness, order and place of the first crack. It says nothing about the strength in titanium, about fatigue or about heat. Prints
follow GE's and SimJEB's shapes (non-commercial licenses), so keep the STLs out of the repository.

| Measured (fill in) | Ours | Winner |
|---|---|---|
| Date, resin batch, printer, cure | | |
| Tensile bars: strength, modulus | | |
| Stiffness, N/mm | | |
| First crack, N, and where | | |
