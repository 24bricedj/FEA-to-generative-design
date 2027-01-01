# Status of CALDERA

Branch `customer-report`, 31 December 2026. `release-1` (PR 18) and `print-ready` (PR 19) are in `main`. Every number here is calculated, not tested: nothing has been printed or loaded yet.
The reports, one page each: [SIDE_LOADS_REPORT.md](SIDE_LOADS_REPORT.md), [HEAT_REPORT.md](HEAT_REPORT.md), and the older [NIGHT_REPORT_2.md](NIGHT_REPORT_2.md) and [DAY_REPORT.md](DAY_REPORT.md).

How each part got there, the comparison with the phase scripts and the findings 1 to 58 (code and documents name them by number) are in [docs/HISTORY.md](docs/HISTORY.md).

## What does not pass

- **The filled `ge_tilt5`, the version to print** (finding 58). Its three flat pits are filled, and the frozen verifier does not pass it: at one place, (−82.3, −43.6, 28.6), the stress reads 500 to 512 MPa on five meshes and counts as rising. All highest stresses are below their limits (673.3 of 706 MPa). At fixed points the stress settles there, at 525.5 MPa, and at 525.8 in the unfilled part, which passes. So it is probably a false alarm (flaw 19 in `break-testing/VERIFIER_FLAWS.md`). **It stays a miss: not shown to pass in titanium** (your decision).
- **All three verifiers call some sharp corners settled** that have no end to their stress. So "passes" means below that no sharp corner was seen: see the next section. The third one has judged every part again, and it is the one in this branch.
- **The GE bracket for a side force, `ge_side5`,** by 0.7%: at most 711.3 of 706 MPa, without any tilt (third verifier). `ge_tilt5` passes with at most 679.2, and with its loads tilted by up to 6°. Every place that made this verdict friendlier settles on a second look. **`ge_side5` stays a miss, `ge_tilt5` is the bracket for real loads** (your decision).
- **The 505.5 g piston without the oil on its inside:** 106% of the yield stress at its temperature with the pressure alone, 102% with the heat (one mesh, PR 17). It was designed for the pressure alone.
- **The suspension upright.** At one sharp inside corner, (9, −21, −45), the stress in cornering keeps rising with every finer mesh: 52, 64, 79, 99 MPa. So no upper bound can be given, although the highest computed stress is 111 of 120 MPa. It is not repaired: your own design will replace it.
- **The GE contest bracket, held at the hole walls only** like GE's winner: 630.4 of 600 MPa near the bolts, 5% too much.
- **The repaired 254 g design, held at the hole walls only:** 686.2 of 600 MPa near the bolts, 14% too much. It needs the rings around the holes.
- **The GE contest bracket when its loads tilt by 5°** ([BREAK_REPORT.md](BREAK_REPORT.md)). It allows 1.4°.
- **GE's winner** has 61 places at sharp corners without a bound, so its 1,229 MPa is the highest computed stress and not an upper bound.
- **The published `phase8-ge-benchmark/ge_bracket_254g.stl`** has a pinhole and two sharp dents. No peak stress can be stated for that file (finding 1).
- **The small plate** in `tests/test_end_to_end.py` meets its stress limit but is often too heavy: 5.8 to 8.7 g from computer to computer, and 7.78 g are allowed. The cure that was tried does not cure it (finding 56). The limit stays. That one check is a test of its own now, `test_open_point_the_plate_is_light`, marked as a known open point, so it no longer turns a run red. The stress check beside it is a real test.
- **The same problem file does not always give the same part.** The number of threads changes it (finding 41), and until 30 December starting a run again did too (finding 57). The heated bracket weighs 39.9 to 40.4 g that way, always within its limits. The restart is repaired: a run that is started again gives the same part now, to the last bit. That is shown for the direct solver, not for the one that takes over when PARDISO is missing. The threads are not repaired.
- **The small bracket designed for the force alone, under force and heat:** 204.1 of 140 MPa and 51.6 of 50 °C (30 December, final code). That is what it is there to show.

- **The GT3 upright if the tires grip with more than 1.59:** it was designed for 1.5 and has 174.7 of 160 MPa with 1.7. The grip is set to **1.8 (estimate)** now, so this part does not do. A new design is job 9 (`gt3-grip18`). Its first run missed too, at a sharp tip in the lower cup. [docs/GT3_UPRIGHT.md](docs/GT3_UPRIGHT.md)

## What the verifier does not see

At a sharp inside corner the calculated stress has no end, so there is no upper bound. The third verifier finds five kinds of such corners that the second one misses, but not these (flaws 15 and 16 in `break-testing/VERIFIER_FLAWS.md`):

- a round shaft that gets thicker through a cone without a fillet, a sharp corner in a wall about one element thick, and the point of a flat pit whose sides rise by less than 18°,
- an inside edge that folds by less than 15°, and in an STL file from elsewhere one that folds by less than 45°.

**The rule: round every inside corner in the drawing**, also the flat ones, with a radius of at least 1.5 times the `mesh_size`. `check` warns only from 35° on.

**Our own two newest parts have such places** (finding 54). `ge_tilt5` has three flat pits and the designed piston two. What the verifier read there is 51 to 71% below the limit. With a radius of 0.2 mm in the pit all five stay below their limits by my estimate, one on the piston by only 7%.
No sharp corner sits on a wall about one element thick. `ge_tilt5` has a filled version now, see "Before printing".

## Final numbers

All from 28 to 30 December and from the third frozen verifier (`caldera/verify.py`, fingerprint `c64a0c045416`). Stresses are "at most", in MPa, unless the table says "computed". The full reports are in `results/verifier-3/final/`, on this computer only.

| Part | Mass | Highest stress (limit) | Near the bolts (limit 600) | Verdict |
|---|---|---|---|---|
| Engine mount | 97.7 g | 271.9 (300) | – | passes |
| Engine mount with less overhang | 113.1 g | 266.3 (300) | – | passes, with 1,493 of 1,500 mm² of overhang |
| Suspension upright | 428.4 g | no bound at one sharp corner. Computed: 111 (120) | – | **does not pass** |
| Bell crank, rounded | 77.1 g | 277.6 (280) | – | passes by 0.9%, less than the check is good for |
| GE contest bracket, bolts hold walls and rings | 284.5 g | 650.6 (706) | 511.2 | passes, tilt up to 1.4° |
| GE contest bracket, walls only | 284.5 g | 682.4 (706) | **630.4** | misses by 5% near the bolts |
| Repaired 254 g design, walls and rings | 268.4 g | 660.8 (706) | 540.5 | passes |
| Repaired 254 g design, walls only | 268.4 g | 690.4 (706) | **686.2** | misses by 14% near the bolts |
| GE bracket for a 5% side force, walls only | 296.9 g | **711.3** (706) | 548.3 | **misses by 0.7%** |
| GE bracket for 5° of tilt, walls only | 297.9 g | 679.2 (706) | 550.3 | passes, tilt up to 6° |
| The same with its pits filled | 297.9 g | 673.3 (706), no bound at one place | 562.9 | **not shown to pass**, probably a false alarm |
| **GT3 upright**, grip 1.5 (estimate), surface to be shot peened | 2547 g | 149.1 (160) | – | passes. **Misses with grip 1.7:** 174.7 |
| GE's winner, walls only | 343.3 g | **1,229 computed** (706). No bound at 61 places | **737.0** | misses |

The model is linear and static, with perfectly rigid supports or free ball joints. Read a peak as good to about 3%. That is why designs keep a margin of 5%.

## Also true now

- `caldera run problem.yaml` turns a problem file into a closed part and a report with a checked peak stress. It stops at a sharp inside corner of the drawing that no design can win against, and names the edge. How to write a problem file: [examples/README.md](examples/README.md).
- One check can need 26 of the 31 GB of memory, for a few minutes at a sharp inside corner. Close other programs first.
- **Heat:** the optimizer knows it, with the gradient that Dexter derived (`caldera/coupled.py`), and `caldera run` takes limits on temperature and stress together. Such a part is **checked, not verified**: the verifier does not know heat, and `verify` refuses it. Evidence and numbers: [HEAT_REPORT.md](HEAT_REPORT.md). The piston: [docs/PISTON.md](docs/PISTON.md).
- **Films:** `caldera run --frames` saves every step of the optimizer, and `films/` makes vertical clips and GLB files from it ([films/README.md](films/README.md)). Only our own examples, never a shape of GE or SimJEB. The part is the same to the last bit with and without it. The clips are in `results/content/`, on this computer only.
- **GT3 upright (31 December, jobs 1 and 2):** `caldera/loads.py` has Dexter's formulas for piston and upright. The part passes with 2547 g and at most 149.1 of 160 MPa, and filled with 149.2.
  Of the estimates the grip matters most: the limit is reached near 1.59. With 0.40 or 0.50 m of height, grip 1.3, no downforce, or cornering and braking at 70% each it passes. A second design without downforce weighs 2467 g (at most 146.0 MPa), so downforce costs 81 g.
  Open: the moments from the offsets (Dexter, by hand), real inputs, and fatigue, which is not calculated. The surface is to be shot peened, so the limit of 160 MPa stays (Dexter, 31 December).
- **Ready to print (job 3):** full size and 60.7% for a Form 4, 258 g of resin. Saved prediction: 1,040 to 1,820 N/mm and a first crack at 1.3 to 4.2 kN with clamped joints ([PRINT_TEST_GT3.md](break-testing/PRINT_TEST_GT3.md)). Open: print it.
- **Piston loads (job 4):** a load case can have an `acceleration`, for the check of a part with heat only. Calculated: firing at the top, pull at the top, side force at 15°. **Firing decides for both pistons.**
  Of the yield stress, hot: solid piston 40% with the oil inside and 47% without (53% with the forces alone); 505.5 g piston 72% and **102% (103%), so it still fails without the oil**. Table: [docs/PISTON.md](docs/PISTON.md).
  Open: the gradient of the acceleration, by hand (LEARNING.md, section 36), and the other points on the list in that document. No new piston is designed before that.
- **What a customer sees (job 5):** `caldera new <name>` writes a problem file with questions, `check` names every blank, and `caldera report <folder>` makes a page that prints on two sheets, with the estimates and what was not checked. The questions: [docs/INTAKE.md](docs/INTAKE.md).
  Made for the GT3 upright and the engine mount (both pass) and the 505.5 g piston (misses: a closed cavity). Open: nobody outside has read one yet.

## Left, in this order

1. **Read and merge PR 23** (`customer-report`). It points at `main` and brings in PR 20, 21 and 22. PR 10 (the plate's cure) stays a draft.
2. **The GT3 upright for grip 1.8 (estimate), shot peened** (job 9), and the moments from the offsets by hand. **Your own upright**, planned for 5 to 10 January, goes into `examples/upright.yaml`: STEP file, loads, material, hub limit.
3. **Print one part, load it, measure it.** One measured number is worth more than another mesh study. The upright is the right part for it. For real loads on a GE bracket it is `ge_tilt5`. For the resin test print the filled `ge_tilt5` and GE's winner: predictions, orientation and reasons are in [PRINT_TEST_2026-12-30.md](break-testing/PRINT_TEST_2026-12-30.md), the files in `results/print-ready/`.
4. **The piston with heat.** Details and sources: `docs/PISTON.md`. Nothing is designed until the first point and the stress limit are there:
   - **Yours:** the gradient of the acceleration load, by hand. Inertia and side force are derived and checked (31 December). **Decided on 30 December:** at most 300 °C for the whole piston, as a concept (PR 15). A lower limit for the ring grooves is wanted later. Without the oil on the inside the solid piston has 257 °C and the 505.5 g one 288 °C.
   - A finished part is calculated both ways, with that oil and without. For the 505.5 g piston neither covers the other: 149 MPa and 73% of the yield stress with it, 117 MPa and 102% without it.
   - A stress limit that falls with the temperature (a new term in the gradient, yours by hand first). Without the oil the pressure alone brings the crown surface of the 505.5 g piston to 106% of its yield stress. Since PR 15 the heat check reads the stress there, against one fixed limit.

**Parked:** the small plate and its cure (PR 10, finding 56). The heat gradient is in now, so it can be taken up again when you want. The next idea is not tried yet: smaller repairs, with thicker walls before a larger radius, and a radius that grows with the miss.

Later: fatigue, contact and bolt preload, buckling as a check inside the package, supports for printing, the same grams on every computer (finding 41), a memory estimate that counts the finest meshes, and `computed` in `summary.json` as the reading of the finest mesh (finding 42). Details: "Future work" in the history.

## Before printing

A part that gets printed goes through both steps, in this order. `ge_tilt5` and the GT3 upright have been through them:

1. **Fill its flat pits:** `caldera fill part.stl problem.yaml`. It only adds material, and a part without pits comes back unchanged. Pits right at an outside edge are not found. `ge_tilt5` had three and has none now. Not filled yet: the designed piston has two, the 284.5 g bracket two, the upright two and the bell crank 16.
2. **Check the filled part again** with the frozen verifier. Filling changes the shape, so the check from before does not count for it. `ge_tilt5` missed here, see the top.

## Your decisions

- **24 December.** Parts are designed with a margin of 5% and judged by the full limits. If a part passes, it is final: no chasing the last gram. You derive fatigue, heat, contact and buckling by hand before anything is built. The old `ge_bracket_254g.stl` stays public with its warning.
- **25 December.** The verifier is fixed and frozen. A change needs your yes, and then all final numbers are calculated again. The 284.5 g bracket stays the contest version, next to two new ones for side loads, held at the hole walls only. The saved print predictions (`break-testing/PRINT_TEST.md`) never change.
- **27 December.** The verifier is repaired once more: a place in doubt gets a new ball around its highest value, and the fifth mesh comes from the ball of the fourth. 7075-T6 gets 2.796 g/cm³. The piston's loads are approved for the study, not for a design with heat: you work out the inertia and the side force of the rod by hand.
- **28 December.** The third verifier stays frozen as it is, with its extra rules, and gets no more repairs. The Linux test may demand the verdict and not the readings alone. The cure for the small plate was tried and failed. So the plate is parked until after the heat gradient, and PR 10 stays a draft. The five flat pits stay, and get filled before a part is printed.
- **30 December.** S = 1 in your hand problem of the coupled gradient is a spring beside the element, as `heat-3` has it. The piston may have 300 °C at most, all of it, as a concept. A lower limit for the ring grooves is wanted later.
- **30 December, later.** `ge_side5` stays a miss, and there is no new round. `ge_tilt5` is the bracket for real loads. Everything comes together in `release-1`. The plate keeps its limit of 7.78 g, as a known open point. When a check changes, every published number that came from it is calculated again before it is merged.
- **30 December, evening.** `ge_bracket_254g_light.stl`, `ge_smooth.stl` and `ge_stress_smooth.stl` leave git. The history is not rewritten, so they stay in the old commits. Flat pits get filled by a command of its own that is off by default.
- **30 December, night.** The miss of the filled `ge_tilt5` stays. It is not shown to pass in titanium, and the verifier stays frozen. This kind of false alarm is on the list for a later version (flaw 19).
- **31 December.** The grip of the upright's tires is 1.8, an estimate. Its surface is shot peened, so its limit of 160 MPa stays. Both are said wherever its result appears.
- **Always.** You merge, nobody else, and nothing is pushed to `main`.

## Where things are

| What | Where |
|---|---|
| The attempt to break everything, and what came of it | `BREAK_REPORT.md`, `break-testing/ROBUSTNESS.md`, `VERIFIER_FLAWS.md`, `SIMJEB.md`, `blind/BLIND.md` |
| The math that is new in the package, with exercises | `LEARNING.md`, `LEARNING_SOLUTIONS.md` |
| Which function came from which phase | `caldera/FROM_THE_PHASES.md` |
| Finished parts and their reports, on this computer only | `results/verifier-3/` (third frozen verifier), `results/verifier-2/` (second), `results/final/` (first), `results/<name>/` (as designed) |
