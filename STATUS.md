# Status of CALDERA

Branch `side-loads`, 30 December 2026. Every number here is calculated, not tested: nothing has been printed or loaded yet.
The last two reports, one page each: [NIGHT_REPORT_2.md](NIGHT_REPORT_2.md) and [DAY_REPORT.md](DAY_REPORT.md).

How each part got there, the comparison with the phase scripts and the findings 1 to 56 (code and documents name them by number) are in
[docs/HISTORY.md](docs/HISTORY.md).

## What does not pass

- **All three verifiers call some sharp corners settled** that have no end to their stress. So "passes" means below that no sharp corner was seen: see the next section. The third one, on the branch `verifier-3`, has judged every part again.
- **The GE bracket for a side force, `ge_side5`,** by 0.7%: at most 711.3 of 706 MPa, without any tilt (third verifier). `ge_tilt5` passes with at most 679.2, and with its loads tilted by up to 6°. Every place that made this verdict friendlier settles on a second look.
- **The 505.5 g piston without the oil on its inside:** 106% of the yield stress at its temperature with the pressure alone, 102% with the heat (one mesh, PR 17). It was designed for the pressure alone.
- **The suspension upright.** At one sharp inside corner, (9, −21, −45), the stress in cornering keeps rising with every finer mesh: 52, 64, 79, 99 MPa.
  So no upper bound can be given, although the highest computed stress is 111 of 120 MPa. It is not repaired: your own design will replace it.
- **The GE contest bracket, held at the hole walls only** like GE's winner: 630.4 of 600 MPa near the bolts, 5% too much.
- **The repaired 254 g design, held at the hole walls only:** 686.2 of 600 MPa near the bolts, 14% too much. It needs the rings around the holes.
- **The GE contest bracket when its loads tilt by 5°** ([BREAK_REPORT.md](BREAK_REPORT.md)). It allows 1.4°.
- **GE's winner** has 61 places at sharp corners without a bound, so its 1,229 MPa is the highest computed stress and not an upper bound.
- **The published `phase8-ge-benchmark/ge_bracket_254g.stl`** has a pinhole and two sharp dents. No peak stress can be stated for that file (finding 1).
- **The small plate** of `test_a_problem_file_becomes_a_part_that_meets_its_limits` meets its limits but is often too heavy: 5.8 to 8.7 g from computer to computer, and the test allows 7.78 g. **The cure that was tried does not cure it** (finding 56), and the plate is
  parked until after the heat gradient. The limit is not changed, so until then this test stays red now and then with the second and third verifier. On the four branches with the first verifier all fast tests pass.
- **One fast test, now and then, on GitHub's Linux computers.** The same code passed, failed (`04629a6`, 25 December) and passed again. In
  `test_a_problem_file_becomes_a_part_that_meets_its_limits` the plate met its limits but weighed 8.32 g, and the test allows 7.78 g. The grams depend on the
  computer (finding 41). Neither the test nor the optimizer was changed. Since 29 December it also fails here on Windows with 2 threads: 8.25 g, the same to the last digit with the code
  from before the heat work.

## What the verifier does not see

At a sharp inside corner the calculated stress has no end, so there is no upper bound. The third verifier finds five kinds of such corners that the second one misses, but not these (flaws 15 and 16 in `break-testing/VERIFIER_FLAWS.md` on `verifier-3`):

- a round shaft that gets thicker through a cone without a fillet, a sharp corner in a wall about one element thick, and the point of a flat pit whose sides rise by less than 18°,
- an inside edge that folds by less than 15°, and in an STL file from elsewhere one that folds by less than 45°.

**The rule: round every inside corner in the drawing**, also the flat ones, with a radius of at least 1.5 times the `mesh_size`. `check` warns only from 35° on.

**Our own two newest parts have such places** (finding 54, PR 9). `ge_tilt5` has three flat pits and the designed piston two. What the verifier read there is 51 to 71% below the limit. With a radius of 0.2 mm in the pit all five stay below their limits by my estimate, one on the piston by only 7%.
No sharp corner sits on a wall about one element thick. The pits stay for now, see "Before printing".

## Final numbers

All from 28 to 30 December and from the third frozen verifier (branch `verifier-3`, fingerprint `c64a0c045416`). Stresses are "at most", in MPa,
unless the table says "computed". The full reports are in `results/verifier-3/final/`, on this computer only.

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
| GE's winner, walls only | 343.3 g | **1,229 computed** (706). No bound at 61 places | **737.0** | misses |

The model is linear and static, with perfectly rigid supports or free ball joints. Read a peak as good to about 3%. That is why designs keep a margin of 5%.

## Also true now

- `caldera run problem.yaml` turns a problem file into a closed part and a report with a checked peak stress. It stops at a sharp inside corner of the drawing
  that no design can win against, and names the edge. How to write a problem file: [examples/README.md](examples/README.md).
- All 488 fast and 11 slow tests pass with the first frozen verifier (25 December, Windows). On GitHub the fast ones pass on Windows and Linux for `side-loads`, `heat-1`, `heat-2` and `piston-0`.
- The test that failed only on Linux demands the verdict now, as you decided (PR 8, finding 55). On `linux-test` the full fast suite passes on Windows and on Linux.
- One check can need 26 of the 31 GB of memory, for a few minutes at a sharp inside corner. Close other programs first.
- **Heat, on the branch `heat-1` only:** `caldera check` calculates the steady temperatures of the solid design space and its thermal stress (`caldera/heat.py`,
  tests in `tests/test_heat.py`). `run`, `preview` and `verify` refuse a problem file with heat. All 542 fast tests pass there (26 December,
  Windows). [NIGHT_REPORT.md](NIGHT_REPORT.md) has the evidence.
- **Heat in the optimizer (H3), on the branch `heat-3` only:** the coupled gradient as Dexter derived it (`caldera/coupled.py`). Every load case says whether it is hot or cold, and
  `max_temperature` is a limit. The gates are the ones named "gate" in `tests/test_coupled.py`: the problem solved by hand, finite differences (1e-6 allowed, 1.6e-8 found), every term left out once, and
  the same results as before without heat, to the last bit.
- **Parts designed for heat (H4), on the branch `heat-4` only:** `caldera run` takes limits on temperature and stress together and checks the finished part on two meshes (`caldera/heat_check.py`).
  Such a part is **checked, not verified**: the verifier does not know heat, and `verify` still refuses it. A small bracket designed for its 8 kN alone (37.1 g) reaches at most 198.8 MPa and 51.4 °C
  when its bearing also gives off 40 W. Designed for both it weighs 39.9 g and reaches 136.2 MPa and 48.2 °C (limits 140 MPa and 50 °C). A review found 13 points in this part of the
  work, all repaired. On GitHub all fast tests pass on Windows, and on Linux one fails, the one that PR 8 repairs. [HEAT_REPORT.md](HEAT_REPORT.md) has the evidence.
- **The piston without the oil on its inside, on the branch `piston-2` only** (30 December, nothing designed): every place gets warmer, the crown 257 instead of 240 °C. So it is on the safe side for the temperature.
  For the stress it is not proven: the highest reading goes up from 65 to 74 MPa, but 36% of the places read lower. A limit of 250 °C cannot be met that way, 300 °C leaves 43 °C in the solid piston and 12 °C in the 505.5 g one.
  **The 505.5 g piston goes past its yield stress without that oil** (106% with the pressure alone, 102% with the heat, one mesh). With the oil it has 73%, but more MPa: 149 against 117. So a finished part is always calculated both ways.
  **The limit is 300 °C for the whole piston, as a concept** (Dexter, 30 December). A lower one for the ring grooves is wanted later. Sources: [docs/PISTON.md](docs/PISTON.md).
- **The heat check reads the stress under a pressure, on the branch `pressure-read` only** (not the verifier). A thick tube under inner pressure: 139.9 MPa at its inner wall, exact 138.8. The crown of the solid piston: at most 26 MPa, 26% of its yield
  stress at 240 °C, and 31% at 257 °C without the oil inside. The optimizer does not steer the stress right under a pressure yet, only the check reads it.
- **Thermal stress on quadratic tets, on the branch `heat-2` only** (`caldera/heat_quadratic.py`): the temperature varies inside each tet. A free block with a linear
  temperature shows no stress (linear tets: 90 MPa). Thick cylinder and hollow sphere converge with order 1.8 to 1.9 (linear tets: 0.8 to 1.0). Calculated, not tested.
  `caldera check` still uses the linear tets.
- None of the three parts was close to buckling (finding 34), but that was checked once, with a separate script and slightly lighter versions of them.

## Left, in this order

1. **Read and merge PR 16** (`side-loads-report`: README, `ROBUSTNESS.md`, `SIDE_LOADS_REPORT.md`, chart, all with the numbers of the third verifier), but only after PR 4 and PR 7. The queue ended on 30 December at 03:10 with every job done.
2. **Decide about `ge_side5`:** leave it as a miss (my advice), or design another round. `ge_tilt5` weighs 1.1 g more and does its job better.
3. **The verifiers of the heat branches:** `verifier-3` and `piston-1` may change again, now that the queue has ended.
4. **The pull requests**, each on top of the one before: PR 4 (`verifier-2`) and PR 3 (`heat-1`) into `side-loads`, PR 7 (`verifier-3`) into `verifier-2`, PR 6 (`heat-2`: quadratic tets, material data) into `heat-1`, PR 5 (`piston-0`) into `heat-2`, and at the end
   `side-loads` into `main`. The three heat branches still have the first verifier until PR 4 and PR 7 are merged into them. `piston-1` only joins `piston-0` and `verifier-3` for the piston in the queue.
   PR 12 (`heat-3`, the coupled gradient) goes into `piston-1`, PR 13 (`heat-4`, parts designed for heat) into `heat-3`, PR 14 (`piston-2`, the piston without the oil on its inside) into `heat-4`,
   PR 15 (`pressure-read`, the heat check reads the stress under a pressure) into `piston-2`, PR 17 (`piston-505`) into `pressure-read`.
   **Into `verifier-3`, possible now:** PR 8 (`linux-test`) and PR 9 (`pits-and-walls`). PR 10 (`plate-cure`) stays a draft, because the plate is parked.
5. **Your own upright**, planned for 5 to 10 January: put its STEP file, loads, material and hub limit into `examples/upright.yaml`. `check` names what does
   not fit within seconds.
6. **Print one part, load it, measure it.** One measured number is worth more than another mesh study. The upright is the right part for it. First come the two steps under "Before printing".
7. **The piston with heat.** Details and sources: `docs/PISTON.md` on `piston-505`. Nothing is designed until the first two are there:
   - **Yours:** the inertia and the side force of the rod, by hand. **Decided on 30 December:** at most 300 °C for the whole piston, as a concept (PR 15). A lower limit for the ring grooves is wanted later. Without the oil on the inside the solid piston has 257 °C and the 505.5 g one 288 °C.
   - A finished part is calculated both ways, with that oil and without. For the 505.5 g piston neither covers the other: 149 MPa and 73% of the yield stress with it, 117 MPa and 102% without it.
   - A stress limit that falls with the temperature (a new term in the gradient, yours by hand first). Without the oil the pressure alone brings the crown surface of the 505.5 g piston to 106% of its yield stress. Since PR 15 the heat check reads the stress there, against one fixed limit.

**Parked until after the heat gradient:** the small plate and its cure (PR 10, finding 56), because the optimizer changes then anyway. The next idea is not tried yet: smaller repairs, with thicker walls before a larger radius, and a radius that grows with the miss.

Later: fatigue, contact and bolt preload, buckling as a check inside the package, supports for printing, the same grams on every computer (finding 41), a memory
estimate that counts the finest meshes, and `computed` in `summary.json` as the reading of the finest mesh (finding 42). Details: "Future work" in the history.

## Before printing

No part has been through these two steps yet. A part that gets printed goes through both, in this order:

1. **A finishing step that fills flat pits.** It has to be built. `break-testing/pits_and_walls.py` (PR 9) finds the pits, except right at an outside edge. `ge_tilt5` has three, the designed piston two, the 284.5 g bracket two, the upright two and the bell crank 16.
2. **A new check of the filled part** with the frozen verifier. Filling changes the shape, so the check from before does not count for it.

## Your decisions

- **23 December.** GE's and SimJEB's files, and shapes made from them, stay out of git. The smallest gap in the GE bracket stays 2.54 mm. The upright keeps its
  placeholder loads until you set your own. The claim of 682 MPa for the 254 g part is withdrawn, and Phase 10's chain is not run again.
- **24 December.** Parts are designed with a margin of 5% and judged by the full limits. If a part passes, it is final: no chasing the last gram. You derive
  fatigue, heat, contact and buckling by hand before anything is built. The old `ge_bracket_254g.stl` stays public with its warning.
- **25 December.** The verifier is fixed and frozen. A change needs your yes, and then all final numbers are calculated again. The 284.5 g bracket stays the
  contest version, next to two new ones for side loads, held at the hole walls only. The saved print predictions (`break-testing/PRINT_TEST.md`) never change.
- **26 December.** The upright is not repaired. Heat in 3D is built up to thermal stress (H1, H2). The coupled gradient waits until you have derived it.
- **27 December.** The verifier is repaired once more: a place in doubt gets a new ball around its highest value, and the fifth mesh comes from the ball of the fourth. 7075-T6 gets 2.796 g/cm³. The piston's loads are approved for the study, not for a design with
  heat: you work out the inertia and the side force of the rod by hand.
- **28 December.** The third verifier stays frozen as it is, with its extra rules, and gets no more repairs. The Linux test may demand the verdict and not the readings alone. The cure for the
  small plate was tried and failed. So the plate is parked until after the heat gradient, and PR 10 stays a draft. The five flat pits stay, and get filled before a part is printed.
- **30 December.** S = 1 in your hand problem of the coupled gradient is a spring beside the element, as `heat-3` has it. The piston may have 300 °C at most, all of it, as a concept. A lower limit for the ring grooves is wanted later.
- **Always.** You merge, nobody else, and nothing is pushed to `main`.

## Where things are

| What | Where |
|---|---|
| The attempt to break everything, and what came of it | `BREAK_REPORT.md`, `break-testing/ROBUSTNESS.md`, `VERIFIER_FLAWS.md`, `SIMJEB.md`, `blind/BLIND.md` |
| The math that is new in the package, with exercises | `LEARNING.md`, `LEARNING_SOLUTIONS.md` |
| Which function came from which phase | `caldera/FROM_THE_PHASES.md` |
| Finished parts and their reports, on this computer only | `results/verifier-3/` (third frozen verifier), `results/verifier-2/` (second), `results/final/` (first), `results/<name>/` (as designed) |
