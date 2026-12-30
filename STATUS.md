# Status of CALDERA

Branch `side-loads`, 26 December 2026. Every number here is calculated, not tested: nothing has been printed or loaded yet.

How each part got there, the comparison with the phase scripts and the findings 1 to 42 (code and documents name them by number) are in
[docs/HISTORY.md](docs/HISTORY.md).

## What does not pass

- **The suspension upright.** At one sharp inside corner, (9, −21, −45), the stress in cornering keeps rising with every finer mesh: 67, 73, 79, 99 MPa.
  So no upper bound can be given, although the highest computed stress is 111 of 120 MPa. It is not repaired: your own design will replace it.
- **The GE contest bracket, held at the hole walls only** like GE's winner: 626.3 of 600 MPa near the bolts, 4% too much.
- **The repaired 254 g design, held at the hole walls only:** 682.2 of 600 MPa near the bolts, 14% too much. It needs the rings around the holes.
- **The GE contest bracket when its loads tilt by 5°** ([BREAK_REPORT.md](BREAK_REPORT.md)). How far each bracket may tilt is being calculated.
- **GE's winner** has 12 sharp corners without a bound, so its 1,229 MPa is the highest computed stress and not an upper bound.
- **The published `phase8-ge-benchmark/ge_bracket_254g.stl`** has a pinhole and two sharp dents. No peak stress can be stated for that file (finding 1).
- **One fast test, now and then, on GitHub's Linux computers.** The same code passed, failed (`04629a6`, 25 December) and passed again. In
  `test_a_problem_file_becomes_a_part_that_meets_its_limits` the plate met its limits but weighed 8.32 g, and the test allows 7.78 g. The grams depend on the
  computer (finding 41). Neither the test nor the optimizer was changed. Since 29 December it also fails here on Windows with 2 threads: 8.25 g, the same to the last digit with the code
  from before the heat work.

## Final numbers

All from 25 December and from the frozen verifier: `caldera/verify.py` of commit `2f7c1dd`, fingerprint `9ca5e5a6d5b5`. Stresses are "at most", in MPa,
unless the table says "computed". The full reports are in `results/final/`, on this computer only.

| Part | Mass | Highest stress (limit) | Near the bolts (limit 600) | Verdict |
|---|---|---|---|---|
| Engine mount | 98.1 g | 270.5 (300) | – | passes |
| Engine mount with less overhang | 113.7 g | 265.0 (300) | – | passes |
| Suspension upright | 428.4 g | no bound at one sharp corner. Computed: 111 (120) | – | **does not pass** |
| Bell crank, rounded | 77.5 g | 272.6 (280) | – | passes |
| GE contest bracket, bolts hold walls and rings | 284.5 g | 644.6 (706) | 520.3 | passes |
| GE contest bracket, walls only | 284.5 g | 668.4 (706) | **626.3** | misses by 4% near the bolts |
| Repaired 254 g design, walls and rings | 268.4 g | 655.2 (706) | 536.2 | passes |
| Repaired 254 g design, walls only | 268.4 g | 684.6 (706) | **682.2** | misses by 14% near the bolts |
| GE bracket for a 5% side force, walls only | 296.9 g | 699.5 (706) | 549.6 | passes |
| GE's winner, walls only | 343.3 g | **1,229 computed** (706). No bound at 12 sharp corners | **731.6** | misses |

The model is linear and static, with perfectly rigid supports or free ball joints. Read a peak as good to about 3%. That is why designs keep a margin of 5%.

## Also true now

- `caldera run problem.yaml` turns a problem file into a closed part and a report with a checked peak stress. It stops at a sharp inside corner of the drawing
  that no design can win against, and names the edge. How to write a problem file: [examples/README.md](examples/README.md).
- All 488 fast and 11 slow tests pass with the frozen verifier (25 December, Windows). On GitHub the fast ones pass on Windows, and on Linux
  except for the one above.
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

1. **The queue** `break-testing/overnight.py`, started on 26 December at 21:11 in its own window: design the bracket for pulls tilted by 5°, judge it, find the
   tilt that every GE bracket allows, draw `images/ge_tilt.png`. `results/overnight/summary.txt` says how far it is. After an interruption the same command goes
   on where it stopped. While it runs, nothing may change under `caldera/`, `break-testing/*.py` or `examples/ge_*.yaml`, and this folder stays on `side-loads`.
2. **The writing:** the tilt results in the README, here and in `break-testing/ROBUSTNESS.md`, and the one page report `SIDE_LOADS_REPORT.md`. Drafts are in
   `results/_work/side_loads/`, on this computer only.
3. **The pull request of `side-loads`**, in PowerShell. The tests only have to run again if code changes.
   ```
   & "C:\Program Files\GitHub CLI\gh.exe" pr create --base main --head side-loads --title "Side loads: frozen verifier, two new GE brackets, allowed tilt" --body-file SIDE_LOADS_REPORT.md
   ```
4. **Heat in 3D**, branch `heat-1`: steady conduction (H1), thermal load and thermal stress (H2) are built. Read its pull request against `side-loads`, and
   answer questions 22 and 23 in `LEARNING.md` by hand.
5. **Your own upright**, planned for 5 to 10 January: put its STEP file, loads, material and hub limit into `examples/upright.yaml`. `check` names what does
   not fit within seconds.
6. **Print one part, load it, measure it.** One measured number is worth more than another mesh study. The upright is the right part for it.

Later: fatigue, contact and bolt preload, buckling as a check inside the package, supports for printing, the same grams on every computer (finding 41), a memory
estimate that counts the finest meshes, and `computed` in `summary.json` as the reading of the finest mesh (finding 42). Details: "Future work" in the history.

## Your decisions

- **23 December.** GE's and SimJEB's files, and shapes made from them, stay out of git. The smallest gap in the GE bracket stays 2.54 mm. The upright keeps its
  placeholder loads until you set your own. The claim of 682 MPa for the 254 g part is withdrawn, and Phase 10's chain is not run again.
- **24 December.** Parts are designed with a margin of 5% and judged by the full limits. If a part passes, it is final: no chasing the last gram. You derive
  fatigue, heat, contact and buckling by hand before anything is built.
- **25 December.** The verifier is fixed and frozen. A change needs your yes, and then all final numbers are calculated again. The 284.5 g bracket stays the
  contest version, next to two new ones for side loads, held at the hole walls only. The saved print predictions (`break-testing/PRINT_TEST.md`) never change.
- **26 December.** The upright is not repaired. Heat in 3D is built up to thermal stress (H1, H2). The coupled gradient waits until you have derived it.
- **Always.** You merge, nobody else, and nothing is pushed to `main`.

**Open for you:** the old `ge_bracket_254g.stl` is still public. Replace it, remove it, or leave it with its warning? I would leave it: it is part of the record
of Phase 10, and the README says what is wrong with it.

## Where things are

| What | Where |
|---|---|
| The attempt to break everything, and what came of it | `BREAK_REPORT.md`, `break-testing/ROBUSTNESS.md`, `VERIFIER_FLAWS.md`, `SIMJEB.md`, `blind/BLIND.md` |
| The math that is new in the package, with exercises | `LEARNING.md`, `LEARNING_SOLUTIONS.md` |
| Which function came from which phase | `caldera/FROM_THE_PHASES.md` |
| Finished parts and their reports, on this computer only | `results/final/` (frozen verifier), `results/<name>/` (as designed) |
