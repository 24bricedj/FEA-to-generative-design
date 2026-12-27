# Status of CALDERA

Branch `side-loads`, 27 December 2026. Every number here is calculated, not tested: nothing has been printed or loaded yet.
The last working day on one page: [DAY_REPORT.md](DAY_REPORT.md).

How each part got there, the comparison with the phase scripts and the findings 1 to 46 (code and documents name them by number) are in
[docs/HISTORY.md](docs/HISTORY.md).

## What does not pass

- **Both new GE brackets for side loads.** The first verifier passed them under ten load cases and not under four of these ten, so it was wrong (finding 43). The second one, on the
  branch `verifier-2`, says that both miss under their ten: one place on each still rises on the fourth mesh, so it has no upper bound (limit 706 MPa). `ge_tilt5`: 545, 548, 554,
  559 MPa at (−82, −23, 38). `ge_side5`: 640, 643, 646, 650 MPa at (−82, −52, 25). At fixed
  points there both settle, at 529 and 656 MPa, so these rises are probably none (flaw 6). They count until you have decided.
- **The suspension upright.** At one sharp inside corner, (9, −21, −45), the stress in cornering keeps rising with every finer mesh: 67, 73, 79, 99 MPa.
  So no upper bound can be given, although the highest computed stress is 111 of 120 MPa. It is not repaired: your own design will replace it.
- **The GE contest bracket, held at the hole walls only** like GE's winner: 626.3 of 600 MPa near the bolts, 4% too much.
- **The repaired 254 g design, held at the hole walls only:** 682.2 of 600 MPa near the bolts, 14% too much. It needs the rings around the holes.
- **The GE contest bracket when its loads tilt by 5°** ([BREAK_REPORT.md](BREAK_REPORT.md)). How far each bracket may tilt is being calculated again.
- **GE's winner** has 12 sharp corners without a bound, so its 1,229 MPa is the highest computed stress and not an upper bound.
- **The published `phase8-ge-benchmark/ge_bracket_254g.stl`** has a pinhole and two sharp dents. No peak stress can be stated for that file (finding 1).
- **One fast test on most of GitHub's Linux computers.** In `test_a_problem_file_becomes_a_part_that_meets_its_limits` the plate meets its limits but weighs 8.32 g, and the
  test allows 7.78 g. The reason is the processor (finding 44). The limit was not raised. A fix is proposed in DAY_REPORT.md.

## Final numbers

**They are being calculated again, so every verdict here is provisional.** All from 25 December and from the first frozen verifier: `caldera/verify.py` of commit `2f7c1dd`, fingerprint `9ca5e5a6d5b5`. Stresses are "at most", in MPa,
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
| GE bracket for a 5% side force, walls only | 296.9 g | 699.5 (706) | 549.6 | **misses** with the second verifier, see above |
| GE's winner, walls only | 343.3 g | **1,229 computed** (706). No bound at 12 sharp corners | **731.6** | misses |

The model is linear and static, with perfectly rigid supports or free ball joints. Read a peak as good to about 3%. That is why designs keep a margin of 5%.

## Also true now

- `caldera run problem.yaml` turns a problem file into a closed part and a report with a checked peak stress. It stops at a sharp inside corner of the drawing
  that no design can win against, and names the edge. How to write a problem file: [examples/README.md](examples/README.md).
- All 488 fast and 11 slow tests pass with the frozen verifier (25 December, Windows). On GitHub the fast ones pass on Windows, and on Linux
  except for the one above.
- One check can need 26 of the 31 GB of memory, for a few minutes at a sharp inside corner. Close other programs first.
- None of the three parts was close to buckling (finding 34), but that was checked once, with a separate script and slightly lighter versions of them.

## Left, in this order

1. **The queue**, running since 27 December in its own window: all final numbers and the tilt study with the second verifier, then the piston. 25 jobs, about a day by my estimate. It was started again at 15:07
   with repaired scripts. The line before that says FAILED because the code changed. Its number was stored and counts.
   `results/verifier-2/overnight/summary.txt` says how far it is. If the window was closed, `break-testing/overnight.py` in `results/worktrees/verifier-2` goes on where it stopped. While it runs, no Python file and no
   example in that folder may change, and `results/worktrees/piston-0` has to stay.
2. **Old and new side by side:** `break-testing/old_and_new.py` in the same folder writes `results/verifier-2/old_and_new.md`. It marks every verdict that got friendlier. Each of those needs a look with `second_look.py` first.
3. **The writing,** from the new numbers: README, the table above, `break-testing/ROBUSTNESS.md`, `SIDE_LOADS_REPORT.md`, and the chart `results/verifier-2/ge_tilt.png`. Drafts with old numbers are in `results/_work/side_loads/`.
4. **The pull requests**, each on top of the one before: PR 4 (`verifier-2`) and PR 3 (`heat-1`) into `side-loads`, PR 6 (`heat-2`: quadratic tets, material data) into `heat-1`, PR 5 (`piston-0`) into `heat-2`, and at the end
   `side-loads` into `main`. The three heat branches still have the first verifier until PR 4 is merged into them.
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

**Open for you, from 27 December** (DAY_REPORT.md): when a stress counts as rising (flaw 6), one sentence in `verify.py` that is not exact (flaw 7), the proposed fix for the
Linux test, the loads of the piston, the density of 7075-T6.

**Open for you:** the old `ge_bracket_254g.stl` is still public. Replace it, remove it, or leave it with its warning? I would leave it: it is part of the record
of Phase 10, and the README says what is wrong with it.

## Where things are

| What | Where |
|---|---|
| The attempt to break everything, and what came of it | `BREAK_REPORT.md`, `break-testing/ROBUSTNESS.md`, `VERIFIER_FLAWS.md`, `SIMJEB.md`, `blind/BLIND.md` |
| The math that is new in the package, with exercises | `LEARNING.md`, `LEARNING_SOLUTIONS.md` |
| Which function came from which phase | `caldera/FROM_THE_PHASES.md` |
| Finished parts and their reports, on this computer only | `results/verifier-2/` (second frozen verifier), `results/final/` (first one), `results/<name>/` (as designed) |
