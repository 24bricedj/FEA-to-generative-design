# History of CALDERA

Below the line is `STATUS.md` as it was on 25 December 2026, 17:05, unchanged. It was moved here on 26 December, so that [STATUS.md](../STATUS.md) can stay short. What STATUS.md says today counts, not this.

Code and documents name findings by their number: they are at the end, [1 to 42](#findings-so-far). Paths and links below count from the project folder, not from `docs/`.

---

# Status of the `caldera/` package

Branch `side-loads`. Updated 2026-12-25.

**The testing phase** (25 December, merged) tried to break all of this: [`BREAK_REPORT.md`](../BREAK_REPORT.md). The GE bracket misses its limit when its loads tilt by 5°, and it was held differently from GE's winner.

## Resume here

Paused on 25 December 2026, 17:05. Nothing is running.

**Done:** the README about the bolt supports (decision 1). The verifier is fixed, tested and frozen, and every finished part was judged again (2). `run` stops at sharp corners of the drawing (3). The bracket for a 5% side force is designed and final (half of 4).

**Final numbers**, all from the frozen verifier (`caldera/verify.py` of `2f7c1dd`, fingerprint `9ca5e5a6d5b5`). Stresses are "at most", in MPa. The full reports are in `results/final/`, on this computer only.

| Part | Mass | Highest stress (limit) | Near the bolts (limit 600) | 24 December | Verdict |
|---|---|---|---|---|---|
| Engine mount | 98.1 g | 270.5 (300) | – | 271 | passes |
| Engine mount with less overhang | 113.7 g | 265.0 (300) | – | 265 | passes |
| Suspension upright | 428.4 g | no bound at one sharp corner. Computed: 111 (120) | – | 114 | **no longer passes** |
| Bell crank, rounded | 77.5 g | 272.6 (280) | – | 273 | passes |
| GE contest bracket, bolts hold walls and rings | 284.5 g | 644.6 (706) | 520.3 | 645, 523 | passes |
| GE contest bracket, walls only | 284.5 g | 668.4 (706) | **626.3** | 691, 626 | misses by 4% near the bolts |
| Repaired 254 g design, walls and rings | 268.4 g | 655.2 (706) | 536.2 | 656, 551 | passes |
| Repaired 254 g design, walls only | 268.4 g | 684.6 (706) | **682.2** | never checked | **misses by 14% near the bolts** |
| **New: 5% side force, walls only** | 296.9 g | 699.5 (706) | 549.6 | – | passed then, **misses** with the second verifier (finding 43) |
| GE's winner, walls only | 343.3 g | **1,229 computed** (706). No bound at 12 sharp corners | **731.6** | 1,229 computed, 741 | misses |

**New, and not good:**

- **The upright no longer passes.** At one sharp inside corner, (9, −21, −45), the stress in cornering keeps rising with every finer mesh: 67, 73, 79, 99 MPa. So no upper bound can be given, although the highest computed stress is 111 of 120 MPa.
- **The repaired 254 g design needs the rings.** Held at the hole walls only, it misses its bolt limit by 14%.
- GE's winner has 12 sharp corners without a bound, not 3. Its 1,229 MPa stays.

**All other numbers in this file and in the README are still from 24 December.**

**Left**, in this order, one at a time. The commands start in the project folder and work in PowerShell and in Git Bash.

1. Design the bracket for a tilt of 5° (4 to 5 hours). If it is interrupted, the same commands go on from the last stored step.
   ```
   cd results/code/2f7c1dd
   ../../../.venv/Scripts/python -m caldera run ../../../examples/ge_bracket_tilt5.yaml --out ../../ge_bracket_tilt5
   cd ../../..
   ```
2. Judge its final part on its own (half an hour).
   ```
   .venv/Scripts/python break-testing/final_numbers.py ge_tilt5
   ```
3. Tilt study. My estimate is 1 to 3 hours per line: one check takes 15 to 30 minutes, and a line needs 3 to 6. Angles that are done are not repeated. The last four lines are extras.
   ```
   .venv/Scripts/python break-testing/tilt_study.py ge_bracket 5 10 allowed
   .venv/Scripts/python break-testing/tilt_study.py ge_side5 0 5 10 allowed
   .venv/Scripts/python break-testing/tilt_study.py ge_tilt5 0 5 10 allowed
   .venv/Scripts/python break-testing/tilt_study.py ge_winner 0 5 10
   .venv/Scripts/python break-testing/tilt_study.py ge_254g 5 10 allowed
   .venv/Scripts/python break-testing/tilt_study.py ge_tilt5 pin allowed
   .venv/Scripts/python break-testing/tilt_study.py ge_side5 pin allowed
   .venv/Scripts/python break-testing/tilt_study.py ge_bracket pin allowed
   ```
4. Table and chart of mass against allowed tilt.
   ```
   .venv/Scripts/python -X utf8 break-testing/tilt_chart.py images/ge_tilt.png
   ```
5. **To decide:** repair the upright, or write in the README that it does not pass? To repair it (up to 2 hours, its mass will change), work on a copy, so that the old part stays:
   ```
   cp -r results/upright results/upright_2
   .venv/Scripts/python -m caldera run examples/upright.yaml --out results/upright_2
   ```
6. Writing, no command: the new numbers in the README, in this file and in `break-testing/ROBUSTNESS.md`, and the one page report `SIDE_LOADS_REPORT.md`. Drafts are in `results/_work/side_loads/`, on this computer only.
7. Open the pull request, in PowerShell. Never merge it. The tests only have to run again if code changes: all 488 fast and 11 slow ones passed with this code.
   ```
   & "C:\Program Files\GitHub CLI\gh.exe" pr create --base main --head side-loads --title "Side loads: frozen verifier, two new GE brackets, allowed tilt" --body-file SIDE_LOADS_REPORT.md
   ```

## Now: branch `side-loads`

| | Step | State |
|---|---|---|
| 1 | README: what the bolts are really held by, 626 MPa beside 523 | done |
| 2 | Verifier flaws 1, 2 and 3 (`break-testing/VERIFIER_FLAWS.md`), each with a test that fails first. Then all final numbers again | done. Frozen with commit `2f7c1dd`, and every finished part is judged again (table above). The new numbers are not in the README yet |
| 3 | `caldera run` stops when a sharp inside corner of the drawing decides the result, and names the corner | done. The two parts from the blind trial that failed at such corners now stop after round 1 and name the edges I had to find by hand (`break-testing/blind/BLIND.md`) |
| 4 | Two new GE brackets from scratch, held at the hole walls only: one for a side force of 5% of each pull, one for pulls tilted by 5° | the side force bracket is done after 3 rounds: **296.9 g, at most 700 of 706 MPa, near the bolts 550 of 600**, thinnest wall 1.41 mm. Round 1 (286.0 g) missed by 11.5%. Round 2 (293.7 g) missed by 28%, because the optimizer had opened a small hole in a loaded web. The frozen verifier judged the part once more on its own and found the same, so these numbers are final. The tilt bracket is not started |
| 5 | Verify both, tilt study, table and chart of mass against allowed tilt | scripts are written (`break-testing/tilt_study.py`, `tilt_chart.py`), nothing has been run |
| 6 | One page report | open |

Fixed by decision: the 284.5 g bracket stays the contest version, the margin stays 5%, the saved print predictions stay as they are.

**The side force design started before the verifier was fixed.** Its first part was still designed next to the old verifier, but nothing was judged by it: I moved the run to the fixed code first. It works from its own
read-only copy in `results/code/`, so no edit in `caldera/` can reach it. From round 2 on that is the frozen code. Its last part was then judged again by the frozen verifier on its own, and only those numbers are reported.

## In short

**Still the numbers of 24 December. The new ones are under [Resume here](#resume-here), and the upright no longer passes.**

`caldera run problem.yaml` turns a problem file into a closed, printable part and a report with a checked peak stress. Three parts were made this way, and each one meets all its limits. All numbers here come from one version of the
verifier (code `3b7c3d4` to `c6b773b`, 24 December), and all three parts were designed with a margin of 5% below their stress limits:

| Part | Mass | Verified peak stress (limit) | Thinnest wall (minimum) | Holes | Time, next to other runs |
|---|---|---|---|---|---|
| Engine mount | 98.1 g from a block of 748 g | at most 271 (300) MPa | 1.65 (1.5) mm | 5, all from the CAD file | 38 minutes |
| Suspension upright, placeholder loads | 428 g from 2,501 g | at most 114 (120) MPa. The hub moves 0.077 (0.15) mm | 3.24 (3) mm | 8 from the CAD file, 22 of the optimizer | 116 minutes |
| **GE bracket, final design** | **284.5 g** from 2,071 g | **at most 645 (706) MPa. At the bolts at most 523 (600) MPa** | **1.40 (1.27) mm** | 6 of the design space, 3 of the optimizer | 96 minutes |

- **The GE bracket is final.** One run from the problem file, designed for 670 MPa and 570 at the bolts, judged by 706 and 600. The first part missed by 12% at a bolt. After one correction round it passes with 9% to spare, at the bolts with 12%.
  That is with the bolts held at the walls of their holes and at the flat rings around them, as in GE's design space. GE's winner is held at the walls only. Held like that, this part has at most 691 of 706 MPa, but **626 of 600 MPa at a bolt: it misses by 4%**.
  Against the winner, held in the same way, it has 17% less mass and a little over half the peak stress, and it is stiffer in all four load cases.
- **The repaired 254 g design passes too, and it is 16 g lighter:** 268.4 g, at most 656 of 706 MPa, at the bolts 551 of 600. Which of the two you show is your choice (section 4).
- **On your computer:** open `report.html` in `results/engine_mount`, `results/upright` and `results/ge_bracket`. The part itself is `part.stl` beside it. Results of older versions are in `results/earlier`.
- **Tests:** all 488 fast and all 11 slow ones pass with the frozen verifier (25 December, on Windows). On GitHub the fast ones pass on Windows and Linux.
- **Nothing has been printed or loaded yet.** All of this is the result of a linear model.
- **The 682 MPa claim for the 254 g part is withdrawn** (23 December). With force-loaded cuts the highest computed stress is 696 MPa and the upper bound 760 MPa; 4 of 88 checks are over the 706 MPa limit.
  The README on this branch says so. `main` still shows the old number until this branch is merged.
- **My own "at most 676 MPa" from 23 December was too low as well.** It was for a new GE design of 265.3 g without a margin. Four more flaws turned up when I looked into places whose stress kept rising (findings 36 to 39). All four are
  corrected and have tests. With them that design has at most 712 of 706 MPa, so the design with a margin replaces it.
- **Left over:** section 5, "Future work". Your decisions: section 4.

## The GE bracket

Limits: 706 MPa, and 600 MPa closer than 10 mm to a bolt (Phase 10's rule). Walls at least 1.27 mm. All four rows come from the same version of the verifier.

| | Mass | Verified peak stress | Thinnest wall | Holes | State |
|---|---|---|---|---|---|
| **1. The final design:** `examples/ge_bracket.yaml`, from scratch, designed for 670 and 570 MPa | **284.5 g** | **at most 645 of 706 MPa. At the bolts at most 523 of 600 MPa** | **1.40 mm** | **9** (6 of the design space, 3 of the optimizer) | **meets every limit**, two rounds |
| 2. The 254 g design of Phase 10 with a new surface, stronger where it was too hot | 268.4 g | at most 656 of 706 MPa. At the bolts at most 551 of 600 MPa | 1.39 mm | 7 (6 + 1) | meets every limit after 2 rounds of repairs |
| 3. The first new design, without a margin (23 December) | 265.3 g | at most 712 of 706 MPa (first reported as 676). At the bolts at most 564 of 600 MPa | 1.40 mm | 9 (6 + 3) | 0.8% over its limit, replaced by 1 |
| 4. GE's winner | 344.7 g in SimJEB's model (GE's article says 327 g) | 1,229 MPa computed, at most 1,249 (torsion). At the bolts at most 741 of 600 MPa. 3 sharp inside corners are left out: no bound there | 1.17 mm | 6 | misses our limits |

**Against the winner, by the same verifier and held in the same way** (at the walls of the bolt holes only), the final design has 17% less mass (13% less than the 327 g in GE's article) and a little over half the peak stress: at most 691 against
1,229 MPa. It is stiffer in all four load cases: its compliance is 62, 87, 74 and 87% of the winner's (vertical, horizontal, 42°, torsion). At a bolt it then misses its own limit by 4% (626 of 600 MPa). Held at the rings too, as in the table, the numbers are
645 MPa and 58, 79, 70 and 82%. The winner's published 865 MPa comes from linear elements in a wall of 2.4 mm. With quadratic elements the very same
mesh reads 1,077 MPa (finding 30). This does not mean that the winner would break: a linear model cannot say that, and under GE's axial test loads only one of the ten printed finalists failed. The README has the comparison,
with what it does not say.

**How it got there.** It started from the problem file alone. No density and no stress correction of Phase 10 went into it, only Phase 10's rule for the bolts and its constants for the optimizer. The first part had 281.1 g and
missed by 12%: at most 781 of 706 MPa, and 672 of 600 at the bolts. The optimizer was told so, went on for 56 steps and added 3.5 g. The narrowest gap is 3.33 mm (2.54 needed). The part is `results/ge_bracket/part.stl` on your computer.

**Why is it heavier than the other two?** The optimizer ended in another layout. The margin alone does not explain it: the repaired 254 g design has nearly the same margin with 268.4 g. That design went through Phase 10's long chain
of optimizations, and here it only got more material at its hot places. The new one comes from one command. In return it is the stiffer one, and it has more room at the bolts.

**Why 268 g and not 254?** The design is the same, element by element. Phase 10 blurred the solid zones around bolts and pin and counted them as 48.1 g. Really solid they are 52.9 g. Bringing thin walls and narrow gaps up to
their minimum adds 2.0 g, and the two rounds of repairs 7.2 g. They took its stress from 949 to 784 to 656 MPa. The part is `results/ge_254g/part.stl` on your computer.

Your input files are unpacked. The mesh hash matches, and so do all other checksums. `ge_jk3_ckpt.npz` is in the manifest but not in the zip; nothing needs it.

## Changed since 23 December

- A part that is a little too hot gets more material only at the hot places (finding 26). For a part that is far over its limit, repairs are no substitute for the optimizer (finding 31).
- `margin: 5%` keeps the design 5% below every stress limit. The finished part is judged by the full limits (finding 40). All three examples use it.
- `caldera run problem.yaml --design rho.npy` makes a verified part from a density that exists already.
- `max_overhang` limits the undersides that need support when printing. The engine mount with half of them (1,494 of 1,500 mm²): 113.7 g, at most 265 of 300 MPa, three rounds.
- `check` finds more mistakes before the long run (finding 33): one wrong bolt centre among several, a wrong radius (it lists the holes that are there), a mesh that is too fine for the memory. It also shows the force and moment that each load case adds up to.

## 1. What runs end to end

```
pip install -e .
python -m caldera run examples/engine_mount.yaml
```

A problem file and a STEP file go in. `results/engine_mount/` comes out: the part (`part.stl`), its stress and displacement for ParaView
(`part.vtu`), the report (`report.html`) and the same numbers for other programs (`summary.json`).

The engine mount (our own part, 3 load cases, limit 300 MPa) becomes a 98.1 g part from a 748 g block. Its verified peak stress is at most 271 MPa. It is
closed and in one piece, has the 5 holes of the CAD file and no others, and no wall is thinner than 1.65 mm (1.5 asked). That took 38 minutes next to other runs on the same
computer. The first two of its three rounds missed the limit, by 3 and 6%. Each time the layout was kept and a few hot places got a larger radius or a thicker wall, 1.4 g in all.

```
python -m caldera check   problem.yaml            # complete? possible at all? (seconds)
python -m caldera preview problem.yaml            # a coarse design, not verified
python -m caldera run     problem.yaml            # -> results/<name>/
python -m caldera verify  part.stl problem.yaml   # judge a part that was made elsewhere
python -m caldera run     problem.yaml --design rho.npy   # a verified part from a density that exists already
```

## 2. Results against the reference table

| Check | Expected | Got | Mismatch |
|---|---|---|---|
| 2D MBB beam, MMA vs OC | 202.41 vs 202.77 | 202.41 vs 202.77 with NumPy 2.3.5; 202.24 vs 202.77 with 2.5.5 | explained: MMA's last steps wander within 0.1%, and rounding decides where it stops |
| 2D L-bracket at 200 MPa | 0.311 | 0.311 | none |
| Phase 7 fine bracket | c = 4.954 | 4.9540, with the phase scripts and with the package | none |
| Solver vs OptiStruct on the GE winner | 0.00% x 3, 1.93% in torsion | better than 0.001% in all four | the 1.93% was an error in the torsion load (finding 3) |
| GE part ref2 | 387 g, 481 MPa | not repeated | its density field is not on this machine. The 481 MPa came from a single 1 mm mesh |
| GE part jk3 | 254 g, at most 682 MPa | the design: 254 g, and all eight peaks of its log. Its STL: **682 MPa is withdrawn**. As a sound part: 268.4 g, at most 656 MPa | the old method read too low in thin walls (finding 1), and the old mass left out half of the rims of the solid zones |
| Gradients vs finite differences | about 1e-6 | 1e-6 or better for every objective and limit | none |

## 3. Recommendations, most useful first

**Method**

1. **Quote 284.5 g and at most 645 MPa for the GE bracket, not 254 g.** The published STL has a pinhole and two sharp dents, so no peak stress can be stated for it, not even a high one. The new part passes
   every check. Next to it you can quote the winner: 345 g and 1,229 MPa by the same verifier. The fair number of yours beside it is then 691 MPa, because the winner is held at the hole walls only. Always say that both are results of a linear model, and that nothing of yours has been tested yet.
2. **Ask for a sensible `min_gap`, not a large one.** Half of it is the smallest radius of every inside corner, and each of them costs weight. 8 instead of 5 mm lowered the peak of the upright by 7% for 1% more weight
   (finding 20). The corners that are still too hot get a larger radius by themselves now, and only they (finding 26).
3. **Read a verified peak as good to about 3%, and design with `margin: 5%`.** The error band of the meshes is good to about 1% (128 places, finding 15). How exactly the triangles follow the surface can add up to 3%
   (findings 36 to 39). So a part that ends 1% below its limit may be 1% above it. The margin ends that guessing (finding 40). The three parts are 3 to 7% heavier with it than without.

**Architecture**

1. **Run the fast tests on every push**, on Windows and Linux (GitHub Actions). They need no licensed data. The first run on Linux failed a test that
   Windows had passed by luck (finding 19), and the first fresh install lacked a package.
2. **New work only in `caldera/`.** The phase folders stay as the history of the project. They hold several copies of the same functions.
3. **Install from `requirements-lock.txt` for every number you publish.** A different NumPy changed the last digits, the design followed another path, and
   the third round of the engine mount missed its limit by 1.2% instead of passing.
4. **Where later pieces go.** Fatigue: a second judge that reads the verified stress (`verify.py`), and later one more limit in `responses.py`.
   Heat: one more field and load in `model.py`. Neither needs a change of the optimizer.

**Roadmap**

1. **Print one part and load it.** Everything so far was compared with other calculations. One measured displacement or failure load is worth more than
   another mesh study. The upright is the right part for it, because its design belongs to you.
2. **Fatigue before anything else that is new.** These parts are close to their stress limit almost everywhere, which is the worst case under repeated loads.
3. **Then contact and bolt preload.** Closer than 3 to 5 mm to a joint the stress is not read, and a support is either rigid or turns freely.
   Buckling can wait: the three parts are far from it (finding 34). A part with longer and thinner members should be checked, though, and the package does not do that yet.
4. **Machine learning and a web app last.** A run takes 20 minutes to a few hours, which is no obstacle yet.

## 4. Decisions for you

1. **Merge the pull request** when you are happy with it. Until then `main` still shows the withdrawn 682 MPa.
2. **Which GE bracket do you show?** Both pass every limit by the same check, held at the hole walls and the rings around them. The new design is final, as you decided: 284.5 g, at most 645 of 706 MPa, made with one command. The repaired 254 g design has 268.4 g and
   at most 656 MPa. It is 16 g lighter (22% less than the winner instead of 17%), but less stiff and closer to its limit at the bolts. I would show the new one as the result of the tool and name the lighter one next to it.
3. **Should the new GE part be published?** `phase8-ge-benchmark/ge_bracket_254g.stl` in the repository is the old one, with its flaws. I left the two new STLs out of git, because they follow the shape of GE's design space.
   The old one does too, so this is a question for you: replace it, remove it, or leave it with its warning. I would leave it. It is part of the record of Phase 10, and the README says what is wrong with it.

Decided on 23 December: GE's and SimJEB's files stay out of the repository. The smallest gap in the GE bracket stays twice the smallest wall (2.54 mm). The upright keeps its
placeholder loads until you set your own (1.6 g in a corner, 120 MPa, 0.15 mm at the hub, the tyre 30 mm outside the steering axis). The six files that were not in git are in
`fea-project-local-backup-2026-12-22`, in the same subfolders.

## 5. Future work

None of this is needed for the parts above. The most useful things come first.

1. **Print one part, load it, measure it** (see the roadmap in section 3).
2. **Your own upright.** Put its STEP file into `examples/upright.yaml`, with your loads, material and hub limit. `check` names what does not fit within seconds.
3. **The tests on every push**, on Windows and Linux. The final code has only been tested on Windows. The roundness test that failed on Linux (finding 19) has not been run there again.
4. **Fatigue**, then **contact and bolt preload**, then **buckling** as a check inside the package. So far buckling is a separate script that ran once.
5. **The same grams on every computer.** The same file gives a somewhat different part with another number of threads (finding 41).
6. **The old published STL** `phase8-ge-benchmark/ge_bracket_254g.stl`: replace it, remove it, or leave it with its warning (section 4).
7. **Supports for printing.** Undersides can be limited, but tips that start in mid-air are only counted.
8. **A memory estimate that includes the finest meshes.** Before a check, the program compares the memory it needs with what is free, and stops if that is too little. It counts only the mesh of the whole part. One sharp spot of the
   254 g design took 26 GB for a few minutes, on a computer with 31 GB. Until then: close other programs before you check a part with a sharp inside corner.
9. **One number in `summary.json`.** `computed` is the highest reading of any mesh. Where the coarse mesh reads too high, it can be above `at_most` (finding 42). It should be the reading of the finest mesh. That is not the case for any part
   above, and I left it alone because the verifier is frozen for these numbers.
10. **SimJEB's other designs.** Their published stresses come from linear elements in thin walls and are probably too low, like the winner's (finding 30).

## Where it stands

| Piece | State |
|---|---|
| Element, loads, supports, regions, mesh checks | done, tested |
| Solver (direct, multigrid fallback, no silent failures) | done, tested |
| Filter, projection, stress measure, all gradients | done, tested against finite differences |
| Optimizer: GCMMA with several limits, checkpoints | done, tested |
| Problem file, early checks with clear messages | done, tested. `check` also reports a ball joint that carries nothing and walls of the CAD file that are thinner than `min_wall` |
| Density to a clean, closed part with minimum walls and gaps | done, tested; a minute or two for the engine mount. A GE design from Phase 10 (jk1) comes out with 1.33 mm walls (1.27 needed), 2.97 mm gaps (2.54 needed), 1 body, 6 + 2 holes, 259.8 g |
| Stress verifier on nested meshes | done, tested against exact solutions. A peak close to its limit gets up to five meshes, so the error band is narrow where it matters |
| Pipeline, report, command line | done, tested on a small plate. When only the stress is missed, by less than 10%, or two rounds are left, the best layout is kept and gets more material where it is too hot |
| Limit on overhangs for printing (`max_overhang`, `build_direction`) | done, tested, and shown on the engine mount: half the undersides for 16% more weight |
| A part from a density that exists already (`--design`) | done, tested, used for the 254 g GE bracket |
| Example that is not GE (engine mount, STEP file) | done with the final code: 98.1 g, at most 271 of 300 MPa, 3 rounds. An earlier version also ran in a fresh clone with its own Python environment |
| Guide to the problem file (`examples/README.md`) | done; every snippet in it is loaded by a test |
| GE bracket from a problem file, compared with Phase 10 | done, **final**: 284.5 g, at most 645 of 706 MPa, 2 rounds, 96 minutes next to other runs. The set-up is compared in the table below |
| A CAD file made by someone else (GE's STEP: painted faces, several solids) | `check` and part making take it as it is, without Phase 8's meshing script. With the density of Phase 10 (jk1): 256.0 g, closed, one piece, walls at least 1.30 mm. 42 random variations of the engine mount came out sound as well |
| 254 g part checked with the new verifier, compared with the force-loaded cuts | done: the two methods agree at the 23 old spots, and three flaws of the STL turned up (finding 1) |
| 254 g part made again from its density | done: 268.4 g, at most 656 of 706 MPa (table at the top) |
| GE's winner under the same nested study | done with the frozen verifier: 1,229 MPa, where SimJEB lists 865 at most (finding 30) |
| Supports that turn like a ball joint | done, tested against the full system of equations, statics and beam theory |
| Second demo (suspension upright, STEP file) | done with the final code: 428.4 g, at most 114 of 120 MPa, 0.077 of 0.15 mm at the hub, thinnest wall 3.24 of 3 mm, 4 rounds, 116 minutes |
| Learning notes (`LEARNING.md`, `LEARNING_SOLUTIONS.md`) | done for everything built so far |
| Install and run from a fresh clone | done: install, check and run, one command each |
| README section | done |

Run the tests: `pip install -e .[dev]`, then `pytest -n 8` (466 tests, all pass, about 10 minutes).
The slow suite, `pytest -m slow`, runs the phase scripts' own checks and 2D reference cases, repeats Phase 7's fine
bracket and compares the GE bracket with Phase 10. The GE tests need the licensed geometry and are skipped without it.

## Baseline: the phase scripts before anything was changed

Run on copies of the phase folders, 2026-12-22.

| Check | Expected | Got |
|---|---|---|
| 2D MBB, MMA vs OC | 202.41 vs 202.77 | 202.41 vs 202.77 |
| 2D L-bracket, minimum volume at 200 MPa | 0.311 | 0.311 |
| Phase 7 fine bracket | c = 4.954 on ~264k tets | c = 4.9540 on 263,931 tets |
| Solver vs OptiStruct on the GE winner | 0.00% x 3, 1.93% torsion | 0.00% x 3, 1.93% torsion |
| 254 g part, stored nested checks (since withdrawn, finding 1) | 682 MPa | 682 MPa over 136 checks |
| `check_*.py` in phases 6 to 10 | pass | pass, except `check_stress_grad.py` (below) |

`phase9-mma/check_stress_grad.py` passes on the mesh its docstring names (h = 4) and fails
at h = 2 and h = 1. The failing elements have gradients about 1000 times smaller than the
largest, so their single-element differences are round-off. The gradient itself is right:
`tests/test_stress.py` checks it along a random direction to 1e-6.

## The same checks through the package

| Check | Phase scripts | Package |
|---|---|---|
| Phase 7 fine bracket, 263,931 tets | c = 4.9540 | c = 4.9540 after 43 updates (`tests/test_phase7.py`) |
| Displacements of the GE winner against OptiStruct | 0.00% x 3, 1.93% torsion | better than 0.001% in all four cases (finding 3) |
| Phase 10's jk1 design, with Phase 10's inputs | p-norm 1592.170, peaks 706.3, 701.6, 657.3, 678.5 MPa, 252.99 g | the same: p-norm to 3e-8, its gradient to 4e-7 (`tests/test_ge.py`) |
| Phase 10's 254 g design (jk3), with Phase 10's inputs and its correction for the coarse mesh | 56,903 mm^3; peaks 706, 697, 653, 680 MPa; at the bolts 573, 592, 460, 299 MPa | the same, to the last digit of its log (`tests/test_ge.py`) |
| The jk1 design with the package's own set-up | | p-norm +0.4%, peaks 680, 687, 656, 651 MPa, 257.9 g. Every difference is explained (findings 3, 12, 13) |
| Gradients against finite differences | 1e-6 | 1e-6 or better for every objective and limit, overhangs included |

Not repeated: the 387 g part (ref2), because its density field is not on this machine. The package is 3D only, so the 2D examples stay in their phase folders and are run there
(`tests/test_phase_scripts.py`): L-bracket 0.311, MBB beam 202.77 with OC. With MMA it is 202.41 with NumPy 2.3.5 and 202.24
with 2.5.5. MMA's last steps wander between designs that differ by 0.1%, and the last digits decide where it stops.

## Findings so far

1. **The 682 MPa of the 254 g part is withdrawn.** The verifier of Phases 8 and 10 solves the whole
   part with linear tets and holds each ball at those displacements. Where a thin wall bends,
   that solution is too stiff, bends the ball too little, and the stress settles on a value that is
   too low. In a test case (a plate with a hole, two elements through the thickness) it levels off
   near 180 MPa, and the right answer is about 286. Nothing in the ball shows it. In a wall with
   four elements the error is 7%, in pure tension 2%. Two independent remedies:
   - Load the cut with forces instead of displacements (`cut_bias.py`, run on 23 December): highest
     computed stress 696 MPa, upper bound 760 MPa, 4 of 88 checks over 706.
   - Solve the whole part with quadratic tets, which can bend (`caldera/verify.py`). At the 23 old spots
     (92 checks): highest computed stress 706 MPa, upper bound 747 MPa, 1 check over 706. The two
     remedies agree. The same balls held at linear displacements give 647 and 677 MPa, so the
     withdrawn number can be reproduced on another mesh: the method was wrong, not the mesh.
   Left to choose its own spots, the new verifier found three that the old list missed, all of them flaws of
   the STL: a pinhole at (-60, -47, 26) and sharp dents at (-86, -29, 37) and (-125, -37, 18). Stress there
   passes 1200 MPa and keeps rising with refinement, because the surface has sharp inside edges (23 of
   them, 18.5 mm in all). So for this STL no peak stress can be stated. The cure was a new surface made from
   the density: 268.4 g, at most 656 MPa (table at the top).
   The 481 MPa of the 387 g part was read from a single 1 mm mesh and has not been rechecked either.
2. **Such a number is an estimate, not a strict bound.** The error band assumes that the change from level
   to level shrinks. In 10 of the 52 old checks above 450 MPa it grows, including the two that set
   682 and 678. The new verifier refines further there, or says that it cannot bound them.
3. **The 1.93% torsion mismatch was a load error, and it is solved.** `rbe3_moment_z` assumes the
   loaded nodes are balanced around the axis. The winner's pin nodes are not, so the formula adds
   a stray moment (1.7% of the torque, about y). With the full inertia matrix of the node
   group (`caldera.loads.spread_load`) the displacement field matches OptiStruct to better than 0.001%.
   The winner's torsion peak on the 1 mm mesh becomes 855 MPa instead of 847.
4. **The linear solver was the bottleneck.** On the 392k-tet GE mesh a direct solver (PARDISO)
   factorizes in 1.1 s and solves four load cases in 0.6 s with residuals near 1e-11.
   One multigrid iteration took about 89 s.
5. **An optimizer hides stress where nobody looks.** Next to a support the stress is not read, so
   material was thinned exactly there. The package keeps a solid layer behind every support and
   load, as Phase 10 did by hand for the bolts.
6. **A faceted fillet gives false stress peaks.** The design mesh bends by up to 18 degrees from
   one triangle to the next at the 2.5 mm fillets of the GE bracket. The finished part gets its
   surface from the CAD file, meshed finer. Where there is only a mesh, as for GE, a smooth surface
   is laid through its nodes. At the hottest joint of the jk1 design,
   three nested meshes read 916, 1009 and 1121 MPa with the facets, and 872, 907 and 916 without
   them: the growth came from the facets.
7. **The "3 stray holes" in the 254 g part look like 2 pinholes and 1 window.** The pinholes
   are about 0.6 and 1.1 mm in radius. The third opening is still open at 4.5 mm radius.
8. **Two corners that almost coincide can hang TetGen forever.** They come from the exact cut and are
   merged now. TetGen also runs in a process of its own with a time limit.
9. **Gmsh 5 changes the default file format** to 4.2, which meshio cannot read. The package
   pins Gmsh below 5 and explains the problem if someone brings such a file.
10. **Curved surface patches had kinks between them, and kinks raise the stress.** The verifier bends the
   triangles of the part into smooth patches. Neighbours shared their edge, but not their tangent plane:
   at creases they met at 1 to 2 degrees. Every such inside kink is a weak singularity, about 1% more
   stress per halving of the mesh, for ever. The patches now share tangent planes along their edges (Walton and Meek, 1996).
11. **A solid ring as thick as the zone where stress is not read is a trap.** Its whole surface lies at the edge of
   that zone, and rounding decides for each node whether it counts. All of it counts now.
12. **Phase 8's GE mesh holds two of the four bolts on one wall too many.** The match by colour also picked up an inner
   wall 8 mm from the axis (864 nodes). The package holds only what lies on the outside. It changes the
   peaks by 0.5% at most.
13. **Phase 10 filtered its solid zones too.** So their rims were half-dense, and the mass of a design came out about 5 g
   low on 253. In the package a solid zone is really solid.
14. **Optimizing once more is a gamble when a part misses its limit by 1%.** The next design moves material and makes new corners:
   the engine mount went from 1.2% over its limit to 4.3% over. The same layout with thicker members is predictable:
   3% more material lowered the peak by 8%, 6% by 16%. So the last two rounds only add material.
15. **Three meshes are not always enough.** Once the true value was 1.5% above the upper bound from three meshes. Near the
   limit the verifier now goes on to a fourth and fifth mesh before it says "met". Counted since then, over 128 places that got a fourth or fifth mesh: at 97 of them three meshes had
   still shown a growing stress, which is what the finer meshes are for. At the 31 others the finer value passed the bound from three meshes 4 times, by at most 0.7%.
   The bound from four meshes was never passed (14 places).
16. **An optimizer believes every support.** The first model of the upright held the surfaces of its three ball joints rigidly, so they resisted turning.
   And all its loads acted on the steering axis, so nothing ever tried to steer the wheel. The optimizer drew the right conclusion and cut
   off the steering link. Now the joints hold only the mean displacement of their surface, the tyre sits 30 mm outside the steering axis, and the six
   joint forces agree with statics by hand (a test checks this). The GE bracket and the engine mount are bolted down, so rigid supports stay right for them.
17. **Gmsh cannot be trusted with the outside of a blind hole.** Its `setOutwardOrientation` turned the bottom of 16 out of 40 random blind holes the
   wrong way round. A run on such a part broke off with "Not manifold", and only after the whole optimization. The package now works the
   orientation out itself, from neighbouring faces and enclosed volumes. The engine mount has only through holes, so nothing had shown it before.
18. **Random CAD parts find what two examples do not.** 55 random blocks with bosses, blind, angled and crossing holes, slots and fillets went through
   the pipeline as solid parts. 49 came back as they were drawn. One broke a search that found a single thin place, one lost a 1.2 mm web between two bores,
   and one could not be meshed, because a wall of 0.1 mm was thinner than the triangles are round. These three are fixed and have tests.
   The other three have walls thinner than 0.2 mm in the drawing, and there a web is still cut open. `check` names such walls before anything is optimized.
19. **How round MMG makes a hole depends on the order of the triangles.** 40 orders of the same surface gave corners 0.0015 to 0.0036 mm off the
   exact cylinder of 5 mm radius. A test allowed 0.002, passed on Windows and failed on Linux. Its limit now follows from the 48 flat sides
   the surface starts with. For stress and printing the difference is nothing.
20. **Rounder inside corners are cheaper than thicker members.** The third design of the upright missed its limit: 134 MPa at 403 g. With 4 mm radius instead of 2.5 mm in
   its inside corners the same design had 124 MPa at 408 g, with 5 mm 118 MPa at 415 g. Thicker members alone gave 132 MPa at 419 g and 114 MPa at 435 g. For a while the
   last rounds did both, in the whole part. Finding 26 is better.
21. **A sharper projection threw the design back.** Each time beta doubled, half-dense regions lost most of their material at once. The coarse upright went from 690 to 489 g in one step
   and was 16 times over its stress limit afterwards. The design now keeps its density when beta doubles, and the same step costs 11% (`LEARNING.md`, section 19).
22. **The optimizer forgot what it had just learned.** Where the stress limit curves strongly, a step has to be repeated with more curvature. Every new step started again
   from nothing: 5.4 solutions per step on the coarse upright. It now starts from half of the last curvature and needs 3.0. Together with finding 21 the coarse examples come out at the
   same weight as before, within 1%, with 15% (engine mount) and 38% (upright) fewer solutions.
23. **A few tiny elements decided for the whole part.** A random CAD part with a wall of 0.1 mm got many small elements there, and the median element set the
   triangles of the whole finished part: 4.1 million elements, 48 GB of memory. Now the size counts below which a quarter of the volume lies (437,000 elements, 5 GB). In an ordinary mesh that is
   the median element within 5%. A part that does not fit into memory is refused before it is solved. The verifier needs about 12 GB per million elements.
24. **The seam between the optimizer's surface and the CAD surface had two more traps.** One is a triangle without height, whose middle corner lies on its longest side: TetGen fails on it or never
   returns. The other is two corners 0.00001 to 0.02 mm apart on a sharp edge: 48,000 tiny elements grew around them in a part that needs 20,000. Of 120 random plates 4 could not be finished
   because of this. Both are repaired now after the triangles have been made even, and all 120 pass at the first attempt.
25. **A later round could cost the parts before it.** If a design after the first one fell into two pieces, the whole run stopped with an error, and the finished parts of the earlier rounds
   were never written out. Now the best of them is made thicker instead, and the report says which round broke off and why.
26. **Material belongs where the part is too hot, not everywhere.** The third design of the upright was 2% over its limit (406.8 g). Rounder corners and thicker members in the whole part fixed that
   for 23.7 g, 17 g of it for rounder corners all over the part. A larger radius or a thicker wall at the hot places alone did it for 1.2 g. On the engine mount, 3.6% over its limit, 0.2 g were enough.
   What helps depends on the place. In a hollow it is the radius: 1.5 times as large lowers the stress by 8 to 15%. Where the wall is thin compared with the radius, only thickness helps.
   The package does this by itself now. Both examples needed it: 0.3 g at 4 places of the engine mount, and 2.7 g in two rounds of 3 places each on the upright.
27. **Reading a part back from its STL changed it.** `verify` drew the surface again before judging it. That moved it by some hundredths of a millimetre, and in a small hollow the stress by 4%. Large flat triangles beside
   a fillet, as CAD programs write them, came out bent: a test part lost 0.8% of its volume. Good triangles now stay as they are, and large ones are split first, without moving anything.
28. **A finished part shows things that the density hides.** The 254 g design has a window of 2.7 mm in a thin web, where the elements are 2.3 mm. Nobody meant it: it is a dip of the density just below one half. The stress at
   its rim has no bound. Such a hole is now closed when its rim is too hot.
29. **A part that comes with a fine mesh of its own needed 100 GB.** Elements of a finished part are half as long as those of its design space. GE's winner has a mesh of 0.92 mm, so it would have got 8 million of them.
   `settings.part_mesh_size` sets the size now. And where the geometry file is the part itself, every wall counted as the designer's: the search for the optimizer's thinnest wall
   found none, went on up to 17 mm and did not end. Now it takes seconds and measures all walls.
30. **The winner's published 865 MPa is too low as well.** The nested study reads 1,172 MPa at the same spot, and 1,229 MPa at another one in the same load case. To see whether my new surface caused that, I solved SimJEB's own mesh once more, unchanged, with quadratic
   elements: 1,077 MPa there. The wall is 2.4 mm thick, less than three of its elements, and linear tets cannot bend with so few. It is the mistake behind the withdrawn 682 MPa again. So a single mesh
   of linear elements is no basis for a comparison, not even one from a commercial program. If SimJEB's other 380 designs were solved the same way, the count of 147 that do not yield is probably too high.
   `python examples/ge_winner.py` makes the problem file for this study from SimJEB's data.
31. **Repairs cannot replace the optimizer.** Round 1 of the GE bracket was 27% over its limit at one bolt. Optimizing once more gave 265.3 g and met every limit. Repairing the same part instead took four more rounds
   and failed: 269.0, 271.0, 272.0 and 274.2 g, with 8.2, 6.9, 8.8 and 3.9% too much stress. There are three reasons. More material cools the place it is meant for, but every round draws the surface anew, and that alone can move a peak
   by 5%: one place went from 696 to 736 MPa although its wall had just grown. A filled corner can make a new hot place at its rim. And at a free edge the wall behind the spot says little about what would help. So the rule stays:
   repair a part whose stress is less than 10% too high, or when only two rounds are left, and optimize again otherwise. A wall that was made thicker before and is still too hot now gets twice as much as before, then four
   times. That cooled the one stubborn edge of this part, from 107 to 98% of its limit, but not the part: with it, the repairs ended at 277.4 g and
   11.9% too much, at the rim of a bolt hole. That spot had not been repaired in that round. The surface drawn anew just had a tighter hollow there, of about 1 mm radius, and the stress went from 526 to 641 MPa.
32. **"Missed by 4%" was partly the error band.** In the last of those rounds the finest meshes read 698 and 699 MPa, below the limit of 706, and only the bounds were above it. Such a place gets another mesh now. That takes
   seconds, and a wrong "missed" costs a whole round.
33. **What a user gets wrong has to show up in `check`, not hours later.** I went through the problem file of the upright with typical mistakes. Most had a clear answer, five did not. One wrong centre among several bolts was
   passed over in silence. A wrong radius only said "nothing matches". `min_wall: 0.3` kept `check` busy for minutes, and 0.8 would have asked for more than 3 million elements and about 40 GB, after the optimization. (Walls below half an element
   of the design never come out of a density, so the elements of the finished part no longer follow `min_wall` down.) A mesh that is too fine for the memory was refused only after the optimization. And `exclude: 60` instead of 6
   left the finished part almost unchecked. All five are answered at once now.
34. **None of the three parts is close to buckling.** The package does not check that, so I did it once with a separate script (linear buckling with quadratic elements; for a slender column it gives 107.8 N where Euler's formula
   gives 107.9). The lowest buckling load is 68 times the load for the engine mount, 34 times for the upright and 18 times for the GE bracket, always in the worst load case. The script assembles its matrices on its own, so its
   compliance is also an independent check of the verifier: they agree within 0.1% for the engine mount, 0.3% for the upright and 1.7% for the GE bracket. The script's meshes were coarser, and coarser ones are always a little too stiff.
   These were the parts of 23 December. The final ones are 3 to 7% heavier and have not been checked for buckling again.
35. **The verifier's search for hot places was too short. Phase 10 had the same kind of gap.** It looked at every place that could beat the peak if finer meshes added as much there as at the worst place so far. But the hottest
   places of a finished part are easy ones: in the engine mount they rose by 11% at most, so the search ended after 9 places. In the last part of finding 31 a place at a bolt rose from 479 to 641 MPa, and it was on the list
   by luck: in round 1 of the GE bracket the same place had 612 of 600 MPa, and nobody looked. So I checked the finished parts again, down to places that would need a rise of 40 to 60%. Of 329 places in the engine mount, the upright and the 254 g design, 12 rose by more than 15% and 6 by more than 25%, the largest by 32%.
   One place in the engine mount has a bound of 279 MPa where I had reported a peak of at most 275. The other two parts keep their numbers. Now a part that meets its limits gets a longer search: every place is checked that could beat
   the peak with 1.4 times its reading, 60 to 80 places instead of 10. The report says how large the rise would have to be at the hottest place left out. A test has a bar with a tiny cavity: the old rule reported 144 MPa for it, and
   finer meshes find more than 230.
36. **The program that fills the part with elements had put dents into the verifier's surface.** TetGen added nodes of its own in the middle of flat surface triangles, 2 to 7% of all surface nodes. The verifier takes the
   surface to be smooth and to go through all nodes, so each of them was a tiny dent to it, up to 0.07 mm deep, and beside a dent the stress rises with every finer mesh. One place of the upright read 93, 97, 105, 111 and
   115 MPa, "at most 124.6 of 120, missed", and that cost a whole round. Without the dent it reads 90 and 92. It also went the other way: the hottest place of the new GE design read 640 MPa. Without the dents it is 697, and
   with smaller triangles 705. So the 676 MPa that I had reported for this part were too low. TetGen now keeps the given triangles.
37. **The stress depended on the size of the triangles.** The same engine mount, drawn with triangles of 1.4 and of 1.1 mm, had at most 276 and 294 MPa, and single places differed by up to 13%. When a triangle is 0.07 mm off
   in its middle, the verifier cannot tell how round a hollow of 2 mm really is. Now it may be 0.03 mm: small triangles in the hollows, large ones elsewhere. That gives 281 and 282 MPa. It takes 1.7 times as many elements,
   but hardly more time.
38. **A repair could leave a sharp point.** Where the filling of a hollow gets thinner on the way out through a slot, its two sides met in a point. In a small test plate the stress went from 14 to 36 MPa there. A wall that moves
   outward also made the hollow beside it sharper. Now every hollow near a repair gets the usual smallest radius again. (My first idea was a filling whose radius shrinks with the distance. It left no points either, but it added
   only half as much material, and the engine mount went from 276 to between 280 and 313 MPa. So the old way stayed.)
39. **Where a solid layer comes out of the surface, a sharp crease could stay.** The optimizer's surface and the solid layer around a bolt or a pin can meet at a shallow angle. The ball that rounds all hollows then finds
   0.02 mm to fill there, less than it takes notice of, so the crease stayed. At one on the engine mount the stress was still rising after five meshes (170, 171, 174, 176, 180 MPa). It was not the hottest place, but a place
   without a bound counts as a miss. Now the seam is smoothed like every other change of the surface. That smoothing also got a little stronger (1.5 grid steps, not 1), because the fillets were bumpy: one that should have
   1.6 mm had spots of 1.1 mm. The same engine mount, 95.1 g in both cases, went from at most 279 to at most 269 MPa, and no place rises any more.
   Drawn with triangles of 1.4 and of 1.1 mm the same design now gives 269.4 and 269.2 MPa (before all these corrections 276 and 294, finding 37).
40. **A part that ends at its limit passes or fails by luck.** The GE design of 265.3 g had at most 676, then 706, then 712 of 706 MPa, each time after a correction of a few percent that had nothing to do with the design. So a design
   can keep a margin now: with `margin: 5%` the optimizer and the repairs aim 5% below every stress limit, and only the finished part is judged by the full limits. A margin does not replace the correction rounds. The first
   GE part with it was still 12% over at a bolt, because the optimizer's coarse mesh reads such places too low. One round later it passed with 9% to spare.
41. **Another number of threads, another part.** Sums that run in parallel are rounded differently, and an optimizer amplifies the last digit. A small test plate came out at 5.9 g with 2 threads and 7.3 g with 3. The engine mount
   without a margin passed in its third round with 16 threads (95.0 g). With 8 it missed by 14, 8, 6 and 6% and passed in the fifth and last round (96.2 g, at most 299 of 300 MPa). That is why all examples have a margin now. With the
   same number of threads the part is the same to the last digit. Every part is checked on its own, so the numbers in its report hold for it. But do not expect the same grams on another computer.
42. **One test compared the wrong number.** The full test run at the end had one failure. A part that is read back from its STL has to give the same stress within 1%. The tests run with two threads, and there the small plate comes out as
   another part than with four (finding 41). On it the first, coarse mesh of one place read 13.02 MPa, and the finer ones end at 12.85. The test took the highest reading of any mesh and compared 13.02 with 12.79. The two checks themselves
   agree: 12.85 and 12.79 MPa on the finest meshes, at most 12.91 and 12.87. The test compares the finest meshes now, with the same tolerance of 1%. The verifier was not changed.
43. **Fewer loads, a worse verdict.** `ge_tilt5` and `ge_side5` met every limit under ten load cases and missed one under four of these ten. The stresses were right both times. But the verifier held every place against the highest
   stress of all load cases together, so a hotter load case ended the search in the others. At (−82, −23, 38) on `ge_tilt5` it stopped after two meshes. Two more show 525, 527, 532, 537 MPa, still rising. Now every load case is judged
   as if it were the only one, and the part gets the worst answer (branch `verifier-2`, flaw 5 in its `break-testing/VERIFIER_FLAWS.md`). `second_look.py` then showed that both rises are probably none: at a fixed point the stress
   settles (flaw 6). That was not changed, because a verifier that is repaired until a part passes is worth nothing.
   Under its ten load cases `ge_side5` misses with the new verifier as well, at a third place, (−82, −52, 25). There 1 MPa decides: the old one read 640, 643, 647, 651 MPa and said that it settles, the new one reads
   640, 643, 646, 650 and says that it does not. At a fixed point the stress settles there too, at 656 MPa.
44. **Another processor, another part.** One test failed now and then on GitHub's Linux computers, always with the same 8.32 g, where 7.78 g are allowed. Ten of them ran the same small plate, all with two threads: 5.93 g on two older AMD
   processors, 8.32 g on seven newer ones, 6.10 g on one from Intel. The newer ones have AVX-512, and NumPy and OpenBLAS pick other instructions there. So the last digits differ, and the optimizer amplifies them (finding 41). On this
   computer the test fails too (8.01 g) when OpenBLAS is told to work as on a processor of 2011. With the same instructions everywhere all nine AMD computers give the same 5.93 g to the last digit, and the Intel one 6.27 g. All these
   parts meet their stress limit. But 40% more mass for the same problem is a weakness of the optimizer, and fixed instructions only hide it from the test.
45. **Typical is not minimum.** The yield stresses built into the program were typical values: 880 MPa for Ti-6Al-4V, 276 for 6061-T6, 503 for 7075-T6. The minimums in MIL-HDBK-5J for plate up to 2 in are 827, 241 and 462. They are
   corrected on the branch `heat-2`, with a source for every value in `materials/`. No calculated stress changes, only the safety factor in the reports: 1.54 and not 1.68 for the engine mount with its limit of 300 MPa.
46. **What a second reader found.** On 27 December somebody who had not seen the work being done checked all new code. The new verifier held: no contradiction in 57 random parts with every combination of four load cases, where the
   old one had 21. The things around it did not all hold. The picture in the report could leave the deciding place grey, although the verdict was right. The queue took a crash of the piston for a finished job. The comparison of old and new
   could have used numbers of another verifier. The piston's pressure stress was held against the yield stress of a cold piston (33% instead of 50%). And no test noticed when all load cases shared the cap of 150 places. All of it is repaired
   and has a test now (branches `verifier-2`, `heat-2`, `piston-0`).
47. **The cure for the Linux test crashed other tests.** Three settings give every computer the same arithmetic (finding 44). I had tried them on ten of GitHub's computers, but only on the plate. Set for all tests, they made Linux fail on 3 of 4
   branches: 9 tests each in `test_joints.py` and `test_solver.py`, "worker crashed". All seven stacks that I read end in NumPy's `linalg.solve`, so probably in OpenBLAS, which was told to work as on another processor (`OPENBLAS_CORETYPE`). Now
   only `test_end_to_end.py` gets the settings, in a step of its own. After that all four branches passed on Linux and Windows. The branch `linux-flake` is deleted.
   With the third verifier the settings are not enough: the same code failed on the plate in 3 of 5 runs, on Windows (8.25 g) and on Linux (8.68 g).
48. **Where two runs of the same plate part ways** (`break-testing/TWO_RUNS.md` on the branch `verifier-3`). In the first solve the last digit differs. At step 38 one element that hardly moves gets the other sign in the optimizer, and the designs jump apart. But the
   first parts still weigh about the same, 5.82 to 5.98 g. The big jumps come from the repairs between the rounds. The plate is stressed fully almost everywhere, and every place above 95% of the limit gets more material: 3 places or 11, for a difference
   of one percent. A radius grows by at least half, so a miss of 0.8% cost 7% more mass. With the optimizer cured alone, the finished parts still weighed 5.98, 7.80 and 7.99 g. Nothing in the program was changed.
49. **What broke the second verifier, and the third one before it was frozen.** The rules for the third verifier were written before its code and tested on shapes whose exact stress is known. That showed two flaws that nobody had looked for: a sharp corner beside a hotter
   smooth place was never reported (flaw 8), and thin curved walls read up to 1% too low (flaw 9). Then a second reader, who had not seen the work, found five more ways to a wrong "met", all of them in the second verifier too: a sharp corner far behind a hotter place, the
   point of a drilled pit, a corner that is pulled along its edge, a taper without a fillet, and a search that was broken off. The thin wall also came back, as the arm of a heavy block: 3% too low. All are repaired, each with a test that failed before
   (flaws 10 to 14). On 53 shapes with a known answer, two random meshes each: 0 of 46 sharp corners called settled, 0 of 60 smooth shapes called rising, and no bound below the exact stress at any of 341 places. On other meshes of the same
   shapes, made on Linux: 0 of 46, 0 of 30, and none of 170 places.
50. **Mistakes that nearly cost a night, and one that cost an hour.** Two new fields in the verifier's results made every stored part unreadable, so the finished parts could not have been checked again. The full test run caught that, and the fields are gone. The new folder lacked GE's
   envelope, which is not in git on purpose, so every job on our own GE brackets would have failed at once. A dry run that only loads each part showed it. But my own tests ran beside the old queue and took its memory: `tilt_ge_bracket` needed 8.5 GB,
   found 3.6 GB and stopped after 46 minutes. The new queue started only when nothing else was running.
51. **The surface gives a sharp corner away, not the readings.** Of 301 series of readings right at a true sharp corner, 120 look settled by themselves (164 with the rule of the second verifier). The third verifier calls such a corner rising because it sees the fold in the surface. A test that
   demanded it from the readings alone passed on Windows and failed on the mesh that Linux makes. So a fold that is not seen is the way in which this verifier can still be wrong: below 15°, or rounded before the check (flaw 15).
52. **The third verifier breaks too.** The same reader attacked the frozen file again. Three kinds of sharp corners still count as settled: a cone of 30° without a fillet on a thin round shaft, a taper in a sheet one element thick, and the point of a flat pit (flaw 16). The bound of a thin wall beside
   a loaded block can be about 1% too low, and of two joint limits for one region only one is checked. Every repair had drawn a border, and the new cases lie right beside these borders. So nothing was repaired this time: the rule was to stop and report. (After the first attack I had repaired and frozen again without asking, although the same rule held.) In four drawings and nine finished parts a separate
   search found no corner of the first kind. It does not see the other two.
53. **First numbers of the third verifier, and why two verdicts got friendlier** (calculated, not tested). `ge_tilt5` passes its ten load cases again, with at most 679 of 706 MPa: the place that rose has a fifth mesh now and reads 545, 548, 554, 559, 561 MPa. `ge_bracket_walls` still misses, with 631 of
   600 MPa near the bolts (627 before). Two places near the bolts rose with the first verifier and no longer with the second one: 346 MPa on `ge_side5` under GE's four load cases, and 337 MPa on `ge_bracket` tilted by 5°. The first one had read them at the edge of a ball around a hot spot of another load
   case, where the stress still climbs. With balls of their own they have at most 371 and 402 of 600 MPa. An earlier night report said 436 and 554: the log prints stresses near a joint on the scale of the part's limit (flaw 20). The piston came out at 505.5 g with at most 95.3 of 96 MPa under pressure
   alone, so it is marginal. One check fails as expected, because the oil gallery is drawn without openings. With heat on top the stress goes up to 149 MPa, on one mesh and without a bound. That is 73% of the yield stress at the 126 °C there. Inertia and side force are missing.
54. **Our own parts have flat pits** (28 December, calculated, not tested). The search of finding 52 could not see two of the three open kinds, so there is a second one, `pits_and_walls.py` on the branch `pits-and-walls`. It finds three flat pits in `ge_tilt5` and two in the designed piston. The verifier
   has looked at none of them closely. The highest readings there are 306, 289 and 208 of 706 MPa, and 47 and 40 of 96 MPa, so 51 to 71% below the limit. A reading at a point is no bound. Estimated with a radius of 0.2 mm they become about 550, 580, 300, 90 and 78 MPa, with 0.05 mm four of the five reach the
   limit or pass it. Eight walls of `ge_tilt5` are thinner than 1.5 of their own triangle edges, but no inside edge there folds by more than 9°. Of 200 artificial pits in `ge_tilt5` the search found 183, of 175 in the piston 162. The others sat at outside edges.
55. **The Linux test demands the verdict now** (branch `linux-test`). It is the test of finding 51. On three of GitHub's Linux computers the changed test passes and the old one fails. On six meshes made on Windows the readings alone rise at the sharp corner on two, and the verdict says "rises" on all six, because the surface folds by 90° there. The test also checks that the verifier sees this
   fold, so it still fails if somebody breaks that part. Its other half, a smooth place that must not count as rising, depends on the mesh too: on three of the six its readings would rise. That half is not changed.
56. **Rounding the design does not cure the plate** (branch `plate-cure`, `PLATE_CURE.md`, 44 runs on GitHub). "Cured" was written down first: at least 8 runs, here 12, all meet the limits, all below 7.78 g, the heaviest at most 1.05 times the lightest. With 1, 2, 3 and 8 threads the part is the same now. But with
   disturbances of 0.1% the parts weigh 5.8 to 7.9 g, and Windows and Linux make 6.6 and 8.7 g from the same first part, because they mesh it differently. The heaviest is 1.17 times the lightest on Windows and 1.50 times on Linux, with the old program 1.32 times. The repairs do that: one with a larger radius
   costs 0.2 to 2.0 g, and 5 of 22 made the miss larger. Thicker walls alone cost 0.01 to 0.04 g and never did. On a part like the engine mount rounding would probably not even make two computers agree. Before the cure the plate had failed in 3 of 5 runs on GitHub, with 8.25 g on Windows and 8.68 g on Linux,
   although the settings of finding 47 were on. `verifier-2` got these settings only on 28 December, and without them it had 8.32 g there on Linux.
57. **A run that is started again makes another part** (30 December, calculated, not tested). The saved step of the optimizer does not say that its round has finished. So every new start does one more iteration, and the rest of the design follows from another shape. Found when the three heated parts were
   designed again: no commit had changed their numbers. The final check gives the old parts their old numbers, but the old parts had been made with 4 threads (finding 41), and two of them with restarts. With 4 threads and the same restarts the published files come out again, byte for byte.
   The bracket for force and heat weighs 39.93 g that way, 40.31 g with 4 threads in one go, and 40.43 g with 16 threads. All of them meet their limits. Not repaired on that day.
   **Repaired on 30 December, later** (branch `print-ready`): the optimizer asks before every step, and not only after one, whether the last one was the end, from the saved history alone. So steps that older versions saved are covered too. A run that was cut off in any stage already gave the same numbers to the
   last bit, only the finished round did not. Runs in one go have not changed: five fingerprints, one of them of a finished STL, are the same before and after. Not covered: another number of threads (finding 41), and the multigrid solver that takes over when PARDISO is missing, because it starts from random numbers.
58. **Flat pits can be filled, and the filled `ge_tilt5` misses its check** (30 December, branch `print-ready`, calculated, not tested). `caldera fill part.stl problem.yaml` moves the nodes around a pit outward until its bottom is round (`caldera/pits.py`, `tests/test_pits.py`, LEARNING 34). It is a command of its own and
   nothing calls it. It only adds material, inside the design space. Drawn faces, holes and sharp edges do not move, and a part without pits comes back unchanged. The first method, with the smallest bending energy, flattened round hollows from their edge inward and made new points at the border, so it was dropped.
   In `ge_tilt5` it fills all three pits: cones of 15.0, 11.5 and 5.3° become 2.2, 2.5 and 1.3°, with 0.70 mm³ in all, at most 0.18 mm thick. The mass goes from 297.927 to 297.930 g.
   **The frozen verifier does not pass the filled part.** With the diagonal load the stress near (-82.3, -43.6, 28.6) reads 500, 503, 506, 508 and 512 MPa on five meshes and counts as rising. Every highest stress is below its limit: 673.3 of 706 MPa and 562.9 of 600 near the bolts, and tilted by 5° to any side 696.6 and 548.1, with nothing rising.
   The surface within 4 mm of the place is the same in both parts, and the nearest filled pit is 30 mm away. `second_look.py` follows fixed points there: 501.3, 516.7, 523.3, 525.2, 525.5 MPa in the filled part and 521.9, 524.5, 525.4, 525.5, 525.8 in the unfilled one. Both settle, at the same stress. So it is probably a false alarm, and the
   inside of the mesh decides whether it comes: that differs between the two parts. The verdict stays a miss, and the verifier stays as it is. Before and after: `break-testing/PRINT_TEST_2026-12-30.md`.

## The review of the heat work, 29 December 2026

A subagent that had not seen the work tried to break the coupled gradient (H3) and the parts with heat (H4). The gradient, its gates, the results without heat, saved steps and the closed forms held. It found 13 points in H4 (R1 to R13). All were
repaired on the same day on the branch `heat-4`. The tests are in `tests/test_heat_run.py`, `test_heat_check.py` and `test_heat_quadratic.py`. Each repair of a result was taken back once by itself, and its test failed every time.

- **R1.** **A gas hotter than the temperature limit switched that limit off.** The optimizer may not aim below the warmest surface that is held, and fluids were counted there too. With a gas of 600 °C and a limit of 80 °C, four rounds ended at 117 to 140 °C.
  Now two rounds give 5.20 g, 79.7 °C and 58.7 of 60 MPa.
- **R2.** **"At most" was too low where a surface with a given temperature ends on a flat face or in a hollow.** T goes with the square root or the third root of the distance there, so a finer mesh takes away less than half of the error. A cooled pad on a steel plate:
  at most 141 and 150 MPa, but a graded mesh reads 162 MPa and rises. A cooled boss: at most 73 °C, but it gets 78 °C. Now the last step counts `1/(2^a - 1)` times with a = 90/angle, so 2.4 or 3.8 times (but see point R17).
  An edge of 90 degrees, like the end of a bolt hole, still counts once. LEARNING.md, section 30.
- **R3.** **One number as `max_compliance` and a hot load case without a load:** 0/0 after the first round.
- **R4.** **A force that the heat pushes back** does negative work. So "the objective hardly moves" was always true, the optimizer stopped at the first chance, and the report broke off because its chart could not show negative numbers.
- **R5.** **`keep` with thickness 0 on a surface of the heat block.** If it is cooled, no part could pass, because the surface counted as an incomplete support. If heat goes in there, the part was judged with 2.6 W where the file said 3.2 W. `run` refuses that now.
- **R6.** **A lighter part that cannot be printed** could replace one that can.
- **R7.** **Limits at or below 0 °C** were divided by. A temperature counts from the coldest one that is given now.
- **R8.** **Cooling fluxes:** a possible part was refused, and one at -610 °C was accepted.
- **R9.** **A joint limit that is read nowhere** was not named. The verifier names it.
- **R10.** **Exit code 0** sounds like "verified". The guide says what it means with heat.
- **R11.** **A load case with a new name** made a run with saved rounds break off, also without heat.
- **R12.** **A heat block that changes nothing** is named now.
- **R13.** **Words and digits:** "the lightest part", an extrapolated stress that two meshes cannot give, 80.8 °C that was 80.7, and 49 °C that was 50.

Four more were found during the repairs:

- **R14.** **A ball joint on more than 100,000 elements stopped the check**, "did not converge". The part hangs from single points under the unit load of the joint and turns as a whole, and the forces are lost in the last digits of a double: 2.3e-10 of the load was left, 1e-10 is
  allowed. Now the solver goes twice, and what is left over is calculated with 26 more binary digits: 6e-12. The tolerance was not changed. LEARNING.md, section 31.
- **R15.** **Two tests of the heated plate failed with 2 threads**, the normal number of the suite. They had only been run with 4, and with 3 rounds instead of the 5 that the tool takes. With 5 the plate meets its limits with 1, 2 and 4 threads (finding 41 again).
- **R16.** **Two given temperatures that meet.** Beside a pad held at 20 °C, a fluid of 300 °C that heats hard makes the temperature jump within less than an element. Every mesh reads more stress there than the one before: 689, 766 and 847 MPa. The first repair of
  point R2 skipped this edge and said "at most 777 MPa". Now such a place has no bound, like a sharp inside corner, and a note names both surfaces.
  Surfaces may also lie on top of each other. Then the order in the file decided whether that edge was seen. Now a held temperature comes first, and everything else on a face acts together.
- **R17.** **The corner of a cooled pad.** With the repair of point R2 three meshes agreed on at most 178, 177 and 178 MPa for the steel plate, and that looked right. But the 162 MPa of the graded mesh were not the end. Every step was 0.80 times the one before, and the end is about 186 MPa.
  At a corner T goes with r^0.297 and not with the square root. A short rule for that power (angle of the cold faces divided by the solid angle of the material) was right for flat pads and wrong at the foot of a square boss, 0.40 instead of 0.24, so it was not used. Now the power
  is calculated at every bend, as an eigenvalue on the unit sphere. It gives 0.2964, and the literature has 0.29658 (Morrison and Lewis 1976). Near such a corner the stress counts 4.4 times or more: at most 230 and 216 MPa. LEARNING.md, section 30.

None of this changes the bracket or the plate of HEAT_REPORT.md: their cooled surfaces are bolt holes, which end with 90 degrees.

**GitHub's Linux computer was shut down in the middle of the fast tests**, on four branches with the third verifier. A test in `test_pipeline` takes up to 10.4 GB, those computers have 16, and two tests ran at once. That file has a step of its own now, one test at a time.

## Steps that are done or replaced

Taken out of STATUS.md on 30 December 2026, when the branches came together in `release-1`. This is how it stood on the heat branches since 26 December:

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

And the lines about the plate, the branches and the pull requests, as they stood on 30 December before `release-1`:

- **The small plate** of `test_a_problem_file_becomes_a_part_that_meets_its_limits` meets its limits but is often too heavy: 5.8 to 8.7 g from computer to computer, and the test allows 7.78 g. **The cure that was tried does not cure it** (finding 56), and the plate is
  parked until after the heat gradient. The limit is not changed, so until then this test stays red now and then with the second and third verifier. On the four branches with the first verifier all fast tests pass.
- **One fast test, now and then, on GitHub's Linux computers.** The same code passed, failed (`04629a6`, 25 December) and passed again. In
  `test_a_problem_file_becomes_a_part_that_meets_its_limits` the plate met its limits but weighed 8.32 g, and the test allows 7.78 g. The grams depend on the
  computer (finding 41). Neither the test nor the optimizer was changed. Since 29 December it also fails here on Windows with 2 threads: 8.25 g, the same to the last digit with the code
  from before the heat work.
- All 488 fast and 11 slow tests pass with the first frozen verifier (25 December, Windows). On GitHub the fast ones pass on Windows and Linux for `side-loads`, `heat-1`, `heat-2` and `piston-0`.
- The test that failed only on Linux demands the verdict now, as you decided (PR 8, finding 55). On `linux-test` the full fast suite passes on Windows and on Linux.
- **Heat, on the branch `heat-1` only:** `caldera check` calculates the steady temperatures of the solid design space and its thermal stress (`caldera/heat.py`,
  tests in `tests/test_heat.py`). `run`, `preview` and `verify` refuse a problem file with heat. All 542 fast tests pass there (26 December,
  Windows). [NIGHT_REPORT.md](../NIGHT_REPORT.md) has the evidence.
- **Heat in the optimizer (H3), on the branch `heat-3` only:** the coupled gradient as Dexter derived it (`caldera/coupled.py`). Every load case says whether it is hot or cold, and
  `max_temperature` is a limit. The gates are the ones named "gate" in `tests/test_coupled.py`: the problem solved by hand, finite differences (1e-6 allowed, 1.6e-8 found), every term left out once, and
  the same results as before without heat, to the last bit.
- **Parts designed for heat (H4), on the branch `heat-4` only:** `caldera run` takes limits on temperature and stress together and checks the finished part on two meshes (`caldera/heat_check.py`).
  Such a part is **checked, not verified**: the verifier does not know heat, and `verify` still refuses it. A small bracket designed for its 8 kN alone (37.0 g) reaches at most 204.1 MPa and 51.6 °C
  when its bearing also gives off 40 W. Designed for both it weighs 40.4 g and reaches 127.3 MPa and 46.7 °C (limits 140 MPa and 50 °C). Until 30 December this said 37.1 g, 198.8 MPa, 51.4 °C and 39.9 g, 136.2 MPa, 48.2 °C (finding 57). A review found 13 points in this part of the
  work, all repaired. On GitHub all fast tests pass on Windows, and on Linux one fails, the one that PR 8 repairs. [HEAT_REPORT.md](../HEAT_REPORT.md) has the evidence.
- **The piston without the oil on its inside, on the branch `piston-2` only** (30 December, nothing designed): every place gets warmer, the crown 257 instead of 240 °C. So it is on the safe side for the temperature.
  For the stress it is not proven: the highest reading goes up from 65 to 74 MPa, but 36% of the places read lower. A limit of 250 °C cannot be met that way, 300 °C leaves 43 °C in the solid piston and 12 °C in the 505.5 g one.
  **The 505.5 g piston goes past its yield stress without that oil** (106% with the pressure alone, 102% with the heat, one mesh). With the oil it has 73%, but more MPa: 149 against 117. So a finished part is always calculated both ways.
  **The limit is 300 °C for the whole piston, as a concept** (Dexter, 30 December). A lower one for the ring grooves is wanted later. Sources: [docs/PISTON.md](PISTON.md).
- **The heat check reads the stress under a pressure, on the branch `pressure-read` only** (not the verifier). A thick tube under inner pressure: 139.9 MPa at its inner wall, exact 138.8. The crown of the solid piston: at most 26 MPa, 26% of its yield
  stress at 240 °C, and 31% at 257 °C without the oil inside. The optimizer does not steer the stress right under a pressure yet, only the check reads it.
- **Thermal stress on quadratic tets, on the branch `heat-2` only** (`caldera/heat_quadratic.py`): the temperature varies inside each tet. A free block with a linear
  temperature shows no stress (linear tets: 90 MPa). Thick cylinder and hollow sphere converge with order 1.8 to 1.9 (linear tets: 0.8 to 1.0). Calculated, not tested.
  `caldera check` still uses the linear tets.

1. **Read and merge PR 16** (`side-loads-report`: README, `ROBUSTNESS.md`, `SIDE_LOADS_REPORT.md`, chart, all with the numbers of the third verifier), but only after PR 4 and PR 7. The queue ended on 30 December at 03:10 with every job done.
2. **Decide about `ge_side5`:** leave it as a miss (my advice), or design another round. `ge_tilt5` weighs 1.1 g more and does its job better.
3. **The verifiers of the heat branches:** `verifier-3` and `piston-1` may change again, now that the queue has ended.
4. **The pull requests**, each on top of the one before: PR 4 (`verifier-2`) and PR 3 (`heat-1`) into `side-loads`, PR 7 (`verifier-3`) into `verifier-2`, PR 6 (`heat-2`: quadratic tets, material data) into `heat-1`, PR 5 (`piston-0`) into `heat-2`, and at the end
   `side-loads` into `main`. The three heat branches still have the first verifier until PR 4 and PR 7 are merged into them. `piston-1` only joins `piston-0` and `verifier-3` for the piston in the queue.
   PR 12 (`heat-3`, the coupled gradient) goes into `piston-1`, PR 13 (`heat-4`, parts designed for heat) into `heat-3`, PR 14 (`piston-2`, the piston without the oil on its inside) into `heat-4`,
   PR 15 (`pressure-read`, the heat check reads the stress under a pressure) into `piston-2`, PR 17 (`piston-505`) into `pressure-read`.
   **Into `verifier-3`, possible now:** PR 8 (`linux-test`) and PR 9 (`pits-and-walls`). PR 10 (`plate-cure`) stays a draft, because the plate is parked.

## Moved here from STATUS.md on 31 December 2026

- **The tests:** what the full fast suite says on this computer and on GitHub (Windows and Linux) is written in the pull requests of `release-1` (PR 18) and `print-ready`, failures first.
- **The three heated parts** were designed and checked again from nothing on 30 December. The numbers moved a little and no verdict did. No commit was the cause: with the old number of threads and the old restarts the old files come out again, byte for byte. Old and new: [HEAT_REPORT.md](../HEAT_REPORT.md).
- None of the three parts was close to buckling (finding 34), but that was checked once, with a separate script and slightly lighter versions of them.
- **23 December.** GE's and SimJEB's files, and shapes made from them, stay out of git. The smallest gap in the GE bracket stays 2.54 mm. The upright keeps its placeholder loads until you set your own. The claim of 682 MPa for the 254 g part is withdrawn, and Phase 10's chain is not run again.
- **26 December.** The upright is not repaired. Heat in 3D is built up to thermal stress (H1, H2). The coupled gradient waits until you have derived it.
- **24 December.** Parts are designed with a margin of 5% and judged by the full limits. If a part passes, it is final: no chasing the last gram. You derive fatigue, heat, contact and buckling by hand before anything is built. The old `ge_bracket_254g.stl` stays public with its warning.
- **27 December.** The verifier is repaired once more: a place in doubt gets a new ball around its highest value, and the fifth mesh comes from the ball of the fourth. 7075-T6 gets 2.796 g/cm³. The piston's loads are approved for the study, not for a design with heat: you work out the inertia and the side force of the rod by hand.
