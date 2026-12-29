# Day report, 27 December 2026

Every number here is calculated, not tested. The queue is still running, so most finished parts still have the numbers of the old verifier.

## What fails or is open

1. **Both new GE brackets miss.** One place on each still rises on the fourth mesh, so its stress has no upper bound (limit 706 MPa): 545, 548, 554, 559 MPa on `ge_tilt5` and 640, 643, 646, 650 MPa on `ge_side5`. Both rises are
   probably none (decision 1), but until you decide they count.
2. **The final numbers are not final.** 5 of 25 jobs are done, and I estimate about a day for the rest.
3. **The built-in yield stresses were too high:** typical values, not minimums. Ti-6Al-4V 880, now 827 MPa (−6%). 6061-T6 276, now 241 (−13%). 7075-T6 503, now 462 (−8%).
4. **Another processor gives another part:** 5.9 to 8.3 g for the same small plate. That is why the test fails on Linux, but it is a weakness of the tool.
5. **The piston's stresses have not settled** (72, 63, 69 MPa on three meshes), and its pin bores give no result without contact. The oil gallery makes it 22 °C cooler, not stronger.

## Old and new side by side

MPa, upper bounds. Bold: misses. "Rises" is the highest reading at a place that has no bound.

| | Limit | Ten load cases, old | Ten, new | GE's four of them, old | Four, new |
|---|---|---|---|---|---|
| `ge_tilt5`, part | 706 | 671 | **671, and 560 rises** | **660, and 538 rises** | **660, and 537 rises** |
| `ge_tilt5`, near the bolts | 600 | 546 | 546 | 542 | 542 |
| `ge_side5`, part | 706 | 700 | **700, and 651 rises** | 700 | 700 |
| `ge_side5`, near the bolts | 600 | 550 | 550 | **547, and 346 rises** | 547 |

The old verifier passed both with ten load cases and failed both with four of these ten, which cannot be. With the new one fewer loads are never worse.

## The six tasks

| Task | Result | Evidence |
|---|---|---|
| 1. The contradiction | The verifier was wrong, not the script: a hotter load case ended the search in the others. Now every load case is judged as if it were the only one, and the worst answer counts. Frozen again: `4dac341a20e0` | [PR 4](https://github.com/24bricedj/FEA-to-generative-design/pull/4), flaw 5 |
| 2. Heat accuracy | All gates pass. Free block: 5e-9 MPa (linear tets 90, 78, 51). Error on the finest mesh: cylinder 0.24% (linear 7.1%), hollow sphere 0.68% (linear 13.3%) | [PR 6](https://github.com/24bricedj/FEA-to-generative-design/pull/6) |
| 3. Material data | 902 values from 33 opened sources, 28 gaps marked, 5 built-in values corrected | `materials/` in PR 6 |
| 4. The Linux test | The processor, not the threads. Seven of ten GitHub computers give 8.32 g, the limit is 7.78 g. It was not raised | finding 44, [the run](https://github.com/24bricedj/FEA-to-generative-design/actions/runs/52155124985) |
| 5. Documents | The numbers are not final, so STATUS.md says what is left. In the README only the verdict on `ge_side5` is withdrawn | this commit |
| 6. Piston | a) done, every load has a source or the word assumption. b) and c) are the last two jobs of the queue | [PR 5](https://github.com/24bricedj/FEA-to-generative-design/pull/5), `docs/PISTON.md` |

## The review

A second reader, who had not seen the work, could not break the new verifier: no contradiction in 57 random parts with every combination of four load cases (the old one: 21). Repaired after that, with tests: the report's picture could
leave the deciding place grey, the queue took a crash for a finished piston, old numbers could have passed as new, and the piston's pressure stress was held against the yield stress of a cold piston (33%, now 50%).
Not checked by the reader: the GE brackets and the designed piston.

## Your decisions

1. **When does a stress count as rising?** (flaw 6) Now: if its last step is the largest. On `ge_side5` 1 MPa decides that (the old verifier read 640, 643, 647, 651). At fixed points the stress settles: at 529 MPa on `ge_tilt5` (vertical load),
   at 656 on `ge_side5`. Each of two possible repairs needs all numbers again. I made none: a verifier that is repaired until a part passes is worth nothing. My advice: wait for the queue, then decide.
2. **One sentence in `verify.py` is not exact** (flaw 7, on the safe side). I would correct it when the file is opened again.
3. **The Linux test.** Three lines in `.github/workflows/tests.yml` give every computer the same arithmetic: `OPENBLAS_CORETYPE: Haswell`, `MKL_CBWR: AVX2`, `NPY_DISABLE_CPU_FEATURES: "X86_V4 AVX512_ICL AVX512_SPR"`. Then all ten pass
   (nine with 5.93 g, one with 6.27 g). It is no full cure. The branch `linux-flake` can be deleted.
4. **The loads of the piston,** before anything is designed with heat. Nine rows of the table in `docs/PISTON.md` rest on an assumption.
5. **The density of 7075-T6:** 2.81 in the program, 2.796 in every source. Not changed.

## When the queue is done

`results\verifier-2\overnight\summary.txt` says how far it is. In `results\worktrees\verifier-2`, `..\..\..\.venv\Scripts\python break-testing\old_and_new.py` shows all parts side by side, and `break-testing\overnight.py` goes on if the window was
closed. Until the end, change no Python file and no example there, and keep `results\worktrees\piston-0`. One line in the summary says FAILED, "the CODE CHANGED": that was my restart at 15:07, and its number counts.

**Tests:** GitHub runs all fast ones on every push. On Windows they pass on `verifier-2`, `heat-2`, `piston-0` and `side-loads`. On Linux only the test of decision 3 fails, on any branch and not in every run, because the processor differs.
