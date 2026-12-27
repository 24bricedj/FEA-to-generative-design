# Day report, 27 December 2026

Every number here is calculated, not tested. The queue is still running, so no number of a finished part is final.

## What fails or is open

1. **Neither new GE bracket passes.** `ge_tilt5` misses: under GE's vertical load the stress at (−82, −23, 38) still rises on the fourth mesh (525, 527, 532, 537 MPa), so it has no upper bound. `ge_side5` has no rising place any
   more, but that is the friendlier of two answers, so it does not count as passing until you decide.
2. **The final numbers are not final.** The queue started at 11:48 with 24 jobs. My estimate is more than 20 hours. Until it is done, the README, ROBUSTNESS.md and the table in STATUS.md hold numbers of the old verifier.
3. **The built-in yield stresses were too high for a design.** They were typical values, not minimums. Ti-6Al-4V: 880, now 827 MPa (−6%). 6061-T6: 276, now 241 (−13%). 7075-T6: 503, now 462 (−8%).
4. **Another processor gives another part:** 5.9 to 8.3 g for the same small plate. That is why the test fails on Linux, and it is a weakness of the tool, not only of the test.
5. **The piston's stresses have not settled** (72, 63, 69 MPa on three meshes), its pin bores give no result without contact, and the oil gallery makes it 22 °C cooler but not stronger.

## The six tasks

| Task | Result | Evidence |
|---|---|---|
| 1. The contradiction | The script was right, the verifier was wrong: a hotter load case ended the search in all the others. Now every load case is judged as if it were the only one, and the part gets the worst answer. Frozen again, `4dac341a20e0` | [PR 4](https://github.com/24bricedj/FEA-to-generative-design/pull/4), flaw 5 in its `VERIFIER_FLAWS.md`, tests written first |
| 2. Heat accuracy | All gates pass. The free block has 5e-9 MPa (linear tets 90, 78, 51). On the finest mesh the cylinder is 0.24% off (linear 7.1%) and the hollow sphere 0.68% (linear 13.3%) | [PR 6](https://github.com/24bricedj/FEA-to-generative-design/pull/6) |
| 3. Material data | 902 values from 33 opened sources for five alloys, 28 gaps marked, 5 built-in values corrected | `materials/` in PR 6 |
| 4. The Linux test | The processor, not chance and not the threads. Seven of ten GitHub computers give 8.32 g, the limit is 7.78 g. It was not raised | finding 44, [the run](https://github.com/24bricedj/FEA-to-generative-design/actions/runs/52155124985) |
| 5. Documents | Only STATUS.md, because the numbers are not final. The README says that the verdict on `ge_side5` is withdrawn | this commit |
| 6. Piston | a) done, with a source or the word assumption for every load. b) and c) are the last two jobs of the queue | [PR 5](https://github.com/24bricedj/FEA-to-generative-design/pull/5), its `docs/PISTON.md` |

## Your decisions

1. **Rises that are probably none** (flaw 6). At a fixed point both stresses settle, at 338 and 529 MPa, far below their limits of 600 and 706. Two repairs of the verifier are possible, and each needs all numbers again. I changed nothing,
   because a verifier that is repaired until a part passes is worth nothing. My advice: wait for the queue, look at old and new side by side, then decide.
2. **The Linux test.** I propose three lines in `.github/workflows/tests.yml` that make every computer use the same kind of arithmetic: `OPENBLAS_CORETYPE: Haswell`, `MKL_CBWR: AVX2`, `NPY_DISABLE_CPU_FEATURES: "X86_V4 AVX512_ICL
   AVX512_SPR"`. Then all ten computers pass: 5.93 g on the nine with AMD processors, 6.27 g on the one with Intel. So it helps, but it is no full cure. The branch `linux-flake` was only for this search and can be deleted.
3. **The loads of the piston,** before anything is designed with heat. Nine rows of the table in `docs/PISTON.md` rest on an assumption.
4. **The density of 7075-T6:** 2.81 in the program, 2.796 in every source, so 0.5% less mass for the engine mount and the bell crank. Not changed.

## When the queue is done

`results\verifier-2\overnight\summary.txt` says how far it is. Then, in `results\worktrees\verifier-2`: `..\..\..\.venv\Scripts\python break-testing\old_and_new.py` shows old and new side by side and marks every number that got
friendlier. If the window was closed: `..\..\..\.venv\Scripts\python break-testing\overnight.py` goes on where it stopped. Until then nothing may change in that folder, and `results\worktrees\piston-0` has to stay.

## Not finished when my usage limit was reached

- **The review.** A second reader without my notes has been checking all new code since 11:46. No findings had arrived, so nobody else has checked this work yet. If it finds a mistake in `caldera/verify.py`, the queue has to start
  again.
- **The full fast suite.** On `verifier-2` it ran once: 494 passed, 3 failed. The reasons are in commit `1f65532`, and the test files of all three pass now, but the whole suite was not run again. On `heat-2` and `piston-0` I ran
  only the tests of the files I touched. GitHub runs all of them on every push: look at the pull requests. On Linux the test of decision 2 can fail there.
- **The material data.** Of the three new yield stresses I found only the one of Ti-6Al-4V on its page myself (120 ksi). Those of 6061-T6 and 7075-T6 rest on the reading of the first helper, who compared every value twice.
