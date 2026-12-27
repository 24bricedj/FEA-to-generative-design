# Night report, 26 December 2026

All numbers are calculated, not tested. The limits of the gates were set before the code existed, and none was loosened.

## Failures first

- **The heated thick cylinder missed my limit at first.** The order of its stress had to be above 0.8. With 4, 8 and 16 cells through the wall it began with
  0.76. I kept the limit and took 8, 16 and 32 cells. Over all four meshes the order is 0.76, 0.88, 0.96.
- **An old test fails now and then on GitHub's Linux computers:** one of three runs of the same code (`04629a6` on `side-loads`). It has no heat in it. The test
  plate met its limits but weighed 8.32 g, and the test allows 7.78 g. The grams depend on the computer (finding 41). I changed nothing.
- **Heat works in `caldera check` only,** for the solid design space. `run`, `preview` and `verify` refuse a file with heat.
- **The upright still does not pass.** I did not repair it.

## Done means

- [x] `CLAUDE.md` exists, `STATUS.md` has at most 120 lines: `wc -l STATUS.md` gives 90 on `side-loads`, 94 on `heat-1`. The old text is in `docs/HISTORY.md`.
- [x] README has the final numbers and says that the upright does not pass: `grep -n "does not pass any more" README.md` gives line 74.
- [x] The failing hook: plugin `parallax-threejs` 0.4.12, `hooks/post-edit.js`. It misses `node` (`node: command not found`, exit 127). Nothing was changed.
- [x] Every gate of H1 and H2 passes: `pytest tests/test_heat.py -s -k gate` gives 11 passed.

| Gate | Result |
|---|---|
| H1: linear temperature, irregular mesh | exact to 3e-16 of its span; with flux or fluids at the walls to 2e-14 |
| H1: hollow cylinder, walls held, 4 / 8 / 16 cells | off by 0.60 / 0.15 / 0.039% of the 80 degrees, order 1.98 and 1.96 |
| H1: hollow cylinder, a fluid on both sides | off by 0.13 / 0.032 / 0.0081%, order 2.02 and 1.98 |
| H1: heat in equals heat out (1e-8) | differ by 1e-14 of the total or less |
| H2: free block, 80 degrees warmer | 4e-12 MPa |
| H2: block held on all sides, 80 degrees warmer | -480.000000000000 MPa, closed form -480 |
| H2: heated thick cylinder, 8 / 16 / 32 cells | stress off by 10.8 / 5.8 / 3.0%, displacement by 1.3 / 0.33 / 0.08% |

- [x] The full fast suite passes: `pytest -n 4 -q` gives 542 passed in 15:12. `git diff side-loads -- caldera/verify.py` is empty.
- [x] Without heat nothing changes: a small `caldera run` with the old and the new code gives the same `part.stl`, `part.vtu`, `report.html` and arrays, byte for byte.
- [x] Both branches are pushed, and the pull request is open: https://github.com/24bricedj/FEA-to-generative-design/pull/3

## What I decided for you

- A part has no thermal stress at 20 °C, unless `heat.reference` says otherwise. Bare heat numbers are °C and SI, whatever the `units` block says.
- The built-in materials got typical data sheet values for conductivity and expansion. They are not design values.
- Two surfaces that touch may not be held at different temperatures, because the heat flow at their common edge would have no limit.
- I reviewed the branch myself, because `CLAUDE.md` says no subagents.

**Open for you:** What to do about the Linux test? I would look for the reason and not raise its limit. And `break-testing/overnight.py` is not in git, although
`CLAUDE.md` and `STATUS.md` name it.

## The two questions for tomorrow (`LEARNING.md`, 22 and 23)

1. Put `q = h (T_inf - T)` into the surface term of the weak form. What stays on the right side, and which 3x3 matrix moves to the left?
2. Inside a tet the temperature is linear. Show that the average of its four corners gives exactly the same thermal load. What does the average leave out?
