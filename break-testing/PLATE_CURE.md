# The cure for the small plate

28 December 2026. Everything here is calculated, not tested, and on small plates only.

The plate of `tests/test_end_to_end.py` weighs 5.9 to 8.7 g, depending on the last digit of the computer (`TWO_RUNS.md`). Dexter chose the cure: **round the design after every step, and repair only
where a limit is missed.**

## What counts as cured

This section was written and pushed before the program was changed and before the first run.

**Cured means all three:**

1. Every run meets every limit, judged by the third frozen verifier (`c64a0c045416`), and every printing check passes.
2. The heaviest part weighs at most 1.05 times the lightest.
3. Every part weighs less than 7.78 g. That is the limit of the test, and it stays what it is.

**The 12 runs.** All start like `caldera run`, with the plate and the settings of the test:

| | Run | What is different |
|---|---|---|
| Other arithmetic | `t2`, `t1`, `t3`, `t8` | 2, 1, 3 and 8 threads |
| | `old` | 2 threads, and both math libraries told to work as on a processor of 2008 |
| Small disturbances | `force+`, `force-` | the load is 0.1% larger, or smaller |
| | `start1`, `start2` | every element of the first design is off by up to 0.01 at random |
| | `mesh1`, `mesh2` | every inner node of the design mesh is moved at random by up to 1% of an element |
| | `both` | 3 threads, the load 0.05% larger, start and mesh both off, with other random numbers |

Rounding makes the first five the same part, so they prove little. The seven disturbances are larger than the rounding (0.001), so it cannot take them away. They are the real test.

**Rules for me:**

- All 12 count. A crash, or a part that still misses a limit after all rounds, is a failure.
- "Missed" is what the verifier says: a bound above the limit, or no bound. A place that it did not study counts as missed if its stress on the whole part, times what finer meshes typically add, lies above the limit.
- If I change the method after seeing numbers, all runs are done again with new random numbers, and the old results stay in this file.
- The old program gets the same disturbances. If it stays within 5% too, this test shows nothing.
- A second plate, on which nothing has been tried yet (48 x 20 x 4 mm, the load at its upper corner, 25 MPa), gets `t2` and the seven disturbances. It is not part of "cured", but its result is reported,
  also if it is bad.
