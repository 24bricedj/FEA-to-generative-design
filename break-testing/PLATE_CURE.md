# The cure for the small plate

28 December 2026. Everything here is calculated, not tested, and on small plates only.

The plate of `tests/test_end_to_end.py` weighs 5.9 to 8.7 g, depending on the last digit of the computer (`TWO_RUNS.md`). Dexter chose the cure: **round the design after every step, and repair only
where a limit is missed.**

**Result: it does not cure the plate.** With another number of threads the part stays the same. But small disturbances still give parts of 5.8 to 7.9 g, and Windows and Linux make 6.6 and 8.7 g from the same first part. The numbers and the reason are at the end.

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

## What came out: not cured

All runs on GitHub's computers, each on one of its own ([run 52350091114](https://github.com/24bricedj/FEA-to-generative-design/actions/runs/52350091114)). First part → finished part, in g. Bold: heavier than the test allows. Every finished part meets its limits.

| Run | With the cure, Windows | With the cure, Linux | Old program (`verifier-3`), Linux |
|---|---|---|---|
| `t2` | 5.991 → 6.645 | 5.991 → **8.730** | 5.968 → 6.612 |
| `t1` | 5.991 → 6.645 | 5.991 → **8.730** | 5.814 → 7.124 |
| `t3` | 5.991 → 6.645 | 5.991 → **8.730** | 5.821 → 5.934 |
| `t8` | 5.991 → 6.645 | 5.991 → **8.730** | 5.815 → 6.142 |
| `old` | 5.991 → 6.645 | 5.991 → **8.730** | did not finish |
| `force+` | 6.593 → 6.258 | 6.593 → 7.624 | 5.989 → 6.808 |
| `force-` | 5.973 → 6.815 | 5.973 → **7.865** | 5.819 → **7.822** |
| `start1` | 5.783 → 5.821 | 5.783 → 5.833 | 6.417 → 6.872 |
| `start2` | 5.760 → 5.806 | 5.760 → 5.818 | 5.970 → 6.406 |
| `mesh1` | 6.228 → 6.404 | did not finish | 5.982 → 6.083 |
| `mesh2` | 5.835 → 5.861 | 5.835 → 5.894 | 5.809 → 5.919 |
| `both` | 5.857 → 6.137 | 5.857 → 6.137 | 6.891 → 6.598 |
| **Lightest to heaviest** | 5.81 to 6.82 g | 5.82 to 8.73 g | 5.92 to 7.82 g |

Against the definition:

| | Windows | Linux |
|---|---|---|
| 1. Every run meets every limit | yes | **no**: `mesh1` did not finish. GitHub's computer shut down, probably out of memory (the same run took 13 GB on Windows). The other 11 meet theirs |
| 2. The heaviest at most 1.05 times the lightest | **no**, 1.17 times | **no**, 1.50 times |
| 3. Every part below 7.78 g | yes | **no**, 6 of 11 are heavier |

The old program had the same runs on Linux: 1.32 times, and 1 of 11 too heavy (its run `old` did not finish either, in the same way). So on Linux the cure is no better, but worse. The second plate: 8 runs, 5.76 to 6.17 g, 1.07 times. That is not within 5% either.

## Why

1. **Rounding does its job, but the job is small.** With 1, 2, 3 and 8 threads, and with the arithmetic of 2008, the part is the same on each system. But rounding only takes away what is much smaller than its grid of 0.001.
2. **Windows and Linux mesh the same part differently.** Both make the same first part of 5.991 g. Windows fills it with 31,781 elements and Linux with 32,110, so the verifier reads 17.47 and 17.49 MPa. The next optimization learns from this number, and makes parts of 6.55 and 6.25 g.
3. **The repairs are the lottery.** In all these runs together there are 12 different repairs with thicker walls only. Each cost 0.01 to 0.04 g, and none of them made the miss larger. There are 22 with a larger radius. They cost 0.2 to 2.0 g each, and 5 of them made the miss larger.
   On Linux a miss of 1.3% got one larger radius: 0.40 g more, and a new hot place 17% over the limit. A repair that makes a part worse is not taken back, the next one goes on top of it (`stronger` in `caldera/pipeline.py`). Two more followed. The part that came out has 8.73 g and needs only 10.8 of its 14 MPa.
   "Only where a limit is missed" makes fewer repairs, not smaller ones. A radius still grows by at least half, however small the miss is. `TWO_RUNS.md` had warned of exactly that.
4. **On a large part rounding would probably not hold.** Measured on this plate: from the same rounded design, one step with 1 and with 3 threads ends 9e-11 apart on average, at most 7e-8. If a value lies right between two rounded ones, the two computers round it to different sides. On the plate that is expected 0.04 times in a whole run, and it did not happen.
   If the difference per step is the same on the engine mount (100,338 elements, say 300 steps), it is about 3 times per run. That is an estimate, not a run. LEARNING.md, question 28, has the calculation.

## What this means

- The task stops here. There is no command for the engine mount, because the cure does not work on the plate.
- I would not merge this change. It gives every example another design, and the plate stays a lottery.
- If you want to go on, the size of a repair comes first: thicker walls before a larger radius, and a radius that grows with the miss instead of by at least half. That is an idea, not tried.
- The test with its 7.78 g stays as it is, so it stays red now and then.
