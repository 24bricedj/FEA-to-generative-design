# One plate, two weights

The small plate of `tests/test_end_to_end.py` came out at 5.9 g on one of GitHub's processors and at 8.3 g on another. Where do two such runs part ways, and what would help?
27 December 2026. Everything here is calculated, not tested, on this one plate only (limit 14 MPa, margin 5%), and nothing in the program was changed. The script is `two_runs.py`.

Another number of threads stands in for another processor. Both add the same numbers in another order, so the last digit differs. With the same settings a run is the same to the last bit.

## Where they part

1. **The first solve.** Matrix and load are the same in every bit with 2 and with 3 threads. The answer of PARDISO is not: the slopes of the limit differ by 1e-13.
2. **It grows slowly.** One step of the optimizer turns that into up to 2e-8 in the design, and 37 steps into 4e-6.
3. **Step 38: a switch.** MMA moves the walls of every element farther out if its last two moves went the same way, and closer if they did not (times 1.2 or 0.7). One single element had hardly moved, and the last digit decided its sign. The designs jump
   from 4e-6 to 3e-3 apart. This happened at the same step in every variant.
4. **Step 60:** 0.2 apart, so another layout. The first parts weigh 5.82 to 5.98 g.
5. **The repairs between the rounds make the big jumps.** The plate is stressed fully almost everywhere: 12 to 14.5 of 14 MPa. The repair gives more material to every place above 95% of the limit, not only to those that miss it. One percent more or less makes
   that 3 places or 11. With step 3 cured, two first parts of 5.833 and 5.832 g missed by 3.3 and 3.0%. One became 5.98 g. The other became 7.30 g, got a new notch by its repair (19 MPa), and ended at 7.80 g.

So the 8.3 g do not come from the optimizer. They come from the repairs.

The size of a repair matters as much as their number. A radius always grows by at least half, however small the miss is. With 4 threads and cure A, a miss of 0.8% was answered with one larger radius: 0.45 g more, 7% of the part, and a new notch with 16.3 MPa.

## Three cures

First part: before any check. Finished part: after all rounds, every limit met. "Old processor": OpenBLAS told to work as on one of 2008.

| | First part (g) | Finished part (g) |
|---|---|---|
| As it is: 2 threads, 3 threads, old processor, MKL "compatible" | 5.82, 5.97, 5.97, 5.82 | 6.07, 6.44, 6.39, 6.76 |
| Only step 3 cured, smooth walls: 2, 3 threads, old processor | 5.833, 5.832, 5.834 | 5.98, 7.80, 7.99 |
| **A. Smooth walls, and repairs only where a limit is missed:** 2, 3, 4 threads, old processor | 5.833, 5.832, 5.833, 5.834 | 5.99, 5.87, **7.52**, 5.88 |
| **B. The design rounded to 0.001 after every step:** 2, 3 threads, old processor (first part also 4) | 5.951, all | 6.357, all |
| B, and repairs only where a limit is missed: 2, 4 threads | 5.951, both | 6.264, both |
| **C. The same arithmetic everywhere:** 2, 3 threads | 5.886, both | not tried |

**A. No switch where nothing moves, and no repair where nothing misses.** The factor for the walls goes smoothly through 1 when an element hardly moves, and only places above the limit, or without a bound, get more material. *Cost:* two small changes, in `mma.py` and
`pipeline.py`. No more steps (140 to 145, now 141 to 150), but often one more round. It gives the lightest parts, and it fails in one of four: the first repair was too large there.

**B. Round the design.** Differences in the last digits are gone after every step, unless a value lies right between two. *Cost:* one line, and 167 steps instead of 141 to 150. The part is the same on every setting that I tried, but not better: the repairs still jump, only
everywhere in the same way, and a small change of the problem can still change the weight a lot.

**C. Fix the arithmetic.** Always 4 threads for PARDISO, `MKL_CBWR=AVX2`, `OPENBLAS_CORETYPE=Haswell`. *Cost:* nothing changes in the method, but it is slower on large computers, it needs a processor with AVX2, the last setting crashed other tests on Linux, and it hides the
weakness instead of curing it. The settings of PARDISO that are meant for this (iparm 2 and 34) changed no bit at this size.
**On GitHub it is not enough.** The tests there run with these two settings and 2 threads. With the third verifier the same code still failed in 3 of 5 runs, with 8.25 g on Windows and 8.68 g on Linux, and passed in the other two. The logs do not name the processor, and I have not looked for what
still differs.

With A or B every design comes out differently. Finished parts stay valid, because each is checked on its own. But `caldera run` would give another part than the one in the tables until the examples are designed again.

The runs above use the first verifier. With the third one, frozen afterwards, the lottery is the same: 8.25 g with 2 threads and 6.42 g with 3. With B and repairs only where a limit is missed it is 6.27 g (2 threads).

What did not help: to leave the walls of elements that hardly move where they are (first parts of 5.88 to 6.14 g), and to round to 0.0001 (5.82 and 5.83 g).

**Tried on 28 December, and it does not cure the plate:** [PLATE_CURE.md](PLATE_CURE.md). What follows is the advice as it stood before.

**My advice: B, and repairs only where a limit is missed.** Two small changes, the same part everywhere, and 6.26 g here. After that the size of a repair needs a look of its own. One plate is thin evidence: try the engine mount before you decide.
