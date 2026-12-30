# Report: brackets for side loads

30 December 2026. Everything here is a linear calculation. Nothing has been printed or loaded, and no physics was added. All numbers are from the third frozen verifier (`caldera/verify.py`, fingerprint `c64a0c045416`).

## What failed

- **The bracket for a 5% side force, `ge_side5`, misses its limit** by 0.7%: at most 711.3 of 706 MPa, without any tilt. The first verifier passed it, and the README said so until 27 December. That was wrong.
- **The contest bracket, held at the hole walls only,** misses near the bolts by 5% (630.4 of 600 MPa).
- **The repaired 254 g design, held at the hole walls only,** misses there by 14% (686.2 of 600 MPa).
- **The upright** has one sharp inside corner whose stress keeps rising (52, 64, 79, 99 MPa), so it has no bound.
- **The bell crank and the engine mount with less overhang pass by less than 1%**: 277.6 of 280 MPa, and 1,493 of 1,500 mm² of overhang. That is less than the check is good for.
- **The verifier still misses some sharp corners** ([README](README.md#what-the-verifier-does-not-see)).
- **The side force bracket needed three rounds.** The first part missed by 11.5%, the second by 28%: between two rounds the optimizer had opened a hole of a few millimetres in a loaded web.

## What was asked, and what came of it

| | Result |
|---|---|
| **README** | It says what the bolts hold: our bracket by the walls of the holes and the flat rings around them, GE's winner by the walls only |
| **Verifier** ([details](break-testing/VERIFIER_FLAWS.md)) | Repaired and frozen three times. Every finished part was judged again by the last one |
| **Sharp corners** | `run` stops after the first round that a sharp inside corner of the drawing decides, and names the edges to round |
| **Two new brackets** | One passes: `ge_tilt5`, 297.9 g, at most 679.2 of 706 MPa. One misses: `ge_side5`, 296.9 g |
| **Tilt** | `ge_tilt5` passes up to 6°, the contest bracket up to 1.4°, the others not even without a tilt or not tried, see the table |
| **Unchanged** | The margin stays 5%, the saved print predictions are as they were |

| Bracket | Bolts hold | Mass | Allowed tilt | As planned: part, bolts | Tilted by 5° | Tilted by 10° |
|---|---|---|---|---|---|---|
| Contest version | walls and rings | 284.5 g | **1.4°** (not 1.7°) | 651, 512 | **844**, 527 | **1122**, 539 |
| Contest version | walls | 284.5 g | none: it misses a limit without any tilt | 683, **631** | – | – |
| Repaired 254 g design | walls | 268.4 g | none: it misses a limit without any tilt | 691, **687** | – | – |
| New: 5% side force | walls | 296.9 g | none: it misses a limit without any tilt | **712**, 546 | **847**, 558 | **963**, 567 |
| New: 5° tilt | walls | 297.9 g | **6.0°** (not 6.3°) | 663, 547 | 687, 560 | **808**, 577 |
| GE's winner | walls | 343.3 g | none: it misses a limit without any tilt | **1234**, **759** | **2267**, **790** | **2005**, **822** |

Highest stress, at most, in MPa: in the part (limit 706) and near the bolts (limit 600). This table takes GE's four loads only. The two new brackets were designed for more, and under all of those they read 712, 549 (side force) and 680, 551 (5° tilt). **Bold**: over the limit.

![Mass against allowed tilt](images/ge_tilt.png)

## The verdicts that got friendlier

The second verifier failed `ge_tilt5`, because it saw the stress rise at one place that the third verifier says settles. A verdict that gets friendlier is suspicious, so each such place got a second look (`second_look.py`): the stress at *fixed points* on five meshes, each twice as fine as the one before. Beside a sharp corner the steps do not get smaller. Here they do:

| Part, load | Place | Stress at the hottest fixed point, MPa | It |
|---|---|---|---|
| `ge_tilt5`, `vertical left` | (-82, -23, 38) | 533.3, 543.7, 548.7, 550.2, 550.4 | settles |
| `ge_tilt5`, `vertical` | (-82, -23, 38) | 512.5, 522.6, 527.4, 528.8, 529.1 | settles |
| `ge_tilt5`, `vertical` tilted by 5° | (-82, -23, 38) | 532.0, 542.4, 547.3, 548.8, 549.1 | settles |
| `ge_tilt5`, `diagonal` tilted by 5°, worst for the bolts | (-66, -46, 28) | 496.7, 505.8, 510.0, 511.1, 511.5 | settles |
| `ge_side5`, `diagonal left` | (-82, -52, 25) | 624.4, 643.4, 651.6, 654.3, 655.5 | settles, but the part misses its limit elsewhere |

So `ge_tilt5` passes, as planned and tilted by 5°. All these places are far below 706 MPa. The highest value *anywhere* in the ball climbs a little longer than at the fixed points, because a finer mesh has more points to find it with: that misled the second verifier. The five looks used a small ball (2.5 elements, the verifier takes 4.5), because five meshes in the large one do not fit into the memory.

## What was decided on 30 December

- **`ge_side5` stays a miss.** There is no further round. `ge_tilt5` weighs 1.1 g more and does its job better.
- **`ge_tilt5` is the bracket for real loads.** Before printing, its three flat pits have to be filled first, and then it needs a new check.

## Three things to learn from it

1. **A design is only good for the loads it was given.** GE's four loads have nothing along the pin, and 5° of tilt costs the contest bracket 20% over its limit.
2. **It is cheap to ask for more.** 13.4 g (5%) buy 6° instead of 1.4°.
3. **A verifier has to be tested like a part.** The first one passed `ge_side5` under ten loads and failed it under four of them. That cannot be, and it is how the flaw was found.
