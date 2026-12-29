# Blind trial: two new parts

24 December 2026. Two parts of our own, unlike the three examples. The drawings (`make_parts.py`) and problem files were written once and committed
before the first run. No code was changed for them. **Neither part passed.** Both failed at the same mistake in my drawings: sharp inside corners.

| | Bell crank | Pressure cover |
|---|---|---|
| What is new about it | two bearings and a spring as ball joints, a fork, a load 10° out of plane | a pressure load, the *stiffest* part for a given mass, steel, a round part |
| Mass | 79 g after round 1, **152.7 g** at the end, from 288 g | **768 g** (limit 750), from 2,382 g |
| Peak stress | 381 MPa and still rising (limit 280) | 281 MPa and still rising (limit 160) |
| Other limits | moves 0.15 of 0.4 mm: met | mass missed by 2.4% |
| Thinnest wall | 2.17 (2) mm | 2.18 (2) mm |
| Rounds, time | 5, 41 minutes | 5, 66 minutes |
| Verdict of the program | "NOT every check passes" | "NOT every check passes" |

## What worked

- Both files were understood at the first attempt, with ball joints, a pressure and `objective: compliance`.
- **`check` had warned within seconds**: "the design space has sharp inside corners, 92 mm of them in all, one near [56, 5, 17]. If material stays there, its exact
  stress is infinite, and no design can meet a stress limit. Round them in the geometry file". `examples/README.md` says the same. I went on, because the files were to be written only once.
- The joint forces of the crank agree with a calculation by hand: 7,001 N in the spring, 1.4 × 5,000 = 7,000 by the lever arms.
- Both STLs are closed, in one piece, without cavities, and keep their walls, gaps and interfaces.
- Nothing crashed, and no failed part was called good. The verifier named the spots, all of them on the corners of the drawing.

## What broke

1. **My drawings.** The crank has a sharp corner where its arms meet, at (30, -24), and at the bottom of the fork. The cover has one around each bolt-head pocket. The
   stress there rises by 25 to 34% with every finer mesh, without end.
2. **The package fights a corner that it cannot win.** It knew from `check` that the corner was in the drawing, and from round 1 that the stress has no bound there. Still it did four more
   rounds. In the crank the last two added 66 g, nearly doubling the part, "a larger radius at 126 places and a thicker wall at 350 places". It should stop after round 1 and
   say: round this corner. That would have saved 33 of 41 and 49 of 66 minutes.
3. **A mass limit is not kept with any reserve.** The first cover was designed for exactly 750 g and came out at 791 g, because thin walls and hollows were filled afterwards
   (5% in round 1, 9% in round 5). `margin` covers stress only.
4. **The best round is hard to see.** The program delivered round 3 of the cover (768 g, over the mass limit), although round 4 (739.5 g) met the mass limit and had the same stress, 286 instead of 281 MPa.

None of this was corrected during the trial. **Point 2 was fixed on 25 December.** The same two parts, taken from their stored first rounds:

| | Before | Now |
|---|---|---|
| Bell crank | 5 rounds, 41 minutes | stops after round 1, which had ended after 8 of the 41 minutes. "Round the edge from [30, -24, 24] to [30, -24, 0], 24 mm long ... the edge from [56, -18, 7] to [56, 16, 7], 34 mm long" |
| Pressure cover | 5 rounds, 66 minutes | stops after round 1, which had ended after 17 of the 66 minutes. It names the closed edges at the bottom of five of the six bolt pockets, each 40.5 mm long |

These are the corners I had to find by hand the day before.

## Afterwards: the crank with its corners rounded (not blind)

To see whether the drawing really was the cause, I rounded only those corners of the crank (6 mm where the arms meet, 3 mm at the bottom of the fork) and ran it once more.
Loads, limits and settings stayed the same (`bell_crank_rounded.yaml`).

| | Blind | Corners rounded |
|---|---|---|
| Mass | 152.7 g | **77.5 g** |
| Peak stress (limit 280 MPa) | 381 and rising | **at most 273** |
| Movement (limit 0.4 mm) | 0.15 mm | 0.33 mm |
| Rounds, time | 5, 41 minutes | 2, 14 minutes |
| Verdict | fails | **every limit is met** |

So the pipeline can do this part, and the drawing was at fault. The cover was not repeated: it presumably has the same cause, but that is not shown.
