# Day report, 31 December 2026

Everything here is calculated, not tested. Jobs 0 to 7B of the master run are done. The verifier is unchanged and no limit was loosened.

## What missed

- **The GT3 upright misses if the tires grip with 1.7 instead of your estimate of 1.5:** 174.7 of 160 MPa. The limit is reached near 1.59.
- **Its first run missed:** a sharp tip in the bottom of the lower cup. Try 2 has 10 mm of solid metal there.
- **The 505.5 g piston without the oil on its inside goes past yielding in firing:** 103% of the yield stress with the forces alone, 102% with the heat (one mesh).

## The main table

| Part | Mass | Result | Verdict |
|---|---|---|---|
| GT3 upright, grip 1.5 (**estimate**), surface to be shot peened | 2547 g | at most 149.1 of 160 MPa (cornering) | passes |
| The same, pits filled, to print | 2547 g | at most 149.2 of 160 MPa | passes |
| Solid piston, firing decides | 750 g | 40% of yield with the oil inside, 53% without | checked, no limit set |
| 505.5 g piston, firing decides | 505.5 g | 72% of yield with the oil inside, **103% without** | **fails without the oil** |
| A second upright without downforce (job 2g) | still running | – | – |

## What is done

1. **Order:** 13 old pull requests closed as replaced by PR 18. Nothing was missing in `main`.
2. **Loads:** your formulas for piston and upright, with your numbers as tests. All agree.
3. **Print:** two STL files and a saved prediction. At 60.7% (Form 4, 258 g of resin): 1,040 to 1,820 N/mm, first crack at 1.3 to 4.2 kN if the joints are clamped.
4. **Customer:** `caldera new`, `caldera report`, and one page of questions ([INTAKE.md](INTAKE.md)). Reports for the upright, the mount and the piston (a miss).
5. **Films, outside git:** 15 real clips, two films of the upright, the opening film in two formats, and the recording. All in `results/content/for_website`.

## What you have to decide

1. **Real inputs for the upright,** the grip first. Then the moments from the offsets of tire and disc, by hand.
2. **Your formula F_net = F_gas − m·|a| holds only while the acceleration points down,** up to about 74° after the top. Near the bottom the sign turns. All three load cases here are inside that range.
3. **The surface of the upright.** 160 MPa for endless cycles needs a peened or machined surface: as built, printed Scalmalloy holds about 90 MPa (source in `materials/README.md`).
4. **The gradient of the acceleration load,** by hand (LEARNING.md, section 36). Without it no piston can be designed with inertia.
5. **People in the clips:** one shows a scientist with a USGS shirt. The license allows the film, but do not put it beside a sales claim. USGS and the CT authors must be named on the page (`SOURCES.md`).
6. I added a margin of 5% to the upright's file, as in your other parts. It is not in your text.

## Merge in this order

PR 20 (`content`), PR 21 (`gt3-upright`), PR 22 (`piston-loads`), PR 23 (`customer-report`). Each sits on the one before, so let GitHub point the next one at `main` after every merge, or change its base by hand. PR 10 stays a draft.
