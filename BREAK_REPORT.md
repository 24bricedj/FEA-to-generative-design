# Break report

25 December 2026, branch `break-testing`. Everything here is a linear calculation; nothing has been printed or loaded. No physics was added, and the verifier and the final parts are unchanged.

## What was tested

| | Result |
|---|---|
| **1. Tests on GitHub** | The fast tests run on every push and **pass on Windows and Linux**. One test had failed on Linux because of a real flaw in the verifier; see below |
| **2. Robustness** ([details](break-testing/ROBUSTNESS.md)) | Our 284.5 g bracket **misses its limit of 706 MPa** when loads tilt by 5° (at most 837) or 10° (1,109), and just misses with 10% more load (709). It passes with walls 0.1 mm thinner (659). The winner is above the limit already as planned (1,203) and reaches 1,318, 1,965, 1,323 and 1,276 |
| **3. Print test** ([pack](break-testing/PRINT_TEST.md)) | Ready. Prediction, saved before any test: first crack at 2.1 to 7.0 kN for ours and 1.3 to 4.4 kN for the winner; ours about 1.6 times as stiff and as strong. Both fit a Form 4 at full size |
| **4. Two blind parts** ([details](break-testing/blind/BLIND.md)) | **Both failed**, at sharp inside corners that I had drawn. With its corners rounded, the crank passes at 77.5 g instead of 152.7 g |
| **5. Ten SimJEB designs** ([details](break-testing/SIMJEB.md)) | Movements agree (ours 1.10 times theirs), peak stresses do not (about 2 times theirs over the same area). One of ten meets our limits, at 1,150 g |

## What failed

- **Our bracket has no strength to spare sideways.** 5° of tilt is a side force of only 9% of the load, and the stress grows by 30%. No load case has a side force, so the optimizer left none for it.
- **The README says that both GE brackets have the same supports. They do not.** Ours is held at the hole walls and a ring around them, the winner at the walls only. Held like the winner, ours has at most
  691 of 706 MPa, but **626 of 600 at a bolt, a miss by 4%**. The comparison still stands: 17% lighter, a little over half the stress, stiffer in all four cases.
- **The verifier can miss a very small hot place**, and it called a slit "settled" ([evidence](break-testing/VERIFIER_FLAWS.md)). In the first case 9 of 23 meshes with one starting place, none of 21 with three, which all real runs use.
- **The program does not give up at a corner that it cannot win.** It added 66 g to the crank instead of saying "round this corner", although its own check had found it.

## What you need to decide

1. **How far may the loads tilt?** I suggest a side load as a fifth load case, or 5° of tilt. The bracket would then have to be designed again and will get heavier. Until then I would call it "for GE's four load cases only".
2. **What to write about the bolts.** I suggest correcting the README sentence and showing the 626 MPa beside the 523. Which support is right depends on real washers.
3. **Is 5% of margin enough?** 10% more load already uses up what is left.
4. **May the verifier be changed after this?** First the slit (flaw 2), then a wider search (flaw 1). All final numbers must then be calculated again.
5. **Should `run` stop at once when the drawing has sharp inside corners in the way?** I suggest yes.
6. **Do you want to print?** Read the part about clamping first: with loose feet the prediction turns around.

## Three things to learn from it

1. **An optimizer removes everything that you did not ask for.** The strength against a load that is not in the list is gone. The list of loads matters more than the last 5 grams.
2. **At a sharp inside corner there is no stress to find.** Each finer mesh reads more, forever. Look at whether a number settles before you look at the number, and round corners in the drawing.
3. **"The same check" must include how the part is held.** Changing only the bolt support moved the stress there by 20%. Compare supports, loads and the places left out before comparing results.
