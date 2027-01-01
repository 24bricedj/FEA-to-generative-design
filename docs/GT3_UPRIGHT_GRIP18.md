# The GT3 upright for a tire grip of 1.8

31 December 2026. **Tire grip 1.8 is an estimate. The surface is to be shot peened**, so the limit of 160 MPa stays. Both decided by Dexter. **Calculated, not tested, and not for use.**
The version for grip 1.5 is in [GT3_UPRIGHT.md](GT3_UPRIGHT.md). Drawing, metal, supports, solid layers and limit are the same.

## What failed or is not known

- **The first four rounds missed.** Round 1 had 203.6 MPa, round 2 162.4, round 3 161.9, round 4 167.3. Round 5 passes. All of it was one run, and no solid layer was made thicker by hand.
- **The room to the limit is small:** 156.7 of 160 MPa, 2%. A reading is good to about 3%. The design aimed at 152.
- **Grip 1.8 is a guess.** With more than that, braking goes past the limit first. The other inputs are estimates too: track, height of the center of mass, share of the weight in front, disc radius, downforce, trail, kerb and the 900 N·m of steering.
- **The moments from the offsets of tire and disc are not derived yet.** They are in the loads all the same.
- **Fatigue is not calculated.** In the source, shot-peened Scalmalloy holds 209 MPa for 10 million pulls in one direction. Steering and kerbs turn loads around, and nobody tested that.
- No contact, bolt preload, buckling, vibration or brake heat. No prediction for a print test was made for this version.

## The result

**2642 g, at most 156.7 of 160 MPa**, passed by the frozen verifier. That is 95 g (4%) more than for grip 1.5, for up to 31% more side force. Thinnest wall 1.74 mm, near the steering arm at (−109, −55, −76). The run took 144 minutes.

`caldera fill` found no flat pits, so the file stayed as it was. The verifier judged it a second time with another mesh inside. Both pass:

| Load case | Force on the wheel | At most, first check | At most, second check |
|---|---|---|---|
| **Braking** | 13.4 kN | **156.7 MPa** at (65, 20, −13) | 156.1 MPa |
| Steering, 900 N·m (assumed) | 7.2 kN | 151.5 MPa | 150.1 MPa |
| Cornering, outer wheel | 14.8 kN | 138.3 MPa | 138.7 MPa |
| Cornering and braking together, 70% each | 15.6 kN | 136.8 MPa | 136.3 MPa |
| Kerb, 3 times the static wheel load (assumed) | 8.3 kN | 89.6 MPa | 89.4 MPa |
| Cornering, inner wheel | 0.4 kN | 6.6 MPa | 6.8 MPa |

## The loads

The same formulas as before (`caldera/loads.py`), with grip 1.8 and 5.3 kN of downforce. All of Dexter's check numbers come out: cornering 12,965 and 7,203 N, braking 11,746 and 6,525 N with 24,203 N at the caliper, inner wheel 312 and 174 N. The totals about the origin agree too. A test keeps them that way.

Problem file: `examples/gt3_upright_grip18.yaml`. Results: `results/gt3_grip18/`, `results/print-ready/gt3_upright_grip18/` and, for the website, `results/content/for_website_grip18/`, on this computer only.
