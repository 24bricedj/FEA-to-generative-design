# A first piston

Our own simple aluminium piston for a bore of 86 mm, with a fixed ring-shaped oil gallery under the crown. It is a concept: a first look at what CALDERA can say about a hot part and what it cannot.
**Every number here is calculated, not tested, and the piston is not for use.** Dexter approved the loads on 27 December 2026 for this study only.

## The three load cases (31 December): firing, pull, side force

Dexter derived the two missing loads by hand (`loads.piston_loads`, LEARNING.md, section 35). They are calculated here for a check. **No new piston was designed. Calculated, not tested.**

**What fails first**

- **The 505.5 g piston goes past its yield stress without the oil on its inside:** 103% in firing with the forces alone, 102% with the stress of the heat (one mesh). This was known for the gas alone (105 and 102% here). The inertia helps by 2% at most and does not save it.
- **With that oil it stays below:** at most 72% of the yield stress in the three load cases.
- **The pin bores are still no result.** They read up to 94 MPa on the solid piston and up to 114 MPa on the 505.5 g one, and rise with every finer mesh. A real answer needs contact.
- **The mass of the pin (150 g) and that of the piston (506 g) in the formula are estimates**, and so are the crank (45 mm), the rod (140 mm) and the place where the cylinder pushes: the skirt within 45° of the thrust side and 16 mm of the pin.

| Load case | Gas | Acceleration | What the bosses get from the pin | Skirt |
|---|---|---|---|---|
| Firing at the top | 150 bar, 87.1 kN | 12,057 m/s² downwards | gas minus the piston's own inertia: 81.0 kN for 506 g (the rod carries 79.2 kN) | – |
| Pull at the top | none | the same | **6.1 kN** for 506 g, on the other side of the bore (the rod carries 7.9 kN with the pin) | – |
| Side force at 15° | 120 bar, 69.7 kN | 11,353 m/s² downwards | 64.0 kN for 506 g, and 5.2 kN sideways | **5.20 kN** |
| *For comparison: the gas alone* | 150 bar | none | 87.1 kN | – |

The solid piston weighs 750 g, so its own inertia is larger: 9.0 kN in the pull. The code takes the mass of the part that it calculates, so the forces balance and the supports carry at most 24 N on the finest mesh of the solid piston.

**The solid piston with the gallery**, finest mesh (2 mm), in brackets 4, 3 and 2 mm. "Hot" has the stress of the heat in it. "Forces alone on the hot piston" leaves it out, but the metal is as weak as at its temperature.

| Share of the yield stress | Cold, at 20 °C | Forces alone on the hot piston | Hot, with the oil inside | Hot, without it |
|---|---|---|---|---|
| **Firing at the top** | 64 MPa, 31% (32, 28, 31) | 47%, without the oil **53%** (54, 48, 53) | 55 MPa at 207 °C, 40% (41, 37, 40) | 70 MPa at 196 °C, 47% (44, 43, 47) |
| Pull at the top | 14 MPa, 7% (7, 7, 7) | 7% | 27 MPa at 195 °C, 18% (16, 17, 18) | 44 MPa at 219 °C, 35% (31, 34, 35) |
| Side force at 15° | 52 MPa, 25% (26, 22, 25) | 38%, without the oil 43% | 43 MPa at 207 °C, 31% (33, 30, 31) | 57 MPa at 204 °C, 41% (38, 40, 41) |
| *The gas alone* | 68 MPa, 32% (34, 29, 32) | 49%, without the oil 56% | 59 MPa at 207 °C, 43% (44, 39, 43) | 74 MPa at 196 °C, 49% (47, 45, 49) |

**The 505.5 g piston**, one mesh only (1.4 mm, 615,000 quadratic tets), up to 239 °C with the oil inside and 288 °C without it. It was designed for the gas alone, without heat.

| Share of the yield stress | Cold, at 20 °C | Forces alone on the hot piston | Hot, with the oil inside | Hot, without it |
|---|---|---|---|---|
| **Firing at the top** | 86 MPa, 41% | 66%, without the oil **103%** (67 MPa at 288 °C) | **146 MPa at 126 °C, 72%** | **78 MPa at 271 °C, 102%** |
| Pull at the top | 24 MPa, 11% | 12%, without the oil 13% | 73 MPa at 131 °C, 36% | 58 MPa at 280 °C, 82% |
| Side force at 15° | 82 MPa, 39% | 53%, without the oil 83% | 136 MPa at 126 °C, 67% | 67 MPa at 273 °C, 89% |
| *The gas alone* | 89 MPa, 42% | 68%, without the oil 105% | 148 MPa at 126 °C, 73% | 78 MPa at 271 °C, 102% |

For the gas alone the page below says 149 MPa and 106%, from the same mesh. There the pin pushes with a rounded 87.1 kN and the supports carry the small rest. Here it pushes with exactly the force of the gas on the meshed crown.

The place named is the one with the largest share, and not always the one with the most MPa: without the oil the highest stress in firing is 115 MPa at a cooler place. The supports carry at most 270 N, 0.3% of the gas force and 4% of the pull.

**Which case decides: firing, for both pistons, with the oil and without it.** The acceleration makes it milder, because a part of the gas force only moves the piston and never reaches the pin: 64 instead of 68 MPa in the solid piston and 86 instead of 89 MPa in the other one. So the gas alone is the safe way to calculate it, and it is also what happens when the engine turns slowly.
The pull alone is small: a piston carries its own mass easily. Most of the stress in it comes from the heat (14 MPa cold and 27 to 44 MPa hot in the solid piston, 24 and 58 to 73 MPa in the other one). But it turns the load on the pin bores around with every turn of the crank, and that matters for fatigue, which is not calculated.

`python break-testing/piston_study.py loads` (5 minutes) and `loads finished` (12 minutes, 12 GB) repeat this. A load case takes an `acceleration: [x, y, z]` in m/s² now, for the check of a part with heat only.

### What the optimizer still needs for a new piston

1. **The gradient of the acceleration load, by hand first.** The load of an element grows with its density. The new term is in LEARNING.md, section 36, questions 5 and 6. Until then `caldera run` refuses such a load case.
2. **The pin force that follows the mass.** In the pull it is mass times acceleration, so it changes with the design too. Holding the piston at the pin instead avoids that, but then the pin may only push and not pull. That is contact.
3. **A rule for empty elements under acceleration.** Where the density is nearly zero, the load falls more slowly than the stiffness. Such elements can fly away in the calculation.
4. **The stress limit that falls with the temperature**, and its gradient. One limit of 96 MPa belongs to 200 °C.
5. **Heat on the surfaces that the design makes**, or the decision to design without the oil inside and check both ways.
6. **Your yes to these loads for a design**, with the masses, the crank and the rod of a real engine.
7. Not needed to start, but needed before anybody believes the result: contact at the pin, fatigue, and the other moments of the cycle (the highest side force does not have to be at 15°).

## What does not work yet

- **The stresses have not settled.** On meshes of 4, 3 and 2 mm the highest one is 72, 63, 69 MPa with the gallery and 48, 53, 59 MPa without it (pressure only). They have no upper bound: the verifier does not know heat.
- **The stress at the pin bores is no result:** 83, 88, 98 MPa, rising. That is 49% of the yield stress there, and no share in this document counts it. The pin is only a load on the upper half of its bores here. A real answer needs contact.
- **The gallery makes this piston cooler, not stronger.** With pressure and heat together, both use about the same share of their yield stress (43% and 42%). With the pressure alone it is worse off: 50% against 40%.
- **The designed piston is not there yet.** `caldera run` with the pressure alone, and what the heat does to that part, are the last two jobs of the queue (`results/piston/`, `results/piston_study/finished.json`).
  Its report will say that not every check passes, even if every limit is met: the gallery is drawn without the holes for its oil, so it counts as a closed cavity. A coarse trial showed that.

## The solid piston, with and without the gallery

Finest mesh (2 mm). In brackets: the meshes of 4, 3 and 2 mm. Stress is the highest von Mises stress outside a zone of 3 mm around the loads and supports.

| | With gallery | Without gallery |
|---|---|---|
| Mass (still a solid block) | 750 g | 783 g |
| Temperature | 119 to 240 °C | 124 to 262 °C |
| Hottest point of the pin bores | 182 °C | 204 °C |
| Heat that comes in through the crown | 2,048 W, 620 W of it leave through the gallery | 1,959 W |
| Stress, pressure only | 69 MPa (72, 63, 69) | 59 MPa (48, 53, 59) |
| Stress, heat only | 25 MPa (23, 24, 25) | 31 MPa (30, 30, 31) |
| Stress, both | 65 MPa (64, 57, 65) | 61 MPa (54, 55, 61) |
| Pressure only, as a share of the yield stress at the temperature of that place | 50% (52, 45, 50) | 40% (33, 35, 40) |
| Both, as a share of the yield stress at the temperature of that place | 43% (45, 40, 43) | 42% (36, 37, 42) |
| Growth in diameter, crown / skirt | 0.43 / 0.24 mm | 0.47 / 0.27 mm |

- The gallery takes 30% of the heat and lowers the crown and the pin bores by 22 °C each. But the pressure stress is highest at its inner side.
- Whether the heat raises or lowers the highest stress cannot be said: the change (69 to 65 and 59 to 61 MPa) is smaller than what the mesh still changes.
- The gas only presses when the engine runs. So the pressure alone is held against the yield stress of the hot piston too. Until the review of 27 December the script took the yield stress at 20 °C here and printed 33% and 28%.
- The source has 282 °C at the edge of its bowl. Ours has no bowl, is a solid block, and is cooled on its whole underside, so it stays cooler.

`python break-testing/piston_study.py solid` repeats this in two minutes. Temperatures come from linear tets (H1), stresses from quadratic tets with a temperature that changes inside every tet.

## Without the oil on the inside (30 December)

Convection has no density in the gradient, so every surface that a fluid touches stays solid. If the opening for the rod and the underside (`inside`) get no convection, the design may change them.
The solid piston with the gallery was calculated again that way, on the same meshes. **Nothing was designed. Calculated, not tested.**

**What does not hold**

- **For the stress the simplification is not on the safe side everywhere.** The highest reading goes up on all three meshes, but about 36% of the places read lower without the oil, by up to 7 MPa, and places among the highest by up to 5 MPa (above the gallery, 33 to 28 MPa).
- **The 505.5 g piston goes past its yield stress without the oil:** 106% with the pressure alone and 102% with pressure and heat, where it has 73% at most with the oil. In MPa it is the other way round. See "The 505.5 g piston, with and without the oil".
- **The stresses have not settled,** as before: the pressure alone gives 72, 63, 69 MPa.

| Finest mesh (2 mm), in brackets 4, 3 and 2 mm | With oil inside | Without |
|---|---|---|
| Highest temperature, in the middle of the crown | 240 °C (240, 240, 240) | 257 °C (256, 257, 257) |
| Wall where the rings would sit, up to | 214 °C | 227 °C |
| Pin bores, up to | 182 °C | 202 °C |
| Opening and underside, up to | 199 °C | 225 °C |
| Heat through the gallery | 620 W | 739 W |
| Stress, pressure only | 69 MPa | the same, forces do not depend on the heat |
| Stress, heat only | 25 MPa (23, 24, 25) | 41 MPa (36, 40, 41) |
| Stress, both | 65 MPa (64, 57, 65) | 74 MPa (66, 66, 74) |
| Pressure only, as a share of the yield stress at the temperature of that place | 50% (52, 45, 50) | 57% (59, 52, 57) |
| Both, as a share of the yield stress at the temperature of that place | 43% (45, 40, 43) | 49% (49, 45, 49) |

**Is it on the safe side?**

- **Temperature: yes, everywhere.** Every place gets warmer, by 12 to 26 °C in the solid piston and by 18 to 53 °C in the 505.5 g one. That is no accident: for one and the same shape it can be proven, as long as the cooled surface is warmer than its oil (LEARNING.md, section 32).
- **Stress: only the highest reading of the solid piston, not in general.** So the design may leave the oil out, but its finished part has to be calculated both ways, with the oil and without, and the worse one counts.

### How much room a temperature limit leaves

| Limit | Solid, 257 °C | The 505.5 g piston, 288 °C (239 °C with the oil) |
|---|---|---|
| 250 °C | **none, 7 °C over** | **none, 38 °C over** |
| 300 °C | 43 °C | 12 °C |
| 350 °C | 93 °C | 62 °C |

The 505.5 g piston was designed for the pressure alone. A design that knows the heat can do better, so its column shows what lighter costs and is no lower bound. `margin` only counts for stress, so a temperature limit has no reserve unless it is chosen lower.

**A temperature limit alone does not protect the crown.** Without the oil, the pressure alone brings the crown surface of the 505.5 g piston to **106% of the yield stress** at its temperature there (68% with the oil), although it is below 300 °C.
When this was calculated no check saw that: the crown is a loaded surface, and stress was not judged within 3 mm of one. The heat check reads it now, see "The crown, read again". Where stress is judged it is 73% (51% with the oil). A stress limit that falls with the temperature matters more here than the exact temperature limit.

`python break-testing/piston_study.py dry` repeats all of this in about two minutes (`results/piston_study/dry_inside.json`, on this computer only).

### The crown, read again

Since 30 December the heat check reads the stress also on surfaces that carry nothing but pressure (`caldera/heat_check.py`, not the verifier). The solid piston with the gallery on two meshes, the finest reading plus the last step, **checked and not verified**:

| At most, as a share of the yield stress at the temperature of that place (meshes of 3 and 1.5 mm, in brackets 4 and 2 mm) | With oil inside | Without |
|---|---|---|
| Crown surface, pressure only | 26.2 of 101 MPa at 240 °C: **26%** (26%) | 26.2 of 86 MPa at 257 °C: **31%** (31%) |
| Crown surface, pressure and heat | 25.6 of 101 MPa: **25%** (25%) | 25.2 of 89 MPa at 251 °C: **28%** (28%) |
| Everywhere the stress is read, pressure only | 78 of 143 MPa at 203 °C: 55% (55%) | 75 of 121 MPa at 222 °C: 62% (62%) |
| Everywhere the stress is read, pressure and heat | 68 of 143 MPa: 48% (48%) | 61 of 121 MPa: 51% (51%) |

- **The crown of the solid piston is far from yielding.** What is close to its yield stress is the thin crown of the 505.5 g piston.
- The gas alone already gives 15 MPa of pressure on that surface. Where the pressure ends, at the lower edge of the top land, the stress does not rise, so nothing is left out there.
- The limit of 96 MPa belongs to 200 °C. The check compares with that one number and not with the yield stress at the temperature of the place, so the shares above come from the study script and not from `caldera run`.

`python break-testing/piston_study.py crown 4` repeats it (3 minutes, 3 GB).

### The limit: 300 °C (decided by Dexter on 30 December, for the whole piston, as a concept)

**A lower limit for the ring grooves is wanted later.** The tool has only one limit for the whole part. These were the options:

**No source was found that gives a highest temperature for exactly AlSi12Cu3MgNi.** What there is:

| Option | Why | Source | Room |
|---|---|---|---|
| **A: 250 °C** | The last temperature with a yield *and* a fatigue strength in the table for AlSi12CuMgNi, cast: 80 to 110 and 50 to 70 MPa. The hardness after 200 hours is down to 35 to 45, from 90 to 125 at 20 °C | [2], page 6 | none |
| **B: 300 °C** | The last temperature with a yield stress in that table: 50 to 80 MPa. No fatigue strength is given for it. A piston maker says the strength of aluminium "drastically reduces beyond 300°C" | [2], page 6; [3] | small |
| **C: 350 °C** | What real pistons see: 350 to 400 °C at the bowl rim of direct injection diesels. That is what happens, not what is allowed. The yield stress is 25 MPa at 350 °C ([1], table 2), and our crown carries a pressure of 15 MPa | [4]; [1] | large |

- **B, 300 °C, was recommended and chosen**: the highest value that still has a measured strength behind it. A cannot be met without the oil, and C allows a crown with almost no strength left. B goes with a stress limit for the hot crown: 50 MPa divided by 1.5 is 33 MPa, not 96.
- **The ring grooves need a lower limit of their own**, because the oil turns to coke there: 210 °C on a test rig, about 220 °C (Butler 1964) and 260 °C (Kim 1998), the last two as quoted in [5]. Typical in cars are 200 to 280 °C [4].
  Our ring wall reaches 227 °C without the oil, and 242 °C in the 505.5 g piston. `max_temperature` holds for the whole part, so the tool cannot say this yet.
- **Not used,** because only a search extract could be read and not the document: 370 °C as a limit for the crown of pistons with much silicon (Journal of KONES 17(4), 2010), 420 °C from a research project with other alloys (FAU University Press),
  and 320 °C at the bowl rim, 250 °C in the top groove, 200 °C at the pin (a master's thesis, Bergen 2018).

[2] European Aluminium Association, *Applications, Power train, Pistons*, version 2011 ([PDF](https://european-aluminium.eu/wp-content/uploads/2022/11/aam-applications-power-train-1-pistons.pdf)), its table after F. Rösch.
[3] MAHLE, [*The Material of Tomorrow's Reality*](https://workshop-heroes.mahle.com/en/article/consequences-for-the-pistons). The same page: above about 350 °C the cooling oil can crack.
[4] H. Jääskeläinen, [*Piston Cooling*](https://dieselnet.com/tech/combustion_piston-cool.php), DieselNet 2017, with values from MAHLE.
[5] [*Determination of the Temperature Limit of the Piston Ring Groove for Marine Engine Pistons*](https://www.mdpi.com/2075-4442/14/12/451), Lubricants 14(12), 451.

### The 505.5 g piston, with and without the oil

This piston was designed for the pressure alone. On 30 December its stress was calculated twice, with the oil on its inside and without. **One mesh only (615,292 quadratic tets of about 1.4 mm), so nothing says how far these numbers would still move. They are calculated and not bounds.**

**What fails**

- **Without the oil it goes past the yield stress** at the temperature of the place: 106% at the crown with the pressure alone, and 102% on the underside of the crown with pressure and heat.
- **With the oil it goes past the limit of 96 MPa** as soon as the heat is added: 149 MPa. Without the oil it does too: 117 MPa.

| Highest stress where it is read, crown surface included | With oil inside | Without |
|---|---|---|
| Highest temperature | 239 °C | 288 °C |
| Pressure only | 89 MPa, **68%** of the yield stress | 89 MPa, **106%** |
| Heat only | 75 MPa, 37% | 57 MPa, 82% |
| Pressure and heat | **149 MPa**, 73% | 117 MPa, **102%** |
| Pressure and heat, crown surface only | 68 MPa, 67% | 60 MPa, 91% |

The highest MPa and the highest share are at different places: a hot place yields at a lower stress.

**What it means**

- **Neither run covers the other.** Without the oil the metal is hotter and weaker, so the share of the yield stress is higher. With the oil the difference in temperature across the thin walls is larger, so the MPa are higher. At 45% of the places the stress is lower without the oil, by up to 42 MPa.
  So the rule stays: a finished part is calculated both ways, and the worse one counts, in MPa *and* as a share of the yield stress.
- **300 °C is not enough as the only limit.** This part stays 12 °C below it without the oil and yields all the same, on paper. The stress limit has to fall with the temperature, and the tool cannot do that yet.
- **This piston is no candidate for heat.** It needs a new design that knows the heat, and that waits for the list at the top of this page.

`python break-testing/piston_study.py finished-dry` repeats it (4 minutes, 7 GB, `results/piston_study/finished_dry.json`, on this computer only).

## Loads, heat and material

[1] P. Baldissera, C. Delprete, *Finite Element Thermo-Structural Methodology for Investigating Diesel Engine Pistons with Thermal Barrier Coating*, SAE Int. J. Engines 12(1), 2019, doi 10.4271/03-12-01-0006
([open copy](https://iris.polito.it/handle/11583/2722749)): a car's diesel engine at full load and 4300 rpm.

| What | Value | Where from |
|---|---|---|
| Gas pressure on the crown and the top land | 150 bar | [1], page 5 |
| Force of the pin | 87.1 kN | 150 bar times the area of the bore |
| How the pin pushes | like a round pin, on the upper half of both bores | **assumption** |
| Side force from the rod | none here, 5.20 kN in the three load cases at the top | Dexter, 31 December. [1] leaves it out |
| Inertia | none here, 12,057 m/s² in the three load cases at the top | Dexter, 31 December |
| Ring forces | none | [1] leaves them out too |
| Crown | 700 W/(m² K), gas at 741 °C | [1], table 10, zones 1 to 3. That it holds for a flat crown: **assumption** |
| Top land | 500 W/(m² K), 225 °C | [1], table 10, zone 4 |
| Wall where the rings would sit | 400 W/(m² K), 180 °C | [1] has 400 to 500 W/(m² K) and 160 to 200 °C in ring grooves that ours does not have: **assumption** |
| Skirt | 1500 W/(m² K), 110 °C | [1], table 10, zone 16 |
| Pin bores | 1500 W/(m² K), 90 °C | [1] gives this for the inside of the pin: **assumption** |
| Opening for the rod, underside | 1500 W/(m² K), oil at 110 °C | [1], table 10, zones 18 and 19 |
| Gallery | 1500 W/(m² K), oil at 130 °C | [1], table 10, zone 20 |
| Material: AlSi12Cu3MgNi at 200 °C | E 74.9 GPa, Poisson 0.33, 2.7 g/cm³, 157.3 W/(m K), 22.8e-6 per K, yield 145 MPa | [1], tables 1 and 2, straight lines between their rows. One temperature for the whole piston: **assumption** |
| Yield stress for the last row of the results | 211, 201, 90, 25, 20 MPa at 20, 150, 250, 350, 430 °C | [1], table 2 |
| No stress at | 20 °C | **assumption** |
| Limit for the design with pressure only | 96 MPa, the yield stress at 200 °C divided by 1.5 | **assumption** |
| All measures of the piston, the solid layers of 3 to 6 mm | `examples/make_piston.py`, `piston_pressure.yaml` | **assumption** |

**It can grow.** The supports hold six averages, as many as a body has rigid motions, and the loads balance each other to 0.04%. So the supports carry almost nothing and add no stress when the piston gets hot.

## The problem file for a design with heat

The two loads are derived now, but the optimizer cannot use them yet (see the list above). Nothing has been designed with it. It is `examples/piston_heat.yaml` with these blocks in place of its own:

```yaml
load_cases:
  firing:                                 # full load, the piston is warm
    state: hot
    loads: &loads
      - {region: crown, pressure: 15}
      - {region: land, pressure: 15}
      - {region: pin, force: [0, 0, 87.1 kN], spread: bearing}
      # inertia: leaving it out is on the safe side here, see the top
  cold firing:                            # the same loads before the piston is warm. ASSUMPTION
    state: cold
    loads: *loads
  # pull at the top:                      # the optimizer refuses an acceleration until its gradient is derived
  #   state: hot
  #   acceleration: [0, 0, -12057]        # m/s²
  #   loads: [{region: bosses, force: [0, 0, -6.1 kN], spread: bearing}]             # mass times acceleration: it follows the mass of the design
constraints:
  max_stress: 96 MPa                      # ASSUMPTION as before: the yield stress at 200 °C divided by 1.5
  margin: 5%
  max_temperature: 300                    # °C, the whole piston. Dexter's decision for a concept, 30 December 2026. A lower one for the ring grooves is wanted later
```

What is missing before it can be used:

| What | Why | Who |
|---|---|---|
| The gradient of the acceleration load | the load of an element grows with its density | Dexter, by hand (LEARNING.md, section 36) |
| A limit for the temperature | completely solid, the crown reaches 240 °C, and 257 °C without the oil on the inside | **decided: 300 °C.** Later a lower one for the ring grooves, which needs a limit that belongs to a region |
| Heat on the surfaces that the design makes | see below. Leaving out the oil on `inside` is a way around it: safe for the temperature, not proven for the stress | a new term in the gradient, by hand first |
| A stress limit that falls with the temperature | 96 MPa belongs to 200 °C. At 240 °C the yield stress is about 100 MPa, and divided by 1.5 that is 67 MPa | also a new term in the gradient |
| A verifier that knows heat | until then the piston could only be called "checked, not verified" | needs Dexter's yes, `caldera/verify.py` is frozen |

**The third row stops a useful design even with both loads.** Convection has no density in the gradient, so every surface that a fluid touches stays solid. On this piston a fluid touches every surface, the inside and the underside too.
The optimizer could then only make closed cavities between solid walls, and nobody can cast those or empty them.

## What the tool is missing for a piston

1. Heat in the verifier. The optimizer knows it since 29 December, with the gradient that Dexter derived by hand (`caldera/coupled.py`, branch `heat-3`).
2. Properties that change with temperature. The yield stress falls from 211 to 90 MPa between 20 and 250 °C, the tool has one number for all of it.
3. Contact: the pin in its bore, the rings in their grooves, the skirt in the cylinder. The heat makes the crown 0.43 mm wider, so the real shape has to be smaller when it is cold. By how much, the tool cannot say.
4. Inertia in the optimizer (the check knows it), and the other moments of the cycle.
5. Fatigue, from every ignition and from every start and stop. It decides about real pistons. To be derived by hand first.
6. Creep and ageing: aluminium loses strength over hours at these temperatures.
7. A rule for heat on the surfaces that the design itself makes. The study script gives them all to the oil.
8. The flow of the oil. Its heat transfer is given here, not calculated, and the gallery is drawn, not designed.
9. How it is made: a core for the gallery, holes for its oil, forging and machining.
