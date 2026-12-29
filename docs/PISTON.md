# A first piston

Our own simple aluminium piston for a bore of 86 mm, with a fixed ring-shaped oil gallery under the crown. It is a concept: a first look at what CALDERA can say about a hot part and what it cannot.
**Every number here is calculated, not tested, and the piston is not for use.** Dexter approved the loads on 27 December 2026 for this study only.

## Open before anything is designed with heat

Two loads are missing, so the loads below are **not approved for a design with heat**:

1. **Inertia.** The piston is thrown up and down with the crankshaft, and near the end of its way that pulls on the pin bores and the crown. No number here has it. Dexter works it out by hand.
2. **The side force from the connecting rod.** The rod stands at an angle for most of the turn and presses the skirt against the cylinder. No number here has it.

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

## Loads, heat and material

[1] P. Baldissera, C. Delprete, *Finite Element Thermo-Structural Methodology for Investigating Diesel Engine Pistons with Thermal Barrier Coating*, SAE Int. J. Engines 12(1), 2019, doi 10.4271/03-12-01-0006
([open copy](https://iris.polito.it/handle/11583/2722749)): a car's diesel engine at full load and 4300 rpm.

| What | Value | Where from |
|---|---|---|
| Gas pressure on the crown and the top land | 150 bar | [1], page 5 |
| Force of the pin | 87.1 kN | 150 bar times the area of the bore |
| How the pin pushes | like a round pin, on the upper half of both bores | **assumption** |
| Side force from the rod | none | **open**, see above. [1] leaves it out too |
| Inertia | none | **open**, see above |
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

It waits for the two open loads, and nothing has been designed with it. It is `examples/piston_heat.yaml` with these blocks in place of its own:

```yaml
load_cases:
  firing:                                 # full load, the piston is warm
    state: hot
    loads: &loads
      - {region: crown, pressure: 15}
      - {region: land, pressure: 15}
      - {region: pin, force: [0, 0, 87.1 kN], spread: bearing}
      # OPEN: inertia
      # OPEN: the side force from the connecting rod
  cold firing:                            # the same loads before the piston is warm. ASSUMPTION
    state: cold
    loads: *loads
  # OPEN: more load cases, once the two loads above are known
constraints:
  max_stress: 96 MPa                      # ASSUMPTION as before: the yield stress at 200 °C divided by 1.5
  margin: 5%
  # OPEN: max_temperature
```

What is missing before it can be used:

| What | Why | Who |
|---|---|---|
| Inertia, and the side force from the connecting rod | no number here has them | Dexter, by hand |
| The load cases that belong to them | one moment of the cycle cannot show which one decides | follows from those two |
| A limit for the temperature | completely solid, the crown already reaches 240 °C, so a limit near that leaves no room | Dexter's decision, with a source |
| Heat on the surfaces that the design makes | see below | a new term in the gradient, by hand first |
| A stress limit that falls with the temperature | 96 MPa belongs to 200 °C. At 240 °C the yield stress is about 100 MPa, and divided by 1.5 that is 67 MPa | also a new term in the gradient |
| A verifier that knows heat | until then the piston could only be called "checked, not verified" | needs Dexter's yes, `caldera/verify.py` is frozen |

**The fourth row stops a useful design even with both loads.** Convection has no density in the gradient, so every surface that a fluid touches stays solid. On this piston a fluid touches every surface, the inside and the underside too.
The optimizer could then only make closed cavities between solid walls, and nobody can cast those or empty them.

## What the tool is missing for a piston

1. Heat in the verifier. The optimizer knows it since 29 December, with the gradient that Dexter derived by hand (`caldera/coupled.py`, branch `heat-3`).
2. Properties that change with temperature. The yield stress falls from 211 to 90 MPa between 20 and 250 °C, the tool has one number for all of it.
3. Contact: the pin in its bore, the rings in their grooves, the skirt in the cylinder. The heat makes the crown 0.43 mm wider, so the real shape has to be smaller when it is cold. By how much, the tool cannot say.
4. Inertia and the side force from the connecting rod (both open, see the top), and the other moments of the cycle.
5. Fatigue, from every ignition and from every start and stop. It decides about real pistons. To be derived by hand first.
6. Creep and ageing: aluminium loses strength over hours at these temperatures.
7. A rule for heat on the surfaces that the design itself makes. The study script gives them all to the oil.
8. The flow of the oil. Its heat transfer is given here, not calculated, and the gallery is drawn, not designed.
9. How it is made: a core for the gallery, holes for its oil, forging and machining.
