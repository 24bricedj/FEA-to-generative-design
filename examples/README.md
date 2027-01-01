# Writing a problem file

A problem file describes one job: the space the part may use, where it is held, the loads, the
material and the goal. These are in this folder:

| File | What it is |
|---|---|
| `engine_mount.yaml` | an engine mount from a STEP file: the lightest part that stays below 300 MPa in three load cases |
| `upright.yaml` | a suspension upright from a STEP file: lightest part with a stress limit and a displacement limit |
| `gt3_upright.yaml` | a race car front upright from a STEP file, with five load cases. Its loads come from Dexter's hand derivation, but many inputs are estimates: not for use |
| `gt3_upright_grip18.yaml` | the same upright for tires with a grip of 1.8 (an estimate) and with a shot-peened surface, six load cases: not for use |
| `ge_bracket.yaml` | the GE bracket of Phases 8 to 10. Its geometry is licensed and not in this repository |
| `heat_bracket.yaml`, `heat_bracket_cold.yaml` | a small bracket with a warm bearing, designed for its force and its heat together, and for the force alone. Every number in it is an assumption |
| `heated_plate.yaml` | a plate with 25 hot pins and one cold bolt: heat alone, no force |
| `piston_pressure.yaml`, `piston_heat.yaml` | a first concept of a piston, without and with its heat. Its loads are partly assumptions: [docs/PISTON.md](../docs/PISTON.md) |
| `ge_bracket_side5.yaml`, `ge_bracket_tilt5.yaml` | the same bracket for pulls that are not quite straight: with a side force of 5% of each pull along the pin, and with each pull tilted by 5°. The bolts hold only the walls of their holes, as on GE's winner |

`ge_winner.py` turns the winner of GE's challenge into a problem for `caldera verify`, from data that is not here either.
The `make_*.py` scripts draw the design spaces of the engine mount, of both uprights, of the piston and of the parts with heat.

```bash
caldera check   examples/engine_mount.yaml     # is everything there, and possible at all? (seconds)
caldera preview examples/engine_mount.yaml     # a coarse design, not verified
caldera run     examples/engine_mount.yaml     # results/engine_mount/ with report.html, part.stl, part.vtu, summary.json
```

Always start with `check`. It lists the regions it found with their size and position, one for every hole, so a load on
the wrong one shows up before an hour of computing. For each load case it says what the loads add up to: compare that with your own
free-body diagram. (For the braking case of the upright it is the force of the road on the tyre: 2200 N to the rear and 1500 N up.) A run that was interrupted goes on where it stopped when
the same command is given again.

## Using your own part

1. In CAD, model the **design space**, not the part: everything the part may occupy, with its holes and
   interfaces already in it, and with room for tools and neighbours cut out. Round the inside corners near
   the loads, also at the bottom of blind holes: at a sharp one the calculated stress has no limit.
2. Export it as STEP. One solid is best. Several solids that touch are joined. In SolidWorks choose AP214, which keeps the colors of
   faces (AP203 does not). Then a surface can be painted in CAD and selected here by its color.
3. Copy `engine_mount.yaml`, change `geometry.file`, and describe the regions, loads and supports.
4. Run `check` until it finds nothing to complain about, then `preview`, then `run`.

If material stays at a sharp inside corner of the drawing and the stress there decides the result, `run` stops after that round, because no design can win
against such a corner. It names every edge to round, with its two ends, its length and the smallest radius that the mesh can follow. Round those edges in CAD and start again.

## Using a design that exists already

```bash
caldera run    problem.yaml --design rho.npy    # a density: make its part, verify it, strengthen it where it is too hot
caldera verify part.stl problem.yaml            # a finished part: only judge it
caldera fill part.stl problem.yaml              # before printing: fill its flat pits. Only adds material, then verify it again
```

`rho.npy` holds one number from 0 to 1 per element of the mesh in the problem file, before filter and projection, as the scripts of Phases 7 to
10 store it (`*_rho.npy`). `filter_radius` must be the one it was made with. Nothing is optimized. If the part misses its stress limit, its layout
stays, and only the places that are too hot get more material.

## Units

Bare numbers are mm, N, MPa and N mm. Any number may carry its own unit: `8000 lbf`, `598 N*m`, `102 ksi`,
`0.05 in`. The `units` block changes what bare numbers mean:

```yaml
units: {length: in, force: lbf, stress: ksi, mass: lb, density: lb/in^3}
```

STEP and IGES files know their own unit, so a part drawn in inches has the right size either way. STL files and meshes do not. Their
numbers are read in the length unit of this block. A BREP file is always read in mm. `check` lists the regions with their position in mm.

## The blocks

`geometry`, `material`, `regions`, `supports`, `load_cases` and `objective` are required.

### geometry

```yaml
geometry:
  file: part.step              # STEP, IGES, BREP; STL, PLY, OBJ; or a tet mesh (.msh, .vtk, .vtu, .inp ...)
  mesh_size: 2.5               # element size. Not needed when the file is a tet mesh
  refine:                      # optional: smaller elements around a region
    - {region: hub, size: 1.5, distance: 4, until: 10}      # that size up to 4 mm away, mesh_size from 10 mm on
```

A third of the thinnest member you expect is a good `mesh_size`. Half the size takes about ten times as long.
Paths are relative to the problem file.

### material

`Ti-6Al-4V`, `6061-T6` and `7075-T6` are built in. Every value has a source in [materials/](../materials/README.md), and the yield stress is a minimum, not a typical value. For anything else:

```yaml
material: {name: AlSi10Mg, E: 70 GPa, nu: 0.33, density: 2.67 g/cm^3, yield: 230 MPa}
```

A problem with [heat](#heat) also needs `conductivity` and `expansion`, in the form `conductivity: 120 W/(m K)` and `expansion: 21 um/(m K)`. The built-in
materials have both.

### regions

Named patches of the surface. Everything else refers to them by name.

```yaml
regions:
  bolts: {cylinder: {axis: z, radius: 5}}                                  # every hole of that radius along z
  pin:   {cylinder: {axis: x, radius: 8, centers: [[0, 40]]}}              # only the one at y = 0, z = 40
  slot:  {cylinder: {axis: [1, 1, 0], radius: 4, range: [0, 20]}}          # only a stretch along the axis
  socket: {sphere: {center: [0, 0, 50], radius: 6}}
  base:  {plane: {normal: z, offset: 0}}                                   # or point: [x, y, z]
  tip:   {all_of: [{plane: {normal: x, offset: 40}}, {box: [[40, 0, 0], [40, 8, 4]]}]}      # inside all of them
  ends:  [{plane: {normal: x, offset: 0}}, {plane: {normal: x, offset: 40}}]                # any of them
  red:   {color: red}                                                      # faces painted in CAD; also "#ff0000"
  pads:  {group: pads}                                                     # a named group of a mesh
```

Every centre and every entry of a list must match something. If a measure is wrong, `check` stops and lists the holes and shafts that are
there: `Round surfaces along x: radius 5 at [0, -95], radius 5 at [0, 95]`. For an axis along x, y or z, a centre is the other two coordinates.

### supports

```yaml
supports:
  - {region: bolts, fix: xyz}
  - {region: base, fix: z}
  - {region: socket, fix: xy, joint: ball}
```

Together they must stop every rigid motion. `check` names the motion that is left.

Without `joint`, every point of the surface is held, so the surface cannot turn either. That fits a face or a set of holes that is
bolted to something stiff. A ball joint, a rod end or a single pin lets the part turn. For these, `joint: ball` holds only the average
displacement of the surface, and spreads the force evenly over it. This matters: a joint that is held rigidly by mistake resists turning
in the calculation but not in the car, and the design then relies on it. On the finished upright, rigid joints read a peak stress of 108 instead of
114 MPa and moved the hub up to 35% less. One region is one joint, so give the two ears of a clevis one common region. The report lists
the force in every ball joint.

### load_cases

Each case is computed on its own, and the part has to survive every one of them. The loads inside one case act together.

```yaml
load_cases:
  lift:
    - {region: pin, force: [0, 0, 30 kN], spread: bearing}
  twist:
    - {region: pin, moment: [0, 0, 565 N*m]}
    - {region: base, pressure: 2}                                          # pushes into the surface
```

A force may also be `{size: 9500 lbf, direction: [0, -0.669, 0.743]}`. `spread` says how a force reaches the surface:

- `area` (default): evenly over the area, as from a bonded or clamped piece
- `bearing`: like a round pin that pushes against one half of a hole. The force must be perpendicular to the axis
- `equal`: the same for every node, as OptiStruct's RBE3 does. It depends on the mesh and is meant for comparisons

A moment is taken about the centre of the region. A force that acts somewhere else needs the moment that goes with it.

### objective and constraints

`objective: mass` finds the lightest part that meets the limits. `objective: compliance` finds the stiffest one
within a given mass. Limits can be combined freely:

```yaml
objective: mass
constraints:
  max_stress: 300                        # von Mises, anywhere outside the zones left out below
  margin: 5%                             # the design stays this far below every stress limit, the finished part is judged by the full limits
  max_displacement:
    - {region: hub, limit: 0.15, case: cornering, direction: y}       # case and direction are optional
  max_compliance: {lift: 5000}           # N mm, per load case or one number for all
  max_mass: 120 g                        # also max_volume, or volume_fraction: 0.3
  max_overhang: 10 cm^2                  # undersides that a printer has to support, see manufacturing
manufacturing: {build_direction: z}      # max_overhang needs it
```

A displacement limit applies to the mean displacement of the region.

Without a `margin` a part ends right at its stress limit, where a difference of 1% between two meshes decides if it
passes. 5% is a good choice for a part that will be made.

### keep and void

```yaml
keep:                                    # stays solid
  - {around: bolts, thickness: 4}
  - {box: [[0, 0, 0], [10, 20, 5]]}      # box, sphere, cylinder, all_of, or the group of a mesh
void:                                    # stays empty: room for a tool, a cable, a neighbour
  - {cylinder: {axis: z, radius: 9, centers: [[10, 10]], range: [5, 30]}}
```

Every loaded region gets a solid layer even without `keep`, and so does every support when there is a stress limit.
Shapes in `void` are cut out of a CAD file exactly. In a mesh whole elements are removed, which leaves a rough surface,
so cut them out in CAD where you can.

### stress

```yaml
stress:
  exclude: 4                             # not read closer than this to supports and loads. Default: 2 elements
  joints:                                # a lower limit near some region
    - {region: bolts, within: 10, max_stress: 200}
```

Next to a rigid support or a load the computed stress has no limit: the finer the mesh, the higher the number. That zone
is left out and kept solid. Check those joints by hand. In a part with heat the stress is also read on surfaces that carry nothing
but `pressure`, because a pressure has no such edge. The optimizer does not steer the stress right there, only the check reads it.

### manufacturing

```yaml
manufacturing: {min_wall: 1.5, min_gap: 3}
```

Walls and rods below `min_wall` are thickened, holes and gaps below `min_gap` are closed. Without `min_gap` it is twice
`min_wall`. Thin walls also get a reserve of 15% of `part_mesh_size` or a little more, for what the triangles of the finished part cut off. So make a solid layer of `keep` thicker than
`min_wall` by that much, or the part gets heavier than its design: a plate with rings of exactly `min_wall` around 25 holes did, by 25%.

The report says how much of the surface is an underside flatter than 45 degrees, which a printer has to support, and
which build direction has the least of it. To choose the direction yourself, add `build_direction: z` (or `-x`, or
`[0, 1, 1]`). With `constraints: {max_overhang: 10 cm^2}` the optimizer keeps that area below a limit, for some extra
weight. (The engine mount, printed along y, has 29 cm^2 of them. A limit of 15 cm^2 made it 16% heavier and took three rounds.)
The solid zones count too, so a limit near zero may not be possible. Only the slope of a surface is limited. A
tip that points down is steep enough, but it starts in mid-air and still needs a support, so the report counts those.

`min_gap` also rounds inside corners: their radius is at least half of it, everywhere. A larger one lowers stress peaks for almost no
weight. On the engine mount, 6 mm instead of 3 lowered the peak of the first round by 5% and added 0.1 g. On the upright, 8 instead of 5
lowered it by 7% for 1% more weight. (Where a finished part is still too hot, it gets a larger radius by itself, and only there.)

### heat

```yaml
heat:
  reference: 20                          # at this temperature the part has no thermal stress. 20 °C is the default
  surfaces:                              # every other surface is insulated
    - {region: bolts, temperature: 20}                       # held at a temperature by something large
    - {region: pin, flux: 5 W/cm^2}                          # heat that goes in, per area. Negative: it goes out
    - {region: tip, convection: 50 W/(m^2 K), fluid: 25}     # air or a liquid flows past
load_cases:                              # with a heat block, each one says whether the part is hot or cold in it
  running: {state: hot, loads: [{region: pin, force: [0, 0, 30 kN]}]}
  start:   {state: cold, loads: [{region: pin, force: [0, 0, 30 kN]}]}
  idle:    {state: hot}                  # the heat alone
constraints: {max_temperature: 150, max_stress: 300}         # °C, anywhere in the part
```

There is one temperature field, the one that the part has once nothing changes any more. A hot load case has it, with the stress that comes from it. A cold one has
the loads alone. Often the cold one is the worse of the two, so think about both. `max_temperature` holds everywhere and has no load case, because forces do not warm a part.

Every surface of this block gets a solid layer. One that a fluid touches must have it. For the others `keep` can say thickness 0: the optimizer then chooses how much of
a cooled surface it uses. Under a flux only `preview` accepts that. The heat of the empty places still counts there, as in the plate of the textbooks that makes heat everywhere, but a finished part
takes up heat only where it has a surface. Empty elements conduct a millionth of what the material does (`settings: {void_conductivity: 1e-6}`).

**`run` checks a part with heat, but does not verify it.** The verifier does not know heat. So the finished part is solved twice: on its own mesh and on one with elements of
half the size, with a temperature that changes inside every element. What is compared with a limit is the second reading plus all of its change from the first one. That is enough
if every finer mesh at least halves the error, and two meshes cannot show that it does. Where a surface with a given temperature ends on a flat face or in a hollow, it is known that they do not:
there the change counts 2.4 or 3.8 times, and near a corner, like that of a square pad, the stress counts 4.4 times or more. A note says so. An edge of 90 degrees, like the end of a bolt hole, costs nothing.
Where two surfaces with different temperatures meet, the temperature jumps, and the stress beside that edge has no bound. Leave a gap between them. Where the stress keeps rising in a sharp inside corner, there is no bound and the limit counts as
missed. The log, the report and `summary.json` (`"verified": false`) all say "checked, not verified". The second mesh has 8 times as many elements and needs most of the memory;
a larger `part_mesh_size` makes both coarser. `verify` refuses a file with this block.

`caldera check` calculates the temperatures of the completely solid design space, the heat through each of these surfaces, and the highest von Mises stress of the heat alone and
together with each hot load case.

Temperatures may be in °C, K or °F. Bare numbers are °C, W/(m K), W/(m^2 K), W/m^2 and 1/K, whatever the `units` block says.

A support holds its surface rigidly, so that surface cannot grow with the heat either. If what the part is bolted to gets warm as well, or gives way, the real
stress is lower. And a part that is pressed the same from all sides has no von Mises stress at all, however hot it gets.

### settings

Rarely needed.

| Key | Default | Meaning |
|---|---|---|
| `filter_radius` | about 3 elements | size of the smallest feature the optimizer draws, in mm |
| `max_iterations` | 200 | per round |
| `move` | 0.1 | largest change of the density in one iteration |
| `tolerance` | 0.01 | stop when no density changes more than this and the objective stands still |
| `beta_max` | 8 | how sharply solid and empty are told apart |
| `penalty`, `relaxation`, `p_norm` | 3, 0.5, 8 | constants of the density and stress model |
| `solver` | auto | `direct` or `multigrid` |
| `part_mesh_size` | half of `mesh_size` | length of the finished part's elements in mm. A larger one saves memory: halving it takes 8 times as much. `check` says when it is too small for the computer. At most twice `min_wall`, or `mesh_size` if that is more |

## What comes out

| File | Content |
|---|---|
| `report.html` | the part, whether every limit is met, how sure the stress is, and what was not checked |
| `part.stl` | the finished part: closed, with exact interfaces |
| `part.vtu` | its stress and displacement in every load case, for ParaView |
| `summary.json` | all numbers, for other programs |
| `log.txt` | what happened, with times |
| `work/` | saved steps, so that an interrupted run can go on. May be deleted |

The command ends with exit code 0 if every limit and printing check is met, 1 if not, and 2 if the problem could not
be solved, together with the reason. For a part with heat, 0 means checked on two meshes and not verified.
