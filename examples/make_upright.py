"""
The design space of a small suspension upright, as a STEP file: the part that joins a wheel to
the car. It is a stand-in, about the size used on a student race car. Replace the STEP file with your own.

    python examples/make_upright.py        -> examples/upright.step

              ears (O=O) upper ball joint: a bolt along x, the rod end sits in the slot
                  |   |
                 /     \\____
                /  ___     o|   caliper: two bolts along y
               /  /   \\     |
         _____/  | hub |    |   hub: the wheel bearing sits in this bore, along y
        | :      \\ ___/     |
        |_:__           ___o|
    steering |         /
    link      \\       /
               |    |
              ears (O=O) lower ball joint

      x: driving direction, y: out toward the wheel, z: up. The hub's centre is at the origin.
"""
from pathlib import Path

import gmsh

DEPTH = 50.0                                                        # along y, in mm
OUTLINE = [(24, 108), (-24, 108), (-34, 50), (-50, 0), (-95, -30), (-95, -64), (-46, -64),
           (-24, -108), (24, -108), (40, -60), (84, -46), (84, 46), (40, 60)]          # x, z
HUB = 32.0                                                          # radius of the bearing's bore
ROUND, SLOT_ROUND = 10.0, 4.0                                       # inside corners: a sharp one would have no stress limit
JOINT, JOINT_HEIGHT, SLOT, SLOT_FROM = 5.0, 95.0, 18.0, 78.0        # bolt radius, height above and below the hub, slot width and start
LINK, LINK_AT = 4.0, (-80.0, 0.0)                                   # bolt radius, x and y
CALIPER, CALIPER_AT = 4.2, ((70.0, -32.0), (70.0, 32.0))            # bolt radius, x and z


def inside(corners):
    """The corners of a polygon where it folds inward."""
    ring = corners[-1:] + corners + corners[:1]
    turn = [(b[0] - a[0])*(c[1] - b[1]) - (b[1] - a[1])*(c[0] - b[0]) for a, b, c in zip(ring, ring[1:], ring[2:])]
    way = sum(a[0]*b[1] - b[0]*a[1] for a, b in zip(ring, ring[1:]))
    return [p for p, t in zip(corners, turn) if t*way < 0]


def make(path=Path(__file__).with_name("upright.step")):
    gmsh.initialize()
    gmsh.option.setNumber("General.Terminal", 0)
    occ = gmsh.model.occ
    corners = [occ.addPoint(x, -DEPTH/2, z) for x, z in OUTLINE]
    lines = [occ.addLine(a, b) for a, b in zip(corners, corners[1:] + corners[:1])]
    face = occ.addPlaneSurface([occ.addCurveLoop(lines)])
    block = [(d, t) for d, t in occ.extrude([(2, face)], 0, DEPTH, 0) if d == 3]
    tools = [occ.addCylinder(0, -DEPTH, 0, 0, 2*DEPTH, 0, HUB),
             occ.addCylinder(*LINK_AT, -80, 0, 0, 80, LINK)]                # through the sloped top as well
    tools += [occ.addCylinder(x, -DEPTH, z, 0, 2*DEPTH, 0, CALIPER) for x, z in CALIPER_AT]
    for side in (1, -1):
        tools.append(occ.addCylinder(-50, 0, side*JOINT_HEIGHT, 100, 0, 0, JOINT))
        tools.append(occ.addBox(-SLOT/2, -DEPTH, min(side*SLOT_FROM, side*150), SLOT, 2*DEPTH, 150 - SLOT_FROM))
    body, _ = occ.cut(block, [(3, t) for t in tools])
    occ.synchronize()
    corners = [(x, z, ROUND) for x, z in inside(OUTLINE)] + [(i*SLOT/2, k*SLOT_FROM, SLOT_ROUND) for i in (1, -1) for k in (1, -1)]
    edges, radii = [], []
    for x, z, r in corners:                                         # each of them is an edge along y
        for _, e in gmsh.model.getEntitiesInBoundingBox(x - 0.01, -DEPTH, z - 0.01, x + 0.01, DEPTH, z + 0.01, 1):
            edges.append(e)
            radii.append(r)
    occ.fillet([t for _, t in body], edges, radii)
    occ.synchronize()
    solids = gmsh.model.getEntities(3)
    volume = sum(occ.getMass(3, t) for _, t in solids)
    if len(solids) != 1:
        raise ValueError(f"these dimensions give {len(solids)} separate solids instead of one")
    gmsh.write(str(path))
    gmsh.finalize()
    return volume


if __name__ == "__main__":
    print(f"wrote upright.step, {make()/1000:.1f} cm^3")
