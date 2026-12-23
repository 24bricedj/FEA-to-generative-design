"""
The design space of a small engine mount, as a STEP file. It is the Phase 7 bracket in mm.

    python examples/make_engine_mount.py        -> examples/engine_mount.step

                  (O) pin hole along z, through the whole width
         ___________________________
        |                           |
     _  |  :                     :  |  _     above each bolt there is no material: that room is
    | | |  :                     :  | | |    for the bolt head and the wrench
    |_|_|__:_____________________:__|_|_|
      :                               :      4 bolt holes through a flange

      y up, x to the right, z toward you

A STEP file from any CAD program works the same way: model the space that the part may
use, and leave out everything that has to stay free.
"""
from pathlib import Path

import gmsh

LENGTH, HEIGHT, WIDTH = 120.0, 45.0, 60.0             # x, y, z in mm
BOLT, FLANGE, INSET, HEAD = 4.5, 9.0, 12.0, 9.0       # radius, thickness, distance from the sides, radius of the free room
FILLET = 2.5                                          # at the foot of that room: stress in a sharp inside corner has no limit
PIN, PIN_HEIGHT = 6.0, 32.0                           # radius, height of the axis


def make(path=Path(__file__).with_name("engine_mount.step")):
    gmsh.initialize()
    gmsh.option.setNumber("General.Terminal", 0)
    occ = gmsh.model.occ
    block = occ.addBox(0, 0, 0, LENGTH, HEIGHT, WIDTH)
    tools = [occ.addCylinder(LENGTH/2, PIN_HEIGHT, 0, 0, 0, WIDTH, PIN)]
    for x in (INSET, LENGTH - INSET):
        for z in (INSET, WIDTH - INSET):
            tools.append(occ.addCylinder(x, 0, z, 0, FLANGE, 0, BOLT))
            # the room is open to the nearest end, so that a wrench can reach it
            side = -INSET if x < LENGTH/2 else LENGTH - INSET
            room, _ = occ.fuse([(3, occ.addCylinder(x, FLANGE, z, 0, HEIGHT, 0, HEAD))],
                               [(3, occ.addBox(side, FLANGE, z - HEAD, 2*INSET, HEIGHT, 2*HEAD))])
            occ.synchronize()
            foot = gmsh.model.getEntitiesInBoundingBox(-LENGTH, FLANGE - 0.01, z - 2*HEAD, 2*LENGTH, FLANGE + 0.01, z + 2*HEAD, 1)
            mine = {abs(t) for _, t in gmsh.model.getBoundary(room, recursive=False, combined=False)}
            edges = {abs(t) for f in mine for _, t in gmsh.model.getBoundary([(2, f)], recursive=False)}
            tools += [t for _, t in occ.fillet([t for _, t in room], [t for _, t in foot if t in edges], [FILLET])]
    occ.cut([(3, block)], [(3, t) for t in tools])
    occ.synchronize()
    volume = sum(occ.getMass(3, t) for _, t in gmsh.model.getEntities(3))
    gmsh.write(str(path))
    gmsh.finalize()
    return volume


if __name__ == "__main__":
    print(f"wrote engine_mount.step, {make()/1000:.1f} cm^3")
