"""
Two small design spaces for parts with heat, as STEP files.

    python examples/make_heat_parts.py        -> examples/heat_bracket.step and examples/heated_plate.step

heat_bracket: a flat block with five holes through it. A bearing sits in the middle one, bolts hold the other four.

      ______________________________
     |   (o)                  (o)   |
     |              ___             |        z up, x to the right, y into the page
     |             ( O )            |        No inside corner is sharp: round holes in a block have none
     |                              |
     |   (o)                  (o)   |
     |______________________________|

heated_plate: a flat box with 25 small holes for hot pins, evenly spread, and one hole near the middle of an edge for the bolt that cools it. This is the
plate of the textbooks that makes heat everywhere, as a part that can be printed: heat comes in at many places, and each of them has a surface that stays.

All measures are ASSUMPTIONS. Nothing here is taken from a real machine.
"""
from pathlib import Path

import gmsh

LENGTH, DEPTH, HEIGHT = 84.0, 16.0, 44.0               # the block, mm
BOLT, EDGE, SEAT = 4.0, 9.0, 6.0                       # radius of the bolts, how far their axes are from the sides, radius of the bearing seat
PINS, PITCH, PIN, THICK = 5, 14.0, 2.5, 5.0            # 5 x 5 pins, the distance between them, their radius, the thickness of the plate
COLD, ROOM = 4.0, 14.0                                 # radius of the bolt, and how much longer the plate is on its side


def _write(path, draw):
    gmsh.initialize()
    gmsh.option.setNumber("General.Terminal", 0)
    draw(gmsh.model.occ)
    gmsh.model.occ.synchronize()
    volume = sum(gmsh.model.occ.getMass(3, t) for _, t in gmsh.model.getEntities(3))
    gmsh.write(str(path))
    gmsh.finalize()
    return volume


def bracket(path=Path(__file__).with_name("heat_bracket.step")):
    def draw(occ):
        block, along = occ.addBox(0, 0, 0, LENGTH, DEPTH, HEIGHT), (0, DEPTH, 0)
        holes = [occ.addCylinder(x, 0, z, *along, BOLT) for x in (EDGE, LENGTH - EDGE) for z in (EDGE, HEIGHT - EDGE)] + [occ.addCylinder(LENGTH/2, 0, HEIGHT/2, *along, SEAT)]
        occ.cut([(3, block)], [(3, h) for h in holes])
    return _write(path, draw)


def plate(path=Path(__file__).with_name("heated_plate.step")):
    def draw(occ):
        wide = PINS*PITCH
        pins = [occ.addCylinder(ROOM + (i + 0.5)*PITCH, (j + 0.5)*PITCH, 0, 0, 0, THICK, PIN) for i in range(PINS) for j in range(PINS)]
        occ.cut([(3, occ.addBox(0, 0, 0, ROOM + wide, wide, THICK))], [(3, h) for h in [*pins, occ.addCylinder(ROOM/2, wide/2, 0, 0, 0, THICK, COLD)]])
    return _write(path, draw)


if __name__ == "__main__":
    print(f"wrote heat_bracket.step, {bracket()/1000:.1f} cm^3, and heated_plate.step, {plate()/1000:.1f} cm^3")
