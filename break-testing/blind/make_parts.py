"""
The design spaces of the two parts of the blind trial, as STEP files. Both are our own.

    python break-testing/blind/make_parts.py      -> bell_crank.step, pressure_cover.step beside this file

Bell crank: a flat L with two bearing seats on one axis, a fork for a rod end, and an eye for a spring.
Pressure cover: a round lid with six bolts, a recess that holds the pressure, and a pipe through the middle.
Drawn once, on 24 December 2026, before the pipeline had seen either of them.
"""
from pathlib import Path

import gmsh

HERE = Path(__file__).parent


def save(occ, body, tools, name):
    if tools:
        occ.cut([(3, body)], [(3, t) for t in tools])
    occ.synchronize()
    volume = sum(occ.getMass(3, t) for _, t in gmsh.model.getEntities(3))
    gmsh.write(str(HERE/name))
    print(f"wrote {name}, {volume/1000:.1f} cm^3")


def crank(occ):
    """Pivot at the origin along z, rod end at (70, 0), spring eye at (0, -50). 24 mm thick."""
    corners = [(-16, 16), (82, 16), (82, -12), (30, -24), (14, -62), (-14, -62), (-16, -20)]
    p = [occ.addPoint(x, y, 0) for x, y in corners]
    face = occ.addPlaneSurface([occ.addCurveLoop([occ.addLine(a, b) for a, b in zip(p, p[1:] + p[:1])])])
    body = next(t for d, t in occ.extrude([(2, face)], 0, 0, 24) if d == 3)
    return body, [occ.addCylinder(0, 0, 0, 0, 0, 24, 8),              # room for the shaft
                  occ.addCylinder(0, 0, 0, 0, 0, 7, 11),              # bearing seats, 7 mm deep from both sides
                  occ.addCylinder(0, 0, 17, 0, 0, 7, 11),
                  occ.addCylinder(70, 0, 0, 0, 0, 24, 4),             # bolt of the rod end
                  occ.addBox(56, -40, 7, 40, 80, 10),                 # the fork's slot
                  occ.addCylinder(0, -50, 0, 0, 0, 24, 5)]            # spring eye


def rounded_crank(occ):
    """Not part of the blind trial: the same crank with its sharp inside corners rounded, drawn after the blind run had failed at them."""
    body, tools = crank(occ)
    solid = occ.cut([(3, body)], [(3, t) for t in tools])[0][0][1]
    occ.synchronize()
    at = lambda *box: [t for _, t in gmsh.model.getEntitiesInBoundingBox(*box, 1)]
    corner = at(29.9, -24.1, -0.1, 30.1, -23.9, 24.1)                     # where the two arms meet
    solid = occ.fillet([solid], corner, [6])[0][1]
    occ.synchronize()
    slot = at(55.9, -20, 6.9, 56.1, 17, 7.1) + at(55.9, -20, 16.9, 56.1, 17, 17.1)          # the bottom of the fork
    return occ.fillet([solid], slot, [3])[0][1], []


def cover(occ):
    """Axis along z, pressure from below. The recess is 3 mm deep, the bolt heads sit 8 mm above the bottom."""
    from math import cos, pi, sin
    body, tools = occ.addCylinder(0, 0, 0, 0, 0, 28, 62), [occ.addCylinder(0, 0, 0, 0, 0, 28, 9)]
    recess = occ.addCylinder(0, 0, -5, 0, 0, 8, 42)
    occ.synchronize()
    top = [t for _, t in gmsh.model.getEntitiesInBoundingBox(-43, -43, 2.99, 43, 43, 3.01, 1)]
    tools += [t for _, t in occ.fillet([recess], top, [1.5])]
    for k in range(6):
        x, y = 52*cos(k*pi/3), 52*sin(k*pi/3)
        tools += [occ.addCylinder(x, y, 0, 0, 0, 28, 3.3), occ.addCylinder(x, y, 8, 0, 0, 20, 6.5)]
    return body, tools


if __name__ == "__main__":
    for draw, name in ((crank, "bell_crank.step"), (cover, "pressure_cover.step"), (rounded_crank, "bell_crank_rounded.step")):
        gmsh.initialize()
        gmsh.option.setNumber("General.Terminal", 0)
        save(gmsh.model.occ, *draw(gmsh.model.occ), name)
        gmsh.finalize()
