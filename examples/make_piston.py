"""
The design space of a simple aluminium piston for a bore of 86 mm, as two STEP files: with a ring-shaped oil gallery under the crown, and without.
It is our own drawing and no copy of any product. All measures are assumptions, about what a car's diesel engine has.

    python examples/make_piston.py        -> examples/piston.step, examples/piston_no_gallery.step

                     crown, z = 45
           ____________________________
          |                            |
          |   (O)     gallery     (O)  |      a closed ring of round section, 12 mm under the crown
          |       ____________         |
          |      /   opening  \\        |      room for the connecting rod
          |====/|              |\\======|
     pin bore   |              |   pin bore      z = 0, along x
          |====\\|              |/======|
          |     |              |       |
          |_____|              |_______|      z = -25

      x: along the pin, y: thrust side, z: up, to the combustion chamber. The origin is the middle of the pin.

The gallery is painted red, so that a problem file can name it: `gallery: {color: red}`.
There are no ring grooves, no hole that lets the oil into the gallery and out again, and no bowl in the crown.
"""
import re
from pathlib import Path

import gmsh

RADIUS, TOP, BOTTOM = 43.0, 45.0, -25.0                 # mm. The clearance to the cylinder (about 0.1 mm) is left out
SEAMS = 36.0, 16.0                                      # heights on the outer wall where the top land ends and where the rings end. Drawn as edges, so that the mesh follows them
PIN = 15.0                                              # radius of the pin bore
OPENING = 30.0, 60.0, 21.0, 8.0                         # width along the pin, width across it, its roof above the pin, radius of its inside corners
GALLERY = 31.0, 4.5, 33.0                               # radius of the ring, radius of its section, height of its middle


def make(path, gallery=True):
    """Write one STEP file. Returns its volume in mm^3."""
    gmsh.initialize()
    gmsh.option.setNumber("General.Terminal", 0)
    occ = gmsh.model.occ
    gmsh.option.setNumber("Geometry.OCCUnionUnify", 0)           # or the seams would be gone again
    heights = (TOP, *SEAMS, BOTTOM)
    slices = [(3, occ.addCylinder(0, 0, low, 0, 0, high - low, RADIUS)) for high, low in zip(heights, heights[1:])]
    body, _ = occ.fuse(slices[:1], slices[1:])
    wide, deep, roof, r = OPENING
    room = occ.addBox(-wide/2, -deep/2, BOTTOM - 20, wide, deep, roof - BOTTOM + 20)
    occ.synchronize()
    around = {abs(e) for _, f in gmsh.model.getBoundary([(3, room)]) for _, e in gmsh.model.getBoundary([(2, abs(f))])}
    room = occ.fillet([room], [e for e in around if gmsh.model.getBoundingBox(1, e)[5] > BOTTOM + 1], [r])              # all edges but those of its floor
    tools = room + [(3, occ.addCylinder(-RADIUS - 5, 0, 0, 2*RADIUS + 10, 0, 0, PIN))]
    if gallery:
        tools.append((3, occ.addTorus(0, 0, GALLERY[2], GALLERY[0], GALLERY[1])))
    occ.cut(body, tools)
    occ.synchronize()
    solids = gmsh.model.getEntities(3)
    if len(solids) != 1:
        raise ValueError(f"these measures give {len(solids)} separate solids instead of one")
    volume = occ.getMass(3, solids[0][1])
    gmsh.write(str(path))
    gmsh.finalize()
    if gallery:
        paint(path)
    return volume


def paint(path, surface="TOROIDAL_SURFACE", color=(1, 0, 0)):
    """Gmsh cannot write colours. So the records of a painted face are added to the STEP file by hand."""
    text = Path(path).read_text()
    flat = re.sub(r"\n\s*", "", text.split("DATA;")[1])
    found = re.findall(rf"(#\d+)\s*=\s*{surface}", flat)
    if len(found) != 1:
        raise ValueError(f"{len(found)} faces of the kind {surface} instead of one")
    face = re.search(rf"(#\d+)\s*=\s*ADVANCED_FACE\([^;]*{found[0]}\s*,", flat)[1]
    context = re.search(r"(#\d+)\s*=\s*\(\s*GEOMETRIC_REPRESENTATION_CONTEXT", flat)[1]
    extra = f"""#90001 = COLOUR_RGB('',{color[0]:.6f},{color[1]:.6f},{color[2]:.6f});
#90002 = FILL_AREA_STYLE_COLOUR('',#90001);
#90003 = FILL_AREA_STYLE('',(#90002));
#90004 = SURFACE_STYLE_FILL_AREA(#90003);
#90005 = SURFACE_SIDE_STYLE('',(#90004));
#90006 = SURFACE_STYLE_USAGE(.BOTH.,#90005);
#90007 = PRESENTATION_STYLE_ASSIGNMENT((#90006));
#90008 = STYLED_ITEM('color',(#90007),{face});
#90009 = MECHANICAL_DESIGN_GEOMETRIC_PRESENTATION_REPRESENTATION('',(#90008),{context});
"""
    head, tail = text.rsplit("ENDSEC;", 1)
    Path(path).write_text(head + extra + "ENDSEC;" + tail)


if __name__ == "__main__":
    here = Path(__file__).parent
    for name, gallery in (("piston.step", True), ("piston_no_gallery.step", False)):
        print(f"wrote {name}, {make(here/name, gallery)/1000:.1f} cm^3")
