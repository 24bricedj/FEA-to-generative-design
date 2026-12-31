"""
One film from a folder of surfaces (scenes.py), 1080 x 1920, 30 pictures per second. Runs inside Blender:

    ... -- FOLDER --wide        the same film as 1920 x 1080, without words -> FOLDER_wide.mp4

    blender -b -P films/film.py -- FOLDER --test 0,120,300        a few single pictures, to look at
    blender -b -P films/film.py -- FOLDER                         all pictures, then FOLDER.mp4 and FOLDER_text.mp4

FOLDER/film.json says what is in the film. Pictures that are there already are not rendered again, so a film that was broken off goes on.
The camera and the lamps stand still and the part turns: that looks like a slow orbit, and the light stays good from every side.
"""
import argparse
import json
import math
import sys
import time
from pathlib import Path

import bpy
import numpy as np
from mathutils import Matrix, Vector

WIDE, HIGH, RATE, TAIL = 1080, 1920, 30, ""
ORANGE = (1.0, 0.30, 0.03)


# ---------------------------------------------------------------------- the studio
def nodes_of(material):
    material.use_nodes = True
    return material.node_tree.nodes, material.node_tree.links, material.node_tree.nodes["Principled BSDF"]


def brushed():
    """Brushed metal: long thin scratches in one direction, which spread the light across it."""
    m = bpy.data.materials.new("brushed metal")
    n, l, b = nodes_of(m)
    where, stretch, noise, bump, rough = (n.new(k) for k in ("ShaderNodeTexCoord", "ShaderNodeMapping", "ShaderNodeTexNoise", "ShaderNodeBump", "ShaderNodeMapRange"))
    stretch.inputs["Scale"].default_value = (0.25, 14, 14)
    noise.inputs["Scale"].default_value, noise.inputs["Detail"].default_value = 1.0, 3
    bump.inputs["Strength"].default_value, bump.inputs["Distance"].default_value = 0.10, 0.05
    rough.inputs["To Min"].default_value, rough.inputs["To Max"].default_value = 0.26, 0.42
    l.new(where.outputs["Object"], stretch.inputs["Vector"])
    l.new(stretch.outputs["Vector"], noise.inputs["Vector"])
    l.new(noise.outputs[0], bump.inputs["Height"])
    l.new(noise.outputs[0], rough.inputs["Value"])
    l.new(rough.outputs[0], b.inputs["Roughness"])
    l.new(bump.outputs["Normal"], b.inputs["Normal"])
    b.inputs["Base Color"].default_value = (0.60, 0.62, 0.65, 1)
    b.inputs["Metallic"].default_value, b.inputs["Anisotropic"].default_value = 1.0, 0.5
    return m


def painted():
    """The color of a field, on a surface that still looks a little like metal."""
    m = bpy.data.materials.new("field")
    n, l, b = nodes_of(m)
    a = n.new("ShaderNodeAttribute")
    a.attribute_name = "color"
    l.new(a.outputs["Color"], b.inputs["Base Color"])
    l.new(a.outputs["Color"], b.inputs["Emission Color"])
    b.inputs["Emission Strength"].default_value = 0.22                       # so that a color can be read in the shade too
    b.inputs["Metallic"].default_value, b.inputs["Roughness"].default_value = 0.25, 0.42
    return m


def plain(name, color, glow):
    m = bpy.data.materials.new(name)
    _, _, b = nodes_of(m)
    b.inputs["Base Color"].default_value = b.inputs["Emission Color"].default_value = (*color, 1)
    b.inputs["Emission Strength"].default_value, b.inputs["Roughness"].default_value = glow, 0.5
    return m


def lamp(name, at, to, size, power, color=(1, 1, 1)):
    d = bpy.data.lights.new(name, "AREA")
    d.shape, d.size, d.size_y, d.energy, d.color = "RECTANGLE", size[0], size[1], power, color
    o = bpy.data.objects.new(name, d)
    o.location, o.rotation_euler = at, (Vector(to) - Vector(at)).to_track_quat("-Z", "Y").to_euler()
    bpy.context.collection.objects.link(o)


def mirrored(tree):
    """What metal mirrors is much brighter than the background that the camera sees: a soft grey room, lighter above."""
    n, l = tree.nodes, tree.links
    where, split, ramp, ray, pick = (n.new(k) for k in ("ShaderNodeTexCoord", "ShaderNodeSeparateXYZ", "ShaderNodeValToRGB", "ShaderNodeLightPath", "ShaderNodeMixShader"))
    room = n.new("ShaderNodeBackground")
    ramp.color_ramp.elements[0].position, ramp.color_ramp.elements[1].position = 0.0, 0.9
    ramp.color_ramp.elements[0].color, ramp.color_ramp.elements[1].color = (0.05, 0.055, 0.065, 1), (0.26, 0.28, 0.31, 1)
    l.new(where.outputs["Generated"], split.inputs[0])
    l.new(split.outputs["Z"], ramp.inputs["Fac"])
    l.new(ramp.outputs["Color"], room.inputs["Color"])
    l.new(ray.outputs["Is Glossy Ray"], pick.inputs[0])
    l.new(n["Background"].outputs[0], pick.inputs[1])
    l.new(room.outputs[0], pick.inputs[2])
    l.new(pick.outputs[0], n["World Output"].inputs["Surface"])


def studio(samples, high):
    """Everything has the size of 1: the parts are scaled so that they fit into a ball of radius 1."""
    bpy.ops.wm.read_factory_settings(use_empty=True)
    s = bpy.context.scene
    s.render.engine = "CYCLES"
    prefs = bpy.context.preferences.addons["cycles"].preferences
    for kind in ("OPTIX", "CUDA"):
        try:
            prefs.compute_device_type = kind
            prefs.get_devices()
            for d in prefs.devices:
                d.use = d.type == kind
            if any(d.use for d in prefs.devices):
                s.cycles.device = "GPU"
                break
        except TypeError:
            pass
    s.cycles.samples, s.cycles.use_denoising, s.cycles.use_adaptive_sampling = samples, True, True
    s.cycles.denoiser, s.cycles.denoising_use_gpu = "OPENIMAGEDENOISE", s.cycles.device == "GPU"          # on the processor it takes 3 s for every picture
    s.cycles.max_bounces = 6
    s.render.use_persistent_data = True
    s.render.resolution_x, s.render.resolution_y, s.render.resolution_percentage, s.render.fps = WIDE, HIGH, 100, RATE
    s.view_settings.view_transform = "Standard"
    s.world = bpy.data.worlds.new("dark")
    s.world.use_nodes = True
    s.world.node_tree.nodes["Background"].inputs["Color"].default_value = (0.010, 0.012, 0.016, 1)
    mirrored(s.world.node_tree)
    cam = bpy.data.objects.new("camera", bpy.data.cameras.new("camera"))
    cam.data.lens, cam.data.sensor_fit = 70, "HORIZONTAL" if WIDE < HIGH else "VERTICAL"            # the shorter side counts
    cam.data.sensor_width = cam.data.sensor_height = 36
    away = 1/math.sin(math.atan(18/70))*1.04                                 # so that the ball of radius 1 just fits into the shorter side
    cam.location = Vector((0, -math.cos(high), math.sin(high)))*away
    cam.rotation_euler = (-cam.location).to_track_quat("-Z", "Y").to_euler()
    s.collection.objects.link(cam)
    s.camera = cam
    lamp("key", (-3.0, -3.0, 3.6), (0, 0, 0), (2.6, 2.6), 150, (1.0, 0.96, 0.90))
    lamp("fill", (4.0, -2.6, 0.8), (0, 0, 0), (1.6, 4.0), 60, (0.80, 0.90, 1.0))
    lamp("rim", (1.2, 4.0, 2.6), (0, 0, 0), (4.5, 1.0), 110, (0.85, 0.93, 1.0))
    lamp("top", (0, 0, 4.5), (0, 0, 0), (3.0, 3.0), 24)
    lamp("front", (-0.6, -5.2, -1.6), (0, 0, 0), (3.5, 0.7), 40)
    glow = bpy.data.meshes.new("backdrop")                                   # a faint light in the middle of the dark, seen by the camera alone
    glow.from_pydata([(-16, -16, 0), (16, -16, 0), (16, 16, 0), (-16, 16, 0)], [], [(0, 1, 2, 3)])
    o = bpy.data.objects.new("backdrop", glow)
    o.parent, o.location = cam, (0, 0, -away - 9)
    for ray in ("diffuse", "glossy", "shadow", "transmission", "volume_scatter"):
        setattr(o, "visible_" + ray, False)
    m = bpy.data.materials.new("backdrop")
    m.use_nodes = True
    n, l = m.node_tree.nodes, m.node_tree.links
    n.clear()
    where, ball, ramp, light, out = (n.new(k) for k in ("ShaderNodeTexCoord", "ShaderNodeTexGradient", "ShaderNodeValToRGB", "ShaderNodeEmission", "ShaderNodeOutputMaterial"))
    shrink = n.new("ShaderNodeMapping")
    shrink.inputs["Scale"].default_value = (1/7, 1/9, 1)
    ball.gradient_type = "SPHERICAL"
    ramp.color_ramp.elements[0].color, ramp.color_ramp.elements[1].color = (0.0025, 0.003, 0.004, 1), (0.022, 0.027, 0.036, 1)
    l.new(where.outputs["Object"], shrink.inputs["Vector"])
    l.new(shrink.outputs["Vector"], ball.inputs["Vector"])
    l.new(ball.outputs["Fac"], ramp.inputs["Fac"])
    l.new(ramp.outputs["Color"], light.inputs["Color"])
    l.new(light.outputs[0], out.inputs["Surface"])
    glow.materials.append(m)
    s.collection.objects.link(o)
    return s


# ---------------------------------------------------------------------- the parts
def surface(file, name, materials):
    """A mesh from a shape file. Folds of more than 32 degrees stay sharp."""
    with np.load(file) as z:
        X, F, color = z["X"], z["F"], z["color"] if "color" in z.files else None
    m = bpy.data.meshes.new(name)
    m.vertices.add(len(X))
    m.vertices.foreach_set("co", X.ravel())
    m.loops.add(3*len(F))
    m.loops.foreach_set("vertex_index", F.ravel())
    m.polygons.add(len(F))
    m.polygons.foreach_set("loop_start", np.arange(0, 3*len(F), 3, dtype=np.int32))
    m.update(calc_edges=True)
    m.shade_smooth()
    m.set_sharp_from_angle(angle=math.radians(32))
    if color is not None:
        m.attributes.new("color", "FLOAT_COLOR", "POINT").data.foreach_set("color", np.c_[color, np.ones(len(X))].astype(np.float32).ravel())
    m.materials.append(materials[color is not None])
    return m


def arrow(material):
    """Along +z, from 0 to 1. Its shaft and its head are scaled by themselves, so the head keeps its shape."""
    def solid(name, rings, n=48):
        a = np.linspace(0, 2*np.pi, n, endpoint=False)
        X = [(r*math.cos(q), r*math.sin(q), z) for r, z in rings for q in a]
        F = [(i*n + k, i*n + (k + 1) % n, (i + 1)*n + (k + 1) % n, (i + 1)*n + k) for i in range(len(rings) - 1) for k in range(n)]
        m = bpy.data.meshes.new(name)
        m.from_pydata(X, [], F)
        m.shade_smooth()
        m.set_sharp_from_angle(angle=math.radians(32))
        m.materials.append(material)
        o = bpy.data.objects.new(name, m)
        bpy.context.collection.objects.link(o)
        return o
    return solid("shaft", [(0, 0), (1, 0), (1, 1)]), solid("head", [(0, 0), (1, 0), (0.0, 1)])


def show_arrow(pair, a, thick):
    shaft, head = pair
    for o in pair:
        o.hide_render = a is None
    if a is None:
        return
    long, tip = a["length"], min(3.2*thick, 0.6*a["length"])
    way = Vector(a["way"]).normalized()
    turn = way.to_track_quat("Z", "Y").to_matrix().to_4x4()
    shaft.matrix_basis = Matrix.Translation(a["from"]) @ turn @ Matrix.Diagonal((thick, thick, max(long - tip, 1e-6), 1))
    head.matrix_basis = Matrix.Translation(Vector(a["from"]) + way*(long - tip)) @ turn @ Matrix.Diagonal((2.1*thick, 2.1*thick, tip, 1))


def render(folder, film, only, samples):
    s = studio(samples, math.radians(film["look_down"]))
    materials, pivot = {False: brushed(), True: painted()}, bpy.data.objects.new("pivot", None)
    s.collection.objects.link(pivot)
    objects = []
    for p in film["parts"]:
        o = bpy.data.objects.new(p["name"], bpy.data.meshes.new("empty"))
        own = bpy.data.objects.new(p["name"] + " turns", None)
        s.collection.objects.link(own)
        s.collection.objects.link(o)
        own.parent, o.parent = pivot, own
        own.location = p["place"]
        o.matrix_basis = Matrix.Scale(film["scale"], 4) @ Matrix(p["stand"]).to_4x4() @ Matrix.Translation(-Vector(p["centre"]))
        objects.append((o, own, p))
    pair = arrow(plain("arrow", ORANGE, 0.9)) if film.get("arrows") else None
    for o in pair or ():
        o.parent = objects[0][0]
    out = folder/(("test" if only else "pictures") + TAIL)
    out.mkdir(exist_ok=True)
    s.render.image_settings.file_format, s.render.image_settings.color_mode = "PNG", "RGB"
    now, t0, made = {}, time.time(), 0
    for k in only or range(film["pictures"]):
        file = out/f"{k:04d}.png"
        if file.exists() and not only:
            continue
        for o, own, p in objects:
            shape = p["shapes"][k]
            if now.get(o.name) != shape:
                old, o.data = o.data, surface(folder/shape, p["name"], materials)
                bpy.data.meshes.remove(old)
                now[o.name] = shape
            own.rotation_euler = (0, 0, math.radians(film["turn"][k]))
        pivot.scale = (film["zoom"][k] if "zoom" in film else 1.0,)*3
        if pair:
            show_arrow(pair, film["arrows"][k], film["arrow_thick"])
        s.render.filepath = str(file)
        bpy.ops.render.render(write_still=True)
        made += 1
    print(f"{made} pictures in {time.time() - t0:.0f} s", flush=True)


# ---------------------------------------------------------------------- the film
def join(folder, film, text, still=None):
    """The pictures as one mp4, with or without words. still: only this picture, as a PNG."""
    bpy.ops.wm.read_factory_settings(use_empty=True)
    s = bpy.context.scene
    s.render.resolution_x, s.render.resolution_y, s.render.resolution_percentage, s.render.fps = WIDE, HIGH, 100, RATE
    s.view_settings.view_transform = "Standard"
    s.frame_start, s.frame_end = 1, film["pictures"]
    strips = s.sequence_editor_create().strips
    fonts = {bold: bpy.data.fonts.load(f"C:/Windows/Fonts/{file}") for bold, file in ((False, "segoeui.ttf"), (True, "segoeuib.ttf"))} if text else {}
    where = folder/(("test" if still is not None else "pictures") + TAIL)
    if still is not None:
        s.frame_start = s.frame_end = 1
        strips.new_image("picture", str(where/f"{still:04d}.png"), 1, 1)
    else:
        images = strips.new_image("pictures", str(where/"0000.png"), 1, 1)
        for k in range(1, film["pictures"]):
            images.elements.append(f"{k:04d}.png")
        images.frame_final_duration = film["pictures"]
    if text:
        if film.get("bar"):
            bar = strips.new_image("bar", str(folder/"bar.png"), 2, 1)
            bar.frame_final_duration = s.frame_end
            bar.blend_type = "ALPHA_OVER"
        for i, w in enumerate(film["words"]):
            a, b = w["from"], w["to"]                                            # first picture, and the one after the last
            if still is not None:
                if not a <= still < b:
                    continue
                a, b = 0, 1
            t = strips.new_effect(f"words {i}", "TEXT", 3 + w.get("row", 0), a + 1, length=b - a)
            t.text, t.font_size, t.location = w["text"], w["size"], w["at"]
            t.color, t.anchor_x, t.anchor_y = (*w.get("color", (1, 1, 1)), 1), "CENTER", "CENTER"
            t.alignment_x, t.font, t.blend_type = "CENTER", fonts[w.get("bold", False)], "ALPHA_OVER"
    s.render.use_sequencer = True
    if still is not None:
        s.render.image_settings.file_format = "PNG"
        s.render.filepath = str(where/f"{still:04d}_text.png")
        s.frame_set(1)
        bpy.ops.render.render(write_still=True)
        return
    s.render.image_settings.media_type = "VIDEO"
    s.render.image_settings.file_format = "FFMPEG"
    f = s.render.ffmpeg
    f.format, f.codec, f.constant_rate_factor, f.ffmpeg_preset, f.gopsize = "MPEG4", "H264", "HIGH", "GOOD", 15
    s.render.filepath = str(folder.parent.parent/"clips"/f"{folder.name}{'_text' if text else TAIL}.mp4")
    Path(s.render.filepath).parent.mkdir(exist_ok=True)
    bpy.ops.render.render(animation=True)
    print("made", s.render.filepath, flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("folder", type=Path)
    p.add_argument("--test", type=lambda t: [int(k) for k in t.split(",")])
    p.add_argument("--samples", type=int, default=96)
    p.add_argument("--join-only", action="store_true")
    p.add_argument("--wide", action="store_true")
    a = p.parse_args(sys.argv[sys.argv.index("--") + 1:])
    if a.wide:
        WIDE, HIGH, TAIL = 1920, 1080, "_wide"
    film = json.loads((a.folder/"film.json").read_text(encoding="utf-8"))
    if not a.join_only:
        render(a.folder, film, a.test, a.samples)
    for k in () if a.wide else a.test or ():
        join(a.folder, film, True, still=k)
    if not a.test:
        for text in (False,) if a.wide else (False, True):
            join(a.folder, film, text)
