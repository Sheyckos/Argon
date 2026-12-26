# Renders FBX files with their polygon edges drawn, for checking topology by eye (headless, factory settings).
# blender -b --factory-startup --python tools/render_layout.py -- <out dir> <file.fbx>...
# Each file gives <out dir>/<name>.png, an isometric view with the wireframe over a light grey surface.
import bpy, sys, os, math
from mathutils import Vector

args = sys.argv[sys.argv.index("--") + 1:]
out_dir, files = args[0], args[1:]
os.makedirs(out_dir, exist_ok=True)

for path in files:
    bpy.ops.wm.read_factory_settings(use_empty=True)
    bpy.ops.import_scene.fbx(filepath=path)
    objs = [o for o in bpy.context.scene.objects if o.type == 'MESH']
    if not objs:
        continue
    lo = Vector((1e9, 1e9, 1e9)); hi = Vector((-1e9, -1e9, -1e9))
    for o in objs:
        for c in o.bound_box:
            w = o.matrix_world @ Vector(c)
            lo = Vector(map(min, lo, w)); hi = Vector(map(max, hi, w))
    center = (lo + hi) / 2
    size = (hi - lo).length
    surf = bpy.data.materials.new("surf"); surf.diffuse_color = (0.8, 0.8, 0.8, 1)
    wire = bpy.data.materials.new("wire"); wire.diffuse_color = (0.02, 0.02, 0.02, 1)
    for o in objs:
        o.data.materials.clear(); o.data.materials.append(surf)
        w = o.copy(); w.data = o.data.copy(); bpy.context.scene.collection.objects.link(w)
        w.data.materials.clear(); w.data.materials.append(wire)
        m = w.modifiers.new("wire", 'WIREFRAME'); m.thickness = size * 0.0025; m.use_even_offset = False
    cam_data = bpy.data.cameras.new("cam"); cam_data.type = 'ORTHO'; cam_data.ortho_scale = size * 1.1
    cam = bpy.data.objects.new("cam", cam_data); bpy.context.scene.collection.objects.link(cam)
    d = Vector((1, -1.3, 1.1)).normalized()
    cam.location = center + d * size * 3
    cam.rotation_euler = (-d).to_track_quat('-Z', 'Y').to_euler()
    sc = bpy.context.scene; sc.camera = cam
    sc.render.engine = 'BLENDER_WORKBENCH'
    sc.display.shading.light = 'STUDIO'; sc.display.shading.color_type = 'MATERIAL'
    sc.render.resolution_x = 900; sc.render.resolution_y = 700
    sc.render.filepath = os.path.join(out_dir, os.path.splitext(os.path.basename(path))[0] + ".png")
    bpy.ops.render.render(write_still=True)
