# Renders the cross field that argon_tests --qfield writes with ANVIL_QPLY=<file.ply> (headless, factory settings):
# colours are the field's direction (four times round, so a cross is one colour), black ribbons the traced lines, dark
# squares the poles. FIELD_VIEWS="x,y,z;x,y,z" picks view directions (from the part towards the camera).
# blender -b --factory-startup --python tools/render_field.py -- <out.png> <file.ply>
import bpy, sys, os, math
from mathutils import Vector

args = sys.argv[sys.argv.index("--") + 1:]
out, ply = args[0], args[1]
bpy.ops.wm.read_factory_settings(use_empty=True)
bpy.ops.wm.ply_import(filepath=ply)
ob = bpy.context.selected_objects[0]
sc = bpy.context.scene
sc.render.engine = 'BLENDER_WORKBENCH'
sc.render.resolution_x = 1200; sc.render.resolution_y = 900
sc.display.shading.light = 'STUDIO'
sc.display.shading.color_type = 'VERTEX'
sc.display.shading.show_cavity = False
sc.view_settings.view_transform = 'Standard'
sc.world = bpy.data.worlds.new("w"); sc.world.color = (1, 1, 1)

pts = [ob.matrix_world @ Vector(c) for c in ob.bound_box]
lo = Vector((min(p.x for p in pts), min(p.y for p in pts), min(p.z for p in pts)))
hi = Vector((max(p.x for p in pts), max(p.y for p in pts), max(p.z for p in pts)))
mid, size = (lo + hi) / 2, (hi - lo).length

views = [Vector(tuple(float(c) for c in v.split(","))).normalized() for v in os.environ.get("FIELD_VIEWS", "1,-1.3,1.1").split(";") if v.strip()]
cam = bpy.data.objects.new("cam", bpy.data.cameras.new("cam")); sc.collection.objects.link(cam); sc.camera = cam
cam.data.type = 'ORTHO'; cam.data.ortho_scale = size * 1.05
cam.data.clip_start = size * 0.01; cam.data.clip_end = size * 10
for i, d in enumerate(views):
    cam.location = mid + d * size * 3
    cam.rotation_euler = (-d).to_track_quat('-Z', 'Y').to_euler()
    sc.render.filepath = out if i == 0 else out.replace(".png", "_v%d.png" % (i + 1))
    bpy.ops.render.render(write_still=True)
