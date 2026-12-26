# Renders a quad mesh for judging its edge flow, the way a modeller checks topology (headless, factory settings):
#   <name>_cage.png   the cage shaded flat, with its wireframe
#   <name>_zebra.png  the cage subdivided (Catmull-Clark, 2 levels), smooth, with zebra stripes: twisted or wobbly
#                     stripes show slanted or uneven quads, a pinch shows a bad pole
#   <name>_flow.png   the same subdivided surface, grey, with the cage's wireframe over it
# JUDGE_VIEWS="x,y,z;x,y,z" picks the view directions (from the part towards the camera); each view after the first
# adds _v<n> to the names. JUDGE_ZOOM=<f> narrows the view (2 = twice as close),
# JUDGE_TARGET="fx,fy,fz" aims it at that fraction of the bounding box (0.5,0.5,0.5 = the middle).
# blender -b --factory-startup --python tools/judge_mesh.py -- <out dir> <file.fbx>...
import bpy, sys, os, math
from mathutils import Vector

args = sys.argv[sys.argv.index("--") + 1:]
out_dir, files = args[0], args[1:]
os.makedirs(out_dir, exist_ok=True)

def scene_setup(engine):
    sc = bpy.context.scene
    sc.render.engine = engine
    sc.render.resolution_x = 800; sc.render.resolution_y = 650
    if engine == 'CYCLES':
        sc.cycles.samples = 16
        sc.cycles.device = 'CPU'
        sc.view_settings.view_transform = 'Standard'
    else:
        sc.display.shading.light = 'STUDIO'
        sc.display.shading.color_type = 'MATERIAL'
    return sc

VIEWS = [Vector(tuple(float(c) for c in v.split(","))).normalized() for v in os.environ.get("JUDGE_VIEWS", "1,-1.3,1.1").split(";") if v.strip()]
ZOOM = float(os.environ.get("JUDGE_ZOOM", "1"))
TARGET = [float(c) for c in os.environ.get("JUDGE_TARGET", "0.5,0.5,0.5").split(",")]
VIEW = VIEWS[0]

def add_camera(objs):
    lo = Vector((1e9, 1e9, 1e9)); hi = Vector((-1e9, -1e9, -1e9))
    for o in objs:
        for c in o.bound_box:
            w = o.matrix_world @ Vector(c)
            lo = Vector(map(min, lo, w)); hi = Vector(map(max, hi, w))
    center, size = Vector([lo[i] + (hi[i] - lo[i]) * TARGET[i] for i in range(3)]), (hi - lo).length
    cd = bpy.data.cameras.new("cam"); cd.type = 'ORTHO'; cd.ortho_scale = size * 1.1 / ZOOM
    cam = bpy.data.objects.new("cam", cd); bpy.context.scene.collection.objects.link(cam)
    d = VIEW
    cam.location = center + d * size * 3
    cam.rotation_euler = (-d).to_track_quat('-Z', 'Y').to_euler()
    bpy.context.scene.camera = cam
    return size

def wire_copy(o, size, color):
    w = o.copy(); w.data = o.data.copy(); bpy.context.scene.collection.objects.link(w)
    w.modifiers.clear()
    m = bpy.data.materials.new("wire"); m.diffuse_color = color
    m.use_nodes = True
    em = m.node_tree.nodes.new('ShaderNodeEmission'); em.inputs[0].default_value = color
    m.node_tree.links.new(em.outputs[0], m.node_tree.nodes['Material Output'].inputs[0])
    w.data.materials.clear(); w.data.materials.append(m)
    mod = w.modifiers.new("wire", 'WIREFRAME'); mod.thickness = size * 0.0022; mod.use_even_offset = False
    return w

def load(path):
    bpy.ops.wm.read_factory_settings(use_empty=True)
    bpy.ops.import_scene.fbx(filepath=path)
    objs = [o for o in bpy.context.scene.objects if o.type == 'MESH']
    for o in objs:
        bpy.context.view_layer.objects.active = o
        o.select_set(True)
        try: bpy.ops.mesh.customdata_custom_splitnormals_clear()
        except Exception: pass
        # Weld points the export duplicated per face, so subdivision sees one surface
        bpy.ops.object.mode_set(mode='EDIT'); bpy.ops.mesh.select_all(action='SELECT')
        bpy.ops.mesh.remove_doubles(threshold=1e-6); bpy.ops.object.mode_set(mode='OBJECT')
        # Sharp edges (over 30 degrees between faces) fully creased, so subdivision keeps them and the zebra shows how
        # the quads flow over each surface instead of every edge melting.
        me = o.data
        attr = me.attributes.get("crease_edge") or me.attributes.new("crease_edge", 'FLOAT', 'EDGE')
        face_of = {}
        for p in me.polygons:
            for k in p.edge_keys: face_of.setdefault(k, []).append(p.normal.copy())
        for e in me.edges:
            ns = face_of.get(e.key, [])
            sharp = len(ns) == 2 and ns[0].dot(ns[1]) < math.cos(math.radians(30))
            attr.data[e.index].value = 1.0 if sharp else 0.0
    return objs

for path, vi in [(p, i) for p in files for i in range(len(VIEWS))]:
    VIEW = VIEWS[vi]
    name = os.path.splitext(os.path.basename(path))[0] + ("_v%d" % vi if vi else "")
    # 1. The cage, flat, with its wireframe.
    objs = load(path)
    if not objs: continue
    size = add_camera(objs)
    sc = scene_setup('BLENDER_WORKBENCH')
    surf = bpy.data.materials.new("surf"); surf.diffuse_color = (0.75, 0.75, 0.75, 1)
    for o in objs:
        o.data.materials.clear(); o.data.materials.append(surf)
        for p in o.data.polygons: p.use_smooth = False
        wire_copy(o, size, (0.02, 0.02, 0.02, 1))
    sc.render.filepath = os.path.join(out_dir, name + "_cage.png"); bpy.ops.render.render(write_still=True)

    # 2. Subdivided, smooth, zebra stripes from the reflection direction (emission, so no lighting gets in the way).
    objs = load(path)
    size = add_camera(objs)
    sc = scene_setup('CYCLES')
    zeb = bpy.data.materials.new("zebra"); zeb.use_nodes = True
    nt = zeb.node_tree; nt.nodes.clear()
    # Bands of the reflection's angle to a tilted direction, so curved surfaces of any orientation show stripes.
    tc = nt.nodes.new('ShaderNodeTexCoord')
    dp = nt.nodes.new('ShaderNodeVectorMath'); dp.operation = 'DOT_PRODUCT'; dp.inputs[1].default_value = (0.55, 0.35, 0.76)
    mul = nt.nodes.new('ShaderNodeMath'); mul.operation = 'MULTIPLY'; mul.inputs[1].default_value = 40.0
    sn = nt.nodes.new('ShaderNodeMath'); sn.operation = 'SINE'
    ramp = nt.nodes.new('ShaderNodeValToRGB'); ramp.color_ramp.interpolation = 'CONSTANT'
    ramp.color_ramp.elements[0].position = 0.0; ramp.color_ramp.elements[0].color = (0.02, 0.02, 0.02, 1)
    ramp.color_ramp.elements[1].position = 0.0001; ramp.color_ramp.elements[1].color = (0.95, 0.95, 0.95, 1)
    em = nt.nodes.new('ShaderNodeEmission'); out = nt.nodes.new('ShaderNodeOutputMaterial')
    nt.links.new(tc.outputs['Reflection'], dp.inputs[0])
    nt.links.new(dp.outputs['Value'], mul.inputs[0])
    nt.links.new(mul.outputs[0], sn.inputs[0])
    nt.links.new(sn.outputs[0], ramp.inputs['Fac'])
    nt.links.new(ramp.outputs['Color'], em.inputs['Color'])
    nt.links.new(em.outputs['Emission'], out.inputs['Surface'])
    for o in objs:
        o.data.materials.clear(); o.data.materials.append(zeb)
        for p in o.data.polygons: p.use_smooth = True
        s = o.modifiers.new("subd", 'SUBSURF'); s.levels = 2; s.render_levels = 2
    sc.render.filepath = os.path.join(out_dir, name + "_zebra.png"); bpy.ops.render.render(write_still=True)

    # 3. Subdivided, grey, with the cage's wireframe over it: how the edge flow drives the surface.
    objs = load(path)
    size = add_camera(objs)
    sc = scene_setup('BLENDER_WORKBENCH')
    grey = bpy.data.materials.new("grey"); grey.diffuse_color = (0.7, 0.7, 0.72, 1)
    for o in objs:
        w = wire_copy(o, size, (0.05, 0.1, 0.6, 1))
        o.data.materials.clear(); o.data.materials.append(grey)
        for p in o.data.polygons: p.use_smooth = True
        s = o.modifiers.new("subd", 'SUBSURF'); s.levels = 2; s.render_levels = 2
    sc.render.filepath = os.path.join(out_dir, name + "_flow.png"); bpy.ops.render.render(write_still=True)
