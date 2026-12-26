# Imports every FBX in a folder into a clean Blender and reports what actually arrived.
# blender -b --factory-startup --python check_fbx.py -- <folder>
import glob
import math
import os
import sys

import bmesh
import bpy
import mathutils

folder = sys.argv[sys.argv.index("--") + 1]
PX_PER_M = 1024.0


def import_fbx(path):
    if hasattr(bpy.ops.wm, "fbx_import"):
        bpy.ops.wm.fbx_import(filepath=path)
    else:
        bpy.ops.import_scene.fbx(filepath=path)


def islands(bm, uv):
    seen, count = set(), 0
    key = lambda l: (round(l[uv].uv.x, 7), round(l[uv].uv.y, 7))
    for f in bm.faces:
        if f.index in seen:
            continue
        count += 1
        stack = [f]
        seen.add(f.index)
        while stack:
            cur = stack.pop()
            for l in cur.loops:
                other = l.link_loop_radial_next
                if other.face.index in seen or other == l:
                    continue
                # Shared in UV space only if both ends of the edge match.
                if key(l) == key(other.link_loop_next) and key(l.link_loop_next) == key(other):
                    seen.add(other.face.index)
                    stack.append(other.face)
    return count


def check_bones(name):
    """Lists every armature's bones, and what turning each by 90 degrees about its length moves. Returns the problems."""
    problems = 0
    for arm in [x for x in bpy.data.objects if x.type == "ARMATURE"]:
        skinned = [x for x in bpy.data.objects if x.type == "MESH" and any(mo.type == "ARMATURE" and mo.object == arm for mo in x.modifiers)]
        print(f"{name} | armature {arm.name}: {len(arm.data.bones)} bones, {len(skinned)} skinned meshes, scale {arm.scale.x:.3f}")
        if not skinned:
            problems += 1
            continue
        o = skinned[0]
        group = {g.index: g.name for g in o.vertex_groups}

        def points():
            bpy.context.view_layer.update()
            ev = o.evaluated_get(bpy.context.evaluated_depsgraph_get())
            return [ev.matrix_world @ v.co for v in ev.data.vertices]

        loose = sum(1 for v in o.data.vertices if [g.weight for g in v.groups if g.weight > 0] != [1.0])
        rest = points()
        off = max((o.matrix_world @ v.co - r).length for v, r in zip(o.data.vertices, rest))
        if loose or off > 1e-5:
            print(f"{name} |   {loose} points not wholly on one bone; the rest pose moves points by {off:.6f}")
            problems += 1
        to_world = arm.matrix_world
        for b in arm.data.bones:
            at, axis = to_world @ b.head_local, (to_world.to_3x3() @ b.matrix_local.col[1].to_3d()).normalized()
            pb = arm.pose.bones[b.name]
            pb.rotation_mode = "XYZ"
            pb.rotation_euler = (0, math.pi / 2, 0)
            now = points()
            pb.rotation_euler = (0, 0, 0)
            turn = mathutils.Matrix.Rotation(math.pi / 2, 3, axis)
            carried = {b.name} | {c.name for c in b.children_recursive}
            moved = wrong = 0
            for v, r, p in zip(o.data.vertices, rest, now):
                mine = any(g.weight > 0 and group[g.group] in carried for g in v.groups)
                moved += mine
                wrong += (p - (at + turn @ (r - at) if mine else r)).length > 1e-4
            print(f"{name} |   bone {b.name} (on {b.parent.name if b.parent else 'nothing'}): at {at.x:.4f} {at.y:.4f} {at.z:.4f} axis {axis.x:.3f} {axis.y:.3f} {axis.z:.3f} length {b.length:.3f}; turned 90 degrees it carries {moved} of {len(rest)} points, {wrong} wrongly")
            problems += wrong > 0
    return problems


print("name | size_m | verts quads+tris | open_edges | uv_layers islands | uv_range | median_density_px_per_m")
failures = 0
for path in sorted(glob.glob(os.path.join(folder, "*.fbx"))):
    bpy.ops.wm.read_factory_settings(use_empty=True)
    name = os.path.splitext(os.path.basename(path))[0]
    try:
        import_fbx(path)
    except Exception as e:
        print(f"{name} | IMPORT FAILED: {e}")
        failures += 1
        continue
    meshes = [o for o in bpy.data.objects if o.type == "MESH"]
    if not meshes:
        print(f"{name} | NO MESH IMPORTED")
        failures += 1
        continue
    o = meshes[0]
    me = o.data
    bm = bmesh.new()
    bm.from_mesh(me)
    bm.faces.ensure_lookup_table()
    uv = bm.loops.layers.uv.active
    open_edges = sum(1 for e in bm.edges if len(e.link_faces) != 2)
    ratios, lo, hi = [], 1e9, -1e9
    if uv:
        for f in bm.faces:
            pts = [l[uv].uv for l in f.loops]
            for p in pts:
                lo, hi = min(lo, p.x, p.y), max(hi, p.x, p.y)
            area3 = f.calc_area()
            if area3 < 1e-5:
                continue
            area2 = abs(sum((pts[i - 1]).cross(pts[i]) for i in range(len(pts)))) * 0.5
            ratios.append(area2 / area3)
    ratios.sort()
    # The atlas size is a power of two, so the absolute density can be recovered from the ratio.
    density = "n/a"
    if ratios:
        med = ratios[len(ratios) // 2]
        atlas = 2 ** round(math.log2(PX_PER_M / math.sqrt(med)))
        density = f"{math.sqrt(med) * atlas:.1f} (atlas {atlas})"
    d = o.dimensions * o.matrix_world.to_scale().length / math.sqrt(3)
    isl = islands(bm, uv) if uv else 0
    print(f"{name} | {o.dimensions.x:.3f} x {o.dimensions.y:.3f} x {o.dimensions.z:.3f} scale {o.scale.x:.3f} | {len(me.vertices)} {sum(1 for p in me.polygons if p.loop_total == 4)}+{sum(1 for p in me.polygons if p.loop_total == 3)} | {open_edges} | {len(me.uv_layers)} {isl} | {lo:.3f}..{hi:.3f} | {density}")
    if not uv or open_edges:
        failures += 1
    bm.free()
    if check_bones(name):
        failures += 1
print(f"BLENDER CHECK: {failures} files with problems")
