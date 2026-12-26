# How close a mesh is to the user's reference: edges in common (endpoints within 0.05 mm), and polygon sizes.
# Usage: blender -b reference.blend --python compare_edges.py -- <ours.fbx>
import bpy, bmesh, sys
from collections import Counter

argv = sys.argv[sys.argv.index("--") + 1:]
ref = [o for o in bpy.data.objects if o.type == 'MESH'][0]

def edges_of(ob):
    bm = bmesh.new(); bm.from_mesh(ob.data); bm.transform(ob.matrix_world)
    key = lambda co: (round(co.x / 5e-5), round(co.y / 5e-5), round(co.z / 5e-5))
    es = set()
    for e in bm.edges:
        a, b = key(e.verts[0].co), key(e.verts[1].co)
        es.add((min(a, b), max(a, b)))
    sizes = Counter(min(len(f.verts), 9) for f in bm.faces)
    bm.free()
    return es, sizes

ref_edges, ref_sizes = edges_of(ref)
before = set(bpy.data.objects)
bpy.ops.import_scene.fbx(filepath=argv[0])
ours = [o for o in bpy.data.objects if o not in before and o.type == 'MESH'][0]
our_edges, our_sizes = edges_of(ours)
common = len(ref_edges & our_edges)
print("REF  edges %d  polys %s" % (len(ref_edges), dict(sorted(ref_sizes.items()))))
print("OURS edges %d  polys %s" % (len(our_edges), dict(sorted(our_sizes.items()))))
print("MATCH %d of the reference's edges are in ours (%.1f%%); %d of ours are extra (%.1f%%)" % (
    common, 100.0 * common / max(1, len(ref_edges)), len(our_edges) - common, 100.0 * (len(our_edges) - common) / max(1, len(our_edges))))
