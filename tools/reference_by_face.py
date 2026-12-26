# Where the user's edited mesh differs from Argon's, face by face: for each Argon face, its polygons against the user's
# polygons whose centre lies on it, with how many changed and how many corners sit on vertices Argon doesn't have.
# The user's mesh is the object named 'part'; Argon's comes from `argon_tests --polys <part.anv> <polys.txt>`.
# blender -b <ref.blend> --factory-startup --python tools/reference_by_face.py -- <polys.txt> <out.txt>
import bpy, sys, re
import mathutils
from mathutils.bvhtree import BVHTree
from mathutils.kdtree import KDTree
from collections import Counter, defaultdict

polys_path, out_path = sys.argv[sys.argv.index('--') + 1:][:2]
ob = bpy.data.objects['part']
me = ob.data
mw = ob.matrix_world
U = [mw @ v.co for v in me.vertices]
Upolys = [list(p.vertices) for p in me.polygons]

Araw = []
for line in open(polys_path):
    parts = line.rstrip('\n').split('\t')
    n = int(parts[1])
    Araw.append((parts[0], [mathutils.Vector(tuple(map(float, s.split()))) for s in parts[2:2 + n]]))
allc = [c for _, cs in Araw for c in cs]
kdall = KDTree(len(allc))
for i, c in enumerate(allc):
    kdall.insert(c, i)
kdall.balance()
rep = [-1] * len(allc)
pts = []
for i, c in enumerate(allc):
    if rep[i] >= 0:
        continue
    idx = len(pts)
    pts.append(c)
    for (co, j, d) in kdall.find_range(c, 1e-7):
        if rep[j] < 0:
            rep[j] = idx
Apolys = []
k = 0
for fid, cs in Araw:
    Apolys.append((fid, [rep[k + t] for t in range(len(cs))]))
    k += len(cs)
kdp = KDTree(len(pts))
for i, p in enumerate(pts):
    kdp.insert(p, i)
kdp.balance()
umap = []
for v in U:
    co, i, d = kdp.find(v)
    umap.append(i if d is not None and d < 2e-6 else -1)
Akeys = {}
for j, (fid, vs) in enumerate(Apolys):
    Akeys.setdefault(frozenset(vs), []).append(j)
Umatch = [None] * len(Upolys)
for i, vs in enumerate(Upolys):
    m = [umap[v] for v in vs]
    if -1 not in m and frozenset(m) in Akeys:
        Umatch[i] = Akeys[frozenset(m)][0]
Amatched = set(j for j in Umatch if j is not None)

bvh = BVHTree.FromPolygons(pts, [vs for _, vs in Apolys], all_triangles=False, epsilon=0.0)
def faceOf(i):
    c = sum((U[v] for v in Upolys[i]), mathutils.Vector()) / len(Upolys[i])
    loc, nrm, idx, d = bvh.find_nearest(c)
    return Apolys[idx][0], d

def base(fid):
    return re.sub(r'circularpattern\d+/\d+/', '', fid)

per = defaultdict(lambda: {'a': Counter(), 'u': Counter(), 'aun': 0, 'uun': 0, 'unew': 0, 'far': 0.0})
for j, (fid, vs) in enumerate(Apolys):
    per[fid]['a'][len(vs)] += 1
    if j not in Amatched:
        per[fid]['aun'] += 1
for i, vs in enumerate(Upolys):
    fid, d = faceOf(i)
    per[fid]['u'][len(vs)] += 1
    if Umatch[i] is None:
        per[fid]['uun'] += 1
    per[fid]['unew'] += sum(1 for v in vs if umap[v] < 0)
    per[fid]['far'] = max(per[fid]['far'], d)

with open(out_path, 'w') as f:
    for fid in sorted(per, key=lambda x: (base(x), x)):
        r = per[fid]
        if r['aun'] == 0 and r['uun'] == 0:
            continue
        a = ' '.join(f'{n}x{c}' for n, c in sorted(r['a'].items()))
        u = ' '.join(f'{n}x{c}' for n, c in sorted(r['u'].items()))
        f.write(f"{fid}\n   anvil {a}  ({r['aun']} changed)\n   user  {u}  ({r['uun']} changed, {r['unew']} corners on new vertices, centre off by {r['far']*1000:.3f} mm)\n")
print('DONE')
