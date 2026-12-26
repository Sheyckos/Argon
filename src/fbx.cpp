// Binary FBX 7.4 writer. Vertices are welded so the mesh stays connected in Blender;
// normals and UVs are stored per face corner, which keeps hard edges and UV seams intact.
#include "mesher.h"
#include <gp_Trsf.hxx>
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <filesystem>
#include <map>

namespace anvil {
namespace {

struct W {
    std::vector<unsigned char> d;
    void raw(const void* p, size_t n) { const unsigned char* c = (const unsigned char*)p; d.insert(d.end(), c, c + n); }
    template <class T> void val(T v) { raw(&v, sizeof(T)); }
    void patch32(size_t at, uint32_t v) { std::memcpy(d.data() + at, &v, 4); }
};

// A property is pre-encoded, including its type code.
struct Prop { std::vector<unsigned char> b; };
template <class T> Prop scalar(char code, T v) { W w; w.val(code); w.val(v); return {w.d}; }
Prop I(int32_t v) { return scalar('I', v); }
Prop L(int64_t v) { return scalar('L', v); }
Prop D(double v) { return scalar('D', v); }
Prop S(const std::string& s) { W w; w.val('S'); w.val((uint32_t)s.size()); w.raw(s.data(), s.size()); return {w.d}; }
template <class T> Prop arr(char code, const std::vector<T>& v) {
    W w; w.val(code); w.val((uint32_t)v.size()); w.val((uint32_t)0); w.val((uint32_t)(v.size() * sizeof(T)));
    if (!v.empty()) w.raw(v.data(), v.size() * sizeof(T));
    return {w.d};
}

struct Node {
    std::string name;
    std::vector<Prop> props;
    std::vector<Node> kids;
    Node& add(const std::string& n, std::vector<Prop> p = {}) { kids.push_back({n, std::move(p), {}}); return kids.back(); }
};

void writeNull(W& w) { for (int i = 0; i < 13; ++i) w.val((unsigned char)0); }

void writeNode(W& w, const Node& n) {
    size_t head = w.d.size();
    w.val((uint32_t)0);
    w.val((uint32_t)n.props.size());
    w.val((uint32_t)0);
    w.val((unsigned char)n.name.size());
    w.raw(n.name.data(), n.name.size());
    size_t start = w.d.size();
    for (const Prop& p : n.props) w.raw(p.b.data(), p.b.size());
    w.patch32(head + 8, (uint32_t)(w.d.size() - start));
    for (const Node& k : n.kids) writeNode(w, k);
    if (!n.kids.empty()) writeNull(w);
    w.patch32(head, (uint32_t)w.d.size());
}

void p70(Node& props, const std::string& name, const std::string& type, const std::string& sub, Prop value) {
    props.add("P", {S(name), S(type), S(sub), S(""), std::move(value)});
}
} // namespace

bool writeFbx(const GameMesh& m, const std::string& path, std::string* error, bool quads, const FbxTextures* textures) {
    if (!m.ok || m.verts.empty()) { if (error) *error = "There is no valid mesh to export."; return false; }

    // An assembly with mates gets bones: each corner goes wholly to the bone of its face's component. Corners of two
    // bones never weld, so parts that touch come apart when they move.
    const std::vector<SkeletonBone>& bones = m.skeleton.bones;
    // Nor do a surface body's and what it lies on: joined, their edges would have more than two faces.
    std::vector<int> faceBone(m.faces.size(), 0), vertBone(m.verts.size(), 0), vertSheet(m.verts.size(), 0);
    for (size_t f = 0; f < m.faces.size() && !bones.empty(); ++f) {
        const auto it = m.skeleton.boneOf.find(m.faces[f].root.substr(0, m.faces[f].root.find('/')));
        if (it != m.skeleton.boneOf.end()) faceBone[f] = it->second;
    }
    auto carry = [&](const uint32_t* v, size_t n, int face) {
        if (face >= 0 && face < (int)faceBone.size()) for (size_t k = 0; k < n; ++k) { vertBone[v[k]] = faceBone[face]; vertSheet[v[k]] = m.faces[face].sheet; }
    };
    for (size_t t = 0; t < m.idx.size() / 3 && t < m.triFace.size(); ++t) carry(&m.idx[t * 3], 3, m.triFace[t]);
    for (const Poly& p : m.polys) carry(p.v.data(), p.v.size(), p.face);
    std::map<std::tuple<uint32_t, int, int>, int32_t> split; // a vertex two bones' or bodies' faces share: its copy for the other one
    std::vector<std::vector<int32_t>> boneVerts(bones.size());

    std::map<std::array<long long, 5>, int> weld;
    std::vector<double> positions;
    std::vector<int32_t> remap(m.verts.size());
    for (size_t i = 0; i < m.verts.size(); ++i) {
        const Vert& v = m.verts[i];
        std::array<long long, 5> k{std::llround(v.p[0] * 1e6), std::llround(v.p[1] * 1e6), std::llround(v.p[2] * 1e6), vertBone[i], vertSheet[i]};
        auto it = weld.find(k);
        if (it == weld.end()) {
            int id = (int)weld.size();
            weld[k] = id;
            positions.insert(positions.end(), {v.p[0], v.p[1], v.p[2]});
            remap[i] = id;
            if (!bones.empty()) boneVerts[vertBone[i]].push_back(id);
        } else remap[i] = it->second;
    }
    std::vector<int32_t> polys, uvIndex, polyMaterial;
    std::vector<double> normals, uvs;
    for (const Vert& v : m.verts) { uvs.push_back(v.uv[0]); uvs.push_back(v.uv[1]); }
    // One material slot per name, in the order they first appear, so the same part exports them the same way.
    std::vector<Material> materials;
    auto slotOf = [&](int face) {
        const Material& mat = face >= 0 && face < (int)m.faces.size() && !m.faces[face].material.name.empty() ? m.faces[face].material : defaultMaterial();
        for (size_t i = 0; i < materials.size(); ++i) if (materials[i].name == mat.name) return (int32_t)i;
        materials.push_back(mat);
        return (int32_t)materials.size() - 1;
    };
    auto idOf = [&](uint32_t vi, int face) {
        const int bone = face >= 0 && face < (int)faceBone.size() ? faceBone[face] : vertBone[vi];
        const int sheet = face >= 0 && face < (int)m.faces.size() ? m.faces[face].sheet : vertSheet[vi];
        if (bone == vertBone[vi] && sheet == vertSheet[vi]) return remap[vi];
        const auto [it, fresh] = split.insert({{vi, bone, sheet}, (int32_t)(positions.size() / 3)});
        if (fresh) {
            positions.insert(positions.end(), {m.verts[vi].p[0], m.verts[vi].p[1], m.verts[vi].p[2]});
            if (!bones.empty()) boneVerts[bone].push_back(it->second);
        }
        return it->second;
    };
    auto emit = [&](const uint32_t* corners, int count, int face) {
        // Corners that merged while welding would make an invalid polygon.
        std::vector<uint32_t> kept(count);
        int n = 0;
        for (int k = 0; k < count; ++k) {
            uint32_t vi = corners[k];
            bool dup = false;
            for (int q = 0; q < n; ++q) if (idOf(kept[q], face) == idOf(vi, face)) dup = true;
            if (!dup) kept[n++] = vi;
        }
        if (n < 3) return;
        polyMaterial.push_back(slotOf(face));
        for (int k = 0; k < n; ++k) {
            uint32_t vi = kept[k];
            polys.push_back(k == n - 1 ? ~idOf(vi, face) : idOf(vi, face)); // a negated index closes the polygon
            uvIndex.push_back((int32_t)vi);
            normals.insert(normals.end(), {m.verts[vi].n[0], m.verts[vi].n[1], m.verts[vi].n[2]});
        }
    };
    if (quads && !m.polys.empty()) {
        for (const Poly& p : m.polys) emit(p.v.data(), p.n, p.face);
    } else {
        for (size_t t = 0; t < m.idx.size() / 3; ++t) emit(&m.idx[t * 3], 3, t < m.triFace.size() ? m.triFace[t] : -1);
    }
    if (materials.empty()) materials.push_back(defaultMaterial());

    const int64_t geomId = 1000001, modelId = 1000002, materialId0 = 2000001, textureId0 = 3000001, videoId0 = 4000001,
                  boneId0 = 5000001, boneAttrId0 = 6000001, skinId = 7000001, clusterId0 = 8000001, poseId = 9000001;
    // Baked maps, each linked to every material that uses nodes, under the property Blender's importer reads it from.
    struct Map { std::string file, property, name; };
    std::vector<Map> maps;
    bool anyNodes = false;
    for (const Material& mtl : materials) anyNodes = anyNodes || !mtl.graph.empty();
    const bool everyMaterial = textures && textures->everyMaterial;
    if (textures && (anyNodes || everyMaterial)) {
        const std::pair<const std::string*, const char*> all[] = {{&textures->baseColor, "DiffuseColor"}, {&textures->metallic, "ReflectionFactor"},
                                                                  {&textures->roughness, "ShininessExponent"}, {&textures->emission, "EmissiveColor"},
                                                                  {&textures->normal, "NormalMap"}};
        for (const auto& [file, property] : all) if (!file->empty()) maps.push_back({*file, property, std::filesystem::path(*file).stem().string()});
    }
    Node root;
    {
        Node& h = root.add("FBXHeaderExtension");
        h.add("FBXHeaderVersion", {I(1003)});
        h.add("FBXVersion", {I(7400)});
        h.add("Creator", {S("Argon")});
    }
    {
        Node& g = root.add("GlobalSettings");
        g.add("Version", {I(1000)});
        Node& p = g.add("Properties70");
        p70(p, "UpAxis", "int", "Integer", I(2));
        p70(p, "UpAxisSign", "int", "Integer", I(1));
        p70(p, "FrontAxis", "int", "Integer", I(1));
        p70(p, "FrontAxisSign", "int", "Integer", I(-1));
        p70(p, "CoordAxis", "int", "Integer", I(0));
        p70(p, "CoordAxisSign", "int", "Integer", I(1));
        p70(p, "OriginalUpAxis", "int", "Integer", I(2));
        p70(p, "OriginalUpAxisSign", "int", "Integer", I(1));
        p70(p, "UnitScaleFactor", "double", "Number", D(100.0)); // one unit is one meter
        p70(p, "OriginalUnitScaleFactor", "double", "Number", D(100.0));
    }
    {
        Node& d = root.add("Definitions");
        d.add("Version", {I(100)});
        d.add("Count", {I((maps.empty() ? 3 : 5) + (bones.empty() ? 0 : 3))});
        d.add("ObjectType", {S("Model")}).add("Count", {I(1 + (int32_t)bones.size())});
        if (!bones.empty()) {
            d.add("ObjectType", {S("NodeAttribute")}).add("Count", {I((int32_t)bones.size())});
            d.add("ObjectType", {S("Deformer")}).add("Count", {I(1 + (int32_t)bones.size())});
            d.add("ObjectType", {S("Pose")}).add("Count", {I(1)});
        }
        d.add("ObjectType", {S("Geometry")}).add("Count", {I(1)});
        d.add("ObjectType", {S("Material")}).add("Count", {I((int32_t)materials.size())});
        if (!maps.empty()) {
            d.add("ObjectType", {S("Texture")}).add("Count", {I((int32_t)maps.size())});
            d.add("ObjectType", {S("Video")}).add("Count", {I((int32_t)maps.size())});
        }
    }
    {
        Node& o = root.add("Objects");
        std::string geomName("part\0\1Geometry", 14), modelName("part\0\1Model", 11);
        Node& g = o.add("Geometry", {L(geomId), S(geomName), S("Mesh")});
        g.add("Vertices", {arr('d', positions)});
        g.add("PolygonVertexIndex", {arr('i', polys)});
        g.add("GeometryVersion", {I(124)});
        Node& ln = g.add("LayerElementNormal", {I(0)});
        ln.add("Version", {I(102)});
        ln.add("Name", {S("")});
        ln.add("MappingInformationType", {S("ByPolygonVertex")});
        ln.add("ReferenceInformationType", {S("Direct")});
        ln.add("Normals", {arr('d', normals)});
        Node& lu = g.add("LayerElementUV", {I(0)});
        lu.add("Version", {I(101)});
        lu.add("Name", {S("UVMap")});
        lu.add("MappingInformationType", {S("ByPolygonVertex")});
        lu.add("ReferenceInformationType", {S("IndexToDirect")});
        lu.add("UV", {arr('d', uvs)});
        lu.add("UVIndex", {arr('i', uvIndex)});
        Node& lm = g.add("LayerElementMaterial", {I(0)});
        lm.add("Version", {I(101)});
        lm.add("Name", {S("")});
        lm.add("MappingInformationType", {S("ByPolygon")});
        lm.add("ReferenceInformationType", {S("IndexToDirect")});
        lm.add("Materials", {arr('i', polyMaterial)});
        Node& layer = g.add("Layer", {I(0)});
        layer.add("Version", {I(100)});
        Node& a = layer.add("LayerElement");
        a.add("Type", {S("LayerElementNormal")});
        a.add("TypedIndex", {I(0)});
        Node& b = layer.add("LayerElement");
        b.add("Type", {S("LayerElementUV")});
        b.add("TypedIndex", {I(0)});
        Node& mt = layer.add("LayerElement");
        mt.add("Type", {S("LayerElementMaterial")});
        mt.add("TypedIndex", {I(0)});
        Node& mo = o.add("Model", {L(modelId), S(modelName), S("Mesh")});
        mo.add("Version", {I(232)});
        mo.add("Properties70");
        mo.add("Culling", {S("CullingOff")});
        for (size_t i = 0; i < materials.size(); ++i) {
            const Material& mtl = materials[i];
            std::string name = mtl.name + std::string("\0\1Material", 10);
            Node& mat = o.add("Material", {L(materialId0 + (int64_t)i), S(name), S("")});
            mat.add("Version", {I(102)});
            mat.add("ShadingModel", {S("phong")});
            mat.add("MultiLayer", {I(0)});
            Node& mp = mat.add("Properties70");
            // The values in the form Blender's importer reads back into its Principled BSDF: metallic from
            // ReflectionFactor, roughness = 1 - sqrt(Shininess) / 10, specular = 2 x SpecularFactor, alpha = 1 - TransparencyFactor.
            p70(mp, "DiffuseColor", "Color", "", D(mtl.color[0]));
            mp.kids.back().props.push_back(D(mtl.color[1]));
            mp.kids.back().props.push_back(D(mtl.color[2]));
            p70(mp, "ReflectionFactor", "double", "Number", D(mtl.metallic));
            const double gloss = 10 * (1 - std::clamp(mtl.roughness, 0.0, 1.0));
            p70(mp, "Shininess", "double", "Number", D(gloss * gloss));
            p70(mp, "ShininessExponent", "double", "Number", D(gloss * gloss));
            p70(mp, "SpecularFactor", "double", "Number", D(mtl.specular / 2));
            const double clear = std::min(mtl.transparency, 0.9); // fully clear glass would import as an invisible material
            p70(mp, "TransparencyFactor", "double", "Number", D(clear));
            p70(mp, "Opacity", "double", "Number", D(1 - clear)); // read when TransparencyFactor is 0 or 1
            p70(mp, "IOR", "double", "Number", D(mtl.ior)); // not read by Blender, but kept for engines that do
        }
        if (!bones.empty()) {
            auto triple = [](Node& props, const std::string& name, const gp_XYZ& v) {
                p70(props, name, name, "", D(v.X()));
                props.kids.back().props.push_back(D(v.Y()));
                props.kids.back().props.push_back(D(v.Z()));
            };
            auto matrix = [](const gp_Trsf& t) { // columns one after another, the move last
                std::vector<double> d;
                for (int c = 1; c <= 4; ++c) for (int r = 1; r <= 4; ++r) d.push_back(r <= 3 ? t.Value(r, c) : c == 4 ? 1.0 : 0.0);
                return arr('d', d);
            };
            auto world = [&](int i) {
                const auto& a = bones[i].at;
                gp_Trsf t;
                t.SetValues(a[0], a[1], a[2], a[3], a[4], a[5], a[6], a[7], a[8], a[9], a[10], a[11]);
                return t;
            };
            Node& skin = o.add("Deformer", {L(skinId), S(std::string("part\0\1Deformer", 14)), S("Skin")});
            skin.add("Version", {I(101)});
            skin.add("Link_DeformAcuracy", {D(50.0)});
            Node pose{"Pose", {L(poseId), S(std::string("pose\0\1Pose", 10)), S("BindPose")}, {}};
            pose.add("Type", {S("BindPose")});
            pose.add("Version", {I(100)});
            pose.add("NbPoseNodes", {I(1 + (int32_t)bones.size())});
            auto inPose = [&](int64_t id, const gp_Trsf& at) {
                Node& n = pose.add("PoseNode");
                n.add("Node", {L(id)});
                n.add("Matrix", {matrix(at)});
            };
            inPose(modelId, gp_Trsf());
            for (int i = 0; i < (int)bones.size(); ++i) {
                const std::string& name = bones[i].name;
                const gp_Trsf at = world(i), local = bones[i].parent < 0 ? at : world(bones[i].parent).Inverted() * at;
                Node& na = o.add("NodeAttribute", {L(boneAttrId0 + i), S(name + std::string("\0\1NodeAttribute", 15)), S("LimbNode")});
                na.add("TypeFlags", {S("Skeleton")});
                Node& bo = o.add("Model", {L(boneId0 + i), S(name + std::string("\0\1Model", 7)), S("LimbNode")});
                bo.add("Version", {I(232)});
                Node& bp = bo.add("Properties70");
                // The turn as FBX reads it: degrees about X, then Y, then Z.
                const double sy = std::clamp(-local.Value(3, 1), -1.0, 1.0), deg = 180 / 3.14159265358979323846;
                const bool level = std::abs(sy) < 1 - 1e-12; // else X and Z turn about one line, and X does it all
                const gp_XYZ turn(level ? std::atan2(local.Value(3, 2), local.Value(3, 3)) : std::atan2(-local.Value(2, 3), local.Value(2, 2)),
                                  std::asin(sy), level ? std::atan2(local.Value(2, 1), local.Value(1, 1)) : 0.0);
                triple(bp, "Lcl Translation", local.TranslationPart());
                triple(bp, "Lcl Rotation", turn * deg);
                triple(bp, "Lcl Scaling", gp_XYZ(1, 1, 1));
                Node& cl = o.add("Deformer", {L(clusterId0 + i), S(name + std::string("\0\1SubDeformer", 13)), S("Cluster")});
                cl.add("Version", {I(100)});
                cl.add("UserData", {S(""), S("")});
                if (!boneVerts[i].empty()) {
                    cl.add("Indexes", {arr('i', boneVerts[i])});
                    cl.add("Weights", {arr('d', std::vector<double>(boneVerts[i].size(), 1.0))});
                }
                cl.add("Transform", {matrix(at.Inverted())});
                cl.add("TransformLink", {matrix(at)});
                inPose(boneId0 + i, at);
            }
            o.kids.push_back(std::move(pose));
        }
        const std::string folder = std::filesystem::path(path).parent_path().string();
        for (size_t i = 0; i < maps.size(); ++i) {
            const std::string full = (std::filesystem::path(folder) / maps[i].file).string();
            Node& tx = o.add("Texture", {L(textureId0 + (int64_t)i), S(maps[i].name + std::string("\0\1Texture", 9)), S("")});
            tx.add("Type", {S("TextureVideoClip")});
            tx.add("Version", {I(202)});
            tx.add("TextureName", {S(maps[i].name + std::string("\0\1Texture", 9))});
            tx.add("Media", {S(maps[i].name + std::string("\0\1Video", 7))});
            tx.add("FileName", {S(full)});
            tx.add("RelativeFilename", {S(maps[i].file)});
            Node& vd = o.add("Video", {L(videoId0 + (int64_t)i), S(maps[i].name + std::string("\0\1Video", 7)), S("Clip")});
            vd.add("Type", {S("Clip")});
            vd.add("Filename", {S(full)});
            vd.add("RelativeFilename", {S(maps[i].file)});
        }
    }
    {
        Node& c = root.add("Connections");
        c.add("C", {S("OO"), L(geomId), L(modelId)});
        c.add("C", {S("OO"), L(modelId), L(0)});
        if (!bones.empty()) c.add("C", {S("OO"), L(skinId), L(geomId)});
        for (int i = 0; i < (int)bones.size(); ++i) {
            c.add("C", {S("OO"), L(boneAttrId0 + i), L(boneId0 + i)});
            c.add("C", {S("OO"), L(boneId0 + i), L(bones[i].parent < 0 ? 0 : boneId0 + bones[i].parent)});
            c.add("C", {S("OO"), L(clusterId0 + i), L(skinId)});
            c.add("C", {S("OO"), L(boneId0 + i), L(clusterId0 + i)});
        }
        for (size_t i = 0; i < materials.size(); ++i) c.add("C", {S("OO"), L(materialId0 + (int64_t)i), L(modelId)});
        for (size_t k = 0; k < maps.size(); ++k) {
            c.add("C", {S("OO"), L(videoId0 + (int64_t)k), L(textureId0 + (int64_t)k)});
            for (size_t i = 0; i < materials.size(); ++i)
                if (everyMaterial || !materials[i].graph.empty()) c.add("C", {S("OP"), L(textureId0 + (int64_t)k), L(materialId0 + (int64_t)i), S(maps[k].property)});
        }
    }

    W w;
    w.raw("Kaydara FBX Binary  \0\x1a\0", 23);
    w.val((uint32_t)7400);
    for (const Node& n : root.kids) writeNode(w, n);
    writeNull(w);
    // Standard footer: fixed id, padding, version, and closing magic.
    static const unsigned char footerId[16] = {0xfa, 0xbc, 0xab, 0x09, 0xd0, 0xc8, 0xd4, 0x66, 0xb1, 0x76, 0xfb, 0x83, 0x1c, 0xf7, 0x26, 0x7e};
    static const unsigned char footerMagic[16] = {0xf8, 0x5a, 0x8c, 0x6a, 0xde, 0xf5, 0xd9, 0x7e, 0xec, 0xe9, 0x0c, 0xe3, 0x75, 0x8f, 0x29, 0x0b};
    w.raw(footerId, 16);
    w.val((uint32_t)0);
    while (w.d.size() % 16) w.val((unsigned char)0);
    w.val((uint32_t)7400);
    for (int i = 0; i < 120; ++i) w.val((unsigned char)0);
    w.raw(footerMagic, 16);

    FILE* f = std::fopen(path.c_str(), "wb");
    if (!f) { if (error) *error = "Could not open " + path + " for writing."; return false; }
    bool ok = std::fwrite(w.d.data(), 1, w.d.size(), f) == w.d.size();
    std::fclose(f);
    if (!ok && error) *error = "Writing " + path + " failed.";
    return ok;
}

} // namespace anvil
