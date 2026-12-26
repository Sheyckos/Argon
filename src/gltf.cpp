// Minimal binary glTF writer: positions, normals, UVs and indices. Z-up input becomes glTF's Y-up.
#include "mesher.h"
#include <cstdio>
#include <cstring>

namespace anvil {

bool writeGlb(const GameMesh& m, const std::string& path, std::string* error) {
    if (!m.ok || m.verts.empty()) { if (error) *error = "There is no valid mesh to export."; return false; }
    const size_t nv = m.verts.size();
    std::vector<float> pos(nv * 3), nor(nv * 3), uv(nv * 2);
    float lo[3] = {1e30f, 1e30f, 1e30f}, hi[3] = {-1e30f, -1e30f, -1e30f};
    for (size_t i = 0; i < nv; ++i) {
        const Vert& v = m.verts[i];
        float p[3] = {(float)v.p[0], (float)v.p[2], (float)-v.p[1]};
        float n[3] = {(float)v.n[0], (float)v.n[2], (float)-v.n[1]};
        for (int k = 0; k < 3; ++k) {
            pos[i * 3 + k] = p[k];
            nor[i * 3 + k] = n[k];
            if (p[k] < lo[k]) lo[k] = p[k];
            if (p[k] > hi[k]) hi[k] = p[k];
        }
        uv[i * 2] = (float)v.uv[0];
        uv[i * 2 + 1] = (float)v.uv[1];
    }
    const size_t bPos = nv * 12, bNor = nv * 12, bUv = nv * 8, bIdx = m.idx.size() * 4;
    const size_t bin = bPos + bNor + bUv + bIdx;
    char json[2048];
    int n = std::snprintf(json, sizeof(json),
        "{\"asset\":{\"version\":\"2.0\",\"generator\":\"Argon\"},\"scene\":0,\"scenes\":[{\"nodes\":[0]}],\"nodes\":[{\"mesh\":0,\"name\":\"part\"}],"
        "\"meshes\":[{\"primitives\":[{\"attributes\":{\"POSITION\":0,\"NORMAL\":1,\"TEXCOORD_0\":2},\"indices\":3}]}],"
        "\"buffers\":[{\"byteLength\":%zu}],\"bufferViews\":["
        "{\"buffer\":0,\"byteOffset\":0,\"byteLength\":%zu},{\"buffer\":0,\"byteOffset\":%zu,\"byteLength\":%zu},"
        "{\"buffer\":0,\"byteOffset\":%zu,\"byteLength\":%zu},{\"buffer\":0,\"byteOffset\":%zu,\"byteLength\":%zu}],"
        "\"accessors\":[{\"bufferView\":0,\"componentType\":5126,\"count\":%zu,\"type\":\"VEC3\",\"min\":[%f,%f,%f],\"max\":[%f,%f,%f]},"
        "{\"bufferView\":1,\"componentType\":5126,\"count\":%zu,\"type\":\"VEC3\"},"
        "{\"bufferView\":2,\"componentType\":5126,\"count\":%zu,\"type\":\"VEC2\"},"
        "{\"bufferView\":3,\"componentType\":5125,\"count\":%zu,\"type\":\"SCALAR\"}]}",
        bin, bPos, bPos, bNor, bPos + bNor, bUv, bPos + bNor + bUv, bIdx, nv, lo[0], lo[1], lo[2], hi[0], hi[1], hi[2], nv, nv, m.idx.size());
    std::string js(json, n);
    while (js.size() % 4) js.push_back(' ');
    FILE* f = std::fopen(path.c_str(), "wb");
    if (!f) { if (error) *error = "Could not open " + path + " for writing."; return false; }
    uint32_t header[3] = {0x46546C67u, 2u, (uint32_t)(12 + 8 + js.size() + 8 + bin)};
    uint32_t jsHead[2] = {(uint32_t)js.size(), 0x4E4F534Au};
    uint32_t binHead[2] = {(uint32_t)bin, 0x004E4942u};
    std::fwrite(header, 4, 3, f);
    std::fwrite(jsHead, 4, 2, f);
    std::fwrite(js.data(), 1, js.size(), f);
    std::fwrite(binHead, 4, 2, f);
    std::fwrite(pos.data(), 1, bPos, f);
    std::fwrite(nor.data(), 1, bNor, f);
    std::fwrite(uv.data(), 1, bUv, f);
    std::fwrite(m.idx.data(), 1, bIdx, f);
    bool ok = std::ferror(f) == 0;
    std::fclose(f);
    if (!ok && error) *error = "Writing " + path + " failed.";
    return ok;
}

} // namespace anvil
