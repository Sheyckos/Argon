#include "render.h"
#include "denoise.h"
#include "gpu.h"
#include <windows.h>
#include <GL/gl.h>
#include <wincodec.h>
#include "shading.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstring>
#include <numeric>

namespace anvil {

bool TraceMaterial::operator==(const TraceMaterial& o) const {
    return std::memcmp(color, o.color, sizeof color) == 0 && metallic == o.metallic && roughness == o.roughness && specular == o.specular && ior == o.ior &&
           transmission == o.transmission && graph == o.graph;
}
bool TraceView::operator==(const TraceView& o) const {
    return std::memcmp(eye, o.eye, sizeof eye) == 0 && std::memcmp(right, o.right, sizeof right) == 0 && std::memcmp(up, o.up, sizeof up) == 0 &&
           std::memcmp(back, o.back, sizeof back) == 0 && tanHalf == o.tanHalf && orthoHalf == o.orthoHalf && width == o.width && height == o.height &&
           showEnvironment == o.showEnvironment && bgTanHalf == o.bgTanHalf && maxBounces == o.maxBounces &&
           std::memcmp(envTurn, o.envTurn, sizeof envTurn) == 0 && std::memcmp(&ground, &o.ground, sizeof ground) == 0;
}

namespace {
// What OpenGL 4.3 adds for compute, loaded from the driver like the rest (gpu.cpp).
struct ComputeFns {
    void (__stdcall* DispatchCompute)(unsigned, unsigned, unsigned) = nullptr;
    void (__stdcall* BindBufferBase)(unsigned, unsigned, unsigned) = nullptr;
    void (__stdcall* BindImageTexture)(unsigned, unsigned, int, unsigned char, int, unsigned, unsigned) = nullptr;
    void (__stdcall* MemoryBarrier)(unsigned) = nullptr;
    void (__stdcall* DeleteProgram)(unsigned) = nullptr;
    void (__stdcall* GetBufferSubData)(unsigned, std::ptrdiff_t, std::ptrdiff_t, void*) = nullptr;
} cx;
const unsigned kComputeShader = 0x91B9, kShaderStorage = 0x90D2, kStaticDraw = 0x88E4, kRgba32f = 0x8814, kReadWrite = 0x88BA;
const unsigned kCompileStatus = 0x8B81, kLinkStatus = 0x8B82;

struct GpuTri { float p0[4], e1[4], e2[4], n0[4], n1[4], n2[4], uva[4], uvb[4]; }; // p0.w: the material, as int bits; uva: corners 0 and 1, uvb: 2
struct GpuNode { float lo[3]; int a; float hi[3]; int count; };    // leaf: count triangles from a; else children this+1 and a
struct GpuMat { float a[4], b[4], c[4]; };                         // a: color, metallic; b: roughness, specular, IOR, transmission; c.x: graph, int bits

// How long work takes on the GPU, by timestamps around it (they may sit inside another timer, unlike an elapsed-time
// query). Read back a few frames later, never waited for.
struct GpuWatch {
    unsigned q[2] = {0, 0};
    bool waiting = false, started = false;
    int units = 0;  // how many samples the measure in flight covers; 0: out of date, dropped
    double ms = 0;  // per unit; 0: not known yet
    void poll();
    void start();
    void stop(int count);
    void forget() { ms = 0; units = 0; }
};

struct State {
    bool tried = false, ready = false;
    unsigned compute = 0, present = 0;
    std::string nodeCode;  // what the compute program was built with
    unsigned nodes = 0, tris = 0, mats = 0, envBuf = 0, params = 0, imgPix = 0, imgInfo = 0;
    float bumpEps = 1e-4f, unitScale = 1;
    float nodeTexel = 0; // a baked texel's width in the part's units, for textures' detail; 0: all of it
    std::vector<float> paramValues;
    unsigned image = 0;
    int imageW = 0, imageH = 0;
    int nodeCount = 0;
    float rayEps = 1e-6f;
    unsigned envTex = 0;
    int envW = 0, envH = 0;
    float envMean = 0;
    bool envSampling = false;
    int samples = 0;
    int lastSpp = 1;          // samples the last frame added: it at most doubles
    GpuWatch traceTime;
    // The denoiser (denoise.h). Its guides are kept only for an image begun with it on (guiding).
    bool denoise = false, guiding = false, onProcessor = false;
    unsigned guide[2] = {0, 0};  // the first surface's normal and color
    int guideW = 0, guideH = 0, cleanW = 0, cleanH = 0;
    unsigned clean = 0;          // the denoised image, of cleanSamples samples (0: none of this image yet)
    int cleanSamples = 0;
    bool cleanBest = false;
    double cleanMs = 0;          // what the last pass took, and when it was
    unsigned long long cleanAt = 0;
    std::string cleanError;      // why it stopped
    TraceView last{};
    bool hasLast = false;
} st;

// --- The BVH: binned SAH, built on the CPU, walked by the shader ---
struct Box {
    float lo[3] = {1e30f, 1e30f, 1e30f}, hi[3] = {-1e30f, -1e30f, -1e30f};
    void add(const float* p) { for (int k = 0; k < 3; ++k) { lo[k] = std::min(lo[k], p[k]); hi[k] = std::max(hi[k], p[k]); } }
    void add(const Box& b) { add(b.lo); add(b.hi); }
    float area() const {
        const float d[3] = {std::max(0.0f, hi[0] - lo[0]), std::max(0.0f, hi[1] - lo[1]), std::max(0.0f, hi[2] - lo[2])};
        return 2 * (d[0] * d[1] + d[1] * d[2] + d[2] * d[0]);
    }
};
struct BvhBuilder {
    const std::vector<Box>& boxes;
    std::vector<std::array<float, 3>> centers;
    std::vector<int>& order;
    std::vector<GpuNode>& nodes;
    int build(int start, int end) {
        const int index = (int)nodes.size();
        nodes.push_back({});
        Box all, mids;
        for (int i = start; i < end; ++i) { all.add(boxes[order[i]]); mids.add(centers[order[i]].data()); }
        GpuNode& here = nodes[index];
        for (int k = 0; k < 3; ++k) { here.lo[k] = all.lo[k]; here.hi[k] = all.hi[k]; }
        const int n = end - start;
        auto leaf = [&] { nodes[index].a = start; nodes[index].count = n; return index; };
        if (n <= 2) return leaf();
        // Each axis cut into bins by the triangles' centers; the cut with the least surface area cost wins.
        const int kBins = 16;
        float bestCost = 1e30f;
        int bestAxis = -1, bestBin = 0;
        for (int axis = 0; axis < 3; ++axis) {
            const float lo = mids.lo[axis], extent = mids.hi[axis] - lo;
            if (!(extent > 0)) continue;
            Box bins[kBins];
            int counts[kBins] = {};
            for (int i = start; i < end; ++i) {
                const int b = std::min(kBins - 1, int((centers[order[i]][axis] - lo) / extent * kBins));
                bins[b].add(boxes[order[i]]);
                ++counts[b];
            }
            float rightArea[kBins];
            int rightCount[kBins];
            Box r;
            int rc = 0;
            for (int b = kBins - 1; b > 0; --b) { r.add(bins[b]); rc += counts[b]; rightArea[b] = r.area(); rightCount[b] = rc; }
            Box l;
            int lc = 0;
            for (int b = 0; b < kBins - 1; ++b) {
                l.add(bins[b]);
                lc += counts[b];
                if (!lc || !rightCount[b + 1]) continue;
                const float cost = l.area() * lc + rightArea[b + 1] * rightCount[b + 1];
                if (cost < bestCost) { bestCost = cost; bestAxis = axis; bestBin = b; }
            }
        }
        const float leafCost = all.area() * n;
        if (n <= 4 && (bestAxis < 0 || bestCost >= leafCost)) return leaf();
        int mid;
        if (bestAxis >= 0) {
            const float lo = mids.lo[bestAxis], extent = mids.hi[bestAxis] - lo;
            mid = int(std::partition(order.begin() + start, order.begin() + end, [&](int t) {
                return std::min(kBins - 1, int((centers[t][bestAxis] - lo) / extent * kBins)) <= bestBin;
            }) - order.begin());
        } else mid = start; // every center at one spot
        if (mid <= start || mid >= end) { // halves by count, along the widest axis
            int axis = 0;
            for (int k = 1; k < 3; ++k) if (mids.hi[k] - mids.lo[k] > mids.hi[axis] - mids.lo[axis]) axis = k;
            mid = start + n / 2;
            std::nth_element(order.begin() + start, order.begin() + mid, order.begin() + end, [&](int a, int b) { return centers[a][axis] < centers[b][axis]; });
        }
        build(start, mid); // index + 1
        const int right = build(mid, end);
        nodes[index].a = right;
        nodes[index].count = 0;
        return index;
    }
};

void upload(unsigned& buffer, const void* data, size_t bytes) {
    static const float none[4] = {0, 0, 0, 0};
    if (!buffer) gl.GenBuffers(1, &buffer);
    gl.BindBuffer(kShaderStorage, buffer);
    gl.BufferData(kShaderStorage, std::ptrdiff_t(bytes ? bytes : sizeof none), bytes ? data : none, kStaticDraw);
    gl.BindBuffer(kShaderStorage, 0);
}

unsigned computeProgram(const char* source, std::string* log) {
    if (const unsigned stored = gpuStoredProgram(source)) return stored;
    const unsigned s = gl.CreateShader(kComputeShader);
    gl.ShaderSource(s, 1, &source, nullptr);
    gl.CompileShader(s);
    int ok = 0;
    gl.GetShaderiv(s, kCompileStatus, &ok);
    if (!ok) {
        char buf[8192] = "";
        gl.GetShaderInfoLog(s, sizeof buf, nullptr, buf);
        if (log) *log += buf;
        gl.DeleteShader(s);
        return 0;
    }
    const unsigned p = gl.CreateProgram();
    gl.AttachShader(p, s);
    gpuKeepable(p);
    gl.LinkProgram(p);
    gl.DeleteShader(s);
    gl.GetProgramiv(p, kLinkStatus, &ok);
    if (!ok) {
        char buf[8192] = "";
        gl.GetProgramInfoLog(p, sizeof buf, nullptr, buf);
        if (log) *log += buf;
        return 0;
    }
    gpuStoreProgram(source, p);
    return p;
}

// The path tracer. One invocation per pixel adds `spp` samples to its running mean. Each path: from the camera, at each
// hit the environment is sampled toward its bright parts (next event estimation) and a direction is chosen from the
// material; both are weighted by multiple importance sampling (power heuristic), so a sharp softbox and a mirror both
// converge. Materials: Lambert diffuse, GGX specular (visible-normal sampling), and rough glass (Walter's microfacet
// refraction), mixed by metallic and transmission as Blender's Principled BSDF does.
const char* const kTraceShader = R"(#version 430
layout(local_size_x = 8, local_size_y = 8) in;
layout(rgba32f, binding = 0) uniform image2D accum;
// The denoiser's guides, means over the samples too, written when guiding is 1: the first surface's normal and color.
layout(rgba32f, binding = 1) uniform image2D guideNormal;
layout(rgba32f, binding = 2) uniform image2D guideColor;
uniform int guiding;
struct Node { vec4 lo; vec4 hi; };
layout(std430, binding = 1) readonly buffer NodeBuf { Node nodes[]; };
struct Tri { vec4 p0; vec4 e1; vec4 e2; vec4 n0; vec4 n1; vec4 n2; vec4 uva; vec4 uvb; };
layout(std430, binding = 2) readonly buffer TriBuf { Tri tris[]; };
struct Mat { vec4 a; vec4 b; vec4 c; };
layout(std430, binding = 3) readonly buffer MatBuf { Mat mats[]; };
layout(std430, binding = 4) readonly buffer EnvBuf { float envData[]; }; // row CDF, each row's CDF, then the cells' weights
layout(std430, binding = 5) readonly buffer ParamBuf { float prm[]; };   // the node inputs' values
layout(std430, binding = 8) readonly buffer ImgPixBuf { uint imgPix[]; }; // Image Texture pixels, RGBA8
layout(std430, binding = 9) readonly buffer ImgInfoBuf { ivec4 imgInfo[]; }; // per image: offset, width, height
// Bump's step and the part's units per meter: nodes see positions in the part's units. nodeTexel: a baked texel's width
// in those units, finer texture detail being left out (fbmCapped); 0 keeps it all, as the bake (never set there) does.
uniform float nodeTexel, bumpEps, unitScale;
uniform sampler2D env;
uniform int envW, envH, envSampling; uniform float envMean;
uniform vec3 eye, camRight, camUp, camBack; uniform float tanHalf, orthoHalf, bgTanHalf;
uniform int sizeX, sizeY, frame, spp, have, maxBounces, showEnv, nodeCount;
uniform float rayEps, clampMax;
const float PI = 3.14159265358979;

uint rngState;
uint pcgNext() { rngState = rngState * 747796405u + 2891336453u; uint w = ((rngState >> ((rngState >> 28u) + 4u)) ^ rngState) * 277803737u; return (w >> 22u) ^ w; }
float rnd() { return float(pcgNext() >> 8) * (1.0 / 16777216.0); }

// The environment, mapped as the raster view's dirUv maps it.
uniform mat3 envTurn;
vec2 dirUv(vec3 d) { d = envTurn * d; float u = length(d.xy) > 1e-7 ? atan(d.y, d.x) / (2.0 * PI) + 0.5 : 0.5; return vec2(u, acos(clamp(d.z, -1.0, 1.0)) / PI); }
vec3 envLight(vec3 d) { return textureLod(env, dirUv(d), 0.0).rgb; }
int interval(int base, int n, float u) {
    int lo = 0, hi = n;
    while (hi - lo > 1) { int mid = (lo + hi) >> 1; if (envData[base + mid] <= u) lo = mid; else hi = mid; }
    return lo;
}
int weightBase() { return (envH + 1) + envH * (envW + 1); }
float envPdf(vec3 d) {
    if (envSampling == 0) return 1.0 / (4.0 * PI);
    vec2 uv = dirUv(d);
    int x = clamp(int(uv.x * float(envW)), 0, envW - 1), y = clamp(int(uv.y * float(envH)), 0, envH - 1);
    return envData[weightBase() + y * envW + x] / envMean / (2.0 * PI * PI * max(sin(uv.y * PI), 1e-6));
}
vec3 sampleEnv(out float pdf) {
    if (envSampling == 0) {
        float z = 1.0 - 2.0 * rnd(), r = sqrt(max(0.0, 1.0 - z * z)), a = 2.0 * PI * rnd();
        pdf = 1.0 / (4.0 * PI);
        return vec3(r * cos(a), r * sin(a), z);
    }
    float u1 = rnd(), u2 = rnd();
    int y = interval(0, envH, u1);
    float c0 = envData[y], c1 = envData[y + 1];
    float v = (float(y) + clamp((u1 - c0) / max(c1 - c0, 1e-12), 0.0, 0.9999)) / float(envH);
    int row = envH + 1 + y * (envW + 1);
    int x = interval(row, envW, u2);
    float d0 = envData[row + x], d1 = envData[row + x + 1];
    float u = (float(x) + clamp((u2 - d0) / max(d1 - d0, 1e-12), 0.0, 0.9999)) / float(envW);
    float theta = v * PI, phi = (u - 0.5) * 2.0 * PI, s = sin(theta);
    pdf = envData[weightBase() + y * envW + x] / envMean / (2.0 * PI * PI * max(s, 1e-6));
    return vec3(s * cos(phi), s * sin(phi), cos(theta)) * envTurn; // turned back: a rotation's transpose undoes it
}

bool boxHit(vec3 lo, vec3 hi, vec3 o, vec3 inv, float tmax, out float tnear) {
    vec3 t0 = (lo - o) * inv, t1 = (hi - o) * inv;
    vec3 a = min(t0, t1), b = max(t0, t1);
    tnear = max(max(a.x, a.y), max(a.z, 0.0));
    return tnear <= min(min(b.x, b.y), min(b.z, tmax));
}
bool triHit(int i, vec3 o, vec3 d, float tmax, out float t, out vec2 bc) {
    vec3 e1 = tris[i].e1.xyz, e2 = tris[i].e2.xyz;
    vec3 p = cross(d, e2);
    float det = dot(e1, p);
    t = 0.0; bc = vec2(0.0);
    if (det == 0.0) return false;
    float inv = 1.0 / det;
    vec3 s = o - tris[i].p0.xyz;
    float u = dot(s, p) * inv;
    if (u < 0.0 || u > 1.0) return false;
    vec3 q = cross(s, e1);
    float v = dot(d, q) * inv;
    if (v < 0.0 || u + v > 1.0) return false;
    t = dot(e2, q) * inv;
    bc = vec2(u, v);
    return t > 0.0 && t < tmax;
}
// The nearest hit (or with anyHit, whether anything is hit) before tmax.
bool trace(vec3 o, vec3 d, float tmax, bool anyHit, out float tBest, out int triBest, out vec2 bcBest) {
    vec3 sd = vec3(abs(d.x) < 1e-12 ? 1e-12 : d.x, abs(d.y) < 1e-12 ? 1e-12 : d.y, abs(d.z) < 1e-12 ? 1e-12 : d.z);
    vec3 inv = 1.0 / sd;
    tBest = tmax; triBest = -1; bcBest = vec2(0.0);
    if (nodeCount == 0) return false;
    int stack[64];
    int sp = 0;
    stack[sp++] = 0;
    while (sp > 0) {
        int ni = stack[--sp];
        float tn;
        if (!boxHit(nodes[ni].lo.xyz, nodes[ni].hi.xyz, o, inv, tBest, tn)) continue;
        int a = floatBitsToInt(nodes[ni].lo.w), count = floatBitsToInt(nodes[ni].hi.w);
        if (count > 0) {
            for (int k = a; k < a + count; ++k) {
                float t; vec2 bc;
                if (triHit(k, o, d, tBest, t, bc)) { tBest = t; triBest = k; bcBest = bc; if (anyHit) return true; }
            }
        } else {
            int l = ni + 1, r = a;
            float tl, tr;
            bool hl = boxHit(nodes[l].lo.xyz, nodes[l].hi.xyz, o, inv, tBest, tl), hr = boxHit(nodes[r].lo.xyz, nodes[r].hi.xyz, o, inv, tBest, tr);
            if (sp > 61) continue; // never in a sane tree
            if (hl && hr) { if (tl < tr) { stack[sp++] = r; stack[sp++] = l; } else { stack[sp++] = l; stack[sp++] = r; } }
            else if (hl) stack[sp++] = l;
            else if (hr) stack[sp++] = r;
        }
    }
    return triBest >= 0;
}
bool occluded(vec3 o, vec3 d) { float t; int i; vec2 bc; return trace(o, d, 1e30, true, t, i, bc); }

void basis(vec3 n, out vec3 t, out vec3 b) {
    float s = n.z >= 0.0 ? 1.0 : -1.0, a = -1.0 / (s + n.z), c = n.x * n.y * a;
    t = vec3(1.0 + s * n.x * n.x * a, s * c, -s * n.x);
    b = vec3(c, s + n.y * n.y * a, -n.y);
}
float lum(vec3 c) { return dot(c, vec3(0.2126, 0.7152, 0.0722)); }
float ggxD(float NdH, float a2) { float d = NdH * NdH * (a2 - 1.0) + 1.0; return a2 / (PI * d * d); }
float smithG1(float NdX, float a2) { NdX = max(NdX, 1e-6); return 2.0 * NdX / (NdX + sqrt(a2 + (1.0 - a2) * NdX * NdX)); }
// Heitz 2018: a microfacet normal seen from V (local, z up), so reflections of a rough surface sample well.
vec3 sampleVndf(vec3 V, float a) {
    vec3 Vh = normalize(vec3(a * V.x, a * V.y, V.z));
    float len2 = Vh.x * Vh.x + Vh.y * Vh.y;
    vec3 T1 = len2 > 0.0 ? vec3(-Vh.y, Vh.x, 0.0) * inversesqrt(len2) : vec3(1.0, 0.0, 0.0);
    vec3 T2 = cross(Vh, T1);
    float r = sqrt(rnd()), phi = 2.0 * PI * rnd();
    float t1 = r * cos(phi), t2 = r * sin(phi), s = 0.5 * (1.0 + Vh.z);
    t2 = (1.0 - s) * sqrt(max(0.0, 1.0 - t1 * t1)) + s * t2;
    vec3 Nh = t1 * T1 + t2 * T2 + sqrt(max(0.0, 1.0 - t1 * t1 - t2 * t2)) * Vh;
    return normalize(vec3(a * Nh.x, a * Nh.y, max(1e-6, Nh.z)));
}
float fresnelDielectric(float cosi, float eta) { // eta: the index on V's side over the other
    float sint2 = eta * eta * (1.0 - cosi * cosi);
    if (sint2 >= 1.0) return 1.0;
    float cost = sqrt(1.0 - sint2);
    float rs = (eta * cosi - cost) / (eta * cosi + cost), rp = (cosi - eta * cost) / (cosi + eta * cost);
    return 0.5 * (rs * rs + rp * rp);
}

// What a node graph works out for a point: a Principled BSDF's inputs.
struct Bsdf { vec3 base; float metal, rough, spec, ior, trans; vec3 emit; vec3 N; };
Bsdf matBsdf(int m) {
    Bsdf b;
    b.base = mats[m].a.rgb; b.metal = mats[m].a.w;
    b.rough = mats[m].b.x; b.spec = mats[m].b.y; b.ior = mats[m].b.z; b.trans = mats[m].b.w;
    b.emit = vec3(0.0); b.N = vec3(0.0, 0.0, 1.0);
    return b;
}
//@NODES@
struct Surf { vec3 base, F0; float alpha, a2, wDiff, wSpec, wGlass, ior, pd, ps, pg; };
Surf surfOf(Bsdf m, float NdV) {
    Surf s;
    s.base = max(m.base, vec3(0.0));
    float metal = clamp(m.metal, 0.0, 1.0), trans = clamp(m.trans, 0.0, 1.0);
    float rough = clamp(m.rough, 0.02, 1.0);
    s.alpha = rough * rough;
    s.a2 = max(s.alpha * s.alpha, 1e-8);
    s.F0 = mix(vec3(0.08 * max(m.spec, 0.0)), s.base, metal);
    s.ior = max(m.ior, 1.0001);
    s.wGlass = (1.0 - metal) * trans;
    s.wDiff = (1.0 - metal) * (1.0 - trans);
    s.wSpec = 1.0 - s.wGlass;
    float Fv = lum(s.F0 + (1.0 - s.F0) * pow(1.0 - NdV, 5.0));
    s.pd = s.wDiff * lum(s.base) * (1.0 - Fv);
    s.ps = s.wSpec * max(Fv, 0.1);
    s.pg = s.wGlass;
    float sum = s.pd + s.ps + s.pg;
    s.pd /= sum; s.ps /= sum; s.pg /= sum;
    return s;
}
// The diffuse and specular lobes toward L, times the cosine; pdf: how likely choosing them gives L.
vec3 evalOpaque(Surf s, vec3 N, vec3 V, vec3 L, out float pdf) {
    float NdL = dot(N, L), NdV = max(dot(N, V), 1e-6);
    pdf = 0.0;
    if (NdL <= 0.0) return vec3(0.0);
    vec3 H = normalize(V + L);
    float NdH = max(dot(N, H), 0.0), VdH = max(dot(V, H), 1e-6);
    float D = ggxD(NdH, s.a2), g1v = smithG1(NdV, s.a2), g1l = smithG1(NdL, s.a2);
    vec3 F = s.F0 + (1.0 - s.F0) * pow(1.0 - VdH, 5.0);
    vec3 spec = s.wSpec * D * g1v * g1l * F / (4.0 * NdV * NdL);
    vec3 diff = s.wDiff * s.base / PI * (1.0 - F);
    pdf = s.pd * NdL / PI + s.ps * D * g1v / (4.0 * NdV);
    return (spec + diff) * NdL;
}
void addLight(inout vec3 sum, vec3 c, bool indirect) {
    if (any(isnan(c)) || any(isinf(c))) return;
    if (indirect) { float m = max(c.r, max(c.g, c.b)); if (m > clampMax) c *= clampMax / m; } // fireflies, as Cycles' indirect clamp
    sum += c;
}

// behind: where to look the environment up when nothing is hit; d itself but in orthographic. firstHit: how far the
// first surface was.
float firstHit;
vec3 firstN, firstColor; // the first surface's shading normal, and about how much light it sends back, for the denoiser
vec3 pathColor(vec3 o, vec3 d, vec3 behind, out float alpha) {
    vec3 sum = vec3(0.0), T = vec3(1.0);
    float lastPdf = 0.0;
    bool lastDelta = true;
    alpha = 1.0;
    for (int bounce = 0; bounce <= maxBounces; ++bounce) {
        float t; int ti; vec2 bc;
        if (!trace(o, d, 1e30, false, t, ti, bc)) {
            if (bounce == 0) { alpha = 0.0; firstHit = -1.0; return showEnv == 1 ? envLight(behind) : vec3(0.0); }
            float pe = envPdf(d);
            float w = lastDelta ? 1.0 : lastPdf * lastPdf / (lastPdf * lastPdf + pe * pe);
            addLight(sum, T * envLight(d) * w, bounce >= 2);
            break;
        }
        if (bounce == 0) { firstHit = t; firstColor = vec3(1.0); }
        // The hit from the triangle itself: o + d t loses precision with a far eye, about as much as the offset below.
        vec3 p0 = tris[ti].p0.xyz, e1 = tris[ti].e1.xyz, e2 = tris[ti].e2.xyz;
        vec3 P = p0 + e1 * bc.x + e2 * bc.y;
        vec3 NgOut = normalize(cross(e1, e2));
        float w0 = 1.0 - bc.x - bc.y;
        vec3 n0 = tris[ti].n0.xyz, n1 = tris[ti].n1.xyz, n2 = tris[ti].n2.xyz;
        vec3 Ns = normalize(n0 * w0 + n1 * bc.x + n2 * bc.y);
        vec3 V = -d;
        float side = dot(NgOut, V) >= 0.0 ? 1.0 : -1.0; // outside (entering glass) or inside
        vec3 Ng = NgOut * side, N = Ns * side;
        if (dot(N, V) <= 1e-4) N = Ng; // a smooth normal turned away from the eye on a coarse triangle
        if (bounce == 0) firstN = N;
        int mi = floatBitsToInt(tris[ti].p0.w);
        Bsdf bs = matBsdf(mi);
        bs.N = N;
        int graph = floatBitsToInt(mats[mi].c.x);
        if (graph >= 0) {
            vec2 UV = tris[ti].uva.xy * w0 + tris[ti].uva.zw * bc.x + tris[ti].uvb.xy * bc.y;
            setPiece(tris[ti].uvb.z);
            nodeMaterial(graph, P * unitScale, N, V, UV, bs);
            vec3 Nn = bs.N;
            if (!any(isnan(Nn)) && dot(Nn, Nn) > 1e-12) { Nn = normalize(Nn); if (dot(Nn, V) > 1e-4) N = Nn; }
            if (max(bs.emit.r, max(bs.emit.g, bs.emit.b)) > 0.0) addLight(sum, T * bs.emit, bounce >= 2);
            if (max(bs.base.r, max(bs.base.g, bs.base.b)) <= 0.0 && bs.spec <= 0.0 && bs.metal <= 0.0 && bs.trans <= 0.0) break; // pure emission
        }
        if (bounce == 0) { firstN = N; firstColor = clamp(mix(bs.base + 0.04, vec3(1.0), clamp((1.0 - bs.metal) * bs.trans, 0.0, 1.0)), 0.04, 1.0); }
        float NdV = max(dot(N, V), 1e-4);
        Surf s = surfOf(bs, NdV);
        float eps = rayEps + 1e-6 * max(abs(P.x), max(abs(P.y), abs(P.z)));
        // Hanika's shadow terminator fix: rays leave from the smooth surface the corner normals describe, not the flat
        // triangle under it, so a coarse cylinder's shadow line isn't faceted.
        vec3 Pt = P;
        if (side > 0.0) {
            // Each corner's tangent plane through P's projection; their barycentric mean. Below a plane only (min).
            vec3 lift = -(w0 * min(0.0, dot(P - p0, n0)) * n0 + bc.x * min(0.0, dot(P - p0 - e1, n1)) * n1 + bc.y * min(0.0, dot(P - p0 - e2, n2)) * n2);
            Pt = P + lift * step(0.0, dot(lift, Ng)); // only ever lifted out
        }
        vec3 above = Pt + Ng * eps;
        // Light from the environment, toward its bright parts.
        if (s.pd + s.ps > 0.0) {
            float pl;
            vec3 L = sampleEnv(pl);
            if (pl > 0.0 && dot(L, Ng) > 0.0) {
                float pb;
                vec3 f = evalOpaque(s, N, V, L, pb);
                if (max(f.r, max(f.g, f.b)) > 0.0 && !occluded(above, L)) addLight(sum, T * f * envLight(L) / pl * (pl * pl / (pl * pl + pb * pb)), bounce >= 1);
            }
        }
        // The next direction, from the material.
        float r = rnd();
        vec3 L;
        vec3 tx, ty;
        basis(N, tx, ty);
        if (r < s.pd + s.ps) {
            if (r < s.pd) { // cosine weighted
                float u = rnd(), a = 2.0 * PI * rnd(), rr = sqrt(u);
                L = normalize(tx * (rr * cos(a)) + ty * (rr * sin(a)) + N * sqrt(max(0.0, 1.0 - u)));
            } else {
                vec3 Vl = vec3(dot(V, tx), dot(V, ty), dot(V, N));
                vec3 m = sampleVndf(Vl, s.alpha);
                vec3 mw = normalize(tx * m.x + ty * m.y + N * m.z);
                L = reflect(-V, mw);
            }
            if (dot(L, Ng) <= 0.0) break;
            float pdf;
            vec3 f = evalOpaque(s, N, V, L, pdf);
            if (pdf <= 0.0) break;
            T *= f / pdf;
            lastPdf = pdf;
            lastDelta = false;
            o = above;
        } else { // glass: reflect or refract on a sampled microfacet, by Fresnel
            vec3 Vl = vec3(dot(V, tx), dot(V, ty), dot(V, N));
            vec3 m = sampleVndf(Vl, s.alpha);
            bool polished = bs.rough < 0.02; // a perfect surface: no facets at all
            vec3 mw = polished ? N : normalize(tx * m.x + ty * m.y + N * m.z);
            float eta = side > 0.0 ? 1.0 / s.ior : s.ior;
            float F = fresnelDielectric(clamp(dot(V, mw), 0.0, 1.0), eta);
            bool reflected = rnd() < F;
            if (!reflected) { L = refract(-V, mw, eta); if (dot(L, L) < 0.5) reflected = true; }
            if (reflected) { L = reflect(-V, mw); if (dot(L, Ng) <= 0.0) break; o = above; }
            else { if (dot(L, Ng) >= 0.0) break; T *= sqrt(s.base); o = P - Ng * rayEps; } // the color is for in and out together, as Blender's Principled
            T *= (polished ? 1.0 : smithG1(abs(dot(N, L)), s.a2)) * s.wGlass / s.pg;
            lastDelta = true;
        }
        d = L;
        if (bounce >= 3) { // Russian roulette
            float q = min(max(T.r, max(T.g, T.b)), 0.95);
            if (rnd() > q) break;
            T /= q;
        }
    }
    return sum;
}

// The ground (TraceGround) where a camera ray misses the part, laid over c: floor, then shade, then the mirror image.
uniform float groundOn, groundAt, groundFloor, groundFloorReach, groundShadow, groundShadowReach, groundReflect, groundReflectReach, groundBlur, groundWhite;
uniform vec3 groundN, groundCenter;
bool groundCatches; // whether the ground shows anything there
void overGround(vec3 o, vec3 d, inout vec3 c, inout float alpha) {
    groundCatches = false;
    float down = -dot(d, groundN);
    if (down <= 1e-5) return;
    float t = (dot(o, groundN) - groundAt) / down;
    if (t <= 0.0) return;
    vec3 P = o + d * t;
    P += groundN * (groundAt - dot(P, groundN)); // exactly on it, however far the eye
    float away = length(P - groundCenter), seen = smoothstep(0.0, 0.06, down);
    float F = groundFloor * (1.0 - smoothstep(0.2, 1.0, away / groundFloorReach)) * seen;
    vec3 tx, ty;
    basis(groundN, tx, ty);
    vec3 above = P + groundN * (rayEps + 1e-6 * max(abs(P.x), max(abs(P.y), abs(P.z))));
    float S = 0.0;
    float near = 1.0 - smoothstep(0.7, 1.0, away / groundShadowReach);
    groundCatches = F > 0.0 || groundShadow * near * seen > 0.0 || groundReflect * seen > 0.0;
    if (groundShadow * near * seen > 0.0) {
        float u = rnd(), a = 2.0 * PI * rnd(), r = sqrt(u);
        if (occluded(above, normalize(tx * (r * cos(a)) + ty * (r * sin(a)) + groundN * sqrt(max(0.0, 1.0 - u))))) S = groundShadow * near * seen;
    }
    float R = 0.0;
    vec3 mirrored = vec3(0.0);
    if (groundReflect * seen > 0.0) {
        float a = 2.0 * PI * rnd(), r = groundBlur * sqrt(rnd());
        vec3 up = reflect(d, groundN);
        vec3 ux, uy;
        basis(up, ux, uy);
        up = normalize(up + (ux * cos(a) + uy * sin(a)) * r);
        if (dot(up, groundN) > 0.0) {
            float met;
            mirrored = pathColor(above, up, up, met);
            float h = firstHit * dot(up, groundN);
            if (met > 0.0 && firstHit > 0.0) { float k = clamp(1.0 - h / groundReflectReach, 0.0, 1.0); R = groundReflect * seen * k * k; }
        }
    }
    if (showEnv == 1) S = 1.0 - pow(1.0 - S, 2.2); // over light rather than over a picture's colors
    float keep = (1.0 - F) * (1.0 - S) * (1.0 - R);
    c = c * keep + vec3(groundWhite * F * (1.0 - S) * (1.0 - R)) + mirrored * R;
    alpha = 1.0 - keep;
}

void main() {
    ivec2 px = ivec2(gl_GlobalInvocationID.xy);
    if (px.x >= sizeX || px.y >= sizeY) return;
    rngState = uint(px.x) * 1973u + uint(px.y) * 9277u + uint(frame) * 26699u + 1u;
    pcgNext(); pcgNext();
    float aspect = float(sizeX) / float(sizeY);
    vec4 total = vec4(0.0);
    vec3 sumN = vec3(0.0), sumC = vec3(0.0);
    for (int k = 0; k < spp; ++k) {
        vec2 ndc = (vec2(px) + vec2(rnd(), rnd())) / vec2(sizeX, sizeY) * 2.0 - 1.0;
        vec3 o, d;
        if (orthoHalf > 0.0) { o = eye + camRight * (ndc.x * orthoHalf * aspect) + camUp * (ndc.y * orthoHalf); d = -camBack; }
        else { o = eye; d = normalize(-camBack + camRight * (ndc.x * tanHalf * aspect) + camUp * (ndc.y * tanHalf)); }
        float alpha;
        // Orthographic rays are all the same one: the environment is seen through a lens, as the raster view does.
        vec3 behind = orthoHalf > 0.0 ? normalize(-camBack + camRight * (ndc.x * bgTanHalf * aspect) + camUp * (ndc.y * bgTanHalf)) : d;
        vec3 c = pathColor(o, d, behind, alpha);
        vec3 gn = vec3(0.0), gc = vec3(1.0);
        if (alpha > 0.0) { gn = firstN; gc = firstColor; }
        else if (groundOn > 0.5) { overGround(o, d, c, alpha); if (groundCatches) gn = groundN; }
        total += vec4(c, alpha);
        sumN += gn; sumC += gc;
    }
    if (guiding == 1) {
        float share = float(spp) / float(have + spp);
        vec3 n0 = have > 0 ? imageLoad(guideNormal, px).xyz : vec3(0.0), c0 = have > 0 ? imageLoad(guideColor, px).xyz : vec3(0.0);
        imageStore(guideNormal, px, vec4(mix(n0, sumN / float(spp), share), 0.0));
        imageStore(guideColor, px, vec4(mix(c0, sumC / float(spp), share), 0.0));
    }
    total /= float(spp);
    vec4 old = have > 0 ? imageLoad(accum, px) : vec4(0.0);
    imageStore(accum, px, old + (total - old) * (float(spp) / float(have + spp)));
}
)";

const char* const kPresentVertex = R"(#version 130
void main() { gl_Position = vec4(gl_Vertex.xy, 0.0, 1.0); })";
const char* const kPresentFragment = R"(
uniform sampler2D accum; uniform int showEnv; uniform vec4 rect; uniform float checkerPx; uniform vec3 checkerA, checkerB; uniform int backdrop; // 1: checkerA at the bottom to checkerB at the top; 2: the image, filling the frame
uniform sampler2D under2; uniform vec2 span; // how much of the image each way shows
void main() {
    vec2 at = gl_FragCoord.xy - rect.xy, size = vec2(textureSize(accum, 0));
    if (any(lessThan(at, vec2(0.0))) || any(greaterThanEqual(at, rect.zw))) { gl_FragColor = vec4(0.07, 0.07, 0.07, 1.0); return; }
    vec4 a = vec4(0.0);
    if (size == rect.zw) a = texelFetch(accum, ivec2(at), 0);
    else if (size.x < rect.z && size.y < rect.w) { // enlarged (a lighter Rendered view): blended between the four nearest
        vec2 q = clamp(at / rect.zw * size - 0.5, vec2(0.0), size - 1.0), f = fract(q);
        ivec2 i0 = ivec2(floor(q)), i1 = min(i0 + 1, ivec2(size) - 1);
        a = mix(mix(texelFetch(accum, i0, 0), texelFetch(accum, ivec2(i1.x, i0.y), 0), f.x),
                mix(texelFetch(accum, ivec2(i0.x, i1.y), 0), texelFetch(accum, i1, 0), f.x), f.y);
    } else for (int i = 0; i < 16; ++i) // scaled: the mean of 4 x 4 points over the pixel
        a += texelFetch(accum, ivec2(min((at - 0.5 + (vec2(i % 4, i / 4) + 0.5) / 4.0) / rect.zw * size, size - 1.0)), 0) / 16.0;
    vec3 c;
    if (showEnv == 1) c = display(a.rgb);
    else {
        ivec2 square = ivec2(floor(at / max(checkerPx, 1.0)));
        vec3 under = backdrop == 2 ? texture(under2, vec2(0.5) + (vec2(at.x, rect.w - at.y) / rect.zw - 0.5) * span).rgb : backdrop == 1 ? mix(checkerA, checkerB, at.y / rect.w) : ((square.x + square.y) & 1) == 0 ? checkerA : checkerB;
        c = mix(under, display(a.rgb / max(a.a, 1e-4)), clamp(a.a, 0.0, 1.0));
    }
    gl_FragColor = vec4(dither(c), 1.0);
})";

// The tracer's source with the node code in place of its marker; without any, a nodeMaterial() that changes nothing.
std::string traceSource(const std::string& nodeCode) {
    const std::string src = kTraceShader;
    const std::string marker = "//@NODES@";
    const size_t at = src.find(marker);
    const std::string code = nodeCode.empty() ? "void nodeMaterial(int g, vec3 P, vec3 N, vec3 V, vec2 UV, inout Bsdf b) {}\nvoid setPiece(float code) {}\n" : nodeCode;
    return src.substr(0, at) + code + src.substr(at + marker.size());
}
template <class F> bool loadFn(F& fn, const char* name) {
    fn = reinterpret_cast<F>(wglGetProcAddress(name));
    return fn != nullptr;
}
void restart() { st.samples = 0; st.lastSpp = 1; st.cleanSamples = 0; st.cleanBest = false; st.traceTime.forget(); }

struct QueryFns {
    void (__stdcall* Gen)(int, unsigned*) = nullptr;
    void (__stdcall* Counter)(unsigned, unsigned) = nullptr;
    void (__stdcall* Get)(unsigned, unsigned, int*) = nullptr;
    void (__stdcall* Get64)(unsigned, unsigned, unsigned long long*) = nullptr;
    bool ok = false;
} qx;
void GpuWatch::poll() {
    if (!waiting) return;
    int done = 0;
    qx.Get(q[1], 0x8867, &done); // GL_QUERY_RESULT_AVAILABLE
    if (!done) return;
    waiting = false;
    unsigned long long a = 0, b = 0;
    qx.Get64(q[0], 0x8866, &a); qx.Get64(q[1], 0x8866, &b); // GL_QUERY_RESULT
    if (units > 0 && b > a) ms = double(b - a) * 1e-6 / units;
}
void GpuWatch::start() {
    started = false;
    if (!qx.ok || waiting) return;
    if (!q[0]) qx.Gen(2, q);
    qx.Counter(q[0], 0x8E28); // GL_TIMESTAMP
    started = true;
}
void GpuWatch::stop(int count) {
    if (!started) return;
    qx.Counter(q[1], 0x8E28);
    started = false; waiting = true; units = count;
}

void sizeImage(unsigned& image, unsigned format, int w, int h) {
    if (!image) glGenTextures(1, &image);
    glBindTexture(GL_TEXTURE_2D, image);
    glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MIN_FILTER, GL_NEAREST);
    glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MAG_FILTER, GL_NEAREST);
    glTexImage2D(GL_TEXTURE_2D, 0, (int)format, w, h, 0, GL_RGBA, GL_FLOAT, nullptr);
    glBindTexture(GL_TEXTURE_2D, 0);
}
bool denoised() { return st.denoise && st.clean && st.cleanSamples > 0; }
unsigned shownImage() { return denoised() ? st.clean : st.image; }

// Denoises the image as it stands. done: all its samples are in, so it gets the finest pass, once. Before that a quick
// one is enough, and only from time to time: at once on a new image, then as a quarter more samples came in, taking a
// fifth of the time at most.
void denoiseImage(bool done, bool saving) {
    if (!st.denoise || !st.guiding || !st.samples || !st.cleanError.empty() || (st.cleanBest && st.cleanSamples == st.samples)) return;
    const bool live = !st.onProcessor && denoiseLive(nullptr);
    if (!live && !saving) return;
    if (!done && st.cleanSamples > 0 && (st.samples * 4 < st.cleanSamples * 5 || double(GetTickCount64() - st.cleanAt) < 5 * st.cleanMs)) return;
    if (!st.clean || st.cleanW != st.imageW || st.cleanH != st.imageH) {
        sizeImage(st.clean, kRgba32f, st.imageW, st.imageH);
        st.cleanW = st.imageW; st.cleanH = st.imageH;
    }
    DenoiseJob job;
    job.color = st.image; job.normal = st.guide[0]; job.albedo = st.guide[1]; job.out = st.clean;
    job.width = st.imageW; job.height = st.imageH;
    job.alpha = !st.last.showEnvironment && (st.last.ground.on > 0 || st.cleanSamples > 0 || done); // while the view moves, only for the ground: it costs a pass
    job.best = done;
    if (!(live ? denoiseOnCard(job, &st.cleanMs, &st.cleanError) : denoiseOnProcessor(job, &st.cleanError))) {
        if (st.cleanError.empty()) st.cleanError = "the denoiser failed";
        st.cleanSamples = 0;
        return;
    }
    st.cleanAt = GetTickCount64();
    st.cleanSamples = st.samples;
    st.cleanBest = done;
}
} // namespace

bool traceDenoise(bool on, std::string* why) {
    if (!st.ready) return true;
    if (on == st.denoise) {
        if (!on || st.cleanError.empty()) return true;
        if (why) *why = st.cleanError;
        st.cleanError.clear();
        st.denoise = false;
        return false;
    }
    if (on && !denoiseLoaded(why)) return false;
    st.denoise = on;
    st.cleanError.clear();
    if (on && !st.guiding) restart(); // its guides come from the first sample on
    return true;
}
bool traceDenoiseLive(std::string* why) { return denoiseLive(why); }
void traceDenoiseOnProcessor(bool on) { st.onProcessor = on; }
bool traceInit(const std::string& displayGlsl, std::string* why) {
    if (st.tried) return st.ready;
    st.tried = true;
    auto fail = [&](const std::string& text) { if (why) *why = text; return false; };
    if (!gpuReady()) return fail("the driver lacks shaders");
    bool ok = loadFn(cx.DispatchCompute, "glDispatchCompute") && loadFn(cx.BindBufferBase, "glBindBufferBase") &&
              loadFn(cx.BindImageTexture, "glBindImageTexture") && loadFn(cx.MemoryBarrier, "glMemoryBarrier") && loadFn(cx.DeleteProgram, "glDeleteProgram") && loadFn(cx.GetBufferSubData, "glGetBufferSubData");
    if (!ok) return fail("the driver lacks OpenGL 4.3 compute shaders");
    qx.ok = loadFn(qx.Gen, "glGenQueries") && loadFn(qx.Counter, "glQueryCounter") && loadFn(qx.Get, "glGetQueryObjectiv") && loadFn(qx.Get64, "glGetQueryObjectui64v"); // without: one sample a frame
    std::string log;
    st.compute = computeProgram(traceSource("").c_str(), &log);
    if (!st.compute) return fail("the path tracer didn't compile: " + log);
    st.present = gpuProgram(kPresentVertex, (std::string("#version 130\n") + displayGlsl + kPresentFragment).c_str(), &log);
    agxLutUse(st.present);
    if (!st.present) return fail("the render display didn't compile: " + log);
    st.ready = true;
    return true;
}
bool traceReady() { return st.ready; }
bool traceShaderCode(const std::string& glsl, std::string* why) {
    if (!st.ready) { if (why) *why = "the path tracer isn't running"; return false; }
    if (glsl == st.nodeCode) return true;
    std::string log;
    const unsigned p = computeProgram(traceSource(glsl).c_str(), &log);
    if (!p) {
        if (why) *why = log;
        // Keep the program working: back to no nodes if the last code had some.
        if (!st.nodeCode.empty()) {
            const unsigned plain = computeProgram(traceSource("").c_str(), nullptr);
            if (plain) { cx.DeleteProgram(st.compute); st.compute = plain; st.nodeCode.clear(); }
        }
        st.nodeCode = glsl; // not tried again until it changes
        restart();
        return false;
    }
    cx.DeleteProgram(st.compute);
    st.compute = p;
    st.nodeCode = glsl;
    restart();
    return true;
}
namespace {
// Baking: the tracer's materials and node code, with a main that evaluates them at given points instead of tracing.
const char* const kBakeMain = R"(
layout(std430, binding = 6) readonly buffer BakeIn { vec4 bakeIn[]; };    // per texel: (P, material), (N, u), (T, v), (sign, reach)
layout(std430, binding = 7) writeonly buffer BakeOut { vec4 bakeOut[]; }; // per texel: base, (metal, rough), emission, normal in tangent space
uniform int bakeCount, bakeSamples, bakeRowGroups;
uniform float bakeFootprint; // how wide a texel is on the part; 0: each is one point
void main() {
    int i = (int(gl_WorkGroupID.y) * bakeRowGroups + int(gl_WorkGroupID.x)) * 64 + int(gl_LocalInvocationIndex);
    if (i >= bakeCount) return;
    vec4 a = bakeIn[i * 4], b = bakeIn[i * 4 + 1], c = bakeIn[i * 4 + 2], d = bakeIn[i * 4 + 3];
    vec3 P = a.xyz, N = normalize(b.xyz), T = normalize(c.xyz);
    vec2 UV = vec2(b.w, c.w);
    // The texel sits on the game mesh's flat polygons; the scene is the part's true surface (the CAD tessellation).
    // Shading the polygon's point would read the gap between them as edges (Edge Wear's false stripes along curved
    // ribs), so the texel moves to the nearest point of the surface along its normal, within its reach, facing the
    // same way, and takes that surface's normal: the CAD view's look, put on the game mesh.
    float reach = d.y;
    if (nodeCount > 0 && reach > 0.0) {
        float tUp, tDown; int iUp, iDown; vec2 bcUp, bcDown;
        bool up = trace(P - N * reach, N, 2.0 * reach, false, tUp, iUp, bcUp);       // nearest from below: the surface over P
        bool down = trace(P + N * reach, -N, 2.0 * reach, false, tDown, iDown, bcDown); // nearest from above
        float best = 1e30; vec3 Q = P, NQ = N;
        for (int s = 0; s < 2; ++s) {
            bool hit = s == 0 ? up : down;
            if (!hit) continue;
            int k = s == 0 ? iUp : iDown; vec2 bc = s == 0 ? bcUp : bcDown;
            vec3 q = s == 0 ? P - N * reach + N * tUp : P + N * reach - N * tDown;
            vec3 nq = tris[k].n0.xyz * (1.0 - bc.x - bc.y) + tris[k].n1.xyz * bc.x + tris[k].n2.xyz * bc.y;
            if (dot(nq, nq) < 1e-20 || dot(normalize(nq), N) < 0.5) continue; // the far wall of a thin part, not this one
            float dist = length(q - P);
            if (dist < best) { best = dist; Q = q; NQ = normalize(nq); setPiece(tris[k].uvb.z); }
        }
        P = Q;
        // The texel's tangent frame turned onto the surface's normal, so the normal map keeps holding only what the
        // nodes bend.
        N = NQ;
        T = normalize(T - N * dot(T, N));
    }
    vec3 B = cross(N, T) * d.x;
    int m = floatBitsToInt(a.w);
    int graph = floatBitsToInt(mats[m].c.x);
    rngState = uint(i) * 9781u + 12345u;
    pcgNext();
    vec3 base = vec3(0.0), emit = vec3(0.0), nsum = vec3(0.0);
    float metal = 0.0, rough = 0.0;
    // The mean of points spread over the texel: grain finer than a texel, read at its center alone, made the normal
    // map noise. It also settles Mix Shader, which picks at random.
    int n = graph >= 0 ? bakeSamples : 1, side = max(1, int(sqrt(float(n)) + 0.5));
    for (int s = 0; s < n; ++s) {
        Bsdf bs = matBsdf(m);
        bs.N = N;
        vec2 off = (vec2(s % side, s / side % side) + 0.5) / float(side) - 0.5;
        vec3 at = P + (T * off.x + B * off.y) * bakeFootprint;
        if (graph >= 0) nodeMaterial(graph, at * unitScale, N, N, UV, bs); // seen head-on
        base += bs.base; metal += bs.metal; rough += bs.rough; emit += bs.emit;
        vec3 bn = bs.N;
        nsum += (any(isnan(bn)) || dot(bn, bn) < 1e-12) ? N : normalize(bn);
    }
    float k = 1.0 / float(n);
    vec3 nb = normalize(nsum);
    bakeOut[i * 4] = vec4(base * k, 1.0);
    bakeOut[i * 4 + 1] = vec4(metal * k, rough * k, 0.0, 0.0);
    bakeOut[i * 4 + 2] = vec4(emit * k, 0.0);
    bakeOut[i * 4 + 3] = vec4(dot(nb, T), dot(nb, B), dot(nb, N), 0.0);
}
)";
} // namespace

bool traceBake(const std::string& nodeGlsl, const std::vector<float>& params, const std::vector<TraceMaterial>& materials, const std::vector<BakeTexel>& texels,
               float unitsPerMeter, int samples, std::vector<float>& out, std::string* why, bool probeScene, float footprint) {
    auto fail = [&](const std::string& text) { if (why) *why = text; return false; };
    if (!st.ready) return fail("the GPU path tracer isn't running");
    out.assign(texels.size() * 16, 0.0f);
    if (texels.empty()) return true;
    // The last few programs are kept: the previews on screen each have their own code, and take turns while a value is dragged.
    static std::vector<std::pair<std::string, unsigned>> built;
    auto it = std::find_if(built.begin(), built.end(), [&](const auto& b) { return b.first == nodeGlsl; });
    if (it == built.end()) {
        const std::string src = traceSource(nodeGlsl);
        const std::string head = src.substr(0, src.find("struct Surf {"));
        std::string log;
        const unsigned p = computeProgram((head + kBakeMain).c_str(), &log);
        if (!p) return fail("the bake shader didn't compile: " + log);
        if (built.size() >= 6) { cx.DeleteProgram(built.front().second); built.erase(built.begin()); }
        built.push_back({nodeGlsl, p});
    } else std::rotate(it, it + 1, built.end()); // the last used, last
    const unsigned program = built.back().second;
    std::vector<GpuMat> mats;
    for (const TraceMaterial& m : materials) {
        GpuMat g{{m.color[0], m.color[1], m.color[2], m.metallic}, {m.roughness, m.specular, m.ior, m.transmission}, {0, 0, 0, 0}};
        std::memcpy(&g.c[0], &m.graph, 4);
        mats.push_back(g);
    }
    if (mats.empty()) { GpuMat g{{0.8f, 0.8f, 0.8f, 0}, {0.5f, 1, 1.45f, 0}, {0, 0, 0, 0}}; const int none = -1; std::memcpy(&g.c[0], &none, 4); mats.push_back(g); }
    unsigned matBuf = 0, paramBuf = 0, inBuf = 0, outBuf = 0;
    upload(matBuf, mats.data(), mats.size() * sizeof(GpuMat));
    upload(paramBuf, params.data(), params.size() * sizeof(float));
    // In batches, so a large atlas doesn't hold the GPU long enough for Windows to reset the driver.
    const size_t batch = 1 << 18;
    std::vector<float> in;
    gl.UseProgram(program);
    auto at = [&](const char* name) { return gl.GetUniformLocation(program, name); };
    gl.Uniform1f(at("unitScale"), unitsPerMeter > 0 ? unitsPerMeter : 1.0f);
    gl.Uniform1f(at("bumpEps"), 1e-3f); // a thousandth of the part's unit
    gl.Uniform1i(at("bakeSamples"), std::max(1, samples));
    gl.Uniform1f(at("bakeFootprint"), footprint);
    gl.Uniform1i(at("nodeCount"), probeScene ? traceNodeCount() : 0); // Edge Wear probes the scene
    if (probeScene && traceNodeCount() > 0) { cx.BindBufferBase(kShaderStorage, 1, st.nodes); cx.BindBufferBase(kShaderStorage, 2, st.tris); }
    cx.BindBufferBase(kShaderStorage, 3, matBuf);
    cx.BindBufferBase(kShaderStorage, 5, paramBuf);
    if (!st.imgPix) { upload(st.imgPix, nullptr, 0); upload(st.imgInfo, nullptr, 0); }
    cx.BindBufferBase(kShaderStorage, 8, st.imgPix);
    cx.BindBufferBase(kShaderStorage, 9, st.imgInfo);
    for (size_t start = 0; start < texels.size(); start += batch) {
        const size_t count = std::min(batch, texels.size() - start);
        in.assign(count * 16, 0.0f);
        for (size_t j = 0; j < count; ++j) {
            const BakeTexel& b = texels[start + j];
            float* v = &in[j * 16];
            v[0] = b.p[0]; v[1] = b.p[1]; v[2] = b.p[2];
            std::memcpy(&v[3], &b.material, 4);
            v[4] = b.n[0]; v[5] = b.n[1]; v[6] = b.n[2]; v[7] = b.uv[0];
            v[8] = b.t[0]; v[9] = b.t[1]; v[10] = b.t[2]; v[11] = b.uv[1];
            v[12] = b.sign; v[13] = b.reach;
        }
        upload(inBuf, in.data(), in.size() * sizeof(float));
        if (!outBuf) gl.GenBuffers(1, &outBuf);
        gl.BindBuffer(kShaderStorage, outBuf);
        gl.BufferData(kShaderStorage, std::ptrdiff_t(count * 16 * sizeof(float)), nullptr, 0x88EA); // GL_DYNAMIC_READ
        gl.BindBuffer(kShaderStorage, 0);
        cx.BindBufferBase(kShaderStorage, 6, inBuf);
        cx.BindBufferBase(kShaderStorage, 7, outBuf);
        const unsigned groups = unsigned((count + 63) / 64), rowGroups = std::min(groups, 32768u);
        gl.Uniform1i(at("bakeCount"), (int)count);
        gl.Uniform1i(at("bakeRowGroups"), (int)rowGroups);
        cx.DispatchCompute(rowGroups, (groups + rowGroups - 1) / rowGroups, 1);
        cx.MemoryBarrier(0xFFFFFFFFu);
        gl.BindBuffer(kShaderStorage, outBuf);
        cx.GetBufferSubData(kShaderStorage, 0, std::ptrdiff_t(count * 16 * sizeof(float)), &out[start * 16]);
        gl.BindBuffer(kShaderStorage, 0);
    }
    gl.UseProgram(0);
    const unsigned all[] = {matBuf, paramBuf, inBuf, outBuf};
    gl.DeleteBuffers(4, all);
    cx.BindBufferBase(kShaderStorage, 3, st.mats);
    cx.BindBufferBase(kShaderStorage, 5, st.params);
    for (float v : out) if (!std::isfinite(v)) return fail("the bake gave values that aren't numbers");
    return true;
}

std::string traceNodeHost() {
    const std::string src = kTraceShader;
    auto between = [&](const std::string& from, const std::string& to) {
        const size_t a = src.find(from), b = src.find(to, a);
        return a == std::string::npos || b == std::string::npos ? std::string() : src.substr(a, b + to.size() - a);
    };
    return between("struct Node {", "Tri tris[]; };") + "\n" + between("layout(std430, binding = 5)", "unitScale;") + "\nuniform int nodeCount;\n" +
           between("bool boxHit(", "\n}\n") + between("bool triHit(", "\n}\n") + between("bool trace(vec3 o", "\n}\n") + between("void basis(", "\n}\n") +
           between("float fresnelDielectric(", "\n}\n") + between("struct Bsdf {", "};") + "\n";
}
void traceBindNodeBuffers() {
    if (!st.ready) return;
    if (!st.params) upload(st.params, nullptr, 0);
    if (!st.imgPix) { upload(st.imgPix, nullptr, 0); upload(st.imgInfo, nullptr, 0); }
    cx.BindBufferBase(kShaderStorage, 1, st.nodes);
    cx.BindBufferBase(kShaderStorage, 2, st.tris);
    cx.BindBufferBase(kShaderStorage, 5, st.params);
    cx.BindBufferBase(kShaderStorage, 8, st.imgPix);
    cx.BindBufferBase(kShaderStorage, 9, st.imgInfo);
}
float traceBumpEps() { return st.bumpEps * st.unitScale; }
int traceNodeCount() { return st.ready && st.nodes && st.tris ? st.nodeCount : 0; }
void traceImages(const std::vector<TraceImage>& images) {
    if (!st.ready) return;
    std::vector<uint32_t> pixels;
    std::vector<int> info;
    for (const TraceImage& im : images) {
        const bool ok = im.width > 0 && im.height > 0 && im.rgba.size() == size_t(im.width) * im.height;
        info.insert(info.end(), {(int)pixels.size(), ok ? im.width : 0, ok ? im.height : 0, 0});
        if (ok) pixels.insert(pixels.end(), im.rgba.begin(), im.rgba.end());
    }
    upload(st.imgPix, pixels.data(), pixels.size() * 4);
    upload(st.imgInfo, info.data(), info.size() * 4);
    restart();
}
bool readImageRgba(const std::string& path, int& width, int& height, std::vector<uint32_t>& rgba, std::string* why) {
    auto fail = [&](const std::string& text) { if (why) *why = text; return false; };
    const int wlen = MultiByteToWideChar(CP_UTF8, 0, path.c_str(), -1, nullptr, 0);
    std::wstring wpath(size_t(std::max(wlen, 1)), L'\0');
    MultiByteToWideChar(CP_UTF8, 0, path.c_str(), -1, wpath.data(), wlen);
    IWICImagingFactory* factory = nullptr;
    IWICBitmapDecoder* decoder = nullptr;
    IWICBitmapFrameDecode* frame = nullptr;
    IWICFormatConverter* converter = nullptr;
    UINT w = 0, h = 0;
    bool ok = SUCCEEDED(CoCreateInstance(CLSID_WICImagingFactory, nullptr, CLSCTX_INPROC_SERVER, IID_PPV_ARGS(&factory))) &&
              SUCCEEDED(factory->CreateDecoderFromFilename(wpath.c_str(), nullptr, GENERIC_READ, WICDecodeMetadataCacheOnDemand, &decoder)) &&
              SUCCEEDED(decoder->GetFrame(0, &frame)) && SUCCEEDED(factory->CreateFormatConverter(&converter)) &&
              SUCCEEDED(converter->Initialize(frame, GUID_WICPixelFormat32bppRGBA, WICBitmapDitherTypeNone, nullptr, 0, WICBitmapPaletteTypeCustom)) &&
              SUCCEEDED(converter->GetSize(&w, &h)) && w > 0 && h > 0 && w <= 16384 && h <= 16384;
    if (ok) {
        rgba.assign(size_t(w) * h, 0);
        ok = SUCCEEDED(converter->CopyPixels(nullptr, w * 4, UINT(rgba.size() * 4), reinterpret_cast<BYTE*>(rgba.data())));
    }
    if (converter) converter->Release();
    if (frame) frame->Release();
    if (decoder) decoder->Release();
    if (factory) factory->Release();
    if (!ok) return fail("it isn't an image Windows can read, or is over 16384 px");
    width = (int)w; height = (int)h;
    return true;
}
void traceNodeTexel(float partUnits) {
    if (st.ready && partUnits != st.nodeTexel) { st.nodeTexel = partUnits; restart(); }
}
float traceNodeTexelNow() { return st.nodeTexel; }
void traceShaderParams(const std::vector<float>& params, float unitsPerMeter) {
    if (!st.ready) return;
    if (unitsPerMeter > 0 && unitsPerMeter != st.unitScale) { st.unitScale = unitsPerMeter; restart(); }
    if (st.params && params == st.paramValues) return;
    st.paramValues = params;
    upload(st.params, params.data(), params.size() * sizeof(float));
    restart();
}
int traceSamples() { return st.samples; }
void traceRestart() { restart(); }

void traceScene(const std::vector<TraceTri>& tris, const std::vector<int>& triMaterial, const std::vector<TraceMaterial>& materials) {
    if (!st.ready) return;
    auto sendMaterials = [&] {
        std::vector<GpuMat> mats;
        for (const TraceMaterial& m : materials) {
            GpuMat g{{m.color[0], m.color[1], m.color[2], m.metallic}, {m.roughness, m.specular, m.ior, m.transmission}, {0, 0, 0, 0}};
            std::memcpy(&g.c[0], &m.graph, 4);
            mats.push_back(g);
        }
        if (mats.empty()) { GpuMat g{{0.8f, 0.8f, 0.8f, 0}, {0.5f, 1, 1.45f, 0}, {0, 0, 0, 0}}; const int none = -1; std::memcpy(&g.c[0], &none, 4); mats.push_back(g); }
        upload(st.mats, mats.data(), mats.size() * sizeof(GpuMat));
    };
    // The same triangles with the same material numbers: a material's value changed, as at every move of its slider, and
    // the tree over the triangles stays.
    static std::vector<TraceTri> trisWere;
    static std::vector<int> triMaterialWere;
    static size_t materialsWere = 0;
    if (st.nodes && materials.size() == materialsWere && triMaterial == triMaterialWere && tris.size() == trisWere.size() &&
        (tris.empty() || !std::memcmp(tris.data(), trisWere.data(), tris.size() * sizeof(TraceTri)))) { sendMaterials(); restart(); return; }
    trisWere = tris; triMaterialWere = triMaterial; materialsWere = materials.size();
    std::vector<Box> boxes(tris.size());
    std::vector<int> order(tris.size());
    std::iota(order.begin(), order.end(), 0);
    Box scene;
    for (size_t i = 0; i < tris.size(); ++i) { for (int k = 0; k < 3; ++k) boxes[i].add(tris[i].p[k]); scene.add(boxes[i]); }
    std::vector<GpuNode> nodes;
    nodes.reserve(tris.size() * 2 + 1);
    if (!tris.empty()) {
        BvhBuilder b{boxes, {}, order, nodes};
        b.centers.resize(tris.size());
        for (size_t i = 0; i < tris.size(); ++i)
            for (int k = 0; k < 3; ++k) b.centers[i][k] = (boxes[i].lo[k] + boxes[i].hi[k]) * 0.5f;
        b.build(0, (int)tris.size());
    }
    std::vector<GpuTri> gpuTris(tris.size());
    for (size_t j = 0; j < order.size(); ++j) {
        const TraceTri& t = tris[order[j]];
        GpuTri& g = gpuTris[j];
        // Corners turned so the triangle's own normal points out, as its smooth normals do: the shader tells inside
        // from outside by it, which glass needs.
        int c[3] = {0, 1, 2};
        float e1[3], e2[3], n[3] = {0, 0, 0};
        for (int k = 0; k < 3; ++k) { e1[k] = t.p[1][k] - t.p[0][k]; e2[k] = t.p[2][k] - t.p[0][k]; n[k] = t.n[0][k] + t.n[1][k] + t.n[2][k]; }
        const float cr[3] = {e1[1] * e2[2] - e1[2] * e2[1], e1[2] * e2[0] - e1[0] * e2[2], e1[0] * e2[1] - e1[1] * e2[0]};
        if (cr[0] * n[0] + cr[1] * n[1] + cr[2] * n[2] < 0) std::swap(c[1], c[2]);
        int mat = order[j] < (int)triMaterial.size() ? triMaterial[order[j]] : 0;
        if (mat < 0 || mat >= (int)materials.size()) mat = 0;
        for (int k = 0; k < 3; ++k) {
            g.p0[k] = t.p[c[0]][k];
            g.e1[k] = t.p[c[1]][k] - t.p[c[0]][k];
            g.e2[k] = t.p[c[2]][k] - t.p[c[0]][k];
            g.n0[k] = t.n[c[0]][k]; g.n1[k] = t.n[c[1]][k]; g.n2[k] = t.n[c[2]][k];
        }
        for (int k = 0; k < 2; ++k) { g.uva[k] = t.uv[c[0]][k]; g.uva[2 + k] = t.uv[c[1]][k]; g.uvb[k] = t.uv[c[2]][k]; }
        g.uvb[2] = t.piece; g.uvb[3] = 0;
        std::memcpy(&g.p0[3], &mat, 4);
        g.e1[3] = g.e2[3] = g.n0[3] = g.n1[3] = g.n2[3] = 0;
    }
    // Node fields a and count go to the shader as int bits in the vec4s' w.
    upload(st.nodes, nodes.data(), nodes.size() * sizeof(GpuNode));
    upload(st.tris, gpuTris.data(), gpuTris.size() * sizeof(GpuTri));
    sendMaterials();
    st.nodeCount = (int)nodes.size();
    float diag = 0;
    if (!tris.empty()) for (int k = 0; k < 3; ++k) diag += (scene.hi[k] - scene.lo[k]) * (scene.hi[k] - scene.lo[k]);
    st.rayEps = std::max(1e-7f, std::sqrt(diag) * 2e-6f);
    st.bumpEps = std::max(1e-6f, std::sqrt(diag) * 2e-5f); // Bump's step: fine against the part, well above float noise
    restart();
}

void traceEnvironment(unsigned texture, const std::vector<float>& rgb, int width, int height) {
    if (!st.ready) return;
    st.envTex = texture;
    st.envSampling = false;
    restart();
    if (rgb.empty() || width <= 0 || height <= 0) return;
    // A coarser grid of the image's brightness, each cell weighted by the solid angle it covers (sin of its polar
    // angle), plus a floor so every direction can still be chosen.
    const int W = std::min(width, 1024), H = std::max(1, std::min(height, 512));
    std::vector<float> weight(size_t(W) * H, 0.0f);
    for (int y = 0; y < H; ++y) {
        const int y0 = y * height / H, y1 = std::max(y0 + 1, (y + 1) * height / H);
        const float s = (float)std::sin(3.14159265358979 * (y + 0.5) / H);
        for (int x = 0; x < W; ++x) {
            const int x0 = x * width / W, x1 = std::max(x0 + 1, (x + 1) * width / W);
            double sum = 0;
            int n = 0;
            for (int yy = y0; yy < y1; ++yy)
                for (int xx = x0; xx < x1; ++xx, ++n) {
                    const float* p = &rgb[(size_t(yy) * width + xx) * 3];
                    sum += 0.2126 * p[0] + 0.7152 * p[1] + 0.0722 * p[2];
                }
            weight[size_t(y) * W + x] = float(sum / std::max(1, n)) * s;
        }
    }
    double mean = 0;
    for (float v : weight) mean += v;
    mean /= weight.size();
    if (!(mean > 0)) return;
    for (float& v : weight) v += float(mean * 0.02);
    mean *= 1.02;
    std::vector<float> data;
    data.reserve(size_t(H + 1) + size_t(H) * (W + 1) + weight.size());
    std::vector<double> rowSum(H, 0);
    for (int y = 0; y < H; ++y) for (int x = 0; x < W; ++x) rowSum[y] += weight[size_t(y) * W + x];
    const double total = std::accumulate(rowSum.begin(), rowSum.end(), 0.0);
    double acc = 0;
    data.push_back(0);
    for (int y = 0; y < H; ++y) { acc += rowSum[y]; data.push_back(y == H - 1 ? 1.0f : float(acc / total)); }
    for (int y = 0; y < H; ++y) {
        double a = 0;
        data.push_back(0);
        for (int x = 0; x < W; ++x) { a += weight[size_t(y) * W + x]; data.push_back(x == W - 1 ? 1.0f : float(a / rowSum[y])); }
    }
    data.insert(data.end(), weight.begin(), weight.end());
    upload(st.envBuf, data.data(), data.size() * sizeof(float));
    st.envW = W; st.envH = H; st.envMean = float(mean);
    st.envSampling = true;
}

void traceStep(const TraceView& view, double frameMs, int maxSamples) {
    if (!st.ready || view.width <= 0 || view.height <= 0) return;
    if (!st.hasLast || !(view == st.last)) { st.last = view; st.hasLast = true; restart(); }
    if (!st.image || st.imageW != view.width || st.imageH != view.height) {
        sizeImage(st.image, kRgba32f, view.width, view.height);
        st.imageW = view.width; st.imageH = view.height;
        restart();
    }
    if (st.samples >= maxSamples) { denoiseImage(true, false); return; }
    if (st.samples == 0) {
        st.guiding = st.denoise;
        if (st.guiding && (!st.guide[0] || st.guideW != view.width || st.guideH != view.height)) {
            for (unsigned& image : st.guide) sizeImage(image, kRgba32f, view.width, view.height);
            st.guideW = view.width; st.guideH = view.height;
        }
    }
    // As many samples as the frame has time for, by what the last ones took; one after a restart, so while the view moves.
    st.traceTime.poll();
    const int fit = st.samples > 0 && st.traceTime.ms > 0 ? int(std::min(64.0, frameMs / st.traceTime.ms)) : 1;
    const int spp = std::max(1, std::min({fit, st.lastSpp * 2, maxSamples - st.samples}));
    st.lastSpp = spp;
    const unsigned p = st.compute;
    gl.UseProgram(p);
    auto at = [&](const char* name) { return gl.GetUniformLocation(p, name); };
    auto set1i = [&](const char* name, int v) { gl.Uniform1i(at(name), v); };
    auto set1f = [&](const char* name, float v) { gl.Uniform1f(at(name), v); };
    auto set3 = [&](const char* name, const double* v) { gl.Uniform3f(at(name), (float)v[0], (float)v[1], (float)v[2]); };
    set3("eye", view.eye); set3("camRight", view.right); set3("camUp", view.up); set3("camBack", view.back);
    set1f("tanHalf", (float)view.tanHalf); set1f("orthoHalf", (float)view.orthoHalf); set1f("bgTanHalf", (float)view.bgTanHalf);
    set1i("sizeX", view.width); set1i("sizeY", view.height);
    set1i("frame", st.samples); set1i("spp", spp); set1i("have", st.samples);
    set1i("maxBounces", view.maxBounces); set1i("showEnv", view.showEnvironment ? 1 : 0); set1i("nodeCount", st.nodeCount);
    set1f("rayEps", st.rayEps); set1f("clampMax", 10.0f); set1f("bumpEps", st.bumpEps * st.unitScale); set1f("unitScale", st.unitScale); set1f("nodeTexel", st.nodeTexel);
    set1i("guiding", st.guiding ? 1 : 0);
    set1i("envW", st.envW); set1i("envH", st.envH); set1i("envSampling", st.envSampling ? 1 : 0); set1f("envMean", st.envMean);
    const TraceGround& gr = view.ground;
    set1f("groundOn", gr.on); set1f("groundAt", gr.at); set1f("groundFloor", gr.floor); set1f("groundFloorReach", gr.floorReach);
    set1f("groundShadow", gr.shadow); set1f("groundShadowReach", gr.shadowReach); set1f("groundReflect", gr.reflect); set1f("groundReflectReach", gr.reflectReach);
    set1f("groundBlur", gr.blur); set1f("groundWhite", gr.white);
    gl.Uniform3f(at("groundN"), gr.n[0], gr.n[1], gr.n[2]); gl.Uniform3f(at("groundCenter"), gr.center[0], gr.center[1], gr.center[2]);
    gl.UniformMatrix3fv(at("envTurn"), 1, 0, view.envTurn);
    gl.ActiveTexture(0x84C1);
    glBindTexture(GL_TEXTURE_2D, st.envTex);
    set1i("env", 1);
    // Placeholders for anything not given yet: every binding needs a buffer.
    if (!st.envBuf) upload(st.envBuf, nullptr, 0);
    if (!st.params) upload(st.params, nullptr, 0);
    if (!st.imgPix) { upload(st.imgPix, nullptr, 0); upload(st.imgInfo, nullptr, 0); }
    if (!st.nodes) { upload(st.nodes, nullptr, 0); upload(st.tris, nullptr, 0); upload(st.mats, nullptr, 0); }
    cx.BindImageTexture(0, st.image, 0, 0, 0, kReadWrite, kRgba32f);
    cx.BindBufferBase(kShaderStorage, 1, st.nodes);
    cx.BindBufferBase(kShaderStorage, 2, st.tris);
    cx.BindBufferBase(kShaderStorage, 3, st.mats);
    cx.BindBufferBase(kShaderStorage, 4, st.envBuf);
    cx.BindBufferBase(kShaderStorage, 5, st.params);
    cx.BindBufferBase(kShaderStorage, 8, st.imgPix);
    cx.BindBufferBase(kShaderStorage, 9, st.imgInfo);
    if (st.guiding) for (int i = 0; i < 2; ++i) cx.BindImageTexture(1 + i, st.guide[i], 0, 0, 0, kReadWrite, kRgba32f);
    st.traceTime.start();
    cx.DispatchCompute(unsigned(view.width + 7) / 8, unsigned(view.height + 7) / 8, 1);
    cx.MemoryBarrier(0xFFFFFFFFu);
    st.traceTime.stop(spp);
    glBindTexture(GL_TEXTURE_2D, 0);
    gl.ActiveTexture(0x84C0);
    gl.UseProgram(0);
    st.samples += spp;
    denoiseImage(st.samples >= maxSamples, false);
}

// How much of an image shows each way when it fills a frame of another shape, its middle kept and its proportions too.
static void coverSpan(double frameW, double frameH, double imageW, double imageH, float span[2]) {
    const double k = (frameW / std::max(1.0, frameH)) / (imageW / std::max(1.0, imageH));
    span[0] = float(std::min(1.0, k)); span[1] = float(std::min(1.0, 1 / k));
}
void tracePresent(const float rect[4], float exposure, float checkerPx, unsigned checkerA, unsigned checkerB, const TraceBackdrop* backdrop) {
    if (backdrop) { checkerA = backdrop->bottom; checkerB = backdrop->top; }
    if (!st.ready || !st.image) return;
    const unsigned p = st.present;
    gl.UseProgram(p);
    auto at = [&](const char* name) { return gl.GetUniformLocation(p, name); };
    gl.ActiveTexture(0x84C0);
    glBindTexture(GL_TEXTURE_2D, shownImage());
    gl.Uniform1i(at("accum"), 0);
    gl.Uniform1f(at("exposure"), exposure);
    gl.Uniform1i(at("showEnv"), st.last.showEnvironment ? 1 : 0);
    gl.Uniform4f(at("rect"), rect[0], rect[1], rect[2], rect[3]);
    gl.Uniform1f(at("checkerPx"), checkerPx);
    gl.Uniform1i(at("backdrop"), !backdrop ? 0 : backdrop->texture ? 2 : 1);
    gl.Uniform1i(at("under2"), 1);
    if (backdrop && backdrop->texture) {
        float span[2];
        coverSpan(rect[2], rect[3], backdrop->imageW, backdrop->imageH, span);
        gl.Uniform2f(at("span"), span[0], span[1]);
        gl.ActiveTexture(0x84C1);
        glBindTexture(GL_TEXTURE_2D, backdrop->texture);
        gl.ActiveTexture(0x84C0);
    }
    auto rgb = [](unsigned c, int shift) { return float((c >> shift) & 0xFF) / 255.0f; };
    gl.Uniform3f(at("checkerA"), rgb(checkerA, 16), rgb(checkerA, 8), rgb(checkerA, 0));
    gl.Uniform3f(at("checkerB"), rgb(checkerB, 16), rgb(checkerB, 8), rgb(checkerB, 0));
    glMatrixMode(GL_PROJECTION); glPushMatrix(); glLoadIdentity();
    glMatrixMode(GL_MODELVIEW); glPushMatrix(); glLoadIdentity();
    glDisable(GL_DEPTH_TEST); glDisable(GL_LIGHTING); glDisable(GL_BLEND);
    glBegin(GL_QUADS);
    glVertex2f(-1, -1); glVertex2f(1, -1); glVertex2f(1, 1); glVertex2f(-1, 1);
    glEnd();
    glMatrixMode(GL_PROJECTION); glPopMatrix();
    glMatrixMode(GL_MODELVIEW); glPopMatrix();
    gl.UseProgram(0);
    if (backdrop && backdrop->texture) { gl.ActiveTexture(0x84C1); glBindTexture(GL_TEXTURE_2D, 0); gl.ActiveTexture(0x84C0); }
    glBindTexture(GL_TEXTURE_2D, 0);
}

// The view's `display` on the CPU, for saved images: exposure, then Blender's AgX (agxView, gpu.h).
void agxDisplay(const float in[3], float exposure, float out[3]) {
    const float c[3] = {in[0] * exposure, in[1] * exposure, in[2] * exposure};
    agxView(c, out);
}

bool traceStats(int& badPixels, double& coverage, double& meanLuminance) {
    badPixels = 0; coverage = 0; meanLuminance = 0;
    if (!st.ready || !st.image || st.samples == 0) return false;
    std::vector<float> px(size_t(st.imageW) * st.imageH * 4);
    glBindTexture(GL_TEXTURE_2D, st.image);
    glGetTexImage(GL_TEXTURE_2D, 0, GL_RGBA, GL_FLOAT, px.data());
    glBindTexture(GL_TEXTURE_2D, 0);
    double lum = 0, alpha = 0;
    for (size_t i = 0; i < px.size(); i += 4) {
        bool bad = false;
        for (int k = 0; k < 4; ++k) bad = bad || !std::isfinite(px[i + k]) || px[i + k] < 0;
        if (bad) { ++badPixels; continue; }
        alpha += px[i + 3];
        if (px[i + 3] > 0.5f) lum += (0.2126 * px[i] + 0.7152 * px[i + 1] + 0.0722 * px[i + 2]) / px[i + 3];
    }
    const double n = double(px.size() / 4);
    coverage = alpha / n;
    size_t covered = 0;
    for (size_t i = 3; i < px.size(); i += 4) if (px[i] > 0.5f) ++covered;
    meanLuminance = covered ? lum / covered : 0;
    return true;
}

bool traceSavePng(const std::string& path, float exposure, std::string* why, const TraceBackdrop* backdrop) {
    auto fail = [&](const std::string& text) { if (why) *why = text; return false; };
    if (!st.ready || !st.image || st.samples == 0) return fail("nothing has been rendered yet");
    denoiseImage(true, true); // on the processor where the view isn't denoised
    if (!st.cleanError.empty()) return fail(st.cleanError);
    const int w = st.imageW, h = st.imageH;
    std::vector<float> px(size_t(w) * h * 4);
    glBindTexture(GL_TEXTURE_2D, shownImage());
    glGetTexImage(GL_TEXTURE_2D, 0, GL_RGBA, GL_FLOAT, px.data());
    glBindTexture(GL_TEXTURE_2D, 0);
    std::vector<unsigned char> image; // the picture behind, back from the GPU
    float span[2] = {1, 1};
    if (backdrop && backdrop->texture) {
        image.resize(size_t(backdrop->imageW) * backdrop->imageH * 4);
        glBindTexture(GL_TEXTURE_2D, backdrop->texture);
        glPixelStorei(GL_PACK_ALIGNMENT, 1);
        glGetTexImage(GL_TEXTURE_2D, 0, GL_RGBA, GL_UNSIGNED_BYTE, image.data());
        glPixelStorei(GL_PACK_ALIGNMENT, 4);
        glBindTexture(GL_TEXTURE_2D, 0);
        coverSpan(w, h, backdrop->imageW, backdrop->imageH, span);
    }
    auto imageAt = [&](int x, int y, int k) { // k: 0 red, 1 green, 2 blue, blended between the four nearest
        const int iw = backdrop->imageW, ih = backdrop->imageH;
        const double u = std::clamp((0.5 + ((x + 0.5) / w - 0.5) * span[0]) * iw - 0.5, 0.0, iw - 1.0), v = std::clamp((0.5 + ((y + 0.5) / h - 0.5) * span[1]) * ih - 0.5, 0.0, ih - 1.0);
        const int x0 = int(u), y0 = int(v), x1 = std::min(x0 + 1, iw - 1), y1 = std::min(y0 + 1, ih - 1);
        auto px = [&](int xx, int yy) { return double(image[(size_t(yy) * iw + xx) * 4 + k]); };
        const double fx = u - x0, fy = v - y0;
        return float((px(x0, y0) * (1 - fx) + px(x1, y0) * fx) * (1 - fy) + (px(x0, y1) * (1 - fx) + px(x1, y1) * fx) * fy);
    };
    std::vector<unsigned char> bgra(size_t(w) * h * 4);
    for (int y = 0; y < h; ++y)
        for (int x = 0; x < w; ++x) {
            const float* p = &px[(size_t(h - 1 - y) * w + x) * 4]; // GL's rows go up, the file's down
            unsigned char* o = &bgra[(size_t(y) * w + x) * 4];
            const float a = st.last.showEnvironment ? 1.0f : std::clamp(p[3], 0.0f, 1.0f);
            const float c[3] = {p[0] / std::max(a, 1e-4f), p[1] / std::max(a, 1e-4f), p[2] / std::max(a, 1e-4f)};
            float d[3];
            agxDisplay(c, exposure, d);
            o[0] = (unsigned char)std::lround(d[2] * 255); o[1] = (unsigned char)std::lround(d[1] * 255); o[2] = (unsigned char)std::lround(d[0] * 255);
            o[3] = (unsigned char)std::lround(a * 255);
            if (backdrop && a < 1) { // over the view's background, as on screen
                const float up = 1 - (y + 0.5f) / h;
                for (int k = 0; k < 3; ++k) {
                    const float under = !image.empty() ? imageAt(x, y, 2 - k) : float(backdrop->bottom >> (8 * k) & 255) * (1 - up) + float(backdrop->top >> (8 * k) & 255) * up;
                    o[k] = (unsigned char)std::lround(under * (1 - a) + o[k] * a);
                }
                o[3] = 255;
            }
        }
    return writePngBgra(path, w, h, bgra, why);
}

bool writePngBgra(const std::string& path, int w, int h, const std::vector<unsigned char>& bgra, std::string* why) {
    auto fail = [&](const std::string& text) { if (why) *why = text; return false; };
    IWICImagingFactory* factory = nullptr;
    IWICStream* stream = nullptr;
    IWICBitmapEncoder* encoder = nullptr;
    IWICBitmapFrameEncode* frame = nullptr;
    const int wlen = MultiByteToWideChar(CP_UTF8, 0, path.c_str(), -1, nullptr, 0);
    std::wstring wpath(size_t(std::max(wlen, 1)), L'\0');
    MultiByteToWideChar(CP_UTF8, 0, path.c_str(), -1, wpath.data(), wlen);
    WICPixelFormatGUID format = GUID_WICPixelFormat32bppBGRA;
    bool ok = SUCCEEDED(CoCreateInstance(CLSID_WICImagingFactory, nullptr, CLSCTX_INPROC_SERVER, IID_PPV_ARGS(&factory))) &&
              SUCCEEDED(factory->CreateStream(&stream)) && SUCCEEDED(stream->InitializeFromFilename(wpath.c_str(), GENERIC_WRITE)) &&
              SUCCEEDED(factory->CreateEncoder(GUID_ContainerFormatPng, nullptr, &encoder)) && SUCCEEDED(encoder->Initialize(stream, WICBitmapEncoderNoCache)) &&
              SUCCEEDED(encoder->CreateNewFrame(&frame, nullptr)) && SUCCEEDED(frame->Initialize(nullptr)) && SUCCEEDED(frame->SetSize(w, h)) &&
              SUCCEEDED(frame->SetPixelFormat(&format)) && format == GUID_WICPixelFormat32bppBGRA &&
              SUCCEEDED(frame->WritePixels(h, UINT(w * 4), UINT(bgra.size()), const_cast<unsigned char*>(bgra.data()))) && SUCCEEDED(frame->Commit()) && SUCCEEDED(encoder->Commit());
    if (frame) frame->Release();
    if (encoder) encoder->Release();
    if (stream) stream->Release();
    if (factory) factory->Release();
    return ok ? true : fail("the PNG couldn't be written to " + path);
}

} // namespace anvil
