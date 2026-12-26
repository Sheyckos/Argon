#include "matpreview.h"
#include <algorithm>
#include <cmath>
#include <thread>

namespace anvil {
namespace {
const float kPi = 3.14159265f;
struct V3 {
    float x = 0, y = 0, z = 0;
    V3 operator+(V3 o) const { return {x + o.x, y + o.y, z + o.z}; }
    V3 operator-(V3 o) const { return {x - o.x, y - o.y, z - o.z}; }
    V3 operator*(float s) const { return {x * s, y * s, z * s}; }
    V3 operator*(V3 o) const { return {x * o.x, y * o.y, z * o.z}; }
};
float dot(V3 a, V3 b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
V3 cross(V3 a, V3 b) { return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x}; }
V3 unit(V3 a) { return a * (1 / std::sqrt(std::max(dot(a, a), 1e-20f))); }

// The set is the user's own Blender scene, number for number, in its axes; lengths are in ball radii, hence kUnit.
const float kUnit = 1 / 0.367f;
const float kFloorX0 = -4 * kUnit, kFloorX1 = 3.5f * kUnit, kFloorY0 = -3.5f * kUnit, kFloorY1 = 4 * kUnit;
const float kCorner = 2.852f * kUnit, kTile = 0.5f * kUnit; // the corner behind the camera is round
// The checker's colors with the faint sheen of its rough surface in them, fitted to Blender's render: color * 0.934 + 0.026.
const V3 kLightTile{0.5013f, 0.4791f, 0.4523f}, kDarkTile{0.1452f, 0.1399f, 0.1336f};
const V3 kLamp = V3{1.244487f, -4.615811f, 3.814945f} * kUnit; // a sphere of light, 1000 W
const float kLampSize = 0.77f * kUnit, kLampWatts = 1000, kWorldGray = 0.05088f;
struct Ground { float t; V3 p, albedo; };
bool ground(V3 o, V3 d, Ground& hit) {
    if (d.z > -1e-6f) return false;
    hit.t = -o.z / d.z;
    if (hit.t < 1e-4f) return false;
    hit.p = o + d * hit.t;
    hit.p.z = 0;
    const float x = hit.p.x, y = hit.p.y;
    if (x < kFloorX0 || x > kFloorX1 || y < kFloorY0 || y > kFloorY1) return false;
    const float cx = x - (kFloorX1 - kCorner), cy = (kFloorY0 + kCorner) - y;
    if (cx > 0 && cy > 0 && cx * cx + cy * cy > kCorner * kCorner) return false;
    hit.albedo = ((int)std::floor(x / kTile) + (int)std::floor(y / kTile)) & 1 ? kLightTile : kDarkTile;
    return true;
}
// The i-th of `of` directions from p spread over the lamp as seen from there; solid: the angle they share.
float bits(unsigned i);
V3 towardLamp(V3 p, int i, int of, int turn, float& solid) {
    const V3 to = kLamp - p, axis = unit(to), side = unit(cross(std::abs(axis.z) < 0.9f ? V3{0, 0, 1} : V3{1, 0, 0}, axis)), over = cross(axis, side);
    const float narrow = std::sqrt(std::max(0.0f, 1 - kLampSize * kLampSize / dot(to, to))); // cosine of the edge
    solid = 2 * kPi * (1 - narrow);
    const float c = 1 - (i + (turn + 0.5f) / 16) / of * (1 - narrow), s = std::sqrt(std::max(0.0f, 1 - c * c)), phi = 2 * kPi * (bits(i) + turn * 0.618034f);
    return side * (s * std::cos(phi)) + over * (s * std::sin(phi)) + axis * c;
}
bool hitsLamp(V3 o, V3 d, float& t) {
    const V3 to = kLamp - o;
    const float b = dot(to, d), disc = b * b - dot(to, to) + kLampSize * kLampSize;
    if (disc <= 0 || b <= 0) return false;
    t = b - std::sqrt(disc);
    return true;
}
// The shape: a ball of radius 1, or a box turned about z. Standing on the floor.
struct Solid {
    bool ball = true;
    V3 half, center{0, 0, 1};
    float c = 1, s = 0, reach = 1; // reach: of a ball round it
    explicit Solid(PreviewShape shape) {
        if (shape == PreviewShape::Ball) return;
        ball = false;
        const bool cube = shape == PreviewShape::Cube;
        half = (cube ? V3{0.318851f, 0.318851f, 0.318851f} : V3{0.388587f, 0.0025f, 0.388587f}) * kUnit;
        center = (cube ? V3{-0.157311f, 0.142429f, 0} : V3{0.069828f, -0.037098f, 0}) * kUnit;
        center.z = half.z;
        reach = std::sqrt(dot(half, half));
        const float turn = (cube ? -10.0f : 80.0f) * kPi / 180;
        c = std::cos(turn); s = std::sin(turn);
    }
    V3 toWorld(V3 v) const { return {c * v.x - s * v.y, s * v.x + c * v.y, v.z}; }
    V3 toOwn(V3 v) const { return {c * v.x + s * v.y, -s * v.x + c * v.y, v.z}; }
    // Where a ray enters and leaves; false when it misses.
    bool cross2(V3 o, V3 d, float& t0, float& t1) const {
        o = toOwn(o - center); d = toOwn(d);
        if (ball) {
            const float b = dot(o, d), disc = b * b - dot(o, o) + 1;
            if (disc <= 0) return false;
            const float q = std::sqrt(disc);
            t0 = -b - q; t1 = -b + q;
            return t1 > 0;
        }
        t0 = -1e30f; t1 = 1e30f;
        const float os[3] = {o.x, o.y, o.z}, ds[3] = {d.x, d.y, d.z}, hs[3] = {half.x, half.y, half.z};
        for (int k = 0; k < 3; ++k) {
            if (std::abs(ds[k]) < 1e-9f) { if (std::abs(os[k]) > hs[k]) return false; continue; }
            float a = (-hs[k] - os[k]) / ds[k], b = (hs[k] - os[k]) / ds[k];
            if (a > b) std::swap(a, b);
            t0 = std::max(t0, a); t1 = std::min(t1, b);
        }
        return t0 < t1 && t1 > 0;
    }
    V3 ownNormal(V3 p) const { // at a point on it, on its own axes
        if (ball) return unit(p);
        const float a[3] = {std::abs(p.x) / half.x, std::abs(p.y) / half.y, std::abs(p.z) / half.z};
        if (a[2] >= a[0] && a[2] >= a[1]) return {0, 0, p.z > 0 ? 1.0f : -1.0f};
        return a[0] >= a[1] ? V3{p.x > 0 ? 1.0f : -1.0f, 0, 0} : V3{0, p.y > 0 ? 1.0f : -1.0f, 0};
    }
};
// --- Glass ---
float fresnel(float c, float eta) { // what a smooth surface reflects, c the cosine to it and eta the IOR left over the one entered
    const float k = 1 - eta * eta * (1 - c * c);
    if (k <= 0) return 1;
    const float t = std::sqrt(k), a = (eta * c - t) / (eta * c + t), b = (c - eta * t) / (c + eta * t);
    return (a * a + b * b) / 2;
}
V3 refracted(V3 d, V3 m, float eta) { // m against d; only where fresnel is under 1
    const float c = -dot(d, m);
    return unit(d * eta + m * (eta * c - std::sqrt(std::max(0.0f, 1 - eta * eta * (1 - c * c)))));
}
V3 bent(V3 n, float alpha, float a, float b) { // n turned as a rough surface's facets are (GGX)
    if (alpha < 0.0016f) return n;
    const V3 side = unit(cross(std::abs(n.z) < 0.9f ? V3{0, 0, 1} : V3{1, 0, 0}, n)), over = cross(n, side);
    const float c = std::sqrt((1 - b) / (1 + (alpha * alpha - 1) * b)), s = std::sqrt(std::max(0.0f, 1 - c * c));
    return side * (s * std::cos(2 * kPi * a)) + over * (s * std::sin(2 * kPi * a)) + n * c;
}
// A ray let into the glass at p along d, followed as it bounces inside: each time it meets the surface, out(where, which
// way, how much) gets the share that leaves, and the rest goes on. So one ray gives the whole picture, without grain.
// The upright square has no inside, as in the user's scene: it bends the ray once.
template <class Out> void throughGlass(const Solid& solid, bool sheet, V3 p, V3 d, float ior, float alpha, float turn, Out out) {
    if (sheet) { out(p, d, 1.0f); return; }
    auto part = [](float v) { return v - std::floor(v); };
    float left = 1;
    for (int i = 0; i < 16 && left > 0.004f; ++i) {
        float t0, t1;
        if (!solid.cross2(p, d, t0, t1)) return;
        p = p + d * t1;
        const V3 flat = solid.toWorld(solid.ownNormal(solid.toOwn(p - solid.center)));
        // A box stands right on the floor: Blender finds the floor there about as often as the glass's own bottom, so
        // half is seen straight, as through glass touching it.
        if (!solid.ball && flat.z < -0.99f && p.z < 1e-3f) { out(p, d, left * 0.5f); left *= 0.5f; }
        V3 m = bent(flat, alpha, turn + bits(i * 7 + 3), part(turn * 7.31f + bits(i * 5 + 2)) * 0.98f);
        if (dot(d, m) < 0.02f) m = flat;
        const float F = fresnel(std::max(0.0f, dot(d, m)), ior);
        if (F < 1) {
            const V3 leave = refracted(d, m * -1.0f, ior);
            if (dot(leave, flat) > 0) out(p, leave, left * (1 - F));
        }
        left *= F;
        d = unit(d - m * (2 * dot(d, m)));
        if (dot(d, flat) > 0) d = unit(d - flat * (2 * dot(d, flat)));
        p = p - flat * 1e-4f;
    }
}
// The light a glass shape throws on the floor, in place of a plain shadow: rays from the lamp and the environment, sent
// through it and added up where they land.
const float kIndirectCap = 10;
struct Caustics {
    static const int N = 200;
    static constexpr float kHalf = 5; // the square of floor round the shape it covers
    std::vector<V3> cells; // the environment's, then the lamp's
    V3 read(V3 p, size_t layer) const {
        if (cells.empty()) return {};
        const float x = (p.x / kHalf + 1) * N / 2 - 0.5f, y = (p.y / kHalf + 1) * N / 2 - 0.5f;
        const int i = (int)std::floor(x), j = (int)std::floor(y);
        if (i < 0 || j < 0 || i >= N - 1 || j >= N - 1) return {};
        const float a = x - i, b = y - j;
        const V3* c = &cells[layer * N * N + size_t(j) * N + i];
        return (c[0] * (1 - a) + c[1] * a) * (1 - b) + (c[N] * (1 - a) + c[N + 1] * a) * b;
    }
    // On a floor of this color. Cycles caps each indirect sample at 10, so the lamp seen by way of the floor and the glass is dimmed.
    V3 at(V3 p, V3 albedo, float lamp) const { return read(p, 0) + read(p, 1) * std::min(1.0f, kIndirectCap / std::max(1.0f, lamp * albedo.x)); }
    void land(V3 p, V3 d, V3 light, size_t layer) {
        if (d.z > -1e-4f) return;
        const V3 q = p + d * (std::max(0.0f, p.z) / -d.z);
        const float x = (q.x / kHalf + 1) * N / 2 - 0.5f, y = (q.y / kHalf + 1) * N / 2 - 0.5f;
        const int i = (int)std::floor(x), j = (int)std::floor(y);
        if (i < 0 || j < 0 || i >= N - 1 || j >= N - 1) return;
        const float a = x - i, b = y - j;
        V3* c = &cells[layer * N * N + size_t(j) * N + i];
        c[0] = c[0] + light * ((1 - a) * (1 - b)); c[1] = c[1] + light * (a * (1 - b));
        c[N] = c[N] + light * ((1 - a) * b); c[N + 1] = c[N + 1] + light * (a * b);
    }
};
Caustics causticsOf(const Solid& solid, bool sheet, const PreviewLight& light, V3 tint, float clear, float ior, float alpha, int rays, int threads) {
    Caustics map;
    if (clear <= 0.01f) return map;
    alpha = std::max(alpha, 0.4f); // Cycles blurs glass this much for light come by way of a matte surface (Filter Glossy 1)
    const size_t whole = size_t(map.N) * map.N * 2;
    const float wide = solid.reach * 1.1f, area = kPi * wide * wide, cell = 2 * map.kHalf / map.N;
    auto send = [&](Caustics& map, size_t layer, V3 toward, V3 axis, float a, float b, float turn, V3 power) { // from a point on a disc through the middle, square to axis
        const V3 side = unit(cross(std::abs(axis.z) < 0.9f ? V3{0, 0, 1} : V3{1, 0, 0}, axis)), over = cross(axis, side);
        const float r = wide * std::sqrt(a);
        const V3 on = solid.center + side * (r * std::cos(2 * kPi * b)) + over * (r * std::sin(2 * kPi * b));
        const V3 d = (toward.x == 0 && toward.y == 0 && toward.z == 0 ? axis : unit(toward - on)) * -1.0f, o = on - d * (4 * wide);
        float t0, t1;
        if (!solid.cross2(o, d, t0, t1) || t0 <= 0) return;
        const V3 p = o + d * t0;
        if (p.z < 0) return;
        const V3 flat = solid.toWorld(solid.ownNormal(solid.toOwn(p - solid.center)));
        V3 m = bent(flat, alpha, turn, b);
        if (dot(d, m) > -0.02f) m = flat;
        const float F = fresnel(-dot(d, m), 1 / ior);
        map.land(p, d - m * (2 * dot(d, m)), power * F, layer);
        const V3 in = refracted(d, m, 1 / ior);
        if (dot(in, flat) >= 0) return;
        throughGlass(solid, sheet, p - flat * 1e-4f, in, ior, alpha, turn, [&](V3 q, V3 leave, float share) { map.land(q, leave, power * tint * ((1 - F) * share), layer); });
    };
    const float each = clear / (cell * cell);
    int up = 0;
    for (const PreviewLight::Sample& s : light.samples) up += s.d[2] > 0;
    const int per = std::max(1, rays / std::max(1, up));
    std::vector<Caustics> parts(threads);
    auto share = [&](int which) {
    Caustics& part = parts[which];
    part.cells.resize(whole);
    if (light.lamp > 0) {
        float solidAngle = 0;
        const V3 axis = unit(kLamp - solid.center);
        towardLamp(solid.center, 0, 1, 0, solidAngle);
        const float power = light.lamp * solidAngle * area / rays * each;
        for (int i = which; i < rays; i += threads) { // golden-ratio steps: evenly spread in all four at once
            const float f = 2 * kPi * float(std::fmod(i * 0.5698403, 1.0)), rr = kLampSize * std::sqrt(float(std::fmod(i * 0.7548777, 1.0)));
            // A disc facing the shape stands for the lamp's sphere.
            const V3 side = unit(cross({0, 0, 1}, axis)), over = cross(axis, side);
            send(part, 1, kLamp + side * (rr * std::cos(f)) + over * (rr * std::sin(f)), axis, (i + 0.5f) / rays, bits(i), float(std::fmod(i * 0.6180340, 1.0)), V3{power, power, power});
        }
    }
    int k = 0;
    for (const PreviewLight::Sample& s : light.samples) {
        if (s.d[2] <= 0) continue;
        const V3 power = V3{s.c[0], s.c[1], s.c[2]} * (area / per / light.samples.size() * each);
        for (int i = 0; i < per; ++i, ++k) if (k % threads == which) send(part, 0, {}, {s.d[0], s.d[1], s.d[2]}, std::fmod((i + 0.5f) / per + bits(k / per), 1.0f), float(std::fmod(k * 0.6180340, 1.0)), float(std::fmod(k * 0.7548777, 1.0)), power);
    }
    };
    std::vector<std::thread> pool;
    for (int t = 0; t < threads; ++t) pool.emplace_back(share, t);
    for (std::thread& t : pool) t.join();
    map.cells = std::move(parts[0].cells);
    for (int t = 1; t < threads; ++t) for (size_t i = 0; i < whole; ++i) map.cells[i] = map.cells[i] + parts[t].cells[i];
    // A light blur takes the last grain off.
    for (int pass = 0; pass < 2; ++pass) {
        std::vector<V3> next(map.cells.size());
        for (size_t layer = 0; layer < whole; layer += whole / 2) for (int y = 1; y + 1 < map.N; ++y)
            for (int x = 1; x + 1 < map.N; ++x) {
                const V3* c = &map.cells[layer + size_t(y) * map.N + x];
                next[layer + size_t(y) * map.N + x] = c[0] * 0.25f + (c[-1] + c[1] + c[-map.N] + c[map.N]) * 0.125f + (c[-map.N - 1] + c[-map.N + 1] + c[map.N - 1] + c[map.N + 1]) * 0.0625f;
            }
        map.cells = std::move(next);
    }
    return map;
}

// The scene's camera: a 93 mm lens on a 36 mm sensor.
const V3 kEye = V3{2.629538f, -2.55248f, 1.615f} * kUnit;
const V3 kRight{0.694658f, 0.71934f, 0}, kUp{-0.234194f, 0.226159f, 0.945519f}, kFront{-0.680149f, 0.656812f, -0.325568f};
struct View { // the rays of a picture's samples
    int W, H;
    float u0, v0, u, v; // the middle and half the size, at distance 1
    View(PreviewShape shape, PreviewSize size) : W(size.w * kPreviewSamples), H(size.h * kPreviewSamples), u0(0), v0(0) {
        // Framed by its height, as Blender's is: a wider picture shows more floor. A narrow one keeps the whole shape in.
        v = std::max(18.0f / 93 * 1080 / 1752, 0.1f * H / W);
        if (size.alone) { // tight round the shape
            const Solid solid(shape);
            float lo[2] = {1e9f, 1e9f}, hi[2] = {-1e9f, -1e9f};
            for (int i = 0; i < 8; ++i) {
                const V3 to = solid.center - kEye + (solid.ball ? V3{} : solid.toWorld({i & 1 ? solid.half.x : -solid.half.x, i & 2 ? solid.half.y : -solid.half.y, i & 4 ? solid.half.z : -solid.half.z}));
                const float far = dot(to, kFront), at[2] = {dot(to, kRight) / far, dot(to, kUp) / far}, r = solid.ball ? 1 / std::sqrt(dot(to, to) - 1) : 0;
                for (int k = 0; k < 2; ++k) { lo[k] = std::min(lo[k], at[k] - r); hi[k] = std::max(hi[k], at[k] + r); }
            }
            u0 = (lo[0] + hi[0]) / 2; v0 = (lo[1] + hi[1]) / 2;
            v = std::max(hi[0] - lo[0], hi[1] - lo[1]) / 2 * 1.03f;
        }
        u = v * W / H;
    }
    V3 ray(int x, int y) const { return unit(kFront + kRight * (u0 + ((x + 0.5f) / W * 2 - 1) * u) + kUp * (v0 + (1 - (y + 0.5f) / H * 2) * v)); }
};

V3 texel(const PreviewLight::Level& l, float u, float v) {
    const float x = u * l.w - 0.5f, y = std::clamp(v * l.h - 0.5f, 0.0f, l.h - 1.0f);
    const int x0 = (int)std::floor(x), y0 = (int)y, y1 = std::min(y0 + 1, l.h - 1);
    const float fx = x - x0, fy = y - y0;
    auto at = [&](int xx, int yy) { const float* p = &l.rgb[(size_t(yy) * l.w + (xx % l.w + l.w) % l.w) * 3]; return V3{p[0], p[1], p[2]}; };
    return (at(x0, y0) * (1 - fx) + at(x0 + 1, y0) * fx) * (1 - fy) + (at(x0, y1) * (1 - fx) + at(x0 + 1, y1) * fx) * fy;
}
V3 environment(const PreviewLight& light, V3 d, float level) {
    const float u = std::atan2(d.y, d.x) / (2 * kPi) + 0.5f, v = std::acos(std::clamp(d.z, -1.0f, 1.0f)) / kPi;
    level = std::clamp(level, 0.0f, light.levels.size() - 1.0f);
    const int a = (int)level, b = std::min(a + 1, (int)light.levels.size() - 1);
    const float f = level - a;
    const V3 low = texel(light.levels[a], u, v);
    return f < 0.01f ? low : low * (1 - f) + texel(light.levels[b], u, v) * f;
}
float bits(unsigned i) { // van der Corput
    i = (i << 16) | (i >> 16);
    i = ((i & 0x55555555u) << 1) | ((i & 0xAAAAAAAAu) >> 1);
    i = ((i & 0x33333333u) << 2) | ((i & 0xCCCCCCCCu) >> 2);
    i = ((i & 0x0F0F0F0Fu) << 4) | ((i & 0xF0F0F0F0u) >> 4);
    i = ((i & 0x00FF00FFu) << 8) | ((i & 0xFF00FF00u) >> 8);
    return i * 2.3283064365386963e-10f;
}
} // namespace

PreviewLight previewLight(const std::vector<float>& rgb, int w, int h, float exposure) {
    PreviewLight out;
    if (w < 1 || h < 1 || rgb.size() < size_t(w) * h * 3) return out;
    PreviewLight::Level first;
    first.w = std::min(w, 512); first.h = std::min(h, 256);
    first.rgb.resize(size_t(first.w) * first.h * 3);
    for (int y = 0; y < first.h; ++y)
        for (int x = 0; x < first.w; ++x) {
            const int x0 = int((long long)x * w / first.w), x1 = std::max(x0 + 1, int((long long)(x + 1) * w / first.w));
            const int y0 = int((long long)y * h / first.h), y1 = std::max(y0 + 1, int((long long)(y + 1) * h / first.h));
            double sum[3] = {0, 0, 0};
            for (int yy = y0; yy < y1; ++yy) for (int xx = x0; xx < x1; ++xx) for (int k = 0; k < 3; ++k) sum[k] += rgb[(size_t(yy) * w + xx) * 3 + k];
            for (int k = 0; k < 3; ++k) first.rgb[(size_t(y) * first.w + x) * 3 + k] = float(sum[k] / (double(x1 - x0) * (y1 - y0)) * exposure);
        }
    out.levels.push_back(std::move(first));
    while (out.levels.back().w > 8 && out.levels.back().h > 4) {
        const PreviewLight::Level& a = out.levels.back();
        PreviewLight::Level b;
        b.w = a.w / 2; b.h = a.h / 2;
        b.rgb.resize(size_t(b.w) * b.h * 3);
        for (int y = 0; y < b.h; ++y) for (int x = 0; x < b.w; ++x) for (int k = 0; k < 3; ++k) {
            auto at = [&](int xx, int yy) { return a.rgb[(size_t(yy) * a.w + xx) * 3 + k]; };
            b.rgb[(size_t(y) * b.w + x) * 3 + k] = (at(2 * x, 2 * y) + at(2 * x + 1, 2 * y) + at(2 * x, 2 * y + 1) + at(2 * x + 1, 2 * y + 1)) / 4;
        }
        out.levels.push_back(std::move(b));
    }
    // Directions by how much light their texel brings, plus a little of the mean so none is missed. Straight up is in too
    // (z > 0 only: what's under the floor lights nothing).
    const PreviewLight::Level& l = out.levels[out.levels.size() > 1 ? 1 : 0];
    std::vector<double> sums(size_t(l.w) * l.h + 1, 0.0);
    auto texelArea = [&](int y) { return 2 * kPi / l.w * (std::cos(kPi * y / l.h) - std::cos(kPi * (y + 1) / l.h)); };
    auto bright = [&](int x, int y) { const float* p = &l.rgb[(size_t(y) * l.w + x) * 3]; return 0.2126 * p[0] + 0.7152 * p[1] + 0.0722 * p[2]; };
    double mean = 0;
    const int rows = l.h / 2; // the upper half
    for (int y = 0; y < rows; ++y) for (int x = 0; x < l.w; ++x) mean += bright(x, y) / (double(rows) * l.w);
    auto weight = [&](int x, int y) { return y < rows ? (bright(x, y) + 0.1 * mean + 1e-6) * texelArea(y) : 0.0; };
    for (int y = 0; y < l.h; ++y) for (int x = 0; x < l.w; ++x) { const size_t i = size_t(y) * l.w + x; sums[i + 1] = sums[i] + weight(x, y); }
    const int count = 1024;
    for (int i = 0; i < count; ++i) {
        const double want = (i + 0.5) / count * sums.back();
        const size_t at = std::min(size_t(std::upper_bound(sums.begin(), sums.end(), want) - sums.begin()) - 1, sums.size() - 2);
        const int x = int(at % l.w), y = std::min(int(at / l.w), rows - 1);
        const float phi = ((x + bits(i * 2 + 1)) / l.w - 0.5f) * 2 * kPi, theta = (y + bits(i * 2 + 2)) / l.h * kPi;
        PreviewLight::Sample s;
        s.d[0] = std::sin(theta) * std::cos(phi); s.d[1] = std::sin(theta) * std::sin(phi); s.d[2] = std::cos(theta);
        const double over = texelArea(y) * sums.back() / weight(x, y);
        for (int k = 0; k < 3; ++k) s.c[k] = float(l.rgb[(size_t(y) * l.w + x) * 3 + k] * over);
        out.samples.push_back(s);
    }
    return out;
}

PreviewLight previewOwnLight() {
    PreviewLight out = previewLight(std::vector<float>(size_t(16) * 8 * 3, kWorldGray), 16, 8, 1);
    out.lamp = kLampWatts / (4 * kPi * kPi * 0.77f * 0.77f); // the light off each bit of its surface
    return out;
}

std::vector<PreviewPoint> previewPoints(PreviewShape shape, PreviewSize size) {
    const View frame(shape, size);
    const Solid solid(shape);
    std::vector<PreviewPoint> out;
    const int W = frame.W, H = frame.H;
    for (int y = 0; y < H; ++y)
        for (int x = 0; x < W; ++x) {
            const V3 d = frame.ray(x, y);
            float t0, t1;
            if (!solid.cross2(kEye, d, t0, t1)) continue;
            const V3 p = solid.toOwn(kEye + d * t0 - solid.center), n = solid.ownNormal(p);
            const V3 t = n.x * n.x + n.y * n.y < 1e-12f ? V3{1, 0, 0} : unit(cross({0, 0, 1}, n));
            PreviewPoint q;
            q.sample = y * W + x;
            q.p[0] = p.x; q.p[1] = p.y; q.p[2] = p.z;
            q.n[0] = n.x; q.n[1] = n.y; q.n[2] = n.z;
            q.t[0] = t.x; q.t[1] = t.y; q.t[2] = t.z;
            if (solid.ball) { q.uv[0] = std::atan2(p.y, p.x) / (2 * kPi) + 0.5f; q.uv[1] = p.z * 0.5f + 0.5f; }
            else {
                const V3 b = cross(n, t);
                auto across = [&](V3 a) { return dot(p, a) / (2 * (std::abs(a.x) * solid.half.x + std::abs(a.y) * solid.half.y + std::abs(a.z) * solid.half.z)) + 0.5f; };
                q.uv[0] = across(t); q.uv[1] = across(b);
            }
            out.push_back(q);
        }
    return out;
}

std::vector<float> previewRender(PreviewShape shape, const PreviewLight& light, const std::vector<PreviewPoint>& points, float transmission, float ior, PreviewSize size) {
    const View frame(shape, size);
    const int S = kPreviewSamples, W = frame.W, H = frame.H;
    std::vector<float> out(size_t(size.w) * size.h * 3, 0.0f);
    if (light.empty()) return out;
    const Solid solid(shape);
    std::vector<int> pointAt(size_t(W) * H, -1);
    for (size_t i = 0; i < points.size(); ++i) pointAt[points[i].sample] = (int)i;
    const int count = (int)light.samples.size(), picks = 64, stride = count / picks; // each sample takes every 16th, its 4 x 4 neighbors the others
    V3 open; // the environment's light on the bare floor
    for (const PreviewLight::Sample& s : light.samples) open = open + V3{s.c[0], s.c[1], s.c[2]} * (std::max(0.0f, s.d[2]) / count);
    // Glass: its light on the floor, from the shape's mean color and roughness.
    const bool sheet = shape == PreviewShape::Face;
    const float bend = std::max(1.0001f, ior);
    V3 mean;
    float meanRough = 0, meanClear = 0;
    for (const PreviewPoint& q : points) { mean = mean + V3{q.base[0], q.base[1], q.base[2]}; meanRough += q.rough; meanClear += transmission * (1 - q.metal); }
    const float one = 1.0f / std::max<size_t>(1, points.size());
    // Color is given for light gone in and out, so each crossing takes its square root, as Blender's Principled does.
    auto crossed = [](V3 c) { return V3{std::sqrt(std::max(0.0f, c.x)), std::sqrt(std::max(0.0f, c.y)), std::sqrt(std::max(0.0f, c.z))}; };
    auto tintOf = [&](V3 c) { return sheet ? crossed(c) : c; };
    const Caustics caustics = causticsOf(solid, sheet, light, tintOf(mean * one), meanClear * one, bend, meanRough * one * meanRough * one, size.alone ? 20000 : 80000, size.alone ? 2 : 4);
    auto lampOnFloor = [&](V3 p, int of, int turn, bool shadow) {
        if (light.lamp <= 0) return 0.0f;
        const V3 to = kLamp - p, mid = solid.center - p;
        const float d2 = dot(to, to), along = std::clamp(dot(mid, to) / d2, 0.0f, 1.0f), reach = solid.reach + kLampSize * along;
        const V3 off = mid - to * along;
        if (!shadow || dot(off, off) > reach * reach) return light.lamp * kPi * kLampSize * kLampSize / d2 * std::max(0.0f, to.z) / std::sqrt(d2); // nothing in the way
        float sum = 0, angle = 0, t0, t1;
        for (int i = 0; i < of; ++i) {
            const V3 d = towardLamp(p, i, of, turn, angle);
            sum += std::max(0.0f, d.z) * (solid.cross2(p + V3{0, 0, 1e-3f}, d, t0, t1) ? 0.0f : 1.0f);
        }
        return sum * angle * light.lamp / of;
    };
    const float lampNear = lampOnFloor({}, 16, 0, false);
    const V3 bounce = (open + V3{lampNear, lampNear, lampNear}) * ((kLightTile + kDarkTile) * 0.5f); // the floor's light on what faces it, over a full view of it
    // What a ray leaving the shape sees: the floor, with the shape's own shade on it roughly, the lamp, or the environment.
    auto seen = [&](V3 o, V3 d, float level, bool lamp, int shadows, int turn) {
        Ground g;
        const bool floor = ground(o, d, g);
        float t;
        if (lamp && light.lamp > 0 && hitsLamp(o, d, t) && !(floor && g.t < t)) return V3{light.lamp, light.lamp, light.lamp};
        if (!floor) return environment(light, d, level);
        const V3 to = solid.center - g.p;
        const float d2 = std::max(dot(to, to), 0.5f), shade = std::clamp(to.z / (d2 * std::sqrt(d2)), 0.0f, 0.85f), l = lampOnFloor(g.p, shadows, turn, true);
        return (open * (1 - shade) + V3{l, l, l} + caustics.at(g.p, g.albedo, light.lamp)) * g.albedo * (1 / kPi);
    };
    auto row = [&](int py) {
        for (int px = 0; px < size.w; ++px) {
            V3 sum;
            int on = 0;
            for (int k = 0; k < S * S; ++k) {
                const int x = px * S + k % S, y = py * S + k / S, turn = (k * 4 + (px & 1) + 2 * (py & 1)) % 16;
                const V3 view = frame.ray(x, y);
                if (size.alone && pointAt[size_t(y) * W + x] < 0) continue;
                ++on;
                if (pointAt[size_t(y) * W + x] < 0) {
                    Ground g;
                    if (!ground(kEye, view, g)) { sum = sum + environment(light, view, 0); continue; }
                    V3 e;
                    for (int i = turn % stride; i < count; i += stride) {
                        const PreviewLight::Sample& s = light.samples[i];
                        const V3 d{s.d[0], s.d[1], s.d[2]};
                        const float c = d.z;
                        if (c <= 0) continue;
                        float t0, t1;
                        e = e + V3{s.c[0], s.c[1], s.c[2]} * (c * (solid.cross2(g.p + V3{0, 0, 1e-3f}, d, t0, t1) ? 0.0f : 1.0f));
                    }
                    const float l = lampOnFloor(g.p, 48, turn, true);
                    sum = sum + (e * (1.0f / picks) + V3{l, l, l} + caustics.at(g.p, g.albedo, light.lamp)) * g.albedo * (1 / kPi);
                    continue;
                }
                const PreviewPoint& q = points[pointAt[size_t(y) * W + x]];
                const V3 p = solid.toWorld({q.p[0], q.p[1], q.p[2]}) + solid.center, n = unit(solid.toWorld({q.n[0], q.n[1], q.n[2]}));
                const V3 flat = solid.toWorld(solid.ownNormal({q.p[0], q.p[1], q.p[2]})), v = view * -1.0f, base{q.base[0], q.base[1], q.base[2]};
                const float nv = std::max(0.02f, dot(n, v)), clear = transmission * (1 - q.metal);
                V3 e;
                for (int i = turn % stride; i < count; i += stride) {
                    const PreviewLight::Sample& s = light.samples[i];
                    const V3 d{s.d[0], s.d[1], s.d[2]};
                    const float c = dot(n, d);
                    if (c > 0 && dot(flat, d) > 0) e = e + V3{s.c[0], s.c[1], s.c[2]} * (c / picks);
                }
                if (light.lamp > 0) {
                    float angle = 0, l = 0;
                    for (int i = 0; i < 16; ++i) {
                        const V3 d = towardLamp(p, i, 16, turn, angle);
                        if (dot(flat, d) > 0) l += std::max(0.0f, dot(n, d));
                    }
                    l *= angle * light.lamp / 16;
                    e = e + V3{l, l, l};
                }
                e = e + bounce * ((1 - n.z) / 2 * std::min(1.0f, 0.3f + p.z)); // less right where it stands
                const float alpha = std::max(0.002f, q.rough * q.rough);
                const int nSpec = q.rough < 0.04f ? 2 : 32;
                const V3 side = unit(cross(std::abs(n.z) < 0.9f ? V3{0, 0, 1} : V3{1, 0, 0}, n)), over = cross(n, side);
                // A direction round n, as the roughness spreads normals (GGX), and the environment level as wide as its share.
                auto halfway = [&](int i, int of, float& level, V3 toward) {
                    const float a = bits(i) + turn / 16.0f, r = (i + bits(turn) * 0.999f) / of, phi = 2 * kPi * a;
                    const float c = std::sqrt((1 - r) / (1 + (alpha * alpha - 1) * r)), s = std::sqrt(std::max(0.0f, 1 - c * c));
                    const V3 h = side * (s * std::cos(phi)) + over * (s * std::sin(phi)) + n * c;
                    const float k = c * c * (alpha * alpha - 1) + 1, D = alpha * alpha / (kPi * k * k), pdf = D * c / (4 * std::max(0.05f, dot(toward, h)));
                    level = q.rough < 0.04f ? 0 : 0.5f * std::log2(std::max(1.0f, light.levels[0].w * light.levels[0].h / (4 * kPi * of * std::max(pdf, 1e-4f))));
                    return h;
                };
                // The lamp in a rough surface comes both from these directions and from points on the lamp, each counted by how
                // well it finds it there (multiple importance sampling): either alone is grainy at some roughness.
                const bool wide = light.lamp > 0 && nSpec > 2;
                const int nLamp = 32;
                auto lobe = [&](V3 h) { // how likely a direction with this half vector was picked
                    const float c = std::max(0.0f, dot(n, h)), k = c * c * (alpha * alpha - 1) + 1;
                    return alpha * alpha / (kPi * k * k) * c / (4 * std::max(0.05f, dot(v, h)));
                };
                float lampAngle = 1;
                if (wide) towardLamp(p, 0, nLamp, turn, lampAngle);
                const float lampPdf = nLamp / lampAngle;
                V3 spec;
                float weights = 0;
                for (int i = 0; i < nSpec; ++i) {
                    float level;
                    const V3 h = halfway(i, nSpec, level, v), d = h * (2 * dot(v, h)) - v;
                    const float c = dot(n, d);
                    if (c <= 0 || dot(flat, d) <= 0) continue;
                    spec = spec + seen(p + flat * 1e-3f, unit(d), level, !wide, nSpec == 2 ? 16 : 2, turn) * c;
                    float t;
                    if (wide && hitsLamp(p, unit(d), t)) {
                        const float mine = lobe(h) * nSpec, l = light.lamp * c * mine / (mine + lampPdf);
                        spec = spec + V3{l, l, l};
                    }
                    weights += c;
                }
                if (weights > 0) spec = spec * (1 / weights);
                if (wide && weights > 0) {
                    float angle = 0, l = 0;
                    for (int i = 0; i < nLamp; ++i) {
                        const V3 d = towardLamp(p, i, nLamp, turn, angle), h = unit(d + v);
                        const float c = dot(n, d), pdf = lobe(h);
                        if (c <= 0 || dot(flat, d) <= 0) continue;
                        l += c * pdf * lampPdf / (lampPdf + pdf * nSpec);
                    }
                    l *= angle * light.lamp / nLamp / (weights / nSpec);
                    spec = spec + V3{l, l, l};
                }
                V3 through;
                if (clear > 0) {
                    const int nThrough = q.rough < 0.04f ? 1 : 12;
                    const float spread = std::max(0.1f, 1.3f * alpha), lampSolid = kPi * kLampSize * kLampSize / dot(kLamp - p, kLamp - p);
                    const float a0 = (k + 0.5f) / (S * S); // the same directions at every pixel: smooth, not dotted
                    for (int i = 0; i < nThrough; ++i) {
                        float level;
                        const V3 own = halfway(i, nThrough, level, v), h = nThrough == 1 ? own : bent(n, alpha, bits(i) + a0, (i + a0) / nThrough);
                        V3 in = refracted(view, dot(view, h) < -0.02f ? h : n, 1 / bend);
                        if (dot(in, flat) >= 0) in = refracted(view, flat, 1 / bend);
                        throughGlass(solid, sheet, p - flat * 1e-4f, in, bend, q.rough < 0.04f ? 0 : alpha, bits(i) + a0, [&](V3 from, V3 leave, float share) {
                            from.z = std::max(from.z, 1e-3f);
                            const V3 there = seen(from, leave, level, false, nThrough == 1 ? 16 : 2, turn);
                            float lamp = 0, t;
                            if (light.lamp > 0 && nThrough == 1) lamp = hitsLamp(from, leave, t) ? std::min(light.lamp, kIndirectCap) : 0;
                            else if (light.lamp > 0) { // spread as the facets spread it: found by a few rays, it would be dots
                                const float off = 2 - 2 * dot(leave, unit(kLamp - from));
                                lamp = std::min(kIndirectCap, std::min(light.lamp, kIndirectCap) * lampSolid * std::exp(-off / (2 * spread * spread)) / (2 * kPi * spread * spread));
                            }
                            through = through + (lamp > 0 && nThrough == 1 ? V3{lamp, lamp, lamp} : there + V3{lamp, lamp, lamp}) * share;
                        });
                    }
                    through = through * (1.0f / nThrough);
                }
                // Reflectance over the lobe (Karis' fit).
                const float r0 = 1 - q.rough, r1 = 0.0425f - 0.0275f * q.rough, r2 = 1.04f - 0.572f * q.rough, r3 = 0.022f * q.rough - 0.04f;
                const float a004 = std::min(r0 * r0, std::exp2(-9.28f * nv)) * r0 + r1, fa = r2 - 1.04f * a004, fb = r3 + 1.04f * a004;
                const float glass0 = (bend - 1) / (bend + 1) * (bend - 1) / (bend + 1), plain0 = 0.04f + (glass0 - 0.04f) * clear;
                const V3 f0 = V3{plain0, plain0, plain0} * (1 - q.metal) + base * q.metal, F = f0 * fa + V3{fb, fb, fb};
                const V3 body = (e * ((1 - clear) / kPi) * base + through * clear * tintOf(base)) * (1 - q.metal);
                sum = sum + body * (V3{1, 1, 1} - F) + F * spec + V3{q.emit[0], q.emit[1], q.emit[2]};
            }
            float* o = &out[(size_t(py) * size.w + px) * 3];
            const float share = 1.0f / std::max(1, on);
            o[0] = sum.x * share; o[1] = sum.y * share; o[2] = sum.z * share;
        }
    };
    const int threads = size.threads > 0 ? size.threads : std::clamp((int)std::thread::hardware_concurrency() / 2, 1, size.alone ? 3 : 8); // half: it runs beside the app
    if (threads == 1) { for (int y = 0; y < size.h; ++y) row(y); return out; } // here, so it keeps the caller's priority
    std::vector<std::thread> pool;
    for (int k = 0; k < threads; ++k) pool.emplace_back([&, k] { for (int y = k; y < size.h; y += threads) row(y); });
    for (std::thread& t : pool) t.join();
    return out;
}

} // namespace anvil