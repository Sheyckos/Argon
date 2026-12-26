// Field-guided quad layout (experimental; Docs/QuadPlan.md, "geometry without history"). No templates: a cross field is
// spread over the whole part, aligned to its kernel edges (and weakly to the surfaces' curvature directions). Its
// singular points are the poles. Lines traced through the field from them and from corners cut the part into
// patches of 3 to 8 sides; one count solve over the whole part, then each patch is filled with rows of quads built in a
// flat domain (round a middle pole for 3, 5 and 6 sides) and found back on the part through a harmonic map. Steps: refine the game mesh's triangles, solve the field, find singular points, trace,
// cut, find patches and their corners, solve counts, fill, put the points back on the kernel surfaces.
#include "layout.h"
#include <BRep_Tool.hxx>
#include <GeomLProp_SLProps.hxx>
#include <Geom_Surface.hxx>
#include <ShapeAnalysis_Surface.hxx>
#include <TopoDS.hxx>
#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstdio>
#include <cstdlib>
#include <map>
#include <memory>
#include <set>
#include <unordered_map>
#include <unordered_set>
#include <vector>

namespace anvil {
namespace {

constexpr double kPi = 3.14159265358979323846;
struct V3 { double x = 0, y = 0, z = 0; };
inline V3 operator+(V3 a, V3 b) { return {a.x + b.x, a.y + b.y, a.z + b.z}; }
inline V3 operator-(V3 a, V3 b) { return {a.x - b.x, a.y - b.y, a.z - b.z}; }
inline V3 operator*(V3 a, double s) { return {a.x * s, a.y * s, a.z * s}; }
inline double dot(V3 a, V3 b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
inline V3 cross(V3 a, V3 b) { return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x}; }
inline double len(V3 a) { return std::sqrt(dot(a, a)); }
inline V3 unit(V3 a) { const double l = len(a); return l > 0 ? a * (1 / l) : a; }
struct V2 { double x = 0, y = 0; };
inline V2 operator-(V2 a, V2 b) { return {a.x - b.x, a.y - b.y}; }
inline double cross2(V2 a, V2 b) { return a.x * b.y - a.y * b.x; }
using C = std::complex<double>;
inline double wrap2pi(double a) { a = std::fmod(a, 2 * kPi); return a < 0 ? a + 2 * kPi : a; }
inline double wrapPi(double a) { a = wrap2pi(a + kPi); return a - kPi; }
inline uint64_t ekey(int a, int b) { if (a > b) std::swap(a, b); return ((uint64_t)(uint32_t)a << 32) | (uint32_t)b; }

// A triangle mesh that can be split and flipped. Triangles are never removed from the arrays, only marked dead.
struct Mesh {
    std::vector<V3> p;
    std::vector<std::array<int, 3>> t;
    std::vector<int> tf, orig; // kernel face; the field mesh triangle it lies in (cutting keeps every piece in its plane)
    std::vector<char> dead;
    std::vector<std::vector<int>> vt, sub; // triangles at each vertex; live pieces of each field triangle
    std::unordered_map<uint64_t, std::array<int, 2>> e2t;
    std::unordered_map<uint64_t, int> flag;   // 1 kernel edge (or the mesh's border), 2 traced line
    std::unordered_map<uint64_t, double> seg; // kernel edges: the length of the game mesh segment the edge came from
    bool nonManifold = false;

    int addV(V3 x) { p.push_back(x); vt.emplace_back(); return (int)p.size() - 1; }
    int addT(int a, int b, int c, int f, int o) {
        const int i = (int)t.size();
        t.push_back({a, b, c}); tf.push_back(f); orig.push_back(o); dead.push_back(0);
        for (int k = 0; k < 3; ++k) {
            const int x = t[i][k], y = t[i][(k + 1) % 3];
            auto& s = e2t.try_emplace(ekey(x, y), std::array<int, 2>{-1, -1}).first->second;
            if (s[0] < 0) s[0] = i; else if (s[1] < 0) s[1] = i; else nonManifold = true;
            vt[x].push_back(i);
        }
        if (o >= 0) { if ((int)sub.size() <= o) sub.resize(o + 1); sub[o].push_back(i); }
        return i;
    }
    void kill(int i) {
        dead[i] = 1;
        for (int k = 0; k < 3; ++k) {
            const int x = t[i][k], y = t[i][(k + 1) % 3];
            auto it = e2t.find(ekey(x, y));
            if (it != e2t.end()) {
                auto& s = it->second;
                if (s[0] == i) { s[0] = s[1]; s[1] = -1; } else if (s[1] == i) s[1] = -1;
                if (s[0] < 0) e2t.erase(it);
            }
            auto& v = vt[x]; v.erase(std::remove(v.begin(), v.end(), i), v.end());
        }
        if (orig[i] >= 0) { auto& v = sub[orig[i]]; v.erase(std::remove(v.begin(), v.end(), i), v.end()); }
    }
    int across(int i, int a, int b) const {
        auto it = e2t.find(ekey(a, b));
        if (it == e2t.end()) return -1;
        return it->second[0] == i ? it->second[1] : it->second[0];
    }
    int flagOf(int a, int b) const { auto it = flag.find(ekey(a, b)); return it == flag.end() ? 0 : it->second; }
    bool hasEdge(int a, int b) const { return e2t.count(ekey(a, b)) != 0; }
    // Split edge a-b at x: each triangle on it becomes two. The edge's flag and source length pass to both halves.
    int splitEdge(int a, int b, V3 x) {
        auto it = e2t.find(ekey(a, b));
        if (it == e2t.end()) return -1;
        const std::array<int, 2> ts = it->second;
        const int fl = flagOf(a, b);
        auto sit = seg.find(ekey(a, b)); const double sg = sit == seg.end() ? 0 : sit->second;
        const int v = addV(x);
        for (int i : ts) {
            if (i < 0) continue;
            const std::array<int, 3> T = t[i]; const int f = tf[i], o = orig[i];
            int k = 0; while (!((T[k] == a && T[(k + 1) % 3] == b) || (T[k] == b && T[(k + 1) % 3] == a))) ++k;
            kill(i);
            addT(T[k], v, T[(k + 2) % 3], f, o);
            addT(v, T[(k + 1) % 3], T[(k + 2) % 3], f, o);
        }
        flag.erase(ekey(a, b)); seg.erase(ekey(a, b));
        if (fl) { flag[ekey(a, v)] = fl; flag[ekey(v, b)] = fl; }
        if (sg > 0) { seg[ekey(a, v)] = sg; seg[ekey(v, b)] = sg; }
        return v;
    }
    int splitTri(int i, V3 x) {
        const std::array<int, 3> T = t[i]; const int f = tf[i], o = orig[i];
        const int v = addV(x);
        kill(i);
        addT(T[0], T[1], v, f, o); addT(T[1], T[2], v, f, o); addT(T[2], T[0], v, f, o);
        return v;
    }
    V3 normal(int i) const { return cross(p[t[i][1]] - p[t[i][0]], p[t[i][2]] - p[t[i][0]]); }
    double angleAt(int i, int v) const { // the triangle's angle at its vertex v
        int k = 0; while (t[i][k] != v) ++k;
        const V3 a = unit(p[t[i][(k + 1) % 3]] - p[v]), b = unit(p[t[i][(k + 2) % 3]] - p[v]);
        return std::acos(std::clamp(dot(a, b), -1.0, 1.0));
    }
    // The triangles round v in order (each next one across the edge to the previous one's third vertex). open: v is on
    // the mesh's border, and the fan starts at the border.
    std::vector<int> fan(int v, bool* open = nullptr) const {
        std::vector<int> out;
        if (vt[v].empty()) return out;
        auto third = [&](int i) { int k = 0; while (t[i][k] != v) ++k; return t[i][(k + 2) % 3]; };
        auto second = [&](int i) { int k = 0; while (t[i][k] != v) ++k; return t[i][(k + 1) % 3]; };
        int start = vt[v][0];
        bool isOpen = false;
        for (int i : vt[v]) if (across(i, v, second(i)) < 0) { start = i; isOpen = true; break; }
        int cur = start;
        for (size_t guard = 0; guard <= vt[v].size(); ++guard) {
            out.push_back(cur);
            const int nx = across(cur, v, third(cur));
            if (nx < 0 || nx == start) break;
            cur = nx;
        }
        if (open) *open = isOpen;
        return out;
    }
};

struct Frame { V3 o, e1, e2, n; };
Frame frameOf(const Mesh& M, int i) {
    Frame f; f.o = M.p[M.t[i][0]];
    f.e1 = unit(M.p[M.t[i][1]] - f.o); f.n = unit(M.normal(i)); f.e2 = cross(f.n, f.e1);
    return f;
}
inline double angIn(const Frame& f, V3 d) { return std::atan2(dot(d, f.e2), dot(d, f.e1)); }
inline V2 to2(const Frame& f, V3 x) { const V3 d = x - f.o; return {dot(d, f.e1), dot(d, f.e2)}; }
inline V3 dirOf(const Frame& f, double a) { return f.e1 * std::cos(a) + f.e2 * std::sin(a); }

// The kernel's surfaces, to put points back on them.
struct Surfaces {
    struct S { Handle(Geom_Surface) s; std::unique_ptr<ShapeAnalysis_Surface> sa; bool plane = false; };
    std::vector<S> f;
    explicit Surfaces(const Build& b) {
        f.resize(b.faces.size());
        for (size_t i = 0; i < b.faces.size(); ++i) {
            f[i].s = BRep_Tool::Surface(b.faces[i].face);
            if (f[i].s.IsNull()) continue;
            f[i].sa = std::make_unique<ShapeAnalysis_Surface>(f[i].s);
            f[i].plane = f[i].s->DynamicType()->Name() == std::string("Geom_Plane");
        }
    }
    bool uvOf(int face, V3 x, double& u, double& v) {
        if (face < 0 || face >= (int)f.size() || !f[face].sa) return false;
        const gp_Pnt2d q = f[face].sa->ValueOfUV(gp_Pnt(x.x, x.y, x.z), 1e-9);
        u = q.X(); v = q.Y(); return true;
    }
    V3 project(int face, V3 x) {
        double u, v;
        if (!uvOf(face, x, u, v)) return x;
        const gp_Pnt q = f[face].s->Value(u, v);
        return {q.X(), q.Y(), q.Z()};
    }
};

struct Trace {
    std::vector<V3> pts;  // pts[i] to pts[i+1] lies in field triangle tri[i]
    std::vector<int> tri;
    int from = -1;        // the vertex it starts at
    int endV = -1;        // the vertex it ends at, if it does
    bool lost = false;    // ran too long without meeting anything: not used
    bool inserted = false; // cut into the mesh already
    std::vector<int> via;  // field-mesh vertices it passes through
    bool onLine = false;   // it ends where it met another line (a T-junction)
    int hitLine = -1, hitSeg = -1; // the line and segment it ended on
};

struct Layout {
    const Part& part;
    const Build& build;
    LayoutReport& rep;
    Surfaces surf;
    const std::atomic<bool>* cancel = nullptr; // set from another thread: give up soon
    bool cancelled() const { return cancel && cancel->load(); }
    bool dbg = std::getenv("ANVIL_QDEBUG") != nullptr;
    int dbgLevel = std::getenv("ANVIL_QDEBUG") ? std::atoi(std::getenv("ANVIL_QDEBUG")) : 0;
    bool unbuffered = dbgLevel >= 3 && std::setvbuf(stdout, nullptr, _IONBF, 0) == 0;
    Mesh F;                 // the field mesh: refined game mesh triangles, kernel edges flagged
    std::vector<Frame> fr;  // per field triangle
    std::vector<C> u;       // the cross field per field triangle, as the fourth power of a unit direction
    std::vector<int> index; // per field vertex: quarter turns of the field round it (+1 a 3-pole, -1 a 5-pole)
    std::vector<char> featV, seamV; // field vertices on kernel edges; on a wall's own seam
    double diag = 1, Lf = 1, Lref = 1;
    std::vector<Trace> traces;
    std::vector<std::vector<std::pair<int, int>>> segsIn; // per field triangle: (trace, segment) lying in it
    std::vector<std::vector<double>> arrivals;           // per field vertex: unfolded fan angles where lines end or start
    std::vector<std::string> lostLog; std::string lostWhy;
    std::vector<int> poles;
    int traceDbg = std::getenv("ANVIL_QTRACE") ? std::atoi(std::getenv("ANVIL_QTRACE")) : -1;

    Layout(const Part& p, const Build& b, LayoutReport& r) : part(p), build(b), rep(r), surf(b) {}

    // --- 1. The field mesh ---
    bool read(const GameMesh& g) {
        std::map<std::array<long long, 3>, int> weld;
        std::vector<int> wi(g.verts.size());
        V3 lo{1e30, 1e30, 1e30}, hi{-1e30, -1e30, -1e30};
        for (size_t i = 0; i < g.verts.size(); ++i) {
            const V3 x{g.verts[i].p[0], g.verts[i].p[1], g.verts[i].p[2]};
            const std::array<long long, 3> k{std::llround(x.x * 1e7), std::llround(x.y * 1e7), std::llround(x.z * 1e7)};
            auto it = weld.find(k);
            if (it == weld.end()) { wi[i] = weld[k] = F.addV(x); lo = {std::min(lo.x, x.x), std::min(lo.y, x.y), std::min(lo.z, x.z)}; hi = {std::max(hi.x, x.x), std::max(hi.y, x.y), std::max(hi.z, x.z)}; }
            else wi[i] = it->second;
        }
        diag = std::max(1e-9, len(hi - lo));
        for (size_t t = 0; t * 3 + 2 < g.idx.size(); ++t) {
            const int a = wi[g.idx[t * 3]], b = wi[g.idx[t * 3 + 1]], c = wi[g.idx[t * 3 + 2]];
            if (a == b || b == c || a == c) continue;
            if (len(cross(F.p[b] - F.p[a], F.p[c] - F.p[a])) < 1e-14 * diag * diag) continue; // collapsed
            F.addT(a, b, c, g.triFace[t], -1);
        }
        if (F.nonManifold) { rep.why = "the game mesh has edges with more than two triangles"; return false; }
        // Kernel edges: consecutive points of each edge's polyline (a wall's own seam isn't one), and the mesh's border.
        std::vector<double> segs;
        auto vid = [&](const std::array<double, 3>& q) { auto it = weld.find({std::llround(q[0] * 1e7), std::llround(q[1] * 1e7), std::llround(q[2] * 1e7)}); return it == weld.end() ? -1 : it->second; };
        seamV.assign(F.p.size(), 0);
        for (const EdgeInfo& e : g.edges)
            for (size_t k = 0; k + 1 < e.poly.size(); ++k) {
                const int a = vid(e.poly[k]), b = vid(e.poly[k + 1]);
                if (a < 0 || b < 0 || a == b || !F.hasEdge(a, b)) continue;
                if (e.wallSeam) { seamV[a] = seamV[b] = 1; continue; }
                F.flag[ekey(a, b)] = 1;
                const double l = len(F.p[a] - F.p[b]);
                F.seg[ekey(a, b)] = l; segs.push_back(l);
            }
        for (auto& [k, s] : F.e2t)
            if (s[1] < 0) { F.flag[k] = 1; const int a = (int)(k >> 32), b = (int)(uint32_t)k; if (!F.seg.count(k)) { F.seg[k] = len(F.p[a] - F.p[b]); segs.push_back(F.seg[k]); } }
        // A mesh edge between two faces that no edge polyline matched (rounding): still a kernel edge.
        for (auto& [k, s] : F.e2t)
            if (s[1] >= 0 && F.tf[s[0]] != F.tf[s[1]] && !F.flag.count(k)) {
                const int a = (int)(k >> 32), b = (int)(uint32_t)k;
                if (seamV[a] && seamV[b]) continue;
                F.flag[k] = 1; F.seg[k] = len(F.p[a] - F.p[b]); segs.push_back(F.seg[k]);
            }
        if (segs.empty()) { rep.why = "no kernel edges"; return false; }
        std::sort(segs.begin(), segs.end());
        Lref = segs[segs.size() / 2];
        if (const char* q = std::getenv("ANVIL_QSIZE")) Lref = std::atof(q) * 1e-3;
        Lf = std::clamp(Lref / 3, diag / 250, diag / 60);
        if (const char* q = std::getenv("ANVIL_QFIELDMM")) Lf = std::atof(q) * 1e-3;
        return true;
    }
    void refine() {
        for (int pass = 0; pass < 40; ++pass) {
            std::vector<std::pair<double, uint64_t>> longE;
            for (auto& [k, s] : F.e2t) { const double l = len(F.p[(int)(k >> 32)] - F.p[(int)(uint32_t)k]); if (l > Lf) longE.push_back({l, k}); }
            if (longE.empty()) break;
            std::sort(longE.begin(), longE.end(), [](auto& a, auto& b) { return a.first > b.first; });
            for (auto& [l, k] : longE) {
                auto it = F.e2t.find(k);
                if (it == F.e2t.end()) continue;
                const int a = (int)(k >> 32), b = (int)(uint32_t)k;
                V3 x = (F.p[a] + F.p[b]) * 0.5;
                const auto s = it->second;
                if (!F.flagOf(a, b) && s[1] >= 0 && F.tf[s[0]] == F.tf[s[1]] && !surf.f[F.tf[s[0]]].plane) x = surf.project(F.tf[s[0]], x);
                F.splitEdge(a, b, x);
            }
            delaunay();
        }
        delaunay();
    }
    void delaunay() {
        for (int pass = 0; pass < 20; ++pass) {
            int flips = 0;
            std::vector<uint64_t> keys; keys.reserve(F.e2t.size());
            for (auto& [k, s] : F.e2t) keys.push_back(k);
            for (uint64_t k : keys) {
                auto it = F.e2t.find(k);
                if (it == F.e2t.end() || it->second[1] < 0 || F.flag.count(k)) continue;
                const int i = it->second[0], j = it->second[1];
                if (F.tf[i] != F.tf[j]) continue;
                const int a = (int)(k >> 32), b = (int)(uint32_t)k;
                auto thirdOf = [&](int tri) { for (int q : F.t[tri]) if (q != a && q != b) return q; return -1; };
                const int c = thirdOf(i), d = thirdOf(j);
                if (c == d || F.hasEdge(c, d)) continue;
                if (F.angleAt(i, c) + F.angleAt(j, d) <= kPi + 1e-9) continue;
                // Keep the orientation: the triangle holding a->b in order.
                int ti = i, tj = j, x = a, y = b;
                { int q = 0; while (F.t[ti][q] != a) ++q; if (F.t[ti][(q + 1) % 3] != b) { std::swap(ti, tj); } }
                const int cc = thirdOf(ti), dd = thirdOf(tj);
                const V3 n0 = unit(F.normal(ti)) + unit(F.normal(tj));
                const V3 m1 = cross(F.p[dd] - F.p[x], F.p[cc] - F.p[x]), m2 = cross(F.p[y] - F.p[dd], F.p[cc] - F.p[dd]);
                if (dot(m1, n0) <= 0 || dot(m2, n0) <= 0 || len(m1) < 1e-12 * Lf * Lf || len(m2) < 1e-12 * Lf * Lf) continue;
                const int f = F.tf[ti];
                F.kill(ti); F.kill(tj);
                F.addT(x, dd, cc, f, -1); F.addT(dd, y, cc, f, -1);
                ++flips;
            }
            if (!flips) break;
        }
    }
    // Compact the field mesh: drop dead triangles, so field arrays index live triangles only.
    void compact() {
        Mesh N; N.p = F.p; N.vt.resize(F.p.size()); N.flag = F.flag; N.seg = F.seg;
        for (size_t i = 0; i < F.t.size(); ++i) if (!F.dead[i]) N.addT(F.t[i][0], F.t[i][1], F.t[i][2], F.tf[i], -1);
        F = std::move(N);
        featV.assign(F.p.size(), 0);
        for (auto& [k, fl] : F.flag) if (fl == 1) { featV[(int)(k >> 32)] = 1; featV[(int)(uint32_t)k] = 1; }
        seamV.resize(F.p.size(), 0);
        fr.resize(F.t.size());
        for (size_t i = 0; i < F.t.size(); ++i) fr[i] = frameOf(F, (int)i);
    }

    // --- 2. The cross field ---
    // Transport from triangle i to its neighbour j across edge a-b: a direction at angle x in i is at x - ti + tj in j.
    double turn(int i, int j, int a, int b) const { const V3 E = F.p[b] - F.p[a]; return angIn(fr[j], E) - angIn(fr[i], E); }
    void field() {
        const int n = (int)F.t.size();
        std::vector<char> fixed(n, 0);
        u.assign(n, C(0, 0));
        for (int i = 0; i < n; ++i) { // aligned to the kernel edges it touches
            C s(0, 0); int m = 0;
            for (int k = 0; k < 3; ++k) {
                const int a = F.t[i][k], b = F.t[i][(k + 1) % 3];
                if (F.flagOf(a, b) != 1) continue;
                s += std::polar(1.0, 4 * angIn(fr[i], F.p[b] - F.p[a])); ++m;
            }
            if (m && std::abs(s) > 0.3 * m) { u[i] = s / std::abs(s); fixed[i] = 1; }
        }
        // Weak pull toward the surface's curvature directions (the "shader" input): only where the surface bends more one
        // way than the other, like a cylinder or a fillet.
        std::vector<double> soft(n, 0); std::vector<C> softV(n, C(0, 0));
        const double lambda = std::getenv("ANVIL_QCURV") ? std::atof(std::getenv("ANVIL_QCURV")) : 0.05;
        if (lambda > 0)
            for (int i = 0; i < n; ++i) {
                if (fixed[i] || surf.f[F.tf[i]].plane || surf.f[F.tf[i]].s.IsNull()) continue;
                const V3 c = (F.p[F.t[i][0]] + F.p[F.t[i][1]] + F.p[F.t[i][2]]) * (1.0 / 3);
                double uu, vv; if (!surf.uvOf(F.tf[i], c, uu, vv)) continue;
                GeomLProp_SLProps pr(surf.f[F.tf[i]].s, uu, vv, 2, 1e-9);
                if (!pr.IsCurvatureDefined() || pr.IsUmbilic()) continue;
                const double k1 = pr.MaxCurvature(), k2 = pr.MinCurvature();
                const double an = std::abs(k1 - k2) / (std::abs(k1) + std::abs(k2) + 1e-12);
                if (an < 0.1) continue;
                gp_Dir dmax, dmin; pr.CurvatureDirections(dmax, dmin);
                const V3 d{dmax.X(), dmax.Y(), dmax.Z()};
                soft[i] = lambda * an; softV[i] = std::polar(1.0, 4 * angIn(fr[i], d - fr[i].n * dot(d, fr[i].n)));
            }
        // Neighbours and transports.
        std::vector<std::array<int, 3>> nb(n); std::vector<std::array<C, 3>> rot(n); // rot: from neighbour into i
        std::vector<std::array<double, 3>> wt(n);                                    // |e|^2 / (area i + area j)
        std::vector<double> area(n); for (int i = 0; i < n; ++i) area[i] = 0.5 * len(F.normal(i));
        for (int i = 0; i < n; ++i)
            for (int k = 0; k < 3; ++k) {
                const int a = F.t[i][k], b = F.t[i][(k + 1) % 3];
                const int j = F.across(i, a, b);
                nb[i][k] = j;
                rot[i][k] = j < 0 ? C(0, 0) : std::polar(1.0, 4 * turn(j, i, a, b));
                const V3 e = F.p[b] - F.p[a];
                wt[i][k] = j < 0 ? 0 : std::clamp(dot(e, e) / std::max(1e-300, area[i] + area[j]), 0.05, 20.0);
            }
        // A part of the surface with nothing to align to (a whole ball) gets one triangle fixed.
        {
            std::vector<int> comp(n, -1);
            for (int s = 0; s < n; ++s) {
                if (comp[s] >= 0) continue;
                std::vector<int> st{s}; comp[s] = s; bool anchored = false;
                while (!st.empty()) {
                    const int i = st.back(); st.pop_back();
                    if (fixed[i] || soft[i] > 0) anchored = true;
                    for (int j : nb[i]) if (j >= 0 && comp[j] < 0 && !fixed[i]) { comp[j] = s; st.push_back(j); }
                }
                if (!anchored) { fixed[s] = 1; u[s] = C(1, 0); }
            }
        }
        // Solve the free triangles: (sum w + soft) u_i - sum w rot u_j = soft v + (fixed neighbours), by conjugate gradients.
        std::vector<int> fi; std::vector<int> slot(n, -1);
        for (int i = 0; i < n; ++i) if (!fixed[i]) { slot[i] = (int)fi.size(); fi.push_back(i); }
        const int m = (int)fi.size();
        std::vector<C> x(m), b(m), r(m), pz(m), Ap(m);
        for (int q = 0; q < m; ++q) {
            const int i = fi[q];
            b[q] = soft[i] * softV[i];
            for (int k = 0; k < 3; ++k) if (nb[i][k] >= 0 && fixed[nb[i][k]]) b[q] += wt[i][k] * rot[i][k] * u[nb[i][k]];
            x[q] = softV[i];
        }
        std::vector<double> dg(m, 0); // extra diagonal: the implicit steps below
        auto apply = [&](const std::vector<C>& in, std::vector<C>& out) {
            for (int q = 0; q < m; ++q) {
                const int i = fi[q];
                C s = (soft[i] + dg[q]) * in[q];
                for (int k = 0; k < 3; ++k) { const int j = nb[i][k]; if (j < 0) continue; s += wt[i][k] * in[q]; if (!fixed[j]) s -= wt[i][k] * rot[i][k] * in[slot[j]]; }
                out[q] = s;
            }
        };
        auto dotc = [&](const std::vector<C>& a, const std::vector<C>& c) { C s(0, 0); for (int q = 0; q < m; ++q) s += std::conj(a[q]) * c[q]; return s; };
        auto cg = [&](const std::vector<C>& rhs, double tol) {
            apply(x, Ap);
            for (int q = 0; q < m; ++q) { r[q] = rhs[q] - Ap[q]; pz[q] = r[q]; }
            double rr = dotc(r, r).real(); double bb = std::max(dotc(rhs, rhs).real(), 1e-300);
            int it = 0;
            for (; it < 20000 && rr > tol * bb && !cancelled(); ++it) {
                apply(pz, Ap);
                const double pAp = dotc(pz, Ap).real();
                if (pAp <= 0) break;
                const double al = rr / pAp;
                for (int q = 0; q < m; ++q) { x[q] += al * pz[q]; r[q] -= al * Ap[q]; }
                const double rn = dotc(r, r).real();
                for (int q = 0; q < m; ++q) pz[q] = r[q] + (rn / rr) * pz[q];
                rr = rn;
            }
            return it;
        };
        const int it = cg(b, 1e-20);
        // The smoothest field of any length gathers its singular points (a disc's four 3-poles all near the middle):
        // a cross field wants unit length. Implicit steps of the flow toward unit length, (D + tA) x = D x/|x| + t b,
        // each one global, move them apart; t sets a reach of about a fifth of the part.
        const int glSteps = std::getenv("ANVIL_QGL") ? std::atoi(std::getenv("ANVIL_QGL")) : 30;
        int glIts = 0;
        if (glSteps > 0 && m > 0) {
            double meanA = 0; for (int i = 0; i < n; ++i) meanA += area[i]; meanA /= n;
            const double h = std::sqrt(2 * meanA), reach = diag / 5;
            const double t = std::max(1.0, (reach / h) * (reach / h));
            for (int q = 0; q < m; ++q) dg[q] = area[fi[q]] / meanA / t;
            std::vector<C> rhs(m);
            for (int s = 0; s < glSteps; ++s) {
                for (int q = 0; q < m; ++q) { const double l = std::abs(x[q]); rhs[q] = b[q] + dg[q] * (l > 1e-12 ? x[q] / l : C(0, 0)); }
                glIts += cg(rhs, 1e-12);
            }
            std::fill(dg.begin(), dg.end(), 0.0);
        }
        if (dbg && glSteps > 0) std::printf("    unit-length flow: %d implicit steps, %d CG steps\n", glSteps, glIts);
        for (int q = 0; q < m; ++q) u[fi[q]] = x[q];
        for (C& z : u) z = std::abs(z) > 1e-12 ? z / std::abs(z) : C(1, 0);
        // The linear answer lets the field fade near its singular points, which bunches them. Rounds of averaging with unit
        // length spread them out, as a smooth field of unit crosses wants.
        const int rounds = std::getenv("ANVIL_QSMOOTH") ? std::atoi(std::getenv("ANVIL_QSMOOTH")) : 200;
        for (int r = 0; r < rounds; ++r)
            for (int q = 0; q < m; ++q) {
                const int i = fi[q];
                C s = soft[i] * softV[i];
                for (int k = 0; k < 3; ++k) if (nb[i][k] >= 0) s += wt[i][k] * rot[i][k] * u[nb[i][k]];
                if (std::abs(s) > 1e-12) u[i] = s / std::abs(s);
            }
        if (dbg) std::printf("    field: %d triangles, %d aligned to edges, %d solved in %d steps\n", n, n - m, m, it);
    }
    // Where the field turns round a vertex: quarter turns, from the jumps between neighbours plus the angle defect.
    void singularities() {
        index.assign(F.p.size(), 0);
        int plus = 0, minus = 0, signVotes = 0;
        for (int v = 0; v < (int)F.p.size(); ++v) {
            if (featV[v]) continue;
            bool open = false;
            const std::vector<int> fan = F.fan(v, &open);
            if (open || fan.size() < 3) continue;
            double sum = 0, angles = 0;
            for (size_t q = 0; q < fan.size(); ++q) {
                const int i = fan[q], j = fan[(q + 1) % fan.size()];
                int k = 0; while (F.t[i][k] != v) ++k;
                const int c = F.t[i][(k + 2) % 3];
                const C moved = u[i] * std::polar(1.0, 4 * turn(i, j, v, c));
                sum += std::arg(u[j] / moved);
                angles += F.angleAt(i, v);
            }
            const double K = 2 * kPi - angles;
            const double a = (sum + 4 * K) / (2 * kPi), b = (sum - 4 * K) / (2 * kPi);
            const bool useA = std::abs(a - std::round(a)) <= std::abs(b - std::round(b));
            signVotes += std::abs(a - std::round(a)) < 0.2 && std::round(a) != 0 ? 1 : 0;
            const int idx = (int)std::lround(useA ? a : b);
            index[v] = idx;
            if (idx > 0) plus += idx; else minus -= idx;
        }
        if (dbg) std::printf("    singular points: %d quarter turns positive (3-poles), %d negative (5-poles)\n", plus, minus);
    }

    // --- 3. Tracing ---
    // The unfolded angle of each triangle's wedge round v: starts[q] is where fan[q] begins, total the full angle.
    struct FanAngles { std::vector<int> fan; std::vector<double> start, width; std::vector<char> cutBefore; double total = 0; bool open = false; };
    FanAngles fanAngles(int v) const {
        FanAngles A; A.fan = F.fan(v, &A.open);
        for (int i : A.fan) {
            int k = 0; while (F.t[i][k] != v) ++k;
            const int b = F.t[i][(k + 1) % 3];
            A.start.push_back(A.total);
            const double w = F.angleAt(i, v);
            A.width.push_back(w); A.total += w;
            A.cutBefore.push_back(F.flagOf(v, b) != 0 ? 1 : 0);
        }
        return A;
    }
    // Field directions leaving v, in the fan's unfolded angles, as (triangle, angle in its frame, unfolded angle).
    struct Dir { int tri; double ang, at; };
    std::vector<Dir> fieldDirs(int v, const FanAngles& A) const {
        std::vector<Dir> out;
        const double Q = kPi / 2;
        auto wrapQ = [&](double x) { x = std::fmod(x, Q); return x < 0 ? x + Q : x; };
        double prevLeft = -1; // how far past the last triangle's end its next field direction was
        for (size_t q = 0; q < A.fan.size(); ++q) {
            const int i = A.fan[q];
            int k = 0; while (F.t[i][k] != v) ++k;
            const double a0 = angIn(fr[i], F.p[F.t[i][(k + 1) % 3]] - F.p[v]);
            const double base = std::arg(u[i]) / 4;
            const double h = wrapQ(base - a0); // from the wedge's start to its first field direction
            // A direction hidden in the jump between two triangles: the last one's next direction was still ahead, this
            // one's first is already far on (wrapped): it lies along the shared edge.
            if (prevLeft >= 0) { const double jump = std::remainder(h - prevLeft, Q); if (prevLeft + jump < 0) out.push_back({i, a0 + 1e-4, A.start[q] + 1e-4}); }
            for (int s = 0; s < 4; ++s) {
                const double a = base + s * Q, rel = wrap2pi(a - a0);
                if (rel > 1e-6 && rel < A.width[q] - 1e-6) out.push_back({i, a, A.start[q] + rel});
            }
            prevLeft = wrapQ(h - A.width[q]);
        }
        if (!A.open && !A.fan.empty()) { // the jump from the last triangle back to the first
            const int i = A.fan[0];
            int k = 0; while (F.t[i][k] != v) ++k;
            const double a0 = angIn(fr[i], F.p[F.t[i][(k + 1) % 3]] - F.p[v]);
            const double h = wrapQ(std::arg(u[i]) / 4 - a0);
            const double jump = std::remainder(h - prevLeft, Q);
            if (prevLeft + jump < 0) out.push_back({i, a0 + 1e-4, 1e-4});
        }
        std::sort(out.begin(), out.end(), [](const Dir& x, const Dir& y) { return x.at < y.at; });
        // Merge directions that are one (found in two neighbouring triangles).
        std::vector<Dir> merged;
        for (const Dir& d : out) if (merged.empty() || d.at - merged.back().at > 0.35) merged.push_back(d);
        if (!A.open && merged.size() > 1 && merged.front().at + A.total - merged.back().at < 0.35) merged.pop_back();
        return merged;
    }
    bool nearArrival(int v, double at, double total, double tol = 0.4) const {
        for (double x : arrivals[v]) { double d = std::abs(x - at); d = std::min(d, total - d); if (d < tol) return true; }
        return false;
    }
    // Where round v (an angle from its first wedge) a line meets it, running along dir away from it, in triangle tri.
    double arrivalAt(int v, int tri, V3 dir) const {
        const FanAngles A = fanAngles(v);
        for (size_t q = 0; q < A.fan.size(); ++q) {
            if (A.fan[q] != tri) continue;
            int k = 0; while (F.t[tri][k] != v) ++k;
            const double a0 = angIn(fr[tri], F.p[F.t[tri][(k + 1) % 3]] - F.p[v]);
            return A.start[q] + std::clamp(wrap2pi(angIn(fr[tri], dir) - a0), 0.0, A.width[q]);
        }
        // tri isn't round v (a line still some way off): the wedge holding the direction.
        for (size_t q = 0; q < A.fan.size(); ++q) {
            const int i = A.fan[q];
            int k = 0; while (F.t[i][k] != v) ++k;
            const double a0 = angIn(fr[i], F.p[F.t[i][(k + 1) % 3]] - F.p[v]);
            const double rel = wrap2pi(angIn(fr[i], dir - fr[i].n * dot(dir, fr[i].n)) - a0);
            if (rel <= A.width[q]) return A.start[q] + rel;
        }
        return -1;
    }
    void addArrival(int v, int tri, V3 dir) { const double a = arrivalAt(v, tri, dir); if (a >= 0) arrivals[v].push_back(a); }
    std::unordered_map<int, std::vector<double>> poleDirs; // each pole's line directions, as angles round it
    // A line may end at pole v only along one of its directions (within half the gap to the next): one passing close by
    // at another angle goes on past it, or the pole would get a line where it has none and two where it has one.
    bool fitsPole(int v, int tri, V3 dir) const {
        auto it = poleDirs.find(v);
        if (it == poleDirs.end() || it->second.empty()) return true;
        const double a = arrivalAt(v, tri, dir);
        if (a < 0) return true;
        const double total = fanAngles(v).total;
        const std::vector<double>& ds = it->second;
        for (size_t q = 0; q < ds.size(); ++q) {
            const double prev = q > 0 ? ds[q] - ds[q - 1] : ds[q] + total - ds.back();
            const double next = q + 1 < ds.size() ? ds[q + 1] - ds[q] : ds[0] + total - ds[q];
            double d = std::abs(a - ds[q]); d = std::min(d, total - d);
            if (d < 0.3 * std::min(prev, next)) return true;
        }
        return false;
    }
    // Follow the field from v along dir until a kernel edge, a traced line, a singular point, or too far.
    // From a point on the edge a-b of triangle tri instead of a vertex: v = -1, start given.
    Trace trace(int v, int tri, double ang, V3 start = {}, int fromA = -1, int fromB = -1) {
        if (dbgLevel >= 3) std::printf("        trace %zu from %d tri %d (%.3f %.3f %.3f)\n", traces.size(), v, tri, (v >= 0 ? F.p[v] : start).x * 1e3, (v >= 0 ? F.p[v] : start).y * 1e3, (v >= 0 ? F.p[v] : start).z * 1e3);
        Trace T; T.from = v; T.pts.push_back(v >= 0 ? F.p[v] : start);
        const int id = (int)traces.size();
        int t = tri, enterA = fromA, enterB = fromB;
        V3 x = T.pts[0];
        double a = ang, walked = 0;
        for (int step = 0; step < 400000; ++step) {
            const Frame& f = fr[t];
            const V2 x2 = to2(f, x);
            V2 q[3]; for (int k = 0; k < 3; ++k) q[k] = to2(f, F.p[F.t[t][k]]);
            // Entering the ring of a singular point while heading for it: end there.
            {
                int hit = -1; double hd = 1e300;
                for (int k = 0; k < 3; ++k) {
                    const int w = F.t[t][k];
                    if (w == v || !index[w] || featV[w]) continue;
                    const V3 to = F.p[w] - x; const double l = len(to);
                    if (l < 1e-12) continue;
                    if (dot(to * (1 / l), dirOf(f, a)) > std::cos(35 * kPi / 180) && l < hd) { hd = l; hit = w; }
                }
                if (hit >= 0) {
                    T.pts.push_back(F.p[hit]); T.tri.push_back(t); T.endV = hit;
                    segsIn[t].push_back({id, (int)T.pts.size() - 2});
                    addArrival(hit, t, x - F.p[hit]);
                    return T;
                }
            }
            // The field direction nearest the way it was going; near a singular point the field turns fast, so if that
            // one only leads back out, the next nearest. A singular point just ahead pulls the line onto itself, so lines
            // between two poles meet them instead of passing by.
            const double base = std::arg(u[t]) / 4;
            std::array<double, 5> tries;
            {
                double s0 = base + std::round((a - base) / (kPi / 2)) * (kPi / 2);
                bool aimed = false;
                for (int w : poles) {
                    if (w == v) continue;
                    const V3 to = F.p[w] - x; const double l = len(to);
                    if (l > 3 * Lf || l < 1e-12) continue;
                    const V3 inPlane = to - f.n * dot(to, f.n);
                    const double aw = angIn(f, inPlane);
                    if (std::abs(wrapPi(aw - s0)) < 25 * kPi / 180) { s0 = aw; aimed = true; break; }
                }
                // A line that ended on a line from the far side, just ahead: meet it there, so the two cross straight
                // instead of leaving two T-junctions a little apart (each one more count to agree).
                if (!aimed) {
                    const V3 dd = dirOf(f, s0);
                    double bl = 2.5 * Lf;
                    for (const TEnd& te : tEnds) {
                        if (dot(te.dir, dd) > -0.5) continue; // not from the far side
                        const V3 to = te.p - x; const double l = len(to);
                        if (l > bl || l < 1e-9 * Lf) continue;
                        const V3 inPlane = to - f.n * dot(to, f.n);
                        if (len(inPlane) < 0.7 * l) continue; // not on this surface
                        const double aw = angIn(f, inPlane);
                        if (std::abs(wrapPi(aw - s0)) < 25 * kPi / 180) { s0 = aw; bl = l; }
                    }
                }
                tries = {s0, a, s0 + kPi / 2, s0 - kPi / 2, s0 + kPi}; // the way it came keeps going before any turn
                std::sort(tries.begin() + 2, tries.begin() + 4, [&](double p1, double p2) { return std::abs(wrapPi(p1 - a)) < std::abs(wrapPi(p2 - a)); });
            }
            double best = 1e300, lam = 0; int bk = -1; V2 d{};
            for (double cand : tries) {
                const V2 dd{std::cos(cand), std::sin(cand)};
                for (int k = 0; k < 3; ++k) {
                    const int ea = F.t[t][k], eb = F.t[t][(k + 1) % 3];
                    if (ekey(ea, eb) == ekey(enterA, enterB)) continue;
                    const V2 e = q[(k + 1) % 3] - q[k];
                    const double den = cross2(dd, e);
                    if (std::abs(den) < 1e-15) continue;
                    const double s = cross2(q[k] - x2, e) / den, l = cross2(q[k] - x2, dd) / den;
                    if (s > 1e-9 * Lf && l > -1e-9 && l < 1 + 1e-9 && s < best) { best = s; lam = l; bk = k; }
                }
                if (bk >= 0) { a = cand; d = dd; break; }
            }
            if (bk < 0) { T.lost = true; lostWhy = "no way out of a triangle, step " + std::to_string(step); return T; }
            if (traceDbg == id) std::printf("        step %d at (%.3f %.3f %.3f) tri %d dir %.1f deg (field %.1f) %s\n", step, x.x * 1e3, x.y * 1e3, x.z * 1e3, t, angIn(fr[t], dirOf(f, a)) * 180 / kPi, base * 180 / kPi, a == tries[0] ? "" : "FALLBACK");
            // A traced line crossed first ends this one there.
            // A line met right where this one leaves the triangle (at a mesh vertex both pass through) counts too, and
            // a line running along this one's path (head on, or this one joining it) is met where they first touch.
            double hitS = best; bool hit = false; int hitO = -1, hitSi = -1;
            const double tieTol = 1e-6 * Lf;
            for (auto [oid, si] : segsIn[t]) {
                const std::vector<V3>& P = oid == id ? T.pts : traces[oid].pts;
                if (oid == id && si + 1 >= (int)T.pts.size() - 1) continue; // its own last segment
                const V2 p0 = to2(f, P[si]), p1 = to2(f, P[si + 1]), e = p1 - p0;
                const double el2 = e.x * e.x + e.y * e.y; if (el2 <= 0) continue;
                const double den = cross2(d, e);
                if (std::abs(den) < 1e-6 * std::sqrt(el2)) { // parallel: on the same line?
                    if (std::abs(cross2(d, p0 - x2)) > tieTol || std::abs(cross2(d, p1 - x2)) > tieTol) continue;
                    const double s0 = (p0.x - x2.x) * d.x + (p0.y - x2.y) * d.y, s1 = (p1.x - x2.x) * d.x + (p1.y - x2.y) * d.y;
                    const double lo = std::min(s0, s1), hi = std::max(s0, s1);
                    if (hi <= tieTol) continue; // behind
                    const double s = std::max(lo, 0.0);
                    if (s <= tieTol) { if (T.pts.size() == 1) { T.lost = true; lostWhy = "starts along another line"; return T; } continue; }
                    if (s < hitS + (hit ? 0 : tieTol)) { hitS = s; hit = true; hitO = oid; hitSi = si; }
                    continue;
                }
                const double s = cross2(p0 - x2, e) / den, l = cross2(p0 - x2, d) / den;
                if (s > 1e-9 * Lf && s < hitS + (hit ? 0 : tieTol) && l >= -1e-9 && l <= 1 + 1e-9) { hitS = s; hit = true; hitO = oid; hitSi = si; continue; }
                // Running beside another line, close and nearly parallel (either way): the two would leave a sliver
                // between them, so this one joins it at its nearest point.
                if (oid != id && std::abs(den) < std::sin(15 * kPi / 180) * std::sqrt(el2)) {
                    const double lc = std::clamp(((x2.x - p0.x) * e.x + (x2.y - p0.y) * e.y) / el2, 0.0, 1.0);
                    const V2 c{p0.x + e.x * lc, p0.y + e.y * lc};
                    const double dist = std::hypot(c.x - x2.x, c.y - x2.y);
                    if (dist > tieTol && dist < 0.35 * Lf && walked + dist > 0.5 * Lf) {
                        T.pts.push_back(f.o + f.e1 * c.x + f.e2 * c.y); T.tri.push_back(t); segsIn[t].push_back({id, (int)T.pts.size() - 2});
                        T.onLine = true;
                        return T;
                    }
                }
            }
            // Passing by a singular point ends the line there.
            int sing = -1; double singS = 1e300;
            for (int k = 0; k < 3; ++k) {
                const int w = F.t[t][k];
                if (w == v || !index[w] || featV[w]) continue;
                const V2 r = to2(f, F.p[w]) - x2;
                const double along = r.x * d.x + r.y * d.y, off = std::abs(cross2(d, r));
                if (along > 0 && along < hitS + 0.3 * Lf && off < 0.3 * Lf && along < singS) { sing = w; singS = along; }
            }
            if (sing >= 0 && (singS <= hitS + 0.3 * Lf)) {
                T.pts.push_back(F.p[sing]); T.tri.push_back(t); T.endV = sing;
                segsIn[t].push_back({id, (int)T.pts.size() - 2});
                addArrival(sing, t, x - F.p[sing]);
                return T;
            }
            // Running close beside a kernel edge: end on it rather than leave a sliver along it.
            if (!hit)
                for (int k = 0; k < 3; ++k) {
                    const int ea = F.t[t][k], eb = F.t[t][(k + 1) % 3];
                    if (F.flagOf(ea, eb) != 1) continue;
                    const V2 p0 = q[k], e = q[(k + 1) % 3] - q[k];
                    const double el2 = e.x * e.x + e.y * e.y; if (el2 <= 0) continue;
                    if (std::abs(cross2(d, e)) > std::sin(15 * kPi / 180) * std::sqrt(el2)) continue;
                    const double lc = std::clamp(((x2.x - p0.x) * e.x + (x2.y - p0.y) * e.y) / el2, 0.0, 1.0);
                    const V2 c{p0.x + e.x * lc, p0.y + e.y * lc};
                    const double dist = std::hypot(c.x - x2.x, c.y - x2.y);
                    if (dist > tieTol && dist < 0.35 * Lf && walked + dist > 0.5 * Lf && lc > 0 && lc < 1) {
                        T.pts.push_back(F.p[ea] + (F.p[eb] - F.p[ea]) * lc); T.tri.push_back(t); segsIn[t].push_back({id, (int)T.pts.size() - 2});
                        return T;
                    }
                }
            if (hit) {
                V3 y = f.o + f.e1 * (x2.x + hitS * d.x) + f.e2 * (x2.y + hitS * d.y);
                // where a line from the far side already ended on the same piece of that line: the same point
                {
                    const V3 dd = dirOf(f, a); double bd = 0.6 * Lf;
                    for (const TEnd& te : tEnds)
                        if (te.line == hitO && te.seg == hitSi && dot(te.dir, dd) < -0.5 && len(te.p - y) < bd) { bd = len(te.p - y); y = te.p; }
                }
                T.pts.push_back(y); T.tri.push_back(t); segsIn[t].push_back({id, (int)T.pts.size() - 2});
                T.onLine = true; T.hitLine = hitO; T.hitSeg = hitSi;
                return T;
            }
            const int ea = F.t[t][bk], eb = F.t[t][(bk + 1) % 3];
            // Near a vertex: through it exactly (a line along mesh edges stays on them), or end there on a kernel edge.
            const double el = len(F.p[eb] - F.p[ea]);
            if (lam * el < 0.05 * Lf || (1 - lam) * el < 0.05 * Lf) {
                const int w = lam < 0.5 ? ea : eb;
                const V3 dir3 = dirOf(f, a);
                T.pts.push_back(F.p[w]); T.tri.push_back(t); segsIn[t].push_back({id, (int)T.pts.size() - 2});
                walked += len(F.p[w] - x);
                if (featV[w] || index[w]) {
                    T.endV = w;
                    addArrival(w, t, x - F.p[w]);
                    return T;
                }
                if (lineV.count(w)) { T.endV = w; T.onLine = true; return T; } // another line passes through this vertex: they meet here
                T.via.push_back(w);
                // Carry on from w: the triangle round it whose corner holds the direction.
                int nt = -1; double nm = -1e300, na = 0;
                for (int i : F.vt[w]) {
                    int k = 0; while (F.t[i][k] != w) ++k;
                    const Frame& g = fr[i];
                    const double a0 = angIn(g, F.p[F.t[i][(k + 1) % 3]] - F.p[w]), wd = F.angleAt(i, w);
                    const V3 dp = dir3 - g.n * dot(dir3, g.n);
                    // On a curved surface the direction can lean off it and fall just outside every wedge round w: the
                    // wedge it misses least, the direction kept just inside it.
                    double rel = wrap2pi(angIn(g, dp) - a0);
                    if (rel > kPi + wd / 2) rel -= 2 * kPi; // just before the wedge's first edge
                    const double margin = std::min(rel, wd - rel);
                    if (margin > nm && margin > -0.05) { nm = margin; nt = i; na = a0 + std::clamp(rel, 1e-6 * wd, wd * (1 - 1e-6)); }
                }
                if (nt < 0) {
                    T.lost = true; lostWhy = "no way on from a vertex";
                    if (dbg) {
                        char b[400]; int o = std::snprintf(b, sizeof b, " (dir %.2f %.2f %.2f, %zu tris:", dir3.x, dir3.y, dir3.z, F.vt[w].size());
                        for (int i : F.vt[w]) { int k = 0; while (F.t[i][k] != w) ++k; const Frame& g = fr[i]; const double a0 = angIn(g, F.p[F.t[i][(k + 1) % 3]] - F.p[w]); const V3 dp = dir3 - g.n * dot(dir3, g.n); if (o < 380) o += std::snprintf(b + o, sizeof b - o, " %.2f/%.2f", wrap2pi(angIn(g, dp) - a0), F.angleAt(i, w)); }
                        lostWhy += b; lostWhy += ")";
                    }
                    return T;
                }
                if (walked > 4 * diag) { T.lost = true; lostWhy = "too long"; return T; }
                x = F.p[w]; t = nt; a = na; enterA = enterB = -1;
                continue;
            }
            const V3 y = F.p[ea] + (F.p[eb] - F.p[ea]) * lam;
            walked += len(y - x);
            if (F.flagOf(ea, eb) == 1) {
                // Ending on a kernel edge next to where another line meets it: the same point, so the two meet.
                V3 z = y; double zd = 0.3 * Lf;
                auto it = kernelEnds.find(ekey(ea, eb));
                if (it != kernelEnds.end()) for (const V3& c : it->second) if (len(c - y) < zd) { zd = len(c - y); z = c; }
                T.pts.push_back(z); T.tri.push_back(t); segsIn[t].push_back({id, (int)T.pts.size() - 2});
                return T;
            }
            T.pts.push_back(y); T.tri.push_back(t); segsIn[t].push_back({id, (int)T.pts.size() - 2});
            const int s = F.across(t, ea, eb);
            if (s < 0) return T;
            if (walked > 4 * diag) { T.lost = true; lostWhy = "too long"; return T; }
            a = a + turn(t, s, ea, eb);
            x = y; t = s; enterA = ea; enterB = eb;
        }
        T.lost = true;
        return T;
    }
    std::unordered_set<int> lineV; // field-mesh vertices a kept line passes through or ends at
    struct TEnd { V3 p, dir; int line, seg; };
    std::vector<TEnd> tEnds;       // where lines ended on other lines, and which way they were going
    void addTrace(Trace&& T) {
        const int id = (int)traces.size();
        if (T.lost || T.pts.size() < 2) { // take its segments back out
            if (dbg) { char b[200]; std::snprintf(b, sizeof b, "from (%.2f %.2f %.2f) %zu pts, ended (%.2f %.2f %.2f): %s", T.pts[0].x * 1e3, T.pts[0].y * 1e3, T.pts[0].z * 1e3, T.pts.size(), T.pts.back().x * 1e3, T.pts.back().y * 1e3, T.pts.back().z * 1e3, lostWhy.c_str()); lostLog.push_back(b); }
            for (auto& s : segsIn) s.erase(std::remove_if(s.begin(), s.end(), [&](auto& x) { return x.first == id; }), s.end());
            if (T.endV >= 0 && !arrivals[T.endV].empty()) arrivals[T.endV].pop_back();
            ++rep.irregular; // counted as lost lines
            return;
        }
        // Where it meets kernel edges away from a vertex, for later lines to meet it there.
        for (int end = 0; end < 2; ++end) {
            const V3 x = end ? T.pts.back() : T.pts.front();
            const int t = end ? T.tri.back() : T.tri.front();
            if ((end ? T.endV : T.from) >= 0) continue;
            for (int k = 0; k < 3; ++k) {
                const int a = F.t[t][k], b = F.t[t][(k + 1) % 3];
                if (F.flagOf(a, b) != 1) continue;
                const V3 e = F.p[b] - F.p[a];
                const double s = dot(x - F.p[a], e) / dot(e, e);
                if (s > 0 && s < 1 && len(F.p[a] + e * s - x) < 1e-6 * Lf) kernelEnds[ekey(a, b)].push_back(x);
            }
        }
        if (T.onLine && T.hitLine >= 0 && T.pts.size() >= 2) tEnds.push_back({T.pts.back(), unit(T.pts.back() - T.pts[T.pts.size() - 2]), T.hitLine, T.hitSeg});
        for (int w : T.via) lineV.insert(w);
        if (T.from >= 0) lineV.insert(T.from);
        if (T.endV >= 0) lineV.insert(T.endV);
        traces.push_back(std::move(T));
    }
    std::unordered_map<uint64_t, std::vector<V3>> kernelEnds;
    void startFrom(int v, const std::vector<Dir>& dirs, double total) {
        for (size_t q = 0; q < dirs.size(); ++q) {
            const Dir& d = dirs[q];
            // At a pole, a line that already arrived stands for the direction nearest it (near a pole the field turns
            // fast, so lines come in well off the directions measured there; each claims one).
            if (index[v] != 0 && !dirs.empty()) {
                bool claimed = false;
                for (double x : arrivals[v]) {
                    size_t best = 0; double bd = 1e300;
                    for (size_t z = 0; z < dirs.size(); ++z) { double dd = std::abs(x - dirs[z].at); dd = std::min(dd, total - dd); if (dd < bd) { bd = dd; best = z; } }
                    if (best == q) claimed = true;
                }
                if (dbg) { std::printf("      pole (%.2f %.2f %.2f) dir %.0f of %.0f%s, arrivals:", F.p[v].x * 1e3, F.p[v].y * 1e3, F.p[v].z * 1e3, d.at * 180 / kPi, total * 180 / kPi, claimed ? " (claimed)" : ""); for (double x : arrivals[v]) std::printf(" %.0f", x * 180 / kPi); std::printf("\n"); }
                if (claimed) continue;
                arrivals[v].push_back(d.at);
                addTrace(trace(v, d.tri, d.ang));
                continue;
            }
            if (nearArrival(v, d.at, total)) continue;
            arrivals[v].push_back(d.at);
            addTrace(trace(v, d.tri, d.ang));
        }
    }
    void traceAll() {
        segsIn.assign(F.t.size(), {});
        arrivals.assign(F.p.size(), {});
        // Singular points first, 3-poles and 5-poles alike, in a fixed order.
        std::vector<int> sing;
        for (int v = 0; v < (int)F.p.size(); ++v) if (index[v]) sing.push_back(v);
        poles = sing;
        std::sort(sing.begin(), sing.end(), [&](int a, int b) { const V3 &p = F.p[a], &q = F.p[b]; return std::tie(p.x, p.y, p.z) < std::tie(q.x, q.y, q.z); });
        poleDirs.clear();
        std::vector<std::pair<int, std::vector<Dir>>> plan;
        for (int v : sing) {
            const FanAngles A = fanAngles(v);
            std::vector<Dir> ds = fieldDirs(v, A);
            // A pole has 4 - index directions. One seen twice (the field turns back and forth between triangles near
            // it) is the closest pair, merged; any the triangles hid go in the widest gaps.
            while ((int)ds.size() > 4 - index[v] && ds.size() >= 2) {
                size_t g = 0; double gw = 1e300;
                for (size_t q = 0; q < ds.size(); ++q) { const double w = (q + 1 < ds.size() ? ds[q + 1].at : ds[0].at + A.total) - ds[q].at; if (w < gw) { gw = w; g = q; } }
                // keep the one whose neighbours on the far sides leave it most evenly placed
                const size_t h = (g + 1) % ds.size();
                const double before = ds[g].at - (g > 0 ? ds[g - 1].at : ds.back().at - A.total);
                const double after = (h + 1 < ds.size() ? ds[h + 1].at : ds[0].at + A.total) - ds[h].at;
                ds.erase(ds.begin() + (before > after ? h : g));
            }
            while ((int)ds.size() < 4 - index[v] && !ds.empty()) {
                size_t g = 0; double gw = -1;
                for (size_t q = 0; q < ds.size(); ++q) { const double w = (q + 1 < ds.size() ? ds[q + 1].at : ds[0].at + A.total) - ds[q].at; if (w > gw) { gw = w; g = q; } }
                double at = ds[g].at + gw / 2; if (at >= A.total) at -= A.total;
                size_t q = 0; while (q + 1 < A.fan.size() && A.start[q + 1] <= at) ++q;
                const int i = A.fan[q]; int k = 0; while (F.t[i][k] != v) ++k;
                const double a0 = angIn(fr[i], F.p[F.t[i][(k + 1) % 3]] - F.p[v]);
                ds.insert(ds.begin() + g + 1, Dir{i, a0 + (at - A.start[q]), at});
                std::sort(ds.begin(), ds.end(), [](const Dir& x, const Dir& y) { return x.at < y.at; });
            }
            if (dbg && (int)ds.size() != 4 - index[v]) { std::printf("      pole at (%.2f %.2f %.2f) mm: %zu directions, expected %d:", F.p[v].x * 1e3, F.p[v].y * 1e3, F.p[v].z * 1e3, ds.size(), 4 - index[v]); for (const Dir& d : ds) std::printf(" %.0f", d.at * 180 / kPi); std::printf(" of %.0f\n", A.total * 180 / kPi); }
            std::vector<double>& pd = poleDirs[v]; for (const Dir& d : ds) pd.push_back(d.at);
            plan.push_back({v, ds});
        }
        for (auto& [v, ds] : plan) startFrom(v, ds, fanAngles(v).total);
        // Corners of the kernel edges that need lines into a face: a sector that isn't a right angle or a straight run.
        std::vector<int> corners;
        for (int v = 0; v < (int)F.p.size(); ++v) if (featV[v]) corners.push_back(v);
        std::sort(corners.begin(), corners.end(), [&](int a, int b) { const V3 &p = F.p[a], &q = F.p[b]; return std::tie(p.x, p.y, p.z) < std::tie(q.x, q.y, q.z); });
        for (int v : corners) {
            const FanAngles A = fanAngles(v);
            if (A.fan.empty()) continue;
            // Sectors between kernel edges.
            std::vector<size_t> cuts; for (size_t q = 0; q < A.fan.size(); ++q) if (A.cutBefore[q]) cuts.push_back(q);
            if (cuts.empty()) continue;
            const std::vector<Dir> dirs = fieldDirs(v, A);
            for (size_t c = 0; c < cuts.size(); ++c) {
                const size_t q0 = cuts[c], q1 = c + 1 < cuts.size() ? cuts[c + 1] : (A.open ? A.fan.size() : cuts[0] + A.fan.size());
                const double s0 = A.start[q0], s1 = q1 < A.fan.size() ? A.start[q1] : (A.open ? A.total : A.start[q1 - A.fan.size()] + A.total);
                const double width = s1 - s0;
                const int quads = std::max(1, (int)std::lround(width / (kPi / 2)));
                if (quads == 2 && cuts.size() == 2) continue; // a straight run along an edge
                if (quads == 1) continue;                     // a corner: the outline turns, nothing to add
                std::vector<Dir> in;
                for (const Dir& d : dirs) {
                    double at = d.at; if (at < s0) at += A.total;
                    if (at - s0 > 0.4 && s1 - at > 0.4) in.push_back(d);
                }
                startFrom(v, in, A.total);
            }
        }
    }

    // --- 4. Cutting the traced lines into a copy of the mesh ---
    Mesh M;
    int locate(int T, V3 X) {
        const Frame& f = fr[T];
        const double ev = 1e-6 * Lf, ee = 1e-7 * Lf;
        for (int i : M.sub[T]) for (int w : M.t[i]) if (len(M.p[w] - X) < ev) return w;
        const V2 x = to2(f, X);
        for (int i : M.sub[T])
            for (int k = 0; k < 3; ++k) {
                const int a = M.t[i][k], b = M.t[i][(k + 1) % 3];
                const V2 pa = to2(f, M.p[a]), pb = to2(f, M.p[b]), e = pb - pa;
                const double l2 = e.x * e.x + e.y * e.y; if (l2 <= 0) continue;
                const double s = ((x.x - pa.x) * e.x + (x.y - pa.y) * e.y) / l2;
                if (s <= 0 || s >= 1) continue;
                if (std::abs(cross2(e, x - pa)) / std::sqrt(l2) < ee) return M.splitEdge(a, b, X);
            }
        int bestT = -1; double bestM = -1e300;
        for (int i : M.sub[T]) {
            double mn = 1e300;
            for (int k = 0; k < 3; ++k) { const V2 pa = to2(f, M.p[M.t[i][k]]), pb = to2(f, M.p[M.t[i][(k + 1) % 3]]); mn = std::min(mn, cross2(pb - pa, x - pa) / std::max(1e-300, len(M.p[M.t[i][k]] - M.p[M.t[i][(k + 1) % 3]]))); }
            if (mn > bestM) { bestM = mn; bestT = i; }
        }
        if (bestT < 0) return -1;
        return M.splitTri(bestT, X);
    }
    bool insertSeg(int T, int xv, int yv) {
        const Frame& f = fr[T];
        for (int guard = 0; guard < 10000 && xv != yv; ++guard) {
            if (M.hasEdge(xv, yv)) { M.flag[ekey(xv, yv)] = std::max(M.flagOf(xv, yv), 2); return true; }
            const V2 x = to2(f, M.p[xv]), y = to2(f, M.p[yv]), d = y - x;
            int best = -1; double bm = -1e300; int bb = -1, bc = -1;
            for (int i : M.vt[xv]) {
                if (M.dead[i] || M.orig[i] != T) continue;
                int k = 0; while (M.t[i][k] != xv) ++k;
                const int b = M.t[i][(k + 1) % 3], c = M.t[i][(k + 2) % 3];
                const V2 pb = to2(f, M.p[b]) - x, pc = to2(f, M.p[c]) - x;
                const double m = std::min(cross2(pb, d) / (len(M.p[b] - M.p[xv]) + 1e-300), cross2(d, pc) / (len(M.p[c] - M.p[xv]) + 1e-300));
                if (m > bm) { bm = m; best = i; bb = b; bc = c; }
            }
            if (best < 0) return false;
            const V2 pb = to2(f, M.p[bb]), pc = to2(f, M.p[bc]), e = pc - pb;
            const double den = cross2(d, e);
            if (std::abs(den) < 1e-300) return false;
            const double l = cross2(pb - x, d) / den;
            const double s = cross2(pb - x, e) / den; // fraction of x->y
            if (s >= 1 - 1e-9) { // y is in this triangle but not one of its corners: shouldn't happen once located
                return false;
            }
            int nx;
            if (l < 1e-6) nx = bb; else if (l > 1 - 1e-6) nx = bc;
            else nx = M.splitEdge(bb, bc, M.p[bb] + (M.p[bc] - M.p[bb]) * l);
            if (nx < 0) return false;
            M.flag[ekey(xv, nx)] = std::max(M.flagOf(xv, nx), 2);
            xv = nx;
        }
        return xv == yv;
    }
    std::vector<char> special; // vertices of the cut mesh that may be patch corners: poles, kernel edges' points, line ends
    int insertTrace(const Trace& T, int& failed) { // the cut mesh's vertex at its far end, or -1
        int end = -1;
        for (size_t s = 0; s + 1 < T.pts.size(); ++s) {
            const int a = locate(T.tri[s], T.pts[s]), b = locate(T.tri[s], T.pts[s + 1]);
            if (a < 0 || b < 0 || !insertSeg(T.tri[s], a, b)) { ++failed; continue; }
            if ((int)special.size() < (int)M.p.size()) special.resize(M.p.size(), 0);
            if (s == 0) special[a] = 1;
            if (s + 2 == T.pts.size()) { special[b] = 1; end = b; }
        }
        return end;
    }
    bool cut() {
        M = F;
        M.sub.assign(F.t.size(), {});
        for (size_t i = 0; i < M.t.size(); ++i) { M.orig[i] = (int)i; M.sub[i].push_back((int)i); }
        int failed = 0;
        special.assign(F.p.size(), 0);
        for (int v : poles) special[v] = 1;
        for (size_t i = 0; i < traces.size(); ++i) {
            Trace& T = traces[i];
            const int e = insertTrace(T, failed); T.inserted = true;
            if (e >= 0 && T.onLine) endTrace[e] = (int)i;
        }
        if (failed && dbg) std::printf("    cut: %d segments failed to insert\n", failed);
        return failed == 0;
    }

    // --- 5. Patches ---
    struct Region { std::vector<int> tris; std::vector<std::vector<int>> loops; int chi = 0; std::vector<int> corners; std::vector<double> cornerAngle; };
    std::vector<Region> regions;
    std::vector<int> regionOf;
    void findRegions() {
        regions.clear();
        regionOf.assign(M.t.size(), -1);
        for (int s = 0; s < (int)M.t.size(); ++s) {
            if (M.dead[s] || regionOf[s] >= 0) continue;
            Region R; const int id = (int)regions.size();
            std::vector<int> st{s}; regionOf[s] = id;
            while (!st.empty()) {
                const int i = st.back(); st.pop_back(); R.tris.push_back(i);
                for (int k = 0; k < 3; ++k) {
                    const int a = M.t[i][k], b = M.t[i][(k + 1) % 3];
                    if (M.flagOf(a, b)) continue;
                    const int j = M.across(i, a, b);
                    if (j >= 0 && regionOf[j] < 0) { regionOf[j] = id; st.push_back(j); }
                }
            }
            // Euler characteristic and border loops.
            std::set<int> vs; std::set<uint64_t> es; std::map<int, std::vector<int>> next;
            for (int i : R.tris)
                for (int k = 0; k < 3; ++k) {
                    const int a = M.t[i][k], b = M.t[i][(k + 1) % 3];
                    vs.insert(a); es.insert(ekey(a, b));
                    const int j = M.across(i, a, b);
                    if (M.flagOf(a, b) || j < 0 || regionOf[j] != id) next[a].push_back(b);
                }
            R.chi = (int)vs.size() - (int)es.size() + (int)R.tris.size();
            std::set<std::pair<int, int>> used;
            for (auto& [a0, outs] : next)
                for (int b0 : outs) {
                    if (used.count({a0, b0})) continue;
                    std::vector<int> loop; int a = a0, b = b0;
                    for (int guard = 0; guard < 1000000; ++guard) {
                        used.insert({a, b}); loop.push_back(a);
                        if (b == a0) break;
                        auto it = next.find(b);
                        if (it == next.end()) break;
                        int nb = -1; for (int c : it->second) if (!used.count({b, c})) { nb = c; break; }
                        if (nb < 0) break;
                        a = b; b = nb;
                    }
                    R.loops.push_back(loop);
                }
            regions.push_back(std::move(R));
        }
    }
    double regionAngle(int id, int v) const {
        double s = 0;
        for (int i : M.vt[v]) if (!M.dead[i] && regionOf[i] == id) s += M.angleAt(i, v);
        return s;
    }
    // A region that isn't a disc (a wall round a cylinder) gets a line across it from a vertex of its border, at a wall's
    // own seam if it has one, so the cut lands where the UVs open anyway.
    std::set<int> continued; // rim vertices a ring cut already started from
    // A line into region id from the field-mesh vertex v on its border, across it rather than along the border.
    bool cutFromVertex(int id, int v) {
        const FanAngles A = fanAngles(v);
        std::vector<Dir> in;
        for (const Dir& d : fieldDirs(v, A)) {
            bool mine = false; // the field triangle's pieces at the vertex belong to the region
            for (int i : M.vt[v]) if (!M.dead[i] && M.orig[i] == d.tri && i < (int)regionOf.size() && regionOf[i] == id) mine = true;
            if (!mine) continue;
            bool along = false;
            int k = 0; while (F.t[d.tri][k] != v) ++k;
            for (int e : {F.t[d.tri][(k + 1) % 3], F.t[d.tri][(k + 2) % 3]}) if (F.flagOf(v, e) && std::abs(wrapPi(angIn(fr[d.tri], F.p[e] - F.p[v]) - d.ang)) < 0.4) along = true;
            if (!along) in.push_back(d);
        }
        if (in.empty()) return false;
        addTrace(trace(v, in[0].tri, in[0].ang));
        return lineIn();
    }
    // Cut the newest line into the mesh; its far end, met already, needs no line of its own.
    bool lineIn() {
        if (traces.empty() || traces.back().inserted) return false;
        traces.back().inserted = true;
        if (dbgLevel >= 3) std::printf("        cutting in %zu (%zu pts)\n", traces.size() - 1, traces.back().pts.size());
        int failed = 0; const int end = insertTrace(traces.back(), failed);
        if (dbgLevel >= 3) std::printf("        cut in, end %d\n", end);
        if (end >= 0) continued.insert(end);
        if (end >= 0 && traces.back().onLine) endTrace[end] = (int)traces.size() - 1;
        return true;
    }
    // T-junctions: where a line stopped on another one. Counts round a chain of them can have no answer (a side that must
    // be both a and a + b); carrying such a line on through the one it met makes its strip go on, which always has one.
    std::map<int, int> endTrace; // cut-mesh vertex -> the line that ended there on another line
    std::set<int> extended;
    std::vector<int> unsettled;  // regions whose counts didn't settle, from solveCounts
    bool extendAt(int w) {
        auto it = endTrace.find(w);
        if (it == endTrace.end() || extended.count(w)) return false;
        extended.insert(w);
        const Trace& T0 = traces[it->second];
        const V3 x = T0.pts.back(), dir3 = T0.pts.back() - T0.pts[T0.pts.size() - 2];
        const int t0 = T0.tri.back(), atV = T0.endV;
        if (atV < 0) {
            const Frame& f = fr[t0];
            addTrace(trace(-1, t0, angIn(f, dir3 - f.n * dot(dir3, f.n)), x));
        } else { // at a field-mesh vertex: the triangle round it whose corner holds the direction
            int nt = -1; double nm = -1e300, na = 0;
            for (int i : F.vt[atV]) {
                int k = 0; while (F.t[i][k] != atV) ++k;
                const Frame& g = fr[i];
                const double a0 = angIn(g, F.p[F.t[i][(k + 1) % 3]] - F.p[atV]), wd = F.angleAt(i, atV);
                double rel = wrap2pi(angIn(g, dir3 - g.n * dot(dir3, g.n)) - a0);
                if (rel > kPi + wd / 2) rel -= 2 * kPi;
                const double margin = std::min(rel, wd - rel);
                if (margin > nm) { nm = margin; nt = i; na = a0 + std::clamp(rel, 1e-6 * wd, wd * (1 - 1e-6)); }
            }
            if (nt < 0) return false;
            addTrace(trace(atV, nt, na));
        }
        return lineIn();
    }
    bool extendRunaway() {
        bool any = false;
        for (int id : unsettled)
            for (const std::vector<int>& loop : regions[id].loops)
                for (int w : loop) {
                    if (dbgLevel >= 2 && ((w < (int)special.size() && special[w]) || (w < (int)featV.size() && featV[w]))) {
                        const auto& C = regions[id].corners;
                        std::printf("        region %d border (%.2f %.2f %.2f) %s%s%s%s%s\n", id, M.p[w].x * 1e3, M.p[w].y * 1e3, M.p[w].z * 1e3, std::find(C.begin(), C.end(), w) != C.end() ? "corner " : "", endTrace.count(w) ? "T-end " : "", extended.count(w) ? "extended " : "", w < (int)F.p.size() ? "field-vertex " : "", w < (int)featV.size() && featV[w] ? "kernel " : "");
                    }
                    if (extendAt(w)) { any = true; continue; }
                    // a line end on a straight stretch of this patch's border (on a kernel edge, from the face beside):
                    // carried on into this patch
                    const auto& C = regions[id].corners;
                    if (std::find(C.begin(), C.end(), w) == C.end() && continueInto(id, w, true)) any = true;
                }
        if (dbg) std::printf("    counts: carried %s T-junction lines on through %zu unsettled patches\n", any ? "their" : "no", unsettled.size());
        return any;
    }
    bool cutRings() {
        bool any = false;
        for (size_t id = 0; id < regions.size(); ++id) {
            const Region& R = regions[id];
            if (R.chi == 1 && R.loops.size() == 1) continue;
            // A ring (chi 0): two loops, or one where its two rims touch at a vertex. Other topologies: reported later.
            if (R.loops.size() < 2 && R.chi != 0) continue;
            // Best: carry on every line that already meets the rim from the face beside it (a line end on a loop), so
            // the ring falls into discs whose corners match the faces beside them.
            {
                bool done = false;
                for (const std::vector<int>& loop : R.loops) for (int w : loop)
                    if (continueInto((int)id, w)) any = done = true;
                if (done) continue;
            }
            // Otherwise from a wall's seam; a ring cut once already (it reads as a ring still) gets a second cut as far
            // from the first as its rim goes, so it falls into two discs.
            int bestV = -1; double bestScore = -1;
            std::vector<V3> usedHere;
            for (int v : R.loops[0]) if (continued.count(v)) usedHere.push_back(M.p[v]);
            for (int v : R.loops[0]) {
                if (v >= (int)F.p.size() || continued.count(v)) continue;
                double sc;
                if (usedHere.empty()) sc = seamV[v] ? 2 : 1;
                else { sc = 1e300; for (const V3& c : usedHere) sc = std::min(sc, len(M.p[v] - c)); }
                if (sc > bestScore) { bestScore = sc; bestV = v; }
            }
            if (bestV < 0) continue;
            continued.insert(bestV);
            if (cutFromVertex((int)id, bestV)) any = true;
        }
        return any;
    }
    // Carry the line that ends at w (a line end on region id's border, on a kernel edge or a field-mesh vertex) on into
    // region id.
    bool continueInto(int id, int w, bool repair = false) {
                {
                    const bool kernelV = false; // where kernel edges branch is a T too, but carrying lines on from every
                                                // facet corner of a faceted wall floods it with lines
                    if (!kernelV && (w >= (int)special.size() || !special[w])) return false;
                    if (repair) { if (extended.count(w)) return false; extended.insert(w); }
                    else { if (continued.count(w)) return false; continued.insert(w); }
                    if (w < (int)F.p.size()) return index[w] == 0 && cutFromVertex(id, w);
                    // the kernel edge of the field mesh it lies on, and the field triangle on this region's side
                    int fa = -1, fb = -1, ft = -1;
                    for (int i : M.vt[w]) {
                        if (M.dead[i] || i >= (int)regionOf.size() || regionOf[i] != (int)id) continue;
                        const int T = M.orig[i];
                        for (int k = 0; k < 3 && ft < 0; ++k) {
                            const int a = F.t[T][k], b = F.t[T][(k + 1) % 3];
                            if (F.flagOf(a, b) != 1) continue;
                            const V3 e = F.p[b] - F.p[a]; const double l2 = dot(e, e);
                            const double s = dot(M.p[w] - F.p[a], e) / l2;
                            if (s > 0 && s < 1 && len(F.p[a] + e * s - M.p[w]) < 1e-6 * Lf) { fa = a; fb = b; ft = T; }
                        }
                        if (ft >= 0) break;
                    }
                    if (ft < 0) return false;
                    // the field direction pointing most squarely into the triangle
                    const V3 e = unit(F.p[fb] - F.p[fa]); const V3 inward = unit(cross(fr[ft].n, e) * (dot(cross(fr[ft].n, e), (F.p[F.t[ft][0]] + F.p[F.t[ft][1]] + F.p[F.t[ft][2]]) * (1.0 / 3) - M.p[w]) < 0 ? -1.0 : 1.0));
                    const double base = std::arg(u[ft]) / 4, ai = angIn(fr[ft], inward);
                    const double a = base + std::round((ai - base) / (kPi / 2)) * (kPi / 2);
                    addTrace(trace(-1, ft, a, M.p[w], fa, fb));
                    return lineIn();
                }
    }

    // --- 6. Counts and fill ---
    struct LEdge { std::vector<int> path; double len = 0, target = 1; int n = 1; bool kernel = false; std::vector<uint32_t> out; };
    std::vector<LEdge> ledges;
    struct Piece { int e; bool rev; };
    std::vector<std::vector<std::vector<Piece>>> sides; // per region, per side (3 to 8)
    std::vector<char> good;                              // per region: four corners, a disc
    GameMesh out;
    std::vector<std::vector<int>> outFaces; // per output vertex: the kernel faces it lies on
    std::map<int, uint32_t> nodeOut;

    uint32_t outVert(V3 x, std::vector<int> faces) {
        Vert v{}; v.p[0] = x.x; v.p[1] = x.y; v.p[2] = x.z;
        out.verts.push_back(v); outFaces.push_back(std::move(faces));
        return (uint32_t)out.verts.size() - 1;
    }
    std::vector<int> facesAt(int v) const { std::set<int> s; for (int i : M.vt[v]) if (!M.dead[i]) s.insert(M.tf[i]); return {s.begin(), s.end()}; }

    bool layoutEdges() {
        std::set<int> nodes;
        ledges.clear();
        good.assign(regions.size(), 0);
        for (size_t id = 0; id < regions.size(); ++id) {
            Region& R = regions[id];
            if (R.chi != 1 || R.loops.size() != 1) continue;
            for (int v : R.loops[0]) {
                // A bend along a traced line is never a corner; kernel edges' points, poles and line ends can be.
                const bool onKernel = v < (int)featV.size() && featV[v];
                if (!onKernel && !(v < (int)special.size() && special[v])) continue;
                const double a = regionAngle((int)id, v);
                // At a pole each wedge between its lines is one quarter turn of the field, whatever its angle (a 3-pole's
                // are near 120 degrees): a corner. Elsewhere the angle says.
                const bool pole = v < (int)index.size() && index[v] != 0;
                const int q = pole ? 1 : (int)std::lround(a / (kPi / 2));
                if (q <= 1) { R.corners.push_back(v); R.cornerAngle.push_back(a); }
            }
            // Two corners (a lens between two lines that meet at a sharp angle): a corner in the middle of each side, by
            // length, makes it a four-sided strip with two flat corners. The patch beyond only gets one more node.
            if (R.corners.size() == 2) {
                const auto& lp = R.loops[0];
                const int N = (int)lp.size();
                std::vector<int> at;
                for (int c : R.corners) at.push_back((int)(std::find(lp.begin(), lp.end(), c) - lp.begin()));
                std::vector<int> mids;
                for (int k = 0; k < 2; ++k) {
                    const int a = at[k], b = at[1 - k];
                    double total = 0;
                    for (int i = a; i != b; i = (i + 1) % N) total += len(M.p[lp[(i + 1) % N]] - M.p[lp[i]]);
                    double run = 0; int best = -1; double bestd = 1e300;
                    for (int i = (a + 1) % N; i != b; i = (i + 1) % N) {
                        run += len(M.p[lp[i]] - M.p[lp[(i + N - 1) % N]]);
                        if (std::abs(run - total / 2) < bestd) { bestd = std::abs(run - total / 2); best = i; }
                    }
                    if (best >= 0) mids.push_back(best);
                }
                if (!mids.empty()) { // one side without inner points (the lines left a pole together): a triangle
                    std::vector<int> idx = {at[0], at[1]};
                    idx.insert(idx.end(), mids.begin(), mids.end());
                    std::sort(idx.begin(), idx.end());
                    std::vector<int> nc; std::vector<double> na;
                    for (int i : idx) {
                        nc.push_back(lp[i]);
                        const auto it = std::find(R.corners.begin(), R.corners.end(), lp[i]);
                        na.push_back(it != R.corners.end() ? R.cornerAngle[it - R.corners.begin()] : kPi);
                    }
                    R.corners = nc; R.cornerAngle = na;
                }
            }
            for (int v : R.corners) nodes.insert(v);
            // Four corners: a grid. Three or five: that many grids round a pole in the middle (a 3- or 5-pole the
            // field put there or near), as a modeller fills such a patch.
            good[id] = R.corners.size() >= 3 && R.corners.size() <= 8;
            if (dbg && !good[id]) {
                std::printf("      region %zu: %zu corners at", id, R.corners.size());
                for (size_t k = 0; k < R.corners.size(); ++k) std::printf(" %.0f%s", R.cornerAngle[k] * 180 / kPi, (R.corners[k] < (int)index.size() && index[R.corners[k]]) ? "p" : "");
                std::printf("\n");
            }
        }
        // Where borders branch (three or more border edges meet, or one ends) is a node too even if no patch has a corner
        // there, so both sides of every piece cut it at the same points.
        {
            std::unordered_map<int, std::set<int>> nb;
            for (size_t id = 0; id < regions.size(); ++id)
                for (const std::vector<int>& L : regions[id].loops)
                    for (size_t z = 0; z < L.size(); ++z) { const int a = L[z], b = L[(z + 1) % L.size()]; if (a != b) { nb[a].insert(b); nb[b].insert(a); } }
            for (auto& [v, s] : nb) if (s.size() != 2) nodes.insert(v);
        }
        // Each region's loop cut at every node; a piece is a layout edge, shared with the region across it.
        std::unordered_map<uint64_t, int> edgeOfFirst; // first mesh edge of a piece (either way) -> layout edge
        std::map<std::vector<int>, int> edgeOfPath;    // a piece's mesh path, lowest end first -> layout edge
        sides.assign(regions.size(), {});
        int unmatched = 0;
        for (size_t id = 0; id < regions.size(); ++id) {
            if (!good[id]) continue;
            const Region& R = regions[id];
            sides[id].assign(R.corners.size(), {});
            const std::vector<int>& L = R.loops[0];
            const size_t n = L.size();
            size_t s0 = 0; while (L[s0] != R.corners[0]) ++s0;
            int side = -1;
            for (size_t q = 0; q < n; ) {
                const size_t at = (s0 + q) % n;
                if (std::find(R.corners.begin(), R.corners.end(), L[at]) != R.corners.end()) ++side;
                std::vector<int> path{L[at]};
                size_t r = q + 1;
                for (; r <= n; ++r) { path.push_back(L[(s0 + r) % n]); if (nodes.count(L[(s0 + r) % n])) break; }
                // Shared with the region across: the same path, either way.
                std::vector<int> key = path; const bool flip = key.front() > key.back() || (key.front() == key.back() && key[1] > key[key.size() - 2]);
                if (flip) std::reverse(key.begin(), key.end());
                int e = -1; bool rev = false;
                auto it = edgeOfPath.find(key);
                if (it != edgeOfPath.end()) { e = it->second; rev = ledges[e].path.front() != path.front() || (path.front() == path.back() && ledges[e].path[1] != path[1]); }
                else {
                    if (edgeOfFirst.count(ekey(path[0], path[1])) || edgeOfFirst.count(ekey(path[path.size() - 1], path[path.size() - 2]))) { // an end edge shared, the rest not
                        ++unmatched;
                        if (dbg) {
                            auto it1 = edgeOfFirst.find(ekey(path[0], path[1])); if (it1 == edgeOfFirst.end()) it1 = edgeOfFirst.find(ekey(path[path.size() - 1], path[path.size() - 2]));
                            const LEdge& O = ledges[it1->second];
                            auto P = [&](int v) { std::printf("(%.2f %.2f %.2f)%s", M.p[v].x * 1e3, M.p[v].y * 1e3, M.p[v].z * 1e3, nodes.count(v) ? "N" : ""); };
                            std::printf("      region %zu piece ", id); P(path.front()); std::printf(" -> "); P(path.back()); std::printf(" %zu pts; other ", path.size()); P(O.path.front()); std::printf(" -> "); P(O.path.back()); std::printf(" %zu pts\n", O.path.size());
                        }
                    }
                    {
                        LEdge E; E.path = path;
                        double kern = 0; bool allKernel = true;
                        for (size_t z = 0; z + 1 < path.size(); ++z) {
                            const double l = len(M.p[path[z + 1]] - M.p[path[z]]); E.len += l;
                            const int fl = M.flagOf(path[z], path[z + 1]);
                            auto sit = M.seg.find(ekey(path[z], path[z + 1]));
                            if (fl == 1 && sit != M.seg.end() && sit->second > 0) kern += l / sit->second; else allKernel = false;
                        }
                        E.kernel = allKernel;
                        E.target = allKernel ? kern : E.len / Lref;
                        E.n = std::max(1, (int)std::lround(allKernel ? E.target : 0));
                        e = (int)ledges.size(); ledges.push_back(E);
                        edgeOfFirst[ekey(path[0], path[1])] = e; edgeOfFirst[ekey(path[path.size() - 1], path[path.size() - 2])] = e;
                        edgeOfPath[key] = e;
                    }
                }
                sides[id][std::clamp(side, 0, (int)R.corners.size() - 1)].push_back({e, rev});
                q = r;
            }
        }
        if (dbg && unmatched) std::printf("    %d layout edges matched one-sided\n", unmatched);
        return true;
    }
    // A 3-, 5- or 6-sided patch is filled round a pole in its middle: a spoke from a point on each side to the middle,
    // one four-sided sector per corner. Sector k: side k from corner k to its split point (a[k]), spoke k, spoke k-1,
    // and side k-1 from its split point back to corner k. A sector with equal opposite sides is a plain grid; the
    // mismatch is by how much they aren't, summed. -1 if the patch can't be split (a side under 2) or, when strict,
    // its total is odd.
    struct SectorPlan { std::vector<int> a, x; int mismatch = 0; };
    static int planSectors(const std::vector<int>& s, SectorPlan& P, bool strict) {
        const int n = (int)s.size();
        for (int v : s) if (v < 2) return -1;
        // Spokes as near as they can be to side k = spoke k-1 + spoke k+1 (least squares), at least 1.
        std::vector<double> x(n);
        { double avg = 0; for (int v : s) avg += v; avg /= 2.0 * n; for (double& v : x) v = std::max(1.0, avg); }
        for (int it = 0; it < 80; ++it)
            for (int k = 0; k < n; ++k) {
                const int km = (k + n - 1) % n, kp = (k + 1) % n;
                x[k] = std::max(1.0, 0.5 * ((s[km] - x[(km + n - 1) % n]) + (s[kp] - x[(kp + 1) % n])));
            }
        P.x.assign(n, 1); P.a.assign(n, 1);
        for (int k = 0; k < n; ++k) P.x[k] = std::max(1, (int)std::lround(x[k]));
        for (int k = 0; k < n; ++k) {
            const int xm = P.x[(k + n - 1) % n], xp = P.x[(k + 1) % n];
            P.a[k] = std::clamp((int)std::lround((double)s[k] * xm / (xm + xp)), 1, s[k] - 1);
        }
        auto sectorSum = [&](int k) { const int km = (k + n - 1) % n; return P.a[k] + P.x[k] + P.x[km] + (s[km] - P.a[km]); };
        auto mism = [&]() {
            int m = 0;
            for (int k = 0; k < n; ++k) { const int km = (k + n - 1) % n; m += std::abs(P.a[k] - P.x[km]) + std::abs(s[km] - P.a[km] - P.x[k]); }
            return m;
        };
        // Odd sectors, in pairs: change spoke k or split k (each lies in sectors k and k+1), whichever leaves less mismatch.
        for (int k = 0; k + 1 < n; ++k) {
            if (sectorSum(k) % 2 == 0) continue;
            int best = 1 << 30, bw = -1, bd = 0;
            for (int w = 0; w < 2; ++w)
                for (int d : {1, -1}) {
                    int& v = w ? P.a[k] : P.x[k];
                    if (v + d < 1 || (w && v + d > s[k] - 1)) continue;
                    v += d; const int m = mism(); v -= d;
                    if (m < best) { best = m; bw = w; bd = d; }
                }
            if (bw < 0) return -1;
            (bw ? P.a[k] : P.x[k]) += bd;
        }
        if (strict && sectorSum(n - 1) % 2) return -1;
        P.mismatch = mism();
        return P.mismatch;
    }
    // Counts, solved over the whole part at once (QuadWild's edge tessellation, without an integer solver). Each layout
    // edge as near its target as it can be, each patch's opposite sides as near equal as they can be, and every patch's
    // total even: that is all fill() needs. Start from the rounded targets, pair up the patches left odd along the
    // shortest paths between them, then keep every closed walk of +-1 changes (a strip, often) that lowers the cost.
    std::vector<std::vector<int>> regionsOfEdge; // per layout edge: the good regions on its sides
    double lambda = std::getenv("ANVIL_QLAMBDA") ? std::atof(std::getenv("ANVIL_QLAMBDA")) : 2.0; // a unit of mismatch against counts
    mutable std::map<std::vector<int>, int> planCache;
    int sideCount(int id, int k) const { int x = 0; for (const Piece& p : sides[id][k]) x += ledges[p.e].n; return x; }
    std::vector<int> sideCounts(int id) const { std::vector<int> s(sides[id].size()); for (size_t k = 0; k < s.size(); ++k) s[k] = sideCount(id, (int)k); return s; }
    double edgeCost(int e, int n) const { const LEdge& E = ledges[e]; const double d = n - E.target; return (E.kernel ? 4.0 : 1.0) * d * d / std::max(1.0, E.target); }
    double patchCost(int id) const {
        const std::vector<int> s = sideCounts(id);
        for (int v : s) if (v < 1) return 1e9;
        if (s.size() == 4) return lambda * (std::abs(s[0] - s[2]) + std::abs(s[1] - s[3]));
        auto it = planCache.find(s);
        int m;
        if (it != planCache.end()) m = it->second;
        else { SectorPlan P; m = planSectors(s, P, false); planCache[s] = m; }
        return m < 0 ? 1e6 : lambda * m;
    }
    // The region across edge e from region id: -1 none (outside the good patches), -2 id on both sides.
    int across(int e, int id) const {
        const auto& R = regionsOfEdge[e];
        int mine = 0, other = -1;
        for (int r : R) { if (r == id) ++mine; else if (other < 0) other = r; }
        if (mine >= 2) return -2;
        return other;
    }
    bool solveCounts() {
        regionsOfEdge.assign(ledges.size(), {});
        for (size_t id = 0; id < regions.size(); ++id)
            if (good[id]) for (const auto& S : sides[id]) for (const Piece& p : S) regionsOfEdge[p.e].push_back((int)id);
        // First as real numbers: near the targets, with opposite sides of four-sided patches pulled hard to equal (least
        // squares, by coordinate steps). Edges along one strip then come out the same and round the same way.
        {
            struct Pair { std::vector<std::pair<int, int>> terms; double r = 0; }; // side a minus side b: (edge, +-1)
            std::vector<Pair> pairs; std::vector<std::vector<std::pair<int, int>>> pairsOf(ledges.size()); // (pair, sign)
            for (size_t id = 0; id < regions.size(); ++id) {
                if (!good[id] || sides[id].size() != 4) continue;
                for (int k = 0; k < 2; ++k) {
                    std::map<int, int> sg;
                    for (const Piece& p : sides[id][k]) sg[p.e]++;
                    for (const Piece& p : sides[id][k + 2]) sg[p.e]--;
                    Pair P; for (auto& [e, s] : sg) if (s) P.terms.push_back({e, s});
                    if (P.terms.empty()) continue;
                    for (auto& [e, s] : P.terms) pairsOf[e].push_back({(int)pairs.size(), s});
                    pairs.push_back(P);
                }
            }
            std::vector<double> x(ledges.size());
            for (size_t e = 0; e < ledges.size(); ++e) x[e] = std::max(1.0, ledges[e].target);
            for (Pair& P : pairs) { P.r = 0; for (auto& [e, s] : P.terms) P.r += s * x[e]; }
            const double mu = 20;
            for (int sweep = 0; sweep < 4000; ++sweep) {
                double mv = 0;
                for (size_t e = 0; e < ledges.size(); ++e) {
                    const double w = (ledges[e].kernel ? 4.0 : 1.0) / std::max(1.0, ledges[e].target);
                    double g = w * (x[e] - ledges[e].target), h = w;
                    for (auto& [pi, s] : pairsOf[e]) { g += mu * s * pairs[pi].r; h += mu * s * s; }
                    const double nx = std::max(1.0, x[e] - g / h), d = nx - x[e];
                    if (d == 0) continue;
                    x[e] = nx; mv = std::max(mv, std::abs(d));
                    for (auto& [pi, s] : pairsOf[e]) pairs[pi].r += s * d;
                }
                if (mv < 1e-7) break;
            }
            for (size_t e = 0; e < ledges.size(); ++e) ledges[e].n = std::max(1, (int)std::lround(x[e]));
            if (dbgLevel >= 2) {
                double rmax = 0; for (const Pair& P : pairs) rmax = std::max(rmax, std::abs(P.r));
                std::printf("    counts as reals: %zu side pairs, largest difference %.3f\n", pairs.size(), rmax);
            }
        }
        auto mismatchNow = [&]() { double m = 0; for (size_t id = 0; id < regions.size(); ++id) if (good[id]) { const double c = patchCost((int)id); if (c < 1e5) m += c / lambda; } return m; };
        if (dbgLevel >= 2) std::printf("    mismatch after rounding %.0f\n", mismatchNow());
        // Sides of patches filled round a middle pole: at least 2, so each can be split for its spoke.
        for (size_t id = 0; id < regions.size(); ++id) {
            if (!good[id] || sides[id].size() == 4) continue;
            for (size_t k = 0; k < sides[id].size(); ++k)
                while (sideCount((int)id, (int)k) < 2) {
                    int best = sides[id][k][0].e; double bd = 1e300;
                    for (const Piece& p : sides[id][k]) { const double d = edgeCost(p.e, ledges[p.e].n + 1) - edgeCost(p.e, ledges[p.e].n); if (d < bd) { bd = d; best = p.e; } }
                    ledges[best].n++;
                }
        }
        auto total = [&](int id) { int t = 0; for (size_t k = 0; k < sides[id].size(); ++k) t += sideCount(id, (int)k); return t; };
        auto localCost = [&](int e) { double c = edgeCost(e, ledges[e].n); std::set<int> rs(regionsOfEdge[e].begin(), regionsOfEdge[e].end()); for (int r : rs) c += patchCost(r); return c; };
        auto bump = [&](int e) { // +1 or -1 on e, whichever costs less
            double best = 1e300; int bd = 1;
            for (int d : {1, -1}) {
                if (ledges[e].n + d < 1) continue;
                const double c0 = localCost(e); ledges[e].n += d; const double c1 = localCost(e); ledges[e].n -= d;
                if (c1 - c0 < best) { best = c1 - c0; bd = d; }
            }
            ledges[e].n += bd;
        };
        // Odd patches: each to the nearest other odd one (or to the outside), one change per edge on the way.
        std::vector<char> odd(regions.size(), 0);
        for (size_t id = 0; id < regions.size(); ++id) if (good[id]) odd[id] = total((int)id) % 2;
        for (size_t o = 0; o < regions.size(); ++o) {
            if (!odd[o]) continue;
            std::vector<int> fromE(regions.size(), -1), fromR(regions.size(), -1);
            std::vector<char> seen(regions.size(), 0);
            std::vector<int> q{(int)o}; seen[o] = 1;
            int end = -1, outEdge = -1, outFrom = -1;
            for (size_t h = 0; h < q.size() && end < 0 && outEdge < 0; ++h) {
                const int X = q[h];
                for (const auto& S : sides[X]) {
                    for (const Piece& p : S) {
                        const int Y = across(p.e, X);
                        if (Y == -2) continue;
                        if (Y == -1) { outEdge = p.e; outFrom = X; break; }
                        if (seen[Y]) continue;
                        seen[Y] = 1; fromE[Y] = p.e; fromR[Y] = X; q.push_back(Y);
                        if (odd[Y]) { end = Y; break; }
                    }
                    if (end >= 0 || outEdge >= 0) break;
                }
            }
            if (end < 0 && outEdge < 0) continue; // nothing to pair with: stays unsettled
            std::vector<int> path;
            int at = end;
            if (outEdge >= 0) { path.push_back(outEdge); at = outFrom; }
            while (at != (int)o) { path.push_back(fromE[at]); at = fromR[at]; }
            for (int e : path) bump(e);
            odd[o] = 0; if (end >= 0) odd[end] = 0;
        }
        // Closed walks: change one edge, then in the patch across, the edge that costs least, on until the walk comes back
        // to where it started or leaves the good patches. Every patch it passes through keeps its parity.
        auto walk = [&](int e0, int d0) {
            if (ledges[e0].n + d0 < 1) return false;
            std::map<int, double> baseR; std::map<int, double> baseE; std::vector<std::pair<int, int>> ch;
            auto change = [&](int e, int d) {
                if (!baseE.count(e)) baseE[e] = edgeCost(e, ledges[e].n);
                for (int r : regionsOfEdge[e]) if (!baseR.count(r)) baseR[r] = patchCost(r);
                ledges[e].n += d; ch.push_back({e, d});
            };
            change(e0, d0);
            // The walk's two open ends: A, where it must come back to (-1: the outside), and X, where it goes on from.
            int A = -1, X = -1;
            if (std::abs(d0) == 1) {
                const auto& R = regionsOfEdge[e0];
                if (R.size() >= 2 && R[0] != R[1]) { A = R[0]; X = R[1]; }
                else if (R.size() == 1) X = R[0];
            }
            bool closed = X < 0;
            int last = e0;
            for (int step = 0; !closed && step < 48; ++step) {
                int bf = -1, bd = 0; double bc = 1e300;
                for (const auto& S : sides[X])
                    for (const Piece& p : S) {
                        if (p.e == last) continue;
                        const int Y = across(p.e, X);
                        if (Y == -2) continue;
                        for (int d : {1, -1}) {
                            if (ledges[p.e].n + d < 1) continue;
                            const double c0 = edgeCost(p.e, ledges[p.e].n) + patchCost(X) + (Y >= 0 ? patchCost(Y) : 0);
                            ledges[p.e].n += d;
                            double c1 = edgeCost(p.e, ledges[p.e].n) + patchCost(X) + (Y >= 0 ? patchCost(Y) : 0);
                            ledges[p.e].n -= d;
                            if (Y == A) c1 -= 1e-6; // closing wins a tie
                            if (c1 - c0 < bc) { bc = c1 - c0; bf = p.e; bd = d; }
                        }
                    }
                if (bf < 0) break;
                const int Y = across(bf, X);
                change(bf, bd); last = bf;
                if (Y == A) closed = true; else if (Y < 0) break; else X = Y;
            }
            double delta = 0;
            if (closed) {
                for (auto& [r, c] : baseR) delta += patchCost(r) - c;
                for (auto& [e, c] : baseE) delta += edgeCost(e, ledges[e].n) - c;
            }
            if (closed && delta < -1e-9) return true;
            for (auto it = ch.rbegin(); it != ch.rend(); ++it) ledges[it->first].n -= it->second;
            return false;
        };
        if (dbgLevel >= 2) std::printf("    mismatch after parity %.0f\n", mismatchNow());
        int moves = 0;
        for (int pass = 0; pass < 40; ++pass) {
            bool improved = false;
            for (size_t e = 0; e < ledges.size(); ++e)
                for (int d : {1, -1, 2, -2}) if (walk((int)e, d)) { improved = true; ++moves; }
            if (!improved) break;
        }
        unsettled.clear();
        int mism = 0; double cost = 0;
        for (size_t e = 0; e < ledges.size(); ++e) cost += edgeCost((int)e, ledges[e].n);
        for (size_t id = 0; id < regions.size(); ++id) {
            if (!good[id]) continue;
            const std::vector<int> s = sideCounts((int)id);
            bool ok = total((int)id) % 2 == 0;
            for (int v : s) if (v < 1) ok = false;
            if (ok && s.size() != 4) { SectorPlan P; ok = planSectors(s, P, true) >= 0; }
            if (!ok) {
                unsettled.push_back((int)id);
                if (dbg) { std::printf("      unsettled region %zu, total %d, sides", id, total((int)id)); for (int v : s) std::printf(" %d", v); std::printf("\n"); }
            }
            const double pc = patchCost((int)id); cost += pc; if (pc > 0 && pc < 1e5) mism += (int)std::lround(pc / std::max(1e-9, lambda));
        }
        if (dbg) std::printf("    counts: %d moves, cost %.2f, mismatch %d, %zu unsettled\n", moves, cost, mism, unsettled.size());
        return unsettled.empty();
    }
    void edgePoints() {
        for (LEdge& E : ledges) {
            E.out.clear();
            auto node = [&](int v) { auto it = nodeOut.find(v); if (it != nodeOut.end()) return it->second; return nodeOut[v] = outVert(M.p[v], facesAt(v)); };
            E.out.push_back(node(E.path.front()));
            std::vector<double> acc{0};
            for (size_t z = 0; z + 1 < E.path.size(); ++z) acc.push_back(acc.back() + len(M.p[E.path[z + 1]] - M.p[E.path[z]]));
            for (int k = 1; k < E.n; ++k) {
                const double s = acc.back() * k / E.n;
                size_t z = 0; while (z + 2 < acc.size() && acc[z + 1] < s) ++z;
                const double f = (s - acc[z]) / std::max(1e-300, acc[z + 1] - acc[z]);
                const int a = E.path[z], b = E.path[z + 1];
                std::vector<int> fs;
                for (int i : {M.e2t.count(ekey(a, b)) ? M.e2t.at(ekey(a, b))[0] : -1, M.e2t.count(ekey(a, b)) ? M.e2t.at(ekey(a, b))[1] : -1}) if (i >= 0 && std::find(fs.begin(), fs.end(), M.tf[i]) == fs.end()) fs.push_back(M.tf[i]);
                E.out.push_back(outVert(M.p[a] + (M.p[b] - M.p[a]) * f, fs));
            }
            E.out.push_back(node(E.path.back()));
        }
    }
    int folded = 0, unfilled = 0;
    int failWhy = 0; // debug: which check of fillPolygon gave up
    // A patch's quads are built in a flat domain (a rectangle, or a regular polygon for 3, 5 and 6 sides), smoothed
    // there, then found back on the part through the patch's harmonic map onto that domain. Border nodes are the
    // shared edge points, fixed.
    struct Dom {
        std::vector<V2> p; std::vector<char> fixed, skipped; std::vector<uint32_t> out;
        std::vector<std::array<int, 4>> quads;
        int forced = 0; // quads that had to leave a border node, or a node left in the row beyond too, without a rung
        int add(V2 x, bool fix, uint32_t o = UINT32_MAX) { p.push_back(x); fixed.push_back(fix); skipped.push_back(0); out.push_back(o); return (int)p.size() - 1; }
        void quad(std::vector<int> v) {
            std::vector<int> w;
            for (int a : v) if (w.empty() || w.back() != a) w.push_back(a);
            while (w.size() > 1 && w.front() == w.back()) w.pop_back();
            if (w.size() != 4) { ++forced; return; }
            quads.push_back({w[0], w[1], w[2], w[3]});
        }
    };
    // One row of quads between a lower chain P and an upper chain Q, both left to right, their ends joined by a rung
    // (one edge) or the same node. Each quad runs from one rung to the next (a rung: an edge from P[i] to Q[j]); where
    // one chain is longer, a quad takes two of its edges against one node of the other, leaving the middle node without
    // a rung (a 3-pole and a 5-pole once smoothed). The cheapest sequence of rungs, by dynamic programming: a node left
    // out costs 1, or 1000 if it's on the patch's border or was left out by the row beyond (it would be flat or have
    // two edges); quads are kept near the row's diagonal so the count changes spread along it.
    static void zipper(Dom& D, const std::vector<int>& P, const std::vector<int>& Q, int phase) {
        const int m = (int)P.size() - 1, k = (int)Q.size() - 1;
        if (m < 0 || k < 0) return;
        const bool sd = P.front() == Q.front(), ed = P.back() == Q.back();
        const int W = k + 1;
        std::vector<double> best((size_t)(m + 1) * W, 1e300);
        std::vector<int> from((size_t)(m + 1) * W, -1);
        best[0] = 0;
        auto leaveCost = [&](int v) { return D.fixed[v] || D.skipped[v] ? 1000.0 : 1.0; };
        const double shift = std::fmod(phase * 0.618034, 1.0) - 0.5; // rows' count changes not stacked
        for (int i = 0; i <= m; ++i)
            for (int j = 0; j <= k; ++j) {
                const double c0 = best[(size_t)i * W + j];
                if (c0 >= 1e299) continue;
                for (int di = 0; di <= 3 && i + di <= m; ++di)
                    for (int dj = 0; dj <= 3 && j + dj <= k; ++dj) {
                        const int i2 = i + di, j2 = j + dj;
                        const int shared = (i == 0 && j == 0 && sd) + (i2 == m && j2 == k && ed);
                        if (di + dj != 2 + shared) continue;
                        double c = c0;
                        for (int z = i + 1; z < i2; ++z) c += leaveCost(P[z]);
                        for (int z = j + 1; z < j2; ++z) c += leaveCost(Q[z]);
                        const double dev = (m && k) ? (i2 - (j2 + shift) * (double)m / k) : 0;
                        c += 0.02 * dev * dev / std::max(1, std::min(m, k));
                        if (c < best[(size_t)i2 * W + j2]) { best[(size_t)i2 * W + j2] = c; from[(size_t)i2 * W + j2] = i * W + j; }
                    }
            }
        if (best[(size_t)m * W + k] >= 1e299) { ++D.forced; return; }
        std::vector<std::pair<int, int>> path;
        for (int s = m * W + k; s >= 0; s = from[s]) { path.push_back({s / W, s % W}); if (s == 0) break; }
        std::reverse(path.begin(), path.end());
        for (size_t z = 0; z + 1 < path.size(); ++z) {
            const auto [i, j] = path[z]; const auto [i2, j2] = path[z + 1];
            for (int y = i + 1; y < i2; ++y) { if (D.fixed[P[y]] || D.skipped[P[y]]) ++D.forced; D.skipped[P[y]] = 1; }
            for (int y = j + 1; y < j2; ++y) { if (D.fixed[Q[y]] || D.skipped[Q[y]]) ++D.forced; D.skipped[Q[y]] = 1; }
            std::vector<int> v(P.begin() + i, P.begin() + i2 + 1);
            for (int y = j2; y >= j; --y) v.push_back(Q[y]);
            D.quad(v);
        }
    }
    // A four-sided piece with any counts whose total is even: rows of quads stacked from its bottom B to its top T, each
    // between two chains from the left side L to the right side R. The chains' counts go from B's to T's, changing
    // only in rows whose longer chain is inside the piece; where L and R differ, rows meet at a side's node.
    // B: bottom-left to bottom-right, R: up the right, T: top-right to top-left, L: down the left (counter-clockwise).
    static void rows(Dom& D, const std::vector<int>& B, const std::vector<int>& R, const std::vector<int>& T, const std::vector<int>& L, int phase) {
        const int b = (int)B.size() - 1, r = (int)R.size() - 1, t = (int)T.size() - 1, l = (int)L.size() - 1;
        const std::vector<int> Lu(L.rbegin(), L.rend()), Tu(T.rbegin(), T.rend()); // up the left, left to right on top
        const int H = std::max({l, r, b != t ? 2 : 1});
        std::vector<int> la(H + 1), ra(H + 1), n(H + 1);
        for (int j = 0; j <= H; ++j) { la[j] = (int)std::lround((double)j * l / H); ra[j] = (int)std::lround((double)j * r / H); }
        n[0] = b; n[H] = t;
        for (int j = 1; j < H; ++j) {
            double f = b;
            if (b > t) f = j == 1 ? b : b + (t - b) * double(j - 1) / (H - 1);
            else if (b < t) f = j == H - 1 ? t : b + (t - b) * double(j) / (H - 1);
            const int need = (n[j - 1] + la[j] - la[j - 1] + ra[j] - ra[j - 1]) % 2; // row j-1's total even
            int v = (int)std::floor(f); if (v % 2 != need) ++v;
            if (b > t && j == 1 && v < b) v += 2;
            if (b < t && j == H - 1 && v < t) v += 2;
            if (v < 1) v = need ? 1 : 2;
            n[j] = v;
        }
        std::vector<std::vector<int>> ch(H + 1);
        ch[0] = B; ch[H] = Tu;
        for (int j = 1; j < H; ++j) {
            const int s0 = Lu[la[j]], s1 = R[ra[j]];
            ch[j].push_back(s0);
            for (int q = 1; q < n[j]; ++q) {
                const double f = (double)q / n[j];
                ch[j].push_back(D.add({D.p[s0].x + (D.p[s1].x - D.p[s0].x) * f, D.p[s0].y + (D.p[s1].y - D.p[s0].y) * f}, false));
            }
            ch[j].push_back(s1);
        }
        for (int j = 0; j < H; ++j) zipper(D, ch[j], ch[j + 1], phase + j);
    }
    // Inside nodes to the average of their neighbours (a Tutte embedding: no folds in a convex domain).
    static void smooth(Dom& D) {
        std::vector<std::vector<int>> nb(D.p.size());
        for (const auto& q : D.quads)
            for (int z = 0; z < 4; ++z) {
                const int a = q[z], b = q[(z + 1) % 4];
                if (std::find(nb[a].begin(), nb[a].end(), b) == nb[a].end()) nb[a].push_back(b);
                if (std::find(nb[b].begin(), nb[b].end(), a) == nb[b].end()) nb[b].push_back(a);
            }
        for (int it = 0; it < 2000; ++it) {
            double mv = 0;
            for (size_t v = 0; v < D.p.size(); ++v) {
                if (D.fixed[v] || nb[v].empty()) continue;
                V2 c{};
                for (int w : nb[v]) { c.x += D.p[w].x; c.y += D.p[w].y; }
                c.x /= nb[v].size(); c.y /= nb[v].size();
                mv = std::max(mv, std::abs(c.x - D.p[v].x) + std::abs(c.y - D.p[v].y));
                D.p[v] = c;
            }
            if (mv < 1e-5) break;
        }
    }
    void fill(int id) {
        const Region& R = regions[id];
        const auto& S = sides[id];
        const int n = (int)S.size();
        const std::vector<int> s = sideCounts(id);
        int tot = 0; for (int v : s) { tot += v; if (v < 1) { ++unfilled; failWhy = 1; return; } }
        SectorPlan SP;
        if (tot % 2 || (n != 4 && planSectors(s, SP, true) < 0)) { ++unfilled; failWhy = 1; return; }
        // The domain: a rectangle of the mean counts, or a regular polygon with side 0 at the bottom.
        std::vector<V2> cor(n);
        if (n == 4) { const double W = 0.5 * (s[0] + s[2]), H = 0.5 * (s[1] + s[3]); cor = {{0, 0}, {W, 0}, {W, H}, {0, H}}; }
        else {
            const double rad = 0.5 * tot / n / std::sin(kPi / n);
            for (int k = 0; k < n; ++k) { const double a = 2 * kPi * k / n - kPi / 2 - kPi / n; cor[k] = {rad * std::cos(a), rad * std::sin(a)}; }
        }
        V2 mid{}; for (const V2& c : cor) { mid.x += c.x / n; mid.y += c.y / n; }
        auto place = [&](int side, double c) { const V2 a = cor[side], b = cor[(side + 1) % n]; const double f = c / s[side]; return V2{a.x + (b.x - a.x) * f, a.y + (b.y - a.y) * f}; };
        std::unordered_map<int, int> loc; std::vector<int> vs;
        for (int i : R.tris) for (int w : M.t[i]) if (!loc.count(w)) { loc[w] = (int)vs.size(); vs.push_back(w); }
        const int nv = (int)vs.size();
        std::vector<double> pu(nv, 0), pv(nv, 0); std::vector<char> fixedB(nv, 0);
        Dom D; std::unordered_map<uint32_t, int> nodeOf;
        std::vector<std::vector<int>> Bn(n); // each side's nodes, corner k to corner k+1
        for (int sd = 0; sd < n; ++sd) {
            double off = 0;
            for (const Piece& p : S[sd]) {
                const LEdge& E = ledges[p.e];
                std::vector<double> acc{0};
                for (size_t z = 0; z + 1 < E.path.size(); ++z) acc.push_back(acc.back() + len(M.p[E.path[z + 1]] - M.p[E.path[z]]));
                for (size_t z = 0; z < E.path.size(); ++z) {
                    double g = acc[z] / std::max(1e-300, acc.back()); if (p.rev) g = 1 - g;
                    auto it = loc.find(E.path[z]); if (it == loc.end()) continue;
                    const V2 x = place(sd, off + g * E.n); pu[it->second] = x.x; pv[it->second] = x.y; fixedB[it->second] = 1;
                }
                for (int k = (Bn[sd].empty() ? 0 : 1); k <= E.n; ++k) {
                    const uint32_t o = E.out[p.rev ? E.n - k : k];
                    auto it = nodeOf.find(o);
                    const int v = it != nodeOf.end() ? it->second : (nodeOf[o] = D.add(place(sd, off + k), true, o));
                    Bn[sd].push_back(v);
                }
                off += E.n;
            }
            if ((int)Bn[sd].size() != s[sd] + 1) { ++unfilled; failWhy = 2; return; }
        }
        if (n == 4) {
            // Rows run between the pair of sides that differ more: their count changes inside the patch.
            const int rot = std::abs(s[1] - s[3]) > std::abs(s[0] - s[2]) ? 1 : 0;
            rows(D, Bn[rot], Bn[1 + rot], Bn[(2 + rot) % 4], Bn[(3 + rot) % 4], id);
        } else {
            const int c = D.add(mid, false);
            std::vector<std::vector<int>> sp(n); // spoke k: side k's split point to the middle
            for (int k = 0; k < n; ++k) {
                const int a = Bn[k][SP.a[k]];
                sp[k].push_back(a);
                for (int q = 1; q < SP.x[k]; ++q) { const double f = (double)q / SP.x[k]; sp[k].push_back(D.add({D.p[a].x + (mid.x - D.p[a].x) * f, D.p[a].y + (mid.y - D.p[a].y) * f}, false)); }
                sp[k].push_back(c);
            }
            for (int k = 0; k < n; ++k) {
                const int km = (k + n - 1) % n;
                const std::vector<int> B(Bn[k].begin(), Bn[k].begin() + SP.a[k] + 1), T(sp[km].rbegin(), sp[km].rend()), L(Bn[km].begin() + SP.a[km], Bn[km].end());
                rows(D, B, sp[k], T, L, id + 3 * k);
            }
        }
        smooth(D);
        bool flat = false; // a quad turned over or flat in the domain
        for (const auto& q : D.quads) {
            const V2 a = D.p[q[0]], b = D.p[q[1]], c = D.p[q[2]], d = D.p[q[3]];
            if (cross2(b - a, c - a) <= 1e-9 || cross2(c - a, d - a) <= 1e-9 || cross2(c - b, d - b) <= 1e-9 || cross2(d - b, a - b) <= 1e-9) flat = true;
        }
        if (flat || D.forced) ++folded;
        if (dbg && (flat || D.forced)) { std::printf("      region %d (%d sides:", id, n); for (int v : s) std::printf(" %d", v); std::printf(") %s, %d forced\n", flat ? "flat quads" : "ok", D.forced); }
        harmonic(R, loc, pu, pv, fixedB, mid.x, mid.y);
        checkFolds(R, loc, pu, pv);
        const Locator at(*this, R, loc, pu, pv);
        for (size_t v = 0; v < D.p.size(); ++v) {
            if (D.out[v] != UINT32_MAX) continue;
            D.out[v] = at.vertex(D.p[v].x, D.p[v].y);
            if (D.out[v] == UINT32_MAX) { ++unfilled; failWhy = 3; return; }
        }
        for (const auto& q : D.quads) {
            Poly P; P.n = 4; P.face = M.tf[R.tris[0]];
            for (int z = 0; z < 4; ++z) P.v.push_back(D.out[q[z]]);
            out.polys.push_back(P);
        }
    }

    // Harmonic map of a region's inside (cotangent weights, kept positive) with its border fixed, by conjugate gradients.
    void harmonic(const Region& R, std::unordered_map<int, int>& loc, std::vector<double>& pu, std::vector<double>& pv, const std::vector<char>& fixedB, double u0, double v0) {
        const int nv = (int)pu.size();
        std::vector<std::vector<std::pair<int, double>>> nbw(nv);
        auto addW = [&](int a, int b, double w) { for (auto& [j, x] : nbw[a]) if (j == b) { x += w; return; } nbw[a].push_back({b, w}); };
        for (int i : R.tris)
            for (int k = 0; k < 3; ++k) {
                const int a = M.t[i][k], b = M.t[i][(k + 1) % 3], c = M.t[i][(k + 2) % 3];
                const V3 ea = M.p[a] - M.p[c], eb = M.p[b] - M.p[c];
                const double cot = dot(ea, eb) / std::max(1e-300, len(cross(ea, eb)));
                const double w = std::max(1e-3, 0.5 * cot);
                addW(loc[a], loc[b], w); addW(loc[b], loc[a], w);
            }
        std::vector<int> fr2; std::vector<int> sl(nv, -1);
        for (int q = 0; q < nv; ++q) if (!fixedB[q]) { sl[q] = (int)fr2.size(); fr2.push_back(q); }
        const int m = (int)fr2.size();
        for (int dim = 0; dim < 2; ++dim) {
            std::vector<double>& P = dim ? pv : pu;
            std::vector<double> x(m), b(m, 0), r(m), d(m), Ad(m);
            for (int q = 0; q < m; ++q) { const int a = fr2[q]; for (auto& [j, w] : nbw[a]) if (fixedB[j]) b[q] += w * P[j]; x[q] = dim ? v0 : u0; }
            auto apply = [&](const std::vector<double>& in, std::vector<double>& o) { for (int q = 0; q < m; ++q) { const int a = fr2[q]; double s = 0; for (auto& [j, w] : nbw[a]) { s += w * in[q]; if (!fixedB[j]) s -= w * in[sl[j]]; } o[q] = s; } };
            apply(x, Ad);
            double rr = 0; for (int q = 0; q < m; ++q) { r[q] = b[q] - Ad[q]; d[q] = r[q]; rr += r[q] * r[q]; }
            const double r0 = std::max(rr, 1e-300);
            for (int it = 0; it < 20000 && rr > 1e-24 * r0; ++it) {
                apply(d, Ad); double dAd = 0; for (int q = 0; q < m; ++q) dAd += d[q] * Ad[q];
                if (dAd <= 0) break;
                const double al = rr / dAd; double rn = 0;
                for (int q = 0; q < m; ++q) { x[q] += al * d[q]; r[q] -= al * Ad[q]; rn += r[q] * r[q]; }
                for (int q = 0; q < m; ++q) d[q] = r[q] + rn / rr * d[q];
                rr = rn;
            }
            for (int q = 0; q < m; ++q) P[fr2[q]] = x[q];
        }
    }
    void checkFolds(const Region& R, std::unordered_map<int, int>& loc, const std::vector<double>& pu, const std::vector<double>& pv) {
        for (int i : R.tris) {
            const int a = loc[M.t[i][0]], b = loc[M.t[i][1]], c = loc[M.t[i][2]];
            if ((pu[b] - pu[a]) * (pv[c] - pv[a]) - (pu[c] - pu[a]) * (pv[b] - pv[a]) < -1e-12) { ++folded; return; }
        }
    }
    // A point of a region's map found back on the part: the mapped triangle holding it, through a bucket grid.
    struct Locator {
        Layout& L; const Region& R; std::unordered_map<int, int>& loc; const std::vector<double>& pu; const std::vector<double>& pv;
        double x0 = 1e300, y0 = 1e300, cell = 1; int nx = 1, ny = 1;
        std::vector<std::vector<int>> buck;
        Locator(Layout& L_, const Region& R_, std::unordered_map<int, int>& loc_, const std::vector<double>& pu_, const std::vector<double>& pv_) : L(L_), R(R_), loc(loc_), pu(pu_), pv(pv_) {
            double x1 = -1e300, y1 = -1e300;
            for (size_t q = 0; q < pu.size(); ++q) { x0 = std::min(x0, pu[q]); x1 = std::max(x1, pu[q]); y0 = std::min(y0, pv[q]); y1 = std::max(y1, pv[q]); }
            cell = std::max(1e-9, std::sqrt((x1 - x0) * (y1 - y0) / std::max<size_t>(1, R.tris.size())) * 2);
            nx = (int)((x1 - x0) / cell) + 1; ny = (int)((y1 - y0) / cell) + 1;
            buck.assign((size_t)nx * ny, {});
            for (int i : R.tris) {
                double a0 = 1e300, a1 = -1e300, b0 = 1e300, b1 = -1e300;
                for (int w : L.M.t[i]) { const int q = loc[w]; a0 = std::min(a0, pu[q]); a1 = std::max(a1, pu[q]); b0 = std::min(b0, pv[q]); b1 = std::max(b1, pv[q]); }
                for (int gx = cx(a0); gx <= cx(a1); ++gx) for (int gy = cy(b0); gy <= cy(b1); ++gy) buck[(size_t)gx * ny + gy].push_back(i);
            }
        }
        int cx(double x) const { return std::clamp((int)std::floor((x - x0) / cell), 0, nx - 1); }
        int cy(double y) const { return std::clamp((int)std::floor((y - y0) / cell), 0, ny - 1); }
        uint32_t vertex(double u, double v) const {
            int bi = -1; double bm = -1e300, bw[3] = {0, 0, 0};
            for (int i : buck[(size_t)cx(u) * ny + cy(v)]) {
                const int a = loc.at(L.M.t[i][0]), b = loc.at(L.M.t[i][1]), c = loc.at(L.M.t[i][2]);
                const double den = (pu[b] - pu[a]) * (pv[c] - pv[a]) - (pu[c] - pu[a]) * (pv[b] - pv[a]);
                if (std::abs(den) < 1e-300) continue;
                const double l1 = ((u - pu[a]) * (pv[c] - pv[a]) - (pu[c] - pu[a]) * (v - pv[a])) / den;
                const double l2 = ((pu[b] - pu[a]) * (v - pv[a]) - (u - pu[a]) * (pv[b] - pv[a])) / den;
                const double l0 = 1 - l1 - l2, mn = std::min({l0, l1, l2});
                if (mn > bm) { bm = mn; bi = i; bw[0] = l0; bw[1] = l1; bw[2] = l2; }
            }
            if (bi < 0) return UINT32_MAX;
            const V3 x = L.M.p[L.M.t[bi][0]] * bw[0] + L.M.p[L.M.t[bi][1]] * bw[1] + L.M.p[L.M.t[bi][2]] * bw[2];
            return L.outVert(x, {L.M.tf[bi]});
        }
    };

    void finish() {
        // Back onto the kernel surfaces: one face projects, two alternate (the edge between them).
        for (size_t i = 0; i < out.verts.size(); ++i) {
            V3 x{out.verts[i].p[0], out.verts[i].p[1], out.verts[i].p[2]};
            const auto& fs = outFaces[i];
            if (fs.size() == 1) x = surf.project(fs[0], x);
            else if (fs.size() == 2) for (int r = 0; r < 4; ++r) x = surf.project(fs[r % 2], x);
            out.verts[i].p[0] = x.x; out.verts[i].p[1] = x.y; out.verts[i].p[2] = x.z;
        }
        // Polygon faces from their middles; normals averaged.
        std::vector<V3> ns(out.verts.size());
        for (Poly& P : out.polys) {
            V3 c{}, nw{};
            for (int k = 0; k < 4; ++k) { const Vert& a = out.verts[P.v[k]]; const Vert& b = out.verts[P.v[(k + 1) % 4]]; c = c + V3{a.p[0], a.p[1], a.p[2]} * 0.25; nw = nw + cross({a.p[0], a.p[1], a.p[2]}, {b.p[0], b.p[1], b.p[2]}); }
            for (int k = 0; k < 4; ++k) ns[P.v[k]] = ns[P.v[k]] + nw;
            // the face whose vertices it mostly uses
            std::map<int, int> votes; for (int k = 0; k < 4; ++k) for (int f : outFaces[P.v[k]]) votes[f]++;
            int bf = P.face, bv = 0; for (auto& [f, n] : votes) if (n > bv) { bv = n; bf = f; }
            P.face = bf;
            out.idx.insert(out.idx.end(), {P.v[0], P.v[1], P.v[2], P.v[0], P.v[2], P.v[3]});
            out.triFace.insert(out.triFace.end(), {P.face, P.face}); out.triIsland.insert(out.triIsland.end(), {-1, -1}); out.triCell.insert(out.triCell.end(), {-1, -1});
        }
        for (size_t i = 0; i < out.verts.size(); ++i) { const V3 n = unit(ns[i]); out.verts[i].n[0] = n.x; out.verts[i].n[1] = n.y; out.verts[i].n[2] = n.z; }
        out.pxPerMeter = part.pxPerMeter;
    }
    // Debug: a top view (x right, y up) of the cut mesh's flagged edges on the part's highest flat level, as a BMP.
    // Kernel edges black, traced lines red, poles blue, bad regions' corners green.
    // The cross field as a coloured mesh (ANVIL_QPLY=<file.ply>): hue is the field's direction against a world axis, taken
    // four times round so the four arms of a cross give one colour; smooth bands mean even flow, all hues meeting at a
    // point is a pole. Traced lines are black ribbons just above the surface, poles small dark squares.
    void ply(const char* path, FieldView* view = nullptr) {
        struct PV { V3 p; unsigned char r, g, b; };
        std::vector<PV> vs; std::vector<std::array<int, 3>> ts;
        auto hsv = [](double h, unsigned char& r, unsigned char& g, unsigned char& b) {
            h = std::fmod(h, 1.0); if (h < 0) h += 1; const double x = h * 6; const int i = (int)x; const double f = x - i;
            const double s = 0.75, v = 0.95, p = v * (1 - s), q = v * (1 - s * f), t = v * (1 - s * (1 - f));
            double R, G, B; switch (i % 6) { case 0: R = v; G = t; B = p; break; case 1: R = q; G = v; B = p; break; case 2: R = p; G = v; B = t; break; case 3: R = p; G = q; B = v; break; case 4: R = t; G = p; B = v; break; default: R = v; G = p; B = q; }
            r = (unsigned char)(R * 255); g = (unsigned char)(G * 255); b = (unsigned char)(B * 255);
        };
        for (size_t i = 0; i < F.t.size(); ++i) {
            const Frame& f = fr[i];
            const V3 d = dirOf(f, std::arg(u[i]) / 4);
            // the world axis least along the normal, flattened onto the triangle
            const V3 axes[3] = {{1, 0, 0}, {0, 1, 0}, {0, 0, 1}};
            int ax = 0; for (int k = 1; k < 3; ++k) if (std::abs(dot(axes[k], f.n)) < std::abs(dot(axes[ax], f.n))) ax = k;
            const V3 r0 = unit(axes[ax] - f.n * dot(axes[ax], f.n)), r1 = cross(f.n, r0);
            const double phi = std::atan2(dot(d, r1), dot(d, r0));
            unsigned char R, G, B; hsv(4 * phi / (2 * kPi), R, G, B);
            const int b0 = (int)vs.size();
            for (int k = 0; k < 3; ++k) vs.push_back({F.p[F.t[i][k]], R, G, B});
            ts.push_back({b0, b0 + 1, b0 + 2});
        }
        auto quad = [&](V3 a, V3 b, V3 c, V3 e, unsigned char g) {
            const int b0 = (int)vs.size();
            for (V3 x : {a, b, c, e}) vs.push_back({x, g, g, g});
            ts.push_back({b0, b0 + 1, b0 + 2}); ts.push_back({b0, b0 + 2, b0 + 3});
        };
        const double w = 0.09 * Lf, lift = 0.03 * Lf;
        for (const Trace& T : traces)
            for (size_t s = 0; s + 1 < T.pts.size(); ++s) {
                const V3 n = fr[T.tri[s]].n, a = T.pts[s] + n * lift, b = T.pts[s + 1] + n * lift;
                const V3 side = unit(cross(n, b - a)) * w;
                quad(a - side, b - side, b + side, a + side, 15);
            }
        for (int v : poles) {
            V3 n{}; for (int i : F.vt[v]) n = n + fr[i].n; n = unit(n);
            const V3 e1 = unit(std::abs(n.x) < 0.9 ? cross(n, V3{1, 0, 0}) : cross(n, V3{0, 1, 0})), e2 = cross(n, e1);
            const V3 c = F.p[v] + n * (2 * lift); const double h = 0.35 * Lf;
            quad(c - e1 * h - e2 * h, c + e1 * h - e2 * h, c + e1 * h + e2 * h, c - e1 * h + e2 * h, index[v] > 0 ? 60 : 110);
        }
        if (view) {
            view->p.clear(); view->n.clear(); view->c.clear();
            for (const auto& t : ts) {
                const V3 n = unit(cross(vs[t[1]].p - vs[t[0]].p, vs[t[2]].p - vs[t[0]].p));
                for (int k = 0; k < 3; ++k) {
                    const PV& q = vs[t[k]];
                    view->p.insert(view->p.end(), {(float)q.p.x, (float)q.p.y, (float)q.p.z});
                    view->n.insert(view->n.end(), {(float)n.x, (float)n.y, (float)n.z});
                    view->c.insert(view->c.end(), {q.r, q.g, q.b});
                }
            }
        }
        if (!path) return;
        FILE* fp = std::fopen(path, "wb"); if (!fp) return;
        std::fprintf(fp, "ply\nformat binary_little_endian 1.0\nelement vertex %zu\nproperty float x\nproperty float y\nproperty float z\nproperty uchar red\nproperty uchar green\nproperty uchar blue\nelement face %zu\nproperty list uchar int vertex_indices\nend_header\n", vs.size(), ts.size());
        for (const PV& p : vs) { const float x[3] = {(float)p.p.x, (float)p.p.y, (float)p.p.z}; std::fwrite(x, 4, 3, fp); std::fwrite(&p.r, 1, 1, fp); std::fwrite(&p.g, 1, 1, fp); std::fwrite(&p.b, 1, 1, fp); }
        for (const auto& t : ts) { const unsigned char three = 3; std::fwrite(&three, 1, 1, fp); std::fwrite(t.data(), 4, 3, fp); }
        std::fclose(fp);
    }
    void image(const char* path) {
        double zmax = -1e300, x0 = 1e300, x1 = -1e300, y0 = 1e300, y1 = -1e300;
        for (const V3& q : M.p) { zmax = std::max(zmax, q.z); x0 = std::min(x0, q.x); x1 = std::max(x1, q.x); y0 = std::min(y0, q.y); y1 = std::max(y1, q.y); }
        const int Wd = 1000, Ht = std::max(100, (int)(1000 * (y1 - y0) / std::max(1e-12, x1 - x0)));
        std::vector<unsigned char> img((size_t)Wd * Ht * 3, 255);
        auto px = [&](V3 q, int& X, int& Y) { X = (int)((q.x - x0) / (x1 - x0) * (Wd - 1)); Y = (int)((q.y - y0) / (y1 - y0) * (Ht - 1)); };
        auto dotAt = [&](int X, int Y, unsigned char r, unsigned char g, unsigned char b) { if (X < 0 || Y < 0 || X >= Wd || Y >= Ht) return; unsigned char* c = &img[((size_t)Y * Wd + X) * 3]; c[0] = b; c[1] = g; c[2] = r; };
        auto line = [&](V3 a, V3 b, unsigned char r, unsigned char g, unsigned char bl) { int X0, Y0, X1, Y1; px(a, X0, Y0); px(b, X1, Y1); const int n = std::max({std::abs(X1 - X0), std::abs(Y1 - Y0), 1}); for (int i = 0; i <= n; ++i) dotAt(X0 + (X1 - X0) * i / n, Y0 + (Y1 - Y0) * i / n, r, g, bl); };
        const double tol = 1e-6 * diag;
        for (auto& [k, fl] : M.flag) {
            const V3 a = M.p[(int)(k >> 32)], b = M.p[(int)(uint32_t)k];
            if (std::abs(a.z - zmax) > tol || std::abs(b.z - zmax) > tol) continue;
            if (fl == 1) line(a, b, 0, 0, 0); else line(a, b, 220, 0, 0);
        }
        for (int id : unsettled) // patches whose counts didn't settle: their triangles' middles in orange
            for (int t : regions[id].tris) {
                const V3 c = (M.p[M.t[t][0]] + M.p[M.t[t][1]] + M.p[M.t[t][2]]) * (1.0 / 3);
                if (std::abs(c.z - zmax) > tol) continue;
                int X, Y; px(c, X, Y); dotAt(X, Y, 255, 140, 0); dotAt(X + 1, Y, 255, 140, 0); dotAt(X, Y + 1, 255, 140, 0);
            }
        for (int v : poles) if (std::abs(F.p[v].z - zmax) < tol) { int X, Y; px(F.p[v], X, Y); for (int dx = -4; dx <= 4; ++dx) for (int dy = -4; dy <= 4; ++dy) dotAt(X + dx, Y + dy, index[v] > 0 ? 0 : 120, 0, 255); }
        for (size_t i = 0; i < regions.size(); ++i) if (i < good.size() && !good[i]) for (int v : regions[i].corners) if (std::abs(M.p[v].z - zmax) < tol) { int X, Y; px(M.p[v], X, Y); for (int dx = -3; dx <= 3; ++dx) for (int dy = -3; dy <= 3; ++dy) dotAt(X + dx, Y + dy, 0, 200, 0); }
        FILE* fp = std::fopen(path, "wb"); if (!fp) return;
        const int row = (Wd * 3 + 3) & ~3; const uint32_t size = 54 + row * Ht;
        unsigned char h[54] = {'B', 'M'}; auto put = [&](int at, uint32_t v) { for (int i = 0; i < 4; ++i) h[at + i] = (unsigned char)(v >> (8 * i)); };
        put(2, size); put(10, 54); put(14, 40); put(18, Wd); put(22, Ht); h[26] = 1; h[28] = 24; put(34, row * Ht);
        std::fwrite(h, 1, 54, fp);
        std::vector<unsigned char> pad(row - Wd * 3, 0);
        for (int y = 0; y < Ht; ++y) { std::fwrite(&img[(size_t)y * Wd * 3], 1, Wd * 3, fp); std::fwrite(pad.data(), 1, pad.size(), fp); }
        std::fclose(fp);
    }
    void stats() {
        std::map<std::pair<uint32_t, uint32_t>, int> edges;
        for (const Poly& p : out.polys) for (int k = 0; k < p.n; ++k) { uint32_t a = p.v[k], b = p.v[(k + 1) % p.n]; if (a > b) std::swap(a, b); edges[{a, b}]++; }
        std::vector<int> val(out.verts.size(), 0);
        int shown = 0;
        for (auto& [e, n] : edges) {
            if (n != 2) {
                rep.openEdges++;
                if (dbg && shown++ < 12) { const auto& a = out.verts[e.first].p; const auto& b = out.verts[e.second].p; std::printf("      open edge (used %d) (%.2f %.2f %.2f)-(%.2f %.2f %.2f) mm\n", n, a[0] * 1e3, a[1] * 1e3, a[2] * 1e3, b[0] * 1e3, b[1] * 1e3, b[2] * 1e3); }
            }
            val[e.first]++; val[e.second]++;
        }
        int sum = 0; for (int v : val) { if (!v) continue; rep.valence[v]++; rep.poleSum += std::abs(4 - v); sum += 4 - v; }
        rep.poleNeed = std::abs(sum); rep.quads = (int)out.polys.size(); rep.verts = (int)out.verts.size();
    }
};

} // namespace

GameMesh fieldLayoutMesh(const Part& part, const Build& build, LayoutReport& report, FieldView* view, const std::atomic<bool>* cancel) {
    report = LayoutReport{};
    if (!build.ok) { report.why = "the part didn't build"; return {}; }
    const GameMesh g = buildMesh(part, build);
    if (!g.ok) { report.why = "the game mesh failed"; return {}; }
    Layout L(part, build, report);
    L.cancel = cancel;
    auto stop = [&] { if (!L.cancelled()) return false; report.why = "cancelled"; return true; };
    if (!L.read(g)) return {};
    L.refine();
    L.compact();
    if (stop()) return {};
    L.field();
    if (stop()) return {};
    L.singularities();
    L.traceAll();
    if (stop()) return {};
    if (const char* p = std::getenv("ANVIL_QPLY")) L.ply(p);
    if (view) L.ply(nullptr, view);
    const int lost = report.irregular; report.irregular = 0;
    if (!L.cut()) { report.why = "a traced line couldn't be cut into the mesh"; }
    if (stop()) return {};
    L.findRegions();
    for (int r = 0; r < 4 && L.cutRings(); ++r) L.findRegions();
    L.layoutEdges();
    bool settled = L.solveCounts();
    const int repairs = std::getenv("ANVIL_QREPAIR") ? std::atoi(std::getenv("ANVIL_QREPAIR")) : 6;
    for (int pass = 0; pass < repairs && !settled && L.extendRunaway(); ++pass) {
        L.findRegions();
        for (int r = 0; r < 4 && L.cutRings(); ++r) L.findRegions();
        L.layoutEdges();
        settled = L.solveCounts();
    }
    if (const char* img = std::getenv("ANVIL_QIMG")) L.image(img);
    int bad = 0, notDisc = 0;
    std::map<int, int> cornerCounts;
    for (size_t i = 0; i < L.regions.size(); ++i) {
        if (L.regions[i].chi != 1 || L.regions[i].loops.size() != 1) {
            ++notDisc;
            if (L.dbg) std::printf("      region %zu not a disc: chi %d, %zu loops, %zu triangles\n", i, L.regions[i].chi, L.regions[i].loops.size(), L.regions[i].tris.size());
            continue;
        }
        cornerCounts[(int)L.regions[i].corners.size()]++;
        if (!L.good[i]) ++bad;
    }
    report.patches = (int)L.regions.size();
    if (L.dbg) {
        std::printf("    %zu lines (%d lost), %zu regions: %d not discs; corners:", L.traces.size(), lost, L.regions.size(), notDisc);
        for (auto& [c, n] : cornerCounts) std::printf(" %dx%d", n, c);
        std::printf("\n");
        if (std::atoi(std::getenv("ANVIL_QDEBUG")) >= 2) {
            for (int v = 0; v < (int)L.F.p.size(); ++v) if (L.index[v]) std::printf("      pole %+d at (%.2f %.2f %.2f) mm\n", L.index[v], L.F.p[v].x * 1e3, L.F.p[v].y * 1e3, L.F.p[v].z * 1e3);
            for (const Trace& T : L.traces) { const V3 a = T.pts.front(), b = T.pts.back(); std::printf("      line (%.2f %.2f %.2f) -> (%.2f %.2f %.2f) %zu pts%s\n", a.x * 1e3, a.y * 1e3, a.z * 1e3, b.x * 1e3, b.y * 1e3, b.z * 1e3, T.pts.size(), T.endV >= 0 ? (L.index[T.endV] ? " at a pole" : " at a corner") : ""); }
            for (const auto& s : L.lostLog) std::printf("      lost: %s\n", s.c_str());
            for (size_t i = 0; i < L.regions.size(); ++i) {
                const auto& R = L.regions[i];
                if (L.good[i]) continue;
                V3 c{}; int n = 0; for (int t : R.tris) for (int w : L.M.t[t]) { c = c + L.M.p[w]; ++n; }
                c = c * (1.0 / std::max(1, n));
                std::printf("      region %zu: %zu tris, chi %d, %zu loops, %zu corners, middle (%.2f %.2f %.2f) mm\n", i, R.tris.size(), R.chi, R.loops.size(), R.corners.size(), c.x * 1e3, c.y * 1e3, c.z * 1e3);
            }
        }
    }
    if (stop()) return {};
    if (!settled) { report.why = "the counts didn't settle"; return {}; }
    L.edgePoints();
    for (size_t i = 0; i < L.regions.size(); ++i) {
        if (!L.good[i]) continue;
        const int before = L.unfilled;
        L.fill((int)i);
        if (L.dbg && L.unfilled > before) {
            std::printf("      region %zu unfilled, sides:", i);
            for (const auto& sd : L.sides[i]) { int c = 0; for (const auto& p : sd) c += L.ledges[p.e].n; std::printf(" %d", c); }
            const V3 c = L.M.p[L.regions[i].corners[0]];
            std::printf(", corner (%.2f %.2f %.2f) mm, check %d\n", c.x * 1e3, c.y * 1e3, c.z * 1e3, L.failWhy);
        }
    }
    L.finish();
    L.stats();
    report.chords = (int)L.traces.size();
    report.coarse = L.folded;
    report.irregular = bad + notDisc;
    report.ok = bad == 0 && notDisc == 0 && L.unfilled == 0 && report.openEdges == 0;
    if (!report.ok) {
        report.why = std::to_string(bad) + " patches without 3 to 8 corners, " + std::to_string(notDisc) + " not discs, " + std::to_string(L.unfilled) + " unfilled, " + std::to_string(report.openEdges) + " open edges";
    }
    GameMesh m = std::move(L.out);
    m.ok = !m.polys.empty();
    if (m.ok) { GameMesh u = m; if (unwrapLayoutMesh(build, u)) m = std::move(u); }
    return m;
}

} // namespace anvil
