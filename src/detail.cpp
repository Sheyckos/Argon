#include "detail.h"
#include <BRepBndLib.hxx>
#include <BRepExtrema_DistShapeShape.hxx>
#include <BRep_Builder.hxx>
#include <BRep_Tool.hxx>
#include <Bnd_Box.hxx>
#include <GeomAdaptor_Surface.hxx>
#include <Geom_Surface.hxx>
#include <ShapeAnalysis_Surface.hxx>
#include <Standard_Failure.hxx>
#include <TopExp.hxx>
#include <TopExp_Explorer.hxx>
#include <TopTools_IndexedDataMapOfShapeListOfShape.hxx>
#include <TopTools_IndexedMapOfShape.hxx>
#include <TopoDS_Compound.hxx>
#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <map>
#include <set>
#include <thread>

namespace anvil {

Part gameMeshPart(const Build& whole) {
    Part p = whole.resolved; // solved sketches stay where the whole part has them, even those on a face that goes
    p.keepBefore.clear();
    p.keepMade.clear();
    p.forGameMesh = true;
    p.heldMoves = whole.componentMoves;
    p.heldMeasured = whole.measured;
    p.heldMiddles.clear();
    for (const auto& [id, shown] : whole.patterns) p.heldMiddles[id] = {shown.center[0], shown.center[1], shown.center[2]};
    std::set<std::string> gone;
    for (Feature& f : p.features) {
        if (f.bakeOnly) f.suppressed = true;
        if (f.suppressed) { gone.insert(f.id); continue; }
        const bool byFace = !f.patternFaces.empty();
        std::erase_if(f.patternFaces, [&](const std::string& root) { return gone.count(root.substr(0, root.find('/'))) > 0; });
        if (!f.patternBodies.empty()) {
            // Bodies are found by a face on them. When that face goes but its body stays, another of its faces does; a
            // body with no other goes from the list, and the feature with its last one.
            auto goes = [&](const std::string& root) { return gone.count(root.substr(0, root.find('/'))) > 0; };
            std::vector<std::string> left;
            for (const std::string& root : f.patternBodies) {
                std::string other = goes(root) ? "" : root;
                for (TopExp_Explorer e(whole.shape, TopAbs_SOLID); e.More() && other.empty(); e.Next()) {
                    TopTools_IndexedMapOfShape on;
                    TopExp::MapShapes(e.Current(), TopAbs_FACE, on);
                    bool here = false;
                    for (const FaceRec& r : whole.faces) here = here || (r.root == root && on.Contains(r.face));
                    if (!here) continue;
                    for (const FaceRec& r : whole.faces) if (on.Contains(r.face) && !goes(r.root) && !blendRoot(whole.resolved, r.root)) { other = r.root; break; }
                    break;
                }
                if (!other.empty() && std::find(left.begin(), left.end(), other) == left.end()) left.push_back(other);
            }
            if (left.empty() && f.patternFaces.empty()) { f.suppressed = true; gone.insert(f.id); }
            else f.patternBodies = left;
            continue;
        }
        if (!isRepeatKind(f.kind) || (f.patternTargets.empty() && !byFace)) continue;
        // A pattern whose targets all go goes with them: an empty list would mean the whole part.
        std::vector<std::string> left;
        for (const std::string& t : f.patternTargets) if (!gone.count(t)) left.push_back(t);
        if (left.empty() && f.patternFaces.empty()) { f.suppressed = true; gone.insert(f.id); }
        else f.patternTargets = left;
    }
    return p;
}

std::vector<Issue> leftOutWithThem(const Build& whole, const Build& game) {
    auto makers = [](const Build& b) {
        std::set<std::string> ids;
        for (const FaceRec& r : b.faces) ids.insert(r.root.substr(0, r.root.find('/')));
        return ids;
    };
    const std::set<std::string> all = makers(whole), kept = makers(game);
    std::vector<Issue> out;
    for (const Feature& f : game.resolved.features) {
        if (f.suppressed || f.kind == Kind::Fillet || f.kind == Kind::Chamfer || isRepeatKind(f.kind) || f.kind == Kind::MoveCopy || !all.count(f.id) || kept.count(f.id)) continue; // a blend or copy of it obviously goes too
        out.push_back({Issue::Warn, f.id + ": it's built on what's left out of the game mesh, so it's left out with it, and baked."});
    }
    return out;
}

namespace {
struct V3 {
    double x = 0, y = 0, z = 0;
    V3() = default;
    V3(double a, double b, double c) : x(a), y(b), z(c) {}
    explicit V3(const float* p) : x(p[0]), y(p[1]), z(p[2]) {}
    double operator[](int k) const { return k == 0 ? x : k == 1 ? y : z; }
};
V3 operator+(const V3& a, const V3& b) { return {a.x + b.x, a.y + b.y, a.z + b.z}; }
V3 operator-(const V3& a, const V3& b) { return {a.x - b.x, a.y - b.y, a.z - b.z}; }
V3 operator*(const V3& a, double s) { return {a.x * s, a.y * s, a.z * s}; }
double dot(const V3& a, const V3& b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
V3 cross(const V3& a, const V3& b) { return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x}; }
double length(const V3& a) { return std::sqrt(dot(a, a)); }
V3 unit(const V3& a) { const double l = length(a); return l > 1e-30 ? a * (1 / l) : V3(0, 0, 1); }

const double kTouch = 2e-6; // meters: closer than this, two surfaces are one

struct Tri {
    V3 a, e1, e2, n[3], g; // g: the flat normal, the way its corners' point
    int face = -1;         // Build::faces, or -1 for a triangle of the game mesh
    double su[3] = {}, sv[3] = {}; // an edge blend's: its corners on the face's own surface
};
struct Hit { double t, facing, u, v; int tri; };

// Boxes halved at the middle triangle along their longest side, for every crossing of a line and for the nearest point.
struct Tree {
    struct Node { double lo[3], hi[3]; int first = 0, count = 0, right = 0; };
    std::vector<Tri> tris;
    std::vector<Node> nodes;

    void add(const V3 p[3], const V3 n[3], int face) {
        Tri t;
        t.a = p[0]; t.e1 = p[1] - p[0]; t.e2 = p[2] - p[0];
        t.g = cross(t.e1, t.e2);
        if (length(t.g) < 1e-20) return;
        t.g = unit(t.g);
        if (dot(t.g, n[0] + n[1] + n[2]) < 0) t.g = t.g * -1;
        for (int k = 0; k < 3; ++k) t.n[k] = n[k];
        t.face = face;
        tris.push_back(t);
    }
    void build() {
        nodes.clear();
        if (!tris.empty()) split(0, (int)tris.size());
    }
    int split(int first, int count) {
        const int at = (int)nodes.size();
        nodes.push_back({});
        Node n;
        for (int k = 0; k < 3; ++k) { n.lo[k] = 1e300; n.hi[k] = -1e300; }
        double cl[3] = {1e300, 1e300, 1e300}, ch[3] = {-1e300, -1e300, -1e300};
        for (int i = first; i < first + count; ++i) {
            const Tri& t = tris[i];
            const V3 p[3] = {t.a, t.a + t.e1, t.a + t.e2};
            for (int k = 0; k < 3; ++k) {
                for (const V3& q : p) { n.lo[k] = std::min(n.lo[k], q[k]); n.hi[k] = std::max(n.hi[k], q[k]); }
                const double c = p[0][k] + p[1][k] + p[2][k];
                cl[k] = std::min(cl[k], c); ch[k] = std::max(ch[k], c);
            }
        }
        for (int k = 0; k < 3; ++k) { n.lo[k] -= 1e-9; n.hi[k] += 1e-9; }
        n.first = first; n.count = count;
        if (count > 4) {
            int axis = 0;
            for (int k = 1; k < 3; ++k) if (ch[k] - cl[k] > ch[axis] - cl[axis]) axis = k;
            const int half = count / 2;
            auto middle = [axis](const Tri& t) { return 3 * t.a[axis] + t.e1[axis] + t.e2[axis]; };
            std::nth_element(tris.begin() + first, tris.begin() + first + half, tris.begin() + first + count, [&](const Tri& a, const Tri& b) { return middle(a) < middle(b); });
            n.count = 0;
            split(first, half); // the left one always comes right after its parent
            n.right = split(first + half, count - half);
        }
        nodes[at] = n;
        return at;
    }
    // Every triangle the whole line p + t d crosses, d a unit vector.
    void line(const V3& p, const V3& d, std::vector<Hit>& out) const {
        if (nodes.empty()) return;
        int stack[64], top = 0;
        stack[top++] = 0;
        while (top) {
            const int at = stack[--top];
            const Node& n = nodes[at];
            double t0 = -1e300, t1 = 1e300;
            bool in = true;
            for (int k = 0; k < 3 && in; ++k) {
                if (std::abs(d[k]) < 1e-14) { in = p[k] >= n.lo[k] && p[k] <= n.hi[k]; continue; }
                double a = (n.lo[k] - p[k]) / d[k], b = (n.hi[k] - p[k]) / d[k];
                if (a > b) std::swap(a, b);
                t0 = std::max(t0, a); t1 = std::min(t1, b);
                in = t0 <= t1;
            }
            if (!in) continue;
            if (!n.count) { stack[top++] = at + 1; stack[top++] = n.right; continue; }
            for (int i = n.first; i < n.first + n.count; ++i) {
                const Tri& t = tris[i];
                const V3 h = cross(d, t.e2);
                const double det = dot(t.e1, h);
                if (std::abs(det) < 1e-24) continue;
                const V3 s = p - t.a;
                const double u = dot(s, h) / det;
                if (u < -1e-7 || u > 1 + 1e-7) continue;
                const V3 q = cross(s, t.e1);
                const double v = dot(d, q) / det;
                if (v < -1e-7 || u + v > 1 + 1e-7) continue;
                out.push_back({dot(t.e2, q) / det, dot(t.g, d), u, v, i});
            }
        }
    }
    // The nearest point to p: its triangle, or -1, with the place on it in u and v.
    int nearest(const V3& p, double& u, double& v) const {
        int best = -1;
        double bestD = 1e300;
        if (nodes.empty()) return best;
        auto away = [&](const Node& n) { double s = 0; for (int k = 0; k < 3; ++k) { const double g = std::max({n.lo[k] - p[k], 0.0, p[k] - n.hi[k]}); s += g * g; } return s; };
        std::pair<int, double> stack[64];
        int top = 0;
        stack[top++] = {0, away(nodes[0])};
        while (top) {
            const auto [at, d] = stack[--top];
            if (d >= bestD) continue;
            const Node& n = nodes[at];
            if (!n.count) {
                std::pair<int, double> l{at + 1, away(nodes[at + 1])}, r{n.right, away(nodes[n.right])};
                if (l.second < r.second) std::swap(l, r);
                stack[top++] = l; stack[top++] = r; // the nearer on top
                continue;
            }
            for (int i = n.first; i < n.first + n.count; ++i) {
                double pu, pv;
                onTriangle(tris[i], p, pu, pv);
                const V3 q = tris[i].a + tris[i].e1 * pu + tris[i].e2 * pv - p;
                const double dd = dot(q, q);
                if (dd < bestD) { bestD = dd; best = i; u = pu; v = pv; }
            }
        }
        return best;
    }
    static void onTriangle(const Tri& t, const V3& p, double& u, double& v) {
        const V3 s = p - t.a;
        const double a = dot(t.e1, t.e1), b = dot(t.e1, t.e2), c = dot(t.e2, t.e2), d1 = dot(s, t.e1), d2 = dot(s, t.e2), det = a * c - b * b;
        u = (c * d1 - b * d2) / det; v = (a * d2 - b * d1) / det;
        if (u >= 0 && v >= 0 && u + v <= 1) return;
        double best = 1e300;
        auto edge = [&](double u0, double v0, double du, double dv) {
            const V3 o = t.e1 * u0 + t.e2 * v0, e = t.e1 * du + t.e2 * dv;
            const double k = std::clamp(dot(s - o, e) / dot(e, e), 0.0, 1.0);
            const V3 q = o + e * k - s;
            if (dot(q, q) < best) { best = dot(q, q); u = u0 + du * k; v = v0 + dv * k; }
        };
        edge(0, 0, 1, 0); edge(0, 0, 0, 1); edge(1, 0, -1, 1);
    }
    V3 point(int i, double u, double v) const { return tris[i].a + tris[i].e1 * u + tris[i].e2 * v; }
    V3 normal(int i, double u, double v) const { const Tri& t = tris[i]; return unit(t.n[0] * (1 - u - v) + t.n[1] * u + t.n[2] * v); }
};

// A face's surface without its outline, so it goes on where a left-out fillet or groove took the face away.
struct Sheet {
    Handle(Geom_Surface) s;
    double u0, u1, v0, v1;
    bool round = false; // turned round an axis, u the angle
    V3 foot, axis;
    // The point of it nearest to p, from a near guess in u and v. False when it isn't found.
    bool nearest(const V3& p, double& u, double& v, V3& q, V3& n) const {
        for (int step = 0; step < 20; ++step) {
            gp_Pnt at; gp_Vec gu, gv;
            s->D1(u, v, at, gu, gv);
            const V3 a(gu.X(), gu.Y(), gu.Z()), b(gv.X(), gv.Y(), gv.Z());
            q = V3(at.X(), at.Y(), at.Z());
            const V3 r = p - q;
            const double e = dot(a, a), f = dot(a, b), g = dot(b, b), det = e * g - f * f;
            if (det <= 1e-12 * e * g || det <= 0) return false; // a pole
            n = unit(cross(a, b));
            double du = (g * dot(a, r) - f * dot(b, r)) / det, dv = (e * dot(b, r) - f * dot(a, r)) / det;
            if (!s->IsUPeriodic()) du = std::clamp(u + du, u0, u1) - u;
            if (!s->IsVPeriodic()) dv = std::clamp(v + dv, v0, v1) - v;
            if (length(a * du + b * dv) < 1e-9) return true;
            u += du; v += dv;
        }
        return false;
    }
};
// A game mesh triangle on its true surface: the corners' places there, and its borders with other faces.
// `turned`: on a round surface, each corner turned back to u = 0.
struct Facet { int sheet = -1; V3 turned[3]; double u[3] = {}, v[3] = {}; int border[3] = {-1, -1, -1}; bool back[3] = {}; };
// How far one side of a game mesh's border edge is from the curve it stands for, at even steps along it.
const int kBorderSteps = 32;
using Border = std::array<V3, kBorderSteps + 1>;
} // namespace

struct DetailBake::Data {
    enum : char { Kept, Detail, EdgeBlend }; // EdgeBlend: a left-out fillet or chamfer between faces the game mesh has
    std::vector<char> kind;            // per whole.faces
    std::vector<int> piece;            // the connected left-out shape a Detail face is in, else -1
    std::vector<int> rootOf;           // per whole.faces, an index into roots
    std::vector<int> gameRoot;         // per game mesh face: its index in roots, or -1 when the whole part has no such face
    std::map<std::string, int> roots;
    std::vector<std::set<int>> hosts;  // per piece: the kept faces it stands on, by root index
    Tree all, part, left, blends;      // the whole part with the game mesh; the whole part alone; its Detail faces; its edge blends
    double pxPerMeter = 1024;
    int atlas = 1024;
    bool any = false;
    std::vector<Sheet> sheets;
    std::vector<int> sheetOf;          // per whole.faces, for the kept faces and the edge blends, else -1
    std::vector<Facet> facets;         // per game mesh triangle
    std::vector<Border> borders;

    void trueSurface(const Build& whole, const GameMesh& game);
    // Where on a facet weights w are, before it goes onto the surface, and the surface's u and v near there. On a round one
    // that's on the corners' rings, turned to the angle between them: straight up from the flat triangle, a point of a
    // crowned tread also slides along the axis, and a rib's straight line wove in and out at every facet.
    static V3 turn(const Sheet& s, const V3& p, double angle) {
        const V3 r = p - s.foot, along = s.axis * dot(r, s.axis), out = r - along;
        return s.foot + along + out * std::cos(angle) + cross(s.axis, out) * std::sin(angle);
    }
    V3 onFacet(const Facet& f, const double w[3], const V3& flat, double& u, double& v) const {
        u = f.u[0] * w[0] + f.u[1] * w[1] + f.u[2] * w[2]; v = f.v[0] * w[0] + f.v[1] * w[1] + f.v[2] * w[2];
        return sheets[f.sheet].round ? turn(sheets[f.sheet], f.turned[0] * w[0] + f.turned[1] * w[1] + f.turned[2] * w[2], u) : flat;
    }
    // A texel moved from its flat triangle onto the true surface. A coarse mesh's facets are millimeters under it, and from
    // there a left-out fillet's nearest side was the wrong one. Faces meet on their true edge, so nothing opens there.
    bool place(const BakeTexel& b, V3& p, V3& n) const {
        if (b.tri < 0 || b.tri >= (int)facets.size() || facets[b.tri].sheet < 0) return false;
        const Facet& f = facets[b.tri];
        const double w[3] = {1.0 - b.w[0] - b.w[1], b.w[0], b.w[1]};
        double u, v;
        V3 x = onFacet(f, w, p, u, v);
        for (int k = 0; k < 3; ++k) {
            const int j = (k + 1) % 3;
            const double both = w[k] + w[j];
            if (f.border[k] < 0 || both <= 1e-9) continue;
            double s = std::clamp(w[j] / both, 0.0, 1.0);
            if (f.back[k]) s = 1 - s;
            const int at = std::min(int(s * kBorderSteps), kBorderSteps - 1);
            const double part = s * kBorderSteps - at;
            const Border& e = borders[f.border[k]];
            x = x + (e[at] * (1 - part) + e[at + 1] * part) * (both * both); // all of it on the edge, none on the other two
        }
        V3 q, m;
        if (!sheets[f.sheet].nearest(x, u, v, q, m) || length(q - p) > std::max((double)b.reach, kTouch)) return false;
        p = q;
        n = dot(m, n) < 0 ? m * -1 : m;
        return true;
    }
};

void DetailBake::Data::trueSurface(const Build& whole, const GameMesh& game) {
    std::vector<std::vector<int>> ofRoot(roots.size());
    std::vector<Handle(ShapeAnalysis_Surface)> finder;
    for (size_t i = 0; i < whole.faces.size(); ++i) {
        Sheet s;
        s.s = BRep_Tool::Surface(whole.faces[i].face);
        sheetOf.push_back(-1);
        if (s.s.IsNull() || kind[i] == Detail) continue;
        s.s->Bounds(s.u0, s.u1, s.v0, s.v1);
        const GeomAdaptor_Surface kindOf(s.s);
        gp_Ax1 axis;
        bool direct = true; // u turns against the axis on a left-handed one
        s.round = true;
        switch (kindOf.GetType()) {
        case GeomAbs_Cylinder: axis = kindOf.Cylinder().Axis(); direct = kindOf.Cylinder().Direct(); break;
        case GeomAbs_Cone: axis = kindOf.Cone().Axis(); direct = kindOf.Cone().Direct(); break;
        case GeomAbs_Sphere: axis = kindOf.Sphere().Position().Axis(); direct = kindOf.Sphere().Direct(); break;
        case GeomAbs_Torus: axis = kindOf.Torus().Axis(); direct = kindOf.Torus().Direct(); break;
        case GeomAbs_SurfaceOfRevolution: axis = kindOf.AxeOfRevolution(); break;
        default: s.round = false;
        }
        s.foot = V3(axis.Location().X(), axis.Location().Y(), axis.Location().Z());
        s.axis = V3(axis.Direction().X(), axis.Direction().Y(), axis.Direction().Z()) * (direct ? 1 : -1);
        sheetOf[i] = (int)sheets.size();
        if (kind[i] == Kept) ofRoot[rootOf[i]].push_back((int)sheets.size());
        sheets.push_back(s);
        finder.push_back(new ShapeAnalysis_Surface(s.s));
    }
    struct Place { double u, v, gap; bool pole; };
    std::map<std::pair<int, uint32_t>, Place> places;
    auto placeOf = [&](int sheet, uint32_t vert) {
        auto [it, fresh] = places.emplace(std::make_pair(sheet, vert), Place{});
        if (!fresh) return it->second;
        const double* p = game.verts[vert].p;
        const gp_Pnt2d at = finder[sheet]->ValueOfUV(gp_Pnt(p[0], p[1], p[2]), 1e-9);
        gp_Pnt q; gp_Vec a, b;
        sheets[sheet].s->D1(at.X(), at.Y(), q, a, b);
        return it->second = {at.X(), at.Y(), q.Distance(gp_Pnt(p[0], p[1], p[2])), a.Magnitude() < 1e-7};
    };
    for (Tri& b : blends.tris) {
        if (sheetOf[b.face] < 0) continue;
        const Sheet& s = sheets[sheetOf[b.face]];
        const V3 corner[3] = {b.a, b.a + b.e1, b.a + b.e2};
        for (int k = 0; k < 3; ++k) {
            const gp_Pnt2d at = finder[sheetOf[b.face]]->ValueOfUV(gp_Pnt(corner[k].x, corner[k].y, corner[k].z), 1e-9);
            b.su[k] = at.X(); b.sv[k] = at.Y();
            if (s.s->IsUPeriodic()) b.su[k] -= s.s->UPeriod() * std::round((b.su[k] - b.su[0]) / s.s->UPeriod());
            if (s.s->IsVPeriodic()) b.sv[k] -= s.s->VPeriod() * std::round((b.sv[k] - b.sv[0]) / s.s->VPeriod());
        }
    }
    facets.assign(game.idx.size() / 3, {});
    for (size_t t = 0; t < facets.size(); ++t) {
        Facet& f = facets[t];
        const int face = t < game.triFace.size() ? game.triFace[t] : -1, root = face >= 0 && face < (int)gameRoot.size() ? gameRoot[face] : -1;
        if (root < 0) continue;
        double best = 1e300; // a split face's pieces can have surfaces of their own
        for (int s : ofRoot[root]) {
            double gap = 0;
            for (int k = 0; k < 3; ++k) gap += placeOf(s, game.idx[t * 3 + k]).gap;
            if (gap < best - 1e-9) { best = gap; f.sheet = s; }
        }
        if (f.sheet < 0) continue;
        const Handle(Geom_Surface)& s = sheets[f.sheet].s;
        bool pole[3];
        for (int k = 0; k < 3; ++k) { const Place q = placeOf(f.sheet, game.idx[t * 3 + k]); f.u[k] = q.u; f.v[k] = q.v; pole[k] = q.pole; }
        const int from = !pole[0] ? 0 : !pole[1] ? 1 : 2;
        for (int k = 0; k < 3; ++k) { // the short way round from one corner
            if (s->IsUPeriodic()) f.u[k] -= s->UPeriod() * std::round((f.u[k] - f.u[from]) / s->UPeriod());
            if (s->IsVPeriodic()) f.v[k] -= s->VPeriod() * std::round((f.v[k] - f.v[from]) / s->VPeriod());
        }
        for (int k = 0; k < 3; ++k) if (pole[k]) f.u[k] = (f.u[(k + 1) % 3] + f.u[(k + 2) % 3]) / 2; // every u is the same point there
        if (sheets[f.sheet].round) for (int k = 0; k < 3; ++k) { const double* p = game.verts[game.idx[t * 3 + k]].p; f.turned[k] = turn(sheets[f.sheet], V3(p[0], p[1], p[2]), -f.u[k]); }
    }
    using Key = std::array<long long, 3>;
    auto keyOf = [&](uint32_t v) { const double* p = game.verts[v].p; return Key{std::llround(p[0] * 1e7), std::llround(p[1] * 1e7), std::llround(p[2] * 1e7)}; };
    std::map<std::pair<Key, Key>, std::vector<int>> edges; // its triangles' corners, where they start along it
    for (int c = 0; c < (int)facets.size() * 3; ++c) {
        const Key a = keyOf(game.idx[c]), b = keyOf(game.idx[c - c % 3 + (c + 1) % 3]);
        if (a != b) edges[{std::min(a, b), std::max(a, b)}].push_back(c);
    }
    for (const auto& [key, at] : edges) {
        if (at.size() != 2) continue;
        Facet* side[2] = {&facets[at[0] / 3], &facets[at[1] / 3]};
        if (side[0]->sheet < 0 || side[1]->sheet < 0 || side[0]->sheet == side[1]->sheet) continue;
        bool back[2];
        for (int i = 0; i < 2; ++i) back[i] = keyOf(game.idx[at[i]]) != key.first;
        const int c0 = at[0], c1 = c0 - c0 % 3 + (c0 + 1) % 3;
        const double *pa = game.verts[game.idx[back[0] ? c1 : c0]].p, *pb = game.verts[game.idx[back[0] ? c0 : c1]].p;
        const V3 A(pa[0], pa[1], pa[2]), B(pb[0], pb[1], pb[2]);
        Border e[2]; // for each side, from its own onFacet
        bool ok = true;
        double most = 0;
        for (int i = 1; i < kBorderSteps && ok; ++i) {
            const double s = double(i) / kBorderSteps;
            const V3 start = A * (1 - s) + B * s;
            V3 x = start;
            double u[2], v[2];
            V3 from[2];
            for (int m = 0; m < 2; ++m) {
                const int k = at[m] % 3, j = (k + 1) % 3;
                double w[3] = {0, 0, 0};
                w[j] = back[m] ? 1 - s : s;
                w[k] = 1 - w[j];
                from[m] = onFacet(*side[m], w, start, u[m], v[m]);
            }
            ok = false;
            for (int step = 0; step < 30 && !ok; ++step) { // onto both surfaces at once
                V3 q[2], n[2];
                if (!sheets[side[0]->sheet].nearest(x, u[0], v[0], q[0], n[0]) || !sheets[side[1]->sheet].nearest(x, u[1], v[1], q[1], n[1])) break;
                const double a = dot(q[0] - x, n[0]), b = dot(q[1] - x, n[1]), c = dot(n[0], n[1]), det = 1 - c * c;
                if (std::max(length(q[0] - x), length(q[1] - x)) < 1e-8) { ok = true; break; }
                // Faces that run on smoothly have one normal there: halfway between the two.
                x = det > 1e-6 ? x + n[0] * ((a - c * b) / det) + n[1] * ((b - c * a) / det) : x + ((q[0] - x) + (q[1] - x)) * 0.5;
            }
            for (int m = 0; m < 2; ++m) { e[m][i] = x - from[m]; most = std::max(most, length(e[m][i])); }
        }
        if (!ok || most < 1e-8 || most > 0.5 * length(B - A)) continue; // a straight edge, or no such curve
        for (int i = 0; i < 2; ++i) {
            e[i][0] = e[i][kBorderSteps] = V3(0, 0, 0);
            side[i]->border[at[i] % 3] = (int)borders.size();
            side[i]->back[at[i] % 3] = back[i];
            borders.push_back(e[i]);
        }
    }
}

DetailBake::~DetailBake() = default;
bool DetailBake::any() const { return d->any; }

DetailBake::DetailBake(const Build& whole, const std::vector<CadTri>& cad, const GameMesh& game) : d(std::make_unique<Data>()) {
    const int n = (int)whole.faces.size();
    std::set<std::string> kept;
    for (const FaceStat& f : game.faces) kept.insert(f.root);
    d->kind.assign(n, Data::Kept);
    d->piece.assign(n, -1);
    d->rootOf.resize(n);
    for (int i = 0; i < n; ++i) {
        d->rootOf[i] = d->roots.emplace(whole.faces[i].root, (int)d->roots.size()).first->second;
        if (!kept.count(whole.faces[i].root)) { d->kind[i] = Data::Detail; d->any = true; }
    }
    for (const FaceStat& f : game.faces) {
        auto it = d->roots.find(f.root);
        d->gameRoot.push_back(it == d->roots.end() ? -1 : it->second);
    }
    d->pxPerMeter = game.pxPerMeter;
    d->atlas = std::max(1, game.atlas);
    if (!d->any) return;

    // Which faces meet along an edge.
    TopTools_IndexedMapOfShape index; // faces, 1 based
    std::vector<int> recOf(1, -1);
    for (int i = 0; i < n; ++i) if (index.Add(whole.faces[i].face) == (int)recOf.size()) recOf.push_back(i);
    std::vector<std::set<int>> next(n);
    TopTools_IndexedDataMapOfShapeListOfShape around;
    TopExp::MapShapesAndAncestors(whole.shape, TopAbs_EDGE, TopAbs_FACE, around);
    for (int e = 1; e <= around.Extent(); ++e) {
        std::vector<int> at;
        for (TopTools_ListOfShape::Iterator it(around(e)); it.More(); it.Next())
            if (const int k = index.FindIndex(it.Value())) at.push_back(recOf[k]);
        for (int a : at) for (int b : at) if (a != b) next[a].insert(b);
    }

    // Blends on edges the game mesh keeps sharp: between two faces it has, and the corner patches those run into.
    std::vector<char> blend(n, 0);
    for (int i = 0; i < n; ++i) blend[i] = d->kind[i] == Data::Detail && blendRoot(whole.resolved, whole.faces[i].root);
    std::vector<int> todo;
    for (int i = 0; i < n; ++i) {
        if (!blend[i]) continue;
        std::set<int> sides;
        for (int k : next[i]) if (d->kind[k] == Data::Kept) sides.insert(d->rootOf[k]);
        if (sides.size() >= 2) todo.push_back(i);
    }
    for (int i : todo) d->kind[i] = Data::EdgeBlend;
    while (!todo.empty()) {
        const int i = todo.back();
        todo.pop_back();
        for (int k : next[i]) {
            if (!blend[k] || d->kind[k] != Data::Detail) continue;
            bool onDetail = false;
            for (int m : next[k]) onDetail = onDetail || (d->kind[m] == Data::Detail && !blend[m]);
            if (!onDetail) { d->kind[k] = Data::EdgeBlend; todo.push_back(k); }
        }
    }

    // The other left-out faces, in connected pieces, and the kept faces each piece stands on.
    std::vector<std::vector<int>> pieces;
    for (int i = 0; i < n; ++i) {
        if (d->kind[i] != Data::Detail || d->piece[i] >= 0) continue;
        const int id = (int)pieces.size();
        pieces.push_back({});
        d->hosts.push_back({});
        std::vector<int> grow{i};
        d->piece[i] = id;
        while (!grow.empty()) {
            const int f = grow.back();
            grow.pop_back();
            pieces[id].push_back(f);
            for (int k : next[f]) {
                if (d->kind[k] == Data::Kept) d->hosts[id].insert(d->rootOf[k]);
                else if (d->kind[k] == Data::EdgeBlend) { for (int m : next[k]) if (d->kind[m] == Data::Kept) d->hosts[id].insert(d->rootOf[m]); }
                else if (d->piece[k] < 0) { d->piece[k] = id; grow.push_back(k); }
            }
        }
    }
    // A separate body shares no edge with what it stands on: the kept faces it touches, else those of a left-out piece
    // it touches (a nut on its washer), else the nearest one.
    std::vector<int> loose;
    for (size_t p = 0; p < pieces.size(); ++p) if (d->hosts[p].empty()) loose.push_back((int)p);
    if (!loose.empty()) {
        std::vector<Bnd_Box> box(n), pieceBox(pieces.size());
        for (int i = 0; i < n; ++i) BRepBndLib::Add(whole.faces[i].face, box[i]);
        std::vector<TopoDS_Compound> shape(pieces.size());
        for (size_t p = 0; p < pieces.size(); ++p) {
            BRep_Builder b;
            b.MakeCompound(shape[p]);
            for (int f : pieces[p]) { b.Add(shape[p], whole.faces[f].face); pieceBox[p].Add(box[f]); }
        }
        auto apart = [](const TopoDS_Shape& a, const TopoDS_Shape& b) {
            try { BRepExtrema_DistShapeShape x(a, b); if (x.IsDone() && x.NbSolution() > 0) return x.Value(); } catch (const Standard_Failure&) {}
            return 1e300;
        };
        for (int p : loose) {
            std::vector<std::pair<double, int>> near; // by their boxes, which are never farther than the shapes
            for (int i = 0; i < n; ++i) if (d->kind[i] == Data::Kept && !box[i].IsVoid()) near.push_back({box[i].Distance(pieceBox[p]), i});
            std::sort(near.begin(), near.end());
            for (const auto& [least, i] : near) {
                if (least > 1e-5) break;
                if (apart(shape[p], whole.faces[i].face) <= 1e-5) d->hosts[p].insert(d->rootOf[i]);
            }
        }
        for (bool more = true; more;) {
            more = false;
            for (int p : loose) {
                if (!d->hosts[p].empty()) continue;
                for (size_t q = 0; q < pieces.size(); ++q) {
                    if ((int)q == p || d->hosts[q].empty() || pieceBox[p].Distance(pieceBox[q]) > 1e-5 || apart(shape[p], shape[q]) > 1e-5) continue;
                    d->hosts[p].insert(d->hosts[q].begin(), d->hosts[q].end());
                    more = true;
                }
            }
        }
        for (int p : loose) {
            if (!d->hosts[p].empty()) continue;
            std::vector<std::pair<double, int>> near;
            for (int i = 0; i < n; ++i) if (d->kind[i] == Data::Kept && !box[i].IsVoid()) near.push_back({box[i].Distance(pieceBox[p]), i});
            std::sort(near.begin(), near.end());
            double best = 1e300;
            std::vector<std::pair<double, int>> found;
            for (const auto& [least, i] : near) {
                if (least > best + 1e-5) break;
                found.push_back({apart(shape[p], whole.faces[i].face), i});
                best = std::min(best, found.back().first);
            }
            for (const auto& [far, i] : found) if (far <= best + 1e-5) d->hosts[p].insert(d->rootOf[i]);
        }
    }

    for (const CadTri& t : cad) {
        if (t.face < 0 || t.face >= n) continue;
        const V3 p[3] = {V3(t.p[0]), V3(t.p[1]), V3(t.p[2])}, m[3] = {V3(t.n[0]), V3(t.n[1]), V3(t.n[2])};
        d->all.add(p, m, t.face);
        d->part.add(p, m, t.face);
        if (d->kind[t.face] == Data::EdgeBlend) d->blends.add(p, m, t.face);
        else if (d->kind[t.face] == Data::Detail) d->left.add(p, m, t.face);
    }
    for (size_t t = 0; t + 2 < game.idx.size(); t += 3) {
        V3 p[3], m[3];
        for (int k = 0; k < 3; ++k) {
            const Vert& v = game.verts[game.idx[t + k]];
            p[k] = V3(v.p[0], v.p[1], v.p[2]); m[k] = V3(v.n[0], v.n[1], v.n[2]);
        }
        d->all.add(p, m, -1);
    }
    d->trueSurface(whole, game);
    d->all.build();
    d->part.build();
    d->left.build();
    d->blends.build();
}

std::vector<DetailTexel> DetailBake::land(const std::vector<BakeTexel>& texels, int size, const std::function<int(int)>& materialOf) const {
    std::vector<DetailTexel> out(texels.size());
    std::vector<int> material(d->kind.size(), 0); // asked for once, here, as materialOf may not be safe on many threads
    for (size_t f = 0; f < material.size(); ++f) if (d->kind[f] != Data::Kept) material[f] = materialOf((int)f);
    const double pxMeters = double(d->atlas) / (size * d->pxPerMeter);
    auto inParallel = [](size_t count, const std::function<void(size_t, size_t)>& work) {
        const size_t chunk = 4096;
        std::atomic<size_t> at{0};
        auto run = [&] { for (size_t i; (i = at.fetch_add(chunk)) < count;) work(i, std::min(count, i + chunk)); };
        std::vector<std::thread> pool;
        for (unsigned k = 1; k < std::clamp(std::thread::hardware_concurrency(), 1u, 32u); ++k) pool.emplace_back(run);
        run();
        for (std::thread& t : pool) t.join();
    };
    std::vector<float> height(texels.size(), 0.0f); // how far along its normal each one moved
    inParallel(texels.size(), [&](size_t from, size_t to) {
        std::vector<Hit> hits;
        for (size_t i = from; i < to; ++i) {
            const BakeTexel& b = texels[i];
            DetailTexel& o = out[i];
            o.at = b;
            o.at.reach = 0;
            const V3 flat(b.p), gameN = unit(V3(b.n));
            V3 P = flat, N = gameN;
            d->place(b, P, N);
            const double moved = length(P - flat) + kTouch; // the game mesh's own facets are that close to it
            const int root = b.face >= 0 && b.face < (int)d->gameRoot.size() ? d->gameRoot[b.face] : -1;
            hits.clear();
            d->all.line(P, N, hits);
            std::sort(hits.begin(), hits.end(), [](const Hit& a, const Hit& c) { return a.t < c.t; });
            auto landAt = [&](const V3& q, const V3& nq, int f) {
                const double c = dot(gameN, nq);
                if (c < -0.999) return;
                // The tangent turned as the normal was, the shortest way.
                const V3 t(b.t), s = gameN + nq, turned = t - s * (dot(s, t) / (1 + c)) + nq * (2 * dot(gameN, t));
                for (int k = 0; k < 3; ++k) { o.at.p[k] = float(q[k]); o.at.n[k] = float(nq[k]); o.at.t[k] = float(turned[k]); }
                if (d->kind[f] != Data::Kept) { o.detail = true; o.at.material = material[f]; }
                height[i] = float(dot(q - P, N));
            };
            auto landOn = [&](const Tree& tree, int tri, double u, double v) { landAt(tree.point(tri, u, v), tree.normal(tri, u, v), tree.tris[tri].face); };
            // An edge blend's nearest point, on its true surface: on its triangles alone, whole bands of texels snap to
            // the edges between them, and the round shows as steps.
            auto landOnBlend = [&](int tri, double u, double v) {
                const Tri& b = d->blends.tris[tri];
                const int sheet = d->sheetOf[b.face];
                const V3 q = d->blends.point(tri, u, v), nq = d->blends.normal(tri, u, v);
                double su = b.su[0] * (1 - u - v) + b.su[1] * u + b.su[2] * v, sv = b.sv[0] * (1 - u - v) + b.sv[1] * u + b.sv[2] * v;
                V3 at, n;
                if (sheet >= 0 && d->sheets[sheet].nearest(P, su, sv, at, n) && length(at - q) <= std::max(length(b.e1), length(b.e2))) landAt(at, dot(n, nq) < 0 ? n * -1 : n, b.face);
                else landAt(q, nq, b.face);
            };
            // The texel's own surface in the whole part, if a feature hasn't taken it there, and how far the game mesh
            // lets the line go: up to a face of it looking back, and down through its solid.
            const Hit* own = nullptr;
            double up = 1e300, down = -1e300;
            for (const Hit& h : hits) {
                const int f = d->all.tris[h.tri].face;
                if (f < 0) {
                    if (h.facing < -1e-3) { if (h.t > moved) up = std::min(up, h.t); else if (h.t < -moved) down = std::max(down, h.t); }
                } else if (d->kind[f] == Data::Kept && h.facing >= 0.5 && std::abs(h.t) <= (d->rootOf[f] == root ? std::max((double)b.reach, kTouch) : kTouch)) {
                    if (!own || std::abs(h.t) < std::abs(own->t)) own = &h;
                }
            }
            // Out of the surface: the farthest left-out face looking the same way, on a piece standing on this face, or
            // one the texel is inside of (the line leaves it before entering it).
            const double base = own ? own->t : 0;
            auto onHere = [&](int piece) {
                if (root < 0 || d->hosts[piece].count(root)) return true;
                for (const Hit& h : hits) {
                    const int f = d->all.tris[h.tri].face;
                    if (h.t > base + kTouch && f >= 0 && d->piece[f] == piece) return h.facing > 0;
                }
                return false;
            };
            const Hit* land = nullptr;
            for (size_t k = hits.size(); k-- > 0 && !land;) {
                const Hit& h = hits[k];
                if (h.t < base - kTouch) break;
                const int f = d->all.tris[h.tri].face;
                if (h.t < up - kTouch && h.facing > 1e-3 && f >= 0 && d->piece[f] >= 0 && onHere(d->piece[f])) land = &h;
            }
            if (land) { landOn(d->all, land->tri, land->u, land->v); continue; }
            if (own) { landOn(d->all, own->tri, own->u, own->v); continue; }
            // The surface is gone here. Into it: the first left-out face looking out, within the solid the game mesh has.
            const Hit* in = nullptr;
            double blendT = 1e300;
            for (const Hit& h : hits) {
                const int f = d->all.tris[h.tri].face;
                if (f < 0 || h.t < down + kTouch || h.t > up - kTouch) continue;
                if (d->piece[f] >= 0 && h.facing > 1e-3 && h.t <= kTouch) in = &h; // sorted, so the last is the nearest
                if (d->kind[f] == Data::EdgeBlend) blendT = std::min(blendT, std::abs(h.t));
            }
            // A left-out blend is landed on by its nearest point instead: along the normals, both faces of the sharp
            // edge would show the whole round, each ending on the other's direction, a crease the wrong way. The nearest
            // points meet halfway, at the edge.
            double u, v;
            if (blendT < (in ? -in->t : 1e300)) {
                const int tri = d->blends.nearest(P, u, v);
                if (tri >= 0) landOnBlend(tri, u, v);
                continue;
            }
            if (in) { landOn(d->all, in->tri, in->u, in->v); continue; }
            // Nothing along the line. Beside a kept round hole the mesh's straight sides cover slivers the part leaves
            // open, and those stay as they are. Nearest to a left-out face, it's that feature's own opening right
            // through: closed in the game mesh, and flat.
            const int tri = d->part.nearest(P, u, v);
            if (tri < 0) continue;
            if (d->kind[d->part.tris[tri].face] == Data::EdgeBlend) { const int blend = d->blends.nearest(P, u, v); landOnBlend(blend, u, v); continue; }
            const double away = length(d->part.point(tri, u, v) - P); // at its rim, its own wall ties with the kept face it's cut in
            const int its = d->left.nearest(P, u, v);
            o.hole = its >= 0 && length(d->left.point(its, u, v) - P) <= away + kTouch;
        }
    });

    // A wall straight up from the surface covers no texel, so a square boss would leave nothing in the normal map. The
    // texels within two of such a step bend toward its lower side, as a small bevel would.
    std::vector<int> at(size_t(size) * size, -1);
    for (size_t i = 0; i < texels.size(); ++i) at[texels[i].pixel] = (int)i;
    inParallel(texels.size(), [&](size_t from, size_t to) {
        for (size_t i = from; i < to; ++i) {
            const int x = texels[i].pixel % size, y = texels[i].pixel / size;
            const V3 P(texels[i].p), N(texels[i].n), Q(out[i].at.p), NQ(out[i].at.n);
            double bx = 0, by = 0, nearest = 1e300;
            for (int dy = -2; dy <= 2; ++dy)
                for (int dx = -2; dx <= 2; ++dx) {
                    if ((!dx && !dy) || x + dx < 0 || y + dy < 0 || x + dx >= size || y + dy >= size) continue;
                    const int j = at[size_t(y + dy) * size + x + dx];
                    if (j < 0 || texels[j].face != texels[i].face || (!out[i].detail && !out[j].detail && !out[i].hole && !out[j].hole)) continue;
                    const double px = std::sqrt(double(dx * dx + dy * dy));
                    const V3 apart = V3(texels[j].p) - P;
                    if (length(apart) > 2 * px * pxMeters || dot(N, V3(texels[j].n)) < 0.5) continue; // another island beside this one
                    double lower; // 1: the neighbor is lower, -1: higher
                    if (out[i].hole || out[j].hole) {
                        if (out[i].hole == out[j].hole) continue;
                        lower = out[j].hole ? 1 : -1;
                    } else {
                        // A slope reaches the neighbor along one of the two surfaces; a step leaves both.
                        const V3 q = V3(out[j].at.p) - Q;
                        const double drop = height[i] - height[j];
                        if (std::min({std::abs(dot(q, NQ)), std::abs(dot(q, V3(out[j].at.n))), std::abs(drop)}) < 0.5 * pxMeters) continue;
                        lower = drop > 0 ? 1 : -1;
                    }
                    bx += lower * dx / (px * px * px);
                    by -= lower * dy / (px * px * px); // v goes up, rows go down
                    nearest = std::min(nearest, px);
                }
            const double l = std::hypot(bx, by);
            if (l < 1e-6) continue;
            const double tilt = std::clamp((3 - nearest) / 2, 0.0, 1.0) / l;
            out[i].bend[0] = float(bx * tilt);
            out[i].bend[1] = float(by * tilt);
        }
    });
    return out;
}

void normalOnGameMesh(const BakeTexel& game, const DetailTexel& landed, const float baked[3], float out[3]) {
    const BakeTexel& a = landed.at;
    const V3 n(a.n), t(a.t), b = cross(n, t) * a.sign;
    const V3 w = t * baked[0] + b * baked[1] + n * baked[2];
    const V3 N(game.n), T(game.t), B = cross(N, T) * game.sign;
    V3 r(dot(w, T), dot(w, B), dot(w, N));
    r.x += landed.bend[0];
    r.y += landed.bend[1];
    r.z = std::max(r.z, 0.02); // a normal map can't look into the surface
    r = unit(r);
    for (int k = 0; k < 3; ++k) out[k] = float(r[k]);
}

} // namespace anvil
