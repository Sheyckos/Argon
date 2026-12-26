// See layout.h and Docs/QuadPlan.md. Every face is a 2D domain: a plane as it is, a cylinder or cone unrolled, other
// surfaces by their own coordinates scaled to lengths. The kernel's edges are atoms, shared exactly by the faces on
// both sides, so a node one face's layout puts on an edge appears in the other face too. A flat face also takes the
// outlines of the levels above and below it where they join two of its corners (an imprint: a hub's outline carried
// across a leg's bottom), which cut it. Each piece of face is laid out as coarse quads by a pattern; passes repeat until
// no pattern adds a node. Each chord (a row of opposite patch sides) takes the largest count any of its sides asks
// for: a curve its share of the feature's sides, anything straight one. Points inside patches are placed in the
// domain and mapped onto the surface, so they lie on it exactly.
#include "layout.h"
#include <BRepAdaptor_Curve.hxx>
#include <BRepAdaptor_Surface.hxx>
#include <BRepBuilderAPI_MakeVertex.hxx>
#include <BRepClass3d_SolidClassifier.hxx>
#include <BRepExtrema_DistShapeShape.hxx>
#include <BRepGProp.hxx>
#include <BRepTools.hxx>
#include <BRepTools_WireExplorer.hxx>
#include <BRep_Tool.hxx>
#include <GProp_GProps.hxx>
#include <Geom2d_Curve.hxx>
#include <TopExp.hxx>
#include <TopExp_Explorer.hxx>
#include <TopTools_IndexedDataMapOfShapeListOfShape.hxx>
#include <TopTools_IndexedMapOfShape.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Wire.hxx>
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <functional>
#include <map>
#include <memory>
#include <numeric>
#include <set>

namespace anvil {
namespace {

const double kPi = 3.14159265358979323846;

struct V2 { double x = 0, y = 0; };
V2 operator+(V2 a, V2 b) { return {a.x + b.x, a.y + b.y}; }
V2 operator-(V2 a, V2 b) { return {a.x - b.x, a.y - b.y}; }
V2 operator*(V2 a, double s) { return {a.x * s, a.y * s}; }
double dot(V2 a, V2 b) { return a.x * b.x + a.y * b.y; }
double cross(V2 a, V2 b) { return a.x * b.y - a.y * b.x; }
double len(V2 a) { return std::sqrt(dot(a, a)); }

struct V3 { double x = 0, y = 0, z = 0; };
V3 operator+(V3 a, V3 b) { return {a.x + b.x, a.y + b.y, a.z + b.z}; }
V3 operator-(V3 a, V3 b) { return {a.x - b.x, a.y - b.y, a.z - b.z}; }
V3 operator*(V3 a, double s) { return {a.x * s, a.y * s, a.z * s}; }
V3 cross3(V3 a, V3 b) { return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x}; }
double dot3(V3 a, V3 b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
double len3(V3 a) { return std::sqrt(dot3(a, a)); }
V3 unit(V3 a) { const double l = len3(a); return l > 0 ? a * (1 / l) : a; }
V3 v3(const gp_Pnt& p) { return {p.X(), p.Y(), p.Z()}; }

// A closed 2D polyline measured by arc length.
struct Poly2 {
    std::vector<V2> pts;
    std::vector<double> cum;
    double total = 0;
    V2 lo{1e300, 1e300}, hi{-1e300, -1e300};
    void finish() {
        cum.assign(pts.size(), 0);
        for (size_t i = 1; i < pts.size(); ++i) cum[i] = cum[i - 1] + len(pts[i] - pts[i - 1]);
        total = (pts.empty() ? 0 : cum.back() + len(pts.front() - pts.back()));
        lo = {1e300, 1e300}; hi = {-1e300, -1e300};
        for (V2 a : pts) { lo.x = std::min(lo.x, a.x); lo.y = std::min(lo.y, a.y); hi.x = std::max(hi.x, a.x); hi.y = std::max(hi.y, a.y); }
    }
    double wrap(double s) const { s = std::fmod(s, total); return s < 0 ? s + total : s; }
    V2 at(double s) const {
        s = wrap(s);
        size_t i = std::upper_bound(cum.begin(), cum.end(), s) - cum.begin();
        i = i == 0 ? 0 : i - 1;
        const V2 a = pts[i], b = pts[(i + 1) % pts.size()];
        const double seg = (i + 1 < pts.size() ? cum[i + 1] : total) - cum[i];
        return seg > 0 ? a + (b - a) * ((s - cum[i]) / seg) : a;
    }
    V2 tangent(double s) const {
        const double e = total * 1e-5;
        const V2 d = at(s + e) - at(s - e);
        const double l = len(d);
        return l > 0 ? d * (1 / l) : V2{1, 0};
    }
    double project(V2 p, double* dist = nullptr) const {
        double best = 1e300, bs = 0;
        for (size_t i = 0; i < pts.size(); ++i) {
            const V2 a = pts[i], b = pts[(i + 1) % pts.size()];
            const V2 ab = b - a;
            const double l2 = dot(ab, ab);
            const double t = l2 > 0 ? std::clamp(dot(p - a, ab) / l2, 0.0, 1.0) : 0;
            const double d = len(a + ab * t - p);
            if (d < best) { best = d; bs = cum[i] + std::sqrt(l2) * t; }
        }
        if (dist) *dist = best;
        return wrap(bs);
    }
    double dist(V2 p) const { double d; project(p, &d); return d; }
    bool ray(V2 c, V2 d, V2& hit) const {
        double best = 1e300;
        for (size_t i = 0; i < pts.size(); ++i) {
            const V2 a = pts[i], b = pts[(i + 1) % pts.size()];
            const V2 e = b - a;
            const double den = cross(d, e);
            if (std::abs(den) < 1e-300) continue;
            const double t = cross(a - c, e) / den, u = cross(a - c, d) / den;
            if (t > 1e-12 && u >= -1e-9 && u <= 1 + 1e-9 && t < best) best = t;
        }
        if (best == 1e300) return false;
        hit = c + d * best;
        return true;
    }
    bool inside(V2 p) const {
        bool in = false;
        for (size_t i = 0, j = pts.size() - 1; i < pts.size(); j = i++) {
            const V2 a = pts[i], b = pts[j];
            if ((a.y > p.y) != (b.y > p.y) && p.x < (b.x - a.x) * (p.y - a.y) / (b.y - a.y) + a.x) in = !in;
        }
        return in;
    }
};

// A face's surface and its 2D domain: (u * su, v * sv) in the surface's own coordinates.
struct Dom {
    TopoDS_Face face;
    std::shared_ptr<BRepAdaptor_Surface> s;
    double su = 1, sv = 1;
    bool reversed = false;
    std::string feature;
    // A part of a sphere is seen through a stereographic projection centred on it instead: a pole of the sphere's own
    // coordinates is then an ordinary point, and the projection keeps angles, so patterns see true shapes.
    bool stereo = false;
    V3 so, e1, e2, en; double sr = 1;
    V2 project(V3 p) const { const V3 q = (p - so) * (1 / sr); const double w = 1 + dot3(q, en); return {2 * sr * dot3(q, e1) / w, 2 * sr * dot3(q, e2) / w}; }
    // A cone with its tip is unrolled exactly into a flat sector round the tip: distance from the tip, and the angle
    // round the axis times sin(half angle). The tip is then one point.
    // Any face with a pole (a degenerate edge along one of its coordinates, swapped so it's v) is seen in polar form
    // round it: radius = distance from the pole in v times the surface's length per v there (radScale), angle = u times
    // angScale. Exact for a cone, close for any surface of revolution; points are mapped back through (u, v), so they
    // lie on the surface whatever.
    bool cone = false, swapUV = false;
    double vApex = 0, sinA = 1, phiMid = 0, vSign = 1, radScale = 1;
    gp_Pnt2d uvOf(V2 d) const {
        double ph = std::atan2(d.y, d.x);
        while (ph < phiMid - kPi) ph += 2 * kPi;
        while (ph > phiMid + kPi) ph -= 2 * kPi;
        const double u = ph / sinA, v = vApex + vSign * len(d) / radScale;
        return swapUV ? gp_Pnt2d(v, u) : gp_Pnt2d(u, v);
    }
    V2 toDom(const gp_Pnt2d& uv) const {
        if (stereo) return project(v3(s->Value(uv.X(), uv.Y())));
        if (cone) { const double U = swapUV ? uv.Y() : uv.X(), Vv = swapUV ? uv.X() : uv.Y(); const double r = std::abs(Vv - vApex) * radScale, ph = U * sinA; return {r * std::cos(ph), r * std::sin(ph)}; }
        return {uv.X() * su, uv.Y() * sv};
    }
    V3 map(V2 d) const {
        if (stereo) { const double X = d.x / (2 * sr), Y = d.y / (2 * sr), k = X * X + Y * Y; return so + (e1 * (2 * X) + e2 * (2 * Y) + en * (1 - k)) * (sr / (1 + k)); }
        if (cone) { const gp_Pnt2d uv = uvOf(d); return v3(s->Value(uv.X(), uv.Y())); }
        return v3(s->Value(d.x / su, d.y / sv));
    }
    V3 normal(V2 d) const {
        if (stereo) { const V3 n = unit(map(d) - so); return reversed ? n * -1 : n; }
        if (cone) { // the surface's normal at the matching (u, v), a little off the pole where it has none
            const gp_Pnt2d uv = uvOf(len(d) < 1e-6 ? V2{1e-6, 0} : d);
            gp_Pnt p; gp_Vec du, dv;
            s->D1(uv.X(), uv.Y(), p, du, dv);
            V3 n = unit(cross3({du.X(), du.Y(), du.Z()}, {dv.X(), dv.Y(), dv.Z()}));
            return reversed ? n * -1 : n;
        }
        gp_Pnt p; gp_Vec du, dv;
        s->D1(d.x / su, d.y / sv, p, du, dv);
        V3 n = unit(cross3({du.X(), du.Y(), du.Z()}, {dv.X(), dv.Y(), dv.Z()}));
        return reversed ? n * -1 : n;
    }
};

// An atom: a kernel edge (or a flat face's copy of another atom, projected onto it), with nodes at positions f in
// [0, 1] along its parameter. Open atoms always have their ends as nodes.
struct Atom {
    TopoDS_Edge edge;
    double t0 = 0, t1 = 1;
    std::shared_ptr<BRepAdaptor_Curve> c;
    int src = -1; V3 po, pn; // a projection of atom src onto the plane through po square to pn
    bool closed = false;
    std::vector<double> nodes;
    std::vector<int> linked; // atoms sharing its nodes (an imprint and its source)
    int sides = 24;
    double length = 0;
    bool degenerate = false; V3 point; // a sphere's pole or a cone's tip: an edge that is one point
    int cutDom = -1; V2 ca, cb;        // a cut: the straight line ca-cb in face cutDom's domain
    int par = -1; double r0 = 0, r1 = 1; // a piece of atom par, from r0 to r1 of it (an edge split where a face is cut)
};

// A face's use of an atom: its samples in the face's domain, in the atom's own order, and which way the loop runs it.
struct Use {
    int atom = -1;
    bool rev = false;
    std::vector<double> f;
    std::vector<V2> p;
    std::function<V2(double)> exact; // the domain point at atom position x, from the kernel's curve on the face
    V2 at(double x) const {
        if (exact) return exact(std::clamp(x, 0.0, 1.0));
        if (f.empty()) return {};
        if (x <= f.front()) return p.front();
        if (x >= f.back()) return p.back();
        const size_t i = std::upper_bound(f.begin(), f.end(), x) - f.begin() - 1;
        const double w = (x - f[i]) / std::max(f[i + 1] - f[i], 1e-300);
        return p[i] + (p[i + 1] - p[i]) * w;
    }
    double project(V2 q, double* d) const { // atom position nearest q
        double best = 1e300, bf = 0;
        for (size_t i = 0; i + 1 < p.size(); ++i) {
            const V2 ab = p[i + 1] - p[i];
            const double l2 = dot(ab, ab);
            const double t = l2 > 0 ? std::clamp(dot(q - p[i], ab) / l2, 0.0, 1.0) : 0;
            const double dd = len(p[i] + ab * t - q);
            if (dd < best) { best = dd; bf = f[i] + (f[i + 1] - f[i]) * t; }
        }
        if (d) *d = best;
        return bf;
    }
    V2 start() const { return rev ? p.back() : p.front(); }
};
struct RLoop {
    std::vector<Use> parts;
    Poly2 poly;
    std::vector<V2> extraCorners; // corners added where the outline has too few (a bell with two), at nodes
};
struct Region {
    int dom = -1;
    std::vector<RLoop> loops; // [0] the outer outline
    std::vector<V2> extra;    // its own nodes (cut lines, boxes), carried between passes
};

// One side of a quad in a face's domain: a straight line, a piece of an atom between neighbouring nodes, or a curve
// inside the face.
struct Side {
    int kind = 0; // 0 line, 1 atom piece, 2 inner curve
    V2 a, b;
    int atom = -1, ia = -1, ib = -1;
    double fa = 0, fb = 0; // pieces: atom positions at a and b, unwrapped, so fa -> fb runs the right way round
    const Use* use = nullptr;
    std::string key;
    std::function<V2(double)> curve;
};
// A coarse patch: four corners, and each side as a chain of pieces from corner k to k+1. A node inside a chain is a
// T-junction: the count solve makes opposite chains' totals equal, so the patch still meshes as a grid.
struct Quad2 { V2 c[4]; std::array<std::vector<Side>, 4> s; };

struct Seg {
    std::string key; // shared by every patch using this piece
    double target = 1, length = 0;
    bool edge = false; // along a kernel edge: its points are exact
    std::function<std::vector<V2>(int)> s2; // n segments, in the domain
    std::function<std::vector<V3>(int)> s3; // the same on the part
};
struct Patch {
    int dom = -1, region = -1;
    std::array<std::vector<Seg>, 4> chain;
};

struct Builder {
    const Part& part;
    const Build& build;
    LayoutReport& rep;
    V3 O;
    double tol = 1e-9, size = 1;
    std::vector<Dom> doms;
    std::vector<Atom> atoms;
    std::vector<Region> regions;
    std::vector<Patch> patches;
    std::vector<V3> checkPoints;
    std::vector<std::pair<int, V2>> checkWhere; // each check point's face domain and domain point, for debugging
    bool failed = false;
    std::string why;

    Builder(const Part& p, const Build& b, LayoutReport& r) : part(p), build(b), rep(r) {}
    void fail(const std::string& w) { if (!failed) { failed = true; why = w; } }
    double t10() const { return tol * 10; }

    // --- atoms ---
    V3 eval(int a, double f) const {
        const Atom& A = atoms[a];
        if (A.closed) { f = std::fmod(f, 1.0); if (f < 0) f += 1; }
        if (A.degenerate) return A.point;
        if (A.cutDom >= 0) return doms[A.cutDom].map(A.ca + (A.cb - A.ca) * f);
        if (A.par >= 0) return eval(A.par, A.r0 + (A.r1 - A.r0) * f);
        if (A.src >= 0) { const V3 q = eval(A.src, f); return q - A.pn * dot3(q - A.po, A.pn); }
        return v3(A.c->Value(A.t0 + (A.t1 - A.t0) * f));
    }
    // snapFrac: a ray's point within that share of the edge's length of a node already there is that node (no sliver
    // pieces); a line carried straight across a grid must land exactly, so it passes 0.
    bool addNode(int a, double f, double snapFrac = 0.02, int depth = 0) {
        Atom& A = atoms[a];
        if (A.closed) { f = std::fmod(f, 1.0); if (f < 0) f += 1; } else f = std::clamp(f, 0.0, 1.0);
        const V3 q = eval(a, f);
        const double snap = std::max(t10(), snapFrac * A.length);
        for (double n : A.nodes) if (len3(eval(a, n) - q) < snap) return false;
        A.nodes.insert(std::upper_bound(A.nodes.begin(), A.nodes.end(), f), f);
        if (depth < 2) for (int l : std::vector<int>(A.linked)) addNode(l, f, snapFrac, depth + 1);
        return true;
    }
    bool next(const Atom& A, int i, int j) const { const int n = (int)A.nodes.size(); return A.closed ? (i + 1) % n == j : j == i + 1; }
    // How much the atom turns in space between two node positions, going forward.
    double turning(int a, double f0, double f1) const {
        const Atom& A = atoms[a];
        double span = f1 - f0;
        if (A.closed && span <= 0) span += 1;
        if (span <= 0) return 0;
        const int steps = std::max(8, (int)(span * 360));
        double sum = 0;
        V3 prev = eval(a, f0), d0{};
        for (int k = 1; k <= steps; ++k) {
            const V3 q = eval(a, f0 + span * k / steps), d = unit(q - prev);
            if (k > 1) { const double c = std::clamp(dot3(d0, d), -1.0, 1.0); const double t = std::acos(c); if (t < 0.3) sum += t; }
            d0 = d; prev = q;
        }
        return sum;
    }

    // --- reading the part ---
    bool read() {
        GProp_GProps g; BRepGProp::VolumeProperties(build.shape, g);
        O = v3(g.CentreOfMass());
        size = std::cbrt(std::max(g.Mass(), 1e-30));
        tol = size * 1e-6;
        TopTools_IndexedMapOfShape edgeMap;
        TopExp::MapShapes(build.shape, TopAbs_EDGE, edgeMap);
        atoms.resize(edgeMap.Extent());
        for (int i = 1; i <= edgeMap.Extent(); ++i) {
            Atom& A = atoms[i - 1];
            A.edge = TopoDS::Edge(edgeMap(i).Oriented(TopAbs_FORWARD));
            if (BRep_Tool::Degenerated(A.edge)) { A.degenerate = true; TopoDS_Vertex v0, v1; TopExp::Vertices(A.edge, v0, v1); A.point = v3(BRep_Tool::Pnt(v0)); continue; }
            A.c = std::make_shared<BRepAdaptor_Curve>(A.edge);
            A.t0 = A.c->FirstParameter(); A.t1 = A.c->LastParameter();
            TopoDS_Vertex v0, v1; TopExp::Vertices(A.edge, v0, v1);
            A.closed = v0.IsSame(v1);
            if (!A.closed) { A.nodes = {0, 1}; }
            GProp_GProps lg; BRepGProp::LinearProperties(A.edge, lg); A.length = lg.Mass();
        }
        for (const FaceRec& fr : build.faces) {
            Dom d;
            d.face = fr.face;
            d.s = std::make_shared<BRepAdaptor_Surface>(fr.face);
            d.reversed = fr.face.Orientation() == TopAbs_REVERSED;
            d.feature = fr.feature;
            double u0, u1, v0, v1; BRepTools::UVBounds(fr.face, u0, u1, v0, v1);
            switch (d.s->GetType()) {
            case GeomAbs_Plane: break;
            case GeomAbs_Cylinder: d.su = d.s->Cylinder().Radius(); break;
            case GeomAbs_Sphere: {
                // Centred on the middle of its edges' points; more than about a hemisphere can't be seen this way.
                d.so = v3(d.s->Sphere().Location()); d.sr = d.s->Sphere().Radius();
                std::vector<V3> pts;
                for (TopExp_Explorer ex(fr.face, TopAbs_EDGE); ex.More(); ex.Next()) {
                    const TopoDS_Edge& e = TopoDS::Edge(ex.Current());
                    if (BRep_Tool::Degenerated(e)) { TopoDS_Vertex v0, v1; TopExp::Vertices(e, v0, v1); pts.push_back(v3(BRep_Tool::Pnt(v0))); continue; }
                    BRepAdaptor_Curve c(e);
                    for (int k = 0; k <= 16; ++k) pts.push_back(v3(c.Value(c.FirstParameter() + (c.LastParameter() - c.FirstParameter()) * k / 16)));
                }
                V3 n{};
                for (V3 p : pts) n = n + unit(p - d.so);
                GProp_GProps sg; BRepGProp::SurfaceProperties(fr.face, sg);
                if (len3(n) < 1e-9 || sg.Mass() > 0.55 * 4 * kPi * d.sr * d.sr) { fail("a whole sphere: needs a cube-sphere pattern, not done yet"); return false; }
                d.en = unit(n);
                for (V3 p : pts) if (dot3(unit(p - d.so), d.en) < -0.3) { fail("a sphere face larger than a hemisphere: not done yet"); return false; }
                const V3 w = std::abs(d.en.x) < 0.9 ? V3{1, 0, 0} : V3{0, 1, 0};
                d.e1 = unit(w - d.en * dot3(w, d.en)); d.e2 = cross3(d.en, d.e1);
                d.stereo = true;
                break;
            }
            default: {
                // A pole: a degenerate edge, whose curve on the face runs along u (v constant) or along v.
                for (TopExp_Explorer ex(fr.face, TopAbs_EDGE); ex.More() && !d.cone; ex.Next()) {
                    const TopoDS_Edge& e = TopoDS::Edge(ex.Current());
                    if (!BRep_Tool::Degenerated(e)) continue;
                    double pf, pl; Handle(Geom2d_Curve) pc = BRep_Tool::CurveOnSurface(e, fr.face, pf, pl);
                    if (pc.IsNull()) continue;
                    const gp_Pnt2d a = pc->Value(pf), b = pc->Value(pl);
                    d.swapUV = std::abs(a.X() - b.X()) < std::abs(a.Y() - b.Y()); // the pole runs along v: swap
                    d.vApex = d.swapUV ? a.X() : a.Y();
                    const double uMid = d.swapUV ? (v0 + v1) / 2 : (u0 + u1) / 2, vMid = d.swapUV ? (u0 + u1) / 2 : (v0 + v1) / 2;
                    d.vSign = vMid > d.vApex ? 1 : -1;
                    gp_Pnt p; gp_Vec du, dv;
                    const double qu = d.swapUV ? vMid : uMid, qv = d.swapUV ? uMid : vMid;
                    d.s->D1(qu, qv, p, du, dv);
                    const double lu = (d.swapUV ? dv : du).Magnitude(), lv = (d.swapUV ? du : dv).Magnitude();
                    d.radScale = std::max(lv, 1e-12);
                    const double rho = std::abs(vMid - d.vApex) * d.radScale; // distance from the pole at the middle
                    d.sinA = std::clamp(lu / std::max(rho, 1e-12), 1e-3, 1.0);    // circumference per angle, as a share of a flat disc's
                    d.phiMid = uMid * d.sinA;
                    d.cone = true;
                }
                if (d.cone) break;
                // Otherwise scale each way by the surface's length there, measured at the middle.
                gp_Pnt p; gp_Vec du, dv;
                d.s->D1((u0 + u1) / 2, (v0 + v1) / 2, p, du, dv);
                d.su = std::max(du.Magnitude(), 1e-12); d.sv = std::max(dv.Magnitude(), 1e-12);
            }
            }
            const int di = (int)doms.size();
            doms.push_back(d);
            Region r; r.dom = di;
            const TopoDS_Wire outer = BRepTools::OuterWire(fr.face);
            std::vector<TopoDS_Wire> wires{outer};
            for (TopExp_Explorer w(fr.face, TopAbs_WIRE); w.More(); w.Next()) if (!w.Current().IsSame(outer)) wires.push_back(TopoDS::Wire(w.Current()));
            for (const TopoDS_Wire& w : wires) {
                RLoop L;
                for (BRepTools_WireExplorer ex(w, fr.face); ex.More(); ex.Next()) {
                    const TopoDS_Edge& e = ex.Current();
                    const int ai = edgeMap.FindIndex(e) - 1;
                    if (ai < 0) { fail("an edge missing from the shape"); return false; }
                    if (atoms[ai].degenerate) { if (d.stereo || d.cone) continue; fail("a degenerate edge (a cone's tip, or a pole off a sphere): not handled yet"); return false; }
                    Use u; u.atom = ai; u.rev = e.Orientation() == TopAbs_REVERSED;
                    double pf, pl;
                    Handle(Geom2d_Curve) pc = BRep_Tool::CurveOnSurface(e, fr.face, pf, pl);
                    if (pc.IsNull()) { fail("an edge without a curve on its face"); return false; }
                    const int n = std::max(16, (int)(atoms[ai].c->GetType() == GeomAbs_Line ? 2 : 720));
                    const double t0 = atoms[ai].t0, t1 = atoms[ai].t1;
                    const Dom dd = d;
                    u.exact = [pc, t0, t1, dd](double f) { return dd.toDom(pc->Value(t0 + (t1 - t0) * f)); };
                    for (int k = 0; k <= n; ++k) {
                        const double f = (double)k / n;
                        u.f.push_back(f);
                        u.p.push_back(u.exact(f));
                    }
                    L.parts.push_back(u);
                }
                rebuildPoly(L);
                r.loops.push_back(L);
            }
            regions.push_back(r);
        }
        // A closed edge whose vertex other edges end at (a cylinder's rim, where its seam starts) has a node there: in
        // the unrolled wall that vertex is two corners.
        {
            TopTools_IndexedDataMapOfShapeListOfShape v2e;
            TopExp::MapShapesAndAncestors(build.shape, TopAbs_VERTEX, TopAbs_EDGE, v2e);
            for (Atom& A : atoms) {
                if (!A.closed || A.src >= 0) continue;
                TopoDS_Vertex v0, v1; TopExp::Vertices(A.edge, v0, v1);
                if (v0.IsNull() || !v2e.Contains(v0)) continue;
                bool other = false;
                for (TopTools_ListOfShape::Iterator it(v2e.FindFromKey(v0)); it.More(); it.Next()) if (!it.Value().IsSame(A.edge)) other = true;
                if (other) A.nodes.insert(A.nodes.begin(), 0.0);
            }
        }
        // An atom's sides: the most of the features of the curved faces beside it.
        for (size_t a = 0; a < atoms.size(); ++a) {
            int best = 0;
            for (const Region& r : regions) for (const RLoop& L : r.loops) for (const Use& u : L.parts) if (u.atom == (int)a && doms[r.dom].s->GetType() != GeomAbs_Plane)
                if (const Feature* ft = findFeature(part, doms[r.dom].feature)) best = std::max(best, ft->sides);
            atoms[a].sides = best ? best : 24;
        }
        rep.regions = (int)regions.size();
        rep.profiles = (int)atoms.size();
        return imprint() && cutComplex();
    }

    void rebuildPoly(RLoop& L) const {
        Poly2 P;
        for (const Use& u : L.parts) {
            std::vector<V2> pts = u.p;
            if (u.rev) std::reverse(pts.begin(), pts.end());
            for (size_t k = 0; k + 1 < pts.size(); ++k) if (P.pts.empty() || len(P.pts.back() - pts[k]) > 1e-12) P.pts.push_back(pts[k]);
            if (atoms[u.atom].closed && L.parts.size() == 1) break;
        }
        P.finish();
        L.poly = P;
    }

    // One fan cut for a concave curved notch in region ri (with more than four corners, or any when anyCount): a line
    // from one of its corners toward the notch's centre, cut where it meets the arc. True if it cut.
    bool notchCut(size_t ri, bool anyCount) {
        if (regions[ri].loops.size() != 1) return false;
        const RLoop& L = regions[ri].loops[0];
        if (!anyCount && cornersOf(L).size() <= 4) return false;
        bool did = false;
                for (size_t k = 0; k < L.parts.size() && !did; ++k) {
                    const Use& u = L.parts[k];
                    const V2 a = u.at(0), m = u.at(0.5), b = u.at(1);
                    // The circle through the arc's ends and middle.
                    const double d = 2 * (a.x * (m.y - b.y) + m.x * (b.y - a.y) + b.x * (a.y - m.y));
                    if (std::abs(d) < 1e-18) continue;
                    const double a2 = dot(a, a), m2 = dot(m, m), b2 = dot(b, b);
                    const V2 c{(a2 * (m.y - b.y) + m2 * (b.y - a.y) + b2 * (a.y - m.y)) / d, (a2 * (b.x - m.x) + m2 * (a.x - b.x) + b2 * (m.x - a.x)) / d};
                    const double rad = len(a - c);
                    if (rad > L.poly.total) continue;                         // nearly straight
                    if (L.poly.inside(c) || L.poly.inside(m + (c - m) * 0.01)) continue; // not a notch: the face isn't on the arc's outer side
                    if (std::abs(std::atan2(cross(a - c, b - c), dot(a - c, b - c))) < 45 * kPi / 180 && len(a - b) < rad) continue;
                    for (double cs : cornersOf(L)) {
                        const V2 q = L.poly.at(cs);
                        if (len(q - a) < t10() * 100 || len(q - b) < t10() * 100) continue;
                        V2 hit;
                        if (!L.poly.ray(q + (c - q) * 1e-4, c - q, hit)) continue;
                        double dh; u.project(hit, &dh);
                        if (dh > t10() * 100 || len(hit - a) < t10() * 100 || len(hit - b) < t10() * 100) continue; // must land on this arc, inside it
                        bool inside = true;
                        for (int t = 1; t < 20 && inside; ++t) { const V2 p = q + (hit - q) * (t / 20.0); if (!L.poly.inside(p) || L.poly.dist(p) < t10() * 10) inside = false; }
                        if (!inside) continue;
                        if (!splitAt(regions[ri].loops[0], hit)) continue;
                        const RLoop& L2 = regions[ri].loops[0];
                        int i0 = -1, i1 = -1;
                        for (size_t j = 0; j < L2.parts.size(); ++j) { if (len(L2.parts[j].start() - q) < t10() * 10) i0 = (int)j; if (len(L2.parts[j].start() - hit) < t10() * 100) i1 = (int)j; }
                        if (i0 < 0 || i1 < 0 || i0 == i1) continue;
                        cutAt((int)ri, i0, i1);
                        did = true;
                        break;
                    }
                }
        return did;
    }

    // A face with one outline and more than four corners (not rectilinear, which a grid handles) is cut, by straight
    // lines in its domain between two of its corners, into pieces of four corners (or three), as a modeller blocks
    // out a complicated face before filling it. A cut is an atom of its own, shared by the two pieces.
    // A face with one hole and a complicated outline (more than four corners, not rectilinear): the hole is joined to
    // the outline's nearest corner by a straight cut, used both ways, so the face becomes one outline that goes out
    // along the cut, round the hole and back. The corner cuts then split it like any other.
    bool bridgeHoles() {
        for (size_t ri = 0; ri < regions.size(); ++ri) {
            if (regions[ri].loops.size() != 2 || rectilinear(regions[ri].loops[0])) continue;
            const V2 hc = mid(regions[ri].loops[1].poly);
            {
                const RLoop& O = regions[ri].loops[0];
                bool necks = false; // the outline comes in toward the hole somewhere (lobes): a ring round it won't fit
                const int n = 720; std::vector<double> dist(n); double mean = 0;
                for (int k = 0; k < n; ++k) { dist[k] = len(O.poly.at(O.poly.total * k / n) - hc); mean += dist[k] / n; }
                for (int k = 0; k < n && !necks; ++k) {
                    bool lowest = dist[k] < 0.85 * mean;
                    for (int w = 1; w <= n / 24 && lowest; ++w) if (dist[(k + w) % n] < dist[k] || dist[(k + n - w) % n] < dist[k]) lowest = false;
                    if (lowest) necks = true;
                }
                if (cornersOf(O).size() <= 4 && !necks) continue;
            }
            // Outer corners (at part joints) that see the hole along a ray from its middle, with where the ray meets it.
            struct Cand { int k; V2 p, q; double ang, d; };
            std::vector<Cand> cs;
            {
                const RLoop& O = regions[ri].loops[0];
                const RLoop& H = regions[ri].loops[1];
                const std::vector<double> oc = cornersOf(O);
                for (size_t k = 0; k < O.parts.size(); ++k) {
                    const V2 p = O.parts[k].start();
                    bool corner = false; for (double s : oc) if (len(O.poly.at(s) - p) < t10() * 10) corner = true;
                    if (!corner) continue;
                    V2 q; if (!H.poly.ray(hc, p - hc, q)) continue;
                    bool inside = true;
                    for (int t = 1; t < 20 && inside; ++t) { const V2 m = q + (p - q) * (t / 20.0); if (!inRegion(regions[ri], m) || O.poly.dist(m) < t10() * 10 || H.poly.dist(m) < t10() * 10) inside = false; }
                    if (inside) cs.push_back({(int)k, p, q, std::atan2(p.y - hc.y, p.x - hc.x), len(p - q)});
                }
            }
            // Two of them as far apart round the hole as possible (nearest first on ties): two cuts split the face.
            int bi = -1, bj = -1; double best = -1;
            for (size_t i = 0; i < cs.size(); ++i)
                for (size_t j = i + 1; j < cs.size(); ++j) {
                    double da = std::abs(cs[i].ang - cs[j].ang); da = std::min(da, 2 * kPi - da);
                    const double score = da - 1e-3 * (cs[i].d + cs[j].d) / size;
                    if (score > best) { best = score; bi = (int)i; bj = (int)j; }
                }
            if (bi < 0 || best < 60 * kPi / 180) { if (std::getenv("ANVIL_LAYOUTDEBUG")) std::printf("    no bridge for the hole of face %d: no two corners see it from far enough apart\n", regions[ri].dom); continue; }
            const V2 p1 = cs[bi].p, p2 = cs[bj].p, q1 = cs[bi].q, q2 = cs[bj].q;
            if (!splitAt(regions[ri].loops[1], q1) || !splitAt(regions[ri].loops[1], q2)) { if (std::getenv("ANVIL_LAYOUTDEBUG")) std::printf("    no bridge for the hole of face %d: its edge can't be split\n", regions[ri].dom); continue; }
            const RLoop O = regions[ri].loops[0], H = regions[ri].loops[1];
            auto partAt = [&](const RLoop& L, V2 p) { int b = -1; double bd = 1e300; for (size_t k = 0; k < L.parts.size(); ++k) { const double d = len(L.parts[k].start() - p); if (d < bd) { bd = d; b = (int)k; } } return bd < t10() * 100 ? b : -1; };
            const int o1 = partAt(O, p1), o2 = partAt(O, p2), h1 = partAt(H, q1), h2 = partAt(H, q2);
            if (o1 < 0 || o2 < 0 || h1 < 0 || h2 < 0) continue;
            auto cut = [&](V2 a, V2 b) {
                Atom A; A.cutDom = regions[ri].dom; A.ca = a; A.cb = b; A.nodes = {0, 1};
                const int ai = (int)atoms.size();
                atoms.push_back(A);
                double l3 = 0; for (int t = 1; t <= 16; ++t) l3 += len3(eval(ai, t / 16.0) - eval(ai, (t - 1) / 16.0));
                atoms[ai].length = l3;
                Use u; u.atom = ai;
                u.exact = [a, b](double f) { return a + (b - a) * f; };
                for (int t = 0; t <= 16; ++t) { u.f.push_back(t / 16.0); u.p.push_back(a + (b - a) * (t / 16.0)); }
                return u;
            };
            const Use c1 = cut(p1, q1), c2 = cut(p2, q2);
            // Piece A: outline p1 -> p2, cut p2 -> q2, hole q2 -> q1 (the hole runs the other way round), cut q1 -> p1.
            // Piece B: outline p2 -> p1, cut p1 -> q1, hole q1 -> q2, cut q2 -> p2.
            const int no = (int)O.parts.size(), nh = (int)H.parts.size();
            RLoop la, lb;
            for (int k = o1; k != o2; k = (k + 1) % no) la.parts.push_back(O.parts[k]);
            la.parts.push_back(c2);
            for (int k = h2; k != h1; k = (k + 1) % nh) la.parts.push_back(H.parts[k]);
            { Use b = c1; b.rev = true; la.parts.push_back(b); }
            for (int k = o2; k != o1; k = (k + 1) % no) lb.parts.push_back(O.parts[k]);
            lb.parts.push_back(c1);
            for (int k = h1; k != h2; k = (k + 1) % nh) lb.parts.push_back(H.parts[k]);
            { Use b = c2; b.rev = true; lb.parts.push_back(b); }
            rebuildPoly(la); rebuildPoly(lb);
            // The hole may run either way round relative to the outline: if a piece crosses itself, swap the hole halves.
            auto simple = [&](const RLoop& L) { const V2 m = (L.poly.lo + L.poly.hi) * 0.5; (void)m; double area = 0; for (size_t i = 0; i < L.poly.pts.size(); ++i) area += cross(L.poly.pts[i], L.poly.pts[(i + 1) % L.poly.pts.size()]); return std::abs(area) > 1e-18; };
            (void)simple;
            Region ra = regions[ri], rb = regions[ri];
            ra.loops = {la}; rb.loops = {lb};
            regions[ri] = ra;
            regions.push_back(rb);
        }
        return true;
    }

    bool cutComplex() {
        bridgeHoles();
        // A reflex corner (pointing into the face) is continued: its incoming edge's line runs on into the face to the
        // far side, and the face is cut there, as a modeller continues an edge loop from an inner corner.
        for (size_t ri = 0; ri < regions.size(); ++ri)
            for (int guard = 0; guard < 16; ++guard) {
                if (regions[ri].loops.size() != 1) break;
                const RLoop& L = regions[ri].loops[0];
                const double win = L.poly.total * 0.01;
                bool did = false;
                for (size_t k = 0; k < L.parts.size() && !did; ++k) {
                    const V2 c = L.parts[k].start();
                    const double sp = L.poly.project(c);
                    const V2 tin = L.poly.tangent(sp - win), tout = L.poly.tangent(sp + win);
                    if (std::abs(std::atan2(cross(tin, tout), dot(tin, tout))) < 30 * kPi / 180) continue;
                    V2 bis = tout - tin; const double lb = len(bis); if (lb < 1e-12) continue;
                    const V2 probe = c + bis * (win * 0.5 / lb);
                    if (L.poly.inside(probe)) continue; // convex: the face lies between the two edges
                    V2 hit;
                    if (!L.poly.ray(c + tin * (win * 0.01), tin, hit)) continue;
                    bool inside = true;
                    for (int t = 1; t < 20 && inside; ++t) { const V2 m = c + (hit - c) * (t / 20.0); if (!L.poly.inside(m) || L.poly.dist(m) < t10() * 10) inside = false; }
                    if (!inside || len(hit - c) < t10() * 100) continue;
                    if (!splitAt(regions[ri].loops[0], hit)) continue;
                    const RLoop& L2 = regions[ri].loops[0];
                    int i0 = -1, i1 = -1;
                    for (size_t j = 0; j < L2.parts.size(); ++j) { if (len(L2.parts[j].start() - c) < t10() * 10) i0 = (int)j; if (len(L2.parts[j].start() - hit) < t10() * 100) i1 = (int)j; }
                    if (i0 < 0 || i1 < 0 || i0 == i1) continue;
                    cutAt((int)ri, i0, i1);
                    did = true;
                }
                if (!did) break;
            }
        for (size_t ri = 0; ri < regions.size(); ++ri) {
            for (int guard = 0; guard < 32; ++guard) {
                Region& r = regions[ri];
                if (r.loops.size() != 1) break;
                const RLoop& L = r.loops[0];
                const std::vector<double> cs = cornersOf(L);
                if (cs.size() <= 4 || rectilinear(L)) break;
                // Corners at part joints, with their part index.
                std::vector<std::pair<int, V2>> joints;
                for (size_t k = 0; k < L.parts.size(); ++k) {
                    const V2 p = L.parts[k].start();
                    for (double s : cs) if (len(L.poly.at(s) - p) < t10() * 10) { joints.push_back({(int)k, p}); break; }
                }
                const int nj = (int)joints.size();
                if (nj < 5) break;
                // The best cut: both sides with at least three corners, four on one side if possible, straight inside
                // the face, shortest.
                int bi = -1, bj = -1; double best = 1e300;
                for (int i = 0; i < nj; ++i)
                    for (int j = i + 2; j < nj; ++j) {
                        const int a = j - i + 1, b = nj - (j - i) + 1; // corners of each side, the cut's ends counted twice
                        if (a < 3 || b < 3) continue;
                        const V2 p = joints[i].second, q = joints[j].second;
                        bool inside = true;
                        for (int t = 1; t < 20 && inside; ++t) { const V2 m = p + (q - p) * (t / 20.0); if (!L.poly.inside(m) || L.poly.dist(m) < t10() * 10) inside = false; }
                        if (!inside) continue;
                        const double score = len(q - p) * ((a == 4 || b == 4) ? 1 : 3);
                        if (score < best) { best = score; bi = i; bj = j; }
                    }
                if (bi < 0) break;
                cutAt((int)ri, joints[bi].first, joints[bj].first);
            }
        }
        // A concave curved notch (a hole cut by the face's edge): lines from the face's corners toward the notch's
        // centre, each cut where it meets the arc: a partial ring, as a modeller fans round a half hole.
        for (size_t ri = 0; ri < regions.size(); ++ri)
            for (int guard = 0; guard < 16; ++guard) if (!notchCut(ri, false)) break;
        for (size_t ri = 0; ri < regions.size(); ++ri) {
            for (int guard = 0; guard < 32; ++guard) {
                Region& r = regions[ri];
                if (r.loops.size() != 1) break;
                const RLoop& L = r.loops[0];
                const std::vector<double> cs = cornersOf(L);
                if (cs.size() <= 4 || rectilinear(L)) break;
                // Corners at part joints, with their part index.
                std::vector<std::pair<int, V2>> joints;
                for (size_t k = 0; k < L.parts.size(); ++k) {
                    const V2 p = L.parts[k].start();
                    for (double s : cs) if (len(L.poly.at(s) - p) < t10() * 10) { joints.push_back({(int)k, p}); break; }
                }
                const int nj = (int)joints.size();
                if (nj < 5) break;
                // The best cut: both sides with at least three corners, four on one side if possible, straight inside
                // the face, shortest.
                int bi = -1, bj = -1; double best = 1e300;
                for (int i = 0; i < nj; ++i)
                    for (int j = i + 2; j < nj; ++j) {
                        const int a = j - i + 1, b = nj - (j - i) + 1; // corners of each side, the cut's ends counted twice
                        if (a < 3 || b < 3) continue;
                        const V2 p = joints[i].second, q = joints[j].second;
                        bool inside = true;
                        for (int t = 1; t < 20 && inside; ++t) { const V2 m = p + (q - p) * (t / 20.0); if (!L.poly.inside(m) || L.poly.dist(m) < t10() * 10) inside = false; }
                        if (!inside) continue;
                        const double score = len(q - p) * ((a == 4 || b == 4) ? 1 : 3);
                        if (score < best) { best = score; bi = i; bj = j; }
                    }
                if (bi < 0) break;
                cutAt((int)ri, joints[bi].first, joints[bj].first);
            }
        }
        for (Region& r : regions) addMissingCorners(r);
        // A four-cornered piece whose single patch would spill out of it (a side bulging inward) is cut again, through
        // the middles of two opposite sides, until each piece holds its patch.
        for (size_t ri = 0; ri < regions.size(); ++ri)
            for (int guard = 0; guard < 8; ++guard) {
                Region& r = regions[ri];
                if (r.loops.size() != 1) break;
                const RLoop& L = r.loops[0];
                const std::vector<double> cs = cornersOf(L);
                if (cs.size() != 4 || rectilinear(L)) break;
                std::array<double, 4> sc, sl;
                for (int k = 0; k < 4; ++k) sc[k] = cs[k];
                for (int k = 0; k < 4; ++k) sl[k] = L.poly.wrap(sc[(k + 1) % 4] - sc[k]);
                bool spills = false;
                for (int i = 1; i < 8 && !spills; ++i) for (int j = 1; j < 8 && !spills; ++j) if (!L.poly.inside(coons(L.poly, sc, sl, i / 8.0, j / 8.0))) spills = true;
                if (!spills) break;
                // The pair of opposite sides whose middles join by the shortest line inside the piece.
                int bk = -1; double best = 1e300;
                for (int k = 0; k < 2; ++k) {
                    const V2 p = L.poly.at(sc[k] + sl[k] / 2), q = L.poly.at(sc[k + 2] + sl[k + 2] / 2);
                    bool inside = true;
                    for (int t = 1; t < 20 && inside; ++t) { const V2 m = p + (q - p) * (t / 20.0); if (!L.poly.inside(m) || L.poly.dist(m) < t10() * 10) inside = false; }
                    if (inside && len(q - p) < best) { best = len(q - p); bk = k; }
                }
                if (bk < 0) {
                    if (notchCut(ri, true)) continue; // a notch bulging in: fan round it instead
                    if (std::getenv("ANVIL_LAYOUTDEBUG")) std::printf("    a concave piece on face %d: no straight cut between its sides' middles\n", r.dom);
                    break;
                }
                const V2 p = L.poly.at(sc[bk] + sl[bk] / 2), q = L.poly.at(sc[bk + 2] + sl[bk + 2] / 2);
                if (!splitAt(r.loops[0], p) || !splitAt(regions[ri].loops[0], q)) { if (std::getenv("ANVIL_LAYOUTDEBUG")) std::printf("    a concave piece on face %d: its edge can't be split\n", r.dom); break; }
                const RLoop& L2 = regions[ri].loops[0];
                int i0 = -1, i1 = -1;
                for (size_t k = 0; k < L2.parts.size(); ++k) { if (len(L2.parts[k].start() - p) < t10() * 10) i0 = (int)k; if (len(L2.parts[k].start() - q) < t10() * 10) i1 = (int)k; }
                if (i0 < 0 || i1 < 0) break;
                cutAt((int)ri, i0, i1);
            }
        return true;
    }

    // Debug: a region's outlines (black), its corners (red) and its patches' corner quads (blue), in its domain.
    void drawRegion(const Region& r, const std::vector<Quad2>& qs, const std::string& path) const {
        const int W = 900, H = 900, pad = 20;
        V2 lo{1e300, 1e300}, hi{-1e300, -1e300};
        for (const RLoop& L : r.loops) { lo.x = std::min(lo.x, L.poly.lo.x); lo.y = std::min(lo.y, L.poly.lo.y); hi.x = std::max(hi.x, L.poly.hi.x); hi.y = std::max(hi.y, L.poly.hi.y); }
        const double s = std::min((W - 2 * pad) / std::max(hi.x - lo.x, 1e-12), (H - 2 * pad) / std::max(hi.y - lo.y, 1e-12));
        std::vector<unsigned char> img(W * H * 3, 255);
        auto put = [&](int x, int y, int R, int G, int B) { if (x < 0 || y < 0 || x >= W || y >= H) return; unsigned char* c = &img[(y * W + x) * 3]; c[0] = (unsigned char)B; c[1] = (unsigned char)G; c[2] = (unsigned char)R; };
        auto px = [&](V2 p) { return std::make_pair(pad + (p.x - lo.x) * s, pad + (p.y - lo.y) * s); };
        auto line = [&](V2 a, V2 b, int R, int G, int B) {
            auto [ax, ay] = px(a); auto [bx, by] = px(b);
            const int n = (int)std::ceil(std::max(std::abs(bx - ax), std::abs(by - ay))) + 1;
            for (int i = 0; i <= n; ++i) put((int)std::lround(ax + (bx - ax) * i / n), (int)std::lround(ay + (by - ay) * i / n), R, G, B);
        };
        for (const Quad2& q : qs) for (int k = 0; k < 4; ++k) line(q.c[k], q.c[(k + 1) % 4], 60, 60, 255);
        for (const RLoop& L : r.loops) for (size_t i = 0; i < L.poly.pts.size(); ++i) line(L.poly.pts[i], L.poly.pts[(i + 1) % L.poly.pts.size()], 0, 0, 0);
        for (const RLoop& L : r.loops) for (double c : cornersOf(L)) { auto [x, y] = px(L.poly.at(c)); for (int dx = -3; dx <= 3; ++dx) for (int dy = -3; dy <= 3; ++dy) put((int)x + dx, (int)y + dy, 230, 0, 0); }
        FILE* f = std::fopen(path.c_str(), "wb");
        if (!f) return;
        const int row = W * 3, size = 54 + row * H;
        unsigned char hdr[54] = {'B', 'M'};
        auto le = [&](int at, int v) { for (int k = 0; k < 4; ++k) hdr[at + k] = (unsigned char)(v >> (8 * k)); };
        le(2, size); le(10, 54); le(14, 40); le(18, W); le(22, H); hdr[26] = 1; hdr[28] = 24; le(34, row * H);
        std::fwrite(hdr, 1, 54, f); std::fwrite(img.data(), 1, img.size(), f); std::fclose(f);
    }

    // Coons point of a four-cornered loop at (u, v), sides measured by arc length between its corners.
    static V2 coons(const Poly2& P, const std::array<double, 4>& sc, const std::array<double, 4>& sl, double u, double v) {
        auto S = [&](int k, double f) { return P.at(sc[k] + f * sl[k]); };
        const V2 B = S(0, u), R = S(1, v), T = S(2, 1 - u), Lf = S(3, 1 - v);
        const V2 c0 = S(0, 0), c1 = S(1, 0), c2 = S(2, 0), c3 = S(3, 0);
        return B * (1 - v) + T * v + Lf * (1 - u) + R * u - (c0 * ((1 - u) * (1 - v)) + c1 * (u * (1 - v)) + c2 * (u * v) + c3 * ((1 - u) * v));
    }

    // Region ri's outline cut by a straight line in its domain from the start of part i0 to the start of part i1: a new
    // atom shared by the two pieces, as an imprint cuts a face.
    void cutAt(int ri, int i0, int i1) {
        Region& r = regions[ri];
        const RLoop L = r.loops[0];
        const V2 p = L.parts[i0].start(), q = L.parts[i1].start();
        Atom A; A.cutDom = r.dom; A.ca = p; A.cb = q; A.nodes = {0, 1};
        const int ai = (int)atoms.size();
        atoms.push_back(A);
        double l3 = 0; for (int t = 1; t <= 16; ++t) l3 += len3(eval(ai, t / 16.0) - eval(ai, (t - 1) / 16.0));
        atoms[ai].length = l3;
        Use u; u.atom = ai;
        u.exact = [p, q](double f) { return p + (q - p) * f; };
        for (int t = 0; t <= 16; ++t) { u.f.push_back(t / 16.0); u.p.push_back(p + (q - p) * (t / 16.0)); }
        const int n = (int)L.parts.size();
        RLoop la, lb;
        for (int k = i0; k != i1; k = (k + 1) % n) la.parts.push_back(L.parts[k]); // p -> q along the outline
        Use back = u; back.rev = true; la.parts.push_back(back);                   // q -> p
        for (int k = i1; k != i0; k = (k + 1) % n) lb.parts.push_back(L.parts[k]); // q -> p
        lb.parts.push_back(u);                                                     // p -> q
        rebuildPoly(la); rebuildPoly(lb);
        Region ra = r, rb = r;
        ra.loops = {la}; rb.loops = {lb};
        regions[ri] = ra;
        regions.push_back(rb);
    }

    // A closed atom opened at position f: one open atom from f round to f again, whose two ends are that point. Only
    // where every face sees the atom as a closed loop (a hole in a flat face): an unrolled wall already splits it open
    // at its seam. False if it can't.
    bool openAt(int a, double f) {
        if (!atoms[a].linked.empty() || atoms[a].src >= 0) return false;
        for (const Region& g : regions) for (const RLoop& G : g.loops) for (const Use& u : G.parts) if (u.atom == a && len(u.at(0) - u.at(1)) > t10() * 10) return false;
        Atom C; C.par = a; C.r0 = f; C.r1 = f + 1; C.sides = atoms[a].sides; C.length = atoms[a].length;
        for (double n : atoms[a].nodes) { double x = n - f; if (x < 0) x += 1; if (x > 1e-9 && x < 1 - 1e-9) C.nodes.push_back(x); }
        std::sort(C.nodes.begin(), C.nodes.end());
        C.nodes.insert(C.nodes.begin(), 0.0); C.nodes.push_back(1.0);
        const int c = (int)atoms.size();
        atoms.push_back(C);
        for (Region& g : regions)
            for (RLoop& G : g.loops) {
                bool has = false;
                for (Use& u : G.parts) {
                    if (u.atom != a) continue;
                    has = true;
                    const std::function<V2(double)> ex = u.exact;
                    Use v; v.atom = c; v.rev = u.rev;
                    v.exact = [ex, f](double x) { double y = f + x; if (y > 1) y -= 1; return ex(y); };
                    for (int t = 0; t <= 720; ++t) { v.f.push_back(t / 720.0); v.p.push_back(v.exact(t / 720.0)); }
                    u = v;
                }
                if (has) rebuildPoly(G);
            }
        return true;
    }

    // Splits the atom under p (on loop L) in two there, in every face that uses it, so p becomes a joint between
    // parts. Only plain open atoms (an edge or a cut) can be split. False if it can't.
    bool splitAt(const RLoop& L, V2 p) {
        const Use* best = nullptr; double bd = 1e300, bf = 0;
        for (const Use& u : L.parts) { double d; const double f = u.project(p, &d); if (d < bd) { bd = d; best = &u; bf = f; } }
        if (!best || bd > t10() * 100) return false;
        const int a = best->atom;
        if (bf < 1e-6 || bf > 1 - 1e-6) return !atoms[a].closed || atoms[a].nodes.empty() || atoms[a].nodes.front() < 1e-9 ? true : false; // already a joint (a closed edge's start)
        if (!atoms[a].linked.empty() || atoms[a].src >= 0) return false;
        // A closed edge splits the same way, into [0, f] and [f, 1]: in a flat face its loop becomes two parts, in an
        // unrolled wall its open run two parts in a row.
        // Two child atoms, each a range of the parent.
        const int c1 = (int)atoms.size(), c2 = c1 + 1;
        for (int k = 0; k < 2; ++k) {
            Atom C; C.par = a; C.r0 = k ? bf : 0; C.r1 = k ? 1 : bf; C.sides = atoms[a].sides;
            C.length = atoms[a].length * (C.r1 - C.r0);
            for (double n : atoms[a].nodes) if (n >= C.r0 - 1e-12 && n <= C.r1 + 1e-12) C.nodes.push_back((n - C.r0) / (C.r1 - C.r0));
            if (C.nodes.empty() || C.nodes.front() > 1e-12) C.nodes.insert(C.nodes.begin(), 0.0);
            if (C.nodes.back() < 1 - 1e-12) C.nodes.push_back(1.0);
            atoms.push_back(C);
        }
        auto part = [&](const Use& u, int child) {
            Use v; v.atom = child; v.rev = u.rev;
            const double r0 = atoms[child].r0, r1 = atoms[child].r1;
            const std::function<V2(double)> ex = u.exact;
            v.exact = [ex, r0, r1](double f) { return ex(r0 + (r1 - r0) * f); };
            const int n = std::max<int>(16, (int)(u.f.size() * (r1 - r0)));
            for (int t = 0; t <= n; ++t) { v.f.push_back((double)t / n); v.p.push_back(v.exact((double)t / n)); }
            return v;
        };
        for (Region& g : regions)
            for (RLoop& G : g.loops) {
                bool has = false;
                for (const Use& u : G.parts) if (u.atom == a) has = true;
                if (!has) continue;
                std::vector<Use> parts;
                for (const Use& u : G.parts) {
                    if (u.atom != a) { parts.push_back(u); continue; }
                    const Use u1 = part(u, c1), u2 = part(u, c2);
                    if (u.rev) { parts.push_back(u2); parts.push_back(u1); } else { parts.push_back(u1); parts.push_back(u2); }
                }
                G.parts = parts;
                rebuildPoly(G);
            }
        return true;
    }

    // A flat face takes another level's atom that joins two of its outline's corners, its middle inside, as a cut.
    bool imprint() {
        const size_t baseAtoms = atoms.size();
        for (size_t ri = 0; ri < regions.size(); ++ri) {
            const Dom& d = doms[regions[ri].dom];
            if (d.s->GetType() != GeomAbs_Plane) continue;
            const gp_Pln pl = d.s->Plane();
            const V3 po = v3(pl.Location()), pn = {pl.Axis().Direction().X(), pl.Axis().Direction().Y(), pl.Axis().Direction().Z()};
            auto toD = [&](V3 q) { const V3 r = q - po; const gp_Dir x = pl.XAxis().Direction(), y = pl.YAxis().Direction(); return V2{dot3(r, {x.X(), x.Y(), x.Z()}), dot3(r, {y.X(), y.Y(), y.Z()})}; };
            for (size_t a = 0; a < baseAtoms; ++a) {
                const Atom& A = atoms[a];
                if (A.closed) continue;
                Region& r = regions[ri];
                bool own = false;
                for (const RLoop& L : r.loops) for (const Use& u : L.parts) if (u.atom == (int)a) own = true;
                if (own) continue;
                const V3 q0 = eval((int)a, 0), q1 = eval((int)a, 1), qm = eval((int)a, 0.5);
                if (std::abs(dot3(q0 - po, pn)) < t10() && std::abs(dot3(q1 - po, pn)) < t10()) continue; // in the face's plane already
                const V2 e0 = toD(q0), e1 = toD(q1), mid = toD(qm);
                if (len(e1 - e0) < t10()) continue; // square to the face: a point
                RLoop& outer = r.loops[0];
                if (!outer.poly.inside(mid) || outer.poly.dist(mid) < t10()) continue;
                bool inHole = false;
                for (size_t k = 1; k < r.loops.size(); ++k) if (r.loops[k].poly.inside(mid) || r.loops[k].poly.dist(mid) < t10()) inHole = true;
                if (inHole) continue;
                int i0 = -1, i1 = -1;
                for (size_t k = 0; k < outer.parts.size(); ++k) { if (len(outer.parts[k].start() - e0) < t10()) i0 = (int)k; if (len(outer.parts[k].start() - e1) < t10()) i1 = (int)k; }
                if (i0 < 0 || i1 < 0) continue;
                // The imprint: a new atom, the projection of this one, sharing its nodes.
                Atom I; I.src = (int)a; I.po = po; I.pn = pn; I.nodes = A.nodes; I.sides = A.sides; I.length = A.length; I.linked = {(int)a};
                const int ii = (int)atoms.size();
                atoms.push_back(I);
                atoms[a].linked.push_back(ii);
                Use u; u.atom = ii;
                u.exact = [this, ii, toD](double f) { return toD(eval(ii, f)); };
                for (int k = 0; k <= 180; ++k) { const double f = k / 180.0; u.f.push_back(f); u.p.push_back(toD(eval(ii, f))); }
                const int n = (int)outer.parts.size();
                RLoop la, lb;
                for (int k = i0; k != i1; k = (k + 1) % n) la.parts.push_back(outer.parts[k]);
                Use back = u; back.rev = true; la.parts.push_back(back);
                for (int k = i1; k != i0; k = (k + 1) % n) lb.parts.push_back(outer.parts[k]);
                lb.parts.push_back(u);
                rebuildPoly(la); rebuildPoly(lb);
                Region ra = r, rb = r;
                ra.loops = {la}; rb.loops = {lb};
                for (size_t k = 1; k < r.loops.size(); ++k) (la.poly.inside(r.loops[k].poly.pts[0]) ? ra : rb).loops.push_back(r.loops[k]);
                regions[ri] = ra;
                regions.push_back(rb);
            }
        }
        return true;
    }

    // --- one region's layout, in its face's domain ---
    std::vector<double> cornersOf(const RLoop& L) const {
        std::vector<double> out;
        if (L.parts.size() == 1 && atoms[L.parts[0].atom].closed) return out;
        // The turn across a short window round each joint, so a corner rounded by a tiny edge (where three fillets
        // meet) still counts; joints within one window are one corner, the one that turns most.
        const double win = L.poly.total * 0.01;
        std::vector<std::pair<double, double>> cand; // (position, turn)
        for (const Use& u : L.parts) {
            const double sp = L.poly.project(u.start());
            const V2 tin = L.poly.tangent(sp - win), tout = L.poly.tangent(sp + win);
            const double turn = std::abs(std::atan2(cross(tin, tout), dot(tin, tout)));
            if (turn > 30 * kPi / 180) cand.push_back({sp, turn});
        }
        std::sort(cand.begin(), cand.end());
        for (size_t i = 0; i < cand.size(); ++i) {
            bool beaten = false;
            for (size_t j = 0; j < cand.size(); ++j) {
                if (i == j) continue;
                double d = std::abs(cand[i].first - cand[j].first); d = std::min(d, L.poly.total - d);
                if (d < 2 * win && (cand[j].second > cand[i].second + 1e-9 || (std::abs(cand[j].second - cand[i].second) <= 1e-9 && j < i))) beaten = true;
            }
            if (!beaten) out.push_back(cand[i].first);
        }
        // A short curved piece that turns a lot (a rounded corner) is a corner too, at its middle.
        for (const Use& u : L.parts) {
            if (u.p.size() < 3) continue;
            double turn = 0, length = 0;
            for (size_t k = 1; k + 1 < u.p.size(); ++k) {
                const V2 a = u.p[k] - u.p[k - 1], b = u.p[k + 1] - u.p[k];
                if (len(a) > 0 && len(b) > 0) turn += std::atan2(cross(a, b), dot(a, b));
                length += len(a);
            }
            if (std::getenv("ANVIL_NOROUNDCORNER") || std::abs(turn) < 60 * kPi / 180 || length > 0.12 * L.poly.total) continue;
            const double sm = L.poly.project(u.at(0.5));
            bool near = false;
            for (double c : out) { double d = std::abs(c - sm); d = std::min(d, L.poly.total - d); if (d < length) near = true; }
            if (!near) out.push_back(sm);
        }
        for (V2 p : L.extraCorners) out.push_back(L.poly.project(p));
        std::sort(out.begin(), out.end());
        return out;
    }
    // An outline with one or two corners (a bell, a teardrop, a lens) gets corners to make four, evenly along its
    // longest stretch between corners, so it's one four-sided patch. A smooth closed outline (a circle) keeps none.
    bool addMissingCorners(Region& r) {
        if (r.loops.size() != 1) return false;
        RLoop& L = r.loops[0];
        const std::vector<double> cs = cornersOf(L);
        if (cs.empty() || cs.size() >= 3) return false;
        const double T = L.poly.total;
        double s0 = cs[0], span = T;
        if (cs.size() == 2) { const double a = L.poly.wrap(cs[1] - cs[0]), b = T - a; if (a >= b) { s0 = cs[0]; span = a; } else { s0 = cs[1]; span = b; } }
        const int add = 4 - (int)cs.size();
        for (int k = 1; k <= add; ++k) {
            const V2 p = L.poly.at(s0 + span * k / (add + 1));
            addOn(L, p, 0);
            L.extraCorners.push_back(p);
        }
        return true;
    }
    bool rectilinear(const RLoop& L) const {
        for (size_t i = 0; i < L.poly.pts.size(); ++i) {
            const V2 d = L.poly.pts[(i + 1) % L.poly.pts.size()] - L.poly.pts[i];
            if (std::abs(d.x) > tol && std::abs(d.y) > tol) return false;
        }
        return cornersOf(L).size() >= 4;
    }
    std::vector<V2> loopNodes(const RLoop& L) const {
        std::vector<std::pair<double, V2>> v;
        for (const Use& u : L.parts) for (double f : atoms[u.atom].nodes) {
            const V2 p = u.at(f); v.push_back({L.poly.project(p), p});
            if (atoms[u.atom].closed && f < 1e-12) { const V2 q = u.at(1); if (len(q - p) > t10()) v.push_back({L.poly.project(q), q}); } // a closed edge's start, at its other end in this domain
        }
        std::sort(v.begin(), v.end(), [](const auto& a, const auto& b) { return a.first < b.first; });
        std::vector<V2> out;
        for (auto& [s, p] : v) if (out.empty() || len(out.back() - p) > t10()) out.push_back(p);
        if (out.size() > 1 && len(out.front() - out.back()) < t10()) out.pop_back();
        return out;
    }
    bool addOn(const RLoop& L, V2 p, double snapFrac = 0.02) {
        const Use* best = nullptr; double bd = 1e300, bf = 0;
        for (const Use& u : L.parts) { double d; const double f = u.project(p, &d); if (d < bd) { bd = d; best = &u; bf = f; } }
        if (!best || bd > t10() * 100) {
            if (std::getenv("ANVIL_LAYOUTDEBUG") && !failed) std::printf("    node off its outline by %.4f mm at (%.4f %.4f) mm\n", bd * 1e3, p.x * 1e3, p.y * 1e3);
            fail("a node off its outline");
            return false;
        }
        // Refine the position on the exact curve, so a grid line's point lands on the edge exactly.
        double lo = std::max(0.0, bf - 0.01), hi = std::min(1.0, bf + 0.01);
        for (int it = 0; it < 60; ++it) { const double m1 = lo + (hi - lo) / 3, m2 = hi - (hi - lo) / 3; if (len(best->at(m1) - p) < len(best->at(m2) - p)) hi = m2; else lo = m1; }
        return addNode(best->atom, (lo + hi) / 2, snapFrac);
    }
    bool onLoop(const RLoop& L, V2 p) const { return L.poly.dist(p) < t10(); }
    int nodeOf(const Use& u, V2 p) const {
        const Atom& A = atoms[u.atom];
        for (size_t i = 0; i < A.nodes.size(); ++i) {
            if (len(u.at(A.nodes[i]) - p) < t10() * 10) return (int)i;
            if (A.closed && A.nodes[i] < 1e-12 && len(u.at(1) - p) < t10() * 10) return (int)i;
        }
        return -1;
    }
    Side side(const Region& r, V2 a, V2 b, int preferLoop = -1) {
        Side s; s.a = a; s.b = b;
        // Positions along a use's atom where it shows p: a node's, or for a closed atom's start node also 1.
        auto cands = [&](const Use& u, V2 p, std::vector<std::pair<double, int>>& out) {
            const Atom& A = atoms[u.atom];
            for (size_t i = 0; i < A.nodes.size(); ++i) {
                if (len(u.at(A.nodes[i]) - p) < t10() * 10) out.push_back({A.nodes[i], (int)i});
                if (A.closed && A.nodes[i] < 1e-12 && len(u.at(1) - p) < t10() * 10) out.push_back({1.0, (int)i});
            }
        };
        auto tryLoop = [&](const RLoop& L, bool needMid) {
            for (const Use& u : L.parts) {
                const Atom& A = atoms[u.atom];
                std::vector<std::pair<double, int>> ca, cb;
                cands(u, a, ca); cands(u, b, cb);
                // The shortest run from a to b with no other node inside (a closed atom may go round its start).
                double best = 1e300, bfa = 0, bfb = 0; int bia = -1, bib = -1;
                for (auto [fa, ia] : ca) for (auto [fb0, ib] : cb) for (int w = -1; w <= 1; ++w) {
                    if (!A.closed && w != 0) continue;
                    const double fb = fb0 + w, span = std::abs(fb - fa);
                    if (span < 1e-12 || span >= best) continue;
                    bool clear = true;
                    for (double n : A.nodes) for (int k = -1; k <= 2 && clear; ++k) { const double x = n + k; if (x > std::min(fa, fb) + 1e-9 && x < std::max(fa, fb) - 1e-9) clear = false; }
                    if (!clear) continue;
                    if (u.f.size() && (std::min(fa, fb) < -1e-9 || std::max(fa, fb) > 1 + 1e-9) && len(u.at(0) - u.at(1)) > t10()) continue; // can't go round where the face splits the edge open
                    best = span; bfa = fa; bfb = fb; bia = ia; bib = ib;
                }
                if (bia < 0) continue;
                if (needMid) { double d; u.project((a + b) * 0.5, &d); if (d > t10() * 10) continue; }
                s.kind = 1; s.atom = u.atom; s.ia = bia; s.ib = bib; s.fa = bfa; s.fb = bfb; s.use = &u;
                return true;
            }
            return false;
        };
        if (preferLoop >= 0) {
            if (!tryLoop(r.loops[preferLoop], false)) {
                if (std::getenv("ANVIL_LAYOUTDEBUG") && !failed) {
                    std::printf("    side not on neighbours: (%.4f %.4f) - (%.4f %.4f) mm on dom %d; loop nodes:", a.x * 1e3, a.y * 1e3, b.x * 1e3, b.y * 1e3, r.dom);
                    for (V2 q : loopNodes(r.loops[preferLoop])) std::printf(" (%.4f %.4f)", q.x * 1e3, q.y * 1e3);
                    std::printf("\n");
                    for (const Use& u : r.loops[preferLoop].parts) {
                        const Atom& A = atoms[u.atom];
                        std::printf("      part atom %d %s rev %d: a -> %d, b -> %d of %zu; nodes at", u.atom, A.closed ? "closed" : "open", (int)u.rev, nodeOf(u, a), nodeOf(u, b), A.nodes.size());
                        for (double f : A.nodes) { const V2 q = u.at(f); std::printf(" %.3f:(%.4f %.4f)", f, q.x * 1e3, q.y * 1e3); }
                        std::printf("\n");
                    }
                }
                fail("a quad side between nodes that aren't neighbours on their outline");
            }
            return s;
        }
        for (const RLoop& L : r.loops) if (tryLoop(L, true)) return s;
        return s;
    }
    bool addExtra(Region& r, V2 p) {
        for (V2 q : r.extra) if (len(p - q) < t10()) return false;
        r.extra.push_back(p);
        return true;
    }
    bool place(Region& r, V2 p) { return onLoop(r.loops[0], p) ? addOn(r.loops[0], p) : addExtra(r, p); }
    static bool rectRay(V2 lo, V2 hi, V2 c, V2 d, V2& hit) {
        double best = 1e300;
        auto tryT = [&](double t) { if (t > 1e-12 && t < best) { const V2 p = c + d * t; if (p.x >= lo.x - 1e-12 && p.x <= hi.x + 1e-12 && p.y >= lo.y - 1e-12 && p.y <= hi.y + 1e-12) best = t; } };
        if (std::abs(d.x) > 1e-300) { tryT((lo.x - c.x) / d.x); tryT((hi.x - c.x) / d.x); }
        if (std::abs(d.y) > 1e-300) { tryT((lo.y - c.y) / d.y); tryT((hi.y - c.y) / d.y); }
        if (best == 1e300) return false;
        hit = c + d * best;
        return true;
    }
    static bool onRect(V2 p, V2 lo, V2 hi, double t) {
        const bool inX = p.x > lo.x - t && p.x < hi.x + t, inY = p.y > lo.y - t && p.y < hi.y + t;
        return (inX && (std::abs(p.y - lo.y) < t || std::abs(p.y - hi.y) < t)) || (inY && (std::abs(p.x - lo.x) < t || std::abs(p.x - hi.x) < t));
    }
    static V2 mid(const Poly2& P) { return (P.lo + P.hi) * 0.5; }
    std::vector<V2> cornerPts(const RLoop& L) const { std::vector<V2> o; for (double s : cornersOf(L)) o.push_back(L.poly.at(s)); return o; }
    bool isOneOf(V2 p, const std::vector<V2>& v) const { for (V2 q : v) if (len(p - q) < t10() * 10) return true; return false; }
    bool inRegion(const Region& r, V2 p) const {
        if (!r.loops[0].poly.inside(p)) return false;
        for (size_t k = 1; k < r.loops.size(); ++k) if (r.loops[k].poly.inside(p)) return false;
        return true;
    }

    // --- chains: a patch side as pieces between the nodes on it ---
    // Along outline `loop` from a to b (dir +1 forward along its polyline, -1 backward, 0 the way through `hint`), or
    // with loop < 0 a straight line. Every node lying on the way is a T-junction: the side is split there and the
    // count solve makes the totals agree, so nothing has to be carried across the face.
    std::vector<Side> chain(const Region& r, V2 a, V2 b, int loop, int dir = 1, const V2* hint = nullptr) {
        std::vector<V2> pts{a};
        if (loop >= 0) {
            const RLoop& L = r.loops[loop];
            const double T = L.poly.total, sa = L.poly.project(a), sb = L.poly.project(b);
            double fwd = std::fmod(sb - sa + 2 * T, T); if (fwd < t10()) fwd = T; // a back to itself: the whole loop
            if (dir == 0) {
                dir = 1;
                if (hint) { const double sh = std::fmod(L.poly.project(*hint) - sa + 2 * T, T); if (sh > fwd) dir = -1; }
                else if (fwd > T / 2) dir = -1;
            }
            const double span = dir > 0 ? fwd : T - fwd;
            std::vector<std::pair<double, V2>> mids;
            for (V2 p : loopNodes(L)) {
                double s = std::fmod((L.poly.project(p) - sa) * dir + 2 * T, T);
                if (s > t10() && s < span - t10()) mids.push_back({s, p});
            }
            std::sort(mids.begin(), mids.end(), [](const auto& x, const auto& y) { return x.first < y.first; });
            for (auto& m : mids) pts.push_back(m.second);
        } else {
            const V2 d = b - a; const double l2 = dot(d, d);
            std::vector<std::pair<double, V2>> mids;
            auto consider = [&](V2 p) {
                const double t = dot(p - a, d) / std::max(l2, 1e-300);
                if (t <= 1e-9 || t >= 1 - 1e-9) return;
                if (len(a + d * t - p) > t10() * 10) return;
                for (auto& m : mids) if (len(m.second - p) < t10()) return;
                mids.push_back({t, p});
            };
            for (V2 p : r.extra) consider(p);
            for (const RLoop& L : r.loops) for (V2 p : loopNodes(L)) consider(p);
            std::sort(mids.begin(), mids.end(), [](const auto& x, const auto& y) { return x.first < y.first; });
            for (auto& m : mids) pts.push_back(m.second);
        }
        pts.push_back(b);
        std::vector<Side> out;
        for (size_t i = 0; i + 1 < pts.size(); ++i) out.push_back(side(r, pts[i], pts[i + 1], loop));
        return out;
    }
    void quad(const Region& r, std::vector<Quad2>& out, V2 c0, V2 c1, V2 c2, V2 c3, std::vector<Side> s0, std::vector<Side> s1, std::vector<Side> s2, std::vector<Side> s3) {
        (void)r;
        Quad2 q; q.c[0] = c0; q.c[1] = c1; q.c[2] = c2; q.c[3] = c3; q.s[0] = std::move(s0); q.s[1] = std::move(s1); q.s[2] = std::move(s2); q.s[3] = std::move(s3);
        out.push_back(std::move(q));
    }

    // --- patterns: each places only its own structural points (corners, and where rays from corners land) ---

    static std::vector<Side> reversed(std::vector<Side> v) { std::reverse(v.begin(), v.end()); for (Side& s : v) { std::swap(s.a, s.b); std::swap(s.ia, s.ib); std::swap(s.fa, s.fb); } return v; }
    // One side of a ring: a loop of the region, or a rectangle lo-hi (a cell or a box).
    struct Bound { int loop = -1; V2 lo, hi; };
    std::vector<V2> rectCorners(V2 lo, V2 hi) const { return {{lo.x, lo.y}, {hi.x, lo.y}, {hi.x, hi.y}, {lo.x, hi.y}}; }
    std::vector<V2> bCorners(const Region& r, const Bound& b) const { return b.loop >= 0 ? cornerPts(r.loops[b.loop]) : rectCorners(b.lo, b.hi); }
    bool bRay(const Region& r, const Bound& b, V2 c, V2 d, V2& hit) const { return b.loop >= 0 ? r.loops[b.loop].poly.ray(c, d, hit) : rectRay(b.lo, b.hi, c, d, hit); }
    bool bAdd(Region& r, const Bound& b, V2 p) { return b.loop >= 0 ? addOn(r.loops[b.loop], p) : place(r, p); }
    std::vector<V2> bNodes(const Region& r, const Bound& b) const {
        if (b.loop >= 0) return loopNodes(r.loops[b.loop]);
        std::vector<V2> v = rectCorners(b.lo, b.hi);
        for (V2 p : r.extra) if (onRect(p, b.lo, b.hi, t10())) v.push_back(p);
        for (const RLoop& L : r.loops) for (V2 p : loopNodes(L)) if (onRect(p, b.lo, b.hi, t10())) v.push_back(p);
        return v;
    }
    // From a to z the way round c through angle am (a rectangle's side turns at its corners).
    std::vector<Side> bChain(Region& r, const Bound& b, V2 a, V2 z, V2 c, double am) {
        if (b.loop >= 0) { V2 h; if (!r.loops[b.loop].poly.ray(c, {std::cos(am), std::sin(am)}, h)) h = (a + z) * 0.5; return chain(r, a, z, b.loop, 0, &h); }
        auto ang = [&](V2 p) { return std::atan2(p.y - c.y, p.x - c.x); };
        const double a0 = ang(a), a1 = a0 + std::fmod(ang(z) - a0 + 4 * kPi, 2 * kPi);
        std::vector<std::pair<double, V2>> cs;
        for (V2 q : rectCorners(b.lo, b.hi)) { double aq = ang(q); while (aq < a0) aq += 2 * kPi; if (aq > a0 + 1e-9 && aq < a1 - 1e-9) cs.push_back({aq, q}); }
        std::sort(cs.begin(), cs.end(), [](const auto& x, const auto& y) { return x.first < y.first; });
        std::vector<V2> path{a};
        for (auto& q : cs) path.push_back(q.second);
        path.push_back(z);
        std::vector<Side> out;
        for (size_t i = 0; i + 1 < path.size(); ++i) { auto part = chain(r, path[i], path[i + 1], -1); out.insert(out.end(), part.begin(), part.end()); }
        return out;
    }

    // A ring between outer bound o and inner bound i round c. Anchors are the corners on either side, each joined by
    // a ray to a point on the other; with none at all, four diagonal rays. One patch between each two neighbouring
    // anchors; any other node on its sides is a T-junction.
    bool ring(Region& r, V2 c, const Bound& o, const Bound& i, std::vector<Quad2>* out) {
        std::vector<V2> dirs;
        for (V2 p : bCorners(r, o)) dirs.push_back(p - c);
        for (V2 p : bCorners(r, i)) dirs.push_back(p - c);
        // An outer outline that isn't round about c (lobes with necks between) is also anchored at its necks: points
        // locally nearest c, so every radial line stays inside and each lobe gets its own patches.
        if (o.loop >= 0) {
            const Poly2& P = r.loops[o.loop].poly;
            const int n = 720;
            std::vector<double> dist(n);
            for (int k = 0; k < n; ++k) dist[k] = len(P.at(P.total * k / n) - c);
            double mean = 0; for (double v : dist) mean += v; mean /= n;
            for (int k = 0; k < n; ++k) {
                bool lowest = dist[k] < 0.92 * mean;
                for (int w = 1; w <= n / 24 && lowest; ++w) if (dist[(k + w) % n] < dist[k] || dist[(k + n - w) % n] < dist[k]) lowest = false;
                if (lowest) dirs.push_back(P.at(P.total * k / n) - c);
            }
        }
        if (dirs.empty()) for (V2 d : {V2{1, 1}, V2{-1, 1}, V2{-1, -1}, V2{1, -1}}) dirs.push_back(d);
        bool changed = false;
        std::vector<std::pair<V2, V2>> pairs;
        for (V2 d : dirs) {
            V2 po, pi;
            if (!bRay(r, o, c, d, po) || !bRay(r, i, c, d, pi)) { fail("a ray between two outlines missed: the inner one isn't star-shaped"); return false; }
            changed |= bAdd(r, o, po);
            changed |= bAdd(r, i, pi);
            pairs.push_back({po, pi});
        }
        if (changed || !out) return changed;
        auto snapTo = [&](V2 p, const std::vector<V2>& nodes) { V2 best = p; double bd = 1e300; for (V2 q : nodes) if (len(q - p) < bd) { bd = len(q - p); best = q; } return best; };
        const std::vector<V2> no = bNodes(r, o), ni = bNodes(r, i);
        for (auto& p : pairs) { p.first = snapTo(p.first, no); p.second = snapTo(p.second, ni); }
        auto ang = [&](V2 p) { return std::atan2(p.y - c.y, p.x - c.x); };
        std::sort(pairs.begin(), pairs.end(), [&](const auto& x, const auto& y) { return ang(x.first) < ang(y.first); });
        std::vector<std::pair<V2, V2>> uniq;
        for (auto& p : pairs) if (uniq.empty() || (len(uniq.back().first - p.first) > t10() && len(uniq.back().second - p.second) > t10())) uniq.push_back(p);
        while (uniq.size() > 1 && (len(uniq.front().first - uniq.back().first) < t10() || len(uniq.front().second - uniq.back().second) < t10())) uniq.pop_back();
        if (uniq.size() < 2) { fail("a ring with fewer than two anchors"); return false; }
        for (size_t k = 0; k < uniq.size(); ++k) {
            const auto& p0 = uniq[k];
            const auto& p1 = uniq[(k + 1) % uniq.size()];
            const double am = ang(p0.first) + std::fmod(ang(p1.first) - ang(p0.first) + 4 * kPi, 2 * kPi) / 2;
            quad(r, *out, p0.first, p1.first, p1.second, p0.second, bChain(r, o, p0.first, p1.first, c, am), chain(r, p1.first, p1.second, -1),
                 reversed(bChain(r, i, p0.second, p1.second, c, am)), chain(r, p0.second, p0.first, -1));
        }
        return false;
    }

    // A grid through the given x and y coordinates over lo-hi; keep(p) says which cells are kept.
    void grid(Region& r, V2 lo, V2 hi, std::vector<double> xs, std::vector<double> ys, const std::function<bool(V2)>& keep, std::vector<Quad2>* out, bool& changed) {
        xs.push_back(lo.x); xs.push_back(hi.x); ys.push_back(lo.y); ys.push_back(hi.y);
        auto uniq = [&](std::vector<double>& v) { std::sort(v.begin(), v.end()); std::vector<double> u; for (double x : v) if (x >= lo.x - 1e300 && (u.empty() || x - u.back() > t10())) u.push_back(x); v = u; };
        uniq(xs); uniq(ys);
        for (size_t i = 0; i + 1 < xs.size(); ++i)
            for (size_t j = 0; j + 1 < ys.size(); ++j) {
                const V2 a{xs[i], ys[j]}, b{xs[i + 1], ys[j]}, c{xs[i + 1], ys[j + 1]}, d{xs[i], ys[j + 1]};
                if (a.x < lo.x - t10() || c.x > hi.x + t10() || a.y < lo.y - t10() || c.y > hi.y + t10()) continue;
                if (!keep((a + c) * 0.5)) continue;
                for (V2 p : {a, b, c, d}) {
                    bool on = false;
                    for (const RLoop& L : r.loops) if (onLoop(L, p)) { changed |= addOn(L, p, 0); on = true; }
                    if (!on) changed |= addExtra(r, p);
                }
                if (out) quad(r, *out, a, b, c, d, chain(r, a, b, -1), chain(r, b, c, -1), chain(r, c, d, -1), chain(r, d, a, -1));
            }
    }

    struct Cell { V2 lo, hi; int hole; };
    bool cells(const Region& r, V2 lo, V2 hi, std::vector<int> holes, std::vector<Cell>& out) {
        if (holes.size() == 1) { out.push_back({lo, hi, holes[0]}); return true; }
        for (int axis = 0; axis < 2; ++axis) {
            auto key = [&](int k, bool high) { const Poly2& L = r.loops[k].poly; return axis == 0 ? (high ? L.hi.x : L.lo.x) : (high ? L.hi.y : L.lo.y); };
            std::sort(holes.begin(), holes.end(), [&](int a, int b) { return key(a, false) < key(b, false); });
            double bestCut = 0, bestScore = 1e300; size_t bestK = 0;
            double reach = -1e300;
            for (size_t k = 0; k + 1 < holes.size(); ++k) {
                reach = std::max(reach, key(holes[k], true));
                const double nx = key(holes[k + 1], false);
                if (nx <= reach) continue;
                const double cut = (reach + nx) / 2, m = axis == 0 ? (lo.x + hi.x) / 2 : (lo.y + hi.y) / 2;
                if (std::abs(cut - m) < bestScore) { bestScore = std::abs(cut - m); bestCut = cut; bestK = k; }
            }
            if (bestScore == 1e300) continue;
            std::vector<int> a(holes.begin(), holes.begin() + bestK + 1), b(holes.begin() + bestK + 1, holes.end());
            V2 hiA = hi, loB = lo;
            if (axis == 0) { hiA.x = bestCut; loB.x = bestCut; } else { hiA.y = bestCut; loB.y = bestCut; }
            return cells(r, lo, hiA, a, out) && cells(r, loB, hi, b, out);
        }
        return false;
    }
    // Curved faces put a box round a hole whose cell is much bigger, gridded outside, so a pipe's columns run straight
    // past it. Flat faces keep spokes from the cell's corners.
    void cellBox(const Region& r, const Cell& c, V2& lo, V2& hi) const {
        const Poly2& H = r.loops[c.hole].poly;
        const V2 hs = H.hi - H.lo;
        const double m = 0.35 * std::min(hs.x, hs.y);
        lo = {std::max(c.lo.x, H.lo.x - m), std::max(c.lo.y, H.lo.y - m)};
        hi = {std::min(c.hi.x, H.hi.x + m), std::min(c.hi.y, H.hi.y + m)};
        const bool big = (c.hi.x - c.lo.x) > 2.5 * (hi.x - lo.x) || (c.hi.y - c.lo.y) > 2.5 * (hi.y - lo.y);
        if (!big || doms[r.dom].s->GetType() == GeomAbs_Plane) { lo = c.lo; hi = c.hi; }
    }

    // Three corners: three quads round a 3-pole, each side split at its middle.
    bool yPattern(Region& r, const std::vector<double>& oc, std::vector<Quad2>* out) {
        RLoop& L = r.loops[0];
        std::array<double, 3> sc, sl;
        for (int k = 0; k < 3; ++k) sc[k] = oc[k];
        for (int k = 0; k < 3; ++k) sl[k] = L.poly.wrap(sc[(k + 1) % 3] - sc[k]);
        bool changed = false;
        std::array<V2, 3> M, C3;
        for (int k = 0; k < 3; ++k) { const V2 p = L.poly.at(sc[k] + sl[k] / 2); changed |= addOn(L, p); C3[k] = L.poly.at(sc[k]); }
        if (changed || !out) return changed;
        const std::vector<V2> nodes = loopNodes(L);
        for (int k = 0; k < 3; ++k) { const V2 p = L.poly.at(sc[k] + sl[k] / 2); double bd = 1e300; for (V2 q : nodes) if (len(q - p) < bd) { bd = len(q - p); M[k] = q; } }
        const V2 C = (M[0] + M[1] + M[2]) * (1.0 / 3);
        for (int k = 0; k < 3; ++k) {
            const int km = (k + 2) % 3;
            quad(r, *out, C3[k], M[k], C, M[km], chain(r, C3[k], M[k], 0, 1), chain(r, M[k], C, -1), chain(r, C, M[km], -1), chain(r, M[km], C3[k], 0, 1));
        }
        return false;
    }

    bool layoutRegion(int ri, std::vector<Quad2>* out) {
        Region& r = regions[ri];
        RLoop& outer = r.loops[0];
        const bool flat = doms[r.dom].s->GetType() == GeomAbs_Plane;
        std::vector<int> foreign, rect;
        for (size_t k = 1; k < r.loops.size(); ++k) (rectilinear(r.loops[k]) ? rect : foreign).push_back((int)k);
        const bool outerRect = rectilinear(outer);
        const std::vector<double> oc = cornersOf(outer);
        bool changed = false;
        // Every corner is a node (a rounded corner's middle isn't one until now).
        for (const RLoop& L : r.loops) for (double s : cornersOf(L)) changed |= addOn(L, L.poly.at(s), 0);
        if (changed) return true;
        // Rectilinear in its domain: a grid through every node, so columns run straight across. On a curved face with
        // just four corners (a fillet's strip, a plain pipe wall) lines carried along would turn corners into the next
        // faces, so those stay one patch below.
        if (outerRect && foreign.empty() && (flat || oc.size() > 4 || r.loops.size() > 1)) {
            std::vector<double> xs, ys;
            for (const RLoop& L : r.loops) for (V2 p : loopNodes(L)) { xs.push_back(p.x); ys.push_back(p.y); }
            grid(r, outer.poly.lo, outer.poly.hi, xs, ys, [&](V2 p) { return inRegion(r, p); }, out, changed);
            return changed;
        }
        if (r.loops.size() == 1 && oc.size() == 4) { // four corners: one patch, whatever lies on its sides
            if (!out) return false;
            std::array<V2, 4> c; for (int k = 0; k < 4; ++k) c[k] = outer.poly.at(oc[k]);
            quad(r, *out, c[0], c[1], c[2], c[3], chain(r, c[0], c[1], 0, 1), chain(r, c[1], c[2], 0, 1), chain(r, c[2], c[3], 0, 1), chain(r, c[3], c[0], 0, 1));
            return false;
        }
        if (r.loops.size() == 1 && oc.size() == 3) return yPattern(r, oc, out);
        if (outerRect && foreign.empty()) { // rectilinear outlines: a grid through the corners' coordinates
            std::vector<double> xs, ys;
            for (const RLoop& L : r.loops) for (V2 p : cornerPts(L)) { xs.push_back(p.x); ys.push_back(p.y); }
            grid(r, outer.poly.lo, outer.poly.hi, xs, ys, [&](V2 p) { return inRegion(r, p); }, out, changed);
            return changed;
        }
        if (outerRect && oc.size() == 4 && rect.empty() && !foreign.empty()) { // holes in a rectangle: a cell each
            std::vector<Cell> cs;
            if (!cells(r, outer.poly.lo, outer.poly.hi, foreign, cs)) { fail("holes whose boxes overlap both ways"); return false; }
            for (const Cell& c : cs) {
                for (V2 p : {V2{c.lo.x, c.lo.y}, V2{c.hi.x, c.lo.y}, V2{c.hi.x, c.hi.y}, V2{c.lo.x, c.hi.y}}) changed |= place(r, p);
                V2 blo, bhi; cellBox(r, c, blo, bhi);
                const bool boxed = blo.x != c.lo.x || blo.y != c.lo.y || bhi.x != c.hi.x || bhi.y != c.hi.y;
                if (boxed) grid(r, c.lo, c.hi, {blo.x, bhi.x}, {blo.y, bhi.y}, [&](V2 p) { return !(p.x > blo.x && p.x < bhi.x && p.y > blo.y && p.y < bhi.y); }, out && !changed ? out : nullptr, changed);
                changed |= ring(r, mid(r.loops[c.hole].poly), Bound{-1, blo, bhi}, Bound{c.hole, {}, {}}, nullptr);
            }
            if (out && !changed) for (const Cell& c : cs) { V2 blo, bhi; cellBox(r, c, blo, bhi); ring(r, mid(r.loops[c.hole].poly), Bound{-1, blo, bhi}, Bound{c.hole, {}, {}}, out); }
            return changed;
        }
        if (r.loops.size() == 1) { // a round or slanted outline alone: a box in the middle, a ring round it
            const V2 c = mid(outer.poly), half = (outer.poly.hi - outer.poly.lo) * 0.5;
            const double m = 0.5 * std::min(half.x, half.y);
            const V2 lo{c.x - half.x + m, c.y - half.y + m}, hi{c.x + half.x - m, c.y + half.y - m};
            for (V2 p : {V2{lo.x, lo.y}, V2{hi.x, lo.y}, V2{hi.x, hi.y}, V2{lo.x, hi.y}}) changed |= addExtra(r, p);
            changed |= ring(r, c, Bound{0, {}, {}}, Bound{-1, lo, hi}, nullptr);
            if (changed || !out) return changed;
            ring(r, c, Bound{0, {}, {}}, Bound{-1, lo, hi}, out);
            quad(r, *out, {lo.x, lo.y}, {hi.x, lo.y}, {hi.x, hi.y}, {lo.x, hi.y}, chain(r, {lo.x, lo.y}, {hi.x, lo.y}, -1), chain(r, {hi.x, lo.y}, {hi.x, hi.y}, -1), chain(r, {hi.x, hi.y}, {lo.x, hi.y}, -1), chain(r, {lo.x, hi.y}, {lo.x, lo.y}, -1));
            return false;
        }
        if (r.loops.size() == 2 && foreign.size() == 1) return ring(r, mid(r.loops[1].poly), Bound{0, {}, {}}, Bound{1, {}, {}}, out); // a ring between two outlines
        fail("a face this prototype has no pattern for (" + std::to_string(oc.size()) + " corners, " + std::to_string(r.loops.size() - 1) + " holes, on a " +
             std::string(flat ? "plane" : doms[r.dom].s->GetType() == GeomAbs_Cylinder ? "cylinder" : "curved face") + ")");
        return false;
    }

    // --- patches, the count solve, the mesh ---
    std::string rkey(int dom, V2 p) const {
        char b[96];
        std::snprintf(b, sizeof b, "%d:%lld,%lld", dom, (long long)std::llround(p.x / t10()), (long long)std::llround(p.y / t10()));
        return b;
    }
    std::string sideKey(const Side& s, int dom) const {
        if (s.kind == 1) return "A" + std::to_string(s.atom) + ":" + std::to_string(std::min(s.ia, s.ib)) + "-" + std::to_string(std::max(s.ia, s.ib));
        std::string a = rkey(dom, s.a), b = rkey(dom, s.b);
        if (b < a) std::swap(a, b);
        return "L" + a + "|" + b;
    }
    std::vector<double> pieceF(const Side& s, int n) const {
        std::vector<double> f;
        for (int k = 0; k <= n; ++k) {
            double x = s.fa + (s.fb - s.fa) * k / n;
            if (atoms[s.atom].closed) { if (x < -1e-12) x += 1; else if (x > 1 + 1e-12) x -= 1; }
            f.push_back(x);
        }
        return f;
    }
    double sideTarget(const Side& s) const {
        if (s.kind != 1) return 1;
        return std::max(1.0, turning(s.atom, std::min(s.fa, s.fb), std::max(s.fa, s.fb)) * atoms[s.atom].sides / (2 * kPi));
    }

    void makePatches() {
        for (size_t ri = 0; ri < regions.size() && !failed; ++ri) {
            std::vector<Quad2> qs;
            layoutRegion((int)ri, &qs);
            // Every patch must sit inside its face: corners on or in it, middle strictly inside. A pattern that put a
            // patch outside (a box off-centre in a concave face) is reported, never meshed into flaps.
            {
                const Region& r = regions[ri];
                auto within = [&](V2 p, bool strict) {
                    if (inRegion(r, p)) return true;
                    if (strict) return false;
                    for (const RLoop& L : r.loops) if (L.poly.dist(p) < t10() * 100) return true;
                    return false;
                };
                for (const Quad2& q : qs) {
                    bool ok = true;
                    for (int k = 0; k < 4; ++k) if (!within(q.c[k], false)) ok = false;
                    for (int k = 0; k < 4 && ok; ++k) for (const Side& s : q.s[k]) if (s.kind == 0) // straight sides run inside
                        for (int t = 1; t < 8 && ok; ++t) if (!within(s.a + (s.b - s.a) * (t / 8.0), false)) ok = false;
                    // The patch's own middle: the Coons blend at (1/2, 1/2) of its sides' middles (along curved sides)
                    // and its corners, which is where the mesh will put it.
                    std::array<V2, 4> sm;
                    for (int k = 0; k < 4; ++k) {
                        const std::vector<Side>& ch = q.s[k];
                        const Side& s = ch[ch.size() / 2];
                        double f = (s.fa + s.fb) / 2;
                        if (s.kind == 1 && atoms[s.atom].closed) { if (f < 0) f += 1; else if (f > 1) f -= 1; }
                        sm[k] = s.kind == 1 && s.use ? s.use->at(f) : (s.a + s.b) * 0.5;
                    }
                    const V2 m = (sm[0] + sm[1] + sm[2] + sm[3]) * 0.5 - (q.c[0] + q.c[1] + q.c[2] + q.c[3]) * 0.25;
                    if (!within(m, true)) ok = false;
                    if (!ok) {
                        if (const char* dir = std::getenv("ANVIL_LAYOUTBMP")) drawRegion(r, qs, std::string(dir) + "/face" + std::to_string(r.dom) + ".bmp");
                        const GeomAbs_SurfaceType t = doms[r.dom].s->GetType();
                        fail(std::string("a patch outside its face (a ") + (t == GeomAbs_Plane ? "flat" : t == GeomAbs_Cylinder ? "cylinder" : t == GeomAbs_Cone ? "cone" : "curved") + " face with " +
                             std::to_string(cornersOf(r.loops[0]).size()) + " corners and " + std::to_string(r.loops.size() - 1) + " holes)");
                        break;
                    }
                }
            }
            const int di = regions[ri].dom;
            for (const Quad2& q : qs) {
                Patch p;
                p.dom = di; p.region = (int)ri;
                for (int k = 0; k < 4; ++k)
                    for (const Side& s : q.s[k]) {
                        Seg g;
                        g.key = sideKey(s, di);
                        g.target = sideTarget(s);
                        g.edge = s.kind == 1;
                        if (s.kind == 1) {
                            const Use u = *s.use;
                            g.s2 = [this, s, u](int n) { std::vector<V2> o; for (double f : pieceF(s, n)) o.push_back(u.at(f)); return o; };
                            g.s3 = [this, s](int n) { std::vector<V3> o; for (double f : pieceF(s, n)) o.push_back(eval(s.atom, f)); return o; };
                        } else {
                            g.s2 = [s](int n) { std::vector<V2> o; for (int j = 0; j <= n; ++j) o.push_back(s.a + (s.b - s.a) * ((double)j / n)); return o; };
                            g.s3 = [this, s, di](int n) { std::vector<V3> o; for (int j = 0; j <= n; ++j) o.push_back(doms[di].map(j == 0 ? s.a : j == n ? s.b : s.a + (s.b - s.a) * ((double)j / n))); return o; };
                        }
                        const std::vector<V3> e = g.s3(8);
                        for (size_t j = 1; j < e.size(); ++j) g.length += len3(e[j] - e[j - 1]);
                        p.chain[k].push_back(g);
                    }
                patches.push_back(p);
            }
        }
    }

    // Every segment's count at once: each patch's opposite sides must add up the same. Counts start at what each
    // segment asks for (a curve its share of the sides, anything straight one) and only grow: a short side gets one more
    // where its segment is coarsest, until every patch agrees. A loop of patches that can never agree is reported.
    std::map<std::string, int> solveCounts() {
        // Variables: one count per segment. Constraints: per patch, chain k minus chain k+2 sums to zero.
        std::map<std::string, int> idx;
        std::vector<double> target, length; std::vector<bool> curved;
        for (const Patch& p : patches) for (const auto& ch : p.chain) for (const Seg& g : ch)
            if (!idx.count(g.key)) { idx[g.key] = (int)target.size(); target.push_back(std::max(1.0, g.target)); length.push_back(std::max(g.length, 1e-12)); curved.push_back(g.target > 1.0001); }
        const int nv = (int)target.size();
        std::vector<std::vector<std::pair<int, int>>> rows;
        for (const Patch& p : patches)
            for (int k = 0; k < 2; ++k) {
                std::map<int, int> c;
                for (const Seg& g : p.chain[k]) c[idx[g.key]] += 1;
                for (const Seg& g : p.chain[k + 2]) c[idx[g.key]] -= 1;
                std::vector<std::pair<int, int>> row;
                for (auto& [j, v] : c) if (v) row.push_back({j, v});
                if (row.size() == 1 && std::getenv("ANVIL_LAYOUTDEBUG")) {
                    std::printf("    patch on dom %d forces a piece to nothing: sides %d/%d:", p.dom, k, k + 2);
                    for (const Seg& g : p.chain[k]) std::printf(" %s", g.key.c_str());
                    std::printf(" |");
                    for (const Seg& g : p.chain[k + 2]) std::printf(" %s", g.key.c_str());
                    std::printf("\n");
                }
                if (!row.empty()) rows.push_back(row);
            }
        // The closest real counts to the targets that satisfy every row (weighted: curves keep theirs, long straight
        // segments give first), by repeated projection onto each row, kept at least one.
        double meanLen = 0; for (double l : length) meanLen += l; meanLen /= std::max(1, nv);
        std::vector<double> w(nv), x = target;
        // A curve's count is its shape (fewer and it goes faceted), a straight piece's only a minimum: curves hold.
        for (int j = 0; j < nv; ++j) w[j] = curved[j] ? 50.0 : 1.0;
        (void)meanLen;
        // Straight pieces sharing a patch side with others ask for counts in proportion to their length, weakly: the
        // side is then divided evenly, and the lines across it don't slant (in a thin bent strip, a slanting line
        // leaves the face). The step is the curves' typical one.
        {
            std::vector<double> steps;
            for (int j = 0; j < nv; ++j) if (curved[j]) steps.push_back(length[j] / target[j]);
            std::sort(steps.begin(), steps.end());
            const double step = steps.empty() ? size / 6 : std::max(steps[steps.size() / 2], size / 40);
            std::set<int> shared;
            for (const Patch& p : patches) for (const auto& ch : p.chain) if (ch.size() > 1) for (const Seg& g : ch) shared.insert(idx[g.key]);
            for (int j : shared) if (!curved[j]) { x[j] = target[j] = std::max(1.0, length[j] / step); w[j] = 0.2; }
        }
        for (int sweep = 0; sweep < 5000; ++sweep) {
            double worst = 0;
            for (const auto& row : rows) {
                double r = 0, den = 0;
                for (auto [j, c] : row) { r += c * x[j]; den += c * c / w[j]; }
                worst = std::max(worst, std::abs(r));
                if (std::abs(r) < 1e-12) continue;
                for (auto [j, c] : row) x[j] -= r * c / w[j] / den;
            }
            for (double& v : x) v = std::max(v, 1.0);
            if (worst < 1e-7) break;
        }
        // Whole numbers, exactly: eliminate the rows, each solved for one segment (a straight, long one by preference,
        // as it gives most easily) with a unit coefficient, so every dependent is a whole-number combination of the
        // free segments. The free ones are rounded from the real answer; the dependents follow; one below one raises a
        // free segment that feeds it.
        std::vector<std::vector<int>> M;
        for (const auto& row : rows) { std::vector<int> r(nv, 0); for (auto [j, c] : row) r[j] = c; M.push_back(r); }
        std::vector<int> pivotRow(nv, -1);
        auto gcdRow = [&](std::vector<int>& row) { int g = 0; for (int v : row) g = std::gcd(g, std::abs(v)); if (g > 1) for (int& v : row) v /= g; };
        for (size_t r = 0; r < M.size(); ++r) {
            gcdRow(M[r]);
            int pj = -1; double best = -1;
            for (int j = 0; j < nv; ++j) {
                if (!M[r][j] || pivotRow[j] >= 0) continue;
                // A unit coefficient first (the dependent is then whole by itself), then a straight, long segment.
                // ... then the most slack (the largest real count), so rounding the others can't push it below one.
                const double sc = (std::abs(M[r][j]) == 1 ? 1e12 : 0) - std::abs(M[r][j]) * 1e9 + x[j] * 1e3 + (curved[j] ? 0 : 1);
                if (sc > best) { best = sc; pj = j; }
            }
            if (pj < 0) continue; // a row the others already imply
            if (M[r][pj] < 0) for (int& v : M[r]) v = -v;
            for (size_t k = 0; k < M.size(); ++k) { // eliminate without fractions: scale the other row by the pivot
                if (k == r || !M[k][pj]) continue;
                const int f = M[k][pj], p = M[r][pj];
                for (int j = 0; j < nv; ++j) M[k][j] = M[k][j] * p - f * M[r][j];
                gcdRow(M[k]);
            }
            pivotRow[pj] = (int)r;
        }
        std::vector<int> n(nv);
        for (int j = 0; j < nv; ++j) if (pivotRow[j] < 0) n[j] = std::max(1, (int)std::lround(x[j]));
        for (int step = 0; step < 100000; ++step) {
            int low = -1;
            for (int j = 0; j < nv && low < 0; ++j) {
                if (pivotRow[j] < 0) continue;
                const std::vector<int>& row = M[pivotRow[j]];
                long long v = 0;
                for (int k = 0; k < nv; ++k) if (k != j && row[k]) v -= (long long)row[k] * n[k];
                if (v % row[j]) { // a parity: move a free segment whose coefficient isn't a multiple
                    int pick = -1; double best = -1;
                    for (int k = 0; k < nv; ++k) if (k != j && pivotRow[k] < 0 && row[k] % row[j]) { const double sc = (curved[k] ? 0 : 1e6) + length[k]; if (sc > best) { best = sc; pick = k; } }
                    if (pick < 0) { fail("the counts' parity can't be met"); return {}; }
                    ++n[pick];
                    low = -2;
                    break;
                }
                n[j] = (int)(v / row[j]);
                if (n[j] < 1) low = j;
            }
            if (low == -2) continue;
            if (low < 0) {
                std::map<std::string, int> out;
                for (auto& [k, j] : idx) out[k] = n[j];
                if (std::getenv("ANVIL_LAYOUTDEBUG")) {
                    double rres = 0; for (const auto& row : rows) { double s = 0; for (auto [j, c] : row) s += c * x[j]; rres = std::max(rres, std::abs(s)); }
                    std::printf("    count solve: real answer off by %.3g; curves far from their share:", rres);
                    for (auto& [k, j] : idx) if (curved[j] && (n[j] < 0.6 * target[j] || n[j] > 1.7 * target[j] + 1)) std::printf(" %s %.1f->%.1f->%d", k.c_str(), target[j], x[j], n[j]);
                    std::printf("\n");
                }
                return out;
            }
            // Raise the free segment that adds most to it (negative coefficient), the most straight and longest first.
            int pick = -1; double best = -1;
            for (int k = 0; k < nv; ++k) if (pivotRow[k] < 0 && M[pivotRow[low]][k] < 0) { const double sc = (curved[k] ? 0 : 1e6) + length[k]; if (sc > best) { best = sc; pick = k; } }
            if (pick < 0) {
                if (std::getenv("ANVIL_LAYOUTDEBUG")) {
                    std::string name; for (auto& [k, j] : idx) if (j == low) name = k;
                    std::printf("    count of %s is %d and nothing can raise it; its row:", name.c_str(), n[low]);
                    for (int k = 0; k < nv; ++k) if (M[pivotRow[low]][k]) { std::string nk; for (auto& [kk, jj] : idx) if (jj == k) nk = kk; std::printf(" %+d*%s(%d)", M[pivotRow[low]][k], nk.c_str(), n[k]); }
                    std::printf("\n");
                }
                break;
            }
            ++n[pick];
        }
        if (std::getenv("ANVIL_LAYOUTDEBUG")) {
            int free = 0, dep = 0, big = 0; for (int j = 0; j < nv; ++j) { if (pivotRow[j] < 0) ++free; else { ++dep; if (n[j] > 1000 || n[j] < -1000) ++big; } } (void)big;
            std::printf("    count solve gave up: %d free, %d dependent, %d far off; non-unit pivots:", free, dep, big);
            for (int j = 0; j < nv; ++j) if (pivotRow[j] >= 0 && M[pivotRow[j]][j] != 1) std::printf(" %d", M[pivotRow[j]][j]);
            std::printf("\n");
        }
        if (std::getenv("ANVIL_LAYOUTDEBUG"))
            for (const Patch& p : patches)
                for (int k = 0; k < 2; ++k) {
                    int sa = 0, sb = 0;
                    for (const Seg& g : p.chain[k]) sa += n[idx[g.key]];
                    for (const Seg& g : p.chain[k + 2]) sb += n[idx[g.key]];
                    if (sa == sb) continue;
                    std::printf("    disagreeing patch on dom %d, sides %d/%d:", p.dom, k, k + 2);
                    for (const Seg& g : p.chain[k]) std::printf(" %s=%d", g.key.c_str(), n[idx[g.key]]);
                    std::printf("  |");
                    for (const Seg& g : p.chain[k + 2]) std::printf(" %s=%d", g.key.c_str(), n[idx[g.key]]);
                    std::printf("\n");
                }
        fail("the patches' counts can't all be at least one: some patch is squeezed to nothing");
        return {};
    }

    GameMesh mesh() {
        GameMesh m;
        const std::map<std::string, int> count = solveCounts();
        if (failed) return m;
        rep.chords = (int)count.size();
        rep.patches = (int)patches.size();
        FaceStat fs; fs.id = "layout"; fs.root = "layout"; fs.material = defaultMaterial(); m.faces.push_back(fs);
        checkPoints.clear();
        auto coons2 = [](const std::vector<V2>& b, const std::vector<V2>& rr, const std::vector<V2>& t, const std::vector<V2>& l, int nu, int nv, int i, int j) {
            const double u = (double)i / nu, v = (double)j / nv;
            return b[i] * (1 - v) + t[nu - i] * v + l[nv - j] * (1 - u) + rr[j] * u - (b[0] * ((1 - u) * (1 - v)) + b[nu] * (u * (1 - v)) + rr[nv] * (u * v) + t[nu] * ((1 - u) * v));
        };
        // A patch's points in its domain: the sides as given, the inside a Coons blend, then smoothed (each point to
        // the average of its four neighbours, repeatedly): a discrete harmonic fill, which follows a thin bent strip
        // where a straight blend would cut across and leave it. The sides never move, so neighbours still weld.
        auto fill = [&](const std::vector<V2>& b, const std::vector<V2>& rr, const std::vector<V2>& tt, const std::vector<V2>& l, int nu, int nv) {
            std::vector<V2> g((nu + 1) * (nv + 1));
            auto at = [&](int i, int j) -> V2& { return g[j * (nu + 1) + i]; };
            for (int j = 0; j <= nv; ++j)
                for (int i = 0; i <= nu; ++i) {
                    if (j == 0) at(i, j) = b[i]; else if (i == nu) at(i, j) = rr[j]; else if (j == nv) at(i, j) = tt[nu - i]; else if (i == 0) at(i, j) = l[nv - j];
                    else at(i, j) = coons2(b, rr, tt, l, nu, nv, i, j);
                }
            if (nu > 1 && nv > 1)
                for (int it = 0; it < 4 * std::max(nu, nv) + 20; ++it)
                    for (int j = 1; j < nv; ++j)
                        for (int i = 1; i < nu; ++i) at(i, j) = (at(i - 1, j) + at(i + 1, j) + at(i, j - 1) + at(i, j + 1)) * 0.25;
            return g;
        };
        // A chain's points: its segments one after another, each at its count (times mul).
        auto sample2 = [&](const std::vector<Seg>& ch, int mul) { std::vector<V2> o; for (const Seg& g : ch) { auto s = g.s2(count.at(g.key) * mul); o.insert(o.end(), o.empty() ? s.begin() : s.begin() + 1, s.end()); } return o; };
        auto sample3 = [&](const std::vector<Seg>& ch, int mul) { std::vector<V3> o; for (const Seg& g : ch) { auto s = g.s3(count.at(g.key) * mul); o.insert(o.end(), o.empty() ? s.begin() : s.begin() + 1, s.end()); } return o; };
        for (const Patch& p : patches) {
            const Dom& d = doms[p.dom];
            {
                const std::vector<V2> a0 = sample2(p.chain[0], 2), a1 = sample2(p.chain[1], 2), a2 = sample2(p.chain[2], 2), a3 = sample2(p.chain[3], 2);
                const int cu = (int)a0.size() - 1, cv = (int)a1.size() - 1;
                const std::vector<V2> gc = fill(a0, a1, a2, a3, cu, cv);
                for (int j = 1; j < cv; ++j) for (int i = 1; i < cu; ++i) { const V2 q = gc[j * (cu + 1) + i]; checkPoints.push_back(d.map(q)); checkWhere.push_back({p.region, q}); }
            }
            const std::vector<V2> b0 = sample2(p.chain[0], 1), b1 = sample2(p.chain[1], 1), b2 = sample2(p.chain[2], 1), b3 = sample2(p.chain[3], 1);
            std::vector<V3> e0 = sample3(p.chain[0], 1), e1 = sample3(p.chain[1], 1), e2 = sample3(p.chain[2], 1), e3 = sample3(p.chain[3], 1);
            const int nu = (int)b0.size() - 1, nv = (int)b1.size() - 1;
            if ((int)b2.size() - 1 != nu || (int)b3.size() - 1 != nv) { fail("a patch whose opposite sides still disagree"); return m; }
            { // corners from an edge's exact point wherever a side there runs along an edge, so faces weld exactly
                std::array<std::vector<V3>*, 4> e{&e0, &e1, &e2, &e3};
                for (int k = 0; k < 4; ++k) {
                    std::vector<V3>& outv = *e[k];
                    std::vector<V3>& inv = *e[(k + 3) % 4];
                    const bool outEdge = p.chain[k].front().edge, inEdge = p.chain[(k + 3) % 4].back().edge;
                    if (outEdge && !inEdge) inv.back() = outv.front();
                    else if (inEdge && !outEdge) outv.front() = inv.back();
                }
            }
            const std::vector<V2> gm = fill(b0, b1, b2, b3, nu, nv);
            const uint32_t base = (uint32_t)m.verts.size();
            for (int j = 0; j <= nv; ++j)
                for (int i = 0; i <= nu; ++i) {
                    V2 q2; V3 q;
                    if (j == 0) { q2 = b0[i]; q = e0[i]; }
                    else if (i == nu) { q2 = b1[j]; q = e1[j]; }
                    else if (j == nv) { q2 = b2[nu - i]; q = e2[nu - i]; }
                    else if (i == 0) { q2 = b3[nv - j]; q = e3[nv - j]; }
                    else { q2 = gm[j * (nu + 1) + i]; q = d.map(q2); }
                    const V3 nn = d.normal(q2);
                    Vert v{};
                    v.p[0] = q.x; v.p[1] = q.y; v.p[2] = q.z;
                    v.n[0] = nn.x; v.n[1] = nn.y; v.n[2] = nn.z;
                    m.verts.push_back(v);
                }
            for (int j = 0; j < nv; ++j)
                for (int i = 0; i < nu; ++i) {
                    Poly poly;
                    poly.v = {base + (uint32_t)(j * (nu + 1) + i), base + (uint32_t)(j * (nu + 1) + i + 1), base + (uint32_t)((j + 1) * (nu + 1) + i + 1), base + (uint32_t)((j + 1) * (nu + 1) + i)};
                    V3 nw{}, ns{};
                    for (int k = 0; k < 4; ++k) {
                        const Vert& a = m.verts[poly.v[k]]; const Vert& b = m.verts[poly.v[(k + 1) % 4]];
                        nw = nw + cross3({a.p[0], a.p[1], a.p[2]}, {b.p[0], b.p[1], b.p[2]});
                        ns = ns + V3{a.n[0], a.n[1], a.n[2]};
                    }
                    if (dot3(nw, ns) < 0) std::reverse(poly.v.begin(), poly.v.end());
                    { // a quad whose middle lies far off the surface for its size cuts through the part: too coarse there
                        auto at2 = [&](int ii, int jj) { return gm[jj * (nu + 1) + ii]; };
                        const V2 c2 = (at2(i, j) + at2(i + 1, j) + at2(i + 1, j + 1) + at2(i, j + 1)) * 0.25;
                        V3 c3{}; double diag = 0;
                        for (int k = 0; k < 4; ++k) { const Vert& a = m.verts[poly.v[k]]; c3 = c3 + V3{a.p[0], a.p[1], a.p[2]} * 0.25; }
                        for (int k = 0; k < 2; ++k) { const Vert& a = m.verts[poly.v[k]]; const Vert& b = m.verts[poly.v[k + 2]]; diag = std::max(diag, len3(V3{a.p[0] - b.p[0], a.p[1] - b.p[1], a.p[2] - b.p[2]})); }
                        if (len3(d.map(c2) - c3) > 0.2 * diag) ++rep.coarse;
                    }
                    poly.n = 4; poly.face = 0;
                    m.polys.push_back(poly);
                    m.idx.insert(m.idx.end(), {poly.v[0], poly.v[1], poly.v[2], poly.v[0], poly.v[2], poly.v[3]});
                    m.triFace.insert(m.triFace.end(), {0, 0});
                    m.triIsland.insert(m.triIsland.end(), {-1, -1});
                    m.triCell.insert(m.triCell.end(), {-1, -1});
                }
        }
        m.pxPerMeter = part.pxPerMeter;
        m.ok = true;
        return m;
    }

};

void stats(const GameMesh& m, LayoutReport& rep) {
    std::map<std::array<long long, 3>, int> weld;
    std::vector<int> map(m.verts.size());
    for (size_t i = 0; i < m.verts.size(); ++i) {
        const std::array<long long, 3> k{std::llround(m.verts[i].p[0] * 1e6), std::llround(m.verts[i].p[1] * 1e6), std::llround(m.verts[i].p[2] * 1e6)};
        auto it = weld.find(k);
        map[i] = it == weld.end() ? (weld[k] = (int)weld.size()) : it->second;
    }
    std::map<std::pair<int, int>, int> edges;
    for (const Poly& p : m.polys) for (int k = 0; k < p.n; ++k) { int a = map[p.v[k]], b = map[p.v[(k + 1) % p.n]]; if (a > b) std::swap(a, b); if (a != b) edges[{a, b}]++; }
    std::vector<int> val(weld.size(), 0);
    std::vector<V3> wp(weld.size());
    for (auto& [k, i] : weld) wp[i] = {k[0] * 1e-3, k[1] * 1e-3, k[2] * 1e-3};
    for (auto& [e, n] : edges) {
        if (n != 2) { rep.openEdges++; if (std::getenv("ANVIL_LAYOUTDEBUG") && rep.openEdges <= 6) std::printf("    open edge (%d uses): (%.3f %.3f %.3f) - (%.3f %.3f %.3f) mm\n", n, wp[e.first].x, wp[e.first].y, wp[e.first].z, wp[e.second].x, wp[e.second].y, wp[e.second].z); }
        val[e.first]++; val[e.second]++;
    }
    int sum = 0;
    for (int v : val) { rep.valence[v]++; rep.poleSum += std::abs(4 - v); sum += 4 - v; }
    rep.poleNeed = std::abs(sum);
    rep.quads = (int)m.polys.size();
    rep.verts = (int)weld.size();
    // Irregular points as a modeller counts them: round each point, the quads between two sharp edges (more than 30
    // degrees between their normals) should number that sector's angle / 90 degrees, at least one.
    auto P = [&](uint32_t i) { return V3{m.verts[i].p[0], m.verts[i].p[1], m.verts[i].p[2]}; };
    std::vector<V3> qn(m.polys.size());
    for (size_t q = 0; q < m.polys.size(); ++q) { const Poly& p = m.polys[q]; qn[q] = unit(cross3(P(p.v[2]) - P(p.v[0]), P(p.v[3]) - P(p.v[1]))); }
    std::vector<std::vector<std::pair<int, int>>> around(weld.size());
    for (size_t q = 0; q < m.polys.size(); ++q) for (int k = 0; k < m.polys[q].n; ++k) around[map[m.polys[q].v[k]]].push_back({(int)q, k});
    for (size_t v = 0; v < around.size(); ++v) {
        const auto& qs = around[v];
        std::vector<int> group(qs.size());
        for (size_t i = 0; i < qs.size(); ++i) group[i] = (int)i;
        std::function<int(int)> g = [&](int a) { while (group[a] != a) a = group[a] = group[group[a]]; return a; };
        auto edgeOf = [&](int qi, int corner, int dir) { const Poly& p = m.polys[qs[qi].first]; return map[p.v[(corner + dir + p.n) % p.n]]; };
        for (size_t i = 0; i < qs.size(); ++i)
            for (size_t j = i + 1; j < qs.size(); ++j) {
                const int ai = edgeOf((int)i, qs[i].second, 1), bi = edgeOf((int)i, qs[i].second, -1), aj = edgeOf((int)j, qs[j].second, 1), bj = edgeOf((int)j, qs[j].second, -1);
                const bool share = ai == aj || ai == bj || bi == aj || bi == bj;
                if (share && dot3(qn[qs[i].first], qn[qs[j].first]) > std::cos(30 * kPi / 180)) group[g((int)i)] = g((int)j);
            }
        std::map<int, std::pair<double, int>> sector;
        for (size_t i = 0; i < qs.size(); ++i) {
            const Poly& p = m.polys[qs[i].first];
            const int k = qs[i].second;
            const V3 c = P(p.v[k]), a = unit(P(p.v[(k + 1) % p.n]) - c), b = unit(P(p.v[(k + p.n - 1) % p.n]) - c);
            auto& s = sector[g((int)i)];
            s.first += std::acos(std::clamp(dot3(a, b), -1.0, 1.0)); s.second++;
        }
        int off = 0;
        for (auto& [k, s] : sector) off += std::abs(s.second - std::max(1, (int)std::lround(s.first / (kPi / 2))));
        if (off) { rep.irregular++; rep.irregularSum += off; rep.worst = std::max(rep.worst, off); }
    }
}

} // namespace

GameMesh layoutMesh(const Part& part, const Build& build, LayoutReport& report) {
    report = LayoutReport{};
    if (!build.ok) { report.why = "the part didn't build"; return {}; }
    Builder b(part, build, report);
    if (!b.read()) { report.why = b.why; return {}; }
    int pass = 0;
    for (; pass < 60 && !b.failed; ++pass) {
        bool changed = false;
        for (size_t r = 0; r < b.regions.size() && !b.failed; ++r) changed |= b.layoutRegion((int)r, nullptr);
        if (!changed) break;
    }
    if (pass == 60) b.fail("nodes kept multiplying between faces");
    if (!b.failed) b.makePatches();
    if (std::getenv("ANVIL_LAYOUTDEBUG")) {
        for (size_t r = 0; r < b.regions.size(); ++r) {
            const Region& g = b.regions[r];
            std::printf("    region %zu: %s, %zu loops, outer %zu parts %zu corners %zu nodes\n", r, b.doms[g.dom].s->GetType() == GeomAbs_Plane ? "plane" : b.doms[g.dom].s->GetType() == GeomAbs_Cylinder ? "cylinder" : "other",
                        g.loops.size(), g.loops[0].parts.size(), b.cornersOf(g.loops[0]).size(), b.loopNodes(g.loops[0]).size());
        }
        for (size_t a = 0; a < b.atoms.size(); ++a) {
            std::printf("    atom %zu: %s, %zu nodes, %zu sides:", a, b.atoms[a].closed ? "closed" : "open", b.atoms[a].nodes.size(), (size_t)b.atoms[a].sides);
            for (double f : b.atoms[a].nodes) { const V3 q = b.eval((int)a, f) - b.O; std::printf(" (%.2f %.2f %.2f)", q.x * 1e3, q.y * 1e3, q.z * 1e3); }
            std::printf("\n");
        }
    }
    if (b.failed) { report.why = b.why; return {}; }
    GameMesh m = b.mesh();
    if (b.failed) { report.why = b.why; return {}; }
    stats(m, report);
    report.ok = report.openEdges == 0;
    if (!report.ok) report.why = std::to_string(report.openEdges) + " edges not shared by two quads";
    // Every point must lie on the part: a patch laid out through material or outside its face is a failure to report,
    // never a mesh to show. The classifier can misread points on a round face's seam, so a point it doesn't call ON is
    // measured too.
    if (report.ok) {
        BRepClass3d_SolidClassifier cls(build.shape);
        double worstOff = 0;
        auto onShape = [&](const gp_Pnt& p) {
            cls.Perform(p, b.size * 1e-5);
            if (cls.State() == TopAbs_ON) return true;
            BRepExtrema_DistShapeShape d(BRepBuilderAPI_MakeVertex(p).Vertex(), build.shape);
            if (d.IsDone() && d.Value() >= b.size * 1e-5) worstOff = std::max(worstOff, d.Value());
            return d.IsDone() && d.Value() < b.size * 1e-5;
        };
        int off = 0;
        auto test = [&](V3 q) {
            if (onShape(gp_Pnt(q.x, q.y, q.z))) return;
            ++off;
            if (std::getenv("ANVIL_LAYOUTDEBUG")) { const V3 r = q - b.O; std::printf("    off: (%.4f %.4f %.4f) mm from the middle\n", r.x * 1000, r.y * 1000, r.z * 1000); }
        };
        for (const Vert& v : m.verts) test({v.p[0], v.p[1], v.p[2]});
        std::map<int, int> offByDom, offByRegion;
        for (size_t i = 0; i < b.checkPoints.size(); ++i) {
            const int before = off;
            test(b.checkPoints[i]);
            if (off > before) offByDom[b.regions[b.checkWhere[i].first].dom]++, offByRegion[b.checkWhere[i].first]++;
        }
        if (const char* dir = std::getenv("ANVIL_LAYOUTBMP"))
            for (auto& [dm, cnt] : offByDom) {
                std::vector<Quad2> qs;
                for (size_t ri = 0; ri < b.regions.size(); ++ri) if (b.regions[ri].dom == dm && offByRegion.count((int)ri)) { std::vector<Quad2> q; b.layoutRegion((int)ri, &q); b.drawRegion(b.regions[ri], q, std::string(dir) + "/off_face" + std::to_string(dm) + "_r" + std::to_string(ri) + ".bmp"); }
            }
        if (std::getenv("ANVIL_LAYOUTDEBUG"))
            for (auto& [dm, cnt] : offByDom) {
                double jump = 0, perim = 0;
                for (const Region& g : b.regions) if (g.dom == dm) for (const RLoop& L : g.loops) {
                    perim = std::max(perim, L.poly.total);
                    for (const Use& u : L.parts) for (size_t k = 1; k < u.p.size(); ++k) jump = std::max(jump, len(u.p[k] - u.p[k - 1]));
                    for (size_t k = 0; k < L.parts.size(); ++k) { const V2 e = L.parts[k].rev ? L.parts[k].p.front() : L.parts[k].p.back(); jump = std::max(jump, len(L.parts[(k + 1) % L.parts.size()].start() - e)); }
                }
                std::printf("    face %d: biggest step along its outline %.3f mm of %.3f mm\n", dm, jump * 1e3, perim * 1e3);
                const GeomAbs_SurfaceType t = b.doms[dm].s->GetType();
                std::printf("    face %d (%s%s): %d points off\n", dm, t == GeomAbs_Plane ? "plane" : t == GeomAbs_Cylinder ? "cylinder" : t == GeomAbs_Cone ? "cone" : t == GeomAbs_Sphere ? "sphere" : t == GeomAbs_Torus ? "torus" : "other",
                            b.doms[dm].cone ? ", polar" : "", cnt);
            }
        if (off) { char w[64]; std::snprintf(w, sizeof w, " (the farthest %.3f mm)", worstOff * 1000); report.ok = false; report.why = std::to_string(off) + " points off the part's surface" + w + ": this layout doesn't fit the shape"; }
    }
    return m;
}

} // namespace anvil
