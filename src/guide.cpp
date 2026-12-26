// A sweep with guide curves. The kernel's own takes one guide and its only resizing mode matches the guide by length or
// gives the wrong size (Docs/Design.md), so the swept surfaces are made here. At each place along the path, a plane across
// it meets every guide at a point, and one map of the profile's plane takes the guides' points at the start to those. Every
// point of the profile follows the same map, so neighboring faces share their edges exactly.
#include "guide.h"

#include <BRepAdaptor_Curve.hxx>
#include <BRepBuilderAPI_MakeEdge.hxx>
#include <BRepBuilderAPI_MakeFace.hxx>
#include <BRepBuilderAPI_MakeSolid.hxx>
#include <BRepBuilderAPI_MakeVertex.hxx>
#include <BRepBuilderAPI_MakeWire.hxx>
#include <BRepBuilderAPI_Sewing.hxx>
#include <BRepExtrema_DistShapeShape.hxx>
#include <BRepGProp.hxx>
#include <BRepLib.hxx>
#include <BRepLib_FindSurface.hxx>
#include <BRepTools.hxx>
#include <BRepTools_WireExplorer.hxx>
#include <BRep_Builder.hxx>
#include <BRep_Tool.hxx>
#include <GCPnts_AbscissaPoint.hxx>
#include <GProp_GProps.hxx>
#include <GeomAPI_ProjectPointOnSurf.hxx>
#include <GeomConvert.hxx>
#include <GeomConvert_ApproxCurve.hxx>
#include <GeomFill_Profiler.hxx>
#include <Geom_BSplineCurve.hxx>
#include <Geom_BSplineSurface.hxx>
#include <Geom_Plane.hxx>
#include <Geom_Surface.hxx>
#include <Geom_TrimmedCurve.hxx>
#include <NCollection_Array1.hxx>
#include <NCollection_Array2.hxx>
#include <NCollection_List.hxx>
#include <ShapeFix_Face.hxx>
#include <TopExp_Explorer.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Compound.hxx>
#include <TopoDS_Edge.hxx>
#include <TopoDS_Face.hxx>
#include <TopoDS_Shell.hxx>
#include <TopoDS_Solid.hxx>
#include <gp_Pln.hxx>

#include <gp_Quaternion.hxx>
#include <algorithm>
#include <array>
#include <cmath>
#include <functional>
#include <memory>

namespace {
// A wire as pieces in order, each run from 0 to 1; a place on it is its piece plus how far along.
struct Track {
    struct Piece { BRepAdaptor_Curve curve; double a = 0, b = 1; };
    std::vector<Piece> pieces;
    bool closed = false;
    explicit Track(const TopoDS_Wire& w) : closed(BRep_Tool::IsClosed(w)) {
        for (BRepTools_WireExplorer e(w); e.More(); e.Next()) {
            BRepAdaptor_Curve c(e.Current());
            const bool back = e.Current().Orientation() == TopAbs_REVERSED;
            pieces.push_back({c, back ? c.LastParameter() : c.FirstParameter(), back ? c.FirstParameter() : c.LastParameter()});
        }
    }
    int count() const { return (int)pieces.size(); }
    gp_XYZ point(int i, double t, gp_XYZ* way = nullptr) const {
        const Piece& p = pieces[i];
        gp_Pnt at;
        gp_Vec d;
        p.curve.D1(p.a + (p.b - p.a) * t, at, d);
        if (way) *way = d.XYZ() * (p.b - p.a);
        return at.XYZ();
    }
    gp_XYZ at(double w, gp_XYZ* way = nullptr) const { const int i = std::clamp((int)std::floor(w), 0, count() - 1); return point(i, w - i, way); }
    void reverse() { std::reverse(pieces.begin(), pieces.end()); for (Piece& p : pieces) std::swap(p.a, p.b); }
    void nearest(const gp_XYZ& p, int& best, double& bestT) const {
        double bestD = 1e300;
        best = 0; bestT = 0;
        for (int i = 0; i < count(); ++i) {
            auto d = [&](double t) { return (point(i, t) - p).Modulus(); };
            int k0 = 0;
            double low = 1e300;
            for (int k = 0; k <= 200; ++k) if (const double v = d(k / 200.0); v < low) { low = v; k0 = k; }
            double lo = std::max(0, k0 - 1) / 200.0, hi = std::min(200, k0 + 1) / 200.0;
            for (int k = 0; k < 60; ++k) { const double m0 = lo + (hi - lo) / 3, m1 = hi - (hi - lo) / 3; if (d(m0) < d(m1)) hi = m1; else lo = m0; }
            const double t = (lo + hi) / 2;
            if (d(t) < bestD) { bestD = d(t); best = i; bestT = t; }
        }
    }
    // A closed path has no ends: it's made to start at the place nearest `p`.
    void startNear(const gp_XYZ& p) {
        int best;
        double bestT;
        nearest(p, best, bestT);
        if (bestT > 1 - 1e-6) { best = (best + 1) % count(); bestT = 0; }
        std::rotate(pieces.begin(), pieces.begin() + best, pieces.end());
        if (bestT < 1e-6) return;
        Piece tail = pieces[0];
        const double mid = tail.a + (tail.b - tail.a) * bestT;
        pieces[0].a = mid;
        tail.b = mid;
        pieces.push_back(tail);
    }
};

// A guide with points along it, to find where a plane crosses it.
struct Guide {
    static constexpr int kPer = 96;
    Track track;
    std::vector<gp_XYZ> samples; // kPer a piece, and the last piece's end
    double startHit = 0;
    gp_XYZ start; // its point at the profile, off the path's start
    explicit Guide(const TopoDS_Wire& w) : track(w) { sample(); }
    void sample() {
        samples.clear();
        if (!track.count()) return;
        for (int i = 0; i < track.count(); ++i) for (int k = 0; k < kPer; ++k) samples.push_back(track.point(i, double(k) / kPer));
        samples.push_back(track.point(track.count() - 1, 1));
    }
    double apart(double a, double b) const { const double d = std::abs(a - b); return track.closed ? std::min(d, track.count() - d) : d; }
    // `below`: whether the guide is behind the plane at lo. Told, not worked out again: on the plane itself rounding
    // can answer the other way, and the search would end at hi.
    double exact(double lo, double hi, bool below, const gp_XYZ& o, const gp_XYZ& n) const {
        auto f = [&](double w, double* slope) { gp_XYZ way; const double v = (track.at(w, &way) - o).Dot(n); if (slope) *slope = way.Dot(n); return v; };
        // Both ends are kept on one piece: at a whole number the place is the next piece's start.
        double w = (lo + hi) / 2;
        for (int k = 0; k < 100; ++k) {
            double slope;
            const double v = f(w, &slope);
            if (v == 0) return w;
            ((v < 0) == below ? lo : hi) = w;
            double next = std::abs(slope) > 1e-300 ? w - v / slope : lo - 1;
            if (!(next > lo && next < hi)) next = (lo + hi) / 2;
            if (std::abs(next - w) < 1e-15 * (1 + std::abs(w))) return next;
            w = next;
        }
        return w;
    }
    // Where the plane crosses, scored by `score(place, point)`, lowest first; -1 when it doesn't.
    template <class Score> double cross(const gp_XYZ& o, const gp_XYZ& n, double eps, Score score) const {
        double best = -1, bestScore = 1e300;
        double prev = (samples[0] - o).Dot(n);
        auto offer = [&](double place, double lo, double hi) {
            const double s = score(place);
            if (s >= bestScore) return;
            bestScore = s;
            best = lo < hi ? exact(lo, hi, prev < 0, o, n) : place;
        };
        if (std::abs(prev) <= eps) offer(0, 0, 0);
        for (size_t k = 1; k < samples.size(); ++k) {
            const double now = (samples[k] - o).Dot(n), lo = double(k - 1) / kPer, hi = double(k) / kPer;
            if ((prev < 0) != (now < 0)) offer(lo + (hi - lo) * prev / (prev - now), lo, hi);
            prev = now;
        }
        if (std::abs(prev) <= eps) offer(track.count(), 0, 0);
        return best;
    }
};

bool outward(const TopoDS_Shape& shell, TopoDS_Solid& body) {
    BRepBuilderAPI_MakeSolid mk(TopoDS::Shell(shell));
    if (!mk.IsDone()) return false;
    body = mk.Solid();
    return BRepLib::OrientClosedSolid(body);
}

struct Section { gp_XYZ o, c1, c2; }; // the profile's point (q1, q2) goes to o + c1 q1 + c2 q2
Section operator+(const Section& a, const Section& b) { return {a.o + b.o, a.c1 + b.c1, a.c2 + b.c2}; }
Section operator*(const Section& a, double k) { return {a.o * k, a.c1 * k, a.c2 * k}; }
double gap(const Section& a, const Section& b, double size) { return (a.o - b.o).Modulus() + ((a.c1 - b.c1).Modulus() + (a.c2 - b.c2).Modulus()) * size; }

void across(const gp_XYZ& d, gp_XYZ& e1, gp_XYZ& e2) { // two directions square to d, right-handed with it
    const gp_XYZ a(std::abs(d.X()), std::abs(d.Y()), std::abs(d.Z()));
    const gp_XYZ h = a.X() <= a.Y() && a.X() <= a.Z() ? gp_XYZ(1, 0, 0) : a.Y() <= a.Z() ? gp_XYZ(0, 1, 0) : gp_XYZ(0, 0, 1);
    e1 = d.Crossed(h).Normalized();
    e2 = d.Crossed(e1);
}
using V2 = std::array<double, 2>;
double cross2(const V2& a, const V2& b) { return a[0] * b[1] - a[1] * b[0]; }

struct Sweeper {
    Track path;
    std::vector<Guide> guides;
    std::vector<std::array<gp_XYZ, 2>> slopes; // each piece's section planes' tilt at its start and end: a point q across sits L.q along the path
    std::vector<std::vector<std::vector<double>>> seeds; // [guide][piece][step]: the guide's place, followed from the profile
    static constexpr int kSteps = 96;
    gp_XYZ p0, d0, e1, e2;
    double h = 0, size = 1, eps = 1e-9;
    enum Mode { Turn, Between, Stretch } mode = Turn;
    int lastPiece = 0;
    double lastT = 1; // where the sweep stops
    bool lost = false;

    explicit Sweeper(const TopoDS_Wire& w) : path(w) {}

    struct Place { gp_XYZ p, d, L, n; };
    Place place(int i, double t) const {
        Place a;
        a.p = path.point(i, t, &a.d);
        a.d.Normalize();
        const gp_XYZ L = slopes[i][0] * (1 - t) + slopes[i][1] * t;
        a.L = L - a.d * L.Dot(a.d);
        a.n = a.d - a.L; // square to every q + d (L.q)
        return a;
    }
    double hit(int g, int i, double t, const Place& a) const {
        const double seed = seeds[g][i][std::clamp((int)std::lround(t * kSteps), 0, (int)seeds[g][i].size() - 1)];
        return guides[g].cross(a.p, a.n, eps, [&](double w) { return guides[g].apart(w, seed); });
    }
    Section section(int i, double t) const {
        const Place a = place(i, t);
        gp_XYZ f1, f2;
        across(a.d, f1, f2);
        std::array<V2, kMaxGuides> from{}, to{};
        for (size_t g = 0; g < guides.size(); ++g) {
            const double w = hit((int)g, i, t, a);
            const gp_XYZ b = guides[g].track.at(std::max(w, 0.0)) - a.p;
            from[g] = {guides[g].start.Dot(e1), guides[g].start.Dot(e2)};
            to[g] = {b.Dot(f1), b.Dot(f2)};
        }
        double m[2][2], c[2] = {0, 0};
        auto scaleTurn = [&](const V2& x, const V2& y) { // the turn and scale taking x to y
            const double l = x[0] * x[0] + x[1] * x[1], re = (x[0] * y[0] + x[1] * y[1]) / l, im = cross2(x, y) / l;
            m[0][0] = re; m[0][1] = -im; m[1][0] = im; m[1][1] = re;
        };
        auto stretch = [&](const V2& x1, const V2& x2, const V2& y1, const V2& y2) {
            const double k = cross2(x1, x2);
            for (int r = 0; r < 2; ++r) { m[r][0] = (y1[r] * x2[1] - y2[r] * x1[1]) / k; m[r][1] = (y2[r] * x1[0] - y1[r] * x2[0]) / k; }
        };
        auto less = [](const V2& a, const V2& b) { return V2{a[0] - b[0], a[1] - b[1]}; };
        if (mode == Turn) scaleTurn(from[0], to[0]);
        else if (mode == Between) scaleTurn(less(from[1], from[0]), less(to[1], to[0]));
        else if (guides.size() == 2) stretch(from[0], from[1], to[0], to[1]);
        else stretch(less(from[1], from[0]), less(from[2], from[0]), less(to[1], to[0]), less(to[2], to[0]));
        if (mode == Between || guides.size() == 3) for (int r = 0; r < 2; ++r) c[r] = to[0][r] - m[r][0] * from[0][0] - m[r][1] * from[0][1];
        auto lift = [&](double x, double y) { const gp_XYZ q = f1 * x + f2 * y; return q + a.d * a.L.Dot(q); };
        return {a.p + lift(c[0], c[1]) + a.d * h, lift(m[0][0], m[1][0]), lift(m[0][1], m[1][1])};
    }
    // Follows a guide along the path from the profile. The sweep stops at the first place any guide no longer reaches.
    std::string follow(int g) {
        Guide& guide = guides[g];
        seeds[g].assign(path.count(), {});
        double seed = guide.startHit;
        auto next = [&](int i, double t) {
            const Place a = place(i, t);
            return guide.cross(a.p, a.n, eps, [&](double w) { return guide.apart(w, seed); });
        };
        auto far = [&](double a, double b) { return (guide.track.at(a) - guide.track.at(b)).Modulus(); };
        for (int i = 0; i <= lastPiece; ++i)
            for (int k = 0; k <= kSteps; ++k) {
                const double t = double(k) / kSteps;
                if (i == lastPiece && t > lastT && k) { seeds[g][i].push_back(seed); continue; }
                double w = next(i, t);
                // Stepped in halves when the guide runs fast; a jump that halves don't shorten is where it turns back.
                double from = double(k - 1) / kSteps;
                bool missing = w < 0;
                if (k && (missing || far(w, seed) > size * 0.05)) {
                    double lo = from, hi = t, loSeed = seed, hiSeed = w;
                    for (int s = 0; s < 60; ++s) {
                        const double mid = (lo + hi) / 2;
                        seed = loSeed;
                        const double m = next(i, mid);
                        if (m < 0) { hi = mid; hiSeed = -1; }
                        else if (hiSeed < 0 || far(m, loSeed) <= far(hiSeed, m)) { lo = mid; loSeed = m; }
                        else { hi = mid; hiSeed = m; }
                        if (hiSeed >= 0 && far(hiSeed, loSeed) < size * 1e-3) break;
                    }
                    if (hiSeed >= 0 && far(hiSeed, loSeed) >= size * 1e-3) return "a guide curve turns back along the path, so the profile can't follow it there.";
                    if (hiSeed < 0) {
                        if (lo < 1e-9 && i == 0) return "a guide curve stops at the profile. Is it drawn along the path?";
                        lastPiece = i; lastT = lo; seed = loSeed;
                        while (seeds[g][i].size() <= kSteps) seeds[g][i].push_back(seed);
                        return {};
                    }
                    seed = loSeed; // past the fast stretch the nearest crossing is the right one again
                    w = next(i, t);
                    if (w < 0) w = loSeed;
                } else if (missing) { // a piece's start the last one's end didn't reach
                    if (i == 0) return "a guide curve doesn't reach the profile's plane.";
                    lastPiece = i - 1; lastT = 1;
                    return {};
                }
                seed = w;
                seeds[g][i].push_back(w);
            }
        return {};
    }
};
} // namespace

namespace {
using H4 = std::array<double, 4>; // a pole times its weight, and the weight

template <class T> void solveLinear(std::vector<std::vector<double>> m, std::vector<T>& b) { // the answer replaces b
    const int n = (int)b.size();
    for (int i = 0; i < n; ++i) {
        int top = i;
        for (int j = i + 1; j < n; ++j) if (std::abs(m[j][i]) > std::abs(m[top][i])) top = j;
        std::swap(m[i], m[top]); std::swap(b[i], b[top]);
        if (std::abs(m[i][i]) < 1e-300) continue;
        for (int j = i + 1; j < n; ++j) { const double f = m[j][i] / m[i][i]; if (f == 0) continue; for (int x = i; x < n; ++x) m[j][x] -= f * m[i][x]; b[j] -= b[i] * f; }
    }
    for (int i = n - 1; i >= 0; --i) { for (int j = i + 1; j < n; ++j) b[i] -= b[j] * m[i][j]; if (std::abs(m[i][i]) > 1e-300) b[i] = b[i] * (1 / m[i][i]); }
}

// Each profile's place along the loft, and how much of each one a spot between them takes: straight between two, else the
// smooth curve through them all. An end can be given its slope, and a closed loft carries on smoothly where it closes.
struct Blend {
    std::vector<double> at;
    std::vector<std::vector<double>> y, bend; // [profile, then the slope at each end][place]: that share's value and second derivative
    void set(const std::vector<double>& places, bool slope0, bool slope1, bool loop) {
        at = places;
        const int n = (int)at.size();
        y.assign(n + 2, std::vector<double>(n, 0.0));
        bend = y;
        auto h = [&](int i) { return at[i + 1] - at[i]; };
        for (int k = 0; k < n + 2; ++k) {
            if (k < n && !(loop && k == n - 1)) y[k][k] = 1;
            if (loop && !k) y[0][n - 1] = 1;
            const std::vector<double>& v = y[k];
            std::vector<std::vector<double>> m(n, std::vector<double>(n, 0.0));
            std::vector<double> b(n, 0.0);
            for (int i = 1; i + 1 < n; ++i) { m[i][i - 1] = h(i - 1); m[i][i] = 2 * (h(i - 1) + h(i)); m[i][i + 1] = h(i); b[i] = 6 * ((v[i + 1] - v[i]) / h(i) - (v[i] - v[i - 1]) / h(i - 1)); }
            const int e = n - 1;
            if (loop) {
                m[0][0] = 1; m[0][e] = -1;
                m[e][0] = 2 * h(0); m[e][1] += h(0); m[e][e - 1] += h(e - 1); m[e][e] = 2 * h(e - 1);
                b[e] = 6 * ((v[1] - v[0]) / h(0) - (v[e] - v[e - 1]) / h(e - 1));
            } else {
                m[0][0] = 1; m[e][e] = 1;
                if (slope0) { m[0][0] = 2 * h(0); m[0][1] = h(0); b[0] = 6 * ((v[1] - v[0]) / h(0) - (k == n)); }
                if (slope1) { m[e][e] = 2 * h(e - 1); m[e][e - 1] = h(e - 1); b[e] = 6 * ((k == n + 1) - (v[e] - v[e - 1]) / h(e - 1)); }
            }
            solveLinear(m, b);
            bend[k] = b;
        }
    }
    std::vector<double> parts(double v) const {
        const int n = (int)at.size();
        int i = 0;
        while (i + 2 < n && v > at[i + 1]) ++i;
        const double h = at[i + 1] - at[i], b = (v - at[i]) / h, a = 1 - b;
        std::vector<double> c(n + 2);
        for (int k = 0; k < n + 2; ++k) c[k] = a * y[k][i] + b * y[k][i + 1] + ((a * a * a - a) * bend[k][i] + (b * b * b - b) * bend[k][i + 1]) * h * h / 6;
        return c;
    }
};

struct Frame {
    gp_XYZ o{0, 0, 0}, e[3] = {{1, 0, 0}, {0, 1, 0}, {0, 0, 1}};
    gp_XYZ turn(const gp_XYZ& p) const { return e[0] * p.X() + e[1] * p.Y() + e[2] * p.Z(); }
    gp_XYZ back(const gp_XYZ& p) const { return gp_XYZ(p.Dot(e[0]), p.Dot(e[1]), p.Dot(e[2])); }
};

// A centerline: a frame carried along it by length without turning about it.
struct Rail {
    Track track;
    std::vector<double> lengths = {0};
    struct Node { double s; gp_XYZ p, t, r; };
    std::vector<Node> nodes;
    double twist = 0; // a closed one's frame comes back turned by this; it's taken out evenly along the way
    explicit Rail(const Track& t) : track(t) {
        for (const Track::Piece& p : track.pieces) lengths.push_back(lengths.back() + GCPnts_AbscissaPoint::Length(p.curve, p.a, p.b));
        for (int i = 0; i < track.count(); ++i) for (int k = i ? 1 : 0; k <= 128; ++k) {
            const double s = lengths[i] + (lengths[i + 1] - lengths[i]) * k / 128;
            Node n{s, {}, {}, {}};
            n.p = track.at(place(s), &n.t);
            n.t.Normalize();
            if (nodes.empty()) { gp_XYZ e2; across(n.t, n.r, e2); } else n.r = carry(nodes.back(), n.p, n.t);
            nodes.push_back(n);
        }
        if (track.closed) { const Node &a = nodes.front(), &b = nodes.back(); twist = std::atan2(a.t.Crossed(a.r).Dot(b.r), a.r.Dot(b.r)); }
    }
    bool sharp() const {
        for (int i = 0; i < track.count(); ++i) {
            if (i + 1 == track.count() && !track.closed) break;
            gp_XYZ a, b;
            track.point(i, 1, &a); track.point((i + 1) % track.count(), 0, &b);
            if (a.Crossed(b).Modulus() > 1e-3 * a.Modulus() * b.Modulus() || a.Dot(b) < 0) return true;
        }
        return false;
    }
    double length(double w) const {
        const int i = std::clamp((int)std::floor(w), 0, track.count() - 1);
        const Track::Piece& p = track.pieces[i];
        return lengths[i] + (w - i < 1e-12 ? 0 : GCPnts_AbscissaPoint::Length(p.curve, p.a, p.a + (p.b - p.a) * (w - i)));
    }
    double place(double s) const {
        int i = 0;
        while (i + 1 < track.count() && s > lengths[i + 1]) ++i;
        const Track::Piece& p = track.pieces[i];
        const double more = s - lengths[i];
        if (more < 1e-14) return i;
        return i + std::clamp((GCPnts_AbscissaPoint(p.curve, p.b > p.a ? more : -more, p.a).Parameter() - p.a) / (p.b - p.a), 0.0, 1.0);
    }
    static gp_XYZ carry(const Node& a, const gp_XYZ& p, const gp_XYZ& t) { // by two reflections, which turn it about t as little as can be
        const gp_XYZ v = p - a.p;
        const double c = v.SquareModulus();
        gp_XYZ r = a.r, u = a.t;
        if (c > 1e-30) { r -= v * (2 / c * v.Dot(a.r)); u -= v * (2 / c * v.Dot(a.t)); }
        const gp_XYZ v2 = t - u;
        const double c2 = v2.SquareModulus();
        if (c2 > 1e-30) r -= v2 * (2 / c2 * v2.Dot(r));
        r -= t * r.Dot(t);
        return r.Normalized();
    }
    Frame frame(double s) const {
        s = std::clamp(s, 0.0, lengths.back());
        size_t i = std::upper_bound(nodes.begin(), nodes.end(), s, [](double v, const Node& n) { return v < n.s; }) - nodes.begin();
        const Node& a = nodes[i ? i - 1 : 0];
        Frame f;
        gp_XYZ t;
        f.o = track.at(place(s), &t);
        t.Normalize();
        const gp_XYZ r = carry(a, f.o, t), q = t.Crossed(r);
        const double turn = -twist * s / lengths.back();
        f.e[0] = r * std::cos(turn) + q * std::sin(turn);
        f.e[1] = t.Crossed(f.e[0]);
        f.e[2] = t;
        return f;
    }
};

double basis(const std::vector<double>& knots, int degree, int i, double u) { // of the flat knots; u short of the last one
    if (!degree) return knots[i] <= u && u < knots[i + 1] ? 1 : 0;
    const double a = knots[i + degree] - knots[i], b = knots[i + degree + 1] - knots[i + 1];
    return (a > 0 ? (u - knots[i]) / a * basis(knots, degree - 1, i, u) : 0) + (b > 0 ? (knots[i + degree + 1] - u) / b * basis(knots, degree - 1, i + 1, u) : 0);
}

// A face's normal where it's nearest `p`, and how it bends that way: how far it leaves its tangent plane, twice over, along `way`.
gp_XYZ normalAt(const TopoDS_Face& face, const gp_XYZ& p, const gp_XYZ* way = nullptr, double* bend = nullptr) {
    Handle(Geom_Surface) s = BRep_Tool::Surface(face);
    GeomAPI_ProjectPointOnSurf near_(gp_Pnt(p), s);
    if (!near_.NbPoints()) return gp_XYZ(0, 0, 0);
    double u, v;
    near_.LowerDistanceParameters(u, v);
    gp_Pnt at;
    gp_Vec du, dv, duu, dvv, duv;
    s->D2(u, v, at, du, dv, duu, dvv, duv);
    gp_XYZ n = du.XYZ().Crossed(dv.XYZ());
    if (n.Modulus() < 1e-300) return gp_XYZ(0, 0, 0);
    n.Normalize();
    if (way && bend) {
        const double E = du.Dot(du), F = du.Dot(dv), G = dv.Dot(dv), x = way->Dot(du.XYZ()), y = way->Dot(dv.XYZ()), d = E * G - F * F;
        const double a = (x * G - y * F) / d, b = (y * E - x * F) / d;
        *bend = a * a * duu.XYZ().Dot(n) + 2 * a * b * duv.XYZ().Dot(n) + b * b * dvv.XYZ().Dot(n);
    }
    return n;
}

// Two surfaces that meet along the first one's last u line and the second's first, as one.
Handle(Geom_BSplineSurface) joined(Handle(Geom_BSplineSurface) a, Handle(Geom_BSplineSurface) b, double tol) {
    const int d = std::max(a->UDegree(), b->UDegree());
    a->IncreaseDegree(d, a->VDegree()); b->IncreaseDegree(d, b->VDegree());
    const int na = a->NbUPoles(), nb = b->NbUPoles(), nv = a->NbVPoles(), ka = a->NbUKnots(), kb = b->NbUKnots();
    const double v = (a->VKnot(1) + a->VKnot(a->NbVKnots())) / 2;
    gp_Pnt p;
    gp_Vec du, dv, eu;
    a->D1(a->UKnot(ka), v, p, du, dv); b->D1(b->UKnot(1), v, p, eu, dv);
    const double k = du.Magnitude() > 1e-300 ? eu.Magnitude() / du.Magnitude() : 1; // so it's also smooth in u, where it's smooth to look at
    NCollection_Array2<gp_Pnt> poles(1, na + nb - 1, 1, nv);
    NCollection_Array2<double> w(1, na + nb - 1, 1, nv);
    for (int j = 1; j <= nv; ++j) {
        for (int i = 1; i <= na; ++i) { poles(i, j) = a->Pole(i, j); w(i, j) = a->Weight(i, j); }
        for (int i = 2; i <= nb; ++i) { poles(na + i - 1, j) = b->Pole(i, j); w(na + i - 1, j) = b->Weight(i, j) * a->Weight(na, j) / b->Weight(1, j); }
    }
    NCollection_Array1<double> uk(1, ka + kb - 1), vk(1, a->NbVKnots());
    NCollection_Array1<int> um(1, ka + kb - 1), vm(1, a->NbVKnots());
    for (int i = 1; i <= ka; ++i) { uk(i) = a->UKnot(i); um(i) = i == ka ? d : a->UMultiplicity(i); }
    for (int i = 2; i <= kb; ++i) { uk(ka + i - 1) = a->UKnot(ka) + (b->UKnot(i) - b->UKnot(1)) * k; um(ka + i - 1) = b->UMultiplicity(i); }
    for (int i = 1; i <= a->NbVKnots(); ++i) { vk(i) = a->VKnot(i); vm(i) = a->VMultiplicity(i); }
    Handle(Geom_BSplineSurface) s = new Geom_BSplineSurface(poles, w, uk, vk, um, vm, d, a->VDegree());
    if (d > 1) s->RemoveUKnot(ka, d - 1, tol);
    return s;
}
} // namespace

std::string guidedLoft(const std::vector<TopoDS_Wire>& wires, const std::vector<gp_Dir>& directions, bool solid, const LoftOptions& opt, LoftMaker& out) {
    std::vector<TopoDS_Wire> profiles = wires;
    std::vector<gp_Dir> normals = directions;
    const bool loop = opt.closed, thin = opt.thin > 0;
    if (loop) { // the first profile again, at the end
        if (profiles.size() < 3) return "closing the loft needs at least three profiles.";
        profiles.push_back(profiles.front()); normals.push_back(normals.front());
    }
    const int nk = (int)profiles.size(), ng = (int)opt.guides.size();
    if (nk < 2) return "a loft needs at least two profiles.";
    auto nth = [](int k) { return "profile " + std::to_string(k + 1); };
    struct Cut { Track track; gp_XYZ n, middle; std::vector<double> at; }; // at: each guide's place round it
    std::vector<Cut> cuts;
    double size = 0;
    for (int k = 0; k < nk; ++k) {
        Cut c{Track(profiles[k]), normals[k].XYZ(), gp_XYZ(0, 0, 0), {}};
        if (!c.track.count()) return nth(k) + " has no curves.";
        double all = 0;
        std::vector<gp_XYZ> pts;
        for (int i = 0; i < c.track.count(); ++i) for (int s = 0; s <= 32; ++s) pts.push_back(c.track.point(i, s / 32.0));
        for (size_t i = 0; i + 1 < pts.size(); ++i) { const double l = (pts[i + 1] - pts[i]).Modulus(); all += l; c.middle += (pts[i] + pts[i + 1]) * (l / 2); }
        c.middle /= std::max(all, 1e-300);
        for (const gp_XYZ& p : pts) size = std::max(size, (p - c.middle).Modulus());
        cuts.push_back(std::move(c));
        if (cuts[k].track.closed != cuts[0].track.closed) return "its profiles must be all open or all closed.";
    }
    size = std::max(size, 1e-9);
    const bool closed = cuts[0].track.closed;
    if (solid && !closed && !thin) return "its profiles must be closed, or turn on Thin feature.";
    const double eps = size * 1e-6, touch = size * 2e-3;
    const int first = loop ? 1 : 0, last = loop ? nk - 2 : nk - 1; // the profiles that tell which way a curve runs

    // Where each guide meets each profile, and the guides run from the first profile to the last.
    std::vector<Guide> gs;
    std::vector<std::vector<double>> hits(ng, std::vector<double>(nk));
    for (int g = 0; g < ng; ++g) {
        gs.emplace_back(opt.guides[g]);
        Guide& guide = gs.back();
        const std::string name = "guide curve " + std::to_string(g + 1);
        if (!guide.track.count()) return "a guide curve has no curves.";
        if (loop && !guide.track.closed) return name + " has to be closed, as the loft is.";
        auto off = [&](int k, double place) { int i; double at; const gp_XYZ p = guide.track.at(place); cuts[k].track.nearest(p, i, at); return (cuts[k].track.point(i, at) - p).Modulus(); };
        auto meet = [&](int k) { return guide.cross(cuts[k].middle, cuts[k].n, eps, [&](double w) { return off(k, w); }); };
        for (int k = 0; k < nk; ++k) {
            double w = loop && k == nk - 1 ? guide.track.count() : meet(k);
            if (w < 0) return name + " doesn't reach " + nth(k) + ". It has to run from the first profile to the last.";
            if (off(k, w) > touch) return name + " doesn't touch " + nth(k) + ". Put its point on the profile's outline.";
            if (loop && !k) { guide.track.startNear(guide.track.at(w)); guide.sample(); w = 0; }
            hits[g][k] = w;
        }
        if (hits[g][first] > hits[g][last]) {
            guide.track.reverse();
            guide.sample();
            for (int k = first; k <= last; ++k) hits[g][k] = guide.track.count() - hits[g][k];
        }
        for (int k = 0; k + 1 < nk; ++k) if (hits[g][k + 1] - hits[g][k] < 1e-9) return name + " doesn't meet the profiles in their order.";
    }
    // The same for the centerline, by length.
    std::unique_ptr<Rail> rail;
    std::vector<double> along(nk, 0.0);
    if (!opt.center.IsNull()) {
        Guide c(opt.center);
        if (!c.track.count()) return "its centerline has no curves.";
        if (loop && !c.track.closed) return "its centerline has to be closed, as the loft is.";
        auto meet = [&](int k) { return c.cross(cuts[k].middle, cuts[k].n, eps, [&](double w) { return (c.track.at(w) - cuts[k].middle).Modulus(); }); };
        if (loop) { const double w = meet(0); if (w < 0) return "its centerline doesn't reach profile 1."; c.track.startNear(c.track.at(w)); c.sample(); }
        std::vector<double> w(nk);
        for (int k = 0; k < nk; ++k) {
            w[k] = loop && !k ? 0 : loop && k == nk - 1 ? c.track.count() : meet(k);
            if (w[k] >= 0) continue;
            if (k && k < nk - 1) return "its centerline doesn't reach " + nth(k) + ".";
            w[k] = (c.track.at(0) - cuts[k].middle).Modulus() < (c.track.at(c.track.count()) - cuts[k].middle).Modulus() ? 0 : c.track.count(); // it stops short: from its end
        }
        if (w[first] > w[last]) { c.track.reverse(); for (int k = first; k <= last; ++k) w[k] = c.track.count() - w[k]; }
        for (int k = 0; k + 1 < nk; ++k) if (w[k + 1] - w[k] < 1e-9) return "its centerline doesn't meet the profiles in their order.";
        rail = std::make_unique<Rail>(c.track);
        if (rail->sharp()) return "its centerline has a sharp corner. Round it.";
        for (int k = 0; k < nk; ++k) along[k] = rail->length(w[k]);
    }
    auto frameAt = [&](double v) { return rail ? rail->frame(along[0] + (along[nk - 1] - along[0]) * v) : Frame(); };

    // Every profile's plane faces on along the loft, its outline runs round that way, and the guides meet it in one order.
    // A closed outline with no guide is cut at one place too, as if a guide that never moves it stood there.
    const int na = std::max(ng, closed ? 1 : 0);
    std::vector<int> order(na, 0);
    auto areaOf = [&](const Cut& c) {
        gp_XYZ area(0, 0, 0);
        for (int i = 0; i < c.track.count(); ++i) for (int s = 0; s < 32; ++s) area += (c.track.point(i, s / 32.0) - c.middle).Crossed(c.track.point(i, (s + 1) / 32.0) - c.middle);
        return area;
    };
    for (int k = 0; k < nk; ++k) {
        Cut& c = cuts[k];
        if (loop && k == nk - 1) { c = cuts[0]; break; }
        gp_XYZ on(0, 0, 0);
        for (int g = 0; g < ng; ++g) { gp_XYZ way; gs[g].track.at(std::clamp(hits[g][k], 1e-9, gs[g].track.count() - 1e-9), &way); on += way.Normalized(); }
        if (!ng && rail) on = rail->frame(along[k]).e[2];
        else if (!ng) {
            const int before = k ? k - 1 : loop ? nk - 2 : 0, after = k < nk - 1 ? k + 1 : k;
            for (const gp_XYZ& d : {cuts[after].middle - c.middle, c.middle - cuts[before].middle}) if (d.Modulus() > 1e-12) on += d.Normalized();
        }
        if (on.Dot(c.n) < 0) c.n.Reverse();
        if (closed && areaOf(c).Dot(c.n) < 0) c.track.reverse();
        auto find = [&] {
            c.at.assign(na, 0.0);
            for (int g = 0; g < ng; ++g) {
                const gp_XYZ p = gs[g].track.at(hits[g][k]);
                int i;
                double t;
                c.track.nearest(p, i, t);
                if ((c.track.point(i, t) - c.track.point(i, 0)).Modulus() < touch) t = 0;
                else if ((c.track.point(i, t) - c.track.point(i, 1)).Modulus() < touch) t = 1;
                double w = i + t;
                if (closed && w >= c.track.count()) w = 0;
                c.at[g] = w;
            }
        };
        find();
        if (!closed && k) {
            const Track& was = cuts[k - 1].track;
            auto end = [](const Track& t, bool last) { return last ? t.point(t.count() - 1, 1) : t.point(0, 0); };
            const bool back = ng > 1 ? c.at[order[0]] > c.at[order[1]]
                                     : (end(was, false) - end(c.track, false)).Modulus() + (end(was, true) - end(c.track, true)).Modulus() > (end(was, false) - end(c.track, true)).Modulus() + (end(was, true) - end(c.track, false)).Modulus();
            if (back) { c.track.reverse(); find(); }
        }
        if (!ng) continue;
        std::vector<int> now(ng);
        for (int g = 0; g < ng; ++g) now[g] = g;
        auto round = [&](int g) { const double w = closed ? c.at[g] - c.at[0] : c.at[g]; return w < 0 ? w + c.track.count() : w; };
        std::sort(now.begin(), now.end(), [&](int a, int b) { return round(a) < round(b); });
        for (int i = 0; i + 1 < ng; ++i) if (round(now[i + 1]) - round(now[i]) < 1e-6) return "two guide curves meet " + nth(k) + " at the same point.";
        if (!k) order = now;
        else if (now != order) return "the guide curves go round " + nth(k) + " in another order than round the first profile. Do two of them cross?";
    }
    if (closed && !ng) { // no guide tells where one profile's start goes on the next: the corner chosen, else the place that twists the loft least
        auto chosen = [&](int k) { const size_t i = loop && k == nk - 1 ? 0 : k; return !opt.connectors.empty() || (i < opt.starts.size() && opt.starts[i].first); };
        int lead = 0;
        for (int k = 1; k < nk; ++k) if (chosen(k) != chosen(lead) ? chosen(k) : !chosen(k) && cuts[k].track.count() > cuts[lead].track.count()) lead = k;
        for (int k = 0; k < nk; ++k) {
            if (!chosen(k)) continue;
            int i;
            double t;
            const int from = loop && k == nk - 1 ? 0 : k;
            cuts[k].track.nearest(opt.connectors.empty() ? opt.starts[from].second : opt.connectors[0][from], i, t);
            if (t < 1e-4) t = 0;
            if (t > 1 - 1e-4) { t = 0; i = (i + 1) % cuts[k].track.count(); }
            cuts[k].at[0] = i + t;
        }
        auto turned = [&](int k, double w) {
            const gp_XYZ d = cuts[k].track.at(w) - cuts[k].middle;
            if (rail) return rail->frame(along[k]).back(d);
            return gp_Quaternion(gp_Vec(cuts[k].n), gp_Vec(cuts[0].n)).Multiply(gp_Vec(d)).XYZ();
        };
        const int count = cuts[lead].track.count();
        std::vector<gp_XYZ> corners;
        for (int i = 0; i < count; ++i) corners.push_back(turned(lead, std::fmod(cuts[lead].at[0] + i, count)));
        for (int k = 0; k < nk; ++k) {
            if (k == lead || chosen(k)) continue;
            const int n = cuts[k].track.count();
            auto apart = [&](double w) { return -turned(k, w).Normalized().Dot(corners[0].Normalized()); };
            double best = 0, low = 1e300;
            if (n == 1) {
                for (int s = 0; s < 360; ++s) if (const double d = apart(s / 360.0); d < low - 1e-12) { low = d; best = s / 360.0; }
                double lo = std::max(0.0, best - 1 / 360.0), hi = std::min(1.0, best + 1 / 360.0);
                for (int s = 0; s < 60; ++s) { const double a = lo + (hi - lo) / 3, b = hi - (hi - lo) / 3; if (apart(a) < apart(b)) hi = b; else lo = a; }
                best = (lo + hi) / 2;
                if (best < 1e-5 || best > 1 - 1e-5) best = 0;
            } else for (int s = 0; s < n; ++s) {
                double d = 0;
                if (n == count) for (int i = 0; i < n; ++i) d += (turned(k, (s + i) % n) - corners[i]).SquareModulus();
                else d = apart(s);
                if (d < low - 1e-12 * size * size) { low = d; best = s; }
            }
            cuts[k].at[0] = best;
        }
        if (loop) cuts[nk - 1] = cuts[0];
    }

    // Each profile is cut at the guides, and between two guides into as many curves as the others: its own where they have
    // the same number, else cut at the same shares of the length.
    struct Bit { int piece; double a, b; };
    struct Column { std::vector<Handle(Geom_BSplineCurve)> curves; int from, to; double x0, x1; int part; double stopA = 1, stopB = 0; std::array<std::array<double, 2>, 2> w{}; }; // from, to: the guides beside it (-1 for none), x: its run between them, w: its run round the first profile and round the last
    std::vector<Column> columns;
    std::vector<int> start(na, -1); // the column a guide is at the start of; -1 for an open profile's far end
    // Between two guides the connectors cut the profiles again, so what lies between two of them is matched on its own.
    struct Span { int part, from, to; bool first; std::vector<double> lo, hi; double x = 0, wide = 1; };
    std::vector<Span> spans;
    for (int part = 0; part < (closed ? na : ng + 1); ++part) {
        Span all{part, closed ? order[part] : part ? order[part - 1] : -1, closed ? order[(part + 1) % na] : part < ng ? order[part] : -1, true, {}, {}};
        for (int k = 0; k < nk; ++k) {
            const double w = all.from < 0 ? 0 : cuts[k].at[all.from];
            double end = all.to < 0 ? cuts[k].track.count() : cuts[k].at[all.to];
            if (closed && end <= w + 1e-9) end += cuts[k].track.count();
            all.lo.push_back(w); all.hi.push_back(end);
        }
        std::vector<std::vector<double>> marks;
        for (size_t c = 0; c < opt.connectors.size(); ++c) {
            std::vector<double> mark;
            int inside = 0;
            for (int k = 0; k < nk; ++k) {
                int i;
                double t;
                cuts[k].track.nearest(opt.connectors[c][loop && k == nk - 1 ? 0 : k], i, t);
                if (t < 1e-4) t = 0;
                if (t > 1 - 1e-4) t = 1;
                double w = i + t;
                if (closed && w < all.lo[k] - 1e-6) w += cuts[k].track.count();
                if (closed && w > all.hi[k] + 1e-6 && w - cuts[k].track.count() > all.lo[k] - 1e-6) w -= cuts[k].track.count();
                if (w > all.lo[k] + 1e-6 && w < all.hi[k] - 1e-6) ++inside;
                mark.push_back(w);
            }
            if (inside && inside < nk) return "connector " + std::to_string(c + 1) + " crosses another connector or a guide curve.";
            if (inside) marks.push_back(mark);
        }
        std::sort(marks.begin(), marks.end());
        for (size_t m = 0; m + 1 < marks.size(); ++m) for (int k = 0; k < nk; ++k) if (marks[m + 1][k] - marks[m][k] < 1e-6) return "two connectors cross, or meet on " + nth(k) + ".";
        auto length = [&](double a, double b) { // round the first profile
            double sum = 0;
            while (a < b - 1e-9) {
                const double base = std::floor(a + 1e-9), stop = std::min(base + 1, b);
                const Track::Piece& p = cuts[0].track.pieces[(int)base % cuts[0].track.count()];
                sum += GCPnts_AbscissaPoint::Length(p.curve, p.a + (p.b - p.a) * std::max(a - base, 0.0), p.a + (p.b - p.a) * (stop - base));
                a = stop;
            }
            return sum;
        };
        const double whole = marks.empty() ? 1 : length(all.lo[0], all.hi[0]);
        for (size_t m = 0; m <= marks.size(); ++m) {
            Span s = all;
            s.first = !m;
            if (m) { s.lo = marks[m - 1]; s.x = length(all.lo[0], s.lo[0]) / whole; }
            if (m < marks.size()) s.hi = marks[m];
            if (!marks.empty()) s.wide = m < marks.size() ? length(s.lo[0], s.hi[0]) / whole : 1 - s.x;
            spans.push_back(s);
        }
    }
    for (const Span& span : spans) {
        const int part = span.part, from = span.from, to = span.to;
        std::vector<std::vector<Bit>> bits(nk);
        std::vector<std::vector<double>> shares(nk);
        bool same = true, none = true, some = false;
        for (int k = 0; k < nk; ++k) {
            const Track& t = cuts[k].track;
            double w = span.lo[k];
            const double end = span.hi[k];
            while (w < end - 1e-9) {
                const double base = std::floor(w + 1e-9), stop = std::min(base + 1, end);
                bits[k].push_back({(int)base % t.count(), std::max(w - base, 0.0), stop - base});
                w = stop;
            }
            double all = 0;
            for (const Bit& b : bits[k]) {
                const Track::Piece& p = t.pieces[b.piece];
                all += GCPnts_AbscissaPoint::Length(p.curve, p.a + (p.b - p.a) * b.a, p.a + (p.b - p.a) * b.b);
                shares[k].push_back(all);
            }
            for (double& s : shares[k]) s /= all;
            same = same && bits[k].size() == bits[0].size();
            if (bits[k].empty()) some = true; else none = false;
        }
        if (none) continue;
        if (some) return "a guide curve runs along the end of one open profile but not of another.";
        if (!same) {
            std::vector<double> cutsAt;
            for (const auto& s : shares) cutsAt.insert(cutsAt.end(), s.begin(), s.end());
            std::sort(cutsAt.begin(), cutsAt.end());
            cutsAt.erase(std::unique(cutsAt.begin(), cutsAt.end(), [](double a, double b) { return b - a < 1e-5; }), cutsAt.end());
            for (int k = 0; k < nk; ++k) {
                const Track& t = cuts[k].track;
                std::vector<Bit> finer;
                double before = 0;
                for (size_t i = 0; i < bits[k].size(); ++i) {
                    Bit b = bits[k][i];
                    const Track::Piece& p = t.pieces[b.piece];
                    const double u0 = p.a + (p.b - p.a) * b.a, u1 = p.a + (p.b - p.a) * b.b, l = GCPnts_AbscissaPoint::Length(p.curve, u0, u1);
                    for (double s : cutsAt) {
                        if (s < before + 1e-5 || s > shares[k][i] - 1e-5) continue;
                        const double run = l * (s - before) / (shares[k][i] - before);
                        const double u = GCPnts_AbscissaPoint(p.curve, u1 > u0 ? run : -run, u0).Parameter(), at = (u - p.a) / (p.b - p.a);
                        finer.push_back({b.piece, b.a, at});
                        b.a = at;
                    }
                    finer.push_back(b);
                    before = shares[k][i];
                }
                bits[k] = finer;
                if (finer.size() != cutsAt.size()) return "the corners of " + nth(k) + " couldn't be matched to the other profiles'.";
            }
            shares[0] = cutsAt;
        }
        if (from >= 0 && span.first) start[from] = (int)columns.size();
        for (size_t j = 0; j < bits[0].size(); ++j) {
            Column col{{}, from, to, span.x + span.wide * (j ? shares[0][j - 1] : 0), span.x + span.wide * shares[0][j], part};
            for (int k = 0; k < nk; ++k) {
                const Bit& b = bits[k][j];
                const Track::Piece& p = cuts[k].track.pieces[b.piece];
                const double u0 = p.a + (p.b - p.a) * b.a, u1 = p.a + (p.b - p.a) * b.b;
                if (!k) col.w[0] = {b.piece + b.a, b.piece + b.b};
                if (k == nk - 1) col.w[1] = {b.piece + b.a, b.piece + b.b};
                double lo, hi;
                Handle(Geom_Curve) curve = BRep_Tool::Curve(p.curve.Edge(), lo, hi);
                if (curve.IsNull()) return nth(k) + " has a curve that can't be used.";
                Handle(Geom_BSplineCurve) c = GeomConvert::CurveToBSplineCurve(new Geom_TrimmedCurve(curve, std::min(u0, u1), std::max(u0, u1)));
                if (c->IsPeriodic()) c->SetNotPeriodic();
                if (u1 < u0) c->Reverse();
                if (c->IsRational() && std::abs(c->Weight(1) / c->Weight(c->NbPoles()) - 1) > 1e-9) { // its ends have to weigh the same, see below
                    GeomConvert_ApproxCurve near_(c, size * 1e-7, GeomAbs_C1, 200, 8);
                    if (!near_.HasResult()) return nth(k) + " has a curve that can't be used.";
                    c = near_.Curve();
                }
                NCollection_Array1<double> knots(1, c->NbKnots());
                const double k0 = c->Knot(1), k1 = c->Knot(c->NbKnots());
                for (int i = 1; i <= c->NbKnots(); ++i) knots(i) = (c->Knot(i) - k0) / (k1 - k0);
                c->SetKnots(knots);
                col.curves.push_back(c);
            }
            columns.push_back(std::move(col));
        }
    }
    const int nc = (int)columns.size();
    auto smoothInto = [&](int j) { // the outline runs smoothly from the column before it, in every profile
        for (int k = 0; k < nk; ++k) {
            gp_Pnt p;
            gp_Vec a, b;
            columns[(j + nc - 1) % nc].curves[k]->D1(1, p, a); columns[j].curves[k]->D1(0, p, b);
            if (a.Magnitude() < 1e-12 || b.Magnitude() < 1e-12 || a.Angle(b) > 1e-2) return false;
        }
        return true;
    };
    // Where the outline runs smoothly past a guide, the surface does too; at a corner each side follows its own line.
    std::vector<bool> smooth(na, false);
    bool anySmooth = false;
    for (int g = 0; g < ng; ++g) {
        if (start[g] < 0 || (!closed && !start[g])) continue;
        smooth[g] = smoothInto(start[g]);
        anySmooth = anySmooth || smooth[g];
    }
    if (opt.influence == LoftOptions::ToEdge || opt.influence == LoftOptions::ToSharp) // how far from its guide a pull reaches
        for (int j = 1; j < nc; ++j) {
            if (columns[j].part != columns[j - 1].part || (opt.influence == LoftOptions::ToSharp && smoothInto(j))) continue;
            for (Column& c : columns) if (c.part == columns[j].part) { c.stopA = std::min(c.stopA, columns[j].x0); c.stopB = std::max(c.stopB, columns[j].x0); }
        }
    // One set of poles for each column's curves, profile by profile. pullA and pullB: how much of what the guides beside it
    // still miss each pole takes. wall: the way each pole goes for a wall of thickness 1.
    struct Poles { int degree; std::vector<double> knots, flat; std::vector<int> mults; std::vector<std::vector<H4>> rows, wall; std::vector<double> pullA, pullB; int at; };
    std::vector<Poles> poles;
    int total = 0;
    const LoftOptions::End none;
    auto guideEnd = [&](int g) -> const LoftOptions::End& { return g < (int)opt.guideEnds.size() ? opt.guideEnds[g] : none; };
    bool guideTied = false;
    for (int g = 0; g < ng; ++g) guideTied = guideTied || guideEnd(g).type;
    const bool room = ng && ((ng > 2 && anySmooth) || guideTied || opt.influence != LoftOptions::Global), fields = thin || opt.start.type || opt.end.type;
    for (int j = 0; j < nc; ++j) {
        const Column& col = columns[j];
        GeomFill_Profiler same;
        for (const Handle(Geom_BSplineCurve)& c : col.curves) {
            const bool bent = c->NbPoles() > 2;
            if (room) { // to ease in and out of a guide
                if (c->Degree() < 3) c->IncreaseDegree(3);
                for (double x : {0.25, 0.5, 0.75}) c->InsertKnot(x, 1, 1e-9);
            }
            if (fields && bent) for (int x = 1; x < 8; ++x) c->InsertKnot(x / 8.0, 1, 1e-9);
            same.AddCurve(new Geom_BSplineCurve(*c));
        }
        same.Perform(1e-9);
        Poles p;
        p.degree = same.Degree();
        const int nu = same.NbPoles();
        NCollection_Array1<double> knots(1, same.NbKnots());
        NCollection_Array1<int> mults(1, same.NbKnots());
        same.KnotsAndMults(knots, mults);
        const double k0 = knots(1), k1 = knots(same.NbKnots());
        for (int i = 1; i <= same.NbKnots(); ++i) { p.knots.push_back((knots(i) - k0) / (k1 - k0)); p.mults.push_back(mults(i)); for (int m = 0; m < mults(i); ++m) p.flat.push_back(p.knots.back()); }
        for (int k = 1; k <= nk; ++k) {
            NCollection_Array1<gp_Pnt> at(1, nu);
            NCollection_Array1<double> w(1, nu);
            same.Poles(k, at); same.Weights(k, w);
            std::vector<H4> row;
            // Weight 1 at both ends: the profiler scales each by its average, and neighbors whose shared corner weighs
            // differently would run apart between the profiles.
            for (int i = 1; i <= nu; ++i) { const double k1 = w(i) / w(1); row.push_back({at(i).X() * k1, at(i).Y() * k1, at(i).Z() * k1, k1}); }
            p.rows.push_back(row);
        }
        const bool sa = col.from >= 0 && smooth[col.from], sb = col.to >= 0 && smooth[col.to];
        auto ease = [](double x, bool in, bool off) { x = std::clamp(x, 0.0, 1.0); return in && off ? x * x * (3 - 2 * x) : in ? x * x : off ? x * (2 - x) : x; };
        for (int i = 0; i < nu; ++i) {
            double g = 0;
            for (int d = 1; d <= p.degree; ++d) g += p.flat[i + d] / p.degree;
            double x = col.x0 + (col.x1 - col.x0) * g;
            if (sa && col.x0 == 0 && i < 2) x = 0;
            if (sb && col.x1 > 1 - 1e-9 && i >= nu - 2) x = 1;
            const bool farA = col.stopA > 1 - 1e-9, farB = col.stopB < 1e-9;
            p.pullA.push_back(col.from < 0 ? 0 : col.to < 0 && farA ? 1 : 1 - ease(x / col.stopA, sa, farA && sb));
            p.pullB.push_back(col.to < 0 ? 0 : col.from < 0 && farB ? 1 : ease((x - col.stopB) / (1 - col.stopB), farB && sa, sb));
        }
        p.at = total;
        total += nu;
        poles.push_back(std::move(p));
    }

    // The profiles' places from 0 to 1, by how far apart they are.
    std::vector<double> places = {0};
    for (int k = 1; k < nk; ++k) {
        double step = 0;
        for (int g = 0; g < ng; ++g) step += (gs[g].track.at(hits[g][k]) - gs[g].track.at(hits[g][k - 1])).Modulus() / ng;
        step = rail ? along[k] - along[k - 1] : std::max(step, (cuts[k].middle - cuts[k - 1].middle).Modulus());
        if (step < size * 1e-6) return nth(k) + " lies on the one before it.";
        places.push_back(places.back() + step);
    }
    const double span = places.back();
    for (double& p : places) p /= span;
    Blend blend;
    const LoftOptions::End* ends[2] = {loop ? &none : &opt.start, loop ? &none : &opt.end};
    for (const LoftOptions::End*& e : ends) if (e->type == LoftOptions::Default && nk < 3) e = &none;
    blend.set(places, ends[0]->type != 0, ends[1]->type != 0, loop);

    // Ways to go at profile k, one for each pole, the same for both columns at a corner: `base`, with `lean` of the outward
    // direction, and at a corner what meets both sides' lean. Exact for lines, and for arcs away from corners.
    using Lean = std::function<double(int column, double u, const gp_XYZ& p, const gp_XYZ& out, const gp_XYZ& way)>;
    std::vector<std::array<double, 2>> slide; // how far along itself each column goes at its ends, from the last call
    auto field = [&](int k, const gp_XYZ& base, const Lean& lean, const std::function<double(int, double)>& much) { // much: how far it goes, round the outline
        const gp_XYZ n = cuts[k].n;
        auto edge = [&](int j, double u, gp_XYZ& p, gp_XYZ& t, gp_XYZ& o) { gp_Pnt at; gp_Vec d; columns[j].curves[k]->D1(u, at, d); p = at.XYZ(); t = d.XYZ().Normalized(); o = t.Crossed(n); };
        std::vector<std::array<double, 2>> s(nc, {0, 0});
        for (int j = closed ? 0 : 1; j < nc; ++j) {
            const int i = (j + nc - 1) % nc;
            gp_XYZ p, t1, o1, t2, o2;
            edge(i, 1, p, t1, o1); edge(j, 0, p, t2, o2);
            if (std::abs(o1.Crossed(o2).Dot(n)) < 1e-4) continue;
            const gp_XYZ a = o2.Crossed(n), b = o1.Crossed(n), d = a * (lean(i, 1, p, o1, t1) / a.Dot(o1)) + b * (lean(j, 0, p, o2, t2) / b.Dot(o2));
            s[i][1] = d.Dot(t1); s[j][0] = d.Dot(t2);
        }
        std::vector<std::vector<H4>> all;
        for (int j = 0; j < nc; ++j) {
            const Poles& q = poles[j];
            const int nu = (int)q.pullA.size();
            std::vector<std::vector<double>> m(nu, std::vector<double>(nu, 0.0));
            std::vector<gp_XYZ> b(nu);
            for (int i = 0; i < nu; ++i) {
                double u = 0, w = 0;
                for (int d = 1; d <= q.degree; ++d) u += q.flat[i + d] / q.degree;
                if (!i || i == nu - 1) m[i][i] = 1; else for (int x = 0; x < nu; ++x) m[i][x] = basis(q.flat, q.degree, x, u);
                for (int x = 0; x < nu; ++x) w += m[i][x] * q.rows[k][x][3];
                gp_XYZ p, t, o;
                edge(j, u, p, t, o);
                b[i] = (base + o * lean(j, u, p, o, t) + t * (s[j][0] * (1 - u) + s[j][1] * u)) * w * much(j, u);
            }
            solveLinear(m, b);
            std::vector<H4> row;
            for (const gp_XYZ& x : b) row.push_back({x.X(), x.Y(), x.Z(), 0});
            all.push_back(row);
        }
        slide = s;
        return all;
    };
    if (thin) for (int k = 0; k < nk; ++k) {
        const auto wall = field(k, gp_XYZ(0, 0, 0), [](int, double, const gp_XYZ&, const gp_XYZ&, const gp_XYZ&) { return 1.0; }, [](int, double) { return 1.0; });
        for (int j = 0; j < nc; ++j) poles[j].wall.push_back(wall[j]);
    }
    // The start and end constraints: the way every pole leaves its end profile, and for Curvature how that way bends.
    std::vector<std::vector<H4>> slopes[2], bows[2];
    for (int e = 0; e < 2; ++e) {
        const LoftOptions::End& c = *ends[e];
        if (!c.type || c.type == LoftOptions::Default) continue;
        const int k = e ? nk - 1 : 0;
        const std::string name = e ? "end constraint" : "start constraint";
        const gp_XYZ n = cuts[k].n;
        gp_XYZ base = n;
        if (c.type == LoftOptions::Direction) {
            const double up = c.dir.Dot(n);
            if (std::abs(up) < 1e-6) return "the " + name + "'s direction lies in the profile's plane.";
            base = c.dir * (1 / up);
        }
        const bool toFace = c.type == LoftOptions::Face || c.type == LoftOptions::Curvature;
        if (c.flip && !toFace) base.Reverse();
        std::vector<TopoDS_Face> beside(nc);
        if (toFace)
            for (int j = 0; j < nc; ++j) {
                std::vector<TopoDS_Face> found;
                for (const TopoDS_Face& face : opt.faces) {
                    bool on = true;
                    for (double u : {0.5, 0.15, 0.85}) {
                        BRepExtrema_DistShapeShape d(BRepBuilderAPI_MakeVertex(columns[j].curves[k]->Value(u)).Shape(), face);
                        if (!d.IsDone() || d.Value() > touch * 0.1) { on = false; break; }
                    }
                    if (!on) continue;
                    gp_Pnt p;
                    gp_Vec t;
                    columns[j].curves[k]->D1(0.5, p, t);
                    if (std::abs(normalAt(face, p.XYZ()).Dot(t.XYZ().Normalized().Crossed(n))) > 1e-3) found.push_back(face); // not the profile's own flat face
                }
                if (found.empty()) return "the " + name + " has no face to follow: " + nth(k) + " doesn't lie along the edges of one.";
                beside[j] = found[c.flip && found.size() > 1 ? 1 : 0];
            }
        const double lean = std::tan(c.angle) * (e ? -1 : 1);
        auto way = [&](int j, double, const gp_XYZ& p, const gp_XYZ& o, const gp_XYZ&) {
            if (!toFace) return lean;
            const gp_XYZ f = normalAt(beside[j], p);
            const double across = f.Dot(o);
            return std::abs(across) < 1e-6 ? 0.0 : -f.Dot(n) / across;
        };
        std::vector<double> corners; // each corner's length; along a curve it runs evenly from one to the next
        for (int i = 0; i <= cuts[k].track.count(); ++i) {
            const gp_XYZ p = i < cuts[k].track.count() ? cuts[k].track.point(i, 0) : cuts[k].track.point(i - 1, 1);
            double l = c.length, near2 = touch;
            for (const auto& [at, own] : c.lengths) if (const double d = (at - p).Modulus(); d < near2) { near2 = d; l = own; }
            corners.push_back(std::max(l, 1e-3) * span);
        }
        auto speed = [&](int j, double u) {
            const double w = columns[j].w[e][0] * (1 - u) + columns[j].w[e][1] * u;
            const int i = std::clamp((int)std::floor(w), 0, cuts[k].track.count() - 1);
            return corners[i] * (1 - (w - i)) + corners[i + 1] * (w - i);
        };
        slopes[e] = field(k, base, way, speed);
        if (c.type == LoftOptions::Curvature) {
            const auto slid = slide;
            bows[e] = field(k, gp_XYZ(0, 0, 0), [&](int j, double u, const gp_XYZ& p, const gp_XYZ& o, const gp_XYZ& t) {
                const gp_XYZ v = (n + o * way(j, u, p, o, t) + t * (slid[j][0] * (1 - u) + slid[j][1] * u)) * speed(j, u);
                double bend = 0;
                const double across = normalAt(beside[j], p, &v, &bend).Dot(o);
                return std::abs(across) < 1e-6 ? 0.0 : bend / across;
            }, [](int, double) { return 1.0; });
        }
    }
    // From here the profiles are held in the centerline's frame where they stand, so between them they turn with it.
    auto xyz = [](const H4& h) { return gp_XYZ(h[0], h[1], h[2]); };
    auto put = [](H4& h, const gp_XYZ& p) { for (int x = 0; x < 3; ++x) h[x] = p.Coord(x + 1); };
    std::vector<gp_XYZ> middles, facing;
    for (int k = 0; k < nk; ++k) {
        const Frame f = rail ? rail->frame(along[k]) : Frame();
        middles.push_back(f.back(cuts[k].middle - f.o)); facing.push_back(f.back(cuts[k].n));
        for (Poles& p : poles) {
            for (H4& h : p.rows[k]) put(h, f.back(xyz(h) - f.o * h[3]));
            if (thin) for (H4& h : p.wall[k]) put(h, f.back(xyz(h)));
        }
    }
    for (int e = 0; e < 2; ++e) {
        if (slopes[e].empty()) continue;
        const int k = e ? nk - 1 : 0;
        const double d = e ? -0.004 : 0.004;
        Frame at = frameAt(e), d1, d2;
        for (gp_XYZ* p : {&d1.o, &d1.e[0], &d1.e[1], &d1.e[2], &d2.o, &d2.e[0], &d2.e[1], &d2.e[2]}) *p = gp_XYZ(0, 0, 0);
        if (rail) for (int x = 0; x < 5; ++x) {
            static const double f1[5] = {-25, 48, -36, 16, -3}, f2[5] = {35, -104, 114, -56, 11};
            const Frame f = frameAt(e + d * x);
            const double a = f1[x] / (12 * d), b = f2[x] / (12 * d * d);
            d1.o += f.o * a; d2.o += f.o * b;
            for (int i = 0; i < 3; ++i) { d1.e[i] += f.e[i] * a; d2.e[i] += f.e[i] * b; }
        }
        for (int j = 0; j < nc; ++j) for (size_t i = 0; i < slopes[e][j].size(); ++i) {
            const H4& h = poles[j].rows[k][i];
            put(slopes[e][j][i], at.back(xyz(slopes[e][j][i]) - d1.turn(xyz(h)) - d1.o * h[3]));
            if (!bows[e].empty()) put(bows[e][j][i], at.back(xyz(bows[e][j][i]) - d2.turn(xyz(h)) - d1.turn(xyz(slopes[e][j][i])) * 2 - d2.o * h[3]));
        }
    }
    for (int e = 0; e < 2; ++e) { // Default: the way the parabola through the three profiles nearest the end leaves it
        if (ends[e]->type != LoftOptions::Default) continue;
        const int a = e ? nk - 1 : 0, b = e ? nk - 2 : 1, c = e ? nk - 3 : 2;
        const double x = places[a], y = places[b], z = places[c];
        for (const Poles& p : poles) {
            std::vector<H4> r(p.pullA.size(), H4{0, 0, 0, 0});
            for (const auto& [k, share] : {std::pair<int, double>{a, 1 / (x - y) + 1 / (x - z)}, {b, (x - z) / ((y - x) * (y - z))}, {c, (x - y) / ((z - x) * (z - y))}})
                for (size_t i = 0; i < r.size(); ++i) for (int s = 0; s < 4; ++s) r[i][s] += p.rows[k][i][s] * share;
            slopes[e].push_back(r);
        }
    }
    if (!bows[0].empty() || !bows[1].empty()) // less what the blend bends by itself there
        for (int e = 0; e < 2; ++e) for (size_t j = 0; j < bows[e].size(); ++j) for (size_t i = 0; i < bows[e][j].size(); ++i) for (int x = 0; x < 4; ++x) {
            const int place = e ? nk - 1 : 0;
            double own = 0;
            for (int k = 0; k < nk; ++k) own += blend.bend[k][place] * poles[j].rows[k][i][x];
            for (int s = 0; s < 2; ++s) if (!slopes[s].empty()) own += blend.bend[nk + s][place] * slopes[s][j][i][x];
            bows[e][j][i][x] -= own;
        }

    auto planeAt = [&](const std::vector<double>& c, const Frame& f, gp_XYZ& o, gp_XYZ& n) {
        o = n = gp_XYZ(0, 0, 0);
        for (int k = 0; k < nk; ++k) { o += middles[k] * c[k]; n += facing[k] * c[k]; }
        o = f.o + f.turn(o); n = f.turn(n);
    };
    // A guide's place at v: where the profiles' turning plane crosses it, or, if it bends back across that plane, by its length.
    auto expected = [&](int g, double v) { int k = 0; while (k + 2 < nk && v > places[k + 1]) ++k; return hits[g][k] + (hits[g][k + 1] - hits[g][k]) * (v - places[k]) / (places[k + 1] - places[k]); };
    auto crossing = [&](int g, double v) {
        for (int k = 0; k < nk; ++k) if (std::abs(v - places[k]) < 1e-13) return hits[g][k];
        int k = 0;
        while (k + 2 < nk && v > places[k + 1]) ++k;
        const double lo = hits[g][k], hi = hits[g][k + 1], aim = expected(g, v);
        gp_XYZ o, n;
        planeAt(blend.parts(v), frameAt(v), o, n);
        return gs[g].cross(o, n, 0, [&](double w) { return w < lo - 1e-9 || w > hi + 1e-9 ? 1e300 : std::abs(w - aim); });
    };
    std::vector<bool> byLength(ng, false);
    std::vector<std::vector<double>> run(ng); // its length up to each profile
    std::vector<std::unique_ptr<Rail>> rails(ng); // only to measure along it
    for (int g = 0; g < ng; ++g) {
        rails[g] = std::make_unique<Rail>(gs[g].track);
        for (int k = 0; k < nk; ++k) run[g].push_back(rails[g]->length(hits[g][k]));
        double was = hits[g][0];
        for (int s = 1; s <= 300 && !byLength[g]; ++s) {
            const double now = crossing(g, s / 300.0);
            if (now < was - 1e-9 || (gs[g].track.at(std::max(now, 0.0)) - gs[g].track.at(was)).Modulus() > rails[g]->lengths.back() * 0.1) byLength[g] = true;
            was = now;
        }
    }
    auto place = [&](int g, double v) {
        if (!byLength[g]) { const double w = crossing(g, v); return w < 0 ? expected(g, v) : w; }
        for (int k = 0; k < nk; ++k) if (std::abs(v - places[k]) < 1e-13) return hits[g][k];
        const std::vector<double> c = blend.parts(v);
        double l = 0;
        for (int k = 0; k < nk; ++k) l += c[k] * run[g][k];
        return rails[g]->place(std::clamp(l, 0.0, rails[g]->lengths.back()));
    };

    // All the poles at v: the profiles' blend, then moved. The move is the smallest one, as a shift and a stretch of the
    // whole section, that brings it to the guides; what no stretch can reach goes from guide to guide along the outline.
    // With an influence shorter than Global there's no stretch, and each guide pulls only as far as it reaches.
    // The walls' ways come after the poles.
    const int rowSize = thin ? 2 * total : total;
    auto moved = [&](double v) {
        const std::vector<double> c = blend.parts(v);
        const Frame f = frameAt(v);
        std::vector<H4> r(rowSize, H4{0, 0, 0, 0});
        auto add = [&](int at, const std::vector<H4>& row, double k) { if (k) for (size_t i = 0; i < row.size(); ++i) for (int x = 0; x < 4; ++x) r[at + i][x] += k * row[i][x]; };
        const double h0 = places[1], h1 = 1 - places[nk - 2], x0 = v / h0, x1 = (1 - v) / h1;
        const double b0 = x0 < 1 ? v * v / 2 * std::pow(1 - x0, 3) : 0, b1 = x1 < 1 ? (1 - v) * (1 - v) / 2 * std::pow(1 - x1, 3) : 0;
        for (int j = 0; j < nc; ++j) {
            const Poles& p = poles[j];
            for (int k = 0; k < nk; ++k) { add(p.at, p.rows[k], c[k]); if (thin) add(total + p.at, p.wall[k], c[k]); }
            for (int e = 0; e < 2; ++e) { if (!slopes[e].empty()) add(p.at, slopes[e][j], c[nk + e]); if (!bows[e].empty()) add(p.at, bows[e][j], e ? b1 : b0); }
        }
        if (rail) for (int i = 0; i < rowSize; ++i) put(r[i], i < total ? f.turn(xyz(r[i])) + f.o * r[i][3] : f.turn(xyz(r[i])));
        if (!ng) return r;
        auto spot = [&](int i) { return xyz(r[i]) / r[i][3]; };
        gp_XYZ o, n;
        planeAt(c, f, o, n);
        std::vector<gp_XYZ> q(ng), off(ng), pull(ng, gp_XYZ(0, 0, 0));
        double reach = 0;
        for (int g = 0; g < ng; ++g) {
            const gp_XYZ p = spot(start[g] >= 0 ? poles[start[g]].at : total - 1);
            q[g] = p - o;
            off[g] = gs[g].track.at(place(g, v)) - p;
            reach += q[g].SquareModulus() / ng;
        }
        reach = std::max(reach, size * size * 1e-6);
        for (int turn = 0; turn < 4 && opt.influence == LoftOptions::Global; ++turn) { // repeated, so the small number that keeps it solvable drops out
            std::vector<std::vector<double>> m(ng, std::vector<double>(ng));
            std::vector<gp_XYZ> b = off;
            for (int i = 0; i < ng; ++i) for (int j = 0; j < ng; ++j) m[i][j] = 1 + q[i].Dot(q[j]) / reach + (i == j ? 1e-5 : 0);
            solveLinear(m, b);
            for (int i = 0; i < ng; ++i) { pull[i] += b[i]; for (int j = 0; j < ng; ++j) off[i] -= b[j] * (1 + q[i].Dot(q[j]) / reach); }
        }
        for (int j = 0; j < nc; ++j)
            for (size_t i = 0; i < poles[j].pullA.size(); ++i) {
                H4& h = r[poles[j].at + i];
                const gp_XYZ p = spot(poles[j].at + (int)i) - o;
                const int a = columns[j].from, b = columns[j].to;
                gp_XYZ move(0, 0, 0);
                if (a >= 0) move += off[a] * poles[j].pullA[i];
                if (b >= 0) move += off[b] * poles[j].pullB[i];
                for (int g = 0; g < ng; ++g) move += pull[g] * (1 + p.Dot(q[g]) / reach);
                for (int x = 0; x < 3; ++x) h[x] += move.Coord(x + 1) * h[3];
            }
        return r;
    };
    // Guide tangency: the surface leaves each guide the way asked, by moving the pole beside it. At a profile its own
    // outline stays as drawn, so where that doesn't run the way asked, the surface eases out of it.
    std::vector<gp_XYZ> across_(ng, gp_XYZ(0, 0, 0));
    std::vector<std::vector<TopoDS_Face>> guideFaces(ng);
    for (int g = 0; g < ng; ++g) {
        const std::string name = "guide curve " + std::to_string(g + 1);
        const LoftOptions::End& how = guideEnd(g);
        if (!how.type) continue;
        if (how.type == LoftOptions::Direction) across_[g] = how.dir;
        else if (how.type == LoftOptions::Normal) {
            BRepLib_FindSurface flat(opt.guides[g], -1, true);
            Handle(Geom_Plane) plane = flat.Found() ? Handle(Geom_Plane)::DownCast(flat.Surface()) : Handle(Geom_Plane)();
            if (plane.IsNull()) return name + " isn't flat, so the loft can't be square to its plane.";
            across_[g] = plane->Axis().Direction().XYZ();
        } else {
            for (const TopoDS_Face& face : opt.faces) {
                bool on = true;
                for (double x : {0.5, 0.15, 0.85}) {
                    BRepExtrema_DistShapeShape d(BRepBuilderAPI_MakeVertex(gp_Pnt(gs[g].track.at(x * gs[g].track.count()))).Shape(), face);
                    if (!d.IsDone() || d.Value() > touch * 0.1) { on = false; break; }
                }
                if (on) guideFaces[g].push_back(face);
            }
            if (guideFaces[g].empty()) return name + " doesn't lie on a face to be tangent to.";
        }
    }
    auto tie = [&](const std::vector<H4>& r, double v) {
        std::vector<gp_XYZ> d;
        for (int g = 0; g < ng; ++g) for (int side = 0; side < 2; ++side) {
            const int j = start[g] >= 0 ? (side ? start[g] - 1 : start[g]) : side ? nc - 1 : -1;
            const int col = j < 0 && side && closed ? nc - 1 : j;
            if (col < 0) { d.push_back(gp_XYZ(0, 0, 0)); continue; }
            const int nu = (int)poles[col].pullA.size(), a = poles[col].at + (side ? nu - 1 : 0), b = side ? a - 1 : a + 1;
            const gp_XYZ p = xyz(r[a]) / r[a][3], way = xyz(r[b]) / r[b][3] - p;
            gp_XYZ to = across_[g];
            if (!guideFaces[g].empty()) { const gp_XYZ n = normalAt(guideFaces[g][guideEnd(g).flip && guideFaces[g].size() > 1 ? 1 : 0], p); to = way - n * n.Dot(way); }
            else if (guideEnd(g).angle) { gp_XYZ on; gs[g].track.at(std::clamp(place(g, v), 1e-9, gs[g].track.count() - 1e-9), &on); on.Normalize(); to = to * std::cos(guideEnd(g).angle) + on.Crossed(to) * std::sin(guideEnd(g).angle); }
            if (to.Dot(way) < 0) to.Reverse();
            d.push_back(to.Modulus() < 1e-12 ? gp_XYZ(0, 0, 0) : to.Normalized() * way.Modulus() * guideEnd(g).length - way);
        }
        return d;
    };
    std::vector<std::vector<gp_XYZ>> tied;
    if (guideTied) for (int k = 0; k < nk; ++k) tied.push_back(tie(moved(places[k]), places[k]));
    auto row = [&](double v) {
        std::vector<H4> r = moved(v);
        if (tied.empty()) return r;
        std::vector<gp_XYZ> d = tie(r, v);
        const std::vector<double> c = blend.parts(v);
        for (int g = 0; g < ng; ++g) for (int side = 0; side < 2; ++side) {
            int col = start[g] >= 0 ? (side ? start[g] - 1 : start[g]) : side ? nc - 1 : -1;
            if (col < 0 && side && closed) col = nc - 1;
            if (col < 0) continue;
            gp_XYZ m = d[2 * g + side];
            for (int k = 0; k < nk; ++k) m -= tied[k][2 * g + side] * c[k];
            H4& h = r[poles[col].at + (side ? (int)poles[col].pullA.size() - 2 : 1)];
            for (int x = 0; x < 3; ++x) h[x] += m.Coord(x + 1) * h[3];
        }
        return r;
    };

    // Along the loft it's cut where a guide or the centerline goes from one of its curves to the next.
    std::vector<double> legs = {0, 1};
    auto cutAt = [&](double v) { for (double p : places) if (std::abs(p - v) < 1e-7) v = p; legs.push_back(v); };
    for (int g = 0; g < ng; ++g)
        for (int j = 1; j < gs[g].track.count(); ++j) {
            if (j <= hits[g][0] + 1e-6 || j >= hits[g][nk - 1] - 1e-6) continue;
            double lo = 0, hi = 1;
            for (int s = 0; s < 60; ++s) { const double m = (lo + hi) / 2; (place(g, m) < j ? lo : hi) = m; }
            cutAt((lo + hi) / 2);
        }
    if (rail) for (int j = 1; j < rail->track.count(); ++j) if (const double v = (rail->lengths[j] - along[0]) / (along[nk - 1] - along[0]); v > 1e-6 && v < 1 - 1e-6) cutAt(v);
    std::sort(legs.begin(), legs.end());
    legs.erase(std::unique(legs.begin(), legs.end(), [](double a, double b) { return b - a < 1e-7; }), legs.end());
    legs.back() = 1;

    const double near_ = std::max(size * 1e-5, 1e-9), tol = std::max(size * (opt.micro ? 1e-7 : 1e-6), 1e-10);
    const char* failed = "the loft failed with these settings. Do its profiles or guides cross each other?";
    std::vector<double> layers = {0};
    if (thin) layers = opt.thinSide == 0 ? std::vector<double>{0, opt.thin} : opt.thinSide == 1 ? std::vector<double>{0, -opt.thin} : opt.thinSide == 3 ? std::vector<double>{-opt.thin2, opt.thin} : std::vector<double>{-opt.thin / 2, opt.thin / 2};
    using Surfs = std::vector<Handle(Geom_BSplineSurface)>; // one a leg
    std::vector<std::vector<Surfs>> sheets(layers.size(), std::vector<Surfs>(nc));
    std::vector<Surfs> walls(thin && !closed ? 2 : 0);
    auto mix = [&](std::vector<H4>& to, const std::vector<H4>& r, double k) { for (int i = 0; i < rowSize; ++i) for (int x = 0; x < 4; ++x) to[i][x] += r[i][x] * k; };
    const std::vector<H4> zero(rowSize, H4{0, 0, 0, 0});
    std::vector<H4> joint = row(0);
    for (size_t l = 0; l + 1 < legs.size(); ++l) {
        std::vector<double> base = {legs[l]};
        for (double p : places) if (p > legs[l] + 1e-7 && p < legs[l + 1] - 1e-7) base.push_back(p);
        base.push_back(legs[l + 1]);
        std::vector<double> knots;
        std::vector<std::vector<H4>> at, slope;
        for (int cut = 1; cut <= (opt.micro ? 128 : 64); cut *= 2) {
            knots.clear(); at.clear(); slope.clear();
            for (size_t b = 0; b + 1 < base.size(); ++b) {
                const int n = rail && opt.sections > 0 ? std::max(1, (int)std::lround(opt.sections * (base[b + 1] - base[b]))) : cut;
                for (int s = 0; s < n; ++s) knots.push_back(base[b] + (base[b + 1] - base[b]) * s / n);
            }
            knots.push_back(base.back());
            for (double v : knots) { at.push_back(row(v)); slope.push_back(zero); }
            const int spans = (int)knots.size() - 1;
            for (int s = 0; s < spans; ++s) { // its slope at both ends, from inside; shared ends take the middle of the two
                const double h = knots[s + 1] - knots[s], d = h * 0.01;
                static const double f[5] = {-25, 48, -36, 16, -3};
                for (int end = 0; end < 2; ++end) {
                    const int i = s + end;
                    const double share = i == 0 || i == spans ? 1 : 0.5, step = end ? -d : d;
                    for (int x = 0; x < 5; ++x) mix(slope[i], x ? row(knots[i] + step * x) : at[i], share * f[x] / (12 * step));
                }
            }
            if (rail && opt.sections > 0) break; // as many as asked, however close it comes
            double worst = 0;
            for (int s = 0; s < spans; ++s)
                for (double x : {0.21, 0.5, 0.79}) {
                    const double h = knots[s + 1] - knots[s], x2 = x * x, x3 = x2 * x;
                    std::vector<H4> d = row(knots[s] + h * x);
                    mix(d, at[s], -(2 * x3 - 3 * x2 + 1)); mix(d, slope[s], -(x3 - 2 * x2 + x) * h); mix(d, at[s + 1], -(3 * x2 - 2 * x3)); mix(d, slope[s + 1], -(x3 - x2) * h);
                    for (const H4& e : d) worst = std::max(worst, std::abs(e[0]) + std::abs(e[1]) + std::abs(e[2]) + std::abs(e[3]) * size);
                }
            if (worst < tol) break;
        }
        at.front() = joint; // the same to the last bit
        joint = at.back();
        const int spans = (int)knots.size() - 1, nv = 2 * spans + 2;
        std::vector<std::vector<H4>> rows;
        for (int s = 0; s <= spans; ++s) {
            if (s) { rows.push_back(at[s]); mix(rows.back(), slope[s], -(knots[s] - knots[s - 1]) / 3); }
            if (!s || s == spans) rows.push_back(at[s]);
            if (s < spans) { rows.push_back(at[s]); mix(rows.back(), slope[s], (knots[s + 1] - knots[s]) / 3); }
        }
        NCollection_Array1<double> vk(1, spans + 1);
        NCollection_Array1<int> vm(1, spans + 1);
        for (int s = 0; s <= spans; ++s) { vk(s + 1) = knots[s]; vm(s + 1) = s == 0 || s == spans ? 4 : 2; }
        auto make = [&](int nu, int degree, const std::vector<double>& ku, const std::vector<int>& mu, const std::function<std::pair<int, double>(int)>& pole) { // pole: which, and how far out in the wall
            NCollection_Array2<gp_Pnt> pts(1, nu, 1, nv);
            NCollection_Array2<double> weights(1, nu, 1, nv);
            for (int u = 0; u < nu; ++u)
                for (int v = 0; v < nv; ++v) {
                    const auto [i, d] = pole(u);
                    const H4& h = rows[v][i];
                    if (h[3] < 1e-9) return Handle(Geom_BSplineSurface)();
                    gp_XYZ p = xyz(h);
                    if (d) p += xyz(rows[v][total + i]) * d;
                    pts(u + 1, v + 1) = gp_Pnt(p / h[3]);
                    weights(u + 1, v + 1) = h[3];
                }
            NCollection_Array1<double> uk(1, (int)ku.size());
            NCollection_Array1<int> um(1, (int)ku.size());
            for (size_t i = 0; i < ku.size(); ++i) { uk((int)i + 1) = ku[i]; um((int)i + 1) = mu[i]; }
            return Handle(Geom_BSplineSurface)(new Geom_BSplineSurface(pts, weights, uk, vk, um, vm, degree, 3));
        };
        for (size_t y = 0; y < layers.size(); ++y) for (int j = 0; j < nc; ++j) {
            const Poles& p = poles[j];
            sheets[y][j].push_back(make((int)p.pullA.size(), p.degree, p.knots, p.mults, [&](int u) { return std::pair<int, double>(p.at + u, layers[y]); }));
            if (sheets[y][j].back().IsNull()) return failed;
        }
        for (size_t w = 0; w < walls.size(); ++w) {
            walls[w].push_back(make(2, 1, {0, 1}, {2, 2}, [&](int u) { return std::pair<int, double>(w ? total - 1 : 0, layers[u]); }));
            if (walls[w].back().IsNull()) return failed;
        }
    }
    opt.rings.clear();
    const int rings = opt.sections > 0 ? opt.sections : 20;
    if (rail) for (int s = 0; s <= rings; ++s) {
        const std::vector<H4> r = row(double(s) / rings);
        std::vector<std::array<double, 3>> line;
        for (const Poles& p : poles) for (int x = 0; x <= 16; ++x) {
            gp_XYZ sum(0, 0, 0);
            double w = 0;
            for (size_t i = 0; i < p.pullA.size(); ++i) { const double b = x == 16 ? (i + 1 == p.pullA.size() ? 1 : 0) : basis(p.flat, p.degree, (int)i, x / 16.0); sum += xyz(r[p.at + i]) * b; w += r[p.at + i][3] * b; }
            line.push_back({sum.X() / w, sum.Y() / w, sum.Z() / w});
        }
        opt.rings.push_back(line);
    }
    // Merge tangent faces: neighbors that meet smoothly all along, in every layer, become one.
    std::vector<int> numbers(nc);
    for (int j = 0; j < nc; ++j) numbers[j] = j + 1;
    for (int j = opt.merge ? nc - 1 : 0; j > 0; --j) {
        bool one = true;
        for (const auto& sheet : sheets) for (size_t l = 0; l < sheet[j].size() && one; ++l)
            for (int x = 0; x <= 8 && one; ++x) {
                const Handle(Geom_BSplineSurface) &a = sheet[j - 1][l], &b = sheet[j][l];
                const double v = a->VKnot(1) + (a->VKnot(a->NbVKnots()) - a->VKnot(1)) * x / 8;
                gp_Pnt p;
                gp_Vec u1, u2, v1;
                a->D1(a->UKnot(a->NbUKnots()), v, p, u1, v1); b->D1(b->UKnot(1), v, p, u2, v1);
                one = u1.Crossed(v1).Magnitude() > 1e-12 && u2.Crossed(v1).Magnitude() > 1e-12 && u1.Crossed(v1).Angle(u2.Crossed(v1)) < 2e-3;
            }
        if (!one) continue;
        for (auto& sheet : sheets) { for (size_t l = 0; l < sheet[j].size(); ++l) sheet[j - 1][l] = joined(sheet[j - 1][l], sheet[j][l], tol); sheet.erase(sheet.begin() + j); }
        numbers.erase(numbers.begin() + j);
    }

    BRepBuilderAPI_Sewing sew(near_);
    auto add = [&](const Surfs& surfs, int number, const char* kind) {
        for (size_t l = 0; l < surfs.size(); ++l) {
            BRepBuilderAPI_MakeFace mf(surfs[l], near_);
            if (!mf.IsDone()) return false;
            out.sides.push_back({mf.Face(), number, (int)l + 1, kind});
            sew.Add(mf.Face());
        }
        return true;
    };
    for (size_t y = 0; y < layers.size(); ++y) for (size_t j = 0; j < sheets[y].size(); ++j) if (!add(sheets[y][j], numbers[j], y ? "wall" : "side")) return failed;
    for (size_t w = 0; w < walls.size(); ++w) if (!add(walls[w], (int)w + 1, "edge")) return failed;
    for (int end = 0; end < 2 && solid && !loop; ++end) {
        auto line = [&](const Surfs& s) { return BRepBuilderAPI_MakeEdge((end ? s.back() : s.front())->VIso(end)).Edge(); };
        std::vector<TopoDS_Wire> rims;
        NCollection_List<TopoDS_Shape> edges;
        auto close = [&] { BRepBuilderAPI_MakeWire w; w.Add(edges); if (w.IsDone()) rims.push_back(w.Wire()); edges.Clear(); return w.IsDone(); };
        for (const auto& sheet : sheets) { for (const Surfs& s : sheet) edges.Append(line(s)); if (closed && !close()) return failed; }
        if (!closed) { for (const Surfs& s : walls) edges.Append(line(s)); if (!close()) return failed; }
        if (rims.size() == 2 && layers[1] > 0) std::swap(rims[0], rims[1]); // the outer one first
        const Cut& c = cuts[end ? nk - 1 : 0];
        BRepBuilderAPI_MakeFace mf(gp_Pln(gp_Pnt(c.middle), gp_Dir(c.n)), rims[0]);
        if (rims.size() == 2) mf.Add(rims[1]);
        if (!mf.IsDone()) return failed;
        ShapeFix_Face fix(mf.Face());
        fix.FixOrientation();
        (end ? out.last : out.first) = fix.Face();
        sew.Add(end ? out.last : out.first);
    }
    sew.Perform();
    out.shape = sew.SewedShape();
    if (out.shape.IsNull()) return failed;
    auto now = [&](TopoDS_Shape& f) { if (!f.IsNull() && sew.IsModifiedSubShape(f)) f = sew.ModifiedSubShape(f); };
    for (LoftMaker::Side& s : out.sides) now(s.face);
    now(out.first); now(out.last);
    if (solid) {
        std::vector<std::pair<double, TopoDS_Solid>> bodies;
        auto body = [&](const TopoDS_Shape& shell) {
            TopoDS_Solid b;
            if (!outward(shell, b)) return false;
            GProp_GProps g;
            BRepGProp::VolumeProperties(b, g);
            bodies.push_back({g.Mass(), b});
            return true;
        };
        for (TopExp_Explorer e(out.shape, TopAbs_SHELL); e.More(); e.Next()) if (!body(e.Current())) return failed;
        for (TopExp_Explorer e(out.shape, TopAbs_FACE, TopAbs_SHELL); e.More(); e.Next()) { // a face closed on itself both ways
            TopoDS_Shell shell;
            BRep_Builder b;
            b.MakeShell(shell); b.Add(shell, e.Current()); shell.Closed(true);
            if (!body(shell)) return failed;
        }
        if (bodies.empty()) return failed;
        std::sort(bodies.begin(), bodies.end(), [](const auto& a, const auto& b) { return a.first > b.first; });
        out.shape = bodies[0].second;
        if (loop && thin && bodies.size() == 2) { // a closed thin loft is hollow: its inside is a second shell
            BRep_Builder().Add(out.shape, TopExp_Explorer(bodies[1].second, TopAbs_SHELL).Current().Reversed());
        } else if (bodies.size() > 1) return failed;
    }
    return {};
}

std::string guidedSweep(const TopoDS_Shape& profile, bool solid, const gp_Dir& normal, const TopoDS_Wire& spine, const std::vector<TopoDS_Wire>& guideWires, SweepMaker& out) {
    if (guideWires.empty() || (int)guideWires.size() > kMaxGuides) return "a sweep takes one to three guide curves.";
    Sweeper sw(spine);
    Track& path = sw.path;
    if (!path.count()) return "its path has no curves.";
    // The profile's size and middle, from points along it.
    std::vector<gp_XYZ> outline;
    for (TopExp_Explorer e(profile, TopAbs_EDGE); e.More(); e.Next()) {
        if (BRep_Tool::Degenerated(TopoDS::Edge(e.Current()))) continue;
        BRepAdaptor_Curve c(TopoDS::Edge(e.Current()));
        for (int k = 0; k <= 16; ++k) outline.push_back(c.Value(c.FirstParameter() + (c.LastParameter() - c.FirstParameter()) * k / 16).XYZ());
    }
    if (outline.empty()) return "its profile has no curves.";
    gp_XYZ middle(0, 0, 0);
    for (const gp_XYZ& p : outline) middle += p / (double)outline.size();
    // The path's start is the end nearest the profile.
    if (path.closed) path.startNear(middle);
    else if ((path.point(path.count() - 1, 1) - middle).Modulus() < (path.point(0, 0) - middle).Modulus() * (1 - 1e-9)) path.reverse();
    sw.p0 = path.point(0, 0, &sw.d0);
    sw.d0.Normalize();
    across(sw.d0, sw.e1, sw.e2);
    sw.size = 0;
    for (const gp_XYZ& p : outline) sw.size = std::max(sw.size, (p - middle).Modulus());
    sw.size = std::max(sw.size, 1e-9);
    sw.eps = sw.size * 1e-6;
    // The planes the profile sits on along the path: its own at the start, square to the path where a smooth path goes on,
    // and halfway between the two ways at a sharp corner.
    const double facing = sw.d0.Dot(normal.XYZ());
    if (std::abs(facing) < 1e-3) return "its profile lies along its path. Draw it on a plane across the path's start.";
    const gp_XYZ tilt = normal.XYZ() / -facing + sw.d0; // square to the path there, as every slope: a part along it would tip the plane as the path turns
    sw.h = (middle - sw.p0).Dot(normal.XYZ()) / facing;
    const int n = path.count();
    sw.slopes.assign(n, {gp_XYZ(0, 0, 0), gp_XYZ(0, 0, 0)});
    for (int i = 0; i < n; ++i) {
        const int j = (i + 1) % n;
        if (i + 1 == n && !path.closed) break;
        gp_XYZ in, on;
        path.point(i, 1, &in); path.point(j, 0, &on);
        in.Normalize(); on.Normalize();
        if ((in - on).Modulus() < 1e-6) { if (!j) sw.slopes[i][1] = sw.slopes[0][0] = tilt; continue; }
        const gp_XYZ m = in + on;
        if (m.Modulus() < 1e-3) return "its path doubles back on itself at a corner.";
        sw.slopes[i][1] = m / -in.Dot(m) + in;
        sw.slopes[j][0] = m / -on.Dot(m) + on;
    }
    if (!path.closed) sw.slopes[0][0] = tilt;

    for (const TopoDS_Wire& w : guideWires) {
        sw.guides.emplace_back(w);
        Guide& g = sw.guides.back();
        if (!g.track.count()) return "a guide curve has no curves.";
        const Sweeper::Place a = sw.place(0, 0);
        g.startHit = g.cross(a.p, a.n, sw.eps, [&](double place) { // where it meets the profile
            const gp_XYZ p = g.track.at(place);
            double best = 1e300;
            for (const gp_XYZ& q : outline) best = std::min(best, (p - q).Modulus());
            return best;
        });
        if (g.startHit < 0) return "a guide curve doesn't reach the profile's plane.";
        const gp_XYZ q = g.track.at(g.startHit) - sw.p0;
        g.start = q - sw.d0 * q.Dot(sw.d0);
    }
    const std::vector<Guide>& gs = sw.guides;
    auto flat = [&](const gp_XYZ& v) { return V2{v.Dot(sw.e1), v.Dot(sw.e2)}; };
    const double tiny = sw.size * 1e-4;
    if (gs.size() == 1) {
        if (gs[0].start.Modulus() < tiny) return "its guide curve starts on the path, so it can't size the profile. Start it on the profile.";
    } else if (gs.size() == 2) {
        const double a = gs[0].start.Modulus(), b = gs[1].start.Modulus();
        const double turn = a > tiny && b > tiny ? std::abs(cross2(flat(gs[0].start), flat(gs[1].start))) / (a * b) : 0;
        sw.mode = turn > 0.2 ? Sweeper::Stretch : Sweeper::Between;
        if (sw.mode == Sweeper::Between && (gs[0].start - gs[1].start).Modulus() < tiny) return "its guide curves start at the same point.";
    } else {
        sw.mode = Sweeper::Stretch;
        const gp_XYZ a = gs[1].start - gs[0].start, b = gs[2].start - gs[0].start;
        if (std::abs(cross2(flat(a), flat(b))) < 1e-3 * a.Modulus() * b.Modulus() || a.Modulus() < tiny || b.Modulus() < tiny) return "its three guide curves meet the profile in a line. Use two of them.";
    }
    sw.lastPiece = n - 1;
    sw.seeds.resize(gs.size());
    for (size_t g = 0; g < gs.size(); ++g) if (std::string err = sw.follow((int)g); !err.empty()) return err;
    const bool stopped = sw.lastPiece < n - 1 || sw.lastT < 1 - 1e-9;
    if (path.closed && stopped) return "its path is closed, so each guide curve must go all the way round too.";
    const bool ring = path.closed;

    // Pieces of the sweep: a path piece, cut where a guide passes from one of its curves to the next.
    struct Leg { int piece; double t0, t1; std::vector<Section> at, slope; bool tip = false; };
    std::vector<Leg> legs;
    for (int i = 0; i <= sw.lastPiece; ++i) {
        const double end = i == sw.lastPiece ? sw.lastT : 1;
        std::vector<double> cuts = {0, end};
        for (size_t g = 0; g < gs.size(); ++g)
            for (int j = gs[g].track.closed ? 0 : 1; j < gs[g].track.count(); ++j) {
                const gp_XYZ joint = gs[g].track.point(j, 0);
                auto side = [&](double t) { const Sweeper::Place a = sw.place(i, t); return (joint - a.p).Dot(a.n); };
                double prev = side(0);
                for (int k = 1; k <= 200; ++k) {
                    const double t = end * k / 200, now = side(t);
                    if ((prev < 0) != (now < 0)) {
                        double lo = end * (k - 1) / 200, hi = t;
                        for (int s = 0; s < 60; ++s) { const double m = (lo + hi) / 2; ((side(m) < 0) == (prev < 0) ? lo : hi) = m; }
                        const double w = sw.hit((int)g, i, lo, sw.place(i, lo));
                        if (w >= 0 && (gs[g].track.at(w) - joint).Modulus() < sw.size * 1e-4) cuts.push_back(lo);
                    }
                    prev = now;
                }
            }
        std::sort(cuts.begin(), cuts.end());
        for (size_t k = 0; k + 1 < cuts.size(); ++k) {
            if (cuts[k + 1] - cuts[k] < 1e-6) { if (k + 2 == cuts.size() && !legs.empty() && legs.back().piece == i) legs.back().t1 = cuts[k + 1]; else cuts[k + 1] = cuts[k]; continue; }
            legs.push_back({i, cuts[k], cuts[k + 1]});
        }
    }
    if (legs.empty()) return "a guide curve stops at the profile. Is it drawn along the path?";

    // Each leg's sections as a smooth run of cubics, with more of them until they follow the true sections closely.
    const double tol = std::max(sw.size * 1e-6, 1e-10);
    for (size_t l = 0; l < legs.size(); ++l) {
        Leg& leg = legs[l];
        const double len = leg.t1 - leg.t0;
        auto at = [&](double v) { return sw.section(leg.piece, leg.t0 + len * std::clamp(v, 0.0, 1.0)); };
        auto slope = [&](double v) {
            const double s = 1e-3;
            if (v > 2 * s && v < 1 - 2 * s) return (at(v - 2 * s) + at(v - s) * -8 + at(v + s) * 8 + at(v + 2 * s) * -1) * (1 / (12 * s));
            const double d = v < 0.5 ? s : -s;
            return (at(v) * -25 + at(v + d) * 48 + at(v + 2 * d) * -36 + at(v + 3 * d) * 16 + at(v + 4 * d) * -3) * (1 / (12 * d));
        };
        for (int spans = 1; spans <= 64; spans *= 2) {
            leg.at.clear(); leg.slope.clear();
            for (int k = 0; k <= spans; ++k) { leg.at.push_back(at(double(k) / spans)); leg.slope.push_back(slope(double(k) / spans)); }
            double worst = 0;
            for (int k = 0; k < spans; ++k)
                for (double x : {0.21, 0.5, 0.79}) {
                    const double w = 1.0 / spans, x2 = x * x, x3 = x2 * x;
                    const Section s = leg.at[k] * (2 * x3 - 3 * x2 + 1) + leg.slope[k] * ((x3 - 2 * x2 + x) * w) + leg.at[k + 1] * (3 * x2 - 2 * x3) + leg.slope[k + 1] * ((x3 - x2) * w);
                    worst = std::max(worst, gap(s, at((k + x) * w), sw.size));
                }
            if (worst < tol) break;
        }
        for (size_t k = 0; k < leg.at.size(); ++k) {
            const double area = leg.at[k].c1.Crossed(leg.at[k].c2).Modulus();
            if (area > 1e-9) continue;
            const bool end = l + 1 == legs.size() && k + 1 == leg.at.size() && !ring;
            if (!end || leg.at[k].c1.Modulus() + leg.at[k].c2.Modulus() > 1e-4) return "a guide curve meets the path before its end, which leaves the profile no width there.";
            leg.tip = true;
            leg.at[k].c1 = leg.at[k].c2 = gp_XYZ(0, 0, 0);
        }
    }
    if (ring) { legs.back().at.back() = legs.front().at.front(); }
    for (size_t l = 0; l + 1 < legs.size(); ++l) legs[l].at.back() = legs[l + 1].at.front(); // the same to the last bit

    const double near_ = std::max(sw.size * 1e-5, 1e-9);
    BRepBuilderAPI_Sewing sew(near_);
    struct Made { TopoDS_Edge from; TopoDS_Face face; };
    BRep_Builder bb;
    TopoDS_Compound all, firsts, lasts;
    bb.MakeCompound(all); bb.MakeCompound(firsts); bb.MakeCompound(lasts);
    int solids = 0;
    TopoDS_Shape only;

    // One loop or chain of the profile: its side faces, and its outline at both ends.
    auto sides = [&](const TopoDS_Wire& wire, std::vector<Made>& made, BRepBuilderAPI_MakeWire& start, BRepBuilderAPI_MakeWire& end) -> bool {
        for (BRepTools_WireExplorer ee(wire); ee.More(); ee.Next()) {
            const TopoDS_Edge edge = ee.Current();
            double a, b;
            Handle(Geom_Curve) curve = BRep_Tool::Curve(edge, a, b);
            if (curve.IsNull()) continue;
            Handle(Geom_BSplineCurve) c = GeomConvert::CurveToBSplineCurve(new Geom_TrimmedCurve(curve, a, b));
            if (c->IsPeriodic()) c->SetNotPeriodic();
            const int nu = c->NbPoles();
            NCollection_Array1<double> uk(1, c->NbKnots());
            NCollection_Array1<int> um(1, c->NbKnots());
            for (int k = 1; k <= c->NbKnots(); ++k) { uk(k) = c->Knot(k); um(k) = c->Multiplicity(k); }
            for (size_t l = 0; l < legs.size(); ++l) {
                const Leg& leg = legs[l];
                const int spans = (int)leg.at.size() - 1, nv = 2 * spans + 2;
                std::vector<Section> rows;
                const double w = 1.0 / (3 * spans);
                rows.push_back(leg.at[0]);
                rows.push_back(leg.at[0] + leg.slope[0] * w);
                for (int k = 1; k < spans; ++k) { rows.push_back(leg.at[k] + leg.slope[k] * -w); rows.push_back(leg.at[k] + leg.slope[k] * w); }
                rows.push_back(leg.at[spans] + leg.slope[spans] * -w);
                rows.push_back(leg.at[spans]);
                NCollection_Array2<gp_Pnt> poles(1, nu, 1, nv);
                NCollection_Array2<double> weights(1, nu, 1, nv);
                for (int u = 1; u <= nu; ++u) {
                    const gp_XYZ q = c->Pole(u).XYZ() - sw.p0;
                    const double q1 = q.Dot(sw.e1), q2 = q.Dot(sw.e2);
                    for (int v = 1; v <= nv; ++v) { poles(u, v) = gp_Pnt(rows[v - 1].o + rows[v - 1].c1 * q1 + rows[v - 1].c2 * q2); weights(u, v) = c->Weight(u); }
                }
                NCollection_Array1<double> vk(1, spans + 1);
                NCollection_Array1<int> vm(1, spans + 1);
                for (int k = 0; k <= spans; ++k) { vk(k + 1) = double(k) / spans; vm(k + 1) = k == 0 || k == spans ? 4 : 2; }
                Handle(Geom_BSplineSurface) s = new Geom_BSplineSurface(poles, weights, uk, vk, um, vm, c->Degree(), 3);
                BRepBuilderAPI_MakeFace mf(s, near_);
                if (!mf.IsDone()) return false;
                made.push_back({edge, mf.Face()});
                if (!l) start.Add(BRepBuilderAPI_MakeEdge(s->VIso(0)).Edge());
                if (l + 1 == legs.size() && !leg.tip) end.Add(BRepBuilderAPI_MakeEdge(s->VIso(1)).Edge());
            }
        }
        return !made.empty();
    };
    auto record = [&](BRepBuilderAPI_Sewing& sewn, const std::vector<Made>& made) {
        for (const Made& m : made) {
            if (!out.made.IsBound(m.from)) out.made.Bind(m.from, NCollection_List<TopoDS_Shape>());
            out.made.ChangeFind(m.from).Append(sewn.IsModifiedSubShape(m.face) ? sewn.ModifiedSubShape(m.face) : TopoDS_Shape(m.face));
        }
    };
    const char* failed = "the sweep along its guide curves failed. Does the profile cross itself on a tight bend?";
    if (!solid) {
        std::vector<Made> made;
        BRepBuilderAPI_MakeWire start, end;
        if (!sides(TopoDS::Wire(profile), made, start, end)) return failed;
        for (const Made& m : made) sew.Add(m.face);
        sew.Perform();
        out.shape = sew.SewedShape();
        record(sew, made);
        return out.shape.IsNull() ? failed : "";
    }
    for (TopExp_Explorer fe(profile, TopAbs_FACE); fe.More(); fe.Next()) {
        const TopoDS_Face face = TopoDS::Face(fe.Current());
        const TopoDS_Wire outer = BRepTools::OuterWire(face);
        std::vector<TopoDS_Wire> loops = {outer};
        for (TopExp_Explorer we(face, TopAbs_WIRE); we.More(); we.Next()) if (!we.Current().IsSame(outer)) loops.push_back(TopoDS::Wire(we.Current()));
        TopoDS_Solid body;
        if (ring) { // no ends: each loop closes on itself, the holes' shells facing in
            bb.MakeSolid(body);
            for (size_t k = 0; k < loops.size(); ++k) {
                std::vector<Made> made;
                BRepBuilderAPI_MakeWire start, end;
                if (!sides(loops[k], made, start, end)) return failed;
                BRepBuilderAPI_Sewing one(near_);
                for (const Made& m : made) one.Add(m.face);
                one.Perform();
                record(one, made);
                // One curve round one closed path is a single face that closes on itself: sewing leaves it a face.
                TopoDS_Shape sewn = one.SewedShape();
                if (!sewn.IsNull() && sewn.ShapeType() == TopAbs_FACE) { TopoDS_Shell lone; bb.MakeShell(lone); bb.Add(lone, sewn); lone.Closed(BRep_Tool::IsClosed(lone)); sewn = lone; }
                TopExp_Explorer shell(sewn, TopAbs_SHELL);
                TopoDS_Solid alone;
                if (!shell.More() || !outward(shell.Current(), alone)) return failed;
                TopExp_Explorer turned(alone, TopAbs_SHELL);
                bb.Add(body, k ? turned.Current().Reversed() : turned.Current());
            }
        } else {
            BRepBuilderAPI_Sewing one(near_);
            std::vector<std::vector<Made>> made(loops.size());
            std::vector<TopoDS_Wire> starts, ends;
            for (size_t k = 0; k < loops.size(); ++k) {
                BRepBuilderAPI_MakeWire start, end;
                if (!sides(loops[k], made[k], start, end)) return failed;
                for (const Made& m : made[k]) one.Add(m.face);
                if (!start.IsDone()) return failed;
                starts.push_back(start.Wire());
                if (legs.back().tip) continue;
                if (!end.IsDone()) return failed;
                ends.push_back(end.Wire());
            }
            auto cap = [&](const std::vector<TopoDS_Wire>& wires, const Sweeper::Place& a, TopoDS_Face& made) {
                BRepBuilderAPI_MakeFace mf(gp_Pln(gp_Pnt(a.p + a.d * sw.h), gp_Dir(a.n)), wires[0]);
                if (!mf.IsDone()) return false;
                for (size_t k = 1; k < wires.size(); ++k) mf.Add(wires[k]);
                ShapeFix_Face fix(mf.Face());
                fix.FixOrientation();
                made = fix.Face();
                return !made.IsNull();
            };
            TopoDS_Face first, last;
            if (!cap(starts, sw.place(0, 0), first)) return failed;
            one.Add(first);
            if (!ends.empty()) { if (!cap(ends, sw.place(sw.lastPiece, sw.lastT), last)) return failed; one.Add(last); }
            one.Perform();
            TopExp_Explorer shell(one.SewedShape(), TopAbs_SHELL);
            if (!shell.More() || !outward(shell.Current(), body)) return failed;
            for (const auto& m : made) record(one, m);
            bb.Add(firsts, one.IsModifiedSubShape(first) ? one.ModifiedSubShape(first) : TopoDS_Shape(first));
            if (!last.IsNull()) bb.Add(lasts, one.IsModifiedSubShape(last) ? one.ModifiedSubShape(last) : TopoDS_Shape(last));
        }
        bb.Add(all, body);
        only = body;
        ++solids;
    }
    if (!solids) return "its profile has no closed area.";
    out.shape = solids == 1 ? only : TopoDS_Shape(all);
    out.first = firsts;
    out.last = lasts;
    return {};
}
