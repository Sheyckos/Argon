// Fill and blend surfaces (patch.h). A blend is exact by construction: at every place along an edge, the face beside it says
// how a line leaving it goes on (FaceJet), and the blend is the polynomial that starts and ends with those.
#include "patch.h"

#include <BRepAdaptor_Curve.hxx>
#include <BRepBuilderAPI_MakeFace.hxx>
#include <BRep_Builder.hxx>
#include <BRep_Tool.hxx>
#include <BSplCLib.hxx>
#include <GCPnts_AbscissaPoint.hxx>
#include <GeomAPI_ProjectPointOnCurve.hxx>
#include <Geom2d_Curve.hxx>
#include <Geom_BSplineSurface.hxx>
#include <Geom2d_BSplineCurve.hxx>
#include <Geom_BSplineCurve.hxx>
#include <Geom_Line.hxx>
#include <Geom_Surface.hxx>
#include <Geom_TrimmedCurve.hxx>
#include <TopExp.hxx>
#include <TopExp_Explorer.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Vertex.hxx>
#include <TopoDS_Wire.hxx>
#include <gp_Ax2.hxx>
#include <algorithm>
#include <array>
#include <cmath>

namespace anvil {
namespace {
const double kDeg = 180 / 3.14159265358979323846;

// The jet of a surface at u, v along a unit direction t of its tangent plane.
bool jetAt(const Handle(Geom_Surface)& s, double u, double v, const gp_XYZ& t, FaceJet& j) {
    gp_Pnt p;
    gp_Vec su, sv, suu, svv, suv;
    s->D2(u, v, p, su, sv, suu, svv, suv);
    const gp_XYZ a = su.XYZ(), b = sv.XYZ();
    gp_XYZ n = a ^ b;
    const double nn = n.Modulus();
    if (nn < 1e-12 * (a.Modulus() * b.Modulus()) || nn < 1e-300) return false;
    n /= nn;
    const double E = a * a, F = a * b, G = b * b, det = E * G - F * F;
    auto inPlane = [&](const gp_XYZ& w, double& x, double& y) { // w's tangent part as x su + y sv
        const double wa = w * a, wb = w * b;
        x = (wa * G - wb * F) / det;
        y = (wb * E - wa * F) / det;
    };
    double x, y, xx, yy;
    inPlane(t, x, y);
    const gp_XYZ second = suu.XYZ() * (x * x) + suv.XYZ() * (2 * x * y) + svv.XYZ() * (y * y);
    inPlane(second * -1.0, xx, yy); // a geodesic doesn't turn within the surface
    j.p = p.XYZ();
    j.n = n;
    j.d1 = t;
    j.k = second * n;
    j.d2 = n * j.k;
    const gp_XYZ third = s->DN(u, v, 3, 0).XYZ() * (x * x * x) + s->DN(u, v, 2, 1).XYZ() * (3 * x * x * y) + s->DN(u, v, 1, 2).XYZ() * (3 * x * y * y) + s->DN(u, v, 0, 3).XYZ() * (y * y * y) +
                         (suu.XYZ() * (x * xx) + suv.XYZ() * (x * yy + y * xx) + svv.XYZ() * (y * yy)) * 3;
    j.dk = third * n;
    // The normal turns along the way: its change against su and sv is minus the second form's.
    const double e = suu.XYZ() * n, f = suv.XYZ() * n, g = svv.XYZ() * n;
    const double na = -(e * x + f * y), nb = -(f * x + g * y);
    const gp_XYZ turn = a * ((na * G - nb * F) / det) + b * ((nb * E - na * F) / det);
    j.d3 = n * j.dk + turn * j.k;
    return true;
}

// The edge as the face holds it, so its orientation says which side the face is on.
bool inFace(const TopoDS_Edge& edge, const TopoDS_Face& face, TopoDS_Edge& held) {
    for (TopExp_Explorer e(face, TopAbs_EDGE); e.More(); e.Next())
        if (e.Current().IsSame(edge)) { held = TopoDS::Edge(e.Current()); return true; }
    return false;
}
bool jetAtParam(const TopoDS_Edge& edge, const TopoDS_Face& face, double t, FaceJet& jet) {
    if (face.IsNull()) { jet = {}; jet.p = BRepAdaptor_Curve(edge).Value(t).XYZ(); return true; } // a curve on its own: only a place
    TopoDS_Edge held;
    if (!inFace(edge, face, held)) return false;
    double a, b;
    const Handle(Geom2d_Curve) on = BRep_Tool::CurveOnSurface(held, face, a, b);
    const Handle(Geom_Surface) s = BRep_Tool::Surface(face);
    if (on.IsNull() || s.IsNull()) return false;
    gp_Pnt2d uv;
    gp_Vec2d d;
    on->D1(std::clamp(t, a, b), uv, d);
    gp_Pnt p;
    gp_Vec su, sv;
    s->D1(uv.X(), uv.Y(), p, su, sv);
    gp_XYZ along = su.XYZ() * d.X() + sv.XYZ() * d.Y(), n = su.XYZ() ^ sv.XYZ();
    if (along.Modulus() < 1e-300 || n.Modulus() < 1e-300) return false;
    // A face lies on the left of its edges, seen from its front. Both turns of a reversed face cancel out in face.Orientation().
    if ((held.Orientation() == TopAbs_REVERSED) != (face.Orientation() == TopAbs_REVERSED)) along.Reverse();
    gp_XYZ out = along ^ n;
    if (out.Modulus() < 1e-300) return false;
    if (!jetAt(s, uv.X(), uv.Y(), out.Normalized(), jet)) return false;
    jet.p = BRepAdaptor_Curve(edge).Value(t).XYZ(); // the edge itself, so what's made meets it and not the face's own idea of it
    return true;
}

// How far the face bends from its tangent plane going along w, a tangent of any length: the second form, against the surface's normal.
bool curvatureAt(const TopoDS_Edge& edge, const TopoDS_Face& face, double t, const gp_XYZ& w, double& k) {
    TopoDS_Edge held;
    if (!inFace(edge, face, held)) return false;
    double a, b;
    const Handle(Geom2d_Curve) on = BRep_Tool::CurveOnSurface(held, face, a, b);
    const gp_Pnt2d uv = on->Value(std::clamp(t, a, b));
    FaceJet j;
    const double length = w.Modulus();
    if (length < 1e-300 || !jetAt(BRep_Tool::Surface(face), uv.X(), uv.Y(), w / length, j)) return false;
    k = j.k * length * length;
    return true;
}

// Edges end to end, measured by length.
struct Rail {
    struct Piece { PatchSide side; bool back = false; double from = 0, length = 0; };
    std::vector<Piece> pieces;
    double length = 0;
    bool closed = false;
    double shift = 0;    // closed: where it starts
    bool reversed = false;

    // The piece at a distance along, and the edge's parameter there. A place on a corner belongs to the piece holding `near`.
    bool jet(double s, double near, FaceJet& j) const {
        auto wrap = [&](double x) {
            if (reversed) x = -x;
            if (!closed) return reversed ? x + length : x;
            x = std::fmod(x + shift, length);
            return x < 0 ? x + length : x;
        };
        const double at = wrap(near);
        size_t i = 0;
        while (i + 1 < pieces.size() && at >= pieces[i + 1].from) ++i;
        const Piece& q = pieces[i];
        double in = wrap(s) - q.from;
        if (closed) { // across the start: the nearest way round
            if (in > q.length + 0.5 * (length - q.length) + 1e-9 * length) in -= length;
            else if (in < -0.5 * (length - q.length) - 1e-9 * length) in += length;
        }
        in = std::clamp(in, 0.0, q.length);
        BRepAdaptor_Curve c(q.side.edge);
        const double a = c.FirstParameter(), b = c.LastParameter();
        double t;
        if (in <= 1e-12 * q.length) t = q.back ? b : a;
        else if (in >= q.length * (1 - 1e-12)) t = q.back ? a : b;
        else t = GCPnts_AbscissaPoint(c, q.back ? -in : in, q.back ? b : a).Parameter();
        return jetAtParam(q.side.edge, q.side.face, t, j);
    }
    std::vector<double> corners() const { // where its pieces meet, in the distances jet() takes
        std::vector<double> out;
        for (const Piece& q : pieces) {
            double x = q.from - shift;
            if (!closed) x = q.from;
            if (reversed) x = closed ? -x : length - x;
            if (closed) { x = std::fmod(x, length); if (x < 0) x += length; }
            out.push_back(x);
        }
        if (!closed) out.push_back(reversed ? 0 : length);
        std::sort(out.begin(), out.end());
        return out;
    }
};

std::string railOf(const std::vector<PatchSide>& sides, double tol, Rail& rail) {
    if (sides.empty()) return "choose at least one edge on each side.";
    for (const PatchSide& s : sides) // edges of a sewn shape meet only within their corners' own tolerance
        for (TopExp_Explorer v(s.edge, TopAbs_VERTEX); v.More(); v.Next()) tol = std::max(tol, 2 * BRep_Tool::Tolerance(TopoDS::Vertex(v.Current())));
    struct End { gp_Pnt a, b; };
    std::vector<End> ends;
    for (const PatchSide& s : sides) {
        BRepAdaptor_Curve c(s.edge);
        ends.push_back({c.Value(c.FirstParameter()), c.Value(c.LastParameter())});
    }
    std::vector<char> used(sides.size(), 0);
    std::vector<std::pair<size_t, bool>> order{{0, false}};
    used[0] = 1;
    gp_Pnt head = ends[0].a, tail = ends[0].b;
    for (bool grew = true; grew;) {
        grew = false;
        for (size_t i = 0; i < sides.size(); ++i) {
            if (used[i]) continue;
            if (ends[i].a.Distance(tail) < tol) { order.push_back({i, false}); tail = ends[i].b; }
            else if (ends[i].b.Distance(tail) < tol) { order.push_back({i, true}); tail = ends[i].a; }
            else if (ends[i].b.Distance(head) < tol) { order.insert(order.begin(), {i, false}); head = ends[i].a; }
            else if (ends[i].a.Distance(head) < tol) { order.insert(order.begin(), {i, true}); head = ends[i].b; }
            else continue;
            used[i] = 1;
            grew = true;
        }
    }
    if (order.size() != sides.size()) return "the edges of one side don't join end to end.";
    for (const auto& [i, back] : order) {
        BRepAdaptor_Curve c(sides[i].edge);
        Rail::Piece q{sides[i], back, rail.length, GCPnts_AbscissaPoint::Length(c)};
        if (q.length < 1e-12) return "one of its edges has no length.";
        rail.length += q.length;
        rail.pieces.push_back(q);
    }
    rail.closed = head.Distance(tail) < tol && rail.length > 4 * tol;
    return {};
}
} // namespace

gp_Vec normalOn(const BRepAdaptor_Surface& s, double u, double v, gp_Pnt* point) {
    gp_Pnt p;
    gp_Vec du, dv;
    s.D1(u, v, p, du, dv);
    if (point) *point = p;
    const double a = du.Magnitude(), b = dv.Magnitude();
    gp_Vec n = du.Crossed(dv);
    if (a > 1e-9 * b && b > 1e-9 * a && n.Magnitude() > 1e-9 * a * b) return n.Normalized();
    // Closed to a point, or its two ways run along each other: just beside it instead, and all round when one way has no length.
    const double u0 = s.FirstUParameter(), u1 = s.LastUParameter(), v0 = s.FirstVParameter(), v1 = s.LastVParameter();
    const bool roundU = a <= 1e-9 * b, roundV = !roundU && b <= 1e-9 * a;
    const double bu = roundU ? u : u + (0.5 * (u0 + u1) - u) * 1e-5, bv = roundV ? v : v + (0.5 * (v0 + v1) - v) * 1e-5;
    gp_Vec sum(0, 0, 0);
    const int around = roundU || roundV ? 16 : 1;
    for (int i = 0; i < around; ++i) {
        s.D1(roundU ? u0 + (u1 - u0) * (i + 0.5) / around : bu, roundV ? v0 + (v1 - v0) * (i + 0.5) / around : bv, p, du, dv);
        n = du.Crossed(dv);
        if (n.Magnitude() > 1e-12 * du.Magnitude() * dv.Magnitude() && n.Magnitude() > 0) sum += n.Normalized();
    }
    return sum.Magnitude() > 1e-6 ? sum.Normalized() : gp_Vec(0, 0, 0);
}

bool jetAcross(const TopoDS_Edge& edge, const TopoDS_Face& face, double at, FaceJet& jet) {
    double a, b;
    BRep_Tool::Range(edge, a, b);
    return jetAtParam(edge, face, a + (b - a) * at, jet);
}

gp_XYZ middleOf(const std::vector<PatchSide>& sides) {
    gp_XYZ sum(0, 0, 0);
    double weight = 0;
    for (const PatchSide& s : sides) {
        BRepAdaptor_Curve c(s.edge);
        const double w = GCPnts_AbscissaPoint::Length(c) / 16;
        for (int i = 0; i < 16; ++i) { sum += c.Value(c.FirstParameter() + (c.LastParameter() - c.FirstParameter()) * (i + 0.5) / 16).XYZ() * w; weight += w; }
    }
    return weight > 0 ? sum / weight : sum;
}

TopoDS_Face faceTowards(const TopoDS_Edge& edge, const std::vector<TopoDS_Face>& faces, const gp_XYZ& goal) {
    TopoDS_Face best;
    double most = -1e300;
    for (const TopoDS_Face& f : faces) {
        double sum = 0;
        int n = 0;
        for (double at : {0.13, 0.38, 0.62, 0.87}) {
            FaceJet j;
            if (!jetAcross(edge, f, at, j)) continue;
            const gp_XYZ way = goal - j.p;
            if (way.Modulus() > 1e-300) { sum += way.Normalized() * j.d1; ++n; }
        }
        if (n && sum / n > most + 1e-9) { most = sum / n; best = f; }
    }
    return best;
}

PatchFit measurePatch(const std::vector<PatchSide>& sides, const std::vector<TopoDS_Face>& patch, int samples) {
    PatchFit fit;
    for (const PatchSide& side : sides)
        for (int i = 0; i < samples && !side.face.IsNull(); ++i) {
            FaceJet a, b;
            if (!jetAcross(side.edge, side.face, (i + 0.5) / samples, a)) continue;
            double best = 1e300;
            for (const TopoDS_Face& f : patch) for (TopExp_Explorer x(f, TopAbs_EDGE); x.More(); x.Next()) { // its own edges say where on it that is
                const TopoDS_Edge rim = TopoDS::Edge(x.Current());
                double r0, r1;
                const Handle(Geom_Curve) c = BRep_Tool::Curve(rim, r0, r1);
                const Handle(Geom2d_Curve) on = BRep_Tool::CurveOnSurface(rim, f, r0, r1);
                if (c.IsNull() || on.IsNull()) continue;
                GeomAPI_ProjectPointOnCurve near(gp_Pnt(a.p), c, r0, r1);
                double at = c->Value(r0).Distance(gp_Pnt(a.p)) < c->Value(r1).Distance(gp_Pnt(a.p)) ? r0 : r1;
                if (near.NbPoints() && near.LowerDistance() < c->Value(at).Distance(gp_Pnt(a.p))) at = near.LowerDistanceParameter();
                const Handle(Geom_Surface) s = BRep_Tool::Surface(f);
                const double u = on->Value(at).X(), v = on->Value(at).Y();
                const double d = s->Value(u, v).Distance(gp_Pnt(a.p));
                if (d >= best) continue;
                gp_Pnt p;
                gp_Vec su, sv;
                s->D1(u, v, p, su, sv);
                gp_XYZ n = su.XYZ() ^ sv.XYZ();
                if (n.Modulus() < 1e-300) continue;
                n.Normalize();
                gp_XYZ t = a.d1 - n * (a.d1 * n);
                if (t.Modulus() < 1e-6 || !jetAt(s, u, v, t.Normalized(), b)) continue;
                best = d;
            }
            if (best > 1e299) continue;
            const double same = a.n * b.n < 0 ? -1 : 1;
            fit.gap = std::max(fit.gap, best);
            fit.angle = std::max(fit.angle, std::atan2((a.n ^ b.n).Modulus(), std::abs(a.n * b.n)) * kDeg);
            fit.curvature = std::max(fit.curvature, std::abs(a.k - same * b.k));
            fit.rate = std::max(fit.rate, std::abs(a.dk - same * b.dk));
        }
    return fit;
}

std::string blendBetween(const std::vector<PatchSide>& first, const std::vector<PatchSide>& second, double pull1, double pull2, bool turned, double size,
                         std::vector<TopoDS_Face>& out) {
    out.clear();
    const double tol = 1e-6 * size + 1e-9;
    Rail one, two;
    if (std::string why = railOf(first, tol, one); !why.empty()) return why;
    if (std::string why = railOf(second, tol, two); !why.empty()) return why;
    if (one.closed != two.closed) return "one side closes on itself and the other doesn't. Choose two open chains of edges, or two closed ones.";

    // Which way round the second side runs: the way that keeps joined places near each other, or the other if asked.
    auto apart = [&](const Rail& r) {
        double sum = 0;
        for (int i = 0; i < 24; ++i) {
            const double at = (i + 0.5) / 24;
            FaceJet a, b;
            if (one.jet(at * one.length, at * one.length, a) && r.jet(at * r.length, at * r.length, b)) sum += (a.p - b.p).SquareModulus();
        }
        return sum;
    };
    Rail ways[2] = {two, two};
    ways[1].reversed = true;
    double cost[2];
    for (int w = 0; w < 2; ++w) {
        Rail& r = ways[w];
        if (!r.closed) { cost[w] = apart(r); continue; }
        double best = 1e300, at = 0;
        for (int i = 0; i < 48; ++i) { r.shift = r.length * i / 48; if (const double c = apart(r); c < best) { best = c; at = r.shift; } }
        for (double step = r.length / 96; step > 1e-7 * r.length; step /= 2)
            for (double to : {at - step, at + step}) { r.shift = to; if (const double c = apart(r); c < best) { best = c; at = to; } }
        for (const Rail::Piece& q : r.pieces) // starting on a corner makes fewer faces, when it's as good
            { r.shift = q.from; if (const double c = apart(r); c <= best * 1.0001 + 1e-9 * size * size) { best = c; at = q.from; break; } }
        r.shift = std::fmod(at + r.length, r.length);
        cost[w] = best;
    }
    two = ways[(cost[1] < cost[0]) != turned ? 1 : 0];

    // The stretches: one per edge when both sides have as many, else cut at every corner of either.
    std::vector<std::array<double, 2>> stops; // how far along each side
    std::vector<double> c1 = one.corners(), c2 = two.corners();
    const double close = 1e-6;
    bool paired = c1.size() == c2.size() && c1[0] < close * one.length;
    if (paired && one.closed) paired = c2[0] < close * two.length || c2.back() > two.length * (1 - close);
    if (paired) {
        if (one.closed && c2.back() > two.length * (1 - close)) { c2.pop_back(); c2.insert(c2.begin(), 0); }
        for (size_t i = 0; i < c1.size(); ++i) stops.push_back({c1[i], c2[i]});
    } else {
        std::vector<double> all;
        for (double x : c1) all.push_back(x / one.length);
        for (double x : c2) all.push_back(x / two.length);
        if (!one.closed) { all.push_back(0); all.push_back(1); }
        std::sort(all.begin(), all.end());
        for (double x : all) if (stops.empty() || x * one.length - stops.back()[0] > close * one.length) stops.push_back({x * one.length, x * two.length});
        if (one.closed && stops.size() > 1 && stops.back()[0] > one.length * (1 - close) + stops[0][0]) stops.pop_back();
    }
    if (one.closed) stops.push_back({stops[0][0] + one.length, stops[0][1] + two.length});

    int order1 = 3, order2 = 3; // a side made of edges with different contacts takes the least of them
    for (const PatchSide& s : first) order1 = std::min(order1, s.face.IsNull() ? 0 : std::clamp(s.contact, 0, 3));
    for (const PatchSide& s : second) order2 = std::min(order2, s.face.IsNull() ? 0 : std::clamp(s.contact, 0, 3));
    const int across = order1 + order2 + 1;
    typedef std::array<gp_XYZ, 8> Row; // the control points across, at one place along
    std::string trouble;
    auto rowAt = [&](size_t k, double x, Row& row) {
        const std::array<double, 2>&a = stops[k], &b = stops[k + 1];
        FaceJet j[2];
        for (int e = 0; e < 2; ++e)
            if (!(e ? two : one).jet(a[e] + (b[e] - a[e]) * x, 0.5 * (a[e] + b[e]), j[e])) { trouble = "the face beside one of its edges has no clear direction there."; return false; }
        const double far = (j[0].p - j[1].p).Modulus();
        for (int e = 0; e < 2; ++e) {
            const double m = far * (e ? pull2 : pull1), p = across;
            const int order = e ? order2 : order1;
            gp_XYZ q[4];
            q[0] = j[e].p;
            q[1] = q[0] + j[e].d1 * (m / p);
            if (order >= 2) q[2] = q[1] * 2 - q[0] + j[e].d2 * (m * m / (p * (p - 1)));
            if (order >= 3) q[3] = q[2] * 3 - q[1] * 3 + q[0] + j[e].d3 * (m * m * m / (p * (p - 1) * (p - 2)));
            for (int i = 0; i <= order; ++i) row[e ? across - i : i] = q[i];
        }
        return true;
    };

    const size_t spans = stops.size() - 1;
    std::vector<std::array<Row, 2>> ends(spans); // each stretch's own first and last rows
    for (size_t k = 0; k < spans; ++k) if (!rowAt(k, 0, ends[k][0]) || !rowAt(k, 1, ends[k][1])) return trouble;
    // Where two stretches meet they share one row. On a smooth chain they already agree on place and direction; only the
    // curvature of the faces beside may jump, and there the two are averaged.
    std::vector<std::array<Row, 2>> shared = ends;
    for (size_t k = 0; k + (one.closed ? 0 : 1) < spans; ++k) {
        const size_t next = (k + 1) % spans;
        const double far = (ends[k][1][0] - ends[k][1][across]).Modulus();
        for (int i = 0; i <= across; ++i) {
            const double off = (ends[k][1][i] - ends[next][0][i]).Modulus();
            if ((i <= std::min(order1, 1) || i >= across - std::min(order2, 1)) && off > 0.01 * far + tol)
                return "one side turns a sharp corner. Blend each smooth stretch by itself, or use Fill.";
            shared[k][1][i] = shared[next][0][i] = (ends[k][1][i] + ends[next][0][i]) * 0.5;
        }
    }

    const int degree = 5, wide = 3 * (across + 1);
    for (size_t k = 0; k < spans; ++k) {
        auto sample = [&](double x, double* to) {
            Row r;
            if (!rowAt(k, x, r)) return false;
            const double w0 = std::pow(1 - x, degree), w1 = std::pow(x, degree);
            for (int i = 0; i <= across; ++i) {
                r[i] += (shared[k][0][i] - ends[k][0][i]) * w0 + (shared[k][1][i] - ends[k][1][i]) * w1;
                for (int c = 0; c < 3; ++c) to[3 * i + c] = r[i].Coord(c + 1);
            }
            return true;
        };
        // Along the edges, more pieces until places between the fitted ones are on it too.
        std::vector<double> poles;
        int pieces = 1;
        for (;; pieces *= 2) {
            const int count = pieces + degree;
            NCollection_Array1<double> flat(1, count + degree + 1), at(1, count);
            for (int i = 0; i <= degree; ++i) { flat(1 + i) = 0; flat(count + 1 + i) = 1; }
            for (int i = 1; i < pieces; ++i) flat(degree + 1 + i) = (double)i / pieces;
            BSplCLib::BuildSchoenbergPoints(degree, flat, at);
            NCollection_Array1<int> plain(1, count);
            plain.Init(0);
            poles.assign((size_t)count * wide, 0);
            for (int i = 0; i < count; ++i) if (!sample(at(i + 1), &poles[(size_t)i * wide])) return trouble;
            int bad = 0;
            BSplCLib::Interpolate(degree, flat, at, plain, wide, poles[0], bad);
            if (bad) return "its surface couldn't be worked out along the edges.";
            double off = 0;
            std::vector<double> want(wide), got(wide);
            for (int i = 0; i < 2 * pieces + 1; ++i) {
                const double x = (i + 0.37) / (2 * pieces + 1);
                if (!sample(x, want.data())) return trouble;
                int extrapolate = 0;
                BSplCLib::Eval(x, false, 0, extrapolate, degree, flat, wide, poles[0], got[0]);
                for (int c = 0; c < wide; ++c) off = std::max(off, std::abs(want[c] - got[c]));
            }
            if (off < 1e-8 * size || pieces >= 64) break;
        }
        const int count = pieces + degree;
        NCollection_Array2<gp_Pnt> net(1, count, 1, across + 1);
        for (int i = 0; i < count; ++i)
            for (int j = 0; j <= across; ++j) { const double* p = &poles[(size_t)i * wide + 3 * j]; net(i + 1, j + 1) = gp_Pnt(p[0], p[1], p[2]); }
        NCollection_Array1<double> uk(1, pieces + 1), vk(1, 2);
        NCollection_Array1<int> um(1, pieces + 1), vm(1, 2);
        for (int i = 0; i <= pieces; ++i) { uk(i + 1) = (double)i / pieces; um(i + 1) = i == 0 || i == pieces ? degree + 1 : 1; }
        vk(1) = 0; vk(2) = 1;
        vm.Init(across + 1);
        const Handle(Geom_BSplineSurface) s = new Geom_BSplineSurface(net, uk, vk, um, vm, degree, across);
        BRepBuilderAPI_MakeFace mk(s, 1e-7);
        if (!mk.IsDone()) return "its surface couldn't be made into a face.";
        out.push_back(mk.Face());
    }
    return {};
}

namespace {
// A fill is one B-spline sheet over the loop seen flat (along its own mean direction), trimmed by the loop. Along each edge
// it must have the edge's place, and by contact the first and second derivatives a sheet running on from the face beside
// would have in those flat coordinates; inside, it bends (or changes its bend) as little as it can. Where the faces beside
// can be seen flat too, those derivatives are exactly theirs, so sides agree at the corners as well as the faces do.
struct FillAt { double x, y; gp_XYZ p, v, a; double weight; double wx, wy; int contact; }; // w: into the loop

// The nonzero basis functions of a clamped uniform B-spline on 0..1, with derivatives up to 3.
const int kFillDegree = 5;
struct Basis { int first; double d[4][kFillDegree + 1]; };
Basis basisAt(int pieces, double x) {
    const int p = kFillDegree;
    auto knot = [&](int i) { return std::clamp((double)(i - p) / pieces, 0.0, 1.0); };
    const int span = std::clamp((int)std::floor(x * pieces), 0, pieces - 1) + p;
    double ndu[p + 1][p + 1], left[p + 1], right[p + 1];
    ndu[0][0] = 1;
    for (int j = 1; j <= p; ++j) {
        left[j] = x - knot(span + 1 - j);
        right[j] = knot(span + j) - x;
        double saved = 0;
        for (int r = 0; r < j; ++r) {
            ndu[j][r] = right[r + 1] + left[j - r];
            const double t = ndu[r][j - 1] / ndu[j][r];
            ndu[r][j] = saved + right[r + 1] * t;
            saved = left[j - r] * t;
        }
        ndu[j][j] = saved;
    }
    Basis b;
    b.first = span - p;
    for (int j = 0; j <= p; ++j) b.d[0][j] = ndu[j][p];
    for (int r = 0; r <= p; ++r) {
        double a[2][p + 1] = {{1}};
        int s1 = 0, s2 = 1;
        for (int k = 1; k <= 3; ++k) {
            double d = 0;
            const int rk = r - k, pk = p - k;
            if (r >= k) { a[s2][0] = a[s1][0] / ndu[pk + 1][rk]; d = a[s2][0] * ndu[rk][pk]; }
            const int j1 = rk >= -1 ? 1 : -rk, j2 = r - 1 <= pk ? k - 1 : p - r;
            for (int j = j1; j <= j2; ++j) { a[s2][j] = (a[s1][j] - a[s1][j - 1]) / ndu[pk + 1][rk + j]; d += a[s2][j] * ndu[rk + j][pk]; }
            if (r <= pk) { a[s2][k] = -a[s1][k - 1] / ndu[pk + 1][r]; d += a[s2][k] * ndu[r][pk]; }
            b.d[k][r] = d;
            std::swap(s1, s2);
        }
    }
    double f = p;
    for (int k = 1; k <= 3; ++k) { for (int j = 0; j <= p; ++j) b.d[k][j] *= f; f *= p - k; }
    return b;
}

// As x while x is well above zero, never under half: keeps a face standing nearly upright on the loop's plane from asking for an endless slope.
double held(double x) { return x >= 0.7 ? x : 0.7 + 0.2 * std::tanh((x - 0.7) / 0.2); }

bool insideLoop(const std::vector<gp_XYZ>& loop, double x, double y) {
    bool in = false;
    for (size_t i = 0, j = loop.size() - 1; i < loop.size(); j = i++)
        if ((loop[i].Y() > y) != (loop[j].Y() > y) && x < (loop[j].X() - loop[i].X()) * (y - loop[i].Y()) / (loop[j].Y() - loop[i].Y()) + loop[i].X()) in = !in;
    return in;
}
bool crossesItself(const std::vector<gp_XYZ>& q) {
    const size_t n = q.size();
    auto side = [](const gp_XYZ& a, const gp_XYZ& b, const gp_XYZ& c) { return (b.X() - a.X()) * (c.Y() - a.Y()) - (b.Y() - a.Y()) * (c.X() - a.X()); };
    for (size_t i = 0; i < n; ++i)
        for (size_t j = i + 2; j < n; ++j) {
            if (i == 0 && j == n - 1) continue;
            const gp_XYZ &a = q[i], &b = q[(i + 1) % n], &c = q[j], &d = q[(j + 1) % n];
            if (side(a, b, c) * side(a, b, d) < 0 && side(c, d, a) * side(c, d, b) < 0) return true;
        }
    return false;
}

struct Flat { // the loop's plane, in units of its own size
    gp_XYZ o, x, y, z;
    double unit = 1;
    gp_XYZ in(const gp_XYZ& p) const { const gp_XYZ d = p - o; return gp_XYZ(0.5 + d * x / unit, 0.5 + d * y / unit, 0); }
};

// The edge's shadow on the flat, at the edge's own parameters.
Handle(Geom2d_Curve) shadow(const TopoDS_Edge& edge, const Flat& flat, double tol) {
    double a, b;
    Handle(Geom_Curve) c = BRep_Tool::Curve(edge, a, b);
    if (Handle(Geom_TrimmedCurve) t = Handle(Geom_TrimmedCurve)::DownCast(c); !t.IsNull()) c = t->BasisCurve();
    auto at = [&](const gp_Pnt& p) { const gp_XYZ q = flat.in(p.XYZ()); return gp_Pnt2d(q.X(), q.Y()); };
    if (const Handle(Geom_BSplineCurve) s = Handle(Geom_BSplineCurve)::DownCast(c); !s.IsNull() && !s->IsPeriodic()) { // its control points' shadows make it exactly
        NCollection_Array1<gp_Pnt2d> poles(1, s->NbPoles());
        NCollection_Array1<double> weights(1, s->NbPoles()), knots(1, s->NbKnots());
        NCollection_Array1<int> mults(1, s->NbKnots());
        for (int i = 1; i <= s->NbPoles(); ++i) { poles(i) = at(s->Pole(i)); weights(i) = s->Weight(i); }
        for (int i = 1; i <= s->NbKnots(); ++i) { knots(i) = s->Knot(i); mults(i) = s->Multiplicity(i); }
        return new Geom2d_BSplineCurve(poles, weights, knots, mults, s->Degree());
    }
    const int degree = 5;
    Handle(Geom2d_BSplineCurve) made;
    for (int pieces = c->IsKind(STANDARD_TYPE(Geom_Line)) ? 1 : 4;; pieces *= 2) {
        const int count = pieces + degree;
        NCollection_Array1<double> flats(1, count + degree + 1), when(1, count), knots(1, pieces + 1);
        NCollection_Array1<int> plain(1, count), mults(1, pieces + 1);
        plain.Init(0);
        for (int i = 0; i <= pieces; ++i) { knots(i + 1) = i == pieces ? b : a + (b - a) * i / pieces; mults(i + 1) = i == 0 || i == pieces ? degree + 1 : 1; }
        for (int i = 0; i <= degree; ++i) { flats(1 + i) = a; flats(count + 1 + i) = b; }
        for (int i = 1; i < pieces; ++i) flats(degree + 1 + i) = knots(i + 1);
        BSplCLib::BuildSchoenbergPoints(degree, flats, when);
        NCollection_Array1<gp_Pnt2d> poles(1, count);
        for (int i = 1; i <= count; ++i) poles(i) = at(c->Value(when(i)));
        int bad = 0;
        BSplCLib::Interpolate(degree, flats, when, plain, poles, bad);
        if (bad) return {};
        made = new Geom2d_BSplineCurve(poles, knots, mults, degree);
        double off = 0;
        for (int i = 0; i < 4 * pieces; ++i) { const double t = a + (b - a) * (i + 0.37) / (4 * pieces); off = std::max(off, made->Value(t).Distance(at(c->Value(t)))); }
        if (off < tol || pieces >= 256) return made;
    }
}
} // namespace

std::string fillLoop(const std::vector<PatchSide>& sides, double size, std::vector<TopoDS_Face>& out) {
    out.clear();
    Rail loop;
    if (std::string why = railOf(sides, 1e-6 * size + 1e-9, loop); !why.empty()) return sides.empty() ? "choose the edges all around it." : "its edges don't make one loop, end to end.";
    if (!loop.closed) return "its edges don't close a loop. Pick every edge around it.";

    // The flat it's seen on: square to the loop's own area, which holds for a loop of any shape.
    std::vector<gp_XYZ> line;
    std::vector<size_t> starts;
    for (const Rail::Piece& q : loop.pieces) {
        BRepAdaptor_Curve c(q.side.edge);
        const double a = q.back ? c.LastParameter() : c.FirstParameter(), b = q.back ? c.FirstParameter() : c.LastParameter();
        const int n = c.GetType() == GeomAbs_Line ? 4 : 48;
        starts.push_back(line.size());
        for (int i = 0; i < n; ++i) line.push_back(c.Value(a + (b - a) * i / n).XYZ());
    }
    Flat flat;
    flat.o = gp_XYZ(0, 0, 0);
    for (const gp_XYZ& p : line) flat.o += p / (double)line.size();
    gp_XYZ area(0, 0, 0);
    for (size_t i = 0; i < line.size(); ++i) area += (line[i] - flat.o) ^ (line[(i + 1) % line.size()] - flat.o) * 0.5;
    double reach = 0;
    for (const gp_XYZ& p : line) reach = std::max(reach, (p - flat.o).Modulus());
    if (area.Modulus() < 1e-6 * reach * reach) return "its loop encloses no area to fill.";
    flat.z = area.Normalized(); // the loop runs left about it, so inside is z ^ along
    gp_XYZ longest(0, 0, 0);
    for (size_t k = 0; k < starts.size(); ++k) {
        gp_XYZ d = line[starts[(k + 1) % starts.size()]] - line[starts[k]];
        d -= flat.z * (d * flat.z);
        if (d.Modulus() > longest.Modulus() * 1.001) longest = d;
    }
    if (longest.Modulus() < 1e-6 * reach) longest = gp_Ax2(gp_Pnt(0, 0, 0), gp_Dir(flat.z)).XDirection().XYZ();
    flat.x = longest.Normalized();
    flat.y = flat.z ^ flat.x;
    double lo[2] = {1e300, 1e300}, hi[2] = {-1e300, -1e300};
    for (const gp_XYZ& p : line) { const double at[2] = {(p - flat.o) * flat.x, (p - flat.o) * flat.y}; for (int c = 0; c < 2; ++c) { lo[c] = std::min(lo[c], at[c]); hi[c] = std::max(hi[c], at[c]); } }
    flat.o += flat.x * (0.5 * (lo[0] + hi[0])) + flat.y * (0.5 * (lo[1] + hi[1]));
    flat.unit = 1.04 * std::max(hi[0] - lo[0], hi[1] - lo[1]);
    std::vector<gp_XYZ> seen;
    for (const gp_XYZ& p : line) seen.push_back(flat.in(p));
    if (crossesItself(seen)) return "its loop crosses itself, seen straight on. Fill it in two parts.";

    int most = 0;
    for (const PatchSide& s : sides) most = std::max(most, s.face.IsNull() ? 0 : std::clamp(s.contact, 0, 2));
    // What it must meet, at places all along the loop.
    auto conditions = [&](int pieces, std::vector<FillAt>& to) -> std::string {
        for (const Rail::Piece& q : loop.pieces) {
            const int n = std::max(12, (int)std::ceil(4.0 * pieces * q.length / flat.unit));
            BRepAdaptor_Curve c(q.side.edge);
            const double a = q.back ? c.LastParameter() : c.FirstParameter(), b = q.back ? c.FirstParameter() : c.LastParameter();
            for (int i = 0; i < n; ++i) {
                const double t = a + (b - a) * (0.5 - 0.5 * std::cos(3.14159265358979323846 * (i + 0.5) / n)); // closer together near the corners
                gp_Pnt p;
                gp_Vec d;
                c.D1(t, p, d);
                FillAt f;
                f.p = p.XYZ();
                const gp_XYZ at = flat.in(f.p);
                f.x = at.X(); f.y = at.Y();
                f.weight = std::sqrt(q.length / flat.unit / n);
                f.contact = q.side.face.IsNull() ? 0 : std::clamp(q.side.contact, 0, 2);
                gp_XYZ along = d.XYZ();
                if (along.Modulus() < 1e-300) continue;
                along = along.Normalized() * (q.back ? -1.0 : 1.0);
                gp_XYZ low = along - flat.z * (along * flat.z);
                if (low.Modulus() < 1e-9) f.contact = 0; else low.Normalize();
                const gp_XYZ w = flat.z ^ low;
                f.wx = w * flat.x; f.wy = w * flat.y;
                if (f.contact) {
                    FaceJet j;
                    double bent = 0;
                    if (!jetAtParam(q.side.edge, q.side.face, t, j)) return "the face beside one of its edges has no clear direction there.";
                    // Into the loop by one on the flat, staying in the face's tangent plane: j.d1 for what it gains, less what it slides along.
                    const double slide = (j.d1 * low) / held(along * low);
                    gp_XYZ v = j.d1 - along * slide;
                    const double grow = 1 / held(j.d1 * w);
                    f.v = v * grow;
                    // The curvature that way, from the face; and the tangent part that keeps it over the same straight line on the flat.
                    if (!curvatureAt(q.side.edge, q.side.face, t, f.v, bent)) return "the face beside one of its edges has no clear direction there.";
                    const double ta = -bent * (j.n * w) / held(j.d1 * w);
                    const double ea = (-bent * (j.n * low) - ta * (j.d1 * low)) / held(along * low);
                    f.a = j.n * bent + j.d1 * ta + along * ea;
                }
                to.push_back(f);
            }
        }
        return {};
    };

    const double aim[3] = {1e-7, 1e-4, 1e-3}; // place, slope and bend, as fractions of the loop's size, that end the refining
    std::vector<gp_XYZ> best;
    int bestPieces = 0;
    double bestOff = 1e300;
    for (int pieces : {10, 20, 40}) {
        std::vector<FillAt> want;
        if (std::string why = conditions(pieces, want); !why.empty()) return why;
        const int p = kFillDegree, side = pieces + p, n = side * side, band = p * side + p;
        std::vector<double> m((size_t)n * (band + 1), 0.0); // lower band, by row: m[i][j - i + band]
        auto add = [&](int i, int j, double v) { if (j <= i) m[(size_t)i * (band + 1) + (j - i + band)] += v; };
        const double h = 1.0 / pieces;
        const int bend = most == 2 ? 3 : 2; // which derivative it keeps small
        // How it bends, over the whole square: hardly counted outside the loop, enough to hold what nothing else does.
        const double soft = 1e-5 * std::pow(h, 2 * bend - 1);
        const double gp[4] = {-0.8611363115940526, -0.3399810435848563, 0.3399810435848563, 0.8611363115940526}, gw[4] = {0.3478548451374538, 0.6521451548625461, 0.6521451548625461, 0.3478548451374538};
        std::vector<Basis> at((size_t)pieces * 4);
        for (int c = 0; c < pieces; ++c) for (int g = 0; g < 4; ++g) at[c * 4 + g] = basisAt(pieces, (c + 0.5 + 0.5 * gp[g]) * h);
        for (int cx = 0; cx < pieces; ++cx)
            for (int cy = 0; cy < pieces; ++cy) {
                double local[36][36] = {};
                for (int gx = 0; gx < 4; ++gx)
                    for (int gy = 0; gy < 4; ++gy) {
                        const Basis &bx = at[cx * 4 + gx], &by = at[cy * 4 + gy];
                        const bool in = insideLoop(seen, (cx + 0.5 + 0.5 * gp[gx]) * h, (cy + 0.5 + 0.5 * gp[gy]) * h);
                        const double w = soft * gw[gx] * gw[gy] * 0.25 * h * h * (in ? 1 : 1e-3);
                        double row[4][36];
                        for (int i = 0; i <= p; ++i) for (int j = 0; j <= p; ++j) for (int k = 0; k <= bend; ++k) row[k][i * 6 + j] = bx.d[bend - k][i] * by.d[k][j];
                        const double times[2][4] = {{1, 2, 1, 0}, {1, 3, 3, 1}};
                        for (int k = 0; k <= bend; ++k) for (int i = 0; i < 36; ++i) { const double r = row[k][i] * w * times[bend - 2][k]; for (int j = 0; j <= i; ++j) local[i][j] += r * row[k][j]; }
                    }
                for (int i = 0; i < 36; ++i) for (int j = 0; j <= i; ++j) add((cx + i / 6) * side + cy + i % 6, (cx + j / 6) * side + cy + j % 6, local[i][j]);
            }
        // What it must meet, one row each: place, then slope and bend into the loop, weighed by the size of a piece.
        struct Line { int first[2]; double c[36]; gp_XYZ goal, now; int what; double scale; };
        std::vector<Line> lines;
        for (const FillAt& f : want) {
            const Basis bx = basisAt(pieces, f.x), by = basisAt(pieces, f.y);
            for (int k = 0; k <= f.contact; ++k) {
                Line l;
                l.first[0] = bx.first; l.first[1] = by.first;
                l.what = k;
                l.scale = f.weight * std::pow(h, k);
                for (int i = 0; i <= p; ++i)
                    for (int j = 0; j <= p; ++j) {
                        const double v = k == 0 ? bx.d[0][i] * by.d[0][j] : k == 1 ? f.wx * bx.d[1][i] * by.d[0][j] + f.wy * bx.d[0][i] * by.d[1][j]
                                       : f.wx * f.wx * bx.d[2][i] * by.d[0][j] + 2 * f.wx * f.wy * bx.d[1][i] * by.d[1][j] + f.wy * f.wy * bx.d[0][i] * by.d[2][j];
                        l.c[i * 6 + j] = v * l.scale;
                    }
                // In units of the loop's size, about its middle, with the flat's own coordinates running 0 to 1 over that size.
                l.goal = (k == 0 ? (f.p - flat.o) / flat.unit : k == 1 ? f.v : f.a * flat.unit) * l.scale;
                l.now = l.goal;
                lines.push_back(l);
            }
        }
        auto index = [&](const Line& l, int i) { return (l.first[0] + i / 6) * side + l.first[1] + i % 6; };
        for (const Line& l : lines) for (int i = 0; i < 36; ++i) for (int j = 0; j <= i; ++j) add(index(l, i), index(l, j), l.c[i] * l.c[j]);
        // Banded Cholesky, once.
        for (int i = 0; i < n; ++i) {
            double* ri = &m[(size_t)i * (band + 1)] + band - i; // ri[j] is row i, column j
            for (int j = std::max(0, i - band); j <= i; ++j) {
                const double* rj = &m[(size_t)j * (band + 1)] + band - j;
                double v = ri[j];
                for (int k = std::max(0, i - band); k < j; ++k) v -= ri[k] * rj[k];
                if (j < i) ri[j] = v / rj[j];
                else if (v <= 0) return "its surface couldn't be worked out.";
                else ri[i] = std::sqrt(v);
            }
        }
        // Solved a few times over, what was missed added to what's asked: the conditions come out met, not weighed against the bending.
        std::vector<gp_XYZ> net(n);
        double off[3] = {0, 0, 0};
        for (int turn = 0; turn < 12; ++turn) {
            std::fill(net.begin(), net.end(), gp_XYZ(0, 0, 0));
            for (const Line& l : lines) for (int i = 0; i < 36; ++i) net[index(l, i)] += l.now * l.c[i];
            for (int i = 0; i < n; ++i) {
                const double* ri = &m[(size_t)i * (band + 1)] + band - i;
                for (int k = std::max(0, i - band); k < i; ++k) net[i] -= net[k] * ri[k];
                net[i] /= ri[i];
            }
            for (int i = n - 1; i >= 0; --i) {
                const double* ri = &m[(size_t)i * (band + 1)] + band - i;
                net[i] /= ri[i];
                for (int k = std::max(0, i - band); k < i; ++k) net[k] -= net[i] * ri[k];
            }
            off[0] = off[1] = off[2] = 0;
            for (Line& l : lines) {
                gp_XYZ got(0, 0, 0);
                for (int i = 0; i < 36; ++i) got += net[index(l, i)] * l.c[i];
                const gp_XYZ miss = l.goal - got;
                l.now += miss;
                off[l.what] = std::max(off[l.what], miss.Modulus() / l.scale);
            }
        }
        const double worst = std::max({off[0] / aim[0], off[1] / aim[1], off[2] / aim[2]});
        if (worst < bestOff) { bestOff = worst; best = net; bestPieces = pieces; }
        if (worst < 1) break;
    }

    const int count = bestPieces + kFillDegree;
    NCollection_Array2<gp_Pnt> poles(1, count, 1, count);
    for (int i = 0; i < count; ++i) for (int j = 0; j < count; ++j) poles(i + 1, j + 1) = gp_Pnt(flat.o + best[(size_t)i * count + j] * flat.unit);
    NCollection_Array1<double> knots(1, bestPieces + 1);
    NCollection_Array1<int> mults(1, bestPieces + 1);
    for (int i = 0; i <= bestPieces; ++i) { knots(i + 1) = (double)i / bestPieces; mults(i + 1) = i == 0 || i == bestPieces ? kFillDegree + 1 : 1; }
    const Handle(Geom_BSplineSurface) sheet = new Geom_BSplineSurface(poles, knots, knots, mults, mults, kFillDegree, kFillDegree);

    // Trimmed by the edges themselves, each with its shadow as its place on the sheet.
    BRep_Builder bb;
    TopoDS_Face face;
    bb.MakeFace(face, sheet, 1e-7);
    TopoDS_Wire wire;
    bb.MakeWire(wire);
    std::vector<TopoDS_Vertex> corners;
    for (const Rail::Piece& q : loop.pieces) {
        BRepAdaptor_Curve c(q.side.edge);
        TopoDS_Vertex v;
        const gp_Pnt at = c.Value(q.back ? c.LastParameter() : c.FirstParameter());
        const Rail::Piece& before = loop.pieces[(corners.size() + loop.pieces.size() - 1) % loop.pieces.size()];
        BRepAdaptor_Curve last(before.side.edge);
        bb.MakeVertex(v, at, std::max(1e-7, 1.01 * at.Distance(last.Value(before.back ? last.FirstParameter() : last.LastParameter()))));
        corners.push_back(v);
    }
    for (size_t k = 0; k < loop.pieces.size(); ++k) {
        const Rail::Piece& q = loop.pieces[k];
        double a, b;
        const Handle(Geom_Curve) c = BRep_Tool::Curve(q.side.edge, a, b);
        const Handle(Geom2d_Curve) on = shadow(q.side.edge, flat, 1e-9);
        if (c.IsNull() || on.IsNull()) return "one of its edges has no curve.";
        double gap = 0;
        for (int i = 0; i <= 64; ++i) { const double t = a + (b - a) * i / 64; const gp_Pnt2d uv = on->Value(t); gap = std::max(gap, sheet->Value(uv.X(), uv.Y()).Distance(c->Value(t))); }
        const double tol = std::max(1.2 * gap, 1e-7);
        TopoDS_Edge e;
        bb.MakeEdge(e, c, tol);
        bb.UpdateEdge(e, on, face, tol);
        bb.Range(e, a, b);
        TopoDS_Vertex from = corners[k], to = corners[(k + 1) % corners.size()];
        if (q.back) std::swap(from, to);
        for (TopoDS_Vertex* v : {&from, &to}) bb.UpdateVertex(*v, tol);
        bb.Add(e, from.Oriented(TopAbs_FORWARD));
        bb.Add(e, to.Oriented(TopAbs_REVERSED));
        bb.SameParameter(e, true);
        bb.SameRange(e, true);
        bb.Add(wire, q.back ? TopoDS::Edge(e.Reversed()) : e);
    }
    wire.Closed(true);
    bb.Add(face, wire);
    out.push_back(face);
    return {};
}

} // namespace anvil
