// Fillets and chamfers, all stitched: the blend's surfaces are made, the faces round it are cut back to them, and the body is closed
// again.
#include "blend.h"
#include <exception>
#include <type_traits>
#include <functional>
#include <optional>
#include <cstring>
#include <windows.h>
#include <excpt.h>
#include <BRepAdaptor_Curve.hxx>
#include <BRepTools_WireExplorer.hxx>
#include <GeomAPI_ProjectPointOnCurve.hxx>
#include <BndLib_Add2dCurve.hxx>
#include <Bnd_Box2d.hxx>
#include <BRepBuilderAPI_MakeEdge.hxx>
#include <BRepAdaptor_Surface.hxx>
#include <BRepBuilderAPI_MakeFace.hxx>
#include <BRepBuilderAPI_MakeVertex.hxx>
#include <BRepExtrema_DistShapeShape.hxx>
#include <atomic>
#include <thread>
#include <gp_Trsf.hxx>
#include <BRepGProp_Domain.hxx>
#include <BRepGProp_Face.hxx>
#include <BRepGProp_Vinert.hxx>
#include <deque>
#include <list>
#include <mutex>
#include <numeric>
#include <optional>
#include <limits>
#include <map>
#include <BRep_Builder.hxx>
#include <BRep_Tool.hxx>
#include <TopoDS_Compound.hxx>
#include <gp_Lin.hxx>
#include <TopTools_IndexedMapOfShape.hxx>
#include <GCPnts_AbscissaPoint.hxx>
#include <TopoDS_Vertex.hxx>
#include <BRepCheck_ListOfStatus.hxx>
#include <BRepCheck_Result.hxx>
#include <GeomAdaptor_Curve.hxx>
#include <GeomAdaptor_Surface.hxx>
#include <Geom2dAdaptor_Curve.hxx>
#include <Adaptor3d_CurveOnSurface.hxx>
#include <Geom_Circle.hxx>
#include <BRepCheck_Analyzer.hxx>
#include <BRepLib.hxx>
#include <BRepBuilderAPI_Copy.hxx>
#include <Geom_SurfaceOfRevolution.hxx>
#include <Geom_OffsetSurface.hxx>
#include <Geom_SurfaceOfLinearExtrusion.hxx>
#include <Geom_Plane.hxx>
#include <Geom2d_Circle.hxx>
#include <Geom_CylindricalSurface.hxx>
#include <Geom_ConicalSurface.hxx>
#include <Geom_ToroidalSurface.hxx>
#include <Geom_SphericalSurface.hxx>
#include <Geom_BSplineSurface.hxx>
#include <BSplCLib.hxx>
#include <ElSLib.hxx>
#include <gce_MakeCirc.hxx>
#include <TColStd_Array1OfReal.hxx>
#include <TColStd_Array1OfInteger.hxx>
#include <TColStd_Array2OfReal.hxx>
#include <TColgp_Array1OfPnt.hxx>
#include <TColgp_Array1OfPnt2d.hxx>
#include <TColgp_Array2OfPnt.hxx>
#include <BRepClass_FaceClassifier.hxx>
#include <ElCLib.hxx>
#include <BRepClass3d_SolidClassifier.hxx>
#include <GeomAPI_ProjectPointOnSurf.hxx>
#include <Geom_BezierCurve.hxx>
#include <Geom_Line.hxx>
#include <Geom_Surface.hxx>
#include <gp_Pnt2d.hxx>
#include <Geom2d_Curve.hxx>
#include <gp_Vec2d.hxx>
#include <BRepBndLib.hxx>
#include <BRepGProp.hxx>
#include <Bnd_Box.hxx>
#include <BndLib_Add3dCurve.hxx>
#include <GProp_GProps.hxx>
#include <BRepTools.hxx>
#include <BRepTools_History.hxx>
#include <ShapeUpgrade_UnifySameDomain.hxx>
#include <Standard_Failure.hxx>
#include <TopExp.hxx>
#include <TopExp_Explorer.hxx>
#include <TopTools_IndexedDataMapOfShapeListOfShape.hxx>
#include <TopTools_ListOfShape.hxx>
#include <TopoDS.hxx>
#include <gp_Ax2.hxx>
#include <gp_Pln.hxx>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <set>
#include <BRepTools_ReShape.hxx>
#include <Geom_ElementarySurface.hxx>
#include <Geom2dAPI_InterCurveCurve.hxx>
#include <Geom2dAPI_ProjectPointOnCurve.hxx>
#include <Geom2d_Line.hxx>
#include <Geom2d_BSplineCurve.hxx>
#include <Geom_BSplineCurve.hxx>
#include <Geom2d_TrimmedCurve.hxx>
#include <Geom_TrimmedCurve.hxx>
#include <GeomAPI.hxx>
#include <GeomAPI_IntCS.hxx>
#include <GeomAPI_IntSS.hxx>
#include <Geom_RectangularTrimmedSurface.hxx>
#include <GeomAPI_Interpolate.hxx>
#include <GeomProjLib.hxx>
#include <TColStd_HArray1OfReal.hxx>
#include <TColgp_HArray1OfPnt.hxx>
#include <TopTools_MapOfShape.hxx>

namespace anvil {
namespace {
// Points this near are one: the kernel's own smallest distance, and the rounding of a gap typed as exactly that (9.9999 on a
// wall of 10). The one place this is said.
const double kHbSame = Precision::Confusion() * (1 + 1e-6);
// How exactly a place worked out has to meet what it was worked out for: a hundredth of that, so several of them together still make one point.
const double kHbSolved = 1e-2 * kHbSame;
// How far an edge of the part may really lie off its faces, 10 um: files and the kernel's own curves are some microns out. It's also how
// far in from an edge a wall is looked at when nothing says how large the part is.
const double kHbLoose = 1e-5;
// The point halfway along an edge's curve, which a copy of a blend uses to find the same edge where the copy is.
static gp_XYZ edgeMiddle(const TopoDS_Edge& e) {
    BRepAdaptor_Curve c(e);
    return c.Value(0.5 * (c.FirstParameter() + c.LastParameter())).XYZ();
}
// An edge a blend runs along, with the roots of the faces it lies between (first, second: the feature's edge ref order).
struct BlendEdge { TopoDS_Edge edge; std::string first, second; int at = -1; }; // at: its place among the edges a blend goes along
// The feature's edges in this shape: by their keys, or (at, a pattern's copy) the edge through each point.
static std::vector<BlendEdge> findBlendEdges(const Feature& f, const TopoDS_Shape& shape, const std::vector<FaceRec>& faces, std::vector<Issue>& issues,
                                             const std::vector<gp_XYZ>* at) {
    std::vector<BlendEdge> out;
    TopTools_IndexedDataMapOfShapeListOfShape e2f;
    TopExp::MapShapesAndAncestors(shape, TopAbs_EDGE, TopAbs_FACE, e2f);
    auto rootOf = [&](const TopoDS_Shape& s) -> std::string {
        for (const auto& r : faces) if (r.face.IsSame(s)) return r.root;
        return {};
    };
    auto have = [&](const TopoDS_Edge& e) { for (const BlendEdge& u : out) if (u.edge.IsSame(e)) return true; return false; };
    if (at) {
        Bnd_Box all;
        BRepBndLib::Add(shape, all);
        const double tol = std::max(1e-9, 1e-6 * std::sqrt(all.SquareExtent()));
        for (const gp_XYZ& p : *at) {
            int best = 0;
            double bestD = tol;
            const TopoDS_Vertex v = BRepBuilderAPI_MakeVertex(gp_Pnt(p));
            for (int i = 1; i <= e2f.Extent(); ++i) {
                if (e2f(i).Extent() != 2) continue;
                Bnd_Box box;
                BRepBndLib::Add(e2f.FindKey(i), box);
                box.Enlarge(tol);
                if (box.IsOut(gp_Pnt(p))) continue;
                BRepExtrema_DistShapeShape d(v, e2f.FindKey(i));
                if (d.IsDone() && d.Value() < bestD) { bestD = d.Value(); best = i; }
            }
            if (!best) { issues.push_back({Issue::Warn, f.id + ": an edge it repeats isn't there in this copy, so that blend is left out."}); continue; }
            const TopoDS_Edge e = TopoDS::Edge(e2f.FindKey(best));
            if (have(e)) continue;
            out.push_back({e, rootOf(e2f(best).First()), rootOf(e2f(best).Last())});
        }
        return out;
    }
    for (const EdgeRef& ref : f.edges) {
        const std::string want = edgeKey(ref.a, ref.b);
        int found = 0;
        for (int i = 1; i <= e2f.Extent(); ++i) {
            std::vector<std::string> roots;
            for (TopTools_ListOfShape::Iterator it(e2f(i)); it.More(); it.Next()) roots.push_back(rootOf(it.Value()));
            if (roots.size() != 2 || edgeKey(roots[0], roots[1]) != want) continue;
            const TopoDS_Edge e = TopoDS::Edge(e2f.FindKey(i));
            if (!have(e)) out.push_back({e, ref.a, ref.b});
            ++found;
        }
        if (!found) issues.push_back({Issue::Warn, f.id + ": edge " + want + " no longer exists, so that blend is inactive. The reference is kept."});
    }
    return out;
}
// While a blend is worked out: what its searches for nearest points share. The outermost one keeps each face's grid, where a
// search starts, so an answer depends on the question alone. One for a cross-section, inside it: its searches start from
// the point it found last on that face, the first from the edge's own place there, so they stay on the side of a wall the edge
// is on where the far side is nearer. (A face fillet builds a whole blend inside its own: that one is no section.)
struct LastFeet {
    struct One { Handle(Geom_Surface) s; TopLoc_Location at; double u = 0, v = 0; }; // the face's own surface and its place: a moved face hands out a new copy at every call
    // Points all over a face, made once: where a search with no place to start from begins. whole: all over its surface (its own, s, at
    // at0). way: an extruded surface without end runs that way, so one row of points across it stands for all of it.
    struct Grid { TopoDS_Shape face; Handle(Geom_Surface) s; TopLoc_Location at0; bool whole = false; gp_XYZ way; int nu = 0, nv = 0; std::vector<gp_Pnt2d> uv; std::vector<gp_Pnt> at; };
    // The kernel's own search on a surface, kept: most of its time went into sampling the surface anew for every point.
    struct Search { Handle(Geom_Surface) s; TopLoc_Location at; std::unique_ptr<GeomAPI_ProjectPointOnSurf> find; };
    // A few places all over a surface: the nearest of them is where a point past its limits goes.
    struct Places { Handle(Geom_Surface) s; TopLoc_Location at; std::vector<std::pair<gp_Pnt2d, gp_Pnt>> all; };
    std::vector<One> feet;
    std::list<Grid> grids; // the outermost one's, for all inside it
    std::vector<Search> searches; // the same
    std::list<Places> places;     // the same
    std::recursive_mutex shared;  // over those three: edges are looked along side by side
    LastFeet* const outer;
    const bool section;
    static LastFeet*& current() { static thread_local LastFeet* c = nullptr; return c; }
    explicit LastFeet(bool section = true) : outer(current()), section(section) { current() = this; }
    ~LastFeet() { current() = outer; }
    LastFeet(const LastFeet&) = delete;
    struct On { LastFeet* const was; explicit On(LastFeet* c) : was(current()) { current() = c; } ~On() { current() = was; } On(const On&) = delete; }; // the one a blend began with, on another core
    One* of(const TopoDS_Face& f) { TopLoc_Location at; const Handle(Geom_Surface)& s = BRep_Tool::Surface(f, at); for (One& o : feet) if (o.s == s && o.at == at) return &o; return nullptr; }
};
// The same for each of n edges, or places along one, side by side on the cores: what one finds depends on it alone, and they share the places found on faces.
template <class F> static void hbAlongEach(size_t n, F look) {
    LastFeet* const feet = LastFeet::current();
    if (!sideBySide(n, [&](size_t k) { const LastFeet::On on(feet); look(k); })) throw Standard_Failure("the walls beside an edge couldn't be searched");
}
static bool sameSurface(const TopoDS_Face& a, const TopoDS_Face& b) {
    TopLoc_Location la, lb;
    return BRep_Tool::Surface(a, la) == BRep_Tool::Surface(b, lb) && la == lb;
}
// The nearest point of a surface to p by Newton from (u, v): only where it settles on a real minimum. Up to a quarter of
// its size past the surface's limits it's on the surface as it goes on (its own polynomials): a contact a hair outside, or a
// blend run on past its end. A search finds nothing there, and the surface's first corner was taken instead.
// offset: it stands for the surface that far from it, where the nearest place is the same, unless that one folds over there (false).
static bool footBy(const Handle(Geom_Surface)& s, const gp_Pnt& p, double& u, double& v, double offset) {
    double u0, u1, v0, v1, a = u, b = v;
    s->Bounds(u0, u1, v0, v1);
    const double mu = Precision::IsInfinite(u0) || Precision::IsInfinite(u1) ? 0 : (u1 - u0) / 4, mv = Precision::IsInfinite(v0) || Precision::IsInfinite(v1) ? 0 : (v1 - v0) / 4;
    for (int i = 0; i < 16; ++i) {
        gp_Pnt q; gp_Vec du, dv, uu, vv, uv;
        s->D2(a, b, q, du, dv, uu, vv, uv);
        const gp_Vec d(p, q);
        const double g = d.Dot(du), h = d.Dot(dv), A = du.Dot(du) + d.Dot(uu), C = dv.Dot(dv) + d.Dot(vv), M = du.Dot(dv) + d.Dot(uv), det = A * C - M * M;
        if (!(A > 0) || !(det > 1e-12 * A * std::abs(C))) return false;
        const double sa = (M * h - C * g) / det, sb = (M * g - A * h) / det;
        a += sa; b += sb;
        if ((!s->IsUPeriodic() && (a < u0 - mu || a > u1 + mu)) || (!s->IsVPeriodic() && (b < v0 - mv || b > v1 + mv))) return false;
        if (std::abs(sa) * du.Magnitude() > 1e-10 || std::abs(sb) * dv.Magnitude() > 1e-10) continue; // what is left is that step squared, far under a rounding error
        if (offset != 0) {
            const gp_Vec n = du.Crossed(dv);
            if (n.Magnitude() < 1e-14) return false;
            const double by = offset / n.Magnitude(), E = du.Dot(du) - by * n.Dot(uu), F = du.Dot(dv) - by * n.Dot(uv), G = dv.Dot(dv) - by * n.Dot(vv);
            if (!(E > 0) || !(E * G - F * F > 0)) return false;
        }
        u = a; v = b;
        return true;
    }
    return false;
}
static bool footFrom(const Handle(Geom_Surface)& s, const gp_Pnt& p, double& u, double& v) {
    const auto moved = Handle(Geom_OffsetSurface)::DownCast(s); // a thickened wall: its own derivatives take several times as long
    return (!moved.IsNull() && footBy(moved->BasisSurface(), p, u, v, moved->Offset())) || footBy(s, p, u, v, 0);
}
// Where a point lying on a surface is, in its parameters: Newton from the closest of a few places all over it. False when
// it doesn't land on the point itself (within that much), so it never settles on another place.
static bool placeOn(const Handle(Geom_Surface)& s, const gp_Pnt& p, double& u, double& v, double within = kHbSame) {
    double u0, u1, v0, v1;
    s->Bounds(u0, u1, v0, v1);
    if (Precision::IsInfinite(u0) || Precision::IsInfinite(u1) || Precision::IsInfinite(v0) || Precision::IsInfinite(v1)) return false;
    std::vector<std::pair<double, gp_Pnt2d>> from;
    for (int i = 0; i <= 16; ++i) for (int k = 0; k <= 16; ++k) {
        const gp_Pnt2d q(u0 + (u1 - u0) * i / 16, v0 + (v1 - v0) * k / 16);
        from.push_back({p.SquareDistance(s->Value(q.X(), q.Y())), q});
    }
    std::partial_sort(from.begin(), from.begin() + 4, from.end(), [](const auto& a, const auto& b) { return a.first < b.first; });
    bool found = false;
    for (int i = 0; i < 4; ++i) {
        double x = from[i].second.X(), y = from[i].second.Y();
        if (!footFrom(s, p, x, y)) continue;
        const double away = s->Value(x, y).Distance(p);
        if (away > within || (found && away >= within)) continue;
        u = x; v = y; within = away; found = true;
    }
    return found;
}
// A grid of places over part of a surface: fine enough that every dip in the distance to it shows.
static LastFeet::Grid gridOver(const Handle(Geom_Surface)& s, double a0, double a1, double b0, double b1) {
    LastFeet::Grid g;
    GeomAdaptor_Surface spans(s, a0, a1, b0, b1 > b0 ? b1 : b0 + 1);
    g.nu = std::clamp(6 * spans.NbUIntervals(GeomAbs_C2), 32, 160);
    g.nv = b1 > b0 ? std::clamp(6 * spans.NbVIntervals(GeomAbs_C2), 32, 160) : 0;
    for (int i = 0; i <= g.nu; ++i) for (int k = 0; k <= g.nv; ++k) {
        g.uv.push_back({a0 + (a1 - a0) * i / g.nu, g.nv ? b0 + (b1 - b0) * k / g.nv : b0});
        g.at.push_back(s->Value(g.uv.back().X(), g.uv.back().Y()));
    }
    return g;
}
// The nearest point of a surface to p: from every dip in the distance over the grid by Newton, and the nearest of those.
static bool footOnGrid(const LastFeet::Grid& grid, const Handle(Geom_Surface)& s, const gp_Pnt& p, double& u, double& v) {
    const int w = grid.nv + 1;
    const bool row = grid.way.SquareModulus() > 0;
    auto along = [&](size_t i) { return (p.XYZ() - grid.at[i].XYZ()).Dot(grid.way); };
    static thread_local std::vector<double> d;
    d.resize(grid.at.size());
    for (size_t i = 0; i < d.size(); ++i) d[i] = row ? (p.XYZ() - grid.at[i].XYZ()).Crossed(grid.way).SquareModulus() : p.SquareDistance(grid.at[i]);
    double best = 1e300;
    for (int i = 0; i <= grid.nu; ++i) for (int k = 0; k <= grid.nv; ++k) {
        const double here = d[i * w + k];
        if ((k > 0 && d[i * w + k - 1] < here) || (k < grid.nv && d[i * w + k + 1] < here)) continue;
        bool dip = true;
        for (int a = std::max(i - 1, 0); a <= std::min(i + 1, grid.nu) && dip; a += 2 - (i == 0)) for (int b = std::max(k - 1, 0); b <= std::min(k + 1, grid.nv); ++b) dip = dip && d[a * w + b] >= here;
        if (!dip) continue;
        double x = grid.uv[i * w + k].X(), y = row ? along(i) : grid.uv[i * w + k].Y();
        if (!footFrom(s, p, x, y)) continue;
        if (const double far2 = p.SquareDistance(s->Value(x, y)); far2 < best) { best = far2; u = x; v = y; }
    }
    return best < 1e299;
}
// The way an extruded surface runs, or one offset from it; none for any other.
static gp_XYZ extrudedAlong(Handle(Geom_Surface) s) {
    for (;;) {
        if (const auto trimmed = Handle(Geom_RectangularTrimmedSurface)::DownCast(s)) s = trimmed->BasisSurface();
        else if (const auto moved = Handle(Geom_OffsetSurface)::DownCast(s)) s = moved->BasisSurface();
        else break;
    }
    const auto swept = Handle(Geom_SurfaceOfLinearExtrusion)::DownCast(s);
    return swept.IsNull() ? gp_XYZ() : swept->Direction().XYZ();
}
// The grid all over a surface (own, at: the face's own and its place, since a moved face hands out a new copy at every call). None for one
// without end that isn't extruded.
static const LastFeet::Grid* gridOn(LastFeet* feet, const Handle(Geom_Surface)& own, const TopLoc_Location& at, const Handle(Geom_Surface)& s) {
    while (feet->outer) feet = feet->outer;
    const std::lock_guard hold(feet->shared);
    for (const LastFeet::Grid& g : feet->grids) if (g.s == own && g.at0 == at) return &g;
    double u0, u1, v0, v1;
    s->Bounds(u0, u1, v0, v1);
    if (Precision::IsInfinite(u0) || Precision::IsInfinite(u1)) return nullptr;
    const bool endless = Precision::IsInfinite(v0) || Precision::IsInfinite(v1);
    const gp_XYZ way = endless ? extrudedAlong(s) : gp_XYZ();
    if (endless && way.SquareModulus() == 0) return nullptr;
    std::erase_if(feet->grids, [](const LastFeet::Grid& g) { return !g.s.IsNull() && g.s->GetRefCount() == 1; }); // of a surface nobody has any more
    LastFeet::Grid& g = feet->grids.emplace_back(gridOver(s, u0, u1, endless ? 0 : v0, endless ? 0 : v1));
    g.whole = true; g.s = own; g.at0 = at; g.way = way;
    return &g;
}
// The nearest point of a freeform face's surface to p with no place known to start from: over the face and round it first, then all over
// its surface. The kernel's own search samples the surface again at every call. whole: it looked everywhere, so where it finds none there is none.
static bool footOnFace(LastFeet* feet, const TopoDS_Face& face, const Handle(Geom_Surface)& s, const gp_Pnt& p, double& u, double& v, bool& whole) {
    while (feet->outer) feet = feet->outer;
    const LastFeet::Grid* grid = nullptr;
    std::unique_lock hold(feet->shared);
    for (const LastFeet::Grid& g : feet->grids) if (!g.face.IsNull() && g.face.IsPartner(face) && g.face.Location() == face.Location()) grid = &g;
    if (!grid) {
        double a0, a1, b0, b1, u0, u1, v0, v1;
        BRepTools::UVBounds(face, a0, a1, b0, b1);
        s->Bounds(u0, u1, v0, v1);
        const double mu = (a1 - a0) / 4, mv = (b1 - b0) / 4; // contacts run on past a face's border
        a0 = std::max(a0 - mu, u0); a1 = std::min(a1 + mu, u1); b0 = std::max(b0 - mv, v0); b1 = std::min(b1 + mv, v1);
        LastFeet::Grid& g = feet->grids.emplace_back(gridOver(s, a0, a1, b0, b1));
        g.face = face;
        g.whole = a0 <= u0 && a1 >= u1 && b0 <= v0 && b1 >= v1;
        grid = &g;
    }
    hold.unlock();
    whole = grid->whole;
    if (footOnGrid(*grid, s, p, u, v)) return true;
    if (whole) return false;
    TopLoc_Location at;
    const Handle(Geom_Surface) own = BRep_Tool::Surface(face, at);
    grid = gridOn(feet, own, at, s);
    whole = grid != nullptr;
    return grid && footOnGrid(*grid, s, p, u, v);
}
// The kernel's search for the points of a face's surface square to p: for one that goes on without end.
static bool searchOn(LastFeet* feet, const TopoDS_Face& face, const Handle(Geom_Surface)& s, const gp_Pnt& p, double& u, double& v) {
    while (feet->outer) feet = feet->outer;
    const std::lock_guard hold(feet->shared);
    auto nearest = [&](const GeomAPI_ProjectPointOnSurf& pr) { if (pr.NbPoints() > 0) pr.LowerDistanceParameters(u, v); return pr.NbPoints() > 0; };
    TopLoc_Location at;
    const Handle(Geom_Surface)& own = BRep_Tool::Surface(face, at);
    for (LastFeet::Search& k : feet->searches) if (k.s == own && k.at == at) { k.find->Perform(p); return nearest(*k.find); }
    feet->searches.push_back({own, at, std::make_unique<GeomAPI_ProjectPointOnSurf>(p, s)});
    return nearest(*feet->searches.back().find);
}
// Where a point is on a plane, cylinder, cone, ball or ring, by its formula. False for any other surface.
static bool hbByFormula(const GeomAdaptor_Surface& on, const gp_Pnt& p, double& u, double& v) {
    switch (on.GetType()) {
    case GeomAbs_Plane: ElSLib::Parameters(on.Plane(), p, u, v); return true;
    case GeomAbs_Cylinder: ElSLib::Parameters(on.Cylinder(), p, u, v); return true;
    case GeomAbs_Cone: ElSLib::Parameters(on.Cone(), p, u, v); return true;
    case GeomAbs_Sphere: ElSLib::Parameters(on.Sphere(), p, u, v); return true;
    case GeomAbs_Torus: ElSLib::Parameters(on.Torus(), p, u, v); return true;
    default: return false;
    }
}
} // namespace
// 17 by 17 places all over a face's surface; none where it has no limits.
static std::vector<std::pair<gp_Pnt2d, gp_Pnt>> placesOver(const Handle(Geom_Surface)& s) {
    std::vector<std::pair<gp_Pnt2d, gp_Pnt>> all;
    double u0, u1, v0, v1;
    s->Bounds(u0, u1, v0, v1);
    if (Precision::IsInfinite(u0) || Precision::IsInfinite(u1) || Precision::IsInfinite(v0) || Precision::IsInfinite(v1)) return all;
    for (int i = 0; i <= 16; ++i) for (int k = 0; k <= 16; ++k) {
        const gp_Pnt2d q(u0 + (u1 - u0) * i / 16, v0 + (v1 - v0) * k / 16);
        all.push_back({q, s->Value(q.X(), q.Y())});
    }
    return all;
}
static const std::vector<std::pair<gp_Pnt2d, gp_Pnt>>& placesOn(LastFeet* feet, const TopoDS_Face& face, const Handle(Geom_Surface)& s) {
    while (feet->outer) feet = feet->outer;
    TopLoc_Location at;
    const Handle(Geom_Surface)& own = BRep_Tool::Surface(face, at);
    const std::lock_guard hold(feet->shared);
    for (const LastFeet::Places& k : feet->places) if (k.s == own && k.at == at) return k.all;
    feet->places.push_back({own, at, placesOver(s)});
    return feet->places.back().all;
}
// A face's outward normal at the point of it nearest p (foot: that point).
gp_Vec faceNormalAt(const TopoDS_Face& face, const gp_Pnt& p, gp_Pnt* foot, gp_Pnt2d* at) {
    const Handle(Geom_Surface) s = BRep_Tool::Surface(face);
    double u = 0, v = 0;
    const bool byFormula = s->IsKind(STANDARD_TYPE(Geom_ElementarySurface)) && hbByFormula(GeomAdaptor_Surface(s), p, u, v);
    LastFeet* const feet = byFormula ? nullptr : LastFeet::current();
    LastFeet::One* const last = feet ? feet->of(face) : nullptr; // none but within a section
    bool found = byFormula, whole = false;
    if (last) { u = last->u; v = last->v; found = footFrom(s, p, u, v); }
    if (!found && feet) found = footOnFace(feet, face, s, p, u, v, whole);
    if (!found) {
        if (LastFeet* const kept = LastFeet::current()) found = !whole && searchOn(kept, face, s, p, u, v);
        else if (const GeomAPI_ProjectPointOnSurf pr(p, s); pr.NbPoints() > 0) { pr.LowerDistanceParameters(u, v); found = true; }
        if (!found) { // none square to it: past its limits
            double best = 1e300;
            LastFeet* const kept = LastFeet::current();
            for (const auto& [q, P] : kept ? placesOn(kept, face, s) : placesOver(s)) if (const double d = P.SquareDistance(p); d < best) { best = d; u = q.X(); v = q.Y(); found = true; }
            if (found) footFrom(s, p, u, v);
        }
    }
    if (feet && feet->section && found) { if (last) { last->u = u; last->v = v; } else { TopLoc_Location at; const Handle(Geom_Surface) own = BRep_Tool::Surface(face, at); feet->feet.push_back({own, at, u, v}); } }
    gp_Pnt q;
    gp_Vec du, dv;
    s->D1(u, v, q, du, dv);
    gp_Vec n = du.Crossed(dv);
    if (foot) *foot = q;
    if (at) *at = gp_Pnt2d(u, v);
    if (n.Magnitude() < 1e-14) return gp_Vec(0, 0, 0);
    n.Normalize();
    if (face.Orientation() == TopAbs_REVERSED) n.Reverse();
    return n;
}
namespace {
// Two edges or two faces run on smoothly from one another when they turn by no more than this where they meet, about 1.15
// degrees: the directions they go in there, or their normals. The one place this is said.
const double kSmoothTurn = 0.02;
static bool runsSmoothly(const gp_Vec& a, const gp_Vec& b) { return a.Magnitude() > 1e-300 && b.Magnitude() > 1e-300 && a.Angle(b) <= kSmoothTurn; }
static bool smoothAt(const TopoDS_Face& F, const TopoDS_Face& G, const gp_Pnt& p) { return runsSmoothly(faceNormalAt(F, p), faceNormalAt(G, p)); } // p: on the edge between them
// A wall and the faces running on smoothly from it, one after another. skip: edges not to go over; across: the face beyond an edge.
template <class Skip, class Across> std::vector<TopoDS_Face> smoothlyFrom(const TopoDS_Face& wall, Skip&& skip, Across&& across) {
    std::vector<TopoDS_Face> found{wall};
    TopTools_MapOfShape seen;
    seen.Add(wall);
    for (size_t i = 0; i < found.size(); ++i)
        for (TopExp_Explorer x(found[i], TopAbs_EDGE); x.More(); x.Next()) {
            const TopoDS_Edge e = TopoDS::Edge(x.Current());
            if (BRep_Tool::Degenerated(e) || skip(e)) continue;
            const TopoDS_Face G = across(e, found[i]);
            if (G.IsNull() || seen.Contains(G) || !smoothAt(found[i], G, gp_Pnt(edgeMiddle(e)))) continue;
            seen.Add(G);
            found.push_back(G);
        }
    return found;
}
// Whether face G is the wall F going on past V, where the edges a and b meet: round V, over neither of them, one runs on smoothly into the other.
static bool hbSameWall(const TopTools_IndexedDataMapOfShapeListOfShape& e2f, const TopoDS_Vertex& V, const TopoDS_Edge& a, const TopoDS_Edge& b, const TopoDS_Face& F, const TopoDS_Face& G) {
    auto skip = [&](const TopoDS_Edge& e) { TopoDS_Vertex g0, g1; TopExp::Vertices(e, g0, g1); return e.IsSame(a) || e.IsSame(b) || (!g0.IsSame(V) && !g1.IsSame(V)); };
    auto across = [&](const TopoDS_Edge& e, const TopoDS_Face& of) {
        if (!e2f.Contains(e) || e2f.FindFromKey(e).Extent() != 2) return TopoDS_Face();
        const TopTools_ListOfShape& two = e2f.FindFromKey(e);
        return TopoDS::Face(two.First().IsSame(of) ? two.Last() : two.First());
    };
    for (const TopoDS_Face& X : smoothlyFrom(F, skip, across)) if (X.IsSame(G)) return true;
    return false;
}
// Whether the walls beside edge a go on beside b past V, on both sides. An edge may run dead straight on where a wall steps back: the
// blend can't, it ends on the face across the step.
static bool hbWallsRunOn(const TopTools_IndexedDataMapOfShapeListOfShape& e2f, const TopoDS_Vertex& V, const TopoDS_Edge& a, const TopoDS_Edge& b) {
    auto same = [&](const TopoDS_Shape& F, const TopoDS_Shape& G) { return hbSameWall(e2f, V, a, b, TopoDS::Face(F), TopoDS::Face(G)); };
    const TopTools_ListOfShape &A = e2f.FindFromKey(a), &B = e2f.FindFromKey(b);
    return (same(A.First(), B.First()) && same(A.Last(), B.Last())) || (same(A.First(), B.Last()) && same(A.Last(), B.First()));
}
// Whether a curve is all further from p than that, as the box round its poles, which holds all of it, says. False: it may not be.
static bool hbFurther(const Handle(Geom_Curve)& c, const gp_Pnt& p, double than) {
    const auto b = Handle(Geom_BSplineCurve)::DownCast(c);
    if (b.IsNull()) return false;
    gp_XYZ lo(1e300, 1e300, 1e300), hi(-1e300, -1e300, -1e300);
    for (const gp_Pnt& q : b->Poles()) for (int k = 1; k <= 3; ++k) { lo.SetCoord(k, std::min(lo.Coord(k), q.Coord(k))); hi.SetCoord(k, std::max(hi.Coord(k), q.Coord(k))); }
    double off = 0;
    for (int k = 1; k <= 3; ++k) { const double d = std::max({lo.Coord(k) - p.Coord(k), p.Coord(k) - hi.Coord(k), 0.0}); off += d * d; }
    return off > than * than;
}
// The place on a face's border nearest p. Every corner first, then only the edges whose poles come nearer than what's found.
struct HbNearest { double away = 1e300, w = 0; TopoDS_Edge e; bool inner = false; }; // inner: on that edge, clear of its ends
static HbNearest nearestOnBorder(const TopoDS_Face& face, const gp_Pnt& p) {
    struct Side { TopoDS_Edge e; Handle(Geom_Curve) c; double f, l; };
    std::vector<Side> sides;
    HbNearest out;
    for (TopExp_Explorer x(face, TopAbs_EDGE); x.More(); x.Next()) {
        Side s{TopoDS::Edge(x.Current()), {}, 0, 0};
        if (BRep_Tool::Degenerated(s.e) || BRep_Tool::IsClosed(s.e, face)) continue;
        s.c = BRep_Tool::Curve(s.e, s.f, s.l);
        if (s.c.IsNull()) continue;
        for (const double w : {s.f, s.l}) if (const double d = s.c->Value(w).Distance(p); d < out.away) out = {d, w, s.e, false};
        sides.push_back(s);
    }
    for (const Side& s : sides) {
        if (hbFurther(s.c, p, out.away)) continue;
        if (const auto straight = Handle(Geom_Line)::DownCast(s.c); !straight.IsNull()) {
            const double w = ElCLib::Parameter(straight->Lin(), p), away = straight->Lin().Distance(p);
            if (w < s.f || w > s.l || away >= out.away) continue;
            out = {away, w, s.e, true};
        } else {
            const GeomAPI_ProjectPointOnCurve at(p, s.c, s.f, s.l);
            if (at.NbPoints() == 0 || at.LowerDistance() >= out.away) continue;
            out = {at.LowerDistance(), at.LowerDistanceParameter(), s.e, true};
        }
        const gp_Pnt q = s.c->Value(out.w);
        out.inner = q.Distance(s.c->Value(s.f)) > kHbSame && q.Distance(s.c->Value(s.l)) > kHbSame;
    }
    return out;
}
// The way into a face from the corner that is the border's place nearest a point, between the ways in from the two edges that meet there: a point no other place
// of the border is nearer to is on that side of the corner, or right on the other. None where they aren't two, or where they meet more sharply than at 60 degrees. n: the face's normal.
static gp_Vec intoCorner(const TopoDS_Face& face, const HbNearest& by, const gp_Vec& n) {
    double f, l;
    BRep_Tool::Range(by.e, f, l);
    TopoDS_Vertex v[2];
    TopExp::Vertices(TopoDS::Edge(by.e.Oriented(TopAbs_FORWARD)), v[0], v[1]);
    const TopoDS_Vertex corner = v[by.w != f];
    std::vector<gp_Vec> in;
    for (TopExp_Explorer x(face, TopAbs_EDGE); x.More(); x.Next()) {
        const TopoDS_Edge e = TopoDS::Edge(x.Current());
        TopExp::Vertices(TopoDS::Edge(e.Oriented(TopAbs_FORWARD)), v[0], v[1]);
        for (int k = 0; k < 2; ++k) if (v[k].IsSame(corner)) {
            const Handle(Geom_Curve) c = BRep_Tool::Curve(e, f, l);
            if (c.IsNull() || BRep_Tool::Degenerated(e) || BRep_Tool::IsClosed(e, face) || (e.Orientation() != TopAbs_FORWARD && e.Orientation() != TopAbs_REVERSED)) return gp_Vec();
            gp_Pnt q; gp_Vec along;
            c->D1(k ? l : f, q, along);
            in.push_back(n.Crossed(e.Orientation() == TopAbs_REVERSED ? along.Reversed() : along));
            if (in.back().Magnitude() < 1e-300) return gp_Vec();
            in.back().Normalize();
        }
    }
    return in.size() == 2 && in[0].Dot(in[1]) >= -0.5 ? (in[0] + in[1]).Normalized() : gp_Vec();
}
// Whether the point of a face's surface nearest p is inside the face, on its border, or outside. The border's nearest edge, or the
// two at its nearest corner, say which, by the side of them the point is on: a few microns outside a long wall, the kernel's own test
// said inside at some places along it. That one is asked right on a border. there: p's place on the surface, where it is known.
static TopAbs_State stateOn(const TopoDS_Face& face, const gp_Pnt& p, const gp_Pnt2d* there = nullptr) {
    std::optional<LastFeet> from;
    if (there) {
        from.emplace();
        TopLoc_Location at;
        const Handle(Geom_Surface) S = BRep_Tool::Surface(face, at);
        from->feet.push_back({S, at, there->X(), there->Y()});
    }
    gp_Pnt foot;
    gp_Pnt2d uv;
    const gp_Vec n = faceNormalAt(face, p, &foot, &uv);
    if (const HbNearest by = nearestOnBorder(face, foot); !by.e.IsNull() && by.away > std::max(BRep_Tool::Tolerance(by.e), kHbSame)) {
        double f, l;
        gp_Pnt q; gp_Vec along;
        BRep_Tool::Curve(by.e, f, l)->D1(by.w, q, along);
        const gp_Vec in = by.inner ? n.Crossed(by.e.Orientation() == TopAbs_REVERSED ? along.Reversed() : along) : intoCorner(face, by, n);
        const double side = in.Magnitude() > 1e-300 ? gp_Vec(q, foot).Dot(in) : 0; // how far inside it
        if (by.inner ? side != 0 : std::abs(side) > by.away / 4) return side > 0 ? TopAbs_IN : TopAbs_OUT; // a corner: on a flat face no more than 60 degrees off that way, or off right against it; the kernel is asked where the face bends too much to say
    }
    const TopAbs_State st = BRepClass_FaceClassifier(face, uv, 1e-9).State();
    // Past the surface's own limits the nearest place is on the border, but the point isn't: it's beyond it.
    return st == TopAbs_ON && p.Distance(foot) > std::max(BRep_Tool::MaxTolerance(face, TopAbs_EDGE), kHbSame) ? TopAbs_OUT : st;
}
// ---- Fillets and chamfers: sections across an edge, lofted into the blend face and stitched in (hbRebuild) ----
namespace {
constexpr double kHbPi = 3.14159265358979323846;
// One cross-section of a blend: its curves end to end.
struct HbSection { std::vector<Handle(Geom_Curve)> pieces; gp_Pnt middle, centre; bool ok = false, ball = false, pinch = false; std::optional<std::array<gp_Pnt2d, 2>> on; }; // ball: a ball touches both walls, at centre; pinch: all one point; on: where its two ends are on the walls' surfaces, if known
Handle(Geom_Curve) hbBezier(const std::vector<gp_Pnt>& poles, const std::vector<double>& weights = {}) {
    NCollection_Array1<gp_Pnt> p(1, (int)poles.size());
    for (int i = 0; i < (int)poles.size(); ++i) p.SetValue(i + 1, poles[i]);
    if (weights.empty()) return new Geom_BezierCurve(p);
    NCollection_Array1<double> w(1, (int)weights.size());
    for (int i = 0; i < (int)weights.size(); ++i) w.SetValue(i + 1, weights[i]);
    return new Geom_BezierCurve(p, w);
}
// The middle weight w of a conic from a to b about corner c whose curvature radius at its shoulder is `radius`. Cut in two there, either
// half's end curvature is 4 h w / |ab|^2, with h how far c is from the line ab.
double hbConicWeightForRadius(const gp_Pnt& a, const gp_Pnt& c, const gp_Pnt& b, double radius) {
    const double ab = a.Distance(b), h = gp_Vec(a, c).Crossed(gp_Vec(a, b)).Magnitude() / std::max(ab, 1e-300);
    return ab * ab / std::max(4 * h * radius, 1e-300);
}
// The blend curve from a to b, tangent to the lines a-c and b-c, in the feature's profile.
Handle(Geom_Curve) hbProfile(const Feature& f, double scale, const gp_Pnt& a, const gp_Pnt& c, const gp_Pnt& b) {
    if (f.kind == Kind::Chamfer) return hbBezier({a, b});
    const gp_Vec ca(c, a), cb(c, b);
    const double corner = ca.Magnitude() > 1e-300 && cb.Magnitude() > 1e-300 ? ca.Angle(cb) : kHbPi / 2;
    switch (f.profile) {
    case 1: return hbBezier({a, c, b}, {1, f.rho / (1 - f.rho), 1});
    case 2: return hbBezier({a, c, b}, {1, hbConicWeightForRadius(a, c, b, f.conicRadius * scale), 1});
    case 3: { // curvature continuous: three poles on each leg, so the curvature falls to that of a flat face at both ends
        auto on = [](const gp_Pnt& from, const gp_Pnt& to, double k) { return gp_Pnt(from.XYZ() + (to.XYZ() - from.XYZ()) * k); };
        return hbBezier({a, on(a, c, 0.35), on(a, c, 0.5), on(b, c, 0.5), on(b, c, 0.35), b});
    }
    default: return hbBezier({a, c, b}, {1, std::sin(corner / 2), 1}); // a circle (an ellipse when the legs differ)
    }
}
// The point nearest the two lines' closest approach.
gp_Pnt hbMeet(const gp_Pnt& p, const gp_Vec& u, const gp_Pnt& q, const gp_Vec& v, const gp_Pnt& fallback) {
    const gp_Vec w(q, p);
    const double a = u.Dot(u), b = u.Dot(v), c = v.Dot(v), d = u.Dot(w), e = v.Dot(w), den = a * c - b * b;
    if (std::abs(den) < 1e-12 * a * c) return fallback;
    const double s = (b * e - c * d) / den, t = (a * e - b * d) / den;
    return gp_Pnt((p.XYZ() + u.XYZ() * s + q.XYZ() + v.XYZ() * t) / 2);
}
// The direction into a face, away from its edge at p, square to the edge's direction T.
gp_Vec hbInward(const TopoDS_Face& face, const gp_Pnt& p, const gp_Vec& T, double probe) {
    gp_Vec in = faceNormalAt(face, p).Crossed(T);
    if (in.Magnitude() < 1e-12) return in;
    in.Normalize();
    BRepClass_FaceClassifier cls(face, p.Translated(in * probe), probe * 0.1);
    if (cls.State() != TopAbs_IN && cls.State() != TopAbs_ON) in.Reverse();
    return in;
}
// The same, exactly: across the edge's own curve on the face (at u, the edge's parameter). A face's inside is on the left
// of its boundary in its parameter plane, so the way the edge runs in it says which side. A probe beside the edge chose
// wrongly on swept freeform faces, and right at an inward corner (where it fell on the next edge, or past it).
gp_Vec hbInwardAlong(const TopoDS_Face& face, const TopoDS_Edge& edge, double u, const gp_Pnt& p, const gp_Vec& T, double probe) {
    double f0, l0;
    const Handle(Geom2d_Curve) pc = BRep_Tool::CurveOnSurface(edge, face, f0, l0);
    TopAbs_Orientation runs = TopAbs_EXTERNAL;
    for (TopExp_Explorer x(face.Oriented(TopAbs_FORWARD), TopAbs_EDGE); x.More() && runs == TopAbs_EXTERNAL; x.Next()) if (x.Current().IsSame(edge)) runs = x.Current().Orientation();
    if (pc.IsNull() || BRep_Tool::IsClosed(edge, face) || (runs != TopAbs_FORWARD && runs != TopAbs_REVERSED)) return hbInward(face, p, T, probe);
    gp_Pnt2d uv;
    gp_Vec2d d;
    pc->D1(std::clamp(u, std::min(f0, l0), std::max(f0, l0)), uv, d);
    if (d.Magnitude() < 1e-300) return hbInward(face, p, T, probe);
    gp_Vec2d across(-d.Y(), d.X());
    if (runs == TopAbs_REVERSED) across.Reverse();
    across.Normalize();
    TopLoc_Location at;
    const Handle(Geom_Surface)& s = BRep_Tool::Surface(face, at);
    gp_Pnt q;
    gp_Vec su, sv;
    s->D1(uv.X(), uv.Y(), q, su, sv);
    if (!at.IsIdentity()) { su.Transform(at.Transformation()); sv.Transform(at.Transformation()); }
    gp_Vec in = su * across.X() + sv * across.Y();
    in -= T * in.Dot(T);
    if (in.Magnitude() < 1e-12) return hbInward(face, p, T, probe);
    // Square to the normal and to T, not only to T: the edge's own curve may lean out of the face by a hair, and at the tip where
    // two rounds run on smoothly into one another that alone kept their walls from looking level.
    gp_Vec flat = su.Crossed(sv).Crossed(T);
    if (flat.Magnitude() < 1e-12 * su.Crossed(sv).Magnitude()) return in.Normalized();
    if (flat.Dot(in) < 0) flat.Reverse();
    return flat.Normalized();
}
// Which way the edge between two faces runs at p, from the faces: its own curve (along T there) may lean a hair at its end.
gp_Vec hbAlongWalls(const TopoDS_Face& F1, const TopoDS_Face& F2, const gp_Pnt& p, const gp_Vec& T) {
    const gp_Vec way = faceNormalAt(F1, p).Crossed(faceNormalAt(F2, p));
    return way.Magnitude() <= gp::Resolution() ? T.Normalized() : way.Normalized() * (way.Dot(T) < 0 ? -1 : 1); // level with each other they don't say
}
// Where two walls really meet, in the plane square to T through E: an edge may lie some microns off them, more than a blend
// is wide just before it has narrowed to nothing. E itself where they run on into one another.
gp_Pnt hbTrueCorner(const TopoDS_Face& F1, const TopoDS_Face& F2, const gp_Pnt& E, const gp_Vec& T) {
    gp_Pnt p = E, q1, q2;
    for (int i = 0; i < 20; ++i) {
        const gp_Vec n1 = faceNormalAt(F1, p, &q1), n2 = faceNormalAt(F2, p, &q2);
        const double det = n1.Dot(n2.Crossed(T));
        if (std::abs(det) < 1e-9) return E;
        const gp_Vec by = (n2.Crossed(T) * gp_Vec(p, q1).Dot(n1) + T.Crossed(n1) * gp_Vec(p, q2).Dot(n2) + n1.Crossed(n2) * gp_Vec(p, E).Dot(T)) / det;
        p.Translate(by);
        if (by.Magnitude() <= 1e-14) break;
    }
    return p;
}

// Whether a round of radius r has no width, the angle its walls make being so near flat: its contacts are one point.
static bool hbShrunk(double open, double r) { return open > kHbPi / 2 && r / std::tan(open / 2) <= kHbSame; }
// a (n x n) times x = b, by elimination; x is left in b. What the equations leave free stays 0: a ball as round as the wall
// it lies in touches it all round, and its contact keeps the place it was given. Whether they were met is the caller's to ask.
// They come in metres per metre, so a term's size alone says whether it's there or only rounding.
template <int n> void hbSolve(double (&a)[n][n], double (&b)[n]) {
    double x[n] = {};
    int col[n], rank = 0;
    for (int i = 0; i < n; ++i) col[i] = i;
    for (; rank < n; ++rank) {
        int p = rank, q = rank;
        for (int i = rank; i < n; ++i) for (int j = rank; j < n; ++j) if (std::abs(a[i][j]) > std::abs(a[p][q])) { p = i; q = j; }
        if (std::abs(a[p][q]) < 1e-12) break;
        std::swap(a[rank], a[p]); std::swap(b[rank], b[p]); std::swap(col[rank], col[q]);
        for (int i = 0; i < n; ++i) std::swap(a[i][rank], a[i][q]);
        for (int i = rank + 1; i < n; ++i) { const double m = a[i][rank] / a[rank][rank]; for (int j = rank; j < n; ++j) a[i][j] -= m * a[rank][j]; b[i] -= m * b[rank]; }
    }
    for (int k = rank - 1; k >= 0; --k) { double r = b[k]; for (int j = k + 1; j < rank; ++j) r -= a[k][j] * x[col[j]]; x[col[k]] = r / a[k][k]; }
    for (int i = 0; i < n; ++i) b[i] = x[i];
}
// A ball touching a face at (u, v): its centre c, square off the face there, and how that moves with the contact, per metre
// it goes along u or v.
struct HbTouch {
    Handle(Geom_Surface) S;
    double u = 0, v = 0, su = 1, sv = 1, off = 0; // su, sv: metres to one of u, of v; off: the ball's radius, below 0 inside the material
    bool flip = false;
    gp_Pnt at, c;
    gp_Vec n, du, dv, cu, cv;
    HbTouch(const TopoDS_Face& F, const gp_Pnt& near2, double off) : S(BRep_Tool::Surface(F)), off(off), flip(F.Orientation() == TopAbs_REVERSED) {
        gp_Pnt q; gp_Pnt2d uv;
        faceNormalAt(F, near2, &q, &uv);
        u = uv.X(); v = uv.Y();
    }
    HbTouch(const TopoDS_Face& F, const gp_Pnt2d& on, double off) : S(BRep_Tool::Surface(F)), u(on.X()), v(on.Y()), off(off), flip(F.Orientation() == TopAbs_REVERSED) {}
    bool place() {
        gp_Vec uu, vv, uv;
        S->D2(u, v, at, du, dv, uu, vv, uv);
        n = du.Crossed(dv);
        const double size = n.Magnitude();
        if (size < 1e-300) return false;
        n /= size;
        auto turn = [&](const gp_Vec& d) { return (d - n * n.Dot(d)) / size; };
        const gp_Vec nu = turn(uu.Crossed(dv) + du.Crossed(uv)), nv = turn(uv.Crossed(dv) + du.Crossed(vv));
        const double k = flip ? -off : off;
        c = at.Translated(n * k);
        su = du.Magnitude(); sv = dv.Magnitude();
        cu = (du + nu * k) / su; cv = (dv + nv * k) / sv;
        if (flip) n.Reverse();
        return true;
    }
    double way(double a, double b) const { return (du * (a / su) + dv * (b / sv)).Magnitude(); }
    // How the contact goes on the face as the centre goes along d.
    gp_Vec along(const gp_Vec& d) const {
        double m[2][2] = {{cu.Dot(cu), cu.Dot(cv)}, {cu.Dot(cv), cv.Dot(cv)}}, x[2] = {cu.Dot(d), cv.Dot(d)};
        hbSolve(m, x);
        return du * (x[0] / su) + dv * (x[1] / sv);
    }
    // Whether the ball lies clear of the face round the place it touches: the face bends towards it nowhere tighter than the ball does.
    // How the centre moves with the contact is 1 less the radius over the bend's, so below 0 where it's tighter.
    bool fits() const {
        const gp_Vec a = du / su, b = dv / sv;
        const double g = a.Dot(b), d = 1 - g * g, aa = a.Dot(cu), ab = a.Dot(cv), ba = b.Dot(cu), bb = b.Dot(cv);
        const double half = (aa + bb - g * (ab + ba)) / d / 2, both = (aa * bb - ab * ba) / d;
        return (half - std::sqrt(std::max(half * half - both, 0.0))) * std::abs(off) >= -kHbSame;
    }
    void go(double a, double b) {
        const Handle(Geom_SphericalSurface) ball = Handle(Geom_SphericalSurface)::DownCast(S);
        if (ball.IsNull()) { u += a / su; v += b / sv; return; }
        const double was = u; // over a sphere in space: beside its pole a step along u goes round it many times
        ElSLib::Parameters(ball->Sphere(), at.Translated(du * (a / su) + dv * (b / sv)), u, v);
        u += std::round((was - u) / (2 * M_PI)) * 2 * M_PI;
    }
};
// Newton's steps settle: down to nothing, or to what rounding leaves of them.
struct HbSettled {
    double was = 1e300;
    bool operator()(double step) { const bool done = step <= 1e-14 || (step <= 1e-10 && step >= 0.5 * was); was = step; return done; }
};
// The point on the face `leg` from E, in the plane square to T through E, starting along dir. n, on: the face's normal there, and its place on the surface.
gp_Pnt hbAlongFace(const TopoDS_Face& face, const gp_Pnt& E, const gp_Vec& T, const gp_Vec& dir, double leg, gp_Vec& n, gp_Pnt2d& on) {
    gp_Pnt q = E.Translated(dir * leg);
    HbSettled settled;
    for (int i = 0; i < 8; ++i) {
        gp_Pnt foot;
        faceNormalAt(face, q, &foot);
        gp_Vec v(E, foot);
        v -= T * v.Dot(T);
        if (v.Magnitude() < 1e-300) { q = foot; break; }
        const gp_Pnt was = q;
        q = E.Translated(v.Normalized() * leg);
        if (settled(was.Distance(q))) break; // on a flat wall at once
    }
    n = faceNormalAt(face, q, &q, &on);
    return q;
}
// The ball of radius r touching both faces, its centre in the plane square to T through E: a and b, where it touches them,
// start from the points given (or the places on the faces, and on: where they end up); na, nb: the faces' outward normals there. inside: the ball lies in the material (a ridge) or
// outside it (a hollow). Which ball it is depends on the plane alone, not on the edge: the ball's way between two walls is
// the same whatever curve leads it.
bool hbRoll(HbTouch A, HbTouch B, const gp_Pnt& E, const gp_Vec& T, double r, gp_Pnt& a, gp_Pnt& b, gp_Vec& na, gp_Vec& nb, gp_Pnt2d* on = nullptr) {
    HbSettled settled;
    HbTouch A1 = A, B1 = B;
    double least = 1e300;
    auto touches = [&](const HbTouch& A, const HbTouch& B) { a = A.at; b = B.at; na = A.n; nb = B.n; if (on) { on[0] = {A.u, A.v}; on[1] = {B.u, B.v}; } return true; };
    for (int i = 0; i < 60; ++i) {
        if (!A.place() || !B.place()) return false;
        const gp_Vec gap(A.c, B.c);
        double m[4][4], x[4];
        for (int k = 0; k < 3; ++k) { m[k][0] = A.cu.Coord(k + 1); m[k][1] = A.cv.Coord(k + 1); m[k][2] = -B.cu.Coord(k + 1); m[k][3] = -B.cv.Coord(k + 1); x[k] = gap.Coord(k + 1); }
        m[3][0] = A.cu.Dot(T); m[3][1] = A.cv.Dot(T); m[3][2] = m[3][3] = 0;
        x[3] = gp_Vec(A.c, E).Dot(T);
        const double off = std::max(gap.Magnitude(), std::abs(x[3]));
        hbSolve(m, x);
        const double step = std::max(A.way(x[0], x[1]), B.way(x[2], x[3])), part = step > r ? r / step : 1; // not round to the walls' far side
        if (settled(step)) return off <= kHbSolved && touches(A, B);
        if (off < least) { least = off; A1 = A; B1 = B; }
        A.go(x[0] * part, x[1] * part); B.go(x[2] * part, x[3] * part);
    }
    // It never settles where the ball only just fits, between walls that face each other: touching both, the steps are only rounding. It is where it touched them best.
    return least <= kHbSolved && touches(A1, B1);
}

// The ball touching three faces, its radius r found with it; sign: 1 outside the material, -1 in it.
bool hbRollThree(HbTouch A, HbTouch B, HbTouch M, const gp_Pnt& E, const gp_Vec& T, double sign, double& r, gp_Pnt& a, gp_Pnt& b, gp_Pnt& m) {
    HbSettled settled;
    for (int i = 0; i < 60; ++i) {
        A.off = B.off = M.off = sign * r;
        if (!(r > 0) || !A.place() || !B.place() || !M.place()) return false;
        const gp_Vec toB(A.c, B.c), toM(A.c, M.c);
        double q[7][7] = {}, x[7];
        for (int k = 0; k < 3; ++k) {
            const int c = k + 1;
            q[k][0] = q[k + 3][0] = A.cu.Coord(c); q[k][1] = q[k + 3][1] = A.cv.Coord(c);
            q[k][2] = -B.cu.Coord(c); q[k][3] = -B.cv.Coord(c); q[k][6] = sign * (A.n - B.n).Coord(c); x[k] = toB.Coord(c);
            q[k + 3][4] = -M.cu.Coord(c); q[k + 3][5] = -M.cv.Coord(c); q[k + 3][6] = sign * (A.n - M.n).Coord(c); x[k + 3] = toM.Coord(c);
        }
        q[6][0] = A.cu.Dot(T); q[6][1] = A.cv.Dot(T); q[6][6] = sign * A.n.Dot(T); x[6] = gp_Vec(A.c, E).Dot(T);
        const double off = std::max({toB.Magnitude(), toM.Magnitude(), std::abs(x[6])});
        hbSolve(q, x);
        const double step = std::max({A.way(x[0], x[1]), B.way(x[2], x[3]), M.way(x[4], x[5]), std::abs(x[6])}), part = step > r / 2 ? r / 2 / step : 1;
        if (settled(step)) { a = A.at; b = B.at; m = M.at; return off <= kHbSolved; }
        A.go(x[0] * part, x[1] * part); B.go(x[2] * part, x[3] * part); M.go(x[4] * part, x[5] * part); r += x[6] * part;
    }
    return false;
}
// The section a ball touching both walls at a and b leaves, its centre at C, in the plane square to way, bulging towards the
// edge at E. Made from the centre, not from where the walls' tangents meet: round a half circle they never do.
static Handle(Geom_Curve) hbBallSection(const Feature& f, double scale, const gp_Pnt& a, const gp_Pnt& b, const gp_Pnt& C, const gp_Vec& way, const gp_Pnt& E) {
    gp_Vec m = way.Crossed(gp_Vec(a, b)); // towards the arc's middle
    if (m.Magnitude() < 1e-300) return nullptr;
    m.Normalize();
    if (m.Dot(gp_Vec(C, E)) < 0) m.Reverse();
    const double r = C.Distance(a), h = m.Dot(gp_Vec(C, a)) / r; // h: the cosine of half the arc
    if (f.profile != 0) return h > 0 ? hbProfile(f, scale, a, C.Translated(m * (r / h)), b) : Handle(Geom_Curve)();
    if (h >= 0.25) return hbBezier({a, C.Translated(m * (r / h)), b}, {1, h, 1});
    const double w = (1 + 2 * h) / 3; // the same arc one degree up, whose poles stay near it; past 240 degrees none do
    if (!(w > 0)) return nullptr;
    const gp_XYZ mid = C.XYZ() * h + m.XYZ() * r; // the middle pole times its weight
    return hbBezier({a, gp_Pnt((a.XYZ() + mid * 2) / (3 * w)), gp_Pnt((b.XYZ() + mid * 2) / (3 * w)), b}, {1, w, w, 1});
}
// An edge blend's section at E: faces F1 (first distance) and F2, their directions away from the edge in1 and in2.
// d1, d2: the fillet's radii (circular-equivalent) or the chamfer's distances. cut: true where the blend takes material.
// ridge: whether the edge is one, when the faces given are ones further on from its own (they aren't at the edge).
HbSection hbEdgeSection(const Feature& f, double scale, const gp_Pnt& E, const gp_Vec& T, const TopoDS_Face& F1, const gp_Vec& in1,
                        const TopoDS_Face& F2, const gp_Vec& in2, double d1, double d2, bool& cut, bool sheet = false, const bool* ridge = nullptr) {
    HbSection out;
    const double open = in1.Angle(in2); // the angle the faces make across the edge
    const bool rolls = !sheet && f.kind == Kind::Fillet && d1 == d2;
    if (rolls && f.profile == 0 && hbShrunk(open, d1)) {
        TColgp_Array1OfPnt at(1, 3);
        at.Init(E);
        out.pieces = {new Geom_BezierCurve(at)};
        out.middle = E;
        out.ok = out.pinch = true;
        return out;
    }
    if (open < kSmoothTurn || (!rolls && open > kHbPi - kSmoothTurn)) return out;
    const bool isRidge = ridge ? *ridge : in1.Dot(faceNormalAt(F2, E)) < 0;
    double leg1 = d1, leg2 = d2;
    if (f.kind == Kind::Fillet) { leg1 = d1 / std::tan(open / 2); leg2 = d2 / std::tan(open / 2); }
    else if (f.blendType == 0) leg2 = leg1;
    else if (f.blendType == 2) { const double a = f.chamferAngle * kHbPi / 180; leg2 = leg1 * std::sin(a) / std::max(std::sin(open + a), 1e-9); }
    else if (f.blendType == 3) leg1 = leg2 = d1 / std::tan(open / 2);
    gp_Vec na, nb, way = T; // way: square to the section
    gp_Pnt2d on[2]; // where a and b are on the faces' surfaces
    gp_Pnt a = hbAlongFace(F1, E, T, in1, leg1, na, on[0]), b = hbAlongFace(F2, E, T, in2, leg2, nb, on[1]);
    if (na.Magnitude() < 0.5 || nb.Magnitude() < 0.5) return out;
    if (!sheet && f.kind == Kind::Fillet && d1 == d2) {
        // The solver may also find the circle on the far side of an edge.
        auto roll = [&](double r) { return hbRoll(HbTouch(F1, on[0], isRidge ? -r : r), HbTouch(F2, on[1], isRidge ? -r : r), E, T, r, a, b, na, nb, on) && gp_Vec(E, a).Dot(in1) > 0 && gp_Vec(E, b).Dot(in2) > 0; };
        bool rolled = roll(d1);
        if (!rolled) { // the walls bend away too far for that start: grown from a small circle, each from the one before
            gp_Pnt2d ahead[2];
            a = hbAlongFace(F1, E, T, in1, leg1 / 32, na, on[0]); b = hbAlongFace(F2, E, T, in2, leg2 / 32, nb, on[1]);
            rolled = true;
            for (int i = 1; i <= 32 && rolled; ++i) {
                const gp_Pnt2d was[2] = {on[0], on[1]};
                if (i > 2) for (int k = 0; k < 2; ++k) on[k] = ahead[k]; // on as far again
                rolled = roll(d1 * i / 32);
                for (int k = 0; k < 2; ++k) ahead[k].SetXY(on[k].XY() * 2 - was[k].XY());
            }
        }
        if (!rolled) return out; // no circle of this size touches both
        leg1 = E.Distance(a); leg2 = E.Distance(b);
        way = na.Crossed(nb); // the ball touches both walls in the plane through its centre
        if (way.Magnitude() < 1e-4) way = T - na * na.Dot(T); // right across from each other: that says nothing, the edge does
        if (way.Magnitude() < 1e-9) return out;
        way.Normalize();
        out.centre = a.Translated(na * (isRidge ? -d1 : d1));
        out.ball = true;
        out.on = {on[0], on[1]};
    }
    if (sheet) { // a surface has no inside: the normals are turned away from the angle the faces make, where the round sits
        if (na.Dot(gp_Vec(a, b)) > 0) na.Reverse();
        if (nb.Dot(gp_Vec(b, a)) > 0) nb.Reverse();
    }
    auto towardEdge = [&](const gp_Vec& n, const gp_Pnt& from) {
        gp_Vec t = way.Crossed(n);
        if (t.Magnitude() < 1e-12) return t;
        t.Normalize();
        if (gp_Vec(from, E).Dot(t) < 0) t.Reverse();
        return t;
    };
    const gp_Pnt c = hbMeet(a, towardEdge(na, a), b, towardEdge(nb, b), E);
    cut = sheet || isRidge; // a ridge: the blend takes material away; a hollow: it adds
    if (!out.ball && (na + nb).Magnitude() < 1e-9) return out; // walls facing each other: no corner between them
    out.pieces = {out.ball ? hbBallSection(f, scale, a, b, out.centre, way, E) : hbProfile(f, scale, a, c, b)};
    if (out.pieces[0].IsNull()) return out;
    out.middle = gp_Pnt((a.XYZ() + b.XYZ() + c.XYZ()) / 3);
    out.ok = true;
    return out;
}
// Whether a blend is too large for a wall it touches at m, from the edge at E: > 0 is the part of its size that fits.
// In a hollow, a contact past the wall's far edge has nothing to sit on, unless the next face runs on smoothly there. On
// a ridge, only a face standing in the way counts (a floor at the wall's foot, which it would dig into); past an edge
// into air it's fine.
// other: a ridge's contact on its other wall. there: where m is on the face's surface, if known: the kernel samples all of it to find that.
double hbBeyond(const TopoDS_Face& F, const TopTools_IndexedDataMapOfShapeListOfShape& e2f, const TopoDS_Edge& edge, const gp_Pnt& E, const gp_Pnt& m, bool ridge, const gp_Pnt* other = nullptr, const std::optional<gp_Pnt2d>& there = {}) {
    if (E.Distance(m) <= kHbSame || (there ? BRepClass_FaceClassifier(F, *there, kHbSame) : BRepClass_FaceClassifier(F, m, kHbSame)).State() != TopAbs_OUT) return 0;
    double fits = 0;
    const TopoDS_Edge way = BRepBuilderAPI_MakeEdge(E, m).Edge(); // from the edge out to the contact
    Bnd_Box along;
    BRepBndLib::Add(way, along);
    for (TopExp_Explorer x(F, TopAbs_EDGE); x.More(); x.Next()) {
        const TopoDS_Edge e = TopoDS::Edge(x.Current());
        if (e.IsSame(edge) || BRep_Tool::Degenerated(e) || !e2f.Contains(e)) continue;
        Bnd_Box round; // its tolerance included: clear of it, they don't touch
        BRepBndLib::Add(e, round);
        if (round.IsOut(along)) continue;
        BRepExtrema_DistShapeShape d(way, e);
        if (!d.IsDone() || d.Value() > BRep_Tool::Tolerance(e)) continue;
        TopoDS_Face G;
        for (TopTools_ListOfShape::Iterator it(e2f.FindFromKey(e)); it.More(); it.Next()) if (!it.Value().IsSame(F)) G = TopoDS::Face(it.Value());
        if (G.IsNull()) continue;
        const gp_Pnt p = d.PointOnShape2(1);
        if (smoothAt(F, G, p) || (ridge && gp_Vec(p, m).Dot(faceNormalAt(G, p)) >= 0)) continue;
        if (gp_Pnt q; ridge && other) if (const gp_Vec n = faceNormalAt(G, *other, &q); gp_Vec(q, *other).Dot(n) > kHbSame) continue; // it comes out of that face on the way there, and ends on it
        const double part = E.Distance(p) / E.Distance(m);
        if (fits <= 0 || part < fits) fits = part;
    }
    return fits;
}
// A variable fillet's sizes and where they are, 0 to 1 along its chain: radius, the points, radius2.
static std::vector<std::pair<double, double>> hbSizes(const Feature& f) {
    std::vector<std::pair<double, double>> law{{0.0, f.radius}, {1.0, f.radius2}};
    for (const Feature::BlendPoint& q : f.varPoints) if (q.t > 0 && q.t < 100) law.push_back({q.t / 100, q.r});
    std::stable_sort(law.begin(), law.end(), [](const auto& a, const auto& b) { return a.first < b.first; });
    law.erase(std::unique(law.begin(), law.end(), [](const auto& a, const auto& b) { return a.first == b.first; }), law.end());
    return law;
}
// The size at u along the chain. piece: the stretch between two of its points whose law is meant, which then goes on past
// both (a blend face runs on past its ends, and a kink there couldn't be followed).
double hbLawAt(const std::vector<std::pair<double, double>>& law, bool straight, double u, int piece) {
    if (piece < 0) {
        u = std::clamp(u, 0.0, 1.0);
        for (piece = 0; piece + 2 < (int)law.size() && u > law[piece + 1].first;) ++piece;
    }
    const auto &a = law[piece], &b = law[piece + 1];
    double k = (u - a.first) / (b.first - a.first);
    if (!straight) k = k * k * (3 - 2 * k);
    return a.second + (b.second - a.second) * k;
}
double hbLaw(const Feature& f, double u, double first, int piece = -1) {
    return f.kind != Kind::Fillet || f.blendType != 1 ? first : hbLawAt(hbSizes(f), f.straightTransition, u, piece);
}
// The loose ends of a sheet's blends that narrow to the edge's own end instead of stopping square (Feature::narrowEnds): where
// each is, and how far back it starts at least. Found by building the blend at its full size first.
struct HbNarrow { std::vector<std::pair<gp_Pnt, double>> ends; };
// Which part of its chain's length an edge is, for a size that varies along the chain or a blend on part of it.
struct HbShare {
    Handle(Geom_Curve) c;
    double o0 = 0, o1 = 1, length = 0; // the edge
    double from = 0, to = 1;           // where the chain is at o0 and o1
    int piece = -1;                    // the stretch of the law it's on, once cut where the law changes
    std::vector<std::pair<double, double>> law; // the chain's own sizes, where it narrows to an end; else the feature's
    static double lengthOf(const Handle(Geom_Curve)& c, double a, double b) { // by Gauss, on past the ends too
        static const double x[4] = {0.1834346424956498, 0.5255324099163290, 0.7966664774136267, 0.9602898564975363}, w[4] = {0.3626837833783620, 0.3137066458778873, 0.2223810344533745, 0.1012285362903763};
        double sum = 0;
        const int parts = c->IsKind(STANDARD_TYPE(Geom_Line)) || c->IsKind(STANDARD_TYPE(Geom_Circle)) ? 1 : 16;
        for (int i = 0; i < parts; ++i) for (int k = 0; k < 4; ++k) for (int way : {1, -1}) {
            gp_Pnt p; gp_Vec d;
            c->D1(a + (b - a) * (i + 0.5 + way * x[k] / 2) / parts, p, d);
            sum += w[k] * d.Magnitude();
        }
        return sum * (b - a) / (2 * parts);
    }
    double at(double u) const { return c.IsNull() || !(length > 0) ? 0 : from + (to - from) * lengthOf(c, o0, u) / length; }
};
} // namespace

} // namespace
// Whether two shapes touch or overlap (their closest distance is within the modeling tolerance).
bool touches(const TopoDS_Shape& a, const TopoDS_Shape& b) {
    Bnd_Box ba, bb;
    BRepBndLib::Add(a, ba);
    BRepBndLib::Add(b, bb);
    return !ba.IsOut(bb); // boxes overlap: treated as touching (an exact distance between curved solids can take minutes)
}
namespace {
// One edge of a chain to blend: its faces on the chain's two sides, and its sections in the edge's own parameter. rev: the
// chain runs along it backwards.
struct HbLink {
    bool over = false;     // it takes a whole face, Fb, and lies on Fa and on[1]
    TopoDS_Edge edge;
    TopoDS_Face Fa, Fb;
    bool rev = false, straight = false;
    std::string name;
    std::function<HbSection(const gp_Pnt&, const gp_Vec&, double, double, bool&)> sectionAt;
    int heldOn = -1;       // the side whose contact is a wall's far edge here: that edge, and the wall
    TopoDS_Edge brink;
    TopoDS_Face brinkOf;
    // The section with its contacts on given faces, what they are here (the walls, or faces running on smoothly from them),
    // and for a held side the far edge's curve and its parameters where this piece of the chain starts and stops.
    std::function<HbSection(const gp_Pnt&, const gp_Vec&, double, bool&, const TopoDS_Face&, const TopoDS_Face&)> rollOn;
    std::function<HbSection(const gp_Pnt& E, const gp_Vec& T, double u)> closing; // where it has narrowed to nothing at E: what its sections come down to there
    TopoDS_Edge whole;     // the chain's own edge, and its two walls, before any cut
    TopoDS_Face own[2], on[2];
    TopoDS_Face past[2];   // a ridge's contact passes its wall's far edge there: the face beyond, which the blend ends on
    bool meets[2][2] = {{false, false}, {false, false}}; // side s's contact is right on that border at its edge's start, and at its end: the section ends on it there
    bool grows[2] = {false, false}; // that face stands out from the wall (a pad's plate): it goes on under the old wall, to where the blend comes out of it
    // The face side s's contact is on, as laid out: its wall, one running on smoothly from it, or the one beyond that the blend ends on.
    const TopoDS_Face& wall(int s) const { return past[s].IsNull() ? on[s] : past[s]; }
    TopoDS_Edge level[2]; // the wall's edge its contact runs level with all along, as laid out: the walk goes by this rather than measure it again
    Handle(Geom_Curve) rim;
    double ua = 0, ub = 1, wa = 0, wb = 0;
    TopoDS_Face first[2];  // the faces its section is rolled from: beside `whole`, never renewed
    bool turned = false;   // the chain's side a is this edge's second face
    HbShare share;
    std::string base;      // its name before any cut
    // Pieces of the edges before and after it whose contacts are on this one's walls: one face takes them all, along a curve
    // of its own from s0 to s1.
    std::vector<HbLink> before, after;
    Handle(Geom_Curve) spine;
    double s0 = 0, s1 = 0;
    std::vector<gp_Pnt> tip[2]; // where the ball is at an end it was run on to
    bool led = false;           // its spine is the ball's own way, its centre's, not the edge
    bool still = false;         // the ball only turns there, its centre at one place: the spine is where it touches the round wall
};
// Where an edge's curve (as it goes on past its ends) crosses the plane square to T at E: its parameter, by Newton from w.
static bool hbCross(const Handle(Geom_Curve)& c, const gp_Pnt& E, const gp_Vec& T, double& w) {
    for (int i = 0; i < 60; ++i) {
        gp_Pnt p; gp_Vec d;
        c->D1(w, p, d);
        const double slope = d.Dot(T);
        if (std::abs(slope) < 1e-9 * std::max(d.Magnitude(), 1e-300)) return false;
        const double step = gp_Vec(E, p).Dot(T) / slope;
        w -= step;
        if (std::abs(step) * d.Magnitude() <= 1e-14) return true;
    }
    return std::abs(gp_Vec(E, c->Value(w)).Dot(T)) <= 1e-10;
}
// Part of a section's curve. A Bezier curve stays one, with 1 for its end weights as the loft needs: scaling its weights by
// powers of one number only changes its pace.
static Handle(Geom_Curve) hbPart(const Handle(Geom_Curve)& c, double a, double b) {
    if (!c->IsKind(STANDARD_TYPE(Geom_BezierCurve))) return new Geom_TrimmedCurve(c, a, b);
    const Handle(Geom_BezierCurve) part = Handle(Geom_BezierCurve)::DownCast(c->Copy());
    part->Segment(a, b);
    const int n = part->NbPoles();
    std::vector<gp_Pnt> poles;
    std::vector<double> weights;
    const double w0 = part->Weight(1), step = std::pow(w0 / part->Weight(n), 1.0 / (n - 1));
    for (int i = 0; i < n; ++i) { poles.push_back(part->Pole(i + 1)); weights.push_back(i == 0 || i == n - 1 ? 1 : part->Weight(i + 1) / w0 * std::pow(step, i)); }
    return hbBezier(poles, weights);
}
// Where f changes sign between a and b, given what it is there, to within that much of it (or what the numbers can tell apart). The
// next place is where the last three say it is when they agree on that, else the middle, so it stays between the two and never takes
// long (Chandrupatla's method). Only f's sign decides; how large it is just says where to look.
template <class F> static double hbRoot(double a, double fa, double b, double fb, double within, F f) {
    double c = b, fc = fb, t = 0.5;
    for (;;) {
        const double x = a + t * (b - a), fx = f(x);
        if ((fx > 0) == (fa > 0)) { c = a; fc = fa; } else { c = b; fc = fb; b = a; fb = fa; }
        a = x; fa = fx;
        const double best = std::abs(fa) < std::abs(fb) ? a : b, least = std::max(within, 4 * std::numeric_limits<double>::epsilon() * std::abs(best)) / std::abs(b - a);
        if (fa == 0 || !(least < 0.5)) return best;
        const double xi = (a - b) / (c - b), phi = (fa - fb) / (fc - fb);
        t = phi * phi < xi && (1 - phi) * (1 - phi) < 1 - xi ? fa / (fb - fa) * fc / (fb - fc) + (c - a) / (b - a) * fa / (fc - fa) * fb / (fc - fb) : 0.5;
        t = std::clamp(t, least, 1 - least);
    }
}

// Every place a circle or a polynomial curve (Bezier, or B-spline) crosses a plane between f and l, none missed however close together two are. How far off
// the plane it is, times its weight, is itself such a curve in numbers, and that never changes sign more often than its poles do: a
// stretch whose poles are all on one side holds no crossing, one where they change side once holds just one, and any other is halved.
// An end that lies on the plane counts; a curve lying in the plane, or only touching it on the way, doesn't cross it. False for a closed
// B-spline that wraps, whose poles go round.
static bool hbPlaneCrossings(const GeomAdaptor_Curve& kind, double f, double l, const gp_Pnt& O, const gp_Dir& N, std::vector<double>& out) {
    if (kind.GetType() == GeomAbs_Circle) { // how far off the plane it is: d + a cos w + b sin w
        const gp_Circ c = kind.Circle();
        const double d = gp_Vec(O, c.Location()).Dot(gp_Vec(N)), a = c.Radius() * c.XAxis().Direction().Dot(N), b = c.Radius() * c.YAxis().Direction().Dot(N), most = std::hypot(a, b);
        if (std::abs(d) >= most) return true;
        for (const int way : {-1, 1}) {
            double w = ElCLib::InPeriod(std::atan2(b, a) + way * std::acos(-d / most), f, f + 2 * M_PI);
            if ((f + 2 * M_PI - w) * c.Radius() <= kHbSolved) w = f; // a rounding error before it
            if (w <= l) out.push_back(w); else if ((w - l) * c.Radius() <= kHbSolved) out.push_back(l);
        }
        std::sort(out.begin(), out.end());
        return true;
    }
    std::vector<double> pole, knot;
    int deg;
    auto off = [&](const gp_Pnt& q, double weight) { pole.push_back(gp_Vec(O, q).Dot(gp_Vec(N)) * weight); };
    if (kind.GetType() == GeomAbs_BSplineCurve) {
        const Handle(Geom_BSplineCurve) b = kind.BSpline();
        if (b->IsPeriodic()) return false;
        deg = b->Degree();
        if (f < b->FirstParameter() || l > b->LastParameter()) return false; // run on past its end
        for (int i = 1; i <= b->NbPoles(); ++i) off(b->Pole(i), b->Weight(i));
        if (const auto [low, high] = std::minmax_element(pole.begin(), pole.end()); *low > kHbSolved || *high < -kHbSolved) return true; // all of it on one side
        for (int i = 1; i <= b->NbKnots(); ++i) knot.insert(knot.end(), b->Multiplicity(i), b->Knot(i));
    } else if (kind.GetType() == GeomAbs_BezierCurve) {
        const Handle(Geom_BezierCurve) b = kind.Bezier();
        deg = b->Degree();
        for (int i = 1; i <= b->NbPoles(); ++i) off(b->Pole(i), b->Weight(i));
        knot.assign(deg + 1, 0.0);
        knot.insert(knot.end(), deg + 1, 1.0);
        if (f < 0 || l > 1) return false;
    } else return false;
    auto within = [](const std::vector<double>& h, double much) { return std::all_of(h.begin(), h.end(), [&](double x) { return std::abs(x) <= much; }); };
    auto up = [](double x) { return x > 0; }; // as hbRoot takes it: an end right on the plane is on the lower side, from both stretches meeting there
    auto split = [](const std::vector<double>& h, double t, std::vector<double>* left, std::vector<double>* right) { // de Casteljau: the value there, and the poles either side of it
        std::vector<double> x = h;
        const size_t n = x.size();
        if (left) { left->assign(n, 0); (*left)[0] = x[0]; }
        if (right) { right->assign(n, 0); (*right)[n - 1] = x[n - 1]; }
        for (size_t r = 1; r < n; ++r) {
            for (size_t i = 0; i + r < n; ++i) x[i] = (1 - t) * x[i] + t * x[i + 1];
            if (left) (*left)[r] = x[0];
            if (right) (*right)[n - 1 - r] = x[n - 1 - r];
        }
        return x[0];
    };
    auto look = [&](auto&& self, const std::vector<double>& h, double a, double b) -> void {
        int changes = 0;
        for (size_t i = 1; i < h.size(); ++i) changes += up(h[i]) != up(h[i - 1]);
        if (changes == 0) return;
        if (changes == 1) { out.push_back(hbRoot(a, h.front(), b, h.back(), 0, [&](double w) { return split(h, (w - a) / (b - a), nullptr, nullptr); })); return; }
        const double m = (a + b) / 2;
        if (within(h, 1e-15) || !(m > a && m < b)) return; // it touches the plane
        std::vector<double> left, right;
        split(h, 0.5, &left, &right);
        self(self, left, a, m);
        self(self, right, m, b);
    };
    double joint = 0;
    bool first = true, clear = false; // first: nothing is known of its start from the stretch before; clear: one before it was clear of the plane
    for (int i = deg; i < (int)pole.size(); ++i) {
        const double a = std::max(f, knot[i]), b = std::min(l, knot[i + 1]);
        if (!(b > a)) continue;
        const auto [low, high] = std::minmax_element(pole.begin() + (i - deg), pole.begin() + (i + 1));
        if (*low > kHbSolved || *high < -kHbSolved) { first = true; clear = true; continue; } // the curve's own poles there say it's clear of the plane, to both its ends
        std::vector<double> h(deg + 1);
        for (int k = 0; k <= deg; ++k) { // its poles over this stretch alone: the curve's blossom at a, taken deg - k times, and b, k times
            std::vector<double> x(pole.begin() + (i - deg), pole.begin() + (i + 1));
            for (int r = 1; r <= deg; ++r) {
                const double at = r <= deg - k ? a : b;
                for (int j = deg; j >= r; --j) { const double u0 = knot[i - deg + j], u1 = knot[i + 1 + j - r], t = (at - u0) / (u1 - u0); x[j] = (1 - t) * x[j - 1] + t * x[j]; }
            }
            h[k] = x[deg];
        }
        const bool in = within(h, kHbSolved);
        if (first && !clear && !in && std::abs(h.front()) <= kHbSolved) out.push_back(f);
        if (!first) h.front() = joint; // the same number from both sides, or a crossing right there could fall between them
        joint = h.back();
        first = false;
        if (!in) look(look, h, a, b);
        if (b == l && !in && std::abs(h.back()) <= kHbSolved) out.push_back(l);
    }
    return true;
}

// Where a curve crosses a surface between f and l: the surface's two parameters, and the curve's. The kernel can miss one (a drawn
// seam against an uneven round), so wherever the curve goes from one side of the surface to the other it's looked for too, at 64
// places along it. A point within the modelling resolution of the surface is on neither side. own, place: the surface as its face keeps
// it, by which its grid of places is found again.
struct HbPierce { double a, b, w; };
static std::vector<HbPierce> hbPierce(const Handle(Geom_Curve)& c, double f, double l, const Handle(Geom_Surface)& S, const Handle(Geom_Surface)& own, const TopLoc_Location& place) {
    std::vector<HbPierce> out;
    const GeomAdaptor_Curve kind(c);
    const GeomAdaptor_Surface on(S);
    const bool plane = on.GetType() == GeomAbs_Plane;
    double a = 0, b = 0;
    if (std::vector<double> all; plane && hbPlaneCrossings(kind, f, l, on.Plane().Location(), on.Plane().Axis().Direction(), all)) {
        for (double w : all) {
            const gp_Pnt p = c->Value(w);
            bool have = false;
            for (const HbPierce& x : out) have |= c->Value(x.w).Distance(p) <= kHbSame;
            if (have) continue;
            ElSLib::Parameters(on.Plane(), p, a, b);
            out.push_back({a, b, w});
        }
        return out;
    }
    GeomAPI_IntCS xi(c, S);
    for (int i = 1; xi.IsDone() && i <= xi.NbPoints(); ++i) { HbPierce x; xi.Parameters(i, x.a, x.b, x.w); out.push_back(x); }
    if (kind.GetType() == GeomAbs_Line && (plane || on.GetType() == GeomAbs_Cylinder || on.GetType() == GeomAbs_Cone || on.GetType() == GeomAbs_Sphere)) return out; // solved outright
    double u0, u1, v0, v1;
    S->Bounds(u0, u1, v0, v1);
    std::optional<GeomAPI_ProjectPointOnSurf> pr; // kept: making it samples the whole surface
    std::optional<LastFeet> alone;
    if (!LastFeet::current()) alone.emplace(false);
    const LastFeet::Grid* const grid = on.GetType() < GeomAbs_BezierSurface ? nullptr : gridOn(LastFeet::current(), own, place, S);
    auto sideAt = [&](double w) { // how far off it, and on which side
        const gp_Pnt m = c->Value(w);
        if (plane) { ElSLib::Parameters(on.Plane(), m, a, b); return gp_Vec(on.Plane().Location(), m).Dot(gp_Vec(on.Plane().XAxis().Direction()).Crossed(gp_Vec(on.Plane().YAxis().Direction()))); }
        if (!hbByFormula(on, m, a, b)) {
            if (grid) { if (!footOnGrid(*grid, S, m, a, b)) return 0.0; }
            else {
                if (pr) pr->Perform(m); else pr.emplace(m, S);
                if (pr->NbPoints() == 0) return 0.0;
                pr->LowerDistanceParameters(a, b);
            }
        } else { a = ElCLib::InPeriod(a, u0, u0 + 2 * kHbPi); if (on.GetType() == GeomAbs_Torus) b = ElCLib::InPeriod(b, v0, v0 + 2 * kHbPi); }
        if (a < u0 - Precision::PConfusion() || a > u1 + Precision::PConfusion() || b < v0 - Precision::PConfusion() || b > v1 + Precision::PConfusion()) return 0.0; // past its limits
        gp_Pnt q; gp_Vec du, dv;
        S->D1(a, b, q, du, dv);
        const gp_Vec n = du.Crossed(dv);
        return n.Magnitude() > 0 ? gp_Vec(q, m).Dot(n) / n.Magnitude() : 0.0;
    };
    double w0 = f, d0 = sideAt(f);
    if (std::abs(d0) <= kHbSame) d0 = 0;
    for (int i = 1; i <= 64; ++i) {
        const double w1 = f + (l - f) * i / 64, d1 = sideAt(w1);
        if (std::abs(d1) <= kHbSame) continue;
        if (d0 * d1 < 0) {
            const double lo = hbRoot(w0, d0, w1, d1, 0, sideAt);
            sideAt(lo);
            const gp_Pnt p = c->Value(lo);
            bool have = p.Distance(S->Value(a, b)) > kHbSolved; // it only went round the surface's own border
            for (const HbPierce& x : out) have |= c->Value(x.w).Distance(p) <= kHbSame;
            if (!have) out.push_back({a, b, lo});
        }
        w0 = w1;
        d0 = d1;
    }
    return out;
}
static std::vector<HbPierce> hbPierce(const Handle(Geom_Curve)& c, double f, double l, const Handle(Geom_Surface)& S) { return hbPierce(c, f, l, S, S, TopLoc_Location()); }
static std::vector<HbPierce> hbPierce(const Handle(Geom_Curve)& c, double f, double l, const TopoDS_Face& face) {
    TopLoc_Location at;
    const Handle(Geom_Surface) own = BRep_Tool::Surface(face, at);
    return hbPierce(c, f, l, BRep_Tool::Surface(face), own, at);
}
// Every place an edge's curve crosses that plane between w0 and w1. A closed edge, or a bent one, does so more than once.
static std::vector<double> hbCrossings(const Handle(Geom_Curve)& c, double w0, double w1, const gp_Pnt& E, const gp_Vec& T) {
    std::vector<double> out;
    const double d0 = gp_Vec(E, c->Value(w0)).Dot(T), d1 = gp_Vec(E, c->Value(w1)).Dot(T);
    if (GeomAdaptor_Curve(c).GetType() == GeomAbs_Line) {
        if (d0 * d1 <= 0 && d0 != d1) out.push_back(w0 + (w1 - w0) * d0 / (d0 - d1));
        return out;
    }
    for (const HbPierce& x : hbPierce(c, w0, w1, new Geom_Plane(E, gp_Dir(T)))) {
        double w = x.w;
        if (!hbCross(c, E, T, w)) continue;
        if (c->IsPeriodic()) w = ElCLib::InPeriod(w, w0, w0 + c->Period());
        if (w >= w0 && w <= w1) out.push_back(w);
    }
    return out;
}
// A hollow's section where the round would touch its wall past the wall's far edge: the ball holds on to that edge instead,
// touching it at w, and still touches the other face F (from b; in: the direction into it from the edge).
static bool hbHold(const Feature& f, double scale, const gp_Pnt& E, const gp_Vec& T, const Handle(Geom_Curve)& rim, double& w, const TopoDS_Face& F, const gp_Pnt& b, const gp_Vec& in, double r, bool pFirst, HbSection& s) {
    HbTouch B(F, b, r);
    HbSettled settled;
    for (int i = 0;; ++i) {
        if (i == 60 || !B.place()) return false;
        gp_Pnt p; gp_Vec d, dd;
        rim->D2(w, p, d, dd);
        const double sw = d.Magnitude(); // metres to one of w
        if (sw < 1e-300) return false;
        d /= sw; dd /= sw * sw;
        const gp_Vec to(p, B.c);
        double m[3][3] = {{B.cu.Dot(T), B.cv.Dot(T), 0}, {to.Dot(B.cu) / r, to.Dot(B.cv) / r, -to.Dot(d) / r}, {B.cu.Dot(d), B.cv.Dot(d), to.Dot(dd) - 1}};
        double x[3] = {gp_Vec(B.c, E).Dot(T), (r * r - to.SquareMagnitude()) / (2 * r), -to.Dot(d)};
        const double off = std::max({std::abs(x[0]), std::abs(x[1]), std::abs(x[2])});
        hbSolve(m, x);
        const double step = std::max(B.way(x[0], x[1]), std::abs(x[2])), part = step > r ? r / step : 1;
        if (!settled(step)) { B.go(x[0] * part, x[1] * part); w += x[2] * part / sw; continue; }
        if (off > kHbSolved || gp_Vec(E, B.at).Dot(in) <= 0) return false;
        const gp_Vec way = to.Crossed(gp_Vec(B.at, B.c));
        if (way.Magnitude() < 1e-300) return false;
        const Handle(Geom_Curve) c = hbBallSection(f, scale, pFirst ? p : B.at, pFirst ? B.at : p, B.c, way, E);
        if (c.IsNull()) return false;
        gp_Pnt end; gp_Vec along;
        c->D1(pFirst ? 0 : 1, end, along);
        if ((pFirst ? along : along.Reversed()).Dot(gp_Vec(p, E)) <= 0) return false; // it would bulge out over the edge
        s.pieces = {c};
        s.centre = B.c;
        s.on.reset();
        return true;
    }
}
// The parameter near u where a curve is square to the way to C: where the plane that leads the ball holds C.
static bool hbSquareTo(const Handle(Geom_Curve)& curve, const gp_Pnt& C, double& u) {
    HbSettled settled;
    for (int i = 0; i < 60; ++i) {
        gp_Pnt E; gp_Vec d1, d2;
        curve->D2(u, E, d1, d2);
        const gp_Vec to(E, C);
        const double slope = to.Dot(d2) - d1.SquareMagnitude();
        if (std::abs(slope) <= 1e-12 * d1.SquareMagnitude()) return std::abs(to.Dot(d1)) <= kHbSolved * d1.Magnitude(); // C on a circle's axis: every place is square to it
        const double step = to.Dot(d1) / slope;
        u -= step;
        if (settled(std::abs(step) * d1.Magnitude())) return true;
    }
    return false;
}
// The same for a joint, from the edge's own end u. A ball almost as large as the bend it goes round has its centre almost on the
// bend's axis: every place is square to it then, as far as can be told, and the search went 1.3 um off. If the end is one, it's that.
static bool hbJointOn(const Handle(Geom_Curve)& curve, const gp_Pnt& C, double& u) {
    gp_Pnt E; gp_Vec d;
    curve->D1(u, E, d);
    const bool there = std::abs(gp_Vec(E, C).Dot(d)) <= kHbSolved * d.Magnitude();
    double w = u;
    if (hbSquareTo(curve, C, w) && (!there || curve->Value(w).Distance(E) <= kHbSame)) { u = w; return true; }
    return there;
}
// How far an edge's end may be from the point it stands for: its own tolerance or its vertices'.
static double hbReach(const TopoDS_Edge& e) {
    double t = std::max(BRep_Tool::Tolerance(e), kHbSame);
    for (TopExp_Explorer x(e, TopAbs_VERTEX); x.More(); x.Next()) t = std::max(t, BRep_Tool::Tolerance(TopoDS::Vertex(x.Current())));
    return t;
}
// How far a point on a face may be from its surface: as far as its own borders are.
static double hbReach(const TopoDS_Face& F) {
    double t = kHbSame;
    for (TopExp_Explorer x(F, TopAbs_EDGE); x.More(); x.Next()) t = std::max(t, hbReach(TopoDS::Edge(x.Current())));
    return t;
}
// Edges cut at parameters (in order), in every face holding them; each one's pieces come back in its own direction.
static bool hbSplitEdges(TopoDS_Shape& shape, std::vector<FaceRec>& faces, const std::vector<std::pair<TopoDS_Edge, std::vector<double>>>& at, std::vector<std::vector<TopoDS_Edge>>& pieces) {
    TopTools_IndexedDataMapOfShapeListOfShape e2f;
    TopExp::MapShapesAndAncestors(shape, TopAbs_EDGE, TopAbs_FACE, e2f);
    BRep_Builder B;
    BRepTools_ReShape swap;
    for (const auto& [edge, params] : at) {
        const TopoDS_Edge e = TopoDS::Edge(edge.Oriented(TopAbs_FORWARD));
        if (!e2f.Contains(e)) return false;
        TopoDS_Vertex v0, last;
        TopExp::Vertices(e, v0, last);
        double w0, l;
        const Handle(Geom_Curve) c = BRep_Tool::Curve(e, w0, l);
        std::vector<TopoDS_Edge> own;
        TopoDS_Wire wire;
        B.MakeWire(wire);
        for (size_t i = 0; i <= params.size(); ++i) {
            const double w1 = i < params.size() ? params[i] : l;
            if (!(w1 > w0)) return false;
            TopoDS_Vertex v1 = last;
            if (i < params.size()) B.MakeVertex(v1, c->Value(w1), kHbSame);
            TopoDS_Edge p;
            B.MakeEdge(p, c, BRep_Tool::Tolerance(e));
            B.Add(p, v0.Oriented(TopAbs_FORWARD));
            B.Add(p, v1.Oriented(TopAbs_REVERSED));
            for (TopTools_ListOfShape::Iterator it(e2f.FindFromKey(e)); it.More(); it.Next()) {
                const TopoDS_Face F = TopoDS::Face(it.Value());
                double a, b;
                const Handle(Geom2d_Curve) pc = BRep_Tool::CurveOnSurface(e, F, a, b);
                if (pc.IsNull() || BRep_Tool::IsClosed(e, F)) return false;
                B.UpdateEdge(p, pc, F, BRep_Tool::Tolerance(e));
            }
            B.Range(p, w0, w1);
            B.SameParameter(p, BRep_Tool::SameParameter(e));
            B.Add(wire, p);
            own.push_back(p);
            w0 = w1;
            v0 = v1;
        }
        swap.Replace(e, wire);
        pieces.push_back(own);
    }
    const TopoDS_Shape out = swap.Apply(shape);
    std::vector<TopoDS_Shape> before, after; // the faces keep their order
    for (TopExp_Explorer x(shape, TopAbs_FACE); x.More(); x.Next()) before.push_back(x.Current());
    for (TopExp_Explorer x(out, TopAbs_FACE); x.More(); x.Next()) after.push_back(x.Current());
    if (before.size() != after.size()) return false;
    for (FaceRec& r : faces) for (size_t i = 0; i < before.size(); ++i) if (before[i].IsSame(r.face)) { r.face = TopoDS::Face(after[i]); break; }
    shape = out;
    return true;
}
// The smoothest curve (degree 3) through values given at increasing parameters: its knots, and its poles in `at`'s place.
struct HbThrough { int degree = 1; std::vector<double> knots; std::vector<int> mults; };
static bool hbThrough(const std::vector<double>& t, std::vector<double>& at, int dim, HbThrough& out) {
    const int n = (int)t.size(), p = out.degree = std::min(3, n - 1);
    if (n < 2) return false;
    out.knots = {t.front()}; out.mults = {p + 1};
    if (p == 3) for (int i = 2; i < n - 2; ++i) { out.knots.push_back(t[i]); out.mults.push_back(1); }
    out.knots.push_back(t.back()); out.mults.push_back(p + 1);
    TColStd_Array1OfReal flat(1, n + p + 1), when(1, n);
    int k = 0;
    for (size_t i = 0; i < out.knots.size(); ++i) for (int m = 0; m < out.mults[i]; ++m) flat.SetValue(++k, out.knots[i]);
    TColStd_Array1OfInteger order(1, n);
    order.Init(0);
    for (int i = 0; i < n; ++i) when.SetValue(i + 1, t[i]);
    int failed = 0;
    BSplCLib::Interpolate(p, flat, when, order, dim, at[0], failed);
    return failed == 0;
}
static Handle(Geom_Curve) hbSpline(const std::vector<double>& t, std::vector<double> at) {
    HbThrough h;
    if (!hbThrough(t, at, 3, h)) return {};
    TColgp_Array1OfPnt poles(1, (int)t.size());
    for (int i = 0; i < (int)t.size(); ++i) poles.SetValue(i + 1, gp_Pnt(at[3 * i], at[3 * i + 1], at[3 * i + 2]));
    TColStd_Array1OfReal knots(1, (int)h.knots.size());
    TColStd_Array1OfInteger mults(1, (int)h.knots.size());
    for (int i = 0; i < (int)h.knots.size(); ++i) { knots.SetValue(i + 1, h.knots[i]); mults.SetValue(i + 1, h.mults[i]); }
    return new Geom_BSplineCurve(poles, knots, mults, h.degree);
}
// The curve that leads the ball along an edge the kernel left as a chain of short straight lines: a smooth one through the
// same points, at the same parameters (from a to b). Which curve leads doesn't change the ball's way, but at each bend a
// bent one makes it jump. Null when the edge's own has no bends, or one that is a real corner.
static Handle(Geom_Curve) hbUnbent(const TopoDS_Edge& e, double& a, double& b) {
    Handle(Geom_Curve) c = BRep_Tool::Curve(e, a, b);
    if (const auto cut = Handle(Geom_TrimmedCurve)::DownCast(c); !cut.IsNull()) c = cut->BasisCurve();
    const Handle(Geom_BSplineCurve) s = Handle(Geom_BSplineCurve)::DownCast(c);
    if (s.IsNull() || s->IsPeriodic()) return {};
    std::vector<double> t{a};
    auto upTo = [&](double u) { // and what a curved piece does in between
        const double from = t.back();
        for (int k = 1; k <= s->Degree(); ++k) t.push_back(k == s->Degree() ? u : from + (u - from) * k / s->Degree());
    };
    bool bends = false;
    for (int i = s->FirstUKnotIndex() + 1; i < s->LastUKnotIndex(); ++i) {
        const double u = s->Knot(i);
        if (u <= a || u >= b) continue;
        if (s->Multiplicity(i) >= s->Degree()) {
            gp_Pnt p; gp_Vec in, out;
            s->LocalD1(u, i - 1, i, p, in);
            s->LocalD1(u, i, i + 1, p, out);
            if (!runsSmoothly(in, out)) return {};
            bends |= in.Angle(out) > 1e-9;
        }
        upTo(u);
    }
    if (!bends) return {};
    upTo(b);
    std::vector<double> at;
    for (const double u : t) { const gp_Pnt p = s->Value(u); at.insert(at.end(), {p.X(), p.Y(), p.Z()}); }
    if (s->Value(a).Distance(s->Value(b)) <= kHbSame) { // closed: the same points round again on both sides, so it runs on over its start
        const size_t n = t.size() - 1, more = std::min<size_t>(n, 32);
        std::vector<double> t2, at2;
        auto put = [&](size_t i, double by) { t2.push_back(t[i] + by); at2.insert(at2.end(), at.begin() + 3 * i, at.begin() + 3 * i + 3); };
        for (size_t i = n - more; i < n; ++i) put(i, a - b);
        for (size_t i = 0; i < n; ++i) put(i, 0);
        for (size_t i = 0; i <= more; ++i) put(i, b - a);
        return hbSpline(t2, at2);
    }
    return hbSpline(t, at);
}
static Handle(Geom2d_Curve) hbSpline2d(const std::vector<double>& t, std::vector<double> at) {
    HbThrough h;
    if (!hbThrough(t, at, 2, h)) return {};
    TColgp_Array1OfPnt2d poles(1, (int)t.size());
    for (int i = 0; i < (int)t.size(); ++i) poles.SetValue(i + 1, gp_Pnt2d(at[2 * i], at[2 * i + 1]));
    TColStd_Array1OfReal knots(1, (int)h.knots.size());
    TColStd_Array1OfInteger mults(1, (int)h.knots.size());
    for (int i = 0; i < (int)h.knots.size(); ++i) { knots.SetValue(i + 1, h.knots[i]); mults.SetValue(i + 1, h.mults[i]); }
    return new Geom2d_BSplineCurve(poles, knots, mults, h.degree);
}
// How far round a surface comes back to itself in each parameter; 0 where it doesn't. A closed spline surface is handed
// back as a periodic one, so that a curve can be followed across its seam.
static void hbTurns(const Handle(Geom_Surface)& S, double& du, double& dv) {
    double u0, u1, v0, v1;
    S->Bounds(u0, u1, v0, v1);
    du = S->IsUPeriodic() ? S->UPeriod() : S->IsUClosed() ? u1 - u0 : 0;
    dv = S->IsVPeriodic() ? S->VPeriod() : S->IsVClosed() ? v1 - v0 : 0;
}
static Handle(Geom_Surface) hbRound(const Handle(Geom_Surface)& S) {
    const Handle(Geom_BSplineSurface) b = Handle(Geom_BSplineSurface)::DownCast(S);
    if (b.IsNull() || ((!b->IsUClosed() || b->IsUPeriodic()) && (!b->IsVClosed() || b->IsVPeriodic()))) return S;
    const Handle(Geom_BSplineSurface) c = Handle(Geom_BSplineSurface)::DownCast(b->Copy());
    if (c->IsUClosed() && !c->IsUPeriodic()) c->SetUPeriodic();
    if (c->IsVClosed() && !c->IsVPeriodic()) c->SetVPeriodic();
    return c;
}
// A curve lying on a surface, in its parameters: followed point by point, on across any seam, as close as asked everywhere.
static Handle(Geom2d_Curve) hbOnSurface(const Handle(Geom_Curve)& c, double f, double l, const Handle(Geom_Surface)& on) {
    if (const Handle(Geom_Plane) plane = Handle(Geom_Plane)::DownCast(on); !plane.IsNull()) { // seen flat: the same kind of curve, at the same pace
        const gp_Ax3 at = plane->Position();
        auto flat = [&](const gp_Pnt& p) { const gp_Vec d(at.Location(), p); return gp_Pnt2d(d.Dot(gp_Vec(at.XDirection())), d.Dot(gp_Vec(at.YDirection()))); };
        auto way = [&](const gp_Dir& d) { return gp_Vec2d(d.Dot(at.XDirection()), d.Dot(at.YDirection())); };
        if (const Handle(Geom_Line) line = Handle(Geom_Line)::DownCast(c); !line.IsNull() && way(line->Lin().Direction()).Magnitude() > 1 - 1e-12) return new Geom2d_Line(flat(line->Lin().Location()), gp_Dir2d(way(line->Lin().Direction())));
        if (const Handle(Geom_Circle) circle = Handle(Geom_Circle)::DownCast(c); !circle.IsNull() && std::abs(circle->Axis().Direction().Dot(at.Direction())) > 1 - 1e-12) {
            const gp_Ax2 own = circle->Position();
            return new Geom2d_Circle(gp_Ax22d(flat(own.Location()), gp_Dir2d(way(own.XDirection())), gp_Dir2d(way(own.YDirection()))), circle->Radius());
        }
        if (const Handle(Geom_BSplineCurve) b = Handle(Geom_BSplineCurve)::DownCast(c); !b.IsNull() && !b->IsPeriodic()) {
            TColgp_Array1OfPnt2d poles(1, b->NbPoles());
            TColStd_Array1OfReal weights(1, b->NbPoles()), knots(1, b->NbKnots());
            TColStd_Array1OfInteger mults(1, b->NbKnots());
            for (int i = 1; i <= b->NbPoles(); ++i) { poles.SetValue(i, flat(b->Pole(i))); weights.SetValue(i, b->Weight(i)); }
            for (int i = 1; i <= b->NbKnots(); ++i) { knots.SetValue(i, b->Knot(i)); mults.SetValue(i, b->Multiplicity(i)); }
            return new Geom2d_BSplineCurve(poles, weights, knots, mults, b->Degree());
        }
        return GeomProjLib::Curve2d(c, f, l, on);
    }
    const Handle(Geom_Surface) S = hbRound(on);
    double du, dv;
    hbTurns(S, du, dv);
    const GeomAdaptor_Surface kind(S);
    auto foot = [&](double t, const gp_Pnt2d* near2, gp_Pnt2d& uv) {
        const gp_Pnt p = c->Value(t);
        double u = near2 ? near2->X() : 0, v = near2 ? near2->Y() : 0;
        if (!hbByFormula(kind, p, u, v) && !(near2 && footFrom(S, p, u, v))) {
            const LastFeet::Grid* const grid = LastFeet::current() ? gridOn(LastFeet::current(), S, TopLoc_Location(), S) : nullptr;
            if (grid ? !footOnGrid(*grid, S, p, u, v) : !placeOn(S, p, u, v, kHbLoose)) {
                if (grid) return false;
                GeomAPI_ProjectPointOnSurf pr(p, S);
                if (pr.NbPoints() == 0) return false;
                pr.LowerDistanceParameters(u, v);
            }
            if (S->Value(u, v).Distance(p) > kHbLoose && (!footFrom(S, p, u, v) || S->Value(u, v).Distance(p) > kHbLoose)) return false; // past its limits
        }
        // At a ball's pole or a cone's tip the angle is anything: the curve's own, from the point beside it.
        const bool tip = kind.GetType() == GeomAbs_Sphere ? kind.Sphere().Radius() * std::cos(v) <= 1e-10 : kind.GetType() == GeomAbs_Cone && kind.Cone().Apex().Distance(p) <= 1e-10;
        if (tip && near2) u = near2->X();
        else if (tip) { const double w = t + ((f + l) / 2 > t ? 1 : -1) * (l - f) / 64; const gp_Pnt q = c->Value(w); double b; if (kind.GetType() == GeomAbs_Sphere) ElSLib::Parameters(kind.Sphere(), q, u, b); else ElSLib::Parameters(kind.Cone(), q, u, b); }
        if (near2 && du > 0) u += std::round((near2->X() - u) / du) * du;
        if (near2 && dv > 0) v += std::round((near2->Y() - v) / dv) * dv;
        uv = gp_Pnt2d(u, v);
        return true;
    };
    std::vector<double> t;
    std::vector<gp_Pnt2d> at;
    for (int i = 0; i <= 8; ++i) {
        gp_Pnt2d uv;
        const double w = i == 8 ? l : f + (l - f) * i / 8;
        if (!foot(w, at.empty() ? nullptr : &at.back(), uv)) return GeomProjLib::Curve2d(c, f, l, on);
        t.push_back(w);
        at.push_back(uv);
    }
    // Even steps along a line: that line.
    const gp_Vec2d step = gp_Vec2d(at.front(), at.back()) / (l - f);
    bool even = std::abs(step.Magnitude() - 1) <= 1e-12;
    for (size_t i = 1; i + 1 < t.size() && even; ++i) even = at[i].Distance(at[0].Translated(step * (t[i] - f))) <= 1e-13 * std::max(1.0, l - f);
    if (even) {
        gp_Vec2d d = step; // along a parameter line, exactly so
        if (std::abs(d.X()) <= 1e-12) d.SetX(0);
        if (std::abs(d.Y()) <= 1e-12) d.SetY(0);
        const gp_Dir2d dir(d);
        return new Geom2d_Line(at[0].Translated(gp_Vec2d(dir) * -f), dir);
    }
    for (int round = 0;; ++round) {
        std::vector<double> flat;
        for (const gp_Pnt2d& p : at) { flat.push_back(p.X()); flat.push_back(p.Y()); }
        const Handle(Geom2d_Curve) out = hbSpline2d(t, flat);
        if (out.IsNull()) return {};
        if (round == 7) return out;
        std::vector<double> t2{t[0]};
        std::vector<gp_Pnt2d> at2{at[0]};
        for (size_t i = 1; i < t.size(); ++i) {
            const double m = (t[i - 1] + t[i]) / 2;
            const gp_Pnt2d q = out->Value(m);
            const gp_Pnt there = kind.Value(q.X(), q.Y());
            gp_Pnt2d uv; // no foot to find where the curve itself is within half of that: its foot is nearer still, so the two are within all of it
            if (there.Distance(c->Value(m)) > 0.5e-9 && foot(m, &q, uv) && S->Value(uv.X(), uv.Y()).Distance(there) > 1e-9) { t2.push_back(m); at2.push_back(uv); }
            t2.push_back(t[i]);
            at2.push_back(at[i]);
        }
        if (t2.size() == t.size()) return out;
        t = t2;
        at = at2;
    }
}
// A blend face's surface: u runs across the blend, v along it. Round a circle the surface's own first parameter is the
// angle, which runs along: the two are swapped.
struct HbBand {
    Handle(Geom_Surface) S;
    bool swap = false;
    double u0 = 0, u1 = 0, v0 = 0, v1 = 0; // the part in use
    gp_Pnt2d at(double u, double v) const { return swap ? gp_Pnt2d(v, u) : gp_Pnt2d(u, v); }
    gp_Pnt Value(double u, double v) const { return swap ? S->Value(v, u) : S->Value(u, v); }
    void D1(double u, double v, gp_Pnt& p, gp_Vec& du, gp_Vec& dv) const { if (swap) S->D1(v, u, p, dv, du); else S->D1(u, v, p, du, dv); }
    bool tight() const { return S->IsKind(STANDARD_TYPE(Geom_SurfaceOfRevolution)); } // round a corner as tight as the blend, or tighter: none of the simple surfaces
    Handle(Geom_Curve) along(double u) const { return swap ? S->VIso(u) : S->UIso(u); }
    Handle(Geom_Curve) across(double v) const { return swap ? S->UIso(v) : S->VIso(v); }
    Handle(Geom2d_Curve) alongUv(double u) const { return new Geom2d_Line(at(u, 0), swap ? gp_Dir2d(1, 0) : gp_Dir2d(0, 1)); }
    Handle(Geom2d_Curve) acrossUv(double v) const { return new Geom2d_Line(at(0, v), swap ? gp_Dir2d(0, 1) : gp_Dir2d(1, 0)); }
    void own(double a, double b, double& u, double& v) const { // from the surface's own parameters, on the turn in use
        double du, dv;
        hbTurns(S, du, dv);
        if (swap) { std::swap(a, b); std::swap(du, dv); }
        u = du > 0 ? a + std::round(((u0 + u1) / 2 - a) / du) * du : a;
        v = dv > 0 ? b + std::round(((v0 + v1) / 2 - b) / dv) * dv : b;
    }
    bool foot(const gp_Pnt& p, double& u, double& v) const {
        GeomAPI_ProjectPointOnSurf pr(p, S);
        if (pr.NbPoints() == 0) return false;
        double a, b;
        pr.LowerDistanceParameters(a, b);
        own(a, b, u, v);
        return true;
    }
};
// The band a section sweeps: straight on along T from v = 0 (axis null), or round an axis, the section being at angle v0.
// A cylinder, plane, torus or cone when it is one. ua, ub: u at the section's two ends.
static bool hbSweep(const Handle(Geom_Curve)& section, const gp_Vec& T, const gp_Ax1* axis, double v0, HbBand& band, double& ua, double& ub) {
    const double f = section->FirstParameter(), l = section->LastParameter();
    const gp_Pnt a = section->Value(f), b = section->Value(l), m = section->Value((f + l) / 2);
    const double size = a.Distance(b);
    if (size < 1e-300) return false;
    bool line = true, arc = false;
    for (int i = 1; i < 8 && line; ++i) line = gp_Lin(a, gp_Dir(gp_Vec(a, b))).Distance(section->Value(f + (l - f) * i / 8)) <= 1e-9 * size;
    gp_Circ circle;
    if (!line) {
        gce_MakeCirc mk(a, m, b);
        if (arc = mk.IsDone(); arc) { circle = mk.Value(); for (int i = 1; i < 8 && arc; ++i) arc = std::abs(circle.Location().Distance(section->Value(f + (l - f) * i / 8)) - circle.Radius()) <= 1e-9 * size; }
    }
    ua = f; ub = l; // as the section's own, unless it turns out one of the simple surfaces
    if (!axis) {
        const gp_Dir t(T);
        if (line) {
            const gp_Dir x(gp_Vec(a, b));
            band.S = new Geom_Plane(gp_Ax3(a, x.Crossed(t), x));
            ua = 0; ub = size;
        } else if (arc) {
            const gp_Ax3 frame(circle.Location(), t, gp_Dir(gp_Vec(m, circle.Location()))); // the seam on the far side
            band.S = new Geom_CylindricalSurface(frame, circle.Radius());
            double v;
            ElSLib::Parameters(gp_Cylinder(frame, circle.Radius()), a, ua, v);
            ElSLib::Parameters(gp_Cylinder(frame, circle.Radius()), b, ub, v);
        } else band.S = new Geom_SurfaceOfLinearExtrusion(section, t);
        return true;
    }
    band.swap = true;
    const gp_Vec Z(axis->Direction());
    const gp_Pnt O = axis->Location();
    gp_Vec R(O, m);
    R -= Z * R.Dot(Z);
    if (R.Magnitude() < 1e-9 * size) return false;
    R.Normalize();
    const gp_Dir X(R.Rotated(*axis, -v0));
    auto rho = [&](const gp_Pnt& p) { return gp_Vec(O, p).Dot(R); };
    auto high = [&](const gp_Pnt& p) { return gp_Vec(O, p).Dot(Z); };
    if (arc) {
        const double major = rho(circle.Location()), r = circle.Radius(), up = high(circle.Location());
        auto angle = [&](const gp_Pnt& p) { return std::atan2(high(p) - up, rho(p) - major); };
        ua = angle(a);
        auto after = [](double w, double from) { return w + std::round((from - w) / (2 * M_PI)) * 2 * M_PI; };
        ub = after(angle(b), after(angle(m), ua));
        const gp_Ax3 frame(O.Translated(Z * up), axis->Direction(), X);
        if (major > r * (1 + 1e-9)) { band.S = new Geom_ToroidalSurface(frame, major, r); return true; }
        if (std::abs(major) <= 1e-9 * r && std::abs(ua) <= M_PI / 2 + 1e-9 && std::abs(ub) <= M_PI / 2 + 1e-9) { band.S = new Geom_SphericalSurface(frame, r); return true; }
    } else if (line) {
        const double out = rho(b) - rho(a), rise = high(b) - high(a);
        if (std::abs(out) <= 1e-9 * size) { band.S = new Geom_CylindricalSurface(gp_Ax3(O, axis->Direction(), X), rho(a)); ua = high(a); ub = high(b); return true; }
        if (std::abs(rise) > 1e-9 * size && rho(a) > 0) {
            const double lean = std::atan(out / rise);
            band.S = new Geom_ConicalSurface(gp_Ax3(O.Translated(Z * high(a)), axis->Direction(), X), lean, rho(a));
            ua = 0; ub = rise / std::cos(lean);
            return true;
        }
    }
    ua = f; ub = l;
    band.S = new Geom_SurfaceOfRevolution(Handle(Geom_Curve)::DownCast(section->Rotated(*axis, -v0)), *axis);
    return true;
}
// The curve a line in a surface's parameters is on it, at the same pace, where its poles say so: any on a plane, and one along a parameter elsewhere.
static Handle(Geom_Curve) hbLifted(const Handle(Geom2d_Curve)& pc, const Handle(Geom_Surface)& S) {
    if (const Handle(Geom_Plane) plane = Handle(Geom_Plane)::DownCast(S); !plane.IsNull()) return GeomAPI::To3d(pc, plane->Pln());
    const Handle(Geom2d_Line) line = Handle(Geom2d_Line)::DownCast(pc);
    if (line.IsNull()) return {};
    const gp_Pnt2d at = line->Location();
    const gp_Dir2d way = line->Direction();
    if (way.X() == 0 && way.Y() == 1 && at.Y() == 0) return S->UIso(at.X());
    if (way.Y() == 0 && way.X() == 1 && at.X() == 0) return S->VIso(at.Y());
    return {};
}
// No less than two curves are ever apart at one parameter between f and l, from what they are made of: two splines with the same knots and weights stay as
// near as their poles, two lines as their ends, two circles as their centres and axes. 1e300 where that says nothing.
static double hbApart(Handle(Geom_Curve) a, Handle(Geom_Curve) b, double f, double l) {
    for (Handle(Geom_Curve)* c : {&a, &b}) while (const auto cut = Handle(Geom_TrimmedCurve)::DownCast(*c)) *c = cut->BasisCurve();
    if (a.IsNull() || b.IsNull() || a->DynamicType() != b->DynamicType()) return 1e300;
    if (a->IsKind(STANDARD_TYPE(Geom_Line))) return std::max(a->Value(f).Distance(b->Value(f)), a->Value(l).Distance(b->Value(l)));
    if (const auto p = Handle(Geom_Circle)::DownCast(a), q = Handle(Geom_Circle)::DownCast(b); !p.IsNull()) {
        auto arm = [](const Handle(Geom_Circle)& c, const gp_Dir& d) { return gp_Vec(d) * c->Radius(); };
        return p->Location().Distance(q->Location()) + (arm(p, p->Position().XDirection()) - arm(q, q->Position().XDirection())).Magnitude() + (arm(p, p->Position().YDirection()) - arm(q, q->Position().YDirection())).Magnitude();
    }
    auto poles = [](const auto& p, const auto& q) {
        double most = 0;
        for (int i = 1; i <= p->NbPoles(); ++i) { if (p->Weight(i) != q->Weight(i)) return 1e300; most = std::max(most, p->Pole(i).Distance(q->Pole(i))); }
        return most;
    };
    if (const auto p = Handle(Geom_BezierCurve)::DownCast(a), q = Handle(Geom_BezierCurve)::DownCast(b); !p.IsNull()) return p->NbPoles() == q->NbPoles() ? poles(p, q) : 1e300;
    const auto p = Handle(Geom_BSplineCurve)::DownCast(a), q = Handle(Geom_BSplineCurve)::DownCast(b);
    if (p.IsNull() || p->Degree() != q->Degree() || p->IsPeriodic() != q->IsPeriodic() || p->NbKnots() != q->NbKnots() || p->NbPoles() != q->NbPoles()) return 1e300;
    for (int i = 1; i <= p->NbKnots(); ++i) if (p->Knot(i) != q->Knot(i) || p->Multiplicity(i) != q->Multiplicity(i)) return 1e300;
    return poles(p, q);
}
// The highest a function gets between lo and hi, from the best place known there (at, where it is `most`): Brent's way, a parabola through the three
// best places, and the golden section where that doesn't help. To a millionth of the way between: so near a peak a function doesn't change any more.
template <class F> static double hbClimb(double lo, double at, double hi, double most, F f) {
    const double golden = (3 - std::sqrt(5.0)) / 2, fine = 1e-6 * (hi - lo);
    double x = at, w = at, v = at, fx = most, fw = most, fv = most, step = 0, before = 0;
    for (int i = 0; i < 60; ++i) {
        const double m = (lo + hi) / 2;
        if (std::max(x - lo, hi - x) <= 2 * fine) break;
        double p = 0, q = 0;
        if (std::abs(before) > fine) {
            const double r = (x - w) * (fx - fv), s = (x - v) * (fx - fw);
            p = (x - v) * s - (x - w) * r;
            q = 2 * (s - r);
            if (q > 0) p = -p; else q = -q;
        }
        if (q > 0 && std::abs(p) < std::abs(q * before / 2) && p > q * (lo - x) && p < q * (hi - x)) {
            before = step;
            step = p / q;
            if (x + step - lo < 2 * fine || hi - x - step < 2 * fine) step = x < m ? fine : -fine;
        } else { before = x < m ? hi - x : lo - x; step = golden * before; }
        const double u = x + (std::abs(step) >= fine ? step : step > 0 ? fine : -fine), fu = f(u);
        if (fu >= fx) { (u < x ? hi : lo) = x; v = w; fv = fw; w = x; fw = fx; x = u; fx = fu; continue; }
        (u < x ? lo : hi) = u;
        if (fu >= fw || w == x) { v = w; fv = fw; w = u; fw = fu; }
        else if (fu >= fv || v == x || v == w) { v = u; fv = fu; }
    }
    return fx;
}
// The most an edge's curve is off its curve on a face, both at the same parameter: as what they are made of says, where that is within one
// point. Else each is smooth between its knots, so each stretch between them is looked at a few times over, and every peak found there is climbed. Below 0: it can't be told.
static double hbGap(const TopoDS_Edge& e, const TopoDS_Face& F) {
    double f, l, pf, pl;
    const Handle(Geom_Curve) c = BRep_Tool::Curve(e, f, l);
    const Handle(Geom2d_Curve) pc = BRep_Tool::CurveOnSurface(e, F, pf, pl);
    if (c.IsNull() || pc.IsNull()) return -1;
    const Handle(Geom_Surface) on = BRep_Tool::Surface(F);
    if (const double most = hbApart(c, hbLifted(pc, on), f, l); most <= kHbSame) return most;
    const GeomAdaptor_Curve c3(c, f, l);
    const Geom2dAdaptor_Curve c2(pc, f, l);
    const GeomAdaptor_Surface S(on);
    auto off = [&](double u) { const gp_Pnt2d uv = c2.Value(u); return c3.Value(u).Distance(S.Value(uv.X(), uv.Y())); };
    std::vector<double> knots;
    auto knotsOf = [&](const auto& k) { TColStd_Array1OfReal at(1, k.NbIntervals(GeomAbs_CN) + 1); k.Intervals(at, GeomAbs_CN); knots.insert(knots.end(), at.begin(), at.end()); };
    knotsOf(c3);
    knotsOf(c2);
    std::sort(knots.begin(), knots.end());
    const int each = std::max(4, 32 / (int)knots.size());
    std::vector<double> u, d;
    for (size_t i = 0; i + 1 < knots.size(); ++i) for (int k = 0; k < each && knots[i + 1] > knots[i]; ++k) u.push_back(knots[i] + (knots[i + 1] - knots[i]) * k / each);
    u.push_back(l);
    for (const double at : u) d.push_back(off(at));
    double most = *std::max_element(d.begin(), d.end());
    for (size_t i = 0; i < u.size(); ++i) {
        if ((i > 0 && d[i - 1] > d[i]) || (i + 1 < u.size() && d[i + 1] > d[i])) continue;
        most = std::max(most, hbClimb(u[i ? i - 1 : 0], u[i], u[std::min(i + 1, u.size() - 1)], d[i], off));
    }
    return most;
}
// How far an edge's curve really is from its two faces, which may be far less than it says: a part's earlier steps can leave 5 um on edges right to 0.05 um.
static double hbOff(const TopoDS_Edge& e, const TopoDS_Face& A, const TopoDS_Face& B) {
    const double said = std::max(BRep_Tool::Tolerance(e), kHbSame);
    if (A.IsNull() || B.IsNull() || !BRep_Tool::SameParameter(e)) return said;
    const double a = hbGap(e, A), b = hbGap(e, B);
    return a < 0 || b < 0 ? said : std::min(std::max({a, b, kHbSame}), said);
}
// Edges running on smoothly from one another, blended as one strip.
struct HbChain {
    std::vector<HbLink> links;
    bool closed = false;       // it runs round into itself
    int gap = -1;              // round all the way, but the contact on this side breaks off where something stands on the rim: the other one passes clear of it
    int corner[2] = {-1, -1};  // the corner it starts and ends at, if other blends meet it there
    bool cut[2] = {false, false};   // it stops there part-way along an edge, on a flat face square to it
    bool pinch[2] = {false, false}; // its walls run on smoothly from one another there, and the blend shrinks to the edge's own end
    bool narrows[2] = {false, false}; // the same at a sheet's loose end, by a size that shrinks on the way there (HbNarrow)
    double off = 0;                 // from a wall to the ball's centre, along its normal; 0 when no ball rolls
    // Where the edge runs on but the wall on one side steps back (or, on a sheet, ends): the blend that goes on from there, which of
    // its ends is there, and the side of this one whose wall runs on under both.
    struct Onward { int chain = -1, end = 0, side = -1; } onward[2];
    bool led() const { for (const HbLink& L : links) if (L.led) return true; return false; } // where it's its full size
    const HbLink& linkAt(int e) const { const HbLink& L = e ? links.back() : links.front(); return e ? (L.after.empty() ? L : L.after.back()) : L.before.empty() ? L : L.before.front(); } // the edge right at an end
    gp_Pnt tip(int e) const {
        const HbLink& L = e ? links.back() : links.front();
        TopoDS_Vertex a, b;
        TopExp::Vertices(TopoDS::Edge(L.edge.Oriented(TopAbs_FORWARD)), a, b);
        return BRep_Tool::Pnt((e == 1) != L.rev ? b : a);
    }
    gp_Pnt tipBall(int e) const { // the ball at an end where the blend shrinks to a point: it touches both walls there
        const HbLink& L = e ? links.back() : links.front();
        if (narrows[e]) return tip(e); // no size is left there
        return tip(e).Translated((faceNormalAt(L.Fa, tip(e)) + faceNormalAt(L.Fb, tip(e))).Normalized() * off);
    }
};
// The way round a corner from a wall of the one blend there to a wall of the other: the edges that go on from it, in order, and
// the faces between them. None: the two are one wall. open: a sheet's open border is on the way.
struct HbRound { int side[2] = {0, 0}; std::vector<TopoDS_Edge> edges; std::vector<TopoDS_Face> faces; bool open = false; };
// Where blends meet at an angle. Two of them: they run into each other along the curve where they cross, and `round` is what
// lies between their walls on either side, the shorter way first. More: a ball touching every face there, each blend ending where it touches it; for
// chamfers a flat, through the points where the contacts cross on each wall. No ball fits three fillets that aren't round, or
// aren't as wide on both sides: they run into each other, along lines from those points to the one all three share.
struct HbCorner {
    TopoDS_Vertex at;
    std::vector<std::pair<int, int>> ends; // chain, and 0 for its start or 1 for its end
    std::array<HbRound, 2> round;
    double radius = 0;
    bool ridge = true, flat = false, meet = false;
    bool two() const { return ends.size() == 2 && !flat; }
    bool ball() const { return !two() && !flat && !meet; }
    std::string name;
};
using HbStopped = std::vector<std::pair<gp_Pnt, double>>; // where blends stopped square inside a wall, and how wide they are there
constexpr double kHbSquare = 1e-9; // two directions are square to each other: their cosine is no more than rounding
// A sheet's open border from the end V of a blended edge, on the wall W's side: its edges as far as they run on smoothly from
// one another, so a point put on a border changes nothing. on: which way it sets out from V.
static std::vector<TopoDS_Edge> hbBorderFrom(const TopTools_IndexedDataMapOfShapeListOfShape& e2f, const TopoDS_Vertex& V, const TopoDS_Face& W, gp_Vec& on) {
    std::vector<TopoDS_Edge> out;
    TopoDS_Vertex at = V;
    gp_Vec way;
    auto take = [&](const TopoDS_Edge& e) { // goes on from `at`, the way it came
        TopoDS_Vertex g[2];
        TopExp::Vertices(TopoDS::Edge(e.Oriented(TopAbs_FORWARD)), g[0], g[1]);
        const int from = g[0].IsSame(at) ? 0 : g[1].IsSame(at) ? 1 : -1;
        if (from < 0 || g[0].IsSame(g[1]) || BRep_Tool::Degenerated(e) || !e2f.Contains(e) || e2f.FindFromKey(e).Extent() != 1) return false;
        for (const TopoDS_Edge& o : out) if (o.IsSame(e)) return false;
        double f, l;
        const Handle(Geom_Curve) c = BRep_Tool::Curve(e, f, l);
        gp_Pnt p; gp_Vec d0, d1;
        c->D1(from ? l : f, p, d0);
        c->D1(from ? f : l, p, d1);
        if (from) { d0.Reverse(); d1.Reverse(); }
        if (d0.Magnitude() < 1e-300 || d1.Magnitude() < 1e-300 || (!out.empty() && !runsSmoothly(way, d0))) return false;
        if (out.empty()) on = d0.Normalized();
        out.push_back(e);
        way = d1;
        at = g[1 - from];
        return true;
    };
    for (TopExp_Explorer x(W, TopAbs_EDGE); x.More() && out.empty(); x.Next()) take(TopoDS::Edge(x.Current()));
    for (bool more = !out.empty(); more && !at.IsSame(V);) {
        more = false;
        for (int i = 1; i <= e2f.Extent() && !more; ++i) more = take(TopoDS::Edge(e2f.FindKey(i)));
    }
    return out;
}
// How a sheet is open at a chain's end: each wall's border from there, and which wall goes on past the edge's end where the other
// doesn't. The blend's contact on that one may go on along its border, by no more than its length. Asked once an end; all that
// depends on it reads this: how far the blend's face reaches, where its contacts stop, how far back it narrows.
// A blend over a whole face has no edge of its own to be square to: each contact ends on its own wall's border, wherever that goes.
// through: what the cut across the blend goes through besides the two contacts' ends. The edge's end, or over a face the middle of
// that one's border, so it's the same whichever wall comes first.
struct HbOpening { std::vector<TopoDS_Edge> border[2]; int longer = -1; double past = 0; gp_Pnt through; };
static HbOpening hbOpeningAt(const TopTools_IndexedDataMapOfShapeListOfShape& e2f, const HbLink& L, bool atEnd) {
    HbOpening o;
    const HbLink& M = atEnd ? (L.after.empty() ? L : L.after.back()) : (L.before.empty() ? L : L.before.front());
    TopoDS_Vertex g[2];
    TopExp::Vertices(TopoDS::Edge(M.edge.Oriented(TopAbs_FORWARD)), g[0], g[1]);
    const bool last = atEnd != M.rev;
    const TopoDS_Face walls[2] = {M.Fa, M.over ? M.on[1] : M.Fb};
    TopoDS_Vertex from[2] = {g[last], g[last]};
    o.through = BRep_Tool::Pnt(g[last]);
    if (M.over) { // the far wall's own corner, at the other end of the border of the face between
        TopTools_IndexedMapOfShape on1;
        TopExp::MapShapes(walls[1], TopAbs_VERTEX, on1);
        gp_Vec on;
        TopoDS_Vertex at = g[last];
        for (const TopoDS_Edge& e : hbBorderFrom(e2f, g[last], M.Fb, on)) {
            TopoDS_Vertex v[2];
            TopExp::Vertices(e, v[0], v[1]);
            at = v[v[0].IsSame(at)];
            if (on1.Contains(at)) break;
        }
        if (!on1.Contains(at)) return o;
        from[1] = at;
        o.through = gp_Pnt((o.through.XYZ() + BRep_Tool::Pnt(at).XYZ()) / 2);
    }
    double a, b;
    gp_Pnt p; gp_Vec T;
    BRep_Tool::Curve(M.edge, a, b)->D1(last ? b : a, p, T);
    if (T.Magnitude() < 1e-300) return o;
    T = T.Normalized() * (last ? 1 : -1); // the way out along the edge
    double length[2] = {0, 0}; // of a border that goes on past the end
    for (int s = 0; s < 2; ++s) {
        gp_Vec on;
        o.border[s] = hbBorderFrom(e2f, from[s], walls[s], on);
        if (!o.border[s].empty() && on.Dot(T) > kHbSquare) for (const TopoDS_Edge& e : o.border[s]) length[s] += GCPnts_AbscissaPoint::Length(BRepAdaptor_Curve(e));
    }
    if (o.border[0].empty() || o.border[1].empty()) return o;
    if (!M.over && (length[0] > 0) != (length[1] > 0)) o.longer = length[1] > 0;
    if (M.over || o.longer >= 0) o.past = std::max(length[0], length[1]);
    return o;
}
// Blends built as a kernel should build them: every face is made exactly and stitched to its neighbours, with no boolean.
// Each edge's blend face is lofted through its sections. Two of a chain share the section where their edges meet; at a
// corner two chains share the curve where they cross, or each ends on the ball's own circle. Their borders (the contact
// curves) lie on the walls by construction. Each is walked across the faces under it, every crossing of an edge found by an
// exact 2D intersection in the face's parameter plane. At a loose end the end curve is marched across the faces there, each
// crossing of an edge between them found by an exact curve-surface intersection. Then every touched face gets its new
// boundary (recut) and the faces wholly under a blend go. Where a contact runs along a wall's far edge (a radius equal to
// the wall's height) the wall goes and that edge gives way to the contact. Empty on success; otherwise why, with nothing
// changed. renewed: the edges that were split, and what each became. stopped: filled with the ends that stop square inside a wall.
// Where two lines on a face cross, the second between f and l: {on the first, on the second}. Within 1.7 times the distance it's
// given from an end of either, the kernel moves a crossing onto that end, finds one past it, or loses it. So there it isn't asked:
// a line within that distance of the other's end crosses at the end; any other is solved for from there, on the two curves themselves.
static std::vector<std::pair<double, double>> hbCrossings(const Handle(Geom2d_Curve)& line, const Handle(Geom2d_Curve)& edge, double f, double l, const Handle(Geom_Surface)& on) {
    const Handle(Geom2d_Curve) c[2] = {line, edge};
    const double lo[2] = {line->FirstParameter(), std::min(f, l)}, hi[2] = {line->LastParameter(), std::max(f, l)};
    if (std::none_of(lo, lo + 2, [](double x) { return Precision::IsInfinite(x); }) && std::none_of(hi, hi + 2, [](double x) { return Precision::IsInfinite(x); })) { // clear of each other by more than the kernel looks: they don't cross
        Bnd_Box2d box[2];
        for (int i = 0; i < 2; ++i) BndLib_Add2dCurve::Add(Geom2dAdaptor_Curve(c[i]), lo[i], hi[i], 2 * kHbSame, box[i]);
        if (box[0].IsOut(box[1])) return {};
    }
    auto apart = [&](const gp_Pnt2d& a, const gp_Pnt2d& b) { return on->Value(a.X(), a.Y()).Distance(on->Value(b.X(), b.Y())); };
    std::vector<std::array<double, 2>> found;
    Geom2dAPI_InterCurveCurve xi(line, new Geom2d_TrimmedCurve(edge, lo[1], hi[1]), kHbSame);
    for (int i = 1; i <= xi.NbPoints(); ++i) found.push_back({xi.Intersector().Point(i).ParamOnFirst(), xi.Intersector().Point(i).ParamOnSecond()});
    for (int k : {1, 0}) for (const double end : {lo[k], hi[k]}) {
        if (Precision::IsInfinite(end) || (k == 0 && line->IsPeriodic())) continue;
        const int o = 1 - k;
        const gp_Pnt2d E = c[k]->Value(end);
        Geom2dAPI_ProjectPointOnCurve foot(E, c[o]);
        if (foot.NbPoints() == 0 || apart(foot.NearestPoint(), E) <= kHbSame) continue;
        std::array<double, 2> x;
        x[k] = end;
        x[o] = foot.LowerDistanceParameter();
        for (int it = 0; it < 50; ++it) {
            gp_Pnt2d p, q; gp_Vec2d dp, dq;
            c[0]->D1(x[0], p, dp);
            c[1]->D1(x[1], q, dq);
            const double det = dp.Crossed(dq);
            if (std::abs(det) <= 1e-9 * dp.Magnitude() * dq.Magnitude()) break;
            const double d0 = gp_Vec2d(p, q).Crossed(dq) / det, d1 = gp_Vec2d(p, q).Crossed(dp) / det;
            x[0] += d0;
            x[1] += d1;
            if (std::abs(d0) * dp.Magnitude() + std::abs(d1) * dq.Magnitude() <= 1e-15) break;
        }
        bool known = true; // else level with the other there, or not on it: as the kernel has it
        for (int i = 0; i < 2; ++i) known &= std::isfinite(x[i]) && x[i] >= lo[i] && x[i] <= hi[i];
        if (!known || apart(c[0]->Value(x[0]), c[1]->Value(x[1])) > kHbSolved) continue;
        found.erase(std::remove_if(found.begin(), found.end(), [&](const auto& y) { return apart(c[k]->Value(y[k]), E) <= kHbSolved; }), found.end());
        bool have = false;
        for (const auto& y : found) have |= apart(c[k]->Value(y[k]), c[k]->Value(x[k])) <= kHbSolved;
        if (!have) found.push_back(x);
    }
    std::vector<std::pair<double, double>> out;
    for (const auto& x : found) out.push_back({x[0], x[1]});
    return out;
}
// Stitches blends into a body: their faces are made, the faces round them cut back to them, and the body closed again. One of these a
// network of chains that meet. run() goes through the stages in order; each reads what the ones before it made, and refuses by returning why.
class BlendStitch {
public:
    BlendStitch(TopoDS_Shape& shape, std::vector<FaceRec>& faces, const std::vector<HbChain>& chains, std::vector<HbCorner> corners, const std::string& feature,
                std::vector<std::pair<TopoDS_Edge, std::vector<TopoDS_Edge>>>* renewed, HbStopped* stopped)
        : shape(shape), faces(faces), chains(chains), corners(std::move(corners)), feature(feature), renewed(renewed), stopped(stopped) {}
    std::string run();

private:
    struct RunOn { TopoDS_Edge e; TopoDS_Face a, b; }; // a border between two faces that both grew, run on past its end: its new piece
    // One edge's blend face: sections along the edge, run on past a loose end by twice the blend's width.
    struct Patch {
        HbBand S;
        double su0 = 0, su1 = 0, sv0 = 0, sv1 = 0, ua = 0, ub = 0; // its range; u at sides a and b
        Handle(Geom_Curve) c[2];                                   // the contacts on sides a and b, over v
        double v0 = 0, v1 = 0;                                     // v at the edge's own ends
        double lo = 0, hi = 0;                                     // where the next patch (or the ball) takes over
        double on0[2], on1[2], run0[2], run1[2];                   // each contact's own: where it starts and ends, and how far its curve goes
        bool point[2] = {false, false};                            // a contact that is one point: the blend turns about it (a corner as round as the blend)
        TopoDS_Face face;
        Patch turned() const { Patch p = *this; p.S.swap = !S.swap; std::swap(p.S.u0, p.S.v0); std::swap(p.S.u1, p.S.v1); return p; } // u and v change places
    };
    struct Hit { double v = 0; TopoDS_Edge on; double w = 0; TopoDS_Face face, cap; double u = 1e300; TopoDS_Face flush; TopoDS_Vertex at; }; // where the contact leaves the walls at an end: an edge there, of `face`, and the face beyond it. With no contact left there, u and v are where the blend's border meets that face, or the plane `flush` a sheet's borders lie in
    struct Run { int k; double v0, v1; TopoDS_Face on; TopoDS_Vertex from, to; TopoDS_Edge onFrom; double wFrom; TopoDS_Edge onTo; double wTo; TopoDS_Edge edge; bool none = false; }; // its ends on edges of its face, if any; none: of no length
    struct Side {
        std::vector<Run> runs;
        Hit h0, h1;
        std::vector<TopoDS_Vertex> joint; // where patch k ends and the next starts
        int reach[2] = {-1, -1};          // the patch it leaves an open sheet on before the chain's start and end, if it does
    };
    struct Piece { TopoDS_Face cap; TopoDS_Vertex from, to; double u0, v0, u1, v1; gp_Pnt2d a, b; bool onBlend = false; }; // a, b: its ends in the cap's parameters
    struct Stop { bool set = false; double v = 0; TopoDS_Vertex at; TopoDS_Edge on; double w = 0; TopoDS_Edge skip; }; // where a corner ends a contact
    struct Strip { // one chain
        const HbChain* chain = nullptr;
        struct Step { TopoDS_Vertex at; TopoDS_Face on, across; Hit* hit = nullptr; } step[2]; // at an end with a blend going on from it (HbChain::onward): where the contact on the wall under both stops, and against which face
        std::vector<Patch> patch;
        bool ridge = true;
        bool empty = false;         // of no length: the balls at its ends touch, or one touches the face across its end
        Side side[2];
        Stop stop[2][2];            // [start or end][side]
        int off[2] = {0, 0};        // the sides (1, 2) whose contact, at a corner there, runs off its wall before it meets the other blend's
        struct LineEnd { Hit at; std::vector<TopoDS_Face> round; } lineEnd[2][2]; // for those: where the line the two blends share ends on that side, and the faces round the corner from the wall to there, where they're known
        std::vector<Piece> end[2];  // the end curves still to be solved
        HbOpening opening[2];       // at a loose end on a sheet
        std::vector<TopoDS_Edge> cap[2], arcs, contacts[2];
        struct Cut { int k, e; TopoDS_Edge edge; };
        std::vector<Cut> cuts;      // an open end's border over patch k, before the chain's end
        int kept[2] = {-1, -1};     // the first and last patch an open end's cut leaves any of, where that isn't all
        bool cutOff(int k) const { return k < kept[0] || (kept[1] >= 0 && k > kept[1]); }
        bool shortAt(int k, int s) const { return side[s].reach[0] > k || (side[s].reach[1] >= 0 && side[s].reach[1] <= k); } // that contact isn't there any more at the joint after patch k
        // Links turning a corner tighter than the blend: the side whose contact would lie past the corner's axis, or -1. Such a
        // face ends in a point on the axis, and from there the blends beside it run on into each other (a mitre) to that wall.
        std::vector<int> over;
        std::vector<TopoDS_Vertex> peak, miter;                    // that point, and where the mitre meets the wall
        std::vector<TopoDS_Edge> ridgeLine;                        // the mitre
        // Where the walls meet at a slant that point is a line on the corner's face instead, from the mitre to the corner's other
        // wall, which then cuts off the blend that runs on (patch `on`): the joint between the two is gone (parted), the one on the other side goes up to `u`.
        // A blend only a little larger than the corner folds near that one wall alone (inside): such a line ends at a joint instead, where the
        // corner's face stops running back, and that joint goes on from there. One line, from the other joint, or one to each from inside.
        // [0]: with the blend before the corner, [1]: with the one after it.
        struct Fold { int o = 0, s = 0, on = 0; bool atStart = false, inside = false; double u[2] = {0, 0}; TopoDS_Vertex foot, tip[2]; Piece ridge, crease[2], cut; TopoDS_Edge creaseLine[2], cutLine; };
        std::vector<Fold> folds;
        const Fold* foldAt(int k) const { const int n = (int)patch.size(); for (const Fold& f : folds) if (f.o == (chain->closed ? (k + n) % n : k)) return &f; return nullptr; }
        bool parted(int k) const { const Fold *a = foldAt(k), *b = foldAt(k + 1); return (a && !a->inside && !a->atStart) || (b && !b->inside && b->atStart); } // no joint after patch k
        // Where the joint after patch k ends on the side folded at o, one of the two it joins.
        const TopoDS_Vertex& tipAt(int o, int k) const { const Fold* f = foldAt(o); return f && f->inside ? f->tip[f->o == k] : peak[o]; }
        int overAt(int k) const { const int n = (int)over.size(); return chain->closed ? over[(k + n) % n] : k < 0 || k >= n ? -1 : over[k]; }
    };
    struct Ball { gp_Pnt centre; std::vector<std::pair<TopoDS_Face, TopoDS_Vertex>> foot; std::vector<TopoDS_Edge> rim; std::vector<TopoDS_Face> rimOn; TopoDS_Face face; };
    struct Split { TopoDS_Edge e; std::vector<std::pair<double, TopoDS_Vertex>> at; };
    using Fold = Strip::Fold;
    struct Miter { Strip* st; int k; Piece p; };
    // A line two blends share, by points on both ({u, v} on a, {u, v} on b): their strips, which patch of each, and at which of its ends.
    struct Crease { int a, b; std::vector<std::array<double, 4>> at; TopoDS_Vertex from, to; TopoDS_Edge edge; int ka = 0, kb = 0, ea = 1, eb = 1; };
    struct OpenWall { TopoDS_Face face; double out; int side; TopoDS_Edge edge; TopoDS_Vertex from, to; }; // out: which way its normal looks from the face; the open side it's on, its edge there, on from the last one
    struct OpenSide { int r[2], e[2], node = -1; bool crossed = false; };                                 // the two blends (or one, alone on the face) and their ends there; whether their contacts cross before they come to it
    struct HandOver { TopoDS_Face cap, under; TopoDS_Vertex corner, to; TopoDS_Edge edge; }; // the edges of `under` between the two now border `cap`: those on a wall, or `edge`'s own piece
    struct Open { Strip* st; int e, k; Piece p; }; // k: over which patch
    struct Contact { TopoDS_Edge first; const HbLink* second; int side; };

    // What it was given.
    TopoDS_Shape& shape;
    std::vector<FaceRec>& faces;
    const std::vector<HbChain>& chains;
    std::vector<HbCorner> corners;
    const std::string& feature;
    std::vector<std::pair<TopoDS_Edge, std::vector<TopoDS_Edge>>>* renewed; // what became of each edge that was cut
    HbStopped* stopped;
    std::set<std::pair<size_t, int>> squared; // a sheet's loose ends where a contact stopped square inside its wall

    const gp_Pnt2d nowhere{1e300, 1e300}; // an end inside the face, on no edge: left as it is
    const bool debug = std::getenv("ANVIL_BLENDDEBUG") != nullptr;
    BRep_Builder B;

    // The body.
    std::vector<const HbLink*> allLinks;
    TopoDS_Shape solid; // the solid it's on, or the open sheet
    bool sheet = false;
    TopTools_IndexedDataMapOfShapeListOfShape e2f;
    TopTools_IndexedMapOfShape solidFaces;

    // The blends.
    std::vector<Strip> strips; // one a chain
    std::vector<Ball> balls;   // one a corner
    std::vector<Miter> miters;
    std::vector<Crease> creases;
    std::vector<std::string> unmet; // for each corner, why the two contacts don't meet over the face they share: no matter, if the blends take it whole
    std::vector<std::pair<TopoDS_Face, std::vector<std::pair<int, int>>>> eaten; // the faces blends cover, and the blends round each with their sides on it
    std::vector<int> gone;    // for each strip, the sides with no contact left: 1, 2
    std::vector<Open> open;   // the free ends

    // New points and edges.
    std::vector<Split> splits;
    std::vector<TopoDS_Vertex> made; // the solid's vertices and the new ones, one to a point: two blends touching there share it
    std::vector<std::pair<TopoDS_Edge, std::vector<TopoDS_Face>>> newEdges; // each with its curve on the blend face and on the face it bounds
    std::vector<RunOn> runsOn;
    std::vector<HandOver> handOver;
    std::vector<std::pair<TopoDS_Edge, TopoDS_Edge>> along; // a wall's far edge, and the contact taking its place
    std::vector<TopoDS_Face> taken;                         // those walls
    TopTools_MapOfShape passed;                             // corners a face grew past: the edge that ended there goes on
    struct Standing { TopoDS_Face wall; TopoDS_Vertex corner, to; }; // a wall that ends at faces across a sheet's open end: they keep its border from the corner out to the contact
    std::vector<Standing> standing;
    TopTools_IndexedMapOfShape walls, wallVertices;         // every face at a chain or under its contacts
    TopTools_MapOfShape isContact, inPlace;                 // inPlace: those taking a wall's far edge's place
    std::vector<std::pair<TopoDS_Edge, TopoDS_Face>> holders; // and the face beyond it, which keeps them
    std::vector<Contact> contactOf;
    std::vector<const Run*> contactRun; // the run each was made for

    // The faces round them.
    std::vector<std::pair<TopoDS_Edge, std::vector<TopoDS_Edge>>> replaced; // old edge, its pieces in the old edge's own direction
    TopTools_MapOfShape dropped, handed;                      // edges no longer on the part; those that only change face
    std::vector<std::pair<TopoDS_Face, TopoDS_Face>> rebuilt; // old face, new face
    std::vector<TopoDS_Face> removed;
    TopoDS_Shape body;                                        // the new one
    Handle(BRepTools_History) joinedUp;                       // what its joined edges were

    // The stages, in order.
    std::string findBody();
    std::string placeBalls();
    std::string makeSurfaces();
    std::string mitreCorners();
    std::string foldCorners();
    std::string meetCorners();
    std::string coverFaces();
    std::string cornersPastRims();
    std::string emptyStrips();
    std::string walkContacts();
    std::string closeEnds();
    std::string emptyContactEnds();
    std::string contactEdges();
    std::string sectionEdges();
    std::string creaseEdges();
    std::string tightCornerEdges();
    std::string openEndEdges();
    std::string endEdges();
    std::string cornerFaces();
    std::string splitEdges();
    std::string handEdgesOver();
    std::string recutFaces();
    std::string blendFaces();
    std::string setTolerances();
    std::string closeBody();
    std::string handBack();
    // Parts of them.
    TopoDS_Face across(const TopoDS_Edge& e, const TopoDS_Face& F);
    bool alongBoth(const HbBand& S1, const HbBand& S2, double W, const double x[4], double t[4]);
    bool walkBoth(const HbBand& SA, const HbBand& SD, double W, const std::array<double, 4>& from, const std::array<double, 4>& to, double sense, std::vector<std::array<double, 4>>& at);
    struct SharedLine { std::vector<double> t, xyz; Handle(Geom2d_Curve) onA, onD; };
    bool lineBoth(const HbBand& SA, const HbBand& SD, double W, std::vector<std::array<double, 4>> at, SharedLine& line);
    bool roundEdge(const Patch& P, const Piece& p, TopoDS_Edge& e);
    TopoDS_Vertex chainEnd(const Strip& st, bool atStart);
    static bool inFromWall(const HbBand& S1, const HbBand& S2, double W, const double x[4], const double in[4], double t[4]);
    static bool meetThree(const HbBand& S1, const HbBand& S2, const HbBand& S3, double W, double x[6]);
    class CornerFold;
    static bool turnsBackAt(const Patch& O, double ov, const Patch& G, double gv, int s, double& u);
    std::string crossing(const Patch& PA, int sa, const Patch& PB, int sb, const TopoDS_Face& F, const gp_Pnt& V, double& va, double& vb, TopoDS_Vertex& J);
    static void crossLines(const Handle(Geom_Curve)& a, double& w, const Handle(Geom_Curve)& b, double& v);
    bool endEdge(const Patch& B0, const Piece& p, TopoDS_Edge& e);
    TopoDS_Face faceInSolid(const TopoDS_Face& F);
    std::vector<TopoDS_Face> facesOf(const TopoDS_Edge& e);
    bool facing(TopoDS_Face& face, const TopoDS_Edge& shared, const TopoDS_Face& other);
    TopoDS_Face openPlane(const TopoDS_Edge& a, const TopoDS_Edge& b, const gp_Pnt& V, const gp_Pnt& pa, const gp_Pnt& pb);
    std::array<Hit, 2> endHits(const Strip& st, int e, int only);
    bool freeEnd(Strip& st, int e, int only);
    static double inUse(const Patch& P, double v);
    bool isChainEdge(const TopoDS_Shape& e);
    bool isKnown(const TopoDS_Shape& G);
    Handle(Geom2d_Curve) joined(const Handle(Geom2d_Curve)& pc, double f, double l, const TopoDS_Face& F, gp_Pnt2d a, gp_Pnt2d b);
    TopoDS_Shape joinedNow(const TopoDS_Shape& x);
    static void lookBoth(const HbBand& S1, const HbBand& S2, double W, const double x[4], gp_Vec c[4], gp_Vec& gap);
    TopoDS_Edge makeEdge(const Handle(Geom_Curve)& c, double f, double l, const TopoDS_Vertex& vf, const TopoDS_Vertex& vl);
    struct EndWay { const Strip& st; const Patch& P; bool atStart; int only; const Hit* h[2]; TopoDS_Vertex at[2], corner; double u[2]; TopoDS_Face goal; }; // a loose end: where either contact stops (at, u), the chain's own end, and the face the second one ends at
    struct EndCrossing { TopoDS_Edge e; double w, u, v; TopoDS_Vertex past; double end; }; // past: its line run on past that vertex, at `end` on it
    std::vector<EndCrossing> crossingsOut(const EndWay& way, const TopoDS_Face& C, const TopoDS_Edge& entry, const TopoDS_Vertex& from, bool first);
    enum class Traced { Yes, Open, No }; // Open: the way comes to a sheet's open border
    bool onCorner(const TopoDS_Face& F, const TopoDS_Face& wall, const TopoDS_Vertex& tip, gp_Pnt2d& uv);
    Traced march(Strip& st, bool atStart, int only);
    bool meet(const Handle(Geom_Curve)& c, const HbBand& S, double& w, double& u, double& v);
    std::string nameOf(const TopoDS_Face& F);
    bool onFace(const TopoDS_Edge& e, const Handle(Geom2d_Curve)& pc, const TopoDS_Face& F, double f, double l);
    static Handle(Geom2d_Curve) onTurn(const Handle(Geom2d_Curve)& pc, const Handle(Geom_Surface)& S, double middle, double u, double v);
    int planeOf(const std::vector<TopoDS_Edge>& edges, gp_Pln& plane);
    TopoDS_Vertex pointOn(const TopoDS_Edge& e, double w);
    bool goesFrom(const TopoDS_Edge& e, const TopoDS_Face& F) const;
    bool ringsOf(const TopoDS_Face& F0, std::vector<std::vector<TopoDS_Edge>>& rings);
    TopoDS_Edge runOn(const TopoDS_Edge& e, const TopoDS_Vertex& V, double end, double w, const TopoDS_Vertex& q, const TopoDS_Face& C, const TopoDS_Face& next, gp_Pnt2d (&tip)[2]);
    bool bridges(const TopoDS_Face& C, const TopoDS_Face& D, const TopoDS_Vertex& from, const std::vector<EndCrossing>& out);
    std::vector<std::pair<TopoDS_Face, TopoDS_Face>> bridged; // two pieces of one face that a blend makes one again
    bool settleBoth(const HbBand& S1, const HbBand& S2, double W, double z[4], const double row[4]);
    bool substitute(const TopoDS_Edge& e, std::vector<TopoDS_Edge>& ring);
    gp_Pnt2d uvNear(const TopoDS_Edge& e, const TopoDS_Face& F, double w, const gp_Pnt2d& about);
    gp_Pnt2d uvOn(const TopoDS_Edge& e, const TopoDS_Face& F, double w);
    TopoDS_Vertex vertexAt(const gp_Pnt& p);
    class FaceCover;
    class ChainSurfaces;
    class CornerMeet;
    class EndCurve;
    class Recut;
    class ContactWalk;
};

// The solid or open sheet the edges are on, its faces and vertices.
std::string BlendStitch::findBody() {
    for (const HbChain& c : chains) for (const HbLink& l : c.links) {
        allLinks.push_back(&l);
        for (const auto* more : {&l.before, &l.after}) for (const HbLink& j : *more) allLinks.push_back(&j);
    }
    sheet = !TopExp_Explorer(shape, TopAbs_SOLID).More();
    for (TopExp_Explorer x(shape, sheet ? TopAbs_SHELL : TopAbs_SOLID); x.More() && solid.IsNull(); x.Next())
        for (TopExp_Explorer y(x.Current(), TopAbs_EDGE); y.More(); y.Next()) if (y.Current().IsSame(allLinks[0]->edge)) { solid = x.Current(); break; }
    if (solid.IsNull()) return "the edge isn't on a solid or a sheet";
    TopExp::MapShapesAndAncestors(solid, TopAbs_EDGE, TopAbs_FACE, e2f);
    TopTools_IndexedMapOfShape all; TopExp::MapShapes(solid, TopAbs_VERTEX, all); for (int i = 1; i <= all.Extent(); ++i) made.push_back(TopoDS::Vertex(all(i).Oriented(TopAbs_FORWARD)));
    TopExp::MapShapes(solid, TopAbs_FACE, solidFaces);
    return {};
}

std::vector<TopoDS_Face> BlendStitch::facesOf(const TopoDS_Edge& e) { std::vector<TopoDS_Face> out; if (e2f.Contains(e)) for (TopTools_ListOfShape::Iterator it(e2f.FindFromKey(e)); it.More(); it.Next()) out.push_back(TopoDS::Face(it.Value())); return out; }

TopoDS_Face BlendStitch::across(const TopoDS_Edge& e, const TopoDS_Face& F) {
    for (const RunOn& r : runsOn) if (r.e.IsSame(e)) return F.IsSame(r.a) ? r.b : r.a;
    const std::vector<TopoDS_Face> two = facesOf(e);
    if (two.size() != 2 || two[0].IsSame(two[1])) return {};
    return two[0].IsSame(F) ? two[1] : two[0];
}

bool BlendStitch::isChainEdge(const TopoDS_Shape& e) { for (const HbLink* l : allLinks) if (l->edge.IsSame(e)) return true; return false; }

TopoDS_Vertex BlendStitch::vertexAt(const gp_Pnt& p) {
    for (const TopoDS_Vertex& v : made) if (BRep_Tool::Pnt(v).Distance(p) <= kHbSame) return v;
    TopoDS_Vertex v;
    B.MakeVertex(v, p, kHbSame);
    made.push_back(v);
    return v;
}

TopoDS_Vertex BlendStitch::pointOn(const TopoDS_Edge& e, double w) {
    TopoDS_Vertex vf, vl;
    TopExp::Vertices(TopoDS::Edge(e.Oriented(TopAbs_FORWARD)), vf, vl);
    double f, l;
    const Handle(Geom_Curve) ec = BRep_Tool::Curve(e, f, l);
    const gp_Pnt p = ec->Value(w);
    // The end of the edge's own curve is its vertex, which may stand up to its tolerance off.
    if (!vf.IsNull() && p.Distance(ec->Value(f)) <= kHbSame) return vf;
    if (!vl.IsNull() && p.Distance(ec->Value(l)) <= kHbSame) return vl;
    // The same point only at the modelling resolution: a crossing a few microns from a vertex is real (the blend's end
    // curve meets a seam just past the corner) and a snap to the vertex leaves a gap in the face's wire.
    for (const TopoDS_Vertex& v : {vf, vl}) if (!v.IsNull() && BRep_Tool::Pnt(v).Distance(p) <= kHbSame) return v;
    size_t k = 0;
    while (k < splits.size() && !splits[k].e.IsSame(e)) ++k;
    if (k == splits.size()) splits.push_back({e, {}});
    for (const auto& [w0, v] : splits[k].at) if (w0 == w) return v;
    const TopoDS_Vertex v = vertexAt(p);
    for (const auto& [w0, o] : splits[k].at) if (o.IsSame(v)) return v;
    splits[k].at.push_back({w, v});
    return v;
}

TopoDS_Edge BlendStitch::makeEdge(const Handle(Geom_Curve)& c, double f, double l, const TopoDS_Vertex& vf, const TopoDS_Vertex& vl) {
    TopoDS_Edge e;
    B.MakeEdge(e, c, kHbSame);
    B.Add(e, vf.Oriented(TopAbs_FORWARD));
    B.Add(e, vl.Oriented(TopAbs_REVERSED));
    B.Range(e, f, l);
    return e;
}

bool BlendStitch::onFace(const TopoDS_Edge& e, const Handle(Geom2d_Curve)& pc, const TopoDS_Face& F, double f, double l) {
    if (pc.IsNull()) return false;
    B.UpdateEdge(e, pc, F, kHbSame);
    B.Range(e, F, f, l);
    return true;
}

gp_Pnt2d BlendStitch::uvOn(const TopoDS_Edge& e, const TopoDS_Face& F, double w) {
    if (e.IsNull()) return nowhere;
    double f, l;
    const Handle(Geom2d_Curve) pc = BRep_Tool::CurveOnSurface(e, F, f, l);
    return pc.IsNull() ? gp_Pnt2d(1e300, 1e300) : pc->Value(w);
}

// A new curve on a face starts and ends exactly where the edges it joins do in that face's parameters: those edges'
// own curves there are up to their tolerance off, and a boundary that folds back by that much makes the face invalid.
// The curve is moved by the two gaps, blended along it (its poles, so it stays as smooth and its ends are exact).
Handle(Geom2d_Curve) BlendStitch::joined(const Handle(Geom2d_Curve)& pc, double f, double l, const TopoDS_Face& F, gp_Pnt2d a, gp_Pnt2d b) {
    if (pc.IsNull()) return {};
    const bool atA = a.X() < 1e299, atB = b.X() < 1e299;
    if (!atA && !atB) return pc;
    double du, dv;
    hbTurns(BRep_Tool::Surface(F), du, dv);
    const gp_Vec2d d = atA ? gp_Vec2d(pc->Value(f), a) : gp_Vec2d(pc->Value(l), b), turn(du > 0 ? std::round(d.X() / du) * du : 0, dv > 0 ? std::round(d.Y() / dv) * dv : 0);
    const Handle(Geom2d_Curve) c = turn.Magnitude() > 0 ? Handle(Geom2d_Curve)::DownCast(pc->Translated(turn)) : pc;
    const gp_Vec2d da = atA ? gp_Vec2d(c->Value(f), a) : gp_Vec2d(0, 0), db = atB ? gp_Vec2d(c->Value(l), b) : gp_Vec2d(0, 0);
    const double size = std::max(1e-3, c->Value(f).Distance(c->Value(l)));
    if (da.Magnitude() <= 1e-12 * size && db.Magnitude() <= 1e-12 * size) return c;
    if (const Handle(Geom2d_BSplineCurve) b = Handle(Geom2d_BSplineCurve)::DownCast(c); !b.IsNull() && !b->IsRational() && !b->IsPeriodic()) { // exactly: what grows evenly along it is a spline on the same knots. Through points of its own a sharp bend between two of them swung 2 mm out
        const Handle(Geom2d_BSplineCurve) moved = Handle(Geom2d_BSplineCurve)::DownCast(b->Copy());
        const TColStd_Array1OfReal& knots = b->KnotSequence();
        for (int i = 1; i <= b->NbPoles(); ++i) {
            double t = 0; // where along it that pole counts
            for (int j = 1; j <= b->Degree(); ++j) t += knots(i + j) / b->Degree();
            const double k = (t - f) / (l - f);
            moved->SetPole(i, b->Pole(i).Translated(da * (1 - k) + db * k));
        }
        return moved;
    }
    const int m = c->IsKind(STANDARD_TYPE(Geom2d_Line)) ? 1 : 128;
    std::vector<double> t, at;
    for (int i = 0; i <= m; ++i) {
        const double k = double(i) / m;
        t.push_back(i == m ? l : f + (l - f) * k);
        const gp_Pnt2d p = c->Value(t.back()).Translated(da * (1 - k) + db * k);
        at.push_back(p.X()); at.push_back(p.Y());
    }
    return hbSpline2d(t, at);
}

// Where a curve crosses a surface near a first guess (curve point = surface point), by Newton; the curve may run on past its ends.
bool BlendStitch::meet(const Handle(Geom_Curve)& c, const HbBand& S, double& w, double& u, double& v) {
    for (int it = 0; it < 50; ++it) {
        gp_Pnt Q, Cp; gp_Vec Su, Sv, Cw;
        S.D1(u, v, Q, Su, Sv);
        c->D1(w, Cp, Cw);
        const gp_Vec rhs(Q, Cp), nC = Cw.Reversed();
        const double det = Su.Dot(Sv.Crossed(nC));
        if (std::abs(det) < 1e-300) return false;
        const double du = rhs.Dot(Sv.Crossed(nC)) / det, dv = Su.Dot(rhs.Crossed(nC)) / det, dw = Su.Dot(Sv.Crossed(rhs)) / det;
        u += du; v += dv; w += dw;
        if (Su.Magnitude() * std::abs(du) + Sv.Magnitude() * std::abs(dv) + Cw.Magnitude() * std::abs(dw) <= 1e-14) return true;
    }
    return S.Value(u, v).Distance(c->Value(w)) <= kHbSolved;
}

double BlendStitch::inUse(const Patch& P, double v) { return P.c[0]->IsPeriodic() ? v + std::round(((P.sv0 + P.sv1) / 2 - v) / P.c[0]->Period()) * P.c[0]->Period() : v; } // on the turn the patch is on

// Where two contacts on one face cross, nearest V.
std::string BlendStitch::crossing(const Patch& PA, int sa, const Patch& PB, int sb, const TopoDS_Face& F, const gp_Pnt& V, double& va, double& vb, TopoDS_Vertex& J) {
    const Handle(Geom_Surface) FS = BRep_Tool::Surface(F);
    const Handle(Geom2d_Curve) pa = hbOnSurface(PA.c[sa], PA.sv0, PA.sv1, FS), pb = hbOnSurface(PB.c[sb], PB.sv0, PB.sv1, FS);
    if (pa.IsNull() || pb.IsNull()) return "a contact at a corner has no curve on its face";
    double best = 1e300;
    double du, dv;
    hbTurns(FS, du, dv);
    const int us = du > 0 ? 1 : 0, vs = dv > 0 ? 1 : 0;
    for (int i = -us; i <= us; ++i) for (int j = -vs; j <= vs; ++j) // the two may be on different turns of it
        for (const auto& [a, b] : hbCrossings(i || j ? Handle(Geom2d_Curve)::DownCast(pa->Translated(gp_Vec2d(i * du, j * dv))) : pa, pb, pb->FirstParameter(), pb->LastParameter(), FS)) if (const double d = PA.c[sa]->Value(a).Distance(V); d < best) { best = d; va = a; vb = b; }
    if (best > 1e299) return "two contacts don't cross at a corner";
    va = inUse(PA, va);
    vb = inUse(PB, vb);
    const gp_Pnt at = PA.c[sa]->Value(va);
    // Right at one it has: a face exactly as wide as the blends. Or both contacts go through it, as each is taken to when it crosses the face: they may cross a little further from it than that.
    auto through = [](const Patch& P, int s, const gp_Pnt& p) { GeomAPI_ProjectPointOnCurve pr(p, P.c[s], P.sv0, P.sv1); return pr.NbPoints() > 0 && pr.LowerDistance() <= kHbSame; };
    for (TopExp_Explorer x(F, TopAbs_VERTEX); x.More(); x.Next()) if (const gp_Pnt p = BRep_Tool::Pnt(TopoDS::Vertex(x.Current())); p.Distance(at) <= kHbSame || (through(PA, sa, p) && through(PB, sb, p))) J = TopoDS::Vertex(x.Current().Oriented(TopAbs_FORWARD));
    if (J.IsNull()) J = vertexAt(at);
    B.UpdateVertex(J, std::max(at.Distance(BRep_Tool::Pnt(J)), at.Distance(PB.c[sb]->Value(vb))));
    return {};
}

// The balls: each face there at the radius from the centre.
std::string BlendStitch::placeBalls() {
    balls.resize(corners.size());
    for (size_t i = 0; i < corners.size(); ++i) {
        const HbCorner& c = corners[i];
        if (c.two()) continue;
        Ball& b = balls[i];
        for (const auto& [k, e] : c.ends) {
            const HbLink& L = e ? chains[k].links.back() : chains[k].links.front();
            for (const TopoDS_Face& F : L.on) { bool have = false; for (const auto& f : b.foot) have |= f.first.IsSame(F); if (!have) b.foot.push_back({F, TopoDS_Vertex()}); }
        }
        if (b.foot.size() < 3) return "a corner has too few faces";
        if (!c.ball()) continue; // it goes through the contacts, once they are known
        b.centre = BRep_Tool::Pnt(c.at);
        bool met = false;
        for (int it = 0; it < 60 && !met; ++it) {
            gp_Vec n[3]; double off[3];
            for (int k = 0; k < 3; ++k) {
                gp_Pnt q;
                n[k] = faceNormalAt(b.foot[k].first, b.centre, &q);
                if (n[k].Magnitude() < 0.5) return "a corner's ball has no place";
                off[k] = (c.ridge ? -c.radius : c.radius) - gp_Vec(q, b.centre).Dot(n[k]);
            }
            const double det = n[0].Dot(n[1].Crossed(n[2]));
            if (std::abs(det) < 1e-9) return "a corner's ball has no place";
            const gp_Vec step = (n[1].Crossed(n[2]) * off[0] + n[2].Crossed(n[0]) * off[1] + n[0].Crossed(n[1]) * off[2]) / det;
            b.centre.Translate(step);
            met = step.Magnitude() <= 1e-15 || (it > 8 && step.Magnitude() <= 1e-13);
        }
        if (!met) return "a corner's ball has no place";
        for (size_t k = 3; k < b.foot.size(); ++k) {
            gp_Pnt q;
            faceNormalAt(b.foot[k].first, b.centre, &q);
            if (std::abs(q.Distance(b.centre) - c.radius) > 1e-9) return "no ball touches every face at a corner";
        }
    }
    return {};
}

// One chain's blend faces: sections along each edge, the balls at its corners, run on past its loose ends.
// The faces of one chain's blends, one a link: the section swept where it's the same all along a line or a circle, else lofted.
class BlendStitch::ChainSurfaces {
public:
    ChainSurfaces(BlendStitch& stitch, size_t ci) : stitch(stitch), ci(ci), chain(stitch.chains[ci]), links(chain.links), n((int)links.size()), closed(chain.closed), alone(closed && n == 1), st(stitch.strips[ci]) {}
    std::string run() {
        st.chain = &chain;
        st.patch.resize(n);
        st.over.assign(n, -1);
        st.peak.resize(n); st.miter.resize(n); st.ridgeLine.resize(n);
        for (auto stage : {&ChainSurfaces::pastAxes, &ChainSurfaces::jointBalls, &ChainSurfaces::faces}) if (const std::string why = (this->*stage)(); !why.empty()) return why;
        return {};
    }

private:
    const Ball* ballAt(int e) { const int c = chain.corner[e]; return c >= 0 && stitch.corners[c].ball() ? &stitch.balls[c] : nullptr; }
    // The way out to p from a corner's axis.
    static gp_Vec spoke(const Handle(Geom_Circle)& c, const gp_Pnt& p) { gp_Vec d(c->Location(), p); d -= gp_Vec(c->Axis().Direction()) * d.Dot(gp_Vec(c->Axis().Direction())); return d.Normalized(); }
    static Handle(Geom_Circle) circleOf(const HbLink& L) { double a, b; Handle(Geom_Curve) c = L.spine.IsNull() ? BRep_Tool::Curve(L.edge, a, b) : L.spine; if (c->IsKind(STANDARD_TYPE(Geom_TrimmedCurve))) c = Handle(Geom_TrimmedCurve)::DownCast(c)->BasisCurve(); return Handle(Geom_Circle)::DownCast(c); }
    bool sectionAtU(double u, HbSection& s) { return sectionAtU(u, s, st.ridge); }
    bool sectionAtU(double u, HbSection& s, bool& ridge) {
        const HbLink& L = links[k];
        for (int e = 0; e < 2; ++e) if (chain.pinch[e] && k == (e ? n - 1 : 0) && u == (e ? last : first)) {
            TColgp_Array1OfPnt at(1, 3);
            if (chain.narrows[e]) { gp_Pnt E; gp_Vec T; curve->D1(u, E, T); s = L.closing(E, T.Normalized(), u); return s.ok; }
            at.Init(chain.tip(e));
            s = HbSection();
            s.pieces = {new Geom_BezierCurve(at)};
            s.middle = at(1);
            return s.ok = s.pinch = true;
        }
        LastFeet own; // each section by itself: from the one before, across a jump along the edge, the search settled on a wall's far side
        gp_Pnt E; gp_Vec T;
        curve->D1(u, E, T);
        if (T.Magnitude() < 1e-300) return false;
        T.Normalize();
        bool cut = true;
        s = L.sectionAt(E, T, u == (L.rev ? last : first) ? 0 : u == (L.rev ? first : last) ? 1 : (u - e0) / (e1 - e0), u, cut);
        if (!s.pinch) ridge = cut;
        if (!s.ok || s.pieces.size() != 1) return false;
        if (const int over = toAxis[k]; over >= 0) { // only as far as the corner's axis
            const Handle(Geom_Circle) corner = circleOf(L);
            const gp_Vec out = spoke(corner, E);
            const Handle(Geom_Curve) c = s.pieces[0];
            const double wall = over ? c->FirstParameter() : c->LastParameter(), far2 = over ? c->LastParameter() : c->FirstParameter();
            auto past = [&](double x) { return gp_Vec(corner->Location(), c->Value(wall + (far2 - wall) * x)).Dot(out) <= 0; };
            int i = 1;
            while (i < 64 && !past(i / 64.0)) ++i;
            double lo = (i - 1) / 64.0, hi = i / 64.0;
            for (int j = 0; j < 60; ++j) { const double x = (lo + hi) / 2; (past(x) ? hi : lo) = x; }
            const double at = wall + (far2 - wall) * (lo + hi) / 2;
            s.pieces[0] = hbPart(c, over ? wall : at, over ? at : wall);
        }
        return true;
    }
    static gp_Pnt start(const HbSection& s) { return s.pieces[0]->Value(s.pieces[0]->FirstParameter()); }
    static gp_Pnt stop(const HbSection& s) { return s.pieces[0]->Value(s.pieces[0]->LastParameter()); }
    static gp_Pnt within(const HbSection& s, double part) { const Handle(Geom_Curve)& c = s.pieces[0]; return c->Value(c->FirstParameter() + (c->LastParameter() - c->FirstParameter()) * part); }
    static bool alike(const HbSection& s, const HbSection& t, const gp_Trsf& by) { // s, moved so, is t
        for (int j = 0; j <= 4; ++j) if (within(s, j / 4.0).Transformed(by).Distance(within(t, j / 4.0)) > kHbSolved) return false;
        return true;
    }
    double speed(double u) { gp_Pnt p; gp_Vec d; curve->D1(u, p, d); return d.Magnitude(); }
    double width(const HbSection& s, double u) { const gp_Pnt E = curve->Value(u); return std::max(E.Distance(start(s)), E.Distance(stop(s))); }
    struct Row { double t = 0; std::vector<double> at; };
    static void raise(Row& r) { // the same arc with four poles for three (a wide one has four)
        const std::vector<double> q = r.at;
        r.at.resize(16);
        for (int k = 0; k < 4; ++k) { r.at[4 + k] = (q[k] + 2 * q[4 + k]) / 3; r.at[8 + k] = (2 * q[4 + k] + q[8 + k]) / 3; r.at[12 + k] = q[8 + k]; }
    }
    struct Cut { HbSection s; bool ok = false, ridge = false; };
    double onEdge(double t) const { const double u = t * way; return !alone ? u : u < e0 ? u + (e1 - e0) : u >= e1 ? u - (e1 - e0) : u; } // on past where it closes
    // The sections at several places, side by side on the cores: each is worked out by itself.
    std::vector<Cut> cutsAt(const std::vector<double>& ts) {
        std::vector<Cut> cuts(ts.size());
        hbAlongEach(ts.size(), [&](size_t i) { cuts[i].ridge = st.ridge; cuts[i].ok = sectionAtU(onEdge(ts[i]), cuts[i].s, cuts[i].ridge); });
        return cuts;
    }
    bool rowAt(double t, Row& r) { return rowOf(t, cutsAt({t})[0], r); }
    bool rowOf(double t, const Cut& made, Row& r) {
        const HbLink& L = links[k];
        const Patch& P = st.patch[k];
        const double u = onEdge(t);
        const HbSection& s = made.s;
        st.ridge = made.ridge;
        if (!made.ok) {
            if (stitch.debug) { const gp_Pnt p = curve->Value(u); std::printf("    edge %d: no section at %g of %g..%g, (%.6g %.6g %.6g), on walls of %s and %s\n", k, u, e0, e1, p.X() * 1e3, p.Y() * 1e3, p.Z() * 1e3, BRep_Tool::Surface(L.on[0])->DynamicType()->Name(), BRep_Tool::Surface(L.on[1])->DynamicType()->Name()); }
            return false;
        }
        if (s.pinch && !chain.narrows[k == 0 && t == P.v0 ? 0 : 1]) { // as many poles as the others, all at the point
            r = {t, {}};
            for (int i = 0; i < across; ++i) { const gp_XYZ& q = s.middle.XYZ(); r.at.insert(r.at.end(), {q.X(), q.Y(), q.Z(), 1}); }
            return across > 0;
        }
        const Handle(Geom_BezierCurve) c = Handle(Geom_BezierCurve)::DownCast(s.pieces[0]);
        if (c.IsNull()) return false;
        r = {t, {}};
        for (int i = 1; i <= c->NbPoles(); ++i) { const double w = c->Weight(i); const gp_XYZ q = c->Pole(i).XYZ() * w; r.at.insert(r.at.end(), {q.X(), q.Y(), q.Z(), w}); }
        if (c->NbPoles() < across) raise(r);
        across = std::max(across, c->NbPoles());
        return (int)r.at.size() == 4 * across;
    }
    BlendStitch& stitch;
    const size_t ci;
    const HbChain& chain;
    const std::vector<HbLink>& links;
    const int n;
    const bool closed, alone;
    Strip& st;
    std::vector<int> toAxis;                                // for each link, the side whose sections end on the corner's axis, its contact being past it, or -1
    std::vector<std::array<std::optional<gp_Pnt>, 2>> joint; // the balls its face ends at
    int still = -1;                                         // the link along which the ball stands still
    // The link being made: its curve, from where to where on it in the chain's direction, and the sections there.
    int k = 0;
    Handle(Geom_Curve) curve;
    double e0 = 0, e1 = 0, first = 0, last = 0, way = 1;
    const Ball *b0 = nullptr, *b1 = nullptr;
    HbSection s0, s1;
    bool before = false, after = false, over0 = false, over1 = false; // whether it runs on past its ends; into the blend beyond the corner there
    double reach = 0, reach0 = 0, reach1 = 0;                         // and how far
    int across = 0;                                                   // the poles of a lofted section

    std::string pastAxes() {
        toAxis.assign(n, -1);
        for (int k = 0; k < n && !alone; ++k) {
            const HbLink& L = links[k];
            const Handle(Geom_Circle) circle = circleOf(L);
            if (circle.IsNull()) continue;
            double e0, e1;
            BRep_Tool::Range(L.edge, e0, e1);
            if (!L.spine.IsNull()) { e0 = L.s0; e1 = L.s1; }
            gp_Pnt E; gp_Vec T;
            circle->D1((e0 + e1) / 2, E, T);
            LastFeet own;
            bool cut = true;
            const HbSection sec = L.sectionAt(E, T.Normalized(), 0.5, (e0 + e1) / 2, cut);
            if (!sec.ok || sec.pieces.size() != 1) continue;
            const Handle(Geom_Curve) c = sec.pieces[0];
            for (int s = 0; s < 2; ++s) {
                const double past = -gp_Vec(circle->Location(), c->Value(s ? c->LastParameter() : c->FirstParameter())).Dot(spoke(circle, E));
                if (past <= kHbSolved) continue;
                toAxis[k] = s;
                // The contacts beside it cross this far from the axis: within one vertex, it turns about that point instead.
                const double open = std::cos((e1 - e0) / 2);
                if (past > kHbSame * open) st.over[k] = s;
            }
            if (st.over[k] < 0) continue;
            if (!closed && (k == 0 || k == n - 1)) return "a blend is larger than the corner it ends on";
            if (closed && n < 3) return "a blend is larger than both ends it goes round";
            if (e1 - e0 > M_PI - 1e-6) return "a blend is larger than the round end it goes round";
        }
        for (int k = 0; k < n; ++k) if (st.over[k] >= 0 && (st.overAt(k - 1) >= 0 || st.overAt(k + 1) >= 0)) return "two corners side by side are both tighter than the blend";
        return {};
    }
    // Where two edges meet, both faces end at one ball, its centre in the plane between their directions there: each at the
    // place on its own curve that leads the ball to that point. (Edges running on smoothly may be a little out of line.)
    std::string jointBalls() {
        joint.resize(n);
        for (int k = 0; k < (closed ? n : n - 1) && n > 1; ++k) {
            const int o = (k + 1) % n;
            const HbLink &A = links[k], &C = links[o];
            std::optional<gp_Pnt>& ball = joint[k][1];
            if (!A.tip[!A.rev].empty()) ball = A.tip[!A.rev][0];
            else if (!C.tip[C.rev].empty()) ball = C.tip[C.rev][0];
            else {
                double a0, a1, c0, c1;
                Handle(Geom_Curve) ca = BRep_Tool::Curve(A.edge, a0, a1), cc = BRep_Tool::Curve(C.edge, c0, c1);
                if (!A.spine.IsNull()) { ca = A.spine; a0 = A.s0; a1 = A.s1; }
                if (!C.spine.IsNull()) { cc = C.spine; c0 = C.s0; c1 = C.s1; }
                gp_Pnt E, q; gp_Vec T, d;
                ca->D1(A.rev ? a0 : a1, E, T);
                cc->D1(C.rev ? c1 : c0, q, d);
                if (T.Magnitude() < 1e-300 || d.Magnitude() < 1e-300) return "the edge has no direction at an end";
                bool cut = true;
                LastFeet own;
                if ((k == 0 && chain.pinch[0]) || (o == n - 1 && chain.pinch[1])) { T = hbAlongWalls(A.Fa, A.Fb, E, T); d = hbAlongWalls(C.Fa, C.Fb, q, d); } // where a seam the ball rolls up starts
                const HbSection both = A.sectionAt(E, (T.Normalized() + d.Normalized() * (A.rev == C.rev ? 1 : -1)).Normalized(), A.rev ? 0 : 1, A.rev ? a0 : a1, cut);
                if (both.ok && both.ball) ball = both.centre;
            }
            joint[o][0] = ball;
        }
        // Where it shrinks to a point too: a hair of lean in the edge's own end would hold the last section off that point. Along
        // two rounds just as large as the ball it stands still up to there, and leaves a piece of its own sphere.
        for (int e = 0; e < 2; ++e) if (chain.pinch[e]) {
            const int k = e ? n - 1 : 0;
            joint[k][e] = chain.tipBall(e);
            if (n > 1 && joint[k][1 - e] && joint[k][0]->Distance(*joint[k][1]) <= kHbSame) still = k;
        }
        return {};
    }
    std::string faces() {
        for (int i = 0; i < n; ++i) {
            k = still < 0 ? i : (still + 1 + i) % n; // that piece last: it starts where its neighbour ends
            if (const std::string why = k == still ? standStill() : face(); !why.empty()) return why;
        }
        return {};
    }
    // The piece of its own sphere it leaves where it stands still.
    std::string standStill() {
        const int e = k == n - 1 && chain.pinch[1];
        const Patch& N = st.patch[e ? k - 1 : k + 1];
        Patch& P = st.patch[k];
        const gp_Pnt C = *joint[k][e], tip = chain.tip(e), a = N.c[0]->Value(e ? N.v1 : N.v0), b = N.c[1]->Value(e ? N.v1 : N.v0);
        const gp_Dir up(e ? gp_Vec(C, tip) : gp_Vec(tip, C));
        if (std::abs(gp_Vec(C, a).Dot(gp_Vec(up))) > kHbSame || std::abs(gp_Vec(C, b).Dot(gp_Vec(up))) > kHbSame) return "the ball stands still between two rounds that don't start level";
        const Handle(Geom_SphericalSurface) ball = new Geom_SphericalSurface(gp_Ax3(C, up, gp_Dir(gp_Vec(a, C) + gp_Vec(b, C))), C.Distance(tip)); // its pole is that point, its seam on the far side
        double level;
        ElSLib::Parameters(ball->Sphere(), a, P.ua, level);
        ElSLib::Parameters(ball->Sphere(), b, P.ub, level);
        P.S.S = ball;
        P.lo = P.v0 = P.sv0 = P.S.v0 = e ? 0 : -M_PI / 2;
        P.hi = P.v1 = P.sv1 = P.S.v1 = e ? M_PI / 2 : 0;
        P.su0 = P.S.u0 = std::min(P.ua, P.ub);
        P.su1 = P.S.u1 = std::max(P.ua, P.ub);
        for (int s = 0; s < 2; ++s) { P.on0[s] = P.run0[s] = P.v0; P.on1[s] = P.run1[s] = P.v1; P.c[s] = P.S.along(s ? P.ub : P.ua); }
        stitch.B.MakeFace(P.face, P.S.S, kHbSame);
        return {};
    }
    std::string face() {
        if (const std::string why = findEnds(); !why.empty()) return why;
        findReach();
        bool swept = false;
        if (const std::string why = sweep(swept); !why.empty()) return why;
        if (!swept) if (const std::string why = loft(); !why.empty()) return why;
        return finish();
    }
    std::string findEnds() {
        const HbLink& L = links[k];
        curve = BRep_Tool::Curve(L.edge, e0, e1);
        if (!L.spine.IsNull()) { curve = L.spine; e0 = L.s0; e1 = L.s1; }
        if (curve.IsNull()) return "the edge has no curve";
        first = L.rev ? e1 : e0;
        last = L.rev ? e0 : e1;
        // At a ball the blend ends in the section through its centre.
        b0 = k == 0 ? ballAt(0) : nullptr;
        b1 = k == n - 1 ? ballAt(1) : nullptr;
        if ((b0 && !hbSquareTo(curve, b0->centre, first)) || (b1 && !hbSquareTo(curve, b1->centre, last))) return "a blend doesn't reach the ball at a corner";
        if (!L.still && ((joint[k][0] && !hbJointOn(curve, *joint[k][0], first)) || (joint[k][1] && !hbJointOn(curve, *joint[k][1], last)))) return "two edges of a chain don't share a ball where they meet";
        if (n == 1 && (b0 || b1) && curve->Value(first).Distance(curve->Value(last)) <= kHbSame) { st.empty = true; (b0 ? last : first) = b0 ? first : last; }
        else if (!((last - first) * (L.rev ? -1 : 1) > 0)) return "two corners leave no room between them (too large?)";
        const bool at0 = sectionAtU(first, s0), at1 = sectionAtU(last, s1);
        if (!at0 || !at1) {
            if (stitch.debug) { const gp_Pnt p = curve->Value(first), q = curve->Value(last); std::printf("    edge %d, (%.6g %.6g %.6g) to (%.6g %.6g %.6g): section at its start %d (%zu), end %d (%zu)\n", k, p.X() * 1e3, p.Y() * 1e3, p.Z() * 1e3, q.X() * 1e3, q.Y() * 1e3, q.Z() * 1e3, (int)s0.ok, s0.pieces.size(), (int)s1.ok, s1.pieces.size()); }
            return "no section at an end";
        }
        if (s0.pinch != (k == 0 && chain.pinch[0]) || s1.pinch != (k == n - 1 && chain.pinch[1])) return "a blend shrinks to a point along the way";
        way = L.rev ? -1 : 1;
        if (speed(first) < 1e-300 || speed(last) < 1e-300) return "the edge has no direction at an end";
        return {};
    }
    // Whether a contact is still on its way at u, past the loose end e: on its wall, and short of every face across that end.
    bool onItsWay(double u, int e) {
        HbSection s;
        bool ridge = st.ridge;
        if (!sectionAtU(u, s, ridge)) return false;
        std::vector<std::pair<TopoDS_Face, bool>> across; // and whether the edge comes to it from the side it faces
        for (int k2 = 0; k2 < 2; ++k2) {
            const gp_Pnt p = k2 ? stop(s) : start(s);
            const TopoDS_Face& W = links[k].wall(k2);
            gp_Pnt foot;
            faceNormalAt(W, p, &foot);
            if (foot.Distance(p) > kHbSame || stateOn(W, p) != TopAbs_IN) continue;
            if (across.empty()) {
                gp_Pnt E; gp_Vec T;
                curve->D1(e ? last : first, E, T);
                if ((e == 1) == links[k].rev) T.Reverse(); // out of the edge
                const TopoDS_Vertex V = stitch.chainEnd(st, e == 0);
                for (int i = 1; i <= stitch.solidFaces.Extent(); ++i) {
                    const TopoDS_Face F = TopoDS::Face(stitch.solidFaces(i));
                    if (F.IsSame(links[k].Fa) || F.IsSame(links[k].Fb)) continue;
                    bool there = false;
                    for (TopExp_Explorer x(F, TopAbs_VERTEX); x.More() && !there; x.Next()) there = x.Current().IsSame(V);
                    const double leans = there ? T.Normalized().Dot(faceNormalAt(F, E)) : 0;
                    if (std::abs(leans) > kHbSquare) across.push_back({F, leans < 0});
                }
                if (across.empty()) return false;
            }
            if (std::all_of(across.begin(), across.end(), [&](const auto& f) { gp_Pnt on; const gp_Vec n = faceNormalAt(f.first, p, &on); return (gp_Vec(on, p).Dot(n) > 0) == f.second; })) return true;
        }
        return false;
    }
    // Past a loose end the face runs on by twice the blend's width, for its end curve to be found on, or as far as its contacts go: an edge may end almost along the face there.
    void findReach() {
        const HbLink& L = links[k];
        reach = 2 * std::max(width(s0, first), width(s1, last));
        over0 = st.overAt(k - 1) >= 0;
        over1 = st.overAt(k + 1) >= 0; // it runs on past the corner there, into the blend beyond it
        for (int e = 0; e < 2; ++e) if (e ? over1 : over0) {
            const HbLink& C = links[(k + (e ? 1 : n - 1)) % n];
            double c0, c1;
            BRep_Tool::Range(C.edge, c0, c1);
            reach = std::max(reach, reach * std::tan(std::abs(C.spine.IsNull() ? c1 - c0 : C.s1 - C.s0) / 2));
        }
        before = (k == 0 && !closed && !b0 && !s0.pinch && !chain.cut[0]) || over0;
        after = (k == n - 1 && !closed && !b1 && !s1.pinch && !chain.cut[1]) || over1;
        reach0 = reach1 = reach;
        for (int e = 0; e < 2; ++e) if (e ? after && !over1 : before && !over0) if (stitch.sheet) {
            st.opening[e] = hbOpeningAt(stitch.e2f, L, e);
            (e ? reach1 : reach0) += st.opening[e].past;
        } else {
            double &r = e ? reach1 : reach0, pace = speed(e ? last : first), most = curve->IsPeriodic() ? (curve->Period() - std::abs(last - first)) * 0.45 * pace : 1e300;
            while (r < most && onItsWay(e ? last + way * r / pace : first - way * r / pace, e)) r += reach;
        }
    }
    std::string sweep(bool& swept) {
        const HbLink& L = links[k];
        Patch& P = st.patch[k];
        const Handle(Geom_Circle) circle = Handle(Geom_Circle)::DownCast(curve->IsKind(STANDARD_TYPE(Geom_TrimmedCurve)) ? Handle(Geom_TrimmedCurve)::DownCast(curve)->BasisCurve() : curve);
        gp_Trsf by;
        by.SetTranslation(gp_Vec(curve->Value(first), curve->Value(last)));
        if (L.straight && alike(s0, s1, by)) { // the same section all along a line
            const double len = curve->Value(first).Distance(curve->Value(last));
            gp_Pnt at; gp_Vec T;
            curve->D1(first, at, T);
            swept = hbSweep(s0.pieces[0], T * way, nullptr, 0, P.S, P.ua, P.ub);
            P.v0 = 0; P.v1 = len;
            P.S.v0 = before ? -reach0 : 0; P.S.v1 = after ? len + reach1 : len;
        } else if (!circle.IsNull() && !st.empty) { // or round a circle
            gp_Ax1 axis = circle->Axis();
            if (L.rev) axis.Reverse();
            const double turn = std::abs(last - first);
            swept = true;
            for (int i = 1; i <= 8 && swept; ++i) {
                HbSection s;
                if (!sectionAtU(first + (last - first) * i / 8, s)) return "no section on a rim";
                by.SetRotation(axis, turn * i / 8);
                swept = alike(s0, s, by);
            }
            if (swept) {
                P.v0 = alone ? 0 : M_PI - turn / 2;
                P.v1 = P.v0 + turn;
                auto on = [&](double by) { return std::min(by / circle->Radius(), (2 * M_PI - turn) * 0.45); };
                P.S.v0 = before ? P.v0 - on(reach0) : P.v0; P.S.v1 = after ? P.v1 + on(reach1) : P.v1;
                swept = hbSweep(s0.pieces[0], gp_Vec(), &axis, P.v0, P.S, P.ua, P.ub);
            }
        }
        return {};
    }
    // Lofted: the sections' poles followed along the edge by one smooth curve each, more sections put in until the
    // face is right between them too. v is the edge's own parameter, in the chain's direction. Each section is one
    // Bezier curve whose end weights are 1, so the face's borders are plain curves through the points on the walls.
    std::string loft() {
        if (st.empty) return "two corners meet on a curved edge";
        if (st.over[k] >= 0) return "a corner tighter than the blend isn't a plain round one";
        const HbLink& L = links[k];
        Patch& P = st.patch[k];
        across = 0;
        P.S.swap = false;
        P.ua = 0; P.ub = 1;
        P.v0 = first * way; P.v1 = last * way;
        const std::vector<double> ts = places();
        std::vector<Row> rows;
        if (Row r; !rowAt((P.v0 + P.v1) / 2, r)) return "a section failed along the edge"; // how many poles they have
        const std::vector<Cut> at = cutsAt(ts);
        for (size_t i = 0; i < ts.size(); ++i) {
            const double t = ts[i];
            Row r;
            if (rowOf(t, at[i], r)) { rows.push_back(r); continue; }
            if (t >= P.v0 && t <= P.v1) return "a section failed along the edge";
            if (t > P.v1) break; // the face runs on as far as its walls do
            rows.clear();
        }
        std::vector<double> was(rows.size(), 1e300); // how far off the last check found the stretch after each
        for (int round = 0;; ++round) {
            if (const std::string why = skin(rows, round); !why.empty()) return why;
            if (L.straight) break;
            const int m = (int)rows.size();
            std::vector<Row> more{rows[0]};
            std::vector<double> off;
            double worst = 0;
            int stops = -1; // past the edge's own ends, the stretch where no ball fits any more or it jumps to another place: the face ends before it
            std::vector<double> between;
            for (int j = 1; j < m; ++j) between.push_back((rows[j - 1].t + rows[j].t) / 2);
            const std::vector<Cut> middles = cutsAt(between);
            for (int j = 1; j < m; ++j) {
                Row r;
                const bool past = !alone && (rows[j - 1].t >= P.v1 || rows[j].t <= P.v0);
                if (!rowOf(between[j - 1], middles[j - 1], r)) { if (past) { stops = j; break; } return "a section failed along the edge"; }
                double d = 0;
                for (int i : {0, across - 1}) d = std::max(d, P.S.Value(i ? 1 : 0, r.t).Distance(gp_Pnt(r.at[4 * i] / r.at[4 * i + 3], r.at[4 * i + 1] / r.at[4 * i + 3], r.at[4 * i + 2] / r.at[4 * i + 3])));
                double mid[4] = {0, 0, 0, 0}; // and the arc's middle: its borders alone can be right long before it is
                for (int i = 0; i < across; ++i) for (int c = 0; c < 4; ++c) mid[c] += r.at[4 * i + c] * (across == 4 && (i == 1 || i == 2) ? 3 : across == 3 && i == 1 ? 2 : 1);
                const double dm = across == 3 || across == 4 ? P.S.Value(0.5, r.t).Distance(gp_Pnt(mid[0] / mid[3], mid[1] / mid[3], mid[2] / mid[3])) : 0;
                if (stitch.debug && dm > kHbSame && dm > d) std::printf("    loft edge %d round %d: middle off %.3g, borders %.3g\n", k, round, dm, d);
                d = std::max(d, dm);
                const bool settled = d <= kHbSolved || (d <= kHbSame / 2 && d > was[j - 1] / 4); // close enough, or down to what the edge's own curve is good for
                if (past && round == 8 && d > kHbSame) { stops = j; break; }
                off.push_back(settled ? 0 : d);
                if (!settled) { more.push_back(r); off.push_back(d); }
                more.push_back(rows[j]);
                if (stitch.debug && round > 5 && !settled) std::printf("    loft round %d: t %.9g..%.9g off %.3g was %.3g, point (%.9g %.9g %.9g)\n", round, rows[j - 1].t, rows[j].t, d, was[j - 1], r.at[0] * 1e3, r.at[1] * 1e3, r.at[2] * 1e3);
                if (!settled) worst = std::max(worst, d);
            }
            if (stops > 0) {
                if (rows[stops].t > P.v1) rows.resize(stops); else rows.erase(rows.begin(), rows.begin() + stops);
                was.assign(rows.size(), 1e300);
                round = -1;
                continue;
            }
            if ((int)more.size() == m) break;
            if (round == 8) { if (worst > kHbSame) return "the blend face can't follow its walls closely enough"; break; }
            rows = more;
            was = off;
        }
        P.S.v0 = rows.front().t; P.S.v1 = rows.back().t;
        if (alone) { // the sections past where it closes only made it smooth there: one lap exactly, as whoever reads its edges' curves takes it to be
            Handle(Geom_BSplineSurface)::DownCast(P.S.S)->Segment(0, 1, P.v0, P.v1);
            P.S.v0 = P.v0; P.S.v1 = P.v1;
        }
        return {};
    }
    // Where along it the first sections are.
    std::vector<double> places() {
        const HbLink& L = links[k];
        const Patch& P = st.patch[k];
        const int inner = L.straight ? 1 : alone ? 16 : 8;
        const double step = (P.v1 - P.v0) / inner;
        std::vector<double> ts;
        auto runOn = [&](double from, double dir, double far2, double total) { // total: with what a contact going on past square adds, at the same spacing
            const int m = L.straight ? 1 : std::max(8, (int)std::ceil(far2 / step));
            std::vector<double> r;
            if (L.straight) r.push_back(from + dir * total);
            else for (int i = 1; i <= m || far2 * (i - 1) / m < total; ++i) r.push_back(from + dir * far2 * i / m);
            return r;
        };
        if (alone) for (int i = 4; i >= 1; --i) ts.push_back(P.v0 - step * i);
        if (before) { std::vector<double> r = runOn(P.v0, -1, reach / speed(first), reach0 / speed(first)); ts.insert(ts.end(), r.rbegin(), r.rend()); }
        for (int i = 0; i <= inner; ++i) if (!(L.straight && ((i == 0 && before) || (i == inner && after)))) ts.push_back(i == inner ? P.v1 : P.v0 + step * i);
        if (after) for (double t : runOn(P.v1, 1, reach / speed(last), reach1 / speed(last))) ts.push_back(t);
        if (alone) for (int i = 1; i <= 4; ++i) ts.push_back(P.v1 + step * i);
        return ts;
    }
    // The surface through the sections.
    std::string skin(std::vector<Row>& rows, int round) {
        Patch& P = st.patch[k];
        const int m = (int)rows.size();
        for (Row& r : rows) if ((int)r.at.size() == 12 && across == 4) raise(r);
        std::vector<double> t, flat;
        for (const Row& r : rows) { t.push_back(r.t); flat.insert(flat.end(), r.at.begin(), r.at.end()); }
        HbThrough h;
        if (!hbThrough(t, flat, 4 * across, h)) { if (stitch.debug) std::printf("    edge %d: %d sections don't loft, round %d\n", k, m, round); return "the blend face couldn't be lofted"; }
        TColgp_Array2OfPnt poles(1, across, 1, m);
        TColStd_Array2OfReal weights(1, across, 1, m);
        for (int j = 0; j < m; ++j) for (int i = 0; i < across; ++i) {
            const double* q = &flat[4 * (j * across + i)];
            if (!(q[3] > 0)) { if (stitch.debug) std::printf("    edge %d: section %d of %d, t %g, pole %d has weight %g\n", k, j, m, rows[j].t, i, q[3]); return "the blend face couldn't be lofted"; }
            poles.SetValue(i + 1, j + 1, gp_Pnt(q[0] / q[3], q[1] / q[3], q[2] / q[3]));
            weights.SetValue(i + 1, j + 1, q[3]);
        }
        TColStd_Array1OfReal ku(1, 2), kv(1, (int)h.knots.size());
        TColStd_Array1OfInteger mu(1, 2), mv(1, (int)h.knots.size());
        ku.SetValue(1, 0); ku.SetValue(2, 1); mu.Init(across);
        for (int i = 0; i < (int)h.knots.size(); ++i) { kv.SetValue(i + 1, h.knots[i]); mv.SetValue(i + 1, h.mults[i]); }
        P.S.S = new Geom_BSplineSurface(poles, weights, ku, kv, mu, mv, across - 1, h.degree);
        return {};
    }
    std::string finish() {
        Patch& P = st.patch[k];
        P.S.u0 = std::min(P.ua, P.ub); P.S.u1 = std::max(P.ua, P.ub);
        P.su0 = P.S.u0; P.su1 = P.S.u1; P.sv0 = P.S.v0; P.sv1 = P.S.v1;
        P.lo = alone || over0 ? P.v0 : P.sv0;
        P.hi = alone || over1 ? P.v1 : P.sv1;
        for (int s = 0; s < 2; ++s) { P.on0[s] = P.lo; P.on1[s] = P.hi; P.run0[s] = over0 ? P.v0 : P.sv0; P.run1[s] = over1 ? P.v1 : P.sv1; }
        P.c[0] = P.S.along(P.ua);
        P.c[1] = P.S.along(P.ub);
        for (int s = 0; s < 2 && !st.empty; ++s) { // all of it within one vertex
            P.point[s] = true;
            for (int i = 1; i <= 4; ++i) P.point[s] = P.point[s] && P.c[s]->Value(P.v0).Distance(P.c[s]->Value(P.v0 + (P.v1 - P.v0) * i / 4)) <= kHbSame;
        }
        if (P.c[0]->Value(P.v0).Distance(start(s0)) > kHbSame || P.c[1]->Value(P.v0).Distance(stop(s0)) > kHbSame || P.c[0]->Value(P.v1).Distance(start(s1)) > kHbSame || P.c[1]->Value(P.v1).Distance(stop(s1)) > kHbSame) return "the blend face doesn't pass its end sections";
        stitch.B.MakeFace(P.face, P.S.S, kHbSame);
        return {};
    }
};

// Round a corner tighter than the blend: where the contacts beside it cross on their wall, and the point all three faces share.
std::string BlendStitch::mitreCorners() {
    for (Strip& st : strips) for (int k = 0; k < (int)st.patch.size(); ++k) {
        const int s = st.over[k], n = (int)st.patch.size();
        if (s < 0) continue;
        Patch &A = st.patch[(k + n - 1) % n], &C = st.patch[k], &D = st.patch[(k + 1) % n];
        const TopoDS_Face F = st.chain->links[(k + n - 1) % n].on[s];
        if (!F.IsSame(st.chain->links[(k + 1) % n].on[s])) return "the blends beside a corner tighter than them lie on different walls";
        const gp_Pnt top = C.c[s]->Value(C.lo);
        double va = 0, vd = 0, u0 = 0, v0 = 0, u1 = 0, v1 = 0;
        if (const std::string err = crossing(A, s, D, s, F, top, va, vd, st.miter[k]); !err.empty()) return err;
        if (!A.S.foot(top, u0, v0) || !D.S.foot(top, u1, v1) || A.S.Value(u0, v0).Distance(top) > kHbSame || D.S.Value(u1, v1).Distance(top) > kHbSame) return "the blends beside a corner tighter than them don't reach its axis";
        st.peak[k] = vertexAt(top);
        A.on1[s] = A.run1[s] = va;
        D.on0[s] = D.run0[s] = vd;
        miters.push_back({&st, k, {D.face, st.miter[k], st.peak[k], s ? A.ub : A.ua, va, u0, v0, D.S.at(s ? D.ub : D.ua, vd), D.S.at(u1, v1), true}});
    }
    return {};
}

// A point two blend faces share: u and v on one, u and v on the other, u counted in blend widths W so all four are lengths.
// How it moves with each of the four, and how far apart the two faces' points are.
void BlendStitch::lookBoth(const HbBand& S1, const HbBand& S2, double W, const double x[4], gp_Vec c[4], gp_Vec& gap) {
    gp_Pnt p, q; gp_Vec pu, pv, qu, qv;
    S1.D1(x[0], x[1], p, pu, pv);
    S2.D1(x[2], x[3], q, qu, qv);
    c[0] = pu / W; c[1] = pv; c[2] = qu / -W; c[3] = -qv;
    gap = gp_Vec(p, q);
}

bool BlendStitch::settleBoth(const HbBand& S1, const HbBand& S2, double W, double z[4], const double row[4]) { // onto both faces, square to `row`
    const double from[4] = {z[0], z[1], z[2], z[3]};
    auto unit = [&](int j) { return j % 2 ? 1.0 : W; };
    HbSettled settled;
    for (int it = 0; it < 40; ++it) {
        gp_Vec c[4], gap;
        lookBoth(S1, S2, W, z, c, gap);
        double m[4][4], x[4], step = 0, moved = 0; // moved: of the point itself. Where a face hardly moves along v, its last digits mean nothing
        x[3] = 0;
        for (int j = 0; j < 4; ++j) { for (int i = 0; i < 3; ++i) m[i][j] = c[j].Coord(i + 1); m[3][j] = row[j]; x[3] += row[j] * (from[j] - z[j]) * unit(j); }
        for (int i = 0; i < 3; ++i) x[i] = gap.Coord(i + 1);
        hbSolve(m, x);
        for (int j = 0; j < 4; ++j) { step = std::max(step, std::abs(x[j])); moved = std::max(moved, std::abs(x[j]) * c[j].Magnitude()); z[j] += x[j] / unit(j); }
        if (!(step < 100 * W)) return false;
        if (settled(moved)) { lookBoth(S1, S2, W, z, c, gap); return gap.Magnitude() <= kHbSolved; }
    }
    return false;
}

bool BlendStitch::alongBoth(const HbBand& S1, const HbBand& S2, double W, const double x[4], double t[4]) { // the way their crossing goes there
    gp_Vec c[4], gap;
    lookBoth(S1, S2, W, x, c, gap);
    auto det = [&](int i, int j, int k) { return c[i].Dot(c[j].Crossed(c[k])); };
    t[0] = det(1, 2, 3); t[1] = -det(0, 2, 3); t[2] = det(0, 1, 3); t[3] = -det(0, 1, 2);
    const double len = std::sqrt(t[0] * t[0] + t[1] * t[1] + t[2] * t[2] + t[3] * t[3]);
    if (len < 1e-150) return false;
    for (int j = 0; j < 4; ++j) t[j] /= len;
    return true;
}

// The line both faces share from one point to another, the way that looks nearer it (sense 1) or the other.
bool BlendStitch::walkBoth(const HbBand& SA, const HbBand& SD, double W, const std::array<double, 4>& from, const std::array<double, 4>& to, double sense, std::vector<std::array<double, 4>>& at) {
    const gp_Pnt end = SA.Value(to[0], to[1]);
    at = {from};
    std::array<double, 4> x = from;
    double way[4], h = W / 32;
    for (int j = 0; j < 4; ++j) way[j] = sense * (to[j] - from[j]) * (j % 2 ? 1 : W * W);
    for (int step = 0; step < 4000; ++step) {
        double t[4], dot = 0;
        if (!alongBoth(SA, SD, W, x.data(), t)) return false;
        for (int j = 0; j < 4; ++j) dot += t[j] * way[j];
        std::array<double, 4> y = x;
        for (int j = 0; j < 4; ++j) { if (dot < 0) t[j] = -t[j]; y[j] += t[j] * h / (j % 2 ? 1 : W); }
        if (!settleBoth(SA, SD, W, y.data(), t)) { if ((h /= 2) < 1e-6 * W) return false; continue; }
        const gp_Pnt here = SA.Value(x[0], x[1]);
        if (here.Distance(end) <= 1.5 * here.Distance(SA.Value(y[0], y[1]))) { at.push_back(to); return true; }
        if (y[0] < SA.u0 || y[0] > SA.u1 || y[1] < SA.v0 || y[1] > SA.v1 || y[2] < SD.u0 || y[2] > SD.u1 || y[3] < SD.v0 || y[3] > SD.v1) return false;
        x = y;
        at.push_back(x);
        std::copy(t, t + 4, way);
    }
    return false;
}

// The point three blend faces share, from one near it: u and v on each.
bool BlendStitch::meetThree(const HbBand& S1, const HbBand& S2, const HbBand& S3, double W, double x[6]) {
    HbSettled settled;
    for (int it = 0; it < 60; ++it) {
        gp_Vec c[4], d[4], gap, gap2;
        const double y[4] = {x[0], x[1], x[4], x[5]};
        lookBoth(S1, S2, W, x, c, gap);
        lookBoth(S1, S3, W, y, d, gap2);
        double m[6][6] = {}, z[6], step = 0, moved = 0;
        for (int i = 0; i < 3; ++i) {
            for (int j = 0; j < 4; ++j) { m[i][j] = c[j].Coord(i + 1); m[3 + i][j < 2 ? j : j + 2] = d[j].Coord(i + 1); }
            z[i] = gap.Coord(i + 1);
            z[3 + i] = gap2.Coord(i + 1);
        }
        hbSolve(m, z);
        for (int j = 0; j < 6; ++j) { step = std::max(step, std::abs(z[j])); moved = std::max(moved, std::abs(z[j]) * (j < 4 ? c[j] : d[j - 2]).Magnitude()); x[j] += j % 2 ? z[j] : z[j] / W; }
        if (!(step < 100 * W)) return false;
        if (settled(moved)) return S1.Value(x[0], x[1]).Distance(S2.Value(x[2], x[3])) <= kHbSolved && S1.Value(x[0], x[1]).Distance(S3.Value(x[4], x[5])) <= kHbSolved;
    }
    return false;
}

// The way it goes from where two contacts cross on a wall, into both blends (in: which way their u goes in). Both touch the wall there, so
// they cross two ways: as far from the one contact as from the other, on their inner sides, or on the outer side of one.
bool BlendStitch::inFromWall(const HbBand& S1, const HbBand& S2, double W, const double x[4], const double in[4], double t[4]) {
    gp_Pnt p; gp_Vec u[2], v[2], off[2];
    S1.D1(x[0], x[1], p, u[0], v[0]);
    S2.D1(x[2], x[3], p, u[1], v[1]);
    for (int i = 0; i < 2; ++i) {
        u[i] *= in[2 * i] / W; // a length, as v is
        off[i] = u[i] - v[i] * (u[i].Dot(v[i]) / v[i].SquareMagnitude());
        if (!(off[i].Magnitude() > 1e-300)) return false;
    }
    const gp_Vec way = off[0].Normalized() + off[1].Normalized();
    double len = 0;
    for (int i = 0; i < 2; ++i) {
        const double a = way.Dot(off[i]) / off[i].SquareMagnitude();
        t[2 * i] = a * in[2 * i];
        t[2 * i + 1] = (way - u[i] * a).Dot(v[i]) / v[i].SquareMagnitude();
        len += t[2 * i] * t[2 * i] + t[2 * i + 1] * t[2 * i + 1];
    }
    if (!(len > 1e-300)) return false; // straight on into each other
    for (int j = 0; j < 4; ++j) t[j] /= std::sqrt(len);
    return true;
}

// Where across a joint a corner's face stops running back, between the contact on side s, where it does, and the other: beside it, along
// the joint, the blend G it joins runs on forward. A section moves as a rigid arc, so between such ends it changes once.
bool BlendStitch::turnsBackAt(const Patch& O, double ov, const Patch& G, double gv, int s, double& u) {
    auto forward = [&](double at) {
        gp_Pnt p; gp_Vec ou, vo, gu, vg;
        O.S.D1(at, ov, p, ou, vo);
        G.S.D1(at, gv, p, gu, vg);
        return ou.Crossed(vo).Dot(gu.Crossed(vg)) * ou.Dot(gu) > 0;
    };
    double back = s ? O.ub : O.ua, on = s ? O.ua : O.ub;
    if (forward(back) || !forward(on)) return false;
    for (;;) { // down to two numbers with none between
        u = (back + on) / 2;
        if (u == back || u == on) return true;
        (forward(u) ? on : back) = u;
    }
}

// Where the ball's own way is followed, round a corner tighter than it one contact turns back on itself: the blends on
// either side (A before it, D after it) cross there. From where their contacts cross on that wall, the line they share goes in across the
// blend, onto the corner's own face O at a joint. From there O and the blend that runs on share a line, which ends on the corner's other wall,
// that then cuts the blend off, or at the joint between the two, where O stops running back. Where O still runs back at the joint the first
// line comes to, all three meet before it, and O shares a line with each of the two. Which it is shows in where O runs back.
// Followed step by step, each point exact: a point on one face = a point on the other.
class BlendStitch::CornerFold {
public:
    CornerFold(BlendStitch& stitch, Strip& st, int o, int s)
        : stitch(stitch), st(st), o(o), s(s), a((o + (int)st.patch.size() - 1) % (int)st.patch.size()), d((o + 1) % (int)st.patch.size()), O(st.patch[o]), A(st.patch[a]), D(st.patch[d]), in((s ? -1 : 1) * (O.ub > O.ua ? 1 : -1)) { fold.o = o; fold.s = s; }
    std::string run() {
        if (const std::string why = start(); !why.empty()) return why;
        if (const std::string why = follow(); !why.empty()) return why;
        record();
        return {};
    }

private:
    struct At { int k[2]; double x[4]; }; // a point on both: which patches, u and v on each
    static constexpr const char* lost = "the blend is too large for a corner it turns";
    BlendStitch& stitch;
    Strip& st;
    const int o, s, a, d;
    Patch &O, &A, &D;
    const double in; // which way u goes in from the contact that turns back
    double W = 0;    // the blend's width, so both parameters are lengths
    double va = 0, vd = 0;
    At z{}, joint{};       // where it is; and the point A and D share where their line ends
    double onO[2] = {0, 0}; // that point on O
    Strip::Fold fold;

    std::string start() {
        if (!st.chain->links[a].on[s].IsSame(st.chain->links[d].on[s])) return "the blends beside a corner tighter than them lie on different walls";
        const double vm = (O.lo + O.hi) / 2;
        W = O.c[0]->Value(vm).Distance(O.c[1]->Value(vm));
        if (const std::string err = stitch.crossing(A, s, D, s, st.chain->links[a].on[s], O.c[s]->Value(vm), va, vd, st.miter[o]); !err.empty()) return err;
        if (va < A.lo || va > A.hi || vd < D.lo || vd > D.hi) return lost;
        z = {{a, d}, {s ? A.ub : A.ua, va, s ? D.ub : D.ua, vd}};
        return {};
    }
    std::string follow() {
        double way[4] = {(s ? -1.0 : 1.0) * (A.ub > A.ua ? 1 : -1), 0, (s ? -1.0 : 1.0) * (D.ub > D.ua ? 1 : -1), 0}, h = W / 32;
        bool met = false;
        for (int step = 0; step < 1000; ++step) {
            const HbBand &S1 = st.patch[z.k[0]].S, &S2 = st.patch[z.k[1]].S;
            double t[4];
            if (step == 0) { if (!inFromWall(S1, S2, W, z.x, way, t)) return lost; }
            else {
                if (!stitch.alongBoth(S1, S2, W, z.x, t)) return lost;
                double dot = 0;
                for (int j = 0; j < 4; ++j) dot += t[j] * way[j];
                if (dot < 0) for (double& q : t) q = -q;
            }
            At to = z;
            for (int j = 0; j < 4; ++j) to.x[j] += t[j] * h / (j % 2 ? 1.0 : W);
            if (!stitch.settleBoth(S1, S2, W, to.x, t)) { if ((h /= 2) < 1e-6 * W) return lost; continue; }
            // The first limit passed on the way: a face's joint with the corner's, or the corner's far contact.
            int which = -1;
            double least = 1, limit = 0;
            for (int j = 0; j < 4; ++j) {
                const Patch& P = st.patch[z.k[j / 2]];
                if (j % 2 && z.k[j / 2] == o) continue;
                const double at = j % 2 ? (j == 1 ? P.hi : P.lo) : (s ? P.ua : P.ub), part = (at - z.x[j]) / (to.x[j] - z.x[j]);
                if (part > 0 && part <= least) { least = part; which = j; limit = at; }
            }
            if (which >= 0) {
                At on = z;
                for (int j = 0; j < 4; ++j) on.x[j] += (to.x[j] - z.x[j]) * least;
                on.x[which] = limit;
                double row[4] = {0, 0, 0, 0};
                row[which] = 1;
                if (!stitch.settleBoth(S1, S2, W, on.x, row)) return lost;
                z = on;
                if (which % 2 == 0) return z.k[which / 2] == o ? std::string() : lost; // on the other wall
                if (met) return lost;
                met = true;
                if (const std::string why = ontoCorner(which / 2); !why.empty() || fold.inside) return why;
            } else z = to;
            std::copy(t, t + 4, way);
            h = std::min(1.5 * h, W / 32);
        }
        return lost;
    }
    // At its joint with the blend `side` of the two: onto the corner's face, and whether it ends inside.
    std::string ontoCorner(int side) {
        const double ov[2] = {O.lo, O.hi}, gv[2] = {A.hi, D.lo}; // the two joints, on O and on the blend beside it
        const Patch* const by[2] = {&A, &D};
        const int far2 = 1 - side; // the joint with the blend that runs on
        const char* const uneven = "two faces beside a corner don't run across at one pace";
        auto even = [&](int e, double u) { return O.S.Value(u, ov[e]).Distance(by[e]->S.Value(u, gv[e])) <= kHbSolved; };
        joint = z;
        fold.atStart = side == 1;
        fold.u[side] = onO[0] = z.x[2 * side];
        onO[1] = ov[side];
        if (!even(side, onO[0])) return uneven;
        z.k[side] = o;
        z.x[2 * side + 1] = ov[side];
        double back[2];
        bool turns[2];
        for (int e = 0; e < 2; ++e) turns[e] = turnsBackAt(O, ov[e], *by[e], gv[e], s, back[e]);
        if (!turns[far2]) return {};
        fold.inside = true;
        fold.u[far2] = back[far2];
        if (!even(far2, back[far2])) return uneven;
        if (!turns[side] || (back[side] - onO[0]) * in <= 0) return {};
        // O still runs back there: the three meet before it.
        fold.u[side] = back[side];
        if (!even(side, back[side])) return uneven;
        double x[6] = {joint.x[0], joint.x[1], joint.x[2], joint.x[3], (back[0] + back[1]) / 2, (O.lo + O.hi) / 2};
        if (!meetThree(A.S, D.S, O.S, W, x) || x[5] < O.lo || x[5] > O.hi || x[1] > A.hi || x[3] < D.lo) return lost;
        std::copy(x, x + 4, joint.x);
        onO[0] = x[4];
        onO[1] = x[5];
        return {};
    }
    void record() {
        const int g = fold.atStart ? 0 : 1; // the one that runs on, in the two points
        Patch &G = g ? D : A, &N = g ? A : D;
        const Patch* const by[2] = {&A, &D};
        const double ov[2] = {O.lo, O.hi}, gv[2] = {A.hi, D.lo};
        fold.on = g ? d : a;
        st.over[o] = s;
        st.peak[o] = fold.tip[0] = fold.tip[1] = stitch.vertexAt(G.S.Value(joint.x[2 * g], joint.x[2 * g + 1]));
        const double x0[4] = {s ? A.ub : A.ua, va, s ? D.ub : D.ua, vd}; // where their contacts cross
        if (!st.miter[o].IsSame(st.peak[o])) fold.ridge = {N.face, st.miter[o], st.peak[o], x0[2 * g], x0[2 * g + 1], joint.x[2 * g], joint.x[2 * g + 1], N.S.at(x0[2 - 2 * g], x0[3 - 2 * g]), N.S.at(joint.x[2 - 2 * g], joint.x[3 - 2 * g]), true};
        // Followed along the corner's own face, not across it: the joint it may end at is on both faces too, so at one place across there are two answers.
        auto line = [&](int e, const double onG[2], const double end[2], const TopoDS_Vertex& at) {
            fold.crease[e] = {by[e]->face, st.peak[o], at, onO[1], onO[0], end[1], end[0], by[e]->S.at(joint.x[2 * e], joint.x[2 * e + 1]), by[e]->S.at(onG[0], onG[1]), true};
        };
        if (fold.inside) {
            for (int e = 0; e < 2; ++e) {
                const double onG[2] = {fold.u[e], gv[e]}, end[2] = {fold.u[e], ov[e]};
                fold.tip[e] = stitch.vertexAt(O.S.Value(end[0], end[1]));
                if (!fold.tip[e].IsSame(st.peak[o])) line(e, onG, end, fold.tip[e]);
            }
        } else {
            fold.foot = stitch.vertexAt(G.S.Value(z.x[2 * g], z.x[2 * g + 1]));
            line(g, z.x + 2 * g, z.x + 2 - 2 * g, fold.foot);
            fold.cut = {st.chain->links[o].on[1 - s], TopoDS_Vertex(), fold.foot, s ? G.ua : G.ub, gv[g], z.x[2 * g], z.x[2 * g + 1], stitch.nowhere, stitch.nowhere};
            (g ? O.on1 : O.on0)[1 - s] = (g ? O.run1 : O.run0)[1 - s] = z.x[3 - 2 * g];
        }
        A.on1[s] = A.run1[s] = va;
        D.on0[s] = D.run0[s] = vd;
        if (stitch.debug) {
            std::printf("    corner %d tighter than the blend:", o);
            for (const TopoDS_Vertex& v : {st.miter[o], st.peak[o], fold.foot, fold.tip[0], fold.tip[1]}) if (!v.IsNull()) { const gp_Pnt q = BRep_Tool::Pnt(v); std::printf(" (%.6g %.6g %.6g)", q.X() * 1e3, q.Y() * 1e3, q.Z() * 1e3); }
            std::printf("%s\n", fold.inside ? ", inside" : "");
        }
        st.folds.push_back(fold);
    }
};

// The corners the blends beside cross at: which contacts turn back.
std::string BlendStitch::foldCorners() {
    for (Strip& st : strips) for (int s = 0; s < 2 && st.chain->led(); ++s) {
        const int n = (int)st.patch.size();
        std::vector<bool> turned(n, false); // which patches' contacts run back: it turns at every joint on one wall where the direction flips (from one wall to the next it may turn by any angle), and goes forward for most of the way
        double forward = 0, backward = 0;
        for (int k = 0; k < n; ++k) {
            const Patch& P = st.patch[k];
            gp_Pnt p; gp_Vec before, after;
            if (k > 0) { st.patch[k - 1].c[s]->D1(st.patch[k - 1].hi, p, before); P.c[s]->D1(P.lo, p, after); turned[k] = !P.point[s] && turned[k - 1] != (before.Dot(after) < 0 && !st.patch[k - 1].point[s] && st.chain->links[k - 1].on[s].IsSame(st.chain->links[k].on[s])); }
            (turned[k] ? backward : forward) += P.c[s]->Value(P.lo).Distance(P.c[s]->Value(P.hi));
        }
        if (backward > forward) turned.flip();
        for (int o = 0; o < n; ++o) {
            if (!turned[o]) continue;
            if (!st.chain->closed && (o == 0 || o == n - 1)) return "a blend is larger than the corner it ends on";
            if (turned[(o + n - 1) % n] || turned[(o + 1) % n] || st.over[o] >= 0 || st.overAt(o - 1) >= 0) return "corners side by side are all tighter than the blend";
            if (const std::string why = CornerFold(*this, st, o, s).run(); !why.empty()) return why;
        }
    }
    for (const Strip& st : strips) for (const Patch& P : st.patch) for (int s = 0; s < 2; ++s) if (!st.empty && !(P.on1[s] > P.on0[s])) return "the blends round a face are larger than it";
    return {};
}

// The corners: where each contact stops, and the end curves two crossing blends share.
// Where a corner's blends meet: how far each one's contacts go there, and the curves its ends are still to be cut along.
class BlendStitch::CornerMeet {
public:
    CornerMeet(BlendStitch& stitch, size_t i) : stitch(stitch), i(i), c(stitch.corners[i]), b(stitch.balls[i]), V(BRep_Tool::Pnt(c.at)) {}
    std::string run() {
        if (!c.flat && !c.meet) return c.two() ? two() : onBall();
        if (const std::string why = onWalls(); !why.empty()) return why;
        return c.meet ? three() : flat();
    }

private:
    Patch& patchOf(const std::pair<int, int>& e) { return e.second ? stitch.strips[e.first].patch.back() : stitch.strips[e.first].patch.front(); }
    const HbLink& linkOf(const std::pair<int, int>& e) { return e.second ? stitch.chains[e.first].links.back() : stitch.chains[e.first].links.front(); }
    struct Meet { TopoDS_Vertex at; double u[2] = {0, 0}, v[2] = {0, 0}; int longer = -1; Piece more; }; // u, v: the curve's end on each; more: the longer one's border on the other's face
    Stop& stopOf(int k, int s) { return stitch.strips[of[k].first].stop[of[k].second][s]; }
    std::string meetOn(const TopoDS_Face& G, int s0, int s1, const gp_Pnt& near2, Meet& m) {
        const int s[2] = {s0, s1};
        if (std::string err = stitch.crossing(*P2[0], s0, *P2[1], s1, G, near2, m.v[0], m.v[1], m.at); !err.empty()) return err;
        for (int k = 0; k < 2; ++k) { m.u[k] = s[k] ? P2[k]->ub : P2[k]->ua; stopOf(k, s[k]) = {true, m.v[k], m.at, {}, 0, {}}; }
        return {};
    }
    // Where the contact on side s of blend k, on the face G, crosses its edge e: how far from the corner, or 1e300 where it doesn't.
    double overBorder(int k, int s, const TopoDS_Face& G, const TopoDS_Edge& e, double& v, double& w) {
        double f, l, least = 1e300;
        const Handle(Geom_Curve) ec = BRep_Tool::Curve(e, f, l);
        const Handle(Geom2d_Curve) ep = BRep_Tool::CurveOnSurface(e, G, f, l), pc = hbOnSurface(P2[k]->c[s], P2[k]->sv0, P2[k]->sv1, BRep_Tool::Surface(G));
        if (ep.IsNull() || pc.IsNull()) return least;
        for (const auto& [a, b] : hbCrossings(pc, ep, f, l, BRep_Tool::Surface(G))) if (const double d = ec->Value(b).Distance(V); d < least) { least = d; v = stitch.inUse(*P2[k], a); w = b; }
        return least;
    }
    std::string meetBetween(const TopoDS_Face& G0, const TopoDS_Face& G1, const TopoDS_Edge& known, int s0, int s1, Meet& m) {
        const TopoDS_Face on[2] = {G0, G1};
        const int s[2] = {s0, s1};
        TopoDS_Edge edge; // of those between the two faces, the one a contact crosses nearest the corner
        double v[2] = {0, 0}, w[2] = {0, 0}, best = 1e300;
        bool reach[2] = {false, false};
        const bool given = !known.IsNull() && !stitch.across(known, G0).IsNull() && stitch.across(known, G0).IsSame(G1);
        for (TopExp_Explorer x(G0, TopAbs_EDGE); x.More(); x.Next()) {
            const TopoDS_Edge e = TopoDS::Edge(x.Current());
            const TopoDS_Face G = stitch.across(e, G0);
            if (given ? !e.IsSame(known) : G.IsNull() || !G.IsSame(G1) || stitch.isChainEdge(e)) continue;
            double v1[2] = {0, 0}, w1[2] = {0, 0}, least = 1e300;
            bool r1[2] = {false, false};
            for (int k = 0; k < 2; ++k) { const double mine = overBorder(k, s[k], on[k], e, v1[k], w1[k]); r1[k] = mine < 1e299; least = std::min(least, mine); }
            if (least >= best) continue;
            best = least;
            edge = e;
            for (int k = 0; k < 2; ++k) { v[k] = v1[k]; w[k] = w1[k]; reach[k] = r1[k]; }
        }
        if (edge.IsNull()) return "a blend at a corner doesn't reach the edge between the walls (too large?)";
        double f, l;
        const Handle(Geom_Curve) ec = BRep_Tool::Curve(edge, f, l);
        if (reach[0] && reach[1] && ec->Value(w[0]).Distance(ec->Value(w[1])) <= kHbSame) { // both at the same height: one curve, to that point
            m.at = stitch.pointOn(edge, w[0]);
            for (int k = 0; k < 2; ++k) { m.u[k] = s[k] ? P2[k]->ub : P2[k]->ua; m.v[k] = v[k]; stopOf(k, s[k]) = {true, v[k], m.at, edge, w[0], edge}; }
            return {};
        }
        for (int d = 0; d < 2; ++d) { // the longer one is that whose face the other's contact runs into
            const Patch &D = *P2[d], &T = *P2[1 - d];
            const int st = s[1 - d];
            if (!reach[d]) continue;
            double from = v[1 - d], tv = 0, u = 0, dv = 0;
            if (!reach[1 - d]) {
                GeomAPI_ProjectPointOnCurve pr(D.c[s[d]]->Value(v[d]), T.c[st], T.sv0, T.sv1);
                if (pr.NbPoints() == 0) continue;
                from = pr.LowerDistanceParameter();
            }
            bool met = false;
            for (int way = 0; way < 2 && !met; ++way) { // from the nearest point; or, where the longer one is level with its wall, from its middle
                tv = from;
                if (way == 0 && !D.S.foot(T.c[st]->Value(tv), u, dv)) continue;
                if (way == 1) { u = (D.ua + D.ub) / 2; dv = v[d]; }
                met = stitch.meet(T.c[st], D.S, tv, u, dv) && u >= D.su0 && u <= D.su1 && dv >= D.sv0 && dv <= D.sv1 && tv >= T.sv0 && tv <= T.sv1;
            }
            if (!met) continue;
            m.at = stitch.vertexAt(D.S.Value(u, dv));
            m.longer = d;
            m.u[d] = u; m.v[d] = dv;
            m.u[1 - d] = st ? T.ub : T.ua; m.v[1 - d] = tv;
            const TopoDS_Vertex end = stitch.pointOn(edge, w[d]);
            stopOf(d, s[d]) = {true, v[d], end, edge, w[d], edge};
            stopOf(1 - d, st) = {true, tv, m.at, {}, 0, edge};
            m.more = {on[1 - d], m.at, end, u, dv, s[d] ? D.ub : D.ua, v[d], stitch.nowhere, stitch.uvOn(edge, on[1 - d], w[d])};
            return {};
        }
        return "two blends of different heights don't meet at a corner";
    }
    BlendStitch& stitch;
    const size_t i;
    const HbCorner& c;
    Ball& b;
    const gp_Pnt V;
    std::vector<std::array<std::pair<std::pair<int, int>, int>, 2>> on; // for each wall, the two ends there and their sides on it
    std::pair<int, int> of[2];                                          // where only two meet: those, and their faces
    const Patch* P2[2] = {nullptr, nullptr};

    // Each wall's two contacts cross there.
    std::string onWalls() {
        for (auto& [F, J] : b.foot) {
            std::vector<std::pair<std::pair<int, int>, int>> two;
            for (const auto& e : c.ends) for (int s = 0; s < 2; ++s) if (F.IsSame(linkOf(e).on[s])) two.push_back({e, s});
            if (two.size() != 2) return "a face at a corner of blends doesn't have two of them";
            on.push_back({two[0], two[1]});
            double v[2] = {0, 0};
            if (const std::string err = stitch.crossing(patchOf(two[0].first), two[0].second, patchOf(two[1].first), two[1].second, F, V, v[0], v[1], J); !err.empty()) return err;
            for (int k = 0; k < 2; ++k) stitch.strips[two[k].first.first].stop[two[k].first.second][two[k].second] = {true, v[k], J, {}, 0, {}};
        }
        return {};
    }
    // Three that are not round: the point on all three, by Newton from the middle of each, and the lines from there.
    std::string three() {
        if (c.ends.size() != 3) return "more than three blends that aren't round meet at a corner";
        const Patch* P[3];
        double at[6];
        for (int r = 0; r < 3; ++r) {
            P[r] = &patchOf(c.ends[r]);
            const auto& stop = stitch.strips[c.ends[r].first].stop[c.ends[r].second];
            if (!stop[0].set || !stop[1].set) return "a blend doesn't reach the corner";
            at[2 * r] = (P[r]->ua + P[r]->ub) / 2;
            at[2 * r + 1] = (stop[0].v + stop[1].v) / 2;
        }
        bool met = false;
        gp_Pnt p[3];
        for (int it = 0; it < 60 && !met; ++it) {
            gp_Vec du[3], dv[3];
            for (int r = 0; r < 3; ++r) P[r]->S.D1(at[2 * r], at[2 * r + 1], p[r], du[r], dv[r]);
            double q[6][6] = {}, x[6], step = 0;
            for (int k = 0; k < 6; ++k) {
                const int r = 1 + k / 3, d = 1 + k % 3; // the first and blend r, along axis d
                q[k][0] = du[0].Coord(d); q[k][1] = dv[0].Coord(d);
                q[k][2 * r] = -du[r].Coord(d); q[k][2 * r + 1] = -dv[r].Coord(d);
                x[k] = p[r].Coord(d) - p[0].Coord(d);
            }
            hbSolve(q, x);
            for (int k = 0; k < 6; ++k) { at[k] += x[k]; step = std::max(step, std::abs(x[k]) * (k % 2 ? dv : du)[k / 2].Magnitude()); }
            if (!(step < 1e300)) break;
            met = step <= 1e-14;
        }
        for (int r = 0; r < 3; ++r) met = met && at[2 * r] > P[r]->su0 && at[2 * r] < P[r]->su1 && at[2 * r + 1] > P[r]->sv0 && at[2 * r + 1] < P[r]->sv1;
        if (!met) return "three blends don't meet at one point at a corner (too large?)";
        const TopoDS_Vertex M = stitch.vertexAt(p[0]);
        for (size_t w = 0; w < on.size(); ++w) if (const std::string why = lineToWall(w, P, at, M); !why.empty()) return why;
        return {};
    }
    // To a wall, the line its two blends share, walked from that point: at the wall they only touch.
    std::string lineToWall(size_t w, const Patch* const (&P)[3], const double (&at)[6], const TopoDS_Vertex& M) {
        const auto& [A, sa] = on[w][0];
        const auto& [D, sd] = on[w][1];
        const int a = int(std::find(c.ends.begin(), c.ends.end(), A) - c.ends.begin()), d = int(std::find(c.ends.begin(), c.ends.end(), D) - c.ends.begin());
        const HbBand &SA = P[a]->S, &SD = P[d]->S;
        const std::array<double, 4> tip{at[2 * a], at[2 * a + 1], at[2 * d], at[2 * d + 1]};
        const std::array<double, 4> foot{sa ? P[a]->ub : P[a]->ua, stitch.strips[A.first].stop[A.second][sa].v, sd ? P[d]->ub : P[d]->ua, stitch.strips[D.first].stop[D.second][sd].v};
        const double W = P[a]->c[0]->Value(foot[1]).Distance(P[a]->c[1]->Value(foot[1]));
        Crease line{A.first, D.first, {}, M, b.foot[w].second, {}, A.second ? (int)stitch.strips[A.first].patch.size() - 1 : 0, D.second ? (int)stitch.strips[D.first].patch.size() - 1 : 0, A.second, D.second};
        for (double sense : {1.0, -1.0}) { // the way that looks nearer the wall, then the other
            if (stitch.walkBoth(SA, SD, W, tip, foot, sense, line.at)) break;
            line.at.clear();
        }
        if (line.at.empty()) return "two blends at a corner share no line down to their wall";
        stitch.creases.push_back(line);
        return {};
    }
    std::string flat() {
        const gp_Pnt o = BRep_Tool::Pnt(b.foot[0].second);
        gp_Vec up = gp_Vec(o, BRep_Tool::Pnt(b.foot[1].second)).Crossed(gp_Vec(o, BRep_Tool::Pnt(b.foot[2].second)));
        if (up.Magnitude() < 1e-300) return "a corner of chamfers has no width";
        up.Normalize();
        for (const auto& [F, J] : b.foot) if (std::abs(gp_Vec(o, BRep_Tool::Pnt(J)).Dot(up)) > kHbSame) return "a corner of more than three chamfers isn't flat";
        if (up.Dot(gp_Vec(o, V)) < 0) up.Reverse(); // out of a ridge
        stitch.B.MakeFace(b.face, new Geom_Plane(o, gp_Dir(up)), kHbSame);
        for (const auto& e : c.ends) {
            const Patch& P = patchOf(e);
            const Stop &f = stitch.strips[e.first].stop[e.second][0], &l = stitch.strips[e.first].stop[e.second][1];
            if (!f.set || !l.set) return "a chamfer doesn't reach the corner";
            stitch.strips[e.first].end[e.second].push_back({b.face, f.at, l.at, P.ua, f.v, P.ub, l.v, stitch.nowhere, stitch.nowhere});
        }
        return {};
    }
    std::string onBall() {
        for (const auto& e : c.ends) {
            const Patch& P = patchOf(e);
            const double v = e.second ? P.hi : P.lo;
            for (int s = 0; s < 2; ++s) for (auto& [F, V] : stitch.balls[i].foot) if (F.IsSame(linkOf(e).on[s])) {
                const gp_Pnt p = P.c[s]->Value(v);
                if (V.IsNull()) V = stitch.vertexAt(p);
                if (BRep_Tool::Pnt(V).Distance(p) > kHbSame) return "two blends don't touch the ball at a corner at one point";
                stitch.strips[e.first].stop[e.second][s] = {true, v, V, {}, 0, {}};
            }
            if (!stitch.strips[e.first].stop[e.second][0].set || !stitch.strips[e.first].stop[e.second][1].set) return "a blend doesn't reach the ball at a corner";
        }
        return {};
    }
    // The curve the two share ends, on either side, where their contacts cross if both end on one face there. If they end on
    // two (another wall each, a round running on smoothly from it, or the face past a wall lower than the blend), it ends at
    // the edge between those: right on it, or one blend goes on past the other's contact, along that one's face, up to it. With
    // more faces between their walls, it ends on one of those (lineEnds).
    std::string two() {
        for (int k = 0; k < 2; ++k) { of[k] = c.ends[k]; P2[k] = &patchOf(of[k]); }
        Meet m[2];
        for (int w = 0; w < 2; ++w) if (const HbRound& way = c.round[w]; !way.open && way.edges.size() < 2) if (const std::string err = way.edges.empty() ? onWall(way, m[w]) : overEdge(way, m[w]); !err.empty()) return err;
        if (const std::string err = lineEnds(m); !err.empty()) return err;
        const Meet &here = m[0], &there = m[1];
        const int own = there.longer >= 0 ? there.longer : here.longer >= 0 ? here.longer : 0; // the one the curve is solved on
        auto put = [&](int k, const Piece& p) { stitch.strips[of[k].first].end[of[k].second].push_back(p); };
        if (here.longer >= 0) { Piece p = here.more; std::swap(p.from, p.to); std::swap(p.u0, p.u1); std::swap(p.v0, p.v1); std::swap(p.a, p.b); put(here.longer, p); }
        put(own, {P2[1 - own]->face, here.at, there.at, here.u[own], here.v[own], there.u[own], there.v[own], P2[1 - own]->S.at(here.u[1 - own], here.v[1 - own]), P2[1 - own]->S.at(there.u[1 - own], there.v[1 - own]), true});
        if (there.longer >= 0) put(there.longer, there.more);
        return {};
    }
    // The face a contact is on at the corner: its wall, or the one past it.
    const TopoDS_Face& wallOf(int k, int s) { return linkOf(of[k]).wall(s); }
    std::string onWall(const HbRound& way, Meet& m) { // on the wall they share
        const int (&s)[2] = way.side;
        const TopoDS_Face &FA = wallOf(0, s[0]), &FB = wallOf(1, s[1]);
        if (const std::string err = FA.IsSame(FB) ? meetOn(FA, s[0], s[1], V, m) : meetBetween(FA, FB, {}, s[0], s[1], m); !err.empty()) {
            stitch.unmet[i] = err;
            m = Meet();
            for (int k = 0; k < 2; ++k) { m.u[k] = s[k] ? P2[k]->ub : P2[k]->ua; m.v[k] = of[k].second ? P2[k]->v1 : P2[k]->v0; stopOf(k, s[k]) = {true, m.v[k], TopoDS_Vertex(), {}, 0, {}}; }
        }
        return {};
    }
    std::string overEdge(const HbRound& way, Meet& m) { // on two walls, one edge between them
        const int (&s)[2] = way.side;
        const HbLink &LA = linkOf(of[0]), &LB = linkOf(of[1]);
        const TopoDS_Face &HA = LA.past[s[0]], &HB2 = LB.past[s[1]];
        if (!HA.IsNull() && !HB2.IsNull() && HA.IsSame(HB2)) { // past the edge between their walls; at its far end, as far as can be told: that end, below
            TopoDS_Vertex g0, g1;
            TopExp::Vertices(way.edges[0], g0, g1);
            const gp_Pnt far2 = BRep_Tool::Pnt(g0.IsSame(c.at) ? g1 : g0);
            if (const std::string err = meetOn(HA, s[0], s[1], far2, m); !err.empty()) return err;
            if (BRep_Tool::Pnt(m.at).Distance(far2) > kHbSame) return {};
            m = Meet();
        }
        const bool apart = HA.IsNull() != HB2.IsNull();
        return meetBetween(apart && !HA.IsNull() ? HA : LA.on[s[0]], apart && !HB2.IsNull() ? HB2 : LB.on[s[1]], way.edges[0], s[0], s[1], m);
    }

    // With more than one edge between two walls, or a sheet's opening, the line the blends share is followed from its middle (on a wall they
    // share the two only touch, and it goes no one way) out to the first of what it can end on there: a face between them, the plane that
    // cuts both across the opening, or the contact of one of them, where the other goes on along its wall. From there each blend's end
    // goes back across those faces to its own contact (closeEnds).
    using Shared = std::array<double, 4>; // a point both have: u and v on the one, u and v on the other
    struct Beyond { double way = 0; TopoDS_Face G; int contact = -1; bool open = false; }; // a face (way: 1 where its normal looks out over it), or whose contact
    double edgeOf(int k, int s) { return s ? P2[k]->ub : P2[k]->ua; }
    double past(const Beyond& b, const HbRound& way, const Shared& x) { // how far past it, in lengths or widths
        if (b.contact >= 0) { const double edge = edgeOf(b.contact, way.side[b.contact]), far2 = edgeOf(b.contact, 1 - way.side[b.contact]); return (x[2 * b.contact] - edge) / (edge - far2); }
        gp_Pnt on;
        const gp_Pnt at = P2[0]->S.Value(x[0], x[1]);
        const gp_Vec n = faceNormalAt(b.G, at, &on);
        return gp_Vec(on, at).Dot(n) * b.way;
    }
    bool inRange(const Shared& x) { for (int k = 0; k < 2; ++k) if (x[2 * k + 1] < P2[k]->sv0 || x[2 * k + 1] > P2[k]->sv1) return false; return true; }
    std::string standsThere(const HbRound& way, std::vector<Beyond>& out) {
        for (int k = 0; k < 2; ++k) { Beyond b; b.contact = k; out.push_back(b); }
        if (!way.open) { for (const TopoDS_Face& G : way.faces) out.push_back({c.ridge ? 1.0 : -1.0, G}); return {}; }
        gp_Pnt p[2];
        const bool leaves[2] = {atBorder(way, 0, p[0]), atBorder(way, 1, p[1])};
        if (!leaves[0] && !leaves[1]) return "two blends at a sheet's open corner don't reach its border (too large?)";
        if (!leaves[0] || !leaves[1]) return {}; // the one covers the other's contact: the line ends on that
        Beyond b;
        b.G = stitch.openPlane(way.edges.front(), way.edges.back(), V, p[0], p[1]);
        if (b.G.IsNull()) return "two blends at a sheet's open corner leave it on one line";
        gp_Pnt at; gp_Vec t;
        P2[0]->c[way.side[0]]->D1(of[0].second ? P2[0]->sv1 : P2[0]->sv0, at, t);
        b.way = faceNormalAt(b.G, p[0]).Dot(gp_Vec(p[0], at)) > 0 ? 1 : -1; // out past the blend's end
        b.open = true;
        out.push_back(b);
        return {};
    }
    // Where a blend's contact leaves its wall by the border of a sheet's opening.
    bool atBorder(const HbRound& way, int k, gp_Pnt& p) {
        double v = 0, w = 0;
        if (overBorder(k, way.side[k], wallOf(k, way.side[k]), k ? way.edges.back() : way.edges.front(), v, w) > 1e299) return false;
        p = P2[k]->c[way.side[k]]->Value(v);
        return true;
    }
    // One blend covers the other's contact before the opening: it goes on along that one's wall to the wall's border, and the plane across
    // the opening cuts it from there.
    std::string overContact(const HbRound& way, int covered, Shared& x, Meet& m, Beyond& cut) {
        const int k = 1 - covered;
        const TopoDS_Edge border = covered ? way.edges.back() : way.edges.front();
        const TopoDS_Face& wall = wallOf(covered, way.side[covered]);
        const HbBand& S = P2[k]->S;
        double f, l, at = 0, u = 0, v = 0, least = 1e300;
        const Handle(Geom_Curve) c3 = BRep_Tool::Curve(border, f, l);
        const gp_Pnt from = BRep_Tool::Pnt(m.at);
        for (const HbPierce& p : hbPierce(c3, f, l, S.S)) {
            double pu, pv;
            S.own(p.a, p.b, pu, pv);
            if (p.w < f || p.w > l || pu < P2[k]->su0 || pu > P2[k]->su1 || pv < P2[k]->sv0 || pv > P2[k]->sv1) continue;
            if (const double d = c3->Value(p.w).Distance(from); d < least) { least = d; at = p.w; u = pu; v = pv; }
        }
        gp_Pnt own;
        if (least > 1e299 || !atBorder(way, k, own)) return "a blend at a sheet's open corner doesn't come to the border (too large?)";
        const TopoDS_Vertex end = stitch.pointOn(border, at);
        m.longer = k;
        m.more = {wall, m.at, end, x[2 * k], x[2 * k + 1], u, v, stitch.nowhere, stitch.uvOn(border, wall, at)};
        cut.G = stitch.openPlane(way.edges.front(), way.edges.back(), V, own, BRep_Tool::Pnt(end));
        if (cut.G.IsNull()) return "two blends at a sheet's open corner leave it on one line";
        if (!stitch.across(border, wall).IsNull()) stitch.standing.push_back({wall, c.at, end}); // a face that stands there stays as it is
        x[2 * k] = u; x[2 * k + 1] = v;
        return {};
    }
    // A point of the line between all it can end on, near its middle.
    bool middle(double W, const std::vector<Beyond> (&stands)[2], Shared& x) {
        for (int parts = 2; parts <= 32; parts *= 2) for (int i = 1; i < parts; i += 2) for (int k = 0; k < 2; ++k) {
            for (int j = 0; j < 2; ++j) { x[2 * j] = (P2[j]->ua + P2[j]->ub) / 2; x[2 * j + 1] = of[j].second ? P2[j]->v1 : P2[j]->v0; }
            x[2 * k] = P2[k]->ua + (P2[k]->ub - P2[k]->ua) * i / parts;
            const double row[4] = {k ? 0.0 : 1.0, 0, k ? 1.0 : 0.0, 0};
            if (!stitch.settleBoth(P2[0]->S, P2[1]->S, W, x.data(), row) || !inRange(x)) continue;
            bool in = true;
            for (int w = 0; w < 2; ++w) for (int b = 0; b < 2; ++b) in = in && past(stands[w][b], c.round[w], x) < 0;
            for (int w = 0; w < 2; ++w) for (const Beyond& b : stands[w]) in = in && (!b.open || past(b, c.round[w], x) < 0);
            if (in && within(P2[0]->S.Value(x[0], x[1]))) return true;
        }
        return false;
    }
    // Whether a point is on the blends' side of the faces round the corner: the nearest of them says so.
    bool within(const gp_Pnt& p) {
        const TopoDS_Vertex at = BRepBuilderAPI_MakeVertex(p).Vertex();
        double least = 1e300, out = 0;
        auto ask = [&](const TopoDS_Face& G) {
            BRepExtrema_DistShapeShape d(at, G);
            if (!d.IsDone() || d.Value() > least) return;
            least = d.Value();
            gp_Pnt on;
            const gp_Vec n = faceNormalAt(G, p, &on);
            out = gp_Vec(on, p).Dot(n);
        };
        for (const HbRound& way : c.round) { for (int k = 0; k < 2; ++k) ask(wallOf(k, way.side[k])); for (const TopoDS_Face& G : way.faces) ask(G); }
        return c.ridge ? out < 0 : out > 0;
    }
    // Out along the line, the way that takes both blends toward those walls; to: where it ends, and on what.
    const Beyond* follow(double W, const HbRound& way, const std::vector<Beyond>& stands, Shared x, Shared& to) {
        const HbBand &SA = P2[0]->S, &SB = P2[1]->S;
        double on[4] = {edgeOf(0, way.side[0]) - x[0], 0, edgeOf(1, way.side[1]) - x[2], 0}, h = W / 32;
        for (int step = 0; step < 4000; ++step) {
            double t[4], dot = 0;
            if (!stitch.alongBoth(SA, SB, W, x.data(), t)) return nullptr;
            for (int j = 0; j < 4; ++j) dot += t[j] * on[j];
            if (dot < 0) for (double& w : t) w = -w;
            auto go = [&](double by, Shared& y) { y = x; for (int j = 0; j < 4; ++j) y[j] += t[j] * by / (j % 2 ? 1.0 : W); return stitch.settleBoth(SA, SB, W, y.data(), t); };
            Shared next;
            if (!go(h, next)) { if ((h /= 2) < 1e-6 * W) return nullptr; continue; }
            const Beyond* first = nullptr;
            double least = h;
            for (const Beyond& b : stands) {
                if (!(past(b, way, next) > 0) || past(b, way, x) > 0) continue;
                double lo = 0, hi = h;
                Shared y;
                for (int it = 0; it < 60 && hi - lo > 1e-14; ++it) { const double mid = (lo + hi) / 2; if (!go(mid, y)) return nullptr; (past(b, way, y) > 0 ? hi : lo) = mid; }
                if (!go(hi, y) || (b.contact < 0 && !b.open && stateOn(b.G, SA.Value(y[0], y[1])) == TopAbs_OUT) || (first && hi >= least)) continue;
                first = &b;
                least = hi;
                to = y;
            }
            if (first) return first;
            if (!inRange(next)) return nullptr;
            x = next;
            std::copy(t, t + 4, on);
            h = std::min(1.5 * h, W / 32);
        }
        return nullptr;
    }
    // Whether a point of the line is on an edge there, as near as two points are one; and where on it.
    bool onBorder(const TopoDS_Edge& e, const Shared& x, double& w) {
        const gp_Pnt p = P2[0]->S.Value(x[0], x[1]);
        double f, l;
        const Handle(Geom_Curve) ec = BRep_Tool::Curve(e, f, l);
        GeomAPI_ProjectPointOnCurve foot(p, ec, f, l);
        if (foot.NbPoints() == 0 || foot.LowerDistance() > kHbSame) return false;
        w = foot.LowerDistanceParameter();
        return true;
    }
    std::string lineEnds(Meet (&m)[2]) {
        bool any = false;
        for (const HbRound& way : c.round) any |= way.open || way.edges.size() > 1;
        if (!any) return {};
        std::vector<Beyond> stands[2];
        for (int w = 0; w < 2; ++w) if (const std::string err = standsThere(c.round[w], stands[w]); !err.empty()) return err;
        double W = 0;
        for (int k = 0; k < 2; ++k) { const double v = of[k].second ? P2[k]->v1 : P2[k]->v0; W = std::max(W, P2[k]->c[0]->Value(v).Distance(P2[k]->c[1]->Value(v))); }
        Shared from;
        if (!middle(W, stands, from)) return "two blends at a corner share no line between its faces (too large?)";
        for (int w = 0; w < 2; ++w) {
            const HbRound& way = c.round[w];
            if (!way.open && way.edges.size() < 2) continue;
            Shared x;
            const Beyond* b = follow(W, way, stands[w], from, x);
            if (!b) return "the line two blends share at a corner doesn't come to a face there (too large?)";
            // The faces from the one wall round to the other, and which of them each blend's end goes to: one for both, or those on either side of an edge the point is on.
            std::vector<TopoDS_Face> round{wallOf(0, way.side[0])};
            round.insert(round.end(), way.faces.begin(), way.faces.end());
            round.push_back(wallOf(1, way.side[1]));
            size_t to[2] = {0, 0};
            for (size_t f = 1; f + 1 < round.size() && b->contact < 0; ++f) if (round[f].IsSame(b->G)) to[0] = to[1] = f;
            if (b->contact >= 0) { to[0] = to[1] = b->contact ? round.size() - 1 : 0; x[2 * b->contact] = edgeOf(b->contact, way.side[b->contact]); }
            TopoDS_Edge border;
            double at = 0;
            for (size_t f = 0; f < way.edges.size() && !way.open && border.IsNull(); ++f) if (onBorder(way.edges[f], x, at)) {
                // On a wall's own border that wall's contact ends there too. One that only comes close to its wall there, being flat to it, ends elsewhere: the point is on the face beside, then.
                const int k = f == 0 ? 0 : f + 1 == way.edges.size() ? 1 : -1;
                if (k >= 0 && P2[k]->c[way.side[k]]->Value(x[2 * k + 1]).Distance(P2[0]->S.Value(x[0], x[1])) > kHbSame) { to[0] = to[1] = k ? f : f + 1; break; }
                border = way.edges[f]; to[0] = f; to[1] = f + 1;
            }
            m[w].at = border.IsNull() ? stitch.vertexAt(P2[0]->S.Value(x[0], x[1])) : stitch.pointOn(border, at);
            for (int k = 0; k < 2; ++k) { m[w].u[k] = x[2 * k]; m[w].v[k] = x[2 * k + 1]; }
            Beyond cut = *b; // what cuts the blends at an opening
            const int covered = way.open ? b->contact : -1;
            TopoDS_Vertex ends[2] = {m[w].at, m[w].at};
            if (covered >= 0) {
                if (const std::string err = overContact(way, covered, x, m[w], cut); !err.empty()) return err;
                ends[1 - covered] = m[w].more.to;
            }
            for (int k = 0; k < 2; ++k) {
                const int s = way.side[k], e = of[k].second;
                if (k == covered || (!way.open && to[k] == (k ? round.size() - 1 : 0))) { m[w].u[k] = edgeOf(k, s); stopOf(k, s) = {true, x[2 * k + 1], m[w].at, border, at, border}; continue; } // its contact goes on to there
                Strip& st = stitch.strips[of[k].first];
                st.off[e] |= 1 << s;
                Hit& h = st.lineEnd[e][s].at;
                h.v = x[2 * k + 1]; h.u = x[2 * k]; h.at = ends[k]; h.on = border; h.w = at;
                if (way.open) h.flush = cut.G;
                else { h.cap = round[to[k]]; if (k) st.lineEnd[e][s].round.assign(round.begin() + to[k], round.end()); else st.lineEnd[e][s].round.assign(round.begin(), round.begin() + to[k] + 1); }
            }
            if (stitch.debug) { const gp_Pnt q = BRep_Tool::Pnt(m[w].at); std::printf("    a corner with %zu edges between two walls: the blends' line ends at (%.8g %.8g %.8g), on %s\n", way.edges.size(), q.X() * 1e3, q.Y() * 1e3, q.Z() * 1e3, b->contact >= 0 ? "a contact" : b->open ? "the opening" : stitch.nameOf(b->G).c_str()); }
        }
        return {};
    }
};

TopoDS_Vertex BlendStitch::chainEnd(const Strip& st, bool atStart) { // the chain's own end vertex
    const HbLink& own = atStart ? st.chain->links.front() : st.chain->links.back();
    const HbLink& L = atStart ? (own.before.empty() ? own : own.before.front()) : (own.after.empty() ? own : own.after.back());
    TopoDS_Vertex v0, v1;
    TopExp::Vertices(TopoDS::Edge(L.edge.Oriented(TopAbs_FORWARD)), v0, v1);
    return atStart != L.rev ? v0 : v1;
}

// Whether edges lie in one plane, and that plane: 1 they do, 0 they're all on one line, -1 they don't.
int BlendStitch::planeOf(const std::vector<TopoDS_Edge>& edges, gp_Pln& plane) {
    std::vector<gp_Pnt> on;
    double tol = kHbSame;
    for (const TopoDS_Edge& e : edges) {
        double f, l;
        const Handle(Geom_Curve) c = BRep_Tool::Curve(e, f, l);
        for (int i = 0; i <= 8; ++i) on.push_back(c->Value(f + (l - f) * i / 8));
        tol = std::max(tol, BRep_Tool::Tolerance(e));
    }
    gp_Pnt far1 = on[0], far2 = on[0];
    for (const gp_Pnt& p : on) if (p.Distance(on[0]) > far1.Distance(on[0])) far1 = p;
    const gp_Lin line(on[0], gp_Dir(gp_Vec(on[0], far1)));
    for (const gp_Pnt& p : on) if (line.Distance(p) > line.Distance(far2)) far2 = p;
    if (line.Distance(far2) <= tol) return 0;
    plane = gp_Pln(on[0], gp_Dir(gp_Vec(on[0], far1).Crossed(gp_Vec(on[0], far2))));
    for (const gp_Pnt& p : on) if (plane.Distance(p) > tol) return -1;
    return 1;
}

// A face narrower than the blends round it: they meet over it, and it goes. From each of its corners the line the two
// blends there share is followed inward to the first point another one reaches; from that point on, that one is in
// between, and the lines it shares with the two go on from there, to the next such point. Each blend's border there is
// the lines it's part of. Which blends reach a point is asked of the point itself, so any outline comes out right.
// Where edges of the face aren't blended, the two blends on either side of them end on the walls standing there (a sheet:
// flush with its borders), and so does the line they share.
// A face the blends round it take whole: their contacts have run past each other on it, so the blends meet one another in lines
// over it instead, followed from its corners (or from its open edges) to the points where three of them meet.
class BlendStitch::FaceCover {
public:
    FaceCover(BlendStitch& stitch, size_t i0, int s0) : stitch(stitch), i0(i0), s0(s0) {} // the face side s0 of strip i0 is on
    std::string run() {
        std::string why;
        if (!mayTake()) return {};
        findRound();
        if (!takesWhole(why)) return why;
        for (auto stage : {&FaceCover::measure, &FaceCover::startAtCorners, &FaceCover::startOnWalls, &FaceCover::followLines, &FaceCover::finish}) if (why = (this->*stage)(); !why.empty()) return why;
        return {};
    }

private:
    bool looseAt(int i, int e) { return stitch.chains[i].corner[e] < 0 && !stitch.chains[i].closed && !stitch.chains[i].pinch[e] && !stitch.chains[i].cut[e]; }
    std::string larger(int where) { if (stitch.debug) std::printf("    a face its blends take whole: stopped at %d\n", where); return "the blends round a face are larger than it"; }
    static double outside(const OpenWall& o, const gp_Pnt& p) { gp_Pnt q; const gp_Vec n = faceNormalAt(o.face, p, &q); return gp_Vec(q, p).Dot(n) * o.out; } // how far p is past an open edge's wall
    static bool toWall(const Patch& P, int s, int e, const OpenWall& o, bool onEdge, double& w) { // where a contact comes to that wall, or to its edge there, nearest its own end
        double best = 1e300, f, l;
        const Handle(Geom_Curve) ec = BRep_Tool::Curve(o.edge, f, l);
        for (const HbPierce& x : hbPierce(new Geom_TrimmedCurve(P.c[s], P.sv0, P.sv1), P.sv0, P.sv1, o.face)) {
            const double v = x.w;
            if (std::abs(v - (e ? P.v1 : P.v0)) >= best) continue;
            if (onEdge) if (BRepExtrema_DistShapeShape d(BRepBuilderAPI_MakeVertex(P.c[s]->Value(v)).Vertex(), o.edge); !d.IsDone() || d.Value() > kHbSame) continue;
            best = std::abs(v - (e ? P.v1 : P.v0));
            w = v;
        }
        return best < 1e299;
    }
    bool endingAt(const TopoDS_Vertex& V, int& r, int& e) { // the blend whose loose end that is
        for (r = 0; r < (int)round.size(); ++r) for (e = 0; e < 2; ++e) if (looseAt(round[r].first, e) && stitch.strips[round[r].first].patch.size() == 1 && stitch.chainEnd(stitch.strips[round[r].first], e == 0).IsSame(V)) return true;
        return false;
    }
    bool follow(int r0, int e0) {
        TopoDS_Vertex at = stitch.chainEnd(stitch.strips[round[r0].first], e0 == 0);
        const size_t had = stands.size();
        OpenSide o;
        o.r[0] = r0; o.e[0] = e0;
        for (bool first = true; first || !endingAt(at, o.r[1], o.e[1]); first = false) {
            TopoDS_Edge edge;
            TopoDS_Vertex next;
            for (TopExp_Explorer x(F, TopAbs_EDGE); x.More() && edge.IsNull(); x.Next()) {
                TopoDS_Vertex g[2];
                TopExp::Vertices(TopoDS::Edge(x.Current()), g[0], g[1]);
                if (stitch.isChainEdge(x.Current()) || g[0].IsSame(g[1]) || (!g[0].IsSame(at) && !g[1].IsSame(at))) continue;
                for (const OpenWall& w : stands) if (w.edge.IsSame(x.Current())) next = at;
                if (!next.IsNull()) { next.Nullify(); continue; }
                edge = TopoDS::Edge(x.Current());
                next = g[0].IsSame(at) ? g[1] : g[0];
            }
            if (edge.IsNull()) return false;
            stands.push_back({stitch.across(edge, F), 1, (int)sides.size(), edge, at, next});
            at = next;
        }
        if (stands[had].face.IsNull()) { // a sheet's own border, in one plane with the two walls' beside it
            std::vector<TopoDS_Edge> borders{stands[had].edge};
            for (int j = 0; j < 2; ++j) for (TopExp_Explorer y(stitch.chains[round[o.r[j]].first].links[0].on[1 - round[o.r[j]].second], TopAbs_EDGE); y.More(); y.Next()) {
                TopoDS_Vertex w[2];
                TopExp::Vertices(TopoDS::Edge(y.Current()), w[0], w[1]);
                const TopoDS_Vertex& V = j ? stands[had].to : stands[had].from;
                if (!stitch.isChainEdge(y.Current()) && stitch.facesOf(TopoDS::Edge(y.Current())).size() == 1 && (w[0].IsSame(V) || w[1].IsSame(V))) borders.push_back(TopoDS::Edge(y.Current()));
            }
            gp_Pln plane;
            if (!stitch.sheet || stands.size() > had + 1 || borders.size() != 3 || stitch.planeOf(borders, plane) != 1) return false;
            stitch.B.MakeFace(stands[had].face, new Geom_Plane(plane), kHbSame);
            gp_Pnt p; gp_Vec d;
            const Patch& P = stitch.strips[round[r0].first].patch[0];
            P.c[round[r0].second]->D1(e0 ? P.v1 : P.v0, p, d);
            if (faceNormalAt(stands[had].face, p).Dot(d) * (e0 ? 1 : -1) < 0) stands[had].out = -1;
        }
        double pos[2] = {1e300, -1e300}, v = 0; // how far along those edges each contact crosses them: all the way, if it doesn't
        gp_Pnt on[2];
        for (size_t k = had; k < stands.size(); ++k) if (stands[k].face.IsNull()) return false;
        for (int j = 0; j < 2; ++j) {
            const auto [i, s] = round[o.r[j]];
            const Patch& P = stitch.strips[i].patch[0];
            gp_Pnt p; gp_Vec d;
            P.c[s]->D1(o.e[j] ? P.v1 : P.v0, p, d);
            const OpenWall& own = j ? stands.back() : stands[had];
            if (faceNormalAt(own.face, BRep_Tool::Pnt(j ? own.to : own.from)).Dot(d) * own.out * (o.e[j] ? 1 : -1) <= 0) return false; // the face goes on past the blend's end
            double best = 1e300;
            for (size_t k = had; k < stands.size(); ++k) if (toWall(P, s, o.e[j], stands[k], true, v) && std::abs(v - (o.e[j] ? P.v1 : P.v0)) < best) {
                best = std::abs(v - (o.e[j] ? P.v1 : P.v0));
                on[j] = P.c[s]->Value(v);
                const double a = on[j].Distance(BRep_Tool::Pnt(stands[k].from)), b = on[j].Distance(BRep_Tool::Pnt(stands[k].to));
                pos[j] = double(k) + a / (a + b);
            }
        }
        for (size_t k = had; k + 1 < stands.size(); ++k) if (outside(stands[k + 1], BRep_Tool::Pnt(stands[k].from)) >= 0 || outside(stands[k], BRep_Tool::Pnt(stands[k + 1].to)) >= 0) return false; // it turns inward there
        o.crossed = o.r[0] != o.r[1] && pos[0] > pos[1] && (pos[0] > 1e299 || pos[1] < -1e299 || on[0].Distance(on[1]) > kHbSame);
        sides.push_back(o);
        return true;
    }
    const Patch& patchAt(int r) { return stitch.strips[round[r].first].patch[0]; }
    bool footOn(int r, const gp_Pnt& p, double& u, double& v) { // the nearest point of its blend, between its contacts (not round the back of a cylinder)
        const Patch& P = patchAt(r);
        const double lo = std::min(P.ua, P.ub), hi = std::max(P.ua, P.ub), room = 1e-9 * (hi - lo);
        GeomAPI_ProjectPointOnSurf pr(p, P.S.S);
        double least = 1e300;
        for (int i = 1; i <= pr.NbPoints(); ++i) {
            double a, b, u2, v2;
            pr.Parameters(i, a, b);
            P.S.own(a, b, u2, v2);
            if (u2 < lo - room || u2 > hi + room || pr.Distance(i) >= least) continue;
            least = pr.Distance(i);
            u = u2; v = v2;
        }
        return least < 1e299;
    }
    double beyond(int r, const gp_Pnt& p, double& u, double& v) { // how far p is on the side blend r takes
        const Patch& P = patchAt(r);
        if (!footOn(r, p, u, v)) return -1e300;
        gp_Pnt q; gp_Vec du, dv;
        P.S.D1(u, v, q, du, dv);
        const gp_Vec n = du.Crossed(dv);
        return n.Magnitude() < 1e-300 ? -1e300 : gp_Vec(q, p).Dot(n.Normalized()) * outward[r];
    }
    int other(int r, int e) { // the one at that end of it
        const int c = stitch.chains[round[r].first].corner[e];
        for (int o = 0; o < m && c >= 0; ++o) for (int k = 0; k < 2; ++k) if ((o != r || k != e) && stitch.chains[round[o].first].corner[k] == c) return o;
        return -1;
    }
    // How far p is on the side blend r takes, or -1e300 where r isn't: past its end, unless the outline turns inward there
    // and the blend goes on to the line it shares with the next.
    double takes(int r, const gp_Pnt& p) {
        const Patch& P = patchAt(r);
        const auto [i, s] = round[r];
        double u, v;
        const double d = beyond(r, p, u, v);
        if (d < -1e299) return d;
        for (const OpenWall& o : stands) if ((sides[o.side].r[0] == r || sides[o.side].r[1] == r) && outside(o, p) > kHbSame) return -1e300;
        for (int e = 0; e < 2; ++e) {
            if (stitch.chains[i].corner[e] < 0) continue; // as far as the walls there
            const double end = e ? P.v1 : P.v0, stop = stitch.strips[i].stop[e][s].v;
            if (e ? v <= end : v >= end) continue;
            const int o = other(r, e);
            if (o < 0 || (e ? stop <= end : stop >= end)) return -1e300;
            double u2, v2;
            if (beyond(o, P.S.Value(u, v), u2, v2) < -kHbSame) return -1e300;
        }
        return d;
    }
    struct Node { TopoDS_Vertex at; std::vector<int> of; std::vector<std::pair<std::pair<int, int>, gp_Vec>> known; }; // known: the lines at it, and which way each goes from it
    struct Front { int a, b; std::array<double, 4> x; double way[4]; TopoDS_Vertex from; int node; HbCorner const* corner; };
    gp_Pnt pointAt(int a, const std::array<double, 4>& x) { return patchAt(a).S.Value(x[0], x[1]); }
    gp_Vec moves(const Front& f, const double t[4]) { gp_Pnt p; gp_Vec du, dv; patchAt(f.a).S.D1(f.x[0], f.x[1], p, du, dv); return du * (t[0] / W) + dv * t[1]; }
    // Whether a blend's border at that point is its contact with the wall itself, being wider than the face there.
    bool touches(int r, double u, double v, const OpenWall& wall) {
        const auto [i, s] = round[r];
        const Patch& P = patchAt(r);
        return stitch.chains[i].links[0].past[s].IsSame(wall.face) && P.S.Value(u, v).Distance(P.S.Value(s ? P.ub : P.ua, v)) <= kHbSame;
    }
    struct Keep { int r, e; double v; TopoDS_Vertex at; }; // a blend whose contact on such a wall stays, up to there: from its loose end to end e
    void endOn(int n, const Front& f, const OpenWall& wall) { // the two blends' ends at an open side, from where the line they share comes to its wall
        OpenSide& o = sides[wall.side];
        o.node = n;
        for (int j = 0; j < 2; ++j) {
            Strip& st = stitch.strips[round[o.r[j]].first];
            const int s = round[o.r[j]].second, e = o.e[j], k = o.r[j] == f.a ? 0 : 2;
            if (touches(o.r[j], f.x[k], f.x[k + 1], wall)) { keeps.push_back({o.r[j], 1 - e, f.x[k + 1], nodes[n].at}); continue; }
            st.stop[e][s] = {true, f.x[k + 1], nodes[n].at, {}, 0, {}};
            Hit& h = e ? st.side[s].h1 : st.side[s].h0;
            h = {f.x[k + 1], {}, 0, F, {}, f.x[k], {}, nodes[n].at};
            (stitch.solidFaces.Contains(wall.face) ? h.cap : h.flush) = wall.face;
        }
    }
    BlendStitch& stitch;
    const size_t i0;
    const int s0;
    TopoDS_Face F;
    bool crossed = false;                    // two contacts passed each other at a corner, or one's own ends did
    std::vector<std::pair<int, int>> round;  // the strips with a contact on it, and their side there
    std::vector<OpenSide> sides;             // its edges that aren't blended
    std::vector<OpenWall> stands;
    bool known = true;                       // each of those edges is on the way from one blend's end to another's
    int m = 0;                               // how many blends
    size_t ends = 0;                         // of theirs at corners
    double W = 0;                            // the widest
    std::vector<int> outward;                // which way the edge each took the place of is from it
    std::vector<Node> nodes;
    std::vector<Front> todo;
    std::vector<Keep> keeps;
    std::vector<Crease> lines;

    // Whether its blends may take it whole at all.
    bool mayTake() {
        const Strip& st0 = stitch.strips[i0];
        if (st0.patch.size() != 1 || stitch.chains[i0].closed || (stitch.gone[i0] >> s0 & 1)) return false;
        crossed = false;
        for (int e = 0; e < 2; ++e) crossed |= stitch.chains[i0].corner[e] >= 0 && st0.stop[e][s0].set && st0.stop[e][s0].at.IsNull();
        crossed = crossed || (st0.stop[0][s0].set && st0.stop[1][s0].set && st0.stop[0][s0].v >= st0.stop[1][s0].v && st0.patch[0].c[s0]->Value(st0.stop[0][s0].v).Distance(st0.patch[0].c[s0]->Value(st0.stop[1][s0].v)) > kHbSolved); // else just as wide, as far as a contact is known
        if (!crossed && !looseAt((int)i0, 0) && !looseAt((int)i0, 1)) return false;
        F = stitch.chains[i0].links[0].on[s0];
        if (std::any_of(stitch.eaten.begin(), stitch.eaten.end(), [&](const auto& x) { return x.first.IsSame(F); })) return false;
        return true;
    }
    // The blends round it, and its edges between them that stay.
    void findRound() {
        for (size_t i = 0; i < stitch.strips.size(); ++i) for (int s = 0; s < 2; ++s) if (stitch.chains[i].links.front().on[s].IsSame(F) || stitch.chains[i].links.back().on[s].IsSame(F)) round.push_back({(int)i, s});
        for (int r = 0; r < (int)round.size() && known; ++r) for (int e = 0; e < 2 && known; ++e) {
            if (!looseAt(round[r].first, e) || stitch.strips[round[r].first].patch.size() != 1) continue;
            bool have = false;
            for (const OpenSide& o : sides) have |= (o.r[0] == r && o.e[0] == e) || (o.r[1] == r && o.e[1] == e);
            if (!have) known = follow(r, e);
        }
    }
    bool takesWhole(std::string& why) {
        const Strip& st0 = stitch.strips[i0];
        const size_t over = std::count_if(sides.begin(), sides.end(), [](const OpenSide& o) { return o.crossed; });
        if (!crossed && over == 0) return false;
        // One unbroken run of blends whose contacts all meet, none of them on the face any more: each is on the wall beyond it,
        // or has no length on the face's border. They cross nothing there, and leave nothing of it as they are.
        bool met = !crossed && sides.size() == 1;
        for (const auto& [i, s] : round) {
            const Strip& st = stitch.strips[i];
            if (st.patch.size() != 1 || stitch.chains[i].closed) { met = false; break; }
            for (int e = 0; e < 2; ++e) met = met && (looseAt(i, e) || (st.stop[e][s].set && !st.stop[e][s].at.IsNull()));
        }
        for (const auto& [i, s] : round) for (const auto& [j, z] : round) for (int e = 0; e < 2 && met; ++e) for (int g = 0; g < 2 && met; ++g)
            if (stitch.chains[i].corner[e] >= 0 && stitch.chains[i].corner[e] == stitch.chains[j].corner[g] && !stitch.chains[i].links[0].past[s].IsNull() && !stitch.chains[j].links[0].past[z].IsNull()) met = stitch.strips[i].stop[e][s].at.IsSame(stitch.strips[j].stop[g][z].at); // in one point, not each at its own height
        if (met) return false;
        for (TopExp_Explorer x(F, TopAbs_EDGE); x.More() && known; x.Next()) known = stitch.isChainEdge(x.Current()) || std::any_of(stands.begin(), stands.end(), [&](const OpenWall& w) { return w.edge.IsSame(x.Current()); });
        if ((!known || over < sides.size()) && !(st0.stop[0][s0].set && st0.stop[1][s0].set && st0.stop[0][s0].v >= st0.stop[1][s0].v)) return false; // part of it stays: a corner past its rim, below
        if (!known || over < sides.size()) { why = larger(3); return false; }
        return true;
    }
    std::string measure() {
        for (const auto& [i, s] : round) {
            if (stitch.strips[i].patch.size() != 1 || stitch.chains[i].closed) return larger(1);
            for (int e = 0; e < 2; ++e) {
                if (looseAt(i, e)) continue;
                if (stitch.chains[i].corner[e] < 0 || !stitch.corners[stitch.chains[i].corner[e]].two() || !stitch.strips[i].stop[e][s].set) return larger(2);
                ++ends;
            }
        }
        m = (int)round.size();
        for (int r = 0; r < m; ++r) { const Patch& P = patchAt(r); W = std::max(W, P.c[0]->Value((P.v0 + P.v1) / 2).Distance(P.c[1]->Value((P.v0 + P.v1) / 2))); }
        outward.resize(m);
        for (int r = 0; r < m; ++r) {
            const Patch& P = patchAt(r);
            const HbLink& L = stitch.chains[round[r].first].links[0];
            double a, b;
            const Handle(Geom_Curve) c = BRep_Tool::Curve(L.edge, a, b);
            gp_Pnt p; gp_Vec du, dv;
            P.S.D1((P.ua + P.ub) / 2, (P.v0 + P.v1) / 2, p, du, dv);
            GeomAPI_ProjectPointOnCurve pr(p, c, a, b);
            if (pr.NbPoints() == 0) return larger(4);
            outward[r] = gp_Vec(p, pr.NearestPoint()).Dot(du.Crossed(dv)) > 0 ? 1 : -1;
        }
        return {};
    }
    std::string startAtCorners() {
        for (int r = 0; r < m; ++r) for (int e = 0; e < 2; ++e) for (const Piece& p : stitch.strips[round[r].first].end[e]) { // the corners
            if (!p.onBlend) continue;
            const int o = other(r, e);
            if (o < 0 || !patchAt(o).face.IsSame(p.cap)) continue;
            Front f{r, o, {p.u1, p.v1, patchAt(o).S.swap ? p.b.Y() : p.b.X(), patchAt(o).S.swap ? p.b.X() : p.b.Y()}, {0, 0, 0, 0}, p.to, -1, &stitch.corners[stitch.chains[round[r].first].corner[e]]};
            f.way[0] = p.u0 - p.u1;
            todo.push_back(f);
        }
        return 2 * todo.size() != ends ? larger(5) : "";
    }
    // With no corner to start from: along the first one's end on each open wall, to where the second takes over.
    std::string startOnWalls() {
        if (ends == 0) for (const OpenWall& wall : stands) {
            const OpenSide& o = sides[wall.side];
            const Patch& P = patchAt(o.r[0]);
            const int s = round[o.r[0]].second;
            const double from = s ? P.ub : P.ua, to = s ? P.ua : P.ub;
            double v = 0, u2 = 0, v2 = 0;
            if (std::count_if(stands.begin(), stands.end(), [&](const OpenWall& w) { return w.side == wall.side; }) != 1 || !toWall(P, s, o.e[0], wall, false, v)) return larger(14);
            auto onWall = [&](double u) { // v there
                for (int it = 0; it < 50; ++it) {
                    gp_Pnt p, q; gp_Vec du, dv;
                    P.S.D1(u, v, p, du, dv);
                    const gp_Vec n = faceNormalAt(wall.face, p, &q);
                    if (std::abs(dv.Dot(n)) < 1e-9 * dv.Magnitude()) return false;
                    const double by = gp_Vec(p, q).Dot(n) / dv.Dot(n);
                    v += by;
                    if (std::abs(by) * dv.Magnitude() <= 1e-14) return true;
                }
                return false;
            };
            double lo = 0, hi = 0;
            for (int i = 1; i <= 64 && hi == 0; ++i) {
                if (!onWall(from + (to - from) * i / 64)) return larger(14);
                (beyond(o.r[1], P.S.Value(from + (to - from) * i / 64, v), u2, v2) > 0 ? lo : hi) = i / 64.0;
            }
            if (hi == 0) return larger(15);
            for (int it = 0; it < 60; ++it) { const double mid = (lo + hi) / 2; if (!onWall(from + (to - from) * mid)) return larger(14); (beyond(o.r[1], P.S.Value(from + (to - from) * mid, v), u2, v2) > 0 ? lo : hi) = mid; }
            const double u = from + (to - from) * hi;
            if (!onWall(u)) return larger(14);
            const gp_Pnt here = P.S.Value(u, v);
            if (!footOn(o.r[1], here, u2, v2) || patchAt(o.r[1]).S.Value(u2, v2).Distance(here) > kHbSolved) return larger(16);
            for (int r = 0; r < m; ++r) if (r != o.r[0] && r != o.r[1] && takes(r, here) > -kHbSame) return larger(17); // a third blend between them on the wall
            Front f{o.r[0], o.r[1], {u, v, u2, v2}, {0, 0, 0, 0}, stitch.vertexAt(here), (int)nodes.size(), nullptr};
            if (!stitch.alongBoth(P.S, patchAt(f.b).S, W, f.x.data(), f.way)) return larger(18);
            if (moves(f, f.way).Dot(faceNormalAt(wall.face, here)) * wall.out > 0) for (double& w : f.way) w = -w;
            nodes.push_back({f.from, {f.a, f.b}, {}});
            endOn((int)nodes.size() - 1, f, wall);
            todo.push_back(f);
        }
        return {};
    }
    std::string followLines() {
        for (size_t t0 = 0; t0 < todo.size(); ++t0) {
            if (todo.size() > 40 * (size_t)m) return larger(6);
            if (const std::string why = followLine(todo[t0]); !why.empty()) return why;
        }
        return {};
    }
    // The line two blends share, from where it starts to the first other blend or open wall it comes to.
    std::string followLine(Front f) {
        const HbBand &SA = patchAt(f.a).S, &SB = patchAt(f.b).S;
        if (f.node >= 0) { // found from its other end meanwhile
            bool have = false;
            for (const auto& [pair, d] : nodes[f.node].known) have |= pair == std::minmax(f.a, f.b) && d.Dot(moves(f, f.way).Normalized()) > 0.9;
            if (have) return {};
            nodes[f.node].known.push_back({std::minmax(f.a, f.b), moves(f, f.way).Normalized()});
        }
        Crease line{f.a, f.b, {f.x}, f.from, {}, {}};
        double h = W / 32;
        for (int step = 0; step < 4000; ++step) {
            double t[4];
            if (!stitch.alongBoth(SA, SB, W, f.x.data(), t)) return larger(7);
            double dot = 0;
            for (int j = 0; j < 4; ++j) dot += t[j] * f.way[j];
            if (dot < 0) for (double& q : t) q = -q;
            std::array<double, 4> to;
            if (!go(f, t, h, to)) { if ((h /= 2) < 1e-6 * W) return larger(8); continue; }
            double first = h;
            int by = -1;
            if (const std::string why = firstMet(f, step == 0, t, h, to, first, by); !why.empty()) return why;
            if (by >= 0 && !go(f, t, first, to)) return larger(10);
            // Down on the face itself first: part of it stays.
            for (int j = 0; j < 4; j += 2) { const Patch& P = patchAt(j ? f.b : f.a); const int s = round[j ? f.b : f.a].second; const double edge = s ? P.ub : P.ua, far2 = s ? P.ua : P.ub; if ((to[j] - edge) * (far2 - edge) < 0 && P.S.Value(to[j], to[j + 1]).Distance(P.S.Value(edge, to[j + 1])) > kHbSame) return larger(11); }
            f.x = to;
            line.at.push_back(to);
            std::copy(t, t + 4, f.way);
            h = std::min(1.5 * h, W / 32);
            if (by < 0) continue;
            if (const std::string why = arrive(f, by, t, line); !why.empty()) return why;
            return f.corner ? endAtCorner(f) : "";
        }
        return larger(13);
    }
    bool go(const Front& f, const double t[4], double by, std::array<double, 4>& x) { // that far along it
        x = f.x;
        for (int j = 0; j < 4; ++j) x[j] += t[j] * by / (j % 2 ? 1.0 : W);
        return stitch.settleBoth(patchAt(f.a).S, patchAt(f.b).S, W, x.data(), t);
    }
    // The first other blend (by), or open wall (by = m + which), to reach a line within h, and exactly where.
    std::string firstMet(const Front& f, bool atStart, const double t[4], double h, const std::array<double, 4>& to, double& first, int& by) {
        for (int r = 0; r < m; ++r) {
            if (r == f.a || r == f.b || (f.node >= 0 && atStart && std::count(nodes[f.node].of.begin(), nodes[f.node].of.end(), r))) continue;
            if (takes(r, pointAt(f.a, to)) <= 0) continue;
            double lo = 0, hi = h;
            for (int it = 0; it < 60 && hi - lo > 1e-14; ++it) { std::array<double, 4> x; const double mid = (lo + hi) / 2; if (!go(f, t, mid, x)) return larger(9); (takes(r, pointAt(f.a, x)) > 0 ? hi : lo) = mid; }
            if (by < 0 || hi < first) { first = hi; by = r; }
        }
        for (size_t k = 0; k < stands.size(); ++k) { // or it comes to a wall at an open edge
            if ((f.node >= 0 && f.node == sides[stands[k].side].node && atStart) || outside(stands[k], pointAt(f.a, to)) <= 0) continue;
            std::array<double, 4> x = to;
            double lo = 0, hi = h;
            for (int it = 0; it < 60 && hi - lo > 1e-14; ++it) { const double mid = (lo + hi) / 2; if (!go(f, t, mid, x)) return larger(9); (outside(stands[k], pointAt(f.a, x)) > 0 ? hi : lo) = mid; }
            if (!go(f, t, hi, x)) return larger(10);
            const gp_Pnt p = pointAt(f.a, x);
            bool past = stitch.solidFaces.Contains(stands[k].face) && stateOn(stands[k].face, p) == TopAbs_OUT; // on that wall's surface run on
            for (const OpenWall& o : stands) past |= o.side == stands[k].side && outside(o, p) > kHbSame;
            if (!past && (by < 0 || hi < first)) { first = hi; by = m + (int)k; }
        }
        return {};
    }
    // What a line ends at becomes a point, from which others go on.
    std::string arrive(const Front& f, int by, const double t[4], Crease& line) {
        const gp_Pnt here = pointAt(f.a, f.x);
        size_t n = 0;
        while (n < nodes.size() && BRep_Tool::Pnt(nodes[n].at).Distance(here) > kHbSame) ++n;
        const bool fresh = n == nodes.size();
        if (by < m) for (const OpenWall& o : stands) if (std::abs(outside(o, here)) <= kHbSame) return larger(19); // a third blend comes in right on the wall
        if (by >= m) {
            const OpenSide& o = sides[stands[by - m].side];
            if (std::minmax(f.a, f.b) != std::minmax(o.r[0], o.r[1]) || (o.node >= 0 && o.node != (int)n)) return larger(17); // a third blend ends on it between them
            if (fresh) { nodes.push_back({stitch.vertexAt(here), {f.a, f.b}, {}}); endOn((int)n, f, stands[by - m]); }
        } else if (fresh) {
            Node node{stitch.vertexAt(here), {}, {}};
            for (int r = 0; r < m; ++r) if (r == f.a || r == f.b || r == by || std::abs(takes(r, here)) <= kHbSame) node.of.push_back(r);
            nodes.push_back(node);
        }
        line.to = nodes[n].at;
        double back[4] = {-t[0], -t[1], -t[2], -t[3]};
        nodes[n].known.push_back({std::minmax(f.a, f.b), moves(f, back).Normalized()});
        lines.push_back(line);
        if (fresh && by < m) return linesFrom((int)n, here);
        return {};
    }
    // The lines from a point: of each two blends at it, on the sides where none of the others is in between.
    std::string linesFrom(int n, const gp_Pnt& here) {
        for (size_t i = 0; i < nodes[n].of.size(); ++i) for (size_t j = i + 1; j < nodes[n].of.size(); ++j) {
            Front g{nodes[n].of[i], nodes[n].of[j], {}, {0, 0, 0, 0}, nodes[n].at, (int)n, nullptr};
            const HbBand &S1 = patchAt(g.a).S, &S2 = patchAt(g.b).S;
            if (!footOn(g.a, here, g.x[0], g.x[1]) || !footOn(g.b, here, g.x[2], g.x[3])) return larger(12);
            double w[4];
            if (!stitch.alongBoth(S1, S2, W, g.x.data(), w)) continue; // they only touch there
            for (int sense : {1, -1}) {
                std::array<double, 4> x = g.x;
                for (int q = 0; q < 4; ++q) { g.way[q] = w[q] * sense; x[q] += w[q] * sense * W / 64 / (q % 2 ? 1.0 : W); }
                if (!stitch.settleBoth(S1, S2, W, x.data(), w)) continue;
                const gp_Pnt p = S1.Value(x[0], x[1]);
                bool clear = takes(g.a, p) > -kHbSame && takes(g.b, p) > -kHbSame;
                for (int r : nodes[n].of) clear = clear && (r == g.a || r == g.b || takes(r, p) <= 0);
                if (clear) todo.push_back(g);
            }
        }
        return {};
    }
    // A corner's line ends there instead of on the face: solved with the other end curves, later.
    std::string endAtCorner(const Front& f) {
        const HbBand& SB = patchAt(f.b).S;
        const Crease own = lines.back();
        lines.pop_back();
        const int i = round[f.a].first;
        auto at = [&](int r, int e) { const int c = stitch.chains[round[r].first].corner[e]; return c >= 0 && &stitch.corners[c] == f.corner; };
        TopoDS_Vertex was; // where it met the face, and on past its edge, one blend being wider than it: none of that is left
        for (int e = 0; e < 2; ++e) if (at(f.a, e)) for (Piece& p : stitch.strips[i].end[e]) if (p.onBlend && p.to.IsSame(own.from)) {
            was = p.from;
            p.from = own.to; p.u0 = own.at.back()[0]; p.v0 = own.at.back()[1]; p.a = SB.at(own.at.back()[2], own.at.back()[3]);
        }
        for (int r : {f.a, f.b}) for (int e = 0; e < 2; ++e) if (at(r, e)) {
            stitch.strips[round[r].first].stop[e][round[r].second].at = own.to;
            std::vector<Piece>& ps = stitch.strips[round[r].first].end[e];
            ps.erase(std::remove_if(ps.begin(), ps.end(), [&](const Piece& p) { return !p.onBlend && !was.IsNull() && (p.from.IsSame(was) || p.to.IsSame(was)); }), ps.end());
        }
        return {};
    }
    std::string finish() {
        for (const OpenSide& o : sides) if (o.node < 0) return larger(20);
        if (stitch.debug) {
            std::printf("    a face of %d blends goes: %zu points, %zu lines between them\n", m, nodes.size(), lines.size());
            for (const Node& n : nodes) { const gp_Pnt p = BRep_Tool::Pnt(n.at); std::printf("      (%.8g %.8g %.8g), %zu blends\n", p.X() * 1e3, p.Y() * 1e3, p.Z() * 1e3, n.of.size()); }
        }
        for (const auto& [i, s] : round) stitch.gone[i] |= 1 << s;
        for (Crease& c : lines) {
            for (const Keep& k : keeps) { if (k.r == c.a) c.ea = k.e; if (k.r == c.b) c.eb = k.e; }
            c.a = round[c.a].first; c.b = round[c.b].first;
            stitch.creases.push_back(c);
        }
        for (const Keep& k : keeps) {
            const auto [i, s] = round[k.r];
            if (stitch.chains[i].corner[k.e] < 0) return larger(21);
            stitch.gone[i] &= ~(1 << s);
            stitch.strips[i].stop[k.e][s] = {true, k.v, k.at, {}, 0, {}};
        }
        stitch.eaten.push_back({F, round});
        return {};
    }
};

// A corner whose contacts would only meet past the rim of the face they share: the line between the two blends ends on the
// wall standing at that rim, and each contact where it runs off the face; from there its end goes along the walls to that point.
std::string BlendStitch::cornersPastRims() {
    for (size_t k0 = 0; k0 < strips.size(); ++k0) for (int e0 = 0; e0 < 2; ++e0) for (size_t q = 0; q < strips[k0].end[e0].size(); ++q) {
        Piece p = strips[k0].end[e0][q];
        const int c = chains[k0].corner[e0];
        if (!p.onBlend || c < 0 || !corners[c].two()) continue;
        const std::pair<int, int> of[2] = {{(int)k0, e0}, corners[c].ends[0] == std::pair<int, int>((int)k0, e0) ? corners[c].ends[1] : corners[c].ends[0]};
        const Patch* P[2];
        const HbLink* L[2];
        int s[2] = {-1, -1};
        for (int k = 0; k < 2; ++k) { P[k] = of[k].second ? &strips[of[k].first].patch.back() : &strips[of[k].first].patch.front(); L[k] = of[k].second ? &chains[of[k].first].links.back() : &chains[of[k].first].links.front(); }
        for (int a = 0; a < 2; ++a) for (int b = 0; b < 2; ++b) if (L[0]->on[a].IsSame(L[1]->on[b])) { s[0] = a; s[1] = b; }
        if (s[0] < 0 || (gone[of[0].first] >> s[0] & 1) || (gone[of[1].first] >> s[1] & 1)) continue;
        const TopoDS_Face F = L[0]->on[s[0]];
        const bool level = L[0]->past[s[0]].IsNull() && L[1]->past[s[1]].IsNull(); // both contacts on it
        if (!p.from.IsNull() && !(level && stateOn(F, BRep_Tool::Pnt(p.from)) == TopAbs_OUT)) continue;
        bool onRim = false; // on one of the face's edges, as near as a contact counts as running along it (alongEdge): not past it
        for (TopExp_Explorer x(F, TopAbs_EDGE); x.More() && !p.from.IsNull() && !onRim; x.Next()) if (!isChainEdge(x.Current()) && !BRep_Tool::Degenerated(TopoDS::Edge(x.Current())))
            if (BRepExtrema_DistShapeShape d(p.from, x.Current()); d.IsDone()) onRim = d.Value() <= std::max(BRep_Tool::Tolerance(TopoDS::Edge(x.Current())), kHbSame);
        if (onRim) continue;
        const std::string why = p.from.IsNull() ? unmet[c] : "a contact leaves its walls before the end (too large?)";
        TopTools_IndexedMapOfShape rims; // the walls standing at the face's other edges
        for (TopExp_Explorer x(F, TopAbs_EDGE); x.More(); x.Next()) if (const TopoDS_Face G = across(TopoDS::Edge(x.Current()), F); !isChainEdge(x.Current()) && !G.IsNull() && !smoothAt(F, G, gp_Pnt(edgeMiddle(TopoDS::Edge(x.Current()))))) rims.Add(G);
        const double W = std::max(P[0]->c[0]->Value(P[0]->v0).Distance(P[0]->c[1]->Value(P[0]->v0)), P[1]->c[0]->Value(P[1]->v0).Distance(P[1]->c[1]->Value(P[1]->v0)));
        const HbBand &SA = P[0]->S, &SB = P[1]->S;
        std::array<double, 4> x{p.u1, p.v1, SB.swap ? p.b.Y() : p.b.X(), SB.swap ? p.b.X() : p.b.Y()};
        double way[4] = {p.u0 - p.u1, 0, 0, 0}, h = W / 32;
        const double edge = s[0] ? P[0]->ub : P[0]->ua, far2 = s[0] ? P[0]->ua : P[0]->ub;
        TopoDS_Face wall;
        for (int step = 0; step < 4000 && wall.IsNull(); ++step) { // in from the edge between their other walls, to the first of those walls
            double t[4], dot = 0;
            if (!alongBoth(SA, SB, W, x.data(), t)) return why;
            for (int j = 0; j < 4; ++j) dot += t[j] * way[j];
            if (dot < 0) for (double& w : t) w = -w;
            auto go = [&](double by, std::array<double, 4>& to) { to = x; for (int j = 0; j < 4; ++j) to[j] += t[j] * by / (j % 2 ? 1.0 : W); return settleBoth(SA, SB, W, to.data(), t); };
            std::array<double, 4> to;
            if (!go(h, to)) { if ((h /= 2) < 1e-6 * W) return why; continue; }
            double first = h;
            for (int i = 1; i <= rims.Extent(); ++i) {
                const TopoDS_Face G = TopoDS::Face(rims(i));
                auto past = [&](const std::array<double, 4>& y) { gp_Pnt on; const gp_Pnt at = SA.Value(y[0], y[1]); const gp_Vec n = faceNormalAt(G, at, &on); return gp_Vec(on, at).Dot(n) > 0; };
                if (past(x) || !past(to)) continue;
                std::array<double, 4> y;
                double lo = 0, hi = h;
                for (int it = 0; it < 60 && hi - lo > 1e-14; ++it) { const double mid = (lo + hi) / 2; if (!go(mid, y)) return why; (past(y) ? hi : lo) = mid; }
                if (!go(hi, y) || stateOn(G, SA.Value(y[0], y[1])) == TopAbs_OUT || (!wall.IsNull() && hi >= first)) continue;
                first = hi;
                wall = G;
            }
            if (!wall.IsNull() && !go(first, to)) return why;
            if ((to[0] - edge) * (far2 - edge) < 0 && SA.Value(to[0], to[1]).Distance(SA.Value(edge, to[1])) > kHbSame) return why; // down on the face after all
            x = to;
            std::copy(t, t + 4, way);
            h = std::min(1.5 * h, W / 32);
        }
        if (wall.IsNull()) return why;
        const TopoDS_Vertex at = vertexAt(SA.Value(x[0], x[1])), was = p.from;
        for (int k = 0; k < 2; ++k) {
            Strip& st = strips[of[k].first];
            const int e = of[k].second;
            std::vector<Piece>& ps = st.end[e];
            for (Piece& o : ps) if (o.onBlend && o.to.IsSame(p.to)) { o.from = at; o.u0 = x[0]; o.v0 = x[1]; o.a = SB.at(x[2], x[3]); }
            if (!was.IsNull()) ps.erase(std::remove_if(ps.begin(), ps.end(), [&](const Piece& o) { return !o.onBlend && (o.from.IsSame(was) || o.to.IsSame(was)); }), ps.end());
            const double u = x[2 * k], v = x[2 * k + 1];
            if (L[k]->past[s[k]].IsSame(wall) && P[k]->S.Value(u, v).Distance(P[k]->S.Value(s[k] ? P[k]->ub : P[k]->ua, v)) <= kHbSame) { st.stop[e][s[k]] = {true, v, at, {}, 0, {}}; continue; } // its contact is on that wall already
            if (st.off[e]) return why;
            st.off[e] = 1 << s[k];
            st.stop[e][s[k]] = Stop();
            st.lineEnd[e][s[k]] = {{v, {}, 0, F, wall, u, {}, at}, {}};
        }
        if (debug) { const gp_Pnt q = BRep_Tool::Pnt(at); std::printf("    a corner past its face's rim: its line ends at (%.8g %.8g %.8g)\n", q.X() * 1e3, q.Y() * 1e3, q.Z() * 1e3); }
    }
    return {};
}

// Two flats that meet: the strip between them has no length, only the edge they share. And chains that end in a point.
std::string BlendStitch::emptyStrips() {
    for (size_t i = 0; i < strips.size(); ++i) {
        Strip& st = strips[i];
        const int c0 = chains[i].corner[0], c1 = chains[i].corner[1];
        if (c0 < 0 || c1 < 0 || !corners[c0].flat || !corners[c1].flat) continue;
        const bool a = st.stop[0][0].at.IsSame(st.stop[1][0].at), b = st.stop[0][1].at.IsSame(st.stop[1][1].at);
        if (st.patch.size() == 1 && !a && !b && (st.stop[0][0].v >= st.stop[1][0].v || st.stop[0][1].v >= st.stop[1][1].v)) return "two corners leave no room between them (too large?)";
        if (!a || !b) continue;
        st.empty = true;
        st.end[1].clear();
    }

    for (Strip& st : strips) for (int e = 0; e < 2; ++e) if (st.chain->pinch[e]) {
        TopoDS_Vertex v = chainEnd(st, e == 0);
        for (Stop& at : st.stop[e]) at = {true, e ? st.patch.back().v1 : st.patch.front().v0, v, {}, 0, {}};
    }
    return {};
}

// The border between two faces run on past its end at V (at `end` on its curve) to w there, where q is: a new edge of both. Null if it can't be made.
TopoDS_Edge BlendStitch::runOn(const TopoDS_Edge& e, const TopoDS_Vertex& V, double end, double w, const TopoDS_Vertex& q, const TopoDS_Face& C, const TopoDS_Face& next, gp_Pnt2d (&tip)[2]) {
    // As a curve of its own, through the edge's curve as it goes on (a bounded curve can't be used past its ends), from the
    // vertex at 0 to the crossing at 1.
    double f, l;
    const Handle(Geom_Curve) hc = BRep_Tool::Curve(e, f, l);
    const int m = 8;
    Handle(TColgp_HArray1OfPnt) pts = new TColgp_HArray1OfPnt(1, m + 1);
    Handle(TColStd_HArray1OfReal) ps = new TColStd_HArray1OfReal(1, m + 1);
    for (int k = 0; k <= m; ++k) { pts->SetValue(k + 1, hc->Value(end + (w - end) * k / m)); ps->SetValue(k + 1, double(k) / m); }
    GeomAPI_Interpolate run(pts, ps, false, gp::Resolution()); // the tolerance only refuses equal points: a run-on can be under a micron long
    run.Perform();
    if (!run.IsDone()) return {};
    const TopoDS_Edge seg = makeEdge(run.Curve(), 0, 1, V, q);
    const TopoDS_Face two[2] = {C, next};
    for (int k = 0; k < 2; ++k) { // starts where the old edge ends; its own end is then the crossing on that face
        const Handle(Geom2d_Curve) pc = hbOnSurface(run.Curve(), 0, 1, BRep_Tool::Surface(two[k]));
        if (pc.IsNull()) return {};
        const gp_Pnt2d at = uvOn(e, two[k], end);
        tip[k] = pc->Value(1).Translated(gp_Vec2d(pc->Value(0), at));
        if (!onFace(seg, joined(pc, 0, 1, two[k], at, tip[k]), two[k], 0, 1)) return {};
    }
    newEdges.push_back({seg, {C, next}});
    return seg;
}

// Where two curves cross, from a guess on each, by Newton (either may run on past its ends).
void BlendStitch::crossLines(const Handle(Geom_Curve)& a, double& w, const Handle(Geom_Curve)& b, double& v) {
    gp_Pnt p, q; gp_Vec dp, dq;
    for (int it = 0; it < 50; ++it) {
        a->D1(w, p, dp);
        b->D1(v, q, dq);
        const gp_Vec gap(q, p);
        const double pp = dp.Dot(dp), pq = dp.Dot(dq), qq = dq.Dot(dq), det = pp * qq - pq * pq;
        if (det <= 1e-18 * pp * qq) break;
        const double dw = (pq * gap.Dot(dq) - qq * gap.Dot(dp)) / det, dv = (pp * gap.Dot(dq) - pq * gap.Dot(dp)) / det;
        w += dw;
        v += dv;
        if (std::abs(dw) * std::sqrt(pp) + std::abs(dv) * std::sqrt(qq) <= 1e-14) break;
    }
}

// One side's contact of one chain, walked from its start to its end: runs, each on one face over part of one patch.
class BlendStitch::ContactWalk {
public:
    ContactWalk(BlendStitch& stitch, Strip& st, int s)
        : stitch(stitch), st(st), s(s), links(st.chain->links), patch(st.patch), n((int)links.size()), closed(st.chain->closed), from(st.stop[0][s]), until(st.stop[1][s]), out(st.side[s]) {}
    std::string run();

private:
    enum class Go { On, Again, Done, Failed }; // On: nothing of the kind here; Again: on from where it is now; Done: this patch's contact is whole
    struct Joint {
        TopoDS_Edge on; // the edge the joint with the next patch is on
        double w = 0;
        TopoDS_Face onto; // the wall the next patch's contact starts on, when that isn't this one
        TopoDS_Vertex at; // the next patch's contact is held on a border edge: where that starts
    };

    BlendStitch& stitch;
    Strip& st;
    const int s;
    const std::vector<HbLink>& links;
    const std::vector<Patch>& patch;
    const int n;
    const bool closed;
    const Stop &from, &until;
    Side& out;

    // Where the walk is.
    int k = 0;           // the patch
    TopoDS_Face X;       // the face
    TopoDS_Vertex at;    // the point
    TopoDS_Edge entry;   // the edge that's on, if any
    double entryW = 0;
    double v = 0;        // along the patch
    TopoDS_Vertex begun; // a closed chain: where it started, and ends
    std::string why;     // it failed

    // This patch's contact.
    bool toEnd = false; // it stops at a known point
    double mid = 0;
    int step = 0;
    TopoDS_Edge touched;
    std::vector<Hit> hits;
    const Hit* next = nullptr;
    gp_Pnt here, end;
    double vEnd = 0;
    Joint joint;
    std::vector<TopoDS_Edge> brinks; // for each patch, the edge of its wall that its contact runs along, if any
    std::vector<TopoDS_Edge> rims;   // or a sheet's open border: no face beyond to end on, so it stays on the wall, and never crosses that
    int begin = 0;                   // the first patch it is on its wall over

    Go fail(const char* what) { why = what; return Go::Failed; }
    Go overPatch();
    static double distanceTo(const Handle(Geom_Curve)& c, const gp_Pnt& p, double lo, double hi, double& v);
    static bool farFrom(const Handle(Geom_Curve)& c, const gp_Pnt& p, double d);
    std::vector<TopoDS_Face> around(const TopoDS_Face& F);
    static bool holds(const TopoDS_Face& F, const gp_Pnt& p);
    TopoDS_Face grownAt(int k);
    TopoDS_Edge alongEdge(int k);
    TopoDS_Edge edgeAt(const TopoDS_Face& X, const gp_Pnt& p, double& w);
    bool levelWith(const TopoDS_Edge& e, const TopoDS_Face& F, double d);
    static bool isSeam(const TopoDS_Edge& e, const TopoDS_Face& F);
    bool crossings(const Patch& P, const TopoDS_Face& X, double from, std::vector<Hit>& hits, int s);
    bool runsOut(bool atEnd, const TopoDS_Vertex& V, const gp_Vec& T, const Hit* out);
    class LooseEnd;
    bool loose(bool atEnd, const TopoDS_Face& on, Hit& h, TopoDS_Vertex& stop, const Hit* out);
    Go atMitre();
    Go aboutPoint();
    Go alongBrink(const TopoDS_Edge& brink, const TopoDS_Face& W);
    bool noRoom();
    bool comesOn(const Hit& h) const;
    bool isOpen(int e) const;
    bool offWall(int k, int e);
    Go endsAtJoint();
    Go start();
    Go goOn();
    bool leaves(const Hit& h) const;
    Go findCrossings();
    Go looseStart();
    Go noLength();
    Go nextCrossing();
    Go borderUnder();
    Go toChainEnd();
    Go findJoint();
    Go toJoint();
    Go looseEnd();
    Go touches();
    Go crossEdge();
};

double BlendStitch::ContactWalk::distanceTo(const Handle(Geom_Curve)& c, const gp_Pnt& p, double lo, double hi, double& v) {
    double best = 1e300;
    GeomAPI_ProjectPointOnCurve pr(p, c, lo, hi);
    if (pr.NbPoints() > 0) { best = pr.LowerDistance(); v = pr.LowerDistanceParameter(); }
    for (double e : {lo, hi}) if (const double d = p.Distance(c->Value(e)); d < best) { best = d; v = e; }
    return best;
}

// Whether p is further than d from the box round a curve's poles, which holds all of it: sure at once, where measuring takes a
// search. Twice d, so that rounding can't matter.
bool BlendStitch::ContactWalk::farFrom(const Handle(Geom_Curve)& c, const gp_Pnt& p, double d) {
    const Handle(Geom_BSplineCurve) b = Handle(Geom_BSplineCurve)::DownCast(c);
    if (b.IsNull()) return false;
    gp_XYZ lo(1e300, 1e300, 1e300), hi(-1e300, -1e300, -1e300);
    for (int i = 1; i <= b->NbPoles(); ++i) for (int k = 1; k <= 3; ++k) { const double x = b->Pole(i).Coord(k); lo.SetCoord(k, std::min(lo.Coord(k), x)); hi.SetCoord(k, std::max(hi.Coord(k), x)); }
    for (int k = 1; k <= 3; ++k) if (p.Coord(k) < lo.Coord(k) - 2 * d || p.Coord(k) > hi.Coord(k) + 2 * d) return true;
    return false;
}

// The faces the contact may lie on: the wall and those running on smoothly from it.
std::vector<TopoDS_Face> BlendStitch::ContactWalk::around(const TopoDS_Face& F) {
    return smoothlyFrom(F, [&](const TopoDS_Edge& e) { return stitch.isChainEdge(e); }, [&](const TopoDS_Edge& e, const TopoDS_Face& of) { return stitch.across(e, of); });
}

bool BlendStitch::ContactWalk::holds(const TopoDS_Face& F, const gp_Pnt& p) {
    gp_Pnt on;
    faceNormalAt(F, p, &on);
    return on.Distance(p) <= hbReach(F) && stateOn(F, p) == TopAbs_IN;
}

// A face that grows has it outside its border as it is, all along.
TopoDS_Face BlendStitch::ContactWalk::grownAt(int k) { return links[k].grows[s] ? links[k].past[s] : TopoDS_Face(); }

// Whether what is d away from a face's edge is on it: no further than the edge really is off its faces. Further, there's a strip of face between.
bool BlendStitch::ContactWalk::levelWith(const TopoDS_Edge& e, const TopoDS_Face& F, double d) {
    return d <= kHbSame || (d <= BRep_Tool::Tolerance(e) && d <= hbOff(e, F, stitch.across(e, F)));
}

// The wall's edge the contact runs along over the whole of patch k: a wall exactly as high as the blend, or held at its far edge.
TopoDS_Edge BlendStitch::ContactWalk::alongEdge(int k) {
    if (links[k].heldOn == s) return links[k].brink;
    const TopoDS_Face& F = links[k].on[s]; // its wall, also where it ends on the face beyond: just past it they meet right on that edge
    const Patch& P = patch[k];
    for (TopExp_Explorer x(F, TopAbs_EDGE); x.More(); x.Next()) {
        const TopoDS_Edge e = TopoDS::Edge(x.Current());
        if (stitch.isChainEdge(e) || BRep_Tool::Degenerated(e)) continue;
        double f, l;
        const Handle(Geom_Curve) ec = BRep_Tool::Curve(e, f, l);
        if (ec.IsNull()) continue;
        const double said = std::max(BRep_Tool::Tolerance(e), kHbSame); // further than that it isn't level, whatever the edge really is
        if (closed && n == 1) { // round and round: both ends are one point
            double at = 0, most = 0;
            for (int i = 0; i < 16 && most <= said; ++i) most = std::max(most, distanceTo(P.c[s], ec->Value(f + (l - f) * i / 16), P.on0[s], P.on1[s], at));
            if (levelWith(e, F, most)) return e;
            continue;
        }
        // It has to be on the edge from the patch's one end to the other; at a loose end, as far as the edge goes.
        double g0 = 0, g1 = 0, w = 0;
        if (!closed && ((k == 0 && !from.set) || (k == n - 1 && !until.set))) {
            distanceTo(P.c[s], ec->Value(f), P.run0[s], P.run1[s], g0);
            distanceTo(P.c[s], ec->Value(l), P.run0[s], P.run1[s], g1);
        }
        const double c0 = k > 0 || closed ? P.on0[s] : from.set ? from.v : std::min(g0, g1), c1 = k < n - 1 || closed ? P.on1[s] : until.set ? until.v : std::max(g0, g1);
        if (!(c1 > c0) || P.c[s]->Value(c0).Distance(P.c[s]->Value(c1)) <= kHbSame) continue;
        if (e.IsSame(links[k].level[s])) return e;
        if (farFrom(ec, P.c[s]->Value(c0), said)) continue;
        double most = 0;
        for (int i = 0; i <= 8 && most <= said; ++i) most = std::max(most, distanceTo(ec, P.c[s]->Value(c0 + (c1 - c0) * i / 8), f, l, w));
        if (levelWith(e, F, most)) return e;
    }
    return {};
}

// The face's edge a point lies on, if any.
TopoDS_Edge BlendStitch::ContactWalk::edgeAt(const TopoDS_Face& X, const gp_Pnt& p, double& w) {
    for (TopExp_Explorer x(X, TopAbs_EDGE); x.More(); x.Next()) {
        const TopoDS_Edge e = TopoDS::Edge(x.Current());
        if (stitch.isChainEdge(e) || BRep_Tool::Degenerated(e)) continue;
        double f, l;
        const Handle(Geom_Curve) ec = BRep_Tool::Curve(e, f, l);
        if (!ec.IsNull() && !farFrom(ec, p, std::max(BRep_Tool::Tolerance(e), kHbSame)) && levelWith(e, X, distanceTo(ec, p, f, l, w))) return e;
    }
    return {};
}

bool BlendStitch::ContactWalk::isSeam(const TopoDS_Edge& e, const TopoDS_Face& F) { return BRep_Tool::IsClosed(e, F) == Standard_True; }

// Every place a contact crosses an edge of a face, in the face's parameters. Round a closed face the curve comes back
// a whole turn on, so each turn is looked at.
bool BlendStitch::ContactWalk::crossings(const Patch& P, const TopoDS_Face& X, double from, std::vector<Hit>& hits, int s) { // from: where it comes onto the face; s: whose contact
    const Handle(Geom_Surface) XS = BRep_Tool::Surface(X);
    Handle(Geom2d_Curve) pc = hbOnSurface(P.c[s], from, P.run1[s], XS);
    if (pc.IsNull()) return false;
    double du, dv;
    hbTurns(XS, du, dv);
    const int us = du > 0 ? 1 : 0, vs = dv > 0 ? 1 : 0;
    for (int a = -us; a <= us; ++a) for (int b = -vs; b <= vs; ++b) {
        Handle(Geom2d_Curve) turn = pc;
        if (a || b) turn = Handle(Geom2d_Curve)::DownCast(pc->Translated(gp_Vec2d(a * du, b * dv)));
        for (TopExp_Explorer x(X, TopAbs_EDGE); x.More(); x.Next()) {
            const TopoDS_Edge e = TopoDS::Edge(x.Current());
            if (stitch.isChainEdge(e) || BRep_Tool::Degenerated(e)) continue;
            double pf, pl;
            const Handle(Geom2d_Curve) epc = BRep_Tool::CurveOnSurface(e, X, pf, pl);
            if (epc.IsNull()) continue;
            if (!a && !b) { // right through one of its ends: found there, whatever the intersection makes of it
                TopoDS_Vertex g[2];
                TopExp::Vertices(TopoDS::Edge(e.Oriented(TopAbs_FORWARD)), g[0], g[1]);
                for (int i = 0; i < 2; ++i) { double w = 0; if (!g[i].IsNull() && !farFrom(P.c[s], BRep_Tool::Pnt(g[i]), kHbSame) && distanceTo(P.c[s], BRep_Tool::Pnt(g[i]), P.run0[s], P.run1[s], w) <= kHbSame) hits.push_back({w, e, i ? pl : pf, X}); }
            }
            double f, l;
            const Handle(Geom_Curve) ec = BRep_Tool::Curve(e, f, l);
            for (auto [on, onEdge] : hbCrossings(turn, epc, pf, pl, XS)) {
                double w = on;
                if (P.c[s]->IsPeriodic()) w += std::round(((P.run0[s] + P.run1[s]) / 2 - w) / P.c[s]->Period()) * P.c[s]->Period();
                if (!ec.IsNull()) { // the edge in the face's parameters is only as close to the edge itself as the part is accurate: where that one is, if that's another place
                    double w2 = w, onEdge2 = onEdge;
                    crossLines(P.c[s], w2, ec, onEdge2);
                    if (onEdge2 >= pf && onEdge2 <= pl && P.c[s]->Value(w2).Distance(P.c[s]->Value(w)) > kHbSolved && P.c[s]->Value(w2).Distance(ec->Value(onEdge2)) < P.c[s]->Value(w).Distance(ec->Value(onEdge))) w = w2, onEdge = onEdge2;
                }
                if (w >= P.run0[s] && w <= P.run1[s]) hits.push_back({w, e, onEdge, X});
            }
        }
    }
    // It crosses a border only if it's clear of it on the far side, before or after: a border is a little wavy, and a contact
    // nearly level with one comes within the modelling resolution of it again and again without ever getting past it.
    hits.erase(std::remove_if(hits.begin(), hits.end(), [&](const Hit& h) {
        double f, l;
        const Handle(Geom_Curve) ec = BRep_Tool::Curve(h.on, f, l);
        if (ec.IsNull() || isSeam(h.on, X)) return false;
        for (int way : {-1, 1}) {
            const int k = (int)(&P - patch.data());
            const double end = way < 0 ? (k > 0 || closed ? P.on0[s] : P.run0[s]) : k < n - 1 || closed ? P.on1[s] : P.run1[s];
            if (way < 0 ? h.v < end : h.v > end) return false; // past the joint
            if (P.c[s]->Value(h.v).Distance(P.c[s]->Value(end)) <= kHbSame) return false; // right at the end: the joint is on it
            for (double part = 1e-6;; part = std::min(part * 1.5, 1.0)) {
                const gp_Pnt q = P.c[s]->Value(h.v + (end - h.v) * part);
                double w = 0;
                const double off = distanceTo(ec, q, f, l, w);
                if (off > kHbSame) {
                    gp_Pnt p; gp_Vec t;
                    ec->D1(w, p, t);
                    if (t.Magnitude() < 1e-300 || std::abs(gp_Vec(p, q).Normalized().Dot(t.Normalized())) > 0.5) { if (way < 0) break; return false; } // past the border's own end: it may go out there, but coming from there it was never in
                    if (gp_Vec(p, q).Dot(hbInwardAlong(X, h.on, w, p, t.Normalized(), kHbLoose)) <= 0) return false;
                    break;
                }
                if (part >= 1) break; // level with it all the way
            }
        }
        return true;
    }), hits.end());
    return true;
}

// A sheet's loose end where the walls' borders set out from the edge's end V to either side of square: the other contact
// has left its wall by then, over its border from V, and this one goes on to where it leaves its own over the border
// from V there (out). Stopped square, it cut a notch into the longer wall.
bool BlendStitch::ContactWalk::runsOut(bool atEnd, const TopoDS_Vertex& V, const gp_Vec& T, const Hit* out) {
    const HbOpening& open = st.opening[atEnd];
    auto overBorder = [&](const Hit& h, int k) { return std::any_of(open.border[k].begin(), open.border[k].end(), [&](const TopoDS_Edge& e) { return e.IsSame(h.on); }); };
    if (open.longer != s || !out || !overBorder(*out, s)) return false;
    const int o = 1 - s;
    int j = atEnd ? n - 1 : 0;
    double v = (patch[j].v0 + patch[j].v1) / 2;
    TopoDS_Face X = links[j].on[o];
    const std::vector<TopoDS_Face> on = around(X);
    bool left = std::none_of(on.begin(), on.end(), [&](const TopoDS_Face& F) { return holds(F, patch[j].c[o]->Value(v)); }); // before the middle already: the last place it did
    for (;;) { // out along the other contact, over the faces running on smoothly from its wall
        const Patch& P = patch[j];
        std::vector<Hit> hits;
        if (!crossings(P, X, P.run0[o], hits, o)) return false;
        const Hit* next = nullptr;
        for (const Hit& h : hits) if ((atEnd != left ? h.v > v : h.v < v) && (!next || std::abs(h.v - v) < std::abs(next->v - v))) next = &h;
        if (!next && left && j != (atEnd ? 0 : n - 1)) { // on the patch before that, then
            j += atEnd ? -1 : 1;
            X = links[j].on[o];
            v = atEnd ? patch[j].on1[o] : patch[j].on0[o];
            continue;
        }
        if (!next) return false;
        const TopoDS_Face G = stitch.across(next->on, X);
        const gp_Pnt p = P.c[o]->Value(next->v);
        if (!G.IsNull() && smoothAt(X, G, p)) { X = G; v = next->v; left = false; continue; }
        return overBorder(*next, o) && gp_Vec(BRep_Tool::Pnt(V), p).Dot(T) <= kHbSame;
    }
}

// At a loose end the walls may go on past it: their border there turns away from the contact, or straight on (a boss's
// corner over a wider plate). The blend then ends on the face across the end instead: the contact stops where it
// meets that face's surface, and a new edge from the chain's end to there parts the two faces.
// A blend wider than its wall: that edge goes over the wall to its far border, and a second one on down the face beyond.
// With no face there (a sheet), it stops square to the edge, unless it has left the sheet by then, at `out`, or runs on to it (runsOut).
// A contact's loose end off the wall's own edges: where a face across the chain's end, run on, meets it (or a square cut does), and the
// new edge from the chain's end to there.
class BlendStitch::ContactWalk::LooseEnd {
public:
    LooseEnd(ContactWalk& walk, bool atEnd, const TopoDS_Face& on, Hit& h, TopoDS_Vertex& stop, const Hit* out)
        : walk(walk), stitch(walk.stitch), s(walk.s), atEnd(atEnd), on(on), h(h), stop(stop), out(out), own(atEnd ? walk.links.back() : walk.links.front()),
          L(atEnd ? (own.after.empty() ? own : own.after.back()) : (own.before.empty() ? own : own.before.front())), P(atEnd ? walk.patch.back() : walk.patch.front()),
          W(!own.past[s].IsNull() && on.IsSame(own.past[s]) ? own.on[s] : on), V(stitch.chainEnd(walk.st, !atEnd)), from(V), at0(BRep_Tool::Pnt(V)), stops(walk.st.chain->cut[atEnd]),
          v0(atEnd ? P.v1 : P.v0), mid((P.v0 + P.v1) / 2), c(new Geom_TrimmedCurve(P.c[s], P.run0[s], P.run1[s])) {}
    bool run() {
        BRep_Tool::Curve(L.edge, u0, u1)->D1(atEnd != L.rev ? u1 : u0, E, T);
        if (walk.st.chain->onward[atEnd].side == s) return stopsAtStep();
        if (!growsThere()) return false;
        nearestFace();
        return endsThere() && goesNewWay() && makeEdges();
    }

private:
    // One edge, along what F and G share, from `from` (at uv in their parameters, where that's known) to `K`.
    bool shared(const TopoDS_Face& F0, const TopoDS_Vertex& from, const gp_Pnt& K, const TopoDS_Vertex& end, const gp_Pnt2d (&uv)[2], TopoDS_Edge& seg, double& to) {
        const gp_Pnt at0 = BRep_Tool::Pnt(from);
        const gp_Vec chord(at0, K), d = chord.Normalized();
        const int m = 16;
        std::vector<double> w(m + 1), xyz;
        for (int i = 0; i <= m; ++i) {
            w[i] = double(i) / m;
            gp_Pnt p = at0.Translated(chord * w[i]);
            if (!goesOn.IsNull()) p = goesOn->Value(goes0 + (goes1 - goes0) * w[i]);
            for (int it = 0; it < 40 && i > 0 && i < m && goesOn.IsNull(); ++it) {
                gp_Pnt q1, q2;
                const gp_Vec n1 = faceNormalAt(F0, p, &q1), n2 = faceNormalAt(G, p, &q2);
                const double det = n1.Dot(n2.Crossed(d)), o1 = gp_Vec(p, q1).Dot(n1), o2 = gp_Vec(p, q2).Dot(n2), o3 = gp_Vec(p, at0.Translated(chord * w[i])).Dot(d);
                if (std::abs(det) < 1e-9) return false;
                const gp_Vec by = (n2.Crossed(d) * o1 + d.Crossed(n1) * o2 + n1.Crossed(n2) * o3) / det;
                p.Translate(by);
                if (by.Magnitude() <= 1e-13) break;
            }
            xyz.insert(xyz.end(), {p.X(), p.Y(), p.Z()});
        }
        Handle(Geom_Curve) line = new Geom_Line(at0, gp_Dir(d));
        to = chord.Magnitude();
        bool even = true;
        for (int i = 1; i < m && even; ++i) even = line->Value(to * w[i]).Distance(gp_Pnt(xyz[3 * i], xyz[3 * i + 1], xyz[3 * i + 2])) <= kHbSolved;
        if (!even) {
            line = hbSpline(w, xyz);
            to = 1;
        }
        seg = stitch.makeEdge(line, 0, to, from, end);
        std::vector<TopoDS_Face> both{F0};
        if (!square) both.push_back(G);
        stitch.newEdges.push_back({seg, both});
        for (size_t i = 0; i < both.size(); ++i) { // on each from where its border comes to the start
            const TopoDS_Face& F = both[i];
            gp_Pnt2d corner = uv[i];
            const Handle(Geom2d_Curve) pc = hbOnSurface(line, 0, to, BRep_Tool::Surface(F));
            if (pc.IsNull()) return false;
            for (int any = 0; any < 2; ++any) for (TopExp_Explorer x(F, TopAbs_EDGE); x.More() && corner.X() > 1e299; x.Next()) {
                if (!any && (stitch.isChainEdge(x.Current()) || BRep_Tool::IsClosed(TopoDS::Edge(x.Current()), F))) continue; // at a seam: on the side that stays
                TopoDS_Vertex g0, g1;
                TopExp::Vertices(TopoDS::Edge(x.Current().Oriented(TopAbs_FORWARD)), g0, g1);
                double a, b;
                BRep_Tool::Range(TopoDS::Edge(x.Current()), a, b);
                if (g0.IsSame(from) || g1.IsSame(from)) corner = stitch.uvOn(TopoDS::Edge(x.Current()), F, g0.IsSame(from) ? a : b);
            }
            if (!stitch.onFace(seg, stitch.joined(pc, 0, to, F, corner, stitch.nowhere), F, 0, to)) return false;
        }
        return true;
    }
    ContactWalk& walk;
    BlendStitch& stitch;
    const int s;
    const bool atEnd;
    const TopoDS_Face& on; // the face it ends on
    Hit& h;
    TopoDS_Vertex& stop;
    const Hit* out;       // where it leaves that by its own edges, if it does
    const HbLink &own, &L;
    const Patch& P;
    const TopoDS_Face W;  // the wall it starts on
    const TopoDS_Vertex V; // the chain's end
    TopoDS_Vertex from;    // where the new edge starts
    const gp_Pnt at0;
    const size_t had = stitch.newEdges.size(); // turned down, it leaves none behind
    const bool stops;      // the chain stops part-way along its edge: square to it
    const double v0, mid;
    const Handle(Geom_Curve) c;
    double u0 = 0, u1 = 0; // the edge's own range
    gp_Pnt E;              // its end there, and its way
    gp_Vec T;
    bool cross = false;    // a border of the wall goes toward the contact there
    TopoDS_Face only;      // the wall itself ends at that face: only on the face beyond the wall does it grow, from where their borders meet
    bool bare = false;     // or at no face, on a sheet: the plate's own open border grows from there
    double best = 1e300;
    Handle(Geom_Curve) goesOn; // the border going on, and from where to where on it
    double goes0 = 0, goes1 = 0;
    bool square = false;
    TopoDS_Face G;             // the face across the end
    gp_Pnt K, contact;         // where the new edge ends on the wall, and the contact
    TopoDS_Edge border;        // between the wall and the face beyond
    double borderW = 0;

    // Where the contact comes to that face first.
    void meetFace(const TopoDS_Face& face) {
        for (const HbPierce& x : hbPierce(c, P.run0[s], P.run1[s], face)) {
            if ((x.w < mid) == atEnd || std::abs(x.w - v0) >= best) continue;
            best = std::abs(x.w - v0);
            h.v = x.w;
            h.cap = face;
            goesOn.Nullify();
        }
    }
    void meetSquare() {
        TopoDS_Face flat;
        stitch.B.MakeFace(flat, new Geom_Plane(at0, gp_Dir(T)), kHbSame);
        meetFace(flat);
    }
    // The wall on this side runs on past the edge's end under the next blend, and the other one steps back there. Each blend's contact
    // stops at the face across the step (square to the edge, on a sheet with none), and what the wall has between the two borders
    // that face from now on. The walls nest at a step, so the blends do, and neither covers the other's end.
    bool stopsAtStep() {
        const HbChain::Onward& next = walk.st.chain->onward[atEnd];
        const HbLink& M = stitch.chains[next.chain].linkAt(next.end);
        std::vector<TopoDS_Face> beside = walk.around(W);
        beside.insert(beside.end(), {L.Fa, L.Fb, M.Fa, M.Fb});
        for (int i = 1; i <= stitch.solidFaces.Extent(); ++i) {
            const TopoDS_Face face = TopoDS::Face(stitch.solidFaces(i));
            bool there = false;
            for (TopExp_Explorer x(face, TopAbs_VERTEX); x.More() && !there; x.Next()) there = x.Current().IsSame(V);
            if (there && std::none_of(beside.begin(), beside.end(), [&](const TopoDS_Face& o) { return o.IsSame(face); })) meetFace(face);
        }
        square = best > 1e299 && stitch.sheet;
        if (square) meetSquare();
        if (best > 1e299 || (out && (atEnd ? h.v > out->v : h.v < out->v))) return false;
        contact = P.c[s]->Value(h.v);
        if (double w = 0; !walk.edgeAt(on, contact, w).IsNull()) return false; // on a border the wall has already
        G = h.cap;
        if (square) h.cap.Nullify();
        h.on.Nullify();
        h.face = on;
        stop = stitch.vertexAt(contact);
        const Strip::Step& other = stitch.strips[next.chain].step[next.end];
        walk.st.step[atEnd] = {stop, on, h.cap, &h};
        if (other.at.IsNull() || other.at.IsSame(stop)) return true; // the other blend comes later, or is just as wide on this wall
        TopoDS_Edge seg;
        if (!other.on.IsSame(on) || !other.across.IsSame(h.cap) || !shared(on, other.at, contact, stop, {stitch.nowhere, stitch.nowhere}, seg, h.w)) { stitch.newEdges.resize(had); return false; }
        h.on = other.hit->on = seg;
        other.hit->w = 0;
        return true;
    }
    bool growsThere() {
        const double u = atEnd != L.rev ? u1 : u0;
        const gp_Vec in = hbInwardAlong(W, L.edge, u, E, T.Normalized(), kHbLoose);
        bool borders = false;
        for (TopExp_Explorer x(W, TopAbs_EDGE); x.More(); x.Next()) {
            const TopoDS_Edge e = TopoDS::Edge(x.Current());
            if (stitch.isChainEdge(e) || BRep_Tool::Degenerated(e) || BRep_Tool::IsClosed(e, W)) continue;
            TopoDS_Vertex g0, g1;
            TopExp::Vertices(TopoDS::Edge(e.Oriented(TopAbs_FORWARD)), g0, g1);
            if (!g0.IsSame(V) && !g1.IsSame(V)) continue;
            borders = true;
            double a, b;
            const Handle(Geom_Curve) c = BRep_Tool::Curve(e, a, b);
            gp_Pnt q; gp_Vec d;
            c->D1(g0.IsSame(V) ? a : b, q, d);
            if (d.Magnitude() < 1e-300) return false;
            cross |= d.Normalized().Dot(in) * (g0.IsSame(V) ? 1 : -1) > kHbSquare; // toward the contact: they cross
        }
        // The wall itself ends at that face: only on the face beyond the wall does it grow, from where their borders meet.
        if (cross && !W.IsSame(on)) for (TopExp_Explorer x(W, TopAbs_EDGE); x.More() && only.IsNull() && !bare; x.Next()) {
            const TopoDS_Edge e = TopoDS::Edge(x.Current());
            TopoDS_Vertex g0, g1;
            TopExp::Vertices(e, g0, g1);
            if (stitch.isChainEdge(e) || (!g0.IsSame(V) && !g1.IsSame(V)) || (stitch.across(e, W).IsNull() && (!stitch.sheet || stops))) continue;
            const TopoDS_Vertex far2 = g0.IsSame(V) ? g1 : g0;
            for (TopExp_Explorer y(on, TopAbs_VERTEX); y.More(); y.Next()) if (y.Current().IsSame(far2)) { from = far2; only = stitch.across(e, W); bare = only.IsNull(); }
        }
        if (!borders || (cross && !stitch.sheet && !stops && only.IsNull())) return false;
        return true;
    }
    // The face across the end the contact comes to first.
    void nearestFace() {
        const std::vector<TopoDS_Face> ours = walk.around(W);
        for (int i = 1; i <= stitch.solidFaces.Extent() && (!cross || !only.IsNull()) && !stops; ++i) {
            const TopoDS_Face G = TopoDS::Face(stitch.solidFaces(i));
            const bool own2 = G.IsSame(L.Fa) || G.IsSame(L.Fb);
            bool there = false, wall = own2;
            for (const TopoDS_Face& o : ours) wall |= o.IsSame(G);
            for (TopExp_Explorer x(G, TopAbs_VERTEX); x.More() && !there; x.Next()) there = x.Current().IsSame(V);
            if (!there || own2 || (!only.IsNull() && !G.IsSame(only))) continue;
            if (smoothAt(W, G, at0)) { // the two only touch: their border goes on past the corner (its own curve), to where it meets the contact
                for (TopExp_Explorer x(W, TopAbs_EDGE); x.More(); x.Next()) {
                    const TopoDS_Edge e = TopoDS::Edge(x.Current());
                    TopoDS_Vertex g0, g1;
                    TopExp::Vertices(TopoDS::Edge(e.Oriented(TopAbs_FORWARD)), g0, g1);
                    if ((!g0.IsSame(V) && !g1.IsSame(V)) || stitch.across(e, W).IsNull() || !stitch.across(e, W).IsSame(G)) continue;
                    double a, b;
                    const Handle(Geom_Curve) line = BRep_Tool::Curve(e, a, b);
                    const double end = g0.IsSame(V) ? a : b;
                    double w = end, v = v0;
                    crossLines(line, w, P.c[s], v);
                    if (line->Value(w).Distance(P.c[s]->Value(v)) > kHbSame || (w > end) != (end == b) || (v < mid) == atEnd || std::abs(v - v0) >= best) continue;
                    best = std::abs(v - v0);
                    h.v = v;
                    h.cap = G;
                    goesOn = line;
                    goes0 = end;
                    goes1 = w;
                }
                continue;
            }
            if (wall) continue;
            meetFace(G);
        }
    }
    // Else a square cut, on a sheet; and whether it leaves the wall before that.
    bool endsThere() {
        square = best > 1e299 && (stitch.sheet || stops);
        if (square && !stops && ((L.over && out) || walk.runsOut(atEnd, V, T.Normalized() * (atEnd != L.rev ? 1 : -1), out))) return false;
        if (square) {
            stitch.B.MakeFace(h.cap, new Geom_Plane(at0, gp_Dir(T)), kHbSame);
            if (stops) { best = 0; h.v = v0; }
            if (!stops) for (const HbPierce& x : hbPierce(c, P.run0[s], P.run1[s], h.cap)) if ((x.w < mid) != atEnd && std::abs(x.w - v0) < best) { best = std::abs(x.w - v0); h.v = x.w; }
        }
        if (best > 1e299) return false;
        if (out && !stops) { // it leaves the wall before that. Where the two are one place, a face there ends it, but a square cut would only leave a sliver
            const bool same = c->Value(h.v).Distance(c->Value(out->v)) <= hbReach(out->on);
            if (same ? square : atEnd ? h.v > out->v : h.v < out->v) return false;
        }
        return true;
    }
    // Whether an edge from the chain's end to there is new: the walls' own border may go there already.
    bool goesNewWay() {
        contact = K = P.c[s]->Value(h.v);
        if (!W.IsSame(on) && only.IsNull() && !bare) {
            double least = 1e300;
            for (TopExp_Explorer x(W, TopAbs_EDGE); x.More() && !h.cap.IsNull(); x.Next()) {
                const TopoDS_Edge e = TopoDS::Edge(x.Current());
                if (stitch.isChainEdge(e) || BRep_Tool::Degenerated(e) || stitch.across(e, W).IsNull() || !stitch.across(e, W).IsSame(on)) continue;
                double a, b;
                const Handle(Geom_Curve) ec = BRep_Tool::Curve(e, a, b);
                for (const HbPierce& x : hbPierce(new Geom_TrimmedCurve(ec, a, b), a, b, h.cap)) if (const gp_Pnt q = ec->Value(x.w); q.Distance(contact) < least) { least = q.Distance(contact); K = q; borderW = x.w; border = e; }
            }
            if (border.IsNull()) return false;
        }
        if (BRep_Tool::Pnt(from).Distance(K) <= kHbSame) return false;
        double w = 0;
        const TopoDS_Edge at = h.cap.IsNull() ? TopoDS_Edge() : walk.edgeAt(W, K, w); // where the wall meets that face already: part-way along the border from the chain's end, or at its far end
        for (TopExp_Explorer x(W, TopAbs_EDGE); x.More() && !stops && only.IsNull() && !bare; x.Next()) { // the walls' own border goes there already
            const TopoDS_Edge e = TopoDS::Edge(x.Current());
            TopoDS_Vertex g0, g1;
            TopExp::Vertices(e, g0, g1);
            if (stitch.isChainEdge(e) || (!g0.IsSame(V) && !g1.IsSame(V))) continue;
            if (!at.IsNull() && e.IsSame(at) && !stitch.across(e, W).IsNull() && stitch.across(e, W).IsSame(h.cap)) return false;
            for (const TopoDS_Vertex& g : {g0, g1}) if (!g.IsSame(V) && BRep_Tool::Pnt(g).Distance(K) <= std::max(kHbSame, BRep_Tool::Tolerance(g))) return false;
        }
        return true;
    }
    // The edge: the points the two surfaces share, square to the way from the chain's end to the contact.
    bool makeEdges() {
        G = h.cap;
        if (square && !stops && stitch.debug) std::printf("    side %d stops square at (%.6g %.6g %.6g): a new border of %.4g mm across its wall\n", s, contact.X() * 1e3, contact.Y() * 1e3, contact.Z() * 1e3, at0.Distance(contact) * 1e3);
        if (square && !stops) stitch.squared.insert({walk.st.chain - stitch.chains.data(), atEnd});
        if (square) h.cap.Nullify();
        double onW = 0;
        TopoDS_Edge seg = border;
        if (!only.IsNull() || bare) {
            seg = walk.edgeAt(on, K, onW);
            if (!seg.IsNull() && !bare && !stitch.across(seg, on).IsNull() && stitch.across(seg, on).IsSame(only)) return false; // their border goes there already
            // The face across the end has an edge there already (a boss flush with its plate's end): what grows takes that much of it over.
            if (const TopoDS_Edge there = seg.IsNull() && !bare ? walk.edgeAt(only, K, onW) : TopoDS_Edge(); !there.IsNull()) {
                stop = stitch.pointOn(there, onW);
                stitch.handOver.push_back({on, only, from, stop, there});
                stitch.passed.Add(from);
                h.on = there;
                h.w = onW;
                h.face = on;
                return true;
            }
            stop = seg.IsNull() ? stitch.vertexAt(K) : stitch.pointOn(seg, onW);
            if (!shared(on, from, K, stop, {stitch.nowhere, stitch.nowhere}, seg, h.w)) { stitch.newEdges.resize(had); return false; }
            stitch.passed.Add(from);
            h.on = seg;
            h.face = on;
            return true;
        }
        if (border.IsNull()) seg = walk.edgeAt(W, K, onW); else onW = borderW;
        const TopoDS_Vertex over = seg.IsNull() ? stitch.vertexAt(K) : stitch.pointOn(seg, onW); // (the chain may end on a closed wall's own seam)
        stop = over;
        if (!shared(W, V, K, over, {stitch.nowhere, stitch.nowhere}, seg, h.w)) { stitch.newEdges.resize(had); return false; }
        goesOn.Nullify();
        stitch.passed.Add(V);
        if (!border.IsNull() && K.Distance(contact) > kHbSame) {
            const gp_Pnt2d uv[2] = {stitch.uvOn(border, on, borderW), stitch.uvOn(seg, G, h.w)};
            stop = stitch.vertexAt(contact);
            if (!shared(on, over, contact, stop, uv, seg, h.w)) { stitch.newEdges.resize(had); return false; }
        }
        h.on = seg;
        h.face = on;
        return true;
    }
};

bool BlendStitch::ContactWalk::loose(bool atEnd, const TopoDS_Face& on, Hit& h, TopoDS_Vertex& stop, const Hit* out) {
    return !(st.off[atEnd] >> s & 1) && LooseEnd(*this, atEnd, on, h, stop, out).run(); // else at a corner: it runs off the wall
}

// No contact there: the ones on either side meet at the mitre's end.
auto BlendStitch::ContactWalk::atMitre() -> Go {
    const Patch& P = patch[k];
    if (at.IsNull()) at = begun = st.miter[k];
    if (!at.IsSame(st.miter[k]) || (k == n - 1 && closed && !at.IsSame(begun))) return fail("the blends beside a corner tighter than them don't meet");
    out.runs.push_back({k, P.on0[s], P.on1[s], TopoDS_Face(), st.peak[k], st.peak[k], {}, 0, {}, 0, {}, st.foldAt(k) != nullptr});
    out.joint.push_back(at);
    entry.Nullify();
    return Go::Done;
}

// It turns about one point: no contact there, the ones on either side meet.
auto BlendStitch::ContactWalk::aboutPoint() -> Go {
    const Patch& P = patch[k];
    const Handle(Geom_Curve)& c = P.c[s];
    if (at.IsNull()) { if (!closed) return fail("a blend turning about a point has a loose end"); at = begun = stitch.vertexAt(c->Value(P.on0[s])); }
    if ((k == 0 && from.set) || (k == n - 1 && until.set)) return fail("a blend turning about a point ends at a corner");
    if (k == n - 1 && closed && !at.IsSame(begun)) return fail("a closed contact doesn't come back to its start");
    out.runs.push_back({k, P.on0[s], P.on1[s], TopoDS_Face(), at, at, {}, 0, {}, 0, {}});
    if (k < n - 1 || closed) out.joint.push_back(at);
    entry.Nullify();
    return Go::Done;
}

// It takes the place of its wall's far edge.
auto BlendStitch::ContactWalk::alongBrink(const TopoDS_Edge& brink, const TopoDS_Face& W) -> Go {
    const Patch& P = patch[k];
    const Handle(Geom_Curve)& c = P.c[s];
    const TopoDS_Face holder = stitch.across(brink, W);
    if (holder.IsNull()) return fail("the face beyond a wall the blend takes whole wasn't found");
    double f, l;
    const Handle(Geom_Curve) ec = BRep_Tool::Curve(brink, f, l);
    TopoDS_Vertex vf, vl;
    TopExp::Vertices(TopoDS::Edge(brink.Oriented(TopAbs_FORWARD)), vf, vl);
    double a = 0, b = 0;
    bool on = true; // the edge runs the chain's way
    if (closed && n == 1) {
        gp_Pnt p, q; gp_Vec d, e;
        ec->D1(f, p, d);
        distanceTo(c, p, P.on0[s], P.on1[s], a);
        if (c->Value(a).Distance(c->Value(P.on0[s])) > 10 * kHbSame) return fail("a rim's far edge starts elsewhere");
        c->D1(a, q, e);
        on = d.Dot(e) > 0;
    } else {
        distanceTo(c, ec->Value(f), P.run0[s], P.run1[s], a);
        distanceTo(c, ec->Value(l), P.run0[s], P.run1[s], b);
        on = a < b;
    }
    TopoDS_Vertex grown[2]; // at a loose end the border may go on past the face across it: only up to there
    const bool g0 = k == 0 && !closed && !from.set && loose(false, W, out.h0, grown[0], nullptr), g1 = k == n - 1 && !closed && !until.set && loose(true, W, out.h1, grown[1], nullptr);
    const double r0 = k == 0 && from.set ? from.v : g0 ? out.h0.v : k == 0 && !closed ? std::min(a, b) : P.on0[s], r1 = k == n - 1 && until.set ? until.v : g1 ? out.h1.v : k == n - 1 && !closed ? std::max(a, b) : P.on1[s];
    double w0 = on ? f : l, w1 = on ? l : f; // the part of it taken: up to a corner's ball, or all of it
    const bool one = closed && n == 1, partStart = !one && (k > 0 || closed || from.set || g0), partStop = !one && (k < n - 1 || closed || until.set || g1);
    if (partStart) distanceTo(ec, c->Value(r0), f, l, w0);
    if (partStop) distanceTo(ec, c->Value(r1), f, l, w1);
    TopoDS_Vertex start = partStart ? stitch.pointOn(brink, w0) : on ? vf : vl, stop = partStop ? stitch.pointOn(brink, w1) : on ? vl : vf;
    // The far edge may pass from one piece to the next a little before or after the joint: the contact goes on
    // along the neighbour's piece, from their shared corner to the joint.
    struct More { TopoDS_Edge e; TopoDS_Face holder; TopoDS_Vertex corner; double v = 0, w = 0, wc = 0; } more[2];
    for (int e = 0; e < 2; ++e) {
        if (one || !(e ? k < n - 1 || closed : k > 0 || closed)) continue;
        TopoDS_Vertex& V = e ? stop : start;
        const double r = e ? r1 : r0;
        if (!V.IsSame(on == (e == 1) ? vl : vf) || BRep_Tool::Pnt(V).Distance(c->Value(r)) <= kHbSame) continue;
        More& m = more[e];
        const int beside = (k + (e ? 1 : n - 1)) % n;
        const TopoDS_Edge b = brinks[beside];
        if (b.IsNull() || b.IsSame(brink)) continue;
        TopoDS_Vertex bf, bl;
        TopExp::Vertices(TopoDS::Edge(b.Oriented(TopAbs_FORWARD)), bf, bl);
        if (!bf.IsSame(V) && !bl.IsSame(V)) continue;
        double g0, g1;
        const Handle(Geom_Curve) bc = BRep_Tool::Curve(b, g0, g1);
        distanceTo(bc, c->Value(r), g0, g1, m.w);
        const TopoDS_Vertex end = stitch.pointOn(b, m.w);
        m.holder = stitch.across(b, links[beside].heldOn == s ? links[beside].brinkOf : links[beside].on[s]);
        if (end.IsSame(V) || m.holder.IsNull() || bc->Value(m.w).Distance(c->Value(r)) > kHbSame) continue;
        distanceTo(c, BRep_Tool::Pnt(V), P.on0[s], P.on1[s], m.v);
        m.wc = bf.IsSame(V) ? g0 : g1;
        m.corner = V;
        m.e = b;
        V = end;
    }
    // The edge at that end of the wall, other than the brink one: where the end curve starts.
    auto endOf = [&](const TopoDS_Vertex& V, double at0, Hit& h) {
        for (TopExp_Explorer x(W, TopAbs_EDGE); x.More(); x.Next()) {
            const TopoDS_Edge e = TopoDS::Edge(x.Current());
            if (e.IsSame(brink) || stitch.isChainEdge(e)) continue;
            TopoDS_Vertex g0, g1;
            TopExp::Vertices(TopoDS::Edge(e.Oriented(TopAbs_FORWARD)), g0, g1);
            if (!g0.IsSame(V) && !g1.IsSame(V)) continue;
            double ef, el;
            BRep_Tool::Range(e, ef, el);
            h = {at0, e, g0.IsSame(V) ? ef : el, W};
            return true;
        }
        return false;
    };
    if ((k == 0 && from.set && !from.at.IsSame(start)) || (k == n - 1 && until.set && !until.at.IsSame(stop))) return fail("a wall is as high as the blend, but not up to a corner");
    if (k == 0 && from.set) at = start;
    else if (k == 0 && closed) begun = start;
    else if (g0) at = start;
    else if (k == 0) { if (!endOf(start, r0, out.h0)) return fail("a wall's end edge wasn't found"); }
    else if (!at.IsNull() && !at.IsSame(start)) {
        if (stitch.debug) { const gp_Pnt p = BRep_Tool::Pnt(at), q = BRep_Tool::Pnt(start); std::printf("    side %d, edge %d: the last contact ends at (%.8g %.8g %.8g), the far edge starts at (%.8g %.8g %.8g)\n", s, k, p.X() * 1e3, p.Y() * 1e3, p.Z() * 1e3, q.X() * 1e3, q.Y() * 1e3, q.Z() * 1e3); }
        return fail("a contact doesn't meet the wall's far edge at a joint");
    }
    if (toEnd && closed && !stop.IsSame(begun)) return fail("a closed contact doesn't come back to its start");
    if (k == n - 1 && !toEnd && !g1 && !endOf(stop, r1, out.h1)) return fail("a wall's end edge wasn't found");
    const double m0 = more[0].e.IsNull() ? r0 : more[0].v, m1 = more[1].e.IsNull() ? r1 : more[1].v;
    if (const More& m = more[0]; !m.e.IsNull()) out.runs.push_back({k, r0, m0, m.holder, start, m.corner, m.e, m.w, m.e, m.wc, m.e});
    out.runs.push_back({k, m0, m1, holder, more[0].e.IsNull() ? start : more[0].corner, more[1].e.IsNull() ? stop : more[1].corner, brink, w0, brink, w1, brink});
    if (const More& m = more[1]; !m.e.IsNull()) out.runs.push_back({k, m1, r1, m.holder, m.corner, stop, m.e, m.wc, m.e, m.w, m.e});
    bool have = false;
    for (const TopoDS_Face& t : stitch.taken) have |= t.IsSame(W);
    if (!have) stitch.taken.push_back(W);
    at = stop;
    entry = more[1].e.IsNull() ? brink : more[1].e;
    entryW = more[1].e.IsNull() ? w1 : more[1].w;
    X.Nullify(); // where it goes on from here is looked up
    if (k < n - 1 || closed) out.joint.push_back(stop);
    return Go::Done;
}

// Whether another blend takes the wall up to its border: from the known end the contact has no way over the wall.
bool BlendStitch::ContactWalk::noRoom() {
    if (n > 1 || from.set == until.set || closed || st.empty || st.chain->narrows[0] || !grownAt(0).IsNull()) return false;
    const Handle(Geom_Curve)& c = patch[0].c[s];
    const Stop& known = from.set ? from : until;
    gp_Pnt p; gp_Vec way;
    c->D1(known.v, p, way);
    if (!from.set) way.Reverse();
    for (const TopoDS_Face& F : around(links[0].wall(s))) {
        double w = 0;
        const TopoDS_Edge e = edgeAt(F, p, w);
        if (e.IsNull() || stitch.across(e, F).IsNull() || smoothAt(F, stitch.across(e, F), p) || !stitch.pointOn(e, w).IsSame(known.at)) continue;
        double f, l; gp_Pnt q; gp_Vec along;
        BRep_Tool::Curve(e, f, l)->D1(w, q, along);
        if (along.Magnitude() < 1e-300 || way.Magnitude() < 1e-300 || way.Normalized().Dot(hbInwardAlong(F, e, w, q, along.Normalized(), kHbLoose)) > kHbSquare) continue;
        (from.set ? out.h1 : out.h0) = {known.v, e, w, F};
        out.runs.push_back({0, known.v, known.v, F, known.at, known.at, e, w, e, w, {}, true});
        return true;
    }
    return false;
}

// Where the first patch's contact starts.
auto BlendStitch::ContactWalk::start() -> Go {
    const Patch& P = patch[k];
    const Handle(Geom_Curve)& c = P.c[s];
    if (noRoom()) return Go::Done;
    X = links[k].wall(s);
    if (from.set) { v = from.v; at = from.at; entry = from.on; entryW = from.w; }
    else if (closed) {
        v = P.on0[s];
        entry = edgeAt(X, c->Value(v), entryW);
        if (entry.IsNull()) at = stitch.vertexAt(c->Value(v));
        else at = stitch.pointOn(entry, entryW);
        begun = at;
    }
    return Go::On;
}

// Where the next patch's contact starts: at the end of the last.
auto BlendStitch::ContactWalk::goOn() -> Go {
    const Patch& P = patch[k];
    const Handle(Geom_Curve)& c = P.c[s];
    const TopoDS_Face& next = links[k].wall(s);
    if (const Strip::Fold* b = st.foldAt(k); b && !b->inside && b->atStart) { at = b->foot; entry.Nullify(); X = next; }
    else if (const Strip::Fold* e = st.foldAt(k - 1); e && !e->inside && !e->atStart && e->s != s) { // where its own contact starts, on the edge between the walls
        X = next;
        entry = edgeAt(X, c->Value(P.run0[s]), entryW);
        at = entry.IsNull() ? stitch.vertexAt(c->Value(P.run0[s])) : stitch.pointOn(entry, entryW);
    }
    if (X.IsNull() || !entry.IsNull() || next.IsSame(X)) X = next; // else the joint is just short of the border between the two: it is crossed from here
    v = grownAt(k - 1).IsNull() ? P.run0[s] : P.on0[s]; // from a face that grew it comes onto its wall right at the joint
    return Go::On;
}

// Whether the walls end at a crossing: the next face stands at an angle.
bool BlendStitch::ContactWalk::leaves(const Hit& h) const {
    const Patch& P = patch[k];
    const Handle(Geom_Curve)& c = P.c[s];
    if (isSeam(h.on, X)) return false;
    const TopoDS_Face G = stitch.across(h.on, X);
    double f, l;
    if (G.IsNull() || !smoothAt(X, G, BRep_Tool::Curve(h.on, f, l)->Value(h.w))) return true;
    // Past the chain's own end it may run on smoothly and still curve away from under the contact (another round
    // of the same wall): the blend then ends on it.
    auto past = [&](double v, int way) { return (h.v - v) * way >= 0 || c->Value(h.v).Distance(c->Value(v)) <= kHbSame; };
    const int way = k == 0 && !closed && !from.set && past(P.v0, -1) ? -1 : k == n - 1 && !closed && !until.set && past(P.v1, 1) ? 1 : 0;
    if (way == 0) return false;
    const double far2 = way < 0 ? P.run0[s] : P.run1[s];
    const gp_Pnt q = c->Value(h.v + (far2 - h.v) / 4);
    gp_Pnt on;
    faceNormalAt(G, q, &on);
    return q.Distance(on) > hbReach(h.on);
}

// Every edge of the face it is on that it crosses.
auto BlendStitch::ContactWalk::findCrossings() -> Go {
    const Patch& P = patch[k];
    const Handle(Geom_Curve)& c = P.c[s];
    hits.clear();
    // Still on the face before its wall (goOn): it comes onto the wall over a border the two share. That's asked of the wall, which
    // it lies on all along: past the border it can be millimetres off the face before.
    if (const TopoDS_Face& wall = links[k].wall(s); k > 0 && step == 0 && !X.IsSame(wall) && crossings(P, wall, P.run0[s], hits, s)) {
        hits.erase(std::remove_if(hits.begin(), hits.end(), [&](const Hit& h) { return h.v < P.on0[s] || isSeam(h.on, wall) || !X.IsSame(stitch.across(h.on, wall)); }), hits.end());
        for (Hit& h : hits) h.face = X;
    }
    if (hits.empty() && !crossings(P, X, step > 0 && v < P.run1[s] ? v : P.run0[s], hits, s)) {
        if (stitch.debug) { const gp_Pnt p = c->Value(P.run0[s]), q = c->Value(P.run1[s]); double a0, a1, b0, b1; BRep_Tool::Surface(X)->Bounds(a0, a1, b0, b1); std::printf("    side %d, edge %d: no curve on a %s (%g..%g, %g..%g) for (%.6g %.6g %.6g) to (%.6g %.6g %.6g)\n", s, k, BRep_Tool::Surface(X)->DynamicType()->Name(), a0, a1, b0, b1, p.X() * 1e3, p.Y() * 1e3, p.Z() * 1e3, q.X() * 1e3, q.Y() * 1e3, q.Z() * 1e3); }
        return fail("a contact has no curve on its face");
    }
    if (!rims[k].IsNull()) hits.erase(std::remove_if(hits.begin(), hits.end(), [&](const Hit& h) { return h.on.IsSame(rims[k]); }), hits.end());
    if (!grownAt(k).IsNull()) hits.erase(std::remove_if(hits.begin(), hits.end(), [&](const Hit& h) { // the old walls' own border there goes
        const TopoDS_Face G = X.IsSame(grownAt(k)) ? stitch.across(h.on, X) : TopoDS_Face();
        for (const HbLink& l : links) if (!G.IsNull() && !l.past[s].IsNull() && (G.IsSame(l.on[s]) || G.IsSame(s ? l.Fb : l.Fa))) return true;
        return false;
    }), hits.end());
    return Go::On;
}

// Whether the contact comes onto the face at a crossing, rather than leaves it.
bool BlendStitch::ContactWalk::comesOn(const Hit& h) const {
    double f, l; gp_Pnt p; gp_Vec along, way;
    BRep_Tool::Curve(h.on, f, l)->D1(h.w, p, along);
    patch[k].c[s]->D1(h.v, p, way);
    return along.Magnitude() > 1e-300 && way.Dot(hbInwardAlong(X, h.on, h.w, p, along.Normalized(), kHbLoose)) > 0;
}

// Whether the chain's end is an open sheet's, where a contact may leave its wall over any of the patches.
bool BlendStitch::ContactWalk::isOpen(int e) const {
    const HbChain& c = *st.chain;
    return stitch.sheet && !closed && n > 1 && !(e ? until : from).set && c.corner[e] < 0 && !c.cut[e] && !c.pinch[e] && !c.narrows[e] && c.onward[e].side < 0;
}

// Whether the contact, on its way out by end e, is on none of the wall over patch k, but perhaps at the joint it comes from.
bool BlendStitch::ContactWalk::offWall(int k, int e) {
    const Patch& P = patch[k];
    const TopoDS_Face& W = links[k].wall(s);
    std::vector<Hit> all;
    if (!brinks[k].IsNull() || !rims[k].IsNull() || st.over[k] >= 0 || P.point[s] || !grownAt(k).IsNull() || !crossings(P, W, P.run0[s], all, s)) return false;
    const double lo = k > 0 ? P.on0[s] : P.run0[s], hi = k < n - 1 ? P.on1[s] : P.run1[s];
    const gp_Pnt from = P.c[s]->Value(e ? lo : hi);
    if (std::any_of(all.begin(), all.end(), [&](const Hit& h) { return h.v >= lo && h.v <= hi && P.c[s]->Value(h.v).Distance(from) > kHbSame; })) return false;
    const std::vector<TopoDS_Face> on = around(W);
    return std::none_of(on.begin(), on.end(), [&](const TopoDS_Face& F) { return holds(F, P.c[s]->Value((P.v0 + P.v1) / 2)); });
}

// A loose start: the crossing out of the walls nearest the edge's end. Past their border there (a slanting one, or a plate's that a
// round boss hangs over): where it first comes onto them.
auto BlendStitch::ContactWalk::looseStart() -> Go {
    const Patch& P = patch[k];
    if (k == begin && step == 0 && !from.set && !closed && !st.empty) {
        const Hit* best = nullptr;
        for (const Hit& h : hits) if (h.v < mid && (!best || h.v > best->v) && leaves(h)) best = &h;
        if (grownAt(k).IsNull() && !st.chain->narrows[0] && (!best || !comesOn(*best))) { // not on them yet at the middle (one that grew has it outside its border all along)
            const Hit* later = nullptr;
            for (const Hit& h : hits) if (h.v >= mid && (!later || h.v < later->v) && leaves(h)) later = &h;
            if (later && comesOn(*later)) best = later;
            else if (best) { // or it has left them again by then: best is where it does, and it comes on before that
                const Hit* first = nullptr;
                for (const Hit& h : hits) if (h.v < best->v && (!first || h.v > first->v) && leaves(h) && comesOn(h)) first = &h;
                mid = ((first ? first->v : P.run0[s]) + best->v) / 2; // the middle of what is on them
                best = first;
            }
        }
        if (k > 0 || !loose(false, X, out.h0, at, best)) {
            if (st.chain->cut[0]) return fail("it stops where its contact isn't on the wall beside its edge");
            if (!best) return fail("a contact doesn't reach the walls' edges at the start (too large?)");
            out.h0 = *best;
            at = stitch.pointOn(best->on, best->w);
            if (k > 0 && P.c[s]->Value(best->v).Distance(P.c[s]->Value(P.on0[s])) <= kHbSame) { // right at the joint: it starts at the end of the patch before
                out.reach[0] = k - 1;
                out.h0.v = patch[k - 1].on1[s];
                out.joint[k - 1] = out.runs.back().from = out.runs.back().to = at;
            }
        }
        v = out.reach[0] >= 0 && out.reach[0] < k ? P.on0[s] : out.h0.v;
        entry = out.h0.on;
        entryW = out.h0.w;
    }
    return Go::On;
}

// A contact that leaves an open sheet right at the joint it came by: it ends there.
auto BlendStitch::ContactWalk::endsAtJoint() -> Go {
    if (k == begin || step > 0 || at.IsNull() || !isOpen(1)) return Go::On;
    const gp_Pnt p = patch[k].c[s]->Value(v);
    const Hit* over = nullptr;
    for (const Hit& h : hits) if (patch[k].c[s]->Value(h.v).Distance(p) <= kHbSame && leaves(h) && stitch.across(h.on, X).IsNull()) over = &h;
    for (int j = k; j < n && over; ++j) if (!offWall(j, 1)) over = nullptr;
    if (!over) return Go::On;
    out.h1 = *over;
    out.h1.v = v;
    out.reach[1] = k;
    out.runs.push_back({k, v, v, links[k].wall(s), at, at, {}, 0, {}, 0, {}, true});
    while (++k < n) { out.joint.push_back({}); out.runs.push_back({k, patch[k].v0, patch[k].v0, links[k].wall(s), {}, {}, {}, 0, {}, 0, {}, true}); }
    return Go::Done;
}

// A blend of no length, against the face across its loose end.
auto BlendStitch::ContactWalk::noLength() -> Go {
    const Patch& P = patch[k];
    const Handle(Geom_Curve)& c = P.c[s];
    if (st.empty && !(from.set && until.set)) {
        const Hit* on = nullptr;
        for (const Hit& h : hits) if (leaves(h) && c->Value(h.v).Distance(c->Value(P.v0)) <= kHbSame && (!on || std::abs(h.v - P.v0) < std::abs(on->v - P.v0))) on = &h;
        if (!on) return fail("a blend of no length isn't on the edge at its end (too large?)");
        const TopoDS_Vertex q = stitch.pointOn(on->on, on->w);
        (from.set ? out.h1 : out.h0) = *on;
        out.runs.push_back({k, P.v0, P.v0, X, q, q, on->on, on->w, on->on, on->w, {}, true});
        return Go::Done;
    }
    return Go::On;
}

// The next crossing after here; on the way to a joint, one right at it is the joint on that edge.
auto BlendStitch::ContactWalk::nextCrossing() -> Go {
    const Patch& P = patch[k];
    const Handle(Geom_Curve)& c = P.c[s];
    vEnd = toEnd && until.set ? until.v : P.on1[s];
    here = c->Value(v), end = c->Value(vEnd);
    if (toEnd && !(closed && n == 1) && step == 0 && here.Distance(end) <= kHbSame && at.IsSame(until.set ? until.at : begun)) { // it shrinks to nothing: a face exactly as wide as the blends round it
        out.runs.push_back({k, v, v, X, at, at, entry, entryW, entry, entryW, {}, true});
        if (closed) out.joint.push_back(at);
        return Go::Done;
    }
    if (toEnd && until.set && until.v < v) return fail("the blends round a face are larger than it");
    next = nullptr;
    for (const Hit& h : hits) {
        if (h.v <= v) continue;
        if ((k == 0 && from.set && !from.skip.IsNull() && h.on.IsSame(from.skip)) || (toEnd && until.set && !until.skip.IsNull() && h.on.IsSame(until.skip))) continue;
        if (toEnd && (h.v >= vEnd || c->Value(h.v).Distance(end) <= hbReach(h.on))) continue;
        TopoDS_Vertex g0, g1; // the point it's at, on this edge or on one ending there
        TopExp::Vertices(h.on, g0, g1);
        const bool here2 = (k == 0 && step == 0 && from.set) || (!entry.IsNull() && h.on.IsSame(entry)) || (!at.IsNull() && (g0.IsSame(at) || g1.IsSame(at)));
        if (here2 && c->Value(h.v).Distance(here) <= hbReach(h.on)) continue;
        // Crossing the edge the joint is on at a slight angle, the two are found apart: one place, while the contact stays on that edge between them.
        // So too when it leaves that edge nearly level with it, and as far on again is still on this face: nothing was crossed.
        if (k > 0 && step == 0 && !entry.IsNull() && h.on.IsSame(entry) && (!grownAt(k - 1).IsNull() || holds(X, c->Value(std::min(2 * h.v - v, P.run1[s]))))) {
            double f, l, w = 0;
            const Handle(Geom_Curve) ec = BRep_Tool::Curve(entry, f, l);
            if (distanceTo(ec, c->Value((v + h.v) / 2), f, l, w) <= hbReach(entry)) continue;
        }
        const bool tie = next && c->Value(h.v).Distance(c->Value(next->v)) <= kHbSame; // where several edges end, the way out if it's time for it
        if (!next || (tie ? k == n - 1 && !toEnd && leaves(h) && !leaves(*next) : h.v < next->v)) next = &h;
    }
    // Over the joint's edge it may first come to a third face, by a corner the three share, and from there onto its wall: over that border it comes on.
    if (k > 0 && step == 0 && next && !entry.IsNull() && X.IsSame(links[k].wall(s)) && comesOn(*next)) {
        auto ends = [&](const TopoDS_Face& F) { for (const TopoDS_Face& g : stitch.facesOf(entry)) if (g.IsSame(F)) return true; return false; };
        if (const TopoDS_Face G = stitch.across(next->on, X); !G.IsNull() && !ends(X) && ends(G)) X = G;
    }
    return Go::On;
}

// A plate of several faces running smoothly into one another: their borders end at the wall, and where they grew under it
// each goes on to the contact, which crosses it there onto the next.
auto BlendStitch::ContactWalk::borderUnder() -> Go {
    const Patch& P = patch[k];
    const Handle(Geom_Curve)& c = P.c[s];
    if (bool under = false; !grownAt(k).IsNull() || (k > 0 && !grownAt(k - 1).IsNull())) {
        for (const HbLink& l : links) under |= !l.past[s].IsNull() && l.grows[s] && l.past[s].IsSame(X);
        double bestV = next ? next->v : 1e300, bestW = 0, bestEnd = 0;
        TopoDS_Edge best;
        TopoDS_Vertex bestAt;
        for (TopExp_Explorer x(X, TopAbs_EDGE); under && x.More(); x.Next()) {
            const TopoDS_Edge e = TopoDS::Edge(x.Current());
            if (stitch.isChainEdge(e) || BRep_Tool::Degenerated(e) || isSeam(e, X) || stitch.across(e, X).IsNull()) continue;
            TopoDS_Vertex g[2];
            TopExp::Vertices(TopoDS::Edge(e.Oriented(TopAbs_FORWARD)), g[0], g[1]);
            double f, l;
            const Handle(Geom_Curve) line = BRep_Tool::Curve(e, f, l);
            for (int e2 = 0; e2 < 2; ++e2) {
                bool onWall = false;
                for (const HbLink& L : links) for (TopExp_Explorer y(L.on[s], TopAbs_VERTEX); y.More() && !onWall; y.Next()) onWall = y.Current().IsSame(g[e2]);
                if (!onWall || !smoothAt(X, stitch.across(e, X), BRep_Tool::Pnt(g[e2]))) continue;
                double w = e2 ? l : f, u = v;
                distanceTo(c, BRep_Tool::Pnt(g[e2]), P.run0[s], P.run1[s], u);
                crossLines(line, w, c, u);
                if (line->Value(w).Distance(c->Value(u)) > kHbSame || (e2 ? w <= l : w >= f)) continue;
                if (u < v && c->Value(u).Distance(here) > kHbSame) continue;
                if (u > P.run1[s] && (k == n - 1 || c->Value(u).Distance(end) > kHbSame)) continue;
                // Not back over the one it came by, and right at a joint only on the way to the face that stretch is on. A
                // next contact along its wall's far edge starts where that does.
                const bool cameBy = !entry.IsNull() && !stitch.runsOn.empty() && entry.IsSame(stitch.runsOn.back().e);
                if (c->Value(u).Distance(here) <= kHbSame && (cameBy || X.IsSame(links[k].wall(s)))) continue;
                if (k < n - 1 && c->Value(u).Distance(end) <= kHbSame && (X.IsSame(links[k + 1].wall(s)) || !brinks[k + 1].IsNull())) continue;
                if (u < bestV) { bestV = u; bestW = w; bestEnd = e2 ? l : f; best = e; bestAt = g[e2]; }
            }
        }
        if (!best.IsNull()) {
            const bool atStart = !at.IsNull() && c->Value(bestV).Distance(here) <= kHbSame;
            double f, l;
            const TopoDS_Vertex q = atStart ? at : stitch.vertexAt(BRep_Tool::Curve(best, f, l)->Value(bestW));
            const TopoDS_Face G = stitch.across(best, X);
            gp_Pnt2d tip[2];
            const TopoDS_Edge seg = stitch.runOn(best, bestAt, bestEnd, bestW, q, X, G, tip);
            if (seg.IsNull()) return fail("a border between two faces under a contact couldn't be run on");
            stitch.runsOn.push_back({seg, X, G});
            if (stitch.debug) { const gp_Pnt a0 = BRep_Tool::Pnt(bestAt), a1 = BRep_Tool::Pnt(q); std::printf("    side %d, edge %d: border run on from (%.8g %.8g %.8g) to (%.8g %.8g %.8g), at v %.10g of %.10g..%.10g, atStart %d\n", s, k, a0.X()*1e3, a0.Y()*1e3, a0.Z()*1e3, a1.X()*1e3, a1.Y()*1e3, a1.Z()*1e3, bestV, P.run0[s], P.run1[s], (int)atStart); }
            stitch.passed.Add(bestAt);
            if (k < n - 1 && !atStart && c->Value(bestV).Distance(end) <= kHbSame) { // right at the joint: the next contact starts on that face
                out.runs.push_back({k, v, P.run1[s], X, at, q, entry, entryW, seg, 1, {}});
                out.joint.push_back(q);
                at = q;
                entry = seg;
                entryW = 1;
                X = G;
                return Go::Done;
            }
            if (!atStart) { out.runs.push_back({k, v, bestV, X, at, q, entry, entryW, seg, 1, {}}); v = bestV; }
            else if (!out.runs.empty() && out.runs.back().k < k) { out.runs.back().onTo = seg; out.runs.back().wTo = 1; }
            at = q;
            entry = seg;
            entryW = 1;
            X = G;
            return Go::Again;
        }
    }
    return Go::On;
}

// On to the corner, or back to the start.
auto BlendStitch::ContactWalk::toChainEnd() -> Go {
    const Patch& P = patch[k];
    if (toEnd && !next) {
        TopoDS_Edge on = until.on;
        double w = until.w;
        if (!until.set) on = edgeAt(X, end, w);
        const TopoDS_Vertex J = until.set ? until.at : begun;
        out.runs.push_back({k, v, vEnd, X, at, J, entry, entryW, on, w, {}});
        if (closed) out.joint.push_back(J);
        return Go::Done;
    }
    return Go::On;
}

// Where on an edge the joint with the next patch is, if it is on one.
auto BlendStitch::ContactWalk::findJoint() -> Go {
    const Patch& P = patch[k];
    const Handle(Geom_Curve)& c = P.c[s];
    joint = {};
    if (k < n - 1 && links[k + 1].heldOn == s) {
        TopoDS_Vertex g0, g1;
        TopExp::Vertices(links[k + 1].brink, g0, g1);
        joint.at = BRep_Tool::Pnt(g0).Distance(end) <= BRep_Tool::Pnt(g1).Distance(end) ? g0 : g1;
    }
    // Or it runs along its wall's far edge, which is only as accurate as this: the corner that edge starts at, just off this contact.
    if (k < n - 1 && joint.at.IsNull() && grownAt(k).IsNull() && !brinks[k + 1].IsNull()) {
        const TopoDS_Edge& far2 = brinks[k + 1];
        TopoDS_Vertex g0, g1;
        TopExp::Vertices(far2, g0, g1);
        const TopoDS_Vertex g = BRep_Tool::Pnt(g0).Distance(end) <= BRep_Tool::Pnt(g1).Distance(end) ? g0 : g1;
        // The next contact starts at the corner itself when it's level with the end of that edge's curve, off which the corner may stand (pointOn).
        double f, l, w = 0;
        const Handle(Geom_Curve) ec = BRep_Tool::Curve(far2, f, l);
        distanceTo(ec, patch[k + 1].c[s]->Value(patch[k + 1].on0[s]), f, l, w);
        const bool starts = ec->Value(w).Distance(ec->Value(g.IsSame(TopExp::FirstVertex(far2)) ? f : l)) <= kHbSame;
        if (const double off = BRep_Tool::Pnt(g).Distance(end); off > kHbSame && (off <= hbReach(far2) || starts)) joint.at = g;
    }
    if (k < n - 1) {
        // On an edge it comes to directly, or that it stays on from where it first meets it; not where it has gone over another before.
        joint.on = edgeAt(X, end, joint.w);
        if (!joint.on.IsNull() && next && c->Value(next->v).Distance(end) > hbReach(joint.on)) {
            double f, l, w = 0;
            const Handle(Geom_Curve) ec = BRep_Tool::Curve(joint.on, f, l);
            if (!next->on.IsSame(joint.on) || distanceTo(ec, c->Value((next->v + vEnd) / 2), f, l, w) > hbReach(joint.on)) joint.on.Nullify();
        }
        // It crosses an edge a hair before the joint, by less than the two are accurate: the joint is on that edge.
        if (joint.on.IsNull() && joint.at.IsNull() && next && c->Value(next->v).Distance(end) <= hbReach(next->on)) { joint.on = next->on; joint.w = next->w; }
        // Or a hair after it: the same, and the next contact starts on the wall beyond that edge.
        if (joint.on.IsNull() && joint.at.IsNull() && !next && grownAt(k).IsNull() && grownAt(k + 1).IsNull()) {
            const Patch& Q = patch[k + 1];
            std::vector<Hit> later;
            if (crossings(Q, X, Q.run0[s], later, s)) for (const Hit& h : later) {
                if (h.on.IsNull() || isSeam(h.on, X) || Q.c[s]->Value(h.v).Distance(end) > hbReach(h.on)) continue;
                const TopoDS_Face G = stitch.across(h.on, X);
                double f, l;
                if (G.IsNull() || !smoothAt(X, G, BRep_Tool::Curve(h.on, f, l)->Value(h.w))) continue;
                joint.on = h.on;
                joint.w = h.w;
                joint.onto = G;
                break;
            }
        }
        if (!joint.at.IsNull()) {
            TopoDS_Vertex g0, g1; // over an edge that ends at that corner it's there already
            if (next) TopExp::Vertices(next->on, g0, g1);
            if (next && !g0.IsSame(joint.at) && !g1.IsSame(joint.at)) {
                if (stitch.debug) { const gp_Pnt p = c->Value(next->v), q = c->Value(P.run0[s]); std::printf("    side %d, edge %d: crosses at (%.8g %.8g %.8g), from (%.8g %.8g %.8g) to (%.8g %.8g %.8g)\n", s, k, p.X() * 1e3, p.Y() * 1e3, p.Z() * 1e3, q.X() * 1e3, q.Y() * 1e3, q.Z() * 1e3, end.X() * 1e3, end.Y() * 1e3, end.Z() * 1e3); }
                return fail("a contact crosses an edge before it meets its wall's far edge");
            }
            for (TopExp_Explorer x(X, TopAbs_EDGE); x.More(); x.Next()) {
                const TopoDS_Edge e = TopoDS::Edge(x.Current());
                if (stitch.isChainEdge(e) || BRep_Tool::Degenerated(e)) continue;
                TopoDS_Vertex g0, g1;
                TopExp::Vertices(TopoDS::Edge(e.Oriented(TopAbs_FORWARD)), g0, g1);
                if (!g0.IsSame(joint.at) && !g1.IsSame(joint.at)) continue;
                double f, l;
                BRep_Tool::Range(e, f, l);
                joint.on = e;
                joint.w = g0.IsSame(joint.at) ? f : l;
            }
            if (joint.on.IsNull()) return fail("a contact doesn't meet its wall's far edge");
        }
    }
    // The next contact runs along that very edge: the joint is where it starts there. The two may come to it a little
    // apart, by less than the edge is accurate.
    if (k < n - 1 && !grownAt(k).IsNull() && !joint.on.IsNull() && joint.at.IsNull() && brinks[k + 1].IsSame(joint.on)) {
        double f, l, w = joint.w;
        const Handle(Geom_Curve) ec = BRep_Tool::Curve(joint.on, f, l);
        distanceTo(ec, patch[k + 1].c[s]->Value(patch[k + 1].on0[s]), f, l, w);
        if (ec->Value(w).Distance(ec->Value(joint.w)) <= hbReach(joint.on)) joint.w = w;
    }
    return Go::On;
}

// On to the joint.
auto BlendStitch::ContactWalk::toJoint() -> Go {
    const Patch& P = patch[k];
    if (k < n - 1 && (!next || !joint.on.IsNull())) { // on to the joint
        TopoDS_Vertex J;
        if (!joint.on.IsNull()) J = joint.at.IsNull() ? stitch.pointOn(joint.on, joint.w) : joint.at;
        else if (const Strip::Fold* e = st.foldAt(k); e && !e->inside && !e->atStart) J = e->foot;
        else J = stitch.vertexAt(end);
        out.runs.push_back({k, v, P.run1[s], X, at, J, entry, entryW, joint.on, joint.w, {}});
        out.joint.push_back(J);
        at = J;
        entry = joint.on;
        entryW = joint.w;
        if (!joint.onto.IsNull()) X = joint.onto;
        return Go::Done;
    }
    return Go::On;
}

// A loose end.
auto BlendStitch::ContactWalk::looseEnd() -> Go {
    const Patch& P = patch[k];
    const Handle(Geom_Curve)& c = P.c[s];
    if (k == n - 1 && !toEnd && !(next && !leaves(*next) && next->v < P.v1 && c->Value(next->v).Distance(c->Value(P.v1)) > kHbSame)) { // not while it goes on over a face running on smoothly before the end
        TopoDS_Vertex end2;
        const bool stops = st.chain->cut[1] && (!next || c->Value(next->v).Distance(end) <= kHbSame); // it may stop right on an edge there
        if (stops && !loose(true, X, out.h1, end2, nullptr)) return fail("it stops where its contact isn't on the wall beside its edge");
        if (stops) { out.runs.push_back({k, v, out.h1.v, X, at, end2, entry, entryW, out.h1.on, out.h1.w, {}}); return Go::Done; }
        if (!st.chain->cut[1] && loose(true, X, out.h1, end2, next && leaves(*next) ? next : nullptr)) {
            out.runs.push_back({k, v, out.h1.v, X, at, end2, entry, entryW, out.h1.on, out.h1.w, {}});
            return Go::Done;
        }
    }
    if (!next) {
        if (stitch.debug) { std::printf("    side %d, edge %d: from v %.12g no way out, %zu crossing(s)\n", s, k, v, hits.size()); for (const Hit& h : hits) { const gp_Pnt p = c->Value(h.v); std::printf("      v %.12g at (%.8g %.8g %.8g) w %g leaves %d\n", h.v, p.X() * 1e3, p.Y() * 1e3, p.Z() * 1e3, h.w, (int)leaves(h)); } }
        return fail("a contact doesn't reach the walls' edges at the end (too large?)");
    }
    return Go::On;
}

// It may only touch an edge there and come back (a rim as wide as its plate): a point both share, and on. It changes sides at a
// crossing only, so it's back on if it is halfway to the next one.
auto BlendStitch::ContactWalk::touches() -> Go {
    const Patch& P = patch[k];
    const Handle(Geom_Curve)& c = P.c[s];
    const Hit& h = *next;
    if (leaves(h) && !h.on.IsNull() && !isSeam(h.on, X) && grownAt(k).IsNull()) { // on a face that grew not all its crossings are kept
        double after = vEnd;
        for (const Hit& x : hits) if (x.v > h.v && x.v < after && c->Value(x.v).Distance(c->Value(h.v)) > kHbSame) after = x.v;
        if (h.v > P.run0[s] && c->Value(after).Distance(c->Value(h.v)) > kHbSame && after > h.v && holds(X, c->Value((h.v + after) / 2))) {
            if (c->Value(v).Distance(c->Value(h.v)) > kHbSame || touched.IsNull() || !touched.IsSame(h.on)) {
                const TopoDS_Vertex q = stitch.pointOn(h.on, h.w);
                out.runs.push_back({k, v, h.v, X, at, q, entry, entryW, h.on, h.w, {}});
                at = q;
                entry = h.on;
                entryW = h.w;
                touched = h.on;
            }
            v = h.v;
            return Go::Again;
        }
    }
    return Go::On;
}

// Over that edge: out of the walls, or onto the face running on smoothly there, or round a closed one.
auto BlendStitch::ContactWalk::crossEdge() -> Go {
    const Patch& P = patch[k];
    const Handle(Geom_Curve)& c = P.c[s];
    const Hit h = *next;
    if (leaves(h)) {
        const Hit* back = nullptr; // where the rim has something standing on it: to the far side of that
        if (st.chain->gap == s && out.h1.on.IsNull()) for (const Hit& o : hits) if (o.v > h.v && (!back || o.v > back->v) && leaves(o) && comesOn(o)) back = &o;
        if (back) {
            out.h1 = h;
            out.h0 = *back;
            for (Hit* e : {&out.h1, &out.h0}) e->at = stitch.pointOn(e->on, e->w);
            out.runs.push_back({k, v, h.v, X, at, out.h1.at, entry, entryW, h.on, h.w, {}});
            at = out.h0.at;
            entry = out.h0.on;
            entryW = out.h0.w;
            v = out.h0.v;
            return Go::Again;
        }
        bool early = (k < n - 1 || k > begin) && isOpen(1) && stitch.across(h.on, X).IsNull(); // off an open sheet, for good: nothing goes on from there
        for (int j = k + 1; j < n && early; ++j) early = offWall(j, 1);
        if (early) {
            out.h1 = h;
            out.reach[1] = k;
            out.runs.push_back({k, v, h.v, X, at, stitch.pointOn(h.on, h.w), entry, entryW, h.on, h.w, {}});
            while (++k < n) { out.joint.push_back({}); out.runs.push_back({k, patch[k].v0, patch[k].v0, links[k].wall(s), {}, {}, {}, 0, {}, 0, {}, true}); }
            return Go::Done;
        }
        const bool off = st.off[1] >> s & 1 && std::none_of(hits.begin(), hits.end(), [&](const Hit& o) { return o.v > h.v && leaves(o) && comesOn(o); }); // for good, to a corner past its wall: however early
        if (k < n - 1 || toEnd || (h.v < mid && !off)) {
            if (stitch.debug) { const gp_Pnt p = c->Value(h.v), q0 = c->Value(P.run0[s]), q1 = c->Value(P.run1[s]); std::printf("    side %d, edge %d: leaves its wall at (%.6g %.6g %.6g), between (%.6g %.6g %.6g) and (%.6g %.6g %.6g)\n", s, k, p.X() * 1e3, p.Y() * 1e3, p.Z() * 1e3, q0.X() * 1e3, q0.Y() * 1e3, q0.Z() * 1e3, q1.X() * 1e3, q1.Y() * 1e3, q1.Z() * 1e3); }
            return fail("a contact leaves its walls before the end (too large?)");
        }
        out.h1 = h;
        out.runs.push_back({k, v, h.v, X, at, stitch.pointOn(h.on, h.w), entry, entryW, h.on, h.w, {}});
        return Go::Done;
    }
    const TopoDS_Vertex q = stitch.pointOn(h.on, h.w); // onto the face running on smoothly there, or round a closed one
    out.runs.push_back({k, v, h.v, X, at, q, entry, entryW, h.on, h.w, {}});
    if (!isSeam(h.on, X)) X = stitch.across(h.on, X);
    at = q;
    entry = h.on;
    entryW = h.w;
    v = h.v;
    return Go::Again;
}

auto BlendStitch::ContactWalk::overPatch() -> Go {
    if (!brinks[k].IsNull()) return alongBrink(brinks[k], links[k].heldOn == s ? links[k].brinkOf : links[k].on[s]);
    mid = (patch[k].v0 + patch[k].v1) / 2;
    if (const Go go = k == begin ? start() : goOn(); go != Go::On) return go;
    touched.Nullify();
    std::vector<std::tuple<TopoDS_Face, TopoDS_Edge, double>> been; // it ends: only so many edges cross it, and none twice
    for (step = 0;; ++step) {
        for (const auto& [face, edge, at] : been) if (face.IsSame(X) && edge.IsSame(entry) && at == v) return fail("a contact comes round to where it was");
        been.push_back({X, entry, v});
        for (const auto next : {&ContactWalk::findCrossings, &ContactWalk::looseStart, &ContactWalk::noLength, &ContactWalk::endsAtJoint, &ContactWalk::nextCrossing, &ContactWalk::borderUnder, &ContactWalk::toChainEnd, &ContactWalk::findJoint, &ContactWalk::toJoint, &ContactWalk::looseEnd, &ContactWalk::touches, &ContactWalk::crossEdge}) {
            const Go go = (this->*next)();
            if (go == Go::Again) break;
            if (go != Go::On) return go;
        }
    }
}

std::string BlendStitch::ContactWalk::run() {
    for (int i = 0; i < n; ++i) {
        const TopoDS_Edge e = st.over[i] == s || patch[i].point[s] ? TopoDS_Edge() : alongEdge(i);
        const bool open = stitch.sheet && !e.IsNull() && stitch.facesOf(e).size() == 1;
        brinks.push_back(open ? TopoDS_Edge() : e);
        rims.push_back(open ? e : TopoDS_Edge());
    }
    for (; begin < n - 1 && isOpen(0) && offWall(begin, 0); out.reach[0] = ++begin) { out.joint.push_back({}); out.runs.push_back({begin, patch[begin].v0, patch[begin].v0, links[begin].wall(s), {}, {}, {}, 0, {}, 0, {}, true}); }
    for (k = begin; k < n; ++k) {
        toEnd = k == n - 1 && (until.set || closed);
        const Go go = st.over[k] == s ? atMitre() : patch[k].point[s] ? aboutPoint() : overPatch();
        if (go == Go::Failed) return why;
    }
    if (stitch.debug) for (const Run& r : out.runs) {
        std::string on;
        for (const FaceRec& f : stitch.faces) if (f.face.IsSame(r.on)) on = f.root;
        const gp_Pnt a = patch[r.k].c[s]->Value(r.v0), b = patch[r.k].c[s]->Value(r.v1);
        std::printf("    side %d, edge %d: (%.5g %.5g %.5g) to (%.5g %.5g %.5g) on %s%s\n", s, r.k, a.X() * 1e3, a.Y() * 1e3, a.Z() * 1e3, b.X() * 1e3, b.Y() * 1e3, b.Z() * 1e3, on.c_str(), r.edge.IsNull() ? "" : ", along the wall's far edge");
    }
    return {};
}

// Every contact of every chain, and the faces at the chains or under their contacts.
std::string BlendStitch::walkContacts() {
    for (size_t i = 0; i < strips.size(); ++i) for (int s = 0; s < 2; ++s) {
        Strip& st = strips[i];
        if (gone[i] >> s & 1) { // no contact: its border there goes from one corner's line to the other's by those it shares
            const TopoDS_Vertex at = st.stop[0][s].at;
            st.side[s].runs.push_back({0, st.patch[0].v0, st.patch[0].v0, TopoDS_Face(), at, at, {}, 0, {}, 0, {}, true});
            continue;
        }
        const std::string why = ContactWalk(*this, st, s).run();
        if (!why.empty()) return why;
    }
    for (const auto& [F, round] : eaten) taken.push_back(F);
    for (const HbLink* l : allLinks) { walls.Add(l->Fa); walls.Add(l->Fb); }
    for (const Strip& st : strips) for (const Side& s : st.side) for (const Run& r : s.runs) if (r.edge.IsNull()) walls.Add(r.on);
    for (int i = 1; i <= walls.Extent(); ++i) TopExp::MapShapes(walls(i), TopAbs_VERTEX, wallVertices);
    return {};
}

// The places where the blend's end leaves the face C it is on, coming in over `entry` from `from`: across an edge of it, or
// across that edge's line run on past its vertex on a wall.
std::vector<BlendStitch::EndCrossing> BlendStitch::crossingsOut(const EndWay& way, const TopoDS_Face& C, const TopoDS_Edge& entry, const TopoDS_Vertex& from, bool first) {
    const Patch& P = way.P;
    const HbBand& S = P.S;
    const HbLink& L = way.atStart ? way.st.chain->links.front() : way.st.chain->links.back();
    const std::vector<TopoDS_Face>* known = way.only >= 0 && !way.st.lineEnd[way.atStart ? 0 : 1][way.only].round.empty() ? &way.st.lineEnd[way.atStart ? 0 : 1][way.only].round : nullptr;
    const bool moved = !known && (way.h[0]->u < 1e299 || way.h[1]->u < 1e299); // where the faces on the way are known, it may swing past where it ends
    const double u0 = moved ? std::min(way.u[0], way.u[1]) : P.su0, u1 = moved ? std::max(way.u[0], way.u[1]) : P.su1;
    auto inBlend = [&](double u, double v) { return u >= u0 && u <= u1 && v >= P.sv0 && v <= P.sv1; };
    std::vector<EndCrossing> found;
    for (TopExp_Explorer x(C, TopAbs_EDGE); x.More(); x.Next()) {
        const TopoDS_Edge h = TopoDS::Edge(x.Current());
        if (h.IsSame(entry) || BRep_Tool::Degenerated(h)) continue;
        const TopoDS_Face other = across(h, C);
        if (known) { if (std::none_of(known->begin(), known->end(), [&](const TopoDS_Face& G) { return G.IsSame(other); })) continue; }
        else if (!other.IsNull() && walls.Contains(other) && !(way.only >= 0 && other.IsSame(way.goal))) continue; // at a corner past a rim the end may be on the wall the other blend's contact is on
        if (std::any_of(found.begin(), found.end(), [&](const EndCrossing& o) { return o.e.IsSame(h); })) continue;
        double f, l;
        const Handle(Geom_Curve) hc = BRep_Tool::Curve(h, f, l);
        if (hc.IsNull()) continue;
        for (const HbPierce& p : hbPierce(hc, f, l, S.S)) { // across the edge itself
            double u, v;
            S.own(p.a, p.b, u, v);
            if (p.w >= f && p.w <= l && inBlend(u, v)) found.push_back({h, p.w, u, v, TopoDS_Vertex(), 0});
        }
        if (!found.empty() && found.back().e.IsSame(h)) continue; // it's left there; the line's own run-on (a seam's ellipse, say) may come round to the blend again
        // Across its line run on past an end on a wall: the curve as it goes on (its own polynomial).
        TopoDS_Vertex g[2];
        TopExp::Vertices(TopoDS::Edge(h.Oriented(TopAbs_FORWARD)), g[0], g[1]);
        for (int far2 = 0; far2 < 2; ++far2) {
            if (g[far2].IsNull() || !wallVertices.Contains(g[far2])) continue;
            const double end = far2 ? l : f;
            auto onEdge = [&](double w) { return far2 ? w <= l : w >= f; };
            bool touches = false;
            if (g[far2].IsSame(way.corner)) { // an edge that leaves the corner between the walls is under the blend: gone whole if it isn't crossed
                // It can't come back through a wall, so the side of each it's on where it first stands off it says so. It may
                // start out along the wall (a seam between two rounds does): out from the corner, twice as far each time.
                bool under = true;
                for (const TopoDS_Face& W : {L.Fa, L.Fb}) {
                    double off = 0;
                    for (int i = 52; i >= 0 && std::abs(off) <= kHbSame; --i) { const gp_Pnt m = hc->Value(end + std::ldexp(far2 ? f - l : l - f, -i)); gp_Pnt q; const gp_Vec o = faceNormalAt(W, m, &q); off = gp_Vec(q, m).Dot(o) * (way.st.ridge ? -1 : 1); }
                    under = under && off > kHbSame;
                }
                if (under) continue;
                // The blend's own end may lie on that line, where the two only touch: asked of the point itself.
                for (int s = 0; s < (first ? 2 : 1) && !touches; ++s) {
                    const gp_Pnt tip = BRep_Tool::Pnt(way.at[1 - s]);
                    double w = end;
                    if (!hbSquareTo(hc, tip, w) || hc->Value(w).Distance(tip) > kHbSame || onEdge(w)) continue;
                    found.push_back({h, w, way.u[1 - s], way.h[1 - s]->v, g[far2], end});
                    touches = true;
                }
            }
            double u = 0, v = 0, w = end;
            if (!touches && S.foot(hc->Value(end), u, v) && meet(hc, S, w, u, v) && inBlend(u, v) && !onEdge(w)) found.push_back({h, w, u, v, g[far2], end});
        }
    }
    // The point it's at may be the end of another edge too (a contact on its wall's far edge): it isn't left there if it's left elsewhere.
    auto stays = [&](const EndCrossing& o) {
        TopoDS_Vertex g0, g1;
        TopExp::Vertices(o.e, g0, g1);
        return o.past.IsNull() && (g0.IsSame(from) || g1.IsSame(from)) && S.Value(o.u, o.v).Distance(BRep_Tool::Pnt(from)) <= kHbSame;
    };
    if (!std::all_of(found.begin(), found.end(), stays)) found.erase(std::remove_if(found.begin(), found.end(), stays), found.end());
    return found;
}

// The end curves at a loose end: from the contact on side a across the faces at that end to the contact on side b. The
// curve leaves a face across one of its edges (the face then loses the corner), or across that edge's line run on past
// its vertex on a wall (the face then gains it: a pocket's rim). In the second case the two faces also share a short new
// edge along that line, from the vertex to the crossing. Where the way comes to an open border, nothing is kept of it.
// A point's place on a face's surface.
static bool onto(const TopoDS_Face& F, const gp_Pnt& p, gp_Pnt2d& uv) {
    GeomAPI_ProjectPointOnSurf pr(p, BRep_Tool::Surface(F));
    if (pr.NbPoints() == 0) return false;
    double u, v;
    pr.LowerDistanceParameters(u, v);
    uv = gp_Pnt2d(u, v);
    return true;
}

// Whether a contact ends on a corner of its wall that F has too, on an edge between the two; and where in F.
bool BlendStitch::onCorner(const TopoDS_Face& F, const TopoDS_Face& wall, const TopoDS_Vertex& tip, gp_Pnt2d& uv) {
    for (TopExp_Explorer x(F, TopAbs_EDGE); x.More(); x.Next()) {
        const TopoDS_Edge e = TopoDS::Edge(x.Current());
        const TopoDS_Face other = across(e, F);
        if (other.IsNull() || !other.IsSame(wall)) continue;
        TopoDS_Vertex g0, g1;
        TopExp::Vertices(TopoDS::Edge(e.Oriented(TopAbs_FORWARD)), g0, g1);
        if (!g0.IsSame(tip) && !g1.IsSame(tip)) continue;
        double f, l;
        BRep_Tool::Range(e, f, l);
        uv = uvOn(e, F, g0.IsSame(tip) ? f : l);
        return true;
    }
    return false;
}

// Where either side of a chain's end stops; at a corner (only: the side whose contact runs off its wall), that and where the line the two blends share ends.
std::array<BlendStitch::Hit, 2> BlendStitch::endHits(const Strip& st, int e, int only) {
    std::array<Hit, 2> h;
    if (const int g = st.chain->gap; g >= 0) return {st.side[g].h1, st.side[g].h0}; // from where the one contact breaks off to where it goes on
    for (int s = 0; s < 2; ++s) h[s] = only >= 0 && s != only ? st.lineEnd[e][only].at : e ? st.side[s].h1 : st.side[s].h0;
    return h;
}

// Two pieces C and D of one face on either side of a groove, with the blend's end going over from C to D: it fills the groove on one side of it,
// and they are one face again. The groove stays open at the side the end comes in by (at `from`) or goes out by (`out`); the face across the
// other side gets its border back between them.
bool BlendStitch::bridges(const TopoDS_Face& C, const TopoDS_Face& D, const TopoDS_Vertex& from, const std::vector<EndCrossing>& out) {
    struct Side { TopoDS_Edge e; TopoDS_Vertex V, to; TopoDS_Face G; double end, w; };
    std::vector<Side> sides;
    for (TopExp_Explorer x(C, TopAbs_EDGE); x.More(); x.Next()) for (TopExp_Explorer y(D, TopAbs_EDGE); y.More(); y.Next()) {
        const TopoDS_Edge a = TopoDS::Edge(x.Current().Oriented(TopAbs_FORWARD)), b = TopoDS::Edge(y.Current().Oriented(TopAbs_FORWARD));
        const TopoDS_Face G = across(a, C);
        if (G.IsNull() || !G.IsSame(across(b, D)) || std::any_of(out.begin(), out.end(), [&](const EndCrossing& o) { return o.e.IsSame(a) || o.e.IsSame(b); })) continue;
        double f, l, g0, g1;
        const Handle(Geom_Curve) c = BRep_Tool::Curve(a, f, l), d = BRep_Tool::Curve(b, g0, g1);
        const GeomAdaptor_Curve line(c), other(d);
        if (line.GetType() != GeomAbs_Line || other.GetType() != GeomAbs_Line) continue; // another border may come round to it either way
        const double w0 = ElCLib::Parameter(line.Line(), d->Value(g0)), w1 = ElCLib::Parameter(line.Line(), d->Value(g1));
        if (std::max(c->Value(w0).Distance(d->Value(g0)), c->Value(w1).Distance(d->Value(g1))) > kHbSame) continue;
        const bool on = std::min(w0, w1) > l; // it goes on past its last end
        if (!on && std::max(w0, w1) >= f) continue;
        const bool first = on == (w0 < w1);
        sides.push_back({a, on ? TopExp::LastVertex(a) : TopExp::FirstVertex(a), first ? TopExp::FirstVertex(b) : TopExp::LastVertex(b), G, on ? l : f, first ? w0 : w1});
    }
    const gp_Pnt p = BRep_Tool::Pnt(from);
    sides.erase(std::remove_if(sides.begin(), sides.end(), [&](const Side& s) { double f, l; return gp_Lin(GeomAdaptor_Curve(BRep_Tool::Curve(s.e, f, l)).Line()).Distance(p) <= kHbSame; }), sides.end()); // the side it came in by
    gp_Pnt2d tip[2];
    if (sides.size() != 1 || runOn(sides[0].e, sides[0].V, sides[0].end, sides[0].w, sides[0].to, C, sides[0].G, tip).IsNull()) return false;
    bridged.push_back({C, D});
    return true;
}

auto BlendStitch::march(Strip& st, bool atStart, int only) -> Traced {
    const Patch& P = atStart ? st.patch.front() : st.patch.back();
    const std::array<Hit, 2> hits = endHits(st, atStart ? 0 : 1, only);
    EndWay way{st, P, atStart, only, {}, {}, chainEnd(st, atStart), {P.ua, P.ub}, {}};
    if (const int g = st.chain->gap; g >= 0) way.u[1 - g] = way.u[g];
    TopoDS_Face beyond[2]; // the face each contact ends at
    for (int s = 0; s < 2; ++s) {
        const Side& side = st.side[s];
        const Hit& h = hits[s];
        way.h[s] = &h;
        way.at[s] = !h.at.IsNull() ? h.at : atStart ? side.runs.front().from : side.runs.back().to;
        if (h.u < 1e299) way.u[s] = h.u; // where a blend that takes the wall whole meets the next one instead
        beyond[s] = h.cap.IsNull() ? across(h.on, h.face) : h.cap;
        if (beyond[s].IsNull()) return !h.flush.IsNull() || !h.on.IsNull() || st.chain->onward[!atStart].side == s ? Traced::Open : Traced::No;
    }
    way.goal = beyond[1];
    const TopoDS_Face& goal = way.goal;
    const TopoDS_Vertex &va = way.at[0], &vb = way.at[1], &corner = way.corner;
    const Hit &ha = *way.h[0], &hb = *way.h[1];
    std::vector<Piece>& out = st.end[atStart ? 0 : 1];
    const size_t had[3] = {out.size(), handOver.size(), newEdges.size()};
    // A hollow's end on two faces of one plane, meeting at the edge's own end: the area the blend adds goes to the
    // second, which then shares the first one's edges under it.
    const HbLink& L = atStart ? st.chain->links.front() : st.chain->links.back();
    if (!st.ridge && st.chain->gap < 0 && !beyond[0].IsSame(goal) && (!ha.face.IsSame(L.Fa) || !hb.face.IsSame(L.Fb))) {
        auto has = [&](const TopoDS_Face& F) { for (TopExp_Explorer x(F, TopAbs_VERTEX); x.More(); x.Next()) if (x.Current().IsSame(corner)) return true; return false; };
        BRepAdaptor_Surface s1(beyond[0]), s2(goal);
        if (has(beyond[0]) && has(goal) && s1.GetType() == GeomAbs_Plane && s2.GetType() == GeomAbs_Plane &&
            s1.Plane().Axis().IsParallel(s2.Plane().Axis(), Precision::Angular()) && s1.Plane().Distance(s2.Plane().Location()) <= kHbSame) {
            // The side run past its wall gives up its face there; the other one, whose contact is on the wall, takes it.
            const int gives = ha.face.IsSame(L.Fa) ? 1 : 0;
            const TopoDS_Face& take = beyond[1 - gives];
            gp_Pnt2d uv[2];
            if (!onto(take, BRep_Tool::Pnt(way.at[gives]), uv[gives])) return Traced::No;
            uv[1 - gives] = uvOn(way.h[1 - gives]->on, take, way.h[1 - gives]->w);
            out.push_back({take, va, vb, way.u[0], ha.v, way.u[1], hb.v, uv[0], uv[1]});
            handOver.push_back({take, beyond[gives], corner, way.at[gives]});
            return Traced::Yes;
        }
    }
    TopoDS_Face C = beyond[0]; // the face it's on: where it came in, and over which edge
    TopoDS_Vertex from = va;
    double fu = way.u[0], fv = ha.v;
    TopoDS_Edge entry = ha.on;
    gp_Pnt2d entryUv = uvOn(ha.on, C, ha.w), uv;
    auto last = [&](const TopoDS_Face& F, const gp_Pnt2d& a, const gp_Pnt2d& b) { out.push_back({F, from, vb, fu, fv, way.u[1], hb.v, a, b}); return Traced::Yes; };
    std::vector<std::pair<TopoDS_Face, TopoDS_Edge>> been;
    for (bool first = true; !C.IsNull(); first = false) {
        if (std::any_of(been.begin(), been.end(), [&](const auto& b) { return b.first.IsSame(C) && b.second.IsSame(entry); })) return Traced::No; // round in a ring
        been.push_back({C, entry});
        if (C.IsSame(goal)) return last(C, entryUv, uvOn(hb.on, C, hb.w));
        if (onCorner(C, hb.face, vb, uv)) return last(C, entryUv, uv); // the other contact ends on a corner of the wall there, where this face ends too
        std::vector<EndCrossing> xs = crossingsOut(way, C, entry, from, first);
        if (debug) {
            std::printf("    march: %zu crossing(s) leaving the face\n", xs.size());
            for (const EndCrossing& o : xs) { const gp_Pnt p = P.S.Value(o.u, o.v); std::printf("      at (%g %g %g) u %g v %g%s\n", p.X() * 1e3, p.Y() * 1e3, p.Z() * 1e3, o.u, o.v, o.past.IsNull() ? "" : " past a vertex"); }
        }
        // The two contacts' own ends on that line: the faces lie in one plane there, and the edge between them under the
        // blend is on the part already. The face the blend's end is on takes it.
        bool passed = false;
        for (const EndCrossing& o : xs) {
            if (!o.past.IsSame(corner)) continue;
            const TopoDS_Face next = across(o.e, C);
            const gp_Pnt p = P.S.Value(o.u, o.v);
            if (next.IsSame(goal) && p.Distance(BRep_Tool::Pnt(vb)) <= kHbSame) {
                if (!onto(C, p, uv)) return Traced::No;
                handOver.push_back({C, goal, corner, vb});
                return last(C, entryUv, uv);
            }
            if (first && p.Distance(BRep_Tool::Pnt(va)) <= kHbSame) {
                if (!onto(next, p, entryUv)) return Traced::No;
                handOver.push_back({next, C, corner, va});
                entry = o.e;
                C = next;
                passed = true;
                break;
            }
        }
        if (passed) continue;
        if (xs.empty() && first && onCorner(goal, ha.face, va, uv)) return last(goal, uv, uvOn(hb.on, goal, hb.w)); // this contact ends on a corner of its wall, where the face the other one ends on starts
        for (int i = 1; xs.empty() && i <= solidFaces.Extent(); ++i) { // over a groove to the other piece of this face, and on from there
            const TopoDS_Face D = TopoDS::Face(solidFaces(i));
            if (D.IsSame(C) || D.Orientation() != C.Orientation() || !sameSurface(D, C)) continue;
            std::vector<EndCrossing> on = crossingsOut(way, D, entry, from, first);
            on.erase(std::remove_if(on.begin(), on.end(), [&](const EndCrossing& o) { return P.S.Value(o.u, o.v).Distance(BRep_Tool::Pnt(from)) <= kHbSame; }), on.end());
            if (!bridges(C, D, from, on)) continue;
            if (D.IsSame(goal)) return onto(D, BRep_Tool::Pnt(vb), uv) ? last(D, entryUv, uv) : Traced::No;
            C = D;
            xs = on;
        }
        if (xs.size() != 1) return Traced::No;
        const EndCrossing& x = xs[0];
        const TopoDS_Face next = across(x.e, C);
        if (next.IsNull()) {
            out.resize(had[0]);
            handOver.resize(had[1]);
            newEdges.resize(had[2]);
            return Traced::Open;
        }
        TopoDS_Vertex q;
        gp_Pnt2d tip[2];
        if (!x.past.IsNull() && BRep_Tool::Pnt(x.past).Distance(P.S.Value(x.u, x.v)) > kHbSame) { // across its line, past its vertex: a new edge along the line joins the two faces
            double f, l;
            q = vertexAt(BRep_Tool::Curve(x.e, f, l)->Value(x.w));
            if (runOn(x.e, x.past, x.end, x.w, q, C, next, tip).IsNull()) return Traced::No;
        } else { // across the edge: the corner side of it goes. Past it by less than the modelling resolution: through the vertex itself
            const double w = x.past.IsNull() ? x.w : x.end;
            q = x.past.IsNull() ? pointOn(x.e, w) : x.past;
            tip[0] = uvOn(x.e, C, w);
            tip[1] = uvOn(x.e, next, w);
        }
        if (!q.IsSame(from)) out.push_back({C, from, q, fu, fv, x.u, x.v, entryUv, tip[0]}); // left at the very corner it came to: no way over this face
        from = q; fu = x.u; fv = x.v; entry = x.e; entryUv = tip[1];
        C = next;
    }
    return Traced::No;
}

// The plane that cuts a blend where a sheet is open: the one the two borders its contacts leave by lie in, or else the one through the
// edge's own end V and both contacts', the same whatever way the face runs. None where those are on one line.
TopoDS_Face BlendStitch::openPlane(const TopoDS_Edge& a, const TopoDS_Edge& b, const gp_Pnt& V, const gp_Pnt& pa, const gp_Pnt& pb) {
    TopoDS_Face cap;
    if (gp_Pln plane; !a.IsNull() && !b.IsNull() && planeOf({a, b}, plane) == 1) { B.MakeFace(cap, new Geom_Plane(plane), kHbSame); return cap; }
    const gp_Vec to(V, pa), too(V, pb), n = to.Crossed(too);
    if (n.Magnitude() > kHbSame * std::max(to.Magnitude(), too.Magnitude())) B.MakeFace(cap, new Geom_Plane(V, gp_Dir(n)), kHbSame);
    return cap;
}

// An end where a sheet is open: nothing closes it, and a face that stands on one of its sides only stays as it is. The blend is cut by
// openPlane; where the edge's end and both contacts are on one line, by the plane through that line square to the walls.
bool BlendStitch::freeEnd(Strip& st, int e, int only) {
    const std::array<Hit, 2> h = endHits(st, e, only);
    for (int s = 0; s < 2; ++s) if (h[s].flush.IsNull() && (!h[s].cap.IsNull() || (h[s].on.IsNull() && st.chain->onward[e].side != s))) return false; // a face that grew to there would be left open
    const int far2 = e ? (int)st.patch.size() - 1 : 0, out = e ? 1 : -1;
    int over[2]; // the patch each contact stops on
    for (int s = 0; s < 2; ++s) over[s] = st.side[s].reach[e] >= 0 ? st.side[s].reach[e] : far2;
    const Patch *P[2] = {&st.patch[over[0]], &st.patch[over[1]]};
    auto at = [&](int s) {
        if (!h[s].at.IsNull()) return h[s].at;
        if (!h[s].flush.IsNull()) return st.stop[e][s].at;
        std::vector<Run>& runs = st.side[s].runs;
        if (st.side[s].reach[e] < 0) return e ? runs.back().to : runs.front().from;
        return e ? std::find_if(runs.rbegin(), runs.rend(), [](const Run& r) { return !r.none; })->to : std::find_if(runs.begin(), runs.end(), [](const Run& r) { return !r.none; })->from;
    };
    const HbLink& L = e ? st.chain->links.back() : st.chain->links.front();
    const gp_Pnt through = L.over ? st.opening[e].through : BRep_Tool::Pnt(chainEnd(st, e == 0));
    Piece piece{!h[0].flush.IsNull() ? h[0].flush : h[1].flush, at(0), at(1), h[0].u < 1e299 ? h[0].u : P[0]->ua, h[0].v, h[1].u < 1e299 ? h[1].u : P[1]->ub, h[1].v, nowhere, nowhere};
    if (piece.cap.IsNull()) piece.cap = openPlane(h[0].on, h[1].on, through, P[0]->c[0]->Value(h[0].v), P[1]->c[1]->Value(h[1].v));
    if (piece.cap.IsNull()) {
        const gp_Vec n = gp_Vec(P[0]->c[0]->Value(h[0].v), P[1]->c[1]->Value(h[1].v)).Crossed(faceNormalAt(L.Fa, through) + faceNormalAt(L.Fb, through));
        if (n.Magnitude() < 1e-300) return false;
        B.MakeFace(piece.cap, new Geom_Plane(through, gp_Dir(n)), kHbSame);
    }
    for (int s = 0; s < 2; ++s) if (!h[s].on.IsNull() && !across(h[s].on, h[s].face).IsNull()) standing.push_back({h[s].face, chainEnd(st, e == 0), at(s)});
    if (stopped && squared.count({st.chain - chains.data(), e})) {
        double e0, e1; gp_Pnt V; gp_Vec T;
        BRep_Tool::Curve(L.edge, e0, e1)->D1((e == 1) != L.rev ? e1 : e0, V, T);
        V = BRep_Tool::Pnt(chainEnd(st, e == 0));
        double most = 0;
        for (int s = 0; s < 2; ++s) { const gp_Vec to(V, P[s]->c[s]->Value(h[s].v)); const double on = std::abs(to.Dot(T.Normalized())); most = std::max(most, std::sqrt(std::max(0.0, to.SquareMagnitude() - on * on))); }
        stopped->push_back({V, most});
    }
    // From the one contact to the other the cut goes over the joints between their patches, and perhaps out over the next ones and back.
    struct End { TopoDS_Vertex at; double u, v; } ends[2] = {{piece.from, piece.u0, piece.v0}, {piece.to, piece.u1, piece.v1}};
    const int last2 = (int)st.patch.size() - 1;
    int k = e ? std::min(over[0], over[1]) : std::max(over[0], over[1]);
    if (last2 > 0) {
        const gp_Pln cut = GeomAdaptor_Surface(BRep_Tool::Surface(piece.cap)).Plane();
        const gp_Vec N = cut.Axis().Direction();
        enum class Met { Lost, Other, Out, In };
        // What the cut comes to first over patch k, from side s's end of it: the other end, or (at u) the joint with the next patch out or in.
        // The plane may cross a joint elsewhere too, on a line that isn't this one: so it's followed there, and never past a joint.
        auto first = [&](int k, int s, bool other, double& u) {
            const Patch& A = st.patch[k];
            const gp_Pnt start = A.S.Value(ends[s].u, ends[s].v), end = other ? A.S.Value(ends[1 - s].u, ends[1 - s].v) : start; // either may be on a joint itself
            struct Place { double u, v; Met what; };
            std::vector<Place> places;
            if (other) places.push_back({ends[1 - s].u, ends[1 - s].v, Met::Other});
            const auto [least, most] = std::minmax(A.ua, A.ub);
            for (const bool high : {false, true}) if (k != (high ? last2 : 0)) {
                const double v = high ? A.hi : A.lo;
                for (const HbPierce& x : hbPierce(A.S.across(v), least, most, BRep_Tool::Surface(piece.cap))) // a straight one is solved past its ends too
                    if (x.w >= least && x.w <= most && A.S.Value(x.w, v).Distance(start) > kHbSame && A.S.Value(x.w, v).Distance(end) > kHbSame) places.push_back({x.w, v, high == (e == 1) ? Met::Out : Met::In});
            }
            std::sort(places.begin(), places.end(), [&](const Place& a, const Place& b) { return std::abs(a.u - ends[s].u) < std::abs(b.u - ends[s].u); });
            double at = ends[s].u, v = ends[s].v;
            for (const Place& to : places) {
                for (double step = (to.u - at) / 16; at != to.u;) {
                    const double next = std::abs(to.u - at) <= std::abs(step) * 1.001 ? to.u : at + step;
                    gp_Pnt p, q; gp_Vec Su, Sv;
                    A.S.D1(at, v, p, Su, Sv);
                    const double guess = v - Su.Dot(N) / Sv.Dot(N) * (next - at);
                    double w = guess;
                    HbSettled settled;
                    bool on = false;
                    for (int it = 0; it < 40 && !on && std::isfinite(w); ++it) {
                        A.S.D1(next, w, q, Su, Sv);
                        const double by = gp_Vec(q, cut.Location()).Dot(N) / Sv.Dot(N);
                        w += by;
                        on = settled(std::abs(by) * Sv.Magnitude());
                    }
                    if (on && std::isfinite(w)) {
                        const gp_Pnt there = A.S.Value(next, guess);
                        if (A.S.Value(next, w).Distance(there) <= std::max(there.Distance(p), kHbSame)) { at = next; v = w; continue; }
                    }
                    if (std::abs(step /= 2) < 1e-4 * (most - least)) return Met::Lost;
                }
                if (A.S.Value(at, v).Distance(A.S.Value(to.u, to.v)) <= kHbSame) { u = to.u; return to.what; }
            }
            return Met::Lost;
        };
        auto goOut = [&](int s, double u) { // side s's end of it, over the joint with the next patch
            const Patch &A = st.patch[k], &D = st.patch[k + out];
            const double v = e ? A.hi : A.lo;
            const gp_Pnt p = A.S.Value(u, v);
            const End x{vertexAt(p), u, v}, &from = s ? x : ends[0], &to = s ? ends[1] : x;
            open.push_back({&st, e, k, {piece.cap, from.at, to.at, from.u, from.v, to.u, to.v, nowhere, nowhere}});
            st.side[s].joint[e ? k : k - 1] = x.at;
            for (Run& r : st.side[s].runs) if (r.none && r.k == k + out) r.from = r.to = x.at;
            ends[s] = x;
            return D.S.foot(p, ends[s].u, ends[s].v);
        };
        for (;; k += out) {
            const bool on[2] = {(over[0] - k) * out > 0, (over[1] - k) * out > 0}; // that contact goes on
            double u[2];
            Met met[2] = {Met::Out, Met::Out};
            for (int s = 0; s < 2; ++s) if (!on[s]) met[s] = first(k, s, !on[1 - s], u[s]);
            if (met[0] == Met::Other || met[1] == Met::Other || (k == far2 && met[0] != Met::In && met[1] != Met::In)) break;
            if (met[0] != Met::Out || met[1] != Met::Out) return false; // back in over the patch before, it would part this one
            for (int s = 0; s < 2; ++s) if (!on[s] && !goOut(s, u[s])) return false;
        }
        if (k != far2) st.kept[e] = k;
    }
    open.push_back({&st, e, k, {piece.cap, ends[0].at, ends[1].at, ends[0].u, ends[0].v, ends[1].u, ends[1].v, nowhere, nowhere}});
    return true;
}

// Every loose end: a point, a free end of a sheet, or across the faces there.
std::string BlendStitch::closeEnds() {
    for (Strip& st : strips) {
        if (st.chain->gap >= 0 && march(st, false, -1) != Traced::Yes) return "the way round what stands on the rim couldn't be traced";
        if (st.chain->closed) continue;
        for (int e = 0; e < 2; ++e) if (st.chain->pinch[e]) { // the one point, as an edge of the blend face alone
            const Patch& P = e ? st.patch.back() : st.patch.front();
            TopoDS_Edge point;
            B.MakeEdge(point);
            B.Add(point, st.stop[e][0].at.Oriented(TopAbs_FORWARD));
            B.Add(point, st.stop[e][0].at.Oriented(TopAbs_REVERSED));
            B.UpdateEdge(point, P.S.acrossUv(e ? P.v1 : P.v0), P.face, kHbSame);
            B.Range(point, P.face, P.su0, P.su1);
            B.Degenerated(point, true);
            st.cap[e].push_back(point);
        }
        for (int e = 0; e < 2; ++e) {
            if (st.chain->pinch[e] || st.chain->cut[e]) continue;
            for (int only : st.chain->corner[e] < 0 ? std::vector<int>{-1} : std::vector<int>{0, 1}) {
                if (only >= 0 && !(st.off[e] >> only & 1)) continue;
                const Traced way = march(st, e == 0, only);
                if (way == Traced::No || (way == Traced::Open && !freeEnd(st, e, only))) return std::string(e ? "the end" : "the start") + " couldn't be traced across the faces there";
            }
        }
    }
    return {};
}

// A contact of no length where another blend takes the whole wall: the border went out to it from where the two blends
// meet, along the very face the end is on, and the end curve comes back the same way. It starts where they meet.
std::string BlendStitch::emptyContactEnds() {
    for (Strip& st : strips) for (int e = 0; e < 2; ++e) for (int s = 0; s < 2; ++s) {
        if (st.chain->closed || st.empty || st.chain->corner[e] >= 0 || st.chain->corner[1 - e] < 0 || st.side[s].runs.size() != 1 || st.end[e].empty()) continue;
        Run& r = st.side[s].runs[0];
        Piece& p = s ? st.end[e].back() : st.end[e].front();
        if (!r.from.IsSame(r.to) || !(s ? p.to : p.from).IsSame(r.from)) continue;
        std::vector<Piece>& there = st.end[1 - e];
        for (size_t i = 0; i < there.size(); ++i) {
            const Piece q = there[i];
            const bool from = q.from.IsSame(r.from);
            if (q.onBlend || !q.cap.IsSame(p.cap) || (!from && !q.to.IsSame(r.from))) continue;
            r.from = r.to = from ? q.to : q.from;
            (s ? p.to : p.from) = r.from;
            (s ? p.u1 : p.u0) = from ? q.u1 : q.u0;
            (s ? p.v1 : p.v0) = from ? q.v1 : q.v0;
            (s ? p.b : p.a) = from ? q.b : q.a;
            there.erase(there.begin() + i);
            break;
        }
    }
    return {};
}

// An edge's point in a face's parameters: of a seam's two, and of the turns round a closed face, the one nearest.
gp_Pnt2d BlendStitch::uvNear(const TopoDS_Edge& e, const TopoDS_Face& F, double w, const gp_Pnt2d& about) {
    gp_Pnt2d best = nowhere;
    if (e.IsNull()) return best;
    const Handle(Geom_Surface) S = BRep_Tool::Surface(F);
    double du, dv;
    hbTurns(S, du, dv);
    const int us = du > 0 ? 1 : 0, vs = dv > 0 ? 1 : 0;
    for (const TopoDS_Shape& way : {e.Oriented(TopAbs_FORWARD), e.Oriented(TopAbs_REVERSED)}) {
        double f, l;
        const Handle(Geom2d_Curve) pc = BRep_Tool::CurveOnSurface(TopoDS::Edge(way), TopoDS::Face(F.Oriented(TopAbs_FORWARD)), f, l);
        if (pc.IsNull()) continue;
        for (int a = -us; a <= us; ++a) for (int b = -vs; b <= vs; ++b) {
            const gp_Pnt2d q = pc->Value(w).Translated(gp_Vec2d(a * du, b * dv));
            if (best.X() > 1e299 || q.Distance(about) < best.Distance(about)) best = q;
        }
    }
    return best;
}

// A curve in a surface's parameters, on the turn whose middle is nearest a point.
Handle(Geom2d_Curve) BlendStitch::onTurn(const Handle(Geom2d_Curve)& pc, const Handle(Geom_Surface)& S, double middle, double u, double v) {
    double du, dv;
    hbTurns(S, du, dv);
    const gp_Pnt2d m = pc->Value(middle);
    const gp_Vec2d by(du > 0 ? std::round((u - m.X()) / du) * du : 0, dv > 0 ? std::round((v - m.Y()) / dv) * dv : 0);
    return by.Magnitude() > 0 ? Handle(Geom2d_Curve)::DownCast(pc->Translated(by)) : pc;
}

// The contacts as edges, each on its blend face and the face under it.
std::string BlendStitch::contactEdges() {
    for (Strip& st : strips) for (int s = 0; s < 2; ++s)
        for (const Run& r : st.side[s].runs) {
            const Patch& P = st.patch[r.k];
            if (r.none) { st.contacts[s].push_back({}); continue; }
            if (r.on.IsNull()) { // about a point: an edge of the blend face alone
                TopoDS_Edge e;
                B.MakeEdge(e);
                B.Add(e, r.from.Oriented(TopAbs_FORWARD));
                B.Add(e, r.from.Oriented(TopAbs_REVERSED));
                B.UpdateEdge(e, P.S.alongUv(s == 0 ? P.ua : P.ub), P.face, kHbSame);
                B.Range(e, P.face, r.v0, r.v1);
                B.Degenerated(e, true);
                st.contacts[s].push_back(e);
                continue;
            }
            // Two blends touching along the middle of a face they take whole share one contact.
            const gp_Pnt middle = P.c[s]->Value((r.v0 + r.v1) / 2);
            size_t twin = 0;
            for (; twin < contactOf.size(); ++twin) {
                if (!contactRun[twin]->on.IsSame(r.on) || !r.edge.IsNull() || inPlace.Contains(contactOf[twin].first)) continue;
                if (!(contactRun[twin]->from.IsSame(r.to) && contactRun[twin]->to.IsSame(r.from)) && !(contactRun[twin]->from.IsSame(r.from) && contactRun[twin]->to.IsSame(r.to))) continue;
                double f, l, w;
                const Handle(Geom_Curve) o = BRep_Tool::Curve(contactOf[twin].first, f, l);
                GeomAPI_ProjectPointOnCurve pr(middle, o, f, l);
                if (pr.NbPoints() > 0 && (w = pr.LowerDistance(), w <= kHbSame)) break;
            }
            if (twin < contactOf.size()) {
                const TopoDS_Edge e = contactOf[twin].first;
                double f, l;
                const Handle(Geom_Curve) o = BRep_Tool::Curve(e, f, l);
                const gp_Pnt2d m = P.S.at(s == 0 ? P.ua : P.ub, (r.v0 + r.v1) / 2);
                const Handle(Geom2d_Curve) pc = hbOnSurface(o, f, l, P.S.S);
                if (pc.IsNull() || !onFace(e, onTurn(pc, P.S.S, (f + l) / 2, m.X(), m.Y()), P.face, f, l)) return "a contact two blends share couldn't be put on both";
                for (auto& [x, on] : newEdges) if (x.IsSame(e)) { on.erase(std::remove_if(on.begin(), on.end(), [&](const TopoDS_Face& F) { return F.IsSame(r.on); }), on.end()); on.push_back(P.face); }
                st.contacts[s].push_back(TopoDS::Edge(e.Oriented(contactRun[twin]->from.IsSame(r.from) && !r.from.IsSame(r.to) ? TopAbs_FORWARD : TopAbs_REVERSED)));
                continue;
            }
            const TopoDS_Edge e = makeEdge(P.c[s], r.v0, r.v1, r.from, r.to);
            newEdges.push_back({e, {P.face, r.on}});
            const Handle(Geom_Surface) S = BRep_Tool::Surface(r.on);
            Handle(Geom2d_Curve) pc = hbOnSurface(P.c[s], r.v0, r.v1, S);
            if (pc.IsNull()) return "a contact couldn't be put on its wall";
            double u0, u1, v0, v1;
            BRepTools::UVBounds(r.on, u0, u1, v0, v1);
            pc = onTurn(pc, S, (r.v0 + r.v1) / 2, (u0 + u1) / 2, (v0 + v1) / 2); // the one the face itself is given in
            if (!onFace(e, P.S.alongUv(s == 0 ? P.ua : P.ub), P.face, r.v0, r.v1) ||
                !onFace(e, joined(pc, r.v0, r.v1, r.on, uvNear(r.onFrom, r.on, r.wFrom, pc->Value(r.v0)), uvNear(r.onTo, r.on, r.wTo, pc->Value(r.v1))), r.on, r.v0, r.v1)) return "a contact couldn't be put on its wall";
            st.contacts[s].push_back(e);
            isContact.Add(e);
            contactOf.push_back({e, &st.chain->links[r.k], s});
            contactRun.push_back(&r);
            if (!r.edge.IsNull()) { along.push_back({r.edge, e}); inPlace.Add(e); holders.push_back({e, r.on}); }
        }
    return {};
}

// The section two blend faces share (or one, where it closes on itself), and those on the balls.
std::string BlendStitch::sectionEdges() {
    for (Strip& st : strips) {
        const int n = (int)st.patch.size();
        auto section = [&](const Patch& P, double v, double u0, double u1, const TopoDS_Vertex& ja, const TopoDS_Vertex& jb) {
            const bool aFirst = P.ua < P.ub;
            return makeEdge(P.S.across(v), u0, u1, aFirst ? ja : jb, aFirst ? jb : ja);
        };
        for (int k = 0; k < (st.chain->closed ? n : n - 1); ++k) {
            const int o = (k + 1) % n;
            if (st.parted(k) || st.cutOff(k) || st.cutOff(o)) { st.arcs.push_back({}); continue; }
            // The section they share is taken from the one turning a tight corner: it may end on the corner's axis, or where it folds, and nothing can be
            // projected there, where the face shrinks to a point.
            const Strip::Fold* tip = st.foldAt(o);
            const bool turned = (tip && tip->inside) || (st.patch[o].S.tight() && !st.patch[k].S.tight());
            const Patch &P = st.patch[turned ? o : k], &Q = st.patch[turned ? k : o];
            const double vp = turned ? P.lo : P.hi, vq = turned ? Q.hi : Q.lo;
            TopoDS_Vertex ends[2] = {st.side[0].joint[k], st.side[1].joint[k]};
            for (int c : {k, o}) if (st.over[c] >= 0) ends[st.over[c]] = st.tipAt(c, k);
            double u0 = P.su0, u1 = P.su1;
            for (const Strip::Fold* x : {st.foldAt(k), st.foldAt(k + 1)}) if (x) ((x->s == 0) == (P.ua < P.ub) ? u0 : u1) = x->u[x->o == k];
            for (int s = 0; s < 2; ++s) if (st.shortAt(k, s)) { double v; if (!P.S.foot(BRep_Tool::Pnt(ends[s]), (s == 0) == (P.ua < P.ub) ? u0 : u1, v)) return "a joint couldn't be made"; } // up to where an open end cuts it
            const TopoDS_Edge e = section(P, vp, u0, u1, ends[0], ends[1]);
            const Handle(Geom2d_Curve) onP = P.S.acrossUv(vp);
            Handle(Geom2d_Curve) onQ = Q.S.acrossUv(vq);
            bool same = P.su0 == Q.su0 && P.su1 == Q.su1; // both surfaces run across at one pace
            for (int i = 0; i <= 4 && same; ++i) { const double u = P.su0 + (P.su1 - P.su0) * i / 4; same = P.S.Value(u, vp).Distance(Q.S.Value(u, vq)) <= kHbSolved; }
            if (!same) {
                double f, l;
                onQ = hbOnSurface(BRep_Tool::Curve(e, f, l), u0, u1, Q.S.S);
                if (onQ.IsNull()) return "a joint couldn't be made";
                const gp_Pnt2d m = Q.S.at((Q.su0 + Q.su1) / 2, vq);
                onQ = onTurn(onQ, Q.S.S, (P.su0 + P.su1) / 2, m.X(), m.Y());
                for (int i = 0; i <= 8; ++i) { // the two blends really end in one place: a foot is found from far further off
                    const double u = u0 + (u1 - u0) * i / 8;
                    const gp_Pnt2d q = onQ->Value(u);
                    if (P.S.Value(u, vp).Distance(Q.S.S->Value(q.X(), q.Y())) > kHbSame) return "two blends of a chain don't meet at a joint";
                }
            }
            if (n == 1) { // a seam: forward where the blend starts
                if (P.S.swap) B.UpdateEdge(e, onP, onQ, P.face, kHbSame); else B.UpdateEdge(e, onQ, onP, P.face, kHbSame);
                B.Range(e, P.face, P.su0, P.su1);
                B.Continuity(e, P.face, P.face, GeomAbs_C1);
                newEdges.push_back({e, {P.face}});
            } else {
                newEdges.push_back({e, {P.face, Q.face}});
                if (!onFace(e, onP, P.face, u0, u1) || !onFace(e, onQ, Q.face, u0, u1)) return "a joint couldn't be made";
            }
            st.arcs.push_back(e);
        }
        for (int e = 0; e < 2; ++e) {
            const int c = st.chain->corner[e];
            if (st.chain->cut[e]) { // the flat face it stops on: between its last section and the lines square to the edge on both walls
                const Patch& P = e ? st.patch.back() : st.patch.front();
                const Hit h[2] = {e ? st.side[0].h1 : st.side[0].h0, e ? st.side[1].h1 : st.side[1].h0};
                const TopoDS_Vertex ends[2] = {e ? st.side[0].runs.back().to : st.side[0].runs.front().from, e ? st.side[1].runs.back().to : st.side[1].runs.front().from};
                const double v = e ? P.v1 : P.v0;
                const TopoDS_Edge arc = section(P, v, P.su0, P.su1, ends[0], ends[1]);
                if (!onFace(arc, P.S.acrossUv(v), P.face, P.su0, P.su1)) return "the face a blend stops on couldn't be made";
                newEdges.push_back({arc, {P.face}});
                st.cap[e].push_back(arc);
                const HbLink& L = e ? st.chain->links.back() : st.chain->links.front();
                double w0, w1;
                const Handle(Geom_Curve) ec = BRep_Tool::Curve(L.edge, w0, w1);
                gp_Pnt E; gp_Vec T;
                ec->D1((e == 1) != L.rev ? w1 : w0, E, T);
                Ball b; // out of the body: toward the blend at a ridge
                B.MakeFace(b.face, new Geom_Plane(E, gp_Dir((e == 1) != L.rev ? -T : T)), kHbSame);
                b.foot.push_back({h[0].face, ends[0]});
                b.rim = {arc, h[0].on, h[1].on};
                b.rimOn = {P.face, h[0].face, h[1].face};
                balls.push_back(b);
                HbCorner flat;
                flat.at = chainEnd(st, e == 0);
                flat.ends = {{(int)(st.chain - chains.data()), e}};
                flat.ridge = st.ridge;
                flat.flat = true;
                flat.name = L.base + "/end" + std::to_string(e + 1);
                corners.push_back(flat);
                continue;
            }
            if (c < 0 || !corners[c].ball()) continue;
            if (st.empty && (e == 1 || st.chain->corner[1 - e] < 0)) continue;
            const Patch& P = e ? st.patch.back() : st.patch.front();
            const double v = e ? P.hi : P.lo;
            const TopoDS_Edge arc = section(P, v, P.su0, P.su1, st.stop[e][0].at, st.stop[e][1].at);
            if (!onFace(arc, P.S.acrossUv(v), P.face, P.su0, P.su1)) return "a joint couldn't be made";
            st.cap[e].push_back(arc);
            balls[c].rim.push_back(arc);
            balls[c].rimOn.push_back(P.face);
        }
    }
    return {};
}

// An end curve: at each u across the blend, the v where the blend face meets the cap's surface, by Newton on blend
// point = cap point. Followed step by step from the end where the two cross most squarely, each start guessed from the
// points before, so it stays on its branch; then points are put in until the curve through them is right between them too.
// Where the cap is tangent to the blend across an end, the curve sets out along the blend, like a square root of u: there
// the steps in u start from nothing. slow: 1 at the start, 2 at the end, 3 at both.
// Where a blend face ends on another surface (p.cap): points on both, followed from the end where the two cross more squarely, then a
// curve fitted through them.
class BlendStitch::EndCurve {
public:
    EndCurve(BlendStitch& stitch, const Patch& B0, const Piece& p, int slow) : stitch(stitch), B0(B0), p(p), slow(slow), S(B0.S), CS(hbRound(BRep_Tool::Surface(p.cap))) {
        CS->Bounds(cu0, cu1, cv0, cv1);
        hbTurns(CS, du, dv);
        hbTurns(S.S, su, sv);
        mu = Precision::IsInfinite(cu1 - cu0) ? 0 : (cu1 - cu0) / 4;
        mv = Precision::IsInfinite(cv1 - cv0) ? 0 : (cv1 - cv0) / 4;
    }
    bool run(TopoDS_Edge& e) {
        if (!follow()) return false;
        bool iso = true;
        for (const At& a : pts) iso = iso && std::abs(a.v - pts[0].v) <= 1e-12 * (S.v1 - S.v0);
        return iso ? section(e) : fit() && edge(e);
    }

private:
    struct At { double s, v; gp_Pnt2d on; }; // s: 0 at the curve's start, 1 at its end
    double uAt(double s) { return p.u0 + (p.u1 - p.u0) * (slow == 0 ? s : slow == 1 ? s * s : slow == 2 ? s * (2 - s) : s * s * (3 - 2 * s)); }
    bool solve(At& a) {
        double w = a.v, cu = a.on.X(), cv = a.on.Y();
        HbSettled settled;
        for (int it = 0; it < 40; ++it) {
            gp_Pnt P, Q;
            gp_Vec Su, Sv, Cu, Cv;
            S.D1(uAt(a.s), w, P, Su, Sv);
            footFrom(CS, P, cu, cv); // from the nearest place on the cap the way across is right however flat the two cross
            CS->D1(cu, cv, Q, Cu, Cv);
            const gp_Vec nrm = Cu.Crossed(Cv), gap(P, Q);
            const double nn = nrm.SquareMagnitude(), d = Sv.Dot(nrm);
            if (nn < 1e-300 || std::abs(d) < 1e-300) return false;
            const double dw = gap.Dot(nrm) / d;
            const gp_Vec rest = Sv * dw - gap; // = Cu * dcu + Cv * dcv
            w += dw;
            cu += rest.Crossed(Cv).Dot(nrm) / nn;
            cv += Cu.Crossed(rest).Dot(nrm) / nn;
            if (!std::isfinite(w) || !std::isfinite(cu) || !std::isfinite(cv)) return false; // where the two touch, no way across is better than another
            if (!settled(std::abs(dw) * Sv.Magnitude())) continue; // where the two nearly touch, rounding leaves more of it
            if (!(S.Value(uAt(a.s), w).Distance(CS->Value(cu, cv)) <= kHbSolved)) continue;
            if ((du == 0 && (cu < cu0 - mu || cu > cu1 + mu)) || (dv == 0 && (cv < cv0 - mv || cv > cv1 + mv))) return false; // too far past the cap's own surface
            a.v = w;
            a.on = gp_Pnt2d(cu, cv);
            return true;
        }
        return false;
    }
    double square(double u, double v, const gp_Pnt2d& known, gp_Pnt2d& on) { // the cap's parameters there, and how squarely the two cross
        double a = known.X(), b = known.Y();
        if (a > 1e299) {
            GeomAPI_ProjectPointOnSurf pr(S.Value(u, v), CS);
            if (pr.NbPoints() == 0) return -1.0;
            pr.LowerDistanceParameters(a, b);
        }
        on = gp_Pnt2d(a, b);
        gp_Pnt P; gp_Vec Su, Sv, Cu, Cv;
        S.D1(u, v, P, Su, Sv);
        CS->D1(a, b, P, Cu, Cv);
        const gp_Vec n = Cu.Crossed(Cv);
        return n.Magnitude() < 1e-300 || Sv.Magnitude() < 1e-300 ? 0.0 : std::abs(n.Normalized().Dot(Sv.Normalized()));
    }
    static double near2(double w, double from, double turn) { return turn > 0 ? w - std::round((w - from) / turn) * turn : w; }
    At onBoth(At a) {
        const At was = a;
        if (!solve(a) || S.Value(uAt(a.s), a.v).Distance(S.Value(uAt(a.s), was.v)) > 2 * slack) return was;
        return At{a.s, near2(a.v, was.v, S.swap ? su : sv), gp_Pnt2d(near2(a.on.X(), was.on.X(), du), near2(a.on.Y(), was.on.Y(), dv))}; // the same point, not a turn round from it
    }
    BlendStitch& stitch;
    const Patch& B0;
    const Piece& p;
    const int slow; // how the points are spaced: 1, 2, 3 closer together at its start, its end, both
    const HbBand& S;
    const Handle(Geom_Surface) CS;
    double cu0, cu1, cv0, cv1, du, dv, su, sv; // the cap's limits, and a turn round it and round the blend
    double mu, mv;                             // as far as the cap goes on past its limits, as for a nearest point
    double slack = kHbSame;
    std::vector<At> pts;
    Handle(Geom2d_Curve) onBlend, onCap;

    bool follow() {
        gp_Pnt2d on0, on1;
        const double q0 = square(p.u0, p.v0, p.a, on0), q1 = square(p.u1, p.v1, p.b, on1);
        if (q0 < 0 || q1 < 0) return false;
        const bool back = q1 > q0;
        // Its ends lie on edges of the cap, which are only as close to the cap as the part itself is accurate: the curve is where
        // the two surfaces cross there too, and its ends in the faces' parameters are joined to those edges' own below.
        for (TopExp_Explorer x(p.cap, TopAbs_EDGE); x.More(); x.Next()) slack = std::max(slack, BRep_Tool::Tolerance(TopoDS::Edge(x.Current())));
        const At first = onBoth({0, p.v0, on0}), final2 = onBoth({1, p.v1, on1});
        pts = {back ? final2 : first};
        const double way = back ? -1 : 1, last = back ? 0 : 1;
        for (double step = 1.0 / 16; std::abs(last - pts.back().s) > step * 1.001;) {
            const At& o = pts.back();
            At a{o.s + way * step, o.v, o.on};
            if (pts.size() > 1) { // on in the direction of the last step
                const At& oo = pts[pts.size() - 2];
                const double k = (a.s - o.s) / (o.s - oo.s);
                a.v += (o.v - oo.v) * k;
                a.on.Translate(gp_Vec2d(oo.on, o.on) * k);
            } else { // on the way the two surfaces cross there, steep where the cap leans far along the blend
                gp_Pnt P, Q; gp_Vec Su, Sv, Cu, Cv;
                S.D1(uAt(o.s), o.v, P, Su, Sv);
                CS->D1(o.on.X(), o.on.Y(), Q, Cu, Cv);
                const gp_Vec nrm = Cu.Crossed(Cv);
                const double nn = nrm.SquareMagnitude(), d = Sv.Dot(nrm), ds = uAt(a.s) - uAt(o.s);
                if (nn > 1e-300 && std::abs(d) > 1e-9 * Sv.Magnitude() * std::sqrt(nn)) {
                    const double dv = -Su.Dot(nrm) / d * ds;
                    const gp_Vec by = Su * ds + Sv * dv;
                    a.v += dv;
                    a.on.Translate(gp_Vec2d(by.Crossed(Cv).Dot(nrm) / nn, Cu.Crossed(by).Dot(nrm) / nn));
                }
            }
            const double guess = a.v;
            const double far2 = S.Value(uAt(o.s), o.v).Distance(S.Value(uAt(a.s), guess));
            if (solve(a) && S.Value(uAt(a.s), a.v).Distance(S.Value(uAt(a.s), guess)) <= std::max(far2, kHbSame)) { pts.push_back(a); continue; }
            if ((step /= 2) < 1e-4) {
                if (stitch.debug) { const gp_Pnt p0 = S.Value(p.u0, p.v0), p1 = S.Value(p.u1, p.v1), at = S.Value(uAt(o.s), o.v); std::printf("    end curve (%.8g %.8g %.8g) to (%.8g %.8g %.8g) lost at s %.6g, (%.8g %.8g %.8g), squareness %g %g\n", p0.X() * 1e3, p0.Y() * 1e3, p0.Z() * 1e3, p1.X() * 1e3, p1.Y() * 1e3, p1.Z() * 1e3, o.s, at.X() * 1e3, at.Y() * 1e3, at.Z() * 1e3, q0, q1); }
                return false;
            }
        }
        At end = back ? first : final2;
        end.on.Translate(gp_Vec2d(du > 0 ? std::round((pts.back().on.X() - end.on.X()) / du) * du : 0, dv > 0 ? std::round((pts.back().on.Y() - end.on.Y()) / dv) * dv : 0));
        pts.push_back(end);
        if (back) std::reverse(pts.begin(), pts.end());
        return true;
    }
    // The cap cuts the blend along one section: that section, exactly.
    bool section(TopoDS_Edge& e) {
        TopoDS_Vertex vf = p.from, vl = p.to;
        const Handle(Geom_Curve) c3 = S.across(pts[0].v);
        const double f = std::min(p.u0, p.u1), l = std::max(p.u0, p.u1);
        const bool turn = p.u0 > p.u1;
        if (turn) std::swap(vf, vl);
        e = stitch.makeEdge(c3, f, l, vf, vl);
        stitch.newEdges.push_back({e, {B0.face, p.cap}});
        return stitch.onFace(e, S.acrossUv(pts[0].v), B0.face, f, l) && stitch.onFace(e, stitch.joined(hbOnSurface(c3, f, l, CS), f, l, p.cap, turn ? p.b : p.a, turn ? p.a : p.b), p.cap, f, l);
    }
    // More points until the curve on the one is on the other too.
    bool fit() {
        for (int round = 0;; ++round) {
            std::vector<double> s, uv, cap;
            for (const At& a : pts) { s.push_back(a.s); const gp_Pnt2d q = S.at(uAt(a.s), a.v); uv.insert(uv.end(), {q.X(), q.Y()}); cap.insert(cap.end(), {a.on.X(), a.on.Y()}); }
            onBlend = hbSpline2d(s, uv);
            onCap = hbSpline2d(s, cap);
            if (onBlend.IsNull() || onCap.IsNull()) return false;
            std::vector<At> more{pts[0]};
            double worst = 0;
            for (size_t i = 1; i < pts.size(); ++i) {
                At a{(pts[i - 1].s + pts[i].s) / 2, 0, {}};
                const gp_Pnt2d q = onBlend->Value(a.s), c = onCap->Value(a.s);
                a.v = S.swap ? q.X() : q.Y();
                a.on = c;
                const gp_Pnt was = S.S->Value(q.X(), q.Y());
                double x = c.X(), y = c.Y();
                if (footFrom(CS, was, x, y) && was.Distance(CS->Value(x, y)) <= 2e-2 * kHbSame) { // on both already: it stays there (where the two only touch, solving again would wander along them)
                    a.on = gp_Pnt2d(x, y);
                    if (const double off = CS->Value(c.X(), c.Y()).Distance(CS->Value(x, y)); off > 2e-2 * kHbSame) { more.push_back(a); worst = std::max(worst, off); }
                    more.push_back(pts[i]);
                    continue;
                }
                if (!solve(a)) { if (was.Distance(CS->Value(c.X(), c.Y())) > kHbSame / 2) return false; more.push_back(pts[i]); continue; }
                const double off = std::max(was.Distance(S.Value(uAt(a.s), a.v)), CS->Value(c.X(), c.Y()).Distance(CS->Value(a.on.X(), a.on.Y())));
                if (off > 2e-2 * kHbSame) { more.push_back(a); worst = std::max(worst, off); }
                more.push_back(pts[i]);
            }
            if (more.size() == pts.size()) break;
            if (round == 8) { if (stitch.debug && worst > kHbSame) std::printf("    end curve still %.3g off\n", worst); if (worst > kHbSame) return false; break; }
            pts = more;
        }
        return true;
    }
    bool edge(TopoDS_Edge& e) {
        std::vector<double> s, xyz;
        for (const At& a : pts) { s.push_back(a.s); const gp_Pnt q = S.Value(uAt(a.s), a.v); xyz.insert(xyz.end(), {q.X(), q.Y(), q.Z()}); }
        e = stitch.makeEdge(hbSpline(s, xyz), 0, 1, p.from, p.to);
        stitch.newEdges.push_back({e, {B0.face, p.cap}});
        const bool a0 = stitch.onFace(e, stitch.joined(onBlend, 0, 1, B0.face, S.at(p.u0, p.v0), S.at(p.u1, p.v1)), B0.face, 0, 1), a1 = a0 && stitch.onFace(e, stitch.joined(onCap, 0, 1, p.cap, p.a, p.b), p.cap, 0, 1);
        if (stitch.debug && !a1) std::printf("    end curve off its %s, %zu points\n", a0 ? "cap" : "blend", pts.size());
        return a1;
    }
};

bool BlendStitch::endEdge(const Patch& B0, const Piece& p, TopoDS_Edge& e) {
    const size_t had = newEdges.size();
    for (int slow = 0; slow < 4; ++slow) {
        if (EndCurve(*this, B0, p, slow).run(e)) return true;
        newEdges.resize(had);
    }
    return false;
}

// The same round what stands on the rim, where the curve may turn back across the blend and along it: followed by its own length.
bool BlendStitch::roundEdge(const Patch& P, const Piece& p, TopoDS_Edge& e) {
    const HbBand cap{BRep_Tool::Surface(p.cap), false, -1e300, 1e300, -1e300, 1e300};
    gp_Pnt2d a = p.a, b = p.b;
    if ((a.X() > 1e299 && !onto(p.cap, P.S.Value(p.u0, p.v0), a)) || (b.X() > 1e299 && !onto(p.cap, P.S.Value(p.u1, p.v1), b))) return false;
    const double W = P.c[0]->Value(p.v0).Distance(P.c[1]->Value(p.v0));
    std::vector<std::array<double, 4>> at;
    for (double sense : {1.0, -1.0}) if (walkBoth(P.S, cap, W, {p.u0, p.v0, a.X(), a.Y()}, {p.u1, p.v1, b.X(), b.Y()}, sense, at)) {
        SharedLine line;
        if (!lineBoth(P.S, cap, W, at, line)) return false;
        const auto& [t, xyz, onP, onCap] = line;
        e = makeEdge(hbSpline(t, xyz), t.front(), t.back(), p.from, p.to);
        newEdges.push_back({e, {P.face, p.cap}});
        return onFace(e, onP, P.face, t.front(), t.back()) && onFace(e, onCap, p.cap, t.front(), t.back());
    }
    return false;
}

// A line two faces share as a curve, and on each: points put in until it's right between them too.
bool BlendStitch::lineBoth(const HbBand& SA, const HbBand& SD, double W, std::vector<std::array<double, 4>> at, SharedLine& line) {
    auto& [t, xyz, onA, onD] = line;
    for (int round = 0;; ++round) { // points put in until the curve is right between them too
        std::vector<double> pa, pd;
        t.clear(); xyz.clear();
        gp_Pnt last;
        for (const auto& x : at) {
            const gp_Pnt p = SA.Value(x[0], x[1]);
            t.push_back(t.empty() ? 0 : t.back() + last.Distance(p));
            last = p;
            xyz.insert(xyz.end(), {p.X(), p.Y(), p.Z()});
            const gp_Pnt2d a = SA.at(x[0], x[1]), d = SD.at(x[2], x[3]);
            pa.insert(pa.end(), {a.X(), a.Y()});
            pd.insert(pd.end(), {d.X(), d.Y()});
        }
        onA = hbSpline2d(t, pa);
        onD = hbSpline2d(t, pd);
        if (onA.IsNull() || onD.IsNull()) return false;
        std::vector<std::array<double, 4>> more{at[0]};
        for (size_t i = 1; i < at.size(); ++i) {
            const gp_Pnt2d a = onA->Value((t[i - 1] + t[i]) / 2), d = onD->Value((t[i - 1] + t[i]) / 2);
            std::array<double, 4> x{SA.swap ? a.Y() : a.X(), SA.swap ? a.X() : a.Y(), SD.swap ? d.Y() : d.X(), SD.swap ? d.X() : d.Y()};
            const gp_Pnt p = SA.Value(x[0], x[1]);
            double way[4];
            const bool on = alongBoth(SA, SD, W, x.data(), way) && settleBoth(SA, SD, W, x.data(), way);
            if (on && p.Distance(SA.Value(x[0], x[1])) > 2e-2 * kHbSame) more.push_back(x);
            more.push_back(at[i]);
        }
        if (more.size() == at.size()) return true;
        if (round == 8) return false;
        at = more;
    }
}

// The lines two blends share, as edges.
std::string BlendStitch::creaseEdges() {
    for (Crease& c : creases) {
        const Patch &A = strips[c.a].patch[c.ka], &D = strips[c.b].patch[c.kb];
        const double W = A.c[0]->Value((A.v0 + A.v1) / 2).Distance(A.c[1]->Value((A.v0 + A.v1) / 2));
        SharedLine line;
        if (!lineBoth(A.S, D.S, W, c.at, line)) return "the line two blends share couldn't be made";
        const auto& [t, xyz, onA, onD] = line;
        c.edge = makeEdge(hbSpline(t, xyz), t.front(), t.back(), c.from, c.to);
        newEdges.push_back({c.edge, {A.face, D.face}});
        if (!onFace(c.edge, onA, A.face, t.front(), t.back()) || !onFace(c.edge, onD, D.face, t.front(), t.back())) return "the line two blends share couldn't be made";
        strips[c.a].cap[c.ea].push_back(c.edge);
        strips[c.b].cap[c.eb].push_back(c.edge);
    }
    return {};
}

// The mitres and folds at corners tighter than the blend, as edges.
std::string BlendStitch::tightCornerEdges() {
    for (const Miter& m : miters) {
        const int n = (int)m.st->patch.size();
        if (!endEdge(m.st->patch[(m.k + n - 1) % n], m.p, m.st->ridgeLine[m.k])) return "the blends beside a corner tighter than them couldn't be mitred";
    }
    for (Strip& st : strips) for (Fold& x : st.folds) {
        const Side& far2 = st.side[1 - x.s];
        if (!x.inside) for (const Run& r : far2.runs) if (r.k == x.on && (x.cut.from.IsNull() || x.atStart)) { x.cut.from = x.atStart ? r.to : r.from; const TopoDS_Edge& e = x.atStart ? r.onTo : r.onFrom; if (!e.IsNull()) x.cut.a = uvOn(e, x.cut.cap, x.atStart ? r.wTo : r.wFrom); }
        const Patch& P = st.patch[x.on];
        const bool r = x.ridge.cap.IsNull() || endEdge(P, x.ridge, st.ridgeLine[x.o]), c = r && (x.crease[0].cap.IsNull() || endEdge(st.patch[x.o].turned(), x.crease[0], x.creaseLine[0])) && (x.crease[1].cap.IsNull() || endEdge(st.patch[x.o].turned(), x.crease[1], x.creaseLine[1])), w = c && (x.inside || endEdge(P, x.cut, x.cutLine));
        if (debug && !w) std::printf("    corner %d: %s not found\n", x.o, !r ? "the mitre" : !c ? "the line on the corner's face" : "the line on the wall");
        if (!w) return "the blends round a corner tighter than them couldn't be trimmed";
    }
    return {};
}

// The blends' borders at a sheet's free ends.
std::string BlendStitch::openEndEdges() {
    for (const Open& o : open) {
        const Patch& P = o.st->patch[o.k];
        const Piece& p = o.p;
        TopoDS_Edge edge;
        if (!endEdge(P, p, edge)) return "a blend couldn't be cut flush with a sheet's border";
        B.UpdateEdge(edge, Handle(Geom2d_Curve)(), p.cap, kHbSame); // that plane isn't one of the sheet's faces
        newEdges.back().second = {P.face};
        if (o.k == (o.e ? (int)o.st->patch.size() - 1 : 0)) o.st->cap[o.e].push_back(edge); else o.st->cuts.push_back({o.k, o.e, edge});
    }
    return {};
}

// The other end curves, each also a border of what it ends on where that is a blend or a corner.
std::string BlendStitch::endEdges() {
    for (Strip& st : strips) for (int e = 0; e < 2; ++e) for (const Piece& p : st.end[e]) {
        TopoDS_Edge edge;
        const Patch& P = e ? st.patch.back() : st.patch.front();
        if (!(st.chain->gap >= 0 ? roundEdge(P, p, edge) : endEdge(P, p, edge))) return "an end curve couldn't be solved on its face";
        st.cap[e].push_back(edge);
        if (const int c = st.chain->corner[e]; c >= 0 && corners[c].flat) { balls[c].rim.push_back(edge); balls[c].rimOn.push_back((e ? st.patch.back() : st.patch.front()).face); }
        if (p.onBlend) for (Strip& o : strips) for (int k = 0; k < 2; ++k) if (p.cap.IsSame((k ? o.patch.back() : o.patch.front()).face) && o.chain->corner[k] == st.chain->corner[e] && (&o != &st || k != e)) o.cap[k].push_back(edge); // the other blend's end too
    }
    for (Strip& st : strips) for (int e = 0; e < 2; ++e) { // a strip of no length: what it ends on at one end borders the ball at the other
        const int c = st.chain->corner[e];
        if (!st.empty || c < 0) continue;
        const int o = st.chain->corner[1 - e];
        if (o >= 0 && e == 0) continue; // two balls: the arc made for one, below
        const std::vector<TopoDS_Edge>& shared = o >= 0 ? st.cap[0] : st.cap[1 - e];
        for (const TopoDS_Edge& x : shared) { balls[c].rim.push_back(x); balls[c].rimOn.push_back(st.patch[0].face); }
        if (o >= 0) st.cap[1] = st.cap[0];
    }
    return {};
}

// The balls' faces and the flat ones, inside the borders the blends gave them.
std::string BlendStitch::cornerFaces() {
    for (size_t i = 0; i < corners.size(); ++i) {
        const bool flat = corners[i].flat;
        if (!flat && !corners[i].ball()) continue;
        Ball& b = balls[i];
        struct Side { TopoDS_Edge e; TopoDS_Face on; bool forward; TopoDS_Vertex from; };
        std::vector<Side> sides; // its border, in order round it
        TopoDS_Vertex at = b.foot[0].second;
        std::vector<bool> used(b.rim.size(), false);
        for (size_t k = 0; k < b.rim.size(); ++k) {
            size_t j = 0;
            TopoDS_Vertex vf, vl;
            for (; j < b.rim.size(); ++j) {
                TopExp::Vertices(TopoDS::Edge(b.rim[j].Oriented(TopAbs_FORWARD)), vf, vl);
                if (!used[j] && (vf.IsSame(at) || vl.IsSame(at))) break;
            }
            if (j == b.rim.size()) return "the blends don't close round a corner";
            used[j] = true;
            sides.push_back({b.rim[j], b.rimOn[j], bool(vf.IsSame(at)), at});
            at = sides.back().forward ? vl : vf;
        }
        if (sides.empty() || !at.IsSame(sides[0].from)) return "the blends don't close round a corner";
        int pole = -1; // the side that starts at the ball's pole
        if (!flat) {
            // Its pole is one of its own corners, the one with the others nearest its equator: the two sides that meet there run
            // along the ball's own lines, and the third too on a square corner, so a grid fits it.
            auto out = [&](const TopoDS_Vertex& V) { return gp_Dir(gp_Vec(b.centre, BRep_Tool::Pnt(V))); };
            gp_XYZ mid(0, 0, 0);
            for (const auto& [F, V] : b.foot) mid += out(V).XYZ();
            if (mid.Modulus() < 1e-300) return "a corner's ball has no side to show";
            gp_Dir up = gp_Dir(mid).Reversed(), side = gp_Ax2(b.centre, up).XDirection();
            double best = 1;
            for (size_t k = 0; k < sides.size() && b.foot.size() == 3 && sides.size() == 3; ++k) {
                double off = 0; // the sine of how far the others are from the equator
                for (const Side& o : sides) if (&o != &sides[k]) off = std::max(off, std::abs(out(o.from).Dot(out(sides[k].from))));
                const gp_Vec across = gp_Vec(out(sides[k].from)).Crossed(gp_Vec(mid));
                if (off < best - 1e-9 && across.Magnitude() > 1e-6) { best = off; pole = (int)k; }
            }
            if (pole >= 0) {
                up = out(sides[pole].from);
                side = gp_Dir(gp_Vec(up) * mid.Dot(up.XYZ()) - gp_Vec(mid)); // the seam is on the far side
            }
            B.MakeFace(b.face, new Geom_SphericalSurface(gp_Ax3(b.centre, up, side), corners[i].radius), kHbSame);
        }
        const Handle(Geom_Surface) S = BRep_Tool::Surface(b.face);
        TopoDS_Wire ring;
        B.MakeWire(ring);
        double area = 0;
        gp_Pnt2d start, last;
        auto goOn = [&](const gp_Pnt2d& p) { area += (last.X() * p.Y() - p.X() * last.Y()) / 2; last = p; };
        const size_t first = pole < 0 ? 0 : (size_t)pole;
        for (size_t k = 0; k < sides.size(); ++k) {
            const Side& side = sides[(first + k) % sides.size()];
            double f, l;
            const Handle(Geom_Curve) c = BRep_Tool::Curve(side.e, f, l);
            const Handle(Geom2d_Curve) pc = hbOnSurface(c, f, l, S);
            double f2, l2;
            if (!flat || BRep_Tool::CurveOnSurface(side.e, b.face, f2, l2).IsNull()) { // a flat's own were made on it
                if (!onFace(side.e, pc, b.face, f, l)) return "a ball's border couldn't be put on it";
                newEdges.push_back({side.e, {side.on, b.face}});
            }
            if (k == 0) start = last = pc->Value(side.forward ? f : l);
            for (int m = 0; m <= 16; ++m) goOn(pc->Value(side.forward ? f + (l - f) * m / 16 : l - (l - f) * m / 16));
            B.Add(ring, side.e.Oriented(side.forward ? TopAbs_FORWARD : TopAbs_REVERSED));
        }
        if (pole >= 0) { // round the pole, from the last side back to the first: an edge of no length
            const gp_Vec2d turn(last, start);
            if (std::abs(turn.X()) < 1e-9) return "a ball's border couldn't be put on it";
            TopoDS_Edge point;
            B.MakeEdge(point);
            B.Add(point, sides[pole].from.Oriented(TopAbs_FORWARD));
            B.Add(point, sides[pole].from.Oriented(TopAbs_REVERSED));
            B.UpdateEdge(point, new Geom2d_Line(last, gp_Dir2d(turn.X(), 0)), b.face, kHbSame);
            B.Range(point, b.face, 0, std::abs(turn.X()));
            B.Degenerated(point, true);
            B.Add(ring, point);
        }
        goOn(start);
        ring.Closed(true);
        if (area < 0) ring.Reverse();
        B.Add(b.face, ring);
    }
    return {};
}

// Split edges: pieces sharing the old edge's curve and its curves on both its faces.
std::string BlendStitch::splitEdges() {
    for (Split& s : splits) {
        std::sort(s.at.begin(), s.at.end(), [](const auto& x, const auto& y) { return x.first < y.first; });
        const TopoDS_Edge ef = TopoDS::Edge(s.e.Oriented(TopAbs_FORWARD));
        TopoDS_Vertex vf, vl;
        TopExp::Vertices(ef, vf, vl);
        double f, l;
        const Handle(Geom_Curve) c = BRep_Tool::Curve(ef, f, l);
        std::vector<TopoDS_Face> two;
        for (const TopoDS_Face& F : facesOf(ef)) { bool have = false; for (const TopoDS_Face& o : two) have |= o.IsSame(F); if (!have) two.push_back(TopoDS::Face(F.Oriented(TopAbs_FORWARD))); }
        std::vector<TopoDS_Edge> pieces;
        double w0 = f;
        TopoDS_Vertex v0 = vf;
        auto piece = [&](double w1, const TopoDS_Vertex& v1) {
            TopoDS_Edge p;
            B.MakeEdge(p, c, BRep_Tool::Tolerance(ef));
            B.Add(p, v0.Oriented(TopAbs_FORWARD));
            B.Add(p, v1.Oriented(TopAbs_REVERSED));
            for (const TopoDS_Face& F : two) {
                double pf, pl;
                const Handle(Geom2d_Curve) pc = BRep_Tool::CurveOnSurface(ef, F, pf, pl);
                if (pc.IsNull()) return false;
                if (!BRep_Tool::IsClosed(ef, F)) { B.UpdateEdge(p, pc, F, BRep_Tool::Tolerance(ef)); continue; }
                const Handle(Geom2d_Curve) back = BRep_Tool::CurveOnSurface(TopoDS::Edge(ef.Reversed()), F, pf, pl); // a seam: one curve each way
                if (back.IsNull()) return false;
                B.UpdateEdge(p, pc, back, F, BRep_Tool::Tolerance(ef));
                B.Continuity(p, F, F, BRep_Tool::Continuity(ef, F, F));
            }
            B.Range(p, w0, w1);
            B.SameParameter(p, BRep_Tool::SameParameter(ef));
            pieces.push_back(p);
            w0 = w1;
            v0 = v1;
            return true;
        };
        for (const auto& [w, v] : s.at) if (!piece(w, v)) return "a split edge has no curve on a face";
        if (!piece(l, vl)) return "a split edge has no curve on a face";
        replaced.push_back({ef, pieces});
    }
    for (const HbLink* l : allLinks) dropped.Add(l->edge);
    for (const auto& [brink, N] : along) {
        const TopoDS_Edge forward = TopoDS::Edge(brink.Oriented(TopAbs_FORWARD));
        bool part = false; // a piece of it only, where it was split
        for (auto& [old, ps] : replaced) if (old.IsSame(brink)) for (TopoDS_Edge& p : ps) {
            const TopoDS_Vertex a = TopExp::FirstVertex(p, true), b = TopExp::LastVertex(p, true), c = TopExp::FirstVertex(N, true), d = TopExp::LastVertex(N, true);
            if (part || !((a.IsSame(c) && b.IsSame(d)) || (a.IsSame(d) && b.IsSame(c)))) continue;
            p = TopoDS::Edge(N.Oriented(a.IsSame(c) ? TopAbs_FORWARD : TopAbs_REVERSED));
            part = true;
        }
        if (part) continue;
        bool same = TopExp::FirstVertex(N, false).IsSame(TopExp::FirstVertex(forward, false));
        if (BRep_Tool::IsClosed(brink)) { double f, l, nf, nl; gp_Pnt p; gp_Vec d, e; BRep_Tool::Curve(forward, f, l)->D1(f, p, d); BRep_Tool::Curve(N, nf, nl)->D1(nf, p, e); same = d.Dot(e) > 0; }
        replaced.push_back({forward, {TopoDS::Edge(N.Oriented(same ? TopAbs_FORWARD : TopAbs_REVERSED))}});
    }
    return {};
}

bool BlendStitch::substitute(const TopoDS_Edge& e, std::vector<TopoDS_Edge>& ring) {
    for (const auto& [old, ps] : replaced) {
        if (!old.IsSame(e)) continue;
        const bool rev = e.Orientation() == TopAbs_REVERSED;
        for (size_t k = 0; k < ps.size(); ++k) {
            const TopoDS_Edge& p = ps[rev ? ps.size() - 1 - k : k];
            ring.push_back(TopoDS::Edge(p.Oriented(TopAbs::Compose(p.Orientation(), e.Orientation()))));
        }
        return true;
    }
    return false;
}

TopoDS_Face BlendStitch::faceInSolid(const TopoDS_Face& F) { const int i = solidFaces.FindIndex(F); return i > 0 ? TopoDS::Face(solidFaces(i)) : TopoDS_Face(); }

// A face's boundary as it is after the splits, wire by wire, in order. False when a wire can't be followed whole.
bool BlendStitch::ringsOf(const TopoDS_Face& F0, std::vector<std::vector<TopoDS_Edge>>& rings) {
    for (TopExp_Explorer wx(F0, TopAbs_WIRE); wx.More(); wx.Next()) {
        const TopoDS_Wire W = TopoDS::Wire(wx.Current());
        int count = 0, seen = 0;
        for (TopoDS_Iterator it(W); it.More(); it.Next()) ++count;
        std::vector<TopoDS_Edge> ring;
        for (BRepTools_WireExplorer we(W, F0); we.More(); we.Next()) {
            ++seen;
            const TopoDS_Edge e = we.Current();
            if (e.Orientation() != TopAbs_FORWARD && e.Orientation() != TopAbs_REVERSED) return false;
            if (!substitute(e, ring)) ring.push_back(e);
        }
        if (seen != count) return false;
        rings.push_back(ring);
    }
    return true;
}

// Whether F loses that edge.
bool BlendStitch::goesFrom(const TopoDS_Edge& e, const TopoDS_Face& F) const {
    for (const auto& [c, G] : holders) if (c.IsSame(e)) return !G.IsSame(F);
    return dropped.Contains(e) && !handed.Contains(e);
}

// Edges that change face where a face grew over them, and those a wall leaves to the faces standing on them.
std::string BlendStitch::handEdgesOver() {
    auto pieceOf = [&](const TopoDS_Edge& e) { for (const auto& [old, ps] : replaced) for (const TopoDS_Edge& p : ps) if (p.IsSame(e)) return old; return e; }; // the edge it's a piece of, or itself
    for (const Standing& h : standing) {
        std::vector<std::vector<TopoDS_Edge>> rings;
        if (!ringsOf(TopoDS::Face(faceInSolid(h.wall).Oriented(TopAbs_FORWARD)), rings)) return "a wire couldn't be followed";
        bool found = false;
        for (const std::vector<TopoDS_Edge>& ring : rings) {
            const int m = (int)ring.size();
            int a = -1, b = -1;
            for (int i = 0; i < m; ++i) { const TopoDS_Vertex s = TopExp::FirstVertex(ring[i], true); if (s.IsSame(h.corner)) a = i; if (s.IsSame(h.to)) b = i; }
            if (a < 0 || b < 0 || found) continue;
            for (const auto& [s, t] : {std::pair(a, b), std::pair(b, a)}) { // the way round that isn't along the blended edge
                std::vector<TopoDS_Edge> way;
                bool blended = false;
                for (int i = s; i != t; i = (i + 1) % m) { way.push_back(ring[i]); blended |= isChainEdge(pieceOf(ring[i])); }
                if (blended) continue;
                for (const TopoDS_Edge& e : way) if (const TopoDS_Face G = across(pieceOf(e), h.wall); !G.IsNull()) holders.push_back({e, G});
                found = true;
                break;
            }
        }
        if (!found) return "the edges a face stands on at the end weren't found";
    }
    for (const HandOver& h : handOver) { // the first face's edges under the blend, from the corner out to the contact, now border the other
        const TopoDS_Face U = TopoDS::Face(faceInSolid(h.under).Oriented(TopAbs_FORWARD));
        std::vector<std::vector<TopoDS_Edge>> rings;
        if (!ringsOf(U, rings)) return "a wire couldn't be followed";
        std::vector<TopoDS_Edge> own;
        for (const std::vector<TopoDS_Edge>& ring : rings) {
            const int m = (int)ring.size();
            int a = -1, b = -1;
            for (int i = 0; i < m; ++i) { const TopoDS_Vertex s = TopExp::FirstVertex(ring[i], true); if (s.IsSame(h.corner)) a = i; if (s.IsSame(h.to)) b = i; }
            if (a < 0 || b < 0 || !own.empty()) continue;
            auto onWall = [&](const TopoDS_Edge& e) { // it, or the edge it's a piece of, borders a wall
                const TopoDS_Edge was = pieceOf(e);
                if (!h.edge.IsNull()) return bool(was.IsSame(h.edge));
                for (const TopoDS_Face& F : facesOf(was)) if (walls.Contains(F)) return true;
                return false;
            };
            auto arc = [&](int s, int t) { std::vector<TopoDS_Edge> r; for (int i = s; i != t; i = (i + 1) % m) { if (!onWall(ring[i])) return std::vector<TopoDS_Edge>(); r.push_back(ring[i]); } return r; };
            own = arc(a, b);
            if (own.empty()) own = arc(b, a);
        }
        if (own.empty()) return "the edges under the blend's end weren't found";
        for (const TopoDS_Edge& e : own) {
            double f, l;
            const Handle(Geom_Curve) c = BRep_Tool::Curve(e, f, l);
            if (!onFace(e, hbOnSurface(c, f, l, BRep_Tool::Surface(h.cap)), h.cap, f, l)) return "an edge under the blend's end couldn't be put on its face";
            newEdges.push_back({TopoDS::Edge(e.Oriented(TopAbs_FORWARD)), {h.cap}});
            handed.Add(e);
        }
    }
    return {};
}

// One face with its new edges. They form paths from one point of its boundary to another, or loops inside it. A path has
// the part that stays on one side and the part under the blend on the other, so along the boundary the two take turns at
// every path's end; an edge known to go says which is which. What stays is then followed round through the paths: each
// way round is a face. A loop takes the place of the wire whose edges were blended.
// 0: failed, 1: done, 2: wait (no edge of a wire is known to go yet).
// One face round the blends: its wires cut where the blends' edges end on them, and closed along those edges instead.
class BlendStitch::Recut {
public:
    Recut(BlendStitch& stitch, const TopoDS_Face& F) : stitch(stitch), F(F), F0(TopoDS::Face(F.Oriented(TopAbs_FORWARD))) { for (const auto& [a, b] : stitch.bridged) if (a.IsSame(F)) more = b; }
    int run(std::vector<TopoDS_Face>& out) { // 1: done; 0: it can't be; 2: which side goes isn't known yet
        for (auto stage : {&Recut::findPaths, &Recut::findEnds, &Recut::chooseSides, &Recut::followWires, &Recut::placeLoops}) if (const int r = (this->*stage)(); r != 1) return r;
        return makeFaces(out);
    }

private:
    int failed(int where) {
        if (!stitch.debug) return 0;
        std::printf("    recut stopped at %d\n", where);
        auto line = [&](const char* what, const TopoDS_Edge& e) { const gp_Pnt p = BRep_Tool::Pnt(TopExp::FirstVertex(e, true)), q = BRep_Tool::Pnt(TopExp::LastVertex(e, true)); std::printf("      %s (%.8g %.8g %.8g) to (%.8g %.8g %.8g)%s%s\n", what, p.X() * 1e3, p.Y() * 1e3, p.Z() * 1e3, q.X() * 1e3, q.Y() * 1e3, q.Z() * 1e3, stitch.dropped.Contains(e) ? " dropped" : "", stitch.inPlace.Contains(e) ? " in place" : ""); };
        for (const TopoDS_Edge& e : own) line("new", e);
        std::vector<std::vector<TopoDS_Edge>> rings;
        stitch.ringsOf(TopoDS::Face(F.Oriented(TopAbs_FORWARD)), rings);
        for (const auto& r : rings) for (const TopoDS_Edge& e : r) line("ring", e);
        return 0;
    }
    gp_Pnt2d pointIn(const TopoDS_Edge& e, bool atStart) { // an end of an edge in the face's parameters, along its own direction
        double f, l;
        const Handle(Geom2d_Curve) pc = BRep_Tool::CurveOnSurface(e, F0, f, l);
        return pc.IsNull() ? stitch.nowhere : pc->Value(atStart != (e.Orientation() == TopAbs_REVERSED) ? f : l);
    }
    // Which way a new contact runs round what stays: as its chain's edge runs round the wall on that side. 1: its own way,
    // -1: the other, 0: not a contact.
    int runsRound(const TopoDS_Edge& e) {
        for (const auto& [c, link, side] : stitch.contactOf) {
            if (!c.IsSame(e)) continue;
            const TopoDS_Face W = side == 0 ? link->Fa : link->Fb;
            TopAbs_Orientation in = TopAbs_EXTERNAL;
            for (TopExp_Explorer x(W.Oriented(TopAbs_FORWARD), TopAbs_EDGE); x.More(); x.Next()) if (x.Current().IsSame(link->edge)) in = x.Current().Orientation();
            const TopoDS_Face G = stitch.faceInSolid(F), H = stitch.faceInSolid(W);
            if (in == TopAbs_EXTERNAL || G.IsNull() || H.IsNull()) return 0;
            return (((in == TopAbs_FORWARD) != link->rev) == (G.Orientation() == H.Orientation())) == (e.Orientation() == TopAbs_FORWARD) ? 1 : -1;
        }
        return 0;
    }
    struct End { int ring, at, path; bool start; };
    struct Arc { int ring, from, to; int keep = -1; bool taken = false; }; // from one path end to the next along a wire
    bool lost(const TopoDS_Edge& e) { return stitch.goesFrom(e, F) || (!more.IsNull() && stitch.goesFrom(e, more)); }
    // What a contact leaves between itself and an open border, where the two are one line as far as they're known: no face.
    bool noWidth(const std::vector<TopoDS_Edge>& w) {
        if (w.size() != 2 || stitch.isContact.Contains(w[0]) == stitch.isContact.Contains(w[1])) return false;
        const TopoDS_Edge& c = w[stitch.isContact.Contains(w[1])];
        const TopoDS_Edge& o = w[stitch.isContact.Contains(w[0])];
        if (!stitch.across(o, F).IsNull()) return false;
        double known = BRep_Tool::Tolerance(o), f, l, g0, g1; // the border's accuracy, and that of the edge the contact is measured from
        for (const auto& [e, link, side] : stitch.contactOf) if (e.IsSame(c)) { known += hbReach(link->edge); break; }
        const Handle(Geom_Curve) on = BRep_Tool::Curve(c, f, l), border = BRep_Tool::Curve(o, g0, g1);
        for (int i = 1; i < 16; ++i) {
            GeomAPI_ProjectPointOnCurve at(on->Value(f + (l - f) * i / 16), border, g0, g1);
            if (at.NbPoints() == 0 || at.LowerDistance() > known) return false;
        }
        gone.push_back(o);
        return true;
    }
    BlendStitch& stitch;
    const TopoDS_Face F, F0;
    TopoDS_Face more; // the piece across a groove that is one face with it again
    std::vector<std::vector<TopoDS_Edge>> rings;        // its wires as they were
    std::vector<TopoDS_Edge> own;                       // the blends' edges on it
    std::vector<std::vector<TopoDS_Edge>> paths, loops; // and those end to end: from wire to wire, or round
    std::vector<bool> oneWay;                           // a path known to run round what stays, from its start to its end
    std::vector<End> ends;
    std::vector<Arc> arcs;
    std::vector<bool> asIs;                             // the wires nothing changes
    std::vector<std::vector<TopoDS_Edge>> wires;        // the new ones; the first `cutLoops` follow paths
    size_t cutLoops = 0;
    std::vector<TopoDS_Edge> gone;

    int findPaths() {
        if (!stitch.ringsOf(F0, rings)) return failed(1);
        if (std::vector<std::vector<TopoDS_Edge>> its; !more.IsNull()) { if (!stitch.ringsOf(TopoDS::Face(more.Oriented(TopAbs_FORWARD)), its)) return failed(1); rings.insert(rings.end(), its.begin(), its.end()); }
        TopTools_MapOfShape onRing;
        for (const auto& ring : rings) for (const TopoDS_Edge& e : ring) onRing.Add(TopExp::FirstVertex(e, true));
        for (const auto& [e, on] : stitch.newEdges) { if (stitch.inPlace.Contains(e)) continue; for (const TopoDS_Face& G : on) if (G.IsSame(F) || G.IsSame(more)) { own.push_back(TopoDS::Edge(e.Oriented(TopAbs_FORWARD))); break; } }
        std::vector<bool> used(own.size(), false);
        for (int pass = 0; pass < 2; ++pass) for (size_t i = 0; i < own.size(); ++i) { // the paths first, from an end on the boundary
            if (used[i]) continue;
            TopoDS_Edge e = own[i];
            if (pass == 0) {
                if (!onRing.Contains(TopExp::FirstVertex(e, true))) { if (!onRing.Contains(TopExp::LastVertex(e, true))) continue; e.Reverse(); }
            }
            std::vector<TopoDS_Edge> line{e};
            used[i] = true;
            const TopoDS_Vertex begun = TopExp::FirstVertex(e, true);
            for (;;) {
                const TopoDS_Vertex at = TopExp::LastVertex(line.back(), true);
                if (pass == 0 ? onRing.Contains(at) : at.IsSame(begun)) break;
                bool found = false;
                for (size_t j = 0; j < own.size() && !found; ++j) {
                    if (used[j]) continue;
                    const bool on = TopExp::FirstVertex(own[j], true).IsSame(at);
                    if (!on && !TopExp::LastVertex(own[j], true).IsSame(at)) continue;
                    used[j] = found = true;
                    line.push_back(TopoDS::Edge(on ? own[j] : own[j].Reversed()));
                }
                if (!found) return failed(2);
            }
            (pass == 0 ? paths : loops).push_back(line);
        }
        oneWay.assign(paths.size(), false);
        for (size_t p = 0; p < paths.size(); ++p) {
            int way = 0;
            for (const TopoDS_Edge& e : paths[p]) if (way == 0) way = runsRound(e);
            if (way < 0) { std::reverse(paths[p].begin(), paths[p].end()); for (TopoDS_Edge& e : paths[p]) e.Reverse(); }
            oneWay[p] = way != 0;
        }
        return 1;
    }
    // Where each path starts and ends on the wires.
    int findEnds() {
        for (size_t p = 0; p < paths.size(); ++p) for (int end = 0; end < 2; ++end) {
            const TopoDS_Vertex v = end ? TopExp::LastVertex(paths[p].back(), true) : TopExp::FirstVertex(paths[p].front(), true);
            const gp_Pnt2d uv = end ? pointIn(paths[p].back(), false) : pointIn(paths[p].front(), true);
            End best{-1, -1, (int)p, end == 0};
            double near2 = 1e300;
            for (size_t r = 0; r < rings.size(); ++r) for (size_t i = 0; i < rings[r].size(); ++i) {
                if (!TopExp::FirstVertex(rings[r][i], true).IsSame(v)) continue;
                const gp_Pnt2d q = pointIn(rings[r][i], true);
                const double d = q.X() > 1e299 || uv.X() > 1e299 ? 1e299 : q.Distance(uv);
                if (d < near2) { near2 = d; best.ring = (int)r; best.at = (int)i; }
            }
            if (best.ring < 0) return failed(3);
            ends.push_back(best);
        }
        return 1;
    }
    // The wires in arcs from one path end to the next, and which of them stay.
    int chooseSides() {
        asIs.assign(rings.size(), true);
        for (size_t r = 0; r < rings.size(); ++r) {
            std::vector<int> at;
            for (const End& e : ends) if (e.ring == (int)r) at.push_back(e.at);
            std::sort(at.begin(), at.end());
            std::vector<int> stops = at;
            stops.erase(std::unique(stops.begin(), stops.end()), stops.end());
            if (stops.empty()) continue;
            asIs[r] = false;
            const size_t first = arcs.size(), m = stops.size();
            for (size_t i = 0; i < m; ++i) arcs.push_back({(int)r, stops[i], stops[(i + 1) % m]});
            auto edgesOf = [&](const Arc& a) { std::vector<TopoDS_Edge> es; const int size = (int)rings[r].size(); int i = a.from; do { es.push_back(rings[r][i]); i = (i + 1) % size; } while (i != a.to); return es; };
            for (size_t i = 0; i < m; ++i) for (const TopoDS_Edge& e : edgesOf(arcs[first + i])) if (lost(e)) arcs[first + i].keep = 0;
            std::vector<size_t> perhaps; // beside a point where one path ends and the next goes on: both sides stay or neither does
            for (size_t i = 0; i < m; ++i) for (const End& e : ends) { // what stays goes on along the wire from where such a path ends, and comes to where one starts
                Arc& a = arcs[first + i];
                if (!oneWay[e.path] || e.ring != (int)r) continue;
                bool on = false; // another path goes on from there: the wire may be blended away on that side
                for (const End& o : ends) on |= oneWay[o.path] && o.ring == e.ring && o.at == e.at && o.start != e.start;
                if (e.start ? a.to != e.at : a.from != e.at) continue;
                if (a.keep != 0 && on) perhaps.push_back(first + i);
                else if (a.keep != 0) a.keep = 1;
                else if (!on) return failed(12);
            }
            bool known = false;
            for (size_t i = 0; i < m; ++i) known |= arcs[first + i].keep >= 0;
            if (!known) for (size_t i : perhaps) { arcs[i].keep = 1; known = true; } // nothing else to tell by
            if (!known) return 2;
            for (size_t round = 0; round < 2 * m; ++round) {
                const size_t i = round % m;
                Arc &a = arcs[first + i], &b = arcs[first + (i + 1) % m];
                if (a.keep < 0) continue;
                const bool turns = std::count(at.begin(), at.end(), a.to) % 2 == 1;
                const int want = turns ? 1 - a.keep : a.keep;
                if (b.keep < 0) b.keep = want;
                else if (b.keep != want) return failed(4);
            }
            for (size_t i = 0; i < m; ++i) {
                if (arcs[first + i].keep < 0) return failed(5);
                if (!arcs[first + i].keep) for (const TopoDS_Edge& e : edgesOf(arcs[first + i])) gone.push_back(e);
            }
        }
        return 1;
    }
    int followWires() {
        std::vector<bool> followed(paths.size(), false);
        for (Arc& a0 : arcs) {
            if (!a0.keep || a0.taken) continue;
            std::vector<TopoDS_Edge> wire;
            Arc* a = &a0;
            for (size_t guard = 0; guard <= arcs.size(); ++guard) {
                a->taken = true;
                const int size = (int)rings[a->ring].size();
                int i = a->from;
                do { wire.push_back(rings[a->ring][i]); i = (i + 1) % size; } while (i != a->to);
                int ring = a->ring, at = a->to;
                a = nullptr;
                while (!a) {
                    const End* leave = nullptr;
                    for (const End& e : ends) if ((!leave || (oneWay[e.path] && !oneWay[leave->path])) && e.ring == ring && e.at == at && !followed[e.path] && (e.start || !oneWay[e.path])) leave = &e; // where two go on, the one known to run round what stays
                    if (!leave) return failed(6);
                    followed[leave->path] = true;
                    std::vector<TopoDS_Edge> line = paths[leave->path];
                    if (!leave->start) { std::reverse(line.begin(), line.end()); for (TopoDS_Edge& e : line) e.Reverse(); }
                    wire.insert(wire.end(), line.begin(), line.end());
                    for (const End& e : ends) if (e.path == leave->path && e.start != leave->start) { ring = e.ring; at = e.at; break; }
                    for (Arc& b : arcs) if (b.keep && b.ring == ring && b.from == at) a = &b;
                }
                if (a == &a0) break;
                if (a->taken) return failed(7);
            }
            wires.push_back(wire);
        }
        // A wire nothing is left of (every edge blended, end to end): the paths alone, each from where the last one ended.
        for (size_t p = 0; p < paths.size(); ++p) {
            if (followed[p] || !oneWay[p]) continue;
            std::vector<TopoDS_Edge> wire;
            for (size_t q = p; !followed[q];) {
                followed[q] = true;
                wire.insert(wire.end(), paths[q].begin(), paths[q].end());
                const TopoDS_Vertex at = TopExp::LastVertex(paths[q].back(), true);
                for (size_t o = 0; o < paths.size(); ++o) if (oneWay[o] && (!followed[o] || o == p) && TopExp::FirstVertex(paths[o].front(), true).IsSame(at)) { q = o; break; }
            }
            if (!TopExp::LastVertex(wire.back(), true).IsSame(TopExp::FirstVertex(wire.front(), true))) return failed(8);
            wires.push_back(wire);
        }
        for (size_t p = 0; p < paths.size(); ++p) if (!followed[p]) return failed(8);
        return 1;
    }
    int placeLoops() {
        cutLoops = wires.size();
        for (std::vector<TopoDS_Edge>& loop : loops) { // inside the face: it stands for the wire its blends' edges make up
            int of = -1;
            bool turn = false;
            for (const TopoDS_Edge& e : loop) for (const auto& [c, link, side] : stitch.contactOf) {
                if (of >= 0 || !c.IsSame(e)) continue;
                for (size_t r = 0; r < rings.size(); ++r) for (const TopoDS_Edge& o : rings[r]) if (o.IsSame(link->edge)) { of = (int)r; turn = runsRound(e) < 0; }
                if (of >= 0 || link->past[side].IsNull()) continue;
                // On the face beyond a wall it takes whole, it stands for that wall's far border, and runs as that does.
                double least = 1e300;
                gp_Pnt p; gp_Vec d;
                double f, l;
                BRep_Tool::Curve(e, f, l)->D1((f + l) / 2, p, d);
                if (e.Orientation() == TopAbs_REVERSED) d.Reverse();
                for (size_t r = 0; r < rings.size(); ++r) for (const TopoDS_Edge& o : rings[r]) {
                    const TopoDS_Face W = stitch.across(o, F);
                    if (W.IsNull() || !sameSurface(W, link->on[side])) continue;
                    double g0, g1;
                    const Handle(Geom_Curve) border = BRep_Tool::Curve(o, g0, g1);
                    GeomAPI_ProjectPointOnCurve at(p, border, g0, g1);
                    if (at.NbPoints() == 0 || at.LowerDistance() >= least) continue;
                    least = at.LowerDistance();
                    gp_Pnt q; gp_Vec along;
                    border->D1(at.LowerDistanceParameter(), q, along);
                    of = (int)r;
                    turn = (along.Dot(d) < 0) != (o.Orientation() == TopAbs_REVERSED);
                }
            }
            if (of < 0 || !asIs[of]) return failed(9);
            asIs[of] = false;
            gone.insert(gone.end(), rings[of].begin(), rings[of].end());
            if (turn) { std::reverse(loop.begin(), loop.end()); for (TopoDS_Edge& e : loop) e.Reverse(); }
            wires.push_back(loop);
        }
        for (size_t r = 0; r < rings.size(); ++r) if (asIs[r]) {
            const size_t go = std::count_if(rings[r].begin(), rings[r].end(), [&](const TopoDS_Edge& e) { return lost(e); });
            if (go == 0) wires.push_back(rings[r]);
            else if (go < rings[r].size()) return failed(10);
            else gone.insert(gone.end(), rings[r].begin(), rings[r].end()); // the blended edges themselves, whose contacts end on other wires
        }
        if (cutLoops > 1 && wires.size() > cutLoops) return failed(11); // cut in two, with holes to share out
        return 1;
    }
    int makeFaces(std::vector<TopoDS_Face>& out) {
        const size_t made = std::max<size_t>(cutLoops, 1);
        for (size_t i = 0; i < made; ++i) {
            if (i < cutLoops && noWidth(wires[i])) continue;
            TopoDS_Face nf = TopoDS::Face(F0.EmptyCopied());
            stitch.B.NaturalRestriction(nf, false);
            for (size_t w = made > 1 ? i : 0; w < (made > 1 ? i + 1 : wires.size()); ++w) {
                TopoDS_Wire wire;
                stitch.B.MakeWire(wire);
                for (const TopoDS_Edge& e : wires[w]) stitch.B.Add(wire, e);
                wire.Closed(true);
                stitch.B.Add(nf, wire);
            }
            nf.Orientation(F.Orientation());
            out.push_back(nf);
        }
        for (const TopoDS_Edge& e : gone) if (!stitch.isContact.Contains(e)) stitch.dropped.Add(e);
        return 1;
    }
};

bool BlendStitch::isKnown(const TopoDS_Shape& G) {
    for (const auto& [o, nf] : rebuilt) if (o.IsSame(G)) return true;
    for (const TopoDS_Face& r : removed) if (r.IsSame(G)) return true;
    return false;
}

std::string BlendStitch::nameOf(const TopoDS_Face& F) { for (const FaceRec& r : faces) if (r.face.IsSame(F)) return r.root; return std::string("a face"); }

// Faces: each touched face's path round a blend gives way to the new edges.
std::string BlendStitch::recutFaces() {
    std::string waits, refused; // one that can't be cut yet may be once another has dropped the edges they share
    for (bool progress = true; progress;) {
        progress = false;
        waits.clear();
        refused.clear();
        for (int i = 1; i <= solidFaces.Extent(); ++i) {
            const TopoDS_Face F = TopoDS::Face(solidFaces(i));
            if (isKnown(F) || std::any_of(bridged.begin(), bridged.end(), [&](const auto& b) { return b.second.IsSame(F); })) continue;
            bool cut = false, lost = false;
            for (const auto& [e, on] : newEdges) if (!inPlace.Contains(e)) for (const TopoDS_Face& G : on) cut |= G.IsSame(F);
            if (cut) {
                std::vector<TopoDS_Face> made;
                const int r = Recut(*this, F).run(made);
                if (r == 0) { refused = nameOf(F); continue; }
                if (r == 2) { waits = nameOf(F); continue; }
                for (const TopoDS_Face& nf : made) rebuilt.push_back({F, nf});
                for (const auto& [a, b] : bridged) if (a.IsSame(F)) removed.push_back(b);
                if (made.empty()) removed.push_back(F); // the blend takes it up to its open border
                progress = true;
                continue;
            }
            // Wholly under a blend: it lost an edge, and no new one crosses it.
            std::vector<TopoDS_Edge> mine;
            for (TopExp_Explorer x(F, TopAbs_EDGE); x.More(); x.Next()) if (!substitute(TopoDS::Edge(x.Current()), mine)) mine.push_back(TopoDS::Edge(x.Current()));
            for (const TopoDS_Edge& e : mine) lost |= dropped.Contains(e) && goesFrom(e, F);
            for (const TopoDS_Face& t : taken) lost |= t.IsSame(F);
            if (!lost) continue;
            for (const TopoDS_Edge& e : mine) if (!isContact.Contains(e)) dropped.Add(e);
            removed.push_back(F);
            progress = true;
        }
    }
    if (!refused.empty()) return "a face couldn't be cut round the blends: " + refused;
    if (!waits.empty()) return "the side to take away wasn't found on " + waits;
    for (const HbLink* l : allLinks) if (!isKnown(l->Fa) || !isKnown(l->Fb)) return "a wall wasn't rebuilt";
    if (!sheet && removed.size() + 1 > (size_t)solidFaces.Extent()) return "nothing is left of the body";
    // Faces holding an edge that was split or replaced, not rebuilt yet: the new pieces only.
    for (const auto& [old, ps] : replaced)
        for (const TopoDS_Face& G : facesOf(old)) {
            if (isKnown(G)) continue;
            std::vector<TopoDS_Face> made;
            if (Recut(*this, faceInSolid(G)).run(made) != 1 || made.size() != 1) return "a neighbouring face couldn't take the split edge";
            rebuilt.push_back({faceInSolid(G), made[0]});
        }
    return {};
}

bool BlendStitch::facing(TopoDS_Face& face, const TopoDS_Edge& shared, const TopoDS_Face& other) { // the edge between them runs one way in each
    TopAbs_Orientation there = TopAbs_EXTERNAL, here = TopAbs_EXTERNAL;
    for (TopExp_Explorer x(other, TopAbs_EDGE); x.More(); x.Next()) if (x.Current().IsSame(shared)) there = x.Current().Orientation();
    for (TopExp_Explorer x(face, TopAbs_EDGE); x.More(); x.Next()) if (x.Current().IsSame(shared)) here = x.Current().Orientation();
    if (there == TopAbs_EXTERNAL || here == TopAbs_EXTERNAL) return false;
    if (there == here) face.Reverse();
    return true;
}

// The blend faces: the start from a to b, the b contact, the end back from b to a, the a contact back. Counterclockwise
// in its parameter plane when b's u is above a's; turned to face out as the face under its contact does.
std::string BlendStitch::blendFaces() {
    for (Strip& st : strips) {
        if (st.empty) continue;
        const int n = (int)st.patch.size();
        const bool closed = st.chain->closed;
        for (int k = 0; k < n; ++k) {
            Patch& P = st.patch[k];
            if (st.cutOff(k)) continue;
            TopoDS_Wire fw;
            B.MakeWire(fw);
            // The edges across one end, from side `s` to the other, each from where the last one ended.
            auto acrossEnd = [&](std::vector<TopoDS_Edge> es, int s, const TopoDS_Vertex& start, const TopoDS_Vertex& stop) {
                TopoDS_Vertex at = start;
                while (!es.empty()) {
                    size_t i = 0;
                    TopoDS_Vertex vf, vl;
                    for (; i < es.size(); ++i) { TopExp::Vertices(TopoDS::Edge(es[i].Oriented(TopAbs_FORWARD)), vf, vl); if (vf.IsSame(at) || vl.IsSame(at)) break; }
                    if (i == es.size()) return false;
                    const bool on = BRep_Tool::Degenerated(es[i]) ? (s == 0) == (P.ua < P.ub) : vf.IsSame(at) == Standard_True;
                    B.Add(fw, es[i].Oriented(on ? TopAbs_FORWARD : TopAbs_REVERSED));
                    at = on ? vl : vf;
                    es.erase(es.begin() + i);
                }
                return at.IsSame(stop) == Standard_True;
            };
            std::vector<const Run*> mine[2];
            std::vector<TopoDS_Edge> lines[2];
            for (int s = 0; s < 2; ++s) for (size_t i = 0; i < st.side[s].runs.size(); ++i) if (st.side[s].runs[i].k == k) { mine[s].push_back(&st.side[s].runs[i]); lines[s].push_back(st.contacts[s][i]); }
            if (mine[0].empty() || mine[1].empty()) return "a blend has no contact";
            std::vector<TopoDS_Edge> first = k > 0 ? std::vector<TopoDS_Edge>{st.arcs[k - 1]} : closed ? std::vector<TopoDS_Edge>{st.arcs.back()} : st.cap[0];
            std::vector<TopoDS_Edge> last = k < n - 1 || closed ? std::vector<TopoDS_Edge>{st.arcs[k]} : st.cap[1];
            if (st.overAt(k - 1) >= 0) first.push_back(st.ridgeLine[(k + n - 1) % n]);
            if (st.overAt(k + 1) >= 0) last.push_back(st.ridgeLine[(k + 1) % n]);
            if (const Strip::Fold* x = st.foldAt(k)) { first.push_back(x->creaseLine[0]); last.push_back(x->creaseLine[1]); }
            if (const Strip::Fold* x = st.foldAt(k + 1)) last.insert(last.end(), {x->creaseLine[0], x->atStart ? x->cutLine : TopoDS_Edge()});
            if (const Strip::Fold* x = st.foldAt(k - 1)) first.insert(first.end(), {x->creaseLine[1], x->atStart ? TopoDS_Edge() : x->cutLine});
            for (const Strip::Cut& c : st.cuts) if (c.k == k) (c.e ? last : first).push_back(c.edge);
            for (auto* es : {&first, &last}) es->erase(std::remove_if(es->begin(), es->end(), [](const TopoDS_Edge& e) { return e.IsNull(); }), es->end());
            bool ok = acrossEnd(first, 0, mine[0].front()->from, mine[1].front()->from);
            for (const TopoDS_Edge& e : lines[1]) if (!e.IsNull()) B.Add(fw, e);
            ok = ok && acrossEnd(last, 1, mine[1].back()->to, mine[0].back()->to);
            for (size_t i = lines[0].size(); i-- > 0;) if (!lines[0][i].IsNull()) B.Add(fw, lines[0][i].Reversed());
            if (const int g = st.chain->gap; g >= 0) ok = ok && acrossEnd(st.cap[1], g, (g ? st.side[g].h1 : st.side[g].h0).at, (g ? st.side[g].h0 : st.side[g].h1).at);
            if (!ok) return "a blend's border doesn't close";
            fw.Closed(true);
            if ((P.ub < P.ua) != P.S.swap) fw.Reverse();
            B.Add(P.face, fw);
            ok = false;
            for (int s = 0; s < 2; ++s) for (size_t i = 0; i < mine[s].size(); ++i) for (const auto& [o, nf] : rebuilt) if (!ok && !lines[s][i].IsNull() && !mine[s][i]->on.IsNull() && o.IsSame(mine[s][i]->on)) ok = facing(P.face, lines[s][i], nf);
            if (!ok) { // no wall left beside it: a ridge's blend faces the edge that was there, a hollow's away from it
                const HbLink& L = st.chain->links[k];
                double f, l;
                const Handle(Geom_Curve) c = BRep_Tool::Curve(L.edge, f, l);
                gp_Pnt p; gp_Vec du, dv;
                if (sheet) { // there's no inside: as the wall that was under its contact
                    P.S.D1(P.ua, (P.lo + P.hi) / 2, p, du, dv);
                    if ((P.S.swap ? dv.Crossed(du) : du.Crossed(dv)).Dot(faceNormalAt(L.Fa, p)) < 0) P.face.Reverse();
                    continue;
                }
                P.S.D1((P.ua + P.ub) / 2, (P.lo + P.hi) / 2, p, du, dv);
                GeomAPI_ProjectPointOnCurve pr(p, c, f, l);
                const gp_Vec n = P.S.swap ? dv.Crossed(du) : du.Crossed(dv);
                if (pr.NbPoints() == 0) return "a blend face has no side to face";
                if ((gp_Vec(p, pr.NearestPoint()).Dot(n) > 0) != st.ridge) P.face.Reverse();
            }
        }
    }
    for (size_t i = 0; i < corners.size(); ++i) if (!balls[i].face.IsNull() && !corners[i].ridge) balls[i].face.Reverse(); // the ball bulges out at a ridge, in at a hollow
    return {};
}

// Tolerances of what's new: each edge as brink as its curves part, each vertex as brink as the curves ending there.
// (Measured here: BRepLib::SameParameter skips an edge already marked so, as a new one is.)
std::string BlendStitch::setTolerances() {
    std::vector<std::pair<TopoDS_Edge, TopoDS_Face>> sides;
    for (const auto& [e, on] : newEdges) for (const TopoDS_Face& F : on) sides.push_back({e, F});
    std::vector<double> gaps(sides.size());
    if (!sideBySide(sides.size(), [&](size_t i) { gaps[i] = hbGap(sides[i].first, sides[i].second); })) return "a new edge couldn't be measured";
    size_t side = 0;
    for (const auto& [e, on] : newEdges) {
        double f, l, worst = kHbSame;
        const Handle(Geom_Curve) c = BRep_Tool::Curve(e, f, l);
        for (size_t i = 0; i < on.size(); ++i) {
            const double gap = gaps[side++];
            if (gap < 0) return "a new edge has no curve on its face";
            worst = std::max(worst, gap * (1 + 1e-6)); // room for the rounding when it's measured again
        }
        if (worst > kHbLoose) { // no such border: right ones are within some microns, as the part's own curves are
            if (debug) { const gp_Pnt p = c->Value((f + l) / 2); std::printf("    a new edge at (%g %g %g) is %g off its faces\n", p.X() * 1e3, p.Y() * 1e3, p.Z() * 1e3, worst); }
            return "a new edge doesn't lie on its faces";
        }
        B.UpdateEdge(e, worst);
    }
    for (const auto& [e, on] : newEdges) {
        double f, l;
        const Handle(Geom_Curve) c = BRep_Tool::Curve(e, f, l);
        TopoDS_Vertex vf, vl;
        TopExp::Vertices(TopoDS::Edge(e.Oriented(TopAbs_FORWARD)), vf, vl);
        for (const auto& [v, w] : {std::pair<TopoDS_Vertex, double>{vf, f}, {vl, l}}) {
            const gp_Pnt p = BRep_Tool::Pnt(v);
            double need = std::max(BRep_Tool::Tolerance(e), p.Distance(c->Value(w)));
            for (const TopoDS_Face& F : on) {
                double pf, pl;
                const Handle(Geom2d_Curve) pc = BRep_Tool::CurveOnSurface(e, F, pf, pl);
                if (pc.IsNull()) continue;
                const gp_Pnt2d uv = pc->Value(w);
                need = std::max(need, p.Distance(BRep_Tool::Surface(F)->Value(uv.X(), uv.Y())));
            }
            if (need > BRep_Tool::Tolerance(v)) B.UpdateVertex(v, need * (1 + 1e-6)); // room for the rounding when it's measured again
        }
    }
    return {};
}

// The solid again: its faces, the rebuilt ones in place of theirs, the blend faces beside them.
std::string BlendStitch::closeBody() {
    if (!sheet) { TopoDS_Solid s; B.MakeSolid(s); body = s; }
    for (TopExp_Explorer sh(solid, TopAbs_SHELL); sh.More(); sh.Next()) {
        TopoDS_Shell ns;
        B.MakeShell(ns);
        TopTools_IndexedMapOfShape its;
        TopExp::MapShapes(sh.Current(), TopAbs_FACE, its);
        for (TopExp_Explorer x(sh.Current(), TopAbs_FACE); x.More(); x.Next()) {
            const TopoDS_Face F = TopoDS::Face(x.Current());
            bool skip = false;
            for (const TopoDS_Face& r : removed) skip |= r.IsSame(F);
            if (skip) continue;
            bool put = false;
            for (const auto& [o, nf] : rebuilt) if (o.IsSame(F)) { B.Add(ns, nf); put = true; }
            if (!put) B.Add(ns, F);
        }
        for (const Strip& st : strips) if (!st.empty && its.Contains(st.chain->links[0].Fa)) for (size_t k = 0; k < st.patch.size(); ++k) if (!st.cutOff((int)k)) B.Add(ns, st.patch[k].face);
        for (size_t i = 0; i < corners.size(); ++i) if (!balls[i].face.IsNull() && its.Contains(chains[corners[i].ends[0].first].links[0].Fa)) B.Add(ns, balls[i].face);
        ns.Closed(!sheet || BRep_Tool::IsClosed(ns));
        if (sheet) body = ns;
        else B.Add(body, ns);
    }
    // Where a face grew past a corner, the edge that ended there and the new one are one edge: left as two, the short piece
    // can't be blended on its own (the next rim of a pocket, in a feature after this one).
    if (!passed.IsEmpty()) {
        ShapeUpgrade_UnifySameDomain one(body, true, false, false);
        TopTools_IndexedMapOfShape all;
        TopExp::MapShapes(body, TopAbs_VERTEX, all);
        TopTools_MapOfShape stay;
        for (int i = 1; i <= all.Extent(); ++i) if (!passed.Contains(all(i))) stay.Add(all(i));
        one.KeepShapes(stay);
        one.SetSafeInputMode(true);
        one.Build();
        joinedUp = one.History();
        body = one.Shape();
    }
    return {};
}

TopoDS_Shape BlendStitch::joinedNow(const TopoDS_Shape& x) { // as it is since then
    if (joinedUp.IsNull() || joinedUp->Modified(x).IsEmpty()) return x;
    return joinedUp->Modified(x).First().Oriented(x.Orientation());
}

// Whether a body is valid, and right side out: why not, or empty.
static std::string hbCheckBody(const TopoDS_Shape& body) {
    const bool debug = std::getenv("ANVIL_BLENDDEBUG");
    BRepCheck_Analyzer chk(body, true, true); // on every core: each piece is checked on its own
    if (!chk.IsValid()) {
        if (debug) { // which pieces, and what's wrong with them
            TopTools_IndexedMapOfShape all;
            TopExp::MapShapes(body, all);
            for (int i = 1; i <= all.Extent(); ++i) {
                const TopoDS_Shape& s = all(i);
                const Handle(BRepCheck_Result)& any = chk.Result(s);
                bool inContext = false;
                for (any->InitContextIterator(); any->MoreShapeInContext(); any->NextShapeInContext())
                    for (BRepCheck_ListOfStatus::Iterator it(any->StatusOnShape()); it.More(); it.Next()) inContext |= it.Value() != BRepCheck_NoError;
                if (chk.IsValid(s) && !inContext) continue;
                Bnd_Box bb; BRepBndLib::Add(s, bb);
                double x0, y0, z0, x1, y1, z1; bb.Get(x0, y0, z0, x1, y1, z1);
                std::printf("    invalid %s (%.4f %.4f %.4f)-(%.4f %.4f %.4f):", TopAbs::ShapeTypeToString(s.ShapeType()), x0 * 1e3, y0 * 1e3, z0 * 1e3, x1 * 1e3, y1 * 1e3, z1 * 1e3);
                for (BRepCheck_ListOfStatus::Iterator it(any->Status()); it.More(); it.Next()) std::printf(" %d", (int)it.Value());
                for (any->InitContextIterator(); any->MoreShapeInContext(); any->NextShapeInContext())
                    for (BRepCheck_ListOfStatus::Iterator it(any->StatusOnShape()); it.More(); it.Next()) if (it.Value() != BRepCheck_NoError) std::printf(" in-%s:%d", TopAbs::ShapeTypeToString(any->ContextualShape().ShapeType()), (int)it.Value());
                std::printf("\n");
                if (s.ShapeType() == TopAbs_FACE) for (TopExp_Explorer x(s.Oriented(TopAbs_FORWARD), TopAbs_EDGE); x.More(); x.Next()) { // its boundary in the face's parameters
                    const TopoDS_Edge e = TopoDS::Edge(x.Current());
                    double pf, pl;
                    const Handle(Geom2d_Curve) pc = BRep_Tool::CurveOnSurface(e, TopoDS::Face(s), pf, pl);
                    if (pc.IsNull()) { std::printf("      no curve\n"); continue; }
                    std::printf("      %s tol %.3g:", e.Orientation() == TopAbs_REVERSED ? "back" : "on", BRep_Tool::Tolerance(e));
                    for (int k = 0; k <= 6; ++k) { const gp_Pnt2d q = pc->Value(pf + (pl - pf) * k / 6); std::printf(" (%.10g %.10g)", q.X(), q.Y()); }
                    std::printf("\n");
                }
            }
        }
        bool whole = body.ShapeType() == TopAbs_SHELL; // each face is right: only how they hang together isn't
        for (TopExp_Explorer x(body, TopAbs_FACE); x.More() && whole; x.Next()) whole = chk.IsValid(x.Current());
        if (whole) for (BRepCheck_ListOfStatus::Iterator it(chk.Result(body)->Status()); it.More(); it.Next()) if (it.Value() == BRepCheck_NotConnected) return "the surface would come apart";
        return "the rebuilt solid isn't valid";
    }
    double volume = 0;
    if (body.ShapeType() == TopAbs_SOLID && !(volumeOf(body, volume) && volume > 0)) return "the rebuilt solid is inside body";
    return {};
}
// The same for each body of a shape that isn't one of those it had before: once, when all of a feature's blends are in.
static std::string hbCheckNew(const TopoDS_Shape& before, const TopoDS_Shape& now) {
    TopTools_IndexedMapOfShape had;
    TopExp::MapShapes(before, had);
    for (const TopAbs_ShapeEnum kind : {TopAbs_SOLID, TopAbs_SHELL})
        for (TopExp_Explorer x(now, kind, kind == TopAbs_SHELL ? TopAbs_SOLID : TopAbs_SHAPE); x.More(); x.Next())
            if (!had.Contains(x.Current())) if (const std::string why = hbCheckBody(x.Current()); !why.empty()) return why;
    return {};
}

// The body in the shape it came from, its faces with their names, and what became of the edges.
std::string BlendStitch::handBack() {
    BRepTools_ReShape swap;
    swap.Replace(solid, body);
    shape = swap.Apply(shape);
    std::vector<FaceRec> kept;
    for (FaceRec r : faces) {
        bool gone = false;
        for (const TopoDS_Face& x : removed) gone |= x.IsSame(r.face);
        if (gone) continue;
        int pieces = 0;
        const FaceRec old = r;
        for (const auto& [o, nf] : rebuilt) if (o.IsSame(old.face)) {
            std::string id = old.id; // a split face's pieces keep its root, so what refers to it finds them all; each id is its own
            auto taken = [&](const std::vector<FaceRec>& in) { for (const FaceRec& x : in) if (x.id == id) return true; return false; };
            for (int k = 1; pieces && (taken(faces) || taken(kept)); ++k) id = old.root + "/s" + std::to_string(k);
            kept.push_back({TopoDS::Face(joinedNow(nf)), id, old.root, old.feature});
            ++pieces;
        }
        if (!pieces) { kept.push_back(old); kept.back().face = TopoDS::Face(joinedNow(old.face)); }
    }
    for (const Strip& st : strips) if (!st.empty) for (size_t k = 0; k < st.patch.size(); ++k) if (!st.cutOff((int)k)) kept.push_back({TopoDS::Face(joinedNow(st.patch[k].face)), st.chain->links[k].name, st.chain->links[k].name, feature});
    for (size_t i = 0; i < corners.size(); ++i) if (!balls[i].face.IsNull()) kept.push_back({TopoDS::Face(joinedNow(balls[i].face)), corners[i].name, corners[i].name, feature});
    faces = std::move(kept);
    if (renewed) for (const auto& [old, ps] : replaced) {
        std::vector<TopoDS_Edge> still;
        for (const TopoDS_Edge& p : ps) if (!dropped.Contains(p)) still.push_back(TopoDS::Edge(joinedNow(p)));
        renewed->push_back({old, still});
    }
    if (renewed && !joinedUp.IsNull()) {
        TopTools_IndexedMapOfShape were;
        TopExp::MapShapes(solid, TopAbs_EDGE, were);
        for (int i = 1; i <= were.Extent(); ++i) if (!joinedUp->Modified(were(i)).IsEmpty()) renewed->push_back({TopoDS::Edge(were(i)), {TopoDS::Edge(joinedNow(were(i)))}});
    }
    return {};
}

std::string BlendStitch::makeSurfaces() {
    strips.resize(chains.size());
    for (size_t ci = 0; ci < chains.size(); ++ci) if (const std::string why = ChainSurfaces(*this, ci).run(); !why.empty()) return why;
    return {};
}

std::string BlendStitch::meetCorners() {
    unmet.resize(corners.size());
    for (size_t i = 0; i < corners.size(); ++i) if (const std::string why = CornerMeet(*this, i).run(); !why.empty()) return why;
    return {};
}

std::string BlendStitch::coverFaces() {
    gone.assign(strips.size(), 0);
    for (size_t i0 = 0; i0 < strips.size(); ++i0) for (int s0 = 0; s0 < 2; ++s0) if (const std::string why = FaceCover(*this, i0, s0).run(); !why.empty()) return why;
    return {};
}

std::string BlendStitch::run() {
    for (const auto stage : {&BlendStitch::findBody, &BlendStitch::placeBalls, &BlendStitch::makeSurfaces, &BlendStitch::mitreCorners, &BlendStitch::foldCorners, &BlendStitch::meetCorners, &BlendStitch::coverFaces, &BlendStitch::cornersPastRims, &BlendStitch::emptyStrips, &BlendStitch::walkContacts, &BlendStitch::closeEnds, &BlendStitch::emptyContactEnds, &BlendStitch::contactEdges, &BlendStitch::sectionEdges, &BlendStitch::creaseEdges, &BlendStitch::tightCornerEdges, &BlendStitch::openEndEdges, &BlendStitch::endEdges, &BlendStitch::cornerFaces, &BlendStitch::splitEdges, &BlendStitch::handEdgesOver, &BlendStitch::recutFaces, &BlendStitch::blendFaces, &BlendStitch::setTolerances, &BlendStitch::closeBody, &BlendStitch::handBack})
        if (const std::string why = (this->*stage)(); !why.empty()) return why;
    return {};
}

static std::string hbRebuild(TopoDS_Shape& shape, std::vector<FaceRec>& faces, const std::vector<HbChain>& chains, std::vector<HbCorner> corners, const std::string& feature,
                             std::vector<std::pair<TopoDS_Edge, std::vector<TopoDS_Edge>>>* renewed = nullptr, HbStopped* stopped = nullptr) {
    return BlendStitch(shape, faces, chains, std::move(corners), feature, renewed, stopped).run();
}

} // namespace
bool hbLineOf(const TopoDS_Face& G, const TopoDS_Face& H, const gp_Pnt* through, double size, HbLine& line) {
    const double close = 10 * kHbSame;
    const TopoDS_Face F[2] = {G, H};
    Handle(Geom_Surface) S[2];
    for (int k = 0; k < 2; ++k) {
        S[k] = BRep_Tool::Surface(F[k]);
        double u0, u1, v0, v1, a0, a1, b0, b1;
        S[k]->Bounds(u0, u1, v0, v1);
        BRepTools::UVBounds(F[k], a0, a1, b0, b1);
        if (S[k]->IsKind(STANDARD_TYPE(Geom_ElementarySurface)) || !Precision::IsInfinite(v0)) continue;
        S[k] = new Geom_RectangularTrimmedSurface(S[k], b0 - 3 * size, b1 + 3 * size, false); // an extrusion: endless along its way
    }
    GeomAPI_IntSS meet(S[0], S[1], kHbSame);
    double least = 1e300;
    gp_Pnt middle;
    if (through) middle = *through;
    else { Bnd_Box box; BRepBndLib::Add(G, box); double x0, y0, z0, x1, y1, z1; box.Get(x0, y0, z0, x1, y1, z1); middle = gp_Pnt((x0 + x1) / 2, (y0 + y1) / 2, (z0 + z1) / 2); }
    for (int i = 1; meet.IsDone() && i <= meet.NbLines(); ++i) {
        Handle(Geom_Curve) x = meet.Line(i);
        while (!Handle(Geom_TrimmedCurve)::DownCast(x).IsNull() && !x->IsPeriodic() && Precision::IsInfinite(Handle(Geom_TrimmedCurve)::DownCast(x)->BasisCurve()->FirstParameter())) x = Handle(Geom_TrimmedCurve)::DownCast(x)->BasisCurve();
        double a = x->FirstParameter(), b = x->LastParameter(), p = 0;
        if (Precision::IsInfinite(a) || Precision::IsInfinite(b)) {
            GeomAPI_ProjectPointOnCurve near2(middle, x);
            const double w = near2.NbPoints() ? near2.LowerDistanceParameter() : 0;
            a = w - 3 * size; b = w + 3 * size;
        } else if (x->Value(a).Distance(x->Value(b)) <= kHbSame) {
            if (const Handle(Geom_BSplineCurve) s = Handle(Geom_BSplineCurve)::DownCast(x); !s.IsNull() && !s->IsPeriodic()) s->SetPeriodic();
            p = b - a;
        }
        const TopoDS_Edge e = BRepBuilderAPI_MakeEdge(x, a, b).Edge();
        double far2 = 0;
        if (through) { BRepExtrema_DistShapeShape d(e, BRepBuilderAPI_MakeVertex(middle).Vertex()); far2 = d.IsDone() ? d.Value() : 1e300; }
        else for (const TopoDS_Face& g : F) { BRepExtrema_DistShapeShape d(e, g); far2 += d.IsDone() ? d.Value() : 1e300; }
        if (far2 < least - kHbSame) { least = far2; line = {x, a, b, p}; }
    }
    return !line.c.IsNull() && (!through || least <= close);
}
namespace {
// Faces of two separate surface bodies brought to the lines their surfaces share, and the two bodies joined along them, so an
// ordinary blend can take those edges. One is a wall, of one face or several in a row (a flat running into a round, a corner);
// the other is one face, the plate. A face a line crosses is cut there; one that stops short of it, or right on it, is run on
// to it, its side borders going straight on.
// Which part of a face that's cut stays: the one the other face's normal points to, so the ball sits on the side both normals
// point to. A face that lies on one side of the other keeps that side, whatever the normals.
// Where the wall ends inside the plate, the cut goes on as if the wall ran straight on from there, to the plate's border, or
// to where two such ends meet: the shortest way that parts the plate, and the same for a flat wall and a round one.
// Two sheets that stop short of each other or cross, brought to the line their faces A and Z share and made one body: the wall (one or
// more faces along that line) and the plate it stands on are run on to it, or cut back.
class SheetsMeet {
public:
    SheetsMeet(TopoDS_Shape& shape, std::vector<FaceRec>& faces, const TopoDS_Face& A, const TopoDS_Face& Z, double size) : shape(shape), faces(faces), A(A), Z(Z), size(size) {}
    std::string run() {
        for (TopExp_Explorer x(shape, TopAbs_SHELL); x.More(); x.Next()) bodies.push_back(x.Current());
        for (TopExp_Explorer x(shape, TopAbs_FACE, TopAbs_SHELL); x.More(); x.Next()) bodies.push_back(x.Current());
        if (bodyOf(A) < 0 || bodyOf(Z) < 0 || bodyOf(A) == bodyOf(Z)) return "they are on one body";
        TopExp::MapShapesAndAncestors(shape, TopAbs_EDGE, TopAbs_FACE, e2f);
        for (auto stage : {&SheetsMeet::findWall, &SheetsMeet::runPlateOn, &SheetsMeet::findCuts, &SheetsMeet::cutPlate, &SheetsMeet::linesOnWall, &SheetsMeet::cutWall, &SheetsMeet::gather, &SheetsMeet::join}) if (const std::string why = (this->*stage)(); !why.empty()) return why;
        return {};
    }

private:
    int bodyOf(const TopoDS_Face& G) { for (size_t i = 0; i < bodies.size(); ++i) for (TopExp_Explorer x(bodies[i], TopAbs_FACE); x.More(); x.Next()) if (x.Current().IsSame(G)) return (int)i; return -1; }
    int sharedBy(const TopoDS_Shape& e) { return e.IsNull() || !e2f.Contains(e) ? 1 : (int)e2f.FindFromKey(e).Extent(); }

    using Line = HbLine;
    bool lineOf(const TopoDS_Face& G, const TopoDS_Face& H, const gp_Pnt* through, Line& line) { return hbLineOf(G, H, through, size, line); }
    bool sameAt(const Line& m, double p, double q) { return m.c->Value(p).Distance(m.c->Value(q)) <= close; }
    // A point's place on a curve between a and b, if it's on it.
    bool placeOn(const Handle(Geom_Curve)& c, double a, double b, const gp_Pnt& p, double& w) {
        for (double e : {a, b}) if (c->Value(e).Distance(p) <= close) { w = e; return true; }
        GeomAPI_ProjectPointOnCurve pr(p, c, a, b);
        if (pr.NbPoints() == 0 || pr.LowerDistance() > close) return false;
        w = pr.LowerDistanceParameter();
        return true;
    }

    // A face's border as pieces of curves in its parameters, each with where it came from.
    struct Bit { TopoDS_Edge was; Handle(Geom_Curve) c; Handle(Geom2d_Curve) pc; double a = 0, b = 0; bool back = false, whole = true; };
    using Loop = std::vector<Bit>;
    static gp_Pnt2d start(const Bit& b) { return b.pc->Value(b.back ? b.b : b.a); }
    static gp_Pnt2d stop(const Bit& b) { return b.pc->Value(b.back ? b.a : b.b); }
    static Handle(Geom2d_Curve) basis2(Handle(Geom2d_Curve) x) { while (!Handle(Geom2d_TrimmedCurve)::DownCast(x).IsNull()) x = Handle(Geom2d_TrimmedCurve)::DownCast(x)->BasisCurve(); return x; }
    static Handle(Geom_Curve) basis3(Handle(Geom_Curve) x) { while (!Handle(Geom_TrimmedCurve)::DownCast(x).IsNull()) x = Handle(Geom_TrimmedCurve)::DownCast(x)->BasisCurve(); return x; }
    std::vector<Loop> loopsOf(const TopoDS_Face& G) {
        std::vector<Loop> out;
        const TopoDS_Face on = TopoDS::Face(G.Oriented(TopAbs_FORWARD));
        for (TopExp_Explorer w(on, TopAbs_WIRE); w.More(); w.Next()) {
            Loop loop;
            for (TopExp_Explorer x(w.Current(), TopAbs_EDGE); x.More(); x.Next()) {
                Bit b;
                b.was = TopoDS::Edge(x.Current());
                b.pc = BRep_Tool::CurveOnSurface(b.was, on, b.a, b.b); // on a seam: this side's own
                double p, q;
                if (!BRep_Tool::Degenerated(b.was)) b.c = BRep_Tool::Curve(b.was, p, q);
                b.back = b.was.Orientation() == TopAbs_REVERSED;
                loop.push_back(b);
            }
            for (size_t i = 1; i < loop.size(); ++i) { // one after another by their places on the face: two corner points not yet made one would part them
                size_t next = i;
                for (size_t j = i; j < loop.size(); ++j) if (stop(loop[i - 1]).Distance(start(loop[j])) < stop(loop[i - 1]).Distance(start(loop[next]))) next = j;
                std::swap(loop[i], loop[next]);
            }
            out.push_back(loop);
        }
        return out;
    }
    // An outline as points, the area in it (less than nothing round a hole), and whether it holds a point.
    static std::vector<gp_Pnt2d> spots(const Loop& loop) { std::vector<gp_Pnt2d> p; for (const Bit& b : loop) for (int i = 0; i < 32; ++i) { const double t = i / 32.0; p.push_back(b.pc->Value(b.back ? b.b + (b.a - b.b) * t : b.a + (b.b - b.a) * t)); } return p; }
    static double area(const std::vector<gp_Pnt2d>& p) { double a = 0; for (size_t i = 0; i < p.size(); ++i) { const gp_Pnt2d &x = p[i], &y = p[(i + 1) % p.size()]; a += (x.X() - p[0].X()) * (y.Y() - p[0].Y()) - (y.X() - p[0].X()) * (x.Y() - p[0].Y()); } return a / 2; }
    static bool holds(const std::vector<gp_Pnt2d>& p, const gp_Pnt2d& q) { bool in = false; for (size_t i = 0; i < p.size(); ++i) { const gp_Pnt2d &x = p[i], &y = p[(i + 1) % p.size()]; if ((x.Y() > q.Y()) != (y.Y() > q.Y()) && q.X() < x.X() + (y.X() - x.X()) * (q.Y() - x.Y()) / (y.Y() - x.Y())) in = !in; } return in; }

    struct Span { double a, b; bool round = false; gp_Vec2d by; }; // a stretch of a line on a face, and the turn it's on there
    // A line on a face: its curve there, the turns to look at, and the stretches inside, also parted at `more`.
    struct Across { std::vector<Loop> loops; Handle(Geom2d_Curve) pc; std::vector<gp_Vec2d> turns; std::vector<Span> in; };
    bool across(const TopoDS_Face& G, const Line& m, const std::vector<double>& more, Across& s) {
        s.loops = loopsOf(G);
        s.pc = hbOnSurface(m.c, m.f, m.l, BRep_Tool::Surface(G));
        if (s.pc.IsNull()) return false;
        double du, dv;
        hbTurns(BRep_Tool::Surface(G), du, dv);
        for (int i = du > 0 ? -1 : 0; i <= (du > 0 ? 1 : 0); ++i) for (int j = dv > 0 ? -1 : 0; j <= (dv > 0 ? 1 : 0); ++j) s.turns.push_back(gp_Vec2d(i * du, j * dv));
        std::vector<double> t;
        for (const gp_Vec2d& by : s.turns) {
            const Handle(Geom2d_Curve) at = Handle(Geom2d_Curve)::DownCast(s.pc->Translated(by));
            for (const Loop& loop : s.loops) for (const Bit& b : loop) {
                for (const auto& [a, w] : hbCrossings(new Geom2d_TrimmedCurve(at, m.f, m.l), b.pc, b.a, b.b, BRep_Tool::Surface(G))) t.push_back(a);
            }
        }
        for (const Loop& loop : s.loops) for (const Bit& b : loop) if (double w; !b.c.IsNull()) for (double e : {b.a, b.b}) if (placeOn(m.c, m.f, m.l, b.c->Value(e), w)) t.push_back(w);
        for (double x : more) t.push_back(m.turn > 0 ? x - std::floor((x - m.f) / m.turn) * m.turn : std::clamp(x, m.f, m.l));
        if (!(m.turn > 0)) { t.push_back(m.f); t.push_back(m.l); }
        std::sort(t.begin(), t.end());
        std::vector<double> once;
        for (double x : t) if (once.empty() || !sameAt(m, once.back(), x) || x - once.back() > (m.l - m.f) / 2) once.push_back(x);
        if (m.turn > 0 && once.size() > 1 && sameAt(m, once.front(), once.back())) once.pop_back();
        const bool round = m.turn > 0 && once.empty();
        if (round) once = {m.f};
        if (m.turn > 0) once.push_back(once.front() + m.turn);
        for (size_t i = 0; i + 1 < once.size(); ++i) {
            const double mid = (once[i] + once[i + 1]) / 2;
            const gp_Pnt2d uv = s.pc->Value(mid > m.l && m.turn > 0 ? mid - m.turn : mid);
            for (const gp_Vec2d& by : s.turns) if (BRepClass_FaceClassifier(G, uv.Translated(by), 1e-9).State() == TopAbs_IN) { s.in.push_back({once[i], once[i + 1], round, by}); break; }
        }
        return true;
    }
    // How far two stretches of a line overlap, the second a turn on or back if need be: from where to where on the first.
    std::vector<std::pair<double, double>> overlap(const Line& m, double a, double b, double a2, double b2) {
        std::vector<std::pair<double, double>> out;
        for (int i = m.turn > 0 ? -1 : 0; i <= (m.turn > 0 ? 1 : 0); ++i) if (const double x = std::max(a, a2 + i * m.turn), y = std::min(b, b2 + i * m.turn); y > x && m.c->Value(x).Distance(m.c->Value((x + y) / 2)) > kHbSame) out.push_back({x, y});
        return out;
    }
    // One of the borders beside it, run on to the line: with its own curve, or by a straight piece in `more`. reach: where on the line.
    using Alike = std::function<bool(const Bit&, const gp_Pnt&)>; // whether the face beside a border runs on with it
    bool sideOnTo(const TopoDS_Face& G, const Line& m, const Handle(Geom2d_Curve)& on2, int e, Bit& b, const Alike& alike, double& reach, Loop& more, std::string& why) {
        const bool atB = b.back == (e == 1); // which end of its curve it runs on from
        const double end = atB ? b.b : b.a;
        gp_Pnt2d p; gp_Vec2d d;
        b.pc->D1(end, p, d);
        if (d.Magnitude() < 1e-300) return false;
        const Handle(Geom2d_Curve) own = basis2(b.pc);
        const Handle(Geom_Curve) own3 = b.c.IsNull() ? b.c : basis3(b.c);
        const bool alone = sharedBy(b.was) == 1 || BRep_Tool::IsClosed(b.was, G);
        const bool same = (alone || (alike && !b.c.IsNull() && alike(b, b.c->Value(end)))) && !own3.IsNull() && ((own->IsKind(STANDARD_TYPE(Geom2d_Line)) && own3->IsKind(STANDARD_TYPE(Geom_Line))) || (own->IsKind(STANDARD_TYPE(Geom2d_Circle)) && own3->IsKind(STANDARD_TYPE(Geom_Circle))));
        if (!atB) d.Reverse();
        const Handle(Geom2d_Curve) way = same ? own : Handle(Geom2d_Curve)(new Geom2d_Line(p, gp_Dir2d(d)));
        double best = 1e300, to = 0;
        bool cutBack = false;
        auto offer = [&](double t, double w, double on, bool inward) { if (on < best) { best = on; to = w; reach = t; cutBack = inward; } };
        if (double w; !b.c.IsNull() && placeOn(m.c, m.f, m.l, b.c->Value(end), w)) { // there already (its curve may only touch the line there)
            if (m.turn > 0) for (double o : {m.f, m.l}) if (sameAt(m, o, w) && on2->Value(o).Distance(p) < on2->Value(w).Distance(p)) w = o;
            reach = w;
            return true;
        }
        for (const auto& [t, met] : hbCrossings(way, new Geom2d_TrimmedCurve(on2, m.f, m.l), m.f, m.l, BRep_Tool::Surface(G))) {
            double w = t, on = same ? (atB ? w - end : end - w) : w;
            if (same && own->IsPeriodic()) { const double T = own->Period(); on -= std::floor(on / T + 1e-9) * T; w = atB ? end + on : end - on; }
            if (on >= -kHbSame) offer(met, w, std::max(on, 0.0), false);
        }
        if (alone && !b.c.IsNull()) {
            for (const auto& [t, w] : hbCrossings(new Geom2d_TrimmedCurve(on2, m.f, m.l), b.pc, b.a, b.b, BRep_Tool::Surface(G))) offer(t, w, std::abs(w - end), true);
        }
        if (best > 1e299) { if (why.empty()) why = "a face's side border runs on without reaching the other surface"; return false; }
        if (own->Value(end).Distance(on2->Value(reach)) <= kHbSame) return true;
        if (same || cutBack) { (atB ? b.b : b.a) = to; if (!cutBack) { b.c = own3; b.pc = own; } b.whole = false; }
        else { Bit x; x.pc = way; x.a = 0; x.b = to; x.back = e == 1; x.whole = false; more.push_back(x); }
        return true;
    }
    // A face short of a line, or right on it: a free border of it gives way to the line, and those beside it run on to it (or
    // are cut back, where the border stood in a corner turning inward). The nearest border the face only grows by.
    std::string runOn(const TopoDS_Face& G, const Line& m, Across& s, const std::function<bool(const Bit&)>& stays, const std::vector<Span>& wanted, const Alike& alike, int& at, bool& back) {
        std::vector<std::tuple<double, int, int>> tries;
        for (int i = 0; i < (int)s.loops.size(); ++i) for (int j = 0; j < (int)s.loops[i].size(); ++j) {
            const Bit& b = s.loops[i][j];
            if (b.c.IsNull() || sharedBy(b.was) != 1 || BRep_Tool::IsClosed(b.was, G) || (stays && stays(b))) continue;
            double most = 0;
            for (int q = 0; q <= 4; ++q) { const gp_Pnt p = b.c->Value(b.a + (b.b - b.a) * q / 4); GeomAPI_ProjectPointOnCurve pr(p, m.c, m.f, m.l); most = std::max(most, pr.NbPoints() ? pr.LowerDistance() : std::min(p.Distance(m.c->Value(m.f)), p.Distance(m.c->Value(m.l)))); }
            tries.push_back({most, i, j});
        }
        if (tries.empty()) return "a face has no free border to run on from";
        std::sort(tries.begin(), tries.end());
        std::string why;
        for (const auto& [most, li, bi] : tries) {
            Loop loop = s.loops[li];
            const Bit gone = loop[bi];
            const gp_Pnt2d uv = gone.pc->Value((gone.a + gone.b) / 2);
            GeomAPI_ProjectPointOnCurve foot(gone.c->Value((gone.a + gone.b) / 2), m.c, m.f, m.l);
            const double near2 = foot.NbPoints() ? foot.LowerDistanceParameter() : (m.f + m.l) / 2;
            gp_Vec2d by;
            const gp_Pnt2d q0 = s.pc->Value(near2);
            for (const gp_Vec2d& x : s.turns) if (q0.Translated(x).Distance(uv) < q0.Translated(by).Distance(uv)) by = x;
            if (loop.size() == 1) { // a hole or a rim on its own
                if (!(m.turn > 0)) { if (why.empty()) why = "a closed border can't be run on to an open line"; continue; }
                gp_Pnt2d p, q; gp_Vec2d d, e;
                gone.pc->D1((gone.a + gone.b) / 2, p, d);
                s.pc->D1(near2, q, e);
                back = (d.Dot(e) < 0) != gone.back;
                s.in = {{m.f, m.l, true, by}};
                s.loops[li].clear();
                at = li;
                return {};
            }
            const Handle(Geom2d_Curve) on2 = Handle(Geom2d_Curve)::DownCast(s.pc->Translated(by));
            const int n = (int)loop.size(), beside[2] = {(bi + n - 1) % n, (bi + 1) % n};
            double reach[2] = {0, 0};
            Loop more[2];
            bool fine = true;
            for (int e = 0; e < 2 && fine; ++e) fine = sideOnTo(G, m, on2, e, loop[beside[e]], alike, reach[e], more[e], why);
            if (!fine) continue;
            double a = reach[0], b = reach[1];
            if (m.turn > 0 && sameAt(m, a, b)) b = a + (on2->Value(a).Translated(gp_Vec2d(on2->Value(m.f), on2->Value(m.l))).Distance(start(loop[beside[1]])) < on2->Value(a).Translated(gp_Vec2d(on2->Value(m.l), on2->Value(m.f))).Distance(start(loop[beside[1]])) ? m.turn : -m.turn);
            if (!wanted.empty()) {
                bool meets = false;
                for (const Span& w : wanted) meets |= !overlap(m, std::min(a, b), std::max(a, b), w.a, w.b).empty();
                if (!meets) { if (why.empty()) why = "they don't lie side by side anywhere along the line they share"; continue; }
            }
            Loop in2;
            auto keep = [&](const Bit& x) { if (x.c.IsNull() || x.b - x.a > 1e-300 && (x.c->Value(x.a).Distance(x.c->Value(x.b)) > close || x.c->Value((x.a + x.b) / 2).Distance(x.c->Value(x.a)) > close)) in2.push_back(x); };
            for (int i = 1; i < n; ++i) { // the rest of the loop, from the one after the border that goes
                if (i == 1) in2.insert(in2.end(), more[1].begin(), more[1].end());
                keep(loop[(bi + i) % n]);
                if (i == n - 1) in2.insert(in2.end(), more[0].begin(), more[0].end());
            }
            Loop closed = in2;
            { Bit x; x.pc = on2; x.a = std::min(a, b); x.b = std::max(a, b); x.back = a > b; closed.push_back(x); }
            const double was = area(spots(s.loops[li])), is = area(spots(closed));
            if (m.turn <= 0 && is < was - 1e-9 * std::abs(was)) { if (why.empty()) why = "a face can't be run on to the line without losing part of it"; continue; }
            back = a > b;
            s.in = {{std::min(a, b), std::max(a, b), false, by}};
            s.loops[li] = in2;
            at = li;
            return {};
        }
        return why.empty() ? "a border has no direction at its end" : why;
    }

    // The wall: from the face picked, on over each next one the line runs on to.
    struct Wall { TopoDS_Face face; Line line; Across on; bool cut = false, back = false; int loop = -1; std::vector<TopoDS_Face> now; };
    std::string grow(const TopoDS_Face& G, const TopoDS_Face& plate, std::vector<Wall>& walls) {
        Wall first;
        first.face = G;
        if (!lineOf(G, plate, nullptr, first.line)) return "their surfaces never cross";
        walls = {first};
        for (size_t i = 0; i < walls.size(); ++i) {
            Wall w = walls[i];
            if (!across(w.face, w.line, {}, w.on)) return "the line they share isn't on both";
            w.cut = !w.on.in.empty();
            auto alike = [&](const Bit& b, const gp_Pnt& end) { // the face beside it is one of the wall too: where its own line is met by that border going on
                const TopTools_ListOfShape& two = e2f.FindFromKey(b.was);
                const TopoDS_Face H = TopoDS::Face(two.First().IsSame(w.face) ? two.Last() : two.First());
                const Handle(Geom_Line) way = Handle(Geom_Line)::DownCast(basis3(b.c));
                if (way.IsNull()) return false;
                Line next;
                for (const HbPierce& x : hbPierce(way, b.a, b.b, plate)) if (const gp_Pnt p = way->Value(x.w); lineOf(H, plate, &p, next)) return true;
                return false;
            };
            if (!w.cut) if (const std::string err = runOn(w.face, w.line, w.on, nullptr, {}, alike, w.loop, w.back); !err.empty()) return err;
            walls[i] = w;
            for (const Span& s : w.on.in) for (double t : {s.a, s.b}) {
                if (s.round) continue;
                const gp_Pnt p = w.line.c->Value(t);
                for (const Loop& loop : loopsOf(w.face)) for (const Bit& b : loop) {
                    if (b.c.IsNull() || sharedBy(b.was) != 2) continue;
                    double at;
                    bool there = placeOn(b.c, b.a, b.b, p, at);
                    if (!there && !w.cut) for (double e : {b.a, b.b}) { // run on past that border's end
                        gp_Pnt q; gp_Vec d;
                        b.c->D1(e, q, d);
                        if (d.Magnitude() > 1e-300 && p.Distance(q) > close) there |= gp_Lin(q, gp_Dir(d)).Distance(p) <= close && gp_Vec(q, p).Dot(d) * (e == b.b ? 1 : -1) > 0;
                    }
                    if (!there) continue;
                    const TopTools_ListOfShape& two = e2f.FindFromKey(b.was);
                    const TopoDS_Face H = TopoDS::Face(two.First().IsSame(w.face) ? two.Last() : two.First());
                    bool have = false;
                    for (const Wall& o : walls) have |= o.face.IsSame(H);
                    Wall next;
                    next.face = H;
                    if (!have && lineOf(H, plate, &p, next.line)) walls.push_back(next);
                }
            }
        }
        return {};
    }
    TopoDS_Vertex vertexAt(const gp_Pnt& p) {
        for (const TopoDS_Vertex& v : corners) if (BRep_Tool::Pnt(v).Distance(p) <= std::max(close, BRep_Tool::Tolerance(v))) return v;
        TopoDS_Vertex v;
        B.MakeVertex(v, p, kHbSame);
        corners.push_back(v);
        return v;
    }
    void cornersOf(const TopoDS_Face& G) { for (TopExp_Explorer x(G, TopAbs_VERTEX); x.More(); x.Next()) corners.push_back(TopoDS::Vertex(x.Current().Oriented(TopAbs_FORWARD))); }
    // The faces on new outlines, their edges shared with whatever else is made along the same curves.
    std::string faceFrom(const TopoDS_Face& G, const std::vector<const Loop*>& loops, TopoDS_Face& out) {
        TopLoc_Location at;
        const Handle(Geom_Surface) own = BRep_Tool::Surface(G, at), placed = BRep_Tool::Surface(G);
        B.MakeFace(out, own, at, BRep_Tool::Tolerance(G));
        for (const Loop* loop : loops) {
            TopoDS_Wire w;
            B.MakeWire(w);
            struct Mine { TopoDS_Edge e; Handle(Geom2d_Curve) pc; bool back; };
            std::vector<Mine> mine;
            for (const Bit& b : *loop) {
                if (b.whole) { B.Add(w, b.was); continue; }
                auto place = [&](double t) { if (!b.c.IsNull()) return b.c->Value(t); const gp_Pnt2d q = b.pc->Value(t); return placed->Value(q.X(), q.Y()); };
                const gp_Pnt p0 = place(b.a), pm = place((b.a + b.b) / 2), p1 = place(b.b);
                TopoDS_Edge e;
                Handle(Geom2d_Curve) pc = b.pc;
                bool back = b.back;
                for (const TopoDS_Edge& m : made) {
                    double a, z;
                    const Handle(Geom_Curve) x = BRep_Tool::Curve(m, a, z);
                    if (x->Value((a + z) / 2).Distance(pm) > close) continue;
                    const bool on = x->Value(a).Distance(p0) <= close && x->Value(z).Distance(p1) <= close, off = !on && x->Value(a).Distance(p1) <= close && x->Value(z).Distance(p0) <= close;
                    if (!on && !off) continue;
                    e = m;
                    if (off) back = !back;
                    if (off || x != b.c || std::abs(a - b.a) + std::abs(z - b.b) > 1e-12) { // its own pace: the same curve on the face at the edge's
                        pc = hbOnSurface(x, a, z, placed);
                        if (pc.IsNull()) return "a border isn't on both faces";
                        pc = Handle(Geom2d_Curve)::DownCast(pc->Translated(gp_Vec2d(pc->Value((a + z) / 2), b.pc->Value((b.a + b.b) / 2))));
                    }
                    break;
                }
                const Mine* twin = nullptr; // a seam's other side
                for (const Mine& o : mine) if (!e.IsNull() && o.e.IsSame(e)) twin = &o;
                if (e.IsNull()) {
                    if (b.c.IsNull()) {
                        B.MakeEdge(e);
                        B.UpdateEdge(e, b.pc, own, at, kHbSame);
                        B.Range(e, b.a, b.b);
                        if (!BRepLib::BuildCurve3d(e, kHbSame)) return "a border couldn't be run on";
                    } else { B.MakeEdge(e, b.c, kHbSame); B.Range(e, b.a, b.b); }
                    const TopoDS_Vertex v0 = vertexAt(p0), v1 = vertexAt(p1);
                    B.Add(e, v0.Oriented(TopAbs_FORWARD));
                    B.Add(e, v1.Oriented(TopAbs_REVERSED));
                    B.UpdateVertex(v0, BRep_Tool::Pnt(v0).Distance(p0) + kHbSame);
                    B.UpdateVertex(v1, BRep_Tool::Pnt(v1).Distance(p1) + kHbSame);
                    made.push_back(e);
                }
                if (twin) { B.UpdateEdge(e, twin->back ? pc : twin->pc, twin->back ? twin->pc : pc, own, at, kHbSame); B.Continuity(e, G, G, GeomAbs_CN); }
                else B.UpdateEdge(e, pc, own, at, kHbSame);
                B.SameParameter(e, false);
                BRepLib::SameParameter(e, kHbSame);
                mine.push_back({e, pc, back});
                B.Add(w, e.Oriented(back ? TopAbs_REVERSED : TopAbs_FORWARD));
            }
            w.Closed(true);
            B.Add(out, w);
        }
        out.Orientation(G.Orientation());
        return {};
    }
    // A border cut in two, on every side it has.
    void splitAt(std::vector<Loop>& loops, const TopoDS_Edge& e, double w) {
        for (Loop& loop : loops) for (size_t j = 0; j < loop.size(); ++j) {
            Bit& b = loop[j];
            if (b.was.IsNull() || !b.was.IsSame(e) || b.c.IsNull() || w <= b.a || w >= b.b || b.c->Value(w).Distance(b.c->Value(b.a)) <= close || b.c->Value(w).Distance(b.c->Value(b.b)) <= close) continue;
            Bit first = b, second = b;
            first.whole = second.whole = false;
            first.b = second.a = w;
            loop[j] = b.back ? second : first;
            loop.insert(loop.begin() + j + 1, b.back ? first : second);
            ++j;
        }
    }
    // A stretch of a line as pieces of a face's border, parted at the places given.
    bool piecesOf(const TopoDS_Face& G, const Line& m, const Across& on, const Span& p, const std::vector<double>& nodes, bool back, Loop& line) {
        std::vector<double> t{p.a, p.b};
        for (double j : nodes) for (int i = m.turn > 0 ? -1 : 0; i <= (m.turn > 0 ? 1 : 0); ++i) if (const double w = j + i * m.turn; w > p.a && w < p.b && !sameAt(m, w, p.a) && !sameAt(m, w, p.b)) t.push_back(w);
        std::sort(t.begin(), t.end());
        for (size_t i = 0; i + 1 < t.size(); ++i) {
            if (i + 2 < t.size() && sameAt(m, t[i], t[i + 1])) { t[i + 1] = t[i]; continue; }
            Bit b;
            b.c = m.c; b.a = t[i]; b.b = t[i + 1]; b.back = back; b.whole = false;
            b.pc = m.turn > 0 && b.b > m.l ? hbOnSurface(m.c, b.a, b.b, BRep_Tool::Surface(G)) : on.pc;
            if (b.pc.IsNull()) return false;
            const double w = b.a, was = w > m.l && m.turn > 0 ? w - m.turn : w; // on the same turn as the stretch
            const gp_Vec2d by = b.pc == on.pc ? p.by : gp_Vec2d(b.pc->Value(w), on.pc->Value(was)) + p.by;
            b.pc = Handle(Geom2d_Curve)::DownCast(b.pc->Translated(by));
            line.push_back(b);
        }
        if (back) std::reverse(line.begin(), line.end());
        return true;
    }
    // Whether a line runs with the part a normal points to on its right.
    bool turnedFrom(const TopoDS_Face& G, const Line& m, const Across& on, const Span& p, const std::function<gp_Vec(const gp_Pnt&)>& toward, bool& back) {
        const double mid = (p.a + p.b) / 2, w = mid > m.l && m.turn > 0 ? mid - m.turn : mid;
        gp_Pnt2d uv; gp_Vec2d d; gp_Pnt q; gp_Vec du, dv;
        on.pc->D1(w, uv, d);
        BRep_Tool::Surface(G)->D1(uv.X(), uv.Y(), q, du, dv);
        const double side = (du * -d.Y() + dv * d.X()).Dot(toward(m.c->Value(w)));
        back = side < 0;
        return side != 0;
    }
    // Outlines round a part, and holes in one, by the way they run: a face for each part. `left`: those no line touches.
    std::string partsOf(const TopoDS_Face& G, const std::vector<Loop>& outline, const std::vector<char>& left, std::vector<TopoDS_Face>& now) {
        std::vector<std::vector<gp_Pnt2d>> seen;
        for (const Loop& x : outline) seen.push_back(spots(x));
        std::vector<size_t> rounds, holes;
        for (size_t i = 0; i < outline.size(); ++i) {
            bool drop = false;
            if (left[i]) { // does it lie on the part that stays?
                bool anyRound = false, inside = false, cutOut = false;
                for (size_t j = 0; j < outline.size(); ++j) if (!left[j]) { const bool hole = area(seen[j]) < 0, in3 = holds(seen[j], seen[i][0]); anyRound |= !hole; inside |= !hole && in3; cutOut |= hole && in3; }
                drop = cutOut || (anyRound && !inside);
            }
            if (!drop) (area(seen[i]) > 0 ? rounds : holes).push_back(i);
        }
        for (size_t r : rounds) {
            std::vector<const Loop*> of{&outline[r]};
            for (size_t h : holes) if (holds(seen[r], seen[h][0])) of.push_back(&outline[h]);
            TopoDS_Face out;
            if (const std::string err = faceFrom(G, of, out); !err.empty()) return err;
            now.push_back(out);
        }
        return now.empty() ? "nothing of a face is left on that side" : "";
    }
    // A face cut along lines: from each of them on round the border it runs into, to the next one.
    std::string cutAlong(const TopoDS_Face& G, std::vector<Loop> loops, const std::vector<Loop>& lines, std::vector<TopoDS_Face>& now) {
        std::vector<char> crossed(loops.size(), 0);
        for (const Loop& x : lines) for (const gp_Pnt& p : {x.front().c->Value(x.front().back ? x.front().b : x.front().a), x.back().c->Value(x.back().back ? x.back().a : x.back().b)})
            for (size_t i = 0; i < loops.size(); ++i) for (const Bit& b : loops[i]) if (double w; !b.c.IsNull() && placeOn(b.c, b.a, b.b, p, w)) { crossed[i] = 1; if (!b.was.IsNull()) splits.push_back({b.was, w}); }
        for (const auto& [e, w] : splits) splitAt(loops, e, w);
        std::vector<Loop> outline;
        std::vector<const Bit*> rim;
        for (size_t i = 0; i < loops.size(); ++i) if (crossed[i]) for (const Bit& b : loops[i]) rim.push_back(&b);
        std::vector<char> usedLine(lines.size(), 0), usedRim(rim.size(), 0);
        for (size_t i0 = 0; i0 < lines.size(); ++i0) {
            if (usedLine[i0]) continue;
            usedLine[i0] = 1;
            Loop loop = lines[i0];
            const gp_Pnt2d home = start(loop.front());
            for (;;) {
                const gp_Pnt2d at = stop(loop.back());
                double best = at.Distance(home);
                int line = -1, next = -1;
                for (size_t i = 0; i < lines.size(); ++i) if (!usedLine[i]) if (const double d = at.Distance(start(lines[i].front())); d < best) { best = d; line = (int)i; }
                for (size_t i = 0; i < rim.size(); ++i) if (!usedRim[i]) if (const double d = at.Distance(start(*rim[i])); d < best - kHbSame) { best = d; line = -1; next = (int)i; }
                if (best > 100 * kHbSame) return "a face cut along the line has an open outline";
                if (line >= 0) { usedLine[line] = 1; loop.insert(loop.end(), lines[line].begin(), lines[line].end()); }
                else if (next >= 0) { usedRim[next] = 1; loop.push_back(*rim[next]); }
                else break;
            }
            outline.push_back(loop);
        }
        std::vector<char> left(outline.size(), 0);
        for (size_t i = 0; i < loops.size(); ++i) if (!crossed[i]) { outline.push_back(loops[i]); left.push_back(1); }
        return partsOf(G, outline, left, now);
    }

    static std::vector<double> endsOf(const Wall& w) { std::vector<double> t; for (const Span& s : w.on.in) if (!s.round) { t.push_back(s.a); t.push_back(s.b); } return t; }
    bool wantedAt(const Wall& w, double a, double b) { for (const Span& s : w.on.in) if (!overlap(w.line, a, b, s.a, s.b).empty()) return true; return false; }
    struct Cut { Line line; Across on; Span at; bool back; int wall; bool tail, atStart; };
    bool met(size_t i, const gp_Pnt& p) { // another face of the wall takes over there
        for (size_t j = 0; j < walls.size(); ++j) for (const Span& s : walls[j].on.in) for (double t : {s.a, s.b}) if (j != i && reached[j] && !s.round && walls[j].line.c->Value(t).Distance(p) <= close) return true;
        return false;
    }
    bool crossing(const Cut& x, const Cut& y, double& u, double& v) {
        BRepExtrema_DistShapeShape d(BRepBuilderAPI_MakeEdge(x.line.c, x.at.a, x.at.b).Edge(), BRepBuilderAPI_MakeEdge(y.line.c, y.at.a, y.at.b).Edge());
        if (!d.IsDone() || d.NbSolution() < 1 || d.Value() > kHbSame) return false;
        const gp_Pnt p = d.PointOnShape1(1);
        return placeOn(x.line.c, x.at.a, x.at.b, p, u) && placeOn(y.line.c, y.at.a, y.at.b, p, v);
    }
    struct Piece { TopoDS_Face face; FaceRec rec; int side; };
    static int wayOf(const TopoDS_Face& G, const TopoDS_Edge& e) { for (TopExp_Explorer x(G, TopAbs_EDGE); x.More(); x.Next()) if (x.Current().IsSame(e)) return (int)x.Current().Orientation(); return -1; }
    TopoDS_Shape& shape;
    std::vector<FaceRec>& faces;
    const TopoDS_Face A, Z;
    const double size, close = 10 * kHbSame;
    BRep_Builder B;
    std::vector<TopoDS_Shape> bodies;
    TopTools_IndexedDataMapOfShapeListOfShape e2f;
    std::vector<Wall> walls;
    std::vector<char> reached;  // by the plate, for each of them
    TopoDS_Face plate, plateWas; // now, and as it came
    int in[2] = {-1, -1};       // the bodies the wall and the plate are in
    std::vector<TopoDS_Vertex> corners;
    std::vector<TopoDS_Edge> made;
    std::vector<std::pair<TopoDS_Edge, double>> splits; // borders a line cuts in two
    bool against = false;       // where the plate only borders the wall, the side it's on goes for all of it: the wall's normals, or against them
    std::vector<Cut> cuts, tails;
    std::vector<TopoDS_Face> plateNow;
    std::vector<size_t> joinedTo;             // the wall's faces that have a stretch of the line
    std::vector<std::vector<Loop>> lines;     // and those stretches, for each
    std::vector<Piece> all;                   // the faces of both bodies as they are now
    std::vector<FaceRec> kept;
    TopoDS_Shell shell;

    // The stages, in order.
    std::string findWall() {
        std::vector<Wall> other;
        plate = Z;
        if (const std::string err = grow(A, Z, walls); !err.empty()) return err;
        if (walls.size() == 1) if (grow(Z, A, other).empty() && other.size() > 1) { walls = other; plate = A; }
        for (const Wall& w : walls) if (w.cut != walls[0].cut) return "one face of the wall crosses the other surface and the next one stops short of it";
        plateWas = plate;
        in[0] = bodyOf(walls[0].face);
        in[1] = bodyOf(plate);
        for (const Wall& w : walls) cornersOf(w.face);
        cornersOf(plate);
        return {};
    }
    // The plate, first run on to each of the lines it's short of.
    std::string runPlateOn() {
        reached.assign(walls.size(), 1);
        std::string firstWhy;
        for (size_t i = 0; i < walls.size(); ++i) {
            const Wall& w = walls[i];
            Across on;
            if (!across(plate, w.line, endsOf(w), on)) return "the line they share isn't on both";
            bool inside = false, there = false;
            for (const Span& s : on.in) inside |= wantedAt(w, s.a, s.b);
            if (inside) continue;
            for (const Loop& loop : on.loops) for (const Bit& b : loop) there |= b.c == w.line.c && wantedAt(w, b.a, b.b);
            if (there) continue;
            int at = -1;
            bool back = false;
            auto stays = [&](const Bit& b) { for (const Wall& o : walls) if (b.c == o.line.c && wantedAt(o, b.a, b.b)) return true; return false; };
            if (const std::string err = runOn(plate, w.line, on, stays, w.on.in, nullptr, at, back); !err.empty()) { // a wall the plate can't reach is left as it is
                reached[i] = 0;
                if (firstWhy.empty()) firstWhy = err;
                continue;
            }
            Loop line;
            Span whole = on.in[0];
            if (whole.round && !w.on.in[0].round) { whole.a = w.on.in[0].a; whole.b = whole.a + w.line.turn; }
            if (!piecesOf(plate, w.line, on, whole, endsOf(w), back, line)) return "the line they share isn't on both";
            on.loops[at].insert(on.loops[at].end(), line.begin(), line.end());
            std::vector<const Loop*> all;
            for (const Loop& x : on.loops) all.push_back(&x);
            TopoDS_Face next;
            if (const std::string err = faceFrom(plate, all, next); !err.empty()) return err;
            plate = next;
        }
        return reached[0] ? "" : firstWhy;
    }
    // Which side of the wall the plate is on, where it only borders it.
    void whichSide() {
        bool known = false;
        for (size_t i = 0; i < walls.size() && !known; ++i) {
            const Wall& w = walls[i];
            Across on;
            if (!reached[i] || !across(plate, w.line, {}, on)) continue;
            for (const Loop& loop : on.loops) for (const Bit& b : loop) {
                if (known || b.c != w.line.c || !wantedAt(w, b.a, b.b)) continue;
                on.pc = b.pc;
                bool back = false;
                Line m = w.line;
                m.turn = 0;
                known = turnedFrom(plate, m, on, {b.a, b.b}, [&](const gp_Pnt& p) { return faceNormalAt(w.face, p); }, back);
                against = known && back != b.back;
            }
        }
    }
    // Then cut along the stretches inside it, and straight on where the wall ends there.
    std::string findCuts() {
        whichSide();
        for (size_t i = 0; i < walls.size(); ++i) {
            if (!reached[i]) continue;
            const Wall& w = walls[i];
            const Line& m = w.line;
            Across on;
            if (!across(plate, m, endsOf(w), on)) return "the line they share isn't on both";
            for (const Span& s : on.in) {
                if (!wantedAt(w, s.a, s.b)) continue;
                Cut c{m, on, s, false, (int)i, false, false};
                if (!turnedFrom(plate, m, on, s, [&](const gp_Pnt& p) { return faceNormalAt(w.face, p); }, c.back)) return "they only touch, side by side";
                c.back = c.back != against;
                cuts.push_back(c);
                if (s.round) continue;
                for (double t : {s.a, s.b}) { // the plate ends there, and the wall goes on over the face beside it
                    bool wallEnds = false;
                    for (double e : endsOf(w)) wallEnds |= sameAt(m, e, t);
                    if (!wallEnds) for (const Loop& loop : on.loops) for (const Bit& b : loop) if (double at; !b.c.IsNull() && sharedBy(b.was) == 2 && !BRep_Tool::IsClosed(b.was, plate) && placeOn(b.c, b.a, b.b, m.c->Value(t), at)) return "the wall goes on over the face beside the one it meets, and only one face can be brought to it so far (knit and trim them first)";
                }
            }
            for (const Span& s : w.on.in) for (double t : {s.a, s.b}) {
                if (s.round || (m.turn > 0 && s.b - s.a > m.turn * (1 - 1e-9))) continue;
                const gp_Pnt p = m.c->Value(t);
                if (met(i, p) || stateOn(plate, p) != TopAbs_IN) continue;
                bool onRim = false;
                for (const Loop& loop : on.loops) for (const Bit& b : loop) if (double at; !b.c.IsNull()) onRim |= placeOn(b.c, b.a, b.b, p, at);
                if (onRim) continue;
                gp_Pnt q; gp_Vec d;
                m.c->D1(t, q, d);
                if (t == s.a) d.Reverse();
                const gp_Vec normal = faceNormalAt(w.face, p);
                Cut c{m, on, {}, false, (int)i, true, t == s.a};
                if (BRepAdaptor_Surface(w.face).GetType() != GeomAbs_Plane) {
                    c.line = Line();
                    if (d.Magnitude() < 1e-300 || normal.Magnitude() < 1e-300) return "the wall has no direction at its end";
                    if (!lineOf(BRepBuilderAPI_MakeFace(gp_Pln(p, gp_Dir(normal)), -size, size, -size, size).Face(), plate, &p, c.line)) return "the wall can't be run on from its end";
                }
                double from = t;
                if (c.line.c != m.c) { GeomAPI_ProjectPointOnCurve pr(p, c.line.c, c.line.f, c.line.l); if (pr.NbPoints() == 0) return "the wall can't be run on from its end"; from = pr.LowerDistanceParameter(); }
                gp_Vec e;
                c.line.c->D1(from, q, e);
                c.atStart = e.Dot(d) < 0;
                c.on = Across();
                if (!across(plate, c.line, {from}, c.on)) return "the line they share isn't on both";
                bool found = false;
                for (const Span& x : c.on.in) if (sameAt(c.line, c.atStart ? x.b : x.a, from)) { c.at = x; found = true; }
                if (!found) return "the wall can't be run on from its end";
                const std::function<gp_Vec(const gp_Pnt&)> flat = [&](const gp_Pnt&) { return normal; };
                if (!turnedFrom(plate, c.line, c.on, c.at, flat, c.back)) return "they only touch, side by side";
                c.back = c.back != against;
                tails.push_back(c);
            }
        }
        return stopTails();
    }
    // Two ends whose ways cross stop there; one that runs into the wall itself parts nothing sensible.
    std::string stopTails() {
        for (size_t i = 0; i < tails.size(); ++i) {
            double u, v;
            for (size_t j = i + 1; j < tails.size(); ++j) if (crossing(tails[i], tails[j], u, v)) { (tails[i].atStart ? tails[i].at.a : tails[i].at.b) = u; (tails[j].atStart ? tails[j].at.a : tails[j].at.b) = v; }
            for (const Cut& c : cuts) if (crossing(tails[i], c, u, v) && !sameAt(tails[i].line, u, tails[i].atStart ? tails[i].at.b : tails[i].at.a)) return "the wall, run straight on from its end, runs into itself";
        }
        for (const Cut& t : tails) cuts.push_back(t);
        return {};
    }
    std::string cutPlate() {
        plateNow = {plate};
        if (cuts.empty()) return {};
        std::vector<Loop> lines;
        for (const Cut& c : cuts) {
            Span s = c.at;
            if (s.round && !walls[c.wall].on.in[0].round) { s.a = walls[c.wall].on.in[0].a; s.b = s.a + c.line.turn; }
            Loop line;
            if (!piecesOf(plate, c.line, c.on, s, c.tail ? std::vector<double>{} : endsOf(walls[c.wall]), c.back, line)) return "the line they share isn't on both";
            lines.push_back(line);
        }
        plateNow.clear();
        if (const std::string err = cutAlong(plate, loopsOf(plate), lines, plateNow); !err.empty()) return err;
        return {};
    }
    // Each face of the wall, along what the plate has of its line, in the same pieces.
    std::string linesOnWall() {
        lines.resize(walls.size());
        for (size_t i = 0; i < walls.size(); ++i) {
            Wall& w = walls[i];
            std::vector<std::pair<double, double>> have;
            std::vector<double> nodes;
            for (const TopoDS_Face& G : plateNow) for (TopExp_Explorer x(G, TopAbs_EDGE); x.More(); x.Next()) {
                double a, b;
                if (BRep_Tool::Curve(TopoDS::Edge(x.Current()), a, b) != w.line.c || !wantedAt(w, a, b)) continue;
                have.push_back({a, b});
                nodes.push_back(a);
                nodes.push_back(b);
            }
            if (have.empty()) continue;
            for (Span s : w.on.in) {
                bool used = false;
                for (const auto& [a, b] : have) used |= !overlap(w.line, s.a, s.b, a, b).empty();
                if (!used) continue;
                if (s.round) { s.a = nodes[0]; s.b = nodes[0] + w.line.turn; }
                bool back = w.back;
                if (w.cut && !turnedFrom(w.face, w.line, w.on, s, [&](const gp_Pnt& p) { return faceNormalAt(plateWas, p); }, back)) return "they only touch, side by side";
                Loop line;
                if (!piecesOf(w.face, w.line, w.on, s, nodes, back, line)) return "the line they share isn't on both";
                lines[i].push_back(line);
            }
            if (lines[i].empty()) continue;
            joinedTo.push_back(i);
            if (w.cut) for (const Loop& x : lines[i]) for (const gp_Pnt& p : {x.front().c->Value(x.front().back ? x.front().b : x.front().a), x.back().c->Value(x.back().back ? x.back().a : x.back().b)}) // every face beside it is parted there too
                for (const Loop& loop : w.on.loops) for (const Bit& b : loop) if (double at; !b.c.IsNull() && !b.was.IsNull() && placeOn(b.c, b.a, b.b, p, at)) splits.push_back({b.was, at});
        }
        return joinedTo.empty() || joinedTo[0] != 0 ? "they don't lie side by side anywhere along the line they share" : "";
    }
    std::string cutWall() {
        for (size_t i : joinedTo) {
            Wall& w = walls[i];
            if (w.cut) { if (const std::string err = cutAlong(w.face, w.on.loops, lines[i], w.now); !err.empty()) return err; continue; }
            std::vector<Loop> outline = w.on.loops;
            outline[w.loop].insert(outline[w.loop].end(), lines[i][0].begin(), lines[i][0].end());
            for (const auto& [e, at] : splits) splitAt(outline, e, at);
            if (const std::string err = partsOf(w.face, outline, std::vector<char>(outline.size(), 0), w.now); !err.empty()) return err;
        }
        return {};
    }
    // The faces beside one that was cut, with their shared edges in the same pieces.
    std::string gather() {
        for (const FaceRec& r : faces) {
            const int body = bodyOf(r.face), of = body < 0 ? -1 : body == in[0] ? 0 : body == in[1] ? 1 : -1;
            if (of < 0) { kept.push_back(r); continue; }
            const std::vector<TopoDS_Face>* now = r.face.IsSame(plateWas) ? &plateNow : nullptr;
            for (size_t i : joinedTo) if (r.face.IsSame(walls[i].face)) now = &walls[i].now;
            if (now) {
                for (size_t i = 0; i < now->size(); ++i) { FaceRec n = r; n.face = (*now)[i]; if (i) n.id += "/s" + std::to_string(i + 1); all.push_back({n.face, n, of}); }
                continue;
            }
            if (r.id[0] == kCopied) continue;
            std::vector<Loop> loops = loopsOf(r.face);
            for (const auto& [e, w] : splits) splitAt(loops, e, w);
            bool changed = false;
            std::vector<const Loop*> of2;
            for (const Loop& x : loops) { of2.push_back(&x); for (const Bit& b : x) changed |= !b.whole; }
            FaceRec n = r;
            if (changed) if (const std::string err = faceFrom(r.face, of2, n.face); !err.empty()) return err;
            all.push_back({n.face, n, of});
        }
        return {};
    }
    // One body, both sides of the line facing one way. What hung only on a part that's gone goes with it.
    std::string join() {
        int alike = 0, opposite = 0;
        for (size_t i : joinedTo) for (const TopoDS_Face& p : walls[i].now) for (TopExp_Explorer x(p, TopAbs_EDGE); x.More(); x.Next()) for (const TopoDS_Face& q : plateNow) if (const int y = wayOf(q, TopoDS::Edge(x.Current())); y >= 0) ++(y == (int)x.Current().Orientation() ? alike : opposite);
        if (alike + opposite == 0) return "they don't meet along the line they share";
        if (alike && opposite) return "the wall's faces don't all face the same way";
        std::vector<char> on(all.size(), 0);
        for (size_t i = 0; i < all.size(); ++i) on[i] = all[i].face.IsSame(walls[0].now[0]);
        for (bool grew = true; grew;) {
            grew = false;
            for (size_t i = 0; i < all.size(); ++i) for (size_t j = 0; on[i] && j < all.size(); ++j) if (!on[j])
                for (TopExp_Explorer x(all[j].face, TopAbs_EDGE); x.More() && !on[j]; x.Next()) if (wayOf(all[i].face, TopoDS::Edge(x.Current())) >= 0) on[j] = grew = true;
        }
        B.MakeShell(shell);
        for (size_t i = 0; i < all.size(); ++i) if (on[i]) {
            FaceRec r = all[i].rec;
            r.face = all[i].side == 1 && alike ? TopoDS::Face(all[i].face.Reversed()) : all[i].face;
            B.Add(shell, r.face);
            kept.push_back(r);
        }
        return tieCorners();
    }
    // Where a corner of one was already on a corner of the other, one point for the two.
    std::string tieCorners() {
        BRepTools_ReShape one;
        for (TopExp_Explorer x(plateWas, TopAbs_VERTEX); x.More(); x.Next()) for (const Wall& w : walls) for (TopExp_Explorer y(w.face, TopAbs_VERTEX); y.More(); y.Next()) {
            const TopoDS_Vertex v = TopoDS::Vertex(x.Current().Oriented(TopAbs_FORWARD)), o = TopoDS::Vertex(y.Current().Oriented(TopAbs_FORWARD));
            const double apart = BRep_Tool::Pnt(v).Distance(BRep_Tool::Pnt(o));
            if (v.IsSame(o) || apart > close || one.IsRecorded(v)) continue;
            B.UpdateVertex(o, apart + BRep_Tool::Tolerance(v));
            one.Replace(v, o);
        }
        const TopoDS_Shape tied = one.Apply(shell);
        for (FaceRec& r : kept) if (const TopoDS_Shape now2 = one.Value(r.face); !now2.IsNull() && now2.ShapeType() == TopAbs_FACE) r.face = TopoDS::Face(now2);
        shell = TopoDS::Shell(tied);
        TopoDS_Compound whole;
        B.MakeCompound(whole);
        for (int i = 0; i < (int)bodies.size(); ++i) if (i != in[0] && i != in[1]) B.Add(whole, bodies[i]);
        B.Add(whole, shell);
        if (!BRepCheck_Analyzer(shell).IsValid()) return "the two surfaces, brought together, don't make a sound one";
        shape = whole;
        faces = kept;
        return {};
    }
};

// A section's curve cut where it meets that face, nearest its contact on side s.
// grows: the contact is behind that face instead (a round higher than its pad), and the curve comes out through it.
static HbSection hbEndOn(const HbSection& whole, const TopoDS_Face& G, int s, bool grows = false) {
    LastFeet own; // followed along the one curve, each place from the one before
    HbSection sec = whole;
    const Handle(Geom_Curve) c = sec.pieces[0];
    const double f0 = c->FirstParameter(), l0 = c->LastParameter();
    // How far outside that face the curve is, from its contact (0) to its other end (1). Followed from the
    // contact, closer steps first: two rounds that barely overlap are nearly level where they cross.
    auto place = [&](double x) { return s ? l0 + (f0 - l0) * x : f0 + (l0 - f0) * x; };
    auto outside = [&](double x) { gp_Pnt q; const gp_Pnt m = c->Value(place(x)); const gp_Vec n = faceNormalAt(G, m, &q); return n.Magnitude() > 0.5 ? gp_Vec(q, m).Dot(n) * (grows ? -1 : 1) : 1e300; };
    const double start = outside(0);
    double in = 0, out = 0, fin = 0, fout = start;
    if (grows && start <= 0) return sec; // it ends on its wall, before that face
    if (start <= 0) { sec.ok = start > -kHbSolved; return sec; } // the contact itself is on it, right where it passes the wall's edge
    for (double x : {1.0 / 4096, 1.0 / 1024, 1.0 / 256, 1.0 / 64, 1.0 / 32, 1.0 / 16, 2.0 / 16, 3.0 / 16, 4.0 / 16, 5.0 / 16, 6.0 / 16, 7.0 / 16, 8.0 / 16, 9.0 / 16, 10.0 / 16, 11.0 / 16, 12.0 / 16, 13.0 / 16, 14.0 / 16, 15.0 / 16}) {
        if (const double d = outside(x); d > 0) { out = x; fout = d; continue; } else fin = d;
        in = x;
        break;
    }
    if (in == 0) { sec.ok = start <= kHbSolved; return sec; }
    const double at = place(hbRoot(out, fout, in, fin, 1e-15, outside));
    sec.pieces[0] = hbPart(c, s ? f0 : at, s ? at : l0);
    sec.on.reset();
    return sec;
}
// The same for all of a link's sections, on the faces past its walls that its blend ends on.
static void hbEndPast(HbLink& L, int s) {
    L.sectionAt = [whole = L.sectionAt, s, G = L.past[s], grows = L.grows[s], starts = L.meets[s][0], ends = L.meets[s][1]](const gp_Pnt& E, const gp_Vec& T, double frac, double u, bool& cut) {
        HbSection sec = whole(E, T, frac, u, cut);
        // Two rounds that lie on one wall there differ only by how much they bend: 7e-10 mm between a border and its wall moved where they cross by 0.4 um.
        if ((starts && frac == 0) || (ends && frac == 1)) return sec;
        return sec.ok && sec.pieces.size() == 1 ? hbEndOn(sec, G, s, grows) : sec;
    };
}

// A face's outward normal at w along one of its edges: by the edge's own curve on it, so nothing is searched.
static gp_Vec normalAlong(const TopoDS_Face& face, const TopoDS_Edge& e, double w) {
    double f, l;
    TopLoc_Location at;
    const Handle(Geom_Surface)& S = BRep_Tool::Surface(face, at);
    const Handle(Geom2d_Curve) on = S->IsKind(STANDARD_TYPE(Geom_ElementarySurface)) || BRep_Tool::IsClosed(e, face) ? Handle(Geom2d_Curve)() : BRep_Tool::CurveOnSurface(e, face, f, l);
    if (on.IsNull()) return faceNormalAt(face, BRep_Tool::Curve(e, f, l)->Value(w));
    const gp_Pnt2d uv = on->Value(w);
    gp_Pnt q; gp_Vec du, dv;
    S->D1(uv.X(), uv.Y(), q, du, dv);
    gp_Vec n = du.Crossed(dv);
    if (n.Magnitude() < 1e-14) return gp_Vec();
    if (!at.IsIdentity()) n.Transform(at.Transformation());
    n.Normalize();
    return face.Orientation() == TopAbs_REVERSED ? n.Reversed() : n;
}
// Which of these faces, running on smoothly into one another, a point past their far edges belongs to: from one over to the next
// while it's past a border they share, run on past its end. pointOn: where that point is on each of them, if it is: it can't belong to one it isn't on. -1: can't tell.
// off: how far such a border is known to; a point no further from it is level with it, and stays on the face it came over (level: it is).
static int hbSideOf(const std::vector<TopoDS_Face>& of, int i, const TopTools_IndexedDataMapOfShapeListOfShape& e2f, double probe, const std::function<bool(const TopoDS_Shape&)>& skip, const std::function<bool(int, gp_Pnt&)>& pointOn,
                    const std::function<double(const TopoDS_Edge&, const TopoDS_Face&, const TopoDS_Face&)>& off = nullptr, bool* level = nullptr) {
    std::vector<bool> been(of.size(), false);
    gp_Pnt p, there;
    if (!pointOn(i, p)) return -1;
    while (!been[i]) {
        been[i] = true;
        if (level) *level = false;
        bool shares = false;
        int over = i;
        for (TopExp_Explorer x(of[i], TopAbs_EDGE); x.More() && over == i; x.Next()) {
            const TopoDS_Edge e = TopoDS::Edge(x.Current());
            if (skip(e) || BRep_Tool::Degenerated(e) || !e2f.Contains(e) || e2f.FindFromKey(e).Extent() != 2) continue;
            const TopoDS_Shape &A = e2f.FindFromKey(e).First(), &G = A.IsSame(of[i]) ? e2f.FindFromKey(e).Last() : A;
            int g = 0;
            while (g < (int)of.size() && (of[g].IsSame(of[i]) || !of[g].IsSame(G))) ++g;
            if (g == (int)of.size()) continue;
            double w0, w1;
            const Handle(Geom_Curve) c = BRep_Tool::Curve(e, w0, w1);
            if (!runsSmoothly(normalAlong(of[i], e, (w0 + w1) / 2), normalAlong(of[g], e, (w0 + w1) / 2))) continue;
            double w = c->Value(w0).Distance(p) < c->Value(w1).Distance(p) ? w0 : w1;
            gp_Pnt V; gp_Vec along;
            c->D1(w, V, along);
            if (along.Magnitude() < 1e-300) continue;
            along.Normalize();
            const gp_Vec in = hbInwardAlong(of[i], e, w, V, along, probe);
            if (!hbCross(c, p, along, w)) continue;
            shares = true;
            const double inside = gp_Vec(c->Value(w), p).Dot(in);
            if (off && std::abs(inside) <= off(e, of[i], of[g])) *level = true;
            else if (inside < 0 && pointOn(g, there)) over = g;
        }
        if (over == i) return shares ? i : -1;
        i = over;
        p = there;
    }
    return -1;
}

static std::string handBlend(const Feature& f, double scale, TopoDS_Shape& shape, std::vector<FaceRec>& faces, std::vector<Issue>& issues,
                             const std::vector<gp_XYZ>* at, std::vector<gp_XYZ>* usedAt, const HbNarrow* narrow = nullptr, HbStopped* stopped = nullptr);

// One fillet or chamfer on one body: which edges it takes and in what chains, what each chain's blend lies on all along it, and where it
// ends. BlendStitch then builds the chains that meet, together.
class BlendBuilder {
public:
    BlendBuilder(const Feature& f, double scale, TopoDS_Shape& shape, std::vector<FaceRec>& faces, std::vector<Issue>& issues, const std::vector<gp_XYZ>* at, std::vector<gp_XYZ>* usedAt, const HbNarrow* narrow, HbStopped* stopped)
        : f(f), scale(scale), shape(shape), faces(faces), issues(issues), at(at), usedAt(usedAt), narrow(narrow), stopped(stopped) {}
    std::string run();

private:
    struct Rim { // a wall's far border, and the face beyond it
        TopoDS_Edge e;
        TopoDS_Face of, beyond;
        Handle(Geom_Curve) c;
        double w0 = 0, w1 = 0;
        mutable double off = -1;
        double known() const { static std::recursive_mutex one; const std::lock_guard hold(one); if (off < 0) off = hbOff(e, of, beyond); return off; } // a contact no further from it than that is level with it
        double said() const { return hbReach(e); } // no strip of wall narrower than that can be told to be there
    };
    struct HbKnown { int side = -1; gp_Pnt at; };
    using Map = TopTools_IndexedDataMapOfShapeListOfShape;
    struct Item { BlendEdge be; int origin; bool cut = true; int group = -1; }; // an edge to do, and the picked one it comes from
    struct End { int item; bool atEnd; };
    class Network;
    class Group;
    class Layout;
    class BallWay;
    class BeyondWall;

    // What it was given.
    const Feature& f;
    double scale;
    TopoDS_Shape& shape;
    std::vector<FaceRec>& faces;
    std::vector<Issue>& issues;
    const std::vector<gp_XYZ>* at; // a pattern's places to find the edges at
    std::vector<gp_XYZ>* usedAt;   // the places of the edges it took
    const HbNarrow* narrow;        // the ends that narrow to their corner
    HbStopped* stopped;            // filled with the ends that stop square

    const double ps = std::clamp(f.partialStart / 100, 0.0, 0.95), pe = std::clamp(f.partialEnd / 100, 0.0, 0.95 - ps); // the parts of each chain left alone
    const bool plainBall = f.kind == Kind::Fillet && f.blendType == 0 && f.profile == 0 && !f.asymmetric;
    const bool asymSize = f.kind == Kind::Fillet ? f.asymmetric && f.radius2 != f.radius : f.blendType == 1; // two equal sizes: a plain round

    const bool sheet = !TopExp_Explorer(shape, TopAbs_SOLID).More();
    double size = 0, probe = 0; // the body's, and how far in from an edge its walls are looked at
    TopTools_IndexedDataMapOfShapeListOfShape e2f;
    std::vector<BlendEdge> edges;
    std::vector<HbShare> shares; // one an edge
    std::vector<std::pair<TopoDS_Edge, bool>> fitsAt; // what fitsSomewhere found, for every edge of a chain
    std::vector<std::pair<TopoDS_Edge, std::vector<TopoDS_Edge>>> splitLog; // every edge cut where a blend changes walls, and its pieces
    std::vector<std::pair<TopoDS_Edge, std::string>> overTurned; // corners tighter than the blend, or walls of a sheet lower than it, and what fits there
    std::vector<int> stuck; // the picked edges of a network that couldn't be built

    void copyBody();
    std::string betweenFaces();
    std::string alongEdges();
    void spreadEdges();
    void shareEdges();
    std::string tooLarge();
    bool uneven() const { return f.kind == Kind::Fillet ? f.asymmetric : f.blendType == 1; } // two sizes, one a side
    std::string shareOut(HbChain& c);
    std::vector<std::pair<double, double>> roomAt(const HbChain& c, int e, int from, double whole);
    std::vector<std::pair<double, double>> narrowLaw(HbChain& c, std::string& why);
    using Beside = std::array<const HbLink*, 2>; // the blend that meets a chain at a corner, at its start and its end
    std::string endBeyond(HbChain& c, const Beside& beside, bool growing = false);
    // The face past its wall a contact ends on, at each place asked so far: the same while the part and those borders are.
    struct Beyond { int face = -1, border = -1; double past = -1e300; bool grows = false; };
    struct BeyondAsked {
        struct Link { TopoDS_Edge edge; TopoDS_Face on[2], walls[2]; std::map<double, Beyond> at; };
        int s;
        TopoDS_Shape shape;
        std::vector<Rim> rims;
        std::deque<Link> links;
    };
    std::vector<std::shared_ptr<BeyondAsked>> beyondAsked;
    void joinPieces(HbChain& chain);
    void closeRound(HbChain& chain, const TopoDS_Vertex& from0, const TopoDS_Vertex& to0);
    std::string rideTip(HbChain& chain);

    void bindRoll(HbLink& L);
    void bindSection(HbLink& L);
    std::vector<std::pair<const BlendEdge*, bool>> chainOf(const BlendEdge& be);
    TopoDS_Vertex endOf(const HbLink& L, bool last);
    TopoDS_Face faceOf(const std::string& root);
    bool fitsSomewhere(const BlendEdge& be);
    HbSection heldAt(const HbLink& L, int s, const TopoDS_Face& wall, const TopoDS_Face& other, const Handle(Geom_Curve)& rim, const gp_Pnt& E, const gp_Vec& T, double u, double& w, bool& cut);
    bool isRidge(const TopoDS_Edge& e);
    static double lengthOf(const HbLink& L);
    std::string linksOf(const std::vector<std::pair<const BlendEdge*, bool>>& chain, std::vector<HbLink>& links);
    std::string onBorder(const HbLink& L, const HbLink& M, double in, gp_Pnt& C, gp_Pnt& touch, TopoDS_Edge& border, double& at);
    bool outruns(const TopoDS_Edge& edge, const TopoDS_Edge& seam, const TopoDS_Vertex& shared);
    std::string overFace(const std::vector<std::string>& roots1, const std::vector<std::string>& rootsC, const std::vector<std::string>& roots2, bool touches, const std::string& name);
    bool pastRim(const HbLink& L, const TopoDS_Face& onA, const TopoDS_Face& onB, int s, const std::vector<Rim>& rims, double u, int& rim, double& w, double& past, bool ridge = false, Handle(Geom_Curve)* across = nullptr);
    std::string ride(std::vector<HbLink>& run, const std::vector<gp_Pnt>& places, const std::array<HbKnown, 2>& touch, double sense, bool ridge, bool before, bool after, double past0 = 0, double past1 = 0);
    std::vector<Rim> rimsOf(const std::vector<HbLink>& links, int s, bool smoothToo = false);
    std::string rootOf(const TopoDS_Shape& s);
    double sizeAt(const HbShare& h, double u);
    bool turnsCorner(const BlendEdge& be);
};

// The body to work on, and what is known of it from the start.
void BlendBuilder::copyBody() {
    // the faces are rebuilt round each edge and tolerances raised in place: on a copy of the topology, since
    // the part's earlier stages (held by the rebuild cache) share it. The geometry is shared.
    BRepBuilderAPI_Copy copy(shape, false);
    TopTools_IndexedMapOfShape had;
    TopExp::MapShapes(shape, TopAbs_FACE, had);
    for (FaceRec& r : faces) if (had.Contains(r.face)) r.face = TopoDS::Face(copy.ModifiedShape(r.face).Oriented(r.face.Orientation()));
    shape = copy.Shape();
    Bnd_Box box;
    BRepBndLib::Add(shape, box);
    size = std::sqrt(box.SquareExtent());
    probe = 1e-4 * std::max(size, 1e-9);
    TopExp::MapShapesAndAncestors(shape, TopAbs_EDGE, TopAbs_FACE, e2f);
}

TopoDS_Face BlendBuilder::faceOf(const std::string& root) { TopoDS_Face out; for (const FaceRec& r : faces) if (r.root == root) { out = r.face; break; } return out; }

std::string BlendBuilder::rootOf(const TopoDS_Shape& s) { for (const FaceRec& r : faces) if (r.face.IsSame(s)) return r.root; return std::string(); }

// One ball between two faces with a third between them, that it touches too (a full round) or not (a face fillet): the chain
// is that face's edge with the first of the two, and the blend takes the face whole and ends on the second.
std::string BlendBuilder::overFace(const std::vector<std::string>& roots1, const std::vector<std::string>& rootsC, const std::vector<std::string>& roots2, bool touches, const std::string& name) {
    auto facesOf = [&](const std::vector<std::string>& roots) { std::vector<TopoDS_Face> out; for (const std::string& r : roots) for (const FaceRec& x : faces) if (x.root == r) out.push_back(x.face); return out; };
    const std::vector<TopoDS_Face> A = facesOf(roots1), M = facesOf(rootsC), Z = facesOf(roots2);
    auto isOne = [](const std::vector<TopoDS_Face>& of, const TopoDS_Shape& F) { for (const TopoDS_Face& x : of) if (x.IsSame(F)) return true; return false; };
    auto plane = [](const TopoDS_Face& F) { return BRepAdaptor_Surface(F).GetType() == GeomAbs_Plane; };
    Feature round = f; // whatever its other settings say
    round.profile = 0;
    const double probe = 1e-4 * std::max(size, 1e-9);
    std::vector<HbLink> links;
    for (const TopoDS_Face& C : M) {
        std::vector<TopoDS_Edge> near2;
        std::vector<std::pair<TopoDS_Edge, TopoDS_Face>> far2;
        for (TopExp_Explorer x(C, TopAbs_EDGE); x.More(); x.Next()) {
            const TopoDS_Edge e = TopoDS::Edge(x.Current().Oriented(TopAbs_FORWARD));
            const TopTools_ListOfShape& two = e2f.FindFromKey(e);
            if (two.Extent() != 2) continue;
            const TopoDS_Face G = TopoDS::Face(two.First().IsSame(C) ? two.Last() : two.First());
            if (isOne(A, G)) { near2.push_back(e); HbLink L; L.edge = L.whole = e; L.Fa = L.own[0] = L.on[0] = L.first[0] = G; L.Fb = L.own[1] = L.first[1] = C; L.over = true; links.push_back(L); }
            if (isOne(Z, G)) far2.push_back({e, G});
        }
        if (near2.empty() || far2.empty()) return "the face between must touch both side faces";
        for (HbLink& L : links) {
            if (!L.Fb.IsSame(C)) continue;
            double e0, e1; gp_Pnt E; gp_Vec T;
            const Handle(Geom_Curve) curve = BRep_Tool::Curve(L.edge, e0, e1);
            if (curve.IsNull()) return "the edge has no curve";
            curve->D1((e0 + e1) / 2, E, T);
            if (T.Magnitude() < 1e-300) return "the edge has no direction";
            double least = 1e300;
            for (const auto& [e, G] : far2) { BRepExtrema_DistShapeShape d(BRepBuilderAPI_MakeVertex(E).Vertex(), e); if (d.IsDone() && d.Value() < least) { least = d.Value(); L.on[1] = L.past[1] = G; } }
            const bool ridge = hbInwardAlong(L.Fa, L.edge, (e0 + e1) / 2, E, T.Normalized(), probe).Dot(faceNormalAt(C, E)) < 0;
            L.straight = BRepAdaptor_Curve(L.edge).GetType() == GeomAbs_Line && plane(L.Fa) && plane(C) && plane(L.on[1]);
            L.sectionAt = [&, round, ridge, touches, Fa = L.Fa, C, Fz = L.on[1], fixed = f.radius * scale](const gp_Pnt& E, const gp_Vec& T, double, double, bool& cut) {
                HbSection q;
                cut = ridge;
                // The start: as if the faces were flat there.
                const double sign = ridge ? -1 : 1;
                gp_Pnt a, b, m;
                gp_Vec na = faceNormalAt(Fa, E, &a), nm = faceNormalAt(C, E, &m), nb = faceNormalAt(Fz, E, &b);
                double k[4][4] = {{na.X(), na.Y(), na.Z(), -sign}, {nb.X(), nb.Y(), nb.Z(), -sign}, {T.X(), T.Y(), T.Z(), 0}, {0, 0, 0, 1}}, x[4] = {na.Dot(gp_Vec(E, a)), nb.Dot(gp_Vec(E, b)), 0, fixed};
                if (touches) { k[3][0] = nm.X(); k[3][1] = nm.Y(); k[3][2] = nm.Z(); k[3][3] = -sign; x[3] = nm.Dot(gp_Vec(E, m)); }
                hbSolve(k, x);
                double r = x[3];
                const gp_Pnt o = E.Translated(gp_Vec(x[0], x[1], x[2]));
                auto from = [&](const TopoDS_Face& F, const gp_Vec& n) { return HbTouch(F, o.Translated(n * (-sign * r)), sign * r); };
                if (!touches) {
                    if (!hbRoll(from(Fa, na), from(Fz, nb), E, T, r, a, b, na, nb)) return q;
                    q.centre = a.Translated(na * (sign * r));
                    q.middle = q.centre.Translated((na + nb) * (-sign * r));
                    q.pieces = {hbBallSection(round, scale, a, b, q.centre, na.Crossed(nb), q.middle)};
                } else {
                    // Its size may change along the way: the round is then the circle through the three places it touches.
                    if (!(r > 0) || !hbRollThree(from(Fa, na), from(Fz, nb), from(C, nm), E, T, sign, r, a, b, m)) return q;
                    const gce_MakeCirc through(a, m, b);
                    if (!through.IsDone()) return q;
                    q.centre = through.Value().Location();
                    q.middle = m;
                    q.pieces = {hbBallSection(round, scale, a, b, q.centre, gp_Vec(through.Value().Axis().Direction()), m)};
                }
                q.ok = q.ball = !q.pieces[0].IsNull();
                return q;
            };
        }
    }
    // One chain after another, each edge running on smoothly from the one before.
    auto endOf = [](const HbLink& L, bool last) { TopoDS_Vertex v0, v1; TopExp::Vertices(TopoDS::Edge(L.edge.Oriented(TopAbs_FORWARD)), v0, v1); return last != L.rev ? v1 : v0; };
    auto wayAt = [](const HbLink& L, bool last) { double e0, e1; gp_Pnt p; gp_Vec d; BRep_Tool::Curve(L.edge, e0, e1)->D1(last != L.rev ? e1 : e0, p, d); return L.rev ? d.Reversed() : d; };
    std::vector<HbChain> chains;
    for (int number = 0; !links.empty();) {
        HbChain c;
        c.links = {links.front()};
        links.erase(links.begin());
        c.closed = endOf(c.links[0], true).IsSame(endOf(c.links[0], false));
        for (bool grew = true; grew && !c.closed;) {
            grew = false;
            for (size_t i = 0; i < links.size() && !grew; ++i) for (const bool rev : {false, true}) for (const bool after : {true, false}) {
                HbLink L = links[i];
                L.rev = rev;
                if (grew || !(after ? endOf(c.links.back(), true).IsSame(endOf(L, false)) : endOf(L, true).IsSame(endOf(c.links.front(), false)))) continue;
                if (!(after ? runsSmoothly(wayAt(c.links.back(), true), wayAt(L, false)) : runsSmoothly(wayAt(L, true), wayAt(c.links.front(), false)))) return "it turns a sharp corner there";
                c.links.insert(after ? c.links.end() : c.links.begin(), L);
                links.erase(links.begin() + i);
                grew = true;
                c.closed = endOf(c.links.back(), true).IsSame(endOf(c.links.front(), false));
            }
        }
        for (HbLink& L : c.links) { L.name = L.base = name + (number ? "/s" + std::to_string(number) : ""); ++number; }
        chains.push_back(c);
    }
    const TopoDS_Shape was = shape;
    std::string why = hbRebuild(shape, faces, chains, {}, f.id, nullptr);
    if (why.empty()) why = hbCheckNew(was, shape);
    if (std::getenv("ANVIL_BLENDDEBUG")) std::printf("  %s over a face, %zu chain(s): %s\n", touches ? "full round" : "face fillet", chains.size(), why.empty() ? "ok" : why.c_str());
    return why;
}

// A face fillet or a full round.
std::string BlendBuilder::betweenFaces() {
    const bool full = f.blendType == 3; // tangent to both sides and to the face between
    const std::string what = full ? "a full round fillet" : "a face fillet";
    if (at) { issues.push_back({Issue::Warn, f.id + ": " + what + " isn't repeated by a pattern yet."}); return {}; }
    if (f.faceSet1.empty() || f.faceSet2.empty() || (full && f.faceSetCenter.empty())) { issues.push_back({Issue::Warn, f.id + (full ? ": pick both side faces and the center face of the full round." : ": pick the faces on both sides of the face fillet.")}); return {}; }
    if (faceOf(f.faceSet1[0]).IsNull() || faceOf(f.faceSet2[0]).IsNull() || (full && faceOf(f.faceSetCenter[0]).IsNull())) { issues.push_back({Issue::Warn, f.id + ": a face of " + (full ? "the full round" : "the face fillet") + " no longer exists."}); return {}; }
    std::vector<std::string> between = f.faceSetCenter;
    if (!full) {
        between.clear();
        auto in = [](const std::vector<std::string>& of, const std::string& r) { return std::find(of.begin(), of.end(), r) != of.end(); };
        Feature one = f; // the faces meet: the fillet of the edges between them
        one.blendType = 0;
        one.edges.clear();
        std::map<std::string, int> beside; // the faces that touch the first ones (1), the second ones (2)
        for (int k = 1; k <= e2f.Extent(); ++k) {
            if (e2f(k).Extent() != 2) continue;
            const std::string a = rootOf(e2f(k).First()), b = rootOf(e2f(k).Last());
            // A face at the end of both sides touches them too, but the ball runs along the edges of one that's between.
            double e0, e1; gp_Pnt E; gp_Vec T;
            const Handle(Geom_Curve) c = BRep_Tool::Curve(TopoDS::Edge(e2f.FindKey(k)), e0, e1);
            if (c.IsNull()) continue;
            c->D1((e0 + e1) / 2, E, T);
            const gp_Vec way = faceNormalAt(faceOf(f.faceSet1[0]), E).Crossed(faceNormalAt(faceOf(f.faceSet2[0]), E));
            if (std::abs(T.Dot(way)) <= T.Crossed(way).Magnitude()) continue;
            for (const auto& [x, y] : {std::make_pair(a, b), std::make_pair(b, a)}) {
                if (in(f.faceSet1, x) && in(f.faceSet2, y)) { bool have = false; for (const EdgeRef& e : one.edges) have |= e.a == x && e.b == y; if (!have) one.edges.push_back({x, y}); }
                if (in(f.faceSet1, x)) beside[y] |= 1;
                if (in(f.faceSet2, x)) beside[y] |= 2;
            }
        }
        if (!one.edges.empty()) return handBlend(one, scale, shape, faces, issues, nullptr, usedAt, narrow, stopped);
        for (const auto& [r, sides] : beside) if (sides == 3 && !in(f.faceSet1, r) && !in(f.faceSet2, r)) between.push_back(r);
        if (between.empty() && sheet) { // on two surface bodies: brought together first, those of the picked faces nearest each other
            TopoDS_Face near2[2];
            double least = 1e300;
            for (const FaceRec& a : faces) for (const FaceRec& b : faces) if (in(f.faceSet1, a.root) && in(f.faceSet2, b.root)) { BRepExtrema_DistShapeShape d(a.face, b.face); if (d.IsDone() && d.Value() < least) { least = d.Value(); near2[0] = a.face; near2[1] = b.face; one.edges = {{a.root, b.root}}; } }
            if (const std::string why = SheetsMeet(shape, faces, near2[0], near2[1], size).run(); !why.empty()) return f.id + ": the two faces couldn't be brought together: " + why + ".";
            // Every picked pair that meets now, the nearest first.
            TopTools_IndexedDataMapOfShapeListOfShape met;
            TopExp::MapShapesAndAncestors(shape, TopAbs_EDGE, TopAbs_FACE, met);
            for (int k = 1; k <= met.Extent(); ++k) {
                if (met(k).Extent() != 2) continue;
                const std::string a = rootOf(met(k).First()), b = rootOf(met(k).Last());
                for (const auto& [x, y] : {std::make_pair(a, b), std::make_pair(b, a)}) if (in(f.faceSet1, x) && in(f.faceSet2, y)) { bool have = false; for (const EdgeRef& e : one.edges) have |= e.a == x && e.b == y; if (!have) one.edges.push_back({x, y}); }
            }
            return handBlend(one, scale, shape, faces, issues, nullptr, usedAt, narrow, stopped);
        }
        if (between.empty()) return f.id + ": the two faces neither meet nor have one face between them that touches both.";
    }
    if (const std::string why = overFace(f.faceSet1, between, f.faceSet2, full, f.id + (full ? "/round" : "/face")); !why.empty()) return f.id + ": " + what + " couldn't be built: " + why + ".";
    if (f.narrowEnds && sheet && !full) issues.push_back({Issue::Warn, f.id + ": its open ends stay at full size. Rolling over a face between the two picked, it can't narrow to the corners yet."});
    return {};
}

bool BlendBuilder::isRidge(const TopoDS_Edge& e) {
    double a, b; gp_Pnt E; gp_Vec T;
    const Handle(Geom_Curve) c = BRep_Tool::Curve(e, a, b);
    if (c.IsNull()) return false;
    c->D1((a + b) / 2, E, T);
    const TopTools_ListOfShape& two = e2f.FindFromKey(e);
    return T.Magnitude() > 1e-300 && hbInwardAlong(TopoDS::Face(two.First()), e, (a + b) / 2, E, T.Normalized(), probe).Dot(faceNormalAt(TopoDS::Face(two.Last()), E)) < 0;
}

// The seam of two rounds tighter than the ball: from the edge it runs on from the ball can't go along it, it would have
// to come back. The blend ends on those rounds instead.
bool BlendBuilder::outruns(const TopoDS_Edge& edge, const TopoDS_Edge& seam, const TopoDS_Vertex& shared) {
    TopoDS_Vertex a, b;
    TopExp::Vertices(seam, a, b);
    const double r = f.radius * scale;
    const gp_Pnt tip = BRep_Tool::Pnt(a.IsSame(shared) ? b : a);
    const gp_Vec n1 = faceNormalAt(TopoDS::Face(e2f.FindFromKey(seam).First()), tip), n2 = faceNormalAt(TopoDS::Face(e2f.FindFromKey(seam).Last()), tip);
    if (a.IsSame(b) || n1.Magnitude() < 0.5 || n2.Magnitude() < 0.5 || !hbShrunk(kHbPi - n1.Angle(n2), r)) return false;
    if (!plainBall) return true; // only a ball of one size shrinks to the point where the two run on into one another: a chamfer, say, is as wide there as before
    double u0, u1; gp_Pnt E; gp_Vec T;
    const Handle(Geom_Curve) c = BRep_Tool::Curve(edge, u0, u1);
    const bool last = TopExp::LastVertex(edge).IsSame(shared);
    c->D1(last ? u1 : u0, E, T);
    if (T.Magnitude() < 1e-300) return false;
    T.Normalize();
    const TopoDS_Face F1 = TopoDS::Face(e2f.FindFromKey(edge).First()), F2 = TopoDS::Face(e2f.FindFromKey(edge).Last());
    bool cut = true;
    const HbSection at = hbEdgeSection(f, scale, E, T, F1, hbInwardAlong(F1, edge, last ? u1 : u0, E, T, probe), F2, hbInwardAlong(F2, edge, last ? u1 : u0, E, T, probe), r, r, cut);
    return at.ok && at.ball && gp_Vec(at.centre, tip.Translated((n1 + n2).Normalized() * (cut ? -r : r))).Dot(last ? T : -T) < -kHbSame;
}

// Edges running on smoothly from those picked, as far as the corner stays a ridge or a hollow: the ball rolls on one
// side of the walls, and where a boss overhangs its plate it can't pass from the hollow above to the rim below.
void BlendBuilder::spreadEdges() {
    if (!f.tangentPropagation || at) return;
    for (size_t i = 0; i < edges.size(); ++i)
        for (int k = 1; k <= e2f.Extent(); ++k) {
            const TopoDS_Edge cand = TopoDS::Edge(e2f.FindKey(k));
            if (e2f(k).Extent() != 2) continue;
            bool have = false;
            for (const BlendEdge& b : edges) if (b.edge.IsSame(cand)) have = true;
            if (have) continue;
            TopoDS_Vertex shared;
            for (TopExp_Explorer a(edges[i].edge, TopAbs_VERTEX); a.More() && shared.IsNull(); a.Next())
                for (TopExp_Explorer b(cand, TopAbs_VERTEX); b.More(); b.Next()) if (a.Current().IsSame(b.Current())) { shared = TopoDS::Vertex(a.Current()); break; }
            if (shared.IsNull()) continue;
            auto dirAt = [&](const TopoDS_Edge& e) { BRepAdaptor_Curve c(e); const gp_Pnt v = BRep_Tool::Pnt(shared); gp_Pnt q; gp_Vec d;
                                                    c.D1(c.Value(c.FirstParameter()).Distance(v) < c.Value(c.LastParameter()).Distance(v) ? c.FirstParameter() : c.LastParameter(), q, d); return d; };
            const gp_Vec da = dirAt(edges[i].edge), db = dirAt(cand);
            if (!runsSmoothly(da, db) && !runsSmoothly(da, db.Reversed())) continue;
            if (!sheet && isRidge(edges[i].edge) != isRidge(cand)) continue;
            if (outruns(edges[i].edge, cand, shared) || !hbWallsRunOn(e2f, shared, edges[i].edge, cand)) continue;
            edges.push_back({cand, rootOf(e2f(k).First()), rootOf(e2f(k).Last())});
        }
}

// Each edge's part of its chain: the edges running on smoothly from one another, just two at each point between. It
// starts where the first of them picked does.
void BlendBuilder::shareEdges() {
    shares.resize(edges.size());
    for (size_t i = 0; i < edges.size(); ++i) {
        edges[i].at = (int)i;
        shares[i].c = BRep_Tool::Curve(edges[i].edge, shares[i].o0, shares[i].o1);
        if (!shares[i].c.IsNull()) shares[i].length = HbShare::lengthOf(shares[i].c, shares[i].o0, shares[i].o1);
    }
    if (ps > 0 || pe > 0 || narrow || (f.kind == Kind::Fillet && f.blendType == 1)) {
        using Step = std::pair<int, bool>; // an edge, and whether it's run along backwards
        auto endOf = [&](const Step& at, bool stop) { TopoDS_Vertex a, b; TopExp::Vertices(TopoDS::Edge(edges[at.first].edge.Oriented(TopAbs_FORWARD)), a, b); return stop != at.second ? b : a; };
        auto along = [&](const Step& at, bool stop) { gp_Pnt p; gp_Vec d; const HbShare& h = shares[at.first]; h.c->D1(stop != at.second ? h.o1 : h.o0, p, d); return at.second ? d.Reversed() : d; };
        auto next = [&](const Step& at, Step& to) {
            const TopoDS_Vertex v = endOf(at, true);
            int found = 0;
            for (int o = 0; o < (int)edges.size(); ++o) for (bool rev : {false, true}) if (!shares[o].c.IsNull() && endOf({o, rev}, false).IsSame(v) && !(o == at.first && rev != at.second)) { ++found; to = {o, rev}; }
            if (found != 1) return false;
            return runsSmoothly(along(at, true), along(to, false));
        };
        std::vector<bool> used(edges.size(), false);
        for (int i = 0; i < (int)edges.size(); ++i) {
            if (used[i] || shares[i].c.IsNull()) continue;
            Step first{i, true}, to; // back to where it starts
            bool round = false;
            for (size_t guard = 0; guard <= edges.size() && !round && next(first, to); ++guard) { round = to.first == i; first = to; }
            std::vector<Step> chain{round ? Step{i, false} : Step{first.first, !first.second}};
            while (next(chain.back(), to) && to.first != chain[0].first) chain.push_back(to);
            double whole = 0, at = 0;
            bool back = false; // against the way of the first one picked
            for (const Step& c : chain) { whole += shares[c.first].length; back |= c.first == i && c.second; }
            for (const Step& c : chain) {
                HbShare& h = shares[c.first];
                used[c.first] = true;
                double a = at / whole, b = (at + h.length) / whole;
                at += h.length;
                if (back) { a = 1 - a; b = 1 - b; }
                h.from = c.second ? b : a;
                h.to = c.second ? a : b;
            }
        }
    }
}

double BlendBuilder::sizeAt(const HbShare& h, double u) { return (!h.law.empty() ? hbLawAt(h.law, false, h.at(u), h.piece) : f.kind == Kind::Fillet && f.blendType == 1 ? hbLaw(f, h.at(u), f.radius, h.piece) : f.radius) * scale; }

// Edges running on smoothly from one another through this one, in order, with whether each is run along backwards.
// Empty when they form a loop, branch, or meet at an angle: those are mitred.
std::vector<std::pair<const BlendEdge*, bool>> BlendBuilder::chainOf(const BlendEdge& be) {
    using Step = std::pair<const BlendEdge*, bool>;
    auto ends = [](const TopoDS_Edge& e, bool rev) { TopoDS_Vertex a, b; TopExp::Vertices(TopoDS::Edge(e.Oriented(TopAbs_FORWARD)), a, b); return rev ? std::make_pair(b, a) : std::make_pair(a, b); };
    auto dirAt = [](const TopoDS_Edge& e, bool rev, bool atEnd) { double f, l; const Handle(Geom_Curve) c = BRep_Tool::Curve(e, f, l); gp_Pnt p; gp_Vec d; c->D1(atEnd != rev ? l : f, p, d); return rev ? d.Reversed() : d; };
    auto next = [&](const Step& at, Step& to) { // 1: runs on, 0: ends there, -1: neither
        const TopoDS_Vertex v = ends(at.first->edge, at.second).second;
        int found = 0;
        for (const BlendEdge& o : edges) {
            if (o.edge.IsSame(at.first->edge)) continue;
            const auto [a, b] = ends(o.edge, false);
            if (!a.IsSame(v) && !b.IsSame(v)) continue;
            ++found;
            to = {&o, b.IsSame(v)};
        }
        if (found != 1) return found == 0 ? 0 : -1;
        if (!hbWallsRunOn(e2f, v, at.first->edge, to.first->edge)) return 0;
        return runsSmoothly(dirAt(at.first->edge, at.second, true), dirAt(to.first->edge, to.second, false)) ? 1 : -1;
    };
    Step first{&be, true}, to;
    for (size_t i = 0;; ++i) { // back to where it starts
        const int r = next(first, to);
        if (r < 0 || i > edges.size() || (r > 0 && to.first == &be)) return std::vector<Step>();
        if (r == 0) break;
        first = to;
    }
    std::vector<Step> chain{{first.first, !first.second}};
    for (;;) {
        const int r = next(chain.back(), to);
        if (r < 0) return {};
        if (r == 0) return chain;
        chain.push_back(to);
    }
}

// The section of a link held on the far edge of side s's wall, near w on it.
HbSection BlendBuilder::heldAt(const HbLink& L, int s, const TopoDS_Face& wall, const TopoDS_Face& other, const Handle(Geom_Curve)& rim, const gp_Pnt& E, const gp_Vec& T, double u, double& w, bool& cut) {
    HbSection sec = L.rollOn(E, T, u, cut, s ? other : wall, s ? wall : other);
    if (!sec.ok) return sec;
    const double r = sizeAt(L.share, u);
    const gp_Pnt b = sec.pieces[0]->Value(s ? sec.pieces[0]->FirstParameter() : sec.pieces[0]->LastParameter());
    sec.ok = hbHold(f, scale, E, T, rim, w, other, b, hbInwardAlong(L.own[!s], L.whole, u, E, T, probe), r, s == 0, sec);
    return sec;
}

// A link's section from what it's on: rolled between its two faces, or held on a wall's far edge.
void BlendBuilder::bindSection(HbLink& L) {
    L.sectionAt = [&, l = std::make_shared<HbLink>(L)](const gp_Pnt& E, const gp_Vec& T, double, double u, bool& cut) {
        if (l->heldOn < 0) return l->rollOn(E, T, u, cut, l->on[0], l->on[1]);
        double w = l->wa + (l->wb - l->wa) * (u - l->ua) / (l->ub - l->ua); // where to look from, past its ends too
        return heldAt(*l, l->heldOn, l->on[l->heldOn], l->on[!l->heldOn], l->rim, E, T, u, w, cut);
    };
}

// A link's section rolled between two faces, from its own edge on the part as it was. Each is worked out once: both sides
// and every pass ask about the same places.
void BlendBuilder::bindRoll(HbLink& L) {
    if (!L.share.law.empty()) L.closing = [&, edge = L.whole, Na = L.first[0], Nb = L.first[1], turned = L.turned](const gp_Pnt& E, const gp_Vec& T, double u) {
        // The same section on the walls' tangent planes, all of it drawn into E: its weights stay, so the arcs before it run smoothly into it.
        bool cut = true;
        HbSection s = hbEdgeSection(f, scale, E, T, BRepBuilderAPI_MakeFace(gp_Pln(E, gp_Dir(faceNormalAt(Na, E)))).Face(), hbInwardAlong(Na, edge, u, E, T, probe),
                                    BRepBuilderAPI_MakeFace(gp_Pln(E, gp_Dir(faceNormalAt(Nb, E)))).Face(), hbInwardAlong(Nb, edge, u, E, T, probe), f.radius * scale, (asymSize ? f.radius2 : f.radius) * scale, cut);
        Handle(Geom_BezierCurve) c = s.ok && s.pieces.size() == 1 ? Handle(Geom_BezierCurve)::DownCast(s.pieces[0]) : nullptr;
        if (c.IsNull()) return HbSection();
        if (turned) c->Reverse();
        for (int i = 1; i <= c->NbPoles(); ++i) c->SetPole(i, E, c->Weight(i));
        s.pieces = {c};
        s.middle = s.centre = E;
        s.pinch = true;
        return s;
    };
    struct Rolled { TopoDS_Face onA, onB; bool was; HbSection s; bool cut; }; // was: what cut came in as, which a section that fails leaves alone
    struct AllRolled { std::map<std::array<double, 7>, std::vector<Rolled>> at; std::mutex shared; };
    auto rolled = std::make_shared<AllRolled>();
    L.rollOn = [&, rolled, edge = L.whole, Na = L.first[0], Nb = L.first[1], turned = L.turned, share = L.share](const gp_Pnt& E0, const gp_Vec& T, double u, bool& cut, const TopoDS_Face& onA, const TopoDS_Face& onB) {
        const double r = sizeAt(share, u);
        if (!(r > 0)) return HbSection(); // a law run on past its end
        auto sameWall = [](const TopoDS_Face& a, const TopoDS_Face& b) { return a.Orientation() == b.Orientation() && sameSurface(a, b); };
        std::unique_lock hold(rolled->shared);
        std::vector<Rolled>& here = rolled->at[{E0.X(), E0.Y(), E0.Z(), T.X(), T.Y(), T.Z(), u}];
        for (const Rolled& k : here) if (k.was == cut && sameWall(k.onA, onA) && sameWall(k.onB, onB)) { cut = k.cut; return k.s; }
        hold.unlock();
        const bool was = cut;
        const gp_Pnt E = share.law.empty() ? E0 : hbTrueCorner(Na, Nb, E0, T);
        LastFeet own; // each search for a wall's nearest point starts from the edge's own place on it
        for (const TopoDS_Face& F : {Na, Nb}) {
            double e0, e1;
            const Handle(Geom2d_Curve) on = BRep_Tool::CurveOnSurface(edge, F, e0, e1);
            if (on.IsNull()) continue;
            const gp_Pnt2d q = on->Value(std::clamp(u, std::min(e0, e1), std::max(e0, e1)));
            TopLoc_Location at;
            const Handle(Geom_Surface) S = BRep_Tool::Surface(F, at);
            own.feet.push_back({S, at, q.X(), q.Y()});
        }
        const gp_Vec inA = hbInwardAlong(Na, edge, u, E, T, probe);
        const bool ridge = inA.Dot(faceNormalAt(Nb, E)) < 0;
        Feature smaller;
        const bool resized = !share.law.empty() && f.profile == 2; // its middle's radius shrinks with it
        if (resized) { smaller = f; smaller.conicRadius *= r / (f.radius * scale); }
        HbSection s = hbEdgeSection(resized ? smaller : f, scale, E, T, turned ? onB : onA, inA, turned ? onA : onB, hbInwardAlong(Nb, edge, u, E, T, probe), r, asymSize ? f.radius2 * scale * (share.law.empty() ? 1 : r / (f.radius * scale)) : r, cut, false, &ridge);
        if (turned) { std::reverse(s.pieces.begin(), s.pieces.end()); for (Handle(Geom_Curve)& p : s.pieces) p = p->Reversed(); if (s.on) std::swap((*s.on)[0], (*s.on)[1]); }
        if (!share.law.empty() && s.ok) { // back onto the edge, the more the narrower it is: it ends in the edge's own end
            const gp_Vec by = gp_Vec(E, E0) * (1 - r / (f.radius * scale));
            for (Handle(Geom_Curve)& p : s.pieces) p = Handle(Geom_Curve)::DownCast(p->Translated(by));
            s.middle.Translate(by);
            s.centre.Translate(by);
            s.on.reset();
        }
        hold.lock();
        here.push_back({onA, onB, was, s, cut});
        return s;
    };
}

// A chain's edges on the part as it is now (an earlier edge may have rebuilt their faces). The first of them picked says
// which side of the chain the first size is on: the kernel lists the faces of an edge that joined in either way round.
std::string BlendBuilder::linksOf(const std::vector<std::pair<const BlendEdge*, bool>>& chain, std::vector<HbLink>& links) {
    TopTools_IndexedDataMapOfShapeListOfShape now;
    TopExp::MapShapesAndAncestors(shape, TopAbs_EDGE, TopAbs_FACE, now);
    int lead = -1;
    for (const auto& [b, rev] : chain) {
        if (!now.Contains(b->edge) || now.FindFromKey(b->edge).Extent() != 2) return "the edge is gone";
        TopoDS_Face Na = TopoDS::Face(now.FindFromKey(b->edge).First()), Nb = TopoDS::Face(now.FindFromKey(b->edge).Last());
        if (!b->first.empty() && rootOf(Nb) == b->first) std::swap(Na, Nb);
        if (f.flipSide) std::swap(Na, Nb);
        const TopoDS_Edge edge = b->edge;
        HbLink L;
        L.edge = edge;
        L.rev = rev;
        L.spine = hbUnbent(edge, L.s0, L.s1);
        L.name = L.base = f.id + "/" + edgeKey(rootOf(Na), rootOf(Nb));
        L.straight = BRepAdaptor_Curve(edge).GetType() == GeomAbs_Line && BRepAdaptor_Surface(Na).GetType() == GeomAbs_Plane &&
                     BRepAdaptor_Surface(Nb).GetType() == GeomAbs_Plane && !(f.kind == Kind::Fillet && f.blendType == 1);
        bool turned = false; // the chain's side a is this edge's second face
        if (!links.empty()) {
            auto inward = [&](const TopoDS_Edge& e, const TopoDS_Face& F, bool atEnd) {
                double e0, e1; gp_Pnt E; gp_Vec T;
                const Handle(Geom_Curve) c = BRep_Tool::Curve(e, e0, e1);
                const double u = atEnd ? e1 : e0;
                c->D1(u, E, T);
                return hbInwardAlong(F, e, u, E, T.Normalized(), probe);
            };
            const gp_Vec before = inward(links.back().edge, links.back().Fa, !links.back().rev);
            turned = before.Dot(inward(edge, Nb, rev)) > before.Dot(inward(edge, Na, rev));
        }
        L.whole = edge;
        L.Fa = L.own[0] = L.on[0] = turned ? Nb : Na;
        L.Fb = L.own[1] = L.on[1] = turned ? Na : Nb;
        L.first[0] = Na;
        L.first[1] = Nb;
        L.turned = turned;
        if (b->at >= 0) L.share = shares[b->at];
        else if (f.kind == Kind::Fillet && f.blendType == 1) return "an edge another blend left has no size of its own";
        links.push_back(L);
        if (b->at >= 0 && (lead < 0 || b->at < chain[lead].first->at)) lead = (int)links.size() - 1;
    }
    for (HbLink& L : links) {
        if (lead >= 0 && L.turned != links[lead].turned) { std::swap(L.first[0], L.first[1]); L.turned = !L.turned; }
        bindRoll(L);
        bindSection(L);
    }
    return {};
}

// The far border of a chain's walls on side s: every edge round them that turns onto another face, but for the
// chain itself and the walls' sides (the borders at the chain's two ends and those running on smoothly from them, as
// a floor that starts to rise: the blend's end is trimmed there).
std::vector<BlendBuilder::Rim> BlendBuilder::rimsOf(const std::vector<HbLink>& links, int s, bool smoothToo) {
    TopTools_IndexedDataMapOfShapeListOfShape now;
    TopExp::MapShapesAndAncestors(shape, TopAbs_EDGE, TopAbs_FACE, now);
    TopTools_IndexedMapOfShape walls;
    for (const HbLink& L : links) walls.Add(s ? L.Fb : L.Fa);
    std::vector<Rim> border;
    for (int i = 1; i <= walls.Extent(); ++i)
        for (TopExp_Explorer x(walls(i), TopAbs_EDGE); x.More(); x.Next()) {
            const TopoDS_Edge e = TopoDS::Edge(x.Current());
            if (BRep_Tool::Degenerated(e) || !now.Contains(e) || now.FindFromKey(e).Extent() != 2) continue;
            bool own = false;
            for (const HbLink& L : links) own |= L.edge.IsSame(e);
            const TopoDS_Face A = TopoDS::Face(now.FindFromKey(e).First()), G = A.IsSame(walls(i)) ? TopoDS::Face(now.FindFromKey(e).Last()) : A;
            if (own || walls.Contains(G)) continue;
            Rim r{e, TopoDS::Face(walls(i)), G, nullptr};
            r.c = BRep_Tool::Curve(e, r.w0, r.w1);
            if (!r.c.IsNull()) border.push_back(r);
        }
    TopTools_MapOfShape isSide;
    std::vector<TopoDS_Edge> sides;
    for (const HbLink& L : links) for (const Rim& r : border) { TopoDS_Vertex v; if (TopExp::CommonVertex(L.edge, r.e, v) && isSide.Add(r.e)) sides.push_back(r.e); }
    for (size_t i = 0; i < sides.size(); ++i)
        for (const Rim& r : border) {
            TopoDS_Vertex v;
            if (isSide.Contains(r.e) || !TopExp::CommonVertex(sides[i], r.e, v)) continue;
            auto from = [&](const TopoDS_Edge& of) { double f0, l0; gp_Pnt q; gp_Vec d; const Handle(Geom_Curve) c = BRep_Tool::Curve(of, f0, l0); const bool start = TopExp::FirstVertex(of).IsSame(v); c->D1(start ? f0 : l0, q, d); return start ? d : d.Reversed(); };
            const gp_Vec d0 = from(sides[i]).Reversed(), d1 = from(r.e);
            if (runsSmoothly(d0, d1)) { isSide.Add(r.e); sides.push_back(r.e); }
        }
    std::vector<Rim> out;
    for (const Rim& r : border) {
        if (isSide.Contains(r.e)) continue;
        if (smoothToo || !smoothAt(r.of, r.beyond, r.c->Value((r.w0 + r.w1) / 2))) out.push_back(r); // else the contact runs on there
    }
    return out;
}

// How far a hollow's contact (or a ridge's) goes past that border at u (below 0: not that far), and where the border is there.
// False when the border isn't across from u.
bool BlendBuilder::pastRim(const HbLink& L, const TopoDS_Face& onA, const TopoDS_Face& onB, int s, const std::vector<Rim>& rims, double u, int& rim, double& w, double& past, bool ridge, Handle(Geom_Curve)* across) {
    double e0, e1;
    const Handle(Geom_Curve) curve = BRep_Tool::Curve(L.edge, e0, e1);
    gp_Pnt E; gp_Vec T;
    curve->D1(u, E, T);
    if (T.Magnitude() < 1e-300) return false;
    T.Normalize();
    bool cut = true;
    const HbSection sec = L.rollOn(E, T, u, cut, onA, onB);
    if (!sec.ok || cut != ridge || sec.pieces.size() != 1) return false;
    const gp_Vec in = hbInwardAlong(s ? L.Fb : L.Fa, L.edge, u, E, T, probe);
    double best = 1e300;
    rim = -1;
    for (int near2 = 0; near2 < 2 && rim < 0; ++near2) for (size_t i = 0; i < rims.size(); ++i) { // the second time those ending a tolerance short of the plane
        const Rim& r = rims[i];
        std::vector<double> ats;
        if (!near2) { if (!hbFurther(r.c, E, best)) ats = hbCrossings(r.c, r.w0, r.w1, E, T); }
        else for (double at : {r.w0, r.w1}) if (std::abs(gp_Vec(E, r.c->Value(at)).Dot(T)) <= hbReach(r.e) && hbCross(r.c, E, T, at)) ats.push_back(at);
        for (double at : ats) {
            const double up = gp_Vec(E, r.c->Value(at)).Dot(in);
            const double away = E.Distance(r.c->Value(at));
            if (up <= kHbSame || away >= best) continue;
            best = away;
            rim = (int)i;
            w = at;
        }
    }
    if (rim < 0) return false;
    // The section may lean, so its contact isn't beside the border its plane crosses: then the one on its own wall that it is beside.
    const gp_Pnt own = sec.pieces[0]->Value(s ? sec.pieces[0]->LastParameter() : sec.pieces[0]->FirstParameter());
    // The border's point nearest q. From where the plane crosses it, the search can go to the far side of a circle: an end that's nearer than what it found starts it again.
    auto nearest = [&](const Rim& r, const gp_Pnt& q, double& at) {
        if (!hbSquareTo(r.c, q, at)) return false;
        if (ridge) for (double end : {r.w0, r.w1}) if (q.Distance(r.c->Value(end)) < q.Distance(r.c->Value(at)) - kHbSame) if (double b = end; hbSquareTo(r.c, q, b) && q.Distance(r.c->Value(b)) < q.Distance(r.c->Value(at))) at = b;
        return true;
    };
    auto beside = [&](const Rim& r, double& at) { // its ends included, as accurate as it is: with two equal rounds side by side it's right at one
        return nearest(r, own, at) && ((at >= r.w0 && at <= r.w1) || r.c->Value(at).Distance(r.c->Value(std::clamp(at, r.w0, r.w1))) <= hbReach(r.e));
    };
    if (double at = w; ridge && !(beside(rims[rim], at) && at >= rims[rim].w0 && at <= rims[rim].w1)) { // beside it only within what it says it's accurate to: another may really be
        // Only one that's nearer than the crossed one: round a face's corner the contact is beside neither edge there, but still beside the face's other side.
        double least = own.Distance(rims[rim].c->Value(std::clamp(at, rims[rim].w0, rims[rim].w1)));
        for (size_t i = 0; i < rims.size(); ++i) {
            if (!sameSurface(rims[i].of, s ? onB : onA) || hbFurther(rims[i].c, own, least)) continue;
            GeomAPI_ProjectPointOnCurve pr(own, rims[i].c, rims[i].w0, rims[i].w1);
            if (pr.NbPoints() == 0) continue;
            double b = pr.LowerDistanceParameter();
            if (!beside(rims[i], b) || pr.LowerDistance() >= least) continue;
            gp_Pnt at0; gp_Vec run;
            rims[i].c->D1(b, at0, run);
            // The section passes over it only if the edge is on its inner side: not the wall's own end, when both are beyond that.
            if (run.Magnitude() < 1e-300 || gp_Vec(at0, E).Dot(hbInwardAlong(rims[i].of, rims[i].e, b, at0, run.Normalized(), probe)) <= 0) continue;
            least = pr.LowerDistance();
            rim = (int)i;
            w = b;
        }
    }
    HbSection real = sec; // on the wall that border is of: the one the contact is on when it gets there
    if (!sameSurface(rims[rim].of, s ? onB : onA)) {
        bool c2 = true;
        HbSection on = L.rollOn(E, T, u, c2, s ? onA : rims[rim].of, s ? rims[rim].of : onB);
        if (on.ok && on.pieces.size() == 1) real = on;
    }
    if (across) *across = real.pieces[0];
    const gp_Pnt q = real.pieces[0]->Value(s ? real.pieces[0]->LastParameter() : real.pieces[0]->FirstParameter());
    if (!nearest(rims[rim], q, w)) return false; // the border's point nearest the contact
    gp_Pnt p; gp_Vec along;
    rims[rim].c->D1(w, p, along);
    if (along.Magnitude() < 1e-300) return false;
    past = -gp_Vec(p, q).Dot(hbInwardAlong(rims[rim].of, rims[rim].e, w, p, along.Normalized(), probe));
    // A notch's border, seen from its far side: back on the wall, so it came over another border on the way, which is nearer to it than this one.
    // (Asked alone, whether it's on the wall is only as sure as the edges say they are: 1 um past one that says 5, near its corner, it said yes.)
    if (past > kHbSame && stateOn(rims[rim].of, q, real.on ? &(*real.on)[s] : nullptr) != TopAbs_OUT) {
        // Or it never left: further from every border than one may really be off. (Round a torus this border can be measured much nearer than the contact really is to any.)
        if (const double away = nearestOnBorder(rims[rim].of, q).away; away < past - kHbSame || away > kHbLoose) past = -past;
    }
    return true;
}

// How far back from its end a chain has to start narrowing to a size for both contacts to stay on the sheet: the shortest smooth law
// that keeps under all the room there is (roomAt). 0: any does.
static double hbNarrowBy(const std::vector<std::pair<double, double>>& room, double size) {
    auto from = [&](double back, double fits) {
        double k0 = 0, k1 = 1; // where the law has that size
        for (int j = 0; j < 60; ++j) { const double x = (k0 + k1) / 2; (hbLawAt({{0, 0}, {1, 1}}, false, x, 0) <= fits / size ? k0 : k1) = x; }
        return k1 > 0 ? back / k1 : 0;
    };
    double least = 0;
    size_t top = 0;
    for (size_t i = 0; i < room.size(); ++i) if (room[i].second < size) if (const double d = from(room[i].first, room[i].second); d > least) { least = d; top = i; }
    for (size_t i = top > 0 ? top - 1 : 0; i <= top && i + 1 < room.size(); ++i) { // the law touches the border between two of those places
        const auto &a = room[i], &b = room[i + 1];
        if (!(b.first > a.first) || a.second >= size || b.second >= size) continue; // the other wall's come next
        auto at = [&](double x) { return from(a.first + (b.first - a.first) * x, a.second + (b.second - a.second) * x); };
        double lo = 0, hi = 1;
        for (int j = 0; j < 60; ++j) { const double x = lo + (hi - lo) / 3, y = hi - (hi - lo) / 3; (at(x) < at(y) ? lo : hi) = at(x) < at(y) ? x : y; }
        least = std::max(least, at((lo + hi) / 2));
    }
    return least;
}

// The room a chain has at its end e: at places along the walls' borders from there, how far back along the chain that is, and the part
// of the full size whose contacts stay on the sheet there. Up to where all of it does.
std::vector<std::pair<double, double>> BlendBuilder::roomAt(const HbChain& c, int e, int from, double whole) {
    TopTools_IndexedDataMapOfShapeListOfShape now;
    TopExp::MapShapesAndAncestors(shape, TopAbs_EDGE, TopAbs_FACE, now);
    const int n = (int)c.links.size();
    const HbLink& End = e ? c.links.back() : c.links.front();
    TopoDS_Vertex g[2];
    TopExp::Vertices(TopoDS::Edge(End.edge.Oriented(TopAbs_FORWARD)), g[0], g[1]);
    const TopoDS_Vertex tip = g[(e == 1) != End.rev];
    const HbOpening open = hbOpeningAt(now, End, e == 1);
    std::vector<std::pair<double, double>> all;
    for (int s = 0; s < 2; ++s) {
        TopoDS_Vertex next = tip;
        bool fits = false; // its full size does from there on
        for (const TopoDS_Edge& b : open.border[s]) {
          double f0, l0;
          const Handle(Geom_Curve) bc = BRep_Tool::Curve(b, f0, l0);
          TopExp::Vertices(TopoDS::Edge(b.Oriented(TopAbs_FORWARD)), g[0], g[1]);
          if (next.IsSame(g[1])) std::swap(f0, l0); // out from that end
          next = g[next.IsSame(g[0])];
          for (int i = 0; i <= 64 && !fits; ++i) {
            const gp_Pnt Q = bc->Value(f0 + (l0 - f0) * i * i / 4096); // closer together near the corner
            for (int k = 0; k < n; ++k) { // the edge it's across from
                HbLink L = c.links[e ? n - 1 - k : k];
                double e0, e1;
                const Handle(Geom_Curve) curve = BRep_Tool::Curve(L.edge, e0, e1);
                double u = (e0 + e1) / 2;
                if (!hbSquareTo(curve, Q, u) || u <= e0 || u >= e1) continue;
                gp_Pnt E; gp_Vec T;
                curve->D1(u, E, T);
                T.Normalize();
                const double room = E.Distance(Q);
                if (room <= hbReach(L.edge) + BRep_Tool::Tolerance(b)) break; // the border and the edge are one line there, as far as they're known
                auto reach = [&](double part) { // the contact's distance from the edge at that part of the full size
                    L.share.law = {{0, f.radius * part}, {1, f.radius * part}};
                    L.share.piece = 0;
                    bindRoll(L);
                    bool cut = true;
                    const HbSection sec = L.rollOn(E, T, u, cut, L.Fa, L.Fb);
                    return !sec.ok ? 1e300 : E.Distance(sec.pieces[0]->Value(s ? sec.pieces[0]->LastParameter() : sec.pieces[0]->FirstParameter()));
                };
                if (reach(1) <= room) { fits = true; break; }
                double lo = 0, hi = 1;
                for (int j = 0; j < 40; ++j) { const double x = (lo + hi) / 2; (reach(x) <= room ? lo : hi) = x; }
                const double at = L.share.at(u);
                all.push_back({whole * (from ? 1 - at : at), lo});
                break;
            }
          }
        }
    }
    return all;
}

// The sizes along a chain that narrows to an end: from nothing there to its full size. Empty where it doesn't.
std::vector<std::pair<double, double>> BlendBuilder::narrowLaw(HbChain& c, std::string& why) {
    std::vector<std::pair<double, double>> own;
    if (!narrow || c.closed) return own;
    double run[2] = {0, 0}, least[2] = {0, 0}, whole = 0; // by its share: from 0, from 1
    int at[2] = {0, 0};
    std::vector<std::pair<double, double>> room[2];
    for (int e = 0; e < 2; ++e) for (const auto& [p, back] : narrow->ends) if (p.Distance(c.tip(e)) <= kHbSame) {
        const HbLink& L = e ? c.links.back() : c.links.front();
        double e0, e1;
        BRep_Tool::Range(L.edge, e0, e1);
        whole = L.share.length / std::abs(L.share.to - L.share.from);
        const int from = L.share.at((e == 1) != L.rev ? e1 : e0) > 0.5;
        room[from] = roomAt(c, e, from, whole);
        least[from] = hbNarrowBy(room[from], 1) / whole;
        run[from] = std::max(1.25 * least[from], back / whole); // from no further than that it would touch the border on the way
        at[from] = 1;
        c.pinch[e] = c.narrows[e] = true;
    }
    if (const double both = run[0] + run[1]; both > 1) { // no room for a full-size part: they meet
        const double spare = 1 - least[0] - least[1]; // shared as each asked for more than it needs
        if (spare <= 0) {
            why = "there's no room for its open ends to narrow to their corners";
            double lo = 0, hi = 1; // the part of the size there's room for
            for (int j = 0; j < 40; ++j) { const double x = (lo + hi) / 2; (hbNarrowBy(room[0], x) + hbNarrowBy(room[1], x) < whole ? lo : hi) = x; }
            char most[64] = "";
            if (!uneven()) std::snprintf(most, sizeof most, "; the most that fits is %.6g", std::floor(f.radius * lo * 1e4) / 1e4);
            why += most;
            return {};
        }
        const double first = at[1] ? least[0] + (run[0] - least[0]) * spare / (both - least[0] - least[1]) : 1;
        run[0] = first;
        run[1] = 1 - first;
    }
    if (at[0] || at[1]) {
        own.push_back({0, at[0] ? 0 : f.radius});
        if (at[0] && run[0] < 1) own.push_back({run[0], f.radius});
        if (at[1] && run[1] < 1 && 1 - run[1] > own.back().first + 1e-9) own.push_back({1 - run[1], f.radius});
        own.push_back({1, at[1] ? 0 : f.radius});
    }
    return own;
}

// A chain cut where its size's law changes, one blend face to each stretch, and where a blend on part of it starts and
// stops: what's outside is left alone.
std::string BlendBuilder::shareOut(HbChain& c) {
    std::string tight;
    const std::vector<std::pair<double, double>> own = narrowLaw(c, tight);
    if (!tight.empty()) return tight;
    const bool varies = !own.empty() || (f.kind == Kind::Fillet && f.blendType == 1);
    if (!varies && ps <= 0 && pe <= 0) return {};
    std::vector<double> stops;
    const std::vector<std::pair<double, double>> law = !own.empty() ? own : varies ? hbSizes(f) : std::vector<std::pair<double, double>>();
    for (size_t i = 1; i + 1 < law.size(); ++i) stops.push_back(law[i].first);
    if (ps > 0) stops.push_back(ps);
    if (pe > 0) stops.push_back(1 - pe);
    if (varies && c.closed && ps <= 0 && pe <= 0 && law.front().second != law.back().second) return "the edges run round into themselves, so its size has to end as it starts";
    std::vector<std::vector<double>> cuts(c.links.size()); // each link's, in its edge's parameter, with its ends
    std::vector<std::pair<TopoDS_Edge, std::vector<double>>> cutAt;
    for (size_t k = 0; k < c.links.size(); ++k) {
        const HbLink& L = c.links[k];
        double e0, e1;
        const Handle(Geom_Curve) curve = BRep_Tool::Curve(L.edge, e0, e1);
        const double a = L.share.at(e0), b = L.share.at(e1), slack = hbReach(L.edge);
        for (const double x : stops) {
            if ((x - a) * (x - b) >= 0) continue;
            double lo = e0, hi = e1;
            for (int i = 0; i < 80; ++i) { const double u = (lo + hi) / 2; ((L.share.at(u) < x) == (a < b) ? lo : hi) = u; }
            if (curve->Value(lo).Distance(curve->Value(e0)) > slack && curve->Value(lo).Distance(curve->Value(e1)) > slack) cuts[k].push_back(lo);
        }
        std::sort(cuts[k].begin(), cuts[k].end());
        if (!cuts[k].empty()) cutAt.push_back({L.edge, cuts[k]});
        cuts[k].insert(cuts[k].begin(), e0);
        cuts[k].push_back(e1);
    }
    const std::vector<FaceRec> was = faces;
    std::vector<std::vector<TopoDS_Edge>> pieces;
    if (!cutAt.empty() && !hbSplitEdges(shape, faces, cutAt, pieces)) return "an edge couldn't be cut where the blend's size changes or it stops";
    for (size_t i = 0; i < cutAt.size(); ++i) splitLog.push_back({cutAt[i].first, pieces[i]});
    std::vector<HbLink> out;
    bool lost = false; // since the last one kept
    for (const HbLink& whole : c.links) {
        const size_t k = &whole - c.links.data(), m = cuts[k].size() - 1;
        for (size_t j = 0; j < m; ++j) {
            const size_t i = whole.rev ? m - 1 - j : j;
            HbLink L = whole;
            if (m > 1) for (size_t x = 0; x < cutAt.size(); ++x) if (cutAt[x].first.IsSame(whole.edge)) L.edge = pieces[x][i];
            const double middle = L.share.at((cuts[k][i] + cuts[k][i + 1]) / 2);
            if (middle < ps || middle > 1 - pe) { (out.empty() ? c.cut[0] : lost) = true; continue; }
            if (!L.spine.IsNull()) { if (i > 0) L.s0 = cuts[k][i]; if (i + 1 < m) L.s1 = cuts[k][i + 1]; }
            for (int p = 0; p + 1 < (int)law.size(); ++p) if (middle >= law[p].first) L.share.piece = p;
            L.share.law = own;
            if (!own.empty() && own[L.share.piece].second != own[L.share.piece + 1].second) L.straight = false;
            for (TopoDS_Face* F : {&L.Fa, &L.Fb, &L.own[0], &L.own[1], &L.on[0], &L.on[1]}) for (size_t x = 0; x < was.size(); ++x) if (was[x].face.IsSame(*F)) { *F = faces[x].face; break; }
            L.name = L.base + (i ? "/s" + std::to_string(i) : "");
            bindRoll(L);
            bindSection(L);
            out.push_back(L);
        }
    }
    if (out.empty()) return "nothing is left of it between where it starts and stops";
    c.cut[1] = lost;
    if (c.closed && (c.cut[0] || c.cut[1])) { c.closed = false; c.cut[0] = c.cut[1] = true; }
    for (int e = 0; e < 2; ++e) if (c.cut[e]) c.pinch[e] = false;
    c.links = out;
    return {};
}

// A ridge's blend too large for its wall, where the next face turns away: it takes the wall whole and ends on that
// face, where the two really meet. Each section is cut there, so the rebuild has its contact on that face. The chain is
// cut where the contact passes the wall's edge, and where it goes from one face beyond to the next. A boolean can't: just
// past the edge the blend and the wall are one surface to it, and it joined their ends across the gap (an 8.008 mm
// round on an 8 mm wall came out up to 9 um off, with no warning).
// Where the contacts of one side run off their walls onto the faces beyond: the section ends on those there, and an edge is cut where
// that starts.
class BlendBuilder::BeyondWall {
public:
    BeyondWall(BlendBuilder& build, HbChain& c, const Beside& beside, int s, bool growing) : build(build), c(c), links(c.links), beside(beside), s(s), growing(growing) {}
    std::string run() {
        findRims();
        if (rims.empty()) return {};
        findParts();
        endWhereItRunsOff();
        startWhereItComesOn();
        if (!any) { hbAlongEach(links.size(), [&](size_t k) { links[k].level[s] = levelWith(links[k], parts[k][0]); }); return {}; }
        for (const HbLink& L : links) if (L.heldOn >= 0) return "a contact is past its wall's far edge on one side and held on the other";
        if (const std::string why = cutEdges(); !why.empty()) return why;
        newLinks();
        return {};
    }

private:
    // The face beyond its section ends on at u; none where it ends on its wall. past: how far it passes the wall's edge, border: which edge that is.
    int findBeyond(const HbLink& L, double u, double& past, bool& grows, int& rim) {
        double w = 0;
        Handle(Geom_Curve) arc;
        if (!build.pastRim(L, L.on[0], L.on[1], s, rims, u, rim, w, past, true, &arc)) { past = -1e300; rim = -1; return -1; }
        const gp_Pnt m = arc->Value(s ? arc->LastParameter() : arc->FirstParameter());
        gp_Pnt p;
        const gp_Vec n = faceNormalAt(next[rim], m, &p);
        HbSection whole;
        whole.ok = true;
        whole.pieces = {arc};
        if (past > 0 && gp_Vec(p, m).Dot(n) <= 0) { // it stands out from the wall: the blend comes out of it, or it's too large
            if (!hbEndOn(whole, next[rim], s, true).ok) { past = -1e300; return -1; }
            grows = true;
            const int on = hbSideOf(next, rim, now, build.probe, [](const TopoDS_Shape&) { return false; }, [&](int i, gp_Pnt& p) {
                const HbSection sec = hbEndOn(whole, next[i], s, true);
                if (sec.ok) p = sec.pieces[0]->Value(s ? sec.pieces[0]->LastParameter() : sec.pieces[0]->FirstParameter());
                return sec.ok;
            });
            return on < 0 ? rim : on;
        }
        Bnd_Box around; // the section lies within its poles: it can't end on a face that's clear of them
        if (past > kHbSame) BndLib_Add3dCurve::Add(GeomAdaptor_Curve(arc), kHbSame, around);
        for (size_t i = 0; past > kHbSame && i < next.size(); ++i) { // the one it really meets, which may not be the one across that border
            if (next[i].IsSame(next[rim]) || room[i].IsOut(around)) continue;
            const HbSection sec = hbEndOn(whole, next[i], s);
            if (sec.ok && stateOn(next[i], sec.pieces[0]->Value(s ? sec.pieces[0]->LastParameter() : sec.pieces[0]->FirstParameter())) == TopAbs_IN) return (int)i;
        }
        return rim;
    }
    BeyondAsked::Link& askedOf(const HbLink& L) {
        for (BeyondAsked::Link& k : known->links) if (k.edge.IsSame(L.edge) && k.on[0].IsSame(L.on[0]) && k.on[1].IsSame(L.on[1]) && k.walls[0].IsSame(L.Fa) && k.walls[1].IsSame(L.Fb)) return k;
        return known->links.emplace_back(BeyondAsked::Link{L.edge, {L.on[0], L.on[1]}, {L.Fa, L.Fb}, {}});
    }
    int beyondAt(const HbLink& L, double u, double& past, bool* grows = nullptr, int* border = nullptr) {
        const auto [it, fresh] = askedOf(L).at.try_emplace(u);
        Beyond& b = it->second;
        if (fresh) b.face = findBeyond(L, u, b.past, b.grows, b.border);
        past = b.past;
        if (grows && b.grows) *grows = true;
        if (border) *border = b.border;
        return b.face;
    }
    static constexpr int kPlaces = 32; // along an edge, looked at first
    struct Part { double a, b; TopoDS_Face past; bool grows = false, none = false, grew = false; TopoDS_Edge level; }; // none: its section ends on nothing there; grew: the face beyond stands out from the wall somewhere along it; level: the border it runs level with
    bool onWall(const HbLink& L, double u) {
        gp_Pnt q, E;
        if (!contactAt(L, s, u, q, E)) return false;
        for (const auto& [F, box] : on) if (!box.IsOut(q) && stateOn(F, q) != TopAbs_OUT) return true;
        return false;
    }
    // The border a stretch on its wall is level with all along, neither short of it nor past it.
    TopoDS_Edge levelWith(const HbLink& L, const Part& p) {
        int g = -1;
        for (int i = 1; i < 16 && p.past.IsNull(); ++i) {
            double past; int at = -1;
            if (beyondAt(L, p.a + (p.b - p.a) * i / 16, past, nullptr, &at) < 0 || std::abs(past) > kHbSame || (g >= 0 && at != g)) return TopoDS_Edge();
            g = at;
        }
        return g < 0 ? TopoDS_Edge() : rims[g].e;
    }
    void faceNow(TopoDS_Face& F) { for (size_t i = 0; i < was.size() && !F.IsNull(); ++i) if (was[i].face.IsSame(F)) { F = build.faces[i].face; return; } } // as it is since the cuts
    BlendBuilder& build;
    HbChain& c;
    std::vector<HbLink>& links;
    const Beside beside;
    const int s;
    const bool growing; // only onto faces that stand out from the wall
    TopTools_IndexedDataMapOfShapeListOfShape now;
    std::vector<HbLink> reach;
    std::vector<Rim> rims;
    std::vector<TopoDS_Face> next; // the faces beyond those borders
    std::vector<Bnd_Box> room;     // and the room each takes up
    std::shared_ptr<BeyondAsked> known; // each place is worked out once
    std::vector<std::vector<Part>> parts; // of each link
    bool any = false, cuts = false;       // whether one is on a face beyond; whether an edge is cut
    std::vector<std::pair<TopoDS_Face, Bnd_Box>> on; // the walls, and the room each takes up
    std::vector<FaceRec> was;
    std::vector<std::pair<TopoDS_Edge, std::vector<double>>> cutAt;
    std::vector<std::vector<TopoDS_Edge>> pieces;

    void findRims() {
        TopExp::MapShapesAndAncestors(build.shape, TopAbs_EDGE, TopAbs_FACE, now);
        reach = links; // with the faces the contact is on, where they run on smoothly from the walls
        for (const HbLink& L : links) if (!L.on[s].IsSame(s ? L.Fb : L.Fa)) { reach.push_back(L); (s ? reach.back().Fb : reach.back().Fa) = L.on[s]; }
        rims = build.rimsOf(reach, s, true); // a face running on smoothly that no ball touches with the other wall (a round from the wall's other end) ends the blend too
        for (const Rim& r : rims) { next.push_back(r.beyond); room.push_back({}); BRepBndLib::Add(r.beyond, room.back()); }
        auto alike = [](const Rim& a, const Rim& b) { return a.e.IsSame(b.e) && a.of.IsSame(b.of) && a.beyond.IsSame(b.beyond); };
        for (const auto& k : build.beyondAsked) if (k->s == s && k->shape.IsSame(build.shape) && std::equal(k->rims.begin(), k->rims.end(), rims.begin(), rims.end(), alike)) known = k;
        if (!known) build.beyondAsked.push_back(known = std::make_shared<BeyondAsked>(BeyondAsked{s, build.shape, rims, {}}));
    }
    void findParts() {
        parts.resize(links.size());
        // The places every edge is looked at first, shared out over the cores together: one edge can take as long as all the others.
        struct Place { const HbLink* L; double u; Beyond is; };
        std::vector<Place> places;
        for (const HbLink& L : links) {
            double e0, e1;
            BRep_Tool::Range(L.edge, e0, e1);
            const auto& have = askedOf(L).at;
            for (int i = 0; i <= kPlaces; ++i) if (const double u = e0 + (e1 - e0) * i / kPlaces; !have.count(u)) places.push_back({&L, u, {}});
        }
        hbAlongEach(places.size(), [&](size_t i) { Place& p = places[i]; p.is.face = findBeyond(*p.L, p.u, p.is.past, p.is.grows, p.is.border); });
        for (const Place& p : places) askedOf(*p.L).at.insert({p.u, p.is});
        hbAlongEach(links.size(), [&](size_t k) { partsAlong(k); });
        for (size_t k = 0; k < links.size(); ++k) {
            cuts |= parts[k].size() > 1;
            for (const Part& p : parts[k]) any |= !p.past.IsNull();
            if (std::getenv("ANVIL_BLENDDEBUG")) print(k);
        }
    }
    void partsAlong(size_t k) {
        const HbLink& L = links[k];
        double e0, e1;
        const Handle(Geom_Curve) curve = BRep_Tool::Curve(L.edge, e0, e1);
        auto faceAt = [&](double u, double least) { double past; bool grows = false; const int i = beyondAt(L, u, past, &grows); return i >= 0 && past > least && (grows || !growing) ? next[i] : TopoDS_Face(); };
        auto same = [](const TopoDS_Face& a, const TopoDS_Face& b) { return a.IsNull() ? b.IsNull() : !b.IsNull() && a.IsSame(b); };
        const int m = kPlaces;
        // A face that grows somewhere along here takes the stretches level with its border too: the contact runs along it there.
        TopTools_MapOfShape grown;
        for (int i = 0; i <= m; ++i) { double past; bool grows = false; const int g = beyondAt(L, e0 + (e1 - e0) * i / m, past, &grows); if (g >= 0 && grows && past > kHbSame) grown.Add(next[g]); }
        auto levelAt = [&](double u) { double past; const int i = beyondAt(L, u, past); return i >= 0 && past > -rims[i].known() && grown.Contains(next[i]) ? next[i] : TopoDS_Face(); };
        double ua = e0;
        auto placeAt = [&](double u) { const TopoDS_Face G = levelAt(u); return G.IsNull() ? faceAt(u, kHbSame) : G; };
        TopoDS_Face a = placeAt(ua);
        parts[k].push_back({e0, e1, a});
        for (int i = 1; i <= m; ++i) {
            const double ub = e0 + (e1 - e0) * i / m;
            const TopoDS_Face b = placeAt(ub);
            while (!same(a, b)) { // each change between the two: a face can be thinner than the samples are apart
                // Right where it crosses the border, when it does; else (level with it on one side) where it's past it.
                double lo = ua, hi = ub, level = 0;
                if (a.IsNull() != b.IsNull()) {
                    double past; const int g = beyondAt(L, a.IsNull() ? ua : ub, past);
                    if (past > -(grown.IsEmpty() || g < 0 ? kHbSame : rims[g].known())) level = kHbSame;
                    else if (!grown.IsEmpty() && faceAt(a.IsNull() ? ub : ua, 0).IsNull()) (a.IsNull() ? hi : lo) = std::clamp(a.IsNull() ? ub + (e1 - e0) / m : ua - (e1 - e0) / m, e0, e1); // level at the sample: it crosses a little further in
                }
                double after = hi; // the nearest place found past the change, and what it's on there
                TopoDS_Face then = b;
                // Which side of it a place is on is what it's on there; how far past the border it is says where to look next.
                auto side = [&](double u) {
                    const TopoDS_Face G = !grown.IsEmpty() && level > 0 ? placeAt(u) : faceAt(u, level);
                    double past;
                    const double away = beyondAt(L, u, past) < 0 ? 1 : std::max(std::abs(past - level), 1e-300);
                    if (same(G, a)) return away;
                    if (u < after) { after = u; then = G; }
                    return -away;
                };
                gp_Pnt at0; gp_Vec run;
                curve->D1((lo + hi) / 2, at0, run);
                const double cut = hbRoot(lo, side(lo), hi, side(hi), 1e-12 / run.Magnitude(), side), slack = hbReach(L.edge);
                if (then.IsNull()) then = levelAt(after);
                if (after <= lo || after >= ub || same(then, a)) then = b;
                // Right beside a joint it changes at the joint, if the contact is level with the border there: from further inside
                // its wall, what lies on either side of the joint wouldn't meet.
                auto levelThere = [&](double u) { double past; return beyondAt(L, u, past) < 0 || past >= -kHbSame; };
                if (curve->Value(cut).Distance(curve->Value(e1)) <= slack && levelThere(e1)) return;
                if (curve->Value(cut).Distance(curve->Value(parts[k].back().a)) <= slack && levelThere(parts[k].back().a)) parts[k].back().past = then;
                else { parts[k].back().b = cut; parts[k].push_back({cut, e1, then}); }
                a = then;
                ua = after;
            }
            a = b;
            ua = ub;
        }
    }
    void print(size_t k) {
        const HbLink& L = links[k];
        const BRepAdaptor_Curve curve(L.edge);
        for (const Part& p : parts[k]) if (parts[k].size() > 1 || !p.past.IsNull()) {
            double p0, p1;
            beyondAt(L, p.a, p0); beyondAt(L, p.b, p1);
            const gp_Pnt x = curve.Value(p.a), y = curve.Value(p.b);
            std::printf("    edge %zu, side %d, (%.8g %.8g %.8g) to (%.8g %.8g %.8g): %s, past its wall by %.3g and %.3g\n", k, s, x.X() * 1e3, x.Y() * 1e3, x.Z() * 1e3, y.X() * 1e3, y.Y() * 1e3, y.Z() * 1e3, p.past.IsNull() ? "on its wall" : "on the face beyond", p0 * 1e3, p1 * 1e3);
        }
    }
    // Where it runs off its wall onto such a face and on to its own free end, that is simply its end: traced across the faces
    // there, as any other. Such a face grows between two pieces of wall, or all along.
    void endWhereItRunsOff() {
        for (const HbLink& l : reach) if (const TopoDS_Face& F = s ? l.Fb : l.Fa; std::none_of(on.begin(), on.end(), [&](const auto& o) { return o.first.IsSame(F); })) { on.push_back({F, {}}); BRepBndLib::Add(F, on.back().second); }
        std::vector<Part*> row;
        for (size_t k = 0; k < links.size(); ++k) for (size_t i = 0; i < parts[k].size(); ++i) {
            Part& p = parts[k][links[k].rev ? parts[k].size() - 1 - i : i];
            double past;
            const int g = beyondAt(links[k], (p.a + p.b) / 2, past, &p.grows);
            // Whether it's on a wall there is asked of the contact itself: beside a border that ends before it, how far past it is means nothing.
            p.none = p.past.IsNull() && (!onWall(links[k], (p.a + p.b) / 2) || (g >= 0 && std::abs(past) <= rims[g].said()));
            p.grows &= !p.past.IsNull();
            row.push_back(&p);
        }
        if (!c.closed && std::any_of(row.begin(), row.end(), [](const Part* p) { return !p->grows && !p->none; })) {
            for (int e = 0; e < 2; ++e) if (c.corner[e] < 0) for (size_t i = 0; i < row.size(); ++i) {
                Part& p = *row[e ? row.size() - 1 - i : i];
                if (!p.grows && !p.none) break;
                if (p.grows) p.past.Nullify();
            }
            joinParts();
        }
    }
    void joinParts() {
        any = cuts = false;
        for (std::vector<Part>& of : parts) {
            for (size_t i = 1; i < of.size();) if (of[i - 1].past.IsNull() && of[i].past.IsNull()) { of[i - 1].b = of[i].b; of.erase(of.begin() + i); } else ++i;
            cuts |= of.size() > 1;
            for (const Part& p : of) any |= !p.past.IsNull();
        }
    }
    // Off its wall all along the edges, but on it past one end, at a corner: its contact there is all it has. From the other end
    // up to there its border is traced across the faces beyond, as one that runs off.
    void startWhereItComesOn() {
        if (growing || c.closed || !any) return;
        for (const auto& of : parts) for (const Part& p : of) if (p.past.IsNull() || p.grows) return;
        if (comesOnPast(0) == comesOnPast(1)) return;
        for (auto& of : parts) for (Part& p : of) p.past.Nullify();
        joinParts();
    }
    bool comesOnPast(int e) {
        const HbLink& L = e ? links.back() : links.front();
        const HbLink* D = beside[e];
        const int d = !D ? -1 : D->on[0].IsSame(L.on[s]) ? 0 : D->on[1].IsSame(L.on[s]) ? 1 : -1; // its side on this wall
        if (d < 0 || D->heldOn >= 0) return false;
        double e0, e1, d0, d1;
        const Handle(Geom_Curve) curve = BRep_Tool::Curve(L.edge, e0, e1), next = BRep_Tool::Curve(D->edge, d0, d1);
        const bool high = (e == 1) != L.rev;
        const double from = high ? e1 : e0;
        double w = next->Value(d0).Distance(curve->Value(from)) < next->Value(d1).Distance(curve->Value(from)) ? d0 : d1;
        // How far past the other blend's contact this one's is at u, on the wall: from there on that blend has taken the wall.
        auto past = [&](double u) {
            gp_Pnt q, r, E;
            if (!contactAt(L, s, u, q, E) || !hbSquareTo(next, q, w) || !contactAt(*D, d, w, r, E) || E.Distance(r) < kHbSame) return 1.0;
            return gp_Vec(E, q).Dot(gp_Vec(E, r)) / E.Distance(r) - E.Distance(r);
        };
        gp_Pnt q, E, at; gp_Vec T;
        curve->D1(from, at, T);
        if (!contactAt(L, s, from, q, E)) return false;
        double far2 = (high ? 1 : -1) * q.Distance(E) / T.Magnitude(), was = past(from), is = past(from + far2);
        if (far2 == 0 || was >= 0) return false;
        for (int i = 0; i < 8 && is < 0; ++i) is = past(from + (far2 *= 2));
        if (is < 0) return false;
        const double to = hbRoot(from, was, from + far2, is, 1e-12 / T.Magnitude(), past);
        // Its way from the edge's end up to there, across a border of the wall.
        std::vector<double> t, xyz;
        for (int i = 0; i <= kPlaces; ++i) {
            if (!contactAt(L, s, from + (to - from) * i / kPlaces, q, E)) return false;
            t.push_back(double(i) / kPlaces);
            xyz.insert(xyz.end(), {q.X(), q.Y(), q.Z()});
        }
        const Handle(Geom_Curve) run = hbSpline(t, xyz);
        const TopoDS_Face& W = L.on[s];
        const Handle(Geom_Surface) S = BRep_Tool::Surface(W);
        const Handle(Geom2d_Curve) onW = run.IsNull() ? Handle(Geom2d_Curve)() : hbOnSurface(run, 0, 1, S);
        for (TopExp_Explorer x(W, TopAbs_EDGE); x.More() && !onW.IsNull(); x.Next()) {
            double f, l;
            const Handle(Geom2d_Curve) border = BRep_Tool::CurveOnSurface(TopoDS::Edge(x.Current()), W, f, l);
            if (!border.IsNull() && !hbCrossings(onW, border, f, l, S).empty()) return true;
        }
        return false;
    }
    // The contact on side k of a link at u of its edge, on past the edge's ends too, on its wall run on.
    static bool contactAt(const HbLink& L, int k, double u, gp_Pnt& q, gp_Pnt& E) {
        double e0, e1; gp_Vec T;
        BRep_Tool::Curve(L.edge, e0, e1)->D1(u, E, T);
        bool cut = true;
        const HbSection sec = L.rollOn(E, T.Normalized(), u, cut, L.on[0], L.on[1]);
        if (!sec.ok || sec.pieces.size() != 1) return false;
        q = sec.pieces[0]->Value(k ? sec.pieces[0]->LastParameter() : sec.pieces[0]->FirstParameter());
        return true;
    }
    std::string cutEdges() {
        was = build.faces;
        if (cuts) {
            for (size_t k = 0; k < links.size(); ++k) if (parts[k].size() > 1) { cutAt.push_back({links[k].edge, {}}); for (size_t i = 1; i < parts[k].size(); ++i) cutAt.back().second.push_back(parts[k][i].a); }
            if (!hbSplitEdges(build.shape, build.faces, cutAt, pieces)) return "an edge couldn't be cut where the blend changes walls";
            for (size_t i = 0; i < cutAt.size(); ++i) build.splitLog.push_back({cutAt[i].first, pieces[i]});
            now.Clear();
            TopExp::MapShapesAndAncestors(build.shape, TopAbs_EDGE, TopAbs_FACE, now);
        }
        return {};
    }
    void newLinks() {
        hbAlongEach(links.size(), [&](size_t k) {
            for (Part& p : parts[k]) {
                p.level = levelWith(links[k], p);
                double past;
                for (int i = 1; i < 16 && !p.past.IsNull() && !p.grew && !links[k].grows[s]; ++i) beyondAt(links[k], p.a + (p.b - p.a) * i / 16, past, &p.grew);
            }
        });
        std::vector<HbLink> out;
        for (size_t k = 0; k < links.size(); ++k) {
            std::vector<HbLink> mine;
            for (size_t i = 0; i < parts[k].size(); ++i) {
                const Part& p = parts[k][i];
                HbLink L = links[k];
                const bool first = i == 0, last = i + 1 == parts[k].size();
                if (!first) L.name += "/s" + std::to_string(i);
                for (size_t c = 0; c < cutAt.size(); ++c) if (cutAt[c].first.IsSame(L.edge)) { L.edge = pieces[c][i]; break; }
                if (!L.spine.IsNull()) { if (!first) L.s0 = p.a; if (!last) L.s1 = p.b; }
                if (!first) { L.tip[0].clear(); (L.rev ? L.after : L.before).clear(); L.meets[0][0] = L.meets[1][0] = false; }
                if (!last) { L.tip[1].clear(); (L.rev ? L.before : L.after).clear(); L.meets[0][1] = L.meets[1][1] = false; }
                if (cuts) { for (TopoDS_Face* F : {&L.Fa, &L.Fb, &L.own[0], &L.own[1], &L.on[0], &L.on[1], &L.past[0], &L.past[1]}) faceNow(*F); build.bindSection(L); }
                TopoDS_Face G = p.past;
                L.level[s] = p.level;
                if (cuts) faceNow(G);
                if (!G.IsNull()) {
                    L.past[s] = G;
                    for (int e = 0; e < 2; ++e) { double past; beyondAt(links[k], e ? p.b : p.a, past); L.meets[s][e] = std::abs(past) <= kHbSolved; }
                    L.grows[s] |= p.grew;
                    const BRepAdaptor_Surface flat(G); // the same section all along only if that face runs level with the edge
                    L.straight = L.straight && flat.GetType() == GeomAbs_Plane && std::abs(gp_Vec(flat.Plane().Axis().Direction()).Dot(gp_Vec(BRepAdaptor_Curve(L.edge).Line().Direction()))) < 1e-12;
                }
                for (int e = 0; e < 2; ++e) if (!L.past[e].IsNull() && (e == s || cuts)) hbEndPast(L, e);
                mine.push_back(L);
            }
            if (links[k].rev) std::reverse(mine.begin(), mine.end());
            out.insert(out.end(), mine.begin(), mine.end());
        }
        links = out;
    }
};

std::string BlendBuilder::endBeyond(HbChain& c, const Beside& beside, bool growing) { // growing: only onto faces that stand out from the wall
    for (int s = 0; s < 2; ++s) if (const std::string why = BeyondWall(*this, c, beside, s, growing).run(); !why.empty()) return why;
    return {};
}

// Along the chain, whether a hollow round that's too large for its wall at some places does fit at others: then
// it holds on to the wall's far edge where it doesn't (a 5 mm round in a 5 mm wall whose floor slopes a little at
// the corners). Where it fits nowhere it's too large.
bool BlendBuilder::fitsSomewhere(const BlendEdge& be) {
    if (f.kind != Kind::Fillet || asymSize || ps > 0 || pe > 0) return false;
    for (const auto& [e, fits] : fitsAt) if (e.IsSame(be.edge)) return fits;
    const auto chain = chainOf(be);
    std::vector<HbLink> links;
    if (chain.empty() || (chain.size() > 1 && f.blendType == 1)) return false;
    auto say = [&](bool fits) { for (const auto& [b, rev] : chain) fitsAt.push_back({b->edge, fits}); return fits; };
    if (!linksOf(chain, links).empty()) return say(false);
    for (int s = 0; s < 2; ++s) {
        const std::vector<Rim> rims = rimsOf(links, s);
        bool over = false, fits = false;
        for (const HbLink& L : links) {
            double e0, e1;
            BRep_Tool::Range(L.edge, e0, e1);
            for (int i = 0; i <= 8; ++i) {
                int rim; double w = 0, past = 0;
                (pastRim(L, L.on[0], L.on[1], s, rims, e0 + (e1 - e0) * i / 8, rim, w, past) && past > kHbSame ? over : fits) = true;
            }
        }
        if (over && !fits) return say(false);
    }
    return say(true);
}

// What the round lies on along the chain, each side: its wall, a face running on smoothly from it (rolled on the
// wall's own surface run on, it was up to 26 um off a curved one and didn't meet the next edge's), or, where it would
// pass the walls' far border, that border: it holds on to it. All of it is found first and the chain cut once, where
// any of it changes; two passes cut it twice, microns apart, at a corner of the border. The border is cut where the
// chain is, so each held piece goes with one whole border edge.
// Which wall each stretch of a chain's contacts is on, or whose far border it's held to; its edges and those borders are cut where
// that changes, a link a stretch.
class BlendBuilder::Layout {
public:
    Layout(BlendBuilder& build, std::vector<HbLink>& links, bool mayHold, bool& holds) : build(build), links(links), mayHold(mayHold), holds(holds) { TopExp::MapShapesAndAncestors(build.shape, TopAbs_EDGE, TopAbs_FACE, now); }
    std::string run() {
        if (const std::string why = halveRims(); !why.empty()) return why;
        if (halved) return Layout(build, links, mayHold, holds).run();
        findWalls();
        for (auto stage : {&Layout::findPieces, &Layout::settle, &Layout::holdPastEnds, &Layout::cutEdges, &Layout::newLinks}) if (const std::string why = (this->*stage)(); !why.empty()) return why;
        return {};
    }

private:
    bool isChain(const TopoDS_Shape& e) { for (const HbLink& L : links) if (L.edge.IsSame(e)) return true; return false; }
    TopoDS_Face beyond(const TopoDS_Edge& e, const TopoDS_Face& of) { // the face on the edge's other side
        if (!now.Contains(e) || now.FindFromKey(e).Extent() != 2) return TopoDS_Face();
        const TopoDS_Face A = TopoDS::Face(now.FindFromKey(e).First());
        return A.IsSame(of) ? TopoDS::Face(now.FindFromKey(e).Last()) : A;
    }
    struct State { int on[2] = {0, 0}; int rim[2] = {-1, -1}; double w[2] = {0, 0}, past[2] = {-1e300, -1e300}; };
    struct Piece { double a, b; int on[2]; int held = -1, rim = -1; double wa = 0, wb = 0; };
    struct Strip { double a, b; int on[2]; bool level[2]; }; // where nothing changes, however short; level: at a border it may be held to
    // Where side s's contact is at u with the ball on that one of its walls; false where no ball rests on it. A face running on from
    // the link's own wall counts only where the ball fits it, and not along a stretch it can't roll off again (dropLost).
    // on: the contact's place on that wall's surface, where the ball knows it.
    bool restsOn(size_t k, int s, int i, double u, const TopoDS_Face& other, gp_Pnt& p, std::optional<gp_Pnt2d>& on) {
        for (const Gone& g : gone[s][k]) if (g.wall == i && u >= g.a && u <= g.b) return false;
        const TopoDS_Face& F = walls[s][k][i];
        gp_Pnt E; gp_Vec T;
        curves[k]->D1(u, E, T);
        if (T.Magnitude() < 1e-300) return false;
        bool cut = true;
        const HbSection sec = links[k].rollOn(E, T.Normalized(), u, cut, s ? other : F, s ? F : other);
        if (!sec.ok || sec.pieces.size() != 1) return false;
        p = sec.pieces[0]->Value(s ? sec.pieces[0]->LastParameter() : sec.pieces[0]->FirstParameter());
        on = sec.on ? std::optional((*sec.on)[s]) : std::nullopt;
        if (i == 0 || !sec.ball) return true;
        const gp_Vec to(p, sec.centre);
        const double off = to.Dot(faceNormalAt(F, p)) < 0 ? -to.Magnitude() : to.Magnitude();
        HbTouch foot = on ? HbTouch(F, *on, off) : HbTouch(F, p, off);
        return foot.place() && foot.fits();
    }
    bool restsOn(size_t k, int s, int i, double u, const TopoDS_Face& other, gp_Pnt& p) { std::optional<gp_Pnt2d> on; return restsOn(k, s, i, u, other, p, on); }
    // Which wall side s's contact is on at u: its own unless it's inside another.
    int wallAt(size_t k, int s, double u, const TopoDS_Face& other) {
        const HbLink& L = links[k];
        const Handle(Geom_Curve)& curve = curves[k];
        const std::vector<TopoDS_Face>& at = walls[s][k];
        if (at.size() == 1) return 0;
        gp_Pnt E, first; gp_Vec T;
        curve->D1(u, E, T);
        if (T.Magnitude() < 1e-300) return 0;
        T.Normalize();
        std::vector<std::pair<int, gp_Pnt>> outside;
        bool brink = false; // on its own wall's border: within what that is accurate, so which side of it is asked below
        for (size_t i = 0; i < at.size() && !brink; ++i) {
            if (i) { Bnd_Box around = boxes[s][k][i]; around.Enlarge(0.25 * E.Distance(first)); if (around.IsOut(first)) continue; } // nowhere near it
            gp_Pnt p;
            std::optional<gp_Pnt2d> on;
            if (!restsOn(k, s, (int)i, u, other, p, on)) { if (i) continue; return 0; }
            if (i == 0) first = p;
            if (i == 0 && !L.share.law.empty() && E.Distance(p) <= hbReach(L.edge)) return 0; // where it narrows to nothing: nearer the edge than that is known, no telling it from its own wall
            const TopAbs_State st = stateOn(at[i], p, on ? &*on : nullptr);
            if (st == TopAbs_IN) return (int)i;
            brink = i == 0 && st == TopAbs_ON;
            outside.push_back({(int)i, p});
        }
        // Past every one of them (over the wall's far edge): the one whose side of their borders it's on. The nearest one doesn't
        // tell: beyond a corner they share, both are as near.
        if (const int on = hbSideOf(at, 0, now, build.probe, [&](const TopoDS_Shape& e) { return isChain(e); }, [&](int i, gp_Pnt& p) { return restsOn(k, s, i, u, other, p); }); on >= 0) return on;
        if (outside.size() < 2) return 0;
        int nearest = 0; // no such border: the one it's nearest
        double least = 1e300;
        for (const auto& [i, p] : outside) {
            if (const double gap = nearestOnBorder(at[i], p).away; gap < least - kHbSame) { least = gap; nearest = i; } // it's outside it, so its border is what's nearest
        }
        return nearest;
    }
    const TopoDS_Face& facing(size_t k, int s, double u) { return s ? walls[0][k][acrossAt(k, u)] : walls[1][k][wallOn(k, 1, u)]; } // the wall the ball rests on across from side s's
    // Side 0's wall at u, to find side 1's by: each side's contact is where the ball touches both, so the two are asked in turn until they agree.
    // Kept in onAt: that wall as side 2, and side 1's it agrees with as side 3.
    int acrossAt(size_t k, double u) {
        if (walls[0][k].size() == 1) return 0;
        const auto [it, fresh] = onAt[k].try_emplace({2, u}, 0);
        if (!fresh) return it->second;
        std::vector<bool> been(walls[0][k].size(), false);
        int on = 0;
        while (!been[on]) {
            been[on] = true;
            const int facing1 = wallAt(k, 1, u, walls[0][k][on]), next = wallAt(k, 0, u, walls[1][k][facing1]);
            if (next == on) onAt[k][{3, u}] = facing1;
            on = next;
        }
        return it->second = on;
    }
    // The wall side s's contact came over to a border it is level with at u. -1 where it's level with none.
    int levelAt(size_t k, int s, double u) {
        const TopoDS_Face& other = facing(k, s, u);
        gp_Pnt E; gp_Vec T;
        curves[k]->D1(u, E, T);
        if (T.Magnitude() < 1e-300) return -1;
        bool level = false;
        const int on = hbSideOf(walls[s][k], 0, now, build.probe, [&](const TopoDS_Shape& e) { return isChain(e); }, [&](int i, gp_Pnt& p) { return restsOn(k, s, i, u, other, p); }, [&](const TopoDS_Edge& e, const TopoDS_Face& A, const TopoDS_Face& B) {
            for (const auto& [known, off] : offs[k]) if (known.IsSame(e)) return off;
            offs[k].push_back({e, hbOff(e, A, B)});
            return offs[k].back().second;
        }, &level);
        return level ? on : -1;
    }
    // How far side s's contact is from where it leaves the wall it is on at u: where to look next for the place it does. Which wall that is, is never asked of it.
    double clearOf(size_t k, int s, double u, int on) {
        gp_Pnt E; gp_Vec T;
        curves[k]->D1(u, E, T);
        for (const Level& l : levels[s][k]) if (u >= l.a && u <= l.b) return std::max(std::abs(u - l.cut) * T.Magnitude(), 1e-300);
        const TopoDS_Face &F = walls[s][k][on], &other = facing(k, s, u);
        bool cut = true;
        const HbSection sec = T.Magnitude() < 1e-300 ? HbSection() : links[k].rollOn(E, T.Normalized(), u, cut, s ? other : F, s ? F : other);
        if (!sec.ok || sec.pieces.size() != 1) return 1;
        return std::max(nearestOnBorder(F, sec.pieces[0]->Value(s ? sec.pieces[0]->LastParameter() : sec.pieces[0]->FirstParameter())).away, 1e-300);
    }
    // Where a contact is level with the border between two walls it is on both, and a rounding error would say which, place by
    // place. So the whole stretch gets one answer, from where it gets clear of the border at its two ends.
    struct Level { double a, b, cut; int on[2]; }; // a, b: the places just clear of it; on: before the cut, and after
    Level levelFrom(size_t k, int s, double u, int on) {
        double e[2], clear[2];
        BRep_Tool::Range(links[k].edge, e[0], e[1]);
        gp_Pnt E; gp_Vec T;
        curves[k]->D1(u, E, T);
        int beside[2] = {-1, -1}; // none: level up to the edge's end
        for (int way = 0; way < 2; ++way) for (double h = kHbSame / T.Magnitude();; h *= 2) {
            clear[way] = std::clamp(u + (way ? h : -h), e[0], e[1]);
            if (levelAt(k, s, clear[way]) < 0) { beside[way] = wallAt(k, s, clear[way], facing(k, s, clear[way])); break; }
            if (clear[way] == e[way]) break;
        }
        // Level all along: the wall it came over, as there may be no ball on the other (a round as large as the ball touches it all round).
        if (beside[0] < 0 && beside[1] < 0) beside[0] = beside[1] = on;
        for (int way = 0; way < 2; ++way) if (beside[way] < 0) beside[way] = beside[!way];
        double cut = (clear[0] + clear[1]) / 2;
        if (beside[0] != beside[1]) cut = hbRoot(clear[0], clearOf(k, s, clear[0], beside[0]), clear[1], -clearOf(k, s, clear[1], beside[1]), 1e-12 / T.Magnitude(), [&](double c) { // it crosses once
            const int there = wallAt(k, s, c, facing(k, s, c));
            return there == beside[0] ? clearOf(k, s, c, there) : -clearOf(k, s, c, there);
        });
        return {clear[0], clear[1], cut, {beside[0], beside[1]}};
    }
    int wallOn(size_t k, int s, double u) {
        if (walls[s][k].size() == 1) return 0;
        const auto [it, fresh] = onAt[k].try_emplace({s, u}, 0);
        int& on = it->second;
        if (!fresh) return on;
        for (const Level& l : levels[s][k]) if (u >= l.a && u <= l.b) return on = l.on[u > l.cut];
        const int over = levelAt(k, s, u);
        if (over < 0) {
            const TopoDS_Face& other = facing(k, s, u);
            if (const auto agreed = onAt[k].find({3, u}); agreed != onAt[k].end() && (s || wallOn(k, 1, u) == agreed->second)) return on = s ? agreed->second : onAt[k].at({2, u});
            return on = wallAt(k, s, u, other);
        }
        levels[s][k].push_back(levelFrom(k, s, u, over));
        return on = levels[s][k].back().on[u > levels[s][k].back().cut];
    }
    // Held: past the border, or level with it (a 5 mm round in a 5 mm wall).
    bool level(const State& a, int s) { return a.rim[s] >= 0 && a.past[s] > -rims[s][a.rim[s]].known(); }
    bool isPast(const State& a, int s) { return a.rim[s] >= 0 && a.past[s] > rims[s][a.rim[s]].known(); }
    // Two edges of a chain may meet a little out of line: at that point both take the direction between.
    gp_Vec jointWay(size_t k, bool atEnd, const gp_Vec& T) {
        const size_t m = links.size(), o = atEnd != links[k].rev ? (k + 1) % m : (k + m - 1) % m;
        if (o == k) return T;
        TopoDS_Vertex v0, v1, o0, o1;
        TopExp::Vertices(TopoDS::Edge(links[k].edge.Oriented(TopAbs_FORWARD)), v0, v1);
        TopExp::Vertices(TopoDS::Edge(links[o].edge.Oriented(TopAbs_FORWARD)), o0, o1);
        const bool oAtEnd = atEnd != links[k].rev ? links[o].rev : !links[o].rev;
        if (!(oAtEnd ? o1 : o0).IsSame(atEnd ? v1 : v0)) return T;
        double a, b; gp_Pnt p; gp_Vec d;
        BRep_Tool::Range(links[o].edge, a, b);
        curves[o]->D1(oAtEnd ? b : a, p, d);
        if (d.Magnitude() < 1e-300) return T;
        return T.Normalized() + d.Normalized() * (links[k].rev == links[o].rev ? 1 : -1);
    }
    // Whether the chain ends there: none of its other edges goes on from that end of this one.
    bool isEnd(size_t k, bool atEnd) {
        auto endAt = [&](size_t i, bool last) { TopoDS_Vertex a, b; TopExp::Vertices(TopoDS::Edge(links[i].edge.Oriented(TopAbs_FORWARD)), a, b); return last ? b : a; };
        for (size_t i = 0; i < links.size(); ++i) for (bool last : {false, true}) if ((i != k || last != atEnd) && endAt(i, last).IsSame(endAt(k, atEnd))) return false;
        return true;
    }
    // Held, the ball rests on the border where it really touches it: on the edge that holds that point.
    void restOn(size_t k, int s, double u, State& a) {
        gp_Pnt E; gp_Vec T;
        curves[k]->D1(u, E, T);
        if (T.Magnitude() < 1e-300) return;
        T.Normalize();
        for (int step = 0, came = -1; step < 8; ++step) {
            const Rim& r = rims[s][a.rim[s]];
            double w = std::clamp(a.w[s], r.w0, r.w1);
            bool cut = false;
            if (!build.heldAt(links[k], s, r.of, walls[!s][k][a.on[!s]], r.c, E, T, u, w, cut).ok) return;
            a.w[s] = w;
            if (w >= r.w0 && w <= r.w1) return;
            const TopoDS_Edge e = TopoDS::Edge(r.e.Oriented(TopAbs_FORWARD));
            const TopoDS_Vertex v = w < r.w0 ? TopExp::FirstVertex(e) : TopExp::LastVertex(e);
            int next = -1;
            for (size_t i = 0; i < rims[s].size() && next < 0; ++i) {
                TopoDS_Vertex v0, v1;
                TopExp::Vertices(TopoDS::Edge(rims[s][i].e.Oriented(TopAbs_FORWARD)), v0, v1);
                if ((int)i == a.rim[s] || (!v0.IsSame(v) && !v1.IsSame(v))) continue;
                next = (int)i;
                a.w[s] = v0.IsSame(v) ? rims[s][i].w0 : rims[s][i].w1;
            }
            if (next < 0 || next == came) return; // the border's own end, or between the two: at the point they share
            came = a.rim[s];
            a.rim[s] = next;
        }
    }
    State look(size_t k, double u) {
        const HbLink& L = links[k];
        State a;
        for (int s : {1, 0}) a.on[s] = wallOn(k, s, u);
        for (int s = 0; s < 2; ++s) if (!rims[s].empty() && !build.pastRim(L, walls[0][k][a.on[0]], walls[1][k][a.on[1]], s, rims[s], u, a.rim[s], a.w[s], a.past[s])) { a.rim[s] = -1; a.past[s] = -1e300; }
        for (int s = 0; s < 2; ++s) if (level(a, s)) restOn(k, s, u, a);
        return a;
    }
    bool same(const State& a, const State& b) {
        for (int s = 0; s < 2; ++s) {
            if (level(a, s) != level(b, s)) return false;
            if (level(a, s) ? a.rim[s] != b.rim[s] : a.on[s] != b.on[s]) return false; // held, which wall is under it doesn't matter
        }
        return true;
    }
    TopoDS_Edge partAt(const TopoDS_Edge& e, double w) { // the piece of an edge there now
        for (size_t i = 0; i < cutAt.size(); ++i) if (cutAt[i].first.IsSame(e)) for (const TopoDS_Edge& p : parts[i]) { double a, b; BRep_Tool::Range(p, a, b); if (w >= a && w <= b) return p; }
        return e;
    }
    TopoDS_Face faceNow(const TopoDS_Edge& e, const TopoDS_Face& was) { // the face as it is since the cuts: an edge's face on the same surface
        if (now.Contains(e)) for (TopTools_ListOfShape::Iterator it(now.FindFromKey(e)); it.More(); it.Next()) if (sameSurface(TopoDS::Face(it.Value()), was)) return TopoDS::Face(it.Value());
        return TopoDS_Face();
    }
    BlendBuilder& build;
    std::vector<HbLink>& links;
    const bool mayHold;
    bool& holds; // whether a contact is really past its border somewhere, and held there
    TopTools_IndexedDataMapOfShapeListOfShape now;
    bool halved = false;
    std::vector<Rim> rims[2];                      // the walls' far borders, on each side
    std::vector<std::vector<double>> rimCuts[2];   // and where each is to be cut
    std::vector<Handle(Geom_Curve)> curves;        // each link's
    std::vector<std::vector<TopoDS_Face>> walls[2]; // for each link, its own wall and those running on smoothly from it
    std::vector<std::vector<Bnd_Box>> boxes[2];
    std::vector<std::vector<Level>> levels[2];     // for each link, where its contact is level with a border between two of its walls
    struct Gone { int wall; double a, b; };
    std::vector<std::vector<Gone>> gone[2];        // for each link, the stretches where one of its walls isn't one
    std::vector<std::map<std::pair<int, double>, int>> onAt; // for each link: each place is worked out once
    std::vector<std::vector<std::pair<TopoDS_Edge, double>>> offs; // for each link: how far those borders are known to
    std::vector<std::vector<Strip>> strips;        // of each link
    std::vector<std::vector<Piece>> pieces;        // and what's laid out from them
    std::vector<std::vector<std::pair<double, double>>> give; // held stretches given back as free
    std::vector<std::pair<TopoDS_Edge, std::vector<double>>> cutAt;
    std::vector<std::vector<TopoDS_Edge>> parts;
    std::vector<FaceRec> before;

    std::string halveRims() {
        if (mayHold) for (int s = 0; s < 2; ++s) rims[s] = build.rimsOf(links, s);
        // A closed border (a boss's rim): level with the contact all round, the contact takes its place whole. Passed in
        // places, it's cut in two first, so a held stretch always lies along edges with two ends.
        std::vector<std::pair<TopoDS_Edge, std::vector<double>>> halve;
        for (int s = 0; s < 2; ++s) {
            std::vector<bool> passed(rims[s].size(), false);
            if (std::any_of(rims[s].begin(), rims[s].end(), [](const Rim& r) { return BRep_Tool::IsClosed(r.e); })) for (const HbLink& L : links) {
                double e0, e1;
                BRep_Tool::Range(L.edge, e0, e1);
                for (int i = 0; i <= 32; ++i) {
                    int rim; double w = 0, past = 0;
                    if (build.pastRim(L, L.on[0], L.on[1], s, rims[s], e0 + (e1 - e0) * i / 32, rim, w, past) && past > rims[s][rim].known()) passed[rim] = true;
                }
            }
            std::vector<Rim> keep;
            for (size_t i = 0; i < rims[s].size(); ++i) {
                const Rim& r = rims[s][i];
                if (!BRep_Tool::IsClosed(r.e)) keep.push_back(r);
                else if (passed[i]) halve.push_back({r.e, {(r.w0 + r.w1) / 2}});
            }
            rims[s] = keep;
        }
        if (!halve.empty()) {
            std::vector<std::vector<TopoDS_Edge>> two;
            if (!hbSplitEdges(build.shape, build.faces, halve, two)) return "an edge couldn't be cut where the blend changes walls";
            for (size_t i = 0; i < halve.size(); ++i) build.splitLog.push_back({halve[i].first, two[i]});
            now.Clear();
            TopExp::MapShapesAndAncestors(build.shape, TopAbs_EDGE, TopAbs_FACE, now);
            for (HbLink& L : links) {
                for (TopoDS_Face* F : {&L.Fa, &L.Fb, &L.own[0], &L.own[1], &L.on[0], &L.on[1]})
                    for (TopTools_ListOfShape::Iterator it(now.FindFromKey(L.edge)); it.More(); it.Next()) if (sameSurface(TopoDS::Face(it.Value()), *F)) { *F = TopoDS::Face(it.Value()); break; }
                build.bindSection(L);
            }
            halved = true;
        }
        return {};
    }
    void findWalls() {
        for (int s = 0; s < 2; ++s) rimCuts[s].resize(rims[s].size());
        strips.resize(links.size());
        pieces.resize(links.size());
        curves.resize(links.size());
        onAt.resize(links.size());
        offs.resize(links.size());
        for (int s = 0; s < 2; ++s) { walls[s].resize(links.size()); boxes[s].resize(links.size()); levels[s].resize(links.size()); gone[s].resize(links.size()); }
        for (size_t k = 0; k < links.size(); ++k) {
            const HbLink& L = links[k];
            double e0, e1;
            curves[k] = BRep_Tool::Curve(L.edge, e0, e1);
            if (!L.spine.IsNull()) curves[k] = L.spine;
            for (int s = 0; s < 2; ++s) {
                std::vector<TopoDS_Face>& at = walls[s][k];
                at = smoothlyFrom(s ? L.Fb : L.Fa, [&](const TopoDS_Shape& e) { return isChain(e); }, [&](const TopoDS_Edge& e, const TopoDS_Face& of) { return beyond(e, of); });
                for (const TopoDS_Face& F : at) { Bnd_Box box; BRepBndLib::Add(F, box); boxes[s][k].push_back(box); }
            }
        }
    }
    // Whether side s's contact goes from one wall to another over a border they share, where one strip of the chain ends and the next starts.
    bool crosses(int s, size_t k, int a, double u, size_t m, int b, double v) {
        const TopoDS_Face &F = walls[s][k][a], &G = walls[s][m][b];
        gp_Pnt p[2];
        const bool rests[2] = {restsOn(k, s, a, u, facing(k, s, u), p[0]), restsOn(m, s, b, v, facing(m, s, v), p[1])};
        for (TopExp_Explorer x(F, TopAbs_EDGE); x.More(); x.Next()) {
            const TopoDS_Edge e = TopoDS::Edge(x.Current());
            if (BRep_Tool::Degenerated(e) || !beyond(e, F).IsSame(G)) continue;
            double w0, w1;
            const Handle(Geom_Curve) c = BRep_Tool::Curve(e, w0, w1);
            const double off = hbOff(e, F, G);
            for (int j = 0; j < 2; ++j) for (double w : {w0, (w0 + w1) / 2, w1}) if (rests[j] && hbSquareTo(c, p[j], w) && c->Value(w).Distance(p[j]) <= off) return true;
        }
        return false;
    }
    // The least any point of the section at u goes forward as the ball's centre goes on by 1, with the ball on those two walls: below 0 the
    // round folds over itself there. A point at m from the centre goes 1 - r m.k, k being the bend of the centre's way: what each contact
    // does says how much of it is towards that contact, and between the two it's most towards k itself, or at one of them.
    double leastForward(size_t k, const int on[2], double u) {
        const TopoDS_Face* W[2] = {&walls[0][k][on[0]], &walls[1][k][on[1]]};
        gp_Pnt E; gp_Vec T;
        curves[k]->D1(u, E, T);
        if (T.Magnitude() < 1e-300) return 1;
        bool cut = true;
        const HbSection sec = links[k].rollOn(E, T.Normalized(), u, cut, *W[0], *W[1]);
        if (!sec.ok || !sec.ball || sec.pieces.size() != 1) return 1;
        const gp_Pnt at[2] = {sec.pieces[0]->Value(sec.pieces[0]->FirstParameter()), sec.pieces[0]->Value(sec.pieces[0]->LastParameter())};
        const double r = sec.centre.Distance(at[0]);
        const gp_Vec m[2] = {gp_Vec(sec.centre, at[0]) / r, gp_Vec(sec.centre, at[1]) / r};
        gp_Vec way = m[0].Crossed(m[1]);
        const double apart = way.SquareMagnitude(); // the angle's sine, squared: from its cosine it would be lost to rounding
        if (r * apart <= 2 * kHbSolved) return 1;   // right across from one another, to what a ball is known to: they don't say which way it goes
        way.Normalize();
        double to[2]; // r m.k at each contact
        for (int j = 0; j < 2; ++j) {
            HbTouch foot(*W[j], at[j], faceNormalAt(*W[j], at[j]).Dot(m[j]) < 0 ? r : -r);
            if (!foot.place()) return 1;
            to[j] = 1 - foot.along(way).Dot(way);
        }
        const double g = m[0].Dot(m[1]), a = (to[0] - g * to[1]) / apart, b = (to[1] - g * to[0]) / apart;
        return 1 - (a > 0 && b > 0 ? (m[0] * a + m[1] * b).Magnitude() : std::max(to[0], to[1]));
    }
    bool folds(size_t k, const Strip& p) {
        auto least = [&](double u) { return leastForward(k, p.on, u); };
        auto place = [&](double i) { return p.a + (p.b - p.a) * i / kPlaces; };
        int at = 0;
        double most = 1e300;
        for (int i = 0; i <= kPlaces; ++i) if (const double l = least(place(i)); l < most) { most = l; at = i; }
        double lo = place(std::max(at - 1, 0)), hi = place(std::min(at + 1, kPlaces));
        for (int i = 0; i < 20 && most >= 0; ++i) { const double a = lo + (hi - lo) / 3, b = hi - (hi - lo) / 3, la = least(a), lb = least(b); most = std::min({most, la, lb}); (la < lb ? hi : lo) = la < lb ? b : a; }
        return most < 0;
    }
    // A face running on from a wall is one only while the ball can keep rolling on it, until its contact goes over a border of it or the
    // chain ends. Where it stops touching it anywhere else it never got onto it: it stays on the wall before, and its section ends on that
    // face (BeyondWall). The same where the round would fold over itself there. Such a stretch isn't that wall any more; true when there was
    // one, and what's there now is to be found again.
    bool dropLost(int s, bool folded) {
        struct At { size_t k; int i; };
        std::vector<At> row; // along the chain
        for (size_t k = 0; k < links.size(); ++k) for (int i = 0; i < (int)strips[k].size(); ++i) row.push_back({k, links[k].rev ? (int)strips[k].size() - 1 - i : i});
        const size_t n = row.size();
        const bool closed = build.endOf(links.back(), true).IsSame(build.endOf(links.front(), false));
        auto strip = [&](size_t o) -> const Strip& { return strips[row[o].k][row[o].i]; };
        auto wall = [&](size_t o) -> const TopoDS_Face& { return walls[s][row[o].k][strip(o).on[s]]; };
        std::vector<bool> lost(n, false);
        auto lose = [&](size_t from) { // all along there
            size_t a = from, b = from;
            while ((closed || a > 0) && (a + n - 1) % n != b && wall((a + n - 1) % n).IsSame(wall(from))) a = (a + n - 1) % n;
            while ((closed || b + 1 < n) && (b + 1) % n != a && wall((b + 1) % n).IsSame(wall(from))) b = (b + 1) % n;
            for (size_t j = a;; j = (j + 1) % n) { lost[j] = true; if (j == b) break; }
        };
        if (folded) { for (size_t o = 0; o < n; ++o) if (strip(o).on[s] && !strip(o).level[0] && !strip(o).level[1] && !lost[o] && folds(row[o].k, strip(o))) lose(o); }
        else for (size_t o = 0; o + 1 < n || (closed && o + 1 == n && n > 1); ++o) {
            const size_t q = (o + 1) % n;
            const Strip &A = strip(o), &B = strip(q);
            if (A.level[s] || B.level[s] || (!A.on[s] && !B.on[s]) || wall(o).IsSame(wall(q))) continue;
            const bool rev = links[row[o].k].rev, rev2 = links[row[q].k].rev;
            if (crosses(s, row[o].k, A.on[s], rev ? A.a : A.b, row[q].k, B.on[s], rev2 ? B.b : B.a)) continue;
            lose(A.on[s] >= B.on[s] ? o : q); // the one further on from the chain's own wall
        }
        std::vector<bool> anew(links.size(), false);
        for (size_t o = 0; o < n; ++o) if (lost[o] && strip(o).on[s]) { gone[s][row[o].k].push_back({strip(o).on[s], strip(o).a, strip(o).b}); anew[row[o].k] = true; }
        for (size_t k = 0; k < links.size(); ++k) if (anew[k]) { onAt[k].clear(); levels[0][k].clear(); levels[1][k].clear(); strips[k].clear(); pieces[k].clear(); }
        return std::find(anew.begin(), anew.end(), true) != anew.end();
    }
    static constexpr int kPlaces = 16; // along an edge, looked at first
    std::string findPieces() {
        std::vector<std::string> why(links.size());
        do {
            hbAlongEach(links.size(), [&](size_t k) { if (strips[k].empty()) why[k] = piecesAlong(k); });
            for (const std::string& w : why) if (!w.empty()) return w;
        } while (dropLost(1, false) || dropLost(0, false) || dropLost(1, true) || dropLost(0, true)); // side 1 first: what the ball rests on across from side 0 depends on it
        return {};
    }
    std::string piecesAlong(size_t k) {
        const HbLink& L = links[k];
        double e0, e1;
        BRep_Tool::Range(L.edge, e0, e1);
        const Handle(Geom_Curve)& curve = curves[k];
        std::vector<double> stops;
        std::function<void(double, const State&, double, const State&, int)> between = [&](double ua, const State& a, double ub, const State& b, int depth) {
            if (same(a, b)) return;
            // How far past the border a contact is, or from its wall's, says where to look next; a place that is like neither end parts the stretch in two.
            auto far2 = [&](const State& x, double u) {
                for (int s = 0; s < 2; ++s) if (level(a, s) != level(b, s) && x.rim[s] >= 0) return std::max(std::abs(x.past[s] + rims[s][x.rim[s]].known()), 1e-300);
                for (int s = 0; s < 2; ++s) if (level(a, s) == level(b, s) && !level(a, s) && a.on[s] != b.on[s]) return clearOf(k, s, u, x.on[s]);
                return 1.0;
            };
            std::optional<std::pair<double, State>> third;
            gp_Pnt at; gp_Vec run;
            curve->D1((ua + ub) / 2, at, run);
            const double stop = hbRoot(ua, far2(a, ua), ub, -far2(b, ub), 1e-12 / std::max(run.Magnitude(), 1e-300), [&](double u) {
                const State c = look(k, u);
                if (same(c, a)) return far2(c, u);
                if (same(c, b)) return -far2(c, u);
                third = {u, c};
                return 0.0;
            });
            if (!third || depth > 50) { stops.push_back(stop); return; }
            between(ua, a, third->first, third->second, depth + 1);
            between(third->first, third->second, ub, b, depth + 1);
        };
        const int m = kPlaces;
        State last = look(k, e0);
        for (int i = 1; i <= m; ++i) { const double u0 = e0 + (e1 - e0) * (i - 1) / m, u1 = e0 + (e1 - e0) * i / m; const State here = look(k, u1); between(u0, last, u1, here, 0); last = here; }
        stops.push_back(e1);
        const double slack = hbReach(L.edge);
        double from = e0;
        for (const double to : stops) {
            if (to < e1 && curve->Value(to).Distance(curve->Value(from)) <= kHbSolved) continue; // no more than where a ball is known to
            const State mid = look(k, (from + to) / 2);
            strips[k].push_back({from, to, {mid.on[0], mid.on[1]}, {level(mid, 0), level(mid, 1)}});
            from = to;
        }
        from = e0;
        for (size_t i = 0; i < stops.size(); ++i) {
            const double to = stops[i];
            if (i + 1 < stops.size() && (curve->Value(to).Distance(curve->Value(from)) <= slack || curve->Value(to).Distance(curve->Value(e1)) <= slack)) continue;
            const State mid = look(k, (from + to) / 2);
            Piece p{from, to, {mid.on[0], mid.on[1]}};
            for (int s = 0; s < 2; ++s) {
                if (!level(mid, s)) continue;
                if (p.held >= 0) { // both: a ball just as high as each touches one's far edge and lands on the other's; past both, none fits
                    if (!isPast(mid, s)) continue;
                    if (isPast(mid, p.held)) return "both walls are too low";
                }
                p.held = s;
                p.rim = mid.rim[s];
                p.wa = mid.w[s];
            }
            from = to;
            if (!pieces[k].empty()) {
                Piece& q = pieces[k].back();
                const bool alike = q.held == p.held && q.rim == p.rim && (p.held == 0 || q.on[0] == p.on[0]) && (p.held == 1 || q.on[1] == p.on[1]);
                if (alike) { q.b = p.b; continue; }
            }
            pieces[k].push_back(p);
        }
        return {};
    }
    // Where a held stretch meets a free one it starts right where the contact crosses the border, when it does cross.
    void startWhereItCrosses() {
        struct Place { size_t k, i; };
        std::vector<Place> order; // along the chain
        for (size_t k = 0; k < links.size(); ++k) for (size_t i = 0; i < pieces[k].size(); ++i) order.push_back({k, links[k].rev ? pieces[k].size() - 1 - i : i});
        give.resize(links.size());
        for (size_t o = 0; o < order.size(); ++o) {
            const size_t k = order[o].k;
            Piece& p = pieces[k][order[o].i];
            if (p.held < 0) continue;
            for (int side = 0; side < 2; ++side) { // its end nearer the chain's start, then the other
                if (side ? o + 1 == order.size() : o == 0) continue;
                if (pieces[order[side ? o + 1 : o - 1].k][order[side ? o + 1 : o - 1].i].held >= 0) continue;
                const bool atA = (side == 0) != links[k].rev;
                const double u0 = atA ? p.a : p.b, u1 = atA ? p.b : p.a;
                if (look(k, u0).past[p.held] > 0) continue;
                double in = u0, out = u0;
                for (int i = 1; i <= 64 && in == u0; ++i) { const double u = u0 + (u1 - u0) * i / 64; if (look(k, u).past[p.held] > 0) in = u; else out = u; }
                if (in == u0) continue; // never past it: level with it all along
                for (int i = 0; i < 60 && curves[k]->Value(in).Distance(curves[k]->Value(out)) > 1e-12; ++i) { const double u = (in + out) / 2; (look(k, u).past[p.held] > 0 ? in : out) = u; }
                if (curves[k]->Value(in).Distance(curves[k]->Value(u0)) <= hbReach(links[k].edge)) continue;
                give[k].push_back({std::min(u0, in), std::max(u0, in)});
                (atA ? p.a : p.b) = in;
            }
        }
    }
    void giveBack(size_t k) {
        for (const auto& [a, b] : give[k]) {
            const State mid = look(k, (a + b) / 2);
            bool joined = false;
            for (Piece& q : pieces[k]) if (q.held < 0 && q.on[0] == mid.on[0] && q.on[1] == mid.on[1] && (q.b == a || q.a == b)) { (q.b == a ? q.b : q.a) = q.b == a ? b : a; joined = true; break; }
            if (!joined) pieces[k].push_back({a, b, {mid.on[0], mid.on[1]}});
        }
        std::sort(pieces[k].begin(), pieces[k].end(), [](const Piece& x, const Piece& y) { return x.a < y.a; });
    }
    std::string settle() {
        startWhereItCrosses();
        for (size_t k = 0; k < links.size(); ++k) {
            giveBack(k);
            if (const std::string why = settleLink(k); !why.empty()) return why;
        }
        if (std::getenv("ANVIL_BLENDDEBUG")) print();
        return {};
    }
    // Each held stretch's ends on its border; one that only touches it goes to its neighbour.
    std::string settleLink(size_t k) {
        const Handle(Geom_Curve)& curve = curves[k];
        std::vector<Piece> settled;
        for (size_t i = 0; i < pieces[k].size(); ++i) {
            Piece p = pieces[k][i];
            if (p.held >= 0) {
                const Rim& r = rims[p.held][p.rim];
                const double close = hbReach(r.e);
                double at[2], k0, k1;
                BRep_Tool::Range(links[k].edge, k0, k1);
                std::vector<double> cuts;
                for (int side = 0; side < 2; ++side) {
                    gp_Pnt E; gp_Vec T;
                    curve->D1(side ? p.b : p.a, E, T);
                    if ((side ? p.b : p.a) == (side ? k1 : k0)) T = jointWay(k, side == 1, T);
                    double w = p.wa;
                    bool cut = false;
                    if (!build.heldAt(links[k], p.held, r.of, walls[!p.held][k][p.on[!p.held]], r.c, E, T.Normalized(), side ? p.b : p.a, w, cut).ok) return "the wall's far edge couldn't be followed";
                    const gp_Pnt q = r.c->Value(w);
                    if (w <= r.w0 || q.Distance(r.c->Value(r.w0)) <= close) w = r.w0;
                    else if (w >= r.w1 || q.Distance(r.c->Value(r.w1)) <= close) w = r.w1;
                    else {
                        bool have = false;
                        for (double c : rimCuts[p.held][p.rim]) if (r.c->Value(c).Distance(q) <= close) { w = c; have = true; }
                        if (!have && !(((side ? p.b : p.a) == (side ? k1 : k0)) && isEnd(k, side == 1))) cuts.push_back(w); // past the chain's own end the contact runs on along it
                    }
                    at[side] = w;
                }
                if (r.c->Value(at[0]).Distance(r.c->Value(at[1])) <= close) { // it only touches the border at a point
                    // The border's next piece starts a little before the edge's end, or after its start: held on along the one beside it.
                    if (!settled.empty() && settled.back().held == p.held) { settled.back().b = p.b; continue; }
                    if (settled.empty() && i + 1 < pieces[k].size() && pieces[k][i + 1].held == p.held) { pieces[k][i + 1].a = p.a; continue; }
                    // Else a size that grows to the wall's height right at an end.
                    const State mid = look(k, (p.a + p.b) / 2);
                    p.held = p.rim = -1;
                    p.on[0] = mid.on[0]; p.on[1] = mid.on[1];
                } else {
                    for (int i = 0; i <= 8 && !holds; ++i) holds = isPast(look(k, p.a + (p.b - p.a) * i / 8), p.held); // really past it somewhere, not just level
                    p.wa = at[0]; p.wb = at[1];
                    auto& all = rimCuts[p.held][p.rim];
                    all.insert(all.end(), cuts.begin(), cuts.end());
                }
            }
            if (!settled.empty() && p.held < 0 && settled.back().held < 0 && settled.back().on[0] == p.on[0] && settled.back().on[1] == p.on[1]) settled.back().b = p.b;
            else settled.push_back(p);
        }
        pieces[k] = settled;
        return {};
    }
    void print() {
        for (size_t k = 0; k < links.size(); ++k) for (const Piece& p : pieces[k]) {
            if (pieces[k].size() == 1 && p.held < 0 && !p.on[0] && !p.on[1]) continue;
            const BRepAdaptor_Curve c(links[k].edge);
            const gp_Pnt a = c.Value(p.a), b = c.Value(p.b);
            std::printf("    edge %zu, (%.5g %.5g %.5g) to (%.5g %.5g %.5g): on walls %d and %d", k, a.X() * 1e3, a.Y() * 1e3, a.Z() * 1e3, b.X() * 1e3, b.Y() * 1e3, b.Z() * 1e3, p.on[0], p.on[1]);
            if (p.held >= 0) { const Rim& r = rims[p.held][p.rim]; const gp_Pnt q = r.c->Value(p.wa), z = r.c->Value(p.wb); std::printf(", held on side %d, (%.5g %.5g %.5g) to (%.5g %.5g %.5g)", p.held, q.X() * 1e3, q.Y() * 1e3, q.Z() * 1e3, z.X() * 1e3, z.Y() * 1e3, z.Z() * 1e3); }
            std::printf("\n");
        }
    }
    // Free up to its edge's end, a contact may still pass the wall's far border before it comes to the corner: it's held from where it
    // crosses it, a piece of its own past that end, along the edge's curve.
    std::string holdPastEnds() {
        for (size_t k = 0; k < links.size() && mayHold; ++k) for (bool atEnd : {false, true}) for (int s = 0; s < 2 && isEnd(k, atEnd); ++s) for (size_t i = 0; i < rims[s].size(); ++i) {
            Piece& p = atEnd ? pieces[k].back() : pieces[k].front();
            const Rim& r = rims[s][i];
            TopoDS_Vertex v0, v1, corner; // where that border starts: the far end of the edge that goes on from the chain's
            TopExp::Vertices(TopoDS::Edge(links[k].edge.Oriented(TopAbs_FORWARD)), v0, v1);
            for (TopExp_Explorer x(r.of, TopAbs_EDGE); x.More() && corner.IsNull(); x.Next()) {
                TopoDS_Vertex a, b, c;
                TopExp::Vertices(TopoDS::Edge(x.Current()), a, b);
                if (const TopoDS_Vertex& V = atEnd ? v1 : v0; !isChain(x.Current()) && (V.IsSame(a) || V.IsSame(b)) && TopExp::CommonVertex(TopoDS::Edge(x.Current()), r.e, c)) corner = c;
            }
            if (corner.IsNull() || p.held >= 0 || !walls[s][k][p.on[s]].IsSame(r.of)) continue;
            const double from = atEnd ? p.b : p.a, end = TopExp::FirstVertex(r.e).IsSame(corner) ? r.w0 : r.w1, close = hbReach(r.e);
            gp_Pnt E; gp_Vec T;
            // The free contact at u, how far past the border it is, and the nearest place there.
            auto past = [&](double u, double& w) {
                curves[k]->D1(u, E, T);
                bool cut = false;
                const HbSection sec = links[k].rollOn(E, T.Normalized(), u, cut, walls[0][k][p.on[0]], walls[1][k][p.on[1]]);
                if (!sec.ok || sec.pieces.size() != 1) return -1e300;
                const gp_Pnt q = sec.pieces[0]->Value(s ? sec.pieces[0]->LastParameter() : sec.pieces[0]->FirstParameter());
                gp_Pnt at; gp_Vec d;
                if (!hbSquareTo(r.c, q, w)) return -1e300;
                r.c->D1(w, at, d);
                return -gp_Vec(at, q).Dot(hbInwardAlong(r.of, r.e, w, at, d.Normalized(), build.probe));
            };
            auto heldTo = [&](double u, double& w) { // the ball held to it instead
                curves[k]->D1(u, E, T);
                bool cut = false;
                return build.heldAt(links[k], s, r.of, walls[!s][k][p.on[!s]], r.c, E, T.Normalized(), u, w, cut).ok;
            };
            double w = end;
            if (!(past(from, w) <= 0) || !heldTo(from, w)) continue;
            // Where the ball so held is on the corner itself.
            const double way = w > end ? 1 : -1, step = (atEnd ? 1 : -1) * r.c->Value(w).Distance(r.c->Value(end)) / (4 * T.Magnitude());
            if (std::abs(w - end) == 0 || step == 0) continue;
            double in = from, out = from, was = w;
            bool on = true;
            for (int j = 0; j < 64 && on && (w - end) * way > 0; ++j) { in = out; was = w; out += step; on = heldTo(out, w); }
            if (!on || (w - end) * way > 0) continue;
            const double at = hbRoot(in, (was - end) * way, out, (w - end) * way, 1e-12 / T.Magnitude(), [&](double u) { double x = was; return heldTo(u, x) ? (x - end) * way : 0; });
            double there = end, first = end;
            const double over = past(at, there);
            if (!(over > kHbSame)) continue; // it comes to the corner before that border
            const double cross = hbRoot(from, past(from, first), at, over, 1e-12 / T.Magnitude(), [&](double u) { double x = end; return past(u, x); }), stop = (cross + at) / 2;
            past(cross, first);
            double last = first;
            if (r.c->Value(first).Distance(r.c->Value(end)) <= close || !heldTo(stop, last)) continue;
            for (double c : rimCuts[s][i]) if (r.c->Value(c).Distance(r.c->Value(first)) <= close) first = c;
            if (std::find(rimCuts[s][i].begin(), rimCuts[s][i].end(), first) == rimCuts[s][i].end()) rimCuts[s][i].push_back(first);
            Piece held{cross, stop, {p.on[0], p.on[1]}, s, (int)i, first, last};
            if (!atEnd) { std::swap(held.a, held.b); std::swap(held.wa, held.wb); }
            (atEnd ? p.b : p.a) = cross;
            pieces[k].insert(atEnd ? pieces[k].end() : pieces[k].begin(), held);
            holds = true;
        }
        return {};
    }
    std::string cutEdges() {
        for (size_t k = 0; k < links.size(); ++k) {
            double e0, e1;
            BRep_Tool::Range(links[k].edge, e0, e1);
            std::vector<double> at;
            for (size_t i = 0; i + 1 < pieces[k].size(); ++i) if (const double b = pieces[k][i].b; b > e0 && b < e1) at.push_back(b); // the others are past its ends
            if (!at.empty()) cutAt.push_back({links[k].edge, at});
        }
        for (int s = 0; s < 2; ++s) for (size_t i = 0; i < rims[s].size(); ++i) if (!rimCuts[s][i].empty()) { std::sort(rimCuts[s][i].begin(), rimCuts[s][i].end()); cutAt.push_back({rims[s][i].e, rimCuts[s][i]}); }
        before = build.faces;
        if (!cutAt.empty()) {
            if (!hbSplitEdges(build.shape, build.faces, cutAt, parts)) return "an edge couldn't be cut where the blend changes walls";
            for (size_t i = 0; i < cutAt.size(); ++i) build.splitLog.push_back({cutAt[i].first, parts[i]});
            now.Clear();
            TopExp::MapShapesAndAncestors(build.shape, TopAbs_EDGE, TopAbs_FACE, now);
        }
        return {};
    }
    std::string newLinks() {
        std::vector<HbLink> out;
        for (size_t k = 0; k < links.size(); ++k) {
            std::vector<HbLink> mine;
            for (const Piece& p : pieces[k]) {
                const HbLink& was = links[k];
                HbLink L = was;
                if (!mine.empty()) L.name += "/s" + std::to_string(mine.size()); // a chain edge's pieces: its own name, then /s1, /s2...
                double e0, e1;
                BRep_Tool::Range(was.edge, e0, e1);
                L.edge = partAt(was.edge, std::clamp((p.a + p.b) / 2, e0, e1));
                if (p.a < e0 || p.b > e1) L.spine = curves[k];
                if (!L.spine.IsNull()) { L.s0 = p.a; L.s1 = p.b; }
                L.Fa = faceNow(L.edge, was.Fa);
                L.Fb = faceNow(L.edge, was.Fb);
                if (L.Fa.IsNull() || L.Fb.IsNull() || L.Fa.IsSame(L.Fb)) return "the edge is gone";
                for (int s = 0; s < 2; ++s) { L.on[s] = walls[s][k][p.on[s]]; if (p.on[s]) L.straight = false; }
                if (p.held >= 0) {
                    const Rim& r = rims[p.held][p.rim];
                    L.heldOn = p.held;
                    L.brink = partAt(r.e, (p.wa + p.wb) / 2);
                    L.brinkOf = faceNow(L.brink, r.of);
                    if (L.brinkOf.IsNull()) return "the wall is gone";
                    L.rim = r.c;
                    L.ua = p.a; L.ub = p.b; L.wa = p.wa; L.wb = p.wb;
                    L.on[p.held] = r.of;
                    L.straight = L.straight && BRepAdaptor_Curve(r.e).GetType() == GeomAbs_Line;
                }
                // Found before the cuts, which made every face beside one anew: one that's no longer the body's has no "other side". Not own: that goes with the whole edge.
                for (TopoDS_Face* F : {&L.on[0], &L.on[1]}) for (size_t i = 0; i < before.size(); ++i) if (before[i].face.IsSame(*F)) { *F = build.faces[i].face; break; }
                build.bindSection(L);
                mine.push_back(L);
            }
            if (links[k].rev) std::reverse(mine.begin(), mine.end());
            out.insert(out.end(), mine.begin(), mine.end());
        }
        links = out;
        return {};
    }
};

double BlendBuilder::lengthOf(const HbLink& L) { return GCPnts_AbscissaPoint::Length(BRepAdaptor_Curve(L.edge)); }

// Links between the same two walls led by the ball's own centre, from one place to the next; before, after: it runs on
// past that end. sense: which way along the walls' common direction it goes, 0 where nothing says: the shorter way.
// touch: the point it's known to touch on a side at the first and the last place. With the ball's centre past a round
// wall's axis, the nearest point would be on that wall's far side.
std::string BlendBuilder::ride(std::vector<HbLink>& run, const std::vector<gp_Pnt>& places, const std::array<HbKnown, 2>& touch, double sense, bool ridge, bool before, bool after, double past0, double past1) {
    const HbLink L = run[0];
    const gp_Pnt from = places.front(), to = places.back();
    const double r = f.radius * scale, in = ridge ? -r : r; // from a wall to the centre, along its normal
    const double wide = from.Distance(to);
    if (wide <= kHbSame) return "a corner is exactly as tight as the blend";
    double length = wide + r; // more than it can have to go
    for (const HbLink& M : run) { length += lengthOf(M); for (const auto* more : {&M.before, &M.after}) for (const HbLink& N : *more) length += lengthOf(N); }
    // The centre's way from C, towards `way` of the walls' common direction, until it passes `end` or has gone `most`.
    struct Step { gp_Pnt C; std::array<gp_Pnt2d, 2> on; }; // and where the ball touches the walls there
    auto feet = [&](const gp_Pnt& C, gp_Vec n2[2]) {
        Step at{C, {}};
        for (int j = 0; j < 2; ++j) {
            const bool first = touch[0].side == j && C.IsEqual(from, 0), last = touch[1].side == j && C.IsEqual(to, 0);
            n2[j] = faceNormalAt(j ? L.Fb : L.Fa, first ? touch[0].at : last ? touch[1].at : C, nullptr, &at.on[j]);
        }
        return at;
    };
    auto stepAt = [&](const gp_Pnt& C) { gp_Vec n2[2]; return feet(C, n2); };
    auto march = [&](const gp_Pnt& start, double way, const gp_Pnt* end, double most, std::vector<Step>& steps) {
        gp_Pnt C = start;
        gp_Vec n2[2];
        std::array<gp_Pnt2d, 2> on = feet(C, n2).on;
        gp_Vec na = n2[0], nb = n2[1];
        double gone = 0, step = std::min(wide / 24, r / 8);
        for (int i = 0; i < 4000 && gone < most; ++i) {
            gp_Vec d = na.Crossed(nb);
            if (d.Magnitude() < 1e-9) return false;
            d = d.Normalized() * way;
            if (end && C.Distance(*end) <= 1.5 * step && gp_Vec(C, *end).Dot(d) <= step * 1.001 && gp_Vec(C, *end).Dot(d) >= 0) { steps.push_back(stepAt(*end)); return true; }
            gp_Pnt a2, b2; gp_Vec na2, nb2; std::array<gp_Pnt2d, 2> on2;
            const gp_Pnt E = C.Translated(d * step);
            if (!hbRoll(HbTouch(L.Fa, on[0], in), HbTouch(L.Fb, on[1], in), E, d, r, a2, b2, na2, nb2, on2.data())) { if (!end) return true; if ((step /= 2) < 1e-3 * wide / 24) return false; continue; }
            const gp_Pnt C2 = a2.Translated(na2 * in);
            if (C2.Distance(E) > step) { if ((step /= 2) < 1e-3 * wide / 24) return !end; continue; }
            gone += C.Distance(C2);
            C = C2; na = na2; nb = nb2; on = on2;
            steps.push_back({C, on});
        }
        return !end;
    };
    std::vector<Step> best;
    std::vector<size_t> marks; // where along it each place is
    auto go = [&](double way, bool back) { // back: from the last place to the first
        std::vector<Step> steps{stepAt(back ? to : from)};
        std::vector<size_t> at{0};
        for (size_t i = 1; i < places.size(); ++i) {
            if (!march(steps.back().C, way, &places[back ? places.size() - 1 - i : i], 8 * length, steps)) return;
            at.push_back(steps.size() - 1);
        }
        if (!best.empty() && steps.size() >= best.size()) return;
        if (back) { std::reverse(steps.begin(), steps.end()); std::reverse(at.begin(), at.end()); for (size_t& i : at) i = steps.size() - 1 - i; }
        best = steps;
        marks = at;
        sense = back ? -way : way;
    };
    if (sense != 0) go(sense, false);
    else {
        const bool back = faceNormalAt(L.Fa, from).Crossed(faceNormalAt(L.Fb, from)).Magnitude() < 1e-9; // the walls run on into one another there and don't say which way: from the other end
        for (double way : {1.0, -1.0}) go(way, back);
    }
    if (best.empty()) return "the ball doesn't go from one wall to the next";
    std::vector<Step> pre, post;
    gp_Pnt a, b;
    if (before) { faceNormalAt(L.Fa, from, &a); faceNormalAt(L.Fb, from, &b); march(from, -sense, nullptr, 3 * std::max(a.Distance(b), r / 4) + past0, pre); }
    if (after) { faceNormalAt(L.Fa, to, &a); faceNormalAt(L.Fb, to, &b); march(to, sense, nullptr, 3 * std::max(a.Distance(b), r / 4) + past1, post); }
    std::vector<Step> whole(pre.rbegin(), pre.rend());
    whole.insert(whole.end(), best.begin(), best.end());
    whole.insert(whole.end(), post.begin(), post.end());
    for (size_t i = 0; i < run.size(); ++i) {
        HbLink& M = run[i];
        std::vector<Step> all = whole;
        size_t i0 = pre.size() + marks[i], i1 = pre.size() + marks[i + 1];
        if (M.rev) { std::reverse(all.begin(), all.end()); const size_t j0 = all.size() - 1 - i1, j1 = all.size() - 1 - i0; i0 = j0; i1 = j1; }
        std::vector<double> t, xyz;
        // Measured by what goes furthest, the centre or a contact: round a corner nearly as tight as the ball the centre hardly moves,
        // and a face with that as its length came out so flat in its own parameters that it got no game mesh.
        const Handle(Geom_Surface) wall[2] = {BRep_Tool::Surface(M.Fa), BRep_Tool::Surface(M.Fb)};
        gp_Pnt was[3];
        for (size_t j = 0; j < all.size(); ++j) {
            const gp_Pnt at[3] = {all[j].C, wall[0]->Value(all[j].on[0].X(), all[j].on[0].Y()), wall[1]->Value(all[j].on[1].X(), all[j].on[1].Y())};
            t.push_back(j ? t.back() + std::max({at[0].Distance(was[0]), at[1].Distance(was[1]), at[2].Distance(was[2])}) : 0);
            std::copy(at, at + 3, was);
            xyz.insert(xyz.end(), {all[j].C.X(), all[j].C.Y(), all[j].C.Z()});
        }
        M.spine = hbSpline(t, xyz);
        if (M.spine.IsNull()) return "the ball's way couldn't be followed";
        M.s0 = t[i0]; M.s1 = t[i1];
        M.tip[0] = {all[i0].C}; M.tip[1] = {all[i1].C};
        M.on[0] = M.Fa; M.on[1] = M.Fb;
        M.straight = false;
        M.led = true;
        M.sectionAt = [&f = f, scale = scale, r, in, ridge, Fa = M.Fa, Fb = M.Fb, t, all](const gp_Pnt& E, const gp_Vec& T, double, double u, bool& cut) {
            HbSection q;
            cut = ridge;
            if (u < t.front() || u > t.back()) return q;
            const Step& near2 = all[std::min<size_t>(std::upper_bound(t.begin(), t.end(), u) - t.begin(), t.size() - 1)];
            gp_Pnt a, b; gp_Vec na, nb;
            if (!hbRoll(HbTouch(Fa, near2.on[0], in), HbTouch(Fb, near2.on[1], in), E, T, r, a, b, na, nb)) return q;
            q.centre = a.Translated(na * in);
            q.middle = q.centre.Translated((na + nb) * -in);
            q.pieces = {hbBallSection(f, scale, a, b, q.centre, na.Crossed(nb), q.middle)};
            q.ok = !q.pieces[0].IsNull();
            q.ball = true;
            return q;
        };
    }
    return {};
}

// Up the seam of two rounds to the point where they run on smoothly into one another: planes square to the seam swing
// back there faster than the ball goes on, once it's more than half as large as the rounds.
std::string BlendBuilder::rideTip(HbChain& chain) {
    for (int e = 0; e < 2; ++e) {
        if (!chain.pinch[e] || chain.narrows[e] || chain.links.size() < 2) continue;
        const HbLink& M = e ? chain.links[chain.links.size() - 2] : chain.links[1];
        HbLink& L = e ? chain.links.back() : chain.links.front();
        double a, b; gp_Pnt E; gp_Vec T;
        const Handle(Geom_Curve) c = BRep_Tool::Curve(M.edge, a, b);
        const double u = (e == 1) != M.rev ? b : a;
        c->D1(u, E, T);
        bool cut = true;
        const HbSection at = M.sectionAt(E, hbAlongWalls(M.Fa, M.Fb, E, T), 0, u, cut);
        if (!at.ok || !at.ball) continue;
        const gp_Pnt tip = chain.tipBall(e);
        if (at.centre.Distance(tip) <= kHbSame) continue; // it stands still
        std::vector<HbLink> one{L};
        if (const std::string err = ride(one, {e ? at.centre : tip, e ? tip : at.centre}, {}, 0, cut, false, false); !err.empty()) return err;
        L = one[0];
    }
    return {};
}

TopoDS_Vertex BlendBuilder::endOf(const HbLink& L, bool last) { TopoDS_Vertex a, b; TopExp::Vertices(TopoDS::Edge(L.edge.Oriented(TopAbs_FORWARD)), a, b); return last != L.rev ? b : a; }

// Its centre there and the point it touches, between two edges in a row. in: from a wall to the centre, along its normal.
// border, at: the edge between the two walls, and where on it.
std::string BlendBuilder::onBorder(const HbLink& L, const HbLink& M, double in, gp_Pnt& C, gp_Pnt& touch, TopoDS_Edge& border, double& at) {
    const bool sameA = L.Fa.IsSame(M.Fa), sameB = L.Fb.IsSame(M.Fb);
    if (!sameA && !sameB) return "both walls change at once beside a corner tighter than the blend";
    const TopoDS_Face F = sameA ? L.Fa : L.Fb, W = sameA ? L.Fb : L.Fa, X = sameA ? M.Fb : M.Fa;
    const TopoDS_Vertex V = endOf(L, true);
    TopTools_IndexedDataMapOfShapeListOfShape now;
    TopExp::MapShapesAndAncestors(shape, TopAbs_EDGE, TopAbs_FACE, now);
    TopoDS_Edge g;
    for (TopExp_Explorer x(W, TopAbs_EDGE); x.More() && g.IsNull(); x.Next()) {
        const TopoDS_Edge e = TopoDS::Edge(x.Current().Oriented(TopAbs_FORWARD));
        TopoDS_Vertex a, b;
        TopExp::Vertices(e, a, b);
        if ((!a.IsSame(V) && !b.IsSame(V)) || !now.Contains(e)) continue;
        for (TopTools_ListOfShape::Iterator it(now.FindFromKey(e)); it.More(); it.Next()) if (it.Value().IsSame(X)) g = e;
    }
    if (g.IsNull()) return "no edge between two walls beside a corner tighter than the blend";
    double w0, w1;
    const Handle(Geom_Curve) c = BRep_Tool::Curve(g, w0, w1);
    if (!TopExp::FirstVertex(g).IsSame(V)) std::swap(w0, w1);
    // The edge lies a hair off both walls, so the ball is set on one of them itself: the one it swings round fastest. Next to a
    // round wall's axis that hair moved the contact 10 um along the wall.
    auto swing = [&](const TopoDS_Face& G) { HbTouch g(G, c->Value(w0), in); return g.place() ? g.cu.Crossed(g.cv).Magnitude() / (g.du / g.su).Crossed(g.dv / g.sv).Magnitude() : 1.0; };
    const TopoDS_Face on = swing(X) < swing(W) ? X : W;
    auto off = [&](double w) { const gp_Vec n = faceNormalAt(on, c->Value(w), &touch); C = touch.Translated(n * in); gp_Pnt q; const gp_Vec m = faceNormalAt(F, C, &q); return gp_Vec(q, C).Dot(m) - in; };
    const double at0 = off(w0);
    at = w0;
    double lo = w0, hi = w0, offLo = at0, offHi = at0;
    for (int i = 1; i <= 128 && hi == w0 && at0 != 0; ++i) { const double w = w0 + (w1 - w0) * i / 128, d = off(w); if (d * at0 <= 0) { hi = w; offHi = d; } else { lo = w; offLo = d; } }
    if (at0 != 0 && hi == w0) return "the ball doesn't reach the walls beside a corner";
    if (at0 != 0) at = offHi == 0 ? hi : hbRoot(lo, offLo, hi, offHi, 0, off);
    off(at);
    border = g;
    return {};
}

// Round a corner tighter than the ball, planes square to the edge swing back faster than the ball goes on, and past
// some of them no ball is found, though it does roll through: there the chain follows the ball's centre instead of its
// edges. Where one wall gives way to the next, the ball touches the edge between them: that gives its place exactly.
// From one such place to the next its centre goes where the two walls, each moved in by the radius, cross.
// The same where a plane square to the edge does hold a ball, but not the one touching that border: on slanted walls the
// contact passes the border a little before or after the edge does, and left a sliver between them. There the edges
// are followed as before if the ball's own way can't be.
    // Edges one after another between the same two walls lie on one way of the ball: one face takes them all.
// Where two of those meet a little aside of a square section, the blend is led by the ball instead of the edge: by the way its centre goes.
class BlendBuilder::BallWay {
public:
    BallWay(BlendBuilder& build, HbChain& chain) : build(build), chain(chain), links(chain.links), r(build.f.radius * build.scale) {}
    std::string run() {
        look();
        if (!group() || !isAside() || !findBorders()) return why;
        for (int k = 0; k < n; ++k) if (!(from[k].Distance(to[k]) <= kHbSame ? stand(k) : roll(k))) return why;
        links = out;
        return {};
    }

private:
    static bool sameWalls(const HbLink& L, const HbLink& M) { return L.Fa.IsSame(M.Fa) && L.Fb.IsSame(M.Fb); }
    static bool ballAt(const HbLink& L, const gp_Pnt& E, const gp_Vec& T, double u, gp_Pnt& C) { bool cut = true; const HbSection q = L.rollOn(E, T, u, cut, L.Fa, L.Fb); C = q.centre; return q.ok && q.ball; }
    static gp_Vec dirAt(const HbLink& L, bool last, gp_Pnt& E, double& u) { double a, b; const Handle(Geom_Curve) c = BRep_Tool::Curve(L.edge, a, b); gp_Vec T; u = last != L.rev ? b : a; c->D1(u, E, T); return T.Magnitude() < 1e-300 ? T : T.Normalized() * (L.rev ? -1 : 1); }
    bool cannot(const std::string& said) { // left to the edge, unless there's a place on that where no ball fits
        if (lost) why = said; else links = was;
        return false;
    }
    BlendBuilder& build;
    HbChain& chain;
    std::vector<HbLink>& links;
    std::vector<HbLink> was, out;
    const double r;
    std::string why;
    bool ridge = true, any = false, lost = false; // lost: no ball at some place along the edges
    std::vector<std::array<HbLink, 2>> ends;      // each group's first and last edge
    int n = 0;
    double in = 0;                                // from a wall to the centre, along its normal
    std::vector<gp_Pnt> from, to, touch0, touch1; // the centre where each group starts and ends, and where it touches a border there
    std::vector<int> side0, side1;                // on which side
    std::vector<std::pair<TopoDS_Edge, double>> border; // after each group: the edge between the walls, and where on it
    struct Passes { gp_Pnt C, touch; TopoDS_Edge on; double at = 0; std::string why; }; // where the ball goes from one group's walls to the next's
    std::vector<std::optional<Passes>> passes;
    const Passes& passAfter(int k) {
        std::optional<Passes>& p = passes[k];
        if (!p) { p.emplace(); p->why = build.onBorder(ends[k][1], ends[(k + 1) % n][0], in, p->C, p->touch, p->on, p->at); }
        return *p;
    }

    void look() { // the edges side by side: each keeps its own sections (bindRoll), and an answer depends on the question alone
        struct Seen { bool ridge = true, any = false, lost = false; };
        std::vector<Seen> seen(links.size());
        const bool all = sideBySide(links.size(), [&](size_t k) {
            const HbLink& L = links[k];
            auto& [ridge, any, lost] = seen[k];
            std::optional<LastFeet> feet;
            if (!LastFeet::current()) feet.emplace(false); // on a core of its own
            if ((chain.pinch[0] && &L == &chain.links.front()) || (chain.pinch[1] && &L == &chain.links.back())) return; // it may stand still there
            double e0, e1;
            const Handle(Geom_Curve) c = BRep_Tool::Curve(L.edge, e0, e1);
            for (int i = 0; i <= 8; ++i) {
                gp_Pnt E; gp_Vec T;
                c->D1(e0 + (e1 - e0) * i / 8, E, T);
                bool cut = true;
                if (T.Magnitude() > 1e-300 && L.rollOn(E, T.Normalized(), e0 + (e1 - e0) * i / 8, cut, L.Fa, L.Fb).ok) { ridge = cut; any = true; } else lost = true;
            }
        });
        if (!all) throw Standard_Failure("the walls beside an edge couldn't be searched");
        for (const Seen& q : seen) { if (q.any) ridge = q.ridge; any |= q.any; lost |= q.lost; }
    }
    bool group() {
        if (!any || std::all_of(links.begin(), links.end(), [&](const HbLink& L) { return sameWalls(L, links[0]); })) return false;
        was = links;
        while (chain.closed && sameWalls(links.front(), links.back())) std::rotate(links.begin(), links.begin() + 1, links.end());
        std::vector<HbLink> groups;
        for (size_t i = 0; i < links.size();) {
            size_t j = i + 1, main = i;
            for (; j < links.size() && sameWalls(links[i], links[j]); ++j) if (build.lengthOf(links[j]) > build.lengthOf(links[main])) main = j;
            HbLink L = links[main];
            L.before.assign(links.begin() + i, links.begin() + main);
            L.after.assign(links.begin() + main + 1, links.begin() + j);
            groups.push_back(L);
            ends.push_back({links[i], links[j - 1]});
            i = j;
        }
        links = groups;
        return true;
    }
    bool isAside() {
        n = (int)links.size();
        in = ridge ? -r : r;
        passes.resize(n);
        bool aside = lost;
        for (int k = 0; k < (chain.closed ? n : n - 1) && !aside; ++k) {
            gp_Pnt E; gp_Vec T; double a, b;
            const HbLink& L = ends[k][1];
            const Handle(Geom_Curve) c = BRep_Tool::Curve(L.edge, a, b);
            c->D1(L.rev ? a : b, E, T);
            aside = passAfter(k).why.empty() && std::abs(gp_Vec(E, passAfter(k).C).Dot(T.Normalized())) > kHbSame;
        }
        if (!aside) links = was;
        return aside;
    }
    bool findBorders() {
        from.resize(n); to.resize(n); touch0.resize(n); touch1.resize(n);
        side0.assign(n, -1); side1.assign(n, -1);
        border.resize(n);
        for (int k = 0; k < (chain.closed ? n : n - 1); ++k) {
            const int o = (k + 1) % n;
            const Passes& p = passAfter(k);
            if (!p.why.empty()) return cannot(p.why);
            to[k] = p.C; touch1[k] = p.touch; border[k] = {p.on, p.at};
            from[o] = to[k];
            touch0[o] = touch1[k];
            side1[k] = side0[o] = ends[k][1].Fa.IsSame(ends[o][0].Fa) ? 1 : 0;
        }
        if (!chain.closed) for (int e = 0; e < 2; ++e) {
            gp_Pnt E; double u;
            const HbLink& L = e ? ends.back()[1] : ends.front()[0];
            const gp_Vec T = dirAt(L, e == 1, E, u);
            if (!ballAt(L, E, T, u, e ? to[n - 1] : from[0])) return cannot("no ball at a chain's end");
        }
        return true;
    }
    // A corner exactly as tight as the blend: the ball turns on the spot, touching the round wall along an arc and the other at one point.
    bool stand(int k) {
        HbLink L = links[k];
        if (!chain.closed && (k == 0 || k == n - 1)) return cannot("a blend is exactly as large as the corner it ends on");
        const gp_Vec a(from[k], touch0[k]), b(to[k], touch1[k]);
        const double turn = a.Angle(b);
        if (turn <= 1e-9 || turn > M_PI - 1e-6) return cannot("a blend is exactly as large as the round end it goes round");
        const gp_Ax1 axis(from[k], gp_Dir(a.Crossed(b)));
        const bool round = !L.Fa.IsSame(chain.links[(k + n - 1) % n].Fa); // the round wall is on side a
        auto touchAt = [axis, turn, p0 = touch0[k], c0 = from[k], c1 = to[k]](double x) { return p0.Rotated(axis, turn * x).Translated(gp_Vec(c0, c1) * x); };
        std::vector<double> t, xyz;
        for (int i = 0; i <= 16; ++i) { const double x = L.rev ? 1 - i / 16.0 : i / 16.0; const gp_Pnt q = touchAt(x); t.push_back(turn * r * i / 16); xyz.insert(xyz.end(), {q.X(), q.Y(), q.Z()}); }
        L.spine = hbSpline(t, xyz);
        if (L.spine.IsNull()) return cannot("the ball's way couldn't be followed");
        L.s0 = 0; L.s1 = t.back();
        L.tip[0] = {L.rev ? to[k] : from[k]}; L.tip[1] = {L.rev ? from[k] : to[k]};
        L.on[0] = L.Fa; L.on[1] = L.Fb;
        L.straight = false;
        L.led = L.still = true;
        L.sectionAt = [&f = build.f, scale = build.scale, in = in, ridge = ridge, round, touchAt, c0 = from[k], c1 = to[k], other = round ? L.Fb : L.Fa, last = L.s1, rev = L.rev](const gp_Pnt&, const gp_Vec& T, double, double u, bool& cut) {
            HbSection q;
            cut = ridge;
            const double x = rev ? 1 - u / last : u / last;
            q.centre = c0.Translated(gp_Vec(c0, c1) * x);
            gp_Pnt a = touchAt(x), b;
            const gp_Vec nb = faceNormalAt(other, q.centre, &b), na = gp_Vec(a, q.centre) / in;
            if (!round) std::swap(a, b);
            q.middle = q.centre.Translated((na + nb) * -in);
            q.pieces = {hbBallSection(f, scale, a, b, q.centre, round ? na.Crossed(nb) : nb.Crossed(na), q.middle)};
            q.ok = !q.pieces[0].IsNull();
            q.ball = true;
            return q;
        };
        out.push_back(L);
        return true;
    }
    bool roll(int k) {
        HbLink L = links[k];
        // Which way it goes: at a border the contact passes onto this group's own wall (at the last one, off it). The walls'
        // surfaces go on past their borders, and round a ring the ball gets there the other way too, often sooner.
        const bool start = side0[k] >= 0;
        const int j = start ? side0[k] : side1[k];
        const gp_Pnt& C0 = start ? from[k] : to[k];
        gp_Vec n2[2]; gp_Pnt2d on[2]; // and where the ball touches the walls there
        for (int s = 0; s < 2; ++s) n2[s] = faceNormalAt(s ? L.Fb : L.Fa, s == j ? (start ? touch0[k] : touch1[k]) : C0, nullptr, &on[s]);
        const auto& [edge, w] = border[start ? (k + n - 1) % n : k];
        gp_Pnt p; gp_Vec along;
        BRepAdaptor_Curve(edge).D1(w, p, along);
        const TopoDS_Face& wall = j ? L.Fb : L.Fa;
        HbTouch foot(wall, on[j], in);
        if (along.Magnitude() < 1e-300 || !foot.place()) return cannot("the border between two walls has no direction where the ball touches it");
        const gp_Vec d = n2[0].Crossed(n2[1]);
        const double onto = foot.along(d).Dot(hbInwardAlong(wall, edge, w, p, along.Normalized(), build.probe));
        if (onto == 0) return cannot("the ball runs along the border between two walls");
        const double sense = (onto > 0) == start ? 1 : -1;
        // Its edges, a face each: where two meet, both end at the ball in the plane square to them there. One face for all
        // where there may be none, and at an open sheet's ends, whose border may slant past the last edge.
        std::vector<HbLink> run = L.before;
        run.push_back(L);
        run.back().before.clear(); run.back().after.clear();
        run.insert(run.end(), L.after.begin(), L.after.end());
        std::vector<gp_Pnt> stops{from[k]};
        if (lost || (build.sheet && !chain.closed && (k == 0 || k == n - 1))) run = {L};
        for (size_t i = 0; i + 1 < run.size(); ++i) {
            gp_Pnt E, C; double u;
            const gp_Vec T = dirAt(run[i], true, E, u);
            if (!ballAt(run[i], E, T, u, C)) return cannot("no ball where two edges meet");
            stops.push_back(C);
        }
        stops.push_back(to[k]);
        TopTools_IndexedDataMapOfShapeListOfShape now;
        if (build.sheet && !chain.closed && (k == 0 || k == n - 1)) TopExp::MapShapesAndAncestors(build.shape, TopAbs_EDGE, TopAbs_FACE, now);
        const std::string err = build.ride(run, stops, {HbKnown{side0[k], touch0[k]}, HbKnown{side1[k], touch1[k]}}, sense, ridge, !chain.closed && k == 0, !chain.closed && k == n - 1,
                                     build.sheet && !chain.closed && k == 0 ? hbOpeningAt(now, L, false).past : 0, build.sheet && !chain.closed && k == n - 1 ? hbOpeningAt(now, L, true).past : 0);
        if (!err.empty()) return cannot(err);
        out.insert(out.end(), run.begin(), run.end());
        return true;
    }
};

// Where a contact passes onto the next wall a little before or after the edge does, the short piece between lies on
// the walls of its neighbour: they're one ball's way, so one face. It goes along the neighbour's own curve run on (a
// line, a circle), or one through the points of both, to where its last ball is.
void BlendBuilder::joinPieces(HbChain& chain) {
    std::vector<HbLink>& links = chain.links;
    auto strays = [](const HbLink& L) { return L.heldOn < 0 && L.past[0].IsNull() && L.past[1].IsNull() && L.before.empty() && L.after.empty() && (!sameSurface(L.on[0], L.Fa) || !sameSurface(L.on[1], L.Fb)); };
    auto takes = [&](const HbLink& L, const HbLink& piece) { return L.heldOn < 0 && L.past[0].IsNull() && L.past[1].IsNull() && sameSurface(L.on[0], L.Fa) && sameSurface(L.on[1], L.Fb) && sameSurface(L.on[0], piece.on[0]) && sameSurface(L.on[1], piece.on[1]); };
    for (size_t turn = 0; chain.closed && turn < links.size() && strays(links[0]); ++turn) std::rotate(links.begin(), links.begin() + 1, links.end()); // so none is parted from its neighbour
    auto join = [&](size_t into, size_t from) {
        HbLink L = links[into];
        const HbLink piece = links[from];
        std::vector<HbLink> all = piece.before; // in the chain's order
        all.push_back(piece);
        all.back().before.clear(); all.back().after.clear();
        all.insert(all.end(), piece.after.begin(), piece.after.end());
        if (from > into) L.after.insert(L.after.end(), all.begin(), all.end()); else L.before.insert(L.before.begin(), all.begin(), all.end());
        double e0, e1, p0, p1;
        const Handle(Geom_Curve) curve = BRep_Tool::Curve(L.edge, e0, e1), next = BRep_Tool::Curve(piece.edge, p0, p1);
        if (L.spine.IsNull()) { L.spine = curve; L.s0 = e0; L.s1 = e1; }
        const bool high = (from > into) != L.rev, up = (from > into) != piece.rev; // at which end of its curve, and which way the piece runs from there
        const double a = up ? p0 : p1, b = up ? p1 : p0;
        gp_Pnt E; gp_Vec T;
        next->D1(b, E, T);
        if (T.Magnitude() < 1e-300) return false;
        bool cut = false;
        const HbSection last = piece.rollOn(E, T.Normalized(), b, cut, piece.on[0], piece.on[1]);
        if (!last.ok) return false;
        double& end = high ? L.s1 : L.s0;
        const GeomAdaptor_Curve kind(L.spine);
        if (kind.GetType() != GeomAbs_Line && kind.GetType() != GeomAbs_Circle && kind.GetType() != GeomAbs_Ellipse) {
            std::vector<double> t, at;
            auto put = [&](double u, const gp_XYZ& p) { t.push_back(u); at.insert(at.end(), {p.X(), p.Y(), p.Z()}); };
            gp_Pnt q; gp_Vec d, dd; // on past the end with the bend it has there: it only has to lead the ball smoothly
            L.spine->D2(end, q, d, dd);
            if (d.Magnitude() < 1e-300) return false;
            const int m = 32;
            const double step = (L.s1 - L.s0) / m;
            const int more = std::max(2, (int)std::ceil(1.5 * next->Value(a).Distance(next->Value(b)) / (d.Magnitude() * step)));
            if (more > m) return false;
            auto past = [&](int i) { const double h = (high ? 1 : -1) * step * i; put(end + h, q.XYZ() + d.XYZ() * h + dd.XYZ() * (h * h / 2)); };
            if (!high) for (int i = more; i > 0; --i) past(i);
            for (int i = 0; i <= m; ++i) { const double w = L.s0 + step * i; put(w, L.spine->Value(w).XYZ()); }
            if (high) for (int i = 1; i <= more; ++i) past(i);
            L.spine = hbSpline(t, at);
            if (L.spine.IsNull()) return false;
        }
        L.tip[high] = {last.centre};
        for (int e = 0; e < 2; ++e) if (!L.tip[e].empty()) { // both, as the curve may be a new one
            double& at = e ? L.s1 : L.s0;
            if (!hbSquareTo(L.spine, L.tip[e][0], at)) return false;
            L.spine->D1(at, E, T);
            const HbSection same = L.rollOn(E, T.Normalized(), at, cut, L.on[0], L.on[1]);
            if (!same.ok || same.centre.Distance(L.tip[e][0]) > kHbSolved) return false;
        }
        if (!(L.s1 > L.s0)) return false;
        links[into] = L;
        links.erase(links.begin() + from);
        return true;
    };
    for (size_t i = 0; i < links.size(); ++i) {
        if (!strays(links[i]) || (chain.closed && links.size() < 3)) continue;
        if (i + 1 < links.size() && takes(links[i + 1], links[i]) && join(i + 1, i)) { --i; continue; }
        if (i > 0 && takes(links[i - 1], links[i]) && join(i - 1, i)) --i;
    }            // On an open sheet the border may slant past a chain's last edge onto the one before: between the same two walls
    // they're one ball's way too, and the border then crosses one face.
    auto plain = [](const HbLink& L) { return L.heldOn < 0 && sameSurface(L.on[0], L.Fa) && sameSurface(L.on[1], L.Fb); };
    auto oneWay = [&](const HbLink& L, const HbLink& M) { return plain(L) && plain(M) && L.Fa.IsSame(M.Fa) && L.Fb.IsSame(M.Fb); };
    auto lengthOf = [](const HbLink& L) { return GCPnts_AbscissaPoint::Length(BRepAdaptor_Curve(L.edge)); };
    for (int e = 0; e < 2 && sheet && !chain.closed; ++e)
        while (links.size() > 1) {
            const size_t last = e ? links.size() - 1 : 0, next = e ? last - 1 : 1;
            if (!oneWay(links[last], links[next]) || lengthOf(links[last]) >= lengthOf(links[next]) || !join(next, last)) break;
        }
    for (size_t i = 0; i < links.size(); ++i) { // the pieces left of one edge, numbered along it
        int k = 0;
        for (size_t j = 0; j < links.size(); ++j) k += j != i && links[j].whole.IsSame(links[i].whole) && (links[i].rev ? j > i : j < i);
        links[i].name = links[i].base + (k ? "/s" + std::to_string(k) : "");
    }
}

// A rim round a whole circle but for one stretch where something stands on it. Where one contact passes clear of that and the other
// doesn't, the blend goes all the way round too, broken on that one side: one lap, from the middle of the edge back to there.
void BlendBuilder::closeRound(HbChain& chain, const TopoDS_Vertex& from0, const TopoDS_Vertex& to0) {
    if (sheet || ps > 0 || pe > 0 || chain.closed) return;
    for (int e = 0; e < 2; ++e) if (chain.cut[e] || chain.pinch[e] || chain.narrows[e]) return;
    double e0 = 0, e1 = 0;
    Handle(Geom_Circle) circle;
    size_t longest = 0; // of its edges, all on that one circle and between the same two walls
    for (size_t k = 0; k < chain.links.size(); ++k) {
        const HbLink& M = chain.links[k];
        double a, b;
        Handle(Geom_Curve) c = BRep_Tool::Curve(M.edge, a, b);
        if (const auto cut = Handle(Geom_TrimmedCurve)::DownCast(c); !cut.IsNull()) c = cut->BasisCurve();
        const Handle(Geom_Circle) own = Handle(Geom_Circle)::DownCast(c);
        if (own.IsNull() || !M.Fa.IsSame(chain.links[0].Fa) || !M.Fb.IsSame(chain.links[0].Fb)) return;
        if (!circle.IsNull() && (own->Location().Distance(circle->Location()) > kHbSolved || std::abs(own->Radius() - circle->Radius()) > kHbSolved || !own->Axis().IsParallel(circle->Axis(), kHbSquare))) return;
        if (k == 0 || b - a > e1 - e0) { circle = own; e0 = a; e1 = b; longest = k; }
    }
    // What stands there: the middle of the stretch between the edges' two ends is inside it. In the air a wall just ends there; on a face, both go on.
    auto onRim = [&](const gp_Pnt& p) {
        for (const HbLink& M : chain.links) { BRepAdaptor_Curve c(M.edge); const double a = c.FirstParameter(); if (ElCLib::InPeriod(ElCLib::Parameter(c.Circle(), p), a, a + 2 * M_PI) <= c.LastParameter()) return true; }
        return false;
    };
    const double w0 = ElCLib::Parameter(circle->Circ(), BRep_Tool::Pnt(from0)), w1 = ElCLib::Parameter(circle->Circ(), BRep_Tool::Pnt(to0));
    gp_Pnt middle = circle->Value((w0 + w1) / 2);
    if (onRim(middle)) middle = circle->Value((w0 + w1) / 2 + M_PI);
    if (onRim(middle) || BRepClass3d_SolidClassifier(shape, middle, kHbSame).State() != TopAbs_IN) return;
    HbLink L = chain.links[longest];
    if (!L.spine.IsNull() || L.heldOn >= 0) return;
    const gp_Ax1 axis = circle->Axis();
    for (const TopoDS_Face& F : {L.Fa, L.Fb}) { // both walls turn about its axis: every section is the one in the middle, turned
        const BRepAdaptor_Surface S(F, false);
        const auto same = [&](const gp_Ax1& a) { return a.Direction().IsParallel(axis.Direction(), kHbSquare) && gp_Lin(axis).Distance(a.Location()) <= kHbSolved; };
        const GeomAbs_SurfaceType kind = S.GetType();
        if (!(kind == GeomAbs_Plane ? S.Plane().Axis().Direction().IsParallel(axis.Direction(), kHbSquare) : kind == GeomAbs_Cylinder ? same(S.Cylinder().Axis()) : kind == GeomAbs_Cone ? same(S.Cone().Axis())
              : kind == GeomAbs_Torus ? same(S.Torus().Axis()) : kind == GeomAbs_Sphere ? gp_Lin(axis).Distance(S.Sphere().Location()) <= kHbSolved : kind == GeomAbs_SurfaceOfRevolution && same(S.AxeOfRevolution()))) return;
    }
    L.on[0] = L.Fa;
    L.on[1] = L.Fb;
    bindSection(L);
    auto ours = [&](const TopoDS_Edge& e) { return std::any_of(chain.links.begin(), chain.links.end(), [&](const HbLink& M) { return M.edge.IsSame(e); }); };
    const double from = (e0 + e1) / 2, lap = 2 * M_PI;
    gp_Pnt E; gp_Vec T;
    circle->D1(from, E, T);
    bool cuts = true;
    HbSection mid = L.sectionAt(E, T.Normalized(), 0.5, from, cuts);
    if (!mid.ok || mid.pieces.size() != 1) return;
    mid.on.reset();
    L.sectionAt = [mid, axis, from, cuts](const gp_Pnt&, const gp_Vec&, double, double u, bool& cut) {
        HbSection sec = mid;
        for (Handle(Geom_Curve)& c : sec.pieces) c = Handle(Geom_Curve)::DownCast(c->Rotated(axis, u - from));
        sec.middle.Rotate(axis, u - from);
        sec.centre.Rotate(axis, u - from);
        cut = cuts;
        return sec;
    };
    const gp_Pnt at[2] = {mid.pieces[0]->Value(mid.pieces[0]->FirstParameter()), mid.pieces[0]->Value(mid.pieces[0]->LastParameter())};
    bool breaks[2] = {false, false};
    for (int s = 0; s < 2; ++s) {
        const TopoDS_Face& W = L.on[s];
        const gp_Pnt centre = circle->Location().Translated(gp_Vec(circle->Axis().Direction()) * gp_Vec(circle->Location(), at[s]).Dot(gp_Vec(circle->Axis().Direction())));
        if (centre.Distance(at[s]) <= kHbSame || stateOn(W, at[s]) != TopAbs_IN) return;
        const Handle(Geom_Surface) S = BRep_Tool::Surface(W);
        const Handle(Geom2d_Curve) round = hbOnSurface(new Geom_Circle(gp_Ax2(centre, circle->Axis().Direction(), gp_Dir(gp_Vec(centre, at[s]))), centre.Distance(at[s])), 0, lap, S);
        if (round.IsNull()) return;
        double du, dv;
        hbTurns(S, du, dv);
        const int us = du > 0 ? 1 : 0, vs = dv > 0 ? 1 : 0;
        for (TopExp_Explorer x(W, TopAbs_EDGE); x.More() && !breaks[s]; x.Next()) {
            const TopoDS_Edge e = TopoDS::Edge(x.Current());
            double f, l;
            const Handle(Geom2d_Curve) on = ours(e) || BRep_Tool::Degenerated(e) || BRep_Tool::IsClosed(e, W) ? Handle(Geom2d_Curve)() : BRep_Tool::CurveOnSurface(e, W, f, l);
            for (int a = -us; a <= us && !on.IsNull(); ++a) for (int b = -vs; b <= vs; ++b) breaks[s] = breaks[s] || !hbCrossings(Handle(Geom2d_Curve)::DownCast(round->Translated(gp_Vec2d(a * du, b * dv))), on, f, l, S).empty();
        }
    }
    if (breaks[0] == breaks[1]) return;
    L.spine = circle;
    L.s0 = from;
    L.s1 = from + lap;
    for (size_t k = 0; k < chain.links.size(); ++k) if (k != longest) L.after.push_back(chain.links[k]);
    chain.links = {L};
    chain.closed = true;
    chain.gap = breaks[1];
}

// The blends built all together, stitched to the faces round them. Edges running on smoothly are one strip; strips of
// one kind (all ridges or all hollows) meeting at a corner are built as one network. Where the two kinds meet, the
// fewer go first: then the others run on round the blend they left (a boss's upright edges, then its foot).
// An edge's two ends, its start first or, run through backward, its end.
static std::pair<TopoDS_Vertex, TopoDS_Vertex> hbEndsOf(const TopoDS_Edge& e, bool rev) { TopoDS_Vertex a, b; TopExp::Vertices(TopoDS::Edge(e.Oriented(TopAbs_FORWARD)), a, b); return rev ? std::make_pair(b, a) : std::make_pair(a, b); }
// Whether two edges run on smoothly from one another, at the end given of each.
static bool hbRunsOn(const TopoDS_Edge& a, bool aEnd, const TopoDS_Edge& b, bool bEnd) {
    auto away = [](const TopoDS_Edge& e, bool atEnd) { double a, l; const Handle(Geom_Curve) c = BRep_Tool::Curve(e, a, l); gp_Pnt p; gp_Vec d; c->D1(atEnd ? l : a, p, d); return atEnd ? d.Reversed() : d; }; // from that end into the edge
    return runsSmoothly(away(a, aEnd), away(b, bEnd).Reversed());
}

// The blends of edges that meet: strips of them, laid out on their walls, joined at their corners, and stitched into the body.
class BlendBuilder::Group {
public:
    Group(BlendBuilder& build, const std::vector<Item>& own, const std::vector<std::pair<TopoDS_Vertex, std::vector<End>>>& at, const Map& now) : build(build), own(own), at2(at), now(now) {}
    void run() {
        findChains();
        try {
            layOutChains();
            findCorners();
            rebuild();
        } catch (const Standard_Failure& e) { why = std::string("kernel exception: ") + typeid(e).name() + " " + e.what(); }
    }
    std::string why; // it couldn't be, if so
    bool holds = false;
    std::vector<HbChain> chains;
    std::vector<HbCorner> corners;
    std::vector<std::pair<TopoDS_Edge, std::vector<TopoDS_Edge>>> split; // edges cut on the way

private:
    // An end of an edge where its walls run on smoothly from one another: the blend shrinks to that point.
    bool pinched(const End& e) {
        const TopoDS_Edge& edge = own[e.item].be.edge;
        if (!ball || !now.Contains(edge)) return false;
        double a, b; gp_Pnt E; gp_Vec T;
        const Handle(Geom_Curve) c = BRep_Tool::Curve(edge, a, b);
        const double u = e.atEnd ? b : a;
        c->D1(u, E, T);
        if (T.Magnitude() < 1e-300) return false;
        gp_Vec in[2];
        for (int k = 0; k < 2; ++k) in[k] = hbInwardAlong(TopoDS::Face(k ? now.FindFromKey(edge).Last() : now.FindFromKey(edge).First()), edge, u, E, T.Normalized(), build.probe);
        return hbShrunk(in[0].Angle(in[1]), build.f.radius * build.scale);
    }
    // The strips: each edge followed both ways through every point where just two of them run on smoothly.
    const End* across(const End& e) {
        const TopoDS_Vertex v = e.atEnd ? hbEndsOf(own[e.item].be.edge, false).second : hbEndsOf(own[e.item].be.edge, false).first;
        for (const auto& [p, es] : at2) if (p.IsSame(v)) {
            if (es.size() != 2 || pinched(e)) return nullptr;
            const End& o = es[0].item == e.item && es[0].atEnd == e.atEnd ? es[1] : es[0];
            return hbRunsOn(own[e.item].be.edge, e.atEnd, own[o.item].be.edge, o.atEnd) && hbWallsRunOn(now, v, own[e.item].be.edge, own[o.item].be.edge) ? &o : nullptr;
        }
        return nullptr;
    }
    BlendBuilder& build;
    const std::vector<Item>& own;
    const std::vector<std::pair<TopoDS_Vertex, std::vector<End>>>& at2; // its points, with the edges that end there
    const Map& now;
    std::vector<TopoDS_Vertex> tips; // two for each chain
    const bool plainRound = build.f.kind == Kind::Fillet && !build.asymSize, ball = plainRound && build.f.profile == 0 && build.f.blendType != 1;

    void findChains() {
        std::vector<bool> used(own.size(), false);
        for (size_t i = 0; i < own.size() && why.empty(); ++i) {
            if (used[i]) continue;
            End first{(int)i, false};
            HbChain chain;
            for (size_t guard = 0; guard <= own.size(); ++guard) { // back to where it starts
                const End* o = across(first);
                if (!o) break;
                if (o->item == (int)i) { chain.closed = true; first = {(int)i, false}; break; }
                first = {o->item, !o->atEnd};
            }
            std::vector<std::pair<const BlendEdge*, bool>> line;
            for (End e = first;;) {
                if (used[e.item]) break;
                used[e.item] = true;
                line.push_back({&own[e.item].be, e.atEnd});
                const End* o = across({e.item, !e.atEnd});
                if (!o) break;
                e = *o;
            }
            why = build.linksOf(line, chain.links);
            tips.push_back(hbEndsOf(line.front().first->edge, line.front().second).first);
            tips.push_back(hbEndsOf(line.back().first->edge, line.back().second).second);
            for (int e = 0; e < 2; ++e) { // a line's item, by its edge
                const auto& [b, rev] = e ? line.back() : line.front();
                for (size_t i2 = 0; i2 < own.size(); ++i2) if (&own[i2].be == b) chain.pinch[e] = !chain.closed && pinched({(int)i2, rev != (e == 1)});
            }
            chain.off = ball ? build.f.radius * build.scale * (own[0].cut ? -1 : 1) : 0;
            chains.push_back(chain);
        }
    }
    // What each lies on; cutting an edge there renews the faces beside it.
    template <class Step> void eachChain(const Step& step) {
        for (size_t k = 0; k < chains.size() && why.empty(); ++k) {
            if (chains[k].gap >= 0) continue; // laid out already
            const std::vector<FaceRec> was = build.faces;
            const size_t cutBefore = build.splitLog.size();
            why = step(chains[k]);
            if (build.splitLog.size() == cutBefore) continue;
            split.insert(split.end(), build.splitLog.begin() + cutBefore, build.splitLog.end());
            auto renewFace = [&](TopoDS_Face& F) { for (size_t i = 0; i < was.size() && !F.IsNull(); ++i) if (was[i].face.IsSame(F)) { F = build.faces[i].face; break; } };
            for (size_t o = 0; o < chains.size() && why.empty(); ++o) if (o != k) for (HbLink& L : chains[o].links) {
                for (size_t i = cutBefore; i < build.splitLog.size(); ++i) if (build.splitLog[i].first.IsSame(L.edge) || (!L.brink.IsNull() && build.splitLog[i].first.IsSame(L.brink))) why = "one blend cuts another's edge";
                for (TopoDS_Face* F : {&L.Fa, &L.Fb, &L.own[0], &L.own[1], &L.on[0], &L.on[1], &L.brinkOf, &L.past[0], &L.past[1]}) renewFace(*F);
                for (HbLink& M : L.after) for (TopoDS_Face* F : {&M.Fa, &M.Fb}) renewFace(*F);
                if (!L.led && chains[o].gap < 0) build.bindSection(L); // the ball that leads it stays
                for (int e = 0; e < 2; ++e) if (!L.past[e].IsNull() && !L.past[e].IsSame(L.on[e])) hbEndPast(L, e);
            }
        }
    }
    // The one other blend at each end of a chain.
    BlendBuilder::Beside besideOf(const HbChain& c) const {
        const size_t k = &c - chains.data();
        BlendBuilder::Beside out{};
        for (size_t e = 2 * k; e < 2 * k + 2 && e < tips.size() && !c.closed; ++e) {
            int others = 0;
            for (size_t o = 0; o < tips.size(); ++o) if (o != e && !chains[o / 2].closed && tips[o].IsSame(tips[e])) { ++others; out[e % 2] = &chains[o / 2].linkAt(o % 2); }
            if (others != 1) out[e % 2] = nullptr;
        }
        return out;
    }
    void layOutChains() {
        eachChain([&](HbChain& c) { return build.shareOut(c); });
        for (size_t k = 0; k < chains.size() && why.empty(); ++k) // where another blend starts at its end, it stops there
            if (std::none_of(tips.begin(), tips.end(), [&](const TopoDS_Vertex& v) { const size_t i = &v - tips.data(); return i / 2 != k && (v.IsSame(tips[2 * k]) || v.IsSame(tips[2 * k + 1])); })) build.closeRound(chains[k], tips[2 * k], tips[2 * k + 1]);
        // Where one narrows to an end is laid out by itself: only its full-size part may follow the ball. Put back after.
        struct Narrowing { size_t chain; int e; };
        std::vector<Narrowing> narrowing;
        const size_t whole0 = chains.size();
        for (size_t k = 0; k < whole0 && why.empty(); ++k) for (int e = 0; e < 2; ++e) {
            if (!chains[k].narrows[e]) continue;
            std::vector<HbLink>& links = chains[k].links;
            auto full = [](const HbLink& L) { return L.share.law[L.share.piece].second == L.share.law[L.share.piece + 1].second; };
            size_t n = 0;
            while (n < links.size() && !full(e ? links[links.size() - 1 - n] : links[n])) ++n;
            if (n == links.size()) break; // none of it is its full size
            HbChain part;
            part.links.assign(e ? links.end() - n : links.begin(), e ? links.end() : links.begin() + n);
            links.erase(e ? links.end() - n : links.begin(), e ? links.end() : links.begin() + n);
            narrowing.push_back({k, e});
            chains[k].pinch[e] = chains[k].narrows[e] = false;
            chains.push_back(part);
        }
        if (ball && build.ps <= 0 && build.pe <= 0) eachChain([&](HbChain& c) { return !c.links[0].share.law.empty() && &c - chains.data() >= (std::ptrdiff_t)whole0 ? std::string() : BallWay(build, c).run(); });
        // The seam a blend shrinks to a point along is one face, led by the ball: planes square to it swing back past its start, onto the walls before it.
        std::vector<std::pair<int, int>> seams; // which chain and end; kept as chains of their own meanwhile, so their faces are renewed
        const size_t whole = chains.size();
        if (ball) for (int k = 0; k < (int)whole; ++k) for (int e = 0; e < 2; ++e) {
            if (!chains[k].pinch[e] || chains[k].narrows[e] || chains[k].links.size() < 2) continue;
            HbChain seam;
            seam.links = {e ? chains[k].links.back() : chains[k].links.front()};
            seam.links[0].on[0] = seam.links[0].Fa; seam.links[0].on[1] = seam.links[0].Fb;
            build.bindSection(seam.links[0]);
            chains[k].links.erase(e ? chains[k].links.end() - 1 : chains[k].links.begin());
            seams.push_back({k, e});
            chains.push_back(seam);
        }
        eachChain([&](HbChain& c) { return &c - chains.data() >= (std::ptrdiff_t)whole || c.led() ? std::string() : Layout(build, c.links, plainRound, holds).run(); });
        for (size_t i = 0; i < seams.size(); ++i) { HbChain& c = chains[seams[i].first]; c.links.insert(seams[i].second ? c.links.end() : c.links.begin(), chains[whole + i].links[0]); }
        chains.erase(chains.begin() + whole, chains.end());
        // Before any are joined: a joined piece runs on past its link's own edge, where nothing looks for such a face.
        eachChain([&](HbChain& c) { return c.led() ? std::string() : build.endBeyond(c, besideOf(c), true); });
        if (ball && why.empty()) for (HbChain& c : chains) if (!c.led() && !c.narrows[0] && !c.narrows[1]) build.joinPieces(c);
        eachChain([&](HbChain& c) { return c.led() ? std::string() : build.endBeyond(c, besideOf(c)); });
        for (size_t i = 0; i < narrowing.size(); ++i) {
            HbChain& c = chains[narrowing[i].chain];
            const std::vector<HbLink>& part = chains[whole0 + i].links;
            c.links.insert(narrowing[i].e ? c.links.end() : c.links.begin(), part.begin(), part.end());
            c.pinch[narrowing[i].e] = c.narrows[narrowing[i].e] = true;
        }
        chains.erase(chains.begin() + whole0, chains.end());
        eachChain([&](HbChain& c) { return build.rideTip(c); });
    }
    struct AtCorner { TopoDS_Edge edge; bool last = false; TopoDS_Face walls[2]; }; // a blend's own edge at a corner, which end of it is there, and its walls
    AtCorner atCorner(const std::pair<int, int>& end) const {
        const HbLink& L = chains[end.first].linkAt(end.second);
        return {L.edge, (end.second == 1) != L.rev, {L.Fa, L.Fb}};
    }
    // From one blend's wall round the corner, face after face, to the edge of the other (true, and the face it comes to it on) or to a sheet's open border.
    bool goRound(const Map& facesAt, const AtCorner& from, int s, const AtCorner& to, TopoDS_Face& F, HbRound& way) const {
        TopoDS_Edge e = from.edge;
        bool last = from.last;
        F = from.walls[s];
        for (int guard = 0; guard <= facesAt.Extent(); ++guard) {
            TopoDS_Edge next;
            bool nextLast = false;
            for (TopExp_Explorer w(F.Oriented(TopAbs_FORWARD), TopAbs_WIRE); w.More() && next.IsNull(); w.Next()) { // the edge beside it there
                std::vector<TopoDS_Edge> ring;
                for (BRepTools_WireExplorer x(TopoDS::Wire(w.Current()), TopoDS::Face(F.Oriented(TopAbs_FORWARD))); x.More(); x.Next()) if (!BRep_Tool::Degenerated(x.Current())) ring.push_back(x.Current());
                for (size_t i = 0; i < ring.size() && next.IsNull(); ++i) {
                    const TopoDS_Edge &a = ring[i], &b = ring[(i + 1) % ring.size()]; // a ends where b starts
                    const bool aLast = a.Orientation() == TopAbs_FORWARD, bLast = b.Orientation() != TopAbs_FORWARD;
                    if (a.IsSame(e) && aLast == last) { next = b; nextLast = bLast; }
                    else if (b.IsSame(e) && bLast == last) { next = a; nextLast = aLast; }
                }
            }
            if (next.IsNull()) return false;
            if (next.IsSame(to.edge) && nextLast == to.last) return true;
            e = next;
            last = nextLast;
            way.edges.push_back(e);
            TopoDS_Face G;
            for (TopTools_ListOfShape::Iterator it(facesAt.FindFromKey(e)); it.More(); it.Next()) if (!it.Value().IsSame(F)) G = TopoDS::Face(it.Value());
            if (G.IsNull()) { way.open = facesAt.FindFromKey(e).Extent() == 1; return false; }
            F = G;
            way.faces.push_back(F);
        }
        return false;
    }
    // What lies round a corner of two blends, on either side of them.
    std::string whatIsRound(HbCorner& c) const {
        Map facesAt;
        TopExp::MapShapesAndAncestors(build.shape, TopAbs_EDGE, TopAbs_FACE, facesAt);
        const AtCorner A = atCorner(c.ends[0]), D = atCorner(c.ends[1]);
        for (int s = 0; s < 2; ++s) {
            HbRound& way = c.round[s];
            way.side[0] = s;
            TopoDS_Face F;
            if (goRound(facesAt, A, s, D, F, way)) { way.side[1] = F.IsSame(D.walls[0]) ? 0 : 1; if (!way.faces.empty()) way.faces.pop_back(); }
            else if (!way.open) return "two blends meet at a point whose faces don't go round it once";
        }
        if (c.round[0].open && c.round[1].open) return "two blends meet at one point only, with a sheet's open border on either side";
        for (int s = 0; s < 2; ++s) if (HbRound& way = c.round[s]; way.open) { // from the other blend too, up to the opening
            HbRound back;
            TopoDS_Face F;
            way.side[1] = 1 - c.round[1 - s].side[1];
            if (goRound(facesAt, D, way.side[1], A, F, back) || !back.open) return "two blends meet at a point whose faces don't go round it once";
            way.edges.insert(way.edges.end(), back.edges.rbegin(), back.edges.rend());
            way.faces.insert(way.faces.end(), back.faces.rbegin(), back.faces.rend());
        }
        for (const HbRound& way : c.round) for (const TopoDS_Edge& e : way.edges) for (const HbChain& h : chains) for (const HbLink& L : h.links) if (L.edge.IsSame(e)) return "a blend that comes to nothing ends where two others meet";
        auto longer = [](const HbRound& a) { return a.open ? size_t(-1) : a.edges.size(); };
        if (longer(c.round[1]) < longer(c.round[0])) std::swap(c.round[0], c.round[1]);
        if (longer(c.round[1]) == 0) return "two blends meet with no edge between their walls";
        return {};
    }
    // Whether the edge runs on there from one chain to the other, past a step in the wall on one side: no corner then, each blend ends on the step.
    bool stepsAt(const TopoDS_Vertex& v, const std::pair<int, int>& a, const std::pair<int, int>& b) {
        const HbLink &L = chains[a.first].linkAt(a.second), &M = chains[b.first].linkAt(b.second);
        if (!hbRunsOn(L.edge, hbEndsOf(L.edge, false).second.IsSame(v), M.edge, hbEndsOf(M.edge, false).second.IsSame(v))) return false;
        Map e2f;
        TopExp::MapShapesAndAncestors(build.shape, TopAbs_EDGE, TopAbs_FACE, e2f);
        for (int s = 0; s < 2; ++s) for (int z = 0; z < 2; ++z) if (hbSameWall(e2f, v, L.edge, M.edge, s ? L.Fb : L.Fa, z ? M.Fb : M.Fa)) {
            chains[a.first].onward[a.second] = {b.first, b.second, s};
            chains[b.first].onward[b.second] = {a.first, a.second, z};
            return true;
        }
        return false;
    }
    void findCorners() {
        Map edgeAt;
        TopExp::MapShapesAndAncestors(build.shape, TopAbs_VERTEX, TopAbs_EDGE, edgeAt);
        for (const auto& [v, es] : at2) {
            if (!why.empty()) break;
            HbCorner c;
            c.at = v;
            for (size_t k = 0; k < chains.size(); ++k) for (int e = 0; e < 2; ++e) if (!chains[k].closed && !chains[k].pinch[e] && !chains[k].cut[e] && tips[2 * k + e].IsSame(v)) c.ends.push_back({(int)k, e});
            if (c.ends.size() < 2) continue;
            if (!edgeAt.Contains(v)) { why = "a corner is gone"; break; }
            TopTools_IndexedMapOfShape others;
            for (TopTools_ListOfShape::Iterator it(edgeAt.FindFromKey(v)); it.More(); it.Next()) {
                const TopoDS_Edge o = TopoDS::Edge(it.Value());
                bool ours = BRep_Tool::Degenerated(o);
                for (const HbChain& h : chains) for (const HbLink& L : h.links) ours |= L.edge.IsSame(o);
                if (!ours) others.Add(o);
            }
            c.radius = build.f.radius * build.scale;
            c.ridge = own[0].cut;
            if (c.ends.size() == 2 && others.Extent() != 1 && stepsAt(v, c.ends[0], c.ends[1])) continue;
            if (c.ends.size() == 2) {
                if (why = whatIsRound(c); !why.empty()) break;
            } else {
                if (!others.IsEmpty()) { why = "an edge that isn't blended ends at a corner of blends"; break; }
                c.flat = build.f.kind == Kind::Chamfer;
                c.meet = !ball && !c.flat;
                std::set<std::string> roots;
                for (const auto& [k, e] : c.ends) for (const TopoDS_Face& F : {(e ? chains[k].links.back() : chains[k].links.front()).Fa, (e ? chains[k].links.back() : chains[k].links.front()).Fb}) roots.insert(build.rootOf(F));
                c.name = build.f.id + "/corner";
                for (const std::string& r : roots) c.name += (r == *roots.begin() ? "/" : " | ") + r;
            }
            for (const auto& [k, e] : c.ends) chains[k].corner[e] = (int)corners.size();
            corners.push_back(c);
        }
    }
    void rebuild() {
        if (!why.empty()) return;
        HbStopped stopped;
        why = hbRebuild(build.shape, build.faces, chains, corners, build.f.id, &split, &stopped);
        if (why.empty() && build.stopped) build.stopped->insert(build.stopped->end(), stopped.begin(), stopped.end());
    }
};

// The feature's edges in groups that meet; a group that would cut into another's walls waits for that one.
class BlendBuilder::Network {
public:
    explicit Network(BlendBuilder& build) : build(build), failed(build.edges.size(), false), done(build.edges.size(), false) { for (size_t i = 0; i < build.edges.size(); ++i) left.push_back({build.edges[i], (int)i}); }
    std::string run() {
        const TopoDS_Shape was = build.shape;
        for (int stage = 0; stage < 6 && !left.empty(); ++stage) {
            findEdges(stage);
            findGroups();
            if (std::find(waits.begin(), waits.end(), false) == waits.end()) break; // each waits for another
            std::vector<Item> later;
            for (const Item& l : left) if (waits[l.group]) later.push_back(l);
            for (int g = 0; g < groups; ++g) if (!waits[g]) if (const std::string why = blend(g, later); !why.empty()) return why;
            left = later;
        }
        for (size_t i = 0; i < build.edges.size(); ++i) {
            bool built = done[i] && !failed[i];
            for (const Item& l : left) built = built && l.origin != (int)i;
            if (!built) return build.f.id + ": not every edge could be blended.";
            if (build.usedAt) build.usedAt->push_back(edgeMiddle(build.edges[i].edge));
        }
        if (const std::string why = hbCheckNew(was, build.shape); !why.empty()) {
            for (size_t i = 0; i < build.edges.size(); ++i) build.stuck.push_back((int)i);
            return build.f.id + ": it couldn't be built (" + why + "). A smaller size may fit.";
        }
        nameCorners();
        return {};
    }

private:
    void renew(std::vector<Item>& items, const std::vector<std::pair<TopoDS_Edge, std::vector<TopoDS_Edge>>>& split) { // as they are after it
        std::vector<Item> out;
        for (const Item& l : items) {
            bool cut = false;
            for (const auto& [old, ps] : split) if (!cut && old.IsSame(l.be.edge)) { cut = true; for (const TopoDS_Edge& p : ps) { out.push_back(l); out.back().be.edge = p; } }
            if (!cut) out.push_back(l);
        }
        items = out;
    }
    BlendBuilder& build;
    std::vector<Item> left;
    std::vector<bool> failed, done; // failed: an edge that's gone, or in pieces
    Map now;
    std::vector<std::pair<TopoDS_Vertex, std::vector<End>>> points; // every end of an edge to do, by the point it's at
    int groups = 0;
    std::vector<bool> waits; // for each

    // The edges still to do, with those a finished blend left between two of them.
    void findEdges(int stage) {
        now.Clear();
        Map atVertex;
        TopExp::MapShapesAndAncestors(build.shape, TopAbs_EDGE, TopAbs_FACE, now);
        TopExp::MapShapesAndAncestors(build.shape, TopAbs_VERTEX, TopAbs_EDGE, atVertex);
        if (stage > 0) // the edges a finished blend left between two still to do
            for (size_t i = 0; i < left.size(); ++i) for (int e = 0; e < 2; ++e) {
                const TopoDS_Vertex v = e ? hbEndsOf(left[i].be.edge, false).second : hbEndsOf(left[i].be.edge, false).first;
                if (!atVertex.Contains(v)) continue;
                for (TopTools_ListOfShape::Iterator it(atVertex.FindFromKey(v)); it.More(); it.Next()) {
                    const TopoDS_Edge o = TopoDS::Edge(it.Value().Oriented(TopAbs_FORWARD));
                    bool have = !now.Contains(o) || now.FindFromKey(o).Extent() != 2, ours = false;
                    for (const Item& l : left) have |= l.be.edge.IsSame(o);
                    if (have) continue;
                    for (TopTools_ListOfShape::Iterator w(now.FindFromKey(o)); w.More(); w.Next()) for (const FaceRec& r : build.faces) ours |= r.face.IsSame(w.Value()) && r.feature == build.f.id;
                    if (ours && hbRunsOn(left[i].be.edge, e == 1, o, hbEndsOf(o, false).second.IsSame(v))) left.push_back({{o, build.rootOf(now.FindFromKey(o).First()), build.rootOf(now.FindFromKey(o).Last())}, left[i].origin});
                }
            }
        for (Item& l : left) {
            if (!now.Contains(l.be.edge) || now.FindFromKey(l.be.edge).Extent() != 2) { failed[l.origin] = true; continue; }
            double a, b; gp_Pnt E; gp_Vec T;
            const Handle(Geom_Curve) c = BRep_Tool::Curve(l.be.edge, a, b);
            c->D1((a + b) / 2, E, T);
            const TopoDS_Face F1 = TopoDS::Face(now.FindFromKey(l.be.edge).First()), F2 = TopoDS::Face(now.FindFromKey(l.be.edge).Last());
            l.cut = T.Magnitude() > 1e-300 && hbInwardAlong(F1, l.be.edge, (a + b) / 2, E, T.Normalized(), build.probe).Dot(faceNormalAt(F2, E)) < 0;
            l.group = -1;
        }
        left.erase(std::remove_if(left.begin(), left.end(), [&](const Item& l) { return failed[l.origin]; }), left.end());
    }
    // The edges joined at those points, group by group.
    void findGroups() {
        points.clear();
        for (size_t i = 0; i < left.size(); ++i) for (int e = 0; e < 2; ++e) {
            const TopoDS_Vertex v = e ? hbEndsOf(left[i].be.edge, false).second : hbEndsOf(left[i].be.edge, false).first;
            size_t p = 0;
            while (p < points.size() && !points[p].first.IsSame(v)) ++p;
            if (p == points.size()) points.push_back({v, {}});
            points[p].second.push_back({(int)i, e == 1});
        }
        groups = 0;
        for (size_t i = 0; i < left.size(); ++i) {
            if (left[i].group >= 0) continue;
            left[i].group = groups;
            for (bool grew = true; grew;) {
                grew = false;
                for (const auto& [v, es] : points) for (const End& a : es) for (const End& b : es)
                    if (left[a.item].group == groups && left[b.item].group < 0 && left[a.item].cut == left[b.item].cut) { left[b.item].group = groups; grew = true; }
            }
            ++groups;
        }
        waits.assign(groups, false);
        for (const auto& [v, es] : points) {
            int cuts2 = 0, fills = 0;
            for (const End& e : es) ++(left[e.item].cut ? cuts2 : fills);
            if (cuts2 && fills) for (const End& e : es) if (left[e.item].cut != (cuts2 <= fills)) waits[left[e.item].group] = true;
        }
    }
    std::string blend(int g, std::vector<Item>& later) {
        std::vector<Item> own;
        for (const Item& l : left) if (l.group == g) own.push_back(l);
        std::vector<std::pair<TopoDS_Vertex, std::vector<End>>> at;
        for (const auto& [v, es] : points) { std::vector<End> mine; for (const End& e : es) if (left[e.item].group == g) { int i = 0; for (int j = 0; j < e.item; ++j) i += left[j].group == g; mine.push_back({i, e.atEnd}); } if (!mine.empty()) at.push_back({v, mine}); }
        bool lostOne = false;
        for (const Item& l : own) lostOne |= failed[l.origin];
        Group group(build, own, at, now);
        if (lostOne) group.why = "a blend it meets couldn't be built";
        group.run();
        if (std::getenv("ANVIL_BLENDDEBUG")) std::printf("  stitch %zu edge(s), %zu strip(s), %zu corner(s): %s\n", own.size(), group.chains.size(), group.corners.size(), group.why.empty() ? "ok" : group.why.c_str());
        if (!group.why.empty()) {
            for (const Item& l : own) build.stuck.push_back(l.origin);
            return build.f.id + (group.holds ? ": the size is a little larger than the face it sits on in places, and the fillet couldn't be held to that face's edge there (" + group.why + "). A slightly smaller size fits."
                                 : ": it couldn't be built (" + group.why + "). A smaller size may fit.");
        }
        for (const Item& l : own) done[l.origin] = true;
        renew(later, group.split);
        { // the groups still to come in this round
            std::vector<Item> all = left;
            for (Item& l : all) for (const auto& [old, ps] : group.split) if (l.group > g && old.IsSame(l.be.edge)) { if (ps.size() == 1) l.be.edge = ps[0]; else failed[l.origin] = true; }
            left = all;
        }
        return {};
    }
    // A corner's name is its place among all this blend's faces, as saved parts hold it.
    void nameCorners() {
        std::vector<size_t> mine;
        std::vector<TopoDS_Face> blend;
        for (size_t i = 0; i < build.faces.size(); ++i) if (build.faces[i].feature == build.f.id) { mine.push_back(i); blend.push_back(build.faces[i].face); }
        auto isCorner = [&](const FaceRec& r) { return r.root.rfind(build.f.id + "/corner/", 0) == 0; };
        if (std::none_of(mine.begin(), mine.end(), [&](size_t i) { return isCorner(build.faces[i]); })) return; // measuring every face for their order takes a while
        const std::vector<size_t> order = byPosition(blend);
        std::map<std::string, std::string> named; // a corner cut in pieces keeps one name
        for (size_t k = 0; k < order.size(); ++k) {
            FaceRec& r = build.faces[mine[order[k]]];
            if (!isCorner(r)) continue;
            const std::string& name = named.insert({r.root, build.f.id + "/new" + std::to_string(k + 1)}).first->second;
            r.id = name + r.id.substr(r.root.size());
            r.root = name;
        }
    }
};

// Corners tighter than the blend, and what fits there: only where the blends on both sides run on into each other can
// it turn them.
bool BlendBuilder::turnsCorner(const BlendEdge& be) {
    if (sheet || ps > 0 || pe > 0 || (f.kind == Kind::Fillet && f.blendType == 1) || BRepAdaptor_Curve(be.edge).GetType() != GeomAbs_Circle) return false;
    auto away = [](const TopoDS_Edge& e, bool atEnd) { double a, b; const Handle(Geom_Curve) c = BRep_Tool::Curve(e, a, b); gp_Pnt p; gp_Vec d; c->D1(atEnd ? b : a, p, d); return atEnd ? d.Reversed() : d; }; // from that end into the edge
    auto ends = [](const TopoDS_Edge& e) { std::array<TopoDS_Vertex, 2> v; TopExp::Vertices(TopoDS::Edge(e.Oriented(TopAbs_FORWARD)), v[0], v[1]); return v; };
    for (int e = 0; e < 2; ++e) { // each end runs on into one other blend
        int on = 0;
        for (const BlendEdge& o : edges) for (int k = 0; k < 2; ++k) {
            if (o.edge.IsSame(be.edge) || !ends(o.edge)[k].IsSame(ends(be.edge)[e])) continue;
            on += runsSmoothly(away(be.edge, e == 1), away(o.edge, k == 1).Reversed()) ? 1 : 2;
        }
        if (on != 1) return false;
    }
    return true;
}

// How far a flat wall of a sheet goes from a straight edge (between `ends`) toward m (square to it, from E), beside that edge: no contact further out is
// ever on it. 0: it runs on into another face there. under: a blend that high
// has nothing to sit on (a tip), or leaves what the wall has beside the edge hanging at a point.
static double hbHighest(const TopoDS_Face& F, const TopTools_IndexedDataMapOfShapeListOfShape& e2f, const gp_Pnt (&ends)[2], const gp_Pnt& E, const gp_Pnt& m, bool& under) {
    const gp_Dir out(gp_Vec(E, m)), along(gp_Vec(ends[0], ends[1]));
    double most[2] = {0, 0}; // of its open borders, of the others
    for (TopExp_Explorer x(F, TopAbs_EDGE); x.More(); x.Next()) {
        const TopoDS_Edge e = TopoDS::Edge(x.Current());
        double f, l;
        const Handle(Geom_Curve) c = BRep_Tool::Degenerated(e) ? Handle(Geom_Curve)() : BRep_Tool::Curve(e, f, l);
        if (c.IsNull()) continue;
        auto slope = [&](double w) { gp_Pnt p; gp_Vec d; c->D1(w, p, d); return d.Dot(out); };
        std::vector<double> at{f, l}; // it's highest at an end, beside one of the edge's, or where it runs level
        for (const gp_Pnt& p : ends) for (const HbPierce& x : hbPierce(c, f, l, new Geom_Plane(p, along))) if (x.w >= f && x.w <= l) at.push_back(x.w);
        for (int i = 0; i < 32; ++i) {
            const double a = f + (l - f) * i / 32, b = f + (l - f) * (i + 1) / 32, sa = slope(a), sb = slope(b);
            if (sa * sb < 0) at.push_back(hbRoot(a, sa, b, sb, 0, slope));
        }
        const bool shared = e2f.FindFromKey(e).Extent() > 1;
        for (const double w : at) {
            const gp_Pnt p = c->Value(w);
            const double high = gp_Vec(E, p).Dot(out);
            if (high <= most[shared] || gp_Vec(ends[0], p).Dot(along) < -kHbSame || gp_Vec(ends[1], p).Dot(along) > kHbSame) continue;
            if (!shared && high > most[0] + kHbSame) under = true;
            most[shared] = high;
        }
        if (!shared && GeomAdaptor_Curve(c).GetType() == GeomAbs_Line && std::abs(slope(f)) * (l - f) <= kHbSame && gp_Vec(E, c->Value(f)).Dot(out) >= most[0] - kHbSame)
            under = std::any_of(at.begin(), at.begin() + 2, [&](double w) { return gp_Vec(ends[0], c->Value(w)).Dot(along) < -kHbSame || gp_Vec(ends[1], c->Value(w)).Dot(along) > kHbSame; });
    }
    return most[1] > most[0] + kHbSame ? 0 : most[0];
}

// A word on it when the size is too large for a face an edge sits on, however it is built.
std::string BlendBuilder::tooLarge() {
    struct Taken { const BlendEdge* be; TopoDS_Face on; gp_Pnt ends[2], E, to; bool runsOn; };
    std::vector<Taken> taken; // of a sheet's flat walls, by the blends of straight edges
    for (const BlendEdge& be : edges) {
        const TopTools_ListOfShape& two = e2f.FindFromKey(be.edge);
        TopoDS_Face Fa = TopoDS::Face(two.First()), Fb = TopoDS::Face(two.Last());
        if (!be.first.empty() && rootOf(Fb) == be.first) std::swap(Fa, Fb);
        if (f.flipSide) std::swap(Fa, Fb);
        double u0, u1;
        const Handle(Geom_Curve) curve = BRep_Tool::Curve(be.edge, u0, u1);
        if (curve.IsNull()) continue;
        const bool straight = BRepAdaptor_Curve(be.edge).GetType() == GeomAbs_Line && BRepAdaptor_Surface(Fa).GetType() == GeomAbs_Plane &&
                              BRepAdaptor_Surface(Fb).GetType() == GeomAbs_Plane && !(f.kind == Kind::Fillet && f.blendType == 1);
        const bool asym = uneven();
        auto section = [&](const gp_Pnt& E, const gp_Vec& T, double u, bool& cut) {
            const double r = sizeAt(shares[be.at], u);
            return hbEdgeSection(f, scale, E, T, Fa, hbInwardAlong(Fa, be.edge, u, E, T, probe), Fb, hbInwardAlong(Fb, be.edge, u, E, T, probe), r, asym ? f.radius2 * scale : r, cut, sheet);
        };
        auto tooLargeFor = [&](double part, bool under = false) {
            const bool round = BRepAdaptor_Curve(be.edge).GetType() == GeomAbs_Circle && (BRepAdaptor_Surface(Fa).GetType() == GeomAbs_Plane || BRepAdaptor_Surface(Fa).GetType() == GeomAbs_Cylinder) &&
                               (BRepAdaptor_Surface(Fb).GetType() == GeomAbs_Plane || BRepAdaptor_Surface(Fb).GetType() == GeomAbs_Cylinder);
            char most[64] = "";
            if (!asym && (straight || round) && !f.narrowEnds && !(f.kind == Kind::Fillet && f.blendType == 1)) std::snprintf(most, sizeof most, under ? " It has to be under %.6g." : " The most that fits is %.6g.", f.radius * part);
            return f.id + ": the size is larger than the face it sits on, along " + edgeKey(rootOf(Fa), rootOf(Fb)) + "." + most;
        };
        if (sheet) { // it may end anywhere on one: too large only if a contact is on its wall nowhere, and said only when it can't be built
            if (!straight || asym) continue;
            const double u = (u0 + u1) / 2;
            gp_Pnt E; gp_Vec T;
            curve->D1(u, E, T);
            bool cut = true, under = false;
            const HbSection s = section(E, T.Normalized(), u, cut);
            if (!s.ok) continue;
            const std::pair<TopoDS_Face, gp_Pnt> contacts[2] = {{Fa, s.pieces.front()->Value(s.pieces.front()->FirstParameter())}, {Fb, s.pieces.back()->Value(s.pieces.back()->LastParameter())}};
            // Its pieces on one line are one edge here. Where another picked edge runs on from it, its contact may be on the wall there.
            gp_Pnt ends[2] = {curve->Value(u0), curve->Value(u1)};
            bool runsOn = false;
            for (bool more = true; more;) {
                more = runsOn = false;
                for (const BlendEdge& o : edges) {
                    double a, b;
                    const Handle(Geom_Curve) c = BRep_Tool::Curve(o.edge, a, b);
                    if (o.edge.IsSame(be.edge) || c.IsNull()) continue;
                    const TopTools_ListOfShape& on = e2f.FindFromKey(o.edge);
                    const bool same = BRepAdaptor_Curve(o.edge).GetType() == GeomAbs_Line && ((on.First().IsSame(Fa) && on.Last().IsSame(Fb)) || (on.First().IsSame(Fb) && on.Last().IsSame(Fa))) && gp_Vec(c->Value(a), c->Value(b)).Crossed(T.Normalized()).Magnitude() <= kHbSame;
                    for (gp_Pnt& p : ends) for (const auto& [from, to] : {std::pair<gp_Pnt, gp_Pnt>{c->Value(a), c->Value(b)}, {c->Value(b), c->Value(a)}}) {
                        if (p.Distance(from) > kHbSame || to.Distance(ends[&p == ends]) < p.Distance(ends[&p == ends])) continue;
                        if (same) { p = to; more = true; break; }
                        runsOn = true;
                    }
                }
            }
            for (const auto& [F, m] : contacts) { // two that face each other across one wall, and take more than all of it between them
                for (const Taken& o : taken) {
                    const gp_Dir out(gp_Vec(E, m)), along(gp_Vec(o.ends[0], o.ends[1]));
                    const double width = gp_Vec(E, o.E).Dot(out), both = E.Distance(m) + o.E.Distance(o.to), a = gp_Vec(o.ends[0], curve->Value(u0)).Dot(along), b = gp_Vec(o.ends[0], curve->Value(u1)).Dot(along);
                    if (!o.on.IsSame(F) || !(width > 0) || gp_Vec(o.E, o.to).Dot(out) >= 0 || both - width <= kHbSame || std::abs(gp_Vec(curve->Value(u0), curve->Value(u1)).Dot(out)) > kHbSame || std::abs(gp_Vec(o.ends[0], o.ends[1]).Dot(out)) > kHbSame) continue;
                    if (std::min(std::max(a, b), o.ends[0].Distance(o.ends[1])) - std::max(std::min(a, b), 0.0) <= kHbSame) continue; // not beside each other
                    char most[64] = "";
                    if (!f.narrowEnds) std::snprintf(most, sizeof most, runsOn || o.runsOn ? " It has to be under %.6g." : " The most that fits is %.6g.", f.radius * width / both); // where they run on, perhaps round a bend, less may fit there
                    for (const TopoDS_Edge& e : {be.edge, o.be->edge}) overTurned.push_back({e, f.id + ": the size is too large for " + rootOf(F) + ", which two of its edges share." + most});
                }
                taken.push_back({&be, F, {curve->Value(u0), curve->Value(u1)}, E, m, runsOn});
            }
            if (runsOn) continue;
            double least = 1;
            for (const auto& [F, m] : contacts) {
                bool below = false;
                const double most = hbHighest(F, e2f, ends, E, m, below), far2 = E.Distance(m);
                if (!(most > 0) || far2 - most <= kHbSame || most > least * far2 + kHbSame) continue;
                under = below || (under && most >= least * far2 - kHbSame); // both walls as high: either is enough
                least = most / far2;
            }
            if (least < 1) overTurned.push_back({be.edge, tooLargeFor(least, under)});
            continue;
        }
        double fits = 0, middle[2] = {0, 0};
        bool blocked[2] = {true, true}; // all along: near an end it may run onto what stands there, and end on it
        struct Contact { TopoDS_Face on; gp_Pnt E, at, other; int side; std::optional<gp_Pnt2d> there; };
        std::vector<Contact> elsewhere; // a ridge's contacts beside the middle: asked about only if that one is blocked
        auto less = [&](double part) { if (part > 0 && part < 1 && (fits <= 0 || part < fits)) fits = part; };
        for (int i = 0; i <= 8; ++i) {
            const double frac = i / 8.0, u = u0 + (u1 - u0) * frac;
            if (ps > 0 || pe > 0) if (const double x = shares[be.at].at(u); x < ps || x > 1 - pe) continue;
            gp_Pnt E; gp_Vec T, bend;
            curve->D2(u, E, T, bend);
            if (T.Magnitude() < 1e-300) continue;
            const double v2 = T.SquareMagnitude();
            bend = (bend - T * (bend.Dot(T) / v2)) / v2; // the edge's curvature, toward its centre
            T.Normalize();
            bool cut = true;
            const HbSection s = section(E, T, u, cut);
            if (!s.ok) continue;
            const gp_Pnt a = s.pieces.front()->Value(s.pieces.front()->FirstParameter()), b = s.pieces.back()->Value(s.pieces.back()->LastParameter());
            for (const auto& [F, m] : {std::pair<TopoDS_Face, gp_Pnt>{Fa, a}, {Fb, b}}) {
                const double turn = gp_Vec(E, m).Dot(bend); // 1: the contact is at the centre the edge turns round; past it, it runs into itself
                if (turn > 1 + 1e-9) { if (turnsCorner(be)) overTurned.push_back({be.edge, tooLargeFor(1 / turn)}); else less(1 / turn); }
                const int side = m.IsEqual(b, 0) && F.IsSame(Fb);
                const std::optional<gp_Pnt2d> there = s.on ? std::optional((*s.on)[side]) : std::nullopt;
                if (i == 4) if (const double part = hbBeyond(F, e2f, be.edge, E, m, cut, side ? &a : &b, there); part > 0 && (cut || !fitsSomewhere(be))) middle[side] = part;
                if (cut && i > 0 && i < 8 && i != 4) elsewhere.push_back({F, E, m, side ? a : b, side, there});
            }
        }
        for (const Contact& c : elsewhere) if (middle[c.side] > 0 && blocked[c.side] && hbBeyond(c.on, e2f, be.edge, c.E, c.at, true, &c.other, c.there) == 0) blocked[c.side] = false;
        for (int side = 0; side < 2; ++side) if (blocked[side]) less(middle[side]);
        if (fits > 0) return tooLargeFor(fits);
    }
    return {};
}

// Fillets and chamfers of edges.
std::string BlendBuilder::alongEdges() {
    edges = findBlendEdges(f, shape, faces, issues, at);
    spreadEdges();
    shareEdges();
    if (const std::string why = tooLarge(); !why.empty()) return why;
    const std::string err = Network(*this).run();
    for (const auto& [e, most] : overTurned) for (const int k : stuck) if (edges[k].edge.IsSame(e)) return most;
    return err;
}

std::string BlendBuilder::run() {
    LastFeet feet(false);
    copyBody();
    return f.kind == Kind::Fillet && f.blendType >= 2 ? betweenFaces() : alongEdges();
}

// A fillet or chamfer on one body, every edge of it stitched in, or a word on why not.
static std::string handBlend(const Feature& f, double scale, TopoDS_Shape& shape, std::vector<FaceRec>& faces, std::vector<Issue>& issues,
                             const std::vector<gp_XYZ>* at, std::vector<gp_XYZ>* usedAt, const HbNarrow* narrow, HbStopped* stopped) {
    return BlendBuilder(f, scale, shape, faces, issues, at, usedAt, narrow, stopped).run();
}
} // namespace
// A fillet or chamfer, stitched in. If it can't be, once more with the pieces of each face on one surface made one (a mitred
// sweep's flat side comes in a piece for each leg, and their seams meet its corners).
std::string blendFeature(const Feature& f, double scale, TopoDS_Shape& shape, std::vector<FaceRec>& faces, std::vector<Issue>& issues,
                         const std::vector<gp_XYZ>* at, std::vector<gp_XYZ>* usedAt) {
    std::string refused;
    for (int joined = 0; joined < 2; ++joined) {
        TopoDS_Shape newShape = shape;
        std::vector<FaceRec> newFaces = faces;
        std::vector<Issue> newIssues = issues;
        std::vector<gp_XYZ> newUsed = usedAt ? *usedAt : std::vector<gp_XYZ>{};
        if (joined) {
            mergeSameSurface(newShape, newFaces, f.id, newIssues, true);
            if (newFaces.size() == faces.size()) break;
        }
        std::string why;
        try {
            HbNarrow narrow;
            const bool narrows = f.narrowEnds && !(f.kind == Kind::Fillet && (f.blendType == 1 || f.blendType == 3));
            if (narrows) { // at its full size first: which of its ends stop square inside a wall
                TopoDS_Shape full = newShape;
                std::vector<FaceRec> fullFaces = newFaces;
                std::vector<Issue> fullIssues;
                why = handBlend(f, scale, full, fullFaces, fullIssues, at, nullptr, nullptr, &narrow.ends);
                for (auto& end : narrow.ends) end.second *= 1.5; // on average as steep as 45 degrees at most, where no border asks for more
            }
            if (why.empty()) why = handBlend(f, scale, newShape, newFaces, newIssues, at, usedAt ? &newUsed : nullptr, narrow.ends.empty() ? nullptr : &narrow);
        } catch (const Standard_Failure& e) { why = f.id + ": it couldn't be built (" + typeid(e).name() + ")."; }
        if (why.empty()) { shape = newShape; faces = std::move(newFaces); issues = std::move(newIssues); if (usedAt) *usedAt = std::move(newUsed); return {}; }
        if (!joined) refused = why;
    }
    return refused;
}
namespace {
} // namespace
// A blend whose hardware fault inside the kernel (a size too large, or one that runs into another blend) only rejects
// this feature, by name: the fault used to reject the whole part with no word of which step it was.
std::string guardedBlend(const Feature& f, std::function<std::string()> run) {
    struct Job { std::function<std::string()>* run; std::string err; std::exception_ptr thrown; } job{&run, {}, nullptr};
    const bool survived = guardedCall([](void* p) {
        Job* j = (Job*)p;
        try { j->err = (*j->run)(); } catch (...) { j->thrown = std::current_exception(); }
    }, &job);
    if (!survived) return f.id + ": this size doesn't fit here: it's too large, or it runs into another " + (f.kind == Kind::Fillet ? "fillet" : "chamfer") + ". Try a smaller one.";
    if (job.thrown) std::rethrow_exception(job.thrown);
    return job.err;
}
namespace {
} // namespace
} // namespace anvil
