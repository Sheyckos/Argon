// Sketch solver and sketch-to-solid. The solver takes the smallest step that satisfies the
// constraints, so anything a constraint doesn't hold stays where the user put it.
#include "guide.h"
#include "model.h"
#include "patch.h"
#include "mesher.h" // kOpenEdgeSide: the other side of a surface's free edge in an edge key

#include <unordered_map>
#include <BRepAdaptor_Curve.hxx>
#include <BRepBuilderAPI_Sewing.hxx>
#include <GCPnts_AbscissaPoint.hxx>
#include <BRepAdaptor_CompCurve.hxx>
#include <Extrema_ExtPC.hxx>
#include <BRepAlgoAPI_Splitter.hxx>
#include <BRepGProp.hxx>
#include <BRepGProp_Face.hxx>
#include <GProp_GProps.hxx>
#include <GeomAPI_ProjectPointOnCurve.hxx>
#include <GeomAPI_ProjectPointOnSurf.hxx>
#include <GeomLProp_SLProps.hxx>
#include <ShapeAnalysis_FreeBounds.hxx>
#include <ShapeFix_Face.hxx>
#include <ShapeUpgrade_UnifySameDomain.hxx>
#include <TopTools_HSequenceOfShape.hxx>
#include <TopTools_IndexedMapOfShape.hxx>
#include <queue>
#include <BRepAdaptor_Surface.hxx>
#include <BRepBuilderAPI_MakeEdge.hxx>
#include <BRepBuilderAPI_MakeFace.hxx>
#include <BRepBuilderAPI_GTransform.hxx>
#include <BRepBuilderAPI_Transform.hxx>
#include <BRepBndLib.hxx>
#include <BRepCheck_Analyzer.hxx>
#include <BRepBuilderAPI_MakeWire.hxx>
#include <BRepMesh_IncrementalMesh.hxx>
#include <Poly_Triangulation.hxx>
#include <Standard_Failure.hxx>
#include <TopLoc_Location.hxx>
#include <BRepOffsetAPI_MakePipe.hxx>
#include <BRepOffsetAPI_MakePipeShell.hxx>
#include <BRepAlgoAPI_Cut.hxx>
#include <BRepLib_FindSurface.hxx>
#include <BRepTools_WireExplorer.hxx>
#include <GProp_GProps.hxx>
#include <Geom_Plane.hxx>
#include <TopTools_DataMapOfShapeListOfShape.hxx>
#include <TopoDS.hxx>
#include <BRepOffsetAPI_ThruSections.hxx>
#include <Bnd_Box.hxx>
#include <BRepClass_FaceClassifier.hxx>
#include <BRepPrimAPI_MakePrism.hxx>
#include <BRepPrimAPI_MakeRevol.hxx>
#include <BRepTools.hxx>
#include <BRep_Builder.hxx>
#include <BRep_Tool.hxx>
#include <GC_MakeArcOfCircle.hxx>
#include <GeomAPI_Interpolate.hxx>
#include <Geom_BSplineCurve.hxx>
#include <Geom_BezierCurve.hxx>
#include <TColStd_Array1OfInteger.hxx>
#include <TColStd_Array1OfReal.hxx>
#include <TColgp_Array1OfPnt.hxx>
#include <TColgp_HArray1OfPnt.hxx>
#include <gp_Elips.hxx>
#include <TopExp.hxx>
#include <TopExp_Explorer.hxx>
#include <TopTools_IndexedDataMapOfShapeListOfShape.hxx>
#include <TopTools_ListOfShape.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Compound.hxx>
#include <TopoDS_Shell.hxx>
#include <TopoDS_Edge.hxx>
#include <TopoDS_Face.hxx>
#include <TopoDS_Wire.hxx>
#include <gp_Ax1.hxx>
#include <gp_Ax2.hxx>
#include <gp_Ax3.hxx>
#include <gp_Circ.hxx>
#include <gp_Cone.hxx>
#include <gp_Cylinder.hxx>
#include <gp_Pln.hxx>
#include <gp_Pnt2d.hxx>
#include <gp_Quaternion.hxx>
#include <gp_Sphere.hxx>
#include <gp_Torus.hxx>
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <functional>
#include <map>
#include <set>
#include <tuple>

namespace anvil {
namespace {
const double kPi = 3.14159265358979323846;
struct RegionSplit;
// buildSketchSolid's body. listOnly: only split the sketch into its areas, for skRegions. allowRegions false (a thin
// wall's own outline): crossing profiles aren't turned into areas, so a wall folding over itself fails and goes to strips.
// A Sweep's path given as a wire (a projected curve's) by buildSketchSolid, for the call it makes; null otherwise.
thread_local const TopoDS_Wire* g_givenSpine = nullptr;
thread_local const std::vector<TopoDS_Wire>* g_givenGuides = nullptr; // a sweep's guide curves, given the same way
std::string sketchSolid(const Feature& f, const Sketch& s, double scale, TopoDS_Shape& solid, std::vector<FaceRec>& faces, const Sketch* path,
                        const double* outsideAxis, std::vector<Issue>* issues, RegionSplit* listOnly, bool allowRegions);

struct System {
    Sketch& s;
    std::unordered_map<int, int> pointIndex, radiusIndex; // id -> position in the unknowns
    std::unordered_map<int, const SkEntity*> entityOf;    // the residuals look curves up by id many times per solve
    std::vector<double> x;
    const SkDrag* drag;
    bool measuring = false; // only driven dimensions, whose residuals then say how far their values are from the sketch
    // While the Jacobian's pattern is read: every unknown read, and where each constraint's reads begin. A residual
    // row depends on nothing but what its own constraint read, so only those columns can be nonzero.
    mutable std::vector<int>* reads = nullptr;
    mutable std::vector<size_t> blockStart; // per constraint (or arc) evaluated: its first read
    mutable std::vector<int> rowBlock;      // per residual row: its constraint's block

    // Pattern copies aren't unknowns: a copy's point is its source's, moved as its pattern says, so a relation on it reads
    // the source and whatever places the copy. A spacing or angle whose dimension was deleted is an unknown of its own.
    struct Copy { int source = 0, pattern = 0, key = 0; double du = 0, dv = 0, dw = 0; bool exact = false; }; // not exact: it keeps its offset from the source
    struct Loose { int pattern, what, at; }; // a freed value: what as SkPattern::off's bits
    std::unordered_map<int, Copy> copies;
    std::vector<Loose> loose;

    System(Sketch& sk, const SkDrag* d, const Sketch* whole = nullptr) : s(sk), drag(d) { addOwn(); if (whole) addCopies(*whole); prepareMirrors(); }
    // A Symmetric relation's rows, worked out once per solve: its point pairs, each once and none with itself (a point
    // on the axis is its own image, held there by On curve), and the curves whose radii must match.
    struct MirrorRows { std::vector<std::pair<int, int>> points, radii; };
    std::unordered_map<int, MirrorRows> mirrorRows;
    void prepareMirrors() {
        for (const SkConstraint& c : s.constraints) {
            if (c.type != ConType::Symmetric) continue;
            MirrorRows& rows = mirrorRows[c.id];
            std::set<std::pair<int, int>> seen;
            std::vector<std::pair<int, int>> pts;
            for (const SkMirrorPair& m : c.pairs) {
                pts.clear();
                const SkEntity* ea = ent(m.a); const SkEntity* eb = ent(m.b);
                if (skMirrorPoints(ea, eb, m, pts)) rows.radii.push_back({m.a, m.b});
                for (const auto& [p, q] : pts)
                    if (p && q && p != q && seen.insert(std::minmax(p, q)).second) rows.points.push_back({p, q});
            }
        }
    }
    // Copies whose place the solver can write down itself: a flat row or ring at a plain spacing or angle. The others keep
    // their offset from their source, and solveSketchInner goes round again once they're laid out.
    static bool exactCopies(const Sketch& sk, const SkPattern& p) {
        return !sk.space && (p.kind == kSkCircular || (p.kind == kSkLinear && !p.step && !(p.two && p.step2)));
    }
    void addCopies(const Sketch& whole) {
        std::unordered_map<int, const SkPoint*> pointOf;
        std::unordered_map<int, const SkEntity*> curveOf;
        for (const SkPoint& p : whole.points) pointOf[p.id] = &p;
        for (const SkEntity& e : whole.entities) curveOf[e.id] = &e;
        for (size_t i = 0; i < s.patterns.size(); ++i) {
            const SkPattern& p = s.patterns[i];
            std::vector<int> points, curves;
            skPatternSources(whole, p, points, curves);
            const size_t P = points.size(), C = curves.size(), n = p.keys.size();
            if (!P || !n || p.points.size() != n * P || p.curves.size() != n * C) continue;
            const bool exact = exactCopies(s, p);
            if (exact) for (int what : {1, 2, 4, 5}) {
                const bool angle = what == 2 || what == 5;
                if (!(p.off >> what & 1) || (what > 2 && !p.two)) continue;
                if (p.kind == kSkLinear ? angle && ent(what == 2 ? p.dir : p.dir2) != nullptr : p.kind != kSkCircular || what != 2 || p.equal) continue;
                loose.push_back({(int)i, what, (int)x.size()});
                x.push_back(what == 1 ? p.spacing : what == 4 ? p.spacing2 : (what == 2 ? p.angle : p.angle2) * kPi / 180);
            }
            for (size_t k = 0; k < n; ++k) {
                for (size_t j = 0; j < P; ++j) {
                    const int id = p.points[k * P + j];
                    const SkPoint* q = pointOf.count(id) ? pointOf[id] : nullptr;
                    const SkPoint* from = pointOf.count(points[j]) ? pointOf[points[j]] : nullptr;
                    if (!q || !from || !pointIndex.count(points[j])) continue;
                    copies[id] = {points[j], (int)i, p.keys[k], q->x - from->x, q->y - from->y, q->z - from->z, exact};
                }
                for (size_t j = 0; j < C; ++j) {
                    const int id = p.curves[k * C + j];
                    if (!curveOf.count(id)) continue;
                    entityOf[id] = curveOf[id];
                    if (auto r = radiusIndex.find(curves[j]); r != radiusIndex.end()) radiusIndex[id] = r->second;
                }
            }
        }
    }
    double freed(const std::vector<double>& v, int pattern, int what, double value) const {
        for (const Loose& f : loose) if (f.pattern == pattern && f.what == what) return at(v, f.at);
        return value;
    }
    std::pair<double, double> copyAt(const std::vector<double>& v, const Copy& c) const {
        const SkPattern& p = s.patterns[c.pattern];
        const double x0 = px(v, c.source), y0 = py(v, c.source);
        if (!c.exact) return {x0 + c.du, y0 + c.dv};
        if (p.kind == kSkCircular) {
            const double turn = (p.flip ? -c.key : c.key) * freed(v, c.pattern, 2, skPatternTurn(p) * kPi / 180);
            const double cx = px(v, p.dir), cy = py(v, p.dir), cs = std::cos(turn), sn = std::sin(turn);
            return {cx + (x0 - cx) * cs - (y0 - cy) * sn, cy + (x0 - cx) * sn + (y0 - cy) * cs};
        }
        double x1 = x0, y1 = y0;
        for (int which = 0; which < 2; ++which) {
            const int times = which ? c.key / 1000 : c.key % 1000;
            if (!times) continue;
            double ux, uy;
            if (const SkEntity* l = ent(which ? p.dir2 : p.dir); l && l->type == SkType::Line) {
                ux = px(v, l->p1) - px(v, l->p0); uy = py(v, l->p1) - py(v, l->p0);
                const double len = std::max(std::hypot(ux, uy), 1e-12);
                ux /= len; uy /= len;
            } else {
                const double angle = freed(v, c.pattern, which ? 5 : 2, (which ? p.angle2 : p.angle) * kPi / 180);
                ux = std::cos(angle); uy = std::sin(angle);
            }
            const double by = times * ((which ? p.flip2 : p.flip) ? -1 : 1) * freed(v, c.pattern, which ? 4 : 1, which ? p.spacing2 : p.spacing);
            x1 += by * ux; y1 += by * uy;
        }
        return {x1, y1};
    }
    bool known(int id) const { return pointIndex.count(id) || copies.count(id); }
    // An offset's distance is one unknown its Offset relations share, each on its own side; its dimension holds it, or
    // nothing does once that's deleted. Offset relations of no offset (none are made so) keep their own value.
    std::unordered_map<int, int> offsetAt;            // an offset curve -> its distance's place in the unknowns
    std::vector<std::pair<int, int>> offsetUnknowns;  // (offset's index, place)
    void addOwn() {
        for (const SkPoint& p : s.points) { pointIndex[p.id] = (int)x.size(); x.push_back(p.x); x.push_back(p.y); if (s.space) x.push_back(p.z); }
        for (const SkEntity& e : s.entities) {
            entityOf[e.id] = &e;
            if (skHasRadius(e.type)) { radiusIndex[e.id] = (int)x.size(); x.push_back(e.r); }
            if (skIsBezierSegment(e)) {
                if (e.ctrl[0] != e.p0) anchorOf[e.ctrl[0]] = e.p0;
                if (e.ctrl[1] != e.p1) anchorOf[e.ctrl[1]] = e.p1;
            }
        }
        for (size_t i = 0; i < s.offsets.size(); ++i) {
            const SkOffset& o = s.offsets[i];
            if (o.curves.empty()) continue;
            const int place = (int)x.size();
            x.push_back(std::abs(o.value));
            offsetUnknowns.push_back({(int)i, place});
            for (const std::vector<int>* list : {&o.curves, &o.curves2}) for (int id : *list) offsetAt[id] = place;
        }
    }
    std::unordered_map<int, int> anchorOf; // a pen handle's anchor, for Equal between two handles
    double at(const std::vector<double>& v, int i) const { if (reads) reads->push_back(i); return v[i]; }
    double px(const std::vector<double>& v, int id) const { auto it = pointIndex.find(id); return it != pointIndex.end() ? at(v, it->second) : copyAt(v, copies.at(id)).first; }
    double py(const std::vector<double>& v, int id) const { auto it = pointIndex.find(id); return it != pointIndex.end() ? at(v, it->second + 1) : copyAt(v, copies.at(id)).second; }
    double rad(const std::vector<double>& v, const SkEntity& e) const { return at(v, radiusIndex.at(e.id)); }
    const SkEntity* ent(int id) const { auto it = entityOf.find(id); return it == entityOf.end() ? nullptr : it->second; }
    bool ring(int id) const { const SkEntity* e = ent(id); return e && (e->type == SkType::Circle || e->type == SkType::Arc); }
    int centerOf(int id) const { return known(id) ? id : ring(id) ? ent(id)->p0 : 0; } // as skCenterOf

    // --- 3D sketches ---
    using V3 = std::array<double, 3>;
    static V3 minus(const V3& a, const V3& b) { return {a[0] - b[0], a[1] - b[1], a[2] - b[2]}; }
    static double dot(const V3& a, const V3& b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }
    static V3 cross(const V3& a, const V3& b) { return {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]}; }
    static double len(const V3& a) { return std::sqrt(dot(a, a)); }
    static V3 unit(const V3& a) { const double l = std::max(len(a), 1e-9); return {a[0] / l, a[1] / l, a[2] / l}; }
    V3 p3(const std::vector<double>& v, int id) const {
        if (const auto c = copies.find(id); c != copies.end()) { const V3 p = p3(v, c->second.source); return {p[0] + c->second.du, p[1] + c->second.dv, p[2] + c->second.dw}; }
        const int k = pointIndex.at(id);
        return {at(v, k), at(v, k + 1), at(v, k + 2)};
    }
    V3 way(const std::vector<double>& v, const SkEntity& e) const { return unit(minus(p3(v, e.p1), p3(v, e.p0))); }
    // "Nothing off this direction" takes two equations, along two axes square to it. The axis they're built from is the one
    // the direction leans on least, kept while differences are taken (else they'd jump) and chosen again each step: turning
    // the pair about the direction changes neither what they hold nor their sum of squares.
    mutable std::map<std::pair<int, int>, int> lean;
    template <class Add> void offLine(const V3& dir, const V3& q, int con, int slot, Add& add) const {
        int& h = lean.try_emplace({con, slot}, -1).first->second;
        if (h < 0) { h = 0; for (int k = 1; k < 3; ++k) if (std::abs(dir[k]) < std::abs(dir[h]) - 1e-9) h = k; }
        V3 axis = {0, 0, 0};
        axis[h] = 1;
        const V3 e1 = unit(cross(dir, axis)), e2 = cross(dir, e1);
        add(dot(q, e1), con);
        add(dot(q, e2), con);
    }
    // A 3D arc goes the short way from its start to its end.
    double shortSweep(const std::vector<double>& v, const SkEntity& e) const {
        const V3 c = p3(v, e.p0), a = minus(p3(v, e.p1), c), b = minus(p3(v, e.p2), c);
        return std::atan2(len(cross(a, b)), dot(a, b));
    }
    template <class Add> void spaceRows(const std::vector<double>& v, const SkConstraint& c, Add& add) const {
        const SkEntity* ea = ent(c.a);
        const SkEntity* eb = ent(c.b);
        const int id = c.id;
        auto hasP = [&](int p) { return known(p); };
        const bool lineA = ea && ea->type == SkType::Line, lineB = eb && eb->type == SkType::Line;
        switch (c.type) {
        case ConType::Coincident:
            if (hasP(c.a) && hasP(c.b)) for (double d : minus(p3(v, c.a), p3(v, c.b))) add(d, id);
            break;
        case ConType::Horizontal: case ConType::Vertical: case ConType::AlongZ: {
            const int a = lineA ? ea->p0 : c.a, b = lineA ? ea->p1 : c.b;
            if (!hasP(a) || !hasP(b)) break;
            const V3 d = minus(p3(v, a), p3(v, b));
            const int along = c.type == ConType::Horizontal ? 0 : c.type == ConType::Vertical ? 1 : 2;
            for (int k = 0; k < 3; ++k) if (k != along) add(d[k], id);
            break;
        }
        case ConType::Parallel:
            if (lineA && lineB) offLine(way(v, *ea), way(v, *eb), id, 0, add);
            break;
        case ConType::Collinear:
            if (!lineA || !lineB) break;
            offLine(way(v, *ea), minus(p3(v, eb->p0), p3(v, ea->p0)), id, 0, add);
            offLine(way(v, *ea), minus(p3(v, eb->p1), p3(v, ea->p0)), id, 1, add);
            break;
        case ConType::Perpendicular:
            if (lineA && lineB) add(dot(way(v, *ea), way(v, *eb)), id);
            break;
        case ConType::Angle: {
            if (!lineA || !lineB) break;
            const V3 a = way(v, *ea), b = way(v, *eb);
            const double side = ((c.angleRays & kAngleNegA) != 0) != ((c.angleRays & kAngleNegB) != 0) ? -1 : 1, t = c.value * kPi / 180;
            add(len(cross(a, b)) * std::cos(t) - side * dot(a, b) * std::sin(t), id);
            break;
        }
        case ConType::Equal:
            if (!ea || !eb) break;
            if (ring(c.a) && ring(c.b)) add(rad(v, *ea) - rad(v, *eb), id);
            else add(curveLength(v, *ea) - curveLength(v, *eb), id);
            break;
        case ConType::PathLength: {
            double sum = 0;
            for (int curve : c.path) { const SkEntity* e = ent(curve); if (!e) return; sum += curveLength(v, *e); }
            if (!c.path.empty()) add(sum - c.value, id);
            break;
        }
        case ConType::Tangent: {
            if (!ea || !eb) break;
            auto ends = [](const SkEntity& e) { return e.type == SkType::Arc ? std::pair<int, int>{e.p1, e.p2} : std::pair<int, int>{e.p0, e.p1}; };
            const auto [a0, a1] = ends(*ea);
            const auto [b0, b1] = ends(*eb);
            int atA = a0, atB = b0; // the ends that meet
            double best = 1e300;
            for (int a : {a0, a1}) for (int b : {b0, b1}) { const double d = a == b ? -1 : len(minus(p3(v, a), p3(v, b))); if (d < best) { best = d; atA = a; atB = b; } }
            auto leaving = [&](const SkEntity& e, int at) { // a control curve leaves along its first leg
                if (e.type == SkType::Line) return way(v, e);
                const std::vector<int> ids = skControlIds(e);
                return unit(minus(p3(v, at == e.p0 ? ids[1] : ids[ids.size() - 2]), p3(v, at)));
            };
            const bool arcA = ea->type == SkType::Arc, arcB = eb->type == SkType::Arc;
            auto radius = [&](const SkEntity& e, int at) { return unit(minus(p3(v, at), p3(v, e.p0))); };
            auto facing = [&](const SkEntity& e) { return unit(cross(minus(p3(v, e.p1), p3(v, e.p0)), minus(p3(v, e.p2), p3(v, e.p0)))); };
            if (arcA && arcB) {
                const V3 d = cross(facing(*ea), radius(*ea, atA));
                add(dot(radius(*eb, atB), d), id);
                add(dot(facing(*eb), d), id);
            } else if (arcA || arcB) {
                const SkEntity& arc = arcA ? *ea : *eb;
                const V3 d = leaving(arcA ? *eb : *ea, arcA ? atB : atA);
                add(dot(radius(arc, arcA ? atA : atB), d), id);
                add(dot(facing(arc), d), id);
            } else offLine(leaving(*ea, atA), leaving(*eb, atB), id, 0, add);
            break;
        }
        case ConType::PointOnEntity:
            if (!hasP(c.a) || !eb) break;
            if (lineB) offLine(way(v, *eb), minus(p3(v, c.a), p3(v, eb->p0)), id, 0, add);
            else if (eb->type == SkType::Arc) {
                const V3 o = p3(v, eb->p0), q = minus(p3(v, c.a), o);
                add(len(q) - rad(v, *eb), id);
                add(dot(unit(cross(minus(p3(v, eb->p1), o), minus(p3(v, eb->p2), o))), q), id);
            }
            break;
        case ConType::Midpoint:
            if (!hasP(c.a) || !eb) break;
            if (lineB) { const V3 q = p3(v, c.a), a = p3(v, eb->p0), b = p3(v, eb->p1); for (int k = 0; k < 3; ++k) add(q[k] - (a[k] + b[k]) / 2, id); }
            else if (eb->type == SkType::Arc) {
                const V3 o = p3(v, eb->p0), a = minus(p3(v, eb->p1), o), b = minus(p3(v, eb->p2), o), m = unit({a[0] + b[0], a[1] + b[1], a[2] + b[2]}), q = p3(v, c.a);
                for (int k = 0; k < 3; ++k) add(q[k] - o[k] - m[k] * rad(v, *eb), id);
            }
            break;
        case ConType::Concentric:
            if (ring(c.a) && ring(c.b)) for (double d : minus(p3(v, ea->p0), p3(v, eb->p0))) add(d, id);
            break;
        case ConType::Fix:
            if (hasP(c.a)) { const V3 p = p3(v, c.a); add(p[0] - c.value, id); add(p[1] - c.value2, id); add(p[2] - c.value3, id); }
            break;
        case ConType::FixX: if (hasP(c.a)) add(p3(v, c.a)[0] - c.value, id); break;
        case ConType::FixY: if (hasP(c.a)) add(p3(v, c.a)[1] - c.value2, id); break;
        case ConType::FixZ: if (hasP(c.a)) add(p3(v, c.a)[2] - c.value3, id); break;
        case ConType::Distance: {
            const int ca = centerOf(c.a), cb = centerOf(c.b);
            if (hasP(ca) && hasP(cb)) add(len(minus(p3(v, ca), p3(v, cb))) - c.value, id);
            break;
        }
        case ConType::PointLineDistance: {
            const int p = centerOf(c.a);
            if (hasP(p) && lineB) add(len(cross(way(v, *eb), minus(p3(v, p), p3(v, eb->p0)))) - (c.diameter ? c.value / 2 : c.value), id);
            break;
        }
        case ConType::Radius:
            if (ea && skHasRadius(ea->type)) add(rad(v, *ea) - (c.diameter ? c.value / 2 : c.value), id);
            break;
        default: break; // the others are for flat sketches
        }
    }

    // Distance from a point to the infinite line through an entity, signed.
    double lineDist(const std::vector<double>& v, const SkEntity& l, double qx, double qy) const {
        double ax = px(v, l.p0), ay = py(v, l.p0), dx = px(v, l.p1) - ax, dy = py(v, l.p1) - ay;
        double len = std::max(std::hypot(dx, dy), 1e-9);
        return ((qx - ax) * dy - (qy - ay) * dx) / len;
    }

    // A curve's length as the solver sees it, for Path Length. Free curves go by the line through points along them, as drawn.
    double curveLength(const std::vector<double>& v, const SkEntity& e) const {
        if (s.space) {
            if (e.type == SkType::Line) return len(minus(p3(v, e.p1), p3(v, e.p0)));
            if (e.type == SkType::Arc) return std::abs(rad(v, e)) * shortSweep(v, e);
            if (e.type != SkType::Bezier && e.type != SkType::Nurbs) return 0;
            std::vector<std::pair<double, double>> xy, z0, flat, high;
            for (int point : skControlIds(e)) { const V3 p = p3(v, point); xy.push_back({p[0], p[1]}); z0.push_back({p[2], 0}); }
            skControlCurve(e.type, xy, 96, flat);
            skControlCurve(e.type, z0, 96, high);
            double sum = 0;
            for (size_t k = 0; k + 1 < flat.size(); ++k) sum += std::hypot(flat[k + 1].first - flat[k].first, flat[k + 1].second - flat[k].second, high[k + 1].first - high[k].first);
            return sum;
        }
        auto P = [&](int id) { return std::pair<double, double>(px(v, id), py(v, id)); };
        switch (e.type) {
        case SkType::Line: { const auto a = P(e.p0), b = P(e.p1); return std::hypot(b.first - a.first, b.second - a.second); }
        case SkType::Circle: return 2 * kPi * std::abs(rad(v, e));
        case SkType::Arc: {
            const auto c = P(e.p0), a = P(e.p1), b = P(e.p2);
            double sweep = std::atan2(b.second - c.second, b.first - c.first) - std::atan2(a.second - c.second, a.first - c.first);
            while (sweep <= 0) sweep += 2 * kPi;
            return std::abs(rad(v, e)) * sweep;
        }
        case SkType::Ellipse: { // Ramanujan's second
            const auto c = P(e.p0), a = P(e.p1);
            const double A = std::hypot(a.first - c.first, a.second - c.second), B = std::abs(rad(v, e)), h = (A - B) * (A - B) / std::max((A + B) * (A + B), 1e-18);
            return kPi * (A + B) * (1 + 3 * h / (10 + std::sqrt(std::max(4 - 3 * h, 0.0))));
        }
        default: {
            std::vector<std::pair<double, double>> line;
            if (e.type == SkType::Equation) { for (size_t k = 0; k + 1 < e.eqSamples.size(); k += 2) line.push_back({e.eqSamples[k], e.eqSamples[k + 1]}); }
            else {
                std::vector<std::pair<double, double>> control;
                for (int point : skControlIds(e)) control.push_back(P(point));
                skControlCurve(e.type, control, 96, line);
            }
            double sum = 0;
            for (size_t k = 0; k + 1 < line.size(); ++k) sum += std::hypot(line[k + 1].first - line[k].first, line[k + 1].second - line[k].second);
            return sum;
        }
        }
    }

    void residuals(const std::vector<double>& v, std::vector<double>& r, std::vector<int>* owner) const {
        r.clear();
        if (owner) owner->clear();
        auto add = [&](double value, int con) { r.push_back(value); if (owner) owner->push_back(con); if (reads) rowBlock.push_back((int)blockStart.size() - 1); };
        auto block = [&]() { if (reads) blockStart.push_back(reads->size()); };
        for (const SkEntity& e : s.entities)
            if (e.type == SkType::Arc) { // an arc's ends stay on its circle
                block();
                if (s.space) { for (int end : {e.p1, e.p2}) add(len(minus(p3(v, end), p3(v, e.p0))) - rad(v, e), 0); continue; }
                add(std::hypot(px(v, e.p1) - px(v, e.p0), py(v, e.p1) - py(v, e.p0)) - rad(v, e), 0);
                add(std::hypot(px(v, e.p2) - px(v, e.p0), py(v, e.p2) - py(v, e.p0)) - rad(v, e), 0);
            }
        for (const SkConstraint& c : s.constraints) {
            if (c.driven != measuring) continue; // a driven dimension holds nothing
            block();
            if (s.space) { spaceRows(v, c, add); continue; }
            const SkEntity* ea = ent(c.a);
            const SkEntity* eb = ent(c.b);
            const int id = c.id;
            auto hasP = [&](int p) { return known(p); };
            switch (c.type) {
            case ConType::Coincident:
                if (!hasP(c.a) || !hasP(c.b)) break;
                add(px(v, c.a) - px(v, c.b), id);
                add(py(v, c.a) - py(v, c.b), id);
                break;
            case ConType::Horizontal:
                if (ea && ea->type == SkType::Line) add(py(v, ea->p0) - py(v, ea->p1), id);
                else if (hasP(c.a) && hasP(c.b)) add(py(v, c.a) - py(v, c.b), id);
                break;
            case ConType::Vertical:
                if (ea && ea->type == SkType::Line) add(px(v, ea->p0) - px(v, ea->p1), id);
                else if (hasP(c.a) && hasP(c.b)) add(px(v, c.a) - px(v, c.b), id);
                break;
            case ConType::Collinear:
                if (!ea || !eb || ea->type != SkType::Line || eb->type != SkType::Line) break;
                add(lineDist(v, *ea, px(v, eb->p0), py(v, eb->p0)), id);
                add(lineDist(v, *ea, px(v, eb->p1), py(v, eb->p1)), id);
                break;
            case ConType::Parallel:
            case ConType::Perpendicular:
            case ConType::Angle: {
                if (!ea || !eb || ea->type != SkType::Line || eb->type != SkType::Line) break;
                double ax = px(v, ea->p1) - px(v, ea->p0), ay = py(v, ea->p1) - py(v, ea->p0);
                double bx = px(v, eb->p1) - px(v, eb->p0), by = py(v, eb->p1) - py(v, eb->p0);
                double la = std::max(std::hypot(ax, ay), 1e-9), lb = std::max(std::hypot(bx, by), 1e-9);
                double cross = (ax * by - ay * bx) / (la * lb), dot = (ax * bx + ay * by) / (la * lb);
                if (c.type == ConType::Parallel) add(cross, id);
                else if (c.type == ConType::Perpendicular) add(dot, id);
                else { double t = (c.angleRays & kAngleCw ? -c.value : c.value) * kPi / 180; add(cross * std::cos(t) - dot * std::sin(t), id); }
                break;
            }
            case ConType::Equal: {
                if (!ea && !eb) { // two pen handles: as long from their anchors
                    const auto ha = anchorOf.find(c.a), hb = anchorOf.find(c.b);
                    if (ha == anchorOf.end() || hb == anchorOf.end() || !hasP(c.a) || !hasP(c.b) || !hasP(ha->second) || !hasP(hb->second)) break;
                    add(std::hypot(px(v, c.a) - px(v, ha->second), py(v, c.a) - py(v, ha->second)) - std::hypot(px(v, c.b) - px(v, hb->second), py(v, c.b) - py(v, hb->second)), id);
                    break;
                }
                if (!ea || !eb) break;
                // Round with round: the radius. Ellipse with ellipse: both axes (a reference's copy shares its center and
                // axis end, so only the other axis is left). Anything else: as long, a line and an arc, or two Beziers.
                const bool roundA = ea->type == SkType::Circle || ea->type == SkType::Arc, roundB = eb->type == SkType::Circle || eb->type == SkType::Arc;
                if (ea->type == SkType::Line && eb->type == SkType::Line)
                    add(std::hypot(px(v, ea->p1) - px(v, ea->p0), py(v, ea->p1) - py(v, ea->p0)) - std::hypot(px(v, eb->p1) - px(v, eb->p0), py(v, eb->p1) - py(v, eb->p0)), id);
                else if (roundA && roundB) add(rad(v, *ea) - rad(v, *eb), id);
                else if (ea->type == SkType::Ellipse && eb->type == SkType::Ellipse) {
                    add(rad(v, *ea) - rad(v, *eb), id);
                    if (ea->p0 != eb->p0 || ea->p1 != eb->p1)
                        add(std::hypot(px(v, ea->p1) - px(v, ea->p0), py(v, ea->p1) - py(v, ea->p0)) - std::hypot(px(v, eb->p1) - px(v, eb->p0), py(v, eb->p1) - py(v, eb->p0)), id);
                } else add(curveLength(v, *ea) - curveLength(v, *eb), id);
                break;
            }
            case ConType::Tangent: {
                if (!ea || !eb) break;
                if (ea->type == SkType::Ellipse || eb->type == SkType::Ellipse || ea->type == SkType::Equation || eb->type == SkType::Equation) break; // the buttons don't offer it
                if (ea->type == SkType::Bezier || ea->type == SkType::Nurbs || eb->type == SkType::Bezier || eb->type == SkType::Nurbs) {
                    // A control curve leaves its end along its first control leg, so that leg lines up with whatever it joins. Only at a shared end.
                    auto joints = [](const SkEntity& e) { return e.type == SkType::Arc ? std::pair<int, int>{e.p1, e.p2} : e.type == SkType::Circle ? std::pair<int, int>{0, 0} : std::pair<int, int>{e.p0, e.p1}; };
                    const auto ja = joints(*ea), jb = joints(*eb);
                    int at = ea->type != SkType::Arc && eb->type != SkType::Arc && skJointOf(*ea, *eb) ? skJointOf(*ea, *eb)
                        : ja.first && (ja.first == jb.first || ja.first == jb.second) ? ja.first : ja.second && (ja.second == jb.first || ja.second == jb.second) ? ja.second : 0;
                    const bool freeA = ea->type == SkType::Bezier || ea->type == SkType::Nurbs, freeB = eb->type == SkType::Bezier || eb->type == SkType::Nurbs;
                    if (!at && freeA != freeB) {
                        // Not joined to the line, circle or arc: tangent at an end held on it (On curve), or else touching it
                        // somewhere along the curve.
                        const SkEntity& curve = freeA ? *ea : *eb;
                        const SkEntity& other = freeA ? *eb : *ea;
                        for (const SkConstraint& k : s.constraints)
                            if (k.type == ConType::PointOnEntity && k.b == other.id && (k.a == curve.p0 || k.a == curve.p1)) at = k.a;
                        if (at) {
                            const std::vector<int> ids = skControlIds(curve);
                            const int next = at == curve.p0 ? ids[1] : ids[ids.size() - 2];
                            double dx = px(v, next) - px(v, at), dy = py(v, next) - py(v, at), ox, oy;
                            if (other.type == SkType::Line) { ox = px(v, other.p1) - px(v, other.p0); oy = py(v, other.p1) - py(v, other.p0); }
                            else { ox = -(py(v, at) - py(v, other.p0)); oy = px(v, at) - px(v, other.p0); } // square to the radius
                            const double la = std::max(std::hypot(dx, dy), 1e-9), lb = std::max(std::hypot(ox, oy), 1e-9);
                            add((dx * oy - dy * ox) / (la * lb), id);
                            break;
                        }
                        std::vector<std::pair<double, double>> control, line;
                        for (int point : skControlIds(curve)) control.push_back({px(v, point), py(v, point)});
                        skControlCurve(curve.type, control, 192, line);
                        if (line.size() < 3) break;
                        // The gap along the curve: to the line, signed, or to the circle's center. The curve touches where
                        // it comes nearest, from whichever side most of it is on; a parabola through the nearest three
                        // samples finds that spot between them, so the residual moves smoothly.
                        std::vector<double> d;
                        double mean = 0;
                        for (const auto& [x, y] : line) {
                            d.push_back(other.type == SkType::Line ? lineDist(v, other, x, y) : std::hypot(x - px(v, other.p0), y - py(v, other.p0)));
                            mean += d.back();
                        }
                        mean /= d.size();
                        const double target = other.type == SkType::Line ? 0 : rad(v, other);
                        const double side = mean >= target ? 1 : -1; // outside the circle (or on the line's positive side): its least gap
                        size_t k = 0;
                        for (size_t i = 1; i < d.size(); ++i) if (side * d[i] < side * d[k]) k = i;
                        double nearest = side * d[k];
                        if (k > 0 && k + 1 < d.size()) {
                            const double f0 = side * d[k - 1], f1 = side * d[k], f2 = side * d[k + 1], bend = f0 - 2 * f1 + f2;
                            if (bend > 1e-15) nearest = f1 - (f0 - f2) * (f0 - f2) / (8 * bend);
                        }
                        add(side * nearest - target, id);
                        break;
                    }
                    if (!at && freeA && freeB) {
                        // Two free curves, one's end held on the other (On curve, as a projected model edge is): that
                        // end's first control leg lines up with the other curve where it passes.
                        bool done = false;
                        for (int pass = 0; pass < 2 && !done; ++pass) {
                            const SkEntity& curve = pass ? *eb : *ea;
                            const SkEntity& other = pass ? *ea : *eb;
                            for (const SkConstraint& k : s.constraints) {
                                if (k.type != ConType::PointOnEntity || k.b != other.id || (k.a != curve.p0 && k.a != curve.p1)) continue;
                                const std::vector<int> ids = skControlIds(curve);
                                const int end = k.a, next = end == curve.p0 ? ids[1] : ids[ids.size() - 2];
                                const double dx = px(v, next) - px(v, end), dy = py(v, next) - py(v, end);
                                std::vector<std::pair<double, double>> control, line;
                                for (int point : skControlIds(other)) control.push_back({px(v, point), py(v, point)});
                                skControlCurve(other.type, control, 192, line);
                                if (line.size() < 2) break;
                                const double qx = px(v, end), qy = py(v, end);
                                // The other curve's direction where the end comes nearest, blended between the samples'
                                // own directions: a segment's direction would jump at each sample, and the solver's
                                // differences across that jump would send it the wrong way.
                                const size_t count = line.size();
                                std::vector<std::pair<double, double>> along(count);
                                for (size_t m = 0; m < count; ++m) {
                                    const auto& a = line[m == 0 ? 0 : m - 1];
                                    const auto& b = line[m + 1 < count ? m + 1 : count - 1];
                                    const double sx = b.first - a.first, sy = b.second - a.second, l = std::max(std::hypot(sx, sy), 1e-18);
                                    along[m] = {sx / l, sy / l};
                                }
                                double best = 1e300, ox = 1, oy = 0;
                                for (size_t m = 0; m + 1 < count; ++m) {
                                    const double sx = line[m + 1].first - line[m].first, sy = line[m + 1].second - line[m].second, l = std::max(sx * sx + sy * sy, 1e-18);
                                    const double t = std::clamp(((qx - line[m].first) * sx + (qy - line[m].second) * sy) / l, 0.0, 1.0);
                                    const double d = std::hypot(qx - line[m].first - sx * t, qy - line[m].second - sy * t);
                                    if (d < best) { best = d; ox = (1 - t) * along[m].first + t * along[m + 1].first; oy = (1 - t) * along[m].second + t * along[m + 1].second; }
                                }
                                const double la = std::max(std::hypot(dx, dy), 1e-9), lb = std::max(std::hypot(ox, oy), 1e-9);
                                add((dx * oy - dy * ox) / (la * lb), id);
                                done = true;
                                break;
                            }
                        }
                        if (done) break;
                    }
                    if (!at) break;
                    auto leaving = [&](const SkEntity& e, double& dx, double& dy) {
                        if (e.type == SkType::Arc) { // square to the radius there
                            const double rx = px(v, at) - px(v, e.p0), ry = py(v, at) - py(v, e.p0);
                            dx = -ry; dy = rx;
                        } else if (e.type == SkType::Line) {
                            dx = px(v, e.p1) - px(v, e.p0); dy = py(v, e.p1) - py(v, e.p0);
                        } else {
                            const std::vector<int> ids = skControlIds(e); // a missing handle leaves along the next one
                            const int next = at == e.p0 ? ids[1] : ids[ids.size() - 2];
                            dx = px(v, next) - px(v, at); dy = py(v, next) - py(v, at);
                        }
                        const double len = std::max(std::hypot(dx, dy), 1e-9);
                        dx /= len; dy /= len;
                    };
                    double ax, ay, bx, by;
                    leaving(*ea, ax, ay);
                    leaving(*eb, bx, by);
                    add(ax * by - ay * bx, id);
                    break;
                }
                const SkEntity* l = ea->type == SkType::Line ? ea : eb->type == SkType::Line ? eb : nullptr;
                const SkEntity* k = l == ea ? eb : ea;
                // Curves that share an end touch there, which their distance can't show: at a joined end it barely changes
                // to first order, so the solver would see no constraint. There, the directions have to line up.
                auto endsOf = [](const SkEntity& e) { return e.type == SkType::Line ? std::pair<int, int>{e.p0, e.p1} : e.type == SkType::Arc ? std::pair<int, int>{e.p1, e.p2} : std::pair<int, int>{0, 0}; };
                const auto ka = endsOf(*ea), kb = endsOf(*eb);
                const int shared = ka.first && (ka.first == kb.first || ka.first == kb.second) ? ka.first : ka.second && (ka.second == kb.first || ka.second == kb.second) ? ka.second : 0;
                if (shared && (l ? k->type == SkType::Arc : ea->type == SkType::Arc && eb->type == SkType::Arc)) {
                    const double sx = px(v, shared), sy = py(v, shared);
                    double ax = sx - px(v, k->p0), ay = sy - py(v, k->p0);
                    const SkEntity* other = l ? l : (k == ea ? eb : ea);
                    double bx = l ? px(v, l->p1) - px(v, l->p0) : sx - px(v, other->p0), by = l ? py(v, l->p1) - py(v, l->p0) : sy - py(v, other->p0);
                    const double la = std::max(std::hypot(ax, ay), 1e-9), lb = std::max(std::hypot(bx, by), 1e-9);
                    ax /= la; ay /= la; bx /= lb; by /= lb;
                    add(l ? ax * bx + ay * by : ax * by - ay * bx, id); // a line square to the radius, or two radii in line
                    break;
                }
                if (l && k->type != SkType::Line) {
                    double d = lineDist(v, *l, px(v, k->p0), py(v, k->p0));
                    add(std::abs(d) - rad(v, *k), id);
                } else if (!l) { // two circles touching, from outside or from inside, whichever they're closer to
                    const double d = std::hypot(px(v, ea->p0) - px(v, eb->p0), py(v, ea->p0) - py(v, eb->p0));
                    const double outside = d - rad(v, *ea) - rad(v, *eb), inside = d - std::abs(rad(v, *ea) - rad(v, *eb));
                    add(std::abs(inside) < std::abs(outside) ? inside : outside, id);
                }
                break;
            }
            case ConType::PointOnEntity:
            case ConType::Intersection: { // Intersection: on both curves, b and axis
                auto onCurve = [&](const SkEntity* eb) {
                if (!hasP(c.a) || !eb) return;
                if (eb->type == SkType::Line) add(lineDist(v, *eb, px(v, c.a), py(v, c.a)), id);
                else if (eb->type == SkType::Ellipse) { // not the true distance, but zero exactly on the curve and close to it nearby
                    double ax = px(v, eb->p1) - px(v, eb->p0), ay = py(v, eb->p1) - py(v, eb->p0), major = std::max(std::hypot(ax, ay), 1e-9), minor = std::max(rad(v, *eb), 1e-9);
                    double dx = px(v, c.a) - px(v, eb->p0), dy = py(v, c.a) - py(v, eb->p0);
                    add((std::hypot((dx * ax + dy * ay) / (major * major), (dx * ay - dy * ax) / (major * minor)) - 1) * minor, id);
                }
                else if (skIsFreeCurve(eb->type)) { // to the line through points along it, which is what's drawn
                    std::vector<std::pair<double, double>> line;
                    if (eb->type == SkType::Equation) { for (size_t k = 0; k + 1 < eb->eqSamples.size(); k += 2) line.push_back({eb->eqSamples[k], eb->eqSamples[k + 1]}); }
                    else {
                        std::vector<std::pair<double, double>> control;
                        for (int point : skControlIds(*eb)) control.push_back({px(v, point), py(v, point)});
                        skControlCurve(eb->type, control, 96, line);
                    }
                    // Signed, by the side of the curve the point is on: an unsigned distance has a crease at zero that
                    // the solver's differences can't read, so a point held on the curve while something else (a tangent)
                    // pulls on it would crawl instead of converging. Past the ends it stays the distance to the end.
                    double best = 1e300, sign = 1;
                    const double qx = px(v, c.a), qy = py(v, c.a);
                    for (size_t k = 0; k + 1 < line.size(); ++k) {
                        const double dx = line[k + 1].first - line[k].first, dy = line[k + 1].second - line[k].second, l = std::max(dx * dx + dy * dy, 1e-18);
                        const double raw = ((qx - line[k].first) * dx + (qy - line[k].second) * dy) / l, t = std::clamp(raw, 0.0, 1.0);
                        const double ex = qx - line[k].first - dx * t, ey = qy - line[k].second - dy * t, d = std::hypot(ex, ey);
                        if (d < best) {
                            best = d;
                            const bool beyond = (k == 0 && raw < 0) || (k + 2 == line.size() && raw > 1);
                            sign = beyond ? 1 : (dx * ey - dy * ex >= 0 ? 1 : -1);
                        }
                    }
                    if (best < 1e300) add(sign * best, id);
                }
                else add(std::hypot(px(v, c.a) - px(v, eb->p0), py(v, c.a) - py(v, eb->p0)) - rad(v, *eb), id);
                };
                onCurve(eb);
                if (c.type == ConType::Intersection) onCurve(ent(c.axis));
                break;
            }
            case ConType::PathLength: {
                double sum = 0;
                bool whole = !c.path.empty();
                for (int curve : c.path) {
                    const SkEntity* e = ent(curve);
                    if (!e) { whole = false; break; }
                    for (int p : skCurvePoints(*e)) whole = whole && hasP(p);
                    if (skHasRadius(e->type)) whole = whole && radiusIndex.count(e->id);
                    if (whole) sum += curveLength(v, *e);
                }
                if (whole) add(sum - c.value, id);
                break;
            }
            case ConType::Midpoint:
                if (hasP(c.a) && eb && eb->type == SkType::Arc) { // half way round, counter-clockwise from its start to its end
                    const double cx = px(v, eb->p0), cy = py(v, eb->p0), t0 = std::atan2(py(v, eb->p1) - cy, px(v, eb->p1) - cx);
                    double sweep = std::atan2(py(v, eb->p2) - cy, px(v, eb->p2) - cx) - t0;
                    if (sweep <= 0) sweep += 2 * 3.14159265358979323846;
                    add(px(v, c.a) - cx - rad(v, *eb) * std::cos(t0 + sweep / 2), id);
                    add(py(v, c.a) - cy - rad(v, *eb) * std::sin(t0 + sweep / 2), id);
                    break;
                }
                if (!hasP(c.a) || !eb || eb->type != SkType::Line) break;
                add(px(v, c.a) - 0.5 * (px(v, eb->p0) + px(v, eb->p1)), id);
                add(py(v, c.a) - 0.5 * (py(v, eb->p0) + py(v, eb->p1)), id);
                break;
            case ConType::Concentric:
                if (!ea || !eb || !skHasRadius(ea->type) || !skHasRadius(eb->type)) break;
                add(px(v, ea->p0) - px(v, eb->p0), id);
                add(py(v, ea->p0) - py(v, eb->p0), id);
                break;
            case ConType::Fix:
                if (!hasP(c.a)) break;
                add(px(v, c.a) - c.value, id);
                add(py(v, c.a) - c.value2, id);
                break;
            case ConType::FixX: // one axis only: the other stays free
                if (hasP(c.a)) add(px(v, c.a) - c.value, id);
                break;
            case ConType::FixY:
                if (hasP(c.a)) add(py(v, c.a) - c.value2, id);
                break;
            case ConType::Distance: {
                const int ca = centerOf(c.a), cb = centerOf(c.b);
                if (!hasP(ca) || !hasP(cb)) break;
                const double d = std::hypot(px(v, ca) - px(v, cb), py(v, ca) - py(v, cb));
                const bool ringA = ring(c.a), ringB = ring(c.b);
                if (!c.arcCond || (!ringA && !ringB)) { add(d - c.value, id); break; }
                const double ra = ringA ? rad(v, *ea) : 0, rb = ringB ? rad(v, *eb) : 0;
                // Nearest rims: the gap outside each other, or inside the bigger one while the smaller's center is in it.
                // Both read the same at that switch, so the solver sees no jump.
                const double m = c.arcCond == 2 ? d + ra + rb : d < std::max(ra, rb) ? std::abs(ra - rb) - d : d - ra - rb;
                add(m - c.value, id);
                break;
            }
            case ConType::HDistance:
                if (!hasP(centerOf(c.a)) || !hasP(centerOf(c.b))) break;
                add(px(v, centerOf(c.b)) - px(v, centerOf(c.a)) - c.value, id);
                break;
            case ConType::PointLineDistance:
                if (hasP(c.a) && eb && eb->type == SkType::Line) add(std::abs(lineDist(v, *eb, px(v, c.a), py(v, c.a))) - (c.diameter ? c.value / 2 : c.value), id);
                else if (ea && ring(c.a) && hasP(ea->p0) && eb && eb->type == SkType::Line) { // a circle or arc: from its center or rims
                    const double t = std::abs(lineDist(v, *eb, px(v, ea->p0), py(v, ea->p0)));
                    add((c.arcCond == 1 ? t - rad(v, *ea) : c.arcCond == 2 ? t + rad(v, *ea) : t) - c.value, id);
                }
                break;
            case ConType::VDistance:
                if (!hasP(centerOf(c.a)) || !hasP(centerOf(c.b))) break;
                add(py(v, centerOf(c.b)) - py(v, centerOf(c.a)) - c.value, id);
                break;
            case ConType::Radius:
                if (ea && skHasRadius(ea->type)) add(rad(v, *ea) - (c.diameter ? c.value / 2 : c.value), id);
                break;
            case ConType::OffsetCurve: {
                if (!ea || !eb) break;
                const auto shared = offsetAt.find(c.a);
                const double want = shared == offsetAt.end() ? c.value : (c.value < 0 ? -1 : 1) * at(v, shared->second);
                if (eb->type == SkType::Line) {
                    add(lineDist(v, *eb, px(v, ea->p0), py(v, ea->p0)) - want, id);
                    add(lineDist(v, *eb, px(v, ea->p1), py(v, ea->p1)) - want, id);
                } else add(rad(v, *ea) - rad(v, *eb) - want, id);
                break;
            }
            case ConType::OnEdge: // a converted curve shares its reference's points; a circle or ellipse also its size
                if (ea && eb && (ea->type == SkType::Circle || ea->type == SkType::Ellipse) && skHasRadius(eb->type)) add(rad(v, *ea) - rad(v, *eb), id);
                break;
            case ConType::OffsetEnd: {
                const SkEntity* curve = ent((int)c.value2);
                if (!curve || !hasP(c.a) || !hasP(c.b)) break;
                const double qx = px(v, c.a) - px(v, c.b), qy = py(v, c.a) - py(v, c.b);
                if (curve->type == SkType::Line) {
                    const double dx = px(v, curve->p1) - px(v, curve->p0), dy = py(v, curve->p1) - py(v, curve->p0), len = std::max(std::hypot(dx, dy), 1e-9);
                    add((qx * dx + qy * dy) / len, id); // straight out from the end, along neither way of the line
                } else {
                    const double rx = px(v, c.b) - px(v, curve->p0), ry = py(v, c.b) - py(v, curve->p0), len = std::max(std::hypot(rx, ry), 1e-9);
                    add((qx * ry - qy * rx) / len, id); // straight out along the radius
                }
                break;
            }
            case ConType::Symmetric: {
                // Each point pair: its middle on the axis, and the pair square to it. Circles and ellipses: radii as well.
                const SkEntity* axis = ent(c.axis);
                const auto rows = mirrorRows.find(c.id);
                if (!axis || axis->type != SkType::Line || rows == mirrorRows.end()) break;
                const double ox = px(v, axis->p0), oy = py(v, axis->p0), ex = px(v, axis->p1) - ox, ey = py(v, axis->p1) - oy, len = std::max(std::hypot(ex, ey), 1e-9);
                for (const auto& [p, q] : rows->second.points) {
                    if (!hasP(p) || !hasP(q)) continue;
                    const double mx = 0.5 * (px(v, p) + px(v, q)) - ox, my = 0.5 * (py(v, p) + py(v, q)) - oy;
                    add((mx * ey - my * ex) / len, id);
                    add(((px(v, q) - px(v, p)) * ex + (py(v, q) - py(v, p)) * ey) / len, id);
                }
                for (const auto& [a, b] : rows->second.radii) {
                    const SkEntity* ra = ent(a); const SkEntity* rb = ent(b);
                    if (ra && rb && radiusIndex.count(a) && radiusIndex.count(b)) add(rad(v, *ra) - rad(v, *rb), id);
                }
                break;
            }
            }
        }
    }

    // Central differences, the same as nudging each unknown alone, but unknowns that no row shares are nudged together
    // (greedy column coloring): a row reads one unknown of each color at most, so its difference is that unknown's
    // alone. A sketch of many constraints needs a few dozen residual passes instead of two per unknown.
    void jacobian(const std::vector<double>& v, int rows, std::vector<double>& J) const {
        const int n = (int)v.size();
        const double h = 1e-6;
        J.assign(size_t(rows) * n, 0.0);
        std::vector<int> read;
        std::vector<double> base;
        blockStart.clear(); rowBlock.clear();
        reads = &read;
        residuals(v, base, nullptr);
        reads = nullptr;
        std::vector<std::vector<int>> rowsOf(n); // per unknown: the rows that read it
        if ((int)base.size() == rows && (int)rowBlock.size() == rows) {
            std::vector<int> seen(n, -1);
            for (int i = 0; i < rows; ++i) {
                const int b = rowBlock[i];
                const size_t from = blockStart[b], to = b + 1 < (int)blockStart.size() ? blockStart[b + 1] : read.size();
                for (size_t k = from; k < to; ++k) if (seen[read[k]] != i) { seen[read[k]] = i; rowsOf[read[k]].push_back(i); }
            }
        } else for (int k = 0; k < n; ++k) for (int i = 0; i < rows; ++i) rowsOf[k].push_back(i); // can't tell: every row
        std::vector<std::vector<int>> colors; // the unknowns of each color
        std::vector<std::vector<int>> rowColors(rows);
        for (int k = 0; k < n; ++k) {
            if (rowsOf[k].empty()) continue; // nothing reads it: its column stays zero
            std::vector<char> taken(colors.size() + 1, 0);
            for (int i : rowsOf[k]) for (int c : rowColors[i]) taken[c] = 1;
            int c = 0;
            while (taken[c]) ++c;
            if (c == (int)colors.size()) colors.emplace_back();
            colors[c].push_back(k);
            for (int i : rowsOf[k]) rowColors[i].push_back(c);
        }
        std::vector<double> w = v, up, down;
        for (const std::vector<int>& group : colors) {
            for (int k : group) w[k] = v[k] + h;
            residuals(w, up, nullptr);
            for (int k : group) w[k] = v[k] - h;
            residuals(w, down, nullptr);
            for (int k : group) w[k] = v[k];
            for (int k : group) for (int i : rowsOf[k]) J[size_t(i) * n + k] = (up[i] - down[i]) / (2 * h);
        }
    }
};

// Solves A y = b for a small dense symmetric system, in place.
bool solveDense(std::vector<double>& A, std::vector<double>& b, int n) {
    for (int c = 0; c < n; ++c) {
        int piv = c;
        for (int i = c + 1; i < n; ++i) if (std::abs(A[size_t(i) * n + c]) > std::abs(A[size_t(piv) * n + c])) piv = i;
        if (std::abs(A[size_t(piv) * n + c]) < 1e-14) return false;
        if (piv != c) { for (int k = 0; k < n; ++k) std::swap(A[size_t(c) * n + k], A[size_t(piv) * n + k]); std::swap(b[c], b[piv]); }
        for (int i = c + 1; i < n; ++i) {
            double f = A[size_t(i) * n + c] / A[size_t(c) * n + c];
            if (f == 0) continue;
            for (int k = c; k < n; ++k) A[size_t(i) * n + k] -= f * A[size_t(c) * n + k];
            b[i] -= f * b[c];
        }
    }
    for (int i = n - 1; i >= 0; --i) {
        for (int k = i + 1; k < n; ++k) b[i] -= A[size_t(i) * n + k] * b[k];
        b[i] /= A[size_t(i) * n + i];
    }
    return true;
}

int rankOf(std::vector<double> J, int rows, int cols) {
    int rank = 0;
    for (int c = 0; c < cols && rank < rows; ++c) {
        int piv = rank;
        for (int i = rank + 1; i < rows; ++i) if (std::abs(J[size_t(i) * cols + c]) > std::abs(J[size_t(piv) * cols + c])) piv = i;
        if (std::abs(J[size_t(piv) * cols + c]) < 1e-7) continue;
        for (int k = 0; k < cols; ++k) std::swap(J[size_t(rank) * cols + k], J[size_t(piv) * cols + k]);
        for (int i = rank + 1; i < rows; ++i) {
            double f = J[size_t(i) * cols + c] / J[size_t(rank) * cols + c];
            if (f == 0) continue;
            for (int k = c; k < cols; ++k) J[size_t(i) * cols + k] -= f * J[size_t(rank) * cols + k];
        }
        ++rank;
    }
    return rank;
}

double normOf(const std::vector<double>& r) { double s = 0; for (double v : r) s += v * v; return std::sqrt(s); }

// Damped minimum-norm Gauss-Newton: y from (J J^T + lambda I) y = -r, then step = J^T y.
// copyPulls: points of pattern copies being dragged, which aren't unknowns, and where to.
void iterate(const System& sys, std::vector<double>& x, const std::vector<std::pair<int, double>>& pulls, const std::vector<SkPull>& copyPulls = {}) {
    const int n = (int)x.size();
    std::vector<double> r, J, tr;
    // Pulls weigh far less than constraints, so where they disagree a drag mostly gives way instead of bending them.
    const double weight = 0.05;
    auto full = [&](const std::vector<double>& v, std::vector<double>& out) {
        sys.residuals(v, out, nullptr);
        for (const SkPull& p : copyPulls) { out.push_back(weight * (sys.px(v, p.point) - p.x)); out.push_back(weight * (sys.py(v, p.point) - p.y)); }
        for (const auto& [idx, target] : pulls) out.push_back(weight * (v[idx] - target));
    };
    double lambda = 1e-9;
    for (int it = 0; it < 60; ++it) {
        sys.lean.clear();
        full(x, r);
        const int m = (int)r.size();
        if (m == 0 || normOf(r) < 1e-11) return;
        const int own = m - (int)pulls.size() - 2 * (int)copyPulls.size();
        sys.jacobian(x, own, J);
        J.resize(size_t(m) * n, 0.0);
        if (!copyPulls.empty()) {
            std::vector<double> w = x;
            for (int k = 0; k < n; ++k)
                for (int side : {1, -1}) {
                    w[k] = x[k] + side * 1e-6;
                    for (size_t p = 0; p < copyPulls.size(); ++p) {
                        J[size_t(own + 2 * p) * n + k] += side * weight * sys.px(w, copyPulls[p].point) / 2e-6;
                        J[size_t(own + 2 * p + 1) * n + k] += side * weight * sys.py(w, copyPulls[p].point) / 2e-6;
                    }
                    w[k] = x[k];
                }
        }
        for (size_t p = 0; p < pulls.size(); ++p) J[size_t(m - (int)pulls.size() + p) * n + pulls[p].first] = weight;
        // J J^T from each column's nonzero rows: a row only meets the few rows sharing its unknowns. Once per step,
        // as the damping tries only change its diagonal.
        std::vector<std::vector<int>> rowsOf(n);
        for (int i = 0; i < m; ++i) for (int k = 0; k < n; ++k) if (J[size_t(i) * n + k] != 0) rowsOf[k].push_back(i);
        std::vector<double> JJ(size_t(m) * m, 0.0);
        for (int k = 0; k < n; ++k)
            for (int i : rowsOf[k]) {
                const double a = J[size_t(i) * n + k];
                for (int j : rowsOf[k]) JJ[size_t(i) * m + j] += a * J[size_t(j) * n + k];
            }
        bool improved = false;
        for (int tries = 0; tries < 12 && !improved; ++tries) {
            std::vector<double> A = JJ, y(m);
            for (int i = 0; i < m; ++i) {
                A[size_t(i) * m + i] += lambda;
                y[i] = -r[i];
            }
            if (solveDense(A, y, m)) {
                std::vector<double> next = x;
                for (int k = 0; k < n; ++k) {
                    double s = 0;
                    for (int i : rowsOf[k]) s += J[size_t(i) * n + k] * y[i];
                    next[k] += s;
                }
                full(next, tr);
                if (normOf(tr) < normOf(r)) { x = next; improved = true; lambda = std::max(lambda * 0.3, 1e-12); break; }
            }
            lambda *= 10;
        }
        if (!improved) return;
    }
}
} // namespace

int skAddPoint(Sketch& s, double x, double y, double z) { SkPoint p; p.id = s.nextId++; p.x = x; p.y = y; p.z = z; s.points.push_back(p); return p.id; }
int skAddLine(Sketch& s, int p0, int p1) { SkEntity e; e.id = s.nextId++; e.type = SkType::Line; e.p0 = p0; e.p1 = p1; s.entities.push_back(e); return e.id; }
int skAddCircle(Sketch& s, int center, double r) { SkEntity e; e.id = s.nextId++; e.type = SkType::Circle; e.p0 = center; e.r = r; s.entities.push_back(e); return e.id; }
int skAddArc(Sketch& s, int center, int start, int end) {
    SkEntity e; e.id = s.nextId++; e.type = SkType::Arc; e.p0 = center; e.p1 = start; e.p2 = end;
    const SkPoint* c = findPoint(s, center); const SkPoint* a = findPoint(s, start);
    e.r = c && a ? std::hypot(a->x - c->x, a->y - c->y, a->z - c->z) : 1;
    s.entities.push_back(e);
    return e.id;
}
bool skMidpoint(const Sketch& s, const SkEntity& e, double& x, double& y, double* z) {
    const SkPoint* a = findPoint(s, e.p0); const SkPoint* b = findPoint(s, e.p1);
    if (z) *z = 0;
    if (!a || !b) return false;
    if (e.type == SkType::Line) { x = 0.5 * (a->x + b->x); y = 0.5 * (a->y + b->y); if (z) *z = 0.5 * (a->z + b->z); return true; }
    if (s.space) {
        std::vector<std::array<double, 3>> line;
        if (e.type == SkType::Arc) skSpaceOutline(s, e, line);
        if (line.size() < 3) return false;
        const std::array<double, 3>& m = line[line.size() / 2];
        x = m[0]; y = m[1]; if (z) *z = m[2];
        return true;
    }
    const SkPoint* end = e.type == SkType::Arc ? findPoint(s, e.p2) : nullptr; // from b to end, counter-clockwise about a
    if (!end) return false;
    const double pi = 3.14159265358979323846, t0 = std::atan2(b->y - a->y, b->x - a->x);
    double sweep = std::atan2(end->y - a->y, end->x - a->x) - t0;
    if (sweep <= 0) sweep += 2 * pi;
    x = a->x + e.r * std::cos(t0 + sweep / 2); y = a->y + e.r * std::sin(t0 + sweep / 2);
    return true;
}
void skSpaceOutline(const Sketch& s, const SkEntity& e, std::vector<std::array<double, 3>>& out) {
    out.clear();
    if (e.type == SkType::Line) {
        for (int id : {e.p0, e.p1}) if (const SkPoint* p = findPoint(s, id)) out.push_back({p->x, p->y, p->z});
    } else if (e.type == SkType::Arc) {
        const SkPoint* c = findPoint(s, e.p0); const SkPoint* p = findPoint(s, e.p1); const SkPoint* q = findPoint(s, e.p2);
        if (!c || !p || !q) return;
        const gp_XYZ o(c->x, c->y, c->z), a = gp_XYZ(p->x, p->y, p->z) - o, b = gp_XYZ(q->x, q->y, q->z) - o, n = a.Crossed(b);
        if (a.Modulus() < 1e-12 || n.Modulus() < 1e-18) return;
        const gp_XYZ u = a.Normalized(), w = n.Normalized().Crossed(u);
        const double sweep = std::atan2(n.Modulus(), a.Dot(b));
        for (int k = 0; k <= 64; ++k) { const gp_XYZ at = o + (u * std::cos(sweep * k / 64) + w * std::sin(sweep * k / 64)) * a.Modulus(); out.push_back({at.X(), at.Y(), at.Z()}); }
    } else if (e.type == SkType::Bezier || e.type == SkType::Nurbs) {
        std::vector<std::pair<double, double>> xy, z0, flat, high;
        for (int id : skControlIds(e)) { const SkPoint* p = findPoint(s, id); if (!p) return; xy.push_back({p->x, p->y}); z0.push_back({p->z, 0}); }
        const int n = xy.size() == 2 ? 1 : 96;
        skControlCurve(e.type, xy, n, flat);
        skControlCurve(e.type, z0, n, high);
        for (size_t k = 0; k < flat.size(); ++k) out.push_back({flat[k].first, flat[k].second, high[k].first});
    }
}
int skAddConstraint(Sketch& s, ConType type, int a, int b, double value, double value2, double value3) {
    for (const SkConstraint& c : s.constraints) // the same rule twice would only make the sketch look over-defined
        if (c.type == type && ((c.a == a && c.b == b) || (c.a == b && c.b == a)) && !skIsFix(type) && type != ConType::Distance && type != ConType::HDistance && type != ConType::VDistance && type != ConType::Radius && type != ConType::Angle)
            return c.id;
    SkConstraint c; c.id = s.nextId++; c.type = type; c.a = a; c.b = b; c.value = value; c.value2 = value2; c.value3 = value3;
    s.constraints.push_back(c);
    return c.id;
}
int skSpaceFillet(Sketch& s, int corner, double radius, std::string* why) {
    auto fail = [&](const char* text) { if (why) *why = text; return 0; };
    if (radius <= 1e-9) return fail("The radius has to be above zero.");
    if (!findPoint(s, corner) || skIsRef(s, corner)) return fail("Select a corner point of the sketch.");
    std::set<int> at = {corner};
    for (const SkConstraint& c : s.constraints) if (c.type == ConType::Coincident && (c.a == corner || c.b == corner)) at.insert(c.a == corner ? c.b : c.a);
    std::vector<SkEntity*> lines;
    for (SkEntity& e : s.entities) {
        bool uses = false;
        for (int p : skCurvePoints(e)) uses = uses || at.count(p);
        if (!uses) continue;
        if (e.type != SkType::Line || skIsRef(s, e.id)) return fail("In a 3D sketch, fillets work on a corner where two lines meet.");
        lines.push_back(&e);
    }
    if (lines.size() != 2) return fail("Fillets work on a corner where exactly two lines meet.");
    auto place = [&](int id) { const SkPoint* p = findPoint(s, id); return gp_XYZ(p->x, p->y, p->z); };
    const gp_XYZ o = place(corner);
    gp_XYZ way[2];
    double length[2];
    for (int k = 0; k < 2; ++k) {
        const gp_XYZ d = place(at.count(lines[k]->p0) ? lines[k]->p1 : lines[k]->p0) - o;
        length[k] = d.Modulus();
        if (length[k] < 1e-9) return fail("One of the lines has no length.");
        way[k] = d / length[k];
    }
    const double angle = std::atan2(way[0].Crossed(way[1]).Modulus(), way[0].Dot(way[1]));
    if (angle < 1e-4 || angle > 3.14159265358979323846 - 1e-4) return fail("The two lines run straight on, so there's no corner to round.");
    const double back = radius / std::tan(angle / 2);
    if (back > std::min(length[0], length[1]) - 1e-9) return fail("The radius is too large for the lines.");
    const gp_XYZ middle = o + (way[0] + way[1]).Normalized() * (radius / std::sin(angle / 2));
    const int ids[2] = {lines[0]->id, lines[1]->id};
    int ends[2];
    for (int k = 0; k < 2; ++k) {
        const gp_XYZ p = o + way[k] * back;
        ends[k] = skAddPoint(s, p.X(), p.Y(), p.Z());
        for (SkEntity& e : s.entities) if (e.id == ids[k]) (at.count(e.p0) ? e.p0 : e.p1) = ends[k];
    }
    const int arc = skAddArc(s, skAddPoint(s, middle.X(), middle.Y(), middle.Z()), ends[0], ends[1]);
    skAddConstraint(s, ConType::Tangent, ids[0], arc);
    skAddConstraint(s, ConType::Tangent, ids[1], arc);
    skAddConstraint(s, ConType::Radius, arc, 0, radius);
    // The corner stays where the lines would meet, so what holds it still does; nothing else needing it, it goes.
    bool held = false;
    auto joint = [&](const SkConstraint& c) { return c.type == ConType::Coincident && at.count(c.a) && at.count(c.b) && !skIsRef(s, c.a) && !skIsRef(s, c.b); };
    for (const SkConstraint& c : s.constraints) held = held || ((c.a == corner || c.b == corner) && !joint(c));
    if (held) for (int id : ids) skAddConstraint(s, ConType::PointOnEntity, corner, id);
    s.constraints.erase(std::remove_if(s.constraints.begin(), s.constraints.end(), joint), s.constraints.end());
    s.points.erase(std::remove_if(s.points.begin(), s.points.end(), [&](const SkPoint& p) { return at.count(p.id) && !(held && p.id == corner) && !skIsRef(s, p.id); }), s.points.end());
    return arc;
}
int skSpaceArcThrough(Sketch& s, int a, int b, double x, double y, double z, std::string* why) {
    const SkPoint* pa = findPoint(s, a); const SkPoint* pb = findPoint(s, b);
    if (!pa || !pb) return 0;
    const gp_XYZ A(pa->x, pa->y, pa->z), B(pb->x, pb->y, pb->z), C(x, y, z), u = B - A, v = C - A, n = u.Crossed(v);
    if (n.Modulus() < 1e-9 * std::max(u.Modulus() * v.Modulus(), 1e-18)) { if (why) *why = "The three points are in line, so no arc goes through them."; return 0; }
    if ((A - C).Dot(B - C) >= -1e-9 * u.SquareModulus()) { if (why) *why = "An arc in a 3D sketch turns less than half a circle. Use two for more."; return 0; }
    const gp_XYZ m = A + (n.Crossed(u) * v.SquareModulus() + v.Crossed(n) * u.SquareModulus()) / (2 * n.SquareModulus());
    return skAddArc(s, skAddPoint(s, m.X(), m.Y(), m.Z()), a, b);
}
bool skFlatten(const Sketch& s, const std::vector<int>& ids, const double toward[3], Sketch& out) {
    out = {};
    out.id = s.id;
    out.nextId = s.nextId;
    std::vector<int> points;
    auto want = [&](int id) { if (findPoint(s, id) && std::find(points.begin(), points.end(), id) == points.end()) points.push_back(id); };
    std::vector<int> curves;
    for (int id : ids) {
        if (const SkEntity* e = findEntity(s, id)) { curves.push_back(id); for (int p : skCurvePoints(*e)) want(p); }
        else want(id);
    }
    if (points.empty()) return false;
    auto place = [&](int id) { const SkPoint* p = findPoint(s, id); return gp_XYZ(p->x, p->y, p->z); };
    // Two lines that don't meet are measured by their directions alone: the second is drawn from the first's start.
    gp_XYZ shift(0, 0, 0);
    const SkEntity* la = curves.size() == 2 ? findEntity(s, curves[0]) : nullptr;
    const SkEntity* lb = curves.size() == 2 ? findEntity(s, curves[1]) : nullptr;
    const gp_XYZ o = place(points[0]);
    gp_XYZ x(0, 0, 0), n(0, 0, 0);
    double reach = 0;
    for (int id : points) { const gp_XYZ d = place(id) - o; if (d.Modulus() > reach) { reach = d.Modulus(); x = d; } }
    if (la && lb && la->type == SkType::Line && lb->type == SkType::Line) {
        const gp_XYZ da = place(la->p1) - place(la->p0), db = place(lb->p1) - place(lb->p0), nn = da.Crossed(db);
        if (da.Modulus() < 1e-9 || db.Modulus() < 1e-9) return false;
        x = da;
        if (nn.Modulus() > 1e-9 * da.Modulus() * db.Modulus()) {
            n = nn.Normalized();
            shift = n * -(place(lb->p0) - place(la->p0)).Dot(n);
        }
    }
    if (reach < 1e-12) return false;
    x.Normalize();
    if (n.Modulus() < 0.5) {
        double off = 0;
        for (int id : points) { const gp_XYZ d = place(id) - o, across = d - x * d.Dot(x); if (across.Modulus() > off) { off = across.Modulus(); n = x.Crossed(across); } }
        if (off < 1e-9 * reach) { // all in line: the plane through it facing the viewer most
            const gp_XYZ to(toward[0], toward[1], toward[2]);
            n = to - x * to.Dot(x);
            if (n.Modulus() < 1e-6) n = x.Crossed(std::abs(x.Z()) < 0.9 ? gp_XYZ(0, 0, 1) : gp_XYZ(1, 0, 0));
        }
        n.Normalize();
        if (n.Dot(gp_XYZ(toward[0], toward[1], toward[2])) < 0) n.Reverse();
    }
    const gp_XYZ y = n.Crossed(x);
    out.plane = 3;
    for (int k = 0; k < 3; ++k) { out.origin[k] = o.Coord(k + 1); out.xdir[k] = x.Coord(k + 1); out.ydir[k] = y.Coord(k + 1); }
    for (int id : points) {
        const bool second = lb && shift.Modulus() > 0 && (id == lb->p0 || id == lb->p1) && id != la->p0 && id != la->p1;
        const gp_XYZ d = place(id) - o + (second ? shift : gp_XYZ(0, 0, 0));
        if (std::abs(d.Dot(n)) > 1e-6 * std::max(reach, 1e-6)) return false;
        SkPoint p;
        p.id = id; p.x = d.Dot(x); p.y = d.Dot(y);
        out.points.push_back(p);
    }
    for (int id : curves) {
        SkEntity e = *findEntity(s, id);
        if (e.type == SkType::Arc) { // flat arcs go counterclockwise
            const SkPoint* c = findPoint(out, e.p0); const SkPoint* a = findPoint(out, e.p1); const SkPoint* b = findPoint(out, e.p2);
            if ((a->x - c->x) * (b->y - c->y) - (a->y - c->y) * (b->x - c->x) < 0) std::swap(e.p1, e.p2);
        }
        out.entities.push_back(e);
    }
    return true;
}
int skAddSymmetric(Sketch& s, int a, int b, int axis) {
    const SkEntity* l = findEntity(s, axis);
    if (!l || l->type != SkType::Line || !a || !b || a == b || a == axis || b == axis) return 0;
    const SkEntity* ea = findEntity(s, a);
    const SkEntity* eb = findEntity(s, b);
    const bool curves = ea && eb && ea->type == eb->type && ea->type != SkType::Equation &&
                        (!skIsFreeCurve(ea->type) || skControlIds(*ea).size() == skControlIds(*eb).size());
    if (!curves && (!findPoint(s, a) || !findPoint(s, b))) return 0;
    SkMirrorPair pair{a, b, false};
    // A line's or control curve's ends pair with the other's nearest their mirror image, so it doesn't flip over.
    if (curves && (ea->type == SkType::Line || skIsFreeCurve(ea->type))) {
        const SkPoint* o = findPoint(s, l->p0); const SkPoint* e = findPoint(s, l->p1);
        const double dx = e->x - o->x, dy = e->y - o->y, len2 = std::max(dx * dx + dy * dy, 1e-18);
        auto dist = [&](int mirrored, int to) {
            const SkPoint* p = findPoint(s, mirrored); const SkPoint* q = findPoint(s, to);
            if (!p || !q) return 0.0;
            const double t = ((p->x - o->x) * dx + (p->y - o->y) * dy) / len2, fx = o->x + dx * t, fy = o->y + dy * t;
            return std::hypot(2 * fx - p->x - q->x, 2 * fy - p->y - q->y);
        };
        pair.reversed = dist(ea->p0, eb->p1) + dist(ea->p1, eb->p0) < dist(ea->p0, eb->p0) + dist(ea->p1, eb->p1);
    }
    for (SkConstraint& c : s.constraints) {
        if (c.type != ConType::Symmetric || c.axis != axis) continue;
        for (const SkMirrorPair& m : c.pairs) if ((m.a == a && m.b == b) || (m.a == b && m.b == a)) return c.id;
        c.pairs.push_back(pair);
        return c.id;
    }
    SkConstraint c; c.id = s.nextId++; c.type = ConType::Symmetric; c.axis = axis; c.pairs = {pair};
    s.constraints.push_back(c);
    return c.id;
}
bool skMirrorPoints(const SkEntity* ea, const SkEntity* eb, const SkMirrorPair& m, std::vector<std::pair<int, int>>& out) {
    if (!ea && !eb) { out.push_back({m.a, m.b}); return false; }
    if (!ea || !eb || ea->type != eb->type) return false;
    switch (ea->type) {
    case SkType::Line:
        out.push_back({ea->p0, m.reversed ? eb->p1 : eb->p0});
        out.push_back({ea->p1, m.reversed ? eb->p0 : eb->p1});
        return false;
    case SkType::Circle: out.push_back({ea->p0, eb->p0}); return true;
    case SkType::Ellipse: out.push_back({ea->p0, eb->p0}); out.push_back({ea->p1, eb->p1}); return true;
    case SkType::Arc: // mirrored, it turns the other way: arcs run counter-clockwise, so its start is the image's end
        out.push_back({ea->p0, eb->p0}); out.push_back({ea->p1, eb->p2}); out.push_back({ea->p2, eb->p1});
        return false; // its ends on its circle hold the radius
    case SkType::Bezier: case SkType::Nurbs: {
        std::vector<int> pa = {ea->p0}, pb = {eb->p0};
        pa.insert(pa.end(), ea->ctrl.begin(), ea->ctrl.end()); pa.push_back(ea->p1);
        pb.insert(pb.end(), eb->ctrl.begin(), eb->ctrl.end()); pb.push_back(eb->p1);
        if (pa.size() != pb.size()) return false;
        for (size_t i = 0; i < pa.size(); ++i) out.push_back({pa[i], pb[m.reversed ? pa.size() - 1 - i : i]});
        return false;
    }
    default: return false;
    }
}
std::vector<int> skConstraintIds(const SkConstraint& c) {
    std::vector<int> ids;
    for (int id : {c.a, c.b, c.axis}) if (id) ids.push_back(id);
    ids.insert(ids.end(), c.path.begin(), c.path.end());
    for (const SkMirrorPair& m : c.pairs) { ids.push_back(m.a); ids.push_back(m.b); }
    if (c.type == ConType::OffsetEnd && c.value2) ids.push_back((int)c.value2);
    return ids;
}
void skMapConstraintIds(SkConstraint& c, const std::function<int(int)>& to) {
    auto map = [&](int& id) { if (id) id = to(id); };
    map(c.a); map(c.b); map(c.axis);
    for (int& id : c.path) map(id);
    for (SkMirrorPair& m : c.pairs) { map(m.a); map(m.b); }
    if (c.type == ConType::OffsetEnd && c.value2) c.value2 = to((int)c.value2);
}
bool skConstraintLoses(SkConstraint& c, const std::function<bool(int)>& gone) {
    if (c.type == ConType::Symmetric) {
        if (c.axis && gone(c.axis)) return true;
        c.pairs.erase(std::remove_if(c.pairs.begin(), c.pairs.end(), [&](const SkMirrorPair& m) { return gone(m.a) || gone(m.b); }), c.pairs.end());
        return c.pairs.empty();
    }
    for (int id : skConstraintIds(c)) if (gone(id)) return true;
    return false;
}
void skUpgradeSketch(Sketch& s) {
    // Symmetric: one pair in a and b (value 1: two lines crossed over) becomes its pairs, then one relation per axis.
    for (SkConstraint& c : s.constraints)
        if (c.type == ConType::Symmetric && c.pairs.empty() && c.a && c.b) {
            c.pairs = {{c.a, c.b, c.value > 0.5}};
            c.a = c.b = 0; c.value = 0;
        }
    std::map<int, int> firstOf; // axis -> the relation that keeps its pairs
    for (SkConstraint& c : s.constraints) {
        if (c.type != ConType::Symmetric) continue;
        auto [at, fresh] = firstOf.insert({c.axis, c.id});
        if (fresh) continue;
        for (SkConstraint& k : s.constraints) if (k.id == at->second) k.pairs.insert(k.pairs.end(), c.pairs.begin(), c.pairs.end());
        c.pairs.clear();
    }
    s.constraints.erase(std::remove_if(s.constraints.begin(), s.constraints.end(), [](const SkConstraint& c) { return c.type == ConType::Symmetric && c.pairs.empty(); }), s.constraints.end());
    // A mirrored circle or ellipse was its points' pairs and Equal: now one curve pair, which holds the radius too.
    std::vector<int> drop;
    for (const SkConstraint& eq : s.constraints) {
        if (eq.type != ConType::Equal) continue;
        const SkEntity* ea = findEntity(s, eq.a); const SkEntity* eb = findEntity(s, eq.b);
        if (!ea || !eb || ea->type != eb->type || (ea->type != SkType::Circle && ea->type != SkType::Ellipse)) continue;
        for (SkConstraint& c : s.constraints) {
            if (c.type != ConType::Symmetric) continue;
            auto has = [&](int p, int q) { for (const SkMirrorPair& m : c.pairs) if ((m.a == p && m.b == q) || (m.a == q && m.b == p)) return true; return false; };
            if (!has(ea->p0, eb->p0) || (ea->type == SkType::Ellipse && !has(ea->p1, eb->p1))) continue;
            c.pairs.push_back({ea->id, eb->id, false});
            drop.push_back(eq.id);
            break;
        }
    }
    s.constraints.erase(std::remove_if(s.constraints.begin(), s.constraints.end(), [&](const SkConstraint& c) { return std::find(drop.begin(), drop.end(), c.id) != drop.end(); }), s.constraints.end());
    // Equal between two joined pen segments was their handles there: now between the handle points.
    std::vector<int> lost;
    for (SkConstraint& c : s.constraints) {
        if (c.type != ConType::Equal || c.value2 > 0.5) continue;
        const SkEntity* ea = findEntity(s, c.a); const SkEntity* eb = findEntity(s, c.b);
        if (!ea || !eb || !skIsBezierSegment(*ea) || !skIsBezierSegment(*eb)) continue;
        const int at = skJointOf(*ea, *eb);
        if (!at) continue;
        const bool chained = ea->p1 == at && eb->p0 == at;
        const int ha = skHandleAt(*ea, at, chained || ea->p0 != at), hb = skHandleAt(*eb, at, !chained && eb->p1 == at);
        if (ha && hb && ha != hb) { c.a = ha; c.b = hb; }
        else lost.push_back(c.id);
    }
    s.constraints.erase(std::remove_if(s.constraints.begin(), s.constraints.end(), [&](const SkConstraint& c) { return std::find(lost.begin(), lost.end(), c.id) != lost.end(); }), s.constraints.end());
}
std::vector<int> skAddRectangle(Sketch& s, double x0, double y0, double x1, double y1) {
    int a = skAddPoint(s, x0, y0), b = skAddPoint(s, x1, y0), c = skAddPoint(s, x1, y1), d = skAddPoint(s, x0, y1);
    std::vector<int> lines = {skAddLine(s, a, b), skAddLine(s, b, c), skAddLine(s, c, d), skAddLine(s, d, a)};
    skAddConstraint(s, ConType::Horizontal, lines[0]);
    skAddConstraint(s, ConType::Vertical, lines[1]);
    skAddConstraint(s, ConType::Horizontal, lines[2]);
    skAddConstraint(s, ConType::Vertical, lines[3]);
    return lines;
}
bool skCircleThrough(double ax, double ay, double bx, double by, double cx, double cy, double& cu, double& cv) {
    const double d = 2 * ((bx - ax) * (cy - ay) - (by - ay) * (cx - ax));
    const double span = std::max({std::hypot(bx - ax, by - ay), std::hypot(cx - ax, cy - ay), 1e-12});
    if (std::abs(d) < span * span * 1e-5) return false;
    const double b2 = (bx - ax) * (bx - ax) + (by - ay) * (by - ay), c2 = (cx - ax) * (cx - ax) + (cy - ay) * (cy - ay);
    cu = ax + ((cy - ay) * b2 - (by - ay) * c2) / d;
    cv = ay + ((bx - ax) * c2 - (cx - ax) * b2) / d;
    return true;
}
namespace {
// Arcs run counter-clockwise, so the ends swap when that's what passes through (cx, cy).
bool startsAtFirst(double cu, double cv, double ax, double ay, double bx, double by, double cx, double cy) {
    const double t0 = std::atan2(ay - cv, ax - cu);
    double t1 = std::atan2(by - cv, bx - cu), tc = std::atan2(cy - cv, cx - cu);
    while (t1 <= t0) t1 += 2 * kPi;
    while (tc < t0) tc += 2 * kPi;
    return tc <= t1;
}
} // namespace
int skAddArcThrough(Sketch& s, int a, int b, double cx, double cy) {
    const SkPoint* pa = findPoint(s, a); const SkPoint* pb = findPoint(s, b);
    double cu, cv;
    if (!pa || !pb || !skCircleThrough(pa->x, pa->y, pb->x, pb->y, cx, cy, cu, cv)) return 0;
    const bool keep = startsAtFirst(cu, cv, pa->x, pa->y, pb->x, pb->y, cx, cy);
    const int center = skAddPoint(s, cu, cv);
    return skAddArc(s, center, keep ? a : b, keep ? b : a);
}
std::vector<int> skAddParallelogram(Sketch& s, int a, int b, int c) {
    const SkPoint* pa = findPoint(s, a); const SkPoint* pc = findPoint(s, c); const SkPoint* pb = findPoint(s, b);
    const int d = skAddPoint(s, pa->x + pc->x - pb->x, pa->y + pc->y - pb->y);
    std::vector<int> lines = {skAddLine(s, a, b), skAddLine(s, b, c), skAddLine(s, c, d), skAddLine(s, d, a)};
    skAddConstraint(s, ConType::Parallel, lines[0], lines[2]);
    skAddConstraint(s, ConType::Parallel, lines[1], lines[3]);
    return lines;
}
std::vector<int> skAddCenterRectangle(Sketch& s, int center, double u, double v) {
    const SkPoint* c = findPoint(s, center);
    std::vector<int> lines = skAddRectangle(s, 2 * c->x - u, 2 * c->y - v, u, v);
    auto corner = [&](int i) { return findEntity(s, lines[i])->p0; };
    for (auto [from, to] : {std::pair<int, int>{0, 2}, {1, 3}}) {
        const int diagonal = skAddLine(s, corner(from), corner(to));
        for (SkEntity& e : s.entities) if (e.id == diagonal) e.construction = true;
        skAddConstraint(s, ConType::Midpoint, center, diagonal);
    }
    return lines;
}
std::vector<int> skAddSlot(Sketch& s, int a, int b, double r) {
    const SkPoint* pa = findPoint(s, a); const SkPoint* pb = findPoint(s, b);
    const double ax = pa->x, ay = pa->y, bx = pb->x, by = pb->y, len = std::max(std::hypot(bx - ax, by - ay), 1e-12);
    const double nx = -(by - ay) / len * r, ny = (bx - ax) / len * r;
    const int center = skAddLine(s, a, b);
    for (SkEntity& e : s.entities) if (e.id == center) e.construction = true;
    const int aLeft = skAddPoint(s, ax + nx, ay + ny), bLeft = skAddPoint(s, bx + nx, by + ny), bRight = skAddPoint(s, bx - nx, by - ny), aRight = skAddPoint(s, ax - nx, ay - ny);
    const int left = skAddLine(s, aLeft, bLeft), right = skAddLine(s, aRight, bRight);
    const int capB = skAddArc(s, b, bRight, bLeft), capA = skAddArc(s, a, aLeft, aRight);
    skAddConstraint(s, ConType::Equal, capA, capB);
    for (int line : {left, right}) for (int cap : {capA, capB}) skAddConstraint(s, ConType::Tangent, line, cap);
    return {center, left, right, capA, capB};
}
std::vector<int> skAddCenterSlot(Sketch& s, int mid, int end, double r) {
    const SkPoint* m = findPoint(s, mid); const SkPoint* e = findPoint(s, end);
    const int other = skAddPoint(s, 2 * m->x - e->x, 2 * m->y - e->y);
    std::vector<int> slot = skAddSlot(s, other, end, r);
    skAddConstraint(s, ConType::Midpoint, mid, slot[0]);
    return slot;
}
std::vector<int> skAddArcSlot(Sketch& s, int a, int b, double cx, double cy, double r) {
    const SkPoint* pa = findPoint(s, a); const SkPoint* pb = findPoint(s, b);
    double cu, cv;
    if (!pa || !pb || !skCircleThrough(pa->x, pa->y, pb->x, pb->y, cx, cy, cu, cv)) return {};
    const double R = std::hypot(pa->x - cu, pa->y - cv);
    if (r <= 0 || r >= R) return {};
    if (!startsAtFirst(cu, cv, pa->x, pa->y, pb->x, pb->y, cx, cy)) std::swap(a, b); // so a to b runs counter-clockwise
    pa = findPoint(s, a); pb = findPoint(s, b);
    const double ax = pa->x, ay = pa->y, bx = pb->x, by = pb->y;
    const double aux = (ax - cu) / R, auy = (ay - cv) / R, bux = (bx - cu) / R, buy = (by - cv) / R;
    const int c = skAddPoint(s, cu, cv);
    const int center = skAddArc(s, c, a, b);
    for (SkEntity& e : s.entities) if (e.id == center) e.construction = true;
    const int aOut = skAddPoint(s, ax + aux * r, ay + auy * r), aIn = skAddPoint(s, ax - aux * r, ay - auy * r);
    const int bOut = skAddPoint(s, bx + bux * r, by + buy * r), bIn = skAddPoint(s, bx - bux * r, by - buy * r);
    const int outer = skAddArc(s, c, aOut, bOut), inner = skAddArc(s, c, aIn, bIn);
    const int capB = skAddArc(s, b, bOut, bIn), capA = skAddArc(s, a, aIn, aOut); // each cap bulges past the end of the center arc
    skAddConstraint(s, ConType::Equal, capA, capB);
    for (int side : {outer, inner}) for (int cap : {capA, capB}) skAddConstraint(s, ConType::Tangent, side, cap);
    return {center, outer, inner, capA, capB};
}
namespace {
// The points an offset made for its curves' ends, which its Offset end relations hold.
std::set<int> offsetOwnPoints(const Sketch& s, const SkOffset& off) {
    std::set<int> out;
    for (const std::vector<int>* list : {&off.curves, &off.curves2})
        for (int id : *list)
            if (const SkEntity* e = findEntity(s, id)) { if (e->type != SkType::Circle) out.insert(e->p1); if (e->type == SkType::Line) out.insert(e->p0); if (e->type == SkType::Arc) out.insert(e->p2); }
    return out;
}
// What an offset is no longer kept by goes with it: its Offset and Offset end relations. Its curves are then plain,
// and its dimension stays, as a plain dimension on them.
void releaseOffset(Sketch& s, int offsetId) {
    const SkOffset* off = nullptr;
    for (const SkOffset& o : s.offsets) if (o.id == offsetId) off = &o;
    if (!off) return;
    std::set<int> curves(off->curves.begin(), off->curves.end());
    curves.insert(off->curves2.begin(), off->curves2.end());
    const std::set<int> points = offsetOwnPoints(s, *off);
    s.constraints.erase(std::remove_if(s.constraints.begin(), s.constraints.end(), [&](const SkConstraint& c) {
        return (c.type == ConType::OffsetCurve && curves.count(c.a)) || (c.type == ConType::OffsetEnd && points.count(c.a));
    }), s.constraints.end());
    s.offsets.erase(std::remove_if(s.offsets.begin(), s.offsets.end(), [&](const SkOffset& o) { return o.id == offsetId; }), s.offsets.end());
}
// A piece of a group is being removed or cut, so what's left of the group is plain curves.
void releaseGroupsOf(Sketch& s, int entity) {
    s.polygons.erase(std::remove_if(s.polygons.begin(), s.polygons.end(), [&](const SkPolygon& p) {
        return p.circle == entity || std::find(p.lines.begin(), p.lines.end(), entity) != p.lines.end();
    }), s.polygons.end());
    auto has = [&](const std::vector<int>& list) { return std::find(list.begin(), list.end(), entity) != list.end(); };
    std::vector<int> released;
    for (const SkOffset& o : s.offsets) if (has(o.sources) || has(o.curves) || has(o.curves2)) released.push_back(o.id);
    for (int id : released) releaseOffset(s, id);
    // A pattern losing a copy becomes plain curves; one losing a source copies the rest; one losing its line keeps its direction.
    s.patterns.erase(std::remove_if(s.patterns.begin(), s.patterns.end(), [&](const SkPattern& p) { return has(p.curves); }), s.patterns.end());
    for (SkPattern& p : s.patterns) {
        p.sources.erase(std::remove(p.sources.begin(), p.sources.end(), entity), p.sources.end());
        for (int which = 0; which < 2; ++which) {
            int& dir = which ? p.dir2 : p.dir;
            if (p.circular || dir != entity) continue;
            if (const SkEntity* e = findEntity(s, entity))
                if (const SkPoint* a = findPoint(s, e->p0)) if (const SkPoint* b = findPoint(s, e->p1)) (which ? p.angle2 : p.angle) = std::atan2(b->y - a->y, b->x - a->x) * 180 / kPi;
            dir = 0;
        }
    }
    // A text losing a letter's curve becomes plain curves; one losing its guide stays, from a point where the guide began.
    s.texts.erase(std::remove_if(s.texts.begin(), s.texts.end(), [&](const SkText& t) { return has(t.curves); }), s.texts.end());
    for (SkText& t : s.texts) {
        if (t.curve != entity) continue;
        const SkEntity* e = findEntity(s, entity);
        const SkPoint* start = e ? findPoint(s, e->type == SkType::Arc ? e->p2 : e->p0) : nullptr; // an arc is read clockwise, from its end
        double angle = 0;
        if (e && start && e->type == SkType::Line) if (const SkPoint* end = findPoint(s, e->p1)) angle = std::atan2(end->y - start->y, end->x - start->x) * 180 / kPi;
        t.curve = 0;
        t.angle = angle; t.angleExpr.clear();
        if (start) t.anchor = skAddPoint(s, start->x, start->y);
    }
}

struct OffsetStep { int id; bool forward; };
struct OffsetChain { std::vector<OffsetStep> steps; bool closed = false; };
// Joined curves as chains running end to end. Points joined by a constraint or lying together count as one.
std::vector<OffsetChain> offsetChains(const Sketch& s, const std::vector<int>& sources) {
    std::map<int, int> parent;
    std::function<int(int)> find = [&](int a) { auto it = parent.find(a); if (it == parent.end() || it->second == a) return a; return parent[a] = find(it->second); };
    for (const SkConstraint& c : s.constraints) if (c.type == ConType::Coincident) parent[find(c.a)] = find(c.b);
    for (size_t i = 0; i < s.points.size(); ++i)
        for (size_t j = i + 1; j < s.points.size(); ++j)
            if (std::hypot(s.points[i].x - s.points[j].x, s.points[i].y - s.points[j].y) < 1e-7) parent[find(s.points[i].id)] = find(s.points[j].id);
    auto startOf = [&](const SkEntity& e) { return find(e.type == SkType::Arc ? e.p1 : e.p0); };
    auto endOf = [&](const SkEntity& e) { return find(e.type == SkType::Arc ? e.p2 : e.p1); };
    std::set<int> used;
    std::vector<OffsetChain> chains;
    for (int id : sources) {
        const SkEntity* e = findEntity(s, id);
        if (!e || used.count(id)) continue;
        used.insert(id);
        OffsetChain chain;
        chain.steps.push_back({id, true});
        if (e->type == SkType::Circle) { chain.closed = true; chains.push_back(chain); continue; }
        auto next = [&](int node, bool& forward) {
            for (int other : sources) {
                const SkEntity* k = findEntity(s, other);
                if (!k || used.count(other) || k->type == SkType::Circle) continue;
                if (startOf(*k) == node) { forward = true; return other; }
                if (endOf(*k) == node) { forward = false; return other; }
            }
            return 0;
        };
        const int first = startOf(*e);
        int tail = endOf(*e), head = first;
        while (tail != head || chain.steps.size() == 1) {
            bool forward = true;
            const int other = next(tail, forward);
            if (!other) break;
            used.insert(other);
            chain.steps.push_back({other, forward});
            const SkEntity* k = findEntity(s, other);
            tail = forward ? endOf(*k) : startOf(*k);
        }
        chain.closed = tail == head && chain.steps.size() > 1;
        while (!chain.closed) {
            bool along = true;
            const int other = next(head, along);
            if (!other) break;
            used.insert(other);
            chain.steps.insert(chain.steps.begin(), {other, !along}); // walking back into this one, it ends where the chain starts
            const SkEntity* k = findEntity(s, other);
            head = along ? endOf(*k) : startOf(*k);
            chain.closed = tail == head;
        }
        chains.push_back(chain);
    }
    return chains;
}
// Where two offset curves meet, the crossing nearest to `hint`. A circle has r > 0; a line has r = 0, through (x, y) along (dx, dy).
struct OffsetShape { double x, y, dx, dy, r; };
bool offsetMeet(const OffsetShape& a, const OffsetShape& b, double hx, double hy, double& ox, double& oy) {
    double best = 1e300;
    auto consider = [&](double x, double y) { const double d = std::hypot(x - hx, y - hy); if (d < best) { best = d; ox = x; oy = y; } };
    if (a.r == 0 && b.r == 0) {
        const double cross = a.dx * b.dy - a.dy * b.dx;
        if (std::abs(cross) < 1e-12) return false;
        const double t = ((b.x - a.x) * b.dy - (b.y - a.y) * b.dx) / cross;
        consider(a.x + a.dx * t, a.y + a.dy * t);
    } else if (a.r == 0 || b.r == 0) {
        const OffsetShape& l = a.r == 0 ? a : b; const OffsetShape& c = a.r == 0 ? b : a;
        const double len = std::max(std::hypot(l.dx, l.dy), 1e-12), ux = l.dx / len, uy = l.dy / len;
        const double fx = c.x - l.x, fy = c.y - l.y, along = fx * ux + fy * uy, off = fx * uy - fy * ux, inside = c.r * c.r - off * off;
        if (inside < 0) return false;
        const double root = std::sqrt(inside);
        consider(l.x + ux * (along - root), l.y + uy * (along - root));
        consider(l.x + ux * (along + root), l.y + uy * (along + root));
    } else {
        const double dx = b.x - a.x, dy = b.y - a.y, d = std::hypot(dx, dy);
        if (d < 1e-12 || d > a.r + b.r || d < std::abs(a.r - b.r)) return false;
        const double along = (d * d + a.r * a.r - b.r * b.r) / (2 * d), h = std::sqrt(std::max(a.r * a.r - along * along, 0.0));
        const double mx = a.x + dx / d * along, my = a.y + dy / d * along;
        consider(mx - dy / d * h, my + dx / d * h);
        consider(mx + dy / d * h, my - dx / d * h);
    }
    return best < 1e300;
}
// Makes or moves the curves of one side. `made` holds them, in chain order; if it matches the chains, they're reused so their ids last.
std::string offsetSide(Sketch& s, const std::vector<OffsetChain>& chains, double distance, double sideSign, std::vector<int>& made) {
    struct Piece { int source; bool forward; OffsetShape shape; double startX, startY, endX, endY, r; };
    int total = 0;
    for (const OffsetChain& c : chains) total += (int)c.steps.size();
    const bool reuse = (int)made.size() == total;
    if (!reuse) { for (int id : made) skDeleteEntity(s, id); made.clear(); }
    int slot = 0;
    for (const OffsetChain& chain : chains) {
        // Which way "outward" is on a closed chain depends on how it runs, so its area says.
        double area = 0;
        std::vector<std::pair<double, double>> outline;
        for (const OffsetStep& st : chain.steps) {
            const SkEntity* e = findEntity(s, st.id);
            const SkPoint* c = findPoint(s, e->p0);
            if (e->type == SkType::Line) {
                const SkPoint* p = findPoint(s, st.forward ? e->p0 : e->p1);
                outline.push_back({p->x, p->y});
            } else if (e->type == SkType::Circle) {
                for (int k = 0; k < 24; ++k) outline.push_back({c->x + e->r * std::cos(k * kPi / 12), c->y + e->r * std::sin(k * kPi / 12)});
            } else {
                const SkPoint* a = findPoint(s, e->p1); const SkPoint* b = findPoint(s, e->p2);
                double t0 = std::atan2(a->y - c->y, a->x - c->x), t1 = std::atan2(b->y - c->y, b->x - c->x);
                if (t1 <= t0) t1 += 2 * kPi;
                for (int k = 0; k < 16; ++k) { const double t = st.forward ? t0 + (t1 - t0) * k / 16 : t1 - (t1 - t0) * k / 16; outline.push_back({c->x + e->r * std::cos(t), c->y + e->r * std::sin(t)}); }
            }
        }
        for (size_t i = 0; i < outline.size(); ++i) { const auto& p = outline[i]; const auto& q = outline[(i + 1) % outline.size()]; area += p.first * q.second - q.first * p.second; }
        const double d = distance * sideSign * (chain.closed && area > 0 ? -1 : 1); // positive goes to the left of the way it runs
        std::vector<Piece> pieces;
        for (const OffsetStep& st : chain.steps) {
            const SkEntity* e = findEntity(s, st.id);
            Piece pc{st.id, st.forward, {}, 0, 0, 0, 0, 0};
            const SkPoint* c = findPoint(s, e->p0);
            if (e->type == SkType::Line) {
                const SkPoint* a = findPoint(s, st.forward ? e->p0 : e->p1); const SkPoint* b = findPoint(s, st.forward ? e->p1 : e->p0);
                const double dx = b->x - a->x, dy = b->y - a->y, len = std::hypot(dx, dy);
                if (len < 1e-9) return "A line in it has no length.";
                const double nx = -dy / len * d, ny = dx / len * d;
                pc.startX = a->x + nx; pc.startY = a->y + ny; pc.endX = b->x + nx; pc.endY = b->y + ny;
                pc.shape = {pc.startX, pc.startY, dx, dy, 0};
            } else if (e->type == SkType::Arc || e->type == SkType::Circle) {
                pc.r = e->r + (st.forward ? -d : d); // going counter-clockwise, left is toward the center
                if (pc.r < 1e-9) return "It's too far for a curve's radius.";
                if (e->type == SkType::Arc) {
                    const SkPoint* a = findPoint(s, st.forward ? e->p1 : e->p2); const SkPoint* b = findPoint(s, st.forward ? e->p2 : e->p1);
                    const double scale = pc.r / e->r;
                    pc.startX = c->x + (a->x - c->x) * scale; pc.startY = c->y + (a->y - c->y) * scale;
                    pc.endX = c->x + (b->x - c->x) * scale; pc.endY = c->y + (b->y - c->y) * scale;
                }
                pc.shape = {c->x, c->y, 0, 0, pc.r};
            } else return "Only lines, arcs and circles can be offset for now.";
            pieces.push_back(pc);
        }
        const int n = (int)pieces.size();
        if (chain.steps.size() == 1 && findEntity(s, chain.steps[0].id)->type == SkType::Circle) {
            const SkEntity src = *findEntity(s, chain.steps[0].id);
            int id;
            if (reuse) { id = made[slot]; for (SkEntity& k : s.entities) if (k.id == id) k.r = pieces[0].r; }
            else { id = skAddCircle(s, src.p0, pieces[0].r); made.push_back(id); }
            ++slot;
            skAddConstraint(s, ConType::OffsetCurve, id, src.id, pieces[0].r - src.r);
            continue;
        }
        // Each corner: pieces[i]'s end and the next one's start land on one point, where the two offset curves cross.
        struct Corner { double x, y; int sourcePoint, sourceCurve; bool loose; };
        std::vector<Corner> corners;
        const int cornerCount = chain.closed ? n : n + 1;
        auto sourceEnd = [&](int piece, bool atEnd) { // the source's own point at that end of the piece
            const SkEntity* e = findEntity(s, pieces[piece].source);
            const bool first = pieces[piece].forward != atEnd; // its start in the curve's own order
            return e->type == SkType::Arc ? (first ? e->p1 : e->p2) : (first ? e->p0 : e->p1);
        };
        for (int i = 0; i < cornerCount; ++i) {
            const int before = chain.closed ? i : i - 1, after = chain.closed ? (i + 1) % n : i;
            if (!chain.closed && (i == 0 || i == n)) { // a free end stays straight out from the source's end
                const Piece& pc = i == 0 ? pieces[0] : pieces[n - 1];
                corners.push_back({i == 0 ? pc.startX : pc.endX, i == 0 ? pc.startY : pc.endY, sourceEnd(i == 0 ? 0 : n - 1, i != 0), pc.source, true});
                continue;
            }
            const Piece& a = pieces[before]; const Piece& b = pieces[after];
            Corner corner{a.endX, a.endY, sourceEnd(before, true), a.source, false};
            if (std::hypot(a.endX - b.startX, a.endY - b.startY) < 1e-7) corner.loose = true; // tangent there, so the crossing itself can't place it
            else if (!offsetMeet(a.shape, b.shape, 0.5 * (a.endX + b.startX), 0.5 * (a.endY + b.startY), corner.x, corner.y)) return "Its curves don't meet at this distance.";
            corners.push_back(corner);
        }
        // Too far inward and a line turns back on itself, or an arc goes the long way round.
        for (int i = 0; i < n; ++i) {
            const Corner& from = chain.closed ? corners[(i + n - 1) % n] : corners[i];
            const Corner& to = chain.closed ? corners[i] : corners[i + 1];
            const SkEntity* e = findEntity(s, pieces[i].source);
            if (e->type == SkType::Line) {
                if ((to.x - from.x) * pieces[i].shape.dx + (to.y - from.y) * pieces[i].shape.dy <= 1e-9) return "It's too far: a line would turn back on itself.";
            } else {
                const SkPoint* c = findPoint(s, e->p0); const SkPoint* p = findPoint(s, e->p1); const SkPoint* q = findPoint(s, e->p2);
                auto ccw = [](double a, double b) { double t = b - a; while (t <= 0) t += 2 * kPi; return t; };
                const double was = ccw(std::atan2(p->y - c->y, p->x - c->x), std::atan2(q->y - c->y, q->x - c->x));
                const double fromT = std::atan2(from.y - c->y, from.x - c->x), toT = std::atan2(to.y - c->y, to.x - c->x);
                const double now = pieces[i].forward ? ccw(fromT, toT) : ccw(toT, fromT);
                if (std::abs(now - was) > kPi) return "It's too far: an arc would turn back on itself.";
            }
        }
        // Reused curves already hold their points: which point sits at which corner comes from the curve's own ends.
        std::vector<int> ids(cornerCount, 0);
        if (reuse)
            for (int i = 0; i < n; ++i) {
                const SkEntity* k = findEntity(s, made[slot + i]);
                const int start = k->type == SkType::Arc ? k->p1 : k->p0, end = k->type == SkType::Arc ? k->p2 : k->p1;
                ids[chain.closed ? (i + n - 1) % n : i] = pieces[i].forward ? start : end;
                ids[chain.closed ? i : i + 1] = pieces[i].forward ? end : start;
            }
        else for (int i = 0; i < cornerCount; ++i) ids[i] = skAddPoint(s, corners[i].x, corners[i].y);
        if (reuse) for (int i = 0; i < cornerCount; ++i) for (SkPoint& p : s.points) if (p.id == ids[i]) { p.x = corners[i].x; p.y = corners[i].y; }
        for (int i = 0; i < n; ++i) {
            const SkEntity src = *findEntity(s, pieces[i].source);
            const int a = ids[chain.closed ? (i + n - 1) % n : i], b = ids[chain.closed ? i : i + 1];
            const int first = pieces[i].forward ? a : b, last = pieces[i].forward ? b : a;
            int id;
            if (reuse) {
                id = made[slot];
                if (src.type != SkType::Line) for (SkEntity& k : s.entities) if (k.id == id) k.r = pieces[i].r;
            } else {
                id = src.type == SkType::Line ? skAddLine(s, first, last) : skAddArc(s, src.p0, first, last);
                if (src.type != SkType::Line) for (SkEntity& k : s.entities) if (k.id == id) k.r = pieces[i].r;
                made.push_back(id);
            }
            ++slot;
            double value = pieces[i].r - src.r;
            if (src.type == SkType::Line) {
                const SkPoint* p0 = findPoint(s, src.p0); const SkPoint* p1 = findPoint(s, src.p1); const SkPoint* q = findPoint(s, first);
                const double dx = p1->x - p0->x, dy = p1->y - p0->y;
                value = ((q->x - p0->x) * dy - (q->y - p0->y) * dx) / std::max(std::hypot(dx, dy), 1e-9);
            }
            skAddConstraint(s, ConType::OffsetCurve, id, src.id, value);
        }
        for (int i = 0; i < cornerCount; ++i)
            if (corners[i].loose) skAddConstraint(s, ConType::OffsetEnd, ids[i], corners[i].sourcePoint, 0, corners[i].sourceCurve);
    }
    return {};
}
// Control points of the cubic clamped uniform B-spline (a NURBS as skControlCurve draws it) that passes exactly
// through these points, spread evenly along it: the curve's ends are the first and last.
// Where the k-th of n points sits along a fitted curve, 0 to 1: its control point's Greville parameter (the average of
// its knots), where a straight line's curve passes. Spread evenly instead, the points fall between the knots unevenly
// near the ends and the curve swings between them (waves along a thin wall's outline).
double fitAt(int k, int n) {
    const int degree = std::min(3, n - 1), spans = n - degree;
    double sum = 0;
    for (int j = k + 1; j <= k + degree; ++j) sum += j <= degree ? 0 : j >= n ? 1 : double(j - degree) / spans;
    return sum / degree;
}
bool fitThrough(const std::vector<std::pair<double, double>>& q, std::vector<std::pair<double, double>>& control) {
    const int n = (int)q.size();
    if (n < 2) return false;
    if (n == 2) { control = q; return true; }
    const int degree = std::min(3, n - 1), spans = n - degree;
    std::vector<double> knots(n + degree + 1);
    for (int i = 0; i < (int)knots.size(); ++i) knots[i] = i <= degree ? 0 : i >= n ? 1 : double(i - degree) / spans;
    std::vector<double> a(size_t(n) * n, 0.0); // a[k][i]: control point i's weight at the k-th point
    for (int k = 0; k < n; ++k) { // Cox-de Boor at the k-th point's parameter
        const double t = fitAt(k, n);
        int span = degree;
        while (span < n - 1 && t >= knots[span + 1]) ++span;
        std::vector<double> w(degree + 1, 0.0);
        w[0] = 1;
        for (int r = 1; r <= degree; ++r) {
            double saved = 0;
            for (int j = 0; j < r; ++j) {
                const double right = knots[span + 1 + j] - t, left = t - knots[span + 1 - r + j];
                const double tmp = w[j] / (right + left);
                w[j] = saved + right * tmp;
                saved = left * tmp;
            }
            w[r] = saved;
        }
        for (int j = 0; j <= degree; ++j) a[size_t(k) * n + span - degree + j] = w[j];
    }
    std::vector<double> bx(n), by(n);
    for (int k = 0; k < n; ++k) { bx[k] = q[k].first; by[k] = q[k].second; }
    for (int c = 0; c < n; ++c) { // Gaussian elimination with partial pivoting
        int p = c;
        for (int r = c + 1; r < n; ++r) if (std::abs(a[size_t(r) * n + c]) > std::abs(a[size_t(p) * n + c])) p = r;
        if (std::abs(a[size_t(p) * n + c]) < 1e-12) return false;
        if (p != c) { for (int k = 0; k < n; ++k) std::swap(a[size_t(c) * n + k], a[size_t(p) * n + k]); std::swap(bx[c], bx[p]); std::swap(by[c], by[p]); }
        for (int r = c + 1; r < n; ++r) {
            const double m = a[size_t(r) * n + c] / a[size_t(c) * n + c];
            if (m == 0) continue;
            for (int k = c; k < n; ++k) a[size_t(r) * n + k] -= m * a[size_t(c) * n + k];
            bx[r] -= m * bx[c]; by[r] -= m * by[c];
        }
    }
    control.assign(n, {0.0, 0.0});
    for (int r = n - 1; r >= 0; --r) {
        double x = bx[r], y = by[r];
        for (int k = r + 1; k < n; ++k) { x -= a[size_t(r) * n + k] * control[k].first; y -= a[size_t(r) * n + k] * control[k].second; }
        control[r] = {x / a[size_t(r) * n + r], y / a[size_t(r) * n + r]};
    }
    return true;
}
// One side of a thin wall along chains of any curves. Lines and arcs offset exactly; other curves (splines, equation
// curves, ellipses) as a smooth curve fitted through their points pushed out along their normal. Where two offsets
// meet smoothly they share a point, two lines meet where they cross, and any other corner gets a short joining line.
// made: the offset curves, each with its source; joins: joining lines, with the curve before them; ends: at the
// chains' open ends, the source's point -> its offset point. Empty, or why it can't be made.
// exts: outside a corner, straight lines carrying a curve's offset on to where it meets the next: (line, source, which
// end of the source: 0 its start, 1 its end).
// rounds: outside a corner, the arc going round it, with the curve before it.
struct ThinSide { std::vector<std::pair<int, int>> made, joins, rounds; std::map<int, int> ends; std::vector<std::tuple<int, int, int>> exts; };
// Where two offsets meet if each carries straight on, from a's end along da and back from b's start along -db.
// False if they don't meet ahead of both, or only further than `limit` from either.
bool mitrePoint(std::pair<double, double> ae, std::pair<double, double> da, std::pair<double, double> bs, std::pair<double, double> db, double limit, std::pair<double, double>& m) {
    const double den = da.first * db.second - da.second * db.first;
    if (std::abs(den) < 1e-12) return false;
    const double wx = bs.first - ae.first, wy = bs.second - ae.second;
    const double t = (wx * db.second - wy * db.first) / den, u = (da.first * wy - da.second * wx) / den;
    if (t < -1e-9 || u < -1e-9 || t > limit || u > limit) return false;
    m = {ae.first + da.first * t, ae.second + da.second * t};
    return true;
}
// The source's points along each step of a chain, in chain order, and the offset that puts a wall on the asked side
// (positive: to the left of the way it runs; a closed chain's side counts from its outside). Empty, or why not.
std::string sampleChain(const Sketch& s, const OffsetChain& chain, double signedDistance, std::vector<std::vector<std::pair<double, double>>>& along, double& d) {
    for (const OffsetStep& st : chain.steps) {
        const SkEntity* e = findEntity(s, st.id);
        std::vector<std::pair<double, double>> pts;
        if (e->type == SkType::Line) { const SkPoint* a = findPoint(s, e->p0); const SkPoint* b = findPoint(s, e->p1); pts = {{a->x, a->y}, {b->x, b->y}}; }
        else if (e->type == SkType::Arc || e->type == SkType::Circle) {
            const SkPoint* c = findPoint(s, e->p0);
            double t0 = 0, t1 = 2 * kPi;
            if (e->type == SkType::Arc) {
                const SkPoint* a = findPoint(s, e->p1); const SkPoint* b = findPoint(s, e->p2);
                t0 = std::atan2(a->y - c->y, a->x - c->x); t1 = std::atan2(b->y - c->y, b->x - c->x);
                if (t1 <= t0) t1 += 2 * kPi;
            }
            for (int k = 0; k <= 48; ++k) { const double t = t0 + (t1 - t0) * k / 48; pts.push_back({c->x + e->r * std::cos(t), c->y + e->r * std::sin(t)}); }
        } else if (e->type == SkType::Ellipse) { // finely: the fit reads between these points along their chords
            const SkPoint* c = findPoint(s, e->p0); const SkPoint* end = findPoint(s, e->p1);
            const double ax = end->x - c->x, ay = end->y - c->y, len = std::max(std::hypot(ax, ay), 1e-12), sx = -ay / len * e->r, sy = ax / len * e->r;
            for (int k = 0; k <= 512; ++k) { const double t = 2 * kPi * k / 512; pts.push_back({c->x + ax * std::cos(t) + sx * std::sin(t), c->y + ay * std::cos(t) + sy * std::sin(t)}); }
        } else if (e->type == SkType::Bezier || e->type == SkType::Nurbs) {
            std::vector<std::pair<double, double>> control;
            for (int id : skControlIds(*e)) { const SkPoint* p = findPoint(s, id); control.push_back({p->x, p->y}); }
            skControlCurve(e->type, control, control.size() == 2 ? 1 : 512, pts);
        } else skCurvePolyline(s, *e, pts);
        if (pts.size() < 2) return "A curve in it has no length.";
        if (!st.forward) std::reverse(pts.begin(), pts.end());
        along.push_back(pts);
    }
    double area = 0;
    for (const auto& pts : along) for (size_t i = 0; i + 1 < pts.size(); ++i) area += pts[i].first * pts[i + 1].second - pts[i + 1].first * pts[i].second;
    d = signedDistance * (chain.closed && area > 0 ? -1 : 1);
    return {};
}
// The way a sampled curve runs at its start or end, not normalized. A chord's direction is half a step off the curve's
// (a fake corner, and a bump, where two curves meet smoothly): the one-sided estimate through three points is right to
// the step's cube.
std::pair<double, double> endWay(const std::vector<std::pair<double, double>>& p, bool atEnd) {
    const size_t m = p.size();
    if (m < 3) return {p[m - 1].first - p[0].first, p[m - 1].second - p[0].second};
    const auto& e = atEnd ? p[m - 1] : p[0]; const auto& f = atEnd ? p[m - 2] : p[1]; const auto& g = atEnd ? p[m - 3] : p[2];
    const double s = atEnd ? 1 : -1;
    return {s * (3 * e.first - 4 * f.first + g.first), s * (3 * e.second - 4 * f.second + g.second)};
}
// Each point pushed out along its own normal, d to the left.
std::vector<std::pair<double, double>> pushOut(const std::vector<std::pair<double, double>>& p, double d, bool closedAlone) {
    std::vector<std::pair<double, double>> out;
    for (size_t k = 0; k < p.size(); ++k) {
        const size_t a = k ? k - 1 : (closedAlone ? p.size() - 2 : 0), b = k + 1 < p.size() ? k + 1 : (closedAlone ? 1 : k);
        double tx = p[b].first - p[a].first, ty = p[b].second - p[a].second;
        if (!closedAlone && p.size() >= 3 && (k == 0 || k + 1 == p.size())) std::tie(tx, ty) = endWay(p, k != 0);
        const double l = std::max(std::hypot(tx, ty), 1e-12);
        out.push_back({p[k].first - ty / l * d, p[k].second + tx / l * d});
    }
    return out;
}
// Points along a polyline for fitThrough, its ends kept exactly: each at its fitAt share of the length, so the curve
// runs along at an even pace (points spaced otherwise make it swing between them).
std::vector<std::pair<double, double>> evenlyAlong(const std::vector<std::pair<double, double>>& p, int most) {
    std::vector<double> run{0};
    for (size_t k = 0; k + 1 < p.size(); ++k) run.push_back(run.back() + std::hypot(p[k + 1].first - p[k].first, p[k + 1].second - p[k].second));
    const int count = (int)std::min<size_t>(most, std::max<size_t>(2, p.size()));
    std::vector<std::pair<double, double>> q;
    size_t seg = 0;
    for (int k = 0; k < count; ++k) {
        const double at = run.back() * fitAt(k, count);
        while (seg + 1 < run.size() - 1 && run[seg + 1] < at) ++seg;
        const double span = std::max(run[seg + 1] - run[seg], 1e-15), t = std::clamp((at - run[seg]) / span, 0.0, 1.0);
        q.push_back({p[seg].first + (p[seg + 1].first - p[seg].first) * t, p[seg].second + (p[seg + 1].second - p[seg].second) * t});
    }
    q.front() = p.front(); q.back() = p.back();
    return q;
}
// corner: outside a sharp corner, 0 the offsets carry on until they meet, 1 a straight join, 2 an arc round it.
std::string offsetAnySide(Sketch& s, const std::vector<OffsetChain>& chains, double distance, double sideSign, int corner, ThinSide& out) {
    struct Piece {
        int source; bool forward;
        std::vector<std::pair<double, double>> pts; // the offset, in chain order
        std::pair<double, double> dirStart, dirEnd;  // the source's direction at each end, in chain order
        bool line = false, arc = false; double r = 0; int center = 0;
        int startPoint = 0, endPoint = 0;            // the source's own points at each end, in chain order
    };
    for (const OffsetChain& chain : chains) {
        std::vector<std::vector<std::pair<double, double>>> along;
        double d = 0;
        if (std::string why = sampleChain(s, chain, distance * sideSign, along, d); !why.empty()) return why;
        std::vector<Piece> pieces;
        for (size_t i = 0; i < chain.steps.size(); ++i) {
            const OffsetStep& st = chain.steps[i];
            const SkEntity* e = findEntity(s, st.id);
            const auto& p = along[i];
            Piece pc{st.id, st.forward, {}, {}, {}};
            auto unit = [](double x, double y) { const double l = std::max(std::hypot(x, y), 1e-12); return std::pair<double, double>{x / l, y / l}; };
            const std::pair<double, double> ws = endWay(p, false), we = endWay(p, true);
            pc.dirStart = unit(ws.first, ws.second);
            pc.dirEnd = unit(we.first, we.second);
            const bool closedAlone = e->type == SkType::Circle || e->type == SkType::Ellipse;
            pc.pts = pushOut(p, d, closedAlone);
            pc.line = e->type == SkType::Line;
            pc.arc = e->type == SkType::Arc || e->type == SkType::Circle;
            if (pc.arc) { pc.center = e->p0; pc.r = e->r + (st.forward ? -d : d); if (pc.r < 1e-9) return "It's too thick for a curve's radius."; }
            if (!closedAlone) {
                const int a = e->type == SkType::Arc ? e->p1 : e->p0, b = e->type == SkType::Arc ? e->p2 : e->p1;
                pc.startPoint = st.forward ? a : b; pc.endPoint = st.forward ? b : a;
            }
            pieces.push_back(pc);
        }
        // Corners: shared where the offsets meet, at the crossing of two lines, else joined by a short line.
        const int n = (int)pieces.size();
        std::vector<int> startId(n), endId(n);
        for (int i = 0; i < n; ++i) { startId[i] = skAddPoint(s, pieces[i].pts.front().first, pieces[i].pts.front().second); endId[i] = skAddPoint(s, pieces[i].pts.back().first, pieces[i].pts.back().second); }
        std::vector<std::pair<int, int>> joinsHere; // (from, to) and the curve before
        const int cornerCount = chain.closed ? n : n - 1;
        for (int i = 0; i < cornerCount; ++i) {
            Piece& a = pieces[i]; Piece& b = pieces[(i + 1) % n];
            const auto ae = a.pts.back(), bs = b.pts.front();
            const double gap = std::hypot(ae.first - bs.first, ae.second - bs.second);
            const double turn = a.dirEnd.first * b.dirStart.second - a.dirEnd.second * b.dirStart.first;
            if (gap < 1e-9 || std::abs(turn) < 1e-3) { // smooth (under 0.06°, as hand-made joins are): one point
                for (SkPoint& q : s.points) if (q.id == startId[(i + 1) % n]) { q.x = ae.first; q.y = ae.second; }
                startId[(i + 1) % n] = endId[i];
                b.pts.front() = ae;
                continue;
            }
            if (a.line && b.line && (turn * d > 0 || corner == 0)) { // two lines: where they cross
                double x, y;
                if (offsetMeet({ae.first, ae.second, a.dirEnd.first, a.dirEnd.second, 0}, {bs.first, bs.second, b.dirStart.first, b.dirStart.second, 0}, ae.first, ae.second, x, y)) {
                    for (SkPoint& q : s.points) if (q.id == endId[i]) { q.x = x; q.y = y; }
                    a.pts.back() = {x, y}; b.pts.front() = {x, y};
                    startId[(i + 1) % n] = endId[i];
                    continue;
                }
            }
            if (turn * d > 0) { // turning toward the offset side: the inside of the corner
                // Inside a corner the two offsets overlap: both stop where they cross, nearest the corner.
                double best = 1e300, bx = 0, by = 0; size_t ka = 0, kb = 0;
                std::vector<double> runA(a.pts.size(), 0.0), runB(b.pts.size(), 0.0); // distance from the corner
                for (size_t k = a.pts.size() - 1; k-- > 0;) runA[k] = runA[k + 1] + std::hypot(a.pts[k + 1].first - a.pts[k].first, a.pts[k + 1].second - a.pts[k].second);
                for (size_t k = 1; k < b.pts.size(); ++k) runB[k] = runB[k - 1] + std::hypot(b.pts[k].first - b.pts[k - 1].first, b.pts[k].second - b.pts[k - 1].second);
                for (size_t p = 0; p + 1 < a.pts.size(); ++p) {
                    const auto& p0 = a.pts[p]; const auto& p1 = a.pts[p + 1];
                    const double ux = p1.first - p0.first, uy = p1.second - p0.second;
                    for (size_t q = 0; q + 1 < b.pts.size(); ++q) {
                        if (runA[p + 1] + runB[q] >= best) break;
                        const auto& q0 = b.pts[q]; const auto& q1 = b.pts[q + 1];
                        const double vx = q1.first - q0.first, vy = q1.second - q0.second, den = ux * vy - uy * vx;
                        if (std::abs(den) < 1e-18) continue;
                        const double wx = q0.first - p0.first, wy = q0.second - p0.second;
                        const double t = (wx * vy - wy * vx) / den, u = (wx * uy - wy * ux) / den;
                        if (t < 0 || t > 1 || u < 0 || u > 1) continue;
                        const double x = p0.first + ux * t, y = p0.second + uy * t;
                        const double cost = runA[p + 1] + std::hypot(p1.first - x, p1.second - y) + runB[q] + std::hypot(x - q0.first, y - q0.second);
                        if (cost < best) { best = cost; bx = x; by = y; ka = p; kb = q; }
                    }
                }
                if (best < 1e299) {
                    for (const Piece* pc : {&a, &b}) // an exact arc keeps its point on its circle
                        if (pc->arc) {
                            const SkPoint* c = findPoint(s, pc->center);
                            const double l = std::max(std::hypot(bx - c->x, by - c->y), 1e-12);
                            bx = c->x + (bx - c->x) / l * pc->r; by = c->y + (by - c->y) / l * pc->r;
                        }
                    a.pts.resize(ka + 1); a.pts.push_back({bx, by});
                    b.pts.erase(b.pts.begin(), b.pts.begin() + kb + 1); b.pts.insert(b.pts.begin(), {bx, by});
                    if (a.pts.size() < 2 || b.pts.size() < 2) return "It's too thick for a corner.";
                    for (SkPoint& q : s.points) if (q.id == endId[i]) { q.x = bx; q.y = by; }
                    startId[(i + 1) % n] = endId[i];
                    continue;
                }
            }
            if (turn * d < 0 && corner == 2 && a.endPoint) { // outside the corner, rounded: an arc around the source's corner
                const SkPoint* c = findPoint(s, a.endPoint);
                const int j = (i + 1) % n, center = skAddPoint(s, c->x, c->y);
                const bool ccw = (ae.first - c->x) * (bs.second - c->y) - (ae.second - c->y) * (bs.first - c->x) > 0;
                const int arc = ccw ? skAddArc(s, center, endId[i], startId[j]) : skAddArc(s, center, startId[j], endId[i]);
                for (SkEntity& k : s.entities) if (k.id == arc) k.r = std::abs(d);
                out.rounds.push_back({arc, a.source});
                continue;
            }
            std::pair<double, double> m;
            if (turn * d < 0 && corner == 0 && mitrePoint(ae, a.dirEnd, bs, b.dirStart, 8 * std::abs(d), m)) { // outside: each carries on until they meet
                const int j = (i + 1) % n;
                int at;
                if (a.line) { for (SkPoint& q : s.points) if (q.id == endId[i]) { q.x = m.first; q.y = m.second; } a.pts.back() = m; at = endId[i]; }
                else { at = skAddPoint(s, m.first, m.second); out.exts.push_back({skAddLine(s, endId[i], at), a.source, a.forward ? 1 : 0}); }
                if (b.line) { b.pts.front() = m; startId[j] = at; }
                else out.exts.push_back({skAddLine(s, at, startId[j]), b.source, b.forward ? 0 : 1});
                continue;
            }
            joinsHere.push_back({endId[i], startId[(i + 1) % n]});
            out.joins.push_back({-1, a.source}); // the line is made below, once every point is placed
        }
        size_t joinAt = out.joins.size() - joinsHere.size();
        for (const auto& [from, to] : joinsHere) out.joins[joinAt++].first = skAddLine(s, from, to);
        for (int i = 0; i < n; ++i) {
            Piece& pc = pieces[i];
            int id = 0;
            if (pc.line) id = skAddLine(s, startId[i], endId[i]);
            else if (pc.arc && findEntity(s, pc.source)->type == SkType::Arc) {
                // Counter-clockwise from its start, as arcs are kept: a reversed piece runs the other way.
                id = pc.forward ? skAddArc(s, pc.center, startId[i], endId[i]) : skAddArc(s, pc.center, endId[i], startId[i]);
                for (SkEntity& k : s.entities) if (k.id == id) k.r = pc.r;
            } else if (pc.arc) id = skAddCircle(s, pc.center, pc.r); // a circle alone: its own closed loop
            else {
                // A fitted curve through about 24 of its points, or two halves for a curve that closes on itself.
                const bool closedAlone = findEntity(s, pc.source)->type == SkType::Ellipse || (n == 1 && chain.closed);
                auto fitted = [&](size_t from, size_t to, int a, int b) {
                    const std::vector<std::pair<double, double>> q = evenlyAlong({pc.pts.begin() + from, pc.pts.begin() + to + 1}, 32);
                    std::vector<std::pair<double, double>> control;
                    if (!fitThrough(q, control)) return 0;
                    std::vector<int> ids{a};
                    for (size_t k = 1; k + 1 < control.size(); ++k) ids.push_back(skAddPoint(s, control[k].first, control[k].second));
                    ids.push_back(b);
                    return ids.size() < 3 ? skAddLine(s, a, b) : skAddControlCurve(s, SkType::Nurbs, ids);
                };
                if (closedAlone) {
                    const size_t half = pc.pts.size() / 2;
                    const int mid = skAddPoint(s, pc.pts[half].first, pc.pts[half].second);
                    id = fitted(0, half, startId[i], mid);
                    const int other = fitted(half, pc.pts.size() - 1, mid, startId[i]);
                    if (!id || !other) return "A curve in it can't be followed at this thickness.";
                    out.made.push_back({other, pc.source});
                } else id = fitted(0, pc.pts.size() - 1, startId[i], endId[i]);
                if (!id) return "A curve in it can't be followed at this thickness.";
            }
            out.made.push_back({id, pc.source});
        }
        if (!chain.closed) { out.ends[pieces.front().startPoint] = startId.front(); out.ends[pieces.back().endPoint] = endId.back(); }
    }
    return {};
}
// A thin wall whose outline crosses itself (too thick for a bend, or folding into a corner): built as strips along
// each curve that don't cross themselves, and a wedge at each corner, merged into one solid. Faces take the names the
// one-piece wall would give them; several strips along one curve share its name, numbered.
std::string thinByStrips(const Feature& f, const Sketch& s, const std::vector<OffsetChain>& chains, double distance, double sideSign,
                         bool both, double scale, TopoDS_Shape& solid, std::vector<FaceRec>& faces, const Sketch* path, const double* outsideAxis, double second) { // second: the distance the other way, with both
    using Pt = std::pair<double, double>;
    using Run = std::pair<std::vector<Pt>, std::string>; // a side of a region, and its face's name
    std::vector<TopoDS_Shape> shapes;
    std::vector<std::vector<FaceRec>> names;
    Feature plain = f;
    plain.thin = false;
    plain.regions.clear();
    auto simple =[](const std::vector<Pt>& poly) { // a closed outline that doesn't touch itself
        const size_t m = poly.size();
        for (size_t i = 0; i < m; ++i) {
            const Pt& p0 = poly[i]; const Pt& p1 = poly[(i + 1) % m];
            const double ux = p1.first - p0.first, uy = p1.second - p0.second;
            for (size_t j = i + 2; j < m; ++j) {
                if (i == 0 && j == m - 1) continue; // neighbours across the closing side
                const Pt& q0 = poly[j]; const Pt& q1 = poly[(j + 1) % m];
                const double vx = q1.first - q0.first, vy = q1.second - q0.second, den = ux * vy - uy * vx;
                if (std::abs(den) < 1e-18) continue;
                const double wx = q0.first - p0.first, wy = q0.second - p0.second;
                const double t = (wx * vy - wy * vx) / den, u = (wx * uy - wy * ux) / den;
                if (t >= 0 && t <= 1 && u >= 0 && u <= 1) return false;
            }
        }
        return true;
    };
    // One closed region from runs end to end; each run's last point is the next one's first.
    auto region = [&](std::vector<Run> runs) {
        runs.erase(std::remove_if(runs.begin(), runs.end(), [](const Run& r) { return r.first.size() < 2 || (r.first.size() == 2 && std::hypot(r.first[1].first - r.first[0].first, r.first[1].second - r.first[0].second) < 1e-9); }), runs.end());
        if (runs.size() < 2) return false;
        Sketch k = s;
        k.points.clear(); k.entities.clear(); k.constraints.clear(); k.refs.clear(); k.polygons.clear(); k.offsets.clear();
        std::vector<int> corner;
        for (const Run& r : runs) corner.push_back(skAddPoint(k, r.first.front().first, r.first.front().second));
        std::map<int, std::string> rename;
        for (size_t i = 0; i < runs.size(); ++i) {
            const int a = corner[i], b = corner[(i + 1) % runs.size()];
            int id = 0;
            std::vector<Pt> control;
            if (runs[i].first.size() > 2 && fitThrough(evenlyAlong(runs[i].first, 32), control) && control.size() > 2) {
                std::vector<int> ids{a};
                for (size_t c = 1; c + 1 < control.size(); ++c) ids.push_back(skAddPoint(k, control[c].first, control[c].second));
                ids.push_back(b);
                id = skAddControlCurve(k, SkType::Nurbs, ids);
            } else id = skAddLine(k, a, b);
            rename[id] = runs[i].second;
        }
        TopoDS_Shape prism;
        std::vector<FaceRec> named;
        if (!sketchSolid(plain, k, scale, prism, named, path, outsideAxis, nullptr, nullptr, false).empty() || prism.IsNull() || !BRepCheck_Analyzer(prism).IsValid()) return false;
        for (FaceRec& r : named)
            for (const auto& [id, name] : rename) {
                const std::string from = f.id + "/side/e" + std::to_string(id);
                if (r.root.compare(0, from.size(), from) == 0 && (r.root.size() == from.size() || r.root[from.size()] == '/')) {
                    r.root = f.id + "/" + name + r.root.substr(from.size());
                    r.id = r.root;
                    break;
                }
            }
        shapes.push_back(prism);
        names.push_back(named);
        return true;
    };
    auto slice = [](const std::vector<Pt>& p, size_t from, size_t to) { return std::vector<Pt>(p.begin() + from, p.begin() + to + 1); };
    auto reversed = [](std::vector<Pt> p) { std::reverse(p.begin(), p.end()); return p; };
    for (const OffsetChain& chain : chains) {
        std::vector<std::vector<Pt>> along;
        std::vector<std::pair<Pt, double>> centerDisk; // the disks at folded centers so far, and their sizes
        double d = 0;
        if (std::string why = sampleChain(s, chain, distance * sideSign, along, d); !why.empty()) return why;
        const int n = (int)chain.steps.size();
        std::vector<std::vector<Pt>> A(n), B(n);
        for (int i = 0; i < n; ++i) {
            const SkEntity* e = findEntity(s, chain.steps[i].id);
            const bool closedAlone = e->type == SkType::Circle || e->type == SkType::Ellipse;
            A[i] = pushOut(along[i], d, closedAlone);
            B[i] = both ? pushOut(along[i], -d * second / distance, closedAlone) : along[i];
        }
        // Where curves meet smoothly their strips share the line across exactly: faces a hair apart don't merge.
        std::vector<char> smooth(n, 0); // smooth[i]: curve i meets the next one without a corner
        for (int i = 0; i < (chain.closed ? n : n - 1); ++i) {
            const int j = (i + 1) % n;
            const std::pair<double, double> wa = endWay(along[i], true), wb = endWay(along[j], false);
            const double la = std::max(std::hypot(wa.first, wa.second), 1e-12), lb = std::max(std::hypot(wb.first, wb.second), 1e-12);
            if (std::abs(wa.first * wb.second - wa.second * wb.first) / (la * lb) >= 1e-3 || wa.first * wb.first + wa.second * wb.second <= 0) continue;
            smooth[i] = 1; // as offsetAnySide judges it
            A[j].front() = A[i].back();
            B[j].front() = B[i].back();
        }
        for (int i = 0; i < n; ++i) {
            const OffsetStep& st = chain.steps[i];
            const std::string src = "side/e" + std::to_string(st.id);
            const std::string nameA = src + "/thin", nameB = both ? src + "/thin2" : src, inner = src + "/inner";
            const size_t last = along[i].size() - 1;
            auto across = [&](size_t at) { // an open end of the chain is a cap; anything else is inside the wall
                if (!chain.closed && i == 0 && at == 0) return src + (st.forward ? "/cap0" : "/cap1");
                if (!chain.closed && i == n - 1 && at == last) return src + (st.forward ? "/cap1" : "/cap0");
                return inner;
            };
            std::function<void(size_t, size_t)> strip = [&](size_t from, size_t to) {
                std::vector<Pt> outline = slice(A[i], from, to);
                const std::vector<Pt> back = reversed(slice(B[i], from, to));
                outline.insert(outline.end(), back.begin(), back.end());
                if (simple(outline) && region({{slice(A[i], from, to), nameA}, {{A[i][to], B[i][to]}, across(to)}, {back, nameB}, {{B[i][from], A[i][from]}, across(from)}})) return;
                // Folded where the wall goes past the curve's center (thicker than a bend's radius): the lines across it
                // cross at a point, and the strip is the two fans either side of it, a whole arc at once.
                const Pt a0 = A[i][from], b0 = B[i][from], a1 = A[i][to], b1 = B[i][to];
                const double ux = b0.first - a0.first, uy = b0.second - a0.second, vx = b1.first - a1.first, vy = b1.second - a1.second;
                const double den = ux * vy - uy * vx;
                if (std::abs(den) > 1e-18) {
                    const double wx = a1.first - a0.first, wy = a1.second - a0.second;
                    const double t = (wx * vy - wy * vx) / den, u = (wx * uy - wy * ux) / den;
                    if (t > 1e-9 && t < 1 - 1e-9 && u > 1e-9 && u < 1 - 1e-9) {
                        const Pt x{a0.first + t * ux, a0.second + t * uy};
                        // The side that went past the center is the near one; the far side fans out to it from the center.
                        double nearA = 1e300, nearB = 1e300, bend = 1e300;
                        for (size_t k = from; k <= to; ++k) {
                            nearA = std::min(nearA, std::hypot(A[i][k].first - x.first, A[i][k].second - x.second));
                            nearB = std::min(nearB, std::hypot(B[i][k].first - x.first, B[i][k].second - x.second));
                            bend = std::min(bend, std::hypot(along[i][k].first - x.first, along[i][k].second - x.second));
                        }
                        const bool farA = nearA > nearB;
                        const std::vector<Pt> farSide = slice(farA ? A[i] : B[i], from, to);
                        std::vector<Pt> fan = farSide;
                        fan.push_back(x);
                        // The near side's part is a slice of a disk around the center: every point of the disk is
                        // closer to the whole curve than the thickness, so it's wall. It stays on the curve's inner
                        // side unless both sides are wall. It also overlaps the fan's tip, which on its own would
                        // touch other pieces along one line only, and the kernel can't merge that.
                        const double disk = std::min(farA ? nearB : nearA, both ? 1e300 : bend);
                        if (simple(fan) && disk > 1e-9 &&
                            region(farA ? std::vector<Run>{{farSide, nameA}, {{a1, x}, across(to)}, {{x, a0}, across(from)}}
                                        : std::vector<Run>{{{x, b0}, across(from)}, {farSide, nameB}, {{b1, x}, across(to)}})) {
                            bool have = false; // arcs that share a center share the disk
                            for (const auto& [at, size] : centerDisk) have |= std::hypot(at.first - x.first, at.second - x.second) + disk <= size * (1 + 1e-6) + 1e-12;
                            if (!have) {
                                centerDisk.push_back({x, disk});
                                std::vector<Pt> circle;
                                for (int k = 0; k <= 32; ++k) circle.push_back({x.first + disk * std::cos(2 * kPi * k / 32), x.second + disk * std::sin(2 * kPi * k / 32)});
                                std::vector<Pt> half1(circle.begin(), circle.begin() + 17), half2(circle.begin() + 16, circle.end());
                                region({{half1, farA ? nameB : nameA}, {half2, farA ? nameB : nameA}});
                            }
                            return;
                        }
                    }
                }
                if (to - from < 2) return; // a sliver folded back on itself: what's around it covers it
                const size_t mid = (from + to) / 2;
                strip(from, mid);
                strip(mid, to);
            };
            strip(0, last);
        }
        // Wedges where curves meet at an angle, between the corner and its two offsets carried on until they meet (or
        // a straight join when that's too far).
        const int cornerCount = chain.closed ? n : n - 1;
        auto unit = [](const Pt& from, const Pt& to) { const double l = std::max(std::hypot(to.first - from.first, to.second - from.second), 1e-12); return Pt{(to.first - from.first) / l, (to.second - from.second) / l}; };
        for (int i = 0; i < cornerCount; ++i) {
            const int j = (i + 1) % n;
            const OffsetStep& sa = chain.steps[i]; const OffsetStep& sb = chain.steps[j];
            const std::string src = "side/e" + std::to_string(sa.id), srcB = "side/e" + std::to_string(sb.id);
            const Pt c = along[i].back();
            if (smooth[i]) continue; // the strips either side end on the same line across, nothing to fill
            const Pt da = unit({0, 0}, endWay(along[i], true)), db = unit({0, 0}, endWay(along[j], false)); // as pushOut reads them
            auto wedge = [&](const Pt& p, const Pt& q, const std::string& wall, const std::string& join) {
                const double area = (p.first - c.first) * (q.second - c.second) - (p.second - c.second) * (q.first - c.first);
                if (std::hypot(q.first - p.first, q.second - p.second) < 1e-9 || std::abs(area) < 1e-12) return;
                Pt m;
                const bool outside = (da.first * db.second - da.second * db.first) * (wall == "thin" ? d : -d) < 0;
                if (outside && f.thinCorner == 2) { // round the corner: its arc as points, fitted as any run
                    const double a0 = std::atan2(p.second - c.second, p.first - c.first);
                    double sweep = std::atan2(q.second - c.second, q.first - c.first) - a0;
                    while (sweep > kPi) sweep -= 2 * kPi;
                    while (sweep < -kPi) sweep += 2 * kPi;
                    const double r = std::hypot(p.first - c.first, p.second - c.second);
                    std::vector<Pt> arc;
                    for (int k = 0; k <= 32; ++k) arc.push_back({c.first + r * std::cos(a0 + sweep * k / 32), c.second + r * std::sin(a0 + sweep * k / 32)});
                    arc.back() = q;
                    region({{{c, p}, src + "/inner"}, {arc, src + "/" + (wall == "thin" ? "round" : "round2")}, {{q, c}, src + "/inner"}});
                } else if (outside && f.thinCorner == 0 && mitrePoint(p, da, q, db, 8 * distance, m))
                    region({{{c, p}, src + "/inner"}, {{p, m}, src + "/" + wall + "/ext" + (sa.forward ? "1" : "0")},
                            {{m, q}, srcB + "/" + wall + "/ext" + (sb.forward ? "0" : "1")}, {{q, c}, src + "/inner"}});
                else region({{{c, p}, src + "/inner"}, {{p, q}, src + "/" + join}, {{q, c}, src + "/inner"}});
            };
            wedge(A[i].back(), A[j].front(), "thin", "join");
            if (both) wedge(B[i].back(), B[j].front(), "thin2", "join2");
        }
    }
    if (!fuseNamed(shapes, names, f.id, solid, faces)) return f.id + ": the thin wall crosses itself and its pieces couldn't be merged.";
    return {};
}
} // namespace
// An offset's dimension measures its first curve from that curve's source: a line by Distance to line from the curve's
// start, an arc or circle by Distance between nearest rims (they share a center, so that's the gap). Sets c's type and
// what it measures, keeping its id, value, expression and look.
bool offsetDimShape(const Sketch& s, const SkOffset& off, SkConstraint& c) {
    if (off.curves.empty()) return false;
    const SkEntity* e = findEntity(s, off.curves[0]);
    const SkEntity* src = nullptr;
    for (const SkConstraint& k : s.constraints) if (k.type == ConType::OffsetCurve && k.a == off.curves[0]) src = findEntity(s, k.b);
    if (!e || !src) return false;
    const ConType type = src->type == SkType::Line ? ConType::PointLineDistance : ConType::Distance;
    if (c.type != type) { c.diameter = false; c.radius = false; }
    c.type = type;
    c.a = type == ConType::PointLineDistance ? e->p0 : e->id;
    c.b = src->id;
    c.arcCond = type == ConType::Distance ? 1 : 0;
    return true;
}
// The distance a dimension of an offset gives (a Distance to line shown as a diameter is twice it), and back.
double offsetDimDistance(const SkConstraint& c) { return c.type == ConType::PointLineDistance && c.diameter ? c.value / 2 : c.value; }
void setOffsetDimDistance(SkConstraint& c, double d) { c.value = c.type == ConType::PointLineDistance && c.diameter ? 2 * d : d; }
namespace {
// Rebuilds an offset from its source curves. Fails without changing anything.
bool applyOffset(Sketch& s, SkOffset& off) {
    Sketch trial = s; // this one must not be listed in trial.offsets, or deleting its curves would release it
    int listedAt = -1;
    for (size_t i = 0; i < trial.offsets.size(); ++i) if (trial.offsets[i].id == off.id) listedAt = (int)i;
    if (listedAt >= 0) trial.offsets.erase(trial.offsets.begin() + listedAt);
    std::set<int> own(off.curves.begin(), off.curves.end());
    own.insert(off.curves2.begin(), off.curves2.end());
    const std::set<int> ownPoints = offsetOwnPoints(s, off);
    trial.constraints.erase(std::remove_if(trial.constraints.begin(), trial.constraints.end(), [&](const SkConstraint& c) {
        return (c.type == ConType::OffsetCurve && own.count(c.a)) || (c.type == ConType::OffsetEnd && ownPoints.count(c.a));
    }), trial.constraints.end());
    // Its dimension is set aside while the curves are remade, so it can't go with them, then put back in its place on the new ones.
    int dimAt = -1;
    SkConstraint dim;
    for (size_t i = 0; i < trial.constraints.size(); ++i) if (off.dim > 0 && trial.constraints[i].id == off.dim) { dimAt = (int)i; dim = trial.constraints[i]; }
    if (dimAt >= 0) trial.constraints.erase(trial.constraints.begin() + dimAt);
    const std::vector<OffsetChain> chains = offsetChains(trial, off.sources);
    const double distance = std::abs(off.value), side = off.flip != off.negative ? -1 : 1;
    if (distance < 1e-9) { off.problem = "The distance has to be above zero."; return false; }
    std::vector<int> a = off.curves, b = off.curves2;
    std::string why = offsetSide(trial, chains, distance, side, a);
    if (why.empty()) {
        if (off.both) why = offsetSide(trial, chains, distance, -side, b);
        else { for (int id : b) skDeleteEntity(trial, id); b.clear(); }
    }
    if (!why.empty()) { off.problem = why; return false; }
    off.problem.clear();
    off.curves = a;
    off.curves2 = b;
    if (dimAt >= 0 && offsetDimShape(trial, off, dim)) trial.constraints.insert(trial.constraints.begin() + std::min(dimAt, (int)trial.constraints.size()), dim);
    if (listedAt >= 0) trial.offsets.insert(trial.offsets.begin() + std::min(listedAt, (int)trial.offsets.size()), off);
    s = trial;
    return true;
}
// The polygon must not be in s.polygons while this runs, or deleting its extra corners would release it.
void resizePolygon(Sketch& s, SkPolygon& poly, int n) {
    const int old = (int)poly.lines.size();
    const SkEntity* circle = findEntity(s, poly.circle);
    const SkPoint* c = findPoint(s, poly.center);
    if (!circle || !c || poly.points.empty()) return;
    const double cu = c->x, cv = c->y, r = circle->r;
    const SkPoint* first = findPoint(s, poly.points[0]);
    const double t0 = first ? std::atan2(first->y - cv, first->x - cu) : 0;
    if (n > old) {
        while ((int)poly.points.size() < n) {
            const int p = skAddPoint(s, cu, cv);
            poly.points.push_back(p);
            skAddConstraint(s, ConType::PointOnEntity, p, poly.circle);
        }
        if (old) for (SkEntity& e : s.entities) if (e.id == poly.lines[old - 1]) e.p1 = poly.points[old];
        for (int i = old; i < n; ++i) {
            const int line = skAddLine(s, poly.points[i], poly.points[(i + 1) % n]);
            poly.lines.push_back(line);
            if (i) skAddConstraint(s, ConType::Equal, poly.lines[0], line);
        }
    } else if (n < old) {
        for (SkEntity& e : s.entities) if (e.id == poly.lines[n - 1]) e.p1 = poly.points[0];
        for (int i = n; i < old; ++i) skDeletePoint(s, poly.points[i]);
        poly.points.resize(n);
        poly.lines.resize(n);
    }
    for (int i = 0; i < n; ++i)
        for (SkPoint& p : s.points)
            if (p.id == poly.points[i]) { const double t = t0 + 2 * kPi * i / n; p.x = cu + r * std::cos(t); p.y = cv + r * std::sin(t); }
}
int polygonSides(double wanted) { return std::clamp((int)std::lround(wanted), 3, 64); }
} // namespace
int skAddPolygon(Sketch& s, int center, double u, double v, double sides, const std::string& sidesExpr) {
    const SkPoint* c = findPoint(s, center);
    if (!c) return 0;
    const double r = std::hypot(u - c->x, v - c->y);
    if (r < 1e-9) return 0;
    SkPolygon poly;
    poly.id = s.nextId++;
    poly.center = center;
    poly.sides = sides;
    poly.sidesExpr = sidesExpr;
    poly.circle = skAddCircle(s, center, r);
    for (SkEntity& e : s.entities) if (e.id == poly.circle) e.construction = true;
    poly.points.push_back(skAddPoint(s, u, v));
    skAddConstraint(s, ConType::PointOnEntity, poly.points[0], poly.circle);
    resizePolygon(s, poly, polygonSides(sides));
    s.polygons.push_back(poly);
    return poly.id;
}
const SkPolygon* skPolygonOf(const Sketch& s, int entity) {
    for (const SkPolygon& p : s.polygons)
        if (p.circle == entity || std::find(p.lines.begin(), p.lines.end(), entity) != p.lines.end()) return &p;
    return nullptr;
}
bool skApplyGroups(Sketch& s) {
    bool changed = false;
    for (size_t i = 0; i < s.polygons.size(); ++i) {
        const int n = polygonSides(s.polygons[i].sides);
        if (n == (int)s.polygons[i].lines.size()) continue;
        SkPolygon poly = s.polygons[i];
        s.polygons.erase(s.polygons.begin() + i);
        resizePolygon(s, poly, n);
        s.polygons.insert(s.polygons.begin() + i, poly);
        changed = true;
    }
    for (size_t i = 0; i < s.offsets.size(); ++i) {
        SkOffset off = s.offsets[i];
        if (!off.dim && !off.curves.empty()) { // from before an offset's distance was a dimension: it gets one, with its expression
            SkConstraint c;
            c.value = std::abs(off.value);
            c.expr = off.expr;
            if (offsetDimShape(s, off, c)) {
                c.id = s.nextId++;
                s.constraints.push_back(c);
                off.dim = c.id;
                off.expr.clear();
            }
        }
        // The dimension, when there is one that drives, says the distance; else the solver found it, and it stays.
        SkConstraint* dim = nullptr;
        for (SkConstraint& c : s.constraints) if (off.dim > 0 && c.id == off.dim && !c.driven) dim = &c;
        const bool hasExpr = !(dim ? dim->expr : off.expr).empty();
        if (dim) off.value = offsetDimDistance(*dim);
        if (off.value < 0) { // what's shown stays positive: a negative value only means the other side
            off.value = -off.value;
            if (!hasExpr) off.flip = !off.flip;
            else off.negative = true;
        } else if (hasExpr) off.negative = false;
        if (dim) setOffsetDimDistance(*dim, off.value); // an expression gives it again at the next solve
        const bool same = off.builtValue == off.value && off.builtFlip == (off.flip != off.negative) && off.builtBoth == off.both;
        if (same) { s.offsets[i] = off; continue; }
        const double was = off.builtValue;
        const bool ok = applyOffset(s, off);
        off.builtValue = off.value; off.builtFlip = off.flip != off.negative; off.builtBoth = off.both; // a refused value isn't tried every frame
        if (!ok && dim && !hasExpr && was > 0) // refused: the dimension goes back to what the curves are, its problem says why
            for (SkConstraint& c : s.constraints) if (c.id == off.dim) { setOffsetDimDistance(c, was); off.value = was; off.builtValue = was; }
        for (SkOffset& k : s.offsets) if (k.id == off.id) k = off;
        changed = changed || ok;
    }
    for (SkEntity& e : s.entities) { // an equation curve's ends sit where it says
        if (e.type != SkType::Equation || e.eqSamples.size() < 4) continue;
        const double ends[4] = {e.eqSamples[0], e.eqSamples[1], e.eqSamples[e.eqSamples.size() - 2], e.eqSamples.back()};
        for (int k = 0; k < 2; ++k) {
            const int id = k ? e.p1 : e.p0;
            for (SkPoint& p : s.points) if (p.id == id && (p.x != ends[k * 2] || p.y != ends[k * 2 + 1])) { p.x = ends[k * 2]; p.y = ends[k * 2 + 1]; changed = true; }
            for (SkConstraint& c : s.constraints) if (skIsFix(c.type) && c.a == id) { c.value = ends[k * 2]; c.value2 = ends[k * 2 + 1]; }
        }
    }
    if (skApplyTexts(s)) changed = true;
    if (skApplyPatterns(s)) changed = true;
    return changed;
}
std::vector<int> skCurvePoints(const SkEntity& e) {
    std::vector<int> out{e.p0};
    if (e.type != SkType::Circle) out.push_back(e.p1);
    if (e.type == SkType::Arc) out.push_back(e.p2);
    out.insert(out.end(), e.ctrl.begin(), e.ctrl.end());
    return out;
}
std::vector<int> skControlIds(const SkEntity& e) {
    std::vector<int> out{e.p0};
    for (int id : e.ctrl) if (id != out.back()) out.push_back(id);
    if (e.p1 != out.back() || out.size() == 1) out.push_back(e.p1);
    return out;
}
int skAddBezierSegment(Sketch& s, int a, int ha, int hb, int b) {
    SkEntity e; e.id = s.nextId++; e.type = SkType::Bezier; e.p0 = a; e.p1 = b;
    e.ctrl = {ha ? ha : a, hb ? hb : b};
    s.entities.push_back(e);
    return e.id;
}
bool skBezierHandle(const Sketch& s, int point, int& curve, int& anchor) {
    for (const SkEntity& e : s.entities) {
        if (!skIsBezierSegment(e)) continue;
        if (e.ctrl[0] == point && point != e.p0) { curve = e.id; anchor = e.p0; return true; }
        if (e.ctrl[1] == point && point != e.p1) { curve = e.id; anchor = e.p1; return true; }
    }
    return false;
}
std::vector<std::pair<int, int>> skHandlesAt(const Sketch& s, int anchor) {
    std::vector<std::pair<int, int>> out;
    for (const SkEntity& e : s.entities) {
        if (!skIsBezierSegment(e)) continue;
        if (e.p0 == anchor && e.ctrl[0] != anchor) out.push_back({e.ctrl[0], e.id});
        if (e.p1 == anchor && e.ctrl[1] != anchor) out.push_back({e.ctrl[1], e.id});
    }
    return out;
}
void skRemoveBezierHandle(Sketch& s, int handle) {
    int curve = 0, anchor = 0;
    if (!skBezierHandle(s, handle, curve, anchor)) return;
    // The joints at that anchor have nothing to line up anymore.
    s.constraints.erase(std::remove_if(s.constraints.begin(), s.constraints.end(), [&](const SkConstraint& c) {
        if (c.type == ConType::Equal && (c.a == handle || c.b == handle)) return true; // as long as another handle
        if (c.type != ConType::Tangent) return false;
        if (c.a != curve && c.b != curve) return false;
        const SkEntity* a = findEntity(s, c.a); const SkEntity* b = findEntity(s, c.b);
        return a && b && skJointOf(*a, *b) == anchor;
    }), s.constraints.end());
    for (SkEntity& e : s.entities) for (int& id : e.ctrl) if (id == handle && e.id == curve) id = anchor;
    bool used = false;
    for (const SkEntity& e : s.entities) for (int p : skCurvePoints(e)) if (p == handle) used = true;
    if (!used) skDeletePoint(s, handle);
}
int skSplitBezier(Sketch& s, int curve, double u, double v) {
    const SkEntity* found = findEntity(s, curve);
    if (!found || !skIsBezierSegment(*found)) return 0;
    const SkEntity old = *found;
    // As a full cubic, a missing handle raised exactly from the quadratic or line it makes.
    std::vector<std::pair<double, double>> q;
    for (int id : skControlIds(old)) { const SkPoint* p = findPoint(s, id); if (!p) return 0; q.push_back({p->x, p->y}); }
    std::pair<double, double> c[4];
    if (q.size() == 4) for (int i = 0; i < 4; ++i) c[i] = q[i];
    else if (q.size() == 3) {
        c[0] = q[0]; c[3] = q[2];
        c[1] = {q[0].first + 2.0 / 3 * (q[1].first - q[0].first), q[0].second + 2.0 / 3 * (q[1].second - q[0].second)};
        c[2] = {q[2].first + 2.0 / 3 * (q[1].first - q[2].first), q[2].second + 2.0 / 3 * (q[1].second - q[2].second)};
    } else {
        c[0] = q[0]; c[3] = q[1];
        c[1] = {q[0].first + (q[1].first - q[0].first) / 3, q[0].second + (q[1].second - q[0].second) / 3};
        c[2] = {q[0].first + 2 * (q[1].first - q[0].first) / 3, q[0].second + 2 * (q[1].second - q[0].second) / 3};
    }
    auto at = [&](double t) {
        const double a = (1 - t) * (1 - t) * (1 - t), b = 3 * (1 - t) * (1 - t) * t, d = 3 * (1 - t) * t * t, e = t * t * t;
        return std::pair<double, double>{a * c[0].first + b * c[1].first + d * c[2].first + e * c[3].first, a * c[0].second + b * c[1].second + d * c[2].second + e * c[3].second};
    };
    double best = 1e300, t = 0.5;
    for (int k = 1; k < 400; ++k) { const auto p = at(k / 400.0); const double d = std::hypot(p.first - u, p.second - v); if (d < best) { best = d; t = k / 400.0; } }
    auto lerp = [](std::pair<double, double> a, std::pair<double, double> b, double t) { return std::pair<double, double>{a.first + (b.first - a.first) * t, a.second + (b.second - a.second) * t}; };
    const auto p01 = lerp(c[0], c[1], t), p12 = lerp(c[1], c[2], t), p23 = lerp(c[2], c[3], t);
    const auto p012 = lerp(p01, p12, t), p123 = lerp(p12, p23, t), mid = lerp(p012, p123, t);
    // A straight segment stays straight on both sides; otherwise each half gets the handles that keep the shape.
    const bool straight = q.size() == 2;
    auto handle = [&](int existing, std::pair<double, double> to) {
        if (existing) { for (SkPoint& p : s.points) if (p.id == existing) { p.x = to.first; p.y = to.second; } return existing; }
        return skAddPoint(s, to.first, to.second);
    };
    const int m = skAddPoint(s, mid.first, mid.second);
    int h0 = 0, h1 = 0, h2 = 0, h3 = 0;
    if (!straight) {
        h0 = handle(old.ctrl[0] != old.p0 ? old.ctrl[0] : 0, p01);
        h1 = skAddPoint(s, p012.first, p012.second);
        h2 = skAddPoint(s, p123.first, p123.second);
        h3 = handle(old.ctrl[1] != old.p1 ? old.ctrl[1] : 0, p23);
    }
    for (SkEntity& e : s.entities) if (e.id == curve) { e.p1 = m; e.ctrl = {h0 ? h0 : old.p0, h1 ? h1 : m}; }
    const int second = skAddBezierSegment(s, m, h2, h3, old.p1);
    for (SkEntity& e : s.entities) if (e.id == second) e.construction = old.construction;
    // What joined the old segment at its far end now joins the second half. Equal handles keep their points, so they follow.
    for (SkConstraint& k : s.constraints) {
        if (k.type != ConType::Tangent || (k.a != curve && k.b != curve)) continue;
        const SkEntity* other = findEntity(s, k.a == curve ? k.b : k.a);
        if (!other || other->id == second) continue;
        const bool otherFirst = k.b == curve;
        if (skJointOf(otherFirst ? *other : old, otherFirst ? old : *other) == old.p1) (k.a == curve ? k.a : k.b) = second;
    }
    if (!straight) skAddConstraint(s, ConType::Tangent, curve, second);
    return m;
}
SkDrag skLineDrag(const Sketch& s, int line, const std::map<int, std::pair<double, double>>& at, double du, double dv) {
    SkDrag d;
    const SkEntity* e = findEntity(s, line);
    if (!e || e->type != SkType::Line || !at.count(e->p0) || !at.count(e->p1)) return d;
    const auto [ax, ay] = at.at(e->p0);
    const auto [bx, by] = at.at(e->p1);
    const double len = std::max(std::hypot(bx - ax, by - ay), 1e-12), tx = (bx - ax) / len, ty = (by - ay) / len;
    const double nx = -ty, ny = tx, shift = du * nx + dv * ny; // only the part of the move square to the line
    // The same place as this end: the end itself, and points held on it by Coincident.
    auto samePlace = [&](int end) {
        std::vector<int> out{end};
        for (const SkConstraint& c : s.constraints)
            if (c.type == ConType::Coincident && (c.a == end || c.b == end)) out.push_back(c.a == end ? c.b : c.a);
        return out;
    };
    std::vector<SkPull> holds;
    auto target = [&](int end, double ex, double ey) {
        double x = ex + nx * shift, y = ey + ny * shift;
        for (int p : samePlace(end))
            for (const SkEntity& k : s.entities) {
                if (k.id == line || k.type != SkType::Line || (k.p0 != p && k.p1 != p)) continue;
                const int far = k.p0 == p ? k.p1 : k.p0;
                if (far == e->p0 || far == e->p1 || !at.count(far)) continue;
                const auto [fx, fy] = at.at(far);
                const double ux = ex - fx, uy = ey - fy, cross = ux * ty - uy * tx;
                if (std::abs(cross) < 1e-9 * std::max(std::hypot(ux, uy), 1e-12)) continue; // in line with it: no corner to slide along
                // Where the neighbour, through its far end and keeping its direction, meets the moved line.
                const double px = ax + nx * shift, py = ay + ny * shift;
                const double k2 = -((fx - px) * ty - (fy - py) * tx) / cross;
                x = fx + ux * k2; y = fy + uy * k2;
                holds.push_back({far, fx, fy});
                return std::pair<double, double>{x, y};
            }
        return std::pair<double, double>{x, y};
    };
    const auto ta = target(e->p0, ax, ay), tb = target(e->p1, bx, by);
    d.point = e->p0; d.x = ta.first; d.y = ta.second;
    d.more.push_back({e->p1, tb.first, tb.second});
    for (const SkPull& h : holds) d.more.push_back(h); // the neighbours' far ends stay where they are
    return d;
}
bool skMergePoints(Sketch& s, int keep, int gone) {
    if (keep == gone || !findPoint(s, keep) || !findPoint(s, gone) || skIsRef(s, keep) || skIsRef(s, gone)) return false;
    // Points that text, patterns, offsets and polygons make for themselves are rebuilt from their settings: not theirs to merge.
    auto made = [&](int p) {
        for (const SkText& t : s.texts) if (std::find(t.points.begin(), t.points.end(), p) != t.points.end()) return true;
        for (const SkPattern& g : s.patterns) if (std::find(g.points.begin(), g.points.end(), p) != g.points.end()) return true;
        for (const SkPolygon& g : s.polygons) if (std::find(g.points.begin(), g.points.end(), p) != g.points.end()) return true;
        for (const SkOffset& o : s.offsets)
            for (const std::vector<int>* list : {&o.curves, &o.curves2})
                for (int id : *list) if (const SkEntity* e = findEntity(s, id)) for (int q : skCurvePoints(*e)) if (q == p) return true;
        return false;
    };
    if (made(keep) || made(gone)) return false;
    for (const SkEntity& e : s.entities) { // a curve with both would shrink to nothing
        const std::vector<int> pts = skCurvePoints(e);
        if (std::find(pts.begin(), pts.end(), keep) != pts.end() && std::find(pts.begin(), pts.end(), gone) != pts.end()) return false;
    }
    if (const auto name = s.pointNames.find(gone); name != s.pointNames.end()) { // its name goes on, unless the kept one has its own
        s.pointNames.insert({keep, name->second});
        s.pointNames.erase(gone);
    }
    auto swap = [&](int& id) { if (id == gone) id = keep; };
    for (SkEntity& e : s.entities) { swap(e.p0); swap(e.p1); swap(e.p2); for (int& c : e.ctrl) swap(c); }
    for (SkConstraint& c : s.constraints) skMapConstraintIds(c, [&](int id) { return id == gone ? keep : id; });
    for (SkPolygon& g : s.polygons) swap(g.center);
    for (SkText& t : s.texts) swap(t.anchor);
    for (SkPattern& g : s.patterns) { swap(g.dir); swap(g.dir2); for (int& id : g.sources) swap(id); }
    // What now ties the point to itself says nothing; nor does a second copy of a relation it already had.
    std::set<std::tuple<int, int, int, int>> seen;
    s.constraints.erase(std::remove_if(s.constraints.begin(), s.constraints.end(), [&](const SkConstraint& c) {
        if (c.a == c.b && findPoint(s, c.a)) return true;
        if (c.type == ConType::PointOnEntity && c.a == keep) // on a curve it now ends
            if (const SkEntity* e = findEntity(s, c.b); e && !skHasRadius(e->type) && (e->p0 == keep || e->p1 == keep)) return true;
        switch (c.type) { // relations without a value: a second copy of one goes
        case ConType::Coincident: case ConType::Horizontal: case ConType::Vertical: case ConType::AlongZ: case ConType::Parallel: case ConType::Perpendicular:
        case ConType::Equal: case ConType::Tangent: case ConType::PointOnEntity: case ConType::Midpoint: case ConType::Concentric:
        case ConType::Collinear: case ConType::Intersection:
            return !seen.insert({(int)c.type, std::min(c.a, c.b), std::max(c.a, c.b), c.axis}).second;
        default: return false;
        }
    }), s.constraints.end());
    s.points.erase(std::remove_if(s.points.begin(), s.points.end(), [&](const SkPoint& p) { return p.id == gone; }), s.points.end());
    return true;
}
void skDetachRefPoints(Sketch& s) {
    for (size_t i = 0; i < s.refs.size(); ++i) {
        const int old = s.refs[i].point;
        if (!old) continue;
        bool drawn = false;
        for (const SkEntity& e : s.entities) for (int p : skCurvePoints(e)) if (p == old) drawn = true;
        if (!drawn) continue;
        const SkPoint* p = findPoint(s, old);
        if (!p) continue;
        const double x = p->x, y = p->y;
        const int fresh = skAddPoint(s, x, y);
        bool fixed = false;
        for (SkConstraint& c : s.constraints) if (skIsFix(c.type) && c.a == old) { c.a = fresh; fixed = fixed || c.type == ConType::Fix; }
        if (!fixed) skAddConstraint(s, ConType::Fix, fresh, 0, x, y);
        s.refs[i].point = fresh;
        skAddConstraint(s, ConType::Coincident, old, fresh);
    }
}
int skAddEllipse(Sketch& s, int center, int axisEnd, double otherRadius) {
    SkEntity e; e.id = s.nextId++; e.type = SkType::Ellipse; e.p0 = center; e.p1 = axisEnd; e.r = otherRadius;
    s.entities.push_back(e);
    return e.id;
}
int skAddControlCurve(Sketch& s, SkType type, const std::vector<int>& points) {
    if (points.size() < 3 || (type != SkType::Bezier && type != SkType::Nurbs)) return 0;
    SkEntity e; e.id = s.nextId++; e.type = type; e.p0 = points.front(); e.p1 = points.back();
    e.ctrl.assign(points.begin() + 1, points.end() - 1);
    s.entities.push_back(e);
    return e.id;
}
int skAddEquationCurve(Sketch& s, const std::string& x, const std::string& y, const std::string& t0, const std::string& t1) {
    const int a = skAddPoint(s, 0, 0), b = skAddPoint(s, 0, 0);
    SkEntity e; e.id = s.nextId++; e.type = SkType::Equation; e.p0 = a; e.p1 = b; e.eqX = x; e.eqY = y; e.eqT0 = t0; e.eqT1 = t1;
    s.entities.push_back(e);
    skAddConstraint(s, ConType::Fix, a, 0, 0, 0); // it sits where its equation says, so its ends can't be dragged
    skAddConstraint(s, ConType::Fix, b, 0, 0, 0);
    return e.id;
}
std::vector<SkShapeParam> skShapeParams(int shape, int mode) {
    std::vector<SkShapeParam> out = {{"diameter", "Start diameter"}};
    if (shape == kSkShapeHelix) {
        if (mode == 1) { out.push_back({"height", "Height"}); out.push_back({"turns", "Turns"}); }
        else if (mode == 2) { out.push_back({"height", "Height"}); out.push_back({"pitch", "Pitch"}); }
        else { out.push_back({"pitch", "Pitch"}); out.push_back({"turns", "Turns"}); }
        out.push_back({"endDiameter", "End diameter"}); // a tapered helix when it differs
    } else if (shape == kSkShapeSpiral) {
        if (mode == 1) { out.push_back({"endDiameter", "End diameter"}); out.push_back({"turns", "Turns"}); }
        else { out.push_back({"pitch", "Pitch"}); out.push_back({"turns", "Turns"}); }
    } else return {};
    out.push_back({"start", "Start angle"});
    out.push_back({"cx", "Center x"});
    out.push_back({"cy", "Center y"});
    return out;
}
void skShapeEquations(SkEntity& e) {
    if (e.type != SkType::Equation || e.eqShape == kSkShapeCustom) return;
    // Plain numbers and names go in as they are, anything longer in brackets, so the functions stay readable.
    auto param = [&](const char* key, const char* fallback) {
        auto it = e.eqParams.find(key);
        const std::string text = it == e.eqParams.end() || it->second.empty() ? std::string(fallback) : it->second;
        bool plain = !text.empty() && text[0] != '-';
        for (char c : text) if (!(std::isalnum((unsigned char)c) || c == '.' || c == '_')) plain = false;
        return plain ? text : "(" + text + ")";
    };
    auto isZero = [](const std::string& text) { char* end = nullptr; const double v = std::strtod(text.c_str(), &end); return end && *end == 0 && v == 0; };
    auto flag = [&](const char* key) { auto it = e.eqParams.find(key); return it != e.eqParams.end() && it->second == "1"; };
    auto modeIt = e.eqParams.find("mode");
    const int mode = modeIt == e.eqParams.end() ? 0 : std::atoi(modeIt->second.c_str());
    const std::string d = param("diameter", "10"), turnsBy = param("turns", "3"), pitch = param("pitch", "2"), height = param("height", "6");
    std::string turns = turnsBy, radius, rise;
    if (e.eqShape == kSkShapeHelix) {
        if (mode == 2) turns = "(" + height + " / " + pitch + ")";
        rise = mode == 0 ? pitch + " * " + turnsBy : height;
        const std::string end = e.eqParams.count("endDiameter") && !e.eqParams.at("endDiameter").empty() ? param("endDiameter", "10") : d;
        radius = end == d ? d + " / 2" : "(" + d + " / 2 + (" + end + " - " + d + ") / 2 * t)";
    } else if (mode == 1) radius = "(" + d + " / 2 + (" + param("endDiameter", "20") + " - " + d + ") / 2 * t)";
    else radius = "(" + d + " / 2 + " + pitch + " * " + turnsBy + " * t)"; // grows by the pitch each turn
    const std::string start = param("start", "0"), sweep = "360 * " + turns + " * t";
    const std::string angle = isZero(start) ? (flag("cw") ? "-" : "") + sweep : start + (flag("cw") ? " - " : " + ") + sweep;
    const std::string cx = param("cx", "0"), cy = param("cy", "0");
    e.eqX = (isZero(cx) ? "" : cx + " + ") + radius + " * cos(" + angle + ")";
    e.eqY = (isZero(cy) ? "" : cy + " + ") + radius + " * sin(" + angle + ")";
    e.eqZ = e.eqShape == kSkShapeHelix ? (flag("flip") ? "-" : "") + rise + " * t" : "";
    e.eqT0 = "0";
    e.eqT1 = "1";
}
int skAddShapedCurve(Sketch& s, int shape, double cx, double cy, double diameter) {
    const int id = skAddEquationCurve(s, "t", "t", "0", "1");
    SkEntity& e = s.entities.back();
    e.eqShape = shape;
    auto number = [](double v) { char buf[64]; std::snprintf(buf, sizeof(buf), "%.6g", std::abs(v) < 1e-9 ? 0.0 : v); return std::string(buf); };
    e.eqParams = {{"mode", "0"}, {"diameter", number(diameter)}, {"turns", "3"}, {"start", "0"}, {"cx", "0"}, {"cy", "0"}, {"ox", number(cx)}, {"oy", number(cy)}}; // where it is: its Location
    if (shape == kSkShapeHelix) { e.eqParams["pitch"] = number(diameter / 4); e.eqParams["height"] = number(diameter * 3 / 4); e.eqParams["endDiameter"] = number(diameter); }
    else { e.eqParams["pitch"] = number(diameter / 4); e.eqParams["endDiameter"] = number(diameter * 2.5); }
    skShapeEquations(e);
    return id;
}
namespace {
std::vector<double> clampedKnots(int count, int degree) { // uniform between its ends, and repeated there so the curve reaches them
    std::vector<double> u(count + degree + 1, 0.0);
    const int spans = count - degree;
    for (int i = 0; i < (int)u.size(); ++i) u[i] = i <= degree ? 0 : i >= count ? 1 : double(i - degree) / spans;
    return u;
}
} // namespace
void skControlCurve(SkType type, const std::vector<std::pair<double, double>>& control, int segments, std::vector<std::pair<double, double>>& out) {
    out.clear();
    const int m = (int)control.size();
    if (m < 2) return;
    std::vector<double> dx(m), dy(m);
    const int degree = std::min(3, m - 1);
    const std::vector<double> knots = clampedKnots(m, degree);
    for (int k = 0; k <= segments; ++k) {
        const double t = double(k) / segments;
        if (type == SkType::Bezier) { // de Casteljau
            for (int i = 0; i < m; ++i) { dx[i] = control[i].first; dy[i] = control[i].second; }
            for (int r = 1; r < m; ++r) for (int i = 0; i < m - r; ++i) { dx[i] += (dx[i + 1] - dx[i]) * t; dy[i] += (dy[i + 1] - dy[i]) * t; }
            out.push_back({dx[0], dy[0]});
        } else { // de Boor
            int span = degree;
            while (span < m - 1 && t >= knots[span + 1]) ++span;
            for (int i = 0; i <= degree; ++i) { dx[i] = control[span - degree + i].first; dy[i] = control[span - degree + i].second; }
            for (int r = 1; r <= degree; ++r)
                for (int j = degree; j >= r; --j) {
                    const int i = span - degree + j;
                    const double span2 = knots[i + degree - r + 1] - knots[i], a = span2 > 0 ? (t - knots[i]) / span2 : 0;
                    dx[j] = (1 - a) * dx[j - 1] + a * dx[j];
                    dy[j] = (1 - a) * dy[j - 1] + a * dy[j];
                }
            out.push_back({dx[degree], dy[degree]});
        }
    }
}
void skCurvePolyline(const Sketch& s, const SkEntity& e, std::vector<std::pair<double, double>>& out) {
    out.clear();
    if (e.type == SkType::Equation) { for (size_t k = 0; k + 1 < e.eqSamples.size(); k += 2) out.push_back({e.eqSamples[k], e.eqSamples[k + 1]}); return; }
    std::vector<std::pair<double, double>> control;
    for (int id : skControlIds(e)) { const SkPoint* p = findPoint(s, id); if (!p) return; control.push_back({p->x, p->y}); }
    skControlCurve(e.type, control, control.size() == 2 ? 1 : 96, out);
}
void skOutline(const Sketch& s, const SkEntity& e, std::vector<std::pair<double, double>>& out) {
    if (e.type == SkType::Line || skIsFreeCurve(e.type)) { skCurvePolyline(s, e, out); return; }
    out.clear();
    const SkPoint* c = findPoint(s, e.p0);
    const SkPoint* a = e.type == SkType::Circle ? nullptr : findPoint(s, e.p1);
    const SkPoint* b = e.type == SkType::Arc ? findPoint(s, e.p2) : nullptr;
    if (!c || (e.type != SkType::Circle && !a) || (e.type == SkType::Arc && !b)) return;
    double t0 = 0, t1 = 2 * kPi, ux = e.r, uy = 0, vx = 0, vy = e.r;
    if (e.type == SkType::Arc) {
        t0 = std::atan2(a->y - c->y, a->x - c->x); t1 = std::atan2(b->y - c->y, b->x - c->x);
        if (t1 <= t0) t1 += 2 * kPi;
    } else if (e.type == SkType::Ellipse) {
        ux = a->x - c->x; uy = a->y - c->y;
        const double major = std::max(std::hypot(ux, uy), 1e-12);
        vx = -uy / major * e.r; vy = ux / major * e.r;
    }
    for (int k = 0; k <= 96; ++k) { const double t = t0 + (t1 - t0) * k / 96; out.push_back({c->x + ux * std::cos(t) + vx * std::sin(t), c->y + uy * std::cos(t) + vy * std::sin(t)}); }
    // Its ends exactly on its points, so curves meeting there join, and a closed one closes.
    if (a && b) { out.front() = {a->x, a->y}; out.back() = {b->x, b->y}; } else out.back() = out.front();
}
int skInsertControlPoint(Sketch& s, int curve, double u, double v) {
    SkEntity* e = nullptr;
    for (SkEntity& x : s.entities) if (x.id == curve) e = &x;
    if (!e || (e->type != SkType::Bezier && e->type != SkType::Nurbs)) return 0;
    std::vector<int> ids = {e->p0};
    ids.insert(ids.end(), e->ctrl.begin(), e->ctrl.end());
    ids.push_back(e->p1);
    const int m = (int)ids.size();
    if (e->type == SkType::Bezier && m >= 25) return 0; // the kernel's limit for a Bezier
    std::vector<std::pair<double, double>> control;
    for (int id : ids) { const SkPoint* p = findPoint(s, id); if (!p) return 0; control.push_back({p->x, p->y}); }
    const int samples = 240;
    std::vector<std::pair<double, double>> old;
    skControlCurve(e->type, control, samples, old);
    int nearest = 0;
    for (int k = 1; k <= samples; ++k)
        if (std::hypot(old[k].first - u, old[k].second - v) < std::hypot(old[nearest].first - u, old[nearest].second - v)) nearest = k;
    const double t = double(nearest) / samples;
    // It goes between the control points whose share of the curve is either side of t: their Greville abscissae.
    const int degree = std::min(3, m - 1);
    const std::vector<double> knots = clampedKnots(m, degree);
    auto greville = [&](int i) {
        if (e->type == SkType::Bezier) return double(i) / (m - 1);
        double sum = 0;
        for (int k = 1; k <= degree; ++k) sum += knots[i + k];
        return sum / degree;
    };
    int at = 1;
    while (at < m - 1 && greville(at) <= t) ++at;
    control.insert(control.begin() + at, {old[nearest].first, old[nearest].second});
    // Then the free control points move so the curve keeps its shape as closely as it can: exactly for a Bezier, which
    // is a degree elevation, and nearly for a NURBS. Its ends, and points held by a constraint or shared with another
    // curve, stay where they are.
    const int n = m + 1;
    std::vector<bool> free(n, false);
    for (int i = 1; i < n - 1; ++i) {
        if (i == at) { free[i] = true; continue; }
        const int id = ids[i < at ? i : i - 1];
        bool held = false;
        for (const SkConstraint& c : s.constraints) if (c.a == id || c.b == id) held = true;
        for (const SkEntity& x : s.entities) {
            if (x.id == curve) continue;
            const std::vector<int> own = skCurvePoints(x);
            if (std::find(own.begin(), own.end(), id) != own.end()) held = true;
        }
        free[i] = !held;
    }
    std::vector<std::vector<double>> basis(n); // each control point's weight along the new curve
    for (int i = 0; i < n; ++i) {
        std::vector<std::pair<double, double>> unit(n, {0.0, 0.0}), out;
        unit[i].first = 1;
        skControlCurve(e->type, unit, samples, out);
        for (const auto& q : out) basis[i].push_back(q.first);
    }
    std::vector<int> unknown;
    for (int i = 0; i < n; ++i) if (free[i]) unknown.push_back(i);
    const int f = (int)unknown.size();
    std::vector<double> a(f * f, 0.0), bx(f, 0.0), by(f, 0.0);
    for (int k = 0; k <= samples; ++k) {
        double rx = old[k].first, ry = old[k].second; // what the fixed points don't already give
        for (int i = 0; i < n; ++i) if (!free[i]) { rx -= basis[i][k] * control[i].first; ry -= basis[i][k] * control[i].second; }
        for (int r = 0; r < f; ++r) {
            const double w = basis[unknown[r]][k];
            bx[r] += w * rx; by[r] += w * ry;
            for (int c = 0; c < f; ++c) a[r * f + c] += w * basis[unknown[c]][k];
        }
    }
    for (int r = 0; r < f; ++r) { // a faint pull to where they are keeps the system solvable
        a[r * f + r] += 1e-9;
        bx[r] += 1e-9 * control[unknown[r]].first; by[r] += 1e-9 * control[unknown[r]].second;
    }
    for (int c = 0; c < f; ++c) { // Gaussian elimination with partial pivoting
        int pivot = c;
        for (int r = c + 1; r < f; ++r) if (std::abs(a[r * f + c]) > std::abs(a[pivot * f + c])) pivot = r;
        if (std::abs(a[pivot * f + c]) < 1e-14) return 0;
        if (pivot != c) { for (int k = 0; k < f; ++k) std::swap(a[c * f + k], a[pivot * f + k]); std::swap(bx[c], bx[pivot]); std::swap(by[c], by[pivot]); }
        for (int r = c + 1; r < f; ++r) {
            const double q = a[r * f + c] / a[c * f + c];
            for (int k = c; k < f; ++k) a[r * f + k] -= q * a[c * f + k];
            bx[r] -= q * bx[c]; by[r] -= q * by[c];
        }
    }
    for (int r = f - 1; r >= 0; --r) {
        for (int k = r + 1; k < f; ++k) { bx[r] -= a[r * f + k] * bx[k]; by[r] -= a[r * f + k] * by[k]; }
        bx[r] /= a[r * f + r]; by[r] /= a[r * f + r];
        control[unknown[r]] = {bx[r], by[r]};
    }
    const int added = skAddPoint(s, control[at].first, control[at].second);
    for (SkEntity& x : s.entities) if (x.id == curve) e = &x; // skAddPoint may have moved the entities
    for (int i = 1; i < n - 1; ++i) {
        if (i == at || !free[i]) continue;
        for (SkPoint& p : s.points) if (p.id == ids[i < at ? i : i - 1]) { p.x = control[i].first; p.y = control[i].second; }
    }
    e->ctrl.insert(e->ctrl.begin() + (at - 1), added);
    return added;
}
void skCopyGroupValues(Sketch& to, const Sketch& resolved) {
    for (size_t i = 0; i < to.polygons.size() && i < resolved.polygons.size(); ++i) to.polygons[i].sides = resolved.polygons[i].sides;
    for (size_t i = 0; i < to.offsets.size() && i < resolved.offsets.size(); ++i) {
        to.offsets[i].value = resolved.offsets[i].value;
        const int dim = to.offsets[i].dim; // its dimension's value, as a variable gave it
        if (dim > 0) for (const SkConstraint& r : resolved.constraints) if (r.id == dim) for (SkConstraint& c : to.constraints) if (c.id == dim) c.value = r.value;
    }
    for (size_t i = 0; i < to.texts.size() && i < resolved.texts.size(); ++i) {
        SkText& t = to.texts[i];
        const SkText& r = resolved.texts[i];
        t.height = r.height; t.spacing = r.spacing; t.at = r.at; t.angle = r.angle;
    }
    for (size_t i = 0; i < to.patterns.size() && i < resolved.patterns.size(); ++i) {
        to.patterns[i].count = resolved.patterns[i].count; to.patterns[i].spacing = resolved.patterns[i].spacing; to.patterns[i].angle = resolved.patterns[i].angle;
        to.patterns[i].count2 = resolved.patterns[i].count2; to.patterns[i].spacing2 = resolved.patterns[i].spacing2; to.patterns[i].angle2 = resolved.patterns[i].angle2;
    }
    for (size_t i = 0; i < to.entities.size() && i < resolved.entities.size(); ++i)
        if (to.entities[i].type == SkType::Equation) { to.entities[i].eqSamples = resolved.entities[i].eqSamples; to.entities[i].eqZs = resolved.entities[i].eqZs; }
}
int skAddOffset(Sketch& s, const std::vector<int>& sources, double value, std::string* why) {
    auto refuse = [&](const std::string& text) { if (why) *why = text; return 0; };
    std::vector<int> usable;
    for (int id : sources) {
        const SkEntity* e = findEntity(s, id);
        if (!e) continue;
        if (e->type != SkType::Line && e->type != SkType::Arc && e->type != SkType::Circle) return refuse("Only lines, arcs and circles can be offset for now.");
        usable.push_back(id);
    }
    if (usable.empty()) return refuse("Select the curves to offset.");
    SkOffset off;
    off.id = s.nextId++;
    off.sources = usable;
    off.value = value;
    if (!applyOffset(s, off)) return refuse(off.problem);
    off.builtValue = off.value; off.builtFlip = off.flip; off.builtBoth = off.both;
    SkConstraint dim;
    dim.value = std::abs(value);
    if (offsetDimShape(s, off, dim)) { dim.id = s.nextId++; s.constraints.push_back(dim); off.dim = dim.id; }
    s.offsets.push_back(off);
    return off.id;
}
const SkOffset* skOffsetOf(const Sketch& s, int entity) {
    for (const SkOffset& o : s.offsets)
        if (std::find(o.curves.begin(), o.curves.end(), entity) != o.curves.end() || std::find(o.curves2.begin(), o.curves2.end(), entity) != o.curves2.end()) return &o;
    return nullptr;
}
std::vector<int> skConnectedCurves(const Sketch& s, int entity) {
    std::vector<int> out{entity};
    const SkEntity* start = findEntity(s, entity);
    if (!start || start->type == SkType::Circle) return out;
    auto ends = [](const SkEntity& e) { return e.type == SkType::Arc ? std::pair<int, int>{e.p1, e.p2} : std::pair<int, int>{e.p0, e.p1}; };
    auto samePlace = [&](int a, int b) {
        if (a == b) return true;
        const SkPoint* p = findPoint(s, a); const SkPoint* q = findPoint(s, b);
        return p && q && std::hypot(p->x - q->x, p->y - q->y) < 1e-7;
    };
    for (size_t i = 0; i < out.size(); ++i) {
        const auto own = ends(*findEntity(s, out[i]));
        for (const SkEntity& e : s.entities) {
            if (e.construction != start->construction || (e.type != SkType::Line && e.type != SkType::Arc) || std::find(out.begin(), out.end(), e.id) != out.end()) continue;
            const auto other = ends(e);
            if (samePlace(own.first, other.first) || samePlace(own.first, other.second) || samePlace(own.second, other.first) || samePlace(own.second, other.second)) out.push_back(e.id);
        }
    }
    return out;
}
void skDeleteConstraint(Sketch& s, int id) {
    if (const SkConstraint* path = skPathOf(s, id)) // a pattern along a deleted path keeps following its first curve
        for (SkPattern& p : s.patterns) if (p.kind == kSkCurve && p.dir == id) p.dir = path->path[0];
    const SkConstraint* gone = nullptr;
    for (const SkConstraint& c : s.constraints) if (c.id == id) gone = &c;
    if (!gone) return;
    for (SkOffset& o : s.offsets) if (o.dim == id) o.dim = -1; // its offset keeps going, at a distance of its own
    if (gone->type == ConType::OffsetCurve || gone->type == ConType::OffsetEnd) { // the curves are no longer kept offset
        int offset = 0;
        for (const SkOffset& o : s.offsets) {
            const bool curve = std::find(o.curves.begin(), o.curves.end(), gone->a) != o.curves.end() || std::find(o.curves2.begin(), o.curves2.end(), gone->a) != o.curves2.end();
            if (gone->type == ConType::OffsetCurve ? curve : offsetOwnPoints(s, o).count(gone->a) != 0) offset = o.id;
        }
        if (offset) releaseOffset(s, offset);
    } else if (gone->type == ConType::OnEdge) { // off the edge: the curve gets points of its own where it shared the reference's
        const int curve = gone->a;
        for (int slot = 0; slot < 3; ++slot) {
            const SkEntity* e = findEntity(s, curve);
            if (!e) break;
            const int p = slot == 0 ? e->p0 : slot == 1 ? e->p1 : e->p2;
            const SkPoint* q = p ? findPoint(s, p) : nullptr;
            if (!q || !skIsRef(s, p)) continue;
            const int mine = skAddPoint(s, q->x, q->y);
            for (SkEntity& k : s.entities) if (k.id == curve) (slot == 0 ? k.p0 : slot == 1 ? k.p1 : k.p2) = mine;
        }
    }
    s.constraints.erase(std::remove_if(s.constraints.begin(), s.constraints.end(), [&](const SkConstraint& c) { return c.id == id; }), s.constraints.end());
}
void skDeleteEntity(Sketch& s, int id) {
    releaseGroupsOf(s, id);
    // Only this curve's own points can be left behind by it: a point placed on its own stays.
    std::set<int> own;
    if (const SkEntity* e = findEntity(s, id)) for (int p : skCurvePoints(*e)) own.insert(p);
    for (SkConstraint& c : s.constraints) { // a path losing one curve goes on without it, reading its length again
        if (c.type != ConType::PathLength || c.path.size() < 2 || std::find(c.path.begin(), c.path.end(), id) == c.path.end()) continue;
        c.path.erase(std::remove(c.path.begin(), c.path.end(), id), c.path.end());
        if (c.path.empty()) continue;
        c.a = c.path[0];
        c.driven = true;
        c.expr.clear();
    }
    skDropConstraintsOn(s, [&](int k) { return k == id; });
    s.entities.erase(std::remove_if(s.entities.begin(), s.entities.end(), [&](const SkEntity& e) { return e.id == id; }), s.entities.end());
    std::set<int> used;
    for (const SkEntity& e : s.entities) for (int p : skCurvePoints(e)) used.insert(p);
    for (const SkRef& r : s.refs) if (r.point) used.insert(r.point); // a reference's point stands alone on purpose
    std::vector<int> orphans;
    for (const SkPoint& p : s.points) if (own.count(p.id) && !used.count(p.id)) orphans.push_back(p.id);
    for (int p : orphans) {
        skDropConstraintsOn(s, [&](int k) { return k == p; });
        s.points.erase(std::remove_if(s.points.begin(), s.points.end(), [&](const SkPoint& q) { return q.id == p; }), s.points.end());
    }
}
void skDropConstraintsOn(Sketch& s, const std::function<bool(int)>& gone) {
    std::set<int> drop;
    for (SkConstraint& c : s.constraints) if (skConstraintLoses(c, gone)) drop.insert(c.id);
    if (!drop.empty()) s.constraints.erase(std::remove_if(s.constraints.begin(), s.constraints.end(), [&](const SkConstraint& c) { return drop.count(c.id) > 0; }), s.constraints.end());
}
void skDeletePoint(Sketch& s, int id) {
    std::vector<int> users;
    for (const SkEntity& e : s.entities) { const std::vector<int> points = skCurvePoints(e); if (std::find(points.begin(), points.end(), id) != points.end()) users.push_back(e.id); }
    for (int e : users) skDeleteEntity(s, e);
    s.constraints.erase(std::remove_if(s.constraints.begin(), s.constraints.end(), [&](const SkConstraint& c) { return c.a == id || c.b == id; }), s.constraints.end());
    s.points.erase(std::remove_if(s.points.begin(), s.points.end(), [&](const SkPoint& q) { return q.id == id; }), s.points.end());
    s.pointNames.erase(id);
}
namespace {
// An equation curve's Location moved by d: a plain number stays a number, an expression gets "+ d" added.
std::string shiftedExpr(const std::string& expr, double d) {
    auto number = [](double x) { char buf[64]; std::snprintf(buf, sizeof(buf), "%.10g", std::abs(x) < 1e-12 ? 0.0 : x); return std::string(buf); };
    if (std::abs(d) < 1e-12) return expr;
    if (expr.empty()) return number(d);
    char* end = nullptr;
    const double v = std::strtod(expr.c_str(), &end);
    while (end && *end == ' ') ++end;
    if (end && *end == 0) return number(v + d);
    return "(" + expr + ") + " + number(d);
}
}
Sketch skCopy(const Sketch& s, const std::vector<int>& ids) {
    Sketch out;
    std::set<int> points, curves;
    for (int id : ids) {
        if (skIsRef(s, id)) continue; // the model's, not the sketch's
        if (const SkEntity* e = findEntity(s, id)) {
            curves.insert(id);
            for (int p : skCurvePoints(*e)) points.insert(p);
        } else if (findPoint(s, id)) points.insert(id);
    }
    for (const SkPoint& p : s.points) if (points.count(p.id)) out.points.push_back(p);
    for (const SkEntity& e : s.entities) {
        if (!curves.count(e.id)) continue;
        SkEntity k = e;
        // An equation curve following a point left behind keeps its place, measured from the origin instead.
        if (auto at = k.eqParams.find("at"); at != k.eqParams.end() && !points.count(std::atoi(at->second.c_str()))) {
            if (const SkPoint* p = findPoint(s, std::atoi(at->second.c_str()))) { k.eqParams["ox"] = shiftedExpr(k.eqParams["ox"], p->x); k.eqParams["oy"] = shiftedExpr(k.eqParams["oy"], p->y); }
            k.eqParams.erase("at");
        }
        out.entities.push_back(k);
    }
    auto in = [&](int id) { return id == 0 || points.count(id) || curves.count(id); };
    for (SkConstraint c : s.constraints) {
        if (c.type == ConType::Symmetric && in(c.axis)) { // the pairs copied whole
            if (!skConstraintLoses(c, [&](int id) { return !in(id); })) out.constraints.push_back(c);
            continue;
        }
        if (!in(c.a) || !in(c.b) || !in(c.axis)) continue;
        if (c.type == ConType::OffsetEnd && !in((int)c.value2)) continue;
        if (!std::all_of(c.path.begin(), c.path.end(), in)) continue;
        out.constraints.push_back(c);
    }
    auto all = [&](const std::vector<int>& list) { for (int id : list) if (!in(id)) return false; return true; };
    for (const SkPolygon& p : s.polygons)
        if (in(p.center) && in(p.circle) && all(p.points) && all(p.lines)) out.polygons.push_back(p);
    for (const SkOffset& o : s.offsets)
        if (all(o.sources) && all(o.curves) && all(o.curves2)) out.offsets.push_back(o);
    for (SkPattern p : s.patterns) {
        if (!all(p.sources) || !all(p.points) || !all(p.curves)) continue;
        if (p.circular && !in(p.dir)) continue; // its center stayed behind: the copies go as plain curves
        if (s.space && ((p.dir && !in(p.dir) && !(p.kind == kSkCurve && skPathOf(out, p.dir))) || (p.two && p.dir2 && !in(p.dir2)))) continue; // no angle to keep a line's direction by
        for (const bool second : {false, true}) { // a spread or percentage of a line that stays behind is a plain spacing from now on
            if (!in(second ? p.dir2 : p.dir)) skBakePatternStep(s, p, second);
        }
        if (!p.circular && !in(p.dir) && !(p.kind == kSkCurve && skPathOf(out, p.dir))) { // its line stayed behind: it keeps the line's direction
            if (const SkEntity* e = findEntity(s, p.dir))
                if (const SkPoint* a = findPoint(s, e->p0)) if (const SkPoint* b = findPoint(s, e->p1)) { p.angle = std::atan2(b->y - a->y, b->x - a->x) * 180 / kPi; p.angleExpr.clear(); }
            p.dir = 0;
        }
        if (!in(p.dir2)) {
            if (const SkEntity* e = findEntity(s, p.dir2))
                if (const SkPoint* a = findPoint(s, e->p0)) if (const SkPoint* b = findPoint(s, e->p1)) { p.angle2 = std::atan2(b->y - a->y, b->x - a->x) * 180 / kPi; p.angle2Expr.clear(); }
            p.dir2 = 0;
        }
        out.patterns.push_back(p);
    }
    return out;
}
std::vector<int> skPaste(Sketch& s, const Sketch& clip, double dx, double dy) {
    std::map<int, int> to;
    auto map = [&](int id) { if (!id) return 0; auto it = to.find(id); return it == to.end() ? 0 : it->second; };
    auto mapAll = [&](std::vector<int>& list) { for (int& id : list) id = map(id); };
    for (const SkPoint& p : clip.points) to[p.id] = s.nextId++;
    for (const SkEntity& e : clip.entities) to[e.id] = s.nextId++;
    for (const SkConstraint& c : clip.constraints) to[c.id] = s.nextId++;
    std::set<int> onCurves;
    for (SkPoint p : clip.points) { p.id = map(p.id); p.x += dx; p.y += dy; s.points.push_back(p); }
    std::vector<int> selected;
    for (SkEntity e : clip.entities) {
        for (int p : skCurvePoints(e)) onCurves.insert(p);
        e.id = map(e.id); e.p0 = map(e.p0); e.p1 = map(e.p1); e.p2 = map(e.p2);
        mapAll(e.ctrl);
        if (e.type == SkType::Equation) {
            if (auto at = e.eqParams.find("at"); at != e.eqParams.end()) at->second = std::to_string(map(std::atoi(at->second.c_str())));
            else { e.eqParams["ox"] = shiftedExpr(e.eqParams["ox"], dx); e.eqParams["oy"] = shiftedExpr(e.eqParams["oy"], dy); }
            for (size_t k = 0; k + 1 < e.eqSamples.size(); k += 2) { e.eqSamples[k] += dx; e.eqSamples[k + 1] += dy; }
        }
        selected.push_back(e.id);
        s.entities.push_back(e);
    }
    for (const SkPoint& p : clip.points) if (!onCurves.count(p.id)) selected.push_back(map(p.id));
    for (SkConstraint c : clip.constraints) {
        c.id = map(c.id); c.a = map(c.a); c.b = map(c.b); c.axis = map(c.axis);
        mapAll(c.path);
        for (SkMirrorPair& m : c.pairs) { m.a = map(m.a); m.b = map(m.b); }
        if (c.type == ConType::OffsetEnd) c.value2 = map((int)c.value2);
        if (skIsFix(c.type)) { c.value += dx; c.value2 += dy; }
        s.constraints.push_back(c);
    }
    for (SkPolygon p : clip.polygons) { p.id = s.nextId++; p.center = map(p.center); p.circle = map(p.circle); mapAll(p.points); mapAll(p.lines); s.polygons.push_back(p); }
    for (SkOffset o : clip.offsets) {
        o.id = s.nextId++; mapAll(o.sources); mapAll(o.curves); mapAll(o.curves2);
        if (o.dim > 0) o.dim = map(o.dim) ? map(o.dim) : -1; // a free distance stays free
        s.offsets.push_back(o);
    }
    for (SkPattern p : clip.patterns) { p.id = s.nextId++; p.dir = map(p.dir); p.dir2 = map(p.dir2); p.ref = map(p.ref); mapAll(p.targets); mapAll(p.sources); mapAll(p.points); mapAll(p.curves); s.patterns.push_back(p); }
    return selected;
}
int skSmartDimension(Sketch& s, const std::vector<int>& selected) {
    auto dist =[&](int a, int b) { const SkPoint* p = findPoint(s, a); const SkPoint* q = findPoint(s, b); return p && q ? std::hypot(p->x - q->x, p->y - q->y) : 0.0; };
    if (selected.size() == 1) {
        const SkEntity* e = findEntity(s, selected[0]);
        if (!e) return 0;
        if (e->type == SkType::Line) return skAddConstraint(s, ConType::Distance, e->p0, e->p1, dist(e->p0, e->p1));
        if (skIsFreeCurve(e->type)) return 0; // it has no single size: its points do
        if (e->type == SkType::Ellipse && skIsRef(s, e->id)) return 0; // only the model sizes it
        if (e->type == SkType::Circle) { // a whole circle reads as a diameter, as SolidWorks does; the box switches it to a radius
            const int id = skAddConstraint(s, ConType::Radius, e->id, 0, 2 * e->r);
            for (SkConstraint& c : s.constraints) if (c.id == id) c.diameter = true;
            return id;
        }
        return skAddConstraint(s, ConType::Radius, e->id, 0, e->r); // on an ellipse, the axis without a point: the other is its two points' distance
    }
    auto angleOf = [&](int lineA, int lineB) {
        const SkEntity* a = findEntity(s, lineA); const SkEntity* b = findEntity(s, lineB);
        double ax = findPoint(s, a->p1)->x - findPoint(s, a->p0)->x, ay = findPoint(s, a->p1)->y - findPoint(s, a->p0)->y;
        double bx = findPoint(s, b->p1)->x - findPoint(s, b->p0)->x, by = findPoint(s, b->p1)->y - findPoint(s, b->p0)->y;
        return std::atan2(ax * by - ay * bx, ax * bx + ay * by) * 180 / kPi;
    };
    // Angles are kept positive: a clockwise one says so in angleRays instead of by its sign.
    auto addAngle = [&](int lineA, int lineB, double angle) {
        const int id = skAddConstraint(s, ConType::Angle, lineA, lineB, std::abs(angle));
        if (angle < 0) for (SkConstraint& c : s.constraints) if (c.id == id) c.angleRays = kAngleCw;
        return id;
    };
    if (selected.size() == 3) { // an angle needs lines to measure between, so these two are drawn as construction
        for (int id : selected) if (!findPoint(s, id)) return 0;
        int first = skAddLine(s, selected[0], selected[1]), second = skAddLine(s, selected[0], selected[2]);
        for (SkEntity& e : s.entities) if (e.id == first || e.id == second) e.construction = true;
        return addAngle(first, second, angleOf(first, second));
    }
    if (selected.size() != 2) return 0;
    // A circle or arc stands in for its center.
    auto asPoint = [&](int id) {
        if (findPoint(s, id)) return id;
        const SkEntity* e = findEntity(s, id);
        return e && (e->type == SkType::Circle || e->type == SkType::Arc) ? e->p0 : 0;
    };
    auto isLine = [&](int id) { const SkEntity* e = findEntity(s, id); return e && e->type == SkType::Line; };
    auto pointToLine = [&](int point, int line) {
        const SkEntity* l = findEntity(s, line);
        const SkPoint* p = findPoint(s, point); const SkPoint* a = findPoint(s, l->p0); const SkPoint* b = findPoint(s, l->p1);
        const double len = std::max(std::hypot(b->x - a->x, b->y - a->y), 1e-12);
        return skAddConstraint(s, ConType::PointLineDistance, point, line, std::abs((p->x - a->x) * (b->y - a->y) - (p->y - a->y) * (b->x - a->x)) / len);
    };
    if (isLine(selected[0]) && isLine(selected[1])) {
        if (selected[0] == selected[1]) return 0;
        const double angle = angleOf(selected[0], selected[1]);
        if (std::abs(std::sin(angle * kPi / 180)) < 1e-6) return pointToLine(findEntity(s, selected[0])->p0, selected[1]);
        return addAngle(selected[0], selected[1], angle);
    }
    // A circle or arc stays itself, so the distance can run from its center or its rim (arcCond). Picked by its rim, against
    // a point or a line it starts at the nearest rim; against another circle at the centers, unless they share one.
    auto withRing = [&](ConType type, int a, int b, int cond) {
        SkConstraint c; c.id = s.nextId++; c.type = type; c.a = a; c.b = b; c.arcCond = cond;
        c.value = skMeasureDistance(s, c);
        if (c.value < 1e-9 && cond == 1) { c.arcCond = 0; c.value = skMeasureDistance(s, c); } // the rim touches or crosses it: from the center
        if (c.value < 1e-9) return 0;
        s.constraints.push_back(c);
        return c.id;
    };
    if (isLine(selected[1]) && skIsRing(s, selected[0])) return withRing(ConType::PointLineDistance, selected[0], selected[1], 1);
    if (isLine(selected[0]) && skIsRing(s, selected[1])) return withRing(ConType::PointLineDistance, selected[1], selected[0], 1);
    if (isLine(selected[1]) && asPoint(selected[0])) return pointToLine(asPoint(selected[0]), selected[1]);
    if (isLine(selected[0]) && asPoint(selected[1])) return pointToLine(asPoint(selected[1]), selected[0]);
    const int pa = asPoint(selected[0]), pb = asPoint(selected[1]);
    if (!pa || !pb || selected[0] == selected[1]) return 0;
    if (!skIsRing(s, selected[0]) && !skIsRing(s, selected[1])) return pa != pb ? skAddConstraint(s, ConType::Distance, pa, pb, dist(pa, pb)) : 0;
    if (!skIsRing(s, selected[0]) || !skIsRing(s, selected[1])) return withRing(ConType::Distance, selected[0], selected[1], 1); // a point and a rim
    SkConstraint c; c.id = s.nextId++; c.type = ConType::Distance; c.a = selected[0]; c.b = selected[1];
    c.arcCond = pa == pb ? 1 : 0;
    c.value = skMeasureDistance(s, c);
    if (c.value < 1e-9) return 0; // touching or overlapping rims: no gap to size
    s.constraints.push_back(c);
    return c.id;
}
int skCenterOf(const Sketch& s, int id) {
    if (findPoint(s, id)) return id;
    const SkEntity* e = findEntity(s, id);
    return e && (e->type == SkType::Circle || e->type == SkType::Arc) ? e->p0 : 0;
}
bool skIsRing(const Sketch& s, int id) {
    const SkEntity* e = findEntity(s, id);
    return e && (e->type == SkType::Circle || e->type == SkType::Arc);
}
// A circle or arc against a line (PointLineDistance with the curve as a): the center's distance to it, less or plus the radius.
static bool ringToLine(const Sketch& s, const SkConstraint& c, double& t, double& r, double& cu, double& cv, double& nu, double& nv) {
    const SkPoint* center = findPoint(s, skCenterOf(s, c.a));
    const SkEntity* l = findEntity(s, c.b);
    const SkPoint* a = l && l->type == SkType::Line ? findPoint(s, l->p0) : nullptr; const SkPoint* b = l && l->type == SkType::Line ? findPoint(s, l->p1) : nullptr;
    if (!center || !a || !b) return false;
    const double dx = b->x - a->x, dy = b->y - a->y, len = std::max(std::hypot(dx, dy), 1e-12);
    const double side = ((center->x - a->x) * dy - (center->y - a->y) * dx) / len;
    nu = dy / len; nv = -dx / len; // from the line toward the center
    if (side < 0) { nu = -nu; nv = -nv; }
    t = std::abs(side); r = skIsRing(s, c.a) ? findEntity(s, c.a)->r : 0; cu = center->x; cv = center->y;
    return true;
}
bool skDistanceEnds(const Sketch& s, const SkConstraint& c, double dirU, double dirV, double& au, double& av, double& bu, double& bv) {
    if (c.type == ConType::PointLineDistance) {
        double t, r, cu, cv, nu, nv;
        if (!ringToLine(s, c, t, r, cu, cv, nu, nv)) return false;
        const double rim = !skIsRing(s, c.a) || !c.arcCond ? 0 : c.arcCond == 1 ? -r : r; // nearest rim faces the line
        au = cu + nu * rim; av = cv + nv * rim;
        bu = cu - nu * t; bv = cv - nv * t;
        return true;
    }
    const SkPoint* ca = findPoint(s, skCenterOf(s, c.a)); const SkPoint* cb = findPoint(s, skCenterOf(s, c.b));
    if (!ca || !cb) return false;
    au = ca->x; av = ca->y; bu = cb->x; bv = cb->y;
    const bool ringA = skIsRing(s, c.a), ringB = skIsRing(s, c.b);
    if (c.type != ConType::Distance || !c.arcCond || (!ringA && !ringB)) return true;
    const double ra = ringA ? findEntity(s, c.a)->r : 0, rb = ringB ? findEntity(s, c.b)->r : 0;
    const double d = std::hypot(bu - au, bv - av);
    double ux = dirU, uy = dirV;
    if (d > 1e-9) { ux = (bu - au) / d; uy = (bv - av) / d; }
    else { const double l = std::hypot(ux, uy); if (l > 1e-12) { ux /= l; uy /= l; } else { ux = 1; uy = 0; } }
    if (c.arcCond == 2) { au -= ux * ra; av -= uy * ra; bu += ux * rb; bv += uy * rb; return true; } // far sides
    if (d < std::max(ra, rb)) { // one inside the other: both rims on the side away from the bigger one's center
        if (d > 1e-9 && ra < rb) { ux = -ux; uy = -uy; } // from the bigger center toward the smaller
        au += ux * ra; av += uy * ra; bu += ux * rb; bv += uy * rb;
        return true;
    }
    au += ux * ra; av += uy * ra; bu -= ux * rb; bv -= uy * rb; // facing rims
    return true;
}
// The same sums as the solver's, so a new dimension holds the sketch where it is. Overlapping rims come out negative.
double skMeasureDistance(const Sketch& s, const SkConstraint& c) {
    if (c.type == ConType::PointLineDistance) {
        double t, r, cu, cv, nu, nv;
        if (!ringToLine(s, c, t, r, cu, cv, nu, nv)) return 0;
        return !c.arcCond ? t : c.arcCond == 1 ? t - r : t + r;
    }
    const SkPoint* ca = findPoint(s, skCenterOf(s, c.a)); const SkPoint* cb = findPoint(s, skCenterOf(s, c.b));
    if (!ca || !cb) return 0;
    const double d = std::hypot(cb->x - ca->x, cb->y - ca->y);
    const bool ringA = skIsRing(s, c.a), ringB = skIsRing(s, c.b);
    if (!c.arcCond || (!ringA && !ringB)) return d;
    const double ra = ringA ? findEntity(s, c.a)->r : 0, rb = ringB ? findEntity(s, c.b)->r : 0;
    return c.arcCond == 2 ? d + ra + rb : d < std::max(ra, rb) ? std::abs(ra - rb) - d : d - ra - rb;
}
std::string uniqueSketchId(Part& part) {
    for (;;) { std::string id = "sketch" + std::to_string(++part.idCounters["sketch"]); if (!findSketch(part, id)) return id; }
}
std::string uniqueFeatureId(Part& part, const std::string& base) {
    for (;;) { std::string id = base + std::to_string(++part.idCounters[base]); if (!findFeature(part, id)) return id; }
}
void deleteFeature(Part& part, const std::string& id) {
    for (size_t i = 0; i < part.features.size(); ++i) if (part.features[i].id == id && part.rollback > (int)i) --part.rollback; // the bar stays under the same features
    part.features.erase(std::remove_if(part.features.begin(), part.features.end(), [&](const Feature& f) { return f.id == id; }), part.features.end());
}

const Sketch* findSketch(const Part& part, const std::string& id) { for (const Sketch& s : part.sketches) if (s.id == id) return &s; return nullptr; }
const SkPoint* findPoint(const Sketch& s, int id) { for (const SkPoint& p : s.points) if (p.id == id) return &p; return nullptr; }
const SkEntity* findEntity(const Sketch& s, int id) { for (const SkEntity& e : s.entities) if (e.id == id) return &e; return nullptr; }

// whole: the sketch with its pattern copies, when relations or a drag reach them; s is then without.
static SolveResult solveCore(Sketch& s, const SkDrag* drag, const Sketch* whole = nullptr) {
    SolveResult out;
    System sys(s, drag, whole);
    std::vector<double> x = sys.x;
    std::vector<double> start;
    sys.residuals(x, start, nullptr);
    const bool wasSolved = normOf(start) < 1e-7;
    // A drag pulls first, then the true constraints get the last word, so they always win.
    if (drag && sys.pointIndex.count(drag->point)) {
        int idx = sys.pointIndex.at(drag->point);
        std::vector<std::pair<int, double>> pulls = {{idx, drag->x}, {idx + 1, drag->y}};
        if (s.space) pulls.push_back({idx + 2, drag->z});
        for (const SkPull& p : drag->more)
            if (p.point != drag->point && sys.pointIndex.count(p.point)) { const int k = sys.pointIndex.at(p.point); pulls.push_back({k, p.x}); pulls.push_back({k + 1, p.y}); if (s.space) pulls.push_back({k + 2, p.z}); }
        if (drag->hold && sys.pointIndex.count(drag->hold)) { const int h = sys.pointIndex.at(drag->hold); pulls.push_back({h, x[h]}); pulls.push_back({h + 1, x[h + 1]}); if (s.space) pulls.push_back({h + 2, x[h + 2]}); }
        iterate(sys, x, pulls);
    } else if (drag && !s.space && sys.copies.count(drag->point)) { // in space a copy goes where its source does
        std::vector<SkPull> to = {{drag->point, drag->x, drag->y}};
        for (const SkPull& p : drag->more) if (p.point != drag->point && sys.copies.count(p.point)) to.push_back(p);
        iterate(sys, x, {}, to);
    }
    iterate(sys, x, {});
    std::vector<double> r;
    std::vector<int> owner;
    sys.residuals(x, r, &owner);
    out.residual = normOf(r);
    out.ok = out.residual < 1e-7;
    for (size_t i = 0; i < r.size(); ++i)
        if (std::abs(r[i]) > 1e-7 && owner[i] && std::find(out.conflicting.begin(), out.conflicting.end(), owner[i]) == out.conflicting.end())
            out.conflicting.push_back(owner[i]);
    std::vector<double> J;
    sys.jacobian(x, (int)r.size(), J);
    out.dof = (int)x.size() - (r.empty() ? 0 : rankOf(J, (int)r.size(), (int)x.size()));
    // Redundant: a constraint whose equations, taken in order, add nothing the ones before already fix. Each row is
    // reduced against what came before (Gram-Schmidt); one that vanishes is said again. A row that was flat to begin
    // with (a distance at zero has no slope there) proves nothing, so it doesn't count.
    // The basis is kept sparse: a row only meets the basis vectors sharing one of its unknowns, and the others are
    // orthogonal to it already, so skipping them changes nothing. Separate parts of a sketch never touch.
    // The same basis says what can still move: an unknown is held exactly when it lies in the span of the constraints'
    // rows (the test the dof count makes), so a point is fixed when both its x and y do.
    {
        const int n = (int)x.size();
        struct Sparse { std::vector<int> at; std::vector<double> val; };
        std::vector<Sparse> basis;
        std::vector<std::vector<int>> basisAt(n); // per unknown: the basis vectors using it
        std::vector<double> row(n, 0.0);
        std::vector<int> mark(n, -1), seenB;
        std::map<int, bool> said; // constraint -> one of its rows was already said
        for (size_t i = 0; i < r.size(); ++i) {
            std::vector<int> support;
            double before = 0;
            for (int k = 0; k < n; ++k) {
                const double v = J[i * n + k];
                if (v == 0) continue;
                row[k] = v; mark[k] = (int)i; support.push_back(k);
                before += v * v;
            }
            before = std::sqrt(before);
            if (before < 1e-9) { for (int k : support) row[k] = 0; continue; }
            for (int pass = 0; pass < 2; ++pass) { // twice, for accuracy
                std::vector<int> near;
                seenB.assign(basis.size(), 0);
                for (int k : support) for (int b : basisAt[k]) if (!seenB[b]) { seenB[b] = 1; near.push_back(b); }
                std::sort(near.begin(), near.end()); // in the order they were made, as the full sweep did
                for (int b : near) {
                    const Sparse& B = basis[b];
                    double d = 0;
                    for (size_t t = 0; t < B.at.size(); ++t) d += row[B.at[t]] * B.val[t];
                    if (d == 0) continue;
                    for (size_t t = 0; t < B.at.size(); ++t) {
                        const int k = B.at[t];
                        if (mark[k] != (int)i) { mark[k] = (int)i; support.push_back(k); }
                        row[k] -= d * B.val[t];
                    }
                }
            }
            double after = 0;
            for (int k : support) after += row[k] * row[k];
            after = std::sqrt(after);
            // In 3D a relation's several equations often share something with others' (a fillet's second tangency), so
            // there only one that adds nothing at all is redundant.
            if (after < 1e-6 * before) { if (owner[i]) said.try_emplace(owner[i], true); }
            else {
                if (s.space && owner[i]) said[owner[i]] = false;
                Sparse B;
                std::sort(support.begin(), support.end());
                for (int k : support) if (row[k] != 0) { B.at.push_back(k); B.val.push_back(row[k] / after); basisAt[k].push_back((int)basis.size()); }
                basis.push_back(std::move(B));
            }
            for (int k : support) row[k] = 0;
        }
        for (const auto& [id, yes] : said)
            if (yes && std::find(out.conflicting.begin(), out.conflicting.end(), id) == out.conflicting.end()) out.redundant.push_back(id);
        std::vector<double> held(n, 0.0); // how much of each unknown the rows' span holds: 1 when fully
        for (const Sparse& B : basis) for (size_t t = 0; t < B.at.size(); ++t) held[B.at[t]] += B.val[t] * B.val[t];
        auto loose = [&](int k) { return held[k] < 1 - 1e-6; };
        for (const auto& [id, k] : sys.pointIndex) if (loose(k) || loose(k + 1) || (s.space && loose(k + 2))) out.free.push_back(id);
        for (const auto& [id, k] : sys.radiusIndex) if (loose(k)) out.free.push_back(id);
        for (const System::Loose& f : sys.loose) if (loose(f.at)) out.free.push_back(s.patterns[f.pattern].id); // its copies can slide
        std::sort(out.free.begin(), out.free.end());
    }
    // A failed solve leaves the sketch as it was. So does a drag that would break a sketch that solved: it stops where
    // the constraints stop it. A sketch already in conflict can still be dragged, to help pull it apart.
    if (out.ok || (drag && !wasSolved)) {
        int i = 0;
        for (SkPoint& p : s.points) { p.x = x[i++]; p.y = x[i++]; if (s.space) p.z = x[i++]; }
        for (SkEntity& e : s.entities) if (skHasRadius(e.type)) e.r = x[i++];
        for (const System::Loose& f : sys.loose) {
            SkPattern& p = s.patterns[f.pattern];
            const bool second = f.what > 2;
            if (f.what == 2 || f.what == 5) { (second ? p.angle2 : p.angle) = x[f.at] * 180 / kPi; continue; }
            (second ? p.spacing2 : p.spacing) = std::abs(x[f.at]); // a spacing stays positive: past zero, it turns round instead
            if (x[f.at] < 0) { bool& flip = second ? p.flip2 : p.flip; flip = !flip; }
        }
        for (const auto& [index, place] : sys.offsetUnknowns) { // the curves are at this distance now: rebuilding needn't move them
            SkOffset& o = s.offsets[index];
            const double d = x[place];
            for (SkConstraint& c : s.constraints)
                if (c.type == ConType::OffsetCurve) if (auto it = sys.offsetAt.find(c.a); it != sys.offsetAt.end() && it->second == place) c.value = (c.value < 0 ? -1 : 1) * d;
            if (d < 0) o.flip = !o.flip; // past zero it went to the other side, as a pattern's spacing does
            o.value = std::abs(d);
            o.builtValue = o.value; o.builtFlip = o.flip != o.negative;
        }
    } else if (drag && wasSolved) return solveCore(s, nullptr, whole); // stopped: the sketch is as it was, and still solves
    return out;
}
// Texts' letters are placed from their guide, not solved: the solver works on the sketch without them, which keeps a
// long string from slowing it or counting as freedom, and then the letters follow wherever the guide went. Pattern
// copies likewise follow their sources.
// Driven dimensions take the values the sketch now has: the solver's own residual says how far each is off, so the
// sums stay the same as a driving dimension's. An angle is read straight from its lines, keeping its sense and the
// half turn nearest its last value.
void skUpdateDriven(Sketch& s) {
    bool any = false;
    for (const SkConstraint& c : s.constraints) any = any || c.driven;
    if (!any) return;
    System sys(s, nullptr);
    sys.measuring = true;
    std::vector<double> r;
    std::vector<int> owner;
    sys.residuals(sys.x, r, &owner);
    for (SkConstraint& c : s.constraints) {
        if (!c.driven) continue;
        if (c.type == ConType::Angle) {
            const SkEntity* a = findEntity(s, c.a); const SkEntity* b = findEntity(s, c.b);
            if (!a || !b || a->type != SkType::Line || b->type != SkType::Line) continue;
            const SkPoint* a0 = findPoint(s, a->p0); const SkPoint* a1 = findPoint(s, a->p1); const SkPoint* b0 = findPoint(s, b->p0); const SkPoint* b1 = findPoint(s, b->p1);
            if (!a0 || !a1 || !b0 || !b1) continue;
            const double ax = a1->x - a0->x, ay = a1->y - a0->y, bx = b1->x - b0->x, by = b1->y - b0->y;
            if (s.space) {
                const gp_XYZ u(ax, ay, a1->z - a0->z), w(bx, by, b1->z - b0->z);
                const double side = ((c.angleRays & kAngleNegA) != 0) != ((c.angleRays & kAngleNegB) != 0) ? -1 : 1;
                c.value = std::atan2(u.Crossed(w).Modulus(), side * u.Dot(w)) * 180 / kPi;
                continue;
            }
            const double theta = std::atan2(ax * by - ay * bx, ax * bx + ay * by) * 180 / kPi;
            const double was = c.angleRays & kAngleCw ? -c.value : c.value;
            const double now = theta + 180 * std::round((was - theta) / 180); // the solver holds an angle up to a half turn
            c.value = std::abs(c.angleRays & kAngleCw ? -now : now);
            continue;
        }
        for (size_t k = 0; k < owner.size(); ++k)
            if (owner[k] == c.id) {
                const bool halved = c.diameter && (c.type == ConType::Radius || c.type == ConType::PointLineDistance);
                c.value += halved ? 2 * r[k] : r[k];
                break;
            }
    }
}
static SolveResult solveSketchInner(Sketch& s, const SkDrag* drag);
SolveResult solveSketch(Sketch& s, const SkDrag* drag) {
    SolveResult out = solveSketchInner(s, drag);
    skUpdateDriven(s);
    return out;
}
static SolveResult solveSketchInner(Sketch& s, const SkDrag* drag) {
    if (s.texts.empty() && s.patterns.empty()) return solveCore(s, drag);
    for (const SkPattern& p : s.patterns) if (p.keys.empty() && !p.points.empty()) { skApplyPatterns(s); break; } // just loaded
    std::set<int> letters, copies;
    for (const SkText& t : s.texts) { letters.insert(t.points.begin(), t.points.end()); letters.insert(t.curves.begin(), t.curves.end()); }
    for (const SkPattern& p : s.patterns) { copies.insert(p.points.begin(), p.points.end()); copies.insert(p.curves.begin(), p.curves.end()); }
    // The copies take part only when something reaches them: a relation, a curve drawn from one, a drag, a freed spacing.
    bool tied = false, offsets = false;
    auto reach = [&](int id) {
        if (!copies.count(id)) return;
        tied = true;
        const SkPattern* p = skPatternOf(s, id);
        offsets = offsets || !p || !System::exactCopies(s, *p);
    };
    for (const SkConstraint& c : s.constraints) for (int id : skConstraintIds(c)) reach(id);
    for (const SkEntity& e : s.entities) if (!copies.count(e.id)) for (int p : skCurvePoints(e)) reach(p);
    if (drag) reach(drag->point);
    for (const SkPattern& p : s.patterns) tied = tied || (p.off & ~((1 << 0) | (1 << 3)));
    auto ofLetters = [&](const SkConstraint& c) { return letters.count(c.a) || letters.count(c.b) || letters.count(c.axis); };
    const Sketch before = s;
    SolveResult out;
    for (int pass = 0;; ++pass) {
        Sketch work = s;
        work.texts.clear();
        if (!tied) work.patterns.clear();
        work.points.erase(std::remove_if(work.points.begin(), work.points.end(), [&](const SkPoint& p) { return letters.count(p.id) || copies.count(p.id); }), work.points.end());
        work.entities.erase(std::remove_if(work.entities.begin(), work.entities.end(), [&](const SkEntity& e) { return letters.count(e.id) || copies.count(e.id); }), work.entities.end());
        work.constraints.erase(std::remove_if(work.constraints.begin(), work.constraints.end(), ofLetters), work.constraints.end());
        out = solveCore(work, drag && !letters.count(drag->point) && !pass ? drag : nullptr, tied ? &s : nullptr);
        std::map<int, const SkPoint*> moved;
        for (const SkPoint& p : work.points) moved[p.id] = &p;
        for (SkPoint& p : s.points) if (auto it = moved.find(p.id); it != moved.end()) { p.x = it->second->x; p.y = it->second->y; p.z = it->second->z; }
        std::map<int, double> radii;
        for (const SkEntity& e : work.entities) radii[e.id] = e.r;
        for (SkEntity& e : s.entities) if (auto it = radii.find(e.id); it != radii.end()) e.r = it->second;
        s.offsets = work.offsets; // their solved distances, and the Offset relations' values that go with them
        std::map<int, double> offsetValues;
        for (const SkConstraint& c : work.constraints) if (c.type == ConType::OffsetCurve) offsetValues[c.id] = c.value;
        for (SkConstraint& c : s.constraints) if (auto it = offsetValues.find(c.id); it != offsetValues.end()) c.value = it->second;
        for (size_t i = 0; tied && i < s.patterns.size(); ++i) {
            SkPattern& p = s.patterns[i];
            const SkPattern& w = work.patterns[i];
            p.spacing = w.spacing; p.angle = w.angle; p.flip = w.flip; p.spacing2 = w.spacing2; p.angle2 = w.angle2; p.flip2 = w.flip2;
        }
        skApplyTexts(s);
        skApplyPatterns(s);
        if (!offsets || !out.ok) break;
        // A pattern along a curve or by points moves its copies by more than their sources' move: solve again from there.
        Sketch now = s;
        now.constraints.erase(std::remove_if(now.constraints.begin(), now.constraints.end(), ofLetters), now.constraints.end());
        System all(now, nullptr);
        std::vector<double> r;
        std::vector<int> owner;
        all.residuals(all.x, r, &owner);
        if (normOf(r) < 1e-7) break;
        if (pass < 12) continue;
        s = before;
        out.ok = false;
        for (size_t k = 0; k < r.size(); ++k)
            if (std::abs(r[k]) > 1e-7 && owner[k] && std::find(out.conflicting.begin(), out.conflicting.end(), owner[k]) == out.conflicting.end()) out.conflicting.push_back(owner[k]);
        break;
    }
    return out;
}
namespace {
void planeAxes(const Sketch& s, gp_Dir& X, gp_Dir& Y, gp_Dir& N, gp_XYZ& base) {
    base = gp_XYZ(0, 0, 0);
    if (s.plane == 3) {
        X = gp_Dir(s.xdir[0], s.xdir[1], s.xdir[2]);
        Y = gp_Dir(s.ydir[0], s.ydir[1], s.ydir[2]);
        N = X.Crossed(Y);
        base = gp_XYZ(s.origin[0], s.origin[1], s.origin[2]);
    }
    else if (s.plane == 1) { X = gp_Dir(1, 0, 0); Y = gp_Dir(0, 0, 1); N = gp_Dir(0, -1, 0); }
    else if (s.plane == 2) { X = gp_Dir(0, 1, 0); Y = gp_Dir(0, 0, 1); N = gp_Dir(1, 0, 0); }
    else { X = gp_Dir(1, 0, 0); Y = gp_Dir(0, 1, 0); N = gp_Dir(0, 0, 1); }
}

// Where a sketch curve passes a point, as a position along it: 0 to 1 on a line, or the angle
// past the start on a circle or arc. False if the point isn't on the drawn part of the curve.
bool paramOn(const Sketch& s, const SkEntity& e, double x, double y, double& t) {
    const SkPoint* a = findPoint(s, e.p0);
    if (e.type == SkType::Line) {
        const SkPoint* b = findPoint(s, e.p1);
        double dx = b->x - a->x, dy = b->y - a->y, l = dx * dx + dy * dy;
        if (l < 1e-18) return false;
        t = ((x - a->x) * dx + (y - a->y) * dy) / l;
        return t >= -1e-9 && t <= 1 + 1e-9;
    }
    double angle = std::atan2(y - a->y, x - a->x);
    if (e.type == SkType::Circle) { t = angle < 0 ? angle + 2 * kPi : angle; return true; }
    const SkPoint* p = findPoint(s, e.p1); const SkPoint* q = findPoint(s, e.p2);
    double start = std::atan2(p->y - a->y, p->x - a->x), span = std::atan2(q->y - a->y, q->x - a->x) - start;
    if (span <= 0) span += 2 * kPi;
    t = angle - start;
    if (t < 0) t += 2 * kPi;
    if (t > span + 1e-9 && t > 2 * kPi - 1e-9) t = 0; // the start itself, reported a full turn away
    return t <= span + 1e-9;
}

// Crossings of two curves as if neither ended; the caller filters to their drawn parts.
void crossings(const Sketch& s, const SkEntity& a, const SkEntity& b, std::vector<std::pair<double, double>>& out) {
    const SkPoint* a0 = findPoint(s, a.p0); const SkPoint* b0 = findPoint(s, b.p0);
    if (a.type == SkType::Line && b.type == SkType::Line) {
        const SkPoint* a1 = findPoint(s, a.p1); const SkPoint* b1 = findPoint(s, b.p1);
        double dx = a1->x - a0->x, dy = a1->y - a0->y, ex = b1->x - b0->x, ey = b1->y - b0->y, den = dx * ey - dy * ex;
        if (std::abs(den) < 1e-12) return; // parallel
        double t = ((b0->x - a0->x) * ey - (b0->y - a0->y) * ex) / den;
        out.push_back({a0->x + dx * t, a0->y + dy * t});
    } else if (a.type == SkType::Line || b.type == SkType::Line) {
        const SkEntity& line = a.type == SkType::Line ? a : b;
        const SkEntity& round = a.type == SkType::Line ? b : a;
        const SkPoint* l0 = findPoint(s, line.p0); const SkPoint* l1 = findPoint(s, line.p1); const SkPoint* c = findPoint(s, round.p0);
        double dx = l1->x - l0->x, dy = l1->y - l0->y, len = std::hypot(dx, dy);
        if (len < 1e-12) return;
        dx /= len; dy /= len;
        double along = (c->x - l0->x) * dx + (c->y - l0->y) * dy;
        double px = l0->x + dx * along, py = l0->y + dy * along, d = std::hypot(c->x - px, c->y - py);
        if (d > round.r + 1e-12) return;
        double h = std::sqrt(std::max(0.0, round.r * round.r - d * d));
        out.push_back({px + dx * h, py + dy * h});
        if (h > 1e-12) out.push_back({px - dx * h, py - dy * h});
    } else {
        double dx = b0->x - a0->x, dy = b0->y - a0->y, d = std::hypot(dx, dy);
        if (d < 1e-12 || d > a.r + b.r + 1e-12 || d < std::abs(a.r - b.r) - 1e-12) return;
        double along = (d * d + a.r * a.r - b.r * b.r) / (2 * d), h = std::sqrt(std::max(0.0, a.r * a.r - along * along));
        double mx = a0->x + dx / d * along, my = a0->y + dy / d * along;
        out.push_back({mx - dy / d * h, my + dx / d * h});
        if (h > 1e-12) out.push_back({mx + dy / d * h, my - dx / d * h});
    }
}

// The control points of a Bezier's piece from t to its far end, by de Casteljau. Under 0 it runs on before its start.
std::vector<std::pair<double, double>> bezierFrom(std::vector<std::pair<double, double>> work, double t) {
    const size_t n = work.size();
    std::vector<std::pair<double, double>> far(n);
    for (size_t level = 0; level < n; ++level) {
        far[n - 1 - level] = work[n - 1 - level];
        for (size_t k = 0; k + 1 < n - level; ++k) work[k] = {work[k].first + (work[k + 1].first - work[k].first) * t, work[k].second + (work[k + 1].second - work[k].second) * t};
    }
    return far;
}
// A crossing reuses a point already there, which is what truly joins two trimmed curves.
int crossingPoint(Sketch& s, double x, double y) {
    for (const SkPoint& p : s.points) if (std::hypot(p.x - x, p.y - y) < 1e-7) return p.id;
    return skAddPoint(s, x, y);
}
} // namespace

int skCornerBlend(Sketch& s, int point, bool chamfer, double& size, int linkTo, SkCornerBlend& out, std::string* why) {
    auto fail = [&](const char* text) { if (why) *why = text; return 0; };
    auto entity = [&](int id) -> SkEntity* { for (SkEntity& e : s.entities) if (e.id == id) return &e; return nullptr; };
    out = {};
    const SkPoint* corner = findPoint(s, point);
    if (!corner || skIsRef(s, point)) return fail("Select a corner point of the sketch.");
    // The corner and points joined to it by a Coincident count as one.
    std::set<int> at = {point};
    for (const SkConstraint& c : s.constraints)
        if (c.type == ConType::Coincident && (c.a == point || c.b == point)) at.insert(c.a == point ? c.b : c.a);
    std::vector<int> lines; // the two curves meeting there
    for (const SkEntity& e : s.entities) {
        bool uses = false;
        for (int p : skCurvePoints(e)) if (at.count(p)) uses = true;
        if (!uses) continue;
        const int a = e.type == SkType::Arc ? e.p1 : e.p0, b = e.type == SkType::Arc ? e.p2 : e.p1;
        if (e.type == SkType::Circle || e.type == SkType::Ellipse || (!at.count(a) && !at.count(b))) continue; // centered or handled there: it doesn't end there
        if (e.type == SkType::Nurbs || e.type == SkType::Equation)
            return fail("Fillets and chamfers work where lines, arcs and Beziers meet: not NURBS or equation curves yet.");
        if (skIsRef(s, e.id) || at.count(a) == at.count(b) || a == b)
            return fail("Fillets and chamfers work on a corner where two curves end.");
        lines.push_back(e.id);
    }
    if (lines.size() != 2) return fail("Fillets and chamfers work on a corner where exactly two curves meet.");
    const double cx = corner->x, cy = corner->y;
    // Each curve as it leaves the corner: its position at s, s growing away from the corner, and running on past its ends
    // so the search can overshoot. Lines and arcs by length along them, Beziers by their own parameter times their length.
    using Pt = std::pair<double, double>;
    struct Leg {
        SkType type = SkType::Line;
        double ux = 0, uy = 0;                       // line: its direction
        double ox = 0, oy = 0, R = 0, a0 = 0, sg = 1; // arc: center, radius, the corner's angle, which way round it leaves
        std::vector<Pt> q;                           // Bezier: its control points from the corner
        double len = 0, cx = 0, cy = 0;
        Pt at(double s) const {
            if (type == SkType::Line) return {cx + ux * s, cy + uy * s};
            if (type == SkType::Arc) { const double a = a0 + sg * s / R; return {ox + R * std::cos(a), oy + R * std::sin(a)}; }
            std::vector<Pt> w = q;
            const double t = s / len;
            for (size_t n = w.size(); n > 1; --n)
                for (size_t k = 0; k + 1 < n; ++k) w[k] = {w[k].first + (w[k + 1].first - w[k].first) * t, w[k].second + (w[k + 1].second - w[k].second) * t};
            return w[0];
        }
        Pt dir(double s) const { // unit, away from the corner
            const double h = 1e-6 * std::max(len, 1e-3);
            const Pt a = at(s - h), b = at(s + h);
            const double l = std::max(std::hypot(b.first - a.first, b.second - a.second), 1e-300);
            return {(b.first - a.first) / l, (b.second - a.second) / l};
        }
    } leg[2];
    for (int i = 0; i < 2; ++i) {
        const SkEntity* e = findEntity(s, lines[i]);
        Leg& L = leg[i];
        L.type = e->type; L.cx = cx; L.cy = cy;
        if (e->type == SkType::Line) {
            const SkPoint* far = findPoint(s, at.count(e->p0) ? e->p1 : e->p0);
            L.len = std::hypot(far->x - cx, far->y - cy);
            if (L.len < 1e-9) return fail("A line at that corner has no length.");
            L.ux = (far->x - cx) / L.len; L.uy = (far->y - cy) / L.len;
        } else if (e->type == SkType::Arc) {
            const SkPoint* c = findPoint(s, e->p0); const SkPoint* p = findPoint(s, e->p1); const SkPoint* q = findPoint(s, e->p2);
            L.ox = c->x; L.oy = c->y; L.R = std::hypot(cx - c->x, cy - c->y);
            if (L.R < 1e-9) return fail("An arc at that corner has no radius.");
            L.a0 = std::atan2(cy - c->y, cx - c->x);
            L.sg = at.count(e->p1) ? 1 : -1; // from its start it runs counter-clockwise
            double span = std::atan2(q->y - c->y, q->x - c->x) - std::atan2(p->y - c->y, p->x - c->x);
            if (span <= 0) span += 2 * kPi;
            L.len = span * L.R;
        } else {
            std::vector<int> ids = skControlIds(*e);
            if (at.count(e->p1)) std::reverse(ids.begin(), ids.end());
            for (int id : ids) { const SkPoint* p = findPoint(s, id); L.q.push_back({p->x, p->y}); }
            L.q[0] = {cx, cy};
            std::vector<Pt> line;
            skCurvePolyline(s, *e, line);
            for (size_t k = 0; k + 1 < line.size(); ++k) L.len += std::hypot(line[k + 1].first - line[k].first, line[k + 1].second - line[k].second);
            if (L.len < 1e-9) return fail("A curve at that corner has no length.");
        }
    }
    const Pt d0 = leg[0].dir(0), d1 = leg[1].dir(0);
    const double cross = d0.first * d1.second - d0.second * d1.first, dot = std::clamp(d0.first * d1.first + d0.second * d1.second, -1.0, 1.0);
    if (std::abs(cross) < 1e-6) return fail("The two curves at that corner leave it the same way, so there's no corner to round.");
    const double half = std::acos(dot) / 2; // half the angle between them
    const double shorter = std::min(leg[0].len, leg[1].len);
    if (size <= 0) size = chamfer ? 0.25 * shorter : 0.25 * shorter * std::tan(half);
    // Where the new curve meets each one: a fillet's center is a radius in from both, toward the inside of the corner;
    // a chamfer's ends are `size` from the corner, straight.
    double sAt[2] = {0, 0};
    Pt filletCenter{0, 0};
    if (chamfer) {
        for (int i = 0; i < 2; ++i) {
            double lo = 0, hi = std::max(size * 4, leg[i].len * 1.5);
            for (int k = 0; k < 200; ++k) {
                const double mid = (lo + hi) / 2;
                const Pt p = leg[i].at(mid);
                (std::hypot(p.first - cx, p.second - cy) < size ? lo : hi) = mid;
            }
            sAt[i] = (lo + hi) / 2;
        }
    } else {
        const double side[2] = {cross > 0 ? 1.0 : -1.0, cross > 0 ? -1.0 : 1.0}; // which normal points inside
        auto center = [&](int i, double sv) {
            const Pt p = leg[i].at(sv), d = leg[i].dir(sv);
            return Pt{p.first - side[i] * d.second * size, p.second + side[i] * d.first * size};
        };
        double x[2] = {size / std::tan(half), size / std::tan(half)}; // where straight lines would meet it
        const double scale = std::max({shorter, size, 1e-6});
        bool found = false;
        for (int it = 0; it < 80 && !found; ++it) {
            const Pt a = center(0, x[0]), b = center(1, x[1]);
            const double fx = a.first - b.first, fy = a.second - b.second;
            if (std::hypot(fx, fy) < 1e-11 * scale) { found = true; break; }
            const double h = 1e-7 * scale;
            const Pt a2 = center(0, x[0] + h), b2 = center(1, x[1] + h);
            const double j00 = (a2.first - a.first) / h, j10 = (a2.second - a.second) / h; // d/dx0
            const double j01 = -(b2.first - b.first) / h, j11 = -(b2.second - b.second) / h; // d/dx1
            const double det = j00 * j11 - j01 * j10;
            if (std::abs(det) < 1e-14) break;
            double dx0 = (fx * j11 - fy * j01) / det, dx1 = (j00 * fy - j10 * fx) / det;
            const double step = std::max(std::abs(dx0), std::abs(dx1)), most = 0.5 * scale; // careful on tight bends
            if (step > most) { dx0 *= most / step; dx1 *= most / step; }
            x[0] -= dx0; x[1] -= dx1;
        }
        if (!found || x[0] <= 0 || x[1] <= 0) return fail("No arc of that radius touches both curves near that corner.");
        sAt[0] = x[0]; sAt[1] = x[1];
        filletCenter = center(0, x[0]);
    }
    for (int l : lines) releaseGroupsOf(s, l);
    // Each curve now ends where the new curve starts, keeping its shape. The corner stays, alone.
    int ends[2];
    for (int i = 0; i < 2; ++i) {
        const Pt p = leg[i].at(sAt[i]);
        ends[i] = skAddPoint(s, p.first, p.second);
        SkEntity* e = entity(lines[i]);
        if (e->type == SkType::Line) (at.count(e->p0) ? e->p0 : e->p1) = ends[i];
        else if (e->type == SkType::Arc) (at.count(e->p1) ? e->p1 : e->p2) = ends[i];
        else { // a Bezier: the far part of its control polygon, by de Casteljau, on its own points
            const bool fromStart = at.count(e->p0) > 0;
            std::vector<Pt> w = leg[i].q; // from the corner
            const double t = std::clamp(sAt[i] / leg[i].len, 0.0, 1.0);
            const size_t n = w.size();
            const std::vector<Pt> far = bezierFrom(w, t); // far[k]: the k-th control point of the piece from t to the far end
            // far[0] is the cut point; far's inside points take the curve's handles, in order from the corner.
            std::vector<int> ids = skControlIds(*e);
            if (!fromStart) std::reverse(ids.begin(), ids.end());
            for (size_t k = 1; k + 1 < n; ++k) for (SkPoint& p : s.points) if (p.id == ids[k]) { p.x = far[k].first; p.y = far[k].second; }
            for (SkPoint& p : s.points) if (p.id == ends[i]) { p.x = far[0].first; p.y = far[0].second; }
            const int oldEnd = fromStart ? e->p0 : e->p1;
            for (int& c : e->ctrl) if (c == oldEnd) c = ends[i]; // a missing handle stays missing, at the new end
            (fromStart ? e->p0 : e->p1) = ends[i];
        }
    }
    // Points joined to the corner that no curve uses now: their constraints move to the corner, and they go.
    for (int other : at) {
        if (other == point) continue;
        bool used = false;
        for (const SkEntity& e : s.entities) for (int p : skCurvePoints(e)) if (p == other) used = true;
        if (used) continue;
        s.constraints.erase(std::remove_if(s.constraints.begin(), s.constraints.end(), [&](const SkConstraint& c) {
            return c.type == ConType::Coincident && ((c.a == point && c.b == other) || (c.a == other && c.b == point));
        }), s.constraints.end());
        for (SkConstraint& c : s.constraints) { if (c.a == other) c.a = point; if (c.b == other) c.b = point; }
        s.points.erase(std::remove_if(s.points.begin(), s.points.end(), [&](const SkPoint& p) { return p.id == other; }), s.points.end());
    }
    const bool construction = findEntity(s, lines[0])->construction && findEntity(s, lines[1])->construction;
    for (int l : lines) // a line's or arc's corner stays where it still crosses; a Bezier's cut piece doesn't reach it
        if (findEntity(s, l)->type != SkType::Bezier) skAddConstraint(s, ConType::PointOnEntity, point, l);
    const SkConstraint* found = nullptr;
    for (const SkConstraint& c : s.constraints) if (c.id == linkTo) found = &c;
    const SkConstraint linked = found ? *found : SkConstraint{}; // a copy: adding constraints moves them
    const SkConstraint* link = found ? &linked : nullptr;
    if (!chamfer) {
        const int center = skAddPoint(s, filletCenter.first, filletCenter.second);
        // Arcs run counter-clockwise, so the short way round decides which end starts it.
        const SkPoint* e0 = findPoint(s, ends[0]); const SkPoint* e1 = findPoint(s, ends[1]);
        const double ax = e0->x - filletCenter.first, ay = e0->y - filletCenter.second, qx = e1->x - filletCenter.first, qy = e1->y - filletCenter.second;
        const bool ccw = ax * qy - ay * qx > 0;
        out.curve = skAddArc(s, center, ccw ? ends[0] : ends[1], ccw ? ends[1] : ends[0]);
        entity(out.curve)->r = size;
        skAddConstraint(s, ConType::Tangent, lines[0], out.curve);
        skAddConstraint(s, ConType::Tangent, lines[1], out.curve);
        if (link && link->type == ConType::Radius) out.size = skAddConstraint(s, ConType::Equal, out.curve, link->a);
        else out.size = skAddConstraint(s, ConType::Radius, out.curve, 0, size);
    } else {
        out.curve = skAddLine(s, ends[0], ends[1]);
        // One distance drives both sides; a linked chamfer takes its value from the first one's.
        out.size = skAddConstraint(s, ConType::Distance, point, ends[0], size);
        const int second = skAddConstraint(s, ConType::Distance, point, ends[1], size);
        const std::string from = s.id + ".d" + std::to_string(link && link->type == ConType::Distance ? linkTo : out.size);
        for (SkConstraint& c : s.constraints)
            if (c.id == second || (link && link->type == ConType::Distance && c.id == out.size)) c.expr = from;
    }
    entity(out.curve)->construction = construction;
    out.lines[0] = lines[0]; out.lines[1] = lines[1];
    if (why) why->clear();
    if (sAt[0] >= leg[0].len - 1e-9 || sAt[1] >= leg[1].len - 1e-9) {
        if (why) *why = chamfer ? "The chamfer is longer than a curve at that corner." : "The fillet is too big for the curves at that corner.";
    }
    return out.curve;
}

namespace {
SkEntity* entityOf(Sketch& s, int id) { for (SkEntity& e : s.entities) if (e.id == id) return &e; return nullptr; }
SkConstraint* constraintOf(Sketch& s, int id) { for (SkConstraint& c : s.constraints) if (c.id == id) return &c; return nullptr; }
int endOf(const SkEntity& e, int which) { return e.type == SkType::Arc ? (which ? e.p2 : e.p1) : which ? e.p1 : e.p0; }
std::string bare(const std::string& t) {
    const size_t a = t.find_first_not_of(" \t"), b = t.find_last_not_of(" \t");
    return a == std::string::npos ? "" : t.substr(a, b - a + 1);
}
std::string dimName(const Sketch& s, int id) { return s.id + ".d" + std::to_string(id); }
// A chamfer's two distances from its corner. The first is the one that leads: the other is written from it, or both are
// written from another chamfer's.
bool chamferDims(const Sketch& s, const SkCorner& c, int out[2]) {
    out[0] = out[1] = 0;
    if (!c.point) return false;
    for (const SkConstraint& k : s.constraints)
        for (int i = 0; i < 2; ++i)
            if (k.type == ConType::Distance && ((k.a == c.point && k.b == c.ends[i]) || (k.b == c.point && k.a == c.ends[i]))) out[i] = k.id;
    if (!out[0] || !out[1]) return false;
    for (const SkConstraint& k : s.constraints) if (k.id == out[0] && bare(k.expr) == dimName(s, out[1])) { std::swap(out[0], out[1]); break; }
    return true;
}
// The dimension that sets a corner's size: its own, or the one of the corner it follows. 0: none.
int cornerSize(const Sketch& s, const SkCorner& c) {
    if (c.chamfer) {
        int dims[2];
        if (!chamferDims(s, c, dims)) return 0;
        for (const SkConstraint& k : s.constraints)
            if (k.id == dims[0])
                for (const SkConstraint& lead : s.constraints) if (lead.type == ConType::Distance && lead.id != k.id && bare(k.expr) == dimName(s, lead.id)) return lead.id;
        return dims[0];
    }
    std::set<int> same = {c.curve};
    for (bool grew = true; grew;) {
        grew = false;
        for (const SkConstraint& k : s.constraints)
            if (k.type == ConType::Equal && same.count(k.a) != same.count(k.b)) { same.insert(k.a); same.insert(k.b); grew = true; }
    }
    for (const SkConstraint& k : s.constraints) if (k.type == ConType::Radius && k.a == c.curve) return k.id;
    for (const SkConstraint& k : s.constraints) if (k.type == ConType::Radius && same.count(k.a)) return k.id;
    return 0;
}
// A corner about to go hands its size to the ones that follow it, so they keep it and the dimension keeps its name.
void handSizeOn(Sketch& s, const SkCorner& c) {
    if (!c.chamfer) {
        int heir = 0;
        for (const SkConstraint& k : s.constraints)
            if (k.type == ConType::Equal && (k.a == c.curve || k.b == c.curve)) { heir = k.a == c.curve ? k.b : k.a; break; }
        if (!heir) return;
        for (SkConstraint& k : s.constraints) {
            if (k.type == ConType::Radius && k.a == c.curve) k.a = heir;
            if (k.type == ConType::Equal && k.a == c.curve) k.a = heir;
            else if (k.type == ConType::Equal && k.b == c.curve) k.b = heir;
        }
        s.constraints.erase(std::remove_if(s.constraints.begin(), s.constraints.end(), [](const SkConstraint& k) { return k.type == ConType::Equal && k.a == k.b; }), s.constraints.end());
        return;
    }
    int dims[2];
    if (!chamferDims(s, c, dims)) return;
    for (const SkEntity& e : s.entities) {
        SkCorner other;
        int theirs[2];
        if (e.id == c.curve || !skCornerOf(s, e.id, other) || !other.chamfer || !chamferDims(s, other, theirs)) continue;
        SkConstraint* follower = constraintOf(s, theirs[0]);
        if (bare(follower->expr) != dimName(s, dims[0])) continue;
        SkConstraint* lead = constraintOf(s, dims[0]);
        lead->a = follower->a; lead->b = follower->b;
        lead->placed = follower->placed; lead->labelU = follower->labelU; lead->labelV = follower->labelV;
        s.constraints.erase(std::remove_if(s.constraints.begin(), s.constraints.end(), [&](const SkConstraint& k) { return k.id == theirs[0]; }), s.constraints.end());
        return;
    }
}
// Gives something just made another id, one that's free: nothing but the sketch's own lists knows it yet.
void renumber(Sketch& s, int from, int to) {
    auto fix = [&](int& id) { if (id == from) id = to; };
    for (SkPoint& p : s.points) fix(p.id);
    for (SkEntity& e : s.entities) { fix(e.id); fix(e.p0); fix(e.p1); fix(e.p2); for (int& c : e.ctrl) fix(c); }
    for (SkConstraint& c : s.constraints) { fix(c.a); fix(c.b); fix(c.axis); }
}
} // namespace

bool skCornerOf(const Sketch& s, int curve, SkCorner& out) {
    out = {};
    const SkEntity* e = findEntity(s, curve);
    if (!e || (e->type != SkType::Arc && e->type != SkType::Line) || skIsRef(s, curve)) return false;
    SkCorner c;
    c.curve = curve; c.chamfer = e->type == SkType::Line;
    std::vector<const SkEntity*> beside[2]; // the curves ending where it does
    for (int i = 0; i < 2; ++i) {
        c.ends[i] = endOf(*e, i);
        for (const SkEntity& k : s.entities)
            if (k.id != curve && (k.type == SkType::Line || k.type == SkType::Arc || k.type == SkType::Bezier) && !skIsRef(s, k.id) && (endOf(k, 0) == c.ends[i] || endOf(k, 1) == c.ends[i])) beside[i].push_back(&k);
    }
    auto has = [&](ConType type, int a, int b) { for (const SkConstraint& k : s.constraints) if (k.type == type && ((k.a == a && k.b == b) || (k.a == b && k.b == a))) return true; return false; };
    for (const SkEntity* a : beside[0]) for (const SkEntity* b : beside[1]) {
        if (a == b) continue;
        if (!c.chamfer && (!has(ConType::Tangent, a->id, curve) || !has(ConType::Tangent, b->id, curve))) continue;
        int kept = 0;
        for (const SkPoint& p : s.points) {
            bool uses = p.id == c.ends[0] || p.id == c.ends[1] || has(ConType::PointOnEntity, p.id, curve); // a triangle's far corner is no cut one, nor one on the line itself
            for (const SkEntity* k : {a, b}) for (int q : skCurvePoints(*k)) uses = uses || q == p.id;
            if (uses) continue;
            if ((has(ConType::PointOnEntity, p.id, a->id) && has(ConType::PointOnEntity, p.id, b->id)) ||
                (c.chamfer && has(ConType::Distance, p.id, c.ends[0]) && has(ConType::Distance, p.id, c.ends[1]))) { kept = p.id; break; }
        }
        if (c.chamfer && !kept) continue; // any line between two others, unless what it cut is still there
        if (!kept && a->type == SkType::Line && b->type == SkType::Line && !s.space) { // a slot's round end: its sides never meet
            const SkPoint* a0 = findPoint(s, a->p0); const SkPoint* a1 = findPoint(s, a->p1); const SkPoint* b0 = findPoint(s, b->p0); const SkPoint* b1 = findPoint(s, b->p1);
            const double ax = a1->x - a0->x, ay = a1->y - a0->y, bx = b1->x - b0->x, by = b1->y - b0->y;
            if (std::abs(ax * by - ay * bx) <= 1e-9 * std::hypot(ax, ay) * std::hypot(bx, by)) continue;
        }
        c.curves[0] = a->id; c.curves[1] = b->id; c.point = kept;
        out = c;
        return true;
    }
    return false;
}

static int restoreCorner(Sketch& s, int curve, std::string* why) {
    auto fail = [&](const char* text) { if (why) *why = text; return 0; };
    SkCorner c;
    if (!skCornerOf(s, curve, c)) return fail("Select a sketch fillet or chamfer.");
    if (skPatternOf(s, curve)) return fail("That corner is a pattern's copy. Change the one it copies.");
    using Pt = std::pair<double, double>;
    // Each curve run on past the end the blend gave it: its position at t, t growing toward the lost corner.
    struct Beyond {
        SkType type = SkType::Line;
        double x = 0, y = 0, dx = 0, dy = 0, ox = 0, oy = 0, R = 1, a0 = 0, sg = 1, len = 1;
        std::vector<Pt> q; // Bezier: its control points from that end
        Pt at(double t) const {
            if (type == SkType::Line) return {x + dx * t, y + dy * t};
            if (type == SkType::Arc) return {ox + R * std::cos(a0 + sg * t / R), oy + R * std::sin(a0 + sg * t / R)};
            return bezierFrom(q, -t / len)[0];
        }
    } run[2];
    bool bezier = false, lines = true;
    double scale = 1e-9;
    gp_XYZ from[2], way[2]; // two lines, in space too
    for (int i = 0; i < 2; ++i) {
        const SkEntity* e = findEntity(s, c.curves[i]);
        const SkPoint* end = findPoint(s, c.ends[i]);
        const bool start = endOf(*e, 0) == c.ends[i];
        Beyond& B = run[i];
        B.type = e->type; B.x = end->x; B.y = end->y;
        lines = lines && e->type == SkType::Line;
        if (e->type == SkType::Line) {
            const SkPoint* far = findPoint(s, start ? e->p1 : e->p0);
            const gp_XYZ d(end->x - far->x, end->y - far->y, end->z - far->z);
            if (d.Modulus() < 1e-12) { if (!c.point) return fail("A line beside that corner has no length."); continue; }
            from[i] = gp_XYZ(end->x, end->y, end->z); way[i] = d / d.Modulus();
            B.dx = way[i].X(); B.dy = way[i].Y();
            scale = std::max(scale, d.Modulus());
        } else if (e->type == SkType::Arc) {
            const SkPoint* o = findPoint(s, e->p0);
            B.ox = o->x; B.oy = o->y; B.R = std::hypot(end->x - o->x, end->y - o->y); B.a0 = std::atan2(end->y - o->y, end->x - o->x);
            if (B.R < 1e-12) return fail("An arc beside that corner has no radius.");
            B.sg = start ? -1 : 1; // it runs counter-clockwise, so on past its end or back before its start
            scale = std::max(scale, B.R);
        } else {
            bezier = true;
            std::vector<int> ids = skControlIds(*e);
            if (!start) std::reverse(ids.begin(), ids.end());
            for (int id : ids) { const SkPoint* p = findPoint(s, id); B.q.push_back({p->x, p->y}); }
            std::vector<Pt> drawn;
            skCurvePolyline(s, *e, drawn);
            B.len = 0;
            for (size_t k = 0; k + 1 < drawn.size(); ++k) B.len += std::hypot(drawn[k + 1].first - drawn[k].first, drawn[k + 1].second - drawn[k].second);
            if (B.len < 1e-12) return fail("A curve beside that corner has no length.");
            scale = std::max(scale, B.len);
        }
    }
    const char* apart = "The curves beside it don't meet when they run on, so there's no corner to go back to.";
    double x = 0, y = 0, z = 0, t[2] = {0, 0};
    if (c.point && !bezier) { const SkPoint* p = findPoint(s, c.point); x = p->x; y = p->y; z = p->z; } // it was kept where they cross
    else if (lines) {
        const gp_XYZ gap = from[1] - from[0];
        const double k = way[0].Dot(way[1]), den = 1 - k * k;
        if (den < 1e-12) return fail(apart);
        t[0] = (gap.Dot(way[0]) - k * gap.Dot(way[1])) / den;
        t[1] = (k * gap.Dot(way[0]) - gap.Dot(way[1])) / den;
        const gp_XYZ p = from[0] + way[0] * t[0], q = from[1] + way[1] * t[1];
        if (t[0] <= 0 || t[1] <= 0 || (p - q).Modulus() > 1e-6 * scale) return fail(apart);
        x = p.X(); y = p.Y(); z = p.Z();
    } else {
        if (s.space) return fail("In a 3D sketch, only a corner between two lines can come back.");
        auto slope = [&](int i, double at) { const double h = 1e-6 * scale; const Pt a = run[i].at(at - h), b = run[i].at(at + h); return Pt{(b.first - a.first) / (2 * h), (b.second - a.second) / (2 * h)}; };
        bool met = false;
        for (int it = 0; it < 100; ++it) { // Newton, from the blend's ends
            const Pt a = run[0].at(t[0]), b = run[1].at(t[1]), da = slope(0, t[0]), db = slope(1, t[1]);
            const double fx = a.first - b.first, fy = a.second - b.second;
            if (std::hypot(fx, fy) < 1e-12 * scale) { met = true; break; }
            const double det = -da.first * db.second + db.first * da.second;
            if (std::abs(det) < 1e-12) break;
            double s0 = (-fx * -db.second + -db.first * fy) / det, s1 = (da.first * -fy + da.second * fx) / det;
            const double step = std::max(std::abs(s0), std::abs(s1)), most = 0.25 * scale;
            if (step > most) { s0 *= most / step; s1 *= most / step; }
            t[0] += s0; t[1] += s1;
        }
        if (!met) { const Pt a = run[0].at(t[0]), b = run[1].at(t[1]); met = std::hypot(a.first - b.first, a.second - b.second) < 1e-9 * scale; }
        if (!met || t[0] <= 0 || t[1] <= 0) return fail(apart);
        x = run[0].at(t[0]).first; y = run[0].at(t[0]).second;
    }
    int point = c.point;
    if (!point) { // a Bezier no longer reaches its corner, so nothing ties them: the lone point standing there
        std::set<int> used;
        for (const SkEntity& e : s.entities) for (int p : skCurvePoints(e)) used.insert(p);
        for (const SkPoint& p : s.points) if (!used.count(p.id) && !skIsRef(s, p.id) && std::hypot(p.x - x, p.y - y, p.z - z) < 1e-6 * scale) { point = p.id; break; }
    }
    if (!point) point = skAddPoint(s, x, y, z);
    for (SkPoint& p : s.points) if (p.id == point) { p.x = x; p.y = y; p.z = z; }
    handSizeOn(s, c);
    for (int i = 0; i < 2; ++i) {
        SkEntity* e = entityOf(s, c.curves[i]);
        const bool start = endOf(*e, 0) == c.ends[i];
        if (e->type == SkType::Arc) (start ? e->p1 : e->p2) = point;
        else (start ? e->p0 : e->p1) = point;
        if (e->type == SkType::Bezier) {
            std::vector<int> ids = skControlIds(*findEntity(s, c.curves[i]));
            if (!start) std::reverse(ids.begin(), ids.end());
            const std::vector<Pt> whole = bezierFrom(run[i].q, -t[i] / run[i].len);
            for (int& h : e->ctrl) if (h == c.ends[i]) h = point; // a missing handle stays missing
            for (size_t k = 1; k + 1 < whole.size(); ++k) for (SkPoint& p : s.points) if (p.id == ids[k] && p.id != c.ends[i] && p.id != point) { p.x = whole[k].first; p.y = whole[k].second; }
        }
        s.constraints.erase(std::remove_if(s.constraints.begin(), s.constraints.end(), [&](const SkConstraint& k) {
            return k.type == ConType::PointOnEntity && ((k.a == point && k.b == c.curves[i]) || (k.b == point && k.a == c.curves[i]));
        }), s.constraints.end());
        for (const SkEntity& k : s.entities) { // something else drawn from the blend's end: it stays, on the curve
            const std::vector<int> points = skCurvePoints(k);
            if (k.id == curve || std::find(points.begin(), points.end(), c.ends[i]) == points.end()) continue;
            if (findEntity(s, c.curves[i])->type != SkType::Bezier) skAddConstraint(s, ConType::PointOnEntity, c.ends[i], c.curves[i]);
            break;
        }
    }
    skDeleteEntity(s, curve);
    if (why) why->clear();
    return point;
}

int skRestoreCorner(Sketch& s, int curve, std::string* why) {
    const Sketch before = s;
    const int point = restoreCorner(s, curve, why);
    if (point && !s.patterns.empty()) skCarryCopies(s, before);
    return point;
}

bool skSwitchCorners(Sketch& s, const std::vector<int>& curves, std::string* why) {
    const Sketch before = s;
    auto fail = [&](const std::string& text) { s = before; if (why) *why = text; return false; };
    if (s.space) return fail("A 3D sketch has no chamfers.");
    struct Job { SkCorner was; int dim = 0, point = 0; double size = 0; bool construction = false; };
    std::vector<Job> jobs;
    for (int id : curves) {
        Job j;
        if (!skCornerOf(s, id, j.was)) return fail("Select sketch fillets or chamfers.");
        j.dim = cornerSize(s, j.was);
        const SkEntity* e = findEntity(s, id);
        j.construction = e->construction;
        if (j.was.chamfer) {
            const SkPoint* p = findPoint(s, j.was.point); const SkPoint* q = findPoint(s, j.was.ends[0]);
            j.size = std::hypot(p->x - q->x, p->y - q->y);
        } else j.size = e->r;
        jobs.push_back(j);
    }
    std::string text, warning;
    for (Job& j : jobs) if (!(j.point = restoreCorner(s, j.was.curve, &text))) return fail(text);
    std::map<int, int> led; // the dimension a group had, and the one it has now
    for (Job& j : jobs) {
        SkCornerBlend made;
        double size = j.size;
        const auto link = j.dim ? led.find(j.dim) : led.end();
        if (!skCornerBlend(s, j.point, !j.was.chamfer, size, link == led.end() ? 0 : link->second, made, &text)) return fail(text);
        if (!text.empty()) warning = text;
        entityOf(s, made.curve)->construction = j.construction;
        if (j.dim && link == led.end()) {
            // The size is the same dimension, under its own name, so equations and annotations hold. When corners that
            // aren't switched still go by it, it stays theirs and this one starts from a copy.
            SkConstraint now;
            for (const SkConstraint& k : before.constraints) if (k.id == j.dim) now = k;
            const bool free = !constraintOf(s, j.dim);
            SkConstraint* fresh = constraintOf(s, made.size);
            if (now.diameter && !now.expr.empty()) now.expr = "(" + now.expr + ") / 2";
            now.id = free ? j.dim : made.size;
            now.type = fresh->type; now.a = fresh->a; now.b = fresh->b; now.value = j.size;
            now.diameter = now.radius = now.placed = now.slid = false;
            now.arcCond = 0; now.offU = now.offV = now.attachA = now.attachB = 0;
            if (!free) { now.annotation = kAnnotNone; now.folder.clear(); }
            *fresh = now;
            for (SkConstraint& k : s.constraints) if (bare(k.expr) == dimName(s, made.size)) k.expr = dimName(s, now.id);
            led[j.dim] = now.id;
        }
        // The same ids as before, so faces made from the curve, areas and patterns keep pointing at it.
        for (int i = 0; i < 2; ++i) {
            const SkEntity* beside = findEntity(s, j.was.curves[i]);
            const SkEntity* blend = findEntity(s, made.curve);
            for (int k = 0; k < 2; ++k) for (int q = 0; q < 2; ++q)
                if (endOf(*beside, k) == endOf(*blend, q) && !findPoint(s, j.was.ends[i])) { renumber(s, endOf(*blend, q), j.was.ends[i]); k = q = 2; }
        }
        renumber(s, made.curve, j.was.curve);
    }
    for (SkPattern& p : s.patterns) for (const SkPattern& was : before.patterns) if (p.id == was.id) { p.sources = was.sources; p.dir = was.dir; p.dir2 = was.dir2; p.angle = was.angle; p.angle2 = was.angle2; }
    for (SkConstraint& k : s.constraints) if (k.type == ConType::PathLength) for (const SkConstraint& was : before.constraints) if (was.id == k.id) k = was;
    if (!s.patterns.empty()) skCarryCopies(s, before);
    if (why) *why = warning;
    return true;
}

bool skTrim(Sketch& s, int id, double u, double v) {
    const SkEntity* found = findEntity(s, id);
    if (!found) return false;
    const SkEntity e = *found;
    if (e.type == SkType::Ellipse || skIsFreeCurve(e.type)) return false; // they have no way to hold a cut end yet
    releaseGroupsOf(s, id);
    double click = 0;
    if (e.type == SkType::Line) {
        const SkPoint* a = findPoint(s, e.p0); const SkPoint* b = findPoint(s, e.p1);
        double dx = b->x - a->x, dy = b->y - a->y, l = dx * dx + dy * dy;
        if (l < 1e-18) return false;
        click = std::clamp(((u - a->x) * dx + (v - a->y) * dy) / l, 0.0, 1.0);
    } else if (!paramOn(s, e, u, v, click)) return false;

    // Every place another curve crosses this one, with the curve it belongs to.
    struct Cut { double t, x, y; int other; };
    std::vector<Cut> cuts;
    double span = 1;
    if (e.type == SkType::Circle) span = 2 * kPi;
    if (e.type == SkType::Arc) {
        const SkPoint* c = findPoint(s, e.p0); const SkPoint* p = findPoint(s, e.p1); const SkPoint* q = findPoint(s, e.p2);
        span = std::atan2(q->y - c->y, q->x - c->x) - std::atan2(p->y - c->y, p->x - c->x);
        if (span <= 0) span += 2 * kPi;
    }
    const double margin = 1e-7;
    for (const SkEntity& other : s.entities) {
        if (other.id == id || other.type == SkType::Ellipse || skIsFreeCurve(other.type)) continue; // no crossings with these yet
        std::vector<std::pair<double, double>> hits;
        crossings(s, e, other, hits);
        for (const auto& [x, y] : hits) {
            double t, o;
            if (!paramOn(s, e, x, y, t) || !paramOn(s, other, x, y, o)) continue;
            if (e.type != SkType::Circle && (t <= margin || t >= span - margin)) continue; // an end already stops here
            bool duplicate = false;
            for (const Cut& c : cuts) if (std::abs(c.t - t) < margin) duplicate = true;
            if (!duplicate) cuts.push_back({t, x, y, other.id});
        }
    }
    std::sort(cuts.begin(), cuts.end(), [](const Cut& a, const Cut& b) { return a.t < b.t; });

    if (e.type == SkType::Circle) {
        if (cuts.size() < 2) { skDeleteEntity(s, id); return true; } // nothing to cut it between
        size_t after = 0;
        while (after < cuts.size() && cuts[after].t < click) ++after;
        const Cut& high = cuts[after % cuts.size()];
        const Cut& low = cuts[(after + cuts.size() - 1) % cuts.size()];
        int start = crossingPoint(s, high.x, high.y), end = crossingPoint(s, low.x, low.y);
        // What's left runs counter-clockwise from past the removed piece around to its other side.
        for (SkEntity& k : s.entities)
            if (k.id == id) { k.type = SkType::Arc; k.p1 = start; k.p2 = end; }
        skAddConstraint(s, ConType::PointOnEntity, start, high.other);
        skAddConstraint(s, ConType::PointOnEntity, end, low.other);
        return true;
    }

    const Cut* low = nullptr; const Cut* high = nullptr;
    const double position = e.type == SkType::Line ? click : click;
    for (const Cut& c : cuts) {
        if (c.t < position) low = &c;
        else if (!high) high = &c;
    }
    if (!low && !high) { skDeleteEntity(s, id); return true; }

    auto setEnd = [&](int entity, bool first, int point) {
        for (SkEntity& k : s.entities) {
            if (k.id != entity) continue;
            if (k.type == SkType::Line) (first ? k.p0 : k.p1) = point;
            else (first ? k.p1 : k.p2) = point;
        }
    };
    auto removeUnused = [&](int point) { // a corner nothing uses anymore goes with its constraints
        for (const SkEntity& k : s.entities)
            if (k.p0 == point || (k.type != SkType::Circle && k.p1 == point) || (k.type == SkType::Arc && k.p2 == point)) return;
        skDeletePoint(s, point);
    };
    const int oldStart = e.type == SkType::Line ? e.p0 : e.p1, oldEnd = e.type == SkType::Line ? e.p1 : e.p2;
    // A dimension across the old ends would pull the shortened curve back, so it goes.
    std::vector<int> stale;
    for (const SkConstraint& c : s.constraints)
        if ((c.type == ConType::Distance || c.type == ConType::HDistance || c.type == ConType::VDistance) && ((c.a == oldStart && c.b == oldEnd) || (c.a == oldEnd && c.b == oldStart))) stale.push_back(c.id);
    for (int c : stale) skDeleteConstraint(s, c);

    if (low && high) { // the middle goes, so one curve becomes two
        int a = crossingPoint(s, low->x, low->y), b = crossingPoint(s, high->x, high->y);
        const int lowOther = low->other, highOther = high->other;
        setEnd(id, false, a);
        int piece = e.type == SkType::Line ? skAddLine(s, b, oldEnd) : skAddArc(s, e.p0, b, oldEnd);
        for (SkEntity& k : s.entities) if (k.id == piece) k.construction = e.construction;
        std::vector<SkConstraint> copies;
        for (const SkConstraint& c : s.constraints)
            if ((c.type == ConType::Horizontal || c.type == ConType::Vertical) && c.a == id) copies.push_back(c);
        for (const SkConstraint& c : copies) skAddConstraint(s, c.type, piece);
        if (e.type != SkType::Line) { for (SkEntity& k : s.entities) if (k.id == piece) k.r = e.r; }
        skAddConstraint(s, ConType::PointOnEntity, a, lowOther);
        skAddConstraint(s, ConType::PointOnEntity, b, highOther);
    } else if (low) { // the piece runs to the curve's end
        int a = crossingPoint(s, low->x, low->y);
        const int other = low->other;
        setEnd(id, false, a);
        skAddConstraint(s, ConType::PointOnEntity, a, other);
        removeUnused(oldEnd);
    } else {
        int b = crossingPoint(s, high->x, high->y);
        const int other = high->other;
        setEnd(id, true, b);
        skAddConstraint(s, ConType::PointOnEntity, b, other);
        removeUnused(oldStart);
    }
    return true;
}

void sketchToWorld(const Sketch& s, double u, double v, double scale, double out[3], double w) {
    gp_Dir X, Y, N;
    gp_XYZ base;
    planeAxes(s, X, Y, N, base);
    gp_XYZ p = (base + N.XYZ() * (s.offset + w) + X.XYZ() * u + Y.XYZ() * v) * scale;
    out[0] = p.X(); out[1] = p.Y(); out[2] = p.Z();
}

void worldToSketch(const Sketch& s, const double world[3], double scale, double& u, double& v, double* w) {
    gp_Dir X, Y, N;
    gp_XYZ base;
    planeAxes(s, X, Y, N, base);
    gp_XYZ d = gp_XYZ(world[0], world[1], world[2]) / scale - base;
    u = d.Dot(X.XYZ());
    v = d.Dot(Y.XYZ());
    if (w) *w = d.Dot(N.XYZ()) - s.offset;
}

// Every edge of the shape between the two faces the key names, named as the mesher names them (mesher.cpp): a wall
// seam has the same face on both sides, and a surface's free edge has kOpenEdgeSide as its other side.
std::vector<TopoDS_Edge> edgesWithKey(const TopoDS_Shape& shape, const std::vector<FaceRec>& faces, const std::string& key) {
    std::vector<TopoDS_Edge> out;
    if (shape.IsNull()) return out;
    TopTools_IndexedDataMapOfShapeListOfShape e2f;
    TopExp::MapShapesAndAncestors(shape, TopAbs_EDGE, TopAbs_FACE, e2f);
    auto rootOf = [&](const TopoDS_Shape& f) -> std::string {
        for (const FaceRec& r : faces) if (r.face.IsSame(f)) return r.root;
        return {};
    };
    for (int i = 1; i <= e2f.Extent(); ++i) {
        const TopoDS_Edge edge = TopoDS::Edge(e2f.FindKey(i));
        std::vector<std::string> roots;
        for (TopTools_ListOfShape::Iterator it(e2f(i)); it.More(); it.Next()) roots.push_back(rootOf(it.Value()));
        if (roots.size() == 1 || (roots.size() == 2 && e2f(i).First().IsSame(e2f(i).Last()))) {
            const bool seam = BRep_Tool::IsClosed(edge, TopoDS::Face(e2f(i).First()));
            roots = {roots[0], seam ? roots[0] : std::string(kOpenEdgeSide)};
        }
        if (roots.size() == 2 && edgeKey(roots[0], roots[1]) == key) out.push_back(edge);
    }
    return out;
}
namespace {
// Every edge key the shape has, named as edgesWithKey names them: what a lost reference may be re-attached to.
std::vector<std::string> edgeKeysOf(const TopoDS_Shape& shape, const std::vector<FaceRec>& faces) {
    std::set<std::string> out;
    if (shape.IsNull()) return {};
    TopTools_IndexedDataMapOfShapeListOfShape e2f;
    TopExp::MapShapesAndAncestors(shape, TopAbs_EDGE, TopAbs_FACE, e2f);
    auto rootOf = [&](const TopoDS_Shape& f) -> std::string { // as edgesWithKey: the same face, placed the same
        for (const FaceRec& r : faces) if (r.face.IsSame(f)) return r.root;
        return {};
    };
    for (int i = 1; i <= e2f.Extent(); ++i) {
        std::vector<std::string> roots;
        for (TopTools_ListOfShape::Iterator it(e2f(i)); it.More(); it.Next()) roots.push_back(rootOf(it.Value()));
        if (roots.size() == 1 || (roots.size() == 2 && e2f(i).First().IsSame(e2f(i).Last()))) {
            const bool seam = BRep_Tool::IsClosed(TopoDS::Edge(e2f.FindKey(i)), TopoDS::Face(e2f(i).First()));
            roots = {roots[0], seam ? roots[0] : std::string(kOpenEdgeSide)};
        }
        if (roots.size() == 2 && !roots[0].empty() && !roots[1].empty()) out.insert(edgeKey(roots[0], roots[1]));
    }
    return {out.begin(), out.end()};
}

struct EdgeOnSketch {
    bool circle = false, ellipse = false;
    double u0 = 0, v0 = 0, u1 = 0, v1 = 0; // a line's ends; a circle's center in u0, v0; an ellipse's center, then the end of its long axis
    double r = 0;                          // a circle's radius, or an ellipse's short radius
    std::vector<std::pair<double, double>> ctrl; // a spline: the control points of the sketch Nurbs that follows it, ends first and last
    // How far a sketch position is from this curve, for telling apart edges with the same key.
    double distance(double u, double v) const {
        if (circle) return std::abs(std::hypot(u - u0, v - v0) - r);
        if (!ctrl.empty()) {
            std::vector<std::pair<double, double>> line;
            skControlCurve(SkType::Nurbs, ctrl, 96, line);
            double best = 1e300;
            for (size_t k = 0; k + 1 < line.size(); ++k) {
                const double dx = line[k + 1].first - line[k].first, dy = line[k + 1].second - line[k].second, l = std::max(dx * dx + dy * dy, 1e-18);
                const double t = std::clamp(((u - line[k].first) * dx + (v - line[k].second) * dy) / l, 0.0, 1.0);
                best = std::min(best, std::hypot(line[k].first + dx * t - u, line[k].second + dy * t - v));
            }
            return best;
        }
        if (ellipse) {
            double ax = u1 - u0, ay = v1 - v0, major = std::max(std::hypot(ax, ay), 1e-12), dx = u - u0, dy = v - v0;
            return std::abs(std::hypot((dx * ax + dy * ay) / (major * major), (dx * ay - dy * ax) / (major * std::max(r, 1e-12))) - 1) * r;
        }
        double dx = u1 - u0, dy = v1 - v0, l = dx * dx + dy * dy;
        double t = l > 0 ? std::clamp(((u - u0) * dx + (v - v0) * dy) / l, 0.0, 1.0) : 0;
        return std::hypot(u0 + dx * t - u, v0 + dy * t - v);
    }
};

void pointToSketch(const Sketch& s, const gp_Pnt& p, double scale, double& u, double& v) {
    const double w[3] = {p.X(), p.Y(), p.Z()};
    worldToSketch(s, w, scale, u, v);
}

// The sketch's Nurbs (a cubic clamped uniform B-spline, skControlCurve) nearest these points along a curve, by least
// squares, its ends on the first and last point. count 0: the fewest control points, 4 to 40, that keep within 1e-5 of
// the curve's size; else exactly count, so a reference keeps its points as the model changes. Empty if it can't.
std::vector<std::pair<double, double>> fitNurbs(const std::vector<std::pair<double, double>>& pts, int count) {
    const int n = (int)pts.size();
    if (n < 4) return {};
    std::vector<double> t(n, 0.0);
    for (int i = 1; i < n; ++i) t[i] = t[i - 1] + std::hypot(pts[i].first - pts[i - 1].first, pts[i].second - pts[i - 1].second);
    const double total = t.back();
    if (total < 1e-12) return {};
    for (double& x : t) x /= total;
    double extent = 0;
    for (const auto& p : pts) extent = std::max(extent, std::hypot(p.first - pts[0].first, p.second - pts[0].second));
    const double tol = 1e-5 * std::max(extent, total * 0.5);
    auto fit = [&](int m, double& worst) {
        const int p = 3;
        const std::vector<double> U = clampedKnots(m, p);
        // Each sample's weights on the control points (de Boor's basis functions, the NURBS Book's A2.2).
        std::vector<std::vector<double>> A(n, std::vector<double>(m, 0.0));
        for (int i = 0; i < n; ++i) {
            int span = p;
            while (span < m - 1 && t[i] >= U[span + 1]) ++span;
            double N[4] = {1, 0, 0, 0}, left[4] = {0, 0, 0, 0}, right[4] = {0, 0, 0, 0};
            for (int j = 1; j <= p; ++j) {
                left[j] = t[i] - U[span + 1 - j];
                right[j] = U[span + j] - t[i];
                double saved = 0;
                for (int r = 0; r < j; ++r) {
                    const double den = right[r + 1] + left[j - r], temp = den != 0 ? N[r] / den : 0;
                    N[r] = saved + right[r + 1] * temp;
                    saved = left[j - r] * temp;
                }
                N[j] = saved;
            }
            for (int j = 0; j <= p; ++j) A[i][span - p + j] = N[j];
        }
        // Normal equations for the inner control points; the ends are the curve's.
        const int k = m - 2;
        std::vector<std::vector<double>> M(k, std::vector<double>(k + 2, 0.0));
        for (int i = 0; i < n; ++i) {
            const double rx = pts[i].first - A[i][0] * pts[0].first - A[i][m - 1] * pts[n - 1].first;
            const double ry = pts[i].second - A[i][0] * pts[0].second - A[i][m - 1] * pts[n - 1].second;
            for (int a = 0; a < k; ++a) {
                const double wa = A[i][a + 1];
                if (wa == 0) continue;
                for (int b = 0; b < k; ++b) M[a][b] += wa * A[i][b + 1];
                M[a][k] += wa * rx;
                M[a][k + 1] += wa * ry;
            }
        }
        for (int c = 0; c < k; ++c) { // Gauss with partial pivoting
            int piv = c;
            for (int r = c + 1; r < k; ++r) if (std::abs(M[r][c]) > std::abs(M[piv][c])) piv = r;
            std::swap(M[c], M[piv]);
            if (std::abs(M[c][c]) < 1e-14) return std::vector<std::pair<double, double>>{};
            for (int r = 0; r < k; ++r) {
                if (r == c) continue;
                const double f = M[r][c] / M[c][c];
                for (int q = c; q < k + 2; ++q) M[r][q] -= f * M[c][q];
            }
        }
        std::vector<std::pair<double, double>> ctrl(m);
        ctrl[0] = pts[0];
        ctrl[m - 1] = pts[n - 1];
        for (int a = 0; a < k; ++a) ctrl[a + 1] = {M[a][k] / M[a][a], M[a][k + 1] / M[a][a]};
        worst = 0;
        for (int i = 0; i < n; ++i) {
            double x = 0, y = 0;
            for (int j = 0; j < m; ++j) { x += A[i][j] * ctrl[j].first; y += A[i][j] * ctrl[j].second; }
            worst = std::max(worst, std::hypot(x - pts[i].first, y - pts[i].second));
        }
        return ctrl;
    };
    double worst = 0;
    if (count >= 4) return fit(count, worst);
    std::vector<std::pair<double, double>> best;
    for (int m = 4; m <= 40; ++m) {
        best = fit(m, worst);
        if (!best.empty() && worst <= tol) break;
    }
    return best;
}

// A straight edge stays straight on any plane unless it points straight along the normal. A circle only
// stays a circle when it faces the sketch, else an ellipse; any other curve becomes the sketch's Nurbs (fitNurbs, with
// splineCount control points when given).
bool describeEdge(const Sketch& s, const TopoDS_Edge& edge, double scale, EdgeOnSketch& out, int splineCount = 0) {
    BRepAdaptor_Curve c(edge);
    if (c.GetType() == GeomAbs_Line) {
        pointToSketch(s, c.Value(c.FirstParameter()), scale, out.u0, out.v0);
        pointToSketch(s, c.Value(c.LastParameter()), scale, out.u1, out.v1);
        out.circle = false;
        return std::hypot(out.u1 - out.u0, out.v1 - out.v0) > 1e-9;
    }
    if (c.GetType() == GeomAbs_Circle) {
        gp_Dir X, Y, N;
        gp_XYZ base;
        planeAxes(s, X, Y, N, base);
        gp_Circ circ = c.Circle();
        if (std::abs(circ.Axis().Direction().Dot(N)) >= 0.9999) {
            out.circle = true;
            pointToSketch(s, circ.Location(), scale, out.u0, out.v0);
            out.r = circ.Radius() / scale;
            return out.r > 1e-9;
        }
    }
    // Any other curve lying in a plane seen edge-on lands on a straight line, like a cylinder's rim from the side.
    const int samples = 33;
    std::vector<std::pair<double, double>> pts(samples);
    for (int i = 0; i < samples; ++i) pointToSketch(s, c.Value(c.FirstParameter() + (c.LastParameter() - c.FirstParameter()) * i / (samples - 1)), scale, pts[i].first, pts[i].second);
    auto farthestFrom = [&](const std::pair<double, double>& from) {
        size_t best = 0;
        double d = -1;
        for (size_t i = 0; i < pts.size(); ++i) { double k = std::hypot(pts[i].first - from.first, pts[i].second - from.second); if (k > d) { d = k; best = i; } }
        return pts[best];
    };
    const auto a = farthestFrom(pts[0]), b = farthestFrom(a);
    const double dx = b.first - a.first, dy = b.second - a.second, len = std::hypot(dx, dy);
    if (len < 1e-9) return false;
    bool straight = true;
    for (const auto& p : pts) if (std::abs((p.first - a.first) * dy - (p.second - a.second) * dx) / len > len * 1e-5) straight = false;
    if (straight) {
        out.circle = false;
        out.u0 = a.first; out.v0 = a.second; out.u1 = b.first; out.v1 = b.second;
        return true;
    }
    // A circle or ellipse at any other angle lands on an ellipse. Its two axes project to a pair of
    // conjugate diameters, and turning those by the right angle gives the new long and short axes.
    gp_Ax2 frame;
    double radiusX = 0, radiusY = 0;
    if (c.GetType() == GeomAbs_Circle) { frame = c.Circle().Position(); radiusX = radiusY = c.Circle().Radius(); }
    else if (c.GetType() == GeomAbs_Ellipse) { frame = c.Ellipse().Position(); radiusX = c.Ellipse().MajorRadius(); radiusY = c.Ellipse().MinorRadius(); }
    else { // a spline, or any other curve: the sketch's Nurbs closest to it
        const int dense = 241;
        std::vector<std::pair<double, double>> along(dense);
        for (int i = 0; i < dense; ++i) pointToSketch(s, c.Value(c.FirstParameter() + (c.LastParameter() - c.FirstParameter()) * i / (dense - 1)), scale, along[i].first, along[i].second);
        out.ctrl = fitNurbs(along, splineCount);
        if (out.ctrl.size() < 4) { out.ctrl.clear(); return false; }
        out.circle = out.ellipse = false;
        out.u0 = out.ctrl.front().first; out.v0 = out.ctrl.front().second;
        out.u1 = out.ctrl.back().first; out.v1 = out.ctrl.back().second;
        return true;
    }
    gp_Dir X, Y, N;
    gp_XYZ base;
    planeAxes(s, X, Y, N, base);
    const double px = frame.XDirection().Dot(X) * radiusX / scale, py = frame.XDirection().Dot(Y) * radiusX / scale;
    const double qx = frame.YDirection().Dot(X) * radiusY / scale, qy = frame.YDirection().Dot(Y) * radiusY / scale;
    const double turn = 0.5 * std::atan2(2 * (px * qx + py * qy), px * px + py * py - qx * qx - qy * qy), ct = std::cos(turn), st = std::sin(turn);
    double longX = px * ct + qx * st, longY = py * ct + qy * st, shortX = -px * st + qx * ct, shortY = -py * st + qy * ct;
    if (std::hypot(shortX, shortY) > std::hypot(longX, longY)) { std::swap(longX, shortX); std::swap(longY, shortY); }
    out.circle = false;
    out.ellipse = true;
    pointToSketch(s, frame.Location(), scale, out.u0, out.v0);
    out.u1 = out.u0 + longX;
    out.v1 = out.v0 + longY;
    out.r = std::hypot(shortX, shortY);
    return out.r > 1e-9;
}

// A cylinder or cone's outline: its straight lines where the surface turns edge-on to the sketch's normal.
// Only the stretch of each line that's really on the face counts, since cuts can shorten or remove it.
void wallLines(const TopoDS_Face& face, const BRepAdaptor_Surface& a, const gp_Ax3& frame, double semiAngle, const gp_Dir& N, std::vector<std::pair<gp_Pnt, gp_Pnt>>& out) {
    const double nx = N.Dot(frame.XDirection()), ny = N.Dot(frame.YDirection()), nz = N.Dot(frame.Direction()), rho = std::hypot(nx, ny);
    if (rho < 1e-9) return; // looking straight down its axis, where the rims are the outline
    // The surface normal is cos(angle) * radial - sin(angle) * axis, which must be square to N.
    const double wanted = std::tan(semiAngle) * nz / rho;
    if (std::abs(wanted) > 1) return; // a cone seen inside its own angle has no side lines
    double uMin, uMax, vMin, vMax;
    BRepTools::UVBounds(face, uMin, uMax, vMin, vMax);
    const double phi = std::atan2(ny, nx), spread = std::acos(wanted);
    BRepClass_FaceClassifier classifier;
    for (double u : {phi + spread, phi - spread}) {
        while (u < uMin) u += 2 * kPi;
        while (u >= uMin + 2 * kPi) u -= 2 * kPi;
        if (u > uMax) continue;
        const int samples = 33;
        double first = 0, last = 0;
        bool found = false;
        for (int i = 0; i < samples; ++i) {
            double v = vMin + (vMax - vMin) * i / (samples - 1);
            classifier.Perform(face, gp_Pnt2d(u, v), 1e-7);
            if (classifier.State() == TopAbs_OUT) continue;
            if (!found) first = v;
            last = v;
            found = true;
        }
        if (found) out.push_back({a.Value(u, first), a.Value(u, last)});
    }
}
void wallOutlines(const Sketch& s, const TopoDS_Face& face, const BRepAdaptor_Surface& a, const gp_Ax3& frame, double semiAngle, double scale, std::vector<EdgeOnSketch>& out) {
    gp_Dir X, Y, N;
    gp_XYZ base;
    planeAxes(s, X, Y, N, base);
    std::vector<std::pair<gp_Pnt, gp_Pnt>> lines;
    wallLines(face, a, frame, semiAngle, N, lines);
    for (const auto& [from, to] : lines) {
        EdgeOnSketch line;
        pointToSketch(s, from, scale, line.u0, line.v0);
        pointToSketch(s, to, scale, line.u1, line.v1);
        if (std::hypot(line.u1 - line.u0, line.v1 - line.v0) > 1e-9) out.push_back(line);
    }
}

// What a curved face looks like from straight above the sketch. Sketches have no ellipses, so a torus at
// an in-between angle has no outline here.
std::vector<EdgeOnSketch> faceOutlines(const Sketch& s, const std::vector<FaceRec>& faces, const std::string& root, double scale) {
    std::vector<EdgeOnSketch> out;
    gp_Dir X, Y, N;
    gp_XYZ base;
    planeAxes(s, X, Y, N, base);
    auto addCircle = [&](const gp_Pnt& center, double radius) {
        EdgeOnSketch c;
        c.circle = true;
        pointToSketch(s, center, scale, c.u0, c.v0);
        c.r = radius / scale;
        if (c.r > 1e-9) out.push_back(c);
    };
    for (const FaceRec& r : faces) {
        if (r.root != root) continue;
        BRepAdaptor_Surface a(r.face, true);
        switch (a.GetType()) {
        case GeomAbs_Cylinder: wallOutlines(s, r.face, a, a.Cylinder().Position(), 0, scale, out); break;
        case GeomAbs_Cone: wallOutlines(s, r.face, a, a.Cone().Position(), a.Cone().SemiAngle(), scale, out); break;
        case GeomAbs_Sphere: addCircle(a.Sphere().Location(), a.Sphere().Radius()); break;
        case GeomAbs_Torus: {
            const gp_Torus t = a.Torus();
            const gp_Pnt c = t.Location();
            const double along = t.Axis().Direction().Dot(N);
            if (std::abs(along) > 0.9999) { // from above: the outer and inner rings
                addCircle(c, t.MajorRadius() + t.MinorRadius());
                addCircle(c, t.MajorRadius() - t.MinorRadius());
            } else if (std::abs(along) < 1e-4) { // from the side: a capsule, two end circles joined by two lines
                const gp_XYZ axis = t.Axis().Direction().XYZ(), side = axis.Crossed(N.XYZ()).Normalized() * t.MajorRadius();
                addCircle(gp_Pnt(c.XYZ() + side), t.MinorRadius());
                addCircle(gp_Pnt(c.XYZ() - side), t.MinorRadius());
                for (double sign : {1.0, -1.0}) {
                    EdgeOnSketch line;
                    const gp_XYZ lift = axis * (sign * t.MinorRadius());
                    pointToSketch(s, gp_Pnt(c.XYZ() - side + lift), scale, line.u0, line.v0);
                    pointToSketch(s, gp_Pnt(c.XYZ() + side + lift), scale, line.u1, line.v1);
                    out.push_back(line);
                }
            }
            break;
        }
        default: break;
        }
    }
    return out;
}

thread_local const std::vector<RefPoint>* g_refPoints = nullptr; // useRefPoints
thread_local const std::vector<NamedPoint>* g_namedPoints = nullptr; // useNamedPoints

// Where a point reference could be, before scale. A spot along an edge has no vertex to find again, so it's the
// closest of many samples: close enough to follow an edit, though it can settle a fraction of a degree away.
std::vector<gp_XYZ> pointsForKey(const TopoDS_Shape& shape, const std::vector<FaceRec>& faces, const std::string& key, double scale) {
    std::vector<gp_XYZ> out;
    if (key == kOriginKey) { out.push_back(gp_XYZ(0, 0, 0)); return out; }
    if (key.rfind(kRefPointPrefix, 0) == 0) { // a point feature, where it is now
        if (g_refPoints)
            for (const RefPoint& p : *g_refPoints)
                if (key.compare(std::strlen(kRefPointPrefix), std::string::npos, p.id) == 0) out.push_back(gp_XYZ(p.at[0], p.at[1], p.at[2]));
        return out;
    }
    if (key.rfind(kNamedPointPrefix, 0) == 0) { // the point with that name
        double at[3];
        if (namedPointAt(key, {}, at)) out.push_back(gp_XYZ(at[0], at[1], at[2]));
        return out;
    }
    const bool along = key.rfind(kOnEdgePrefix, 0) == 0;
    for (const TopoDS_Edge& e : edgesWithKey(shape, faces, along ? key.substr(std::string(kOnEdgePrefix).size()) : key)) {
        BRepAdaptor_Curve c(e);
        const int n = along ? 1440 : 1;
        for (int k = 0; k <= n; ++k) out.push_back(c.Value(c.FirstParameter() + (c.LastParameter() - c.FirstParameter()) * k / n).XYZ() / scale);
    }
    return out;
}

// A reference's key is either an edge's, or kOutlinePrefix and the root of the face whose outline it follows.
std::vector<EdgeOnSketch> curvesForKey(const Sketch& s, const TopoDS_Shape& shape, const std::vector<FaceRec>& faces, const std::string& key, double scale, int splineCount = 0) {
    if (key.rfind(kOutlinePrefix, 0) == 0) return faceOutlines(s, faces, key.substr(std::string(kOutlinePrefix).size()), scale);
    std::vector<EdgeOnSketch> out;
    for (const TopoDS_Edge& e : edgesWithKey(shape, faces, key)) {
        EdgeOnSketch d;
        if (describeEdge(s, e, scale, d, splineCount)) out.push_back(d);
    }
    return out;
}

// The corners a reference with this key could mean.
std::vector<std::pair<double, double>> endsForKey(const Sketch& s, const TopoDS_Shape& shape, const std::vector<FaceRec>& faces, const std::string& key, double scale) {
    std::vector<std::pair<double, double>> out;
    if (key == kOriginKey) {
        const double zero[3] = {0, 0, 0};
        double u, v;
        worldToSketch(s, zero, scale, u, v);
        out.push_back({u, v});
    } else if (key.rfind(kOutlinePrefix, 0) == 0) {
        for (const EdgeOnSketch& c : curvesForKey(s, shape, faces, key, scale))
            if (!c.circle) { out.push_back({c.u0, c.v0}); out.push_back({c.u1, c.v1}); }
    } else if (key.rfind(kOnEdgePrefix, 0) == 0 || key.rfind(kRefPointPrefix, 0) == 0) {
        for (const gp_XYZ& p : pointsForKey(shape, faces, key, scale)) {
            double u, v;
            pointToSketch(s, gp_Pnt(p * scale), scale, u, v);
            out.push_back({u, v});
        }
    } else {
        for (const TopoDS_Edge& e : edgesWithKey(shape, faces, key)) {
            BRepAdaptor_Curve c(e);
            for (double t : {c.FirstParameter(), c.LastParameter()}) {
                double u, v;
                pointToSketch(s, c.Value(t), scale, u, v);
                out.push_back({u, v});
            }
        }
    }
    return out;
}

void movePoint(Sketch& s, int id, double u, double v, bool& moved, double w = 0) { // w: in a 3D sketch, else 0
    for (SkPoint& p : s.points)
        if (p.id == id) {
            if (std::abs(p.x - u) > 1e-12 || std::abs(p.y - v) > 1e-12 || std::abs(p.z - w) > 1e-12) moved = true;
            p.x = u; p.y = v; p.z = w;
        }
    for (SkConstraint& c : s.constraints)
        if (c.type == ConType::Fix && c.a == id) { c.value = u; c.value2 = v; c.value3 = w; }
}
// The straight edges a 3D sketch's line reference with this key could mean, before scale.
std::vector<std::array<gp_XYZ, 2>> linesForKey(const TopoDS_Shape& shape, const std::vector<FaceRec>& faces, const std::string& key, double scale) {
    std::vector<std::array<gp_XYZ, 2>> out;
    for (const TopoDS_Edge& e : edgesWithKey(shape, faces, key)) {
        BRepAdaptor_Curve c(e);
        if (c.GetType() == GeomAbs_Line) out.push_back({c.Value(c.FirstParameter()).XYZ() / scale, c.Value(c.LastParameter()).XYZ() / scale});
    }
    return out;
}
double offSegment(const gp_XYZ& p, const gp_XYZ& a, const gp_XYZ& b) {
    const gp_XYZ d = b - a;
    const double l = d.SquareModulus(), t = l > 0 ? std::clamp((p - a).Dot(d) / l, 0.0, 1.0) : 0;
    return (a + d * t - p).Modulus();
}
int addPointRef(Sketch& s, const std::string& key, double x, double y, double z) {
    const int point = skAddPoint(s, x, y, z);
    skAddConstraint(s, ConType::Fix, point, 0, x, y, z);
    SkRef r;
    r.key = key;
    r.point = point;
    s.refs.push_back(r);
    return point;
}
int addLineRef(Sketch& s, const std::string& key, const gp_XYZ& a, const gp_XYZ& b) {
    const int p0 = skAddPoint(s, a.X(), a.Y(), a.Z()), p1 = skAddPoint(s, b.X(), b.Y(), b.Z());
    skAddConstraint(s, ConType::Fix, p0, 0, a.X(), a.Y(), a.Z());
    skAddConstraint(s, ConType::Fix, p1, 0, b.X(), b.Y(), b.Z());
    SkRef r;
    r.key = key;
    r.entity = skAddLine(s, p0, p1);
    s.entities.back().construction = true;
    s.refs.push_back(r);
    return r.entity;
}
} // namespace

const std::vector<RefPoint>* useRefPoints(const std::vector<RefPoint>* points) { return std::exchange(g_refPoints, points); }
const std::vector<NamedPoint>* useNamedPoints(const std::vector<NamedPoint>* points) { return std::exchange(g_namedPoints, points); }

bool namedPointAt(const std::string& key, const std::string& skip, double at[3], std::string* why) {
    const std::string name = key.substr(std::strlen(kNamedPointPrefix));
    std::vector<const NamedPoint*> found;
    if (g_namedPoints) for (const NamedPoint& n : *g_namedPoints) if (n.name == name && (skip.empty() || n.owner != skip)) found.push_back(&n);
    if (found.size() == 1) { for (int k = 0; k < 3; ++k) at[k] = found[0]->at[k]; return true; }
    if (!why) return false;
    if (found.empty()) { *why = "no point named " + name + " is there at this step: it's suppressed, deleted, or comes later."; return false; }
    std::string owners;
    for (size_t i = 0; i < found.size(); ++i) owners += (i ? (i + 1 == found.size() ? " and " : ", ") : "") + found[i]->owner;
    *why = std::to_string(found.size()) + " points are named " + name + " at this step (" + owners + "), so none is used. Suppress or rename one.";
    return false;
}

int skAddVertexRef(Sketch& s, const TopoDS_Shape& shape, const std::vector<FaceRec>& faces, const std::string& key, const double near[3], double scale) {
    if (s.space) {
        const gp_XYZ to = gp_XYZ(near[0], near[1], near[2]) / scale;
        gp_XYZ at;
        double d = 1e300;
        for (const gp_XYZ& p : pointsForKey(shape, faces, key, scale)) if ((p - to).Modulus() < d) { d = (p - to).Modulus(); at = p; }
        if (d == 1e300) return 0;
        for (const SkRef& r : s.refs)
            if (r.point) if (const SkPoint* p = findPoint(s, r.point)) if ((gp_XYZ(p->x, p->y, p->z) - at).Modulus() < 1e-9) return r.point;
        return addPointRef(s, key, at.X(), at.Y(), at.Z());
    }
    double nu, nv, nw, bestU = 0, bestV = 0, best = 1e300;
    worldToSketch(s, near, scale, nu, nv, &nw);
    for (const auto& [u, v] : endsForKey(s, shape, faces, key, scale)) {
        double d = std::hypot(u - nu, v - nv);
        if (d < best) { best = d; bestU = u; bestV = v; }
    }
    if (best == 1e300) return 0;
    const std::vector<double> heights = skRefHeights(s, key, bestU, bestV, shape, faces, scale);
    int level = -1;
    for (int i = 0; i < (int)heights.size(); ++i) if (level < 0 || std::abs(heights[i] - nw) < std::abs(heights[level] - nw)) level = i;
    // The same corner reached through another edge is the same place. One above or below it isn't, nor is another
    // sketch's point there: each is its own reference, so what lights up is what was picked.
    for (SkRef& r : s.refs) {
        const SkPoint* p = r.point ? findPoint(s, r.point) : nullptr;
        if (!p || std::hypot(p->x - bestU, p->y - bestV) >= 1e-9) continue;
        if (r.key == key && r.level < 0) { if (heights.size() > 1) r.level = level; return r.point; } // an older file's: now it's known
        const std::vector<double> theirs = skRefHeights(s, r.key, p->x, p->y, shape, faces, scale);
        if (heights.empty() || theirs.empty()) { if (r.key == key) return r.point; continue; }
        const int at = theirs.size() == 1 ? 0 : r.level;
        if (at >= 0 && at < (int)theirs.size() && std::abs(theirs[at] - heights[level]) < 1e-6 * std::max(1.0, std::abs(heights[level]))) return r.point;
    }
    int point = skAddPoint(s, bestU, bestV);
    skAddConstraint(s, ConType::Fix, point, 0, bestU, bestV);
    SkRef r;
    r.key = key;
    r.point = point;
    if (heights.size() > 1) r.level = level;
    s.refs.push_back(r);
    return point;
}
std::vector<double> skRefHeights(const Sketch& s, const std::string& key, double u, double v, const TopoDS_Shape& shape, const std::vector<FaceRec>& faces, double scale) {
    // Outlines lie on the sketch's plane, and the others aren't the model's.
    for (const char* other : {kOutlinePrefix, kSketchPointPrefix, kSketchPiercePrefix, kSketchCurvePrefix, kRefPlanePrefix, kRefAxisPrefix}) if (key.rfind(other, 0) == 0) return {};
    const std::vector<gp_XYZ> points = pointsForKey(shape, faces, key, scale);
    double near = 1e-6; // a spot along an edge is one of many samples: its neighbors there are the same spot
    if (key.rfind(kOnEdgePrefix, 0) == 0) for (size_t i = 1; i < points.size(); ++i) if (i % 1441) near = std::max(near, 2 * (points[i] - points[i - 1]).Modulus());
    std::vector<std::pair<double, double>> found; // height, and how far from the spot
    for (const gp_XYZ& p : points) {
        const double world[3] = {p.X() * scale, p.Y() * scale, p.Z() * scale};
        double pu, pv, pw;
        worldToSketch(s, world, scale, pu, pv, &pw);
        if (const double off = std::hypot(pu - u, pv - v); off <= near) found.push_back({pw, off});
    }
    std::sort(found.begin(), found.end());
    std::vector<double> out;
    double last = 0, off = 0;
    for (const auto& [h, d] : found) {
        if (out.empty() || h - last > 2 * near) { out.push_back(h); off = d; }
        else if (d < off) { out.back() = h; off = d; }
        last = h;
    }
    return out;
}

int skAddEdgeRef(Sketch& s, const TopoDS_Shape& shape, const std::vector<FaceRec>& faces, const std::string& key, const double near[3], double scale) {
    if (s.space) { // straight edges only; a round one is followed by a point on it
        const gp_XYZ to = gp_XYZ(near[0], near[1], near[2]) / scale;
        std::array<gp_XYZ, 2> line;
        double d = 1e300;
        for (const auto& l : linesForKey(shape, faces, key, scale)) if (const double o = offSegment(to, l[0], l[1]); o < d) { d = o; line = l; }
        if (d == 1e300) return 0;
        for (const SkRef& r : s.refs) if (r.entity && r.key == key) return r.entity;
        return addLineRef(s, key, line[0], line[1]);
    }
    double nu, nv, best = 1e300;
    worldToSketch(s, near, scale, nu, nv);
    EdgeOnSketch chosen;
    for (const EdgeOnSketch& d : curvesForKey(s, shape, faces, key, scale)) {
        const double dist = d.distance(nu, nv);
        if (dist < best) { best = dist; chosen = d; }
    }
    if (best == 1e300) return 0;
    for (const SkRef& r : s.refs) // that edge is already a reference here: the same one
        if (r.entity && r.key == key) if (const SkEntity* e = findEntity(s, r.entity); e && (e->type == SkType::Nurbs) == !chosen.ctrl.empty()) {
            const SkPoint* p0 = findPoint(s, e->p0); const SkPoint* p1 = findPoint(s, e->p1);
            if (chosen.ctrl.empty() || !p0 || !p1) continue;
            if (std::hypot(p0->x - chosen.u0, p0->y - chosen.v0) + std::hypot(p1->x - chosen.u1, p1->y - chosen.v1) < 1e-7) return r.entity;
        }
    int entity = 0;
    if (!chosen.ctrl.empty()) { // a spline: the sketch's Nurbs on fixed control points, which follow the model
        std::vector<int> ids;
        for (const auto& [u, v] : chosen.ctrl) {
            const int p = skAddPoint(s, u, v);
            skAddConstraint(s, ConType::Fix, p, 0, u, v);
            ids.push_back(p);
        }
        entity = skAddControlCurve(s, SkType::Nurbs, ids);
        if (!entity) return 0;
        for (SkEntity& k : s.entities) if (k.id == entity) k.construction = true;
        SkRef r;
        r.key = key;
        r.entity = entity;
        s.refs.push_back(r);
        return entity;
    }
    int a = skAddPoint(s, chosen.u0, chosen.v0);
    skAddConstraint(s, ConType::Fix, a, 0, chosen.u0, chosen.v0);
    if (chosen.circle) {
        entity = skAddCircle(s, a, chosen.r);
        skAddConstraint(s, ConType::Radius, entity, 0, chosen.r);
    } else if (chosen.ellipse) {
        int b = skAddPoint(s, chosen.u1, chosen.v1);
        skAddConstraint(s, ConType::Fix, b, 0, chosen.u1, chosen.v1);
        SkEntity e;
        e.id = s.nextId++;
        e.type = SkType::Ellipse;
        e.p0 = a;
        e.p1 = b;
        e.r = chosen.r;
        s.entities.push_back(e);
        entity = e.id;
        skAddConstraint(s, ConType::Radius, entity, 0, chosen.r);
    } else {
        int b = skAddPoint(s, chosen.u1, chosen.v1);
        skAddConstraint(s, ConType::Fix, b, 0, chosen.u1, chosen.v1);
        entity = skAddLine(s, a, b);
    }
    for (SkEntity& k : s.entities) if (k.id == entity) k.construction = true;
    SkRef r;
    r.key = key;
    r.entity = entity;
    s.refs.push_back(r);
    return entity;
}

namespace {
// Where another sketch's point lands on this sketch, for a reference keyed kSketchPointPrefix.
bool sketchPointOn(const Sketch& s, const Sketch& other, int pointId, double scale, double& u, double& v, double& w) { // w: 0 unless s is a 3D sketch
    const SkPoint* p = findPoint(other, pointId);
    if (!p) return false;
    double world[3];
    sketchToWorld(other, p->x, p->y, scale, world, p->z);
    worldToSketch(s, world, scale, u, v, &w);
    if (!s.space) w = 0;
    return true;
}
bool parseSketchPointKey(const std::string& key, std::string& sketch, int& point) {
    const size_t start = std::string(kSketchPointPrefix).size(), bar = key.rfind('|');
    if (key.rfind(kSketchPointPrefix, 0) != 0 || bar == std::string::npos || bar <= start) return false;
    sketch = key.substr(start, bar - start);
    point = std::atoi(key.c_str() + bar + 1);
    return true;
}
} // namespace

namespace {
// Another sketch's line or circle, projected onto this sketch: a line's two ends, or a circle's center and radius.
// shape: 0 line, 1 circle, 2 ellipse: a circle on a plane at an angle, b the end of its long axis and r its short radius.
// An arc counts as its circle, but seen edge-on, where either is a line, it's only as long as the arc. False for other curves.
bool sketchCurveOn(const Sketch& s, const Sketch& other, int curveId, double scale, int& shape, double a[3], double b[3], double& r) {
    const SkEntity* e = findEntity(other, curveId);
    if (!e || (e->type != SkType::Line && ((e->type != SkType::Circle && e->type != SkType::Arc) || s.space || other.space))) return false;
    shape = e->type == SkType::Line ? 0 : 1;
    if (!sketchPointOn(s, other, e->p0, scale, a[0], a[1], a[2])) return false;
    if (!shape) return sketchPointOn(s, other, e->p1, scale, b[0], b[1], b[2]);
    gp_Dir X1, Y1, N1, X2, Y2, N2;
    gp_XYZ base1, base2;
    planeAxes(s, X1, Y1, N1, base1);
    planeAxes(other, X2, Y2, N2, base2);
    r = e->r;
    const double cosine = std::abs(N1.Dot(N2));
    if (std::abs(cosine - 1) <= 1e-9) return true;
    // The long axis lies in both planes, along the line where they meet; across it the circle shrinks by the cosine.
    const gp_XYZ along = N2.XYZ().Crossed(N1.XYZ()).Normalized();
    if (cosine < 1e-6) { // edge-on: a line from one side to the other
        const double ax = along.Dot(X1.XYZ()), ay = along.Dot(Y1.XYZ()), turn = std::atan2(along.Dot(Y2.XYZ()), along.Dot(X2.XYZ()));
        double lo = -e->r, hi = e->r;
        if (e->type == SkType::Arc) {
            const SkPoint* c = findPoint(other, e->p0); const SkPoint* p1 = findPoint(other, e->p1); const SkPoint* p2 = findPoint(other, e->p2);
            if (!p1 || !p2) return false;
            const double from = std::atan2(p1->y - c->y, p1->x - c->x), to = std::atan2(p2->y - c->y, p2->x - c->x);
            auto past = [&](double t) { t = std::fmod(t - from, 2 * M_PI); return t < 0 ? t + 2 * M_PI : t; };
            const double span = past(to) < 1e-12 ? 2 * M_PI : past(to), s0 = e->r * std::cos(from - turn), s1 = e->r * std::cos(to - turn);
            if (past(turn) > span) hi = std::max(s0, s1);
            if (past(turn + M_PI) > span) lo = std::min(s0, s1);
        }
        b[0] = a[0] + ax * hi; b[1] = a[1] + ay * hi; b[2] = 0;
        a[0] += ax * lo; a[1] += ay * lo;
        shape = 0;
        return hi - lo > 1e-9;
    }
    double world[3];
    sketchToWorld(other, findPoint(other, e->p0)->x, findPoint(other, e->p0)->y, scale, world);
    const gp_XYZ end = gp_XYZ(world[0], world[1], world[2]) + along * (e->r * scale);
    const double w[3] = {end.X(), end.Y(), end.Z()};
    worldToSketch(s, w, scale, b[0], b[1]);
    r = e->r * cosine;
    shape = 2;
    return true;
}
bool parseSketchCurveKey(const std::string& key, std::string& sketch, int& curve) {
    const size_t start = std::string(kSketchCurvePrefix).size(), bar = key.rfind('|');
    if (key.rfind(kSketchCurvePrefix, 0) != 0 || bar == std::string::npos || bar <= start) return false;
    sketch = key.substr(start, bar - start);
    curve = std::atoi(key.c_str() + bar + 1);
    return true;
}
} // namespace

// In this sketch's coordinates a conic is center + cosine * X + sine * Y still, so where it meets the plane is exact.
bool skPierce(const Sketch& s, const Sketch& other, int curveId, int which, double scale, double& u, double& v) {
    const SkEntity* e = findEntity(other, curveId);
    const SkPoint* c = e ? findPoint(other, e->p0) : nullptr;
    const SkPoint* p1 = e ? findPoint(other, e->p1) : nullptr;
    if (!c || s.space || which < 0 || which > 1) return false;
    auto here = [&](double x, double y, double z) {
        double world[3], at[3];
        sketchToWorld(other, x, y, scale, world, z);
        worldToSketch(s, world, scale, at[0], at[1], &at[2]);
        return gp_XYZ(at[0], at[1], at[2]);
    };
    const gp_XYZ C = here(c->x, c->y, c->z);
    if (e->type == SkType::Line) {
        if (which || !p1) return false;
        const gp_XYZ D = here(p1->x, p1->y, p1->z) - C;
        if (std::abs(D.Z()) < 1e-9 * std::max(D.Modulus(), 1e-12)) return false; // along the plane
        const double t = -C.Z() / D.Z();
        if (t < -1e-9 || t > 1 + 1e-9) return false;
        u = C.X() + D.X() * t; v = C.Y() + D.Y() * t;
        return true;
    }
    if (other.space || (e->type != SkType::Circle && e->type != SkType::Arc && e->type != SkType::Ellipse)) return false;
    double ax = e->r, ay = 0, bx = 0, by = e->r; // a circle's two radii, or an ellipse's half axes
    if (e->type == SkType::Ellipse) {
        if (!p1) return false;
        ax = p1->x - c->x; ay = p1->y - c->y;
        const double l = std::max(std::hypot(ax, ay), 1e-12);
        bx = -ay / l * e->r; by = ax / l * e->r;
    }
    const gp_XYZ X = here(c->x + ax, c->y + ay, 0) - C, Y = here(c->x + bx, c->y + by, 0) - C;
    const double reach = std::hypot(X.Z(), Y.Z()), size = std::max(X.Modulus(), Y.Modulus());
    if (reach < 1e-9 * size) return false; // a parallel plane
    const double cosine = -C.Z() / reach;
    if (std::abs(cosine) > 1 + 1e-9) return false; // it doesn't get there
    const double half = std::acos(std::clamp(cosine, -1.0, 1.0));
    if (which && half < 1e-7) return false; // it only touches, once
    const double t = std::atan2(Y.Z(), X.Z()) + (which ? -half : half);
    if (e->type == SkType::Arc) {
        const SkPoint* p2 = findPoint(other, e->p2);
        if (!p1 || !p2) return false;
        const double from = std::atan2(p1->y - c->y, p1->x - c->x);
        auto past = [&](double at) { at = std::fmod(at - from, 2 * M_PI); return at < 0 ? at + 2 * M_PI : at; };
        const double span = past(std::atan2(p2->y - c->y, p2->x - c->x));
        if (past(t) > span + 1e-7 && past(t) < 2 * M_PI - 1e-7) return false;
    }
    u = C.X() + X.X() * std::cos(t) + Y.X() * std::sin(t);
    v = C.Y() + X.Y() * std::cos(t) + Y.Y() * std::sin(t);
    return true;
}
int skAddPierceRef(Sketch& s, const Sketch& other, int curveId, int which, double scale) {
    double u, v;
    if (!skPierce(s, other, curveId, which, scale, u, v)) return 0;
    const std::string key = kSketchPiercePrefix + other.id + "|" + std::to_string(curveId) + "." + std::to_string(which);
    for (const SkRef& r : s.refs) if (r.point && r.key == key) return r.point; // already there
    return addPointRef(s, key, u, v, 0);
}

int skAddSketchCurveRef(Sketch& s, const Sketch& other, int curveId, double scale) {
    int shape = 0;
    double a[3], b[3], r = 0;
    if (!sketchCurveOn(s, other, curveId, scale, shape, a, b, r)) return 0;
    const std::string key = kSketchCurvePrefix + other.id + "|" + std::to_string(curveId);
    for (const SkRef& ref : s.refs) if (ref.entity && ref.key == key) return ref.entity; // already there
    if (s.space) return addLineRef(s, key, gp_XYZ(a[0], a[1], a[2]), gp_XYZ(b[0], b[1], b[2]));
    const int p0 = skAddPoint(s, a[0], a[1]);
    skAddConstraint(s, ConType::Fix, p0, 0, a[0], a[1]);
    int entity;
    if (shape == 1) {
        entity = skAddCircle(s, p0, r);
        skAddConstraint(s, ConType::Radius, entity, 0, r);
    } else if (shape == 2) { // as skAddEdgeRef makes one from the model's circles
        const int p1 = skAddPoint(s, b[0], b[1]);
        skAddConstraint(s, ConType::Fix, p1, 0, b[0], b[1]);
        SkEntity e;
        e.id = s.nextId++;
        e.type = SkType::Ellipse;
        e.p0 = p0;
        e.p1 = p1;
        e.r = r;
        s.entities.push_back(e);
        entity = e.id;
        skAddConstraint(s, ConType::Radius, entity, 0, r);
    } else {
        const int p1 = skAddPoint(s, b[0], b[1]);
        skAddConstraint(s, ConType::Fix, p1, 0, b[0], b[1]);
        entity = skAddLine(s, p0, p1);
    }
    for (SkEntity& k : s.entities) if (k.id == entity) k.construction = true;
    SkRef ref;
    ref.key = key;
    ref.entity = entity;
    s.refs.push_back(ref);
    return entity;
}

namespace {
// Where a plane cuts the sketch: a point on that line and its direction, in sketch coordinates. False if the plane is
// missing or parallel to the sketch. Plane features are kept before scale, as sketch coordinates are.
bool planeLineOn(const Sketch& s, const std::string& plane, const std::vector<RefPlane>* planes, double foot[2], double dir[2]) {
    gp_XYZ origin(0, 0, 0), normal;
    if (plane == "0") normal = gp_XYZ(0, 0, 1);
    else if (plane == "1") normal = gp_XYZ(0, 1, 0);
    else if (plane == "2") normal = gp_XYZ(1, 0, 0);
    else {
        const RefPlane* found = nullptr;
        if (planes) for (const RefPlane& p : *planes) if (p.id == plane) found = &p;
        if (!found) return false;
        origin = gp_XYZ(found->origin[0], found->origin[1], found->origin[2]);
        normal = gp_XYZ(found->x[0], found->x[1], found->x[2]).Crossed(gp_XYZ(found->y[0], found->y[1], found->y[2]));
        if (normal.Modulus() < 1e-12) return false;
        normal.Normalize();
    }
    gp_Dir X, Y, N;
    gp_XYZ base;
    planeAxes(s, X, Y, N, base);
    // u (X.n) + v (Y.n) = (origin - the sketch's own origin).n
    const double ax = X.XYZ().Dot(normal), ay = Y.XYZ().Dot(normal), len2 = ax * ax + ay * ay;
    if (len2 < 1e-8) return false;
    const double k = (origin - base - N.XYZ() * s.offset).Dot(normal);
    foot[0] = ax * k / len2; foot[1] = ay * k / len2;
    const double len = std::sqrt(len2);
    dir[0] = -ay / len; dir[1] = ax / len;
    return true;
}
// An axis in sketch coordinates: a point on it and its direction projected onto the sketch, or with `across`, only the
// point where it pierces the sketch. False if the axis is missing.
bool axisOn(const Sketch& s, const std::string& axis, const std::vector<RefAxis>* axes, double foot[2], double dir[2], bool& across) {
    gp_XYZ o(0, 0, 0), d;
    if (axis == "0") d = gp_XYZ(1, 0, 0);
    else if (axis == "1") d = gp_XYZ(0, 1, 0);
    else if (axis == "2") d = gp_XYZ(0, 0, 1);
    else {
        const RefAxis* found = nullptr;
        if (axes) for (const RefAxis& a : *axes) if (a.id == axis) found = &a;
        if (!found) return false;
        o = gp_XYZ(found->origin[0], found->origin[1], found->origin[2]);
        d = gp_XYZ(found->dir[0], found->dir[1], found->dir[2]);
        if (d.Modulus() < 1e-12) return false;
        d.Normalize();
    }
    gp_Dir X, Y, N;
    gp_XYZ base;
    planeAxes(s, X, Y, N, base);
    const gp_XYZ at = base + N.XYZ() * s.offset;
    const double du = d.Dot(X.XYZ()), dv = d.Dot(Y.XYZ()), len = std::hypot(du, dv);
    across = len < 1e-4;
    if (across) o -= d * ((o - at).Dot(N.XYZ()) / d.Dot(N.XYZ())); // where it meets the sketch's plane
    foot[0] = (o - at).Dot(X.XYZ()); foot[1] = (o - at).Dot(Y.XYZ());
    if (!across) { dir[0] = du / len; dir[1] = dv / len; }
    return true;
}
} // namespace

int skAddAxisRef(Sketch& s, const std::string& axis, const std::vector<RefAxis>& axes) {
    if (s.space) return 0; // Along X, Y and Z say it there
    double foot[2], dir[2];
    bool across = false;
    if (!axisOn(s, axis, &axes, foot, dir, across)) return 0;
    const std::string key = kRefAxisPrefix + axis;
    for (const SkRef& r : s.refs) if (r.key == key && (r.entity || r.point)) return r.entity ? r.entity : r.point; // already there
    SkRef r;
    r.key = key;
    if (across) {
        r.point = skAddPoint(s, foot[0], foot[1]);
        skAddConstraint(s, ConType::Fix, r.point, 0, foot[0], foot[1]);
    } else {
        // Centered where the origin falls on it, and long enough to reach across what's drawn, as a plane's line.
        const double t0 = -(foot[0] * dir[0] + foot[1] * dir[1]);
        const double c[2] = {foot[0] + dir[0] * t0, foot[1] + dir[1] * t0};
        double reach = 5;
        for (const SkPoint& p : s.points) reach = std::max(reach, 1.2 * std::hypot(p.x - c[0], p.y - c[1]));
        const double a[2] = {c[0] - dir[0] * reach, c[1] - dir[1] * reach}, b[2] = {c[0] + dir[0] * reach, c[1] + dir[1] * reach};
        const int p0 = skAddPoint(s, a[0], a[1]), p1 = skAddPoint(s, b[0], b[1]);
        skAddConstraint(s, ConType::Fix, p0, 0, a[0], a[1]);
        skAddConstraint(s, ConType::Fix, p1, 0, b[0], b[1]);
        r.entity = skAddLine(s, p0, p1);
        for (SkEntity& k : s.entities) if (k.id == r.entity) k.construction = true;
    }
    s.refs.push_back(r);
    return r.entity ? r.entity : r.point;
}

int skAddPlaneRef(Sketch& s, const std::string& plane, const std::vector<RefPlane>& planes) {
    if (s.space) return 0; // a plane doesn't cut a 3D sketch in a line
    double foot[2], dir[2];
    if (!planeLineOn(s, plane, &planes, foot, dir)) return 0;
    const std::string key = kRefPlanePrefix + plane;
    for (const SkRef& r : s.refs) if (r.entity && r.key == key) return r.entity; // already there
    // Long enough to reach across what's drawn, so it reads as the plane.
    double reach = 5;
    for (const SkPoint& p : s.points) reach = std::max(reach, 1.2 * std::hypot(p.x - foot[0], p.y - foot[1]));
    const double a[2] = {foot[0] - dir[0] * reach, foot[1] - dir[1] * reach}, b[2] = {foot[0] + dir[0] * reach, foot[1] + dir[1] * reach};
    const int p0 = skAddPoint(s, a[0], a[1]), p1 = skAddPoint(s, b[0], b[1]);
    skAddConstraint(s, ConType::Fix, p0, 0, a[0], a[1]);
    skAddConstraint(s, ConType::Fix, p1, 0, b[0], b[1]);
    const int entity = skAddLine(s, p0, p1);
    for (SkEntity& k : s.entities) if (k.id == entity) k.construction = true;
    SkRef r;
    r.key = key;
    r.entity = entity;
    s.refs.push_back(r);
    return entity;
}

int skAddSketchPointRef(Sketch& s, const Sketch& other, int pointId, double scale) {
    double u, v, w;
    if (!sketchPointOn(s, other, pointId, scale, u, v, w)) return 0;
    const std::string key = kSketchPointPrefix + other.id + "|" + std::to_string(pointId);
    const auto name = other.pointNames.find(pointId);
    for (const SkRef& r : s.refs) { // already there, by its id or by its name
        if (!r.point) continue;
        if (r.key == key) return r.point;
        const SkPoint* p = name != other.pointNames.end() && r.key == kNamedPointPrefix + name->second ? findPoint(s, r.point) : nullptr;
        if (p && std::hypot(std::hypot(p->x - u, p->y - v), p->z - w) < 1e-9) return r.point;
    }
    return addPointRef(s, key, u, v, w);
}

bool skUpdateRefs(Sketch& s, const TopoDS_Shape& shape, const std::vector<FaceRec>& faces, double scale, std::vector<std::string>* missing, const std::vector<Sketch>* sketches, const std::vector<RefPlane>* planes, const std::vector<RefAxis>* axes,
                  std::vector<std::tuple<int, std::string, std::string>>* reattached) {
    bool moved = false;
    // Re-attaching, only once a model edge's name is gone (a face renamed or split upstream). The sketch's own copy of
    // what it referenced is the fingerprint: it stays where the edge was last seen, so the edge now there takes over the
    // reference, under a new name. Within 0.2 % of the item's size for any edge; 5 % for one along a face the lost name
    // had, which is most likely the same edge moved a little. Further off, nothing is guessed and the reference is lost.
    std::vector<std::string> allKeys;
    bool listed = false;
    auto rootsOf = [](const std::string& key) {
        std::vector<std::string> out;
        size_t at = 0;
        for (size_t bar; (bar = key.find(" | ", at)) != std::string::npos; at = bar + 3) out.push_back(key.substr(at, bar - at));
        out.push_back(key.substr(at));
        return out;
    };
    auto reattach = [&](SkRef& r, double size, const std::function<double(const std::string&)>& offBy) {
        if (r.key.find(" | ") == std::string::npos) return false; // only model edges and corners are named by faces
        if (!listed) { allKeys = edgeKeysOf(shape, faces); listed = true; }
        const std::vector<std::string> lost = rootsOf(r.key);
        std::string chosen;
        double best = 1e300;
        for (const std::string& k : allKeys) {
            if (k == r.key) continue;
            bool kin = false;
            for (const std::string& root : rootsOf(k)) if (root != kOpenEdgeSide && std::find(lost.begin(), lost.end(), root) != lost.end()) kin = true;
            const double off = offBy(k), within = (kin ? 0.05 : 0.002) * std::max(size, 1e-3);
            if (off <= within && off < best) { best = off; chosen = k; }
        }
        if (chosen.empty()) return false;
        if (reattached) reattached->push_back({int(&r - s.refs.data()), r.key, chosen});
        r.key = chosen;
        return true;
    };
    for (SkRef& r : s.refs) {
        std::string otherId;
        int otherPoint = 0;
        if (r.key.rfind(kRefAxisPrefix, 0) == 0) { // an axis: its line keeps its length and sides, or its point follows
            const std::string axis = r.key.substr(std::string(kRefAxisPrefix).size());
            if (axis.size() > 1 && !axes) continue; // an axis feature, and no axes given: it stays where it is
            double foot[2], dir[2];
            bool across = false;
            const SkEntity* mine = r.entity ? findEntity(s, r.entity) : nullptr;
            if (!axisOn(s, axis, axes, foot, dir, across) || across != !r.entity || (r.entity && (!mine || mine->type != SkType::Line))) { if (missing) missing->push_back(r.key); continue; }
            if (across) { movePoint(s, r.point, foot[0], foot[1], moved); continue; }
            const SkEntity current = *mine;
            const SkPoint* a = findPoint(s, current.p0); const SkPoint* b = findPoint(s, current.p1);
            if (!a || !b) continue;
            double ta = (a->x - foot[0]) * dir[0] + (a->y - foot[1]) * dir[1], tb = (b->x - foot[0]) * dir[0] + (b->y - foot[1]) * dir[1];
            const double half = std::max(0.5 * std::hypot(b->x - a->x, b->y - a->y), 1e-6), mid = 0.5 * (ta + tb);
            ta = ta <= tb ? mid - half : mid + half; tb = ta <= mid ? mid + half : mid - half;
            movePoint(s, current.p0, foot[0] + dir[0] * ta, foot[1] + dir[1] * ta, moved);
            movePoint(s, current.p1, foot[0] + dir[0] * tb, foot[1] + dir[1] * tb, moved);
            continue;
        }
        if (r.entity && r.key.rfind(kRefPlanePrefix, 0) == 0) { // a plane: its line keeps its length and ends' sides
            const std::string plane = r.key.substr(std::string(kRefPlanePrefix).size());
            if (plane.size() > 1 && !planes) continue; // a plane feature, and no planes given: it stays where it is
            const SkEntity* mine = findEntity(s, r.entity);
            double foot[2], dir[2];
            if (!mine || mine->type != SkType::Line || !planeLineOn(s, plane, planes, foot, dir)) { if (missing) missing->push_back(r.key); continue; }
            const SkEntity current = *mine;
            const SkPoint* a = findPoint(s, current.p0); const SkPoint* b = findPoint(s, current.p1);
            if (!a || !b) continue;
            double ta = (a->x - foot[0]) * dir[0] + (a->y - foot[1]) * dir[1], tb = (b->x - foot[0]) * dir[0] + (b->y - foot[1]) * dir[1];
            const double half = std::max(0.5 * std::hypot(b->x - a->x, b->y - a->y), 1e-6), mid = 0.5 * (ta + tb);
            ta = ta <= tb ? mid - half : mid + half; tb = ta <= mid ? mid + half : mid - half;
            movePoint(s, current.p0, foot[0] + dir[0] * ta, foot[1] + dir[1] * ta, moved);
            movePoint(s, current.p1, foot[0] + dir[0] * tb, foot[1] + dir[1] * tb, moved);
            continue;
        }
        if (r.point && r.key.rfind(kNamedPointPrefix, 0) == 0) { // a point by its name: never one of its own
            double at[3], u, v, w;
            if (!namedPointAt(r.key, s.id, at)) { if (missing) missing->push_back(r.key); continue; }
            for (double& x : at) x *= scale;
            worldToSketch(s, at, scale, u, v, &w);
            movePoint(s, r.point, u, v, moved, s.space ? w : 0);
            continue;
        }
        if (r.point && parseSketchPointKey(r.key, otherId, otherPoint)) { // another sketch's point
            if (!sketches) continue;
            const Sketch* other = nullptr;
            for (const Sketch& k : *sketches) if (k.id == otherId) other = &k;
            double u, v, w;
            if (!other || !sketchPointOn(s, *other, otherPoint, scale, u, v, w)) { if (missing) missing->push_back(r.key); continue; }
            movePoint(s, r.point, u, v, moved, w);
            continue;
        }
        if (r.point && r.key.rfind(kSketchPiercePrefix, 0) == 0) { // where another sketch's curve goes through this plane
            if (!sketches) continue;
            const size_t start = std::string(kSketchPiercePrefix).size(), bar = r.key.rfind('|'), dot = r.key.rfind('.');
            const Sketch* other = nullptr;
            if (bar != std::string::npos && bar > start) for (const Sketch& k : *sketches) if (k.id == r.key.substr(start, bar - start)) other = &k;
            double u, v;
            if (!other || dot == std::string::npos || dot < bar || !skPierce(s, *other, std::atoi(r.key.c_str() + bar + 1), std::atoi(r.key.c_str() + dot + 1), scale, u, v)) { if (missing) missing->push_back(r.key); continue; }
            movePoint(s, r.point, u, v, moved);
            continue;
        }
        if (r.entity && parseSketchCurveKey(r.key, otherId, otherPoint)) { // another sketch's line, circle or arc
            if (!sketches) continue;
            const Sketch* other = nullptr;
            for (const Sketch& k : *sketches) if (k.id == otherId) other = &k;
            const SkEntity* mine = findEntity(s, r.entity);
            int shape = 0;
            double a[3], b[3], radius = 0;
            const int mineShape = !mine ? -1 : mine->type == SkType::Circle ? 1 : mine->type == SkType::Ellipse ? 2 : 0;
            if (!mine || !other || !sketchCurveOn(s, *other, otherPoint, scale, shape, a, b, radius) || shape != mineShape) {
                if (missing) missing->push_back(r.key);
                continue;
            }
            const SkEntity current = *mine;
            if (s.space) { movePoint(s, current.p0, a[0], a[1], moved, a[2]); movePoint(s, current.p1, b[0], b[1], moved, b[2]); continue; }
            movePoint(s, current.p0, a[0], a[1], moved);
            if (shape) {
                for (SkEntity& k : s.entities) if (k.id == r.entity) { if (std::abs(k.r - radius) > 1e-12) moved = true; k.r = radius; }
                for (SkConstraint& c : s.constraints) if (c.type == ConType::Radius && c.a == r.entity) c.value = c.diameter ? 2 * radius : radius;
            }
            if (shape != 1) movePoint(s, current.p1, b[0], b[1], moved);
            continue;
        }
        if (s.space) { // the model's corners, spots on its edges, and straight edges
            auto place = [&](int id) { const SkPoint* p = findPoint(s, id); return p ? gp_XYZ(p->x, p->y, p->z) : gp_XYZ(0, 0, 0); };
            double d = 1e300;
            if (r.point) {
                const gp_XYZ was = place(r.point);
                gp_XYZ at;
                for (const gp_XYZ& p : pointsForKey(shape, faces, r.key, scale)) if ((p - was).Modulus() < d) { d = (p - was).Modulus(); at = p; }
                if (d < 1e300) movePoint(s, r.point, at.X(), at.Y(), moved, at.Z());
            } else if (const SkEntity* mine = findEntity(s, r.entity); mine && mine->type == SkType::Line) {
                const SkEntity current = *mine;
                const gp_XYZ p0 = place(current.p0), p1 = place(current.p1);
                std::array<gp_XYZ, 2> to;
                for (std::array<gp_XYZ, 2> l : linesForKey(shape, faces, r.key, scale)) {
                    if ((l[0] - p0).Modulus() + (l[1] - p1).Modulus() > (l[1] - p0).Modulus() + (l[0] - p1).Modulus()) std::swap(l[0], l[1]); // each end stays on its side
                    const double off = (l[0] + l[1] - p0 - p1).Modulus();
                    if (off < d) { d = off; to = l; }
                }
                if (d < 1e300) { movePoint(s, current.p0, to[0].X(), to[0].Y(), moved, to[0].Z()); movePoint(s, current.p1, to[1].X(), to[1].Y(), moved, to[1].Z()); }
            } else continue;
            if (d == 1e300 && missing) missing->push_back(r.key);
            continue;
        }
        if (r.point) {
            const SkPoint* p = findPoint(s, r.point);
            if (!p) continue;
            double best = 1e300, bestU = p->x, bestV = p->y;
            auto nearest = [&](const std::string& key) {
                best = 1e300;
                for (const auto& [u, v] : endsForKey(s, shape, faces, key, scale)) {
                    double d = std::hypot(u - p->x, v - p->y);
                    if (d < best) { best = d; bestU = u; bestV = v; }
                }
                return best;
            };
            nearest(r.key);
            // A point has no size of its own: the sketch's, from its points' spread, sets the tolerance.
            if (best == 1e300) {
                double lo[2] = {1e300, 1e300}, hi[2] = {-1e300, -1e300};
                for (const SkPoint& q : s.points) { lo[0] = std::min(lo[0], q.x); lo[1] = std::min(lo[1], q.y); hi[0] = std::max(hi[0], q.x); hi[1] = std::max(hi[1], q.y); }
                const double spread = s.points.size() > 1 ? std::hypot(hi[0] - lo[0], hi[1] - lo[1]) : 1;
                if (reattach(r, spread, nearest)) nearest(r.key);
            }
            if (best == 1e300) { if (missing) missing->push_back(r.key); continue; }
            movePoint(s, r.point, bestU, bestV, moved);
            continue;
        }
        const SkEntity* e = findEntity(s, r.entity);
        if (!e) continue;
        const SkEntity current = *e;
        if (current.type == SkType::Nurbs) { // a projected spline: fitted again with as many control points, each end kept on its side
            const std::vector<int> ids = skControlIds(current);
            const SkPoint* p0 = findPoint(s, current.p0); const SkPoint* p1 = findPoint(s, current.p1);
            if (!p0 || !p1) continue;
            double best = 1e300;
            EdgeOnSketch chosen;
            bool flip = false;
            auto nearest = [&](const std::string& key) {
                best = 1e300;
                for (const EdgeOnSketch& d : curvesForKey(s, shape, faces, key, scale, (int)ids.size())) {
                    if (d.ctrl.size() != ids.size()) continue;
                    const double same = std::hypot(d.u0 - p0->x, d.v0 - p0->y) + std::hypot(d.u1 - p1->x, d.v1 - p1->y);
                    const double swapped = std::hypot(d.u1 - p0->x, d.v1 - p0->y) + std::hypot(d.u0 - p1->x, d.v0 - p1->y);
                    if (std::min(same, swapped) < best) { best = std::min(same, swapped); chosen = d; flip = swapped < same; }
                }
                return best;
            };
            nearest(r.key);
            if (best == 1e300 && reattach(r, std::hypot(p1->x - p0->x, p1->y - p0->y), nearest)) nearest(r.key);
            if (best == 1e300) { if (missing) missing->push_back(r.key); continue; }
            if (flip) std::reverse(chosen.ctrl.begin(), chosen.ctrl.end());
            for (size_t i = 0; i < ids.size(); ++i) movePoint(s, ids[i], chosen.ctrl[i].first, chosen.ctrl[i].second, moved);
            continue;
        }
        const SkPoint* a = findPoint(s, current.p0);
        if (!a) continue;
        double au = a->x, av = a->y, bu = au, bv = av;
        if (current.type == SkType::Line) if (const SkPoint* b = findPoint(s, current.p1)) { bu = b->x; bv = b->y; }
        double best = 1e300;
        EdgeOnSketch chosen;
        const bool wantCircle = current.type == SkType::Circle, wantEllipse = current.type == SkType::Ellipse;
        bool guessing = false;
        auto nearest = [&](const std::string& key) {
            best = 1e300;
            for (const EdgeOnSketch& d : curvesForKey(s, shape, faces, key, scale)) {
                if (d.circle != wantCircle || d.ellipse != wantEllipse || !d.ctrl.empty()) continue;
                double dist = wantCircle || wantEllipse ? std::hypot(d.u0 - au, d.v0 - av) : std::hypot(0.5 * (d.u0 + d.u1) - 0.5 * (au + bu), 0.5 * (d.v0 + d.v1) - 0.5 * (av + bv));
                if (guessing && wantCircle) dist += std::abs(d.r - current.r); // re-attaching: the same size too
                else if (guessing && !wantEllipse) dist += std::abs(std::hypot(d.u1 - d.u0, d.v1 - d.v0) - std::hypot(bu - au, bv - av));
                if (dist < best) { best = dist; chosen = d; }
            }
            return best;
        };
        nearest(r.key);
        if (best == 1e300) {
            guessing = true;
            if (reattach(r, wantCircle || wantEllipse ? std::max(current.r, 1e-6) : std::hypot(bu - au, bv - av), nearest)) { guessing = false; nearest(r.key); }
            guessing = false;
        }
        if (best == 1e300) { if (missing) missing->push_back(r.key); continue; }
        movePoint(s, current.p0, chosen.u0, chosen.v0, moved);
        if (wantEllipse) movePoint(s, current.p1, chosen.u1, chosen.v1, moved);
        if (wantCircle || wantEllipse) {
            for (SkEntity& k : s.entities)
                if (k.id == r.entity) { if (std::abs(k.r - chosen.r) > 1e-12) moved = true; k.r = chosen.r; }
            for (SkConstraint& c : s.constraints) if (c.type == ConType::Radius && c.a == r.entity) c.value = c.diameter ? 2 * chosen.r : chosen.r;
        } else {
            // Keep each end on the side it's on now, so constraints on them don't swap over.
            bool swapped = std::hypot(chosen.u0 - au, chosen.v0 - av) > std::hypot(chosen.u1 - au, chosen.v1 - av);
            movePoint(s, current.p0, swapped ? chosen.u1 : chosen.u0, swapped ? chosen.v1 : chosen.v0, moved);
            movePoint(s, current.p1, swapped ? chosen.u0 : chosen.u1, swapped ? chosen.v0 : chosen.v1, moved);
        }
    }
    return moved;
}

void sketchPlaneAxes(const Sketch& s, gp_Dir& X, gp_Dir& Y, gp_Dir& N, gp_XYZ& base) { planeAxes(s, X, Y, N, base); }
gp_XYZ extrudeAlong(const Feature& f, const gp_Dir& N) {
    const gp_XYZ a(f.along[0], f.along[1], f.along[2]);
    const double rise = a.Dot(N.XYZ());
    return f.kind == Kind::Extrude && std::abs(rise) > 1e-6 ? a / rise : N.XYZ();
}

void extrudeStart(Feature& f, const Sketch& s, const TopoDS_Shape& shape, const std::vector<FaceRec>& faces, const std::vector<RefPlane>& planes,
                  const std::vector<RefAxis>& axes, const Part& part, double scale, std::vector<Issue>& issues, TopoDS_Shape& surface) {
    surface.Nullify();
    f.startOffset = 0;
    if (f.startType != Feature::StartOffset) return;
    gp_Dir X, Y, N;
    gp_XYZ base;
    planeAxes(s, X, Y, N, base);
    const gp_XYZ start = base + N.XYZ() * s.offset;
    auto level = [&](const gp_XYZ& p) { return (p - start).Dot(N.XYZ()); }; // how far along the extrude, from the sketch
    auto fromSketch = [&](const std::string& why) { // the reference is gone: the offset counts from the sketch, and says so
        issues.push_back({Issue::Warn, f.id + ": " + why + " It starts from its sketch plane, offset."});
        f.startOffset = f.fromDistance;
    };
    if (f.startRefs.empty()) { f.startOffset = f.fromDistance; return; } // offset from the sketch plane
    PlaneRef& ref = f.startRefs[0];
    const gp_XYZ near(ref.hint[0], ref.hint[1], ref.hint[2]);
    std::string sketchId;
    int item = 0;
    auto onSketch = [&](const Sketch& k, int point) {
        const SkPoint* p = findPoint(k, point);
        double w[3];
        sketchToWorld(k, p->x, p->y, scale, w, p->z);
        return gp_XYZ(w[0], w[1], w[2]) / scale;
    };
    if (ref.type == PlaneRef::Point) {
        gp_XYZ p;
        if (parseSketchPointKey(ref.key, sketchId, item)) {
            const Sketch* k = findSketch(part, sketchId);
            if (!k || !findPoint(*k, item)) return fromSketch("the sketch point it starts from no longer exists.");
            p = onSketch(*k, item);
        } else {
            double best = 1e300;
            for (const gp_XYZ& q : pointsForKey(shape, faces, ref.key, scale)) {
                const double d = (q - near).Modulus();
                if (d < best) { best = d; p = q; }
            }
            if (best == 1e300) return fromSketch("the point it starts from isn't there before this feature.");
            for (int i = 0; i < 3; ++i) ref.hint[i] = p.Coord(i + 1);
        }
        f.startOffset = level(p) + f.fromDistance;
        return;
    }
    if (ref.type == PlaneRef::Edge || ref.type == PlaneRef::Axis) { // a line: flat at its level, its middle if it slants
        gp_XYZ a, b;
        bool found = false;
        if (ref.type == PlaneRef::Axis) {
            gp_XYZ dir;
            found = axisLine(ref.key, faces, axes, scale, a, dir);
            b = a + dir;
        } else if (parseSketchCurveKey(ref.key, sketchId, item)) {
            const Sketch* k = findSketch(part, sketchId);
            const SkEntity* e = k ? findEntity(*k, item) : nullptr;
            if (e && findPoint(*k, e->p0) && findPoint(*k, e->p1)) { a = onSketch(*k, e->p0); b = onSketch(*k, e->p1); found = true; }
        } else {
            double best = 1e300;
            for (const TopoDS_Edge& e : edgesWithKey(shape, faces, ref.key)) {
                BRepAdaptor_Curve c(e);
                const gp_XYZ p0 = c.Value(c.FirstParameter()).XYZ() / scale, p1 = c.Value(c.LastParameter()).XYZ() / scale;
                const gp_XYZ mid = c.Value(0.5 * (c.FirstParameter() + c.LastParameter())).XYZ() / scale;
                const double d = (mid - near).Modulus();
                if (d < best) { best = d; a = p0; b = p1; found = true; if (c.GetType() != GeomAbs_Line) { a = mid; b = mid; } }
            }
            if (found) for (int i = 0; i < 3; ++i) ref.hint[i] = (0.5 * (a + b)).Coord(i + 1);
        }
        if (!found) return fromSketch("the line it starts from isn't there before this feature.");
        if (std::abs(level(a) - level(b)) > 1e-7 * std::max(1.0, (b - a).Modulus()))
            issues.push_back({Issue::Warn, f.id + ": the line it starts from isn't parallel to the sketch, so the start is flat, level with its middle."});
        f.startOffset = level(0.5 * (a + b)) + f.fromDistance;
        return;
    }
    // A plane or a face. Parallel and flat: a flat start at its level. Otherwise the start lies on it.
    const double size = [&] { // the profile's reach from the sketch's origin, for how big a plane's stand-in face must be
        double r = 0;
        for (const SkPoint& p : s.points) r = std::max(r, std::hypot(p.x, p.y));
        for (const SkEntity& e : s.entities)
            if (e.type == SkType::Circle || e.type == SkType::Arc)
                if (const SkPoint* c = findPoint(s, e.p0)) r = std::max(r, std::hypot(c->x, c->y) + e.r);
        return r + std::abs(f.c) + std::abs(f.fromDistance) + 1e-3;
    }();
    BRep_Builder bb;
    TopoDS_Shell found; // one shell, so a face the kernel split in pieces sweeps as one solid
    bb.MakeShell(found);
    int pieces = 0;
    bool parallelFlat = true;
    gp_XYZ flatAt;
    if (ref.type == PlaneRef::Plane) {
        gp_XYZ o, x, n;
        bool have = true;
        if (ref.key == "0") { o = gp_XYZ(0, 0, 0); x = gp_XYZ(1, 0, 0); n = gp_XYZ(0, 0, 1); }
        else if (ref.key == "1") { o = gp_XYZ(0, 0, 0); x = gp_XYZ(1, 0, 0); n = gp_XYZ(0, -1, 0); }
        else if (ref.key == "2") { o = gp_XYZ(0, 0, 0); x = gp_XYZ(0, 1, 0); n = gp_XYZ(1, 0, 0); }
        else {
            have = false;
            for (const RefPlane& p : planes)
                if (p.id == ref.key) {
                    o = gp_XYZ(p.origin[0], p.origin[1], p.origin[2]);
                    x = gp_XYZ(p.x[0], p.x[1], p.x[2]);
                    n = x.Crossed(gp_XYZ(p.y[0], p.y[1], p.y[2]));
                    have = true;
                }
        }
        if (!have) return fromSketch("the plane it starts from no longer exists, or comes after it.");
        n.Normalize();
        const double along = std::abs(n.Dot(N.XYZ()));
        if (along > 1 - 1e-9) { f.startOffset = level(o) + f.fromDistance; return; }
        if (along < 0.05) return fromSketch("the plane it starts from runs along the extrude's direction, so the extrude can't start on it.");
        // A face on the plane, around where the extrude crosses it, big enough to hold the profile's footprint.
        const double t = (o - start).Dot(n) / N.XYZ().Dot(n);
        const gp_XYZ centre = start + N.XYZ() * t;
        const double half = 4 * size / along;
        const gp_Pln pln(gp_Pnt(centre * scale), gp_Dir(n));
        bb.Add(found, BRepBuilderAPI_MakeFace(pln, -half * scale, half * scale, -half * scale, half * scale).Face());
        pieces = 1;
        parallelFlat = false;
    } else {
        for (const FaceRec& r : faces) {
            if (r.root != ref.key) continue;
            bb.Add(found, r.face);
            ++pieces;
            BRepAdaptor_Surface surf(r.face);
            if (surf.GetType() == GeomAbs_Plane && std::abs(surf.Plane().Axis().Direction().XYZ().Dot(N.XYZ())) > 1 - 1e-9) flatAt = surf.Plane().Location().XYZ() / scale;
            else parallelFlat = false;
        }
        if (!pieces) return fromSketch("the face it starts from isn't there before this feature.");
        if (parallelFlat) { f.startOffset = level(flatAt) + f.fromDistance; return; }
    }
    if (f.endType != Feature::EndDistance) { // only a Blind end follows the surface: the others start flat, at its middle
        Bnd_Box box;
        BRepBndLib::Add(found, box);
        double x0, y0, z0, x1, y1, z1;
        box.Get(x0, y0, z0, x1, y1, z1);
        issues.push_back({Issue::Warn, f.id + ": only a Blind end can start on a curved or slanted surface, so it starts flat, level with the surface's middle."});
        f.startOffset = level(gp_XYZ(0.5 * (x0 + x1), 0.5 * (y0 + y1), 0.5 * (z0 + z1)) / scale) + f.fromDistance;
        return;
    }
    gp_Trsf moved;
    moved.SetTranslation(gp_Vec(N) * (f.fromDistance * scale));
    surface = std::abs(f.fromDistance) > 1e-12 ? BRepBuilderAPI_Transform(found, moved, true).Shape() : TopoDS_Shape(found);
}

void extrudeEnd(Feature& f, const Sketch& s, const TopoDS_Shape& shape, const std::vector<FaceRec>& faces, const std::vector<RefPlane>& planes, double scale, std::vector<Issue>& issues, EndTarget* endTarget) {
    if (endTarget) *endTarget = {};
    if (f.endType == Feature::EndDistance) return;
    if (f.endMirrored) { // the first side worked out again, quietly, then turned over where it starts
        std::vector<Issue> said;
        f.endMirrored = false;
        f.c = -f.c;
        extrudeEnd(f, s, shape, faces, planes, scale, said, endTarget);
        f.endMirrored = true;
        f.c = -f.c;
        if (!endTarget) return;
        endTarget->flat = -endTarget->flat;
        gp_Dir X, Y, N;
        gp_XYZ base;
        planeAxes(s, X, Y, N, base);
        const gp_XYZ at = (base + N.XYZ() * (s.offset + f.startOffset)) * scale, along = extrudeAlong(f, N);
        const bool square = (along - N.XYZ()).Modulus() < 1e-12;
        gp_Trsf mirror;
        mirror.SetMirror(gp_Ax2(gp_Pnt(at), N, X));
        gp_GTrsf slanted; // along a direction of its own, every point crosses the start along that direction
        if (!square) {
            for (int i = 1; i <= 3; ++i) for (int j = 1; j <= 3; ++j) slanted.SetValue(i, j, (i == j ? 1.0 : 0.0) - 2 * along.Coord(i) * N.XYZ().Coord(j));
            slanted.SetTranslationPart(along * (2 * at.Dot(N.XYZ())));
        }
        for (TopoDS_Shape* t : {&endTarget->shape, &endTarget->wide, &endTarget->extended, &endTarget->next})
            if (!t->IsNull()) *t = square ? BRepBuilderAPI_Transform(*t, mirror, true).Shape() : BRepBuilderAPI_GTransform(*t, slanted, true).Shape();
        return;
    }
    // Everything counts from where it starts (extrudeStart), the sketch plane unless it's offset.
    const double shift = f.startOffset;
    if (f.endType == Feature::EndMidPlane) { f.startOffset = shift - 0.5 * f.c; return; } // its depth, half each side of the start
    gp_Dir X, Y, N;
    gp_XYZ base;
    planeAxes(s, X, Y, N, base);
    const gp_XYZ start = base + N.XYZ() * (s.offset + shift);
    // Up to next starts as through all, and the build trims it back to the first surfaces it meets (trimToNext).
    if (f.endType == Feature::EndThrough || f.endType == Feature::EndThroughBoth || f.endType == Feature::EndUpToNext) {
        if (shape.IsNull()) { issues.push_back({Issue::Warn, f.id + (f.endType == Feature::EndUpToNext ? ": there's nothing to stop at yet, so it uses its depth." : ": there's nothing to go through yet, so it uses its depth.")}); return; }
        Bnd_Box box;
        BRepBndLib::Add(shape, box);
        double x0, y0, z0, x1, y1, z1;
        box.Get(x0, y0, z0, x1, y1, z1);
        // Far enough from the sketch, wherever it is, to clear every corner of the part.
        double reach = 0;
        for (double x : {x0, x1}) for (double y : {y0, y1}) for (double z : {z0, z1})
            reach = std::max(reach, std::abs((gp_XYZ(x, y, z) / scale - start).Dot(N.XYZ())));
        reach = std::max(reach * 1.01, 1e-3);
        if (endTarget && f.endType == Feature::EndUpToNext) endTarget->next = shape;
        if (f.endType != Feature::EndThroughBoth) f.c = f.c < 0 ? -reach : reach;
        else { f.startOffset = shift - reach; f.c = 2 * reach; }
        return;
    }
    // Up to a vertex, surfaces or a body. The depth counts from the start; the offset moves the target along the way the
    // extrude goes, past it when positive.
    auto level = [&](const gp_XYZ& p) { return (p - start).Dot(N.XYZ()); };
    auto useFallback = [&](const std::string& why) {
        issues.push_back({Issue::Warn, f.id + ": " + why + " It uses a depth of " + std::to_string(std::abs(f.c) > 1e-7 ? f.c : 1) + " instead."});
        f.c = std::abs(f.c) > 1e-7 ? f.c : 1;
    };
    auto flatAt = [&](double L) { // a flat end at this level, moved by the offset
        const double way = L < 0 ? -1.0 : 1.0;
        const double depth = L + way * f.endOffset;
        if (std::abs(depth) < 1e-9) { useFallback("what it goes up to is level with where it starts."); return; }
        f.c = depth;
    };
    // The faces of a target as one shape, in meters, and how far its bounding box reaches along the extrude.
    auto reachOf = [&](const TopoDS_Shape& target, double& centre, double& far) {
        Bnd_Box box;
        BRepBndLib::Add(target, box);
        double x0, y0, z0, x1, y1, z1;
        box.Get(x0, y0, z0, x1, y1, z1);
        centre = level(gp_XYZ(0.5 * (x0 + x1), 0.5 * (y0 + y1), 0.5 * (z0 + z1)) / scale);
        far = 0;
        for (double x : {x0, x1}) for (double y : {y0, y1}) for (double z : {z0, z1}) far = std::max(far, std::abs(level(gp_XYZ(x, y, z) / scale)));
    };
    // A target the end must follow: the extrude is made long enough to cross it, the way it lies, and the build cuts it
    // back to the target (moved by the offset).
    auto followTarget = [&](const TopoDS_Shape& target, const TopoDS_Shape& wide = TopoDS_Shape()) {
        double centre, far;
        reachOf(target, centre, far);
        const double way = std::abs(centre) > 1e-9 ? (centre < 0 ? -1.0 : 1.0) : (f.c < 0 ? -1.0 : 1.0);
        if (!wide.IsNull()) { double middle, reach; reachOf(wide, middle, reach); far = std::max(far, reach); }
        gp_Trsf moved;
        moved.SetTranslation(gp_Vec(N) * (way * f.endOffset * scale));
        auto placed = [&](const TopoDS_Shape& t) { return std::abs(f.endOffset) > 1e-12 && !t.IsNull() ? BRepBuilderAPI_Transform(t, moved, true).Shape() : t; };
        f.c = way * (std::max(far + std::abs(f.endOffset), 1e-3) * 1.05 + 1e-3);
        if (endTarget) { endTarget->shape = placed(target); endTarget->wide = placed(wide); }
    };
    // The surface body holding a face, null when it's a solid's. Its shells aren't in any solid; a lone face is a body too.
    auto sheetOf = [&](const TopoDS_Face& face) {
        for (TopExp_Explorer sh(shape, TopAbs_SHELL, TopAbs_SOLID); sh.More(); sh.Next())
            for (TopExp_Explorer fe(sh.Current(), TopAbs_FACE); fe.More(); fe.Next()) if (fe.Current().IsSame(face)) return sh.Current();
        for (TopExp_Explorer fe(shape, TopAbs_FACE, TopAbs_SHELL); fe.More(); fe.Next()) if (fe.Current().IsSame(face)) return fe.Current();
        return TopoDS_Shape();
    };
    if (f.planeRefs.empty()) { useFallback(f.endType == Feature::EndReference ? "choose a vertex to go up to." : f.endType == Feature::EndUpToBody ? "choose a body to go up to." : "choose the surfaces to go up to."); return; }
    if (f.endType == Feature::EndReference) { // up to a vertex: a flat end at its level
        PlaneRef& ref = f.planeRefs[0];
        if (ref.type != PlaneRef::Point) { useFallback("Up to vertex needs a point."); return; }
        const gp_XYZ hint(ref.hint[0], ref.hint[1], ref.hint[2]);
        gp_XYZ target;
        double best = 1e300;
        for (const gp_XYZ& p : pointsForKey(shape, faces, ref.key, scale)) {
            const double d = (p - hint).Modulus();
            if (d < best) { best = d; target = p; }
        }
        if (best == 1e300) { useFallback("the vertex it goes up to isn't there before this feature."); return; }
        for (int i = 0; i < 3; ++i) ref.hint[i] = target.Coord(i + 1);
        flatAt(level(target));
        return;
    }
    if (f.endType == Feature::EndUpToBody) { // the solid or surface body holding the picked face
        if (shape.IsNull()) { useFallback("there's no body to go up to yet."); return; }
        const std::string& root = f.planeRefs[0].key;
        for (TopExp_Explorer solid(shape, TopAbs_SOLID); solid.More(); solid.Next())
            for (TopExp_Explorer fe(solid.Current(), TopAbs_FACE); fe.More(); fe.Next())
                for (const FaceRec& r : faces)
                    if (r.root == root && r.face.IsSame(fe.Current())) { followTarget(solid.Current()); return; }
        for (const FaceRec& r : faces)
            if (r.root == root)
                if (const TopoDS_Shape sheet = sheetOf(r.face); !sheet.IsNull()) { followTarget(sheet); return; }
        useFallback("the body it goes up to isn't there before this feature.");
        return;
    }
    // Up to surfaces: planes and faces. Flat ones parallel to the sketch, all at one level, give a flat end; anything
    // else is followed.
    const double size = [&] { // the profile's reach from the sketch's origin, for how big a plane's stand-in face must be
        double r = 0;
        for (const SkPoint& p : s.points) r = std::max(r, std::hypot(p.x, p.y));
        for (const SkEntity& e : s.entities)
            if (e.type == SkType::Circle || e.type == SkType::Arc)
                if (const SkPoint* c = findPoint(s, e.p0)) r = std::max(r, std::hypot(c->x, c->y) + e.r);
        return r + 1e-3;
    }();
    BRep_Builder bb;
    TopoDS_Shell shell;
    bb.MakeShell(shell);
    TopTools_IndexedMapOfShape sheets; // the surface bodies of several faces that picked faces belong to
    int pieces = 0;
    bool allFlat = true, onePlane = true; // onePlane: every pick is a face on this same plane
    gp_Pln picked;
    double flatLevel = 0;
    bool haveLevel = false;
    auto noteFlat = [&](double L) {
        if (!haveLevel) { flatLevel = L; haveLevel = true; }
        else if (std::abs(L - flatLevel) > 1e-9) allFlat = false;
    };
    for (PlaneRef& ref : f.planeRefs) {
        if (ref.type == PlaneRef::Plane) {
            onePlane = false; // already as big as it needs to be
            gp_XYZ o, n;
            bool have = true;
            if (ref.key == "0") { o = gp_XYZ(0, 0, 0); n = gp_XYZ(0, 0, 1); }
            else if (ref.key == "1") { o = gp_XYZ(0, 0, 0); n = gp_XYZ(0, -1, 0); }
            else if (ref.key == "2") { o = gp_XYZ(0, 0, 0); n = gp_XYZ(1, 0, 0); }
            else {
                have = false;
                for (const RefPlane& p : planes)
                    if (p.id == ref.key) {
                        o = gp_XYZ(p.origin[0], p.origin[1], p.origin[2]);
                        n = gp_XYZ(p.x[0], p.x[1], p.x[2]).Crossed(gp_XYZ(p.y[0], p.y[1], p.y[2]));
                        have = true;
                    }
            }
            if (!have || n.Modulus() < 1e-12) { issues.push_back({Issue::Warn, f.id + ": a plane it goes up to no longer exists, or comes after it."}); continue; }
            n.Normalize();
            const double along = std::abs(n.Dot(N.XYZ()));
            if (along < 0.05) { issues.push_back({Issue::Warn, f.id + ": a plane it goes up to runs along the extrude, so it can't stop there."}); continue; }
            if (along > 1 - 1e-9) noteFlat(level(o)); else allFlat = false;
            // A face on the plane, around where the extrude crosses it, big enough to hold the profile's footprint.
            const double t = (o - start).Dot(n) / N.XYZ().Dot(n);
            const gp_XYZ centre = start + N.XYZ() * t;
            const double half = 4 * size / along + 4 * std::abs(t);
            bb.Add(shell, BRepBuilderAPI_MakeFace(gp_Pln(gp_Pnt(centre * scale), gp_Dir(n)), -half * scale, half * scale, -half * scale, half * scale).Face());
            ++pieces;
            continue;
        }
        if (ref.type != PlaneRef::Face) { issues.push_back({Issue::Warn, f.id + ": Up to surface takes faces and planes; a " + std::string(ref.type == PlaneRef::Point ? "point" : "line") + " is left out."}); continue; }
        int found = 0;
        for (const FaceRec& r : faces) {
            if (r.root != ref.key) continue;
            {
                BRepAdaptor_Surface on(r.face);
                if (on.GetType() != GeomAbs_Plane) onePlane = false;
                else if (!pieces) picked = on.Plane();
                else if (std::abs(on.Plane().Axis().Direction().Dot(picked.Axis().Direction())) < 1 - 1e-9 || picked.Distance(on.Plane().Location()) > 1e-7) onePlane = false;
            }
            bb.Add(shell, r.face);
            ++found;
            ++pieces;
            if (const TopoDS_Shape sheet = sheetOf(r.face); !sheet.IsNull() && sheet.ShapeType() == TopAbs_SHELL) {
                TopTools_IndexedMapOfShape all;
                TopExp::MapShapes(sheet, TopAbs_FACE, all);
                if (all.Extent() > 1) sheets.Add(sheet);
            }
            BRepAdaptor_Surface surf(r.face);
            if (surf.GetType() == GeomAbs_Plane && std::abs(surf.Plane().Axis().Direction().XYZ().Dot(N.XYZ())) > 1 - 1e-9) noteFlat(level(surf.Plane().Location().XYZ() / scale));
            else allFlat = false;
        }
        if (!found) issues.push_back({Issue::Warn, f.id + ": face " + ref.key + " it goes up to isn't there before this feature. The reference is kept."});
    }
    if (!pieces) { useFallback("none of the surfaces it goes up to are there."); return; }
    // A face of a knitted surface stands for the surface where it doesn't cover the profile itself, as in SolidWorks.
    TopoDS_Shape wide;
    if (!sheets.IsEmpty()) {
        TopoDS_Compound all;
        bb.MakeCompound(all);
        for (TopExp_Explorer e(shell, TopAbs_FACE); e.More(); e.Next()) {
            bool inSheet = false;
            for (int i = 1; i <= sheets.Extent() && !inSheet; ++i)
                for (TopExp_Explorer fe(sheets(i), TopAbs_FACE); fe.More() && !inSheet; fe.Next()) inSheet = fe.Current().IsSame(e.Current());
            if (!inSheet) bb.Add(all, e.Current());
        }
        for (int i = 1; i <= sheets.Extent(); ++i) bb.Add(all, sheets(i));
        wide = all;
    }
    if (allFlat && haveLevel) {
        if (wide.IsNull() || !endTarget) { flatAt(flatLevel); return; }
        Feature flat = f;
        const double way = flatLevel < 0 ? -1.0 : 1.0;
        if (std::abs(flatLevel + way * f.endOffset) < 1e-9) { flatAt(flatLevel); return; }
        followTarget(shell, wide);
        endTarget->flat = flatLevel + way * flat.endOffset;
        return;
    }
    followTarget(shell, wide);
    // One flat face is carried on where the profile reaches past its edges, as in SolidWorks: a bar a hair past a beam's
    // edge still stops on the beam's plane.
    if (!onePlane || !endTarget) return;
    const gp_XYZ n = picked.Axis().Direction().XYZ(), o = picked.Location().XYZ() / scale;
    const double along = std::abs(n.Dot(N.XYZ()));
    if (along < 0.05) return;
    const double t = (o - start).Dot(n) / N.XYZ().Dot(n), half = 4 * size / along + 4 * std::abs(t), way = f.c < 0 ? -1.0 : 1.0;
    const gp_XYZ centre = start + N.XYZ() * (t + way * f.endOffset);
    endTarget->extended = BRepBuilderAPI_MakeFace(gp_Pln(gp_Pnt(centre * scale), gp_Dir(n)), -half * scale, half * scale, -half * scale, half * scale).Face();
    const double reach = (std::abs(t) + 2 * size * std::sqrt(std::max(0.0, 1 - along * along)) / along + std::abs(f.endOffset)) * 1.05 + 1e-3;
    f.c = way * std::max(std::abs(f.c), reach); // long enough to cross it all over the profile
}

namespace { std::string pathWire(const Feature& f, const Sketch& s, double scale, TopoDS_Wire& out, const std::string& what = "path"); }
bool computePlane(Feature& f, const TopoDS_Shape& shape, const std::vector<FaceRec>& faces, const std::vector<RefPlane>& planes, double scale, RefPlane& out, std::string* why, const std::vector<RefAxis>* axes, const Part* part) {
    struct Flat { gp_XYZ origin, x, normal; bool loose = false; }; // loose: x is only how the kernel laid out a face, which an edit can change
    struct Round { gp_XYZ at, dir; double r; TopoDS_Face face; }; // a curved face; a cylinder's or cone's axis and radius, before scale
    struct Item { char kind; size_t at; int rel; gp_XYZ view; }; // a reference: P point, L line, C curve, F flat, R curved face
    std::vector<gp_XYZ> points;
    std::vector<std::pair<gp_XYZ, gp_XYZ>> lines;
    std::vector<Flat> flats;
    std::vector<Round> rounds;
    std::vector<TopoDS_Edge> curves; // edges and sketch curves that aren't straight, at full scale
    std::vector<Item> items;
    auto note = [&](const PlaneRef& ref) { // what the last reference turned out to be
        size_t noted[5] = {0, 0, 0, 0, 0};
        const char kinds[] = "PLCFR";
        for (const Item& i : items) ++noted[std::string(kinds).find(i.kind)];
        const size_t now[5] = {points.size(), lines.size(), curves.size(), flats.size(), rounds.size()};
        for (int k = 0; k < 5; ++k) if (now[k] > noted[k]) items.push_back({kinds[k], noted[k], ref.rel, gp_XYZ(ref.view[0], ref.view[1], ref.view[2])});
    };
    const PlaneRef* last = nullptr;
    auto fail = [&](const std::string& text) { if (why) *why = text; return false; };
    for (PlaneRef& ref : f.planeRefs) {
        if (last) note(*last);
        last = &ref;
        const gp_XYZ near(ref.hint[0], ref.hint[1], ref.hint[2]);
        // A sketch's point or line: where it is now, so the plane follows the sketch.
        std::string sketchId;
        int item = 0;
        auto onSketch = [&](const Sketch& s, int point) {
            const SkPoint* p = findPoint(s, point);
            double w[3];
            sketchToWorld(s, p->x, p->y, scale, w, p->z);
            return gp_XYZ(w[0], w[1], w[2]) / scale;
        };
        if (ref.type == PlaneRef::Point && parseSketchPointKey(ref.key, sketchId, item)) {
            const Sketch* s = part ? findSketch(*part, sketchId) : nullptr;
            if (!s || !findPoint(*s, item)) return fail("a sketch point it uses no longer exists.");
            points.push_back(onSketch(*s, item));
            continue;
        }
        if (ref.type == PlaneRef::Edge && parseSketchCurveKey(ref.key, sketchId, item)) {
            const Sketch* s = part ? findSketch(*part, sketchId) : nullptr;
            const SkEntity* e = s ? findEntity(*s, item) : nullptr;
            if (!e) return fail("a sketch line it uses no longer exists.");
            if (e->type != SkType::Line) { // a curve: for the plane normal to it at a point
                Sketch one = *s;
                one.entities = {*e};
                one.entities[0].construction = false;
                TopoDS_Wire wire;
                if (!pathWire(f, one, scale, wire).empty()) return fail("a sketch curve it uses can't be worked out.");
                TopExp_Explorer ex(wire, TopAbs_EDGE);
                if (!ex.More()) return fail("a sketch curve it uses has no length.");
                curves.push_back(TopoDS::Edge(ex.Current()));
                continue;
            }
            lines.push_back({onSketch(*s, e->p0), onSketch(*s, e->p1)});
            continue;
        }
        if (ref.type == PlaneRef::Point) {
            gp_XYZ best;
            double bestD = 1e300;
            for (const gp_XYZ& p : pointsForKey(shape, faces, ref.key, scale)) {
                const double d = (p - near).Modulus();
                if (d < bestD) { bestD = d; best = p; }
            }
            if (bestD == 1e300) return fail("a corner it uses no longer exists.");
            for (int i = 0; i < 3; ++i) ref.hint[i] = best.Coord(i + 1);
            points.push_back(best);
        } else if (ref.type == PlaneRef::Edge) {
            std::pair<gp_XYZ, gp_XYZ> best;
            double bestD = 1e300, bestCurveD = 1e300;
            TopoDS_Edge bestCurve;
            for (const TopoDS_Edge& e : edgesWithKey(shape, faces, ref.key)) {
                BRepAdaptor_Curve c(e);
                const gp_XYZ a = c.Value(c.FirstParameter()).XYZ() / scale, b = c.Value(c.LastParameter()).XYZ() / scale;
                const gp_XYZ mid = c.Value((c.FirstParameter() + c.LastParameter()) * 0.5).XYZ() / scale;
                if (c.GetType() != GeomAbs_Line) { // a curved edge: for the plane normal to it at a point
                    const double d = (mid - near).Modulus();
                    if (d < bestCurveD) { bestCurveD = d; bestCurve = e; }
                    continue;
                }
                const double d = ((a + b) * 0.5 - near).Modulus();
                if (d < bestD) { bestD = d; best = {a, b}; }
            }
            if (bestD == 1e300 && bestCurveD < 1e300) {
                BRepAdaptor_Curve c(bestCurve);
                const gp_XYZ mid = c.Value((c.FirstParameter() + c.LastParameter()) * 0.5).XYZ() / scale;
                for (int i = 0; i < 3; ++i) ref.hint[i] = mid.Coord(i + 1);
                curves.push_back(bestCurve);
                continue;
            }
            if (bestD == 1e300) return fail("the edge it uses no longer exists.");
            const gp_XYZ middle = (best.first + best.second) * 0.5;
            for (int i = 0; i < 3; ++i) ref.hint[i] = middle.Coord(i + 1);
            lines.push_back(best);
        } else if (ref.type == PlaneRef::Axis) { // an axis counts as a line through it
            gp_XYZ at, dir;
            if (!axisLine(ref.key, faces, axes ? *axes : std::vector<RefAxis>{}, scale, at, dir)) return fail("the axis it uses no longer exists, or comes after it.");
            lines.push_back({at, at + dir});
        } else if (ref.type == PlaneRef::Face) {
            bool found = false;
            for (const FaceRec& r : faces) {
                if (r.root != ref.key) continue;
                BRepAdaptor_Surface surf(r.face);
                if (surf.GetType() == GeomAbs_Cylinder) { // for a plane tangent to it
                    const gp_Cylinder c = surf.Cylinder();
                    rounds.push_back({c.Location().XYZ() / scale, c.Axis().Direction().XYZ(), c.Radius() / scale, r.face});
                    found = true;
                    break;
                }
                Sketch frame;
                if (!sketchAttachToFace(frame, r.face, r.root, scale, false)) { // any other curved face: tangent to it at a point
                    Round c{gp_XYZ(0, 0, 0), gp_XYZ(0, 0, 1), 0, r.face};
                    if (surf.GetType() == GeomAbs_Cone) c = {surf.Cone().Location().XYZ() / scale, surf.Cone().Axis().Direction().XYZ(), surf.Cone().RefRadius() / scale, r.face};
                    rounds.push_back(c);
                    found = true;
                    break;
                }
                const gp_XYZ x(frame.xdir[0], frame.xdir[1], frame.xdir[2]), y(frame.ydir[0], frame.ydir[1], frame.ydir[2]);
                flats.push_back({gp_XYZ(frame.origin[0], frame.origin[1], frame.origin[2]), x, x.Crossed(y), true});
                found = true;
                break;
            }
            if (!found) return fail("the face it uses no longer exists.");
        } else {
            if (ref.key.rfind(kSketchPlanePrefix, 0) == 0) { // a sketch picked whole: the plane it's drawn on, where it is now
                const Sketch* s = part ? findSketch(*part, ref.key.substr(std::string(kSketchPlanePrefix).size())) : nullptr;
                if (!s) return fail("the sketch it uses no longer exists.");
                double o[3], u[3], v[3];
                sketchToWorld(*s, 0, 0, scale, o); sketchToWorld(*s, 1, 0, scale, u); sketchToWorld(*s, 0, 1, scale, v);
                const gp_XYZ at = gp_XYZ(o[0], o[1], o[2]) / scale, x = gp_XYZ(u[0], u[1], u[2]) / scale - at, y = gp_XYZ(v[0], v[1], v[2]) / scale - at;
                flats.push_back({at, x, x.Crossed(y)});
            } else if (ref.key == "0") flats.push_back({gp_XYZ(0, 0, 0), gp_XYZ(1, 0, 0), gp_XYZ(0, 0, 1)});
            else if (ref.key == "1") flats.push_back({gp_XYZ(0, 0, 0), gp_XYZ(1, 0, 0), gp_XYZ(0, -1, 0)});
            else if (ref.key == "2") flats.push_back({gp_XYZ(0, 0, 0), gp_XYZ(0, 1, 0), gp_XYZ(1, 0, 0)});
            else {
                bool found = false;
                for (const RefPlane& p : planes) {
                    if (p.id != ref.key) continue;
                    const gp_XYZ x(p.x[0], p.x[1], p.x[2]), y(p.y[0], p.y[1], p.y[2]);
                    flats.push_back({gp_XYZ(p.origin[0], p.origin[1], p.origin[2]), x, x.Crossed(y)});
                    found = true;
                }
                if (!found) return fail("the plane it uses no longer exists.");
            }
        }
    }

    if (last) note(*last);
    // SolidWorks' Reference Geometry > Plane: each reference holds the plane by one relation (PlaneRef::Rel), and all of
    // them together must leave exactly one plane. A relation asks for one or more of: the plane's normal (`fixed`), a
    // direction lying in it (`along`), a point on it (`through`), or an angle to another plane. Two points on it give a
    // direction in it, so any mix of references is solved the same way, with no list of allowed pairs.
    if (items.empty()) return fail("choose what defines it: a point, an edge, a sketch curve, an axis, a face or a plane.");
    const size_t nP = points.size(), nL = lines.size(), nC = curves.size(), nF = flats.size(), nR = rounds.size();
    auto curveClosed = [&](const TopoDS_Edge& e) { BRepAdaptor_Curve c(e); return c.IsClosed() || c.Value(c.FirstParameter()).Distance(c.Value(c.LastParameter())) < 1e-9; };
    int mids = 0;
    bool onScreen = false;
    for (const Item& i : items) { mids += i.kind == 'F' && i.rel == PlaneRef::Mid; onScreen |= i.rel == PlaneRef::Screen; }
    for (Item& i : items) {
        if (i.rel != PlaneRef::Auto) continue; // the user's choice; otherwise the likeliest for what's picked
        if (i.kind == 'P') i.rel = PlaneRef::Coincident;
        else if (i.kind == 'L') i.rel = nP == 1 && items.size() == 2 && !onScreen ? PlaneRef::Perpendicular : PlaneRef::Coincident;
        else if (i.kind == 'C') i.rel = nP || (items.size() == 1 && !curveClosed(curves[i.at])) ? PlaneRef::Perpendicular : PlaneRef::Coincident;
        else if (i.kind == 'R') i.rel = PlaneRef::Tangent;
        else if (items.size() == 1) i.rel = PlaneRef::Offset;
        else if (nF == 2 && items.size() == 2) {
            const Item& other = &i == &items[0] ? items[1] : items[0];
            i.rel = other.rel == PlaneRef::Auto || other.rel == PlaneRef::Mid || &i == &items[1] && mids ? PlaneRef::Mid : PlaneRef::Perpendicular;
            if (i.rel == PlaneRef::Mid) ++mids;
        }
        else if (nR || (nF == 1 && nP == 1 && items.size() == 2)) i.rel = PlaneRef::Parallel;
        else if (nF == 1 && nL == 1 && items.size() == 2) i.rel = PlaneRef::Angle;
        else i.rel = PlaneRef::Perpendicular;
    }
    for (size_t i = 0; i < items.size() && i < 3; ++i) out.rels[i] = items[i].rel;

    gp_XYZ origin, normal, x(0, 0, 0); // x: the way its sideways axis should run, when something says
    bool tangent = false;              // it has another side: the tangent's, the curve's other end, the other bisector
    auto unit = [](gp_XYZ v) { const double l = v.Modulus(); return l < 1e-12 ? gp_XYZ(0, 0, 0) : v / l; };

    if (mids) {
        if (mids != 2 || items.size() != 2) return fail("Mid plane takes two flat faces or planes, and nothing else.");
        gp_XYZ n1 = flats[0].normal.Normalized(), n2 = flats[1].normal.Normalized();
        if (n1.Dot(n2) < 0) n2.Reverse();
        tangent = n1.Crossed(n2).SquareModulus() > 1e-12; // two planes that cross have two bisectors
        if (tangent && f.otherSide) n2.Reverse();
        const gp_XYZ middle = (flats[0].origin + flats[1].origin) * 0.5, along = n1.Crossed(n2);
        origin = middle;
        if (tangent) { // it halves the angle, through the line where they meet
            const double d1 = n1.Dot(flats[0].origin), d2 = n2.Dot(flats[1].origin);
            const gp_XYZ onBoth = (n2.Crossed(along) * d1 + along.Crossed(n1) * d2) / along.SquareModulus();
            origin = onBoth + along * ((middle - onBoth).Dot(along) / along.SquareModulus());
        }
        normal = n1 + n2;
        x = flats[0].x;
    } else if (nR) {
        if (nR > 1 || items.size() > 2) return fail("a plane tangent to a curved face takes one more reference: a point, a line along it, or a flat face or plane.");
        const Round& c = rounds[0];
        BRepAdaptor_Surface surf(c.face);
        const GeomAbs_SurfaceType type = surf.GetType();
        if (nP) {
            const Item& pointItem = items[0].kind == 'P' ? items[0] : items[1];
            gp_XYZ d = points[0] - c.at;
            d -= c.dir * d.Dot(c.dir);
            const double dist = d.Modulus();
            if (type == GeomAbs_Cylinder && pointItem.rel != PlaneRef::Project) {
                // One of the two lines from the point that just touch the cylinder's circle, in its cross-section.
                if (dist < c.r * (1 - 1e-9)) return fail("its point is inside the cylinder, so no plane through it can be tangent. Project puts the point on the cylinder instead.");
                const gp_XYZ toward = d / dist, side = c.dir.Crossed(toward);
                const double angle = std::acos(std::min(1.0, c.r / dist)) * (f.otherSide ? -1 : 1);
                normal = toward * std::cos(angle) + side * std::sin(angle);
                origin = c.at + normal * c.r + c.dir * (points[0] - c.at).Dot(c.dir);
                x = c.dir;
                tangent = dist > c.r * (1 + 1e-7);
            } else { // where the point lands on the face, as SolidWorks' Project
                const Handle(Geom_Surface) geom = BRep_Tool::Surface(c.face);
                GeomAPI_ProjectPointOnSurf proj(gp_Pnt(points[0] * scale), geom);
                if (geom.IsNull() || proj.NbPoints() < 1) return fail("its point can't be projected onto the face.");
                double u = 0, v = 0;
                proj.LowerDistanceParameters(u, v);
                GeomLProp_SLProps props(geom, u, v, 2, 1e-9); // also right at a sphere's poles, where a plain cross product is zero
                if (!props.IsNormalDefined()) return fail("the face has no single tangent plane at that point.");
                normal = props.Normal().XYZ();
                if (c.face.Orientation() == TopAbs_REVERSED) normal.Reverse();
                origin = props.Value().XYZ() / scale;
                x = props.D1U().XYZ();
            }
        } else if (nL) {
            const gp_XYZ d = unit(lines[0].second - lines[0].first);
            if (type != GeomAbs_Cylinder || d.Crossed(c.dir).Modulus() > 1e-6) return fail("a line for a tangent plane must run along a cylinder's axis.");
            gp_XYZ off = lines[0].first - c.at;
            off -= c.dir * off.Dot(c.dir);
            const double dist = off.Modulus();
            if (dist < c.r * (1 - 1e-9)) return fail("its line is inside the cylinder, so no plane through it can be tangent.");
            const gp_XYZ toward = off / dist, side = c.dir.Crossed(toward);
            const double angle = std::acos(std::min(1.0, c.r / dist)) * (f.otherSide ? -1 : 1);
            normal = toward * std::cos(angle) + side * std::sin(angle);
            origin = c.at + normal * c.r + c.dir * (lines[0].first - c.at).Dot(c.dir);
            x = c.dir;
            tangent = true;
        } else if (nF) {
            const Item& flatItem = items[0].kind == 'F' ? items[0] : items[1];
            const gp_XYZ n = flats[0].normal.Normalized();
            const double turn = flatItem.rel == PlaneRef::Perpendicular ? 90 : flatItem.rel == PlaneRef::Angle ? f.tiltDeg : 0;
            tangent = true;
            if (type == GeomAbs_Sphere && turn == 0) {
                normal = f.otherSide ? n.Reversed() : n;
                origin = surf.Sphere().Location().XYZ() / scale + normal * (surf.Sphere().Radius() / scale);
                x = flats[0].x;
            } else if (type == GeomAbs_Cylinder || type == GeomAbs_Cone) {
                // Tangent planes of a cylinder or cone go round its axis: the normal leans by the cone's half angle from
                // the radius it touches along. This finds the radius that gives the angle asked for.
                const double half = type == GeomAbs_Cone ? surf.Cone().SemiAngle() : 0, level = n.Dot(c.dir);
                const gp_XYZ flat = n - c.dir * level;
                const double flatL = flat.Modulus(), want = std::cos(turn * kPi / 180) * (f.otherSide ? -1 : 1);
                const double cosine = flatL < 1e-9 ? 2 : (want + std::sin(half) * level) / (std::cos(half) * flatL);
                if (std::abs(cosine) > 1 + 1e-9)
                    return fail(type == GeomAbs_Cone ? "no plane tangent to that cone makes this angle with the plane." : "a plane tangent to a cylinder can't make this angle with that plane: to be parallel to it, the plane must run along the cylinder's axis.");
                const double phi = std::acos(std::clamp(cosine, -1.0, 1.0)) * (turn < 0 ? -1 : 1) * (f.otherSide ? -1 : 1);
                const gp_XYZ a = flat / flatL, radius = a * std::cos(phi) + c.dir.Crossed(a) * std::sin(phi);
                normal = radius * std::cos(half) - c.dir * std::sin(half);
                origin = c.at + radius * c.r;
                if (type == GeomAbs_Cylinder) origin += c.dir * ((flats[0].origin - origin).Dot(c.dir)); // level with the plane's own origin
                x = turn == 0 ? flats[0].x : c.dir;
            } else return fail("a plane tangent to this face needs a point on it.");
        } else if (nC) return fail("a plane tangent to a curved face needs a point, a line, or a flat face or plane, not a curve.");
        else return fail("add a second reference: a point, a line along the face, or a flat face or plane.");
    } else {
        std::vector<gp_XYZ> fixed, along, through;
        bool turns = false;
        size_t turnsOn = 0;
        for (const Item& i : items) {
            if (i.kind == 'P') {
                through.push_back(points[i.at]);
                if (i.rel == PlaneRef::Screen) fixed.push_back(unit(i.view));
            } else if (i.kind == 'L') {
                const gp_XYZ d = unit(lines[i.at].second - lines[i.at].first);
                if (d.Modulus() < 0.5) return fail("its line has no length.");
                if (i.rel == PlaneRef::Perpendicular) {
                    fixed.push_back(d);
                    if (!nP) { through.push_back(f.otherSide ? lines[i.at].second : lines[i.at].first); tangent = true; }
                } else {
                    along.push_back(d);
                    if (x.Modulus() < 0.5) x = d;
                    if (i.rel != PlaneRef::Parallel) through.push_back(lines[i.at].first);
                }
            } else if (i.kind == 'C') {
                double t0, t1;
                const Handle(Geom_Curve) geom = BRep_Tool::Curve(curves[i.at], t0, t1);
                if (geom.IsNull()) return fail("its curve can't be worked out.");
                if (i.rel == PlaneRef::Perpendicular) { // square to it where it passes nearest the point, or at its end
                    double t = f.otherSide ? t1 : t0;
                    if (nP) {
                        const gp_Pnt to(points[0] * scale);
                        GeomAPI_ProjectPointOnCurve proj;
                        proj.Init(to, geom, t0, t1);
                        t = proj.NbPoints() > 0 ? proj.LowerDistanceParameter() : t0;
                        for (double e : {t0, t1}) if (geom->Value(e).Distance(to) < geom->Value(t).Distance(to)) t = e;
                    }
                    gp_Pnt at; gp_Vec d1;
                    geom->D1(t, at, d1);
                    const gp_XYZ d = unit(d1.XYZ());
                    if (d.Modulus() < 0.5) return fail("its curve has no direction there.");
                    fixed.push_back(d);
                    if (!nP) { through.push_back(at.XYZ() / scale); tangent = !curveClosed(curves[i.at]); }
                } else { // the plane the curve lies in
                    BRepAdaptor_Curve c(curves[i.at]);
                    gp_XYZ n, at;
                    if (c.GetType() == GeomAbs_Circle) { n = c.Circle().Axis().Direction().XYZ(); at = c.Circle().Location().XYZ() / scale; }
                    else {
                        BRepLib_FindSurface flat(curves[i.at], 1e-6, true);
                        const Handle(Geom_Plane) pl = flat.Found() ? Handle(Geom_Plane)::DownCast(flat.Surface()) : Handle(Geom_Plane)();
                        if (pl.IsNull()) return fail("its curve isn't flat, so no plane holds it. Perpendicular makes a plane square to it.");
                        n = pl->Pln().Transformed(flat.Location().Transformation()).Axis().Direction().XYZ();
                        at = geom->Value(t0).XYZ() / scale;
                    }
                    fixed.push_back(unit(n));
                    through.push_back(at);
                }
            } else {
                const Flat& flat = flats[i.at];
                const gp_XYZ n = unit(flat.normal);
                if (i.rel == PlaneRef::Perpendicular) along.push_back(n);
                else if (i.rel == PlaneRef::Angle) {
                    if (turns) return fail("only one of its references can be at an angle.");
                    turns = true;
                    turnsOn = i.at;
                } else {
                    fixed.push_back(n);
                    if (x.Modulus() < 0.5 || !nL) x = flat.x;
                    if (i.rel != PlaneRef::Parallel) through.push_back(flat.origin);
                }
            }
        }
        for (size_t i = 1; i < through.size(); ++i) // points on the plane: what joins them lies in it
            if (const gp_XYZ d = through[i] - through[0]; d.Modulus() > 1e-9) along.push_back(unit(d));
        if (!fixed.empty()) {
            normal = fixed[0];
            for (const gp_XYZ& n : fixed) if (n.Crossed(normal).Modulus() > 1e-6) return fail("its references ask it to face two different ways. Change a relation or take one out.");
            if (turns) return fail("another reference already sets which way it faces, so it can't also be at an angle.");
        } else if (!along.empty()) {
            size_t second = 0;
            for (size_t i = 1; i < along.size() && !second; ++i) if (along[0].Crossed(along[i]).Modulus() > 1e-9) second = i;
            if (second) {
                normal = unit(along[0].Crossed(along[second]));
                if (turns) return fail("its references already set which way it faces, so it can't also be at an angle.");
                if (x.Modulus() < 0.5) x = along[0];
            } else if (turns) {
                // At angle: through the line, turned about it from square to the plane. tiltDeg is the angle between the
                // two planes when the line lies in the plane (90 square, 0 parallel); otherwise it's how far it turned.
                const gp_XYZ d = along[0], nr = unit(flats[turnsOn].normal);
                gp_XYZ square = d.Crossed(nr);
                if (square.Modulus() < 1e-9) return fail("its line is square to the plane, so every plane through it is square to it: pick a point or another line instead.");
                square.Normalize();
                const double turn = (90.0 - f.tiltDeg) * kPi / 180.0;
                normal = square * std::cos(turn) + d.Crossed(square) * std::sin(turn);
                if (nL && !through.empty()) through[0] += d * (flats[turnsOn].origin - through[0]).Dot(d); // on the line, level with the plane's origin
                x = d;
            } else if (nP == 2 && items.size() == 2) normal = along[0]; // two points alone: square to the line between them
            else if (nP == 3) return fail("its three points are in a line, so they don't define a plane.");
            else if (nL == 2) return fail("its two lines are on one line, so they don't define a plane.");
            else if (nL == 1 && nP) return fail("its point is on its line, so they don't define a plane. Perpendicular makes it square to the line there.");
            else return fail("not fully defined: it can still turn. Add a point, a line, or a flat face or plane.");
        } else if (turns) return fail("At angle needs a line or an axis to turn about. Add one.");
        else if (nP == 2) return fail("its two points are in the same place.");
        else return fail("not fully defined: add two more points, or a line, a curve, or a flat face or plane.");
        for (const gp_XYZ& d : along)
            if (!(nP == 2 && items.size() == 2 && fixed.empty()) && std::abs(d.Dot(normal)) > 1e-6)
                return fail(nL == 2 && items.size() == 2 ? "its two lines don't lie in one plane." : "no plane fits all of its references at once. Change a relation or take one out.");
        if (through.empty()) return fail("not fully defined: it has a direction but no place. Add a point or a line it goes through.");
        origin = through[0];
    }
    normal = unit(normal);
    // Which way is sideways: from a line or a plane it goes by, which move with the part. Otherwise from where it was
    // before, turned only as far as the normal turned. The kernel's own choice goes by the normal's smallest component,
    // so near a diagonal the least edit swung the plane, and every sketch on it, by 90 degrees.
    bool open = (x - normal * x.Dot(normal)).Modulus() < 1e-6;
    for (const Flat& flat : flats) if (flat.loose && (x - flat.x).Modulus() == 0) open = true;
    if (open && f.framed) {
        gp_XYZ was(f.frameN[0], f.frameN[1], f.frameN[2]);
        x = gp_XYZ(f.frameX[0], f.frameX[1], f.frameX[2]);
        if (was.Dot(normal) < 0) was.Reverse(); // its line runs the other way now: turned over about its sideways axis
        x = gp_Quaternion(gp_Vec(was), gp_Vec(normal)).Multiply(gp_Vec(x)).XYZ();
    }
    x -= normal * x.Dot(normal);
    if (x.Modulus() < 1e-6) x = gp_Ax2(gp_Pnt(origin), gp_Dir(normal)).XDirection().XYZ();
    // Kept as it was first found, so going back and forth ends where it began; taken again only past 60 degrees.
    if (open && f.kind == Kind::Plane && (!f.framed || normal.Dot(gp_XYZ(f.frameN[0], f.frameN[1], f.frameN[2])) < 0.5)) {
        const gp_XYZ now = unit(x);
        f.framed = true;
        for (int i = 0; i < 3; ++i) { f.frameX[i] = now.Coord(i + 1); f.frameN[i] = normal.Coord(i + 1); }
    }

    const gp_Dir N(normal), X(x), Y = N.Crossed(X);
    origin += N.XYZ() * f.c;
    out.id = f.id;
    out.tangent = tangent;
    for (int i = 0; i < 3; ++i) {
        out.origin[i] = origin.Coord(i + 1);
        out.x[i] = X.Coord(i + 1);
        out.y[i] = Y.Coord(i + 1);
    }
    return true;
}

std::vector<std::array<double, 6>> viewTangentLines(const std::vector<FaceRec>& faces, const double view[3]) {
    std::vector<std::array<double, 6>> out;
    const gp_Dir N(view[0], view[1], view[2]);
    auto add = [&](const gp_Pnt& a, const gp_Pnt& b) { out.push_back({a.X(), a.Y(), a.Z(), b.X(), b.Y(), b.Z()}); };
    for (const FaceRec& r : faces) {
        BRepAdaptor_Surface a(r.face, true);
        std::vector<std::pair<gp_Pnt, gp_Pnt>> lines;
        if (a.GetType() == GeomAbs_Cylinder) wallLines(r.face, a, a.Cylinder().Position(), 0, N, lines);
        else if (a.GetType() == GeomAbs_Cone) wallLines(r.face, a, a.Cone().Position(), a.Cone().SemiAngle(), N, lines);
        else if (a.GetType() == GeomAbs_Sphere) {
            const gp_Ax2 frame(a.Sphere().Location(), N);
            const gp_XYZ c = frame.Location().XYZ(), x = frame.XDirection().XYZ() * a.Sphere().Radius(), y = frame.YDirection().XYZ() * a.Sphere().Radius();
            const int n = 64;
            for (int k = 0; k < n; ++k) {
                const double t0 = 2 * kPi * k / n, t1 = 2 * kPi * (k + 1) / n;
                lines.push_back({gp_Pnt(c + x * std::cos(t0) + y * std::sin(t0)), gp_Pnt(c + x * std::cos(t1) + y * std::sin(t1))});
            }
        }
        for (const auto& [from, to] : lines) add(from, to);
    }
    return out;
}

std::vector<SkOutline> skOutlines(const Sketch& s, const std::vector<FaceRec>& faces, double scale) {
    std::vector<SkOutline> out;
    std::set<std::string> roots;
    for (const FaceRec& r : faces) {
        if (!roots.insert(r.root).second) continue;
        for (const EdgeOnSketch& c : faceOutlines(s, faces, r.root, scale)) {
            SkOutline o;
            o.key = kOutlinePrefix + r.root;
            o.circle = c.circle;
            o.u0 = c.u0; o.v0 = c.v0; o.u1 = c.u1; o.v1 = c.v1; o.r = c.r;
            out.push_back(o);
        }
    }
    return out;
}

bool skIsRef(const Sketch& s, int id) {
    for (const SkRef& r : s.refs) {
        if (r.point == id || r.entity == id) return id != 0;
        if (const SkEntity* e = r.entity ? findEntity(s, r.entity) : nullptr)
            if (e->p0 == id || (e->type != SkType::Circle && e->p1 == id) || std::find(e->ctrl.begin(), e->ctrl.end(), id) != e->ctrl.end()) return true;
    }
    return false;
}

void skRemoveUnusedRefs(Sketch& s, const std::vector<int>& keep) {
    std::vector<SkRef> refs = s.refs;
    for (const SkRef& r : refs) {
        const SkEntity* e = r.entity ? findEntity(s, r.entity) : nullptr;
        std::set<int> own;
        if (r.point) own.insert(r.point);
        if (e) { own.insert(e->id); own.insert(e->p0); if (e->type != SkType::Circle) own.insert(e->p1); own.insert(e->ctrl.begin(), e->ctrl.end()); }
        bool used = false;
        for (int id : keep) if (own.count(id)) used = true;
        for (const SkConstraint& c : s.constraints) {
            // What holds the reference itself in place doesn't count as something attached to it.
            if ((c.type == ConType::Fix || c.type == ConType::Radius) && own.count(c.a)) continue;
            for (int id : skConstraintIds(c)) if (own.count(id)) used = true;
        }
        for (const SkPattern& p : s.patterns) { // a pattern runs along it, or turns around it
            if (own.count(p.dir) || own.count(p.dir2) || own.count(p.ref)) used = true;
            for (int id : p.targets) if (own.count(id)) used = true;
        }
        for (const SkEntity& k : s.entities) { // a curve drawn from a reference's point shares it
            if (k.id == r.entity) continue;
            for (int p : skCurvePoints(k)) if (own.count(p)) used = true;
        }
        const bool gone = r.point ? !findPoint(s, r.point) : !e;
        if (used && !gone) continue;
        s.refs.erase(std::remove_if(s.refs.begin(), s.refs.end(), [&](const SkRef& k) { return k.point == r.point && k.entity == r.entity; }), s.refs.end());
        if (gone) continue;
        if (r.point) skDeletePoint(s, r.point); else skDeleteEntity(s, r.entity);
    }
}

bool sketchAttachToFace(Sketch& s, const TopoDS_Face& face, const std::string& root, double scale, bool keepFrame) {
    BRepAdaptor_Surface a(face, true);
    if (a.GetType() != GeomAbs_Plane) return false;
    gp_Pln pln = a.Plane();
    gp_Dir n = pln.Axis().Direction();
    if (!pln.Direct()) n.Reverse();
    if (face.Orientation() == TopAbs_REVERSED) n.Reverse();
    gp_XYZ o;
    gp_XYZ x = pln.XAxis().Direction().XYZ();
    if (keepFrame && s.plane == 3) {
        gp_XYZ old = gp_XYZ(s.origin[0], s.origin[1], s.origin[2]) * scale;
        o = old - n.XYZ() * (old - pln.Location().XYZ()).Dot(n.XYZ());
        gp_XYZ kept(s.xdir[0], s.xdir[1], s.xdir[2]);
        kept -= n.XYZ() * kept.Dot(n.XYZ());
        if (kept.Modulus() > 1e-6) x = kept;
    } else {
        double u0, u1, v0, v1;
        BRepTools::UVBounds(face, u0, u1, v0, v1);
        o = a.Value(0.5 * (u0 + u1), 0.5 * (v0 + v1)).XYZ();
    }
    gp_Dir X(x), Y = n.Crossed(X);
    o /= scale;
    s.plane = 3;
    s.face = root;
    for (int i = 0; i < 3; ++i) {
        s.origin[i] = o.Coord(i + 1);
        s.xdir[i] = X.XYZ().Coord(i + 1);
        s.ydir[i] = Y.XYZ().Coord(i + 1);
    }
    return true;
}

namespace {
// The kernel's own curve for an ellipse or free curve, in the running direction it's stored in. False if it has no size.
template <class To3d> bool smoothEdge(const Sketch& s, const SkEntity& e, To3d to3d, const gp_Dir& N, const gp_Dir& X, const gp_Dir& Y, TopoDS_Edge& edge) {
    const SkPoint* a = findPoint(s, e.p0); const SkPoint* b = findPoint(s, e.p1);
    if (!a || !b) return false;
    const double scale = to3d(1, 0).Distance(to3d(0, 0));
    if (e.type == SkType::Ellipse) {
        double ax = b->x - a->x, ay = b->y - a->y, major = std::hypot(ax, ay), minor = e.r;
        if (major < 1e-9 || minor < 1e-9) return false;
        if (minor > major) { std::swap(major, minor); const double t = ax; ax = -ay; ay = t; } // the kernel wants the long axis first
        const gp_Dir along(X.XYZ() * ax + Y.XYZ() * ay);
        edge = BRepBuilderAPI_MakeEdge(gp_Elips(gp_Ax2(to3d(a->x, a->y), N, along), major * scale, minor * scale)).Edge();
        return true;
    }
    if (e.type == SkType::Equation) {
        std::vector<gp_Pnt> kept;
        for (size_t k = 0; k + 1 < e.eqSamples.size(); k += 2) {
            gp_Pnt p = to3d(e.eqSamples[k], e.eqSamples[k + 1]);
            if (k / 2 < e.eqZs.size()) p.Translate(gp_Vec(N) * (e.eqZs[k / 2] * scale)); // a helix rises off the sketch
            if (kept.empty() || kept.back().Distance(p) > 1e-9) kept.push_back(p);
        }
        if (kept.size() < 2) return false;
        Handle(TColgp_HArray1OfPnt) through = new TColgp_HArray1OfPnt(1, (int)kept.size());
        for (size_t k = 0; k < kept.size(); ++k) through->SetValue((int)k + 1, kept[k]);
        GeomAPI_Interpolate fit(through, false, 1e-9);
        fit.Perform();
        if (!fit.IsDone()) return false;
        edge = BRepBuilderAPI_MakeEdge(fit.Curve()).Edge();
        return true;
    }
    const std::vector<int> ids = skControlIds(e);
    TColgp_Array1OfPnt poles(1, (int)ids.size());
    for (size_t k = 0; k < ids.size(); ++k) { const SkPoint* p = findPoint(s, ids[k]); if (!p) return false; poles.SetValue((int)k + 1, to3d(p->x, p->y).Translated(gp_Vec(N) * (p->z * scale))); }
    if (poles.Length() == 2) { // a segment without handles is a plain straight edge, so what's built from it stays flat
        if (poles(1).Distance(poles(2)) < 1e-7) return false;
        edge = BRepBuilderAPI_MakeEdge(poles(1), poles(2)).Edge();
        return true;
    }
    if (e.type == SkType::Bezier) {
        if (poles.Length() > 25) return false; // the kernel's limit
        edge = BRepBuilderAPI_MakeEdge(Handle(Geom_Curve)(new Geom_BezierCurve(poles))).Edge();
        return true;
    }
    const int degree = std::min(3, poles.Length() - 1), spans = poles.Length() - degree;
    TColStd_Array1OfReal knots(1, spans + 1);
    TColStd_Array1OfInteger mults(1, spans + 1);
    for (int k = 0; k <= spans; ++k) { knots.SetValue(k + 1, double(k) / spans); mults.SetValue(k + 1, k == 0 || k == spans ? degree + 1 : 1); }
    edge = BRepBuilderAPI_MakeEdge(Handle(Geom_Curve)(new Geom_BSplineCurve(poles, knots, mults, degree))).Edge();
    return true;
}
// A line or an arc of a 3D sketch as an edge.
bool spaceEdge(const Sketch& s, const SkEntity& e, double scale, TopoDS_Edge& edge) {
    auto place = [&](int id) { double w[3] = {0, 0, 0}; if (const SkPoint* p = findPoint(s, id)) sketchToWorld(s, p->x, p->y, scale, w, p->z); return gp_Pnt(w[0], w[1], w[2]); };
    if (e.type == SkType::Line) {
        const gp_Pnt a = place(e.p0), b = place(e.p1);
        if (a.Distance(b) < 1e-7) return false;
        edge = BRepBuilderAPI_MakeEdge(a, b).Edge();
        return true;
    }
    std::vector<std::array<double, 3>> line;
    if (e.type == SkType::Arc) skSpaceOutline(s, e, line);
    if (line.size() < 3) return false;
    double m[3];
    sketchToWorld(s, line[line.size() / 2][0], line[line.size() / 2][1], scale, m, line[line.size() / 2][2]);
    GC_MakeArcOfCircle arc(place(e.p1), gp_Pnt(m[0], m[1], m[2]), place(e.p2));
    if (!arc.IsDone()) return false;
    edge = BRepBuilderAPI_MakeEdge(arc.Value()).Edge();
    return true;
}
// A sweep's path: the sketch's curves joined end to end, open or closed. Construction geometry doesn't count.
std::string pathWire(const Feature& f, const Sketch& s, double scale, TopoDS_Wire& out, const std::string& what) {
    gp_Dir X, Y, N;
    gp_XYZ base;
    planeAxes(s, X, Y, N, base);
    const gp_XYZ origin = base + N.XYZ() * s.offset;
    auto to3d = [&](double u, double v) { return gp_Pnt((origin + X.XYZ() * u + Y.XYZ() * v) * scale); };
    std::vector<const SkEntity*> left;
    for (const SkEntity& e : s.entities) if (!e.construction) left.push_back(&e);
    if (left.empty()) return f.id + ": its " + what + " sketch has no curves.";
    auto makeEdge = [&](const SkEntity& e, TopoDS_Edge& edge) {
        if (s.space && !skIsFreeCurve(e.type)) return spaceEdge(s, e, scale, edge);
        const SkPoint* a = findPoint(s, e.p0);
        if (e.type == SkType::Ellipse || skIsFreeCurve(e.type)) return smoothEdge(s, e, to3d, N, X, Y, edge);
        if (e.type == SkType::Line) {
            const SkPoint* b = findPoint(s, e.p1);
            gp_Pnt pa = to3d(a->x, a->y), pb = to3d(b->x, b->y);
            if (pa.Distance(pb) < 1e-7) return false;
            edge = BRepBuilderAPI_MakeEdge(pa, pb).Edge();
            return true;
        }
        gp_Circ circ(gp_Ax2(to3d(a->x, a->y), N, X), e.r * scale);
        if (e.type == SkType::Circle) { edge = BRepBuilderAPI_MakeEdge(circ).Edge(); return true; }
        const SkPoint* p = findPoint(s, e.p1); const SkPoint* q = findPoint(s, e.p2);
        edge = BRepBuilderAPI_MakeEdge(GC_MakeArcOfCircle(circ, to3d(p->x, p->y), to3d(q->x, q->y), true).Value()).Edge();
        return true;
    };
    // MakeWire only accepts a curve that touches what it has so far, so keep offering whatever's left until none fit.
    BRepBuilderAPI_MakeWire wire;
    bool progress = true, first = true;
    while (!left.empty() && progress) {
        progress = false;
        for (size_t i = 0; i < left.size(); ++i) {
            TopoDS_Edge edge;
            if (!makeEdge(*left[i], edge)) return f.id + ": a curve in its " + what + " has no length.";
            wire.Add(edge);
            if (wire.IsDone()) { left.erase(left.begin() + i); progress = true; first = false; break; }
            if (first) return f.id + ": its " + what + " can't be used.";
        }
    }
    if (!left.empty()) return f.id + ": its " + what + "'s curves don't form one connected chain.";
    out = wire.Wire();
    return {};
}
} // namespace
std::string sketchPathWire(const Feature& f, const Sketch& s, double scale, TopoDS_Wire& out, const char* what) { return pathWire(f, s, scale, out, what); }
namespace {

// --- Areas: what a sketch's curves split its plane into, as SolidWorks' Selected contours picks them ---
struct RegionArea { std::string key; bool automatic = false; TopoDS_Face face; double u = 0, v = 0; };
struct RegionSplit {
    std::vector<RegionArea> areas;
    TopTools_IndexedMapOfShape pieces; // the curves' pieces, cut where they cross or meet
    std::vector<int> owner;            // each piece's sketch curve, by its index in pieces - 1
    double size = 1;                   // the curves' extent, for tolerances
};

// A sketch curve's edge running its own way: a line from p0, an arc from p1, circles and ellipses counterclockwise.
template <class To3d> bool curveEdge(const Sketch& s, const SkEntity& e, To3d to3d, const gp_Dir& N, const gp_Dir& X, const gp_Dir& Y, double scale, TopoDS_Edge& edge) {
    if (e.type == SkType::Ellipse || skIsFreeCurve(e.type)) {
        for (double z : e.eqZs) if (std::abs(z) > 1e-9) return false;
        return smoothEdge(s, e, to3d, N, X, Y, edge);
    }
    const SkPoint* a = findPoint(s, e.p0);
    if (!a) return false;
    if (e.type == SkType::Line) {
        const SkPoint* b = findPoint(s, e.p1);
        if (!b) return false;
        const gp_Pnt pa = to3d(a->x, a->y), pb = to3d(b->x, b->y);
        if (pa.Distance(pb) < 1e-7) return false;
        edge = BRepBuilderAPI_MakeEdge(pa, pb).Edge();
        return true;
    }
    if (e.r <= 1e-7) return false;
    gp_Circ circ(gp_Ax2(to3d(a->x, a->y), N, X), e.r * scale);
    if (e.type == SkType::Circle) { edge = BRepBuilderAPI_MakeEdge(circ).Edge(); return true; }
    const SkPoint* p = findPoint(s, e.p1); const SkPoint* q = findPoint(s, e.p2);
    if (!p || !q) return false;
    edge = BRepBuilderAPI_MakeEdge(GC_MakeArcOfCircle(circ, to3d(p->x, p->y), to3d(q->x, q->y), true).Value()).Edge();
    return true;
}

// Splits the plane at O by the usable curves; areas reaching the outside are left out. Each area is keyed by the
// curves around it and the side of each it lies on, which ids keep through edits. parity: the curves form closed
// loops, so the automatic areas are those inside an odd number of them, as nested profiles have always been read.
std::string splitRegions(const Sketch& s, const std::string& fid, const std::function<bool(const SkEntity&)>& usable, const gp_Pnt& O,
                         const gp_Dir& X, const gp_Dir& Y, const gp_Dir& N, double scale, bool parity, RegionSplit& out) {
    auto to3d = [&](double u, double v) { return gp_Pnt(O.XYZ() + (X.XYZ() * u + Y.XYZ() * v) * scale); };
    std::map<int, TopoDS_Edge> curves;
    TopTools_ListOfShape tools;
    Bnd_Box box;
    for (const SkEntity& e : s.entities) {
        if (!usable(e)) continue;
        TopoDS_Edge edge;
        if (!curveEdge(s, e, to3d, N, X, Y, scale, edge)) return fid + ": a curve in the sketch has no size, or isn't flat.";
        curves[e.id] = edge;
        tools.Append(edge);
        BRepBndLib::Add(edge, box);
    }
    if (curves.empty()) return fid + ": its sketch has no curves to make areas from.";
    // A sheet around them all, which the curves cut into areas.
    double x0, y0, z0, x1, y1, z1;
    box.Get(x0, y0, z0, x1, y1, z1);
    double u0 = 1e300, u1 = -1e300, v0 = 1e300, v1 = -1e300;
    for (int k = 0; k < 8; ++k) {
        const gp_XYZ d = gp_XYZ(k & 1 ? x1 : x0, k & 2 ? y1 : y0, k & 4 ? z1 : z0) - O.XYZ();
        u0 = std::min(u0, d.Dot(X.XYZ())); u1 = std::max(u1, d.Dot(X.XYZ()));
        v0 = std::min(v0, d.Dot(Y.XYZ())); v1 = std::max(v1, d.Dot(Y.XYZ()));
    }
    out.size = std::max({u1 - u0, v1 - v0, 1e-6});
    const double margin = 0.1 * out.size;
    const gp_Pln plane(gp_Ax3(O, N, X));
    const TopoDS_Face sheet = BRepBuilderAPI_MakeFace(plane, u0 - margin, u1 + margin, v0 - margin, v1 + margin).Face();
    BRepAlgoAPI_Splitter split;
    TopTools_ListOfShape args;
    args.Append(sheet);
    split.SetArguments(args);
    split.SetTools(tools);
    split.Build();
    if (!split.IsDone() || split.HasErrors()) return fid + ": its curves couldn't be split into areas.";
    for (const auto& [id, edge] : curves) {
        auto add = [&](const TopoDS_Shape& piece) { if (out.pieces.Add(piece) > (int)out.owner.size()) out.owner.push_back(id); };
        const TopTools_ListOfShape& made = split.Modified(edge);
        if (made.IsEmpty()) { if (!split.IsDeleted(edge)) add(edge); }
        else for (TopTools_ListOfShape::Iterator it(made); it.More(); it.Next()) add(it.Value());
    }
    std::vector<std::vector<int>> sides; // each area's pieces, run once around it
    for (TopExp_Explorer fx(split.Shape(), TopAbs_FACE); fx.More(); fx.Next()) {
        const TopoDS_Face face = TopoDS::Face(fx.Current());
        std::map<int, int> count;
        bool outer = false;
        for (TopExp_Explorer ex(face, TopAbs_EDGE); ex.More() && !outer; ex.Next()) {
            if (ex.Current().Orientation() != TopAbs_FORWARD && ex.Current().Orientation() != TopAbs_REVERSED) continue;
            const int k = out.pieces.FindIndex(ex.Current());
            if (!k) outer = true; // a side of the sheet
            else ++count[k];
        }
        if (outer || count.empty()) continue;
        RegionArea area;
        area.face = face;
        std::set<std::string> parts;
        std::vector<int> mine;
        for (const auto& [k, n] : count) {
            if (n != 1) continue; // run both ways: a curve ending inside the area, not a side of it
            mine.push_back(k);
            const int id = out.owner[k - 1];
            BRepAdaptor_Curve c(TopoDS::Edge(out.pieces(k)));
            const double a = c.FirstParameter(), b = c.LastParameter();
            const gp_Pnt p = c.Value(0.5 * (a + b));
            const double length = c.Value(a).Distance(p) + p.Distance(c.Value(b));
            // The curve's own direction there, and which side of it the area lies on.
            double ca, cb;
            Handle(Geom_Curve) source = BRep_Tool::Curve(curves[id], ca, cb);
            GeomAPI_ProjectPointOnCurve onSource(p, source, ca, cb);
            if (source.IsNull() || !onSource.NbPoints()) continue;
            gp_Pnt q;
            gp_Vec along;
            source->D1(onSource.LowerDistanceParameter(), q, along);
            gp_Vec left = gp_Vec(N).Crossed(along);
            if (left.Magnitude() < 1e-12) continue;
            left.Normalize();
            const double step = std::max(1e-8, 1e-3 * std::min(length, out.size));
            auto at = [&](double sign) { BRepClass_FaceClassifier in(face, p.Translated(left * (step * sign)), step * 0.01); return in.State(); };
            const TopAbs_State st = at(1);
            const char side = st == TopAbs_IN ? '+' : st == TopAbs_OUT ? '-' : at(-1) == TopAbs_IN ? '-' : '+';
            parts.insert(std::to_string(id) + side);
        }
        for (const std::string& part : parts) area.key += (area.key.empty() ? "" : ",") + part;
        GProp_GProps props;
        BRepGProp::SurfaceProperties(face, props);
        const gp_XYZ middle = props.CentreOfMass().XYZ() - O.XYZ();
        area.u = middle.Dot(X.XYZ()) / scale;
        area.v = middle.Dot(Y.XYZ()) / scale;
        out.areas.push_back(area);
        sides.push_back(mine);
    }
    // Two areas with the same curves on the same sides (lobes of a wave across a line) are told apart by position.
    std::map<std::string, std::vector<int>> same;
    for (size_t i = 0; i < out.areas.size(); ++i) same[out.areas[i].key].push_back((int)i);
    for (auto& [key, list] : same) {
        if (list.size() < 2) continue;
        std::sort(list.begin(), list.end(), [&](int a, int b) { return out.areas[a].u != out.areas[b].u ? out.areas[a].u < out.areas[b].u : out.areas[a].v < out.areas[b].v; });
        for (size_t k = 0; k < list.size(); ++k) out.areas[list[k]].key += "#" + std::to_string(k + 1);
    }
    if (parity) {
        // Crossing any curve goes in or out of one loop: areas beside the outside are inside one, and so on inward.
        std::map<int, std::vector<int>> users;
        for (size_t i = 0; i < sides.size(); ++i) for (int k : sides[i]) users[k].push_back((int)i);
        std::vector<int> odd(out.areas.size(), -1);
        std::queue<int> next;
        for (const auto& [k, list] : users) if (list.size() == 1 && odd[list[0]] < 0) { odd[list[0]] = 1; next.push(list[0]); }
        while (!next.empty()) {
            const int i = next.front();
            next.pop();
            for (int k : sides[i])
                for (int j : users[k])
                    if (j != i && odd[j] < 0) { odd[j] = 1 - odd[i]; next.push(j); }
        }
        for (size_t i = 0; i < out.areas.size(); ++i) out.areas[i].automatic = odd[i] == 1;
    }
    return {};
}

// A face without the curves that only end inside it: those aren't sides, and would sweep into walls inside the solid.
bool withoutLooseEdges(const TopoDS_Face& face, const gp_Pln& plane, TopoDS_Face& out) {
    TopTools_IndexedMapOfShape edges;
    std::vector<int> count;
    bool loose = false;
    for (TopExp_Explorer ex(face, TopAbs_EDGE); ex.More(); ex.Next()) {
        if (ex.Current().Orientation() != TopAbs_FORWARD && ex.Current().Orientation() != TopAbs_REVERSED) { loose = true; continue; }
        const int k = edges.Add(ex.Current());
        if (k > (int)count.size()) count.push_back(0);
        ++count[k - 1];
    }
    for (int n : count) if (n != 1) loose = true;
    if (!loose) { out = face; return true; }
    Handle(TopTools_HSequenceOfShape) kept = new TopTools_HSequenceOfShape, wires;
    for (int k = 1; k <= edges.Extent(); ++k) if (count[k - 1] == 1) kept->Append(edges(k));
    ShapeAnalysis_FreeBounds::ConnectEdgesToWires(kept, 1e-7, true, wires);
    if (wires.IsNull() || wires->IsEmpty()) return false;
    int outer = 1;
    double biggest = -1;
    for (int k = 1; k <= wires->Length(); ++k) {
        BRepBuilderAPI_MakeFace one(plane, TopoDS::Wire(wires->Value(k)), true);
        if (!one.IsDone()) continue;
        GProp_GProps props;
        BRepGProp::SurfaceProperties(one.Face(), props);
        if (std::abs(props.Mass()) > biggest) { biggest = std::abs(props.Mass()); outer = k; }
    }
    BRepBuilderAPI_MakeFace mk(plane, TopoDS::Wire(wires->Value(outer)), true);
    for (int k = 1; k <= wires->Length(); ++k) if (k != outer) mk.Add(TopoDS::Wire(wires->Value(k)));
    if (!mk.IsDone()) return false;
    ShapeFix_Face fix(mk.Face());
    fix.FixOrientation();
    fix.Perform();
    out = fix.Face();
    return true;
}

// The areas a feature picked, found again in the sketch as it is now: by key, else by most curves in common when
// one area clearly wins. Picks no longer there are reported, and the rest used.
std::string pickRegions(const Feature& f, const std::vector<std::string>& areas, std::vector<Issue>* issues, std::vector<int>& chosen) {
    auto partsOf = [](const std::string& key) {
        std::set<std::string> parts;
        const std::string plain = key.substr(0, key.find('#'));
        for (size_t i = 0; i < plain.size();) { size_t j = plain.find(',', i); if (j == std::string::npos) j = plain.size(); parts.insert(plain.substr(i, j - i)); i = j + 1; }
        return parts;
    };
    std::vector<bool> used(areas.size(), false);
    int missing = 0;
    for (const std::string& key : f.regions) {
        int found = -1;
        for (size_t i = 0; i < areas.size() && found < 0; ++i) if (!used[i] && areas[i] == key) found = (int)i;
        if (found < 0) { // the sketch changed: the area sharing most of its sides, if one clearly does
            const std::set<std::string> want = partsOf(key);
            double best = 0.5, second = 0;
            for (size_t i = 0; i < areas.size(); ++i) {
                if (used[i]) continue;
                const std::set<std::string> have = partsOf(areas[i]);
                int common = 0;
                for (const std::string& p : want) common += (int)have.count(p);
                const double score = double(common) / double(want.size() + have.size() - common);
                if (score > best) { second = best; best = score; found = (int)i; }
                else if (score > second) second = score;
            }
            if (found >= 0 && second >= best - 1e-9) found = -1;
        }
        if (found < 0) { ++missing; continue; }
        used[found] = true;
        chosen.push_back(found);
    }
    if (chosen.empty()) return f.id + ": none of its selected regions are in the sketch any more. Pick them again.";
    if (missing && issues) issues->push_back({Issue::Warn, f.id + ": " + std::to_string(missing) + (missing == 1 ? " of its selected regions is" : " of its selected regions are") + " no longer in the sketch, so it uses the others."});
    return {};
}

// The chosen areas as one profile: neighbours merged, their shared curves gone. Each edge left keeps its sketch
// curve, so the faces swept from it are named after it.
std::string regionProfile(const RegionSplit& split, const std::vector<int>& chosen, const gp_Pln& plane, const std::string& fid, TopoDS_Shape& input,
                          int& faceCount, std::vector<std::pair<TopoDS_Edge, int>>& edgeOwner) {
    BRep_Builder bb;
    TopoDS_Compound all;
    bb.MakeCompound(all);
    for (int i : chosen) bb.Add(all, split.areas[i].face);
    TopoDS_Shape merged = all;
    if (chosen.size() > 1) {
        ShapeUpgrade_UnifySameDomain unify(all, false, true, false);
        unify.Build();
        merged = unify.Shape();
    }
    TopoDS_Compound profile;
    bb.MakeCompound(profile);
    faceCount = 0;
    TopTools_IndexedMapOfShape seen;
    for (TopExp_Explorer fx(merged, TopAbs_FACE); fx.More(); fx.Next()) {
        TopoDS_Face face;
        if (!withoutLooseEdges(TopoDS::Face(fx.Current()), plane, face)) return fid + ": its selected regions can't form a face.";
        bb.Add(profile, face);
        ++faceCount;
        for (TopExp_Explorer ex(face, TopAbs_EDGE); ex.More(); ex.Next()) {
            const TopoDS_Edge edge = TopoDS::Edge(ex.Current());
            if (seen.Contains(edge)) continue;
            seen.Add(edge);
            int owner = 0;
            if (const int k = split.pieces.FindIndex(edge)) owner = split.owner[k - 1];
            else { // rebuilt by the merge: the piece it lies on
                BRepAdaptor_Curve c(edge);
                const gp_Pnt p = c.Value(0.5 * (c.FirstParameter() + c.LastParameter()));
                double best = 1e-6 * split.size + 1e-7;
                for (int k = 1; k <= split.pieces.Extent(); ++k) {
                    double a, b;
                    Handle(Geom_Curve) curve = BRep_Tool::Curve(TopoDS::Edge(split.pieces(k)), a, b);
                    if (curve.IsNull()) continue;
                    GeomAPI_ProjectPointOnCurve near(p, curve, a, b);
                    if (near.NbPoints() && near.LowerDistance() < best) { best = near.LowerDistance(); owner = split.owner[k - 1]; }
                }
            }
            if (owner) edgeOwner.push_back({edge, owner});
        }
    }
    if (!faceCount) return fid + ": no region selected.";
    input = profile;
    if (faceCount == 1) { TopExp_Explorer one(profile, TopAbs_FACE); input = one.Current(); }
    return {};
}

// Whether closed outlines cross each other, which nesting alone can't read.
bool outlinesCross(const std::vector<std::vector<std::pair<double, double>>>& outlines) {
    struct Box { double u0 = 1e300, u1 = -1e300, v0 = 1e300, v1 = -1e300; };
    std::vector<Box> boxes(outlines.size());
    for (size_t i = 0; i < outlines.size(); ++i)
        for (const auto& [u, v] : outlines[i]) { boxes[i].u0 = std::min(boxes[i].u0, u); boxes[i].u1 = std::max(boxes[i].u1, u); boxes[i].v0 = std::min(boxes[i].v0, v); boxes[i].v1 = std::max(boxes[i].v1, v); }
    auto turn = [](const std::pair<double, double>& a, const std::pair<double, double>& b, const std::pair<double, double>& c) {
        return (b.first - a.first) * (c.second - a.second) - (b.second - a.second) * (c.first - a.first);
    };
    for (size_t i = 0; i < outlines.size(); ++i)
        for (size_t j = i + 1; j < outlines.size(); ++j) {
            const Box& a = boxes[i]; const Box& b = boxes[j];
            if (a.u1 < b.u0 || b.u1 < a.u0 || a.v1 < b.v0 || b.v1 < a.v0) continue;
            const auto& p = outlines[i]; const auto& q = outlines[j];
            for (size_t m = 0; m < p.size(); ++m)
                for (size_t n = 0; n < q.size(); ++n) {
                    const auto& p0 = p[m]; const auto& p1 = p[(m + 1) % p.size()];
                    const auto& q0 = q[n]; const auto& q1 = q[(n + 1) % q.size()];
                    if (turn(p0, p1, q0) * turn(p0, p1, q1) < 0 && turn(q0, q1, p0) * turn(q0, q1, p1) < 0) return true;
                }
        }
    return false;
}
} // namespace

bool skProfileCurves(const Sketch& s, std::vector<int>& curves) {
    curves.clear();
    // Nodes as sketchSolid joins them: a coincident relation, or points sitting on each other.
    std::map<int, int> parent;
    for (const SkPoint& p : s.points) parent[p.id] = p.id;
    std::function<int(int)> find = [&](int a) { auto it = parent.find(a); if (it == parent.end()) return a; return it->second == a ? a : it->second = find(it->second); };
    for (const SkConstraint& c : s.constraints)
        if (c.type == ConType::Coincident && parent.count(c.a) && parent.count(c.b)) parent[find(c.a)] = find(c.b);
    for (size_t i = 0; i < s.points.size(); ++i)
        for (size_t j = i + 1; j < s.points.size(); ++j)
            if (std::hypot(s.points[i].x - s.points[j].x, s.points[i].y - s.points[j].y) < 1e-7) parent[find(s.points[i].id)] = find(s.points[j].id);
    std::map<int, int> degree;
    for (const SkEntity& e : s.entities) {
        if (e.construction) continue;
        curves.push_back(e.id);
        if (e.type == SkType::Circle || e.type == SkType::Ellipse) continue;
        const int a = e.type == SkType::Arc ? e.p1 : e.p0, b = e.type == SkType::Arc ? e.p2 : e.p1;
        ++degree[find(a)];
        ++degree[find(b)];
    }
    for (const auto& [node, n] : degree) if (n != 2) { curves.clear(); return false; }
    return !curves.empty();
}

bool skProfileTriangles(const Sketch& s, double scale, std::vector<std::array<double, 9>>& out) {
    out.clear();
    try {
        // The same test an extrude would use, so the fill means this sketch really can become a solid.
        Feature probe;
        probe.id = "probe";
        probe.kind = Kind::Extrude;
        probe.c = 1;
        TopoDS_Shape prism;
        std::vector<FaceRec> faces;
        if (!buildSketchSolid(probe, s, scale, prism, faces).empty()) return false;
        for (const FaceRec& r : faces) {
            if (r.root.rfind("probe/start", 0) != 0) continue;
            BRepMesh_IncrementalMesh(r.face, 0.005, true, 0.2, false);
            TopLoc_Location loc;
            Handle(Poly_Triangulation) tri = BRep_Tool::Triangulation(r.face, loc);
            if (tri.IsNull()) continue;
            const gp_Trsf tf = loc.Transformation();
            for (int t = 1; t <= tri->NbTriangles(); ++t) {
                int n[3];
                tri->Triangle(t).Get(n[0], n[1], n[2]);
                std::array<double, 9> one;
                for (int k = 0; k < 3; ++k) {
                    const gp_Pnt p = tri->Node(n[k]).Transformed(tf);
                    one[k * 3] = p.X(); one[k * 3 + 1] = p.Y(); one[k * 3 + 2] = p.Z();
                }
                out.push_back(one);
            }
        }
    } catch (const Standard_Failure&) { return false; }
    return !out.empty();
}

void nameLoft(const std::string& id, const LoftMaker& mk, std::vector<FaceRec>& faces) {
    for (TopExp_Explorer e(mk.shape, TopAbs_FACE); e.More(); e.Next()) {
        const TopoDS_Face face = TopoDS::Face(e.Current());
        if (face.IsSame(mk.first)) faces.push_back({face, id + "/start", id + "/start", id});
        else if (face.IsSame(mk.last)) faces.push_back({face, id + "/end", id + "/end", id});
        else for (const LoftMaker::Side& s : mk.sides)
            if (face.IsSame(s.face)) { const std::string root = id + "/" + s.kind + "/" + std::to_string(s.number); faces.push_back({face, s.piece > 1 ? root + "/s" + std::to_string(s.piece) : root, root, id}); break; }
    }
}

std::string buildLoft(const Feature& f, const std::vector<const Sketch*>& sections, double scale, TopoDS_Shape& solid, std::vector<FaceRec>& faces, const LoftOptions* options) {
    if (sections.size() < 2) return f.id + ": a loft needs at least two profiles.";
    for (const Sketch* s : sections) if (s->space) return f.id + ": a 3D sketch can be a path or a guide curve, but not a profile.";
    BRepOffsetAPI_ThruSections mk(true, false);
    mk.CheckCompatibility(true);
    int number = 0;
    std::vector<TopoDS_Wire> outlines;
    std::vector<gp_Dir> normals;
    for (const Sketch* s : sections) {
        if (options && options->thin > 0) { // a thin wall's profiles can be open
            outlines.emplace_back();
            if (std::string err = sketchPathWire(f, *s, scale, outlines.back(), "profile"); !err.empty()) return err;
            gp_Dir X, Y, N;
            gp_XYZ at;
            planeAxes(*s, X, Y, N, at);
            normals.push_back(N);
            continue;
        }
        // Each section's closed profile comes from the normal profile code, as the base of a throwaway extrude.
        ++number;
        Feature probe = f;
        probe.kind = Kind::Extrude;
        probe.c = 1;
        probe.startOffset = 0;
        TopoDS_Shape prism;
        std::vector<FaceRec> named;
        std::string err = buildSketchSolid(probe, *s, scale, prism, named);
        if (!err.empty()) return err;
        const FaceRec* base = nullptr;
        int starts = 0;
        for (const FaceRec& r : named) if (r.root.rfind(f.id + "/start", 0) == 0) { base = &r; ++starts; }
        if (!base || starts != 1) return f.id + ": each loft sketch needs exactly one closed profile, and section " + std::to_string(number) + " doesn't have that.";
        int wires = 0;
        for (TopExp_Explorer e(base->face, TopAbs_WIRE); e.More(); e.Next()) ++wires;
        if (wires != 1) return f.id + ": section " + std::to_string(number) + " has a hole, which a loft can't follow yet.";
        mk.AddWire(BRepTools::OuterWire(base->face));
        outlines.push_back(BRepTools::OuterWire(base->face));
        normals.push_back(BRepAdaptor_Surface(base->face).Plane().Axis().Direction());
    }
    if (options && !options->plain()) {
        LoftMaker guided;
        if (std::string err = guidedLoft(outlines, normals, true, *options, guided); !err.empty()) return f.id + ": " + err;
        solid = guided.shape;
        nameLoft(f.id, guided, faces);
        return {};
    }
    mk.Build();
    if (!mk.IsDone()) return f.id + ": the loft failed. Do its profiles twist or cross each other?";
    solid = mk.Shape();
    std::vector<TopoDS_Face> all;
    for (TopExp_Explorer e(solid, TopAbs_FACE); e.More(); e.Next()) all.push_back(TopoDS::Face(e.Current()));
    // Its side faces have no curve to be named after, since each runs between several, so they go by order around the loft.
    int side = 0;
    for (const TopoDS_Face& face : all) {
        std::string root = f.id + "/side/" + std::to_string(++side);
        if (face.IsSame(mk.FirstShape())) root = f.id + "/start";
        else if (face.IsSame(mk.LastShape())) root = f.id + "/end";
        faces.push_back({face, root, root, f.id});
    }
    return {};
}

bool axisLine(const std::string& key, const std::vector<FaceRec>& faces, const std::vector<RefAxis>& axes, double scale, gp_XYZ& at, gp_XYZ& dir) {
    if (key == "0" || key == "1" || key == "2") {
        const int k = key[0] - '0';
        at = gp_XYZ(0, 0, 0);
        dir = gp_XYZ(k == 0, k == 1, k == 2);
        return true;
    }
    if (key.rfind(kRoundAxisPrefix, 0) == 0) {
        const std::string root = key.substr(std::string(kRoundAxisPrefix).size());
        for (const FaceRec& r : faces) {
            if (r.root != root) continue;
            BRepAdaptor_Surface surf(r.face);
            gp_Ax1 a;
            if (surf.GetType() == GeomAbs_Cylinder) a = surf.Cylinder().Axis();
            else if (surf.GetType() == GeomAbs_Cone) a = surf.Cone().Axis();
            else if (surf.GetType() == GeomAbs_Torus) a = surf.Torus().Axis();
            else if (surf.GetType() == GeomAbs_SurfaceOfRevolution) a = surf.AxeOfRevolution();
            else continue;
            at = a.Location().XYZ() / scale;
            dir = a.Direction().XYZ();
            return true;
        }
        return false;
    }
    for (const RefAxis& a : axes)
        if (a.id == key) {
            at = gp_XYZ(a.origin[0], a.origin[1], a.origin[2]);
            dir = gp_XYZ(a.dir[0], a.dir[1], a.dir[2]);
            if (dir.Modulus() < 1e-12) return false;
            dir.Normalize();
            return true;
        }
    return false;
}

bool computeAxis(const Part& part, std::vector<PlaneRef>& refs, const TopoDS_Shape& shape, const std::vector<FaceRec>& faces, const std::vector<RefPlane>& planes, const std::vector<RefAxis>& axes, double scale, double origin[3], double dir[3], std::string* why) {
    auto fail = [&](const std::string& text) { if (why) *why = text; return false; };
    struct Line { gp_XYZ at, dir; };
    struct Flat { gp_XYZ at, normal; };
    std::vector<gp_XYZ> points;
    std::vector<Line> lines;
    std::vector<Flat> flats;
    for (PlaneRef& ref : refs) {
        const gp_XYZ near(ref.hint[0], ref.hint[1], ref.hint[2]);
        if (ref.type == PlaneRef::Axis) {
            gp_XYZ at, along;
            if (!axisLine(ref.key, faces, axes, scale, at, along)) return fail("the axis it uses no longer exists, or comes after it.");
            lines.push_back({at, along});
        } else if (ref.key.rfind(kSketchCurvePrefix, 0) == 0) { // a sketch's line runs along itself, and its circle turns about its own center
            const size_t start = std::string(kSketchCurvePrefix).size(), bar = ref.key.rfind('|');
            const Sketch* s = bar > start ? findSketch(part, ref.key.substr(start, bar - start)) : nullptr;
            const SkEntity* e = s ? findEntity(*s, std::atoi(ref.key.c_str() + bar + 1)) : nullptr;
            const SkPoint* a = e ? findPoint(*s, e->p0) : nullptr;
            if (!a) return fail("the sketch curve it uses no longer exists.");
            double w0[3];
            sketchToWorld(*s, a->x, a->y, scale, w0, a->z);
            const gp_XYZ at = gp_XYZ(w0[0], w0[1], w0[2]) / scale;
            if (e->type == SkType::Line) {
                const SkPoint* b = findPoint(*s, e->p1);
                double w1[3];
                sketchToWorld(*s, b->x, b->y, scale, w1, b->z);
                lines.push_back({at, gp_XYZ(w1[0], w1[1], w1[2]) / scale - at});
            } else {
                gp_Dir X, Y, N;
                gp_XYZ base;
                planeAxes(*s, X, Y, N, base);
                lines.push_back({at, N.XYZ()});
            }
        } else if (ref.type == PlaneRef::Point && ref.key.rfind(kSketchPointPrefix, 0) == 0) { // a sketch's point, where it is now
            std::string sketchId;
            int pointId = 0;
            const Sketch* s = parseSketchPointKey(ref.key, sketchId, pointId) ? findSketch(part, sketchId) : nullptr;
            const SkPoint* p = s ? findPoint(*s, pointId) : nullptr;
            if (!p) return fail("a sketch point it uses no longer exists.");
            double w[3];
            sketchToWorld(*s, p->x, p->y, scale, w, p->z);
            points.push_back(gp_XYZ(w[0], w[1], w[2]) / scale);
        } else if (ref.type == PlaneRef::Point) {
            gp_XYZ best;
            double bestD = 1e300;
            for (const gp_XYZ& p : pointsForKey(shape, faces, ref.key, scale)) {
                const double d = (p - near).Modulus();
                if (d < bestD) { bestD = d; best = p; }
            }
            if (bestD == 1e300) return fail("a corner it uses no longer exists.");
            for (int i = 0; i < 3; ++i) ref.hint[i] = best.Coord(i + 1);
            points.push_back(best);
        } else if (ref.type == PlaneRef::Edge) { // a straight edge, or a round one's axis
            double bestD = 1e300;
            Line best;
            gp_XYZ middle;
            for (const TopoDS_Edge& e : edgesWithKey(shape, faces, ref.key)) {
                BRepAdaptor_Curve c(e);
                if (c.GetType() != GeomAbs_Line && c.GetType() != GeomAbs_Circle) continue;
                const gp_XYZ m = c.Value(0.5 * (c.FirstParameter() + c.LastParameter())).XYZ() / scale;
                const double d = (m - near).Modulus();
                if (d >= bestD) continue;
                bestD = d;
                middle = m;
                if (c.GetType() == GeomAbs_Line) best = {c.Line().Location().XYZ() / scale, c.Line().Direction().XYZ()};
                else best = {c.Circle().Location().XYZ() / scale, c.Circle().Axis().Direction().XYZ()};
            }
            if (bestD == 1e300) return fail("its edge no longer exists, or is neither straight nor round.");
            for (int i = 0; i < 3; ++i) ref.hint[i] = middle.Coord(i + 1);
            lines.push_back(best);
        } else if (ref.type == PlaneRef::Face) { // a cylinder's or cone's axis, or a flat face
            bool found = false;
            for (const FaceRec& r : faces) {
                if (r.root != ref.key) continue;
                BRepAdaptor_Surface surf(r.face);
                if (surf.GetType() == GeomAbs_Cylinder) { lines.push_back({surf.Cylinder().Location().XYZ() / scale, surf.Cylinder().Axis().Direction().XYZ()}); found = true; break; }
                if (surf.GetType() == GeomAbs_Cone) { lines.push_back({surf.Cone().Location().XYZ() / scale, surf.Cone().Axis().Direction().XYZ()}); found = true; break; }
                Sketch frame;
                if (!sketchAttachToFace(frame, r.face, r.root, scale, false)) continue;
                const gp_XYZ x(frame.xdir[0], frame.xdir[1], frame.xdir[2]), y(frame.ydir[0], frame.ydir[1], frame.ydir[2]);
                flats.push_back({gp_XYZ(frame.origin[0], frame.origin[1], frame.origin[2]), x.Crossed(y)});
                found = true;
                break;
            }
            if (!found) return fail("its face no longer exists, or is neither round nor flat.");
        } else { // a plane: the three main ones, or a plane feature
            Feature probe;
            probe.c = 0;
            probe.planeRefs = {ref};
            RefPlane p;
            std::string text;
            if (!computePlane(probe, shape, faces, planes, scale, p, &text)) return fail(text);
            const gp_XYZ x(p.x[0], p.x[1], p.x[2]), y(p.y[0], p.y[1], p.y[2]);
            flats.push_back({gp_XYZ(p.origin[0], p.origin[1], p.origin[2]), x.Crossed(y)});
        }
    }
    gp_XYZ at, along;
    if (lines.size() == 1 && points.empty() && flats.empty()) { at = lines[0].at; along = lines[0].dir; }
    else if (points.size() == 2 && lines.empty() && flats.empty()) {
        at = points[0]; along = points[1] - points[0];
        if (along.Modulus() < 1e-9) return fail("its two points are in the same place.");
    } else if (points.size() == 1 && flats.size() == 1 && lines.empty()) { at = points[0]; along = flats[0].normal; }
    else if (flats.size() == 2 && points.empty() && lines.empty()) {
        const gp_XYZ n1 = flats[0].normal.Normalized(), n2 = flats[1].normal.Normalized();
        along = n1.Crossed(n2);
        if (along.SquareModulus() < 1e-12) return fail("its two planes are parallel, so they don't meet.");
        const double d1 = n1.Dot(flats[0].at), d2 = n2.Dot(flats[1].at);
        at = (n2.Crossed(along) * d1 + along.Crossed(n1) * d2) / along.SquareModulus();
    } else return fail("choose a straight or round edge, a sketch line, an axis, a round face, two points, two planes, or a point and a plane.");
    if (along.Modulus() < 1e-12) return fail("its direction has no length.");
    along.Normalize();
    for (int i = 0; i < 3; ++i) { origin[i] = at.Coord(i + 1); dir[i] = along.Coord(i + 1); }
    return true;
}

bool computePoint(const Part& part, std::vector<PlaneRef>& refs, const TopoDS_Shape& shape, const std::vector<FaceRec>& faces, const std::vector<RefPlane>& planes, const std::vector<RefAxis>& axes, double scale, double out[3], std::string* why) {
    auto fail = [&](const std::string& text) { if (why) *why = text; return false; };
    struct Line { gp_XYZ at, dir, mid; };
    struct Flat { gp_XYZ at, normal; };
    std::vector<gp_XYZ> points;
    std::vector<Line> lines;
    std::vector<Flat> flats;
    auto world = [&](const Sketch& s, const SkPoint& p) {
        double w[3];
        sketchToWorld(s, p.x, p.y, scale, w, p.z);
        return gp_XYZ(w[0], w[1], w[2]) / scale;
    };
    for (PlaneRef& ref : refs) {
        std::string text, sketchId;
        int item = 0;
        if (ref.type == PlaneRef::Point) {
            if (parseSketchPointKey(ref.key, sketchId, item)) {
                const Sketch* s = findSketch(part, sketchId);
                const SkPoint* p = s ? findPoint(*s, item) : nullptr;
                if (!p) return fail("a sketch point it uses no longer exists.");
                points.push_back(world(*s, *p));
                continue;
            }
            const gp_XYZ near(ref.hint[0], ref.hint[1], ref.hint[2]);
            gp_XYZ best;
            double bestD = 1e300;
            for (const gp_XYZ& p : pointsForKey(shape, faces, ref.key, scale)) if ((p - near).Modulus() < bestD) { bestD = (p - near).Modulus(); best = p; }
            if (bestD == 1e300) return fail("a point it uses no longer exists, or comes after it.");
            for (int i = 0; i < 3; ++i) ref.hint[i] = best.Coord(i + 1);
            points.push_back(best);
            continue;
        }
        const FaceRec* rec = nullptr;
        gp_XYZ middle; // the face's
        if (ref.type == PlaneRef::Face) {
            for (const FaceRec& r : faces) if (r.root == ref.key) { rec = &r; break; }
            if (!rec) return fail("its face no longer exists.");
            GProp_GProps props;
            BRepGProp::SurfaceProperties(rec->face, props);
            middle = props.CentreOfMass().XYZ() / scale;
            BRepAdaptor_Surface surf(rec->face);
            if (surf.GetType() == GeomAbs_Sphere) { points.push_back(surf.Sphere().Location().XYZ() / scale); continue; }
            if (surf.GetType() == GeomAbs_Torus) { points.push_back(surf.Torus().Location().XYZ() / scale); continue; }
        }
        if (ref.type == PlaneRef::Plane || (rec && BRepAdaptor_Surface(rec->face).GetType() == GeomAbs_Plane)) {
            Feature probe;
            probe.c = 0;
            probe.planeRefs = {ref};
            RefPlane p;
            if (!computePlane(probe, shape, faces, planes, scale, p, &text, &axes, &part)) return fail(text);
            const gp_XYZ x(p.x[0], p.x[1], p.x[2]), y(p.y[0], p.y[1], p.y[2]);
            flats.push_back({rec ? middle : gp_XYZ(p.origin[0], p.origin[1], p.origin[2]), x.Crossed(y).Normalized()});
            continue;
        }
        // Anything else is a line, found as an axis feature finds it: a round edge or face gives its own axis.
        std::vector<PlaneRef> one = {ref};
        double at[3], dir[3];
        if (!computeAxis(part, one, shape, faces, planes, axes, scale, at, dir, &text)) return fail(text);
        ref = one[0];
        Line l{gp_XYZ(at[0], at[1], at[2]), gp_XYZ(dir[0], dir[1], dir[2]), gp_XYZ(at[0], at[1], at[2])};
        if (rec) l.mid = l.at + l.dir * (middle - l.at).Dot(l.dir); // halfway along it
        else if (parseSketchCurveKey(ref.key, sketchId, item)) {
            const Sketch* s = findSketch(part, sketchId);
            const SkEntity* e = s ? findEntity(*s, item) : nullptr;
            if (e && e->type == SkType::Line) l.mid = 0.5 * (world(*s, *findPoint(*s, e->p0)) + world(*s, *findPoint(*s, e->p1)));
            else if (!e || (e->type != SkType::Circle && e->type != SkType::Arc && e->type != SkType::Ellipse)) return fail("that sketch curve has no center. Use a line, a circle, an arc or a point.");
        } else if (ref.type == PlaneRef::Edge) { // its hint is now the edge's own middle: on the line for a straight edge, off it for a round one, whose center is `at`
            const gp_XYZ m(ref.hint[0], ref.hint[1], ref.hint[2]);
            if ((m - l.at).Crossed(l.dir).Modulus() < 1e-7 * (1 + m.Modulus())) l.mid = m;
        }
        lines.push_back(l);
    }
    const size_t np = points.size(), nl = lines.size(), nf = flats.size();
    gp_XYZ at(0, 0, 0);
    if (!nl && !nf) {
        for (const gp_XYZ& p : points) at += p / (double)np;
    } else if (np == 1 && nl == 1 && !nf) at = lines[0].at + lines[0].dir * (points[0] - lines[0].at).Dot(lines[0].dir);
    else if (np == 1 && nf == 1 && !nl) at = points[0] - flats[0].normal * (points[0] - flats[0].at).Dot(flats[0].normal);
    else if (!np && nl == 1 && !nf) at = lines[0].mid;
    else if (!np && nl == 2 && !nf) { // where they cross
        const gp_XYZ& u = lines[0].dir; const gp_XYZ& v = lines[1].dir;
        const gp_XYZ n = u.Crossed(v), w = lines[1].at - lines[0].at;
        if (n.Modulus() < 1e-9) return fail("its two lines are parallel, so they don't cross.");
        const gp_XYZ a = lines[0].at + u * (w.Crossed(v).Dot(n) / n.SquareModulus()), b = lines[1].at + v * (w.Crossed(u).Dot(n) / n.SquareModulus());
        if ((a - b).Modulus() > 1e-6 * (1 + a.Modulus())) return fail("its two lines pass each other without crossing.");
        at = 0.5 * (a + b);
    } else if (!np && nl == 1 && nf == 1) {
        const double along = lines[0].dir.Dot(flats[0].normal);
        if (std::abs(along) < 1e-9) return fail("its line is parallel to the plane, so they don't meet.");
        at = lines[0].at + lines[0].dir * ((flats[0].at - lines[0].at).Dot(flats[0].normal) / along);
    } else if (!np && !nl && nf == 1) at = flats[0].at;
    else if (!np && !nl && nf == 3) {
        const gp_XYZ& a = flats[0].normal; const gp_XYZ& b = flats[1].normal; const gp_XYZ& c = flats[2].normal;
        const double det = a.Dot(b.Crossed(c));
        if (std::abs(det) < 1e-9) return fail("its three planes don't meet in one point.");
        at = (b.Crossed(c) * a.Dot(flats[0].at) + c.Crossed(a) * b.Dot(flats[1].at) + a.Crossed(b) * c.Dot(flats[2].at)) / det;
    } else if (!np && !nl && nf == 2) return fail("two planes meet along a line: add a third plane, or use an axis.");
    else return fail("choose points, one edge, face or plane, two lines, a line and a plane, three planes, or a point with a line or a plane.");
    for (int i = 0; i < 3; ++i) out[i] = at.Coord(i + 1);
    return true;
}
bool patternAxis(const Part& part, const Feature& f, const TopoDS_Shape& shape, const std::vector<FaceRec>& faces, const std::vector<RefPlane>& planes, const std::vector<RefAxis>& axes, double scale, double origin[3], double direction[3], std::string* why) {
    auto fail = [&](const std::string& text) { if (why) *why = text; return false; };
    gp_XYZ at(0, 0, 0), dir(f.axis == 0 ? 1 : 0, f.axis == 1 ? 1 : 0, f.axis == 2 ? 1 : 0);
    // An axis, or a round face's: the same as an axis feature would be.
    if (!f.planeRefs.empty() && (f.planeRefs[0].type == PlaneRef::Axis || f.planeRefs[0].type == PlaneRef::Face)) {
        std::vector<PlaneRef> refs = {f.planeRefs[0]};
        double o[3], d[3];
        std::string text;
        if (computeAxis(part, refs, shape, faces, planes, axes, scale, o, d, &text)) {
            for (int i = 0; i < 3; ++i) { origin[i] = o[i] * scale; direction[i] = d[i]; }
            return true;
        }
        if (f.planeRefs[0].type == PlaneRef::Axis) return fail(text);
    }
    if (!f.planeRefs.empty()) {
        const PlaneRef& ref = f.planeRefs[0];
        if (ref.key.rfind(kSketchCurvePrefix, 0) == 0) { // a sketch's line runs along itself, and its circle turns about its own center
            const size_t start = std::string(kSketchCurvePrefix).size(), bar = ref.key.rfind('|');
            const Sketch* s = bar > start ? findSketch(part, ref.key.substr(start, bar - start)) : nullptr;
            const SkEntity* e = s ? findEntity(*s, std::atoi(ref.key.c_str() + bar + 1)) : nullptr;
            const SkPoint* a = e ? findPoint(*s, e->p0) : nullptr;
            if (!a) return fail("the sketch curve it uses no longer exists.");
            double w0[3];
            sketchToWorld(*s, a->x, a->y, scale, w0, a->z);
            at = gp_XYZ(w0[0], w0[1], w0[2]);
            if (e->type == SkType::Line) {
                const SkPoint* b = findPoint(*s, e->p1);
                double w1[3];
                sketchToWorld(*s, b->x, b->y, scale, w1, b->z);
                dir = gp_XYZ(w1[0], w1[1], w1[2]) - at;
            } else {
                gp_Dir X, Y, N;
                gp_XYZ base;
                planeAxes(*s, X, Y, N, base);
                dir = N.XYZ();
            }
        } else if (ref.type == PlaneRef::Edge) {
            const gp_XYZ hint = gp_XYZ(ref.hint[0], ref.hint[1], ref.hint[2]) * scale;
            double best = 1e300;
            for (const TopoDS_Edge& e : edgesWithKey(shape, faces, ref.key)) {
                BRepAdaptor_Curve c(e);
                if (c.GetType() != GeomAbs_Line && c.GetType() != GeomAbs_Circle) continue;
                const double d = (c.Value(0.5 * (c.FirstParameter() + c.LastParameter())).XYZ() - hint).Modulus();
                if (d >= best) continue;
                best = d;
                if (c.GetType() == GeomAbs_Line) { at = c.Line().Location().XYZ(); dir = c.Line().Direction().XYZ(); }
                else { at = c.Circle().Location().XYZ(); dir = c.Circle().Axis().Direction().XYZ(); } // a circle's axis is the natural one to turn around
            }
            if (best == 1e300) return fail("its reference edge no longer exists, or is neither straight nor round.");
        } else {
            Feature probe;
            probe.id = f.id;
            probe.c = 0;
            probe.planeRefs = {ref};
            RefPlane plane;
            std::string text;
            if (!computePlane(probe, shape, faces, planes, scale, plane, &text)) return fail(text);
            const gp_XYZ x(plane.x[0], plane.x[1], plane.x[2]), y(plane.y[0], plane.y[1], plane.y[2]);
            at = gp_XYZ(plane.origin[0], plane.origin[1], plane.origin[2]) * scale;
            dir = x.Crossed(y);
        }
    }
    if (dir.Modulus() < 1e-9) return fail("its direction has no length.");
    dir.Normalize();
    for (int i = 0; i < 3; ++i) { origin[i] = at.Coord(i + 1); direction[i] = dir.Coord(i + 1); }
    return true;
}

// --- More feature patterns, and Move/Copy Body (see Design.md, "More patterns") ---
namespace {
// A point a reference gives, in meters: a sketch point, a corner, or a spot on an edge. False if it's gone.
bool refPointOf(const Part& part, const PlaneRef& ref, const TopoDS_Shape& shape, const std::vector<FaceRec>& faces, double scale, gp_XYZ& out) {
    if (ref.key.rfind(kSketchPointPrefix, 0) == 0) {
        std::string id;
        int point = 0;
        const Sketch* s = parseSketchPointKey(ref.key, id, point) ? findSketch(part, id) : nullptr;
        const SkPoint* p = s ? findPoint(*s, point) : nullptr;
        if (!p) return false;
        double w[3];
        sketchToWorld(*s, p->x, p->y, scale, w, p->z);
        out = gp_XYZ(w[0], w[1], w[2]);
        return true;
    }
    const gp_XYZ near(ref.hint[0], ref.hint[1], ref.hint[2]);
    double best = 1e300;
    for (const gp_XYZ& p : pointsForKey(shape, faces, ref.key, scale)) {
        const double d = (p - near).Modulus();
        if (d < best) { best = d; out = p * scale; }
    }
    return best < 1e300;
}

// A plane reference's frame, in meters: origin, x, y, normal. False with why.
bool refFrame(const Feature& f, const PlaneRef& ref, const TopoDS_Shape& shape, const std::vector<FaceRec>& faces, const std::vector<RefPlane>& planes, double scale,
              gp_XYZ& origin, gp_XYZ& x, gp_XYZ& y, gp_XYZ& n, std::string& why) {
    Feature probe;
    probe.id = f.id;
    probe.c = 0; // a plane feature's offset; a Feature starts with 1
    probe.planeRefs = {ref};
    RefPlane plane;
    if (!computePlane(probe, shape, faces, planes, scale, plane, &why)) return false;
    origin = gp_XYZ(plane.origin[0], plane.origin[1], plane.origin[2]) * scale;
    x = gp_XYZ(plane.x[0], plane.x[1], plane.x[2]).Normalized();
    y = gp_XYZ(plane.y[0], plane.y[1], plane.y[2]).Normalized();
    n = x.Crossed(y).Normalized();
    return true;
}

// A sketch's frame, in meters: its origin (offset included), x, y and normal.
void sketchFrame(const Sketch& s, double scale, gp_XYZ& origin, gp_XYZ& x, gp_XYZ& y, gp_XYZ& n) {
    gp_Dir X, Y, N;
    gp_XYZ base;
    planeAxes(s, X, Y, N, base);
    origin = (base + N.XYZ() * s.offset) * scale;
    x = X.XYZ(); y = Y.XYZ(); n = N.XYZ();
}

gp_Trsf turnAbout(const gp_XYZ& at, const gp_XYZ& axis, double radians) {
    gp_Trsf t;
    if (std::abs(radians) > 1e-15 && axis.Modulus() > 1e-12) t.SetRotation(gp_Ax1(gp_Pnt(at), gp_Dir(axis)), radians);
    return t;
}
gp_Trsf moveBy(const gp_XYZ& v) { gp_Trsf t; t.SetTranslation(gp_Vec(v)); return t; }

// The plane a wire lies in, if it does. Always true: a wire in no plane is fine too.
bool flatWire(const TopoDS_Wire& wire, gp_XYZ& normal, bool& planar) {
    planar = false;
    BRepLib_FindSurface surface(wire, 1e-7, true);
    if (!surface.Found()) return true;
    BRepAdaptor_Surface plane(BRepBuilderAPI_MakeFace(surface.Surface(), 1e-7).Face());
    if (plane.GetType() == GeomAbs_Plane) { normal = plane.Plane().Axis().Direction().XYZ(); planar = true; }
    return true;
}
// The path a curve driven pattern follows, as one wire: its path sketch, or a sketch curve, or a model edge.
// `normal` is set when it lies in a plane, so copies turning with it turn about that plane's normal.
bool curvePath(const Part& part, const Feature& f, const TopoDS_Shape& shape, const std::vector<FaceRec>& faces, double scale, TopoDS_Wire& wire, gp_XYZ& normal, bool& planar, std::string& why) {
    planar = false;
    gp_XYZ o, x, y;
    if (const Sketch* s = f.path.empty() ? nullptr : findSketch(part, f.path)) {
        why = pathWire(f, *s, scale, wire);
        if (!why.empty()) return false;
        if (s->space) return flatWire(wire, normal, planar);
        sketchFrame(*s, scale, o, x, y, normal);
        planar = true;
        return true;
    }
    if (f.planeRefs.empty()) { why = "choose the curve it follows: a sketch, a path, a sketch curve or an edge."; return false; }
    if (f.planeRefs.size() > 1) { // several: each worked out alone, then joined end to end, in whatever order they were picked
        TopTools_ListOfShape edges;
        bool flat = true;
        std::string on; // the sketch they're all in
        for (size_t k = 0; k < f.planeRefs.size(); ++k) {
            Feature one = f;
            one.planeRefs = {f.planeRefs[k]};
            TopoDS_Wire piece;
            if (!curvePath(part, one, shape, faces, scale, piece, normal, planar, why)) return false;
            for (TopExp_Explorer e(piece, TopAbs_EDGE); e.More(); e.Next()) edges.Append(e.Current());
            const std::string& key = f.planeRefs[k].key;
            const std::string in = key.rfind(kSketchCurvePrefix, 0) == 0 ? key.substr(0, key.rfind('|')) : "";
            if (k && in != on) flat = false;
            on = in;
        }
        planar = flat && !on.empty(); // all one sketch's: its normal, as left by the last of them
        const int count = edges.Extent();
        BRepBuilderAPI_MakeWire mk;
        mk.Add(edges);
        int joined = 0;
        if (mk.IsDone()) for (TopExp_Explorer e(mk.Wire(), TopAbs_EDGE); e.More(); e.Next()) ++joined;
        if (joined != count) { why = "the curves it follows don't join end to end."; return false; }
        wire = mk.Wire();
        return planar || flatWire(wire, normal, planar);
    }
    const PlaneRef& ref = f.planeRefs[0];
    if (ref.key.rfind(kSketchCurvePrefix, 0) == 0) {
        const size_t start = std::string(kSketchCurvePrefix).size(), bar = ref.key.rfind('|');
        const Sketch* s = bar != std::string::npos && bar > start ? findSketch(part, ref.key.substr(start, bar - start)) : nullptr;
        const SkEntity* e = s ? findEntity(*s, std::atoi(ref.key.c_str() + bar + 1)) : nullptr;
        const SkConstraint* along = s ? skPathOf(*s, std::atoi(ref.key.c_str() + bar + 1)) : nullptr;
        if (!e && !along) { why = along || !s ? "the sketch it follows no longer exists." : "the curve it follows no longer exists."; return false; }
        Sketch one = *s;
        one.entities.clear();
        for (const SkEntity& k : s->entities) if (along ? std::find(along->path.begin(), along->path.end(), k.id) != along->path.end() : k.id == e->id) one.entities.push_back(k);
        for (SkEntity& k : one.entities) k.construction = false;
        why = pathWire(f, one, scale, wire);
        if (!why.empty()) return false;
        if (s->space) return flatWire(wire, normal, planar);
        sketchFrame(*s, scale, o, x, y, normal);
        planar = true;
        return true;
    }
    if (ref.type != PlaneRef::Edge) { why = "the curve it follows has to be an edge, a sketch curve or a sketch."; return false; }
    const gp_XYZ hint = gp_XYZ(ref.hint[0], ref.hint[1], ref.hint[2]) * scale;
    double best = 1e300;
    TopoDS_Edge chosen;
    for (const TopoDS_Edge& e : edgesWithKey(shape, faces, ref.key)) {
        BRepAdaptor_Curve c(e);
        const double d = (c.Value(0.5 * (c.FirstParameter() + c.LastParameter())).XYZ() - hint).Modulus();
        if (d < best) { best = d; chosen = e; }
    }
    if (chosen.IsNull()) { why = "the edge it follows no longer exists."; return false; }
    wire = BRepBuilderAPI_MakeWire(chosen).Wire();
    BRepLib_FindSurface flat(chosen, 1e-7, true);
    if (flat.Found()) {
        BRepAdaptor_Surface surf(BRepBuilderAPI_MakeFace(flat.Surface(), 1e-7).Face());
        if (surf.GetType() == GeomAbs_Plane) { normal = surf.Plane().Axis().Direction().XYZ(); planar = true; }
    }
    return true;
}

} // namespace
std::string edgeCurveId(const PlaneRef& edge) {
    char at[96];
    std::snprintf(at, sizeof at, "%.9g;%.9g;%.9g;", edge.hint[0], edge.hint[1], edge.hint[2]);
    return kEdgeCurvePrefix + std::string(at) + edge.key;
}
PlaneRef edgeCurveRef(const std::string& id) {
    PlaneRef r;
    r.type = PlaneRef::Edge;
    const char* at = id.c_str() + std::strlen(kEdgeCurvePrefix);
    for (double& h : r.hint) { char* end; h = std::strtod(at, &end); at = *end ? end + 1 : end; }
    r.key = at;
    return r;
}
bool edgeWire(const Part& part, const PlaneRef& edge, const TopoDS_Shape& shape, const std::vector<FaceRec>& faces, double scale, TopoDS_Wire& wire, std::string& why) {
    Feature f;
    f.planeRefs = {edge};
    gp_XYZ normal;
    bool planar;
    return curvePath(part, f, shape, faces, scale, wire, normal, planar, why);
}
// Fill Surface and Blend Surface: the edges found on the part with the faces beside them, given to patch.cpp. An edge
// between two faces continues the one that heads for where the patch goes, or the other when its patchEdges entry says so.
std::string buildPatchSurface(const Part& part, const Feature& f, const TopoDS_Shape& shape, const std::vector<FaceRec>& faces, double scale,
                              TopoDS_Shape& out, std::vector<FaceRec>& named, std::vector<Issue>& issues) {
    const bool blend = f.kind == Kind::BlendSurface;
    TopTools_IndexedDataMapOfShapeListOfShape around;
    if (!shape.IsNull()) TopExp::MapShapesAndAncestors(shape, TopAbs_EDGE, TopAbs_FACE, around);
    struct Pick { std::string key; TopoDS_Edge edge; std::vector<TopoDS_Face> beside; };
    std::string why;
    auto find = [&](const std::vector<PlaneRef>& refs, std::vector<Pick>& picks) {
        for (const PlaneRef& ref : refs) {
            if (ref.type != PlaneRef::Edge) { why = "only edges and curves can bound it."; return false; }
            const gp_XYZ hint = gp_XYZ(ref.hint[0], ref.hint[1], ref.hint[2]) * scale;
            double best = 1e300;
            Pick p{ref.key};
            for (const TopoDS_Edge& e : edgesWithKey(shape, faces, ref.key)) {
                BRepAdaptor_Curve c(e);
                const double d = (c.Value(0.5 * (c.FirstParameter() + c.LastParameter())).XYZ() - hint).Modulus();
                if (d < best) { best = d; p.edge = e; }
            }
            if (p.edge.IsNull()) { // a sketch's curve, with no face beside it
                TopoDS_Wire wire;
                std::string none;
                if (ref.key.rfind(kSketchCurvePrefix, 0) != 0 || !edgeWire(part, ref, shape, faces, scale, wire, none)) { why = "one of its edges no longer exists."; return false; }
                for (TopExp_Explorer e(wire, TopAbs_EDGE); e.More(); e.Next()) { p.edge = TopoDS::Edge(e.Current()); picks.push_back(p); }
                continue;
            }
            for (TopTools_ListOfShape::Iterator it(around.FindFromKey(p.edge)); it.More(); it.Next()) {
                const TopoDS_Face face = TopoDS::Face(it.Value());
                if (p.beside.empty() || !p.beside[0].IsSame(face)) p.beside.push_back(face);
            }
            picks.push_back(p);
        }
        return true;
    };
    std::vector<Pick> picks[2];
    if (!find(f.planeRefs, picks[0]) || (blend && !find(f.planeRefs2, picks[1]))) return f.id + ": " + why;
    if (picks[0].empty() || (blend && picks[1].empty())) return f.id + (blend ? ": choose the edges it goes from, and the edges it goes to." : ": choose the edges all around it.");
    std::vector<PatchSide> sides[2];
    Bnd_Box box;
    for (int k = 0; k < (blend ? 2 : 1); ++k) for (const Pick& p : picks[k]) { sides[k].push_back({p.edge, {}, 0}); BRepBndLib::Add(p.edge, box); }
    const double size = std::sqrt(box.SquareExtent());
    for (int k = 0; k < (blend ? 2 : 1); ++k) {
        const gp_XYZ goal = middleOf(sides[blend ? 1 - k : k]);
        for (size_t i = 0; i < picks[k].size(); ++i) {
            const Pick& p = picks[k][i];
            const auto own = f.patchEdges.find(p.key);
            TopoDS_Face face = p.beside.size() == 1 ? p.beside[0] : faceTowards(p.edge, p.beside, goal);
            if (own != f.patchEdges.end() && own->second.other && p.beside.size() > 1) face = p.beside[p.beside[0].IsSame(face) ? 1 : 0];
            sides[k][i].face = face;
            sides[k][i].contact = std::clamp(own != f.patchEdges.end() && own->second.contact >= 0 ? own->second.contact : k ? f.contact2 : f.contact, 0, blend ? 3 : 2);
        }
    }
    std::vector<TopoDS_Face> made;
    try {
        why = blend ? blendBetween(sides[0], sides[1], f.pull1, f.pull2, f.flipNormal, size, made) : fillLoop(sides[0], size, made);
    } catch (const Standard_Failure&) { why = "the geometry kernel couldn't make it."; }
    if (!why.empty()) return f.id + ": " + why;
    // What it came to, measured on the result itself against what was asked of each edge.
    double angle = 0, curvature = 0;
    for (int k = 0; k < 2; ++k)
        for (const PatchSide& s : sides[k]) {
            if (!s.contact || s.face.IsNull()) continue;
            const PatchFit fit = measurePatch({s}, made, 12);
            angle = std::max(angle, fit.angle);
            if (s.contact > 1) curvature = std::max(curvature, fit.curvature * size);
        }
    char text[240];
    if (angle > 0.1) std::snprintf(text, sizeof text, ": it's up to %.2g degrees off tangent to the faces beside it. They may not agree with each other where they meet.", angle);
    else if (curvature > 0.05) std::snprintf(text, sizeof text, ": it's tangent to the faces beside it, but can't quite keep their curvature. They may not agree with each other where they meet.");
    if (angle > 0.1 || curvature > 0.05) issues.push_back({Issue::Warn, f.id + text});

    BRep_Builder bb;
    TopoDS_Shell shell;
    bb.MakeShell(shell);
    if (made.size() == 1) bb.Add(shell, made[0]);
    else {
        BRepBuilderAPI_Sewing sew(std::max(1e-6 * size, 1e-7));
        for (const TopoDS_Face& face : made) sew.Add(face);
        sew.Perform();
        for (TopoDS_Face& face : made) if (sew.IsModified(face)) face = TopoDS::Face(sew.Modified(face));
        TopExp_Explorer e(sew.SewedShape(), TopAbs_SHELL);
        if (!e.More()) return f.id + ": its faces couldn't be joined.";
        shell = TopoDS::Shell(e.Current());
        for (TopoDS_Face& face : made) for (TopExp_Explorer x(shell, TopAbs_FACE); x.More(); x.Next()) if (x.Current().IsSame(face)) face = TopoDS::Face(x.Current()); // turned as the shell has it
    }
    TopoDS_Compound all;
    bb.MakeCompound(all);
    bb.Add(all, shell);
    for (size_t i = 0; i < made.size(); ++i) { const std::string root = f.id + "/face" + std::to_string(i + 1); named.push_back({made[i], root, root, f.id}); }
    out = all;
    return {};
}
// Planar Surface (see Feature::kind PlanarSurface in model.cpp's rebuild). From a sketch: the faces an extrude of it would
// start with, so its regions and holes work the same, turned to face along the sketch's normal. From edges
// (planeRefs, each an Edge with its hint): their closed loops, which must share one plane; loops inside others are holes,
// and loops inside holes are faces again.
std::string buildPlanarSurface(const Feature& f, const Sketch* sk, const TopoDS_Shape& shape, const std::vector<FaceRec>& faces, double scale,
                               TopoDS_Shape& out, std::vector<FaceRec>& named) {
    BRep_Builder bb;
    TopoDS_Compound all;
    bb.MakeCompound(all);
    std::vector<TopoDS_Face> made;
    if (sk) {
        Feature probe = f;
        probe.kind = Kind::Extrude;
        probe.op = Op::NewBody;
        probe.surface = probe.thin = false;
        probe.c = 1;
        probe.endType = Feature::EndDistance;
        probe.startType = Feature::StartSketch;
        probe.planeRefs.clear();
        TopoDS_Shape solid;
        std::vector<FaceRec> pieces;
        if (const std::string err = buildSketchSolid(probe, *sk, scale, solid, pieces); !err.empty()) return f.id + ": its sketch has no closed area to fill. " + err;
        const std::string start = f.id + "/start";
        for (const FaceRec& r : pieces) if (r.root.compare(0, start.size(), start) == 0) made.push_back(TopoDS::Face(r.face.Reversed())); // the start faced back; this faces along the normal
        if (made.empty()) return f.id + ": its sketch has no closed area to fill.";
    } else {
        if (f.planeRefs.empty()) return f.id + ": choose a sketch, or closed edges on one plane.";
        Handle(TopTools_HSequenceOfShape) edges = new TopTools_HSequenceOfShape, wires;
        for (const PlaneRef& ref : f.planeRefs) {
            if (ref.type != PlaneRef::Edge) return f.id + ": only edges can bound it, or a sketch.";
            const gp_XYZ hint = gp_XYZ(ref.hint[0], ref.hint[1], ref.hint[2]) * scale;
            double best = 1e300;
            TopoDS_Edge chosen;
            for (const TopoDS_Edge& e : edgesWithKey(shape, faces, ref.key)) {
                BRepAdaptor_Curve c(e);
                const double d = (c.Value(0.5 * (c.FirstParameter() + c.LastParameter())).XYZ() - hint).Modulus();
                if (d < best) { best = d; chosen = e; }
            }
            if (chosen.IsNull()) return f.id + ": one of its edges no longer exists.";
            edges->Append(chosen);
        }
        ShapeAnalysis_FreeBounds::ConnectEdgesToWires(edges, 1e-6 * scale + 1e-9, false, wires);
        TopoDS_Compound loops;
        bb.MakeCompound(loops);
        for (int i = 1; i <= wires->Length(); ++i) {
            if (!BRep_Tool::IsClosed(wires->Value(i))) return f.id + ": its edges don't close a loop. Pick every edge around it.";
            bb.Add(loops, wires->Value(i));
        }
        BRepLib_FindSurface flat(loops, 1e-6 * scale + 1e-9, true);
        if (!flat.Found()) return f.id + ": all its edges must be on the same plane.";
        const Handle(Geom_Surface) plane = flat.Surface();
        // Each loop as a face of its own, biggest first, to see which lies inside which.
        struct Loop { TopoDS_Wire wire; TopoDS_Face face; double area; int depth = 0, parent = -1; };
        std::vector<Loop> list;
        for (int i = 1; i <= wires->Length(); ++i) {
            BRepBuilderAPI_MakeFace mk(plane, TopoDS::Wire(wires->Value(i)), true);
            if (!mk.IsDone()) return f.id + ": one of its loops couldn't be filled.";
            ShapeFix_Face fix(mk.Face());
            fix.Perform();
            GProp_GProps g;
            BRepGProp::SurfaceProperties(fix.Face(), g);
            list.push_back({TopoDS::Wire(wires->Value(i)), fix.Face(), std::abs(g.Mass())});
        }
        std::sort(list.begin(), list.end(), [](const Loop& a, const Loop& b) { return a.area > b.area; });
        for (size_t k = 0; k < list.size(); ++k) {
            TopExp_Explorer v(list[k].wire, TopAbs_VERTEX);
            const gp_Pnt p = BRep_Tool::Pnt(TopoDS::Vertex(v.Current()));
            for (size_t j = 0; j < k; ++j) {
                BRepClass_FaceClassifier in(list[j].face, p, 1e-6 * scale + 1e-9);
                if (in.State() == TopAbs_IN) { list[k].depth = list[j].depth + 1; list[k].parent = (int)j; } // the smallest holding it comes last
            }
        }
        for (size_t k = 0; k < list.size(); ++k) {
            if (list[k].depth % 2) continue; // a hole
            BRepBuilderAPI_MakeFace mk(list[k].face);
            for (size_t j = 0; j < list.size(); ++j) if (list[j].parent == (int)k && list[j].depth % 2) mk.Add(TopoDS::Wire(list[j].wire.Reversed()));
            ShapeFix_Face fix(mk.Face());
            fix.FixOrientation();
            fix.Perform();
            made.push_back(fix.Face());
        }
    }
    int n = 0;
    for (const TopoDS_Face& face : made) {
        TopoDS_Shell shell;
        bb.MakeShell(shell);
        bb.Add(shell, face);
        bb.Add(all, shell);
        const std::string root = f.id + "/face" + std::to_string(++n);
        named.push_back({face, root, root, f.id});
    }
    out = all;
    return {};
}
namespace {
// A flat boundary's segments in a frame's own coordinates (part units): a sketch's curves, or a flat face's edges.
bool fillBoundary(const Part& part, const Feature& f, const TopoDS_Shape& shape, const std::vector<FaceRec>& faces, const std::vector<RefPlane>& planes, double scale,
                  gp_XYZ& origin, gp_XYZ& x, gp_XYZ& y, gp_XYZ& n, std::vector<std::array<double, 4>>& segments, std::string& why) {
    if (const Sketch* s = f.sketch.empty() ? nullptr : findSketch(part, f.sketch)) {
        sketchFrame(*s, scale, origin, x, y, n);
        for (const SkEntity& e : s->entities) {
            if (e.construction) continue;
            std::vector<std::pair<double, double>> line;
            skOutline(*s, e, line);
            for (size_t k = 1; k < line.size(); ++k) segments.push_back({line[k - 1].first, line[k - 1].second, line[k].first, line[k].second});
        }
        if (segments.empty()) { why = "its sketch has no curves to fill."; return false; }
        return true;
    }
    if (f.planeRefs.empty() || f.planeRefs[0].type != PlaneRef::Face) { why = "choose what it fills: a flat face, or a sketch of closed curves."; return false; }
    if (!refFrame(f, f.planeRefs[0], shape, faces, planes, scale, origin, x, y, n, why)) return false;
    for (const FaceRec& r : faces) {
        if (r.root != f.planeRefs[0].key) continue;
        for (TopExp_Explorer e(r.face, TopAbs_EDGE); e.More(); e.Next()) {
            BRepAdaptor_Curve c(TopoDS::Edge(e.Current()));
            const int steps = c.GetType() == GeomAbs_Line ? 1 : 64;
            gp_XYZ last;
            for (int k = 0; k <= steps; ++k) {
                const gp_XYZ p = c.Value(c.FirstParameter() + (c.LastParameter() - c.FirstParameter()) * k / steps).XYZ() - origin;
                const gp_XYZ q(p.Dot(x) / scale, p.Dot(y) / scale, 0);
                if (k) segments.push_back({last.X(), last.Y(), q.X(), q.Y()});
                last = q;
            }
        }
    }
    if (segments.empty()) { why = "the face it fills no longer exists."; return false; }
    return true;
}
// The point and direction at distance d along a curve, from its end with back.
bool onWire(const BRepAdaptor_CompCurve& c, double d, double length, bool back, gp_Pnt& p, gp_Vec& t) {
    const double u0 = back ? c.LastParameter() : c.FirstParameter();
    double u = u0;
    if (d > 0) {
        GCPnts_AbscissaPoint at(c, back ? -std::min(d, length) : std::min(d, length), u0);
        if (!at.IsDone()) return false;
        u = at.Parameter();
    }
    c.D1(u, p, t);
    if (back) t.Reverse();
    return true;
}
// Whether p lies on a curve, and how far along it from its start.
bool alongWire(const BRepAdaptor_CompCurve& c, const gp_XYZ& p, double length, double& d) {
    double best = c.Value(c.FirstParameter()).Distance(gp_Pnt(p)), u = c.FirstParameter();
    if (const double end = c.Value(c.LastParameter()).Distance(gp_Pnt(p)); end < best) { best = end; u = c.LastParameter(); }
    for (int k = 0; k < c.NbIntervals(GeomAbs_C1); ++k) {
        TColStd_Array1OfReal at(1, c.NbIntervals(GeomAbs_C1) + 1);
        c.Intervals(at, GeomAbs_C1);
        for (double corner : {at(k + 1), at(k + 2)}) if (const double off = c.Value(corner).Distance(gp_Pnt(p)); off < best) { best = off; u = corner; }
        Extrema_ExtPC near(gp_Pnt(p), c, at(k + 1), at(k + 2));
        if (near.IsDone()) for (int i = 1; i <= near.NbExt(); ++i) if (std::sqrt(near.SquareDistance(i)) < best) { best = std::sqrt(near.SquareDistance(i)); u = near.Point(i).Parameter(); }
    }
    if (best > 1e-6 * std::max(length, 1e-3)) return false;
    d = u > c.FirstParameter() ? GCPnts_AbscissaPoint::Length(c, c.FirstParameter(), u) : 0;
    return true;
}
} // namespace

bool patternSpacing(const Part& part, const Feature& f, const TopoDS_Shape& shape, const std::vector<FaceRec>& faces, double scale, int count, const gp_XYZ& center, const gp_XYZ& direction, double& step, std::string* whyOut, double* lengthOut) {
    const double sign = f.flipNormal ? -1 : 1;
    const bool plain = f.spread == kStepSpacing || f.spread == kStepTotal; // needs no line; its length is only told when there is one
    if (plain) step = sign * f.b * scale / (f.spread == kStepTotal ? std::max(count - 1, 1) : 1);
    auto fail = [&](const std::string& text) { if (whyOut && !plain) *whyOut = text; return plain; };
    const char* const what = f.spread == kStepPercent ? "a percentage is of a line's length: choose a straight edge or a sketch line as its direction." : "choose a straight edge or a sketch line as its direction, for the copies to spread along.";
    const bool line = !f.planeRefs.empty() && (f.planeRefs[0].type == PlaneRef::Edge || f.planeRefs[0].key.rfind(kSketchCurvePrefix, 0) == 0);
    TopoDS_Wire wire;
    gp_XYZ normal;
    bool planar;
    std::string why;
    Feature one;
    one.id = f.id;
    if (line) one.planeRefs = {f.planeRefs[0]};
    if (!line || !curvePath(part, one, shape, faces, scale, wire, normal, planar, why)) return fail(line ? why : what);
    BRepAdaptor_CompCurve c(wire);
    const gp_XYZ a = c.Value(c.FirstParameter()).XYZ(), b = c.Value(c.LastParameter()).XYZ();
    const double length = (b - a).Modulus();
    if (length < 1e-9 || std::abs(GCPnts_AbscissaPoint::Length(c) - length) > 1e-6 * length) return fail(what);
    if (lengthOut) *lengthOut = length;
    if (plain) return true;
    if (f.spread == kStepPercent) { step = sign * length * f.b / 100; return true; }
    // Evenly, from the middle of what's repeated to the line's end it runs to; from that end, back to the other.
    const gp_XYZ way = direction.Normalized() * sign;
    const double ends[2] = {(a - center).Dot(way), (b - center).Dot(way)};
    double over = std::max(ends[0], ends[1]);
    if (over < 1e-6 * length) over = std::min(ends[0], ends[1]);
    step = sign * over / std::max(count - 1, 1);
    return true;
}

bool pointsAlong(const Part& part, const Feature& f, const TopoDS_Shape& shape, const std::vector<FaceRec>& faces, double scale, std::vector<RefPoint>& out, std::string* whyOut, std::vector<Issue>* notes, double* lengthOut) {
    auto fail = [&](const std::string& text) { if (whyOut) *whyOut = text; return false; };
    TopoDS_Wire wire;
    gp_XYZ normal;
    bool planar;
    std::string why;
    if (f.path.empty() && f.planeRefs.empty()) return fail("choose the curve its points run along: an edge, a sketch curve or a sketch.");
    if (!curvePath(part, f, shape, faces, scale, wire, normal, planar, why)) return fail(why);
    BRepAdaptor_CompCurve c(wire);
    const double length = GCPnts_AbscissaPoint::Length(c);
    if (!(length > 1e-12)) return fail("the curve its points run along has no length.");
    if (lengthOut) *lengthOut = length;
    const bool closed = c.Value(c.FirstParameter()).Distance(c.Value(c.LastParameter())) < 1e-7 * std::max(1.0, length);
    const int n = std::clamp((int)std::lround(f.a), 1, 1000);
    const double start = f.spread == kStepPercent ? length * f.fromDistance / 100 : f.fromDistance * scale, room = length - start;
    if (start < 0 || room < -1e-9 * length) return fail("its first point is past the end of the curve.");
    double first = start, step = 0;
    switch (f.spread) {
    case kStepEven:
        if (closed) step = length / n;
        else if (!f.withEnds) { step = room / (n + 1); first = start + step; }
        else if (n == 1) first = start + room / 2;
        else step = room / (n - 1);
        break;
    case kStepPercent: step = length * f.b / 100; break;
    case kStepTotal: step = f.b * scale / std::max(n - 1, 1); break;
    default: step = f.b * scale;
    }
    if (n > 1 && !(step > 1e-9 * length)) return fail("the spacing between its points has to be above zero.");
    for (int k = 0; k < n; ++k) {
        double d = first + k * step;
        if (closed ? d - first > length * (1 - 1e-9) : d > length * (1 + 1e-9)) {
            if (notes) notes->push_back({Issue::Warn, f.id + ": only " + std::to_string(k) + " of its points fit along the curve at this spacing."});
            break;
        }
        if (closed && d > length) d -= length;
        gp_Pnt p;
        gp_Vec t;
        if (!onWire(c, d, length, f.flipNormal, p, t)) return fail("its points couldn't be placed along the curve.");
        out.push_back({k ? f.id + "/" + std::to_string(k + 1) : f.id, {p.X() / scale, p.Y() / scale, p.Z() / scale}});
    }
    return true;
}

bool patternMoves(const Part& part, const Feature& f, const TopoDS_Shape& shape, const std::vector<FaceRec>& faces, const std::vector<RefPlane>& planes, double scale,
                  const gp_XYZ& center, std::vector<gp_Trsf>& out, std::string* whyOut, std::vector<Issue>* notes, double* lengthOut, bool fromCenter) {
    std::string why;
    auto fail = [&](const std::string& text) { if (whyOut) *whyOut = text; return false; };
    auto note = [&](const std::string& text) { if (notes) notes->push_back({Issue::Warn, f.id + ": " + text}); };
    const double kPiHere = 3.14159265358979323846;
    if (f.kind == Kind::CurvePattern) {
        TopoDS_Wire wire;
        gp_XYZ normal;
        bool planar = false;
        if (!curvePath(part, f, shape, faces, scale, wire, normal, planar, why)) return fail(why);
        BRepAdaptor_CompCurve c(wire);
        const double length = GCPnts_AbscissaPoint::Length(c);
        if (!(length > 1e-12)) return fail("the curve it follows has no length.");
        if (lengthOut) *lengthOut = length;
        const bool closed = c.Value(c.FirstParameter()).Distance(c.Value(c.LastParameter())) < 1e-7 * std::max(1.0, length);
        const int n = std::clamp((int)std::lround(f.a), 1, 1000);
        bool back = f.flipNormal;
        double start = 0; // where on the curve the copies run on from, the way they run
        if (fromCenter && alongWire(c, center, length, start)) {
            if (back) start = length - start;
            if (!closed && length - start < 1e-6 * length) { back = !back; start = length - start; } // at its end: back along it
            if (start < 1e-9 * length || (closed && length - start < 1e-9 * length)) start = 0;
        } else fromCenter = false;
        const double room = closed ? length : length - start;
        const double step = f.patternEqual ? (closed ? length / n : (n > 1 ? room / (n - 1) : 0)) : f.spread == kStepPercent ? length * f.b / 100 : f.spread == kStepTotal ? f.b * scale / std::max(n - 1, 1) : f.b * scale;
        gp_Pnt p0;
        gp_Vec t0;
        if (!onWire(c, start, length, back, p0, t0)) return fail("the copies couldn't be placed along the curve.");
        for (int k = 1; k < n; ++k) {
            const double d = k * step;
            if (d < 0 || d > room * (1 + 1e-9) || (fromCenter && closed && d > room * (1 - 1e-9))) { note("only " + std::to_string(k) + " fit along the curve at this spacing."); break; }
            gp_Pnt p;
            gp_Vec t;
            if (!onWire(c, start + d > length * (1 + 1e-9) ? start + d - length : start + d, length, back, p, t)) return fail("copy " + std::to_string(k) + " couldn't be placed along the curve.");
            gp_Trsf turn;
            if (f.patternAlign && t0.Magnitude() > 1e-12 && t.Magnitude() > 1e-12) {
                if (planar) turn = turnAbout(p0.XYZ(), normal, gp_Dir(t0).AngleWithRef(gp_Dir(t), gp_Dir(normal)));
                else {
                    const gp_XYZ axis = t0.XYZ().Crossed(t.XYZ());
                    if (axis.Modulus() > 1e-9 * t0.Magnitude() * t.Magnitude()) turn = turnAbout(p0.XYZ(), axis, gp_Dir(t0).Angle(gp_Dir(t)));
                }
            }
            out.push_back(moveBy(p.XYZ() - p0.XYZ()) * turn);
        }
        return true;
    }
    if (f.kind == Kind::SketchPattern) {
        const Sketch* s = f.sketch.empty() ? nullptr : findSketch(part, f.sketch);
        if (!s && f.refs2.empty()) return fail("choose the points the copies go to: point features, corners, sketch points or a whole sketch.");
        gp_XYZ from = center;
        if (!f.planeRefs.empty() && f.planeRefs[0].type == PlaneRef::Point && !refPointOf(part, f.planeRefs[0], shape, faces, scale, from)) return fail("the point it goes by no longer exists.");
        auto toPoints = [&] { // the points chosen one by one: what's repeated lands right on each
            int step = (int)part.features.size();
            for (int i = 0; i < (int)part.features.size(); ++i) if (part.features[i].id == f.id) step = i;
            for (const PlaneRef& r : f.refs2) {
                std::vector<gp_XYZ> at;
                std::string key = r.key;
                if (key.rfind(kNamedPointPrefix, 0) == 0) if (const std::string one = pointIdKey(part, pointNameOf(part, key), step); !one.empty()) key = one;
                if (key.rfind(kRefPointPrefix, 0) == 0 && g_refPoints) // a feature's points, however many it makes
                    for (const RefPoint& p : *g_refPoints) if (isPointOf(p.id, key.substr(std::strlen(kRefPointPrefix)))) at.push_back(gp_XYZ(p.at[0], p.at[1], p.at[2]) * scale);
                if (gp_XYZ one; at.empty() && refPointOf(part, r, shape, faces, scale, one)) at.push_back(one);
                if (at.empty()) note("one of the points its copies go to isn't there anymore.");
                for (const gp_XYZ& to : at) {
                    const gp_XYZ move = to - from;
                    const double same = 1e-9 * std::max(1.0, scale);
                    if (move.Modulus() < same || std::any_of(out.begin(), out.end(), [&](const gp_Trsf& t) { return (t.TranslationPart() - move).Modulus() < same; })) continue; // the source or a copy is there
                    out.push_back(moveBy(move));
                }
            }
            if (out.empty()) note("none of its points is away from what's repeated: choose points (or a sketch with points or circles) where the copies go.");
            return true;
        };
        if (!s) return toPoints();
        gp_XYZ origin, x, y, n;
        sketchFrame(*s, scale, origin, x, y, n);
        const gp_XYZ ref = from - n * (from - origin).Dot(n); // onto the sketch's plane, so copies keep their height above it
        const bool before = f.constructionPoints == 2; // from a file made before the choice: read as it was then
        std::set<int> onCurves, centers;
        std::vector<int> spots;
        for (const SkEntity& e : s->entities) {
            if (e.type != SkType::Circle) { for (int p : skCurvePoints(e)) onCurves.insert(p); continue; }
            centers.insert(e.p0);
            if (before || !e.construction) spots.push_back(e.p0);
        }
        if (before) std::erase_if(spots, [&](int id) { return onCurves.count(id) > 0; });
        for (const SkPoint& p : s->points) if (!onCurves.count(p.id) && !centers.count(p.id) && !skIsRef(*s, p.id)) spots.push_back(p.id);
        for (const bool construction : {false, true}) // construction last, so turning it on leaves the other copies' numbers alone
            if (construction ? f.constructionPoints == 1 : !before)
                for (const SkEntity& e : s->entities)
                    if (e.construction == construction && !skIsRef(*s, e.id) && !skIsTextItem(*s, e.id))
                        for (int id : {e.p0, e.p1, e.p2}) if (id && std::find(spots.begin(), spots.end(), id) == spots.end()) spots.push_back(id);
        for (int id : spots) {
            const SkPoint* p = findPoint(*s, id);
            if (!p) continue;
            double w[3];
            sketchToWorld(*s, p->x, p->y, scale, w, p->z);
            const gp_XYZ to(w[0], w[1], w[2]);
            if ((to - ref).Modulus() < 1e-9 * std::max(1.0, scale)) continue; // where the source already is
            if (!before && std::any_of(out.begin(), out.end(), [&](const gp_Trsf& t) { return (t.TranslationPart() - (to - ref)).Modulus() < 1e-9 * std::max(1.0, scale); })) continue; // two points in one place
            out.push_back(moveBy(to - ref));
        }
        return toPoints();
    }
    if (f.kind == Kind::FillPattern) {
        gp_XYZ origin, x, y, n;
        std::vector<std::array<double, 4>> segments;
        if (!fillBoundary(part, f, shape, faces, planes, scale, origin, x, y, n, segments, why)) return fail(why);
        const gp_XYZ c = center - origin;
        const double cx = c.Dot(x) / scale, cy = c.Dot(y) / scale;
        bool capped = false;
        for (const auto& [u, v] : fillPatternSpots(segments, cx, cy, f.b, f.fillStagger, f.fillMargin, f.tiltDeg, f.fillLayout, 999, capped))
            out.push_back(moveBy((x * (u - cx) + y * (v - cy)) * scale));
        if (capped) note("stopped at 1000 copies: make the spacing larger.");
        if (out.empty()) note("no copy fits inside the boundary at this spacing and margin.");
        return true;
    }
    if (f.kind == Kind::TablePattern) {
        gp_XYZ origin(0, 0, 0), x(1, 0, 0), y(0, 1, 0), n(0, 0, 1);
        if (!f.planeRefs.empty() && !refFrame(f, f.planeRefs[0], shape, faces, planes, scale, origin, x, y, n, why)) return fail(why);
        for (const std::vector<TableCell>& row : f.table) {
            auto cell = [&](size_t k) { return k < row.size() ? row[k].value : 0.0; };
            out.push_back(moveBy((x * cell(0) + y * cell(1) + n * cell(2)) * scale) * turnAbout(center, n, cell(3) * kPiHere / 180));
        }
        return true;
    }
    return fail("this kind of pattern has no moves.");
}

bool moveBodyTrsf(const Part& part, const Feature& f, const TopoDS_Shape& shape, const std::vector<FaceRec>& faces, double scale, const gp_XYZ& center, gp_Trsf& out, std::string* why) {
    if (!(f.moveScale > 0)) { if (why) *why = "the scale has to be above zero."; return false; }
    gp_XYZ shift(f.x * scale, f.y * scale, f.z * scale);
    if (f.planeRefs.size() >= 2) {
        gp_XYZ from, to;
        if (!refPointOf(part, f.planeRefs[0], shape, faces, scale, from) || !refPointOf(part, f.planeRefs[1], shape, faces, scale, to)) { if (why) *why = "a point it moves from or to no longer exists."; return false; }
        shift += to - from;
    }
    const gp_XYZ pivot = f.movePivot == 1 ? center : gp_XYZ(0, 0, 0);
    const double kPiHere = 3.14159265358979323846;
    gp_Trsf grow;
    if (std::abs(f.moveScale - 1) > 1e-12) grow.SetScale(gp_Pnt(pivot), f.moveScale);
    out = moveBy(shift) * turnAbout(pivot, gp_XYZ(0, 0, 1), f.c * kPiHere / 180) * turnAbout(pivot, gp_XYZ(0, 1, 0), f.b * kPiHere / 180) * turnAbout(pivot, gp_XYZ(1, 0, 0), f.a * kPiHere / 180) * grow;
    return true;
}

std::string buildSketchSolid(const Feature& f, const Sketch& s, double scale, TopoDS_Shape& solid, std::vector<FaceRec>& faces, const Sketch* path, const double* outsideAxis, std::vector<Issue>* issues,
                             const TopoDS_Wire* givenSpine, const std::vector<TopoDS_Wire>* guides) {
    struct Given {
        const TopoDS_Wire* was = g_givenSpine;
        const std::vector<TopoDS_Wire>* guidesWere = g_givenGuides;
        ~Given() { g_givenSpine = was; g_givenGuides = guidesWere; }
    } keep; // back as it was, however this returns
    g_givenSpine = givenSpine;
    g_givenGuides = guides;
    return sketchSolid(f, s, scale, solid, faces, path, outsideAxis, issues, nullptr, true);
}

bool skRegions(const Sketch& s, const Feature& f, double scale, std::vector<SkRegion>& out, std::string* why) {
    out.clear();
    try {
        Feature probe = f;
        probe.thin = false;
        probe.startOffset = 0;
        probe.regions.clear();
        // A revolve around an axis outside its sketch keeps every line; only the axis matters here, not where it is.
        const double outside[6] = {0, 0, 0, 0, 0, 1};
        const bool useOutside = f.kind == Kind::Revolve && !f.planeRefs.empty();
        RegionSplit split;
        TopoDS_Shape none;
        std::vector<FaceRec> named;
        const std::string err = sketchSolid(probe, s, scale, none, named, nullptr, useOutside ? outside : nullptr, nullptr, &split, true);
        if (!err.empty()) { if (why) *why = err; return false; }
        gp_Dir X, Y, N;
        gp_XYZ base;
        planeAxes(s, X, Y, N, base);
        const gp_XYZ O = (base + N.XYZ() * s.offset) * scale;
        for (const RegionArea& a : split.areas) {
            SkRegion r;
            r.key = a.key;
            r.automatic = a.automatic;
            BRepMesh_IncrementalMesh(a.face, 0.002 * split.size, false, 0.3, false);
            TopLoc_Location loc;
            Handle(Poly_Triangulation) tri = BRep_Tool::Triangulation(a.face, loc);
            if (!tri.IsNull()) {
                const gp_Trsf tf = loc.Transformation();
                for (int t = 1; t <= tri->NbTriangles(); ++t) {
                    int n[3];
                    tri->Triangle(t).Get(n[0], n[1], n[2]);
                    std::array<double, 6> one;
                    for (int k = 0; k < 3; ++k) {
                        const gp_XYZ d = tri->Node(n[k]).Transformed(tf).XYZ() - O;
                        one[k * 2] = d.Dot(X.XYZ()) / scale;
                        one[k * 2 + 1] = d.Dot(Y.XYZ()) / scale;
                    }
                    r.triangles.push_back(one);
                }
            }
            // The border as stretches of the sketch's own curves. A curve ending inside the area is run both ways, and
            // its two pieces cancel in the even-odd fill, as it should.
            auto uv = [&](const gp_Pnt& p, double out2[2]) { const gp_XYZ d = p.XYZ() - O; out2[0] = d.Dot(X.XYZ()) / scale; out2[1] = d.Dot(Y.XYZ()) / scale; };
            for (TopExp_Explorer ex(a.face, TopAbs_EDGE); ex.More(); ex.Next()) {
                const int k = split.pieces.FindIndex(ex.Current());
                if (!k) { r.border.clear(); break; }
                const TopoDS_Edge edge = TopoDS::Edge(ex.Current());
                SkRegion::Piece piece;
                piece.curve = split.owner[k - 1];
                uv(BRep_Tool::Pnt(TopExp::FirstVertex(edge)), piece.start); // the vertices, shared with the next piece
                uv(BRep_Tool::Pnt(TopExp::LastVertex(edge)), piece.end);
                BRepAdaptor_Curve c(edge);
                uv(c.Value(0.5 * (c.FirstParameter() + c.LastParameter())), piece.middle);
                r.border.push_back(piece);
            }
            out.push_back(std::move(r));
        }
    } catch (const Standard_Failure&) { if (why) *why = "the sketch's curves couldn't be split into areas."; return false; }
    return true;
}

std::vector<std::string> skRegionsUsed(const Feature& f, const std::vector<SkRegion>& regions) {
    std::vector<std::string> keys;
    if (f.regions.empty()) {
        for (const SkRegion& r : regions) if (r.automatic) keys.push_back(r.key);
        return keys;
    }
    std::vector<std::string> areas;
    for (const SkRegion& r : regions) areas.push_back(r.key);
    std::vector<int> chosen;
    pickRegions(f, areas, nullptr, chosen);
    for (int i : chosen) keys.push_back(areas[i]);
    return keys;
}

// True when a path turns sharply where two of its pieces meet: a corner with no radius.
bool spineHasCorner(const TopoDS_Wire& spine) {
    std::vector<std::pair<gp_Vec, gp_Vec>> ends; // each piece's way in and way out, in the wire's order
    for (BRepTools_WireExplorer e(spine); e.More(); e.Next()) {
        BRepAdaptor_Curve c(e.Current());
        gp_Pnt p;
        gp_Vec in, out;
        c.D1(c.FirstParameter(), p, in);
        c.D1(c.LastParameter(), p, out);
        if (e.Current().Orientation() == TopAbs_REVERSED) { std::swap(in, out); in.Reverse(); out.Reverse(); }
        ends.push_back({in, out});
    }
    const size_t n = ends.size();
    const bool closed = BRep_Tool::IsClosed(spine);
    for (size_t i = 0; i + 1 < n + (closed ? 1 : 0); ++i) {
        const gp_Vec& a = ends[i].second;
        const gp_Vec& b = ends[(i + 1) % n].first;
        if (a.Magnitude() > 1e-12 && b.Magnitude() > 1e-12 && a.Angle(b) > 1e-6) return true;
    }
    return false;
}

namespace {
// A sweep along a path with sharp corners. The plain pipe has no rule for a corner: each piece of the path takes the
// profile its own way and they don't meet. Here each of the profile's loops is swept as a shell mitered at the corners
// (the profile cut by the plane halfway between the two ways, as SolidWorks does), closed into a solid, and the holes
// are cut out of the outer loop's solid. It answers what the naming asks a maker: Shape, FirstShape, LastShape and
// Generated for each profile edge.
using CornerSweep = SweepMaker;
bool cornerSweep(const TopoDS_Shape& input, const TopoDS_Wire& spine, CornerSweep& out) {
    // On a flat path, the profile keeps square to the path's plane; otherwise it turns as little as it can.
    BRepLib_FindSurface flat(spine, -1, true);
    Handle(Geom_Plane) pathPlane = flat.Found() ? Handle(Geom_Plane)::DownCast(flat.Surface()) : Handle(Geom_Plane)();
    BRep_Builder bb;
    TopoDS_Compound all;
    bb.MakeCompound(all);
    int count = 0;
    TopoDS_Shape only;
    for (TopExp_Explorer fe(input, TopAbs_FACE); fe.More(); fe.Next()) {
        const TopoDS_Face face = TopoDS::Face(fe.Current());
        const TopoDS_Wire outer = BRepTools::OuterWire(face);
        TopoDS_Shape body;
        TopoDS_Compound holes;
        bb.MakeCompound(holes);
        bool anyHole = false;
        std::vector<TopoDS_Edge> edges;
        for (TopExp_Explorer we(face, TopAbs_WIRE); we.More(); we.Next()) {
            const TopoDS_Wire wire = TopoDS::Wire(we.Current());
            BRepOffsetAPI_MakePipeShell ps(spine);
            if (!pathPlane.IsNull()) ps.SetMode(pathPlane->Axis().Direction());
            else ps.SetMode(Standard_False); // corrected Frenet
            ps.SetTransitionMode(BRepBuilderAPI_RightCorner);
            ps.Add(wire, Standard_False, Standard_False);
            ps.Build();
            if (!ps.IsDone() || !ps.MakeSolid()) return false;
            for (TopExp_Explorer ee(wire, TopAbs_EDGE); ee.More(); ee.Next()) {
                const TopTools_ListOfShape& gen = ps.Generated(ee.Current());
                if (!out.made.IsBound(ee.Current())) out.made.Bind(ee.Current(), TopTools_ListOfShape());
                for (TopTools_ListOfShape::Iterator it(gen); it.More(); it.Next()) out.made.ChangeFind(ee.Current()).Append(it.Value());
                edges.push_back(TopoDS::Edge(ee.Current()));
            }
            if (wire.IsSame(outer)) body = ps.Shape();
            else { bb.Add(holes, ps.Shape()); anyHole = true; }
        }
        if (body.IsNull()) return false;
        if (anyHole) {
            BRepAlgoAPI_Cut cut(body, holes);
            if (!cut.IsDone()) return false;
            for (const TopoDS_Edge& e : edges) { // the swept faces as the cut left them
                TopTools_ListOfShape kept;
                for (TopTools_ListOfShape::Iterator it(out.made.Find(e)); it.More(); it.Next()) {
                    if (cut.IsDeleted(it.Value())) continue;
                    const TopTools_ListOfShape& mod = cut.Modified(it.Value());
                    if (mod.IsEmpty()) kept.Append(it.Value());
                    else for (TopTools_ListOfShape::Iterator m(mod); m.More(); m.Next()) kept.Append(m.Value());
                }
                out.made.ChangeFind(e) = kept;
            }
            body = cut.Shape();
        }
        bb.Add(all, body);
        only = body;
        ++count;
    }
    if (!count) return false;
    out.shape = count == 1 ? only : TopoDS_Shape(all);
    // The ends: the faces no profile edge made, at the path's start or at its end.
    TopoDS_Vertex v0, v1;
    TopExp::Vertices(spine, v0, v1);
    const gp_Pnt start = BRep_Tool::Pnt(v0), end = BRep_Tool::Pnt(v1);
    TopTools_IndexedMapOfShape sides;
    for (TopTools_DataMapOfShapeListOfShape::Iterator it(out.made); it.More(); it.Next())
        for (TopTools_ListOfShape::Iterator s(it.Value()); s.More(); s.Next()) sides.Add(s.Value());
    TopoDS_Compound first, last;
    bb.MakeCompound(first);
    bb.MakeCompound(last);
    for (TopExp_Explorer e(out.shape, TopAbs_FACE); e.More(); e.Next()) {
        if (sides.Contains(e.Current())) continue;
        GProp_GProps props;
        BRepGProp::SurfaceProperties(e.Current(), props);
        const gp_Pnt c = props.CentreOfMass();
        bb.Add(c.Distance(start) <= c.Distance(end) ? first : last, e.Current());
    }
    out.first = first;
    out.last = last;
    return true;
}

std::string sketchSolid(const Feature& f, const Sketch& s, double scale, TopoDS_Shape& solid, std::vector<FaceRec>& faces, const Sketch* path,
                        const double* outsideAxis, std::vector<Issue>* issues, RegionSplit* listOnly, bool allowRegions) {
    if (s.space) return f.id + ": a 3D sketch can be a path or a guide curve, but not a profile.";
    if ((f.kind == Kind::Extrude || f.kind == Kind::Sweep || f.kind == Kind::Revolve) && f.thin && !listOnly) {
        // A thin wall: the sketch's curves, open or closed, offset by the thickness (or half each way), the offset
        // joined back at open ends by short caps, and that ring extruded as any profile. The new walls are then named
        // after the curves they follow (side/e<id>/thin, /thin2, /cap0, /cap1), so they keep their names through edits.
        if (f.thickness <= 1e-9 || (f.thinSide == 3 && f.thickness2 <= 1e-9)) return f.id + ": the wall thickness has to be above zero.";
        Sketch wall = s;
        wall.offsets.clear();
        std::vector<int> sources;
        bool exactOnly = true; // lines, arcs and circles only: the sketch Offset's own exact walls and corners
        for (const SkEntity& e : wall.entities) {
            if (e.construction || (f.kind == Kind::Revolve && !outsideAxis && e.id == f.axis)) continue; // nor the line it turns around
            for (double z : e.eqZs) if (std::abs(z) > 1e-9) return f.id + ": a helix isn't flat, so it can't be thickened.";
            if (e.type != SkType::Line && e.type != SkType::Arc && e.type != SkType::Circle) exactOnly = false;
            sources.push_back(e.id);
        }
        if (sources.empty()) return f.id + ": its sketch has no curves to thicken.";
        if (!exactOnly || f.thinCorner != 0) { // the sketch Offset's own corners are extended ones
            // Any curves: walls through offset points, renamed after their curves as below.
            std::vector<int> chained;
            std::vector<OffsetChain> chains;
            for (int id : sources) {
                if (findEntity(wall, id)->type == SkType::Ellipse) { OffsetChain c; c.steps.push_back({id, true}); c.closed = true; chains.push_back(c); } // closed on its own
                else chained.push_back(id);
            }
            const std::vector<OffsetChain> joined = offsetChains(wall, chained);
            chains.insert(chains.end(), joined.begin(), joined.end());
            const bool both = f.thinSide >= 2;
            const double distance = f.thinSide == 2 ? 0.5 * f.thickness : f.thickness, second = f.thinSide == 3 ? f.thickness2 : distance, side = f.thinSide == 1 ? -1 : 1;
            ThinSide a, b;
            std::string why = offsetAnySide(wall, chains, distance, side, f.thinCorner, a);
            if (why.empty() && both) why = offsetAnySide(wall, chains, second, -side, f.thinCorner, b);
            if (!why.empty()) {
                if (thinByStrips(f, s, chains, distance, side, both, scale, solid, faces, path, outsideAxis, second).empty()) return {};
                return f.id + ": the thin wall can't be made: " + why;
            }
            std::map<int, std::string> rename;
            std::set<std::string> taken;
            auto name = [&](int id, const std::string& wanted) { // a closed curve's offset comes in two halves: the second is .../b
                const std::string n = taken.count(wanted) ? wanted + "/b" : wanted;
                taken.insert(n);
                rename[id] = n;
            };
            for (const auto& [id, src] : a.made) name(id, "side/e" + std::to_string(src) + "/thin");
            for (const auto& [id, src] : b.made) name(id, "side/e" + std::to_string(src) + "/thin2");
            for (const auto& [id, src] : a.joins) rename[id] = "side/e" + std::to_string(src) + "/join";
            for (const auto& [id, src] : b.joins) rename[id] = "side/e" + std::to_string(src) + "/join2";
            for (const auto& [id, src] : a.rounds) rename[id] = "side/e" + std::to_string(src) + "/round";
            for (const auto& [id, src] : b.rounds) rename[id] = "side/e" + std::to_string(src) + "/round2";
            for (const auto& [id, src, end] : a.exts) rename[id] = "side/e" + std::to_string(src) + "/thin/ext" + std::to_string(end);
            for (const auto& [id, src, end] : b.exts) rename[id] = "side/e" + std::to_string(src) + "/thin2/ext" + std::to_string(end);
            auto endsOf = [&](const SkEntity& e) { return e.type == SkType::Arc ? std::pair<int, int>{e.p1, e.p2} : std::pair<int, int>{e.p0, e.p1}; };
            for (const auto& [end, made] : a.ends) {
                int from = end, to = made;
                if (both) { auto other = b.ends.find(end); if (other == b.ends.end()) continue; from = made; to = other->second; }
                int curve = 0;
                const char* which = "cap0";
                for (int id : sources) {
                    const SkEntity* e = findEntity(wall, id);
                    if (e->type == SkType::Circle || e->type == SkType::Ellipse) continue;
                    const auto [p, q] = endsOf(*e);
                    if (p == end) { curve = id; which = "cap0"; }
                    if (q == end) { curve = id; which = "cap1"; }
                }
                rename[skAddLine(wall, from, to)] = "side/e" + std::to_string(curve) + "/" + which;
            }
            if (both) for (SkEntity& e : wall.entities) if (std::find(sources.begin(), sources.end(), e.id) != sources.end()) e.construction = true;
            Feature plain = f;
            plain.thin = false;
            plain.regions.clear();
            const std::string err = sketchSolid(plain, wall, scale, solid, faces, path, outsideAxis, nullptr, nullptr, false);
            if (!err.empty() || solid.IsNull() || !BRepCheck_Analyzer(solid).IsValid()) { // its outline crosses itself
                faces.clear();
                if (thinByStrips(f, s, chains, distance, side, both, scale, solid, faces, path, outsideAxis, second).empty()) return {};
                return err.empty() ? f.id + ": the thin wall crosses itself, and couldn't be merged." : err;
            }
            for (FaceRec& r : faces)
                for (const auto& [id, name] : rename) {
                    const std::string from = f.id + "/side/e" + std::to_string(id), to = f.id + "/" + name;
                    auto swap = [&](std::string& text) {
                        if (text.compare(0, from.size(), from) == 0 && (text.size() == from.size() || text[from.size()] == '/')) { text = to + text.substr(from.size()); return true; }
                        return false;
                    };
                    if (swap(r.root)) { swap(r.id); break; }
                }
            return {};
        }
        const std::vector<OffsetChain> chains = offsetChains(wall, sources);
        const int firstNew = wall.nextId;
        const bool both = f.thinSide >= 2;
        const double distance = f.thinSide == 2 ? 0.5 * f.thickness : f.thickness, second = f.thinSide == 3 ? f.thickness2 : distance, side = f.thinSide == 1 ? -1 : 1;
        std::vector<int> sideA, sideB;
        std::string why = offsetSide(wall, chains, distance, side, sideA);
        if (why.empty() && both) why = offsetSide(wall, chains, second, -side, sideB);
        if (!why.empty()) {
            if (thinByStrips(f, s, chains, distance, side, both, scale, solid, faces, path, outsideAxis, second).empty()) return {};
            return f.id + ": the thin wall can't be made: " + why;
        }
        std::vector<int> order; // offsetSide makes curves in chain order
        for (const OffsetChain& c : chains) for (const OffsetStep& st : c.steps) order.push_back(st.id);
        std::map<int, std::string> rename;
        for (size_t i = 0; i < order.size() && i < sideA.size(); ++i) rename[sideA[i]] = "side/e" + std::to_string(order[i]) + "/thin";
        for (size_t i = 0; i < order.size() && i < sideB.size(); ++i) rename[sideB[i]] = "side/e" + std::to_string(order[i]) + "/thin2";
        // Caps at the open ends: where a source end has no other curve, between it and its offset (or the two offsets).
        auto endsOf = [&](const SkEntity& e) { return e.type == SkType::Arc ? std::pair<int, int>{e.p1, e.p2} : std::pair<int, int>{e.p0, e.p1}; };
        auto samePlace = [&](int a, int b) { const SkPoint* p = findPoint(wall, a); const SkPoint* q = findPoint(wall, b); return p && q && std::hypot(p->x - q->x, p->y - q->y) < 1e-7; };
        std::map<int, std::vector<int>> offsetsAt; // a source end -> the offset points made for it
        for (const SkConstraint& c : wall.constraints) if (c.type == ConType::OffsetEnd && c.a >= firstNew) offsetsAt[c.b].push_back(c.a);
        for (const auto& [end, made] : offsetsAt) {
            int curve = 0, touching = 0;
            const char* which = "cap0";
            for (int id : sources) {
                const SkEntity* e = findEntity(wall, id);
                if (e->type == SkType::Circle) continue;
                const auto [a, b] = endsOf(*e);
                if (samePlace(a, end)) { ++touching; curve = id; which = "cap0"; }
                if (samePlace(b, end)) { ++touching; curve = id; which = "cap1"; }
            }
            if (touching != 1) continue; // a tangent joint along the chain, not an open end
            int from = 0, to = 0;
            if (both && made.size() == 2) { from = made[0]; to = made[1]; }
            else if (!both && made.size() == 1) { from = end; to = made[0]; }
            else continue;
            rename[skAddLine(wall, from, to)] = "side/e" + std::to_string(curve) + "/" + which;
        }
        if (both) for (SkEntity& e : wall.entities) if (std::find(sources.begin(), sources.end(), e.id) != sources.end()) e.construction = true;
        Feature plain = f;
        plain.thin = false;
        plain.regions.clear();
        const std::string err = sketchSolid(plain, wall, scale, solid, faces, path, outsideAxis, nullptr, nullptr, false);
        if (!err.empty() || solid.IsNull() || !BRepCheck_Analyzer(solid).IsValid()) { // its outline crosses itself
            faces.clear();
            if (thinByStrips(f, s, chains, distance, side, both, scale, solid, faces, path, outsideAxis, second).empty()) return {};
            return err.empty() ? f.id + ": the thin wall crosses itself, and couldn't be merged." : err;
        }
        for (FaceRec& r : faces)
            for (const auto& [id, name] : rename) {
                const std::string from = f.id + "/side/e" + std::to_string(id), to = f.id + "/" + name;
                auto swap = [&](std::string& text) {
                    if (text.compare(0, from.size(), from) == 0 && (text.size() == from.size() || text[from.size()] == '/')) { text = to + text.substr(from.size()); return true; }
                    return false;
                };
                if (swap(r.root)) { swap(r.id); break; }
            }
        return {};
    }
    gp_Dir X, Y, N;
    gp_XYZ base;
    planeAxes(s, X, Y, N, base);
    gp_Pnt O((base + N.XYZ() * s.offset + extrudeAlong(f, N) * f.startOffset) * scale);
    auto to3d = [&](double u, double v) { return gp_Pnt(O.XYZ() + (X.XYZ() * u + Y.XYZ() * v) * scale); };
    auto pt = [&](int id) { const SkPoint* p = findPoint(s, id); return p ? std::pair<double, double>(p->x, p->y) : std::pair<double, double>(0, 0); };

    // Points joined by a coincident constraint, or sitting on each other, count as one node.
    std::map<int, int> parent;
    for (const SkPoint& p : s.points) parent[p.id] = p.id;
    std::function<int(int)> find = [&](int a) { return parent[a] == a ? a : parent[a] = find(parent[a]); };
    for (const SkConstraint& c : s.constraints)
        if (c.type == ConType::Coincident && parent.count(c.a) && parent.count(c.b)) parent[find(c.a)] = find(c.b);
    for (size_t i = 0; i < s.points.size(); ++i)
        for (size_t j = i + 1; j < s.points.size(); ++j)
            if (std::hypot(s.points[i].x - s.points[j].x, s.points[i].y - s.points[j].y) < 1e-7) parent[find(s.points[i].id)] = find(s.points[j].id);

    struct Loop { std::vector<std::pair<int, bool>> steps; double area = 0; double sampleU = 0, sampleV = 0; std::vector<std::pair<double, double>> outline; };
    std::vector<Loop> loops;
    std::map<int, std::vector<int>> atNode; // node -> line and arc entities touching it
    auto ends = [&](const SkEntity& e, int& a, int& b) { a = e.type == SkType::Arc ? e.p1 : e.p0; b = e.type == SkType::Arc ? e.p2 : e.p1; };
    auto closedAlone = [](const SkEntity& e) { return e.type == SkType::Circle || e.type == SkType::Ellipse; };
    // A revolve's axis can be a side of its own closed profile, so it stays in the profile when it joins other curves
    // at both ends. Only a line standing apart from the profile is left out.
    const SkEntity* axisLine = f.kind == Kind::Revolve && !outsideAxis ? findEntity(s, f.axis) : nullptr;
    if (axisLine && axisLine->type != SkType::Line) axisLine = nullptr;
    auto curvesAt = [&](int node, bool countAxis) {
        int count = 0;
        for (const SkEntity& e : s.entities) {
            if (e.construction || e.type == SkType::Circle || e.type == SkType::Ellipse || (!countAxis && axisLine && e.id == axisLine->id)) continue;
            int a, b;
            ends(e, a, b);
            if (find(a) == node) ++count;
            if (find(b) == node) ++count;
        }
        return count;
    };
    const bool axisInProfile = axisLine && !axisLine->construction && curvesAt(find(axisLine->p0), false) == 1 && curvesAt(find(axisLine->p1), false) == 1;
    auto usable = [&](const SkEntity& e) { return !e.construction && !(axisLine && e.id == axisLine->id && !axisInProfile); };
    // An open profile whose two loose ends sit on the axis is closed by the axis itself, as a half circle on its diameter is.
    if (axisLine && !axisInProfile) {
        std::set<int> loose;
        std::vector<int> looseIds;
        for (const SkEntity& e : s.entities) {
            if (!usable(e) || closedAlone(e)) continue;
            int a, b;
            ends(e, a, b);
            for (int p : {a, b}) if (curvesAt(find(p), false) == 1 && loose.insert(find(p)).second) looseIds.push_back(p);
        }
        const auto a0 = pt(axisLine->p0), a1 = pt(axisLine->p1);
        const double dx = a1.first - a0.first, dy = a1.second - a0.second, len = std::hypot(dx, dy);
        auto onAxis = [&](int p) { auto q = pt(p); return len > 1e-9 && std::abs((q.first - a0.first) * dy - (q.second - a0.second) * dx) / len < 1e-6; };
        if (looseIds.size() == 2 && onAxis(looseIds[0]) && onAxis(looseIds[1])) {
            Sketch closed = s;
            skAddLine(closed, looseIds[0], looseIds[1]);
            return sketchSolid(f, closed, scale, solid, faces, nullptr, nullptr, issues, listOnly, allowRegions);
        }
    }
    auto sampleEntity = [&](const SkEntity& e, bool forward, std::vector<std::pair<double, double>>& out) {
        if (e.type == SkType::Line) { out.push_back(forward ? pt(e.p0) : pt(e.p1)); return; }
        if (skIsFreeCurve(e.type)) {
            std::vector<std::pair<double, double>> line;
            skCurvePolyline(s, e, line);
            if (!forward) std::reverse(line.begin(), line.end());
            if (!line.empty()) line.pop_back(); // the next curve starts there
            out.insert(out.end(), line.begin(), line.end());
            return;
        }
        auto c = pt(e.p0), a = pt(e.p1), b = pt(e.p2);
        double t0 = std::atan2(a.second - c.second, a.first - c.first), t1 = std::atan2(b.second - c.second, b.first - c.first);
        if (t1 <= t0) t1 += 2 * kPi;
        const int n = 24;
        for (int k = 0; k < n; ++k) {
            double t = forward ? t0 + (t1 - t0) * k / n : t1 - (t1 - t0) * k / n;
            out.push_back({c.first + e.r * std::cos(t), c.second + e.r * std::sin(t)});
        }
    };
    for (const SkEntity& e : s.entities) {
        if (!usable(e)) continue;
        if (e.type == SkType::Circle) {
            Loop l;
            l.steps.push_back({e.id, true});
            auto c = pt(e.p0);
            for (int k = 0; k < 48; ++k) l.outline.push_back({c.first + e.r * std::cos(k * kPi / 24), c.second + e.r * std::sin(k * kPi / 24)});
            loops.push_back(l);
            continue;
        }
        if (e.type == SkType::Ellipse) {
            Loop l;
            l.steps.push_back({e.id, true});
            auto c = pt(e.p0), end = pt(e.p1);
            const double ax = end.first - c.first, ay = end.second - c.second, len = std::max(std::hypot(ax, ay), 1e-12), sx = -ay / len * e.r, sy = ax / len * e.r;
            for (int k = 0; k < 48; ++k) l.outline.push_back({c.first + ax * std::cos(k * kPi / 24) + sx * std::sin(k * kPi / 24), c.second + ay * std::cos(k * kPi / 24) + sy * std::sin(k * kPi / 24)});
            loops.push_back(l);
            continue;
        }
        int a, b;
        ends(e, a, b);
        atNode[find(a)].push_back(e.id);
        atNode[find(b)].push_back(e.id);
    }
    // Each edge remembers its sketch curve, so faces swept from it are named after a permanent id.
    std::vector<std::pair<TopoDS_Edge, int>> edgeOwner;
    gp_Pln plane(gp_Ax3(O, N, X));
    TopoDS_Shape input;
    int faceCount = 0;
    // The areas the curves split the plane into: the ones the feature picked, or with crossing profiles, those
    // inside an odd number of them. Two closed curves meet only at their own ends, so loops are well defined.
    bool allTwo = true;
    for (const auto& [node, list] : atNode) if (list.size() != 2) allTwo = false;
    auto viaRegions = [&](bool automatic) -> std::string {
        RegionSplit split;
        std::string err = splitRegions(s, f.id, usable, O, X, Y, N, scale, allTwo, split);
        if (listOnly) { *listOnly = split; return err; }
        if (!err.empty()) return err;
        std::vector<int> chosen;
        if (automatic) { for (size_t i = 0; i < split.areas.size(); ++i) if (split.areas[i].automatic) chosen.push_back((int)i); }
        else {
            std::vector<std::string> keys;
            for (const RegionArea& a : split.areas) keys.push_back(a.key);
            err = pickRegions(f, keys, issues, chosen);
            if (!err.empty()) return err;
        }
        if (chosen.empty()) return f.id + ": no closed profile found.";
        return regionProfile(split, chosen, plane, f.id, input, faceCount, edgeOwner);
    };
    bool profileReady = false;
    if (listOnly || (allowRegions && !f.regions.empty())) {
        const std::string err = viaRegions(false);
        if (listOnly || !err.empty()) return err;
        profileReady = true;
    }
    if (!profileReady) for (const auto& [node, list] : atNode)
        if (list.size() != 2) {
            const SkPoint* p = findPoint(s, node);
            char where[80] = "";
            if (p) std::snprintf(where, sizeof(where), " near (%.3f, %.3f)", p->x, p->y);
            return f.id + ": the profile isn't closed" + where + (list.size() < 2 ? ": a curve ends there." : ": more than two curves meet there.");
        }
    if (!profileReady) {
        std::set<int> visited;
        for (const SkEntity& e : s.entities) {
            if (!usable(e) || closedAlone(e) || visited.count(e.id)) continue;
            Loop l;
            int a, b;
            ends(e, a, b);
            int startNode = find(a), node = find(a), cur = e.id;
            for (;;) {
                visited.insert(cur);
                const SkEntity* ce = findEntity(s, cur);
                int p, q;
                ends(*ce, p, q);
                bool forward = find(p) == node;
                l.steps.push_back({cur, forward});
                sampleEntity(*ce, forward, l.outline);
                node = forward ? find(q) : find(p);
                if (node == startNode) break;
                const auto& list = atNode[node];
                cur = list[0] == cur ? list[1] : list[0];
                if (visited.count(cur)) return f.id + ": the profile's curves don't form a clean loop.";
            }
            loops.push_back(l);
        }
        if (loops.empty()) return f.id + ": sketch " + s.id + " has no closed profile yet.";
        // Profiles crossing each other: nesting can't say which side is a hole, so the areas they make decide,
        // each inside an odd number of them being kept.
        std::vector<std::vector<std::pair<double, double>>> outlines;
        for (const Loop& l : loops) outlines.push_back(l.outline);
        if (allowRegions && loops.size() > 1 && outlinesCross(outlines)) {
            const std::string err = viaRegions(true);
            if (!err.empty()) return err;
            profileReady = true;
        }
    }
    if (!profileReady) {
        for (Loop& l : loops) {
            double area = 0;
            for (size_t i = 0; i < l.outline.size(); ++i) {
                const auto& p = l.outline[i]; const auto& q = l.outline[(i + 1) % l.outline.size()];
                area += p.first * q.second - q.first * p.second;
            }
            l.area = area * 0.5;
        }
        auto inside = [](const Loop& l, double u, double v) {
            bool in = false;
            for (size_t i = 0; i < l.outline.size(); ++i) {
                const auto& a = l.outline[i]; const auto& b = l.outline[(i + 1) % l.outline.size()];
                if ((a.second > v) != (b.second > v) && u < a.first + (v - a.second) / (b.second - a.second) * (b.first - a.first)) in = !in;
            }
            return in;
        };
        auto makeWire = [&](const Loop& l, bool counterClockwise, TopoDS_Wire& w) -> std::string {
            BRepBuilderAPI_MakeWire mk;
            std::vector<std::pair<int, bool>> steps = l.steps;
            if ((l.area > 0) != counterClockwise) {
                std::reverse(steps.begin(), steps.end());
                for (auto& st : steps) st.second = !st.second;
            }
            for (const auto& [id, forward] : steps) {
                const SkEntity* e = findEntity(s, id);
                TopoDS_Edge edge;
                if (e->type == SkType::Line) {
                    auto a = pt(e->p0), b = pt(e->p1);
                    gp_Pnt pa = to3d(a.first, a.second), pb = to3d(b.first, b.second);
                    if (pa.Distance(pb) < 1e-7) return f.id + ": a line in the profile has no length.";
                    edge = forward ? BRepBuilderAPI_MakeEdge(pa, pb).Edge() : BRepBuilderAPI_MakeEdge(pb, pa).Edge();
                } else if (e->type == SkType::Ellipse || skIsFreeCurve(e->type)) {
                    const gp_Dir Yd = N.Crossed(X);
                    for (double z : e->eqZs) if (std::abs(z) > 1e-9) return f.id + ": a helix isn't flat, so it can't be part of a profile. Use it as a sweep's path.";
                    if (!smoothEdge(s, *e, to3d, N, X, Yd, edge)) return f.id + ": a curve in the profile has no size.";
                    if (e->type == SkType::Ellipse ? !counterClockwise : !forward) edge.Reverse();
                } else {
                    auto c = pt(e->p0);
                    if (e->r <= 1e-7) return f.id + ": a circle in the profile has no radius.";
                    gp_Circ circ(gp_Ax2(to3d(c.first, c.second), N, X), e->r * scale);
                    if (e->type == SkType::Circle) {
                        edge = BRepBuilderAPI_MakeEdge(circ).Edge();
                        if (!counterClockwise) edge.Reverse();
                    } else {
                        auto a = pt(e->p1), b = pt(e->p2);
                        Handle(Geom_TrimmedCurve) arc = GC_MakeArcOfCircle(circ, to3d(a.first, a.second), to3d(b.first, b.second), true).Value();
                        edge = BRepBuilderAPI_MakeEdge(arc).Edge();
                        if (!forward) edge.Reverse();
                    }
                }
                mk.Add(edge);
                if (!mk.IsDone()) return f.id + ": the profile's curves don't connect.";
                edgeOwner.push_back({mk.Edge(), id}); // the wire shares vertices through its own copy of the edge
            }
            w = mk.Wire();
            return {};
        };

        // Loops inside an odd number of others are holes in the loop right around them.
        std::vector<int> depth(loops.size(), 0), parentLoop(loops.size(), -1);
        for (size_t i = 0; i < loops.size(); ++i) {
            double smallest = 1e300;
            for (size_t j = 0; j < loops.size(); ++j) {
                if (i == j || !inside(loops[j], loops[i].outline[0].first, loops[i].outline[0].second)) continue;
                ++depth[i];
                if (std::abs(loops[j].area) < smallest) { smallest = std::abs(loops[j].area); parentLoop[i] = (int)j; }
            }
        }
        BRep_Builder bb;
        TopoDS_Compound profile;
        bb.MakeCompound(profile);
        for (size_t i = 0; i < loops.size(); ++i) {
            if (depth[i] % 2) continue;
            TopoDS_Wire outer;
            std::string err = makeWire(loops[i], true, outer);
            if (!err.empty()) return err;
            BRepBuilderAPI_MakeFace mk(plane, outer, true);
            if (!mk.IsDone()) return f.id + ": the profile can't form a face.";
            for (size_t j = 0; j < loops.size(); ++j) {
                if (parentLoop[j] != (int)i || depth[j] % 2 == 0) continue;
                TopoDS_Wire hole;
                err = makeWire(loops[j], false, hole);
                if (!err.empty()) return err;
                mk.Add(hole);
            }
            if (!mk.IsDone()) return f.id + ": the profile can't form a face.";
            bb.Add(profile, mk.Face());
            ++faceCount;
        }
        if (!faceCount) return f.id + ": no closed profile found.";
        input = profile;
        if (faceCount == 1) { TopExp_Explorer one(profile, TopAbs_FACE); input = one.Current(); }
    }

    auto nameFrom = [&](auto& maker, const char* firstName, const char* lastName, bool hasEnds) {
        std::vector<TopoDS_Face> out;
        for (TopExp_Explorer e(maker.Shape(), TopAbs_FACE); e.More(); e.Next()) out.push_back(TopoDS::Face(e.Current()));
        std::vector<int> named(out.size(), 0);
        std::map<std::string, int> uses; // a curve cut in pieces where profiles cross sweeps several faces: /s2, /s3...
        auto assign = [&](const TopoDS_Shape& shape, const std::string& root) {
            for (TopExp_Explorer e(shape, TopAbs_FACE); e.More(); e.Next())
                for (size_t i = 0; i < out.size(); ++i)
                    if (!named[i] && out[i].IsSame(e.Current())) {
                        named[i] = 1;
                        std::string base = f.id + "/" + root;
                        const int k = ++uses[base];
                        std::string id = faceCount > 1 || k > 1 ? base + "/s" + std::to_string(k) : base;
                        faces.push_back({out[i], id, faceCount > 1 ? id : base, f.id});
                    }
        };
        if (hasEnds) { assign(maker.FirstShape(), firstName); assign(maker.LastShape(), lastName); }
        for (const auto& [edge, owner] : edgeOwner) {
            const TopTools_ListOfShape& gen = maker.Generated(edge);
            for (TopTools_ListOfShape::Iterator it(gen); it.More(); it.Next()) assign(it.Value(), "side/e" + std::to_string(owner));
        }
        // A revolve can leave out flat faces swept from a line straight across its axis. Each still
        // lies in the plane of the curve that made it, so it gets that curve's permanent name.
        for (size_t i = 0; i < out.size(); ++i) {
            if (named[i]) continue;
            BRepAdaptor_Surface a(out[i], true);
            if (a.GetType() != GeomAbs_Plane) continue;
            gp_Pln facePlane = a.Plane();
            for (const auto& [edge, owner] : edgeOwner) {
                BRepAdaptor_Curve curve(edge);
                gp_Pnt p0 = curve.Value(curve.FirstParameter()), p1 = curve.Value(curve.LastParameter()), pm = curve.Value(0.5 * (curve.FirstParameter() + curve.LastParameter()));
                if (facePlane.Distance(p0) > 1e-7 || facePlane.Distance(p1) > 1e-7 || facePlane.Distance(pm) > 1e-7) continue;
                std::string base = f.id + "/side/e" + std::to_string(owner);
                bool taken = false;
                for (const FaceRec& r : faces) if (r.root == base) taken = true;
                if (taken) continue;
                named[i] = 1;
                faces.push_back({out[i], base, base, f.id});
                break;
            }
        }
        int extra = 1;
        for (size_t i = 0; i < out.size(); ++i)
            if (!named[i]) { std::string id = f.id + "/face" + std::to_string(extra++); faces.push_back({out[i], id, id, f.id}); }
    };

    if (f.kind == Kind::Extrude) {
        if (std::abs(f.c) < 1e-7) return f.id + ": the depth can't be zero.";
        BRepPrimAPI_MakePrism mk(input, gp_Vec(extrudeAlong(f, N)) * (f.c * scale));
        if (!mk.IsDone()) return f.id + ": the extrude failed.";
        solid = mk.Shape();
        nameFrom(mk, "start", "end", true);
    } else if (f.kind == Kind::Sweep) {
        const TopoDS_Wire* givenSpine = g_givenSpine;
        if (!path && !givenSpine) return f.id + ": choose a sketch or a projected curve for its path.";
        TopoDS_Wire spine;
        if (givenSpine) spine = *givenSpine; // a projected curve's wire, set by buildSketchSolid
        else if (std::string err = pathWire(f, *path, scale, spine); !err.empty()) return err;
        if (g_givenGuides && !g_givenGuides->empty()) {
            SweepMaker mk;
            if (std::string err = guidedSweep(input, true, N, spine, *g_givenGuides, mk); !err.empty()) return f.id + ": " + err;
            solid = mk.Shape();
            nameFrom(mk, "start", "end", !BRep_Tool::IsClosed(spine));
            return {};
        }
        if (spineHasCorner(spine)) {
            CornerSweep mk;
            if (!cornerSweep(input, spine, mk)) return f.id + ": the sweep failed at a sharp corner of its path. Does the profile cross itself there?";
            solid = mk.Shape();
            nameFrom(mk, "start", "end", !BRep_Tool::IsClosed(spine));
            return {};
        }
        BRepOffsetAPI_MakePipe mk(spine, input);
        mk.Build();
        if (!mk.IsDone()) return f.id + ": the sweep failed. Does the profile cross itself on a tight bend?";
        solid = mk.Shape();
        nameFrom(mk, "start", "end", !BRep_Tool::IsClosed(spine));
    } else {
        gp_Ax1 turn;
        if (outsideAxis) turn = gp_Ax1(gp_Pnt(outsideAxis[0], outsideAxis[1], outsideAxis[2]), gp_Dir(outsideAxis[3], outsideAxis[4], outsideAxis[5]));
        else {
            const SkEntity* axis = findEntity(s, f.axis);
            if (!axis || axis->type != SkType::Line) return f.id + ": choose an axis to revolve around: a sketch line, an axis, or a straight edge.";
            auto a = pt(axis->p0), b = pt(axis->p1);
            gp_Pnt pa = to3d(a.first, a.second), pb = to3d(b.first, b.second);
            if (pa.Distance(pb) < 1e-7) return f.id + ": the axis line has no length.";
            turn = gp_Ax1(pa, gp_Dir(gp_Vec(pa, pb)));
        }
        if (f.a <= 0 || f.a > 360) return f.id + ": the angle must be between 0 and 360 degrees.";
        BRepPrimAPI_MakeRevol mk(input, turn, f.a * kPi / 180);
        if (!mk.IsDone()) return f.id + ": the revolve failed. Does the profile cross its axis?";
        solid = mk.Shape();
        nameFrom(mk, "start", "end", f.a < 360 - 1e-9);
    }
    return {};
}
} // namespace

gp_Dir sketchNormal(const Sketch& s) {
    gp_Dir X, Y, N;
    gp_XYZ base;
    planeAxes(s, X, Y, N, base);
    return N;
}

// Ends are joined as sketchSolid joins them: by a Coincident relation, or sitting on each other.
std::vector<int> outlinePoints(const Sketch& s) {
    std::vector<int> out;
    for (const SkEntity& e : s.entities) {
        if (e.construction || e.type == SkType::Circle || e.type == SkType::Ellipse) continue;
        for (int id : {e.type == SkType::Arc ? e.p1 : e.p0, e.type == SkType::Arc ? e.p2 : e.p1}) {
            const SkPoint* p = findPoint(s, id);
            bool had = !p;
            for (int o : out) if (const SkPoint* q = findPoint(s, o); p && std::hypot(p->x - q->x, p->y - q->y) < 1e-7) had = true;
            if (!had) out.push_back(id);
        }
    }
    return out;
}
bool skHasOpenEnd(const Sketch& s) {
    std::map<int, int> parent;
    for (const SkPoint& p : s.points) parent[p.id] = p.id;
    std::function<int(int)> find = [&](int a) { return parent[a] == a ? a : parent[a] = find(parent[a]); };
    for (const SkConstraint& c : s.constraints)
        if (c.type == ConType::Coincident && parent.count(c.a) && parent.count(c.b)) parent[find(c.a)] = find(c.b);
    for (size_t i = 0; i < s.points.size(); ++i)
        for (size_t j = i + 1; j < s.points.size(); ++j)
            if (std::hypot(s.points[i].x - s.points[j].x, s.points[i].y - s.points[j].y, s.points[i].z - s.points[j].z) < 1e-7) parent[find(s.points[i].id)] = find(s.points[j].id);
    std::map<int, int> endsAt;
    for (const SkEntity& e : s.entities) {
        if (e.construction || e.type == SkType::Circle || e.type == SkType::Ellipse || !parent.count(e.p0)) continue;
        const int a = e.type == SkType::Arc ? e.p1 : e.p0, b = e.type == SkType::Arc ? e.p2 : e.p1;
        if (!parent.count(a) || !parent.count(b)) continue;
        ++endsAt[find(a)];
        ++endsAt[find(b)];
    }
    for (const auto& [node, n] : endsAt) if (n == 1) return true;
    return false;
}

std::string sketchCurveEdges(const Sketch& s, double scale, int skip, std::vector<std::pair<int, TopoDS_Shape>>& out) {
    gp_Dir X, Y, N;
    gp_XYZ base;
    planeAxes(s, X, Y, N, base);
    const gp_XYZ origin = base + N.XYZ() * s.offset;
    auto to3d = [&](double u, double v) { return gp_Pnt((origin + X.XYZ() * u + Y.XYZ() * v) * scale); };
    for (const SkEntity& e : s.entities) {
        if (e.construction || e.id == skip) continue;
        TopoDS_Edge edge;
        bool made = false;
        if (e.type == SkType::Ellipse || skIsFreeCurve(e.type)) made = smoothEdge(s, e, to3d, N, X, Y, edge); // a helix keeps its rise
        else if (s.space) made = spaceEdge(s, e, scale, edge);
        else if (e.type == SkType::Line) {
            const SkPoint* a = findPoint(s, e.p0); const SkPoint* b = findPoint(s, e.p1);
            if (a && b && to3d(a->x, a->y).Distance(to3d(b->x, b->y)) > 1e-7) { edge = BRepBuilderAPI_MakeEdge(to3d(a->x, a->y), to3d(b->x, b->y)).Edge(); made = true; }
        } else made = curveEdge(s, e, to3d, N, X, Y, scale, edge);
        if (!made) return "a curve in " + s.id + " has no size.";
        out.push_back({e.id, edge});
    }
    if (out.empty()) return "sketch " + s.id + " has no curves to use.";
    return {};
}

namespace {
// A sketch on its own frame at (x, y, z), its X along world X and its Y along `y` (before tilt), tipped about world X.
Sketch& shapeSketch(Part& p, const std::string& id, double x, double y, double z, double tiltDeg, bool alongAxis) {
    const double t = tiltDeg * kPi / 180, c = std::cos(t), s = std::sin(t);
    Sketch sk;
    sk.id = id + "_sketch";
    sk.plane = 3;
    sk.origin[0] = x; sk.origin[1] = y; sk.origin[2] = z;
    sk.xdir[0] = 1; sk.xdir[1] = 0; sk.xdir[2] = 0;
    // Extrudes look along the shape's axis, which is the sketch's normal; revolves draw their profile with the axis up.
    if (alongAxis) { sk.ydir[0] = 0; sk.ydir[1] = c; sk.ydir[2] = s; }
    else { sk.ydir[0] = 0; sk.ydir[1] = -s; sk.ydir[2] = c; }
    sk.hidden = true;
    p.sketches.push_back(sk);
    return p.sketches.back();
}
Feature& shapeFeature(Part& p, const std::string& id, Kind kind, Op op) {
    Feature f;
    f.id = id;
    f.kind = kind;
    f.op = op;
    f.sketch = id + "_sketch";
    p.features.push_back(f);
    return p.features.back();
}
// A revolve's axis: a construction line up the sketch's Y through its origin.
int shapeAxis(Sketch& s, double low, double high) {
    const int axis = skAddLine(s, skAddPoint(s, 0, low), skAddPoint(s, 0, high));
    for (SkEntity& e : s.entities) if (e.id == axis) e.construction = true;
    return axis;
}
} // namespace

Feature& addBlock(Part& p, const std::string& id, Op op, double x, double y, double z, double sx, double sy, double sz) {
    Sketch& s = shapeSketch(p, id, x, y, z, 0, true);
    skAddRectangle(s, -sx / 2, -sy / 2, sx / 2, sy / 2);
    Feature& f = shapeFeature(p, id, Kind::Extrude, op);
    f.c = sz;
    return f;
}

Feature& addCylinderShape(Part& p, const std::string& id, Op op, double x, double y, double z, double r, double h, double tiltDeg) {
    Sketch& s = shapeSketch(p, id, x, y, z, tiltDeg, true);
    skAddCircle(s, skAddPoint(s, 0, 0), r);
    Feature& f = shapeFeature(p, id, Kind::Extrude, op);
    f.c = h;
    return f;
}

Feature& addConeShape(Part& p, const std::string& id, Op op, double x, double y, double z, double r1, double r2, double h, double tiltDeg) {
    Sketch& s = shapeSketch(p, id, x, y, z, tiltDeg, false);
    const int o = skAddPoint(s, 0, 0), a = skAddPoint(s, r1, 0), top = skAddPoint(s, 0, h);
    skAddLine(s, o, a); // the base
    if (r2 > 1e-9) {
        const int b = skAddPoint(s, r2, h);
        skAddLine(s, a, b); // the wall
        skAddLine(s, b, top); // the top
    } else skAddLine(s, a, top); // the wall, to a point
    skAddLine(s, top, o); // along the axis, where the revolve closes it
    Feature& f = shapeFeature(p, id, Kind::Revolve, op);
    f.axis = shapeAxis(s, -h * 0.25, h * 1.25);
    f.a = 360;
    return f;
}

Feature& addSphereShape(Part& p, const std::string& id, Op op, double x, double y, double z, double r) {
    Sketch& s = shapeSketch(p, id, x, y, z, 0, false);
    const int c = skAddPoint(s, 0, 0), low = skAddPoint(s, 0, -r), high = skAddPoint(s, 0, r);
    skAddArc(s, c, low, high); // round the right side, from the bottom to the top
    skAddLine(s, high, low);
    Feature& f = shapeFeature(p, id, Kind::Revolve, op);
    f.axis = shapeAxis(s, -r * 1.25, r * 1.25);
    f.a = 360;
    return f;
}

Feature& addTorusShape(Part& p, const std::string& id, Op op, double x, double y, double z, double ringR, double tubeR, double tiltDeg) {
    Sketch& s = shapeSketch(p, id, x, y, z, tiltDeg, false);
    skAddCircle(s, skAddPoint(s, ringR, 0), tubeR);
    Feature& f = shapeFeature(p, id, Kind::Revolve, op);
    f.axis = shapeAxis(s, -tubeR * 2, tubeR * 2);
    f.a = 360;
    return f;
}

std::string shapeFace(const Part& p, const std::string& id, const std::string& role) {
    const Sketch* s = findSketch(p, id + "_sketch");
    const Feature* f = nullptr;
    for (const Feature& k : p.features) if (k.id == id) f = &k;
    if (!s || !f) return {};
    auto side = [&](int entity) { return id + "/side/e" + std::to_string(entity); };
    const bool extrude = f->kind == Kind::Extrude;
    if (extrude && role == "bottom") return id + "/start";
    if (extrude && role == "top") return id + "/end";
    for (const SkEntity& e : s->entities) {
        if (e.construction) continue;
        if (e.type != SkType::Line) { if (role == "wall") return side(e.id); continue; }
        const SkPoint* a = findPoint(*s, e.p0); const SkPoint* b = findPoint(*s, e.p1);
        if (!a || !b) continue;
        if (extrude) { // a block's sides, by which way each faces
            const bool flat = std::abs(a->y - b->y) < 1e-9, upright = std::abs(a->x - b->x) < 1e-9;
            if ((role == "front" && flat && a->y < 0) || (role == "back" && flat && a->y > 0) ||
                (role == "left" && upright && a->x < 0) || (role == "right" && upright && a->x > 0)) return side(e.id);
            continue;
        }
        if (std::abs(a->x) < 1e-9 && std::abs(b->x) < 1e-9) continue; // on the axis: no face
        const bool level = std::abs(a->y - b->y) < 1e-9;
        if (role == "bottom" && level && std::abs(a->y) < 1e-9) return side(e.id);
        if (role == "top" && level && std::abs(a->y) > 1e-9) return side(e.id);
        if (role == "wall" && !level) return side(e.id);
    }
    return {};
}

} // namespace anvil
