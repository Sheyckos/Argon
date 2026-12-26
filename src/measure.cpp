// Measurements: features that read a size off the part as it is at their step, for formulas to use (see Docs/Design.md,
// "Measurements"). rebuild (model.cpp) decides when each is taken; params.cpp hands the values to formulas.
#include "model.h"
#include <BRepAdaptor_Curve.hxx>
#include <BRepAdaptor_Surface.hxx>
#include <BRepBndLib.hxx>
#include <BRepBuilderAPI_MakeEdge.hxx>
#include <BRepBuilderAPI_MakeFace.hxx>
#include <BRepBuilderAPI_MakeVertex.hxx>
#include <BRepExtrema_DistShapeShape.hxx>
#include <BRepGProp.hxx>
#include <BRep_Builder.hxx>
#include <BRep_Tool.hxx>
#include <Bnd_Box.hxx>
#include <ElCLib.hxx>
#include <ElSLib.hxx>
#include <GCPnts_AbscissaPoint.hxx>
#include <GProp_GProps.hxx>
#include <TopExp.hxx>
#include <TopExp_Explorer.hxx>
#include <TopTools_IndexedMapOfShape.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Compound.hxx>
#include <gp_Lin.hxx>
#include <gp_Pln.hxx>
#include <cmath>
#include <cstdio>
#include <cstdlib>

namespace anvil {
namespace {
const double kDegrees = 180 / 3.14159265358979323846;

// One thing picked, in meters: a bounded shape, or an endless line or plane.
struct Pick {
    enum { Bounded, Line, Plane } kind = Bounded;
    PlaneRef::Type type = PlaneRef::Point;
    TopoDS_Shape shape;
    std::vector<TopoDS_Face> faces; // a face's pieces, when a cut split it
    gp_Lin line;
    gp_Pln plane;
};

struct Model {
    const Part& part;
    const TopoDS_Shape& shape;
    const std::vector<FaceRec>& faces;
    const std::vector<RefPlane>& planes;
    const std::vector<RefAxis>& axes;
    double scale;
};

bool pickOf(const Model& m, PlaneRef& ref, Pick& out, std::string& why) {
    out.type = ref.type;
    if (ref.type == PlaneRef::Point) {
        std::vector<PlaneRef> one = {ref};
        double at[3];
        if (!computePoint(m.part, one, m.shape, m.faces, m.planes, m.axes, m.scale, at, &why)) return false;
        ref = one[0];
        out.shape = BRepBuilderAPI_MakeVertex(gp_Pnt(at[0] * m.scale, at[1] * m.scale, at[2] * m.scale)).Vertex();
        return true;
    }
    if (ref.type == PlaneRef::Edge && ref.key.rfind(kSketchCurvePrefix, 0) == 0) {
        const size_t start = std::string(kSketchCurvePrefix).size(), bar = ref.key.rfind('|');
        const Sketch* s = bar != std::string::npos && bar > start ? findSketch(m.part, ref.key.substr(start, bar - start)) : nullptr;
        const SkEntity* e = s ? findEntity(*s, std::atoi(ref.key.c_str() + bar + 1)) : nullptr;
        if (!e) { why = "the sketch curve it uses no longer exists."; return false; }
        Sketch alone = *s; // that curve only, a construction one too
        alone.entities = {*e};
        alone.entities[0].construction = false;
        std::vector<std::pair<int, TopoDS_Shape>> made;
        if (why = sketchCurveEdges(alone, m.scale, 0, made); !why.empty()) return false;
        out.shape = made[0].second;
        return true;
    }
    if (ref.type == PlaneRef::Edge) {
        const gp_Pnt near(ref.hint[0] * m.scale, ref.hint[1] * m.scale, ref.hint[2] * m.scale);
        double best = 1e300;
        gp_Pnt middle;
        for (const TopoDS_Edge& e : edgesWithKey(m.shape, m.faces, ref.key)) {
            BRepAdaptor_Curve c(e);
            const gp_Pnt mid = c.Value(0.5 * (c.FirstParameter() + c.LastParameter()));
            if (mid.Distance(near) >= best) continue;
            best = mid.Distance(near);
            middle = mid;
            out.shape = e;
        }
        if (out.shape.IsNull()) { why = "an edge it uses no longer exists, or comes after it."; return false; }
        for (int i = 0; i < 3; ++i) ref.hint[i] = middle.Coord(i + 1) / m.scale;
        return true;
    }
    if (ref.type == PlaneRef::Face) {
        for (const FaceRec& r : m.faces) if (r.root == ref.key) out.faces.push_back(r.face);
        if (out.faces.empty()) { why = "a face it uses no longer exists, or comes after it."; return false; }
        out.shape = out.faces[0];
        if (out.faces.size() > 1) {
            BRep_Builder builder;
            TopoDS_Compound all;
            builder.MakeCompound(all);
            for (const TopoDS_Face& f : out.faces) builder.Add(all, f);
            out.shape = all;
        }
        return true;
    }
    if (ref.type == PlaneRef::Axis) {
        gp_XYZ at, dir;
        if (!axisLine(ref.key, m.faces, m.axes, m.scale, at, dir)) { why = "the axis it uses no longer exists, or comes after it."; return false; }
        out.kind = Pick::Line;
        out.line = gp_Lin(gp_Pnt(at * m.scale), gp_Dir(dir));
        return true;
    }
    Feature probe;
    probe.c = 0;
    probe.planeRefs = {ref};
    RefPlane p;
    if (!computePlane(probe, m.shape, m.faces, m.planes, m.scale, p, &why, &m.axes, &m.part)) return false;
    const gp_Dir x(p.x[0], p.x[1], p.x[2]), y(p.y[0], p.y[1], p.y[2]);
    out.kind = Pick::Plane;
    out.plane = gp_Pln(gp_Pnt(p.origin[0] * m.scale, p.origin[1] * m.scale, p.origin[2] * m.scale), x.Crossed(y));
    return true;
}

// The stretch of an endless line or plane that holds the nearest point to anything in the box: straight below all of it.
TopoDS_Shape stretch(const Pick& endless, const Bnd_Box& box) {
    double lo[3], hi[3];
    box.Get(lo[0], lo[1], lo[2], hi[0], hi[1], hi[2]);
    const double room = 1e-3 + std::hypot(hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2]);
    double u0 = 1e300, u1 = -1e300, v0 = 1e300, v1 = -1e300;
    for (int k = 0; k < 8; ++k) {
        const gp_Pnt p(k & 1 ? hi[0] : lo[0], k & 2 ? hi[1] : lo[1], k & 4 ? hi[2] : lo[2]);
        double u = 0, v = 0;
        if (endless.kind == Pick::Line) u = ElCLib::Parameter(endless.line, p);
        else ElSLib::Parameters(endless.plane, p, u, v);
        u0 = std::min(u0, u); u1 = std::max(u1, u); v0 = std::min(v0, v); v1 = std::max(v1, v);
    }
    if (endless.kind == Pick::Line) return BRepBuilderAPI_MakeEdge(endless.line, u0 - room, u1 + room).Edge();
    return BRepBuilderAPI_MakeFace(endless.plane, u0 - room, u1 + room, v0 - room, v1 + room).Face();
}

bool distanceOf(const Pick& a, const Pick& b, double& out, std::string& why) {
    if (a.kind != Pick::Bounded && b.kind != Pick::Bounded) {
        if (a.kind == Pick::Line && b.kind == Pick::Line) { out = a.line.Distance(b.line); return true; }
        const Pick& flat = a.kind == Pick::Plane ? a : b;
        const Pick& other = a.kind == Pick::Plane ? b : a;
        const gp_Dir n = flat.plane.Axis().Direction();
        const bool apart = other.kind == Pick::Plane ? n.IsParallel(other.plane.Axis().Direction(), 1e-9) : n.IsNormal(other.line.Direction(), 1e-9);
        if (!apart) { why = "what it measures between isn't parallel, so it meets."; return false; }
        out = flat.plane.Distance(other.kind == Pick::Plane ? other.plane.Location() : other.line.Location());
        return true;
    }
    TopoDS_Shape one = a.shape, two = b.shape;
    if (a.kind != Pick::Bounded || b.kind != Pick::Bounded) {
        Bnd_Box box;
        BRepBndLib::Add(a.kind == Pick::Bounded ? one : two, box);
        (a.kind == Pick::Bounded ? two : one) = stretch(a.kind == Pick::Bounded ? b : a, box);
    }
    if (one.ShapeType() == TopAbs_VERTEX && two.ShapeType() == TopAbs_VERTEX) { out = BRep_Tool::Pnt(TopoDS::Vertex(one)).Distance(BRep_Tool::Pnt(TopoDS::Vertex(two))); return true; }
    BRepExtrema_DistShapeShape near(one, two);
    if (!near.IsDone() || near.NbSolution() < 1) { why = "the distance couldn't be worked out."; return false; }
    out = near.Value();
    return true;
}

// Which way a pick faces or runs. False when it's neither flat nor straight, nor round with an axis.
struct Way { bool flat = false, face = false; gp_Dir dir; bool ends = false; gp_Pnt from, to; };
bool wayOf(const Model& m, const Pick& p, const PlaneRef& ref, Way& out) {
    if (p.kind == Pick::Line) { out.dir = p.line.Direction(); return true; }
    if (p.kind == Pick::Plane) { out.flat = true; out.dir = p.plane.Axis().Direction(); return true; }
    if (p.type == PlaneRef::Edge) {
        BRepAdaptor_Curve c(TopoDS::Edge(p.shape));
        if (c.GetType() != GeomAbs_Line) return false;
        out.ends = true;
        out.from = c.Value(c.FirstParameter()); out.to = c.Value(c.LastParameter());
        out.dir = c.Line().Direction();
        return true;
    }
    if (p.type != PlaneRef::Face) return false;
    BRepAdaptor_Surface s(p.faces[0]);
    if (s.GetType() == GeomAbs_Plane) {
        out.flat = out.face = true;
        out.dir = s.Plane().Axis().Direction();
        if (!s.Plane().Direct()) out.dir.Reverse();
        if (p.faces[0].Orientation() == TopAbs_REVERSED) out.dir.Reverse(); // out of the solid
        return true;
    }
    gp_XYZ at, dir;
    if (!axisLine(kRoundAxisPrefix + ref.key, m.faces, m.axes, m.scale, at, dir)) return false;
    out.dir = gp_Dir(dir);
    return true;
}
// Two faces: the angle of the material between them, as the readout says it. Two edges meeting at a corner: the corner's.
// Anything else has no side to tell, so up to 90.
double angleBetween(const Way& a, const Way& b) {
    if (a.face && b.face) return 180 - a.dir.Angle(b.dir) * kDegrees;
    if (a.ends && b.ends) {
        const double same = 1e-7 + 1e-9 * (a.from.Distance(a.to) + b.from.Distance(b.to));
        for (bool backA : {false, true})
            for (bool backB : {false, true}) {
                const gp_Pnt& corner = backA ? a.to : a.from;
                if (corner.Distance(backB ? b.to : b.from) < same) return gp_Vec(corner, backA ? a.from : a.to).Angle(gp_Vec(corner, backB ? b.from : b.to)) * kDegrees;
            }
    }
    double angle = a.dir.Angle(b.dir) * kDegrees;
    if (angle > 90) angle = 180 - angle;
    return a.flat != b.flat ? 90 - angle : angle;
}
} // namespace

bool computeMeasure(const Part& part, Feature& f, const TopoDS_Shape& shape, const std::vector<FaceRec>& faces, const std::vector<RefPlane>& planes, const std::vector<RefAxis>& axes, double scale, double& out, std::string* why) {
    const Model m{part, shape, faces, planes, axes, scale};
    auto fail = [&](const std::string& text) { if (why) *why = text; return false; };
    std::vector<Pick> picks;
    std::string text;
    for (PlaneRef& r : f.planeRefs) {
        Pick p;
        if (!pickOf(m, r, p, text)) return fail(text);
        picks.push_back(std::move(p));
    }
    auto all = [&](PlaneRef::Type type) { for (const Pick& p : picks) if (p.type != type) return false; return true; };
    double v = 0;
    switch (f.measure) {
    case Feature::MeasureLength:
        if (picks.empty() || !all(PlaneRef::Edge)) return fail("choose the edges or sketch curves whose length it takes.");
        for (const Pick& p : picks) v += GCPnts_AbscissaPoint::Length(BRepAdaptor_Curve(TopoDS::Edge(p.shape)), 1e-9);
        v /= scale;
        break;
    case Feature::MeasureDistance:
        if (picks.size() != 2) return fail("choose the two things it measures between.");
        if (!distanceOf(picks[0], picks[1], v, text)) return fail(text);
        v /= scale;
        break;
    case Feature::MeasureAngle: {
        if (picks.size() != 2) return fail("choose the two things it measures the angle between.");
        Way a, b;
        if (!wayOf(m, picks[0], f.planeRefs[0], a) || !wayOf(m, picks[1], f.planeRefs[1], b)) return fail("an angle is between straight edges, flat faces, planes, axes and round faces.");
        v = angleBetween(a, b);
        break;
    }
    case Feature::MeasureArea:
        if (picks.empty() || !all(PlaneRef::Face)) return fail("choose the faces whose area it takes.");
        for (const Pick& p : picks)
            for (const TopoDS_Face& face : p.faces) {
                GProp_GProps props;
                BRepGProp::SurfaceProperties(face, props);
                v += std::abs(props.Mass());
            }
        v /= scale * scale;
        break;
    default: { // Volume: the bodies its faces are on, or the whole part
        if (!all(PlaneRef::Face)) return fail("choose a face of each body whose volume it takes.");
        std::vector<char> found(picks.size(), 0);
        int bodies = 0;
        if (!shape.IsNull())
            for (TopExp_Explorer e(shape, TopAbs_SOLID); e.More(); e.Next()) {
                TopTools_IndexedMapOfShape held;
                TopExp::MapShapes(e.Current(), TopAbs_FACE, held);
                bool mine = picks.empty();
                for (size_t i = 0; i < picks.size(); ++i)
                    for (const TopoDS_Face& face : picks[i].faces) if (held.Contains(face)) mine = found[i] = 1;
                if (!mine) continue;
                ++bodies;
                GProp_GProps props;
                BRepGProp::VolumeProperties(e.Current(), props);
                v += std::abs(props.Mass());
            }
        for (char ok : found) if (!ok) return fail("a surface body has no volume: choose faces of solids.");
        if (!bodies) return fail("there's no solid here to take the volume of.");
        v /= scale * scale * scale;
    }
    }
    if (!std::isfinite(v)) return fail("it couldn't be worked out.");
    // Without the kernel's rounding in the last digits, so 24 is 24, and a count worked out from it doesn't tip over a half.
    char digits[40];
    std::snprintf(digits, sizeof digits, "%.12g", std::abs(v) < 1e-12 ? 0.0 : v);
    out = std::strtod(digits, nullptr);
    return true;
}

} // namespace anvil
