// Surface bodies, as SolidWorks' surface tools: sheets swept from a sketch's curves (open or closed), and Thicken, Knit
// and Offset surface, which work on them. A surface body is a shell or a face kept in the part's compound beside the
// solids; booleans set them aside (model.cpp), so solids never fuse with them.
#include "guide.h"
#include "model.h"

#include <BRepAdaptor_Surface.hxx>
#include <BRepBndLib.hxx>
#include <BRepBuilderAPI_Copy.hxx>
#include <BRepBuilderAPI_MakeFace.hxx>
#include <BRepBuilderAPI_MakeSolid.hxx>
#include <BRepBuilderAPI_MakeVertex.hxx>
#include <BRepBuilderAPI_MakeWire.hxx>
#include <BRepBuilderAPI_Sewing.hxx>
#include <BRepBuilderAPI_Transform.hxx>
#include <BRepCheck_Analyzer.hxx>
#include <BRepExtrema_DistShapeShape.hxx>
#include <BRepGProp.hxx>
#include <BRepGProp_Face.hxx>
#include <GProp_GProps.hxx>
#include <Precision.hxx>
#include <BRepOffsetAPI_MakeOffsetShape.hxx>
#include <BRepOffsetAPI_MakePipe.hxx>
#include <BRepOffsetAPI_MakePipeShell.hxx>
#include <BRepLib_FindSurface.hxx>
#include <Geom_Plane.hxx>
#include <BRepOffsetAPI_MakeThickSolid.hxx>
#include <BRepOffsetAPI_ThruSections.hxx>
#include <BRepPrimAPI_MakePrism.hxx>
#include <BRepPrimAPI_MakeRevol.hxx>
#include <BRepTools.hxx>
#include <BRepTools_History.hxx>
#include <BRep_Builder.hxx>
#include <BRep_Tool.hxx>
#include <Bnd_Box.hxx>
#include <GeomAPI_ProjectPointOnSurf.hxx>
#include <Geom_Curve.hxx>
#include <Geom_Surface.hxx>
#include <ShapeAnalysis_FreeBounds.hxx>
#include <ShapeFix_Solid.hxx>
#include <array>
#include <BRepLib.hxx>
#include <ShapeFix_ShapeTolerance.hxx>
#include <ShapeUpgrade_UnifySameDomain.hxx>
#include <TopExp.hxx>
#include <TopExp_Explorer.hxx>
#include <TopTools_IndexedDataMapOfShapeListOfShape.hxx>
#include <TopTools_IndexedMapOfShape.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Compound.hxx>
#include <TopoDS_Shell.hxx>
#include <TopoDS_Wire.hxx>
#include <gp_Ax1.hxx>
#include <gp_Trsf.hxx>
#include <algorithm>
#include <cmath>
#include <map>
#include <set>

namespace anvil {
namespace {
const double kPi = 3.14159265358979323846;

// Curves joined end to end into wires, one per connected chain. Each of the wire's edges keeps its curve's id.
struct Chain {
    TopoDS_Wire wire;
    std::vector<std::pair<TopoDS_Edge, int>> edges;
};
std::vector<Chain> chainCurves(const std::vector<std::pair<int, TopoDS_Shape>>& curves) {
    std::vector<std::pair<int, TopoDS_Edge>> left;
    for (const auto& [id, e] : curves) left.push_back({id, TopoDS::Edge(e)});
    std::vector<Chain> out;
    while (!left.empty()) {
        // MakeWire only takes a curve touching what it has so far, so whatever's left is offered until none fits. A refused
        // curve leaves the maker "not done", so the chain is made again from the curves it took, in the order it took them.
        std::vector<std::pair<int, TopoDS_Edge>> taken;
        {
            BRepBuilderAPI_MakeWire probe;
            probe.Add(left[0].second);
            taken.push_back(left[0]);
            left.erase(left.begin());
            for (bool grew = true; grew;) {
                grew = false;
                for (size_t i = 0; i < left.size(); ++i) {
                    probe.Add(left[i].second);
                    if (!probe.IsDone()) continue;
                    taken.push_back(left[i]);
                    left.erase(left.begin() + i);
                    grew = true;
                    break;
                }
            }
        }
        BRepBuilderAPI_MakeWire mk;
        Chain c;
        for (const auto& [id, edge] : taken) {
            mk.Add(edge);
            if (mk.IsDone()) c.edges.push_back({mk.Edge(), id});
        }
        if (!mk.IsDone() && c.edges.empty()) continue;
        if (!mk.IsDone()) { // can't happen in theory: the same curves in the same order. Kept apart, one curve a chain
            for (size_t k = 1; k < taken.size(); ++k) left.push_back(taken[k]);
            BRepBuilderAPI_MakeWire one(taken[0].second);
            if (!one.IsDone()) continue;
            c.edges = {{one.Edge(), taken[0].first}};
            c.wire = one.Wire();
        } else c.wire = mk.Wire();
        // The wire's own edges, matched to the curves they came from by where their middles are.
        std::vector<std::pair<TopoDS_Edge, int>> own;
        for (TopExp_Explorer ex(c.wire, TopAbs_EDGE); ex.More(); ex.Next()) {
            const TopoDS_Edge e = TopoDS::Edge(ex.Current());
            int id = 0;
            double best = 1e300;
            for (const auto& [made, cid] : c.edges) {
                if (made.IsSame(e)) { id = cid; break; }
                double a0, a1, b0, b1;
                Handle(Geom_Curve) ca = BRep_Tool::Curve(made, a0, a1), cb = BRep_Tool::Curve(e, b0, b1);
                if (ca.IsNull() || cb.IsNull()) continue;
                const double d = ca->Value(0.5 * (a0 + a1)).Distance(cb->Value(0.5 * (b0 + b1)));
                if (d < best) { best = d; id = cid; }
            }
            own.push_back({e, id});
        }
        c.edges = own;
        out.push_back(c);
    }
    return out;
}

// Names a swept surface's faces after the curves that made them: <id>/side/e<curve>, with /s1, /s2 when a curve made
// several. Faces no curve accounts for are <id>/face<k>, by position.
template <class Gen>
void nameSides(const std::string& fid, const std::vector<std::pair<TopoDS_Edge, int>>& edges, Gen generated, const TopoDS_Shape& shape,
               std::map<std::string, TopoDS_Face>& special, std::vector<FaceRec>& faces) {
    std::vector<TopoDS_Face> all;
    for (TopExp_Explorer ex(shape, TopAbs_FACE); ex.More(); ex.Next()) all.push_back(TopoDS::Face(ex.Current()));
    std::vector<char> named(all.size(), 0);
    auto indexOf = [&](const TopoDS_Shape& s) { for (size_t i = 0; i < all.size(); ++i) if (all[i].IsSame(s)) return (int)i; return -1; };
    for (const auto& [root, face] : special) {
        const int i = indexOf(face);
        if (i < 0 || named[i]) continue;
        named[i] = 1;
        faces.push_back({all[i], root, root, fid});
    }
    std::map<int, std::vector<int>> byCurve;
    for (const auto& [edge, id] : edges) {
        const NCollection_List<TopoDS_Shape>& made = generated(edge);
        for (NCollection_List<TopoDS_Shape>::Iterator it(made); it.More(); it.Next()) {
            if (it.Value().ShapeType() != TopAbs_FACE) continue;
            const int i = indexOf(it.Value());
            if (i < 0 || named[i]) continue;
            named[i] = 1;
            byCurve[id].push_back(i);
        }
    }
    for (const auto& [id, list] : byCurve) {
        const std::string root = fid + "/side/e" + std::to_string(id);
        std::vector<TopoDS_Face> pieces;
        for (int i : list) pieces.push_back(all[i]);
        const std::vector<size_t> order = facesByPosition(pieces);
        for (size_t k = 0; k < order.size(); ++k)
            faces.push_back({pieces[order[k]], list.size() > 1 ? root + "/s" + std::to_string(k + 1) : root, root, fid});
    }
    std::vector<TopoDS_Face> rest;
    for (size_t i = 0; i < all.size(); ++i) if (!named[i]) rest.push_back(all[i]);
    const std::vector<size_t> order = facesByPosition(rest);
    for (size_t k = 0; k < order.size(); ++k) {
        const std::string root = fid + "/face" + std::to_string(k + 1);
        faces.push_back({rest[order[k]], root, root, fid});
    }
}

TopoDS_Shape together(const std::vector<TopoDS_Shape>& shapes) {
    if (shapes.size() == 1) return shapes[0];
    BRep_Builder b;
    TopoDS_Compound c;
    b.MakeCompound(c);
    for (const TopoDS_Shape& s : shapes) if (!s.IsNull()) b.Add(c, s);
    return c;
}

// A point in the middle of a face (by its parameters) and the face's outward normal there, its orientation counted.
bool faceMiddle(const TopoDS_Face& face, gp_Pnt& p, gp_Vec& n) {
    double u0, u1, v0, v1;
    BRepTools::UVBounds(face, u0, u1, v0, v1);
    BRepGProp_Face g(face);
    g.Normal(0.5 * (u0 + u1), 0.5 * (v0 + v1), p, n);
    if (n.Magnitude() < 1e-12) return false;
    n.Normalize();
    return true;
}
// The nearest of `faces` to p: its index, how far, and how far along that face's normal where it's nearest.
struct Nearest { int index = -1; double distance = 1e300, along = 0; gp_Vec normal; };
Nearest nearestFace(const gp_Pnt& p, const std::vector<FaceRec>& faces) {
    Nearest best;
    const TopoDS_Vertex v = BRepBuilderAPI_MakeVertex(p).Vertex();
    Bnd_Box here;
    here.Add(p);
    for (size_t i = 0; i < faces.size(); ++i) {
        Bnd_Box room; // the face lies within it: further off than the nearest so far, it can't be nearer
        BRepBndLib::Add(faces[i].face, room);
        if (!room.IsVoid() && room.Distance(here) >= best.distance) continue;
        BRepExtrema_DistShapeShape d(v, faces[i].face);
        if (!d.IsDone() || d.NbSolution() < 1 || d.Value() >= best.distance) continue;
        const gp_Pnt q = d.PointOnShape2(1);
        double u = 0, w = 0;
        if (d.SupportTypeShape2(1) == BRepExtrema_IsInFace) d.ParOnFaceS2(1, u, w);
        else {
            // On an edge or a corner: its parameters from the surface.
            double u0, u1, v0, v1;
            BRepTools::UVBounds(faces[i].face, u0, u1, v0, v1);
            Handle(Geom_Surface) surf = BRep_Tool::Surface(faces[i].face);
            GeomAPI_ProjectPointOnSurf proj(q, surf);
            if (proj.NbPoints() > 0) proj.LowerDistanceParameters(u, w);
            else { u = 0.5 * (u0 + u1); w = 0.5 * (v0 + v1); }
        }
        gp_Pnt at;
        gp_Vec n;
        BRepGProp_Face(faces[i].face).Normal(u, w, at, n);
        if (n.Magnitude() < 1e-12) continue;
        n.Normalize();
        best.index = (int)i;
        best.distance = d.Value();
        best.along = gp_Vec(q, p).Dot(n);
        best.normal = n;
    }
    return best;
}

// The surface bodies a list of faces belongs to (whole shells, or lone faces), each once, with all their faces.
struct Body { TopoDS_Shape shape; std::vector<FaceRec> faces; };
std::vector<Body> bodiesOf(const TopoDS_Shape& sheets, const std::vector<FaceRec>& sheetFaces) {
    std::vector<Body> out;
    if (sheets.IsNull()) return out;
    auto add = [&](const TopoDS_Shape& s) {
        Body b;
        b.shape = s;
        TopTools_IndexedMapOfShape mine;
        TopExp::MapShapes(s, TopAbs_FACE, mine);
        for (const FaceRec& r : sheetFaces) if (mine.Contains(r.face)) b.faces.push_back(r);
        out.push_back(b);
    };
    for (TopExp_Explorer ex(sheets, TopAbs_SHELL); ex.More(); ex.Next()) add(ex.Current());
    for (TopExp_Explorer ex(sheets, TopAbs_FACE, TopAbs_SHELL); ex.More(); ex.Next()) add(ex.Current());
    return out;
}
int bodyHolding(const std::vector<Body>& bodies, const std::string& root) {
    for (size_t i = 0; i < bodies.size(); ++i)
        for (const FaceRec& r : bodies[i].faces) if (r.root == root) return (int)i;
    return -1;
}
// Whatever is left of the surface bodies once `used` ones are taken out.
void dropBodies(const std::vector<Body>& bodies, const std::set<int>& used, TopoDS_Shape& sheets, std::vector<FaceRec>& sheetFaces) {
    std::vector<TopoDS_Shape> kept;
    std::vector<FaceRec> keptFaces;
    for (size_t i = 0; i < bodies.size(); ++i) {
        if (used.count((int)i)) continue;
        kept.push_back(bodies[i].shape);
        keptFaces.insert(keptFaces.end(), bodies[i].faces.begin(), bodies[i].faces.end());
    }
    sheets = kept.empty() ? TopoDS_Shape() : together(kept);
    sheetFaces = keptFaces;
}
int openEdges(const TopoDS_Shape& s) {
    TopTools_IndexedDataMapOfShapeListOfShape map;
    TopExp::MapShapesAndAncestors(s, TopAbs_EDGE, TopAbs_FACE, map);
    int n = 0;
    for (int i = 1; i <= map.Extent(); ++i) {
        const TopoDS_Edge e = TopoDS::Edge(map.FindKey(i));
        if (BRep_Tool::Degenerated(e)) continue;
        if (map(i).Extent() == 1 && !BRep_Tool::IsClosed(e, TopoDS::Face(map(i).First()))) ++n;
    }
    return n;
}
// Whether the faces of a shell carry on smoothly into each other across every edge they share: offset by d, each then
// still meets its neighbors within the kernel's own tolerance.
bool smoothlyJoined(const TopoDS_Shape& s, double d) {
    TopTools_IndexedDataMapOfShapeListOfShape map;
    TopExp::MapShapesAndAncestors(s, TopAbs_EDGE, TopAbs_FACE, map);
    for (int i = 1; i <= map.Extent(); ++i) {
        const TopoDS_Edge e = TopoDS::Edge(map.FindKey(i));
        if (BRep_Tool::Degenerated(e) || map(i).Extent() < 2) continue;
        if (map(i).Extent() > 2) return false;
        const TopoDS_Face a = TopoDS::Face(map(i).First()), b = TopoDS::Face(map(i).Last());
        if (BRepLib::ContinuityOfFaces(e, a, b, Precision::Confusion() / std::abs(d)) == GeomAbs_C0) return false;
    }
    return true;
}
// A solid filling a closed shell, faced outward. Null when it can't be made.
// names: faces of the shell, moved onto the solid's faces when the fixer had to remake them.
TopoDS_Shape fillShell(const TopoDS_Shell& shell, std::vector<FaceRec>* names = nullptr) {
    BRepBuilderAPI_MakeSolid mk(shell);
    if (!mk.IsDone()) return {};
    TopoDS_Shape solid = mk.Solid(); // the shell's own faces, so they keep their names
    if (!BRepCheck_Analyzer(solid).IsValid()) {
        ShapeFix_Solid fix(mk.Solid());
        fix.Perform();
        solid = fix.Solid();
        if (names)
            for (FaceRec& r : *names) {
                const TopoDS_Shape image = fix.Context()->Apply(r.face);
                if (!image.IsNull() && image.ShapeType() == TopAbs_FACE) r.face = TopoDS::Face(image);
            }
    }
    if (solid.IsNull() || !BRepCheck_Analyzer(solid).IsValid()) return {};
    GProp_GProps g;
    BRepGProp::VolumeProperties(solid, g);
    if (g.Mass() < 0) solid.Reverse();
    return solid;
}
// Faces carried through a step that only moves them about: each face of `result` that IsSame one in `in` keeps its record,
// taken from the result so its orientation is the result's.
std::vector<FaceRec> sameFaces(const TopoDS_Shape& result, const std::vector<FaceRec>& in, const std::string& fid) {
    std::vector<FaceRec> out;
    std::vector<TopoDS_Face> fresh;
    std::vector<char> used(in.size(), 0);
    std::vector<TopoDS_Face> unmatched;
    for (TopExp_Explorer ex(result, TopAbs_FACE); ex.More(); ex.Next()) {
        const TopoDS_Face f = TopoDS::Face(ex.Current());
        bool found = false;
        for (size_t i = 0; i < in.size() && !found; ++i) if (!used[i] && in[i].face.IsSame(f)) { out.push_back({f, in[i].id, in[i].root, in[i].feature}); used[i] = 1; found = true; }
        if (!found) unmatched.push_back(f);
    }
    // A face the shape fixer remade (it keeps no history): the named face it lies on, by its middle and its normal.
    std::vector<FaceRec> left;
    std::vector<size_t> leftAt;
    for (size_t i = 0; i < in.size(); ++i) if (!used[i]) { left.push_back(in[i]); leftAt.push_back(i); }
    for (const TopoDS_Face& f : unmatched) {
        gp_Pnt p;
        gp_Vec n;
        Nearest near;
        if (!left.empty() && faceMiddle(f, p, n)) near = nearestFace(p, left);
        if (near.index >= 0 && near.distance < 1e-7 && std::abs(n.Dot(near.normal)) > 0.999 && !used[leftAt[near.index]]) {
            const FaceRec& r = left[near.index];
            out.push_back({f, r.id, r.root, r.feature});
            used[leftAt[near.index]] = 1;
        } else fresh.push_back(f);
    }
    const std::vector<size_t> order = facesByPosition(fresh);
    for (size_t k = 0; k < order.size(); ++k) { const std::string id = fid + "/new" + std::to_string(k + 1); out.push_back({fresh[order[k]], id, id, fid}); }
    return out;
}
} // namespace

void splitBodies(const TopoDS_Shape& shape, const std::vector<FaceRec>& faces, TopoDS_Shape& solids, std::vector<FaceRec>& solidFaces,
                 TopoDS_Shape& sheets, std::vector<FaceRec>& sheetFaces) {
    solids.Nullify(); sheets.Nullify();
    solidFaces.clear(); sheetFaces.clear();
    if (shape.IsNull()) return;
    std::vector<TopoDS_Shape> solidList, sheetList;
    for (TopExp_Explorer ex(shape, TopAbs_SOLID); ex.More(); ex.Next()) solidList.push_back(ex.Current());
    for (TopExp_Explorer ex(shape, TopAbs_SHELL, TopAbs_SOLID); ex.More(); ex.Next()) sheetList.push_back(ex.Current());
    for (TopExp_Explorer ex(shape, TopAbs_FACE, TopAbs_SHELL); ex.More(); ex.Next()) sheetList.push_back(ex.Current());
    if (sheetList.empty()) { solids = shape; solidFaces = faces; return; } // the usual part: left exactly as it is
    TopTools_IndexedMapOfShape inSolids;
    for (const TopoDS_Shape& s : solidList) TopExp::MapShapes(s, TopAbs_FACE, inSolids);
    for (const FaceRec& r : faces) (inSolids.Contains(r.face) ? solidFaces : sheetFaces).push_back(r);
    if (!solidList.empty()) solids = together(solidList);
    sheets = together(sheetList);
}

void joinBodies(TopoDS_Shape& shape, std::vector<FaceRec>& faces, const TopoDS_Shape& solids, const std::vector<FaceRec>& solidFaces,
                const TopoDS_Shape& sheets, const std::vector<FaceRec>& sheetFaces) {
    const TopoDS_Shape a = solids, b = sheets; // the arguments can be shape and faces themselves
    std::vector<FaceRec> all = solidFaces;
    all.insert(all.end(), sheetFaces.begin(), sheetFaces.end());
    if (a.IsNull()) shape = b;
    else if (b.IsNull()) shape = a;
    else shape = together({a, b});
    faces = std::move(all);
}

std::string buildSurfaceFeature(const Feature& f, const std::vector<const Sketch*>& sketches, const Sketch* path, const double* outsideAxis, double scale,
                                TopoDS_Shape& out, std::vector<FaceRec>& faces, const std::vector<TopoDS_Wire>* guides, const LoftOptions* loft) {
    if (sketches.empty() || !sketches[0]) return f.id + ": choose a sketch.";
    for (const Sketch* sk : sketches) if (sk->space) return f.id + ": a 3D sketch can be a path or a guide curve, but not a profile.";
    const Sketch& s = *sketches[0];
    std::vector<TopoDS_Shape> made;
    if (f.kind == Kind::Loft) {
        if (sketches.size() < 2) return f.id + ": a loft needs at least two profiles.";
        BRepOffsetAPI_ThruSections mk(false, false);
        mk.CheckCompatibility(true);
        std::vector<std::pair<TopoDS_Edge, int>> first;
        std::vector<TopoDS_Wire> outlines;
        std::vector<gp_Dir> normals;
        int closed = -1, number = 0;
        for (const Sketch* sk : sketches) {
            ++number;
            std::vector<std::pair<int, TopoDS_Shape>> curves;
            std::string err = sketchCurveEdges(*sk, scale, 0, curves);
            if (!err.empty()) return f.id + ": " + err;
            std::vector<Chain> chains = chainCurves(curves);
            if (chains.size() != 1) return f.id + ": each sketch of a surface loft needs one chain of curves, and profile " + std::to_string(number) + " has " + std::to_string(chains.size()) + ".";
            const int isClosed = BRep_Tool::IsClosed(chains[0].wire) ? 1 : 0;
            if (closed >= 0 && isClosed != closed) return f.id + ": its profiles must be all open or all closed.";
            closed = isClosed;
            if (first.empty()) first = chains[0].edges;
            mk.AddWire(chains[0].wire);
            outlines.push_back(chains[0].wire);
            gp_Dir X, Y, across;
            gp_XYZ at;
            sketchPlaneAxes(*sk, X, Y, across, at);
            normals.push_back(across);
        }
        if (loft && !loft->plain()) {
            LoftMaker guided;
            if (std::string err = guidedLoft(outlines, normals, false, *loft, guided); !err.empty()) return f.id + ": " + err;
            out = guided.shape;
            nameLoft(f.id, guided, faces);
            return {};
        }
        mk.Build();
        if (!mk.IsDone()) return f.id + ": the loft failed. Do its profiles twist or cross each other?";
        out = mk.Shape();
        std::map<std::string, TopoDS_Face> special;
        nameSides(f.id, first, [&](const TopoDS_Edge& e) -> const NCollection_List<TopoDS_Shape>& {
            static thread_local NCollection_List<TopoDS_Shape> list;
            list.Clear();
            const TopoDS_Shape face = mk.GeneratedFace(e);
            if (!face.IsNull()) list.Append(face);
            return list;
        }, out, special, faces);
        return {};
    }
    int skip = 0;
    if (f.kind == Kind::Revolve && !outsideAxis) skip = f.axis;
    std::vector<std::pair<int, TopoDS_Shape>> curves;
    std::string err = sketchCurveEdges(s, scale, skip, curves);
    if (!err.empty()) return f.id + ": " + err;
    gp_Dir X, Y, N;
    gp_XYZ base;
    sketchPlaneAxes(s, X, Y, N, base);
    if (f.kind == Kind::Extrude) {
        if (std::abs(f.c) < 1e-9) return f.id + ": the depth can't be zero.";
        const gp_Vec along = gp_Vec(extrudeAlong(f, N)) * (f.c * scale);
        if (std::abs(f.startOffset) > 1e-12) { // off its sketch plane, as extrudeStart and extrudeEnd worked out
            gp_Trsf moved;
            moved.SetTranslation(gp_Vec(extrudeAlong(f, N)) * (f.startOffset * scale));
            for (auto& c : curves) c.second = BRepBuilderAPI_Transform(c.second, moved, true).Shape();
        }
        for (const Chain& c : chainCurves(curves)) {
            std::map<std::string, TopoDS_Face> special;
            const bool cap = f.capEnds && BRep_Tool::IsClosed(c.wire);
            TopoDS_Face base;
            if (cap) { BRepBuilderAPI_MakeFace mf(c.wire, true); if (mf.IsDone()) base = mf.Face(); }
            if (!base.IsNull()) {
                BRepPrimAPI_MakePrism mk(base, along);
                if (!mk.IsDone()) return f.id + ": the extrude failed.";
                TopoDS_Shape shell;
                for (TopExp_Explorer ex(mk.Shape(), TopAbs_SHELL); ex.More(); ex.Next()) { shell = ex.Current(); break; }
                if (shell.IsNull()) return f.id + ": the extrude failed.";
                special[f.id + "/start"] = TopoDS::Face(mk.FirstShape());
                special[f.id + "/end"] = TopoDS::Face(mk.LastShape());
                nameSides(f.id, c.edges, [&](const TopoDS_Edge& e) -> const NCollection_List<TopoDS_Shape>& { return mk.Generated(e); }, shell, special, faces);
                made.push_back(shell);
            } else {
                BRepPrimAPI_MakePrism mk(c.wire, along);
                if (!mk.IsDone()) return f.id + ": the extrude failed.";
                nameSides(f.id, c.edges, [&](const TopoDS_Edge& e) -> const NCollection_List<TopoDS_Shape>& { return mk.Generated(e); }, mk.Shape(), special, faces);
                made.push_back(mk.Shape());
            }
        }
    } else if (f.kind == Kind::Revolve) {
        gp_Ax1 turn;
        if (outsideAxis) turn = gp_Ax1(gp_Pnt(outsideAxis[0], outsideAxis[1], outsideAxis[2]), gp_Dir(outsideAxis[3], outsideAxis[4], outsideAxis[5]));
        else {
            const SkEntity* axis = findEntity(s, f.axis);
            const SkPoint* a = axis && axis->type == SkType::Line ? findPoint(s, axis->p0) : nullptr;
            const SkPoint* b = axis && axis->type == SkType::Line ? findPoint(s, axis->p1) : nullptr;
            if (!a || !b) return f.id + ": choose an axis to revolve around: a sketch line, an axis, or a straight edge.";
            double pa[3], pb[3];
            sketchToWorld(s, a->x, a->y, scale, pa, a->z);
            sketchToWorld(s, b->x, b->y, scale, pb, b->z);
            const gp_Pnt A(pa[0], pa[1], pa[2]), B(pb[0], pb[1], pb[2]);
            if (A.Distance(B) < 1e-9) return f.id + ": the axis line has no length.";
            turn = gp_Ax1(A, gp_Dir(gp_Vec(A, B)));
        }
        if (f.a <= 0 || f.a > 360) return f.id + ": the angle must be between 0 and 360 degrees.";
        for (const Chain& c : chainCurves(curves)) {
            BRepPrimAPI_MakeRevol mk(c.wire, turn, f.a * kPi / 180);
            if (!mk.IsDone()) return f.id + ": the revolve failed. Does a curve lie along its axis?";
            std::map<std::string, TopoDS_Face> special;
            nameSides(f.id, c.edges, [&](const TopoDS_Edge& e) -> const NCollection_List<TopoDS_Shape>& { return mk.Generated(e); }, mk.Shape(), special, faces);
            made.push_back(mk.Shape());
        }
    } else if (f.kind == Kind::Sweep) {
        if (!path) return f.id + ": choose a sketch for its path.";
        std::vector<std::pair<int, TopoDS_Shape>> pathCurves;
        err = sketchCurveEdges(*path, scale, 0, pathCurves);
        if (!err.empty()) return f.id + ": " + err;
        std::vector<Chain> spine = chainCurves(pathCurves);
        if (spine.size() != 1) return f.id + ": its path's curves don't form one connected chain.";
        const bool corner = spineHasCorner(spine[0].wire);
        for (const Chain& c : chainCurves(curves)) {
            if (guides && !guides->empty()) {
                SweepMaker mk;
                err = guidedSweep(c.wire, false, N, spine[0].wire, *guides, mk);
                if (!err.empty()) return f.id + ": " + err;
                std::map<std::string, TopoDS_Face> special;
                nameSides(f.id, c.edges, [&](const TopoDS_Edge& e) -> const NCollection_List<TopoDS_Shape>& { return mk.Generated(e); }, mk.Shape(), special, faces);
                made.push_back(mk.Shape());
                continue;
            }
            if (corner) { // a sharp corner in the path: mitered, as the solid sweep does (sketch.cpp, cornerSweep)
                BRepLib_FindSurface flat(spine[0].wire, -1, true);
                Handle(Geom_Plane) pathPlane = flat.Found() ? Handle(Geom_Plane)::DownCast(flat.Surface()) : Handle(Geom_Plane)();
                BRepOffsetAPI_MakePipeShell mk(spine[0].wire);
                if (!pathPlane.IsNull()) mk.SetMode(pathPlane->Axis().Direction());
                else mk.SetMode(Standard_False);
                mk.SetTransitionMode(BRepBuilderAPI_RightCorner);
                mk.Add(c.wire, Standard_False, Standard_False);
                mk.Build();
                if (!mk.IsDone()) return f.id + ": the sweep failed at a sharp corner of its path. Does the profile cross itself there?";
                std::map<std::string, TopoDS_Face> special;
                nameSides(f.id, c.edges, [&](const TopoDS_Edge& e) -> const NCollection_List<TopoDS_Shape>& { return mk.Generated(e); }, mk.Shape(), special, faces);
                made.push_back(mk.Shape());
                continue;
            }
            BRepOffsetAPI_MakePipe mk(spine[0].wire, c.wire);
            mk.Build();
            if (!mk.IsDone()) return f.id + ": the sweep failed. Does the profile cross itself on a tight bend?";
            std::map<std::string, TopoDS_Face> special;
            nameSides(f.id, c.edges, [&](const TopoDS_Edge& e) -> const NCollection_List<TopoDS_Shape>& { return mk.Generated(e); }, mk.Shape(), special, faces);
            made.push_back(mk.Shape());
        }
    } else return f.id + ": this feature can't make a surface.";
    if (made.empty()) return f.id + ": its sketch has no curves to use.";
    out = together(made);
    return {};
}

int thinMakes(const Feature& f) {
    if (!f.thin) return 0;
    return f.surface ? f.thinMake & ~Feature::kThinWall : f.thinMake | Feature::kThinWall;
}

void wallSides(const Feature& f, int makes, const TopoDS_Shape& wall, const std::vector<FaceRec>& wallFaces, TopoDS_Shape& out, std::vector<FaceRec>& faces) {
    if (wall.IsNull()) return;
    const bool both = f.thinSide >= 2, loft = f.kind == Kind::Loft;
    // Which side a face is on, by its name: 1, 2, or 0 for a cap, an end or the curves' own side. A loft names its two
    // layers side and wall; the others name faces after their curves (side/e<id>/thin, /thin2, and the corners between).
    auto sideOf = [&](std::string name, std::string& kept) {
        if (name.rfind(f.id + "/", 0) != 0) return 0;
        name = name.substr(f.id.size());
        std::string back;
        if (name.rfind("/back/", 0) == 0) { back = "/back"; name = name.substr(5); }
        const bool outer = name.rfind("/wall/", 0) == 0;
        if (!outer && name.rfind("/side/", 0) != 0) return 0;
        kept = back + name.substr(5);
        if (loft) return outer ? 1 : both ? 2 : 0;
        const size_t cut = name.find('/', 6);
        if (cut == std::string::npos) return 0;
        const std::string part = name.substr(cut + 1, name.find('/', cut + 1) - cut - 1);
        return part == "thin" || part == "join" || part == "round" ? 1 : part == "thin2" || part == "join2" || part == "round2" ? 2 : 0;
    };
    TopTools_IndexedMapOfShape held; // the faces as the wall holds them, the right way round
    TopExp::MapShapes(wall, TopAbs_FACE, held);
    BRep_Builder bb;
    std::vector<TopoDS_Shape> bodies;
    for (int side : {1, 2}) {
        const bool wanted = both ? (makes & (side == 1 ? Feature::kThinSide1 : Feature::kThinSide2)) != 0 : side == 1 && (makes & (Feature::kThinSide1 | Feature::kThinSide2));
        if (!wanted) continue;
        std::vector<FaceRec> mine;
        for (const FaceRec& r : wallFaces) {
            std::string kept, keptId;
            const int at = held.FindIndex(r.face);
            if (!at || sideOf(r.root, kept) != side) continue;
            sideOf(r.id, keptId);
            const std::string stem = f.id + "/side" + std::to_string(side);
            mine.push_back({TopoDS::Face(held(at)), stem + (keptId.empty() ? kept : keptId), stem + kept, r.feature});
        }
        // Faces sharing an edge make one shell.
        std::vector<int> group(mine.size());
        for (size_t i = 0; i < group.size(); ++i) group[i] = (int)i;
        std::function<int(int)> top = [&](int i) { return group[i] == i ? i : group[i] = top(group[i]); };
        TopTools_IndexedMapOfShape edges;
        std::map<int, int> first;
        for (size_t i = 0; i < mine.size(); ++i)
            for (TopExp_Explorer e(mine[i].face, TopAbs_EDGE); e.More(); e.Next()) {
                if (BRep_Tool::Degenerated(TopoDS::Edge(e.Current()))) continue;
                const auto [it, fresh] = first.insert({edges.Add(e.Current()), (int)i});
                if (!fresh) group[top((int)i)] = top(it->second);
            }
        std::map<int, TopoDS_Shell> shells;
        for (size_t i = 0; i < mine.size(); ++i) {
            TopoDS_Shell& shell = shells[top((int)i)];
            if (shell.IsNull()) bb.MakeShell(shell);
            bb.Add(shell, mine[i].face);
        }
        for (auto& [k, shell] : shells) { shell.Closed(BRep_Tool::IsClosed(shell)); bodies.push_back(shell); }
        faces.insert(faces.end(), mine.begin(), mine.end());
    }
    if (bodies.empty()) return;
    out = copyBody(together(bodies), faces);
}

TopoDS_Shape copyBody(const TopoDS_Shape& body, std::vector<FaceRec>& faces) {
    const TopoDS_Shape copy = BRepBuilderAPI_Copy(body, true, false).Shape();
    TopExp_Explorer from(body, TopAbs_FACE), to(copy, TopAbs_FACE); // a copy keeps the order
    std::vector<char> done(faces.size(), 0);
    for (; from.More() && to.More(); from.Next(), to.Next())
        for (size_t i = 0; i < faces.size(); ++i)
            if (!done[i] && faces[i].face.IsSame(from.Current())) { faces[i].face = TopoDS::Face(to.Current()); done[i] = 1; break; }
    return copy;
}

std::string applyThicken(const Feature& f, double scale, TopoDS_Shape& sheets, std::vector<FaceRec>& sheetFaces, const std::vector<FaceRec>& solidFaces,
                         TopoDS_Shape& made, std::vector<FaceRec>& madeFaces, bool& madeIsSolid, std::vector<Issue>& issues) {
    made.Nullify();
    madeFaces.clear();
    madeIsSolid = true;
    std::vector<Body> bodies = bodiesOf(sheets, sheetFaces);
    std::set<int> used;
    for (const std::string& root : f.surfaceFaces) {
        const int i = bodyHolding(bodies, root);
        if (i >= 0) { used.insert(i); continue; }
        bool solid = false;
        for (const FaceRec& r : solidFaces) if (r.root == root) solid = true;
        issues.push_back({Issue::Warn, f.id + ": " + root + (solid ? " is a face of a solid. Thicken takes surface bodies." : " isn't there at this point in the history.")});
    }
    if (used.empty()) { issues.push_back({Issue::Warn, f.id + ": choose a surface to thicken."}); return {}; }
    const double t = f.thickness * scale;
    if (!(t > 0)) return f.id + ": the thickness must be positive.";
    std::vector<TopoDS_Shape> solids;
    for (int i : used) {
        const Body& body = bodies[i];
        // A closed surface can be filled instead, as SolidWorks' "Create solid from enclosed volume".
        if (f.makeSolid) {
            if (body.shape.ShapeType() == TopAbs_SHELL && openEdges(body.shape) == 0) {
                std::vector<FaceRec> mine = body.faces;
                TopoDS_Shape shell = body.shape;
                if (f.keepSurfaces) { // it fills a copy, named as Knit's copies are
                    shell = copyBody(body.shape, mine);
                    for (FaceRec& r : mine) { r.id = f.id + "/" + r.id; r.root = f.id + "/" + r.root; }
                }
                TopoDS_Shape solid = fillShell(TopoDS::Shell(shell), &mine);
                if (solid.IsNull()) return f.id + ": the closed surface couldn't be filled.";
                std::vector<FaceRec> named = sameFaces(solid, mine, f.id);
                madeFaces.insert(madeFaces.end(), named.begin(), named.end());
                solids.push_back(solid);
                continue;
            }
            issues.push_back({Issue::Warn, f.id + ": the surface isn't closed, so it's thickened instead of filled."});
        }
        // Both sides: the surface is first moved back half the thickness, then thickened the whole of it.
        // A copy: the kernel's simple offset writes new curves onto its input's edges and builds the solid from its
        // faces, so the surface itself (kept by the rebuild cache, and on screen) would be changed under us.
        TopoDS_Shape from = BRepBuilderAPI_Copy(body.shape, true, false).Shape();
        if (f.thinSide == 2) {
            BRepOffsetAPI_MakeOffsetShape back;
            back.PerformBySimple(from, -t / 2);
            if (!back.IsDone()) return f.id + ": the surface couldn't be moved back half the thickness.";
            from = back.Shape();
        }
        BRepOffsetAPI_MakeThickSolid mk;
        mk.MakeThickSolidBySimple(from, f.thinSide == 1 ? -t : t);
        if (!mk.IsDone() || mk.Shape().IsNull()) return f.id + ": the surface couldn't be thickened. Is it thicker than a curve of the surface is tight?";
        TopoDS_Shape solid = mk.Shape();
        if (solid.ShapeType() != TopAbs_SOLID) for (TopExp_Explorer ex(solid, TopAbs_SOLID); ex.More(); ex.Next()) { solid = ex.Current(); break; }
        { // thickened along the normal, the kernel's solid comes out inside out
            GProp_GProps g;
            BRepGProp::VolumeProperties(solid, g);
            if (g.Mass() < 0) solid.Reverse();
        }
        // Its faces, by where they lie against the surface: on the surface's own side they keep its names (so references
        // and settings carry on), on the far side <id>/<face>/offset, between them walls <id>/<face>/wall<k>. A surface
        // that's kept keeps its names for itself, so that side is <id>/<face>.
        const double a = f.thinSide == 2 ? t / 2 : 0, b = f.thinSide == 1 ? -t : f.thinSide == 2 ? -t / 2 : t, eps = 0.05 * t + 1e-9;
        std::map<std::string, std::vector<TopoDS_Face>> walls;
        std::map<std::string, std::vector<std::pair<TopoDS_Face, const FaceRec*>>> sides;
        for (TopExp_Explorer ex(solid, TopAbs_FACE); ex.More(); ex.Next()) {
            const TopoDS_Face face = TopoDS::Face(ex.Current());
            gp_Pnt p;
            gp_Vec n;
            if (!faceMiddle(face, p, n)) { walls[f.id + "/edge"].push_back(face); continue; }
            const Nearest near = nearestFace(p, body.faces);
            if (near.index < 0) { walls[f.id + "/edge"].push_back(face); continue; }
            const FaceRec& r = body.faces[near.index];
            const bool flat = std::abs(n.Dot(near.normal)) > 0.9;
            if (flat && std::abs(near.along - a) < eps) sides[f.keepSurfaces ? f.id + "/" + r.root : r.root].push_back({face, &r});
            else if (flat && std::abs(near.along - b) < eps) sides[f.id + "/" + r.root + "/offset"].push_back({face, &r});
            else walls[f.id + "/" + r.root + "/wall"].push_back(face);
        }
        for (auto& [root, list] : sides) {
            std::vector<TopoDS_Face> pieces;
            for (auto& [face, r] : list) pieces.push_back(face);
            const std::vector<size_t> order = facesByPosition(pieces);
            for (size_t k = 0; k < order.size(); ++k)
                madeFaces.push_back({pieces[order[k]], list.size() > 1 ? root + "/s" + std::to_string(k + 1) : root, root, list[order[k]].second->feature});
        }
        for (auto& [stem, list] : walls) {
            const std::vector<size_t> order = facesByPosition(list);
            for (size_t k = 0; k < order.size(); ++k) {
                const std::string root = stem + std::to_string(k + 1);
                madeFaces.push_back({list[order[k]], root, root, f.id});
            }
        }
        solids.push_back(solid);
    }
    if (!f.keepSurfaces) dropBodies(bodies, used, sheets, sheetFaces); // used up, as SolidWorks does
    made = together(solids);
    return {};
}

std::string applyKnit(const Feature& f, double scale, TopoDS_Shape& sheets, std::vector<FaceRec>& sheetFaces, const std::vector<FaceRec>& solidFaces,
                      TopoDS_Shape& made, std::vector<FaceRec>& madeFaces, bool& madeIsSolid, std::vector<Issue>& issues) {
    made.Nullify();
    madeFaces.clear();
    madeIsSolid = false;
    std::vector<Body> bodies = bodiesOf(sheets, sheetFaces);
    std::set<int> used;
    std::vector<FaceRec> input;
    for (const std::string& root : f.surfaceFaces) {
        const int i = bodyHolding(bodies, root);
        if (i >= 0) {
            if (used.insert(i).second) {
                if (!f.keepSurfaces) input.insert(input.end(), bodies[i].faces.begin(), bodies[i].faces.end());
                else for (const FaceRec& r : bodies[i].faces) { // kept: it knits copies, named as a solid face's copy is
                    const TopoDS_Face copy = TopoDS::Face(BRepBuilderAPI_Copy(r.face).Shape());
                    input.push_back({copy, f.id + "/" + r.id, f.id + "/" + r.root, r.feature});
                }
            }
            continue;
        }
        bool found = false;
        for (const FaceRec& r : solidFaces) // a solid's face goes in as a copy, named after it
            if (r.root == root) {
                const TopoDS_Face copy = TopoDS::Face(BRepBuilderAPI_Copy(r.face).Shape());
                const std::string id = f.id + "/" + r.id;
                input.push_back({copy, id, f.id + "/" + r.root, r.feature});
                found = true;
            }
        if (!found) issues.push_back({Issue::Warn, f.id + ": " + root + " isn't there at this point in the history."});
    }
    if (input.empty()) { issues.push_back({Issue::Warn, f.id + ": choose the surfaces to knit."}); return {}; }
    const double tol = std::max(f.tolerance * scale, 1e-7);
    BRepBuilderAPI_Sewing sew(tol);
    if (!f.keepSurfaces) for (size_t i = 0; i < bodies.size(); ++i) if (used.count((int)i)) sew.Add(bodies[i].shape);
    if (f.keepSurfaces) used.clear(); // nothing is used up: dropBodies leaves them all
    for (const FaceRec& r : input) if (r.root.rfind(f.id + "/", 0) == 0) sew.Add(r.face);
    sew.Perform();
    TopoDS_Shape result = sew.SewedShape();
    if (result.IsNull()) return f.id + ": the surfaces couldn't be knit.";
    // Each face is found again in the result, under the name it had.
    std::vector<FaceRec> named;
    std::vector<char> taken;
    std::vector<TopoDS_Face> all;
    for (TopExp_Explorer ex(result, TopAbs_FACE); ex.More(); ex.Next()) all.push_back(TopoDS::Face(ex.Current()));
    taken.assign(all.size(), 0);
    for (const FaceRec& r : input) {
        const TopoDS_Shape image = sew.IsModified(r.face) ? sew.Modified(r.face) : sew.IsModifiedSubShape(r.face) ? sew.ModifiedSubShape(r.face) : TopoDS_Shape(r.face);
        for (size_t i = 0; i < all.size(); ++i)
            if (!taken[i] && all[i].IsSame(image)) { taken[i] = 1; named.push_back({all[i], r.id, r.root, r.feature}); break; }
    }
    {
        std::vector<TopoDS_Face> fresh;
        for (size_t i = 0; i < all.size(); ++i) if (!taken[i]) fresh.push_back(all[i]);
        const std::vector<size_t> order = facesByPosition(fresh);
        for (size_t k = 0; k < order.size(); ++k) { const std::string id = f.id + "/new" + std::to_string(k + 1); named.push_back({fresh[order[k]], id, id, f.id}); }
    }
    // Merge entities: faces left on one surface by the knit become one, the first piece's name kept.
    if (f.mergeFaces) {
        ShapeUpgrade_UnifySameDomain unify(result, true, true, false);
        unify.Build();
        if (!unify.Shape().IsNull()) {
            Handle(BRepTools_History) h = unify.History();
            std::vector<TopoDS_Face> after;
            for (TopExp_Explorer ex(unify.Shape(), TopAbs_FACE); ex.More(); ex.Next()) after.push_back(TopoDS::Face(ex.Current()));
            std::vector<char> owned(after.size(), 0);
            std::vector<FaceRec> kept;
            for (const FaceRec& r : named) {
                NCollection_List<TopoDS_Shape> images;
                if (h.IsNull() || !h->IsRemoved(r.face)) {
                    if (!h.IsNull()) images = h->Modified(r.face);
                    if (images.IsEmpty()) images.Append(r.face);
                }
                for (NCollection_List<TopoDS_Shape>::Iterator it(images); it.More(); it.Next())
                    for (size_t i = 0; i < after.size(); ++i)
                        if (!owned[i] && after[i].IsSame(it.Value())) { owned[i] = 1; kept.push_back({after[i], r.id, r.root, r.feature}); }
            }
            std::vector<TopoDS_Face> fresh;
            for (size_t i = 0; i < after.size(); ++i) if (!owned[i]) fresh.push_back(after[i]);
            const std::vector<size_t> order = facesByPosition(fresh);
            for (size_t k = 0; k < order.size(); ++k) { const std::string id = f.id + "/merged" + std::to_string(k + 1); kept.push_back({fresh[order[k]], id, id, f.id}); }
            result = unify.Shape();
            named = kept;
        }
    }
    const int open = openEdges(result);
    { // Sewing only joins edges that meet: pieces left apart stay separate bodies, so it says so instead of failing quietly.
        int pieces = 0;
        for (TopExp_Explorer ex(result, TopAbs_SHELL); ex.More(); ex.Next()) ++pieces;
        for (TopExp_Explorer ex(result, TopAbs_FACE, TopAbs_SHELL); ex.More(); ex.Next()) ++pieces;
        if (pieces > 1) {
            char text[320];
            std::snprintf(text, sizeof text, ": the surfaces knit into %d separate pieces, so they stay %d bodies. Knit joins surfaces along edges that meet "
                          "(within %g). Surfaces that cross need trimming first: Split Line (Intersection), then Delete Face.", pieces, pieces, f.tolerance);
            issues.push_back({Issue::Warn, f.id + text});
        }
    }
    // A solid, as SolidWorks' "Create solid": only from a closed result, else it stays a surface and says why.
    if (f.makeSolid) {
        std::vector<TopoDS_Shape> parts;
        bool filled = false;
        int shells = 0;
        for (TopExp_Explorer ex(result, TopAbs_SHELL); ex.More(); ex.Next()) {
            ++shells;
            if (openEdges(ex.Current()) > 0) { parts.push_back(ex.Current()); continue; }
            TopoDS_Shape solid = fillShell(TopoDS::Shell(ex.Current()), &named);
            if (solid.IsNull()) { parts.push_back(ex.Current()); continue; }
            parts.push_back(solid);
            filled = true;
        }
        if (filled && open == 0 && shells == 1) {
            made = parts[0];
            madeFaces = sameFaces(made, named, f.id);
            madeIsSolid = true;
            dropBodies(bodies, used, sheets, sheetFaces);
            return {};
        }
        char text[200];
        std::snprintf(text, sizeof text, ": the knit surface still has %d open edge%s at a tolerance of %g, so it can't be made a solid. It stays a surface.", open, open == 1 ? "" : "s", f.tolerance);
        issues.push_back({Issue::Warn, f.id + text});
    } else if (open > 0) {
        issues.push_back({Issue::Info, f.id + ": " + std::to_string(open) + " open edge" + (open == 1 ? "" : "s") + " left round the knit surface."});
    }
    made = result;
    madeFaces = sameFaces(made, named, f.id);
    dropBodies(bodies, used, sheets, sheetFaces);
    return {};
}

std::string applyOffsetSurface(const Feature& f, double scale, TopoDS_Shape& sheets, std::vector<FaceRec>& sheetFaces, const std::vector<FaceRec>& solidFaces,
                               TopoDS_Shape& made, std::vector<FaceRec>& madeFaces, bool& madeIsSolid, std::vector<Issue>& issues) {
    made.Nullify();
    madeFaces.clear();
    madeIsSolid = false;
    std::vector<FaceRec> picked;
    for (const std::string& root : f.surfaceFaces) {
        bool found = false;
        for (const std::vector<FaceRec>* list : {(const std::vector<FaceRec>*)&sheetFaces, &solidFaces})
            for (const FaceRec& r : *list) if (r.root == root) { picked.push_back(r); found = true; }
        if (!found) issues.push_back({Issue::Warn, f.id + ": " + root + " isn't there at this point in the history."});
    }
    if (picked.empty()) { issues.push_back({Issue::Warn, f.id + ": choose the faces to offset."}); return {}; }
    // The faces, copied and joined where they meet, so the offset carries on across their shared edges.
    BRepBuilderAPI_Sewing sew(1e-6);
    std::vector<FaceRec> copies;
    for (const FaceRec& r : picked) {
        const TopoDS_Face copy = TopoDS::Face(BRepBuilderAPI_Copy(r.face).Shape());
        copies.push_back({copy, r.id, r.root, r.feature});
        sew.Add(copy);
    }
    sew.Perform();
    TopoDS_Shape joined = sew.SewedShape();
    if (joined.IsNull()) return f.id + ": the faces couldn't be joined.";
    std::vector<FaceRec> joinedFaces;
    for (const FaceRec& r : copies) {
        const TopoDS_Shape image = sew.IsModified(r.face) ? sew.Modified(r.face) : sew.IsModifiedSubShape(r.face) ? sew.ModifiedSubShape(r.face) : TopoDS_Shape(r.face);
        for (TopExp_Explorer ex(joined, TopAbs_FACE); ex.More(); ex.Next())
            if (ex.Current().IsSame(image)) { joinedFaces.push_back({TopoDS::Face(ex.Current()), r.id, r.root, r.feature}); break; }
    }
    const double d = f.c * scale * (f.flipNormal ? -1 : 1);
    TopoDS_Shape result = joined;
    if (std::abs(d) > 1e-12) {
        // Faces that meet smoothly are only moved, the kernel's simple offset. Its joining offset, which adds rounds
        // where faces meet at an angle, orders its result by memory address: another order at every build, which the
        // features after it (a thicken, a fillet) carry into the mesh.
        // On a copy: the simple offset writes new curves onto its input's edges, and joinedFaces is read below.
        auto simple = [&]() -> TopoDS_Shape {
            BRepOffsetAPI_MakeOffsetShape mk;
            mk.PerformBySimple(BRepBuilderAPI_Copy(joined, true, false).Shape(), d);
            return mk.IsDone() ? mk.Shape() : TopoDS_Shape();
        };
        const bool smooth = smoothlyJoined(joined, d);
        result = smooth ? simple() : TopoDS_Shape();
        if (result.IsNull() || !BRepCheck_Analyzer(result).IsValid()) {
            BRepOffsetAPI_MakeOffsetShape mk;
            mk.PerformByJoin(joined, d, 1e-7, BRepOffset_Skin, false, false, GeomAbs_Arc);
            if (mk.IsDone() && !mk.Shape().IsNull()) result = mk.Shape();
            else if (!smooth) result = simple();
        }
        if (result.IsNull()) return f.id + ": the faces couldn't be offset. Is the distance larger than a curve of the faces is tight?";
    }
    // Each face of the offset is named after the face it's the offset of, <id>/<face>; the rounds an offset adds where
    // faces meet at an angle are <id>/new<k>.
    std::map<std::string, std::vector<std::pair<TopoDS_Face, const FaceRec*>>> byRoot;
    std::vector<TopoDS_Face> fresh;
    const double eps = 1e-3 * std::abs(d) + 1e-8;
    for (TopExp_Explorer ex(result, TopAbs_FACE); ex.More(); ex.Next()) {
        const TopoDS_Face face = TopoDS::Face(ex.Current());
        gp_Pnt p;
        gp_Vec n;
        Nearest near;
        if (faceMiddle(face, p, n)) near = nearestFace(p, joinedFaces);
        if (near.index < 0 || std::abs(near.distance - std::abs(d)) > eps || std::abs(n.Dot(near.normal)) < 0.99) { fresh.push_back(face); continue; }
        const FaceRec& r = joinedFaces[near.index];
        byRoot[f.id + "/" + r.root].push_back({face, &r});
    }
    for (auto& [root, list] : byRoot) {
        std::vector<TopoDS_Face> pieces;
        for (auto& [face, r] : list) pieces.push_back(face);
        const std::vector<size_t> order = facesByPosition(pieces);
        for (size_t k = 0; k < order.size(); ++k)
            madeFaces.push_back({pieces[order[k]], list.size() > 1 ? root + "/s" + std::to_string(k + 1) : root, root, list[order[k]].second->feature});
    }
    const std::vector<size_t> order = facesByPosition(fresh);
    for (size_t k = 0; k < order.size(); ++k) { const std::string id = f.id + "/new" + std::to_string(k + 1); madeFaces.push_back({fresh[order[k]], id, id, f.id}); }
    made = result;
    return {};
}

} // namespace anvil
