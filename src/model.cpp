#include "model.h"
#include "blend.h"
#include "guide.h"
#include <exception>
#include <type_traits>
#include <functional>
#include <cstring>
#include "mesher.h" // kOpenEdgeSide, the other side of a surface's free edge in an edge key
#include <windows.h>
#include <excpt.h>
#include <BRepAdaptor_Curve.hxx>
#include <BOPAlgo_PaveFiller.hxx>
#include <BOPDS_DS.hxx>
#include <BOPDS_Iterator.hxx>
#include <BOPDS_Pair.hxx>
#include <BOPDS_Tools.hxx>
#include <BRepAlgoAPI_Section.hxx>
#include <BRepGProp_Domain.hxx>
#include <BRepGProp_Face.hxx>
#include <BRepGProp_Vinert.hxx>
#include <BndLib_Add3dCurve.hxx>
#include <BndLib_AddSurface.hxx>
#include <ShapeAnalysis_FreeBounds.hxx>
#include <BRepTools_WireExplorer.hxx>
#include <GeomAPI_ProjectPointOnCurve.hxx>
#include <BRepBuilderAPI_MakeWire.hxx>
#include <BRepBuilderAPI_MakeEdge.hxx>
#include <TopTools_HSequenceOfShape.hxx>
#include <BRepAdaptor_Surface.hxx>
#include <BRepBuilderAPI_MakeFace.hxx>
#include <BRepBuilderAPI_MakeVertex.hxx>
#include <BRepBuilderAPI_Transform.hxx>
#include <BRepExtrema_DistShapeShape.hxx>
#include <BRepAlgoAPI_Splitter.hxx>
#include <ShapeFix_Shape.hxx>
#include <atomic>
#include <thread>
#include <gp_Trsf.hxx>
#include <map>
#include <BRepBuilderAPI_MakePolygon.hxx>
#include <BRepPrimAPI_MakePrism.hxx>
#include <BRep_Builder.hxx>
#include <BRep_Tool.hxx>
#include <TopoDS_Compound.hxx>
#include <IntCurvesFace_ShapeIntersector.hxx>
#include <gp_Lin.hxx>
#include <TopTools_IndexedMapOfShape.hxx>
#include <GCPnts_AbscissaPoint.hxx>
#include <TopoDS_Vertex.hxx>
#include <BRepAlgoAPI_Common.hxx>
#include <BRepAlgoAPI_Defeaturing.hxx>
#include <BRepAlgoAPI_Cut.hxx>
#include <BRepAlgoAPI_Fuse.hxx>
#include <BRepCheck_Analyzer.hxx>
#include <BRepBuilderAPI_Copy.hxx>
#include <gp_Pnt2d.hxx>
#include <BRepOffsetAPI_DraftAngle.hxx>
#include <BRepOffsetAPI_MakeOffsetShape.hxx>
#include <BRepOffsetAPI_MakeThickSolid.hxx>
#include <BRepBndLib.hxx>
#include <BRepGProp.hxx>
#include <Bnd_Box.hxx>
#include <GProp_GProps.hxx>
#include <BRepTools.hxx>
#include <BRepTools_ReShape.hxx>
#include <BRepTools_History.hxx>
#include <ShapeUpgrade_UnifySameDomain.hxx>
#include <Standard_Failure.hxx>
#include <TopExp.hxx>
#include <TopExp_Explorer.hxx>
#include <TopTools_DataMapOfShapeInteger.hxx>
#include <TopTools_IndexedDataMapOfShapeListOfShape.hxx>
#include <TopTools_ListOfShape.hxx>
#include <TopoDS.hxx>
#include <gp_Ax2.hxx>
#include <gp_Pln.hxx>
#include <algorithm>
#include <mutex>
#include <deque>
#include <condition_variable>
#include <array>
#include <cmath>
#include <cstdio>
#include <deque>
#include <map>
#include <memory>
#include <numeric>
#include <set>
#include <BOPTools_AlgoTools3D.hxx>
#include <IntTools_Context.hxx>

namespace anvil {
namespace {
const double kPi = 3.14159265358979323846;

gp_Ax2 featureFrame(const Feature& f, double s) {
    gp_Pnt o(f.x * s, f.y * s, f.z * s);
    double t = f.tiltDeg * kPi / 180.0;
    gp_Dir z(0, -std::sin(t), std::cos(t));
    gp_Dir x(1, 0, 0);
    // The kernel's own periodic seam sits at u = 0, which is the frame's X direction.
    x = x.Rotated(gp_Ax1(o, z), f.seamDeg * kPi / 180.0);
    return gp_Ax2(o, z, x);
}

std::vector<TopoDS_Face> shapeFaces(const TopoDS_Shape& s) {
    std::vector<TopoDS_Face> out;
    for (TopExp_Explorer e(s, TopAbs_FACE); e.More(); e.Next()) out.push_back(TopoDS::Face(e.Current()));
    return out;
}

void uvCenter(const TopoDS_Face& f, double& u, double& v) {
    double u0, u1, v0, v1;
    BRepTools::UVBounds(f, u0, u1, v0, v1);
    u = 0.5 * (u0 + u1);
    v = 0.5 * (v0 + v1);
}

} // namespace
// The volume a shape's solids hold, its faces shared out over the cores and added up in their order. False: it has none, or one couldn't be measured.
bool volumeOf(const TopoDS_Shape& s, double& volume) {
    std::vector<TopoDS_Face> of;
    for (const TopoDS_Face& f : shapeFaces(s)) if (f.Orientation() == TopAbs_FORWARD || f.Orientation() == TopAbs_REVERSED) of.push_back(f);
    if (of.empty()) return false;
    const gp_Pnt from = BRep_Tool::Pnt(TopoDS::Vertex(TopExp_Explorer(s, TopAbs_VERTEX).Current())); // each face's cone from one point of the shape
    std::vector<double> part(of.size());
    if (!sideBySide(of.size(), [&](size_t i) {
            BRepGProp_Face face(of[i]);
            BRepGProp_Domain border(of[i]);
            part[i] = BRepGProp_Vinert(face, border, from).Mass();
        })) return false;
    volume = std::accumulate(part.begin(), part.end(), 0.0);
    return true;
}
// Faces no history accounts for, in the order their names number them: by where they are, never in the kernel's order,
// which changes with how the shape was built (a pattern's copies added at once or one by one named the Tripod's fillet
// piece new3 one way and new2 the other). A face is placed by its area's centre, then its area and its spread round
// that centre, all as lengths. Values within a millionth of the faces' extent count as equal: they're grouped by
// chaining, each within that of the next, not rounded to a grid, so build noise can't put equal values either side of
// a grid line. Faces alike in all five (one on top of another) keep the kernel's order.
std::vector<size_t> byPosition(const std::vector<TopoDS_Face>& faces) {
    const size_t n = faces.size();
    std::vector<size_t> order(n);
    for (size_t i = 0; i < n; ++i) order[i] = i;
    if (n < 2) return order;
    std::vector<std::array<double, 5>> key(n);
    Bnd_Box box;
    if (!sideBySide(n, [&](size_t i) {
        GProp_GProps g;
        BRepGProp::SurfaceProperties(faces[i], g);
        const double area = std::abs(g.Mass());
        const gp_Mat inertia = g.MatrixOfInertia(); // about the centre: its trace is twice the sum of r² over the area
        const double spread = area > 0 ? std::sqrt(std::abs(inertia(1, 1) + inertia(2, 2) + inertia(3, 3)) / (2 * area)) : 0;
        const gp_Pnt c = g.CentreOfMass();
        key[i] = {c.X(), c.Y(), c.Z(), std::sqrt(area), spread};
    })) throw Standard_Failure("a face couldn't be measured");
    for (const TopoDS_Face& F : faces) BRepBndLib::Add(F, box);
    const double tol = 1e-7 + (box.IsVoid() ? 0 : 1e-6 * std::sqrt(box.SquareExtent()));
    std::vector<std::array<int, 5>> rank(n);
    for (int d = 0; d < 5; ++d) {
        std::vector<size_t> by = order;
        std::sort(by.begin(), by.end(), [&](size_t a, size_t b) { return key[a][d] < key[b][d]; });
        int r = 0;
        for (size_t j = 0; j < n; ++j) {
            if (j && key[by[j]][d] - key[by[j - 1]][d] > tol) ++r;
            rank[by[j]][d] = r;
        }
    }
    std::stable_sort(order.begin(), order.end(), [&](size_t a, size_t b) { return rank[a] < rank[b]; });
    return order;
}
namespace {

// Carries names through an operation using the kernel's history.
// Split pieces keep the parent's root and are ordered by surface position, never by kernel order. Faces with no
// history are <opId>/newN, numbered by position too (byPosition).
template <class Algo>
std::vector<FaceRec> carryNames(Algo& algo, const TopoDS_Shape& result, const std::vector<FaceRec>& in,
                                const std::string& opId, std::vector<Issue>& issues) {
    std::vector<TopoDS_Face> resFaces = shapeFaces(result);
    std::vector<int> owner(resFaces.size(), -1);
    std::vector<FaceRec> out;
    TopTools_DataMapOfShapeInteger places;
    for (size_t i = 0; i < resFaces.size(); ++i) if (!places.IsBound(resFaces[i])) places.Bind(resFaces[i], (int)i);
    auto indexOf = [&](const TopoDS_Shape& s) { const int* const i = places.Seek(s); return i ? *i : -1; };
    for (const FaceRec& rec : in) {
        std::vector<int> pieces;
        if (!algo.IsDeleted(rec.face)) {
            const TopTools_ListOfShape& mods = algo.Modified(rec.face);
            for (TopTools_ListOfShape::Iterator it(mods); it.More(); it.Next()) {
                int i = indexOf(it.Value());
                if (i >= 0) pieces.push_back(i);
            }
            if (mods.IsEmpty()) {
                int i = indexOf(rec.face);
                if (i >= 0) pieces.push_back(i);
            }
        }
        std::sort(pieces.begin(), pieces.end());
        pieces.erase(std::unique(pieces.begin(), pieces.end()), pieces.end());
        std::vector<std::tuple<double, double, int>> order;
        for (int i : pieces) {
            if (owner[i] >= 0) {
                issues.push_back({Issue::Info, "Merged face keeps the name " + out[owner[i]].id + "; " + rec.id + " joined it."});
                continue;
            }
            double u, v;
            uvCenter(resFaces[i], u, v);
            order.push_back({std::round(u * 1e4), std::round(v * 1e4), i});
        }
        std::sort(order.begin(), order.end());
        int k = 1;
        for (auto& [u, v, i] : order) {
            owner[i] = (int)out.size();
            std::string id = order.size() > 1 ? rec.root + "/s" + std::to_string(k++) : rec.root;
            out.push_back({resFaces[i], id, rec.root, rec.feature});
        }
    }
    std::vector<TopoDS_Face> fresh;
    for (size_t i = 0; i < resFaces.size(); ++i) if (owner[i] < 0) fresh.push_back(resFaces[i]);
    int k = 1;
    for (size_t i : byPosition(fresh)) {
        std::string id = opId + "/new" + std::to_string(k++);
        out.push_back({fresh[i], id, id, opId});
    }
    return out;
}

// The kernel can pass its own check with an edge far from its faces, by giving that edge a tolerance as big as the
// gap: a chamfer once left one of 1.23 on a part 2 across. Such a result can't be meshed truthfully. Empty when the
// shape's edges stay within 1% of its size, as real ones do (the worst seen in good parts is 0.05%).
std::string roughEdges(const TopoDS_Shape& s) {
    Bnd_Box box;
    BRepBndLib::Add(s, box);
    if (box.IsVoid()) return {};
    const double size = std::sqrt(box.SquareExtent());
    double worst = 0;
    for (TopExp_Explorer ex(s, TopAbs_EDGE); ex.More(); ex.Next()) worst = std::max(worst, BRep_Tool::Tolerance(TopoDS::Edge(ex.Current())));
    if (worst <= 0.01 * size) return {};
    char text[160];
    std::snprintf(text, sizeof text, "the geometry kernel's result is broken here (an edge strays %.3g from its faces), so it was rejected. Try a different size or edge.", worst);
    return text;
}

bool isValid(const TopoDS_Shape& s) {
    if (s.IsNull()) return false;
    TopExp_Explorer e(s, TopAbs_FACE);
    if (!e.More()) return false;
    return BRepCheck_Analyzer(s, true, true).IsValid(); // on every core: each piece is checked on its own
}


// The history of a face merge, read the way carryNames reads a boolean's.
struct UnifyHistory {
    Handle(BRepTools_History) h;
    bool IsDeleted(const TopoDS_Shape& s) { return h->IsRemoved(s); }
    const TopTools_ListOfShape& Modified(const TopoDS_Shape& s) { return h->Modified(s); }
};

} // namespace
// After a union, faces of one feature on one surface become one face, as SolidWorks merges its result: a pattern's
// copies (which count as their source feature) left the user's Tripod with a flat bottom in four faces, edges between
// them, all on one plane, and the mesh followed those edges. Faces of different features stay apart, since each
// carries its feature's material, side count and seams (eight blocks in eight materials side by side keep eight).
// The merged face keeps the first piece's name; a reference to an absorbed one is reported, not moved.
// byRoot: only pieces of one same face merge (a mitered sweep's side, cut at each corner), not a whole feature's faces.
void mergeSameSurface(TopoDS_Shape& shape, std::vector<FaceRec>& faces, const std::string& id, std::vector<Issue>& issues, bool byRoot) {
    ShapeUpgrade_UnifySameDomain unify(shape, true, true, false);
    TopTools_IndexedDataMapOfShapeListOfShape edgeFaces;
    TopExp::MapShapesAndAncestors(shape, TopAbs_EDGE, TopAbs_FACE, edgeFaces);
    TopTools_DataMapOfShapeInteger places;
    for (size_t i = 0; i < faces.size(); ++i) if (!places.IsBound(faces[i].face)) places.Bind(faces[i].face, (int)i);
    auto featureOf = [&](const TopoDS_Shape& f) -> const std::string* {
        const int* const i = places.Seek(f);
        return !i ? nullptr : byRoot ? &faces[*i].root : &faces[*i].feature;
    };
    for (int e = 1; e <= edgeFaces.Extent(); ++e) {
        const std::string* first = nullptr;
        bool mixed = false;
        for (TopTools_ListOfShape::Iterator it(edgeFaces(e)); it.More(); it.Next()) {
            const std::string* f = featureOf(it.Value());
            if (!f) { mixed = true; break; }
            if (!first) first = f; else if (*first != *f) mixed = true;
        }
        if (mixed) unify.KeepShape(edgeFaces.FindKey(e));
    }
    unify.Build();
    if (unify.Shape().IsNull() || !isValid(unify.Shape())) return;
    UnifyHistory h{unify.History()};
    faces = carryNames(h, unify.Shape(), faces, id, issues);
    shape = unify.Shape();
}
namespace {

// An edge or a face in boxes, cut finer only where something is looked for: one box round a tyre's tread holds the whole tyre.
class Boxes {
    struct Piece { Bnd_Box box; double at[4]; int next = -1; }; // at: its limits along u and v (or the edge). next: the first of its two halves
    std::deque<Piece> pieces;
    std::unique_ptr<BRepAdaptor_Surface> face;
    std::unique_ptr<BRepAdaptor_Curve> edge;
    double room = 0; // how far its own tolerances reach, and the boolean's
    void add(double a, double b, double c, double d) {
        Piece p{{}, {a, b, c, d}};
        if (face) BndLib_AddSurface::Add(*face, a, b, c, d, room, p.box);
        else if (edge) BndLib_Add3dCurve::Add(*edge, a, b, room, p.box);
        pieces.push_back(p);
    }
    int halves(int i) {
        if (pieces[i].next >= 0) return pieces[i].next;
        const auto [a, b, c, d] = pieces[i].at;
        bool across = false;
        if (face) { gp_Pnt p; gp_Vec u, v; face->D1((a + b) / 2, (c + d) / 2, p, u, v); across = v.Magnitude() * (d - c) > u.Magnitude() * (b - a); }
        const int next = pieces[i].next = (int)pieces.size();
        if (across) { add(a, b, c, (c + d) / 2); add(a, b, (c + d) / 2, d); }
        else { add(a, (a + b) / 2, c, d); add((a + b) / 2, b, c, d); }
        return next;
    }
    static double sizeOf(const Bnd_Box& b) { return b.IsVoid() ? 0 : b.IsOpen() ? 1e300 : b.SquareExtent(); }
    static bool meet(Boxes& A, int a, Boxes& B, int b, double small, int depth) {
        if (A.pieces[a].box.IsOut(B.pieces[b].box)) return false;
        const double x = sizeOf(A.pieces[a].box), y = sizeOf(B.pieces[b].box);
        if (std::max(x, y) <= small || depth == 40) return true;
        if (x < y) { const int n = B.halves(b); return meet(A, a, B, n, small, depth + 1) || meet(A, a, B, n + 1, small, depth + 1); }
        const int n = A.halves(a);
        return meet(A, n, B, b, small, depth + 1) || meet(A, n + 1, B, b, small, depth + 1);
    }
public:
    Boxes(const TopoDS_Shape& s, double fuzzy) {
        for (TopAbs_ShapeEnum kind : {TopAbs_FACE, TopAbs_EDGE, TopAbs_VERTEX})
            for (TopExp_Explorer x(s, kind); x.More(); x.Next())
                room = std::max(room, kind == TopAbs_FACE ? BRep_Tool::Tolerance(TopoDS::Face(x.Current())) : kind == TopAbs_EDGE ? BRep_Tool::Tolerance(TopoDS::Edge(x.Current())) : BRep_Tool::Tolerance(TopoDS::Vertex(x.Current())));
        room += std::max(fuzzy, Precision::Confusion());
        double a = 0, b = 0, c = 0, d = 0;
        if (s.ShapeType() == TopAbs_FACE) { BRepTools::UVBounds(TopoDS::Face(s), a, b, c, d); face = std::make_unique<BRepAdaptor_Surface>(TopoDS::Face(s), false); }
        else if (!BRep_Tool::Degenerated(TopoDS::Edge(s))) { edge = std::make_unique<BRepAdaptor_Curve>(TopoDS::Edge(s)); a = edge->FirstParameter(); b = edge->LastParameter(); }
        if (face || edge) add(a, b, c, d); // an edge that is one point has no curve to look at: it may always meet
    }
    // False only where no piece of one comes near the other. Down to a quarter of the smaller one's size: past that, telling them apart costs more than it saves.
    static bool meet(Boxes& A, Boxes& B) {
        return A.pieces.empty() || B.pieces.empty() || meet(A, 0, B, 0, std::min(sizeOf(A.pieces[0].box), sizeOf(B.pieces[0].box)) / 16, 0);
    }
};

// The kernel's search for where shapes meet, without the pairs of edges and faces that don't come near each other. It goes
// by one box each: on the user's tyre, each of 137 pockets was worked out against every edge and face going all round it.
// The pairs left keep their order, so what it finds comes out the same to the last digit.
class PairFinder : public BOPAlgo_PaveFiller {
    struct Near : BOPDS_Iterator {
        Near(BOPDS_Iterator& all, BOPDS_PDS ds, double fuzzy, const occ::handle<NCollection_BaseAllocator>& memory) : BOPDS_Iterator(memory) {
            SetDS(ds);
            SetRunParallel(all.RunParallel());
            const TopAbs_ShapeEnum V = TopAbs_VERTEX, E = TopAbs_EDGE, F = TopAbs_FACE, S = TopAbs_SOLID;
            for (const auto& [a, b] : {std::pair{V, V}, {V, E}, {V, F}, {E, E}, {E, F}, {F, F}, {V, S}, {E, S}, {F, S}, {S, S}}) {
                std::vector<std::pair<int, int>> pairs;
                for (all.Initialize(a, b); all.More(); all.Next()) { int i, j; all.Value(i, j); pairs.push_back({i, j}); }
                std::vector<char> meet(pairs.size(), 1);
                const size_t share = 256; // neighbours in the list are of the same few shapes: each run of them keeps its own boxes
                if (a != V && b != S && !sideBySide((pairs.size() + share - 1) / share, [&](size_t k) {
                        std::map<int, Boxes> boxes;
                        auto of = [&](int i) -> Boxes& { return boxes.try_emplace(i, ds->ShapeInfo(i).Shape(), fuzzy).first->second; };
                        for (size_t p = k * share; p < std::min(pairs.size(), (k + 1) * share); ++p) meet[p] = Boxes::meet(of(pairs[p].first), of(pairs[p].second));
                    })) std::fill(meet.begin(), meet.end(), 1);
                auto& kept = myLists.ChangeValue(BOPDS_Tools::TypeToInteger(a, b));
                for (size_t p = 0; p < pairs.size(); ++p) if (meet[p]) kept.Append(BOPDS_Pair(std::min(pairs[p].first, pairs[p].second), std::max(pairs[p].first, pairs[p].second))); // as the kernel holds and sorts them
            }
        }
    };
    void Init(const Message_ProgressRange& range) override {
        BOPAlgo_PaveFiller::Init(range);
        if (HasErrors()) return;
        BOPDS_Iterator* const fewer = new Near(*myIterator, myDS, myFuzzyValue, myAllocator);
        delete myIterator;
        myIterator = fewer;
    }
};
struct HasPairs { PairFinder pairs; };
// One of the kernel's booleans, on the pairs found that way.
template <class Algo>
struct Boolean : HasPairs, Algo { Boolean() : Algo(pairs) {} };

template <class Algo>
bool runBoolean(Boolean<Algo>& algo, const TopoDS_Shape& a, const std::vector<TopoDS_Shape>& bs, double fuzzy) {
    TopTools_ListOfShape args, tools;
    args.Append(a);
    for (const TopoDS_Shape& b : bs) tools.Append(b);
    algo.SetArguments(args);
    algo.SetTools(tools);
    TopTools_ListOfShape both = args;
    for (const TopoDS_Shape& b : bs) both.Append(b);
    algo.pairs.SetArguments(both);
    // Its inputs can be shapes the rebuild cache keeps, also in the part on screen while a build runs beside it, so the
    // kernel must copy what it would adjust (a tolerance, a curve on a face) rather than change them in place.
    // On every core, a big cut takes about a third less; small ones neither gain nor lose.
    auto settle = [&](auto& step) { if (fuzzy > 0) step.SetFuzzyValue(fuzzy); step.SetNonDestructive(true); step.SetRunParallel(true); };
    settle(algo.pairs);
    settle(static_cast<Algo&>(algo));
    algo.pairs.Perform();
    if (algo.pairs.HasErrors()) return false;
    algo.Build();
    return algo.IsDone() && !algo.HasErrors() && isValid(algo.Shape());
}
template <class Algo>
bool runBoolean(Boolean<Algo>& algo, const TopoDS_Shape& a, const TopoDS_Shape& b, double fuzzy) { return runBoolean(algo, a, std::vector<TopoDS_Shape>{b}, fuzzy); }

// Exact contact can fail at the default tolerance, so a retry uses a slightly larger one. Several tools go in one
// operation, which is far faster than one at a time against the whole part (a pattern's copies).
// When the kernel finishes but its own check calls the result invalid both times, it isn't refused, as the user asked
// for odd shapes: the shape fixer is tried, and failing that the result is kept as it is, with a warning. Only a kernel
// that can't finish refuses the step.
template <class Algo>
bool applyBoolean(TopoDS_Shape& shape, std::vector<FaceRec>& faces, const std::vector<TopoDS_Shape>& tool,
                  const std::vector<FaceRec>& toolFaces, const std::string& id, std::vector<Issue>& issues) {
    std::vector<FaceRec> all = faces;
    all.insert(all.end(), toolFaces.begin(), toolFaces.end());
    TopoDS_Shape flawed; // the first result the kernel finished but calls invalid, with its names
    std::vector<FaceRec> flawedNames;
    std::vector<Issue> flawedNotes;
    for (double fuzzy : {0.0, 1e-5}) {
        Boolean<Algo> algo;
        if (!runBoolean(algo, shape, tool, fuzzy)) {
            if (flawed.IsNull() && algo.IsDone() && !algo.HasErrors() && !algo.Shape().IsNull()) {
                flawed = algo.Shape();
                flawedNames = carryNames(algo, flawed, all, id, flawedNotes);
            }
            continue;
        }
        faces = carryNames(algo, algo.Shape(), all, id, issues);
        shape = algo.Shape();
        if (fuzzy > 0) issues.push_back({Issue::Info, id + ": boolean needed a larger tolerance."});
        if constexpr (std::is_same_v<Algo, BRepAlgoAPI_Fuse>) mergeSameSurface(shape, faces, id, issues);
        return true;
    }
    if (flawed.IsNull()) return false;
    issues.insert(issues.end(), flawedNotes.begin(), flawedNotes.end());
    ShapeFix_Shape fix(flawed);
    fix.Perform();
    if (!fix.Shape().IsNull() && isValid(fix.Shape())) { // repaired: the faces it kept or replaced keep their names
        std::vector<FaceRec> fixedNames;
        for (const FaceRec& r : flawedNames) {
            const TopoDS_Shape image = fix.Context()->Apply(r.face);
            if (!image.IsNull() && image.ShapeType() == TopAbs_FACE) fixedNames.push_back({TopoDS::Face(image), r.id, r.root, r.feature});
        }
        shape = fix.Shape();
        faces = fixedNames;
        issues.push_back({Issue::Info, id + ": the kernel's result needed a repair."});
        return true;
    }
    shape = flawed;
    faces = flawedNames;
    issues.push_back({Issue::Warn, id + ": the geometry kernel calls this result flawed and couldn't repair it. It's kept so you can see it; check the shape, or try another size or position."});
    return true;
}
template <class Algo>
bool applyBoolean(TopoDS_Shape& shape, std::vector<FaceRec>& faces, const TopoDS_Shape& tool,
                  const std::vector<FaceRec>& toolFaces, const std::string& id, std::vector<Issue>& issues) {
    return applyBoolean<Algo>(shape, faces, std::vector<TopoDS_Shape>{tool}, toolFaces, id, issues);
}

// Up to next: `prim` is the extrude made long enough to clear the part (extrudeEnd). Adding, it keeps what lies
// outside the part from the sketch to where it first meets it; cutting, the material it goes into from the sketch until
// it comes out. Each region of the profile stops at its own surface, so the end can be several faces at different
// heights. The faces it takes from the part are named <id>/next, ordered by position. Returns an error, or "".
// An extrude that starts on a surface (extrudeStart): `prim`, built long enough to cross it, keeps what lies between the
// surface and the surface carried along the extrude by `sweep`. The surface names the start, its carried copy the end,
// and the sides keep their names. Returns an error, or "".
static std::string onSurface(const Feature& f, const TopoDS_Shape& surface, const gp_Vec& sweep, const gp_XYZ& sketchAt, const gp_Dir& N, TopoDS_Shape& prim,
                             std::vector<FaceRec>& named, std::vector<Issue>& issues) {
    if (sweep.Magnitude() < 1e-12) return f.id + ": its depth is zero.";
    // Where the extrude, coming from its sketch, first meets the surface: a curved wall can lie across the profile twice,
    // as a cylinder's near and far sides do. The long solid is split by the surface, the piece nearest the sketch is the
    // part before it, and that piece's faces on the surface are the start, already cut to the profile.
    BRepAlgoAPI_Splitter split;
    {
        TopTools_ListOfShape args, tools;
        args.Append(prim);
        tools.Append(surface);
        split.SetArguments(args);
        split.SetTools(tools);
        split.SetNonDestructive(true);
        split.Build();
    }
    if (!split.IsDone() || split.HasErrors()) return f.id + ": couldn't find where it meets the surface it starts from.";
    struct Piece { TopoDS_Shape solid; double lo, hi; };
    std::vector<Piece> pieces;
    for (TopExp_Explorer e(split.Shape(), TopAbs_SOLID); e.More(); e.Next()) {
        Piece p{e.Current(), 1e300, -1e300};
        for (TopExp_Explorer v(p.solid, TopAbs_VERTEX); v.More(); v.Next()) {
            const double d = (BRep_Tool::Pnt(TopoDS::Vertex(v.Current())).XYZ() - sketchAt).Dot(N.XYZ());
            p.lo = std::min(p.lo, d); p.hi = std::max(p.hi, d);
        }
        pieces.push_back(p);
    }
    if (pieces.size() < 2) return f.id + ": its sketch doesn't lie over the surface it starts from.";
    auto gap = [](const Piece& p) { return p.lo > 0 ? p.lo : p.hi < 0 ? -p.hi : 0.0; }; // how far from the sketch's level
    double nearest = 1e300;
    for (const Piece& p : pieces) nearest = std::min(nearest, gap(p));
    TopTools_IndexedMapOfShape onSurfaceFaces;
    for (TopExp_Explorer e(surface, TopAbs_FACE); e.More(); e.Next()) {
        const TopTools_ListOfShape& images = split.Modified(e.Current());
        for (TopTools_ListOfShape::Iterator it(images); it.More(); it.Next()) onSurfaceFaces.Add(it.Value());
        if (images.IsEmpty()) onSurfaceFaces.Add(e.Current());
    }
    const double tol = 1e-6 + 1e-7 * sweep.Magnitude();
    BRep_Builder bb;
    TopoDS_Shell firstHit;
    bb.MakeShell(firstHit);
    int sheets = 0;
    for (const Piece& p : pieces) {
        if (gap(p) > nearest + tol) continue;
        for (TopExp_Explorer e(p.solid, TopAbs_FACE); e.More(); e.Next())
            if (onSurfaceFaces.Contains(e.Current())) { bb.Add(firstHit, e.Current()); ++sheets; }
    }
    if (!sheets) return f.id + ": its sketch doesn't lie over the surface it starts from.";
    BRepPrimAPI_MakePrism slab(firstHit, sweep, true);
    slab.Build();
    if (!slab.IsDone()) return f.id + ": the surface it starts from can't be carried along the extrude.";
    GProp_GProps volume;
    BRepGProp::VolumeProperties(slab.Shape(), volume);
    if (std::abs(volume.Mass()) < 1e-15) return f.id + ": the surface it starts from runs along the extrude's direction, so the extrude can't start on it.";
    TopTools_IndexedMapOfShape first, last;
    TopExp::MapShapes(slab.FirstShape(), TopAbs_FACE, first);
    TopExp::MapShapes(slab.LastShape(), TopAbs_FACE, last);
    std::vector<FaceRec> slabNames;
    for (const TopoDS_Face& face : shapeFaces(slab.Shape())) {
        const std::string name = f.id + (first.Contains(face) ? "/start" : last.Contains(face) ? "/end" : "/rim");
        slabNames.push_back({face, name, name, f.id});
    }
    // The profile's own caps lie beyond both and go.
    std::vector<FaceRec> sides;
    for (const FaceRec& r : named) if (r.root != f.id + "/start" && r.root != f.id + "/end") sides.push_back(r);
    TopoDS_Shape shape = prim;
    const TopoDS_Shape tool = volume.Mass() < 0 ? slab.Shape().Reversed() : slab.Shape(); // a start face turned the other way sweeps inside out
    if (!applyBoolean<BRepAlgoAPI_Common>(shape, sides, tool, slabNames, f.id, issues)) return f.id + ": couldn't find where it meets the surface it starts from.";
    GProp_GProps kept;
    BRepGProp::VolumeProperties(shape, kept);
    if (std::abs(kept.Mass()) < 1e-15) return f.id + ": its sketch doesn't lie over the surface it starts from.";
    prim = shape;
    named = sides;
    return {};
}

// Where an extrude made long (extrudeEnd) was cut in pieces by what it stops at: keeps the pieces that start where it
// starts, as long as none runs to its far end ("next": some of the profile meets nothing, the caller uses the plain
// depth). Faces that came from what it stopped at (named <id>/new by carryNames) become <id>/<suffix>, ordered by position.
static std::string keepFromStart(const Feature& f, const Feature& effective, const Sketch& sk, double s, const TopoDS_Shape& pieces,
                                 const std::vector<FaceRec>& pieceNames, const std::string& suffix, TopoDS_Shape& prim, std::vector<FaceRec>& named,
                                 std::vector<Issue>& issues, TopAbs_ShapeEnum kind = TopAbs_SOLID, const Feature* back = nullptr, int* missed = nullptr);
static std::string trimToNext(const Feature& f, const Feature& effective, const Sketch& sk, double s, TopoDS_Shape& prim,
                              std::vector<FaceRec>& named, const TopoDS_Shape& part, std::vector<Issue>& issues, const std::string& suffix = "next") {
    TopoDS_Shape pieces;
    std::vector<FaceRec> pieceNames;
    auto run = [&](auto& algo, double fuzzy) {
        if (!runBoolean(algo, prim, part, fuzzy)) return false;
        std::vector<Issue> quiet;
        pieces = algo.Shape();
        pieceNames = carryNames(algo, pieces, named, f.id, quiet);
        return true;
    };
    bool ok = false;
    for (double fuzzy : {0.0, 1e-5}) {
        if (f.op == Op::Cut) { Boolean<BRepAlgoAPI_Common> algo; ok = run(algo, fuzzy); }
        else { Boolean<BRepAlgoAPI_Cut> algo; ok = run(algo, fuzzy); }
        if (ok) break;
    }
    if (!ok) return f.id + ": couldn't find where it meets the part.";
    return keepFromStart(f, effective, sk, s, pieces, pieceNames, suffix, prim, named, issues);
}
// Up to surface: the long extrude split by the surfaces (already moved by the offset), kept from its start to them.
// A surface going both ways also has its other side, `back`, and what that goes up to (either may be null); `missed` then
// says which sides (1 the first, 2 the other) some of the profile runs past its target.
static std::string trimToSurface(const Feature& f, const Feature& effective, const Sketch& sk, double s, TopoDS_Shape& prim,
                                 std::vector<FaceRec>& named, const TopoDS_Shape& surface, std::vector<Issue>& issues,
                                 const Feature* back = nullptr, const TopoDS_Shape& backSurface = {}, int* missed = nullptr) {
    BRepAlgoAPI_Splitter split;
    TopTools_ListOfShape args, tools;
    args.Append(prim);
    if (missed) *missed = (surface.IsNull() ? 0 : 1) | (backSurface.IsNull() ? 0 : 2); // in: the sides with a target
    for (const auto& [side, stop] : {std::pair<const Feature*, TopoDS_Shape>{&effective, surface}, {back, backSurface}}) {
    if (!side || stop.IsNull()) continue;
    tools.Append(stop);
    // A face that only covers part of the profile doesn't cut it in two, so its open edges are carried on along the
    // extrude as curtains: what's past one surface is then cut off from what's still on its way to another.
    {
        gp_Dir X, Y, N;
        gp_XYZ base;
        sketchPlaneAxes(sk, X, Y, N, base);
        const double way = side->c < 0 ? -1.0 : 1.0;
        const gp_Vec along = gp_Vec(N) * (way * (std::abs(side->c) + std::abs(side->startOffset)) * 1.1 * s + 1e-3 * way);
        TopTools_IndexedDataMapOfShapeListOfShape e2f;
        TopExp::MapShapesAndAncestors(stop, TopAbs_EDGE, TopAbs_FACE, e2f);
        for (int i = 1; i <= e2f.Extent(); ++i) {
            const TopoDS_Edge& e = TopoDS::Edge(e2f.FindKey(i));
            if (BRep_Tool::Degenerated(e)) continue;
            int owners = 0;
            bool seam = false;
            for (TopTools_ListOfShape::Iterator it(e2f(i)); it.More(); it.Next()) { ++owners; if (BRep_Tool::IsClosed(e, TopoDS::Face(it.Value()))) seam = true; }
            if (seam || owners != 1) continue; // a seam, or shared by two picked faces: not an open edge
            BRepPrimAPI_MakePrism curtain(e, along);
            if (curtain.IsDone()) tools.Append(curtain.Shape());
        }
    }
    }
    split.SetArguments(args);
    split.SetTools(tools);
    split.SetNonDestructive(true);
    split.Build();
    if (!split.IsDone() || split.HasErrors()) return f.id + ": couldn't find where it meets the surfaces it goes up to.";
    BRep_Builder bb;
    if (f.surface) { // an extruded surface: the pieces of its own walls
        TopoDS_Compound walls;
        bb.MakeCompound(walls);
        for (const TopoDS_Face& face : shapeFaces(prim)) {
            const TopTools_ListOfShape& images = split.Modified(face);
            if (images.IsEmpty()) bb.Add(walls, face);
            for (TopTools_ListOfShape::Iterator it(images); it.More(); it.Next()) bb.Add(walls, it.Value());
        }
        std::vector<Issue> quiet;
        const std::vector<FaceRec> names = carryNames(split, walls, named, f.id, quiet);
        return keepFromStart(f, effective, sk, s, walls, names, "end", prim, named, issues, TopAbs_FACE, back, missed);
    }
    // Only the solids: the splitter also hands back the surface's own pieces outside the extrude.
    TopoDS_Compound solids;
    bb.MakeCompound(solids);
    for (TopExp_Explorer e(split.Shape(), TopAbs_SOLID); e.More(); e.Next()) bb.Add(solids, e.Current());
    std::vector<Issue> quiet;
    const std::vector<FaceRec> pieceNames = carryNames(split, solids, named, f.id, quiet);
    return keepFromStart(f, effective, sk, s, solids, pieceNames, "end", prim, named, issues);
}
static std::string keepFromStart(const Feature& f, const Feature& effective, const Sketch& sk, double s, const TopoDS_Shape& pieces,
                                 const std::vector<FaceRec>& pieceNames, const std::string& suffix, TopoDS_Shape& prim, std::vector<FaceRec>& named,
                                 std::vector<Issue>& issues, TopAbs_ShapeEnum kind, const Feature* back, int* missed) {
    gp_Dir X, Y, N;
    gp_XYZ base;
    sketchPlaneAxes(sk, X, Y, N, base);
    const gp_XYZ O = (base + N.XYZ() * sk.offset) * s;
    const double way = effective.c < 0 ? -1.0 : 1.0;
    const gp_XYZ dir = N.XYZ() * way;
    const double reachEnd = (effective.startOffset + effective.c) * way * s, tol = 1e-6 + 1e-7 * std::abs(reachEnd);
    // How far each solid reaches from the sketch along the extrude, from its corners.
    struct Piece { TopoDS_Shape solid; double lo, hi; };
    std::vector<Piece> all;
    double nearest = 1e300;
    for (TopExp_Explorer e(pieces, kind); e.More(); e.Next()) {
        Piece p{e.Current(), 1e300, -1e300};
        for (TopExp_Explorer v(p.solid, TopAbs_VERTEX); v.More(); v.Next()) {
            const double d = (BRep_Tool::Pnt(TopoDS::Vertex(v.Current())).XYZ() - O).Dot(dir);
            p.lo = std::min(p.lo, d);
            p.hi = std::max(p.hi, d);
        }
        nearest = std::min(nearest, p.lo);
        all.push_back(p);
    }
    if (all.empty()) {
        issues.push_back({Issue::Warn, f.id + (f.op == Op::Cut ? ": it doesn't go into the part, so it cuts nothing." : ": it starts inside the part, so it adds nothing.")});
        prim.Nullify();
        return {};
    }
    // The pieces from the sketch, or when the sketch is clear of the part, from the first contact.
    std::vector<TopoDS_Shape> kept;
    if (back) { // both ways: the pieces that cross the start, and a side with no target keeps its flat end and cap
        const double from = effective.startOffset * way * s, backEnd = (back->startOffset + back->c) * way * s, slack = tol + 1e-7 * std::abs(backEnd);
        const int targets = *missed;
        *missed = 0;
        for (const Piece& p : all) {
            const bool cap = (!(targets & 1) && p.lo > reachEnd - slack) || (!(targets & 2) && p.hi < backEnd + slack);
            if (!cap && !(p.lo < from - slack && p.hi > from + slack)) continue;
            if (!cap && (targets & 1) && p.hi > reachEnd - slack) *missed |= 1;
            if (!cap && (targets & 2) && p.lo < backEnd + slack) *missed |= 2;
            kept.push_back(p.solid);
        }
        if (kept.empty()) *missed = targets;
        if (*missed) return "next";
    }
    else for (const Piece& p : all) {
        if (p.lo > nearest + tol) continue;
        if (p.hi > reachEnd - tol) return "next"; // meets nothing: the caller uses the plain depth
        kept.push_back(p.solid);
    }
    BRep_Builder bb;
    TopoDS_Compound comp;
    bb.MakeCompound(comp);
    for (const TopoDS_Shape& k : kept) bb.Add(comp, k);
    TopoDS_Shape out = kept.size() == 1 ? kept[0] : TopoDS_Shape(comp);
    if (kind == TopAbs_FACE) { // surface bodies again: one for each run of faces that share edges, as before the trim
        std::vector<int> run(kept.size());
        for (size_t i = 0; i < kept.size(); ++i) run[i] = (int)i;
        TopTools_IndexedDataMapOfShapeListOfShape e2f;
        TopTools_IndexedMapOfShape at;
        for (const TopoDS_Shape& k : kept) { at.Add(k); TopExp::MapShapesAndAncestors(k, TopAbs_EDGE, TopAbs_FACE, e2f); }
        for (int i = 1; i <= e2f.Extent(); ++i) {
            const int a = run[at.FindIndex(e2f(i).First()) - 1];
            for (TopTools_ListOfShape::Iterator it(e2f(i)); it.More(); it.Next())
                if (const int b = run[at.FindIndex(it.Value()) - 1]; b != a) for (int& r : run) if (r == b) r = a;
        }
        TopoDS_Compound shells;
        bb.MakeCompound(shells);
        int count = 0;
        TopoDS_Shell shell;
        for (size_t first = 0; first < kept.size(); ++first) {
            if (std::find(run.begin(), run.begin() + first, run[first]) != run.begin() + first) continue;
            bb.MakeShell(shell);
            for (size_t i = first; i < kept.size(); ++i) if (run[i] == run[first]) bb.Add(shell, kept[i]);
            shell.Closed(BRep_Tool::IsClosed(shell));
            bb.Add(shells, shell);
            ++count;
        }
        out = count == 1 ? TopoDS_Shape(shell) : TopoDS_Shape(shells);
    }
    std::vector<FaceRec> outNames;
    std::vector<std::pair<std::tuple<double, double, double>, size_t>> fromPart;
    for (const TopoDS_Face& face : shapeFaces(out))
        for (const FaceRec& r : pieceNames)
            if (r.face.IsSame(face)) {
                if (r.root.rfind(f.id + "/new", 0) == 0) {
                    gp_XYZ c(0, 0, 0);
                    int n = 0;
                    for (TopExp_Explorer v(face, TopAbs_VERTEX); v.More(); v.Next(), ++n) c += BRep_Tool::Pnt(TopoDS::Vertex(v.Current())).XYZ();
                    if (n) c /= n;
                    fromPart.push_back({{std::round(c.X() * 1e6), std::round(c.Y() * 1e6), std::round(c.Z() * 1e6)}, outNames.size()});
                }
                outNames.push_back(r);
                break;
            }
    std::sort(fromPart.begin(), fromPart.end());
    int k = 1;
    for (auto& [at, i] : fromPart) {
        const std::string root = f.id + "/" + suffix;
        outNames[i].root = root;
        outNames[i].id = fromPart.size() > 1 ? root + "/s" + std::to_string(k++) : root;
        outNames[i].feature = f.id;
    }
    prim = out;
    named = outNames;
    return {};
}

// Trims a long extrude back to what it goes up to (extrudeEnd): the picked faces, then the whole surface bodies they
// belong to where those don't cover the profile, then a flat face carried on past its edges. "next" when none does.
static const char* const kCarriedOn = ": part of its profile reaches past the edge of the face it goes up to, so it stops on that face's plane, carried on.";
static std::string stopAtTarget(const Feature& f, const Feature& effective, const Sketch& sk, double s, TopoDS_Shape& prim,
                                std::vector<FaceRec>& named, const EndTarget& target, std::vector<Issue>& issues) {
    if (f.endType == Feature::EndUpToBody && !f.surface && TopExp_Explorer(target.shape, TopAbs_SOLID).More())
        return trimToNext(f, effective, sk, s, prim, named, target.shape, issues, "end");
    std::string err = trimToSurface(f, effective, sk, s, prim, named, target.shape, issues);
    if (!err.empty() && !target.wide.IsNull()) err = trimToSurface(f, effective, sk, s, prim, named, target.wide, issues);
    if (!err.empty() && !target.extended.IsNull()) {
        err = trimToSurface(f, effective, sk, s, prim, named, target.extended, issues);
        if (err.empty()) issues.push_back({Issue::Info, f.id + kCarriedOn});
    }
    return err;
}

static std::string tiltFaces(const std::string& id, double degrees, const gp_Pln& neutral, const gp_Dir& pull, const std::vector<std::string>& roots,
                             TopoDS_Shape& shape, std::vector<FaceRec>& faces, std::vector<Issue>& issues);
// The Draft feature: finds its neutral plane, then tiltFaces.
std::string applyDraft(const Feature& f, double s, TopoDS_Shape& shape, std::vector<FaceRec>& faces, const std::vector<RefPlane>& planes,
                       const std::vector<RefAxis>& axes, const Part& part, std::vector<Issue>& issues) {
    if (f.planeRefs.empty()) { issues.push_back({Issue::Warn, f.id + ": choose a neutral plane."}); return {}; }
    if (f.draftFaces.empty()) { issues.push_back({Issue::Warn, f.id + ": choose faces to draft."}); return {}; }
    Feature probe;
    probe.id = f.id;
    probe.planeRefs = {f.planeRefs[0]};
    probe.c = 0; // a plane feature's offset; a Feature starts with 1
    RefPlane plane;
    std::string why;
    if (!computePlane(probe, shape, faces, planes, s, plane, &why, &axes, &part)) {
        issues.push_back({Issue::Warn, f.id + ": " + (why.empty() ? std::string("its neutral plane can't be found.") : why)});
        return {};
    }
    const_cast<Feature&>(f).planeRefs[0] = probe.planeRefs[0]; // keeps the hint computePlane updated
    const gp_XYZ x(plane.x[0], plane.x[1], plane.x[2]), y(plane.y[0], plane.y[1], plane.y[2]);
    gp_XYZ n = x.Crossed(y);
    if (n.Modulus() < 1e-12) return f.id + ": its neutral plane has no direction.";
    if (f.flipNormal) n.Reverse();
    const gp_Dir pull(n);
    return tiltFaces(f.id, f.a, gp_Pln(gp_Pnt(plane.origin[0] * s, plane.origin[1] * s, plane.origin[2] * s), pull), pull, f.draftFaces, shape, faces, issues);
}
// Draft, as SolidWorks' neutral plane draft: each chosen face tilts by the angle about where it crosses the neutral
// plane, and a positive angle takes material away on the side the pull direction points to, so the part narrows that
// way. Faces keep their names and feature (only their surface changes), so their meshing settings carry over.
// A face that's gone or can't be drafted only warns, like a blend's missing edge; a kernel failure rejects the step.
// Shared by the Draft feature and an extrude's own draft.
static std::string tiltFaces(const std::string& id, double degrees, const gp_Pln& neutral, const gp_Dir& pull, const std::vector<std::string>& roots,
                             TopoDS_Shape& shape, std::vector<FaceRec>& faces, std::vector<Issue>& issues) {
    if (std::abs(degrees) >= 89.9) return id + ": the draft angle must be under 90 degrees.";
    if (std::abs(degrees) < 1e-9) return {};
    const double angle = degrees * kPi / 180;
    // The faces it can draft. The kernel's positive angle narrows toward the pull, as SolidWorks' does; each face's lean is
    // still checked after the build, and one that went the other way is redone with the sign flipped.
    std::vector<size_t> chosen;
    for (const std::string& root : roots) {
        int found = 0;
        for (size_t i = 0; i < faces.size(); ++i) {
            const FaceRec& r = faces[i];
            if (r.root != root) continue;
            ++found;
            BRepAdaptor_Surface surf(r.face, false);
            const GeomAbs_SurfaceType t = surf.GetType();
            if (t != GeomAbs_Plane && t != GeomAbs_Cylinder && t != GeomAbs_Cone) {
                issues.push_back({Issue::Warn, id + ": face " + r.id + " isn't flat, cylindrical or conical, so it can't be drafted."});
                continue;
            }
            if (t == GeomAbs_Plane && std::abs(surf.Plane().Axis().Direction().Dot(pull)) > 1 - 1e-9) {
                issues.push_back({Issue::Warn, id + ": face " + r.id + " is parallel to the neutral plane, so it can't be drafted."});
                continue;
            }
            chosen.push_back(i);
        }
        if (!found) issues.push_back({Issue::Warn, id + ": face " + root + " no longer exists, so it isn't drafted. The reference is kept."});
    }
    if (chosen.empty()) return {};
    // The outward normal in the middle of a face: a drafted face leans its normal toward the pull when the part narrows that way.
    auto lean = [&](const TopoDS_Shape& face) {
        const TopoDS_Face fc = TopoDS::Face(face);
        double u, v;
        uvCenter(fc, u, v);
        BRepAdaptor_Surface sf(fc);
        gp_Pnt p;
        gp_Vec du, dv;
        sf.D1(u, v, p, du, dv);
        gp_Vec nrm = du.Crossed(dv);
        if (fc.Orientation() == TopAbs_REVERSED) nrm.Reverse();
        return nrm.Magnitude() < 1e-12 ? 0.0 : nrm.Normalized().Dot(gp_Vec(pull));
    };
    std::vector<double> sign(chosen.size(), 1.0);
    std::unique_ptr<BRepOffsetAPI_DraftAngle> mk;
    for (int attempt = 0; attempt < 2; ++attempt) {
        mk = std::make_unique<BRepOffsetAPI_DraftAngle>(shape);
        std::vector<bool> added(chosen.size(), false);
        int count = 0;
        for (size_t k = 0; k < chosen.size(); ++k) {
            const FaceRec& r = faces[chosen[k]];
            mk->Add(r.face, pull, sign[k] * angle, neutral);
            if (!mk->AddDone()) {
                mk->Remove(r.face);
                if (attempt == 0) issues.push_back({Issue::Warn, id + ": face " + r.id + " can't be drafted from this neutral plane (does the plane cross it?)."});
                continue;
            }
            added[k] = true;
            ++count;
        }
        if (!count) return {};
        mk->Build();
        if (!mk->IsDone() || !isValid(mk->Shape())) return id + ": draft failed (angle too large, or the tilted faces no longer meet their neighbours?).";
        bool flipped = false;
        const std::vector<TopoDS_Face> inResult = shapeFaces(mk->Shape());
        for (size_t k = 0; k < chosen.size(); ++k) {
            if (!added[k]) continue;
            // ModifiedShape can lose the orientation a face has in its solid, which decides its normal: take the solid's own.
            TopoDS_Shape image = mk->ModifiedShape(faces[chosen[k]].face);
            if (image.IsNull() || image.ShapeType() != TopAbs_FACE) continue;
            for (const TopoDS_Face& face : inResult) if (face.IsSame(image)) { image = face; break; }
            const double now = lean(image) - lean(faces[chosen[k]].face);
            if (now * degrees < 0) { sign[k] = -sign[k]; flipped = true; }
        }
        if (!flipped) break;
        if (attempt == 1) return id + ": the draft couldn't be made to lean the chosen way.";
    }
    BRepOffsetAPI_DraftAngle& done = *mk;
    // A draft never splits or adds faces, but its Modified() history doesn't map them, so each face is followed by ModifiedShape.
    std::vector<FaceRec> out;
    const std::vector<TopoDS_Face> result = shapeFaces(done.Shape());
    std::vector<bool> taken(result.size(), false);
    for (const FaceRec& r : faces) {
        const TopoDS_Shape image = done.ModifiedShape(r.face);
        for (size_t i = 0; i < result.size(); ++i)
            if (!taken[i] && !image.IsNull() && result[i].IsSame(image)) { taken[i] = true; out.push_back({result[i], r.id, r.root, r.feature}); break; }
    }
    std::vector<TopoDS_Face> fresh;
    for (size_t i = 0; i < result.size(); ++i) if (!taken[i]) fresh.push_back(result[i]);
    int k = 1;
    for (size_t i : byPosition(fresh)) { const std::string name = id + "/new" + std::to_string(k++); out.push_back({fresh[i], name, name, id}); }
    faces = out;
    shape = done.Shape();
    return {};
}

} // namespace

std::vector<size_t> facesByPosition(const std::vector<TopoDS_Face>& faces) { return byPosition(faces); }

// A pattern or mirror of point features only: it needs no body, and makes none. Its targets come before it in the history.
bool repeatsOnlyPoints(const Part& part, const Feature& f) {
    if (!isRepeatKind(f.kind) || !f.patternBodies.empty() || !f.patternFaces.empty() || f.patternTargets.empty()) return false;
    for (const std::string& id : f.patternTargets) {
        const Feature* t = nullptr;
        for (const Feature& k : part.features) { if (k.id == f.id) break; if (k.id == id) { t = &k; break; } }
        if (!t || !(t->kind == Kind::Point || repeatsOnlyPoints(part, *t))) return false;
    }
    return true;
}
// Surface bodies set aside while a solid feature runs, and put back when it's done (also on an early continue), so
// booleans, blends and drafts only ever see solids.
struct SheetsAside {
    TopoDS_Shape& shape;
    std::vector<FaceRec>& faces;
    TopoDS_Shape sheets;
    std::vector<FaceRec> sheetFaces;
    SheetsAside(TopoDS_Shape& s, std::vector<FaceRec>& f) : shape(s), faces(f) {
        TopoDS_Shape solids;
        std::vector<FaceRec> solidFaces;
        splitBodies(shape, faces, solids, solidFaces, sheets, sheetFaces);
        if (!sheets.IsNull()) { shape = solids; faces = solidFaces; }
    }
    ~SheetsAside() { if (!sheets.IsNull()) joinBodies(shape, faces, shape, faces, sheets, sheetFaces); }
};

bool fuseNamed(const std::vector<TopoDS_Shape>& shapes, const std::vector<std::vector<FaceRec>>& names, const std::string& id,
               TopoDS_Shape& out, std::vector<FaceRec>& faces) {
    if (shapes.empty()) return false;
    std::vector<Issue> issues;
    out = shapes[0];
    faces = names[0];
    if (shapes.size() > 1) {
        // All at once: much faster than one by one.
        bool done = false;
        for (double fuzzy : {0.0, 1e-5}) {
            BRepAlgoAPI_Fuse algo;
            TopTools_ListOfShape args, tools;
            args.Append(shapes[0]);
            for (size_t i = 1; i < shapes.size(); ++i) tools.Append(shapes[i]);
            algo.SetArguments(args);
            algo.SetTools(tools);
            if (fuzzy > 0) algo.SetFuzzyValue(fuzzy);
            algo.SetNonDestructive(true); // as in runBoolean
            algo.SetRunParallel(true); // a thin wall in 16 pieces: 1.4 s down to 0.46 s
            algo.SetUseOBB(true);
            algo.Build();
            if (!algo.IsDone() || algo.HasErrors() || !isValid(algo.Shape())) continue;
            std::vector<FaceRec> all;
            for (const auto& n : names) all.insert(all.end(), n.begin(), n.end());
            faces = carryNames(algo, algo.Shape(), all, id, issues);
            out = algo.Shape();
            done = true;
            break;
        }
        // The batch can fail where each piece merges fine on its own (many pieces meeting near one line, as in a thin
        // wall folded past an arc's center): one at a time then.
        for (size_t i = 1; !done && i < shapes.size(); ++i) {
            BRepAlgoAPI_Fuse algo;
            TopTools_ListOfShape args, tools;
            args.Append(out);
            tools.Append(shapes[i]);
            algo.SetArguments(args);
            algo.SetTools(tools);
            algo.SetNonDestructive(true);
            algo.SetRunParallel(true);
            algo.SetUseOBB(true);
            algo.Build();
            if (!algo.IsDone() || algo.HasErrors() || !isValid(algo.Shape())) return false;
            std::vector<FaceRec> all = faces;
            all.insert(all.end(), names[i].begin(), names[i].end());
            faces = carryNames(algo, algo.Shape(), all, id, issues);
            out = algo.Shape();
            if (i + 1 == shapes.size()) done = true;
        }
        if (!done) return false;
    }
    ShapeUpgrade_UnifySameDomain unify(out, true, true, false);
    unify.Build();
    if (isValid(unify.Shape())) {
        UnifyHistory h{unify.History()};
        faces = carryNames(h, unify.Shape(), faces, id, issues);
        out = unify.Shape();
    }
    // Pieces named alike that stayed apart: numbered, as split faces are.
    std::map<std::string, int> count, next;
    for (const FaceRec& r : faces) ++count[r.root];
    for (FaceRec& r : faces)
        if (count[r.root] > 1) r.id = r.root + "/s" + std::to_string(++next[r.root]);
    return true;
}

std::string edgeKey(const std::string& a, const std::string& b) { return a < b ? a + " | " + b : b + " | " + a; }

const Feature* findFeature(const Part& part, const std::string& id) {
    for (const auto& f : part.features) if (f.id == id) return &f;
    return nullptr;
}

// A body on its own, with the faces it holds, and what came of cutting it.
struct OneBody {
    TopoDS_Shape shape;
    std::vector<FaceRec> faces;
    std::vector<Issue> notes;
    bool ok = true;
    bool holds(const std::vector<std::string>& features) const {
        return std::any_of(faces.begin(), faces.end(), [&](const FaceRec& r) { return std::find(features.begin(), features.end(), r.feature) != features.end(); });
    }
};
static std::vector<OneBody> bodiesOf(const TopoDS_Shape& shape, const std::vector<FaceRec>& faces) {
    std::vector<OneBody> out;
    for (TopExp_Explorer e(shape, TopAbs_SOLID); e.More(); e.Next()) {
        TopTools_IndexedMapOfShape mine;
        TopExp::MapShapes(e.Current(), TopAbs_FACE, mine);
        out.push_back({e.Current()});
        for (const FaceRec& r : faces) if (mine.Contains(r.face)) out.back().faces.push_back(r);
    }
    return out;
}
static void putTogether(const std::vector<OneBody>& bodies, TopoDS_Shape& shape, std::vector<FaceRec>& faces) {
    BRep_Builder builder;
    TopoDS_Compound together;
    builder.MakeCompound(together);
    faces.clear();
    for (const OneBody& body : bodies) {
        builder.Add(together, body.shape);
        faces.insert(faces.end(), body.faces.begin(), body.faces.end());
    }
    shape = together;
}

// A cut goes through each separate body on its own, because the kernel can fail on a compound with a tool touching
// several. With `only` set, it leaves alone any body without a face from those features.
static bool cutEachBody(TopoDS_Shape& shape, std::vector<FaceRec>& faces, const std::vector<TopoDS_Shape>& tool, const std::vector<FaceRec>& toolFaces,
                        const std::string& id, const std::vector<std::string>& only, std::vector<Issue>& issues) {
    // On a part in 13 bodies, that was 13 booleans for every cut, one after another: they now run side by side. Skipping
    // the bodies the tool can't reach was tried: it saved little, and changed their mesh, since a body through the kernel
    // comes back re-parameterized, so every body still goes through, as before.
    std::vector<OneBody> bodies = bodiesOf(shape, faces);
    if (bodies.size() < 2 && only.empty()) return applyBoolean<BRepAlgoAPI_Cut>(shape, faces, tool, toolFaces, id, issues);
    // The bodies it reaches are cut side by side, each with its own copy of the tool, whose faces keep their names.
    std::vector<OneBody*> todo;
    for (OneBody& body : bodies) if (only.empty() || body.holds(only)) todo.push_back(&body);
    auto cutOne = [&](OneBody& body) {
        // The bodies share the tool: booleans are non-destructive, so they only read it. A copy for each was tried and
        // broke a batched pattern's tools (a copy's history loses faces' orientation, as BRepBuilderAPI_Transform does).
        try { body.ok = applyBoolean<BRepAlgoAPI_Cut>(body.shape, body.faces, tool, toolFaces, id, body.notes); }
        catch (...) { if (todo.size() <= 1) throw; body.ok = false; } // alone, a kernel error is reported as it always was
    };
    if (!sideBySide(todo.size(), [&](size_t k) { cutOne(*todo[k]); })) return false;
    for (const OneBody& body : bodies) {
        if (!body.ok) return false;
        issues.insert(issues.end(), body.notes.begin(), body.notes.end());
    }
    putTogether(bodies, shape, faces);
    return true;
}
static bool cutEachBody(TopoDS_Shape& shape, std::vector<FaceRec>& faces, const TopoDS_Shape& tool, const std::vector<FaceRec>& toolFaces,
                        const std::string& id, const std::vector<std::string>& only, std::vector<Issue>& issues) {
    return cutEachBody(shape, faces, std::vector<TopoDS_Shape>{tool}, toolFaces, id, only, issues);
}

// Merges a solid with the bodies holding a face of the features in `only`, leaving the others as they are, even where
// it touches them.
bool fuseWith(TopoDS_Shape& shape, std::vector<FaceRec>& faces, const TopoDS_Shape& tool, const std::vector<FaceRec>& toolFaces,
              const std::string& id, const std::vector<std::string>& only, std::vector<Issue>& issues) {
    if (only.empty()) return applyBoolean<BRepAlgoAPI_Fuse>(shape, faces, tool, toolFaces, id, issues);
    BRep_Builder builder;
    TopoDS_Compound chosen, rest;
    builder.MakeCompound(chosen); builder.MakeCompound(rest);
    std::vector<FaceRec> chosenFaces, restFaces;
    TopoDS_Shape one;
    int picked = 0, left = 0;
    for (TopExp_Explorer e(shape, TopAbs_SOLID); e.More(); e.Next()) {
        TopTools_IndexedMapOfShape mine;
        TopExp::MapShapes(e.Current(), TopAbs_FACE, mine);
        std::vector<FaceRec> own;
        bool wanted = false;
        for (const FaceRec& r : faces) if (mine.Contains(r.face)) { own.push_back(r); wanted = wanted || std::find(only.begin(), only.end(), r.feature) != only.end(); }
        builder.Add(wanted ? chosen : rest, e.Current());
        std::vector<FaceRec>& to = wanted ? chosenFaces : restFaces;
        to.insert(to.end(), own.begin(), own.end());
        if (wanted) one = e.Current();
        ++(wanted ? picked : left);
    }
    TopoDS_Shape merged = picked == 1 ? one : TopoDS_Shape(chosen);
    if (!picked) { merged = tool; chosenFaces = toolFaces; issues.push_back({Issue::Warn, id + ": none of the bodies it merges with are left, so it's a body of its own."}); }
    else if (!applyBoolean<BRepAlgoAPI_Fuse>(merged, chosenFaces, tool, toolFaces, id, issues)) return false;
    if (!left) { shape = merged; faces = chosenFaces; return true; }
    if (merged.ShapeType() == TopAbs_COMPOUND) for (TopExp_Explorer e(merged, TopAbs_SOLID); e.More(); e.Next()) builder.Add(rest, e.Current());
    else builder.Add(rest, merged);
    restFaces.insert(restFaces.end(), chosenFaces.begin(), chosenFaces.end());
    shape = rest;
    faces = restFaces;
    return true;
}

static void addSeparateBody(TopoDS_Shape& shape, std::vector<FaceRec>& faces, const TopoDS_Shape& body, const std::vector<FaceRec>& named);
// An extrude with a second side: Mid plane and Through all both ways already go both ways.
static bool hasSide2(const Feature& f) {
    return f.kind == Kind::Extrude && (endMirrors(f) || (f.side2 && f.endType != Feature::EndMidPlane && f.endType != Feature::EndThroughBoth));
}
// Its second side as an extrude of its own, going the other way from the same start: its own settings, or the first's mirrored.
static Feature secondSide(const Feature& f) {
    Feature o = f;
    o.side2 = false;
    if (endMirrors(f)) { o.mirrorEnd = false; o.endMirrored = true; o.c = -f.c; return o; }
    o.endType = f.end2Type; o.planeRefs = f.planeRefs2; o.endOffset = f.endOffset2;
    o.draftOn = f.draft2On; o.draftAngle = f.draftAngle2;
    o.c = f.c < 0 ? std::abs(f.c2) : -std::abs(f.c2);
    return o;
}
// One extrude from the second side's end to the first's. Both the same way: the longer one covers them.
static void spanSides(Feature& one, const Feature& two, double startShift) {
    if (two.c * one.c < 0) { one.startOffset = startShift + two.c; one.c -= two.c; }
    else if (std::abs(two.c) > std::abs(one.c)) one.c = two.c;
}
// Two flat ends and no draft: one extrude from the second end to the first, so its walls are whole. `one` has been
// through extrudeEnd; `f` is the feature before it; `firstFlat`: its end came out flat, whatever its kind. False when the sides have to be built apart.
static bool joinFlatSides(Feature& one, const Feature& f, const Sketch& sk, Build& b, double s, double startShift, bool firstFlat) {
    auto flat = [](int end) { return end == Feature::EndDistance || end == Feature::EndThrough || end == Feature::EndReference; };
    Feature two = secondSide(f);
    if (two.endMirrored ? !firstFlat : !flat(f.endType) || !flat(two.endType)) return false;
    if (f.draftOn || two.draftOn) return false;
    two.startOffset = startShift;
    extrudeEnd(two, sk, b.shape, b.faces, b.planes, s, b.issues);
    spanSides(one, two, startShift);
    return true;
}

// Parts a shape's solids into the ones `wanted` takes, as `chosen`, and the rest, with their faces.
static void partBodies(const TopoDS_Shape& shape, const std::vector<FaceRec>& faces, const std::function<bool(const TopoDS_Shape&, const std::vector<FaceRec>&)>& wanted,
                       std::vector<TopoDS_Shape>& chosen, std::vector<FaceRec>& chosenFaces, TopoDS_Shape& rest, std::vector<FaceRec>& restFaces) {
    for (TopExp_Explorer e(shape, TopAbs_SOLID); e.More(); e.Next()) {
        TopTools_IndexedMapOfShape mine;
        TopExp::MapShapes(e.Current(), TopAbs_FACE, mine);
        std::vector<FaceRec> own;
        for (const FaceRec& r : faces) if (mine.Contains(r.face)) own.push_back(r);
        if (wanted(e.Current(), own)) { chosen.push_back(e.Current()); chosenFaces.insert(chosenFaces.end(), own.begin(), own.end()); }
        else addSeparateBody(rest, restFaces, e.Current(), own);
    }
}
static std::function<bool(const TopoDS_Shape&, const std::vector<FaceRec>&)> madeBy(const std::vector<std::string>& only) {
    return [&only](const TopoDS_Shape&, const std::vector<FaceRec>& own) {
        for (const FaceRec& r : own) if (std::find(only.begin(), only.end(), r.feature) != only.end()) return true;
        return only.empty();
    };
}
// Keeps what each chosen body shares with the tool. The others go, unless the scope leaves them: bodies not chosen, and
// with scopeTouched, bodies it doesn't reach.
static bool intersectBodies(TopoDS_Shape& shape, std::vector<FaceRec>& faces, const TopoDS_Shape& tool, const std::vector<FaceRec>& toolFaces, const Feature& f, std::vector<Issue>& issues) {
    if (f.cutBodies.empty() && !f.scopeTouched) return applyBoolean<BRepAlgoAPI_Common>(shape, faces, tool, toolFaces, f.id, issues);
    std::vector<TopoDS_Shape> chosen;
    std::vector<FaceRec> chosenFaces, restFaces;
    TopoDS_Shape rest;
    partBodies(shape, faces, madeBy(f.cutBodies), chosen, chosenFaces, rest, restFaces);
    for (const TopoDS_Shape& body : chosen) {
        TopTools_IndexedMapOfShape mine;
        TopExp::MapShapes(body, TopAbs_FACE, mine);
        std::vector<FaceRec> own;
        for (const FaceRec& r : chosenFaces) if (mine.Contains(r.face)) own.push_back(r);
        TopoDS_Shape kept = body;
        std::vector<FaceRec> keptFaces = own;
        if (!applyBoolean<BRepAlgoAPI_Common>(kept, keptFaces, tool, toolFaces, f.id, issues)) return false;
        const bool met = TopExp_Explorer(kept, TopAbs_SOLID).More();
        if (met) addSeparateBody(rest, restFaces, kept, keptFaces);
        else if (f.cutBodies.empty()) addSeparateBody(rest, restFaces, body, own);
    }
    if (rest.IsNull()) { BRep_Builder builder; TopoDS_Compound none; builder.MakeCompound(none); rest = none; }
    shape = rest;
    faces = restFaces;
    return true;
}
// What only one of the two fills: the bodies without the tool, and the tool without the bodies, side by side.
static bool excludeBodies(TopoDS_Shape& shape, std::vector<FaceRec>& faces, const TopoDS_Shape& tool, const std::vector<FaceRec>& toolFaces, const Feature& f, std::vector<Issue>& issues) {
    std::vector<TopoDS_Shape> chosen;
    std::vector<FaceRec> chosenFaces, restFaces, otherFaces = toolFaces;
    TopoDS_Shape rest, other = tool;
    partBodies(shape, faces, madeBy(f.cutBodies), chosen, chosenFaces, rest, restFaces);
    if (!cutEachBody(shape, faces, tool, toolFaces, f.id, f.cutBodies, issues)) return false;
    if (!chosen.empty() && !applyBoolean<BRepAlgoAPI_Cut>(other, otherFaces, chosen, chosenFaces, f.id, issues)) return false;
    if (TopExp_Explorer(other, TopAbs_SOLID).More()) addSeparateBody(shape, faces, other, otherFaces);
    return true;
}

// Keeps both as they are, side by side in one shape, so neither is cut or joined where they touch.
static void addSeparateBody(TopoDS_Shape& shape, std::vector<FaceRec>& faces, const TopoDS_Shape& body, const std::vector<FaceRec>& named) {
    if (shape.IsNull()) { shape = body; faces.insert(faces.end(), named.begin(), named.end()); return; } // the first body, or the first solid beside surfaces
    BRep_Builder builder;
    TopoDS_Compound together;
    builder.MakeCompound(together);
    builder.Add(together, shape);
    builder.Add(together, body);
    shape = together;
    faces.insert(faces.end(), named.begin(), named.end());
}

// What a pattern or mirror repeats for the single faces picked. `solids` and `sheets` are the part's bodies.
struct FacesRepeated { TopoDS_Shape shape; std::vector<FaceRec> faces; Op op; bool sheet; };
static std::vector<FacesRepeated> facesToRepeat(const Feature& f, const TopoDS_Shape& solids, const std::vector<FaceRec>& solidFaces, const TopoDS_Shape& sheets, const std::vector<FaceRec>& sheetFaces, std::vector<Issue>& issues) {
    std::vector<FacesRepeated> out;
    const std::set<std::string> roots(f.patternFaces.begin(), f.patternFaces.end());
    std::set<std::string> seen;
    auto split = [&](const TopoDS_Shape& body, const std::vector<FaceRec>& from, std::vector<FaceRec>& own, std::vector<FaceRec>& picked, std::vector<FaceRec>& rest) {
        TopTools_IndexedMapOfShape on;
        TopExp::MapShapes(body, TopAbs_FACE, on);
        for (const FaceRec& r : from) {
            if (!on.Contains(r.face)) continue;
            own.push_back(r);
            (roots.count(r.root) ? picked : rest).push_back(r);
            if (roots.count(r.root)) seen.insert(r.root);
        }
    };
    // Faces as surfaces: those that share edges stay one surface body.
    auto asSurfaces = [&](std::vector<FaceRec> left) {
        while (!left.empty()) {
            FacesRepeated one{TopoDS_Shape(), {left.front()}, Op::NewBody, true};
            left.erase(left.begin());
            TopTools_IndexedMapOfShape edges;
            TopExp::MapShapes(one.faces.front().face, TopAbs_EDGE, edges);
            for (bool grew = true; grew;) {
                grew = false;
                for (auto it = left.begin(); it != left.end();) {
                    bool touches = false;
                    for (TopExp_Explorer e(it->face, TopAbs_EDGE); e.More() && !touches; e.Next()) touches = edges.Contains(e.Current());
                    if (!touches) { ++it; continue; }
                    TopExp::MapShapes(it->face, TopAbs_EDGE, edges);
                    one.faces.push_back(*it);
                    it = left.erase(it);
                    grew = true;
                }
            }
            BRep_Builder builder;
            TopoDS_Shell shell;
            builder.MakeShell(shell);
            for (const FaceRec& r : one.faces) builder.Add(shell, r.face);
            shell.Closed(BRep_Tool::IsClosed(shell));
            one.shape = shell;
            out.push_back(std::move(one));
        }
    };
    // The boss or hole the faces make: the body without them, its faces around grown over the gap as Delete Face does,
    // against the body itself. What the body has more is a boss to add, what it has less a hole to cut.
    auto asSolid = [&](const TopoDS_Shape& body, const std::vector<FaceRec>& own, const std::vector<FaceRec>& picked, const std::vector<FaceRec>& rest) {
        if (rest.empty()) { out.push_back({body, own, Op::Union, false}); return true; } // the whole body
        try {
            BRepAlgoAPI_Defeaturing df;
            df.SetShape(body);
            for (const FaceRec& r : picked) df.AddFaceToRemove(r.face);
            df.SetRunParallel(true);
            df.SetToFillHistory(true);
            df.Build();
            if (!df.IsDone() || df.HasErrors() || df.Shape().IsNull() || !isValid(df.Shape())) return false;
            for (const FaceRec& r : picked) if (!df.IsDeleted(r.face)) return false; // one it couldn't take away
            std::vector<Issue> unsaid; // names lost on the way there aren't lost from the part
            const std::vector<FaceRec> healed = carryNames(df, df.Shape(), rest, f.id, unsaid);
            std::vector<FacesRepeated> found;
            for (const bool boss : {true, false}) {
                TopoDS_Shape shape = boss ? body : df.Shape();
                std::vector<FaceRec> names = boss ? own : healed;
                if (!applyBoolean<BRepAlgoAPI_Cut>(shape, names, boss ? df.Shape() : body, boss ? healed : own, f.id, unsaid)) return false;
                if (TopExp_Explorer(shape, TopAbs_SOLID).More()) found.push_back({shape, names, boss ? Op::Union : Op::Cut, false});
            }
            out.insert(out.end(), found.begin(), found.end());
            return !found.empty();
        } catch (const Standard_Failure&) { return false; }
    };
    for (TopExp_Explorer e(solids, TopAbs_SOLID); e.More(); e.Next()) {
        std::vector<FaceRec> own, picked, rest;
        split(e.Current(), solidFaces, own, picked, rest);
        if (picked.empty() || (f.op != Op::NewBody && asSolid(e.Current(), own, picked, rest))) continue;
        if (f.op != Op::NewBody) issues.push_back({Issue::Info, f.id + ": the faces picked on a solid don't make a boss or a hole on their own, so they're repeated as surfaces."});
        asSurfaces(picked);
    }
    std::vector<FaceRec> own, picked, rest;
    if (!sheets.IsNull()) split(sheets, sheetFaces, own, picked, rest);
    asSurfaces(picked);
    for (const std::string& root : f.patternFaces)
        if (!seen.count(root)) issues.push_back({Issue::Warn, f.id + ": face " + root + " isn't there at this point in the history."});
    return out;
}

// A pattern's copies that are cuts and bodies of their own, in the order they go in. None ever joins another, so each body
// goes through the cuts that come after it by itself, all side by side: the same booleans on it as copy by copy. On the
// user's tube, 12 copies of a boss with its holes were cut one after another. False, with nothing changed, where a cut fails.
struct CopyStep { const TopoDS_Shape& shape; const std::vector<FaceRec>& faces; bool cut; std::vector<std::string> only; };
static bool cutInTurn(TopoDS_Shape& shape, std::vector<FaceRec>& faces, const std::vector<CopyStep>& steps, const std::string& id, std::vector<Issue>& issues) {
    size_t end = steps.size(); // past the last cut
    while (end && !steps[end - 1].cut) --end;
    struct Turn { size_t from; std::vector<OneBody> bodies; std::vector<std::vector<Issue>> notes; bool ok = true; }; // one body, then what the cuts leave of it
    std::vector<Turn> turns;
    auto add = [&](const TopoDS_Shape& s, const std::vector<FaceRec>& own, size_t from) { for (OneBody& body : bodiesOf(s, own)) turns.push_back({from, {std::move(body)}, std::vector<std::vector<Issue>>(end)}); };
    add(shape, faces, 0);
    for (size_t k = 0; k < end; ++k) {
        if (!steps[k].cut) add(steps[k].shape, steps[k].faces, k + 1);
        else if (turns.size() < 2) return false; // one body alone is cut as the whole shape it is
    }
    if (!end) return false;
    if (!sideBySide(turns.size(), [&](size_t i) {
            Turn& turn = turns[i];
            for (size_t k = turn.from; k < end && turn.ok; ++k) {
                if (!steps[k].cut) continue;
                std::vector<OneBody> left;
                for (const OneBody& whole : turn.bodies) for (OneBody& body : bodiesOf(whole.shape, whole.faces)) left.push_back(std::move(body));
                for (OneBody& body : left) if (steps[k].only.empty() || body.holds(steps[k].only)) {
                    try { turn.ok = turn.ok && applyBoolean<BRepAlgoAPI_Cut>(body.shape, body.faces, {steps[k].shape}, steps[k].faces, id, turn.notes[k]); }
                    catch (...) { turn.ok = false; }
                }
                turn.bodies = std::move(left);
            }
        })) return false;
    for (const Turn& turn : turns) if (!turn.ok) return false;
    for (size_t k = 0; k < end; ++k) for (const Turn& turn : turns) issues.insert(issues.end(), turn.notes[k].begin(), turn.notes[k].end());
    std::vector<OneBody> all;
    for (Turn& turn : turns) for (OneBody& body : turn.bodies) all.push_back(std::move(body));
    putTogether(all, shape, faces);
    for (size_t k = end; k < steps.size(); ++k) addSeparateBody(shape, faces, steps[k].shape, steps[k].faces);
    return true;
}

// A pattern's blends, each made on its own copy, in the order they'd be made one by one. Those on different bodies don't know
// of each other, so each body goes through its own, all side by side, and the names come out in the same order. False, with
// nothing changed, where it isn't sure to come out the same: an edge that isn't there yet or lies on two bodies, two bodies
// with pieces of one face, or a blend that can't be built.
struct BlendStep { const Feature* source; Feature copy; std::vector<gp_XYZ> at; };
static bool blendInTurn(TopoDS_Shape& shape, std::vector<FaceRec>& faces, const std::vector<BlendStep>& steps, double s, std::vector<Issue>& issues) {
    std::vector<OneBody> bodies = bodiesOf(shape, faces);
    if (steps.size() < 2 || bodies.size() < 2) return false;
    Bnd_Box all;
    BRepBndLib::Add(shape, all);
    const double close = std::max(1e-9, 1e-6 * std::sqrt(all.SquareExtent())); // as findBlendEdges looks for them
    std::vector<std::vector<std::pair<TopoDS_Shape, Bnd_Box>>> edges(bodies.size());
    if (!sideBySide(bodies.size(), [&](size_t i) {
            TopTools_IndexedMapOfShape its;
            TopExp::MapShapes(bodies[i].shape, TopAbs_EDGE, its);
            for (int e = 1; e <= its.Extent(); ++e) { Bnd_Box box; BRepBndLib::Add(its(e), box); box.Enlarge(close); edges[i].push_back({its(e), box}); }
        })) return false;
    const int nowhere = -1, unsure = -2;
    std::vector<int> bodyOf(steps.size(), nowhere);
    if (!sideBySide(steps.size(), [&](size_t k) {
            for (const gp_XYZ& p : steps[k].at) {
                const TopoDS_Vertex v = BRepBuilderAPI_MakeVertex(gp_Pnt(p));
                bool found = false;
                for (size_t i = 0; i < bodies.size(); ++i)
                    for (const auto& [e, box] : edges[i]) {
                        if (box.IsOut(gp_Pnt(p))) continue;
                        BRepExtrema_DistShapeShape d(v, e);
                        if (!d.IsDone() || d.Value() >= close) continue;
                        found = true;
                        bodyOf[k] = bodyOf[k] == nowhere || bodyOf[k] == (int)i ? (int)i : unsure;
                        break;
                    }
                if (!found) bodyOf[k] = unsure;
                if (bodyOf[k] == unsure) return;
            }
        })) return false;
    std::map<int, std::vector<size_t>> turnOf;
    for (size_t k = 0; k < steps.size(); ++k) { if (bodyOf[k] < 0) return false; turnOf[bodyOf[k]].push_back(k); }
    std::map<std::string, int> rootOn;
    for (const auto& [i, mine] : turnOf) for (const FaceRec& r : bodies[i].faces) if (rootOn.insert({r.root, i}).first->second != i) return false;

    using Place = std::pair<size_t, size_t>; // in the list of names: first those there were, in their order, then what each blend adds
    using Placed = std::pair<Place, FaceRec>;
    struct Turn { int body; const std::vector<size_t>& steps; std::vector<Placed> named; TopoDS_Shape made; bool ok = false; };
    std::vector<Turn> turns;
    for (const auto& [i, mine] : turnOf) turns.push_back({i, mine});
    std::vector<Placed> were;
    for (const FaceRec& r : faces) were.push_back({{0, were.size()}, r});
    std::vector<std::vector<Issue>> notes(steps.size());
    // The corners of the whole part's box go along: a blend takes what is small from the size of what it's given.
    const double gap = all.GetGap();
    TopoDS_Vertex corner[2];
    BRep_Builder builder;
    builder.MakeVertex(corner[0], all.CornerMin().Translated(gp_Vec(gap, gap, gap)), gap);
    builder.MakeVertex(corner[1], all.CornerMax().Translated(gp_Vec(-gap, -gap, -gap)), gap);
    if (!sideBySide(turns.size(), [&](size_t i) {
            Turn& turn = turns[i];
            std::vector<Placed> list = were;
            turn.made = bodies[turn.body].shape;
            for (const size_t k : turn.steps) {
                const BlendStep& step = steps[k];
                TopoDS_Compound given;
                BRep_Builder().MakeCompound(given);
                for (const TopoDS_Shape& part : {turn.made, TopoDS_Shape(corner[0]), TopoDS_Shape(corner[1])}) BRep_Builder().Add(given, part);
                TopoDS_Shape body = given;
                std::vector<FaceRec> named;
                for (const Placed& p : list) named.push_back(p.second);
                if (!guardedBlend(step.copy, [&] { return blendFeature(step.copy, s, body, named, notes[k], &step.at); }).empty()) return;
                std::vector<Placed> next;
                size_t was = 0;
                for (FaceRec& r : named) {
                    if (r.feature == step.copy.id) { r.feature = step.source->id; next.push_back({{k + 1, next.size()}, r}); continue; } // its side count and seams
                    while (was < list.size() && (list[was].second.root != r.root || list[was].second.feature != r.feature)) ++was;
                    if (was == list.size()) return;
                    next.push_back({list[was].first, r});
                }
                list = std::move(next);
                const std::vector<OneBody> left = bodiesOf(body, {});
                if (left.size() != 1) return;
                turn.made = left[0].shape;
            }
            TopTools_IndexedMapOfShape mine;
            TopExp::MapShapes(turn.made, TopAbs_FACE, mine);
            for (Placed& p : list) if (mine.Contains(p.second.face)) turn.named.push_back(std::move(p));
            turn.ok = true;
        })) return false;
    TopTools_IndexedMapOfShape worked; // the faces those bodies had
    BRepTools_ReShape swap;
    std::vector<Placed> together;
    for (const Turn& turn : turns) {
        if (!turn.ok) return false;
        TopExp::MapShapes(bodies[turn.body].shape, TopAbs_FACE, worked);
        swap.Replace(bodies[turn.body].shape, turn.made);
        together.insert(together.end(), turn.named.begin(), turn.named.end());
    }
    for (const Placed& p : were) if (!worked.Contains(p.second.face)) together.push_back(p);
    std::stable_sort(together.begin(), together.end(), [](const Placed& a, const Placed& b) { return a.first < b.first; });
    shape = swap.Apply(shape);
    faces.clear();
    for (const Placed& p : together) faces.push_back(p.second);
    for (const std::vector<Issue>& said : notes) issues.insert(issues.end(), said.begin(), said.end());
    return true;
}

// Cuts a corner off with a flat face, the same distance along each of its three edges (distance-distance: one each). The kernel's chamfer only takes
// edges, so this cuts away a column over that triangle. It leans out through the corner, and no further than twice that.
static void chamferCorner(const Feature& f, PlaneRef& ref, int number, double scale, TopoDS_Shape& shape, std::vector<FaceRec>& faces, std::vector<Issue>& issues) {
    if (ref.key.rfind(kOnEdgePrefix, 0) == 0) { issues.push_back({Issue::Warn, f.id + ": corner " + std::to_string(number) + " is a spot along a curved edge, not a corner where edges meet, so it can't be chamfered."}); return; }
    TopTools_IndexedDataMapOfShapeListOfShape corners;
    TopExp::MapShapesAndAncestors(shape, TopAbs_VERTEX, TopAbs_EDGE, corners);
    const gp_Pnt hint(ref.hint[0] * scale, ref.hint[1] * scale, ref.hint[2] * scale);
    int best = 0;
    double bestD = 1e300;
    for (int i = 1; i <= corners.Extent(); ++i) {
        double d = BRep_Tool::Pnt(TopoDS::Vertex(corners.FindKey(i))).Distance(hint);
        if (d < bestD) { bestD = d; best = i; }
    }
    if (!best) return;
    const TopoDS_Vertex vertex = TopoDS::Vertex(corners.FindKey(best));
    const gp_Pnt at = BRep_Tool::Pnt(vertex);
    for (int k = 0; k < 3; ++k) ref.hint[k] = at.Coord(k + 1) / scale;
    std::vector<TopoDS_Edge> edges;
    for (TopTools_ListOfShape::Iterator it(corners(best)); it.More(); it.Next()) {
        bool seen = false;
        for (const TopoDS_Edge& e : edges) if (e.IsSame(it.Value())) seen = true;
        if (!seen) edges.push_back(TopoDS::Edge(it.Value()));
    }
    if (edges.size() != 3) { issues.push_back({Issue::Warn, f.id + ": corner " + std::to_string(number) + " has " + std::to_string(edges.size()) + " edges. Only corners where three meet can be chamfered."}); return; }
    gp_Pnt along[3];
    for (int i = 0; i < 3; ++i) {
        BRepAdaptor_Curve c(edges[i]);
        const bool atStart = c.Value(c.FirstParameter()).Distance(at) < c.Value(c.LastParameter()).Distance(at);
        const double from = atStart ? c.FirstParameter() : c.LastParameter();
        const double size = (f.blendType == 1 ? (i == 0 ? f.radius : i == 1 ? f.radius2 : f.radius3) : f.radius) * scale; // distance-distance: one each
        const double length = GCPnts_AbscissaPoint::Length(c);
        if (length < size - Precision::Confusion()) { issues.push_back({Issue::Warn, f.id + ": corner " + std::to_string(number) + " has an edge shorter than the chamfer."}); return; }
        if (length <= size + Precision::Confusion()) { along[i] = c.Value(atStart ? c.LastParameter() : c.FirstParameter()); continue; } // the whole edge: at its other end
        GCPnts_AbscissaPoint step(c, atStart ? size : -size, from);
        if (!step.IsDone()) { issues.push_back({Issue::Warn, f.id + ": corner " + std::to_string(number) + " couldn't be measured along its edges."}); return; }
        along[i] = c.Value(step.Parameter());
    }
    const gp_XYZ middle = (along[0].XYZ() + along[1].XYZ() + along[2].XYZ()) / 3;
    const gp_Vec lean((at.XYZ() - middle) * 2);
    if (lean.Magnitude() < 1e-9) return;
    BRepBuilderAPI_MakePolygon triangle(along[0], along[1], along[2], true);
    BRepBuilderAPI_MakeFace base(triangle.Wire(), true);
    if (!triangle.IsDone() || !base.IsDone()) return;
    BRepPrimAPI_MakePrism column(base.Face(), lean);
    if (!column.IsDone()) return;
    std::vector<FaceRec> named;
    int k = 0;
    for (TopExp_Explorer e(column.Shape(), TopAbs_FACE); e.More(); e.Next()) {
        const std::string id = f.id + "/corner" + std::to_string(number) + "/f" + std::to_string(++k);
        named.push_back({TopoDS::Face(e.Current()), id, id, f.id});
    }
    if (!applyBoolean<BRepAlgoAPI_Cut>(shape, faces, column.Shape(), named, f.id, issues)) issues.push_back({Issue::Warn, f.id + ": corner " + std::to_string(number) + " couldn't be cut."});
}

// A blend has no shape: blendAt holds the middles of the edges it rounded, in meters, so a pattern can redo it on its copies.
struct BuiltShape { TopoDS_Shape shape; std::vector<FaceRec> faces; Op op = Op::Union; bool blend = false; std::vector<gp_XYZ> blendAt; TopoDS_Shape beside; std::vector<FaceRec> besideFaces; }; // beside: a thin wall's surfaces, repeated with it
struct FrameWrite { std::string sketch; double origin[3], x[3], y[3]; }; // a plane feature placing a sketch on it
struct RebuildStep {
    std::string key;
    TopoDS_Shape shape;
    std::vector<FaceRec> faces;
    std::vector<RefPlane> planes;
    std::vector<RefAxis> axes;
    std::vector<RefPoint> points;
    std::vector<Issue> issues;
    std::map<std::string, Build::PatternShown> patterns;
    std::map<std::string, BuiltShape> built;
    std::vector<Feature> features;  // up to this one, as the build left them (references write back into them)
    std::vector<Sketch> sketches;   // the sketches in the key, as the build left them (they follow their faces)
    std::vector<FrameWrite> frames; // every sketch a plane feature up to here placed
    Measured measured;              // of the measurements up to this one
    std::vector<Build::Curve> curves; // and the rest of what later features and the app read off the build
    std::map<std::string, std::array<double, 12>> copyMoves;
    std::map<std::string, std::array<double, 6>> revolveAxes;
    std::map<std::string, std::vector<std::vector<std::array<double, 3>>>> loftRings;
    std::set<std::string> followed; // the sketches brought up to date so far: fewer than those in the key
};

std::mutex& kernelMeshLock() { static std::mutex m; return m; }
bool g_patternsOneByOne = false;

namespace {
// A sketch reference that can't be found any more, said as people see the part: "Sketch6: Point3 and Spline1 lost their
// reference to an open edge of SurfaceSweep1 ...", never its internal key. The key (ids) is what keeps the link; names
// are only worked out here for the message, so renaming anything never breaks a reference.
// What a reference's key points at, as people see the part: "an open edge of SurfaceSweep1", "a point of Sketch3".
std::string refWhatText(const Part& part, const std::string& fullKey) {
    std::string key = fullKey;
    if (key.rfind(kOnEdgePrefix, 0) == 0) key = key.substr(std::strlen(kOnEdgePrefix));
    auto featureCalled = [&](const std::string& id) -> std::string {
        for (const Feature& f : part.features) if (f.id == id) return featureName(part, f);
        return "";
    };
    auto sketchCalled = [&](const std::string& id) -> std::string {
        for (const Sketch& o : part.sketches) if (o.id == id) return sketchName(part, o);
        return "a deleted sketch";
    };
    // The bodies' features an edge key names: each root's first segment that is a feature.
    auto ownersOf = [&](const std::string& k) {
        std::vector<std::string> names;
        size_t at = 0;
        while (at <= k.size()) {
            size_t bar = k.find(" | ", at);
            const std::string root = k.substr(at, bar == std::string::npos ? std::string::npos : bar - at);
            if (root != kOpenEdgeSide) {
                std::string name;
                for (size_t s = 0; s <= root.size() && name.empty();) {
                    const size_t slash = root.find('/', s);
                    name = featureCalled(root.substr(s, slash == std::string::npos ? std::string::npos : slash - s));
                    if (slash == std::string::npos) break;
                    s = slash + 1;
                }
                if (!name.empty() && std::find(names.begin(), names.end(), name) == names.end()) names.push_back(name);
            }
            if (bar == std::string::npos) break;
            at = bar + 3;
        }
        std::string text;
        for (size_t i = 0; i < names.size(); ++i) text += (i ? (i + 1 == names.size() ? " and " : ", ") : "") + names[i];
        return text.empty() ? std::string("a face that's gone") : text;
    };
    std::string what;
    auto after = [&](const char* prefix) { return key.substr(std::strlen(prefix)); };
    if (key.rfind(kSketchPointPrefix, 0) == 0) what = "a point of " + sketchCalled(after(kSketchPointPrefix).substr(0, after(kSketchPointPrefix).find('|')));
    else if (key.rfind(kSketchPiercePrefix, 0) == 0) what = "where a curve of " + sketchCalled(after(kSketchPiercePrefix).substr(0, after(kSketchPiercePrefix).find('|'))) + " crosses this sketch";
    else if (key.rfind(kRefPlanePrefix, 0) == 0) { const std::string id = after(kRefPlanePrefix); const std::string n = featureCalled(id); what = n.empty() ? "a base plane" : n; }
    else if (key.rfind(kRefAxisPrefix, 0) == 0) { const std::string id = after(kRefAxisPrefix); const std::string n = featureCalled(id); what = n.empty() ? "a base axis" : n; }
    else if (key.rfind(kRefPointPrefix, 0) == 0) { const std::string id = after(kRefPointPrefix), n = featureCalled(id.substr(0, id.find('/'))); what = n.empty() ? "a point feature that's gone" : n; }
    else if (key.rfind(kNamedPointPrefix, 0) == 0) what = "the point named " + after(kNamedPointPrefix);
    else if (key.rfind(kOutlinePrefix, 0) == 0) what = "the outline of a face of " + ownersOf(after(kOutlinePrefix));
    else {
        const size_t parts = 1 + [&] { size_t n = 0; for (size_t at = key.find(" | "); at != std::string::npos; at = key.find(" | ", at + 3)) ++n; return n; }();
        what = (key.find(kOpenEdgeSide) != std::string::npos ? "an open edge of " : parts >= 3 ? "a corner of " : "an edge of ") + ownersOf(key);
    }
    return what;
}
std::string lostRefText(const Part& part, const Sketch& sk, const std::string& fullKey) {
    if (fullKey.rfind(kNamedPointPrefix, 0) == 0) {
        double at[3];
        std::string why;
        namedPointAt(fullKey, sk.id, at, &why);
        return sketchName(part, sk) + ": " + why + " What it held stays where it was.";
    }
    const std::string what = refWhatText(part, fullKey);
    // Who used it: the reference item, and the sketch's own points and curves related to it.
    std::vector<std::string> users;
    for (const SkRef& r : sk.refs) {
        if (r.key != fullKey) continue;
        const int mine = r.point ? r.point : r.entity;
        for (const SkConstraint& c : sk.constraints) {
            int other = 0;
            if (c.a == mine) other = c.b; else if (c.b == mine) other = c.a;
            if (!other || skIsRef(sk, other)) continue;
            const std::string n = sketchItemName(sk, other);
            if (std::find(users.begin(), users.end(), n) == users.end()) users.push_back(n);
        }
    }
    std::string who;
    for (size_t i = 0; i < users.size() && i < 4; ++i) who += (i ? (i + 1 == std::min<size_t>(users.size(), 4) ? " and " : ", ") : "") + users[i];
    if (users.size() > 4) who += " and " + std::to_string(users.size() - 4) + " more";
    const std::string name = sketchName(part, sk);
    if (who.empty()) return name + ": its reference to " + what + " isn't there at this point in the history, so it stays where it was.";
    return name + ": " + who + (users.size() > 1 ? " lost their" : " lost its") + " reference to " + what + ": it isn't there at this point in the history, so the reference stays where it was.";
}

// What feature k's result depends on, as text: the scale, features 0..k, and every sketch any of them names, or that
// those sketches name in turn. Ids are found as substrings, so sketch1 also matches in sketch17: that only adds to
// the key, which is the safe side. Sampled equation curves are added, since their samples come from variables.
void cacheKeys(const Part& part, size_t count, std::vector<std::string>& keys, std::vector<std::vector<std::string>>& keySketches) {
    std::string running = "scale " + std::to_string(part.scale) + "\n";
    std::set<std::string> taken;
    std::vector<std::string> list;
    auto sketchText = [](const Sketch& s) {
        Part one;
        one.sketches = {s};
        std::string t = serializeProject(one);
        char buf[32];
        for (const SkEntity& e : s.entities) {
            for (double v : e.eqSamples) { std::snprintf(buf, sizeof buf, " %.17g", v); t += buf; }
            for (double v : e.eqZs) { std::snprintf(buf, sizeof buf, " %.17g", v); t += buf; }
        }
        return t;
    };
    auto takeMentioned = [&](const std::string& text, auto& self) -> void {
        for (const Sketch& s : part.sketches) {
            if (taken.count(s.id) || text.find(s.id) == std::string::npos) continue;
            taken.insert(s.id);
            list.push_back(s.id);
            const std::string t = sketchText(s);
            running += t;
            self(t, self);
        }
    };
    bool byName = false; // something so far is called by name: which points are there then counts too, with their sketches
    size_t searched = 0;
    for (size_t k = 0; k < count; ++k) {
        const Feature& f = part.features[k];
        Part one;
        one.features = {f};
        one.features[0].bakeOnly = false; // changes the game mesh's build (there it's suppressed), not this shape
        std::string t = serializeProject(one);
        if (part.firstCopyOnly == f.id) t += "firstcopyonly\n";
        if (f.kind == Kind::InsertPart) t += "insertfile " + insertedPartKey(part, f) + (part.forGameMesh ? " game\n" : "\n"); // the file's own changes
        if (auto held = part.heldMiddles.find(f.id); held != part.heldMiddles.end()) {
            char buf[100];
            std::snprintf(buf, sizeof buf, "heldmiddle %.17g %.17g %.17g\n", held->second[0], held->second[1], held->second[2]);
            t += buf;
        }
        running += t;
        takeMentioned(t, takeMentioned);
        byName = byName || running.find(kNamedPointPrefix, searched) != std::string::npos;
        searched = running.size();
        if (byName)
            for (const NamedPoint& n : namedPoints(part, nullptr, (int)k, 1)) {
                running += "there " + n.name + " " + n.owner + "\n";
                if (n.item) takeMentioned(n.owner, takeMentioned);
            }
        keys.push_back(running);
        keySketches.push_back(list);
    }
}
} // namespace

// A variable pattern's column set to a value in one of its builds: a variable, a feature's field ("extrude1.depth") or a
// sketch's offset or dimension ("sketch1.d3"), by id or by the name shown. False with why when there's no such field.
static bool setPatternColumn(Part& p, const std::string& column, double value, std::string& why) {
    char text[40];
    std::snprintf(text, sizeof text, "%.17g", value);
    const size_t dot = column.find('.');
    if (dot == std::string::npos) {
        for (Variable& v : p.variables) if (v.name == column) { v.expr = text; return true; }
        why = "there's no variable " + column + "."; return false;
    }
    const std::string owner = column.substr(0, dot), key = column.substr(dot + 1);
    for (Feature& f : p.features) {
        if (f.id != owner && equationName(featureName(p, f)) != equationName(owner)) continue;
        if (key != "sides" && !featureField(f, key)) { why = owner + " has no field " + key + "."; return false; }
        f.exprs[key] = text;
        return true;
    }
    for (Sketch& s : p.sketches) {
        if (s.id != owner && equationName(sketchName(p, s)) != equationName(owner)) continue;
        if (key == "offset") { s.offsetExpr = text; return true; }
        if (key.size() > 1 && key[0] == 'd')
            for (SkConstraint& c : s.constraints) if (std::to_string(c.id) == key.substr(1)) { c.expr = text; return true; }
        why = owner + " has no dimension " + key + "."; return false;
    }
    why = "there's no feature or sketch " + owner + " before this pattern."; return false;
}

// A shape moved, its faces named as before with prefix in front (none: the same names), each face taken from the moved
// shape itself, since ModifiedShape can lose the orientation a face has in its solid.
static void moveNamed(const TopoDS_Shape& body, const std::vector<FaceRec>& own, const gp_Trsf& t, const std::string& prefix, TopoDS_Shape& out, std::vector<FaceRec>& named) {
    BRepBuilderAPI_Transform moved(body, t, true);
    out = moved.Shape();
    std::vector<TopoDS_Shape> movedFaces;
    for (TopExp_Explorer ex(out, TopAbs_FACE); ex.More(); ex.Next()) movedFaces.push_back(ex.Current());
    for (const FaceRec& r : own) {
        const TopoDS_Shape image = moved.ModifiedShape(r.face);
        if (image.IsNull() || image.ShapeType() != TopAbs_FACE) continue;
        TopoDS_Shape oriented = image;
        for (const TopoDS_Shape& face : movedFaces) if (face.IsSame(image)) { oriented = face; break; }
        named.push_back({TopoDS::Face(oriented), prefix + r.id, prefix + r.root, r.feature});
    }
}
// The same closed wire, starting at its point nearest `at`: the edge there is cut in two, and the edges follow on
// from it round the loop.
TopoDS_Wire closedWireFrom(const TopoDS_Wire& wire, const gp_Pnt& at) {
    std::vector<TopoDS_Edge> edges;
    for (BRepTools_WireExplorer e(wire); e.More(); e.Next()) edges.push_back(e.Current());
    if (edges.empty()) return wire;
    size_t best = 0;
    double bestD = 1e300, bestU = 0;
    for (size_t k = 0; k < edges.size(); ++k) {
        double u0, u1;
        Handle(Geom_Curve) g = BRep_Tool::Curve(edges[k], u0, u1);
        GeomAPI_ProjectPointOnCurve onto(at, g, u0, u1);
        if (onto.NbPoints() == 0) continue;
        if (onto.LowerDistance() < bestD) { bestD = onto.LowerDistance(); best = k; bestU = onto.LowerDistanceParameter(); }
    }
    if (bestD == 1e300) return wire;
    double u0, u1;
    Handle(Geom_Curve) g = BRep_Tool::Curve(edges[best], u0, u1);
    const bool reversed = edges[best].Orientation() == TopAbs_REVERSED;
    const double tol = 1e-9 * std::max(1.0, std::abs(u1 - u0));
    BRepBuilderAPI_MakeWire out;
    auto piece = [&](double a, double b) { // a piece of the cut edge, oriented as the edge sat in the wire
        if (b - a <= tol) return;
        TopoDS_Edge e = BRepBuilderAPI_MakeEdge(g, a, b).Edge();
        if (reversed) e.Reverse();
        out.Add(e);
    };
    // Along the wire from the cut: the rest of that edge, the edges after it, the ones before it, then its first part.
    if (reversed) piece(u0, bestU); else piece(bestU, u1);
    for (size_t k = 1; k < edges.size(); ++k) out.Add(edges[(best + k) % edges.size()]);
    if (reversed) piece(bestU, u1); else piece(u0, bestU);
    return out.IsDone() ? out.Wire() : wire;
}

// known: the measurements taken by the passes before. more: this pass stopped at one that something after it uses, so the
// next can work that out (see Design.md, "Measurements").
static Build rebuildUnguarded(const Part& input, RebuildCache* cache, Measured& known, bool& more) {
    Build b;
    b.measured = known;
    useMeasured(&b.measured);
    useRefPoints(&b.points); // rebuild puts the caller's back
    std::vector<NamedPoint> named; // the named points there at the step being built, kept only when something is called by name
    useNamedPoints(&named);
    b.resolved = input;
    std::vector<MeasureWait> waits; // values that need a measurement not known yet
    if (!resolveParameters(b.resolved, &b.error, &waits)) return b;
    const Part& part = b.resolved; // everything below sees evaluated numbers
    const size_t whole = part.rollback >= 0 ? std::min(part.features.size(), (size_t)part.rollback) : part.features.size();
    size_t stopAt = whole; // the first measurement waited for: the pass ends with it
    auto placeOf = [&](const std::string& id) { size_t i = 0; while (i < part.features.size() && part.features[i].id != id) ++i; return i; };
    for (MeasureWait& w : waits) {
        const size_t at = placeOf(w.measure);
        if (b.measured.missing.count(w.measure) || at >= whole) continue;
        if (part.features[at].suppressed) w.why = w.measure + " is suppressed";
        else stopAt = std::min(stopAt, at);
    }
    auto waitText = [&](const MeasureWait& w, const std::string& user) {
        const size_t at = placeOf(w.measure);
        if (at < part.features.size() && !part.features[at].suppressed && !b.measured.missing.count(w.measure))
            return w.owner + "." + w.field + " uses " + w.measure + ", which is measured after " + user + ". Move it above " + user + " in the tree; it can't measure what " + user + " makes.";
        return w.owner + "." + w.field + ": " + w.why + (w.why.back() == '.' ? "" : ".");
    };
    std::map<std::string, const MeasureWait*> waitingSketches;
    for (const MeasureWait& w : waits) {
        if (w.owner == "part" && w.field == "scale") { b.error = "part.scale can't use " + w.measure + ": the scale sets the size of what it measures."; return b; }
        if (findSketch(part, w.owner)) waitingSketches.insert({w.owner, &w});
        const size_t at = placeOf(w.owner);
        if (at < std::min(whole, stopAt + 1) && !part.features[at].suppressed) { b.error = waitText(w, w.owner); return b; }
    }
    auto now = [] { return std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now().time_since_epoch()).count(); };
    const double sketchesAt = now();
    struct Timed { std::vector<std::pair<std::string, double>>& out; std::string id; double at; double (*clock)(); ~Timed() { out.push_back({id, clock() - at}); } };
    double (*clock)() = now;
    for (Sketch& s : b.resolved.sketches) {
        if (waitingSketches.count(s.id)) continue; // not all its values are known yet
        skApplyGroups(s);
        SolveResult solved = solveSketch(s);
        if (!solved.ok) {
            b.error = s.id + ": its constraints can't all be satisfied.";
            return b;
        }
    }
    b.featureMs.push_back({"(sketches)", now() - sketchesAt});
    try {
        std::set<std::string> ids;
        using Built = BuiltShape;
        std::map<std::string, Built> built; // each shape as made, before being combined, so a pattern can repeat it
        std::vector<FrameWrite> frames;
        const double s = part.scale;
        if (s <= 0) { b.error = "Scale must be positive."; return b; }
        const size_t count = std::min(whole, stopAt + 1);
        // Assemblies and parts edited in one depend on other files, which the cache's keys don't see.
        std::map<std::string, PlacedComponent> placed;
        if (part.assembly || !part.contextFile.empty()) cache = nullptr;
        if (part.assembly && !placeComponents(part, count, placed, b.issues, b.error, &b.skeleton)) return b;
        for (const auto& [id, pc] : placed) b.componentMoves[id] = pc.move;
        buildContext(part, b);
        // What sketch references are found on: the part so far, and the assembly around it when edited in one.
        auto refShape = [&]() {
            if (b.context.IsNull()) return b.shape;
            if (b.shape.IsNull()) return b.context;
            BRep_Builder builder;
            TopoDS_Compound both;
            builder.MakeCompound(both);
            builder.Add(both, b.shape);
            builder.Add(both, b.context);
            return TopoDS_Shape(both);
        };
        auto refFaces = [&]() {
            if (b.contextFaces.empty()) return b.faces;
            std::vector<FaceRec> all = b.faces;
            all.insert(all.end(), b.contextFaces.begin(), b.contextFaces.end());
            return all;
        };
        std::vector<std::string> keys;
        std::vector<std::vector<std::string>> keySketches;
        size_t start = 0;
        if (cache) {
            const double keysAt = now();
            cacheKeys(part, count, keys, keySketches);
            cache->reused = 0;
            for (size_t k = std::min(count, cache->steps.size()); k-- > 0;) {
                const RebuildStep* st = cache->steps[k].get();
                if (!st || st->key != keys[k]) continue;
                // Pick up where that build was after feature k, as if it had just been built.
                b.shape = st->shape; b.faces = st->faces; b.planes = st->planes; b.axes = st->axes; b.points = st->points; b.issues = st->issues; b.patterns = st->patterns;
                b.curves = st->curves; b.copyMoves = st->copyMoves; b.revolveAxes = st->revolveAxes; b.loftRings = st->loftRings;
                for (const auto& v : st->measured.values) if (!b.measured.missing.count(v.first)) b.measured.values.insert(v); // one known already stays
                for (const auto& why : st->measured.missing) if (!b.measured.values.count(why.first)) b.measured.missing.insert(why);
                built = st->built;
                frames = st->frames;
                for (size_t i = 0; i <= k; ++i) {
                    const bool leftOut = b.resolved.features[i].bakeOnly; // not in the key, so the step may hold an older answer
                    b.resolved.features[i] = st->features[i];
                    b.resolved.features[i].bakeOnly = leftOut;
                    ids.insert(st->features[i].id);
                }
                for (const Sketch& sk : st->sketches)
                    for (Sketch& mine : b.resolved.sketches) if (mine.id == sk.id) mine = sk;
                for (const FrameWrite& w : frames)
                    for (Sketch& mine : b.resolved.sketches)
                        if (mine.id == w.sketch) for (int i = 0; i < 3; ++i) { mine.origin[i] = w.origin[i]; mine.xdir[i] = w.x[i]; mine.ydir[i] = w.y[i]; }
                start = k + 1;
                cache->reused = (int)start;
                break;
            }
            b.featureMs.push_back({"(cache: " + std::to_string(start) + " reused)", now() - keysAt});
            // The kept feature taken from the cache: what the step before it left.
            for (size_t k = 0; k < start; ++k)
                if (!part.keepBefore.empty() && part.features[k].id == part.keepBefore && k > 0 && cache->steps[k - 1]) {
                    b.before = cache->steps[k - 1]->shape;
                    b.beforeFaces = cache->steps[k - 1]->faces;
                }
        }
        std::set<std::string> followed, everFollowed; // sketches brought up to date: in this step, and so far. See followAt
        if (start > 0) everFollowed = cache->steps[start - 1]->followed;
        auto save = [&](size_t k) {
            auto st = std::make_shared<RebuildStep>();
            st->followed = everFollowed;
            st->key = keys[k];
            st->shape = b.shape; st->faces = b.faces; st->planes = b.planes; st->axes = b.axes; st->points = b.points; st->issues = b.issues; st->patterns = b.patterns;
            st->curves = b.curves; st->copyMoves = b.copyMoves; st->revolveAxes = b.revolveAxes; st->loftRings = b.loftRings;
            for (size_t i = 0; i <= k; ++i) { // not those after it, known from a pass before
                const std::string& id = part.features[i].id;
                if (auto v = b.measured.values.find(id); v != b.measured.values.end()) st->measured.values.insert(*v);
                if (auto why = b.measured.missing.find(id); why != b.measured.missing.end()) st->measured.missing.insert(*why);
            }
            st->built = built;
            st->frames = frames;
            st->features.assign(part.features.begin(), part.features.begin() + k + 1);
            for (const std::string& id : keySketches[k]) if (const Sketch* sk = findSketch(part, id)) st->sketches.push_back(*sk);
            if (cache->steps.size() <= k) cache->steps.resize(k + 1);
            cache->steps[k] = std::move(st);
        };
        bool byName = false;
        for (Feature& k : b.resolved.features) eachPointRef(k, [&](PlaneRef& r) { byName |= r.key.rfind(kNamedPointPrefix, 0) == 0; });
        for (const Sketch& k : part.sketches) for (const SkRef& r : k.refs) byName |= r.key.rfind(kNamedPointPrefix, 0) == 0;
        // Brings a sketch up to date where the build is now: first the sketches it refers to, then its face or plane, then
        // its references. Everything that reads a sketch goes through this first, planes, axes and points included, so none
        // of them ever works from where a sketch was before the edit. Once per step.
        auto sketchOfKey = [&](const std::string& key) -> const Sketch* {
            for (const char* prefix : {kSketchCurvePrefix, kSketchPointPrefix, kSketchPiercePrefix, kSketchPlanePrefix}) {
                const std::string p = prefix;
                if (key.rfind(p, 0) == 0) return findSketch(part, key.substr(p.size(), key.find('|', p.size()) - p.size()));
            }
            return nullptr;
        };
        auto warnOnce = [&](const Issue& i) {
            for (const Issue& was : b.issues) if (was.msg == i.msg) return;
            b.issues.push_back(i);
        };
        // quiet: a sketch no feature uses, brought along at the end. What it can't find stays put without a word, and
        // `model` says whether the whole part is there to look for edges on.
        std::function<bool(const Sketch*, size_t, bool, bool)> followAt = [&](const Sketch* sk, size_t fi, bool quiet, bool model) -> bool {
            if (sk)
                if (auto w = waitingSketches.find(sk->id); w != waitingSketches.end()) {
                    if (!quiet) { b.error = waitText(*w->second, fi < part.features.size() ? part.features[fi].id : sk->id); return false; }
                    if (b.measured.missing.count(w->second->measure)) warnOnce({Issue::Warn, waitText(*w->second, sk->id), sk->id});
                    return true;
                }
            if (!sk || !followed.insert(sk->id).second) return true;
            everFollowed.insert(sk->id);
            for (const SkRef& r : sk->refs) if (const Sketch* other = sketchOfKey(r.key); other && (!quiet || !everFollowed.count(other->id)) && !followAt(other, fi, quiet, model)) return false;
            if (model && sk->plane == 3 && !sk->face.empty() && sk->face.rfind(kPlanePrefix, 0) != 0) { // the sketch follows its face as earlier features change
                bool moved = false;
                for (const FaceRec& r : b.faces)
                    if (r.root == sk->face && sketchAttachToFace(const_cast<Sketch&>(*sk), r.face, sk->face, s, true)) { moved = true; break; }
                if (!moved && !quiet) warnOnce({Issue::Warn, sk->id + ": its face " + sk->face + " no longer exists or isn't flat, so the sketch stays where it was."});
            }
            bool apart = false; // planes, axes, points and other sketches can be there before any solid is
            for (const SkRef& r : sk->refs) if (r.key.rfind(kRefPlanePrefix, 0) == 0 || r.key.rfind(kRefAxisPrefix, 0) == 0 || r.key.rfind(kRefPointPrefix, 0) == 0 || r.key.rfind(kNamedPointPrefix, 0) == 0 || sketchOfKey(r.key)) apart = true;
            if (sk->refs.empty() || (b.shape.IsNull() && b.context.IsNull() && !apart)) return true;
            // Its references follow the model as it is at this point in the history.
            const Sketch before = *sk;
            std::vector<std::string> missing;
            std::vector<std::tuple<int, std::string, std::string>> reattached;
            const bool moved = skUpdateRefs(const_cast<Sketch&>(*sk), model ? refShape() : TopoDS_Shape(), model ? refFaces() : std::vector<FaceRec>{}, s, &missing, &part.sketches, &b.planes, &b.axes, &reattached);
            if (!quiet) for (const std::string& key : missing) warnOnce({Issue::Warn, lostRefText(part, *sk, key), sk->id});
            for (const auto& [ref, was, now] : reattached) // found again where it was: said in the log, not over the view
            {
                b.issues.push_back({Issue::Info, sketchName(part, *sk) + ": a reference to " + refWhatText(part, was) + " had lost its name, and was re-attached to " + refWhatText(part, now) + ", the edge now where it was.", sk->id});
                b.reattached.push_back({sk->id, ref, was, now}); // the app writes the new name into the part, so it's found directly next time
            }
            if (moved && !solveSketch(const_cast<Sketch&>(*sk)).ok) {
                if (!quiet) { b.error = sk->id + ": its constraints can't all be satisfied with the model where it is now."; return false; }
                const_cast<Sketch&>(*sk) = before;
                warnOnce({Issue::Warn, sketchName(part, *sk) + ": its constraints can't all be satisfied with what it refers to where it is now, so it stays as it was.", sk->id});
                return true;
            }
            if (moved && byName) named = namedPoints(part, &b.points, (int)fi, s); // its own named points moved with it
            return true;
        };
        for (size_t fi = start; fi <= count; ++fi) {
            if (cache && fi > start) save(fi - 1); // the state now is what feature fi - 1 left, whichever way it ended
            if (fi == count) break;
            followed.clear();
            auto follow = [&](const Sketch* sk) { return followAt(sk, fi, false, true); };
            const Feature& f = part.features[fi];
            if (!part.keepBefore.empty() && f.id == part.keepBefore) { b.before = b.shape; b.beforeFaces = b.faces; }
            if (!ids.insert(f.id).second) { b.error = "Duplicate feature id " + f.id; return b; }
            Timed featureTime{b.featureMs, f.id, clock(), clock};
            if (f.suppressed) continue; // kept with its settings, built as if it weren't there
            if (byName) {
                named = namedPoints(part, &b.points, (int)fi, s);
                std::set<std::string> lost;
                eachPointRef(const_cast<Feature&>(f), [&](PlaneRef& r) {
                    double at[3];
                    std::string why;
                    if (r.key.rfind(kNamedPointPrefix, 0) == 0 && !namedPointAt(r.key, {}, at, &why) && lost.insert(r.key).second) b.issues.push_back({Issue::Warn, f.id + ": " + why});
                });
                if (!lost.empty() && f.kind == Kind::Measure) b.measured.missing.insert({f.id, "a point it uses by name isn't there."});
                if (!lost.empty() && (f.kind == Kind::Plane || f.kind == Kind::Axis || f.kind == Kind::Point || f.kind == Kind::Measure)) continue; // nothing to work it out from
            }
            { // the sketches its references name, before it reads them
                bool fine = true;
                eachPointRef(const_cast<Feature&>(f), [&](PlaneRef& r) { fine = fine && follow(sketchOfKey(r.key)); });
                if (!fine) return b;
            }
            if (f.kind == Kind::Mate) continue; // worked out with the components, by placeComponents
            if (f.kind == Kind::Component) { // a part from another file, where its mates put it: a body of its own
                auto it = placed.find(f.id);
                if (it == placed.end()) continue;
                addSeparateBody(b.shape, b.faces, it->second.shape, it->second.faces);
                for (const auto& [root, m] : it->second.materials) b.componentMaterials[root] = m;
                continue;
            }
            // Insert Part: another part's bodies at its own origin, as SolidWorks' Insert Part. A Move/Copy Body places them.
            if (f.kind == Kind::InsertPart) {
                TopoDS_Shape shape;
                std::vector<FaceRec> named;
                std::map<std::string, Material> materials;
                std::string err;
                if (!insertedPart(part, f, shape, named, materials, err)) { b.error = err; return b; }
                for (const auto& [root, m] : materials) b.componentMaterials[root] = m;
                bool done = true;
                if (f.op == Op::Cut) {
                    if (b.shape.IsNull()) { b.error = f.id + ": there's nothing to cut yet."; return b; }
                    done = cutEachBody(b.shape, b.faces, shape, named, f.id, f.cutBodies, b.issues);
                } else if (f.op == Op::Union && !b.shape.IsNull()) done = applyBoolean<BRepAlgoAPI_Fuse>(b.shape, b.faces, shape, named, f.id, b.issues);
                else addSeparateBody(b.shape, b.faces, shape, named);
                if (!done) { b.error = f.id + ": it couldn't be combined with the part."; return b; }
                Built mine;
                mine.shape = shape;
                mine.faces = named;
                mine.op = f.op == Op::Cut ? Op::Cut : f.op == Op::NewBody ? Op::NewBody : Op::Union;
                built[f.id] = std::move(mine); // so a pattern can repeat it
                continue;
            }
            // Move/Copy Body, as SolidWorks': bodies picked by a face, or by the features that made them, moved, turned and
            // scaled. Moved, they keep their faces' names; copied, the originals stay and each copy is named <id>/<n>/<root>.
            if (f.kind == Kind::MoveCopy) {
                if (b.shape.IsNull()) { b.issues.push_back({Issue::Warn, f.id + ": there are no bodies yet."}); continue; }
                TopoDS_Shape solidsIn, sheetsIn;
                std::vector<FaceRec> solidFacesIn, sheetFacesIn;
                splitBodies(b.shape, b.faces, solidsIn, solidFacesIn, sheetsIn, sheetFacesIn);
                struct Body { TopoDS_Shape shape; std::vector<FaceRec> faces; bool solid, picked; };
                std::vector<Body> bodies;
                auto take = [&](const TopoDS_Shape& body, const std::vector<FaceRec>& from, bool solid) {
                    TopTools_IndexedMapOfShape map;
                    TopExp::MapShapes(body, TopAbs_FACE, map);
                    Body one{body, {}, solid, false};
                    for (const FaceRec& r : from) {
                        if (!map.Contains(r.face)) continue;
                        one.faces.push_back(r);
                        if (std::find(f.patternBodies.begin(), f.patternBodies.end(), r.root) != f.patternBodies.end()) one.picked = true;
                        for (const std::string& target : f.patternTargets) if (r.feature == target || r.root.rfind(target + "/", 0) == 0) one.picked = true;
                    }
                    bodies.push_back(std::move(one));
                };
                for (TopExp_Explorer e(solidsIn, TopAbs_SOLID); e.More(); e.Next()) take(e.Current(), solidFacesIn, true);
                for (TopExp_Explorer e(sheetsIn, TopAbs_SHELL); e.More(); e.Next()) take(e.Current(), sheetFacesIn, false);
                for (TopExp_Explorer e(sheetsIn, TopAbs_FACE, TopAbs_SHELL); e.More(); e.Next()) take(e.Current(), sheetFacesIn, false);
                Bnd_Box box;
                for (const Body& body : bodies) if (body.picked) BRepBndLib::Add(body.shape, box);
                if (box.IsVoid()) { b.issues.push_back({Issue::Warn, f.id + ": choose the bodies it moves."}); continue; }
                double x0, y0, z0, x1, y1, z1;
                box.Get(x0, y0, z0, x1, y1, z1);
                gp_Trsf move;
                std::string why;
                if (!moveBodyTrsf(part, f, b.shape, b.faces, s, gp_XYZ((x0 + x1) / 2, (y0 + y1) / 2, (z0 + z1) / 2), move, &why)) { b.issues.push_back({Issue::Warn, f.id + ": " + why}); continue; }
                TopoDS_Shape solids, sheets;
                std::vector<FaceRec> solidFaces, sheetFaces;
                std::vector<TopoDS_Shape> fuse;
                std::vector<FaceRec> fuseFaces;
                const int count = f.moveCopy ? std::clamp((int)std::lround(f.moveCount), 1, 1000) : 0;
                for (int k = 1; k <= count; ++k) {
                    const gp_Trsf t = move.Powered(k);
                    std::array<double, 12> m;
                    for (int r = 1; r <= 3; ++r) for (int c = 1; c <= 4; ++c) m[(r - 1) * 4 + (c - 1)] = t.Value(r, c);
                    b.copyMoves[f.id + "/" + std::to_string(k)] = m;
                }
                for (const Body& body : bodies) {
                    TopoDS_Shape& into = body.solid ? solids : sheets;
                    std::vector<FaceRec>& intoFaces = body.solid ? solidFaces : sheetFaces;
                    if (!body.picked) { addSeparateBody(into, intoFaces, body.shape, body.faces); continue; }
                    if (!f.moveCopy) {
                        TopoDS_Shape moved;
                        std::vector<FaceRec> named;
                        moveNamed(body.shape, body.faces, move, "", moved, named);
                        addSeparateBody(into, intoFaces, moved, named);
                        continue;
                    }
                    addSeparateBody(into, intoFaces, body.shape, body.faces);
                    for (int k = 1; k <= count; ++k) {
                        TopoDS_Shape moved;
                        std::vector<FaceRec> named;
                        moveNamed(body.shape, body.faces, move.Powered(k), f.id + "/" + std::to_string(k) + "/", moved, named);
                        if (body.solid && f.op == Op::Union) { fuse.push_back(moved); fuseFaces.insert(fuseFaces.end(), named.begin(), named.end()); }
                        else addSeparateBody(into, intoFaces, moved, named);
                    }
                }
                if (!fuse.empty() && !applyBoolean<BRepAlgoAPI_Fuse>(solids, solidFaces, fuse, fuseFaces, f.id, b.issues)) { b.error = f.id + ": its copies couldn't be merged with the part."; return b; }
                b.shape.Nullify();
                b.faces.clear();
                joinBodies(b.shape, b.faces, solids, solidFaces, sheets, sheetFaces);
                continue;
            }
            if (f.kind == Kind::Shell) {
                if (b.shape.IsNull()) { b.error = f.id + ": there's nothing to shell yet."; return b; }
                const double t = f.thickness * s;
                if (!(t > 0)) { b.error = f.id + ": the thickness must be positive."; return b; }
                TopoDS_Shape solids, sheets;
                std::vector<FaceRec> solidFaces, sheetFaces;
                splitBodies(b.shape, b.faces, solids, solidFaces, sheets, sheetFaces);
                const std::set<std::string> open(f.shellFaces.begin(), f.shellFaces.end());
                TopoDS_Shape out;
                std::vector<FaceRec> outFaces;
                int shelled = 0;
                for (TopExp_Explorer e(solids, TopAbs_SOLID); e.More(); e.Next()) {
                    TopTools_IndexedMapOfShape map;
                    TopExp::MapShapes(e.Current(), TopAbs_FACE, map);
                    std::vector<FaceRec> own;
                    TopTools_ListOfShape removed;
                    for (const FaceRec& r : solidFaces)
                        if (map.Contains(r.face)) { own.push_back(r); if (open.count(r.root)) removed.Append(r.face); }
                    if (!open.empty() && removed.IsEmpty()) { addSeparateBody(out, outFaces, e.Current(), own); continue; } // not this body
                    TopoDS_Shape solid;
                    std::vector<FaceRec> named;
                    if (!removed.IsEmpty()) { // open where the faces were, walls of the thickness everywhere else
                        BRepOffsetAPI_MakeThickSolid mk;
                        mk.MakeThickSolidByJoin(e.Current(), removed, f.shellOutward ? t : -t, 1e-6 * std::max(s, 1e-9), BRepOffset_Skin, false, false, GeomAbs_Intersection);
                        if (!mk.IsDone() || mk.Shape().IsNull()) { b.error = f.id + ": the geometry kernel couldn't shell this body. Is the wall thicker than a curve or a gap of the part is tight?"; return b; }
                        for (TopExp_Explorer x(mk.Shape(), TopAbs_SOLID); x.More() && solid.IsNull(); x.Next()) solid = x.Current();
                        if (solid.IsNull()) { b.error = f.id + ": shelling left no solid."; return b; }
                        named = carryNames(mk, solid, own, f.id, b.issues);
                    } else { // no faces: hollow and closed, the cavity's walls offset from the outside
                        BRepOffsetAPI_MakeOffsetShape off;
                        off.PerformByJoin(e.Current(), f.shellOutward ? t : -t, 1e-6 * std::max(s, 1e-9), BRepOffset_Skin, false, false, GeomAbs_Intersection);
                        if (!off.IsDone() || off.Shape().IsNull()) { b.error = f.id + ": the geometry kernel couldn't offset this body to hollow it."; return b; }
                        BRepAlgoAPI_Cut cut(f.shellOutward ? off.Shape() : e.Current(), f.shellOutward ? e.Current() : off.Shape());
                        if (!cut.IsDone() || cut.HasErrors()) { b.error = f.id + ": the geometry kernel couldn't hollow this body."; return b; }
                        for (TopExp_Explorer x(cut.Shape(), TopAbs_SOLID); x.More() && solid.IsNull(); x.Next()) solid = x.Current();
                        if (solid.IsNull()) { b.error = f.id + ": hollowing left no solid."; return b; }
                        named = carryNames(cut, solid, own, f.id, b.issues);
                    }
                    if (!isValid(solid)) b.issues.push_back({Issue::Warn, f.id + ": the kernel calls the shelled solid flawed. It's kept so you can see it."});
                    addSeparateBody(out, outFaces, solid, named);
                    ++shelled;
                }
                if (!shelled) b.issues.push_back({Issue::Warn, f.id + ": none of its faces is on a solid here, so nothing was shelled."});
                joinBodies(b.shape, b.faces, out, outFaces, sheets, sheetFaces);
                if (const std::string rough = roughEdges(b.shape); !rough.empty()) { b.error = f.id + ": " + rough; return b; }
                continue;
            }
            if (f.kind == Kind::Fillet || f.kind == Kind::Chamfer) {
                if (b.shape.IsNull()) { b.error = f.id + ": nothing to blend."; return b; }
                if (f.radius <= 0) { b.error = f.id + ": size must be positive."; return b; }
                if (f.kind == Kind::Fillet && f.profile == 1 && !(f.rho >= Feature::kLeastRho && f.rho <= Feature::kMostRho)) { b.error = f.id + ": rho has to be between 0.01 and 0.99."; return b; }
                // Refused last time with everything before it the same: refused again, without the seconds it takes to find out.
                if (cache && cache->failedKey == keys[fi]) { b.issues = cache->failedIssues; b.error = cache->failedError; return b; }
                auto refuse = [&](const std::string& why) { b.error = why; if (cache) { cache->failedKey = keys[fi]; cache->failedError = why; cache->failedIssues = b.issues; } };
                // Solids and surfaces are blended apart, each edge on the bodies it lies on. An open
                // shell is blended as a solid is: between two faces the round sits in the angle they make, whichever way they face.
                TopoDS_Shape solids, sheets;
                std::vector<FaceRec> solidFaces, sheetFaces;
                splitBodies(b.shape, b.faces, solids, solidFaces, sheets, sheetFaces);
                Feature onSolids = f, onSheets = f;
                onSolids.edges.clear();
                onSheets.edges.clear();
                std::set<std::string> sheetKeys; // edges between two faces of a surface
                if (!sheets.IsNull()) {
                    TopTools_IndexedDataMapOfShapeListOfShape e2f;
                    TopExp::MapShapesAndAncestors(sheets, TopAbs_EDGE, TopAbs_FACE, e2f);
                    for (int i = 1; i <= e2f.Extent(); ++i) {
                        if (e2f(i).Extent() != 2) continue;
                        std::vector<std::string> roots;
                        for (TopTools_ListOfShape::Iterator it(e2f(i)); it.More(); it.Next())
                            for (const FaceRec& r : sheetFaces) if (r.face.IsSame(it.Value())) { roots.push_back(r.root); break; }
                        if (roots.size() == 2) sheetKeys.insert(edgeKey(roots[0], roots[1]));
                    }
                }
                for (const EdgeRef& e : f.edges) {
                    if (e.a == kOpenEdgeSide || e.b == kOpenEdgeSide) { // a surface's free edge: one face, nothing to round it into
                        const std::string& face = e.a == kOpenEdgeSide ? e.b : e.a;
                        b.issues.push_back({Issue::Warn, f.id + ": the edge on the open border of " + face + " can't be " + (f.kind == Kind::Fillet ? "filleted" : "chamfered") +
                                                              ": a blend needs a face on both sides. It's left out; remove it from the list."});
                        continue;
                    }
                    (sheetKeys.count(edgeKey(e.a, e.b)) || solids.IsNull() ? onSheets : onSolids).edges.push_back(e);
                }
                // A face fillet or a full round lists faces, no edges: it runs on the bodies its first face lies on.
                const bool byFaces = f.kind == Kind::Fillet && f.blendType >= 2;
                bool facesOnSheets = solids.IsNull();
                if (byFaces && !f.faceSet1.empty()) for (const FaceRec& r : sheetFaces) facesOnSheets |= r.root == f.faceSet1[0];
                Built mine;
                mine.blend = true;
                auto blend = [&](const Feature& part, TopoDS_Shape& shape, std::vector<FaceRec>& faces) {
                    return guardedBlend(f, [&] {
                        return blendFeature(part, s, shape, faces, b.issues, nullptr, &mine.blendAt);
                    });
                };
                // A face fillet between a solid and a surface: the solid stays as it is. The surface meets a copy of the solid's
                // faces, which goes again once the blend is in: what's left is one surface, ending on the solid.
                bool onSolid[2] = {false, false};
                const std::vector<std::string>* const sets[2] = {&f.faceSet1, &f.faceSet2};
                if (byFaces && f.blendType == 2 && !solids.IsNull() && !sheets.IsNull()) for (int k = 0; k < 2; ++k) if (!sets[k]->empty()) for (const FaceRec& r : solidFaces) onSolid[k] |= r.root == (*sets[k])[0];
                if (onSolid[0] != onSolid[1]) {
                    TopoDS_Face plate;
                    for (const FaceRec& r : sheetFaces) if (plate.IsNull() && r.root == (*sets[onSolid[0]])[0]) plate = r.face;
                    if (!plate.IsNull()) {
                        TopTools_IndexedMapOfShape own;
                        for (TopExp_Explorer x(solids, TopAbs_SOLID); x.More(); x.Next()) { // the one with the face picked
                            TopTools_IndexedMapOfShape its;
                            TopExp::MapShapes(x.Current(), TopAbs_FACE, its);
                            for (const FaceRec& r : solidFaces) if (r.root == (*sets[onSolid[1]])[0] && its.Contains(r.face)) own = its;
                        }
                        Bnd_Box box;
                        BRepBndLib::Add(b.shape, box);
                        TopoDS_Shell skin;
                        BRep_Builder bb;
                        bb.MakeShell(skin);
                        std::vector<FaceRec> copied;
                        for (const FaceRec& r : solidFaces) if (HbLine line; own.Contains(r.face) && hbLineOf(r.face, plate, nullptr, std::sqrt(box.SquareExtent()), line)) { bb.Add(skin, r.face); copied.push_back(r); }
                        BRepBuilderAPI_Copy copy(skin, false);
                        TopoDS_Shape both, left;
                        std::vector<FaceRec> bothFaces, leftFaces;
                        for (FaceRec& r : copied) { r.face = TopoDS::Face(copy.ModifiedShape(r.face).Oriented(r.face.Orientation())); r.id = kCopied + r.id; }
                        addSeparateBody(both, bothFaces, sheets, sheetFaces);
                        addSeparateBody(both, bothFaces, copy.Shape(), copied);
                        const std::string err = blend(onSheets, both, bothFaces);
                        if (!err.empty()) { refuse(err + " (a surface against a solid)"); return b; }
                        for (TopExp_Explorer x(both, TopAbs_SHELL); x.More(); x.Next()) {
                            TopoDS_Shell part;
                            bb.MakeShell(part);
                            std::vector<FaceRec> its;
                            TopTools_IndexedMapOfShape edges;
                            std::vector<TopoDS_Face> picked;
                            bool mixed = false;
                            for (TopExp_Explorer y(x.Current(), TopAbs_FACE); y.More(); y.Next()) for (const FaceRec& r : bothFaces) if (r.face.IsSame(y.Current())) {
                                if (r.id[0] == kCopied) { // beside a face that wasn't picked it only stops, square, as at any loose end
                                    if (std::find(sets[onSolid[1]]->begin(), sets[onSolid[1]]->end(), r.root) != sets[onSolid[1]]->end()) { TopExp::MapShapes(r.face, TopAbs_EDGE, edges); picked.push_back(r.face); mixed = true; }
                                    continue;
                                }
                                bb.Add(part, y.Current());
                                its.push_back(r);
                                its.back().face = TopoDS::Face(y.Current());
                            }
                            if (its.empty()) continue;
                            // A blend that leaves the solid's face backwards lies in the material, out of sight.
                            for (const FaceRec& r : its) for (const TopoDS_Face& wall : picked) {
                                TopTools_IndexedMapOfShape border;
                                TopExp::MapShapes(wall, TopAbs_EDGE, border);
                                bool touches = false;
                                for (TopExp_Explorer y(r.face, TopAbs_EDGE); y.More(); y.Next()) touches |= border.Contains(y.Current());
                                if (!touches) continue;
                                gp_Pnt in, foot;
                                gp_Pnt2d at;
                                if (BOPTools_AlgoTools3D::PointInFace(r.face, in, at, new IntTools_Context)) { refuse(f.id + ": couldn't tell which side of the solid's face the fillet is on."); return b; }
                                const gp_Vec out = faceNormalAt(wall, in, &foot);
                                if (gp_Vec(foot, in).Dot(out) < 0) { refuse(f.id + ": the surface's side that stays is inside the solid, so the fillet would be hidden in it. Move the surface so it reaches out of the solid."); return b; }
                            }
                            for (const FaceRec& r : its) for (TopExp_Explorer y(r.face, TopAbs_EDGE); mixed && y.More(); y.Next()) if (edges.Contains(y.Current())) { // where it ends on the solid, the solid has to be
                                const BRepAdaptor_Curve c(TopoDS::Edge(y.Current()));
                                for (int i = 0; i <= 8; ++i) {
                                    BRepExtrema_DistShapeShape d(BRepBuilderAPI_MakeVertex(c.Value(c.FirstParameter() + (c.LastParameter() - c.FirstParameter()) * i / 8)).Vertex(), solids);
                                    if (!d.IsDone() || d.Value() > 1e-6) { refuse(f.id + ": the face fillet would end past the solid's face, where there's nothing for it to touch."); return b; }
                                }
                            }
                            addSeparateBody(left, leftFaces, part, its);
                        }
                        sheets = left;
                        sheetFaces = leftFaces;
                        joinBodies(b.shape = TopoDS_Shape(), b.faces = {}, solids, solidFaces, sheets, sheetFaces);
                        built[f.id] = std::move(mine);
                        if (const std::string rough = roughEdges(b.shape); !rough.empty()) { b.error = f.id + ": " + rough; return b; }
                        continue;
                    }
                }
                if (!solids.IsNull() && !(byFaces && facesOnSheets)) {
                    const std::string err = blend(onSolids, solids, solidFaces);
                    if (!err.empty()) { refuse(err); return b; }
                }
                if (!sheets.IsNull() && (byFaces ? facesOnSheets : !onSheets.edges.empty())) {
                    const std::string err = blend(onSheets, sheets, sheetFaces);
                    if (!err.empty()) { refuse(err + " (on a surface)"); return b; }
                }
                b.shape.Nullify();
                b.faces.clear();
                joinBodies(b.shape, b.faces, solids, solidFaces, sheets, sheetFaces);
                built[f.id] = std::move(mine); // for a pattern or mirror repeating it
                if (const std::string rough = roughEdges(b.shape); !rough.empty()) { b.error = f.id + ": " + rough; return b; }
                if (f.kind == Kind::Chamfer) {
                    int corner = 0;
                    for (PlaneRef& ref : const_cast<Feature&>(f).planeRefs) chamferCorner(f, ref, ++corner, s, b.shape, b.faces, b.issues);
                }
                continue;
            }
            if (f.kind == Kind::Plane) { // adds no geometry, and one that can't be worked out only warns, like a blend's missing edge
                RefPlane plane;
                std::string why;
                if (!f.framed) // a file from before planes kept their frame: a sketch on it knows which way it lay
                    for (const Sketch& k : part.sketches) {
                        if (k.plane != 3 || k.face != kPlanePrefix + f.id) continue;
                        const gp_XYZ x(k.xdir[0], k.xdir[1], k.xdir[2]);
                        gp_XYZ n = x.Crossed(gp_XYZ(k.ydir[0], k.ydir[1], k.ydir[2]));
                        if (std::abs(x.Modulus() - 1) > 1e-6 || std::abs(n.Modulus() - 1) > 1e-6) continue;
                        if (f.flipNormal) n.Reverse();
                        Feature& mine = const_cast<Feature&>(f);
                        mine.framed = true;
                        for (int i = 0; i < 3; ++i) { mine.frameX[i] = x.Coord(i + 1); mine.frameN[i] = n.Coord(i + 1); }
                        break;
                    }
                if (!computePlane(const_cast<Feature&>(f), b.shape, b.faces, b.planes, s, plane, &why, &b.axes, &b.resolved)) {
                    b.issues.push_back({Issue::Warn, f.id + ": " + why + " Sketches on it stay where they were."});
                    continue;
                }
                if (f.flipNormal) for (double& v : plane.y) v = -v; // x by -y: the normal reversed, x kept
                b.planes.push_back(plane);
                for (Sketch& k : b.resolved.sketches)
                    if (k.plane == 3 && k.face == kPlanePrefix + f.id) {
                        for (int i = 0; i < 3; ++i) { k.origin[i] = plane.origin[i]; k.xdir[i] = plane.x[i]; k.ydir[i] = plane.y[i]; }
                        FrameWrite w{k.id};
                        for (int i = 0; i < 3; ++i) { w.origin[i] = plane.origin[i]; w.x[i] = plane.x[i]; w.y[i] = plane.y[i]; }
                        frames.push_back(w);
                    }
                continue;
            }
            if (f.kind == Kind::Axis) { // like a plane: no geometry, and only a warning when it can't be worked out
                RefAxis axis;
                axis.id = f.id;
                std::string why;
                if (!computeAxis(part, const_cast<Feature&>(f).planeRefs, b.shape, b.faces, b.planes, b.axes, s, axis.origin, axis.dir, &why)) {
                    b.issues.push_back({Issue::Warn, f.id + ": " + why});
                    continue;
                }
                b.axes.push_back(axis);
                continue;
            }
            if (f.kind == Kind::Measure) { // no geometry either; what uses its value comes after
                for (const PlaneRef& r : f.planeRefs) if (!follow(sketchOfKey(r.key))) return b;
                double v = 0;
                std::string why;
                if (b.measured.values.count(f.id)) continue; // by the pass that stopped here
                if (!b.measured.missing.count(f.id)) {
                    if (computeMeasure(part, const_cast<Feature&>(f), b.shape, b.faces, b.planes, b.axes, s, v, &why)) { b.measured.values[f.id] = v; continue; }
                    b.measured.missing[f.id] = why;
                }
                b.issues.push_back({Issue::Warn, f.id + ": " + b.measured.missing[f.id]});
                continue;
            }
            if (f.kind == Kind::Point) { // the same
                RefPoint point;
                point.id = f.id;
                std::string why;
                if (f.alongCurve) { // several, along a curve
                    if (!follow(findSketch(part, f.path))) return b;
                    for (const PlaneRef& r : f.planeRefs) if (!follow(sketchOfKey(r.key))) return b;
                    std::vector<RefPoint> along;
                    const bool found = pointsAlong(part, f, b.shape, b.faces, s, along, &why, &b.issues, &b.patterns[f.id].length); // the length for its panel
                    if (!found) { b.issues.push_back({Issue::Warn, f.id + ": " + why}); continue; }
                    for (RefPoint& p : along) { p.at[0] += f.x; p.at[1] += f.y; p.at[2] += f.z; b.points.push_back(p); }
                    continue;
                }
                if (!computePoint(part, const_cast<Feature&>(f).planeRefs, b.shape, b.faces, b.planes, b.axes, s, point.at, &why)) {
                    b.issues.push_back({Issue::Warn, f.id + ": " + why});
                    continue;
                }
                point.at[0] += f.x; point.at[1] += f.y; point.at[2] += f.z;
                b.points.push_back(point);
                continue;
            }
            if (f.kind == Kind::Draft) {
                if (b.shape.IsNull()) { b.error = f.id + ": there's nothing to draft yet."; return b; }
                SheetsAside aside(b.shape, b.faces);
                if (b.shape.IsNull()) { b.issues.push_back({Issue::Warn, f.id + ": there's no solid to draft."}); continue; }
                const std::string err = applyDraft(f, s, b.shape, b.faces, b.planes, b.axes, b.resolved, b.issues);
                if (!err.empty()) { b.error = err; return b; }
                if (const std::string rough = roughEdges(b.shape); !rough.empty()) { b.error = f.id + ": " + rough; return b; }
                continue;
            }
            if (isRepeatKind(f.kind)) {
                // Points among the targets are repeated too, with or without a body: their copies are points called
                // "<id>/<n>/<point>", which everything a point can be used for takes.
                auto pointsFrom = [&](const std::vector<RefPoint>& all) {
                    std::vector<RefPoint> out;
                    for (const std::string& target : f.patternBodies.empty() ? f.patternTargets : std::vector<std::string>{}) for (const RefPoint& p : all) if (isPointOf(p.id, target)) out.push_back(p);
                    return out;
                };
                const std::vector<RefPoint> seeds = pointsFrom(b.points);
                if (b.shape.IsNull() && seeds.empty()) {
                    if (repeatsOnlyPoints(part, f)) { b.issues.push_back({Issue::Warn, f.id + ": the points it repeats aren't there."}); continue; }
                    b.error = f.id + ": there's nothing to repeat yet."; return b;
                }
                // Surface bodies stay out of the booleans; a surface feature among the targets comes back in as a copy of its own.
                SheetsAside aside(b.shape, b.faces);
                struct Tool { std::string name; TopoDS_Shape shape; std::vector<FaceRec> faces; Op op; bool sheet = false; }; // sheet: a surface that goes with what's repeated
                std::vector<Tool> tools;
                std::vector<std::pair<std::string, const Built*>> blends; // fillets and chamfers, redone on each copy once the shapes are in
                if (!f.patternBodies.empty()) { // whole bodies, each found by a face on it; features are then left out
                    std::vector<TopoDS_Shape> taken;
                    std::vector<std::pair<TopoDS_Shape, std::vector<FaceRec>>> sheetBodies;
                    auto addSheet = [&](const TopoDS_Shape& body) {
                        TopTools_IndexedMapOfShape faces;
                        TopExp::MapShapes(body, TopAbs_FACE, faces);
                        std::vector<FaceRec> own;
                        for (const FaceRec& r : aside.sheetFaces) if (faces.Contains(r.face)) own.push_back(r);
                        sheetBodies.push_back({body, own});
                    };
                    if (!aside.sheets.IsNull()) {
                        for (TopExp_Explorer e(aside.sheets, TopAbs_SHELL); e.More(); e.Next()) addSheet(e.Current());
                        for (TopExp_Explorer e(aside.sheets, TopAbs_FACE, TopAbs_SHELL); e.More(); e.Next()) addSheet(e.Current());
                    }
                    auto takeSheet = [&](const std::pair<TopoDS_Shape, std::vector<FaceRec>>& body) {
                        for (const TopoDS_Shape& t : taken) if (t.IsSame(body.first)) return;
                        taken.push_back(body.first);
                        tools.push_back({"", body.first, body.second, Op::NewBody, true});
                    };
                    // The surfaces a thin wall was made with go where the wall goes: those of the same feature that lie on this body.
                    auto takeBeside = [&](const TopoDS_Shape& solid, const std::vector<FaceRec>& own) {
                        std::set<std::string> walls;
                        for (const FaceRec& r : own) if (const Feature* from = findFeature(part, r.feature); from && (thinMakes(*from) & Feature::kThinWall) && thinMakes(*from) != Feature::kThinWall) walls.insert(r.feature);
                        if (walls.empty()) return;
                        for (const auto& body : sheetBodies) {
                            if (std::none_of(body.second.begin(), body.second.end(), [&](const FaceRec& r) { return walls.count(r.feature) > 0; })) continue;
                            BRepExtrema_DistShapeShape d(solid, body.first);
                            if (d.IsDone() && d.Value() < 1e-6) takeSheet(body);
                        }
                    };
                    for (const std::string& root : f.patternBodies) {
                        bool found = false;
                        for (TopExp_Explorer e(b.shape, TopAbs_SOLID); e.More() && !found; e.Next()) {
                            TopTools_IndexedMapOfShape faces;
                            TopExp::MapShapes(e.Current(), TopAbs_FACE, faces);
                            bool has = false;
                            for (const FaceRec& r : b.faces) if (r.root == root && faces.Contains(r.face)) { has = true; break; }
                            if (!has) continue;
                            found = true;
                            bool again = false;
                            for (const TopoDS_Shape& t : taken) again = again || t.IsSame(e.Current());
                            if (again) break;
                            taken.push_back(e.Current());
                            std::vector<FaceRec> own;
                            for (const FaceRec& r : b.faces) if (faces.Contains(r.face)) own.push_back(r);
                            tools.push_back({"", e.Current(), own, Op::Union});
                            takeBeside(e.Current(), own);
                        }
                        for (const auto& body : sheetBodies) // or a surface body
                            if (!found && std::any_of(body.second.begin(), body.second.end(), [&](const FaceRec& r) { return r.root == root; })) { found = true; takeSheet(body); }
                        if (!found) b.issues.push_back({Issue::Warn, f.id + ": the body with face " + root + " isn't there at this point in the history."});
                    }
                } else if (f.patternTargets.empty() && f.patternFaces.empty()) { // the part as it is now, before any copies: its solids, or its surfaces when it has only those
                    if (!b.shape.IsNull()) tools.push_back({"", b.shape, b.faces, Op::Union});
                    else if (!aside.sheets.IsNull()) tools.push_back({"", aside.sheets, aside.sheetFaces, Op::NewBody, true});
                }
                if (!f.patternFaces.empty() && f.kind != Kind::VariablePattern)
                    for (FacesRepeated& one : facesToRepeat(f, b.shape, b.faces, aside.sheets, aside.sheetFaces, b.issues)) tools.push_back({"", one.shape, std::move(one.faces), one.op, one.sheet});
                if (tools.empty() && f.patternTargets.empty()) { b.issues.push_back({Issue::Warn, f.id + ": what it repeats isn't there."}); continue; }
                for (const std::string& target : f.patternBodies.empty() ? f.patternTargets : std::vector<std::string>{}) {
                    auto it = built.find(target);
                    if (it == built.end() && std::any_of(seeds.begin(), seeds.end(), [&](const RefPoint& p) { return isPointOf(p.id, target); })) continue;
                    if (it == built.end()) { b.issues.push_back({Issue::Warn, f.id + ": " + target + " isn't a shape it can repeat, or comes after it."}); continue; }
                    if (it->second.blend) { blends.push_back({target, &it->second}); continue; }
                    tools.push_back({target, it->second.shape, it->second.faces, it->second.op});
                    if (!it->second.beside.IsNull()) tools.push_back({target, it->second.beside, it->second.besideFaces, Op::NewBody, true});
                }
                // Every copy is one of these, applied to the shapes being repeated.
                std::vector<gp_Trsf> copies;
                std::vector<int> keys;                   // each one's number (Feature::patternSkip); none yet means 1, 2, 3...
                // The middle of what's repeated.
                Build::PatternShown shown;
                gp_XYZ middle(0, 0, 0);
                Bnd_Box box;
                for (const Tool& tool : tools) BRepBndLib::Add(tool.shape, box);
                if (tools.empty()) for (const auto& [target, blend] : blends) for (const gp_XYZ& p : blend->blendAt) box.Add(gp_Pnt(p));
                const bool pointsOnly = tools.empty() && blends.empty() && !seeds.empty();
                if (pointsOnly) for (const RefPoint& p : seeds) box.Add(gp_Pnt(p.at[0] * s, p.at[1] * s, p.at[2] * s));
                if (!box.IsVoid()) {
                    double x0, y0, z0, x1, y1, z1;
                    box.Get(x0, y0, z0, x1, y1, z1);
                    middle = gp_XYZ((x0 + x1) / 2, (y0 + y1) / 2, (z0 + z1) / 2);
                }
                if (auto held = part.heldMiddles.find(f.id); held != part.heldMiddles.end()) middle = gp_XYZ(held->second[0], held->second[1], held->second[2]);
                for (int k = 0; k < 3; ++k) shown.center[k] = middle.Coord(k + 1);
                std::vector<std::vector<Tool>> variants; // a variable pattern: each copy's own shapes, unmoved
                std::string why;
                if (f.kind == Kind::Mirror) {
                    Feature probe;
                    probe.id = f.id;
                    probe.planeRefs = f.planeRefs;
                    probe.c = 0; // a plane feature's offset; a Feature starts with 1, which moved every mirror plane by one unit
                    RefPlane plane;
                    if (f.planeRefs.empty() || !computePlane(probe, b.shape, b.faces, b.planes, s, plane, &why, &b.axes, &b.resolved)) {
                        b.issues.push_back({Issue::Warn, f.id + ": " + (why.empty() ? std::string("choose a plane to mirror across.") : why)});
                        continue;
                    }
                    const gp_XYZ x(plane.x[0], plane.x[1], plane.x[2]), y(plane.y[0], plane.y[1], plane.y[2]);
                    gp_Trsf t;
                    t.SetMirror(gp_Ax2(gp_Pnt(plane.origin[0] * s, plane.origin[1] * s, plane.origin[2] * s), gp_Dir(x.Crossed(y)), gp_Dir(x)));
                    copies.push_back(t);
                } else if (f.kind == Kind::LinearPattern || f.kind == Kind::CircularPattern) {
                    double origin[3], direction[3];
                    if (!patternAxis(part, f, b.shape, b.faces, b.planes, b.axes, s, origin, direction, &why)) { b.issues.push_back({Issue::Warn, f.id + ": " + why}); continue; }
                    const int count = std::clamp((int)std::lround(f.a), 1, 512);
                    const gp_Dir dir(direction[0], direction[1], direction[2]);
                    const double way = f.flipNormal ? -1 : 1;
                    if (f.kind == Kind::LinearPattern) {
                        double step = 0;
                        if (!patternSpacing(part, f, b.shape, b.faces, s, count, middle, dir.XYZ(), step, &why, &shown.length)) { b.issues.push_back({Issue::Warn, f.id + ": " + why}); continue; }
                        gp_Vec along[2] = {gp_Vec(dir) * step, gp_Vec(0, 0, 0)};
                        int rows = 1;
                        if (f.patternTwo) {
                            Feature other = f;
                            other.planeRefs = f.refs2;
                            other.axis = f.axis2;
                            if (!patternAxis(part, other, b.shape, b.faces, b.planes, b.axes, s, origin, direction, &why)) { b.issues.push_back({Issue::Warn, f.id + ": direction 2: " + why}); continue; }
                            rows = std::clamp((int)std::lround(f.count2), 1, std::max(1, 1000 / count));
                            other.b = f.spacing2; other.flipNormal = f.flip2; other.spread = f.spread2;
                            const gp_Dir second(direction[0], direction[1], direction[2]);
                            if (!patternSpacing(part, other, b.shape, b.faces, s, rows, middle, second.XYZ(), step, &why, &shown.length2)) { b.issues.push_back({Issue::Warn, f.id + ": direction 2: " + why}); continue; }
                            along[1] = gp_Vec(second) * step;
                        }
                        for (int d = 0; d < 2; ++d) for (int k = 0; k < 3; ++k) shown.step[d][k] = along[d].Coord(k + 1);
                        for (int j = 0; j < rows; ++j)
                            for (int i = 0; i < count; ++i) {
                                if (!i && !j) continue;
                                gp_Trsf t;
                                t.SetTranslation(along[0] * i + along[1] * j);
                                copies.push_back(t);
                                keys.push_back(i + 1000 * j);
                            }
                    } else {
                        // A full turn spaces them evenly without doubling up where it closes. Anything less puts the last at the end.
                        const double total = f.b * 3.14159265358979323846 / 180;
                        const double step = way * (f.patternEach ? total : std::abs(std::abs(f.b) - 360) < 1e-6 ? total / count : total / std::max(count - 1, 1));
                        for (int k = 0; k < 3; ++k) { shown.at[k] = origin[k]; shown.axis[k] = dir.Coord(k + 1); }
                        shown.turn = step;
                        for (int i = 1; i < count; ++i) {
                            gp_Trsf t;
                            t.SetRotation(gp_Ax1(gp_Pnt(origin[0], origin[1], origin[2]), dir), step * i);
                            copies.push_back(t);
                        }
                    }
                } else if (f.kind == Kind::VariablePattern) {
                    // Each row builds the part again up to its last target, with the row's values set, and takes the
                    // targets as that build made them: a copy is the same features with other sizes, where those put it.
                    if (f.patternTargets.empty()) { b.issues.push_back({Issue::Warn, f.id + ": choose the features it repeats."}); continue; }
                    if (!blends.empty()) { b.issues.push_back({Issue::Warn, f.id + ": fillets and chamfers can't be varied yet; they're left out."}); blends.clear(); }
                    size_t last = 0;
                    for (size_t k = 0; k < fi; ++k)
                        if (std::find(f.patternTargets.begin(), f.patternTargets.end(), input.features[k].id) != f.patternTargets.end()) last = k;
                    Part sub = input;
                    sub.features.resize(last + 1);
                    sub.rollback = -1;
                    sub.keepBefore.clear();
                    sub.firstCopyOnly.clear();
                    sub.keepMade = f.patternTargets;
                    RebuildCache rows; // the features before the first one a column changes are built once
                    for (size_t row = 0; row < f.table.size(); ++row) {
                        Part one = sub;
                        for (size_t col = 0; col < f.tableColumns.size(); ++col) {
                            const double value = col < f.table[row].size() ? f.table[row][col].value : 0;
                            if (!setPatternColumn(one, f.tableColumns[col], value, why)) { b.error = f.id + ": column " + f.tableColumns[col] + ": " + why; return b; }
                        }
                        const Build made = rebuild(one, &rows);
                        if (!made.ok) { b.error = f.id + ": copy " + std::to_string(row + 1) + " doesn't build: " + made.error; return b; }
                        std::vector<Tool> mine;
                        for (const std::string& target : f.patternTargets)
                            if (auto it = made.made.find(target); it != made.made.end()) mine.push_back({target, it->second.shape, it->second.faces, it->second.op});
                        variants.push_back(std::move(mine));
                        for (RefPoint p : pointsFrom(made.points)) { p.id = f.id + "/" + std::to_string(row + 1) + "/" + p.id; b.points.push_back(p); }
                        copies.push_back(gp_Trsf());
                    }
                    if (f.table.empty()) b.issues.push_back({Issue::Warn, f.id + ": add a row for each copy."});
                } else { // curve, sketch driven, fill, table: moves worked out from what they go by
                    if (box.IsVoid()) { b.issues.push_back({Issue::Warn, f.id + ": there's nothing to repeat."}); continue; }
                    if (!patternMoves(part, f, b.shape, b.faces, b.planes, s, middle, copies, &why, &b.issues, &shown.length, pointsOnly)) {
                        b.issues.push_back({Issue::Warn, f.id + ": " + why});
                        continue;
                    }
                }
                if (keys.size() != copies.size()) { keys.clear(); for (size_t k = 0; k < copies.size(); ++k) keys.push_back((int)k + 1); }
                if (f.kind != Kind::Mirror) {
                    for (size_t k = 0; k < copies.size(); ++k) {
                        gp_XYZ at = middle;
                        copies[k].Transforms(at);
                        shown.spots.push_back({keys[k], {at.X(), at.Y(), at.Z()}});
                    }
                    b.patterns[f.id] = shown;
                }
                if (variants.empty()) { // previewed in part, only the first one each way; and those skipped are left out
                    size_t kept = 0;
                    for (size_t k = 0; k < copies.size(); ++k) {
                        if (part.firstCopyOnly == f.id && keys[k] != 1 && keys[k] != 1000) continue;
                        if (std::find(f.patternSkip.begin(), f.patternSkip.end(), keys[k]) != f.patternSkip.end()) continue;
                        copies[kept] = copies[k];
                        keys[kept++] = keys[k];
                    }
                    copies.resize(kept);
                    keys.resize(kept);
                    for (size_t k = 0; k < copies.size(); ++k)
                        for (const RefPoint& p : seeds) {
                            gp_XYZ at(p.at[0] * s, p.at[1] * s, p.at[2] * s);
                            copies[k].Transforms(at);
                            b.points.push_back({f.id + "/" + std::to_string(keys[k]) + "/" + p.id, {at.X() / s, at.Y() / s, at.Z() / s}});
                        }
                }
                if (pointsOnly) continue; // no shape to add to the part
                // Each blend again at every copy: its edges found where the copy put them, in the order the copies were made.
                auto repeatBlends = [&]() -> bool {
                    std::vector<BlendStep> steps;
                    std::vector<int> number;
                    for (const auto& [target, done] : blends) {
                        const Feature* source = findFeature(part, target);
                        if (!source || done->blendAt.empty()) continue;
                        for (size_t n = 0; n < copies.size(); ++n) {
                            BlendStep step{source, *source};
                            for (gp_XYZ p : done->blendAt) { copies[n].Transforms(p); step.at.push_back(p); }
                            step.copy.id = f.id + "/" + std::to_string(keys[n]) + "/" + source->id; // names its faces as a copy's
                            steps.push_back(std::move(step));
                            number.push_back(keys[n]);
                        }
                    }
                    bool inTurn = !g_patternsOneByOne && blendInTurn(b.shape, b.faces, steps, s, b.issues);
                    for (size_t k = 0; k < steps.size() && !inTurn; ++k) {
                        const auto& [source, copy, at] = steps[k];
                        const std::string err = guardedBlend(copy, [&, &copy = copy, &at = at] { return blendFeature(copy, s, b.shape, b.faces, b.issues, &at); });
                        if (!err.empty()) { b.error = f.id + ": copy " + std::to_string(number[k]) + " of " + source->id + " failed (size too large for this geometry?)."; return false; }
                        for (FaceRec& r : b.faces) if (r.feature == copy.id) r.feature = source->id; // its side count and seams
                    }
                    if (const std::string rough = blends.empty() ? std::string() : roughEdges(b.shape); !rough.empty()) { b.error = f.id + ": " + rough; return false; }
                    return true;
                };
                // Every copy is made first, then they all go into the part in one boolean when they all add or all cut (the
                // usual case): one at a time, each copy was a boolean against the whole part, which grew with every copy.
                // A mix of adding and cutting tools keeps the order, copy by copy, as does a batch the kernel refuses; where
                // what's added stays a body of its own, each body goes through that order by itself (cutInTurn).
                struct Copy { const Tool* tool; TopoDS_Shape shape; std::vector<FaceRec> named; int number; };
                std::vector<Copy> made;
                auto kindOf = [&](const Tool& tool) { return tool.op != Op::Cut && (f.op == Op::NewBody || tool.op == Op::NewBody) ? 0 : tool.op == Op::Cut ? 1 : 2; };
                for (size_t place = 0; place < copies.size(); ++place) {
                    const gp_Trsf& t = copies[place];
                    const int number = keys[place];
                    { std::array<double, 12> m; for (int r = 1; r <= 3; ++r) for (int c = 1; c <= 4; ++c) m[(r - 1) * 4 + (c - 1)] = t.Value(r, c); b.copyMoves[f.id + "/" + std::to_string(number)] = m; }
                    for (const Tool& tool : variants.empty() ? tools : variants[place]) {
                        BRepBuilderAPI_Transform moved(tool.shape, t, true);
                        // Faces keep the feature that made them, for their side count and seams. Their names say which copy they are.
                        // ModifiedShape can lose the orientation a face has in its solid, which decides its winding,
                        // so each face is taken from the moved shape itself.
                        std::vector<TopoDS_Shape> movedFaces;
                        for (TopExp_Explorer ex(moved.Shape(), TopAbs_FACE); ex.More(); ex.Next()) movedFaces.push_back(ex.Current());
                        std::vector<FaceRec> named;
                        for (const FaceRec& r : tool.faces) {
                            const TopoDS_Shape image = moved.ModifiedShape(r.face);
                            if (image.IsNull() || image.ShapeType() != TopAbs_FACE) continue;
                            TopoDS_Shape oriented = image;
                            for (const TopoDS_Shape& face : movedFaces) if (face.IsSame(image)) { oriented = face; break; }
                            const std::string copy = f.id + "/" + std::to_string(number) + "/";
                            named.push_back({TopoDS::Face(oriented), copy + r.id, copy + r.root, r.feature});
                        }
                        made.push_back({&tool, moved.Shape(), std::move(named), number});
                    }
                }
                // The copies alone, as one shape, so a later mirror or pattern can repeat this one. Only when they all add or
                // all cut, since a later copy of them goes in with one op.
                // The surfaces that go with them stay beside, as a thin wall's do.
                if (!made.empty()) {
                    const bool sheetsOnly = std::all_of(made.begin(), made.end(), [](const Copy& c) { return c.tool->sheet; });
                    const auto lead = std::find_if(made.begin(), made.end(), [&](const Copy& c) { return sheetsOnly || !c.tool->sheet; });
                    bool same = true;
                    for (const Copy& c : made) if ((sheetsOnly || !c.tool->sheet) && c.tool->op != lead->tool->op) same = false;
                    if (same) {
                        TopoDS_Compound all;
                        BRep_Builder builder;
                        builder.MakeCompound(all);
                        Built mine;
                        for (const Copy& c : made) {
                            if (c.tool->sheet && !sheetsOnly) { addSeparateBody(mine.beside, mine.besideFaces, c.shape, c.named); continue; }
                            builder.Add(all, c.shape);
                            mine.faces.insert(mine.faces.end(), c.named.begin(), c.named.end());
                        }
                        mine.shape = all;
                        mine.op = lead->tool->op;
                        built[f.id] = std::move(mine);
                    }
                }
                auto onlyOf = [&](const Tool& tool) {
                    const Feature* source = tool.name.empty() ? nullptr : findFeature(part, tool.name);
                    return source ? source->cutBodies : std::vector<std::string>{};
                };
                bool together = made.size() > 1 && kindOf(*made[0].tool) != 0 && !g_patternsOneByOne;
                for (const Copy& c : made) if (kindOf(*c.tool) != kindOf(*made[0].tool) || (kindOf(*c.tool) == 1 && onlyOf(*c.tool) != onlyOf(*made[0].tool))) together = false;
                if (together) {
                    std::vector<TopoDS_Shape> shapes;
                    std::vector<FaceRec> names;
                    for (const Copy& c : made) { shapes.push_back(c.shape); names.insert(names.end(), c.named.begin(), c.named.end()); }
                    std::vector<Issue> notes;
                    const bool done = kindOf(*made[0].tool) == 1 ? cutEachBody(b.shape, b.faces, shapes, names, f.id, onlyOf(*made[0].tool), notes)
                                                                 : applyBoolean<BRepAlgoAPI_Fuse>(b.shape, b.faces, shapes, names, f.id, notes);
                    if (done) { b.issues.insert(b.issues.end(), notes.begin(), notes.end()); together = true; }
                    else together = false;
                }
                bool inTurn = !together && !g_patternsOneByOne && std::none_of(made.begin(), made.end(), [&](const Copy& c) { return kindOf(*c.tool) == 2; });
                if (inTurn) {
                    std::vector<CopyStep> steps;
                    for (const Copy& c : made) steps.push_back({c.shape, c.named, kindOf(*c.tool) == 1, onlyOf(*c.tool)});
                    inTurn = cutInTurn(b.shape, b.faces, steps, f.id, b.issues);
                }
                if (!together && !inTurn)
                    for (const Copy& c : made) {
                        const Tool& tool = *c.tool;
                        if (kindOf(tool) == 0) { addSeparateBody(b.shape, b.faces, c.shape, c.named); continue; }
                        const bool done = tool.op == Op::Cut ? cutEachBody(b.shape, b.faces, c.shape, c.named, f.id, onlyOf(tool), b.issues)
                                                             : applyBoolean<BRepAlgoAPI_Fuse>(b.shape, b.faces, c.shape, c.named, f.id, b.issues);
                        if (!done) { b.error = f.id + ": copy " + std::to_string(c.number) + " couldn't be combined with the part."; return b; }
                    }
                if (!repeatBlends()) return b;
                continue;
            }
            TopoDS_Shape prim;
            std::vector<FaceRec> sketchFaces;
            // A sweep's or a loft's guide curves as wires, each a sketch or a projected curve. False with the error set.
            auto curveWire = [&](const std::string& id, const std::string& what, TopoDS_Wire& wire) {
                if (id.rfind(kEdgeCurvePrefix, 0) == 0) {
                    std::string why = "there's no part yet.";
                    if (b.shape.IsNull() || !edgeWire(part, edgeCurveRef(id), b.shape, b.faces, s, wire, why)) { b.error = f.id + ": its " + what + ": " + why; return false; }
                } else if (const Sketch* sk = findSketch(part, id)) {
                    if (!follow(sk)) return false;
                    if (std::string err = sketchPathWire(f, *sk, s, wire, what.c_str()); !err.empty()) { b.error = err; return false; }
                } else for (const Build::Curve& c : b.curves)
                    if (c.id == id) for (TopExp_Explorer w(c.wires, TopAbs_WIRE); w.More() && wire.IsNull(); w.Next()) wire = TopoDS::Wire(w.Current());
                if (wire.IsNull()) { b.error = f.id + ": its " + what + " no longer exists."; return false; }
                return true;
            };
            auto sweepGuides = [&](std::vector<TopoDS_Wire>& wires) {
                if (f.kind != Kind::Sweep && f.kind != Kind::Loft) return true;
                for (const std::string& id : guidesOf(f)) {
                    TopoDS_Wire wire;
                    if (!curveWire(id, "guide curve", wire)) return false;
                    wires.push_back(wire);
                }
                return true;
            };
            // A loft's settings, worked out here. A constraint still missing its direction is left out, with a warning.
            // The direction references give: a line's, an axis's, square to a plane or a flat face, or between two points.
            auto directionOf = [&](const std::vector<PlaneRef>& from, gp_XYZ& dir, std::string& why) {
                why = "choose its direction.";
                bool found = false;
                if (from.size() == 1 && from[0].type == PlaneRef::Point) why = "choose the second point of its direction.";
                else if (!from.empty()) {
                    std::vector<PlaneRef> refs = from;
                    if (refs[0].type == PlaneRef::Plane || refs[0].type == PlaneRef::Face) {
                        Feature flat;
                        flat.planeRefs = refs; flat.c = 0;
                        RefPlane p;
                        found = computePlane(flat, b.shape, b.faces, b.planes, s, p, &why, &b.axes, &part);
                        if (found) dir = gp_XYZ(p.x[0], p.x[1], p.x[2]).Crossed(gp_XYZ(p.y[0], p.y[1], p.y[2]));
                    }
                    double at[3], d[3];
                    if (!found && refs[0].type != PlaneRef::Plane && computeAxis(part, refs, b.shape, b.faces, b.planes, b.axes, s, at, d, &why)) { found = true; dir = gp_XYZ(d[0], d[1], d[2]); }
                }
                if (!found || dir.Modulus() < 1e-12) return false;
                dir.Normalize();
                return true;
            };
            // An extrude along a direction of its own: worked out once, its depths turned into heights above the sketch.
            auto turnExtrude = [&](Feature& e, const Sketch& sk) {
                e.along[0] = e.along[1] = e.along[2] = 0;
                if (e.kind != Kind::Extrude || e.dirRefs.empty()) return;
                gp_XYZ dir, base;
                std::string why;
                if (!directionOf(e.dirRefs, dir, why)) { b.issues.push_back({Issue::Warn, e.id + "'s direction: " + why + " It goes square to its sketch."}); return; }
                gp_Dir X, Y, N;
                sketchPlaneAxes(sk, X, Y, N, base);
                double rise = dir.Dot(N.XYZ());
                if (std::abs(rise) < 0.02) { b.issues.push_back({Issue::Warn, e.id + ": its direction lies along the sketch, so it goes square to it instead."}); return; }
                if (rise < 0) { dir.Reverse(); rise = -rise; }
                for (int i = 0; i < 3; ++i) e.along[i] = dir.Coord(i + 1);
                e.c *= rise;
                e.c2 *= rise;
            };
            auto loftOptions = [&](LoftOptions& o) {
                if (f.kind != Kind::Loft) return true;
                if (!sweepGuides(o.guides)) return false;
                if (!f.loftCenter.empty() && !curveWire(f.loftCenter, "centerline", o.center)) return false;
                o.guideEnds.resize(std::min(f.loftGuides.size(), f.loftGuideEnds.size()));
                auto spot = [&](const std::string& id, int point, gp_XYZ& at) { // a profile's point, in space
                    const Sketch* sk = findSketch(part, id);
                    if (!sk || !follow(sk)) return false;
                    for (const SkPoint& p : sk->points) {
                        if (p.id != point) continue;
                        gp_Dir X, Y, N;
                        gp_XYZ base;
                        sketchPlaneAxes(*sk, X, Y, N, base);
                        at = (base + N.XYZ() * sk->offset + X.XYZ() * p.x + Y.XYZ() * p.y) * s;
                        return true;
                    }
                    return false;
                };
                if (!f.loftStarts.empty()) for (const std::string& id : f.sections) {
                    auto it = f.loftStarts.find(id);
                    gp_XYZ at(0, 0, 0);
                    const bool found = it != f.loftStarts.end() && spot(id, it->second, at);
                    o.starts.push_back({found, at});
                }
                for (size_t c = 0; c < f.loftConnectors.size(); ++c) {
                    std::vector<gp_XYZ> places;
                    for (const std::string& id : f.sections) {
                        const Sketch* sk = findSketch(part, id);
                        auto it = f.loftConnectors[c].find(id);
                        std::vector<std::pair<int, TopoDS_Shape>> curves;
                        if (!sk || it == f.loftConnectors[c].end() || !follow(sk) || !sketchCurveEdges(*sk, s, 0, curves).empty()) break;
                        for (const auto& [curve, edge] : curves) {
                            if (curve != it->second.first) continue;
                            BRepAdaptor_Curve e(TopoDS::Edge(edge));
                            places.push_back(e.Value(e.FirstParameter() + (e.LastParameter() - e.FirstParameter()) * it->second.second).XYZ());
                            break;
                        }
                    }
                    if (places.size() == f.sections.size()) o.connectors.push_back(places);
                    else b.issues.push_back({Issue::Warn, f.id + ": connector " + std::to_string(c + 1) + " has no place on one of the profiles, so it's left out."});
                }
                o.sections = f.loftSections;
                for (int i = 0; i < 2 + (int)o.guideEnds.size(); ++i) {
                    const Feature::LoftEnd& from = i < 2 ? f.loftEnds[i] : f.loftGuideEnds[i - 2];
                    LoftOptions::End& to = i == 0 ? o.start : i == 1 ? o.end : o.guideEnds[i - 2];
                    const std::string name = i == 0 ? "start constraint" : i == 1 ? "end constraint" : "guide " + std::to_string(i - 1) + " tangency";
                    if (i < 2 && !f.sections.empty()) for (const auto& [point, length] : from.lengths) {
                        gp_XYZ at;
                        if (spot(i ? f.sections.back() : f.sections.front(), point, at)) to.lengths.push_back({at, length});
                    }
                    to.type = from.type; to.length = from.length; to.angle = from.angle * 3.14159265358979323846 / 180; to.flip = from.flip;
                    if (to.type == LoftOptions::Direction) {
                        std::string why;
                        if (!directionOf(from.dir, to.dir, why)) { b.issues.push_back({Issue::Warn, f.id + "'s " + name + ": " + why}); to.type = LoftOptions::None; }
                    }
                    if (to.type == LoftOptions::Default && f.sections.size() < 3) b.issues.push_back({Issue::Warn, f.id + "'s " + name + ": Default needs three profiles or more."});
                    if ((to.type == LoftOptions::Face || to.type == LoftOptions::Curvature) && o.faces.empty()) for (const FaceRec& r : b.faces) o.faces.push_back(r.face);
                }
                o.influence = f.loftInfluence;
                o.closed = f.loftClosed; o.merge = f.loftMerge; o.micro = f.loftMicro;
                if (thinMakes(f)) {
                    if (f.thickness <= 1e-9) { b.error = f.id + ": the wall thickness has to be above zero."; return false; }
                    if (f.thinSide == 3 && f.thickness2 <= 1e-9) { b.error = f.id + ": the second wall thickness has to be above zero."; return false; }
                    o.thin = f.thickness * s; o.thin2 = f.thickness2 * s; o.thinSide = f.thinSide;
                }
                return true;
            };
            // Project Curve, as SolidWorks: a 3D curve and no geometry. A sketch's curves are carried along its normal as
            // a curtain (as Split Line's) and cut with the chosen faces; or two sketches' curtains, each both ways along
            // its own normal, are cut with each other. Like a plane, one that can't be worked out only warns.
            if (f.kind == Kind::ProjectCurve) {
                const Sketch* sk = findSketch(part, f.sketch);
                if (!sk) { b.issues.push_back({Issue::Warn, f.id + ": choose the sketch to project."}); continue; }
                if (!follow(sk)) return b;
                const Sketch* onto = f.projectOnto.empty() ? nullptr : findSketch(part, f.projectOnto);
                if (!f.projectOnto.empty() && !onto) { b.issues.push_back({Issue::Warn, f.id + ": the sketch it projects onto no longer exists."}); continue; }
                if (onto && !follow(onto)) return b;
                if (!onto && b.shape.IsNull()) { b.issues.push_back({Issue::Warn, f.id + ": there are no faces to project onto yet."}); continue; }
                std::vector<std::pair<int, TopoDS_Shape>> curves, others;
                if (const std::string err = sketchCurveEdges(*sk, s, 0, curves); !err.empty()) { b.issues.push_back({Issue::Warn, f.id + ": " + err}); continue; }
                if (onto) if (const std::string err = sketchCurveEdges(*onto, s, 0, others); !err.empty()) { b.issues.push_back({Issue::Warn, f.id + ": " + err}); continue; }
                if (curves.empty() || (onto && others.empty())) { b.issues.push_back({Issue::Warn, f.id + ": its sketch has no curves."}); continue; }
                Bnd_Box box;
                if (!b.shape.IsNull()) BRepBndLib::Add(b.shape, box);
                for (const auto& c : curves) BRepBndLib::Add(c.second, box);
                for (const auto& c : others) BRepBndLib::Add(c.second, box);
                const double reach = 2 * std::sqrt(box.SquareExtent()) + 1e-6;
                BRep_Builder bb;
                auto curtain = [&](const std::vector<std::pair<int, TopoDS_Shape>>& list, const Sketch& from, int way) {
                    const gp_Vec normal(sketchNormal(from));
                    TopoDS_Compound out;
                    bb.MakeCompound(out);
                    for (const auto& c : list) {
                        TopoDS_Shape start = c.second;
                        gp_Vec go = normal * reach;
                        if (way == Feature::kSplitBackward) go.Reverse();
                        if (way == Feature::kSplitBoth) {
                            gp_Trsf back;
                            back.SetTranslation(-normal * reach);
                            start = BRepBuilderAPI_Transform(c.second, back, true).Shape();
                            go = normal * (2 * reach);
                        }
                        BRepPrimAPI_MakePrism prism(start, go);
                        if (prism.IsDone()) bb.Add(out, prism.Shape());
                    }
                    return out;
                };
                TopoDS_Shape target;
                if (onto) target = curtain(others, *onto, Feature::kSplitBoth);
                else if (f.projectFaces.empty()) target = b.shape;
                else {
                    TopoDS_Compound chosen;
                    bb.MakeCompound(chosen);
                    const std::set<std::string> roots(f.projectFaces.begin(), f.projectFaces.end());
                    int found = 0;
                    for (const FaceRec& r : b.faces) if (roots.count(r.root)) { bb.Add(chosen, r.face); ++found; }
                    if (!found) { b.issues.push_back({Issue::Warn, f.id + ": the faces it projects onto no longer exist."}); continue; }
                    target = chosen;
                }
                BRepAlgoAPI_Section cut(curtain(curves, *sk, onto ? Feature::kSplitBoth : f.splitWay), target, false);
                cut.Approximation(true);
                cut.ComputePCurveOn1(false);
                cut.Build();
                if (!cut.IsDone() || cut.HasErrors()) { b.issues.push_back({Issue::Warn, f.id + ": the geometry kernel couldn't project the sketch."}); continue; }
                // The pieces joined end to end into as few wires as they make.
                Handle(TopTools_HSequenceOfShape) edges = new TopTools_HSequenceOfShape, wires;
                for (TopExp_Explorer e(cut.Shape(), TopAbs_EDGE); e.More(); e.Next()) edges->Append(e.Current());
                if (edges->IsEmpty()) {
                    b.issues.push_back({Issue::Warn, f.id + (onto ? ": the two sketches' curves never meet, seen along their normals." : ": the sketch's curves miss the faces it projects onto.")});
                    continue;
                }
                ShapeAnalysis_FreeBounds::ConnectEdgesToWires(edges, 1e-6 * s + 1e-9, false, wires);
                Build::Curve curve;
                curve.id = f.id;
                TopoDS_Compound all;
                bb.MakeCompound(all);
                for (int i = 1; i <= wires->Length(); ++i) {
                    bb.Add(all, wires->Value(i));
                    std::vector<std::array<double, 3>> line;
                    for (BRepTools_WireExplorer e(TopoDS::Wire(wires->Value(i))); e.More(); e.Next()) { // in order along it
                        BRepAdaptor_Curve c(e.Current());
                        const bool reversed = e.Current().Orientation() == TopAbs_REVERSED;
                        const int n = c.GetType() == GeomAbs_Line ? 1 : 48;
                        for (int k = line.empty() ? 0 : 1; k <= n; ++k) {
                            const double u = reversed ? c.LastParameter() - (c.LastParameter() - c.FirstParameter()) * k / n : c.FirstParameter() + (c.LastParameter() - c.FirstParameter()) * k / n;
                            const gp_Pnt p = c.Value(u);
                            line.push_back({p.X(), p.Y(), p.Z()});
                        }
                    }
                    curve.lines.push_back(std::move(line));
                }
                curve.wires = all;
                b.curves.push_back(std::move(curve));
                continue;
            }            // Planar Surface, as SolidWorks: a flat surface body filling a sketch's closed areas (as an extrude's start
            // would be), or closed loops of model edges that lie on one plane. Faces named <id>/face<n>.
            if (f.kind == Kind::PlanarSurface) {
                const Sketch* sk = f.sketch.empty() ? nullptr : findSketch(part, f.sketch);
                if (!f.sketch.empty() && !sk) { b.error = f.id + ": its sketch no longer exists."; return b; }
                if (sk && !follow(sk)) return b;
                TopoDS_Shape flat;
                std::vector<FaceRec> named;
                if (const std::string err = buildPlanarSurface(f, sk, b.shape, b.faces, s, flat, named); !err.empty()) { b.error = err; return b; }
                built[f.id] = {flat, named, Op::NewBody};
                addSeparateBody(b.shape, b.faces, flat, named);
                continue;
            }
            // Fill Surface and Blend Surface: a surface body of its own that continues the faces beside its edges (patch.h).
            if (f.kind == Kind::FillSurface || f.kind == Kind::BlendSurface) {
                for (const std::vector<PlaneRef>* refs : {&f.planeRefs, &f.planeRefs2})
                    for (const PlaneRef& r : *refs) {
                        if (r.key.rfind(kSketchCurvePrefix, 0) != 0) continue;
                        const size_t from = std::strlen(kSketchCurvePrefix);
                        const Sketch* sk = findSketch(part, r.key.substr(from, r.key.rfind('|') - from));
                        if (sk && !follow(sk)) return b;
                    }
                TopoDS_Shape patch;
                std::vector<FaceRec> named;
                if (const std::string err = buildPatchSurface(part, f, b.shape, b.faces, s, patch, named, b.issues); !err.empty()) { b.error = err; return b; }
                built[f.id] = {patch, named, Op::NewBody};
                addSeparateBody(b.shape, b.faces, patch, named);
                continue;
            }
            // A surface Extrude, Revolve, Sweep or Loft: a surface body of its own, never merged with anything.
            // With a thickness, its original surface is made the same way, and kept aside until the wall is in: the wall ends
            // on the part as it was before this feature.
            const bool fromCurves = f.kind == Kind::Extrude || f.kind == Kind::Revolve || f.kind == Kind::Sweep || f.kind == Kind::Loft;
            const int makes = fromCurves ? thinMakes(f) : 0;
            struct Beside { // surfaces beside the wall, added at the end of this step, whichever way it ends
                Build& b; TopoDS_Shape shape; std::vector<FaceRec> faces; bool ready = false;
                ~Beside() { if (ready && !shape.IsNull()) addSeparateBody(b.shape, b.faces, shape, faces); }
            } beside{b};
            if (fromCurves && (makes ? (makes & Feature::kThinOriginal) != 0 : f.surface)) {
                const Feature& whole = f;
                Feature plain = whole;
                if (makes) {
                    plain.surface = true; plain.thin = false; plain.capEnds = false;
                    if (plain.draftOn || plain.draft2On) b.issues.push_back({Issue::Warn, f.id + ": the draft tilts the wall and its sides. The original surface stays straight."});
                    plain.draftOn = plain.draft2On = false;
                }
                const Feature& f = plain;
                std::vector<const Sketch*> sketches;
                for (const std::string& id : f.kind == Kind::Loft ? f.sections : std::vector<std::string>{f.sketch}) {
                    const Sketch* sk = findSketch(part, id);
                    if (!sk) { b.error = f.id + (f.kind == Kind::Loft ? ": one of its sketches no longer exists." : ": choose a sketch."); return b; }
                    if (!follow(sk)) return b;
                    sketches.push_back(sk);
                }
                const Sketch* path = f.kind == Kind::Sweep ? findSketch(part, f.path) : nullptr;
                if (path && !follow(path)) return b;
                double outside[6];
                const bool useOutside = f.kind == Kind::Revolve && !f.planeRefs.empty();
                if (useOutside) {
                    std::vector<PlaneRef> refs = {f.planeRefs[0]};
                    std::string why;
                    if (!computeAxis(part, refs, b.shape, b.faces, b.planes, b.axes, s, outside, outside + 3, &why)) { b.error = f.id + ": " + why; return b; }
                    for (int i = 0; i < 3; ++i) outside[i] *= s;
                    b.revolveAxes[f.id] = {outside[0], outside[1], outside[2], outside[3], outside[4], outside[5]};
                }
                std::vector<TopoDS_Wire> guides;
                if (!sweepGuides(guides)) return b;
                LoftOptions loft;
                if (!loftOptions(loft)) return b;
                loft.thin = 0;
                Feature effective = f;
                EndTarget endTarget, otherTarget;
                Feature other; // its second side, when it has one
                double startShift = 0;
                bool both = f.kind == Kind::Extrude && hasSide2(f);
                if (f.kind == Kind::Extrude) { // its start and ends, as the solid's
                    turnExtrude(effective, *sketches[0]);
                    TopoDS_Shape on;
                    Feature given = effective;
                    extrudeStart(effective, *sketches[0], b.shape, b.faces, b.planes, b.axes, b.resolved, s, b.issues, on);
                    if (!on.IsNull()) b.issues.push_back({Issue::Warn, f.id + ": a surface can't start on a curved or slanted face, so it starts from its sketch plane."});
                    startShift = effective.startOffset;
                    const_cast<Feature&>(whole).startOffset = plain.startOffset = f.dirRefs.empty() ? startShift : std::nan("");
                    extrudeEnd(effective, *sketches[0], b.shape, b.faces, b.planes, s, b.issues, &endTarget);
                    if (effective.endType == Feature::EndUpToNext) endTarget.shape = endTarget.next;
                    if (both) {
                        given.c = std::copysign(given.c, effective.c); // the second side goes the other way from where the first turned out to go
                        other = secondSide(given);
                        other.startOffset = startShift;
                        const size_t had = b.issues.size();
                        extrudeEnd(other, *sketches[0], b.shape, b.faces, b.planes, s, b.issues, &otherTarget);
                        for (size_t i = had; i < b.issues.size(); ++i) if (b.issues[i].msg.rfind(f.id + ": ", 0) == 0) b.issues[i].msg.insert(f.id.size() + 2, "its second side: ");
                        if (other.endType == Feature::EndUpToNext) otherTarget.shape = otherTarget.next;
                        if (other.c * effective.c >= 0) { // both the same way: the longer one covers them
                            if (std::abs(other.c) > std::abs(effective.c)) { effective = other; endTarget = otherTarget; }
                            both = false;
                        }
                    }
                }
                std::string err;
                if (both) { // whole walls from one end to the other, cut back by what each side goes up to
                    const Feature side[2] = {effective, other};
                    double depth[2] = {effective.c, other.c};
                    EndTarget* target[2] = {&endTarget, &otherTarget};
                    if (f.capEnds && !(endTarget.shape.IsNull() && otherTarget.shape.IsNull())) b.issues.push_back({Issue::Warn, f.id + ": an end that goes up to something isn't capped: what it goes up to closes it."});
                    for (;;) {
                        Feature one = side[0], two = side[1];
                        one.c = depth[0]; two.c = depth[1];
                        effective = one;
                        spanSides(effective, two, startShift);
                        sketchFaces.clear();
                        err = buildSurfaceFeature(effective, sketches, path, nullptr, s, prim, sketchFaces, &guides, &loft);
                        if (!err.empty() || (endTarget.shape.IsNull() && otherTarget.shape.IsNull())) break;
                        int missed = 0;
                        err = trimToSurface(f, one, *sketches[0], s, prim, sketchFaces, endTarget.shape, b.issues, &two, otherTarget.shape, &missed);
                        if (err != "next") break;
                        for (int k = 0; k < 2; ++k) { // a side that runs past its target: the whole surface body it's on, then a depth
                            EndTarget& t = *target[k];
                            if (!(missed & (1 << k))) continue;
                            const bool said = k && endMirrors(f) && (missed & 1); // the mirrored side misses as the first did
                            const bool carry = t.wide.IsNull() && !t.extended.IsNull();
                            t.shape = carry ? t.extended : t.wide;
                            (carry ? t.extended : t.wide).Nullify();
                            if (carry && !said) b.issues.push_back({Issue::Info, f.id + kCarriedOn});
                            if (!t.shape.IsNull()) continue;
                            const bool flat = !std::isnan(t.flat);
                            const double plain = std::abs(k && !endMirrors(f) ? f.c2 : f.c);
                            if (!flat && !said) b.issues.push_back({Issue::Warn, f.id + (k ? ": its second side: part" : ": part") + " of its profile misses what it goes up to, so it uses a depth of " + std::to_string(plain) + "."});
                            depth[k] = flat ? t.flat : std::copysign(plain, side[k].c);
                        }
                    }
                } else err = buildSurfaceFeature(effective, sketches, path, useOutside ? outside : nullptr, s, prim, sketchFaces, &guides, &loft);
                if (!both && err.empty() && !endTarget.shape.IsNull()) {
                    err = stopAtTarget(f, effective, *sketches[0], s, prim, sketchFaces, endTarget, b.issues);
                    if (err == "next") {
                        const bool flat = !std::isnan(endTarget.flat);
                        if (!flat) b.issues.push_back({Issue::Warn, f.id + ": part of its profile misses what it goes up to, so it uses a depth of " + std::to_string(f.c) + "."});
                        effective.c = flat ? endTarget.flat : f.c;
                        sketchFaces.clear();
                        err = buildSurfaceFeature(effective, sketches, path, nullptr, s, prim, sketchFaces, &guides, &loft);
                    } else if (err.empty() && f.capEnds) b.issues.push_back({Issue::Warn, f.id + ": only its start is capped. What it goes up to closes its end."});
                    if (err.empty() && prim.IsNull()) continue;
                }
                if (!loft.rings.empty()) b.loftRings[f.id] = loft.rings;
                if (!err.empty()) { b.error = err; return b; }
                if (!isValid(prim)) b.issues.push_back({Issue::Warn, f.id + ": the kernel calls this surface flawed. It's kept so you can see it."});
                if (makes) { // the wall comes next, and has these names when it's made
                    if (makes & Feature::kThinWall)
                        for (FaceRec& r : sketchFaces) for (std::string* name : {&r.id, &r.root}) if (name->rfind(f.id + "/", 0) == 0) *name = f.id + "/original" + name->substr(f.id.size());
                    beside.shape = prim; beside.faces = sketchFaces;
                    prim.Nullify(); sketchFaces.clear();
                    if (!(makes & ~Feature::kThinOriginal)) beside.ready = true;
                }
                if (!makes || beside.ready) {
                built[f.id] = {makes ? beside.shape : prim, makes ? beside.faces : sketchFaces, Op::NewBody};
                if (!makes) addSeparateBody(b.shape, b.faces, prim, sketchFaces);
                continue;
                }
            }
            // Split Line, as in SolidWorks: the sketch's curves go out along its normal (one way or both) as a thin curtain,
            // and every face of the chosen solids the curtain crosses is cut along it. The solid stays one solid; its skin is
            // split and put back together. A face cut in pieces gives each piece a name of its own,
            // <split line>/<face's name>/s<n>, so each can carry its own material, seams and UV island.
            // Intersection (splitType kSplitIntersection), as SolidWorks: no sketch; the curtain is the chosen bodies
            // themselves (splitTools, a face root per body), a surface or a solid passing through the faces, which are cut
            // where it crosses them. The cutting body stays in the part and is never split itself.
            if (f.kind == Kind::SplitLine) {
                const bool byBodies = f.splitType == Feature::kSplitIntersection;
                const Sketch* sk = byBodies ? nullptr : findSketch(part, f.sketch);
                if (!byBodies && !sk) { b.issues.push_back({Issue::Warn, f.id + ": choose a sketch to split with."}); continue; }
                if (!byBodies && !follow(sk)) return b;
                if (b.shape.IsNull()) { b.issues.push_back({Issue::Warn, f.id + ": there's nothing to split yet."}); continue; }
                TopoDS_Shape solids, sheets;
                std::vector<FaceRec> solidFaces, sheetFaces;
                splitBodies(b.shape, b.faces, solids, solidFaces, sheets, sheetFaces);
                BRep_Builder bb;
                TopoDS_Compound curtain;
                bb.MakeCompound(curtain);
                TopTools_IndexedMapOfShape toolSolids, toolSheets; // bodies that cut: kept as they are
                if (byBodies) {
                    const std::set<std::string> toolRoots(f.splitTools.begin(), f.splitTools.end());
                    auto holds = [&](const TopoDS_Shape& body, const std::vector<FaceRec>& recs) {
                        TopTools_IndexedMapOfShape map;
                        TopExp::MapShapes(body, TopAbs_FACE, map);
                        for (const FaceRec& r : recs) if (map.Contains(r.face) && toolRoots.count(r.root)) return true;
                        return false;
                    };
                    bool anyTool = false;
                    for (TopExp_Explorer e(solids, TopAbs_SOLID); e.More(); e.Next())
                        if (holds(e.Current(), solidFaces)) { toolSolids.Add(e.Current()); for (TopExp_Explorer sh(e.Current(), TopAbs_SHELL); sh.More(); sh.Next()) bb.Add(curtain, sh.Current()); anyTool = true; }
                    for (TopExp_Explorer e(sheets, TopAbs_SHELL); e.More(); e.Next()) if (holds(e.Current(), sheetFaces)) { toolSheets.Add(e.Current()); bb.Add(curtain, e.Current()); anyTool = true; }
                    for (TopExp_Explorer e(sheets, TopAbs_FACE, TopAbs_SHELL); e.More(); e.Next()) if (holds(e.Current(), sheetFaces)) { toolSheets.Add(e.Current()); bb.Add(curtain, e.Current()); anyTool = true; }
                    if (!anyTool) { b.issues.push_back({Issue::Info, f.id + ": pick the surface or body that cuts through the faces."}); continue; }
                } else {
                    std::vector<std::pair<int, TopoDS_Shape>> curves;
                    if (const std::string err = sketchCurveEdges(*sk, s, 0, curves); !err.empty()) { b.error = f.id + ": " + err; return b; }
                    if (curves.empty()) { b.issues.push_back({Issue::Warn, f.id + ": its sketch has no curves."}); continue; }
                    Bnd_Box box;
                    BRepBndLib::Add(b.shape, box);
                    for (const auto& c : curves) BRepBndLib::Add(c.second, box);
                    const double reach = 2 * std::sqrt(box.SquareExtent()) + 1e-6;
                    const gp_Vec normal(sketchNormal(*sk));
                    for (const auto& c : curves) {
                        TopoDS_Shape from = c.second;
                        gp_Vec way = normal * reach;
                        if (f.splitWay == Feature::kSplitBackward) way.Reverse();
                        if (f.splitWay == Feature::kSplitBoth) {
                            gp_Trsf back;
                            back.SetTranslation(-normal * reach);
                            from = BRepBuilderAPI_Transform(c.second, back, true).Shape();
                            way = normal * (2 * reach);
                        }
                        BRepPrimAPI_MakePrism prism(from, way);
                        if (prism.IsDone()) bb.Add(curtain, prism.Shape());
                    }
                }
                const std::set<std::string> targets(f.splitTargets.begin(), f.splitTargets.end());
                const std::set<std::string> onlyFaces(f.splitFaces.begin(), f.splitFaces.end());
                std::set<std::string> facesFound;
                TopoDS_Shape out, sheetsOut;
                std::vector<FaceRec> outFaces, sheetsOutFaces;
                // The bodies that cut, when they're to be used up: set aside, and put back if they cut nothing.
                struct Aside { TopoDS_Shape body; std::vector<FaceRec> faces; bool solid; };
                std::vector<Aside> usedTools;
                bool cutSomething = false;
                // Each body on its own, solid or surface, as SolidWorks splits both: a solid's shells are put back as a
                // solid, a surface body's as an open shell. A body that does the cutting stays whole.
                auto splitOne = [&](const TopoDS_Shape& body, const std::vector<FaceRec>& recs, bool isSolid) -> bool {
                    TopoDS_Shape& into = isSolid ? out : sheetsOut;
                    std::vector<FaceRec>& intoFaces = isSolid ? outFaces : sheetsOutFaces;
                    TopTools_IndexedMapOfShape map;
                    TopExp::MapShapes(body, TopAbs_FACE, map);
                    std::vector<FaceRec> own;
                    bool chosen = targets.empty();
                    for (const FaceRec& r : recs) if (map.Contains(r.face)) { own.push_back(r); chosen = chosen || targets.count(r.root); }
                    if (toolSolids.Contains(body) || toolSheets.Contains(body)) {
                        if (f.splitUseTools) { usedTools.push_back({body, own, isSolid}); return true; }
                        chosen = false;
                    }
                    // Faces to split: the curtain cut down to where it crosses those faces. Those edges split them
                    // and nothing else; a neighbor only gains a vertex where a cut ends on its edge, so the skin stays
                    // closed.
                    TopoDS_Compound cuts;
                    bb.MakeCompound(cuts);
                    bool anyCut = false;
                    if (chosen && !onlyFaces.empty()) {
                        for (const FaceRec& r : own) {
                            if (!onlyFaces.count(r.root)) continue;
                            facesFound.insert(r.root);
                            BRepAlgoAPI_Section sec(r.face, curtain, false);
                            sec.ComputePCurveOn1(true);
                            sec.Build();
                            if (!sec.IsDone()) continue;
                            for (TopExp_Explorer ed(sec.Shape(), TopAbs_EDGE); ed.More(); ed.Next()) { bb.Add(cuts, ed.Current()); anyCut = true; }
                        }
                        chosen = anyCut;
                    }
                    if (!chosen) { addSeparateBody(into, intoFaces, body, own); return true; }
                    TopTools_ListOfShape args, tools;
                    std::vector<TopoDS_Shape> skins; // a solid's shells; a surface body's shell, or its lone face
                    for (TopExp_Explorer sh(body, TopAbs_SHELL); sh.More(); sh.Next()) skins.push_back(sh.Current());
                    if (skins.empty()) skins.push_back(body);
                    for (const TopoDS_Shape& skin : skins) args.Append(skin);
                    tools.Append(onlyFaces.empty() ? TopoDS_Shape(curtain) : TopoDS_Shape(cuts));
                    BRepAlgoAPI_Splitter exact, fuzzy;
                    auto run = [&](BRepAlgoAPI_Splitter& sp, double fuzz) {
                        sp.SetArguments(args);
                        sp.SetTools(tools);
                        sp.SetNonDestructive(true);
                        sp.SetRunParallel(true);
                        if (fuzz > 0) sp.SetFuzzyValue(fuzz);
                        sp.Build();
                    };
                    run(exact, 0);
                    BRepAlgoAPI_Splitter* used = &exact;
                    auto anyCutBy = [&](BRepAlgoAPI_Splitter& sp) {
                        for (const TopoDS_Shape& skin : skins)
                            for (TopExp_Explorer fe(skin, TopAbs_FACE); fe.More(); fe.Next()) if (sp.Modified(fe.Current()).Extent() > 1) return true; // in pieces, not just given inner edges
                        return false;
                    };
                    // As booleans do: once more with a fuzzy tolerance when nothing was cut, for a cut along an exact
                    // contact (a surface drawn on another's border, as a sketch On and Tangent to its projection makes).
                    if (!anyCutBy(exact) && exact.IsDone() && !exact.HasErrors()) { run(fuzzy, 1e-5); used = &fuzzy; }
                    BRepAlgoAPI_Splitter& split = *used;
                    if (byBodies && split.IsDone() && !split.HasErrors()) {
                        // Each face still whole, also when others of its body were cut: a face is only cut in two by a line from
                        // edge to edge. Where the surfaces cross but the crossing stops inside the face, say how far short it
                        // ends, as SolidWorks refuses that too.
                        const bool someCut = anyCutBy(split);
                        Bnd_Box reach;
                        BRepBndLib::Add(curtain, reach);
                        double shortBy = 0;
                        std::vector<std::string> shortFaces;
                        gp_Pnt shortAt;
                        for (const FaceRec& r : own) {
                            if ((!onlyFaces.empty() && !onlyFaces.count(r.root)) || split.Modified(r.face).Extent() > 1) continue;
                            Bnd_Box box;
                            BRepBndLib::Add(r.face, box);
                            if (box.IsOut(reach)) continue;
                            BRepAlgoAPI_Section sec(r.face, curtain, false);
                            sec.Build();
                            if (!sec.IsDone()) continue;
                            TopTools_IndexedDataMapOfShapeListOfShape ends;
                            TopExp::MapShapesAndAncestors(sec.Shape(), TopAbs_VERTEX, TopAbs_EDGE, ends);
                            const TopoDS_Wire rim = BRepTools::OuterWire(r.face);
                            for (int k = 1; k <= ends.Extent(); ++k) {
                                if (ends(k).Extent() != 1 || rim.IsNull()) continue; // a free end of the crossing
                                BRepExtrema_DistShapeShape d(ends.FindKey(k), rim);
                                if (!d.IsDone() || d.NbSolution() < 1 || d.Value() < 1e-5) continue; // on the edge, as near as the splitter takes it
                                if (std::find(shortFaces.begin(), shortFaces.end(), r.root) == shortFaces.end()) shortFaces.push_back(r.root);
                                if (d.Value() > shortBy) { shortBy = d.Value(); shortAt = d.PointOnShape1(1); }
                            }
                        }
                        if (shortBy > 0) {
                            char text[300];
                            std::snprintf(text, sizeof text, someCut ? ": it cut only part of a surface: on another of its faces the cutting surface stops %.4g inside the edge, so that face stayed whole. "
                                                                     : ": the cutting surface crosses the faces but stops %.4g inside their edge, so they can't be cut in two. "
                                          "A split line has to run from edge to edge: extend the cutting surface past the face.", shortBy / std::max(s, 1e-12));
                            Issue i{Issue::Warn, f.id + text, f.id, shortFaces, true};
                            i.at[0] = shortAt.X(); i.at[1] = shortAt.Y(); i.at[2] = shortAt.Z(); // where the crossing stops furthest inside
                            b.issues.push_back(i);
                        }
                    }
                    if (!split.IsDone() || split.HasErrors()) { b.error = f.id + (byBodies ? ": the geometry kernel couldn't split the faces along that surface." : ": the geometry kernel couldn't split the faces along the sketch."); return false; }
                    const bool cutHere = anyCutBy(split);
                    cutSomething = cutSomething || cutHere;
                    // Each shell again, from the pieces of its faces, which now share their new edges.
                    TopoDS_Shape result;
                    TopoDS_Solid solid;
                    if (isSolid) bb.MakeSolid(solid);
                    TopoDS_Compound sheetPieces;
                    bb.MakeCompound(sheetPieces);
                    int sheetCount = 0;
                    for (const TopoDS_Shape& skin : skins) {
                        TopoDS_Shell shell;
                        bb.MakeShell(shell);
                        for (TopExp_Explorer fe(skin, TopAbs_FACE); fe.More(); fe.Next()) {
                            const TopTools_ListOfShape& pieces = split.Modified(fe.Current());
                            if (pieces.IsEmpty()) bb.Add(shell, fe.Current());
                            else for (TopTools_ListOfShape::Iterator it(pieces); it.More(); it.Next()) {
                                TopoDS_Shape piece = it.Value();
                                if (piece.Orientation() != fe.Current().Orientation()) piece.Reverse(); // as the face sat in its body
                                bb.Add(shell, piece);
                            }
                        }
                        shell.Closed(isSolid);
                        if (isSolid) bb.Add(solid, shell);
                        else { bb.Add(sheetPieces, shell); ++sheetCount; }
                    }
                    if (isSolid) result = solid;
                    else if (sheetCount == 1) { TopoDS_Iterator it(sheetPieces); result = it.Value(); }
                    else result = sheetPieces;
                    std::vector<FaceRec> named = carryNames(split, result, own, f.id, b.issues);
                    // A face cut in pieces: each piece its own name, since that's what a split line is for.
                    std::map<std::string, int> before, after;
                    for (const FaceRec& r : own) ++before[r.root];
                    for (const FaceRec& r : named) ++after[r.root];
                    for (FaceRec& r : named)
                        if (after[r.root] > before[r.root]) { r.root = f.id + "/" + r.id; r.id = r.root; } // its feature stays: material, sides, seams
                    if (!isValid(result)) b.issues.push_back({Issue::Warn, f.id + (isSolid ? ": the kernel calls the split solid flawed." : ": the kernel calls the split surface flawed.") + " It's kept so you can see it."});
                    // The surface kept whole beside its split copy: it keeps its names, so the copy's uncut faces are <split line>/<face>.
                    if (f.keepSurfaces && !isSolid && cutHere) {
                        addSeparateBody(into, intoFaces, body, own);
                        result = copyBody(result, named);
                        for (FaceRec& r : named)
                            if (r.root.rfind(f.id + "/", 0) != 0) { r.root = f.id + "/" + r.root; r.id = f.id + "/" + r.id; }
                    }
                    addSeparateBody(into, intoFaces, result, named);
                    return true;
                };
                bool fine = true;
                for (TopExp_Explorer e(solids, TopAbs_SOLID); e.More() && fine; e.Next()) fine = splitOne(e.Current(), solidFaces, true);
                for (TopExp_Explorer e(sheets, TopAbs_SHELL); e.More() && fine; e.Next()) fine = splitOne(e.Current(), sheetFaces, false);
                for (TopExp_Explorer e(sheets, TopAbs_FACE, TopAbs_SHELL); e.More() && fine; e.Next()) fine = splitOne(e.Current(), sheetFaces, false);
                if (!fine) return b;
                if (!cutSomething) for (const Aside& t : usedTools) addSeparateBody(t.solid ? out : sheetsOut, t.solid ? outFaces : sheetsOutFaces, t.body, t.faces);
                for (const std::string& root : f.splitFaces)
                    if (!facesFound.count(root)) b.issues.push_back({Issue::Warn, f.id + ": the face " + root + (byBodies ? " doesn't meet the cutting surface. Extend the surface past the face." : " isn't on a body it splits any more.")});
                joinBodies(b.shape, b.faces, out, outFaces, sheetsOut, sheetsOutFaces);
                continue;
            }
            // Delete Body and Delete Face, as in SolidWorks. Each body of the part, solid or surface, is looked at on its own:
            // Delete Body drops the bodies holding one of its faces. Delete Face takes faces out of the bodies holding them:
            // open, the rest of a body's faces stay as a surface body; patched, a solid's faces around grow to close the
            // gap (the kernel's defeaturing), so a boss or a fillet goes and the solid stays a solid.
            if (f.kind == Kind::DeleteBody || f.kind == Kind::DeleteFace) {
                if (b.shape.IsNull()) { b.issues.push_back({Issue::Warn, f.id + ": there are no bodies yet."}); continue; }
                if (f.deleteRoots.empty()) continue; // nothing chosen yet: the part stays as it was
                const std::set<std::string> roots(f.deleteRoots.begin(), f.deleteRoots.end());
                std::set<std::string> seen;
                TopoDS_Shape solidsIn, sheetsIn;
                std::vector<FaceRec> solidFacesIn, sheetFacesIn;
                splitBodies(b.shape, b.faces, solidsIn, solidFacesIn, sheetsIn, sheetFacesIn);
                TopoDS_Shape solids, sheets;
                std::vector<FaceRec> solidFaces, sheetFaces;
                auto facesOf = [](const TopoDS_Shape& body, const std::vector<FaceRec>& from) {
                    TopTools_IndexedMapOfShape map;
                    TopExp::MapShapes(body, TopAbs_FACE, map);
                    std::vector<FaceRec> out;
                    for (const FaceRec& r : from) if (map.Contains(r.face)) out.push_back(r);
                    return out;
                };
                auto handle = [&](const TopoDS_Shape& body, const std::vector<FaceRec>& from, bool solid) -> bool {
                    const std::vector<FaceRec> own = facesOf(body, from);
                    std::vector<FaceRec> keep, gone;
                    for (const FaceRec& r : own) (roots.count(r.root) ? gone : keep).push_back(r);
                    for (const FaceRec& r : gone) seen.insert(r.root);
                    if (gone.empty()) { // untouched
                        if (solid) addSeparateBody(solids, solidFaces, body, own); else addSeparateBody(sheets, sheetFaces, body, own);
                        return true;
                    }
                    if (f.kind == Kind::DeleteBody) return true; // the whole body goes
                    if (solid && f.deleteMode == Feature::kDeletePatch) {
                        BRepAlgoAPI_Defeaturing df;
                        df.SetShape(body);
                        for (const FaceRec& r : gone) df.AddFaceToRemove(r.face);
                        df.SetRunParallel(true);
                        df.SetToFillHistory(true);
                        df.Build();
                        if (!df.IsDone() || df.HasErrors() || df.Shape().IsNull()) {
                            b.error = f.id + ": those faces can't be patched over: the faces around them don't meet when grown. Delete them open, or pick the faces around too.";
                            return false;
                        }
                        std::vector<FaceRec> named = carryNames(df, df.Shape(), keep, f.id, b.issues);
                        if (!isValid(df.Shape())) b.issues.push_back({Issue::Warn, f.id + ": the kernel calls the patched body flawed. It's kept so you can see it."});
                        addSeparateBody(solids, solidFaces, df.Shape(), named);
                        return true;
                    }
                    if (keep.empty()) return true; // every face went: nothing is left of it
                    // Open: the faces left, sharing their edges as before, as one shell: a surface body.
                    BRep_Builder builder;
                    TopoDS_Shell shell;
                    builder.MakeShell(shell);
                    for (const FaceRec& r : keep) builder.Add(shell, r.face);
                    shell.Closed(false);
                    addSeparateBody(sheets, sheetFaces, shell, keep);
                    return true;
                };
                bool fine = true;
                for (TopExp_Explorer e(solidsIn, TopAbs_SOLID); e.More() && fine; e.Next()) fine = handle(e.Current(), solidFacesIn, true);
                for (TopExp_Explorer e(sheetsIn, TopAbs_SHELL); e.More() && fine; e.Next()) fine = handle(e.Current(), sheetFacesIn, false);
                for (TopExp_Explorer e(sheetsIn, TopAbs_FACE, TopAbs_SHELL); e.More() && fine; e.Next()) fine = handle(e.Current(), sheetFacesIn, false);
                if (!fine) return b;
                for (const std::string& root : f.deleteRoots)
                    if (!seen.count(root)) b.issues.push_back({Issue::Warn, f.id + ": face " + root + " isn't there at this point in the history."});
                b.shape.Nullify();
                b.faces.clear();
                joinBodies(b.shape, b.faces, solids, solidFaces, sheets, sheetFaces);
                if (!b.shape.IsNull()) if (const std::string rough = roughEdges(b.shape); !rough.empty()) { b.error = f.id + ": " + rough; return b; }
                continue;
            }
            // Boolean between solid bodies, as SolidWorks' Combine: the main bodies with the tool bodies, each picked by a face
            // on it. Combine fuses them, Subtract cuts the tools out of the main bodies, Intersect keeps what they share,
            // Exclude keeps what only one of them covers (each side minus the other, as separate bodies). Every other body,
            // and the surface bodies, stay as they are. Faces keep their names through it, as in any boolean.
            if (f.kind == Kind::Boolean) {
                if (b.shape.IsNull()) { b.issues.push_back({Issue::Warn, f.id + ": there are no bodies yet."}); continue; }
                TopoDS_Shape solids, sheets;
                std::vector<FaceRec> solidFaces, sheetFaces;
                splitBodies(b.shape, b.faces, solids, solidFaces, sheets, sheetFaces);
                struct Piece { TopoDS_Shape shape; std::vector<FaceRec> faces; int side = 0; bool solid = true; }; // side: 0 left alone, 1 main, 2 tool
                std::vector<Piece> pieces;
                auto take = [&](const TopoDS_Shape& body, const std::vector<FaceRec>& recs, bool solid) {
                    TopTools_IndexedMapOfShape faces;
                    TopExp::MapShapes(body, TopAbs_FACE, faces);
                    Piece p;
                    p.shape = body;
                    p.solid = solid;
                    for (const FaceRec& r : recs) if (faces.Contains(r.face)) p.faces.push_back(r);
                    pieces.push_back(std::move(p));
                };
                for (TopExp_Explorer e(solids, TopAbs_SOLID); e.More(); e.Next()) take(e.Current(), solidFaces, true);
                for (TopExp_Explorer e(sheets, TopAbs_SHELL); e.More(); e.Next()) take(e.Current(), sheetFaces, false);
                for (TopExp_Explorer e(sheets, TopAbs_FACE, TopAbs_SHELL); e.More(); e.Next()) take(e.Current(), sheetFaces, false);
                auto mark = [&](const std::vector<std::string>& roots, int side) {
                    for (const std::string& root : roots) {
                        Piece* found = nullptr;
                        for (Piece& p : pieces) for (const FaceRec& r : p.faces) if (r.root == root) found = &p;
                        if (!found) b.issues.push_back({Issue::Warn, f.id + ": the body with face " + root + " isn't there at this point in the history."});
                        else if (found->side == 0) found->side = side;
                        else if (found->side != side) b.issues.push_back({Issue::Warn, f.id + ": a body can't be both a main body and a tool; it stays a main body."});
                    }
                };
                mark(f.boolTargets, 1);
                mark(f.boolTools, 2);
                // Surface bodies: a solid tool trims them (Subtract keeps what's outside it, Intersect what's inside),
                // as the kernel can do that exactly. A surface has no inside, so it can't be a tool, and Combine and
                // Exclude are for solids; those say what to use instead and leave the part as it was.
                bool sheetMain = false, sheetTool = false;
                for (const Piece& p : pieces) { sheetMain = sheetMain || (p.side == 1 && !p.solid); sheetTool = sheetTool || (p.side == 2 && !p.solid); }
                if (sheetTool) {
                    b.issues.push_back({Issue::Warn, f.id + ": a surface body has no inside, so it can't be a tool body. To cut a surface with another, use Split Line (Intersection), then Delete Face on the piece to drop. To join surfaces, use Knit."});
                    continue;
                }
                if (sheetMain && (f.boolOp == Feature::kBoolCombine || f.boolOp == Feature::kBoolExclude)) {
                    b.issues.push_back({Issue::Warn, f.id + ": Combine and Exclude are for solids. A surface body is trimmed by a solid with Subtract (keeps what's outside) or Intersect (keeps what's inside); surfaces are joined with Knit."});
                    continue;
                }
                TopoDS_Shape rest, main, sheetRest, sheetMainShape;
                std::vector<FaceRec> restFaces, mainFaces, toolFaces, sheetRestFaces, sheetMainFaces;
                std::vector<TopoDS_Shape> mains, tools;
                for (const Piece& p : pieces) {
                    if (p.side == 0) { if (p.solid) addSeparateBody(rest, restFaces, p.shape, p.faces); else addSeparateBody(sheetRest, sheetRestFaces, p.shape, p.faces); }
                    else if (p.side == 1 && !p.solid) addSeparateBody(sheetMainShape, sheetMainFaces, p.shape, p.faces);
                    else if (p.side == 1) { addSeparateBody(main, mainFaces, p.shape, p.faces); mains.push_back(p.shape); }
                    else { tools.push_back(p.shape); toolFaces.insert(toolFaces.end(), p.faces.begin(), p.faces.end()); }
                }
                if ((mains.empty() && !sheetMain) || tools.empty()) { // not chosen yet: the part stays as it was
                    b.issues.push_back({Issue::Info, f.id + ": pick a main body and at least one tool body."});
                    continue;
                }
                TopoDS_Shape trimmed; // the surface bodies trimmed by the tools, kept as surface bodies
                std::vector<FaceRec> trimmedFaces;
                if (sheetMain) {
                    trimmed = sheetMainShape;
                    trimmedFaces = sheetMainFaces;
                    const bool ok = f.boolOp == Feature::kBoolSubtract ? applyBoolean<BRepAlgoAPI_Cut>(trimmed, trimmedFaces, tools, toolFaces, f.id, b.issues)
                                                                       : applyBoolean<BRepAlgoAPI_Common>(trimmed, trimmedFaces, tools, toolFaces, f.id, b.issues);
                    if (!ok) { b.error = f.id + ": the geometry kernel couldn't trim the surface with those bodies. Do they cross it?"; return b; }
                }
                std::vector<FaceRec> allMainFaces = mainFaces; // for Exclude's other side
                TopoDS_Shape result = main;
                std::vector<FaceRec> resultFaces = mainFaces;
                bool done = mains.empty();
                if (!mains.empty()) switch (f.boolOp) {
                case Feature::kBoolCombine: done = applyBoolean<BRepAlgoAPI_Fuse>(result, resultFaces, tools, toolFaces, f.id, b.issues); break;
                case Feature::kBoolSubtract: done = applyBoolean<BRepAlgoAPI_Cut>(result, resultFaces, tools, toolFaces, f.id, b.issues); break;
                case Feature::kBoolIntersect: done = applyBoolean<BRepAlgoAPI_Common>(result, resultFaces, tools, toolFaces, f.id, b.issues); break;
                default: { // Exclude: the main bodies minus the tools, and the tools minus the main bodies
                    TopoDS_Shape other;
                    std::vector<FaceRec> otherFaces;
                    for (const Piece& p : pieces) if (p.side == 2) addSeparateBody(other, otherFaces, p.shape, p.faces);
                    done = applyBoolean<BRepAlgoAPI_Cut>(result, resultFaces, tools, toolFaces, f.id, b.issues) &&
                           applyBoolean<BRepAlgoAPI_Cut>(other, otherFaces, mains, allMainFaces, f.id, b.issues);
                    if (done) addSeparateBody(result, resultFaces, other, otherFaces);
                }
                }
                if (!done) { b.error = f.id + ": the geometry kernel couldn't do this boolean. Do the bodies touch or overlap?"; return b; }
                if (f.keepTools && (f.boolOp == Feature::kBoolSubtract || f.boolOp == Feature::kBoolIntersect))
                    for (const Piece& p : pieces) if (p.side == 2) addSeparateBody(rest, restFaces, p.shape, p.faces);
                // An Intersect of bodies that don't meet leaves nothing: said, and the part keeps the rest.
                auto hasFace = [](const TopoDS_Shape& sh) { return !sh.IsNull() && TopExp_Explorer(sh, TopAbs_FACE).More(); };
                const bool any = hasFace(result), anyTrimmed = hasFace(trimmed);
                if (!mains.empty() && !any) b.issues.push_back({Issue::Warn, f.id + ": nothing is left of these bodies. Do they overlap?"});
                if (sheetMain && !anyTrimmed) b.issues.push_back({Issue::Warn, f.id + ": nothing is left of the surface. Does the tool cross it?"});
                TopoDS_Shape made;
                std::vector<FaceRec> madeFaces;
                if (!mains.empty() && any) { addSeparateBody(rest, restFaces, result, resultFaces); addSeparateBody(made, madeFaces, result, resultFaces); }
                if (sheetMain && anyTrimmed) { addSeparateBody(sheetRest, sheetRestFaces, trimmed, trimmedFaces); addSeparateBody(made, madeFaces, trimmed, trimmedFaces); }
                if (!made.IsNull()) built[f.id] = {made, madeFaces, Op::NewBody};
                joinBodies(b.shape, b.faces, rest, restFaces, sheetRest, sheetRestFaces);
                if (const std::string rough = roughEdges(b.shape); !rough.empty()) { b.error = f.id + ": " + rough; return b; }
                continue;
            }
            // Thicken, Knit and Offset surface: from the part's surface bodies (and faces) to a new body.
            if (f.kind == Kind::Thicken || f.kind == Kind::Knit || f.kind == Kind::OffsetSurface) {
                if (b.shape.IsNull()) { b.issues.push_back({Issue::Warn, f.id + ": there's no surface yet."}); continue; }
                TopoDS_Shape solids, sheets, made;
                std::vector<FaceRec> solidFaces, sheetFaces, madeFaces;
                splitBodies(b.shape, b.faces, solids, solidFaces, sheets, sheetFaces);
                bool madeSolid = false;
                const std::string err = f.kind == Kind::Thicken ? applyThicken(f, s, sheets, sheetFaces, solidFaces, made, madeFaces, madeSolid, b.issues)
                                      : f.kind == Kind::Knit    ? applyKnit(f, s, sheets, sheetFaces, solidFaces, made, madeFaces, madeSolid, b.issues)
                                                                : applyOffsetSurface(f, s, sheets, sheetFaces, solidFaces, made, madeFaces, madeSolid, b.issues);
                if (!err.empty()) { b.error = err; return b; }
                if (made.IsNull()) continue; // nothing chosen yet: the part stays as it was
                built[f.id] = {made, madeFaces, madeSolid ? f.op : Op::NewBody};
                if (!madeSolid) addSeparateBody(sheets, sheetFaces, made, madeFaces);
                else if (solids.IsNull() || f.op == Op::NewBody || !touches(solids, made)) addSeparateBody(solids, solidFaces, made, madeFaces); // apart from the part: a body of its own, no boolean
                else if (!applyBoolean<BRepAlgoAPI_Fuse>(solids, solidFaces, made, madeFaces, f.id, b.issues)) { b.error = f.id + ": it couldn't be merged with the part."; return b; }
                joinBodies(b.shape, b.faces, solids, solidFaces, sheets, sheetFaces);
                if (const std::string rough = roughEdges(b.shape); !rough.empty()) { b.error = f.id + ": " + rough; return b; }
                continue;
            }
            if (f.kind == Kind::Loft) {
                std::vector<const Sketch*> sections;
                for (const std::string& id : f.sections) {
                    const Sketch* sk = findSketch(part, id);
                    if (!sk) { b.error = f.id + ": one of its sketches no longer exists."; return b; }
                    if (!follow(sk)) return b;
                    sections.push_back(sk);
                }
                LoftOptions loft;
                if (!loftOptions(loft)) return b;
                std::string err = buildLoft(f, sections, s, prim, sketchFaces, &loft);
                if (!loft.rings.empty()) b.loftRings[f.id] = loft.rings;
                if (!err.empty()) { b.error = err; return b; }
                if (!isValid(prim)) { b.error = f.id + ": the result isn't a valid solid. Do its profiles twist or cross?"; return b; }
            } else if (f.kind == Kind::Extrude || f.kind == Kind::Revolve || f.kind == Kind::Sweep) {
                const Sketch* sk = findSketch(part, f.sketch);
                if (!sk) { b.error = f.id + ": choose a sketch."; return b; }
                if (!follow(sk)) return b;
                const Sketch* path = f.kind == Kind::Sweep ? findSketch(part, f.path) : nullptr;
                if (path && !follow(path)) return b;
                // Or a projected curve's first wire as its path.
                TopoDS_Wire spineWire;
                const TopoDS_Wire* spine = nullptr;
                if (f.kind == Kind::Sweep && !path && !f.path.empty())
                    for (const Build::Curve& c : b.curves) {
                        if (c.id != f.path) continue;
                        int n = 0;
                        for (TopExp_Explorer w(c.wires, TopAbs_WIRE); w.More(); w.Next()) if (n++ == 0) spineWire = TopoDS::Wire(w.Current());
                        if (n) spine = &spineWire;
                        // A closed curve has no ends, so its start is wherever the kernel put it: it's moved to where the
                        // profile sits, since the sweep carries the profile from the path's start.
                        TopoDS_Vertex first, last;
                        if (n) TopExp::Vertices(spineWire, first, last);
                        if (n && !first.IsNull() && !last.IsNull() && BRep_Tool::Pnt(first).Distance(BRep_Tool::Pnt(last)) < 1e-6 * s + 1e-9) {
                            std::vector<std::pair<int, TopoDS_Shape>> profile;
                            Bnd_Box box;
                            if (sketchCurveEdges(*sk, s, 0, profile).empty()) for (const auto& c : profile) BRepBndLib::Add(c.second, box);
                            if (!box.IsVoid()) {
                                double x0, y0, z0, x1, y1, z1;
                                box.Get(x0, y0, z0, x1, y1, z1);
                                spineWire = closedWireFrom(spineWire, gp_Pnt((x0 + x1) / 2, (y0 + y1) / 2, (z0 + z1) / 2));
                            }
                        }
                        if (n > 1) b.issues.push_back({Issue::Warn, f.id + ": its path curve is in " + std::to_string(n) + " pieces; it follows the first."});
                    }
                std::vector<TopoDS_Wire> guides;
                if (!sweepGuides(guides)) return b;
                bool joined = false; // an extrude's two sides went in as one
                auto solidOf = [&](Feature& f, TopoDS_Shape& prim, std::vector<FaceRec>& sketchFaces) -> bool { // one side of it; false with b.error
                Feature effective = f;
                TopoDS_Shape startSurface; // a start that lies on a face or a slanted plane, rather than flat
                if (f.kind == Kind::Extrude) extrudeStart(effective, *sk, b.shape, b.faces, b.planes, b.axes, b.resolved, s, b.issues, startSurface);
                const double startShift = effective.startOffset;
                // Kept on the built feature for the depth handle: where the start is, or NaN when it lies on a surface.
                if (f.kind == Kind::Extrude) f.startOffset = startSurface.IsNull() && f.dirRefs.empty() ? startShift : std::nan("");
                EndTarget endTarget; // up to surfaces or a body that the end follows, moved by the end offset
                if (f.kind == Kind::Extrude) extrudeEnd(effective, *sk, b.shape, b.faces, b.planes, s, b.issues, &endTarget);
                if (hasSide2(f) && startSurface.IsNull()) joined = joinFlatSides(effective, f, *sk, b, s, startShift, endTarget.shape.IsNull() && (endTarget.next.IsNull() || f.op == Op::Base));
                // On a surface: the profile is built long enough to cross the surface and the surface moved by the depth,
                // and the part of it between them is kept (onSurface below).
                const double depth = effective.c;
                double draftWay = depth; // which way its own draft narrows
                gp_Dir sketchN;
                gp_XYZ sketchAt; // in meters
                if (!startSurface.IsNull()) {
                    gp_Dir X, Y;
                    gp_XYZ origin;
                    sketchPlaneAxes(*sk, X, Y, sketchN, origin);
                    const gp_XYZ from = (origin + sketchN.XYZ() * sk->offset) * s;
                    sketchAt = from;
                    Bnd_Box box;
                    BRepBndLib::Add(startSurface, box);
                    double x0, y0, z0, x1, y1, z1;
                    box.Get(x0, y0, z0, x1, y1, z1);
                    double lo = 1e300, hi = -1e300;
                    for (double x : {x0, x1}) for (double y : {y0, y1}) for (double z : {z0, z1}) {
                        const double d = (gp_XYZ(x, y, z) - from).Dot(sketchN.XYZ()) / s;
                        lo = std::min({lo, d, d + depth}); hi = std::max({hi, d, d + depth});
                    }
                    const double margin = 0.01 * (hi - lo) + 1e-3;
                    effective.startOffset = lo - margin;
                    effective.c = hi - lo + 2 * margin;
                }
                // A revolve can turn around an axis outside its sketch: one of the main axes, an axis feature or an edge.
                double outside[6];
                const bool useOutside = f.kind == Kind::Revolve && !f.planeRefs.empty();
                if (useOutside) {
                    std::vector<PlaneRef> refs = {f.planeRefs[0]};
                    std::string why;
                    if (!computeAxis(part, refs, b.shape, b.faces, b.planes, b.axes, s, outside, outside + 3, &why)) { b.error = f.id + ": " + why; return false; }
                    for (int i = 0; i < 3; ++i) outside[i] *= s;
                    b.revolveAxes[f.id] = {outside[0], outside[1], outside[2], outside[3], outside[4], outside[5]};
                }
                double stepAt = now(); // its steps' times, for the log: where an extrude's time goes
                auto step = [&](const char* what) { const double t = now(); b.featureMs.push_back({f.id + " " + what, t - stepAt}); stepAt = t; };
                std::string err = buildSketchSolid(effective, *sk, s, prim, sketchFaces, path, useOutside ? outside : nullptr, &b.issues, spine, &guides);
                step("profile");
                if (!err.empty()) { b.error = err; return false; }
                const bool primValid = isValid(prim);
                step("check");
                if (!primValid) { b.error = f.id + ": the result isn't a valid solid. Does the profile cross itself or its axis?"; return false; }
                if (!startSurface.IsNull()) {
                    err = onSurface(f, startSurface, gp_Vec(extrudeAlong(f, sketchN)) * (depth * s), sketchAt, sketchN, prim, sketchFaces, b.issues);
                    if (!err.empty()) { b.error = err; return false; }
                }
                if (f.kind == Kind::Extrude && !endTarget.shape.IsNull()) {
                    const bool body = f.endType == Feature::EndUpToBody, flat = !std::isnan(endTarget.flat);
                    err = stopAtTarget(f, effective, *sk, s, prim, sketchFaces, endTarget, b.issues);
                    if (err == "next") { // some of the profile misses the target: shown at its plain depth, as SolidWorks would refuse it
                        if (!flat) b.issues.push_back({Issue::Warn, f.id + (body ? ": part of its profile misses the body it goes up to, so it uses a depth of " : ": part of its profile misses the surfaces it goes up to, so it uses a depth of ") + std::to_string(f.c) + "."});
                        Feature plain = f;
                        plain.endType = Feature::EndDistance;
                        plain.startOffset = startShift;
                        if (flat) plain.c = endTarget.flat; // level with the flat face it goes up to
                        draftWay = plain.c;
                        sketchFaces.clear();
                        err = buildSketchSolid(plain, *sk, s, prim, sketchFaces);
                    }
                    if (!err.empty()) { b.error = err; return false; }
                    if (prim.IsNull()) return true;
                }
                if (f.kind == Kind::Extrude && f.endType == Feature::EndUpToNext && !b.shape.IsNull() && f.op != Op::Base) {
                    err = trimToNext(f, effective, *sk, s, prim, sketchFaces, endTarget.next, b.issues);
                    if (err == "next") { // some of the profile meets nothing on its way
                        b.issues.push_back({Issue::Warn, f.id + ": part of its profile meets nothing on its way, so it uses its depth."});
                        Feature plain = f;
                        plain.endType = Feature::EndDistance;
                        plain.startOffset = startShift; // from where it starts, offset or not
                        draftWay = f.c;
                        sketchFaces.clear();
                        err = buildSketchSolid(plain, *sk, s, prim, sketchFaces);
                    }
                    if (!err.empty()) { b.error = err; return false; }
                    if (prim.IsNull()) return true;
                }
                if (f.kind == Kind::Extrude && f.draftOn) { // its own draft: every wall, about where it starts
                    gp_Dir X, Y, N;
                    gp_XYZ at;
                    sketchPlaneAxes(*sk, X, Y, N, at);
                    at = (at + N.XYZ() * (sk->offset + startShift)) * s;
                    if (!startSurface.IsNull()) { // a start on a curved or slanted face: level with its middle
                        Bnd_Box box;
                        for (const FaceRec& r : sketchFaces) if (r.root.rfind(f.id + "/start", 0) == 0) BRepBndLib::Add(r.face, box);
                        if (!box.IsVoid()) at = 0.5 * (box.CornerMin().XYZ() + box.CornerMax().XYZ());
                    }
                    std::set<std::string> walls;
                    for (const FaceRec& r : sketchFaces) if (r.root.rfind(f.id + "/side/", 0) == 0) walls.insert(r.root);
                    const gp_Dir way(extrudeAlong(f, N)), pull = draftWay < 0 ? way.Reversed() : way;
                    err = tiltFaces(f.id, f.draftAngle, gp_Pln(gp_Pnt(at), draftWay < 0 ? N.Reversed() : N), pull, {walls.begin(), walls.end()}, prim, sketchFaces, b.issues);
                    if (err.empty()) if (const std::string rough = roughEdges(prim); !rough.empty()) err = f.id + ": " + rough;
                    if (!err.empty()) { b.error = err; return false; }
                }
                return true;
                };
                Feature turned = f;
                turned.surface = false; // the wall, even when only its sides are kept
                turnExtrude(turned, *sk);
                Feature first = turned;
                if (!solidOf(first, prim, sketchFaces)) return b;
                const_cast<Feature&>(f).startOffset = first.startOffset;
                if (hasSide2(f) && !joined) { // its second side built apart, then joined to the first
                    Feature back = secondSide(turned);
                    TopoDS_Shape other;
                    std::vector<FaceRec> otherFaces;
                    const size_t had = b.issues.size();
                    if (!solidOf(back, other, otherFaces)) return b;
                    if (back.endMirrored) b.issues.erase(b.issues.begin() + had, b.issues.end()); // the first side said the same
                    // Its end is the whole extrude's start. Walls drafted apart are walls of their own.
                    const bool apart = f.draftOn || back.draftOn;
                    for (FaceRec& r : otherFaces)
                        for (std::string* name : {&r.id, &r.root}) {
                            if (name->rfind(f.id + "/start", 0) == 0) *name = f.id + "/back" + name->substr(f.id.size());
                            else if (name->rfind(f.id + "/end", 0) == 0) *name = f.id + "/start" + name->substr(f.id.size() + 4);
                            else if (apart && name->rfind(f.id + "/side/", 0) == 0) *name = f.id + "/back" + name->substr(f.id.size());
                        }
                    if (prim.IsNull()) { prim = other; sketchFaces = otherFaces; }
                    else if (!other.IsNull() && !applyBoolean<BRepAlgoAPI_Fuse>(prim, sketchFaces, other, otherFaces, f.id, b.issues)) { b.error = f.id + ": its two sides couldn't be joined."; return b; }
                }
                if (prim.IsNull()) continue;
            } else {
                b.error = f.id + ": unknown feature.";
                return b;
            }
            if (makes & (Feature::kThinSide1 | Feature::kThinSide2)) {
                TopoDS_Shape sides;
                std::vector<FaceRec> sideFaces;
                wallSides(f, makes, prim, sketchFaces, sides, sideFaces);
                if (sides.IsNull()) b.issues.push_back({Issue::Warn, f.id + ": the wall has no such side to keep."});
                else addSeparateBody(beside.shape, beside.faces, sides, sideFaces);
            }
            beside.ready = true;
            if (makes && !(makes & Feature::kThinWall)) { built[f.id] = {beside.shape, beside.faces, Op::NewBody}; continue; }
            std::vector<FaceRec> named = sketchFaces;
            built[f.id] = {prim, named, f.op};
            built[f.id].beside = beside.shape; built[f.id].besideFaces = beside.faces;
            if (b.shape.IsNull() || f.op == Op::Base) {
                b.shape = prim;
                b.faces = named;
                continue;
            }
            if (f.op == Op::NewBody) { addSeparateBody(b.shape, b.faces, prim, named); continue; }
            SheetsAside aside(b.shape, b.faces); // put back at the end of this step
            if (b.shape.IsNull()) { // only surfaces so far: this is the first solid
                if (f.op == Op::Cut || f.op == Op::Intersect) { b.error = f.id + ": there's no solid to " + (f.op == Op::Cut ? "cut." : "intersect with."); return b; }
                b.shape = prim;
                b.faces = named;
                continue;
            }
            const double opAt = now();
            bool done = f.op == Op::Cut ? cutEachBody(b.shape, b.faces, prim, named, f.id, f.cutBodies, b.issues)
                      : f.op == Op::Intersect ? intersectBodies(b.shape, b.faces, prim, named, f, b.issues)
                      : f.op == Op::Exclude ? excludeBodies(b.shape, b.faces, prim, named, f, b.issues)
                                              : fuseWith(b.shape, b.faces, prim, named, f.id, f.cutBodies, b.issues);
            b.featureMs.push_back({f.id + " boolean", now() - opAt});
            const double boolAt = now();
            if (!done) { b.error = f.id + ": boolean failed."; return b; }
            if (const std::string rough = roughEdges(b.shape); !rough.empty()) { b.error = f.id + ": " + rough; return b; }
            b.featureMs.push_back({f.id + " edges", now() - boolAt});
            // A cut or an intersect can leave nothing, or a sliver with no volume, where the shapes only touch.
            // That's an empty part, not one to mesh.
            if (f.op == Op::Cut || f.op == Op::Intersect || f.op == Op::Exclude) {
                double volume = 0;
                const bool measured = volumeOf(b.shape, volume);
                Bnd_Box box;
                BRepBndLib::Add(b.shape, box);
                const double size = box.IsVoid() ? 0 : std::sqrt(box.SquareExtent());
                if (!measured && !box.IsVoid()) throw Standard_Failure("a face couldn't be measured");
                if (box.IsVoid() || std::abs(volume) < 1e-6 * size * size * size) {
                    b.error = f.id + (f.op == Op::Cut ? ": the cut leaves nothing." : f.op == Op::Exclude ? ": the shapes are the same, so excluding one from the other leaves nothing." : ": the shapes don't overlap, so their intersection is empty.");
                    return b;
                }
            }
        }
        if (stopAt < whole) {
            const std::string& id = part.features[stopAt].id;
            if (!b.measured.values.count(id)) b.measured.missing.insert({id, "it couldn't be worked out."});
            known = b.measured;
            more = true;
            return b;
        }
        // Planes or curves alone are a valid start. So is a plane or axis not worked out yet (one reference so far, or
        // a point on its line): its warning says why. Rejecting that as "empty" hid the reason and kept every plane in a
        // part without a solid from working.
        // Likewise nothing built yet, rolled back above the first feature (editing the first feature's sketch hides it).
        bool onlyReferences = true;
        const size_t upTo = part.rollback >= 0 ? std::min(part.features.size(), (size_t)part.rollback) : part.features.size();
        for (size_t k = 0; k < upTo; ++k) onlyReferences = onlyReferences && (part.features[k].kind == Kind::Plane || part.features[k].kind == Kind::Axis || part.features[k].kind == Kind::Point || part.features[k].kind == Kind::Measure || repeatsOnlyPoints(part, part.features[k]));
        if ((b.shape.IsNull() || b.faces.empty()) && b.planes.empty() && b.curves.empty() && !onlyReferences) { b.error = "The part is empty."; return b; }
        // The sketches no feature here uses still follow what they refer to, so an open or shown one is never behind until
        // it's reopened. Edges are only looked for on the whole part: on one rolled back, a later face's name can be another's.
        followed.clear();
        const bool wholePart = count == part.features.size();
        for (const Sketch& sk : part.sketches) {
            bool later = false; // a feature after the rollback uses it: it's that feature's place in the history it goes by
            for (size_t k = count; k < part.features.size() && !later; ++k) later = part.features[k].sketch == sk.id || part.features[k].path == sk.id;
            if (!later && !everFollowed.count(sk.id)) followAt(&sk, count, true, wholePart);
        }
        for (const std::string& id : input.keepMade)
            if (auto it = built.find(id); it != built.end() && !it->second.blend) b.made[id] = {it->second.shape, it->second.faces, it->second.op};
        b.ok = true;
    } catch (const Standard_Failure& e) {
        b.error = std::string("Kernel error: ") + e.GetMessageString();
    } catch (const std::exception& e) {
        b.error = e.what();
    }
    return b;
}

bool guardedCall(void (*fn)(void*), void* arg) {
    __try {
        fn(arg);
        return true;
    } __except (EXCEPTION_EXECUTE_HANDLER) {
        return false;
    }
}

bool sideBySide(size_t n, const std::function<void(size_t)>& fn) {
    if (n == 1) fn(0);
    if (n <= 1) return true;
    struct Job { const std::function<void(size_t)>* fn; size_t i; std::exception_ptr threw; bool survived = true; };
    struct Crew {
        std::vector<Job> jobs;
        std::atomic<size_t> next{0};
        int helping = 0;
        void work() {
            for (size_t k; (k = next++) < jobs.size();)
                jobs[k].survived = guardedCall([](void* a) { Job* j = (Job*)a; try { (*j->fn)(j->i); } catch (...) { j->threw = std::current_exception(); } }, &jobs[k]);
        }
    };
    // A thread a core, kept: starting them anew took longer than many of these jobs. Whoever asks works too, and only waits for
    // those already helping, so jobs within a job can't wait for each other, and there are never more at work than cores.
    struct Hands {
        std::mutex shared;
        std::condition_variable wanted, done;
        std::deque<Crew*> asked;
        const size_t cores = std::max(1u, std::thread::hardware_concurrency());
        Hands() { for (size_t t = 1; t < cores; ++t) std::thread([this] { help(); }).detach(); }
        void help() {
            std::unique_lock hold(shared);
            for (;;) {
                wanted.wait(hold, [&] { return !asked.empty(); });
                Crew* c = asked.front();
                asked.pop_front();
                ++c->helping;
                hold.unlock();
                c->work();
                hold.lock();
                if (--c->helping == 0) done.notify_all();
            }
        }
    };
    static Hands& hands = *new Hands; // never taken down: its threads end with the program
    Crew crew;
    for (size_t i = 0; i < n; ++i) crew.jobs.push_back({&fn, i});
    const size_t more = std::min(n, hands.cores) - 1;
    { std::lock_guard hold(hands.shared); hands.asked.insert(hands.asked.end(), more, &crew); }
    for (size_t i = 0; i < more; ++i) hands.wanted.notify_one();
    crew.work();
    {
        std::unique_lock hold(hands.shared);
        hands.asked.erase(std::remove(hands.asked.begin(), hands.asked.end(), &crew), hands.asked.end());
        hands.done.wait(hold, [&] { return crew.helping == 0; });
    }
    for (const Job& j : crew.jobs) if (j.threw) std::rethrow_exception(j.threw);
    return std::all_of(crew.jobs.begin(), crew.jobs.end(), [](const Job& j) { return j.survived; });
}
Build rebuild(const Part& part, RebuildCache* cache) {
    struct Job { const Part* part; RebuildCache* cache; Build out; } job{&part, cache, {}};
    const std::vector<RefPoint>* const callers = useRefPoints(nullptr);
    const std::vector<NamedPoint>* const callersNamed = useNamedPoints(nullptr);
    const Measured* const callersMeasured = useMeasured(nullptr);
    // A formula using a measurement waits for the part to be built up to it: a pass for each such measurement, in the order
    // of the history, then the whole. The cache carries each pass on from the one before, so no feature is built twice.
    bool survived = guardedCall([](void* p) {
        Job* j = (Job*)p;
        RebuildCache own;
        const std::vector<Feature>& features = j->part->features;
        const size_t measures = std::count_if(features.begin(), features.end(), [](const Feature& f) { return f.kind == Kind::Measure; });
        RebuildCache* use = j->cache ? j->cache : measures ? &own : nullptr;
        Measured known = j->part->heldMeasured;
        std::vector<std::pair<std::string, double>> spent;
        std::vector<Build::Reattached> reattached;
        for (size_t pass = 0; pass <= measures; ++pass) {
            bool more = false;
            j->out = rebuildUnguarded(*j->part, use, known, more);
            j->out.featureMs.insert(j->out.featureMs.begin(), spent.begin(), spent.end());
            j->out.reattached.insert(j->out.reattached.begin(), reattached.begin(), reattached.end());
            if (!more) return;
            spent = j->out.featureMs;
            reattached = j->out.reattached;
        }
        j->out.error = "The measurements couldn't be worked out."; // not reached: every pass settles one
    }, &job);
    useMeasured(callersMeasured);
    useRefPoints(callers);
    useNamedPoints(callersNamed);
    if (survived) {
        // Each name points at its face as the solid holds it, orientation included. A step's history (the kernel's
        // fillet, a copy) can hand back the face the other way round; the mesher takes a face's outside from its record,
        // so the user's rail came out with its whole bottom meshed inside out.
        auto asHeld = [](const TopoDS_Shape& s, std::vector<FaceRec>& faces) {
            if (s.IsNull()) return;
            TopTools_IndexedMapOfShape held;
            TopExp::MapShapes(s, TopAbs_FACE, held);
            for (FaceRec& r : faces) if (const int i = held.FindIndex(r.face); i > 0) r.face = TopoDS::Face(held(i));
        };
        asHeld(job.out.shape, job.out.faces);
        asHeld(job.out.before, job.out.beforeFaces);
        return std::move(job.out);
    }
    Build failed;
    failed.error = "The geometry kernel crashed on this edit, so it was rejected. Try a different size or edge.";
    return failed;
}

const FaceRec* faceAlongRay(const Build& b, const double origin[3], const double direction[3]) {
    if (b.before.IsNull()) return nullptr;
    try {
        IntCurvesFace_ShapeIntersector hit;
        hit.Load(b.before, 1e-7);
        hit.PerformNearest(gp_Lin(gp_Pnt(origin[0], origin[1], origin[2]), gp_Dir(direction[0], direction[1], direction[2])), 0, 1e300);
        if (!hit.IsDone() || hit.NbPnt() < 1) return nullptr;
        for (const FaceRec& r : b.beforeFaces) if (r.face.IsSame(hit.Face(1))) return &r;
    } catch (...) {}
    return nullptr;
}

} // namespace anvil
