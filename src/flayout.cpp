// Feature-built layout (v4), Docs/QuadPlan.md "Feature-built layout (v4)". Every extrude owns families of lines in its
// own coordinates: its circles' angles, its lines' positions, its heights. Each face is laid out as the grid of its own
// feature's lines, so a line is one position on every face the feature makes and nothing slants. Attachments come in
// as family positions: a junction's vertices add levels and snap the nearest columns onto them; a line of one feature
// that ends on another's face carries on across it, along that face's grid direction most across the junction. Cells
// belong to a face when they lie on the part (tested in 3D); a cell another feature's circle cuts takes that arc as its
// side. Circle caps are circle-in-square: a uniform box, each quarter of the ring paired one to one.
// Supported so far: extrudes of lines and circles. Anything else is reported, never meshed badly.
#include "layout.h"
#include <BRepAdaptor_Curve.hxx>
#include <BRepAdaptor_Surface.hxx>
#include <BRepBuilderAPI_MakeVertex.hxx>
#include <BRepClass3d_SolidClassifier.hxx>
#include <BRepClass_FaceClassifier.hxx>
#include <BRepExtrema_DistShapeShape.hxx>
#include <BRepGProp.hxx>
#include <BRep_Tool.hxx>
#include <GeomAPI_ProjectPointOnCurve.hxx>
#include <GeomAPI_ProjectPointOnSurf.hxx>
#include <GeomLProp_SLProps.hxx>
#include <TopoDS_Vertex.hxx>
#include <Geom_Curve.hxx>
#include <Geom_Surface.hxx>
#include <Geom_TrimmedCurve.hxx>
#include <gp_Circ.hxx>
#include <GProp_GProps.hxx>
#include <TopExp.hxx>
#include <TopExp_Explorer.hxx>
#include <TopTools_IndexedDataMapOfShapeListOfShape.hxx>
#include <TopTools_IndexedMapOfShape.hxx>
#include <TopoDS.hxx>
#include <algorithm>
#include <array>
#include <BRepTools.hxx>
#include <BRepTools_WireExplorer.hxx>
#include <TopoDS_Wire.hxx>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <functional>
#include <map>
#include <memory>
#include <set>

namespace anvil {
namespace {

const double kPi = 3.14159265358979323846;
struct V2 { double x = 0, y = 0; };
V2 operator+(V2 a, V2 b) { return {a.x + b.x, a.y + b.y}; }
V2 operator-(V2 a, V2 b) { return {a.x - b.x, a.y - b.y}; }
V2 operator*(V2 a, double s) { return {a.x * s, a.y * s}; }
double len(V2 a) { return std::sqrt(a.x * a.x + a.y * a.y); }
struct V3 { double x = 0, y = 0, z = 0; };
V3 operator+(V3 a, V3 b) { return {a.x + b.x, a.y + b.y, a.z + b.z}; }
V3 operator-(V3 a, V3 b) { return {a.x - b.x, a.y - b.y, a.z - b.z}; }
V3 operator*(V3 a, double s) { return {a.x * s, a.y * s, a.z * s}; }
double dot3(V3 a, V3 b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
double len3(V3 a) { return std::sqrt(dot3(a, a)); }
V3 cross3(V3 a, V3 b) { return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x}; }
V3 unit(V3 a) { const double l = len3(a); return l > 0 ? a * (1 / l) : a; }
V3 v3(const gp_Pnt& p) { return {p.X(), p.Y(), p.Z()}; }
V3 v3(const gp_XYZ& p) { return {p.X(), p.Y(), p.Z()}; }
double wrapPi(double a) { while (a <= -kPi) a += 2 * kPi; while (a > kPi) a -= 2 * kPi; return a; }

// A profile entity, in its feature's sketch coordinates (meters).
struct Ent {
    int id = 0;
    bool circle = false;
    V2 a, b;          // a line's ends
    V2 c; double r = 0; // a circle
    bool arc = false;     // an arc: centre c, radius r, counter-clockwise from angle a0 to a1 (a1 > a0, unwrapped)
    double a0 = 0, a1 = 0;
    // A free curve (Bezier, NURBS, ellipse, equation): a polyline through the sketch's own points along it; its position
    // is the fraction of its length, its count follows how far it turns.
    bool poly = false;
    std::vector<V2> pl;
    std::vector<double> cum; // length fraction at each polyline point
    double turn = 0;         // total turning, radians
    bool curved() const { return circle || arc; }
    V2 pt(double s) const {
        if (curved()) return c + V2{std::cos(s), std::sin(s)} * r;
        if (poly) {
            s = std::clamp(s, 0.0, 1.0);
            const size_t k = std::min<size_t>(std::upper_bound(cum.begin(), cum.end(), s) - cum.begin(), cum.size() - 1);
            if (k == 0) return pl.front();
            const double f = (s - cum[k - 1]) / std::max(cum[k] - cum[k - 1], 1e-300);
            return pl[k - 1] + (pl[k] - pl[k - 1]) * f;
        }
        return a + (b - a) * s;
    } // at a position
};
// An extrude: its frame, profile and families of lines.
struct Feat {
    std::string id;
    std::string base; // the original feature's id: copies (patterns, mirrors) share its lines
    V3 O, X, Y, D;
    int sides = 24;
    std::vector<Ent> ents;
    std::map<int, std::vector<double>> pos;     // per entity: circle angles in (-pi, pi], line positions in [0, 1]
    std::map<int, std::set<long long>> pinned;  // positions set by a junction (not to be snapped again)
    std::set<int> blocked;                      // circles that took a block of another feature's grid: their columns are its corners
    std::map<int, int> blockedBy;               // ... and the feature whose grid they took
    std::map<int, int> blockedBy2;              // ... and a second one (a hole through both walls of a tube)
    bool blockedOn(int ent, int host) const {
        auto it = blockedBy.find(ent); if (it != blockedBy.end() && it->second == host) return true;
        auto jt = blockedBy2.find(ent); return jt != blockedBy2.end() && jt->second == host;
    }
    std::map<int, std::vector<std::pair<double, double>>> voids; // per entity: position ranges a block took (no lines inside)
    std::vector<std::pair<double, double>> hvoids;               // height ranges a block took
    std::map<int, std::set<long long>> keep;                     // ... except the block's own lines
    std::set<long long> hkeep;
    std::map<int, std::set<long long>> given;                    // positions another feature carried in: not passed on
    std::set<long long> hgiven;
    std::vector<double> heights;
    // Position lines ended inside their wall (a thin strip only needed near a feature): per entity, by key(position),
    // the heights between which the line exists. Lines not listed run the whole height.
    std::map<int, std::map<long long, std::pair<double, double>>> ext;
    bool spans(int e, double v, double h0, double h1) const {
        auto it = ext.find(e); if (it == ext.end()) return true;
        auto jt = it->second.find(std::llround(v * 1e7)); if (jt == it->second.end()) return true;
        const double eps = 1e-9;
        return jt->second.first <= h0 + eps && jt->second.second >= h1 - eps;
    }
    // A revolve: its "height" is the angle round axis (A, U), from the sketch plane's side R0 towards W = U x R0. Its
    // profile coordinates are a point turned back into the sketch plane. D is zero (it has no direction).
    bool rev = false, closed = false; // closed: a full turn, its heights wrap
    bool lockH = false;               // its rows are set (a revolve that took a block): nothing adds more
    int revBlockedBy = -1;            // ... the feature whose face it took a block of
    V3 A, U, R0, W;
    double angle = 0;
    V2 plane(V3 q) const { const V3 d = q - O; return {dot3(d, X), dot3(d, Y)}; }
    V2 uv(V3 p) const {
        if (!rev) return plane(p);
        const V3 w = p - A; const double ax = dot3(w, U); const V3 r = w - U * ax;
        return plane(A + U * ax + R0 * len3(r));
    }
    double h(V3 p) const {
        if (!rev) return dot3(p - O, D);
        const V3 w = p - A; const V3 r = w - U * dot3(w, U);
        double a = std::atan2(dot3(r, W), dot3(r, R0));
        if (a < 0) a += 2 * 3.14159265358979323846;
        if (closed && a > 2 * 3.14159265358979323846 - 1e-9) a = 0;
        return a;
    }
    V3 at(V2 u, double hh) const {
        const V3 q = O + X * u.x + Y * u.y;
        if (!rev) return q + D * hh;
        const V3 w = q - A; const double ax = dot3(w, U); const V3 r = w - U * ax; const double rr = dot3(r, R0); // r lies along R0
        return A + U * ax + (R0 * std::cos(hh) + W * std::sin(hh)) * rr;
    }
    // The direction a row runs across at p: along D for an extrude, round the axis for a revolve.
    V3 rowAcross(V3 p) const { if (!rev) return D; const V3 w = p - A; return unit(cross3(U, w - U * dot3(w, U))); }
    const Ent* ent(int id_) const { for (const Ent& e : ents) if (e.id == id_) return &e; return nullptr; }
};

// A face: its feature, and whether it's a wall (of an entity) or a cap at a height.
struct FaceInfo {
    int feat = -1;
    bool wall = false;
    int ent = 0;
    TopoDS_Face face;
    std::string root;
    // An edge blend (fillet, chamfer) between the faces named ra and rb: a strip along their old edge.
    bool blend = false, fillet = false, corner = false; // corner: where blends meet, not along one edge
    int blendSides = 24;
    std::string ra, rb;
};

// One side of a patch, in its face's domain: a line, or an arc of a circle (centre, radius, angles from a to b).
struct Side {
    bool arc = false;
    V2 a, b;
    V2 c; double r = 0, a0 = 0, a1 = 0;
    int circleSides = 24;
    std::function<V2(double)> fn; // a general curve in the domain (an intersection of two features), t in [0, 1]
    double target = 0;            // its count, when fn is set
    double perUnit = 0;           // a wall side along a free curve: count per unit of its domain x
};
struct Patch {
    std::function<V3(V2)> map;     // the face's domain to the part
    std::function<V3(V2)> normal;
    V2 c[4];
    Side s[4];                      // side k from corner k to k+1
    // A patch in 3D (blends, cells a blend rounds): sides are 3D curves from corner k to k+1 (kernel edges sampled by
    // their own parameter, so a neighbour using the same edge gets the same points), the inside a Coons fill projected
    // onto the face.
    bool in3d = false;
    std::function<V3(double)> s3[4];
    std::function<V3(V3)> proj, normal3;
};

// A circle of one feature meeting the wall of another across its axis (a boss on a tube, a branch, a hole in a tube's
// side): the circle takes a block of the wall's grid, and their meeting curve is a side of the ring and of the
// circle's wall.
struct WallBlock {
    int host = -1, hostEnt = 0, guest = -1, guestEnt = 0;
    double L = 1;                 // the host's domain x to length (its radius, or its line's length)
    double sc = 0, hc = 0;        // the block's middle, in the host's domain
    double bs = 0, bh = 0;        // its half size, in the host's domain
    double ghMid = 0;             // the guest's height along its axis where it meets the wall (picks the root)
    bool guestAbove = true;       // the guest's wall lies beyond the curve along its axis
    double gh0 = 0, gh1 = 0;      // the curve's range of guest heights
    int k = 1;                    // host cells along each side of the block
    std::vector<double> gang;     // the guest's 4k angles, paired one to one with the block's outline from its corner 0
};

// A closed outline of lines and arcs of one feature (a slot, a pocket) inside a straight cap of another: it takes a block
// of the cap's grid, and a ring pairs the block's outline nodes with the outline's own, in order.
struct CapBlock {
    int host = -1, guest = -1;
    V2 blo, bhi;                    // in the host's sketch coordinates
    std::vector<V2> nodes;          // the outline's nodes, counter-clockwise, in the host's coordinates
    std::vector<char> pieceArc;     // the piece from node i to i + 1: an arc (centre, radius) or a line
    std::vector<V2> pieceC;
    std::vector<double> pieceR;
};

// A revolve whose axis goes square into a flat face of another feature (a drilled hole): its rim on that face takes a
// block of the face's grid, its rows are the block's four corners' angles.
struct RevBlock {
    int host = -1, guest = -1, hostEnt = -1; // hostEnt: the wall's curve, -1 on a cap
    TopoDS_Face face;   // the host face
    V3 c; double r = 0; // the rim
    V2 lo, hi;          // the block, in the host face's domain
    V3 corner[4];       // the block's corners
};

// A closed curve on a wall that runs along none of its lines (a fillet's ring where a cone or a ball meets a ball): it
// takes a block of the wall's grid, ks by kh of its cells, none of its lines inside; a ring of quads joins the block's
// outline nodes to as many nodes on the curve, each at its outline node's direction from the block's middle.
struct RingBlock {
    int host = -1, hostEnt = 0;
    double s0 = 0, h0 = 0, bs = 0, bh = 0; // the block's corner and size in the host's domain (h0 may be below 0)
    int ks = 1, kh = 1;
    std::vector<V2> outline;               // 2 (ks + kh) nodes, counter-clockwise from the corner
    std::vector<V3> nodes;                 // the curve's nodes, paired with the outline's
    std::vector<V2> nodeDom;
    std::vector<double> nodeLp;            // their places along the loop samples
    struct Sample { int edge = 0; double u = 0; };
    std::vector<Sample> samples;           // the loop, in order, at its own edges' parameters
    std::vector<TopoDS_Edge> edges;
};

struct Builder {
    const Part& part;
    const Build& build;
    LayoutReport& rep;
    double size = 1, tol = 1e-9;
    std::vector<Feat> feats;
    std::vector<FaceInfo> faces;
    std::vector<Patch> patches;
    std::vector<std::pair<size_t, std::string>> patchOwner; // first patch of each face, for debug output
    std::vector<std::pair<size_t, int>> patchFace;          // ... and the face's place in build.faces
    std::vector<WallBlock> wblocks;
    std::vector<RingBlock> ringblocks;
    std::vector<CapBlock> cblocks;
    std::vector<RevBlock> rblocks;
    // Kernel edges split at their middle: a cell a blend rounds needs a node there, and so then does every face along
    // the same chord (a blend strip's rows, a four-sided piece's opposite side). Found by laying out until it settles.
    TopTools_IndexedMapOfShape splitEdges;
    bool splitGrew = false;
    bool isSplit(const TopoDS_Edge& e) const { return splitEdges.Contains(e); }
    void needSplit(const TopoDS_Edge& e) { if (!e.IsNull() && !splitEdges.Contains(e)) { splitEdges.Add(e); splitGrew = true; } }
    // Points faces put on a kernel edge besides its ends (a cut cell's crossings and middles): a strip along that edge
    // whose rail follows neither face's lines takes its nodes from here. Grows like the splits.
    std::vector<std::pair<TopoDS_Edge, std::vector<V3>>> railPts;
    void addRailPt(const TopoDS_Edge& e, V3 p) {
        if (e.IsNull()) return;
        for (auto& [k, v] : railPts) if (k.IsSame(e)) { for (V3 q : v) if (len3(q - p) < tol * 100) return; v.push_back(p); splitGrew = true; return; }
        railPts.push_back({e, {p}}); splitGrew = true;
    }
    std::vector<V3> railPtsOf(const TopoDS_Edge& e) const { for (const auto& [k, v] : railPts) if (k.IsSame(e)) return v; return {}; }
    // Edges between two blend strips split in thirds instead of halves: the third at the edge's first vertex joins the
    // rail there, which changes both strips' parity (each strip's rails must differ by an even count). Strips found odd
    // are remembered, so the next pass picks the edge they share.
    TopTools_IndexedMapOfShape thirdEdges;
    // Strips whose ends hold short edges or thirds take one row per half (2 rows), as do strips sharing an end edge
    // with one: a short edge is one segment on its other face, and two strips split their shared end edge alike.
    std::set<std::string> thinStrips;
    std::vector<V3> mendAt; // for the strip being paired: rail ends that a piece of an end edge made (flat corners)
    std::set<std::string> oddStrips;
    const bool support = std::getenv("ANVIL_SUPPORT") != nullptr; // support loops, for a subdivision cage
    const FaceInfo* faceByRoot(const std::string& r) const { for (const FaceInfo& I : faces) if (I.root == r) return &I; return nullptr; }
    // The face of that name touching face f (a name can belong to several pieces of a split face).
    const FaceInfo* faceByRootTouching(const std::string& r, const TopoDS_Face& f) const {
        for (const FaceInfo& I : faces) if (I.root == r && !sharedEdge(I.face, f).IsNull()) return &I;
        return nullptr;
    }
    std::unique_ptr<BRepClass3d_SolidClassifier> cls;
    bool failed = false;
    std::string why;
    Builder(const Part& p, const Build& b, LayoutReport& r) : part(p), build(b), rep(r) {}
    void fail(const std::string& w) { if (!failed) { failed = true; why = w; } }

    // On this face (in it or on its edge), not just on the part: coplanar faces of two features share a plane.
    const TopoDS_Face* cur = nullptr;
    // The layout asks again about the same points on every pass, and each answer is slow: they are kept.
    std::map<std::pair<std::pair<const void*, size_t>, std::array<long long, 3>>, bool> onKnown;
    const std::atomic<bool>* cancel = nullptr;
    bool on(V3 p) {
        if (cancel && *cancel) { fail("cancelled"); return false; }
        const double s = 1 / (size * 1e-8);
        const std::pair<std::pair<const void*, size_t>, std::array<long long, 3>> k{{cur ? (const void*)cur->TShape().get() : nullptr, cur ? cur->Location().HashCode() : 0}, {std::llround(p.x * s), std::llround(p.y * s), std::llround(p.z * s)}};
        if (auto it = onKnown.find(k); it != onKnown.end()) return it->second;
        return onKnown[k] = onSlow(p);
    }
    bool onSlow(V3 p) {
        if (cur) {
            BRepClass_FaceClassifier fc(*cur, gp_Pnt(p.x, p.y, p.z), size * 1e-5);
            const TopAbs_State st = fc.State();
            if (st != TopAbs_IN && st != TopAbs_ON) return false;
            // The face classifier can misread a face bounded by a closed free curve (a cone cut by a fillet ring): a
            // point inside the solid is off every face. The solid classifier can misread too, so when they disagree the
            // distance to the face decides.
            cls->Perform(gp_Pnt(p.x, p.y, p.z), size * 1e-5);
            if (cls->State() != TopAbs_IN) return true;
            BRepExtrema_DistShapeShape d(BRepBuilderAPI_MakeVertex(gp_Pnt(p.x, p.y, p.z)).Vertex(), *cur);
            return d.IsDone() && d.Value() < size * 1e-5;
        }
        cls->Perform(gp_Pnt(p.x, p.y, p.z), size * 1e-6);
        if (cls->State() == TopAbs_ON) return true;
        BRepExtrema_DistShapeShape d(BRepBuilderAPI_MakeVertex(gp_Pnt(p.x, p.y, p.z)).Vertex(), build.shape);
        return d.IsDone() && d.Value() < size * 1e-5;
    }

    // --- reading ---
    bool read() {
        GProp_GProps g; BRepGProp::VolumeProperties(build.shape, g);
        size = std::cbrt(std::max(g.Mass(), 1e-30));
        tol = size * 1e-6;
        cls = std::make_unique<BRepClass3d_SolidClassifier>(build.shape);
        const Part& P = build.resolved;
        const double scale = P.scale;
        if (const char* d = std::getenv("ANVIL_LAYOUTDEBUG"); d && std::string(d) == "2") for (const FaceRec& fr : build.faces) std::printf("    face %s\n", fr.root.c_str());
        for (const FaceRec& fr : build.faces) {
            // A copy (mirror, pattern) is named "<feature>/<n>/<original root>", maybe several deep: the original
            // feature, moved. Its lines are the original's, moved with it.
            std::string root = fr.root, prefix;
            std::array<double, 12> M{1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0};
            for (;;) {
                const size_t s1 = root.find('/'); if (s1 == std::string::npos) break;
                const size_t s2 = root.find('/', s1 + 1); if (s2 == std::string::npos) break;
                auto it = build.copyMoves.find(root.substr(0, s2));
                if (it == build.copyMoves.end()) break;
                const std::array<double, 12>& A = it->second; std::array<double, 12> R{}; // M = M * A
                for (int r = 0; r < 3; ++r) for (int c = 0; c < 4; ++c) { double v = c == 3 ? M[r * 4 + 3] : 0; for (int k = 0; k < 3; ++k) v += M[r * 4 + k] * A[k * 4 + c]; R[r * 4 + c] = v; }
                M = R; prefix += root.substr(0, s2 + 1); root = root.substr(s2 + 1);
            }
            auto movP = [&M](V3 p) { return V3{M[0] * p.x + M[1] * p.y + M[2] * p.z + M[3], M[4] * p.x + M[5] * p.y + M[6] * p.z + M[7], M[8] * p.x + M[9] * p.y + M[10] * p.z + M[11]}; };
            auto movD = [&M](V3 p) { return V3{M[0] * p.x + M[1] * p.y + M[2] * p.z, M[4] * p.x + M[5] * p.y + M[6] * p.z, M[8] * p.x + M[9] * p.y + M[10] * p.z}; };
            const size_t slash = root.find('/');
            const std::string fid = root.substr(0, slash);
            const Feature* f = findFeature(P, fid);
            if (f && (f->kind == Kind::Fillet || f->kind == Kind::Chamfer)) {
                const std::string rest = root.substr(slash + 1);
                const size_t bar = rest.find(" | ");
                FaceInfo I; I.face = fr.face; I.root = fr.root; I.blend = true; I.fillet = f->kind == Kind::Fillet; I.blendSides = f->sides;
                if (bar == std::string::npos) I.corner = true;
                else { I.ra = rest.substr(0, bar); I.rb = rest.substr(bar + 3); }
                faces.push_back(I);
                continue;
            }
            if (!f || (f->kind != Kind::Extrude && f->kind != Kind::Revolve)) { fail("a face not made by an extrude or a revolve (" + fr.root + "): not yet"); return false; }
            if (f->kind == Kind::Revolve && !f->planeRefs.empty() && !build.revolveAxes.count(fid)) { fail("a revolve whose outside axis wasn't recorded"); return false; }
            int fi = -1;
            for (size_t k = 0; k < feats.size(); ++k) if (feats[k].id == prefix + fid) fi = (int)k;
            if (fi < 0) {
                const Sketch* s = findSketch(P, f->sketch);
                if (!s) { fail("an extrude without its sketch"); return false; }
                Feat F; F.id = prefix + fid; F.base = fid; F.sides = f->sides;
                // A closed loop of quads round a disc (a cap, a ball's pole) needs an even count: an odd one goes up by one.
                if (F.sides % 2) { ++F.sides; if (rep.note.find(fid + ":") == std::string::npos) rep.note += (rep.note.empty() ? "" : ", ") + fid + ": " + std::to_string(f->sides) + " sides made " + std::to_string(F.sides); }
                gp_Dir X, Y, N; gp_XYZ base;
                sketchPlaneAxes(*s, X, Y, N, base);
                F.O = movP(v3((base + N.XYZ() * s->offset) * scale)); F.X = movD(v3(X.XYZ())); F.Y = movD(v3(Y.XYZ())); F.D = movD(v3(N.XYZ()));
                for (const SkEntity& e : s->entities) {
                    if (e.construction) continue;
                    Ent E; E.id = e.id;
                    const SkPoint* p0 = findPoint(*s, e.p0);
                    if (e.type == SkType::Circle && p0) { E.circle = true; E.c = {p0->x * scale, p0->y * scale}; E.r = e.r * scale; }
                    else if (e.type == SkType::Line && p0) { const SkPoint* p1 = findPoint(*s, e.p1); if (!p1) continue; E.a = {p0->x * scale, p0->y * scale}; E.b = {p1->x * scale, p1->y * scale}; }
                    else if (e.type == SkType::Arc && p0) {
                        const SkPoint* p1 = findPoint(*s, e.p1); const SkPoint* p2 = findPoint(*s, e.p2);
                        if (!p1 || !p2) continue;
                        E.arc = true; E.c = {p0->x * scale, p0->y * scale};
                        E.a = {p1->x * scale, p1->y * scale}; E.b = {p2->x * scale, p2->y * scale};
                        // The kernel turns an arc from p1 to p2 about the sketch's normal N. When the sketch's X x Y
                        // points the other way (the main planes), that's clockwise in sketch coordinates.
                        if (dot3(cross3(v3(X.XYZ()), v3(Y.XYZ())), v3(N.XYZ())) < 0) std::swap(E.a, E.b);
                        E.r = len(E.a - E.c);
                        E.a0 = std::atan2(E.a.y - E.c.y, E.a.x - E.c.x);
                        double sp = std::fmod(std::atan2(E.b.y - E.c.y, E.b.x - E.c.x) - E.a0 + 4 * kPi, 2 * kPi);
                        if (sp < 1e-9) sp = 2 * kPi;
                        E.a1 = E.a0 + sp;
                    }
                    else if (e.type == SkType::Bezier || e.type == SkType::Nurbs || e.type == SkType::Ellipse || e.type == SkType::Equation) {
                        std::vector<std::pair<double, double>> out;
                        skCurvePolyline(*s, e, out);
                        if (out.size() < 2) { fail("a free curve that can't be sampled"); return false; }
                        E.poly = true;
                        for (auto [x, y] : out) E.pl.push_back(V2{x * scale, y * scale});
                        double L = 0; E.cum.push_back(0);
                        for (size_t k = 1; k < E.pl.size(); ++k) { L += len(E.pl[k] - E.pl[k - 1]); E.cum.push_back(L); }
                        for (double& v : E.cum) v /= std::max(L, 1e-300);
                        for (size_t k = 1; k + 1 < E.pl.size(); ++k) {
                            const V2 d0 = E.pl[k] - E.pl[k - 1], d1 = E.pl[k + 1] - E.pl[k];
                            E.turn += std::abs(std::atan2(d0.x * d1.y - d0.y * d1.x, d0.x * d1.x + d0.y * d1.y));
                        }
                        E.a = E.pl.front(); E.b = E.pl.back();
                    }
                    else { fail("a profile curve of an unknown kind"); return false; }
                    F.ents.push_back(E);
                }
                if (f->kind == Kind::Revolve) {
                    // In the sketch's own (unmoved) frame, then moved: a mirror turns the other way.
                    const V3 O0 = v3((base + N.XYZ() * s->offset) * scale), X0 = v3(X.XYZ()), Y0 = v3(Y.XYZ());
                    V3 a0, U0;
                    if (auto it = build.revolveAxes.find(fid); it != build.revolveAxes.end()) {
                        a0 = {it->second[0], it->second[1], it->second[2]}; U0 = unit(V3{it->second[3], it->second[4], it->second[5]});
                    } else {
                        const SkEntity* ax = findEntity(*s, f->axis);
                        const SkPoint* q0 = ax ? findPoint(*s, ax->p0) : nullptr; const SkPoint* q1 = ax ? findPoint(*s, ax->p1) : nullptr;
                        if (!ax || ax->type != SkType::Line || !q0 || !q1) { fail("a revolve without a sketch line for its axis"); return false; }
                        a0 = O0 + X0 * (q0->x * scale) + Y0 * (q0->y * scale);
                        U0 = unit(O0 + X0 * (q1->x * scale) + Y0 * (q1->y * scale) - a0);
                    }
                    V3 R00{};
                    for (const Ent& E : F.ents) {
                        std::vector<V2> pts;
                        if (E.circle) pts = {E.c + V2{E.r, 0}, E.c + V2{-E.r, 0}, E.c + V2{0, E.r}, E.c + V2{0, -E.r}};
                        else if (E.poly) pts = E.pl;
                        else if (E.arc) pts = {E.a, E.b, E.pt((E.a0 + E.a1) / 2)};
                        else pts = {E.a, E.b};
                        for (V2 p : pts) { // the profile's own points (the side of the axis it lies on)
                            const V3 w = O0 + X0 * p.x + Y0 * p.y - a0, r = w - U0 * dot3(w, U0);
                            if (len3(r) > len3(R00)) R00 = r;
                        }
                    }
                    if (len3(R00) < 1e-12) { fail("a revolve whose profile lies on its axis"); return false; }
                    R00 = unit(R00);
                    const V3 W0 = cross3(U0, R00);
                    F.rev = true; F.D = {0, 0, 0};
                    F.A = movP(a0); F.U = movD(U0); F.R0 = movD(R00); F.W = movD(W0);
                    F.angle = f->a * kPi / 180;
                    F.closed = f->a >= 360 - 1e-9;
                    const int n = F.closed ? F.sides : std::max(1, (int)std::lround(F.angle * F.sides / (2 * kPi)));
                    for (int k = 0; k < n + (F.closed ? 0 : 1); ++k) F.heights.push_back(F.angle * k / n);
                }
                for (const Ent& E : F.ents) {
                    std::vector<double>& v = F.pos[E.id];
                    if (E.circle) { for (int k = 0; k < F.sides; ++k) v.push_back(wrapPi(2 * kPi * k / F.sides)); std::sort(v.begin(), v.end()); }
                    else if (E.arc) { const int n = std::max(1, (int)std::lround((E.a1 - E.a0) * F.sides / (2 * kPi))); for (int k = 0; k <= n; ++k) v.push_back(E.a0 + (E.a1 - E.a0) * k / n); }
                    else if (E.poly) { const int n = std::max(1, (int)std::lround(E.turn * F.sides / (2 * kPi))); for (int k = 0; k <= n; ++k) v.push_back((double)k / n); }
                    else v = {0.0, 1.0};
                }
                feats.push_back(F);
                fi = (int)feats.size() - 1;
            }
            FaceInfo I; I.feat = fi; I.face = fr.face; I.root = fr.root;
            const std::string role = root.substr(slash + 1);
            if (role.rfind("side/e", 0) == 0) { I.wall = true; I.ent = std::atoi(role.c_str() + 6); if (!feats[fi].ent(I.ent)) { fail("a wall of an unknown profile curve"); return false; } }
            else if (role == "start" || role == "end") I.wall = false;
            else { fail("a face of an extrude that isn't a wall or a cap (" + root + ")"); return false; }
            faces.push_back(I);
        }
        rep.regions = (int)faces.size();
        rep.profiles = (int)feats.size();
        return true;
    }

    // --- families ---
    double param(const Ent& E, V2 p) const { // a circle's angle, a line's position
        if (E.circle) return std::atan2(p.y - E.c.y, p.x - E.c.x);
        if (E.arc) { const double m = (E.a0 + E.a1) / 2; return m + wrapPi(std::atan2(p.y - E.c.y, p.x - E.c.x) - m); }
        if (E.poly) {
            double best = 1e300, bs = 0;
            for (size_t k = 1; k < E.pl.size(); ++k) {
                const V2 a = E.pl[k - 1], d = E.pl[k] - a;
                const double t = std::clamp(((p.x - a.x) * d.x + (p.y - a.y) * d.y) / std::max(d.x * d.x + d.y * d.y, 1e-300), 0.0, 1.0);
                const double dd = len(a + d * t - p);
                if (dd < best) { best = dd; bs = E.cum[k - 1] + (E.cum[k] - E.cum[k - 1]) * t; }
            }
            return bs;
        }
        const V2 d = E.b - E.a; return ((p.x - E.a.x) * d.x + (p.y - E.a.y) * d.y) / std::max(d.x * d.x + d.y * d.y, 1e-300);
    }
    double distTo(const Ent& E, V2 p) const {
        if (E.circle) return std::abs(len(p - E.c) - E.r);
        if (E.arc) { const double s = param(E, p); if (s >= E.a0 && s <= E.a1) return std::abs(len(p - E.c) - E.r); return std::min(len(p - E.a), len(p - E.b)); }
        if (E.poly) return len(E.pt(param(E, p)) - p);
        const double t = std::clamp(param(E, p), 0.0, 1.0); return len(E.a + (E.b - E.a) * t - p);
    }
    long long key(double v) const { return std::llround(v * 1e7); }
    bool same(const Ent& E, double a, double b) const { return E.circle ? std::abs(wrapPi(a - b)) < 1e-7 : std::abs(a - b) < 1e-7; }
    // Inside a range a block took (strictly).
    bool inVoid(const Feat& F, const Ent& E, double v) const {
        auto it = F.voids.find(E.id);
        if (it == F.voids.end()) return false;
        if (auto kt = F.keep.find(E.id); kt != F.keep.end() && kt->second.count(key(v))) return false;
        for (auto [a, b] : it->second) {
            if (E.circle) { const double d = std::fmod(v - a + 4 * kPi, 2 * kPi); if (d > 1e-7 && d < b - a - 1e-7) return true; }
            else if (v > a + 1e-7 && v < b - 1e-7) return true;
        }
        return false;
    }
    bool inHVoid(const Feat& F, double h) const {
        if (F.hkeep.count(std::llround(h / (tol * 10)))) return false;
        for (auto [a, b] : F.hvoids) if (h > a + tol * 10 && h < b - tol * 10) return true;
        return false;
    }
    // A junction's position: the nearest free position within half a step moves onto it, else it's added.
    bool pin(Feat& F, const Ent& E, double v) {
        if (inVoid(F, E, v)) return false;
        std::vector<double>& ps = F.pos[E.id];
        for (double p : ps) if (same(E, p, v)) { F.pinned[E.id].insert(key(v)); return false; }
        const double step = E.curved() ? 2 * kPi / F.sides : 1.0;
        int best = -1; double bd = 1e300;
        for (size_t k = 0; k < ps.size(); ++k) {
            if (F.pinned[E.id].count(key(ps[k]))) continue;
            const double d = E.circle ? std::abs(wrapPi(ps[k] - v)) : std::abs(ps[k] - v);
            if (d < bd) { bd = d; best = (int)k; }
        }
        if (E.curved() && best >= 0 && bd < step / 2) ps[best] = v; else ps.push_back(v);
        std::sort(ps.begin(), ps.end());
        F.pinned[E.id].insert(key(v));
        return true;
    }
    bool addPos(Feat& F, const Ent& E, double v) { // a carried line: added exactly
        std::vector<double>& ps = F.pos[E.id];
        if (E.arc ? (v < E.a0 - 1e-9 || v > E.a1 + 1e-9) : (!E.circle && (v < -1e-9 || v > 1 + 1e-9))) return false;
        if (inVoid(F, E, v)) return false;
        for (double p : ps) if (same(E, p, v)) return false;
        ps.push_back(v); std::sort(ps.begin(), ps.end());
        if (carrying) F.given[E.id].insert(key(v));
        return true;
    }
    bool addHeight(Feat& F, double h) {
        if (F.lockH || inHVoid(F, h)) return false;
        for (double x : F.heights) { double d = std::abs(x - h); if (F.closed) d = std::min(d, 2 * kPi - d); if (d < (F.rev ? 1e-7 : tol * 10)) return false; }
        F.heights.push_back(h); std::sort(F.heights.begin(), F.heights.end());
        if (carrying) F.hgiven.insert(std::llround(h / (tol * 10)));
        return true;
    }

    // Copies of one feature lay out alike: their lines are the union of all of theirs (in each one's own coordinates,
    // the same values). Without this, a line carried into one copy comes back into the next turned, and never settles.
    void syncCopies() {
        std::map<std::string, std::vector<Feat*>> groups;
        for (Feat& F : feats) groups[F.base].push_back(&F);
        for (auto& [b, fs] : groups) {
            if (fs.size() < 2) continue;
            Feat& M = *fs[0];
            for (size_t k = 1; k < fs.size(); ++k) {
                Feat& C = *fs[k];
                for (const Ent& E : M.ents) {
                    for (double v : C.pos[E.id]) { bool have = false; for (double w : M.pos[E.id]) if (same(E, v, w)) { have = true; break; } if (!have) M.pos[E.id].push_back(v); }
                    for (long long kk : C.pinned[E.id]) M.pinned[E.id].insert(kk);
                    for (long long kk : C.given[E.id]) M.given[E.id].insert(kk);
                    if (C.blocked.count(E.id)) M.blocked.insert(E.id);
                }
                for (double h : C.heights) addHeight(M, h);
                for (long long kk : C.hgiven) M.hgiven.insert(kk);
            }
            for (const Ent& E : M.ents) std::sort(M.pos[E.id].begin(), M.pos[E.id].end());
            std::sort(M.heights.begin(), M.heights.end());
            for (size_t k = 1; k < fs.size(); ++k) { fs[k]->pos = M.pos; fs[k]->pinned = M.pinned; fs[k]->heights = M.heights; fs[k]->given = M.given; fs[k]->hgiven = M.hgiven; }
        }
    }
    // Inside a straight profile, a grid line at x (along Y) crosses every line of the profile running along X, so each
    // of them gets it (and likewise for y): the caps draw it across, and the walls on both sides must have it.
    void spreadStraight() {
        for (Feat& F : feats) {
            if (F.rev) continue;
            bool straight = true;
            for (const Ent& E : F.ents) { if (E.curved() || E.poly) { straight = false; break; } const V2 d = E.b - E.a; if (std::abs(d.x) > 1e-9 * len(d) && std::abs(d.y) > 1e-9 * len(d)) { straight = false; break; } }
            if (!straight) continue;
            for (int ax = 0; ax < 2; ++ax) { // ax 0: entities along X carry x values
                std::vector<std::pair<double, bool>> vals; // value, given
                auto along = [ax](const Ent& E) { const V2 d = E.b - E.a; return ax == 0 ? std::abs(d.y) < 1e-9 * len(d) : std::abs(d.x) < 1e-9 * len(d); };
                auto co = [ax](V2 p) { return ax == 0 ? p.x : p.y; };
                for (const Ent& E : F.ents) if (along(E)) for (double t : F.pos[E.id]) vals.push_back({co(E.a + (E.b - E.a) * t), F.given[E.id].count(key(t)) > 0});
                for (const Ent& E : F.ents) {
                    if (!along(E)) continue;
                    const double a = co(E.a), b = co(E.b);
                    for (auto [v, g] : vals) {
                        if (v <= std::min(a, b) + tol * 10 || v >= std::max(a, b) - tol * 10) continue;
                        carrying = g;
                        addPos(F, E, (v - a) / (b - a));
                        carrying = false;
                    }
                }
            }
        }
    }
    size_t lineCount() const { size_t n = 0; for (const Feat& F : feats) { n += F.heights.size(); for (const auto& [k, v] : F.pos) n += v.size(); } return n; }

    // --- blocks on walls ---
    bool onFace(const TopoDS_Face& f, V3 p) const {
        BRepClass_FaceClassifier fc(f, gp_Pnt(p.x, p.y, p.z), size * 1e-5);
        return fc.State() == TopAbs_IN || fc.State() == TopAbs_ON;
    }
    // The guest's lines at angle th (along its axis) against the host's wall surface: guest heights of the hits.
    std::vector<double> wallRoots(const WallBlock& B, double th) const {
        const Feat& F = feats[B.host]; const Ent& H = *F.ent(B.hostEnt);
        const Feat& G = feats[B.guest]; const Ent& E = *G.ent(B.guestEnt);
        const V3 q = G.at(E.c + V2{std::cos(th), std::sin(th)} * E.r, 0);
        const V2 u0 = F.uv(q), d{dot3(G.D, F.X), dot3(G.D, F.Y)};
        std::vector<double> ts;
        if (H.circle) {
            const V2 w = u0 - H.c;
            const double A = d.x * d.x + d.y * d.y, Bq = 2 * (w.x * d.x + w.y * d.y), C = w.x * w.x + w.y * w.y - H.r * H.r;
            if (A < 1e-18) return ts;
            double disc = Bq * Bq - 4 * A * C;
            if (disc < 0) { if (disc > -1e-9 * Bq * Bq - 1e-24) disc = 0; else return ts; } // a tangent line
            for (double sg : {-1.0, 1.0}) ts.push_back((-Bq + sg * std::sqrt(disc)) / (2 * A));
        } else {
            const V2 e = H.b - H.a, n{-e.y, e.x};
            const double den = n.x * d.x + n.y * d.y;
            if (std::abs(den) < 1e-12 * len(n)) return ts;
            ts.push_back((n.x * (H.a.x - u0.x) + n.y * (H.a.y - u0.y)) / den);
        }
        return ts;
    }
    V3 guestPt(const WallBlock& B, double th, double t) const {
        const Feat& G = feats[B.guest]; const Ent& E = *G.ent(B.guestEnt);
        return G.at(E.c + V2{std::cos(th), std::sin(th)} * E.r, t);
    }
    // Where the guest's line at th meets the wall: the hit nearest where the guest meets it.
    double hitH(const WallBlock& B, double th) const {
        double best = B.ghMid, bd = 1e300;
        for (double t : wallRoots(B, th)) if (std::abs(t - B.ghMid) < bd) { bd = std::abs(t - B.ghMid); best = t; }
        return best;
    }
    V2 hostDomain(const WallBlock& B, V3 p, double around) const {
        const Feat& F = feats[B.host]; const Ent& H = *F.ent(B.hostEnt);
        double s = param(H, F.uv(p));
        if (H.circle) s = around + wrapPi(s - around);
        return {s, F.h(p)};
    }
    V3 hostPoint(const WallBlock& B, V2 d) const {
        const Feat& F = feats[B.host]; const Ent& H = *F.ent(B.hostEnt);
        return H.circle ? F.at(H.c + V2{std::cos(d.x), std::sin(d.x)} * H.r, d.y) : F.at(H.a + (H.b - H.a) * d.x, d.y);
    }
    // A circle of one feature whose line along its axis meets another feature's wall all the way round (a boss on a
    // tube, a branch, a hole into a side) takes a block of that wall's grid, as on a cap: the wall's columns and
    // rows are pinned at a box round the meeting curve, none run inside it, and the circle's columns are the box's
    // corners. The box: the curve's extent plus 0.4 of the circle's radius on every side (as on a cap).
    void wallBlocks() {
        // Where each circle's lines along its axis meet a wall all the way round.
        struct Meet { WallBlock B; double s0 = 0, s1 = 0, h0 = 0, h1 = 0; std::vector<double> th, tt; std::vector<const TopoDS_Face*> gf; };
        std::vector<Meet> meets;
        auto onAny = [&](const std::vector<const TopoDS_Face*>& fs, V3 p) { for (const TopoDS_Face* f : fs) if (onFace(*f, p)) return true; return false; };
        for (size_t fi = 0; fi < feats.size(); ++fi) {
            Feat& F = feats[fi];
            if (F.rev) continue; // revolves: not yet
            for (const Ent& H : F.ents) {
                if (H.arc) continue; // arcs as hosts: not yet
                std::vector<const TopoDS_Face*> hf;
                for (const FaceInfo& I : faces) if (I.feat == (int)fi && I.wall && I.ent == H.id) hf.push_back(&I.face);
                if (hf.empty()) continue;
                for (size_t gi = 0; gi < feats.size(); ++gi) {
                    if (gi == fi) continue;
                    Feat& G = feats[gi];
                    if (G.rev || std::abs(dot3(G.D, F.D)) > 1e-7) continue; // across the wall's axis only, so far
                    for (const Ent& E : G.ents) {
                        if (!E.circle || G.blocked.count(E.id)) continue;
                        Meet M;
                        for (const FaceInfo& I : faces) if (I.feat == (int)gi && I.wall && I.ent == E.id) M.gf.push_back(&I.face);
                        if (M.gf.empty()) continue;
                        WallBlock& B = M.B; B.host = (int)fi; B.hostEnt = H.id; B.guest = (int)gi; B.guestEnt = E.id;
                        const int ns = 48;
                        M.th.resize(ns); M.tt.resize(ns);
                        int hits = 0;
                        for (int k = 0; k < ns; ++k) {
                            M.th[k] = wrapPi(2 * kPi * k / ns);
                            int n = 0;
                            for (double t : wallRoots(B, M.th[k])) { const V3 p = guestPt(B, M.th[k], t); if (onAny(hf, p) && onAny(M.gf, p)) { M.tt[k] = t; ++n; } }
                            if (n == 1) ++hits;
                        }
                        if (hits != ns) continue; // not all the way round: not a guest of this wall (or a case for later)
                        double g0 = 1e300, g1 = -1e300, sum = 0;
                        for (double t : M.tt) { g0 = std::min(g0, t); g1 = std::max(g1, t); sum += t; }
                        B.ghMid = sum / ns; B.gh0 = g0; B.gh1 = g1;
                        const double around = param(H, F.uv(guestPt(B, M.th[0], M.tt[0])));
                        M.s0 = M.h0 = 1e300; M.s1 = M.h1 = -1e300;
                        for (int k = 0; k < ns; ++k) {
                            const V2 d = hostDomain(B, guestPt(B, M.th[k], M.tt[k]), around);
                            M.s0 = std::min(M.s0, d.x); M.s1 = std::max(M.s1, d.x); M.h0 = std::min(M.h0, d.y); M.h1 = std::max(M.h1, d.y);
                        }
                        B.L = H.circle ? H.r : len(H.b - H.a);
                        B.guestAbove = onAny(M.gf, guestPt(B, M.th[0], g1 + size * 1e-3));
                        meets.push_back(M);
                    }
                }
            }
        }
        // One block per meeting; a circle meeting two coaxial walls (a hole through a tube) gets the same block on both,
        // so the tube's ends pair one to one and the hole's wall runs straight from one ring to the other.
        std::vector<char> done(meets.size(), 0);
        for (size_t i = 0; i < meets.size(); ++i) {
            if (done[i]) continue;
            std::vector<Meet*> grp;
            for (size_t j = i; j < meets.size(); ++j) if (!done[j] && meets[j].B.guest == meets[i].B.guest && meets[j].B.guestEnt == meets[i].B.guestEnt) { grp.push_back(&meets[j]); done[j] = 1; }
            if (grp.size() > 2) { fail("a circle meeting more than two walls: not yet"); return; }
            Feat& G = feats[grp[0]->B.guest];
            const Ent& E = *G.ent(grp[0]->B.guestEnt);
            // The reference: the outermost wall (largest radius); the others' ranges are taken into its coordinates.
            std::sort(grp.begin(), grp.end(), [](const Meet* a, const Meet* b) { return a->B.L > b->B.L; });
            Meet& R = *grp[0];
            Feat& FR = feats[R.B.host]; const Ent& HR = *FR.ent(R.B.hostEnt);
            double s0 = R.s0, s1 = R.s1, h0 = R.h0, h1 = R.h1, Lmin = R.B.L;
            std::vector<double> hoff(grp.size(), 0.0); // a wall's heights minus the reference's
            for (size_t q = 1; q < grp.size(); ++q) {
                Meet& M = *grp[q];
                Feat& F = feats[M.B.host]; const Ent& H = *F.ent(M.B.hostEnt);
                const V3 ca = FR.at(HR.c, 0), cb = F.at(H.c, 0), dc = cb - ca;
                if (!HR.circle || !H.circle || dot3(F.D, FR.D) < 1 - 1e-7 || len3(dc - FR.D * dot3(dc, FR.D)) > tol * 100 || F.sides != FR.sides) { fail("a circle meeting two walls that aren't coaxial circles with the same sides: not yet"); return; }
                const V3 probe = FR.at(HR.c + V2{HR.r, 0}, 0);
                if (std::abs(wrapPi(param(HR, FR.uv(probe)) - param(H, F.uv(probe)))) > 1e-7) { fail("coaxial walls whose angles don't line up: not yet"); return; }
                hoff[q] = dot3(FR.O - F.O, F.D);
                const double around = (R.s0 + R.s1) / 2;
                s0 = std::min(s0, around + wrapPi(M.s0 - around)); s1 = std::max(s1, around + wrapPi(M.s1 - around));
                h0 = std::min(h0, M.h0 - hoff[q]); h1 = std::max(h1, M.h1 - hoff[q]);
                Lmin = std::min(Lmin, M.B.L);
            }
            // The block: k of the host's own cells each way, the fewest that leave a quarter of the radius round the
            // curve (a tight block keeps the ring's quads square), so the host's spacing doesn't change and the guest's
            // count follows the host (the modeller's rule: match the host's segments).
            const double fw = s1 - s0, fh = h1 - h0;
            int k = std::max(1, (int)std::lround(G.sides / 4.0));
            double step = 0;
            if (HR.circle) { step = 2 * kPi / FR.sides; k = std::max(1, (int)std::ceil((fw + 0.5 * E.r / Lmin) / step - 1e-9)); }
            else step = (fw + 0.8 * E.r / R.B.L) / k; // a flat wall has no step of its own
            const double bw = k * step;
            const double bh = std::clamp(bw * R.B.L, fh + 0.5 * E.r, fh + 2.0 * E.r);
            const double sc = (s0 + s1) / 2, hc = (h0 + h1) / 2;
            s0 = sc - bw / 2; h0 = hc - bh / 2;
            if (!HR.circle && (s0 < -1e-9 || s0 + bw > 1 + 1e-9)) { fail("a block past the side of a wall: not yet"); return; }
            if (HR.circle && bw > kPi) { fail("a block wider than half a wall: not yet"); return; }
            if (HR.circle) s0 = wrapPi(s0);
            std::vector<double> gang;
            double g0 = 1e300, g1 = -1e300;
            for (size_t q = 0; q < grp.size(); ++q) {
                Meet& M = *grp[q];
                WallBlock& B = M.B;
                Feat& F = feats[B.host]; const Ent& H = *F.ent(B.hostEnt);
                const double hh0 = h0 + hoff[q], hh1 = hh0 + bh, ss1 = s0 + bw;
                if (!F.heights.empty() && (hh0 < F.heights.front() - tol * 10 || hh1 > F.heights.back() + tol * 10)) { fail("a block past the end of a wall: not yet"); return; }
                B.sc = s0; B.bs = bw; B.hc = hh0; B.bh = bh; B.k = k; // stored as corner and size
                // The host: k + 1 columns and rows across the block, none other inside it.
                std::vector<double> cols, rows;
                for (int j = 0; j <= k; ++j) { cols.push_back(H.circle ? wrapPi(s0 + bw * j / k) : s0 + bw * j / k); rows.push_back(hh0 + bh * j / k); }
                for (double v : cols) F.keep[H.id].insert(key(v));
                for (double h : rows) F.hkeep.insert(std::llround(h / (tol * 10)));
                F.voids[H.id].push_back({s0, ss1});
                F.hvoids.push_back({hh0, hh1});
                std::vector<double>& hp = F.pos[H.id];
                hp.erase(std::remove_if(hp.begin(), hp.end(), [&](double v) { return inVoid(F, H, v); }), hp.end());
                for (double v : cols) if (!pin(F, H, v)) F.pinned[H.id].insert(key(v));
                F.heights.erase(std::remove_if(F.heights.begin(), F.heights.end(), [&](double h) { return inHVoid(F, h); }), F.heights.end());
                for (double h : rows) { F.heights.erase(std::remove_if(F.heights.begin(), F.heights.end(), [&](double x) { return std::abs(x - h) < tol * 10; }), F.heights.end()); F.heights.push_back(h); }
                std::sort(F.heights.begin(), F.heights.end());
                // The guest: 4k columns, a block corner's projection (on the outermost wall) at every k-th, evenly between.
                if (q == 0) {
                    const V2 corner[4] = {{s0, hh0}, {ss1, hh0}, {ss1, hh1}, {s0, hh1}};
                    double ca[4];
                    for (int c = 0; c < 4; ++c) { const V2 g = G.uv(hostPoint(B, corner[c])); ca[c] = std::atan2(g.y - E.c.y, g.x - E.c.x); }
                    for (int c = 0; c < 4; ++c) { const double d = wrapPi(ca[(c + 1) % 4] - ca[c]); for (int j = 0; j < k; ++j) gang.push_back(wrapPi(ca[c] + d * j / k)); }
                }
                B.gang = gang;
                g0 = std::min(g0, B.gh0); g1 = std::max(g1, B.gh1);
                if (std::getenv("ANVIL_LAYOUTDEBUG")) std::printf("    wall block: %s on %s, %d cells a side, angles %.1f..%.1f deg, heights %.2f..%.2f mm, guest %s the curve\n", G.id.c_str(), F.id.c_str(), k, s0 * 180 / kPi, ss1 * 180 / kPi, hh0 * 1e3, hh1 * 1e3, B.guestAbove ? "above" : "below");
                wblocks.push_back(B);
            }
            std::vector<double>& gp = G.pos[E.id];
            gp = gang; G.pinned[E.id].clear();
            for (double a : gp) G.pinned[E.id].insert(key(a));
            std::sort(gp.begin(), gp.end());
            G.sides = 4 * k;
            G.blocked.insert(E.id); G.blockedBy[E.id] = R.B.host;
            for (size_t q = 1; q < grp.size(); ++q) G.blockedBy2[E.id] = grp[q]->B.host;
            G.hvoids.push_back({g0 - tol * 20, g1 + tol * 20});
            G.heights.erase(std::remove_if(G.heights.begin(), G.heights.end(), [&](double h) { return inHVoid(G, h); }), G.heights.end());
        }
    }

    // A flat face's domain: (position along its line, height) for a wall, (x, y) for a cap.
    V2 flatDomain(const FaceInfo& I, V3 p) const {
        const Feat& F = feats[I.feat];
        if (I.wall) return {param(*F.ent(I.ent), F.uv(p)), F.h(p)};
        return F.uv(p);
    }
    // Revolves drilled square into a flat face (see RevBlock).
    // A ball (a full turn of a half circle centred on its axis) has no axis of its own: its rows are laid round the axis
    // whose poles lie farthest from the curves other features cut on it (each by its angular radius), and its first
    // column faces the widest of them, so blocks round those curves sit near its equator, clear of each other.
    void reaxisBalls() {
        for (size_t fi = 0; fi < feats.size(); ++fi) {
            Feat& F = feats[fi];
            if (!F.rev || !F.closed || F.ents.size() != 1 || !F.ents[0].arc) continue;
            Ent& E = F.ents[0];
            if (std::abs(E.a1 - E.a0 - kPi) > 1e-6) continue;
            const V3 C = F.at(E.c, 0);
            { const V3 w = C - F.A; if (len3(w - F.U * dot3(w, F.U)) > tol * 100) continue; } // centred on the axis
            const double R = E.r;
            // The loops on its faces: chains of their edges besides seams and poles.
            struct Loop { V3 d; double rho; };
            std::vector<Loop> loops;
            for (const FaceInfo& I : faces) {
                if (I.feat != (int)fi || !I.wall) continue;
                std::vector<TopoDS_Edge> es;
                for (TopExp_Explorer ex(I.face, TopAbs_EDGE); ex.More(); ex.Next()) {
                    const TopoDS_Edge e = TopoDS::Edge(ex.Current());
                    if (BRep_Tool::Degenerated(e) || BRep_Tool::IsClosed(e, I.face)) continue;
                    bool dup = false; for (const TopoDS_Edge& q : es) if (q.IsSame(e)) dup = true;
                    if (!dup) es.push_back(e);
                }
                std::vector<int> grp(es.size(), -1); int ng = 0;
                for (size_t a = 0; a < es.size(); ++a) {
                    if (grp[a] >= 0) continue;
                    std::vector<size_t> st{a}; grp[a] = ng;
                    while (!st.empty()) {
                        const size_t x = st.back(); st.pop_back();
                        TopoDS_Vertex xa, xb; TopExp::Vertices(es[x], xa, xb);
                        for (size_t y = 0; y < es.size(); ++y) {
                            if (grp[y] >= 0) continue;
                            TopoDS_Vertex ya, yb; TopExp::Vertices(es[y], ya, yb);
                            if (xa.IsSame(ya) || xa.IsSame(yb) || xb.IsSame(ya) || xb.IsSame(yb)) { grp[y] = ng; st.push_back(y); }
                        }
                    }
                    ++ng;
                }
                for (int g = 0; g < ng; ++g) {
                    std::vector<V3> pts;
                    for (size_t a = 0; a < es.size(); ++a) if (grp[a] == g) { BRepAdaptor_Curve c(es[a]); for (int k = 0; k < 16; ++k) pts.push_back(v3(c.Value(c.FirstParameter() + (c.LastParameter() - c.FirstParameter()) * k / 16))); }
                    V3 m{}; for (V3 p : pts) m = m + unit(p - C);
                    if (len3(m) < 1e-9) continue;
                    const V3 d = unit(m);
                    double rho = 0; for (V3 p : pts) rho = std::max(rho, std::acos(std::clamp(dot3(unit(p - C), d), -1.0, 1.0)));
                    loops.push_back({d, rho});
                }
            }
            if (loops.empty()) continue;
            // The axis: the most clearance between its poles and every loop (sampled directions, the current axis first).
            auto clearance = [&](V3 u) { double c = 1e300; for (const Loop& L : loops) c = std::min(c, std::acos(std::min(1.0, std::abs(dot3(u, L.d)))) - L.rho); return c; };
            V3 best = F.U; double bc = clearance(F.U);
            const int ns = 4000;
            for (int k = 0; k < ns; ++k) { // a Fibonacci sphere (half of it: an axis and its opposite are one)
                const double z = 1 - (k + 0.5) / ns, r = std::sqrt(std::max(0.0, 1 - z * z)), ph = k * kPi * (3 - std::sqrt(5.0));
                const V3 u{r * std::cos(ph), r * std::sin(ph), z};
                const double c = clearance(u);
                if (c > bc + 1e-3) { bc = c; best = u; }
            }
            if (best.x == F.U.x && best.y == F.U.y && best.z == F.U.z) continue;
            // The widest loop's centre on the first column.
            size_t wi = 0; for (size_t k = 1; k < loops.size(); ++k) if (loops[k].rho > loops[wi].rho) wi = k;
            V3 r0 = loops[wi].d - best * dot3(loops[wi].d, best);
            if (len3(r0) < 1e-6) r0 = std::abs(best.x) < 0.9 ? cross3(best, V3{1, 0, 0}) : cross3(best, V3{0, 1, 0});
            r0 = unit(r0);
            F.A = C; F.U = best; F.R0 = r0; F.W = cross3(best, r0);
            F.O = C; F.X = r0; F.Y = best; // the profile's plane: x away from the axis, y along it
            E.c = {0, 0}; E.r = R; E.a0 = -kPi / 2; E.a1 = kPi / 2; E.a = E.pt(E.a0); E.b = E.pt(E.a1);
            std::vector<double>& v = F.pos[E.id]; v.clear();
            const int n = std::max(1, (int)std::lround(kPi * F.sides / (2 * kPi)));
            for (int k = 0; k <= n; ++k) v.push_back(E.a0 + kPi * k / n);
            F.heights.clear(); for (int k = 0; k < F.sides; ++k) F.heights.push_back(2 * kPi * k / F.sides);
            if (std::getenv("ANVIL_LAYOUTDEBUG")) {
                std::printf("    ball %s: axis (%.3f %.3f %.3f), poles %.1f deg clear of %zu loops:", F.id.c_str(), best.x, best.y, best.z, bc * 180 / kPi, loops.size());
                for (const Loop& L : loops) std::printf(" [centre %.1f deg from the axis, radius %.1f]", std::acos(std::clamp(dot3(best, L.d), -1.0, 1.0)) * 180 / kPi, L.rho * 180 / kPi);
                std::printf("\n");
            }
        }
    }
    // --- balls with several holes (Docs/Design.md, "Balls with several merges") ---
    // A ball face two or more closed loops cut (blend rails, or sharp joins of the kinds below): laid out as a cube pressed onto the ball, which has no axis, so no
    // row has to miss every hole. The cells round each hole give way to a ring of quads to as many nodes on its rail. A
    // hole that is a box's buried corner (three rails, each on or a blend to one of three square faces) is an eighth of that
    // cube, set square to the box, so the grid's own lines run along its rails with no ring.
    struct BallLoop {
        std::vector<TopoDS_Edge> edges;             // in order, counter-clockwise seen from outside the ball
        std::vector<Handle(Geom_Curve)> gc;
        std::vector<double> u0, u1;                 // each edge's parameters, walked that way
        bool corner = false;
        std::function<V3(double)> ring; std::function<double(V3)> angle; // ... its circle by the revolve's angle, as its wall has it
        int host = -1;                              // a sharp join with a revolve round its own curve: that feature, its rows are the nodes
        int strip[3] = {-1, -1, -1}, plane[3] = {-1, -1, -1}; // per edge: its blend and the box's face across (indices in faces)
        struct Node { int edge = 0; double u = 0; V3 p; };
        std::vector<Node> nodes;                    // an edge's start is always one
        // The rail from node i to the next, by the kernel's parameter as every other face along it.
        std::function<V3(double)> seg(int i) const {
            const Node a = nodes[i], b = nodes[(i + 1) % nodes.size()];
            if (ring) { const auto f = ring; const double ha = angle(a.p), d = wrapPi(angle(b.p) - ha); const V3 p = a.p, q = b.p; return [f, ha, d, p, q](double t) { return t <= 0 ? p : t >= 1 ? q : f(ha + d * t); }; }
            const bool ends = b.edge != a.edge || i + 1 == (int)nodes.size();
            const double ub = ends ? u1[a.edge] : b.u;
            const Handle(Geom_Curve) c = gc[a.edge];
            const V3 pa = a.p, pb = b.p; const double ua = a.u;
            return [c, ua, ub, pa, pb](double t) { return t <= 0 ? pa : t >= 1 ? pb : v3(c->Value(ua + (ub - ua) * t)); };
        }
    };
    struct BallGrid {
        TopoDS_Face face; V3 C; double R = 0;
        std::vector<V3> v;                          // directions from the centre
        std::vector<std::array<int, 4>> q;
        std::map<std::pair<int, int>, std::pair<int, int>> rail; // a quad's side (as it runs) on a rail: loop, its segment
        std::vector<BallLoop> loops;
    };
    std::vector<BallGrid> ballgrids;
    const BallGrid* ballGridOf(const TopoDS_Face& f) const { for (const BallGrid& B : ballgrids) if (B.face.IsSame(f)) return &B; return nullptr; }
    // An edge's point at a fraction of its length: its parameter.
    static double lengthParam(const Handle(Geom_Curve)& c, double u0, double u1, double f) {
        if (f <= 0) return u0; if (f >= 1) return u1;
        const int n = 256; std::vector<double> cum{0}; V3 p = v3(c->Value(u0));
        for (int k = 1; k <= n; ++k) { const V3 x = v3(c->Value(u0 + (u1 - u0) * k / n)); cum.push_back(cum.back() + len3(x - p)); p = x; }
        const double want = f * cum.back();
        for (int k = 1; k <= n; ++k) if (cum[k] >= want) return u0 + (u1 - u0) * (k - 1 + (want - cum[k - 1]) / std::max(cum[k] - cum[k - 1], 1e-300)) / n;
        return u1;
    }
    // The flat normal of a planar face, out of the part. False if it isn't flat.
    static bool flatNormal(const TopoDS_Face& f, V3& n) {
        BRepAdaptor_Surface s(f);
        if (s.GetType() != GeomAbs_Plane) return false;
        n = v3(s.Plane().Axis().Direction().XYZ());
        if (f.Orientation() == TopAbs_REVERSED) n = n * -1;
        return true;
    }
    bool ballLoops(const FaceInfo& I, V3 C, std::vector<BallLoop>& loops) const {
        std::vector<TopoDS_Edge> es;
        for (TopExp_Explorer ex(I.face, TopAbs_EDGE); ex.More(); ex.Next()) {
            const TopoDS_Edge e = TopoDS::Edge(ex.Current());
            if (BRep_Tool::Degenerated(e) || BRep_Tool::IsClosed(e, I.face)) continue;
            bool dup = false; for (const TopoDS_Edge& q : es) if (q.IsSame(e)) dup = true;
            if (!dup) es.push_back(e);
        }
        std::vector<char> used(es.size(), 0);
        for (size_t a = 0; a < es.size(); ++a) {
            if (used[a]) continue;
            BallLoop L;
            TopoDS_Vertex start, at; TopExp::Vertices(es[a], start, at);
            auto push = [&](const TopoDS_Edge& e, bool fwd) {
                double f, l; const Handle(Geom_Curve) c = BRep_Tool::Curve(e, f, l);
                if (c.IsNull()) return false;
                // fwd: from the edge's first vertex, wherever its curve starts.
                TopoDS_Vertex va, vb; TopExp::Vertices(e, va, vb);
                const V3 from = v3(BRep_Tool::Pnt(fwd ? va : vb));
                if (!va.IsSame(vb) && len3(v3(c->Value(f)) - from) > len3(v3(c->Value(l)) - from)) std::swap(f, l);
                L.edges.push_back(e); L.gc.push_back(c); L.u0.push_back(f); L.u1.push_back(l);
                return true;
            };
            used[a] = 1; if (!push(es[a], true)) return false;
            while (!at.IsSame(start)) {
                bool found = false;
                for (size_t b = 0; b < es.size() && !found; ++b) {
                    if (used[b]) continue;
                    TopoDS_Vertex x, y; TopExp::Vertices(es[b], x, y);
                    if (!x.IsSame(at) && !y.IsSame(at)) continue;
                    const bool fwd = x.IsSame(at);
                    used[b] = 1; if (!push(es[b], fwd)) return false;
                    at = fwd ? y : x; found = true;
                }
                if (!found) return false;
            }
            // Counter-clockwise seen from outside.
            V3 m{}; std::vector<V3> ps;
            for (size_t e = 0; e < L.edges.size(); ++e) for (int k = 0; k < 32; ++k) { ps.push_back(unit(v3(L.gc[e]->Value(L.u0[e] + (L.u1[e] - L.u0[e]) * k / 32)) - C)); m = m + ps.back(); }
            V3 ar{}; for (size_t k = 0; k < ps.size(); ++k) ar = ar + cross3(ps[k], ps[(k + 1) % ps.size()]);
            if (dot3(ar, m) < 0) {
                std::reverse(L.edges.begin(), L.edges.end()); std::reverse(L.gc.begin(), L.gc.end());
                std::reverse(L.u0.begin(), L.u0.end()); std::reverse(L.u1.begin(), L.u1.end()); std::swap(L.u0, L.u1);
            }
            loops.push_back(L);
        }
        return true;
    }
    void ballGrids() {
        for (size_t ii = 0; ii < faces.size(); ++ii) {
            const FaceInfo& I = faces[ii];
            if (!I.wall || I.blend || I.feat < 0 || !feats[I.feat].rev) continue;
            BRepAdaptor_Surface sa(I.face);
            if (sa.GetType() != GeomAbs_Sphere) continue;
            BallGrid G; G.face = I.face; G.C = v3(sa.Sphere().Location()); G.R = sa.Sphere().Radius();
            if (!ballLoops(I, G.C, G.loops) || G.loops.size() < 2) continue;
            const bool dbg = std::getenv("ANVIL_LAYOUTDEBUG") != nullptr;
            bool ok = true; V3 fr[3]; bool framed = false;
            for (BallLoop& L : G.loops) {
                std::vector<int> st, pl; std::vector<V3> ns;
                for (const TopoDS_Edge& e : L.edges) {
                    int j = -1;
                    for (size_t k = 0; k < faces.size() && j < 0; ++k) if (faces[k].blend) for (TopExp_Explorer ey(faces[k].face, TopAbs_EDGE); ey.More(); ey.Next()) if (ey.Current().IsSame(e)) { j = (int)k; break; }
                    st.push_back(j);
                    const FaceInfo* O = nullptr;
                    if (j >= 0) O = faceByRootTouching(faces[j].ra == I.root ? faces[j].rb : faces[j].ra, faces[j].face);
                    else for (const FaceInfo& J : faces) if (&J != &I && shares(J.face, e)) { O = &J; break; }
                    if (j < 0 && O && O->wall && O->feat >= 0 && L.edges.size() == 1 && feats[O->feat].rev && feats[O->feat].closed) {
                        const Feat& H = feats[O->feat]; const Ent* HE = H.ent(O->ent); // along one of its circles?
                        bool level = HE != nullptr; BRepAdaptor_Curve c(e);
                        for (int k = 0; k < 16 && level; ++k) level = len(H.uv(v3(c.Value(c.FirstParameter() + (c.LastParameter() - c.FirstParameter()) * k / 16))) - H.uv(v3(c.Value(c.FirstParameter())))) < size * 1e-5;
                        if (level) {
                            L.host = O->feat;
                            TopoDS_Vertex va, vb; TopExp::Vertices(e, va, vb); // the wall's own place along its curve, pinned by this vertex
                            const Feat* Hp = &H; const Ent Ec = *HE; const double s = param(Ec, H.uv(v3(BRep_Tool::Pnt(va))));
                            L.ring = [Hp, Ec, s](double h) { return Hp->at(Ec.pt(s), h); };
                            L.angle = [Hp](V3 p) { return Hp->h(p); };
                        }
                    }
                    V3 nn; if (O && O->feat >= 0 && !feats[O->feat].rev && flatNormal(O->face, nn)) { pl.push_back(int(O - faces.data())); ns.push_back(nn); }
                }
                if (!ok) break;
                if (L.edges.size() == 3 && ns.size() == 3 && !framed && std::abs(dot3(ns[0], ns[1])) < 1e-6 && std::abs(dot3(ns[1], ns[2])) < 1e-6 && std::abs(dot3(ns[0], ns[2])) < 1e-6 &&
                    faces[pl[0]].feat == faces[pl[1]].feat && faces[pl[1]].feat == faces[pl[2]].feat) {
                    L.corner = framed = true;
                    for (int k = 0; k < 3; ++k) { L.strip[k] = st[k]; L.plane[k] = pl[k]; fr[k] = ns[k]; }
                }
                // Sharp joins: all of a box's corner, or a revolve round its own curve.
                const int sharp = (int)std::count(st.begin(), st.end(), -1);
                if (sharp && !(L.corner && sharp == 3) && L.host < 0) { ok = false; break; }
            }
            if (!ok) { if (dbg) std::printf("    ball grid on %s: a hole of a kind not handled\n", I.root.c_str()); continue; }
            // Frames to try: the box's, else turns spread evenly over all of them.
            std::vector<std::array<V3, 3>> frames;
            if (framed) frames.push_back({fr[0], fr[1], fr[2]});
            else for (int k = 0; k < 160; ++k) {
                const double z = 1 - 2 * (k + 0.5) / 160, r = std::sqrt(std::max(0.0, 1 - z * z)), ph = k * kPi * (3 - std::sqrt(5.0)), ro = k * 0.7548776662 * 2 * kPi;
                const V3 u{r * std::cos(ph), r * std::sin(ph), z}, e = unit(std::abs(u.x) < 0.9 ? cross3(u, V3{1, 0, 0}) : cross3(u, V3{0, 1, 0})), f = cross3(u, e);
                const V3 x = e * std::cos(ro) + f * std::sin(ro);
                frames.push_back({x, cross3(u, x), u});
            }
            const int nb = std::max(2, 2 * (int)std::lround(feats[I.feat].sides / 8.0));
            BallGrid best; double bq = 0;
            for (int n = nb; n <= nb + 8 && bq <= 0; n += 2)
                for (const auto& f : frames) for (int shift = framed; shift >= 0; --shift) { // its lines on the box's faces, or through the ball's centre
                    BallGrid T = G; std::string w;
                    const double qual = ballGridTry(I, T, f, n, shift, w);
                    if (dbg && framed) std::printf("    ball grid on %s: %d cells a side: %s\n", I.root.c_str(), n, qual > 0 ? ("least angle " + std::to_string(qual)).c_str() : w.c_str());
                    if (qual > bq) { bq = qual; best = T; }
                }
            if (bq <= 0) continue;
            for (const BallLoop& L : best.loops) if (!L.corner) for (const BallLoop::Node& nd : L.nodes) addRailPt(L.edges[nd.edge], nd.p);
            if (dbg) { std::printf("    ball grid on %s: %zu quads, least angle %.0f deg, holes of", I.root.c_str(), best.q.size(), bq); for (const BallLoop& L : best.loops) std::printf(" %zu%s", L.nodes.size(), L.corner ? " (a box's corner)" : ""); std::printf(" nodes\n"); }
            // The ball's own lines are not used: none to carry to its neighbours.
            Feat& F = feats[I.feat];
            for (Ent& E : F.ents) if (E.id == I.ent) F.pos[E.id] = {E.a0, E.a1};
            F.heights = {0}; F.lockH = true;
            for (const BallLoop& L : best.loops) if (L.host >= 0) {
                Feat& H = feats[L.host];
                H.heights.clear(); for (const BallLoop::Node& nd : L.nodes) H.heights.push_back(H.h(nd.p));
                std::sort(H.heights.begin(), H.heights.end()); H.lockH = true;
            }
            ballgrids.push_back(best);
        }
        for (BallGrid& G : ballgrids) for (BallLoop& L : G.loops) if (L.corner) buryCorner(L);
    }
    // One try: the grid's least corner angle in degrees, 0 if it doesn't fit.
    double ballGridTry(const FaceInfo& I, BallGrid& G, const std::array<V3, 3>& fr, int n, bool shift, std::string& w) const {
        std::map<std::array<long long, 3>, int> ids;
        std::vector<std::array<int, 4>> cells;
        auto vert = [&](V3 d) {
            d = unit(d);
            const std::array<long long, 3> k{std::llround(d.x * 1e7), std::llround(d.y * 1e7), std::llround(d.z * 1e7)};
            auto it = ids.find(k); if (it != ids.end()) return it->second;
            const int id = (int)G.v.size(); ids[k] = id; G.v.push_back(d); return id;
        };
        for (int ax = 0; ax < 3; ++ax) for (int sg : {-1, 1}) {
            auto at = [&](int i, int j) {
                double c[3]; c[ax] = sg; c[(ax + 1) % 3] = std::tan((2.0 * i / n - 1) * kPi / 4); c[(ax + 2) % 3] = std::tan((2.0 * j / n - 1) * kPi / 4);
                // On a shared cube edge the two faces' numbers agree: 1 exactly.
                if (i == 0 || i == n) c[(ax + 1) % 3] = i ? 1 : -1; if (j == 0 || j == n) c[(ax + 2) % 3] = j ? 1 : -1;
                return vert(fr[0] * c[0] + fr[1] * c[1] + fr[2] * c[2]);
            };
            for (int i = 0; i < n; ++i) for (int j = 0; j < n; ++j) {
                std::array<int, 4> q{at(i, j), at(i + 1, j), at(i + 1, j + 1), at(i, j + 1)};
                const V3 nn = cross3(G.v[q[1]] - G.v[q[0]], G.v[q[2]] - G.v[q[0]]);
                if (dot3(nn, G.v[q[0]]) < 0) std::reverse(q.begin(), q.end());
                cells.push_back(q);
            }
        }
        // A box's corner whose faces miss the ball's centre: the grid's middle lines move onto them.
        const std::vector<V3> base = G.v;
        if (shift) for (const BallLoop& L : G.loops) if (L.corner) {
            double o[3];
            for (int e = 0; e < 3; ++e) { o[e] = 0; for (int k = 0; k <= 32; ++k) o[e] += dot3(unit(v3(L.gc[e]->Value(L.u0[e] + (L.u1[e] - L.u0[e]) * k / 32)) - G.C), fr[e]) / 33; }
            for (V3& v : G.v) { V3 w{}; for (int e = 0; e < 3; ++e) { const double c = dot3(v, fr[e]); w = w + fr[e] * (c + o[e] * (1 - c * c)); } v = unit(w); }
        }
        const double step = kPi / 2 / n;
        std::vector<int> gone(cells.size(), -1); // the loop that takes each cell
        // Each loop's points, middle and turn about it.
        struct Info { std::vector<V3> p; V3 d, e1, e2; };
        std::vector<Info> in(G.loops.size());
        for (size_t l = 0; l < G.loops.size(); ++l) {
            const BallLoop& L = G.loops[l]; V3 m{};
            for (size_t e = 0; e < L.edges.size(); ++e) for (int k = 0; k < 128; ++k) { in[l].p.push_back(unit(v3(L.gc[e]->Value(L.u0[e] + (L.u1[e] - L.u0[e]) * k / 128)) - G.C)); m = m + in[l].p.back(); }
            in[l].d = unit(m);
            in[l].e1 = unit(std::abs(in[l].d.x) < 0.9 ? cross3(in[l].d, V3{1, 0, 0}) : cross3(in[l].d, V3{0, 1, 0})); in[l].e2 = cross3(in[l].d, in[l].e1);
        }
        std::vector<int> vgone(G.v.size(), -1);
        for (size_t l = 0; l < G.loops.size(); ++l) {
            if (G.loops[l].corner) {
                for (size_t c = 0; c < cells.size(); ++c) {
                    V3 m{}; for (int k : cells[c]) m = m + base[k];
                    if (dot3(m, fr[0]) < 0 && dot3(m, fr[1]) < 0 && dot3(m, fr[2]) < 0) gone[c] = (int)l;
                }
                continue;
            }
            // Inside the loop (it winds round the direction), or within a third of a step of it.
            for (size_t i = 0; i < G.v.size(); ++i) {
                const V3 p = G.v[i]; double wind = 0, near = 1e300;
                const V3 a1 = unit(std::abs(p.x) < 0.9 ? cross3(p, V3{1, 0, 0}) : cross3(p, V3{0, 1, 0})), a2 = cross3(p, a1);
                const auto& ps = in[l].p;
                double last = std::atan2(dot3(ps.back(), a2), dot3(ps.back(), a1));
                for (const V3& x : ps) { const double a = std::atan2(dot3(x, a2), dot3(x, a1)); wind += wrapPi(a - last); last = a; near = std::min(near, std::acos(std::clamp(dot3(x, p), -1.0, 1.0))); }
                // The loop runs counter-clockwise: the antipode of a point inside winds the other way.
                if (wind > kPi || near < step * 0.3) vgone[i] = (int)l;
            }
        }
        for (size_t c = 0; c < cells.size(); ++c) for (int k : cells[c]) if (vgone[k] >= 0) { if (gone[c] >= 0 && gone[c] != vgone[k]) { w = "two holes share a cell"; return 0; } gone[c] = vgone[k]; }
        std::vector<char> fixed(G.v.size(), 0);
        std::vector<std::array<int, 4>> ring;
        for (size_t l = 0; l < G.loops.size(); ++l) {
            BallLoop& L = G.loops[l];
            std::set<std::pair<int, int>> es;
            for (size_t c = 0; c < cells.size(); ++c) if (gone[c] == (int)l) for (int k = 0; k < 4; ++k) {
                const int a = cells[c][k], b = cells[c][(k + 1) % 4];
                if (!es.erase({b, a})) es.insert({a, b});
            }
            std::map<int, int> next; for (auto [a, b] : es) { if (next.count(a)) { w = "a hole pinched to a point"; return 0; } next[a] = b; }
            if (next.size() < 4) { w = "a hole of no cells"; return 0; }
            std::vector<int> O{next.begin()->first};
            for (int a = next[O[0]]; a != O[0]; a = next[a]) { O.push_back(a); if (O.size() > next.size()) { w = "a hole's outline isn't closed"; return 0; } }
            if (O.size() != next.size()) { w = "a hole in two pieces"; return 0; }
            // Two holes may share a stretch of outline: each has its own ring, one on either side of it.
            const int k = (int)O.size();
            L.nodes.clear();
            auto nodeAt = [&](double place) {
                const int e = std::min((int)L.edges.size() - 1, (int)std::floor(place + 1e-9));
                const double u = lengthParam(L.gc[e], L.u0[e], L.u1[e], std::clamp(place - e, 0.0, 1.0));
                const V3 p = v3(L.gc[e]->Value(u));
                return BallLoop::Node{e, u, L.ring ? L.ring(L.angle(p)) : p};
            };
            const size_t l0 = l;
            if (L.corner) {
                if (k != 3 * n) { w = "a box's corner of " + std::to_string(k) + " sides"; return 0; }
                // The outline starts where the rails do: at the axis nearest the first rail's start.
                const V3 s0 = unit(v3(L.gc[0]->Value(L.u0[0])) - G.C);
                int b = 0; for (int i = 1; i < k; ++i) if (dot3(G.v[O[i]], s0) > dot3(G.v[O[b]], s0)) b = i;
                std::rotate(O.begin(), O.begin() + b, O.end());
                for (int i = 0; i < k; ++i) { L.nodes.push_back(nodeAt((double)i / n)); G.v[O[i]] = unit(L.nodes.back().p - G.C); fixed[O[i]] = 1; G.rail[{O[(i + 1) % k], O[i]}] = {(int)l0, i}; }
                continue;
            }
            // A ring: the rail's nodes evenly round, turned to face the outline's; the rail's own vertices are nodes.
            auto ang = [&](V3 p) { return std::atan2(dot3(p, in[l].e2), dot3(p, in[l].e1)); };
            const int N = (int)in[l].p.size();
            std::vector<double> A(N); for (int i = 0; i < N; ++i) A[i] = i ? A[i - 1] + wrapPi(ang(in[l].p[i]) - A[i - 1]) : ang(in[l].p[0]);
            if (std::abs(A[N - 1] + wrapPi(A[0] - A[N - 1]) - A[0] - 2 * kPi) > 1e-3) { w = "a hole not once round its middle"; return 0; }
            double off = 0, prev = ang(G.v[O[0]]), ua = prev; for (int i = 0; i < k; ++i) { const double a = ang(G.v[O[i]]); if (i) ua += wrapPi(a - prev); prev = a; off += (ua - 2 * kPi * i / k) / k; }
            std::vector<double> pl(k); // places, in [0, edges)
            for (int i = 0; i < k; ++i) {
                double x = A[0] + std::fmod(off + 2 * kPi * i / k - A[0] + 20 * kPi, 2 * kPi); pl[i] = 0;
                for (int s = 0; s < N; ++s) { const double a = A[s], b = s + 1 < N ? A[s + 1] : A[0] + 2 * kPi; if (x >= a && x < b) { pl[i] = (s + (x - a) / (b - a)) / 128; break; } }
            }
            const int E = (int)L.edges.size();
            std::set<int> held;
            for (int e = 0; e < E; ++e) { // a rail's vertex takes the nearest node (a closed rail's only vertex too: its curve starts there)
                int b = -1; double bd = 1e300; for (int i = 0; i < k; ++i) { double d = std::abs(pl[i] - e); d = std::min(d, E - d); if (d < bd && !held.count(i)) { bd = d; b = i; } }
                if (b < 0) { w = "more vertices than nodes"; return 0; }
                pl[b] = e; held.insert(b);
            }
            int i0 = 0; for (int i = 0; i < k; ++i) if (pl[i] == 0) i0 = i;
            std::rotate(pl.begin(), pl.begin() + i0, pl.end()); std::rotate(O.begin(), O.begin() + i0, O.end());
            for (int i = 1; i < k; ++i) if (pl[i] <= pl[i - 1] + 1e-6) { w = "a rail's nodes out of order"; return 0; }
            // Evenly between the rail's vertices (by length, along each edge).
            for (int i = 0; i < k; ++i) { const int e = (int)std::floor(pl[i] + 1e-9); int a = 0, c = 0; for (int q = 0; q < k; ++q) if ((int)std::floor(pl[q] + 1e-9) == e) { if (q < i) ++a; ++c; } L.nodes.push_back(nodeAt(e + (double)a / c)); }
            std::vector<int> nid;
            for (const BallLoop::Node& nd : L.nodes) { nid.push_back((int)G.v.size()); G.v.push_back(unit(nd.p - G.C)); fixed.push_back(1); }
            for (int i = 0; i < k; ++i) { const int j = (i + 1) % k; ring.push_back({O[i], O[j], nid[j], nid[i]}); G.rail[{nid[j], nid[i]}] = {(int)l0, i}; }
        }
        for (size_t c = 0; c < cells.size(); ++c) if (gone[c] < 0) G.q.push_back(cells[c]);
        G.q.insert(G.q.end(), ring.begin(), ring.end());
        // Every free point to the middle of its neighbours, on the ball, until still.
        std::vector<std::set<int>> nb(G.v.size());
        for (const auto& q : G.q) for (int k = 0; k < 4; ++k) { nb[q[k]].insert(q[(k + 1) % 4]); nb[q[(k + 1) % 4]].insert(q[k]); }
        for (int it = 0; it < 400; ++it) for (size_t i = 0; i < G.v.size(); ++i) {
            if (fixed[i] || nb[i].empty()) continue;
            V3 m{}; for (int j : nb[i]) m = m + G.v[j];
            if (len3(m) > 1e-6) G.v[i] = unit(m);
        }
        double least = 180;
        for (const auto& q : G.q) for (int k = 0; k < 4; ++k) {
            const V3 p = G.v[q[k]];
            auto tang = [&](V3 x) { const V3 t = x - p; return unit(t - p * dot3(t, p)); };
            const V3 a = tang(G.v[q[(k + 1) % 4]]), b = tang(G.v[q[(k + 3) % 4]]);
            const double t = std::atan2(dot3(cross3(a, b), p), dot3(a, b)) * 180 / kPi; // its angle, turning left
            least = std::min(least, t < 0 && t < -170 ? 180.0 : t);
        }
        if (least <= 12) { w = "a quad of " + std::to_string(least) + " deg"; return 0; }
        // A rail round another revolve's own curve: not so coarse that its strip needs more than one reduction a row.
        for (const BallLoop& L : G.loops) if (!L.corner && L.edges.size() == 1) for (const FaceInfo& J : faces) {
            if (L.host >= 0) { if (L.nodes.size() * 2 < (size_t)feats[L.host].sides) { w = "too few nodes for a revolve's sides"; return 0; } break; }
            if (!J.blend || !shares(J.face, L.edges[0])) continue;
            const FaceInfo* O = faceByRootTouching(J.ra == I.root ? J.rb : J.ra, J.face);
            if (O && O->feat >= 0 && feats[O->feat].rev && L.nodes.size() * 2 < (size_t)feats[O->feat].sides) { w = "a hole of " + std::to_string(L.nodes.size()) + " nodes against " + std::to_string(feats[O->feat].sides) + " sides"; return 0; }
        }
        return least;
    }
    static bool shares(const TopoDS_Face& f, const TopoDS_Edge& e) { for (TopExp_Explorer ex(f, TopAbs_EDGE); ex.More(); ex.Next()) if (ex.Current().IsSame(e)) return true; return false; }
    void ballPatches(const FaceInfo& I, const BallGrid& G) {
        for (const auto& q : G.q) {
            Patch P;
            for (int k = 0; k < 4; ++k) {
                const int a = q[k], b = q[(k + 1) % 4];
                P.s[k].target = 1;
                auto it = G.rail.find({a, b});
                if (it != G.rail.end()) { // along a rail, against its direction
                    const auto f = G.loops[it->second.first].seg(it->second.second);
                    P.s3[k] = [f](double t) { return f(1 - t); };
                    continue;
                }
                auto point = [&](int i) { for (const BallLoop& L : G.loops) for (const BallLoop::Node& nd : L.nodes) if (len3(unit(nd.p - G.C) - G.v[i]) < 1e-12) return nd.p; return G.C + G.v[i] * G.R; };
                const V3 A = point(a), B = point(b), C = G.C; const double R = G.R;
                P.s3[k] = [A, B, C, R](double t) { return t <= 0 ? A : t >= 1 ? B : C + unit((A - C) * (1 - t) + (B - C) * t) * R; };
            }
            if (!push3(P, I)) { fail("a ball's quad off its face (" + I.root + ")"); return; }
        }
    }
    // A box whose corner is buried in a ball: three flat faces round that corner, each less a bite, and a blend strip
    // along each bite. Along edge i of the ball's loop: strip i, flat face i. A strip can end in a short piece of edge
    // besides the edge it shares with the next strip (blends running into each other rarely meet level): with one at
    // both ends it's a thin row along the strip, with one it's a piece of the rail.
    struct Buried {
        int feat = -1, strip[3], plane[3];
        TopoDS_Edge ball[3], wall[3];      // each strip's rails, on the ball and on the box
        std::vector<V3> bn[3];             // the ball's nodes along each strip
        std::vector<std::function<V3(double)>> bs[3];
        TopoDS_Edge end[3][2], cut[3][2];  // end k (0: towards the loop's previous strip): the edge shared with that strip, and the short one
        V3 foot[3][2], tip[3][2];          // the strip's wall rail's end, and where the shared edge ends (the same without a short edge)
        int w[3] = {0, 0, 0}, L[3] = {0, 0, 0}, N[3] = {0, 0, 0}; // segments: wall rail, flat face's bite, box edges along normal i
        V3 V0, d[3]; double ln[3] = {0, 0, 0}; // the buried corner, and the box's edges from it (along -normal i)
        int shorts(int i) const { return !cut[i][0].IsNull() + !cut[i][1].IsNull(); }
        bool bite(int i, int k) const { return !cut[k ? (i + 1) % 3 : (i + 2) % 3][1 - k].IsNull(); } // flat face i, at end k, holds its neighbour's short edge
    };
    std::vector<Buried> buried;
    void buryCorner(const BallLoop& L) {
        Buried B; B.feat = faces[L.plane[0]].feat;
        Feat& F = feats[B.feat];
        const bool dbg = std::getenv("ANVIL_LAYOUTDEBUG") != nullptr;
        auto no = [&](const char* w) { if (dbg) std::printf("    buried corner of %s: %s\n", F.id.c_str(), w); };
        if (F.ents.size() != 4) return no("not a box");
        for (const Ent& E : F.ents) if (E.curved() || E.poly) return no("not a box");
        V3 n[3];
        for (int i = 0; i < 3; ++i) { B.strip[i] = L.strip[i]; B.plane[i] = L.plane[i]; B.ball[i] = L.edges[i]; flatNormal(faces[B.plane[i]].face, n[i]); B.d[i] = n[i] * -1; B.wall[i] = B.strip[i] < 0 ? B.ball[i] : sharedEdge(faces[B.strip[i]].face, faces[B.plane[i]].face); if (B.wall[i].IsNull()) return no("a strip without a wall rail"); }
        { // V0: on all three planes
            V3 v{}; for (int i = 0; i < 3; ++i) { TopExp_Explorer ex(faces[B.plane[i]].face, TopAbs_VERTEX); v = v + n[i] * dot3(v3(BRep_Tool::Pnt(TopoDS::Vertex(ex.Current()))), n[i]); }
            B.V0 = v;
        }
        for (int i = 0; i < 3; ++i) for (int q = 0; q < 3; ++q) for (TopExp_Explorer ex(faces[B.plane[q]].face, TopAbs_VERTEX); ex.More(); ex.Next()) B.ln[i] = std::max(B.ln[i], dot3(v3(BRep_Tool::Pnt(TopoDS::Vertex(ex.Current()))) - B.V0, B.d[i]));
        const int k = (int)L.nodes.size();
        for (int q = 0; q < k; ++q) { const int e = L.nodes[q].edge; B.bn[e].push_back(L.nodes[q].p); B.bs[e].push_back(L.seg(q)); }
        for (int i = 0; i < 3; ++i) B.bn[i].push_back(B.bn[(i + 1) % 3].front());
        for (int i = 0; i < 3; ++i) {
            if (B.strip[i] < 0) { B.foot[i][0] = B.tip[i][0] = B.bn[i].front(); B.foot[i][1] = B.tip[i][1] = B.bn[i].back(); continue; }
            const TopoDS_Face& f = faces[B.strip[i]].face;
            TopoDS_Vertex a, b; TopExp::Vertices(B.wall[i], a, b);
            const V3 pa = v3(BRep_Tool::Pnt(a)), pb = v3(BRep_Tool::Pnt(b));
            const bool fwd = len3(pa - B.bn[i].front()) + len3(pb - B.bn[i].back()) <= len3(pb - B.bn[i].front()) + len3(pa - B.bn[i].back());
            for (int e = 0; e < 2; ++e) {
                B.foot[i][e] = (e == 0) == fwd ? pa : pb;
                const V3 top = e ? B.bn[i].back() : B.bn[i].front();
                B.end[i][e] = edgeBetween(f, top, B.foot[i][e]); B.tip[i][e] = B.foot[i][e];
                if (!B.end[i][e].IsNull()) continue;
                for (TopExp_Explorer ex(f, TopAbs_VERTEX); ex.More() && B.end[i][e].IsNull(); ex.Next()) {
                    const V3 t = v3(BRep_Tool::Pnt(TopoDS::Vertex(ex.Current())));
                    const TopoDS_Edge x = edgeBetween(f, top, t), y = edgeBetween(f, t, B.foot[i][e]);
                    if (x.IsNull() || y.IsNull() || x.IsSame(B.ball[i]) || y.IsSame(B.wall[i]) || x.IsSame(y)) continue;
                    B.end[i][e] = x; B.cut[i][e] = y; B.tip[i][e] = t;
                }
                if (B.end[i][e].IsNull()) return no("a strip's end isn't one or two edges");
            }
        }
        for (int i = 0; i < 3; ++i) { const int nb = (int)B.bs[i].size(); B.w[i] = nb - (B.shorts(i) == 1); B.L[i] = B.w[i] + (B.bite(i, 0) + B.bite(i, 1) == 1); if (B.w[i] < 1) return no("too few nodes"); }
        for (int i = 0; i < 3; ++i) { const int t = B.L[(i + 1) % 3] + B.L[(i + 2) % 3] - B.L[i]; if (t < 2 || t % 2) return no("its faces' counts don't add up"); B.N[i] = t / 2; }
        if (dbg) std::printf("    buried corner of %s: rails %d %d %d, box edges in %d %d %d\n", F.id.c_str(), B.w[0], B.w[1], B.w[2], B.N[0], B.N[1], B.N[2]);
        buried.push_back(B);
    }
    // The box's own lines: its edges' divisions, all of them and nothing else.
    void buriedLines() {
        for (const Buried& B : buried) {
            Feat& F = feats[B.feat];
            F.ext.clear();
            for (int i = 0; i < 3; ++i) {
                std::vector<V3> p; for (int k = 0; k <= B.N[i]; ++k) p.push_back(B.V0 + B.d[i] * (B.ln[i] * k / B.N[i]));
                if (std::abs(dot3(B.d[i], F.D)) > 0.5) { F.heights.clear(); for (V3 x : p) F.heights.push_back(F.h(x)); std::sort(F.heights.begin(), F.heights.end()); continue; }
                for (const Ent& E : F.ents) {
                    const V2 dd = E.b - E.a; const V2 q = F.uv(F.O + B.d[i]);
                    if (std::abs(dd.x * q.y - dd.y * q.x) > 1e-6 * len(dd)) continue;
                    std::vector<double>& ps = F.pos[E.id]; ps.clear();
                    for (V3 x : p) ps.push_back(std::clamp(param(E, F.uv(x)), 0.0, 1.0));
                    std::sort(ps.begin(), ps.end());
                }
            }
        }
    }
    // A rail or a chain of them as nodes and pieces.
    struct Run { std::vector<V3> p; std::vector<std::function<V3(double)>> s; };
    Run wallRun(const Buried& B, int i) const { // the strip's wall rail, evenly
        if (B.strip[i] < 0) return {B.bn[i], B.bs[i]}; // a sharp join: the ball's own nodes
        Run r; double f, l; const Handle(Geom_Curve) c = BRep_Tool::Curve(B.wall[i], f, l);
        if (len3(v3(c->Value(f)) - B.foot[i][0]) > len3(v3(c->Value(l)) - B.foot[i][0])) std::swap(f, l);
        std::vector<double> u; for (int k = 0; k <= B.w[i]; ++k) u.push_back(lengthParam(c, f, l, (double)k / B.w[i]));
        for (int k = 0; k <= B.w[i]; ++k) r.p.push_back(k == 0 ? B.foot[i][0] : k == B.w[i] ? B.foot[i][1] : v3(c->Value(u[k])));
        for (int k = 0; k < B.w[i]; ++k) { const double a = u[k], b = u[k + 1]; const V3 pa = r.p[k], pb = r.p[k + 1]; r.s.push_back([c, a, b, pa, pb](double t) { return t <= 0 ? pa : t >= 1 ? pb : v3(c->Value(a + (b - a) * t)); }); }
        return r;
    }
    // A kernel edge between two points that stand for its ends: its curve only meets its vertices within their tolerance.
    static std::function<V3(double)> edgeTo(const TopoDS_Edge& e, V3 a, V3 b) { const auto f = edgeFn(e, a); return [f, a, b](double t) { return t <= 0 ? a : t >= 1 ? b : f(t); }; }
    static std::function<V3(double)> back(std::function<V3(double)> f) { return [f](double t) { return f(1 - t); }; }
    static std::function<V3(double)> straight(V3 a, V3 b) { return [a, b](double t) { return a + (b - a) * t; }; }
    bool put3(const FaceInfo& I, std::function<V3(double)> a, std::function<V3(double)> b, std::function<V3(double)> c, std::function<V3(double)> d, double ta, double tb, const char* what) {
        Patch P; P.s3[0] = a; P.s3[1] = b; P.s3[2] = c; P.s3[3] = d;
        P.s[0].target = P.s[2].target = ta; P.s[1].target = P.s[3].target = tb;
        if (push3(P, I)) return true;
        if (std::getenv("ANVIL_CELLDEBUG")) { std::printf("      %s off:", what); for (int k = 0; k < 4; ++k) { const V3 p = P.s3[k](0); std::printf(" (%.2f %.2f %.2f)", p.x * 1e3, p.y * 1e3, p.z * 1e3); } const V3 m = coonsMid3(P); std::printf(" middle (%.2f %.2f %.2f)\n", m.x * 1e3, m.y * 1e3, m.z * 1e3); }
        fail(std::string(what) + " patch off its face (" + I.root + ")");
        return false;
    }
    // A face of a buried corner: true when it's one (laid out, or failed).
    bool buriedFace(const FaceInfo& I) {
        const int me = int(&I - faces.data());
        for (const Buried& B : buried) for (int i = 0; i < 3; ++i) {
            if (B.plane[i] == me) { // a flat face: its bite's nodes joined to the two far edges', in order
                Run r = wallRun(B, i);
                const bool b0 = B.bite(i, 0), b1 = B.bite(i, 1);
                const int prev = (i + 2) % 3, nxt = (i + 1) % 3; // at end 0 the neighbouring strip and flat face are prev's
                const V3 f0 = b0 ? B.foot[prev][1] : B.foot[i][0], f1 = b1 ? B.foot[nxt][0] : B.foot[i][1]; // where the box's edges start
                const std::function<V3(double)> c0 = b0 ? edgeTo(B.cut[prev][1], B.foot[i][0], f0) : nullptr, c1 = b1 ? edgeTo(B.cut[nxt][0], B.foot[i][1], f1) : nullptr;
                const bool thin = b0 && b1;
                if (!thin && b0) { r.p.insert(r.p.begin(), f0); r.s.insert(r.s.begin(), back(c0)); }
                if (!thin && b1) { r.p.push_back(f1); r.s.push_back(c1); }
                // The face between it and prev holds the box's edge along nxt's normal.
                std::vector<V3> o;
                for (int k = 0; k <= B.N[prev]; ++k) o.push_back(B.V0 + B.d[nxt] * B.ln[nxt] + B.d[prev] * (B.ln[prev] * k / B.N[prev]));
                for (int k = B.N[nxt] - 1; k >= 0; --k) o.push_back(B.V0 + B.d[nxt] * (B.ln[nxt] * k / B.N[nxt]) + B.d[prev] * B.ln[prev]);
                const int n = (int)r.s.size();
                if ((int)o.size() != n + 1) { fail("a buried corner's face with " + std::to_string(n) + " and " + std::to_string(o.size() - 1) + " segments (" + I.root + ")"); return true; }
                std::vector<V3> t = r.p;
                std::vector<std::function<V3(double)>> across(n + 1);
                if (thin) {
                    const double l0 = len3(f0 - r.p.front()), l1 = len3(f1 - r.p.back());
                    for (int k = 0; k <= n; ++k) { t[k] = k == 0 ? f0 : k == n ? f1 : r.p[k] + unit(o[k] - r.p[k]) * (l0 + (l1 - l0) * k / n); across[k] = k == 0 ? c0 : k == n ? c1 : straight(r.p[k], t[k]); }
                    for (int k = 0; k < n; ++k) { const auto rs = r.s[k]; const V3 da = t[k] - r.p[k], db = t[k + 1] - r.p[k + 1]; // beside the rail's curve: a straight line would cross it
                        const std::function<V3(double)> top = [rs, da, db](double u) { return rs(u) + da * (1 - u) + db * u; };
                        if (!put3(I, rs, across[k + 1], back(top), back(across[k]), 1, 1, "a buried corner's thin row")) return true; r.s[k] = top; }
                }
                for (int k = 0; k < n; ++k) if (!put3(I, r.s[k], straight(t[k + 1], o[k + 1]), straight(o[k + 1], o[k]), straight(o[k], t[k]), 1, 1, "a buried corner's face")) return true;
                return true;
            }
            if (B.strip[i] == me) {
                Run A = wallRun(B, i);
                const int sc = B.shorts(i);
                if (sc == 1) {
                    if (!B.cut[i][0].IsNull()) { A.p.insert(A.p.begin(), B.tip[i][0]); A.s.insert(A.s.begin(), edgeTo(B.cut[i][0], B.tip[i][0], B.foot[i][0])); }
                    else { A.p.push_back(B.tip[i][1]); A.s.push_back(edgeTo(B.cut[i][1], B.foot[i][1], B.tip[i][1])); }
                }
                const std::vector<V3>& Bp = B.bn[i];
                const int n = (int)A.s.size();
                if ((int)B.bs[i].size() != n) { fail("a buried corner's strip with " + std::to_string(n) + " and " + std::to_string(B.bs[i].size()) + " segments"); return true; }
                const auto ul = faceLerp(I.face); const auto pj = faceProj(I.face);
                auto sl = [ul, pj](V3 p, V3 q, double t) { const V3 r = ul(p, q, t), l = p + (q - p) * t; return len3(r - l) <= len3(q - p) * 0.5 + 1e-9 ? r : pj(l); };
                auto line = [sl](V3 p, V3 q) { return std::function<V3(double)>([sl, p, q](double t) { return t <= 0 ? p : t >= 1 ? q : sl(p, q, t); }); };
                // Levels from the wall to the ball: the thin row's, the middle, the ball.
                const bool thin = sc == 2;
                std::vector<std::vector<V3>> lev; std::vector<std::vector<std::function<V3(double)>>> sec; // sec[r][k]: node k from level r to r + 1
                lev.push_back(A.p);
                auto piece = [](std::function<V3(double)> f, double a, double b) { return std::function<V3(double)>([f, a, b](double t) { return f(a + (b - a) * t); }); };
                const double hr = std::max(1.0, std::round(faces[me].blendSides / 8.0));
                std::vector<double> rows;
                if (thin) {
                    const double f0 = len3(B.tip[i][0] - B.foot[i][0]) / len3(Bp.front() - B.foot[i][0]), f1 = len3(B.tip[i][1] - B.foot[i][1]) / len3(Bp.back() - B.foot[i][1]);
                    std::vector<V3> t; std::vector<std::function<V3(double)>> s;
                    for (int k = 0; k <= n; ++k) {
                        const double f = f0 + (f1 - f0) * k / n;
                        t.push_back(k == 0 ? B.tip[i][0] : k == n ? B.tip[i][1] : sl(A.p[k], Bp[k], f));
                        s.push_back(k == 0 ? edgeTo(B.cut[i][0], B.foot[i][0], B.tip[i][0]) : k == n ? edgeTo(B.cut[i][1], B.foot[i][1], B.tip[i][1]) : line(A.p[k], t[k]));
                    }
                    lev.push_back(t); sec.push_back(s); rows.push_back(1);
                }
                { // the two halves
                    std::vector<V3> m; std::vector<std::function<V3(double)>> s0, s1;
                    const std::vector<V3> low = lev.back();
                    for (int k = 0; k <= n; ++k) {
                        if (k == 0 || k == n) { const auto f = edgeTo(B.end[i][k ? 1 : 0], low[k], Bp[k]); m.push_back(f(0.5)); s0.push_back(piece(f, 0, 0.5)); s1.push_back(piece(f, 0.5, 1)); }
                        else { m.push_back(sl(low[k], Bp[k], 0.5)); s0.push_back(line(low[k], m[k])); s1.push_back(line(m[k], Bp[k])); }
                    }
                    lev.push_back(m); sec.push_back(s0); lev.push_back(Bp); sec.push_back(s1); rows.push_back(hr); rows.push_back(hr);
                }
                for (size_t r = 0; r + 1 < lev.size(); ++r) for (int k = 0; k < n; ++k) {
                    const auto lo = r == 0 ? A.s[k] : line(lev[r][k], lev[r][k + 1]);
                    const auto hi = r + 2 == lev.size() ? B.bs[i][k] : line(lev[r + 1][k], lev[r + 1][k + 1]);
                    if (!put3(I, lo, sec[r][k + 1], back(hi), back(sec[r][k]), 1, rows[r], "a buried corner's strip")) return true;
                }
                return true;
            }
        }
        return false;
    }
    // A ring block's loop at place lp (sample index plus fraction, wrapping): on its edge, at an interpolated parameter.
    V3 loopAt(size_t rb, double lp) const {
        const RingBlock& B = ringblocks[rb];
        const int N = (int)B.samples.size();
        double fl = std::floor(lp); const double t = lp - fl;
        int i = ((int)fl % N + N) % N;
        const RingBlock::Sample a = B.samples[i], b = B.samples[(i + 1) % N];
        const Handle(Geom_Curve)& gc = ringCurvesOf[rb][a.edge];
        const double ub = b.edge == a.edge && i + 1 < N ? b.u : ringEndsOf[rb][a.edge]; // the loop's last piece ends its edge
        return v3(gc->Value(a.u + (ub - a.u) * t));
    }
    std::vector<std::vector<Handle(Geom_Curve)>> ringCurvesOf;
    std::vector<std::vector<double>> ringEndsOf;
    // Closed free curves on walls: see RingBlock.
    void ringBlocks() {
        if (std::getenv("ANVIL_NORING")) return;
        for (const FaceInfo& I : faces) {
            if (!I.wall || I.blend || I.feat < 0 || ballGridOf(I.face)) continue;
            Feat& F = feats[I.feat];
            if (!F.rev) continue; // revolves (a ball, a cone) only, so far: extrude walls have their own blocks
            const Ent* Ep = F.ent(I.ent); if (!Ep || Ep->poly) continue;
            const Ent E = *Ep;
            if (CapCircle cap; capCircle(I, cap)) continue; // laid out round that circle (sphereCap): a block there would only give its nodes to both sides
            const bool wrapH = F.rev && F.closed;
            auto dom = [&](V3 p) { return V2{param(E, F.uv(p)), F.h(p)}; };
            for (TopExp_Explorer wx(I.face, TopAbs_WIRE); wx.More(); wx.Next()) {
                const TopoDS_Wire w = TopoDS::Wire(wx.Current());
                RingBlock B; B.host = I.feat; B.hostEnt = E.id;
                std::vector<Handle(Geom_Curve)> curves; std::vector<double> endU;
                std::vector<V2> D; std::vector<V3> P;
                bool ok = true;
                for (BRepTools_WireExplorer we(w, I.face); we.More() && ok; we.Next()) {
                    const TopoDS_Edge e = we.Current();
                    if (BRep_Tool::Degenerated(e) || BRep_Tool::IsClosed(e, I.face)) continue; // a seam or a pole: the loop is the rest
                    double f, l; const Handle(Geom_Curve) gc = BRep_Tool::Curve(e, f, l);
                    if (gc.IsNull()) { ok = false; break; }
                    const bool rv = we.Orientation() == TopAbs_REVERSED;
                    const int ei = (int)B.edges.size(); B.edges.push_back(e); curves.push_back(gc); endU.push_back(rv ? f : l);
                    const int n = 64;
                    double smin = 1e300, smax = -1e300, hmin = 1e300, hmax = -1e300;
                    for (int k = 0; k < n; ++k) { // an edge's end is the next one's start
                        const double u = rv ? l - (l - f) * k / n : f + (l - f) * k / n;
                        const V3 p = v3(gc->Value(u));
                        V2 d = dom(p);
                        if (!D.empty()) { if (wrapH) d.y = D.back().y + wrapPi(d.y - D.back().y); if (E.circle) d.x = D.back().x + wrapPi(d.x - D.back().x); }
                        smin = std::min(smin, d.x); smax = std::max(smax, d.x); hmin = std::min(hmin, d.y); hmax = std::max(hmax, d.y);
                        B.samples.push_back({ei, u}); D.push_back(d); P.push_back(p);
                    }
                    const double hTiny = F.rev ? 1e-6 : size * 1e-6;
                    if (smax - smin < 1e-6 || hmax - hmin < hTiny) ok = false; // along one of the wall's lines: not this case
                }
                auto skip = [&](const char* why) { if (std::getenv("ANVIL_LAYOUTDEBUG")) std::printf("    ring block on %s (%zu edges): %s\n", I.root.c_str(), B.edges.size(), why); };
                if (!ok || B.samples.size() < 16) { if (B.samples.size() >= 16) skip("a piece runs along a line"); continue; }
                for (size_t q = 0; q < B.edges.size() && ok; ++q) { // one chain, closed
                    const V3 e1 = v3(curves[q]->Value(endU[q]));
                    size_t first = 0; while (first < B.samples.size() && B.samples[first].edge != (int)((q + 1) % B.edges.size())) ++first;
                    if (first >= B.samples.size() || len3(e1 - P[first]) > tol * 1000) ok = false;
                }
                if (!ok) { skip("not one closed chain"); continue; }
                { // a blend's rail all round (a fillet's ring): another feature's own meeting has its own blocks
                    bool blendAll = true;
                    for (const TopoDS_Edge& e : B.edges) {
                        bool b = false;
                        for (const FaceInfo& J : faces) { if (!J.blend || b) continue; for (TopExp_Explorer ey(J.face, TopAbs_EDGE); ey.More() && !b; ey.Next()) if (ey.Current().IsSame(e)) b = true; }
                        if (!b) blendAll = false;
                    }
                    if (!blendAll) { skip("not a blend's rail"); continue; }
                }
                { // a loop round the axis comes back one turn on: not inside a block
                    const V2 d = dom(P.front());
                    const double y = wrapH ? D.back().y + wrapPi(d.y - D.back().y) : d.y, x = E.circle ? D.back().x + wrapPi(d.x - D.back().x) : d.x;
                    if (std::abs(y - D.front().y) > 1e-3 || std::abs(x - D.front().x) > 1e-3) { skip("goes round the axis"); continue; }
                }
                double s0 = 1e300, s1 = -1e300, h0 = 1e300, h1 = -1e300;
                for (V2 d : D) { s0 = std::min(s0, d.x); s1 = std::max(s1, d.x); h0 = std::min(h0, d.y); h1 = std::max(h1, d.y); }
                auto median = [](std::vector<double> v) { std::vector<double> d; for (size_t k = 1; k < v.size(); ++k) d.push_back(v[k] - v[k - 1]); if (d.empty()) return 0.0; std::sort(d.begin(), d.end()); return d[d.size() / 2]; };
                const std::vector<double>& ps = F.pos[E.id];
                const double stepS = E.curved() ? 2 * kPi / F.sides : median(ps), stepH = F.rev ? 2 * kPi / F.sides : median(F.heights);
                if (stepS <= 0 || stepH <= 0) continue;
                const double sc = (s0 + s1) / 2, hc = (h0 + h1) / 2;
                // The block: the host's own lines nearest outside the loop (a third of a step clear), so blocks sharing a
                // range share its lines and no new line makes a sliver; every line in its ranges is one of its own.
                std::vector<double> sl, hl; // the lines, unwrapped near the loop
                for (double v : ps) sl.push_back(E.circle ? sc + wrapPi(v - sc) : v);
                for (double h : F.heights) hl.push_back(wrapH ? hc + wrapPi(h - hc) : h);
                std::sort(sl.begin(), sl.end()); std::sort(hl.begin(), hl.end());
                auto below = [](const std::vector<double>& v, double x) { double b = -1e300; for (double a : v) if (a <= x) b = a; return b; };
                auto above = [](const std::vector<double>& v, double x) { for (double a : v) if (a >= x) return a; return 1e300; };
                const double bs0 = below(sl, s0 - stepS / 3), bs1 = above(sl, s1 + stepS / 3), bh0 = below(hl, h0 - stepH / 3), bh1 = above(hl, h1 + stepH / 3);
                if (bs0 < -1e299 || bs1 > 1e299) { skip("no line clear of it along the profile"); continue; }
                if (bh0 < -1e299 || bh1 > 1e299) { skip("no row clear of it"); continue; }
                std::vector<double> cols, rws;
                for (double v : sl) if (v >= bs0 - 1e-9 && v <= bs1 + 1e-9) cols.push_back(v);
                for (double h : hl) if (h >= bh0 - 1e-9 && h <= bh1 + 1e-9) rws.push_back(h);
                B.s0 = bs0; B.bs = bs1 - bs0; B.h0 = bh0; B.bh = bh1 - bh0;
                B.ks = (int)cols.size() - 1; B.kh = (int)rws.size() - 1;
                if (B.ks < 1 || B.kh < 1) continue;
                // Room: off the profile's ends (a pole, a wall's end), and under half a turn.
                if (E.circle ? B.bs > kPi : (B.s0 <= ps.front() + 1e-9 || B.s0 + B.bs >= ps.back() - 1e-9)) { skip("no room along the profile"); continue; }
                if (wrapH ? B.bh > kPi : (B.h0 <= F.heights.front() + 1e-9 || B.h0 + B.bh >= F.heights.back() - 1e-9)) { skip("no room along the rows"); continue; }
                bool clash = false; // another block over the same cells
                for (const RingBlock& R : ringblocks) {
                    if (R.host != B.host || R.hostEnt != B.hostEnt) continue;
                    const double ds = E.circle ? std::abs(wrapPi((R.s0 + R.bs / 2) - (B.s0 + B.bs / 2))) : std::abs((R.s0 + R.bs / 2) - (B.s0 + B.bs / 2));
                    const double dh = wrapH ? std::abs(wrapPi((R.h0 + R.bh / 2) - (B.h0 + B.bh / 2))) : std::abs((R.h0 + R.bh / 2) - (B.h0 + B.bh / 2));
                    if (ds < (R.bs + B.bs) / 2 - 1e-9 && dh < (R.bh + B.bh) / 2 - 1e-9) clash = true;
                }
                if (clash) { skip("over another block"); continue; }
                // The outline, counter-clockwise; the loop the same way round.
                for (int j = 0; j < B.ks; ++j) B.outline.push_back({cols[j], B.h0});
                for (int j = 0; j < B.kh; ++j) B.outline.push_back({B.s0 + B.bs, rws[j]});
                for (int j = 0; j < B.ks; ++j) B.outline.push_back({cols[B.ks - j], B.h0 + B.bh});
                for (int j = 0; j < B.kh; ++j) B.outline.push_back({B.s0, rws[B.kh - j]});
                auto ang = [&](V2 d) { return std::atan2((d.y - hc) / B.bh, (d.x - sc) / B.bs); };
                const int N = (int)D.size();
                double area = 0; for (int i = 0; i < N; ++i) { const V2 a = D[i], b = D[(i + 1) % N]; area += (a.x - sc) * (b.y - hc) / (B.bs * B.bh) - (b.x - sc) * (a.y - hc) / (B.bs * B.bh); }
                if (area < 0) { // clockwise: walk it the other way (each sample then starts the piece before it)
                    std::reverse(D.begin(), D.end()); std::reverse(P.begin(), P.end()); std::reverse(B.samples.begin(), B.samples.end());
                    // A reversed edge runs from its end: shift so each edge's samples start at its first (now last) point.
                    std::vector<RingBlock::Sample> sm; std::vector<V2> dm; std::vector<V3> pm;
                    // Rebuild in forward order of the reversed loop: edges reversed, each sampled from its other end.
                    sm.clear(); dm.clear(); pm.clear();
                    const int ne = (int)B.edges.size();
                    std::vector<TopoDS_Edge> es2; std::vector<Handle(Geom_Curve)> cs2; std::vector<double> en2;
                    for (int q = ne - 1; q >= 0; --q) {
                        // edge q walked backwards: from its end parameter to its start
                        int first = -1; for (int i = 0; i < N; ++i) if (B.samples[i].edge == q) { first = i; break; }
                        double uStart = 0, uEnd = endU[q];
                        for (int i = 0; i < N; ++i) if (B.samples[i].edge == q) uStart = B.samples[i].u; // the original first sample
                        (void)first;
                        const int ei = (int)es2.size(); es2.push_back(B.edges[q]); cs2.push_back(curves[q]); en2.push_back(uStart);
                        for (int k = 0; k < 64; ++k) {
                            const double u = uEnd + (uStart - uEnd) * k / 64;
                            const V3 p = v3(curves[q]->Value(u));
                            V2 d = dom(p);
                            if (!dm.empty()) { if (wrapH) d.y = dm.back().y + wrapPi(d.y - dm.back().y); if (E.circle) d.x = dm.back().x + wrapPi(d.x - dm.back().x); }
                            sm.push_back({ei, u}); dm.push_back(d); pm.push_back(p);
                        }
                    }
                    B.edges = es2; curves = cs2; endU = en2; B.samples = sm; D = dm; P = pm;
                }
                // The loop's angle at each sample, from the first outline node's, increasing.
                std::vector<double> A(N);
                const double a0 = ang(B.outline[0]);
                for (int i = 0; i < N; ++i) A[i] = ang(D[i]);
                for (int i = 1; i < N; ++i) A[i] = A[i - 1] + wrapPi(A[i] - A[i - 1]);
                if (std::abs(A[N - 1] + wrapPi(A[0] - A[N - 1]) - A[0] - 2 * kPi) > 1e-3) { skip("not once round its middle"); continue; }
                auto placeAt = [&](double phi) -> double { // the loop's place at angle phi (from the middle)
                    for (int i = 0; i < N; ++i) {
                        const double aa = A[i], ab = i + 1 < N ? A[i + 1] : A[0] + 2 * kPi;
                        double x = aa + std::fmod(phi - aa + 8 * kPi, 2 * kPi);
                        if (x >= aa && x < ab && ab > aa) return i + (x - aa) / (ab - aa);
                    }
                    return -1;
                };
                const int no = (int)B.outline.size();
                for (int j = 0; j < no; ++j) { const double lp = placeAt(ang(B.outline[j])); if (lp < 0) { ok = false; break; } B.nodeLp.push_back(lp); }
                if (!ok) continue;
                (void)a0;
                // The loop's vertices are nodes: each takes the nearest node's place.
                if (B.edges.size() > 1) {
                    std::vector<char> taken(no, 0);
                    for (int i = 0; i < N; ++i) {
                        if (i > 0 && B.samples[i].edge == B.samples[i - 1].edge) continue;
                        if (i == 0 && B.samples[N - 1].edge == B.samples[0].edge) continue;
                        int bj = -1; double bd = 1e300;
                        for (int j = 0; j < no; ++j) { double d = std::abs(B.nodeLp[j] - i); d = std::min(d, N - d); if (d < bd) { bd = d; bj = j; } }
                        if (bj < 0 || taken[bj]) { ok = false; break; }
                        taken[bj] = 1; B.nodeLp[bj] = i;
                    }
                }
                { // the nodes go once round the loop, in order
                    double tot = 0;
                    for (int j = 0; j < no; ++j) { const double a = B.nodeLp[j], b = B.nodeLp[(j + 1) % no]; const double d = std::fmod(b - a + 2.0 * N, (double)N); if (d <= 0) ok = false; tot += d; }
                    if (std::abs(tot - N) > 1e-6) ok = false;
                    if (!ok) { if (std::getenv("ANVIL_LAYOUTDEBUG")) std::printf("    ring block on %s: nodes out of order\n", I.root.c_str()); continue; }
                }
                // Commit: the curves, the wall's lines, the nodes.
                const size_t rb = ringblocks.size();
                ringCurvesOf.push_back(curves); ringEndsOf.push_back(endU);
                ringblocks.push_back(B);
                RingBlock& R = ringblocks.back();
                for (int j = 0; j < no; ++j) {
                    const V3 p = loopAt(rb, R.nodeLp[j]);
                    V2 d = dom(p); if (wrapH) d.y = hc + wrapPi(d.y - hc); if (E.circle) d.x = sc + wrapPi(d.x - sc);
                    R.nodes.push_back(p); R.nodeDom.push_back(d);
                    const int si = ((int)std::floor(R.nodeLp[j]) % N + N) % N;
                    addRailPt(R.edges[R.samples[si].edge], p);
                    if (std::abs(R.nodeLp[j] - std::round(R.nodeLp[j])) < 1e-12) addRailPt(R.edges[R.samples[(si + N - 1) % N].edge], p);
                }
                for (double v : cols) { const double w = E.circle ? wrapPi(v) : v; F.keep[E.id].insert(key(w)); F.pinned[E.id].insert(key(w)); }
                for (double hv : rws) { double h = hv; if (wrapH) { h = std::fmod(h + 4 * kPi, 2 * kPi); if (h > 2 * kPi - 1e-9) h = 0; } F.hkeep.insert(std::llround(h / (tol * 10))); }
                F.voids[E.id].push_back({R.s0, R.s0 + R.bs});
                if (wrapH) { const double a = std::fmod(R.h0 + 4 * kPi, 2 * kPi), b = a + R.bh; if (b <= 2 * kPi) F.hvoids.push_back({a, b}); else { F.hvoids.push_back({a, 2 * kPi + 1}); F.hvoids.push_back({-1, b - 2 * kPi}); } }
                else F.hvoids.push_back({R.h0, R.h0 + R.bh});
                // The ring's other side: a blend whose far face is a closed revolve round its own axis (a cone, a
                // shaft) takes the nodes' angles as that revolve's rows, so its strip pairs them one to one.
                for (const TopoDS_Edge& e : R.edges)
                    for (const FaceInfo& J : faces) {
                        if (!J.blend) continue;
                        bool has = false; for (TopExp_Explorer ey(J.face, TopAbs_EDGE); ey.More() && !has; ey.Next()) if (ey.Current().IsSame(e)) has = true;
                        if (!has) continue;
                        const std::string other = J.ra == I.root ? J.rb : J.rb == I.root ? J.ra : std::string();
                        const FaceInfo* Gi = other.empty() ? nullptr : faceByRootTouching(other, J.face);
                        if (!Gi || !Gi->wall || Gi->blend) continue;
                        Feat& G = feats[Gi->feat];
                        if (!G.rev || !G.closed || G.lockH || &G == &F) continue;
                        const TopoDS_Edge ge = sharedEdge(J.face, Gi->face);
                        TopoDS_Vertex va, vb; if (ge.IsNull()) continue; TopExp::Vertices(ge, va, vb);
                        if (va.IsNull() || !va.IsSame(vb)) continue; // its rail: one closed edge round its axis
                        std::vector<double> hs; for (V3 p : R.nodes) hs.push_back(G.h(p));
                        std::sort(hs.begin(), hs.end());
                        G.heights = hs; G.lockH = true;
                        if (std::getenv("ANVIL_LAYOUTDEBUG")) std::printf("    ring block: %s takes %zu rows from it\n", G.id.c_str(), hs.size());
                    }
                if (std::getenv("ANVIL_LAYOUTDEBUG")) std::printf("    ring block on %s: %d x %d cells, s %.3f..%.3f, h %.1f..%.1f deg, %d nodes on %zu edges\n", I.root.c_str(), R.ks, R.kh, R.s0, R.s0 + R.bs, R.h0 * 180 / kPi, (R.h0 + R.bh) * 180 / kPi, no, R.edges.size());
            }
        }
    }
    // A ball's face whose only boundary (besides its seam and poles) is one circle (a ball merged into another, its cut
    // too wide for a block): laid out round that circle's axis instead of its own, rows of the ball's step from the
    // circle in, then a circle in a square round the far pole. Its columns: the angles of the nodes across the blend
    // (the other ball's ring block), else the ball's sides.
    struct CapCircle { V3 C, u, at; double R = 0; std::vector<TopoDS_Edge> loop; }; // u: towards the far pole; at: on the circle
    bool capCircle(const FaceInfo& I, CapCircle& cap) {
        BRepAdaptor_Surface sa(I.face);
        if (sa.GetType() != GeomAbs_Sphere) return false;
        const gp_Sphere sp = sa.Sphere();
        const V3 C = v3(sp.Location()); const double R = sp.Radius();
        std::vector<TopoDS_Edge> loop;
        for (TopExp_Explorer ex(I.face, TopAbs_EDGE); ex.More(); ex.Next()) {
            const TopoDS_Edge e = TopoDS::Edge(ex.Current());
            if (BRep_Tool::Degenerated(e) || BRep_Tool::IsClosed(e, I.face)) continue;
            bool dup = false; for (const TopoDS_Edge& q : loop) if (q.IsSame(e)) dup = true;
            if (!dup) loop.push_back(e);
        }
        if (loop.empty()) return false;
        // The circle: its points' plane.
        std::vector<V3> pts;
        for (const TopoDS_Edge& e : loop) { BRepAdaptor_Curve c(e); for (int k = 0; k <= 16; ++k) pts.push_back(v3(c.Value(c.FirstParameter() + (c.LastParameter() - c.FirstParameter()) * k / 16))); }
        V3 m{}; for (V3 p : pts) m = m + p; m = m * (1.0 / pts.size());
        V3 nrm{}; for (size_t k = 0; k + 1 < pts.size(); ++k) nrm = nrm + cross3(pts[k] - m, pts[k + 1] - m);
        if (len3(nrm) < 1e-18) return false;
        V3 u = unit(nrm);
        for (V3 p : pts) if (std::abs(dot3(p - m, u)) > R * 1e-4) return false; // not one circle
        if (!onFace(I.face, C + u * R)) u = u * -1;                             // u: towards the far pole, on the face
        if (!onFace(I.face, C + u * R)) return false;
        if (I.feat >= 0 && feats[I.feat].rev && std::abs(dot3(u, feats[I.feat].U)) > 1 - 1e-6) return false; // round its own axis: its own rows do
        cap.C = C; cap.R = R; cap.u = u; cap.at = pts[0]; cap.loop = loop;
        return true;
    }
    std::map<const FaceInfo*, std::vector<V3>> capNodes; // each cap's nodes on its circle
    bool sphereCap(const FaceInfo& I) {
        CapCircle cap;
        if (!capCircle(I, cap)) return false;
        const V3 C = cap.C, u = cap.u; const double R = cap.R; const std::vector<TopoDS_Edge>& loop = cap.loop;
        const V3 e1 = unit(std::abs(u.x) < 0.9 ? cross3(u, V3{1, 0, 0}) : cross3(u, V3{0, 1, 0})), e2 = cross3(u, e1);
        auto sph = [C, R, u, e1, e2](double th, double ph) { return C + (u * std::cos(th) + (e1 * std::cos(ph) + e2 * std::sin(ph)) * std::sin(th)) * R; };
        auto phiOf = [C, e1, e2](V3 p) { return std::atan2(dot3(p - C, e2), dot3(p - C, e1)); };
        const double thRing = std::acos(std::clamp(dot3(unit(cap.at - C), u), -1.0, 1.0));
        // Columns: the nodes across the blend on the other side (a ring block's), else the ball's sides, evenly.
        std::vector<double> ph;
        for (const TopoDS_Edge& e : loop)
            for (const FaceInfo& J : faces) {
                if (!J.blend || !ph.empty()) continue;
                bool has = false; for (TopExp_Explorer ey(J.face, TopAbs_EDGE); ey.More() && !has; ey.Next()) if (ey.Current().IsSame(e)) has = true;
                if (!has) continue;
                for (const RingBlock& B : ringblocks) {
                    bool across = false;
                    for (const TopoDS_Edge& be : B.edges) for (TopExp_Explorer ey(J.face, TopAbs_EDGE); ey.More() && !across; ey.Next()) if (ey.Current().IsSame(be)) across = true;
                    if (across) { for (V3 p : B.nodes) ph.push_back(phiOf(p)); break; }
                }
                if (ph.empty()) for (const BallGrid& G : ballgrids) for (const BallLoop& L : G.loops) { // or a ball grid's hole
                    bool across = false; for (const TopoDS_Edge& be : L.edges) across = across || shares(J.face, be);
                    if (across && ph.empty()) for (const BallLoop::Node& nd : L.nodes) ph.push_back(phiOf(nd.p));
                }
                // or an earlier cap's of as many sides, so the strip between them pairs one to one (never a later one's: each would follow the other)
                const FaceInfo* O = faceByRootTouching(J.ra == I.root ? J.rb : J.ra, J.face);
                if (ph.empty() && O && O < &I && O->feat >= 0 && I.feat >= 0 && feats[O->feat].sides == feats[I.feat].sides)
                    if (auto it = capNodes.find(O); it != capNodes.end()) for (V3 p : it->second) ph.push_back(phiOf(p));
            }
        const int sides = I.feat >= 0 ? feats[I.feat].sides : 24;
        if (ph.empty()) for (int k = 0; k < sides; ++k) ph.push_back(-kPi + 2 * kPi * k / sides);
        std::sort(ph.begin(), ph.end());
        // The loop's vertices are nodes: each takes the nearest column.
        std::vector<V3> verts;
        if (loop.size() > 1) for (const TopoDS_Edge& e : loop) { TopoDS_Vertex a, b; TopExp::Vertices(e, a, b); for (const TopoDS_Vertex& v : {a, b}) { const V3 p = v3(BRep_Tool::Pnt(v)); bool d = false; for (V3 q : verts) if (len3(q - p) < tol * 100) d = true; if (!d) verts.push_back(p); } }
        std::set<int> held; // two vertices can be nearer each other than the columns are
        for (V3 v : verts) {
            const double a = phiOf(v); int bj = -1;
            for (int j = 0; j < (int)ph.size(); ++j) if (!held.count(j) && (bj < 0 || std::abs(wrapPi(ph[j] - a)) < std::abs(wrapPi(ph[bj] - a)))) bj = j;
            if (bj < 0) return false;
            ph[bj] = a; held.insert(bj);
        }
        std::sort(ph.begin(), ph.end());
        const int n = (int)ph.size();
        // The ring's nodes on the kernel edges.
        struct Node { V3 p; int edge = -1; double u = 0; };
        std::vector<Node> nodes(n);
        for (int j = 0; j < n; ++j) {
            const V3 q = sph(thRing, ph[j]);
            double bd = 1e300;
            for (size_t k = 0; k < loop.size(); ++k) {
                double f, l; const Handle(Geom_Curve) gc = BRep_Tool::Curve(loop[k], f, l);
                GeomAPI_ProjectPointOnCurve pr(gp_Pnt(q.x, q.y, q.z), gc, std::min(f, l), std::max(f, l));
                for (int s = 1; s <= pr.NbPoints(); ++s) if (pr.Distance(s) < bd) { bd = pr.Distance(s); nodes[j] = {v3(pr.Point(s)), (int)k, pr.Parameter(s)}; }
                for (double ue : {f, l}) { const V3 pe = v3(gc->Value(ue)); if (len3(pe - q) < bd) { bd = len3(pe - q); nodes[j] = {pe, (int)k, ue}; } }
            }
            if (nodes[j].edge < 0 || bd > R * 0.05) return false;
        }
        std::vector<V3>& mine = capNodes[&I]; mine.clear();
        for (const Node& nd : nodes) { addRailPt(loop[nd.edge], nd.p); mine.push_back(nd.p); }
        // Rows a column apart (2 pi / n) from the ring in, then round the far pole a circle in a square whose box (half
        // the circle's radius) has cells that size: a circle of 90 degrees for n nodes. Between box and circle, rows
        // morph from one to the other, as on a quad ball's pole.
        const double step = 2 * kPi / n;
        const double rWant = std::min(kPi / 2, thRing - step);
        const int rowsIn = std::clamp((int)std::lround((thRing - rWant) / step), 1, std::max(1, (int)std::floor(thRing / step) - 1));
        const double thIn = thRing - rowsIn * step;
        if (thIn <= step * 0.25) return false;
        const int bandRows = std::max(1, (int)std::lround(0.5 * thIn / step));
        std::vector<double> th; for (int r = 0; r <= rowsIn; ++r) th.push_back(thIn + (thRing - thIn) * r / std::max(1, rowsIn));
        auto map = [sph](V2 d) { return sph(len(d), std::atan2(d.y, d.x)); };
        circleInSquare(I, ph, {0, 0}, thIn, sides, map, bandRows);
        if (failed) return true;
        auto pol = [](double r, double a) { return V2{std::cos(a), std::sin(a)} * r; };
        for (int r = 0; r < rowsIn; ++r)
            for (int j = 0; j < n; ++j) {
                const double a0 = ph[j], a1 = j + 1 < n ? ph[j + 1] : ph[0] + 2 * kPi, r0 = th[r], r1 = th[r + 1];
                if (r + 1 < rowsIn) { // a domain patch: arcs round the far pole
                    Patch P; P.map = map;
                    P.c[0] = pol(r0, a0); P.c[1] = pol(r0, a1); P.c[2] = pol(r1, a1); P.c[3] = pol(r1, a0);
                    for (int k = 0; k < 4; ++k) { P.s[k].a = P.c[k]; P.s[k].b = P.c[(k + 1) % 4]; }
                    P.s[0].arc = true; P.s[0].c = {0, 0}; P.s[0].r = r0; P.s[0].a0 = a0; P.s[0].a1 = a1; P.s[0].circleSides = sides;
                    P.s[2].arc = true; P.s[2].c = {0, 0}; P.s[2].r = r1; P.s[2].a0 = a1; P.s[2].a1 = a0; P.s[2].circleSides = sides;
                    setNormal(P, I);
                    patches.push_back(P);
                    continue;
                }
                // The row on the ring: its outer side along the kernel edge, node to node.
                const Node A = nodes[j], B = nodes[(j + 1) % n];
                int ek = A.edge; double ua = A.u, ub = B.u;
                if (loop.size() > 1) { // a vertex node sits on two edges: take the edge both are on, maybe neither's own (a short one between two vertices)
                    ek = -1; double bd = 1e300;
                    for (size_t k = 0; k < loop.size(); ++k) {
                        double f, l, w[2]; const Handle(Geom_Curve) g = BRep_Tool::Curve(loop[k], f, l); bool has = true;
                        for (int s = 0; s < 2; ++s) { const V3 p = s ? B.p : A.p; if (len3(v3(g->Value(f)) - p) < tol * 100) { w[s] = f; continue; } if (len3(v3(g->Value(l)) - p) < tol * 100) { w[s] = l; continue; } GeomAPI_ProjectPointOnCurve pr(gp_Pnt(p.x, p.y, p.z), g, f, l); if (pr.NbPoints() && pr.LowerDistance() < tol * 100) w[s] = pr.LowerDistanceParameter(); else has = false; }
                        if (!has) continue;
                        const double d = len3(v3(g->Value((w[0] + w[1]) / 2)) - A.p); // two edges between the same vertices: the near way round
                        if (d < bd) { bd = d; ek = (int)k; ua = w[0]; ub = w[1]; }
                    }
                    if (ek < 0) return fail("a ball cap's ring nodes on two edges (" + I.root + ")"), true;
                }
                double f, l; const Handle(Geom_Curve) gc = BRep_Tool::Curve(loop[ek], f, l);
                // Along one closed edge, the short way: on past its start.
                const double whole = BRep_Tool::IsClosed(loop[ek]) ? l - f : 0;
                if (whole > 0) ub += std::round((ua - ub) / whole) * whole;
                auto onRing = [gc, f, l, whole](double u) { return v3(gc->Value(whole > 0 && (u < f || u > l) ? (u < f ? u + whole : u - whole) : u)); };
                const V3 pa3 = A.p, pb3 = B.p;
                Patch P;
                P.s3[0] = [map, r0, a0, a1](double t) { return map(V2{std::cos(a0 + (a1 - a0) * t), std::sin(a0 + (a1 - a0) * t)} * r0); };
                P.s3[1] = [map, r0, a1, pb3, R, C](double t) { (void)R; (void)C; return t >= 1 ? pb3 : map(V2{std::cos(a1), std::sin(a1)} * r0) * (1 - t) + pb3 * t; };
                P.s3[2] = [onRing, ua, ub, pa3, pb3](double t) { return t <= 0 ? pb3 : t >= 1 ? pa3 : onRing(ub + (ua - ub) * t); };
                P.s3[3] = [map, r0, a0, pa3](double t) { return t <= 0 ? pa3 : map(V2{std::cos(a0), std::sin(a0)} * r0) * t + pa3 * (1 - t); };
                for (int k = 0; k < 4; ++k) P.s[k].target = 1;
                if (!push3(P, I)) { fail("a ball cap's ring patch off its face (" + I.root + ")"); return true; }
                (void)r1;
            }
        if (std::getenv("ANVIL_LAYOUTDEBUG")) std::printf("    ball cap %s: %d columns, %d rows, ring at %.1f deg, square inside %.1f deg\n", I.root.c_str(), n, rowsIn, thRing * 180 / kPi, thIn * 180 / kPi);
        return true;
    }
    // A ring block's ring: each outline segment to the curve between its nodes.
    void ringPatches(const FaceInfo& I, size_t rb, std::function<V3(V2)> map) {
        const RingBlock& B = ringblocks[rb];
        const int n = (int)B.outline.size(), N = (int)B.samples.size();
        auto dline = [map](V2 a, V2 b) { return std::function<V3(double)>([map, a, b](double t) { return map(a + (b - a) * t); }); };
        for (int i = 0; i < n; ++i) {
            const int i1 = (i + 1) % n;
            const double la = B.nodeLp[i1]; double lb = B.nodeLp[i];
            if (lb > la) lb -= N; // back along the loop
            Patch P;
            P.s3[0] = dline(B.outline[i], B.outline[i1]);
            P.s3[1] = dline(B.outline[i1], B.nodeDom[i1]);
            P.s3[2] = [this, rb, la, lb](double t) { return loopAt(rb, la + (lb - la) * t); };
            P.s3[3] = dline(B.nodeDom[i], B.outline[i]);
            for (int k = 0; k < 4; ++k) P.s[k].target = 1;
            if (!push3(P, I)) {
                if (std::getenv("ANVIL_CELLDEBUG")) { const V3 a = P.s3[0](0), b = P.s3[1](0), c = P.s3[2](0), d = P.s3[3](0), m = coonsMid3(P); std::printf("      ring patch %d off: (%.2f %.2f %.2f) (%.2f %.2f %.2f) (%.2f %.2f %.2f) (%.2f %.2f %.2f) middle (%.2f %.2f %.2f)\n", i, a.x * 1e3, a.y * 1e3, a.z * 1e3, b.x * 1e3, b.y * 1e3, b.z * 1e3, c.x * 1e3, c.y * 1e3, c.z * 1e3, d.x * 1e3, d.y * 1e3, d.z * 1e3, m.x * 1e3, m.y * 1e3, m.z * 1e3); }
                fail("a ring block patch off its face (" + I.root + ")"); return;
            }
        }
    }
    void revBlocks() {
        for (const FaceInfo& I : faces) {
            if (I.blend || I.feat < 0) continue;
            Feat& F = feats[I.feat];
            if (F.rev) continue;
            if (I.wall && F.ent(I.ent)->curved()) continue; // flat walls only
            if (I.wall && F.ent(I.ent)->poly) continue;
            for (TopExp_Explorer ex(I.face, TopAbs_EDGE); ex.More(); ex.Next()) {
                const TopoDS_Edge e = TopoDS::Edge(ex.Current());
                BRepAdaptor_Curve cv(e);
                if (cv.GetType() != GeomAbs_Circle) continue;
                const gp_Circ ci = cv.Circle();
                const V3 c3 = v3(ci.Location()), n3 = v3(ci.Axis().Direction().XYZ());
                for (size_t gi = 0; gi < feats.size(); ++gi) {
                    Feat& G = feats[gi];
                    if (!G.rev || !G.closed || G.lockH) continue;
                    if (len3(cross3(n3, G.U)) > 1e-6) continue;
                    const V3 w = c3 - G.A;
                    if (len3(w - G.U * dot3(w, G.U)) > tol * 100) continue;
                    // The edge must bound one of G's faces.
                    bool rim = false;
                    for (const FaceInfo& J : faces) if (J.feat == (int)gi && !sharedEdge(J.face, I.face).IsNull()) rim = true;
                    for (const FaceInfo& J : faces) if (J.blend && !sharedEdge(J.face, I.face).IsNull()) { // a blend round the rim
                        for (const FaceInfo& K : faces) if (K.feat == (int)gi && !sharedEdge(K.face, J.face).IsNull()) rim = true;
                    }
                    if (!rim) continue;
                    RevBlock B; B.host = I.feat; B.guest = (int)gi; B.face = I.face; B.c = c3; B.r = ci.Radius();
                    const double m = 1.4 * B.r;
                    const V2 cd = flatDomain(I, c3);
                    // Lines of the host that cross the block stay: they end on its outline, and the rim gets a node
                    // facing each (set once the lines are final, in finishRevBlocks).
                    if (I.wall) {
                        const Ent& E = *F.ent(I.ent);
                        const double L = len(E.b - E.a);
                        const double s0 = cd.x - m / L, s1 = cd.x + m / L, h0 = cd.y - m, h1 = cd.y + m;
                        pin(F, E, s0); pin(F, E, s1); addHeight(F, h0); addHeight(F, h1);
                        B.hostEnt = E.id; B.lo = {s0, h0}; B.hi = {s1, h1};
                        const V2 dc[4] = {{s0, h0}, {s1, h0}, {s1, h1}, {s0, h1}};
                        for (int k = 0; k < 4; ++k) B.corner[k] = F.at(E.pt(dc[k].x), dc[k].y);
                    } else {
                        pinHostX(F, cd.x - m); pinHostX(F, cd.x + m); pinHostY(F, cd.y - m); pinHostY(F, cd.y + m);
                        const double hc = F.h(c3);
                        B.lo = {cd.x - m, cd.y - m}; B.hi = {cd.x + m, cd.y + m};
                        const V2 dc[4] = {{cd.x - m, cd.y - m}, {cd.x + m, cd.y - m}, {cd.x + m, cd.y + m}, {cd.x - m, cd.y + m}};
                        for (int k = 0; k < 4; ++k) B.corner[k] = F.at(dc[k], hc);
                    }
                    G.heights.clear();
                    for (int k = 0; k < 4; ++k) G.heights.push_back(G.h(B.corner[k]));
                    std::sort(G.heights.begin(), G.heights.end());
                    G.lockH = true; G.revBlockedBy = I.feat;
                    if (std::getenv("ANVIL_LAYOUTDEBUG")) std::printf("    revolve block: %s into %s, rim %.2f mm\n", G.id.c_str(), I.root.c_str(), B.r * 1e3);
                    rblocks.push_back(B);
                    break;
                }
            }
        }
    }
    // Once the junctions are in: each revolve block's own lines, k a side evenly (the rim gets 4k, one facing each outline
    // node, as a cap block's circle does). A host line already crossing the block takes the place of the nearest even
    // one, so no thin strip is left beside it.
    void revBlockLines() {
        for (const RevBlock& B : rblocks) {
            Feat& F = feats[B.host]; const Feat& G = feats[B.guest];
            const int k = std::max(2, (int)std::lround(G.sides / 4.0));
            // Evenly between lo and hi, snapped onto the existing lines strictly inside.
            auto evens = [k](double lo, double hi, const std::vector<double>& have) {
                const double step = (hi - lo) / k;
                std::vector<double> out;
                for (int i = 1; i < k; ++i) out.push_back(lo + step * i);
                for (double h : have) {
                    if (h <= lo + step * 0.25 || h >= hi - step * 0.25) continue;
                    int bi = -1; double bd = 1e300;
                    for (int i = 0; i < (int)out.size(); ++i) if (std::abs(out[i] - h) < bd) { bd = std::abs(out[i] - h); bi = i; }
                    if (bi >= 0 && bd < step * 0.5) out[bi] = h;
                }
                return out;
            };
            std::vector<double> xs, ys;
            if (B.hostEnt >= 0) { xs = F.pos[B.hostEnt]; ys = F.heights; } else capLines(F, xs, ys);
            const std::vector<double> ex = evens(B.lo.x, B.hi.x, xs), ey = evens(B.lo.y, B.hi.y, ys);
            if (B.hostEnt >= 0) {
                const Ent& E = *F.ent(B.hostEnt);
                for (double x : ex) pin(F, E, x);
                for (double y : ey) addHeight(F, y);
            } else {
                for (double x : ex) pinHostX(F, x);
                for (double y : ey) pinHostY(F, y);
            }
            if (std::getenv("ANVIL_LAYOUTDEBUG")) std::printf("    revolve block lines: %d a side (revolve sides %d)\n", k, G.sides);
        }
    }
    // Once the lines are final: a thin strip (two position lines much closer than their neighbours, like a slot's edge and
    // its chamfer's) on a flat wall ends just past the last point the part needs it, both lines together in a 3-to-1
    // between their neighbours, instead of running up the wall and across the caps. Only where that row is plain wall,
    // away from blocks, and only when every wall sharing the line (the caps join them) ends it the same way.
    void endThinStrips() {
        for (size_t fi = 0; fi < feats.size(); ++fi) {
            Feat& F = feats[fi];
            if (F.rev || F.heights.size() < 3) continue;
            const double hmin = F.heights.front(), hmax = F.heights.back();
            for (const Ent& E : F.ents) {
                if (E.curved() || E.poly || E.circle) continue;
                const std::vector<double>& ps = F.pos[E.id];
                if (ps.size() < 4) continue;
                const double L = len(E.b - E.a);
                // The wall's own vertices, as (position, height).
                std::vector<V2> vs; std::vector<const FaceInfo*> walls;
                for (const FaceInfo& I : faces) if (I.feat == (int)fi && I.wall && I.ent == E.id) {
                    walls.push_back(&I);
                    for (TopExp_Explorer ex(I.face, TopAbs_VERTEX); ex.More(); ex.Next()) { const V3 p = v3(BRep_Tool::Pnt(TopoDS::Vertex(ex.Current()))); vs.push_back({param(E, F.uv(p)), F.h(p)}); }
                }
                if (walls.empty()) continue;
                auto inBlock = [&](double v) {
                    for (const RevBlock& B : rblocks) if (B.host == (int)fi && B.hostEnt == E.id && v > B.lo.x - 1e-7 && v < B.hi.x + 1e-7) return true;
                    for (const WallBlock& B : wblocks) if (B.host == (int)fi && B.hostEnt == E.id && v > B.sc - 1e-7 && v < B.sc + B.bs + 1e-7) return true;
                    return false;
                };
                auto onWall = [&](double s, double h) { return on(F.at(E.pt(s), h)); };
                auto plainRow = [&](double s0, double s1, double h0, double h1) { // every sample of the row's span on the part
                    for (int i = 0; i <= 6; ++i) for (int j = 1; j < 4; ++j) if (!onWall(s0 + (s1 - s0) * i / 6, h0 + (h1 - h0) * j / 4)) return false;
                    return true;
                };
                (void)plainRow;
                for (size_t i = 1; i + 2 < ps.size(); ++i) {
                    const double prev = ps[i - 1], a = ps[i], b = ps[i + 1], next = ps[i + 2];
                    if ((b - a) * L > 0.35 * std::min(a - prev, next - b) * L) continue;
                    // Either line of the strip whose only anchors on this wall sit on one of its ends (a chamfer's end
                    // meeting the bottom edge): a vertex of the wall's outline, which the cell there takes as a crossing.
                    // The line stays on that cap only.
                    for (double v : {a, b}) {
                        if (inBlock(v) || F.ext[E.id].count(key(v))) continue;
                        double lo = 1e300, hi = -1e300;
                        for (V2 w : vs) if (std::abs(w.x - v) < 1e-7) { lo = std::min(lo, w.y); hi = std::max(hi, w.y); }
                        if (lo > hi || hi - lo > tol * 10) continue;
                        if (std::abs(lo - hmin) < tol * 10) F.ext[E.id][key(v)] = {hmin, hmin};
                        else if (std::abs(lo - hmax) < tol * 10) F.ext[E.id][key(v)] = {hmax, hmax};
                        else continue;
                        ++i; break;
                    }
                }
            }
            // Walls sharing a line through a cap must agree, or the cap would meet one of them at a node it doesn't have.
            auto coord = [](const Ent& E, double v, int& axis) { const V2 d = E.b - E.a, p = E.a + d * v; axis = std::abs(d.y) < 1e-9 * len(d) ? 0 : std::abs(d.x) < 1e-9 * len(d) ? 1 : 2; return axis == 0 ? p.x : p.y; };
            for (bool changed = true; changed;) {
                changed = false;
                for (const Ent& E : F.ents) {
                    if (!F.ext.count(E.id)) continue;
                    for (auto it = F.ext[E.id].begin(); it != F.ext[E.id].end();) {
                        int ax; const double c = coord(E, it->first * 1e-7, ax);
                        bool agree = ax != 2;
                        for (const Ent& E2 : F.ents) {
                            if (&E2 == &E || E2.curved() || E2.poly || E2.circle) continue;
                            for (double v2 : F.pos[E2.id]) {
                                int ax2; const double c2 = coord(E2, v2, ax2);
                                if (ax2 != ax || std::abs(c2 - c) > tol * 10) continue;
                                auto jt = F.ext.count(E2.id) ? F.ext[E2.id].find(key(v2)) : F.ext[E2.id].end();
                                if (jt == F.ext[E2.id].end() || std::abs(jt->second.first - it->second.first) > tol * 10 || std::abs(jt->second.second - it->second.second) > tol * 10) agree = false;
                            }
                        }
                        if (!agree) { it = F.ext[E.id].erase(it); changed = true; } else ++it;
                    }
                }
            }
            if (std::getenv("ANVIL_LAYOUTDEBUG"))
                for (const Ent& E : F.ents) if (F.ext.count(E.id)) for (auto& [k, r] : F.ext[E.id]) std::printf("    %s e%d: line at %.2f mm only on the cap at %.2f mm\n", F.id.c_str(), E.id, k * 1e-7 * len(E.b - E.a) * 1e3, r.first * 1e3);
        }
    }
    // A straight profile's grid lines, as a cap draws them.
    void capLines(Feat& F, std::vector<double>& xs, std::vector<double>& ys) {
        xs.clear(); ys.clear();
        for (const Ent& E : F.ents) {
            if (E.curved() || E.poly) continue;
            const V2 d = E.b - E.a;
            for (double t : F.pos[E.id]) {
                const V2 p = E.a + d * t;
                if (std::abs(d.y) < 1e-12 + 1e-9 * len(d)) xs.push_back(p.x);
                else if (std::abs(d.x) < 1e-12 + 1e-9 * len(d)) ys.push_back(p.y);
            }
        }
        auto uniq = [&](std::vector<double>& v) { std::sort(v.begin(), v.end()); std::vector<double> u; for (double x : v) if (u.empty() || x - u.back() > tol * 10) u.push_back(x); v = u; };
        uniq(xs); uniq(ys);
    }
    // A revolve block's outline nodes, counter-clockwise in the host's domain: its corners and every host line crossing it.
    std::vector<V2> blockOutline(const RevBlock& B) {
        Feat& F = feats[B.host];
        std::vector<double> xs, ys;
        if (B.hostEnt >= 0) { xs = F.pos[B.hostEnt]; ys = F.heights; } else capLines(F, xs, ys);
        const double e = 1e-9;
        std::vector<V2> O;
        for (double x : xs) if (x > B.lo.x - e && x < B.hi.x - e) O.push_back({x, B.lo.y});
        for (double y : ys) if (y > B.lo.y - e && y < B.hi.y - e) O.push_back({B.hi.x, y});
        for (auto it = xs.rbegin(); it != xs.rend(); ++it) if (*it < B.hi.x + e && *it > B.lo.x + e) O.push_back({*it, B.hi.y});
        for (auto it = ys.rbegin(); it != ys.rend(); ++it) if (*it < B.hi.y + e && *it > B.lo.y + e) O.push_back({B.lo.x, *it});
        return O;
    }
    V3 hostAt(const RevBlock& B, V2 d) const {
        const Feat& F = feats[B.host];
        if (B.hostEnt >= 0) return F.at(F.ent(B.hostEnt)->pt(d.x), d.y);
        return F.at(d, F.h(B.c));
    }
    // The revolve's angle paired with each outline node: a block corner faces its own angle, and the nodes between two
    // corners (evenly spaced, the block's own lines) are spread evenly between theirs, so the bore is evenly divided.
    std::vector<double> ringAngles(const RevBlock& B, const std::vector<V2>& O) {
        const Feat& G = feats[B.guest];
        const int n = (int)O.size();
        std::vector<int> cs;
        for (int k = 0; k < n; ++k)
            if ((std::abs(O[k].x - B.lo.x) < 1e-9 || std::abs(O[k].x - B.hi.x) < 1e-9) && (std::abs(O[k].y - B.lo.y) < 1e-9 || std::abs(O[k].y - B.hi.y) < 1e-9)) cs.push_back(k);
        std::vector<double> phi(n);
        for (int k = 0; k < n; ++k) phi[k] = G.h(hostAt(B, O[k]));
        if (cs.size() != 4) return phi;
        for (int c = 0; c < 4; ++c) {
            const int k0 = cs[c], k1 = cs[(c + 1) % 4];
            const int m = (k1 - k0 + n) % n;
            const double a0 = phi[k0], d = wrapPi(phi[k1] - a0);
            for (int i = 1; i < m; ++i) phi[(k0 + i) % n] = a0 + d * i / m;
        }
        return phi;
    }
    // Once the lines are final: the revolve's rows face the block's outline nodes.
    void finishRevBlocks() {
        for (const RevBlock& B : rblocks) {
            Feat& G = feats[B.guest];
            G.heights.clear();
            for (double a : ringAngles(B, blockOutline(B))) { a = std::fmod(a, 2 * kPi); if (a < 0) a += 2 * kPi; if (a > 2 * kPi - 1e-9) a = 0; G.heights.push_back(a); }
            std::sort(G.heights.begin(), G.heights.end());
            if (std::getenv("ANVIL_LAYOUTDEBUG")) { std::printf("    revolve %s rows:", G.id.c_str()); for (double h : G.heights) std::printf(" %.1f", h * 180 / kPi); std::printf("\n"); }
        }
        syncCopies();
    }
    // Inside a revolve block on this face: the cell is skipped, and the block's lower-left cell draws the ring between
    // the outline's nodes and the rim, one patch per outline side.
    bool revRing(const FaceInfo& I, std::function<V3(V2)> map, const V2 c[4]) {
        const V2 mid = (c[0] + c[2]) * 0.5;
        for (const RevBlock& B : rblocks) {
            if (!B.face.IsSame(I.face)) continue;
            if (mid.x <= B.lo.x || mid.x >= B.hi.x || mid.y <= B.lo.y || mid.y >= B.hi.y) continue;
            if (std::abs(c[0].x - B.lo.x) > 1e-9 || std::abs(c[0].y - B.lo.y) > 1e-9) return true;
            const Feat& G = feats[B.guest];
            const std::vector<V2> O = blockOutline(B);
            const int n = (int)O.size();
            const std::vector<double> phi = ringAngles(B, O);
            if (std::getenv("ANVIL_LAYOUTDEBUG")) { std::printf("    ring rows:"); for (double h : phi) std::printf(" %.1f", h * 180 / kPi); std::printf("; revolve now:"); for (double h : G.heights) std::printf(" %.1f", h * 180 / kPi); std::printf("\n"); }
            const RevBlock* Bp = &B;
            auto rim = [Bp, &G](double a) { return Bp->c + (G.R0 * std::cos(a) + G.W * std::sin(a)) * Bp->r; };
            const FaceInfo* Ip = &I;
            for (int k = 0; k < n; ++k) {
                const int k1 = (k + 1) % n;
                const double a0 = phi[k1], a1 = a0 + wrapPi(phi[k] - a0);
                Patch P; P.map = map;
                P.c[0] = O[k]; P.c[1] = O[k1]; P.c[2] = flatDomain(I, rim(a0)); P.c[3] = flatDomain(I, rim(a1));
                for (int q = 0; q < 4; ++q) { P.s[q].a = P.c[q]; P.s[q].b = P.c[(q + 1) % 4]; }
                P.s[2].fn = [this, Ip, rim, a0, a1](double t) { return flatDomain(*Ip, rim(a0 + (a1 - a0) * t)); };
                P.s[2].target = 1; // one rim segment per outline side: the block's lines set the bore's density
                setNormal(P, I);
                patches.push_back(P);
            }
            return true;
        }
        return false;
    }

    // A straight profile's grid line at x (running along Y) or at y (running along X).
    void pinHostX(Feat& F, double x) { for (const Ent& L : F.ents) { const V2 d = L.b - L.a; if (!L.curved() && std::abs(d.y) < 1e-9 * len(d)) { const double t = (x - L.a.x) / d.x; if (t > 1e-9 && t < 1 - 1e-9) pin(F, L, t); } } }
    void pinHostY(Feat& F, double y) { for (const Ent& L : F.ents) { const V2 d = L.b - L.a; if (!L.curved() && std::abs(d.x) < 1e-9 * len(d)) { const double t = (y - L.a.y) / d.y; if (t > 1e-9 && t < 1 - 1e-9) pin(F, L, t); } } }

    // Closed outlines of lines and arcs (slots, pockets) inside straight profile F (bounds lo, hi): see CapBlock.
    void profileBlocks(Feat& F, V2 lo, V2 hi) {
        const int fi = (int)(&F - &feats[0]);
        for (size_t gi = 0; gi < feats.size(); ++gi) {
            Feat& G = feats[gi];
            if ((int)gi == fi || std::abs(std::abs(dot3(G.D, F.D)) - 1) > 1e-7 || G.ents.empty()) continue;
            auto toF = [&](V2 g) { return F.uv(G.at(g, 0)); };
            bool ok = true, special = false;
            for (const Ent& E : G.ents) {
                if (E.circle || E.poly || G.blocked.count(E.id)) ok = false;
                if (E.arc) special = true;
                else { const V2 d = toF(E.b) - toF(E.a); if (std::abs(d.x) > 1e-9 * len(d) && std::abs(d.y) > 1e-9 * len(d)) special = true; } // slanted
            }
            if (!ok || !special) continue; // circles have their own blocks; outlines along the grid carry their lines
            // Chain the curves into one loop (in G's coordinates): piece k is entity idx[k], walked from its a or its b.
            std::vector<int> idx; std::vector<char> rev; std::vector<char> used(G.ents.size(), 0);
            idx.push_back(0); rev.push_back(0); used[0] = 1;
            auto endOf = [&](int k, bool r) { return r ? G.ents[k].a : G.ents[k].b; };
            auto startOf = [&](int k, bool r) { return r ? G.ents[k].b : G.ents[k].a; };
            while (true) {
                const V2 e = endOf(idx.back(), rev.back());
                if (len(e - startOf(idx[0], rev[0])) < tol * 10 && idx.size() > 1) break;
                int nx = -1; bool nr = false;
                for (size_t k = 0; k < G.ents.size(); ++k) if (!used[k]) {
                    if (len(G.ents[k].a - e) < tol * 10) { nx = (int)k; nr = false; break; }
                    if (len(G.ents[k].b - e) < tol * 10) { nx = (int)k; nr = true; break; }
                }
                if (nx < 0) { fail("a profile that isn't one closed loop: not yet"); return; }
                idx.push_back(nx); rev.push_back(nr); used[nx] = 1;
            }
            if ((int)idx.size() != (int)G.ents.size()) { fail("a profile of several loops: not yet"); return; }
            // Its extent in F, arcs sampled.
            V2 plo{1e300, 1e300}, phi{-1e300, -1e300};
            double area = 0;
            for (size_t k = 0; k < idx.size(); ++k) {
                const Ent& E = G.ents[idx[k]];
                for (int j = 0; j <= 32; ++j) { const V2 p = toF(E.arc ? E.pt(E.a0 + (E.a1 - E.a0) * j / 32) : E.a + (E.b - E.a) * (j / 32.0)); plo.x = std::min(plo.x, p.x); plo.y = std::min(plo.y, p.y); phi.x = std::max(phi.x, p.x); phi.y = std::max(phi.y, p.y); }
                const V2 p = toF(startOf(idx[k], rev[k])), q = toF(endOf(idx[k], rev[k]));
                area += p.x * q.y - q.x * p.y;
            }
            if (plo.x < lo.x - tol || plo.y < lo.y - tol || phi.x > hi.x + tol || phi.y > hi.y + tol) continue;
            const double m = 0.4 * 0.5 * std::min(phi.x - plo.x, phi.y - plo.y);
            CapBlock B; B.host = fi; B.guest = (int)gi;
            B.blo = {std::max(lo.x, plo.x - m), std::max(lo.y, plo.y - m)}; B.bhi = {std::min(hi.x, phi.x + m), std::min(hi.y, phi.y + m)};
            const V2 corner[4] = {B.blo, {B.bhi.x, B.blo.y}, B.bhi, {B.blo.x, B.bhi.y}};
            // Each block corner meets the outline at the nearest of: a vertex, or an arc's point facing it.
            std::map<int, std::vector<double>> extra; // per entity: angles added for corners
            std::vector<V2> matched;                  // vertices a corner took
            for (const V2& cF : corner) {
                const V2 cg = G.uv(F.at(cF, 0));
                double best = 1e300; int be = -1; double ba = 0; V2 bv{};
                for (const Ent& E : G.ents) {
                    for (V2 v : {E.a, E.b}) if (len(v - cg) < best) { best = len(v - cg); be = -1; bv = v; }
                    if (!E.arc) continue;
                    const double s = param(E, cg);
                    if (s <= E.a0 + 1e-6 || s >= E.a1 - 1e-6) continue;
                    const double d = len(E.pt(s) - cg);
                    if (d < best - tol) { best = d; be = E.id; ba = s; }
                }
                if (be >= 0) extra[be].push_back(ba); else matched.push_back(bv);
            }
            // The guest's positions are its nodes; it joins F through the ring.
            for (const Ent& E : G.ents) {
                std::vector<double>& ps = G.pos[E.id];
                if (E.arc) { ps = {E.a0, E.a1}; for (double a : extra[E.id]) ps.push_back(a); std::sort(ps.begin(), ps.end()); }
                else ps = {0.0, 1.0};
                G.pinned[E.id].clear(); for (double p : ps) G.pinned[E.id].insert(key(p));
                G.blocked.insert(E.id); G.blockedBy[E.id] = fi;
            }
            // The nodes, counter-clockwise in F.
            for (size_t k = 0; k < idx.size(); ++k) {
                const Ent& E = G.ents[idx[k]];
                std::vector<double> ps = G.pos[E.id];
                if (rev[k]) std::reverse(ps.begin(), ps.end());
                for (size_t j = 0; j + 1 < ps.size(); ++j) {
                    B.nodes.push_back(toF(E.pt(ps[j])));
                    B.pieceArc.push_back(E.arc); B.pieceC.push_back(toF(E.c)); B.pieceR.push_back(E.r);
                }
            }
            if (area < 0) { // clockwise in F: walk it the other way (a piece now runs from node i to i + 1 backwards)
                std::reverse(B.nodes.begin(), B.nodes.end());
                std::reverse(B.pieceArc.begin(), B.pieceArc.end()); std::reverse(B.pieceC.begin(), B.pieceC.end()); std::reverse(B.pieceR.begin(), B.pieceR.end());
                // piece i joined nodes i and i+1 before; after reversing, node i+1 comes first: shift pieces by one
                std::rotate(B.pieceArc.begin(), B.pieceArc.begin() + 1, B.pieceArc.end());
                std::rotate(B.pieceC.begin(), B.pieceC.begin() + 1, B.pieceC.end());
                std::rotate(B.pieceR.begin(), B.pieceR.begin() + 1, B.pieceR.end());
            }
            // The host's lines: the block's edges, and through every vertex no corner took, across the block side it
            // faces (so the block's edge has a node for every outline node).
            pinHostX(F, B.blo.x); pinHostX(F, B.bhi.x); pinHostY(F, B.blo.y); pinHostY(F, B.bhi.y);
            {
                const V2 ctr = (B.blo + B.bhi) * 0.5, half = (B.bhi - B.blo) * 0.5;
                std::vector<V2> seen;
                for (const Ent& E : G.ents)
                    for (V2 v : {E.a, E.b}) {
                        bool skip = false;
                        for (V2 m2 : matched) if (len(m2 - v) < tol * 10) skip = true;
                        for (V2 s2 : seen) if (len(s2 - v) < tol * 10) skip = true;
                        if (skip) continue;
                        seen.push_back(v);
                        const V2 p = toF(v);
                        if (std::abs(p.x - ctr.x) / half.x > std::abs(p.y - ctr.y) / half.y) pinHostY(F, p.y); else pinHostX(F, p.x);
                    }
            }
            if (std::getenv("ANVIL_LAYOUTDEBUG")) std::printf("    profile block: %s in %s, %zu nodes, box %.2f %.2f .. %.2f %.2f mm\n", G.id.c_str(), F.id.c_str(), B.nodes.size(), B.blo.x * 1e3, B.blo.y * 1e3, B.bhi.x * 1e3, B.bhi.y * 1e3);
            cblocks.push_back(B);
        }
    }

    // Junctions: every vertex of a feature's faces adds its level, and its position on any of the feature's curves.
    void junctions() {
        for (const FaceInfo& I : faces) {
            if (I.blend) continue;
            Feat& F = feats[I.feat];
            for (TopExp_Explorer ex(I.face, TopAbs_VERTEX); ex.More(); ex.Next()) {
                const V3 p = v3(BRep_Tool::Pnt(TopoDS::Vertex(ex.Current())));
                addHeight(F, F.h(p));
                const V2 u = F.uv(p);
                for (const Ent& E : F.ents) if (distTo(E, u) < tol * 100) pin(F, E, param(E, u));
            }
        }
        // A circle of another feature inside a straight profile (a hole, a boss) takes a block of that profile's grid:
        // the profile's lines are pinned at a square round it, and the circle's columns are the block's corners, so the
        // plate's loops run straight round it and the joint is all quads (the modeller's rule: match the host's
        // segments). Its divisions come from the count solve.
        for (Feat& F : feats) {
            if (F.rev) continue;
            bool straight = true; V2 lo{1e300, 1e300}, hi{-1e300, -1e300};
            for (const Ent& E : F.ents) { if (E.curved()) straight = false; for (V2 p : {E.a, E.b}) { lo.x = std::min(lo.x, p.x); lo.y = std::min(lo.y, p.y); hi.x = std::max(hi.x, p.x); hi.y = std::max(hi.y, p.y); } }
            if (!straight || F.ents.empty()) continue;
            struct Block { Feat* G; Ent E; V2 c, blo, bhi; };
            std::vector<Block> blocks;
            for (Feat& G : feats) {
                if (&G == &F || std::abs(std::abs(dot3(G.D, F.D)) - 1) > 1e-7) continue;
                for (const Ent& E : G.ents) {
                    if (!E.circle || G.blocked.count(E.id)) continue;
                    const V2 c = F.uv(G.at(E.c, 0));
                    if (c.x - E.r < lo.x - tol || c.x + E.r > hi.x + tol || c.y - E.r < lo.y - tol || c.y + E.r > hi.y + tol) continue;
                    const double b = 1.4 * E.r;
                    blocks.push_back({&G, E, c, {std::max(lo.x, c.x - b), std::max(lo.y, c.y - b)}, {std::min(hi.x, c.x + b), std::min(hi.y, c.y + b)}});
                }
            }
            // Concentric circles (a counterbore over its hole) share one block, the biggest: the caps share the
            // profile's lines, so a smaller block's lines would cut the bigger circle on the other cap.
            for (Block& P : blocks)
                for (const Block& Q : blocks)
                    if (len(P.c - Q.c) < tol * 10) { P.blo.x = std::min(P.blo.x, Q.blo.x); P.blo.y = std::min(P.blo.y, Q.blo.y); P.bhi.x = std::max(P.bhi.x, Q.bhi.x); P.bhi.y = std::max(P.bhi.y, Q.bhi.y); }
            // Two blocks side by side whose facing edges overlap or nearly meet: the gap between their circles is split
            // in three even strips (ring, strip, ring). Lines a sliver apart would show once subdivided, and one shared
            // line would put 6 edges on its ends, a pole a modeller never leaves.
            for (size_t i = 0; i < blocks.size(); ++i)
                for (size_t j = 0; j < blocks.size(); ++j) {
                    if (i == j) continue;
                    Block &P = blocks[i], &Q = blocks[j];
                    const double near = 0.5 * std::min(P.E.r, Q.E.r);
                    for (int ax = 0; ax < 2; ++ax) {
                        auto co = [ax](V2& v) -> double& { return ax == 0 ? v.x : v.y; };
                        auto across = [ax](const V2& v) { return ax == 0 ? v.y : v.x; };
                        if (co(P.c) >= co(Q.c)) continue; // P before Q along this axis
                        if (std::min(across(P.bhi), across(Q.bhi)) <= std::max(across(P.blo), across(Q.blo))) continue; // not side by side
                        if (co(Q.blo) - co(P.bhi) > near) continue;
                        const double a = co(P.c) + P.E.r, b = co(Q.c) - Q.E.r;
                        co(P.bhi) = a + (b - a) / 3; co(Q.blo) = a + 2 * (b - a) / 3;
                    }
                }
            for (const Block& B : blocks) {
                    Feat& G = *B.G; const Ent& E = B.E; const V2 blo = B.blo, bhi = B.bhi;
                    for (const Ent& L : F.ents) {
                        const V2 d = L.b - L.a;
                        if (std::abs(d.y) < 1e-9 * len(d)) for (double x : {blo.x, bhi.x}) { const double t = (x - L.a.x) / d.x; if (t > 1e-9 && t < 1 - 1e-9) pin(F, L, t); }
                        if (std::abs(d.x) < 1e-9 * len(d)) for (double y : {blo.y, bhi.y}) { const double t = (y - L.a.y) / d.y; if (t > 1e-9 && t < 1 - 1e-9) pin(F, L, t); }
                    }
                    std::vector<double>& ps = G.pos[E.id];
                    ps.clear(); G.pinned[E.id].clear();
                    for (V2 corner : {blo, V2{bhi.x, blo.y}, bhi, V2{blo.x, bhi.y}}) {
                        const V2 g = G.uv(F.at(corner, 0));
                        const double a = std::atan2(g.y - E.c.y, g.x - E.c.x);
                        ps.push_back(a); G.pinned[E.id].insert(key(a));
                    }
                    std::sort(ps.begin(), ps.end());
                    G.blocked.insert(E.id);
                    G.blockedBy[E.id] = (int)(&F - &feats[0]);
            }
            profileBlocks(F, lo, hi);
            if (failed) return;
        }
        wallBlocks();
        if (failed) return;
        revBlocks();
        ringBlocks();
        // Support loops (ANVIL_SUPPORT): beside each junction, a line a small step away on both sides, so a sharp
        // junction keeps its shape once subdivided.
        if (std::getenv("ANVIL_SUPPORT"))
            for (Feat& F : feats) {
                const double da = 0.2 * 2 * kPi / F.sides;
                for (const Ent& E : F.ents) {
                    if (!E.circle || F.blocked.count(E.id)) continue;
                    std::vector<double> pins; for (double p : F.pos[E.id]) if (F.pinned[E.id].count(key(p))) pins.push_back(p);
                    for (double p : pins) {
                        if (F.keep.count(E.id) && F.keep[E.id].count(key(p))) continue; // a block's line is smooth: no support
                        pin(F, E, wrapPi(p - da)); pin(F, E, wrapPi(p + da));
                    }
                }
                std::vector<double> hs = F.heights;
                if (hs.size() < 2) continue;
                const double lo = hs.front(), hi = hs.back();
                for (size_t k = 0; k < hs.size(); ++k) {
                    const double gap = std::min(k > 0 ? hs[k] - hs[k - 1] : 1e300, k + 1 < hs.size() ? hs[k + 1] - hs[k] : 1e300);
                    const double d = 0.15 * gap;
                    if (F.hkeep.count(std::llround(hs[k] / (tol * 10)))) continue; // a block's row is smooth: no support
                    if (hs[k] > lo + 1e-9 && hs[k] < hi - 1e-9) { addHeight(F, hs[k] - d); addHeight(F, hs[k] + d); }
                    else if (hs[k] <= lo + 1e-9) addHeight(F, hs[k] + d);
                    else addHeight(F, hs[k] - d);
                }
            }
        // Even spacing: between two pinned positions, the free ones are spread evenly (a sudden change of size
        // shows as a wave once subdivided), keeping their number.
        for (Feat& F : feats)
            for (const Ent& E : F.ents) {
                if (F.blocked.count(E.id)) continue; // a block's corners: their divisions come from the counts
                std::vector<double>& ps = F.pos[E.id];
                const int n = (int)ps.size();
                std::vector<int> pins;
                for (int k = 0; k < n; ++k) if (F.pinned[E.id].count(key(ps[k]))) pins.push_back(k);
                if (pins.empty() || (!E.circle && pins.size() < 2)) continue;
                // Between two pins, as many intervals as the span holds at the feature's step (a circle's 360/sides),
                // all equal; a line's free positions keep their number.
                std::vector<double> out;
                const int np = (int)pins.size();
                const double step = 2 * kPi / F.sides;
                const int nint = E.circle ? np : np - 1;
                std::vector<double> A0(nint), A1(nint), want(nint); std::vector<int> cnt(nint); std::vector<char> fixed(nint, 0);
                for (int q = 0; q < nint; ++q) {
                    const int i0 = pins[q], i1 = E.circle ? pins[(q + 1) % np] : pins[q + 1];
                    double a0 = ps[i0], a1 = ps[i1];
                    int c = (i1 - i0 + n) % n; if (c == 0) c = n; // a single pin on a circle: all the way round
                    if (E.circle) { a1 = a0 + std::fmod(a1 - a0 + 4 * kPi, 2 * kPi); if (a1 <= a0 + 1e-12) a1 += 2 * kPi; want[q] = (a1 - a0) / step; c = std::max(1, (int)std::lround(want[q])); }
                    else if (E.arc) { want[q] = (a1 - a0) / step; c = std::max(1, (int)std::lround(want[q])); } // an arc counts by angle too
                    if (inVoid(F, E, E.circle ? wrapPi((a0 + a1) / 2) : (a0 + a1) / 2)) { c = 1; fixed[q] = 1; } // a block: one cell
                    A0[q] = a0; A1[q] = a1; cnt[q] = c;
                }
                // A circle's total a multiple of four (its cap's quarters must be equal): one more or one less where
                // the rounding was furthest off.
                if (E.circle) for (int guard = 0; guard < 8; ++guard) {
                    int total = 0; for (int c : cnt) total += c;
                    if (total % 4 == 0) break;
                    const int dir = (total % 4 <= 2) ? -1 : 1;
                    int b = -1; double bd = -1e300;
                    for (int q = 0; q < nint; ++q) { const double gain = dir * (want[q] - cnt[q]); if (!fixed[q] && cnt[q] + dir >= 1 && gain > bd) { bd = gain; b = q; } }
                    if (b < 0) break;
                    cnt[b] += dir;
                }
                for (int q = 0; q < nint; ++q) {
                    out.push_back(A0[q]);
                    for (int k = 1; k < cnt[q]; ++k) { const double v = A0[q] + (A1[q] - A0[q]) * k / cnt[q]; out.push_back(E.circle ? wrapPi(v) : v); }
                }
                if (!E.circle) {
                    out.push_back(ps[pins.back()]);
                    // Positions outside the pinned ones (a line's ends a blend rounded away) stay as they are.
                    for (int k = 0; k < pins.front(); ++k) out.push_back(ps[k]);
                    for (int k = pins.back() + 1; k < n; ++k) out.push_back(ps[k]);
                }
                for (double& v : out) for (int k = 0; k < n; ++k) if (F.pinned[E.id].count(key(ps[k])) && same(E, v, ps[k])) v = ps[k];
                std::sort(out.begin(), out.end());
                ps = out;
            }
    }

    // Where a feature's lines cross a kernel edge between its face and another feature's face, the line carries on
    // into the other face, along that face's grid direction most across the edge.
    bool carry() {
        TopTools_IndexedDataMapOfShapeListOfShape e2f;
        TopExp::MapShapesAndAncestors(build.shape, TopAbs_EDGE, TopAbs_FACE, e2f);
        auto infoOf = [&](const TopoDS_Shape& f) -> const FaceInfo* { for (const FaceInfo& I : faces) if (I.face.IsSame(f)) return &I; return nullptr; };
        bool changed = false;
        for (int k = 1; k <= e2f.Extent(); ++k) {
            const TopoDS_Edge E = TopoDS::Edge(e2f.FindKey(k));
            if (BRep_Tool::Degenerated(E)) continue;
            std::vector<const FaceInfo*> fs;
            for (TopTools_ListOfShape::Iterator it(e2f.FindFromIndex(k)); it.More(); it.Next()) if (const FaceInfo* I = infoOf(it.Value())) fs.push_back(I);
            if (fs.size() != 2 || fs[0]->blend || fs[1]->blend || fs[0]->feat == fs[1]->feat) continue;
            BRepAdaptor_Curve c(E);
            const int n = 400;
            std::vector<V3> pts;
            for (int i = 0; i <= n; ++i) pts.push_back(v3(c.Value(c.FirstParameter() + (c.LastParameter() - c.FirstParameter()) * i / n)));
            for (int side = 0; side < 2; ++side) {
                const FaceInfo& A = *fs[side];
                const FaceInfo& B = *fs[1 - side];
                // A block's ring joins the two: no line crosses it either way.
                auto blockedOn = [&](const FaceInfo& X, const FaceInfo& Y) { return X.wall && feats[X.feat].blockedOn(X.ent, Y.feat); };
                if (blockedOn(B, A)) continue;
                if (feats[A.feat].revBlockedBy == B.feat || feats[B.feat].revBlockedBy == A.feat) continue; // a revolve's ring
                // A's line values and A's coordinate along the edge, for each family that applies on face A.
                std::vector<std::pair<std::function<double(V3)>, std::vector<double>>> fams;
                Feat& FA = feats[A.feat];
                std::vector<int> famEnt; // the entity of each family (0: heights)
                fams.push_back({[&FA](V3 p) { return FA.h(p); }, FA.heights}); famEnt.push_back(0);
                // A circle that took a block of B's grid joins B through the block's ring, not as grid lines.
                auto joinsByBlock = [&](const Ent& ea) { return FA.blockedOn(ea.id, B.feat); };
                if (A.wall) {
                    const Ent* EA = FA.ent(A.ent);
                    const Ent ea = *EA;
                    if (!joinsByBlock(ea)) { fams.push_back({[this, &FA, ea](V3 p) { return param(ea, FA.uv(p)); }, FA.pos[ea.id]}); famEnt.push_back(ea.id); }
                } else for (const Ent& ea : FA.ents) if (!joinsByBlock(ea)) { fams.push_back({[this, &FA, ea](V3 p) { return param(ea, FA.uv(p)); }, FA.pos[ea.id]}); famEnt.push_back(ea.id); }
                for (size_t fk = 0; fk < fams.size(); ++fk) {
                    auto& [coord, vals] = fams[fk];
                    std::vector<double> cv(pts.size());
                    for (size_t i = 0; i < pts.size(); ++i) cv[i] = coord(pts[i]);
                    // Only A's own lines go on: lines A was given stop here, or they'd be passed round for ever.
                    const std::set<long long>* given = fk == 0 ? &FA.hgiven : nullptr;
                    if (fk > 0) { const int eid = famEnt[fk]; given = &FA.given[eid]; }
                    for (double v : vals)
                        if (given->count(fk == 0 ? std::llround(v / (tol * 10)) : key(v))) continue; else
                        for (size_t i = 0; i + 1 < pts.size(); ++i) {
                            double d0 = cv[i] - v, d1 = cv[i + 1] - v;
                            if (std::abs(d0) > 1 || std::abs(d1) > 1) { d0 = wrapPi(d0); d1 = wrapPi(d1); } // angles
                            if (!((d0 <= 0 && d1 > 0) || (d0 >= 0 && d1 < 0)) || std::abs(d1 - d0) > 1) continue;
                            const double t = d0 / (d0 - d1);
                            const V3 p = pts[i] + (pts[i + 1] - pts[i]) * t, tan = unit(pts[i + 1] - pts[i]);
                            changed |= carryInto(B, p, tan);
                        }
                }
            }
        }
        return changed;
    }
    bool carrying = false; // lines added now were given by another feature
    bool carryInto(const FaceInfo& B, V3 p, V3 tan) {
        carrying = true;
        const bool r = carryIntoInner(B, p, tan);
        carrying = false;
        return r;
    }
    bool carryIntoInner(const FaceInfo& B, V3 p, V3 tan) {
        Feat& F = feats[B.feat];
        if (B.wall) {
            const Ent& E = *F.ent(B.ent);
            // A wall's lines: columns along D, rows along the curve. The one most across the edge.
            if (std::abs(dot3(tan, F.rowAcross(p))) < 0.7) return addPos(F, E, param(E, F.uv(p)));
            return addHeight(F, F.h(p));
        }
        // A cap: a circle profile takes the angle; a straight profile's grid line runs along X or Y, whichever is most
        // across the edge, and its position goes to the entities it crosses.
        const V2 u = F.uv(p);
        bool changed = false;
        for (const Ent& E : F.ents) if (E.curved()) changed |= addPos(F, E, param(E, u));
        const double ax = std::abs(dot3(tan, F.X)), ay = std::abs(dot3(tan, F.Y));
        const bool alongX = ax < ay; // the line runs along X: constant y
        for (const Ent& E : F.ents) {
            if (E.curved() || E.poly) continue;
            const V2 d = E.b - E.a;
            const bool entAlongY = std::abs(d.x) < 1e-9 * len(d) + 1e-12, entAlongX = std::abs(d.y) < 1e-9 * len(d) + 1e-12;
            if (alongX && entAlongY && u.y > std::min(E.a.y, E.b.y) && u.y < std::max(E.a.y, E.b.y)) changed |= addPos(F, E, (u.y - E.a.y) / d.y);
            if (!alongX && entAlongX && u.x > std::min(E.a.x, E.b.x) && u.x < std::max(E.a.x, E.b.x)) changed |= addPos(F, E, (u.x - E.a.x) / d.x);
        }
        return changed;
    }

    // --- faces ---
    void wall(const FaceInfo& I) {
        if (const BallGrid* G = ballGridOf(I.face)) { ballPatches(I, *G); return; }
        if (buriedFace(I)) return;
        if (sphereCap(I)) return;
        Feat& F = feats[I.feat];
        const Ent E = *F.ent(I.ent);
        const std::vector<double> ps = F.pos[E.id], hs = F.heights;
        const int nc = (int)ps.size();
        auto pt = [&](double s, double h) { return F.at(E.pt(s), h); }; // s: angle or position
        const Feat* Fp = &F;
        const Ent Ec = E;
        auto map = [Fp, Ec](V2 d) { return Fp->at(Ec.pt(d.x), d.y); };
        {
            std::vector<const WallBlock*> gb;
            for (const WallBlock& B : wblocks) if (B.guest == I.feat && B.guestEnt == E.id) gb.push_back(&B);
            if (gb.size() == 1) { guestWall(I, *gb[0], map); return; }
            if (gb.size() == 2) { guestWallBetween(I, *gb[0], *gb[1], map); return; }
        }
        // Rows: between heights, and round the back for a full revolve.
        std::vector<std::pair<double, double>> rowsH;
        for (size_t j = 0; j + 1 < hs.size(); ++j) rowsH.push_back({hs[j], hs[j + 1]});
        if (F.closed && !hs.empty()) rowsH.push_back({hs.back(), hs.front() + 2 * kPi});
        // A revolve's curve that ends on its axis: the interval at that end is a pole, laid out as a circle in a square.
        auto onAxis = [&](double s) { if (!F.rev) return false; const V3 w = F.at(E.pt(s), 0) - F.A; return len3(w - F.U * dot3(w, F.U)) < tol * 10; };
        const bool poleA = !E.circle && nc >= 2 && onAxis(ps.front()), poleB = !E.circle && nc >= 2 && onAxis(ps.back());
        if ((poleA || poleB) && !F.closed) { fail("a pole on a partial revolve: not yet"); return; }
        if (poleA) { poleCap(I, F, E, ps[0], ps[1]); if (failed) return; }
        if (poleB) { poleCap(I, F, E, ps[nc - 1], ps[nc - 2]); if (failed) return; }
        // One cell: 0 done (or skipped), -1 failed.
        auto cell = [&](double s0, double s1, double h0, double h1) -> int {
            // A ring block: its cells give way to the ring, laid out by the block's corner cell.
            for (size_t rb = 0; rb < ringblocks.size(); ++rb) {
                const RingBlock& B = ringblocks[rb];
                if (B.host != I.feat || B.hostEnt != E.id) continue;
                const double ms = E.circle ? wrapPi((s0 + s1) / 2 - (B.s0 + B.bs / 2)) : (s0 + s1) / 2 - (B.s0 + B.bs / 2);
                const double mh = F.closed ? wrapPi((h0 + h1) / 2 - (B.h0 + B.bh / 2)) : (h0 + h1) / 2 - (B.h0 + B.bh / 2);
                if (std::abs(ms) >= B.bs / 2 || std::abs(mh) >= B.bh / 2) continue;
                const double ds = E.circle ? wrapPi(s0 - B.s0) : s0 - B.s0, dh = F.closed ? wrapPi(h0 - B.h0) : h0 - B.h0;
                if (std::abs(ds) < 1e-7 && std::abs(dh) < 1e-6) { ringPatches(I, rb, map); if (failed) return -1; }
                return 0;
            }
            // A block another feature took: its cells give way to a ring from its outline to the meeting curve.
            for (const WallBlock& B : wblocks) {
                if (B.host != I.feat || B.hostEnt != E.id) continue;
                const double ms = E.circle ? std::fmod((s0 + s1) / 2 - B.sc + 4 * kPi, 2 * kPi) : (s0 + s1) / 2 - B.sc, mh = (h0 + h1) / 2 - B.hc;
                if (ms <= 0 || ms >= B.bs || mh <= 0 || mh >= B.bh) continue;
                const double ds = E.circle ? wrapPi(s0 - B.sc) : s0 - B.sc;
                if (std::abs(ds) < 1e-7 && std::abs(h0 - B.hc) < tol * 10) hostRing(I, B, map, s0, h0);
                return 0;
            }
            if (!rblocks.empty()) { const V2 cc[4] = {{s0, h0}, {s1, h0}, {s1, h1}, {s0, h1}}; if (revRing(I, map, cc)) return failed ? -1 : 0; }
            if (const char* q = std::getenv("ANVIL_FACEDEBUG"); q && I.root.find(q) != std::string::npos && std::abs(h0) < 1e-9) {
                const V3 a = pt(s0, h0), c = pt(s1, h0), m = pt((s0 + s1) / 2, (h0 + h1) / 2);
                std::printf("      cell s %.4f..%.4f h %.1f: (%.2f %.2f %.2f) - (%.2f %.2f %.2f), middle on %d\n", s0, s1, h0 * 180 / kPi, a.x * 1e3, a.y * 1e3, a.z * 1e3, c.x * 1e3, c.y * 1e3, c.z * 1e3, (int)on(m));
            }
            if (!on(pt((s0 + s1) / 2, (h0 + h1) / 2))) return 0;
            {
                const V2 cc[4] = {{s0, h0}, {s1, h0}, {s1, h1}, {s0, h1}};
                bool onc[4]; int nOn = 0;
                for (int k = 0; k < 4; ++k) { onc[k] = on(pt(cc[k].x, cc[k].y)); nOn += onc[k]; }
                if (nOn < 4) {
                    if (nOn == 3 && roundedCell(I, map, cc, onc, E.curved(), F.sides)) return 0;
                    if (clippedCell(I, map, cc, onc, E.curved(), F.sides)) return 0;
                    if (std::getenv("ANVIL_CELLDEBUG")) std::printf("      failing cell %s: s %.4f..%.4f h %.4f..%.4f, corners on %d%d%d%d\n", I.root.c_str(), s0, s1, h0, h1, onc[0], onc[1], onc[2], onc[3]);
                    fail("a wall cell cut by another feature (not yet)"); return -1;
                }
            }
            Patch P;
            P.map = map;
            P.c[0] = {s0, h0}; P.c[1] = {s1, h0}; P.c[2] = {s1, h1}; P.c[3] = {s0, h1};
            for (int k = 0; k < 4; ++k) { P.s[k].a = P.c[k]; P.s[k].b = P.c[(k + 1) % 4]; }
            // Sides along the curve are arcs of the profile circle: their count follows its sides.
            if (E.curved()) for (int k : {0, 2}) { P.s[k].arc = true; P.s[k].circleSides = F.sides; P.s[k].r = -1; }
            if (E.poly) for (int k : {0, 2}) P.s[k].perUnit = E.turn * F.sides / (2 * kPi);
            if (F.rev) for (int k : {1, 3}) P.s[k].target = std::max(1.0, (h1 - h0) * F.sides / (2 * kPi)); // round the axis
            setNormal(P, I);
            patches.push_back(P);
            return 0;
        };
        // Lines that live on a cap only (F.ext) aren't columns of the wall: the cell at their end vertex takes it as a
        // crossing of its outline.
        std::vector<double> cps;
        for (double v : ps) if (E.circle || hs.empty() || F.spans(E.id, v, hs.front(), hs.back())) cps.push_back(v);
        const int ncc = (int)cps.size();
        const int cols = E.circle ? ncc : ncc - 1;
        for (int i = 0; i < cols; ++i) {
            if ((poleA && i == 0) || (poleB && i == cols - 1)) continue;
            double s0 = cps[i], s1 = E.circle ? cps[(i + 1) % ncc] : cps[i + 1];
            if (E.circle && s1 <= s0) s1 += 2 * kPi;
            for (auto [h0, h1] : rowsH) if (cell(s0, s1, h0, h1) < 0) return;
        }
    }
    // The host's block: a ring of 4k patches, each from one cell side of the block's outline to the guest's matching
    // interval of the meeting curve.
    void hostRing(const FaceInfo& I, const WallBlock& B, std::function<V3(V2)> map, double s0, double h0) {
        const Feat& F = feats[B.host]; const Feat& G = feats[B.guest];
        const int k = B.k, n = 4 * k;
        const double s1 = s0 + B.bs, h1 = h0 + B.bh, around = (s0 + s1) / 2;
        std::vector<V2> O, N;
        for (int j = 0; j < k; ++j) O.push_back({s0 + B.bs * j / k, h0});
        for (int j = 0; j < k; ++j) O.push_back({s1, h0 + B.bh * j / k});
        for (int j = 0; j < k; ++j) O.push_back({s1 - B.bs * j / k, h1});
        for (int j = 0; j < k; ++j) O.push_back({s0, h1 - B.bh * j / k});
        for (double a : B.gang) N.push_back(hostDomain(B, guestPt(B, a, hitH(B, a)), around));
        // With support loops: a thin ring next to the curve, 0.8 of the way from the outline.
        const double f = 0.8;
        for (int i = 0; i < n; ++i) {
            const int i1 = (i + 1) % n;
            const double a0 = B.gang[i1], a1 = a0 + wrapPi(B.gang[i] - a0);
            std::function<V2(double)> curve = [this, &B, a0, a1, around](double t) { const double th = a0 + (a1 - a0) * t; return hostDomain(B, guestPt(B, th, hitH(B, th)), around); };
            const double target = std::abs(a1 - a0) * G.sides / (2 * kPi);
            const V2 oa = O[i1], ob = O[i];
            std::function<V2(double)> mid = [curve, oa, ob, f](double t) { return (oa + (ob - oa) * t) * (1 - f) + curve(t) * f; };
            const V2 Mi = O[i] * (1 - f) + N[i] * f, Mi1 = O[i1] * (1 - f) + N[i1] * f;
            Patch P; P.map = map;
            P.c[0] = O[i]; P.c[1] = O[i1]; P.c[2] = support ? Mi1 : N[i1]; P.c[3] = support ? Mi : N[i];
            for (int q = 0; q < 4; ++q) { P.s[q].a = P.c[q]; P.s[q].b = P.c[(q + 1) % 4]; }
            if (F.ent(B.hostEnt)->circle && std::abs(O[i].y - O[i1].y) < tol) { P.s[0].arc = true; P.s[0].r = -1; P.s[0].circleSides = F.sides; } // along the wall's curve
            P.s[2].fn = support ? mid : curve; P.s[2].target = target;
            setNormal(P, I);
            patches.push_back(P);
            if (!support) continue;
            Patch Q; Q.map = map;
            Q.c[0] = Mi; Q.c[1] = Mi1; Q.c[2] = N[i1]; Q.c[3] = N[i];
            for (int q = 0; q < 4; ++q) { Q.s[q].a = Q.c[q]; Q.s[q].b = Q.c[(q + 1) % 4]; }
            Q.s[0].fn = [mid](double t) { return mid(1 - t); }; Q.s[0].target = target;
            Q.s[2].fn = curve; Q.s[2].target = target;
            setNormal(Q, I);
            patches.push_back(Q);
        }
    }
    // The guest's wall: its columns (the block's corners) from the meeting curve to its first height beyond it.
    void guestWall(const FaceInfo& I, const WallBlock& B, std::function<V3(V2)> map) {
        Feat& G = feats[B.guest];
        const Ent& E = *G.ent(B.guestEnt);
        const std::vector<double> ps = G.pos[E.id];
        std::vector<double> hs;
        for (double h : G.heights) if (B.guestAbove ? h > B.gh1 + tol * 10 : h < B.gh0 - tol * 10) hs.push_back(h);
        if (hs.empty()) { fail("a wall meeting another with no height beyond the meeting"); return; }
        std::sort(hs.begin(), hs.end());
        if (!B.guestAbove) std::reverse(hs.begin(), hs.end()); // from the curve outward
        const int nc = (int)ps.size();
        for (int i = 0; i < nc; ++i) {
            double t0 = ps[i], t1 = ps[(i + 1) % nc];
            if (t1 <= t0) t1 += 2 * kPi;
            // From the curve to hs[0]: rows that blend from the curve to the straight height (with support loops, two
            // thin ones next to each end).
            const WallBlock* Bp = &B;
            const double H0 = hs[0], target = (t1 - t0) * G.sides / (2 * kPi);
            auto row = [this, Bp, H0](double lam, double a, double b) { return [this, Bp, H0, lam, a, b](double t) { const double th = a + (b - a) * t, g = hitH(*Bp, th); return V2{th, g + (H0 - g) * lam}; }; };
            const std::vector<double> lams = support ? std::vector<double>{0, 0.15, 0.85, 1} : std::vector<double>{0, 1};
            for (size_t r = 0; r + 1 < lams.size(); ++r) {
                const double la = lams[r], lb = lams[r + 1];
                Patch P; P.map = map;
                P.c[0] = row(la, t0, t1)(0); P.c[1] = row(la, t0, t1)(1); P.c[2] = row(lb, t1, t0)(0); P.c[3] = row(lb, t1, t0)(1);
                for (int q = 0; q < 4; ++q) { P.s[q].a = P.c[q]; P.s[q].b = P.c[(q + 1) % 4]; }
                P.s[0].fn = row(la, t0, t1); P.s[0].target = target;
                if (lb < 1) { P.s[2].fn = row(lb, t1, t0); P.s[2].target = target; }
                else { P.s[2].arc = true; P.s[2].r = -1; P.s[2].circleSides = G.sides; }
                if (!on(map(coonsMid(P)))) { fail("a wall's first cell beyond a meeting curve isn't on the part"); return; }
                setNormal(P, I);
                patches.push_back(P);
            }
            for (size_t j = 0; j + 1 < hs.size(); ++j) {
                const double ha = std::min(hs[j], hs[j + 1]), hb = std::max(hs[j], hs[j + 1]);
                if (!on(map({(t0 + t1) / 2, (ha + hb) / 2}))) continue;
                Patch P; P.map = map;
                P.c[0] = {t0, ha}; P.c[1] = {t1, ha}; P.c[2] = {t1, hb}; P.c[3] = {t0, hb};
                for (int q = 0; q < 4; ++q) { P.s[q].a = P.c[q]; P.s[q].b = P.c[(q + 1) % 4]; }
                for (int q : {0, 2}) { P.s[q].arc = true; P.s[q].r = -1; P.s[q].circleSides = G.sides; }
                setNormal(P, I);
                patches.push_back(P);
            }
        }
    }
    // The guest's wall between two meeting curves (a hole through a tube's two walls): rows blended from one to the other.
    void guestWallBetween(const FaceInfo& I, const WallBlock& A0, const WallBlock& B0, std::function<V3(V2)> map) {
        const WallBlock* A = &A0; const WallBlock* B = &B0;
        if (A->ghMid > B->ghMid) std::swap(A, B);
        Feat& G = feats[A->guest];
        const std::vector<double> ps = G.pos[A->guestEnt];
        const int nc = (int)ps.size();
        const std::vector<double> lams = support ? std::vector<double>{0, 0.15, 0.85, 1} : std::vector<double>{0, 1};
        auto row = [this, A, B](double lam, double a, double b) { return [this, A, B, lam, a, b](double t) { const double th = a + (b - a) * t, ga = hitH(*A, th), gb = hitH(*B, th); return V2{th, ga + (gb - ga) * lam}; }; };
        for (int i = 0; i < nc; ++i) {
            double t0 = ps[i], t1 = ps[(i + 1) % nc];
            if (t1 <= t0) t1 += 2 * kPi;
            const double target = (t1 - t0) * G.sides / (2 * kPi);
            for (size_t r = 0; r + 1 < lams.size(); ++r) {
                Patch P; P.map = map;
                P.c[0] = row(lams[r], t0, t1)(0); P.c[1] = row(lams[r], t0, t1)(1); P.c[2] = row(lams[r + 1], t1, t0)(0); P.c[3] = row(lams[r + 1], t1, t0)(1);
                for (int q = 0; q < 4; ++q) { P.s[q].a = P.c[q]; P.s[q].b = P.c[(q + 1) % 4]; }
                P.s[0].fn = row(lams[r], t0, t1); P.s[0].target = target;
                P.s[2].fn = row(lams[r + 1], t1, t0); P.s[2].target = target;
                if (!on(map(coonsMid(P)))) { fail("a wall between two meeting curves isn't on the part"); return; }
                setNormal(P, I);
                patches.push_back(P);
            }
        }
    }
    // --- blends ---
    static TopoDS_Edge sharedEdge(const TopoDS_Face& f1, const TopoDS_Face& f2) {
        for (TopExp_Explorer a(f1, TopAbs_EDGE); a.More(); a.Next())
            for (TopExp_Explorer b(f2, TopAbs_EDGE); b.More(); b.Next())
                if (a.Current().IsSame(b.Current())) return TopoDS::Edge(a.Current());
        return TopoDS_Edge();
    }
    // A strip's rail on a wall, whole: their shared edges end to end, each with the point it starts from. It runs on where
    // the wall's own seam cuts it (a ball's, at a ring): the strip has no corner there, only one more vertex.
    static std::vector<std::pair<TopoDS_Edge, V3>> railEdges(const TopoDS_Face& strip, const TopoDS_Face& wall) {
        std::vector<std::pair<TopoDS_Edge, V3>> run;
        const TopoDS_Edge first = sharedEdge(strip, wall);
        if (first.IsNull()) return run;
        TopoDS_Vertex end[2]; TopExp::Vertices(first, end[0], end[1]);
        if (end[0].IsNull() || end[1].IsNull()) return run;
        run.push_back({first, v3(BRep_Tool::Pnt(end[0]))});
        auto onSeam = [&](const TopoDS_Vertex& v) {
            for (TopExp_Explorer ex(wall, TopAbs_EDGE); ex.More(); ex.Next()) {
                const TopoDS_Edge e = TopoDS::Edge(ex.Current());
                if (BRep_Tool::Degenerated(e) || !BRep_Tool::IsClosed(e, wall)) continue;
                TopoDS_Vertex a, b; TopExp::Vertices(e, a, b); if (a.IsSame(v) || b.IsSame(v)) return true;
            }
            return false;
        };
        for (bool grew = true; grew && !end[0].IsSame(end[1]);) {
            grew = false;
            for (TopExp_Explorer ex(strip, TopAbs_EDGE); ex.More() && !grew; ex.Next()) {
                const TopoDS_Edge e = TopoDS::Edge(ex.Current());
                bool in = !shares(wall, e); for (const auto& r : run) in = in || r.first.IsSame(e);
                if (in) continue;
                TopoDS_Vertex a, b; TopExp::Vertices(e, a, b);
                for (int k = 0; k < 2 && !grew; ++k) {
                    if ((!a.IsSame(end[k]) && !b.IsSame(end[k])) || !onSeam(end[k])) continue;
                    const V3 at = v3(BRep_Tool::Pnt(end[k]));
                    end[k] = a.IsSame(end[k]) ? b : a; grew = true;
                    if (k) run.push_back({e, at}); else run.insert(run.begin(), {e, v3(BRep_Tool::Pnt(end[0]))});
                }
            }
        }
        return run;
    }
    // A face's circular edge round centre c3 (a blend may have moved it off the profile circle): its radius, else r0.
    double rimRadius(const TopoDS_Face& face, V3 c3, double r0) const {
        double best = r0, bd = 1e300;
        for (TopExp_Explorer ex(face, TopAbs_EDGE); ex.More(); ex.Next()) {
            BRepAdaptor_Curve c(TopoDS::Edge(ex.Current()));
            if (c.GetType() != GeomAbs_Circle) continue;
            const gp_Circ ci = c.Circle();
            if (len3(v3(ci.Location()) - c3) > tol * 100) continue;
            if (std::abs(ci.Radius() - r0) < bd) { bd = std::abs(ci.Radius() - r0); best = ci.Radius(); }
        }
        return best;
    }
    // The point of a surface nearest p. Setting a surface up for this is most of the cost, and the same points are asked
    // for on every pass, so both are kept for the layout under way (clearSurfaces).
    struct SurfPoint { bool ok = false; V3 p; double u = 0, v = 0; };
    struct SurfCache { Handle(Geom_Surface) s; GeomAPI_ProjectPointOnSurf pr; std::map<std::array<long long, 3>, SurfPoint> known; };
    static std::map<const void*, std::unique_ptr<SurfCache>>& surfaces() { thread_local std::map<const void*, std::unique_ptr<SurfCache>> m; return m; }
    static void clearSurfaces() { surfaces().clear(); }
    static SurfPoint onSurface(const Handle(Geom_Surface)& S, V3 p) {
        std::unique_ptr<SurfCache>& c = surfaces()[S.get()];
        if (!c) {
            c = std::make_unique<SurfCache>();
            c->s = S;
            double u0, u1, v0, v1; S->Bounds(u0, u1, v0, v1);
            c->pr.Init(S, u0, u1, v0, v1);
        }
        const std::array<long long, 3> k{std::llround(p.x * 1e11), std::llround(p.y * 1e11), std::llround(p.z * 1e11)};
        if (auto it = c->known.find(k); it != c->known.end()) return it->second;
        SurfPoint r;
        c->pr.Perform(gp_Pnt(p.x, p.y, p.z));
        if (c->pr.NbPoints()) { r.ok = true; r.p = v3(c->pr.NearestPoint()); c->pr.LowerDistanceParameters(r.u, r.v); }
        return c->known[k] = r;
    }
    // A face's surface: the nearest point on it, and its outward normal there.
    static std::function<V3(V3)> faceProj(const TopoDS_Face& f) {
        Handle(Geom_Surface) S = BRep_Tool::Surface(f);
        return [S](V3 p) { const SurfPoint q = onSurface(S, p); return q.ok ? q.p : p; };
    }
    // A face's surface: from p to q (both on it) at fraction t, evenly in the surface's own parameters (on a fillet, by
    // angle, as its kernel edges are), the short way round on a periodic surface.
    static std::function<V3(V3, V3, double)> faceLerp(const TopoDS_Face& f) {
        Handle(Geom_Surface) S = BRep_Tool::Surface(f);
        return [S](V3 p, V3 q, double t) {
            const SurfPoint a = onSurface(S, p), b = onSurface(S, q);
            if (!a.ok || !b.ok) { const V3 l = p + (q - p) * t; const SurfPoint m = onSurface(S, l); return m.ok ? m.p : l; }
            double u0 = a.u, v0 = a.v, u1 = b.u, v1 = b.v;
            if (S->IsUPeriodic()) { const double P = S->UPeriod(); while (u1 - u0 > P / 2) u1 -= P; while (u0 - u1 > P / 2) u1 += P; }
            if (S->IsVPeriodic()) { const double P = S->VPeriod(); while (v1 - v0 > P / 2) v1 -= P; while (v0 - v1 > P / 2) v1 += P; }
            return v3(S->Value(u0 + (u1 - u0) * t, v0 + (v1 - v0) * t));
        };
    }
    static std::function<V3(V3)> faceNormal(const TopoDS_Face& f) {
        Handle(Geom_Surface) S = BRep_Tool::Surface(f);
        const bool rev = f.Orientation() == TopAbs_REVERSED;
        return [S, rev](V3 p) {
            const SurfPoint q = onSurface(S, p);
            if (!q.ok) return V3{0, 0, 1};
            GeomLProp_SLProps pp(S, q.u, q.v, 1, 1e-9);
            if (!pp.IsNormalDefined()) return V3{0, 0, 1};
            const V3 n = v3(pp.Normal().XYZ());
            return rev ? n * -1 : n;
        };
    }
    // A kernel edge as a curve from its end nearest `from`, by its own parameter: every patch using it gets the same points.
    static std::function<V3(double)> edgeFn(const TopoDS_Edge& e, V3 from) {
        auto c = std::make_shared<BRepAdaptor_Curve>(e);
        const double f = c->FirstParameter(), l = c->LastParameter();
        const bool fwd = len3(v3(c->Value(f)) - from) <= len3(v3(c->Value(l)) - from);
        return [c, f, l, fwd](double t) { return v3(c->Value(fwd ? f + (l - f) * t : l + (f - l) * t)); };
    }
    V3 coonsMid3(const Patch& P) const {
        V3 s{}; for (int k = 0; k < 4; ++k) s = s + P.s3[k](0.5) * 0.5;
        V3 c{}; for (int k = 0; k < 4; ++k) c = c + P.s3[k](0) * 0.25;
        return P.proj(s - c);
    }
    bool push3(Patch& P, const FaceInfo& I) {
        P.in3d = true; P.proj = faceProj(I.face); P.normal3 = faceNormal(I.face);
        if (!on(coonsMid3(P))) return false;
        patches.push_back(P);
        return true;
    }
    // A kernel edge of face f between points p and q (either way round).
    TopoDS_Edge edgeBetween(const TopoDS_Face& f, V3 p, V3 q) const {
        for (TopExp_Explorer ex(f, TopAbs_EDGE); ex.More(); ex.Next()) {
            const TopoDS_Edge e = TopoDS::Edge(ex.Current());
            TopoDS_Vertex a, b; TopExp::Vertices(e, a, b);
            if (a.IsNull() || b.IsNull()) continue;
            const V3 pa = v3(BRep_Tool::Pnt(a)), pb = v3(BRep_Tool::Pnt(b));
            if ((len3(pa - p) < tol * 100 && len3(pb - q) < tol * 100) || (len3(pa - q) < tol * 100 && len3(pb - p) < tol * 100)) return e;
        }
        return TopoDS_Edge();
    }
    // A wall cell with one corner cut off by a blend's end (a rounded corner): a quad whose corner is the cut's middle,
    // its two sides there the halves of the cut, as the blend strip's end is split.
    bool roundedCell(const FaceInfo& I, std::function<V3(V2)> map, const V2 c[4], const bool onc[4], bool curvedS, int sides) {
        int off = -1, n = 0; for (int k = 0; k < 4; ++k) if (!onc[k]) { off = k; ++n; }
        if (n != 1) return false;
        const V2 a = c[(off + 3) % 4], b = c[(off + 1) % 4], o = c[(off + 2) % 4];
        const TopoDS_Edge e = edgeBetween(I.face, map(a), map(b));
        if (e.IsNull()) return false;
        needSplit(e);
        const auto cut = edgeFn(e, map(a));
        Patch P;
        auto dom = [map](V2 p, V2 q) { return std::function<V3(double)>([map, p, q](double t) { return map(p + (q - p) * t); }); };
        P.s3[0] = dom(o, a);
        P.s3[1] = [cut](double t) { return cut(0.5 * t); };
        P.s3[2] = [cut](double t) { return cut(0.5 + 0.5 * t); };
        P.s3[3] = dom(b, o);
        auto tgt = [&](V2 p, V2 q) { return curvedS && std::abs(p.y - q.y) < 1e-12 ? std::max(1.0, std::abs(q.x - p.x) * sides / (2 * kPi)) : 1.0; };
        P.s[0].target = tgt(o, a); P.s[3].target = tgt(b, o); P.s[1].target = P.s[2].target = 1;
        return push3(P, I);
    }
    // A crossing found by bisection, moved onto the kernel's own point: a vertex of the face when one is that close (so
    // the faces beyond, which use the vertex, get the same point), else the nearest point of its nearest edge.
    // near: a crossing this close to a kernel vertex is that vertex (no sliver beside it), shared by both cells.
    V2 snapToBoundary(const FaceInfo& I, V2 d, std::function<V3(V2)> map, double near = 0) const {
        if (I.blend || I.feat < 0) return d;
        const Feat& F = feats[I.feat];
        auto inv = [&](V3 p) -> V2 { if (I.wall) return {param(*F.ent(I.ent), F.uv(p)), F.h(p)}; return F.uv(p); };
        const V3 p = map(d);
        { // the nearest vertex in reach
            double bv = std::max(size * 1e-4, near); V3 v0{}; bool hit = false;
            for (TopExp_Explorer ex(I.face, TopAbs_VERTEX); ex.More(); ex.Next()) {
                const V3 v = v3(BRep_Tool::Pnt(TopoDS::Vertex(ex.Current())));
                if (len3(v - p) < bv) { bv = len3(v - p); v0 = v; hit = true; }
            }
            if (hit) return inv(v0);
        }
        double best = 1e300; V3 bp = p;
        for (TopExp_Explorer ex(I.face, TopAbs_EDGE); ex.More(); ex.Next()) {
            double f, l; Handle(Geom_Curve) gc = BRep_Tool::Curve(TopoDS::Edge(ex.Current()), f, l);
            if (gc.IsNull()) continue;
            GeomAPI_ProjectPointOnCurve pr(gp_Pnt(p.x, p.y, p.z), gc, f, l);
            if (pr.NbPoints() && pr.LowerDistance() < best) { best = pr.LowerDistance(); bp = v3(pr.NearestPoint()); }
        }
        return best < size * 1e-4 ? inv(bp) : d;
    }
    // A cell the face's boundary crosses once (enters through one side, leaves through another), in any face's grid: the
    // part on the face, when it has four corners, is one quad. Its boundary side is the kernel edge between the two
    // crossings, sampled by the edge's own parameter; the face beyond has lines at those crossings (they were carried),
    // so it meets the same points.
    bool clippedCell(const FaceInfo& I, std::function<V3(V2)> map, const V2 c[4], const bool onc[4], bool curvedS, int sides) {
        struct Ev { V2 d; bool corner; bool on; };
        std::vector<Ev> loop;
        for (int k = 0; k < 4; ++k) {
            const V2 a = c[k], b = c[(k + 1) % 4];
            loop.push_back({a, true, onc[k]});
            const int n = 24;
            bool prev = onc[k];
            double tp = 0;
            for (int i = 1; i <= n; ++i) {
                const double t = (double)i / n;
                const bool cur = i == n ? onc[(k + 1) % 4] : on(map(a + (b - a) * t));
                if (cur != prev) {
                    double lo = tp, hi = t; // prev at lo, cur at hi
                    for (int it = 0; it < 50; ++it) { const double m = (lo + hi) / 2; if (on(map(a + (b - a) * m)) == prev) lo = m; else hi = m; }
                    const double tc = prev ? lo : hi; // the crossing, kept on the face side
                    loop.push_back({snapToBoundary(I, a + (b - a) * tc, map, 0.05 * len3(map(b) - map(a))), false, true});
                }
                prev = cur; tp = t;
            }
        }
        // A crossing at a cell corner (the boundary turns exactly there): one point, the crossing, at the corner.
        for (int i = 0; i < (int)loop.size(); ++i) {
            if (loop[i].corner) continue;
            for (int j : {(i + (int)loop.size() - 1) % (int)loop.size(), (i + 1) % (int)loop.size()})
                if (loop[j].corner && loop[j].on && len3(map(loop[j].d) - map(loop[i].d)) < size * 5e-4) { loop[i].d = loop[j].d; loop[j].on = false; } // the boundary is often tangent there: bisection lands near, not on
        }
        // The region: on-corners and crossings, in order. Exactly two crossings (one way through), else not this case.
        std::vector<int> idx; int crossings = 0;
        for (int i = 0; i < (int)loop.size(); ++i) if (!loop[i].corner || loop[i].on) { idx.push_back(i); if (!loop[i].corner) ++crossings; }
        if (std::getenv("ANVIL_CELLDEBUG")) { std::printf("      cell %s: corners on %d%d%d%d, %d crossings, %zu region corners\n", I.root.c_str(), onc[0], onc[1], onc[2], onc[3], crossings, idx.size()); }
        const int nq = (int)idx.size();
        if (crossings != 2 || nq < 3 || nq > 5) return false;
        // Rotate so the two crossings are consecutive with the boundary between them as the last side.
        int x0 = -1; for (int i = 0; i < nq; ++i) if (!loop[idx[i]].corner && !loop[idx[(i + 1) % nq]].corner) x0 = i;
        if (x0 < 0) return false;
        // Corners q[0..nq-1], the boundary from q[nq-1] (first crossing) to q[0] (second crossing).
        V2 q[5];
        for (int i = 0; i < nq; ++i) q[i] = loop[idx[(x0 + 1 + i) % nq]].d;
        const V3 p3 = map(q[nq - 1]), p0 = map(q[0]);
        TopoDS_Edge pieceEdge;
        // The kernel edge holding both crossings.
        std::function<V3(double)> piece;
        for (TopExp_Explorer ex(I.face, TopAbs_EDGE); ex.More() && !piece; ex.Next()) {
            const TopoDS_Edge e = TopoDS::Edge(ex.Current());
            double f, l; Handle(Geom_Curve) gc = BRep_Tool::Curve(e, f, l);
            if (gc.IsNull()) continue;
            GeomAPI_ProjectPointOnCurve a(gp_Pnt(p3.x, p3.y, p3.z), gc, f, l), b(gp_Pnt(p0.x, p0.y, p0.z), gc, f, l);
            if (!a.NbPoints() || !b.NbPoints() || a.LowerDistance() > size * 1e-4 || b.LowerDistance() > size * 1e-4) continue;
            double ua = a.LowerDistanceParameter(), ub = b.LowerDistanceParameter();
            if (gc->IsPeriodic()) { const double per = gc->Period(); if (ub - ua > per / 2) ua += per; else if (ua - ub > per / 2) ub += per; } // the short way
            else if (len3(v3(gc->Value(f)) - v3(gc->Value(l))) < tol * 100 && std::abs(ub - ua) > (l - f) / 2) {
                // A closed edge that isn't periodic (a fillet's rail as a spline): the short way crosses its seam.
                const double span = l - f, f0 = f;
                if (ub > ua) ub -= span; else ub += span;
                piece = [gc, ua, ub, span, f0](double t) { double u = ua + (ub - ua) * t; if (u < f0) u += span; else if (u > f0 + span) u -= span; return v3(gc->Value(u)); };
            }
            if (!piece) piece = [gc, ua, ub](double t) { return v3(gc->Value(ua + (ub - ua) * t)); };
            pieceEdge = e;
            // When the crossings are the edge's ends, sample it as the neighbours do (by its own parameter, from p3).
            TopoDS_Vertex va, vb; TopExp::Vertices(e, va, vb);
            if (!va.IsNull() && !vb.IsNull()) {
                const V3 pa = v3(BRep_Tool::Pnt(va)), pb = v3(BRep_Tool::Pnt(vb));
                if ((len3(pa - p3) < tol * 100 && len3(pb - p0) < tol * 100) || (len3(pb - p3) < tol * 100 && len3(pa - p0) < tol * 100)) piece = edgeFn(e, p3);
            }
        }
        if (!piece) {
            if (std::getenv("ANVIL_CELLDEBUG")) {
                std::printf("        no single edge holds both crossings (%.2f %.2f %.2f) (%.2f %.2f %.2f) mm; cell %.4f..%.4f x %.2f..%.2f\n", p3.x * 1e3, p3.y * 1e3, p3.z * 1e3, p0.x * 1e3, p0.y * 1e3, p0.z * 1e3, c[0].x, c[1].x, c[0].y * 1e3, c[2].y * 1e3);
                for (TopExp_Explorer ex(I.face, TopAbs_EDGE); ex.More(); ex.Next()) {
                    const TopoDS_Edge e = TopoDS::Edge(ex.Current());
                    TopoDS_Vertex va, vb; TopExp::Vertices(e, va, vb);
                    if (va.IsNull() || vb.IsNull()) continue;
                    const V3 a = v3(BRep_Tool::Pnt(va)), b = v3(BRep_Tool::Pnt(vb));
                    std::printf("          edge (%.2f %.2f %.2f)-(%.2f %.2f %.2f) h %.2f..%.2f\n", a.x * 1e3, a.y * 1e3, a.z * 1e3, b.x * 1e3, b.y * 1e3, b.z * 1e3, feats[I.feat].h(a) * 1e3, feats[I.feat].h(b) * 1e3);
                }
            }
            return false;
        }
        Patch P;
        auto dom = [map](V2 p, V2 r) { return std::function<V3(double)>([map, p, r](double t) { return map(p + (r - p) * t); }); };
        auto tgt = [&](V2 a, V2 b) { return curvedS && std::abs(a.y - b.y) < 1e-12 ? std::max(1.0, std::abs(b.x - a.x) * sides / (2 * kPi)) : 1.0; };
        addRailPt(pieceEdge, p3); addRailPt(pieceEdge, p0);
        if (nq == 5) {
            // A corner cut off (five sides): the cut split at its middle M, two quads meeting at the opposite corner q2
            // (a 5-pole there); whatever lies beyond the cut takes M as a node.
            const auto pc = piece;
            const V3 M = pc(0.5);
            addRailPt(pieceEdge, M);
            const auto proj = faceProj(I.face);
            const V3 c2 = map(q[2]);
            auto toM = [proj, c2, M](double t) { return t <= 0 ? c2 : t >= 1 ? M : proj(c2 + (M - c2) * t); };
            Patch A, B;
            A.s3[0] = dom(q[0], q[1]); A.s3[1] = dom(q[1], q[2]); A.s3[2] = toM; A.s3[3] = [pc](double t) { return pc(0.5 + 0.5 * t); };
            B.s3[0] = dom(q[2], q[3]); B.s3[1] = dom(q[3], q[4]); B.s3[2] = [pc](double t) { return pc(0.5 * t); }; B.s3[3] = [toM](double t) { return toM(1 - t); };
            A.s[0].target = tgt(q[0], q[1]); A.s[1].target = tgt(q[1], q[2]); A.s[2].target = A.s[3].target = 1;
            B.s[0].target = tgt(q[2], q[3]); B.s[1].target = tgt(q[3], q[4]); B.s[2].target = B.s[3].target = 1;
            const bool ok = push3(A, I) && push3(B, I);
            if (!ok && std::getenv("ANVIL_CELLDEBUG")) std::printf("        a five-sided piece isn't on the face\n");
            return ok;
        }
        if (nq == 3) addRailPt(pieceEdge, piece(0.5));
        if (nq == 3 || isSplit(pieceEdge)) {
            // Three corners (a corner of the face rounded: a quarter disc), or a boundary others split: the boundary
            // in two halves, its middle a corner.
            if (nq == 4) return false; // five sides: not this case
            needSplit(pieceEdge);
            const auto pc = piece;
            P.s3[0] = dom(q[0], q[1]); P.s3[1] = dom(q[1], q[2]);
            P.s3[2] = [pc](double t) { return pc(0.5 * t); }; P.s3[3] = [pc](double t) { return pc(0.5 + 0.5 * t); };
            P.s[0].target = tgt(q[0], q[1]); P.s[1].target = tgt(q[1], q[2]); P.s[2].target = P.s[3].target = 1;
        } else {
            for (int k = 0; k < 3; ++k) P.s3[k] = dom(q[k], q[k + 1]);
            P.s3[3] = piece; // from q[3] to q[0]
            for (int k = 0; k < 3; ++k) P.s[k].target = tgt(q[k], q[k + 1]);
            P.s[3].target = 1;
        }
        const bool ok = push3(P, I);
        if (!ok && std::getenv("ANVIL_CELLDEBUG")) {
            std::printf("        its middle isn't on the face; corners");
            for (int k = 0; k < nq; ++k) { const V3 p = map(q[k]); std::printf(" (%.2f %.2f %.2f)", p.x * 1e3, p.y * 1e3, p.z * 1e3); }
            const V3 pm = piece(0.5), cm = coonsMid3(P); std::printf("; piece middle (%.2f %.2f %.2f), coons middle (%.2f %.2f %.2f)\n", pm.x * 1e3, pm.y * 1e3, pm.z * 1e3, cm.x * 1e3, cm.y * 1e3, cm.z * 1e3);
        }
        return ok;
    }
    // A blend face named only "new" (the blend followed tangent edges): when it lies between exactly two faces that
    // aren't blends, it's a strip between them like any other.
    bool newAsStrip(const FaceInfo& I) {
        std::vector<const FaceInfo*> nb;
        for (const FaceInfo& J : faces) if (!J.blend && &J != &I && !sharedEdge(J.face, I.face).IsNull()) nb.push_back(&J);
        if (nb.size() != 2) return false;
        for (const FaceInfo* Wf : nb) {
            if (!Wf->wall) continue;
            std::string why;
            const size_t before = patches.size();
            if (blendStripOn(I, Wf, Wf == nb[0] ? nb[1] : nb[0], why)) return true;
            if (failed) return true;
            patches.resize(before);
        }
        return false;
    }
    // Where three blends meet (a rolling-ball corner): a Y, three quads round a 3-pole, each over two half sides.
    void cornerBlend(const FaceInfo& I) {
        std::vector<TopoDS_Edge> es;
        for (TopExp_Explorer ex(I.face, TopAbs_EDGE); ex.More(); ex.Next()) { const TopoDS_Edge e = TopoDS::Edge(ex.Current()); if (!BRep_Tool::Degenerated(e)) es.push_back(e); }
        if (es.size() == 4) { if (!fourSided(I)) fail("a four-sided blend piece off its face"); return; }
        if (es.size() != 3) { fail("a blend corner with " + std::to_string(es.size()) + " sides: not yet"); return; }
        // Chain them: v[k] -> v[k+1] along es[k].
        auto ends = [](const TopoDS_Edge& e) { TopoDS_Vertex a, b; TopExp::Vertices(e, a, b); return std::pair<V3, V3>{v3(BRep_Tool::Pnt(a)), v3(BRep_Tool::Pnt(b))}; };
        std::vector<V3> v; std::vector<std::function<V3(double)>> fn;
        V3 cur = ends(es[0]).first; std::vector<char> used(3, 0);
        for (int k = 0; k < 3; ++k) {
            int pick = -1; V3 nxt{};
            for (int j = 0; j < 3; ++j) if (!used[j]) {
                const auto [a, b] = ends(es[j]);
                if (len3(a - cur) < tol * 100) { pick = j; nxt = b; break; }
                if (len3(b - cur) < tol * 100) { pick = j; nxt = a; break; }
            }
            if (pick < 0) { fail("a blend corner whose sides don't chain"); return; }
            used[pick] = 1; v.push_back(cur); fn.push_back(edgeFn(es[pick], cur)); cur = nxt;
        }
        for (const TopoDS_Edge& e : es) needSplit(e); // a Y meets each side at its middle
        const auto proj = faceProj(I.face);
        V3 g{}; for (int k = 0; k < 3; ++k) g = g + (v[k] + fn[k](0.5)) * (1.0 / 6);
        const V3 c = proj(g);
        auto spoke = [proj, c](V3 m) { return std::function<V3(double)>([proj, c, m](double t) { return t <= 0 ? c : t >= 1 ? m : proj(c + (m - c) * t); }); };
        for (int k = 0; k < 3; ++k) {
            const int k1 = (k + 1) % 3;
            const V3 mk = fn[k](0.5), mk1 = fn[k1](0.5);
            Patch P;
            P.s3[0] = spoke(mk);
            const auto fk = fn[k], fk1 = fn[k1];
            P.s3[1] = [fk](double t) { return fk(0.5 + 0.5 * t); };
            P.s3[2] = [fk1](double t) { return fk1(0.5 * t); };
            const auto sp1 = spoke(mk1);
            P.s3[3] = [sp1](double t) { return sp1(1 - t); };
            for (int q = 0; q < 4; ++q) P.s[q].target = 1;
            if (!push3(P, I)) { fail("a blend corner quad off its face"); return; }
        }
    }
    // An edge blend between a wall (feature F, curve E) and another face: a strip along its rail on the wall (E at one
    // height, or one position along E's direction), to its rail on the other face (the nearest point). Columns are the
    // wall's own lines; a fillet's rows split in two halves so a corner (a Y) can meet its end. Sections at the strip's
    // ends are the kernel edges there, shared with whatever face is beyond.
    void blendStrip(const FaceInfo& I) {
        if (buriedFace(I)) return;
        const FaceInfo* A = faceByRootTouching(I.ra, I.face); const FaceInfo* B = faceByRootTouching(I.rb, I.face);
        if (!A || !B) { if (fourSided(I)) return; fail("a blend whose faces weren't found (" + I.root + ")"); return; }
        { // both rails carry their faces' nodes (ring blocks, cut cells): pair those
            auto carries = [&](const FaceInfo* F) { for (const auto& r : railEdges(I.face, F->face)) if (!railPtsOf(r.first).empty()) return true; return false; };
            if (carries(A) && carries(B)) { if (railStrip(I, A, B)) return; if (failed) return; }
        }
        // The rail runs along one of the walls' own lines: try each wall.
        for (const FaceInfo* Wf : {A, B}) {
            if (!Wf->wall || Wf->blend) continue;
            const FaceInfo* Cf = Wf == A ? B : A;
            std::string why;
            if (blendStripOn(I, Wf, Cf, why)) return;
            if (failed) return;
        }
        if (ringStrip(I, A, B)) return;
        if (failed) return;
        if (fourSided(I)) return;
        if (railStrip(I, A, B)) return;
        if (failed) return;
        fail("a blend whose rails run along neither face's lines: not yet (" + I.root + ")");
    }
    // A blend strip whose rails follow neither face's lines (two features meeting along a free curve): each rail takes
    // the nodes its face put on it (the cut cells' crossings and middles), and the two rows (a fillet's halves) pair them;
    // where one rail has more, its row ends the extra lines with 3-to-1 transitions, never two side by side (so no node
    // takes two extra edges).
    using Fn = std::function<V3(double)>;
    bool railStrip(const FaceInfo& I, const FaceInfo* A, const FaceInfo* B) {
        mendAt.clear();
        const auto eA = railEdges(I.face, A->face), eB = railEdges(I.face, B->face);
        if (eA.empty() || eB.empty()) return false;
        struct RailEdge { Handle(Geom_Curve) gc; double f = 0, l = 0; std::vector<double> u; }; // one edge of a rail
        struct Rail { std::vector<RailEdge> e; V3 a, b; };
        auto piece = [&](const TopoDS_Edge& e, V3 from, RailEdge& R) {
            R.gc = BRep_Tool::Curve(e, R.f, R.l);
            if (R.gc.IsNull()) return false;
            if (len3(v3(R.gc->Value(R.f)) - from) > len3(v3(R.gc->Value(R.l)) - from)) std::swap(R.f, R.l); // f where it starts
            R.u = {R.f, R.l};
            for (V3 p : railPtsOf(e)) {
                GeomAPI_ProjectPointOnCurve pr(gp_Pnt(p.x, p.y, p.z), R.gc, std::min(R.f, R.l), std::max(R.f, R.l));
                if (!pr.NbPoints() || pr.LowerDistance() >= size * 1e-4) continue;
                // A periodic curve (a ring) can answer a turn away: bring it into the edge's range, and a node of the
                // next edge (still outside) stays off this rail, or two strips would both take the piece to it.
                double u = pr.LowerDistanceParameter();
                const double lo = std::min(R.f, R.l), hi = std::max(R.f, R.l), eps = (hi - lo) * 1e-9;
                if (R.gc->IsPeriodic()) { const double T = R.gc->Period(); while (u < lo - eps) u += T; while (u > hi + eps) u -= T; }
                if (u < lo - eps || u > hi + eps) continue;
                R.u.push_back(u);
            }
            std::sort(R.u.begin(), R.u.end());
            if (R.f > R.l) std::reverse(R.u.begin(), R.u.end());
            std::vector<double> uq; for (double x : R.u) if (uq.empty() || std::abs(x - uq.back()) > std::abs(R.l - R.f) * 1e-6) uq.push_back(x);
            R.u = uq;
            return R.u.size() >= 2;
        };
        auto rail = [&](const std::vector<std::pair<TopoDS_Edge, V3>>& run, Rail& R) {
            for (const auto& [e, from] : run) { R.e.emplace_back(); if (!piece(e, from, R.e.back())) return false; }
            TopoDS_Vertex va, vb; TopExp::Vertices(run.back().first, va, vb);
            R.a = run.front().second; R.b = v3(BRep_Tool::Pnt(va)); if (len3(R.b - run.back().second) < tol * 100) R.b = v3(BRep_Tool::Pnt(vb));
            return len3(R.a - R.b) >= tol * 100; // closed: not this case
        };
        Rail RA, RB;
        if (!rail(eA, RA) || !rail(eB, RB)) return false;
        // B runs the same way as A: its start joined to A's start by a strip edge (or simply nearest).
        const bool joined = !edgeBetween(I.face, RA.a, RB.a).IsNull(), crossJ = !edgeBetween(I.face, RA.a, RB.b).IsNull();
        if (crossJ || (!joined && len3(RA.a - RB.b) < len3(RA.a - RB.a))) { std::swap(RB.a, RB.b); std::reverse(RB.e.begin(), RB.e.end()); for (RailEdge& p : RB.e) std::reverse(p.u.begin(), p.u.end()); }
        // A rail as nodes and pieces, so a strip end can add pieces (a short kernel edge, a third of an end edge).
        struct Chain { std::vector<V3> p; std::vector<Fn> seg; };
        auto chain = [](const Rail& R) {
            Chain C;
            for (const RailEdge& e : R.e) {
                for (size_t i = C.p.empty() ? 0 : 1; i < e.u.size(); ++i) C.p.push_back(v3(e.gc->Value(e.u[i]))); // an edge starts where the last ended
                const Handle(Geom_Curve) g = e.gc;
                for (size_t i = 0; i + 1 < e.u.size(); ++i) { const double u0 = e.u[i], u1 = e.u[i + 1]; C.seg.push_back([g, u0, u1](double t) { return v3(g->Value(u0 + (u1 - u0) * t)); }); }
            }
            return C;
        };
        Chain CA = chain(RA), CB = chain(RB);
        // piece runs from the chain's end k outward.
        auto extend = [](Chain& C, int k, Fn piece) {
            if (k) { C.seg.push_back(piece); C.p.push_back(piece(1)); }
            else { C.seg.insert(C.seg.begin(), Fn([piece](double t) { return piece(1 - t); })); C.p.insert(C.p.begin(), piece(1)); }
        };
        auto endOf = [](const Chain& C, int k) { return k ? C.p.back() : C.p.front(); };
        // The strip's ends: chains of kernel edges from A's end to B's, the end edge itself (shared with the next strip)
        // and maybe a short edge at a rail's end (an unblended edge the blend ran into). endE: the end edge.
        TopoDS_Edge endE[2];
        std::vector<std::pair<TopoDS_Edge, V3>> shortAt[2][2]; // [end][0: at A's end, 1: at B's], with the end it leaves
        for (int k = 0; k < 2; ++k) {
            const V3 p = endOf(CA, k), q = endOf(CB, k);
            endE[k] = edgeBetween(I.face, p, q);
            if (!endE[k].IsNull()) continue;
            // Short edges leaving either rail end; the end edge joins what they reach (the shortest such chain).
            std::vector<std::pair<TopoDS_Edge, V3>> from[2]; // [side]: (edge, its far end)
            for (TopExp_Explorer ex(I.face, TopAbs_EDGE); ex.More(); ex.Next()) {
                const TopoDS_Edge e = TopoDS::Edge(ex.Current());
                bool rail = BRep_Tool::Degenerated(e); for (const auto* run : {&eA, &eB}) for (const auto& r : *run) rail = rail || r.first.IsSame(e);
                if (rail) continue;
                TopoDS_Vertex va, vb; TopExp::Vertices(e, va, vb);
                if (va.IsNull() || vb.IsNull()) continue;
                const V3 pa = v3(BRep_Tool::Pnt(va)), pb = v3(BRep_Tool::Pnt(vb));
                for (int side = 0; side < 2; ++side) {
                    const V3 r = side ? q : p;
                    if (len3(pa - r) < tol * 100) from[side].push_back({e, pb}); else if (len3(pb - r) < tol * 100) from[side].push_back({e, pa});
                }
            }
            auto L = [](const TopoDS_Edge& e) { GProp_GProps gp; BRepGProp::LinearProperties(e, gp); return gp.Mass(); };
            double best = 1e300;
            auto tryChain = [&](int sa, int sb, V3 x, V3 y, double lshort, std::pair<TopoDS_Edge, V3> a, std::pair<TopoDS_Edge, V3> b) {
                const TopoDS_Edge rest = edgeBetween(I.face, x, y);
                if (rest.IsNull() || lshort >= best || rest.IsSame(a.first) || rest.IsSame(b.first)) return;
                best = lshort; endE[k] = rest; shortAt[k][0].clear(); shortAt[k][1].clear();
                if (sa) shortAt[k][0].push_back({a.first, p});
                if (sb) shortAt[k][1].push_back({b.first, q});
            };
            for (const auto& a : from[0]) tryChain(1, 0, a.second, q, L(a.first), a, a);
            for (const auto& b : from[1]) tryChain(0, 1, p, b.second, L(b.first), b, b);
            if (endE[k].IsNull()) for (const auto& a : from[0]) for (const auto& b : from[1]) if (!a.first.IsSame(b.first)) tryChain(1, 1, a.second, b.second, L(a.first) + L(b.first), a, b);
        }
        // Each end as pieces from A's side to B's: short edges whole, the end edge in halves (or thirds, see thirdEdges).
        // The pieces beyond two join the rails (never a short one while another is there); the two left meet at the
        // end's middle node.
        Fn ends[2];
        for (int k = 0; k < 2; ++k) {
            const TopoDS_Edge e = endE[k];
            if (e.IsNull()) continue;
            struct Piece { Fn f; bool small; };
            std::vector<Piece> pc;
            for (const auto& s : shortAt[k][0]) pc.push_back({edgeFn(s.first, s.second), true});
            {
                const V3 x = shortAt[k][0].empty() ? endOf(CA, k) : pc.back().f(1); // the end edge's A side
                const Fn base = edgeFn(e, x);
                const int n = thirdEdges.Contains(e) ? 3 : 2;
                for (int i = 0; i < n; ++i) pc.push_back({Fn([base, i, n](double t) { return base((i + t) / n); }), false});
            }
            for (const auto& s : shortAt[k][1]) { const Fn g = edgeFn(s.first, s.second); pc.push_back({Fn([g](double t) { return g(1 - t); }), true}); }
            // A third goes first to the side of the face both strips share (both strips then split the same way).
            int prefer = 1;
            if (thirdEdges.Contains(e)) for (const FaceInfo& J : faces) if (&J != &I && J.blend && sharedEdge(J.face, I.face).IsSame(e)) {
                const bool comA = I.ra == J.ra || I.ra == J.rb, comB = I.rb == J.ra || I.rb == J.rb;
                if (comA != comB) prefer = comA ? 0 : 1;
                break;
            }
            while (pc.size() > 2) {
                const bool fs = pc.front().small, bs = pc.back().small;
                const int side = fs != bs ? (fs ? 1 : 0) : prefer;
                if (side == 0) { extend(CA, k, pc.front().f); if (!pc.front().small) mendAt.push_back(endOf(CA, k)); pc.erase(pc.begin()); }
                else { const Fn g = pc.back().f; extend(CB, k, Fn([g](double t) { return g(1 - t); })); if (!pc.back().small) mendAt.push_back(endOf(CB, k)); pc.pop_back(); }
            }
            if (pc.size() == 2) { const Fn a = pc[0].f, b = pc[1].f; ends[k] = [a, b](double t) { return t <= 0.5 ? a(2 * t) : b(2 * t - 1); }; }
            else ends[k] = pc[0].f;
            if (!thirdEdges.Contains(e)) needSplit(e);
        }
        int odd = ((int)CA.seg.size() - (int)CB.seg.size()) & 1;
        if (std::getenv("ANVIL_CELLDEBUG")) {
            std::printf("      rail strip %s: A %zu B %zu segments, odd %d", I.root.c_str(), CA.seg.size(), CB.seg.size(), odd);
            for (int k = 0; k < 2; ++k) std::printf("; end %d: %s%s A (%.2f %.2f %.2f) B (%.2f %.2f %.2f)", k, endE[k].IsNull() ? "none" : "edge", !endE[k].IsNull() && thirdEdges.Contains(endE[k]) ? " in thirds" : "",
                endOf(CA, k).x * 1e3, endOf(CA, k).y * 1e3, endOf(CA, k).z * 1e3, endOf(CB, k).x * 1e3, endOf(CB, k).y * 1e3, endOf(CB, k).z * 1e3);
            std::printf("\n");
        }
        if (odd) {
            // Ask for an end edge in thirds, one shared with another odd strip if there is one.
            // First time odd: only say so (another pass follows), so its odd neighbours are known when it picks.
            const bool known = oddStrips.count(I.root) > 0;
            if (!known) { oddStrips.insert(I.root); splitGrew = true; }
            int pick = -1, anyK = -1;
            for (int k = 0; k < 2; ++k) {
                if (endE[k].IsNull() || thirdEdges.Contains(endE[k])) continue;
                for (const FaceInfo& J : faces) if (&J != &I && J.blend && !sharedEdge(J.face, I.face).IsNull() && sharedEdge(J.face, I.face).IsSame(endE[k])) {
                    if (anyK < 0) anyK = k;
                    if (oddStrips.count(J.root) && pick < 0) pick = k;
                }
            }
            if (pick < 0 && known) pick = anyK; // no odd neighbour: pass the parity on
            if (pick >= 0 && thirdEdges.Extent() < 64) { thirdEdges.Add(endE[pick]); splitGrew = true; }
            fail("a blend strip whose rails have " + std::to_string(CA.seg.size()) + " and " + std::to_string(CB.seg.size()) + " segments (odd difference" + (pick >= 0 ? ": an end edge goes in thirds)" : ")"));
            return false;
        }
        for (int k = 0; k < 2; ++k) if (!endE[k].IsNull() && !thirdEdges.Contains(endE[k])) needSplit(endE[k]);
        auto nodes = [](const Chain& C) {
            RailNodes N; N.p = C.p;
            double L = 0; N.x.push_back(0);
            for (size_t i = 1; i < C.p.size(); ++i) { L += len3(C.p[i] - C.p[i - 1]); N.x.push_back(L); }
            for (double& x : N.x) x /= std::max(L, 1e-12);
            const std::vector<Fn> s = C.seg;
            N.seg = [s](int i) { return s[i]; };
            return N;
        };
        bool thin = false;
        for (int k = 0; k < 2; ++k) {
            if (!shortAt[k][0].empty() || !shortAt[k][1].empty() || (!endE[k].IsNull() && thirdEdges.Contains(endE[k]))) thin = true;
            if (!endE[k].IsNull()) for (const FaceInfo& J : faces) if (&J != &I && J.blend && thinStrips.count(J.root) && sharedEdge(J.face, I.face).IsSame(endE[k])) thin = true;
        }
        if (thin && !thinStrips.count(I.root)) { thinStrips.insert(I.root); splitGrew = true; }
        const double rows = thin ? 2.0 : I.fillet ? std::max(2.0, 2 * std::round(I.blendSides / 8.0)) : 2.0;
        return pairedRows(I, nodes(CA), nodes(CB), ends, false, rows);
    }
    // A rail's nodes for pairedRows: points, their places along the strip (x, increasing), and the rail between node i
    // and i + 1. A closed rail repeats its first node at the end, one turn on.
    struct RailNodes { std::vector<V3> p; std::vector<double> x; std::function<Fn(int)> seg; };
    // Two rails' nodes paired into the strip's two halves. S: the rail with fewer segments, D: the other. The reduction
    // runs through the mid line (where the halves meet): the D row ends D's extra lines on it and the S row ends the mid
    // line's extra ones on S, each with 3-to-1 transitions (a few-side segment takes 1 or 3 many-side ones, never two
    // threes side by side). One stage if it can. ends[k]: the strip's end edge from A's end k to B's (open rails).
    bool pairedRows(const FaceInfo& I, RailNodes A, RailNodes B, const Fn ends[2], bool closed, double rows) {
        const int n = (int)A.p.size() - 1, m = (int)B.p.size() - 1;
        if (n < 1 || m < 1) return false;
        if ((n - m) % 2) { fail("a blend strip whose rails have " + std::to_string(n) + " and " + std::to_string(m) + " segments (odd difference: not yet)"); return false; }
        const bool aDense = n >= m;
        RailNodes S = aDense ? B : A, D = aDense ? A : B;
        auto rev = [](Fn f) { return Fn([f](double t) { return f(1 - t); }); };
        Fn endSec[2]; // S to D
        for (int k = 0; k < 2; ++k) if (ends[k]) endSec[k] = aDense ? rev(ends[k]) : ends[k];
        const int ns = std::min(n, m), nd = std::max(n, m);
        // Pairs few nodes with many nodes (match[i]: the many node of few node i), ends on ends; cost: squared offsets.
        bool adj = false; // two transitions side by side: only when nothing else pairs
        auto pairUp = [&adj](const std::vector<double>& few, const std::vector<double>& many, double& cost) {
            const int a = (int)few.size() - 1, b = (int)many.size() - 1;
            const double INF = 1e300;
            std::vector<std::vector<std::array<double, 2>>> best(a + 1, std::vector<std::array<double, 2>>(b + 1, {INF, INF}));
            std::vector<std::vector<std::array<int, 2>>> from(a + 1, std::vector<std::array<int, 2>>(b + 1, {-1, -1}));
            best[0][0][0] = 0;
            for (int i = 0; i < a; ++i) for (int j = 0; j <= b; ++j) for (int t = 0; t < 2; ++t) {
                if (best[i][j][t] >= INF) continue;
                for (int g : {1, 3}) {
                    if (g == 3 && t == 1 && !adj) continue;
                    const int j2 = j + g; if (j2 > b) continue;
                    const double d = few[i + 1] - many[j2], c = best[i][j][t] + d * d;
                    const int t2 = g == 3;
                    if (c < best[i + 1][j2][t2]) { best[i + 1][j2][t2] = c; from[i + 1][j2][t2] = j * 2 + t; }
                }
            }
            const int tEnd = best[a][b][0] <= best[a][b][1] ? 0 : 1;
            std::vector<int> match;
            if (best[a][b][tEnd] >= INF) return match;
            cost = best[a][b][tEnd];
            match.assign(a + 1, 0);
            int j = b, t = tEnd;
            for (int i = a; i > 0; --i) { match[i] = j; const int fr = from[i][j][t]; j = fr / 2; t = fr % 2; }
            if (j != 0) match.clear();
            return match;
        };
        // The mid line's nodes sit at D nodes' places (sub: the D node of each mid node); S nodes pair with mid nodes
        // (mS). The fewest mid nodes that pair; a closed D may start at any of its nodes (the cheapest).
        auto plan = [&](const std::vector<double>& fD, std::vector<int>& sub, std::vector<int>& mS, double& cost) {
            for (int nm = ns; nm <= nd; nm += 2) {
                std::vector<int> s1, s2; double c1 = 0, c2 = 0;
                if (nm == ns) { s1 = pairUp(S.x, fD, c1); s2.resize(ns + 1); for (int i = 0; i <= ns; ++i) s2[i] = i; }
                else {
                    std::vector<double> want(nm + 1); // mid nodes spread evenly over D's nodes
                    for (int k = 0; k <= nm; ++k) { const double x = (double)k * nd / nm; const int j = std::min((int)x, nd - 1); want[k] = fD[j] + (fD[j + 1] - fD[j]) * (x - j); }
                    s1 = pairUp(want, fD, c1);
                    if (s1.empty()) continue;
                    std::vector<double> fm(nm + 1); for (int k = 0; k <= nm; ++k) fm[k] = fD[s1[k]];
                    s2 = pairUp(S.x, fm, c2);
                }
                if (!s1.empty() && !s2.empty()) { sub = s1; mS = s2; cost = c1 + c2; return nm; }
            }
            return -1;
        };
        std::vector<int> sub, mS;
        if (!closed) { double c = 0; if (plan(D.x, sub, mS, c) < 0) { adj = true; plan(D.x, sub, mS, c); } }
        else {
            const double turn = D.x[nd] - D.x[0];
            int bestR = -1, bestNm = 1 << 30; double bestC = 1e300; std::vector<double> bestFD;
            for (int r = 0; r < nd; ++r) {
                std::vector<double> fD(nd + 1);
                for (int j = 0; j <= nd; ++j) fD[j] = D.x[(r + j) % nd] + (r + j >= nd ? turn : 0);
                while (fD[0] - S.x[0] > turn / 2) for (double& v : fD) v -= turn;
                while (S.x[0] - fD[0] > turn / 2) for (double& v : fD) v += turn;
                std::vector<int> s1, s2; double c = 0;
                const int nm = plan(fD, s1, s2, c);
                if (nm < 0) continue;
                if (nm < bestNm || (nm == bestNm && c < bestC)) { bestNm = nm; bestC = c; bestR = r; sub = s1; mS = s2; bestFD = fD; }
            }
            if (bestR >= 0) { // D from node bestR, in S's turn
                RailNodes R; const auto sg = D.seg;
                for (int j = 0; j <= nd; ++j) { R.p.push_back(D.p[(bestR + j) % nd]); R.x.push_back(bestFD[j]); }
                R.seg = [sg, bestR, nd](int j) { return sg((bestR + j) % nd); };
                D = R;
            }
        }
        if (sub.empty()) { fail("a blend strip whose rails can't be paired (" + std::to_string(n) + " and " + std::to_string(m) + " segments)"); return false; }
        const int nm = (int)sub.size() - 1;
        // Between two points on the face: through its parameters, unless that strays (a blend's surface can fold near
        // its ends); then the straight point pressed onto the face.
        const auto sl = [ul = faceLerp(I.face), pj = faceProj(I.face)](V3 p, V3 q, double t) {
            const V3 r = ul(p, q, t), l = p + (q - p) * t;
            if (len3(r - l) <= len3(q - p) * 0.5 + 1e-9) return r;
            return pj(l);
        };
        auto line = [sl](V3 p, V3 q) { return Fn([sl, p, q](double t) { return t <= 0 ? p : t >= 1 ? q : sl(p, q, t); }); };
        auto sAt = [&](double x) { // S's point at place x
            int i = 0; while (i + 1 < ns && S.x[i + 1] < x) ++i;
            const double t = std::clamp((x - S.x[i]) / (S.x[i + 1] - S.x[i]), 0.0, 1.0);
            return S.seg(i)(t);
        };
        // Mid node k: halfway from its S point (the S node paired with it, else S at its D node's place) to its D node.
        std::vector<V3> mid(nm + 1);
        for (int k = 0; k <= nm; ++k) {
            if (k == 0 && endSec[0]) { mid[k] = endSec[0](0.5); continue; }
            if (k == nm && endSec[1]) { mid[k] = endSec[1](0.5); continue; }
            if (closed && k == nm) { mid[k] = mid[0]; continue; }
            int si = -1; for (int i = 0; i <= ns; ++i) if (mS[i] == k) si = i;
            mid[k] = sl(si >= 0 ? S.p[si] : sAt(D.x[sub[k]]), D.p[sub[k]], 0.5);
        }
        if (const char* fd = std::getenv("ANVIL_FACEDEBUG"); fd && I.root.find(fd) != std::string::npos) {
            auto pr = [](const char* w, const std::vector<V3>& v) { std::printf("        %s:", w); for (V3 p : v) std::printf(" (%.2f %.2f %.2f)", p.x * 1e3, p.y * 1e3, p.z * 1e3); std::printf("\n"); };
            std::printf("      pairing %s: ends %d%d\n", I.root.c_str(), (bool)endSec[0], (bool)endSec[1]);
            pr("S", S.p); pr("mid", mid); pr("D", D.p);
        }
        auto lowSec = [&](int i) -> Fn { // S node i to its mid node
            if (i == 0 && endSec[0]) return [f = endSec[0]](double t) { return f(0.5 * t); };
            if (i == ns && endSec[1]) return [f = endSec[1]](double t) { return f(0.5 * t); };
            return line(S.p[i], mid[mS[i]]);
        };
        auto upSec = [&](int k) -> Fn { // mid node k to its D node
            if (k == 0 && endSec[0]) return [f = endSec[0]](double t) { return f(0.5 + 0.5 * t); };
            if (k == nm && endSec[1]) return [f = endSec[1]](double t) { return f(0.5 + 0.5 * t); };
            return line(mid[k], D.p[sub[k]]);
        };
        const double hr = rows / 2;
        std::vector<Patch> quads; // pushed at the end, once flat corners are mended
        auto put = [&](Fn s0, Fn s1, Fn s2, Fn s3, double t0, double t1, double t2, double t3) {
            Patch P; P.s3[0] = s0; P.s3[1] = s1; P.s3[2] = s2; P.s3[3] = s3;
            P.s[0].target = t0; P.s[1].target = t1; P.s[2].target = t2; P.s[3].target = t3;
            quads.push_back(P);
            return true;
        };
        auto push = [&](Patch& P) {
            if (!push3(P, I)) {
                if (std::getenv("ANVIL_CELLDEBUG")) {
                    std::printf("      paired patch off its face (%d, %d, %d segments):", ns, (int)sub.size() - 1, nd);
                    for (int k = 0; k < 4; ++k) { const V3 p = P.s3[k](0); std::printf(" (%.2f %.2f %.2f)", p.x * 1e3, p.y * 1e3, p.z * 1e3); }
                    const V3 c = coonsMid3(P); std::printf(" middle (%.2f %.2f %.2f)", c.x * 1e3, c.y * 1e3, c.z * 1e3);
                    BRepClass_FaceClassifier fc(I.face, gp_Pnt(c.x, c.y, c.z), size * 1e-5); cls->Perform(gp_Pnt(c.x, c.y, c.z), size * 1e-5);
                    BRepExtrema_DistShapeShape dd(BRepBuilderAPI_MakeVertex(gp_Pnt(c.x, c.y, c.z)).Vertex(), I.face);
                    std::printf(" face %d solid %d dist %.4f mm\n", (int)fc.State(), (int)cls->State(), dd.IsDone() ? dd.Value() * 1e3 : -1.0);
                }
                fail("a blend strip patch off its face (" + I.root + ")"); return false;
            }
            return true;
        };
        // One row: few nodes (fp, segF) against many nodes (mp, segM); mt: the many node of each few node; sec(i): few
        // node i to its many node.
        // xf, xm: the nodes' places along the strip (the transition's inner nodes face the many nodes they join).
        auto band = [&](int nf, const std::vector<int>& mt, std::function<V3(int)> fp, std::function<Fn(int)> segF,
                        std::function<V3(int)> mp, std::function<Fn(int)> segM, std::function<Fn(int)> sec,
                        std::function<double(int)> xf, std::function<double(int)> xm) {
            for (int i = 0; i < nf; ++i) {
                const int j0 = mt[i], g = mt[i + 1] - j0;
                if (g == 1) { if (!put(segF(i), sec(i + 1), rev(segM(j0)), rev(sec(i)), 1, hr, 1, hr)) return false; continue; }
                const V3 s0 = fp(i), s1 = fp(i + 1), t1 = mp(j0 + 1), t2 = mp(j0 + 2);
                const Fn sf = segF(i);
                const double span = xf(i + 1) - xf(i);
                double a1 = span > 1e-12 ? (xm(j0 + 1) - xf(i)) / span : 1.0 / 3, a2 = span > 1e-12 ? (xm(j0 + 2) - xf(i)) / span : 2.0 / 3;
                a1 = std::clamp(a1, 0.15, 0.7); a2 = std::clamp(a2, a1 + 0.15, 0.85);
                const V3 M1 = sl(t1, sf(a1), 0.5), M2 = sl(t2, sf(a2), 0.5);
                if (!put(sec(i), segM(j0), line(t1, M1), line(M1, s0), hr, 1, hr, 1)) return false;
                if (!put(line(M1, t1), segM(j0 + 1), line(t2, M2), line(M2, M1), hr, 1, hr, 1)) return false;
                if (!put(line(M2, t2), segM(j0 + 2), rev(sec(i + 1)), line(s1, M2), hr, 1, hr, 1)) return false;
                if (!put(line(s0, M1), line(M1, M2), line(M2, s1), rev(sf), 1, 1, 1, 1)) return false;
            }
            return true;
        };
        auto midSeg = [&](int k) -> Fn { return line(mid[k], mid[k + 1]); };
        auto sX = [&](int i) { return S.x[i]; }; auto mX = [&](int k) { return D.x[sub[k]]; }; auto dX = [&](int j) { return D.x[j]; };
        if (!band(ns, mS, [&](int i) { return S.p[i]; }, S.seg, [&](int k) { return mid[k]; }, midSeg, lowSec, sX, mX)) return false;
        if (!band(nm, sub, [&](int k) { return mid[k]; }, midSeg, [&](int j) { return D.p[j]; }, D.seg, upSec, mX, dX)) return false;
        // A quad with a flat corner (two sides along one kernel edge: part of an end edge joined a rail) and its
        // neighbour across the side after it make a hexagon; it splits the other way, from the flat corner.
        auto near3 = [&](V3 a, V3 b) { return len3(a - b) < size * 1e-6; };
        std::vector<char> made(quads.size(), 0); // quads a mend made: not mended again
        for (int guard = 0; guard < 8; ++guard) {
            bool mended = false;
            for (size_t y = 0; y < quads.size() && !mended; ++y) for (int c = 0; c < 4 && !mended; ++c) {
                if (made[y]) continue;
                const Patch& Y = quads[y];
                { bool at = false; for (V3 m : mendAt) if (near3(m, Y.s3[c](0))) at = true; if (!at) continue; }
                const Fn in = Y.s3[(c + 3) % 4], out = Y.s3[c];
                const V3 ti = in(1) - in(0.97), to = out(0.03) - out(0);
                if (len3(ti) < 1e-15 || len3(to) < 1e-15 || dot3(unit(ti), unit(to)) < std::cos(25 * kPi / 180)) continue;
                const Fn sh = Y.s3[(c + 1) % 4];
                for (size_t x = 0; x < quads.size() && !mended; ++x) for (int k = 0; k < 4 && !mended; ++k) {
                    if (x == y || made[x]) continue;
                    const Patch& X = quads[x];
                    if (!near3(X.s3[k](0), sh(1)) || !near3(X.s3[k](1), sh(0)) || !near3(X.s3[k](0.5), sh(0.5))) continue;
                    Fn h[6] = {Y.s3[c], X.s3[(k + 1) % 4], X.s3[(k + 2) % 4], X.s3[(k + 3) % 4], Y.s3[(c + 2) % 4], Y.s3[(c + 3) % 4]};
                    double ht[6] = {Y.s[c].target, X.s[(k + 1) % 4].target, X.s[(k + 2) % 4].target, X.s[(k + 3) % 4].target, Y.s[(c + 2) % 4].target, Y.s[(c + 3) % 4].target};
                    const V3 P0 = h[0](0), P3 = h[3](0);
                    const Fn dg = line(P3, P0);
                    Patch A, B;
                    A.s3[0] = h[0]; A.s3[1] = h[1]; A.s3[2] = h[2]; A.s3[3] = dg;
                    A.s[0].target = ht[0]; A.s[1].target = ht[1]; A.s[2].target = ht[2]; A.s[3].target = ht[1];
                    B.s3[0] = h[3]; B.s3[1] = h[4]; B.s3[2] = h[5]; B.s3[3] = rev(dg);
                    B.s[0].target = ht[3]; B.s[1].target = ht[4]; B.s[2].target = ht[5]; B.s[3].target = ht[4];
                    quads.erase(quads.begin() + std::max(x, y)); quads.erase(quads.begin() + std::min(x, y));
                    made.erase(made.begin() + std::max(x, y)); made.erase(made.begin() + std::min(x, y));
                    quads.push_back(A); quads.push_back(B); made.push_back(1); made.push_back(1);
                    mended = true;
                    if (std::getenv("ANVIL_CELLDEBUG")) std::printf("      flat corner mended at (%.2f %.2f %.2f)\n", P0.x * 1e3, P0.y * 1e3, P0.z * 1e3);
                }
            }
            if (!mended) break;
        }
        mendAt.clear();
        for (Patch& P : quads) if (!push(P)) return false;
        if (std::getenv("ANVIL_CELLDEBUG")) std::printf("      paired strip %s: %d, %d and %d segments%s, %g rows\n", I.root.c_str(), ns, nm, nd, closed ? ", closed" : "", rows);
        return true;
    }
    // A blend closed on itself whose rails follow neither face's lines (two balls that meet): each rail, in one piece or
    // several, takes the nodes its face put on it, placed by how far round the blend's own surface they are.
    bool ringStrip(const FaceInfo& I, const FaceInfo* A, const FaceInfo* B) {
        double u0, u1, v0, v1, su0, su1, sv0, sv1;
        BRepTools::UVBounds(I.face, u0, u1, v0, v1);
        const Handle(Geom_Surface) S = BRep_Tool::Surface(I.face);
        S->Bounds(su0, su1, sv0, sv1);
        const bool byU = S->IsUClosed() && u1 - u0 > (su1 - su0) * (1 - 1e-6), byV = S->IsVClosed() && v1 - v0 > (sv1 - sv0) * (1 - 1e-6);
        if (byU == byV) return false;
        const double turn = byU ? su1 - su0 : sv1 - sv0;
        auto place = [&](V3 p) { // 0 to 1 round the ring
            GeomAPI_ProjectPointOnSurf pr(gp_Pnt(p.x, p.y, p.z), S);
            double u = 0, v = 0;
            if (pr.NbPoints()) pr.LowerDistanceParameters(u, v);
            const double x = ((byU ? u : v) - (byU ? su0 : sv0)) / turn;
            return x - std::floor(x);
        };
        struct Seg { double x; V3 p; Fn f; };
        std::vector<Seg> segs[2];
        for (TopExp_Explorer ex(I.face, TopAbs_EDGE); ex.More(); ex.Next()) {
            const TopoDS_Edge e = TopoDS::Edge(ex.Current());
            if (BRep_Tool::Degenerated(e) || BRep_Tool::IsClosed(e, I.face)) continue; // a seam is no rail
            int side = -1;
            for (int k = 0; k < 2; ++k) for (TopExp_Explorer ey((k ? B : A)->face, TopAbs_EDGE); ey.More(); ey.Next()) if (ey.Current().IsSame(e)) side = k;
            if (side < 0) return false; // it ends on something
            double f, l;
            const Handle(Geom_Curve) gc = BRep_Tool::Curve(e, f, l);
            const bool whole = BRep_Tool::IsClosed(e);
            std::vector<double> at;
            if (!whole) at = {f, l};
            for (V3 p : railPtsOf(e)) {
                GeomAPI_ProjectPointOnCurve pr(gp_Pnt(p.x, p.y, p.z), gc, f, l);
                if (pr.NbPoints() && pr.LowerDistance() < size * 1e-4) at.push_back(pr.LowerDistanceParameter());
                else if (whole && len3(p - v3(gc->Value(f))) < size * 1e-4) at.push_back(f);
            }
            std::sort(at.begin(), at.end());
            std::vector<double> u;
            for (double w : at) if (u.empty() || w - u.back() > (l - f) * 1e-6) u.push_back(w);
            if (whole && u.size() > 1 && u.front() + (l - f) - u.back() <= (l - f) * 1e-6) u.pop_back();
            if (whole) { if (u.size() < 2) return false; u.push_back(u.front() + (l - f)); }
            for (size_t i = 0; i + 1 < u.size(); ++i) {
                const double a = u[i], b = u[i + 1], per = l - f;
                Fn go = [gc, a, b, l, per](double t) { const double w = a + (b - a) * t; return v3(gc->Value(w > l ? w - per : w)); };
                double d = place(go(0.5)) - place(go(0));
                d -= std::round(d);
                if (d < 0) go = Fn([go](double t) { return go(1 - t); });
                segs[side].push_back({place(go(0)), go(0), go});
            }
        }
        RailNodes N[2];
        for (int k = 0; k < 2; ++k) {
            if (segs[k].size() < 2) return false;
            std::sort(segs[k].begin(), segs[k].end(), [](const Seg& a, const Seg& b) { return a.x < b.x; });
            std::vector<Fn> fs;
            for (const Seg& g : segs[k]) { N[k].p.push_back(g.p); N[k].x.push_back(g.x); fs.push_back(g.f); }
            N[k].p.push_back(N[k].p[0]); N[k].x.push_back(N[k].x[0] + 1);
            N[k].seg = [fs](int i) { return fs[i]; };
        }
        const Fn none[2];
        return pairedRows(I, N[0], N[1], none, true, I.fillet ? std::max(2.0, 2 * std::round(I.blendSides / 8.0)) : 2.0);
    }
    // Any face with four edges: one patch, its sides the kernel edges (counts come from the chords).
    bool fourSided(const FaceInfo& I) {
        std::vector<TopoDS_Edge> es;
        for (TopExp_Explorer ex(I.face, TopAbs_EDGE); ex.More(); ex.Next()) { const TopoDS_Edge e = TopoDS::Edge(ex.Current()); if (!BRep_Tool::Degenerated(e)) es.push_back(e); }
        if (es.size() != 4) return false;
        auto ends = [](const TopoDS_Edge& e) { TopoDS_Vertex a, b; TopExp::Vertices(e, a, b); return std::pair<V3, V3>{v3(BRep_Tool::Pnt(a)), v3(BRep_Tool::Pnt(b))}; };
        std::vector<char> used(4, 0);
        std::function<V3(double)> sd[4]; TopoDS_Edge se[4];
        V3 cur = ends(es[0]).first;
        for (int k = 0; k < 4; ++k) {
            int pick = -1; V3 nxt{};
            for (int j = 0; j < 4; ++j) if (!used[j]) {
                const auto [a, b] = ends(es[j]);
                if (len3(a - cur) < tol * 100) { pick = j; nxt = b; break; }
                if (len3(b - cur) < tol * 100) { pick = j; nxt = a; break; }
            }
            if (pick < 0) return false;
            used[pick] = 1; sd[k] = edgeFn(es[pick], cur); se[k] = es[pick]; cur = nxt;
        }
        // A split side splits its opposite too: two quads between the middles (four round the centre if both pairs).
        bool sp[2] = {isSplit(se[0]) || isSplit(se[2]), isSplit(se[1]) || isSplit(se[3])};
        for (int k = 0; k < 2; ++k) if (sp[k]) { needSplit(se[k]); needSplit(se[k + 2]); }
        const auto proj = faceProj(I.face);
        auto half = [](std::function<V3(double)> f, double a, double b) { return std::function<V3(double)>([f, a, b](double t) { return f(a + (b - a) * t); }); };
        auto line = [proj](V3 p, V3 q) { return std::function<V3(double)>([proj, p, q](double t) { return t <= 0 ? p : t >= 1 ? q : proj(p + (q - p) * t); }); };
        auto rev = [](std::function<V3(double)> f) { return std::function<V3(double)>([f](double t) { return f(1 - t); }); };
        if (!sp[0] && !sp[1]) {
            Patch P; for (int k = 0; k < 4; ++k) { P.s3[k] = sd[k]; P.s[k].target = 1; }
            return push3(P, I);
        }
        if (sp[0] != sp[1]) { // split sides k0 and k0+2: quads either side of the line between their middles
            const int k0 = sp[0] ? 0 : 1;
            const auto a = sd[k0], b = sd[(k0 + 1) % 4], c = sd[(k0 + 2) % 4], d = sd[(k0 + 3) % 4];
            const V3 ma = a(0.5), mc = c(0.5);
            Patch P, Q;
            P.s3[0] = half(a, 0.5, 1); P.s3[1] = b; P.s3[2] = half(c, 0, 0.5); P.s3[3] = line(mc, ma);
            Q.s3[0] = half(c, 0.5, 1); Q.s3[1] = d; Q.s3[2] = half(a, 0, 0.5); Q.s3[3] = line(ma, mc);
            for (int k = 0; k < 4; ++k) P.s[k].target = Q.s[k].target = 1;
            return push3(P, I) && push3(Q, I);
        }
        // Both pairs: four quads round the centre.
        V3 m[4]; for (int k = 0; k < 4; ++k) m[k] = sd[k](0.5);
        const V3 ctr = proj((m[0] + m[1] + m[2] + m[3]) * 0.25);
        for (int k = 0; k < 4; ++k) {
            const int kp = (k + 3) % 4;
            Patch P;
            P.s3[0] = line(ctr, m[kp]); P.s3[1] = half(sd[kp], 0.5, 1); P.s3[2] = half(sd[k], 0, 0.5); P.s3[3] = line(m[k], ctr);
            for (int q = 0; q < 4; ++q) P.s[q].target = 1;
            if (!push3(P, I)) return false;
        }
        (void)rev;
        return true;
    }
    bool blendStripOn(const FaceInfo& I, const FaceInfo* Wf, const FaceInfo* Cf, std::string& why) {
        Feat& F = feats[Wf->feat]; const Ent E = *F.ent(Wf->ent);
        const TopoDS_Edge eW = sharedEdge(I.face, Wf->face), eC = sharedEdge(I.face, Cf->face);
        if (eW.IsNull() || eC.IsNull()) return false;
        BRepAdaptor_Curve cw(eW);
        double h0 = 1e300, h1 = -1e300, s0 = 1e300, s1 = -1e300;
        for (int k = 0; k <= 16; ++k) {
            const V3 p = v3(cw.Value(cw.FirstParameter() + (cw.LastParameter() - cw.FirstParameter()) * k / 16));
            const double h = F.h(p), s = param(E, F.uv(p));
            h0 = std::min(h0, h); h1 = std::max(h1, h); s0 = std::min(s0, s); s1 = std::max(s1, s);
        }
        const bool level = h1 - h0 < tol * 100, upright = !E.circle && s1 - s0 < 1e-7;
        if (!level && !upright) { why = "rail neither level nor upright"; return false; }
        // Closed: a full turn whose strip has no edges but its rails (a rail may be split into several edges, and the
        // strip into several faces of the same name: those are pieces of one strip, laid out together).
        std::vector<const FaceInfo*> group;
        for (const FaceInfo& J : faces) if (J.blend && J.root == I.root) group.push_back(&J);
        bool onlyRails = true;
        for (const FaceInfo* Jp : group)
            for (TopExp_Explorer ex(Jp->face, TopAbs_EDGE); ex.More(); ex.Next()) {
                const TopoDS_Edge e = TopoDS::Edge(ex.Current());
                if (BRep_Tool::Degenerated(e)) continue;
                bool rail = false;
                for (const TopoDS_Face* f : {&Wf->face, &Cf->face}) for (TopExp_Explorer ey(*f, TopAbs_EDGE); ey.More() && !rail; ey.Next()) if (ey.Current().IsSame(e)) rail = true;
                for (const FaceInfo* Kp : group) if (Kp != Jp) for (TopExp_Explorer ey(Kp->face, TopAbs_EDGE); ey.More() && !rail; ey.Next()) if (ey.Current().IsSame(e)) rail = true; // inside the strip
                if (!rail && !BRep_Tool::IsClosed(e, Jp->face)) onlyRails = false; // a seam is neither
            }
        const bool closedRail = onlyRails && ((level && E.circle) || (upright && F.rev && F.closed));
        double cf, cl; Handle(Geom_Curve) gc = BRep_Tool::Curve(eC, cf, cl);
        if (gc.IsNull()) return false;
        if (closedRail) { // the whole circle, not just this piece
            if (Handle(Geom_TrimmedCurve) tc = Handle(Geom_TrimmedCurve)::DownCast(gc); !tc.IsNull()) gc = tc->BasisCurve();
            cf = gc->FirstParameter(); cl = gc->LastParameter();
        }
        if (std::getenv("ANVIL_CELLDEBUG")) std::printf("      strip %s on %s: %zu pieces, level %d upright %d onlyRails %d closed %d, x %.3f..%.3f\n", I.root.c_str(), Wf->root.c_str(), group.size(), level, upright, onlyRails, closedRail, level ? s0 : h0, level ? s1 : h1);
        if (closedRail && group.size() > 1) {
            if (&I != group[0]) return true; // the first piece lays out the whole strip
            cur = nullptr;                   // its patches may span pieces: checked against the part
        }
        const Feat* Fp = &F; const Ent Ec = E;
        const double hR = (h0 + h1) / 2, sR = (s0 + s1) / 2;
        std::function<V3(double)> railW = level ? std::function<V3(double)>([Fp, Ec, hR](double x) { return Fp->at(Ec.pt(x), hR); })
                                                : std::function<V3(double)>([Fp, Ec, sR](double x) { return Fp->at(Ec.pt(sR), x); });
        // The other rail's point nearest railW(x): a foot on it, else its nearer end (a bounded curve has no foot past its ends).
        auto railC = [railW, gc, cf, cl](double x) {
            const V3 p = railW(x); GeomAPI_ProjectPointOnCurve pr(gp_Pnt(p.x, p.y, p.z), gc, std::min(cf, cl), std::max(cf, cl));
            V3 best = v3(gc->Value(cf)); if (len3(v3(gc->Value(cl)) - p) < len3(best - p)) best = v3(gc->Value(cl));
            if (pr.NbPoints() && pr.LowerDistance() < len3(best - p)) best = v3(pr.NearestPoint());
            return best;
        };
        const auto proj = faceProj(I.face);
        // Columns along the rail.
        std::vector<double> xs;
        double x0 = level ? s0 : h0, x1 = level ? s1 : h1;
        if (closedRail) { xs = level ? F.pos[E.id] : F.heights; x0 = xs.front(); x1 = x0 + 2 * kPi; }
        else {
            xs.push_back(x0);
            for (double x : level ? F.pos[E.id] : F.heights) if (x > x0 + 1e-9 && x < x1 - 1e-9 && (!level || F.spans(E.id, x, hR, hR))) xs.push_back(x);
            xs.push_back(x1);
        }
        if (std::getenv("ANVIL_CELLDEBUG") && closedRail) {
            std::printf("      strip columns:"); for (double x : xs) std::printf(" %.1f", x * 180 / kPi); std::printf("\n");
            for (int k = 0; k < 3 && k < (int)xs.size(); ++k) { const V3 w = railW(xs[k]), c2 = railC(xs[k]); std::printf("        x %.1f: railW (%.3f %.3f %.3f) railC (%.3f %.3f %.3f) h(railW) %.1f\n", xs[k] * 180 / kPi, w.x * 1e3, w.y * 1e3, w.z * 1e3, c2.x * 1e3, c2.y * 1e3, c2.z * 1e3, F.h(w) * 180 / kPi); }
        }
        // A closed rail whose other face was cut along it (that face's cells end on the curve): pair the columns with the
        // nodes those cells put on the curve.
        if (closedRail && Cf->wall && !Cf->blend) {
            std::vector<std::pair<double, V3>> cs;
            const double tw = 2 * kPi;
            for (V3 p : railPtsOf(eC)) {
                double x = level ? param(E, F.uv(p)) : F.h(p);
                while (x < xs[0]) x += tw;
                while (x >= xs[0] + tw) x -= tw;
                cs.push_back({x, p});
            }
            std::sort(cs.begin(), cs.end(), [](const auto& a, const auto& b) { return a.first < b.first; });
            std::vector<std::pair<double, V3>> cq;
            for (const auto& c : cs) if (cq.empty() || len3(c.second - cq.back().second) > tol * 100) cq.push_back(c);
            if (cq.size() >= 2 && len3(cq.front().second - cq.back().second) < tol * 100) cq.pop_back();
            if (cq.size() >= 2) {
                RailNodes W, C;
                for (double x : xs) { W.p.push_back(railW(x)); W.x.push_back(x); }
                W.p.push_back(W.p[0]); W.x.push_back(xs[0] + tw);
                const std::vector<double> wx = W.x;
                W.seg = [railW, wx](int i) { const double a = wx[i], b = wx[i + 1]; return Fn([railW, a, b](double t) { return railW(a + (b - a) * t); }); };
                std::vector<double> cu;
                for (const auto& [x, p] : cq) {
                    C.p.push_back(p); C.x.push_back(x);
                    GeomAPI_ProjectPointOnCurve pr(gp_Pnt(p.x, p.y, p.z), gc, std::min(cf, cl), std::max(cf, cl));
                    cu.push_back(pr.NbPoints() ? pr.LowerDistanceParameter() : cf);
                }
                C.p.push_back(C.p[0]); C.x.push_back(C.x[0] + tw); cu.push_back(cu[0]);
                const double per = std::abs(cl - cf);
                C.seg = [gc, cu, per](int i) { const double u0 = cu[i]; double du = cu[i + 1] - u0; while (du > per / 2) du -= per; while (du < -per / 2) du += per; return Fn([gc, u0, du](double t) { return v3(gc->Value(u0 + du * t)); }); };
                const Fn none[2];
                const double prow = I.fillet ? std::max(2.0, 2 * std::round(I.blendSides / 8.0)) : 2.0;
                return pairedRows(I, W, C, none, true, prow);
            }
        }
        // The ends' sections: kernel edges of the strip from railW(end) to railC(end).
        std::function<V3(double)> endSec[2];
        if (!closedRail)
            for (int k = 0; k < 2; ++k) {
                const double x = k ? x1 : x0;
                const TopoDS_Edge e = edgeBetween(I.face, railW(x), railC(x));
                if (!e.IsNull()) endSec[k] = edgeFn(e, railW(x));
            }
        const std::function<V3(double)> e0 = endSec[0], e1 = endSec[1];
        const auto slerp = faceLerp(I.face);
        auto section = [railW, railC, slerp, e0, e1, x0, x1, closedRail](double x, double t) -> V3 {
            if (t <= 0) return railW(x);
            if (t >= 1) return railC(x);
            if (!closedRail && std::abs(x - x0) < 1e-12 && e0) return e0(t);
            if (!closedRail && std::abs(x - x1) < 1e-12 && e1) return e1(t);
            return slerp(railW(x), railC(x), t); // evenly by the surface's parameters, as the end edges are
        };
        int rows = I.fillet ? std::max(1, (int)std::lround(I.blendSides / 4.0)) : 1; // a fillet turns about a quarter
        std::vector<double> ts = {0, 1};
        // Rows split in two halves: always for a fillet (a corner Y meets it), and when an end's section must be split.
        TopoDS_Edge endE[2];
        if (!closedRail) for (int k = 0; k < 2; ++k) { const double x = k ? x1 : x0; endE[k] = edgeBetween(I.face, railW(x), railC(x)); }
        const bool halves = I.fillet || (!endE[0].IsNull() && isSplit(endE[0])) || (!endE[1].IsNull() && isSplit(endE[1]));
        if (halves) { if (I.fillet && rows % 2) ++rows; ts = {0, 0.5, 1}; for (const TopoDS_Edge& e : endE) needSplit(e); }
        const int nc = (int)xs.size(), cols = closedRail ? nc : nc - 1;
        for (int i = 0; i < cols; ++i) {
            double xa = xs[i], xb = closedRail ? xs[(i + 1) % nc] : xs[i + 1];
            if (closedRail && xb <= xa) xb += 2 * kPi;
            const double along = level && E.curved() ? std::max(1.0, (xb - xa) * F.sides / (2 * kPi)) : level && E.poly ? std::max(1.0, (xb - xa) * E.turn * F.sides / (2 * kPi)) : 1.0;
            for (size_t r = 0; r + 1 < ts.size(); ++r) {
                const double ta = ts[r], tb = ts[r + 1];
                // Shared lambdas use the same section function, so neighbours agree point for point.
                std::function<V3(double, double)> S = section;
                Patch P;
                P.s3[0] = [S, xa, xb, ta](double u) { return S(xa + (xb - xa) * u, ta); };
                P.s3[1] = [S, xb, ta, tb](double u) { return S(xb, ta + (tb - ta) * u); };
                P.s3[2] = [S, xa, xb, tb](double u) { return S(xb + (xa - xb) * u, tb); };
                P.s3[3] = [S, xa, ta, tb](double u) { return S(xa, tb + (ta - tb) * u); };
                P.s[0].target = P.s[2].target = along;
                P.s[1].target = P.s[3].target = rows * (tb - ta);
                if (!push3(P, I)) { fail("a blend strip patch off its face (" + I.root + ")"); return false; }
            }
        }
        return true;
    }
    // Normal from the face's own orientation: the side of the patch the material isn't on.
    std::map<std::array<long long, 3>, bool> insideKnown;
    void setNormal(Patch& P, const FaceInfo& I) {
        const V2 m = (P.c[0] + P.c[1] + P.c[2] + P.c[3]) * 0.25;
        const V3 a = P.map(m), du = P.map(m + V2{1e-6, 0}) - a, dv = P.map(m + V2{0, 1e-6}) - a;
        V3 n = unit(cross3(du, dv));
        const V3 probe = a + n * (size * 1e-3);
        const double s = 1 / (size * 1e-8);
        const std::array<long long, 3> k{std::llround(probe.x * s), std::llround(probe.y * s), std::llround(probe.z * s)};
        auto known = insideKnown.find(k);
        if (known == insideKnown.end()) {
            cls->Perform(gp_Pnt(probe.x, probe.y, probe.z), size * 1e-6);
            known = insideKnown.insert({k, cls->State() == TopAbs_IN}).first;
        }
        if (known->second) n = n * -1;
        (void)I;
        const std::function<V3(V2)> mp = P.map;
        const double sgn = dot3(unit(cross3(du, dv)), n) > 0 ? 1 : -1;
        P.normal = [mp, sgn](V2 d) { const V3 q = mp(d), u = mp(d + V2{1e-6, 0}) - q, v = mp(d + V2{0, 1e-6}) - q; return unit(cross3(u, v)) * sgn; };
    }

    void cap(const FaceInfo& I) {
        if (buriedFace(I)) return;
        Feat& F = feats[I.feat];
        // The cap's height: from a vertex.
        TopExp_Explorer vx(I.face, TopAbs_VERTEX);
        double hc = 0;
        if (vx.More()) hc = F.h(v3(BRep_Tool::Pnt(TopoDS::Vertex(vx.Current()))));
        else { // a disc bounded by one closed circle: its edge's point
            TopExp_Explorer ex(I.face, TopAbs_EDGE); BRepAdaptor_Curve c(TopoDS::Edge(ex.Current())); hc = F.h(v3(c.Value(c.FirstParameter())));
        }
        const Feat* Fp = &F;
        auto map = [Fp, hc](V2 d) { return Fp->at(d, hc); };
        std::vector<const Ent*> circles, lines;
        for (const Ent& E : F.ents) {
            if (E.arc || E.poly) { fail("a cap whose outline has arcs or free curves (" + F.id + "): not yet"); return; }
            (E.circle ? circles : lines).push_back(&E);
        }
        if (circles.size() == 1 && lines.empty()) { circleCap(I, F, *circles[0], map); return; }
        if (circles.empty()) {
            bool slanted = false;
            for (const Ent* E : lines) { const V2 d = E->b - E->a; if (std::abs(d.x) > 1e-9 * len(d) && std::abs(d.y) > 1e-9 * len(d)) slanted = true; }
            if (slanted) polygonCap(I, F, map); else rectCap(I, F, map, hc);
            return;
        }
        fail("a cap mixing lines and circles: not yet");
    }

    // Circle-in-square: a uniform box at half the radius, its corners facing the family angles nearest 45, 135, 225
    // and 315 degrees; each quarter of the circle has as many family points as a box side has divisions.
    void circleCap(const FaceInfo& I, Feat& F, const Ent& E, std::function<V3(V2)> map) {
        if (!on(map(E.c))) { annulusCap(I, F, E, map); return; }
        circleInSquare(I, F.pos[E.id], E.c, rimRadius(I.face, map(E.c), E.r), F.sides, map);
    }
    // A revolve's pole: the interval of curve E from sAxis (on the axis) to sRing, as a disc whose angle is the revolve's
    // and whose radius runs along the curve: a circle in a square, like a cylinder's cap.
    void poleCap(const FaceInfo& I, Feat& F, const Ent& E, double sAxis, double sRing) {
        const Feat* Fp = &F; const Ent Ec = E;
        auto map = [Fp, Ec, sAxis, sRing](V2 d) { const double r = len(d); return Fp->at(Ec.pt(sAxis + (sRing - sAxis) * std::min(r, 1.0)), std::atan2(d.y, d.x)); };
        std::vector<double> ps;
        for (double h : F.heights) ps.push_back(wrapPi(h));
        std::sort(ps.begin(), ps.end());
        const int n = (int)ps.size();
        // A cone's tip: a box rounds its point off (one with an odd side has no node there at all).
        const bool cone = !E.curved() && !E.poly && std::abs(dot3(F.at(E.pt(sRing), 0) - F.at(E.pt(sAxis), 0), F.U)) > tol * 10; // else a flat cap
        if (n == 2 || (cone && n % 2 == 0)) {
            // A fan of n/2 quads meeting at the pole.
            for (int i = 0; i < n; i += 2) {
                double a0 = ps[i], a1 = ps[(i + 1) % n], a2 = ps[(i + 2) % n];
                if (a1 < a0) a1 += 2 * kPi; if (a2 < a1) a2 += 2 * kPi;
                Patch P; P.map = map;
                P.c[0] = {0, 0}; P.c[1] = V2{std::cos(a0), std::sin(a0)}; P.c[2] = V2{std::cos(a1), std::sin(a1)}; P.c[3] = V2{std::cos(a2), std::sin(a2)};
                for (int q = 0; q < 4; ++q) { P.s[q].a = P.c[q]; P.s[q].b = P.c[(q + 1) % 4]; }
                for (int q : {1, 2}) { Side& s = P.s[q]; s.arc = true; s.c = {0, 0}; s.r = 1; s.circleSides = F.sides; s.a0 = q == 1 ? a0 : a1; s.a1 = q == 1 ? a1 : a2; }
                setNormal(P, I);
                const auto inside = P.normal; // the pole itself has no direction: the quad's middle there
                const V2 middle = P.c[2] * 0.5;
                P.normal = [inside, middle](V2 d) { return inside(len(d) < 1e-6 ? middle : d); };
                patches.push_back(P);
            }
            return;
        }
        circleInSquare(I, ps, {0, 0}, 1.0, F.sides, map);
    }
    void circleInSquare(const FaceInfo& I, const std::vector<double> ps, V2 Ec, double Er, int sides, std::function<V3(V2)> map, int bandRows = 1) {
        struct { V2 c; double r; } E{Ec, Er};
        struct { int sides; } F{sides};
        const int n = (int)ps.size();
        // Quarters by count: a box of nx by ny cells (nx + ny = n/2: a rectangle when n/2 is odd), its corners on the
        // points nearest the diagonals; the quarters alternate nx, ny points.
        if (n % 2 || n < 4) { fail("a circle cap with " + std::to_string(n) + " points, an odd count (needs a transition)"); return; }
        const int ca = n / 4, cb = n / 2 - ca;
        const int cnt[4] = {ca, cb, ca, cb};
        auto off = [&](int q) { int o = 0; for (int j = 0; j < q; ++j) o += cnt[j]; return o; };
        int bestS = 0; double bestErr = 1e300;
        for (int s = 0; s < n; ++s) {
            double err = 0;
            for (int q = 0; q < 4; ++q) { double d = 1e300; for (int g = 0; g < 4; ++g) d = std::min(d, std::abs(wrapPi(ps[(s + off(q)) % n] - (kPi / 4 + g * kPi / 2)))); err += d * d; }
            if (err < bestErr - 1e-12) { bestErr = err; bestS = s; }
        }
        // Order the quarters so the first sits nearest 45 degrees, as the box corners below expect.
        int q0 = 0; double bd = 1e300;
        for (int q = 0; q < 4; ++q) { const double d = std::abs(wrapPi(ps[(bestS + off(q)) % n] - kPi / 4)); if (d < bd) { bd = d; q0 = q; } }
        std::array<int, 4> qi, qc;
        for (int q = 0; q < 4; ++q) { qi[q] = (bestS + off((q0 + q) % 4)) % n; qc[q] = cnt[(q0 + q) % 4]; }
        if (std::getenv("ANVIL_LAYOUTDEBUG")) { std::printf("    circle cap: %d points, corners at", n); for (int q = 0; q < 4; ++q) std::printf(" %.1f", ps[qi[q]] * 180 / kPi); std::printf("; all:"); for (double p : ps) std::printf(" %.1f", p * 180 / kPi); std::printf("\n"); }
        const int nx = qc[0], ny = qc[1]; // quarter 0 is the box's top side (along x), quarter 1 its left side
        const double hx = E.r * 0.5 * nx / ((nx + ny) * 0.5), hy = E.r * 0.5 * ny / ((nx + ny) * 0.5);
        // Box corners in the order of the quarters (45, 135, 225, 315 degrees).
        const V2 bc[4] = {E.c + V2{hx, hy}, E.c + V2{-hx, hy}, E.c + V2{-hx, -hy}, E.c + V2{hx, -hy}};
        auto boxPt = [&](int q, int i) { return bc[q] + (bc[(q + 1) % 4] - bc[q]) * ((double)i / qc[q]); }; // quarter q's box side, from corner q
        // Ring: quarter q, interval i: box points i, i+1 and circle points.
        for (int q = 0; q < 4; ++q)
            for (int i = 0; i < qc[q]; ++i) {
                const double t0 = ps[(qi[q] + i) % n], t1 = ps[(qi[q] + i + 1) % n];
                Patch P; P.map = map;
                const V2 o0 = E.c + V2{std::cos(t0), std::sin(t0)} * E.r, o1 = E.c + V2{std::cos(t1), std::sin(t1)} * E.r;
                // bandRows > 1: rows morphing from the box to the circle (each node between its box point and its
                // circle point), so the band's quads stay about as deep as they are wide.
                const V2 b0 = boxPt(q, i), b1 = boxPt(q, i + 1);
                for (int k = 0; k + 1 < bandRows; ++k) {
                    const double s0 = (double)k / bandRows, s1 = (double)(k + 1) / bandRows;
                    Patch R; R.map = map;
                    R.c[0] = b0 + (o0 - b0) * s0; R.c[1] = b1 + (o1 - b1) * s0; R.c[2] = b1 + (o1 - b1) * s1; R.c[3] = b0 + (o0 - b0) * s1;
                    for (int k2 = 0; k2 < 4; ++k2) { R.s[k2].a = R.c[k2]; R.s[k2].b = R.c[(k2 + 1) % 4]; }
                    setNormal(R, I);
                    patches.push_back(R);
                }
                const double sl0 = (double)(bandRows - 1) / bandRows;
                P.c[0] = b0 + (o0 - b0) * sl0; P.c[1] = b1 + (o1 - b1) * sl0; P.c[2] = o1; P.c[3] = o0;
                for (int k = 0; k < 4; ++k) { P.s[k].a = P.c[k]; P.s[k].b = P.c[(k + 1) % 4]; }
                double u1 = t1; if (u1 < t0) u1 += 2 * kPi;
                P.s[2].arc = true; P.s[2].c = E.c; P.s[2].r = E.r; P.s[2].a0 = u1; P.s[2].a1 = t0; P.s[2].circleSides = F.sides;
                setNormal(P, I);
                patches.push_back(P);
            }
        // The box: nx x ny cells.
        for (int i = 0; i < nx; ++i)
            for (int j = 0; j < ny; ++j) {
                auto g = [&](int x, int y) { return bc[2] + V2{2 * hx * x / nx, 2 * hy * y / ny}; };
                Patch P; P.map = map;
                P.c[0] = g(i, j); P.c[1] = g(i + 1, j); P.c[2] = g(i + 1, j + 1); P.c[3] = g(i, j + 1);
                for (int k = 0; k < 4; ++k) { P.s[k].a = P.c[k]; P.s[k].b = P.c[(k + 1) % 4]; }
                setNormal(P, I);
                patches.push_back(P);
            }
    }

    // A circle cap with a concentric circle of another feature inside (a tube's end, a counterbore's floor): a ring,
    // each interval of the outer circle paired with one of the inner, so both need as many points.
    void annulusCap(const FaceInfo& I, Feat& F, const Ent& E, std::function<V3(V2)> map) {
        const Feat* Gp = nullptr; const Ent* Ep = nullptr;
        for (const Feat& G : feats) {
            if (&G == &F || std::abs(std::abs(dot3(G.D, F.D)) - 1) > 1e-7) continue;
            for (const Ent& e : G.ents) {
                if (!e.circle || e.r >= E.r - tol) continue;
                if (len(F.uv(G.at(e.c, 0)) - E.c) > tol * 10) continue;
                if (!on(map(F.uv(G.at(e.c + V2{e.r, 0}, 0)))) || on(map(F.uv(G.at(e.c + V2{e.r * 0.95, 0}, 0))))) continue; // its rim bounds this face
                Gp = &G; Ep = &e;
            }
        }
        if (!Gp) { fail("a circle cap with a hole that isn't a concentric circle: not yet"); return; }
        const Feat& G = *Gp; const Ent& e = *Ep;
        const std::vector<double> ps = F.pos[E.id];
        std::vector<double> qs; // the inner points' angles in F's frame
        for (double a : G.pos.at(e.id)) { const V2 p = F.uv(G.at(e.c + V2{std::cos(a), std::sin(a)} * e.r, 0)); qs.push_back(std::atan2(p.y - E.c.y, p.x - E.c.x)); }
        std::sort(qs.begin(), qs.end());
        const int n = (int)ps.size();
        if ((int)qs.size() != n) { fail("a ring cap with " + std::to_string(n) + " outer and " + std::to_string(qs.size()) + " inner points (needs a transition)"); return; }
        int rot = 0; double best = 1e300;
        for (int s = 0; s < n; ++s) { double err = 0; for (int i = 0; i < n; ++i) { const double d = wrapPi(ps[i] - qs[(i + s) % n]); err += d * d; } if (err < best) { best = err; rot = s; } }
        for (int i = 0; i < n; ++i) {
            double o0 = ps[i], o1 = ps[(i + 1) % n]; if (o1 <= o0) o1 += 2 * kPi;
            double i0 = qs[(i + rot) % n], i1 = qs[(i + 1 + rot) % n]; if (i1 <= i0) i1 += 2 * kPi;
            Patch P; P.map = map;
            P.c[0] = E.c + V2{std::cos(o0), std::sin(o0)} * E.r; P.c[1] = E.c + V2{std::cos(o1), std::sin(o1)} * E.r;
            P.c[2] = E.c + V2{std::cos(i1), std::sin(i1)} * e.r; P.c[3] = E.c + V2{std::cos(i0), std::sin(i0)} * e.r;
            for (int q = 0; q < 4; ++q) { P.s[q].a = P.c[q]; P.s[q].b = P.c[(q + 1) % 4]; }
            Side& so = P.s[0]; so.arc = true; so.c = E.c; so.r = E.r; so.a0 = o0; so.a1 = o1; so.circleSides = F.sides;
            Side& si = P.s[2]; si.arc = true; si.c = E.c; si.r = e.r; si.a0 = i1; si.a1 = i0; si.circleSides = G.sides;
            if (!on(map(coonsMid(P)))) { fail("a ring cap's patch isn't on the part"); return; }
            setNormal(P, I);
            patches.push_back(P);
        }
    }

    // A cap whose outline is a convex polygon with slanted sides (a hex pocket's floor): with an even number of corners,
    // half as many quads round the middle, each over two sides (the modeller's hexagon: three rhombi round a 3-pole).
    void polygonCap(const FaceInfo& I, Feat& F, std::function<V3(V2)> map) {
        std::vector<V2> vs; std::vector<char> used(F.ents.size(), 0);
        vs.push_back(F.ents[0].a); V2 cur = F.ents[0].b; used[0] = 1;
        while (len(cur - vs[0]) > tol * 10) {
            int nx = -1;
            for (size_t k = 0; k < F.ents.size(); ++k) if (!used[k]) {
                if (len(F.ents[k].a - cur) < tol * 10) { nx = (int)k; vs.push_back(cur); cur = F.ents[k].b; break; }
                if (len(F.ents[k].b - cur) < tol * 10) { nx = (int)k; vs.push_back(cur); cur = F.ents[k].a; break; }
            }
            if (nx < 0) { fail("a polygon cap that isn't one closed loop"); return; }
            used[nx] = 1;
        }
        const int n = (int)vs.size();
        if (n % 2) { fail("a polygon cap with an odd number of corners: not yet"); return; }
        V2 c{}; for (V2 v : vs) c = c + v * (1.0 / n);
        if (std::getenv("ANVIL_LAYOUTDEBUG")) { std::printf("    polygon cap of %s:", F.id.c_str()); for (V2 v : vs) std::printf(" (%.2f %.2f)", v.x * 1e3, v.y * 1e3); std::printf("\n"); }
        if (!on(map(c))) { fail("a polygon cap with a hole in it: not yet"); return; }
        for (int i = 0; i < n; i += 2) {
            Patch P; P.map = map;
            P.c[0] = c; P.c[1] = vs[i]; P.c[2] = vs[(i + 1) % n]; P.c[3] = vs[(i + 2) % n];
            for (int q = 0; q < 4; ++q) { P.s[q].a = P.c[q]; P.s[q].b = P.c[(q + 1) % 4]; }
            if (!on(map(coonsMid(P)))) { fail("a polygon cap patch off the face (not convex?)"); return; }
            setNormal(P, I);
            patches.push_back(P);
        }
    }

    // The ring between an outline block's edge (the cap grid's nodes on it) and the outline's nodes, paired in order.
    void profileRing(const FaceInfo& I, const CapBlock& B, std::function<V3(V2)> map, const std::vector<double>& xs, const std::vector<double>& ys) {
        std::vector<V2> O;
        auto inX = [&](double x) { return x > B.blo.x - tol * 10 && x < B.bhi.x + tol * 10; };
        auto inY = [&](double y) { return y > B.blo.y - tol * 10 && y < B.bhi.y + tol * 10; };
        for (double x : xs) if (inX(x) && x < B.bhi.x - tol * 10) O.push_back({x, B.blo.y});
        for (double y : ys) if (inY(y) && y < B.bhi.y - tol * 10) O.push_back({B.bhi.x, y});
        for (auto it = xs.rbegin(); it != xs.rend(); ++it) if (inX(*it) && *it > B.blo.x + tol * 10) O.push_back({*it, B.bhi.y});
        for (auto it = ys.rbegin(); it != ys.rend(); ++it) if (inY(*it) && *it > B.blo.y + tol * 10) O.push_back({B.blo.x, *it});
        const int n = (int)O.size();
        if (n != (int)B.nodes.size()) { fail("an outline block with " + std::to_string(n) + " edge nodes and " + std::to_string(B.nodes.size()) + " outline nodes (needs a transition)"); return; }
        const V2 ctr = (B.blo + B.bhi) * 0.5;
        auto ang = [&](V2 p) { return std::atan2(p.y - ctr.y, p.x - ctr.x); };
        int rot = 0; double bd = 1e300;
        for (int s = 0; s < n; ++s) { double e = 0; for (int k = 0; k < n; ++k) e += std::abs(wrapPi(ang(O[k]) - ang(B.nodes[(k + s) % n]))); if (e < bd) { bd = e; rot = s; } }
        const int sides = feats[B.guest].sides;
        for (int k = 0; k < n; ++k) {
            const int g0 = (k + rot) % n, g1 = (k + 1 + rot) % n;
            Patch P; P.map = map;
            P.c[0] = O[k]; P.c[1] = O[(k + 1) % n]; P.c[2] = B.nodes[g1]; P.c[3] = B.nodes[g0];
            for (int q = 0; q < 4; ++q) { P.s[q].a = P.c[q]; P.s[q].b = P.c[(q + 1) % 4]; }
            if (B.pieceArc[g0]) { // the piece from node g0 to g1, walked back
                Side& s = P.s[2]; const V2 pc = B.pieceC[g0];
                s.arc = true; s.c = pc; s.r = B.pieceR[g0]; s.circleSides = sides;
                s.a0 = std::atan2(B.nodes[g1].y - pc.y, B.nodes[g1].x - pc.x);
                s.a1 = s.a0 + wrapPi(std::atan2(B.nodes[g0].y - pc.y, B.nodes[g0].x - pc.x) - s.a0);
            }
            if (!on(map(coonsMid(P)))) { fail("an outline ring patch off the face"); return; }
            setNormal(P, I);
            patches.push_back(P);
        }
    }

    // A straight profile's cap: the grid of its lines (x from the entities along X, y from those along Y). A cell
    // another feature's circle cuts takes the arc as its side, when that leaves four corners.
    void rectCap(const FaceInfo& I, Feat& F, std::function<V3(V2)> map, double hc) {
        std::vector<double> xs, ys;
        for (const Ent& E : F.ents) {
            const V2 d = E.b - E.a;
            for (double t : F.pos[E.id]) {
                if (!F.spans(E.id, t, hc, hc)) continue; // a line ended in its walls below (or above) this cap
                const V2 p = E.a + d * t;
                if (std::abs(d.y) < 1e-12 + 1e-9 * len(d)) xs.push_back(p.x);
                else if (std::abs(d.x) < 1e-12 + 1e-9 * len(d)) ys.push_back(p.y);
                else { fail("a slanted profile line: not yet"); return; }
            }
        }
        auto uniq = [&](std::vector<double>& v) { std::sort(v.begin(), v.end()); std::vector<double> u; for (double x : v) if (u.empty() || x - u.back() > tol * 10) u.push_back(x); v = u; };
        uniq(xs); uniq(ys);
        if (std::getenv("ANVIL_LAYOUTDEBUG")) { std::printf("    straight cap of %s: x", F.id.c_str()); for (double x : xs) std::printf(" %.2f", x * 1e3); std::printf("  y"); for (double y : ys) std::printf(" %.2f", y * 1e3); std::printf(" mm\n"); }
        // Other features' circles in this plane, which may cut cells.
        struct Circ { V2 c; double r; int sides; std::vector<V2> nodes; };
        std::vector<Circ> cuts;
        for (Feat& G : feats) {
            if (&G == &F || std::abs(std::abs(dot3(G.D, F.D)) - 1) > 1e-7) continue;
            for (const Ent& E : G.ents) if (E.circle) {
                Circ C{F.uv(G.at(E.c, 0)), E.r, G.sides, {}};
                C.r = rimRadius(I.face, map(C.c), E.r); // a blend round its rim moves it
                for (double a : G.pos[E.id]) C.nodes.push_back(C.c + (F.uv(G.at(E.c + V2{std::cos(a), std::sin(a)} * E.r, 0)) - C.c) * (C.r / E.r));
                cuts.push_back(C);
            }
        }
        // Outline blocks whose outline bounds this face.
        std::vector<const CapBlock*> active;
        for (const CapBlock& B : cblocks) {
            if (B.host != I.feat) continue;
            const V2 mid0 = (B.nodes[0] + B.nodes[1]) * 0.5, centre = (B.blo + B.bhi) * 0.5;
            if (on(map(B.nodes[0])) && !on(map(mid0 + (centre - mid0) * 0.05))) active.push_back(&B);
        }
        for (size_t i = 0; i + 1 < xs.size(); ++i)
            for (size_t j = 0; j + 1 < ys.size(); ++j) {
                const V2 c[4] = {{xs[i], ys[j]}, {xs[i + 1], ys[j]}, {xs[i + 1], ys[j + 1]}, {xs[i], ys[j + 1]}};
                const V2 mid = (c[0] + c[2]) * 0.5;
                const CapBlock* inB = nullptr;
                for (const CapBlock* B : active) if (mid.x > B->blo.x && mid.x < B->bhi.x && mid.y > B->blo.y && mid.y < B->bhi.y) inB = B;
                if (inB) {
                    if (std::abs(c[0].x - inB->blo.x) < tol * 10 && std::abs(c[0].y - inB->blo.y) < tol * 10) { profileRing(I, *inB, map, xs, ys); if (failed) return; }
                    continue;
                }
                bool onc[4]; int nOn = 0;
                for (int k = 0; k < 4; ++k) { onc[k] = on(map(c[k])); nOn += onc[k]; }
                if (!rblocks.empty() && revRing(I, map, c)) { if (failed) return; continue; }
                if (nOn == 4) {
                    if (!on(map(mid))) {
                        // A cell holding a whole circle (a hole, a boss's footprint): a ring from its corners to the
                        // circle's points, paired in angle order.
                        const Circ* C = nullptr;
                        for (const Circ& k : cuts) if (k.c.x - k.r > c[0].x - tol && k.c.x + k.r < c[2].x + tol && k.c.y - k.r > c[0].y - tol && k.c.y + k.r < c[2].y + tol && on(map(k.c + V2{k.r, 0})) && !on(map(k.c + V2{k.r * 0.95, 0}))) C = &k; // its rim bounds this face
                        if (!C) continue;
                        if (C->nodes.size() != 4) { fail("a hole in a cap cell whose circle has " + std::to_string(C->nodes.size()) + " points, not the block's four"); return; }
                        auto ang = [&](V2 p) { return std::atan2(p.y - C->c.y, p.x - C->c.x); };
                        std::vector<V2> cs(c, c + 4), ns = C->nodes;
                        std::sort(cs.begin(), cs.end(), [&](V2 x, V2 y) { return ang(x) < ang(y); });
                        std::sort(ns.begin(), ns.end(), [&](V2 x, V2 y) { return ang(x) < ang(y); });
                        int rot = 0; double bd = 1e300;
                        for (int s = 0; s < 4; ++s) { double e = 0; for (int k = 0; k < 4; ++k) e += std::abs(wrapPi(ang(cs[k]) - ang(ns[(k + s) % 4]))); if (e < bd) { bd = e; rot = s; } }
                        for (int k = 0; k < 4; ++k) {
                            const V2 o0 = cs[k], o1 = cs[(k + 1) % 4], i0 = ns[(k + rot) % 4], i1 = ns[(k + 1 + rot) % 4];
                            Patch P; P.map = map;
                            P.c[0] = o0; P.c[1] = o1; P.c[2] = i1; P.c[3] = i0;
                            for (int q = 0; q < 4; ++q) { P.s[q].a = P.c[q]; P.s[q].b = P.c[(q + 1) % 4]; }
                            Side& s = P.s[2];
                            s.arc = true; s.c = C->c; s.r = C->r; s.circleSides = C->sides;
                            s.a0 = ang(i1); s.a1 = ang(i0);
                            if (s.a1 > s.a0) s.a1 -= 2 * kPi; // from i1 back to i0, the short way
                            if (s.a0 - s.a1 > kPi + 1e-9) s.a1 += 2 * kPi;
                            setNormal(P, I);
                            patches.push_back(P);
                        }
                        continue;
                    }
                    Patch P; P.map = map;
                    for (int k = 0; k < 4; ++k) P.c[k] = c[k];
                    for (int k = 0; k < 4; ++k) { P.s[k].a = P.c[k]; P.s[k].b = P.c[(k + 1) % 4]; }
                    setNormal(P, I);
                    patches.push_back(P);
                    continue;
                }
                { // a cell holding none of the face (under another feature that stands on it) is skipped
                    bool any = false; for (int t = 1; t < 4 && !any; ++t) for (int u = 1; u < 4 && !any; ++u) any = on(map(c[0] + V2{(c[1].x - c[0].x) * t / 4, (c[3].y - c[0].y) * u / 4}));
                    if (!any) continue;
                    if (nOn < 2) { if (clippedCell(I, map, c, onc, false, F.sides)) continue; if (failed) return; fail("a cap cell mostly cut away"); return; }
                }
                // A corner a blend rounds off.
                if (nOn == 3 && on(map(mid)) && roundedCell(I, map, c, onc, false, F.sides)) continue;
                // One circle cuts it: walk the cell's outline, keeping corners on the part, crossing the circle twice.
                bool done = false;
                for (const Circ& C : cuts) {
                    std::vector<V2> poly; std::vector<int> kind; // 0 corner, 1 on the circle
                    for (int k = 0; k < 4 && true; ++k) {
                        const V2 p = c[k], q = c[(k + 1) % 4];
                        const bool inP = len(p - C.c) < C.r - tol * 10;
                        if (!inP) { poly.push_back(p); kind.push_back(std::abs(len(p - C.c) - C.r) < tol * 10 ? 1 : 0); }
                        // Crossings of the side with the circle, strictly inside it.
                        const V2 d = q - p; const double A = d.x * d.x + d.y * d.y, B = 2 * ((p.x - C.c.x) * d.x + (p.y - C.c.y) * d.y), Cc = len(p - C.c) * len(p - C.c) - C.r * C.r;
                        const double disc = B * B - 4 * A * Cc;
                        if (disc > 0) for (double sgn : {-1.0, 1.0}) { const double t = (-B + sgn * std::sqrt(disc)) / (2 * A); if (t > 1e-9 && t < 1 - 1e-9) { poly.push_back(p + d * t); kind.push_back(1); } }
                    }
                    // Merge points that coincide, then it must be four points with exactly two on the circle, adjacent.
                    std::vector<V2> pp; std::vector<int> kk;
                    for (size_t k = 0; k < poly.size(); ++k) { if (!pp.empty() && len(pp.back() - poly[k]) < tol * 10) { kk.back() |= kind[k]; continue; } pp.push_back(poly[k]); kk.push_back(kind[k]); }
                    if (pp.size() > 1 && len(pp.front() - pp.back()) < tol * 10) { kk.front() |= kk.back(); pp.pop_back(); kk.pop_back(); }
                    if (pp.size() != 4) continue;
                    int onCircle = 0; for (int v : kk) onCircle += v;
                    if (onCircle != 2) continue;
                    int k0 = -1; for (int k = 0; k < 4; ++k) if (kk[k] && kk[(k + 1) % 4]) k0 = k;
                    if (k0 < 0) continue;
                    // Corners from the one after the arc, so the arc is side 3 (from corner 3 to corner 0).
                    Patch P; P.map = map;
                    for (int k = 0; k < 4; ++k) P.c[k] = pp[(k0 + 1 + k) % 4];
                    for (int k = 0; k < 4; ++k) { P.s[k].a = P.c[k]; P.s[k].b = P.c[(k + 1) % 4]; }
                    Side& s = P.s[3];
                    s.arc = true; s.c = C.c; s.r = C.r; s.circleSides = C.sides;
                    s.a0 = std::atan2(s.a.y - C.c.y, s.a.x - C.c.x); s.a1 = std::atan2(s.b.y - C.c.y, s.b.x - C.c.x);
                    if (std::abs(s.a1 - s.a0) > kPi) s.a1 += s.a1 < s.a0 ? 2 * kPi : -2 * kPi; // the short way
                    if (!on(map(coonsMid(P)))) continue;
                    setNormal(P, I);
                    patches.push_back(P);
                    done = true;
                    break;
                }
                if (!done && clippedCell(I, map, c, onc, false, F.sides)) done = true;
                if (!done) {
                    if (std::getenv("ANVIL_LAYOUTDEBUG")) std::printf("    cut cap cell %.2f %.2f .. %.2f %.2f mm, corners on %d%d%d%d\n", c[0].x * 1e3, c[0].y * 1e3, c[2].x * 1e3, c[2].y * 1e3, onc[0], onc[1], onc[2], onc[3]);
                    fail("a cap cell cut by something other than one circle: not yet"); return;
                }
            }
        (void)hc;
    }
    V2 sidePt(const Side& s, double t) const {
        if (s.fn) return t <= 0 ? s.a : t >= 1 ? s.b : s.fn(t);
        if (!s.arc || s.r <= 0) return s.a + (s.b - s.a) * t;
        const double ang = s.a0 + (s.a1 - s.a0) * t; return s.c + V2{std::cos(ang), std::sin(ang)} * s.r;
    }
    V2 coonsMid(const Patch& P) const {
        const V2 B = sidePt(P.s[0], 0.5), R = sidePt(P.s[1], 0.5), T = sidePt(P.s[2], 0.5), L = sidePt(P.s[3], 0.5);
        return (B + R + T + L) * 0.5 - (P.c[0] + P.c[1] + P.c[2] + P.c[3]) * 0.25;
    }

    // --- counts and mesh ---
    std::string sideKey(const Patch& P, int k) const {
        const V3 a = P.in3d ? P.s3[k](0) : P.map(P.s[k].a), b = P.in3d ? P.s3[k](1) : P.map(P.s[k].b), m = P.in3d ? P.s3[k](0.5) : P.map(sidePt(P.s[k], 0.5));
        auto r = [&](V3 p) { char t[96]; std::snprintf(t, sizeof t, "%lld,%lld,%lld", std::llround(p.x / (tol * 100)), std::llround(p.y / (tol * 100)), std::llround(p.z / (tol * 100))); return std::string(t); };
        std::string x = r(a), y = r(b); if (y < x) std::swap(x, y);
        return x + "|" + y + "|" + r(m);
    }
    double sideTarget(const Patch& P, int k) const {
        const Side& s = P.s[k];
        if (s.fn || s.target > 0) return std::max(1.0, s.target);
        if (s.perUnit > 0) return std::max(1.0, std::abs(s.b.x - s.a.x) * s.perUnit);
        if (!s.arc) return 1;
        double ang = s.r > 0 ? std::abs(s.a1 - s.a0) : std::abs(s.b.x - s.a.x); // wall arcs: their angle is the domain's x
        return std::max(1.0, ang * s.circleSides / (2 * kPi));
    }

    GameMesh mesh() {
        GameMesh m;
        std::map<std::string, int> id; std::vector<int> par;
        auto get = [&](const std::string& k) { auto it = id.find(k); if (it != id.end()) return it->second; const int n = (int)par.size(); id[k] = n; par.push_back(n); return n; };
        std::function<int(int)> root = [&](int a) { while (par[a] != a) a = par[a] = par[par[a]]; return a; };
        std::vector<std::array<int, 4>> keys;
        for (const Patch& P : patches) { std::array<int, 4> ks; for (int k = 0; k < 4; ++k) ks[k] = get(sideKey(P, k)); keys.push_back(ks); }
        for (const auto& ks : keys) for (int k = 0; k < 2; ++k) { const int a = root(ks[k]), b = root(ks[k + 2]); if (a != b) par[a] = b; }
        if (const char* q = std::getenv("ANVIL_SIDEDEBUG")) { // sides with an end near the point "x,y,z" in mm
            double x, y, z; if (std::sscanf(q, "%lf,%lf,%lf", &x, &y, &z) == 3) {
                const V3 p{x * 1e-3, y * 1e-3, z * 1e-3};
                for (size_t i = 0; i < patches.size(); ++i) for (int k = 0; k < 4; ++k) {
                    const Patch& P = patches[i];
                    const V3 a = P.in3d ? P.s3[k](0) : P.map(P.s[k].a), b = P.in3d ? P.s3[k](1) : P.map(P.s[k].b);
                    if (len3(a - p) < 2e-5 || len3(b - p) < 2e-5) std::printf("    patch %zu side %d (%s): %s\n", i, k, P.in3d ? "3d" : "domain", sideKey(P, k).c_str());
                }
            }
        }
        std::map<int, double> want;
        for (size_t p = 0; p < patches.size(); ++p) for (int k = 0; k < 4; ++k) { double& w = want[root(keys[p][k])]; w = std::max(w, sideTarget(patches[p], k)); }
        rep.patches = (int)patches.size(); rep.chords = (int)want.size();
        std::vector<size_t> polyPatchOf;
        std::vector<int> vertFace;
        size_t owner = 0;
        for (size_t p = 0; p < patches.size(); ++p) {
            if (cancel && *cancel) return GameMesh{};
            const Patch& P = patches[p];
            while (owner + 1 < patchFace.size() && patchFace[owner + 1].first <= p) ++owner;
            const int face = patchFace[owner].second;
            const int nu = std::max(1, (int)std::lround(want[root(keys[p][0])])), nv = std::max(1, (int)std::lround(want[root(keys[p][1])]));
            if (std::getenv("ANVIL_LAYOUTDEBUG") && (P.s[0].fn || P.s[2].fn) && nu != 1) std::printf("    curve patch %zu: %d x %d, targets %.2f %.2f %.2f %.2f\n", p, nu, nv, sideTarget(P, 0), sideTarget(P, 1), sideTarget(P, 2), sideTarget(P, 3));
            const uint32_t base = (uint32_t)m.verts.size();
            if (P.in3d) {
                auto side3 = [&](int k, int n) { std::vector<V3> o; for (int i = 0; i <= n; ++i) o.push_back(P.s3[k]((double)i / n)); return o; };
                const std::vector<V3> b = side3(0, nu), r = side3(1, nv), t = side3(2, nu), l = side3(3, nv);
                for (int j = 0; j <= nv; ++j)
                    for (int i = 0; i <= nu; ++i) {
                        V3 q;
                        if (j == 0) q = b[i]; else if (i == nu) q = r[j]; else if (j == nv) q = t[nu - i]; else if (i == 0) q = l[nv - j];
                        else {
                            const double u = (double)i / nu, v = (double)j / nv;
                            q = P.proj(b[i] * (1 - v) + t[nu - i] * v + l[nv - j] * (1 - u) + r[j] * u - (b[0] * ((1 - u) * (1 - v)) + b[nu] * (u * (1 - v)) + r[nv] * (u * v) + t[nu] * ((1 - u) * v)));
                        }
                        const V3 n = P.normal3(q);
                        Vert vx{}; vx.p[0] = q.x; vx.p[1] = q.y; vx.p[2] = q.z; vx.n[0] = n.x; vx.n[1] = n.y; vx.n[2] = n.z;
                        m.verts.push_back(vx);
                    }
            } else {
            auto side = [&](int k, int n) { std::vector<V2> o; for (int i = 0; i <= n; ++i) o.push_back(sidePt(P.s[k], (double)i / n)); return o; };
            const std::vector<V2> b = side(0, nu), r = side(1, nv), t = side(2, nu), l = side(3, nv);
            auto at = [&](int i, int j) {
                if (j == 0) return b[i]; if (i == nu) return r[j]; if (j == nv) return t[nu - i]; if (i == 0) return l[nv - j];
                const double u = (double)i / nu, v = (double)j / nv;
                return b[i] * (1 - v) + t[nu - i] * v + l[nv - j] * (1 - u) + r[j] * u - (b[0] * ((1 - u) * (1 - v)) + b[nu] * (u * (1 - v)) + r[nv] * (u * v) + t[nu] * ((1 - u) * v));
            };
            for (int j = 0; j <= nv; ++j)
                for (int i = 0; i <= nu; ++i) {
                    const V2 d = at(i, j); const V3 q = P.map(d), n = P.normal(d);
                    Vert v{}; v.p[0] = q.x; v.p[1] = q.y; v.p[2] = q.z; v.n[0] = n.x; v.n[1] = n.y; v.n[2] = n.z;
                    m.verts.push_back(v);
                }
            }
            for (int j = 0; j < nv; ++j)
                for (int i = 0; i < nu; ++i) {
                    Poly poly;
                    poly.v = {base + (uint32_t)(j * (nu + 1) + i), base + (uint32_t)(j * (nu + 1) + i + 1), base + (uint32_t)((j + 1) * (nu + 1) + i + 1), base + (uint32_t)((j + 1) * (nu + 1) + i)};
                    V3 nw{}, ns{};
                    for (int k = 0; k < 4; ++k) { const Vert& A = m.verts[poly.v[k]]; const Vert& B = m.verts[poly.v[(k + 1) % 4]]; nw = nw + cross3({A.p[0], A.p[1], A.p[2]}, {B.p[0], B.p[1], B.p[2]}); ns = ns + V3{A.n[0], A.n[1], A.n[2]}; }
                    if (dot3(nw, ns) < 0) std::reverse(poly.v.begin(), poly.v.end());
                    poly.n = 4; poly.face = face;
                    m.polys.push_back(poly); polyPatchOf.push_back(p);
                    m.idx.insert(m.idx.end(), {poly.v[0], poly.v[1], poly.v[2], poly.v[0], poly.v[2], poly.v[3]});
                    m.triFace.insert(m.triFace.end(), {face, face}); m.triIsland.insert(m.triIsland.end(), {-1, -1}); m.triCell.insert(m.triCell.end(), {-1, -1});
                }
            vertFace.resize(m.verts.size(), face);
        }
        if (std::getenv("ANVIL_OPENDEBUG")) { // open edges per face (welded at a micrometre, as stats4 does)
            std::map<std::array<long long, 3>, int> weld; std::vector<int> wi(m.verts.size());
            for (size_t i = 0; i < m.verts.size(); ++i) { const std::array<long long, 3> k{std::llround(m.verts[i].p[0] * 1e6), std::llround(m.verts[i].p[1] * 1e6), std::llround(m.verts[i].p[2] * 1e6)}; auto it = weld.find(k); wi[i] = it == weld.end() ? (weld[k] = (int)weld.size()) : it->second; }
            std::map<std::pair<int, int>, std::vector<size_t>> es;
            for (size_t q = 0; q < m.polys.size(); ++q) for (int k = 0; k < 4; ++k) { int a = wi[m.polys[q].v[k]], c = wi[m.polys[q].v[(k + 1) % 4]]; if (a > c) std::swap(a, c); if (a != c) es[{a, c}].push_back(q); }
            auto ownerOf = [&](size_t q) { const size_t p = polyPatchOf[q]; std::string who = "?"; for (auto& [st, r] : patchOwner) if (st <= p) who = r; return who; };
            std::map<int, std::set<std::string>> vf; // faces at each welded vertex
            for (size_t q = 0; q < m.polys.size(); ++q) for (int k = 0; k < 4; ++k) vf[wi[m.polys[q].v[k]]].insert(ownerOf(q));
            std::map<std::string, int> per;
            for (auto& [e, qs] : es) if (qs.size() != 2) for (size_t q : qs) {
                const std::string who = ownerOf(q); std::string oth;
                for (int v : {e.first, e.second}) for (const std::string& s : vf[v]) if (s != who && oth.find(s) == std::string::npos) oth += (oth.empty() ? "" : ", ") + s;
                const int c = ++per[who + "  ~  " + (oth.empty() ? "nothing" : oth) + " (" + std::to_string(qs.size()) + " uses)"];
                if (c <= 3 && std::getenv("ANVIL_OPENDEBUG")[0] == '2') { const Vert& A = m.verts[0]; (void)A;
                    for (auto& [k, i] : weld) if (i == e.first || i == e.second) std::printf("      %s: (%.2f %.2f %.2f)\n", who.c_str(), k[0] * 1e-3, k[1] * 1e-3, k[2] * 1e-3); }
            }
            for (auto& [w, c] : per) std::printf("    open: %s: %d\n", w.c_str(), c);
        }
        { // One vertex where a face's patches meet (welded at a micrometre, as stats4 and the FBX writer do), with the normals
          // averaged: unwelded, every patch border showed as a crease in the viewport. Faces keep their own (unwrapLayoutMesh).
            std::map<std::array<long long, 4>, uint32_t> weld; std::vector<uint32_t> wi(m.verts.size());
            std::vector<Vert> wv; std::vector<V3> ns; double worst = 1;
            for (size_t i = 0; i < m.verts.size(); ++i) {
                const Vert& v = m.verts[i];
                const std::array<long long, 4> k{std::llround(v.p[0] * 1e6), std::llround(v.p[1] * 1e6), std::llround(v.p[2] * 1e6), vertFace[i]};
                const V3 n{v.n[0], v.n[1], v.n[2]};
                auto it = weld.find(k);
                if (it == weld.end()) { wi[i] = weld[k] = (uint32_t)wv.size(); wv.push_back(v); ns.push_back(n); }
                else { wi[i] = it->second; worst = std::min(worst, dot3(unit(ns[wi[i]]), n)); ns[wi[i]] = ns[wi[i]] + n; }
            }
            for (size_t i = 0; i < wv.size(); ++i) { const V3 n = unit(ns[i]); wv[i].n[0] = n.x; wv[i].n[1] = n.y; wv[i].n[2] = n.z; }
            if (std::getenv("ANVIL_LAYOUTDEBUG")) std::printf("    welded %zu verts to %zu, worst normal disagreement %.2f deg\n", m.verts.size(), wv.size(), std::acos(std::clamp(worst, -1.0, 1.0)) * 180 / kPi);
            m.verts = std::move(wv);
            for (Poly& p : m.polys) for (int k = 0; k < p.n; ++k) p.v[k] = wi[p.v[k]];
            for (uint32_t& x : m.idx) x = wi[x];
        }
        m.pxPerMeter = part.pxPerMeter;
        m.ok = true;
        return m;
    }
};

void stats4(const GameMesh& m, LayoutReport& rep) {
    std::map<std::array<long long, 3>, int> weld;
    std::vector<int> map(m.verts.size());
    for (size_t i = 0; i < m.verts.size(); ++i) {
        const std::array<long long, 3> k{std::llround(m.verts[i].p[0] * 1e6), std::llround(m.verts[i].p[1] * 1e6), std::llround(m.verts[i].p[2] * 1e6)};
        auto it = weld.find(k); map[i] = it == weld.end() ? (weld[k] = (int)weld.size()) : it->second;
    }
    std::map<std::pair<int, int>, int> edges;
    for (const Poly& p : m.polys) for (int k = 0; k < p.n; ++k) { int a = map[p.v[k]], b = map[p.v[(k + 1) % p.n]]; if (a > b) std::swap(a, b); if (a != b) edges[{a, b}]++; }
    std::vector<int> val(weld.size(), 0);
    std::vector<V3> wp(weld.size()); for (auto& [k, i] : weld) wp[i] = {k[0] * 1e-3, k[1] * 1e-3, k[2] * 1e-3};
    for (auto& [e, n] : edges) {
        if (n != 2) { rep.openEdges++; if (std::getenv("ANVIL_LAYOUTDEBUG") && rep.openEdges <= 8) std::printf("    open edge (%d uses): (%.3f %.3f %.3f) - (%.3f %.3f %.3f) mm\n", n, wp[e.first].x, wp[e.first].y, wp[e.first].z, wp[e.second].x, wp[e.second].y, wp[e.second].z); }
        val[e.first]++; val[e.second]++;
    }
    int sum = 0; for (int v : val) { rep.valence[v]++; rep.poleSum += std::abs(4 - v); sum += 4 - v; }
    rep.poleNeed = std::abs(sum); rep.quads = (int)m.polys.size(); rep.verts = (int)weld.size();
}

} // namespace

GameMesh featureLayoutMesh(const Part& part, const Build& build, LayoutReport& report, const std::atomic<bool>* cancel) {
    struct Clear { Clear() { Builder::clearSurfaces(); } ~Clear() { Builder::clearSurfaces(); } } clear; // what the last one kept
    report = LayoutReport{};
    if (!build.ok) { report.why = "the part didn't build"; return {}; }
    Builder b(part, build, report);
    b.cancel = cancel;
    auto lapAt = std::chrono::steady_clock::now();
    auto lap = [&](const char* what) {
        const auto now = std::chrono::steady_clock::now();
        if (std::getenv("ANVIL_LAYOUTTIME")) std::printf("    %-12s %6.0f ms\n", what, std::chrono::duration<double, std::milli>(now - lapAt).count());
        lapAt = now;
    };
    if (!b.read()) { report.why = b.why; return {}; }
    b.reaxisBalls();
    lap("read");
    b.ballGrids();
    lap("ball grids");
    b.junctions();
    b.revBlockLines();
    b.syncCopies();
    auto dumpLines = [&](const char* when) {
        if (!std::getenv("ANVIL_LAYOUTDEBUG")) return;
        std::printf("    lines %s:", when);
        for (const Feat& F : b.feats) { size_t n = F.heights.size(); for (const auto& [k, v] : F.pos) n += v.size(); if (n > 60) { std::printf(" %s=%zu(h%zu", F.id.c_str(), n, F.heights.size()); for (const auto& [k, v] : F.pos) if (v.size() > 30) std::printf(" e%d:%zu", k, v.size()); std::printf(")"); } }
        std::printf("\n");
        if (std::atoi(std::getenv("ANVIL_LAYOUTDEBUG")) == 3) // every family, in mm (degrees for a revolve's angle)
            for (const Feat& F : b.feats) {
                const double hs = F.rev ? 180 / kPi : 1e3;
                std::printf("      %s heights:", F.id.c_str()); for (double h : F.heights) std::printf(" %.2f", h * hs); std::printf("\n");
                for (const auto& [k, v] : F.pos) { const Ent* E = F.ent(k); const double ps = E && (E->circle || E->arc) ? 180 / kPi : 1e3; std::printf("        e%d:", k); for (double p : v) std::printf(" %.2f", p * ps); std::printf("\n"); }
            }
        std::fflush(stdout);
    };
    dumpLines("after junctions");
    for (int pass = 0; pass < 30; ++pass) {
        const size_t before = b.lineCount();
        b.carry();
        b.spreadStraight();
        b.syncCopies();
        const size_t after = b.lineCount();
        if (std::getenv("ANVIL_LAYOUTDEBUG")) { std::printf("    carry pass %d: %zu lines\n", pass, after); std::fflush(stdout); dumpLines("after the pass"); }
        if (after > 4 * before + 2000) { report.why = "lines carried from face to face keep multiplying (" + std::to_string(after) + "): features whose lines don't line up"; return {}; }
        if (after == before) break;
    }
    b.finishRevBlocks();
    b.endThinStrips();
    b.buriedLines();
    lap("lines");
    if (std::getenv("ANVIL_LAYOUTDEBUG")) { std::printf("    faces...\n"); std::fflush(stdout); }
    if (const char* q = std::getenv("ANVIL_FACEDEBUG")) // the kernel edges of the faces whose name holds this text, in mm
        for (const FaceInfo& I : b.faces) {
            if (I.root.find(q) == std::string::npos) continue;
            std::printf("    face %s:\n", I.root.c_str());
            for (TopExp_Explorer ex(I.face, TopAbs_EDGE); ex.More(); ex.Next()) {
                const TopoDS_Edge e = TopoDS::Edge(ex.Current()); if (BRep_Tool::Degenerated(e)) continue;
                TopoDS_Vertex va, vb; TopExp::Vertices(e, va, vb); const gp_Pnt a = BRep_Tool::Pnt(va), c = BRep_Tool::Pnt(vb);
                double f, l; const Handle(Geom_Curve) gc = BRep_Tool::Curve(e, f, l); const gp_Pnt m = gc.IsNull() ? a : gc->Value((f + l) / 2);
                std::printf("      edge (%.2f %.2f %.2f) - (%.2f %.2f %.2f) mid (%.2f %.2f %.2f) %s\n", a.X() * 1e3, a.Y() * 1e3, a.Z() * 1e3, c.X() * 1e3, c.Y() * 1e3, c.Z() * 1e3, m.X() * 1e3, m.Y() * 1e3, m.Z() * 1e3, gc.IsNull() ? "" : gc->DynamicType()->Name());
            }
        }
    // ANVIL_LAYOUTALL: lay out every face it can, list each one that fails, and keep the rest (to see all that's left).
    const bool all = std::getenv("ANVIL_LAYOUTALL") != nullptr;
    int failedFaces = 0;
    // Edges split at their middle are found while laying out; lay out again until no more are found.
    for (int pass = 0; pass < 8; ++pass) {
        b.patches.clear(); b.patchOwner.clear(); b.patchFace.clear(); b.splitGrew = false; failedFaces = 0; b.failed = false; b.why.clear();
        for (const FaceInfo& I : b.faces) {
            if (b.failed && !all) break;
            b.cur = &I.face;
            b.patchOwner.push_back({b.patches.size(), I.root});
            int at = -1;
            for (size_t k = 0; k < build.faces.size() && at < 0; ++k) if (build.faces[k].face.IsSame(I.face)) at = (int)k;
            for (size_t k = 0; k < build.faces.size() && at < 0; ++k) if (build.faces[k].root == I.root) at = (int)k;
            b.patchFace.push_back({b.patches.size(), std::max(at, 0)});
            if (I.blend) { if (I.corner) { if (!b.newAsStrip(I)) b.cornerBlend(I); } else b.blendStrip(I); } else if (I.wall) b.wall(I); else b.cap(I);
            if (std::getenv("ANVIL_LAYOUTTIME")) lap((std::to_string(pass) + " " + I.root).c_str());
            if (all && b.failed) { if (!b.splitGrew || pass == 7) std::printf("    FACE %s: %s\n", I.root.c_str(), b.why.c_str()); b.failed = false; b.why.clear(); ++failedFaces; }
        }
        if (!b.splitGrew) break;
    }
    b.cur = nullptr;
    if (b.failed) { report.why = b.why; return {}; }
    if (failedFaces) std::printf("    %d faces failed\n", failedFaces);
    GameMesh m = b.mesh();
    if (cancel && *cancel) { report.why = "cancelled"; return {}; }
    lap("mesh");
    stats4(m, report);
    report.ok = report.openEdges == 0;
    if (!report.ok) report.why = std::to_string(report.openEdges) + " edges not shared by two quads";
    if (!unwrapLayoutMesh(build, m) && report.ok) { report.ok = false; report.why = "its UVs couldn't be made"; }
    lap("uvs");
    return m;
}

} // namespace anvil
