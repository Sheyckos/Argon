// Assemblies: components placed from other part files, held together by mates, and parts edited in their assembly.
// See Docs/Design.md, "Assemblies".
#include "detail.h"
#include "model.h"

#include <BRepAdaptor_Surface.hxx>
#include <BRepBndLib.hxx>
#include <BRepBuilderAPI_Copy.hxx>
#include <BRepBuilderAPI_Transform.hxx>
#include <BRep_Builder.hxx>
#include <Bnd_Box.hxx>
#include <Standard_Failure.hxx>
#include <TopExp.hxx>
#include <TopExp_Explorer.hxx>
#include <TopTools_IndexedMapOfShape.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Compound.hxx>
#include <gp_Ax1.hxx>
#include <gp_Trsf.hxx>
#include <math_Jacobi.hxx>

#include <algorithm>
#include <array>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <memory>
#include <mutex>
#include <set>
#include <sstream>

namespace anvil {
namespace {
const double kPi = 3.14159265358979323846;

// How deep builds nest: an assembly builds its parts, a part edited in context builds its assembly. Inside a
// context build, parts are built without their own context, which would come back round to the same assembly.
thread_local int t_depth = 0, t_noContext = 0;

bool readText(const std::string& path, std::string& out) {
    std::ifstream in(std::filesystem::path(path), std::ios::binary);
    if (!in) return false;
    std::ostringstream s;
    s << in.rdbuf();
    out = s.str();
    return true;
}

struct LoadedPart { Part part; Build build; };
// Built parts by file and contents, so an assembly's rebuild only rebuilds the parts whose files changed.
std::shared_ptr<const LoadedPart> loadPart(const std::string& path, bool withContext, std::string& error) {
    static std::mutex lock;
    static std::map<std::string, std::shared_ptr<const LoadedPart>> cache;
    std::string text;
    if (!readText(path, text)) { error = "can't read " + path; return nullptr; }
    const std::string key = path + (withContext ? "|ctx\n" : "|\n") + text;
    {
        std::lock_guard<std::mutex> hold(lock);
        if (auto it = cache.find(key); it != cache.end()) return it->second;
    }
    auto made = std::make_shared<LoadedPart>();
    std::string why;
    if (!parseProject(text, made->part, &why)) { error = path + ": " + why; return nullptr; }
    made->part.folder = std::filesystem::path(path).parent_path().string();
    if (t_depth > 6) { error = "components nest too deep: is a part inside itself?"; return nullptr; }
    ++t_depth;
    if (!withContext) ++t_noContext;
    made->build = rebuild(made->part);
    if (!withContext) --t_noContext;
    --t_depth;
    if (!made->build.ok) { error = path + ": " + made->build.error; return nullptr; }
    // A part edited in context depends on other files too, so it's only kept while nothing else could have changed.
    if (made->part.contextFile.empty() || !withContext) {
        std::lock_guard<std::mutex> hold(lock);
        if (cache.size() > 64) cache.clear();
        cache[key] = made;
    }
    return made;
}

// The same part built for the game mesh: without what it leaves out of it (gameMeshPart), if it leaves anything out.
// When that can't be built, the whole part, and `error` says why.
std::shared_ptr<const LoadedPart> loadGamePart(const std::string& path, bool withContext, std::string& error) {
    auto whole = loadPart(path, withContext, error);
    if (!whole || !partLeavesOut(whole->part)) return whole;
    static std::mutex lock;
    static std::map<const LoadedPart*, std::pair<std::shared_ptr<const LoadedPart>, std::shared_ptr<const LoadedPart>>> cache; // holds the whole one too, so its address stays its own
    {
        std::lock_guard<std::mutex> hold(lock);
        if (auto it = cache.find(whole.get()); it != cache.end()) return it->second.second;
    }
    auto made = std::make_shared<LoadedPart>();
    made->part = gameMeshPart(whole->build);
    ++t_depth;
    if (!withContext) ++t_noContext;
    made->build = rebuild(made->part);
    if (!withContext) --t_noContext;
    --t_depth;
    if (!made->build.ok || made->build.shape.IsNull()) {
        error = std::filesystem::path(path).filename().string() + " can't be built without what it leaves out of the game mesh" + (made->build.error.empty() ? "" : " (" + made->build.error + ")") + ", so it's whole there.";
        return whole;
    }
    std::lock_guard<std::mutex> hold(lock);
    if (cache.size() > 64) cache.clear();
    cache[whole.get()] = {whole, made};
    return made;
}

// A shape's faces with the side each one shows there. What ModifiedShape gives for a face may have lost that, and the
// face would then be meshed facing into its solid.
struct FacesOf {
    TopTools_IndexedMapOfShape faces;
    explicit FacesOf(const TopoDS_Shape& shape) { TopExp::MapShapes(shape, TopAbs_FACE, faces); }
    TopoDS_Face as(const TopoDS_Shape& face) const { const int k = faces.FindIndex(face); return TopoDS::Face(k ? faces.FindKey(k) : face); }
};

gp_Trsf placementOf(const Feature& f, double s) {
    gp_Trsf rx, ry, rz, t;
    rx.SetRotation(gp_Ax1(gp_Pnt(0, 0, 0), gp_Dir(1, 0, 0)), f.a * kPi / 180);
    ry.SetRotation(gp_Ax1(gp_Pnt(0, 0, 0), gp_Dir(0, 1, 0)), f.b * kPi / 180);
    rz.SetRotation(gp_Ax1(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1)), f.c * kPi / 180);
    t.SetTranslation(gp_Vec(f.x * s, f.y * s, f.z * s));
    return t * rz * ry * rx; // X turn first, then Y, then Z, then the move
}

// What a mate holds of a face: a plane (point, normal out of the solid), an axis (point, direction) or a point.
struct MateGeom { enum { Plane, Axis, Point } type = Plane; gp_Pnt p; gp_Dir n; gp_Pnt mid; }; // mid: the middle of the face, on the axis for a round one
bool mateGeom(const TopoDS_Face& face, MateGeom& g) {
    BRepAdaptor_Surface s(face);
    const double v = (s.FirstVParameter() + s.LastVParameter()) / 2;
    switch (s.GetType()) {
    case GeomAbs_Plane: {
        g.type = MateGeom::Plane;
        g.p = s.Plane().Location();
        g.n = s.Plane().Axis().Direction();
        if (face.Orientation() == TopAbs_REVERSED) g.n.Reverse();
        // A point on the face itself, so "coincident" is about where the face is, not where its plane's origin happens to be.
        g.p = s.Value((s.FirstUParameter() + s.LastUParameter()) / 2, v);
        g.mid = g.p;
        return true;
    }
    case GeomAbs_Cylinder: g.type = MateGeom::Axis; g.p = s.Cylinder().Location(); g.n = s.Cylinder().Axis().Direction(); g.mid = g.p.Translated(gp_Vec(g.n) * v); return true;
    case GeomAbs_Cone: g.type = MateGeom::Axis; g.p = s.Cone().Location(); g.n = s.Cone().Axis().Direction(); g.mid = g.p.Translated(gp_Vec(g.n) * (v * std::cos(s.Cone().SemiAngle()))); return true;
    case GeomAbs_Torus: g.type = MateGeom::Axis; g.p = s.Torus().Location(); g.n = s.Torus().Axis().Direction(); g.mid = g.p; return true;
    case GeomAbs_Sphere: g.type = MateGeom::Point; g.p = s.Sphere().Location(); g.n = gp_Dir(0, 0, 1); g.mid = g.p; return true;
    default: return false;
    }
}
MateGeom moved(const MateGeom& g, const gp_Trsf& t) { MateGeom m = g; m.p = g.p.Transformed(t); m.mid = g.mid.Transformed(t); m.n = g.n.Transformed(t); return m; }

gp_XYZ perpendicular(const gp_XYZ& v, const gp_XYZ& axis) { return v - axis * v.Dot(axis); }

// The mate's errors, each zero when it holds: lengths in meters, directions as unit vectors.
void mateResiduals(const Feature& m, const MateGeom& a, const MateGeom& b, double s, std::vector<double>& r) {
    const gp_XYZ na = a.n.XYZ(), nb = b.n.XYZ(), d = b.p.XYZ() - a.p.XYZ();
    auto push3 = [&](const gp_XYZ& v) { r.push_back(v.X()); r.push_back(v.Y()); r.push_back(v.Z()); };
    const double value = m.c * s;
    const bool planes = a.type == MateGeom::Plane && b.type == MateGeom::Plane, axes = a.type == MateGeom::Axis && b.type == MateGeom::Axis;
    switch (m.mateType) {
    case Feature::kMateCoincident:
    case Feature::kMateDistance: {
        const double gap = m.mateType == Feature::kMateDistance ? value : 0;
        if (planes) { // facing each other, or the same way with flipNormal
            push3(m.flipNormal ? na - nb : na + nb);
            r.push_back(d.Dot(na) - gap);
        } else if (axes) {
            push3(na.Crossed(nb));
            if (m.mateType == Feature::kMateDistance) r.push_back(perpendicular(d, na).Modulus() - gap);
            else push3(perpendicular(d, na));
        } else if (a.type == MateGeom::Plane || b.type == MateGeom::Plane) {
            const MateGeom& pl = a.type == MateGeom::Plane ? a : b;
            const MateGeom& o = a.type == MateGeom::Plane ? b : a;
            if (o.type == MateGeom::Axis) r.push_back(o.n.XYZ().Dot(pl.n.XYZ())); // the axis lies in the plane
            r.push_back((o.p.XYZ() - pl.p.XYZ()).Dot(pl.n.XYZ()) - gap);
        } else if (a.type == MateGeom::Axis || b.type == MateGeom::Axis) {
            const MateGeom& ax = a.type == MateGeom::Axis ? a : b;
            const MateGeom& o = a.type == MateGeom::Axis ? b : a;
            push3(perpendicular(o.p.XYZ() - ax.p.XYZ(), ax.n.XYZ()));
        } else push3(d);
        break;
    }
    case Feature::kMateParallel: push3(na.Crossed(nb)); break;
    case Feature::kMatePerpendicular: r.push_back(na.Dot(nb)); break;
    case Feature::kMateAngle: r.push_back(na.Dot(nb) - std::cos(m.c * kPi / 180)); break;
    case Feature::kMateConcentric:
        if (a.type == MateGeom::Axis && b.type == MateGeom::Axis) push3(na.Crossed(nb));
        if (a.type == MateGeom::Axis) push3(perpendicular(d, na));
        else if (b.type == MateGeom::Axis) push3(perpendicular(d, nb));
        else push3(d);
        break;
    }
}

// The move that turns `from` onto `to` (unit vectors) about a point.
gp_Trsf turnOnto(const gp_XYZ& from, const gp_XYZ& to, const gp_Pnt& about) {
    gp_Trsf t;
    const double c = std::max(-1.0, std::min(1.0, from.Dot(to)));
    gp_XYZ axis = from.Crossed(to);
    if (axis.Modulus() < 1e-12) {
        if (c > 0) return t;
        axis = std::abs(from.X()) < 0.9 ? from.Crossed(gp_XYZ(1, 0, 0)) : from.Crossed(gp_XYZ(0, 1, 0)); // half a turn about any square axis
    }
    t.SetRotation(gp_Ax1(about, gp_Dir(axis)), std::acos(c));
    return t;
}

// Solves a small dense system by Gaussian elimination with pivoting. False if it's singular.
bool solveDense(std::vector<double> A, std::vector<double> b, int n, std::vector<double>& x) {
    for (int c = 0; c < n; ++c) {
        int p = c;
        for (int r = c + 1; r < n; ++r) if (std::abs(A[r * n + c]) > std::abs(A[p * n + c])) p = r;
        if (std::abs(A[p * n + c]) < 1e-300) return false;
        if (p != c) { for (int k = 0; k < n; ++k) std::swap(A[p * n + k], A[c * n + k]); std::swap(b[p], b[c]); }
        for (int r = c + 1; r < n; ++r) {
            const double f = A[r * n + c] / A[c * n + c];
            if (f == 0) continue;
            for (int k = c; k < n; ++k) A[r * n + k] -= f * A[c * n + k];
            b[r] -= f * b[c];
        }
    }
    x.assign(n, 0);
    for (int r = n - 1; r >= 0; --r) {
        double v = b[r];
        for (int k = r + 1; k < n; ++k) v -= A[r * n + k] * x[k];
        x[r] = v / A[r * n + r];
    }
    return true;
}
// --- Bones (Docs/Design.md, "Bones from mates") ---
// What a joint leaves free, and where it is.
struct Joint { int freedoms = 0; bool weak = false; gp_Pnt at; gp_Dir axis; };
struct JointMate { const Feature* f; int ca, cb; MateGeom ga, gb; }; // in the assembly's space, as solved

bool eigenOf(const math_Matrix& M, math_Vector& values, math_Matrix& vectors) {
    math_Jacobi j(M);
    if (!j.IsDone()) return false;
    values = j.Values();
    vectors = j.Vectors();
    return true;
}

// Every small motion (turn about `ref`, then move, lengths over L) of one side that keeps the mates met: a basis, each
// as turn then move. Worked out from the mates' own errors, so any mix of mates gives its true freedoms.
std::vector<std::array<double, 6>> freeMotions(const std::vector<const JointMate*>& mates, const std::set<int>& moving, double s, const gp_Pnt& ref, double L) {
    std::vector<Feature> held;
    for (const JointMate* m : mates) {
        held.push_back(*m->f);
        // At these values the error says nothing about its own change, and another kind of mate means the same.
        if (m->f->mateType == Feature::kMateAngle && std::abs(m->ga.n.XYZ().Dot(m->gb.n.XYZ())) > 1 - 1e-9) held.back().mateType = Feature::kMateParallel;
        if (m->f->mateType == Feature::kMateDistance && m->f->c == 0) held.back().mateType = Feature::kMateCoincident;
    }
    auto residuals = [&](const gp_XYZ& w, const gp_XYZ& v) {
        gp_Trsf t;
        if (w.Modulus() > 0) t.SetRotation(gp_Ax1(gp_Pnt(0, 0, 0), gp_Dir(w)), w.Modulus());
        std::vector<double> r;
        for (size_t i = 0; i < mates.size(); ++i) {
            MateGeom a = mates[i]->ga, b = mates[i]->gb;
            a.p = gp_Pnt((a.p.XYZ() - ref.XYZ()) / L);
            b.p = gp_Pnt((b.p.XYZ() - ref.XYZ()) / L);
            MateGeom& go = moving.count(mates[i]->cb) ? b : a;
            go.p = gp_Pnt(go.p.Transformed(t).XYZ() + v);
            go.n = go.n.Transformed(t);
            mateResiduals(held[i], a, b, s / L, r);
        }
        return r;
    };
    const double h = 1e-5;
    std::vector<std::vector<double>> J(6);
    for (int k = 0; k < 6; ++k) {
        gp_XYZ w(0, 0, 0), v(0, 0, 0);
        (k < 3 ? w : v).SetCoord(k % 3 + 1, h);
        J[k] = residuals(w, v);
        const std::vector<double> back = residuals(w * -1.0, v * -1.0);
        for (size_t i = 0; i < J[k].size(); ++i) J[k][i] = (J[k][i] - back[i]) / (2 * h);
    }
    math_Matrix A(1, 6, 1, 6), V(1, 6, 1, 6);
    math_Vector e(1, 6);
    for (int a = 0; a < 6; ++a)
        for (int b = 0; b < 6; ++b) {
            double d = 0;
            for (size_t i = 0; i < J[a].size(); ++i) d += J[a][i] * J[b][i];
            A(a + 1, b + 1) = d;
        }
    std::vector<std::array<double, 6>> out;
    if (!eigenOf(A, e, V)) return out;
    for (int c = 1; c <= 6; ++c)
        if (e(c) < 1e-9) {
            std::array<double, 6> m;
            for (int r = 0; r < 6; ++r) m[r] = V(r + 1, c);
            out.push_back(m);
        }
    return out;
}

// The mate that says most about where a joint is: a round one, else the first.
const JointMate* leadMate(const std::vector<const JointMate*>& mates) {
    auto round = [](const JointMate& m) { return m.ga.type != MateGeom::Plane || m.gb.type != MateGeom::Plane; };
    for (const JointMate* m : mates) if (round(*m) && m->f->mateType == Feature::kMateConcentric) return m;
    for (const JointMate* m : mates) if (round(*m) && m->f->mateType == Feature::kMateCoincident) return m;
    return mates.front();
}

// The joint the mates make, for the `moving` components. A joint a value holds still (a hinge at an angle, a slider at
// a distance) is still that joint: the mates that only pose it are left out, so the game can move it.
Joint jointOf(const std::vector<const JointMate*>& mates, const std::set<int>& moving, double s) {
    Joint j;
    const JointMate* lead = leadMate(mates);
    const MateGeom& own = moving.count(lead->cb) ? lead->gb : lead->ga;
    const gp_Pnt ref = own.p;
    double L = 0;
    for (const JointMate* m : mates) L = std::max({L, m->ga.p.Distance(ref), m->gb.p.Distance(ref)});
    if (L < 1e-9) L = 1;
    auto poses = [](const JointMate* m, int level) {
        const int t = m->f->mateType;
        return t == Feature::kMateAngle || t == Feature::kMateParallel || t == Feature::kMatePerpendicular || (level >= 2 && t == Feature::kMateDistance);
    };
    std::vector<std::array<double, 6>> free = freeMotions(mates, moving, s, ref, L);
    j.freedoms = (int)free.size();
    for (int level = 1; free.empty() && level <= 2; ++level) {
        std::vector<const JointMate*> rest;
        for (const JointMate* m : mates) if (!poses(m, level)) rest.push_back(m);
        if (!rest.empty() && rest.size() < mates.size()) free = freeMotions(rest, moving, s, ref, L);
    }
    const int k = (int)free.size();
    j.at = own.mid;
    j.axis = own.n;
    int turns = 0;
    if (k > 0) {
        // The turns among the motions, and the plain moves.
        math_Matrix G(1, k, 1, k), V(1, k, 1, k);
        math_Vector e(1, k);
        for (int a = 0; a < k; ++a)
            for (int b = 0; b < k; ++b) G(a + 1, b + 1) = free[a][0] * free[b][0] + free[a][1] * free[b][1] + free[a][2] * free[b][2];
        if (!eigenOf(G, e, V)) return j;
        gp_XYZ turn(0, 0, 0), along(0, 0, 0);
        std::vector<gp_XYZ> moves;
        for (int c = 1; c <= k; ++c) {
            gp_XYZ w(0, 0, 0), v(0, 0, 0);
            for (int a = 0; a < k; ++a) {
                w += gp_XYZ(free[a][0], free[a][1], free[a][2]) * V(a + 1, c);
                v += gp_XYZ(free[a][3], free[a][4], free[a][5]) * V(a + 1, c);
            }
            if (e(c) > 1e-8) { ++turns; turn = w; along = v; }
            else moves.push_back(v);
        }
        if (turns == 1) {
            j.axis = gp_Dir(turn);
            bool placed = true; // nothing slides the axis sideways, so it's in one place
            for (const gp_XYZ& v : moves) placed = placed && v.Crossed(j.axis.XYZ()).Modulus() < 1e-4 * v.Modulus();
            if (placed) {
                const gp_XYZ on = ref.XYZ() + turn.Crossed(along) * (L / turn.SquareModulus());
                j.at = gp_Pnt(on + j.axis.XYZ() * (own.mid.XYZ() - on).Dot(j.axis.XYZ())); // level with the part's own face
            }
        } else if (turns == 0 && moves.size() == 1) j.axis = gp_Dir(moves[0]);
        else if (turns == 0 && moves.size() == 2) j.axis = gp_Dir(moves[0].Crossed(moves[1]));
    }
    // A hinge, slider, cylinder or ball holds to a place; freer joints only steer.
    j.weak = j.freedoms > 2 && !(j.freedoms == 3 && turns == 3);
    // An axis has no way round: the one whose largest part is positive.
    const gp_XYZ d = j.axis.XYZ();
    double most = 0;
    for (int c = 1; c <= 3; ++c) if (std::abs(d.Coord(c)) > std::abs(most) + 1e-9) most = d.Coord(c);
    if (most < 0) j.axis.Reverse();
    return j;
}

std::array<double, 12> boneFrame(const gp_Pnt& at, const gp_Dir& axis) {
    const gp_XYZ y = axis.XYZ();
    const gp_XYZ side = std::abs(y.X()) < 0.9 ? gp_XYZ(1, 0, 0) : gp_XYZ(0, 0, 1); // the world's X, or Z for an axis along X
    const gp_XYZ x = perpendicular(side, y).Normalized(), z = x.Crossed(y);
    std::array<double, 12> m;
    for (int r = 0; r < 3; ++r) {
        m[r * 4] = x.Coord(r + 1);
        m[r * 4 + 1] = y.Coord(r + 1);
        m[r * 4 + 2] = z.Coord(r + 1);
        m[r * 4 + 3] = at.Coord(r + 1);
    }
    return m;
}

// One bone per mated component that isn't fixed, each on the component it's mated to, from the fixed ones outward.
void makeSkeleton(const Part& part, const std::vector<std::string>& ids, const std::vector<bool>& fixed, const std::vector<JointMate>& mates, Skeleton& out) {
    out = {};
    const int n = (int)ids.size();
    const double s = part.scale;
    // Components nothing can move against each other are one body: what's mated to several of them is held by all.
    std::vector<int> body(n);
    int ground = -1;
    for (int i = 0; i < n; ++i) {
        if (fixed[i] && ground < 0) ground = i;
        body[i] = fixed[i] ? ground : i;
    }
    auto between = [&](int p, int q) {
        std::vector<const JointMate*> r;
        for (const JointMate& m : mates) if ((body[m.ca] == p && body[m.cb] == q) || (body[m.ca] == q && body[m.cb] == p)) r.push_back(&m);
        return r;
    };
    auto pairOf = [&](int x, int y) {
        std::vector<const JointMate*> r;
        for (const JointMate& m : mates) if ((m.ca == x && m.cb == y) || (m.ca == y && m.cb == x)) r.push_back(&m);
        return r;
    };
    auto membersOf = [&](int p) {
        std::set<int> r;
        for (int i = 0; i < n; ++i) if (body[i] == p) r.insert(i);
        return r;
    };
    for (bool again = true; again;) {
        again = false;
        for (const JointMate& m : mates) {
            const int p = body[m.ca], q = body[m.cb];
            if (p == q || jointOf(between(p, q), membersOf(q), s).freedoms) continue;
            const int keep = p == ground || q == ground ? ground : std::min(p, q);
            for (int& b : body) if (b == p || b == q) b = keep;
            again = true;
            break;
        }
    }
    std::vector<int> bone(n, -1), depth(n, 0);
    for (int i = 0; i < n; ++i) if (fixed[i]) bone[i] = 0;
    SkeletonBone root;
    root.name = "root";
    root.at = {1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0};
    out.bones.push_back(root);
    std::set<std::string> names{"root"};
    for (;;) {
        // The best held component not placed yet: rigidly, then by a joint with a place of its own, then nearer the
        // root, then with less freedom. A closed loop of joints opens at the last of them.
        int x = -1, y = -1;
        std::array<int, 4> best{};
        for (const JointMate& m : mates)
            for (int side = 0; side < 2; ++side) {
                const int cx = side ? m.ca : m.cb, cy = side ? m.cb : m.ca;
                if (bone[cx] >= 0 || bone[cy] < 0) continue;
                const bool same = body[cx] == body[cy];
                bool hung = false;
                for (int i = 0; i < n; ++i) hung = hung || (body[i] == body[cx] && bone[i] >= 0);
                if (!same && hung) continue; // its body hangs from something already, and it goes with its body
                const Joint j = jointOf(pairOf(cx, cy), {cx}, s);
                const std::array<int, 4> key{same ? 0 : 1, j.weak ? 1 : 0, same ? j.freedoms : depth[cy], same ? depth[cy] : j.freedoms};
                if (x < 0 || key < best) { x = cx; y = cy; best = key; }
            }
        if (x < 0) { // nothing more hangs from the root: the first of what's left stands on it
            for (const JointMate& m : mates) for (int c : {m.ca, m.cb}) if (bone[c] < 0 && (x < 0 || c < x)) x = c;
            if (x < 0) break;
            bone[x] = 0;
            continue;
        }
        const std::vector<const JointMate*> pair = pairOf(x, y);
        const bool same = body[x] == body[y];
        const Joint j = same ? jointOf(pair, {x}, s) : jointOf(between(body[x], body[y]), membersOf(body[x]), s);
        // Named after a mate of its own: one the user named, else the one that leads.
        const JointMate* namer = nullptr;
        for (const JointMate* m : pair) if (!namer && !m->f->name.empty()) namer = m;
        if (!namer) namer = leadMate(pair);
        SkeletonBone b;
        const std::string name = featureName(part, *namer->f);
        b.name = name;
        for (int k = 2; !names.insert(b.name).second; ++k) b.name = name + "_" + std::to_string(k);
        b.parent = bone[y];
        b.at = boneFrame(j.at, j.axis);
        bone[x] = (int)out.bones.size();
        depth[x] = depth[y] + 1;
        out.bones.push_back(b);
    }
    if (out.bones.size() < 2) { out = {}; return; }
    for (int i = 0; i < n; ++i) if (bone[i] > 0) out.boneOf[ids[i]] = bone[i];
}
} // namespace

std::string assemblyPath(const Part& part, const std::string& file) {
    std::filesystem::path p = std::filesystem::path(file);
    if (p.is_relative() && !part.folder.empty()) p = std::filesystem::path(part.folder) / p;
    return p.lexically_normal().string();
}

bool partLeavesOut(const Part& part) {
    static thread_local int depth = 0;
    if (depth > 6) return false;
    const size_t count = part.rollback >= 0 ? std::min(part.features.size(), (size_t)part.rollback) : part.features.size();
    for (size_t i = 0; i < count; ++i) {
        const Feature& f = part.features[i];
        if (f.suppressed) continue;
        if (f.bakeOnly) return true;
        if ((f.kind != Kind::Component && f.kind != Kind::InsertPart) || f.file.empty()) continue;
        std::string why;
        auto loaded = loadPart(assemblyPath(part, f.file), t_noContext == 0, why);
        if (!loaded) continue;
        ++depth;
        const bool leaves = partLeavesOut(loaded->part);
        --depth;
        if (leaves) return true;
    }
    return false;
}

bool blendRoot(const Part& part, const std::string& root) {
    const size_t slash = root.find('/');
    const Feature* f = findFeature(part, root.substr(0, slash));
    if (!f) return false;
    if (f->kind == Kind::Fillet || f->kind == Kind::Chamfer) return true;
    if (slash == std::string::npos) return false;
    const std::string rest = root.substr(slash + 1);
    if (f->kind == Kind::Component || f->kind == Kind::InsertPart) {
        std::string why;
        auto loaded = loadPart(assemblyPath(part, f->file), t_noContext == 0, why);
        return loaded && blendRoot(loaded->part, rest);
    }
    if (isRepeatKind(f->kind) || f->kind == Kind::MoveCopy) { // <id>/<n>/<the root copied>
        const size_t next = rest.find('/');
        return next != std::string::npos && blendRoot(part, rest.substr(next + 1));
    }
    return false;
}

bool placeComponents(const Part& part, size_t count, std::map<std::string, PlacedComponent>& out, std::vector<Issue>& issues, std::string& error, Skeleton* skeleton) {
    const double s = part.scale;
    struct Comp { const Feature* f; std::shared_ptr<const LoadedPart> loaded; gp_Trsf at; gp_Pnt center; bool fixed; int var = -1; };
    std::vector<Comp> comps;
    std::map<std::string, int> compIndex;
    for (size_t i = 0; i < count && i < part.features.size(); ++i) {
        const Feature& f = part.features[i];
        if (f.kind != Kind::Component || f.suppressed) continue;
        if (f.file.empty()) { error = f.id + ": choose the part it places."; return false; }
        std::string why;
        auto loaded = (part.forGameMesh ? loadGamePart : loadPart)(assemblyPath(part, f.file), t_noContext == 0, why);
        if (!loaded) { error = f.id + ": " + why; return false; }
        if (loaded->build.shape.IsNull()) { error = f.id + ": " + f.file + " has no solid yet."; return false; }
        if (!why.empty()) issues.push_back({Issue::Warn, f.id + ": " + why});
        Comp c{&f, loaded, placementOf(f, s), gp_Pnt(), f.fixed};
        if (auto held = part.heldMoves.find(f.id); held != part.heldMoves.end()) { // where its mates put it in the whole part
            const std::array<double, 12>& m = held->second;
            c.at.SetValues(m[0], m[1], m[2], m[3], m[4], m[5], m[6], m[7], m[8], m[9], m[10], m[11]);
            c.fixed = true;
        }
        compIndex[f.id] = (int)comps.size();
        comps.push_back(c);
    }
    // The mates that can be worked on: both faces found, on components that are there.
    struct MateRef { const Feature* f; int ca, cb; MateGeom ga, gb; };
    std::vector<MateRef> mates;
    auto findFace = [&](const std::string& root, int& comp, MateGeom& g) {
        const size_t slash = root.find('/');
        if (slash == std::string::npos) return false;
        auto it = compIndex.find(root.substr(0, slash));
        if (it == compIndex.end()) return false;
        comp = it->second;
        const std::string own = root.substr(slash + 1);
        for (const FaceRec& r : comps[comp].loaded->build.faces) if (r.root == own) return mateGeom(r.face, g);
        return false;
    };
    for (size_t i = 0; i < count && i < part.features.size(); ++i) {
        const Feature& f = part.features[i];
        if (f.kind != Kind::Mate || f.suppressed || !part.heldMoves.empty()) continue;
        MateRef m{&f, -1, -1, {}, {}};
        if (f.mateFaces.size() != 2 || !findFace(f.mateFaces[0], m.ca, m.ga) || !findFace(f.mateFaces[1], m.cb, m.gb)) {
            issues.push_back({Issue::Warn, f.id + ": it needs two faces of components that are there, flat or round. It holds nothing."});
            continue;
        }
        if (m.ca == m.cb) { issues.push_back({Issue::Warn, f.id + ": both faces are on one component, so it holds nothing."}); continue; }
        mates.push_back(m);
    }
    auto worldCenter = [&](Comp& c) {
        Bnd_Box box;
        BRepBndLib::Add(c.loaded->build.shape.Moved(TopLoc_Location(c.at)), box);
        if (box.IsVoid()) return gp_Pnt(c.at.TranslationPart());
        double x0, y0, z0, x1, y1, z1;
        box.Get(x0, y0, z0, x1, y1, z1);
        return gp_Pnt((x0 + x1) / 2, (y0 + y1) / 2, (z0 + z1) / 2);
    };
    // A first guess, mate by mate: the free side turned and moved so this one mate holds. Directions first, as the
    // solver below can't find its way round half a turn from a mate that starts the wrong way out.
    for (const MateRef& m : mates) {
        const bool moveB = !comps[m.cb].fixed, moveA = !moveB && !comps[m.ca].fixed;
        if (!moveA && !moveB) continue;
        Comp& mover = comps[moveB ? m.cb : m.ca];
        const MateGeom a = moved(m.ga, comps[m.ca].at), b = moved(m.gb, comps[m.cb].at);
        const MateGeom& still = moveB ? a : b;
        const MateGeom& go = moveB ? b : a;
        const int type = m.f->mateType;
        const bool planes = a.type == MateGeom::Plane && b.type == MateGeom::Plane, axes = a.type == MateGeom::Axis && b.type == MateGeom::Axis;
        gp_XYZ target = still.n.XYZ();
        if ((type == Feature::kMateCoincident || type == Feature::kMateDistance) && planes && !m.f->flipNormal) target.Reverse();
        if ((axes || type == Feature::kMateParallel) && go.n.XYZ().Dot(target) < 0) target.Reverse(); // an axis has no way round
        if (type == Feature::kMatePerpendicular || type == Feature::kMateAngle || !(planes || axes)) continue; // left to the solver
        const gp_Trsf turn = turnOnto(go.n.XYZ(), target, go.p);
        mover.at = turn * mover.at;
        const MateGeom go2 = moved(moveB ? m.gb : m.ga, mover.at);
        gp_XYZ shift(0, 0, 0);
        if (planes && type != Feature::kMateParallel) {
            const double gap = type == Feature::kMateDistance ? m.f->c * s : 0;
            const gp_XYZ n = still.n.XYZ();
            const double now = (go2.p.XYZ() - still.p.XYZ()).Dot(n);
            // Wanted: (pb - pa) . na = gap. Measured along the still face's normal, that's +gap, except when A moves and
            // the faces are aligned (na = nb), where it's -gap.
            shift = n * ((!moveB && m.f->flipNormal ? -gap : gap) - now);
        } else if (axes && (type == Feature::kMateConcentric || type == Feature::kMateCoincident)) {
            shift = perpendicular(still.p.XYZ() - go2.p.XYZ(), still.n.XYZ());
        }
        gp_Trsf t;
        t.SetTranslation(gp_Vec(shift));
        mover.at = t * mover.at;
    }
    // Then all mates together: least squares over each free component's small turn (about its middle) and move.
    std::vector<int> free;
    for (size_t i = 0; i < comps.size(); ++i) {
        bool mated = false;
        for (const MateRef& m : mates) mated = mated || m.ca == (int)i || m.cb == (int)i;
        if (!comps[i].fixed && mated) { comps[i].var = (int)free.size(); free.push_back((int)i); }
    }
    if (!free.empty() && !mates.empty()) {
        for (int i : free) comps[i].center = worldCenter(comps[i]);
        const int n = 6 * (int)free.size();
        auto delta = [&](const Comp& c, const std::vector<double>& x) {
            const double* v = &x[6 * c.var];
            gp_Trsf turn, move;
            const gp_XYZ w(v[0], v[1], v[2]);
            if (w.Modulus() > 1e-15) turn.SetRotation(gp_Ax1(c.center, gp_Dir(w)), w.Modulus());
            move.SetTranslation(gp_Vec(v[3], v[4], v[5]));
            return move * turn;
        };
        auto placed = [&](const Comp& c, const std::vector<double>& x) { return c.var < 0 ? c.at : delta(c, x) * c.at; };
        auto residuals = [&](const std::vector<double>& x) {
            std::vector<double> r;
            for (const MateRef& m : mates) mateResiduals(*m.f, moved(m.ga, placed(comps[m.ca], x)), moved(m.gb, placed(comps[m.cb], x)), s, r);
            return r;
        };
        auto cost = [](const std::vector<double>& r) { double c = 0; for (double v : r) c += v * v; return c; };
        std::vector<double> x(n, 0), r = residuals(x);
        double lambda = 1e-3, now = cost(r);
        for (int it = 0; it < 200 && now > 1e-22; ++it) {
            const int m = (int)r.size();
            std::vector<double> J((size_t)m * n);
            for (int k = 0; k < n; ++k) {
                std::vector<double> xh = x;
                const double h = 1e-7;
                xh[k] += h;
                const std::vector<double> rh = residuals(xh);
                for (int i = 0; i < m; ++i) J[(size_t)i * n + k] = (rh[i] - r[i]) / h;
            }
            std::vector<double> A((size_t)n * n, 0), g(n, 0);
            for (int i = 0; i < m; ++i)
                for (int a = 0; a < n; ++a) {
                    const double ja = J[(size_t)i * n + a];
                    if (ja == 0) continue;
                    g[a] -= ja * r[i];
                    for (int b2 = 0; b2 < n; ++b2) A[(size_t)a * n + b2] += ja * J[(size_t)i * n + b2];
                }
            bool stepped = false;
            for (int tries = 0; tries < 12 && !stepped; ++tries) {
                std::vector<double> Ad = A, step;
                for (int a = 0; a < n; ++a) Ad[(size_t)a * n + a] += lambda * (A[(size_t)a * n + a] + 1e-9);
                if (!solveDense(Ad, g, n, step)) { lambda *= 10; continue; }
                std::vector<double> xn = x;
                for (int a = 0; a < n; ++a) xn[a] += step[a];
                const std::vector<double> rn = residuals(xn);
                const double c = cost(rn);
                if (c < now) { x = xn; r = rn; now = c; lambda = std::max(1e-12, lambda / 3); stepped = true; }
                else lambda *= 4;
            }
            if (!stepped) break;
        }
        for (int i : free) comps[i].at = placed(comps[i], x);
        // Which mates are still off: each mate's own errors, against a tolerance at the part's scale.
        for (const MateRef& m : mates) {
            std::vector<double> rm;
            mateResiduals(*m.f, moved(m.ga, comps[m.ca].at), moved(m.gb, comps[m.cb].at), s, rm);
            double worst = 0;
            for (double v : rm) worst = std::max(worst, std::abs(v));
            if (worst > 1e-6) issues.push_back({Issue::Warn, m.f->id + ": it can't be met together with the other mates (off by " + std::to_string(worst) + ")."});
        }
    } else {
        for (const MateRef& m : mates) {
            std::vector<double> rm;
            mateResiduals(*m.f, moved(m.ga, comps[m.ca].at), moved(m.gb, comps[m.cb].at), s, rm);
            double worst = 0;
            for (double v : rm) worst = std::max(worst, std::abs(v));
            if (worst > 1e-6) issues.push_back({Issue::Warn, m.f->id + ": both components are fixed, and it isn't met where they are."});
        }
    }
    if (skeleton) {
        std::vector<std::string> ids;
        std::vector<bool> fixed;
        std::vector<JointMate> joints;
        for (const Comp& c : comps) { ids.push_back(c.f->id); fixed.push_back(c.fixed); }
        for (const MateRef& m : mates) joints.push_back({m.f, m.ca, m.cb, moved(m.ga, comps[m.ca].at), moved(m.gb, comps[m.cb].at)});
        makeSkeleton(part, ids, fixed, joints, *skeleton);
    }
    // The moved shapes, their faces named from the assembly.
    for (const Comp& c : comps) {
        PlacedComponent pc;
        BRepBuilderAPI_Transform move(c.loaded->build.shape, c.at, true);
        if (!move.IsDone()) { error = c.f->id + ": it couldn't be moved into place."; return false; }
        pc.shape = move.Shape();
        const FacesOf placed(pc.shape);
        for (const FaceRec& r : c.loaded->build.faces) {
            TopoDS_Shape to = move.ModifiedShape(r.face);
            if (to.IsNull() || to.ShapeType() != TopAbs_FACE) continue;
            const std::string root = c.f->id + "/" + r.root;
            pc.faces.push_back({placed.as(to), c.f->id + "/" + r.id, root, c.f->id});
            pc.materials[root] = faceMaterial(c.loaded->build.resolved, r.root, r.feature);
        }
        for (int row = 0; row < 3; ++row) {
            for (int col = 0; col < 3; ++col) pc.move[row * 4 + col] = c.at.Value(row + 1, col + 1);
            pc.move[row * 4 + 3] = c.at.Value(row + 1, 4);
        }
        out[c.f->id] = std::move(pc);
    }
    return true;
}

bool insertedPart(const Part& part, const Feature& f, TopoDS_Shape& shape, std::vector<FaceRec>& faces, std::map<std::string, Material>& materials, std::string& error) {
    if (f.file.empty()) { error = f.id + ": choose the part it inserts."; return false; }
    std::string why;
    auto loaded = (part.forGameMesh ? loadGamePart : loadPart)(assemblyPath(part, f.file), t_noContext == 0, why);
    if (!loaded) { error = f.id + ": " + why; return false; }
    if (loaded->build.shape.IsNull()) { error = f.id + ": " + f.file + " has no solid yet."; return false; }
    // A copy of its own: the loaded part is shared by every feature and file inserting it, and faces are told apart by
    // their shapes, so two inserts of one part mustn't share any.
    BRepBuilderAPI_Copy copy(loaded->build.shape, true, false);
    if (!copy.IsDone()) { error = f.id + ": its shape couldn't be copied."; return false; }
    shape = copy.Shape();
    const FacesOf copied(shape);
    for (const FaceRec& r : loaded->build.faces) {
        const TopoDS_Shape to = copy.ModifiedShape(r.face);
        if (to.IsNull() || to.ShapeType() != TopAbs_FACE) continue;
        const std::string root = f.id + "/" + r.root;
        faces.push_back({copied.as(to), f.id + "/" + r.id, root, f.id});
        materials[root] = faceMaterial(loaded->build.resolved, r.root, r.feature);
    }
    return true;
}

std::string insertedPartKey(const Part& part, const Feature& f) {
    std::string text;
    if (!readText(assemblyPath(part, f.file), text)) return "missing";
    return std::to_string(std::hash<std::string>()(text)) + ":" + std::to_string(text.size());
}
void buildContext(const Part& part, Build& b) {
    if (part.contextFile.empty() || part.contextComponent.empty() || t_noContext > 0) return;
    const std::string path = assemblyPath(part, part.contextFile);
    std::string text, why;
    if (!readText(path, text)) { b.issues.push_back({Issue::Warn, "The assembly this part was edited in, " + path + ", can't be read: references to it stay where they were."}); return; }
    Part assembly;
    if (!parseProject(text, assembly, &why)) { b.issues.push_back({Issue::Warn, path + ": " + why}); return; }
    assembly.folder = std::filesystem::path(path).parent_path().string();
    ++t_noContext;
    ++t_depth;
    Build ab = t_depth > 6 ? Build{} : rebuild(assembly);
    --t_depth;
    --t_noContext;
    if (!ab.ok) { b.issues.push_back({Issue::Warn, "The assembly " + path + " didn't build (" + ab.error + "): references to it stay where they were."}); return; }
    auto own = ab.componentMoves.find(part.contextComponent);
    if (own == ab.componentMoves.end()) { b.issues.push_back({Issue::Warn, path + " no longer has the component " + part.contextComponent + ": references to it stay where they were."}); return; }
    gp_Trsf at;
    const auto& m = own->second;
    at.SetValues(m[0], m[1], m[2], m[3], m[4], m[5], m[6], m[7], m[8], m[9], m[10], m[11]);
    const gp_Trsf back = at.Inverted();
    // Every solid or loose shell of the other components, brought into this part's frame.
    std::map<const TopoDS_TShape*, const FaceRec*> recOf;
    for (const FaceRec& r : ab.faces) recOf[r.face.TShape().get()] = &r;
    BRep_Builder builder;
    TopoDS_Compound all;
    builder.MakeCompound(all);
    bool any = false;
    auto take = [&](const TopoDS_Shape& body) {
        TopExp_Explorer first(body, TopAbs_FACE);
        if (!first.More()) return;
        auto it = recOf.find(first.Current().TShape().get());
        if (it == recOf.end() || it->second->feature == part.contextComponent) return;
        BRepBuilderAPI_Transform move(body, back, true);
        if (!move.IsDone()) return;
        builder.Add(all, move.Shape());
        const FacesOf there(move.Shape());
        any = true;
        for (TopExp_Explorer e(body, TopAbs_FACE); e.More(); e.Next()) {
            auto rec = recOf.find(e.Current().TShape().get());
            const TopoDS_Shape to = move.ModifiedShape(e.Current());
            if (rec == recOf.end() || to.IsNull()) continue;
            b.contextFaces.push_back({there.as(to), "ctx/" + rec->second->id, "ctx/" + rec->second->root, "ctx"});
        }
    };
    try {
        for (TopExp_Explorer e(ab.shape, TopAbs_SOLID); e.More(); e.Next()) take(e.Current());
        for (TopExp_Explorer e(ab.shape, TopAbs_SHELL, TopAbs_SOLID); e.More(); e.Next()) take(e.Current());
    } catch (const Standard_Failure&) {}
    if (any) b.context = all;
}

} // namespace anvil
